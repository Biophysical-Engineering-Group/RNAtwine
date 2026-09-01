//! Validates WGSL shaders without a GPU by running naga's parse, validate, and
//! Metal Shading Language lowering — the same front end wgpu uses internally.
//!
//! This does not prove the pipelines execute correctly on a real device.

use naga::back::msl;
use naga::valid::{Capabilities, ValidationFlags, Validator};

/// Every shader assembled with `common.wgsl` prepended, matching how `render.rs`
/// assembles them, so drift between a shader and the shared uniform block is caught.
fn sources() -> Vec<(&'static str, String)> {
    let common = include_str!("../src/shaders/common.wgsl");
    [
        (
            "sphere_impostor",
            include_str!("../src/shaders/sphere_impostor.wgsl"),
        ),
        (
            "cylinder_impostor",
            include_str!("../src/shaders/cylinder_impostor.wgsl"),
        ),
        (
            "sphere_mesh",
            include_str!("../src/shaders/sphere_mesh.wgsl"),
        ),
    ]
    .into_iter()
    .map(|(name, body)| (name, format!("{common}\n{body}")))
    .collect()
}

#[test]
fn every_shader_parses_validates_and_lowers_to_metal() {
    for (name, src) in sources() {
        let module = naga::front::wgsl::parse_str(&src)
            .unwrap_or_else(|e| panic!("{name}: WGSL parse failed:\n{}", e.emit_to_string(&src)));

        let info = Validator::new(ValidationFlags::all(), Capabilities::all())
            .validate(&module)
            .unwrap_or_else(|e| panic!("{name}: validation failed: {e:?}"));

        // A shader that validates but does not lower is still broken on the target.
        msl::write_string(
            &module,
            &info,
            &msl::Options::default(),
            &msl::PipelineOptions::default(),
        )
        .unwrap_or_else(|e| panic!("{name}: MSL translation failed: {e:?}"));
    }
}

#[test]
fn the_entry_points_the_pipelines_name_all_exist() {
    // Entry points are named by string in `render.rs`; a mismatch here would
    // otherwise only fail at pipeline creation.
    let expected: &[(&str, &[&str])] = &[
        ("sphere_impostor", &["vs_main", "fs_main", "fs_pick"]),
        ("cylinder_impostor", &["vs_main", "fs_main", "fs_pick"]),
        ("sphere_mesh", &["vs_main", "fs_main"]),
    ];
    for (name, src) in sources() {
        let module = naga::front::wgsl::parse_str(&src).unwrap();
        let have: Vec<&str> = module
            .entry_points
            .iter()
            .map(|e| e.name.as_str())
            .collect();
        let want = expected.iter().find(|(n, _)| *n == name).unwrap().1;
        for w in want {
            assert!(
                have.contains(w),
                "{name}: entry point `{w}` is missing (have {have:?})"
            );
        }
    }
}

#[test]
fn the_uniform_block_is_the_size_the_rust_side_uploads() {
    // Layout contract from common.wgsl: the WGSL struct size must match
    // `render::Uniforms`, or uploads silently produce a wrong picture.
    let (_, src) = sources().into_iter().next().unwrap();
    let module = naga::front::wgsl::parse_str(&src).unwrap();
    let (_, ty) = module
        .types
        .iter()
        .find(|(_, t)| t.name.as_deref() == Some("Uniforms"))
        .expect("no Uniforms struct in common.wgsl");
    let naga::TypeInner::Struct { span, .. } = ty.inner else {
        panic!("Uniforms is not a struct");
    };
    assert_eq!(
        span as usize,
        std::mem::size_of::<rnatwine_app::render::Uniforms>()
    );
    assert_eq!(span, 240, "the documented layout contract is 240 bytes");
}
