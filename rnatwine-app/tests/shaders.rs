//! Validate every WGSL shader without a GPU.
//!
//! This machine has no Metal device (`MTLCreateSystemDefaultDevice` returns
//! NULL), so `wgpu::Device::create_shader_module` — where a WGSL error would
//! normally surface — cannot run here. naga is the *same* front end wgpu uses
//! internally, so parsing, validating and translating to Metal Shading Language
//! exercises the real compile path as far as this environment allows.
//!
//! What this proves: the WGSL parses, type-checks, has the entry points the
//! pipelines name, and lowers to MSL. What it does not prove: that the pipelines
//! execute correctly on a real device. That happens on first launch.

use naga::back::msl;
use naga::valid::{Capabilities, ValidationFlags, Validator};

/// Every shader, assembled exactly as `render.rs` assembles them — with
/// `common.wgsl` prepended. Validating the pieces separately would miss a drift
/// between a shader and the shared uniform block, which is the failure most
/// likely to appear as the code changes.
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

        // Metal is the backend this app runs on. A shader that validates but
        // does not lower is still broken on the target.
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
    // `render.rs` names these by string, so a rename in the WGSL would otherwise
    // fail at pipeline creation on the user's machine rather than here.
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
    // The layout contract stated in common.wgsl. A drift between the WGSL struct
    // and `render::Uniforms` produces a plausible-looking wrong picture rather
    // than an error, so it is asserted from both sides: `render.rs` checks the
    // Rust size, and this checks the WGSL agrees.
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
