//! A multimer set up through the app's controls, written as a config, and read back.
//!
//! The claim worth testing is not that the panel produces *a* join list but that it
//! produces the one the CLI already consumes, in the same order, so a run set up in the
//! app reproduces headless and a hand-written file loads back into the controls.
//!
//! The ring fixtures are not in the repository (they are research objects, like the
//! designs); the test reads them from `RNATWINE_ASSEMBLY_CONFIGS` and prints `SKIP:`
//! when that is unset, which is the fresh-clone case.

use std::path::PathBuf;

use rnatwine_core::config::{Config, Flags};
use rnatwine_run::assembly_ui::{self, Layout, Topology};
use rnatwine_run::knobs;

/// The directory of ring configs, when one is configured.
fn config_dir() -> Option<PathBuf> {
    let p = PathBuf::from(std::env::var_os("RNATWINE_ASSEMBLY_CONFIGS")?);
    p.is_dir().then_some(p)
}

#[test]
fn a_hand_written_ring_config_loads_back_into_the_two_controls_without_loss() {
    let Some(dir) = config_dir() else {
        println!("SKIP: RNATWINE_ASSEMBLY_CONFIGS is not set");
        return;
    };
    let mut seen = 0;
    for n in 3..=8 {
        let p = dir.join(format!("ring{n}.toml"));
        if !p.is_file() {
            continue;
        }
        seen += 1;
        let c = Config::load(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
        let spec =
            c.assembly.as_ref().unwrap_or_else(|| panic!("{} has no [assembly]", p.display()));
        assert_eq!(spec.copies, n);

        // The controls must recover the file, and regenerate it join for join.
        let l = assembly_ui::infer(spec).unwrap_or_else(|| {
            panic!("{}: the ring/chain controls cannot express it", p.display())
        });
        assert_eq!(l.copies, n);
        assert_eq!(l.topology, Topology::Ring);
        assert_eq!(l.to_spec().as_ref(), Some(spec), "{}: regenerated differently", p.display());

        // And the app's own writer must round-trip it through the reader the CLI uses.
        let text = knobs::to_config_toml_with(&c.flags, Some(spec));
        let back = Config::from_toml(&text).expect("the app's output must reload");
        assert_eq!(back.assembly.as_ref(), Some(spec), "{}: lost on save/load", p.display());
        assert_eq!(back.flags, c.flags, "{}: the flags did not survive", p.display());

        println!(
            "{}: {} copies, {} joins, sites {:?} — round-tripped",
            p.file_name().unwrap_or_default().to_string_lossy(),
            n,
            spec.joins.len(),
            l.promoted
        );
    }
    assert!(seen > 0, "{}: no ring<N>.toml found", dir.display());
}

#[test]
fn the_panel_generates_the_same_join_list_a_hand_written_pentamer_declares() {
    let Some(dir) = config_dir() else {
        println!("SKIP: RNATWINE_ASSEMBLY_CONFIGS is not set");
        return;
    };
    let p = dir.join("ring5.toml");
    if !p.is_file() {
        println!("SKIP: no ring5.toml");
        return;
    }
    let want = Config::load(&p).expect("load").assembly.expect("[assembly]");
    // Exactly what the panel holds after five copies, two connectors and Ring: the
    // panel is a generator over the file format, so this is the whole claim.
    let sites: Vec<String> = assembly_ui::infer(&want).expect("inferable").promoted;
    let l = Layout { copies: 5, promoted: sites, topology: Topology::Ring };
    assert_eq!(l.to_spec().as_ref(), Some(&want));

    // Written out so the CLI can be run against the app's own output rather than
    // against a file hand-edited to look like it. The path is printed, not asserted:
    // the run itself belongs in the acceptance record, not in a unit test.
    let flags = Config::load(&p).expect("load").flags;
    let out = std::env::temp_dir().join("rnatwine_panel_pentamer.toml");
    std::fs::write(&out, knobs::to_config_toml_with(&flags, l.to_spec().as_ref())).expect("write");
    println!("panel-generated config written to {}", out.display());
}

#[test]
fn a_design_with_no_assembly_saves_the_config_it_always_saved() {
    // The default must stay byte-identical: the new block is additive or it is a
    // regression in every existing workflow.
    let f = Flags::adopted();
    assert_eq!(knobs::to_config_toml_with(&f, None), knobs::to_config_toml(&f));
    let c = Config::from_toml(&knobs::to_config_toml_with(&f, None)).expect("reload");
    assert!(c.assembly.is_none());
}
