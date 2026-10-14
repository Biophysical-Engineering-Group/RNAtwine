//! A multimer set up through the app's controls, written as a config, and read back.
//!
//! The claim worth testing is not that the panel produces *a* join list but that it
//! produces the one the CLI already consumes, in the same order, so a run set up in the
//! app reproduces headless and a hand-written file loads back into the controls.

use rnatwine_core::config::{Config, Flags};
use rnatwine_run::assembly_ui::{self, Layout, Topology};
use rnatwine_run::knobs;

/// A three-copy ring on two sites, written by hand in the order a config file lists it:
/// the copy loop outermost, each copy's sites in turn, the last copy wrapping to the first.
const RING3: &str = r#"
[assembly]
copies = 3

[[assembly.join]]
a = { copy = 0, site = "1" }
b = { copy = 1, site = "1" }

[[assembly.join]]
a = { copy = 0, site = "2" }
b = { copy = 1, site = "2" }

[[assembly.join]]
a = { copy = 1, site = "1" }
b = { copy = 2, site = "1" }

[[assembly.join]]
a = { copy = 1, site = "2" }
b = { copy = 2, site = "2" }

[[assembly.join]]
a = { copy = 2, site = "1" }
b = { copy = 0, site = "1" }

[[assembly.join]]
a = { copy = 2, site = "2" }
b = { copy = 0, site = "2" }

[flags]
axis_bend = true
crossover_uncapped = true
"#;

#[test]
fn a_hand_written_ring_config_loads_back_into_the_controls_and_regenerates_join_for_join() {
    let c = Config::from_toml(RING3).expect("the hand-written ring loads");
    let spec = c.assembly.as_ref().expect("an [assembly] block");
    assert_eq!(spec.copies, 3);
    assert_eq!(spec.joins.len(), 6);

    // The controls recover the file, and regenerate it join for join.
    let l = assembly_ui::infer(spec).expect("the ring/chain controls express it");
    assert_eq!((l.copies, l.topology), (3, Topology::Ring));
    assert_eq!(l.promoted, vec!["1".to_string(), "2".to_string()]);
    assert_eq!(l.to_spec().as_ref(), Some(spec), "regenerated differently");

    // What the panel holds after three copies, two connectors and Ring gives the same list.
    let panel = Layout {
        copies: 3,
        promoted: vec!["1".into(), "2".into()],
        topology: Topology::Ring,
        partners: Default::default(),
        reversed: Default::default(),
    };
    assert_eq!(panel.to_spec().as_ref(), Some(spec));

    // The app's own writer round-trips it through the reader the CLI uses.
    let text = knobs::to_config_toml_with(&c.flags, Some(spec));
    let back = Config::from_toml(&text).expect("the app's output reloads");
    assert_eq!(back.assembly.as_ref(), Some(spec), "lost on save/load");
    assert_eq!(back.flags, c.flags, "the flags did not survive");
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
