//! What the shipped configs and the flag sets they name must say.
//!
//! Every test here reads only files this repository ships, so the contract holds on a
//! fresh clone: the parameter files travel with the code, design data does not. An
//! out-of-scope flag must be refused at load rather than accepted as a no-op.
//!
//! Long-form notes: docs/config.md
use std::path::{Path, PathBuf};

use rnatwine_core::config::{Config, Flags};
use rnatwine_core::model::build::TemplateChoice;
use rnatwine_core::model::kissing_loop as klm;

/// The workspace root, where `configs/` sits.
fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).parent().expect("workspace parent").to_path_buf()
}

/// The flags the coaxial-off recipe's shipped config carries.
fn coax_off_flags() -> Flags {
    let p = repo_root().join("configs").join("coax_off.toml");
    Config::load(&p).expect("configs/coax_off.toml must load").flags
}

/// The adopted flag set is `Default` PLUS `configs/adopted.toml`, and the
/// difference is not cosmetic: it changes which terms and edges are built.
#[test]
fn the_adopted_flags_differ_from_the_bare_signature_defaults() {
    let d = Flags::default();
    let a = Flags::adopted();
    assert!(!d.kl_release_flank && a.kl_release_flank);
    assert_eq!(d.k_diagonal_bend, None);
    assert_eq!(a.k_diagonal_bend, Some(8065.0));
    // And the four the config pins at values that currently equal the code
    // defaults — a guard against either codebase drifting.
    assert_eq!(a.curl_scale, 0.05);
    assert_eq!(a.k_stack_scale, 0.25);
    assert_eq!(a.propeller_scale, 0.15);
    assert_eq!(a.kl_bend_balance_k, 8.0e4);
}

/// The shipped `configs/adopted.toml` must parse, and must give exactly
/// [`Flags::adopted`].
///
/// `Flags::adopted()` is a hand-written copy of that file's `[flags]` block, for
/// tests that must not depend on a path outside the crate.
#[test]
fn the_shipped_adopted_toml_parses_to_the_adopted_flags() {
    let p = repo_root().join("configs").join("adopted.toml");
    let c = Config::load(&p).unwrap_or_else(|e| panic!("adopted.toml does not parse: {e}"));
    assert_eq!(c.flags, Flags::adopted(), "adopted.toml has drifted from Flags::adopted()");
}

#[test]
fn a_config_may_set_coax_chain_false_but_not_true() {
    // `false` builds exactly the model the config describes; `true` asks for a
    // term that is not implemented.
    assert!(Config::from_toml("[flags]\ncoax_chain = false\n").is_ok());
    let e = Config::from_toml("[flags]\ncoax_chain = true\n").unwrap_err().to_string();
    assert!(e.contains("coax_chain") && e.contains("OUT OF SCOPE"), "{e}");
}

#[test]
fn the_coax_off_config_loads_and_carries_the_recipes_flags() {
    let f = coax_off_flags();
    // Every flag the recipe needs, checked against the shipped file.
    assert!(f.kl_formed_rest, "coax_off must set kl_formed_rest");
    assert_eq!(f.kl_stem_k, Some(3.0e3), "the [constants] override must route onto the flag");
    assert!(!f.coax_chain, "coax_off sets coax_chain false");
    assert_eq!(f.kl_template_source, TemplateChoice::Motif, "the built-in template; no reference");
    assert!(!f.kl_weld_motif, "the formed rest replaces the motif weld cage");
    assert_eq!(f.twist_axis, rnatwine_core::solve::twist::TwistAxis::Midpoint);
    assert!((f.k_stack_scale - 1.0).abs() < 1e-12);
    assert_eq!(f.k_diagonal_bend, Some(3676.0));
    assert!(f.twist_term && (f.twist_scale - 16.0).abs() < 1e-12);
    assert!(f.kl_half_rigid && f.kl_stem_braces && f.capsules);
    // The boost is not in the config; it is supplied as a parameter.
    assert_eq!(
        f.kl_diag_scale, None,
        "coax_off.toml does not carry the x4 boost; the recipe supplies it"
    );
}

#[test]
fn the_intra_template_keeps_its_base_verbatim_and_appends_only_same_half_entries() {
    // Float summation is not associative; entry order matters and must match
    // strand i, then j, then ascending step d, then position.
    let want_n = 6 + 2 * 5; // 6 rungs + 5 diagA + 5 diagB
    let dep = klm::kl_template_deposited(6);
    assert_eq!(dep.len(), want_n);
    let intra = klm::kl_template_intra(6, None);
    // Two halves x (5+4+3+2+1) = 30 intra entries on top.
    assert_eq!(intra.len(), want_n + 30, "intra entry count");
    // The base is preserved verbatim at the head, so a coarse base keeps its
    // cross-half rests untouched.
    assert_eq!(&intra[..want_n], &dep[..]);
    // Every appended entry joins two sites on the same strand; `split_template`
    // must still classify only the six rungs as rungs.
    for e in &intra[want_n..] {
        assert_eq!(e.a.0, e.b.0, "an intra entry must stay on one half");
        assert!(e.a.1 < e.b.1, "an intra entry must run forwards");
    }
    let (rungs, _diags) = klm::split_template(&intra);
    assert_eq!(rungs.len(), 6, "the phase gate reads rungs; intra entries must not be rungs");
}
