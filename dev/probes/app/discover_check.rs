//! Ground truth for [`rnatwine_app::discover`]: does the scanner's verdict match
//! what `build_case` actually does?
//!
//! The scanner predicts, without building, whether a design has a closed loop of
//! its own to lift a coarse KL template from. This example **calls `build_case`**
//! on every design in a folder — bare at the default `coarse` template, then on
//! each route the scanner presents (every sibling it lists, and the deposited
//! template, which needs nothing) — and prints the outcomes side by side. A
//! disagreement is a scanner bug and prints as `MISMATCH`.
//!
//! The `routes` column is `builds` only when EVERY presented route builds. Since
//! Phase 8 that includes the deposited route, so it is checked even for a design
//! whose folder holds no sibling that could donate a template.
//!
//! It is an example rather than a test because it builds every design in the
//! registry — 15 000 nt of coordinates, several seconds — which is too slow for
//! `cargo test` but is exactly the evidence the folder browser's core claim
//! needs.
//!
//! ```text
//! cargo run --release -p rnatwine-app --example discover_check -- <folder>
//! ```

use std::path::PathBuf;

use rnatwine_app::discover::{self, Loadability};
use rnatwine_core::model::build::{build_case, CaseOptions, TemplateChoice};

fn main() {
    let folder: PathBuf = std::env::args()
        .nth(1)
        .map_or_else(|| rnatwine_app::loader::repo_root().join("Pyfurnace_revised"), PathBuf::from);

    let scan = discover::scan(&folder);
    println!("folder {}", scan.root.display());
    println!(
        "{:<38} {:>10}  {:>12}  {:<10} {}",
        "design", "pred baked", "bare+coarse", "overrides", "verdict"
    );

    let mut mismatches = 0;
    for d in &scan.designs {
        // PHASE 9: the prediction is no longer "will fail without a reference" -
        // nothing fails for want of a template now. It is "will resolve to the
        // BAKED 3HT motif rather than to geometry of its own", and the bare build
        // is expected to SUCCEED either way.
        let predicted_baked =
            matches!(&d.loadability, Loadability::Ready(t) if t.is_baked_default());

        // The real thing, with no reference at all, at the DEFAULT coarse
        // template — which is what the prediction is about.
        let bare = build_case(&d.files.dat, &d.files.forces, &d.files.txt, &CaseOptions::new());
        let bare_ok = bare.is_ok();
        let bare_msg = bare.as_ref().err().map(|e| format!("{e}")).unwrap_or_default();

        // And again on each route the browser presents. EVERY candidate is
        // checked, not just a chosen one — the browser no longer chooses, so the
        // claim under test is that each listed route works.
        let with_ref = match &d.loadability {
            Loadability::Ready(t) if t.is_baked_default() => {
                let mut all = None;
                for c in &d.references {
                    let opts = CaseOptions::new().with_reference(c.dat.clone(), c.txt.clone());
                    let ok = build_case(&d.files.dat, &d.files.forces, &d.files.txt, &opts).is_ok();
                    all = Some(all.unwrap_or(true) && ok);
                }
                // And the deposited route, which needs nothing at all. This is the
                // route that makes the design foldable with no sibling, so it is
                // checked even when the candidate list is empty.
                let dep = CaseOptions {
                    kl_template_source: TemplateChoice::Deposited,
                    ..CaseOptions::new()
                };
                let dep_ok =
                    build_case(&d.files.dat, &d.files.forces, &d.files.txt, &dep).is_ok();
                Some(all.unwrap_or(true) && dep_ok)
            }
            _ => None,
        };

        // THE ASSERTION INVERTED. It used to be that the scanner's
        // reference-needed prediction matched a bare build FAILING. Every bare
        // build must now succeed, whichever motif it resolves to, and the
        // scanner's job is to predict WHICH.
        let resolved_baked = bare
            .as_ref()
            .ok()
            .and_then(|c| c.template_source.as_ref())
            .is_some_and(rnatwine_core::model::build::TemplateSource::is_baked_default);
        let agree = bare_ok && predicted_baked == resolved_baked;
        // And an offer is only useful if it actually fixes the build.
        let offer_works = with_ref.unwrap_or(true);
        if !agree || !offer_works {
            mismatches += 1;
        }

        println!(
            "{:<38} {:>10}  {:>12}  {:<10} {}",
            d.name,
            if predicted_baked { "no closed KL" } else { "ready" },
            if bare_ok { "builds" } else { "FAILS" },
            match with_ref {
                Some(true) => "builds",
                Some(false) => "STILL FAILS",
                None => "-",
            },
            if agree && offer_works { "ok" } else { "MISMATCH" }
        );
        if !bare_ok {
            println!("      build_case without a reference: {bare_msg}");
        }
    }

    println!("\n{} design(s), {mismatches} mismatch(es)", scan.designs.len());
    if mismatches > 0 {
        std::process::exit(1);
    }
}
