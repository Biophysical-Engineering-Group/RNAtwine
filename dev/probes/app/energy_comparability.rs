//! Is the total energy comparable between two parameter arms? Measured.
//!
//! Phase 7 lets a user change a parameter and re-solve. The obvious way to read
//! the resulting A/B is "B has the lower energy, so B is the better structure".
//! **That reading is wrong**, and this probe measures how wrong.
//!
//! Changing any physics flag changes the objective function. An arm that lowers
//! a term's scale lowers the total energy *by construction*, whatever it does to
//! the geometry. The two numbers are minima of two different functions and
//! subtracting them measures nothing.
//!
//! The test is a cross-evaluation: score **both** relaxed structures under **one**
//! objective — the baseline's. Under a common objective the comparison is
//! meaningful, and the sign of the difference can be the opposite of the sign
//! the raw A/B showed.
//!
//! ```text
//! cargo run --release -p rnatwine-app --example energy_comparability
//! ```

use rnatwine_app::session::{self, DesignFiles};
use rnatwine_core::config::Flags;
use std::path::PathBuf;

fn main() -> anyhow::Result<()> {
    let root = PathBuf::from("/Users/cgeary/ClaudeScience/RNAmodeling/Pyfurnace_revised");
    #[allow(clippy::type_complexity)]
    let cases: Vec<(&str, PathBuf, Option<PathBuf>, &str, Box<dyn Fn(&mut Flags)>)> = vec![
        (
            "5HTA",
            root.join("5HTA/5HTA.dat"),
            Some(root.join("3HT/3HT.dat")),
            "kl_register_scale 8 -> 0.5",
            Box::new(|f: &mut Flags| f.kl_register_scale = 0.5),
        ),
        (
            "5HTA",
            root.join("5HTA/5HTA.dat"),
            Some(root.join("3HT/3HT.dat")),
            "k_stack_scale 0.0333 -> 0.2",
            Box::new(|f: &mut Flags| f.k_stack_scale = 0.2),
        ),
        (
            "3HT",
            root.join("3HT/3HT.dat"),
            None,
            "kl_register_scale 8 -> 0.5",
            Box::new(|f: &mut Flags| f.kl_register_scale = 0.5),
        ),
    ];

    println!(
        "{:<7} {:<28} {:>13} {:>13} {:>11}  {:>13} {:>13} {:>11}",
        "design", "change", "E(A) own", "E(B) own", "raw delta", "E(A) base", "E(B) base", "true delta"
    );

    let mut flipped = 0usize;
    for (name, dat, reference, label, edit) in cases {
        let files = DesignFiles::discover(&dat)?;
        let refs = reference.map(|r| {
            let f = DesignFiles::discover(&r).expect("reference");
            (f.dat, f.txt)
        });

        let base = Flags::adopted();
        let mut changed = base.clone();
        edit(&mut changed);

        let a = session::solve_blocking(&files, &base, refs.as_ref(), None)?.expect("not cancelled");
        let b = session::solve_blocking(&files, &changed, refs.as_ref(), None)?.expect("not cancelled");

        // Each arm's own reported energy — the numbers the A/B table shows.
        let (e_a_own, e_b_own) = (a.energy, b.energy);

        // Now score BOTH geometries under the BASELINE objective. `a.case` was
        // assembled under the baseline flags, so evaluating B's coordinates on
        // it is exactly "what would the adopted model say about this structure".
        let mut case = a.case;
        let e_a_base = case.model.energy_gradient_full(&a.pos, false, false).energy;
        let e_b_base = case.model.energy_gradient_full(&b.pos, false, false).energy;

        let raw = e_b_own - e_a_own;
        let tru = e_b_base - e_a_base;
        if raw.signum() != tru.signum() {
            flipped += 1;
        }
        println!(
            "{name:<7} {label:<28} {e_a_own:>13.4} {e_b_own:>13.4} {raw:>+11.4}  \
             {e_a_base:>13.4} {e_b_base:>13.4} {tru:>+11.4}{}",
            if raw.signum() == tru.signum() { "" } else { "   SIGN FLIP" }
        );
    }

    println!(
        "\n\"own\" is each arm scored under its OWN flags — the numbers the A/B table prints.\n\
         \"base\" is both geometries scored under the BASELINE objective, which is the only\n\
         energy comparison between arms that means anything.\n\
         {flipped} of the arms above flip sign: reading the raw energy would have ranked them\n\
         backwards. This is why the A/B table puts energy LAST and why the panel says the\n\
         cross-arm energy delta is not a quality ranking."
    );
    Ok(())
}
