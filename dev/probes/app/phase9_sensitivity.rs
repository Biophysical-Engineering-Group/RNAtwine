//! Phase 9 control: is the coax_off energy gap the MOTIF, or the solve path?
//!
//! The referenced and unreferenced `coax_off` folds of `6HBC_prog` land on
//! 924.888471 and 925.048341 — a gap of 0.16, from templates whose rest lengths
//! agree to **8.88e-16 nm** on the worst entry (5.88e-15 summed over all sixteen)
//! and whose assembled models agree to 2.7e-16 RELATIVE on energy at the built
//! geometry. So the models are the same model to within double-precision
//! round-off, and the gap has to come from the iterate path.
//!
//! That is a claim about a chaotic minimiser, and it is testable rather than
//! assertable: fold the SAME design under templates that differ only at ULP scale
//! and see how far apart the converged energies land.
//!
//! # The three arms, and why one of them is synthetic
//!
//!   * `baked`      - the built-in 3HT motif (one value per family)
//!   * `baked+1ULP` - the same, every entry nudged to the next representable `f64`
//!   * `ref 3HT 0_1` - lifted live off 3HT's first closed loop (what Phase 8 used)
//!
//! The obvious third arm would be a lift off 3HT's OTHER closed loop, `0_2`, since
//! `0_1` and `0_2` differ by at most 1.33e-15 nm with 0 of 16 entries bitwise
//! equal. **It is not reachable**: `build_case` always templates from the FIRST
//! closed reference loop, and there is no option to choose the second. A synthetic
//! one-ULP perturbation (2.22e-16 nm) is the same kind of change at a comparable
//! magnitude, applied by retargeting the assembled KL edge rests directly, and it
//! isolates the question more cleanly — nothing but the last bit of the input
//! differs. If the spread across these arms is comparable to the 0.16 gap, then
//! 0.16 is the solve's sensitivity to last-bit input on this design and NOT a
//! consequence of baking the motif.

use rnatwine_core::model::build::{build_case, CaseOptions, TemplateEntry, TemplateSource};
use rnatwine_core::model::kissing_loop as klm;
use rnatwine_core::pipeline::{fold_plain, AssemblyState};

fn main() {
    let root = rnatwine_app::loader::repo_root();
    let d = root.join("Pyfurnace_revised").join("6HBC_prog");
    let (dat, forces, txt) =
        (d.join("6HBC_prog.dat"), d.join("6HBC_prog_forces.txt"), d.join("6HBC_prog.txt"));
    let three = root.join("Pyfurnace_revised").join("3HT");

    let flags = {
        let p = root.join("RNAtwine").join("configs").join("coax_off.toml");
        let mut f = rnatwine_core::config::Config::load(&p).expect("coax_off.toml").flags;
        f.kl_diag_scale = Some(4.0);
        f
    };

    // 3HT's two closed loops, lifted live, so an arm can be templated off either.
    let ref_pos = rnatwine_core::io::elastic_build::read_configuration(three.join("3HT.dat"))
        .expect("3HT.dat")
        .com
        .scaled(rnatwine_core::units::OXU_TO_NM);
    let ref_pkf =
        rnatwine_core::io::pyfurnace_pk::read_pseudoknots(three.join("3HT.txt")).expect("3HT.txt");
    let closed: Vec<_> = ref_pkf
        .kissing_loops
        .iter()
        .filter(|k| !k.open_by_geometry_default(&ref_pos))
        .collect();

    let baked = klm::kl_template_3ht(6);
    let lift_0_1 = klm::kl_template(&ref_pos, &closed[0].pairs);
    let lift_0_2 = klm::kl_template(&ref_pos, &closed[1].pairs);

    let worst = |a: &[TemplateEntry], b: &[TemplateEntry]| -> f64 {
        a.iter().zip(b).map(|(x, y)| (x.rest_nm - y.rest_nm).abs()).fold(0.0f64, f64::max)
    };
    println!("template differences, nm");
    println!("  baked vs 0_1   {:.3e}", worst(&baked, &lift_0_1));
    println!("  baked vs 0_2   {:.3e}", worst(&baked, &lift_0_2));
    println!("  0_1   vs 0_2   {:.3e}", worst(&lift_0_1, &lift_0_2));

    // THE PERTURBATION ARM. `build_case` always templates from the FIRST closed
    // reference loop, so `0_2` is not reachable through the options — instead the
    // baked motif is perturbed by ONE ULP per entry, which is the same magnitude as
    // the 0_1/0_2 difference measured above. That isolates the question exactly:
    // an input change at the last bit, nothing else touched.
    let ulp_nudged: Vec<TemplateEntry> = baked
        .iter()
        .map(|e| TemplateEntry { a: e.a, b: e.b, rest_nm: next_up(e.rest_nm) })
        .collect();
    println!("  baked vs +1ULP {:.3e}", worst(&baked, &ulp_nudged));

    println!("\n{:<12} {:>15} {:>8} {:>13}  {}", "arm", "energy", "iters", "termination", "source");
    let mut energies: Vec<(String, f64)> = Vec::new();
    for (label, reference, nudge) in [
        ("baked", false, false),
        ("baked+1ULP", false, true),
        ("ref 3HT 0_1", true, false),
    ] {
        let opts = if reference {
            CaseOptions::new().with_reference(three.join("3HT.dat"), three.join("3HT.txt"))
        } else {
            CaseOptions::new()
        };
        let mut case = build_case(&dat, &forces, &txt, &opts).expect("build");
        let src = case
            .template_source
            .clone()
            .map(|s| TemplateSource::describe(&s))
            .unwrap_or_default();
        if nudge {
            // Retarget the KL edges themselves: the template field alone is a
            // record, and the assembled edge rests are what the solver reads.
            retarget_kl_rests(&mut case, &ulp_nudged);
        }
        let mut st = AssemblyState::default();
        let r = fold_plain(&mut case, &flags, &mut st).expect("fold");
        println!(
            "{label:<12} {:>15.6} {:>8} {:>13}  {}",
            r.relax.energy,
            r.relax.n_iter,
            format!("{:?}", r.relax.termination),
            src
        );
        energies.push((label.to_string(), r.relax.energy));
    }
    let lo = energies.iter().map(|(_, e)| *e).fold(f64::INFINITY, f64::min);
    let hi = energies.iter().map(|(_, e)| *e).fold(f64::NEG_INFINITY, f64::max);
    println!("\nspread across arms: {:.6} ({:.2e} relative)", hi - lo, (hi - lo) / lo);
}

/// The next representable `f64` above `x` — a one-ULP nudge.
fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

/// Point every KL stretch edge at `tpl`'s rest lengths.
///
/// The KL closing edges are appended LAST by `build_case`, in open-loop order, so
/// the tail of the stretch list is exactly them. Rests are rewritten in place
/// rather than by rebuilding, so the two arms differ in nothing else.
fn retarget_kl_rests(case: &mut rnatwine_core::model::build::RelaxationCase, tpl: &[TemplateEntry]) {
    let mut want: Vec<f64> = Vec::new();
    for l in &case.open_loops {
        let use_t = if l.pairs.len() < klm::template_span(tpl) {
            klm::truncate_template(tpl, l.pairs.len()).expect("truncate")
        } else {
            tpl.to_vec()
        };
        for e in klm::apply_template(&l.pairs, &use_t, rnatwine_core::units::K_KL_PHYSICAL)
            .expect("apply")
        {
            want.push(e.rest_nm);
        }
    }
    let n = case.model.stretch.len();
    assert!(want.len() <= n, "more KL edges than stretch edges");
    let start = n - want.len();
    for (i, r) in want.into_iter().enumerate() {
        case.model.stretch.rest_len[start + i] = r;
    }
}
