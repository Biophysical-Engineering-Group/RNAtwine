//! Phase 9 probe: WHY the no-reference coax_off run differs, term by term.
//!
//! The baked motif agrees with a live 3HT lift to 1e-15 nm, so a 0.16 energy
//! difference between the referenced and unreferenced coax_off runs cannot come
//! from the distance template. This prints what else reads the reference.

use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::solve::klregister;
use rnatwine_core::solve::klregister::CLOSED_FACTOR;
use rnatwine_core::units::KL_TARGET_NM;

fn main() {
    let root = rnatwine_app::loader::repo_root();
    let d = root.join("Pyfurnace_revised").join("6HBC_prog");
    let dat = d.join("6HBC_prog.dat");
    let forces = d.join("6HBC_prog_forces.txt");
    let txt = d.join("6HBC_prog.txt");
    let three = root.join("Pyfurnace_revised").join("3HT");

    for (label, opts) in [
        ("no reference", CaseOptions::new()),
        (
            "reference 3HT",
            CaseOptions::new().with_reference(three.join("3HT.dat"), three.join("3HT.txt")),
        ),
    ] {
        let mut case = build_case(&dat, &forces, &txt, &opts).expect("build");
        let rt = klregister::register_templates(
            &case.pos_built,
            &case.kissing_loops,
            KL_TARGET_NM,
            CLOSED_FACTOR,
            case.reference_kl.as_ref(),
            case.reference_pos.as_ref(),
        );
        println!("=== {label} ===");
        println!(
            "  template_source     {:?}",
            case.template_source.as_ref().map(rnatwine_core::model::build::TemplateSource::describe)
        );
        println!("  reference_kl        {}", case.reference_kl.is_some());
        println!("  template entries    {}", case.template.len());
        println!(
            "  REGISTER pose tpl   present={} source={:?} n_bp={} open={} closed={}",
            rt.template.is_some(),
            rt.source,
            rt.n_bp,
            rt.open.len(),
            rt.closed.len()
        );
        // The template's rest lengths at full precision, and the SOLVE model built
        // under coax_off - that is where a 0.16 energy gap must originate if the
        // motif itself agrees to 1e-15.
        let rests: Vec<f64> = case.template.iter().map(|e| e.rest_nm).collect();
        println!("  template rest sum   {:.17e}", rests.iter().sum::<f64>());
        println!("  template rest[0..3] {:?}", &rests[..3]);
        let flags = coax_off_flags();
        let pos_built = case.pos_built.clone();
        let mut st = rnatwine_core::pipeline::AssemblyState::default();
        rnatwine_core::pipeline::build_solve_model(&mut case, &flags, &mut st)
            .expect("assemble under coax_off");
        let m = &mut case.model;
        let eg = m.energy_gradient_full(&pos_built, false, false);
        println!("  SOLVE model edges   {}", m.stretch.len());
        println!(
            "  sum rest            {:.17e}",
            m.stretch.rest_len.iter().sum::<f64>()
        );
        println!(
            "  sum k               {:.17e}",
            m.stretch.k_edge.iter().sum::<f64>()
        );
        println!("  E at built          {:.17e}", eg.energy);
    }
}

/// `coax_off.toml`'s flags, read from the shipped file rather than transcribed.
fn coax_off_flags() -> rnatwine_core::config::Flags {
    let p = rnatwine_app::loader::repo_root()
        .join("RNAtwine")
        .join("configs")
        .join("coax_off.toml");
    let mut f = rnatwine_core::config::Config::load(&p).expect("coax_off.toml").flags;
    f.kl_diag_scale = Some(4.0);
    f
}
