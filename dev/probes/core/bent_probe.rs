//! Localise where `build_bent` diverges from Python: twist, or bend.
//!
//! ```text
//! cargo run --release -p rnatwine-core --example bent_probe
//! ```

use rnatwine_core::analysis::helixfit as ahf;
use rnatwine_core::geom::Positions;

fn main() {
    let seq = "GCGCAUGCGC";
    let ps = ahf::pad(seq);
    let d = ahf::build_duplex(&ps).unwrap();
    println!("padded seq {ps}, {} atoms", d.len());
    println!("duplex[0]  {:?}", d.xyz[0]);

    let tw = ahf::apply_twist(&d.xyz, &d.strand, &d.resnum, ps.chars().count(), 0.5);
    println!("twisted[0] {:?}   (python [-1.31705408, 1.21017225, -13.55531227])", tw[0]);
    let c = rnatwine_core::linalg::mean(&tw);
    println!("twisted centroid {c:?}   (python [-18.27105719, 0.54094145, -15.67149422])");

    let scale = ps.chars().count() as f64 / seq.chars().count() as f64;
    let bent = rnatwine_core::model::bending::apply_bend(
        &Positions::from_rows(&tw),
        40.0 * scale,
        0.35,
        30.0,
        60.0,
        None,
        rnatwine_core::model::bending::RISE_ANG,
    )
    .unwrap();
    let brows: Vec<[f64; 3]> = bent.rows().collect();
    println!("bent[0]    {:?}   (python [-2.51641376, -3.15226614, -8.94551813])", brows[0]);
    let cb = rnatwine_core::linalg::mean(&brows);
    println!("bent centroid {cb:?}   (python [-18.8478486, -3.23076976, -10.33126962])");
}