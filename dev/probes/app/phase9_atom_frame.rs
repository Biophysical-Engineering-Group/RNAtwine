//! Do the ball-and-stick atoms sit where the coarse nucleotides sit?
//!
//! The Phase 9 renders showed the nanopore's coarse view centred and horizontal
//! while its atomistic view came out vertical and off-centre. Either the atoms are
//! in a different frame from the relaxed coarse positions — in which case
//! ball-and-stick would draw a correct-looking structure in the wrong place, which
//! is worse than drawing nothing — or the framing differs for an innocent reason.
//! This measures it: per-residue distance between each atom group's centroid and
//! the coarse position it claims to belong to.

use rnatwine_app::session::{self, DesignFiles};
use rnatwine_core::config::Flags;

fn main() {
    let root = rnatwine_app::loader::repo_root();
    for name in ["3HT", "Nanopore_8H_bKL"] {
        let dat = root.join("Pyfurnace_revised").join(name).join(format!("{name}.dat"));
        let files = DesignFiles::discover(&dat).expect("triple");
        let solved = session::solve_blocking(&files, &Flags::adopted(), None, None)
            .expect("solve")
            .expect("no observer");
        let b = session::atomistic_for(&solved.files, &solved.case, &solved.pos).expect("atoms");
        let s = &b.structure;

        // Group atoms by the residue index they carry, and compare each group's
        // centroid against the coarse position for that residue.
        let n_nt = solved.pos.len();
        let mut sum = vec![[0.0f64; 3]; n_nt];
        let mut cnt = vec![0usize; n_nt];
        let mut out_of_range = 0usize;
        for a in &s.atoms {
            let r = a.residue as usize;
            if r >= n_nt {
                out_of_range += 1;
                continue;
            }
            for k in 0..3 {
                sum[r][k] += f64::from(a.pos[k]);
            }
            cnt[r] += 1;
        }
        let mut worst = 0.0f64;
        let mut mean = 0.0f64;
        let mut n = 0usize;
        for r in 0..n_nt {
            if cnt[r] == 0 {
                continue;
            }
            let c = [
                sum[r][0] / cnt[r] as f64,
                sum[r][1] / cnt[r] as f64,
                sum[r][2] / cnt[r] as f64,
            ];
            let p = solved.pos.row(r);
            let d = ((c[0] - p[0]).powi(2) + (c[1] - p[1]).powi(2) + (c[2] - p[2]).powi(2)).sqrt();
            worst = worst.max(d);
            mean += d;
            n += 1;
        }
        // And the overall centroids and extents, which is what a camera frames.
        let acen = {
            let mut m = [0.0f64; 3];
            for a in &s.atoms {
                for k in 0..3 {
                    m[k] += f64::from(a.pos[k]);
                }
            }
            m.map(|x| x / s.atoms.len() as f64)
        };
        let ccen = {
            let mut m = [0.0f64; 3];
            for r in 0..n_nt {
                let p = solved.pos.row(r);
                for k in 0..3 {
                    m[k] += p[k];
                }
            }
            m.map(|x| x / n_nt as f64)
        };
        println!("=== {name} ({n_nt} nt, {} atoms) ===", s.atoms.len());
        println!("  residues with atoms       {n}/{n_nt}");
        println!("  atoms with a bad residue  {out_of_range}");
        println!("  centroid coarse           [{:.3}, {:.3}, {:.3}]", ccen[0], ccen[1], ccen[2]);
        println!("  centroid atoms            [{:.3}, {:.3}, {:.3}]", acen[0], acen[1], acen[2]);
        println!(
            "  centroid offset           {:.4} nm",
            ((acen[0] - ccen[0]).powi(2) + (acen[1] - ccen[1]).powi(2) + (acen[2] - ccen[2]).powi(2))
                .sqrt()
        );
        println!("  per-residue offset  mean  {:.4} nm   worst {:.4} nm", mean / n as f64, worst);

        // EXTENTS. The camera frames a bounding box, so if the two views look
        // differently oriented with the same camera, their boxes must differ.
        let mut amin = [f64::INFINITY; 3];
        let mut amax = [f64::NEG_INFINITY; 3];
        for a in &s.atoms {
            for k in 0..3 {
                amin[k] = amin[k].min(f64::from(a.pos[k]));
                amax[k] = amax[k].max(f64::from(a.pos[k]));
            }
        }
        let mut cmin = [f64::INFINITY; 3];
        let mut cmax = [f64::NEG_INFINITY; 3];
        for r in 0..n_nt {
            let q = solved.pos.row(r);
            for k in 0..3 {
                cmin[k] = cmin[k].min(q[k]);
                cmax[k] = cmax[k].max(q[k]);
            }
        }
        println!(
            "  extent coarse  x {:.2} y {:.2} z {:.2}",
            cmax[0] - cmin[0],
            cmax[1] - cmin[1],
            cmax[2] - cmin[2]
        );
        println!(
            "  extent atoms   x {:.2} y {:.2} z {:.2}",
            amax[0] - amin[0],
            amax[1] - amin[1],
            amax[2] - amin[2]
        );
        // And what the SCENE reports, which is what the camera actually reads.
        let scene = rnatwine_app::scene::build_scene(
            &solved.files.name,
            &solved.case,
            &solved.pos,
            &solved.report,
            solved.energy,
            &solved.per_vertex,
            &[],
        );
        println!(
            "  scene bounds   centre [{:.2}, {:.2}, {:.2}] radius {:.2}",
            scene.bounds.centre()[0], scene.bounds.centre()[1], scene.bounds.centre()[2],
            scene.bounds.radius()
        );
    }
}
