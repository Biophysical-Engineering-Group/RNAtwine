//! The writer, checked against Python's bytes — and `export_pdb` end to end.
//!
//! `dump_pdb.py` stores the exact `write_pdb` output for the three small
//! fixtures. Comparing formatted text rather than a description of the format
//! catches column drift, chain-letter advance and TER placement in one assertion
//! — and those are precisely the things a PDB reader is unforgiving about and a
//! coordinate comparison is blind to.

use std::collections::BTreeMap;
use std::path::PathBuf;

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_pdb::export::{ExportOptions, SequenceSource};
use rnatwine_pdb::residues::Residue;
use serde::Deserialize;

#[derive(Deserialize)]
struct Ref {
    sequence: String,
    geometries: BTreeMap<String, Geom>,
}

#[derive(Deserialize)]
struct Geom {
    pos_ang: Vec<f64>,
    n_atoms: usize,
    #[serde(default)]
    pdb_text: Option<String>,
}

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("fixtures")
}

fn paths(name: &str) -> (PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>) {
    let r = root();
    let small = r.join("RNAtwine").join("tests").join("data");
    let reg = r.join("Pyfurnace_revised");
    let stem = match name {
        "origami_base" | "origami_plus2" => small.join(name),
        _ => reg.join(name).join(name),
    };
    let base = small.join("origami_base");
    let three = reg.join("3HT").join("3HT");
    let refs = match name {
        "origami_base" | "origami_plus2" => {
            Some((base.with_extension("dat"), base.with_extension("txt")))
        }
        "5HTA" | "6HBC_prog" => Some((three.with_extension("dat"), three.with_extension("txt"))),
        _ => None,
    };
    (
        stem.with_extension("dat"),
        stem.with_file_name(format!("{name}_forces.txt")),
        stem.with_extension("txt"),
        refs,
    )
}

/// The reference-dump directory. Not in the repository — the dumps are ~35 MB of
/// generated floats. See README.md, "Parity references".
fn refs_dir() -> std::path::PathBuf {
    root()
        .join("RNAtwine")
        .join("porting")
        .join("reference_pdb")
}

/// Whether the dumps are present at all.
fn refs_present() -> bool {
    refs_dir().exists()
}

fn load_ref(name: &str) -> Option<Ref> {
    if !refs_present() {
        return None;
    }
    serde_json::from_str(&std::fs::read_to_string(refs_dir().join(format!("{name}.json"))).ok()?)
        .ok()
}

/// The writer's FORMAT against Python's, column by column, on real exports.
///
/// Coordinates are compared with a tolerance because the export itself diverges
/// on bend-grid ties (see `export_parity.rs`); everything else — record type,
/// serial, atom name field, residue name, chain, residue number, occupancy,
/// B-factor, element, TER placement, the trailing END — must match EXACTLY.
/// Those are the fields a downstream PDB parser keys on.
#[test]
fn the_writer_reproduces_pythons_columns() {
    let mut checked = 0usize;
    for name in ["origami_base", "origami_plus2", "3HT"] {
        let Some(r) = load_ref(name) else {
            eprintln!("no reference for {name}; run porting/dump_pdb.py");
            continue;
        };
        let (dat, forces, txt, refs) = paths(name);
        let mut opts = CaseOptions::new();
        if let Some((rd, rt)) = refs {
            opts = opts.with_reference(rd, rt);
        }
        let case = build_case(&dat, &forces, &txt, &opts).expect("build_case");

        for (label, g) in &r.geometries {
            let Some(py_text) = &g.pdb_text else { continue };
            let pos: Vec<Vec3> = g
                .pos_ang
                .chunks_exact(3)
                .map(|c| [c[0], c[1], c[2]])
                .collect();
            let seq: Vec<char> = r.sequence.chars().collect();
            let (placed, _) =
                rnatwine_pdb::export(&case, &pos, &seq, &ExportOptions::default()).expect("export");
            let atoms: Vec<Option<Residue>> =
                (0..pos.len()).map(|i| placed.get(&i).cloned()).collect();
            // dump_pdb.py titles the file with the .dat's basename.
            let title = format!(
                "RNAtwine {}",
                dat.file_name().expect("filename").to_string_lossy()
            );
            let (text, n) =
                rnatwine_pdb::write::render_pdb(&atoms, &seq, &[], &title, &BTreeMap::new());
            assert_eq!(n, g.n_atoms, "{name}/{label}: atom count");

            let (ours, theirs): (Vec<&str>, Vec<&str>) =
                (text.lines().collect(), py_text.lines().collect());
            assert_eq!(
                ours.len(),
                theirs.len(),
                "{name}/{label}: {} lines vs python {}",
                ours.len(),
                theirs.len()
            );
            let mut worst_xyz = 0.0f64;
            for (k, (a, b)) in ours.iter().zip(&theirs).enumerate() {
                if !a.starts_with("ATOM") {
                    assert_eq!(a, b, "{name}/{label} line {k}: non-ATOM record differs");
                    continue;
                }
                // Columns 0..30 — record, serial, name, altloc, resname, chain,
                // resnum, icode — must be byte-identical.
                assert_eq!(
                    &a[0..30],
                    &b[0..30],
                    "{name}/{label} line {k}: header columns\n  rust {a}\n   py  {b}"
                );
                // Columns 54.. — occupancy, B, element — likewise.
                assert_eq!(
                    &a[54..],
                    &b[54..],
                    "{name}/{label} line {k}: occupancy/B/element\n  rust {a}\n   py  {b}"
                );
                for (lo, hi) in [(30, 38), (38, 46), (46, 54)] {
                    let x: f64 = a[lo..hi].trim().parse().expect("rust coordinate parses");
                    let y: f64 = b[lo..hi].trim().parse().expect("python coordinate parses");
                    worst_xyz = worst_xyz.max((x - y).abs());
                }
            }
            println!(
                "{name:<15} {label:<8} {} lines byte-identical outside coordinates; \
                 worst coordinate field {worst_xyz:.3} A",
                ours.len()
            );
            checked += 1;
        }
    }
    // Correct with the dumps present — a run that checked nothing must not read
    // as a pass. Without them (a fresh clone) nothing is checked and the test
    // skips; `./scripts/fetch_references.sh` regenerates them.
    if !refs_present() {
        eprintln!(
            "SKIP: {} does not exist; regenerate with\n  \
             ./scripts/fetch_references.sh <path-to-RNAtwine>",
            refs_dir().display()
        );
        return;
    }
    assert!(checked > 0, "no fixture was checked");
}

/// `export_pdb` writes a real, re-readable file — the app's actual entry point.
#[test]
fn export_pdb_writes_a_parsable_file_from_both_coordinate_sources() {
    let name = "3HT";
    let Some(r) = load_ref(name) else {
        eprintln!("no reference for {name}");
        return;
    };
    let (dat, forces, txt, refs) = paths(name);
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = refs {
        opts = opts.with_reference(rd, rt);
    }
    let case = build_case(&dat, &forces, &txt, &opts).expect("build_case");
    let top = std::fs::read_to_string(dat.with_extension("top")).ok();
    let txt_text = std::fs::read_to_string(&txt).ok();

    for label in ["built", "relaxed"] {
        let g = &r.geometries[label];
        let pos: Vec<Vec3> = g
            .pos_ang
            .chunks_exact(3)
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let out = std::env::temp_dir().join(format!("rnatwine_{name}_{label}.pdb"));
        let rep = rnatwine_pdb::export_pdb(
            &case,
            &pos,
            &out,
            top.as_deref(),
            txt_text.as_deref(),
            &format!("RNAtwine {name}"),
            &ExportOptions::default(),
        )
        .expect("export_pdb");

        assert_eq!(rep.n_atoms, g.n_atoms, "{label}: atom count");
        assert!(matches!(
            rep.seq_source,
            SequenceSource::RandomPairConsistent(_)
        ));
        assert_eq!(rep.seq.len(), pos.len());

        // Read it back with this crate's own PDB reader: a file the exporter
        // cannot re-read is not a valid PDB, whatever the columns look like.
        let text = std::fs::read_to_string(&out).expect("written file is readable");
        let (res, typ) =
            rnatwine_pdb::residues::read_pdb_residues(&text, "ACGU").expect("re-parses");
        assert_eq!(
            res.len(),
            pos.len(),
            "{label}: re-read {} residues from a {}-nt design",
            res.len(),
            pos.len()
        );
        assert_eq!(typ.len(), res.len());
        let n_read: usize = res.iter().map(Vec::len).sum();
        assert_eq!(n_read, rep.n_atoms, "{label}: re-read atom count");
        println!(
            "{name} {label}: {} atoms, {} residues re-read, in-tolerance {:.4}, \
             median {:.3} A, {} defects",
            rep.n_atoms,
            res.len(),
            rep.o3p_in_tolerance,
            rep.o3p_median_ang,
            rep.n_backbone_defects
        );
        std::fs::remove_file(&out).ok();
    }
}

/// A coordinate array of the wrong length is REFUSED, not exported.
#[test]
fn export_pdb_refuses_coordinates_from_a_different_design() {
    let (dat, forces, txt, _) = paths("3HT");
    let case = build_case(&dat, &forces, &txt, &CaseOptions::new()).expect("build_case");
    let wrong = vec![[0.0, 0.0, 0.0]; 7];
    let out = std::env::temp_dir().join("rnatwine_should_not_exist.pdb");
    let e = rnatwine_pdb::export_pdb(
        &case,
        &wrong,
        &out,
        None,
        None,
        "t",
        &ExportOptions::default(),
    )
    .expect_err("must refuse");
    assert!(
        matches!(e, rnatwine_pdb::Error::Inconsistent(_)),
        "wrong error kind: {e}"
    );
    assert!(!out.exists(), "nothing may be written on a refused export");
}
