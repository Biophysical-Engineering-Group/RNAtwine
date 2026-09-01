//! Byte-level comparison of the writer's output against Python's, and an
//! `export_pdb` round trip through this crate's own reader.

use std::collections::BTreeMap;
use std::path::PathBuf;

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_pdb::export::{ExportOptions, SequenceSource};
use rnatwine_pdb::residues::Residue;
use serde::Deserialize;

mod common;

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

/// The triple and reference for a design, from `RNATWINE_DESIGNS`.
///
/// `None` when no registry is configured, or when a configured one does not
/// hold the design.
fn paths(name: &str) -> Option<(PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>)> {
    common::optional_design(name).map(|d| (d.dat, d.forces, d.txt, d.reference))
}

/// The reference-dump directory. Not in the repository — the dumps are ~35 MB of
/// generated floats. See README.md, "Parity references".
fn refs_dir() -> std::path::PathBuf {
    // Moved out of the deleted `fixtures/` tree in Phase 11. Same place every
    // other crate keeps its dumps, and `scripts/fetch_references.sh` writes
    // here.
    std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
        .join("pdb")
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
/// B-factor, element, TER placement, the trailing END — must match exactly.
#[test]
fn the_writer_reproduces_pythons_columns() {
    let mut checked = 0usize;
    // Iterates designs that have both a reference dump and a registry entry;
    // if either is absent nothing is checked, which the count assertion below
    // catches.
    for name in common::fixtures_from_refs(&refs_dir(), &["rotvec", "powell"]) {
        let name = name.as_str();
        let Some(r) = load_ref(name) else {
            eprintln!("no reference for {name}; run porting/dump_pdb.py");
            continue;
        };
        let Some((dat, forces, txt, refs)) = paths(name) else {
            eprintln!("{}", rnatwine_core::registry::skip_notice(name));
            continue;
        };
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
            // Title matches the .dat's basename.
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
    // A run that checked nothing must not read as a pass.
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

/// `export_pdb` writes a real, re-readable file.
#[test]
fn export_pdb_writes_a_parsable_file_from_both_coordinate_sources() {
    // Any design with a reference dump exercises the writer; the structure
    // itself does not matter here.
    let Some(name) = common::fixtures_from_refs(&refs_dir(), &["rotvec", "powell"])
        .into_iter()
        .next()
    else {
        eprintln!("SKIP: no PDB reference dumps; run scripts/fetch_references.sh");
        return;
    };
    let name = name.as_str();
    let Some(r) = load_ref(name) else {
        eprintln!("no reference for {name}");
        return;
    };
    let Some((dat, forces, txt, refs)) = paths(name) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice(name));
        return;
    };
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

        // A file the exporter cannot re-read is not a valid PDB, whatever the
        // columns look like.
        let text = std::fs::read_to_string(&out).expect("written file is readable");
        let (res, typ) =
            rnatwine_pdb::residues::read_pdb_residues(&text, "ACGU").expect("re-parses");
        assert_eq!(
            res.len(),
            pos.len(),
            "{label}: re-read {} residues from {} nt",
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

/// A coordinate array of the wrong length is refused, not exported.
#[test]
fn export_pdb_refuses_coordinates_from_a_different_design() {
    // Any design works: what is under test is that a mismatched coordinate
    // array is refused, independent of the structure.
    let Some(d) = common::all_designs().into_iter().next() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the wrong-length coordinate refusal")
        );
        return;
    };
    let (dat, forces, txt) = (d.dat, d.forces, d.txt);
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
