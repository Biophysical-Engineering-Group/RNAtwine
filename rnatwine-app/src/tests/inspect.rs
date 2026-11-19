use super::*;
use rnatwine_run::camera::Bounds;
use rnatwine_run::scene::{Bond, KlUnit, ReportSummary};

/// Two strands of four, 0-3 and 4-7, paired antiparallel (0-7, 1-6, 2-5, 3-4), with a
/// crossover-free nick between them and one hard clash.
fn duplex() -> Scene {
    let n = 8;
    let pos: Vec<[f32; 3]> = (0..n)
        .map(|i| if i < 4 { [i as f32 * 0.6, 0.0, 0.0] } else { [(7 - i) as f32 * 0.6, 1.8, 0.0] })
        .collect();
    let mut bonds = vec![];
    for (i, j) in [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7)] {
        bonds.push(Bond { i, j, kind: BondKind::Backbone, kl: None });
    }
    for (i, j) in [(0, 7), (1, 6), (2, 5), (3, 4)] {
        bonds.push(Bond { i, j, kind: BondKind::Rung, kl: None });
    }
    Scene {
        name: "duplex".into(),
        frame: rnatwine_run::camera::CanonicalFrame {
            pos: rnatwine_core::geom::Positions::from_rows(&[]),
            flips: [1.0; 3],
            reference_nt: [None; 3],
            centre: [0.0; 3],
            axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        },
        n_nt: n,
        pos: pos.clone(),
        pos_built: pos.clone(),
        backbone_bonds: vec![],
        bonds,
        kl_units: Vec::<KlUnit>::new(),
        bkl_units: vec![],
        kl_of: vec![None; n],
        stack_of: vec![0; n],
        strain: vec![0.5; n],
        strain_sum: 4.0,
        energy_total: 4.0,
        bend_change_deg: vec![1.5; n],
        bend_unmeasured: vec![false; n],
        displacement_nm: vec![0.25; n],
        displacement_rank: vec![0.5; n],
        strand_frac: vec![0.0; n],
        rmsf_nm: Vec::new(),
        rmsf_undetermined: Vec::new(),
        rmsf_range: (0.0, 0.0),
        reference_ang: Vec::new(),
        reference_cap_ang: 1.0,
        copy_starts: Vec::new(),
        copy_joins: Vec::new(),
        displacement_spread: 0.0,
        clashes: vec![
            rnatwine_core::analysis::report::Clash { i: 1, j: 5, d_nm: 0.40 },
            rnatwine_core::analysis::report::Clash { i: 1, j: 4, d_nm: 0.20 },
        ],
        report_summary: ReportSummary {
            energy: 4.0,
            termination: "converged".into(),
            termination_label: "converged".into(),
            stalled: false,
            n_iter: 1,
            kl_formed: (0, 0),
            kl_unpaired: 0,
            kl_unpaired_partner_in_structure: 0,
            n_clashes: 1,
            n_contacts_soft: 0,
            rmsd_nm: 0.0,
            stacks: (0, 1),
            winding_defects: 0,
            closest_nonbonded_nm: 0.3,
        },
        bounds: Bounds::of(&pos),
        frame_flips: [1.0; 3],
        frame_reference_nt: [None; 3],
    }
}

#[test]
fn pairs_are_classed_by_their_two_bases() {
    assert_eq!(pair_class('G', 'C'), Some(WATSON_CRICK));
    assert_eq!(pair_class('u', 'A'), Some(WATSON_CRICK));
    assert_eq!(pair_class('U', 'G'), Some(WOBBLE));
    assert_eq!(pair_class('A', 'G'), Some("non-canonical"));
    assert_eq!(pair_class('N', 'C'), None, "a placeholder base is not classed");
}

#[test]
fn puckers_and_glycosidic_torsions_are_named_by_their_sectors() {
    assert_eq!(pucker_name(18.0), "C3'-endo");
    assert_eq!(pucker_name(162.0), "C2'-endo");
    assert_eq!(pucker_name(359.0), "C2'-exo");
    assert_eq!(pucker_family(18.0), "north");
    assert_eq!(pucker_family(350.0), "north");
    assert_eq!(pucker_family(162.0), "south");
    assert_eq!(pucker_family(90.0), "between");
    assert_eq!(chi_name(-158.0), "anti");
    assert_eq!(chi_name(60.0), "syn");
}

#[test]
fn a_torsion_is_positive_when_the_far_bond_turns_clockwise() {
    // Seen along b -> c, the near bond along +x and the far one along +y: +90 (IUPAC).
    let t = dihedral_deg([1.0, 0.0, 0.0], [0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 1.0]);
    assert!((t - 90.0).abs() < 1e-9, "{t}");
    let t = dihedral_deg([1.0, 0.0, 0.0], [0.0; 3], [0.0, 0.0, 1.0], [0.0, -1.0, 1.0]);
    assert!((t + 90.0).abs() < 1e-9, "{t}");
}

/// A pyrimidine-shaped ring of six atoms, radius 1.4 A, in the plane `z = h`, turned by `tilt`
/// degrees about the x axis.
fn ring_residue(h: f64, tilt: f64, names: &[&str]) -> rnatwine_pdb::residues::Residue {
    let (s, c) = tilt.to_radians().sin_cos();
    names
        .iter()
        .enumerate()
        .map(|(k, n)| {
            let a = k as f64 * std::f64::consts::TAU / names.len() as f64;
            let (x, y) = (1.4 * a.cos(), 1.4 * a.sin());
            ((*n).to_string(), [x, y * c, y * s + h])
        })
        .collect()
}

#[test]
fn bases_stack_when_their_rings_are_close_and_parallel() {
    let names = ["N1", "C2", "N3", "C4", "C5", "C6"];
    let a = ring_residue(0.0, 0.0, &names);
    let b = ring_residue(3.4, 0.0, &names);
    let s = stacking(&a, &b, 1).expect("both rings complete");
    assert!((s.centroid_ang - 3.4).abs() < 1e-9 && s.angle_deg < 1e-6);
    assert!(s.stacked());
    let tilted = stacking(&a, &ring_residue(3.4, 50.0, &names), 1).expect("rings");
    assert!((tilted.angle_deg - 50.0).abs() < 1e-6, "{}", tilted.angle_deg);
    assert!(!tilted.stacked(), "a ring 50 degrees off does not stack");
    assert!(!stacking(&a, &ring_residue(6.0, 0.0, &names), 1).expect("rings").stacked());
    // Atom names in star notation read the same.
    let starred: rnatwine_pdb::residues::Residue = vec![("C1*".into(), [1.0, 2.0, 3.0])];
    assert_eq!(atom(&starred, "C1'"), Some([1.0, 2.0, 3.0]));
}

#[test]
fn the_report_places_a_nucleotide_on_its_strand_and_against_its_partner() {
    let s = duplex();
    let seq: Vec<char> = "GACUAGUC".chars().collect();
    let r = report(&s, &s.pos, 1, &seq, None, None).expect("in range");
    assert_eq!(r.base, Some('A'));
    assert_eq!(r.strand, Some(StrandPlace { strand: 1, strands: 2, place: 2, len: 4 }));
    assert_eq!(r.prime5.map(|x| (x.nt, x.base, x.crossover)), Some((0, Some('G'), false)));
    assert_eq!(r.prime3.map(|x| x.nt), Some(2));
    let p = r.partner.expect("paired");
    assert_eq!(
        (p.nt, p.base, p.kind, p.class),
        (6, Some('U'), PairKind::BasePair, Some(WATSON_CRICK))
    );
    assert!((p.dist_nm - 1.8).abs() < 1e-5);
    assert_eq!(r.stack, Some((0, 8)));
    // The strand 5' to 3' with the nucleotide bracketed, and its partners beneath, 3' to 5'.
    assert_eq!(r.window.strand, "5'        G [A] C  U     3'");
    assert_eq!(r.window.marks, "          |  |  |  |    ");
    assert_eq!(r.window.partners, "3'        C [U] G  A     5'");
    // Nearest first; hard only under the report's own threshold.
    assert_eq!(r.contacts, vec![(4, 0.20, true), (5, 0.40, false)]);
    // How far it moved; no fluctuation until that is computed.
    assert_eq!(r.model, vec![("Moved", "0.25 nm".to_string())]);
    assert!(r.conformation.is_none(), "no atoms, no conformation");
    // An end has one neighbor, and a nucleotide out of range has no report.
    let end = report(&s, &s.pos, 0, &seq, None, None).expect("in range");
    assert!(end.prime5.is_none() && end.prime3.is_some());
    assert!(report(&s, &s.pos, 8, &seq, None, None).is_none());
    // Without a sequence the bases are unknown and the pair is not classed.
    let blind = report(&s, &s.pos, 1, &[], None, None).expect("in range");
    assert_eq!((blind.base, blind.partner.and_then(|p| p.class)), (None, None));
}
