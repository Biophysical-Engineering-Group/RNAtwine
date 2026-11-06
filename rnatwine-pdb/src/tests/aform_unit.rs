use super::*;
use rnatwine_core::io::elastic_build::Configuration;
use rnatwine_core::io::pyfurnace_pk::{KissingLoop, PseudoknotFile};
use rnatwine_core::model::build::{build_case_from, CaseInputs, CaseOptions};

/// A 12-nt bulge whose last seven (9-15) kiss a 10-nt hairpin loop (38-44), built as a case
/// under `family`, with the loop's 14 sites moved onto an ideal A-form duplex so it is formed.
fn bulge_to_hairpin(family: &str) -> (RelaxationCase, Vec<Vec3>) {
    let db = "((((............((((....))))))))((((..........))))";
    let n = db.len();
    let mut pairs = Vec::new();
    let mut open = Vec::new();
    for (i, c) in db.chars().enumerate() {
        match c {
            '(' => open.push(i),
            ')' => pairs.push((open.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    let kl = KissingLoop::from_ranges("1", (9, 15), (38, 44), -6.0, 1.0);
    pairs.extend(kl.pairs.iter().copied());
    pairs.sort_unstable();
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = i as f64 * 0.6;
            [1.2 * t.cos(), 1.2 * t.sin(), 0.35 * i as f64]
        })
        .collect();
    let com = rnatwine_core::geom::Positions::from_rows(&rows);
    let inputs = CaseInputs {
        conf: Configuration {
            com: com.clone(),
            a1: com.clone(),
            a3: com,
            box_size: [100.0, 100.0, 100.0],
            time: 0.0,
        },
        pairs,
        pkf: PseudoknotFile {
            kissing_loops: vec![kl.clone()],
            sequence: Some("A".repeat(n)),
            structure: Some(db.to_string()),
            ..Default::default()
        },
        strands: rnatwine_core::model::Strands::single(n),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
        junction_kept: Vec::new(),
    };
    let opts = CaseOptions { kl_family: family.into(), ..CaseOptions::new() };
    let case = build_case_from(&inputs, &opts).expect("builds");
    let mut at: Vec<Vec3> = rows.iter().map(|p| [10.0 * p[0], 10.0 * p[1], 10.0 * p[2]]).collect();
    let s = rnatwine_core::model::duplex_join::sites(7).expect("sites");
    for (k, &(a, b)) in kl.pairs.iter().enumerate() {
        at[a] = [10.0 * s[k][0], 10.0 * s[k][1], 10.0 * s[k][2] + 40.0];
        at[b] = [10.0 * s[7 + k][0], 10.0 * s[7 + k][1], 10.0 * s[7 + k][2] + 40.0];
    }
    (case, at)
}

#[test]
fn a_declared_loop_is_the_a_form_pass_s_and_no_deposit_unit_s() {
    let (case, at) = bulge_to_hairpin("1:aform");
    assert!(is_aform(&case, "1"));
    assert_eq!(aform_keys(&case), BTreeSet::from(["1".to_string()]));
    // Undeclared, the same seven-pair loop is the KL120 unit's, by its length.
    let (plain, _) = bulge_to_hairpin("");
    assert!(!is_aform(&plain, "1") && aform_keys(&plain).is_empty());
    assert_eq!(crate::kl::kl120_keys(&plain), BTreeSet::from(["1".to_string()]));
    assert!(crate::kl::kl120_keys(&case).is_empty(), "the KL120 unit leaves it out");
    let seq: Vec<char> = "A".repeat(at.len()).chars().collect();
    let opts = crate::export::ExportOptions::default();
    let (placed, rep) = crate::export::export(&case, &at, &seq, &opts).expect("exports");
    assert_eq!((rep.n_aform_units, rep.n_kl120_units, rep.n_hih_units), (14, 0, 0));
    let p = rep.kl_report.iter().find(|p| p.key == "1").expect("a placement");
    assert_eq!((p.unit, p.n_nt, p.skipped_gap_ang), (UNIT, 14, None));
    for &(a, b) in &case.kissing_loops[0].pairs {
        assert!(placed.contains_key(&a) && placed.contains_key(&b), "{a}-{b}");
    }
    let (_, rep) = crate::export::export(&plain, &at, &seq, &opts).expect("exports");
    // Undeclared, the 2BJ2 core as before: the 14 loop nucleotides and the hairpin's closing
    // pair (a bulge strand is closed by no pair of its own).
    assert_eq!((rep.n_aform_units, rep.n_kl120_units), (0, 16));
}

#[test]
fn an_open_declared_loop_is_left_to_the_later_passes() {
    let (case, mut at) = bulge_to_hairpin("1:aform");
    let (a, b) = case.kissing_loops[0].pairs[3];
    at[b] = [at[a][0] + 30.0, at[a][1], at[a][2]];
    let (got, rep) = place_aform_units(&case, &at, |_| panic!("an open loop is not fitted"))
        .expect("nothing to fit");
    assert!(got.is_empty());
    assert_eq!(rep.len(), 1);
    assert!(rep[0].skipped_gap_ang.is_some_and(|g| g > KL_FORMED_GAP_MAX_ANG), "{:?}", rep[0]);
}
