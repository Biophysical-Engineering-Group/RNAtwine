use super::*;
use crate::model::build::Strand;
use crate::model::helixfit::duplex_rests;

#[test]
fn a_duplex_join_of_any_length_is_caged_at_the_stems_a_form_rests() {
    let rests = duplex_rests(HelixParams::default());
    for n in 2..=12 {
        let t = loop_template(n).expect("any length");
        assert_eq!(t.len(), n * (2 * n - 1), "all pairs of {n} bp");
        // Rungs first, then each step's two diagonals, as the library's entries are ordered.
        for (k, e) in t.iter().take(n).enumerate() {
            assert_eq!((e.a, e.b), ((Strand::I, k), (Strand::J, k)));
            assert!((e.rest_nm - rests.rung_nm).abs() < 1e-12, "rung {k} of {n}");
        }
        for k in 0..n - 1 {
            let (d1, d2) = (&t[n + 2 * k], &t[n + 2 * k + 1]);
            assert!((d1.rest_nm - rests.diagonal_t_nm).abs() < 1e-12, "diagonal i -> j-1");
            assert!((d2.rest_nm - rests.diagonal_b_nm).abs() < 1e-12, "diagonal i+1 -> j");
        }
    }
}

#[test]
fn a_duplex_join_s_register_and_formed_test_are_its_own_length() {
    for n in [5, 6, 7, 8, 9, 10] {
        let r = refs(n).expect("any length");
        assert_eq!(r.source, SOURCE);
        assert_eq!(r.register_template.len(), 2 * n);
        let c = crate::linalg::mean(&r.register_template);
        assert!(c.iter().all(|x| x.abs() < 1e-12), "the register template is centred");
        assert_eq!(r.twist_profile_deg.len(), n);
        assert!(r.twist_profile_deg[0].abs() < 1e-9);
        // The cumulative rung angle grows a turn's worth along the duplex until it folds back
        // past 180 degrees.
        assert!(r.twist_profile_deg[1] > 25.0 && r.twist_profile_deg[1] < 40.0);
        let rests = duplex_rests(HelixParams::default());
        assert!((r.rung_nm - rests.rung_nm).abs() < 1e-12);
    }
    // Lengths the kissing-loop library refuses are described here.
    assert!(crate::model::kl_library::check_loop_size("x", 9).is_err());
    assert!(refs(9).is_ok() && loop_template(10).is_ok());
}

#[test]
fn the_a_form_family_scores_on_the_duplex_join_s_geometry_under_its_own_source() {
    for n in 1..=9 {
        let (a, j) = (aform_refs(n).expect("any length"), refs(n).expect("any length"));
        assert_eq!((a.source, j.source), (AFORM_SOURCE, SOURCE));
        assert_eq!(MotifRefs { source: SOURCE, ..a.clone() }, j, "{n}");
        assert_eq!(
            (a.hairpin, a.twist_tol_deg),
            (None, None),
            "either end alike, default tolerance"
        );
    }
    assert_ne!(AFORM_SOURCE, SOURCE);
}
