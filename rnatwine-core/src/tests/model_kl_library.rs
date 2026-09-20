use super::*;
use crate::model::kissing_loop::template_span;

#[test]
fn every_entry_declares_the_length_its_geometry_describes() {
    assert_eq!(lengths(), vec![6, 7]);
    for e in &KL_MOTIFS {
        assert_eq!(template_span(&(e.loop_template)()), e.n_bp, "{}", e.source);
        assert_eq!((e.loop_template)().len(), e.n_bp * (2 * e.n_bp - 1), "{}", e.source);
        assert_eq!((e.register_template)().len(), 2 * e.n_bp, "{}", e.source);
        assert_eq!((e.twist_profile_deg)().len(), e.n_bp, "{}", e.source);
        assert!((e.rung_nm)() > 0.9 && (e.rung_nm)() < 1.2, "{}", e.source);
        assert_eq!(e.n_sites, 2 * e.n_bp + 4 + 4 * usize::from(e.n_flank > 0), "{}", e.source);
    }
    // Source labels are what a report prints, so they must be distinct.
    let mut s: Vec<&str> = KL_MOTIFS.iter().map(|e| e.source).collect();
    s.sort_unstable();
    s.dedup();
    assert_eq!(s.len(), KL_MOTIFS.len());
}

#[test]
fn selection_is_by_length_and_the_shorter_loop_truncates_the_entry_that_covers_it() {
    assert_eq!(exact(6).expect("6-bp entry").deposit, "7PTQ");
    assert_eq!(exact(7).expect("7-bp entry").deposit, "1BJ2");
    assert!(exact(5).is_none());
    assert!(exact(8).is_none());
    // A loop shorter than every entry takes the shortest entry, which the caller truncates.
    for n in 1..=6 {
        assert_eq!(covering(n).expect("covered").n_bp, 6, "{n}");
    }
    assert_eq!(covering(7).expect("covered").n_bp, 7);
    assert!(covering(8).is_none());
    assert!(std::ptr::eq(default_entry(), &KL_MOTIFS[0]));
}

#[test]
fn the_refusal_names_the_missing_length_not_the_present_one() {
    for n in 1..=7 {
        assert!(check_loop_size("k", n).is_ok(), "{n}");
    }
    let e = check_loop_size("1", 8).unwrap_err().to_string();
    assert!(e.contains("no template for a 8-bp loop"), "{e}");
    assert!(e.contains("it describes 6, 7 bp"), "{e}");
    assert!(e.contains("rather than cage part of it"), "{e}");
    // The old message asserted one length was the only one; it must not come back.
    assert!(!e.contains("describes a 6-bp loop"), "{e}");
}

#[test]
fn an_entrys_refs_carry_its_own_profile_and_target() {
    for e in &KL_MOTIFS {
        let r = e.refs();
        assert_eq!(r.source, e.source);
        assert_eq!(r.hairpin, None);
        assert_eq!(r.twist_profile_deg, (e.twist_profile_deg)());
        assert_eq!(r.register_template, (e.register_template)());
        assert!((r.rung_nm - (e.rung_nm)()).abs() < 1e-15);
    }
    // The two entries are genuinely different geometry, not one rescaled: different
    // deposit, different rung, and a twist profile that turns back where the other climbs.
    let (a, b) = (KL_MOTIFS[0].refs(), KL_MOTIFS[1].refs());
    assert!((a.rung_nm - b.rung_nm).abs() > 0.005, "{} vs {}", a.rung_nm, b.rung_nm);
    let last = |v: &[f64]| v[v.len() - 1];
    assert!(last(&a.twist_profile_deg) > a.twist_profile_deg[a.twist_profile_deg.len() - 2]);
    assert!(last(&b.twist_profile_deg) < b.twist_profile_deg[b.twist_profile_deg.len() - 2]);
}
