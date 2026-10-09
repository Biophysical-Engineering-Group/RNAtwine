use std::collections::{BTreeSet, HashSet};

use super::*;
use crate::model::strands::{StrandSource, Strands};

/// A design holding one iSpinach: `pad` letters, the 5' half, a linker, the 3' half, a tail.
fn design(pad: usize) -> (String, usize, usize) {
    let mut s = "A".repeat(pad);
    let a = s.len();
    s.push_str(ISPINACH_HALVES[0]);
    s.push_str("CCCC");
    let b = s.len();
    s.push_str(ISPINACH_HALVES[1]);
    s.push_str("GG");
    (s, a, b)
}

fn closing(a: usize, b: usize) -> Vec<(usize, usize)> {
    ISPINACH.closing.iter().map(|&(oa, ob)| (a + oa, b + ob)).collect()
}

fn line(n: usize) -> crate::geom::Positions {
    crate::geom::Positions::from_rows(
        &(0..n).map(|i| [i as f64 * 0.5, 0.0, 0.0]).collect::<Vec<_>>(),
    )
}

#[test]
fn the_template_is_the_5ob3_lock_with_its_own_pairs() {
    // 34 of the 39 nucleotides: the 5OB3 interaction lock, which leaves the upper stem's
    // outer pairs to the duplex model.
    assert_eq!(ISPINACH_HALVES[0].len() + ISPINACH_HALVES[1].len(), 39);
    assert_eq!(ISPINACH.members.len(), 34);
    assert_eq!(ISPINACH.sites_nm.len(), ISPINACH.members.len());
    for &(h, o) in ISPINACH.members {
        assert!(o < ISPINACH_HALVES[h].len());
    }
    let n = ISPINACH.sites_nm.len() as f64;
    for k in 0..3 {
        let m: f64 = ISPINACH.sites_nm.iter().map(|p| p[k]).sum::<f64>() / n;
        assert!(m.abs() < 1e-5, "centred");
    }
    // Every declared pair is a Watson-Crick-width rung in the deposit, and both closing
    // pairs are among them.
    let d = |i: usize, j: usize| {
        let (p, q) = (ISPINACH.sites_nm[i], ISPINACH.sites_nm[j]);
        ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
    };
    for &(i, j) in ISPINACH.pairs {
        assert!((0.9..1.1).contains(&d(i, j)), "pair {i}-{j} at {}", d(i, j));
        let (hi, hj) = (ISPINACH.members[i], ISPINACH.members[j]);
        assert_eq!((hi.0, hj.0), (0, 1), "a pair joins the two halves");
        let _ = (hi, hj);
    }
    let lower = ISPINACH.closing[0];
    let local = |h: usize, o: usize| ISPINACH.members.iter().position(|&m| m == (h, o));
    assert!(ISPINACH.pairs.contains(&(local(0, lower.0).unwrap(), local(1, lower.1).unwrap())));
}

#[test]
fn an_instance_needs_both_halves_and_both_closing_pairs() {
    let (s, a, b) = design(5);
    let st = Strands::single(s.len());
    let hits = find(&ISPINACH, &s, &closing(a, b), &st);
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].starts, [a, b]);
    assert_eq!(hits[0].sites[0], a);
    assert_eq!(*hits[0].sites.last().unwrap(), b + 21);
    assert_eq!(hits[0].label(), format!("iSpinach:{a},{b}"));
    // One closing pair missing: the design does not fold the motif as the deposit does.
    assert!(find(&ISPINACH, &s, &closing(a, b)[..1], &st).is_empty());
    assert!(find(&ISPINACH, &s, &[], &st).is_empty());
}

#[test]
fn a_half_split_across_a_strand_break_is_not_an_instance() {
    let (s, a, b) = design(5);
    // A nick inside the 5' half.
    let st = Strands::from_lengths(&[a + 8, s.len() - a - 8], StrandSource::Topology).unwrap();
    assert!(find(&ISPINACH, &s, &closing(a, b), &st).is_empty());
    // A nick between the halves is fine.
    let st = Strands::from_lengths(&[b, s.len() - b], StrandSource::Topology).unwrap();
    assert_eq!(find(&ISPINACH, &s, &closing(a, b), &st).len(), 1);
}

#[test]
fn every_member_pair_is_caged_once_and_a_kissing_loop_cage_wins() {
    let (s, a, b) = design(3);
    let st = Strands::single(s.len());
    let pos = line(s.len());
    let pairs = closing(a, b);
    // The model already carries the backbone steps: those are re-rested, not doubled.
    let have: HashSet<(usize, usize)> = (0..s.len() - 1).map(|i| (i, i + 1)).collect();
    let p = plan(&s, &pairs, &st, &have, &BTreeSet::new(), &pos, 7.0, 9.0);
    assert_eq!(p.plan.report.locked.len(), 1);
    let m = &p.plan.report.locked[0];
    let all = 34 * 33 / 2;
    // 13 steps in the 5' half's members (0-13) and 19 in the 3' half's (2-21).
    assert_eq!(m.n_rested, 13 + 19);
    assert_eq!(m.n_cage_edges + m.n_pair_edges + m.n_rested, all);
    // The design declares only the two closing pairs, and the upper one (5'16-3'0) is not
    // a member: the other four deposit pairs carry the pair stiffness.
    assert_eq!(m.n_pair_edges, 4);
    assert_eq!(p.plan.governed.len(), 34);
    for e in &p.plan.edges {
        let (i, j) = (
            m.sites.iter().position(|&g| g == e.u).unwrap(),
            m.sites.iter().position(|&g| g == e.v).unwrap(),
        );
        let (x, y) = (ISPINACH.sites_nm[i], ISPINACH.sites_nm[j]);
        let d = ((x[0] - y[0]).powi(2) + (x[1] - y[1]).powi(2) + (x[2] - y[2]).powi(2)).sqrt();
        assert!((e.rest_nm - d).abs() < 1e-12, "rests are the deposit's");
    }
    // One nucleotide under a kissing-loop cage: the instance is skipped, and says so.
    let governed: BTreeSet<usize> = [b + 10].into_iter().collect();
    let q = plan(&s, &pairs, &st, &have, &governed, &pos, 7.0, 9.0);
    assert!(q.plan.report.locked.is_empty());
    assert_eq!(q.skipped_overlap, vec![(format!("iSpinach:{a},{b}"), 1)]);
}
