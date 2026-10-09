use super::*;
use crate::duplex::build_duplex;
use crate::residues::{prime, rnalib};

/// An ideal A-form duplex as one list, strand A then strand B (which runs 5'->3' too), with
/// deposited atom names; `partner[k]` is the nucleotide `k` pairs with.
fn duplex(seq: &str) -> (Vec<Residue>, Vec<char>, Vec<usize>) {
    let lib = rnalib().expect("library");
    let (a, b) = build_duplex(&lib, seq).expect("duplex");
    let n = a.len();
    let rename = |r: Residue| -> Residue { r.into_iter().map(|(x, v)| (prime(&x), v)).collect() };
    let atoms: Vec<Residue> = a.into_iter().chain(b).map(rename).collect();
    let comp = |c: char| match c {
        'G' => 'C',
        'C' => 'G',
        'A' => 'U',
        _ => 'A',
    };
    let s: Vec<char> = seq.chars().collect();
    let bases: Vec<char> = s.iter().copied().chain(s.iter().rev().map(|&c| comp(c))).collect();
    let partner: Vec<usize> = (0..2 * n).map(|k| 2 * n - 1 - k).collect();
    (atoms, bases, partner)
}

#[test]
fn watson_crick_pairs_carry_their_hydrogen_bonds_and_nothing_else_pairs() {
    let (atoms, bases, partner) = duplex("GCAUGC");
    let c = contacts(&atoms, &bases);
    for k in 0..6 {
        let p = partner[k];
        let n = c
            .iter()
            .filter(|x| {
                x.class() == "base-base" && (x.i.min(x.j), x.i.max(x.j)) == (k.min(p), k.max(p))
            })
            .count();
        let want = if matches!(bases[k], 'G' | 'C') { 3 } else { 2 };
        assert_eq!(n, want, "pair {k}-{p} ({}{})", bases[k], bases[p]);
    }
    let stray: Vec<&Contact> =
        c.iter().filter(|x| x.class() == "base-base" && partner[x.i] != x.j).collect();
    assert!(stray.is_empty(), "base-base H-bonds outside the pairs: {stray:?}");
}

#[test]
fn most_a_form_strand_steps_stack_and_no_stack_reaches_across_the_helix() {
    // The offset test passes 8 of the 14 strand steps of an ideal A-form duplex (the
    // purine-pyrimidine steps sit past 3 A); the stems are held by their pair steps instead.
    let (atoms, bases, partner) = duplex("GCAUGCAU");
    let c = contacts(&atoms, &bases);
    let stacks: Vec<&Contact> =
        c.iter().filter(|x| matches!(x.kind, ContactKind::Stack { .. })).collect();
    let steps: Vec<usize> = (0..7).chain(8..15).collect();
    let n = steps.iter().filter(|&&i| stacks.iter().any(|x| (x.i, x.j) == (i, i + 1))).count();
    assert!(2 * n >= steps.len(), "{n} of {} strand steps stacked", steps.len());
    for x in stacks {
        let along = x.j - x.i == 1 || partner[x.i].abs_diff(x.j) <= 1;
        assert!(
            along,
            "stack {}-{} is neither a strand step nor a cross-strand neighbour",
            x.i, x.j
        );
    }
}

#[test]
fn classes_name_the_groups_and_flag_phosphate() {
    let hb = |dg, ag| Contact {
        i: 0,
        j: 1,
        dist_a: 3.0,
        kind: ContactKind::HBond {
            donor: String::new(),
            acceptor: String::new(),
            donor_group: dg,
            acceptor_group: ag,
        },
    };
    assert_eq!(hb(Group::O2p, Group::Base).class(), "base-2'OH");
    assert_eq!(hb(Group::Base, Group::O2p).class(), "base-2'OH");
    assert_eq!(hb(Group::O2p, Group::O4p).class(), "2'OH-O4'");
    assert!(hb(Group::Base, Group::Phosphate).touches_phosphate());
    assert!(!hb(Group::O2p, Group::O2p).touches_phosphate());
}
