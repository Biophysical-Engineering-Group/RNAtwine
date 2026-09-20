use super::*;

fn tmp(name: &str, body: &str) -> std::path::PathBuf {
    let p = std::env::temp_dir().join(format!("rnatwine_strands_{name}"));
    std::fs::write(&p, body).unwrap();
    p
}

#[test]
fn a_single_strand_makes_every_boundary_test_inert() {
    let s = Strands::single(10);
    assert!(s.is_single());
    assert_eq!(s.len(), 1);
    assert_eq!(s.lengths(), vec![10]);
    assert!((0..9).all(|i| s.is_covalent_step(i)));
    assert!(s.same_strand(0, 9));
    assert_eq!(s.chains(), vec![(0..10).collect::<Vec<_>>()]);
}

#[test]
fn a_boundary_removes_exactly_one_covalent_step() {
    let s = Strands::from_lengths(&[4, 3], StrandSource::Topology).unwrap();
    assert_eq!(s.starts(), [0, 4]);
    assert_eq!(s.n_nt(), 7);
    // 3 -> 4 is the boundary; every other step is a bond.
    assert!(!s.is_covalent_step(3));
    assert_eq!((0..6).filter(|&i| s.is_covalent_step(i)).count(), 5);
}

#[test]
fn strand_of_lands_on_the_right_molecule_at_every_start_and_end() {
    let s = Strands::from_lengths(&[2, 3, 1], StrandSource::Topology).unwrap();
    let got: Vec<usize> = (0..6).map(|i| s.strand_of(i)).collect();
    assert_eq!(got, vec![0, 0, 1, 1, 1, 2]);
    assert!(!s.same_strand(1, 2));
    assert!(s.same_strand(2, 4));
}

#[test]
fn chains_and_split_run_both_cut_at_the_boundary() {
    let s = Strands::from_lengths(&[3, 3], StrandSource::Topology).unwrap();
    assert_eq!(s.chains(), vec![vec![0, 1, 2], vec![3, 4, 5]]);
    assert_eq!(s.split_run(&[1, 2, 3, 4]), vec![vec![1, 2], vec![3, 4]]);
    assert_eq!(s.split_run(&[0, 1]), vec![vec![0, 1]]);
}

#[test]
fn neighbours_stop_at_the_molecule_ends() {
    let s = Strands::from_lengths(&[3, 2], StrandSource::Topology).unwrap();
    assert_eq!(s.next(2), None, "3' end of the first molecule");
    assert_eq!(s.prev(3), None, "5' end of the second");
    assert_eq!(s.next(1), Some(2));
    assert_eq!(s.prev(4), Some(3));
    assert_eq!(s.next(4), None, "3' end of the design");
}

#[test]
fn a_zero_length_strand_is_refused_rather_than_aliasing_two_starts() {
    assert!(Strands::from_lengths(&[3, 0, 2], StrandSource::Topology).is_err());
    assert!(Strands::from_lengths(&[], StrandSource::Topology).is_err());
    assert!(Strands::from_starts(&[1, 4], 6, StrandSource::Topology).is_err());
    assert!(Strands::from_starts(&[0, 4, 4], 6, StrandSource::Topology).is_err());
}

#[test]
fn the_topology_is_the_authority_and_the_dot_bracket_confirms_it() {
    let top = tmp("ok.top", "7 2 5->3\nGGGA type=RNA\nCCC type=RNA\n");
    let txt = tmp("ok.txt", "Structure:\n(((.&)))\n");
    let (s, notices) = Strands::resolve(Some(&top), Some(&txt), 7).unwrap();
    assert_eq!(s.starts(), [0, 4]);
    assert_eq!(s.source(), StrandSource::Topology);
    assert_eq!(notices.len(), 1, "a multi-strand resolution says what it checked");
}

#[test]
fn a_dot_bracket_that_disagrees_with_the_topology_is_an_error_not_a_choice() {
    let top = tmp("bad.top", "7 2 5->3\nGGGA type=RNA\nCCC type=RNA\n");
    // Separator one nucleotide early: the pair set derived from it would be shifted.
    let txt = tmp("bad.txt", "Structure:\n(((&.)))\n");
    assert!(Strands::resolve(Some(&top), Some(&txt), 7).is_err());
}

#[test]
fn a_topology_of_a_different_design_is_an_error() {
    let top = tmp("size.top", "7 2 5->3\nGGGA type=RNA\nCCC type=RNA\n");
    assert!(Strands::resolve(Some(&top), None, 9).is_err());
}

#[test]
fn a_header_count_that_disagrees_with_its_own_sequence_lines_is_an_error() {
    let top = tmp("count.top", "7 3 5->3\nGGGA type=RNA\nCCC type=RNA\n");
    assert!(Strands::resolve(Some(&top), None, 7).is_err());
}

#[test]
fn with_no_topology_the_separators_are_used_and_with_neither_the_design_is_one_molecule() {
    let txt = tmp("only.txt", "Structure:\n((((&))))\n");
    let (s, _) = Strands::resolve(None, Some(&txt), 8).unwrap();
    assert_eq!(s.starts(), [0, 4]);
    assert_eq!(s.source(), StrandSource::DotBracket);

    let (s, notices) = Strands::resolve(None, None, 8).unwrap();
    assert!(s.is_single());
    assert_eq!(s.source(), StrandSource::Single);
    assert!(notices.is_empty(), "a one-molecule design has nothing to report");
}

#[test]
fn a_missing_topology_path_falls_back_rather_than_failing() {
    let txt = tmp("fb.txt", "Structure:\n((((....))))\n");
    let (s, _) =
        Strands::resolve(Some(std::path::Path::new("/nonexistent/x.top")), Some(&txt), 12).unwrap();
    assert!(s.is_single());
}

#[test]
fn the_legacy_topology_format_declares_its_strands_by_id_column() {
    let top = tmp("legacy.top", "5 2\n0 G -1 1\n0 A 0 2\n0 U 1 -1\n1 C -1 4\n1 G 3 -1\n");
    let h = crate::io::top::read_strand_header(&top).unwrap();
    assert_eq!(h.declared, Some(2));
    assert_eq!(h.lengths, vec![3, 2]);
}

#[test]
fn the_new_format_reads_one_length_per_sequence_line() {
    let top = tmp("new.top", "9 2 5->3\nGGGUU type=RNA circular=false\nAACC type=RNA\n");
    let h = crate::io::top::read_strand_header(&top).unwrap();
    assert_eq!(h.declared, Some(2));
    assert_eq!(h.lengths, vec![5, 4]);
}
