use super::*;

fn write(name: &str, body: &str) -> std::path::PathBuf {
    let p = std::env::temp_dir().join(format!("rnatwine_top_{name}"));
    std::fs::write(&p, body).unwrap();
    p
}

#[test]
fn new_format_strips_the_key_value_annotations() {
    let p = write("new.top", "10 1 5->3\nGGGACUUUC type=RNA circular=false \n");
    assert_eq!(read_sequence(&p), "GGGACUUUC".chars().collect::<Vec<_>>());
}

#[test]
fn t_is_mapped_to_u() {
    let p = write("dna.top", "4 1 5->3\nGATC type=DNA\n");
    assert_eq!(read_sequence(&p), vec!['G', 'A', 'U', 'C']);
}

#[test]
fn multi_strand_tokens_concatenate_in_file_order() {
    let p = write("multi.top", "6 2 5->3\nGGG type=RNA CCC type=RNA\n");
    assert_eq!(read_sequence(&p), "GGGCCC".chars().collect::<Vec<_>>());
}

#[test]
fn a_legacy_topology_returns_one_base_not_the_whole_strand() {
    // Reproduces an upstream bug, must not be fixed: returns a one-character sequence.
    let p = write("legacy.top", "3 1\n0 G -1 1\n0 A 0 2\n0 U 1 -1\n");
    assert_eq!(read_sequence(&p), vec!['G']);
}

#[test]
fn the_legacy_branch_is_reachable_only_when_line_2_has_no_base_token() {
    // Legacy branch also loses the first nucleotide (line 2 is re-filtered by its ACGUT check).
    let p = write("legacy_x.top", "3 1\n0 X -1 1\n0 A 0 2\n0 U 1 -1\n");
    assert_eq!(read_sequence(&p), vec!['A', 'U']);
}

#[test]
fn unreadable_file_is_empty_not_an_error() {
    assert!(read_sequence("/nonexistent/x.top").is_empty());
}

#[test]
fn placeholders_are_rejected_by_the_python_reader_and_kept_by_the_iupac_one() {
    let p = write("placeholder.top", "8 1 5->3\nNNNKUUCG type=RNA circular=false \n");
    assert!(
        read_sequence(&p).is_empty(),
        "the base-set check rejects an N/K token, so the sequence is empty"
    );
    assert_eq!(read_sequence_iupac(&p), "NNNKUUCG".chars().collect::<Vec<_>>());
}

#[test]
fn a_degenerate_code_outside_n_and_k_still_reads_as_a_sequence() {
    // The defect the single reader removes: a narrower alphabet drops the whole token
    // and the design reads as having no sequence at all.
    let p = write("iupac.top", "6 1 5->3\nGRSUUC type=RNA\n");
    assert_eq!(read_sequence_iupac(&p), "GRSUUC".chars().collect::<Vec<_>>());
    assert!(read_sequence(&p).is_empty());
    assert_eq!(read_sequence_iupac(&p).iter().filter(|&&c| is_placeholder(c)).count(), 2);
}

#[test]
fn a_legacy_topology_is_read_5_prime_to_3_prime_by_its_neighbour_columns() {
    // oxDNA legacy lists a strand 3' to 5': row k's 3' neighbour is k - 1.
    let d = std::env::temp_dir().join("rnatwine-top-order");
    let _ = std::fs::create_dir_all(&d);
    let p = d.join("legacy.top");
    std::fs::write(&p, "5 2\n1 G -1 1\n1 C 0 2\n1 A 1 -1\n2 U -1 4\n2 G 3 -1\n").expect("write");
    let t = read_topology_order(&p).expect("reads");
    assert!(t.legacy);
    assert_eq!(t.strands, vec![vec![2, 1, 0], vec![4, 3]], "5' end first");
    assert_eq!(t.order(), [2, 1, 0, 4, 3]);
    assert_eq!(t.bases, ['G', 'C', 'A', 'U', 'G']);
    let q = d.join("new.top");
    std::fs::write(&q, "5 2 5->3\nGCA type=RNA circular=false\nUG type=RNA circular=false\n")
        .expect("write");
    let u = read_topology_order(&q).expect("reads");
    assert_eq!((u.legacy, u.strands.clone()), (false, vec![vec![0, 1, 2], vec![3, 4]]));
    let c = d.join("circ.top");
    std::fs::write(&c, "3 1\n1 A 2 1\n1 C 0 2\n1 G 1 0\n").expect("write");
    let v = read_topology_order(&c).expect("reads");
    assert_eq!((v.strands.clone(), v.circular.clone()), (vec![vec![0, 2, 1]], vec![0]));
}

#[test]
fn a_new_format_topology_repeats_its_strands_per_copy() {
    let top = "7 2 5->3\nGGAUC\nAC type=RNA\n";
    assert_eq!(replicate_topology(top, 1).unwrap(), top);
    assert_eq!(
        replicate_topology(top, 3).unwrap(),
        "21 6 5->3\nGGAUC\nAC type=RNA\nGGAUC\nAC type=RNA\nGGAUC\nAC type=RNA\n"
    );
}

#[test]
fn a_legacy_topology_moves_each_copy_s_ids_and_neighbours() {
    // Two strands: 0-1-2 (3' to 5' as listed) and a lone nucleotide.
    let top = "4 2\n1 A -1 1\n1 C 0 2\n1 G 1 -1\n2 U -1 -1\n";
    let two = replicate_topology(top, 2).unwrap();
    assert_eq!(
        two,
        "8 4\n1 A -1 1\n1 C 0 2\n1 G 1 -1\n2 U -1 -1\n3 A -1 5\n3 C 4 6\n3 G 5 -1\n4 U -1 -1\n"
    );
    // It reads back as four strands of the same lengths.
    let d = std::env::temp_dir().join(format!("rnatwine-top-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    let f = d.join("two.top");
    std::fs::write(&f, &two).unwrap();
    assert_eq!(read_strand_header(&f).unwrap().lengths, vec![3, 1, 3, 1]);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_topology_without_counts_is_refused() {
    assert!(replicate_topology("GGAUC\n", 2).is_err());
    assert!(replicate_topology("4 2\nx A -1 1\n1 C 0 2\n1 G 1 -1\n2 U -1 -1\n", 2).is_err());
}
