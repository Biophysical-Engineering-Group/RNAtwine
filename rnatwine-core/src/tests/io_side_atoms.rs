use super::*;

fn line(chain: char, res: usize) -> String {
    format!(
        "ATOM      1  P     A {chain}{res:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00           P",
        1.0, 2.0, 3.0
    )
}

#[test]
fn every_index_fits_the_four_digit_residue_field_and_reads_back() {
    let head = remark("loop residues");
    assert_eq!(block_of([head.as_str()].into_iter()), BLOCK);
    for i in [0, 1, BLOCK - 1, BLOCK, 2 * BLOCK - 1, 2 * BLOCK + 7, 25 * BLOCK + 3] {
        let (c, r) = chain_residue(i);
        assert!((1..=9999).contains(&r), "index {i}: residue {r}");
        let l = line(c, r);
        assert_eq!(
            (&l[30..38], &l[38..46], &l[46..54]),
            ("   1.000", "   2.000", "   3.000"),
            "the columns hold"
        );
        assert_eq!(index_of(&l, BLOCK), Some(i));
    }
}

#[test]
fn a_file_written_with_blocks_of_ten_thousand_reads_as_it_was_written() {
    let old = "REMARK   1 imported atoms of the loop residues, in the input frame; chain A + k, residue = design index - 10000 k + 1";
    assert_eq!(block_of([old].into_iter()), LEGACY_BLOCK);
    assert_eq!(block_of(["REMARK   1 something else"].into_iter()), LEGACY_BLOCK);
    assert_eq!(index_of(&line('B', 5), LEGACY_BLOCK), Some(10_004));
    // Its residue 10000 overran the field and moved the coordinates: skipped.
    let over = "ATOM  72038  N9    A A10000    4329.9024394.5444335.796  1.00  0.00           N";
    assert_eq!(index_of(over, LEGACY_BLOCK), None);
}
