//! Numbering of an import's atom side files (`<name>.loop_atoms.pdb`,
//! `<name>.locked_atoms.pdb`): design index `i` is chain `A + i / BLOCK`, residue
//! `i % BLOCK + 1`, so every residue number fits the PDB's four-digit field. The file's first
//! remark names its block ([`remark`]), and reading honours it ([`block_of`]): files written
//! before took blocks of 10000, whose last residue (10000) overran the field and pushed that
//! line's coordinates one column right; such a line is skipped ([`index_of`]).

/// Design indices per chain letter.
pub const BLOCK: usize = 9_999;

/// The block of files written before [`BLOCK`], and of a file whose remark names none.
pub const LEGACY_BLOCK: usize = 10_000;

/// The mapping remark's words before the block.
const REMARK_KEY: &str = "residue = design index - ";

/// The first line of a side file of `what`, naming its block.
#[must_use]
pub fn remark(what: &str) -> String {
    format!(
        "REMARK   1 imported atoms of the {what}, in the input frame; chain A + k, {REMARK_KEY}{BLOCK} k + 1"
    )
}

/// The block a side file's remark names; [`LEGACY_BLOCK`] when none does.
#[must_use]
pub fn block_of<'a>(mut lines: impl Iterator<Item = &'a str>) -> usize {
    lines
        .find_map(|l| {
            let rest = &l[l.find(REMARK_KEY)? + REMARK_KEY.len()..];
            rest.split_whitespace().next()?.parse::<usize>().ok().filter(|&b| b > 0)
        })
        .unwrap_or(LEGACY_BLOCK)
}

/// Chain letter and residue number of design index `i`.
#[must_use]
pub fn chain_residue(i: usize) -> (char, usize) {
    let k = u8::try_from(i / BLOCK).unwrap_or(25).min(25);
    (char::from(b'A' + k), i % BLOCK + 1)
}

/// The design index of a side file's atom line under `block`; `None` when the line is not an
/// atom's, or its residue number overran the four-digit field (a digit in the insertion-code
/// column), which also moved its coordinates.
#[must_use]
pub fn index_of(l: &str, block: usize) -> Option<usize> {
    let b = l.as_bytes();
    if !(l.starts_with("ATOM") || l.starts_with("HETATM")) || b.len() < 54 {
        return None;
    }
    if b[26].is_ascii_digit() {
        return None;
    }
    let k = usize::from(b[21].checked_sub(b'A')?);
    let res: usize = l.get(22..26)?.trim().parse().ok()?;
    (k * block + res).checked_sub(1)
}

#[cfg(test)]
#[path = "../tests/io_side_atoms.rs"]
mod tests;
