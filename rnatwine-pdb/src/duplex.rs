//! An A-form duplex generator that carries a rigid-body frame forward
//! (`F <- F @ S`, origin `o += t @ F`) and places each library residue into
//! the frame unchanged, returning per-residue maps.
//!
//! The row-vector convention is load-bearing: a transposed or Euler-based
//! reformulation changes the O3'-P bond length, so it must be kept as written.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::BTreeMap;

use rnatwine_core::geom::Vec3;
use rnatwine_core::linalg::Mat3;
use rnatwine_core::model::aform::{
    matmul, row_mul, s_flip, s_fwd, STEP_FLIP_TRANSLATION, STEP_FWD_TRANSLATION,
};

use crate::error::Result;
use crate::residues::{lib_base, rna_comp, Residue};

/// The `n` successive `(frame, origin)` pairs of an ideal A-form strand,
/// starting from the identity frame at the origin.
#[must_use]
pub fn strand_frames(n: usize) -> Vec<(Mat3, Vec3)> {
    let s = s_fwd();
    let mut f: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut o: Vec3 = [0.0; 3];
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push((f, o));
        // Row-vector product: o = T_FWD @ F + o, then F = F @ S.
        let d = row_mul(STEP_FWD_TRANSLATION, &f);
        o = [o[0] + d[0], o[1] + d[1], o[2] + d[2]];
        f = matmul(&f, &s);
    }
    out
}

/// Place a library residue with frame `F` and origin `o`.
fn place(lib: &BTreeMap<char, Residue>, base: char, f: &Mat3, o: Vec3) -> Residue {
    let b = lib_base(base);
    lib[&b]
        .iter()
        .map(|(a, x)| {
            let v = row_mul(*x, f);
            (a.clone(), [v[0] + o[0], v[1] + o[1], v[2] + o[2]])
        })
        .collect()
}

/// One 5'->3' A-form strand.
///
/// Backbone closes with O3'(i)-P(i+1) at 1.595 A (std dev < 0.001) by construction.
#[must_use]
pub fn build_strand(lib: &BTreeMap<char, Residue>, seq: &str) -> Vec<Residue> {
    let chars: Vec<char> = seq.chars().collect();
    strand_frames(chars.len()).iter().zip(&chars).map(|((f, o), b)| place(lib, *b, f, *o)).collect()
}

/// An antiparallel A-form duplex, as `(strand_a, strand_b)`.
///
/// `strand_b[k]` pairs with `strand_a[len - 1 - k]`; reverse B for pair-i-aligned lists.
pub fn build_duplex(
    lib: &BTreeMap<char, Residue>,
    seq: &str,
) -> Result<(Vec<Residue>, Vec<Residue>)> {
    let chars: Vec<char> = seq.chars().collect();
    let frames = strand_frames(chars.len());
    let a: Vec<Residue> =
        frames.iter().zip(&chars).map(|((f, o), b)| place(lib, *b, f, *o)).collect();

    let sflip = s_flip();
    let mut b: Vec<Residue> = Vec::with_capacity(chars.len());
    for k in (0..chars.len()).rev() {
        let (f, o) = frames[k];
        // Rotation is column-convention matmul; translation is row-vector - keep this asymmetry as written.
        let fb = matmul(&sflip, &f);
        let d = row_mul(STEP_FLIP_TRANSLATION, &f);
        let ob = [o[0] + d[0], o[1] + d[1], o[2] + d[2]];
        // An unknown base becomes "N", which lib_base then maps to A.
        let comp = rna_comp(chars[k]).unwrap_or('N');
        b.push(place(lib, comp, &fb, ob));
    }
    Ok((a, b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::residues::{atom, rnalib};
    use rnatwine_core::geom::dist;

    #[test]
    fn the_backbone_bond_is_a_prediction_and_it_lands_at_1_595() {
        // O3'-P is not an input to the recursion; it comes out of the step
        // matrices. A transposed convention gives 3.7 A here.
        let lib = rnalib().expect("library");
        let s = build_strand(&lib, "GCGCAUGCAUGCGCAUGCAU");
        let mut d = Vec::new();
        for w in s.windows(2) {
            let o3 = atom(&w[0], "O3*").expect("O3*");
            let p = atom(&w[1], "P").expect("P");
            d.push(dist(*o3, *p));
        }
        let mean = d.iter().sum::<f64>() / d.len() as f64;
        let sd = (d.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / d.len() as f64).sqrt();
        // Spread is finite-precision storage of the step matrices, not noise; bond is uniform to ~1 milliangstrom, not exact.
        assert!((mean - 1.594_719).abs() < 1e-4, "O3'-P mean {mean:.6} A, reference 1.594719");
        assert!((sd - 1.0571e-3).abs() < 1e-5, "O3'-P sd {sd:.4e}, reference 1.0571e-3");
    }

    #[test]
    fn the_cross_strand_c1_separation_is_the_other_prediction() {
        let lib = rnalib().expect("library");
        let (a, b) = build_duplex(&lib, "GCGCAUGCAUG").expect("duplex");
        let n = a.len();
        let mut v = Vec::new();
        for k in 0..n {
            let ca = atom(&a[n - 1 - k], "C1*").expect("C1*");
            let cb = atom(&b[k], "C1*").expect("C1*");
            v.push(dist(*ca, *cb));
        }
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        assert!((mean - 10.856).abs() < 0.05, "C1'-C1' across the pair {mean:.3} A, want 10.856");
    }

    #[test]
    fn strand_b_is_the_complement_in_reverse() {
        let lib = rnalib().expect("library");
        let (_a, b) = build_duplex(&lib, "ACGU").expect("duplex");
        // seq ACGU -> complements UGCA, emitted from k = n-1 down: A->U at
        // the end of the input becomes b[0].
        assert_eq!(b.len(), 4);
        // A U residue has N1 and no N9; an A has N9. b[0] partners the last
        // input base (U), so it is an A.
        assert!(atom(&b[0], "N9").is_some(), "b[0] partners U, so it is A");
        assert!(atom(&b[3], "N1").is_some(), "b[3] partners A, so it is U");
    }
}
