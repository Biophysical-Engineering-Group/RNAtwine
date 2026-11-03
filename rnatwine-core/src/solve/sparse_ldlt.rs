//! A sparse symmetric **LDLᵀ** factorisation (the `faer` crate's supernodal one, ordered by
//! AMD), for the preconditioner ([`crate::solve::precond`]) and the shift-invert eigensolver
//! ([`crate::solve::modes`]).
//!
//! The energy's Hessian is indefinite where a floppy loop is not at a minimum and singular
//! along the six rigid motions, so a plain Cholesky factorisation fails. Two modes:
//!
//! - [`Ldlt::regularized`]: every pivot is expected positive; one below `epsilon` (a negative
//!   or vanishing one) is replaced by `delta`, which leaves a positive definite matrix close to
//!   the Hessian wherever it is positive definite: a preconditioner whose steps always descend.
//!   [`Ldlt::n_regularized`] counts the replaced pivots.
//! - [`Ldlt::exact`]: no pivot is changed; [`Ldlt::n_negative`] is then the number of the
//!   matrix's negative eigenvalues (Sylvester's law of inertia), which is how a shift `sigma`
//!   is known to lie below the lowest eigenvalue.
//! - [`Ldlt::modified`]: the exact factorisation with each pivot `d` then replaced by
//!   `max(|d|, floor)`, so `P = L |D| L'`: positive definite, the matrix itself where it is
//!   positive definite, and a negative pivot's curvature taken as its size, not a fixed value.
//!   The preconditioner's mode. A fixed replacement (`regularized`) is unsafe here: a large
//!   negative Schur complement replaced by a small `delta` scales the rest of its column by
//!   `1 / delta` and the factorisation overflows.

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::ldlt::factor::LdltRegularization;
use faer::sparse::linalg::cholesky::{
    factorize_symbolic_cholesky, CholeskySymbolicParams, LdltRef, SymbolicCholesky,
    SymbolicCholeskyRaw, SymmetricOrdering,
};
use faer::sparse::{SparseColMatRef, SymbolicSparseColMatRef};
use faer::{Conj, MatMut, Par, Side};

use crate::solve::hessian::SymCsc;

/// A factorised symmetric matrix.
#[derive(Debug)]
pub struct Ldlt {
    symbolic: SymbolicCholesky<usize>,
    values: Vec<f64>,
    dim: usize,
    diag: Vec<f64>,
    regularized: usize,
    par: Par,
}

/// Why a factorisation failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LdltFailure {
    /// The symbolic step (the ordering or the pattern) failed.
    Symbolic(String),
    /// A zero pivot in [`Ldlt::exact`].
    ZeroPivot,
    /// The scratch memory could not be had.
    Memory,
}

impl Ldlt {
    /// `a` factorised with every pivot expected positive: a pivot `<= epsilon` becomes `delta`.
    pub fn regularized(
        a: &SymCsc,
        epsilon: f64,
        delta: f64,
        par: Par,
    ) -> Result<Self, LdltFailure> {
        let signs = vec![1i8; a.dim];
        let mut out = Self::factor(
            a,
            LdltRegularization {
                dynamic_regularization_signs: Some(&signs),
                dynamic_regularization_delta: delta,
                dynamic_regularization_epsilon: epsilon,
            },
            par,
        )?;
        out.regularized = out.diag.iter().filter(|&&d| d == delta).count();
        Ok(out)
    }

    /// [`Ldlt::exact`], then every pivot `d` replaced by `max(|d|, floor)`.
    /// [`Ldlt::n_negative`] keeps the exact factorisation's count; [`Ldlt::n_regularized`]
    /// counts the pivots changed.
    pub fn modified(a: &SymCsc, floor: f64, par: Par) -> Result<Self, LdltFailure> {
        let mut f = Self::exact(a, par)?;
        let mut changed = 0;
        for_each_pivot(&f.symbolic, &mut f.values, |d| {
            let m = d.abs().max(floor);
            if m != *d {
                changed += 1;
                *d = m;
            }
        });
        f.regularized = changed;
        // `diag` keeps the exact factorisation's pivots: their signs are the inertia.
        Ok(f)
    }

    /// `a` factorised as it is, no pivot changed.
    pub fn exact(a: &SymCsc, par: Par) -> Result<Self, LdltFailure> {
        Self::factor(
            a,
            LdltRegularization {
                dynamic_regularization_signs: None,
                dynamic_regularization_delta: 0.0,
                dynamic_regularization_epsilon: 0.0,
            },
            par,
        )
    }

    fn factor(a: &SymCsc, reg: LdltRegularization<'_, f64>, par: Par) -> Result<Self, LdltFailure> {
        let n = a.dim;
        let sym = SymbolicSparseColMatRef::new_checked(n, n, &a.col_ptr, None, &a.row_idx);
        let symbolic = factorize_symbolic_cholesky(
            sym,
            Side::Upper,
            SymmetricOrdering::Amd,
            CholeskySymbolicParams::default(),
        )
        .map_err(|e| LdltFailure::Symbolic(format!("{e:?}")))?;
        let mut values = vec![0.0; symbolic.len_val()];
        let mut mem = MemBuffer::try_new(
            symbolic.factorize_numeric_ldlt_scratch::<f64>(par, Default::default()),
        )
        .map_err(|_| LdltFailure::Memory)?;
        let mat = SparseColMatRef::new(sym, &a.values);
        symbolic
            .factorize_numeric_ldlt(
                &mut values,
                mat,
                Side::Upper,
                reg,
                par,
                MemStack::new(&mut mem),
                Default::default(),
            )
            .map_err(|_| LdltFailure::ZeroPivot)?;
        let diag = pivots(&symbolic, &values);
        Ok(Self { symbolic, values, dim: n, diag, regularized: 0, par })
    }

    /// The dimension.
    #[must_use]
    pub fn dim(&self) -> usize {
        self.dim
    }

    /// Stored entries of the factor.
    #[must_use]
    pub fn factor_nnz(&self) -> usize {
        self.values.len()
    }

    /// Pivots replaced by [`Ldlt::regularized`]; 0 for [`Ldlt::exact`].
    #[must_use]
    pub fn n_regularized(&self) -> usize {
        self.regularized
    }

    /// Negative pivots: for [`Ldlt::exact`], the matrix's negative eigenvalues.
    #[must_use]
    pub fn n_negative(&self) -> usize {
        self.diag.iter().filter(|&&d| d < 0.0).count()
    }

    /// `x = A^-1 b` in place.
    pub fn solve_in_place(&self, b: &mut [f64]) {
        assert_eq!(b.len(), self.dim);
        let mut mem = MemBuffer::new(self.symbolic.solve_in_place_scratch::<f64>(1, self.par));
        let rhs = MatMut::from_column_major_slice_mut(b, self.dim, 1);
        LdltRef::new(&self.symbolic, &self.values).solve_in_place_with_conj(
            Conj::No,
            rhs,
            self.par,
            MemStack::new(&mut mem),
        );
    }

    /// `X = A^-1 B` in place, `B` the `cols` columns of `b`, one after another.
    pub fn solve_many_in_place(&self, b: &mut [f64], cols: usize) {
        assert_eq!(b.len(), self.dim * cols);
        let mut mem = MemBuffer::new(self.symbolic.solve_in_place_scratch::<f64>(cols, self.par));
        let rhs = MatMut::from_column_major_slice_mut(b, self.dim, cols);
        LdltRef::new(&self.symbolic, &self.values).solve_in_place_with_conj(
            Conj::No,
            rhs,
            self.par,
            MemStack::new(&mut mem),
        );
    }

    /// `A^-1 b`.
    #[must_use]
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        let mut x = b.to_vec();
        self.solve_in_place(&mut x);
        x
    }
}

/// `op` on each pivot of the factorisation in place, in the factor's own (permuted) order.
fn for_each_pivot(
    symbolic: &SymbolicCholesky<usize>,
    values: &mut [f64],
    mut op: impl FnMut(&mut f64),
) {
    match symbolic.raw() {
        SymbolicCholeskyRaw::Supernodal(s) => {
            let cp = s.col_ptr_for_val();
            for k in 0..s.n_supernodes() {
                let ncols = s.supernode_end()[k] - s.supernode_begin()[k];
                let nrows = (cp[k + 1] - cp[k]) / ncols.max(1);
                for j in 0..ncols {
                    op(&mut values[cp[k] + j * nrows + j]);
                }
            }
        }
        SymbolicCholeskyRaw::Simplicial(s) => {
            let cp = s.col_ptr();
            for j in 0..symbolic.nrows() {
                op(&mut values[cp[j]]);
            }
        }
    }
}

/// The `D` of the factorisation, in the factor's own (permuted) order.
fn pivots(symbolic: &SymbolicCholesky<usize>, values: &[f64]) -> Vec<f64> {
    match symbolic.raw() {
        SymbolicCholeskyRaw::Supernodal(s) => {
            let f = faer::sparse::linalg::cholesky::supernodal::SupernodalLdltRef::new(s, values);
            let mut d = Vec::with_capacity(symbolic.nrows());
            for k in 0..s.n_supernodes() {
                let v = f.supernode(k).val();
                for j in 0..v.ncols() {
                    d.push(v[(j, j)]);
                }
            }
            d
        }
        SymbolicCholeskyRaw::Simplicial(s) => {
            let cp = s.col_ptr();
            (0..symbolic.nrows()).map(|j| values[cp[j]]).collect()
        }
    }
}

#[cfg(test)]
#[path = "../tests/solve_sparse_ldlt.rs"]
mod tests;
