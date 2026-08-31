//! Coordinate storage: a flat `Vec<f64>` in row-major `(N, 3)` layout.
//!
//! The Python side is `np.ndarray` of shape `(N, 3)`. A flat `Vec<f64>` with
//! accessors is chosen over `nalgebra` here — see `PORT_LOG.md`, "Dependency
//! choices": the solver's hot loop is a gather/scatter over an edge list, not a
//! dense matrix product, so a matrix type buys nothing and the flat buffer is
//! what an L-BFGS-B parameter vector wants anyway (`x.as_slice()` with no copy).

use crate::error::{Error, Result};

/// A 3-vector. Kept as a plain array so it is `Copy` and layout-compatible with
/// three consecutive `f64` in [`Positions`].
pub type Vec3 = [f64; 3];

/// Elementwise `a - b`.
#[must_use]
pub fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Euclidean norm.
#[must_use]
pub fn norm(v: Vec3) -> f64 {
    v[0].mul_add(v[0], v[1].mul_add(v[1], v[2] * v[2])).sqrt()
}

/// Distance between two points.
#[must_use]
pub fn dist(a: Vec3, b: Vec3) -> f64 {
    norm(sub(a, b))
}

/// Dot product.
#[must_use]
pub fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

/// An `(N, 3)` coordinate array, row-major, flat.
#[derive(Debug, Clone, PartialEq)]
pub struct Positions {
    data: Vec<f64>,
}

impl Positions {
    /// Wrap a flat row-major buffer. Errors unless `data.len() % 3 == 0`.
    pub fn from_flat(data: Vec<f64>) -> Result<Self> {
        if data.len() % 3 != 0 {
            return Err(Error::Inconsistent(format!(
                "positions buffer length {} is not a multiple of 3",
                data.len()
            )));
        }
        Ok(Self { data })
    }

    /// Build from a list of points.
    #[must_use]
    pub fn from_rows(rows: &[Vec3]) -> Self {
        let mut data = Vec::with_capacity(rows.len() * 3);
        for r in rows {
            data.extend_from_slice(r);
        }
        Self { data }
    }

    /// `N`, the number of nucleotides.
    #[must_use]
    pub fn len(&self) -> usize {
        self.data.len() / 3
    }

    /// True when there are no nucleotides.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    /// Row `i` as a copied 3-vector.
    #[must_use]
    pub fn row(&self, i: usize) -> Vec3 {
        let o = i * 3;
        [self.data[o], self.data[o + 1], self.data[o + 2]]
    }

    /// Overwrite row `i`.
    pub fn set_row(&mut self, i: usize, v: Vec3) {
        let o = i * 3;
        self.data[o] = v[0];
        self.data[o + 1] = v[1];
        self.data[o + 2] = v[2];
    }

    /// The flat buffer, for handing straight to a minimiser.
    #[must_use]
    pub fn as_slice(&self) -> &[f64] {
        &self.data
    }

    /// Mutable flat buffer.
    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        &mut self.data
    }

    /// Iterate rows.
    pub fn rows(&self) -> impl Iterator<Item = Vec3> + '_ {
        (0..self.len()).map(move |i| self.row(i))
    }

    /// Multiply every coordinate by `s`. Used for the oxDNA-unit -> nm change.
    #[must_use]
    pub fn scaled(&self, s: f64) -> Self {
        Self {
            data: self.data.iter().map(|x| x * s).collect(),
        }
    }

    /// Distance between rows `i` and `j`.
    #[must_use]
    pub fn dist(&self, i: usize, j: usize) -> f64 {
        dist(self.row(i), self.row(j))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trips_rows() {
        let p = Positions::from_rows(&[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]);
        assert_eq!(p.len(), 2);
        assert_eq!(p.row(1), [4.0, 5.0, 6.0]);
        assert!((p.dist(0, 1) - (27.0_f64).sqrt()).abs() < 1e-15);
    }

    #[test]
    fn rejects_ragged_buffer() {
        assert!(Positions::from_flat(vec![1.0, 2.0]).is_err());
    }

    #[test]
    fn scaled_is_exact_for_powers_of_two() {
        let p = Positions::from_rows(&[[1.0, 2.0, 4.0]]).scaled(0.5);
        assert_eq!(p.row(0), [0.5, 1.0, 2.0]);
    }
}
