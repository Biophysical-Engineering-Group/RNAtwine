//! The energy's **Hessian** on the sparsity pattern the terms declare, by coloured central
//! differences of the gradient.
//!
//! Every term names the groups of sites its energy reads together ([`crate::solve::Term::couplings`];
//! the stretch edges, bend triples and the inline contact pairs come from the model itself), so
//! the Hessian's 3x3 blocks can be non-zero only between two sites of a common group. Sites are
//! coloured so that no two of a colour share a neighbour (a distance-2 colouring): one central
//! difference of the gradient along all sites of a colour, one Cartesian component at a time,
//! then reads every block of those sites' columns without overlap. `2 * 3 * colours` gradient
//! evaluations give the whole matrix; on the 23-copy LZB13 chain that is about 410 against
//! 17,388 for one column at a time.
//!
//! The variables are the solver's own: free sites, or copy 0 of a symmetric ring, so the
//! pattern is built on whatever site map the solve uses.

use crate::geom::Positions;

/// Central-difference step, nm. The gradient is smooth at this scale and its rounding error
/// (about 1e-12 relative) stays far below the entries kept.
pub const FD_STEP_NM: f64 = 1e-5;

/// Contact pairs within the inline repulsion gap and this margin, nm, enter the pattern: the
/// pattern is rebuilt with every Hessian, and a pair drifting in between builds only makes
/// the preconditioner slightly off, never the energy wrong.
pub const CONTACT_MARGIN_NM: f64 = 0.5;

/// The sites that may couple: `adj[i]` sorted, holding `i` itself.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SitePattern {
    pub adj: Vec<Vec<usize>>,
}

impl SitePattern {
    /// The pattern of `n` variable sites from `groups` over model sites, each model site taken
    /// to its variable site by `map` (`None`: a fixed site, outside the variables).
    #[must_use]
    pub fn from_groups(
        n: usize,
        groups: &[Vec<usize>],
        map: &dyn Fn(usize) -> Option<usize>,
    ) -> Self {
        let mut adj: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
        let mut g: Vec<usize> = Vec::new();
        for grp in groups {
            g.clear();
            g.extend(grp.iter().filter_map(|&s| map(s)));
            g.sort_unstable();
            g.dedup();
            for &a in &g {
                adj[a].extend(g.iter().copied().filter(|&b| b != a));
            }
        }
        for row in &mut adj {
            row.sort_unstable();
            row.dedup();
        }
        Self { adj }
    }

    /// Variable sites.
    #[must_use]
    pub fn n(&self) -> usize {
        self.adj.len()
    }

    /// Non-zero 3x3 blocks, both triangles and the diagonal.
    #[must_use]
    pub fn n_blocks(&self) -> usize {
        self.adj.iter().map(Vec::len).sum()
    }

    /// A distance-2 colouring, greedy in order of falling degree: no two sites of a colour are
    /// neighbours or share one. Returns each site's colour and the number of colours.
    #[must_use]
    pub fn colouring(&self) -> (Vec<usize>, usize) {
        let n = self.n();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&i| (std::cmp::Reverse(self.adj[i].len()), i));
        let mut colour = vec![usize::MAX; n];
        let mut mark: Vec<usize> = Vec::new();
        let mut n_colours = 0;
        for &i in &order {
            for &j in &self.adj[i] {
                for &k in &self.adj[j] {
                    let c = colour[k];
                    if c != usize::MAX {
                        if mark.len() <= c {
                            mark.resize(c + 1, usize::MAX);
                        }
                        mark[c] = i;
                    }
                }
            }
            let c = (0..).find(|&c| mark.get(c).is_none_or(|&m| m != i)).unwrap_or(0);
            colour[i] = c;
            n_colours = n_colours.max(c + 1);
        }
        (colour, n_colours)
    }
}

/// A symmetric matrix by its upper triangle (row <= column), compressed by column.
#[derive(Debug, Clone, PartialEq)]
pub struct SymCsc {
    pub dim: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
    pub values: Vec<f64>,
}

impl SymCsc {
    /// `y = A x`.
    #[must_use]
    pub fn mul(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.dim];
        for j in 0..self.dim {
            for k in self.col_ptr[j]..self.col_ptr[j + 1] {
                let (i, v) = (self.row_idx[k], self.values[k]);
                y[i] += v * x[j];
                if i != j {
                    y[j] += v * x[i];
                }
            }
        }
        y
    }

    /// The diagonal.
    #[must_use]
    pub fn diagonal(&self) -> Vec<f64> {
        let mut d = vec![0.0; self.dim];
        for (j, dj) in d.iter_mut().enumerate() {
            for k in self.col_ptr[j]..self.col_ptr[j + 1] {
                if self.row_idx[k] == j {
                    *dj = self.values[k];
                }
            }
        }
        d
    }

    /// `A + s I`, in place.
    pub fn shift_diagonal(&mut self, s: f64) {
        for j in 0..self.dim {
            for k in self.col_ptr[j]..self.col_ptr[j + 1] {
                if self.row_idx[k] == j {
                    self.values[k] += s;
                }
            }
        }
    }
}

/// The Hessian of `f` (gradient into its second argument) at `x`, on `pattern` over `x`'s
/// sites (three coordinates each), by `2 * 3 * colours` central differences of step `h`.
/// Symmetrised: each entry is the mean of the two differences that read it. Returns the
/// matrix and the gradient evaluations spent.
pub fn coloured_hessian(
    pattern: &SitePattern,
    x: &[f64],
    f: &mut dyn FnMut(&[f64], &mut [f64]) -> f64,
    h: f64,
) -> (SymCsc, usize) {
    let n = pattern.n();
    assert_eq!(x.len(), 3 * n, "the pattern has {n} sites for {} coordinates", x.len());
    let (colour, n_colours) = pattern.colouring();
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); n_colours];
    for (i, &c) in colour.iter().enumerate() {
        members[c].push(i);
    }
    // blocks[i][k]: the 3x3 block (row site i, column site adj[i][k]), row-major, unsymmetrised.
    let mut blocks: Vec<Vec<[f64; 9]>> =
        pattern.adj.iter().map(|r| vec![[0.0; 9]; r.len()]).collect();
    // For each row site, its neighbour of each colour (unique by the colouring).
    let mut xp = x.to_vec();
    let (mut gp, mut gm) = (vec![0.0; 3 * n], vec![0.0; 3 * n]);
    let mut evals = 0;
    for (c, sites) in members.iter().enumerate() {
        for comp in 0..3 {
            for &s in sites {
                xp[3 * s + comp] = x[3 * s + comp] + h;
            }
            f(&xp, &mut gp);
            for &s in sites {
                xp[3 * s + comp] = x[3 * s + comp] - h;
            }
            f(&xp, &mut gm);
            for &s in sites {
                xp[3 * s + comp] = x[3 * s + comp];
            }
            evals += 2;
            for (i, row) in pattern.adj.iter().enumerate() {
                for (k, &j) in row.iter().enumerate() {
                    if colour[j] != c {
                        continue;
                    }
                    for a in 0..3 {
                        blocks[i][k][3 * a + comp] = (gp[3 * i + a] - gm[3 * i + a]) / (2.0 * h);
                    }
                }
            }
        }
    }
    (assemble_upper(pattern, &blocks), evals)
}

/// The upper triangle of the symmetrised block matrix.
fn assemble_upper(pattern: &SitePattern, blocks: &[Vec<[f64; 9]>]) -> SymCsc {
    let n = pattern.n();
    let dim = 3 * n;
    let mut col_ptr = Vec::with_capacity(dim + 1);
    let mut row_idx = Vec::new();
    let mut values = Vec::new();
    col_ptr.push(0);
    for j in 0..n {
        for c in 0..3 {
            let col = 3 * j + c;
            for (kj, &i) in pattern.adj[j].iter().enumerate() {
                if i > j {
                    break;
                }
                // The block (i, j) as read from row site i, and (j, i) from row site j.
                let ki = pattern.adj[i].binary_search(&j).expect("a symmetric pattern");
                for a in 0..3 {
                    let row = 3 * i + a;
                    if row > col {
                        continue;
                    }
                    let v = 0.5 * (blocks[i][ki][3 * a + c] + blocks[j][kj][3 * c + a]);
                    row_idx.push(row);
                    values.push(v);
                }
            }
            col_ptr.push(row_idx.len());
        }
    }
    SymCsc { dim, col_ptr, row_idx, values }
}

/// The Hessian one column at a time, `6 n` evaluations: the reference the coloured one is
/// tested against.
pub fn dense_hessian(
    x: &[f64],
    f: &mut dyn FnMut(&[f64], &mut [f64]) -> f64,
    h: f64,
) -> Vec<Vec<f64>> {
    let d = x.len();
    let mut out = vec![vec![0.0; d]; d];
    let mut xp = x.to_vec();
    let (mut gp, mut gm) = (vec![0.0; d], vec![0.0; d]);
    for j in 0..d {
        xp[j] = x[j] + h;
        f(&xp, &mut gp);
        xp[j] = x[j] - h;
        f(&xp, &mut gm);
        xp[j] = x[j];
        for i in 0..d {
            out[i][j] = (gp[i] - gm[i]) / (2.0 * h);
        }
    }
    for i in 0..d {
        for j in 0..i {
            let v = 0.5 * (out[i][j] + out[j][i]);
            out[i][j] = v;
            out[j][i] = v;
        }
    }
    out
}

/// The model's coupling groups at `pos`: stretch edges, bend triples, inline contact pairs
/// within the gap and [`CONTACT_MARGIN_NM`], and every attached term's
/// ([`crate::solve::Term::couplings`]).
#[derive(Debug, Clone)]
pub struct PatternSource {
    edges: Vec<(usize, usize)>,
    triples: Vec<(usize, usize, usize)>,
    contact_gap: Option<f64>,
    terms: Vec<Box<dyn crate::solve::Term>>,
    fixed: Vec<Vec<usize>>,
}

impl PatternSource {
    /// The model's pattern source: its own index lists and a copy of each attached term.
    #[must_use]
    pub fn of(model: &mut crate::solve::ElasticModel) -> Self {
        let contact_gap = model.terms.contact_gap.filter(|g| *g != 0.0 && model.k_rep > 0.0);
        Self {
            edges: model.stretch.edges.clone(),
            triples: model.bend.triples.clone(),
            contact_gap,
            terms: model.terms.attached_mut().into_iter().map(|t| t.box_clone()).collect(),
            fixed: Vec::new(),
        }
    }

    /// A source of these groups alone, whatever the positions: for a solve that is not a
    /// model's.
    #[must_use]
    pub fn fixed_groups(groups: Vec<Vec<usize>>) -> Self {
        Self {
            edges: Vec::new(),
            triples: Vec::new(),
            contact_gap: None,
            terms: Vec::new(),
            fixed: groups,
        }
    }

    /// The groups at `pos` (model sites).
    pub fn groups(&mut self, pos: &Positions) -> Vec<Vec<usize>> {
        let mut out: Vec<Vec<usize>> = self.fixed.clone();
        out.extend(self.edges.iter().map(|&(a, b)| vec![a, b]));
        out.extend(self.triples.iter().map(|&(a, b, c)| vec![a, b, c]));
        if let Some(gap) = self.contact_gap {
            out.extend(
                crate::solve::neighbor::pairs_within(pos, gap.abs() + CONTACT_MARGIN_NM)
                    .into_iter()
                    .map(|(p, q)| vec![p, q]),
            );
        }
        for t in &mut self.terms {
            t.couplings(pos, &mut out);
        }
        out
    }
}

/// The Hessian of `model`'s energy at `pos`, every site free, on its declared pattern.
/// Returns it with the gradient evaluations spent.
pub fn model_hessian(model: &mut crate::solve::ElasticModel, pos: &Positions) -> (SymCsc, usize) {
    let n = pos.len();
    let groups = PatternSource::of(model).groups(pos);
    let pattern = SitePattern::from_groups(n, &groups, &|s| (s < n).then_some(s));
    let mut f = |x: &[f64], g: &mut [f64]| -> f64 {
        let p = Positions::from_flat(x.to_vec()).expect("whole rows");
        let out = model.energy_gradient_full(&p, false, false);
        g.copy_from_slice(&out.grad);
        out.energy
    };
    coloured_hessian(&pattern, pos.as_slice(), &mut f, FD_STEP_NM)
}

#[cfg(test)]
#[path = "../tests/solve_hessian.rs"]
mod tests;
