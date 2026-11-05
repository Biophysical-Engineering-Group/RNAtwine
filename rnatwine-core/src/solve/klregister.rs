//! Kissing-loop pose restraints: whole-unit register and half-to-half pose.
//!
//! Rung distance restraints don't constrain relative orientation, so
//! [`KLRegisterTerm`] Kabsch-fits the whole 12-nt unit while [`KLPoseTerm`]
//! restrains half-to-half pose directly. Scales: `pipeline::KL_REGISTER_SCALE` 8.0,
//! `pipeline::KL_POSE_SCALE` 2.0. Judge these terms on twist, never on rung gap.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::Positions;
use crate::io::pyfurnace_pk::KissingLoop;
use std::collections::BTreeMap;

/// Base stiffness of the whole-unit register restraint, pN/nm per nucleotide.
///
/// `pipeline::KL_REGISTER_SCALE` 8.0 gives `k = 240.0`.
pub const K_REGISTER: f64 = 30.0;

/// Base stiffness of the half-to-half pose restraint, pN/nm.
///
/// Must stay the same scale as [`K_REGISTER`]. `pipeline::KL_POSE_SCALE` 2.0 gives `k = 60.0`.
pub const K_POSE: f64 = K_REGISTER;

/// A loop counts CLOSED, and is a credible template source, when its worst
/// rung is within this multiple of the target width — judged on the worst
/// rung, not the first, to distinguish a hinge from a formed loop.
pub const CLOSED_FACTOR: f64 = 1.6;

/// Template geometry from a CLOSED loop, plus the loops needing it.
///
/// The template is a formed loop's own 12-nucleotide arrangement, never an
/// invented ideal.
#[derive(Debug, Clone, PartialEq)]
pub struct RegisterTemplates {
    /// The template, centered (mean subtracted), as `2 * n_bp` rows: half A's
    /// nucleotides then half B's. `None` when no source was available.
    pub template: Option<Vec<[f64; 3]>>,
    /// Index of the source KL in the design, or `-1` for a sibling reference.
    pub source_kl: i64,
    pub n_bp: usize,
    /// A label when the source was a sibling design.
    pub source: Option<String>,
    /// Indices of loops credible as template sources (worst rung within the gate).
    pub closed: Vec<usize>,
    /// Indices of loops that get restrained — every loop with >= 4 pairs.
    pub open: Vec<usize>,
}

/// Build the register template and the restrained-loop list.
///
/// `closed_factor` selects credible template SOURCES only; it must never
/// exclude a loop from restraint — every loop with at least 4 pairs is
/// restrained regardless of separation.
#[must_use]
pub fn register_templates(
    pos_built: &Positions,
    kissing_loops: &[KissingLoop],
    target_nm: f64,
    closed_factor: f64,
    reference_kl: Option<&KissingLoop>,
    reference_pos: Option<&Positions>,
) -> RegisterTemplates {
    let mut closed: Vec<(usize, &Vec<(usize, usize)>)> = Vec::new();
    let mut openers: Vec<(usize, &Vec<(usize, usize)>)> = Vec::new();
    for (idx, kl) in kissing_loops.iter().enumerate() {
        if kl.pairs.len() < 4 {
            continue;
        }
        let worst = kl.pairs.iter().map(|&(a, b)| pos_built.dist(a, b)).fold(0.0_f64, f64::max);
        if worst <= closed_factor * target_nm {
            closed.push((idx, &kl.pairs));
        }
        openers.push((idx, &kl.pairs));
    }

    let gather = |p: &Positions, kp: &[(usize, usize)]| -> Vec<[f64; 3]> {
        kp.iter().map(|&(a, _)| p.row(a)).chain(kp.iter().map(|&(_, b)| p.row(b))).collect()
    };
    let centre = |mut rows: Vec<[f64; 3]>| -> Vec<[f64; 3]> {
        let n = rows.len() as f64;
        let mut m = [0.0; 3];
        for r in &rows {
            for d in 0..3 {
                m[d] += r[d];
            }
        }
        for d in 0..3 {
            m[d] /= n;
        }
        for r in &mut rows {
            for d in 0..3 {
                r[d] -= m[d];
            }
        }
        rows
    };

    if !openers.is_empty() && closed.is_empty() {
        if let (Some(rk), Some(rp)) = (reference_kl, reference_pos) {
            if rk.pairs.len() >= 4 {
                return RegisterTemplates {
                    template: Some(centre(gather(rp, &rk.pairs))),
                    source_kl: -1,
                    n_bp: rk.pairs.len(),
                    source: Some("reference design".to_string()),
                    closed: Vec::new(),
                    open: openers.iter().map(|&(i, _)| i).collect(),
                };
            }
        }
    }
    if closed.is_empty() || openers.is_empty() {
        return RegisterTemplates {
            template: None,
            source_kl: 0,
            n_bp: 0,
            source: None,
            closed: closed.iter().map(|&(i, _)| i).collect(),
            open: openers.iter().map(|&(i, _)| i).collect(),
        };
    }

    // Prefer a closed loop with the same number of rungs as the loops needing
    // help. On a tie, the smallest length wins.
    let mut counts: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for (_, kp) in &openers {
        *counts.entry(kp.len()).or_insert(0) += 1;
    }
    let mut want = 0usize;
    let mut want_n = 0usize;
    for (&len, &n) in &counts {
        if n > want_n {
            want_n = n;
            want = len;
        }
    }
    let (src_i, src) = closed.iter().find(|(_, kp)| kp.len() == want).copied().unwrap_or(closed[0]);

    RegisterTemplates {
        template: Some(centre(gather(pos_built, src))),
        source_kl: src_i as i64,
        n_bp: src.len(),
        source: None,
        closed: closed.iter().map(|&(i, _)| i).collect(),
        open: openers.iter().map(|&(i, _)| i).collect(),
    }
}

/// The restrained-loop list with a caller-supplied template, for the motif path.
///
/// `template` is `2 * n_bp` rows, half A then half B, centered here. Closed/open
/// bookkeeping matches [`register_templates`]'s; only `source` and `source_kl = -1` differ.
#[must_use]
pub fn register_templates_fixed(
    pos_built: &Positions,
    kissing_loops: &[KissingLoop],
    target_nm: f64,
    closed_factor: f64,
    template: &[[f64; 3]],
    source: &str,
) -> RegisterTemplates {
    let mut closed = Vec::new();
    let mut open = Vec::new();
    for (idx, kl) in kissing_loops.iter().enumerate() {
        if kl.pairs.len() < 4 {
            continue;
        }
        let worst = kl.pairs.iter().map(|&(a, b)| pos_built.dist(a, b)).fold(0.0_f64, f64::max);
        if worst <= closed_factor * target_nm {
            closed.push(idx);
        }
        open.push(idx);
    }
    let n = template.len() as f64;
    let mut m = [0.0; 3];
    for r in template {
        for d in 0..3 {
            m[d] += r[d] / n;
        }
    }
    let centred: Vec<[f64; 3]> =
        template.iter().map(|r| [r[0] - m[0], r[1] - m[1], r[2] - m[2]]).collect();
    RegisterTemplates {
        template: Some(centred),
        source_kl: -1,
        n_bp: template.len() / 2,
        source: Some(source.to_string()),
        closed,
        open,
    }
}

/// Pull each loop pair toward the pose of a formed loop, as one rigid unit.
///
/// `k = K_REGISTER * KL_REGISTER_SCALE = 30.0 * 8.0 = 240.0`.
#[derive(Debug, Clone, PartialEq)]
pub struct KLRegisterTerm {
    /// Stiffness after the scale is folded in, pN/nm.
    pub k: f64,
    /// Per site, the 12 nucleotide indices: half A then half B.
    pub groups: Vec<Vec<usize>>,
    /// Per site, the centered template (a copy each).
    pub templates: Vec<Vec<[f64; 3]>>,
    pub kl_index: Vec<usize>,
    /// The template selection record.
    pub info: RegisterTemplates,
}

impl KLRegisterTerm {
    /// Build the term. Returns a term with zero sites when no template
    /// exists; `len(term) == 0` is how the pipeline decides not to attach it.
    #[must_use]
    pub fn new(
        pos_built: &Positions,
        kissing_loops: &[KissingLoop],
        target_nm: f64,
        k: f64,
        scale: f64,
        closed_factor: f64,
        reference_kl: Option<&KissingLoop>,
        reference_pos: Option<&Positions>,
    ) -> Self {
        let info = register_templates(
            pos_built,
            kissing_loops,
            target_nm,
            closed_factor,
            reference_kl,
            reference_pos,
        );
        Self::from_info(info, kissing_loops, k, scale)
    }

    /// Build the term from an already-selected template record.
    #[must_use]
    pub fn from_info(
        info: RegisterTemplates,
        kissing_loops: &[KissingLoop],
        k: f64,
        scale: f64,
    ) -> Self {
        Self::from_info_with(info, kissing_loops, k, scale, &BTreeMap::new())
    }

    /// [`Self::from_info`] with per-loop templates: a loop whose index is in `overrides`
    /// takes that (centered, `2 * n_bp` rows) template instead of the record's - the bKL
    /// motif's, on the motif path.
    #[must_use]
    pub fn from_info_with(
        info: RegisterTemplates,
        kissing_loops: &[KissingLoop],
        k: f64,
        scale: f64,
        overrides: &BTreeMap<usize, Vec<[f64; 3]>>,
    ) -> Self {
        let mut t = Self {
            k: k * scale,
            groups: Vec::new(),
            templates: Vec::new(),
            kl_index: Vec::new(),
            info,
        };
        let Some(tmpl) = t.info.template.clone() else {
            return t;
        };
        for &idx in &t.info.open {
            let kp = &kissing_loops[idx].pairs;
            // The loop's OWN template decides the size test: an override carries a motif
            // of a different length, and testing it against `info.n_bp` would drop it.
            let mine = overrides.get(&idx).unwrap_or(&tmpl);
            if 2 * kp.len() != mine.len() {
                continue;
            }
            t.groups.push(kp.iter().map(|&(a, _)| a).chain(kp.iter().map(|&(_, b)| b)).collect());
            t.templates.push(mine.clone());
            t.kl_index.push(idx);
        }
        t
    }

    /// Number of restrained sites.
    #[must_use]
    pub fn len(&self) -> usize {
        self.groups.len()
    }

    /// True when no site is restrained.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.groups.is_empty()
    }

    /// Template placed on the current loop by a single optimal rigid fit
    /// ([`crate::linalg::rigid_align`], least squares over the loop's sites).
    ///
    /// Must stay a single optimal fit: [`Self::energy_gradient`] drops
    /// `dtarget/dpos` via the envelope theorem, which requires optimality.
    #[must_use]
    pub fn targets(&self, pos: &Positions, n: usize) -> Vec<[f64; 3]> {
        let (r, c) = self.fit(pos, n);
        self.templates[n]
            .iter()
            .map(|&p| crate::linalg::add(crate::linalg::mat_vec(&r, p), c))
            .collect()
    }

    /// Loop `n`'s template fit onto `pos` ([`crate::linalg::rigid_align`]): rotation and shift.
    fn fit(&self, pos: &Positions, n: usize) -> (crate::linalg::Mat3, [f64; 3]) {
        let x: Vec<[f64; 3]> = self.groups[n].iter().map(|&i| pos.row(i)).collect();
        crate::linalg::rigid_align(&self.templates[n], &x)
    }

    /// Per-loop pose deviation from the template, in Angstrom.
    ///
    /// Under-reports a half-to-half error by more than half; see the module docs.
    #[must_use]
    pub fn rmsd_ang(&self, pos: &Positions) -> Vec<f64> {
        (0..self.len())
            .map(|n| {
                let tgt = self.targets(pos, n);
                let ss: f64 = self.groups[n]
                    .iter()
                    .zip(&tgt)
                    .map(|(&i, t)| {
                        let p = pos.row(i);
                        (0..3).map(|d| (p[d] - t[d]).powi(2)).sum::<f64>()
                    })
                    .sum();
                (ss / self.groups[n].len() as f64).sqrt() * 10.0
            })
            .collect()
    }

    /// Energy and gradient.
    ///
    /// Gradient is the plain harmonic `k * (x - target)`; the `R`/`c` term
    /// vanishes by the envelope theorem because [`Self::targets`]'s fit is optimal.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// [`Self::energy_gradient`], writing the gradient into a zeroed `3N` buffer `g` (the
    /// [`crate::solve::Term`] contract) instead of allocating one.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let mut e = 0.0;
        for n in 0..self.len() {
            // The targets, one at a time (what `targets` returns, without its vector).
            let (r, c) = self.fit(pos, n);
            for (&i, &tp) in self.groups[n].iter().zip(&self.templates[n]) {
                let t = crate::linalg::add(crate::linalg::mat_vec(&r, tp), c);
                let p = pos.row(i);
                for d in 0..3 {
                    let dv = p[d] - t[d];
                    e += 0.5 * self.k * dv * dv;
                    // Accumulates on repeated indices: a group with a duplicated
                    // index gets its contribution twice.
                    g[i * 3 + d] += self.k * dv;
                }
            }
        }
        e
    }
}

/// Restrains the pose between a kissing loop's two halves toward the ideal spacing.
///
/// Uses the symmetric form so neither half gets zero gradient from anchoring;
/// twist itself is not restrained, since closed-loop twist varies too widely.
#[derive(Debug, Clone, PartialEq)]
pub struct KLPoseTerm {
    /// Stiffness after the scale is folded in, pN/nm.
    pub k: f64,
    /// Symmetric (both halves feel the restraint) — `true` on the adopted path.
    pub symmetric: bool,
    /// Per site, half A's nucleotide indices.
    pub half_a: Vec<Vec<usize>>,
    /// Per site, half B's.
    pub half_b: Vec<Vec<usize>>,
    /// Per site, the template's half A rows.
    pub t_a: Vec<Vec<[f64; 3]>>,
    /// Per site, the template's half B rows.
    pub t_b: Vec<Vec<[f64; 3]>>,
    /// Per site, the template's cross-half distances, `(n_a, n_b)` row-major.
    /// These are the rest lengths the symmetric form restrains.
    pub cross_rest: Vec<Vec<f64>>,
    pub kl_index: Vec<usize>,
    /// The template selection record.
    pub info: RegisterTemplates,
}

impl KLPoseTerm {
    /// Build the term.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        pos_built: &Positions,
        kissing_loops: &[KissingLoop],
        target_nm: f64,
        k: f64,
        scale: f64,
        closed_factor: f64,
        reference_kl: Option<&KissingLoop>,
        reference_pos: Option<&Positions>,
        symmetric: bool,
    ) -> Self {
        let info = register_templates(
            pos_built,
            kissing_loops,
            target_nm,
            closed_factor,
            reference_kl,
            reference_pos,
        );
        Self::from_info(info, kissing_loops, k, scale, symmetric)
    }

    /// Build the term from an already-selected template record.
    #[must_use]
    pub fn from_info(
        info: RegisterTemplates,
        kissing_loops: &[KissingLoop],
        k: f64,
        scale: f64,
        symmetric: bool,
    ) -> Self {
        Self::from_info_with(info, kissing_loops, k, scale, symmetric, &BTreeMap::new())
    }

    /// [`Self::from_info`] with per-loop templates, as
    /// [`KLRegisterTerm::from_info_with`]: the cross-half rest lengths of an overridden
    /// loop are the override's.
    #[must_use]
    pub fn from_info_with(
        info: RegisterTemplates,
        kissing_loops: &[KissingLoop],
        k: f64,
        scale: f64,
        symmetric: bool,
        overrides: &BTreeMap<usize, Vec<[f64; 3]>>,
    ) -> Self {
        let mut t = Self {
            k: k * scale,
            symmetric,
            half_a: Vec::new(),
            half_b: Vec::new(),
            t_a: Vec::new(),
            t_b: Vec::new(),
            cross_rest: Vec::new(),
            kl_index: Vec::new(),
            info,
        };
        let Some(tmpl) = t.info.template.clone() else {
            return t;
        };
        let h = tmpl.len() / 2;
        if h < 3 {
            return t;
        }
        for &idx in &t.info.open {
            let kp = &kissing_loops[idx].pairs;
            let tmpl = overrides.get(&idx).unwrap_or(&tmpl);
            // As the register term: the loop's own template sets the size test.
            if 2 * kp.len() != tmpl.len() || tmpl.len() < 6 {
                continue;
            }
            t.half_a.push(kp.iter().map(|&(a, _)| a).collect());
            t.half_b.push(kp.iter().map(|&(_, b)| b).collect());
            let h = tmpl.len() / 2;
            let ta: Vec<[f64; 3]> = tmpl[..h].to_vec();
            let tb: Vec<[f64; 3]> = tmpl[h..].to_vec();
            let mut cross = Vec::with_capacity(ta.len() * tb.len());
            for a in &ta {
                for b in &tb {
                    cross.push((0..3).map(|d| (b[d] - a[d]).powi(2)).sum::<f64>().sqrt());
                }
            }
            t.t_a.push(ta);
            t.t_b.push(tb);
            t.cross_rest.push(cross);
            t.kl_index.push(idx);
        }
        t
    }

    /// Number of restrained sites.
    #[must_use]
    pub fn len(&self) -> usize {
        self.half_a.len()
    }

    /// True when no site is restrained.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.half_a.is_empty()
    }

    /// Where half B should sit, given where half A currently is.
    ///
    /// Used by [`Self::dev_ang`] and the one-sided form; the symmetric energy does not need it.
    #[must_use]
    pub fn target_b(&self, pos: &Positions, n: usize) -> Vec<[f64; 3]> {
        let x: Vec<[f64; 3]> = self.half_a[n].iter().map(|&i| pos.row(i)).collect();
        let (r, c) = crate::linalg::rigid_align(&self.t_a[n], &x);
        self.t_b[n].iter().map(|&p| crate::linalg::add(crate::linalg::mat_vec(&r, p), c)).collect()
    }

    /// Per-loop half-to-half pose deviation, in Angstrom.
    #[must_use]
    pub fn dev_ang(&self, pos: &Positions) -> Vec<f64> {
        (0..self.len())
            .map(|n| {
                let tgt = self.target_b(pos, n);
                let ss: f64 = self.half_b[n]
                    .iter()
                    .zip(&tgt)
                    .map(|(&i, t)| {
                        let p = pos.row(i);
                        (0..3).map(|d| (p[d] - t[d]).powi(2)).sum::<f64>()
                    })
                    .sum();
                (ss / self.half_b[n].len() as f64).sqrt() * 10.0
            })
            .collect()
    }

    /// Energy and gradient.
    ///
    /// Pairwise cross-half distance restraint with an exact gradient (no Kabsch
    /// fit); each length gets `1e-12` added as a zero-length guard.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// [`Self::energy_gradient`], writing the gradient into a zeroed `3N` buffer `g` (the
    /// [`crate::solve::Term`] contract) instead of allocating one.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let mut e = 0.0;
        for n in 0..self.len() {
            let (ia, ib) = (&self.half_a[n], &self.half_b[n]);
            if !self.symmetric {
                // One-sided: half A is a fixed anchor. Not the adopted form; see type docs.
                let tgt = self.target_b(pos, n);
                for (&i, t) in ib.iter().zip(&tgt) {
                    let p = pos.row(i);
                    for d in 0..3 {
                        let dv = p[d] - t[d];
                        e += 0.5 * self.k * dv * dv;
                        g[i * 3 + d] += self.k * dv;
                    }
                }
                continue;
            }
            let rest = &self.cross_rest[n];
            let nb = ib.len();
            for (p, &i) in ia.iter().enumerate() {
                let a = pos.row(i);
                for (q, &j) in ib.iter().enumerate() {
                    let b = pos.row(j);
                    let dv = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                    let l = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt() + 1e-12;
                    let dev = l - rest[p * nb + q];
                    e += 0.5 * self.k * dev * dev;
                    let w = self.k * dev / l;
                    for d in 0..3 {
                        // dE/dL * dL/dx, summed over the partner index on each side
                        g[j * 3 + d] += w * dv[d];
                        g[i * 3 + d] -= w * dv[d];
                    }
                }
            }
        }
        e
    }
}

impl crate::solve::Term for KLRegisterTerm {
    fn name(&self) -> &'static str {
        "kl_register"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
        out.extend(self.groups.iter().cloned());
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

impl crate::solve::Term for KLPoseTerm {
    fn name(&self) -> &'static str {
        "kl_pose"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
        for (a, b) in self.half_a.iter().zip(&self.half_b) {
            out.push(a.iter().chain(b).copied().collect());
        }
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_klregister.rs"]
mod tests;
