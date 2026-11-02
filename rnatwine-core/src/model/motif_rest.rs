//! Rests read on each caged motif's own geometry.
//!
//! Every stretch edge, bend triple and twist step lying wholly inside one motif footprint and
//! its abutting helices takes its rest from that motif's own geometry: the template sites (the
//! footprint's caged sites, motif frame), each abutting helix laid as the model's ideal A-form
//! duplex (`helixfit::HelixParams::default()`) from the template's two terminal pairs. An element
//! with any nucleotide that is neither a template site of the footprint nor on one of its laid
//! runs keeps its drawn rest.
use crate::geom::{Positions, Vec3};
use crate::linalg::{add, mat_vec, rigid_align, Mat3};
use crate::model::build::MotifFootprint;
use std::collections::{BTreeMap, BTreeSet};

/// Where an element's rest comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Class {
    /// Every nucleotide a template site of one footprint.
    Held,
    /// Touches a template site; every other nucleotide on that footprint's anchored runs.
    Seated,
    /// Every nucleotide on a laid run, none a template site of any footprint.
    Run,
}

fn ideal(k: i64) -> (Vec3, Vec3) {
    let p = crate::model::helixfit::HelixParams::default();
    let om = p.twist_deg.to_radians() * k as f64;
    let z = p.rise * k as f64;
    (
        [p.r_bb * om.cos(), p.r_bb * om.sin(), z],
        [p.r_bb * (om + p.delta).cos(), p.r_bb * (om + p.delta).sin(), z + p.stagger],
    )
}

fn dist(a: Vec3, b: Vec3) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Turning angle at `q` between legs `q - p` and `r - q`, radians, as the bend term reads it.
#[must_use]
pub fn turn(p: Vec3, q: Vec3, r: Vec3) -> f64 {
    let u = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    let v = [r[0] - q[0], r[1] - q[1], r[2] - q[2]];
    let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    ((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (nu * nv)).clamp(-1.0, 1.0).acos()
}

/// One footprint's own geometry.
#[derive(Debug, Clone, Default)]
pub struct Geom {
    pub key: String,
    /// Template sites: caged footprint sites, motif frame, nm.
    pub site: BTreeMap<usize, Vec3>,
    /// Run nucleotides laid A-form, same frame; `anchored[n]` false where the run had fewer
    /// than two template pairs (its interior is ideal A-form in its own frame).
    pub laid: BTreeMap<usize, (Vec3, bool)>,
    /// Largest Kabsch residual of an anchored run's two template pairs on the ideal 2-bp duplex.
    pub worst_anchor_resid_nm: f64,
    pub n_runs: usize,
    pub n_runs_unanchored: usize,
    pub n_runs_skipped: usize,
    /// Each run pair, normalized: (run id, ideal index k, its a-side nucleotide).
    pub chain: BTreeMap<(usize, usize), (usize, i64, usize)>,
    /// Each run's frame (motif frame <- ideal duplex), `None` where unanchored.
    pub frames: Vec<Option<(Mat3, Vec3)>>,
    /// Each laid nucleotide's ideal index k: base-pair steps from the run's site end.
    pub laid_k: BTreeMap<usize, i64>,
    /// Each run's pairs `(a, b)` from its site end (a-side rising), parallel to `frames`.
    pub run_sides: Vec<Vec<(usize, usize)>>,
    /// Each run's number of template-site pairs at its end, parallel to `frames`.
    pub run_nsite: Vec<usize>,
}

/// Every footprint's geometry and the nucleotide lookups.
#[derive(Debug, Clone, Default)]
pub struct Plan {
    pub geoms: Vec<Geom>,
    site_of: BTreeMap<usize, Vec<usize>>,
    laid_of: BTreeMap<usize, Vec<usize>>,
    /// Each nucleotide's (copy, index within its copy) in an assembly; empty: one copy.
    copy_local: Vec<(usize, usize)>,
}

impl Plan {
    /// Build from the footprints, the caged nucleotides and the design pairs.
    #[must_use]
    pub fn new(
        footprints: &BTreeMap<String, MotifFootprint>,
        governed: &BTreeSet<usize>,
        pairs: &[(usize, usize)],
    ) -> Self {
        let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
        for &(a, b) in pairs {
            partner.insert(a, b);
            partner.insert(b, a);
        }
        let mut plan = Plan::default();
        for (key, fp) in footprints {
            let mut g = Geom { key: key.clone(), ..Geom::default() };
            for &(n, v) in &fp.sites {
                if governed.contains(&n) {
                    g.site.insert(n, v);
                }
            }
            for run in &fp.helices {
                g.n_runs += 1;
                let set: BTreeSet<usize> = run.iter().copied().collect();
                let mut prs: Vec<(usize, usize)> = run
                    .iter()
                    .filter_map(|&x| partner.get(&x).map(|&y| (x.min(y), x.max(y))))
                    .filter(|(x, y)| set.contains(x) && set.contains(y))
                    .collect();
                prs.sort_unstable();
                prs.dedup();
                let adj = |p: (usize, usize), q: (usize, usize)| {
                    (p.0 as i64 - q.0 as i64).abs() == 1
                        && (p.1 as i64 - q.1 as i64).abs() == 1
                        && (p.0 as i64 - q.0 as i64) == -(p.1 as i64 - q.1 as i64)
                };
                let is_site =
                    |p: (usize, usize)| g.site.contains_key(&p.0) && g.site.contains_key(&p.1);
                // The chain from its site end.
                let ends: Vec<(usize, usize)> = prs
                    .iter()
                    .copied()
                    .filter(|&p| prs.iter().filter(|&&q| q != p && adj(p, q)).count() <= 1)
                    .collect();
                let Some(&start) = ends.iter().find(|&&p| is_site(p)) else {
                    g.n_runs_skipped += 1;
                    continue;
                };
                let mut chain = vec![start];
                let mut seen: BTreeSet<(usize, usize)> = BTreeSet::from([start]);
                loop {
                    let last = *chain.last().expect("non-empty");
                    let next: Vec<(usize, usize)> = prs
                        .iter()
                        .copied()
                        .filter(|&q| !seen.contains(&q) && adj(last, q))
                        .collect();
                    match next.as_slice() {
                        [q] => {
                            chain.push(*q);
                            seen.insert(*q);
                        }
                        _ => break,
                    }
                }
                if chain.len() != prs.len() || chain.len() < 2 {
                    g.n_runs_skipped += 1;
                    continue;
                }
                // a-side: the member whose index rises along the chain (5'->3' away from the motif).
                let up = chain[1].0 > chain[0].0;
                let sides: Vec<(usize, usize)> =
                    chain.iter().map(|&(x, y)| if up { (x, y) } else { (y, x) }).collect();
                let n_site = sides
                    .iter()
                    .take_while(|&&(a, b)| g.site.contains_key(&a) && g.site.contains_key(&b))
                    .count();
                let frame: Option<(Mat3, Vec3)> = if n_site >= 2 {
                    let (a0, b0) = ideal(0);
                    let (a1, b1) = ideal(1);
                    let src = [a0, b0, a1, b1];
                    let dst = [
                        g.site[&sides[0].0],
                        g.site[&sides[0].1],
                        g.site[&sides[1].0],
                        g.site[&sides[1].1],
                    ];
                    let (r, t) = rigid_align(&src, &dst);
                    let res = (src
                        .iter()
                        .zip(dst.iter())
                        .map(|(&s, &d)| dist(add(mat_vec(&r, s), t), d).powi(2))
                        .sum::<f64>()
                        / 4.0)
                        .sqrt();
                    g.worst_anchor_resid_nm = g.worst_anchor_resid_nm.max(res);
                    Some((r, t))
                } else {
                    g.n_runs_unanchored += 1;
                    None
                };
                let run_id = g.frames.len();
                g.frames.push(frame);
                g.run_sides.push(sides.clone());
                g.run_nsite.push(n_site);
                for (k, &(a, b)) in sides.iter().enumerate() {
                    g.chain.insert((a.min(b), a.max(b)), (run_id, k as i64, a));
                }
                for (k, &(a, b)) in sides.iter().enumerate().skip(n_site) {
                    let (pa, pb) = ideal(k as i64);
                    let (pa, pb, anch) = match frame {
                        Some((r, t)) => (add(mat_vec(&r, pa), t), add(mat_vec(&r, pb), t), true),
                        None => (pa, pb, false),
                    };
                    g.laid.insert(a, (pa, anch));
                    g.laid.insert(b, (pb, anch));
                    g.laid_k.insert(a, k as i64);
                    g.laid_k.insert(b, k as i64);
                }
            }
            plan.geoms.push(g);
        }
        for (f, g) in plan.geoms.iter().enumerate() {
            for &n in g.site.keys() {
                plan.site_of.entry(n).or_default().push(f);
            }
            for &n in g.laid.keys() {
                plan.laid_of.entry(n).or_default().push(f);
            }
        }
        plan
    }

    /// Read ties between footprints by copy-relative position (`layout`: an assembly's copies),
    /// so every copy of a ring, the closing one included, makes the same choice.
    #[must_use]
    pub fn with_layout(mut self, layout: Option<&crate::model::assembly::CopyLayout>) -> Self {
        if let Some(l) = layout.filter(|l| !l.is_empty()) {
            self.copy_local = (0..l.total())
                .map(|i| {
                    let c = l.copy_of(i);
                    (c, i - l.start(c))
                })
                .collect();
        }
        self
    }

    fn copy_local(&self, n: usize) -> (usize, usize) {
        self.copy_local.get(n).copied().unwrap_or((0, n))
    }

    /// The class and footprint an element's rest is read on, or `None` (drawn rest).
    #[must_use]
    pub fn classify(&self, nts: &[usize]) -> Option<(Class, usize)> {
        let mut cand: BTreeSet<usize> = BTreeSet::new();
        for n in nts {
            cand.extend(self.site_of.get(n).into_iter().flatten());
            cand.extend(self.laid_of.get(n).into_iter().flatten());
        }
        let any_site = |n: &usize| self.site_of.contains_key(n);
        // An element two footprints could read (a helix run laid from both of its ends) is
        // read on the nearer one, in steps from its sites; between footprints equally near, on
        // the one whose sites in the element's own copy come first in that copy (so each copy
        // of an assembly, a ring's closing copy included, chooses alike), then the lower first
        // site: never on the order the footprints happen to be keyed in.
        let own_copy = nts.first().map_or(0, |&n| self.copy_local(n).0);
        let pick = |ok: &dyn Fn(&Geom) -> bool| -> Option<usize> {
            cand.iter().copied().filter(|&f| ok(&self.geoms[f])).min_by_key(|&f| {
                let g = &self.geoms[f];
                let depth = nts
                    .iter()
                    .map(|n| {
                        if g.site.contains_key(n) {
                            0
                        } else {
                            g.laid_k.get(n).copied().unwrap_or(i64::MAX)
                        }
                    })
                    .max()
                    .unwrap_or(0);
                let in_copy = g
                    .site
                    .keys()
                    .filter(|&&s| self.copy_local(s).0 == own_copy)
                    .map(|&s| self.copy_local(s).1)
                    .min()
                    .unwrap_or(usize::MAX);
                (depth, in_copy, g.site.keys().next().copied().unwrap_or(usize::MAX))
            })
        };
        if let Some(f) = pick(&|g: &Geom| nts.iter().all(|n| g.site.contains_key(n))) {
            return Some((Class::Held, f));
        }
        if let Some(f) = pick(&|g: &Geom| {
            nts.iter().all(|n| {
                g.site.contains_key(n) || (g.laid.get(n).is_some_and(|&(_, a)| a) && !any_site(n))
            }) && nts.iter().any(|n| g.site.contains_key(n))
        }) {
            return Some((Class::Seated, f));
        }
        if let Some(f) =
            pick(&|g: &Geom| nts.iter().all(|n| g.laid.contains_key(n) && !any_site(n)))
        {
            return Some((Class::Run, f));
        }
        None
    }

    /// Position of `n` on footprint `f`'s own geometry.
    #[must_use]
    pub fn pos(&self, f: usize, n: usize) -> Option<Vec3> {
        let g = &self.geoms[f];
        g.site.get(&n).copied().or_else(|| g.laid.get(&n).map(|&(p, _)| p))
    }

    /// The ideal A-form continuation of footprint `f`'s run through segment `seg` at pair
    /// `target` (a stacked pair past the run, e.g. across a coaxial seam): `[(a, pos), (b, pos)]`.
    #[must_use]
    pub fn virtual_pair(
        &self,
        f: usize,
        seg: &[(usize, usize)],
        target: (usize, usize),
    ) -> Option<[(usize, Vec3); 2]> {
        let g = &self.geoms[f];
        let norm = |p: (usize, usize)| (p.0.min(p.1), p.0.max(p.1));
        let qt = seg.iter().position(|&p| norm(p) == norm(target))?;
        // (index in `seg`, then the pair's `chain` entry)
        type ChainRef = (usize, usize, i64, usize);
        let refs: Vec<ChainRef> = seg
            .iter()
            .enumerate()
            .filter_map(|(q, &p)| g.chain.get(&norm(p)).map(|&(r, k, a)| (q, r, k, a)))
            .collect();
        // The two chain pairs of one anchored run nearest the target; between runs equally
        // near, the lower run index, so the direction `seg` is listed in does not choose.
        let mut best: Option<(ChainRef, ChainRef)> = None;
        let mut best_key = (i64::MAX, usize::MAX);
        for x in &refs {
            for y in &refs {
                if x.0 < y.0 && x.1 == y.1 && g.frames.get(x.1).is_some_and(Option::is_some) {
                    let dq = (y.0 - x.0) as i64;
                    if (y.2 - x.2).abs() != dq {
                        continue;
                    }
                    let d = (x.0 as i64 - qt as i64).abs().min((y.0 as i64 - qt as i64).abs());
                    if (d, x.1) < best_key {
                        best_key = (d, x.1);
                        best = Some((*x, *y));
                    }
                }
            }
        }
        let (x, y) = best?;
        let s = (y.2 - x.2) / (y.0 as i64 - x.0 as i64);
        let k = x.2 + s * (qt as i64 - x.0 as i64);
        let (r, t) = g.frames[x.1]?;
        let a_first = seg[x.0].0 == x.3;
        let (ta, tb) = if a_first { (seg[qt].0, seg[qt].1) } else { (seg[qt].1, seg[qt].0) };
        let (pa, pb) = ideal(k);
        Some([(ta, add(mat_vec(&r, pa), t)), (tb, add(mat_vec(&r, pb), t))])
    }

    /// Full-length rows with footprint `f`'s geometry written over `base` (other rows as given).
    #[must_use]
    pub fn rows_on(&self, f: usize, base: &Positions) -> Positions {
        let mut rows: Vec<Vec3> = base.rows().collect();
        let g = &self.geoms[f];
        for (&n, &(p, _)) in &g.laid {
            rows[n] = p;
        }
        for (&n, &p) in &g.site {
            rows[n] = p;
        }
        Positions::from_rows(&rows)
    }
}
