//! How well a relaxed lattice (tube or sheet) holds together, on its INTERIOR tiles (nm).
//!
//! Interior joins formed (the report's register test) and their median twist error; each
//! interior tile's RMSD and internal bend-twist against the free tile; unjoined contacts
//! under [`CONTACT_NM`] over the whole lattice; and for a tube, a least-squares cylinder
//! (radius, scatter, circumference, flattened width as an AFM height image measures it).
//!
//! Long-form notes: docs/assembly.md
use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::analysis::report::KlDetail;
use crate::error::Result;
use crate::geom::{Positions, Vec3};
use crate::model::lattice::Lattice;

/// Sites of two tiles closer than this, nm, touch.
pub const CONTACT_NM: f64 = 0.6;

/// A least-squares cylinder.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CylinderFit {
    /// Radius, nm.
    pub radius_nm: f64,
    /// RMS distance of the points from the cylinder surface, nm.
    pub rms_nm: f64,
    /// `2 pi radius`, nm.
    pub circumference_nm: f64,
    /// `pi radius`: the width lying flattened, nm.
    pub flattened_width_nm: f64,
    /// The axis direction.
    pub axis: Vec3,
}

/// The interior score of a relaxed lattice.
#[derive(Debug, Clone, PartialEq)]
pub struct LatticeScore {
    /// Interior tiles.
    pub interior_tiles: usize,
    /// Lattice joins with both tiles interior.
    pub interior_joins: usize,
    /// Of those, formed by the report's register test.
    pub interior_formed: usize,
    /// Median twist-register error over the interior joins, degrees.
    pub interior_twist_median_deg: f64,
    /// Median interior-tile RMSD against the free tile, Angstrom. `None` without one.
    pub tile_dev_median_a: Option<f64>,
    /// 90th percentile of the same.
    pub tile_dev_p90_a: Option<f64>,
    /// Median interior-tile half-to-half bend-twist against the free tile, degrees.
    pub tile_bend_median_deg: Option<f64>,
    /// Site pairs of unjoined tiles closer than [`CONTACT_NM`], whole lattice.
    pub unjoined_contacts: usize,
    /// Distinct unjoined tile pairs among them.
    pub unjoined_tile_pairs: usize,
    /// The interior cylinder, for a closed lattice.
    pub cylinder: Option<CylinderFit>,
}

impl LatticeScore {
    /// Report lines.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let mut out = vec![format!(
            "interior          {} tiles; {}/{} interior joins formed, median twist error {:.2} deg",
            self.interior_tiles,
            self.interior_formed,
            self.interior_joins,
            self.interior_twist_median_deg
        )];
        match (self.tile_dev_median_a, self.tile_dev_p90_a, self.tile_bend_median_deg) {
            (Some(m), Some(p), Some(b)) => out.push(format!(
                "tile deformation  median {m:.1} A (p90 {p:.1} A) against the free tile; \
                 half-to-half bend-twist median {b:.1} deg"
            )),
            _ => out.push("tile deformation  no free tile was solved to compare against".into()),
        }
        out.push(format!(
            "unjoined contacts {} site pair(s) closer than {CONTACT_NM} nm between {} tile pair(s) \
             that share no join{}",
            self.unjoined_contacts,
            self.unjoined_tile_pairs,
            if self.unjoined_contacts > 0 { " - the lattice may have folded through itself" } else { "" }
        ));
        if let Some(c) = &self.cylinder {
            out.push(format!(
                "cylinder          interior tile centres: radius {:.2} nm, circumference {:.1} nm, \
                 flattened width {:.1} nm, scatter {:.2} nm",
                c.radius_nm, c.circumference_nm, c.flattened_width_nm, c.rms_nm
            ));
        }
        out
    }
}

/// The interior copies of a lattice, in copy order.
#[must_use]
pub fn interior(lat: &Lattice) -> Vec<usize> {
    let e_t = if lat.length >= 8 { 2 } else { 1 };
    let e_r = if lat.closed || lat.rows < 4 { 0 } else { 1 };
    let pick = |lo: usize, n: usize| (lo..n.saturating_sub(lo)).collect::<Vec<_>>();
    let (ts, rs) = (pick(e_t, lat.length), pick(e_r, lat.rows));
    let out: Vec<usize> =
        rs.iter().flat_map(|&r| ts.iter().map(move |&t| r * lat.length + t)).collect();
    if out.is_empty() {
        (0..lat.copies()).collect()
    } else {
        out
    }
}

fn tile(pos: &Positions, k: usize, l: usize) -> Vec<Vec3> {
    (0..l).map(|i| pos.row(k * l + i)).collect()
}

fn percentile(v: &mut [f64], q: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    if v.is_empty() {
        return f64::NAN;
    }
    // Linear interpolation between order statistics.
    let x = q * (v.len() - 1) as f64;
    let (i, f) = (x.floor() as usize, x - x.floor());
    if i + 1 < v.len() {
        v[i] * (1.0 - f) + v[i + 1] * f
    } else {
        v[i]
    }
}

/// Half-to-half rotation of `x` against `reference`, degrees.
fn half_bend(x: &[Vec3], reference: &[Vec3]) -> f64 {
    use crate::analysis::helixfit::kabsch;
    use crate::geom::{dot, sub};
    use crate::linalg::{add, mat_vec, mean};
    let c = mean(reference);
    let long = crate::linalg::svd_right_centred(reference).0[0];
    let s: Vec<f64> = reference.iter().map(|&p| dot(sub(p, c), long)).collect();
    let pick = |v: &[Vec3], left: bool| -> Vec<Vec3> {
        v.iter().zip(&s).filter(|(_, &si)| (si < 0.0) == left).map(|(&p, _)| p).collect()
    };
    if pick(reference, true).len() < 3 || pick(reference, false).len() < 3 {
        return f64::NAN;
    }
    let (r1, t1, _) = kabsch(&pick(x, true), &pick(reference, true));
    let xa: Vec<Vec3> = x.iter().map(|&p| add(mat_vec(&r1, p), t1)).collect();
    let (r2, _, _) = kabsch(&pick(&xa, false), &pick(reference, false));
    ((r2[0][0] + r2[1][1] + r2[2][2] - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees()
}

/// Least-squares cylinder through `points` (at least 6), trying each principal axis as the
/// starting axis and keeping the best. `None` when no fit converges to a finite radius.
#[must_use]
pub fn fit_cylinder(points: &[Vec3]) -> Option<CylinderFit> {
    use crate::analysis::lm::{least_squares, LmOptions};
    use crate::geom::{dot, norm, sub};
    use crate::linalg::{add, cross, mean, normalized, scale};
    if points.len() < 6 {
        return None;
    }
    let c0 = mean(points);
    let (axes, _) = crate::linalg::svd_right_centred(points);
    let mut best: Option<(f64, CylinderFit)> = None;
    for a0 in axes {
        let b1 = normalized(
            cross(a0, if a0[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }),
            1e-12,
        )?;
        let b2 = cross(a0, b1);
        // Kasa circle fit in the plane normal to a0 for the starting centre and radius.
        let xy: Vec<(f64, f64)> =
            points.iter().map(|&p| (dot(sub(p, c0), b1), dot(sub(p, c0), b2))).collect();
        let (mut m, mut v) = ([[0.0; 3]; 3], [0.0; 3]);
        for &(x, y) in &xy {
            let row = [x, y, 1.0];
            let rhs = -(x * x + y * y);
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += row[i] * row[j];
                }
                v[i] += row[i] * rhs;
            }
        }
        let d = crate::linalg::det(&m);
        if d.abs() < 1e-18 {
            continue;
        }
        let col = |k: usize| {
            let mut mk = m;
            for r in 0..3 {
                mk[r][k] = v[r];
            }
            crate::linalg::det(&mk) / d
        };
        let (dd, ee, ff) = (col(0), col(1), col(2));
        let (cx, cy) = (-dd / 2.0, -ee / 2.0);
        let r0 = (cx * cx + cy * cy - ff).max(1e-6).sqrt();
        let resid = |x: &[f64; 5]| -> Result<Vec<f64>> {
            let a = normalized(add(a0, add(scale(b1, x[0]), scale(b2, x[1]))), 1e-12).unwrap_or(a0);
            let c = add(c0, add(scale(b1, x[2]), scale(b2, x[3])));
            Ok(points
                .iter()
                .map(|&p| {
                    let q = sub(p, c);
                    norm(sub(q, scale(a, dot(q, a)))) - x[4]
                })
                .collect())
        };
        let Ok(fit) = least_squares(resid, [0.0, 0.0, cx, cy, r0], LmOptions::default()) else {
            continue;
        };
        let r = fit.x[4].abs();
        if !r.is_finite() || r <= 0.0 {
            continue;
        }
        let axis =
            normalized(add(a0, add(scale(b1, fit.x[0]), scale(b2, fit.x[1]))), 1e-12).unwrap_or(a0);
        let cyl = CylinderFit {
            radius_nm: r,
            rms_nm: fit.rms(),
            circumference_nm: 2.0 * std::f64::consts::PI * r,
            flattened_width_nm: std::f64::consts::PI * r,
            axis,
        };
        if best.as_ref().is_none_or(|(c, _)| fit.cost < *c) {
            best = Some((fit.cost, cyl));
        }
    }
    best.map(|(_, c)| c)
}

/// Site pairs of different, unjoined tiles closer than [`CONTACT_NM`]: (pairs, tile pairs).
fn unjoined_contacts(
    pos: &Positions,
    l: usize,
    joined: &BTreeSet<(usize, usize)>,
) -> (usize, usize) {
    let cell = |p: Vec3| {
        [
            (p[0] / CONTACT_NM).floor() as i64,
            (p[1] / CONTACT_NM).floor() as i64,
            (p[2] / CONTACT_NM).floor() as i64,
        ]
    };
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for i in 0..pos.len() {
        grid.entry(cell(pos.row(i))).or_default().push(i);
    }
    let (mut n, mut pairs) = (0usize, BTreeSet::new());
    for i in 0..pos.len() {
        let (p, c) = (pos.row(i), cell(pos.row(i)));
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(v) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else { continue };
                    for &j in v {
                        if j <= i || i / l == j / l {
                            continue;
                        }
                        let key = (i / l, j / l);
                        if joined.contains(&key) {
                            continue;
                        }
                        if crate::geom::norm(crate::geom::sub(p, pos.row(j))) < CONTACT_NM {
                            n += 1;
                            pairs.insert(key);
                        }
                    }
                }
            }
        }
    }
    (n, pairs.len())
}

/// Score a relaxed lattice.
///
/// `pos` holds every copy (nm, copy `k` at rows `k * l .. (k + 1) * l`), `free` the free
/// single tile if one was solved, and `kl` the report's loop rows (a lattice join's row is
/// keyed `site#a->site#b`).
///
/// # Errors
/// [`crate::error::Error::Inconsistent`] when `pos` is not a whole number of copies.
pub fn score_lattice(
    lat: &Lattice,
    pos: &Positions,
    free: Option<&Positions>,
    kl: &[KlDetail],
) -> Result<LatticeScore> {
    let n = lat.copies();
    let l = pos.len() / n.max(1);
    if l == 0 || l * n != pos.len() {
        return Err(crate::error::Error::Inconsistent(format!(
            "{} site(s) are not {n} whole copies",
            pos.len()
        )));
    }
    let inner = interior(lat);
    let inner_set: BTreeSet<usize> = inner.iter().copied().collect();
    let rows: BTreeMap<&str, &KlDetail> = kl.iter().map(|k| (k.key.as_str(), k)).collect();
    let joins = lat.joins();
    let mut joined: BTreeSet<(usize, usize)> = BTreeSet::new();
    let (mut nj, mut nf, mut tw) = (0usize, 0usize, Vec::new());
    for j in &joins {
        let (a, b) = (j.join.a.copy, j.join.b.copy);
        joined.insert((a.min(b), a.max(b)));
        if !(inner_set.contains(&a) && inner_set.contains(&b)) {
            continue;
        }
        let key = format!("{}#{}->{}#{}", j.join.a.site, a, j.join.b.site, b);
        if let Some(r) = rows.get(key.as_str()) {
            nj += 1;
            nf += usize::from(r.formed);
            tw.push(r.twist_error_deg);
        }
    }
    let free_rows: Option<Vec<Vec3>> = free.filter(|f| f.len() == l).map(|f| f.rows().collect());
    let (dev_med, dev_p90, bend_med) = match &free_rows {
        Some(fr) => {
            let mut dev: Vec<f64> = inner
                .iter()
                .map(|&k| crate::analysis::helixfit::kabsch(&tile(pos, k, l), fr).2 * 10.0)
                .collect();
            let mut bend: Vec<f64> = inner
                .iter()
                .map(|&k| half_bend(&tile(pos, k, l), fr))
                .filter(|b| b.is_finite())
                .collect();
            (
                Some(percentile(&mut dev, 0.5)),
                Some(percentile(&mut dev, 0.9)),
                Some(percentile(&mut bend, 0.5)),
            )
        }
        None => (None, None, None),
    };
    let (contacts, contact_pairs) = unjoined_contacts(pos, l, &joined);
    let cylinder = if lat.closed {
        let cen: Vec<Vec3> = inner.iter().map(|&k| crate::linalg::mean(&tile(pos, k, l))).collect();
        fit_cylinder(&cen)
    } else {
        None
    };
    Ok(LatticeScore {
        interior_tiles: inner.len(),
        interior_joins: nj,
        interior_formed: nf,
        interior_twist_median_deg: percentile(&mut tw, 0.5),
        tile_dev_median_a: dev_med,
        tile_dev_p90_a: dev_p90,
        tile_bend_median_deg: bend_med,
        unjoined_contacts: contacts,
        unjoined_tile_pairs: contact_pairs,
        cylinder,
    })
}

#[cfg(test)]
#[path = "../tests/analysis_lattice_score.rs"]
mod tests;
