//! Seat a cell pyFuRNAce drew among carried cells on the carried nucleotides it bonds to.
//!
//! pyFuRNAce places a new cell by its join to one neighbour, so between cells that carry an
//! import's coordinates its other end can land nanometres from the nucleotide it bonds to.
//! The cell keeps its shape and moves rigidly so the frames it expects at its ends (its
//! dummy ends) fit those nucleotides on position and stacking normal. oxDNA units throughout.
//!
//! Long-form notes: docs/pdb_import.md

use crate::geom::{dist, Vec3};
use crate::io::elastic_build::Configuration;
use crate::io::pyfurnace_json::{CellSeat, Frame};
use crate::linalg::{add, mat_vec, rigid_align, scale, Mat3};
use crate::model::strands::Strands;

/// An end that misses its carried nucleotide by more than this, nm, is not seated.
pub const SEAT_TOL_NM: f64 = 0.1;
/// A cell whose drawn frames are not its declared ones moved rigidly, to within this RMS
/// (oxDNA units), was not placed by pyFuRNAce as one piece and is left alone.
const RIGID_TOL_OXU: f64 = 1e-3;
/// Length of the a1 and a3 arms that turn a frame into points for a fit, oxDNA units.
const ARM_OXU: f64 = 0.5;

/// One end of a group that bonds to a carried nucleotide.
struct End {
    carried: usize,
    site: usize,
    expect_pos: Vec3,
    expect_a3: Vec3,
}

/// Seat every drawn cell, in place, and return one report line per cell group moved or
/// refused. Cells whose nucleotides bond to each other move together. A group moves only
/// when two or more of its ends bond to carried nucleotides and one misses by more than
/// [`SEAT_TOL_NM`], and only if the move shortens the longest of those join steps.
pub fn seat_drawn_cells(
    conf: &mut Configuration,
    strands: &Strands,
    seats: &[CellSeat],
    oxu_to_nm: f64,
) -> Vec<String> {
    let mut notes = Vec::new();
    for group in groups(seats, strands) {
        let members: Vec<&CellSeat> = group.iter().map(|&k| &seats[k]).collect();
        let label = members.iter().map(|s| s.label.as_str()).collect::<Vec<_>>().join(" + ");
        let mut sites: Vec<usize> = members.iter().flat_map(|s| s.sites.iter().copied()).collect();
        sites.sort_unstable();
        let span = format!("{}-{}", sites[0], sites[sites.len() - 1]);
        let mut ends: Vec<End> = Vec::new();
        let mut rigid = true;
        for s in &members {
            let (r, t, rms) = declared_to_drawn(conf, s);
            if rms > RIGID_TOL_OXU {
                rigid = false;
                break;
            }
            for &(nb, ref d) in &s.anchors {
                let Some(&site) = s
                    .sites
                    .iter()
                    .find(|&&g| g.abs_diff(nb) == 1 && strands.is_covalent_step(g.min(nb)))
                else {
                    continue;
                };
                ends.push(End {
                    carried: nb,
                    site,
                    expect_pos: add(mat_vec(&r, d[0]), t),
                    expect_a3: mat_vec(&r, d[2]),
                });
            }
        }
        if !rigid {
            notes.push(format!(
                "{label} ({span}) left as drawn: its drawn coordinates are not its declared ones \
                 moved as one piece"
            ));
            continue;
        }
        let miss: Vec<f64> =
            ends.iter().map(|e| dist(e.expect_pos, conf.com.row(e.carried)) * oxu_to_nm).collect();
        let worst = miss.iter().copied().fold(0.0, f64::max);
        if worst <= SEAT_TOL_NM {
            continue;
        }
        if ends.len() < 2 {
            notes.push(format!(
                "{label} ({span}) left as drawn: {worst:.2} nm off the carried nucleotide it joins, \
                 but it joins only one, which does not fix its pose"
            ));
            continue;
        }
        let mut src = Vec::with_capacity(2 * ends.len());
        let mut dst = Vec::with_capacity(2 * ends.len());
        for e in &ends {
            src.extend([e.expect_pos, add(e.expect_pos, scale(e.expect_a3, ARM_OXU))]);
            let c = conf.com.row(e.carried);
            dst.extend([c, add(c, scale(conf.a3.row(e.carried), ARM_OXU))]);
        }
        let (r, t) = rigid_align(&src, &dst);
        let moved = |p: Vec3| add(mat_vec(&r, p), t);
        let step = |e: &End, p: Vec3| dist(p, conf.com.row(e.carried)) * oxu_to_nm;
        let before: Vec<f64> = ends.iter().map(|e| step(e, conf.com.row(e.site))).collect();
        let after: Vec<f64> = ends.iter().map(|e| step(e, moved(conf.com.row(e.site)))).collect();
        let (b_max, a_max) =
            (before.iter().copied().fold(0.0, f64::max), after.iter().copied().fold(0.0, f64::max));
        let fmt = |v: &[f64]| v.iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>().join("/");
        if a_max >= b_max {
            notes.push(format!(
                "{label} ({span}) left as drawn: seating it on the carried nucleotides it joins \
                 would not shorten its join steps ({} nm, {} after)",
                fmt(&before),
                fmt(&after)
            ));
            continue;
        }
        let shift = sites
            .iter()
            .map(|&i| dist(moved(conf.com.row(i)), conf.com.row(i)))
            .fold(0.0, f64::max);
        for &i in &sites {
            conf.com.set_row(i, moved(conf.com.row(i)));
            conf.a1.set_row(i, mat_vec(&r, conf.a1.row(i)));
            conf.a3.set_row(i, mat_vec(&r, conf.a3.row(i)));
        }
        notes.push(format!(
            "{label} ({span}, {} nt) was drawn off the carried nucleotides it joins: its ends \
             missed them by {} nm, join steps {} nm. Moved rigidly onto them (turned {:.0} deg, \
             up to {:.2} nm): join steps now {} nm",
            sites.len(),
            fmt(&miss),
            fmt(&before),
            turn_deg(&r),
            shift * oxu_to_nm,
            fmt(&after)
        ));
    }
    notes
}

/// The rigid move taking a cell's declared frames onto its drawn ones, and its RMS residual
/// over the frame points, oxDNA units.
fn declared_to_drawn(conf: &Configuration, s: &CellSeat) -> (Mat3, Vec3, f64) {
    let mut src = Vec::with_capacity(3 * s.sites.len());
    let mut dst = Vec::with_capacity(3 * s.sites.len());
    for (&g, f) in s.sites.iter().zip(&s.frames) {
        src.extend(points(f));
        dst.extend(points(&[conf.com.row(g), conf.a1.row(g), conf.a3.row(g)]));
    }
    let (r, t) = rigid_align(&src, &dst);
    let ss: f64 =
        src.iter().zip(&dst).map(|(p, q)| dist(add(mat_vec(&r, *p), t), *q).powi(2)).sum();
    (r, t, (ss / src.len() as f64).sqrt())
}

/// A frame as three points: the position and the ends of its a1 and a3 arms.
fn points(f: &Frame) -> [Vec3; 3] {
    [f[0], add(f[0], scale(f[1], ARM_OXU)), add(f[0], scale(f[2], ARM_OXU))]
}

/// Rotation angle of a proper rotation, degrees.
fn turn_deg(r: &Mat3) -> f64 {
    ((r[0][0] + r[1][1] + r[2][2] - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees()
}

/// Seats whose nucleotides bond to each other, as groups of indices into `seats`.
fn groups(seats: &[CellSeat], strands: &Strands) -> Vec<Vec<usize>> {
    let owner: std::collections::HashMap<usize, usize> =
        seats.iter().enumerate().flat_map(|(k, s)| s.sites.iter().map(move |&g| (g, k))).collect();
    let mut parent: Vec<usize> = (0..seats.len()).collect();
    fn root(p: &mut [usize], mut k: usize) -> usize {
        while p[k] != k {
            p[k] = p[p[k]];
            k = p[k];
        }
        k
    }
    for (&g, &k) in &owner {
        if let Some(&k2) = owner.get(&(g + 1)) {
            if k2 != k && strands.is_covalent_step(g) {
                let (a, b) = (root(&mut parent, k), root(&mut parent, k2));
                parent[a] = b;
            }
        }
    }
    let mut by_root: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for k in 0..seats.len() {
        let r = root(&mut parent, k);
        by_root.entry(r).or_default().push(k);
    }
    by_root.into_values().collect()
}

#[cfg(test)]
#[path = "../tests/model_cell_seat.rs"]
mod tests;
