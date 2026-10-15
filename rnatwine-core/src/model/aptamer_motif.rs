//! Library aptamers held at their reference deposit's geometry wherever a design carries
//! them, as the kissing-loop family is held at its templates.
//!
//! Which nucleotides the cage holds is not chosen by hand: it is the lock
//! `import --cage interactions` writes for the reference deposit (its rigid interaction
//! cluster plus the paired nucleotides flanking it), applied to every instance. The rests are
//! the deposit's own site positions as an import reads them, so an instance in an import and
//! in a pyFuRNAce design is held to the same shape.
//!
//! One aptamer so far, iSpinach, from PDB 5OB3 (2.0 A, the free aptamer pyFuRNAce's
//! `Ispinach()` is modeled from). An instance is found by its two halves' letters, each
//! within one strand, closed by the two pairs that bound the motif in the deposit; a design
//! that declares neither pair does not carry the motif as the deposit folds it.

use std::collections::{BTreeSet, HashSet};

use crate::io::pyfurnace_json::MotifCell;
use crate::model::motif_lock::{LockedMotif, MotifLockPlan};
use crate::model::strands::Strands;

/// A library aptamer: its two halves, the pairs that close it, and its caged sites.
#[derive(Debug, Clone, Copy)]
pub struct AptamerMotif {
    /// Report label.
    pub name: &'static str,
    /// Reference deposit.
    pub reference: &'static str,
    /// The two halves, each 5'->3'.
    pub halves: [&'static str; 2],
    /// Pairs that bound the motif, as (offset in half 0, offset in half 1).
    pub closing: [(usize, usize); 2],
    /// Caged sites as (half, offset), in the order of [`Self::sites_nm`].
    pub members: &'static [(usize, usize)],
    /// The reference's pairs among the members, as indices into [`Self::members`].
    pub pairs: &'static [(usize, usize)],
    /// Site positions in the reference, nm (an import's site convention), centered.
    pub sites_nm: &'static [[f64; 3]],
}

/// iSpinach's 5' half (5OB3 residues 10-26) and 3' half (39-60).
pub const ISPINACH_HALVES: [&str; 2] = ["GUGAGGGUCGGGUCCAG", "CUGUUGAGUAGAGUGUGGGCUC"];

/// The 5OB3 interaction lock: 5' half 0-13, 3' half 2-21 (34 of the 39 nucleotides). The
/// three pairs of the upper stem above the U42 bulge, less the one the lock flanks, are left
/// to the duplex model.
pub const ISPINACH_MEMBERS: [(usize, usize); 34] = [
    (0, 0),
    (0, 1),
    (0, 2),
    (0, 3),
    (0, 4),
    (0, 5),
    (0, 6),
    (0, 7),
    (0, 8),
    (0, 9),
    (0, 10),
    (0, 11),
    (0, 12),
    (0, 13),
    (1, 2),
    (1, 3),
    (1, 4),
    (1, 5),
    (1, 6),
    (1, 7),
    (1, 8),
    (1, 9),
    (1, 10),
    (1, 11),
    (1, 12),
    (1, 13),
    (1, 14),
    (1, 15),
    (1, 16),
    (1, 17),
    (1, 18),
    (1, 19),
    (1, 20),
    (1, 21),
];

/// The pairs 5OB3's import reads among the members: 5'0-3'21, 5'2-3'19, 5'8-3'16, 5'12-3'6,
/// 5'13-3'5.
pub const ISPINACH_PAIRS: [(usize, usize); 5] = [(0, 33), (2, 31), (8, 28), (12, 18), (13, 17)];

/// Site positions of the 34 members in the 5OB3 import, nm, centered.
pub const ISPINACH_SITES_NM: [[f64; 3]; 34] = [
    [-1.428573, -0.602324, 1.222737],
    [-1.338809, -0.663313, 0.838243],
    [-1.323114, -0.503917, 0.272906],
    [-1.108537, -0.311451, -0.042471],
    [-0.704051, -0.082700, -0.275521],
    [-0.032730, -0.003172, -0.501991],
    [0.249558, 0.379160, -0.551403],
    [-0.391140, 1.120240, -0.860274],
    [-0.294949, 0.700277, -0.088084],
    [0.180404, 0.705009, 0.186160],
    [0.625934, 0.581117, 0.381220],
    [0.995552, 0.288871, 0.320728],
    [1.304387, 0.130430, 0.130292],
    [1.510212, -0.026663, -0.285487],
    [1.293188, 0.746215, -1.236027],
    [0.676680, 0.605288, -1.005948],
    [0.436920, 0.570970, -1.855043],
    [1.048977, 0.210495, -1.122941],
    [0.871039, -0.137865, -0.765169],
    [0.374955, -0.612582, -0.384042],
    [-0.332771, -0.351150, -0.333023],
    [-0.156601, -1.329178, -0.224350],
    [0.294252, -0.708724, 0.130678],
    [0.797547, -0.991706, -0.150056],
    [0.796912, -0.390026, 0.519704],
    [1.134993, -0.705971, 1.185339],
    [0.423198, -0.015316, 0.837731],
    [0.038427, -0.540138, 0.483221],
    [0.021292, 0.276482, 0.750675],
    [-0.404549, 0.640325, 0.649925],
    [-0.824339, 0.621251, 0.482178],
    [-1.208921, 0.443570, 0.415404],
    [-1.576692, 0.099473, 0.331648],
    [-1.948653, -0.142979, 0.543042],
];

/// iSpinach, from 5OB3.
pub const ISPINACH: AptamerMotif = AptamerMotif {
    name: "iSpinach",
    reference: "5OB3",
    halves: ISPINACH_HALVES,
    closing: [(0, 21), (16, 0)],
    members: &ISPINACH_MEMBERS,
    pairs: &ISPINACH_PAIRS,
    sites_nm: &ISPINACH_SITES_NM,
};

/// Every library aptamer.
pub const LIBRARY: [AptamerMotif; 1] = [ISPINACH];

/// One instance of a library aptamer in a design.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Instance {
    pub name: &'static str,
    /// First nucleotide of each half.
    pub starts: [usize; 2],
    /// Design index of each member, in [`AptamerMotif::members`] order.
    pub sites: Vec<usize>,
}

impl Instance {
    /// `name:start0,start1`.
    #[must_use]
    pub fn label(&self) -> String {
        format!("{}:{},{}", self.name, self.starts[0], self.starts[1])
    }
}

/// Every instance of `motif` in a design: each half's letters within one strand, and both
/// closing pairs in `pairs`.
#[must_use]
pub fn find(
    motif: &AptamerMotif,
    seq: &str,
    pairs: &[(usize, usize)],
    strands: &Strands,
) -> Vec<Instance> {
    let seq = seq.as_bytes();
    let declared: HashSet<(usize, usize)> =
        pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    let hits = |half: &str| -> Vec<usize> {
        let h = half.as_bytes();
        if h.is_empty() || seq.len() < h.len() {
            return Vec::new();
        }
        (0..=seq.len() - h.len())
            .filter(|&i| &seq[i..i + h.len()] == h)
            .filter(|&i| i + h.len() <= strands.n_nt() && strands.same_strand(i, i + h.len() - 1))
            .collect()
    };
    let mut out = Vec::new();
    for a in hits(motif.halves[0]) {
        for b in hits(motif.halves[1]) {
            let closed = motif.closing.iter().all(|&(oa, ob)| {
                let (u, v) = (a + oa, b + ob);
                declared.contains(&(u.min(v), u.max(v)))
            });
            if !closed {
                continue;
            }
            let sites =
                motif.members.iter().map(|&(h, o)| if h == 0 { a + o } else { b + o }).collect();
            out.push(Instance { name: motif.name, starts: [a, b], sites });
        }
    }
    out
}

/// The aptamer cages for a design, and what was skipped.
#[derive(Debug, Clone, Default)]
pub struct AptamerPlan {
    pub plan: MotifLockPlan,
    /// Instances skipped for sharing nucleotides with a deposit-derived cage: label, shared.
    pub skipped_overlap: Vec<(String, usize)>,
}

/// Plan a cage for every library aptamer the design carries. All member pairs are caged at
/// `k_cage`, a reference pair the design's list lacks at `k_pair`, and an edge the model
/// already carries between two members is re-rested on the reference distance, as
/// [`crate::model::motif_lock`] does for a declared motif. An instance sharing a nucleotide
/// with `governed` (a kissing-loop cage) is skipped and reported; two instances sharing one
/// keep the first.
#[must_use]
pub fn plan(
    seq: &str,
    pairs: &[(usize, usize)],
    strands: &Strands,
    have: &HashSet<(usize, usize)>,
    governed: &BTreeSet<usize>,
    pos: &crate::geom::Positions,
    k_cage: f64,
    k_pair: f64,
) -> AptamerPlan {
    let mut out = AptamerPlan::default();
    let declared: HashSet<(usize, usize)> =
        pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    for motif in &LIBRARY {
        for inst in find(motif, seq, pairs, strands) {
            let shared = inst
                .sites
                .iter()
                .filter(|g| governed.contains(g) || out.plan.governed.contains(g))
                .count();
            if shared > 0 {
                out.skipped_overlap.push((inst.label(), shared));
                continue;
            }
            let cell = MotifCell {
                row: inst.starts[0],
                col: inst.starts[1],
                motif_type: motif.name.into(),
                autopairing: false,
                sites: inst.sites.clone(),
                sequence: inst.sites.iter().map(|&g| char::from(seq.as_bytes()[g])).collect(),
                coords_nm: motif.sites_nm.to_vec(),
                pairs: motif.pairs.to_vec(),
                n_missing_coords: 0,
                lock_coords: true,
                measured: true,
            };
            let locked: LockedMotif = crate::model::motif_lock::cage_one(
                &cell,
                have,
                &declared,
                pos,
                k_cage,
                k_pair,
                &mut out.plan,
            );
            out.plan.report.locked.push(locked);
        }
    }
    out
}

#[cfg(test)]
#[path = "../tests/model_aptamer_motif.rs"]
mod tests;
