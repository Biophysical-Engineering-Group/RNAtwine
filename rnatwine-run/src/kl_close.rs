//! Driver-first closing of a tile's clasps (`kl_close_order = "driver_first"`): which loops
//! are ordered, in what order, and what each stage did. The stages themselves run in
//! [`crate::session`], before the usual solves: the first with only the driver closing (the
//! other clasps given the role open), each next with one more. Parallel clasps closed all at
//! once can wind around each other; one at a time, each closes against a structure the ones
//! before it already hold. The schedule only: the final solves carry every loop, so the
//! energy function and `score` are unchanged.
//!
//! Long-form notes: docs/assembly.md

use anyhow::{bail, Result};
use rnatwine_core::geom::Positions;
use rnatwine_core::model::loop_roles::{LoopInfo, Role, DRAWN_OPEN_NM};

/// A stage's newly closing clasp counts as seated when its register is formed, or when its
/// mean rung is within this of the loop's target, Angstrom: met in distance, so the next
/// stage's whole cage can turn it into register (the phase gate's per-rung tolerance).
pub const SEATED_GAP_TOL_ANG: f64 = 1.5;

/// Iterations a stage after the first may take: it starts from the previous stage's result,
/// with one more clasp to close, as a stiffness-ramp stage of an assembly does.
pub const FOLLOWER_MAXITER: usize = 20_000;

/// One stage of a driver-first closing order.
#[derive(Debug, Clone, PartialEq)]
pub struct Stage {
    /// The clasps closing in it, the one it adds last.
    pub active: Vec<String>,
    /// The energy under the stage's model (the clasps still to come left open): never
    /// comparable to the run's final energy.
    pub energy: f64,
    pub termination: String,
    pub iterations: usize,
    pub solve_s: f64,
    /// The clasp the stage added, as the stage left it: its mean rung (Angstrom) against its
    /// target, its register error (degrees), whether formed, and whether seated
    /// ([`SEATED_GAP_TOL_ANG`]).
    pub gap_ang: f64,
    pub gap_target_ang: f64,
    pub twist_error_deg: f64,
    pub formed: bool,
    pub seated: bool,
}

/// The closing order a run took.
#[derive(Debug, Clone, PartialEq)]
pub struct KlClose {
    /// The clasps, in the order they close, with their halves' separation where the run
    /// starts, nm.
    pub order: Vec<(String, f64)>,
    /// How the order was chosen: `"kl_close_keys"`, or `"nearest first"`.
    pub chosen_by: &'static str,
    /// The stages run before the usual solves.
    pub stages: Vec<Stage>,
    /// Why the stages were not run, or were set aside (the clasps then closed together from
    /// the run's start).
    pub note: Option<String>,
}

impl KlClose {
    /// The report's lines.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let order: Vec<String> =
            self.order.iter().map(|(k, d)| format!("{k} ({d:.1} nm apart)")).collect();
        let mut out = vec![format!(
            "driver_first: clasps in order {} ({})",
            if order.is_empty() { "none".to_string() } else { order.join(", ") },
            self.chosen_by
        )];
        for (i, s) in self.stages.iter().enumerate() {
            let added = s.active.last().map_or("-", String::as_str);
            out.push(format!(
                "stage {} [{}]: E {:.6} (not comparable to the final energy), {}, {} \
                 iteration(s), {:.2} s; loop {added}: gap {:.2} A against {:.2}, register {:.2} \
                 deg off, {}",
                i + 1,
                s.active.join(", "),
                s.energy,
                s.termination,
                s.iterations,
                s.solve_s,
                s.gap_ang,
                s.gap_target_ang,
                s.twist_error_deg,
                match (s.formed, s.seated) {
                    (true, _) => "formed",
                    (false, true) => "met, register to come",
                    (false, false) => "not seated",
                }
            ));
        }
        if let Some(n) = &self.note {
            out.push(n.clone());
        }
        out
    }
}

/// The distance between the centers of a loop's two halves at `pos`, nm; `None` when a half
/// lies outside `pos`.
#[must_use]
pub fn halves_apart_nm(pos: &Positions, halves: [(usize, usize); 2]) -> Option<f64> {
    let centre = |(a, b): (usize, usize)| -> Option<[f64; 3]> {
        if b < a || b >= pos.len() {
            return None;
        }
        let n = (b - a + 1) as f64;
        let mut c = [0.0; 3];
        for i in a..=b {
            let r = pos.row(i);
            (0..3).for_each(|k| c[k] += r[k] / n);
        }
        Some(c)
    };
    let (p, q) = (centre(halves[0])?, centre(halves[1])?);
    Some((0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt())
}

/// The clasps a driver-first schedule orders, and their order. A clasp is a loop with role
/// close that the drawing leaves open (halves more than [`DRAWN_OPEN_NM`] apart) and that is
/// still open where the run starts (`apart`, the halves' separation there, nm). `keys`, the
/// `kl_close_keys` list, puts the clasps it names first, in its order; the rest follow nearest
/// first, ties in the design's order.
///
/// # Errors
/// A key that is not a clasp, naming the clasps.
pub fn clasp_order(
    loops: &[LoopInfo],
    apart: &dyn Fn(&LoopInfo) -> f64,
    keys: &str,
) -> Result<(Vec<(String, f64)>, &'static str)> {
    let clasps: Vec<(String, f64)> = loops
        .iter()
        .filter(|l| l.role == Role::Close && l.drawn_open())
        .map(|l| (l.key.clone(), apart(l)))
        .filter(|(_, d)| *d > DRAWN_OPEN_NM)
        .collect();
    let named: Vec<&str> = keys.split(',').map(str::trim).filter(|k| !k.is_empty()).collect();
    let mut order: Vec<(String, f64)> = Vec::new();
    for k in &named {
        let Some(c) = clasps.iter().find(|c| c.0 == *k) else {
            let all: Vec<&str> = clasps.iter().map(|c| c.0.as_str()).collect();
            bail!(
                "kl_close_keys names {k:?}, which is not a clasp of this run (a loop with role \
                 close, open in the drawing and where the run starts); its clasps are: {}",
                if all.is_empty() { "none".to_string() } else { all.join(", ") }
            );
        };
        if !order.iter().any(|o| o.0 == c.0) {
            order.push(c.clone());
        }
    }
    let mut rest: Vec<(String, f64)> =
        clasps.into_iter().filter(|c| !order.iter().any(|o| o.0 == c.0)).collect();
    // Stable: equal separations keep the design's order.
    rest.sort_by(|a, b| a.1.total_cmp(&b.1));
    order.extend(rest);
    Ok((order, if named.is_empty() { "nearest first" } else { "kl_close_keys" }))
}

#[cfg(test)]
#[path = "tests/kl_close.rs"]
mod tests;
