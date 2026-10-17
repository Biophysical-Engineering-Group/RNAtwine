//! Conditioning barriers: the records whose reading is not fully determined. Every
//! conditioned reading fades toward its worst case below its band's top (weight `W < 1`), so a
//! record there is held by a barrier and not by the physics the term restrains; a result with
//! such records says so ([`barriers`], reported beside the clash counts).

use crate::geom::Positions;
use crate::solve::elastic::OptionalTerms;

/// One term's records at a conditioning barrier.
#[derive(Debug, Clone, PartialEq)]
pub struct BarrierCount {
    /// The term's slot name.
    pub term: &'static str,
    /// Records (steps, windows) with a weight below 1.
    pub n: usize,
    /// The reading lowest against its band's top: which quantity, its value and the top.
    pub quantity: &'static str,
    pub reading: f64,
    pub top: f64,
}

/// One term's records, tallied one at a time.
#[derive(Debug, Clone)]
pub struct BarrierTally {
    term: &'static str,
    n: usize,
    lowest: Option<(f64, &'static str, f64, f64)>,
}

impl BarrierTally {
    #[must_use]
    pub fn new(term: &'static str) -> Self {
        Self { term, n: 0, lowest: None }
    }

    /// One record's readings, each `(quantity, reading, band top)`: counted once when any
    /// reads below its top. A reading that cannot be taken (a degenerate axis) is passed as 0.
    pub fn record(&mut self, readings: &[(&'static str, f64, f64)]) {
        let mut below = false;
        for &(q, x, top) in readings {
            let x = if x.is_finite() { x } else { 0.0 };
            if x < top {
                below = true;
                let r = x / top;
                if self.lowest.is_none_or(|(lr, ..)| r < lr) {
                    self.lowest = Some((r, q, x, top));
                }
            }
        }
        if below {
            self.n += 1;
        }
    }

    /// The tally, `None` when no record is at a barrier.
    #[must_use]
    pub fn finish(self) -> Option<BarrierCount> {
        let (_, quantity, reading, top) = self.lowest?;
        Some(BarrierCount { term: self.term, n: self.n, quantity, reading, top })
    }
}

/// Every term's records at a conditioning barrier at `pos`, in term order; terms with none
/// are omitted.
#[must_use]
pub fn barriers(t: &OptionalTerms, pos: &Positions) -> Vec<BarrierCount> {
    let mut out = Vec::new();
    for slot in [&t.crossover, &t.kl_coax, &t.propeller, &t.bend_balance, &t.curl] {
        if let Some(b) = slot.as_ref().and_then(|x| x.barrier(pos)) {
            out.push(b);
        }
    }
    if let Some(b) = t.twist.as_ref().and_then(|x| x.barrier(pos)) {
        out.push(b);
    }
    if let Some(b) = t.curvature.as_ref().and_then(|x| x.barrier(pos)) {
        out.push(b);
    }
    if let Some(b) = t.axis_bend.as_ref().and_then(|x| x.barrier(pos)) {
        out.push(b);
    }
    if let Some(b) = t.xo_bend.as_ref().and_then(|x| x.barrier(pos)) {
        out.push(b);
    }
    out
}

/// The report line: `N record(s) with W < 1 (term: count, lowest reading vs band top; ...)`.
#[must_use]
pub fn line(b: &[BarrierCount]) -> String {
    let n: usize = b.iter().map(|x| x.n).sum();
    if b.is_empty() {
        return "0 records with W < 1".to_string();
    }
    let parts: Vec<String> = b
        .iter()
        .map(|x| format!("{}: {}, {} {:.4} vs {:.4}", x.term, x.n, x.quantity, x.reading, x.top))
        .collect();
    format!("{n} record(s) with W < 1 ({})", parts.join("; "))
}

#[cfg(test)]
#[path = "../tests/solve_barrier.rs"]
mod tests;
