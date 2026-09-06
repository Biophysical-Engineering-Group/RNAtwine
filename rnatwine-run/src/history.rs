//! A bounded history of solves in this session, plus the A/B comparison
//! between any two of them.
//!
//! Comparisons use [`rnatwine_core::analysis::ab::AbRow`], with energy last
//! since a low energy with many clashes is not a good structure. This module
//! adds solve **flags** and the **termination** pairing.
//!
//! The ring drops the oldest entry, never the current one or the pinned one.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::analysis::ab::AbRow;
use rnatwine_core::analysis::report::RelaxationReport;
use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::Termination;

use crate::knobs;

/// How many runs the session keeps.
///
/// Ten is a working depth for a parameter sweep by hand.
pub const CAPACITY: usize = 10;

/// One completed solve, kept so a later run cannot destroy it.
#[derive(Debug, Clone)]
pub struct Entry {
    /// Monotonic id, 1-based. Stable across evictions, so a label the user has
    /// read stays meaningful.
    pub id: usize,
    /// Design name.
    pub design: String,
    /// The flags this run was solved under. **Recorded, not referenced** — the
    /// live flags will have moved on by the time anyone reads this.
    pub flags: Flags,
    /// The deviation from `Flags::adopted()` as a label, computed at solve time.
    pub arm: String,
    /// True when this run used the adopted path exactly.
    pub adopted: bool,
    /// Relaxed coordinates.
    pub pos: Positions,
    /// Built coordinates, for the overlay and for `AbRow`'s out-of-plane
    /// baseline.
    pub pos_built: Positions,
    /// The scored report, whole. All four metrics come off this one object, so a
    /// row cannot report a metric from one geometry beside a metric from
    /// another.
    pub report: RelaxationReport,
    /// Energy at the relaxed geometry, from the same evaluation the strain map
    /// came from.
    pub energy: f64,
    /// Seconds in `build_case`.
    pub build_s: f64,
    /// Seconds in the solve.
    pub solve_s: f64,
}

impl Entry {
    /// The comparison row, from the ported machinery.
    #[must_use]
    pub fn ab_row(&self) -> AbRow {
        AbRow::from_report(
            self.design.clone(),
            self.arm.clone(),
            self.solve_s,
            &self.report,
            &self.pos_built,
            &self.pos,
        )
    }

    /// A short label for a list: `#3 adopted` or `#4 curl_scale: 0.5 -> 1.0`.
    #[must_use]
    pub fn label(&self) -> String {
        format!("#{} {}", self.id, self.arm)
    }

    /// Approximate heap cost of this entry, bytes.
    #[must_use]
    pub fn entry_bytes(&self) -> usize {
        let coords = (self.pos.as_slice().len() + self.pos_built.as_slice().len()) * 8;
        let r = &self.report;
        let report = r.kl.len()
            * (std::mem::size_of::<rnatwine_core::analysis::report::KlDetail>() + 8)
            + r.rise_change_nm.len() * 8
            + r.clash_pairs.len() * std::mem::size_of::<rnatwine_core::analysis::report::Clash>();
        coords + report + std::mem::size_of::<Self>() + self.arm.len() + self.design.len()
    }
}

/// A bounded ring of completed solves.
#[derive(Debug, Clone, Default)]
pub struct History {
    runs: Vec<Entry>,
    next_id: usize,
    /// Entries dropped to stay inside [`CAPACITY`], so the panel can say so
    /// rather than quietly forgetting.
    pub evicted: usize,
}

impl History {
    /// An empty history.
    #[must_use]
    pub fn new() -> Self {
        Self { runs: Vec::new(), next_id: 0, evicted: 0 }
    }

    /// Record a completed solve; returns its id.
    /// `pinned` — the entry the viewer is currently showing — is never
    /// evicted, even to make room for this one.
    pub fn push(&mut self, mut e: Entry, pinned: Option<usize>) -> usize {
        self.next_id += 1;
        e.id = self.next_id;
        let id = e.id;
        self.runs.push(e);
        while self.runs.len() > CAPACITY {
            // Oldest first, skipping the pinned entry.
            let victim = self.runs.iter().position(|r| Some(r.id) != pinned).unwrap_or(0);
            self.runs.remove(victim);
            self.evicted += 1;
        }
        id
    }

    /// Every entry, oldest first.
    #[must_use]
    pub fn entries(&self) -> &[Entry] {
        &self.runs
    }

    /// How many runs are held.
    #[must_use]
    pub fn len(&self) -> usize {
        self.runs.len()
    }

    /// Whether nothing has been recorded yet.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.runs.is_empty()
    }

    /// Look one up by id.
    #[must_use]
    pub fn get(&self, id: usize) -> Option<&Entry> {
        self.runs.iter().find(|r| r.id == id)
    }

    /// The most recent entry.
    #[must_use]
    pub fn latest(&self) -> Option<&Entry> {
        self.runs.last()
    }

    /// The most recent entry before `id`, which is the natural "previous run" to
    /// compare against.
    #[must_use]
    pub fn previous_to(&self, id: usize) -> Option<&Entry> {
        let i = self.runs.iter().position(|r| r.id == id)?;
        self.runs.get(i.checked_sub(1)?)
    }

    /// Total heap cost of the history, bytes.
    #[must_use]
    pub fn bytes(&self) -> usize {
        self.runs.iter().map(Entry::entry_bytes).sum()
    }

    /// Drop everything. Used when a different design is loaded: comparing arms
    /// across two designs is a category error, and the design name is in every row
    /// so it cannot happen silently.
    pub fn clear(&mut self) {
        self.runs.clear();
        self.evicted = 0;
    }
}

/// One metric, side by side, with the direction of travel.
#[derive(Debug, Clone, PartialEq)]
pub struct MetricPair {
    /// Metric name.
    pub name: &'static str,
    /// Baseline, formatted.
    pub a: String,
    /// Comparison, formatted.
    pub b: String,
    /// `b - a` for scalars, formatted; `""` for counts where a delta reads
    /// worse than the two values.
    pub delta: String,
    /// True when the two differ at all.
    pub changed: bool,
}

/// The A/B between two runs: all four solve metrics, termination label, and
/// per-KL gap/twist detail for each — not energy or `formed` alone, since
/// either can mask real differences the other metrics show.
#[derive(Debug, Clone)]
pub struct Comparison {
    /// Baseline run label.
    pub a_label: String,
    /// Comparison run label.
    pub b_label: String,
    /// The ported row for A.
    pub a_row: AbRow,
    /// The ported row for B.
    pub b_row: AbRow,
    /// Flag-level differences between the two arms, as `name: a -> b`.
    pub flag_changes: Vec<String>,
    /// The metric table.
    pub metrics: Vec<MetricPair>,
    /// Per-KL gap and twist, paired by loop key.
    pub kl: Vec<KlPair>,
    /// A caveat when the two are not comparable as parameter arms, or `None`.
    pub caveat: Option<String>,
    /// Set when the two arms were solved under **different objective functions**,
    /// which makes the energy delta uninterpretable — see [`ENERGY_NOT_COMPARABLE`].
    pub energy_incomparable: bool,
}

/// Why an energy delta between two parameter arms is not a quality ranking:
/// changing a physics flag changes the objective function, so the
/// difference measures nothing about the structures.
pub const ENERGY_NOT_COMPARABLE: &str =
    "The two arms were solved under DIFFERENT objective functions, so this energy delta is not \
     a quality ranking — lowering a term's scale lowers the total by construction. Rescoring \
     both geometries under the baseline objective can give an opposite sign. Rank these arms \
     by the four metrics above, not by the energy.";

/// One loop's gap and twist under both arms.
#[derive(Debug, Clone, PartialEq)]
pub struct KlPair {
    /// Loop key, e.g. `"0_3"`.
    pub key: String,
    /// Mean rung gap under A, Angstrom.
    pub gap_a: f64,
    /// Under B.
    pub gap_b: f64,
    /// Twist-register error under A, degrees.
    pub twist_a: f64,
    /// Under B.
    pub twist_b: f64,
    /// Register test under A. **Never shown without the gap and twist.**
    pub formed_a: bool,
    /// Under B.
    pub formed_b: bool,
    /// True when the loop was already paired in the export, under A. The
    /// pre-closed and travelled populations fail differently and must not be
    /// pooled.
    pub was_closed: bool,
}

/// Build the comparison between two recorded runs.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn compare(a: &Entry, b: &Entry) -> Comparison {
    let (ra, rb) = (&a.report, &b.report);
    let a_row = a.ab_row();
    let b_row = b.ab_row();

    let num = |name: &'static str, x: f64, y: f64, dp: usize| MetricPair {
        name,
        a: format!("{x:.dp$}"),
        b: format!("{y:.dp$}"),
        delta: format!("{:+.dp$}", y - x),
        changed: (y - x).abs() > 0.0,
    };
    let cnt = |name: &'static str, x: usize, y: usize| MetricPair {
        name,
        a: x.to_string(),
        b: y.to_string(),
        delta: if y == x {
            String::new()
        } else {
            #[allow(clippy::cast_possible_wrap)]
            let d = y as i64 - x as i64;
            format!("{d:+}")
        },
        changed: x != y,
    };
    let frac = |name: &'static str, x: (usize, usize), y: (usize, usize)| MetricPair {
        name,
        a: format!("{}/{}", x.0, x.1),
        b: format!("{}/{}", y.0, y.1),
        delta: String::new(),
        changed: x != y,
    };
    let text = |name: &'static str, x: &str, y: &str| MetricPair {
        name,
        a: x.to_string(),
        b: y.to_string(),
        delta: String::new(),
        changed: x != y,
    };

    // Reading order matches `RelaxationReport::summary`; termination is first since it qualifies everything below it.
    let metrics = vec![
        text("termination", &ra.termination_label(), &rb.termination_label()),
        frac(
            "KLs formed (twist register)",
            (ra.kl_formed_n(), ra.kl_total()),
            (rb.kl_formed_n(), rb.kl_total()),
        ),
        cnt("hard clashes (<0.45 nm)", ra.n_clashes_045, rb.n_clashes_045),
        cnt("close contacts (<0.60 nm)", ra.clash_pairs.len(), rb.clash_pairs.len()),
        num("RMSD from built, nm", ra.rmsd_nm, rb.rmsd_nm, 6),
        frac(
            "stacks disturbed",
            (ra.stacks_disturbed, ra.stacks_total),
            (rb.stacks_disturbed, rb.stacks_total),
        ),
        num("worst rise change, nm", ra.worst_rise_change_nm, rb.worst_rise_change_nm, 6),
        cnt("winding defects (|net twist| > 180 deg)", ra.winding_defects, rb.winding_defects),
        num("max displacement, nm", ra.max_disp_nm, rb.max_disp_nm, 6),
        num("out-of-plane, nm", a_row.oop_nm, b_row.oop_nm, 4),
        num("out-of-plane built, nm", a_row.oop_built_nm, b_row.oop_built_nm, 4),
        cnt("iterations", ra.n_iter, rb.n_iter),
        num("solve time, s", a.solve_s, b.solve_s, 2),
        // Last, deliberately — see `ENERGY_NOT_COMPARABLE`: across two
        // parameter arms this delta is not a quality ranking at all.
        num("energy, pN*nm", a.energy, b.energy, 6),
    ];

    // Loops are paired by key, not index — `min_bp` can change which loops are scored.
    let kl: Vec<KlPair> = ra
        .kl
        .iter()
        .filter_map(|ka| {
            let kb = rb.kl.iter().find(|k| k.key == ka.key)?;
            Some(KlPair {
                key: ka.key.clone(),
                gap_a: ka.gap_ang,
                gap_b: kb.gap_ang,
                twist_a: ka.twist_error_deg,
                twist_b: kb.twist_error_deg,
                formed_a: ka.formed,
                formed_b: kb.formed,
                was_closed: ka.was_closed,
            })
        })
        .collect();

    let flag_changes = flag_diff(&a.flags, &b.flags);
    // Any physics-flag difference makes the energy delta uninterpretable (see ENERGY_NOT_COMPARABLE); `plain_maxiter` alone doesn't, since it only moves where the solver stops.
    let energy_incomparable = flag_changes.iter().any(|c| !c.starts_with("plain_maxiter:"));

    // Reasons the two are not a clean parameter A/B, in order of severity.
    let mut caveats: Vec<String> = Vec::new();
    if a.design != b.design {
        caveats.push(format!(
            "these are DIFFERENT DESIGNS ({} and {}) — this is not a parameter comparison",
            a.design, b.design
        ));
    }
    if ra.n_nt != rb.n_nt {
        caveats.push(format!(
            "different nucleotide counts ({} and {}); RMSD and the out-of-plane extent are not \
             comparable across them",
            ra.n_nt, rb.n_nt
        ));
    }
    if a.flags.min_bp != b.flags.min_bp {
        caveats.push(format!(
            "min_bp differs ({} and {}), which reaches build_case through CaseOptions::min_kl_bp \
             — these are two TOPOLOGIES, not one topology under two parameter sets",
            a.flags.min_bp, b.flags.min_bp
        ));
    }
    if kl.len() != ra.kl.len() || kl.len() != rb.kl.len() {
        caveats.push(format!(
            "the two runs scored different loop sets ({} and {} loops, {} in common); only the \
             loops present in both are paired",
            ra.kl.len(),
            rb.kl.len(),
            kl.len()
        ));
    }
    for (label, r) in [(&a.arm, ra), (&b.arm, rb)] {
        if r.termination != Termination::Converged {
            caveats.push(format!(
                "{label} ended {} — that iterate is not a minimum, so its metrics describe \
                 wherever the solver stopped",
                r.termination.as_str()
            ));
        } else if r.stalled {
            caveats.push(format!(
                "{label} ended {} — {}",
                r.termination_label(),
                Termination::STALL_CAVEAT
            ));
        }
    }
    if flag_changes.is_empty() && a.design == b.design {
        caveats.push(
            "the two arms have IDENTICAL flags; any difference below is not attributable to a \
             parameter"
                .to_string(),
        );
    }

    Comparison {
        a_label: a.label(),
        b_label: b.label(),
        a_row,
        b_row,
        flag_changes,
        metrics,
        kl,
        caveat: if caveats.is_empty() { None } else { Some(caveats.join("; ")) },
        energy_incomparable,
    }
}

/// Flag-level differences between two arms, as `name: a -> b`.
///
/// Iterates [`knobs::knobs`] so only exposed knobs can appear.
#[must_use]
pub fn flag_diff(a: &Flags, b: &Flags) -> Vec<String> {
    let mut out: Vec<String> = knobs::knobs()
        .into_iter()
        .filter_map(|k| {
            let (x, y) = (knobs::get(a, k.name())?, knobs::get(b, k.name())?);
            (x != y).then(|| format!("{}: {x} -> {y}", k.name()))
        })
        .collect();
    let show = |p: &Option<String>| p.clone().unwrap_or_else(|| "none".to_string());
    if a.reference_dat != b.reference_dat {
        out.push(format!(
            "reference_dat: {} -> {}  [the KL template comes from a different design]",
            show(&a.reference_dat),
            show(&b.reference_dat)
        ));
    }
    if a.reference_txt != b.reference_txt {
        out.push(format!(
            "reference_txt: {} -> {}",
            show(&a.reference_txt),
            show(&b.reference_txt)
        ));
    }
    out
}

impl Comparison {
    /// The comparison as plain text, for the CLI and for a copy-out.
    ///
    /// Emits `AbRow::summary()`, then the paired table, then KL detail.
    #[must_use]
    pub fn text(&self) -> String {
        let mut s = String::new();
        s.push_str(&format!("A  {}\n   {}\n", self.a_label, self.a_row.summary()));
        s.push_str(&format!("B  {}\n   {}\n", self.b_label, self.b_row.summary()));

        s.push_str("\nparameter changes A -> B\n");
        if self.flag_changes.is_empty() {
            s.push_str("  (none)\n");
        } else {
            for c in &self.flag_changes {
                s.push_str(&format!("  {c}\n"));
            }
        }

        s.push_str(&format!("\n{:<28} {:>16} {:>16} {:>12}\n", "metric", "A", "B", "delta"));
        for m in &self.metrics {
            s.push_str(&format!(
                "{:<28} {:>16} {:>16} {:>12}{}\n",
                m.name,
                m.a,
                m.b,
                m.delta,
                if m.changed { "" } else { "   =" }
            ));
        }

        if !self.kl.is_empty() {
            // Gap AND twist, never the boolean alone.
            s.push_str(&format!(
                "\n{:<10} {:>10} {:>10} {:>12} {:>12}  {}\n",
                "KL", "gap A", "gap B", "twist A", "twist B", "formed A/B"
            ));
            for k in &self.kl {
                s.push_str(&format!(
                    "{:<10} {:>10.3} {:>10.3} {:>12.2} {:>12.2}  {}/{}{}\n",
                    k.key,
                    k.gap_a,
                    k.gap_b,
                    k.twist_a,
                    k.twist_b,
                    if k.formed_a { "yes" } else { "no" },
                    if k.formed_b { "yes" } else { "no" },
                    if k.was_closed { "  (pre-closed)" } else { "" }
                ));
            }
            s.push_str(
                "  gap is in Angstrom, twist error in degrees. `formed` is a 5-degree TWIST \
                 REGISTER test,\n  not a distance test: a loop can read `no` with every rung gap \
                 closed at 10.03 A.\n",
            );
        }

        if self.energy_incomparable {
            s.push_str(&format!("\nENERGY: {ENERGY_NOT_COMPARABLE}\n"));
        }
        if let Some(c) = &self.caveat {
            s.push_str(&format!("\nCAVEAT: {c}\n"));
        }
        s
    }
}

#[cfg(test)]
#[path = "tests/history.rs"]
mod tests;
