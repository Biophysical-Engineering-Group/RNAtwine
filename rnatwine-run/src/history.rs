//! A bounded history of solves in this session, and the A/B between two of them.
//!
//! Re-running under edited parameters is the point of an editable panel, and a
//! re-run whose result overwrites the previous one makes parameter work
//! guesswork: the user would be comparing a number on screen against a number
//! they remember. So every completed solve is kept, labelled with its
//! deviation from the adopted path, and any two can be put side by side.
//!
//! # The comparison is [`rnatwine_core::analysis::ab`], not a local one
//!
//! [`AbRow`] already fixes what a comparison must report — all four metrics plus
//! the clash counts and the per-KL gaps, with the energy **last** in the reading
//! order, because a low energy with sixty clashes is not a good structure. It is
//! ported and tested. Writing a second comparison type here would be a second
//! opinion about what a comparison is, and the one that got shown would be
//! whichever the UI happened to call.
//!
//! What this module adds is the two things `AbRow` cannot know on its own: the
//! **flags** each row was solved under (so a row can say what it was an arm
//! *of*), and the **termination** pairing, since a converged row and a capped
//! row are not comparable results however close their energies.
//!
//! # The memory bound, measured
//!
//! An entry stores two `Positions` (relaxed and built) plus a `RelaxationReport`
//! and a `Flags`. At 2960 nt — `interlinked_longer_stem_ss_assembly`, the largest
//! design in the registry — that is 2960 * 3 * 8 = 71 KB per array, so ~142 KB of
//! coordinates per entry. `entry_bytes` measures the rest; on the nanopore the
//! total lands near 200 KB. [`CAPACITY`] is 10, so a full ring costs ~2 MB on the
//! largest design in the registry and well under 1 MB on everything else. The
//! `RelaxationCase` is deliberately **not** stored: it is large and derived, and
//! `build_case` rebuilds it in under 0.09 s on every fixture.
//!
//! The ring drops the OLDEST entry, never the current one, and the entry the
//! viewer is showing is pinned — a history that could evict the structure on
//! screen would be worse than no history.

use rnatwine_core::analysis::ab::AbRow;
use rnatwine_core::analysis::report::RelaxationReport;
use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::Termination;

use crate::knobs;

/// How many runs the session keeps. See the module docs for the measurement.
///
/// Ten is a working depth for a parameter sweep by hand — enough to step back
/// through an afternoon's arms — at a cost of about 2 MB on the largest design
/// in the registry.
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

    /// Approximate heap cost of this entry, bytes. Used by the panel to state
    /// what the history is costing rather than asserting it is cheap.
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
        Self {
            runs: Vec::new(),
            next_id: 0,
            evicted: 0,
        }
    }

    /// Record a completed solve; returns its id.
    ///
    /// `pinned` is the id the viewer is currently showing. It is never evicted:
    /// dropping the structure on screen to make room would be worse than
    /// refusing the new entry, and refusing the new entry would be worse still.
    /// With `CAPACITY` at 10 and one pin, the ring can always make room from the
    /// remaining nine.
    pub fn push(&mut self, mut e: Entry, pinned: Option<usize>) -> usize {
        self.next_id += 1;
        e.id = self.next_id;
        let id = e.id;
        self.runs.push(e);
        while self.runs.len() > CAPACITY {
            // Oldest first, skipping the pinned entry.
            let victim = self
                .runs
                .iter()
                .position(|r| Some(r.id) != pinned)
                .unwrap_or(0);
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
    /// across two designs is a category error, and the design name is part of
    /// every row precisely so it cannot happen silently.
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

/// The A/B between two runs.
///
/// **All four solve metrics for both runs, the termination label for each, and
/// the per-KL gap and twist detail.** Not energy alone, and not the `formed`
/// boolean alone: `5HTA` reads 0/4 formed with every rung gap closed at 10.03 A,
/// so a comparison that showed only the boolean would show two runs looking
/// identically broken when one had moved every gap.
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

/// Why an energy delta between two parameter arms is not a quality ranking.
///
/// **Measured, not asserted** (`examples/energy_comparability`). Changing a
/// physics flag changes the objective function, so the two energies are minima
/// of two different functions and their difference measures nothing about the
/// structures. Scoring both relaxed geometries under one common objective — the
/// baseline's — gives the comparison that does mean something, and on `5HTA` the
/// two disagree in **sign**:
///
/// ```text
/// design  change                       E(A) own    E(B) own  raw delta   E(A) base   E(B) base  true delta
/// 5HTA    kl_register_scale 8 -> 0.5   3289.9887  3193.8033   -96.1854   3289.9887  3290.5246     +0.5359
/// ```
///
/// The raw table says B is 96 units better. Under the adopted objective B is
/// 0.54 units **worse**. A user reading the raw delta would have ranked the arms
/// backwards — so the panel says so rather than leaving the number to be
/// misread. The metrics above the energy row do not have this problem: a clash
/// count and a rung gap are measurements of a geometry, not of an objective.
pub const ENERGY_NOT_COMPARABLE: &str =
    "The two arms were solved under DIFFERENT objective functions, so this energy delta is not \
     a quality ranking — lowering a term's scale lowers the total by construction. Measured on \
     5HTA: kl_register_scale 8 -> 0.5 reads -96.19 raw and +0.54 WORSE when both geometries are \
     scored under the baseline objective, an opposite sign. Rank these arms by the four metrics \
     above, not by the energy.";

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

    // Reading order matters and is the same as `RelaxationReport::summary`: the
    // four judgement metrics first, then the diagnostics, then the energy. The
    // termination sits at the top because it qualifies everything under it.
    let metrics = vec![
        text(
            "termination",
            ra.termination.as_str(),
            rb.termination.as_str(),
        ),
        frac(
            "KLs formed (twist register)",
            (ra.kl_formed_n(), ra.kl_total()),
            (rb.kl_formed_n(), rb.kl_total()),
        ),
        cnt(
            "hard clashes (<0.45 nm)",
            ra.n_clashes_045,
            rb.n_clashes_045,
        ),
        cnt(
            "close contacts (<0.60 nm)",
            ra.clash_pairs.len(),
            rb.clash_pairs.len(),
        ),
        num("RMSD from built, nm", ra.rmsd_nm, rb.rmsd_nm, 6),
        frac(
            "stacks disturbed",
            (ra.stacks_disturbed, ra.stacks_total),
            (rb.stacks_disturbed, rb.stacks_total),
        ),
        num(
            "worst rise change, nm",
            ra.worst_rise_change_nm,
            rb.worst_rise_change_nm,
            6,
        ),
        num("max displacement, nm", ra.max_disp_nm, rb.max_disp_nm, 6),
        num("out-of-plane, nm", a_row.oop_nm, b_row.oop_nm, 4),
        num(
            "out-of-plane built, nm",
            a_row.oop_built_nm,
            b_row.oop_built_nm,
            4,
        ),
        cnt("iterations", ra.n_iter, rb.n_iter),
        num("solve time, s", a.solve_s, b.solve_s, 2),
        // Last, deliberately — and see `ENERGY_NOT_COMPARABLE`: across two
        // parameter arms this delta is not a quality ranking at all.
        num("energy, pN*nm", a.energy, b.energy, 6),
    ];

    // Loops are paired by KEY, not by index. Two arms of the same design give
    // the same loop set in the same order today, but `min_bp` can change which
    // loops are scored at all — and a positional pairing would then compare one
    // loop's gap against a different loop's.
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
    // Any physics-flag difference changes the objective function, which makes
    // the energy delta uninterpretable — see `ENERGY_NOT_COMPARABLE`.
    // `plain_maxiter` is the one knob that cannot: it moves where the solver
    // stops, not what it is minimising, so marking it would cry wolf on the one
    // change whose energy delta is real.
    let energy_incomparable = flag_changes
        .iter()
        .any(|c| !c.starts_with("plain_maxiter:"));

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
        caveat: if caveats.is_empty() {
            None
        } else {
            Some(caveats.join("; "))
        },
        energy_incomparable,
    }
}

/// Flag-level differences between two arms, as `name: a -> b`.
///
/// Goes through [`knobs::get`] so a field that is not an exposed knob cannot
/// appear in a diff the user has no way to have caused — with the exception of
/// the reference paths, which the Design tab owns and which absolutely do change
/// the physics, so they are checked explicitly.
#[must_use]
pub fn flag_diff(a: &Flags, b: &Flags) -> Vec<String> {
    let mut out: Vec<String> = knobs::knobs()
        .into_iter()
        .filter_map(|k| {
            let (x, y) = (knobs::get(a, k.name)?, knobs::get(b, k.name)?);
            (x != y).then(|| format!("{}: {x} -> {y}", k.name))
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
    /// Emits both `AbRow::summary()` lines — the ported one-liners that carry
    /// all four metrics — then the paired table, then the KL detail.
    #[must_use]
    pub fn text(&self) -> String {
        let mut s = String::new();
        s.push_str(&format!(
            "A  {}\n   {}\n",
            self.a_label,
            self.a_row.summary()
        ));
        s.push_str(&format!(
            "B  {}\n   {}\n",
            self.b_label,
            self.b_row.summary()
        ));

        s.push_str("\nparameter changes A -> B\n");
        if self.flag_changes.is_empty() {
            s.push_str("  (none)\n");
        } else {
            for c in &self.flag_changes {
                s.push_str(&format!("  {c}\n"));
            }
        }

        s.push_str(&format!(
            "\n{:<28} {:>16} {:>16} {:>12}\n",
            "metric", "A", "B", "delta"
        ));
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
mod tests {
    use super::*;
    use rnatwine_core::analysis::report::{Clash, KlDetail};

    fn report(n_nt: usize, energy: f64, term: Termination, kl: Vec<KlDetail>) -> RelaxationReport {
        RelaxationReport {
            n_nt,
            energy_final: energy,
            converged: term == Termination::Converged,
            termination: term,
            n_iter: 1000,
            rmsd_nm: 0.5,
            max_disp_nm: 1.0,
            crossover_min_ang: f64::NAN,
            crossover_max_ang: f64::NAN,
            kl,
            stacks_total: 8,
            stacks_disturbed: 1,
            worst_rise_change_nm: 0.01,
            rise_change_nm: vec![0.0; 8],
            n_clashes_045: 2,
            closest_nonbonded_nm: 0.4,
            clash_pairs: vec![Clash {
                i: 0,
                j: 5,
                d_nm: 0.4,
            }],
        }
    }

    fn kl_detail(key: &str, gap: f64, twist: f64, formed: bool) -> KlDetail {
        KlDetail {
            key: key.to_string(),
            gap_ang: gap,
            twist_error_deg: twist,
            formed,
            was_closed: false,
        }
    }

    fn entry(design: &str, flags: Flags, n: usize, energy: f64, term: Termination) -> Entry {
        let rows: Vec<[f64; 3]> = (0..n).map(|i| [i as f64, 0.0, 0.0]).collect();
        let pos = Positions::from_rows(&rows);
        Entry {
            id: 0,
            design: design.to_string(),
            arm: knobs::arm_label(&flags),
            adopted: knobs::is_adopted(&flags),
            flags,
            pos: pos.clone(),
            pos_built: pos,
            report: report(n, energy, term, vec![kl_detail("0_3", 10.031, 17.2, false)]),
            energy,
            build_s: 0.05,
            solve_s: 1.0,
        }
    }

    #[test]
    fn a_re_run_does_not_destroy_the_previous_result() {
        // The requirement, as a test: after a second solve, the first is still
        // retrievable with its own flags, coordinates and report.
        let mut h = History::new();
        let a = h.push(
            entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged),
            None,
        );
        let mut f2 = Flags::adopted();
        f2.curl_scale = 1.0;
        let b = h.push(entry("3HT", f2, 20, 91.0, Termination::Converged), Some(a));

        assert_eq!(h.len(), 2);
        let first = h.get(a).expect("the first run survived the second");
        assert!((first.energy - 96.1).abs() < 1e-12);
        assert!(knobs::is_adopted(&first.flags));
        let second = h.get(b).expect("second");
        assert!((second.flags.curl_scale - 1.0).abs() < 1e-12);
        assert_eq!(h.previous_to(b).map(|e| e.id), Some(a));
    }

    #[test]
    fn the_ring_is_bounded_and_drops_the_oldest() {
        let mut h = History::new();
        for _ in 0..CAPACITY + 5 {
            h.push(
                entry("3HT", Flags::adopted(), 20, 1.0, Termination::Converged),
                None,
            );
        }
        assert_eq!(h.len(), CAPACITY);
        assert_eq!(h.evicted, 5);
        // Ids keep counting, so a label a user has read stays meaningful.
        assert_eq!(h.entries().first().expect("first").id, 6);
        assert_eq!(h.latest().expect("latest").id, CAPACITY + 5);
    }

    #[test]
    fn the_pinned_entry_is_never_evicted() {
        // The viewer is showing it. Dropping the structure on screen to make
        // room would be worse than anything the history buys.
        let mut h = History::new();
        let pinned = h.push(
            entry("3HT", Flags::adopted(), 20, 1.0, Termination::Converged),
            None,
        );
        for _ in 0..CAPACITY * 2 {
            h.push(
                entry("3HT", Flags::adopted(), 20, 2.0, Termination::Converged),
                Some(pinned),
            );
        }
        assert_eq!(h.len(), CAPACITY);
        assert!(h.get(pinned).is_some(), "the pinned entry was evicted");
    }

    #[test]
    fn a_full_history_of_the_largest_design_stays_inside_a_few_megabytes() {
        // The measurement the module docs quote, asserted rather than asserted
        // about. 2960 nt is `interlinked_longer_stem_ss_assembly`.
        let mut h = History::new();
        for _ in 0..CAPACITY {
            h.push(
                entry("big", Flags::adopted(), 2960, 1.0, Termination::Converged),
                None,
            );
        }
        let mb = h.bytes() as f64 / 1e6;
        assert!(
            mb < 4.0,
            "a full history costs {mb:.2} MB, which is more than budgeted"
        );
        assert!(
            mb > 1.0,
            "the estimate reads {mb:.2} MB — too low to be measuring the coordinates"
        );
    }

    #[test]
    fn the_comparison_reports_all_four_metrics_for_both_runs() {
        // Rule 4, as a test. Energy alone is not a comparison.
        let a = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let mut f = Flags::adopted();
        f.k_stack_scale = 0.2;
        let b = entry("3HT", f, 20, 91.0, Termination::Converged);
        let c = compare(&a, &b);
        let names: Vec<&str> = c.metrics.iter().map(|m| m.name).collect();
        for want in [
            "KLs formed (twist register)",
            "hard clashes (<0.45 nm)",
            "RMSD from built, nm",
            "stacks disturbed",
            "termination",
            "energy, pN*nm",
        ] {
            assert!(
                names.contains(&want),
                "the comparison omits {want}: {names:?}"
            );
        }
        // Energy is LAST in the reading order.
        assert_eq!(names.last(), Some(&"energy, pN*nm"));
        // And the parameter change is named.
        assert_eq!(c.flag_changes.len(), 1);
        assert!(
            c.flag_changes[0].starts_with("k_stack_scale:"),
            "{:?}",
            c.flag_changes
        );
    }

    #[test]
    fn the_kl_table_shows_gap_and_twist_and_never_the_boolean_alone() {
        // Rule 5. 5HTA reads 0/4 formed with every gap closed at 10.03 A, so a
        // table showing only `formed` would show two runs looking identically
        // broken when one had moved every gap.
        let a = entry("5HTA", Flags::adopted(), 20, 3289.0, Termination::Converged);
        let mut b = entry("5HTA", Flags::adopted(), 20, 3200.0, Termination::Converged);
        b.report.kl = vec![kl_detail("0_3", 10.5, 40.0, false)];
        let c = compare(&a, &b);
        assert_eq!(c.kl.len(), 1);
        let k = &c.kl[0];
        assert!((k.gap_a - 10.031).abs() < 1e-9 && (k.gap_b - 10.5).abs() < 1e-9);
        assert!((k.twist_a - 17.2).abs() < 1e-9 && (k.twist_b - 40.0).abs() < 1e-9);
        // Both read `not formed`, and the text must still show the two gaps
        // differ — that is the whole point.
        assert!(!k.formed_a && !k.formed_b);
        let t = c.text();
        assert!(t.contains("10.031") && t.contains("10.500"), "{t}");
        assert!(t.contains("17.20") && t.contains("40.00"), "{t}");
        assert!(
            t.contains("TWIST REGISTER"),
            "the caveat must be in the text: {t}"
        );
    }

    #[test]
    fn a_capped_or_abnormal_run_is_flagged_as_not_a_minimum() {
        // Rule 6. Capped is not converged.
        let a = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let mut f = Flags::adopted();
        f.plain_maxiter = 10;
        let b = entry("3HT", f, 20, 500.0, Termination::IterationCap);
        let c = compare(&a, &b);
        let caveat = c.caveat.expect("a capped arm must carry a caveat");
        assert!(caveat.contains("iteration_cap"), "{caveat}");
        assert!(caveat.contains("not a minimum"), "{caveat}");
        // And the termination is in the metric table for both.
        let t = c
            .metrics
            .iter()
            .find(|m| m.name == "termination")
            .expect("row");
        assert_eq!((t.a.as_str(), t.b.as_str()), ("converged", "iteration_cap"));
        assert!(t.changed);
    }

    #[test]
    fn comparing_two_designs_says_so_rather_than_producing_a_table() {
        let a = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let b = entry("5HTA", Flags::adopted(), 30, 3289.0, Termination::Converged);
        let c = compare(&a, &b);
        let caveat = c.caveat.expect("caveat");
        assert!(caveat.contains("DIFFERENT DESIGNS"), "{caveat}");
        assert!(caveat.contains("nucleotide counts"), "{caveat}");
    }

    #[test]
    fn a_min_bp_change_is_flagged_as_two_topologies() {
        // The knob that reaches `build_case`. An A/B across it is not a
        // parameter comparison in the same sense as the others.
        let a = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let mut f = Flags::adopted();
        f.min_bp = 8;
        let b = entry("3HT", f, 20, 90.0, Termination::Converged);
        let caveat = compare(&a, &b).caveat.expect("caveat");
        assert!(caveat.contains("min_bp"), "{caveat}");
        assert!(caveat.contains("TOPOLOGIES"), "{caveat}");
    }

    #[test]
    fn identical_flags_are_called_out_rather_than_left_to_look_like_a_result() {
        let a = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let b = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let c = compare(&a, &b);
        assert!(c.flag_changes.is_empty());
        assert!(c.caveat.expect("caveat").contains("IDENTICAL flags"));
    }

    #[test]
    fn loops_are_paired_by_key_not_by_position() {
        // `min_bp` can change which loops are scored. A positional pairing would
        // then compare one loop's gap against a different loop's.
        let mut a = entry("x", Flags::adopted(), 20, 1.0, Termination::Converged);
        a.report.kl = vec![
            kl_detail("0_3", 10.0, 5.0, true),
            kl_detail("1_4", 11.0, 30.0, false),
        ];
        let mut b = entry("x", Flags::adopted(), 20, 1.0, Termination::Converged);
        b.report.kl = vec![kl_detail("1_4", 12.0, 31.0, false)];
        let c = compare(&a, &b);
        assert_eq!(c.kl.len(), 1, "only the common loop is paired");
        assert_eq!(c.kl[0].key, "1_4");
        assert!(
            (c.kl[0].gap_a - 11.0).abs() < 1e-9,
            "paired against the wrong loop"
        );
        assert!(c.caveat.expect("caveat").contains("different loop sets"));
    }

    #[test]
    fn the_arm_label_records_the_deviation_at_solve_time() {
        let mut f = Flags::adopted();
        f.curl_scale = 1.0;
        let e = entry("3HT", f, 20, 1.0, Termination::Converged);
        assert!(e.arm.contains("curl_scale"), "{}", e.arm);
        assert!(!e.adopted);
        let a = entry("3HT", Flags::adopted(), 20, 1.0, Termination::Converged);
        assert_eq!(a.arm, "adopted");
        assert!(a.adopted);
    }

    #[test]
    fn an_energy_delta_across_two_objectives_is_labelled_as_not_a_ranking() {
        // The measured finding (`examples/energy_comparability`): on 5HTA,
        // kl_register_scale 8 -> 0.5 reads -96.19 raw and +0.54 WORSE under a
        // common objective. Opposite signs. A comparison that showed the raw
        // number unqualified would rank the arms backwards.
        let a = entry(
            "5HTA",
            Flags::adopted(),
            20,
            3289.9887,
            Termination::Converged,
        );
        let mut f = Flags::adopted();
        f.kl_register_scale = 0.5;
        let b = entry("5HTA", f, 20, 3193.8033, Termination::Converged);
        let c = compare(&a, &b);
        assert!(
            c.energy_incomparable,
            "a physics-flag change must flag the energy"
        );
        let t = c.text();
        assert!(t.contains("not a quality ranking"), "{t}");
        assert!(
            t.contains("-96.19") && t.contains("+0.54"),
            "the caveat must carry the numbers"
        );
        assert!(ENERGY_NOT_COMPARABLE.contains("opposite sign"));
    }

    #[test]
    fn an_iteration_cap_change_leaves_the_energy_comparable() {
        // `plain_maxiter` moves where the solver stops, not what it minimises,
        // so the two energies ARE two values of one function. Marking it
        // incomparable would cry wolf on the one knob where the delta is real.
        let a = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let mut f = Flags::adopted();
        f.plain_maxiter = 100;
        let b = entry("3HT", f, 20, 500.0, Termination::IterationCap);
        let c = compare(&a, &b);
        assert!(
            !c.energy_incomparable,
            "an iteration-cap change does not change the objective"
        );
        assert!(!c.text().contains("not a quality ranking"));
    }

    #[test]
    fn the_ab_row_comes_from_the_ported_machinery() {
        // Not a local reimplementation: the row must be what
        // `AbRow::from_report` produces, and its summary must carry the four
        // metrics.
        let e = entry("3HT", Flags::adopted(), 20, 96.1, Termination::Converged);
        let row = e.ab_row();
        let want = AbRow::from_report("3HT", &e.arm, e.solve_s, &e.report, &e.pos_built, &e.pos);
        assert_eq!(row, want);
        let s = row.summary();
        for token in ["KLs", "clashes", "RMSD", "stacks", "E "] {
            assert!(s.contains(token), "the ported summary omits {token}: {s}");
        }
    }
}
