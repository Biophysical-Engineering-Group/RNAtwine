//! The kissing-loop break test (`kl_break_test`): after the relax, each closed loop is opened in
//! a warm re-relax, and it breaks if that releases more elastic energy than its free energy.
//!
//! An exactly symmetric assembly tests a loop in every copy at once (`kl_break_per_copy` tests
//! each on its own, without the symmetry). A loop's free energy is its export's `E`, else its
//! two halves cofolded by ViennaRNA's `RNAcofold` when one is found, else
//! [`ASSUMED_KL_DG_KCAL`], and the report names which. Entropy is ignored.
//!
//! Long-form notes: docs/term_reference.md

use std::path::PathBuf;

use anyhow::Result;
use rnatwine_core::analysis::kl_break::{self as kb, Candidate, LoopGroup, ASSUMED_KL_DG_KCAL};
use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::AssemblySpec;
use rnatwine_core::units::KCAL_PER_MOL_TO_PN_NM;

use crate::session::{relax_open, DesignFiles, Solved};

/// The `RNAcofold` binary: `$RNATWINE_RNACOFOLD` when set, else `RNAcofold` on the `PATH`.
fn rnacofold() -> PathBuf {
    std::env::var_os("RNATWINE_RNACOFOLD").map_or_else(|| PathBuf::from("RNAcofold"), PathBuf::from)
}

/// The design's `Sequence:` line by nucleotide index (a multi-strand line's `&` dropped), the
/// sequence loop halves are read from; `None` when the design has none.
#[must_use]
pub fn tile_sequence(files: &DesignFiles) -> Option<Vec<char>> {
    rnatwine_core::model::build::CaseInputs::read(&files.dat, &files.forces, &files.txt)
        .ok()
        .and_then(|i| i.pkf.sequence)
        .map(|s| rnatwine_core::io::pyfurnace_pk::nucleotides(&s))
}

/// The minimum free energy `RNAcofold` prints for `a&b`, kcal/mol: the number in the last
/// parentheses of its second line. `None` when the output carries none.
#[must_use]
pub fn parse_cofold(out: &str) -> Option<f64> {
    let line = out.lines().nth(1)?;
    let open = line.rfind('(')?;
    let close = line[open..].find(')')? + open;
    line[open + 1..close].trim().parse().ok()
}

/// `a&b` cofolded by `RNAcofold`, kcal/mol, and the program's version line; `None` when it is
/// not found or fails.
#[must_use]
pub fn cofold_kcal(a: &str, b: &str) -> Option<(f64, String)> {
    use std::io::Write;
    let bin = rnacofold();
    let version = std::process::Command::new(&bin).arg("--version").output().ok()?;
    let version = String::from_utf8_lossy(&version.stdout).trim().to_string();
    let mut child = std::process::Command::new(&bin)
        .arg("--noPS")
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .ok()?;
    child.stdin.as_mut()?.write_all(format!("{a}&{b}\n").as_bytes()).ok()?;
    let out = child.wait_with_output().ok()?;
    if !out.status.success() {
        return None;
    }
    Some((parse_cofold(&String::from_utf8_lossy(&out.stdout))?, version))
}

/// One loop's free energy of formation, kcal/mol (negative), and where it came from.
#[derive(Debug, Clone, PartialEq)]
pub struct LoopDg {
    pub kcal: f64,
    /// `"export"`, `"RNAcofold <version>"`, or `"assumed"`.
    pub source: String,
}

/// The cofold input for a loop: each half with its own flanking base either side, read on the
/// tile (`copy_nt` maps an assembled index onto it). `None` without a sequence.
fn halves_with_flanks(
    seq: &[char],
    copy_nt: usize,
    fwd: (usize, usize),
    rev: (usize, usize),
) -> Option<(String, String)> {
    let take = |(a, b): (usize, usize)| -> Option<String> {
        let (a, b) = (a % copy_nt, b % copy_nt);
        let lo = a.saturating_sub(1);
        let hi = (b + 1).min(copy_nt - 1);
        (hi < seq.len()).then(|| seq[lo..=hi].iter().collect())
    };
    Some((take(fwd)?, take(rev)?))
}

/// Whether the sequence decides `kl`'s pairing: at least half its declared pairs Watson-Crick
/// (A-U, G-C). A placeholder site (the same letters on both halves, say) pairs mostly by
/// wobbles or not at all, and its cofolded energy says nothing about the loop the design means.
#[must_use]
pub fn sequence_decides(
    kl: &rnatwine_core::io::pyfurnace_pk::KissingLoop,
    seq: &[char],
    copy_nt: usize,
) -> bool {
    let wc = |a: char, b: char| {
        matches!(
            (a.to_ascii_uppercase(), b.to_ascii_uppercase()),
            ('A', 'U' | 'T') | ('U' | 'T', 'A') | ('G', 'C') | ('C', 'G')
        )
    };
    let n_wc = kl
        .pairs
        .iter()
        .filter(|&&(i, j)| {
            let (i, j) = (i % copy_nt, j % copy_nt);
            i < seq.len() && j < seq.len() && wc(seq[i], seq[j])
        })
        .count();
    2 * n_wc >= kl.pairs.len() && !kl.pairs.is_empty()
}

/// The free energy the test uses for `kl`: the export's `E` when it carries one, else the
/// halves cofolded (when `RNAcofold` runs, the tile has a sequence and it decides the pairing,
/// [`sequence_decides`]), else the assumption.
#[must_use]
pub fn loop_dg(
    kl: &rnatwine_core::io::pyfurnace_pk::KissingLoop,
    seq: Option<&[char]>,
    copy_nt: usize,
) -> LoopDg {
    if kl.energy_kcal.is_finite() && kl.energy_kcal != 0.0 {
        return LoopDg { kcal: -kl.energy_kcal.abs(), source: "export".into() };
    }
    if let Some(s) = seq {
        if !sequence_decides(kl, s, copy_nt) {
            return LoopDg {
                kcal: ASSUMED_KL_DG_KCAL,
                source: "assumed (halves not Watson-Crick complementary: a placeholder site)"
                    .into(),
            };
        }
    }
    if let Some((a, b)) =
        seq.and_then(|s| halves_with_flanks(s, copy_nt, kl.fwd_range, kl.rev_range))
    {
        if let Some((e, v)) = cofold_kcal(&a, &b) {
            return LoopDg { kcal: e.min(0.0), source: v };
        }
    }
    LoopDg { kcal: ASSUMED_KL_DG_KCAL, source: "assumed".into() }
}

/// One group's line in the report.
#[derive(Debug, Clone)]
pub struct BreakRow {
    pub group: LoopGroup,
    /// Free energy per loop, kcal/mol, and its source (the first member's when they differ).
    pub dg: LoopDg,
    /// The group's free energy, summed over its loops, pN·nm.
    pub dg_pn_nm: f64,
    /// The release energy the last round measured, pN·nm.
    pub release_pn_nm: f64,
    /// Open at the end of the test.
    pub broken: bool,
    /// Largest stem kink of the group's loops before and after the test, degrees.
    pub kink_before_deg: f64,
    pub kink_after_deg: f64,
    /// The last round's release by energy term, pN·nm (closed minus open), largest first.
    pub release_terms: Vec<(&'static str, f64)>,
    /// Why the group could not be released, when it could not: it is left closed, untested.
    pub untestable: Option<String>,
    /// Stretch edges and bending triples the release gave zero stiffness, over the group.
    pub n_masked: (usize, usize),
}

/// What the test did.
#[derive(Debug, Clone)]
pub struct BreakReport {
    pub rows: Vec<BreakRow>,
    /// Each round's change: `"broke 3"`, `"re-closed 3"`, or nothing for the last.
    pub changes: Vec<String>,
    /// Re-relaxes run, and the test's wall time, seconds.
    pub relaxes: usize,
    pub wall_s: f64,
    pub symmetric: bool,
    /// The scale on `|dG|` the release was compared against (`kl_break_dg_scale`).
    pub dg_scale: f64,
}

/// The two stems a loop's halves sit on, as segment pair lists of the case.
fn loop_stems(case: &rnatwine_core::model::RelaxationCase, key: &str) -> Vec<Vec<(usize, usize)>> {
    use rnatwine_core::model::kissing_loop::{kl_stem_pairs, KL_STEM_MAX_GAP};
    let Some(kl) = case.kissing_loops.iter().find(|k| k.key == key) else { return Vec::new() };
    let mut out: Vec<Vec<(usize, usize)>> = Vec::new();
    for site in kl_stem_pairs(&case.pairs, &kl.pairs, KL_STEM_MAX_GAP) {
        let p = (site.stem_a.min(site.stem_b), site.stem_a.max(site.stem_b));
        if let Some(seg) =
            case.segments.iter().find(|sg| sg.iter().any(|&(a, b)| (a.min(b), a.max(b)) == p))
        {
            if !out.contains(seg) {
                out.push(seg.clone());
            }
        }
    }
    out
}

/// Every term's energy at `s`'s structure, by name.
fn terms_of(s: &Solved) -> Vec<(&'static str, f64)> {
    let mut model = s.case.model.clone();
    model.energy_gradient_full(&s.pos, false, true).terms.unwrap_or_default()
}

/// Per-term `closed - open`, largest magnitude first; terms absent from one side count 0.
fn term_release(
    closed: &[(&'static str, f64)],
    open: &[(&'static str, f64)],
) -> Vec<(&'static str, f64)> {
    let mut names: Vec<&'static str> = closed.iter().chain(open).map(|(n, _)| *n).collect();
    names.sort_unstable();
    names.dedup();
    let get = |v: &[(&'static str, f64)], n: &str| {
        v.iter().filter(|(m, _)| *m == n).map(|(_, e)| e).sum::<f64>()
    };
    let mut out: Vec<(&'static str, f64)> =
        names.into_iter().map(|n| (n, get(closed, n) - get(open, n))).collect();
    out.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    out
}

fn group_kink(case: &rnatwine_core::model::RelaxationCase, g: &LoopGroup, pos: &Positions) -> f64 {
    g.members
        .iter()
        .flat_map(|k| loop_stems(case, k))
        .map(|sg| kb::max_stem_kink_deg(&case.pos_built, pos, &sg))
        .fold(0.0, f64::max)
}

/// Run the test on `solved` (a relax of `files` under `flags`, as `assembly` when given) and
/// return the structure it ends in (`None`: no loop changed, the relax stands) with the report. The re-relaxes start warm from the current
/// structure under the final model (`Flags::final_stage`, start-up stages skipped), without the
/// strain report's free copy, in the junction state the relax kept. A group whose loops have no
/// common key across copies is tested on its own.
///
/// # Errors
/// When a re-relax fails.
pub fn kl_break_test(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    solved: &Solved,
) -> Result<(Option<Solved>, BreakReport)> {
    let t0 = std::time::Instant::now();
    let case = &solved.case;
    let layout = case.assembly.as_ref().map_or_else(
        || rnatwine_core::model::assembly::CopyLayout::uniform(1, case.n_nt()),
        |a| a.layout.clone(),
    );
    let symmetric =
        !flags.kl_break_per_copy && solved.state.symmetry.is_some() && case.assembly.is_some();
    let mut rf = flags.final_stage().unwrap_or_else(|| flags.clone());
    rf.quick_start = true;
    rf.assembly_strain_report = false;
    rf.kl_break_test = false;
    if !symmetric {
        rf.assembly_symmetric = false;
    }
    // Rebuilt as solved: the kept junction state; a staged lattice's start is not read.
    let spec = assembly.map(|s| {
        let mut s = s.clone();
        s.pivots = solved.pivots.clone();
        if let Some(l) = s.lattice.as_mut() {
            l.template = rnatwine_core::model::lattice::Template::Drawn;
        }
        s
    });
    let seq = tile_sequence(files);
    let loops: Vec<(String, bool)> = case
        .kissing_loops
        .iter()
        .filter(|k| !case.unrestrained_loops.contains_key(&k.key))
        .map(|k| (k.key.clone(), rnatwine_core::model::build::is_join(k, Some(&layout))))
        .collect();
    let groups = kb::groups(&loops, symmetric);
    // Each loop's free energy is read off one design's sequence.
    let Some(copy_nt) = layout.uniform_len() else {
        anyhow::bail!(
            "kl_break_test reads one design's sequence, and this assembly's copies are cut from \
             different designs ([[assembly.copy]] design); set kl_break_test = false"
        );
    };
    let dgs: Vec<LoopDg> = groups
        .iter()
        .map(|g| {
            let kl = case.kissing_loops.iter().find(|k| k.key == g.members[0]).expect("a member");
            loop_dg(kl, seq.as_deref(), copy_nt)
        })
        .collect();
    let dg_pn: Vec<f64> = groups
        .iter()
        .zip(&dgs)
        .map(|(g, d)| d.kcal.abs() * KCAL_PER_MOL_TO_PN_NM * g.members.len() as f64)
        .collect();
    let mut open = vec![false; groups.len()];
    let mut release = vec![f64::NAN; groups.len()];
    let mut release_terms: Vec<Vec<(&'static str, f64)>> = vec![Vec::new(); groups.len()];
    let mut untestable: Vec<Option<String>> = vec![None; groups.len()];
    let mut n_masked = vec![(0usize, 0usize); groups.len()];
    // Where a broken group was last closed: re-closing it starts there, its halves together.
    let mut closed_from: Vec<Option<Positions>> = vec![None; groups.len()];
    let open_keys = |open: &[bool]| -> Vec<String> {
        groups
            .iter()
            .zip(open)
            .filter(|(_, &o)| o)
            .flat_map(|(g, _)| g.members.iter().cloned())
            .collect()
    };
    let mut accepted: Option<Solved> = None;
    let mut changes = Vec::new();
    let mut relaxes = 0usize;
    // Every loop flips state at most once each way before the test would cycle.
    for _round in 0..=2 * groups.len() {
        let from = accepted.as_ref().map_or(&solved.pos, |s| &s.pos);
        let base = relax_open(files, &rf, reference, spec.as_ref(), from, &open_keys(&open))?;
        relaxes += 1;
        let base_terms = terms_of(&base);
        let mut tried: Vec<(Candidate, Solved)> = Vec::new();
        for gi in 0..groups.len() {
            if untestable[gi].is_some() {
                continue;
            }
            let mut o = open.clone();
            o[gi] = !o[gi];
            let from =
                if open[gi] { closed_from[gi].as_ref().unwrap_or(&base.pos) } else { &base.pos };
            let s = relax_open(files, &rf, reference, spec.as_ref(), from, &open_keys(&o))?;
            relaxes += 1;
            if !open[gi] {
                let refused: Vec<&(String, String)> = s
                    .state
                    .release_refused
                    .iter()
                    .filter(|(k, _)| groups[gi].members.contains(k))
                    .collect();
                if let Some((k, why)) = refused.first() {
                    untestable[gi] = Some(format!("{k}: {why}"));
                    continue;
                }
                n_masked[gi] = s
                    .state
                    .released
                    .iter()
                    .filter(|r| groups[gi].members.contains(&r.key))
                    .fold((0, 0), |(e, t), r| (e + r.n_edges, t + r.n_triples));
            }
            // Closed now: what opening releases. Open now: what closing would cost.
            let r = if open[gi] { s.energy - base.energy } else { base.energy - s.energy };
            release[gi] = r;
            let st = terms_of(&s);
            release_terms[gi] = if open[gi] {
                term_release(&st, &base_terms)
            } else {
                term_release(&base_terms, &st)
            };
            let threshold = flags.kl_break_dg_scale * dg_pn[gi];
            let c = Candidate { group: gi, open: open[gi], release_pn_nm: r, dg_pn_nm: threshold };
            tried.push((c, s));
        }
        let cands: Vec<Candidate> = tried.iter().map(|(c, _)| *c).collect();
        match kb::decide(&cands) {
            Some(best) => {
                let (_, s) = tried.into_iter().find(|(c, _)| c.group == best.group).expect("tried");
                if !open[best.group] {
                    closed_from[best.group] = Some(base.pos.clone());
                }
                open[best.group] = !open[best.group];
                changes.push(format!(
                    "{} {} (release {:.1} pN·nm against {:.1})",
                    if best.open { "re-closed" } else { "broke" },
                    groups[best.group].key,
                    best.release_pn_nm,
                    best.dg_pn_nm
                ));
                accepted = Some(s);
            }
            None => break,
        }
    }
    let end_pos = accepted.as_ref().map_or(&solved.pos, |s| &s.pos);
    let rows = groups
        .iter()
        .enumerate()
        .map(|(gi, g)| BreakRow {
            group: g.clone(),
            dg: dgs[gi].clone(),
            dg_pn_nm: dg_pn[gi],
            release_pn_nm: release[gi],
            broken: open[gi],
            kink_before_deg: group_kink(case, g, &solved.pos),
            kink_after_deg: group_kink(case, g, end_pos),
            release_terms: std::mem::take(&mut release_terms[gi]),
            untestable: untestable[gi].take(),
            n_masked: n_masked[gi],
        })
        .collect();
    // The structure is the run's: its flags, not the re-relax's.
    if let Some(s) = accepted.as_mut() {
        s.flags = flags.clone();
    }
    Ok((
        accepted,
        BreakReport {
            rows,
            changes,
            relaxes,
            wall_s: t0.elapsed().as_secs_f64(),
            symmetric,
            dg_scale: flags.kl_break_dg_scale,
        },
    ))
}

impl BreakReport {
    /// The report's lines: the summary, then one per group.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let n_broken = self.rows.iter().filter(|r| r.broken).count();
        let mut out = vec![format!(
            "KL break test     {} of {} loop group(s) broken, {} re-relax(es), {:.1} s; {}; a loop \
             breaks when opening it releases more than {} x its free energy (|dG| x \
             {KCAL_PER_MOL_TO_PN_NM} pN·nm per kcal/mol; ratio = release / that), entropy ignored",
            n_broken,
            self.rows.len(),
            self.relaxes,
            self.wall_s,
            if self.symmetric {
                "each loop tested in every copy at once"
            } else {
                "each loop tested on its own"
            },
            self.dg_scale,
        )];
        for c in &self.changes {
            out.push(format!("  {c}"));
        }
        out.push(format!(
            "  {:<14} {:<5} {:>3} {:>9} {:>9} {:>11} {:>6}  {:<7} {:>12}  dG source",
            "loop", "kind", "n", "dG kcal", "dG pN·nm", "release", "ratio", "state", "kink deg"
        ));
        for r in &self.rows {
            out.push(format!(
                "  {:<14} {:<5} {:>3} {:>9.2} {:>9.1} {:>11.1} {:>6.2}  {:<7} {:>5.1} -> {:<5.1}  {}",
                r.group.key,
                if r.group.join { "join" } else { "tile" },
                r.group.members.len(),
                r.dg.kcal,
                r.dg_pn_nm,
                r.release_pn_nm,
                r.release_pn_nm / r.dg_pn_nm,
                if r.broken { "BROKEN" } else { "kept" },
                r.kink_before_deg,
                r.kink_after_deg,
                r.dg.source
            ));
            if let Some(why) = &r.untestable {
                out.push(format!("  {:<14}   NOT TESTED, left closed: {why}", ""));
                continue;
            }
            let top: Vec<String> = r
                .release_terms
                .iter()
                .filter(|(_, e)| e.abs() >= 0.05)
                .take(4)
                .map(|(n, e)| format!("{n} {e:+.1}"))
                .collect();
            out.push(format!(
                "  {:<14}   release by term: {}  [{} edge(s), {} triple(s) released]",
                "",
                if top.is_empty() { "none above 0.05".to_string() } else { top.join(", ") },
                r.n_masked.0,
                r.n_masked.1
            ));
        }
        if self.rows.iter().any(|r| r.dg.source.starts_with("assumed")) {
            out.push(format!(
                "  [dG ASSUMED at {ASSUMED_KL_DG_KCAL} kcal/mol where marked: the export carries no E, \
                 and RNAcofold was not found, the tile has no sequence, or its halves are a \
                 placeholder site]"
            ));
        }
        out
    }
}

#[cfg(test)]
#[path = "tests/klbreak.rs"]
mod tests;
