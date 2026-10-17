//! What each declared kissing loop does: close on its own tile, stay open, or join a copy.
//!
//! The export declares every kissing loop as two halves, pairing each other or another copy.
//! Each loop's [`Role`] is the run's given role, else the design's saved `<name>.loops.toml`,
//! else the `loop_roles_default` rule; under `"ask"` that rule leaves a loop UNDECIDED, and a
//! solve refuses to start until it has a role. A loop not closed gets no closing restraint on
//! its own tile ([`skip_keys`]); an assembly still pairs a joined site across copies.
//!
//! Long-form notes: docs/assembly.md
use std::collections::{BTreeMap, BTreeSet};

use crate::config::LoopRoleDefault;
use crate::error::{Error, Result};
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::build::CaseInputs;

/// Halves drawn farther apart than this, nm, open under the `"drawn"` default.
pub const OPEN_LOOP_NM: f64 = 10.0;

/// Halves drawn no farther apart than this, nm, close under the `"ask"` default: the clasp of
/// the deposited barrel tile, the widest loop a drawn tile closes on itself, is drawn 4.148 nm
/// apart. A loop drawn farther apart is a join when the run's assembly joins it across copies,
/// and is otherwise undecided.
pub const CLOSE_LOOP_NM: f64 = 4.15;

/// Halves drawn farther apart than this, nm, are "drawn open": the drawing did not close
/// the loop, so its role is a decision (loops drawn closed sit at ~0.6 nm).
pub const DRAWN_OPEN_NM: f64 = 2.0;

/// What a declared loop does on its own tile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Role {
    /// Its halves pair with each other: a closing restraint.
    Close,
    /// Left free: no closing restraint.
    Open,
    /// A connector to another copy. No closing restraint on its own tile; an assembly's
    /// join pairs it across copies.
    Join,
}

impl Role {
    /// Every accepted name, in panel order.
    pub const NAMES: [&'static str; 3] = ["close", "open", "join"];

    /// The file word.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Close => Self::NAMES[0],
            Self::Open => Self::NAMES[1],
            Self::Join => Self::NAMES[2],
        }
    }

    /// Parse a file word.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "close" => Ok(Self::Close),
            "open" => Ok(Self::Open),
            "join" => Ok(Self::Join),
            other => Err(Error::Inconsistent(format!(
                "loop role {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }

    /// Whether the loop carries a closing restraint on its own tile.
    #[must_use]
    pub fn closes(self) -> bool {
        self == Self::Close
    }
}

/// Roles by loop key.
pub type Roles = BTreeMap<String, Role>;

/// Where a loop's role came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Source {
    /// Given for this run.
    Given,
    /// The design's saved roles.
    Saved,
    /// The default rule.
    Default,
    /// The `"ask"` rule's join: the run's assembly joins the loop across copies.
    Joined,
    /// Nothing: the `"ask"` rule gives no role and none was given or saved. The loop's role
    /// is then [`provisional_role`], for builds that do not solve; a solve refuses.
    Undecided,
}

impl Source {
    /// A short word for a table.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Given => "given",
            Self::Saved => "saved",
            Self::Default => "default",
            Self::Joined => "joined",
            Self::Undecided => "undecided",
        }
    }
}

/// One declared loop and its resolved role.
#[derive(Debug, Clone, PartialEq)]
pub struct LoopInfo {
    /// The pseudoknot key, e.g. `"0_1"` or `"2"`.
    pub key: String,
    pub bp: usize,
    /// Distance between the two halves' centers in the drawing, nm.
    pub drawn_nm: f64,
    /// What the default rule gives; `None` when it asks.
    pub default: Option<Role>,
    /// The role in force; for an undecided loop, [`provisional_role`].
    pub role: Role,
    /// Where `role` came from.
    pub source: Source,
    /// The two halves as nucleotide index ranges (0-based, inclusive), the lower-indexed
    /// half first.
    pub halves: [(usize, usize); 2],
    /// The same two halves as the design declares them: `ind_fwd`, then `ind_rev`. A design
    /// may declare the later range as `ind_fwd` (Pentagon_tile, the Filament designs).
    pub declared: [(usize, usize); 2],
}

impl LoopInfo {
    /// Drawn open: the drawing did not close it, so its role is a decision.
    #[must_use]
    pub fn drawn_open(&self) -> bool {
        self.drawn_nm > DRAWN_OPEN_NM
    }

    /// No role given, saved or by the rule: a solve does not start.
    #[must_use]
    pub fn undecided(&self) -> bool {
        self.source == Source::Undecided
    }

    /// Whether the role in force is not what the default rule gives (an undecided loop has
    /// none, so it is not).
    #[must_use]
    pub fn changed(&self) -> bool {
        !self.undecided() && self.default != Some(self.role)
    }
}

/// A `[loops]` table: key = "close" | "open" | "join".
///
/// # Errors
/// [`Error::Inconsistent`] for a value that is not a role name.
pub fn roles_from_toml(t: &toml::Table) -> Result<Roles> {
    let mut out = Roles::new();
    for (k, v) in t {
        let s = v.as_str().ok_or_else(|| {
            Error::Inconsistent(format!("[loops] {k:?} must be one of {:?}", Role::NAMES))
        })?;
        out.insert(
            k.clone(),
            Role::parse(s).map_err(|e| Error::Inconsistent(format!("[loops] {k:?}: {e}")))?,
        );
    }
    Ok(out)
}

/// The `[loops]` table for `roles`.
#[must_use]
pub fn roles_to_toml(roles: &Roles) -> toml::Table {
    roles.iter().map(|(k, r)| (k.clone(), toml::Value::String(r.as_str().to_string()))).collect()
}

/// Distance between a loop's two halves' centers in the drawing, nm.
#[must_use]
pub fn drawn_separation_nm(inputs: &CaseInputs, kl: &KissingLoop) -> f64 {
    let n = inputs.conf.com.len();
    let centre = |(a, b): (usize, usize)| -> Option<[f64; 3]> {
        if a > b || b >= n {
            return None;
        }
        let mut c = [0.0; 3];
        for i in a..=b {
            let p = inputs.conf.com.row(i);
            for k in 0..3 {
                c[k] += p[k];
            }
        }
        let m = (b - a + 1) as f64;
        Some([c[0] / m, c[1] / m, c[2] / m])
    };
    match (centre(kl.fwd_range), centre(kl.rev_range)) {
        (Some(f), Some(r)) => {
            ((f[0] - r[0]).powi(2) + (f[1] - r[1]).powi(2) + (f[2] - r[2]).powi(2)).sqrt()
                * crate::units::OXU_TO_NM
        }
        _ => f64::NAN,
    }
}

/// The default rule's role for a loop drawn `drawn_nm` apart that the run's assembly joins
/// across copies (`joined`) or not; `None` when the rule asks.
#[must_use]
pub fn default_role(rule: LoopRoleDefault, drawn_nm: f64, joined: bool) -> Option<Role> {
    match rule {
        LoopRoleDefault::Close => Some(Role::Close),
        LoopRoleDefault::Drawn if drawn_nm > OPEN_LOOP_NM => Some(Role::Open),
        LoopRoleDefault::Drawn => Some(Role::Close),
        LoopRoleDefault::Ask if drawn_nm <= CLOSE_LOOP_NM => Some(Role::Close),
        LoopRoleDefault::Ask if joined => Some(Role::Join),
        LoopRoleDefault::Ask => None,
    }
}

/// The role an undecided loop is BUILT with where nothing is solved (the viewer, a
/// blueprint, `validate`, an export of the built coordinates): the `"drawn"` rule's.
#[must_use]
pub fn provisional_role(drawn_nm: f64) -> Role {
    if drawn_nm > OPEN_LOOP_NM {
        Role::Open
    } else {
        Role::Close
    }
}

/// Every declared loop with its role: given, else saved, else the default rule, which under
/// `"ask"` makes a loop the run's assembly joins across copies (`joined`, by loop key) a join
/// and leaves a loop drawn wider than [`CLOSE_LOOP_NM`] and joined by nothing undecided.
///
/// # Errors
/// [`Error::Inconsistent`] when the given or saved roles name a loop the design does not
/// declare - a stale roles file or a config written for another design is refused, not
/// ignored.
pub fn resolve(
    inputs: &CaseInputs,
    rule: LoopRoleDefault,
    saved: Option<&Roles>,
    given: Option<&Roles>,
    joined: &BTreeSet<String>,
) -> Result<Vec<LoopInfo>> {
    let declared: Vec<&str> = inputs.pkf.kissing_loops.iter().map(|k| k.key.as_str()).collect();
    for (what, roles) in [("given", given), ("saved", saved)] {
        if let Some(r) = roles {
            if let Some(k) = r.keys().find(|k| !declared.contains(&k.as_str())) {
                return Err(Error::Inconsistent(format!(
                    "the {what} loop roles name loop {k:?}, which this design does not declare \
                     (it declares {})",
                    declared.join(", ")
                )));
            }
        }
    }
    Ok(inputs
        .pkf
        .kissing_loops
        .iter()
        .map(|kl| {
            let drawn_nm = drawn_separation_nm(inputs, kl);
            let default = default_role(rule, drawn_nm, joined.contains(&kl.key));
            let (role, source) = if let Some(&r) = given.and_then(|g| g.get(&kl.key)) {
                (r, Source::Given)
            } else if let Some(&r) = saved.and_then(|s| s.get(&kl.key)) {
                (r, Source::Saved)
            } else {
                match default {
                    // Only the ask rule gives a join, and only for a joined loop.
                    Some(Role::Join) => (Role::Join, Source::Joined),
                    Some(r) => (r, Source::Default),
                    None => (provisional_role(drawn_nm), Source::Undecided),
                }
            };
            let span = |f: fn(&(usize, usize)) -> usize| {
                let v = kl.pairs.iter().map(f);
                (v.clone().min().unwrap_or(0), v.max().unwrap_or(0))
            };
            let (a, b) = (span(|p| p.0), span(|p| p.1));
            let halves = if a.0 <= b.0 { [a, b] } else { [b, a] };
            LoopInfo {
                key: kl.key.clone(),
                bp: kl.pairs.len(),
                drawn_nm,
                default,
                role,
                source,
                halves,
                declared: [a, b],
            }
        })
        .collect())
}

/// The loop keys to build without a closing restraint, for `copies` copies of the design;
/// an assembly renames each copy's loops `key#copy`, so both spellings are listed.
#[must_use]
pub fn skip_keys(loops: &[LoopInfo], copies: usize) -> Vec<String> {
    let mut out = Vec::new();
    for l in loops.iter().filter(|l| !l.role.closes()) {
        out.push(l.key.clone());
        if copies > 1 {
            out.extend((0..copies).map(|k| format!("{}#{k}", l.key)));
        }
    }
    out
}

/// The loops a panel lists first: undecided, then drawn open or not at their default, widest
/// first within each; then the rest in declaration order.
#[must_use]
pub fn decision_order(loops: &[LoopInfo]) -> (Vec<usize>, Vec<usize>) {
    let (mut top, rest): (Vec<usize>, Vec<usize>) = (0..loops.len())
        .partition(|&i| loops[i].undecided() || loops[i].drawn_open() || loops[i].changed());
    top.sort_by(|&a, &b| {
        let (la, lb) = (&loops[a], &loops[b]);
        lb.undecided().cmp(&la.undecided()).then(lb.drawn_nm.total_cmp(&la.drawn_nm))
    });
    (top, rest)
}

/// The undecided loops, in declaration order.
#[must_use]
pub fn undecided(loops: &[LoopInfo]) -> Vec<&LoopInfo> {
    loops.iter().filter(|l| l.undecided()).collect()
}

/// One line per undecided loop: its key, the halves (0-based inclusive nucleotide ranges)
/// and how far apart they are drawn.
#[must_use]
pub fn undecided_lines(loops: &[LoopInfo]) -> Vec<String> {
    undecided(loops)
        .into_iter()
        .map(|l| {
            let [(a0, a1), (b0, b1)] = l.halves;
            format!(
                "loop {:?}: {} bp, halves nt {a0}-{a1} / {b0}-{b1}, drawn {:.3} nm apart",
                l.key, l.bp, l.drawn_nm
            )
        })
        .collect()
}

/// The roles worth writing to a design's roles file: every decided loop that is drawn open
/// or not closed. A loop left out resolves to the default rule. An undecided loop has no
/// role to write, and a join the run's assembly gives (`Source::Joined`) belongs to the run,
/// not the design, so neither is written.
#[must_use]
pub fn roles_to_save(loops: &[LoopInfo]) -> Roles {
    loops
        .iter()
        .filter(|l| !matches!(l.source, Source::Undecided | Source::Joined))
        .filter(|l| l.drawn_open() || !l.role.closes())
        .map(|l| (l.key.clone(), l.role))
        .collect()
}

/// Every loop as tab-separated rows under a header, in declaration order, for programs that
/// read the roles (`rnatwine loops --tsv`). Halves are 0-based inclusive nucleotide ranges:
/// `a_*` the lower-indexed half and `b_*` the other, then `fwd_*` and `rev_*` the same two as
/// the design declares them (`ind_fwd`, `ind_rev`), which may be the later range first.
/// `drawn_nm` is the distance between the halves' centers in the drawing. `default` is `ask`
/// where the rule gives no role, and `role` is `undecided` where nothing does.
#[must_use]
pub fn loops_tsv(loops: &[LoopInfo]) -> String {
    let mut s = String::from(
        "key\tbp\tdrawn_nm\tdefault\trole\tsource\ta_start\ta_end\tb_start\tb_end\t\
             fwd_start\tfwd_end\trev_start\trev_end\n",
    );
    for l in loops {
        let [(a0, a1), (b0, b1)] = l.halves;
        let [(f0, f1), (r0, r1)] = l.declared;
        s.push_str(&format!(
            "{}\t{}\t{:.3}\t{}\t{}\t{}\t{a0}\t{a1}\t{b0}\t{b1}\t{f0}\t{f1}\t{r0}\t{r1}\n",
            l.key,
            l.bp,
            l.drawn_nm,
            l.default.map_or("ask", Role::as_str),
            if l.undecided() { "undecided" } else { l.role.as_str() },
            l.source.as_str()
        ));
    }
    s
}

#[cfg(test)]
#[path = "../tests/model_loop_roles.rs"]
mod tests;
