//! What each declared kissing loop does: close on its own tile, stay open, or join a copy.
//!
//! The export declares every kissing loop as two halves, pairing each other or another copy.
//! Each loop's [`Role`] is the run's given role, else the design's saved `<name>.loops.toml`,
//! else the `loop_roles_default` rule. A loop not closed gets no closing restraint on its
//! own tile ([`skip_keys`]); an assembly still pairs a joined site across copies.
//!
//! Long-form notes: docs/assembly.md
use std::collections::BTreeMap;

use crate::config::LoopRoleDefault;
use crate::error::{Error, Result};
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::build::CaseInputs;

/// Halves drawn farther apart than this, nm, open under the `"drawn"` default.
pub const OPEN_LOOP_NM: f64 = 10.0;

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
}

impl Source {
    /// A short word for a table.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Given => "given",
            Self::Saved => "saved",
            Self::Default => "default",
        }
    }
}

/// One declared loop and its resolved role.
#[derive(Debug, Clone, PartialEq)]
pub struct LoopInfo {
    /// The pseudoknot key, e.g. `"0_1"` or `"2"`.
    pub key: String,
    pub bp: usize,
    /// Distance between the two halves' centres in the drawing, nm.
    pub drawn_nm: f64,
    /// What the default rule gives.
    pub default: Role,
    /// The role in force.
    pub role: Role,
    /// Where `role` came from.
    pub source: Source,
    /// The two halves as nucleotide index ranges (0-based, inclusive): the 5' half, then
    /// the half it pairs with.
    pub halves: [(usize, usize); 2],
}

impl LoopInfo {
    /// Drawn open: the drawing did not close it, so its role is a decision.
    #[must_use]
    pub fn drawn_open(&self) -> bool {
        self.drawn_nm > DRAWN_OPEN_NM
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

/// Distance between a loop's two halves' centres in the drawing, nm.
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

/// The default rule's role for a loop drawn `drawn_nm` apart.
#[must_use]
pub fn default_role(rule: LoopRoleDefault, drawn_nm: f64) -> Role {
    match rule {
        LoopRoleDefault::Close => Role::Close,
        LoopRoleDefault::Drawn if drawn_nm > OPEN_LOOP_NM => Role::Open,
        LoopRoleDefault::Drawn => Role::Close,
    }
}

/// Every declared loop with its role: given, else saved, else the default rule.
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
            let default = default_role(rule, drawn_nm);
            let (role, source) = if let Some(&r) = given.and_then(|g| g.get(&kl.key)) {
                (r, Source::Given)
            } else if let Some(&r) = saved.and_then(|s| s.get(&kl.key)) {
                (r, Source::Saved)
            } else {
                (default, Source::Default)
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

/// The loops a panel lists first: drawn open or not at their default, widest first; then
/// the rest in declaration order.
#[must_use]
pub fn decision_order(loops: &[LoopInfo]) -> (Vec<usize>, Vec<usize>) {
    let (mut top, rest): (Vec<usize>, Vec<usize>) =
        (0..loops.len()).partition(|&i| loops[i].drawn_open() || loops[i].role != loops[i].default);
    top.sort_by(|&a, &b| loops[b].drawn_nm.total_cmp(&loops[a].drawn_nm));
    (top, rest)
}

/// The roles worth writing to a design's roles file: every loop that is drawn open or not
/// closed. A loop left out resolves to the default rule, which closes a loop drawn closed.
#[must_use]
pub fn roles_to_save(loops: &[LoopInfo]) -> Roles {
    loops
        .iter()
        .filter(|l| l.drawn_open() || !l.role.closes())
        .map(|l| (l.key.clone(), l.role))
        .collect()
}

/// Every loop as tab-separated rows under a header, in declaration order, for programs that
/// read the roles (`rnatwine loops --tsv`). Halves are 0-based inclusive nucleotide ranges,
/// the 5' half first; `drawn_nm` is the distance between the halves' centres in the drawing.
#[must_use]
pub fn loops_tsv(loops: &[LoopInfo]) -> String {
    let mut s =
        String::from("key\tbp\tdrawn_nm\tdefault\trole\tsource\ta_start\ta_end\tb_start\tb_end\n");
    for l in loops {
        let [(a0, a1), (b0, b1)] = l.halves;
        s.push_str(&format!(
            "{}\t{}\t{:.3}\t{}\t{}\t{}\t{a0}\t{a1}\t{b0}\t{b1}\n",
            l.key,
            l.bp,
            l.drawn_nm,
            l.default.as_str(),
            l.role.as_str(),
            l.source.as_str()
        ));
    }
    s
}

#[cfg(test)]
#[path = "../tests/model_loop_roles.rs"]
mod tests;
