//! The multimer panel's logic, with no GUI in it: which connectors a design declares,
//! the two join layouts a front end offers, and the checks that refuse a contradictory
//! setup before a solve starts.
//!
//! The generated join list is a convenience over `[[assembly.join]]`, never a
//! replacement: [`infer`] recovers the controls from a file when it can and says so
//! when it cannot, so a branching topology stays loadable and editable as a file.
//!
//! Long-form notes: docs/assembly.md

use std::collections::{BTreeMap, BTreeSet};

use anyhow::Result;
use rnatwine_core::io::pyfurnace_pk::{self, UnpairedKlClass};
use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};

use crate::session::DesignFiles;

/// How the copies are strung together.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Topology {
    /// Copy `k` joins copy `k + 1`, and the last wraps back to the first.
    #[default]
    Ring,
    /// Copy `k` joins copy `k + 1` and stops: the two end connectors stay free.
    Chain,
}

impl Topology {
    /// The word a panel and a report use.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ring => "ring",
            Self::Chain => "chain",
        }
    }
}

/// The panel's own state: a copy count, the promoted sites, and the topology.
///
/// A site NOT named here stays internal, which is the design's own behaviour — so an
/// empty `promoted` with `copies = 1` is the identity and writes no `[assembly]` block
/// at all.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Layout {
    /// Copies to build.
    pub copies: usize,
    /// The connector keys promoted to inter-copy joins, in the order they are listed.
    pub promoted: Vec<String>,
    /// Ring or chain.
    pub topology: Topology,
}

impl Default for Layout {
    /// One copy, nothing promoted — the identity, and what a design with no assembly
    /// block has always done.
    fn default() -> Self {
        Self { copies: 1, promoted: Vec::new(), topology: Topology::Ring }
    }
}

impl Layout {
    /// The `[assembly]` block this layout means, or `None` for the identity.
    ///
    /// The copy loop is outermost and the site loop inner, so a two-site pentamer comes
    /// out as `0-1` for each site, then `1-2` for each, and so on. Both ends of a join
    /// name the same site: promoting a connector makes copy `k`'s forward half pair
    /// with copy `k + 1`'s reverse half of the same loop, which is the pairing the
    /// design already declares, moved between copies.
    #[must_use]
    pub fn to_spec(&self) -> Option<AssemblySpec> {
        if self.copies <= 1 || self.promoted.is_empty() {
            return None;
        }
        let steps = match self.topology {
            Topology::Ring => self.copies,
            Topology::Chain => self.copies - 1,
        };
        let mut joins = Vec::with_capacity(steps * self.promoted.len());
        for k in 0..steps {
            for site in &self.promoted {
                joins.push(Join {
                    a: JoinSite { copy: k, site: site.clone() },
                    b: JoinSite { copy: (k + 1) % self.copies, site: site.clone() },
                });
            }
        }
        Some(AssemblySpec { copies: self.copies, joins })
    }
}

/// Recover a [`Layout`] from a join list, when the generator reproduces it exactly.
///
/// `None` for anything the two controls cannot express — a branching topology, joins
/// between different sites, an irregular copy order. The caller must then keep the file's
/// own list and say the controls do not describe it, rather than silently rewriting it.
#[must_use]
pub fn infer(spec: &AssemblySpec) -> Option<Layout> {
    // Sites in order of first appearance, from the joins that name one site at both
    // ends. A join across two different sites is outside the generator by definition.
    let mut promoted: Vec<String> = Vec::new();
    for j in &spec.joins {
        if j.a.site != j.b.site {
            return None;
        }
        if !promoted.iter().any(|s| s == &j.a.site) {
            promoted.push(j.a.site.clone());
        }
    }
    // A wrap-around join from the last copy back to the first is what makes it a ring.
    let wraps = spec.joins.iter().any(|j| j.a.copy + 1 == spec.copies && j.b.copy == 0);
    let topology = if wraps { Topology::Ring } else { Topology::Chain };
    let layout = Layout { copies: spec.copies, promoted, topology };
    // Regenerated and compared in full, order included: the inference is a guess and
    // this is what turns it into a fact.
    (layout.to_spec().as_ref() == Some(spec)).then_some(layout)
}

/// Whether a design's own declaration already satisfies a connector, or leaves it free.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConnectorStatus {
    /// Both halves are declared inside one copy: the design closes this loop itself.
    Internal,
    /// Half-declared — no partner in the design. The class is what the dot-bracket says
    /// about the declared range; see [`pyfurnace_pk::classify_unpaired`].
    Unpaired(UnpairedKlClass),
}

impl ConnectorStatus {
    /// The words a panel uses.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Internal => "satisfied internally",
            Self::Unpaired(c) => match c {
                UnpairedKlClass::External => "unpaired (points out of the design)",
                UnpairedKlClass::PartnerInStructure => "unpaired (partner in the structure)",
                UnpairedKlClass::Unclassified => "unpaired (unclassified)",
            },
        }
    }
}

/// One connector the design declares.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Connector {
    /// The pseudoknot key, which is what an `[assembly]` join names.
    pub key: String,
    /// Base pairs, for a fully declared loop; zero for a half-declared one.
    pub n_bp: usize,
    /// Whether the design already satisfies it.
    pub status: ConnectorStatus,
}

impl Connector {
    /// One line for a panel row.
    #[must_use]
    pub fn line(&self) -> String {
        format!("{}  {} bp  —  {}", self.key, self.n_bp, self.status.as_str())
    }
}

/// Every connector a design declares, fully declared ones first, each in file order.
///
/// Read from the design's own `.txt`, so the panel offers what exists rather than what
/// the user remembers. A promoted connector is almost always an `Internal` one: promoting
/// it is what moves a pairing the design closes inside a copy out between copies.
///
/// # Errors
/// Propagates the pseudoknot reader.
pub fn connectors(files: &DesignFiles) -> Result<Vec<Connector>> {
    let pk = pyfurnace_pk::read_pseudoknots(&files.txt)?;
    let mut out: Vec<Connector> = pk
        .kissing_loops
        .iter()
        .map(|l| Connector {
            key: l.key.clone(),
            n_bp: l.pairs.len(),
            status: ConnectorStatus::Internal,
        })
        .collect();
    for u in pyfurnace_pk::classify_unpaired(&pk) {
        out.push(Connector { key: u.key, n_bp: 0, status: ConnectorStatus::Unpaired(u.class) });
    }
    Ok(out)
}

/// Refuse a setup that cannot mean anything, naming the problem.
///
/// Every message is returned, not just the first: a panel that reports one error at a
/// time makes the user solve a puzzle. An empty result means the spec is one the build
/// will accept.
///
/// Three checks beyond [`AssemblySpec::check`]'s own (which covers zero copies, a copy
/// index the run does not have, a join of a site to itself, a `(copy, site, half)` used
/// twice, and several copies with nothing joining them):
///
/// - a site the design does not declare, which would otherwise fail deep in the build;
/// - a copy no join reaches, which is separate solves wearing one config;
/// - `Topology::Ring` whose joins do not close a cycle over the copies.
#[must_use]
pub fn validate(spec: &AssemblySpec, declared: &[Connector], topology: Topology) -> Vec<String> {
    let mut out = Vec::new();
    if let Err(e) = spec.check() {
        out.push(format!("{e}"));
    }
    let known: BTreeSet<&str> = declared.iter().map(|c| c.key.as_str()).collect();
    let mut unknown: BTreeSet<&str> = BTreeSet::new();
    for j in &spec.joins {
        for e in [&j.a, &j.b] {
            if !known.contains(e.site.as_str()) {
                unknown.insert(e.site.as_str());
            }
        }
    }
    if !unknown.is_empty() {
        let have: Vec<&str> = known.iter().copied().collect();
        out.push(format!(
            "no connector named {} in this design; it declares {}",
            unknown.iter().map(|s| format!("{s:?}")).collect::<Vec<_>>().join(", "),
            if have.is_empty() { "none".to_string() } else { have.join(", ") }
        ));
    }
    // A promoted site listed twice is the same site supplying two forward halves, which
    // `check` already refuses — but only once a spec exists. The panel's own list is
    // checked here so the message names the control rather than the generated join.
    let mut seen: BTreeMap<&str, usize> = BTreeMap::new();
    for j in &spec.joins {
        *seen.entry(j.a.site.as_str()).or_default() += 1;
    }
    let steps = match topology {
        Topology::Ring => spec.copies,
        Topology::Chain => spec.copies.saturating_sub(1),
    };
    for (site, n) in seen {
        if steps > 0 && n > steps {
            out.push(format!(
                "connector {site:?} is promoted more than once: it supplies {n} forward \
                 halves across {steps} copy step(s), and a loop has one partner"
            ));
        }
    }
    out.extend(unreached(spec));
    if topology == Topology::Ring {
        out.extend(not_a_cycle(spec));
    }
    out
}

/// Copies no join reaches, walking the join graph from copy 0.
fn unreached(spec: &AssemblySpec) -> Vec<String> {
    if spec.copies < 2 {
        return Vec::new();
    }
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); spec.copies];
    for j in &spec.joins {
        if j.a.copy < spec.copies && j.b.copy < spec.copies {
            adj[j.a.copy].push(j.b.copy);
            adj[j.b.copy].push(j.a.copy);
        }
    }
    let mut seen = vec![false; spec.copies];
    let mut stack = vec![0usize];
    seen[0] = true;
    while let Some(u) = stack.pop() {
        for &v in &adj[u] {
            if !seen[v] {
                seen[v] = true;
                stack.push(v);
            }
        }
    }
    let lost: Vec<String> = (0..spec.copies).filter(|&k| !seen[k]).map(|k| k.to_string()).collect();
    if lost.is_empty() {
        return Vec::new();
    }
    vec![format!(
        "no join reaches cop{} {}: those copies would relax on their own, which is \
         separate solves rather than one assembly",
        if lost.len() == 1 { "y" } else { "ies" },
        lost.join(", ")
    )]
}

/// Whether the joins close a cycle over every copy: each step `k -> k + 1` present,
/// wrap included.
fn not_a_cycle(spec: &AssemblySpec) -> Vec<String> {
    if spec.copies < 2 {
        return vec![format!(
            "a ring needs at least two copies; this one declares {}",
            spec.copies
        )];
    }
    let steps: BTreeSet<(usize, usize)> = spec.joins.iter().map(|j| (j.a.copy, j.b.copy)).collect();
    let missing: Vec<String> = (0..spec.copies)
        .map(|k| (k, (k + 1) % spec.copies))
        .filter(|s| !steps.contains(s) && !steps.contains(&(s.1, s.0)))
        .map(|(a, b)| format!("{a}-{b}"))
        .collect();
    if missing.is_empty() {
        return Vec::new();
    }
    vec![format!(
        "these joins do not form a ring: no join connects {}. Either add {} or choose \
         the chain topology, where the end connectors stay free",
        missing.join(", "),
        if missing.len() == 1 { "it" } else { "them" }
    )]
}

#[cfg(test)]
#[path = "tests/assembly_ui.rs"]
mod tests;
