//! Several copies of one design, joined through its own pseudoknot sites.
//!
//! Copies are separate strands, never covalently bonded. A join replaces a pseudoknot declared
//! inside one copy with a pairing between two, restrained by the same motif library entry
//! (cage, register template, formed test) as the intra-copy loop it replaces.
//!
//! Long-form notes: docs/assembly.md

use std::collections::{BTreeMap, BTreeSet};

use crate::error::{Error, Result};
use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::io::pyfurnace_pk::{self as pk, KissingLoop};
use crate::linalg::{add, mat_vec, matmul, rigid_align, rotation_axis, scale, transpose, Mat3};
use crate::model::build::CaseInputs;
use crate::model::kl_library as lib;
use crate::model::strands::{StrandSource, Strands};

/// One end of a join: which copy, and which of that design's pseudoknot keys.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JoinSite {
    /// Copy index, `0 .. copies`.
    pub copy: usize,
    /// The design's own pseudoknot key.
    pub site: String,
}

/// One declared join: `a` contributes the forward half of its pseudoknot (`ind_fwd`) and
/// `b` the reverse half (`ind_rev`), antiparallel as the design declares. The ends may name
/// different keys and the same copy.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Join {
    /// The forward-half end.
    pub a: JoinSite,
    /// The reverse-half end.
    pub b: JoinSite,
}

/// Why `copies` copies joined by `joins` are not a ring the symmetric solve can take
/// (`assembly_symmetric`), or `None` when they are: two or more copies, no lattice, and the
/// image one copy on of every join (copy `k` loop `s` to copy `k'` loop `s'` maps to `k + 1`,
/// `s` to `k' + 1`, `s'`, modulo the copies) also a join. An open chain fails the last test at
/// its free end, a lattice the second.
#[must_use]
pub fn not_a_ring<'a>(
    copies: usize,
    lattice: bool,
    joins: impl IntoIterator<Item = (&'a JoinSite, &'a JoinSite)>,
) -> Option<String> {
    if copies < 2 {
        return Some("one copy".to_string());
    }
    if lattice {
        return Some("a lattice's copies are not one turn apart".to_string());
    }
    let set: std::collections::BTreeSet<(usize, &str, usize, &str)> = joins
        .into_iter()
        .map(|(a, b)| (a.copy, a.site.as_str(), b.copy, b.site.as_str()))
        .collect();
    set.iter()
        .find(|&&(ca, sa, cb, sb)| !set.contains(&((ca + 1) % copies, sa, (cb + 1) % copies, sb)))
        .map(|&(ca, sa, cb, sb)| {
            format!(
                "the join from copy {ca} loop {sa:?} to copy {cb} loop {sb:?} has no counterpart \
                 one copy on (copy {} to copy {})",
                (ca + 1) % copies,
                (cb + 1) % copies
            )
        })
}

/// The `[assembly]` block; absent means one copy and no rewriting.
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblySpec {
    /// How many copies. Any `N >= 1`.
    pub copies: usize,
    /// The joins, in declaration order.
    pub joins: Vec<Join>,
    /// The checkerboard lattice the joins were generated from, when they were. A lattice
    /// starts from its own construction (`lattice::lattice_start`) instead of the
    /// placement walk's poses, and never through the ring step.
    pub lattice: Option<crate::model::lattice::Lattice>,
    /// Junctions built in their other stacking state (`[[assembly.pivot]]`); empty for the
    /// drawn state. See [`crate::model::junction_state`].
    pub pivots: Vec<crate::model::junction_state::JunctionPivot>,
}

impl Default for AssemblySpec {
    /// One copy, no joins — the identity.
    fn default() -> Self {
        Self { copies: 1, joins: Vec::new(), lattice: None, pivots: Vec::new() }
    }
}

impl AssemblySpec {
    /// Parse the `[assembly]` table.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for a missing or unusable `copies`, an unknown key, a
    /// join that is not a table of two `{ copy, site }` ends, or a combination
    /// [`Self::check`] refuses.
    pub fn from_toml(t: &toml::Table) -> Result<Self> {
        for k in t.keys() {
            if k != "copies" && k != "join" && k != "lattice" && k != "pivot" && k != "strip" {
                return Err(Error::Inconsistent(format!(
                    "unknown key {k:?} in [assembly]; expected copies, join, lattice, strip or pivot"
                )));
            }
        }
        let pivots = match t.get("pivot") {
            Some(v) => pivots_from_toml(v)?,
            None => Vec::new(),
        };
        if let Some(lt) = t.get("lattice") {
            let lt = lt
                .as_table()
                .ok_or_else(|| Error::Inconsistent("assembly.lattice must be a table".into()))?;
            if t.contains_key("join") {
                return Err(Error::Inconsistent(
                    "[assembly] declares both a lattice and [[assembly.join]]: the lattice \
                     generates its own joins, so give one or the other"
                        .into(),
                ));
            }
            if !pivots.is_empty() {
                return Err(Error::Inconsistent(
                    "[[assembly.pivot]] with a lattice: junction states are for join lists only"
                        .into(),
                ));
            }
            let spec = Self::from_lattice(crate::model::lattice::Lattice::from_toml(lt)?)?;
            if let Some(c) = t.get("copies") {
                if c.as_integer() != Some(spec.copies as i64) {
                    return Err(Error::Inconsistent(format!(
                        "assembly.copies = {c} but the lattice has {} rows x {} tiles = {} copies",
                        spec.lattice.as_ref().map_or(0, |l| l.rows),
                        spec.lattice.as_ref().map_or(0, |l| l.length),
                        spec.copies
                    )));
                }
            }
            return Ok(spec);
        }
        let copies = t
            .get("copies")
            .ok_or_else(|| {
                Error::Inconsistent(
                    "[assembly] must declare copies; omit the whole block for one copy".into(),
                )
            })?
            .as_integer()
            .and_then(|v| usize::try_from(v).ok())
            .ok_or_else(|| Error::Inconsistent("assembly.copies must be a whole number".into()))?;

        let mut joins = Vec::new();
        if let Some(st) = t.get("strip") {
            if t.contains_key("join") {
                return Err(Error::Inconsistent(
                    "[assembly] declares both a strip and [[assembly.join]]: the strip generates \
                     its own joins, so give one or the other"
                        .into(),
                ));
            }
            let st = st
                .as_table()
                .ok_or_else(|| Error::Inconsistent("assembly.strip must be a table".into()))?;
            for k in st.keys() {
                if k != "sites" {
                    return Err(Error::Inconsistent(format!(
                        "unknown key {k:?} in [assembly.strip]; expected sites"
                    )));
                }
            }
            let sites: Vec<String> = st
                .get("sites")
                .and_then(toml::Value::as_array)
                .map(|a| a.iter().filter_map(|v| v.as_str().map(str::to_string)).collect())
                .unwrap_or_default();
            if sites.len() < 2 {
                return Err(Error::Inconsistent(
                    "assembly.strip.sites must name at least two sites: a strip alternates them, \
                     copy k joining copy k + 1 through the next one both ways"
                        .into(),
                ));
            }
            joins = strip_joins(copies, &sites, &BTreeMap::new());
        }
        if let Some(list) = t.get("join") {
            let arr = list.as_array().ok_or_else(|| {
                Error::Inconsistent(
                    "assembly.join must be a list of [[assembly.join]] tables".into(),
                )
            })?;
            for (n, v) in arr.iter().enumerate() {
                let jt = v.as_table().ok_or_else(|| {
                    Error::Inconsistent(format!("assembly.join[{n}] is not a table"))
                })?;
                for k in jt.keys() {
                    if k != "a" && k != "b" {
                        return Err(Error::Inconsistent(format!(
                            "unknown key {k:?} in assembly.join[{n}]; expected a and b"
                        )));
                    }
                }
                joins.push(Join { a: end(jt, "a", n)?, b: end(jt, "b", n)? });
            }
        }
        let out = Self { copies, joins, lattice: None, pivots };
        out.check()?;
        Ok(out)
    }

    /// Whether the joins make exactly the ordered ring 0-1-...-(n-1)-0, with any number of
    /// joins between neighbors and none elsewhere: the only shape the ring construction
    /// (copy `k` turned `k` times about one axis) describes. Three copies at least.
    #[must_use]
    pub fn is_single_ring(&self) -> bool {
        let n = self.copies;
        if n < 3 {
            return false;
        }
        let edges: BTreeSet<(usize, usize)> =
            self.joins.iter().map(|j| norm_pair(j.a.copy, j.b.copy)).collect();
        let cycle: BTreeSet<(usize, usize)> = (0..n).map(|k| norm_pair(k, (k + 1) % n)).collect();
        edges == cycle
    }

    /// The sites a join pairs across two copies, by key: the loops the `"ask"` loop-role rule
    /// makes joins (`model::loop_roles::resolve`).
    #[must_use]
    pub fn sites_joined_across(&self) -> BTreeSet<String> {
        self.joins
            .iter()
            .filter(|j| j.a.copy != j.b.copy)
            .flat_map(|j| [j.a.site.clone(), j.b.site.clone()])
            .collect()
    }

    /// The assembly a lattice describes: its copies and its generated joins.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for a lattice [`crate::model::lattice::Lattice::check`]
    /// refuses, or a join list [`Self::check`] refuses.
    pub fn from_lattice(lat: crate::model::lattice::Lattice) -> Result<Self> {
        lat.check()?;
        let joins = lat.joins().into_iter().map(|j| j.join).collect();
        let out = Self { copies: lat.copies(), joins, lattice: Some(lat), pivots: Vec::new() };
        out.check()?;
        Ok(out)
    }

    /// Render back as a `[assembly]` table, so a written config reloads unchanged.
    #[must_use]
    pub fn to_toml_table(&self) -> toml::Table {
        let mut t = toml::Table::new();
        t.insert("copies".into(), toml::Value::Integer(self.copies as i64));
        if let Some(l) = &self.lattice {
            // The lattice IS the join list: writing it keeps the config readable and makes
            // it regenerate the same joins on reload.
            t.insert("lattice".into(), toml::Value::Table(l.to_toml_table()));
            return t;
        }
        let joins: Vec<toml::Value> = self
            .joins
            .iter()
            .map(|j| {
                let mut jt = toml::Table::new();
                jt.insert("a".into(), toml::Value::Table(site_table(&j.a)));
                jt.insert("b".into(), toml::Value::Table(site_table(&j.b)));
                toml::Value::Table(jt)
            })
            .collect();
        if !joins.is_empty() {
            t.insert("join".into(), toml::Value::Array(joins));
        }
        if !self.pivots.is_empty() {
            let pv: Vec<toml::Value> = self
                .pivots
                .iter()
                .map(|p| {
                    let mut pt = toml::Table::new();
                    pt.insert(
                        "steps".into(),
                        toml::Value::Array(
                            p.steps.iter().map(|&s| toml::Value::Integer(s as i64)).collect(),
                        ),
                    );
                    pt.insert("turn".into(), toml::Value::Integer(i64::from(p.turn)));
                    toml::Value::Table(pt)
                })
                .collect();
            t.insert("pivot".into(), toml::Value::Array(pv));
        }
        t
    }

    /// Refuse the combinations that cannot mean anything.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for zero copies, a copy index the run does not have, a
    /// join whose two ends are the same site of the same copy, a `(copy, site, half)`
    /// used by two joins, or several copies with nothing joining them.
    pub fn check(&self) -> Result<()> {
        if self.copies == 0 {
            return Err(Error::Inconsistent("assembly.copies must be at least 1".into()));
        }
        let mut used_fwd: BTreeSet<(usize, &str)> = BTreeSet::new();
        let mut used_rev: BTreeSet<(usize, &str)> = BTreeSet::new();
        for (n, j) in self.joins.iter().enumerate() {
            for e in [&j.a, &j.b] {
                if e.copy >= self.copies {
                    return Err(Error::Inconsistent(format!(
                        "assembly.join[{n}] names copy {} but the run has {} copy/copies \
                         (0 .. {})",
                        e.copy,
                        self.copies,
                        self.copies - 1
                    )));
                }
            }
            if j.a == j.b {
                return Err(Error::Inconsistent(format!(
                    "assembly.join[{n}] joins copy {} site {:?} to itself",
                    j.a.copy, j.a.site
                )));
            }
            if !used_fwd.insert((j.a.copy, j.a.site.as_str())) {
                return Err(Error::Inconsistent(format!(
                    "copy {} site {:?} supplies the forward half of two joins; a loop has \
                     one partner",
                    j.a.copy, j.a.site
                )));
            }
            if !used_rev.insert((j.b.copy, j.b.site.as_str())) {
                return Err(Error::Inconsistent(format!(
                    "copy {} site {:?} supplies the reverse half of two joins; a loop has \
                     one partner",
                    j.b.copy, j.b.site
                )));
            }
        }
        if self.copies > 1 && self.joins.is_empty() {
            return Err(Error::Inconsistent(format!(
                "assembly.copies = {} with no [[assembly.join]]: the copies would be \
                 unconnected, which is {} independent solves rather than an assembly",
                self.copies, self.copies
            )));
        }
        Ok(())
    }

    /// Whether this spec leaves the design exactly as declared.
    #[must_use]
    pub fn is_identity(&self) -> bool {
        self.copies == 1 && self.joins.is_empty()
    }

    /// Keys of the pseudoknots a join takes over, per copy.
    fn claimed(&self) -> BTreeMap<usize, BTreeSet<&str>> {
        let mut out: BTreeMap<usize, BTreeSet<&str>> = BTreeMap::new();
        for j in &self.joins {
            for e in [&j.a, &j.b] {
                out.entry(e.copy).or_default().insert(e.site.as_str());
            }
        }
        out
    }
}

fn site_table(s: &JoinSite) -> toml::Table {
    let mut t = toml::Table::new();
    t.insert("copy".into(), toml::Value::Integer(s.copy as i64));
    t.insert("site".into(), toml::Value::String(s.site.clone()));
    t
}

/// `[[assembly.pivot]]` tables: `steps` (the four strand steps, by the 0-based index of each
/// step's 5' nucleotide) and an optional `turn` (1, the default, or -1).
fn pivots_from_toml(v: &toml::Value) -> Result<Vec<crate::model::junction_state::JunctionPivot>> {
    let arr = v.as_array().ok_or_else(|| {
        Error::Inconsistent("assembly.pivot must be a list of [[assembly.pivot]] tables".into())
    })?;
    let mut out = Vec::new();
    for (n, v) in arr.iter().enumerate() {
        let pt = v
            .as_table()
            .ok_or_else(|| Error::Inconsistent(format!("assembly.pivot[{n}] is not a table")))?;
        for k in pt.keys() {
            if k != "steps" && k != "turn" {
                return Err(Error::Inconsistent(format!(
                    "unknown key {k:?} in assembly.pivot[{n}]; expected steps and turn"
                )));
            }
        }
        let steps: Vec<usize> = pt
            .get("steps")
            .and_then(toml::Value::as_array)
            .map(|a| {
                a.iter()
                    .filter_map(|x| x.as_integer().and_then(|i| usize::try_from(i).ok()))
                    .collect()
            })
            .unwrap_or_default();
        let mut s: [usize; 4] = steps.as_slice().try_into().map_err(|_| {
            Error::Inconsistent(format!(
                "assembly.pivot[{n}].steps must be four whole numbers (the junction's strand steps)"
            ))
        })?;
        s.sort_unstable();
        if s.windows(2).any(|w| w[0] == w[1]) {
            return Err(Error::Inconsistent(format!("assembly.pivot[{n}].steps repeats a step")));
        }
        let turn = match pt.get("turn").map(toml::Value::as_integer) {
            None | Some(Some(1)) => 1,
            Some(Some(-1)) => -1,
            Some(_) => {
                return Err(Error::Inconsistent(format!(
                    "assembly.pivot[{n}].turn must be 1 or -1"
                )))
            }
        };
        out.push(crate::model::junction_state::JunctionPivot { steps: s, turn });
    }
    Ok(out)
}

fn end(jt: &toml::Table, which: &str, n: usize) -> Result<JoinSite> {
    let v = jt
        .get(which)
        .and_then(toml::Value::as_table)
        .ok_or_else(|| Error::Inconsistent(format!("assembly.join[{n}].{which} is missing")))?;
    for k in v.keys() {
        if k != "copy" && k != "site" {
            return Err(Error::Inconsistent(format!(
                "unknown key {k:?} in assembly.join[{n}].{which}; expected copy and site"
            )));
        }
    }
    let copy = v
        .get("copy")
        .and_then(toml::Value::as_integer)
        .and_then(|x| usize::try_from(x).ok())
        .ok_or_else(|| {
            Error::Inconsistent(format!("assembly.join[{n}].{which}.copy must be a whole number"))
        })?;
    let site = v
        .get("site")
        .and_then(toml::Value::as_str)
        .ok_or_else(|| {
            Error::Inconsistent(format!(
                "assembly.join[{n}].{which}.site must be a pseudoknot key, as a string"
            ))
        })?
        .to_string();
    Ok(JoinSite { copy, site })
}

// ─── the assembled model ────────────────────────────────────────────────────

/// One join as built.
#[derive(Debug, Clone, PartialEq)]
pub struct JoinPlan {
    /// The key the assembled loop carries, and the key its metrics are reported under.
    pub key: String,
    pub a: JoinSite,
    pub b: JoinSite,
    pub n_bp: usize,
    /// Whether the two ends are in different copies.
    pub inter_copy: bool,
}

/// One copy as the placement put it.
#[derive(Debug, Clone, PartialEq)]
pub struct PlacedCopy {
    pub copy: usize,
    /// The already-placed copy this one was fitted against; `None` for a copy no join reaches.
    pub from: Option<usize>,
    /// Keys of the joins whose motif geometry the fit used.
    pub joins: Vec<String>,
    /// RMS deviation of the fitted half from the motif's partner slot, nm. Zero to
    /// rounding for a single join; above zero when several joins disagree.
    pub fit_nm: f64,
    /// Turn of the transform from `from` to this copy, degrees.
    pub turn_deg: f64,
    /// Rise of that transform along its own screw axis, nm.
    pub rise_nm: f64,
}

/// A join whose two ends were both already placed, and how far its halves ended up: the
/// closure measurement (a ring's wrap-around join).
#[derive(Debug, Clone, PartialEq)]
pub struct ClosureResidual {
    pub key: String,
    /// Turn of the rigid mismatch between where the receiving half is and where the
    /// motif puts it, degrees. Zero closes.
    pub turn_deg: f64,
    /// RMS distance between the same two, nm.
    pub rmsd_nm: f64,
    /// Mean separation of the join's own pairs, nm.
    pub mean_rung_nm: f64,
    /// Worst of the same, nm.
    pub worst_rung_nm: f64,
    /// What the motif rests a pair of this loop at, nm — the scale to read the two
    /// figures above against.
    pub target_rung_nm: f64,
}

/// What a placement reads, and what it does with the arrangement afterwards. The copies are
/// always cut from the drawn tile; nothing here supplies a relaxed one.
#[derive(Debug, Clone, Copy, Default)]
pub struct PlacementOptions<'a> {
    /// One copy through the pre-relax ramps only (a lattice's `Staged` template), nm, in the
    /// design's own nucleotide order. `None` when no lattice asked for it.
    pub lattice_template: Option<&'a Positions>,
    /// Whether a single ring of copies is laid out on a ring from the design's own
    /// geometry (`ring_placement`) instead of at the walk's seated poses. Inert for
    /// anything but a single ring, and for a lattice.
    pub expand: bool,
    /// Whether a join may name a HALF-DECLARED loop whose own sequence is palindromic: its
    /// reverse half is its own sequence, so the partner is the same range on another copy.
    pub palindromic_sites: bool,
    /// Whether a synthesised join takes the plain duplex register (`true`) or the
    /// library entry for its own length (`false`).
    pub join_duplex: bool,
    /// Whether each copy is placed by every join it has with copies already placed, with no
    /// agreement limit (`assembly_place_all_joins`).
    pub place_all_joins: bool,
    /// Loop keys, comma-separated, whose clasp closes in its other isomer
    /// (`clasp_isomer_other`): a join through one places its partner from the loop interface
    /// turned 180 degrees about the loop duplex's axis ([`crate::model::clasp::half_turn`]).
    pub isomer_other: &'a str,
    /// Whether a dimer joined to itself through one loop both ways is placed facing
    /// (`assembly_facing`, [`facing_site`]).
    pub facing: bool,
    /// The facing placement's offset between the copies' loop centers, nm; `None` places at
    /// [`FACING_OFFSET_UNSEARCHED_NM`] (a build outside the session's offset search).
    pub facing_offset_nm: Option<f64>,
    /// Whether a single ring of three or more copies STARTS on a flat belt about the join's
    /// screw axis (`assembly_belt`, [`belt_poses`]). The build and its rests stay the join
    /// fit's (the walk); the ring step (`expand`) is not applied to such a ring.
    pub belt: bool,
    /// Where the belt puts copy 0's centroid ([`BeltRadius`]).
    pub belt_radius: BeltRadius,
    /// Choose a four-pair join's motif by its halves' context (`kl_context_select`,
    /// [`lib::select`]); the build sets it from its own options.
    pub kl_context_select: bool,
    /// The hand-in-hand family in the four-pair library (`kl_hih_motif`).
    pub kl_hih_motif: bool,
    /// Kissing-loop families declared per key (`kl_family`).
    pub kl_family: &'a str,
}

/// The radius a flat belt start ([`belt_poses`]) puts copy 0's centroid at, from the axis.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum BeltRadius {
    /// The radius the join fit gives copy 0.
    #[default]
    Fit,
    /// The radius that keeps the join fit's copy-to-copy chord at the ring's size
    /// ([`chord_radius_nm`], `assembly_belt_chord`).
    Chord,
    /// A radius the run sets, nm (`assembly_belt_radius_nm`).
    Set(f64),
}

/// Relative difference within which the chord radius counts as the fit's own: the ring-start
/// search does not relax a chord start this close to the fit's.
pub const BELT_CHORD_SKIP_FRAC: f64 = 0.01;

/// The belt radius that keeps the join fit's centroid-to-centroid chord at `n` copies, nm.
/// The fit turns copy 1 `turn_deg` from copy 0 about its screw axis, a chord of
/// `2 r_fit sin(turn / 2)` across the axis; `n` copies `360 / n` degrees apart on a flat belt
/// keep that chord at `r_fit sin(turn / 2) / sin(pi / n)`. The fit's rise is not part of the
/// chord kept, as the belt has none.
#[must_use]
pub fn chord_radius_nm(fit_radius_nm: f64, turn_deg: f64, n: usize) -> f64 {
    let half = (0.5 * turn_deg.to_radians()).sin().abs();
    fit_radius_nm * half / (std::f64::consts::PI / n as f64).sin()
}

/// Whether a chord radius is the fit's own within [`BELT_CHORD_SKIP_FRAC`].
#[must_use]
pub fn chord_is_fit(fit_radius_nm: f64, chord_radius_nm: f64) -> bool {
    (chord_radius_nm - fit_radius_nm).abs() <= BELT_CHORD_SKIP_FRAC * fit_radius_nm
}

/// A flat belt start ([`belt_poses`]): the join fit's screw, and the radius used.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Belt {
    /// The join fit's turn from one copy to the next, degrees.
    pub join_turn_deg: f64,
    /// The join fit's rise along its axis per copy, nm.
    pub join_rise_nm: f64,
    /// Copy 0's centroid from the axis as the join fit places it, nm.
    pub natural_radius_nm: f64,
    /// The radius that keeps the fit's chord at this many copies ([`chord_radius_nm`]), nm.
    pub chord_radius_nm: f64,
    /// Which radius the belt was asked for.
    pub radius: BeltRadius,
    /// The belt's radius, nm.
    pub radius_nm: f64,
}

/// The copy poses of a flat belt: the motion the join fit gives from copy 0 to copy 1
/// (`poses[1]` after `poses[0]`) is a screw; the belt turns copy 0, as `poses[0]` places it,
/// `k * 360 / n` degrees about that screw's axis for copy `k`, with no rise. Each copy so
/// keeps the orientation the join gives it relative to the axis, and only the turn and the
/// rise change. Copy 0 is first moved straight out from the axis until its centroid (of
/// `pos`, the copy the start is cut from) lies at the radius `radius` names. `None` for fewer
/// than three copies, a join motion with no turn, or a copy centered on the axis.
#[must_use]
pub fn belt_poses(
    pos: &Positions,
    poses: &[(Mat3, Vec3)],
    n: usize,
    radius: BeltRadius,
) -> Option<(Vec<(Mat3, Vec3)>, Belt)> {
    use crate::solve::symmetry::{rodrigues, screw_of};
    if n < 3 || poses.len() < 2 || pos.is_empty() {
        return None;
    }
    let ((r0, t0), (r1, t1)) = (poses[0], poses[1]);
    let rt = matmul(&r1, &transpose(&r0));
    let tt = sub(t1, mat_vec(&rt, t0));
    let (phi, u, rise, c) = screw_of(&rt, tt)?;
    let g = apply(poses[0], crate::linalg::mean(&pos.rows().collect::<Vec<_>>()));
    let v = sub(g, c);
    let radial = sub(v, scale(u, dot(v, u)));
    let r_nat = norm(radial);
    if r_nat < 1e-6 {
        return None;
    }
    let r_chord = chord_radius_nm(r_nat, phi.to_degrees(), n);
    let r = match radius {
        BeltRadius::Fit => r_nat,
        BeltRadius::Chord => r_chord,
        BeltRadius::Set(r) => r,
    };
    let shift = scale(radial, r / r_nat - 1.0);
    let out = (0..n)
        .map(|k| {
            let rk = rodrigues(u, std::f64::consts::TAU * k as f64 / n as f64);
            (matmul(&rk, &r0), add(mat_vec(&rk, sub(add(t0, shift), c)), c))
        })
        .collect();
    let belt = Belt {
        join_turn_deg: phi.to_degrees(),
        join_rise_nm: rise,
        natural_radius_nm: r_nat,
        chord_radius_nm: r_chord,
        radius,
        radius_nm: r,
    };
    Some((out, belt))
}

/// Offsets the facing placement is relaxed from, nm; the run keeps the lowest final energy.
pub const FACING_OFFSETS_NM: [f64; 3] = [3.0, 4.0, 5.0];
/// The facing offset of a build the offset search did not choose for (a score), nm.
pub const FACING_OFFSET_UNSEARCHED_NM: f64 = 4.0;
/// How far each joined arm turns in the facing placement, degrees, its half moving away from
/// the other half along the line joining them.
pub const FACING_SWING_DEG: f64 = 45.0;

/// The loop a dimer joins to itself through both ways (copy 0's loop to copy 1's, and back):
/// the joins the facing placement applies to. `None` for anything else.
#[must_use]
pub fn facing_site(spec: &AssemblySpec) -> Option<&str> {
    if spec.copies != 2 || spec.lattice.is_some() || spec.joins.len() != 2 {
        return None;
    }
    let key = spec.joins[0].a.site.as_str();
    let same =
        spec.joins.iter().all(|j| j.a.site == key && j.b.site == key && j.a.copy != j.b.copy);
    let both_ways = spec.joins[0].a.copy != spec.joins[1].a.copy;
    (same && both_ways).then_some(key)
}

/// The facing placement of a dimer through loop `key`, from one copy at `pos` (nm): each half's
/// hairpin arm turned [`FACING_SWING_DEG`] about its stem base, away from the other half along
/// the line `u` joining them; then copy 1 is copy 0 turned 180 degrees about `u x n` through a
/// point `offset_nm / 2` out along `n`, where `n` is perpendicular to `u` and points from the
/// tile's center out through the loop's center. Each half then faces the other copy's
/// complementary half, `offset_nm` away, in the loop's isomer. `None` when the loop's halves
/// sit in no two separate hairpin arms.
/// A facing plan: the swung template and turns, both copies' poses, and the report's note.
type FacingPlan = (SwingPlan, Vec<(Mat3, Vec3)>, String);

fn facing_plan(
    base: &CaseInputs,
    pos: &Positions,
    key: &str,
    offset_nm: f64,
    from: &str,
) -> Option<FacingPlan> {
    use crate::model::arm_swing as sw;
    let k = base.pkf.kissing_loops.iter().find(|k| k.key == key)?;
    let l = pos.len();
    let kl_pairs: BTreeSet<(usize, usize)> = base
        .pkf
        .kissing_loops
        .iter()
        .flat_map(|k| k.pairs.iter().map(|&(a, b)| norm_pair(a, b)))
        .collect();
    let mut partner: Vec<Option<usize>> = vec![None; l];
    for &(a, b) in &base.pairs {
        if a < l && b < l && !kl_pairs.contains(&norm_pair(a, b)) {
            partner[a] = Some(b);
            partner[b] = Some(a);
        }
    }
    let f = sw::hairpin_arm(&partner, pos, k.fwd_range)?;
    let r = sw::hairpin_arm(&partner, pos, k.rev_range)?;
    if !(f.idx.end() < r.idx.start() || r.idx.end() < f.idx.start()) {
        return None;
    }
    let (t, turns, pose) = facing_geometry(pos, k.fwd_range, k.rev_range, f, r, offset_nm)?;
    let poses = vec![([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3]), pose];
    let note = format!(
        "loop {key} joins the dimer to itself both ways: the copies are placed FACING - each \
         half's hairpin arm turned {FACING_SWING_DEG:.0} deg away from the other half, copy 1 \
         turned 180 deg about the axis perpendicular to the halves' line and to the loop's \
         outward direction, each half {offset_nm:.1} nm from the other copy's complementary \
         half. Only the START is placed so, cut from the {from}, this loop in its drawn \
         isomer and the junctions as drawn; the build and its rests are the join fit's above"
    );
    let mut by_key = BTreeMap::new();
    by_key.insert(key.to_string(), turns);
    Some((SwingPlan { template: t, turns: by_key }, poses, note))
}

/// The copy with its arms turned, the turns, and copy 1's pose.
type FacingGeometry = (Positions, Vec<crate::model::arm_swing::Turn>, (Mat3, Vec3));

/// The geometry of [`facing_plan`], from one copy at `pos` (nm), its loop's two halves and
/// their hairpin arms: the arms' turns, the copy with them applied, and copy 1's pose.
fn facing_geometry(
    pos: &Positions,
    fwd: (usize, usize),
    rev: (usize, usize),
    fwd_arm: crate::model::arm_swing::Arm,
    rev_arm: crate::model::arm_swing::Arm,
    offset_nm: f64,
) -> Option<FacingGeometry> {
    use crate::model::arm_swing as sw;
    let centroid = |p: &Positions, r: (usize, usize)| {
        crate::linalg::mean(&(r.0..=r.1).map(|i| p.row(i)).collect::<Vec<_>>())
    };
    let u = unit(sub(centroid(pos, rev), centroid(pos, fwd)));
    let turns = vec![
        sw::Turn { arm: fwd_arm, toward: scale(u, -1.0), deg: FACING_SWING_DEG },
        sw::Turn { arm: rev_arm, toward: u, deg: FACING_SWING_DEG },
    ];
    let t = sw::turned(pos, &turns)?;
    let (cf, cr) = (centroid(&t, fwd), centroid(&t, rev));
    let uo = unit(sub(cr, cf));
    let c = scale(add(cf, cr), 0.5);
    let out = sub(c, crate::linalg::mean(&t.rows().collect::<Vec<_>>()));
    let n = unit(sub(out, scale(uo, dot(out, uo))));
    let w = unit(crate::linalg::cross(uo, n));
    let rot = axis_rotation(w, std::f64::consts::PI);
    let mid = add(c, scale(n, offset_nm / 2.0));
    Some((t, turns, (rot, sub(mid, mat_vec(&rot, mid)))))
}

/// What [`replicate`] built.
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyPlan {
    /// Copies instantiated.
    pub copies: usize,
    /// Nucleotides in one copy.
    pub copy_nt: usize,
    /// What the copies were cut from: the drawn tile, with any clasp turned for its other
    /// isomer named.
    pub reference: String,
    /// The joins, in declaration order.
    pub joins: Vec<JoinPlan>,
    /// Keys of loops left as the design declares them, one entry per copy instance.
    pub intra_keys: Vec<String>,
    /// How each copy was placed, in placement order.
    pub placement: Vec<PlacedCopy>,
    /// Joins the placement did not use (every cycle closes on one), measured on the SEATED
    /// arrangement before the ring step replaces the poses.
    pub closure: Vec<ClosureResidual>,
    /// Mean pair separation over the joins the placement did use, nm.
    pub placed_rung_nm: f64,
    /// Motif library entries the partner-half geometry came from, one per loop length.
    pub motif_sources: Vec<String>,
    /// What the placement and the rewrite did.
    pub notices: Vec<String>,
    /// The notice saying where the copies START (a facing dimer, a ring's belt), also in
    /// `notices`; `None` when they start as placed.
    pub start_notice: Option<String>,
    /// The belt the copies start on, when they do: the fit's radius and turn the ring-start
    /// search reads the chord start from.
    pub belt: Option<Belt>,
    /// Where the solve starts, nm, when that is not the case's own coordinates (a facing or belt
    /// start, swung arms, a clasp turned for its other isomer, a lattice); every rest is built
    /// from the drawn tile either way. `None` when the copies start as placed.
    pub start_nm: Option<Positions>,
    /// The lattice the joins were generated from, when they were; what
    /// `analysis::lattice_score` scores the relaxed structure against.
    pub lattice: Option<crate::model::lattice::Lattice>,
    /// The two halves of every join, in declaration order: what [`start_overlap`] does not
    /// count as copies passing through each other.
    pub join_halves: Vec<JoinHalves>,
    /// The notices describing where the solve starts (a lattice's start, a clearance, the start
    /// overlap), also in `notices`. A final stage's build places a start of its own that the
    /// stage does not use, so a run reports the first stage's.
    pub start_lines: Vec<String>,
    /// Keys of the joins on the plain duplex register (an inverted cap, or every synthesised
    /// join under `assembly_join_duplex`): their stems continue as one duplex, so neither the
    /// weld and flank cages nor the KL coaxial term restrain them. Also
    /// [`CaseInputs::unstacked_loops`].
    pub unstacked_loops: Vec<String>,
}

impl AssemblyPlan {
    /// Keys of the joins that cross copies — the population a report keeps separate.
    #[must_use]
    pub fn inter_copy_keys(&self) -> BTreeSet<String> {
        self.joins.iter().filter(|j| j.inter_copy).map(|j| j.key.clone()).collect()
    }
}

/// Build `spec.copies` copies of `base`, with the declared joins replacing the pseudoknots
/// they name. Copies are placed one join at a time along the join graph (`place_copies`); a
/// join reaching two placed copies is measured, on the seated arrangement.
///
/// # Errors
/// [`Error::Inconsistent`] for an undeclared pseudoknot key, halves of different lengths,
/// a length the motif library does not describe, or a missing or mismatched relaxed
/// reference.
pub fn replicate(
    base: &CaseInputs,
    spec: &AssemblySpec,
    popts: PlacementOptions<'_>,
) -> Result<(CaseInputs, AssemblyPlan)> {
    spec.check()?;
    let n = spec.copies;
    let l = base.conf.n();
    // A palindromic half-declaration becomes a joinable site: the pairing is the loop's
    // complementary CORE against the same core on the partner copy; flanks stay linkers.
    let named: std::collections::BTreeSet<&str> =
        spec.joins.iter().flat_map(|j| [j.a.site.as_str(), j.b.site.as_str()]).collect();
    let mut duplex_keys: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
    let mut synthesised: Vec<KissingLoop> = Vec::new();
    let mut site_notices: Vec<String> = Vec::new();
    if popts.palindromic_sites {
        let unpaired = crate::io::pyfurnace_pk::classify_unpaired(&base.pkf);
        for (u, (_, raw)) in unpaired.iter().zip(base.pkf.incomplete.iter()) {
            if !named.contains(u.key.as_str()) {
                continue;
            }
            // Both cases that locate a duplex are usable. A UNIQUELY PARTNERED loop's site is built
            // from ITS OWN core; which loop and copy it pairs is the join list's to say, and pairing
            // it inside one copy would fold the tile shut.
            let Some((a, b)) = u.range else { continue };
            // The REGISTER follows the arm type, from where the paired core sits in the declared loop
            // (`flanks` = unpaired nucleotides 5' and 3' of the core): a palindromic cap with its SHORTER
            // flank 5' is the INVERTED kissing loop (linker + ideal duplex + linker, coaxial stack
            // lost); a palindromic cap with the longer flank 5' and a uniquely partnered couple keep
            // the library motif for their length. `join_duplex` forces the straight register on every
            // synthesised join.
            let (core, inverted) = match u.seq_match.as_ref() {
                Some(crate::io::pyfurnace_pk::UnpairedKlMatch::SelfComplementary {
                    bp,
                    flanks,
                }) => ((a + flanks.0, a + flanks.0 + bp - 1), flanks.0 < flanks.1),
                Some(crate::io::pyfurnace_pk::UnpairedKlMatch::Unique { bp, flanks, .. }) => {
                    ((a + flanks.0, a + flanks.0 + bp - 1), false)
                }
                // The sequence decides nothing (placeholder letters, several equal partners,
                // no complement, no sequence line): the join list names the partner, so the
                // whole declared range pairs, as a declared loop of that length would.
                _ => {
                    site_notices.push(format!(
                        "joined site {:?} ({a}-{b}): its sequence names no partner, so the join \
                         list's partner pairs the whole declared range",
                        u.key
                    ));
                    ((a, b), false)
                }
            };
            synthesised.push(KissingLoop::from_ranges(
                u.key.clone(),
                core,
                core,
                raw.e.unwrap_or(0.0),
                raw.d_e.unwrap_or(0.0),
            ));
            if popts.join_duplex || inverted {
                duplex_keys.insert(u.key.clone());
            }
        }
    }
    let declared: BTreeMap<&str, &KissingLoop> = base
        .pkf
        .kissing_loops
        .iter()
        .chain(synthesised.iter())
        .map(|k| (k.key.as_str(), k))
        .collect();
    for j in &spec.joins {
        for e in [&j.a, &j.b] {
            if !declared.contains_key(e.site.as_str()) {
                let have: Vec<&str> = declared.keys().copied().collect();
                return Err(Error::Inconsistent(format!(
                    "a join names pseudoknot {:?}, which this design does not declare; it \
                     declares {have:?}",
                    e.site
                )));
            }
        }
    }

    // ── placement ────────────────────────────────────────────────────────────
    // Every copy is cut from the drawn tile. A clasp named in `clasp_isomer_other` starts with
    // its hairpins turned on the drawn tile for the other isomer: the copies are placed and
    // started from that turned tile, and built from the drawn one, so every rest is drawn.
    let isomer = crate::model::clasp::isomer_keys(popts.isomer_other);
    let (src, isomer_turns) = isomer_start(base, &isomer)?;
    let cut_from = if isomer_turns.is_empty() {
        "drawn tile".to_string()
    } else {
        let mut keys: Vec<&str> = isomer_turns.iter().map(|t| t.key.as_str()).collect();
        keys.dedup();
        format!("drawn tile with loop(s) {} turned for the other isomer", keys.join(", "))
    };
    let fam = lib::parse_declarations(popts.kl_family)?;
    let select = lib::Selection {
        context: popts.kl_context_select,
        declared: &fam,
        hih: popts.kl_hih_motif,
    };
    let grid = lib::ContextGrid::new(
        l,
        &base.pairs,
        base.pkf.kissing_loops.iter().flat_map(|k| k.pairs.iter().copied()),
        &base.strands,
    );
    let geoms = join_geometry(&spec.joins, &declared, &duplex_keys, &isomer, &grid, select)?;
    let unstacked_loops: Vec<String> =
        geoms.iter().filter(|g| g.source == "ideal duplex").map(|g| g.key.clone()).collect();
    // A join through a loop the tile closes on itself starts from swung arms: otherwise the
    // partner slot is the tile's own other half and the copies start on top of each other.
    let mut swing_notices = Vec::new();
    let swing = if spec.lattice.is_none() && n > 1 {
        swing_plan(base, &src, spec, &geoms, popts.place_all_joins, &mut swing_notices)
    } else {
        None
    };
    let place_pos = swing.as_ref().map_or_else(|| src.clone(), |s| s.template.clone());
    let mut place = place_copies(&place_pos, n, &geoms, popts.place_all_joins)?;
    place.notices.extend(swing_notices);
    // A facing dimer STARTS facing, cut from the tile the copies are placed from; the build, its
    // rests and the placement above are the join fit's as for any assembly.
    // The facing geometry seats the joined loop in its isomer itself, so its own hairpins
    // start as drawn; any other clasp named for its other isomer is turned.
    let facing = match facing_site(spec) {
        Some(key) if popts.facing => {
            let others: Vec<&str> = isomer.iter().copied().filter(|k| *k != key).collect();
            let (fsrc, fturns) = isomer_start(base, &others)?;
            let from = if fturns.is_empty() {
                "drawn tile".to_string()
            } else {
                format!("drawn tile with loop(s) {} turned for the other isomer", others.join(", "))
            };
            facing_plan(
                base,
                &fsrc,
                key,
                popts.facing_offset_nm.unwrap_or(FACING_OFFSET_UNSEARCHED_NM),
                &from,
            )
        }
        _ => None,
    };
    // A single ring of three or more copies joined alike STARTS on a flat belt about the
    // join fit's screw axis; the walk's poses stay the build's, so its rests keep the joins
    // seated. The screw is read on the copy as placed from, its joined loops open, without
    // the arm swing: the swing only keeps a walk's copies from starting on top of each other,
    // and on a belt it would turn every join away from the axis. Where that copy gives no turn
    // (its partner slot is its own other half), the swung copy the walk used.
    let belt = if popts.belt
        && spec.lattice.is_none()
        && spec.is_single_ring()
        && not_a_ring(n, false, spec.joins.iter().map(|j| (&j.a, &j.b))).is_none()
    {
        let open = swing
            .as_ref()
            .and_then(|_| place_copies(&src, n, &geoms, popts.place_all_joins).ok())
            .and_then(|p| belt_poses(&src, &p.poses, n, popts.belt_radius))
            .map(|(p, b)| (p, b, false));
        open.or_else(|| {
            belt_poses(&place_pos, &place.poses, n, popts.belt_radius)
                .map(|(p, b)| (p, b, swing.is_some()))
        })
    } else {
        None
    };
    // After the closure measurement inside the walk and before any coordinate is written. A
    // lattice starts from its own construction, never through the ring step, which would lay
    // every copy on one ring.
    if spec.lattice.is_some() && popts.expand {
        place.notices.push(
            "a lattice starts from its own construction; the ring step is for single rings \
             and was not applied"
                .to_string(),
        );
    }
    if popts.expand && belt.is_some() {
        place.notices.push(
            "the ring step (assembly_expand) was not applied: the ring starts on a belt about \
             the join fit's axis, and its rests are the join fit's"
                .to_string(),
        );
    }
    if popts.expand && belt.is_none() && spec.lattice.is_none() && spec.is_single_ring() {
        let pos_nm = place_pos.clone();
        let mut out_sites: Vec<usize> = Vec::new();
        let mut in_sites: Vec<usize> = Vec::new();
        for g in &geoms {
            if g.donor == 0 {
                out_sites.extend_from_slice(&g.fwd);
            }
            if g.receiver == 0 {
                in_sites.extend_from_slice(&g.rev);
            }
        }
        let ring = ring_placement(&pos_nm, &out_sites, &in_sites, n, 1);
        if ring.radius_nm > 0.0 {
            for (k, p) in place.poses.iter_mut().enumerate() {
                *p = ring.step(k);
            }
            let (radius, turn) = (ring.radius_nm, ring.turn_deg);
            let tile = ring.tile_turn_deg;
            place.notices.push(format!(
                "{n} copies placed on a ring of radius {radius:.3} nm about the design's own \
                 smallest principal axis; per-copy turn {turn:.3} deg, tile turn {tile:.2} deg \
                 [the angle the copy's own outgoing and incoming connectors subtend at its \
                 centroid, as built]. No join was fitted, so closure is exact BY CONSTRUCTION \
                 and the placement-time residual above is not a measurement; read closure off \
                 the relaxed structure"
            ));
        }
    }

    // ── coordinates ─────────────────────────────────────────────────────────
    // `com` is in oxDNA units and the placement is in nanometres, so a translation
    // crosses the unit conversion; the rotation does not.
    let (mut com, mut a1, mut a3) = (Vec::new(), Vec::new(), Vec::new());
    let mut start_nm: Option<Positions> = None;
    let mut start_notice: Option<String> = None;
    for k in 0..n {
        let (rot, tr) = place.poses[k];
        let tr_ox = scale(tr, 1.0 / crate::units::OXU_TO_NM);
        for i in 0..l {
            com.push(add(mat_vec(&rot, base.conf.com.row(i)), tr_ox));
            a1.push(mat_vec(&rot, base.conf.a1.row(i)));
            a3.push(mat_vec(&rot, base.conf.a3.row(i)));
        }
    }
    // A clasp turned for its other isomer starts so; the turn is rigid within each hairpin
    // and leaves the drawn tile's frame, so the copies' poses carry it unchanged.
    if !isomer_turns.is_empty() {
        let rows: Vec<Vec3> = (0..n)
            .flat_map(|k| (0..l).map(move |i| (k, i)))
            .map(|(k, i)| apply(place.poses[k], src.row(i)))
            .collect();
        start_nm = Some(Positions::from_rows(&rows));
    }
    if let Some(sw) = &swing {
        // Each copy starts with the arms of the loops IT joins turned; a copy that keeps one
        // of those loops closed keeps its arms as drawn.
        let claimed = spec.claimed();
        let mut rows = Vec::with_capacity(n * l);
        for k in 0..n {
            let turns: Vec<crate::model::arm_swing::Turn> = sw
                .turns
                .iter()
                .filter(|(site, _)| claimed.get(&k).is_some_and(|c| c.contains(site.as_str())))
                .flat_map(|(_, t)| t.iter().cloned())
                .collect();
            let t = crate::model::arm_swing::turned(&src, &turns).unwrap_or_else(|| src.clone());
            for i in 0..l {
                rows.push(apply(place.poses[k], t.row(i)));
            }
        }
        start_nm = Some(Positions::from_rows(&rows));
    }
    if let Some((poses, b, swung)) = &belt {
        // Each copy as the belt was read on: its arms turned for the loops it joins when the
        // swung copy gave the screw.
        let claimed = spec.claimed();
        let mut rows = Vec::with_capacity(n * l);
        for (k, pose) in poses.iter().enumerate().take(n) {
            let shape = match swing.as_ref().filter(|_| *swung) {
                Some(sw) => {
                    let turns: Vec<crate::model::arm_swing::Turn> = sw
                        .turns
                        .iter()
                        .filter(|(site, _)| {
                            claimed.get(&k).is_some_and(|c| c.contains(site.as_str()))
                        })
                        .flat_map(|(_, t)| t.iter().cloned())
                        .collect();
                    crate::model::arm_swing::turned(&src, &turns).unwrap_or_else(|| src.clone())
                }
                None => src.clone(),
            };
            for i in 0..l {
                rows.push(apply(*pose, shape.row(i)));
            }
        }
        start_nm = Some(Positions::from_rows(&rows));
        let arms = if *swung {
            "with its arms swung as above"
        } else {
            "with its joined loops open, the arms as that copy holds them"
        };
        let how = match b.radius {
            BeltRadius::Fit => format!(
                "the radius the join fit gives it; the radius keeping the fit's copy-to-copy \
                 chord at {n} copies is {:.2} nm",
                b.chord_radius_nm
            ),
            BeltRadius::Chord => format!(
                "the radius keeping the join fit's copy-to-copy chord at {n} copies \
                 (assembly_belt_chord); the fit's own radius is {:.2} nm",
                b.natural_radius_nm
            ),
            BeltRadius::Set(_) => {
                format!("assembly_belt_radius_nm; the join fit gives {:.2} nm", b.natural_radius_nm)
            }
        };
        let note = format!(
            "the {n} copies START on a flat belt about the join fit's screw axis (the fit turns \
             {:.1} deg and rises {:+.2} nm per copy): copy k is copy 0 turned k x {:.1} deg \
             about that axis with no rise, each copy keeping the orientation the join gives it, \
             copy 0's centroid {:.2} nm from the axis ({how}). Only the START is placed so, cut \
             from the {cut_from} {arms}; the build and its rests are the join fit's above",
            b.join_turn_deg,
            b.join_rise_nm,
            360.0 / n as f64,
            b.radius_nm,
        );
        place.notices.push(note.clone());
        start_notice = Some(note);
    }
    let facing_started = facing.as_ref().map(|(_, _, note)| note.clone());
    let mut lattice_placed: Option<(&crate::model::lattice::Lattice, Positions)> = None;
    if let Some((plan, poses, note)) = &facing {
        let mut rows = Vec::with_capacity(n * l);
        for pose in poses.iter().take(n) {
            for i in 0..l {
                rows.push(apply(*pose, plan.template.row(i)));
            }
        }
        start_nm = Some(Positions::from_rows(&rows));
        place.notices.push(note.clone());
        start_notice = Some(note.clone());
        if popts.facing_offset_nm.is_none() {
            place.notices.push(format!(
                "the facing offset was not searched for this build, so it is \
                 {FACING_OFFSET_UNSEARCHED_NM:.1} nm"
            ));
        }
    }
    if let Some(lat) = &spec.lattice {
        // The lattice's own start, built from copy 0 and the joined pairs of the first rows
        // as the placement seated them, from the template geometry the lattice names.
        let posed = |geom: &Positions, poses: &[(Mat3, Vec3)]| {
            let mut rows = Vec::with_capacity(n * l);
            for &(rot, tr) in poses.iter().take(n) {
                for i in 0..l {
                    rows.push(add(mat_vec(&rot, geom.row(i)), tr));
                }
            }
            Positions::from_rows(&rows)
        };
        // The lattice style's template: the drawn tile (or turned for an isomer), or the one copy
        // taken through the pre-relax ramps when the lattice asks for `staged`. A staged template
        // that was not solved is refused, never replaced.
        let placed =
            match lat.template {
                crate::model::lattice::Template::Drawn => posed(&src, &place.poses),
                crate::model::lattice::Template::Staged => match popts.lattice_template {
                    Some(s) if s.len() == l => {
                        let sc = reoriented(base, s);
                        let sp = place_copies(&sc.pos_nm(), n, &geoms, popts.place_all_joins)?;
                        place.notices.push(
                        "the lattice starts from its staged template: one copy taken through the \
                         pre-relax ramps before the copies are placed (template = \"staged\")"
                            .to_string(),
                    );
                        posed(&sc.pos_nm(), &sp.poses)
                    }
                    _ => return Err(Error::Inconsistent(
                        "the lattice asks for its staged template (template = \"staged\") and no \
                         staged single copy was solved, so there is nothing to start from"
                            .into(),
                    )),
                },
            };
        // Started below, once the pairing is known: the clearance search counts overlap with it.
        lattice_placed = Some((lat, placed));
    }

    // ── pairing ─────────────────────────────────────────────────────────────
    // A joined pseudoknot's own pairs go; the join's pairs come in. Every other pair is
    // replicated with the copy's offset.
    let claimed = spec.claimed();
    let mut drop: BTreeSet<(usize, usize)> = BTreeSet::new();
    for (&k, sites) in &claimed {
        for s in sites {
            for &(x, y) in &declared[s].pairs {
                drop.insert(norm_pair(x + k * l, y + k * l));
            }
        }
    }
    let mut pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    for k in 0..n {
        for &(x, y) in &base.pairs {
            let p = norm_pair(x + k * l, y + k * l);
            if !drop.contains(&p) {
                pairs.insert(p);
            }
        }
    }

    // ── kissing loops ───────────────────────────────────────────────────────
    let rename = n > 1;
    let mut kls: Vec<KissingLoop> = Vec::new();
    let mut intra_keys: Vec<String> = Vec::new();
    for k in 0..n {
        for kl in &base.pkf.kissing_loops {
            if claimed.get(&k).is_some_and(|s| s.contains(kl.key.as_str())) {
                continue;
            }
            let key = if rename { format!("{}#{k}", kl.key) } else { kl.key.clone() };
            intra_keys.push(key.clone());
            kls.push(KissingLoop::from_ranges(
                key,
                shift(kl.fwd_range, k * l),
                shift(kl.rev_range, k * l),
                kl.energy_kcal,
                kl.d_e,
            ));
        }
    }
    let mut joins: Vec<JoinPlan> = Vec::new();
    let mut join_halves: Vec<JoinHalves> = Vec::new();
    for j in &spec.joins {
        let (ka, kb) = (&declared[j.a.site.as_str()], &declared[j.b.site.as_str()]);
        let fwd = shift(ka.fwd_range, j.a.copy * l);
        let rev = shift(kb.rev_range, j.b.copy * l);
        join_halves.push(JoinHalves { fwd, rev });
        let key = format!("{}#{}->{}#{}", j.a.site, j.a.copy, j.b.site, j.b.copy);
        // The declared `a` half is the forward column whichever copy holds the lower index,
        // as the single copy's own loop lays it. A motif's two halves differ (KL120's rest
        // its loop entries 0.891 and 0.870 nm), so ordering by index would lay the motif
        // mirrored on every join whose `b` copy comes first: the ring's closing join.
        let kl = KissingLoop::from_ranges(key.clone(), fwd, rev, ka.energy_kcal, ka.d_e);
        pk::check_antiparallel(&kl)?;
        for &(x, y) in &kl.pairs {
            pairs.insert(norm_pair(x, y));
        }
        joins.push(JoinPlan {
            key,
            a: j.a.clone(),
            b: j.b.clone(),
            n_bp: kl.pairs.len(),
            inter_copy: j.a.copy != j.b.copy,
        });
        kls.push(kl);
    }

    // The dot-bracket, replicated per copy with the joined sites' brackets cleared: the format
    // cannot name a partner in another copy, and the pairing travels on the loop list above.
    let structure = base.pkf.structure.as_deref().map(|s| replicate_structure(s, &declared, spec));

    // ── the design export ───────────────────────────────────────────────────
    let export = base.export.as_ref().map(|e| replicate_export(e, n, l));

    // ── strands ─────────────────────────────────────────────────────────────
    let mut lengths: Vec<usize> = Vec::new();
    for _ in 0..n {
        lengths.extend(base.strands.lengths());
    }
    let source = if n > 1 { StrandSource::Topology } else { base.strands.source() };
    let strands = Strands::from_lengths(&lengths, source)?;

    // ── start clearance ─────────────────────────────────────────────────────
    // Copies placed through each other start in a minimum the relax may not leave: a
    // lattice's free parameter is raised, and a walk's copies are moved out, until none does.
    // A ring's starts and a facing dimer keep their own constructions.
    let pair_list: Vec<(usize, usize)> = pairs.iter().copied().collect();
    let mut start_lines: Vec<String> = Vec::new();
    if let Some((lat, placed)) = &lattice_placed {
        let count = |s: &Positions| -> usize {
            start_overlap(s, &pair_list, l, &join_halves).iter().map(|o| o.1).sum()
        };
        let (ls, clr) = crate::model::lattice::clear_start(lat, placed, &lat.joins(), count)?;
        let inflate = if lat.closed { clr.kept } else { lat.inflate };
        start_lines.push(ls.line(&crate::model::lattice::Lattice { inflate, ..(*lat).clone() }));
        start_lines.extend(clr.line(lat.closed));
        start_nm = Some(ls.pos_nm);
    } else if n > 1 && belt.is_none() && facing.is_none() && !spec.is_single_ring() {
        let walk = start_nm
            .clone()
            .unwrap_or_else(|| Positions::from_rows(&com).scaled(crate::units::OXU_TO_NM));
        if let Some((cleared, note)) =
            clear_walk(&walk, l, &place.placement, &place.poses, &pair_list, &join_halves)
        {
            start_lines.push(note);
            start_nm = Some(cleared);
        }
    }
    place.notices.extend(start_lines.iter().cloned());

    let mut notices = base.strand_notices.clone();
    notices.extend(site_notices);
    notices.extend(place.notices.iter().cloned());
    if n > 1 {
        notices.push(format!(
            "{n} copies of a {l}-nucleotide design, {} strand(s) each, cut from the {cut_from}, no \
             copy relaxed first; copy 0 keeps that geometry untransformed and every other \
             copy is fitted onto the partner half of the motif its join's loop length selects \
             ({}). {} join(s) placed a copy, {} reach two already-placed copies and are \
             measured instead",
            base.strands.len(),
            place.motif_sources.join(", "),
            place.placement.iter().filter(|p| p.from.is_some()).count(),
            place.closure.len()
        ));
    }
    if !isomer_turns.is_empty() && facing_started.is_none() {
        notices.push(format!(
            "clasp_isomer_other: {} hairpin(s) turned 180 deg about their own stems on the drawn \
             tile before the copies were placed, a rigid turn of each hairpin; the case is built \
             on the drawn tile, so every rest is the drawn one",
            isomer_turns.len()
        ));
    }
    let plan = AssemblyPlan {
        copies: n,
        copy_nt: l,
        reference: cut_from,
        joins,
        intra_keys,
        placement: place.placement,
        closure: place.closure,
        placed_rung_nm: place.placed_rung_nm,
        motif_sources: place.motif_sources,
        notices: notices.clone(),
        start_notice,
        belt: belt.as_ref().map(|(_, b, _)| *b),
        start_nm,
        lattice: spec.lattice.clone(),
        join_halves,
        start_lines,
        unstacked_loops: unstacked_loops.clone(),
    };

    let inputs = CaseInputs {
        conf: crate::io::elastic_build::Configuration {
            com: Positions::from_rows(&com),
            a1: Positions::from_rows(&a1),
            a3: Positions::from_rows(&a3),
            box_size: base.conf.box_size,
            time: base.conf.time,
        },
        pairs: pairs.into_iter().collect(),
        pkf: pk::PseudoknotFile {
            kissing_loops: kls,
            // The replicated sequence is not assembled here, so no sequence verdict is
            // offered for an assembly rather than one derived from a single copy.
            sequence: None,
            incomplete: base.pkf.incomplete.clone(),
            structure,
        },
        strands,
        strand_notices: notices,
        export,
        export_notices: base.export_notices.clone(),
        unstacked_loops,
    };
    Ok((inputs, plan))
}

/// The drawn tile, nm, with the hairpins carrying each half of every loop named in `isomer` (the
/// `clasp_isomer_other` keys) turned 180 degrees about their own stems for the other isomer, as
/// a single copy starts ([`crate::model::clasp::other_isomer_start`]); the drawn tile and no
/// turn when none is named. A rigid turn of each hairpin, on stems read from the drawn pairs
/// with every kissing loop's pairs left out.
///
/// # Errors
/// [`Error::Inconsistent`] for a key the design does not declare.
fn isomer_start(
    base: &CaseInputs,
    isomer: &[&str],
) -> Result<(Positions, Vec<crate::model::clasp::HairpinTurn>)> {
    let drawn = base.conf.pos_nm();
    if isomer.is_empty() {
        return Ok((drawn, Vec::new()));
    }
    let loops = &base.pkf.kissing_loops;
    if let Some(k) = isomer.iter().find(|k| !loops.iter().any(|l| l.key == **k)) {
        let declared: Vec<&str> = loops.iter().map(|l| l.key.as_str()).collect();
        return Err(Error::Inconsistent(format!(
            "clasp_isomer_other names loop {k:?}, which the design does not declare; its loops \
             are {declared:?}"
        )));
    }
    let kl_pairs: BTreeSet<(usize, usize)> =
        loops.iter().flat_map(|k| k.pairs.iter().map(|&(a, b)| norm_pair(a, b))).collect();
    let stem_pairs: Vec<(usize, usize)> =
        base.pairs.iter().copied().filter(|&(a, b)| !kl_pairs.contains(&norm_pair(a, b))).collect();
    let segments =
        crate::solve::rigid::helix_segments(&stem_pairs, crate::model::build::SEGMENT_MIN_BP);
    let named: Vec<&KissingLoop> =
        loops.iter().filter(|l| isomer.contains(&l.key.as_str())).collect();
    Ok(crate::model::clasp::other_isomer_start(&drawn, &segments, &named, 180.0))
}

/// The design's configuration with its sites moved onto `relaxed` (nm in, oxDNA units out);
/// `a1`/`a3` follow the per-nucleotide local rotation fit, then are re-orthonormalised.
fn reoriented(base: &CaseInputs, relaxed: &Positions) -> crate::io::elastic_build::Configuration {
    let rot = crate::analysis::report::local_rotations(
        &base.conf.pos_nm(),
        relaxed,
        &base.pairs,
        crate::io::write_config::ROTATION_WINDOW,
    );
    let inv = 1.0 / crate::units::OXU_TO_NM;
    let mut com = Vec::with_capacity(relaxed.len());
    let (mut a1, mut a3) = (Vec::with_capacity(relaxed.len()), Vec::with_capacity(relaxed.len()));
    for (i, r) in rot.iter().enumerate() {
        com.push(scale(relaxed.row(i), inv));
        let u = unit(mat_vec(r, base.conf.a1.row(i)));
        let v = mat_vec(r, base.conf.a3.row(i));
        let d = dot(v, u);
        a1.push(u);
        a3.push(unit([v[0] - d * u[0], v[1] - d * u[1], v[2] - d * u[2]]));
    }
    crate::io::elastic_build::Configuration {
        com: Positions::from_rows(&com),
        a1: Positions::from_rows(&a1),
        a3: Positions::from_rows(&a3),
        box_size: base.conf.box_size,
        time: base.conf.time,
    }
}

/// Normalise with the same `1e-12` floor the configuration writer uses.
fn unit(v: Vec3) -> Vec3 {
    let n = norm(v).max(1e-12);
    [v[0] / n, v[1] / n, v[2] / n]
}

/// One join reduced to what the placement reads. Halves are in pair-index order and BASE
/// indices (`fwd[t]` pairs `rev[t]`, the motif's `I(t)` and `J(t)`); `fwd` is the join's
/// `a` end as declared.
struct JoinGeom {
    /// The key the assembled loop carries, as [`JoinPlan::key`] spells it.
    key: String,
    /// Copy owning the donating (forward) half.
    donor: usize,
    /// Copy owning the receiving (reverse) half.
    receiver: usize,
    /// Donating-half nucleotides, base indices, pair index ascending.
    fwd: Vec<usize>,
    /// Receiving-half nucleotides, base indices, same order.
    rev: Vec<usize>,
    /// Motif rows for the donating half, in the motif's own frame, nm.
    tpl_fwd: Vec<Vec3>,
    /// Motif rows for the receiving half, in the SAME frame — this is the statement of
    /// where a partner loop sits relative to a donor loop.
    tpl_rev: Vec<Vec3>,
    /// What that motif rests a pair of this loop at, nm.
    rung_nm: f64,
    /// The library entry the rows came from.
    source: &'static str,
}

/// Resolve every join to its two halves and the motif rows that relate them.
///
/// # Errors
/// [`Error::Inconsistent`] when a join's halves differ in length, or when the motif
/// library describes no loop of that length.
fn join_geometry(
    joins: &[Join],
    declared: &BTreeMap<&str, &KissingLoop>,
    duplex_keys: &std::collections::BTreeSet<String>,
    isomer_other: &[&str],
    grid: &lib::ContextGrid,
    select: lib::Selection<'_>,
) -> Result<Vec<JoinGeom>> {
    let mut out = Vec::with_capacity(joins.len());
    let mut refused: Vec<(String, String)> = Vec::new();
    for j in joins {
        let (ka, kb) = (&declared[j.a.site.as_str()], &declared[j.b.site.as_str()]);
        let (f, r) = (ka.fwd_range, kb.rev_range);
        if span(f) != span(r) {
            return Err(Error::Inconsistent(format!(
                "join {}#{} -> {}#{} pairs a {}-nucleotide forward half with a \
                 {}-nucleotide reverse half",
                j.a.site,
                j.a.copy,
                j.b.site,
                j.b.copy,
                span(f),
                span(r)
            )));
        }
        let n_bp = span(f);
        // A PALINDROMIC site is not a kissing loop and must not be given one's geometry: swapped
        // flanks disrupt the coaxial stack, so the model is a plain duplex over the matched run
        // with the flanks left free, not the deposit's inter-stem angle.
        if duplex_keys.contains(&j.a.site) || duplex_keys.contains(&j.b.site) {
            let (ta, tb) = crate::model::helixfit::ideal_duplex(
                n_bp,
                crate::model::helixfit::HelixParams::default(),
            )?;
            let rung = {
                let (p, q) = (ta[0], tb[0]);
                ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
            };
            out.push(JoinGeom {
                key: format!("{}#{}->{}#{}", j.a.site, j.a.copy, j.b.site, j.b.copy),
                donor: j.a.copy,
                receiver: j.b.copy,
                fwd: (f.0..=f.1).collect(),
                rev: (r.0..=r.1).rev().collect(),
                tpl_fwd: ta,
                tpl_rev: tb,
                rung_nm: rung,
                source: "ideal duplex",
            });
            continue;
        }
        let key = format!("{}#{}->{}#{}", j.a.site, j.a.copy, j.b.site, j.b.copy);
        let pick = match lib::select(&key, n_bp, &grid.halves(f, r), select)? {
            Ok(p) => p,
            Err(why) => {
                refused.push((key, why));
                continue;
            }
        };
        // The register template is the entry's two halves in one frame, `2 * n_bp_motif`
        // rows, half I then half J. A loop shorter than the entry keeps the leading
        // pairs of each half, which is the truncation the cage itself uses. A join declared
        // on the A-form family has its own length's duplex.
        let (tpl, rung_nm, source) = match pick.entry {
            Some(e) => ((e.register_template)(), (e.rung_nm)(), e.source),
            None => {
                let r = crate::model::duplex_join::aform_refs(n_bp)?;
                (r.register_template, r.rung_nm, r.source)
            }
        };
        let m = tpl.len() / 2;
        let tpl_fwd: Vec<Vec3> = tpl[..n_bp].to_vec();
        let mut tpl_rev: Vec<Vec3> = tpl[m..m + n_bp].to_vec();
        // A join through a clasp closing in its other isomer: the partner half sits half a turn
        // round the loop duplex from where the motif puts it.
        if isomer_other.contains(&j.a.site.as_str()) || isomer_other.contains(&j.b.site.as_str()) {
            tpl_rev = crate::model::clasp::half_turn(&tpl_fwd, &tpl_rev);
        }
        out.push(JoinGeom {
            key,
            donor: j.a.copy,
            receiver: j.b.copy,
            fwd: (f.0..=f.1).collect(),
            rev: (r.0..=r.1).rev().collect(),
            tpl_fwd,
            tpl_rev,
            rung_nm,
            source,
        });
    }
    if !refused.is_empty() {
        return Err(lib::refusal(&refused, select.hih));
    }
    Ok(out)
}

/// The swung-arm start chosen for the joins through loops the tile closes on itself.
struct SwingPlan {
    /// The copy geometry with every such loop's arms turned, nm; what the copies are placed from.
    template: Positions,
    /// Each such loop's two arm turns, by site key.
    turns: BTreeMap<String, Vec<crate::model::arm_swing::Turn>>,
}

/// Choose the swung-arm start, or `None` when no join goes through a loop drawn closed on the
/// tile or the arms as drawn start clearest. The drawn arms and every candidate direction are
/// placed with the same walk as the build and scored by the contacts they start with (between
/// copies, and between an arm and its own tile); the fewest wins, the placement fit breaking
/// ties, the listed order breaking the rest.
fn swing_plan(
    base: &CaseInputs,
    pos: &Positions,
    spec: &AssemblySpec,
    geoms: &[JoinGeom],
    all_joins: bool,
    notices: &mut Vec<String>,
) -> Option<SwingPlan> {
    use crate::model::arm_swing as sw;
    let n = spec.copies;
    let l = pos.len();
    let joined_across = |key: &str| {
        spec.joins.iter().any(|j| j.a.copy != j.b.copy && (j.a.site == key || j.b.site == key))
    };
    // A loop the tile closes on itself, by the `"drawn"` loop-role rule's measure: drawn within
    // `OPEN_LOOP_NM`, whether drawn closed or a clasp the relax pulls shut. A geometric test of
    // where the copies START, so it does not follow the role in force. In a relaxed
    // reference the joined loop was left unrestrained, so its halves may have drifted while the
    // copies would still start on top of each other.
    let sites: Vec<&KissingLoop> = base
        .pkf
        .kissing_loops
        .iter()
        .filter(|k| {
            joined_across(&k.key)
                && crate::model::loop_roles::drawn_separation_nm(base, k)
                    <= crate::model::loop_roles::OPEN_LOOP_NM
        })
        .collect();
    if sites.is_empty() {
        return None;
    }
    let kl_pairs: BTreeSet<(usize, usize)> = base
        .pkf
        .kissing_loops
        .iter()
        .flat_map(|k| k.pairs.iter().map(|&(a, b)| norm_pair(a, b)))
        .collect();
    let mut partner: Vec<Option<usize>> = vec![None; l];
    for &(a, b) in &base.pairs {
        if a < l && b < l && !kl_pairs.contains(&norm_pair(a, b)) {
            partner[a] = Some(b);
            partner[b] = Some(a);
        }
    }
    let mut arms: BTreeMap<String, Vec<sw::Arm>> = BTreeMap::new();
    for k in &sites {
        let (fa, ra) = (
            sw::hairpin_arm(&partner, pos, k.fwd_range),
            sw::hairpin_arm(&partner, pos, k.rev_range),
        );
        match (fa, ra) {
            (Some(f), Some(r)) if f.idx.end() < r.idx.start() || r.idx.end() < f.idx.start() => {
                arms.insert(k.key.clone(), vec![f, r]);
            }
            _ => notices.push(format!(
                "loop {} closes on the tile and is joined across copies, but its halves sit in \
                 no two separate hairpin arms, so its copies start as the join fits them",
                k.key
            )),
        }
    }
    let first = sites.iter().find(|k| arms.contains_key(&k.key))?;
    let centroid = |r: (usize, usize)| {
        crate::linalg::mean(&(r.0..=r.1).map(|i| pos.row(i)).collect::<Vec<_>>())
    };
    let u = unit(sub(centroid(first.rev_range), centroid(first.fwd_range)));
    let rows: Vec<Vec3> = pos.rows().collect();
    let normal = smallest_principal_axis(&rows);
    let all: Vec<sw::Arm> = arms.values().flatten().cloned().collect();
    let in_arm = |i: usize| all.iter().any(|a| a.idx.contains(&i));
    let own_tile = |i: usize, j: usize| !(in_arm(i) ^ in_arm(j)) || i.abs_diff(j) <= 2;
    let drawn_contacts = sw::contacts(pos, l, own_tile);
    let mut scored: Vec<(&str, Vec3, usize, f64, Positions)> = Vec::new();
    // "as drawn" competes too: when the drawn arms already start clear, nothing is turned.
    let options =
        std::iter::once(("as drawn", [0.0; 3])).chain(sw::candidate_directions(u, normal));
    for (label, w) in options {
        let t = if label == "as drawn" { Some(pos.clone()) } else { sw::swung(pos, &all, w) };
        let Some(t) = t else { continue };
        let Ok(p) = place_copies(&t, n, geoms, all_joins) else { continue };
        let mut posed = Vec::with_capacity(n * l);
        for &pose in &p.poses {
            posed.extend((0..l).map(|i| apply(pose, t.row(i))));
        }
        let c = sw::contacts(&Positions::from_rows(&posed), l, own_tile)
            .saturating_sub(n * drawn_contacts);
        let fit = p.placement.iter().map(|q| q.fit_nm).fold(0.0_f64, f64::max);
        scored.push((label, w, c, fit, t));
    }
    let best = (0..scored.len()).min_by(|&a, &b| {
        (scored[a].2, scored[a].3).partial_cmp(&(scored[b].2, scored[b].3)).expect("finite")
    })?;
    let (label, w, c, fit) = (scored[best].0, scored[best].1, scored[best].2, scored[best].3);
    let others: Vec<String> = scored
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != best)
        .map(|(_, s)| s.2.to_string())
        .collect();
    let keys: Vec<&str> = arms.keys().map(String::as_str).collect();
    if label == "as drawn" {
        notices.push(format!(
            "loop(s) {} close on the tile and are joined across copies; the copies start with \
             the arms as drawn, which start with the fewest contacts ({c}; swung directions \
             start with {})",
            keys.join(", "),
            others.join(", ")
        ));
        return None;
    }
    notices.push(format!(
        "loop(s) {} close on the tile and are joined across copies: each half's hairpin arm \
         was turned 90 deg about its stem base, toward {label} (starting contacts {c}, fit \
         {fit:.3} nm; the other directions start with {}), before the copies were placed. \
         Only the start moves: the rests are drawn, so the relax sets the angle",
        keys.join(", "),
        others.join(", ")
    ));
    let template = scored.swap_remove(best).4;
    let turns = arms
        .iter()
        .map(|(k, v)| {
            (
                k.clone(),
                v.iter().map(|a| sw::Turn { arm: a.clone(), toward: w, deg: 90.0 }).collect(),
            )
        })
        .collect();
    Some(SwingPlan { template, turns })
}

/// Where every copy sits, and what the construction measured on the way.
struct Placement {
    poses: Vec<(Mat3, Vec3)>,
    placement: Vec<PlacedCopy>,
    closure: Vec<ClosureResidual>,
    placed_rung_nm: f64,
    motif_sources: Vec<String>,
    notices: Vec<String>,
}

/// Place the copies by walking the join graph, one step at a time.
///
/// Copy 0 keeps the design's coordinates. Each step takes the first join with exactly one end
/// placed and fits the receiving copy's loop onto the motif half superposed on the donating
/// loop. Without `all_joins`, further joins to that copy enter the fit only while within the
/// motif's rung separation; with it, every join to a placed copy is fitted together. Joins
/// between two placed copies are measured (the closure); an unreached component is offset clear.
fn place_copies(
    pos: &Positions,
    copies: usize,
    geoms: &[JoinGeom],
    all_joins: bool,
) -> Result<Placement> {
    const IDENTITY: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut poses: Vec<Option<(Mat3, Vec3)>> = vec![None; copies];
    let mut placement: Vec<PlacedCopy> = Vec::new();
    let mut notices: Vec<String> = Vec::new();
    let mut used = vec![false; geoms.len()];
    let extent = bbox_extent(pos);
    let mut components = 0usize;
    // A component root: copy 0 first, then the lowest copy still unplaced.
    while let Some(root) = (0..copies).find(|&k| poses[k].is_none()) {
        let offset = scale([1.0, 0.0, 0.0], (components as f64) * (extent[0] + CLEARANCE_NM));
        poses[root] = Some((IDENTITY, offset));
        placement.push(PlacedCopy {
            copy: root,
            from: None,
            joins: Vec::new(),
            fit_nm: 0.0,
            turn_deg: 0.0,
            rise_nm: 0.0,
        });
        if components > 0 {
            notices.push(format!(
                "copy {root} is reached by no join from copy 0; it and its own component are \
                 offset {:.3} nm clear of the copies already placed, which is a separation \
                 and not a join",
                offset[0]
            ));
        }
        components += 1;
        // Grow the component: the first join in declaration order with one end placed.
        while let Some(g) = geoms
            .iter()
            .enumerate()
            .find(|(i, g)| !used[*i] && (poses[g.donor].is_some() != poses[g.receiver].is_some()))
        {
            let (from, to) = if poses[g.1.donor].is_some() {
                (g.1.donor, g.1.receiver)
            } else {
                (g.1.receiver, g.1.donor)
            };
            let anchor = poses[from].expect("the anchor is placed");
            // `all_joins` (assembly_place_all_joins): the new copy is fitted to its joins with
            // EVERY placed copy, and the one-rung agreement gate below is lifted.
            let (multi, admit) = (all_joins, all_joins);
            let candidates: Vec<usize> = (0..geoms.len())
                .filter(|&i| {
                    let (d, r) = (geoms[i].donor, geoms[i].receiver);
                    !used[i]
                        && (d == from && r == to
                            || d == to && r == from
                            || multi
                                && (d == to && r != to && poses[r].is_some()
                                    || r == to && d != to && poses[d].is_some()))
                })
                .collect();
            let (mut group, mut src, mut dst) = (Vec::new(), Vec::new(), Vec::new());
            let (mut rot, mut tr) = (IDENTITY, [0.0; 3]);
            for i in candidates {
                let placed_end =
                    if geoms[i].donor != to { geoms[i].donor } else { geoms[i].receiver };
                let (s, d) = slot(pos, &geoms[i], placed_end, poses[placed_end].expect("placed"));
                let (try_src, try_dst): (Vec<Vec3>, Vec<Vec3>) = (
                    src.iter().copied().chain(s).collect(),
                    dst.iter().copied().chain(d).collect(),
                );
                let (r, t) = rigid_align(&try_src, &try_dst);
                let res = rmsd(&try_src, &try_dst, &r, t);
                // A join enters the fit only while the fit stays within the motif's own rung separation;
                // past that it is measured instead.
                if !group.is_empty() && res >= geoms[i].rung_nm && !admit {
                    continue;
                }
                group.push(i);
                src = try_src;
                dst = try_dst;
                rot = r;
                tr = t;
            }
            for &i in &group {
                used[i] = true;
            }
            poses[to] = Some((rot, tr));
            let (turn_deg, rise_nm) = screw(anchor, (rot, tr));
            placement.push(PlacedCopy {
                copy: to,
                from: Some(from),
                joins: group.iter().map(|&i| geoms[i].key.clone()).collect(),
                fit_nm: rmsd(&src, &dst, &rot, tr),
                turn_deg,
                rise_nm,
            });
        }
    }
    let poses: Vec<(Mat3, Vec3)> =
        poses.into_iter().map(|p| p.expect("every copy placed")).collect();

    // Everything the construction did not use is measured against it.
    let rung = |g: &JoinGeom| -> Vec<f64> {
        let (a, b) = (poses[g.donor], poses[g.receiver]);
        g.fwd
            .iter()
            .zip(&g.rev)
            .map(|(&i, &j)| norm(sub(apply(a, pos.row(i)), apply(b, pos.row(j)))))
            .collect()
    };
    let placed: Vec<f64> =
        geoms.iter().enumerate().filter(|(i, _)| used[*i]).flat_map(|(_, g)| rung(g)).collect();
    let placed_rung_nm =
        if placed.is_empty() { f64::NAN } else { placed.iter().sum::<f64>() / placed.len() as f64 };
    let mut closure = Vec::new();
    for (i, g) in geoms.iter().enumerate() {
        if used[i] {
            continue;
        }
        let anchor = poses[g.donor];
        let (src, dst) = slot(pos, g, g.donor, anchor);
        let here: Vec<Vec3> = src.iter().map(|&p| apply(poses[g.receiver], p)).collect();
        let (rot, tr) = rigid_align(&here, &dst);
        let rungs = rung(g);
        closure.push(ClosureResidual {
            key: g.key.clone(),
            turn_deg: turn_of(&rot),
            rmsd_nm: rmsd(&here, &dst, &rot, tr),
            mean_rung_nm: rungs.iter().sum::<f64>() / rungs.len() as f64,
            worst_rung_nm: rungs.iter().copied().fold(0.0_f64, f64::max),
            target_rung_nm: g.rung_nm,
        });
    }
    let mut motif_sources: BTreeSet<String> = BTreeSet::new();
    for g in geoms {
        motif_sources.insert(format!("{} for {} bp", g.source, g.fwd.len()));
    }
    Ok(Placement {
        poses,
        placement,
        closure,
        placed_rung_nm,
        motif_sources: motif_sources.into_iter().collect(),
        notices,
    })
}

/// Gap left between the bounding boxes of two components no join connects, nm.
const CLEARANCE_NM: f64 = 2.0;

/// The direction a point cloud varies least in - the plane normal of a planar tile.
fn smallest_principal_axis(rows: &[Vec3]) -> Vec3 {
    let (axes, _) = crate::linalg::svd_right_centred(rows);
    axes[2]
}

/// A rotation of `phi` radians about `n`, by Rodrigues.
fn axis_rotation(n: Vec3, phi: f64) -> Mat3 {
    let (sn, cs) = (phi.sin(), phi.cos());
    let k = 1.0 - cs;
    [
        [cs + n[0] * n[0] * k, n[0] * n[1] * k - n[2] * sn, n[0] * n[2] * k + n[1] * sn],
        [n[1] * n[0] * k + n[2] * sn, cs + n[1] * n[1] * k, n[1] * n[2] * k - n[0] * sn],
        [n[2] * n[0] * k - n[1] * sn, n[2] * n[1] * k + n[0] * sn, cs + n[2] * n[2] * k],
    ]
}

/// The ring a cyclic assembly is laid out on.
struct RingPose {
    axis: Vec3,
    centre: Vec3,
    turn_deg: f64,
    tile_turn_deg: f64,
    radius_nm: f64,
}

impl RingPose {
    /// The pose of copy `k`: a turn of `k * turn_deg` about the ring axis through
    /// `centre`. Copy 0 is the identity, so it keeps the design's own coordinates.
    fn step(&self, k: usize) -> (Mat3, Vec3) {
        let rot = axis_rotation(self.axis, (k as f64) * self.turn_deg.to_radians());
        (rot, sub(self.centre, mat_vec(&rot, self.centre)))
    }
}

/// Lay `copies` out on a ring from the DESIGN'S OWN geometry, with no join fitting: one
/// rotation applied `k` times about the design's smallest principal axis, the center on the
/// perpendicular bisector of the two connector centroids at `len/(2 tan(phi/2))`, on the side a
/// POSITIVE turn carries incoming onto outgoing. Closure is exact by construction, so read it
/// off the RELAXED structure.
fn ring_placement(
    pos: &Positions,
    out_sites: &[usize],
    in_sites: &[usize],
    copies: usize,
    step: usize,
) -> RingPose {
    let rows: Vec<Vec3> = pos.rows().collect();
    let turn_deg = 360.0 / copies as f64;
    let centroid = crate::linalg::mean(&rows);
    let axis = smallest_principal_axis(&rows);
    let site = |ix: &[usize]| -> Vec3 {
        let r: Vec<Vec3> = ix.iter().map(|&i| pos.row(i)).collect();
        crate::linalg::mean(&r)
    };
    // THREE copies minimum. A two-copy reciprocal pair is not a ring - its 180 deg turn
    // about a mid-plane axis is not what its two joins describe - and the join walk
    // already seats it correctly, so it is left alone.
    if copies < 3 || out_sites.is_empty() || in_sites.is_empty() {
        return RingPose {
            axis,
            centre: centroid,
            turn_deg,
            tile_turn_deg: f64::NAN,
            radius_nm: 0.0,
        };
    }
    let (p_out, p_in) = (site(out_sites), site(in_sites));
    // The angle the two connectors subtend at the copy's own centroid: the turn the
    // design already carries, before any join bends.
    let tile_turn_deg = {
        let (a, b) = (sub(p_out, centroid), sub(p_in, centroid));
        (dot(a, b) / (norm(a) * norm(b))).clamp(-1.0, 1.0).acos().to_degrees()
    };
    let phi = (step as f64) * turn_deg.to_radians();
    let project = |p: Vec3| sub(p, scale(axis, dot(sub(p, centroid), axis)));
    let (q_out, q_in) = (project(p_out), project(p_in));
    let d = sub(q_out, q_in);
    let len = norm(d);
    let mid = scale(add(q_out, q_in), 0.5);
    let half = 0.5 * phi;
    let centre = if len < 1e-9 || half.sin().abs() < 1e-9 {
        centroid
    } else {
        match crate::linalg::normalized(crate::linalg::cross(axis, d), 1e-12) {
            // The two connectors lie along the axis: no in-plane separation to turn
            // about, so the design's own centroid is the only non-degenerate choice.
            None => centroid,
            Some(n_hat) => {
                let h = 0.5 * len / half.tan();
                let cand = [add(mid, scale(n_hat, h)), add(mid, scale(n_hat, -h))];
                let err = |c: Vec3| {
                    let r = axis_rotation(axis, phi);
                    norm(sub(add(mat_vec(&r, sub(q_in, c)), c), q_out))
                };
                if err(cand[0]) <= err(cand[1]) {
                    cand[0]
                } else {
                    cand[1]
                }
            }
        }
    };
    let radius_nm = norm(sub(q_out, centre));
    RingPose { axis, centre, turn_deg, tile_turn_deg, radius_nm }
}

/// The half `anchor_copy` does not own, and where the motif puts it: `(source, target)`,
/// the moving copy's own loop sites and the motif's other half superposed on the anchored
/// loop. A rigid fit of one onto the other is the placement.
fn slot(
    pos: &Positions,
    g: &JoinGeom,
    anchor_copy: usize,
    anchor: (Mat3, Vec3),
) -> (Vec<Vec3>, Vec<Vec3>) {
    let donating = anchor_copy == g.donor;
    let (here, there) = if donating { (&g.fwd, &g.rev) } else { (&g.rev, &g.fwd) };
    let (tpl_here, tpl_there) =
        if donating { (&g.tpl_fwd, &g.tpl_rev) } else { (&g.tpl_rev, &g.tpl_fwd) };
    let world: Vec<Vec3> = here.iter().map(|&i| apply(anchor, pos.row(i))).collect();
    let (rot, tr) = rigid_align(tpl_here, &world);
    let target: Vec<Vec3> = tpl_there.iter().map(|&p| add(mat_vec(&rot, p), tr)).collect();
    (there.iter().map(|&i| pos.row(i)).collect(), target)
}

/// `pose` applied to a point.
fn apply(pose: (Mat3, Vec3), p: Vec3) -> Vec3 {
    add(mat_vec(&pose.0, p), pose.1)
}

/// Rotation angle of a rotation matrix, degrees.
fn turn_of(r: &Mat3) -> f64 {
    (0.5 * (r[0][0] + r[1][1] + r[2][2] - 1.0)).clamp(-1.0, 1.0).acos().to_degrees()
}

/// Turn and rise of the transform carrying pose `a` onto pose `b`; the rise is the translation
/// along the rotation's own axis (the screw pitch), zero for a planar placement.
fn screw(a: (Mat3, Vec3), b: (Mat3, Vec3)) -> (f64, f64) {
    let rel = matmul(&b.0, &transpose(&a.0));
    let tr = sub(b.1, mat_vec(&rel, a.1));
    let rise = rotation_axis(&rel).map_or(0.0, |u| dot(u, tr));
    (turn_of(&rel), rise)
}

/// RMS distance from `src` mapped by `(rot, tr)` to `dst`.
fn rmsd(src: &[Vec3], dst: &[Vec3], rot: &Mat3, tr: Vec3) -> f64 {
    if src.is_empty() {
        return f64::NAN;
    }
    let s: f64 = src
        .iter()
        .zip(dst)
        .map(|(&p, &q)| {
            let d = sub(add(mat_vec(rot, p), tr), q);
            dot(d, d)
        })
        .sum();
    (s / src.len() as f64).sqrt()
}

/// Side lengths of the axis-aligned bounding box of a point cloud, nm.
fn bbox_extent(pos: &Positions) -> Vec3 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pos.rows() {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]]
}

fn norm_pair(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn shift(r: (usize, usize), by: usize) -> (usize, usize) {
    (r.0 + by, r.1 + by)
}

fn span(r: (usize, usize)) -> usize {
    r.1 + 1 - r.0
}

/// The dot-bracket of the assembly: one copy per strand, with the claimed sites cleared.
fn replicate_structure(
    s: &str,
    declared: &BTreeMap<&str, &KissingLoop>,
    spec: &AssemblySpec,
) -> String {
    let base: Vec<char> = s.chars().filter(|&c| c != '&').collect();
    let sep: Vec<usize> = {
        let mut v = Vec::new();
        let mut n = 0usize;
        for c in s.chars() {
            if c == '&' {
                v.push(n);
            } else {
                n += 1;
            }
        }
        v
    };
    let claimed = spec.claimed();
    let mut out = String::new();
    for k in 0..spec.copies {
        if k > 0 {
            out.push('&');
        }
        let mut copy = base.clone();
        for site in claimed.get(&k).into_iter().flatten() {
            let Some(kl) = declared.get(site) else { continue };
            for r in [kl.fwd_range, kl.rev_range] {
                for i in r.0..=r.1.min(copy.len().saturating_sub(1)) {
                    copy[i] = '.';
                }
            }
        }
        for (i, c) in copy.iter().enumerate() {
            if sep.contains(&i) && i > 0 {
                out.push('&');
            }
            out.push(*c);
        }
    }
    out
}

/// The design export with every cell's sites moved into each copy's index range; site
/// coordinates are internal distances and travel unchanged, the row label is offset.
fn replicate_export(
    e: &crate::io::pyfurnace_json::Export,
    copies: usize,
    copy_nt: usize,
) -> crate::io::pyfurnace_json::Export {
    let row_span = e.cells.iter().map(|c| c.row).max().unwrap_or(0) + 1;
    let mut cells = Vec::with_capacity(e.cells.len() * copies);
    for k in 0..copies {
        for c in &e.cells {
            let mut c2 = c.clone();
            c2.row += k * row_span;
            c2.sites = c.sites.iter().map(|&s| s + k * copy_nt).collect();
            cells.push(c2);
        }
    }
    crate::io::pyfurnace_json::Export {
        version: e.version.clone(),
        cells,
        n_carried: e.n_carried * copies,
        n_nt: e.n_nt * copies,
        n_sequence_verified: e.n_sequence_verified * copies,
        n_sequence_failed: e.n_sequence_failed * copies,
        // Seated on the tile before it was copied.
        seats: Vec::new(),
    }
}

/// The joins of an alternating 2-fold strip of `copies` copies: copy `k` joins copy `k + 1`
/// through `sites[k % sites.len()]` both ways (`k`'s forward half to `k + 1`'s reverse half of
/// that loop, and `k + 1`'s forward half to `k`'s), the partner on the other copy being
/// `partners[site]` when named. Each step's two joins are a 2-fold interface, and successive
/// steps use different sites, so the strip runs on where a head-to-tail chain would fold back
/// onto itself.
#[must_use]
pub fn strip_joins(
    copies: usize,
    sites: &[String],
    partners: &BTreeMap<String, String>,
) -> Vec<Join> {
    if sites.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(2 * copies.saturating_sub(1));
    for k in 0..copies.saturating_sub(1) {
        let s = &sites[k % sites.len()];
        let p = partners.get(s).unwrap_or(s);
        out.push(Join {
            a: JoinSite { copy: k, site: s.clone() },
            b: JoinSite { copy: k + 1, site: p.clone() },
        });
        out.push(Join {
            a: JoinSite { copy: k + 1, site: s.clone() },
            b: JoinSite { copy: k, site: p.clone() },
        });
    }
    out
}

/// Nucleotides either side of a joined half that belong to the join, as the kissing-loop
/// motifs' flanks do: a seated seven-pair loop has a flank 0.52-0.58 nm from its partner's half.
pub const JOIN_CONTACT_FLANK_NT: usize = 2;

/// The two halves one join pairs, assembled indices, inclusive: `fwd` in its `a` copy, `rev`
/// in its `b` copy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JoinHalves {
    pub fwd: (usize, usize),
    pub rev: (usize, usize),
}

impl JoinHalves {
    /// Whether `i` and `j` are the join's own contact: one in each half, the halves widened by
    /// [`JOIN_CONTACT_FLANK_NT`].
    #[must_use]
    pub fn owns(&self, i: usize, j: usize) -> bool {
        let within = |r: (usize, usize), x: usize| {
            x + JOIN_CONTACT_FLANK_NT >= r.0 && x <= r.1 + JOIN_CONTACT_FLANK_NT
        };
        (within(self.fwd, i) && within(self.rev, j)) || (within(self.fwd, j) && within(self.rev, i))
    }
}

/// Every pair of nucleotides of different copies closer than the report's clash distance at
/// `start`, as `(i, j)`, `i < j`. Base pairs (joins formed at the start) and a join's own
/// contacts ([`JoinHalves::owns`]) are not counted.
fn overlap_contacts(
    start: &Positions,
    pairs: &[(usize, usize)],
    copy_nt: usize,
    halves: &[JoinHalves],
) -> Vec<(usize, usize)> {
    crate::analysis::report::clashes(start, pairs)
        .into_iter()
        .filter(|c| c.i / copy_nt != c.j / copy_nt)
        .filter(|c| !halves.iter().any(|h| h.owns(c.i, c.j)))
        .map(|c| (c.i, c.j))
        .collect()
}

/// Nucleotide pairs of different copies closer than the report's clash distance at `start`,
/// counted per copy pair: `((copy a, copy b), n)`, `a < b`, most first. Base pairs (joins
/// formed at the start) and the joins' own contacts (`halves`, [`JoinHalves::owns`]) are not
/// counted.
#[must_use]
pub fn start_overlap(
    start: &Positions,
    pairs: &[(usize, usize)],
    copy_nt: usize,
    halves: &[JoinHalves],
) -> Vec<((usize, usize), usize)> {
    let mut by: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (i, j) in overlap_contacts(start, pairs, copy_nt, halves) {
        let (a, b) = (i / copy_nt, j / copy_nt);
        *by.entry((a.min(b), a.max(b))).or_default() += 1;
    }
    let mut out: Vec<((usize, usize), usize)> = by.into_iter().collect();
    out.sort_by(|x, y| y.1.cmp(&x.1).then(x.0.cmp(&y.0)));
    out
}

/// Step of a walk start's clearance, nm.
pub const WALK_CLEAR_STEP_NM: f64 = 0.25;

/// Furthest a walk start's clearance moves one copy, nm.
pub const WALK_CLEAR_MAX_NM: f64 = 20.0;

/// The walk's start with every copy that passes through a copy placed before it moved straight
/// out, and the report's notice; `None` when nothing overlaps or nothing could be moved.
///
/// Copies are taken in placement order, each against the copies placed before it. One that
/// overlaps is translated, with every copy placed from it, along the screw axis of its pose on
/// the copy it was fitted to (along the line between their centroids where that pose turns
/// less than a degree), on the side away from the sites it overlaps, by the least multiple of
/// [`WALK_CLEAR_STEP_NM`] up to [`WALK_CLEAR_MAX_NM`] that clears it, or the fewest pairs when
/// none does. Orientations are kept: the moved copy's joins to earlier copies start open and
/// every join among the moved copies stays seated.
fn clear_walk(
    start: &Positions,
    l: usize,
    placement: &[PlacedCopy],
    poses: &[(Mat3, Vec3)],
    pairs: &[(usize, usize)],
    halves: &[JoinHalves],
) -> Option<(Positions, String)> {
    let total =
        |s: &Positions| -> usize { start_overlap(s, pairs, l, halves).iter().map(|o| o.1).sum() };
    let before = total(start);
    if before == 0 {
        return None;
    }
    let n = poses.len();
    let mut rows: Vec<Vec3> = (0..start.len()).map(|i| start.row(i)).collect();
    let mut children: Vec<Vec<usize>> = vec![Vec::new(); n];
    for p in placement {
        if let Some(f) = p.from {
            children[f].push(p.copy);
        }
    }
    let centroid = |rows: &[Vec3], sites: &mut dyn Iterator<Item = usize>| -> Vec3 {
        let (mut c, mut m) = ([0.0; 3], 0usize);
        for i in sites {
            c = add(c, rows[i]);
            m += 1;
        }
        scale(c, 1.0 / m.max(1) as f64)
    };
    // Sites of copy `c` against sites of copies flagged in `earlier`, as `(in c, in earlier)`.
    let hits = |rows: &[Vec3], c: usize, earlier: &[bool]| -> Vec<(usize, usize)> {
        overlap_contacts(&Positions::from_rows(rows), pairs, l, halves)
            .into_iter()
            .filter_map(|(i, j)| {
                let (a, b) = (i / l, j / l);
                if a == c && earlier[b] {
                    Some((i, j))
                } else if b == c && earlier[a] {
                    Some((j, i))
                } else {
                    None
                }
            })
            .collect()
    };
    let mut earlier = vec![false; n];
    // (copy, nm moved, pairs before, pairs left)
    let mut moved: Vec<(usize, f64, usize, usize)> = Vec::new();
    for p in placement {
        let c = p.copy;
        let h0 = hits(&rows, c, &earlier);
        if !h0.is_empty() {
            let mine = centroid(&rows, &mut (c * l..(c + 1) * l));
            let theirs = centroid(&rows, &mut h0.iter().map(|&(_, j)| j));
            let away = sub(mine, theirs);
            let axis = p.from.and_then(|f| {
                let rel = matmul(&poses[c].0, &transpose(&poses[f].0));
                let along = unit(sub(mine, centroid(&rows, &mut (f * l..(f + 1) * l))));
                if turn_of(&rel) < 1.0 {
                    Some(along)
                } else {
                    rotation_axis(&rel).or(Some(along))
                }
            });
            let u = axis.unwrap_or_else(|| unit(away));
            let u = if dot(u, away) < 0.0 { scale(u, -1.0) } else { u };
            let mut group = vec![c];
            let mut k = 0;
            while k < group.len() {
                group.extend(children[group[k]].iter().copied());
                k += 1;
            }
            let shifted = |t: f64| -> Vec<Vec3> {
                let d = scale(u, t);
                let mut out = rows.clone();
                for &g in &group {
                    for r in &mut out[g * l..(g + 1) * l] {
                        *r = add(*r, d);
                    }
                }
                out
            };
            let (mut best_t, mut fewest) = (0.0, h0.len());
            let steps = (WALK_CLEAR_MAX_NM / WALK_CLEAR_STEP_NM).round() as usize;
            for s in 1..=steps {
                let t = s as f64 * WALK_CLEAR_STEP_NM;
                let o = hits(&shifted(t), c, &earlier).len();
                if o < fewest {
                    (best_t, fewest) = (t, o);
                }
                if o == 0 {
                    break;
                }
            }
            if best_t > 0.0 {
                rows = shifted(best_t);
            }
            moved.push((c, best_t, h0.len(), fewest));
        }
        earlier[c] = true;
    }
    if moved.iter().all(|m| m.1 == 0.0) {
        return None;
    }
    let out = Positions::from_rows(&rows);
    let after = total(&out);
    let mut each: Vec<String> = moved
        .iter()
        .take(6)
        .map(|&(c, t, h, left)| {
            if left == 0 {
                format!("copy {c} by {t:.2} nm ({h} pairs)")
            } else {
                format!("copy {c} by {t:.2} nm ({h} pairs, {left} left)")
            }
        })
        .collect();
    if moved.len() > 6 {
        each.push("...".into());
    }
    Some((
        out,
        format!(
            "start clearance: {} copy(ies) placed through a copy before them in the walk start \
             moved straight out along the screw axis of their pose on the copy they were fitted \
             to, each carrying the copies placed from it: {}; start overlap {before} -> {after} \
             pair(s). Orientations, the build and its rests are the join fit's, so each moved \
             copy's joins to earlier copies start open",
            moved.len(),
            each.join(", ")
        ),
    ))
}

/// The notice [`start_overlap`] gives: none, or the count and the worst copy pairs.
#[must_use]
pub fn start_overlap_line(
    start: &Positions,
    pairs: &[(usize, usize)],
    copy_nt: usize,
    halves: &[JoinHalves],
) -> String {
    let o = start_overlap(start, pairs, copy_nt, halves);
    let n: usize = o.iter().map(|(_, k)| k).sum();
    if n == 0 {
        return format!(
            "start overlap: none (no nucleotide within {:.2} nm of another copy's)",
            crate::analysis::report::CLASH_CUTOFF_NM
        );
    }
    let worst: Vec<String> =
        o.iter().take(4).map(|((a, b), k)| format!("copies {a}-{b}: {k}")).collect();
    format!(
        "start overlap: {n} nucleotide pair(s) of different copies within {:.2} nm where the relax \
         starts ({}){}; copies placed through each other start in a minimum the relax may not \
         leave",
        crate::analysis::report::CLASH_CUTOFF_NM,
        worst.join(", "),
        if o.len() > 4 { ", ..." } else { "" }
    )
}

#[cfg(test)]
#[path = "../tests/model_assembly.rs"]
mod tests;
