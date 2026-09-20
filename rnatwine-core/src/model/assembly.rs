//! Several copies of one design, joined through its own pseudoknot sites.
//!
//! A copy is a molecule, so the copies are strands and nothing is covalently bonded
//! across them. A join replaces a pseudoknot the design declares inside one copy with a
//! pairing between two copies; the cage, the register template and the formed test come
//! from the same motif library entry the loop length already selects, so a joined site
//! is restrained exactly as the intra-copy one it replaces.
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

/// One declared join.
///
/// `a` contributes the forward half of its pseudoknot (`ind_fwd`) and `b` the reverse
/// half (`ind_rev`), so the pairing runs antiparallel exactly as the design's own
/// declaration does. The two ends may name different keys and may name the same copy.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Join {
    /// The forward-half end.
    pub a: JoinSite,
    /// The reverse-half end.
    pub b: JoinSite,
}

/// The `[assembly]` block.
///
/// Absent means one copy and no rewriting, which is every design's existing behaviour.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblySpec {
    /// How many copies. Any `N >= 1`.
    pub copies: usize,
    /// The joins, in declaration order.
    pub joins: Vec<Join>,
}

impl Default for AssemblySpec {
    /// One copy, no joins — the identity.
    fn default() -> Self {
        Self { copies: 1, joins: Vec::new() }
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
            if k != "copies" && k != "join" {
                return Err(Error::Inconsistent(format!(
                    "unknown key {k:?} in [assembly]; expected copies or join"
                )));
            }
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
        let out = Self { copies, joins };
        out.check()?;
        Ok(out)
    }

    /// Render back as a `[assembly]` table, so a written config reloads unchanged.
    #[must_use]
    pub fn to_toml_table(&self) -> toml::Table {
        let mut t = toml::Table::new();
        t.insert("copies".into(), toml::Value::Integer(self.copies as i64));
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
    /// The forward-half end.
    pub a: JoinSite,
    /// The reverse-half end.
    pub b: JoinSite,
    /// Base pairs in the join.
    pub n_bp: usize,
    /// Whether the two ends are in different copies.
    pub inter_copy: bool,
}

/// One copy as the placement put it.
#[derive(Debug, Clone, PartialEq)]
pub struct PlacedCopy {
    /// Copy index.
    pub copy: usize,
    /// The already-placed copy this one was fitted against. `None` for a copy no join
    /// reaches from one: it keeps the design's own coordinates, or a clearance offset.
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

/// A join whose two ends were both already placed, and how far its halves ended up.
///
/// The placement never uses one, so every figure here is measured. A ring's wrap-around
/// join is the case that matters: it says whether the copies the path laid down come
/// back to where the last join needs them.
#[derive(Debug, Clone, PartialEq)]
pub struct ClosureResidual {
    /// The join's key.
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

/// How far into one another the copies of an assembly sit.
///
/// Read before and after a dilation, this is what says whether the copies were bodies in
/// contact or bodies interleaved. `enclosed` is the one that separates the two cases: a
/// ring of tiles meeting edge to edge holds few or no foreign sites inside a copy's own
/// box, while two barrels threaded through each other hold most of one copy inside the
/// other.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interlock {
    /// Closest pair of copy centroids, nm.
    pub min_centroid_nm: f64,
    /// Closest inter-copy site pair, nm.
    pub min_site_nm: f64,
    /// Inter-copy site pairs within [`CONTACT_NM`].
    pub contacts: usize,
    /// Sites lying inside another copy's own oriented bounding box.
    pub enclosed: usize,
}

/// The dilation that opened the seated copies out of one another, and the rule that sized it.
///
/// A join seats one copy against another through an interface about a nanometre wide, so
/// two copies whose bodies are wider than that interface can end up threaded through each
/// other rather than merely touching. The dilation moves each copy's centroid away from
/// the assembly centroid and leaves its orientation and its internal geometry alone: the
/// joins open, nothing else changes, and the solve closes them from the outside rather
/// than escaping from an overlap.
///
/// The factor is measured, not chosen, and the criterion is the copies' own shape rather
/// than a sphere around it: the smallest dilation at which no site of any copy lies inside
/// another copy's oriented bounding box, that box being the principal axes and extents of
/// the coordinates being placed. Copies that only touch are already clear by that test and
/// are left where the placement put them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Expansion {
    /// Factor the copy centroids were dilated by. Above 1 whenever this is recorded.
    pub factor: f64,
    /// Half-extents of one copy's own oriented bounding box, nm, longest first.
    pub copy_box_nm: Vec3,
    /// The closest pair of centroids, which is the pair the report names.
    pub tightest: (usize, usize),
    /// The interlock the placement left.
    pub before: Interlock,
    /// The interlock after the dilation.
    pub after: Interlock,
    /// Furthest any one copy travelled, nm.
    pub max_shift_nm: f64,
}

/// What a placement reads, and what it does with the arrangement afterwards.
///
/// `relaxed` is one copy relaxed with the joined sites left unrestrained — the same solve
/// a per-copy strain figure takes its `E_1` from. It matters because a layout engine draws
/// a connector cell straight whatever bend its motif carries, so a transform derived from
/// the built coordinates is derived from corners that were never bent.
///
/// Whichever geometry is not used is still placed from and its transform reported as a
/// measurement, so the two answers are read together.
///
/// Every field defaults to the untransformed choice, so a caller with nothing to say
/// builds the placement that ran before either option existed.
#[derive(Debug, Clone, Copy, Default)]
pub struct PlacementOptions<'a> {
    /// Whether the relaxed geometry places the copies. `false` places them from the
    /// design's own built coordinates.
    pub use_relaxed: bool,
    /// One copy relaxed with the joined sites unrestrained, nm, in the design's own
    /// nucleotide order. `None` when no such solve ran.
    pub relaxed: Option<&'a Positions>,
    /// Whether to open the arrangement out to clearance once the copies are seated — see
    /// [`Expansion`]. Inert for one copy, and for an arrangement already clear.
    pub expand: bool,
}

/// What [`replicate`] built.
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyPlan {
    /// Copies instantiated.
    pub copies: usize,
    /// Nucleotides in one copy.
    pub copy_nt: usize,
    /// Which single-copy geometry the copies were fitted and placed from.
    pub reference: &'static str,
    /// The other single-copy geometry, when both were available — the placement it would
    /// have produced is MEASURED and never used. Empty when only one was.
    pub alt_reference: &'static str,
    /// [`Self::placement`] as that other geometry implies it.
    pub alt_placement: Vec<PlacedCopy>,
    /// [`Self::closure`] as that other geometry implies it.
    pub alt_closure: Vec<ClosureResidual>,
    /// The joins, in declaration order.
    pub joins: Vec<JoinPlan>,
    /// Keys of loops left as the design declares them, one entry per copy instance.
    pub intra_keys: Vec<String>,
    /// How each copy was placed, in placement order.
    pub placement: Vec<PlacedCopy>,
    /// Joins the placement did not use — every cycle in the join graph closes on one.
    ///
    /// Measured on the SEATED arrangement, before any expansion: once the copies are
    /// opened out every join is stretched by construction and a closure figure read there
    /// would describe the dilation rather than the placement.
    pub closure: Vec<ClosureResidual>,
    /// The dilation applied after seating, when one was. `None` when the flag is off, when
    /// there is one copy, or when the copies were already clear of one another.
    pub expansion: Option<Expansion>,
    /// Mean pair separation over the joins the placement did use, nm.
    pub placed_rung_nm: f64,
    /// Motif library entries the partner-half geometry came from, one per loop length.
    pub motif_sources: Vec<String>,
    /// What the placement and the rewrite did.
    pub notices: Vec<String>,
}

impl AssemblyPlan {
    /// Keys of the joins that cross copies — the population a report keeps separate.
    #[must_use]
    pub fn inter_copy_keys(&self) -> BTreeSet<String> {
        self.joins.iter().filter(|j| j.inter_copy).map(|j| j.key.clone()).collect()
    }
}

/// Build `spec.copies` copies of `base`, with the declared joins replacing the
/// pseudoknots they name.
///
/// The copies are placed from the join geometry, one join at a time along the join
/// graph — see [`place_copies`]. Nothing in the construction knows a ring size, and a
/// join reaching two copies the path already placed is measured rather than used.
///
/// `popts` chooses which single-copy geometry that walk reads and which one the copies are
/// cut from; the other is placed from as well and reported as a measurement. It also
/// chooses whether the seated arrangement is then opened out to clearance — see
/// [`Expansion`]. The order matters: the closure measurement is taken on the seated
/// arrangement and the coordinates are written from the opened one.
///
/// # Errors
/// [`Error::Inconsistent`] when a join names a pseudoknot key the design does not
/// declare, when the two halves of a join have different lengths, when the motif
/// library describes no loop of that length, when a relaxed reference is asked for and
/// none was supplied, or when the one supplied has a different nucleotide count.
pub fn replicate(
    base: &CaseInputs,
    spec: &AssemblySpec,
    popts: PlacementOptions<'_>,
) -> Result<(CaseInputs, AssemblyPlan)> {
    spec.check()?;
    let n = spec.copies;
    let l = base.conf.n();
    let declared: BTreeMap<&str, &KissingLoop> =
        base.pkf.kissing_loops.iter().map(|k| (k.key.as_str(), k)).collect();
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
    // The copy the assembly is cut from, and the one it is not. Both are placed from;
    // only the first places the copies.
    let built = base.conf.clone();
    let relaxed = match popts.relaxed {
        Some(r) if r.len() == l => Some(reoriented(base, r)),
        Some(r) => {
            return Err(Error::Inconsistent(format!(
                "the single-copy reference geometry has {} nucleotide(s) and the design has \
                 {l}; a placement cannot read one against the other",
                r.len()
            )))
        }
        None if popts.use_relaxed => {
            return Err(Error::Inconsistent(
                "assembly_reference asks the copies to be placed from a relaxed single copy \
                 and no such solve was supplied, so there is nothing to fit onto"
                    .into(),
            ))
        }
        None => None,
    };
    let (conf, other, reference, alt_reference) = match (popts.use_relaxed, relaxed) {
        (true, Some(r)) => (r, Some(built), "relaxed", "built"),
        (false, Some(r)) => (built, Some(r), "built", "relaxed"),
        (false, None) => (built, None, "built", ""),
        (true, None) => unreachable!("the None arm above returns"),
    };
    let geoms = join_geometry(&spec.joins, &declared)?;
    let mut place = place_copies(&conf.pos_nm(), n, &geoms);
    let alt = other.as_ref().map(|c| place_copies(&c.pos_nm(), n, &geoms));
    // After the closure measurement inside the walk and before any coordinate is written:
    // the measurement describes the seated arrangement, and the coordinates describe the
    // opened one the solve starts from.
    if popts.expand {
        let pos_nm = conf.pos_nm();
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
    let expansion: Option<Expansion> = None;
    if let Some(e) = expansion {
        place.notices.push(format!(
            "the seated copies were opened out about the assembly centroid by x{:.3}: {} site(s) \
             of one copy sat inside another copy's own bounding box (half-extents {:.2} x {:.2} x \
             {:.2} nm), and {} after. Closest centroid pair, copies {} and {}, {:.3} -> {:.3} nm; \
             inter-copy site pairs within {CONTACT_NM:.1} nm {} -> {}; closest inter-copy site \
             {:.3} -> {:.3} nm. Orientations and internal geometry are untouched and the furthest \
             a copy moved is {:.3} nm, so every join starts stretched and is closed by the solve \
             rather than by the construction",
            e.factor,
            e.before.enclosed,
            e.copy_box_nm[0],
            e.copy_box_nm[1],
            e.copy_box_nm[2],
            e.after.enclosed,
            e.tightest.0,
            e.tightest.1,
            e.before.min_centroid_nm,
            e.after.min_centroid_nm,
            e.before.contacts,
            e.after.contacts,
            e.before.min_site_nm,
            e.after.min_site_nm,
            e.max_shift_nm
        ));
    }

    // ── coordinates ─────────────────────────────────────────────────────────
    // `com` is in oxDNA units and the placement is in nanometres, so a translation
    // crosses the unit conversion; the rotation does not.
    let (mut com, mut a1, mut a3) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..n {
        let (rot, tr) = place.poses[k];
        let tr_ox = scale(tr, 1.0 / crate::units::OXU_TO_NM);
        for i in 0..l {
            com.push(add(mat_vec(&rot, conf.com.row(i)), tr_ox));
            a1.push(mat_vec(&rot, conf.a1.row(i)));
            a3.push(mat_vec(&rot, conf.a3.row(i)));
        }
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
    for j in &spec.joins {
        let (ka, kb) = (&declared[j.a.site.as_str()], &declared[j.b.site.as_str()]);
        let fwd = shift(ka.fwd_range, j.a.copy * l);
        let rev = shift(kb.rev_range, j.b.copy * l);
        let key = format!("{}#{}->{}#{}", j.a.site, j.a.copy, j.b.site, j.b.copy);
        // The lower-numbered half leads, so the pair list reads 5'->3' on its forward
        // column exactly as a declared loop's does. Swapping the two halves leaves the
        // pair SET unchanged, so this is a normalisation and not a change of pairing.
        let (fwd, rev) = if fwd.0 <= rev.0 { (fwd, rev) } else { (rev, fwd) };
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

    // ── the dot-bracket ─────────────────────────────────────────────────────
    // Replicated per copy with the joined sites' brackets cleared: the format cannot
    // name a partner in another copy, so leaving them bracketed would declare a pairing
    // the model does not carry. The pairing itself travels on the loop list above.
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

    let mut notices = base.strand_notices.clone();
    notices.extend(place.notices.iter().cloned());
    if n > 1 {
        notices.push(format!(
            "{n} copies of a {l}-nucleotide design, {} strand(s) each, cut from the {reference} \
             single-copy geometry; copy 0 keeps that geometry untransformed and every other \
             copy is fitted onto the partner half of the motif its join's loop length selects \
             ({}). {} join(s) placed a copy, {} reach two already-placed copies and are \
             measured instead",
            base.strands.len(),
            place.motif_sources.join(", "),
            place.placement.iter().filter(|p| p.from.is_some()).count(),
            place.closure.len()
        ));
    }
    let (alt_placement, alt_closure) =
        alt.map_or_else(|| (Vec::new(), Vec::new()), |a| (a.placement, a.closure));
    let plan = AssemblyPlan {
        copies: n,
        copy_nt: l,
        reference,
        alt_reference,
        alt_placement,
        alt_closure,
        joins,
        intra_keys,
        placement: place.placement,
        closure: place.closure,
        expansion,
        placed_rung_nm: place.placed_rung_nm,
        motif_sources: place.motif_sources,
        notices: notices.clone(),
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
            incomplete: base.pkf.incomplete.clone(),
            structure,
        },
        strands,
        strand_notices: notices,
        export,
        export_notices: base.export_notices.clone(),
    };
    Ok((inputs, plan))
}

/// The design's configuration with its sites moved onto `relaxed`.
///
/// `a1`/`a3` are not derivable from site positions, so they are carried by the same
/// per-nucleotide local rotation fit the relaxed-`.dat` writer uses, then re-orthonormalised
/// — the fit is least-squares and leaves the pair slightly off-perpendicular. The sites
/// cross the unit conversion on the way in: a relaxed geometry is in nanometres and a
/// configuration is in oxDNA units.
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

/// One join reduced to what the placement reads.
///
/// The two halves are in pair-index order and in BASE indices: `fwd[t]` pairs `rev[t]`,
/// which is also the motif's `I(t)` pairs `J(t)`. `fwd` belongs to the join's `a` end
/// and `rev` to its `b` end, the design's own declaration, not the lower-index-first
/// normalisation the assembled loop's pair list carries.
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
fn join_geometry(joins: &[Join], declared: &BTreeMap<&str, &KissingLoop>) -> Result<Vec<JoinGeom>> {
    let mut out = Vec::with_capacity(joins.len());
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
        lib::check_loop_size(&j.a.site, n_bp)?;
        let entry = lib::covering(n_bp).expect("checked above");
        // The register template is the entry's two halves in one frame, `2 * n_bp_motif`
        // rows, half I then half J. A loop shorter than the entry keeps the leading
        // pairs of each half, which is the truncation the cage itself uses.
        let tpl = (entry.register_template)();
        let m = tpl.len() / 2;
        let tpl_fwd: Vec<Vec3> = tpl[..n_bp].to_vec();
        let tpl_rev: Vec<Vec3> = tpl[m..m + n_bp].to_vec();
        out.push(JoinGeom {
            key: format!("{}#{}->{}#{}", j.a.site, j.a.copy, j.b.site, j.b.copy),
            donor: j.a.copy,
            receiver: j.b.copy,
            fwd: (f.0..=f.1).collect(),
            rev: (r.0..=r.1).rev().collect(),
            tpl_fwd,
            tpl_rev,
            rung_nm: (entry.rung_nm)(),
            source: entry.source,
        });
    }
    Ok(out)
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
/// Copy 0 keeps the design's own coordinates. The walk then repeatedly takes the first
/// join in declaration order with exactly one end already placed and carries the other
/// copy: the motif's donating half is superposed on the donating loop as built, the
/// receiving half is read off that same frame, and the receiving copy is the rigid fit
/// of its own loop onto those points. ONE join places a copy, and every other join that
/// reaches it is then measured rather than used.
///
/// Several joins between the same two copies enter that one fit together, so a copy
/// reached by a reciprocal pair or by three connectors is placed by least squares over
/// all of them - but only while they agree. A join is admitted only if the fit
/// including it stays inside the separation the motif rests a pair at; past that the
/// copy is not placed at the interface at all, and a compromise that satisfies neither
/// join starts BOTH cages strained, which the solver cannot descend from. The join is
/// then measured like any other. The threshold is the motif's own rung and not a tuned
/// number: it is the width of the interface the placement is trying to make.
///
/// Nothing here counts the joins a copy carries. A copy reached by one join, by a
/// reciprocal pair or by three is the same step, so a join list describing a cycle, a
/// chain or a branch point walks identically and the shape of the assembly is a
/// property of the list and not of this function.
///
/// A join whose two ends are both placed is never used; how far its halves end up apart
/// is the closure measurement. A graph with no cycle produces none, which is the honest
/// answer for a chain or a tree: there is no wrap-around to close.
///
/// Copies no join reaches from copy 0 are a disconnected join graph. Each such
/// component's lowest copy is offset clear of the bounding box already occupied and its
/// own component is then placed from it, so the coordinates are never degenerate.
fn place_copies(pos: &Positions, copies: usize, geoms: &[JoinGeom]) -> Placement {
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
            let candidates: Vec<usize> = (0..geoms.len())
                .filter(|&i| {
                    !used[i]
                        && (geoms[i].donor == from && geoms[i].receiver == to
                            || geoms[i].donor == to && geoms[i].receiver == from)
                })
                .collect();
            let (mut group, mut src, mut dst) = (Vec::new(), Vec::new(), Vec::new());
            let (mut rot, mut tr) = (IDENTITY, [0.0; 3]);
            for i in candidates {
                let (s, d) = slot(pos, &geoms[i], from, anchor);
                let (try_src, try_dst): (Vec<Vec3>, Vec<Vec3>) = (
                    src.iter().copied().chain(s).collect(),
                    dst.iter().copied().chain(d).collect(),
                );
                let (r, t) = rigid_align(&try_src, &try_dst);
                let res = rmsd(&try_src, &try_dst, &r, t);
                // A join joins the fit only while the fit stays inside the separation
                // the motif itself rests a pair at. Past that the copy is not placed at
                // the interface at all, and a compromise that satisfies neither join
                // starts both cages strained; the join is measured instead.
                if !group.is_empty() && res >= geoms[i].rung_nm {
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
    Placement {
        poses,
        placement,
        closure,
        placed_rung_nm,
        motif_sources: motif_sources.into_iter().collect(),
        notices,
    }
}

/// Gap left between the bounding boxes of two components no join connects, nm.
const CLEARANCE_NM: f64 = 2.0;

/// Distance within which two coarse sites of different copies count as in contact, nm.
///
/// A reporting scale, not the criterion: a kissing interface legitimately holds a handful
/// of pairs this close, so the count says how much of one copy is against another and the
/// enclosure count below says whether it is inside it.
pub const CONTACT_NM: f64 = 1.0;

/// Largest dilation the clearance search will consider.
///
/// A factor this size has already moved the copies far past any interface the joins can
/// pull back, so a search that reaches it has not found a separating arrangement and the
/// placement is left alone rather than opened to a geometry the solve cannot recover.

/// Relative width the clearance search narrows the factor to.

/// One copy's own oriented bounding box: principal axes of its coordinates and the
/// half-extent along each.
struct CopyBox {
    /// Centroid of the copy's sites, in the coordinates the box was measured in.
    centre: Vec3,
    /// Principal directions, longest first.
    axes: [Vec3; 3],
    /// Half-extent along each axis, nm.
    half: Vec3,
}

/// The oriented bounding box of a point cloud, from its own principal axes.
fn copy_box(rows: &[Vec3]) -> CopyBox {
    let centre = crate::linalg::mean(rows);
    let (axes, _) = crate::linalg::svd_right_centred(rows);
    let mut half = [0.0_f64; 3];
    for &p in rows {
        let d = sub(p, centre);
        for k in 0..3 {
            half[k] = half[k].max(dot(d, axes[k]).abs());
        }
    }
    CopyBox { centre, axes, half }
}

/// Open the seated copies out until no copy holds any part of another inside its own box.
///
/// The criterion is the copies' own shape: a site of one copy inside another copy's
/// oriented bounding box is the two bodies threaded together, which is the state the solve
/// cannot descend out of. Copies that merely meet at an interface score zero on it and are
/// left exactly where the placement put them, which is what keeps a ring of tiles
/// unaffected while a pair of interleaved barrels is pulled apart.
///
/// A dilation about the assembly centroid scales every pairwise separation alike, so one
/// factor settles every pair; it is found by bisection because enclosure is a count over
/// the point cloud and not a closed form. Only the translation of each pose changes, so
/// orientations and internal geometry are untouched and the joins keep the relative
/// attitude the motif gave them.
///
/// Returns `None` — leaving `poses` alone — for fewer than two copies, for an arrangement
/// already clear, and when no factor inside [`MAX_DILATION`] separates the copies.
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

/// Lay `copies` out on a ring from the DESIGN'S OWN geometry, using no join fitting.
///
/// This is the original construction, restored verbatim from the session archive after
/// it was replaced by a join-walking placement. What makes it work is its SHAPE, not its
/// parameters: it takes only the tile and the copy count, and emits every pose as one
/// rotation applied k times about the design's own smallest principal axis. Nothing is
/// fitted, nothing is walked, and no copy is aligned onto another - so nothing can
/// accumulate and no junction can end up carrying the whole mismatch. The joins are an
/// OUTCOME, measured afterwards and left to the solve to satisfy.
///
/// Every attempt to improve on it by starting from join-fitted poses and correcting them
/// - distributing the closure residual, dilating to clearance, projecting onto an exact
/// N-fold turn, equalising radii - reproduced neither its symmetry nor its planarity,
/// because a correction cannot restore what the starting point destroyed.
///
/// The ring centre is fixed by the tile's two connectors: projected into the plane normal
/// to the axis, the outgoing and incoming connector centroids must subtend the per-copy
/// turn `phi` at it, which puts it on their perpendicular bisector at `len/(2 tan(phi/2))`.
/// Both offsets along that bisector are geometrically valid; the one kept is the one that
/// actually carries the incoming connector onto the outgoing one under a POSITIVE turn,
/// which is a test rather than a handedness argument.
///
/// WHAT THIS COSTS, and it must be reported rather than buried: closure is exact BY
/// CONSTRUCTION, so a placement-time closure residual is not a measurement of anything.
/// Read closure off the RELAXED structure.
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
/// The half `anchor_copy` does not own, and where the motif puts it.
///
/// Returns `(source, target)`: the moving copy's own loop sites in base coordinates,
/// and the points the motif's other half occupies once its matching half is superposed
/// on the anchored loop. A rigid fit of one onto the other is the placement.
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

/// Turn and rise of the transform carrying pose `a` onto pose `b`.
///
/// The rise is the translation resolved along the rotation's own axis, so it is the
/// screw pitch of one step and is zero for a placement that stays in a plane.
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

/// The design export with every cell's sites moved into each copy's index range.
///
/// Site coordinates are the cell's own internal geometry and are distances, so they
/// travel unchanged; the row label is offset so two copies' cells do not share a name.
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
        n_nt: e.n_nt * copies,
        n_sequence_verified: e.n_sequence_verified * copies,
        n_sequence_failed: e.n_sequence_failed * copies,
    }
}

#[cfg(test)]
#[path = "../tests/model_assembly.rs"]
mod tests;
