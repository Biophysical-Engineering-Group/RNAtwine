//! Checkerboard lattices of one tile: open sheets and closed tubes.
//!
//! Tile `(r, t)` is copy `r * length + t`, with odd rows staggered half a tile along.
//! `up_site` joins a tile to the row above and `down_site` to the row below; a closed
//! tube also joins the top row back onto row 0, offset by `seam` tiles, and needs an
//! EVEN number of rows or the stagger keeps it from closing.
//!
//! Long-form notes: docs/assembly.md
use crate::error::{Error, Result};
use crate::geom::{Positions, Vec3};
use crate::model::assembly::{Join, JoinSite};

/// Which side of the lattice faces out of a closed tube.
///
/// The lattice normal is `a_t x a_r`: the along-row step crossed with the row step.
/// `Front` puts that normal outward and `Back` inward; `Back` is the default.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Face {
    /// The lattice normal outward.
    Front,
    /// The lattice normal inward.
    Back,
}

impl Face {
    fn sign(self) -> f64 {
        match self {
            Face::Front => 1.0,
            Face::Back => -1.0,
        }
    }

    /// The config spelling.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Face::Front => "front",
            Face::Back => "back",
        }
    }
}

/// Which single-copy geometry the lattice start is built from.
///
/// Every copy is one template tile translated, and the lattice steps are read from a
/// placement of that tile. `Staged` (one copy through the pre-relax ramps, before the final
/// relax) is the default, the one exception to the drawn start every other assembly takes: a
/// 72-tile tube from the drawn tile stalled (still at E 38,284 with |g| 1.05e7 after 3,800 s),
/// and from the staged tile formed all 276 loops in 3,158 s. Both build copies the same way -
/// only where the solve starts differs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Template {
    /// The single copy through the pre-relax ramps, before the final relax.
    Staged,
    /// The design's drawn tile.
    Drawn,
}

impl Template {
    /// The config spelling.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Template::Staged => "staged",
            Template::Drawn => "drawn",
        }
    }
}

/// A checkerboard lattice of one tile — the `[assembly.lattice]` table.
#[derive(Debug, Clone, PartialEq)]
pub struct Lattice {
    /// Rows around a tube, or across a sheet. Even for a closed tube.
    pub rows: usize,
    /// Tiles along each row.
    pub length: usize,
    /// Whether the top row joins back onto row 0 (a tube) or not (an open sheet).
    pub closed: bool,
    /// The seam's axial offset, tiles. Zero for a straight tube; must be zero for a sheet.
    pub seam: i64,
    /// The site joining a tile to the row above, half a tile along.
    pub up_site: String,
    /// The site joining a tile to the row below, half a tile along.
    pub down_site: String,
    /// Which side faces out of a tube. Ignored for a sheet.
    pub face: Face,
    /// The start cylinder's radius over the closed lattice's own, so tiles start clear of
    /// one another; raised further where copies would start through each other
    /// ([`clear_start`]). Ignored for a sheet.
    pub inflate: f64,
    /// Which single-copy geometry the start is built from.
    pub template: Template,
}

/// One generated join, and whether it closes the tube's seam.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LatticeJoin {
    /// The join.
    pub join: Join,
    /// Whether it crosses the seam.
    pub seam: bool,
}

/// The default start inflation.
pub const DEFAULT_INFLATE: f64 = 1.2;

impl Lattice {
    #[must_use]
    pub fn copies(&self) -> usize {
        self.rows * self.length
    }

    /// `(row, tile)` of copy `k`.
    #[must_use]
    pub fn row_col(&self, k: usize) -> (usize, usize) {
        (k / self.length, k % self.length)
    }

    /// Refuse the lattices that cannot be built.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for fewer than two rows, no tiles, an odd closed row count,
    /// a seam offset on a sheet, the same site for both directions, or an inflation outside
    /// 1.0 - 3.0.
    pub fn check(&self) -> Result<()> {
        if self.rows < 2 {
            return Err(Error::Inconsistent("assembly.lattice.rows must be at least 2".into()));
        }
        if self.length < 1 {
            return Err(Error::Inconsistent("assembly.lattice.length must be at least 1".into()));
        }
        if self.closed && self.rows % 2 == 1 {
            return Err(Error::Inconsistent(format!(
                "assembly.lattice.rows = {} for a closed tube: a checkerboard tube needs an EVEN \
                 number of rows - with an odd count the stagger forces a half-tile step at the \
                 seam that the tile cannot make, so the tube does not close",
                self.rows
            )));
        }
        if !self.closed && self.seam != 0 {
            return Err(Error::Inconsistent(
                "assembly.lattice.seam is a tube's seam offset; an open sheet has no seam".into(),
            ));
        }
        if self.up_site == self.down_site {
            return Err(Error::Inconsistent(format!(
                "assembly.lattice.up_site and down_site are both {:?}; the two lattice \
                 directions need two different sites",
                self.up_site
            )));
        }
        if !(1.0..=3.0).contains(&self.inflate) {
            return Err(Error::Inconsistent(format!(
                "assembly.lattice.inflate = {} is outside 1.0 - 3.0",
                self.inflate
            )));
        }
        Ok(())
    }

    /// The tile at row `r` and along-position `half / 2` (half-tile units), if any.
    fn at(&self, r: usize, half: i64) -> Option<usize> {
        let t2 = half - (r % 2) as i64;
        if t2 % 2 != 0 || t2 < 0 {
            return None;
        }
        let t = usize::try_from(t2 / 2).ok()?;
        (t < self.length).then_some(r * self.length + t)
    }

    /// Every join, tile by tile in copy order, `up_site` before `down_site`.
    #[must_use]
    pub fn joins(&self) -> Vec<LatticeJoin> {
        let mut out = Vec::new();
        for r in 0..self.rows {
            for t in 0..self.length {
                let k = r * self.length + t;
                let half = 2 * t as i64 + (r % 2) as i64 + 1;
                let up = if r + 1 < self.rows {
                    self.at(r + 1, half).map(|b| (b, false))
                } else if self.closed {
                    self.at(0, half + 2 * self.seam).map(|b| (b, true))
                } else {
                    None
                };
                let down = if r >= 1 {
                    self.at(r - 1, half).map(|b| (b, false))
                } else if self.closed {
                    self.at(self.rows - 1, half - 2 * self.seam).map(|b| (b, true))
                } else {
                    None
                };
                for (site, nb) in [(&self.up_site, up), (&self.down_site, down)] {
                    if let Some((b, seam)) = nb {
                        out.push(LatticeJoin {
                            join: Join {
                                a: JoinSite { copy: k, site: site.clone() },
                                b: JoinSite { copy: b, site: site.clone() },
                            },
                            seam,
                        });
                    }
                }
            }
        }
        out
    }

    /// Parse `[assembly.lattice]`.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for an unknown key, a missing or mistyped value, or a
    /// lattice [`Self::check`] refuses.
    pub fn from_toml(t: &toml::Table) -> Result<Self> {
        const KEYS: [&str; 9] = [
            "rows",
            "length",
            "closed",
            "seam",
            "up_site",
            "down_site",
            "face",
            "inflate",
            "template",
        ];
        for k in t.keys() {
            if !KEYS.contains(&k.as_str()) {
                return Err(Error::Inconsistent(format!(
                    "unknown key {k:?} in [assembly.lattice]; expected one of {}",
                    KEYS.join(", ")
                )));
            }
        }
        let count = |k: &str| -> Result<usize> {
            t.get(k)
                .and_then(toml::Value::as_integer)
                .and_then(|v| usize::try_from(v).ok())
                .ok_or_else(|| {
                    Error::Inconsistent(format!("assembly.lattice.{k} must be a whole number"))
                })
        };
        let site = |k: &str| -> Result<String> {
            t.get(k).and_then(toml::Value::as_str).map(str::to_string).ok_or_else(|| {
                Error::Inconsistent(format!(
                    "assembly.lattice.{k} must be one of the design's pseudoknot keys, as a string"
                ))
            })
        };
        let closed = match t.get("closed") {
            None => true,
            Some(v) => v.as_bool().ok_or_else(|| {
                Error::Inconsistent("assembly.lattice.closed must be true or false".into())
            })?,
        };
        let seam = match t.get("seam") {
            None => 0,
            Some(v) => v.as_integer().ok_or_else(|| {
                Error::Inconsistent("assembly.lattice.seam must be a whole number of tiles".into())
            })?,
        };
        let face = match t.get("face").map(|v| v.as_str()) {
            None => Face::Back,
            Some(Some("front")) => Face::Front,
            Some(Some("back")) => Face::Back,
            Some(_) => {
                return Err(Error::Inconsistent(
                    "assembly.lattice.face must be \"front\" or \"back\"".into(),
                ))
            }
        };
        let inflate = match t.get("inflate") {
            None => DEFAULT_INFLATE,
            Some(v) => {
                v.as_float().or_else(|| v.as_integer().map(|i| i as f64)).ok_or_else(|| {
                    Error::Inconsistent("assembly.lattice.inflate must be a number".into())
                })?
            }
        };
        let template =
            match t.get("template").map(|v| v.as_str()) {
                Some(Some("drawn")) => Template::Drawn,
                None | Some(Some("staged")) => Template::Staged,
                Some(Some("folded")) => return Err(Error::Inconsistent(
                    "assembly.lattice.template = \"folded\" is retired: no copy is relaxed before \
                     an assembly is placed. Use \"staged\" (the default) or \"drawn\""
                        .into(),
                )),
                Some(_) => {
                    return Err(Error::Inconsistent(
                        "assembly.lattice.template must be \"staged\" or \"drawn\"".into(),
                    ))
                }
            };
        let out = Self {
            rows: count("rows")?,
            length: count("length")?,
            closed,
            seam,
            up_site: site("up_site")?,
            down_site: site("down_site")?,
            face,
            inflate,
            template,
        };
        out.check()?;
        Ok(out)
    }

    /// Render back as a table, so a written config reloads unchanged.
    #[must_use]
    pub fn to_toml_table(&self) -> toml::Table {
        let mut t = toml::Table::new();
        t.insert("rows".into(), toml::Value::Integer(self.rows as i64));
        t.insert("length".into(), toml::Value::Integer(self.length as i64));
        t.insert("closed".into(), toml::Value::Boolean(self.closed));
        t.insert("seam".into(), toml::Value::Integer(self.seam));
        t.insert("up_site".into(), toml::Value::String(self.up_site.clone()));
        t.insert("down_site".into(), toml::Value::String(self.down_site.clone()));
        t.insert("face".into(), toml::Value::String(self.face.as_str().into()));
        t.insert("inflate".into(), toml::Value::Float(self.inflate));
        t.insert("template".into(), toml::Value::String(self.template.as_str().into()));
        t
    }
}

// Arithmetic order is kept fixed operation for operation, so a lattice start is
// reproducible to the bit.
fn sub3(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add3(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sc3(a: Vec3, k: f64) -> Vec3 {
    [a[0] * k, a[1] * k, a[2] * k]
}
fn dot3(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross3(a: Vec3, b: Vec3) -> Vec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit3(a: Vec3) -> Vec3 {
    let n = dot3(a, a).sqrt();
    sc3(a, 1.0 / n)
}

/// What [`lattice_start`] read and built.
#[derive(Debug, Clone, PartialEq)]
pub struct LatticeStart {
    /// The starting coordinates, nm.
    pub pos_nm: Positions,
    /// Mean joined-pair vector of the down site, in the template's frame, nm.
    pub d_down: Vec3,
    /// Mean joined-pair vector of the up site, in the template's frame, nm.
    pub d_up: Vec3,
    /// Along-row lattice step `a_t = d_down + d_up`, nm.
    pub a_t: Vec3,
    /// Row step `a_r = (d_up - d_down) / 2`, nm.
    pub a_r: Vec3,
    /// The closing lattice vector's length, nm (tube only).
    pub circumference_nm: f64,
    /// The start cylinder's radius, nm (tube only).
    pub radius_nm: f64,
    /// A sheet's in-plane offsets over the lattice's own; 1.0 for a tube.
    pub spread: f64,
}

/// Step of the start clearance search: a tube's `inflate`, or a sheet's spread.
pub const CLEAR_STEP: f64 = 0.05;

/// Ceiling of the start clearance search, the largest `inflate` [`Lattice::check`] accepts.
pub const CLEAR_MAX: f64 = 3.0;

/// What [`clear_start`] tried and kept.
#[derive(Debug, Clone, PartialEq)]
pub struct Clearance {
    /// The free parameter it started from: the lattice's `inflate` for a tube, 1.0 for a sheet.
    pub from: f64,
    /// The value kept.
    pub kept: f64,
    /// Values tried, `from` included.
    pub tried: usize,
    /// Overlapping pairs at `from`.
    pub overlap_from: usize,
    /// Overlapping pairs at `kept`.
    pub overlap_kept: usize,
}

impl Clearance {
    /// The report's notice, or `None` when the start was clear as configured.
    #[must_use]
    pub fn line(&self, closed: bool) -> Option<String> {
        if self.overlap_from == 0 {
            return None;
        }
        let what = if closed { "start cylinder radius" } else { "in-plane spacing" };
        let cut = crate::analysis::report::CLASH_CUTOFF_NM;
        let outcome = if self.overlap_kept == 0 {
            format!("none at x{:.2}", self.kept)
        } else {
            format!(
                "no value up to x{CLEAR_MAX:.2} clears it, so x{:.2} is kept with the fewest, {} \
                 pair(s)",
                self.kept, self.overlap_kept
            )
        };
        Some(format!(
            "start clearance: the {what} was raised from x{:.2} of the lattice's own so that no \
             copy starts through another ({} pair(s) of different copies within {cut:.2} nm at \
             x{:.2}, {outcome}; {} value(s) tried in steps of {CLEAR_STEP:.2}); the lattice \
             steps and every tile's orientation are the join fit's, so the joins start open",
            self.from, self.overlap_from, self.from, self.tried
        ))
    }
}

impl LatticeStart {
    /// One line for the report.
    #[must_use]
    pub fn line(&self, lat: &Lattice) -> String {
        let n = |v: Vec3| dot3(v, v).sqrt();
        let ang = dot3(unit3(self.a_t), unit3(self.a_r)).acos().to_degrees();
        if lat.closed {
            format!(
                "lattice start: {} rows x {} tiles, seam {:+}, face {} - tile step {:.2} nm, \
                 row step {:.2} nm at {:.1} deg; closing circumference {:.1} nm, start cylinder \
                 radius {:.2} nm (inflated x{})",
                lat.rows,
                lat.length,
                lat.seam,
                lat.face.as_str(),
                n(self.a_t),
                n(self.a_r),
                ang,
                self.circumference_nm,
                self.radius_nm,
                lat.inflate
            )
        } else {
            let spread = if self.spread == 1.0 {
                String::new()
            } else {
                format!(", copies spread x{:.2}", self.spread)
            };
            format!(
                "lattice start: open sheet, {} rows x {} tiles laid flat - tile step {:.2} nm, \
                 row step {:.2} nm at {:.1} deg{spread}",
                lat.rows,
                lat.length,
                n(self.a_t),
                n(self.a_r),
                ang
            )
        }
    }
}

/// Starting coordinates for a lattice, from the placement's own copies.
///
/// `placed` holds every copy as the placement seated it from the chosen [`Template`] (nm, copy `k` at rows
/// `k * l .. (k + 1) * l`); only copy 0's shape and the joined pairs of rows 0-4 are read.
/// The lattice steps come from directly joined pairs away from the seam, each read in copy
/// 0's frame: an up-site join goes to `(X + 1/2, r + 1)` and a down-site join to
/// `(X + 1/2, r - 1)`, so `a_t = d_down + d_up` and `a_r = (d_up - d_down) / 2`. Every tile is
/// then copy 0 translated by its lattice offset; a sheet stays flat, and a tube is wrapped
/// rigidly tile by tile onto a cylinder of `inflate` times the closing circumference, with
/// `face` outward.
///
/// # Errors
/// [`Error::Inconsistent`] when `placed` is not a whole number of copies, or when rows 0-4
/// have no interior join of either site to read a step from.
pub fn lattice_start(
    lat: &Lattice,
    placed: &Positions,
    joins: &[LatticeJoin],
) -> Result<LatticeStart> {
    lattice_start_spread(lat, placed, joins, 1.0)
}

/// The lattice start with its free parameter raised until `overlap` (pairs of different
/// copies passing through each other at a start) counts none.
///
/// The parameter is a tube's start radius (`inflate`, from the lattice's own value) or a
/// sheet's in-plane spacing (from 1.0), raised in [`CLEAR_STEP`]s up to [`CLEAR_MAX`]. The
/// lattice steps and the tile's orientation are kept, so only how far apart the joins start
/// changes. A start that is clear as configured is returned as [`lattice_start`] builds it;
/// when no value clears it, the first with the fewest pairs is kept.
///
/// # Errors
/// As [`lattice_start`].
pub fn clear_start(
    lat: &Lattice,
    placed: &Positions,
    joins: &[LatticeJoin],
    overlap: impl Fn(&Positions) -> usize,
) -> Result<(LatticeStart, Clearance)> {
    let from = if lat.closed { lat.inflate } else { 1.0 };
    let at = |f: f64| -> Result<LatticeStart> {
        if lat.closed {
            lattice_start_spread(&Lattice { inflate: f, ..lat.clone() }, placed, joins, 1.0)
        } else {
            lattice_start_spread(lat, placed, joins, f)
        }
    };
    let first = at(from)?;
    let overlap_from = overlap(&first.pos_nm);
    let (mut best, mut kept, mut fewest, mut tried) = (first, from, overlap_from, 1usize);
    let mut k = 1usize;
    while fewest > 0 {
        // From `from` each time, rounded to the step's decimals, so the values tried do not
        // drift with the count and print as written.
        let f = ((from + k as f64 * CLEAR_STEP) * 1e9).round() / 1e9;
        if f > CLEAR_MAX + 1e-9 {
            break;
        }
        let st = at(f)?;
        let o = overlap(&st.pos_nm);
        tried += 1;
        if o < fewest {
            (best, kept, fewest) = (st, f, o);
        }
        k += 1;
    }
    Ok((best, Clearance { from, kept, tried, overlap_from, overlap_kept: fewest }))
}

/// [`lattice_start`] with a sheet's in-plane offsets from copy 0 scaled by `spread`; a tube
/// ignores it, its free parameter being the start radius (`lat.inflate`).
///
/// # Errors
/// As [`lattice_start`].
pub fn lattice_start_spread(
    lat: &Lattice,
    placed: &Positions,
    joins: &[LatticeJoin],
    spread: f64,
) -> Result<LatticeStart> {
    let (rows, lt) = (lat.rows, lat.length);
    let n = rows * lt;
    let l = placed.len() / n;
    if l == 0 || l * n != placed.len() {
        return Err(Error::Inconsistent(format!(
            "{} site(s) are not {n} whole copies of the tile",
            placed.len()
        )));
    }
    let cen = |k: usize| {
        let mut c = [0.0; 3];
        for i in 0..l {
            c = add3(c, placed.row(k * l + i));
        }
        sc3(c, 1.0 / l as f64)
    };
    let lat_xy = |k: usize| {
        let (r, tt) = (k / lt, k % lt);
        [tt as f64 + 0.5 * (r % 2) as f64, r as f64]
    };
    let c0: Vec<Vec3> = (0..l).map(|i| placed.row(i)).collect();
    let (mut d1, mut d2, mut n1, mut n2) = ([0.0; 3], [0.0; 3], 0usize, 0usize);
    for jn in joins.iter().filter(|j| !j.seam) {
        let (ka, kb) = (jn.join.a.copy, jn.join.b.copy);
        let (ra, rb) = (ka / lt, kb / lt);
        if ra.max(rb) > 4 || ra.abs_diff(rb) != 1 {
            continue;
        }
        let ca: Vec<Vec3> = (0..l).map(|i| placed.row(ka * l + i)).collect();
        let (rm, _, _) = crate::analysis::helixfit::kabsch(&c0, &ca);
        let dg = sub3(cen(kb), cen(ka));
        let d = [
            rm[0][0] * dg[0] + rm[1][0] * dg[1] + rm[2][0] * dg[2],
            rm[0][1] * dg[0] + rm[1][1] * dg[1] + rm[2][1] * dg[2],
            rm[0][2] * dg[0] + rm[1][2] * dg[1] + rm[2][2] * dg[2],
        ];
        if jn.join.a.site == lat.up_site {
            d2 = add3(d2, d);
            n2 += 1;
        } else if jn.join.a.site == lat.down_site {
            d1 = add3(d1, d);
            n1 += 1;
        }
    }
    if n1 == 0 || n2 == 0 {
        return Err(Error::Inconsistent(format!(
            "no joined pairs in rows 0-4 to read the lattice steps from ({n1} {:?}, {n2} {:?})",
            lat.down_site, lat.up_site
        )));
    }
    d1 = sc3(d1, 1.0 / n1 as f64);
    d2 = sc3(d2, 1.0 / n2 as f64);
    let at = add3(d1, d2);
    let ar = sc3(sub3(d2, d1), 0.5);
    let l0 = lat_xy(0);
    let g0 = cen(0);
    let mut out: Vec<Vec3> = Vec::with_capacity(placed.len());
    let (mut clen, mut rcyl) = (0.0, 0.0);
    if lat.closed {
        let o = cen(0);
        let nrm = unit3(cross3(at, ar));
        let cvec = add3(sc3(at, -(lat.seam as f64)), sc3(ar, rows as f64));
        clen = dot3(cvec, cvec).sqrt();
        let ch = unit3(cvec);
        let cperp = cross3(nrm, ch);
        rcyl = lat.inflate * clen / (2.0 * std::f64::consts::PI);
        let face = lat.face.sign();
        for k in 0..n {
            let lk = lat_xy(k);
            let shift = add3(sc3(at, lk[0] - l0[0]), sc3(ar, lk[1] - l0[1]));
            let g = add3(g0, shift);
            let rel = sub3(g, o);
            let (arc, along) = (dot3(rel, ch), dot3(rel, cperp));
            let th = 2.0 * std::f64::consts::PI * arc / clen;
            let (er, eth, ez) =
                ([th.cos(), th.sin(), 0.0], [-th.sin(), th.cos(), 0.0], [0.0, 0.0, 1.0]);
            let (ez2, er2) = (sc3(ez, face), sc3(er, face));
            let p = add3(sc3(er, rcyl), sc3(ez2, along));
            for i in 0..l {
                let d = sub3(add3(placed.row(i), shift), g);
                out.push(add3(
                    p,
                    add3(
                        sc3(eth, dot3(d, ch)),
                        add3(sc3(ez2, dot3(d, cperp)), sc3(er2, dot3(d, nrm))),
                    ),
                ));
            }
        }
    } else {
        for k in 0..n {
            let lk = lat_xy(k);
            // Scaling by 1.0 is exact, so an unspread sheet is the lattice's own to the bit.
            let shift = sc3(add3(sc3(at, lk[0] - l0[0]), sc3(ar, lk[1] - l0[1])), spread);
            for i in 0..l {
                out.push(add3(placed.row(i), shift));
            }
        }
    }
    Ok(LatticeStart {
        pos_nm: Positions::from_rows(&out),
        d_down: d1,
        d_up: d2,
        a_t: at,
        a_r: ar,
        circumference_nm: clen,
        radius_nm: rcyl,
        spread: if lat.closed { 1.0 } else { spread },
    })
}

#[cfg(test)]
#[path = "../tests/model_lattice.rs"]
mod tests;
