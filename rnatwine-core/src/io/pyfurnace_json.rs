//! Reader for the design exporter's `<stem>.json`: the declared motif matrix, the
//! grid-cell-to-global-nucleotide mapping, and the per-motif geometry a cage needs.
//!
//! Every cell-strand carrying a sequence is one CONTIGUOUS run of global indices, the
//! invariant the exporter's own sequence setter relies on.
//! A mapping returns only when the walked runs spell the design's `.top` strands
//! exactly; anything else yields `None` and a notice, never an error.
//! Long-form notes: docs/registry.md

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

/// Where a candidate order puts each nucleotide-bearing run: the identity a cycle's
/// rotations are deduplicated on, so two rotations that differ only in where a
/// sequence-free strand sits do not read as an ambiguity.
type RunAssignment = Vec<(Node, bool, usize)>;

/// Exporter versions whose schema this reader is verified against.
///
/// A version outside this list is not read: the matrix, `strands` and `coords` keys are
/// the exporter's internal serialisation, not a documented interface.
pub const SUPPORTED_VERSIONS: [&str; 1] = ["1.2.1"];

/// Picture characters that occupy a grid cell AND are nucleotides, IUPAC plus the
/// exporter's `X` for an external kissing loop. The separator `&` never appears in a
/// picture string and is excluded, so a stray one is not counted as a site.
const NUCLEOTIDE_CHARS: &str = "AUCGWMRYKSDHVBNX";

/// Grid direction, `(dx, dy)`; `y` grows downward, as in the exporter's own pictures.
type Dir = (i32, i32);
/// Grid position, `(x, y)`, in the cell's own local frame.
type Pos = (i32, i32);

/// One motif cell of the declared matrix, with its nucleotides resolved to global indices.
#[derive(Debug, Clone, PartialEq)]
pub struct MotifCell {
    /// Matrix row.
    pub row: usize,
    /// Matrix column.
    pub col: usize,
    /// The exporter's own type name for the cell. Reported, never used as a selector:
    /// `Motif` is a catch-all that spans both non-canonical geometry and cells a
    /// deposit-derived template already governs.
    pub motif_type: String,
    /// Whether the exporter could infer this cell's pairing from the dot-bracket. `false`
    /// is the marker that the cell's geometry is not deducible from the structure string.
    pub autopairing: bool,
    /// Global nucleotide index of each site, in the cell's own `sequence` order.
    pub sites: Vec<usize>,
    /// The cell's own sequence, index-aligned with `sites`; `&` strand separators removed.
    pub sequence: String,
    /// Site coordinates as the export declares them, nm, index-aligned with `sites`.
    pub coords_nm: Vec<[f64; 3]>,
    /// Declared base pairs as index pairs into `sites`, `(min, max)`, ascending.
    pub pairs: Vec<(usize, usize)>,
    /// Sites whose coordinate the export omitted, so the cell cannot be caged.
    pub n_missing_coords: usize,
    /// The exporter holds this cell's geometry fixed (`lock_coords`): no length edit changes it.
    pub lock_coords: bool,
    /// Measured, not drawn: an import's lock (read from its lock file, or carried by the cells'
    /// tags of a blueprint that has since been edited in pyFuRNAce) or a deposit's motif. Caged
    /// without the drawn-motif check and whatever its span.
    pub measured: bool,
}

impl MotifCell {
    /// `row,col` as a report label. Carries no design name.
    #[must_use]
    pub fn label(&self) -> String {
        format!("{}:{},{}", self.motif_type, self.row, self.col)
    }

    /// Distance between two sites in the export's own geometry, nm.
    #[must_use]
    pub fn site_dist_nm(&self, a: usize, b: usize) -> f64 {
        let (p, q) = (self.coords_nm[a], self.coords_nm[b]);
        ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
    }
}

/// A read and verified export.
#[derive(Debug, Clone, PartialEq)]
pub struct Export {
    /// The exporter version string the file declares.
    pub version: String,
    /// Every cell of the matrix that carries at least one nucleotide, in row-major order, then
    /// the import locks the cells' tags carry ([`Self::n_carried`] of them, [`MotifCell::measured`]).
    pub cells: Vec<MotifCell>,
    /// Of [`Self::cells`], the import locks carried by the tags a blueprint put on its cells.
    pub n_carried: usize,
    /// Nucleotides the mapping accounted for; equals the design's length when it verified.
    pub n_nt: usize,
    /// Cells whose site bases read out of the global sequence spell their own `sequence`.
    pub n_sequence_verified: usize,
    /// Cells whose readout disagreed. Nonzero means the mapping is not usable.
    pub n_sequence_failed: usize,
    /// Cells drawn in pyFuRNAce that join carried cells, for [`crate::model::cell_seat`].
    /// Empty unless some cell carries an import's coordinates.
    pub seats: Vec<CellSeat>,
    /// Nucleotides of the cells that carry an import's tag (their coordinates are the
    /// import's), ascending; empty for a design drawn in pyFuRNAce and for an export read from
    /// an import's lock file or replicated for an assembly. Read by [`crate::model::idealize`].
    pub carried_nt: Vec<usize>,
}

impl Export {
    /// Cells the exporter marked as not inferable from the dot-bracket.
    pub fn autopairing_off(&self) -> impl Iterator<Item = &MotifCell> {
        self.cells.iter().filter(|c| !c.autopairing)
    }
}

/// Read the export beside `dat_path`, or say why not.
///
/// Returns `(None, notices)` for every absence and every failure: a missing or
/// unparseable file, a version outside [`SUPPORTED_VERSIONS`], a `.top` that cannot be
/// read, or a walk whose runs do not spell the design's own sequence. The notices are for
/// the report; the caller carries on with the geometry it already has.
#[must_use]
pub fn read(dat_path: &Path) -> (Option<Export>, Vec<String>) {
    let mut notes = Vec::new();
    let json_path = dat_path.with_extension("json");
    if !json_path.exists() {
        notes.push("no design export (.json) beside the design; nothing to lock".into());
        return (None, notes);
    }
    let text = match std::fs::read_to_string(&json_path) {
        Ok(t) => t,
        Err(e) => {
            notes.push(format!("the design export could not be read ({e}); nothing to lock"));
            return (None, notes);
        }
    };
    let v: serde_json::Value = match serde_json::from_str(&text) {
        Ok(v) => v,
        Err(e) => {
            notes.push(format!("the design export did not parse ({e}); nothing to lock"));
            return (None, notes);
        }
    };
    let version = v.get("pyfurnace_version").and_then(|x| x.as_str()).unwrap_or("").to_string();
    if !SUPPORTED_VERSIONS.contains(&version.as_str()) {
        notes.push(format!(
            "the design export declares version {version:?}, which this reader is not verified \
             against (supported: {}); nothing to lock",
            SUPPORTED_VERSIONS.join(", ")
        ));
        return (None, notes);
    }

    let strands = match crate::io::top::read_strand_sequences_iupac(dat_path.with_extension("top"))
    {
        s if s.is_empty() => {
            notes.push(
                "the design's .top gave no strand sequence, so the export's grid mapping has \
                 nothing to verify against; nothing to lock"
                    .into(),
            );
            return (None, notes);
        }
        s => s,
    };

    let Some(matrix) = v.get("matrix").and_then(|m| m.as_array()) else {
        notes.push("the design export declares no motif matrix; nothing to lock".into());
        return (None, notes);
    };

    let grid = match Grid::parse(matrix) {
        Ok(g) => g,
        Err(e) => {
            notes.push(format!("{e}; nothing to lock"));
            return (None, notes);
        }
    };
    let Some(offsets) = grid.resolve(&strands, &mut notes) else { return (None, notes) };
    let (export, carry_notes) = grid.cells_with_indices(&offsets, &strands, &version);
    notes.extend(carry_notes);
    if export.n_sequence_failed > 0 {
        notes.push(format!(
            "{} of {} declared motif(s) did not read back their own sequence; the mapping is not \
             usable and nothing is locked",
            export.n_sequence_failed,
            export.n_sequence_failed + export.n_sequence_verified
        ));
        return (None, notes);
    }
    (Some(export), notes)
}

/// One strand of one cell, walked.
#[derive(Debug, Clone)]
struct CellStrand {
    /// Columns the strand's characters reach, `(min, max)`; `(0, -1)` when it has none.
    /// A cell's width is the union over its strands, which is how far the next cell of
    /// the row is offset — so the box-drawing a cell is padded with counts.
    span_x: (i32, i32),
    /// Local grid position of each nucleotide, in picture order.
    seq_pos: Vec<Pos>,
    /// The strand's sequence, in picture order.
    sequence: String,
    /// Entry junction: outward direction and position, absent at a `5`/`3` terminus.
    entry: Option<(Dir, Pos)>,
    /// Exit junction: outward direction and position, absent at a `5`/`3` terminus.
    exit: Option<(Dir, Pos)>,
    /// Coordinates declared for this strand, nm, index-aligned with `seq_pos`; empty when
    /// the export gave none, or gave a count the sequence does not account for.
    coords_nm: Vec<[f64; 3]>,
    /// Each nucleotide's frame as declared (position in oxDNA units, a1, a3), index-aligned
    /// with `seq_pos`; empty unless the array holds exactly one entry per nucleotide.
    frames: Vec<Frame>,
    /// The frames the strand expects before its first and after its last coordinate
    /// (`dummy_ends`), when both are declared beside a full array.
    dummies: Option<[Frame; 2]>,
}

/// One declared nucleotide frame: position (oxDNA units), a1, a3.
pub type Frame = [[f64; 3]; 3];

/// A cell drawn in pyFuRNAce among cells that carry an import's coordinates: its own frames
/// and the frames it expects at the carried nucleotides it joins.
#[derive(Debug, Clone, PartialEq)]
pub struct CellSeat {
    /// `motif_type:row,col`, for the report.
    pub label: String,
    /// Global index of each site, index-aligned with `frames`.
    pub sites: Vec<usize>,
    /// Each site's frame in the cell's own coordinates.
    pub frames: Vec<Frame>,
    /// Each strand end that bonds to a carried nucleotide: that nucleotide's global index and
    /// the frame the cell expects there, in the cell's own coordinates.
    pub anchors: Vec<(usize, Frame)>,
}

/// Every cell of the declared matrix, walked but not yet placed in a global order.
#[derive(Debug)]
struct Grid {
    /// `(row, col) -> the cell's strands`, walked.
    cells: BTreeMap<(usize, usize), Vec<CellStrand>>,
    /// `(row, col) -> the cell's own declaration`, for type, autopairing and pairs.
    decls: BTreeMap<(usize, usize), CellDecl>,
    /// Occupied columns of each row, ascending.
    rows: Vec<Vec<usize>>,
}

/// What a cell declares about itself, beyond its strands.
#[derive(Debug, Clone)]
struct CellDecl {
    motif_type: String,
    autopairing: bool,
    lock_coords: bool,
    /// Declared pairs in local grid positions.
    pairs: Vec<(Pos, Pos)>,
    /// The tag `rnatwine pyfurnace-json` puts on every cell of an import's blueprint.
    tag: Option<CellTag>,
    /// The cell carries such a tag at all, well-formed or not: its coordinates are the
    /// import's, not pyFuRNAce's.
    carried: bool,
}

/// The tag a blueprint of an import puts on each cell (`pyfurnace_blueprint.py`,
/// `tag_cells`): per strand, in the strand's own order, each nucleotide's index in the import,
/// its letter there, its lock (`-1` when none), its position in the import, nm, and the import
/// indices it holds a lock contact with; and every lock's site count. pyFuRNAce keeps a cell's
/// extra attributes through save, load, copy and re-sequencing, so the import's locks travel
/// with the cells through an edit.
#[derive(Debug, Clone, Default)]
struct CellTag {
    import: String,
    nt: Vec<Vec<usize>>,
    seq: Vec<Vec<u8>>,
    lock: Vec<Vec<i64>>,
    nm: Vec<Vec<Option<[f64; 3]>>>,
    with: Vec<Vec<Vec<usize>>>,
    sizes: Vec<usize>,
}

/// Fewer sites than this hold no shape: a carried lock left with fewer is not caged.
pub const CARRIED_LOCK_MIN_SITES: usize = 3;

/// Whether a lock any of whose cells pyFuRNAce resized is still caged. It is not: a length
/// edit inside a measured region changes the contacts the measurement holds, and caging the
/// rest to the old shape strains the new stem against them (E 54.7 on the 7EZ0 test, 2 bp
/// added inside its 144-nt core), so resizing a locked stem drops its lock.
pub const CARRIED_LOCK_SURVIVES_RESIZE: bool = false;

/// One locked nucleotide a tag carries into the edited design.
#[derive(Debug, Clone)]
struct CarriedSite {
    import_idx: usize,
    global: usize,
    nm: [f64; 3],
    with: Vec<usize>,
    then: u8,
    now: u8,
}

/// What became of one import lock's sites.
#[derive(Debug, Clone, Default)]
struct CarryTally {
    sites: Vec<CarriedSite>,
    /// In cells whose strands no longer match their tag (a length edit).
    resized: usize,
    /// Tagged in more than one cell (a copied cell): which copy is meant cannot be told.
    ambiguous: usize,
}

fn tag_of(cell: &serde_json::Value) -> Option<CellTag> {
    use serde_json::Value;
    let t = cell.get("rnatwine")?;
    let idx = |v: &Value| v.as_u64().and_then(|x| usize::try_from(x).ok());
    let rows = |key: &str| -> Option<Vec<&Vec<Value>>> {
        t.get(key)?.as_array()?.iter().map(Value::as_array).collect()
    };
    let nt: Vec<Vec<usize>> =
        rows("nt")?.into_iter().map(|r| r.iter().map(idx).collect()).collect::<Option<_>>()?;
    let seq = t
        .get("seq")?
        .as_array()?
        .iter()
        .map(|s| s.as_str().map(|x| x.as_bytes().to_vec()))
        .collect::<Option<Vec<_>>>()?;
    let lock = rows("lock")?
        .into_iter()
        .map(|r| r.iter().map(Value::as_i64).collect())
        .collect::<Option<Vec<Vec<i64>>>>()?;
    let nm = rows("nm")?
        .into_iter()
        .map(|r| r.iter().map(point_nm).collect())
        .collect::<Vec<Vec<Option<[f64; 3]>>>>();
    let with = rows("with")?
        .into_iter()
        .map(|r| {
            r.iter().map(|w| w.as_array()?.iter().map(idx).collect::<Option<Vec<_>>>()).collect()
        })
        .collect::<Option<Vec<Vec<Vec<usize>>>>>()?;
    let sizes = t.get("sizes")?.as_array()?.iter().map(idx).collect::<Option<Vec<_>>>()?;
    let n = nt.len();
    if [seq.len(), lock.len(), nm.len(), with.len()].iter().any(|&k| k != n) {
        return None;
    }
    Some(CellTag {
        import: t.get("import").and_then(Value::as_str).unwrap_or("").to_string(),
        nt,
        seq,
        lock,
        nm,
        with,
        sizes,
    })
}

/// A node of the strand-join graph: one strand of one cell.
type Node = (usize, usize, usize);
/// A node's end: `0` is the entry side, `1` the exit side.
type Port = (Node, u8);

impl Grid {
    /// Walk every cell of the matrix.
    fn parse(matrix: &[serde_json::Value]) -> Result<Self, String> {
        let mut cells = BTreeMap::new();
        let mut decls = BTreeMap::new();
        let mut rows = Vec::new();
        for (y, row) in matrix.iter().enumerate() {
            let Some(row) = row.as_array() else {
                return Err("a matrix row is not a list".into());
            };
            let mut occupied = Vec::new();
            for (x, cell) in row.iter().enumerate() {
                if cell.is_null() {
                    continue;
                }
                let Some(sv) = cell.get("strands").and_then(|s| s.as_array()) else {
                    return Err(format!("the cell at {y},{x} declares no strands"));
                };
                let mut walked = Vec::with_capacity(sv.len());
                for s in sv {
                    walked.push(walk_strand(s).map_err(|e| format!("cell {y},{x}: {e}"))?);
                }
                if walked.is_empty() {
                    continue;
                }
                occupied.push(x);
                decls.insert((y, x), decl_of(cell));
                cells.insert((y, x), walked);
            }
            rows.push(occupied);
        }
        Ok(Self { cells, decls, rows })
    }

    /// Columns a cell spans, which is how far the next cell of its row is offset.
    fn num_char(&self, key: (usize, usize)) -> i32 {
        let spans = self.cells[&key].iter().map(|s| s.span_x).filter(|s| s.0 <= s.1);
        let (lo, hi) = spans.fold((i32::MAX, i32::MIN), |(lo, hi), (a, b)| (lo.min(a), hi.max(b)));
        if lo > hi {
            0
        } else {
            hi - lo + 1
        }
    }

    /// Junctions of a cell on one edge, in the exporter's own order: left and right edges
    /// by growing `(y, x)`, top and bottom by growing `(x, y)`.
    fn junctions(&self, key: (usize, usize), d: Dir) -> Vec<(Pos, Port)> {
        let mut out: Vec<(Pos, Port)> = Vec::new();
        for (si, s) in self.cells[&key].iter().enumerate() {
            for (port, j) in [(0u8, s.entry), (1u8, s.exit)] {
                if let Some((jd, jp)) = j {
                    if jd == d {
                        out.push((jp, ((key.0, key.1, si), port)));
                    }
                }
            }
        }
        if d.1 != 0 {
            out.sort_by_key(|(p, _)| (p.0, p.1));
        } else {
            out.sort_by_key(|(p, _)| (p.1, p.0));
        }
        out
    }

    /// Link the cells' junctions into the strand-join graph.
    ///
    /// Within a row the `i`-th right-edge junction of a cell meets the `i`-th left-edge
    /// junction of the next; between rows the `i`-th bottom-edge junction of a row meets
    /// the `i`-th top-edge junction of the row below, both ordered by column. Roles are
    /// not required to alternate: the exporter joins strands by position adjacency and
    /// inverts one when two like ends meet, so a strand may be traversed either way.
    fn links(&self) -> HashMap<Port, Port> {
        let mut link: HashMap<Port, Port> = HashMap::new();
        let add = |p: Port, q: Port, link: &mut HashMap<Port, Port>| {
            if !link.contains_key(&p) && !link.contains_key(&q) {
                link.insert(p, q);
                link.insert(q, p);
            }
        };
        for (y, occupied) in self.rows.iter().enumerate() {
            for w in occupied.windows(2) {
                let r = self.junctions((y, w[0]), (1, 0));
                let l = self.junctions((y, w[1]), (-1, 0));
                for (a, b) in r.iter().zip(l.iter()) {
                    add(a.1, b.1, &mut link);
                }
            }
        }
        for y in 0..self.rows.len().saturating_sub(1) {
            let down = self.row_edge(y, (0, 1));
            let up = self.row_edge(y + 1, (0, -1));
            for (a, b) in down.iter().zip(up.iter()) {
                add(a.1, b.1, &mut link);
            }
        }
        link
    }

    /// One row's junctions on its top or bottom edge, ordered by the column they sit in.
    fn row_edge(&self, y: usize, d: Dir) -> Vec<((i32, i32), Port)> {
        let mut out = Vec::new();
        let mut xoff = 0;
        for &x in &self.rows[y] {
            for (p, port) in self.junctions((y, x), d) {
                out.push(((xoff + p.0, p.1), port));
            }
            xoff += self.num_char((y, x));
        }
        out.sort_by_key(|(p, _)| *p);
        out
    }

    /// Place every cell-strand in the global nucleotide order.
    ///
    /// A component with a free end is walked from it; a component with none is closed in
    /// the picture and the exporter cut it somewhere, so every rotation is tried. A
    /// candidate is accepted only when it spells one of the design's `.top` strands, and
    /// only when exactly one candidate assignment does.
    fn resolve(
        &self,
        strands: &[String],
        notes: &mut Vec<String>,
    ) -> Option<BTreeMap<Node, (usize, bool)>> {
        let link = self.links();
        let nodes: Vec<Node> = self
            .cells
            .iter()
            .flat_map(|(&(y, x), ss)| (0..ss.len()).map(move |si| (y, x, si)))
            .collect();
        let mut comps: Vec<Vec<Node>> = Vec::new();
        let mut seen: HashSet<Node> = HashSet::new();
        for &n0 in &nodes {
            if seen.contains(&n0) {
                continue;
            }
            let mut stack = vec![n0];
            let mut comp = Vec::new();
            while let Some(u) = stack.pop() {
                if !seen.insert(u) {
                    continue;
                }
                comp.push(u);
                for port in [0u8, 1] {
                    if let Some(&(v, _)) = link.get(&(u, port)) {
                        stack.push(v);
                    }
                }
            }
            comps.push(comp);
        }

        let mut used: HashSet<usize> = HashSet::new();
        let mut chosen: Vec<(usize, Vec<(Node, bool)>)> = Vec::new();
        for comp in &comps {
            let free: Vec<Port> = comp
                .iter()
                .flat_map(|&n| [(n, 0u8), (n, 1u8)])
                .filter(|&(n, port)| {
                    let s = &self.cells[&(n.0, n.1)][n.2];
                    let end = if port == 0 { s.entry } else { s.exit };
                    end.is_none() || !link.contains_key(&(n, port))
                })
                .collect();
            let base = self.walk(&link, *free.first().unwrap_or(&(comp[0], 0)));
            let cands: Vec<Vec<(Node, bool)>> = if free.is_empty() {
                (0..base.len())
                    .flat_map(|i| {
                        let mut r = base[i..].to_vec();
                        r.extend_from_slice(&base[..i]);
                        let rev: Vec<(Node, bool)> =
                            r.iter().rev().map(|&(n, f)| (n, !f)).collect();
                        [r, rev]
                    })
                    .collect()
            } else {
                let rev: Vec<(Node, bool)> = base.iter().rev().map(|&(n, f)| (n, !f)).collect();
                vec![base.clone(), rev]
            };
            // Keyed on the index assignment of the nucleotide-bearing runs, not on the
            // candidate: two rotations differing only in where a sequence-free strand sits
            // give the same answer and must not read as an ambiguity.
            let mut hits: BTreeMap<(usize, RunAssignment), Vec<(Node, bool)>> = BTreeMap::new();
            for c in cands {
                let s = self.spell(&c);
                for (i, t) in strands.iter().enumerate() {
                    if !used.contains(&i) && *t == s {
                        hits.insert((i, self.assignment(&c)), c.clone());
                    }
                }
            }
            if hits.len() != 1 {
                notes.push(format!(
                    "the export's grid walk gave {} strand match(es) for a run of {} \
                     nucleotide(s) in {} declared piece(s); the mapping is not resolvable and \
                     nothing is locked",
                    hits.len(),
                    self.spell(&base).len(),
                    comp.len()
                ));
                return None;
            }
            let ((i, _), c) = hits.into_iter().next().expect("one hit");
            used.insert(i);
            chosen.push((i, c));
        }
        if used.len() != strands.len() {
            notes.push(format!(
                "the export's grid walk resolved {} of the design's {} strand(s); nothing is \
                 locked",
                used.len(),
                strands.len()
            ));
            return None;
        }
        chosen.sort_by_key(|(i, _)| *i);
        let mut offsets: BTreeMap<Node, (usize, bool)> = BTreeMap::new();
        let mut o = 0;
        for (_, path) in &chosen {
            for &(n, fwd) in path {
                let len = self.cells[&(n.0, n.1)][n.2].sequence.len();
                if len > 0 {
                    offsets.insert(n, (o, fwd));
                }
                o += len;
            }
        }
        Some(offsets)
    }

    /// Follow the join graph from one end of one strand to the far end of the component.
    fn walk(&self, link: &HashMap<Port, Port>, start: Port) -> Vec<(Node, bool)> {
        let mut out = Vec::new();
        let mut visited: HashSet<Node> = HashSet::new();
        let mut cur = start;
        loop {
            let (n, port) = cur;
            if !visited.insert(n) {
                break;
            }
            out.push((n, port == 0));
            match link.get(&(n, 1 - port)) {
                Some(&next) => cur = next,
                None => break,
            }
        }
        out
    }

    /// The bases a candidate order spells, 5' to 3'.
    fn spell(&self, path: &[(Node, bool)]) -> String {
        let mut s = String::new();
        for &(n, fwd) in path {
            let seq = &self.cells[&(n.0, n.1)][n.2].sequence;
            if fwd {
                s.push_str(seq);
            } else {
                s.extend(seq.chars().rev());
            }
        }
        s
    }

    /// Where a candidate order puts each nucleotide-bearing run.
    fn assignment(&self, path: &[(Node, bool)]) -> RunAssignment {
        let mut out = Vec::new();
        let mut o = 0;
        for &(n, fwd) in path {
            let len = self.cells[&(n.0, n.1)][n.2].sequence.len();
            if len > 0 {
                out.push((n, fwd, o));
            }
            o += len;
        }
        out
    }

    /// Assemble the reported cells from the resolved offsets.
    fn cells_with_indices(
        &self,
        offsets: &BTreeMap<Node, (usize, bool)>,
        strands: &[String],
        version: &str,
    ) -> (Export, Vec<String>) {
        let global: String = strands.concat();
        let mut out = Vec::new();
        let mut verified = 0;
        let mut failed = 0;
        // (import, lock) -> its sites, and how many each import index is tagged.
        let mut tally: BTreeMap<(String, usize), CarryTally> = BTreeMap::new();
        let mut seen: HashMap<(String, usize), usize> = HashMap::new();
        let mut sizes: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        // Nucleotides of the cells that carry an import's coordinates; a cell drawn in
        // pyFuRNAce that bonds to one is a seat.
        let mut carried_nt: HashSet<usize> = HashSet::new();
        for (&(y, x), ss) in &self.cells {
            if self.decls[&(y, x)].carried {
                for (si, s) in ss.iter().enumerate() {
                    if let Some(&(start, _)) = offsets.get(&(y, x, si)) {
                        carried_nt.extend(start..start + s.sequence.len());
                    }
                }
            }
        }
        let mut seats = Vec::new();
        for (&(y, x), ss) in &self.cells {
            let tag = self.decls[&(y, x)].tag.as_ref();
            let drawn = !carried_nt.is_empty() && !self.decls[&(y, x)].carried;
            let mut seat_frames: Vec<Frame> = Vec::new();
            let mut anchors: Vec<(usize, Frame)> = Vec::new();
            let mut seat_ok = drawn;
            if let Some(t) = tag {
                sizes.entry(t.import.clone()).or_insert_with(|| t.sizes.clone());
            }
            // Site order is the cell's own `sequence` order: its strands in declaration
            // order, each 5' to 3'. That is the order `coords` and `basepair` are in.
            let mut sites = Vec::new();
            let mut sequence = String::new();
            let mut coords = Vec::new();
            let mut missing = 0;
            let mut site_of: HashMap<Pos, usize> = HashMap::new();
            for (si, s) in ss.iter().enumerate() {
                if s.sequence.is_empty() {
                    continue;
                }
                let Some(&(start, fwd)) = offsets.get(&(y, x, si)) else { continue };
                let n = s.sequence.len();
                if let Some(t) = tag {
                    carry_strand(t, si, s, start, fwd, &mut tally, &mut seen);
                }
                if seat_ok {
                    // The array runs in the strand's own order, so its first dummy precedes the
                    // first coordinate: the global predecessor when the run is forward.
                    seat_ok = s.frames.len() == n;
                    seat_frames.extend(s.frames.iter().copied());
                    if let Some([d0, d1]) = s.dummies {
                        let (before, after) = (start.checked_sub(1), Some(start + n));
                        let (n0, n1) = if fwd { (before, after) } else { (after, before) };
                        for (nb, d) in [(n0, d0), (n1, d1)] {
                            if let Some(nb) = nb.filter(|g| carried_nt.contains(g)) {
                                anchors.push((nb, d));
                            }
                        }
                    }
                }
                for (j, p) in s.seq_pos.iter().enumerate() {
                    site_of.insert(*p, sites.len());
                    sites.push(start + if fwd { j } else { n - 1 - j });
                    match s.coords_nm.get(j) {
                        Some(c) => coords.push(*c),
                        None => {
                            missing += 1;
                            coords.push([f64::NAN; 3]);
                        }
                    }
                }
                sequence.push_str(&s.sequence);
            }
            if sites.is_empty() {
                continue;
            }
            let decl = self.decls[&(y, x)].clone();
            let mut pairs: Vec<(usize, usize)> = decl
                .pairs
                .iter()
                .filter_map(|(a, b)| match (site_of.get(a), site_of.get(b)) {
                    (Some(&i), Some(&j)) if i != j => Some((i.min(j), i.max(j))),
                    _ => None,
                })
                .collect();
            pairs.sort_unstable();
            pairs.dedup();
            // The gate: the assigned indices must spell the cell's own sequence when read
            // out of the design's own. A cage on the wrong nucleotides is silently wrong,
            // so this is checked per cell rather than inferred from the whole-design match.
            let read: String = sites
                .iter()
                .map(|&g| global.as_bytes().get(g).map_or('?', |&b| b as char))
                .collect();
            if read == sequence {
                verified += 1;
            } else {
                failed += 1;
            }
            if seat_ok && !anchors.is_empty() && read == sequence {
                seats.push(CellSeat {
                    label: format!("{}:{y},{x}", decl.motif_type),
                    sites: sites.clone(),
                    frames: seat_frames,
                    anchors,
                });
            }
            out.push(MotifCell {
                row: y,
                col: x,
                motif_type: decl.motif_type,
                autopairing: decl.autopairing,
                sites,
                sequence,
                coords_nm: coords,
                pairs,
                n_missing_coords: missing,
                lock_coords: decl.lock_coords,
                measured: false,
            });
        }
        let (carried, notes) = carried_locks(tally, &seen, &sizes);
        let n_carried = carried.len();
        out.extend(carried);
        let export = Export {
            version: version.to_string(),
            cells: out,
            n_carried,
            n_nt: global.len(),
            n_sequence_verified: verified,
            n_sequence_failed: failed,
            seats,
            carried_nt: {
                let mut v: Vec<usize> = carried_nt.iter().copied().collect();
                v.sort_unstable();
                v
            },
        };
        (export, notes)
    }
}

/// One strand's tagged nucleotides into the tally. A strand that no longer matches its tag
/// (pyFuRNAce resized the cell) carries none of its locked sites.
fn carry_strand(
    t: &CellTag,
    si: usize,
    s: &CellStrand,
    start: usize,
    fwd: bool,
    tally: &mut BTreeMap<(String, usize), CarryTally>,
    seen: &mut HashMap<(String, usize), usize>,
) {
    let n = s.sequence.len();
    let (Some(nt), Some(lock)) = (t.nt.get(si), t.lock.get(si)) else { return };
    if nt.len() != n || lock.len() != n {
        for &k in lock {
            if let Ok(k) = usize::try_from(k) {
                tally.entry((t.import.clone(), k)).or_default().resized += 1;
            }
        }
        return;
    }
    for j in 0..n {
        *seen.entry((t.import.clone(), nt[j])).or_default() += 1;
        let Ok(k) = usize::try_from(lock[j]) else { continue };
        let Some(Some(nm)) = t.nm.get(si).and_then(|r| r.get(j)) else { continue };
        tally.entry((t.import.clone(), k)).or_default().sites.push(CarriedSite {
            import_idx: nt[j],
            global: start + if fwd { j } else { n - 1 - j },
            nm: *nm,
            with: t.with.get(si).and_then(|r| r.get(j)).cloned().unwrap_or_default(),
            then: t.seq.get(si).and_then(|r| r.get(j)).copied().unwrap_or(b'?'),
            now: s.sequence.as_bytes()[j],
        });
    }
}

/// The import locks the tags carry, as measured cells, and a line per import saying what an
/// edit did to them.
fn carried_locks(
    tally: BTreeMap<(String, usize), CarryTally>,
    seen: &HashMap<(String, usize), usize>,
    sizes: &BTreeMap<String, Vec<usize>>,
) -> (Vec<MotifCell>, Vec<String>) {
    let mut cells = Vec::new();
    let mut notes = Vec::new();
    let mut whole: BTreeMap<String, usize> = BTreeMap::new();
    for ((import, k), mut t) in tally {
        let before = t.sites.len();
        t.sites.retain(|c| seen.get(&(import.clone(), c.import_idx)).copied().unwrap_or(0) == 1);
        t.ambiguous = before - t.sites.len();
        t.sites.sort_by_key(|c| c.global);
        let size = sizes.get(&import).and_then(|v| v.get(k)).copied().unwrap_or(before);
        let lost = size.saturating_sub(before + t.resized);
        let relettered = t.sites.iter().filter(|c| c.then != c.now).count();
        let label = format!("lock {} of {import}", k + 1);
        let n = t.sites.len();
        if n == size && relettered == 0 {
            *whole.entry(import.clone()).or_default() += 1;
        } else {
            let mut why = Vec::new();
            if t.resized > 0 {
                why.push(format!("{} in cells pyFuRNAce resized", t.resized));
            }
            if lost > 0 {
                why.push(format!("{lost} in cells replaced or removed"));
            }
            if t.ambiguous > 0 {
                why.push(format!("{} tagged in more than one cell", t.ambiguous));
            }
            let mut line = format!("{label}: {n} of {size} site(s) carried");
            if !why.is_empty() {
                line.push_str(&format!("; not carried: {}", why.join(", ")));
            }
            if relettered > 0 {
                line.push_str(&format!(
                    "; {relettered} carry new letters, held at the import's shape"
                ));
            }
            if t.resized > 0 && !CARRIED_LOCK_SURVIVES_RESIZE {
                line.push_str("; a cell of it was resized, so the lock is dropped");
            } else if n < CARRIED_LOCK_MIN_SITES {
                line.push_str(&format!("; fewer than {CARRIED_LOCK_MIN_SITES} left, not caged"));
            }
            notes.push(line);
        }
        if n < CARRIED_LOCK_MIN_SITES || (t.resized > 0 && !CARRIED_LOCK_SURVIVES_RESIZE) {
            continue;
        }
        let local: HashMap<usize, usize> =
            t.sites.iter().enumerate().map(|(i, c)| (c.import_idx, i)).collect();
        let mut pairs: Vec<(usize, usize)> = t
            .sites
            .iter()
            .enumerate()
            .flat_map(|(i, c)| {
                c.with.iter().filter_map(|p| local.get(p)).map(move |&j| (i.min(j), i.max(j)))
            })
            .filter(|(i, j)| i != j)
            .collect();
        pairs.sort_unstable();
        pairs.dedup();
        cells.push(MotifCell {
            row: k,
            col: 0,
            motif_type: format!("ImportedMotif ({label})"),
            autopairing: false,
            sites: t.sites.iter().map(|c| c.global).collect(),
            sequence: t.sites.iter().map(|c| char::from(c.now)).collect(),
            coords_nm: t.sites.iter().map(|c| c.nm).collect(),
            pairs,
            n_missing_coords: 0,
            lock_coords: true,
            measured: true,
        });
    }
    for (import, n) in whole {
        notes.insert(
            0,
            format!("{n} import lock(s) of {import} carried whole by the cells' RNAtwine tags"),
        );
    }
    (cells, notes)
}

/// Read a cell's own declarations: type, autopairing, and the declared pair map.
fn decl_of(cell: &serde_json::Value) -> CellDecl {
    let pairs = cell
        .get("basepair")
        .and_then(|b| b.as_object())
        .map(|m| {
            m.iter().filter_map(|(k, v)| Some((parse_pos(k)?, parse_pos(v.as_str()?)?))).collect()
        })
        .unwrap_or_default();
    CellDecl {
        motif_type: cell
            .get("motif_type")
            .and_then(|x| x.as_str())
            .unwrap_or("unknown")
            .to_string(),
        autopairing: cell.get("autopairing").and_then(serde_json::Value::as_bool).unwrap_or(true),
        lock_coords: cell.get("lock_coords").and_then(serde_json::Value::as_bool).unwrap_or(false),
        pairs,
        tag: tag_of(cell),
        carried: cell.get("rnatwine").is_some(),
    }
}

/// `"x,y"` as a grid position.
fn parse_pos(s: &str) -> Option<Pos> {
    let (a, b) = s.split_once(',')?;
    Some((a.trim().parse().ok()?, b.trim().parse().ok()?))
}

/// Walk one strand's picture, mirroring the exporter's own tracer.
///
/// Every character occupies a grid cell, including the box-drawing ones; the corner
/// characters turn the direction and the nucleotide characters record a site. `5` and `3`
/// mark a chain terminus, which is a junction the assembly cannot join through.
fn walk_strand(s: &serde_json::Value) -> Result<CellStrand, String> {
    let pic = s.get("strand").and_then(|x| x.as_str()).unwrap_or("");
    let sequence = s.get("sequence").and_then(|x| x.as_str()).unwrap_or("").to_string();
    let start = s
        .get("start")
        .and_then(|x| x.as_str())
        .and_then(parse_pos)
        .ok_or("a strand declares no start position")?;
    let dir0 = s
        .get("direction")
        .and_then(|x| x.as_str())
        .and_then(parse_pos)
        .ok_or("a strand declares no direction")?;

    let (mut x, mut y) = start;
    let (mut dx, mut dy) = dir0;
    let mut seq_pos = Vec::new();
    let mut last = start;
    let mut span = (i32::MAX, i32::MIN);
    for raw in pic.chars() {
        let mut c = match raw {
            '-' => '\u{2500}',
            '|' => '\u{2502}',
            '+' => '\u{253c}',
            '=' | ':' | '*' | '!' => '\u{250a}',
            other => other,
        };
        if c == '/' {
            c = if dx == -1 || dy == -1 { '\u{256d}' } else { '\u{256f}' };
        } else if c == '\\' {
            c = if dx == 1 || dy == -1 { '\u{256e}' } else { '\u{2570}' };
        }
        if NUCLEOTIDE_CHARS.contains(c) {
            seq_pos.push((x, y));
        }
        last = (x, y);
        span = (span.0.min(x), span.1.max(x));
        if matches!(c, '\u{2570}' | '\u{256e}' | '\\') {
            std::mem::swap(&mut dx, &mut dy);
        } else if matches!(c, '\u{256d}' | '\u{256f}' | '/') {
            let (a, b) = (-dy, -dx);
            dx = a;
            dy = b;
        }
        x += dx;
        y += dy;
    }
    if seq_pos.len() != sequence.chars().count() {
        return Err(format!(
            "a strand's picture holds {} nucleotide character(s) against a sequence of {}",
            seq_pos.len(),
            sequence.chars().count()
        ));
    }
    let first_ch = pic.chars().next();
    let last_ch = pic.chars().last();
    let terminus = |c: Option<char>| matches!(c, Some('5') | Some('3'));
    let entry =
        if pic.is_empty() || terminus(first_ch) { None } else { Some(((-dir0.0, -dir0.1), start)) };
    let exit = if pic.is_empty() || terminus(last_ch) { None } else { Some(((dx, dy), last)) };
    let coords_nm = strand_coords(s, seq_pos.len());
    let (frames, dummies) = strand_frames(s, seq_pos.len());
    Ok(CellStrand { span_x: span, seq_pos, sequence, entry, exit, coords_nm, frames, dummies })
}

/// A strand's declared frames and its two dummy ends, oxDNA units, when the array holds one
/// entry per nucleotide; nothing otherwise (a stripped-dummy strand has no dummy left).
fn strand_frames(s: &serde_json::Value, n_sites: usize) -> (Vec<Frame>, Option<[Frame; 2]>) {
    let Some(c) = s.get("coords") else { return (Vec::new(), None) };
    let arr = c.get("array").and_then(|a| a.as_array()).map_or(&[][..], |a| a.as_slice());
    let frames: Vec<Frame> = arr.iter().filter_map(frame_of).collect();
    if n_sites == 0 || frames.len() != n_sites || arr.len() != n_sites {
        return (Vec::new(), None);
    }
    let d = c.get("dummy_ends").and_then(|d| d.as_array());
    let dummies = match (
        d.and_then(|d| d.first()).and_then(frame_of),
        d.and_then(|d| d.get(1)).and_then(frame_of),
    ) {
        (Some(a), Some(b)) => Some([a, b]),
        _ => None,
    };
    (frames, dummies)
}

/// One coordinate entry `[[position], [a1], [a3]]` as written, oxDNA units.
fn frame_of(v: &serde_json::Value) -> Option<Frame> {
    let rows = v.as_array()?;
    if rows.len() < 3 {
        return None;
    }
    let row = |k: usize| -> Option<[f64; 3]> {
        let r = rows[k].as_array()?;
        if r.len() < 3 {
            return None;
        }
        Some([r[0].as_f64()?, r[1].as_f64()?, r[2].as_f64()?])
    };
    Some([row(0)?, row(1)?, row(2)?])
}

/// A strand's declared coordinates, nm, one per nucleotide.
///
/// The exporter may strip a strand's first and last coordinate into `dummy_ends` while the
/// sequence still counts them — its own loader rejects that file, and the aptamer of one
/// design is written that way. Splice them back when the counts say so; otherwise a count
/// the sequence does not account for yields no coordinates, and the cell is not caged.
fn strand_coords(s: &serde_json::Value, n_sites: usize) -> Vec<[f64; 3]> {
    let Some(c) = s.get("coords") else { return Vec::new() };
    let arr = c.get("array").and_then(|a| a.as_array()).map_or(&[][..], |a| a.as_slice());
    let dummy = c.get("dummy_ends").and_then(|d| d.as_array());
    let lead = dummy.and_then(|d| d.first()).filter(|d| triple(d).is_some());
    let tail = dummy.and_then(|d| d.get(1)).filter(|d| triple(d).is_some());
    let mut out: Vec<[f64; 3]> = Vec::with_capacity(n_sites);
    if arr.len() + 2 == n_sites {
        if let (Some(a), Some(b)) = (lead, tail) {
            out.extend(triple(a));
            out.extend(arr.iter().filter_map(triple));
            out.extend(triple(b));
        }
    } else if arr.len() == n_sites {
        out.extend(arr.iter().filter_map(triple));
    }
    if out.len() == n_sites {
        out
    } else {
        Vec::new()
    }
}

/// The position of one oxDNA coordinate entry, `[[position], [a1], [a3]]`, in nm.
/// `[x, y, z]`, nm, as a tag writes a position; `None` for `null` or anything else.
fn point_nm(v: &serde_json::Value) -> Option<[f64; 3]> {
    let p = v.as_array()?;
    match p.as_slice() {
        [x, y, z] => Some([x.as_f64()?, y.as_f64()?, z.as_f64()?]),
        _ => None,
    }
}

fn triple(v: &serde_json::Value) -> Option<[f64; 3]> {
    let p = v.as_array()?.first()?.as_array()?;
    if p.len() < 3 {
        return None;
    }
    let g = |i: usize| p[i].as_f64();
    Some([
        g(0)? * crate::units::OXU_TO_NM,
        g(1)? * crate::units::OXU_TO_NM,
        g(2)? * crate::units::OXU_TO_NM,
    ])
}

#[cfg(test)]
#[path = "../tests/io_pyfurnace_json.rs"]
mod tests;
