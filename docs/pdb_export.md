# Atomistic PDB export

How all-atom coordinates are produced: helix construction, the pass ordering that
attributes each nucleotide to exactly one pass, backbone repair, and the residue library.

---

## `rnatwine-pdb/src/crossover_unit.rs`

### Crossover linkage from the deposit prior

From `pub fn close_crossovers(`.

#### The defect it addresses

At a crossover the two flanking nucleotides belong to different ideal helices,
each placed on its own coarse sites. With the coarse crossover edges rested on
the deposit span (`crossover_rest_source = "deposit"`, `units::CROSSOVER_REST_NM`
= 0.920 nm) the exported C1'-C1' across a crossover is 8.5-8.6 A against the
deposits' 8.8-9.2 A — but the two A-form sugars still present O3' and P to the
wrong sides, and O3'-P sits at 5-9 A. The phosphate rotation
(`repair::close_backbone`, `repair::repair_crossover_linkage`) reaches
`LINK_O3_C5_MAX_ANG` = 4.2 A of O3'-C5' at most, so on the tile designs it
closes almost none of them (0/16 and 4/20 after step 1 of this work).

In the deposits (88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL, 7PTK) the step
closes because nucleotide *i* — the 3' side of the first helix — flips to a
C2'-endo sugar (delta ~133 deg, 71/88) and nucleotide *i+1* takes one of two
alpha/gamma families (F1: alpha g+, n = 34; F2: alpha g-, n = 54) while staying
C3'-endo. A rigid base-frame unit cut from those deposits does not close the
linkage when transplanted (rebuilt O3'-P 2.6 +/- 1.0 A, 12% within 0.2 A — the
4-6 A base-frame noise floor of the deposits themselves), so the port fits the
backbone rather than copying it.

#### What it does

For each `crossov`-class covalent edge of the case (`crossover_steps`), with the
bases, glycosidic bonds and C1' atoms of both nucleotides immovable, the mobile
atoms are `MOBILE_I` = C4', C3', O3', C2', O2', C5', O5', P, OP1, OP2 of *i* and
`MOBILE_J` = P, OP1, OP2, O5', C5', C4' of *i+1*. Their Cartesian coordinates
are minimised with the crate's Powell (`powell::minimize_powell`,
`UNIT_XTOL` = 1e-3 A, `UNIT_FTOL` = 1e-4, `UNIT_MAXFEV` = 200 000 per family)
under a sum of squared, sigma-scaled restraints:

| term | target | width |
|---|---|---|
| every intra-residue bond a mobile atom takes part in | the residue library's A-form monomer (`InternalTargets::from_monomer`) | `UNIT_BOND_SD_ANG` = 0.02 A |
| O3'(i)-P, P-O5', O5'-C5' of the linkage | `repair::LINK_O3_P_ANG` 1.61, `LINK_P_O5_ANG` 1.60, `LINK_O5_C5_ANG` 1.42 A | 0.02 A |
| every intra-residue bond angle a mobile atom takes part in, plus N-C1'-C2' | the monomer | `UNIT_ANGLE_SD_DEG` = 3 deg |
| C3'-O3'-P, O3'-P-O5', P-O5'-C5', O3'-P-OP | `LINK_C3_O3_P_DEG` 120.5, `LINK_O3_P_O5_DEG` 103.8, `LINK_P_O5_C5_DEG` 120.7, `LINK_O3_P_OP_DEG` 108.1 deg — means over the 543 bonded steps of 7PTQ chain C | 3 deg |
| the four sugar stereocentres (signed volumes) | the monomer | `UNIT_CHIRAL_SD_ANG3` = 0.3 A^3 (a mirror image is 17 sigma away) |
| repulsion from every placed atom at graph distance >= 4, or in another residue | none below `UNIT_REPULSE_ANG` = 2.8 A; 1-4 pairs below `UNIT_REPULSE_14_ANG` = 2.6 A | `UNIT_REPULSE_SD_ANG` = 0.05 A |
| the seven step torsions delta(i), epsilon(i), zeta(i), alpha(i+1), beta(i+1), gamma(i+1), delta(i+1) | the family's circular mean (`FAMILIES`) | the family's circular sd, times `UNIT_TORSION_WEIGHT` = 1 |

Both families are fitted from the current coordinates and the lower objective
wins ("chosen by best fit of the two"). The solution is accepted when O3'-P is
inside `repair::BOND_TARGET_ANG` +/- `BOND_TOL_ANG` (1.60 +/- 0.15 A), the worst
restrained bond angle is within `UNIT_ANGLE_MAX_DEG` = 30 deg, and no moved atom
lies within `UNIT_CLASH_ANG` = 2.2 A of a placed atom it is not bonded to
(graph distance >= 3). Otherwise the two nucleotides are left exactly as placed
and the step falls to the phosphate rotation — the same code path as before,
so a rejected step is byte-identical to the legacy export.

The two crossovers of one junction interdigitate, so an unfitted neighbour's
own mobile atoms — still in their open A-form pose — are not obstacles: they
are excluded from the repulsion and the clash check until that step has been
fitted, and the steps rejected on the first sweep are retried once every
neighbour is final. Processing order is nucleotide order; every container is a
`BTreeMap`, so two runs are bit-identical (asserted).

#### What it reports

`CrossoverUnitReport`: per step the O3'-P before, after the fit and at the end
of the export, the family, objective, evaluations, closest contact and its
pair, bond-angle rms/max, the seven torsions, the method — `Prior` (accepted),
`Rotation` (rejected or skipped, then closed by the later passes),
`Unreachable` — and a note. The CLI prints the counts line
(`crossover steps N: closed-by-prior a / closed-by-rotation b / unreachable c`)
with the seam defect count, and one line per step the prior did not close.

#### What it does not claim

The prior is soft: on a start that already nearly closes it does not by itself
drive the pucker to C2'-endo (the 7PTQ fixture test reports delta(i) rather
than asserting it). Where the coarse geometry demands the flip most fitted
crossovers do go C2'-endo, but bond angles are strained by 2-11 deg rms on the
tile designs — a restrained closure, not a deposit copy. Every accepted step
satisfies the acceptance test above; nothing else is asserted about it.

#### Legacy

`crossover_unit = "rotate"` (`Flags::legacy_python()`,
`ExportOptions::legacy_python()`) skips the pass; with
`crossover_rest_source = "inferred"` the export is byte-identical to the
pre-existing one. The parity tests build on `ExportOptions::legacy_python()`.

---

## `rnatwine-pdb/src/duplex.rs`

### A-form helix construction

From `pub fn build_duplex(`.

An antiparallel A-form duplex, as `(strand_a, strand_b)`.

Both strands are 5'->3', and `strand_b[k]` is the Watson-Crick partner of
`strand_a[len - 1 - k]`; a caller wanting pair-`i`-aligned lists must
reverse B.

Strand B is generated by applying the `STEP_FLIP` dyad to each A-residue
frame, which puts the two strands antiparallel and in register.

#### Errors

Never, currently: an unknown base falls back through
`crate::residues::lib_base` to `A` and an uncomplementable one to `N`,
which `lib_base` also maps to `A`. The `Result` is kept so a future
stricter library cannot become a silent substitution.

### build_strand

From `pub fn build_strand(lib: &BTreeMap<char, Residue>, seq: &str) -> Vec<Residue>`.

One 5'->3' A-form strand.

Exactly helical by construction; the backbone closes with O3'(i)-P(i+1)
at 1.595 A (std dev below 0.001), a consequence of the recursion rather
than an input to it.

### let fb = matmul(&sflip, &f);

From `let fb = matmul(&sflip, &f);`.

The rotation is a plain matrix product (column convention) while
the translation is a row-vector product; this asymmetry must be
kept as written.

### assert!(

From `assert!(`.

The spread is not numerical noise: the step matrices are stored
to finite precision, so the recursion's bond is uniform to about
a milliangstrom rather than exactly.

---

## `rnatwine-pdb/src/export.rs`

### Pass ordering and claim-once invariant

The export driver: the placement passes in order, then the repairs.

#### The order is the algorithm

Helical stacks first — they carry most of the structure and every other
placement references them. Then the passes that need a placed neighbour to
anchor against, then the ones that only need a coarse coordinate, then the
repairs. Each pass may claim only nucleotides no earlier pass took, so
reordering two passes silently changes which one owns a contested
nucleotide.

### kl_relax_ends: retracted flag

From `pub kl_relax_ends: bool,`.

**RETRACTED — leave `false`.** See `kl::place_kl_rigid`: it fixes
overlaps by breaking flanking-nucleotide-to-rung bonds instead. Overlaps
are a cost of the junction correction, not a bug to relax away.

Exposed only because it cannot default on if it is a field with a
`Default` of `false`; a GUI must not surface it as a checkbox.

### stack_axis_flip parity flag

From `pub stack_axis_flip: bool,`.

Invert the stack bend axis. **Not a modelling option — leave `false`.**

`stack_atoms` bends each helical piece about its leading principal axis,
whose sign an SVD does not determine. This flag exists so a parity test
can attribute a coordinate deviation to that ambiguity by exporting under
both signs. A GUI must not surface it.

### export_pdb standalone entry point

From `pub fn export_pdb(`.

Write an atomistic PDB for a design, WITHOUT running a relaxation.

The standalone path — hand it a built case and the coordinates to export,
and it resolves the sequence, places every atom, writes the file and
measures the result.

`pos_ang` may be the design's own built coordinates or a relaxed set; the
topology comes from `case` either way. This must work from both, since the
app can export before or after solving.

#### Errors

`Error::Inconsistent` when the coordinate count disagrees with the
topology's — that means `pos_ang` is a configuration of a DIFFERENT design,
which would otherwise corrupt every placement silently. Otherwise propagates
`export` and the writer.

### pub random_sequence_seed: Option<u64>,

From `pub random_sequence_seed: Option<u64>,`.

Seed for the pair-consistent random sequence used when a design carries
N/K placeholders. `None` restores the all-G behaviour, which gives every
pyrimidine position a purine ring and a wrong C1'-N1 glycosidic bond —
wrong, kept only for bug-for-bug comparison.

### pub n_from_linkers: usize,

From `pub n_from_linkers: usize,`.

Claimed by the generic linker pass. **Nonzero is normal** — these are
unpaired nucleotides with no library motif. KL coverage must be checked
per design via `n_kl_units` against `kl_unit_runs`, never inferred from
this count.

### export

From `pub fn export(`.

Full-atom coordinates for a whole design, in one call.

Python: `io/pdb.py::export`. Returns `(atoms_by_index, report)`.

#### Errors

Propagates the residue library, the duplex builder and `apply_bend`.

### let mut pieces: Vec<&[(usize, usize)]> = vec![&seg[..]];

From `let mut pieces: Vec<&[(usize, usize)]> = vec![&seg[..]];`.

A long stack must be split before fitting: a single circular arc
cannot follow a helix that curves substantially, and the grid search
fails SILENTLY. Pieces target ~11 bp (one helical turn) and are cut on
base-pair-step boundaries.

### let (short_at, n_short) = place::place_short_paired_runs(cas

From `let (short_at, n_short) = place::place_short_paired_runs(case, &placed, pos_ang, seq, &lib)?;`.

── 2. short paired runs ────────────────────────────────────────────────
Runs before the free/linker pass, so those nucleotides are claimed with
an inherited helix frame instead of no frame at all.

### let (ku, kl_rep) = kl::place_kl_rigid(case, pos_ang, seq, &v

From `let (ku, kl_rep) = kl::place_kl_rigid(case, pos_ang, seq, &variants, opts.kl_relax_ends);`.

── 3. kissing loops, as rigid library units ────────────────────────────
Overwrites `stack_atoms` duplex atoms with real KL geometry where the
two overlap — intended, and why the KL pass runs after the stacks rather
than before them.

### let mut closure = ClosureReport

From `let mut closure = ClosureReport`.

── 7. backbone closure ─────────────────────────────────────────────────
Bases are where the helix and the motifs put them; only the flexible
backbone turns to reach across junctions.

### resolve_sequence

From `pub fn resolve_sequence(`.

Resolve the sequence by preference order: the `.top` beside the `.dat`,
the design `.txt`'s `Sequence:` block, then a random pair-consistent draw.

#### Errors

Never — the random fallback always succeeds. `Result` is kept so a future
stricter policy (refusing to invent bases) has somewhere to report.

---

## `rnatwine-pdb/src/kl.rs`

### KL_UNIT_FIRST_RES

From `pub const KL_UNIT_FIRST_RES: i32 = 3;`.

Chain K residue number of the first nucleotide of a design KL half — the
outer A:A bulge member.

**Must not be recalibrated** without also checking `kl_unit_runs`'
boundaries, which depend on it.

### kl_unit_runs

From `pub fn kl_unit_runs(case: &RelaxationCase, pos_ang: &[Vec3]) -> Vec<Vec<usize>>`.

The contiguous nucleotide runs making up each kissing-loop half.

Delegated to `rnatwine_core::model::kissing_loop::kl_unit_runs`.

Note the unit conversion: core works in nm and this module in Angstrom.

### let _ = pos_ang;

From `let _ = pos_ang;`.

Reads `case.pos_built`, NOT `pos_ang`. `pos_ang` is used only to clamp
the index range; using export coordinates here would change which
bulge pairs are detected and so which nucleotides each half claims.

### kl_worst_gap

From `pub fn kl_worst_gap(case: &RelaxationCase, key: &str, pos_ang: &[Vec3]) -> f64`.

Worst rung gap of one KL, Angstrom, measured on the structure BEING EXPORTED.

Must use `pos_ang`, not built geometry: the formed/open gate in
`place_kl_rigid` must judge a loop by the structure it is exporting, not
by built geometry, since the two can disagree on whether a loop is closed.

### ref_c1

From `fn ref_c1(by_base: &BTreeMap<String, Residue>) -> Option<Vec3>`.

C1' of a per-position variant dict.

Backbone is variant-independent, so any variant works; the sorted order makes
the choice deterministic.

### let mut fits: Vec<(rnatwine_core::linalg::Mat3, Vec3, f64)>

From `let mut fits: Vec<(rnatwine_core::linalg::Mat3, Vec3, f64)> = Vec::new();`.

Fit each half INDEPENDENTLY on the solved coordinates. A KL must keep
exact library geometry per half (it is a rigid motif) while the
half-to-half interface the solver produced is preserved — a single
whole-unit fit would overwrite that with the library's own.

### aa_pair_template

From `pub fn aa_pair_template(`.

The A:A pair as the library builds it: two residues centred on their midpoint.

The geometry comes from an in-run A:A in the design's own KL unit rather than
an invented ideal. `None` when the design has no in-run A:A.

The A:A is a run endpoint pair; which endpoint pairs with which depends on
strand direction and must come from the design's own bulge detection.

### let mut src: Vec<Vec3> = Vec::new();

From `let mut src: Vec<Vec3> = Vec::new();`.

Superpose on every atom the anchor pair shares with what is placed.
An A:A bulge sits at a helix end, so typically only one anchor row is
available — two C1' points, which fixes an axis but not a rotation
about it.

### let wa = seq.get(a).copied();

From `let wa = seq.get(a).copied();`.

The template is an A:A pair, so it may only be used where both designed
bases are adenine: `bulge_pairs` is geometric and also matches A:U /
A:C steps, and applying the A:A template there would hand a pyrimidine
an adenine ring.

### if let Some(&want) = seq.get(nt)

From `if let Some(&want) = seq.get(nt)`.

Skip the swap when the pair came from the library template: that
residue already carries a correct adenine, and re-fitting a monomer
ring onto it would degrade the bond. The swap repairs
`build_duplex`'s complement, needed only on the generated path.

### refit_kl_bodies

From `pub fn refit_kl_bodies(`.

Rigidly refit each whole-KL body, then relax its six DOF.

Returns `(atoms, report)`. Only nucleotides inside a body move; everything
else is left exactly as placed. A whole-body rigid transform cannot distort
the KL two-fold interface, by construction.

The optimiser is `crate::powell::minimize_powell`, a port of SciPy's Powell.

---

## `rnatwine-pdb/src/la.rs`

### Improper transform for antiparallel direction rotation

From `pub fn rotation_between(a: Vec3, b: Vec3) -> Mat3`.

Rotation taking direction `a` onto direction `b`.

Not the same as `linalg::rot_a_to_b`: for antiparallel `a`, `b` this
returns `-I`, an improper transform (determinant -1), reachable via
`close_backbone` when a phosphate must swing through 180 deg. Must not be
replaced with a proper-rotation fix; that would silently change exported
coordinates.

### Bond-closing sphere intersection geometry

From `pub fn sphere_intersect(pivot: Vec3, tgt: Vec3, rad: f64, bond: f64) -> Option<(Vec3, bool)>`.

A point at `rad` from `pivot` and `bond` from `tgt`, and whether it is exact.

Rotating an atom about a pivot moves it on a sphere of fixed radius, so
closing a bond means intersecting that sphere with the sphere of radius
`bond` about the partner atom. They meet in a circle when
`|rad - bond| <= |pivot - tgt| <= rad + bond`; any point on the circle is
valid, so the choice of point must match the caller's convention exactly.

Outside that range no rotation can close the bond; the closest reachable
point on the line is returned with `exact = false`.

---

## `rnatwine-pdb/src/lib.rs`

### PDB export pass pipeline

Atomistic (all-atom PDB) export of a relaxed RNAtwine coarse-grained model.

The elastic solver produces one coordinate per nucleotide. This crate turns
that into atoms by generating geometry that is correct by construction and
placing it onto the coarse trace:

1. **Helical stacks** (`place::stack_atoms`) — generate an ideal A-form
   duplex per stack, bend it onto the relaxed centreline, superpose on C1'.
   This carries most of the structure and everything else references it.
2. **Short paired runs** (`place::place_short_paired_runs`) — 1-2 bp runs
   that have no axis of their own inherit the frame of the helix they abut.
3. **Kissing loops** (`kl::place_kl_rigid`) — placed as ONE rigid library
   unit per loop, so the motif's two-fold interface survives exactly and the
   accumulated difference from the coarse trace appears at the outer ends.
4. **Bulges and loop-outs** (`kl::place_aa_bulges`,
   `place::place_loop_outs`).
5. **Hairpins** (`place::place_hairpin`) — a library motif superposed on
   its closing pair.
6. **Everything else** (`place::place_linker`) — one monomer at its relaxed
   C1', oriented at its neighbours.
7. **Repair** (`kl::refit_kl_bodies`, `crossover_unit::close_crossovers`,
   `repair::close_backbone`, `repair::repair_crossover_linkage`) — rigid refit
   of each KL body, then the deposit-prior refit of each crossover step's two
   flanking sugar-phosphates (`crossover_unit = "deposit"`, the default), then
   backbone rotation to close whatever junction bonds remain, without moving
   any base.

Each pass may claim only nucleotides no earlier pass took.

#### No filesystem dependency

Both residue libraries are `include_str!`'d — see `residues`. A built
binary carries its own geometry.

#### Judging an export

`repair::backbone_defects` gives the acceptance test: O3'(i)-P(i+1) should
be 1.60 A, and the fraction inside 1.45-1.75 A is the headline number. Never
read the atom count alone — a file with every atom present and a torn
backbone has the same count as a correct one.

---

## `rnatwine-pdb/src/place.rs`

### HAIRPIN_MAX_SITE_DEV_ANG

From `pub const HAIRPIN_MAX_SITE_DEV_ANG: f64 = 8.0;`.

A hairpin motif whose placed C1' sites land further than this from the
relaxed coordinates is rejected.

8.0 A, set to catch wrong-side-of-closing-pair placements ONLY. Good
hairpins can sit 5-6 A from their coarse sites and must not be rejected —
lowering this to "tighten" the export throws away correct motifs.

### let mut axis = oriented_axis(&cloud, &residues_a);

From `let mut axis = oriented_axis(&cloud, &residues_a);`.

The deterministic bend axis; see `stack_atoms`'s doc comment.

`axis_flip` inverts it, for the parity test to attribute Rust/Python
coordinate deviations to this mechanism. It is not a modelling option and
no production path sets it.

### oriented_axis

From `fn oriented_axis(cloud: &[Vec3], residues_a: &[Residue]) -> Option<Vec3>`.

The bend axis for a stack's atom cloud, with a **reproducible sign**.

The magnitude is the leading principal direction from the SVD; only the
sign is decided here, by requiring the axis to point from the first
strand-A residue's C1' toward the last. See `stack_atoms`'s doc comment
for why the SVD's own sign cannot be used.

### if let Some(&want) = seq.get(nt)

From `if let Some(&want) = seq.get(nt)`.

The motif carries ITS OWN sequence (chain T is a GNRA), which need not
match the design's loop. Keep the borrowed backbone and substitute the
designed base ring: without this a purine ring can end up where the
design calls for a pyrimidine, leaving no glycosidic bond in a viewer.

### let mut src: Vec<Vec3> = Vec::new();

From `let mut src: Vec<Vec3> = Vec::new();`.

Superpose template pair 0 (both strands) onto the donor pair. Atom order
follows SUGAR_ATOMS, and src/dst are built with separate filters so a
template atom absent from the placed residue is dropped, not zeroed.

### let xv = sub(*a1, *a0);

From `let xv = sub(*a1, *a0);`.

Bridge frame: x along anchor-to-anchor, z away from their midpoint
toward this nucleotide's own relaxed site, so the base leans out of
the groove the way the fold puts it.

---

## `rnatwine-pdb/src/repair.rs`

### Backbone defect acceptance test

From `pub fn backbone_defects(`.

O3'(i)-P(i+1) per consecutive pair, and which fall outside tolerance.

This is the acceptance test AND the defect map: a correct chain gives
1.60 A, and the residual failures decide whether motif geometry is
needed anywhere.

Returns `(all_steps, out_of_tolerance)`, each as `(index, distance)`.

### Backbone closure rotation

From `pub fn close_backbone(atoms: Vec<Option<Residue>>) -> (Vec<Option<Residue>>, ClosureReport)`.

Rotate flexible backbone groups to close O3'-P bonds at junctions.

Bases stay put: only the 5'-phosphate group (about its C4' pivot) and the
3' oxygen (about its C3' centre) turn. That preserves helical base
alignment while letting the backbone reach.

Steps whose gap exceeds what rotation can bridge are left untouched and
counted, never forced.

Takes `atoms` by value and returns the modified list; the caller's input
is not mutated.

### Crossover backbone repair

From `pub fn repair_crossover_linkage(`.

Close broken backbone bonds at stack interfaces, without moving the bases.

Returns `(n_repaired, records)`.

#### The defect

Each stack is generated as its own ideal helix and the two are placed
independently, so at an interface the two sugars have no reason to present
O3' and P to each other. The C1' trace stays an ordinary backbone
distance; the bond is broken by sugar ORIENTATION, not by distance.

#### What it does

It rebuilds only P and O5' of the downstream residue, on the target bond
lengths: P at `LINK_O3_P_ANG` from O3' along the O3'->C5' direction, O5'
beyond it. Each belongs to exactly one backbone step, so a repair cannot
disturb a neighbouring bond.

Rotating the flanking sugars about their glycosidic axes is NOT used to
close these bonds: a chi rotation carries the sugar's other O3'/P with
it and can break previously-good neighbouring bonds.

### Rigid-body grouping order and floor

From `pub fn rigid_groups(case: &RelaxationCase, pos_ang: &[Vec3]) -> Vec<(&'static str, Vec<usize>)>`.

Nucleotide index groups that move as rigid bodies.

Returns `(kind, indices)` with kind in `"kl"`, `"stack"`, `"loop"`.
**KL units come FIRST** so a stack overlapping a formed KL does not claim
its nucleotides — the KL is the more constrained object and its interface
geometry is the one to preserve.

#### The 3-nucleotide floor is deliberate

A Kabsch fit on 2 points leaves rotation about the joining axis
undetermined, so a 2-point rigid body is degenerate; a 1-bp dovetail is
exactly 2 nucleotides and can never form a group. Every nucleotide is
still PLACED regardless — group membership is an optimisation for moving
rigid units, not a correctness condition — so do not lower this floor to
force the leftover count to zero.

### CLOSURE_MOBILE_5P

From `pub const CLOSURE_MOBILE_5P: [&str; 10] = [`.

Atoms the closure pass rotates: the 5'-phosphate group and the C5'/O5' it
hangs from.

The base ring, glycosidic bond and C1'-C4' sugar core are LEFT ALONE — those
carry the helical alignment the export exists to preserve.

### o3p_statistics

From `pub fn o3p_statistics(steps: &[(usize, f64)]) -> (f64, f64)`.

The in-tolerance fraction `export_pdb` reports, and the median.

In-tolerance uses STRICT inequalities against the 1.45/1.75 window, which
is `BOND_TARGET +- BOND_TOL` but written as literals so the two cannot
drift apart if the tolerance is retuned.

### let Some((newp, exact)) = sphere_intersect(pivot, tgt, rad,

From `let Some((newp, exact)) = sphere_intersect(pivot, tgt, rad, BOND_TARGET_ANG) else`.

P must lie BOTH on the sphere of radius `rad` about its pivot
(rotation preserves that) and at BOND_TARGET from the partner O3'.
That is a sphere-sphere intersection, not a point on the ray.

### let (d2, bad2) = backbone_defects(&atoms, &[3], 0.15);

From `let (d2, bad2) = backbone_defects(&atoms, &[3], 0.15);`.

A chain break is the FIRST index of a new chain, so declaring one at 3
drops the step 2->3 — the 9 A one, which is then not a defect but a
strand boundary. Breaking at 2 would drop step 1->2, which has no
O3'/P pair and was already absent.

---

## `rnatwine-pdb/src/residues.rs`

### Residue libraries

The residue libraries, embedded — no filesystem dependency of any kind.

Sources: the C1'-centred monomer table and the two vendored PDB files
`RNA_lib.pdb` and `RNA_lib_full.pdb`. `include_str!` is used so the asset
is always in the executable or the build fails, rather than being read at
runtime and possibly missing.

The monomer table is derived from
`rnatwine_core::analysis::helixfit::RNA_LIB_PDB` rather than transcribed,
to avoid a second copy that can drift out of sync.

### Motif library keying and parse errors

From `pub fn library_variants(`.

── the full-atom motif library ─────────────────────────────────────────────
Every threaded variant: `chain -> resnum -> base_type -> residue`.

Some chains thread all four bases through the same positions (e.g. a
kissing-loop chain with identical backbone coordinates and only the base
differing at each residue number). Keying on `(chain, resnum, restype)`,
rather than just `(chain, resnum)`, keeps those variants from merging into
one corrupt residue with atoms from multiple base types.

#### Errors

`Error::Library` on an ATOM record too short for the fixed-column
coordinate fields, or a coordinate that does not parse.

### Chain/residue variant selection

From `pub fn library_chains(text: &str, base: Option<char>) -> Result<BTreeMap<char, Vec<Residue>>>`.

`chain -> [residue]` in FILE ORDER, one residue per residue number.

`base` selects which variant to return at multi-variant positions; the
default keeps the first type encountered in the file at that position
(not alphabetical order), so first-seen order is tracked explicitly rather
than via a sorted map.

#### Errors

As `library_variants`.

### PDB ATOM/HETATM column layout

From `fn parse_atom_line(line: &str, ln: usize) -> Result<Option<(char, i32, String, String, Vec3)>>`.

Parse one PDB ATOM/HETATM record. `Ok(None)` for any other line.

Fixed-column, as PDB is: chain 21, resnum 22..26, resname 17..20, atom name
12..16, coordinates 30..38 / 38..46 / 46..54. Byte-indexed since a PDB
record is ASCII by specification and byte offsets are what the format
defines.

### Residue

From `pub type Residue = Vec<(String, Vec3)>;`.

One residue: atom name -> coordinate, **in insertion order**.

Order is load-bearing: emitted ATOM records follow insertion order, so a
map that reorders atoms writes a correctly-shaped file with atoms permuted.

### prime

From `pub fn prime(name: &str) -> String`.

Normalise `*` to `'` in an atom name.

The monomer library uses the older `C1*` notation and deposited files use
`C1'`. An exact-match atom filter on the wrong one returns nothing
silently. Normalise at every boundary.

### unprime

From `pub fn unprime(name: &str) -> String`.

Inverse of `prime`, for the one caller that needs it.

`stack_atoms` works in the generator's `*` form and indexes `r["C1*"]`
downstream, so `_swap_base_ring` converts back when its input used asterisks.

### rna_comp

From `pub fn rna_comp(base: char) -> Option<char>`.

Watson-Crick complement.

An ambiguity code maps to itself (`N -> N`, `K -> K`); combined with
`lib_base` this puts an `A` on the partner strand rather than raising.

### SUGAR_ATOMS

From `pub const SUGAR_ATOMS: [&str; 23] = [`.

Sugar and backbone atoms, shared by every base.

Anything not in this set is base ring, which is what
`crate::place::swap_base_ring` replaces. Both prime notations are listed
so a membership test is correct before normalisation.

### rnalib

From `pub fn rnalib() -> Result<BTreeMap<char, Residue>>`.

The C1'-centred monomer library, in `*` notation and library atom order.

#### Errors

Propagates the core parser; cannot fail for the shipped asset, which a test
asserts.

### monomer_primed

From `pub fn monomer_primed(lib: &BTreeMap<char, Residue>, base: char) -> Result<Residue>`.

The monomer for `base`, with `'` prime names, as the placement passes want it.

#### Errors

Propagates `rnalib`.

### read_pdb_residues

From `pub fn read_pdb_residues(text: &str, keep: &str) -> Result<(Vec<Residue>, Vec<String>)>`.

Residues in FILE ORDER as `(residues, base_types)`, filtered to `keep`.

Order of appearance, not residue number.

#### Errors

As `library_variants`.

### if !keep.is_empty() && !keep.contains(&rt)

From `if !keep.is_empty() && !keep.contains(&rt)`.

`keep` is matched as a substring of the joined type string, so a
three-letter residue name can be excluded even if it happens to be
a substring of `keep`.

### motif_residues

From `pub fn motif_residues<'a>(`.

The residues of a named KL motif, in chain order.

Returns the FULL library chain — callers decide which residues are the
anchor pair and which the motif body, using `crate::kl::KL_MOTIFS`.

---

## `rnatwine-pdb/src/seq.rs`

### PCG64 RNG fidelity requirement

From `pub struct Pcg64`.

numpy's PCG64 XSL-RR 128/64, seeded the way `default_rng(seed)` seeds it.

The stream must match numpy's bit-for-bit: this generator places bases for
designs with N/K placeholders, and any divergence would export a different
molecule than the reference.

### numpy-compatible seeding

From `pub fn new(seed: u64) -> Self`.

Seed exactly as `numpy.random.default_rng(seed)` does.

Runs the seed through `SeedSequence(seed).generate_state(4, uint64)` to
get a 128-bit state and a 128-bit sequence selector, then does one LCG
step, adds the state, and steps again.

### SeedSequence state derivation

From `fn seed_sequence_state4(seed: u64) -> [u64; 4]`.

numpy's `SeedSequence(seed).generate_state(4, dtype=uint64)`.

The SeedSequence hashing mix, as numpy implements it: a 32-bit entropy pool
seeded from the entropy and the (empty) spawn key, then a hashmix-based
generator. Words are packed into 64-bit pairs low word first, matching how
numpy's `generate_state(n, uint64)` assembles them.

### Pair-consistent random sequence fill

From `pub fn random_sequence(`.

A random sequence consistent with the design's pairing.

A pair is not two independent draws: drawing a base at the lower index of a
pair fixes its partner via `wc_complement`; only the lower index and
unpaired positions are drawn freely.

The A:A symmetric bulge flanking each kissing loop is non-canonical, both
members adenine. Those positions are forced to A on both sides from the
design's own bulge annotation before the canonical draw runs, so the
canonical pass cannot overwrite them with a Watson-Crick pair the
structure library does not have.

### Topology base extraction fallback

From `pub fn read_sequence(text: &str) -> Vec<char>`.

Bases from an oxDNA topology, handling both file formats.

Returns an empty vector when neither shape parses, so the caller falls
through.

A sequence line containing N or K placeholders fails the all-bases token
test and this returns nothing; `crate::export::export_pdb`'s source
preference order depends on that to fall through to a placeholder-aware
reader.

### Legacy topology fallback quirk

From `let top = "3 1\n0 G -1 1\n0 C 0 2\n0 A 1 -1\n";`.

The legacy branch is unreachable whenever line 2's base column is
itself a valid base token: the new-format filter matches that bare
token, `toks` is non-empty, and the function returns without ever
reaching the per-line loop. Only a topology whose line 2 has no
all-base token (e.g. a numeric base encoding) falls through — and
then the loop's `f[1] in "ACGUT"` test rejects every line anyway.

This must not be changed: a fix here would resolve legacy topologies
to a different sequence than the reference, which is otherwise
harmless because the caller's length check rejects the short result
and falls through to the next source.

### NONCANONICAL_SAME_BASE

From `pub const NONCANONICAL_SAME_BASE: char = 'A';`.

The base forced at a non-canonical same-base pair.

The A:A symmetric bulge that flanks every kissing loop in this design family
has both members adenine, so complementing it would write A:U and destroy the
motif's identity.

### let toks: Vec<&str> = lines[1]

From `let toks: Vec<&str> = lines[1]`.

New format: line 2 holds the sequence, but each strand is followed by
key=value annotations, so joining all whitespace-separated tokens would
drag those in and fail the base-set check. Keep only all-base tokens.

### sequence_block

From `pub fn sequence_block(txt: &str, n_expected: usize) -> Option<Vec<char>>`.

The `Sequence:` block of a design `.txt`, when it is a complete ACGU string.

Degenerate sequences (N/K placeholders) fail the ACGU test and correctly
fall through.

---

## `rnatwine-pdb/src/write.rs`

### Occupancy/B-factor restraint columns

The PDB writer: fixed-column PDB, chain letters, TER records.

#### Occupancy and B-factor columns carry a QRNAS restraint

With `POSRESTRAINTS=1` in the config, QRNAS reads the two columns as:

| occupancy | meaning |
|---|---|
| 0.00 | atom COMPLETELY FIXED |
| 1.00 (> 0.9999) | atom COMPLETELY FREE |
| 0 < occ < 1 | spring of stiffness `1/B` kcal/mol/A^2, anchored at the input position |

The default write (occupancy 1.00, B 0.00) leaves every atom free.
`Restraint` emits the per-nucleotide weight needed to keep helices fixed
while leaving junction geometry free to refine.

### CHAIN_LETTERS

From `pub const CHAIN_LETTERS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";`.

The chain letters, in order: upper case, then lower, then digits.

62 of them; the index is clamped rather than wrapped, so a design with
more than 62 strands writes every strand past the 62nd as `9`.

### render_pdb

From `pub fn render_pdb(`.

Render the ATOM records to a string; returns `(text, n_atoms)`.

`atoms` is one residue per nucleotide in design order, already in world
coordinates and with `'` prime names. `chain_breaks` gives the FIRST index of
each new chain.

### write_pdb

From `pub fn write_pdb(`.

Write ATOM records to `path`; returns the atom count.

#### Errors

`Error::Io` when the file cannot be created or written.

---

## `rnatwine-run/src/pdb_source.rs`

### Atom source export rationale

`AtomSource` implementation backed by `rnatwine-pdb`'s exporter.

Uses `rnatwine_pdb::export` (not `export_pdb`) because its `Placed` map is
keyed by nucleotide index in the coarse model's numbering, which
`crate::atomistic::Atom::residue` requires; going through the written PDB
file would force reconstruction from residue serial numbers, which wrap
`(i + 1) % 10000` and would alias above 9999 nucleotides.

`rnatwine-pdb` works in Angstrom; the renderer and coarse model work in nm.
The conversion happens once, in `ATOMS_ANG_TO_NM`.

The exported PDB carries no bond records (`ATOM`/`TER` only, no `CONECT`).
Intra-residue bonds are reconstructed from atom names via `BondTable`.
The inter-residue O3'(i)-P(j) bond is drawn only when the measured distance
is under `INTER_RESIDUE_MAX_ANG`, so a torn backbone renders as a gap
rather than a long stick; `AtomisticBuild::n_backbone_gaps` reports how
many were left undrawn.

---

## `rnatwine-run/src/session.rs`

### REMARK 250 provenance and the required flags parameter

From `pub fn export_pdb(`.

Export an atomistic PDB.

`export_pdb` refuses a coordinate array that does not match the topology, so
"export before solving" and "export after solving" safely share this one
entry point.

#### `flags` is required, not optional

The written file gets `REMARK 250` records naming the parameter set it
came from. Taking the flags as a parameter rather than an ambient
default means a caller cannot forget to say which flags it exported
under. Pass `&rnatwine_core::config::Flags::adopted()` when exporting
from built coordinates that no solve touched.

#### Errors
Propagates the exporter, and the re-write that adds the records.
