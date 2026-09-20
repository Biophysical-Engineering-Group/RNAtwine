# Term reference

The long form for the energy terms, the model they are built on, and the checks run over
the result. Each module carries a short header saying what it does and the facts a caller
must know at that spot; this file holds the geometry, the constants and the reasoning
behind them.

---

## `rnatwine-core/src/analysis/ab.rs`

### out_of_plane

From `pub fn out_of_plane(pos: &Positions) -> f64`.

Out-of-plane extent: third singular value of centred coordinates, divided by `sqrt(N)`.

Fidelity measure only (built structures are idealised) — do not use to rank physical
plausibility; use the KL gap and twist register instead. Returns 0.0 for an empty input.

### AbRow

From `pub struct AbRow`.

One row of an A/B comparison: a design under an arm.

Carries all four report metrics plus per-KL gaps, since formed/total alone can't
distinguish a closed loop from one that fails the twist check.

---

## `rnatwine-core/src/analysis/helixfit.rs`

### Perl RNAbuild duplex construction

From `pub fn build_duplex(seq: &str) -> Result<Duplex>`.

Ideal A-form duplex for `seq`, by the exact Perl RNAbuild procedure.

Strand A is laid down 5'->3' with one `NT_STEP` screw applied to
everything built so far after each residue; the stack is then turned over
by `FLIP_STEP` and strand B laid down from the reversed complement of `seq`.

The O3'-P backbone bond must be 1.60 A (sd < 0.01) and cross-strand C1'-C1'
10.6 A (sd < 0.1); a transposed rotation reads 2.37 A / 10-26 A on those two.

#### Errors

`Error::Inconsistent` on a base absent from the library or with no
Watson-Crick complement.

### Screw axis geometry

From `pub fn screw_axis() -> (Vec3, Vec3, f64, f64)`.

The exact screw axis of the builder's one base-pair step.

Recovers A-form: 32.7012 deg, 2.8105 A, 11.0088 bp/turn. Needed to impose
over- or under-twist about the SAME axis the builder advances along;
twisting about an SVD-fitted axis instead introduces a spurious bend.

The axis is read off the skew part of `M - I` directly rather than via an
eigenvector call. `AXIS_PT` is the minimum-norm least-squares solution of
the (rank-2, underdetermined-along-axis) system; any other convention gives
a different point on the same line and moves `apply_twist`'s rotation centre.

### Twisting a built duplex about its screw axis

From `pub fn apply_twist(`.

Over- or under-twist a built duplex by `delta_deg_per_bp`.

Base pair `i` is rotated about the helix axis by `(i - (N+1)/2) * delta`,
with the centre held: `bp_per_turn = 360 / (STEP_TWIST_DEG + delta)`.

Strand A residue `i` pairs with strand B residue `n_bp + 1 - i`; both are
rotated together so a base pair stays a base pair.

### Duplex principal axis orientation

From `pub fn oriented_bend_axis(xyz: &[Vec3], strand: &[char], resnum: &[usize]) -> Option<Vec3>`.

The duplex's principal axis, oriented along strand A's 5'->3' direction.

`crate::model::bending::apply_bend`'s auto-estimated axis is the leading
right singular vector of the centred cloud, whose sign is SVD-implementation-
dependent; the bend is not symmetric under flipping it (it selects which end
the centreline integrates from and which face `phase0_deg` picks out). This
orients the axis explicitly so the result is implementation-independent.

Returns `None` when strand A has fewer than two residues or the cloud has no
principal axis.

### Fragment fitting workflow (fit_fragment)

From `pub fn fit_fragment(`.

Coarse grid then coordinate-descent refine.

`target` maps `(chain, resnum) -> {atom_name: xyz}`; `strand_map` renames
target keys onto the built duplex's `('A'|'B', 1..N)`.

The unbent duplex depends only on the sequence and is built once, not inside
the search loop.

#### Errors

`Error::Inconsistent` when fewer than `min_atoms` atoms are shared between
the target and the built duplex, or from `build_duplex`.

### Joint calibration of shape parameters

From `pub fn calibrate(`.

Fits all five shape parameters jointly across the `n_use` longest-eligible
stacks, each with its own rigid placement solved in closed form. Returns the
parameters and the pooled RMSD; RMSD much above ~1e-3 nm means the input
is strained or the segments are mis-identified.

#### Errors

`Error::Inconsistent` when no segment reaches `min_bp`; propagates
`crate::model::helixfit::ideal_duplex` and `crate::analysis::lm::least_squares`.

### Module notes

Build a bent A-form duplex atom by atom, and fit one to a target fragment.

Builds an all-atom duplex from the RNAbuild residue library and fits its
bend, twist and groove phase against a target PDB fragment. Not the same as
`crate::model::helixfit`, which fits a coarse-grained duplex.

`RNA_LIB_PDB` is embedded once, here, from `rnatwine-core/assets/RNA_lib.pdb`;
other code needing this geometry should re-export `load_rnalib` rather than
embedding a second copy.

### PAD_5P_NT

From `pub const PAD_5P_NT: usize = 4;`.

5' padding length, trimmed away after bending so the arc-end taper is not
part of the kept region.

Changing this without `PAD_5P_SEQ` silently changes the fitted parameters.

### NT_STEP

From `pub const NT_STEP: Vec3 = [-5.0503, -0.6335, 2.2714];`.

One A-form base-pair step's translation.

Applied as translate, then Rz, Ry, Rz in ROW-VECTOR order; reordering gives
a 1.60 A O3'-P bond as 3.74 A.

### BEND_OBSERVED_DEG_PER_BP

From `pub const BEND_OBSERVED_DEG_PER_BP: (f64, f64) = (1.50, 7.87);`.

Per-bp bend range for natural RNA helices, degrees.

A reference scale for relaxed RNA, not a target: engineered origami can
legitimately exceed it, so it must not be used as a hard bound on a solver
degree of freedom.

### TWIST_OBSERVED_DPB

From `pub const TWIST_OBSERVED_DPB: (f64, f64) = (-1.85, 1.70);`.

Observed twist range as a delta from `STEP_TWIST_DEG`, degrees per bp.

Twist and bend are not interchangeable: a bend-only fit absorbs apparent
bend from real twist with a growing residual, while a twist-only fit
absorbs no bend.

### RnaLib

From `pub type RnaLib = BTreeMap<char, Vec<LibAtom>>;`.

Residue templates keyed by base letter.

Per-base atom lists keep file order: `build_duplex` emits atoms in that
order and the fit matches them by name, so a reordered list changes output
row order.

### parse_rnalib

From `pub fn parse_rnalib(text: &str) -> Result<RnaLib>`.

Parse the embedded residue library.

Every atom name is normalised (e.g. `C1*` -> `C1'`) rather than special-
cased, since an exact-match filter over un-normalised names returns nothing.

#### Errors

`Error::Format` when an `ATOM`/`HETATM` record is too short for the
fixed-column coordinate fields or a coordinate does not parse.

### load_rnalib

From `pub fn load_rnalib() -> Result<RnaLib>`.

The embedded library, parsed. Hoist this out of hot loops; `fit_fragment` does.

#### Errors

Propagates `parse_rnalib`. Cannot fail for the shipped asset, which is
asserted by a test.

### rz

From `fn rz(p: Vec3, t: f64) -> Vec3`.

ROW-VECTOR convention: rotations are applied as `p @ M`, not `M @ p`.
Implementing these as column-vector rotations transposes both and the duplex
comes out with 2.37 A backbone bonds and C1'-C1' running 10-26 A instead of a
constant 10.4.

### build_duplex_with

From `pub fn build_duplex_with(seq: &str, lib: &RnaLib) -> Result<Duplex>`.

`build_duplex` against a caller-held library, so a loop parses once.

#### Errors

As `build_duplex`.

### for p in &mut d.xyz

From `for p in &mut d.xyz`.

Note: unlike the strand-A loop this screws after EVERY residue,
including the last. The final screw moves the whole duplex rigidly and
so changes no internal geometry, only its absolute coordinates.

### kabsch

From `pub fn kabsch(p: &[Vec3], q: &[Vec3]) -> (Mat3, Vec3, f64)`.

Superpose `p` onto `q`. Returns `(R, t, rmsd)` with `q ~ p @ R.T + t`.

Duplicates `crate::analysis::report::kabsch_align`, which returns moved
coordinates instead of the transform and RMSD.

### let a: Mat3 = transpose(&[

From `let a: Mat3 = transpose(&[`.

Minimum-norm solution of `A p = rise*ax - t` with `A = (M - I).T`. A is
rank 2 with null space spanned by `ax`, so the answer is the unique
solution orthogonal to `ax`: solve in the plane, which is well conditioned.

### min_norm_solve

From `fn min_norm_solve(a: &Mat3, b: Vec3, n: Vec3) -> Vec3`.

Solve `A p = b` for the component of `p` orthogonal to the null direction `n`.

`A` is rank 2 with null space `span(n)`; restricted to `n`'s orthogonal
complement it is a well-conditioned 2x2, solved there.

### build_bent

From `pub fn build_bent(`.

Duplex for `seq`, bent, with the 5' padding built and then trimmed.

The bend total is scaled by padded/original length so the surviving region
receives the intended bend.

Strand A is renumbered so the kept region starts at 1; strand B keeps `1..=len(seq)`.

#### Errors

Propagates `build_duplex` and `crate::model::bending::apply_bend`.

### build_bent_with

From `pub fn build_bent_with(`.

`build_bent` against a caller-held library.

#### Errors

As `build_bent`.

### fit_ideal_is_exact

From `pub fn fit_ideal_is_exact(seq: &str) -> Result<FitResult>`.

Self-check: an UNBENT duplex must fit itself at RMSD ~0 with bend ~0.

Run after any change to the transforms, the padding, or the bend call; a
transposed rotation still produces a plausible-looking helix and this catches it.

#### Errors

Propagates `fit_fragment` and `build_bent`.

### calibrate_default

From `pub fn calibrate_default(`.

`calibrate` at default settings, `min_bp = 11, n_use = 6`.

#### Errors

As `calibrate`.

### assert!(dot(p0, ax).abs() < 1e-12, "p0 . ax = {}", dot(p0, a

From `assert!(dot(p0, ax).abs() < 1e-12, "p0 . ax = {}", dot(p0, ax));`.

`AXIS_PT` is the minimum-norm solution, so it is orthogonal to the axis.
A different convention picks another point on the same line and moves
`apply_twist`'s rotation centre.

---

## `rnatwine-core/src/analysis/report.rs`

### Kabsch superposition helper

From `pub fn kabsch_align(mobile: &Positions, target: &Positions) -> Positions`.

Kabsch superposition: `mobile` rotated and translated onto `target`. No scaling; reflection is corrected, so this is a proper rotation.

Centres `mobile`, rotates, then adds `target`'s centroid, rather than the algebraically equal but numerically different `mobile @ R.T + t`.

#### Panics

Debug-asserts equal lengths.

### SVD rotation helper

From `pub(crate) fn kabsch_rotation_pub(src_centred: &[Vec3], dst_centred: &[Vec3]) -> Mat3`.

The rotation carrying already-centred `src` onto already-centred `dst`.

`R = Vᵀ diag(1, 1, d) Uᵀ` with `d = sign(det(Vᵀ Uᵀ))`, from the SVD of `H = srcᵀ dst`. Apply as `R @ v`.

Singular-vector signs are arbitrary but cancel in the result.

Shared by `kabsch_align`, `local_rotations`, and `crate::analysis::helixfit::kabsch`.

### Local rotation fitting

From `pub fn local_rotations(`.

Per-nucleotide rotation carrying the built neighbourhood onto the new one.

Each rotation is a Kabsch fit over a local neighbourhood: the nucleotide, `window` backbone neighbours either side, and its base-pair partner's equivalent window. Fewer than three neighbours falls back to the identity.

Orientation vectors are not derivable from backbone-site positions alone but do transform with the local frame, so a solver moving positions must rotate them to match.

### Kissing-loop antiparallel check

From `pub fn kl_antiparallel(pos: &Positions, kl_pairs: &[(usize, usize)]) -> f64`.

Dot product of the two loop halves' axes. A formed KL is near -1.

Each vector is oriented along its own strand's 5'->3' nucleotide-index direction, not by position in the pair list, since a KL's pair list runs `(a, b)` with `a` ascending and `b` descending.

Fits a line through one strand's backbone, not a helix axis; valid here only because both strands are fitted identically and the quantity wanted is their relative orientation.

### let hrows: [Vec3; 3] = [h[0], h[1], h[2]];

From `let hrows: [Vec3; 3] = [h[0], h[1], h[2]];`.

V from the SVD of H, U from the SVD of Hᵀ.

The obvious shortcut `u_k = H v_k / sigma_k` is not usable here: when `H` is near-singular, dividing noise by a tiny `sigma_3` produces a `u_3` not orthogonal to the others, so `U` stops being orthonormal.

### stack_rise_change

From `pub fn stack_rise_change(`.

Per-stack change in rise per base pair, nm. Zero means the stack moved as a unit; nonzero means it stretched or compressed along its own axis.

Segments shorter than two base pairs contribute an exact 0.0, never NaN, so they never count as disturbed.

The axis is `crate::solve::junction::stack_axis`, refitted separately in each geometry.

### check

From `pub fn check(`.

Assess a relaxation result against the as-built structure.

`twist_reference` supplies a measured twist profile when available; `None` uses `KL_REFERENCE_TWIST_DEG`.

`termination` is `'converged' | 'iteration_cap' | 'abnormal'`; only the first counts as `converged`. A capped run is not a gradient-converged minimum and must not be compared against one as though it were.

### let worst = loop_

From `let worst = loop_`.

Was this loop ALREADY paired in the export, or did the solver have
to close it? The WORST rung, never the mean — see
`KL_WAS_CLOSED_MAX_NM`.

### let p = pos(&[

From `let p = pos(&[`.

The axis signs are arbitrary, so what is asserted is the property
that does not depend on them: every pairwise distance survives,
and the output is centred.

### let mut rows = vec![[0.0f64, 0.0, 0.0]; 30];

From `let mut rows = vec![[0.0f64, 0.0, 0.0]; 30];`.

The exclusion also reaches (i+1, j-1), not just (i, j): inside a duplex
those are legitimately close. Vertex 0's pair is 20, so (1, 19) must
be excluded.

### let mut rows = Vec::new();

From `let mut rows = Vec::new();`.

Orienting both halves by list position instead of by nucleotide index
would make every loop read parallel. Reversing the PAIR LIST must not
change the answer.

---

## `rnatwine-core/src/config.rs`

### load

From `pub fn load(path: impl AsRef<Path>) -> Result<Self>`.

Parse a TOML config file.

#### Errors

`Error::Inconsistent` on an unknown section, an unknown or out-of-scope
flag, a flag of the wrong type, or a constant whose value would change
behaviour. `Error::Io` when the file cannot be read.

### from_toml

From `pub fn from_toml(text: &str) -> Result<Self>`.

Parse TOML text already in hand.

#### Errors

As `Config::load`.

### apply_constants_to_flags

From `fn apply_constants_to_flags(&mut self) -> Result<()>`.

Routes a `[constants]` entry that is exposed as a flag onto that flag,
since constants are read at the use site in Rust and cannot be rebound at runtime.

#### Errors

`Error::Inconsistent` when the config sets the constant and the flag to different values.

### check_constants

From `pub fn check_constants(&self) -> Result<()>`.

Verify every `[constants]` entry against the value compiled in; a differing value is refused by name.

#### Errors

`Error::Inconsistent` for an unrecognised dotted path or a mismatched value.

### from_toml (2)

From `pub fn from_toml(t: &toml::Table) -> Result<Self>`.

Apply a `[flags]` table on top of the adopted-path defaults.

#### Errors

`Error::Inconsistent` when a key is unknown, out of scope, or of the wrong type.

### if req_bool(key, v)?

From `if req_bool(key, v)?`.

FALSE ONLY; refused by name at `true`. The term is not
implemented, but `false` is byte-identical to the flag
being absent, so accepting it is faithful.

### let c = Config::from_toml("[flags]\ncoax_chain = false\n").e

From `let c = Config::from_toml("[flags]\ncoax_chain = false\n").expect("false is accepted");`.

`coax_chain = false` builds exactly the model the config describes, so it
is accepted; this lets coax_off.toml load without implementing a term it
does not switch on.

---

## `rnatwine-core/src/io/elastic_build.rs`

### Diagonal edge geometry and skip_pairs

From `pub fn classify_edges(`.

Build the edge list and its per-edge class labels.

`com_oxu` must be in oxDNA units, matching `crossover_threshold`.

`skip_pairs`: base pairs of every OPEN kissing loop, whose as-built distance is the
splayed one — a stack edge there would hold the loop open against its own spring.
A diagonal spans pair `(i, j)` to pair `(i+1, j-1)` and is skipped if either is excluded.

### Crossover rest-length inference

From `pub fn infer_crossover_rest(cx_lengths: &[f64], tol_nm: f64) -> f64`.

Infer the unstrained crossover length from a single design, excluding the over-stretched ones.

Not a plain median: that would split the difference between good and defective crossovers,
giving a value that is not the length of any actual bond. Instead take the shortest crossover
as reference (stretched by an unsatisfiable KL but never compressed below natural length)
and average all crossovers within `tol_nm` of it.

Read only under `crossover_rest_source = "inferred"`, the legacy path. The default
`deposit` rests every crossover edge on `units::CROSSOVER_REST_NM` and finds the
edges with `classify_edges_topological` (docs/physics.md, "Deposit crossover rest
length").

### let com =

From `let com =`.

Reproduced defect: adjacent pairs (0,3),(1,2) emit two ZERO-LENGTH diagonals
(1,1) and (2,2) with undefined direction. Not fixable here: requires two base pairs
on consecutive indices, which does not occur when every hairpin has an unpaired loop.

---

## `rnatwine-core/src/io/pyfurnace_pk.rs`

### Kissing-loop connectivity and registers

Kissing-loop (pseudoknot) connectivity from a PyfuRNAce `.txt` export, plus
the dot-bracket structure line and the pseudoknot helices read from it.

KL connectivity comes from the `.txt`, never from geometry: nearest-neighbour
search on coordinates can pick the wrong base-pair register. The two halves
pair ANTIPARALLEL (`ind_fwd[0]` with `ind_rev[-1]`); `KissingLoop::from_ranges`
is the only constructor, so this cannot be bypassed.

`dE` marks role: 1.0 for closed KLs, 0.5 for open ones; `E` is free energy in
kcal/mol. See `KissingLoop::is_open` for why `dE` alone is only a hint.

### Antiparallel pairing check

From `pub fn check_antiparallel(kl: &KissingLoop) -> Result<()>`.

Assert that a KL's pair list runs antiparallel.

Antiparallel pairing has a strictly increasing forward column and strictly
decreasing reverse column, with `pairs[0].1 == rev_range.1`; a parallel
pairing must be rejected here, since on an open loop it still yields a
plausible mean pair distance and would surface only as a scrambled twist.

### Kissing-loop helices from dot-bracket layers

From `pub fn pk_helices_from_structure(structure: &str, min_bp: usize) -> Vec<PkHelix>`.

Kissing-loop helices read from the dot-bracket pseudoknot layers.

The `Pseudoknots info` block does not necessarily list every kissing loop;
reading the brackets recovers loops the annotation alone would miss.

Each bracket layer is paired independently as a stack, then consecutive
`(i+1, j-1)` steps are grouped into helices.

### bKL detection from dot-bracket structure

From `pub fn detect_bkls(`.

Detect bKLs from the dot-bracket structure, optionally corroborated by
coordinates.

Discriminator is structural: for each pseudoknot helix, whether each half is
stem-flanked (a nesting bracket within `BKL_FLANK_GAP` dots). A standard KL
has both halves flanked; a bKL binds a bulge, so exactly one half is.

When `pos_nm` is supplied, each candidate also carries mean pair distance and
strand-rise asymmetry. Pair-distance windows are not a reliable test across
designs; rise asymmetry is (~0 A for a standard KL, nonzero for a bKL).

### Pseudoknots info dict format

From `fn parse_pk_dict(path: &Path, text: &str) -> Result<Vec<(String, RawPkEntry)>>`.

Locate and parse the `Pseudoknots info:` dict.

Parses the shape `{'key': {'ind_fwd': [(a, b)], 'ind_rev': [(c, d)], 'E':
-8.5, 'dE': 0.5}, ...}`. Insertion order is preserved: KL list order is file order.

### from_ranges

From `pub fn from_ranges(`.

Build a KL from its two declared index ranges, pairing them
**antiparallel** — `fwd[0]` with `rev[last]`.

Unequal-length ranges are truncated to the shorter one, dropping the 3'
tail of the forward side and the 5' tail of the reverse side.

### is_open

From `pub fn is_open(&self) -> bool`.

True for the `dE == 0.5` entries — KLs left unclosed.

**WARNING**: some exports use `dE == 0.0` for KLs that may already be
closed; use `Self::open_by_geometry` when coordinates are available.

### open_by_geometry

From `pub fn open_by_geometry(&self, pos_nm: &Positions, target_nm: f64, tol_nm: f64) -> bool`.

True when this KL's base pairs are NOT at the formed distance.

`pos_nm` is the `(N, 3)` nucleotide array in nm. Closed only if EVERY
pair is within `tol_nm` of `target_nm`; a partially zipped KL is open.

### read_pseudoknots

From `pub fn read_pseudoknots(txt_path: impl AsRef<Path>) -> Result<PseudoknotFile>`.

Parse a PyfuRNAce `.txt` export: kissing-loop connectivity plus the
dot-bracket structure line.

Only `ind_fwd[0]` and `ind_rev[0]` are used; extra ranges per side are dropped.

### verify_against_geometry

From `pub fn verify_against_geometry(`.

Cross-check the annotation against coordinates.

A `dE == 1.0` entry that reads far from `target_nm`, or a `dE == 0.5` entry
that reads closed, means the annotation and the coordinates disagree.

### BklEvidence

From `pub struct BklEvidence`.

A **bKL**: a kissing loop whose two halves are structurally asymmetric — one
half is flanked by a stem, the other sits inside an unpaired loop/bulge.
Frequently undeclared in the `Pseudoknots info` dict; recovered from the
dot-bracket string instead.

---

## `rnatwine-core/src/io/top.rs`

### read_sequence_iupac

From `pub fn read_sequence_iupac(top_path: impl AsRef<Path>) -> Vec<char>`.

The reader to use on a real design: `read_strand_sequences_iupac` with the
strands concatenated, over the full IUPAC alphabet with `T` folded to `U`.

A `.top` carrying any degenerate code (e.g. `NNNKNNN...UUCG...`, or the
`R` and `S` one panel design carries) makes `read_sequence` return `[]`:
the new-format branch rejects the token as non-base, then the legacy
branch finds no single-character column 2. `read_sequence` is kept for
parity, where reproducing that behaviour is the point.

### is_placeholder

From `pub fn is_placeholder(base: char) -> bool`.

Whether a symbol read over `IUPAC_ALPHABET` is a placeholder rather than
a determined base — anything but `A`, `C`, `G`, `U`.

The predicate rather than a third alphabet: one reader accepts every
symbol the exporter can write, and a caller that needs to know whether
the design is sequence-degenerate asks here. A narrower reader answers
the same question by returning nothing, which reads as "no sequence"
instead of "degenerate".

---

## `rnatwine-core/src/io/write_config.rs`

### Module notes

Writing a relaxed structure back to an oxDNA `.dat`.

The header, box line, and trailing columns are carried through unmodified.

`a1`/`a3` are not derivable from backbone positions alone; if `pos_built` is
supplied, `crate::analysis::report::local_rotations` fits a per-nucleotide
rotation and rotates both vectors, otherwise they are copied unchanged.

### write_configuration

From `pub fn write_configuration(`.

Write relaxed coordinates to an oxDNA `.dat`, reusing a template's header.

`pos_nm` is in nm and divided by `OXU_TO_NM` on output. Supply `pos_built`
unless the motion was a pure translation; `pairs` gives each nucleotide's
base-pair partner for the rotation fit and is ignored when `pos_built` is
`None`. Untouched columns are copied verbatim as text, not reparsed.

#### Errors

`Error::Format` when the template has a different particle count from
`pos_nm`, or fewer than three header lines; `Error::Io` on a read or
write failure.

### render_configuration

From `pub fn render_configuration(`.

`write_configuration`'s output as a `String`, without touching the disk.

#### Errors

As `write_configuration`.

### render_configuration_from_str

From `pub fn render_configuration_from_str(`.

`render_configuration` on template text already in memory.

#### Errors

A message describing the mismatch, which the path-taking wrappers attach to
the template path.

### let d = dot(a3, a1);

From `let d = dot(a3, a1);`.

Re-orthogonalise a3 against a1: rounding in the template's own
vectors can leave them off perpendicular, and oxView expects a
right-handed frame.

---

## `rnatwine-core/src/model/aform.rs`

### let seed = if axis[0].abs() < 0.9

From `let seed = if axis[0].abs() < 0.9`.

For a rotation about a known axis, the axis-point solve reduces to an exact
2x2 system in the axis-perpendicular plane: build an orthonormal basis
(e1, e2) of that plane and solve there.

---

## `rnatwine-core/src/model/bending.rs`

### Bend weight anisotropy and BP_PER_TURN

From `pub fn bend_weights(n_bp: usize, min_frac: f64, minor_phase_deg: f64) -> Result<Vec<f64>>`.

Per-step bend compliance weights, normalised to sum to 1.

`min_frac = 1` gives uniform (isotropic) weights; smaller values concentrate bending
on one helical face, with period `BP_PER_TURN`.

#### Errors

`min_frac` outside `[0, 1]`.

### Bent centreline arc length

From `pub fn centreline(`.

The bent centreline: cumulative tangent angle and 2-D points in the bending plane.

Returns `(theta, c)`, `theta[k]` in radians. Arc length between consecutive `c`
points is exactly `rise`.

#### Errors

Propagates `bend_weights`.

### bend_axis_only geometry

From `pub fn bend_axis_only(`.

Bent helix-axis points, nm, for comparing against a relaxed model's axis.

Points in the x-z plane starting at the origin along `+z`. Rise is in nm here,
unlike the rest of this module.

#### Errors

Propagates `centreline`.

### apply_bend algorithm and sample-grid sizing

From `pub fn apply_bend(`.

Bend a point cloud: estimate the helix axis by PCA, rotate it onto `+z`, apply
`phase0_deg` about the axis to choose which face bends, then map each point by
interpolating the local frame at its own `z`. Isometric: cross-sections rotate
rigidly and rise is preserved.

Sample grid must be sized `n_bp + 2`: `+1` clamps the last point's interpolation
weight to 0, displacing it at zero bend. `zmin` must be added back after
integrating `c`, which measures arc length from the first base pair, not absolute
`z`. Zero bend must return the input unchanged.

#### Errors

Propagates `centreline`; errors on a degenerate point cloud whose PCA axis is undefined.

### let ratio = hi / lo;

From `let ratio = hi / lo;`.

Not the nominal 5:1 the docstring quotes: at 11 bp per turn the sampling
grid never lands exactly on the minor-groove minimum, so the realised
anisotropy is short of the ideal `1 / min_frac`.

### let p = stick(30);

From `let p = stick(30);`.

The centreline is exactly isometric; the point map is only approximate across a
base pair, since the two nucleotides sit at different `z` and interpolate
different local frames, shearing the pair slightly rather than rotating it rigidly.

### let want = (theta[22] - theta[1]).to_degrees();

From `let want = (theta[22] - theta[1]).to_degrees();`.

`c[k] - c[k-1] = rise * (sin theta[k], cos theta[k])`, so the first available
tangent is the one at `theta[1]`, not `theta[0]` — there is no chord before
the first point. The measured turn is `theta[22] - theta[1]`, not `theta[22]`.

### let p = stick(30); (2)

From `let p = stick(30);`.

`phase0_deg` rotates the cloud about the axis before bending, so the same
bend applied at 0 and 90 deg of phase gives different geometry — that is how
the caller selects the bend direction.

---

## `rnatwine-core/src/model/build.rs`

### KL template entry geometry

From `pub struct TemplateEntry`.

One entry of a KL template: two `(strand, offset)` sites and a rest length in nm.

Strand is `{'i', 'j'}`, offset counted from the start of the KL, so the template is index-free.

A 6-bp KL yields 16 entries: 6 rungs, then two diagonal sets (5 + 5), asymmetric to encode handedness.

### Template source preference order

From `pub enum TemplateSource`.

Where a case's KL template came from.

Preference order in `build_case`: explicit `template_from`, then the first CLOSED KL
(`dE == 1.0`) in this design, then a reference sibling. Never built from an OPEN KL (register undefined).

### Abnormal termination reclassification

From `Abnormal,`.

The line search failed, or the run terminated for some other reason.

A run that ends `ABNORMAL:` after 0 iterations contains no ITERATION LIMIT text.

Check the gradient before acting on this: L-BFGS-B reports `abnormal` when started AT a
stationary point and cannot step, which is success wearing the wrong label. `abnormal` +
small gradient = converged; `abnormal` + large gradient = genuinely suspect.
`Termination::classify` applies that reclassification.

### Seam brace segment floor

From `pub const SEAM_SEGMENT_MIN_BP: usize = 3;`.

Segment floor used by the SEAM BRACE finder, bp — deliberately **not** `SEGMENT_MIN_BP`.

`stacking::seam_braces` skips any pair already inside a segment. At a floor of 1, every
paired nucleotide is in a segment and no seam candidate would survive; the two floors must stay separate.

### Elastic model construction from export

From `pub fn build_elastic(`.

Build an `ElasticModel` from a PyfuRNAce export.

Rest state (base pairs, diagonals, intra-helical bonds, bending angles) is taken from the
built configuration, so a correctly-lengthed design starts at zero energy. Crossovers get
`crossover_rest_nm`, so an over-stretched crossover is the only strain in the model.

`skip_pairs` — pairs that must NOT become `rung`/`diagonal` stack edges. Pass every OPEN
kissing loop's pairs: their as-built distance is splayed, and a stack edge there would
hold the loop closed against its own KL spring.

#### Errors

Propagates a read or parse failure from the `.dat` or `_forces.txt` file, and
`Error::Inconsistent` from `ElasticModel::new` on an out-of-range index.

### KL template family selection

From `pub enum TemplateChoice`.

Which family of KL template to build.

`Motif` is the default: the deposited kissing-loop motif's cage, register template and
formed test from one set of coordinates, needing no reference (see "Motif templates and
references"). `Coarse` is the legacy family the Python references were generated under:
lifts a template off a formed loop in this design or a sibling.

`Self::Deposited` and `Self::DepositedIntra` build distances from three baked constants
(`klmod::KL_DEPOSITED_RUNG_NM` and the two diagonals), index-free, so they apply to any
design with no formed loop and no sibling reference.

A deposited template carries distances but no handedness: `ChiralityTerm` still needs a
FORMED loop, so `build_case` hoists a handedness source above the whole chain for every
deposited-family variant. `ChiralityTerm` attaches only to the bendable model, not
`case.model`, so a deposited-family build with no reference still succeeds.

### Deposited vs coarse KL twist

From `Deposited,`.

Build it from the deposited-structure constants.

The coarse lift is UNDERWOUND relative to the deposits: twist rides on the two diagonal
families' asymmetry, and coarse can only request a fraction of the deposits' asymmetry.

### Model build template resolution order

From `pub fn build_case(`.

Build the model, running once to identify open kissing loops and again to omit
their base pairs from the stack edge list — and, under the motif template, the pairs
of every closed loop the cage takes over (see "Motif templates and references").

Openness is judged on the maximum rung gap; `dE` and mean-gap tests can misclassify
a splayed, partially zipped loop as closed.

Template resolution order: `kl_template_source` family, `template_from`, first
closed KL in this design, `reference_dat` + `reference_txt`, a closed 6-bp helix
from the dot-bracket string, then the baked 3HT motif. Never built from an open KL
(register undefined), so `reference_dat` is optional and template selection never
fails; the choice is reported on `RelaxationCase::template_source`.

#### Errors

`Error::Inconsistent` when `template_from` names a key that is absent or open, when
`kl_weld_motif` or `kl_bkl_motif` is set under any template but the motif, or when a
loop the dot-bracket classifies as a bKL has a pair count the branched motif cannot
describe. Also propagates read and parse failures.

A half-declared pseudoknot entry is NOT an error. It is a kissing loop with no
partner — a loop pointing out of the design has none to declare — so it takes no
cage, no register template, no formed test and no pull, never becomes a
`KissingLoop`, and the build proceeds. Each one is classified against the file's own
dot-bracket and carried on `RelaxationCase::unpaired_loops`: `External` when the
declared range is not bracket-paired (the ordinary case), `PartnerInStructure` when
it is, which means the model omits an interaction the dot-bracket declares and the
relax report says so on a line of its own. Python's `merge_incomplete` key
arithmetic is not ported: no partner is invented.

### Module notes

`RelaxationCase` container, `build_elastic`, `build_case` and
`correct_crossover_rest`, plus the `termination()` classification.

### pub segments: Vec<Vec<(usize, usize)>>,

From `pub segments: Vec<Vec<(usize, usize)>>,`.

Helix segments, as lists of base pairs.

Must **not** include the base pairs of an OPEN kissing loop, or both KL halves fuse into
one rigid body, freezing their separation permanently.

Built with `min_bp = SEGMENT_MIN_BP = 1`.

### CoarseIntra,

From `CoarseIntra,`.

Coarse cross-half PLUS deposited intra-half rests.

Needs a formed loop here or in the reference design, since its cross-half base is a
coarse lift — unlike the two `Deposited*` variants, this one does NOT remove that requirement.

### parse

From `pub fn parse(s: &str) -> Result<Self>`.

Parse the CLI/config spelling. Accepts Python's exact strings.

#### Errors

`Error::Inconsistent` for an unrecognised name, listing the four.

### let baked_base = base.is_none();

From `let baked_base = base.is_none();`.

When neither this design nor a reference supplies a base, the baked
3HT motif is used instead of erroring; which base was used is
recorded on the source rather than left to be inferred.

### let helices: Vec<pk::PkHelix> = pkf

From `let helices: Vec<pk::PkHelix> = pkf`.

Last resort: the dot-bracket string. Its `Pseudoknots info` block does
not necessarily list every loop, and `dE` does not necessarily mark the
formed ones, so only helices that measure closed here are kept.

### if opts.phase_gate

From `if opts.phase_gate`.

Phase gate: a loop whose halves have not met yet gets rungs
only — distance restrained, relative phase free — so the two
halves can rotate into register instead of being docked rigidly.

### let open_pair_set: BTreeSet<(usize, usize)> = open_loops

From `let open_pair_set: BTreeSet<(usize, usize)> = open_loops`.

Helix segments must NOT include base pairs of an OPEN kissing loop —
otherwise both halves fuse into one rigid body, freezing their separation
permanently. The solver's converged/abnormal status does not detect that.

---

## `rnatwine-core/src/model/helixfit.rs`

### Ideal A-form duplex coordinates

From `pub fn ideal_duplex(n_bp: usize, p: HelixParams) -> Result<(Vec<Vec3>, Vec<Vec3>)>`.

Canonical ideal A-form duplex, axis along `+z`, first base pair at the origin.

Returns `(strand_a, strand_b)` in base-pair order, so `a[k]` pairs with `b[k]`.
Coordinates are oxDNA backbone sites, not phosphate or C1' positions.

#### Errors

`n_bp < 1`.

### fit_segment alignment

From `pub fn fit_segment(`.

Fit one segment to an ideal duplex of the same base-pair count.

Uses `crate::linalg::rigid_align`, a reflection-free Kabsch fit — a mirrored
fit would report a small RMSD on a duplex of the wrong handedness.

The two strands are stacked (`[a; b]`) before alignment, so the fit matches
both backbones and the strand phase `delta`, not just the midpoints.

#### Errors

Empty segment (via `ideal_duplex`).

### end

From `pub fn end(&self) -> Vec3`.

Axis point at the last base pair.

Uses the module constant `AFORM_RISE_NM`, not the fit's own `rise` — a fit
with non-default parameters reports an `end` inconsistent with its own geometry.

### fit_all

From `pub fn fit_all(`.

Fit every segment of at least `min_bp` base pairs.

Segments below the floor are skipped, so returned fits carry their own stack
index rather than being positionally aligned with `segments`.

### axis_direction

From `pub fn axis_direction(midpoints: &[Vec3], a: usize, b: usize) -> Option<Vec3>`.

Helix axis direction from base-pair midpoints, from index `a` to index `b`.

Defaults to a span of one full helical turn: midpoints spiral about the axis,
so a shorter chord measures the spiral rather than the axis.

Returns `None` when the midpoints are too few or the chord degenerate.

### unplace

From `pub fn unplace(fit: &HelixFit, coords: &[Vec3]) -> Vec<Vec3>`.

Map design-frame coordinates back to canonical.

Inverse of `place`; the rotation is proper orthogonal, so the inverse is
just the transpose.

---

## `rnatwine-core/src/model/kl_motif.rs`

### The deposited kissing-loop motif on the centre-of-mass footing

From `pub const KL_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES]`.

Twenty coarse sites: the 12 loop sites of a 6-bp kissing loop plus the two terminal
base pairs of each abutting stem. Provenance: PDB 7PTQ chain C (4.08 A cryo-EM),
the mean of its four 6-bp loops after Kabsch superposition on the 12 loop C1'
(pairwise loop RMSD 0.28-0.46 A). Residue ranges (PDB numbering) loop I / loop J /
stem I pairs / stem J pairs: 302-307 / 236-241 / (299,309),(298,310) /
(233,243),(232,244); 329-334 / 197-202 / (326,336),(325,337) / (194,204),(193,205);
369-374 / 171-176 / (366,376),(365,377) / (168,178),(167,179); 402-407 / 138-143 /
(399,409),(398,410) / (135,145),(134,146).

The physics consumes oxDNA centre-of-mass sites, not C1', so the C1' motif is
footing-converted through `com_from_c1`: in the helix frame, radius scaled by
`KL_MOTIF_COM_RADIAL_SCALE` (0.9292), azimuth shifted by `KL_MOTIF_COM_AZIMUTH_RAD`
(-0.97 deg) and height shifted by `KL_MOTIF_COM_AXIAL_NM` (0.032 nm), the last two
signed by the site's strand sense (`KL_MOTIF_SENSE`, +1 when the strand runs 5'->3'
along the loop axis). The map was measured on 14 stems of >= 7 bp shared by 7PTQ and
the same design's export (each export stem Kabsch-superposed on the deposited one,
per-site cylindrical offsets averaged; the two strand senses agree) and validated by
reproducing the export stems' rung, both diagonals and the d = 1..5 intra distances to
<= 0.017 nm. Applied to the motif it gives rung 1.029 nm (mean; `rung_nm`), diagonal A
1.305, diagonal B 0.820, intra d = 1..5 0.513/0.999/1.425/1.774/2.029 nm, and the
weld distances I6-SI1_3 1.001, J6-SI1_3 0.787, I6-SI1_5 1.535, J6-SI1_5 1.104 nm.
`KL_MOTIF_C1_SITES_NM` keeps the C1' sites so the conversion is checkable in a test.

The stem-terminal sites are mapped in the loop's frame although their stems tilt
10-13 deg from the loop axis and sit 0.15-0.19 nm off it; that mis-places them by up
to ~0.02 nm, below the deposit's own per-site uncertainty at the weld.

### Motif templates and references

From `pub fn loop_template() -> Vec<TemplateEntry>`.

`kl_template_source = "motif"` selects `TemplateChoice::Motif`. The template is the
all-pairs cage over the 12 loop sites (66 entries: rungs, then the A/B diagonals per
step, then the remaining cross-half pairs, then the intra-half pairs), applied at the
closing-restraint stiffness (`k_kl`, `K_KL_PHYSICAL`) to **every** loop that passes the
`min_kl_bp` / `skip_kl_keys` gate — closed at build or open. Loops with fewer than 6
pairs are truncated as every template is; a loop with more than 6 pairs is refused
(`check_loop_size`) rather than partly caged.

A loop closed at build is caged because the formed test scores every loop against the
motif's profile: left at its coarse built geometry it would be scored against a
reference it was never restrained to (a coarse-built loop reads ~7 deg off the motif
profile, so a design whose loops are all pre-closed would read 0/N formed). For such a
loop `build_case` omits its 6 rungs and 10 diagonals from the built stack edges (the
same `skip_pairs` route an open loop takes), so the cage is the only restraint on those
pairs — a built-geometry copy alongside would either double the stiffness on the 16
shared pairs or, if the built edge were kept, hold the loop at the coarse geometry with
`K_STACK` against the cage's `K_KL_PHYSICAL`. The open/closed judgement keeps every
other role: an open loop's pairs are also excluded from the segment list (a closed loop's
stay, so its 6-bp stack remains a segment for the rise report and the segment-based
terms), `open_loops` / `restrained_open_loops` and `unrestrained_loops` keep their
meaning (the register and pose terms restrain every loop of 4 or more pairs regardless,
as before), the report's pre-closed/travelled split is unchanged, and under every other
template only open loops are caged. `RelaxationCase::cage` (`CageCoverage`) records which loops were caged, which
of those were closed at build, and why any loop was left uncaged; the CLI prints it after
the report.

The same coordinates supply, through `KlMotifRefs` on `RelaxationCase::kl_motif`:
the register/pose Kabsch template (`register_template`, 12 centred rows, reported as
`RegisterTemplates.source = "motif"` via `klregister::register_templates_fixed`), the
formed test's twist reference (`rung_angle_profile`, the motif read through
`kl_geometry`'s own unsigned rung angle: 0 / 28.6 / 58.9 / 86.7 / 113.2 / 133.2 deg)
and the formed-gap target (`rung_nm`, 1.029 nm). `report::check` takes these from the
case when present and the constants (`KL_REFERENCE_TWIST_DEG`, `KL_TARGET_NM`)
otherwise, so the default path scores byte-for-byte as before; the report records
which in `kl_reference_source` and `kl_gap_target_ang`.

The rung-angle profile is lower than the C1' motif's (0 / 29.4 / 60.7 / 89.5 / 117.8 /
140.3) because the footing map tilts every rung by the same 2 x 0.032 nm axial offset
and the unsigned angle saturates earlier; the twist about the axis (0 / 30.8 / 63.8 /
94.7 / 126.8 / 156.9 deg) is unchanged. A loop caged to the COM motif reads the COM
profile, which is why the reference must be this one.

### Weld cage

From `pub fn weld_edges(`.

`kl_weld_motif = true` (the default; legal only with the motif template) extends
each caged loop's cage (closed at build or open) to its stem-terminal pairs: every pair among the 12 loop
sites and the up-to-8 stem sites (190 pairs over 20 sites), rests from the motif,
stiffness `k_kl`. The stem pairs are found by sequence (`stem_terminal_sites`): from the
loop's last I nucleotide 3'-ward to the first paired nucleotide, whose partner must lie
5' of the loop (stem I, abutting rung 6); from the first J nucleotide likewise (stem J,
abutting rung 1); then one pair inward. The unpaired flank between loop and stem is
skipped, not caged - `kl_release_flank` governs it. A stem with fewer than two pairs is
caged as far as it exists and reported in `WeldCageReport`; a loop with fewer than 6
pairs is not welded and the report says why.

Weld edges are appended in `build_case`, after the loop cage and before the pipeline's
stem braces, fixture and half cages, all of which skip edges already present, so the
motif's rests win wherever both would restrain the same pair. This is what locks the
loop to the stem ends, weld twist included, without a twist-term weld step.

### Flank cage

From `pub fn flank_sites(`, `pub fn flank_edges(`, `pub fn ext_cage_edges(`, `pub fn
motif_angle(` and the `KL_MOTIF_FLANK_*` constants; `bkl_motif::flank_sites` /
`bkl_motif::flank_edges` for the branched motif.

`kl_flank_motif = true` (the default) extends the weld cage — it does nothing without
`kl_weld_motif`, and the case's `kl_motif.flanks` is then empty — to the unpaired
nucleotides between a caged loop and its stems, which the 20-site motif left to the
covalent chain alone: each such nucleotide was held by two `K_BACKBONE` edges between
rigidly caged neighbours, and on the boxes and the pore the KL flank steps were the
longest backbone edges of the solve (median 0.78 nm, up to 0.91) and the largest
per-class defect population in the exports.

**Sites.** The motif is extended to 26 sites (`N_SITES_EXT`): the 20 baked sites and,
per half, two 5' flank sites and one 3' flank site (`FLANK_I_5`, `FLANK_I_3`,
`FLANK_J_5`, `FLANK_J_3`; sites 20..26), extracted from the same four 7PTQ chain C
loops, in the same loop frame, through the same C1' -> COM footing map with the loop
strand's sense (`KL_MOTIF_FLANK_C1_SITES_NM`, `KL_MOTIF_FLANK_SENSE`,
`KL_MOTIF_FLANK_COM_SITES_NM`; the test holds the map to 1e-5 nm). Their scatter
across the four loops is 0.35-0.63 A per site (`KL_MOTIF_FLANK_SPREAD_ANG`) — looser
than the loop's 0.13-0.29 but tighter than the stem-terminal sites already caged at
`K_KL_PHYSICAL`, so they are caged at the same stiffness.

**Where they are.** By sequence and only in the motif's own context (`flank_sites`): a
5' flank pair is taken when the stem's 5'-strand closing site sits exactly three
nucleotides 5' of the loop's first nucleotide with both between unpaired; a 3' flank
when the 3'-strand closing site sits exactly two nucleotides 3' of the loop's last with
the one between unpaired. A side with no stem found, or another number of unpaired
nucleotides, gets no flank sites (the deposited context is `((..[[[[[[.))`); the
report's `n_flank_sites` says how many of six were found and the CLI's `flank cage`
line sums them per design.

**Edges.** Every pair touching a flank site, against loop, stem and flank sites, at
`k_kl`, rests `site_dist_ext` (135 per loop with both stems), appended after the weld
cage into the loop's `cage_edges` and into `governed`. Being cage edges they are
measured by the cage ramp: a flank built more than `CAGE_RAMP_TRIGGER_NM` from its
motif rest triggers the ramp for its loop as an open loop would (the single-loop
fixture's flank sits 0.6 nm from the motif at build, so the ramp now runs there).

**Covalent steps: one rest per member.** A backbone step between two motif sites —
the ten loop steps, the four stem steps, the ten flank steps — keeps its one backbone
edge and has its rest set to the motif distance (`covalent_rested`,
`CageCoverage::n_covalent_rested`, `motif_rested`); no cage edge is laid over it, so
no pair carries two edges. This is what holds the 0.71 nm step from the second 5'
flank into the first loop nucleotide (`KL_MOTIF_FLANK_STEP_INTO_LOOP_NM`; 0.701-0.732 in
the four loops) at its deposited length instead of pulling it to 0.51 — the covalent
wall's band follows the rest. The two rest-length retargets (`bulge_rest`,
`crossover_rest`) skip a motif-rested step: their library lengths were fitted on
another footing and would otherwise overwrite it. Likewise every **bending triple**
over three motif sites rests at the motif's turning angle (`motif_angle`;
`bends_rested`, `CageCoverage::n_bends_rested`; 22 per loop) — the built angle would
pull against the cage at every flank and loop step (it did: 860 pN·nm of bend on the
five-helix tile before this rule).

**`kl_release_flank`.** A caged flank nucleotide is a governed site: no built-rest
brace touches it and `kl_release_flank` no longer decides it. Flanks the motif does not
reach — a loop with a stem missing or a non-standard flank count, the bKL's first 5'
flank — stay under `kl_release_flank` exactly as before.

**bKL.** The branched motif is extended to 28 sites (`bkl_motif::N_SITES_EXT`), but
only three are caged, per the two-instance 8TVZ check: the hairpin's second 5' flank
(`FLANK_I_5B`, instances 1.26 A apart) and 3' flank (`FLANK_I_3`, 0.79 A) at `k_kl`,
the bulge's 3' flank (`FLANK_J_3`, 2.02 A) at `K_BKL_FLANK_J3` = `K_KL_PHYSICAL *
(0.44 / 2.02)^2` = 1423.4 pN/nm by the same inverse-variance rule as `K_BKL_BRANCH`
(an edge touching both `fJ_3` and a C5 site takes the softer `K_BKL_BRANCH`). The
hairpin's first 5' flank (`FLANK_I_5A`) is NOT caged: the two instances place it 4.6 A
apart with a 0.37 vs 0.69 nm step to its neighbour, so one of the two models is wrong
there, and no step through it is rested. The bulge half has no 5' flank (C5 abuts
`J6`). Covalent steps rested per bKL: 23 (ten loop, five flank, six stem, the C5 -> J6
kink at its deposited 0.83 nm, the C5 -> C3 opposite-strand step).

### One authority per member

Under the motif template every nucleotide the loop cage, the weld cage or the flank cage restrains is a
*governed* site (`CageCoverage::governed`: a caged loop's 12 loop sites, its welded stem
terminal sites and, for a bKL, its branch sites). A built-rest brace whose either endpoint
is governed is not added. A brace from a flank or bulge nucleotide to a loop site rests on
the built pose; the cage moves the loop site to the motif pose, so the two cannot both be
satisfied and the disagreement is stored as strain wherever the built loop differs from
the motif — mildly on a pre-closed loop, and on a loop built open by 1-2 nm the built-rest
braces were the largest energy edges of the solve. The families that yield:

* `kl_half_rigid` (`add_kl_half_rigid`): every intra-unit pair with a governed endpoint;
  what remains are pairs among a unit's flank and bulge members only.
* `kl_fixture` (`add_kl_fixture`): every unit-to-terminal-pair weld with a governed
  endpoint; with both stems welded that is the whole fixture for the loop.
* `kl_stem_braces` (`add_kl_stem_braces`): the same rule; on the panel designs the weld
  cage already held every stem-brace pair, so the rule drops nothing there.
* `seam_braces`, `bulge_pairs`: the same rule, so a seam strut or an A:A rung cannot pin a
  governed site at its built distance either; on the panel designs neither touches one.
* The coaxial junction restraints (`COAXIAL_K_SEP`) and `kl_coaxial` are not built-rest
  braces on loop members: the former sit on stem stack edges away from the loop, the
  latter is an angle term. Neither is filtered.

The loop cage itself yields to the covalent edge: the template's offset-1 intra-half
entries land on the five backbone steps of each half, which keep their built edge
(`CageCoverage::n_covalent_skipped`, 10 per KL-motif loop); the other 56 entries fix
the half's shape without them. Dropping the duplicates moves the panel energies by
under 1 pN nm (3HT 54.36 -> 55.32). Under `kl_flank_motif` those steps keep the one
edge but take the motif's rest (Flank cage, above).

What was dropped is recorded per family in `CageCoverage::legacy_dropped` and printed
on the CLI's cage line. Under every other template `governed` is empty and every
family appends exactly as before.

Interactions when the motif is the template:

* `kl_half_rigid`, `kl_fixture`, `kl_stem_braces`: yield on governed sites (above).
* `kl_formed_rest`: refused together with `kl_weld_motif` by `Flags::check_combinations`
  (two sources of loop-to-stem weld rests); allowed with the motif template alone. Since
  the weld cage is on by default, a config that wants `kl_formed_rest` writes
  `kl_weld_motif = false` as well, and the refusal says so.
* `kl_weld_motif` with any other template: refused at config load and again by
  `build_case` (it would be a silent no-op). A config choosing `coarse` or a deposited
  family writes `kl_weld_motif = false` as well; the refusal says so. Nothing follows
  silently.

Defaults: `kl_template_source = "motif"`, `kl_weld_motif = true`, `kl_bkl_motif = true`,
`kl_flank_motif = true`, `backbone_wall = true`, `coaxial_seam_stack = true`,
`twist_axis = "one_turn"` and `kl_cage_ramp = true` (stiffness continuation for a loop
built far from its cage rests; see docs/numerics.md, `solve/cageramp.rs`) are
`Flags::default()` and are written explicitly in `configs/adopted.toml`, together with the
physics values tuned against deposited structures (`k_stack_scale = 0.25`,
`k_diagonal_bend = 8065.0`, `curl_scale = 0.1`; `units::K_STACK_SCALE`,
`units::K_DIAGONAL_BEND`, `units::CURL_SCALE`) and the deposit crossover rest
(`crossover_rest_source = "deposit"`; `units::CROSSOVER_REST_NM`, docs/physics.md). The
legacy set — `coarse`, no weld, no bKL motif, no ramp, `midpoint`, span-classified
crossovers rested on the inferred built length (`crossover_rest_source = "inferred"`),
and the legacy physics `k_stack_scale = 1/30`, `k_diagonal_bend = 459.5`,
`curl_scale = 0.5` (`units::*_LEGACY`), no covalent wall, no seam stack step and no
flank cage — is `Flags::legacy_python()` / `CaseOptions::legacy_python()`, which the
parity tests build on because the Python references were generated under it. The legacy
set differs from the adopted set in exactly those thirteen fields, and the physics values are pinned there rather than inherited,
so moving an adopted default cannot move the parity contract. `configs/coax_off.toml` pins
the same four geometry keys, since its calibration was made under them, with its own
physics values; it does not name `crossover_rest_source`, so it loads with the default
`deposit`.

---

## `rnatwine-core/src/model/kl_library.rs`

### Selecting a motif by family and loop length

From `pub static KL_MOTIFS: [MotifEntry; 2]`.

The library is the answer to "which deposited motif describes this loop". Each entry
declares the loop length it describes (`n_bp`) and carries everything a caged loop of
that length needs: the all-pairs loop template, the register/pose Kabsch template, the
formed-test twist profile, the formed-gap target, the extended-site accessor the bend
retarget reads, and the weld and flank cage builders. The entries are written out by
hand — a `static` table of descriptors with function pointers, no macro — so adding a
motif is adding an entry.

Selection in `build_case` is by family first and length second. A loop the bKL
classifier claims takes `bkl_motif`; every other caged loop takes `covering(n_bp)`: the
entry whose `n_bp` equals the loop's pair count, or failing that the shortest entry
longer than it, whose template the caller truncates exactly as it always has. A loop
longer than every entry is refused by `check_loop_size`, and the message names **the
length that is missing**, not the length that happens to be present:

```
KL "1" has 8 pairs; the motif library has no template for a 8-bp loop
(it describes 6, 7 bp) and refuses a longer one rather than cage part of it
```

Refusing is deliberate and unchanged: caging the first `n` pairs of a longer loop and
leaving the rest free changes the loop's meaning in silence. What changed is that the
refusal is now a statement about the library's contents rather than an assertion that
one length is the only one.

`KlMotifRefs::loops` (formerly `bkl`) carries the per-loop scoring set for every loop
the default entry does not score — a branched loop, or one whose length selects another
entry. `KlMotifRefs::for_loop` reads it first and falls back to the default entry's
top-level fields, so a design with no such loop carries an empty map and reads exactly
as before.

`TemplateEntry` gained `k_scale`, a per-edge multiplier on the closing-restraint
stiffness. It is 1.0 on every template except the one whose deposit measures a
per-distance tolerance, and because it lives on the entry it survives
`truncate_template` and the phase gate's `split_template`.

---

## `rnatwine-core/src/model/kl120_motif.rs`

### A seven-base-pair kissing-loop motif on the centre-of-mass footing

From `pub const KL120_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES]`.

Eighteen coarse sites: the 14 loop sites of a 7-bp kissing loop plus the **one** closing
base pair each abutting stem contributes. Provenance: PDB 1BJ2 (solution NMR, 8
conformers; the ColE1 inverted-loop kissing complex), chain A residues 7-15 and chain B
residues 6-14, the mean after iterative superposition on the 14 loop sites. Site order
`I1..I7` = A8-A14 (5' to 3'), `J1..J7` = B13-B7 (`Jk` pairs `Ik`), then stem I's closing
pair (A7, A15) and stem J's closing pair (B6, B14).

**Why one stem pair and not two.** The measured motif boundary is chain A 7-15 and chain
B 6-14 — the 7-bp kissing helix plus both closing pairs, and no more. Motif-specific
geometry is concentrated in the middle three steps of the kissing helix, not at the
seams. The second stem pair the 6-bp motif carries is ordinary A-form here and is left
to the A-form ideals rather than given a motif rest.

**Why there is no flank.** The deposit's closing pairs abut the loop directly — context
`((((.......))))`, no unpaired nucleotide between stem and loop — so `flank_edges`
appends no cage edge and says so in its report. It still collects the covalent steps
between two motif sites, so the caller rests them on the motif distance exactly as it
does for the 6-bp motif. The 6-bp motif's flanked context is a different one and keeps
its own flank cage.

**The footing map.** The deposit gives a mass-weighted heavy-atom centre per residue;
the physics consumes oxDNA centre-of-mass sites. The deposit's own ordinary stems, fray
excluded, fit the five-parameter ideal-duplex form at r = 8.3964 A, delta 83.49 deg,
rise 3.049 A, twist 28.37 deg, stagger -2.847 A, against the project's 7.553 A /
81.39 deg / 2.800 A / 32.730 deg / -2.732 A: a radial scale of 0.899550. The map is applied
in the local frame of a three-pair window centred on each pair, so it follows the bend
rather than assuming one axis over a helix that bends; window fit residual 0.65 A mean,
1.18 A worst, and the map moves each site 0.84-0.90 A. Two quantities measured
independently on the deposit check it: its ordinary stem rung reads 11.54 A against a
measured 11.487 +- 0.457, and its ordinary backbone step 5.12 A against 5.134 +- 0.233.

The resulting kissing rung is 10.3980 A, +0.1765 A against the A-form rung — the same sign
as the deposit's own kissing-minus-stem offset. The closing pairs read 10.305 and
10.497 A. The two crossover steps read 8.910 and 8.703 A, far above the ordinary
backbone rest, which is why they are rested on the motif distance.

**Both halves are baked.** Half I onto half J through the kissing pseudo-dyad leaves a
residual of 2.34 +- 0.20 A at a rotation of 70.1 +- 1.8 deg on this footing (4.09 +- 0.11 A
at 77.4 deg on the deposit's backbone atoms) — reproducibly, across all 8 conformers.
A half-template plus a derived 2-fold cannot stand in for the pair here, so both halves
are carried as measured.

### The cage tolerance

From `pub const KL120_MOTIF_TOL_NM: [f64; N_SITE_EDGES]`.

Each of the 153 site-pair distances carries the ensemble spread of that distance across
the 8 conformers: median 0.43 A, 90th percentile 0.69 A, ceiling 1.11 A. The loosest
distances are the ones touching the A-side closing site, which is also the loosest site
by positional spread. `k_scale(a, b) = min(1, (median / tol)^2)` turns that into a
per-edge stiffness multiplier: a distance the ensemble determines to the median spread
or better is caged at the full closing stiffness, and one it determines less well is
softened in proportion to its variance, down to 0.148 at the ceiling. Nothing is ever
stiffened above the closing stiffness the other templates use, so the cap is the
existing behaviour and the only measured effect is where the ensemble is loose.

### The angular behaviour is a preference, not a cage

The deposit's inter-stem angle — between the two hairpin-stem axes, oriented outward,
180 deg coaxial — reads 75.3, 100.6, 105.6, 117.4, 85.6, 129.3, 129.7, 91.7 deg across
the 8 conformers: median 103.1, mean 104.4 +- 20.0. Estimator noise accounts for about
4-7 deg of that; the rest is real. The blocks are rigid and the inter-arm orientation is
the soft degree of freedom.

**No angular term is added.** The bend lives inside the caged span — distributed through
the middle steps of the kissing helix, not hinged at a seam — so the all-pairs cage over
the 18 sites carries it as distance restraints and nothing else is required. The
softness is preserved by what the template does *not* carry: one stem pair per side, so
the closing pairs are placed (determined to about 1 A) while the arm directions are not
pinned (they scatter 30-37 deg across the conformers, and keying a pose on them would
assert precision the ensemble does not contain). No target angle appears in the module,
and 120 in particular does not: the measured centre is 103.

## `rnatwine-core/src/model/bkl_motif.rs`

### The deposited branched kissing-loop motif on the centre-of-mass footing

From `pub const BKL_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES]`.

Twenty-four coarse sites: the 12 loop sites of a 6-bp kissing loop plus the two terminal
base pairs of each of the **three** helices a branched kissing loop (bKL) abuts. A bKL is
a kissing loop with asymmetric halves: one half is a hairpin loop, the other a 7-nt
bulge inside a helix that is otherwise continuous — the bulge's two closing pairs join
consecutive nucleotides of the opposite strand. Roles: **B**, the hairpin's stem (abuts
rung 6 through I6 and one unpaired nucleotide); **C5**, the helix segment 5' of the bulge
(its closing pair abuts J6 directly); **C3**, the helix segment 3' of the bulge (abuts J1
through one unpaired nucleotide). Site order: `I1..I6`, `J1..J6` (`Jk` pairs `Ik`), B
closing pair `(5' site, 3' site)`, B second pair, C5 closing pair `(bulge strand,
opposite strand)`, C5 second, C3 closing, C3 second (`B_CLOSING` .. `C3_SECOND`,
`LABELS`).

Provenance: PDB 8TVZ chain C (5.94 A cryo-EM), the mean of its two bKLs after Kabsch
superposition on the 12 loop C1' (loop RMSD between instances 0.44 A; B block 0.55 A,
C3 block 1.66 A, C5 block 2.44 A). Residue ranges (PDB numbering) loop I / loop J / B
pairs / C5 pairs / C3 pairs: 131-136 / 60-55 / (128,138),(127,139) / (54,39),(53,40) /
(62,38),(63,37); 315-320 / 239-234 / (312,322),(311,323) / (233,218),(232,219) /
(241,217),(242,216). The opposite strand is continuous across the bulge (38 -> 39,
217 -> 218). Frame: z = least-squares cylinder axis of the 12 loop sites (radius 0.820
nm), rung 1 -> rung 6; origin on the axis at the loop centroid's height; x = rung 1
projected perpendicular to z.

The KL motif's footing map (`kl_motif::com_from_c1`, measured on 7PTQ stems) is applied
per instance before averaging: to the loop sites in the loop's cylinder frame, and to
each helix's terminal sites in **that helix's own** cylinder frame (6-pair fit for B and
C3, 5-pair fit for C5) — the C5 helix is 118 deg off the loop axis, so mapping it in the
loop frame would mis-place its sites by ~0.1 nm. Because the helix frames are not
recoverable from the baked constants, the COM sites are baked (`BKL_MOTIF_COM_SITES_NM`)
rather than derived; the loop sites alone reproduce through `com_from_c1` in the motif
frame to 2.5e-4 nm, which a test checks. `BKL_MOTIF_C1_SITES_NM` and `BKL_MOTIF_SENSE`
keep the C1' sites and strand senses as provenance; `BKL_MOTIF_FLANK_COM_NM` the four
unpaired flank nucleotides (not cage sites).

On the COM footing: rung 1.004 nm (mean; `rung_nm`, against the KL motif's 1.029),
diagonal A 1.259, diagonal B 0.807, intra d = 1..5 0.512/1.000/1.436/1.804/2.089 nm, rise
0.29 nm per step. Every loop rest family is within 0.060 nm of the KL motif's. Helix
axes to the loop axis: B 13.9 deg and C3 169.5 deg (coaxial continuations, KL-like weld
twists +72 / -73 deg, axial separations 0.39 / 0.625 nm); C5 117.8 deg
(`BKL_MOTIF_ANGLE_C5_VS_LOOP_DEG`), 104 deg to B and 69 deg to C3
(`BKL_MOTIF_ANGLE_C5_VS_C3_DEG`: the "continuous" helix is kinked at the bulge), its
axis passing 0.212 nm from the loop axis.

### What differs from the KL motif

* **A kinked continuous helix, not two stems.** The J half is not a hairpin loop: its
  5' neighbour is C5's closing pair and its 3' neighbour C3's, on one helix that bends
  69 deg at the bulge. The KL motif's stem-J rule (`stem_terminal_sites`: the first
  paired nucleotide 3' of J1 whose partner lies 5' of J6) finds nothing here, which is
  why a bKL under the KL motif was welded on the hairpin side only (`stem J 0 pair(s)`).
* **A branch at 118 deg.** C5 leaves the loop axis at 118 deg with its own axis offset;
  its four sites are placed by 78 cage edges (`is_branch_edge`) at `K_BKL_BRANCH`.
* **A steeper twist profile.** Under the formed test's observable the bKL loop reads 0 /
  32.8 / 63.4 / 93.9 / 125.6 / 146.6 deg (`rung_angle_profile`, against the KL motif's 0
  / 28.6 / 58.9 / 86.7 / 113.2 / 133.2), and its gap target is 1.004 nm. A bKL scored
  against the KL profile would read 5-6 deg RMS off when perfectly formed; the report
  names which motif scored each loop (`KlDetail::reference`, `gap_target_ang`).
* **Soft branch rests.** `K_BKL_BRANCH = K_KL_PHYSICAL * (loop spread / C5 spread)^2 =
  3.0e4 * (0.44 / 2.44)^2 = 975.5 pN/nm`: a harmonic restraint's stiffness scales as
  the inverse variance of what it restrains, and the C5 block is the one part of the
  motif the two deposited instances disagree on. The 78 branch edges together hold the
  118 deg angle through distances, while a C5 helix the rest of the design pulls
  elsewhere moves at a cost ~30 times smaller than a loop site's. Off-round so that no
  stiffness selector's match window (`K_STACK`, `K_DIAGONAL_BEND`, `K_KL_PHYSICAL`)
  reaches it.

### Classification and role mapping

From `pub fn classify_loops(`.

`kl_bkl_motif = true` (the default; legal only with the motif template) classifies
every caged loop from the export's dot-bracket: each declared half is read in place by
`pyfurnace_pk::half_context` — `Hairpin` when the nearest nesting brackets on its two
sides (within `BKL_FLANK_GAP` unpaired positions) pair with each other, `Bulge` when they
pair with consecutive nucleotides of the opposite strand, `Flanked` when brackets are
present on both sides but neither holds, `Open` otherwise. Two equal contexts are a
standard KL; `Hairpin`/`Bulge` in either order is a bKL, and the order says which
declared half is the hairpin (`Strand::I` when the forward half is; every template,
profile and register row is built for that orientation by `oriented` / `motif_site`, so
a loop read from its other end still reproduces the motif). Reading the declared ranges
rather than only the helices `detect_bkls` recovers from bracket layers also reaches a
declared loop the export draws as dots; where bracket evidence exists it must agree.

The helix roles are then read off the pair list by sequence (`terminal_sites`), never by
distance: B as the KL motif's stem-I rule; C5 the first paired nucleotide within
`KL_STEM_MAX_GAP` 5' of J6, C3 the first 3' of J1, their partners required to be
consecutive on the opposite strand (`C3's partner + 1 == C5's partner`); second pairs
when present. A loop the brackets call a bKL whose roles do not resolve — another
context pair, a broken helix, no partner within reach — stays on the KL motif and is
recorded in `CageCoverage::bkl_fallback` with the reason; the CLI prints each as
`classified as a bKL but LEFT ON THE KL MOTIF: <why>`, never silently. A bKL with any
pair count but 6 is refused outright (`check_loop_size`): the roles are read off J1 and
J6, and a partial loop has no J6. With no structure line nothing is classified and
`CageCoverage::bkl_note` says so.

For a mapped bKL: the 12-site cage (`loop_template(hairpin)`, the KL motif's 66-entry
order over the bKL distances), the register/pose Kabsch template
(`register_template(hairpin)`, 12 centred rows in the loop's own row order, passed per
loop to `KLRegisterTerm::from_info_with` / `KLPoseTerm::from_info_with`), the formed
test's profile and gap target (`KlMotifRefs::bkl`, read per loop by
`KlMotifRefs::for_loop`) all come from the bKL motif. Under `kl_weld_motif` the weld
cage (`bkl_motif::weld_edges`) completes the 24-site cage: 210 non-loop pairs less those
already on the model (the six base pairs, backbone steps, any stack diagonals), B and C3
edges at `k_kl`, C5 edges at `K_BKL_BRANCH`, reported as `WeldCageReport { motif:
"bKL", n_stem_pairs_i: B, n_stem_pairs_j: C3, n_branch_pairs: C5 }`. The CLI's cage
line gains `bKL cage  N loop(s) on the bKL motif (...), M on the KL motif` and a `bKL
reference` line per orientation in use, and each per-loop line is tagged `[KL motif]` /
`[bKL motif]` — only when a case mixes the two, so a design with no bKL prints as
before.

Consistency with the rest of the model: `HALF_NT_ACCEPTED` (9 or 6 nt) is the motif's
own account of the halves — the hairpin half carries three A:A-paired flank
nucleotides (9), the bulge half none (6); every mapped bKL in the registry yields
exactly those two runs, on those sides (tested). `coaxstack::coax_links` drops, at a
degree-3 segment, the neighbour least along the segment's axis; under the motif that is
C5 (|cos 118 deg| = 0.47 against 0.97 for B and 0.98 for C3), so the branch it removes
is the helix 5' of the bulge, not the hairpin — its comment used to say otherwise.
Standard KLs are untouched: a KL-only design builds and solves byte-for-byte as with
the flag off.

Flag interactions: `kl_bkl_motif` with any template but `motif` is refused at config
load (`Flags::check_combinations`, one message naming every motif-bound flag that is
on and the fix `kl_bkl_motif = false`) and again by `build_case`; the branched motif
replaces the KL motif loop by loop and has nothing to replace under another template.
`kl_bkl_motif = false` under the motif template is legal and puts every loop on the KL
motif, which is how a bKL design is compared with and without the branched motif.

---

## `rnatwine-core/src/model/kissing_loop.rs`

### Kissing-loop geometry, templates and cage builders

Kissing-loop geometry, templates and cage builders.

Two hairpin loops pair antiparallel (`fwd[0]` with `rev[last]`) across an
interface; the types here express that pairing to the solver.

`kl_template` lifts 16 distance constraints from a formed loop: 6 rungs,
then 5 + 5 diagonals. A base pair held by a single distance edge has zero
torsional and bending rigidity, so rungs alone leave the halves' relative
twist a free mode. The two diagonal families differ in length, encoding handedness.

KL connectivity must be read from the `Pseudoknots info:` block, never from
geometry: a parallel pairing gives a plausible mean distance but a scrambled twist profile.
An open KL must not carry stack edges, or its rungs and diagonals cement the loop open.

### kl_geometry entry order

From `pub fn kl_template(pos_ref: &Positions, kl_ref: &[(usize, usize)]) -> Vec<TemplateEntry>`.

Lift the full intra-KL geometry from a design where the KL is formed.

Returns 16 entries for a 6-bp KL: `n` rungs, then the two diagonal families
interleaved (`(i,k)-(j,k+1)` then `(i,k+1)-(j,k)`, for each `k`). Order matters:
floating-point summation is not associative, so a permuted list will not
reproduce a total bit-for-bit.

`kl_ref` must be the antiparallel pair list from `KissingLoop::pairs`, never
from a distance search. Must not be lifted from an open KL: its register is undefined.

### Baked 3HT motif template

From `pub fn kl_template_3ht(n_bp: usize) -> Vec<TemplateEntry>`.

The baked 3HT motif as a template — the built-in default, needing no design.

Same shape, slot vocabulary and entry order as `kl_template`: `n_bp` rungs, then
the two diagonal families interleaved A,B,A,B per `k`.

Used as the terminal fallback when a design has no closed kissing loop of its own
and no `--reference` is given. `build_case` must rank it below both an explicit
reference and a self-sourced loop; `tests/phase9_baked_motif.rs` pins that ordering.

Not bit-identical to `kl_template`: a live lift's 16 rest lengths are not all equal
within a family, while this builder emits one value per family. A parity check must
assert agreement to a few ULPs, not bitwise equality.

### kl_template_intra ordering

From `pub fn kl_template_intra(n_bp: usize, base: Option<&[TemplateEntry]>) -> Vec<TemplateEntry>`.

A template with intra-half entries added, pinning each half's own length.

`base` is the cross-half template to append to; `None` uses `kl_template_deposited`.
`kl_template`/`kl_template_deposited` carry only cross-half distances, which pin the
halves to each other but leave each free to compress along its own axis.

Entries are appended per `tag in (i, j)`, then ascending `d`, then increasing offset;
float summation is not associative, so a permuted list does not reproduce the same total.

### Bulge pair detection (A:A coaxial stacks)

From `pub fn bulge_pairs(pos: &Positions, pairs: &[(usize, usize)], tol_nm: f64) -> Vec<(usize, usize)>`.

Find unpaired nucleotides that are geometrically base-paired anyway.

Returns `(i, j)` with `i < j`, sorted, excluding pairs already in `pairs`.

A 180-degree kissing loop is one continuous coaxial helix through the A:A bulge, but the
dot-bracket calls the bulge nucleotides unpaired, so `build_elastic` gives them no rung/
diagonals and severs the elastic network exactly where the stem meets the loop.

Detection is geometric rather than by sequence, so any non-canonical pair holding a coaxial
stack together is found the same way.

#### Errors

### correct_bulge_rest

From `pub fn correct_bulge_rest(model: &mut ElasticModel, runs: &[Vec<usize>]) -> Vec<BulgeRestRecord>`.

Retarget over-stretched backbone steps at A:A bulges to library geometry.

Mutates `model.stretch.rest_len`; returns the records.

The two backbone steps into a kissing loop are built far wider than a real backbone step;
since rest lengths come from built geometry, `K_BACKBONE` pins the bulge there through every
relaxation. Invisible in coarse metrics; shows up on atomistic rebuild as over-long O3'-P
"bonds" on one side of every bKL.

Operates on **KL-unit runs**, not isolated bulge nucleotides: within a run the two leading
steps get different library lengths and a per-nucleotide scan can't distinguish them, since
each bulge nucleotide borders only one of the two steps.

`bend.l_avg` is untouched: it is computed from `pos0`, independent of `rest_len`.

### Stem-cap stacking detection

From `pub fn kl_stem_pairs(`.

Find the stem base pair each end of a kissing loop is stacked on.

Returns one entry per braced step, or empty when no stem is found within `max_gap`
nucleotides.

A kissing loop's terminal base pair continues the stem's helical axis as a base-pair step,
but the model has no term for it, leaving the loop to hinge on single-strand bending
stiffness where it should be rigid.

**Matching is by sequence proximity along each strand, never by distance**: the two loops of
a formed KL are coaxial and adjacent, so the nearest base pair to one loop's terminus is
often from the other loop's stem.

### KL-stem brace rest-length sourcing

From `pub fn kl_stem_template(`.

Lift the four KL-stem brace rest lengths from a FORMED loop in this design.

Returns the 4-vector `(kl-sa, kl-sb, partner-sa, partner-sb)` of medians, or `None` when the
design has no formed loop to learn from.

Averages over the design's formed loops (all sharing the same A-form interface geometry) to
give rest lengths for bracing loops closed by the solver.

**Sourcing is gated on EVERY rung, not on rung 0** — gating on one rung would admit a merely
wide or hinged loop as a template source.

### add_kl_stem_braces geometry

From `pub fn add_kl_stem_braces(`.

Brace each kissing loop to the stem it caps, as a rigid A-form step.

Adds both cross-diagonals and both same-strand rails per interface, fixing relative position
AND orientation (an angle term alone would leave relative twist a zero-energy mode). Returns
the number of edges added.

An open loop (worst rung beyond `KL_TARGET_NM + SELF_REST_TOL_NM`) takes rest lengths from
`template_geometry` instead of its own geometry, scaled by `1 / (1 + (dev / 0.02)^2)`; a
brace exceeding `OPEN_BRACE_E_CAP` is skipped rather than deforming the input.

Rest lengths come from as-built geometry, so any pre-existing KL-to-stem angle is frozen
as-is, not corrected toward A-form.

### add_kl_fixture weld invariant

From `pub fn add_kl_fixture(`.

Weld every KL unit to the terminal base pairs of the stem it caps.

`release_flank` controls whether unpaired flank members are excluded from the
weld set (see `kl_unit_pinned_members`).

Every weld is satisfied at `pos` by construction, so this stores no strain in
the built structure. Do not close the stem-to-loop register gap by re-resting
these welds; that trades the junction fix for stem strain or clashes — the gap
must be closed where the unit is posed, not where the stem is welded.

### add_kl_half_rigid

From `pub fn add_kl_half_rigid(`.

Lock each KL half to its own built (motif) conformation.

An open half is left internally floppy by `add_kl_stem_braces` (which uses
`only_formed` so a travelling loop isn't welded shut across the interface); this
adds all intra-half distances at their BUILT separation, keeping a half's shape
while the two halves stay free to travel, rotate and register. Rest lengths come
from `pos`, so the term reads exactly zero at built geometry and stores no strain.

Locking the halves can push mis-registration into the pose, which `KLPoseTerm`
is responsible for closing.

Must run BEFORE any force-capped term: that sizes `max_dev` to the edge list, and
appending edges after leaves it short, failing with a broadcast error.

### KL_REFERENCE_TWIST_DEG

From `pub const KL_REFERENCE_TWIST_DEG: [f64; 6] = [0.0, 31.5, 62.8, 93.5, 122.5, 145.0];`.

Cumulative twist profile of a correctly formed 6-bp KL, degrees.

Must be measured with `kl_geometry`'s fourth return (unsigned angle of each rung to rung 1);
unsigned `arccos` saturates at 180 deg, so a replacement value must use the same convention.

### PHASE_LOCK_TOL_NM

From `pub const PHASE_LOCK_TOL_NM: f64 = 0.15;`.

Phase gate tolerance, nm.

An open loop gets rungs only until they are satisfied within this tolerance; diagonals,
which lock relative rotation (phase), must not engage before the halves have met.

### HINGE_SPREAD_NM

From `pub const HINGE_SPREAD_NM: f64 = 0.70;`.

Rung-distance spread above which a loop is HINGED.

Gates on a hinge, not on openness: a hinged loop's diagonals encode the phase of the
geometry it is stuck in, so imposing them prevents closure.

### KL_FORMED_MAX_NM

From `pub const KL_FORMED_MAX_NM: f64 = 1.15;`.

Unused by this model; kept for parity with the constant's source.

The solver threshold (`CLOSED_FACTOR * KL_TARGET_NM` = 1.636 nm) and the exporter
threshold (1.500 nm) answer different questions and must stay separate.

### OPEN_BRACE_E_CAP

From `pub const OPEN_BRACE_E_CAP: f64 = 12.0;`.

Energy an open-loop brace may store in the as-built geometry, pN·nm.

4.28 pN·nm is 1 kT; storing more than a few kT before the solve starts means the
brace has changed the input structure.

### SELF_REST_TOL_NM

From `pub const SELF_REST_TOL_NM: f64 = PHASE_LOCK_TOL_NM;`.

Deviation from `KL_TARGET_NM` above which `add_kl_stem_braces` stops trusting a
loop's own geometry for brace rest lengths.

Equal to `PHASE_LOCK_TOL_NM`. A wider bar would let braces rest on splayed
geometry, welding the interface open at zero stored energy.

### KL_HALF_K

From `pub const KL_HALF_K: f64 = 5.0e4;`.

Stiffness for the intra-half braces of `add_kl_half_rigid`, pN/nm.

Numerically equal to `KL_STEM_K`; code must select on the returned edge block,
never on `k` alone, since identifying brace families by stiffness conflates the two.

### KL_FIXTURE_TERMINAL_BP

From `pub const KL_FIXTURE_TERMINAL_BP: usize = 2;`.

Terminal base pairs of the abutting stem that a KL unit is welded to.

Two is the minimum fixing all six relative degrees of freedom: one base pair
gives a hinge line through its two nucleotides.

### KL_FIXTURE_K

From `pub const KL_FIXTURE_K: f64 = 4.8e4;`.

Stiffness of the fixture welds, pN/nm.

Deliberately off-round: edge families get rescaled by matching stiffness
(`isclose(k, K_STACK, rtol=0.02)` or `K_DIAGONAL_BEND`), so this must stay outside
the 2% match window of both or it will be silently rescaled.

### BULGE_REST_MIN_NM

From `pub const BULGE_REST_MIN_NM: f64 = 0.60;`.

Only steps longer than this are corrected, nm.

Above the reference duplex's 0.557 nm stacked step, far below the 0.861 nm the
exporter produces at bulges, so a correctly spaced bulge is not perturbed.

### KL_3HT_RUNG_NM

From `pub const KL_3HT_RUNG_NM: f64 = 1.022_160_000_000_002;`.

Rung separation of the baked 3HT motif, nm. The built-in default template.

Not `crate::units::KL_TARGET_NM`: they differ by 4.0e-5 nm and are never
interchangeable — `KL_TARGET_NM` is the formed-test target, this is a rest length.

### KL_DEPOSITED_INTRA_NM

From `pub const KL_DEPOSITED_INTRA_NM: [(usize, f64); 5] = [`.

Intra-half separations along one loop half, nm, indexed by step `d`.

Kept as an array indexed from `d = 1`: iteration order decides append order in
`kl_template_intra`, which decides float summation.

Units are nm, not Angstrom/10: a genuine half-length compression must read negative.

### KL_TWIST_PER_STEP_MODEL_DEG

From `pub const KL_TWIST_PER_STEP_MODEL_DEG: f64 = 22.5;`.

Twist per step in the coarse model, degrees.

The gap against `KL_TWIST_PER_STEP_DEPOSITED_DEG` is why the coarse template
cannot reach the correct twist however hard it is pulled.

### kl_template_deposited

From `pub fn kl_template_deposited(n_bp: usize) -> Vec<TemplateEntry>`.

A template from deposited-structure geometry rather than a coarse lift.

Same shape and slot vocabulary as `kl_template`, so `apply_template` maps it
unchanged. Selected via `crate::model::build::TemplateChoice::Deposited`.

### truncate_template

From `pub fn truncate_template(template: &[TemplateEntry], n_bp: usize) -> Result<Vec<TemplateEntry>>`.

The first `n_bp` base pairs of a template, as a template.

Keeps constraints whose endpoints both fall inside the first `n_bp` steps.
#### Errors
`Error::Inconsistent` when no constraint survives.

### apply_template

From `pub fn apply_template(`.

Map a template onto one KL's nucleotide indices.

Returns edges ready to append to an `ElasticModel`, in template order.

#### Errors
`Error::Inconsistent` when the KL has fewer pairs than the template spans.

### pub twist_deg: Vec<f64>,

From `pub twist_deg: Vec<f64>,`.

Cumulative twist: the **unsigned** angle of each rung to rung 1, degrees.

Compare only against `KL_REFERENCE_TWIST_DEG` — the unsigned `arccos` saturates at
180 deg and cannot distinguish +170 from -170.

### norm_np

From `fn norm_np(v: Vec3) -> f64`.

`|v|` with **plain** arithmetic, matching `numpy.linalg.norm`.

`crate::geom::norm` uses a fused multiply-add and differs from this by up to 1 ulp; near an
`acos` argument of 1.0 that is amplified to `~sqrt(eps)`, so `kl_geometry`'s twist
computation uses this instead.

### kl_geometry

From `pub fn kl_geometry(pos: &Positions, kl: &[(usize, usize)]) -> KlGeometry`.

Diagnose whether a KL is a proper antiparallel duplex.

**Check both pair distances and twist** — rungs can sit at the target distance with tens of
degrees of twist error.

### let c = (u[0] * v0[0] + u[1] * v0[1] + u[2] * v0[2]).clamp(-

From `let c = (u[0] * v0[0] + u[1] * v0[1] + u[2] * v0[2]).clamp(-1.0, 1.0);`.

PLAIN arithmetic, deliberately not `geom::dot`: its fused multiply-add changes
whether `acos` near rung 0 (true value 1.0) returns 0 or a small nonzero value,
amplified by `acos` to a `sqrt(eps)`-sized output difference.

### twist_error_with

From `pub fn twist_error_with(pos: &Positions, kl: &[(usize, usize)], reference: &[f64]) -> f64`.

RMS deviation of a KL's twist profile from a formed reference, degrees.

Below ~5 deg the loop has formed correctly; above ~20 deg it has closed to the right distance
in the wrong register.

Compared over `min(len(twist), len(reference))` entries.

### is_hinged_with

From `pub fn is_hinged_with(pos: &Positions, kl_pairs: &[(usize, usize)], spread_nm: f64) -> bool`.

True when a loop is HINGED — closed at one end, splayed at the other.

Judged on the **spread** of rung distances (see `HINGE_SPREAD_NM`), not on openness.
A loop with fewer than 3 pairs is never hinged.

### template_is_connected

From `pub fn template_is_connected(`.

True when every RUNG of `template` is satisfied within `tol_nm`.

"Connected" means the halves have met at the right distance; phase may still be wrong.
Judged on rungs alone, deliberately, so the test isn't circular with what it gates.

### let nb_i = nb(i);

From `let nb_i = nb(i);`.

Both must be flanked by real pairs: a genuine bulge pair sits
INSIDE a helix. Two unpaired nucleotides that merely drift within
1.02 nm of each other in a loop are not a base pair.

### if !nb_i

From `if !nb_i`.

The flanking pairs must themselves be partners, i.e. the candidate
continues an existing helix rather than bridging two unrelated
strands. This is the test that makes the A:A a STACKED pair.

### add_bulge_pairs

From `pub fn add_bulge_pairs(`.

Attach `bulge_pairs` to a model as rungs.

Rest lengths come from `pos`, so the term is zero in the as-built structure. Idempotent.
Returns `(n_added, all_detected_pairs)`.

### let mut found = None;

From `let mut found = None;`.

Walk outward along the backbone for the first paired nucleotide that
is NOT part of this kissing loop: that is the stem terminus,
trying +1 first, then -1, keeping the first hit.

### kl_unit_runs

From `pub fn kl_unit_runs(`.

The contiguous nucleotide runs making up each kissing loop half, unfiltered by
length and clamped to the coordinate count.

Differs from `half_runs`: keeps a half of any length >= 6, and is the run
list `correct_bulge_rest` must use since per-bulge windows can't distinguish
the short leading step from the long one.

### let mut halves: Vec<Vec<usize>> = Vec::new();

From `let mut halves: Vec<Vec<usize>> = Vec::new();`.

Group by strand, not by contiguity. A half is contiguous except that
its outer A:A member can be separated from the KL pairs by the
loop-out, which is unpaired and so absent from both sets.

### kl_fixture_sites

From `pub fn kl_fixture_sites(`.

Locate, per KL half, the unit nucleotides and the terminal base pairs they cap.

The unit's own pairs must be excluded from the terminal-pair search, or the
search returns a pair made of the loop's own nucleotides and welds it to itself.
When a half is its own whole segment, the anchor is the next stack along the
strand, found by walking outward in index to the first pair in a different segment.

### let mut cand: Vec<usize> = Vec::new();

From `let mut cand: Vec<usize> = Vec::new();`.

The half is its own whole segment. Walk outward in index for the
first pair in a different segment — the helix the loop actually
caps. On a tie, the inward (`min - step`) side wins.

### kl_unit_pinned_members

From `pub fn kl_unit_pinned_members(`.

Which members of a KL unit the rigid cage terms may pin, and which to release.

Returns `(pinned, released)`, both sorted. Pins pseudoknot rung members and A:A
bulge members; releases any remaining unpaired flank between the bulge and the
first rung. A half with no detectable bulge stays fully pinned.

### append_edges

From `pub fn append_edges(model: &mut ElasticModel, new: &[KlEdge])`.

Append edges, keeping **all four** per-edge arrays the same length.

Forgetting to extend `max_dev` here surfaces as a broadcast error only once some
other term has created a `max_dev` array.

New edges are appended as **uncapped** (`inf`), so these braces are purely harmonic.

### kl_formed_report

From `pub fn kl_formed_report(`.

The per-loop KL-formed metric.

A twist-register test with a 5 deg tolerance, not a distance test: correct rung
spacing can still show open. Judge on gap and twist error, never the boolean alone.

Reporting uses the **mean** rung distance; openness elsewhere uses the max.

### let scale = fds

From `let scale = fds`.

Scale on the larger of the analytic and finite-difference magnitudes:
scaling on the analytic magnitude alone would let an all-zero analytic
gradient score a perfect 0.0 relative error against any finite difference.

---

## `rnatwine-core/src/model/reference.rs`

### Helix axis routines

From `pub fn smoothed_axis(mids: &[Vec3], turn_bp: usize) -> Option<(Vec3, Vec3)>`.

Helix axis from base-pair midpoints, smoothed over one helical turn.

Returns `(axis, centre)`. Requires at least one full turn of midpoints, since a
fit over less measures the spiral rather than the axis.

Distinct from other axis routines in the crate (`solve::junction::stack_axis`,
`solve::propeller::stack_axis`, `solve::curl::exact_axis`, `solve::curl::smoothed_axis`);
each is calibrated independently and must not be unified.

### Coaxial step rise and turn

From `pub fn coaxial_steps(pos: &Positions, pairs: &[(usize, usize)]) -> (Vec<f64>, Vec<f64>)`.

Coaxial step rise and turn measured along one chain of base pairs.

Returns `(rises_nm, turns_deg)`. Rise is midpoint-to-midpoint spacing (~0.427 nm,
not the 0.281 nm axial rise); turn is the angle between consecutive rung vectors.

Callers must filter to closed loops (worst rung gap within `2 * KL_TARGET_NM`) first.

---

## `rnatwine-core/src/model/stacking.rs`

### Stacking struts and helix observables

Struts that keep a helical stack behaving like a helix, plus the geometric
observables used to tell whether it still is.

A base pair modelled as one distance edge has zero torsional and zero bending
rigidity: a lone rung fixes backbone distance but leaves the pair free to
shear. The cross-diagonals per base-pair step supply duplex twist
resistance; `seam_braces` adds them for pairs `build_elastic` leaves
without them.

`K_AXIAL` is set at the base-pair scale and must exceed the backbone
stiffness (2.6e3) so a stack bends rather than telescopes.

Only `seam_braces` / `add_seam_braces` and the observables reach the
solved model; `axial_struts`, `radial_struts` and `coaxial_struts`
belong to `stack_constraints`, used by the viewer and the staged route.

### Axial struts geometry and rest lengths

From `pub fn axial_struts(`.

Struts that hold stack rise constant while leaving bending free.

For each stack and each base pair `k`, connects both nucleotides of pair
`k` to their counterparts `span` steps along.

Rest lengths come from `pos`, so pass an unstrained configuration.

#### Errors

`span < 2`: a one-step chord shortens when the stack bends, so it would
resist bending as well as stretch, and the two modes could not be priced
separately.

### Radial struts geometry

From `pub fn radial_struts(`.

Cross-strand struts that hold the base pair's radial standoff from the axis.

For pair `(i, j)` and pair `(p, q)` `span` steps along, connects `i -> q`
and `j -> p`. Unlike the same-strand chords in `axial_struts`, these
cross the duplex diagonally over two steps, so their length depends on
how far the base pairs sit from the helix axis.

The edge set is deduplicated and sorted, unlike `axial_struts`; edge order
determines summation order in the energy.

#### Errors

`span < 1`.

### Coaxial-junction continuation struts

From `pub fn coaxial_struts(`.

Continuation struts across coaxial junctions, to stop end fraying.

Links the last `n_bp` base pairs of one stack to the first `n_bp` of its
coaxial partner, so the terminal step is braced the way an interior step
is. Only `coaxial` junctions are treated; crossovers are genuine hinges
and are left alone.

Three edges per paired step (`a0-b0`, `a1-b1`, `a0-b1`), not two: the
third is the cross-diagonal, without which the paired step is a
rung-and-rails ladder with no shear resistance. The set is deduplicated
and sorted so edge order (and summation order) is deterministic.

The facing ends are chosen by comparing all four end-to-end midpoint
distances and taking the nearest, then walking `n_bp` steps inward from
each.

`pos` must be an unstrained reference configuration; rest lengths taken
from a strained export would bake the defect in.

### Seam-brace candidate geometry

From `pub fn seam_braces(`.

Cross-braces for base pairs that stack geometrically but not in register.

`build_elastic` places a base pair's two cross-diagonals only when the
next step continues in antiparallel register. At a seam the helix hands
off to a different partner strand, so that test fails and the pair gets a
rung with no torsional or bending rigidity at all.

Candidates are identified geometrically: a pair within `max_rise_nm` of a
neighbouring base pair, with rung vectors within `max_angle_deg`, where
that neighbour is already braced.

Pairs of an unformed kissing loop must be passed in `exclude_pairs`, or
they get braced rigid at the as-built splayed distance.

Returns the extra edges bracing each such pair to its stacking neighbour
into a rigid tetrahedron: the two rungs plus four connecting edges fully
determine four points. Edges already present are not filtered here (the
builder dedupes), and rest lengths come from `pos`, so pass BUILT
coordinates.

### Design-coaxial seams as stack steps

From `pub struct CoaxialSeam`, `coaxial_seams`, `seam_stack_struts`, `seam_bend_triples`,
`merge_seam_segments`.

The segmenter (`solve::rigid::helix_segments`) splits a helix wherever the pair list
stops running `(i, j) -> (i + 1, j - 1)`: at a nick, a strand change, a bulge. Where two
such segments are stacked end to end at the built geometry — the design's own coaxial
continuation, 17 on the five-helix tile, 57-63 on the boxes and the pore — the built
model gave the seam step ONE backbone edge (`K_BACKBONE`, 2631 pN/nm) on the continuous
strand and one coaxial-junction strut (`solve::junction::COAXIAL_K_SEP`, 300 pN/nm)
between the nearest nucleotides, while an interior step carries two diagonals at
7.5e4 / 8065 pN/nm, four bending triples and a twist step. A seam could therefore hinge
for a few pN·nm: on the flexible-lid box ten of 57 seams had opened their rise from 0.43
to 0.60-0.69 nm or turned their rungs by up to 73 degrees after the relax.

**Seam test.** A base pair at one END of segment `lo` and a base pair at one end of
segment `hi`, joined by a covalent step `nt -> nt + 1` on one strand, with built pair
midpoints within `units::COAXIAL_STEP_MID_NM` (0.6 nm) and rung vectors within
`units::COAXIAL_STEP_RUNG_DEG` (45 degrees) — the same numbers
`io::elastic_build::classify_edges_topological` uses to tell a coaxial step from a
crossover. A pair interior to its segment never seams. Each segment end carries at most
one seam (nearest wins); a one-pair segment is its own head and tail and may seam on
both sides.

**Orientation.** The two pairs are stored oriented so that slot 0 of `p1` and `p2` is one
physical strand and slot 1 the other (`hi_swapped` records that the stored tuple of `hi`
had the strands the other way round); `lo_rev` / `hi_rev` record whether each stored
segment is walked backwards to reach / leave the seam. With that, the seam step
`p1 -> p2` is exactly a within-segment step `(i, j) -> (i + 1, j - 1)`.

**What is added** (flag `coaxial_seam_stack`, default on, legacy off):

* the twist-dominant diagonal `(p1.0, p2.1)` at the builder's raw `K_STACK` and the
  bend-sensitive diagonal `(p2.0, p1.1)` at `K_DIAGONAL_BEND_SOFT`, both at built rests,
  appended BEFORE the `k_stack_scale` and `k_diagonal_bend` rescales so they land at the
  same delivered stiffness as every other diagonal;
* on the strand the chain does NOT continue through, the two bending triples centred on
  its seam nucleotides, each reaching one pair into a segment, at `EI_STRAND`, resting at
  built angles (`ElasticModel::append_bend_triples`); the continuous strand has its
  triples from the chain already;
* one merged pair run per seam chain for the twist term (`merge_seam_segments`), so the
  seam step and the one-turn chords across it are restrained. Every other term (curl,
  propeller, crossover, junctions, seam braces, KL cages) and the report keep the
  original segments.

A diagonal already present (a brace or cage edge on the same pair) is not doubled and is
counted; a seam whose four nucleotides all lie in one KL-coaxial stem run is left to that
term and counted; the coaxial-junction strut stays (counted). The CLI reports all of it
on one `coaxial seams` line. The synthetic tests split an ideal duplex into two segments
and check that the seam gets exactly the interior step's members, that a rigid hinge
about the seam costs nothing before and something after, and that a one-pair segment
between two stacks merges into one run in a consistent orientation.

### K_AXIAL

From `pub const K_AXIAL: f64 = 3.0e5;`.

Stiffness for axial struts, pN/nm.

Set at the base-pair scale, above the backbone's 2.6e3, so a stack bends
rather than telescopes.

### K_COAXIAL

From `pub const K_COAXIAL: f64 = 3.0e4;`.

Stiffness for coaxial-continuation struts, pN/nm.

One order below `K_AXIAL`: a junction is the legitimate place for the
structure to flex, so it should not be as rigid as a stack's interior.

### SEAM_MAX_RISE_NM

From `pub const SEAM_MAX_RISE_NM: f64 = 0.45;`.

Default midpoint-separation cut for a seam brace, nm.

This is the separation between rung *midpoints* of pairs on either side
of a seam, not the A-form rise; reading it as a rise is a mistake.

### stack_rise

From `pub fn stack_rise(pos: &Positions, seg: &[(usize, usize)]) -> Vec<f64>`.

Per-step rise along the helix axis, nm.

oxDNA coordinates are backbone sites, so base-pair midpoints spiral about
the axis and raw spacing between them is not the rise. Rise is the axial
component: midpoints are projected onto the frame-derived axis and
differenced along it.

### orbit_radius

From `pub fn orbit_radius(pos: &Positions, seg: &[(usize, usize)]) -> Vec<f64>`.

Distance of each base-pair midpoint from the stack's helix axis, nm.

Collapse toward zero is the distortion mode `radial_struts` exists to
prevent; no strand-local edge can detect this collapse since strand-local
distances stay put while it happens.

### turning_angle

From `pub fn turning_angle(pos: &Positions, seg: &[(usize, usize)]) -> Vec<f64>`.

Turning angle at consecutive base-pair-midpoint triples, degrees.

The axis-free companion to `orbit_radius`, preferred for short stacks:
fitting an axis to few base pairs carries significant bias.

### fraying

From `pub fn fraying(pos: &Positions, seg: &[(usize, usize)]) -> f64`.

End-versus-interior rise excess for one stack, nm.

Positive means the terminal steps are stretched relative to the
interior, which is the fraying signature. `0.0` for stacks too short to
have an interior.

### add_seam_braces

From `pub fn add_seam_braces(`.

Seam braces appended to an existing edge set.

Returns the new edges plus their rest lengths and stiffness; the caller
applies the mutation.

`k_brace = None` uses the maximum existing edge stiffness, so a seam pair
is not softer than its neighbours.

Edges already in `existing_edges` are dropped, so calling twice adds
nothing, but callers must still guard against re-invocation since this is
idempotent by construction, not by design.

### let f0 = fraying(&pos, &seg);

From `let f0 = fraying(&pos, &seg);`.

Not ~0 on this fixture: axis tilt makes the projected step vary
periodically along the stack, so the terminal steps read higher than the
interior median and `fraying` reports a small positive value on a stack
that is not frayed at all. Read fraying as a relative measure across
designs rather than an absolute threshold.

---

## `rnatwine-core/src/pipeline.rs`

### Model assembly ordering

The adopted model assembly and the deterministic fold driver.

#### The object that is solved

`build_solve_model` mutates `case.model` (an `ElasticModel`) in place and
returns nothing. The plain fold route relaxes `case.model`, not the return
value of this function. `ContactTerm` and `ChiralityTerm` are not attached
here: `ContactTerm` does not implement the term trait, and `CapsuleContact`
is the only steric term in scope.

#### Attachment is idempotent

Several blocks append edges to `case.model`. Calling the builder twice on
one case would double-restrain it, so each edge-appending block is guarded
by a flag recorded in `crate::solve::ElasticModel::built`.

#### Ordering constraints

1. Seam braces must run before the two rescales: `add_seam_braces` defaults
   `k_brace` to `max(existing k_edge)` (the rung stiffness `K_STACK`), and
   the `k_stack_scale` rescale matches on that value and scales braces with
   the truss. Running braces after leaves them `1/k_stack_scale` too stiff
   (4x at the adopted 0.25).
2. `kl_half_rigid` must run before any force-capped term creates `max_dev`,
   or appending edges afterward leaves that array short.
3. `k_diagonal_bend`'s selector must match both build-time values: the
   builder emits `K_DIAGONAL_BEND_SOFT` by default, so a selector keyed
   only on the unsoftened `K_DIAGONAL_BEND` finds nothing and no-ops.

### Seam brace stiffness ordering

From `if flags.seam_braces && !state.seam_braced`.

── seam braces ──

Must run before both rescales: `add_seam_braces` defaults `k_brace` to
`max(existing k_edge)`, which at this point is the rung stiffness
`K_STACK`. The `k_stack_scale` block below matches on that value and
rescales the braces along with the truss, so a seam brace ends up at
`K_STACK * k_stack_scale` rather than at the unscaled value.

### Bulge rung stiffness ordering

From `let (n_bulge, _bg) =`.

At the unscaled `K_STACK`: a bulge rung is a base pair and must not
be softer than one, and the `k_stack_scale` selector below matches
on that value, so a bulge rung built pre-scaled would be invisible
to it.

### Truss rescale idempotency guard

From `let done = state.k_stack_scale;`.

Idempotent: a second call legitimately finds nothing at the
unscaled value. Guard on the recorded scale, not on edge
counts, and error only if the model has neither scaled nor
unscaled truss edges, which means the selector itself is wrong.

### KL register term template source

From `let rt = klr::KLRegisterTerm::new(`.

`reference_kl`/`reference_pos` come from a sibling design and are the
ONLY template available when this design has no formed loop of its own.
Without them the term is EMPTY on exactly those designs, so their loops
close on rung DISTANCE at the wrong orientation.

### KL pose term anchor convention

From `let pt = klr::KLPoseTerm::new(`.

Half-to-half pose at the ideal spacing, not the as-built one. The
register term's whole-unit fit absorbs a wrong relative pose into
its own rigid-body degrees of freedom and under-reports the defect;
this anchors on half A and restrains half B to the template.

### Formed-pose weld retarget ordering

From `if flags.kl_formed_rest`.

── rest the loop-to-stem welds on a formed pose ──

Must run after every term that adds edges (fixture, half_rigid,
stem_braces): it mutates `rest_len` on the loop-to-stem welds only, so
running it earlier would miss the welds those terms create. Must not be
nested inside another flag's block, or the term is never built while
the flag reads as on.

Idempotent by construction: the new rest is read from a pose derived
from the built coordinates and does not depend on the current rests, so
no assembly-state guard is needed.

### AssemblyState

From `pub struct AssemblyState`.

Idempotence flags and per-term counters for the adopted model assembly.

The caller owns this record and passes it in: the elastic model belongs to
another track and must not widen its struct, and an explicit parameter
means a caller cannot silently re-assemble onto a fresh record and
double-restrain the model. Several assembly blocks append edges, so
re-running the builder on one case without reusing its state would
double-restrain it.

### seam_segments

From `pub fn seam_segments(case: &RelaxationCase) -> Vec<Vec<(usize, usize)>>`.

Segment list for the seam-brace finder, rebuilt at the seam floor.

`seam_braces` skips any pair already inside a segment, so it must be given
the strict helix segmentation (`bld::SEAM_SEGMENT_MIN_BP`), not
`case.segments` (`bld::SEGMENT_MIN_BP`, which exists so the solver gets a
body for every paired run) — at the solver's floor every seam candidate is
already in a segment and the braces vanish.

### unformed_kl_pairs

From `pub fn unformed_kl_pairs(case: &RelaxationCase, pos: &Positions) -> Vec<(usize, usize)>`.

Base pairs of every kissing loop that is not closed at the built geometry.

Terms whose rests come from built geometry must exclude these: welding a
step that touches an unformed loop at its splayed as-built length keeps a
hinged clasp from closing.

### open_kl_pairs

From `pub fn open_kl_pairs(case: &RelaxationCase) -> Vec<(usize, usize)>`.

Base pairs of every open kissing loop, as `build_case` judged openness.

Distinct from `unformed_kl_pairs`: the two "not closed" predicates differ
and must not be conflated.

### build_solve_model

From `pub fn build_solve_model(`.

Attach every adopted physical term to `case.model`, in place.

Mutates `case.model` and returns nothing; see the module docs for why the
return value is not the solved object.

#### Errors

Propagates `crate::Error::Inconsistent` from the coaxial-restraint
builder, and from the truss rescale when its selector matches nothing at
either the unscaled or the scaled value.

### let p0 = case.pos_built.clone();

From `let p0 = case.pos_built.clone();`.

Built coordinates, bound unconditionally: several blocks below need
them, and reading them only inside one gated block would make later
blocks depend on that block having run.

### let runs = klmod::kl_unit_runs(&p0, &case.pairs, &case.kissi

From `let runs = klmod::kl_unit_runs(&p0, &case.pairs, &case.kissing_loops);`.

Runs from the KL units, not per-bulge windows: within a run the
two leading steps are distinguishable by position and the
library assigns them different lengths.

### if flags.kl_half_rigid

From `if flags.kl_half_rigid`.

── intra-half rigid cages ──
Must run before any force-capped term creates `max_dev` (none does on
this path); gated only by the flag, not by an assembly-state guard.

### if let Some(kdb) = flags.k_diagonal_bend

From `if let Some(kdb) = flags.k_diagonal_bend`.

── the two match-by-value rescales ──
Applied by rescaling edges already at the build-time value, never by
rebuilding, so the value reaches the model the caller already holds.

### let mut n = 0usize;

From `let mut n = 0usize;`.

Match either build-time value: the builder emits
K_DIAGONAL_BEND_SOFT by default, so a selector keyed only on the
unsoftened value finds nothing and the override silently no-ops.

### state.kl_formed_rest = Some((pose, weld));

From `state.kl_formed_rest = Some((pose, weld));`.

A capped pose is not the formed geometry; callers must check
`PoseReport::converged` before treating this as a formed-geometry
rest rather than reading a capped pose as one.

### if flags.kl_bend_balance

From `if flags.kl_bend_balance`.

── bend balance across each rigid KL ──
Must sit at top level, not inside another flag's block, or the flag is
accepted while the term is never built.

### if flags.kl_coaxial

From `if flags.kl_coaxial`.

── KL coaxial alignment ──
The rest angle is measured from the design's own already-formed loops,
so it adds ~0 energy where the input is already right. Skipped when a
design has no formed loop to calibrate from.

### if flags.crossover_natural

From `if flags.crossover_natural`.

── the natural crossover angle ──
Not zero at the built geometry, by design: it injects the stored
tension of the forced-parallel lattice.

### let kl_pairs: Vec<Vec<(usize, usize)>> =

From `let kl_pairs: Vec<Vec<(usize, usize)>> =`.

The SAME pseudo-segments as the other attach site: a KL's nucleotides are
unpaired in the input, so without this a travelling clasp has no exclusion
volume. Grouping is by COAXIAL CHAIN, with same-chain pairs dropped.

### let ungrouped = build(None);

From `let ungrouped = build(None);`.

Groups are keyed to the capsule list, so they must be derived from
the same data the term will hold: build once ungrouped to get that
list, since this crate keeps the term free of the case type.

### fold_plain

From `pub fn fold_plain(`.

`fold(case, route="plain")`: one deterministic relax from the built geometry.

This is the only route: there is no `route` parameter to get wrong.

The sequence is: resolve `k_stack_scale`'s sentinel, assemble the model, then
relax `case.model` (not the assembly's return value) from `case.pos_built` at
`plain_maxiter`.

#### Errors

Propagates from `build_solve_model` and from the relaxation.

### FoldOutcome

From `pub enum FoldOutcome`.

What `fold_plain_observed` returns.

A cancelled fold carries no `FoldResult` — see
`crate::solve::elastic::RelaxOutcome`.

### fold_plain_observed

From `pub fn fold_plain_observed<O>(`.

`fold_plain` with an observer, for a GUI's progress readout and cancel
button.

The model assembly runs first and is **not** observable: it is construction,
not iteration.

#### Errors

As `fold_plain`.

---

## `rnatwine-core/src/solve/axisbend.rs`

### Axis-bend harmonic

Two-sided harmonic on per-step helix-axis curvature, `0.5 k (kappa -
kappa_built)^2` per window. The observable and its gradient chain are
`solve::curvature`'s, unchanged — only the energy wrapped around them differs.
Behind `axis_bend`, ON by default and adopted only as a pair with
`crossover_uncapped`, refused together with `curvature_wall` — which a config
wanting the wall now meets by writing `axis_bend = false` in the same table.

**Why a second energy on the same observable.** The wall is a one-sided barrier
above a ceiling: below the ceiling its harmonic rests at zero curvature and
above it a quartic rises to 100 kT. That prices *excursions*, not *bending*, and
it cannot distinguish a smooth arc from a kink of the same mean rate. The
diagnosis it was measured against is that the coarse model's helices are 4x too
floppy AND deform locally rather than smoothly: forcing a uniform rigid-frame
arc costs ~8x more than the relaxed path on the same stack, so per-step shear
and telescoping is the cheap mode. A two-sided quadratic about the built
curvature prices both, at the same constant.

**Rest at built, not at zero.** pyFuRNAce draws straight helices, so on a
straight stack the two coincide (the built reading is 1.3e-3 deg/step, and the
term's energy there is exactly 0.0). Where they differ the design has drawn a
bend, and resting at zero would fight the input rather than price departures
from it — the same choice the twist term makes, and the reason the term is not a
duplicate of the wall's harmonic.

**Conditioning.** The observable's axis reverses where the duplex register
untwists, and a two-sided harmonic is the energy that meets that reversal. The
taper that makes the term differentiable there, and the stack cut that keeps a
window from spanning a junction, are both properties of the observable and are
documented under `solve/curvature.rs`. Neither moves the calibration below.

**Read at `per_step`, never `coherent`.** Elastic-rod energy is `sum_steps 0.5
(EI/h) kappa_step^2`. The coherent reduction spans six steps per reading over
overlapping windows, so summing it counts each step about six times and the
constant is no longer an `EI`. Coherent is also low-pass, and a local kink is
precisely what it averages away. The `curvature_scale` flag continues to govern
the wall alone.

### Calibration

`AXIS_BEND_LP_NM`, and it is a persistence length the term ADDS, not dsRNA's
whole 60 nm.

The measurement is a CONSTRAINED RELAXATION through
`ElasticModel::energy_gradient`: hold the end-to-end bend of a straight 44-bp
stack, relax every other coordinate, read `Lp_eff` off the energy as `E = kT Lp
theta^2 / (2 L)`. Two pieces of it are load-bearing:

- The axis is recovered as `model::helixfit::fit_segment` recovers it — Kabsch
  the five-parameter ideal duplex onto the pairs, take the rotation's third
  column. A midpoint-SVD window reads 24 deg of bend on a straight stack at 3 bp
  and 0.033 deg at 11 bp, against 0.0033 deg for the fitted axis.
- The relaxation is seeded from a uniform isometric arc at the target bend. The
  end-to-end bend is an UNSIGNED angle and so is not differentiable at zero: a
  walk started from a straight stack has no descent direction, and the same
  measurement started there lands 2.4x above the constrained minimum (35.4 nm
  against 14.4 nm). Any fixed or under-relaxed mode bounds the stiffness from
  above only.

Measured at the adopted `k_stack_scale`, 44 bp:

| axis_bend | +5 deg | +15 deg |
|---|---|---|
| off | 14.38 nm | 14.36 nm |
| on, `AXIS_BEND_LP_NM` 44.9 (first derivation) | 67.01 nm | 67.77 nm |
| on, `AXIS_BEND_LP_NM` 38.9 (shipped) | 60.36 nm | 60.31 nm |

The derivation is `60 - Lp_truss`, from energy terms adding at fixed deformation; the
first pass used a truss baseline of 15.1 nm (`60 - 15.1 = 44.9`), and the better-converged
baseline above gives 45.6. Either way the value over-delivers by about 12%, because the two contributions are not additive in
practice: the term suppresses the cheap local mode, so the truss delivers more
under it than it does alone. The shipped value is 15% below the derived one and
the measured total is what is asserted, at BOTH amplitudes —
`the_axis_bend_term_delivers_the_dsrna_persistence_length` holds 20%, and a
constant that hits the target at one amplitude and half of it at the other has
not worked.

Raising the truss instead does not reach 60 nm: `k_stack_scale` rescales the
rung and both diagonals but not `K_BACKBONE` (2631 pN/nm), which becomes
limiting, so 4x the truss stiffness buys about 1.8x the bending stiffness.

### Continuation stages

From `AXIS_BEND_RAMP_STAGES`. The same shape and the same three decades as
`curvature::CURV_RAMP_STAGES` and `cageramp::CAGE_RAMP_STAGES`: relax with the
harmonic softened by 1e-3, 1e-2 and 1e-1, each stage capped at
`AXIS_BEND_RAMP_STAGE_MAXITER` iterations, then restore `K_AXIS_BEND` in full
for the final relax, which is the one reported. The stages, their iteration
counts and their individual terminations print on the `axis bend ramp` lines, so
a stage that stops at the cap is visible rather than silent. The stiffness is
restored by copy from the assembled value, never divided back, and the term a
caller is handed back carries `K_AXIS_BEND` bit for bit — which is why the
calibration above is unchanged by the ramp's existence.

A continuation is not a tolerance: the gradient ratio is re-measured against the
built geometry under the FULL stiffness, the same denominator the flags-off arm
is judged on, so a ramped run cannot read as converged by having started its
final relax somewhere easier.

**What it buys.** The stages matter only for a structure that has to travel. On
the nine panel designs whose loops are pre-closed or close in place the
continuation costs 2.0-9.0 kiteration, moves the reported energy by -1.0% to
+0.6%, and leaves every acceptance number where it was. On the tenth, whose
loops have to move, it is the difference between a stall and a minimum: grad
ratio 1.35e-4 -> 3.86e-5 against a 6e-5 bar, energy 2.06e6 -> 1.12e5, hard
clashes 123 -> 70, and helical steps past the 1.016 nm deposit envelope 78 -> 0.
Its 3/7 travelled loops are unchanged, which is a different failure and is not
what a continuation reaches.

A stage that stops at the cap is normal and is not a failure of the
continuation: three of the ten designs cap at least one stage, and one caps all
three, while still reaching a minimum in the final relax. That is what the
per-stage termination on the report line is for.

## `rnatwine-core/src/solve/bendbalance.rs`

### Bend-imbalance restraint

Bend-imbalance restraint across a rigid kissing loop.

Restrains only the DIFFERENCE between the two flanking stems' angles to the
through-motif chord, leaving the helix's total bend free — a design whose
layout curves is not fought.

The signal is `s = u1·c + u2·c`, where `u1` and `u2` are the two stems'
directions at the seam and `c` is the chord between the two terminal pairs.
`u2` points outward the other way, so a symmetric bend gives `s = 0` and the
two terms cancel; an asymmetric one does not.

### NSTEP

From `pub const NSTEP: usize = 4;`.

Base-pair steps inward from a stem's terminal pair used to define that stem's
direction at the seam.

A stem shorter than this is skipped rather than measured: a direction from a
too-short stem is noise.

### bend_sites

From `pub fn bend_sites(`.

Per KL, the two `(terminal pair, inward pair)` anchor pairs flanking the motif.

A KL whose flanking stem is shorter than `nstep` is omitted: a direction from
a too-short stem is noise, and omitting is honest where guessing is not.

### let mut i = start as i64 - 1;

From `let mut i = start as i64 - 1;`.

Walk outward (decreasing index) for the first nucleotide that is
both paired and inside a segment. Index 0 terminates the walk but
is still tested.

### let mut seg = segments[si].clone();

From `let mut seg = segments[si].clone();`.

Order the segment's pairs by closeness to the seam, using the closer
of each pair's two members, then take the `nstep`-th as the inward
anchor.

### signal

From `fn signal(&self, pos: &Positions, site: &BendSite) -> Option<Signal>`.

The signed imbalance `s = u1·c + u2·c` and its intermediates.

Returns `None` when any of the three vectors is shorter than 1e-9
(degenerate geometry).

### imbalances

From `pub fn imbalances(&self, pos: &Positions) -> Vec<(String, f64)>`.

Per-KL signed imbalance, for reporting.

A degenerate site reports `NaN`, not zero, which would read as
"perfectly balanced".

### energy_gradient

From `pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>)`.

Energy and gradient.

Each midpoint receives half the vector derivative, since a midpoint is
the average of two nucleotides and `d(midpoint)/d(member) = 1/2`.

### tests

From `mod tests`.

The long bond at the KL-stem seam is caused by `kl_release_flank` plus the
linker rest length, not by this bend term, and must not be "fixed" here.
See `solve::kllinker`.

### bent_site

From `fn bent_site(tilt1_deg: f64, tilt2_deg: f64) -> (Positions, Vec<BendSite>)`.

A KL flanked by two stems, each long enough to give a direction, with a
controllable bend angle on each side.

Layout along z: stem 1 (indices 0..12 as 6 pairs), the KL, stem 2
(indices 12..24). Each stem's pairs are laid out along its own direction so
the two seam directions can be tilted independently.

### let t0 = BendBalanceTerm::new(Vec::new(), K_BEND_BALANCE, BE

From `let t0 = BendBalanceTerm::new(Vec::new(), K_BEND_BALANCE, BEND_TARGET);`.

The distinguishing property: bend BOTH stems the same way by the same
amount — a large total bend, perfectly balanced — and the term must not
object. A term that restrained total bend would fight designed curvature.

---

## `rnatwine-core/src/solve/capsule.rs`

### Capsule steric exclusion overview

Volumetric exclusion between helices, modelled as chains of capsules
(cylinders with hemispherical caps) along each helix centreline. The energy is
`0.5 k (R - d)^2` in the segment-to-segment distance `d`, so it is monotone
in separation.

This is the only steric term in the adopted solved energy; the point-repulsion
contact term attaches to the `BendableModel` `build_solve_model` returns, not to
the plain relaxed model. Point repulsion is non-monotone in separation and can
reach zero cost when helices interpenetrate, so it cannot prevent that by itself.

`uncovered_runs` finds backbone not covered by any helix capsule.
`segments_with_closable_loops` gives a kissing loop a pseudo-segment so a
travelling clasp carries volume, and `add_strand_capsules` covers everything
else at the single-strand radius.

### Centreline smoothing operator

From `pub fn smoothing_matrix(n: usize, window: usize) -> Vec<WRow>`.

Moving-average operator with edge clamping, as sparse rows.

The window is forced odd (`n` if `n` is odd, else `n - 1`, capped at `window`) so
the average is centred; indices are clamped to `[0, n-1]`, so an edge node
averages the boundary value multiple times. This clamping is deliberate — it
keeps the centreline from bending outward at the ends — including the
repeated-index accumulation: a clamped index hit twice gets twice the weight.

### Caged-motif envelopes

A caged motif is not a helix, so `build_capsules` lays nothing along it and it is
covered only by the free-strand capsules `add_strand_capsules` puts over whatever
no helix reached. Those capsules inherit the COAXIAL CHAIN of the flanking helix
they emerge from, and a shared chain drops the pair — so a caged motif could not
exclude the very helices it is attached to. Measured on the one panel design with
a caged motif: 27 of its 41 caged nucleotides had only a free-strand capsule, and
47 motif-to-helix capsule pairs were dropped as same-chain, among them the pair
carrying that design's closest contact.

`motif_capsule` gives each caged motif its own capsule chain in a group of its
own, above every coaxial-chain id and every per-segment fallback id. It therefore
excludes volume against everything except itself — the cage already declares every
distance inside it, and two authorities on one distance is the failure this avoids
— while `MIN_NT_SEPARATION` still lets the immediate covalent flank touch. Coverage
is unchanged: the same nucleotides, in the same number of capsules. What changes is
the radius, the tag and the group.

The radius is not chosen. `motif_radius_nm` returns half the closest approach
between two of the motif's own DECLARED sites that are not covalent neighbours: the
largest radius at which a capsule chain on those sites is free of self-overlap, so
the envelope the model excludes with is exactly the one the motif asserts for
itself. A motif that declares fewer than two non-adjacent sites gets no envelope
rather than a guessed one. On the panel this comes out at 0.2341 nm, which is BELOW
the 0.30 nm free-strand radius those nucleotides already carried — the per-pair
exclusion is very slightly weaker, and the whole of the new force is the grouping
fix.

Shipped OFF. At the relaxed geometry of the arm that reads zero hard clashes, the
envelope prices 2108 pN*nm — helices standing inside a motif that no metric was
watching, which is the term working. But it has no stiffness continuation, and the
solve cannot relieve that from the built geometry: switching it on moves that
design's final relax from 246 iterations at a 2.87e-5 gradient ratio to 64 at
3.56e-4, and with `motif_boundary_brace` also on to 4 at 1.24e-2. A `k_rep`
continuation of the kind `cageramp` and the axis-bend ramp already run is what
would change the decision.

### Capsule pair eligibility rules

From `pub fn eligible_pairs(`.

Capsule pairs allowed to interact. The one eligibility rule, used by every
rebuild.

Three tests, not one:

1. different helix,
2. no shared nucleotides,
3. more than `MIN_NT_SEPARATION` nucleotides apart along the backbone.

All three must be applied: a rebuild that only checks helix identity pairs each
strand capsule with the helix it is covalently attached to, destroying loop
register and leaving capsule energy stuck at a minimum from an unresolvable torque.

`groups` additionally drops pairs within one coaxial chain. A capsule with an
empty group is kept against everything: an unknown group must not silently
disable exclusion.

### Uncovered backbone runs

From `pub fn uncovered_runs(data: &CapsuleData, n_nt: usize) -> Vec<Vec<usize>>`.

Consecutive runs of nucleotides that no capsule covers.

Two causes:

- **in no segment**: unpaired backbone (linkers, bulges, loop-outs) the
  dot-bracket never pairs. `segments_with_closable_loops` rescues KL loops
  specifically; this covers everything else.
- **in a segment shorter than `min_bp`**: short stacks and dovetails, dropped by
  `build_capsules` because a short stack has no reliable centreline. They
  still occupy space.

### Strand capsules

From `pub fn add_strand_capsules(`.

Append single-strand capsules over `runs`.

A strand capsule's nodes are nucleotide positions (weight 1 on one nucleotide),
not smoothed base-pair midpoints — there is no duplex to take a centreline
through. That keeps `W` exact and the gradient unchanged in form.

A run of a single nucleotide still gets a capsule, degenerate in length (both
endpoints the same node); `seg_seg` handles a zero-length segment as a point,
so a lone bulged nucleotide carries exclusion volume rather than being skipped.

Each run gets its own synthetic helix index, so strand capsules on different
runs are eligible against one another.

### Segment-segment closest approach

From `pub fn seg_seg(p1: Vec3, q1: Vec3, p2: Vec3, q2: Vec3) -> (f64, f64, f64, Vec3)`.

Closest approach between two segments: `(distance, s, t, delta)`.

`s` and `t` are the clamped parameters along `P1 -> Q1` and `P2 -> Q2`; `delta`
is the vector between the two closest points, pointing from segment 1 to
segment 2.

The three-step clamp (solve for `s`, clamp; recompute `t`, clamp; recompute `s`,
clamp) is Ericson's routine; its order determines which endpoint wins on a
degenerate configuration, and a different order gives a different (still valid)
closest pair with a different gradient.

### Capsule energy and gradient

From `pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64`.

Energy, writing the gradient into a zeroed `3N` buffer.

The envelope theorem applies: `s` and `t` are optimal (or clamped at a boundary),
so only the explicit dependence through the four endpoints contributes — there is
no `ds/dx` term. The node gradient is mapped back to nucleotides by `W^T`, which
makes the smoothed centreline differentiable end to end.

Pairs are prefiltered by a midpoint distance bound before the exact `d < rest`
test; the bound is exact, not an approximation, so it changes performance and
not the result.

### Kissing-loop pseudo-segments

From `pub fn segments_with_closable_loops(`.

`case.segments` plus one pseudo-segment per kissing loop, so a **travelling**
clasp carries exclusion volume.

A kissing loop's nucleotides are unpaired in the input dot-bracket, so they
belong to no segment and get no capsule unless added here. Lowering `min_bp`
does not help: these nucleotides are absent from `segments` at any threshold
because they are unpaired rather than in a short stack.

Pseudo-segments shorter than `min_bp` are still dropped by `build_capsules`,
so a 6-bp loop needs `min_bp <= 6` to be covered; that is the shipped default.

### Capsule coaxial groups

From `pub fn capsule_groups(`.

Which coaxial chain each capsule belongs to. One entry per capsule; may be empty.

A pair is eligible whenever two capsules sit on different helices, so two
helices stacked end to end in one coaxial chain must be grouped together or
they repel each other at the coaxial junction, where the two stacks nearly touch.

A **strand** capsule's group is its *parent* chain — the chain of the nearest
covalently adjacent helix — because a linker emerging from a helix lies against
that helix by construction.

`chains` is the coaxial-chain enumeration (`solve::coaxstack::coax_chains`);
a segment in no chain becomes its own group so it still repels everything else.

### STRAND_PARENT_WINDOW

From `pub const STRAND_PARENT_WINDOW: usize = 12;`.

Nucleotides a strand-capsule parent search will walk before giving up.

A linker emerging from a helix lies against that helix by construction, so it
must inherit that helix's coaxial chain.

### NT_PER_STRAND_CAPSULE

From `pub const NT_PER_STRAND_CAPSULE: usize = 2;`.

Nucleotides per single-strand capsule.

A lone strand is flexible, so a capsule spanning many nucleotides would cut
corners through space the strand does not occupy; 2 keeps each capsule to one
backbone step.

### HELIX_RADIUS_NM

From `pub const HELIX_RADIUS_NM: f64 = 1.00;`.

Helix capsule radius, nm — the geometric A-form half-width.

Must not be tuned to experimental packing distances: matured structures have
attractive ribose-zipper packing this model lacks, so fitting to them would
compensate for a missing attraction with a wrong exclusion.

### BP_PER_CAPSULE

From `pub const BP_PER_CAPSULE: usize = 4;`.

Base pairs per capsule along a helix.

Short enough that a bent helix is tracked well by straight segments, long
enough to keep the pair count down.

### TURN_BP

From `pub const TURN_BP: usize = 11;`.

Smoothing window for centreline extraction, bp.

One helical turn, which cancels the base-pair-midpoint spiral that makes short-stem
axis fits unreliable.

### K_CYL

From `pub const K_CYL: f64 = 6000.0;`.

Capsule stiffness, pN/nm.

Matched to `K_REP_DEFAULT` so a volume overlap and a point clash are priced
comparably.

### MIN_NT_SEPARATION

From `pub const MIN_NT_SEPARATION: usize = 6;`.

Minimum backbone separation, in nucleotides, for two capsules to interact.

Capsules on helices connected along the strand path are skipped: coaxial
neighbours are supposed to touch end to end.

### WRow

From `pub type WRow = Vec<(usize, f64)>;`.

A sparse row of the centreline map `W`: `(nucleotide, weight)` pairs.

Each capsule node draws on one helical turn of base pairs out of every
nucleotide in the design, so the map is kept sparse throughout; no dense
intermediate is built.

### build_capsules

From `pub fn build_capsules(`.

Build the capsule chain for every helix, plus the linear map that makes it.

Each node is a smoothed base-pair midpoint; capsules join consecutive sampled
nodes. Stacks shorter than `min_bp` are skipped — a short stack has no reliable
centreline.

### let sm = smoothing_matrix(n_bp, turn_bp);

From `let sm = smoothing_matrix(n_bp, turn_bp);`.

C = smoothing @ Mid, where Mid[k] puts 0.5 on each of pair k's two
nucleotides. Composed sparsely: row k of C is the smoothing weights
spread over the midpoint weights.

### min_nt_gap

From `fn min_nt_gap(a: &[usize], b: &[usize]) -> usize`.

Minimum `|x - y|` over two sorted index lists.

A merge walk over the sorted lists, `O(n + m)`, since this runs over every
capsule pair.

### pairs_excluding_groups

From `pub fn pairs_excluding_groups(`.

Eligible pairs, additionally dropping any pair whose capsules share a group.

Delegates to `eligible_pairs` so all three eligibility tests are always
applied together; re-deriving them independently risks silently dropping one.

### new

From `pub fn new(`.

Build the term.

`groups` is the coaxial-chain assignment from `capsule_groups`; pass `None`
to skip same-chain exclusion. A grouping failure must not silently disable
exclusion — the fallback of keeping every pair is the caller's responsibility.

### let sum_radii: Vec<f64> = me

From `let sum_radii: Vec<f64> = me`.

Per-pair rest distance is normally 2r, but floored at the built separation
wherever the design is already tighter, so the term does not fight existing
packing: a pair that starts closer than 2r is penalised only if it closes further.

### out.push(kp.clone());

From `out.push(kp.clone());`.

Pairs as given are already rung 0..n-1 of the interface, so consecutive
entries are consecutive base-pair steps, matching what `build_capsules`
assumes of a segment.

### let mut par = BTreeSet::new();

From `let mut par = BTreeSet::new();`.

Strand capsule: inherit the parent chain by covalent adjacency. The
search widens one nucleotide at a time and stops at the first
distance that finds ANY segment, so a linker between two helices can
inherit both.

### two_duplexes

From `fn two_duplexes(n_bp: usize, sep: f64) -> (Positions, Vec<Vec<(usize, usize)>>)`.

Two parallel ideal duplexes, axes `sep` nm apart along x.

At `sep = 1.2` the backbone spirals interdigitate, where point repulsion
goes to zero and volumetric exclusion must not.

### for n in [1usize, 4, 11, 12, 30]

From `for n in [1usize, 4, 11, 12, 30]`.

Each row sums to 1 (it is an average), the window is capped at an odd
value <= n, and edge rows clamp, so the first row's weight on index 0 is
larger than 1/span.

### let mut last = -1.0;

From `let mut last = -1.0;`.

The module docs' central claim, as a test. Point repulsion costs 78.8 kT
at 1.8 nm and 0.0 at 1.2 nm; this term must be MONOTONE — closer is
always costlier, with no window where two helices pass through freely.

### let (e, _) = term(&pos, &segs, false).energy_gradient(&pos);

From `let (e, _) = term(&pos, &segs, false).energy_gradient(&pos);`.

No designed floor here: the floor exists to accept a design's own
packing, and this built geometry is the geometry under test, so
flooring would zero every energy by construction.

### for (name, got, want) in [("h=1e-5", r5, 9.6233e-1), ("h=1e-

From `for (name, got, want) in [("h=1e-5", r5, 9.6233e-1), ("h=1e-7", r7, 3.4759e-6)]`.

The clamp-crossing and cancellation ends, held to 10%: these are
dominated by real structure (clamp geometry, energy magnitude), not by
rounding.

---

## `rnatwine-core/src/solve/chirality.rs`

### Chirality term (kissing-loop handedness)

Kissing-loop handedness, as a harmonic restraint on the signed tetrahedron
volume of each base-pair step. A formed KL has one handedness; a reflected
step has the same bond lengths and angles but the opposite volume sign, so a
distance-and-angle network alone cannot tell them apart.

This term is attached to the `BendableModel` returned by
`pipeline.build_solve_model`, not to the model that the plain relaxation
route solves, so it is never summed into the solved energy. Reference dumps
label it `chirality_bendable_only` for this reason.

#### Invariants

1. **"Closed" is decided by geometry, never by an annotation.**
   `ChiralityTerm::for_loops` takes an explicit `is_open` predicate rather
   than reading one, so a caller cannot supply an annotation-derived answer.
2. **The sign check is an error, not a warning.** If more than half the built
   steps sit at the opposite sign to their reference, construction fails with
   `crate::Error` — a formed KL has one handedness, so a majority sign
   disagreement means the reference came from the wrong loop.

### Chirality index groups

From `pub fn step_quads(kl: &[(usize, usize)]) -> Vec<[usize; 4]>`.

The 4-point index groups, one per base-pair step of a KL.

Row `k` is `[i_k, j_k, i_{k+1}, j_{k+1}]`, matching the tetrahedron whose
signed volume encodes that step's handedness.

`kl` must be the antiparallel pair list (`fwd[0]` with `rev[-1]`). A parallel
pairing gives four points in a different cyclic order and therefore the
opposite sign on every step, and fails silently since the volumes stay
self-consistent.

### K_CHIRALITY

From `pub const K_CHIRALITY: f64 = 550.0;`.

Stiffness on the signed step volume, pN/nm^5.

`V` is a volume, so this constant is pN/nm^5. Do not read its magnitude by
analogy with a stretch constant, and do not transfer it to a KL of different
geometry without re-running `ChiralityTerm::flip_energy` — the cost scales
as `V^2`.

### signed_volumes

From `pub fn signed_volumes(pos: &Positions, quads: &[[usize; 4]]) -> Vec<f64>`.

Signed tetrahedron volume (nm^3, times 6) for each quad.

Computes `u . (v x w)`, the scalar triple product — six times the
tetrahedron volume. `K_CHIRALITY` is calibrated against this scaled value,
so the factor of 6 must not be "corrected" here.

### accumulate

From `pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64`.

Energy, writing the gradient into a zeroed `3N` buffer.
Energy, writing the gradient into a zeroed `3N` buffer.

The gradient is analytic and exact: for `V = u . (v x w)` with
`u = b - a` etc., `dV/db = v x w`, `dV/dc = w x u`, `dV/dd = u x v`, and
`dV/da` is minus their sum.

### for_loops

From `pub fn for_loops(`.

Build a term covering every KL, open and closed alike, with `v_ref` taken
from a formed loop.

`is_open` is a caller-supplied predicate over geometry, not an annotation
lookup — pass geometry openness (the max rung gap, not the mean).
`reference` names the loop and positions explicitly when supplied; when
`None`, the first geometrically-closed loop of this design is used.

#### Errors

- no geometrically-formed loop to take a reference from;
- the reference has the opposite handedness to more than half the built
  steps.

### let n = q.len().min(v_src.len());

From `let n = q.len().min(v_src.len());`.

Both are truncated to the shorter length, so a KL longer than the
reference is only partly restrained and a shorter one truncates the
reference.

### let n = sorted.len();

From `let n = sorted.len();`.

The median averages the two central values on an even count; this
value is only a diagnostic in the error message, but a wrong number
there sends the next reader to the wrong loop.

### let (pos, pairs) = kl(1.0);

From `let (pos, pairs) = kl(1.0);`.

A reference of the wrong handedness must be refused, not warned about:
a formed KL has one handedness, so a majority sign disagreement means
the reference came from an open or mis-registered loop. Downgrading
this check to a warning would let that failure through silently.

### let two = vec![pairs.clone(), pairs.clone()];

From `let two = vec![pairs.clone(), pairs.clone()];`.

An open loop is still restrained when some other loop is closed — the
term covers every KL, open and closed alike, which is how an open one
gets pulled toward the right handedness.

---

## `rnatwine-core/src/solve/coaxstack.rs`

### Clasp bridge detection in coaxial stacking

From `pub fn kl_bridges(`.

KLs that bridge two otherwise-separate coaxial runs.

A clasp KL is a real chain link: it stacks the two halves it holds together,
so without it a clasped bundle is enumerated as two chains instead of one.

This is a bridge test, not "add every KL": a loop already sitting inside a
coax run needs no extra link, and adding one would close a triangle and push
its segment to degree 3.

### MAX_UNPAIRED_GAP

From `pub const MAX_UNPAIRED_GAP: usize = 3;`.

Unpaired nucleotides a walk may pass through and still call the two flanking
helices stacked.

A stem->KL junction carries 2; a hairpin turn carries 4 but returns to the SAME
segment and is rejected on that basis rather than by this cap.

### HINGE_KL_ADJACENT_NT

From `pub const HINGE_KL_ADJACENT_NT: usize = 2;`.

An unpaired run between two different helices is a MOTIF JUNCTION (walked
through) if it is ADJACENT to a KL's declared fwd/rev range, else it is a HINGE
(breaks the chain). Both are 2 nt long, so `MAX_UNPAIRED_GAP` alone cannot
distinguish them — PK adjacency must.

### coax_links

From `pub fn coax_links(`.

`(seg_i, seg_j)` for helices that stack end to end along the strand.

Python: `coax_links`. `drop_branches` removes a bKL's projecting hairpin from
a KL segment that would otherwise sit at degree 3.

### let mut keep = raw;

From `let mut keep = raw;`.

ITERATE: dropping a branch edge can leave the OTHER end of that same branch
still over degree 2, because the projecting hairpin attaches to a stem as
well as to the KL segment. Each pass removes the worst-scoring edge at every
offending node and recomputes.

### coax_chains

From `pub fn coax_chains(`.

Coaxial chains as lists of segment indices, largest first, plus the segments
that stack with nothing.

`kl_join` adds clasp KLs as chain links; without it a clasped bundle is
counted twice.

### unformed_bridges

From `pub fn unformed_bridges(`.

Chain links contributed by a clasp that is open at built geometry.

`kl_bridges` reports topology: which helices the design intends to stack.
A term taking rest lengths from built geometry across such a link does not
hold the chain straight, it holds the clasp open.

---

## `rnatwine-core/src/solve/contact.rs`

### Contact/steric repulsion term

Point steric repulsion over a maintained Verlet list.

#### Not part of the solved energy

`ContactTerm` does **not** implement `crate::solve::term::Term`, and
`crate::solve::elastic::OptionalTerms` has no `contact` slot: it cannot be
attached to the solved `ElasticModel` energy. It remains public and
functional via `ContactTerm::energy_gradient` for diagnostics or a future
bendable route.

The `ElasticModel` inline `contact_gap` / `k_rep` path is a separate
mechanism inside `energy_gradient` (dormant when `contact_gap = None`).

#### Two functional forms

`Mode::Quadratic` is `0.5*k*(gap-d)^2`: bounded, so total overlap has a
finite cost and no finite `k` makes overlap infeasible — it only makes it
expensive.

`Mode::Softcore` is `eps*((sigma/d)^n - 1)`, which diverges as `d -> 0` so
overlap becomes unreachable rather than merely costly. `n = 2` rather than a
Lennard-Jones-like 6, chosen because a higher power produces forces steep
enough near the floor to abort the L-BFGS-B line search.

### Designed-contact exclusion set

From `pub fn designed_contacts(`.

Close pairs present in the as-built structure, as an exclusion set.

The built geometry contains designed contact bands; excluding
`[floor_nm, tol_nm]` captures them while pairs below `floor_nm` are never
excluded — see `DESIGNED_FLOOR_NM`.

Returns `(i, j)` with `i < j`.

### Designed-contact onset pairs

From `pub fn designed_onsets(`.

Designed close pairs with each one's own built separation as its onset.

`designed_contacts` treats each pair as a permanent exemption, which lets
a pair excluded at its built separation later be driven arbitrarily closer
and never pay anything. Returning `(pair, onset)` instead lets the term
treat a designed contact as a floor: zero energy at the separation the
designer chose, rising only if the pair is squeezed tighter than that.

### Exclusion-set assembly from model

From `pub fn for_model(`.

Assemble the exclusion set from a model and its built geometry.

In `DesignedMode::Floor` only pairs not already structurally excluded
get a floor: `model.exclusions()` holds bonded neighbours, base-paired
partners and the duplex neighbourhood, which are close by construction
rather than by design, and a floor on them would fight the bonded terms.

### Contact energy/gradient invariants

From `pub fn energy_gradient(&mut self, pos: &Positions) -> (f64, Vec<f64>)`.

Repulsion energy and its analytic gradient.

Flat `3N` gradient, zeroed here rather than by a caller since this is
not a `crate::solve::term::Term` and has no accumulation contract to
honour.

Every return path goes through the designed-contact floor: the floor
governs pairs between `gap` and their own larger built separation,
where the main term contributes nothing and returns early. The floor
must be applied on every path, not only the final return, or those
pairs go unpenalised until they fall below the global gap.

### ContactTerm

From `pub struct ContactTerm`.

Soft steric repulsion over a maintained neighbour list.

Deliberately does not implement `crate::solve::term::Term` — see the
module docs. It cannot be attached to an `ElasticModel`.

The term is stateful: it caches a neighbour list and the positions it was
built at. That state is a pure optimisation — `Self::energy_gradient`
returns the same value whatever the cache contains, which
`Self::verify_cache` checks.

### if dd <= 1e-12

From `if dd <= 1e-12`.

Exactly coincident nucleotides must not be dropped: under a
divergent potential that would score the worst configuration
(perfect superposition) as free. Nudge onto an arbitrary but
definite axis so they carry the floor penalty and a pushing force.

### floor_energy

From `fn floor_energy(&self, pos: &Positions) -> (f64, Vec<f64>)`.

Quadratic penalty for a designed pair squeezed below its built
separation.

Always quadratic, even when the main term is softcore: these pairs
start exactly at their onset, where a divergent form would be poorly
scaled.

### verify_cache

From `pub fn verify_cache(&mut self, pos: &Positions, tol: f64) -> bool`.

Does the cached list give the same answer as a fresh one?

The Verlet guarantee is only as good as the skin logic; this checks
that the optimisation is not silently dropping contacts.

### assert!(

From `assert!(`.

SIGN CONVENTION: this is dE/dx, not the force. Vertex 1 sits at +x and
must be pushed further +x, so its gradient is negative (descent moves
against the gradient). Getting this backwards inverts the term into an
attraction.

### let mut t = bare(CONTACT_GAP_NM);

From `let mut t = bare(CONTACT_GAP_NM);`.

Total overlap costs 0.5*k*gap^2 = 4.41 pN.nm = 1.03 kT at k = 50, while a
5 deg/bp bend of an 11-bp stack costs 4.4 kT: a clash is cheaper than a
bend and the solver rationally interpenetrates.

### let mut t = bare(CONTACT_GAP_NM); (2)

From `let mut t = bare(CONTACT_GAP_NM);`.

The case an exclusion misses: a pair between `gap` and its built
separation. At 0.459 nm with a 0.5095 nm onset the main term
contributes nothing (0.459 > gap = 0.42), so only the floor can charge it.

---

## `rnatwine-core/src/solve/crossover.rs`

### Crossover angle restraint

A saturating three-point angle restraint at every crossover, pulling each
toward the natural out-of-plane angle a free crossover prefers.

#### The one term that is NOT zero at the built geometry

Every other term in the adopted set rests at the input geometry and therefore
contributes nothing there. This one does not: an RNA origami forces its
crossovers parallel, so the folded state is strained, and representing that
stored tension is the entire point.

Resting this term at the built angle would delete the only term that knows
the input is strained.

#### Two instances, one type

`CrossoverAngle` is instantiated twice on the adopted path:

1. as the **crossover** term, over junctions classified `crossover` by
   `crate::solve::junction::find_junctions`, with the flat-bottom band on;
2. as the **kl_coax** term via `kl_coaxial_term`, over `stemA | KL | stemB`
   triples, with no band and a rest angle measured from the design's own
   formed loops.

The second is not a separate physics — it is the same restraint applied to a
different triple set.

### Crossover rejection criterion

From `pub fn find_crossover_angles(`.

Locate crossovers and build the three centroid groups for each.

Returns `(accepted, rejected)`.

#### The antiparallel test, and why it rejects rather than clamps

A crossover joins two stacks running roughly antiparallel along the lattice, so
the three-point angle `far_a - junction - far_b` should be near 180 deg (forced
parallel) and never far below it. A large built bend is not the crossover
bending: it means the two centroid arms point the same way, so the angle opens
on the other side of the junction and the construction is invalid. Restraining
that quantity would restrain something other than what the name says, so it is
rejected.

### Crossover saturation form

From `pub struct CrossoverAngle`.

Saturating three-point angle restraint.

`rest` is the restrained three-point angle in radians (`pi - rest_bend`), so a
rest *bend* of 24.1 deg means a rest angle of 155.9 deg.

#### The saturation, and why it is not a plain harmonic

`E = cap * (1 - exp(-x))` with `x = 0.5 k d^2 / cap`. For small `d` this is
`0.5 k d^2` — an ordinary harmonic — and it saturates smoothly at `cap` for
large `d`. An unbounded harmonic would invent strain no real stack could
store; the cap is set at a stacking free energy (3.4 kcal/mol) because that is
what a crossover can actually give up.

The gradient inherits `exp(-x)`, so a fully saturated crossover exerts almost
**no** force.

#### The cap is per instance, and optional

`cap: Option<f64>`. `None` is the pure quadratic the saturating form is an
exponential softening of: `E = 0.5 k d^2` outside the band, with a restoring
torque that grows with the deviation. The band and `CROSSOVER_K_BAND` are
untouched by the choice, and inside the band the term is still exactly free
either way.

`crossover_uncapped` (ON by default, adopted as a pair with `axis_bend`)
selects it for the CROSSOVER instance
only. The two instances are kept apart by construction rather than by a branch:
`pipeline::build_solve_model` passes `Some(KL_COAX_CAP_KCAL)` at the
`kl_coaxial_term` call site and reads the flag only at the `CrossoverAngle::new`
site, so the KL coaxial instance cannot see it. Nothing in
`CrossoverAngle` consults a flag.

The reason to want it: past the cap the angle term has no restoring torque at
all, while the crossover DISTANCE edge remains an uncapped quadratic. The model
therefore cannot twist a crossover in preference to straining it — the cheaper
route is closed by the cap and the expensive one is the only one with a
gradient. Measured on a 74-degree crossover fixture, just inside
`MAX_BUILT_BEND_DEG`, the capped instance reads E 22.47 pN*nm with
`|g|_inf` 1.17 against the uncapped instance's E 71.27 with `|g|_inf` 23.97: 20x
the restoring force where the cap has saturated.

### Flat-bottom band performance

From `pub band: Option<(f64, f64)>,`.

Flat-bottom band in **bend** radians, `(lo, hi)`, when active.

Inside the band the energy is exactly zero and so is the gradient.

**Measured worse than the single-angle form** on the one criterion tied to
experiment, which is worth knowing before treating the band as an
improvement: over 17 designs and 94 crossovers scored against the
experimental band 9.2-26.7 deg, the single angle at 24.1 deg (k=409) hit
64/94 (68%) while the flat band (k=1235) hit only 39/94 (41%). The flat
bottom has zero gradient inside the band, so it only pushes crossovers to
the nearest *edge*, and with the saturation cap far-outside crossovers feel
almost no force — edge-parked crossovers then get pushed back out by the
lattice. Clash and planarity do not separate the two forms, so the band
criterion is the only discriminator and it favours the single angle.

The band's premise (theta is per-site, 84% of variance between sites) is
still correct, but acting on it needs per-crossover rest angles, which is
unsolved. **The adopted path runs with the band ON**, which is the reproduced
behaviour.

### KL coaxial triple construction

From `pub fn kl_coaxial_records(`.

Build `stemA | KL | stemB` triples, one per kissing loop.

Returns `(records, info)`.

#### The physics

When a KL forms, the KL-KL interface and both flanking helices become
essentially **one unit**, so the phase at the interface has to match and any
offset must be averaged out over the helix length by over/under-twisting rather
than by kinking at the bulge.

#### The rest angle is MEASURED, not assumed

It is the median built angle over the design's already-formed loops. A nominal
180 deg would fight whatever alignment the exporter's own formed loops have.
Taking it from a formed loop in the same design makes the term add ~0 energy
where the input is already correct, and drives an open loop toward the
alignment its formed siblings have.

#### Anchoring is per NUCLEOTIDE, not per base-pair midpoint

For an **open** loop the two halves are far apart, so the pair midpoint lands
in empty space and no bulge is within tolerance of it. A midpoint-anchored
search would silently skip exactly the loop that needs to close, making the
term a no-op on the case that matters most.

`bulge_pairs` are the trans-WC non-canonical pairs from
`model::kissing_loop::bulge_pairs`, passed in because that module belongs to the
KL track.

### Crossover test fixture geometry

From `pub(super) fn crossover_pair(`.

Two side-by-side stacks joined at one end — the geometry of a real
lattice crossover.

A crossover is two stacks one helix diameter apart (~2.3 nm) whose
*proximal* ends are sequence-adjacent while their distal ends run away
in opposite directions, so the three-point angle `far_a - junction - far_b`
sits near 180 deg when the lattice forces the two helices parallel. Two
arms radiating from a shared point instead builds a coaxial junction,
not a crossover, and `find_junctions` classifies it accordingly.

Stack A runs from `z = 0` down to `z = -L` at `x = 0`; stack B runs from
`z = 0` up to `z = +L` at `x = sep`, tilted by `bend_deg` so the arms are
`180 - bend_deg` apart. Indices interleave the two stacks' proximal ends so
they are sequence-adjacent.

### Collinear-fixture parity residual

From `const PY_COLLINEAR_AT_REST: f64 = 1.234_971_826_762_354_5e-9;`.

NOT zero, and the residual is a PARITY VALUE. The fixture is exactly
collinear, and the cosine is clamped to `1 - 1e-12` rather than 1 to keep
the `1/sin` gradient factor finite (see `accumulate`). So even at rest the
term reads an angle of `acos(-1 + 1e-12)` instead of pi, off by
-1.4141979196580223e-6 rad, and pays `0.5 k d^2` on it.

The expected value is 1.2349718267623545e-09 (hex 0x1.53776aa2a1b5dp-30).
Two mechanisms compose to make it that, and asserting it pins both:

  1. The CLAMP. `d = acos(-1 + 1e-12) - pi = -1.4141979196580223e-6`,
     not 0. Clamping at exactly 1.0 would give E = 0 here and NaN in
     the gradient.
  2. `1 - exp(-x)` CANCELLATION. `x = 0.5 k d^2 / cap = 5.228e-11`, so
     `exp(-x) = 0.999999999947...` and the subtraction keeps only ~6
     significant digits. The closed form `0.5 k d^2` gives
     1.2349726793084357e-9 — different in the 7th digit. Both codebases
     land on the same value because they do the same arithmetic in the
     same order, which is the point of asserting the term's output
     rather than a closed form.

### N_REF_BP

From `pub const N_REF_BP: usize = 6;`.

Base pairs at each end used to define a centroid.

One helical turn is 11 bp; 6 averages out most of the base-pair-midpoint spiral
(the artefact that makes short-stem axis fits unreliable) while still leaving a
usable lever arm on a 13-bp stem.

### MIN_STACK_BP

From `pub const MIN_STACK_BP: usize = 8;`.

Skip stacks shorter than this.

Below ~8 bp a centroid pair does not define a direction well enough to restrain
an angle to a few degrees.

### MAX_BUILT_BEND_DEG

From `pub const MAX_BUILT_BEND_DEG: f64 = 75.0;`.

Maximum built bend, degrees, before a crossover triple is rejected as invalid.

Generous on purpose: forced-parallel crossovers bend only a few degrees, and
even the loosest genuine ones stay well under this.

### NATURAL_BEND_LO_DEG

From `pub const NATURAL_BEND_LO_DEG: f64 = 8.2;`.

Lower edge of the flat-bottom band, degrees of bend away from collinear.

Band is the 10th-90th percentile bend over sheet/bundle RNA crossovers.
**Must not include PX/aptamer tiles** — a different motif, non-parallel.

### KL_COAX_CAP_KCAL

From `pub const KL_COAX_CAP_KCAL: f64 = 3.4;`.

Saturation cap for the KL coaxial term, kcal/mol.

Same reasoning as the crossover term: an unbounded harmonic invents strain no
real stack could store.

### reason: format!(

From `reason: format!(`.

Python's "%.0f" rounds half to even; Rust's "{:.0}" rounds half
away from zero. The strings can differ only on an exact .5, and
the field is diagnostic.

### accumulate

From `pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64`.

Energy, writing the gradient into a zeroed `3N` buffer.

The gradient distributes each centroid's force evenly over that centroid's
nucleotides — the derivative of the mean, not a per-nucleotide weighting.

### let c = dot(uh, vh).clamp(-1.0 + 1e-12, 1.0 - 1e-12);

From `let c = dot(uh, vh).clamp(-1.0 + 1e-12, 1.0 - 1e-12);`.

Clamped to +/-(1 - 1e-12), NOT to +/-1: at exactly +/-1 the `1/sin`
factor in the gradient is singular. Clamping to 1.0 would give a
NaN gradient on a perfectly collinear triple.

### let stem_run = |c: usize| -> Option<Vec<(usize, usize)>>

From `let stem_run = |c: usize| -> Option<Vec<(usize, usize)>>`.

`n_stem` base pairs walking away from bulge nucleotide `c`, on c's OWN
strand. Tries -1 then +1 and takes the first direction yielding at least
3 paired steps.

### median

From `fn median(v: &[f64]) -> Option<f64>`.

Median, matching `numpy.median`: the mean of the two central values on an even
count. `None` for an empty slice (numpy returns NaN with a warning; the caller
here must skip instead).

### kl_coaxial_term

From `pub fn kl_coaxial_term(`.

`CrossoverAngle` configured as a KL coaxial-alignment restraint.

Returns `(term, info)`; `term` is `None` when the design has no formed loop
to take the rest angle from — skip rather than guess.

The rest is passed as a *bend* of `180 - rest_deg`, which
`CrossoverAngle::from_records` converts back to an angle.

### built_angle

From `fn built_angle(t: &CrossoverAngle) -> f64`.

The measured three-point angle of the fixture, degrees.

NOT `180 - bend_deg`. The angle is between *centroid* arms: `far_a` is the
mean of 6 distal base pairs and `mid` the mean of the 4 proximal ones from
both stacks, so the arms start from a point offset toward stack B rather
than from stack A's own axis.

### let at_rest = CrossoverAngle::from_records(

From `let at_rest = CrossoverAngle::from_records(`.

And a crossover already AT its rest angle costs nothing. Rather than
hunting a fixture bend that lands on 155.9 deg, set the rest to the
fixture's own measured angle — same term, same code path.

### let (pos, segs) = crossover_pair(11, 140.0, 2.3);

From `let (pos, segs) = crossover_pair(11, 140.0, 2.3);`.

When both centroid arms point the same way the angle opens on the
wrong side of the junction, giving built bends beyond
`MAX_BUILT_BEND_DEG` that are not crossovers bending at all.

### for band in [None, Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_H

From `for band in [None, Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_HI_DEG))]`.

Single-angle form, and band form outside the band (inside it the
gradient is identically zero and there is nothing to check).
Off-collinear fixture, deliberately: at exactly collinear the angle is
a cusp — `theta = acos(u.v)` has infinite slope there, so a central
difference straddles the vertex and reports spurious relative error.

---

## `rnatwine-core/src/solve/curl.rs`

### Curl term

Curl restrains a helix's roll about its own axis — where on the
circumference a crossover leaves — harmonically at the built azimuth,
leaving propeller twist comparatively free.

Rest angle is the built azimuth, so designed curvature is free. Pair with
`propeller_scale` well below 1 relative to curl's scale.

`CurlTerm::energy_gradient` freezes the helix axis for the duration of one
gradient call and central-differences only the four flanking nucleotides per
record. It is therefore the exact derivative of the *frozen-axis* energy, and
only an approximation of `CurlTerm::energy`, which refits the axis on every
evaluation. This approximation must not be "fixed": an analytic axis-tracking
gradient would follow a different descent path and change every downstream result.

`curl_term = true` stalls or fails to converge on box-type designs;
`curl_term = false` converges normally there. Do not change the default to work
around it — that changes every other design too.

### Curl stiffness constant

From `pub const K_CURL: f64 = 1400.0;`.

Curl stiffness, pN*nm/rad^2.

Calibrated from base stacking, the interaction that fixes where a crossover
leaves the circumference. Substantially stiffer than `propeller::K_PROPELLER`
by design. Do not raise this without checking that a kissing loop can still
close — a term that outprices loop closure breaks it.

### Axis-fit stack length floor

From `pub const MIN_AXIS_BP: usize = 8;`.

Minimum stack length, bp, for a trustworthy axis fit.

`exact_axis` needs only 4 midpoints, but a floor is still needed for accuracy
on deformed structures: below it, mean and worst-case axis error against a
full fit grow sharply. The floor applies to both flanking stacks per crossover.

### Exact axis midpoint floor

From `pub const MIN_EXACT_MIDPOINTS: usize = 4;`.

Minimum midpoints for the exact axis construction (4 = two second differences).

`exact_axis` is exact on ideal helices but on deformed structures needs >=8
midpoints to stay within ~2 deg. Other modules' stack-length floors must not
all be collapsed to this value.

### Exact axis construction

From `pub fn exact_axis(m: &[Vec3]) -> Option<Vec3>`.

Helix axis from base-pair midpoints, in closed form rather than by line fitting.

For an ideal helix the midpoint steps `d_i = m_{i+1} - m_i` share one axial
component and differ only by a rotation about the axis, so every second
difference `d_{i+1} - d_i` lies in the plane perpendicular to it. The axis is
therefore the null direction of those second differences — exact from four
midpoints, with no one-turn requirement.

Taking the smallest singular vector of the whole set, rather than one cross
product, averages real deformation instead of trusting a single pair.

Returns `None` when there is not enough stack to form two second differences,
and falls back to the mean step for a straight run whose second differences
vanish — for an untwisted run the step direction *is* the axis.

### Curl frozen-axis gradient

From `pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64`.

Energy and gradient by the frozen-axis finite difference.

Refits every record's axis once and freezes it, then for each of the 4
flanking slots and 3 coordinates perturbs every record's slot nucleotide
by `+/-h` simultaneously and central-differences the frozen-axis energy.

Batching across records is observable: where the same nucleotide appears
in two records' same slot, the batched form differences their sum and
accumulates the shared derivative twice; this must be preserved.
`h = 1e-5`, not the 1e-6 used elsewhere — the energy is a wrapped
arctangent of projected vectors, and at 1e-6 cancellation is worse than
the truncation error it saves.

### azimuth

From `pub fn azimuth(pos: &Positions, pa: (usize, usize), pb: (usize, usize), u: Vec3) -> Option<f64>`.

Angle (rad) of the inter-helix direction about axis `u`, referenced to A's own
base-pair vector.

Both vectors are projected perpendicular to `u`, so this is a pure roll —
unaffected by propeller twist or by sliding along the axis.

### curl_pairs

From `pub fn curl_pairs(`.

One record per crossover: defining nucleotides plus the built curl azimuth.

A record needs helix A long enough to fit an axis plus the two flanking base
pairs. `axis_nt` stores the nucleotide indices whose midpoints define A's
axis, so the gradient knows every coordinate the observable depends on — even
though the frozen-axis gradient then chooses not to difference them.

### e_batch

From `pub fn e_batch(&self, pos: &Positions, axes: &[Option<Vec3>]) -> Vec<f64>`.

Per-record energy for all records at once, against given axes.

This is the function the frozen-axis gradient differences, and the one a
per-term gradient check must difference too.

### energy

From `pub fn energy(&self, pos: &Positions) -> f64`.

Energy with the axis refitted per evaluation.

This is the term's true energy. `Self::energy_gradient` does *not*
differentiate it — see the module docs.

### wrap180

From `pub fn wrap180(d: f64) -> f64`.

Wrap a degree value to `(-180, 180]`.

Rust's `%` is a remainder (sign follows the dividend) where a modulo (sign
follows the divisor) is needed here, so `rem_euclid` is the correct operator;
using `%` would put negative deviations 360 deg out.

---

## `rnatwine-core/src/solve/curvature.rs`

### The curvature observable

From `pub fn curvature`.

How far the duplex axis turns across one base-pair step, read from the coarse
sites alone. Three constructions stack:

1. **Rung differences.** With two sites per base pair the only vector a pair
   offers is its rung `r_k`. A-form base pairs are inclined ~19 deg to the
   axis, so `r_k` is not perpendicular to it and consecutive rung cross
   products precess: on a straight built duplex that reading is a constant
   6.8 deg/step, not zero. The inclination is the SAME for every pair of a
   straight helix, so it cancels in the difference `g_k = r_{k+1} - r_k`,
   which is purely transverse whatever the twist.
2. **Window axis.** Two consecutive rung differences are both transverse and
   differ in azimuth by the twist, so `a_k = normalise(g_k x g_{k+1})` is the
   axis exactly — for any twist profile, with no template constant. This is
   what makes the observable blind to twist by construction rather than by
   calibration: an arbitrary per-step twist perturbation reads zero curvature
   to 1e-3 deg/step.
3. **Harmonic comb.** Under bending `a_k` acquires an error at TWICE the
   helical frequency (period 5.5 steps), which swings a raw single-window
   reading between 0 and 2x the true curvature depending on where the bend
   plane sits relative to the rung phase. Weights `(1, w, 1)` at one-step
   spacing sum that harmonic to `w + 2 cos(2 * twist)`, so
   `AXIS_COMB_W = -2 cos(2 * 32.73 deg) = -0.830_657` cancels it identically. The value
   is guarded against `aform::TWIST_DEG` arithmetically, because a drifted weight is
   invisible on a straight duplex (every window axis is identical there whatever the
   weight) and shows up only as phase-dependent gain.

The reading is the angle between two combs one step apart, as
`2 asin(|u - v| / 2)` rather than `acos(u . v)` so the derivative stays finite
at zero — which is exactly where an undeformed stack sits.

`CURV_WINDOW_BP` = 6 consecutive pairs: three rungs per axis, three axes per
comb, two combs per reading. A reading is attributed to the step between the
two combs' centres, so the outermost two steps of every stack carry none and a
stack shorter than 6 bp is unrestrained.

Calibration, measured on the model's OWN built geometry (a 35-bp built stack,
24 bend-plane phases):

| check | reading |
| --- | --- |
| straight built duplex | 1.3e-3 deg/step |
| ideal A-form, 6/12/20/35 bp | < 1e-4 deg/step |
| uniform bend 0.5 deg/bp | gain 0.9999 (phase 0.994-1.005) |
| uniform bend 1 deg/bp | gain 0.9990 (phase 0.989-1.010) |
| uniform bend 2 deg/bp | gain 0.9953 (phase 0.979-1.021) |
| uniform bend 4 deg/bp | gain 0.9823 (phase 0.954-1.043) |
| uniform bend 8 deg/bp | gain 0.9427 (phase 0.848-1.089) |
| gain vs stack length, 6 to 35 bp, at 1 deg/bp | 0.9988-0.9995 |
| uniform or random extra twist, up to 10 deg/step | < 1e-3 deg/step |
| one 20 deg kink | confined to the 6 windows covering it; all others < 1.3e-3 |

`CURV_OBS_GAIN` = 0.995 is the middle of that range and is folded into the
stiffness as `1 / gain^2`. The gain does NOT depend on stack length, because
the window is fixed at six pairs — unlike the one-turn twist observable, whose
chord is clamped on a short stack.

### The scale the rate is read at — `curvature_scale`

The comb estimator above yields, for each window, the angle between two combs.
`curvature_scale` chooses how far apart those two combs sit, and that choice is the
whole difference between pricing coherent bending and pricing site roughness.

- `per_step` compares ADJACENT combs, one base-pair step apart. This is the original
  reduction and it is high-pass, per the table below.
- `coherent` (the DEFAULT) reads one window of `CURV_COHERENT_WINDOW_BP` = 11 base
  pairs — 11 steps of `aform::TWIST_DEG` = 32.73 deg is 360 deg, one helical turn, so
  the window averages the rung phase over a whole turn — and takes the angle between
  its OUTERMOST two combs divided by the 6 steps between their centres. The per-step
  readings inside that window are rotation vectors whose sum telescopes to exactly this
  endpoint difference, so the coherent reading is the mean rate of the window's actual
  axis turn, not the sum of per-window magnitudes. Incoherent per-site scatter cancels
  in that sum; a coherent bend does not.

Both scales use the same estimator, the same `CURV_THRESHOLD_DEG` and the same derived
`CURV_CEILING_DEG`. Neither the threshold nor the ceiling was re-derived for the change.
Calibration at both scales (`tests/solve_curvature.rs`):

| check | `per_step` | `coherent` |
| --- | --- | --- |
| ideal A-form duplex | 0 by construction | 0 by construction |
| straight BUILT stack, 35 bp | median 0.000, max 1.21e-6 deg/step | median 0.000, max 1.42e-7 |
| uniform bend, gain over 0.5-8 deg/bp x 24 phases | 0.9382-1.0002 median | 0.9418-0.9997 median |
| uniform bend, worst phase spread at 8 deg/bp | 0.8441-1.1117 | 0.9195-0.9685 |
| pure retwist, -5 to +10 deg/step | < 1e-3 deg/step | < 1e-3 deg/step |
| gradient vs central differences | 7.1e-7 | 2.2e-7 harmonic, 8.2e-8 walled |

The coherent reduction costs a little gain at high bend rate and buys a 3-4x tighter
phase spread and a 7.2x rejection of site scatter. It also raises the shortest
restrained stack from 6 bp to 11, so it restrains strictly fewer windows: on the eight
designs the term is offered, window counts fall by 39-95%.

### Splitting a stack at a declared feature — `segment_split_declared`

`case.segments` is register-continuous by construction — a run ends wherever the pairing
register jumps, which is exactly where the design declares a bulge, nick, internal loop
or junction. The one thing that spans such a boundary is the coaxial-seam merge, which
rejoins two runs whose ends are covalently linked and coaxial at the built geometry.
`segment_split_declared` leaves those runs separate for the curvature term; the twist
term keeps its own merge either way. A stack whose dot-bracket is continuous carries no
seam and is unaffected by the flag.

### Conditioning: the axis reverses where the register untwists

The window axis is `g_t x g_t+1`, the cross product of two consecutive rung
DIFFERENCES. The angle between those two differences is the local helical twist,
so the axis is well defined exactly while the duplex is wound and undefined when
it is not — and worse than undefined: as the local twist passes through zero the
cross product REVERSES, the comb reverses with it, and the reading jumps from
0 to 180 deg/step.

Measured, on a synthetic 12-bp stack built at 8 deg of twist per step: moving one
site 0.02 nm takes the reading to 180 deg/step and the untapered energy up by
1.18e4 pN*nm. The wall never met this because its gradient is zero almost
everywhere below its onset; a harmonic meets it on the first iteration, and it is
what tore two panel designs apart at the amplitude the persistence length was
calibrated at — and at 1/100th of that stiffness, which is what says the defect is
the observable and not the constant.

`AXIS_COND_LO` and `AXIS_COND_HI` taper each axis estimate's contribution to zero
before the reversal is reachable. The conditioning is `|g_t x g_t+1|` in units of
`AXIS_CROSS_AFORM_NM2` = 0.166565 nm^2, the value an ideal A-form step gives, so a
duplex the design drew reads 1.0. The band is placed on the thermal twist
fluctuation `sqrt(kT h / C_TORSION)` = 3.0372 deg/step, of which A-form's 32.73 is
10.8:

- zero weight at ONE fluctuation of twist (conditioning 8.670e-4). A step whose
  twist is within one fluctuation of zero is within one fluctuation of reversing.
- full weight at FIVE (conditioning 0.106557), 9.4x below A-form's own.

The taper is a smoothstep, so value and slope are both continuous at each edge, and
the weight carries its own gradient: a window's energy is `weight(x) * E(phi(x))`
and `scatter_weight_gradient` is the other half of that product rule. A floored
reciprocal would not be — it would leave the gradient disagreeing with the energy,
which is the failure mode the three-valued termination label exists to catch.

Measured across the ten-design panel: at BUILT geometry every design reads a
smallest conditioning of 0.998 to 1.000 with no window tapered, so the taper
changes nothing a design tool drew, and the persistence-length calibration is
unmoved (60.36 nm at +5 deg, 60.31 at +15, the same figures as before it).
After a relax, nine of the ten still taper nothing (smallest 0.81 to 0.88). The
tenth scrambles its register badly enough to taper 245 of 1399 windows and switch
86 off — which is the term reporting that it is no longer holding a sixth of that
design's stacks, not the term failing.

### Cutting a stack where its register does not continue

`split_at_register_breaks` cuts every seam-merged run at any step whose BUILT
reading exceeds `CURV_CEILING_DEG`. End-to-end stacking is what the seam merge
tests for, and it does not make the pairing register continue: where it does not,
a window spanning the join reads 81 to 95 deg/step at build — 26 to 30x the
ceiling. Such a window is neither a bend to price nor a bend to decline; the stack
ends there.

Cuts are found at `CurvScale::PerStep`, the finest attribution available, and the
same cut set serves both consumers. Measured on the panel (windows the axis-bend
term offers, before -> after):

| design | cuts | offered | restrained | declined |
|---|---|---|---|---|
| largest | 48 | 1475 -> 1399 | 1427 -> 1399 | 48 -> 0 |
| 2573 nt | 42 | 699 -> 657 | 657 -> 657 | 42 -> 0 |
| 2385 nt | 4 | 574 -> 569 | 570 -> 569 | 4 -> 0 |

No declined window survives the cut — they were junction-spanning, which is the
point. What the cut buys is the 28 and 1 windows that were being RESTRAINED across
those same junctions at a rest of zero. The 2573-nt design's solve is bit-identical
either way (1934.519893 pN*nm, grad ratio 9.04e-6) because its cuts removed only
declined windows; the other two move, and a design with no cuts is untouched.

### The observable is a high-pass measure — read it with that in mind

The axis direction of a two-sites-per-pair step is an ill-conditioned function
of the coordinates. Measured on the same straight built 35-bp duplex with
independent Gaussian per-site displacement:

| per-site sigma | median reading, `per_step` | median reading, `coherent` |
| --- | --- | --- |
| 0 | 0.000 deg/step | 0.000 deg/step |
| 0.005 nm | 0.733 deg/step | 0.101 deg/step |
| 0.010 nm | 1.460 deg/step | 0.203 deg/step |
| 0.020 nm | 2.929 deg/step | 0.409 deg/step |
| 0.050 nm | 7.299 deg/step | 1.030 deg/step |
| 0.100 nm | 14.346 deg/step | 2.114 deg/step |
| 0.200 nm | 30.156 deg/step | 4.662 deg/step |

An earlier version of this table carried the three readings 7.5 / 14.7 / 30.4
against a scatter column of 0.005 / 0.010 / 0.020 nm. The readings were right and
the scatter column was a decade low: re-measured over both decades
(`tests/solve_curvature.rs`, `site_roughness_reads_near_zero_at_the_coherent_scale`),
those readings belong to 0.05 / 0.10 / 0.20 nm. The gain is linear in the scatter,
about 147 deg/step per nm at `per_step` and 21 at `coherent`, so 0.5 A of site
roughness — not 0.05 A — is what reads as 7.3 deg/step.

Two consequences, both load-bearing:

- A reading above the ceiling does not by itself mean the duplex is coherently
  bent. Compare the sum of a stack's per-window readings against the net angle
  between its first and last comb: a ratio near 1 is a coherent bend, and a
  ratio of 8-19 (measured on the worst stacks of the lidded box designs) is an
  alternating truss residual the observable amplifies.
- A deposited structure cannot be scored with this observable through a site
  proxy. Per-residue heavy-atom centroids read 8.4 deg/step and C1' atoms
  5.5 deg/step on an exported duplex whose coarse geometry reads 0.0006, so
  neither proxy is the coarse site; and the C1' site scatter a deposit carries
  (rung-length sd 0.016 nm on 7PTQ) has a noise floor of 14.7 deg/step, which
  is the whole of the 14.0 deg/step median that deposit reads.

### Threshold and ceiling

From `pub const CURV_THRESHOLD_DEG` and `pub const CURV_CEILING_DEG`.

The threshold, 1.2 deg/step, is the thermal scale at the length that matters
for back-mapping: an 11-bp segment is 3.09 nm, and `sqrt(L / Lp)` at
`Lp` = 60 nm is 13.0 deg over the segment, or 1.18 deg per step spread
coherently. Below it a stack is doing nothing a duplex does not do at 300 K,
and only the harmonic acts.

The ceiling, 3.15 deg/step, is inner-fibre compression, derived with no example
input. Bending at curvature `k` scales every axial spacing at radial offset `r`
on the inside of the bend by `(1 - k*r)`. The compression allowance is taken
from the one covalent distance here with an established physical floor — the
backbone step, `COVALENT_STEP_LOWER_NM` 0.40 against
`COVALENT_STEP_MEDIAN_NM` 0.51, so 21.57% is available. Requiring no more than
that of the extreme fibre of the ATOMISTIC duplex, whose radial extent measures
1.102 nm (largest heavy-atom offset from the axis over the 11-bp pieces of an
exported duplex, the quantity `rnatwine_pdb::place`'s `radial_extent` takes):

    k <= 0.215_686 / 1.102 = 0.195_7 rad/nm ;  h * k = 0.055_0 rad = 3.15 deg

Which fibre binds is a choice and it is stated: applying the same allowance at
the COARSE backbone radius 0.755 nm gives 4.60 deg/step, and applying it to the
coarse backbone EDGE rather than to the rise gives no bound at all, because
that edge is mostly azimuthal and bending shortens only its axial part. The
atomistic extreme fibre is the back-mappable criterion and is the one taken.

`rnatwine_pdb::place::bend_bound_deg`'s arc-injectivity limit is 8.25/7.83/7.75/
7.85 deg/step at 4/6/8/11 bp, so compression binds first by a factor of ~2.5 —
consistent with relaxing `BEND_TUBE_MARGIN` leaving the helix defect count flat.

A per-step ceiling is NECESSARY BUT NOT SUFFICIENT for back-mappability: the
exporter's representable set is a chain of planar arcs each within its own
bound, so changing or non-planar curvature can still break a join with every
step under the ceiling.

### The wall, and why its tail is linear

From `fn wall_energy`. Three pieces, C1 at both joins:

- `phi <= thr`: the harmonic alone.
- `thr < phi <= ceil`: plus `E_ceil * x^4` with `x` the overshoot in ceiling
  widths. Quartic, so value and slope are both zero at the threshold.
- `phi > ceil`: plus `E_ceil` and a LINEAR continuation at the slope the quartic
  has at the ceiling, `4 E_ceil / span` = 5.0e4 pN*nm/rad.

`CURV_WALL_CEIL_PN_NM` = 100 kT is a barrier, not a constraint: at the ceiling the
harmonic alone carries only 1.4 pN*nm (0.32 kT), so without the wall the
persistence length prices a 3 deg/step kink at a third of thermal energy.

**The linear tail is not a softening, it is what makes the wall usable at all.**
An unbounded quartic reaches 2e9 pN*nm at 95 deg/step. L-BFGS's line search
cannot descend from a trial point like that, and the failure is not subtle:
measured on the panel, the largest design exited after ONE iteration with a grad
ratio of 0.975 - no progress whatsoever - even though its built geometry was
fully compliant (0 of 574 windows above the threshold, built maximum
1.9e-3 deg/step, every rung at 1.022 nm, no backbone step below the covalent
floor). Nothing about that input explains the failure; the first trial step the
search evaluated simply landed in the tail. With the tail linear the same
curvature costs 8.0e4 pN*nm and the wall's gradient is capped, and that design
runs 81 iterations and forms 19 of its 20 loops instead of 0.

The tail still excludes the impossible: 100 kT at the ceiling rising without
bound is a barrier no relaxation crosses, and the ceiling itself is unchanged.

### Built-relative onset, and the exemption list

From `CurvatureTerm::new`.

A window whose BUILT curvature already exceeds the ceiling has its onset moved up
to that built value, the wall keeping its width. Such a window is not a
deformation the relax produced - the design placed it - and pricing it puts the
whole of iteration 0's gradient into one step. Measured: on one panel design the
curvature term alone accounted for 100% of `|g|_inf` at the built coordinates
(1.047e11 of a 1.047e11 total) and 91% of the energy, and the run exited after
4 iterations. Same pattern as resting twist at the built value rather than at
ideal A-form.

The onset is never moved BELOW the derived values, so a window that starts
compliant is capped exactly as derived. Exemptions are never silent: the count
and the worst offenders print in the report line, and the pipeline keeps the full
list in `AssemblyState::curvature_exempt`.

What the exempted windows turned out to be, on the panel: 42 of 564 windows on
the branched-KL design, and 4 of 500 on one lidded box. On that box all four
localise to a single 10-bp stack whose built coordinates are exact ideal A-form
for five steps (rung 1.022 nm, both backbones 0.509, midpoint spacing 0.427) and
then break - one backbone step compressed to 0.335 nm, below the covalent wall's
own 0.40 nm floor, with the rung wandering to 1.089. The design's dot-bracket is
continuous on both strands with contiguous indices there, so the segmentation is
correct and the observable is reading a real malformed duplex region in the
input. That is an input-quality defect in the built coordinates, not a modelling
problem, and the term detecting it is the term working.

### Continuation stages

From `CURV_RAMP_STAGES`. Same shape and the same three decades as
`cageramp::CAGE_RAMP_STAGES`: relax with the wall softened by 1e-3, 1e-2 and
1e-1, then restore it in full for the final relax, which is the one reported.
The stages and their iteration counts print in the report line. Ramping is worth
having but it is not a substitute for a searchable wall - ramping an unsearchable
one only moves the failure to the last stage.

### Why the flag ships OFF

`curvature_wall` defaults to FALSE. The derivation is unchanged and the term does
what it was built to do on six of the eight panel designs: maximum per-step
curvature falls from 12-82 deg/step to 1.39-1.53, no window is left above the
ceiling, every kissing loop stays formed, and four of the six converge. But on
the two lidded box designs the coarse model cannot satisfy the derived ceiling:
after the searchable wall, the ramp and the built-relative onset they still end
unconverged (grad ratio 0.57 and 1.55) at ~1e6 pN*nm with 110 and 63 windows
still above the ceiling, a per-step maximum of 162 and 151 deg/step - HIGHER than
the 115 and 122 they reach without the term - and export seam defects rising from
74 to 122 and 85 to 139, at-bound pieces from 11 to 24 and 12 to 16, and broken
joins from 19 to 22 and 4 to 5. A default that degrades the largest designs is
not a default. The flag stays available for the designs it helps, and the
measurements above say what would have to change: the segmentation would have to
stop merging motif stems into plain Watson-Crick runs, and the malformed built
region would have to be fixed upstream.

## `rnatwine-core/src/solve/elastic.rs`

### Elastic model construction

An elastic network: vertices, stretch edges, bending triples, and the
optional physics terms, with `ElasticModel::energy_gradient` over them.
Optional terms are provided through `crate::solve::term::Term`; the
accumulation order and the zeroed-scratch convention determine the total.

#### Units

`pos0` is whatever unit the caller built the model in. `io::elastic_build`
builds in **nm**, which is what the tuned stiffnesses in `crate::units`
are calibrated against.

### Bend triple Voronoi length

From `pub l_avg: Vec<f64>,`.

Voronoi length per triple, taken from the **rest** configuration, not
the current one. This is the integration weight turning the per-triple
angle penalty into a discretised line integral of curvature; keeping it
fixed to the rest configuration makes the analytic gradient exact (a
configuration-dependent length would add a `dk/dx` term) and keeps a
uniformly stretched rod's bending rigidity unchanged by the stretch.
Zero-length triples are clamped to 1.0.

### Edge deviation cap

From `pub enum MaxDev`.

Optional per-edge deviation cap, in the same length unit as `rest_len`.

Beyond `|L - rest| > max_dev` the stretch energy becomes **linear**, so the
force saturates at `k_edge * max_dev` instead of growing without bound.

Modelled as `Option<f64>` per edge rather than an uncapped value encoded as
infinity: infinite values used in a vectorised select can propagate `NaN`
even on branches the mask marks unused. `Self::get` returns `None` for
uncapped.

### Covalent step wall

From `pub struct WallBand` and `ElasticModel::wall`.

A per-edge wall on the covalent (backbone-class) stretch edges, the opposite of the
saturating cap above. Inside the band `rest + lo <= L <= rest + hi` the edge is the plain
harmonic at `K_BACKBONE`; beyond either limit a second quadratic in the overshoot,
`1/2 k_wall over^2`, is **added**, so the energy and the force are continuous at the limit
(C1, not C2) and the force keeps growing at `K_BACKBONE + k_wall` per nm. `k_wall` is
`units::K_COVALENT_WALL` (7.5e4 pN/nm, the base-pair rung stiffness at the adopted
`k_stack_scale`).

The band is fixed as a deviation from each edge's **own** rest, not as an absolute length:
`lo = COVALENT_STEP_LOWER_NM - COVALENT_STEP_MEDIAN_NM = -0.11 nm`,
`hi = COVALENT_STEP_UPPER_NM - COVALENT_STEP_MEDIAN_NM = +0.24 nm`. For a standard 0.51 nm
step that is `[0.40, 0.75]` nm; a step whose rest was retargeted (bulge and crossover-flank
steps at 0.65-0.85 nm, degenerate steps at 0.16 nm, a motif-rested covalent step) carries
the band around that rest, so the wall never argues with a measured rest.

### Single-stranded linker steps

From `ElasticModel::set_ss_linker_edges` and `ElasticModel::ss_ceiling`. Behind
`ss_linker_free`, OFF by default — it is the one stiffness-hierarchy flag the
acceptance panel did not adopt — refused without `backbone_wall`.

A backbone step whose BOTH endpoints are unpaired in the dot-bracket — the same `paired`
predicate the ssRNA bend rigidity applies at unpaired triple centres — gets three changes:

1. its stiffness multiplied by `units::SS_LINKER_K_RATIO` (0.568),
2. its harmonic made ONE-SIDED above the ABSOLUTE ceiling `units::SS_LINKER_STEP_UPPER_NM`
   (0.862 nm), so below the ceiling it exerts no force at all and the drawn rest no longer
   enters,
3. its wall entry replaced by an absolute lower limit at `units::COVALENT_STEP_LOWER_NM`
   (0.40 nm), upper limit infinite — the one-sided harmonic IS the upper limit, and a
   second quadratic at `K_COVALENT_WALL` there would make the softening unobservable.

A step with ONE unpaired endpoint is the hinge's ANCHOR, not the hinge, and keeps the
duplex treatment.

**The defect this addresses is the rest, not the stiffness.** A linker's backbone rest is
its BUILT length, and the wall band above moves with that rest, so a step the design drew
at 1.02 nm sits at its own rest, is priced by nothing, and cannot shorten: one panel
design carries 8 such steps. Making the ceiling absolute is what lets the wall see them.

**Why a softening and not a removal.** Consecutive intra-strand C1'-C1' distances in the
two deposits, split by pairing, give `k = kT / var`:

| deposit | class | n | median | sd | p99 | max | k (pN/nm) |
|---|---|---|---|---|---|---|---|
| 7PTQ | paired | 453 | 0.5435 | 0.0630 | 0.8807 | 0.9078 | 1079 |
| 7PTQ | unpaired | 90 | 0.5611 | 0.0866 | 0.7904 | 0.8137 | 571 |
| 7PTL | paired | 599 | 0.5425 | 0.0716 | 0.9403 | 1.0156 | 836 |
| 7PTL | unpaired | 120 | 0.5682 | 0.0929 | 0.8619 | 0.8910 | 496 |

A real linker step is about 1.8x softer than a helical one (525 against 925 pooled), not
free, so the springs are softened rather than dropped; 0.568 is the ratio of the pooled
variances. The ceiling is the larger of the two unpaired 99th percentiles.

These absolute figures are all well BELOW `K_BACKBONE` (2631 pN/nm) for both classes, and
that is NOT a licence to lower it: a coarse backbone edge is a virtual centre-of-mass
distance, which varies in a real structure because the sugar-phosphate torsions rotate,
not because anything stretches. The genuinely inextensible constraint is the atomistic
O3'-P bond at 0.16 nm, which the coarse model does not represent at all. Future work, not
a stiffness to add here.

### Absolute step-length reporting

From `analysis::report::step_split`. The count of covalent steps outside their band is
rest-relative by construction and therefore blind to the population above; the report
carries, beside it, the ABSOLUTE step-length distribution (median/p90/p99/max) at both
geometries, split helical/linker, with counts over each class's deposit envelope
(`DEPOSIT_HELICAL_STEP_MAX_NM` 1.016 nm, the longest deposited paired step;
`SS_LINKER_STEP_UPPER_NM` 0.862 nm). A relaxed HELICAL step beyond its envelope is the
model stretching a duplex step further than any deposited one — a balance failure, and the
number to read when judging whether a bending term has moved strain somewhere legitimate.

#### Provenance of the limits

Measured on the phosphodiester-linked consecutive-residue steps of PDB 7PTQ chain C (527
backbone-class steps) and PDB 7PTL chain B (699), as heavy-atom nucleotide centre-of-mass
distances, with the 36 crossover-class steps (0.79-1.04 nm) excluded and every helix, loop,
flank and linker step kept:

| population | n | min | p1 | median | p95 | p99 | max |
|---|---|---|---|---|---|---|---|
| helix steps (both nucleotides paired) | 936 | 0.381 | 0.435 | 0.507 | 0.557 | 0.579 | 0.620 |
| loop / flank / linker steps | 290 | 0.346 | 0.381 | 0.512 | 0.690 | 0.792 | 0.910 |
| all backbone-class steps | 1226 | 0.346 | 0.400 | 0.508 | 0.583 | 0.699 | 0.910 |

The lower limit 0.40 nm is the pooled 1st percentile (12 steps below). The upper limit
0.75 nm sits above the pooled 99th percentile (0.699 nm; 99.5th 0.742 nm; 6 steps above
0.75, all at loops) so no step the deposits adopt is walled: in particular the step from
the second 5' flank nucleotide into the first loop nucleotide of every 7PTQ kissing loop
measures 0.701-0.732 nm.

#### What the wall does on the adopted path

At the relaxed geometry of the eight-design panel the backbone edges were already inside
the band before the wall existed (largest deviation +0.039 nm above rest; the only edges
outside were seven bKL flank steps compressed 0.15 nm below their 0.85 nm built rest).
The wall therefore acts during the solve path and on those compressed steps, not on the
long steps the strain map counts: every backbone edge longer than 0.60 nm on the panel is
one whose rest is longer than 0.60 nm. The report's `covalent steps` line counts backbone
edges outside their band at build and after the relax whether or not the wall is on.

Flag `backbone_wall` (default `true`; `Flags::legacy_python()` pins `false`). Walls are
set once in `pipeline::build_solve_model` from `case.edge_class`; every edge appended
afterwards is unwalled, and an empty wall list leaves the stretch loop bit-identical.

### Optional term set

From `pub struct OptionalTerms`.

The adopted path's nine optional physics terms, in nine named slots.

An explicit struct of named `Option` fields keeps the term set greppable:
with an anonymous `Vec<Box<dyn Term>>`, "is the twist term on?" becomes a
search.

The payloads are `Box<dyn Term>`; see `crate::solve::term` for what a
term must provide and for the accumulation contract that keeps the total
reproducible.

#### No `contact` slot

Point steric repulsion is intentionally absent: `crate::solve::contact::ContactTerm`
does not implement `Term`, so it cannot be attached here. The inline
`contact_gap` / `k_rep` repulsion path below is a separate mechanism and
is ported inside `energy_gradient`.

### Capsule exclusion term

From `pub capsule: Option<Box<dyn Term>>,`.

Volumetric exclusion between helices as capsule chains.

The only steric term in the adopted solved energy. A point-based term
is non-monotone for parallel duplexes — cost can drop back to zero at
close separation once backbones interdigitate without any two points
being close — so capsule (segment) exclusion is used instead.

### Crossover angle restraint

From `pub crossover: Option<Box<dyn Term>>,`.

Saturating three-point crossover angle restraint, pulling every
crossover toward its natural out-of-plane angle
(`crate::units::NATURAL_CROSSOVER_ANGLE_DEG`).

Unlike the other terms here this one is not zero at the built
geometry: an RNA origami forces its crossovers parallel, so the folded
state is strained by construction.

### Twist restraint necessity

From `pub twist: Option<Box<dyn Term>>,`.

Per-step twist restraint.

Required for the model to have any torsional stiffness: the stack
truss is a mechanism with `n-2` internal zero-energy modes for an
n-bp stack, and over/under-twist is one of them, so without this term
it re-winds at ~0 kT. Stiffer stretch edges or added diagonals cannot
substitute for an explicit per-step penalty on base-pair azimuth.

### KL half-pose restraint

From `pub kl_pose: Option<Box<dyn Term>>,`.

Half-to-half KL pose.

`kl_register` fits the whole 12-nt unit with one Kabsch fit, which
absorbs a wrong relative pose between the two halves into its own
rigid-body freedom and under-reports it substantially. This term
anchors on one half and restrains the other to the formed-loop
template's ideal spacing.

### Curl (helix roll) term

From `pub curl: Option<Box<dyn Term>>,`.

Helix roll about a neighbour at a crossover — the mode that rolls a
sheet or kinks a loop out of plane.

Deliberately stiffer than the propeller term, which prices the
crossing angle a flat design already holds far from its free value.
Its gradient is a deliberate frozen-axis finite difference and must
stay one; an analytic axis-tracking version would follow a different
descent path. Known to stall on box-type designs.

### Bending energy formula and l_avg

From `fn bend_energy_gradient(`.

Bending energy, gradient and per-vertex split.

`E = 1/2 (k_bend / l_avg) (theta - rest_angle)^2` per triple, `theta` the
turning angle at the middle vertex.

`l_avg` is the Voronoi integration length taken from the **rest**
configuration, not the current one — see `BendTriples::l_avg`. This
keeps the analytic gradient exact (a configuration-dependent `l_avg`
would add a `dk/dx` term) and keeps a uniformly stretched rod's bending
rigidity unchanged by the stretch.

`sin(theta)` is floored via `sqrt(max(1 - cos^2, 1e-12))`: at a straight
or fully folded triple the derivative of `arccos` is singular, and the
floor bounds the resulting force instead of returning `inf`.

### pub kl_coax: Option<Box<dyn Term>>,

From `pub kl_coax: Option<Box<dyn Term>>,`.

KL coaxial-alignment restraint.

Holds `stemA | KL | stemB` collinear so a formed loop and its flanking
helices behave as one unit.

### pub propeller: Option<Box<dyn Term>>,

From `pub propeller: Option<Box<dyn Term>>,`.

Crossover propeller restraint.

Prices relative rotation between the two stacks joined at a crossover
by a single inter-stack edge (a ball joint), which otherwise costs
~0 kT. Uses a finite-difference gradient, like `curl`.

### pub bend_balance: Option<Box<dyn Term>>,

From `pub bend_balance: Option<Box<dyn Term>>,`.

Bend balance across a rigid KL.

Restrains only the difference between the two flanking stems' angles
to the through-motif chord, leaving the total bend free. Not zero at
the built geometry when the built layout is already asymmetric.

### TERM_ORDER

From `pub const TERM_ORDER: [&str; 9] = [`.

The order `ElasticModel::energy_gradient` accumulates the optional terms in.

Load-bearing, not cosmetic: floating-point addition is not associative, so
a different accumulation order does not reproduce a given total
bit-for-bit.

`stretch` and `bend` come first and are not in this list; the inline
`contact_gap` repulsion comes last, after `capsule`.

### attached_mut

From `fn attached_mut(&mut self) -> Vec<&mut Box<dyn Term>>`.

Every attached term, in `TERM_ORDER`.

`&mut` because `Term::energy_gradient` takes `&mut self` — stateful
terms (Verlet lists, cached eligibility groups) mutate as they evaluate.

### let mut out: Vec<&mut Box<dyn Term>> = Vec::with_capacity(TE

From `let mut out: Vec<&mut Box<dyn Term>> = Vec::with_capacity(TERM_ORDER.len());`.

Written as an explicit list rather than a loop over names so the borrow
checker can see the nine disjoint field borrows. The order must match
TERM_ORDER; `slot_names` below is the test that it does.

### EnergyGradient

From `pub struct EnergyGradient`.

What `ElasticModel::energy_gradient_full` returns.

A named struct keeps the optional pieces from being positional, and makes
`per_vertex: None` distinguishable from an all-zero split.

### pub per_vertex: Option<Vec<f64>>,

From `pub per_vertex: Option<Vec<f64>>,`.

Per-vertex energy, each term's energy shared over its participating
vertices. Used for strain-density colouring in the GUI. `None` unless
asked for.

Not a partition of the total: only stretch, bending and the point
contact term are split per vertex, so `per_vertex.sum() < energy`
whenever an object term is attached. The colouring shows truss strain,
not total strain.

### new

From `pub fn new(`.

Build a model, defaulting rest lengths and rest angles from `pos0`.

`k_edge` / `k_bend` accept either one value (broadcast) or one per
edge/triple. `rest_len` / `rest_angle` of `None` are measured from `pos0`.

#### Errors

`Error::Inconsistent` when an array length does not match the edge or
triple count, or when an index is out of range for `pos0`.

### angles

From `pub fn angles(&self, pos: &Positions) -> Vec<f64>`.

Turning angles at each triple's middle vertex, radians.

The denominator is guarded against zero and the argument to `arccos`
is clipped to `[-1, 1]`; without the clip a rounding excursion past
1.0 makes `arccos` return `NaN`.

### energy_gradient

From `pub fn energy_gradient(&mut self, pos: &Positions) -> (f64, Vec<f64>)`.

Total energy and its analytic gradient at `pos`.

See `Self::energy_gradient_full` for the per-vertex split and the
itemisation.

The gradient is flat `3N`, row-major, matching `Positions::as_slice`
so it can be handed straight to the minimiser.

### energy_gradient_full

From `pub fn energy_gradient_full(`.

Energy, gradient, and optionally the per-vertex split and the per-term
itemisation.

The itemisation is computed here rather than by re-deriving stretch and
bend separately, so there is only one implementation of the physics to
keep in step; the itemisation must reproduce the total exactly.

#### Accumulation order

stretch, bend, then `TERM_ORDER`, then the inline `contact_gap`
repulsion. Not negotiable: floating-point addition is not associative,
so a different order does not reproduce a given total bit-for-bit.

### let mut scratch = vec![0.0; n * 3];

From `let mut scratch = vec![0.0; n * 3];`.

Each term gets a zeroed scratch buffer and its result is added in whole;
accumulating directly into `grad` would change the summation order and
differ in the last bits.

### if self.bend.triples.is_empty() || self.bend.k_bend.iter().a

From `if self.bend.triples.is_empty() || self.bend.k_bend.iter().all(|&k| k == 0.0)`.

A zero-stiffness triple still contributes a (zero) gradient that the
singular `1/sin` factor could turn into NaN at a degenerate angle, so
an all-zero-stiffness model skips the loop entirely.

### v[a] += e_tri / 3.0;

From `v[a] += e_tri / 3.0;`.

Each triple's energy is shared equally over its three vertices,
adding the same third to each — including when two indices
coincide, which accumulates rather than overwrites.

### pub grad_norm: f64,

From `pub grad_norm: f64,`.

**L-infinity** gradient norm over the FREE vertices at the returned
structure — the largest single-coordinate force. This is the L-inf norm,
not the L2 norm some other routes report; the two are not comparable, and
the difference grows with problem size. To compare across routes or
designs, normalise by the norm at the starting structure and quote the
ratio — `Self::grad_ratio`.

### grad_ratio

From `pub fn grad_ratio(&self) -> f64`.

`grad_norm / grad_norm0` — how far the solve drove the force down, as a
dimensionless number comparable across designs and routes. Do not
describe a capped run as unconverged, or as converged, without quoting
this ratio.

### relax_observed

From `pub fn relax_observed<O>(`.

`relax` with an observer, for progress reporting and cancellation.

The observer sees the **free-variable vector**, not the full position array:
the fixed rows are not in it. `crate::solve::lbfgs::Progress::grad_inf` is
the same infinity norm `RelaxResult::grad_norm` reports.

#### Errors

As `relax`.

### let fixed_set: std::collections::BTreeSet<usize> = fixed.ite

From `let fixed_set: std::collections::BTreeSet<usize> = fixed.iter().copied().collect();`.

The free set is SORTED and DEDUPLICATED: the order fixes the layout of the
parameter vector, and a different order gives the minimiser a permuted
problem and a different iterate sequence.

### let c = (dot(e1, e2) / (norm(e1) * norm(e2) + 1e-300)).clamp

From `let c = (dot(e1, e2) / (norm(e1) * norm(e2) + 1e-300)).clamp(-1.0, 1.0);`.

The additive 1e-300 guard keeps a zero-length leg from dividing by
zero; the clamp keeps a rounding excursion past 1.0 from making
arccos NaN.

---

## `rnatwine-core/src/solve/graph.rs`

### find

From `pub fn find(&mut self, i: usize) -> usize`.

The representative of `i`, compressing the path.

#### Panics

If `i >= len()`.

### union

From `pub fn union(&mut self, a: usize, b: usize) -> bool`.

Merge the sets of `a` and `b`. Returns `true` if they were distinct.

#### Panics

If either index is out of range.

### connected

From `pub fn connected(&mut self, a: usize, b: usize) -> bool`.

Are `a` and `b` in the same set?

#### Panics

If either index is out of range.

---

## `rnatwine-core/src/solve/junction.rs`

### Junctions between helical stacks

Junctions between helical stacks: how they are found, how they are classified
(`coaxial` / `crossover` / `linker`), and where each rest angle comes from.
`crate::solve::curl`, `crate::solve::propeller` and
`crate::solve::crossover` all enumerate their records over `find_junctions`'s
`crossover` junctions.

#### `COAXIAL_K_THETA` is reporting only

`COAXIAL_K_THETA` does **not** enter the energy. `ElasticModel::energy_gradient`
never reads a junction's `k_theta`; the only thing a coaxial junction contributes
to the solved model is the *stretch* edge that `coaxial_stack_edges` emits at
`COAXIAL_K_SEP`. The angular stiffness is carried on the `Junction` record
for `junction_report` and for terms that choose to read it.

#### Domain rule 7

`stack_axis`'s own bias can exceed real junction deviations, so a single design's
coaxial angles must not be read as strain. The correct path is
`junction_reference` on an undeformed sibling, passed back in as
`reference_angles`; without it, crossover and linker rest angles fall back to the
built angle and coaxial ones to the ideal 0 or pi.

### Coaxial end separation threshold

From `pub const COAXIAL_END_SEP_NM: f64 = 0.60;`.

Maximum end-to-end separation for two stacks to count as coaxially stacked, nm.

One base-pair rise is ~0.281 nm and a genuine coaxial stack has its terminal
base pairs stacked directly, so the midpoint separation is about one rise; a
crossover between adjacent helices puts them ~2.3 nm apart (one helix diameter).

### Coaxial midpoint separation

From `pub const COAXIAL_MIDPOINT_SEP_NM: f64 = 0.427;`.

Terminal base-pair-midpoint separation of two coaxially stacked helices, nm.

**This is a diagnostic, not the rest length of any restraint.**
`coaxial_stack_edges` restrains the closest *nucleotide* pair, which sits
further apart because a backbone site is offset from the base-pair midpoint.
Passing this value as `rest_nm` would pre-strain every coaxial junction, which
is why `coaxial_stack_edges` rejects exactly that argument.

### Stack axis fitting

From `pub fn stack_axis(pos: &Positions, pairs: &[(usize, usize)]) -> Vec3`.

Unit helical axis of a stack, fitted as a **screw** axis.

A line (SVD) fit to base-pair midpoints does not work: an oxDNA coordinate is a
*backbone site*, so a base-pair midpoint orbits the helix axis rather than lying
on it, and a line fit reads that spiral as a bent rod, surfacing as spurious
tens-of-degrees "deviation" at junctions that are in fact perfectly stacked.
Averaging cross products of successive midpoint steps does not fix it either:
those per-step estimates rotate steadily along the stack.

What works is the rotation axis of the frame-to-frame transform, averaged over
the stack: `R = F_{k+1}^T F_k`, take its unit-eigenvalue eigenvector.

**Its accuracy on inter-stack ANGLES is much weaker than that suggests** — the
method bias can exceed the real deviations it would be used to measure. See the
module docs on domain rule 7.

Fewer than three pairs falls back to the end-to-end midpoint direction.

### Junction enumeration and classification

From `pub fn find_junctions(`.

Enumerate junctions between helical stacks and assign each a rest angle.

`reference_angles` maps `(body_a, body_b)` to a rest angle measured on an
undeformed sibling; without one, angles fall back to the built value (see the
module docs).

Two stacks are joined when a nucleotide of one is within `MAX_SEQ_GAP`
positions in sequence of a nucleotide of the other. The split into
coaxial/crossover/linker is then **geometric**: in a raster-folded origami the
strand leaves one helix and enters the next with the same index step, so
sequence adjacency alone cannot tell a coaxial stack from a crossover or a
hairpin turn.

### Coaxial stack edges

From `pub fn coaxial_stack_edges(`.

The stretch edges that hold coaxially stacked helix ends together.

Returns `(edges, rest, k)` ready to append to an `crate::solve::ElasticModel`'s
edge arrays.

Angular alignment alone is not enough: two stacks can stay collinear while
drifting apart, because a crossover elsewhere absorbs the displacement.

The restraint is placed between the two *nucleotides* whose separation is
smallest at the built geometry rather than between base-pair midpoints, so it
is an ordinary stretch edge and picks up the already-verified analytic gradient.

#### Errors

Rejects `rest_nm == COAXIAL_MIDPOINT_SEP_NM`: that constant is the base-pair
*midpoint* separation, while this restraint acts between backbone sites which
rest further apart, so passing it would pre-strain every coaxial junction.
Leave `rest_nm` as `None` to read each junction's rest length from the built
structure.

### Reference angle measurement

From `pub fn junction_reference(`.

Measure junction angles on an undeformed design, for use as `reference_angles`.

This is how a design *series* should be modelled: the base member's junction
angles are trustworthy and become the rest state for every strained member,
cancelling the systematic axis-fit bias documented on `stack_axis`.

Requires the same segmentation (same body indices) across the series, so the
caller must derive `segments` with identical `min_bp`.

### CROSSOVER_K_THETA_FROM_STACKING

From `pub const CROSSOVER_K_THETA_FROM_STACKING: f64 = 409.0;`.

Crossover torsional stiffness from stacking free energy, pN*nm/rad^2.

Used by `crate::solve::crossover::CrossoverAngle` only when `crossover_band` is
off; the adopted path has the band on, so it takes `CROSSOVER_K_BAND` instead.

### COAXIAL_K_SEP

From `pub const COAXIAL_K_SEP: f64 = 300.0;`.

Stiffness of the coaxial end-to-end distance restraint, pN/nm.

Sits between the kissing loop and the backbone stiffness; must not exceed the
~409 pN/nm GC/GC upper bound.

### LINKER_K_THETA_1NT

From `pub const LINKER_K_THETA_1NT: f64 = 40.0;`.

Angular stiffness of a 1-nt unpaired linker, pN*nm/rad^2.

One nucleotide of ssRNA is already floppy (Lp ~ 2 nm), so this is small: it
exists to stop free hinging, not to hold geometry.

### bp_frames

From `pub fn bp_frames(pos: &Positions, pairs: &[(usize, usize)]) -> Vec<Mat3>`.

Orthonormal frame per base pair: `x` across the pair, `z` along the helix.

Rows of each returned matrix are `[x, y, z]` with `y = z x x`. Built from the
pair geometry rather than from any single nucleotide, so it does not depend on
which oxDNA site the coordinates refer to.

### let rest = reference.unwrap_or(if ang > PI / 2.0

From `let rest = reference.unwrap_or(if ang > PI / 2.0`.

Ideal collinear is the physical preference, used when no reference
design is available. With a reference, prefer its measured angle:
a coaxial junction in an undeformed design IS at its natural angle
by definition, and the measurement cancels the short-stack
axis-fit bias that would otherwise read as permanent strain.

### let mut dev = (built - rest).abs();

From `let mut dev = (built - rest).abs();`.

Deviation is measured against this junction's OWN rest angle,
including for coaxial junctions where `rest` is the ideal 0 or 180.
Comparing against a hardcoded 180 would reintroduce the short-stack
axis-fit bias `reference_angles` exists to cancel.

### UnionFind

From `pub struct UnionFind`.

Disjoint-set forest over stack indices.

Minimal path-halving union-find local to this module; callers only need
`union` and `find`.

### domain_groups

From `pub fn domain_groups(`.

Group helical stacks into rigid domains by mechanical connectivity, using
crossover and inter-stack backbone edges, plus coaxial junctions if
`include_coaxial` is set.

The union-find is local to this module rather than reimplemented in
`crate::solve::graph`.

### assert!(

From `assert!(`.

1e-15, not 1e-12: this is a different eigen-route to the same
rotation axis (skew part vs `np.linalg.eig`), agreeing with numpy
to the last couple of bits. A looser tolerance would hide a
genuine method divergence.

### let (pos, pairs) = duplex(7, 32.73, 0.281, 0.7553, 81.39);

From `let (pos, pairs) = duplex(7, 32.73, 0.281, 0.7553, 81.39);`.

The leading right singular vector of the centred midpoints reads the
base-pair spiral as a bent rod and is tilted an order of magnitude
further off-axis than the screw fit. Neither is exact, but the screw
fit is the better of the two by a wide margin.

### split_duplex

From `fn split_duplex(n_bp: usize) -> (Positions, Vec<Vec<(usize, usize)>>)`.

One 12-bp duplex read as **two 6-bp stacks**, which is what a coaxial
junction actually is: the same helix, continuous in phase, with a nick.

Building two separate duplexes and translating one along `+z` does not
give a coaxial junction: it leaves the halves out of phase, so the
terminal base-pair midpoints sit on opposite sides of the orbit.

### let (pos, segs) = split_duplex(6);

From `let (pos, segs) = split_duplex(6);`.

The same split duplex with the second half displaced by one helix
diameter: still sequence-adjacent and collinear, but the ends are far
apart, so end separation is what rejects `coaxial`.

### let (a, apairs) = duplex(6, 32.73, 0.281, 0.7553, 81.39); //

From `let (a, apairs) = duplex(6, 32.73, 0.281, 0.7553, 81.39); // nts 0..11`.

A linker cannot be made by dropping pairs from the middle of
`split_duplex`, since that fixture numbers its strands as contiguous
blocks. Two separately-numbered duplexes with spare nucleotides between
them is used instead.

---

## `rnatwine-core/src/solve/klformed.rs`

### KL open/closed classification and the formed metric

Open/closed loop classification, and the formed-pose local relaxation.

`apply_formed_rest` and `retarget_welds` are not on the adopted path; `closed_loops`
/ `open_loops` are, deciding which loops the KL cage terms treat as travelling.

The KL-formed metric itself lives in
`crate::model::kissing_loop::kl_formed_report`. It is a twist-register test, not
a distance test — do not confuse it with the classification here.

`OPEN_LOOP_MAX_ANG` separates two well-separated populations of rung distances,
judged on the worst rung, so a partially zipped loop classifies as open.

### Weld retargeting

From `pub fn retarget_welds(`.

Recompute the loop-to-stem welds' rests from a FORMED pose. Not on the adopted
path.

A weld is an edge with exactly ONE endpoint inside a loop's unit. Edges inside
the unit keep their rests and edges outside are untouched.

**Idempotent by construction**: the new rest is read from `pos_formed`, which
is derived from the built coordinates and does not depend on the current rest
values, so applying twice is applying once.

### POSE_MAX_ITER

From `pub const POSE_MAX_ITER: usize = 200_000;`.

Iterations for the local formed-pose relaxation.

Must not be reduced below the true fixed point of the relaxation; a lower cap
yields unconverged, misleadingly plausible geometry.

### OPEN_AS_CLOSED

From `pub const OPEN_AS_CLOSED: bool = false;`.

Treat clasp welds like body-loop welds. **Default OFF.**

Must not be enabled: resting clasp welds on the contracted/formed pose worsens
weld deviation and causes abnormal solve termination.

### OPEN_APPROACH_FRAC

From `pub const OPEN_APPROACH_FRAC: f64 = 1.0;`.

How close to bring an open loop's halves before relaxing, as a fraction of the
gap. Python: `OPEN_APPROACH_FRAC`.

1.0 means "all the way to the control rung separation". Below 1.0 leaves the
loop partly open, which is the honest setting if the fold should do the last of
the work.

### k_control_rung_nm

From `pub fn k_control_rung_nm() -> f64`.

The control construct's rung separation, read from the model constants.

A function so the value is never hardcoded here — reads `model.kissing_loop`'s
constant, falling back to `KL_TARGET_NM`.

### for &i in &open_loops(pos_built, kissing_loops)

From `for &i in &open_loops(pos_built, kissing_loops)`.

OPEN loops too: their rung members may have been seeded onto a formed
reference, so their welds must be retargeted from that pose or the seed has
no effect on the relaxation.

### apply_formed_rest

From `pub fn apply_formed_rest(`.

Derive the formed pose and retarget the welds on it. Not on the adopted path.

Only the closed-loop route is ported: `SEED_OPEN_LOOPS` and `OPEN_AS_CLOSED`
are default-OFF and must not be enabled — see their doc comments.

### let n = 21;

From `let n = 21;`.

A hub node joined by many SOFT springs: the edge-based rule
`1/(4*k_max)` gives a step that diverges, the row-sum rule converges.
Build a star of 20 springs at k=5e4.

### let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0,

From `let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);`.

The pose relaxation's actual job: drive the freed subsystem onto its rest
lengths. A single spring is the sharpest check — the fixed point is known
in closed form, so a wrong step size or a sign error cannot hide.

### let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [40.0, 0.0

From `let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [40.0, 0.0, 0.0]]);`.

For a lone edge each node's row sum is `k`, so `step = 1/(2k)` and one
iteration moves each end by half the error, removing all of it. The pair
lands on its rest length in ONE step, so a capped run on one spring looks
converged.

### let n = 21; (2)

From `let n = 21;`.

A capped pose is NOT the formed geometry and must not be read as one.
Needs a genuinely iterative subsystem: a single edge converges in one
step (see the test above) and cannot show this. A hub joined to 20
neighbours takes many steps, because the row sum at the hub bounds the
step for the whole system.

---

## `rnatwine-core/src/solve/kllinker.rs`

### apply_linker: position-based classification invariant

From `pub fn apply_linker(`.

Retarget and stiffen the linker steps in place.

Not enabled on the adopted path; see the module docs.

Must run after model construction: edges are selected by matching on
stiffness value, so setting a module constant to a value another
population already uses would silently rescale that population too.

#### Classification is by position, not by rest length

Which of the two stretched steps is which is decided by index position.
Classifying on rest length is not idempotent: after one pass the long
step's rest is below the threshold that identified it, so a second pass
would reclassify it as the short step and collapse its length. Position
does not drift this way: the step adjacent to a loop nucleotide is always
the long one, by the same geometry that made it long.

### LINKER_K_SCALE

From `pub const LINKER_K_SCALE: f64 = 20.0;`.

Stiffness multiplier on the linker steps.

Takes k from 2631 to ~5.3e4 pN/nm, into the same decade as the cage terms
it resists rather than a decade below them.

### LINKER_REST_MIN_NM

From `pub const LINKER_REST_MIN_NM: f64 = 0.60;`.

Rest length above which a backbone step at a KL junction counts as a linker, nm.

Keyed on the rest length rather than index position, because linker length
varies by design, and on a threshold rather than equality, because a rest
may already have been retargeted by another term.

### LINKER_MAX_INDEX_GAP

From `pub const LINKER_MAX_INDEX_GAP: usize = 0;`.

How far from a loop nucleotide a stretched step still counts as its linker.

Must be 0: only the step that touches a loop nucleotide is retargeted.
Widening this also retargets unrelated stretched steps and must not be done.

### linker_steps

From `pub fn linker_steps(model: &ElasticModel, kissing_loops: &[KissingLoop]) -> Vec<usize>`.

Edge indices of the KL-to-stem linker steps.

Returns an empty list rather than guessing when the model exposes no rest
lengths, so a caller can tell "applied nothing" from a fabricated result.

### Module notes

From ``.

`<=` against a `usize` constant that is 0 is the same test as `==`,
and clippy's `absurd_extreme_comparisons` is a deny-by-default
correctness lint, so leaving it fails `cargo clippy` outright.

Written as `<=` with the threshold named because the constant is a
maximum: the predicate is "within LINKER_MAX_INDEX_GAP of a loop
nucleotide". Rewriting as `gap == 0` would state the current value
instead of the rule and would silently become wrong if the
constant were ever widened, which its docs forbid.

### let (mut m, kls) = linker_model();

From `let (mut m, kls) = linker_model();`.

The regression that cost a set of arms. Classifying on rest length made
the second pass collapse the long step to the short target; classifying
on position cannot.

---

## `rnatwine-core/src/solve/klregister.rs`

### Kissing-loop register and pose terms

Kissing-loop pose restraints: whole-unit register and half-to-half pose.

#### Why there are two terms and not one

Six rungs are independent two-point springs that constrain distances only,
not the two halves' relative orientation, so a hinged loop can sit closed
at one end and open at the other with the rung restraint not objecting —
twisting a half out of register can even lower rung energy.

`KLRegisterTerm` fixes this at the level of the whole 12-nucleotide unit
with one optimal Kabsch fit against a formed loop's pose. But a single
optimal fit can absorb a wrong half-to-half pose into its own rigid-body
degrees of freedom, so it under-reports exactly the defect it exists to
fix. `KLPoseTerm` exists to see the half-to-half error directly. Both
are on the adopted path, at `kl_register_scale = 8.0` and
`kl_pose_scale = 2.0`.

#### Rung gap cannot detect either term's failure mode

A loop can read "closed" on max rung gap while the bases point away from
each other rather than pairing. Judge these terms on twist and
half-half rotation, never on gap.

#### Do not average two half-anchored Kabsch fits, or weight interface points

Averaging two half-anchored fits breaks the envelope theorem used in
`KLRegisterTerm::energy_gradient`, producing wrong analytic gradients.
Weighting the interface nucleotides keeps the fit optimal but recovers
almost none of the hidden half-to-half error. See `KLRegisterTerm::targets`.

### Kabsch fit: 3x3 SVD via Jacobi sweep

From `pub fn svd3(a: [[f64; 3]; 3]) -> ([[f64; 3]; 3], [f64; 3], [[f64; 3]; 3])`.

A 3x3 SVD `A = U S V^T`, returning `(U, S, V^T)`.

Implemented as a one-sided Jacobi sweep: orthogonalise the columns of `A`
by Givens rotations accumulated into `V`; column norms are the singular
values and the normalised columns are `U`. Chosen over eigendecomposition
of `A^T A` because squaring halves working precision on small singular
values, which is where a near-degenerate KL template lives.

Singular values come back sorted descending with `U`/`V` columns permuted
to match. A zero singular value leaves an arbitrary but orthonormal `U`
column, filled by completing the basis, so `det(U)` stays meaningful for
the reflection fix.

### SVD zero-column completion via Gram-Schmidt

From `for k in 0..3`.

Complete any zero U column by Gram-Schmidt against the columns already
fixed, so U stays orthonormal and `det(U)` is meaningful.

A cross product of the other two columns is not enough: a rank-1 input
leaves two zero columns, and crossing two zero vectors gives zero.
Gram-Schmidt against a trial basis handles rank 3, 2, 1 and 0 uniformly.
Leaving `det(U) = 0` would silently disable the reflection fix in
`kabsch`.

### Register template construction and reference loops

From `pub fn register_templates(`.

Build the register template and the restrained-loop list.

`closed_factor` selects which loops are credible template SOURCES; it
must not exclude any loop from restraint. Every loop with at least 4
pairs is restrained regardless of separation — the pose claim holds at
any range, and loops that start far apart are exactly the ones these
terms reach.

`reference_kl` / `reference_pos` supply the source loop from a sibling
design when this one has no formed loop of its own; without them a
design whose only loop is open gets no pose restraint at all. Since the
template is only ever used as a rigid body, coordinates from another
design are as valid as coordinates from this one.

### One-sided pose fit gradient defect

From `let (pos, kls) = two_loop_design();`.

The one-sided form's analytic gradient on half A is not merely zero but
wrong: half A's coordinates enter the energy through the Kabsch fit that
produces `target_b`, and that fit is the argmin of the half-A residual,
not of this term's energy — so the envelope theorem does not apply and
`dtarget_b/d(half A)` cannot be dropped. The symmetric form has no Kabsch
fit in its energy at all.

### K_POSE

From `pub const K_POSE: f64 = K_REGISTER;`.

Base stiffness of the half-to-half pose restraint, pN/nm.

Must stay the same scale as `K_REGISTER` so neither restraint dominates
the other. The adopted `kl_pose_scale` is 2.0, giving `k = 60.0`.

### CLOSED_FACTOR

From `pub const CLOSED_FACTOR: f64 = 1.6;`.

A loop counts as CLOSED, and is a credible template source, when its worst
rung is within this multiple of the target width.

Judged on the worst rung, not the first — that is what distinguishes a
hinge from a formed loop.

### kabsch

From `pub fn kabsch(p: &[[f64; 3]], q: &[[f64; 3]]) -> ([[f64; 3]; 3], [f64; 3])`.

Rotation `R` and translation `c` placing template `p` onto target `q`.

The `sign(det)` reflection fix makes this a proper rotation: without it
the SVD can return an improper orthogonal matrix and the fit would mirror
the template.

Returns `(R, c)` with `R` row-major `3x3`, such that a template row `p`
maps to `p @ R.T + c`.

### RegisterTemplates

From `pub struct RegisterTemplates`.

Template geometry from a CLOSED loop, plus the loops needing it.

The template is the 12-nucleotide arrangement of a formed loop in this
same design, so the pose imposed is the design's own, never an invented
ideal.

### targets

From `pub fn targets(&self, pos: &Positions, n: usize) -> Vec<[f64; 3]>`.

Template placed on the current loop by a single optimal Kabsch fit.

Must remain a single optimal fit: `Self::energy_gradient` omits
`dtarget/dpos` on envelope-theorem grounds, which holds only because
the fit is optimal. An average of two half-anchored fits, or any
other non-optimal target, breaks that and must not be used.

### energy_gradient

From `pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>)`.

Energy and gradient.

The gradient is the plain harmonic `k * (x - target)`; the derivative
through the optimal `R` and `c` vanishes by the envelope theorem, which
holds only because the fit in `Self::targets` is optimal.

### KLPoseTerm

From `pub struct KLPoseTerm`.

Restrains the pose between a kissing loop's two halves toward the ideal spacing.

Uses the symmetric form: both halves feel the restraint, applied as pairwise
cross-half distances against the template's closed-loop geometry rather than
two independently Kabsch-anchored fits. Anchoring one half and restraining the
other puts zero gradient on the anchored half, so it cannot pull the halves
together and the loop settles at the wrong separation.

Twist is not restrained: closed-loop twist varies too widely to constrain.

### energy_gradient (2)

From `pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>)`.

Energy and gradient.

In the symmetric form this is a pairwise cross-half distance restraint with
an elementary exact gradient — no Kabsch fit is involved. Each length has
`1e-12` added as a guard against a zero-length pair.

### let a = [[1.0, 2.0, 0.0], [2.0, 4.0, 0.0], [0.5, 1.0, 0.0]];

From `let a = [[1.0, 2.0, 0.0], [2.0, 4.0, 0.0], [0.5, 1.0, 0.0]];`.

Coplanar points give a rank-2 H, which a Kabsch fit on a flat loop hits.
The zero U column must still be completed or det(U) is 0 and the
reflection fix is meaningless.

### let qm: Vec<[f64; 3]> = q.iter().map(|&x| [x[0], x[1], -x[2]

From `let qm: Vec<[f64; 3]> = q.iter().map(|&x| [x[0], x[1], -x[2]]).collect();`.

A mirrored target must NOT be fitted by a reflection: the sign(det) fix
is what forbids it, and dropping it would let the term "satisfy" a
mirror-image loop at zero energy.

### let (pos, kls) = two_loop_design();

From `let (pos, kls) = two_loop_design();`.

Pinned energy value is an independent check on `cross_rest` ordering:
a transposed (n_b, n_a) layout gives a different total on an asymmetric
loop, and no shape assertion would catch it.

---

## `rnatwine-core/src/solve/propeller.rs`

### Propeller term

Signed relative propeller rotation of two helical stacks about a crossover
shaft, restrained harmonically at the built value. Pivot and separation are
left untouched; this term prices one rotational mode only.

Propeller is deliberately soft: `propeller_scale = 0.25` against curl's 0.5,
so curl outprices propeller without silencing it. See
`crate::solve::curl::CURL_TO_PROPELLER_RATIO` for the comparison this pairing
is checked against.

The gradient is a finite difference over the four nucleotides defining the
two base-pair vectors (12 partial derivatives per crossover). The axis is
fixed at construction (`rec.axis`), so the finite difference and the analytic
derivative of the same energy agree to truncation error.

### Crossover minimum-stack-length constants

From `pub const MIN_STACK_BP: usize = 6;`.

Minimum stack length, bp, to restrain.

A short stack has no reliable axis: the base-pair-midpoint spiral dominates
any axis fit below about one helical turn.

This is a different floor from the other two crossover-derived terms and must
not be unified with them:

| term | constant | value |
|---|---|---|
| propeller (this) | `MIN_STACK_BP` | **6** |
| `crate::solve::curl::MIN_AXIS_BP` | axis fit floor | 8 |
| `crate::solve::crossover::MIN_STACK_BP` | centroid-arm floor | 8 |

### Propeller crossover record geometry

From `pub fn propeller_pairs(`.

One record per crossover: the two stacks, their reference vectors and rest angle.

The observable is base-pair vectors, not midpoints: a midpoint sits on the
axis, where azimuth is ill-defined. For each stack the base-pair vector
nearest the junction is projected perpendicular to the crossover shaft, and
the signed angle between the two projections is the relative propeller twist.

The shaft is the vector between the two closest base pairs (the rung of the
crossover itself, perpendicular to both helices by construction), not between
stack centroids, which depends on where each stack happens to begin and end
rather than on the junction.

Both base-pair vectors must be transverse to the shaft
(`TRANSVERSE_MIN_DEG`); among candidates that qualify, take the closest. If
only one vector is transverse, the azimuth of the other is measured about an
axis nearly parallel to it and is ill-conditioned. A crossover with no
qualifying pair is left unrestrained rather than restrained on an
ill-conditioned angle.

### SHAFT_CANDIDATES

From `pub const SHAFT_CANDIDATES: usize = 64;`.

How many closest base-pair candidates to consider when picking the shaft.

A cap rather than the full `n_a * n_b` grid: the transversality test below
rarely needs more than a handful.

### stack_axis

From `pub fn stack_axis(pos: &Positions, seg: &[(usize, usize)]) -> Option<Vec3>`.

Stack axis by a line fit to one-turn-smoothed base-pair midpoints.

Smoothing before the fit is required: raw base-pair midpoints spiral around
the axis. Averaging over 11 bp cancels the spiral.

This is a different axis routine from `crate::solve::junction::stack_axis`
(a screw fit) and from `crate::solve::curl::exact_axis` (a second-difference
null direction); each term uses the one it was calibrated with, and they must
not be unified.

### phi

From `pub fn phi(`.

Signed relative propeller angle for one record, radians.

A base-pair vector's sense depends on which strand the pair lists first, so
an otherwise identical geometry can read `phi` or `phi +/- 180`. Folding onto
`(-90, 90]` removes that split, making angles comparable across crossovers.

### let ratio = crate::solve::curl::K_CURL / (K_PROPELLER * PROP

From `let ratio = crate::solve::curl::K_CURL / (K_PROPELLER * PROPELLER_SCALE_WITH_CURL);`.

The recorded 22.5:1 ratio is BARE curl against EFFECTIVE propeller:
`K_CURL / (K_PROPELLER * PROPELLER_SCALE_WITH_CURL)` = 1400 / 62 = 22.57.
`curl_scale` is NOT applied to the numerator; applying it to both gives
11.28 and to neither gives 5.64.

### let (pos, segs) = propeller_fixture(11, 2.3, 0.0);

From `let (pos, segs) = propeller_fixture(11, 2.3, 0.0);`.

Unlike curl there is no frozen-axis approximation: `rec.axis` is fixed at
construction, so the finite-difference gradient and the exact derivative
of `e_batch` agree to truncation error.

---

## `rnatwine-core/src/solve/rigid.rs`

### Rigid-body stacks

Helical stacks as rigid bodies: six degrees of freedom each, with compliance
concentrated in junctions, crossovers and unpaired loops.

`helix_segments` is used by the model builder and by seam segmentation.
`RigidModel`, `build_rigid` and `relax_rigid` are reached from the fold only
through `seed_positions`, under `rigid_seed`, which is OFF by default.

The reduced solve minimises the **same** `ElasticModel` energy on the design's
own rests. It is a restriction of the full problem, not a second physics, which
is what makes the handoff test below an assertion rather than a tolerance.

Rigid moves rotate whole stacks: the reduced parameter vector is six numbers
per stack plus three per free nucleotide. Pre-aligning per nucleotide instead
tears backbones.

### Helical stack grouping

From `pub fn helix_segments(pairs: &[(usize, usize)], min_bp: usize) -> Vec<Vec<(usize, usize)>>`.

Group base pairs into stacked helical runs `(i, j), (i+1, j-1), ...`.

A run of `min_bp` or more consecutive pairs is one rigid stack; shorter runs
are dropped.

The `partner` map is one-directional (`i -> j` only, not symmetric): the
run-start test `partner.get(i - 1) == j + 1` asks whether `(i-1, j+1)` is a
pair in the list, not whether those two nucleotides are paired. A symmetric
map would additionally match pairs recorded in the other orientation and
merge runs that must stay separate. Duplicate keys: the last entry wins.

### so3_exp

From `pub fn so3_exp(w: Vec3) -> Mat3`.

Rotation matrix from a rotation vector (Rodrigues).

Below `|w| = 1e-9` uses the second-order truncation `I + K + K²/2` instead of
a normalised quaternion; callers must not swap in the quaternion form.

### build_rigid

From `pub fn build_rigid(`.

Wrap an `ElasticModel` so every helical stack becomes a rigid body.

`merge_stacked` fuses helices joined by a coaxial stack (no unpaired
nucleotide between them); `groups` merges stacks into domains, with stacks
absent from `groups` left as their own body.

`merge_stacked` tests sequence adjacency, so it reaches coaxial stacking only.
A domain of two helices held side by side by crossovers is not
sequence-adjacent and stays two bodies whichever way the flag is set: on the
largest panel design the body count goes 121 split to 65 merged, and both
settings seed per helix, not per domain. Whole-domain bodies are expressible
through `groups`; nothing in the crate supplies one, because the grouping would
have to name a design.

### seed_positions — the handoff contract

From `pub fn seed_positions(`.

Two energies, one function, one model: the fold's own `ElasticModel` is
evaluated at the built geometry and at the pose the reduced solve reached. The
reduced problem is a restriction of the full one, so a pose above the built
energy cannot be a better start — it is refused, `pos_built` is handed on, and
`SeedReport::accepted` says so. Never a tolerance: the comparison is `<=`.

The reduced solve runs on a **copy** of the model. No rest is recomputed from a
seeded iterate, no stiffness is scaled, and the case handed to the
continuations is the case they would have had.

`SeedReport` also carries the reduced-coordinate gradient infinity norm at
`q = 0` and at the handoff. That pair is the diagnostic the seed exists to
produce: a term resting at the built geometry has zero energy and zero gradient
there in the full coordinates, and this says whether rotating whole stacks about
their joints escapes that.

### What the seed measures, and why it is OFF

Measured on the ten-design acceptance panel with `RNATWINE_DESIGNS` set.

The reduced coordinates are **not** on a ridge. At `q = 0` the reduced gradient
infinity norm runs 1.9e5 to 2.2e8 across the panel, and running the reduced
solve to its own termination drops the energy by between two and six orders of
magnitude (from 1.2e5 to 5.1e2 on the smallest design; from 1.65e11 to 5.7e5 on
the largest). Collective coordinates therefore have a large descent direction at
the built pose, whatever the full coordinates' bending modes do.

That descent does not translate into better folds. The seed's own energy falls
monotonically with the budget; the final relax's metrics do not, they scatter.
On the one panel design whose domains do not reach position, sweeping the budget
over 5, 10, 25, 50, 100, 250, 1000 and to convergence gives final energies of
280k, 360k, 699k, 416k, 98k, 98k, 63k, 63k against 267k with the seed off — so
three of the small budgets are worse than doing nothing, and the ordering is not
the seed energy's ordering. A scatter like that is a seed choosing a basin, not
a seed removing a barrier.

At the reduced solve's own termination that design does improve on four of five
measures: energy 266704 to 63213, winding defects 18 to 0, covalent steps
outside the band after relax 135 to 64, curvature windows over
`CURV_CEILING_DEG` 420 to 165, and all 27 restrained loops stay formed with the
worst twist error falling 0.362 to 0.121 deg. It does not reach a minimum:
termination stays `abnormal` and the gradient ratio worsens, 9.33e-5 to 1.88e-4.
Hard clashes go 38 to 86.

Two designs are distorted instead, which is the staging distortion the upstream
README warns of. One ends 22x higher in energy (2118 to 47523) with a formed
loop driven out of register (gap 10.013 to 8.971 A, twist error 0.248 to 18.81
deg) and 6 hard clashes against 0. Another ends 8.5x higher (1704 to 14517) with
15 hard clashes against 6 and a gradient ratio of 4.09e-3 where it had a genuine
minimum at 3.22e-5. The remaining seven designs move by less than 0.5% in
energy, so the seed does not disturb a design that does not need it — it
disturbs designs that are shaped like the ones it is meant to help.

With the flag off the fold is bit-for-bit what it was before the seed existed:
the block is gated, and the coordinates are compared vertex by vertex.

---

## `rnatwine-core/src/solve/term.rs`

### Term accumulation contract

The **term interface**: what an optional physics term on
`crate::solve::ElasticModel` must provide.

Two properties of the accumulation are load-bearing, because floating-point
addition is not associative:

1. **Each term builds its own gradient and it is added whole.**
   `Term::energy_gradient` receives a **zeroed scratch buffer**, writes its
   own gradient into it, and the caller adds it in. A term accumulating
   directly into the shared buffer would fold its internal contributions into
   the running total one at a time, changing the last bits of the result.
2. **Term order is fixed** — `crate::solve::elastic::TERM_ORDER`. An
   itemisation summed in a different order does not reproduce the total
   bit-for-bit.

`energy_gradient` takes `&mut self` because some terms are stateful (a Verlet
list, cached eligibility groups), which makes the objective closure `FnMut`.
Such a cache is an optimisation, not different physics: a term must never
change its answer as a function of its own cache.

### energy_gradient

From `fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64;`.

This term's energy at `pos`, writing its gradient into `grad`.

`grad` is a flat `3N` buffer, **zeroed on entry**. Write into it; do not
read it or assume anything about other terms' contributions.

### per_vertex_energy

From `fn per_vertex_energy(&mut self, pos: &Positions, ev: &mut [f64])`.

Optional per-vertex energy split, for strain-density colouring.

Accumulate into `ev` (length `N`, **not** zeroed — it is a shared
accumulator). Default: contribute nothing.

Only stretch, bending and the point contact term split per vertex;
every other term must leave `ev` untouched.

---

## `rnatwine-core/src/solve/twist.rs`

### Twist stiffness derivation

From `pub const K_TWIST: f64 = (C_TORSION / RISE_NM) / (TWIST_OBS_GAIN * TWIST_OBS_GAIN);`.

Per-step twist stiffness, pN*nm/rad^2.

A stack of `n` steps twisted by `dphi_true` per step costs `0.5 (C/h)
dphi_true^2` per step. The observable moves by `GAIN * dphi_true`, so
calibrating in the observable's own coordinate needs `k = (C/h) / GAIN^2`.
Omitting `GAIN^2` makes the term too stiff by `GAIN^2`; it must not be
dropped.

### The two twist observables

From `pub enum TwistAxis`.

Which chord a step's rung rotation is measured about. Both observables
project the two rung vectors perpendicular to a unit chord `uhat` and read
`phi = atan2(uhat . (v1 x v2), v1 . v2)`; they differ only in the chord.

`midpoint` (the legacy observable, the one the Python references were generated
under) uses the chord between the
step's own two rung midpoints. A C1' rung midpoint sits 0.4-0.7 nm off the
A-form axis, so consecutive midpoints spiral around the axis and their chord
is tilted from it: on a built stem whose true twist is 32.3 deg/step this
observable reads 37.2. Only the gain matters for the energy, hence
`K_TWIST = (C/h) / TWIST_OBS_GAIN^2`.

`one_turn` (the default, and the adopted path) uses the chord between the midpoints `ONE_TURN_STEPS` = 11 steps
apart, centred on the step (`k-5 .. k+6`) and slid to stay inside the stack
(`one_turn_chord`). Eleven A-form steps are one turn, so the spiral cancels
along the chord and the observable reads true twist at unit gain (32.3 on the
same built stems; 32.73 on an ideal 32.73 deg/step helix). Its stiffness is
`K_TWIST_ONE_TURN = C/h` with no gain correction. A stack of 8-11 bp uses its
whole chord. `exclude_pairs` applies to the rung pairs, as in `midpoint`; a chord
end may be an excluded pair.

Stacks shorter than `MIN_ONE_TURN_BP` = 8 bp are too short for the spiral to cancel,
and were left unrestrained in this mode; on a lidded box design every stem that
relaxed to a ladder or flipped handedness was in that class, its end phases locked by
the cages and nothing pricing its twist. They are now restrained about their
**whole-stack chord** (first-pair midpoint to last-pair midpoint, every step of the
stack, `one_turn_chord` clamped to the stack) down to `MIN_SHORT_STACK_BP` = 4 bp,
with the observable's gain folded into the stiffness: `k_scale = 1 / gain^2` per step,
gain from `SHORT_STACK_GAIN` = [1.045, 0.973, 0.953, 0.969] for 4, 5, 6, 7 bp. The
gains are the mean per-step change read for a rigid 1 deg/step twist of an ideal
A-form helix (radius 0.9 nm, 32.73 deg/step); the per-step spread is 0.98-1.18 (4 bp),
0.87-1.08 (5), 0.88-1.06 (6), 0.94-1.00 (7), and the built helix reads
34.24 / 33.43 / 32.89 / 32.64 deg/step against 32.73. An 8-bp stack reads gain
0.995 (spread 0.97-1.04) and stays at unit gain, as does everything longer; a 3-bp
stack's two-step chord reads gain 1.158 and is left unrestrained, as `MIN_STACK_BP`
= 3 leaves it in the midpoint mode. The analytic gradient is the one-turn path with the
window clamped (tested against a central difference on 5- and 7-bp stacks). The
midpoint mode is untouched. On the reference panel the change reaches every KL design
but the five-loop one (which has 3-bp stacks only below 10 bp): 2 stacks of 7 bp on the
one-loop fixtures, 6 of 4-7 bp on the two-loop design, 10 on the four-loop design.

The report measures the same observable on every stack, restrained or not:
`analysis::report::stack_net_twist_deviation` sums the wrapped per-step change from built
to relaxed, and a stem whose |net| exceeds `WINDING_DEFECT_DEG` = 180 counts as a
`winding_defect` (a ladder or a handedness flip; a stem that flipped from +31 to -36
deg/step reads about -270). Printed on the stacks line of the CLI (`stacks disturbed
a/b, winding defects c`, with the worst net twist), in the run file
(`Summary::winding_defects`, `None` for older files), the GUI's metrics panel and run
list, and the A/B table.

Selected by the `twist_axis` flag; `TwistTerm::new` builds the midpoint form,
`TwistTerm::with_axis` either, and the pipeline calls `with_axis` with the flag's value. `twist_deg` and `deviation_deg` read the
term's own observable, so diagnostics and energy agree.

### The deposit twist band (`twist_band`, OPT-IN, shipped OFF)

From `pub const TWIST_BAND_UNDER_DEG: f64 = 4.10;`,
`pub const TWIST_BAND_OVER_DEG: f64 = 7.94;`,
`pub const K_TWIST_WALL`, `pub const TWIST_BAND_RAMP_WIDTHS: [f64; 3] = [8.0, 4.0, 2.0]`.

Unbanded, the penalty is an unbounded quadratic, so a full turn of unwinding is merely
expensive. The truss lets a step buy that unwind on the bend-sensitive diagonal, and
`K_DIAGONAL_BEND` = 8065 against the rung's effective `K_STACK * K_STACK_SCALE` = 7.5e4
prices unwinding a duplex 9.3x below unpairing it, which is the reverse of RNA's own
order. The band is the shape that inverts it.

**Where the band comes from.** Per-step twist of every in-stack base-pair step of two
deposited RNA origami, read with the derived axis (`model::helixfit::fit_segment`
Kabsch-aligns the ideal duplex; the axis is the rotation's third column), 391 steps:
median 33.176, sd 2.227, 1st/99th percentiles 29.075/41.116 deg/step. The band is that
central 98% interval about the deposit median, the convention
`pipeline::covalent_wall_band` uses for the covalent step envelope, applied the same way
as a deviation from each step's own rest. The spread is asymmetric — a deposited origami
duplex overtwists nearly twice as far as it undertwists — and that asymmetry is the
band's, not a second parameter: `twist_under_penalty` remains the only stiffness
asymmetry. Cross-checks: the model's ideal 32.730 sits 0.446 deg below the deposit
median, so centring on the ideal moves either edge by under half a degree; the free-dsRNA
thermal figure `sqrt(kT h / C_TORSION)` = 3.0372 deg/step is 1.35x narrower than the
undertwist half-width, so the band does not forbid a thermal fluctuation.

**Where the wall stiffness comes from.** `K_TWIST_WALL = K_COVALENT_WALL *
DIAGB_PER_TWIST_NM^2` = 19844 pN*nm/rad^2, 13.03x `K_TWIST_ONE_TURN`. Same rule as the
covalent wall's: a deformation leaving its deposit-derived envelope costs what unpairing
costs. `DIAGB_PER_TWIST_NM` = 0.514384 nm/rad is `d(diagB)/d(twist)` of an ideal A-form
step, the lever through which the twist coordinate reaches the rung, taken as a central
difference of the ideal duplex's own `diagB` rather than tabulated.

**Shape.** Inside the band the harmonic is untouched, bit for bit. Beyond it the
stiffness rises linearly in the overshoot, from `k` at the edge to `K_TWIST_WALL` one
half-width out, so the energy is a cubic in the overshoot and the join is C2 in value,
slope and curvature. No clamp and no kink: the gradient stays finite and smooth, which a
one-sided barrier with a jump in either does not (the curvature wall's failure). Both
observables are served by one construction: the band edge and the wall stiffness are
carried into a step's own coordinate by the observable's gain, as `k_scale` already
carries `k`.

**Continuation.** A width schedule, not a stiffness one, for the reason
`DUPLEX_REST_STAGE_FRACTIONS` is a distance schedule: what has to travel is a distance in
the band's own coordinate. Stage one's undertwist edge is `8 * 4.10` = 32.80 deg, 0.07 deg above
`AFORM_TWIST_DEG` = 32.730 — a step cannot undertwist further than its own twist without
counter-winding, so stage one bands nothing reachable — and each stage halves. Softening
the wall instead was measured and does not work: with the wall's excess scaled through
1e-3, 1e-2, 1e-1 the stages are the plain harmonic, the structure reaches the ladders inside
them, and restoring the full wall then finds every ladder step a quarter turn outside the
band; on the 4251-nt design that run exits its final relax after one iteration at grad
ratio 1.2e-2 with 21 ladder stacks.

**Why it ships off.** Ten designs x four arms (flags-off, band, `rigid_seed`,
band + `rigid_seed`), ladders counted as stacks whose median per-step screw rotation from
the derived axis is below 15 deg/step. Only ONE design has ladders at all: at flags-off
it has 10 (medians 6.99-13.68, stacks 17-44 bp, all crossover-braced) and 18 winding
defects; the other nine have none, and every design's BUILT geometry reads exactly
32.7300 deg/step on every step. On that one design the band makes every figure worse:
ladder stacks 10 -> 19, worst median 6.99 -> 0.83 deg/step, energy 2.67e5 -> 5.02e6, hard
clashes 38 -> 72, winding defects 18 -> 21, helical covalent steps past the 1.016 nm
deposit envelope 0 -> 104, rest-relative covalent steps out of band 135 -> 716, and the
final relax exits after one iteration at grad ratio 1.8e-3. On the nine ladder-free
designs it is near-inert: energies move in the fourth significant figure, every
previously formed loop stays formed, clashes are unchanged, and axis curvature is equal
or better (one design 9 -> 4 windows over 3.15 deg/step).

**The measured mechanism, and what would have to change.** The band is applied in the
term's own chord observable, and that observable over-reads undertwist on deformed
geometry. On the flags-off relaxed pose of the design with ladders, the one-turn chord
reports 83 steps more than 32.8 deg below their rest, down to -63.76 deg; the derived
axis reports NONE past -32.8 deg, with a worst of -31.93 and no step counter-wound. The
over-read is a median factor 1.48 and reaches 4.47, and it tracks chord length
(correlation 0.725 of |deviation| with chord length; those 83 steps sit on chords of
median 7.01 nm against the ideal 11 x 0.281 = 3.091). The chord is calibrated near ideal
geometry and these stacks are not near it, so the band's steep region prices readings the
calibrated observable says do not exist — which is why it tears the structure instead of
unwinding the ladders. A band that bites correctly needs the derived axis as the
observable, with a gradient through the Kabsch alignment, not the chord.

### Per-step twist angle geometry

From `pub fn phi_and_grad(pos: &Positions, step: TwistStep) -> (f64, [Vec3; 4])`.

Twist angle of one step, and `d(phi)/d(position)` for its four nucleotides.

The angle is `atan2(s, c)` with `s = uhat . (v1 x v2)` and
`c = v1.v2 - (v1.uhat)(v2.uhat)` — the signed rotation of the rung vector
about the local step axis `uhat`, the base-pair-midpoint direction.

Returns `(phi, grad)` with `grad` ordered `(a1, b1, a2, b2)`. `grad` is all
zeros at a degenerate step (see `TWIST_DEGENERATE_PERP_NM`): at a
singularity the force direction is undefined, not merely large, so a
reciprocal floor on `1/den` must not be used instead.

### Twist energy wrapping and C1 continuity

From `pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64`.

Energy, writing the gradient into a zeroed `3N` buffer.

The deviation is wrapped before it is squared, so a step whose twist
crosses `+/-pi` does not read as a full turn of error.

The asymmetric branch stays C1 at `d = 0`: both sides are `0.5 k d^2` with
different `k`, so only the curvature differs, not the value or slope.

### Module notes

Per-step twist restraint: each base-pair step rests at its built twist and
pays a harmonic penalty for deviation.

Without this term the stack truss has no torsional stiffness: an `n`-bp
stack built from rungs and cross-diagonals retains `n - 2` internal
zero-energy modes, one of which is coherent over/under-twist.

### TWIST_OBS_GAIN

From `pub const TWIST_OBS_GAIN: f64 = 1.4312;`.

Gain of the measured twist observable relative to true helical twist.

Reading twist between midpoint-to-midpoint axes rather than about the true
helical axis over-reads by this fixed factor. Only the gain affects energy,
not the absolute offset.

### MIN_STACK_BP

From `pub const MIN_STACK_BP: usize = 3;`.

Minimum stack length to restrain, base pairs.

A 1-bp "stack" has no step; 2 bp gives a single step whose local axis is
poorly defined.

### TWIST_DEGENERATE_PERP_NM

From `pub const TWIST_DEGENERATE_PERP_NM: f64 = 0.005;`.

Perpendicular rung length below which a step is degenerate and exerts no force, nm.

A base-pair rung's component perpendicular to the local helix axis is
nonzero in ideal A-form geometry. Below this threshold the rung is
effectively parallel to the axis, the twist angle about it is undefined,
and the analytic gradient diverges.

### TWIST_UNDER_PENALTY

From `pub const TWIST_UNDER_PENALTY: f64 = 1.0;`.

Asymmetry between under- and overtwist. `1.0` is the symmetric harmonic.

A multiplier on the undertwist side only, set empirically: undertwisting
opens backbone separation while overtwisting merely shortens the helix, so
the two sides are not physically equivalent.

### twist_steps

From `pub fn twist_steps(`.

Base-pair steps to restrain.

`exclude_pairs` drops any step touching a listed base pair — used for the
pairs of a kissing loop that has not closed yet, since welding such a step
at built geometry would prevent it from closing.

### TwistTerm

From `pub struct TwistTerm`.

Restraint on per-step twist, resting at the built geometry.

Harmonic by default; with `under_penalty > 1` the undertwist side is
stiffer, so a stack that must absorb a phase error prefers to overwind.

### energy_gradient

From `pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>)`.

Energy and gradient, allocating the gradient.

Convenience wrapper over `Self::accumulate`; the solver goes through
the `Term` trait, which passes a reused buffer instead.

### phi_and_grad_one_turn

From `pub fn phi_and_grad_one_turn(pos: &Positions, step: ChordStep) -> (f64, [Vec3; 8])`.

Twist angle of one step about its one-turn chord, and `d(phi)/d(position)`
for its eight sites, ordered `(a1, b1, a2, b2, lo_a, lo_b, hi_a, hi_b)`.
The rung sites enter only through `v1`, `v2`; the chord ends only through
`u = mid(hi) - mid(lo)`, each carrying `+/- d(phi)/du / 2`. On the edge
steps of a stack a chord end coincides with a rung pair; `accumulate` sums
the two slots into the shared site, as the chain rule requires. The gradient
is analytic and checked against a central difference to a scaled error
below 1e-9 of the gradient inf-norm.

---

## `rnatwine-pdb/src/kl.rs`

### Kissing-loop rigid-unit placement

Kissing-loop and bulge placement, and the whole-body rigid refit.

#### A kissing loop is placed as ONE rigid unit, from the library

Not per half, and not as a generated duplex. The 6-bp interface pairs drive
the superposition, so the loop keeps the library's own two-fold interface
geometry exactly and any discrepancy from the coarse trace appears
at the OUTER ends, where the KL meets its parent helix through a nicked
junction. A whole-body rigid transform cannot distort the interface at all —
by construction, which is what makes `refit_kl_bodies` safe to run afterwards.

### Kissing-loop motif backbone geometry

From `pub const KL_MOTIFS: [(&str, char, usize, usize); 10] = [`.

Kissing-loop motifs: `(library chain, first residue index, residue count)`.

Internal backbone bonds are O3'-P 1.58-1.62 A; the first bond in some
entries is an anchor superposition rather than a chain bond.

`stack_atoms` must **not** build these as ideal duplex stacks; the KL loop
geometry is a different object.

### KL unit chain identity

From `pub const KL_UNIT_CHAIN: char = 'K';`.

Chain K is the sequence-threaded KL unit.

All four bases at residues 2-12 with bit-identical backbone; residues 1 and
13 are single-type anchors. It must be placed as a whole continuous unit
(O3'-P 1.60 A, residues 2..12), never assembled from separate pieces.

### Kissing-loop body grouping rationale

From `pub fn kl_bodies(case: &RelaxationCase, pos_ang: &[Vec3]) -> BTreeMap<String, Vec<Vec<usize>>>`.

`kl_key -> [half_run, ...]`, grouped into WHOLE kissing loops.

A body is both halves of one KL. Transforming a body rigidly cannot change
its two-fold interface, which is why `refit_kl_bodies` is safe.

Differs from `kl_halves` in one way that matters: a run touching more than
one KL key is DROPPED here (`if len(keys) == 1`), where `kl_halves` takes the
first key found.

### KL reference unit construction

From `pub fn kl_reference_unit(`.

One rigid whole-KL reference object, in library geometry.

Built by placing chain K on both halves of a reference KL, taken from
whichever coordinates the caller passes.
Returns `(atoms_by_reference_index, (half_a, half_b))`.

Every base variant is kept, transformed into the reference frame: they share
backbone and sugar coordinates, so this costs 4 x 9 residues of storage and
lets the placer honour each target loop's own sequence. Building one
reference from a single loop's sequence and reusing it for all loops would
stamp that sequence's bases onto every KL, producing a pyrimidine ring
labelled A or G — a purine with no N9, which a viewer shows as a missing
glycosidic bond.

### KL rigid placement: formed-loop selection and relax_ends retraction

From `pub fn place_kl_rigid(`.

Place each formed KL as ONE rigid library unit, aligned on its interface.

Returns `(atoms, per_kl_report)`.

Skips loops that are not formed: a formed-KL template does not apply to a
loop the design leaves open, and forcing it there would invent an interface
that is not there.

#### The reference must come from geometry where the motif is actually FORMED

`kl_reference_unit` picks the tightest loop it can find; if all candidate
loops are open, the tightest available is still splayed and using it as the
"library reference" superposes an unformed pair onto a closed loop,
producing a coherent whole-unit placement that is offset from where the
coarse structure puts it, even though per-KL fit diagnostics report high
error.

So `pos_ang` is tried first and built geometry is the fallback, with the
candidate accepted only if some loop in it is actually formed.

#### `kl_relax_ends` is RETRACTED and defaults off

It fixes overlaps by breaking flanking-nucleotide-to-rung bonds instead.
Overlaps are a cost of the junction correction, not a bug to relax away.
The parameter exists only because it cannot be removed without changing the
signature; it must never default on.

### A:A bulge placement geometry

From `pub fn place_aa_bulges(`.

Place A:A symmetric bulges as one more A-form base pair.

The A:A bulge is coaxially stacked (partner separation 10.2 A, flanking
C1' at 9.9-10.1 A — a base-pair step), so it is generated as a 3-bp duplex
(last stack pair, A:A, next stack pair) and superposed on the flanking pairs
that are already placed, which forces the A:A into the helix's own register.

The pair's internal geometry is then replaced by the library template where
both designed bases are adenine: the anchors still set the frame, so the
bulge keeps the helix's register while carrying the motif's pair shape. The
template fit uses residue A only — superposing both template residues onto
both generated ones would let a least-squares fit reproduce the generated
separation and angle exactly, defeating the template.

#### Errors

Propagates the duplex builder.

---

## `rnatwine-pdb/src/place.rs`

### Stack arc length limit

From `pub const STACK_ARC_MAX_BP: usize = 11;`.

Longest stack, in base pairs, that `crate::export::export` fits as ONE bent
arc.

Above this the stack is cut into `ceil(len / 11)` pieces. 11 bp is one
helical turn, the minimum for a bend direction to be defined; a single
circular arc cannot follow a helix that curves substantially and the grid
search fails **silently**, which is why the cut exists rather than a warning.

### Hairpin motif chains

From `pub fn loop_motif_chain(n: usize) -> Option<char>`.

Hairpin-loop motif chain, by loop length.

Chain T is `AGAAAU` (a GNRA tetraloop) and chain U is `AUUCGU` (UUCG); each
is the loop PLUS its closing base pair, so superposing the closing pair onto
a stack's terminal pair places the whole loop.

### Base ring swap via glycosidic frame

From `pub fn swap_base_ring(`.

Replace a residue's base ring with `want`'s, keeping its sugar exactly.

Returns `None` if the swap cannot be done, so the caller keeps what it had
rather than emitting something broken.

#### Why the glycosidic frame and not the whole sugar

The monomer library is C1'-centred and every base is built on the same
glycosidic frame, so superposing the library monomer's sugar onto this
residue's and taking its base ring gives the right base in the right
orientation. The fit uses C1' plus its ring neighbours only, which keeps the
swap insensitive to pucker differences between the library monomer and a
motif residue.

Names are normalised to `'` before matching, then the caller's notation is
restored on the way out: `stack_atoms` indexes atoms in `*` form downstream.

### Stack atom placement and bend fitting

From `pub fn stack_atoms(`.

Full-atom coordinates for one helical stack, bent onto its relaxed trace.

Generates an ideal duplex of the right length, bends it with the same
bending machinery the elastic model uses, and superposes on C1'. Bend
magnitude and phase come from a grid search against the relaxed C1'
positions.

#### The bend axis sign

The bend axis direction is not determined by the SVD that finds it (its
sign is arbitrary); it is fixed instead by a deterministic rule: the axis
is oriented so that it points from the piece's first base pair toward its
last, a property of the data rather than of an SVD implementation.

Returns `(atoms_by_index, fit)` with atoms under `'` prime names.

#### Errors

Propagates the duplex builder and `apply_bend`.

### Non-canonical pair base substitution

From `let sa_chars: Vec<char> = sa.chars().collect();`.

Substitute the designed base on strand b wherever it is not a's complement.

`build_duplex` generates B as the Watson-Crick complement of A, which is
wrong wherever a stack contains a non-canonical pair whose partner's
designed base is not the complement: taking B wholesale would give it a
ring mismatched to its own glycosidic atom (e.g. a purine ring on an atom
set with no N9).

### Hairpin loop placement and sanity gate

From `pub fn place_hairpin(`.

Place a hairpin loop by superposing a library motif on the closing pair.

`loop_idx` are the unpaired nucleotides; `close` is the `(i, j)` pair that
closes them, which must already be placed. Returns an empty map when no
motif of that length exists, the closing pair is absent, or the sanity gate
below rejects the placement.

#### Every shared atom, not two C1'

Two C1' points fix only an axis. Superposing on every atom the motif's
closing pair shares with the placed pair (typically 20+) makes the fit well
conditioned and tightens the stem->loop bond.

#### The sanity gate

The fit uses only the closing pair, so nothing stops a motif landing on the
wrong SIDE of it — the loop is then internally perfect and in the wrong
place, and no backbone rotation can close its bonds afterwards. If the motif
contradicts the relaxed positions, decline and let the caller fall back to
per-nucleotide placement.

### Linker placement (no duplex, no torsion closing)

From `pub fn place_linker(`.

Place unpaired nucleotides between two placed neighbours.

A short inter-stack linker has no library motif and no partner, so there is
no duplex to generate. What IS known is the relaxed C1' position for each,
which carries the fold's own geometry. So a single monomer is superposed
per nucleotide: C1' onto its relaxed site, oriented so O3' points at the
next residue's P and P back at the previous residue's O3'.

This is deliberately **not** a torsion-closing backbone builder. The bond it
leaves is reported by `crate::repair::backbone_defects`, and that residual
is what decides whether more is needed.

#### Errors

Propagates the monomer lookup.

### Short paired-run placement via frame inheritance

From `pub fn place_short_paired_runs(`.

Place 1-2 bp paired runs by INHERITING the base frame of the helix they abut.

Returns `(placed, n_runs)`.

#### The defect this fixes

`stack_atoms` bails at `n < 2`, so a 1-bp run's nucleotides arrive here
unplaced and would otherwise fall through to the linker path, which has no
helical frame: the sugar lands roughly right and the base points anywhere.

#### Why inherit rather than generate

A 1-bp run has no axis — no second pair to define rise or twist — so it
cannot be its own duplex. But a lone base pair in an origami is not
free-floating; it stacks on one of the two helices it sits between. So the
frame comes from the nearest already-placed pair and the run is built as a
continuation: generate a 2-bp duplex, superpose pair 0 on the donor, carry
pair 1 across.

#### The donor must be chosen by DISTANCE, not by index

These lone pairs sit next to a crossover, so one index-neighbour can be far
away (across the crossover, a different helix) while the other is close
(the helix this pair continues). Choosing by index alone can pick the far
one and place the nucleotide too far from its coarse trace site. The 8.0 A
cut separates an ordinary backbone step from a crossover.

#### Errors

Propagates the duplex builder.

### Loop-out placement across the major groove

From `pub fn place_loop_outs(`.

Place single-A loop-outs that cross the major groove.

Each loop-out has no partner and a 17.2 A flanking C1' separation, so the
nucleotide is placed at its relaxed C1' with its base oriented to bridge
its two anchors: the stack on one side and the A:A pair on the other.
Consecutive loop-outs end up mutually aligned as a result, since they
derive orientation from the same anchor pair.

#### Errors

Propagates the monomer lookup.

---

## `rnatwine-run/src/discover.rs`

### Design loadability and template selection

Scanning a **folder** for designs, so the app can be pointed at a directory
instead of at one file of a triple.

Pure path-and-parse logic; nothing here touches egui or wgpu.

#### The one rule this module exists to enforce

**A design listed as loadable must actually load.** A design with no dE=1.0
entry and no closed pseudoknot helix in its dot-bracket structure fails
`build_case` unless a reference is
supplied, and `Design::loadability` answers that **before** the row is drawn.
The predicate is computed, not a name list, so a design nobody has tried before
is classified correctly.

#### How the reference question is answered

Not by a name list. `build_case` picks its KL template from a four-step
chain, and this module reproduces steps 2 and 4 — the two that decide whether
a *reference* is needed:

| step | source | reproduced here |
|---|---|---|
| 1 | `opts.template_from`, an explicit key | n/a — the browser never sets it |
| 2 | the first **closed** KL in this design | `TemplateSource::ClosedKl` |
| 3 | a KL from the reference design | this is what "needs a reference" means |
| 4 | a closed 6-bp helix off the dot-bracket string | `TemplateSource::DotBracket` |

Steps 2 and 4 use the same predicates as `build_case`: a KL is closed when
**every** pair is within 0.15 nm of `KL_TARGET_NM`, and a dot-bracket helix
is a candidate when its **mean** pair distance is within 0.15 nm of the same
target. If neither yields a template, step 3 is the only one left and the
design needs a reference. The predicate is therefore a property of the
design's own coordinates, and a design added to the registry tomorrow is
classified correctly without editing this file.

#### Cost

A scan reads each design's `.dat` (coordinates) and `.txt` (pseudoknot
block). It does **not** call `build_case`, build an elastic model, or fold
anything. Measured on the nine-design registry including its 2960-nt largest
member. The nucleotide count comes from the parsed configuration rather than a line count, because
the parse has already happened and `.dat` line counting would be a second,
independently-wrong way to compute the same number.

### Reference candidate ordering

From `pub references: Vec<ReferenceCandidate>,`.

Siblings in this scan that could donate a coarse template, for a design
that would otherwise fall back to the baked 3HT motif.

An override list, not a requirement: empty for a design with its own
closed loop, and legitimately empty for one without, since the baked
motif covers that case. Ordered deterministically (closed declared KL
before bracket-inferred helix, then smaller first, then by name) for a
stable listing; the first entry carries no endorsement.

### Reference candidate selection

From `fn attach_offers(designs: &mut [Design])`.

Offer each design that needs a reference a sibling from the same scan to
borrow a template from.

A candidate is a design in this scan that builds on its own and declares
at least one kissing loop. Among candidates, the smallest wins, then
alphabetical order to break ties; a closed declared loop outranks a
dot-bracket-inferred one. This is a default the user can override: the
browser shows the chosen sibling's name and the reference stays visible.

---

## `rnatwine-run/src/history.rs`

### A/B comparison metrics rationale

From `pub struct Comparison`.

The A/B between two runs.
All four solve metrics for both runs, the termination label for each, and
the per-KL gap and twist detail. Not energy alone, and not the `formed`
boolean alone: a loop can read unformed with every rung gap closed, so a
comparison that showed only the boolean could show two runs looking
identically broken when one had moved every gap.

### Energy delta comparability across flag changes

From `pub const ENERGY_NOT_COMPARABLE: &str =`.

Why an energy delta between two parameter arms is not a quality ranking.

Changing a physics flag changes the objective function, so the two energies are
minima of two different functions and their difference measures nothing about
the structures. Rescoring both relaxed geometries under one common objective can
reverse the sign of the delta, so a user reading the raw number can rank the
arms backwards. The metrics above the energy row do not have this problem: a
clash count and a rung gap measure a geometry, not an objective.

---

## `rnatwine-run/src/loader.rs`

### Bulged kissing-loop recovery

From `pub fn detect_bkl_units(`.

Recover undeclared bulged kissing loops from the design's dot-paren.

Some pseudoknot helices in the structure string are not covered by any dict
entry; their base pairs still reach `case.pairs` and `case.edges` as ordinary
base pairs and are restrained as such, so they must be recovered separately
or they render indistinguishably from ordinary rungs.

The detector is structural (one half stem-flanked, the other not); the
geometric quantities it returns are corroboration for display, not the
classification criterion.

Returns an empty vector when the structure line is absent or unparseable;
this is the normal case for a design with no bKLs and must not be an error.

---

## `rnatwine-run/src/params.rs`

### k_rep and CapsuleContact

From `pub const K_REP_CAVEAT: &str =`.

Why `k_rep` is shown as a diagnostic and never as a "repulsion" slider.

It reaches the solved energy only through the capsule term's cylinder
stiffness. The point term it also feeds is not attached to `case.model`,
so a control labelled "repulsion" would change something other than
what the label promises. `CapsuleContact` is the only steric term in the
adopted solved energy.

---

## `rnatwine-run/src/scene.rs`

### Bond classification and KL formed test

The renderable model: a solved `RelaxationCase` plus its report, reduced to
per-nucleotide scalars and a classified bond list.

This module owns every decision about what the picture means; the renderer
below it knows only about spheres and cylinders.

`BondKind` has five variants because base-pair rungs and kissing-loop
outcomes must be visually distinct from ordinary backbone:

| kind | colour | meaning |
|---|---|---|
| `Backbone` | ramp | the chain itself |
| `Crossover` | green | a covalent step that jumps helices |
| `Rung` | grey, thin | a base pair — structure, not chain |
| `KlFormed` | blue, thick | a KL that passes the twist-register test |
| `KlUnformed` | red, thick | a KL whose gap closed but whose register did not |

`kl_formed` is a 5-degree twist-register test, not a distance test: a loop
whose rung gap has closed can still fail on register. `KlUnit` therefore
carries gap and twist error alongside `formed`, and `KlUnit::failure_mode`
distinguishes registration failure from travel failure so the two
populations are never collapsed or averaged together.

### Bulged kissing loops (undeclared pseudoknots)

From `Bkl,`.

A bulged kissing loop recovered from the dot-paren by `detect_bkls`
rather than declared in the pseudoknot dict.

A design can carry pseudoknot helices that belong to no declared KL. Their
pairs are in `case.pairs` and `case.edges`, so the model restrains them as
ordinary base pairs; without this class they also *draw* as ordinary rungs,
visually identical to the duplex rungs around them.

### Bulged kissing loop vs KlUnit

From `pub struct BklUnit`.

One bulged kissing loop recovered from the dot-paren rather than declared in
the pseudoknot dict.

Distinct from `KlUnit`: a bKL is not in `case.kissing_loops`, carries no
`KlDetail`, and therefore has no `formed` boolean and no twist-register
test — `report::check` never scores it.

### Truss strain vs total energy (per_vertex split)

From `pub fn strain_caveat(&self) -> String`.

The label that must accompany any strain colouring.

The `per_vertex` split is **not** a partition of the total energy: only
stretch, bending and the point contact term are split per vertex, so
every other term contributes nothing there and `per_vertex.sum() <
energy`. The colouring shows *truss* strain, not total strain, and the
caption must state this rather than implying the colours sum to the energy.
