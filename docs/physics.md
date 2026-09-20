# Physics notes

Unit conventions and where each boundary sits, the tuned constants and what they were
fitted against, and the upstream behaviours reproduced deliberately.

---

## `rnatwine-core/src/analysis/validate.rs`

### Why the built geometry is judged against absolute limits and not against rest

`solve::elastic`'s covalent wall follows each edge's own `rest_len`, because a retargeted
bulge, crossover flank or motif-rested step is a measured length the wall must not contest
(see the `solve/elastic.rs` note below). The consequence is that a step the design tool
drew at 2.33 nm carries a 2.33 nm rest and the wall reads it as satisfied: no
rest-relative test can see it. The validator therefore scores the same coordinates against
absolute limits, which is what makes "design-placed" a measured set rather than an
assertion — an exported backbone defect either sits on a step the input already put outside
these limits, or it is the model's or the exporter's to answer for.

Three classes, all on the centre-of-mass footing, all judged on `pos_built`:

- `unreachable_linker` — a covalent step longer than one nucleotide step can span.
- `compressed_step` — a covalent step below the covalent floor.
- `malformed_rung` — a base pair whose rung departs from the A-form value.

### Reach limits

From `pub const REACH_INTRA_NM` and `pub const REACH_CROSSOVER_NM`.

Longest covalent step accepted, nm: `units::COVALENT_STEP_UPPER_NM` (0.75) for a step
inside one helix, a loop or a linker, and `units::CROSSOVER_REST_NM + 3 *
units::CROSSOVER_REST_SD_NM` (1.118) for a step the build classes as helix-jumping.

Two limits because the deposits hold two populations. Pooling every consecutive-residue
step of the two deposited origami (4.08 A cryo-EM; 544 and 720 residues, 1262 steps) on
the mass-weighted heavy-atom footing and setting aside the 36 whose coarse counterpart is a
crossover leaves 1226 steps at median 0.508 nm, 99th percentile 0.699 nm and 99.5th
0.742 nm, with 6 above 0.75 nm and a maximum of 0.910 nm. The 36 helix-jumping steps are a
separate mode: 0.786-1.044 nm, mean 0.879 +- 0.054, which is the bottom of the 0.881-0.964
per-deposit range `CROSSOVER_REST_NM` was pooled over. A single limit would therefore
either read every crossover as unreachable or admit any linker.

`COVALENT_STEP_UPPER_NM` is the 99.5th percentile of the intra-helical population rounded
up, so it admits the longest step a real structure is known to make without a helix change:
the step from the second 5' flank nucleotide into the first loop nucleotide of a kissing
loop, `model::kl_motif::KL_MOTIF_FLANK_STEP_INTO_LOOP_NM` (0.715 nm mean, 0.683-0.754 nm
over the eight loop halves of the deposit). It is an envelope and not a hard ceiling: 6 of
the 1226 deposit steps exceed it and the pool reaches 0.910 nm, so a step flagged just
above 0.75 nm is one the deposits make in under 1% of cases, not one that is geometrically
impossible. Read the reported length, not only the count.

The crossover limit is a three-sigma envelope rather than a percentile, since 36 steps do
not support a 99th percentile, and it takes its mean and spread from `CROSSOVER_REST_NM`'s
five-deposit pool rather than from the two deposits above: 1.118 nm sits above the 1.111 nm
the design tool draws every crossover at, where the two-deposit subset's own three-sigma
(1.041 nm) would flag every one of them.

A step whose two nucleotides pair into non-adjacent partners but which the build does not
class as a crossover is a coaxial seam — the two base pairs share one helical axis
(`units::COAXIAL_STEP_MID_NM`, `units::COAXIAL_STEP_RUNG_DEG`) — so the intra-helical
limit is the right one for it. The step's pairing topology is reported beside its class in
every row, so the two can be separated without rerunning.

### Covalent floor

From `pub const STEP_FLOOR_NM`.

Shortest covalent step accepted, nm: `units::COVALENT_STEP_LOWER_NM` (0.40), the 1st
percentile of the same 1226-step deposit pool (12 steps below it, minimum 0.346 nm).
Applied to every class: nothing about a helix change raises a step's floor. Unlike the
reach, the floor is not stratified because the two populations share it — the 36
helix-jumping steps have their own minimum at 0.786 nm, well clear.

### Rung target and tolerance

From `pub const RUNG_TARGET_NM` and `pub const RUNG_TOL_NM`.

Rung length of an A-form base pair on this footing, nm, and the accepted departure:
`units::KL_TARGET_NM` (1.0222) and 0.02.

The tolerance is the largest departure a deposited base pair shows on this footing:
0.0141 nm over the six loop rungs of `model::kl_motif::KL_MOTIF_COM_SITES_NM` and
0.0195 nm over its four stem-terminal pairs, rounded up. Chosen this way it cannot report a
real pair as malformed, and a design that draws every rung at the target scores zero by
construction. Base pairs of a kissing loop judged open at build carry no rung edge and are
not judged: their built gap is the openness the solver has to close, not a malformed rung.

### The acceptance test

`parse_export_steps` and `scoreboard` join an external per-step export diagnostic against
the built-defect table by nucleotide pair. Every exported backbone defect must sit on a
built defect; the residual is the count the exporter work is measured against. A defect
whose step carries no built step defect but one of whose nucleotides sits in a malformed
rung is counted apart, so the strict number is never inflated by a nearby rung.

---

## `rnatwine-core/src/io/pyfurnace_pk.rs`

### KL spring constant scale

From `pub fn stiffness_pn_per_nm(&self, bond_range_nm: f64) -> f64`.

Per-KL spring constant from the annotated free energy, `k = 2|E| / d^2`.

This scale pulls hard enough that no bonded network resists it and the
nearest short stem telescopes instead of the arms bending; treat as an
upper bound. `crate::units::K_KL_PHYSICAL` (60 pN/nm) is used instead.

---

## `rnatwine-core/src/io/top.rs`

### Legacy topology reader: base-only token bug

From `let p = write("legacy.top", "3 1\n0 G -1 1\n0 A 0 2\n0 U 1 -1\n");`.

Reproduces an upstream bug: must not be fixed. The new-format branch
keeps the base-only token `G` from the legacy line `0 G -1 1`, returning
a one-character sequence instead of running the legacy loop.

### Legacy topology reader: line-2 re-filtering

From `let p = write("legacy_x.top", "3 1\n0 X -1 1\n0 A 0 2\n0 U 1 -1\n");`.

Legacy branch runs only when line 2 has no all-base token. It then
iterates lines[1:], which still includes line 2, filtered by its own
ACGUT check; the first nucleotide is lost either way.

---

## `rnatwine-core/src/model/build.rs`

### Built-span crossover retarget constant

From `pub const CROSSOVER_REST_BUILT_NM: f64 = 1.111;`.

`units::CROSSOVER_REST_DEPOSIT_MAX_NM` = 1.044 nm is the longest crossover span either
deposit on hand contains, re-measured independently from PDB 7PTQ chain C (16 crossovers)
and PDB 7PTL chain B (20) over mass-weighted heavy-atom centres of mass: 36 steps, pooled
mean 0.879 +/- 0.054 nm, median 0.886, range 0.786-1.044, reproducing the two-deposit
figures above and, in the same pass, the covalent per-deposit medians 0.506 / 0.510 nm
that `COVALENT_STEP_MEDIAN_NM` was set from. The other three deposits `CROSSOVER_REST_NM`
pools over are not present as files, so 0.920 +/- 0.066 nm cannot be re-derived here and
1.044 nm is a floor on the true pooled maximum rather than the pooled maximum.

`crossover_rest_target = "deposit"` rests a retargeted step on `CROSSOVER_REST_NM` and
gates at `CROSSOVER_REST_DEPOSIT_MAX_NM` instead of resting it on the design tool's own
1.111 nm span behind the 1.15 nm gate, and additionally requires the two partners to be
non-consecutive so the rule reaches a helix-jumping step rather than a long step inside
one helix. It is MEASURED INERT on the eight-design panel: `correct_crossover_rest` fires
on no step there under either target, because every step the edge classifier labels
`Crossov` already rests on `CROSSOVER_REST_NM` — 8 / 16 / 20 / 56 / 56 / 56 edges over the
six designs the seam diagnostic supports, relaxing to 9.145-9.407 A, inside the deposited
0.786-1.044 nm range on every design — and every crossover-class step it does not label is
built at a span below 1.044 nm. The 1.111 nm figure describes the BUILT input, not any
rest length on the adopted path.

Rest length assigned by `correct_crossover_rest` to an over-long crossover step, nm:
the PyfuRNAce built span.

Not the ordinary backbone length: the deposited 6HB's O3'-P bond is 1.61 A across the
C1'-C1' range, so a long crossover is a rotation of the sugar, not a stretched chain.
Distinct from `units::CROSSOVER_REST_NM` (0.920 nm), the deposit value every
crossover-class edge rests on under `crossover_rest_source = "deposit"`; there the
retarget finds nothing to do, because every crossover edge already rests under
`CROSSOVER_REST_MAX_NM`.

### Crossover rest-length retargeting criteria

From `pub fn correct_crossover_rest(`.

Retarget backbone steps at strand crossovers to a physical rest length.

Rest lengths come from built geometry; a crossover's backbone step can be held
2-3x too long (e.g. an O3'-P step near 1.60 A read as 3.65 A) through every
relaxation at `K_BACKBONE`. Retargeted only when index-consecutive, longer than
`CROSSOVER_REST_MAX_NM`, and both ends paired (unlike a bulge step, which touches
an unpaired nucleotide) — never by comparing to an expected length, since that
length varies by design family.

Returns the records of steps retargeted.

---

## `rnatwine-core/src/model/helixfit.rs`

### AFORM_RISE_NM vs RISE_NM

Fitting a helical stack to an ideal A-form duplex and rigidly aligning it to a design's coordinates.

`calibrate`'s least-squares refinement of the five shape parameters is not
ported; `fit_segment` uses fixed parameters instead.

`AFORM_RISE_NM` here (0.2800) is the ideal-duplex generator's rise for PDB
placement, distinct from `model::stacking::AFORM_RISE_NM` and
`solve::twist::RISE_NM` (0.281), the A-form step the energy terms are
calibrated against. Must not be unified: doing so changes either the
exporter's geometry or the solved energy.

### The derived duplex rest lengths

From `pub fn duplex_rests(p: HelixParams) -> DuplexRests`.

The three rest lengths that define a base-pair step - the rung `i -> j`, the
twist-dominant cross-diagonal `i -> j-1` and the bend-sensitive `i+1 -> j` - measured on
`ideal_duplex` rather than tabulated, so they follow the five shape parameters instead of
drifting from them. At `HelixParams::default` they read 1.022147 / 1.267775 / 0.832680 nm.

The function exists because `build_elastic` otherwise takes all three from the input
coordinates, which makes them properties of the exporting tool: a declared pair the
exporter placed 5.4 nm apart is rested 5.4 nm apart, and relaxation then preserves the
error exactly instead of closing it. `duplex_rest_source = "aform"` substitutes these
values for every declared pair.

Three independent checks that the values and the footing agree:

- the rung against `units::KL_TARGET_NM` (1.0222), which is reached by the unrelated
  route of the formed kissing-loop separation: the difference is -5.3e-5 nm. The unit
  test holds it within 1e-3 nm and prints the measured figure; a failure means the
  coarse-site footing moved and must not be absorbed by widening the bound.
- `analysis::validate::RUNG_TARGET_NM` is that same constant, so a pair resting here is
  a pair `validate` scores as well formed.
- a healthy exported stack measures 1.0222 / 1.2678 / 0.8326 nm, so under `"aform"` a
  well-built pair moves by ~1e-4 nm and is left where it was.

The construction is the coarse duplex, not `model::aform`'s all-atom screw: `aform`
carries the A-form twist (32.73 deg, the same value `AFORM_TWIST_DEG` uses) and rise, but
places atoms, and the coarse site's offset inside a residue frame is not one of its
constants. Measuring the ideal on the C1' atoms of the embedded monomer library and
mapping them with the `kl_motif` footing map instead reads 1.0614 / 1.2957 / 0.9116 nm,
0.03-0.08 nm away, because that map was fitted on the deposit's own helix radius; the
deposited kissing-loop motif on the same footing reads 1.025-1.036 / 1.290-1.315 /
0.807-0.846. Neither is the exported duplex, and `ideal_duplex` is.

---

## `rnatwine-core/src/model/kissing_loop.rs`

### Kissing-loop interface brace stiffness

From `pub const KL_STEM_K: f64 = 5.0e4;`.

Stiffness of KL-to-stem interface braces, pN/nm.

Calibrated to A-form helix rigidity, not the max available stiffness: at `K_STACK`
(3.0e5) the interface would be ~11x stiffer than the helix interior.

### K_KL_PHYSICAL vs derived stiffness

From `pub fn stiffness_note() -> &'static str`.

Why `K_KL_PHYSICAL` is documented as 30 pN/nm while the live constant is 3.0e4.

The two readings are recorded side by side in `units::K_KL_PHYSICAL` /
`units::K_KL_ENERGY_DERIVED`; this module uses the live 3.0e4.

---

## `rnatwine-core/src/model/kl_motif.rs`

### Why the motif is on the centre-of-mass footing

The Phase-1 motif was measured on C1' atoms; the truss sites are oxDNA centres of
mass, which sit at 0.93 of the C1' radius and 0.032 nm along each strand's 5'->3'
direction from it (measured on the stems both structures share). Baking C1'
distances into a COM cage would ask the loop for a 1.053 nm rung and a 0.905 nm
radius where the surrounding stems are built at 1.022 and 0.755; the converted
motif asks for 1.029 and 0.842 instead. Three quantities therefore disagree on
purpose and are all recorded: `KL_TARGET_NM` (1.0222, the export's stem rung),
`rung_nm()` (1.029, the deposited loop's COM rung) and the C1' rung (1.053).

The formed test's observable, the unsigned angle between rung vectors, is not the
twist about the axis: it also sees each rung's tilt out of the plane normal to the
axis. The footing map tilts every rung equally, so the motif's reference profile
under that observable (133 deg at rung 6) is below both its own twist about the
axis (157 deg) and the C1' profile (140 deg). Scoring a COM-caged loop against the
C1' profile would read a perfectly formed loop as 5.7 deg RMS off.

### Why every loop is caged, closed at build or not

The motif is the KL geometry authority for the whole case: the cage rests, the
register/pose template, the formed test's profile and its gap target all come from
the same coordinates. A loop that measures closed at the built geometry (every rung
within 0.15 nm of 1.0222 nm) is closed only in distance; its coarse-built twist reads
about 7 deg off the motif profile and 0.06 A short of the motif rung, and the formed
test — a 5-degree register test — fails it. Caging only the open loops therefore made
a design's outcome depend on how closed its export happened to be: a design with
every loop pre-closed read 0/N formed while a sibling with the same loops built open
read N/N. Under the motif every loop is caged, and a closed loop's built rung and
diagonal stack edges are omitted rather than kept alongside: kept, they would pull
the 16 shared pairs toward the coarse rests at the stack stiffness (`K_STACK` after
`k_stack_scale`) against the cage's `K_KL_PHYSICAL`, settling at a geometry that is
neither the built one nor the motif's; duplicated, they would double the stiffness on
those pairs. Caging a pre-closed loop costs energy where the built stems
disagree with the motif's stem placement (the weld cage), exactly as it already did
for a loop built open; the two populations now carry the same restraint set and their
energies are comparable per loop.

### Why the flanks are motif sites and their steps take the motif's rest

The three unpaired nucleotides between each loop half and its stem are not disordered
linker: in the four deposited 7PTQ loops they sit within 0.35-0.63 A of one another
after the loop superposition, tighter than the stem-terminal pairs the weld cage
already holds. Left out of the cage they were held by two `K_BACKBONE` edges between
rigidly caged neighbours — the softest members in the lattice, in the one place the
cage pulls hardest — and became the longest backbone edges of every design with
kissing loops. Caging them at the loop's stiffness against loop, stem and flank sites
removes the escape with no new stiffness constant.

The deposits also show that the step from the second 5' flank into the first loop
nucleotide is 0.71 nm in every loop, a real conformation 0.2 nm longer than the
helical backbone rest. A cage that places the two nucleotides 0.71 nm apart while the
backbone edge between them wants 0.51 stores 0.2 nm of strain at 2631 pN/nm on every
loop for nothing, and the covalent wall would then punish the molecule's own geometry.
So a covalent step between two motif sites is rested on the motif distance and keeps
that one edge (no second edge, so no pair is restrained twice), the bending triples
over three motif sites rest at the motif's angle for the same reason, and the older
library retargets of those steps (`bulge_rest`, `crossover_rest`, fitted on another
footing) stand aside for them. One authority per member; the deposit's.

For the branched motif only the flanks the two 8TVZ instances agree on are caged; the
hairpin's first 5' flank differs by 4.6 A between them and is left to the chain.

---

## `rnatwine-core/src/model/bkl_motif.rs`

### Why a branched kissing loop gets its own motif

A bKL kisses a hairpin loop to a 7-nt bulge in an otherwise continuous helix, and the
deposited structure (PDB 8TVZ, two instances agreeing to 0.44 A on the loop) says the
loop itself is KL-like — every rest family within 0.060 nm of the 7PTQ motif — while
everything around it is not. The helix 3' of the bulge continues the loop axis (170
deg) as a KL stem would; the helix 5' of it leaves at 118 deg, kinking the "continuous"
helix by 69 deg at the bulge. Under the KL motif the bulge half has no stem the stem-J
rule can find, so the loop was welded on one side only, and the formed test scored it
against a profile it does not follow: the bKL reads 0 / 32.8 / 63.4 / 93.9 / 125.6 /
146.6 deg under the test's observable against the KL's 133 deg at rung 6, a 5-6 deg RMS
miss for a perfectly formed loop, against a 5 deg pass bar. The branched motif supplies
the cage, the register/pose template, the profile and the gap target (1.004 nm) from
one set of coordinates, as the KL motif does for a KL.

### Why the branch is caged softly

The two deposited instances place the hairpin stem to 0.55 A and the coaxial helix to
1.66 A of each other but the branch helix to 2.44 A: the 118 deg angle is what the
deposit supports, its exact pose is not. A harmonic restraint whose target carries
variance sigma^2 should carry stiffness proportional to 1/sigma^2, so the 78 edges that
touch a branch site take `K_BKL_BRANCH = K_KL_PHYSICAL * (0.44 / 2.44)^2 = 975.5
pN/nm`, roughly 30 times softer than the loop cage. Together they still lock the branch
angle — 78 distances to 20 other sites over-determine a rigid body's six degrees of
freedom many times over — but a branch helix the design's own stems, crossovers and
capsules pull elsewhere pays a loop-site-scale cost only for a 5.5-fold larger
displacement. The value is off-round on purpose: the pipeline selects edges by stiffness
in places (`K_STACK` after `k_stack_scale`, `K_KL_PHYSICAL` for the diagonal boost) and
975.5 sits outside every match window.

The 5.94 A deposit places the C5 terminal pairs 5-9 A from where a PyfuRNAce export
builds them (the export hangs C5 off the junction at 118-129 deg with a different axis
offset), so on a bKL design the branch cage starts far from rest. That is the term
doing its job, and the energy it costs is comparable per loop across the branched
population; it is also a stiff, frustrated start against the design's built-geometry
terms, and on the one 2.5-knt bKL design in the registry the L-BFGS-B line search gives
up on the adopted path where it converged without the branch edges. The termination is
reported as `abnormal`, not tuned around.

---

## `rnatwine-core/src/model/stacking.rs`

### Reproduced axis-tilt defect in fixture rise values

From `let mean = rise.iter().sum::<f64>() / rise.len() as f64;`.

PARITY VALUES, not ideal ones. The reference series is
[0.290594, 0.276581, 0.263700, 0.256041, 0.256038, 0.263690, 0.276568,
 0.290582, 0.301283, 0.305272], mean 0.27803490188353486.

The per-step spread (0.256 to 0.305 against a true 0.281) is NOT noise:
`stack_axis` lands 4.47 deg off this fixture's true +z axis — its
documented bias, the reason for domain rule 7 — and projecting a spiral
onto a tilted axis gives a periodically varying step. The MEAN is close to
0.281 * cos(4.47 deg) = 0.2801, so the observable is doing what it claims;
it is the axis that is imperfect, and reproducing that is the requirement.

---

## `rnatwine-core/src/model/stacking.rs`

### Why a design-coaxial seam is a stack step and not a junction

A nick in one strand of a continuous duplex does not change the stacking: the base pair
on either side of it stacks like any other step, and the coarse model should hold it like
one. The builder's segments are an indexing artefact (a run of `(i, j) -> (i + 1, j - 1)`
pairs), so a seam between two segments that are stacked end to end at build is a stack
step the model was missing, not a flexible junction. Left as one backbone edge and a
300 pN/nm strut it was the cheapest place in the lattice to absorb strain — ten of the
flexible-lid box's 57 seams hinged after the relax, while its interior steps stayed
within 0.04 nm of rest. Giving the seam the interior step's members (both diagonals,
the missing bending triples, the twist step and the one-turn chords across it) at the
same stiffness removes that escape without adding a new stiffness constant; the seam
rests on its own built geometry, so an already-relaxed design pays nothing at build.

The coaxial-junction strut and the seam braces are left in place: the strut is two
orders softer than the diagonals and harmless, and the braces act on pairs outside
segments, where no seam is found.

---

## `rnatwine-core/src/pipeline.rs`

### KL diagonal stiffness boost ordering

From `if let Some(scale) = flags.kl_diag_scale`.

── the x4 KL-diagonal stiffness boost ──

Runs at the end of the KL work: the two rescales above match edges by
value, and `K_KL_PHYSICAL` collides with one of those match values.
Applying the multiplier during construction would make the edges arrive
an order of magnitude lower than asked for.

The delivered stiffness is read back off the model into the report
rather than computed as `K_KL_PHYSICAL * scale`, the standing rule for a
stiffness arm on this project.

---

## `rnatwine-core/src/solve/elastic.rs`

### Why the covalent step gets a wall and not a stiffer spring

A backbone step is a phosphodiester linkage: its centre-of-mass length in deposited RNA
origami spans 0.35-0.91 nm, with the helical steps in 0.38-0.62 nm and only the loop,
flank and linker steps reaching further (`units::COVALENT_STEP_*`). The harmonic
`K_BACKBONE` (2631 pN/nm) is the softest class in the lattice and is fitted to the
helical population; raising it would stiffen every helix. The wall (`WallBand`) leaves
that spring alone inside `[rest - 0.11, rest + 0.24]` nm and adds `K_COVALENT_WALL`
(7.5e4 pN/nm, the adopted effective rung stiffness) in the overshoot beyond, so a step can
be pulled past the deposit envelope only by a member at least as stiff as a base pair.
The band follows each edge's own rest, because the retargeted bulge, crossover-flank and
motif-rested steps are measured lengths the wall must not contest.

The limits are deliberately loose against the deposits (1st and above-99th percentile):
in 7PTQ the step from the second 5' flank nucleotide into the first loop nucleotide is
0.70-0.73 nm in every kissing loop, a real conformation, so an upper limit at the helical
maximum would have penalised the molecule's own geometry.

---

## `rnatwine-core/src/solve/bendbalance.rs`

### K_BEND_BALANCE calibration

From `pub const K_BEND_BALANCE: f64 = 8.0e4;`.

Stiffness, pN·nm per unit of `s`.

`s` is dimensionless and O(0.1) across the observed range, so this is calibrated
by sweep rather than derived. Values below this cause visible stretched bonds
at the KL-stem interface; values well above it over-deform the backbone.

---

## `rnatwine-core/src/solve/chirality.rs`

### Chirality flip-energy calibration

From `pub fn flip_energy(&self, pos: &Positions) -> Vec<f64>`.

Energy each step would cost if its handedness were reversed.
Energy each step would cost if its handedness were reversed.

This is the number to calibrate `k_chi` against: it should sit around
10 kT (43 pN*nm), so a flipped step is thermally inaccessible without
the term overwhelming bending.

---

## `rnatwine-core/src/solve/contact.rs`

### Repulsion stiffness constant

From `pub const K_REPULSION: f64 = 50.0;`.

Repulsion stiffness, pN/nm.

Deliberately soft — comparable to the kissing loop (30) rather than to a
base pair (3e5) — so sterics bias the search between near-degenerate minima
without overwhelming the structural terms.

### Designed-contact floor constant

From `pub const DESIGNED_FLOOR_NM: f64 = 0.40;`.

Lower edge of the designed-contact band, nm.

A tol-only rule would exclude everything closer than `tol_nm` in the input,
silently exempting genuine interpenetration. Pairs below this floor are
never excluded: a designed helix-packing contact sits near 0.43-0.51 nm; a
closer pair is a defect to be pushed apart, not a feature to preserve.

### Softcore well depth constant

From `pub const SOFTCORE_EPS: f64 = 22.3;`.

Softcore well depth, pN·nm.

Chosen so that relieving a clash by bending must pay: a 5 deg/bp bend of an
11-bp stack costs 4.4 kT, so a contact at 0.30 nm must cost more. This value
makes a 0.30 nm approach cost 5.0 kT and a 0.21 nm approach 15.6 kT, while
leaving the designed-packing shell (0.40 nm) nearly free.

---

## `rnatwine-core/src/solve/crossover.rs`

### Crossover band stiffness constant

From `pub const CROSSOVER_K_BAND: f64 = 1235.0;`.

Stiffness outside the band, pN*nm/rad^2.

The geometric mean of two independent estimates, neither authoritative alone:
a stacking-derived value and an equipartition estimate from observed
within-position motion. The equipartition estimate is an **upper** bound —
the observed motion understates real thermal motion, so the true value lies
below it.

### KL coaxial stiffness constant

From `pub const KL_COAX_K: f64 = 979.0;`.

Stiffness of the KL coaxial-alignment restraint, pN*nm/rad^2.

Set at the continuous-duplex value, because that is the claim being modelled: a
**formed** kissing loop plus its two flanking stems is one helix, not three
pieces.

---

## `rnatwine-core/src/solve/klregister.rs`

### Register restraint stiffness tuning

From `pub const K_REGISTER: f64 = 30.0;`.

Base stiffness of the whole-unit register restraint, pN/nm per nucleotide.

Sized against the KL attraction it supplements so the term steers pose
without overwhelming the elastic network. The adopted `kl_register_scale`
is 8.0, giving `k = 240.0`.

---

## `rnatwine-core/src/solve/propeller.rs`

### Propeller stiffness constant

From `pub const K_PROPELLER: f64 = 2.0 * 3.4 * 6.9477`.

Propeller stiffness, pN*nm/rad^2.

`k = 2 * 3.4 * 6.9477 / (25 deg in rad)^2 ~ 248`, from a GC/GC stack
`dG = 3.4 kcal/mol = 23.6 kT` costed at the 25 deg natural interhelical bend
angle.

---

## `rnatwine-core/src/solve/twist.rs`

### What the twist observable measures

Helical twist is the rotation of the base-pair frame about the helix axis.
The truss has no axis; it has coarse sites, one per nucleotide at C1', and
the observable must build an axis from those. Both `TwistAxis` modes take
the chord between two rung midpoints as the local axis and read the rung
rotation about it.

The rung midpoint of a C1'-C1' pair is not on the axis: in A-form it sits
0.4-0.7 nm out, so the midpoints trace a spiral. The `midpoint` chord (one
step long) is tilted from the true axis by that spiral and reads
37.2 deg/step on built stems whose true twist is 32.3; the difference is a
fixed gain, absorbed by `TWIST_OBS_GAIN` in the stiffness. The `one_turn`
chord spans eleven steps — one A-form turn — so its two end midpoints sit at
the same azimuth and the chord runs parallel to the axis: it reads
32.3 deg/step on the same stems and 1.00 deg of change for a 1.00 deg/step
rigid rotation. It needs at least `MIN_ONE_TURN_BP` = 8 bp of stack; shorter
stacks are left to the other terms in this mode.

The adopted path uses `one_turn`; `midpoint` is the legacy observable the
Python references were generated under. Both observables rest at the built
geometry, so at default flags neither costs anything on the input; they
differ in how a relaxed geometry that shifts midpoints radially without
turning the rungs is priced.

## `rnatwine-core/src/solve/curvature.rs`

### Why axis curvature needs its own term

Every truss constraint is local to a base-pair step: two rungs, two backbone
steps, two diagonals. Four points with six fixed distances are rigid up to
reflection, so a step at rest fixes its own shape — but the truss says nothing
about how one step's axis is oriented relative to the next once small residuals
are allowed, and a stack can turn its axis while every edge sits at rest. The
measurement is direct: on the built geometry of all eight panel designs the
curvature observable reads under 2e-3 deg/step, and after a relax with the term
off it reads a median of 0.6-2.0 deg/step with a p90 of 2.2-71.9 and a maximum
of 12-122. Nothing in the energy was pricing that.

### Curvature stiffness derivation

From `pub const K_CURV: f64 = (B_BEND / RISE_NM) / (CURV_OBS_GAIN * CURV_OBS_GAIN);`.

A worm-like chain of bending modulus `B = kT * Lp` bent by `dphi` over arc
length `h` costs `0.5 (B/h) dphi^2`. With `kT` = 4.28 pN*nm — the value
`units::EI_SSRNA` is written against — and `Lp` = 60 nm for dsRNA,
`B` = 256.8 pN*nm^2 and `B/h` = 913.9 pN*nm/rad^2 at `h` = 0.281 nm. As with
`K_TWIST`, the constant is calibrated in the observable's own coordinate, so it
carries `1 / gain^2`; omitting it makes the term too stiff by `gain^2`.

For scale, `K_TWIST_ONE_TURN = C/h` = 1523 pN*nm/rad^2 against this 914, which
is the expected ratio for dsRNA's `C` = 428 and `B` = 257 pN*nm^2.

### The term is opt-in, and what that costs

`curvature_wall` is off by default. The measured reason is in
docs/term_reference.md; the physics point is that the coarse model has no way to
place the curvature the two lidded box designs need. Their crossover and
kissing-loop geometry demands turns that the derived compression ceiling forbids,
and with the cap on the strain relocates rather than disappearing: the per-step
maximum rises above what those designs reach uncapped, and the atomistic export
gets worse, not better. A per-step ceiling is also only NECESSARY, not
sufficient, for back-mappability - the exporter's representable set is a chain of
planar arcs each within its own bound.

### The single-step thermal scale exceeds the ceiling, and why that is consistent

`sqrt(h / Lp)` at one base-pair step is 3.92 deg, above the 3.15 deg/step
ceiling — a worm-like chain extrapolated to 0.281 nm fluctuates past the
geometric limit, which is a statement about the extrapolation, not about RNA.
The observable is not a single-step quantity: it is the turn between two axis
estimates each averaging three windows, so the scale it actually measures is
the coherent bend over about five steps, whose thermal value is
`sqrt(5h / Lp) / 5` = 1.75 deg/step. The ceiling sits above that and below the
single-step extrapolation. Real RNA localises sharp bends at bulges,
kink-turns, internal loops and junctions rather than distributing them along a
continuous Watson-Crick stack, which is why a per-step cap on a stack is the
right shape of constraint and why a stack where it stays active is evidence of
a motif the segmentation is missing.

## `rnatwine-core/src/units.rs`

### Deposit crossover rest length

From `pub const CROSSOVER_REST_NM: f64 = 0.920;`.

The centre-of-mass span of a helix-to-helix crossover step in deposited RNA-origami
cryo-EM structures. Measured on 88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL and 7PTK,
with each C1' mapped onto the coarse centre-of-mass footing in its own helix frame:
pooled 0.920 +/- 0.066 nm (`CROSSOVER_REST_SD_NM`); per-deposit means 0.881 (7PTQ) to
0.964 nm (7PTL). Across the same crossovers the C1'-C1' distance is 8.86 +/- 0.72 A,
the O3'-P bond 1.60 A, and the inter-helix axis separation 21.3 A at the crossover
against 24.9 A a turn away.

The PyfuRNAce builder places every crossover at 1.111 nm (the origami tiles) or
1.011 nm (the nanopore family), and the legacy path rests each crossover edge on the
design's own shortest crossovers (`infer_crossover_rest`), so relaxation holds the
built span and the exporter reproduces a crossover C1'-C1' of 10.3-10.5 A that no
phosphate rebuild can bridge (O3'-P 7-8 A). Under `crossover_rest_source = "deposit"`
(the default) every crossover edge rests on `CROSSOVER_REST_NM` instead, so the
network starts 0.19 nm strained at each crossover and relaxes toward the deposit span.

#### Crossovers are found by topology under `deposit`

`classify_edges_topological` labels a covalent step `i -> i+1` a crossover when both
nucleotides are paired, their partners are not consecutive, the helix does not simply
continue over an opposite-strand bulge (every nucleotide between the two partners
unpaired, a kissing-loop loop counting as unpaired), and the two base pairs fail the
coaxial test: pair midpoints closer than `COAXIAL_STEP_MID_NM` (0.6 nm) with rung
vectors within `COAXIAL_STEP_RUNG_DEG` (45 degrees). A nucleotide in a kissing-loop
pair never bounds a crossover — a stem-to-loop weld is not one. The built span plays
no part, so a design built with a 1.011 nm crossover span (1.187 oU, under the 1.2 oU
threshold below) has its crossovers classified; on the legacy path those steps fall
into the backbone class, rest at their built 1.011 nm, and are reported as
`crossover edges none classified`. Steps the span test used to sweep in that touch an
unpaired nucleotide — a lid linker stretched to 1.7-2.3 nm — are backbone under
topology and keep their built rest, where the legacy path pulled them to the inferred
crossover length.

### Crossover threshold kept too high

From `pub const CROSSOVER_THRESHOLD_OXU: f64 = 1.2;`.

A backbone step longer than this (oxDNA units) is a helix-to-helix crossover on the
legacy path (`crossover_rest_source = "inferred"`); the default path classifies by
topology (above) and does not read it.

#### 1.2 is too high for some designs, and is kept anyway

The inter-helical step population does not sit at the same length in every
design. Where crossover steps land just under 1.2 oU they are all labelled
`crate::io::EdgeClass::Backbone`, and the miss is silent.

The consequence is not small: crossover rest length is the **only** source of
strain `build_elastic` introduces — every other rest state is measured from the
built geometry — so a network with no crossover edges starts at exactly zero
energy with no defect to redistribute. Downstream, `crossover_rest_from`
returns `NaN` (median of an empty slice) and `infer_crossover_rest` returns
`0.0`; neither raises.

Do not "fix" this constant; parity rests on it. The threshold is a
caller-supplied parameter (`crate::io::classify_edges` takes it), so pass
`CROSSOVER_THRESHOLD_INCLUSIVE_OXU` to pick those crossovers up.

### EI_STRAND fitting target

From `pub const EI_STRAND: f64 = 126.62;`.

Effective **duplex** bending rigidity, pN*nm^2.

Fitted so two strands plus stiff rungs and diagonals reproduce dsRNA
`EI ~ 275 pN nm^2`, making it ~15x the ssRNA value. Applying it to
genuinely unpaired nucleotides is a category error.

### Adopted physics values

From `pub const K_DIAGONAL_BEND: f64 = 8065.0;`, `pub const CURL_SCALE: f64 = 0.1;`
and `pub const K_STACK_SCALE: f64 = 0.25;`.

The three values `configs/adopted.toml` sets for `k_diagonal_bend`,
`curl_scale` and `k_stack_scale` were tuned together and validated against
deposited structures; they are the single source `Flags::adopted()`,
`Flags::default()` and `pipeline::K_STACK_SCALE_DEFAULT` read. They are
tuned values, not measurements: the config writer marks a departure from
`k_diagonal_bend` as leaving a measured/fitted value because the knob keeps
its `Measured` provenance, and the departure it reports is from 8065.0.

The values the Python references were generated under — `k_diagonal_bend =
459.5` (the measured/fitted `K_DIAGONAL_BEND_UNSOFTENED` halved, "bending at
50%"), `curl_scale = 0.5`, `k_stack_scale = 1/30` — are kept as
`K_DIAGONAL_BEND_LEGACY`, `CURL_SCALE_LEGACY` and `K_STACK_SCALE_LEGACY`,
and `Flags::legacy_python()` pins them explicitly. The builder still emits
`model::build::K_DIAGONAL_BEND_SOFT = 459.5` on the bend-sensitive diagonal;
the `k_diagonal_bend` override rescales those edges to the flag's value, so
`None` means "leave the built 459.5 alone" and the adopted `Some(8065.0)`
means the tuned stiffness.

### Diagonal bend stiffness fitting

From `pub const K_DIAGONAL_BEND_UNSOFTENED: f64 = 919.0;`.

Stiffness of the BEND-SENSITIVE stack diagonal (`i+1 -> j`), pN/nm, from
requiring a 10 deg bend on a long stack to match the dsRNA bending target
`EI = 275 pN*nm^2`.

**Not** applied to `diagonalT`: twist is a zero-energy mode of this truss,
so stiffening it changes nothing — twist needs an explicit term.

### DEGENERATE_STEP_NM

From `pub const DEGENERATE_STEP_NM: f64 = 0.05;`.

Backbone steps shorter than this (nm) in the input are degenerate.

A degenerate step (two consecutive nucleotides at the same coordinate)
otherwise becomes a stiff zero-rest-length spring with a `1/d` steric
singularity at `d = 0`; the solver can converge with the resulting large
gradient concentrated at the degenerate site without any error.

### K_KL_PHYSICAL

From `pub const K_KL_PHYSICAL: f64 = 3.0e4;`.

Kissing-loop spring constant, pN/nm.

A geometric restraint, not energy-derived: must not be used to read
physical pull forces or for thermodynamics. Using the energy-derived value
instead (see `K_KL_ENERGY_DERIVED`) makes flanking stems telescope rather
than the arms bending.

### K_STACK

From `pub const K_STACK: f64 = 3.0e5;`.

Base-pair rung and cross-diagonal stiffness, pN/nm.

Deliberately above `K_BACKBONE` so stacks bend rather than telescope.
Must not be lowered without separate validation: doing so risks stack
shear and telescoping artefacts.

### EI_SSRNA

From `pub const EI_SSRNA: f64 = 1.5 * 4.28;`.

Bending rigidity of UNPAIRED RNA, pN*nm^2 — `EI = Lp*kT` with `Lp ~ 1.5 nm`
and `kT = 4.28 pN*nm`.

Must **not** be replaced by `EI_STRAND` (duplex, ~15x stiffer) for ssRNA
hinges: they would not bend.

### kappa_from_ei

From `pub fn kappa_from_ei(ei_pn_nm2: f64) -> f64`.

Convert a bending rigidity `EI` in pN*nm^2 to the internal `k_bend`.

Internal bending energy is `1/2 k_bend theta^2 / l` with `l` in oxDNA
units; the continuum form is `1/2 EI theta^2 / l` with `l` in nm, so
dividing by `OXU_TO_NM` puts both on the same pN*nm energy scale.

---

## `rnatwine-pdb/src/kl.rs`

### KL end-relax threshold basis

From `pub const KL_END_RELAX_MIN_ANG: f64 = 2.0;`.

Distance of an outer KL nucleotide from its coarse site above which
`kl_relax_ends` would translate it onto that site.

Threshold from the measured split: run centres sit 0.39-0.89 A from coarse
sites, drifting ends 2.5-11.75 A.

### KL refit site weight calibration

From `pub const KL_REFIT_SITE_WEIGHT: f64 = 1.0;`.

Weight on coarse-site fidelity relative to flanking-bond closure in the
refit cost.

`cost = sum(bond error^2) + w * sum(site error^2)`. Must be 1.0 — not 0.05,
not 4.0. Calibrated upstream for stiffened junctions; other values increase
clashes or over-freeze bodies.

### A:A pair separation values

From `pub const AA_LIB_SEP_ANG: f64 = 13.11;`.

A:A pair separation from the library motif, Angstrom.

The A:A pair must use the library values, **not** `build_duplex`'s
Watson-Crick geometry: the generator gives this pair C1'-C1' 10.86 A at a
76.0 deg glycosidic angle, where the 180KL motif places it at 13.11 A and
19.2 deg. The coarse model's own 10.22 A convention is intentional and
separate from both.

---

## `rnatwine-pdb/src/repair.rs`

### Crossover linkage bond targets

From `pub const LINK_O3_P_ANG: f64 = 1.61;`.

Linkage geometry targets used to rebuild a crossover phosphate so it
reproduces real backbone geometry rather than an idealised guess:
O3'-P 1.61 +- 0.01, P-O5' 1.60 +- 0.01, O5'-C5' 1.42 +- 0.01,
O3'-C5' 3.29 +- 0.31 (the span a phosphate must bridge).

### Phosphate bridging limit

From `pub const LINK_O3_C5_MAX_ANG: f64 = 4.20;`.

Longest O3'-C5' a phosphate group can bridge.

Fully extended O3'-P-O5'-C5' is 1.61 + 1.60 + 1.42 = 4.63 A, but bond
angles cost some of that reach. A step wider than this cannot be repaired
by rebuilding the linkage alone; it is REPORTED unrepaired rather than
closed with invented geometry.

---

## `rnatwine-run/src/camera.rs`

### Sign-reference deadband constant

From `pub const SIGN_DEADBAND: f64 = 1e-6;`.

A coordinate closer to zero than this (nm) is not a usable sign reference.

1e-6 nm is 1e-5 A: four orders below the 0.34 nm rise, so no real structural
feature falls inside it, and far above the ~1e-13 nm noise of the projection
itself.

---

## `rnatwine-run/src/pdb_source.rs`

### Backbone bond-drawing threshold

From `pub const INTER_RESIDUE_MAX_ANG: f64 = 2.5;`.

Longest O3'(i)-P(j) separation still drawn as a bond, Angstrom.

The ideal is 1.60 A and `rnatwine_pdb::repair::BOND_TOL_ANG` accepts
1.45-1.75. This is deliberately looser than the acceptance band — a step at
1.9 A is a defect but is still a bond, and hiding it would understate the
structure's connectivity. Past 2.5 A the two residues are not bonded in any
reading and the gap is the honest depiction.
---

## `rnatwine-core/src/model/motif_lock.rs`

### Why a declared motif is held at its own geometry rather than on the A-form ideals

From `pub const MOTIF_LOCK_MAX_SPAN_FRACTION: f64 = 0.3226;` and the module.

The design exporter's `<stem>.json` declares every motif of a design, and marks the cells
whose pairing it could not infer from the dot-bracket (`autopairing = false`). Those cells
are not reachable from the A-form ideals the rest of the model rests on, and the numbers
say so rather than a preference: measured in its own declared coordinates, one panel
design's aptamer has 14 declared pairs spanning 1.063-2.322 nm, median 1.118, with NONE
inside the A-form rung's 1.0222 +- 0.020 nm band and four of them wider than 1.5 nm.
Resting those pairs on the rung ideal is not an approximation of the motif, it is a
different molecule, and the stretch energy is that error: on the same design the adopted
default reaches 784427 pN.nm with 782758 of it in stretch, dying after 2 iterations, and
the aptamer's 41 nucleotides relax to 1.408 nm RMSD from the geometry the export declares
for them. With `motif_lock` the same solve reaches 2715 pN.nm with 293 in stretch, and the
aptamer sits 0.002 nm from its declared geometry — every one of the 14 pairs within
0.002 nm of its own declared width.

So the cage takes its rests from the motif's coordinates and never from the constants,
and any edge the model already carries between two of its sites is re-rested on the motif
distance rather than gaining a second, disagreeing edge. The `aform` retarget does not
reach a motif-governed nucleotide at all, for the same reason: two authorities on one edge
is the failure the rule exists to prevent, and the way to prevent it is to decide once
rather than to write a rest and hand it back. No pose is applied — an internal all-pairs
distance cage is invariant under rigid motion, so a Kabsch fit would change nothing. The
fit is still measured, because its residual is how far the export drew the motif from the
motif it declares (3.536 nm for that aptamer, which is why the drawing cannot simply be
trusted as coordinates).

### Why a declared pairing is required, and what the population without one is

`autopairing = false` alone is not the selection. A cell is caged only when it ALSO
declares a non-empty pairing of its own, and the reason is not that the narrower rule
makes a panel pass. A cell declaring pairs is asserting a pairing the dot-bracket cannot
express, and the widths above show that pairing is unreachable from the ideals — there the
export is the better authority. A cell declaring NO pairing asserts no non-canonical
geometry at all, so the export's drawing of it is not a better authority than the model's
own ideals, and holding it puts a layout drawing in charge of geometry the ideals already
describe.

The census says the two tests are not the same test. Over the panel, `autopairing = false`
selects 239 tetraloops, 1 aptamer and 7 generic cells; requiring a declared pairing as well
keeps the aptamer and the 7 generic cells, and drops all 239 tetraloops. The 7 are on one
design, are the branched kissing loops, and are skipped anyway for overlapping the
deposit-derived cage — so the declared-pairing rule is what makes the aptamer the corpus's
only caged motif.

The tetraloop population is preserved behind `motif_lock_unpaired`, off by default, rather
than deleted, because the question it raises is open and this port has not answered it:
**the layout draws a 4-nucleotide loop as a straight run, while the exporter's own library
geometry for the same motif is folded, so the two authorities disagree about the motif's
shape before anything is caged.** Whether such a motif should be held at all is therefore
unresolved. The measured size of the disagreement is 0.57 nm — the distance between the
cage rests those cells declare and the straight run the layout drew — and the measured
cost of holding them anyway is one design's loops going 27/27 to 3/27 formed (energy 2550
to 120037, 234 iterations to 1) and the largest design's hard clashes rising 141 to 184.
Staging those edges through the stiffness ramp is not the answer and was measured: it
costs the aptamer design its whole gain, 2715 back to 13427 pN.nm and a 1-iteration death,
because a softened cage cannot hold a motif while the remaining retargets pull on its
boundary.

### Who owns an edge that straddles a cage boundary

A cage declares distances between two of its OWN sites, so an edge with one endpoint
inside and one outside has no cage rest available: "the cage owns it" and "no one owns it"
are the same outcome, the edge keeping its built rest. The choice is therefore binary —
built or retargeted — and it was decided by measurement on the one design that has such
edges, where 4 of 35 candidate rests straddle the aptamer cage carrying a 10.268 nm move.

| boundary rule | energy | termination | iterations | hard clashes | winding defects | longest relaxed helical step | covalent steps outside the band after relax |
|---|---|---|---|---|---|---|---|
| left at built | 1830929 | abnormal | 1 | 8 | 1 | 3.615 nm | 8 of 196 |
| retargeted | 2715 | abnormal | 12 | 9 | 0 | 1.202 nm | 3 of 196 |

Leaving them at built leaves a declared pair rested 11.3 nm wide, which is the defect
`aform` exists to repair; the solve dies in one iteration against it. Retargeting is
adopted. It is not a clean result — the run is still `abnormal` and one hard clash worse —
and the cause of that is identified below rather than left with the boundary edges.

### What the aptamer design's remaining `abnormal` is, and what it is not

It is not the boundary edges. Removing their move entirely (either boundary rule `built`,
or `duplex_rest_source = "built"` with the cage on — the two give the identical
1830928.987550 pN.nm) makes every metric worse, not better.

It is the axis-bending harmonic. `axis_bend` rests each window at its BUILT axis curvature,
and the cage moves this design 3.59 nm RMSD off its build, so the restored stiffness at the
end of the ramp fights the pose the cage just produced: the ramp reads 445 iterations at
k x0.001 reaching 2627 pN.nm, then 1 and 2 iterations at k x0.01 and k x0.1, both
`abnormal`, and 12 at full stiffness. With `axis_bend = false` and the cage on, the same
design runs 246 iterations to 2683 pN.nm at grad ratio 2.87e-5 — below the 6e-5 stall
line — with **0 hard clashes** against the adopted path's 9. `axis_bend` is an adopted
default that passed its own acceptance panel, so nothing here changes it; this records
where the aptamer design's residual defect lives so it is not re-attributed to the cage.

### What is deliberately NOT caged, and why the type name is not the test

Stems, dovetails and utility cells are left alone: the A-form ideals are the better
authority for a duplex than a 2D layout drawing, and caging them would defeat the rest
retarget that exists to correct exactly that drawing. The kissing-loop family is left alone
because its template comes from a cryo-EM deposit (PDB 7PTQ for the plain loops, 8TVZ for
the branched ones), which outranks a layout export over the same nucleotides.

The exporter's own type name is NOT used as the selector. `Motif` is a catch-all: it covers
both the non-canonical geometry this flag is for and the branched loops the deposit template
already governs. The overlap is therefore detected on the nucleotides a deposit-derived cage
reports as governed, which is a fact about this model rather than a fact about a string.

### Why the span bound is a fraction, and where the number comes from

A design imported from coordinates rather than built in the exporter can declare a matrix
with the modularity collapsed — plausibly one large catch-all cell over most of the design.
Under the selection rule alone that single cell would cage the whole structure to the input
drawing, which is the opposite of the intent and would also defeat the retarget. The bound
is derived from the census rather than chosen: the largest legitimate caged span over the
twelve panel designs is that aptamer at 41 of 197 nucleotides, 0.2081 of its design (the
largest by count is 77 of 2573, only 0.0299, and every other candidate is a 4-nucleotide
tetraloop), and a collapsed matrix puts at least half the design in one cell by the meaning
of "most of it". 0.3226 is the geometric midpoint of 0.2081 and 0.5: a factor 1.55 above
the largest legitimate span and the same factor below the degenerate floor.

## `rnatwine-core/src/model/motifseam.rs`

### The cage/helix boundary

A caged motif is joined to its flanking helix by a base-pair step whose two pairs
belong to different authorities: one pair lies wholly inside the cage, the other
wholly outside it. The cage declares distances between two of its OWN sites only,
and the stack machinery rests a step on the geometry the design drew. So the
members of that step which straddle the boundary — the two backbone steps, the two
cross-diagonals, and the bending triples centred on its four nucleotides — have a
rest from neither authority and keep the layout's drawing, whatever that was.

Measured on the one panel design that carries a caged motif, the model rested its
two straddling backbone steps at 1.022 nm and 1.111 nm against the ideal strand
step's 0.509 nm. That is not merely loose. The covalent wall's band is expressed
as a deviation from each edge's OWN rest, so a backbone step rested at 1.111 nm is
comfortably inside its own wall anywhere up to 1.351 nm, and the relaxed structure
duly sits at 1.24 nm — a torn backbone that no metric in the report was watching,
because every metric that could have seen it is rest-relative too.

`motif_boundary_brace` writes the ideal A-form duplex onto the straddling members
and nothing else:

- the two backbone steps take `helixfit::strand_step_nm`,
- the two cross-diagonals take `helixfit::duplex_rests`, named the way the builder
  names them (twist-dominant `(i, j-1)`, bend-sensitive `(i+1, j)`),
- a bending triple takes `helixfit::strand_turn_rad` with the ideal step as its
  Voronoi length, and only where its three nucleotides are three consecutive base
  pairs — which is what makes the ideal duplex the authority on its angle at all.

The two rungs are each wholly one authority's and are never touched. A pair split
across the boundary — one end caged, its partner not — has no side to call the
outside, and is counted and skipped rather than guessed at.

Missing diagonals and missing triples are appended, which is the treatment
`coaxial_seam_stack` gives a design-declared seam. On the panel none is missing;
what the flag does there is the rests.

A move larger than `DUPLEX_RETARGET_MIN_MOVE_NM` is handed to the rest
continuation rather than applied at once, on the same threshold and for the same
reason the duplex retarget stages its own: a boundary backbone step can be drawn
more than 11 nm long, and pulling it to the ideal in one step kills the line
search at the first iteration.

### Why the brace ships OFF: a cage fixes shape, not pose

The brace closes the defect above and the solve then will not descend: on the one
panel design with a caged motif the final relax goes from 12 iterations at a
1.21e-4 gradient ratio to 1 iteration at 3.40e-4, while hard clashes go 9 -> 6.

The cause is not in this module. A declared-motif cage is an INTERNAL DISTANCE
cage — it writes rests between pairs of the motif's own sites, and every such rest
is invariant under every rigid motion. It therefore fixes the motif's SHAPE and has
no opinion whatever about its POSE. The pose is whatever the layout drew, and on
that design the layout's pose is bad. Measured in the model's own frame against the
fitted axis of the stack the motif hangs off, the motif body moves by as little as
0.01 nm between built and relaxed: it is not being placed by the solve, it is being
carried by the drawing. The shape is faithful — the relaxed motif reproduces its
declared coordinates to 0.002 nm — so what the brace adds is a set of stiff
restraints pulling a boundary against a body the model cannot move, and the first
line search fails.

The repair is upstream of the brace: place a caged motif as a RIGID BODY from its
own reference coordinates onto the ideal-duplex positions of its boundary base
pairs — pose from the joins, shape from the reference, nothing from the layout —
and then cage it, exactly as a kissing-loop template is placed and then caged. With
the pose determined by the connections, the boundary brace has something it can
move and becomes worth re-measuring.

Three things that proposal has to answer, from this design:

- **Are two boundary pairs enough to fix a pose?** Two base pairs give four sites,
  which over-determines a rigid motion in principle, and the Kabsch fit is the same
  one `model::motif_lock` already uses to report reproduction. But a motif with only
  ONE boundary pair, or with boundary pairs that are nearly collinear, leaves the
  rotation about the line joining them unconstrained. That case needs detecting and
  refusing, not averaging.
- **The boundary pair is often not at a stack end.** Here the cage span cuts through
  the middle of two real stacks: the 11-bp stack (78,153)..(88,143) has 3 of its 11
  pairs caged and the 9-bp stack (105,131)..(113,123) has 4 of 9. So the "boundary
  pair" the pose would be fitted to sits mid-stack, and placing the motif from it
  asserts that the motif's own terminal duplex continues that stack's helical frame.
  That is probably true — it is the same assumption the brace's ideal-duplex rests
  make — but it is an assumption, and it should be checked against the stack's fit
  rather than assumed.
- **What it touches.** `model::motif_lock` would gain a placement step that writes
  `pos_built` for the motif's sites before the cage is laid, which moves the built
  geometry every downstream measurement is reported against: RMSD from built, the
  built-rest braces, the crossover and duplex rest corrections that read built
  lengths, the cage ramp trigger, and every golden in the registry. It is a change
  to what the model is handed, not a term, and it wants its own flag and its own
  byte-identity arm.

### What a braced seam is worth as bending stiffness

`what_bracing_a_seam_is_worth_as_persistence_length` (`#[ignore]`d; it is a
measurement) runs the axis-bend calibration harness over three trusses:

| 44-bp truss | +5 deg | +15 deg |
|---|---|---|
| contiguous | 14.38 nm | 14.36 nm |
| one seam cut | 0.29 nm | 0.28 nm |
| that seam braced back | 14.38 nm | 14.36 nm |

Two things follow, and the second is the one that matters for `axis_bend`. An
unbraced seam really is a free hinge: cutting one step's diagonals and triples out
of a 44-bp stack costs 98% of its bending stiffness. And the 14.4 nm the axis-bend
constant was derived against was NOT measured on a truss with unbraced seams — the
reference stack is contiguous and fully braced, so bracing adds nothing to it. A
seam brace recovers stiffness a seam destroys; it cannot supply stiffness the
contiguous truss never had, and it closes none of the 45.6 nm gap to dsRNA's 60 nm.
