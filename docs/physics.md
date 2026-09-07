# Physics notes

Unit conventions and where each boundary sits, the tuned constants and what they were
fitted against, and the upstream behaviours reproduced deliberately.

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
