# Physics notes

Units and where each boundary sits, the tuned constants and what they were fitted against,
and the upstream behaviours reproduced on purpose. Energies are pN*nm, lengths nm unless
marked A (Angstrom) or oU (oxDNA units, `units::OXU_TO_NM`); `kT` = 4.28 pN*nm.
Coarse sites are oxDNA centres of mass, one per nucleotide ("the COM footing").

---

## Deposit-derived constants (`rnatwine-core/src/units.rs`)

### Crossover rest length: `CROSSOVER_REST_NM` = 0.920

The COM span of a helix-to-helix crossover step in deposited RNA-origami cryo-EM
structures: 88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL and 7PTK, each C1' mapped onto the
COM footing in its own helix frame. Pooled 0.920 +/- 0.066 nm (`CROSSOVER_REST_SD_NM`);
per-deposit means 0.881 (7PTQ) to 0.964 nm (7PTL). Across the same crossovers the C1'-C1'
distance is 8.86 +/- 0.72 A, O3'-P 1.60 A, and the inter-helix axis separation 21.3 A at
the crossover against 24.9 A a turn away.

pyFuRNAce builds crossovers at 1.111 nm (1.011 nm in some designs). Rested on that built
span, relaxation holds it and the exporter reproduces a crossover C1'-C1' of 10.3-10.5 A
that no phosphate rebuild can bridge (O3'-P 7-8 A). Under `crossover_rest_source =
"deposit"` (adopted) every crossover edge rests on `CROSSOVER_REST_NM`, so the network
starts ~0.19 nm strained at each crossover and relaxes toward the deposit span.
`"inferred"` rests each crossover on the design's own shortest crossovers
(`infer_crossover_rest`).

`CROSSOVER_REST_DEPOSIT_MAX_NM` = 1.044 is the longest crossover span in the two deposits
available as files (7PTQ chain C, 16 crossovers; 7PTL chain B, 20; mass-weighted heavy-atom
COM): 36 steps, mean 0.879 +/- 0.054, median 0.886, range 0.786-1.044. The same pass gives
the covalent per-deposit medians 0.506 / 0.510 nm behind `COVALENT_STEP_MEDIAN_NM` (0.51).
The other three deposits are not on hand, so 1.044 is a floor on the pooled maximum.

### Crossovers are found by topology under `deposit`

`classify_edges_topological` labels a covalent step `i -> i+1` a crossover when both
nucleotides are paired, their partners are not consecutive, the helix does not simply
continue over an opposite-strand bulge (every nucleotide between the partners unpaired, a
kissing-loop loop counting as unpaired), and the two pairs fail the coaxial test: pair
midpoints closer than `COAXIAL_STEP_MID_NM` (0.6 nm) with rung vectors within
`COAXIAL_STEP_RUNG_DEG` (45 degrees). A nucleotide in a kissing-loop pair never bounds a
crossover (a stem-to-loop weld is not one). The built span plays no part, so a 1.011 nm
crossover (1.187 oU, under the 1.2 oU threshold below) is classified, and a stretched
linker touching an unpaired nucleotide stays backbone with its built rest.

### `CROSSOVER_THRESHOLD_OXU` = 1.2 reproduces an upstream defect

On the `inferred` path a backbone step longer than 1.2 oU is a crossover; the adopted path
classifies by topology and does not read it. 1.2 is too high for designs whose crossover
steps land just under it: they are all labelled `EdgeClass::Backbone`, silently. Since
crossover rest length is the only strain `build_elastic` introduces (every other rest is
measured from the built geometry), such a network starts at zero energy with nothing to
redistribute; `crossover_rest_from` returns `NaN` and `infer_crossover_rest` returns 0.0,
and neither raises. Do not change the constant. `classify_edges` takes the threshold as a
parameter; pass `CROSSOVER_THRESHOLD_INCLUSIVE_OXU` (1.15) to catch those crossovers.

### Covalent step envelope

`COVALENT_STEP_LOWER_NM` = 0.40 and `COVALENT_STEP_UPPER_NM` = 0.75 come from pooling every
consecutive-residue step of the two deposits on hand (4.08 A cryo-EM; 544 and 720
residues, 1262 steps) on the mass-weighted heavy-atom footing, setting aside the 36 whose
coarse counterpart is a crossover. The remaining 1226 steps: median 0.508, 1st percentile
0.40 (12 below, minimum 0.346), 99th 0.699, 99.5th 0.742, 6 above 0.75, maximum 0.910. The
36 helix-jumping steps are a separate mode, 0.786-1.044 nm, mean 0.879 +/- 0.054.

The upper limit is the 99.5th percentile rounded up, so it admits the longest step a real
structure makes without a helix change: the step from the second 5' flank nucleotide into
the first loop nucleotide of a kissing loop, `kl_motif::KL_MOTIF_FLANK_STEP_INTO_LOOP_NM`
(0.715 mean, 0.683-0.754 over the eight loop halves of 7PTQ). It is an envelope, not a
hard ceiling: 6 deposit steps exceed it.

`K_COVALENT_WALL` = 7.5e4 pN/nm is the adopted effective rung stiffness (see the wall
below). `SS_LINKER_K_RATIO` = 0.5682 makes a single-stranded linker step softer than a
helical one but not free; the equipartition figures behind it are in
[term_reference.md](term_reference.md#single-stranded-linker-steps).

### Stiffness and rigidity constants

| constant | value | source and role |
|---|---|---|
| `K_STACK` | 3.0e5 pN/nm | rung and cross-diagonal stiffness; above `K_BACKBONE` so stacks bend rather than telescope. Do not lower without separate validation (shear, telescoping) |
| `K_BACKBONE` | 2631 pN/nm | backbone step; the softest class, fitted to the helical population |
| `K_KL_PHYSICAL` | 3.0e4 pN/nm | kissing-loop restraint. Geometric, not energy-derived: not a physical pull force |
| `K_KL_ENERGY_DERIVED` | 30 pN/nm | the energy-derived kissing-loop reading, recorded beside it and not used as the restraint |
| `KL_TARGET_NM` | 1.0222 nm | A-form rung on the COM footing (the export's stem rung) |
| `EI_STRAND` | 126.62 pN*nm^2 | effective per-strand rigidity fitted so two strands plus rungs and diagonals give dsRNA `EI ~ 275`. Not for unpaired nucleotides |
| `EI_SSRNA` | 1.5 * 4.28 pN*nm^2 | unpaired RNA, `Lp ~ 1.5 nm`. Not to be replaced by `EI_STRAND`, which would stop ssRNA hinges bending |
| `K_DIAGONAL_BEND_UNSOFTENED` | 919 pN/nm | bend-sensitive diagonal (`i+1 -> j`) from requiring a 10 deg bend on a long stack to match `EI = 275`. Not applied to the twist diagonal: twist is a zero-energy mode of the truss and needs its own term |
| `DEGENERATE_STEP_NM` | 0.05 nm | an input step shorter than this is degenerate (two nucleotides at one coordinate): a zero-rest spring with a `1/d` steric singularity |

`kappa_from_ei` converts `EI` (pN*nm^2) to the internal `k_bend`: internal bending energy
is `1/2 k_bend theta^2 / l` with `l` in oU, the continuum form `1/2 EI theta^2 / l` with
`l` in nm, so dividing by `OXU_TO_NM` puts both on one scale.

### Adopted physics values

`K_DIAGONAL_BEND` = 8065.0, `CURL_SCALE` = 0.05 and `K_STACK_SCALE` = 0.25 are what
`configs/adopted.toml` sets for `k_diagonal_bend`, `curl_scale` and `k_stack_scale`. They
were tuned together against deposited structures (curl halved from 0.1, and
`propeller_scale` lowered from 0.25 to 0.15, on a 2026-09-29 screen against 7PTL, 7PTK and
EMD-13592) and are the single source
`Flags::adopted()`, `Flags::default()` and `pipeline::K_STACK_SCALE_DEFAULT` read. They are
tuned values, not measurements; the knob keeps `Measured` provenance, so a departure is
reported as leaving 8065.0.

The legacy flag set (`Flags::legacy_python()`) pins `K_DIAGONAL_BEND_LEGACY` = 459.5
(`K_DIAGONAL_BEND_UNSOFTENED` halved), `CURL_SCALE_LEGACY` = 0.5 and `K_STACK_SCALE_LEGACY`
= 1/30. The builder emits `model::build::K_DIAGONAL_BEND_SOFT` = 459.5 on the
bend-sensitive diagonal; `k_diagonal_bend` rescales those edges, so `None` leaves 459.5 and
`Some(8065.0)` is the tuned stiffness.

---

## Built-geometry validation (`rnatwine-core/src/analysis/validate.rs`)

`rnatwine validate` judges the built coordinates against absolute limits, not against rest.
The covalent wall follows each edge's own rest, because retargeted bulge, crossover-flank
and motif-rested steps are measured lengths it must not contest; so a step the design tool
drew at 2.33 nm carries a 2.33 nm rest and no rest-relative test can see it. Scoring the
same coordinates against absolute limits makes "design-placed" a measured set: an exported
backbone defect either sits on a step the input already put outside these limits, or it is
the model's or the exporter's.

Three classes, all on the COM footing, judged on `pos_built`:

- `unreachable_linker`: a covalent step longer than `REACH_INTRA_NM` =
  `COVALENT_STEP_UPPER_NM` (0.75) inside one helix, loop or linker, or `REACH_CROSSOVER_NM`
  = `CROSSOVER_REST_NM + 3 * CROSSOVER_REST_SD_NM` (1.118) for a helix-jumping step. Two
  limits because the deposits hold two populations (above); one limit would read every
  crossover as unreachable or admit any linker. The crossover limit is three-sigma on the
  five-deposit pool, since 36 steps do not support a percentile; it sits above the
  1.111 nm the design tool draws, where the two-deposit subset's three-sigma (1.041) would
  flag every crossover. A step whose nucleotides pair into non-adjacent partners but which
  is not a crossover is a coaxial seam and takes the intra-helical limit; its pairing
  topology is printed beside its class.
- `compressed_step`: below `STEP_FLOOR_NM` = `COVALENT_STEP_LOWER_NM` (0.40), for every
  class (the helix-jumping steps' own minimum is 0.786).
- `malformed_rung`: a base pair departing from `RUNG_TARGET_NM` = `KL_TARGET_NM` (1.0222)
  by more than `RUNG_TOL_NM` = 0.02, the largest departure a deposited pair shows on this
  footing (0.0141 nm over the six loop rungs of `KL_MOTIF_COM_SITES_NM`, 0.0195 nm over its
  four stem-terminal pairs), rounded up. It cannot flag a real pair, and a design drawn at
  the target scores zero. Pairs of a loop open at build carry no rung edge and are not
  judged.

Read the reported length as well as the count: a step just above 0.75 nm is one the
deposits make in under 1% of cases, not an impossible one.

**Acceptance test.** With `--export-steps`, `parse_export_steps` and `scoreboard` join an
external per-step export diagnostic against the built-defect table by nucleotide pair.
Every exported backbone defect must sit on a built defect; the residual is what the
exporter work is measured against. A defect with no built step defect but a nucleotide in a
malformed rung is counted apart.

---

## Model construction

### Duplex rest lengths (`model/helixfit.rs`)

`duplex_rests(p)` measures the three rest lengths of a base-pair step (rung `i -> j`,
twist-dominant cross-diagonal `i -> j-1`, bend-sensitive `i+1 -> j`) on `ideal_duplex`, so
they follow the five shape parameters. At `HelixParams::default`: 1.022147 / 1.267775 /
0.832680 nm. Otherwise `build_elastic` takes all three from the input coordinates, which
makes them properties of the exporting tool: a declared pair drawn 5.4 nm apart is rested
5.4 nm apart and relaxation preserves the error. `duplex_rest_source = "aform"` substitutes
these values for every declared pair.

Consistency checks: the rung agrees with `KL_TARGET_NM`, reached independently through the
formed kissing-loop separation, to -5.3e-5 nm (the unit test holds 1e-3 nm; a failure means
the footing moved, and the bound must not be widened); `validate::RUNG_TARGET_NM` is the
same constant; a healthy exported stack measures 1.0222 / 1.2678 / 0.8326 nm, so a well-built
pair moves by ~1e-4 nm. The construction is the coarse duplex, not `model::aform`'s
all-atom screw, whose coarse-site offset inside a residue frame is not one of its constants
(measured via C1' and the `kl_motif` footing map it reads 0.03-0.08 nm away).

`helixfit::AFORM_RISE_NM` (0.2800) is the ideal-duplex generator's rise for PDB placement;
`model::stacking::AFORM_RISE_NM` and `solve::twist::RISE_NM` (0.281) are the step the energy
terms are calibrated against. Do not unify them: either the exporter geometry or the solved
energy would change. `fit_segment` uses fixed shape parameters.

### Crossover rest retargeting (`model/build.rs`)

`correct_crossover_rest` retargets a backbone step that is index-consecutive, longer than
`CROSSOVER_REST_MAX_NM`, and paired at both ends (a bulge step touches an unpaired
nucleotide) — never by comparison with an expected length, which varies by design family.
A crossover step can otherwise be held 2-3x too long (an O3'-P step near 1.60 A read as
3.65 A) through every relaxation. `CROSSOVER_REST_BUILT_NM` = 1.111 is the pyFuRNAce span
the retarget uses under `crossover_rest_target = "built"`; `"deposit"` rests on
`CROSSOVER_REST_NM`, gates at `CROSSOVER_REST_DEPOSIT_MAX_NM`, and also requires
non-consecutive partners. A long crossover is a sugar rotation, not a stretched chain (the
deposited O3'-P is 1.61 A across the C1'-C1' range). Under `crossover_rest_source =
"deposit"` every crossover edge already rests on the deposit span, so the retarget finds
nothing to do.

### Kissing-loop motif on the COM footing (`model/kl_motif.rs`)

The deposited motif was measured on C1' atoms; the truss sites sit at 0.93 of the C1'
radius and 0.032 nm along each strand's 5'->3' direction from it (measured on the stems
both structures share). Baking C1' distances into a COM cage would ask the loop for a
1.053 nm rung and a 0.905 nm radius where the surrounding stems are built at 1.022 and
0.755; the converted motif asks for 1.029 and 0.842. Three rungs therefore differ on
purpose: `KL_TARGET_NM` (1.0222, the export's stem rung), `rung_nm()` (1.029, the deposited
loop's COM rung), and the C1' rung (1.053).

The formed test's observable (the unsigned angle between rung vectors) also sees each
rung's tilt out of the plane normal to the axis. The footing map tilts every rung equally,
so the motif's reference profile under that observable (133 deg at rung 6) is below both its
twist about the axis (157 deg) and the C1' profile (140 deg). Scoring a COM-caged loop
against the C1' profile would read a perfectly formed loop as 5.7 deg RMS off.

**Every loop is caged, closed at build or not.** The motif supplies the cage rests, the
register/pose template, the formed test's profile and its gap target from one set of
coordinates. A loop closed in distance at build (every rung within 0.15 nm of 1.0222 nm)
still reads ~7 deg off the motif profile, so caging only open loops would make the outcome
depend on how closed the export happened to be. A closed loop's built rung and diagonal
stack edges are omitted rather than kept beside the cage (kept, they pull the shared pairs
toward coarse rests at stack stiffness against the cage; duplicated, they double it).

**Flanks are motif sites.** The three unpaired nucleotides between each loop half and its
stem sit within 0.35-0.63 A of one another across the four 7PTQ loops after superposition,
tighter than the stem-terminal pairs the weld cage holds. Left out of the cage they became
the softest members where the cage pulls hardest, and the longest backbone edges of every
design with kissing loops. The step from the second 5' flank into the first loop nucleotide
is 0.71 nm in every deposited loop; so a covalent step between two motif sites rests on the
motif distance (one edge, no duplicate), bending triples over three motif sites rest at the
motif's angle, and the `bulge_rest` and `crossover_rest` retargets stand aside for them. For
the branched motif only the flanks the two 8TVZ instances agree on are caged; the hairpin's
first 5' flank differs by 4.6 A between them and is left to the chain.

`KL_STEM_K` = 5.0e4 pN/nm (kissing-loop to stem braces) is calibrated to A-form helix
rigidity: at `K_STACK` the interface would be ~11x stiffer than the helix interior.

### Branched kissing-loop motif (`model/bkl_motif.rs`)

A bKL kisses a hairpin loop to a 7-nt bulge in an otherwise continuous helix. The deposit
(PDB 8TVZ, two instances agreeing to 0.44 A on the loop) shows the loop is KL-like (every
rest family within 0.060 nm of the 7PTQ motif) while its surroundings are not: the helix 3'
of the bulge continues the loop axis (170 deg), the helix 5' of it leaves at 118 deg,
kinking the helix by 69 deg. Under the KL motif the bulge half has no stem to weld and the
formed test scores a profile the loop does not follow (0 / 32.8 / 63.4 / 93.9 / 125.6 /
146.6 deg against the KL's 133 at rung 6, a 5-6 deg RMS miss). The branched motif supplies
cage, template, profile and gap target (1.004 nm) from one set of coordinates.

**The branch is caged softly.** The instances place the hairpin stem to 0.55 A and the
coaxial helix to 1.66 A of each other, the branch helix to 2.44 A: the 118 deg angle is
supported, its exact pose is not. Stiffness should scale as `1/sigma^2`, so the 78 edges
touching a branch site take `K_BKL_BRANCH = K_KL_PHYSICAL * (0.44 / 2.44)^2` = 975.5 pN/nm,
~30x softer than the loop cage; 78 distances to 20 sites still lock the angle. The value is
off-round on purpose: the pipeline selects edges by stiffness in places (`K_STACK` after
`k_stack_scale`, `K_KL_PHYSICAL` for the diagonal boost) and 975.5 sits outside every match
window. pyFuRNAce builds the branch's terminal pairs 5-9 A from the deposit pose, so the
branch cage starts far from rest; on such a design the line search can end `abnormal`, and
the label is reported, not tuned around.

### Design-coaxial seams are stack steps (`model/stacking.rs`)

A nick in one strand of a continuous duplex does not change the stacking. The builder's
segments are an indexing artefact (runs of `(i, j) -> (i + 1, j - 1)`), so a seam between
segments stacked end to end at build is a stack step, not a junction. Left as one backbone
edge and a 300 pN/nm strut it was the cheapest place in the lattice to absorb strain, and
seams hinged while interior steps stayed at rest. `coaxial_seam_stack` gives the seam the
interior step's members (both diagonals, the missing bending triples, the twist step and
the one-turn chords) at the same stiffness, rested on its own built geometry, so an
already-relaxed design pays nothing. The coaxial-junction strut and the seam braces stay.

The two diagonals take the roles a within-stack step gives them: `(i, j - 1)` is the
twist-dominant one and `(i + 1, j)` the bend-sensitive one, for the step `(i, j) -> (i + 1, j - 1)`.
Which seam pair plays `i` is read from the continuous strand across the seam, not from the
order the seam lists its pairs in; read from the order, about half the seams had the stiff
bend diagonal on the twist member and the reverse, so a nick hinged more easily one way than
the duplex it interrupts.

The seams chain stacks into runs for the twist and axis-bend terms (`merge_seam_segments`).
Each chain is entered at its free end, found by walking out from its lowest-numbered stack:
entered at an interior stack, it was cut there, and the joins behind that stack went
unrestrained by bending, which put the numbering, not the structure, in charge of where a
helix could kink.

### Reproduced axis tilt in the stacking fixture

The rise fixture's reference series is [0.290594, 0.276581, 0.263700, 0.256041, 0.256038,
0.263690, 0.276568, 0.290582, 0.301283, 0.305272], mean 0.27803490188353486. The periodic
spread (0.256 to 0.305 against a true 0.281) is not noise: `stack_axis` lands 4.47 deg off
the fixture's true axis (its documented bias, the reason for domain rule 7), and projecting
a spiral onto a tilted axis gives a periodic step. The mean is close to
0.281 * cos(4.47 deg) = 0.2801. The axis is what is imperfect, and reproducing it is the
requirement; do not "fix" the spread.

### Declared motifs (`model/motif_lock.rs`)

The design `.json` declares every motif and marks cells whose pairing it could not infer
from the dot-bracket (`autopairing = false`). Such a cell's declared pairs can be far from
the A-form rung (widths of 1.06-2.32 nm have been measured, none inside 1.0222 +/- 0.020):
resting them on the rung ideal is a different molecule, not an approximation. So
`motif_lock` cages the cell on its own coordinates: every edge the model carries between two
of its sites is re-rested on the motif distance (no second, disagreeing edge), and the
`aform` retarget does not reach a motif-governed nucleotide. No pose is applied: an
all-pairs internal distance cage is invariant under rigid motion. The Kabsch fit is still
measured, because its residual is how far the drawing departs from the declared motif.

- **A declared pairing is required.** A cell is caged only if it also declares a non-empty
  pairing: that asserts geometry the dot-bracket cannot express, where the export is the
  better authority. A cell declaring no pairing (tetraloops, in practice) asserts nothing the
  ideals do not describe. Those cells are reachable behind `motif_lock_unpaired` (off),
  because whether to hold them is unresolved: the layout draws a 4-nucleotide loop straight
  while the exporter's library geometry is folded (0.57 nm apart), and holding them was
  measured to cost formed loops and clashes.
- **Boundary edges.** A cage declares distances between its own sites only, so an edge with
  one end inside keeps its built rest or takes the `aform` retarget. Retargeting is
  adopted: left at built, a declared pair can stay rested many nm wide and the solve dies in
  one iteration.
- **What is not caged.** Stems, dovetails and utility cells (the A-form ideals are the
  better authority for a duplex), and the kissing-loop family (templated from 7PTQ and 8TVZ,
  which outrank a layout drawing). The exporter's type name is not the selector; overlap with
  a deposit-derived cage is detected on the nucleotides that cage reports as governed.
- **`MOTIF_LOCK_MAX_SPAN_FRACTION` = 0.3226.** A design imported from coordinates can
  declare one catch-all cell over most of itself, which would cage the whole structure to its
  drawing. The largest legitimate caged span measured is 0.2081 of its design, and a
  collapsed matrix puts at least half the design in one cell; 0.3226 is the geometric
  midpoint of 0.2081 and 0.5. It applies to drawn cells only: an import's lock file holds
  measured regions, and a compact natural RNA's rigid core legitimately covers 37-40% of the
  molecule (7EZ0 144 of 387 nt, 7R6N 142 of 354 under `--cage interactions`).
- **`aptamer_motif`** (off) cages every library aptamer a design carries at its reference
  deposit's geometry (`model::aptamer_motif`): iSpinach at 5OB3, the 34 nucleotides of the
  lock `import --cage interactions` writes for 5OB3, all member pairs at `K_KL_PHYSICAL`, a
  deposit pair the design lacks at `K_STACK`, existing edges re-rested. An instance is the two
  halves' letters, each within one strand, and the two pairs that bound the motif. Laid
  before the declared motifs, so an import's own lock over the same nucleotides is skipped.
  On the Traptamer (8TVZ import) the free aptamer is held (Kabsch 0.001 nm after relax) and
  the closed clasps bend the L stem at its U.U mismatch two pairs above it rather than the
  aptamer, whose lid the cage keeps intact where the deposit breaks it.
- **`motif_lock_validate`** (adopted) checks a cell's declared coordinates before caging and
  refuses a cage whose checks fail; the flag's note names the checks.

### The cage/helix boundary brace (`model/motifseam.rs`)

A caged motif meets its flanking helix at a base-pair step whose two pairs belong to
different authorities. The members straddling the boundary (two backbone steps, two
cross-diagonals, the bending triples centred on its four nucleotides) have a rest from
neither and keep the layout's drawing. Where that drawing is bad, a backbone step can be
rested near 1.1 nm against the ideal strand step's 0.509 nm; the wall, being rest-relative,
then admits a torn backbone that no rest-relative metric reports.

`motif_boundary_brace` writes the ideal A-form duplex onto the straddling members only: the
backbone steps take `helixfit::strand_step_nm`, the cross-diagonals `helixfit::duplex_rests`
(twist-dominant `(i, j-1)`, bend-sensitive `(i+1, j)`), and a bending triple takes
`helixfit::strand_turn_rad` only where its three nucleotides are three consecutive base
pairs. Rungs are never touched; a pair split across the boundary is counted and skipped.
Missing diagonals and triples are appended, as `coaxial_seam_stack` does. A move larger than
`DUPLEX_RETARGET_MIN_MOVE_NM` rides the rest continuation.

**Why it ships off.** Where it was measured, the brace closed the defect (the four boundary
steps back inside the deposit envelope, hard clashes 9 -> 6) but the final relax then
exited after 1 iteration at a 3.40e-4 gradient ratio, against 12 iterations at 1.21e-4
without it. A declared-motif cage fixes the motif's shape and has no opinion about its pose,
which is whatever the layout drew; the motif body moved as little as 0.01 nm relative to its
stack between built and relaxed. The brace then pulls a boundary against a body the model
cannot move. What would change this: place a caged motif as a rigid body from its reference
coordinates onto the ideal-duplex positions of its boundary pairs, then cage it, as a
kissing-loop template is placed. That proposal has to answer:

- whether the boundary pairs fix a pose (one boundary pair, or nearly collinear ones, leaves
  a rotation free, which must be detected and refused);
- boundary pairs often sit mid-stack, so placing from them asserts the motif's terminal
  duplex continues that stack's helical frame, which should be checked against the stack
  fit;
- what it touches: a placement step writing `pos_built` for the motif's sites moves the
  built geometry every downstream measurement uses (RMSD from built, built-rest braces, the
  crossover and duplex rest corrections, the cage-ramp trigger, every golden). It wants its
  own flag.

**A braced seam as bending stiffness.** `what_bracing_a_seam_is_worth_as_persistence_length`
(`#[ignore]`, a measurement) runs the axis-bend calibration over a 44-bp truss: contiguous
14.38 nm (+5 deg) / 14.36 nm (+15 deg); one seam cut 0.29 / 0.28 nm; that seam braced back
14.38 / 14.36 nm. An unbraced seam is a free hinge (98% of the bending stiffness lost), and
the reference stack behind the axis-bend constant is contiguous, so bracing cannot close the
gap between 14.4 nm and dsRNA's 60 nm.

---

## Solve terms

### The covalent wall (`solve/elastic.rs`)

A backbone step's COM length in deposited origami spans 0.35-0.91 nm, helical steps
0.38-0.62 nm, only loop, flank and linker steps reaching further. `K_BACKBONE` is fitted to
the helical population, so raising it would stiffen every helix. The wall (`WallBand`)
leaves that spring alone inside `[rest - 0.11, rest + 0.24]` nm and adds `K_COVALENT_WALL`
beyond, so a step is pulled past the deposit envelope only by a member at least as stiff as a
base pair. The band follows each edge's own rest (retargeted and motif-rested steps are
measured lengths), and is loose against the deposits so the 0.70-0.73 nm flank-into-loop
step is not penalised.

### KL diagonal boost ordering (`pipeline.rs`)

`kl_diag_scale` runs at the end of the kissing-loop work: the two stiffness rescales before
it match edges by value, and `K_KL_PHYSICAL` collides with one of those match values, so
applying it during construction would deliver an order of magnitude less than asked. The
delivered stiffness is read back off the model into the report, never computed as
`K_KL_PHYSICAL * scale`.

### Twist observable (`solve/twist.rs`)

Twist is the rotation of the base-pair frame about the helix axis; the truss has no axis,
so both `TwistAxis` modes take a chord between two rung midpoints as the local axis. A rung
midpoint sits 0.4-0.7 nm off the A-form axis, so midpoints trace a spiral. The `midpoint`
chord (one step) is tilted by that spiral and reads 37.2 deg/step on stems whose true twist
is 32.3; the fixed gain is absorbed by `TWIST_OBS_GAIN`. The `one_turn` chord spans eleven
steps, so its end midpoints share an azimuth and the chord is parallel to the axis: 32.3
deg/step, and 1.00 deg of change for a 1.00 deg/step rigid rotation. It needs at least
`MIN_ONE_TURN_BP` = 8 bp. `one_turn` is adopted; `midpoint` is the legacy observable. Both
rest at the built geometry; they differ in how a relaxed geometry that moves midpoints
radially without turning rungs is priced.

### Axis curvature (`solve/curvature.rs`)

Every truss constraint is local to a base-pair step. Four points with six fixed distances
are rigid, so a step at rest fixes its own shape but not how its axis is oriented relative to
the next once small residuals are allowed: a stack can turn its axis while every edge sits at
rest. Built geometry reads under 2e-3 deg/step on the curvature observable; after a relax
without the term, medians of 0.6-2.0 deg/step and maxima far above were measured.

`K_CURV = (B_BEND / RISE_NM) / CURV_OBS_GAIN^2`: a worm-like chain of modulus `B = kT * Lp`
bent by `dphi` over arc length `h` costs `0.5 (B/h) dphi^2`. With `Lp` = 60 nm, `B` = 256.8
pN*nm^2 and `B/h` = 913.9 pN*nm/rad^2 at `h` = 0.281 nm. The constant is calibrated in the
observable's own coordinate, hence `1/gain^2`. For scale, `K_TWIST_ONE_TURN = C/h` = 1523
against 914, the expected ratio for dsRNA's `C` = 428 and `B` = 257 pN*nm^2.

`curvature_wall` is opt-in (off). Where crossover and kissing-loop geometry demands turns
the derived compression ceiling forbids, the capped strain relocates rather than disappears
and the export gets worse; the numbers are in
[term_reference.md](term_reference.md#why-the-flag-ships-off). A per-step ceiling is also
only necessary, not sufficient, for back-mappability: the exporter's representable set is a
chain of planar arcs each within its own bound.

The single-step thermal scale `sqrt(h / Lp)` = 3.92 deg exceeds the 3.15 deg/step ceiling;
that is a statement about extrapolating a worm-like chain to 0.281 nm. The observable is
the turn between two axis estimates each averaging three windows, a coherent bend over about
five steps, whose thermal value `sqrt(5h / Lp) / 5` = 1.75 deg/step is below the ceiling.
Real RNA localises sharp bends at bulges, kink-turns, internal loops and junctions, so a
stack where the cap stays active suggests a motif the segmentation is missing.

### Clasps: weak hinges and two isomers (`model/clasp.rs`, `pipeline.rs`)

A clasp is a kissing loop the relax has to pull shut, because it is drawn open (its worst drawn
rung beyond `KL_WAS_CLOSED_MAX_NM` = 1.5 nm, the report's "traveled" test); a loop left open by
its role is not one, and nor, by default, is a loop joined to another copy (`clasp_joins`, off
since 2026-10-09). A joined loop pulls nothing through its own tile, so softening it only frees
the arms that set how the copies sit: with joins softened, the 6HB-C young (type-2) dimer
relaxed lower inside out than facing (563.5 against 616.8 pN·nm), and its facing offsets ended
within 1.7-4.7 pN·nm of each other, the kept one set by the ramp protocol. With joins at full
stiffness its walk and facing starts reach the same arrangement (679.23 and 679.68), 0.84 nm
from 9ZCC by shape, though the barrels sit 11.9 nm apart (9.9 in the deposit) and nearly
parallel (6 deg against 31). Its stems are the stacks holding the
first paired nucleotide within `CLASP_STEM_REACH` = 3 steps outside each loop half.

The crossover-angle, propeller and curl records on those stems are scaled by `clasp_scale`
(0.01) through the whole relax, so a clasp's hinge is weak: a closing clasp pulls the junction it
attaches through into the conformer it needs. `clasp_retighten` restores full stiffness after
the fold; it is off, since restoring or re-resting the hinges both fitted the deposits worse.
The rule reads loop geometry, roles and joins only, so a circular permutation of the strand
softens the same stems. A design with no clasp keeps empty weights and is bit-identical.

Stacking across a seam at a clasp stem's crossover is softened with the crossover's other
restraints: its struts and bend triples take `clasp_scale` when one of the seam's four
nucleotides is on a stem stack or one covalent step (backbone or crossover) from it
(`seams_at_stems`). Without this, the seam's full-stiffness stacking held the junction the
clasp rule had made weak.

A clasp closes in one of two isomers, like hands clasped with either thumb on top: the young and
mature deposits of one barrel tile (7PTK, 7PTL) differ this way. `clasp_isomer_other` names the loops to close the
other way. Each named loop's hairpins start turned 180 degrees about their own stem axes
(`other_isomer_start`), and a join through it places the partner copy from the loop interface
turned 180 degrees about the loop duplex's screw axis (`half_turn`). Both turns are needed:
either alone leaves strain in the loop terms (633 pN*nm in the register term with the stem
turn only, 286 in the loop stacking with the interface turn only, on the 9ZCC barrel dimer), and
with both the loop forms unstrained. Samples hold a mix, so the choice is the user's.

### The final crossover stage (`solve/xobend.rs`, `rnatwine-run` session)

At a crossover the deposits' helices bend away from the helix they cross to, and the two
helices cross at a larger angle than the drawing's parallel ones. The axis-bend term rests
every window on the drawing's curvature, which is zero, so it held the helices straight and
parallel there. With `xo_stage` the relax is followed by a second relax from its result, the
final crossover stage (`Flags::final_stage`), with three changes:

- **Crossover bend** (`xo_bend`): one record per helix per crossover with `LEV` = 4 stacked
  pairs on each side. The reading is the angle between the rung-difference axes before and
  after the crossover pair, in the plane toward the partner helix's pair; harmonic, stiffness
  `xo_bend_k`, about `XO_BEND_REST_DEG` = -8.4 degrees (away from the partner), the median
  over the 36 records of 7PTL, 7PTK, 7PTQ and 7PTS read on C1' atoms. The drawings read 0. A
  crossover is a covalent step between paired nucleotides of two stacked runs through at most
  two unpaired nucleotides; a crossover nearer a run end than `LEV` gets no record.
- **Propeller rests** move `xo_propeller_offset_deg` (16 degrees) off the drawn angle, at
  `propeller_scale` = `xo_propeller_scale` (1.5): the deposits cross about that much more
  than the drawing on average, and their per-crossover angles were too scattered to use one
  by one.
- **The domain-bend drive is off**: the fold is done.

The terms act once the fold has found its basin: from the drawing, the crossover bend pulled
the young 6HB-C tile out of its conformer. Each stage is a whole relax (an assembly's
junction-state search included); the report gives the first stage's energy, termination and
iterations, and the energy reported is the final stage's. `score` builds the final stage's
model. `xo_final` marks the stage's own relax and is refused together with `xo_stage`.

### Progressive helix stiffening (`solve/axisbend.rs`)

With `axis_bend_onset_deg` above 0 the axis-bend term is `k (d^2/2 + d^4 / (4 ks^2))` for a
window `d` off its rest, `ks` the onset: bending costs what the harmonic did up to about the
onset and stiffens beyond it, so a helix bends smoothly but does not kink at one step. Beyond
`AXIS_BEND_LINEAR_BEYOND` = 3 onsets it continues linearly at the slope reached there, so a
window built far off cannot dominate a line search. The law is harmonic through the stiffness
ramp, then phased in at full stiffness with the onset at 8, 4 and 2 times its target
(`AXIS_BEND_ONSET_PHASE_IN`) before the final relax: charged at once, a start built sharply
bent failed in its first iterations. The adopted 2.2 deg/step is the softest onset that removed
the young barrel tile's kinks without failing a start; onsets from 1.0 to 3.0 left the other test
designs where the seam fix alone puts them.

### Curl polish (`pipeline.rs`, `solve/curl.rs`)

Curl descends a frozen-axis gradient, an approximation of its energy that every result depends
on (see [term_reference.md](term_reference.md)). Where little else is left, on a structure
imported nearly at rest for instance, the approximation is most of the gradient and the relax
stalls. With `curl_polish` (adopted), a final relax whose gradient ratio stays above
`STALL_GRAD_RATIO` is continued from its end with curl's exact gradient
(`CurlTerm::accumulate_consistent`: per record, central differences over the flanking and axis
nucleotides, about ten times the frozen cost), before any stall kick, and kept on the kicks'
rule. A kept polish leaves curl exact for the rest of the fold. A relax that converges never
runs it, so its result is unchanged. The report gives the energy, the gradient ratio, the
iterations and how far the sites moved.

### Stall kicks (`pipeline.rs`)

A final relax whose gradient ratio stays above `STALL_GRAD_RATIO` is restarted from its own end
with every site displaced by a Gaussian of `stall_kick_nm` (0.03 nm, a tenth of a base-pair
step), up to `stall_kicks` (3) times while it stays stalled. A kick is kept only if it converges
where the current result did not, or ends lower at the same status, so a converged result is
never touched. The generator is seeded (`STALL_KICK_SEED`), so a run is reproducible; a
different seed can land a stalled case slightly differently. The report lists every kick.

### Junctions across strand breaks (`solve/junction.rs`)

A crossover or linker junction needs its two stacks joined along one strand: the sequence gap
is measured only between nucleotides of the same strand. Before, stacks merely numbered next to
each other across a break (an assembly copy boundary, a multi-strand tile's strand ends) were
joined, with rests read from the placement. A coaxial stack across a nick is still found.

### Other term constants

| constant | value | source |
|---|---|---|
| `bendbalance::K_BEND_BALANCE` | 8.0e4 pN*nm per unit `s` | `s` is dimensionless, O(0.1); calibrated by sweep. Lower values leave stretched bonds at the KL-stem interface; much higher over-deform the backbone |
| `chirality` flip energy | ~10 kT (43 pN*nm) | `flip_energy` is what to calibrate `k_chi` against: a flipped step thermally inaccessible without overwhelming bending |
| `crossover::CROSSOVER_K_BAND` | 1235 pN*nm/rad^2 | geometric mean of a stacking-derived value and an equipartition estimate from observed within-position motion (an upper bound, since observed motion understates thermal motion) |
| `crossover::KL_COAX_K` | 979 pN*nm/rad^2 | the continuous-duplex value: a formed loop plus its two stems is one helix |
| `klregister::K_REGISTER` | 30 pN/nm per nt | sized against the KL attraction it supplements; the adopted `kl_register_scale` 8.0 gives 240 |
| `propeller::K_PROPELLER` | `2 * 3.4 * 6.9477 / (25 deg)^2` ~ 248 pN*nm/rad^2 | a GC/GC stack, 3.4 kcal/mol = 23.6 kT, costed at the 25 deg natural interhelical bend |

The point-contact term (`solve/contact.rs`) is not on the solved model; its constants are
for reporting and the term's own tests. `K_REPULSION` = 50 pN/nm is deliberately soft
(comparable to the energy-derived KL value), `DESIGNED_FLOOR_NM` = 0.40 nm is the lower
edge of the designed-contact band (designed helix packing sits near 0.43-0.51 nm; closer is
a defect, never exempted), and `SOFTCORE_EPS` = 22.3 pN*nm makes a 0.30 nm approach cost
5.0 kT and 0.21 nm 15.6 kT (more than the 4.4 kT of a 5 deg/bp bend of an 11-bp stack),
leaving the 0.40 nm packing shell nearly free.

`io::pyfurnace_pk::stiffness_pn_per_nm` is the per-loop constant implied by the annotated
free energy, `k = 2|E| / d^2`. It is not the restraint; loops take `K_KL_PHYSICAL`.

---

## Reproduced upstream reader behaviour (`rnatwine-core/src/io/top.rs`)

Both must not be fixed:

- The new-format branch keeps the base-only token `G` from a legacy line `0 G -1 1`,
  returning a one-character sequence instead of running the legacy loop.
- The legacy branch runs only when line 2 has no all-base token, then iterates `lines[1:]`,
  which still includes line 2, filtered by its own ACGUT check; the first nucleotide is lost
  either way.

---

## Export constants

| constant | value | source |
|---|---|---|
| `pdb::kl::KL_END_RELAX_MIN_ANG` | 2.0 A | outer KL nucleotide distance from its coarse site above which the retracted `kl_relax_ends` would move it; measured split: run centres 0.39-0.89 A, drifting ends 2.5-11.75 A |
| `pdb::kl::KL_REFIT_SITE_WEIGHT` | 1.0 | `cost = sum(bond error^2) + w * sum(site error^2)`; calibrated upstream for stiffened junctions; 0.05 and 4.0 both do worse (clashes, over-frozen bodies) |
| `pdb::kl::AA_LIB_SEP_ANG` | 13.11 A | A:A pair from the 180KL library motif (19.2 deg glycosidic angle), not the Watson-Crick generator's 10.86 A at 76.0 deg; the coarse model's 10.22 A is separate from both |
| `pdb::repair::LINK_O3_P_ANG` etc. | O3'-P 1.61 +/- 0.01, P-O5' 1.60 +/- 0.01, O5'-C5' 1.42 +/- 0.01, O3'-C5' 3.29 +/- 0.31 A | crossover phosphate rebuild targets |
| `pdb::repair::LINK_O3_C5_MAX_ANG` | 4.20 A | longest O3'-C5' a phosphate can bridge (fully extended 4.63 A, less bond-angle cost); a wider step is reported unrepaired |
| `run::pdb_source::INTER_RESIDUE_MAX_ANG` | 2.5 A | longest O3'-P still drawn as a bond; looser than the 1.45-1.75 A acceptance band (`repair::BOND_TOL_ANG`) so a 1.9 A defect still shows as connected |
| `run::camera::SIGN_DEADBAND` | 1e-6 nm | four orders below the 0.34 nm rise, far above the ~1e-13 nm projection noise |
