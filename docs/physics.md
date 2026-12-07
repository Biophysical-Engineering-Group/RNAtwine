# Physics notes

This page gives the units and where each boundary sits, the tuned constants and what they are
fitted against, and the upstream behaviors RNAtwine reproduces on purpose. Energies are in
pN·nm and lengths in nm, unless marked A (Ångström) or oU (oxDNA units, `units::OXU_TO_NM`).
`kT` = 4.28 pN·nm. Coarse sites are oxDNA centers of mass, one per nucleotide ("the COM
footing").

---

## Deposit-derived constants (`rnatwine-core/src/units.rs`)

### Crossover rest length: `CROSSOVER_REST_NM` = 0.920

The rest is the COM span of a helix-to-helix crossover step in deposited RNA-origami cryo-EM
structures: 88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL and 7PTK, each C1' mapped onto the
COM footing in its own helix frame. The pooled value is 0.920 +/- 0.066 nm
(`CROSSOVER_REST_SD_NM`), with per-deposit means from 0.881 (7PTQ) to 0.964 nm (7PTL). Across
the same crossovers the C1'-C1' distance is 8.86 +/- 0.72 Å and O3'-P is 1.60 Å. The
inter-helix axis separation is 21.3 Å at the crossover against 24.9 Å a turn away.

pyFuRNAce builds crossovers at 1.111 nm (1.011 nm in some designs). Rested on that built span,
the relaxation holds it, and the exporter reproduces a crossover C1'-C1' of 10.3-10.5 Å that no
phosphate rebuild can bridge (O3'-P 7-8 Å). Under `crossover_rest_source = "deposit"`
(adopted) every crossover edge rests on `CROSSOVER_REST_NM`, so the network starts ~0.19 nm
strained at each crossover and relaxes toward the deposit span. `"inferred"` rests each
crossover on the design's own shortest crossovers (`infer_crossover_rest`).

The longest crossover span in the two deposits available as files (7PTQ chain C, 16
crossovers, and 7PTL chain B, 20, on the mass-weighted heavy-atom COM) is 1.044 nm. Their 36 steps have mean 0.879 +/- 0.054, median 0.886 and range 0.786-1.044.
The same pass gives the covalent per-deposit medians 0.506 / 0.510 nm behind
`COVALENT_STEP_MEDIAN_NM` (0.51). The other three deposits are not on hand, so 1.044 is a floor
on the pooled maximum.

### Crossovers are found by topology under `deposit`

`classify_edges_topological` labels a covalent step `i -> i+1` a crossover when four things
hold:

- both nucleotides are paired, and their partners are not consecutive;
- the helix does not continue over an opposite-strand bulge (every nucleotide between the
  partners unpaired, a kissing-loop loop counting as unpaired);
- the two pairs fail the coaxial test: pair midpoints closer than `COAXIAL_STEP_MID_NM`
  (0.6 nm) with rung vectors within `COAXIAL_STEP_RUNG_DEG` (60°: the twist across a stack of
  two helices runs to 59° at the 95th percentile of the stacks measured, below);
- neither nucleotide is in a kissing-loop pair, since a stem-to-loop weld is not a crossover.

The built span plays no part. A 1.011 nm crossover (1.187 oU, under the 1.2 oU threshold
below) is therefore classified, and a stretched linker touching an unpaired nucleotide stays
backbone with its built rest.

### `CROSSOVER_THRESHOLD_OXU` = 1.2 reproduces an upstream defect

On the `inferred` path a backbone step longer than 1.2 oU is a crossover. The adopted path
classifies by topology and does not read the constant. 1.2 is too high for designs
whose crossover steps land just under it, and those steps are all labeled
`EdgeClass::Backbone` with no warning. Crossover rest length is the only strain
`build_elastic` introduces (every other rest is measured from the built geometry), so such a
network starts at zero energy with nothing to redistribute. `crossover_rest_from` then
returns `NaN` and `infer_crossover_rest` returns 0.0, and neither raises. Do not change the
constant. `classify_edges` takes the threshold as a parameter: pass
`CROSSOVER_THRESHOLD_INCLUSIVE_OXU` (1.15) to catch those crossovers.

### Covalent step envelope

`COVALENT_STEP_LOWER_NM` = 0.40 and `COVALENT_STEP_UPPER_NM` = 0.75 pool every
consecutive-residue step of the two deposits on hand (4.08 Å cryo-EM, 544 and 720 residues,
1262 steps) on the mass-weighted heavy-atom footing, setting aside the 36 whose coarse
counterpart is a crossover. The remaining 1226 steps have median 0.508, 1st percentile 0.40
(12 below, minimum 0.346), 99th 0.699 and 99.5th 0.742, with 6 above 0.75 and a maximum of
0.910. The 36 helix-jumping steps form a separate mode, 0.786-1.044 nm, mean 0.879 +/- 0.054.

The upper limit is the 99.5th percentile rounded up, so it admits the longest step a real
structure makes without a helix change. That step runs from the second 5' flank nucleotide
into the first loop nucleotide of a kissing loop, `kl_motif::KL_MOTIF_FLANK_STEP_INTO_LOOP_NM`
(0.715 mean, 0.683-0.754 over the eight loop halves of 7PTQ). The limit is an envelope rather
than a hard ceiling: 6 deposit steps exceed it.

`K_COVALENT_WALL` = 7.5e4 pN/nm is the adopted effective rung stiffness (see the wall below).
A single-stranded linker step is about 1.8x softer than a helical one in the deposits (variance
ratio 0.5682); the model does not soften it. The equipartition figures are in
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

`kappa_from_ei` converts `EI` (pN·nm²) to the internal `k_bend`. The internal bending energy
is `1/2 k_bend theta^2 / l` with `l` in oU, and the continuum form is `1/2 EI theta^2 / l` with
`l` in nm, so dividing by `OXU_TO_NM` puts both on one scale.

### Adopted physics values

`K_DIAGONAL_BEND` = 8300.0, `CURL_SCALE` = 0.0159 and `K_STACK_SCALE` = 4.0 are what
`configs/adopted.toml` sets for `k_diagonal_bend`, `curl_scale` and `k_stack_scale`, and are the
single source that `Flags::adopted()`, `Flags::default()` and `pipeline::K_STACK_SCALE_DEFAULT`
read. `K_DIAGONAL_BEND` is fitted to duplex mechanics alone. With the five duplex-calibration
constants held at their values (below), the relaxed imported duplex of 40, 60 and 100 bp was
fitted to the calibration's own targets at 298 K (S 350 ± 100 pN, Lp 60 ± 3 nm, C 100 ± 5 nm,
D 11.5 ± 3.3, each residual weighted by 1/half-width) over `k_diagonal_bend` 4000-16000 pN/nm.
The minimum of the parabola through 7000-9000 is 8332 (8329 with 160 bp added, read
tension-only as the calibration reads it), rounded to 8300 as the other calibration constants are. No deposited structure enters the fit. Until 2026-12-05 it
was 8065.0, from a screen against 7PTL, 7PTK and EMD-13592. The knob keeps `Measured`
provenance, so a departure is reported as leaving 8300.0. `CURL_SCALE` is kT over the variance
of the 46 curl records in five deposits (`units::CURL_SCALE`).

`K_STACK_SCALE` was 0.25 until P8f (2026-10-27). At 0.25 the stems that carry a joining kissing
loop bent 52–67° in the ROAD 3H-4DT ring of 3 (20–25° in the observed ring of 5) at about a quarter
of dsRNA's bending cost, and the ring scan picked 3. At 4.0 the scan picks 5, narrowly (0.2 kT below the ring of 4). The 7PTL and 7PTK C1′ RMSDs
(0.951 and 0.715 nm), the EMD-13592 sheet twist (−2.303°/nm against −2.833) and its map fit (0.237 nm)
are unchanged within 0.01 nm. 8.0 was tried and rejected (the ring of 3 crumples). On the ideal 44-bp stack
the truss alone delivers 27.4 nm at 4.0 (14.4 nm at 0.25) and truss + axis_bend 73.4 nm (60.4), inside the
measured dsRNA range of 57-72 nm (Lipfert et al. 2014; Abels et al. 2005; Kebbekus et al. 1995).

The builder emits `model::build::K_DIAGONAL_BEND_SOFT` = 459.5 on the bend-sensitive
diagonal, and `k_diagonal_bend` rescales those edges: `None` leaves 459.5, and `Some(8300.0)`
is the adopted stiffness, fitted to duplex mechanics (above).

---

## Built-geometry validation (`rnatwine-core/src/analysis/validate.rs`)

`rnatwine validate` judges the built coordinates against absolute limits rather than against
rest. The covalent wall follows each edge's own rest, because retargeted bulge,
crossover-flank and motif-rested steps are measured lengths it must not contest. A step the
design tool drew at 2.33 nm therefore carries a 2.33 nm rest, and no rest-relative test can
see it. Scoring the same coordinates against absolute limits makes "design-placed" a measured
set: an exported backbone defect either sits on a step the input already put outside these
limits, or it is the model's or the exporter's.

`validate` also prints the drawing's hard contacts (`hard contacts` line): pairs under
`CLASH_HARD_NM` (0.26 nm since P8d; 0.45 nm before) by the report's exclusions, grouped by the stems or unpaired runs they
join (`report::hard_contacts_within`). No start clears them; an assembly prints the same count
for one copy beside its `start overlap:` line (`drawn tile:`). At the 0.45 nm line, of the 13
ROAD designs, ZigZag-B-2X read 83 and the others 0 to 3, each a single contact at 0.43-0.45 nm.

Three classes, all on the COM footing, are judged on `pos_built`:

- `unreachable_linker`: a covalent step longer than `REACH_INTRA_NM` =
  `COVALENT_STEP_UPPER_NM` (0.75) inside one helix, loop or linker, or longer than
  `REACH_CROSSOVER_NM` = `CROSSOVER_REST_NM + 3 * CROSSOVER_REST_SD_NM` (1.118) for a
  helix-jumping step. The deposits hold two populations (above), and one limit would either
  read every crossover as unreachable or admit any linker. The crossover limit is three-sigma
  on the five-deposit pool, because 36 steps cannot support a percentile. It sits above the
  1.111 nm the design tool draws, whereas the two-deposit subset's three-sigma (1.041) would
  flag every crossover. A step whose nucleotides pair into non-adjacent partners without
  forming a crossover is a coaxial seam and takes the intra-helical limit. Its pairing topology
  is printed beside its class.
- `compressed_step`: below `STEP_FLOOR_NM` = `COVALENT_STEP_LOWER_NM` (0.40), for every class
  (the helix-jumping steps' own minimum is 0.786).
- `malformed_rung`: a base pair departing from `RUNG_TARGET_NM` = `KL_TARGET_NM` (1.0222) by
  more than `RUNG_TOL_NM` = 0.02. That is the largest departure a deposited pair shows on this
  footing, rounded up (0.0141 nm over the six loop rungs of `KL_MOTIF_COM_SITES_NM`,
  0.0195 nm over its four stem-terminal pairs). A real pair therefore never trips it, and a
  design drawn at the target scores zero. Pairs of a loop open at build carry no rung edge and
  are left out.

Read the reported length as well as the count: the deposits make a step just above 0.75 nm in
under 1% of cases, so it is rare rather than impossible.

**Acceptance test.** With `--export-steps`, `parse_export_steps` and `scoreboard` join an
external per-step export diagnostic against the built-defect table by nucleotide pair. Every
exported backbone defect must sit on a built defect, and the residual is what the exporter
work is measured against. A defect with no built step defect but a nucleotide in a malformed
rung is counted apart.

---

## Model construction

### Duplex rest lengths (`model/helixfit.rs`)

`duplex_rests(p)` measures the three rest lengths of a base-pair step on `ideal_duplex`: the
rung `i -> j`, the twist-dominant cross-diagonal `i -> j-1` and the bend-sensitive `i+1 -> j`.
They follow the five shape parameters, and at `HelixParams::default` they are 1.022147 /
1.267775 / 0.832680 nm. Otherwise `build_elastic` takes all three from the input coordinates,
which makes them properties of the exporting tool: a declared pair drawn 5.4 nm apart is
rested 5.4 nm apart, and the relaxation preserves the error. The build therefore substitutes
these values for every declared pair.

Consistency checks:

- The rung agrees with `KL_TARGET_NM`, reached independently through the formed kissing-loop
  separation, to -5.3e-5 nm. The unit test holds 1e-3 nm. A failure means the footing moved,
  and the bound must not be widened.
- `validate::RUNG_TARGET_NM` is the same constant.
- A healthy exported stack measures 1.0222 / 1.2678 / 0.8326 nm, so a well-built pair moves by
  ~1e-4 nm.

The construction is the coarse duplex. `model::aform`'s all-atom screw is a different object:
its coarse-site offset inside a residue frame is not one of its constants, and measured via
C1' and the `kl_motif` footing map it reads 0.03-0.08 nm away.

`helixfit::AFORM_RISE_NM` (0.2800) is the ideal-duplex generator's rise for PDB placement.
`model::stacking::AFORM_RISE_NM` and `solve::twist::RISE_NM` (0.281) are the step the energy
terms are calibrated against. Do not unify them, or either the exporter geometry or the
solved energy changes. `fit_segment` uses fixed shape parameters.

### Crossover rest retargeting (`model/build.rs`)

`correct_crossover_rest` retargets a backbone step that is index-consecutive, longer than
`CROSSOVER_REST_MAX_NM` and paired at both ends (a bulge step touches an unpaired nucleotide).
It never compares against an expected length, which varies by design family. Without it a
crossover step can be held 2-3x too long through every relaxation (an O3'-P step near 1.60 Å
read as 3.65 Å). `CROSSOVER_REST_BUILT_NM` = 1.111 is the pyFuRNAce span the retarget rests
such a step on. A long crossover
is a sugar rotation rather than a stretched chain (the deposited O3'-P is 1.61 Å across the
C1'-C1' range). Under `crossover_rest_source = "deposit"` every crossover edge already rests
on the deposit span, so the retarget finds nothing to do.

### Kissing-loop motif on the COM footing (`model/kl_motif.rs`)

The deposited motif was measured on C1' atoms. The truss sites sit at 0.93 of the C1' radius
and 0.032 nm along each strand's 5'->3' direction from it, measured on the stems both
structures share. Baking C1' distances into a COM cage would ask the loop for a 1.053 nm rung
and a 0.905 nm radius where the surrounding stems are built at 1.022 and 0.755, whereas the
converted motif asks for 1.029 and 0.842. Three rungs therefore differ on purpose:
`KL_TARGET_NM` (1.0222, the export's stem rung), `rung_nm()` (1.029, the deposited loop's COM
rung) and the C1' rung (1.053).

The formed test's observable, the unsigned angle between rung vectors, also sees each rung's
tilt out of the plane normal to the axis. The footing map tilts every rung equally, so the
motif's reference profile under that observable (133° at rung 6) is below both its twist
about the axis (157°) and the C1' profile (140°). Scoring a COM-caged loop against the C1'
profile would read a perfectly formed loop as 5.7° RMS off.

**Every loop is caged, closed at build or not.** The motif supplies the cage rests, the
register/pose template, the formed test's profile and its gap target from one set of
coordinates. A loop closed in distance at build (every rung within 0.15 nm of 1.0222 nm)
still reads ~7° off the motif profile, so caging only open loops would make the outcome depend
on how closed the export happens to be. A closed loop's built rung and diagonal stack edges
are omitted. Kept beside the cage they would pull the shared pairs toward coarse rests at
stack stiffness against it, and duplicated they would double it.

**Flanks are motif sites.** The three unpaired nucleotides between each loop half and its stem
sit within 0.35-0.63 Å of one another across the four 7PTQ loops after superposition, tighter
than the stem-terminal pairs the weld cage holds. Outside the cage they would be the softest
members where the cage pulls hardest, and the longest backbone edges of every design with
kissing loops. The step from the second 5' flank into the first loop nucleotide is 0.71 nm in
every deposited loop. A covalent step between two motif sites therefore rests on the motif
distance (one edge, no duplicate), bending triples over three motif sites rest at the motif's
angle, and the bulge and crossover rest retargets stand aside for them. For the
branched motif, only the flanks the two 8TVZ instances agree on are caged: the hairpin's first
5' flank differs by 4.6 Å between them and is left to the chain.

`KL_STEM_K` = 5.0e4 pN/nm (kissing-loop to stem braces) is calibrated to A-form helix
rigidity. At `K_STACK` the interface would be ~11x stiffer than the helix interior.

### Branched kissing-loop motif (`model/bkl_motif.rs`)

A bKL kisses a hairpin loop to a 7-nt bulge in an otherwise continuous helix. The deposit
(PDB 8TVZ, two instances agreeing to 0.44 Å on the loop) shows a KL-like loop, with every rest
family within 0.060 nm of the 7PTQ motif, inside surroundings unlike a KL's. The helix 3' of
the bulge continues the loop axis (170°), and the helix 5' of it leaves at 118°, kinking the
helix by 69°. Under the KL motif the bulge half has no stem to weld, and the formed test
scores a profile the loop does not follow (0 / 32.8 / 63.4 / 93.9 / 125.6 / 146.6° against the
KL's 133 at rung 6, a 5-6° RMS miss). The branched motif supplies cage, template, profile and
gap target (1.004 nm) from one set of coordinates.

**The branch is caged softly.** The instances place the hairpin stem to 0.55 Å and the coaxial
helix to 1.66 Å of each other, and the branch helix to 2.44 Å. The data support the 118°
angle, while its exact pose stays uncertain. Stiffness should scale as `1/sigma^2`, so the 78
edges touching a branch site take `K_BKL_BRANCH = K_KL_PHYSICAL * (0.44 / 2.44)^2` =
975.5 pN/nm, ~30x softer than the loop cage. 78 distances to 20 sites still lock the angle.
The value is off-round on purpose: the pipeline selects edges by stiffness in places
(`K_STACK` after `k_stack_scale`, `K_KL_PHYSICAL` for the diagonal boost), and 975.5 sits
outside every match window. pyFuRNAce builds the branch's terminal pairs 5-9 Å from the
deposit pose, so the branch cage starts far from rest. On such a design the line search can
end `abnormal`, and the report gives that label as it is.

### Design-coaxial seams are stack steps (`model/stacking.rs`)

A nick in one strand of a continuous duplex leaves the stacking as it is. The builder's
segments are an indexing artifact (runs of `(i, j) -> (i + 1, j - 1)`), so a seam between
segments stacked end to end at build is a stack step rather than a junction. Left as one
backbone edge and a 300 pN/nm strut, a seam would be the cheapest place in the lattice to
absorb strain, and seams would hinge while interior steps stayed at rest.
The seam stack step gives the seam the interior step's members at the same stiffness: both
diagonals, the missing bending triples, the twist step and the one-turn chords. They rest on
the seam's own built geometry, so an already-relaxed design pays nothing. The coaxial-junction
strut and the seam braces stay.

The two diagonals take the roles a within-stack step gives them. For the step
`(i, j) -> (i + 1, j - 1)`, `(i, j - 1)` is the twist-dominant one and `(i + 1, j)` the
bend-sensitive one. Which seam pair plays `i` is read from the continuous strand across the
seam. Read from the order in which the seam lists its pairs, about half the seams would carry
the stiff bend diagonal on the twist member and the reverse, and a nick would hinge more
easily one way than the duplex it interrupts.

The seams chain stacks into runs for the twist and axis-bend terms (`merge_seam_segments`).
Each chain is entered at its free end, found by walking out from its lowest-numbered stack.
Entered at an interior stack, the chain would be cut there, and the joins behind that stack
would go unrestrained by bending: the numbering, not the structure, would decide where a
helix can kink.

### Joins between copies can be stacked across their nicks

A duplex join between copies (a sticky end, an inverted cap, or a palindromic duplex declared on
the A-form family) continues a stem on each copy, as a nicked stem continues within one design.
Since 2026-10-19 (one model: every inter-copy duplex join stacks across its nicks) RNAtwine treats each such join as one more segment, and each of its two nicks as a seam to the stem it continues. The seam test is
topological: a strand runs covalently from the join's end pair into the stem's end pair, on a
step that is not a crossover. The seams take the members of a design seam (both diagonals and
the missing bending triples), and the twist, curvature and axis-bend terms read the runs they
merge. A join that the phase gate reads open where the solve starts is left unstacked in that
solve, as its cage takes rungs only, and the final crossover stage, which starts from the
formed join, stacks it. A formed join can sit off its ideal geometry, as when it closes a ring
or a tube, so every stack record across a join rests where that join is seated: the next
copy is moved rigidly onto the join's ideal A-form duplex from the copy before it. A join the placement seated rests on the build itself, so a
two-copy join is stacked exactly as the same duplex drawn in one design with two nicks.
A kissing loop declared on the A-form family is a loop, not a duplex join, and is not stacked.
A duplex written as adjacent joins (a sticky end declared as two half-site joins) is one
joint: joins whose pairs continue one helix are merged before the seams are found, so the
duplex takes one segment and a seam at each nick, as when it is written as one join. Each
half still takes a cage of its own, so the two wordings are stacked alike, and capsuled alike
(one helix pseudo-segment and one set of join floors for the duplex), but not caged alike.
Until 2026-10-19 the flag was off by default because closed tubes regressed with it on; the
regression set was re-run on the consistent gradients (the Shu rings unchanged to the bit, the Shu
feet +36.405 pN nm with their nicks held at 0.404-0.406 nm, and closed tubes converged with no hard
clash, narrower and rounder). With it off (the legacy
set), each join stays a helix of its own.
*In the code:* `Flags::assembly_join_stack`, `stacking::DuplexJoint`,
`merge_continuous_joints`, `joint_seams`, `seated_frame`, `pipeline::JointStack`.

### Reproduced axis tilt in the stacking fixture

The rise fixture's reference series is [0.290594, 0.276581, 0.263700, 0.256041, 0.256038,
0.263690, 0.276568, 0.290582, 0.301283, 0.305272], mean 0.27803490188353486. The periodic
spread (0.256 to 0.305 against a true 0.281) is systematic. `stack_axis` lands 4.47° off the
fixture's true axis (its documented bias, the reason for domain rule 7), and projecting a
spiral onto a tilted axis gives a periodic step. The mean is close to 0.281 * cos(4.47 deg) =
0.2801. The axis is what is imperfect, and reproducing it is the requirement, so leave the
spread as it is.

### Declared motifs (`model/motif_lock.rs`)

The design `.json` declares every motif and marks cells whose pairing it could not infer from
the dot-bracket (`autopairing = false`). Such a cell's declared pairs can sit far from the
A-form rung: widths of 1.06-2.32 nm have been measured, none inside 1.0222 +/- 0.020. Resting
them on the rung ideal would describe a different molecule. `motif_lock` therefore cages the
cell on its own coordinates. Every edge the model carries between two of its sites is
re-rested on the motif distance (no second, disagreeing edge), and the `aform` retarget stays
off a motif-governed nucleotide. No pose is applied, because an all-pairs internal distance
cage is invariant under rigid motion. The Kabsch fit is still measured, since its residual is
how far the drawing departs from the declared motif.

- **A declared pairing is required.** A cell is caged only if it also declares a non-empty
  pairing, which asserts geometry the dot-bracket cannot express and where the export is the
  better authority. A cell declaring no pairing (tetraloops, in practice) asserts nothing
  beyond what the ideals describe. These cells are not held. The layout draws a 4-nucleotide loop
  straight, whereas the exporter's library geometry folds it (0.57 nm apart), and holding the
  cells costs formed loops and adds clashes.
- **Boundary edges.** A cage declares distances between its own sites only, so an edge with
  one end inside keeps its built rest or takes the `aform` retarget. Retargeting is adopted:
  left at built, a declared pair can stay rested many nm wide, and the solve dies in one
  iteration.
- **What is not caged.** Stems, dovetails and utility cells stay on the A-form ideals, the
  better authority for a duplex. The kissing-loop family stays on its templates from 7PTQ and
  8TVZ, which outrank a layout drawing. The selector is the nucleotides a deposit-derived cage
  reports as governed, never the exporter's type name.
- **`MOTIF_LOCK_MAX_SPAN_FRACTION` = 0.3226.** A design imported from coordinates can declare
  one catch-all cell over most of itself, which would cage the whole structure to its
  drawing. The largest legitimate caged span measured is 0.2081 of its design, and a collapsed
  matrix puts at least half the design in one cell, so 0.3226 is the geometric midpoint of
  0.2081 and 0.5. It applies to drawn cells only. An import's lock file holds measured regions,
  and a compact natural RNA's rigid core legitimately covers 37-40% of the molecule (7EZ0 144
  of 387 nt, 7R6N 142 of 354 under `--cage interactions`).
- **Validation.** A cell's declared coordinates are checked before caging, and a cage whose
  checks fail is refused (`model::motif_check`).

### The cage/helix boundary

A caged motif meets its flanking helix at a base-pair step whose two pairs belong to different
authorities. The members straddling the boundary (two backbone steps, two cross-diagonals and
the bending triples centered on its four nucleotides) take a rest from neither, and keep the
layout's drawing. Where that drawing is bad, a backbone step can be rested near 1.1 nm against
the ideal strand step's 0.509 nm. The wall is rest-relative, so it then admits a torn backbone
that no rest-relative metric reports.

Writing the ideal A-form duplex onto the straddling members alone was measured and is not
built: it closed the defect (the four boundary steps back inside the deposit envelope, hard
clashes 9 -> 6), but the final relax then exited after 1 iteration at a 3.40e-4 gradient ratio,
against 12 iterations at 1.21e-4 without it. A declared-motif cage fixes the motif's shape and
leaves its pose to the layout's drawing, and the motif body moved as little as 0.01 nm relative
to its stack between built and relaxed, so such a brace pulls a boundary against a body the
model cannot move. The way forward is to
place a caged motif as a rigid body from its reference coordinates onto the ideal-duplex
positions of its boundary pairs, then cage it, as a kissing-loop template is placed. That
proposal has to answer three questions:

- whether the boundary pairs fix a pose (one boundary pair, or nearly collinear ones, leaves a
  rotation free, which must be detected and refused);
- whether the motif's terminal duplex continues the stack's helical frame, since boundary pairs
  often sit mid-stack, which should be checked against the stack fit;
- what it touches. A placement step writing `pos_built` for the motif's sites moves the built
  geometry every downstream measurement uses (RMSD from built, built-rest braces, the
  crossover and duplex rest corrections, the cage-ramp trigger, every golden).

### Imported stems are idealized (`model/idealize.rs`)

An imported stem's sites are placed on the ideal duplex before the build (docs/pdb_import.md,
"Imported helices"), so its truss, stack and axis-bend windows rest on the same geometry as a
drawn stem's. Read as imported, the stem's scatter put the comb above `CURV_CEILING_DEG` on
nearly every window, the axis-bend term dropped them, and the stem bent on the truss alone
(22-24 nm against 55.5-56.4 nm placed, duplex calibration at 40-160 bp).

A placed stem of more than one window keeps a bow of 0.3-1.3 deg over 36 bp from the joins
between windows. The comb reads it below `CURV_THRESHOLD_DEG` and rests it straight.
`an_idealized_imported_stack_bends_as_the_drawn_one_whatever_its_site_scatter` holds the bend
magnitude, which also charges that bow, and reads the placed stack 3-11% stiffer than the drawn
one, against 63-78% softer as read.

**Connector tails.** A single-stranded tail that a duplex join will pair is placed on the
continuation of its helix (docs/pdb_import.md, "Imported helices"), since the join's helix is
stacked on that helix and is built from the tail's sites.

**Junctions a lock holds.** A crossover step (`EdgeClass::Crossov`) normally rests at
`CROSSOVER_REST_NM`. Inside a lock it is caged at its imported length instead. When either of the
step's nucleotides is an import's lock nucleotide, or belongs to a run the annotator added, it
keeps its built length as rest, and the junction it joins takes no crossover angle, propeller,
curl or crossover-bend record (term_reference.md, "natural junctions"). Resting those steps at
0.920 nm put the Tetrahymena monomer at 574 pN nm of stretch at build, from three steps (192-193,
built at 0.474 nm, and the P13 ends 326-327 and 332-333). With built rests the build has 0.048 pN
nm of stretch and the relax ends at 0.526 pN nm.

The rule first kept only lock nucleotides that lie in a helix, and left a natural junction
with no lock to the origami rest. The pRNA monomer (7JQQ chain K) showed both gaps: step 96-97
at its three-way junction was stretched from 0.582 to 0.920 nm, which turned H1 against the
junction in every copy of every chain and ring, and its 3-nt bulge 17-19, read as a crossover,
took the final stage's 16 deg propeller offset. Now every step of an imported natural junction
keeps its built length, locked or not, and a junction a lock holds takes no crossover-family
record.

**A braced seam as bending stiffness.** `what_bracing_a_seam_is_worth_as_persistence_length`
(`#[ignore]`, a measurement) runs the axis-bend calibration over a 44-bp truss. Contiguous, it
gives 14.38 nm (+5 deg) / 14.36 nm (+15 deg), with one seam cut 0.29 / 0.28 nm, and with that
seam braced back 14.38 / 14.36 nm. An unbraced seam is a free hinge (98% of the bending
stiffness lost). The reference stack behind the axis-bend constant is contiguous, so bracing
cannot close the gap between 14.4 nm and dsRNA's 60 nm.

---

## Solve terms

### The covalent wall (`solve/elastic.rs`)

A backbone step's COM length in deposited origami spans 0.35-0.91 nm. Helical steps span
0.38-0.62 nm, and only loop, flank and linker steps reach further. `K_BACKBONE` is fitted to
the helical population, so raising it would stiffen every helix. The wall (`WallBand`) leaves
that spring alone inside `[rest - 0.11, rest + 0.24]` nm and adds `K_COVALENT_WALL` beyond, so
only a member at least as stiff as a base pair pulls a step past the deposit envelope. The
band follows each edge's own rest (retargeted and motif-rested steps are measured lengths) and
is loose against the deposits, so the 0.70-0.73 nm flank-into-loop step is free of penalty.

### KL diagonal boost ordering (`pipeline.rs`)

`kl_diag_scale` runs at the end of the kissing-loop work. The two stiffness rescales before it
match edges by value, and `K_KL_PHYSICAL` collides with one of those match values, so applying
it during construction would deliver an order of magnitude less than asked. The report reads
the delivered stiffness back off the model and never computes it as `K_KL_PHYSICAL * scale`.

### Twist observable (`solve/twist.rs`)

Twist is the rotation of the base-pair frame about the helix axis. The truss has no axis, so
both `TwistAxis` modes take a chord between two rung midpoints as the local axis. A rung
midpoint sits 0.4-0.7 nm off the A-form axis, so midpoints trace a spiral. The `midpoint`
chord (one step) is tilted by that spiral and reads 37.2°/step on stems whose true twist is
32.3, a fixed gain that `TWIST_OBS_GAIN` absorbs. The `one_turn` chord spans eleven steps, so
its end midpoints share an azimuth and the chord is parallel to the axis. It reads 32.3°/step,
and 1.00° of change for a 1.00°/step rigid rotation, and it needs at least `MIN_ONE_TURN_BP` =
8 bp. `one_turn` is adopted, and `midpoint` is the legacy observable. Both rest at the built
geometry. They differ in how they price a relaxed geometry that moves midpoints radially
without turning rungs.

### Duplex mechanics and the torsional complement (`solve/twist.rs`, `pipeline.rs`)

Refactor step R14 calibrates a free dsRNA duplex against Lipfert et al. 2014 (stretch modulus
S = 350 ± 100 pN, torsional persistence C = 100 nm, twist-stretch coupling D = 11.5 ± 3.3) and
a bending persistence length in the measured 57-72 nm range. Three changes carry it.

- **Rise and rise-twist coupling.** Each twist step also restrains its rise, `E = k_w/2 dw^2 +
  k_h/2 dh^2 + k_hw dh dw` with `helix_rise_k` = 850 pN/nm and `helix_rise_twist_k` = 45 pN/rad,
  rested at the built value. On a stack of `RISE_STENCIL_BP` = 18 bp or more the rise is read on
  three one-turn chords half a turn apart, weighted (`RISE_CANCEL_ALPHA`) so the 0.57 nm
  bp-midpoint offsets cancel and a bend does not read as rise; a shorter stack reads its twist
  chord's length. A step whose built read is more than `RISE_HELICAL_TOL` = 20% off the ideal
  duplex's keeps its twist part alone (built reads are bimodal: 2-15% on helical chords, +40% to
  +880% on chords merged across a seam drawn with a gap). The log's `helix rise` line counts both.
- **Axis bend** at `axis_bend_lp_scale` = 1.13.
- **The torsional complement.** The bonded truss already resists twist, and how much depends on
  the step: inside a duplex the stack diagonals hold most of it, across a nick, a seam or a
  softened clasp stem much less. A uniform twist stiffness tuned on the duplex therefore leaves
  those steps soft (young 6HB-C: two steps of the clasp-softened hairpin stems flipped
  left-handed under the uniform 0.035). Each step's stiffness is instead
  `k_tw = max(0, K* - K_truss)`, `K*` = `twist_complement_k` = 1145 pN·nm/rad², so every step
  totals about the same torsional stiffness. `K_truss = 1 / (b' H^-1 b)`: `b` the step's
  twist-read gradient, `H` the material Hessian `J'KJ` of every stretch edge and bend triple of
  the built model (topology and stiffnesses as built) on a reference geometry, each stack's
  ideal duplex superposed on its built sites with the rests re-read there, so there is no
  prestress and drawing noise does not read as a soft step. `K*` is a stiffness against true
  helical twist and `K_truss` one against the step's read; on a stack shorter than
  `MIN_ONE_TURN_BP` = 8 bp the read has the gain `short_stack_gain` (0.953-1.045), and the target
  on the read is `K* / gain^2`. `H` is ridged by 1e-4 pN/nm for the
  rigid-body modes and factorized with pivots floored at 1e-4; a negative pivot is counted and
  logged (none on any design run). The optional terms are not in the truss, and the log names
  them. On a ring solved as one, each step's `K_truss` is the mean over its images in the other
  copies, so the copies are modelled alike (the built copies are not exact images; unaveraged,
  the ring report's gradient asymmetry read up to 2.4e-3). `twist_scale` = 0.035 is the uniform
  stiffness used only with the complement off, and the complement needs the one-turn read
  (`twist_axis = "one_turn"`; the midpoint read is refused).
- **Twist across a stack of two helices.** Where one helix stacks on the next (a coaxial seam:
  a crossover exit, a junction, a nick, a bulge, a duplex join between copies) the step is
  complemented to the stiffness measured at such stacks instead of `K*`:
  `kT / sd^2` with `sd` the spread of the twist across the stack, by what the strand that is not
  continuous does there (`stacking::SeamClass`, `SEAM_TWIST_SD_DEG`). It leaves or ends, 8.4°
  (199 pN·nm/rad²); it runs on through one unpaired nucleotide, 10.0° (141); through 2 to 10,
  14.7° (65). The spreads are of 79 stacked interfaces (16, 50 and 13) in five ribosomal RNA
  chains (the 23S of 1S72, 4YBB and 1VY4; the 16S of 4YBB and 1VY4), each a strand passing
  straight from one helix into the next, read between two-pair ideal-duplex frames on the
  idealized sites and kept when stacked (axis bend at most 30°, offset at most 0.45 nm, two-step
  rise 0.35-0.85 nm); the twist there is 42° ± 11° over all, 21-59° from the 5th to the 95th
  percentile. They are spreads between interfaces, so they bound one interface's freedom from
  above. Only the twist target moves: the seam's diagonals, bending triples and axis-bend
  windows are as before, so a stack bends no more freely (thermal spread of the join nick of a
  two-copy duplex join: twist 3.4° to 5.3°, bend 5.1° to 5.2°). Where the truss alone already
  holds more than the target the step gets no twist term and stays as stiff as the truss makes
  it (every crossover seam of a multi-helix tile, 287-1290 pN·nm/rad²), which the log's
  `twist complement` line counts. The step rests at its built twist.

On the 100-bp duplex the truss median is 1097 pN·nm/rad², the same from every source. Seven
sources (the drawing, two imports, the regularised drawing and three scattered drawings) at 40,
60, 100 and 160 bp, 298 K, all converged (`k_diagonal_bend` 8300): S 345-369 pN, Lp 59.2-62.1
nm, C 99.0-100.6 nm, D 10.6-12.3. `K*` = 1120 and 1170 give C about 97.1 and 102.8 nm.

### Axis curvature (`solve/curvature.rs`)

Every truss constraint is local to a base-pair step. Four points with six fixed distances are
rigid, so a step at rest fixes its own shape, but small residuals leave free how its axis is
oriented relative to the next. A stack can therefore turn its axis while every edge sits at
rest. Built geometry reads under 2e-3°/step on the curvature observable, and relaxes without
the term gave medians of 0.6-2.0°/step and maxima far above.

The persistence-length stiffness `(B / RISE_NM) / CURV_OBS_GAIN^2`: a worm-like chain of modulus `B = kT * Lp`
bent by `dphi` over arc length `h` costs `0.5 (B/h) dphi^2`. With `Lp` = 60 nm, `B` is
256.8 pN·nm² and `B/h` is 913.9 pN·nm/rad² at `h` = 0.281 nm. The constant is calibrated in the
observable's own coordinate, hence `1/gain^2`. For scale, `K_TWIST_ONE_TURN = C/h` = 1523
against 914, the expected ratio for dsRNA's `C` = 428 and `B` = 257 pN·nm².

There is no wall at the ceiling. Where crossover and kissing-loop geometry demands turns the
derived compression ceiling forbids, a wall moved the capped strain elsewhere and the export got
worse. The numbers are in [term_reference.md](term_reference.md#why-there-is-no-curvature-wall). A
per-step ceiling is also necessary without being sufficient for back-mappability: the
exporter's representable set is a chain of planar arcs, each within its own bound.

The single-step thermal scale `sqrt(h / Lp)` = 3.92° exceeds the 3.15°/step ceiling, which is a
statement about extrapolating a worm-like chain to 0.281 nm. The observable is the turn between
two axis estimates, each averaging three windows, so it reads a coherent bend over about five
steps. Its thermal value `sqrt(5h / Lp) / 5` = 1.75°/step is below the ceiling. Real RNA
localizes sharp bends at bulges, kink-turns, internal loops and junctions, so a stack where the
cap stays active suggests a motif the segmentation is missing.

### Clasps: weak hinges and two isomers (`model/clasp.rs`, `pipeline.rs`)

A clasp is a kissing loop the relax has to pull shut, because it is drawn open: its worst drawn
rung lies beyond `KL_WAS_CLOSED_MAX_NM` = 1.5 nm, the report's "traveled" test. A loop left
open by its role is not a clasp. Nor is a loop joined to another copy. A joined loop pulls nothing through its own tile, so softening it only
frees the arms that set how the copies sit. A clasp's stems are the stacks holding the first
paired nucleotide within `CLASP_STEM_REACH` = 3 steps outside each loop half.

The crossover-angle, propeller and curl records on those stems are scaled by `clasp_scale`
(0.01) through the whole relax, so a clasp's hinge is weak: a closing clasp pulls the junction
it attaches through into the conformer it needs. Full stiffness is not restored after the
fold, since restoring or re-resting the hinges both fit the deposits worse. The
rule reads loop geometry, roles and joins only, so a circular permutation of the strand softens
the same stems. A design with no clasp keeps empty weights and is bit-identical.

Stacking across a seam at a clasp stem's crossover is softened with the crossover's other
restraints. Its struts and bend triples take `clasp_scale` when one of the seam's four
nucleotides is on a stem stack or one covalent step (backbone or crossover) from it
(`seams_at_stems`). At full stiffness, the seam's stacking would hold the junction the clasp
rule has made weak.

A clasp closes in one of two isomers, related by a half turn like clasped hands with either
thumb on top: the young and mature deposits of one barrel tile (7PTK, 7PTL) differ this way.
`clasp_isomer_other` names the loops to close the other way. Each named loop's hairpins start
turned 180 degrees about their own stem axes (`other_isomer_start`), and a join through it
places the partner copy from the loop interface turned 180 degrees about the loop duplex's
screw axis (`half_turn`). Both turns are needed. Either alone leaves strain in the loop terms
(633 pN·nm in the register term with the stem turn only, and 286 in the loop stacking with the
interface turn only, on the 9ZCC barrel dimer), while with both the loop forms unstrained.
Samples hold a mix, so the choice is the user's.

### The final crossover stage (`solve/xobend.rs`, `rnatwine-run` session)

At a crossover the deposits' helices bend away from the helix they cross to, and the two helices
cross at a larger angle than the drawing's parallel ones. The axis-bend term rests every window
on the drawing's curvature, which is zero, so on its own it holds the helices straight and
parallel there. With `xo_stage` the relax is followed by a second relax from its result, the
final crossover stage (`Flags::final_stage`), with three changes:

- **Crossover bend** (`xo_bend`): one record per helix per crossover with `LEV` = 4 stacked
  pairs on each side. The reading is the angle between the rung-difference axes before and
  after the crossover pair, in the plane toward the partner helix's pair. The term is harmonic,
  with stiffness `xobend::XO_BEND_K` (121.3 pN nm/rad², kT over the variance of the 88 records of 7PTL, 7PTK,
  7PTQ, 7PTS and 7QDU, a lower bound), about `XO_BEND_REST_DEG` = -8.4 degrees (away from the partner):
  the median over the 36 records of 7PTL, 7PTK, 7PTQ and 7PTS read on C1' atoms. The drawings
  read 0. A crossover is a covalent step between paired nucleotides of two stacked runs through
  at most two unpaired nucleotides, and a crossover nearer a run end than `LEV` gets no record.
  Each axis is the normalized sum of three unit cross products of consecutive rung
  differences; a cross product reverses through zero, so each is tapered on its norm as the
  curvature term's window axes are (`AXIS_COND_LO`, `AXIS_COND_HI`); a record's energy is
  faded by the product of its six tapers toward its worst case, `W E + (1 - W) e_max` with
  `e_max` the energy a half-turn plus the rest's offset away (`xobend::reading_weighted`,
  `XoBendTerm::e_max`), so an undetermined axis is a barrier, never an escape. None of the 72 records the
  deposits 7PTL, 7PTK, 7PTQ and 7PTS give (their 36 crossovers, a record per helix, on C1'
  atoms) is tapered: the smallest cross product reads 0.114 A-form units (7PTK), against
  `AXIS_COND_HI` = 0.107.
- **Propeller rests** move 12.2 degrees off the drawn angle, at `propeller_scale` 0.0927 (23 pN nm/rad²): the mean
  departure of the 32 propeller records of the same five deposits, and kT over their variance (SD 24.7 degrees,
  a lower bound). Their per-crossover angles are too scattered to use one by one.
- **The domain-bend drive is off**, because the fold is done.

The terms act once the fold has found its basin: applied from the drawing, the crossover bend
can pull a tile out of its conformer. Each stage is a whole relax, an assembly's junction-state
search included. The report gives the first stage's energy, termination and iterations, and
the energy it reports is the final stage's. `score` builds the final stage's model. `xo_final`
marks the stage's own relax and is refused together with `xo_stage`.

### Progressive helix stiffening (`solve/axisbend.rs`)

The axis-bend term is `k (d^2/2 + d^4 / (4 ks^2))` for a
window `d` off its rest, with `ks` the onset. Bending costs what the harmonic did up to about
the onset and stiffens beyond it, so a helix bends smoothly and resists a kink at one step.
Beyond `AXIS_BEND_LINEAR_BEYOND` = 3 onsets it continues linearly at the slope reached there,
so a window built far off cannot dominate a line search. The law is harmonic through the
stiffness ramp, then phased in at full stiffness with the onset at 8, 4 and 2 times its target
(`AXIS_BEND_ONSET_PHASE_IN`) before the final relax, because charged at once it fails in the
first iterations of a start built sharply bent. The adopted onset is 2.2°/step, the softest
that removes kinks from a clasp tile without failing a start.

### Curl polish (`pipeline.rs`, `solve/curl.rs`)

`curl_polish` continues a stalled final relax with a consistent gradient for terms whose solve
gradient is an approximation of their energy. Since 2026-10-17 curl's gradient is its energy's
own and no attached term has such an approximation, so the polish has nothing to switch and
never runs.

### Stall kicks (`pipeline.rs`)

A final relax whose gradient ratio stays above `STALL_GRAD_RATIO` restarts from its own end
with every site displaced by a Gaussian of `STALL_KICK_NM` (0.03 nm, a tenth of a base-pair
step), up to `stall_kicks` (3) times while it stays stalled. A kick is kept only if it converges
where the current result did not, or ends lower at the same status, so a converged result stays
as it is. The generator is seeded (`STALL_KICK_SEED`), so a run is reproducible, and a different
seed can land a stalled case slightly differently. The report lists every kick.

### Junctions across strand breaks (`solve/junction.rs`)

A crossover or linker junction needs its two stacks joined along one strand: the sequence gap
is measured only between nucleotides of the same strand. Stacks merely numbered next to each
other across a break (an assembly copy boundary, a multi-strand tile's strand ends) therefore
form no junction. A coaxial stack across a nick is still found.

### Other term constants

| constant | value | source |
|---|---|---|
| `bendbalance::K_BEND_BALANCE` | 8.0e4 pN*nm per unit `s` | `s` is dimensionless, O(0.1); calibrated by sweep. Lower values leave stretched bonds at the KL-stem interface; much higher over-deform the backbone |
| `chirality` flip energy | ~10 kT (43 pN*nm) | `flip_energy` is what to calibrate `k_chi` against: a flipped step thermally inaccessible without overwhelming bending |
| `crossover::CROSSOVER_K_BAND` | 1235 pN*nm/rad^2 | geometric mean of a stacking-derived value and an equipartition estimate from observed within-position motion (an upper bound, since observed motion understates thermal motion) |
| `crossover::KL_COAX_K` | 979 pN*nm/rad^2 | the continuous-duplex value: a formed loop plus its two stems is one helix |
| `klregister::K_REGISTER` | 30 pN/nm per nt | sized against the KL attraction it supplements; `KL_REGISTER_SCALE` 8.0 gives 240 |
| `propeller::K_PROPELLER` | `2 * 3.4 * 6.9477 / (25 deg)^2` ~ 248 pN*nm/rad^2 | a GC/GC stack, 3.4 kcal/mol = 23.6 kT, costed at the 25 deg natural interhelical bend |

The point-contact term (`solve/contact.rs`) stays off the solved model, and its constants serve
reporting and the term's own tests. `K_REPULSION` = 50 pN/nm is soft on purpose, comparable to
the energy-derived KL value. `DESIGNED_FLOOR_NM` = 0.40 nm is the lower edge of the
designed-contact band: designed helix packing sits near 0.43-0.51 nm, and anything closer is a
defect, never exempted. `SOFTCORE_EPS` = 22.3 pN·nm makes a 0.30 nm approach cost 5.0 kT and
0.21 nm 15.6 kT (more than the 4.4 kT of a 5 deg/bp bend of an 11-bp stack), leaving the
0.40 nm packing shell nearly free.

`io::pyfurnace_pk::stiffness_pn_per_nm` is the per-loop constant implied by the annotated free
energy, `k = 2|E| / d^2`. Loops are restrained at `K_KL_PHYSICAL` instead.

### Relaxing into a map (`solve/density.rs`, `rnatwine-run/src/maprelax.rs`)

`rnatwine relax --map MAP` relaxes a run's result once more, under the run's final model with
one term added: a cryo-EM map as a potential on the sites. Without `--map` the term's slot
(`density`, last in `TERM_ORDER`) is empty, so every result is bit-identical to the code before
it; a test pins the fixture relax's energy and coordinates to cb14c3a's
(`a_relax_without_a_map_is_bit_identical_to_the_one_before_the_map_term`).

**Placement.** The model is placed in the map by the fit `compare` makes
(`experiment::place_in_map`, docs/app.md): ICP of the sites into the largest piece above the
contour enclosing twice the model's molecular volume, from four principal-axis starts, the map's
mirror image kept when its mean distance is below 0.9 of the original's. The report gives the
best fit in another orientation and of the other hand beside the one kept. A near-symmetric
model can be placed end for end: the two-helix test fixture in a map of itself bent was placed
turned 180° (0.105 nm from the density by shape, 7.2 nm rms from its source nucleotide for
nucleotide), with the true registration the runner-up at 0.163 nm. The term then pulls
nucleotides into density that is not theirs, so read the runner-up before the result.

**The hand is the map's.** A map has one hand; the fit by shape chooses one per model, so two
models of one map can be placed in opposite hands. In EMD-70040 (12 Å) the deposited 9ZCC sits
as read (ICP of its C1′ atoms: 0.240 nm as read, 0.643 nm mirrored), as does the loop-4 dimer
(7.87 Å as read, 8.63 Å mirrored), but the clasp dimer fitted the mirror image better (5.50 Å
against 7.04 Å as read): at this resolution the shape of a dimer's arrangement can fit the wrong
hand. Relaxed into each hand (residual weight), the clasp dimer fits the deposit's hand better:
correlation 0.754 against 0.623, and 0.730 against 0.594 with half map 2, which the relax into
half map 1 never read. `--map-hand as-read` or `mirror` sets the hand, and models compared in one
map should take the hand its deposited model sits in.

**The energy is a likelihood.** Read the map `y` as `c + s rho + noise`: `rho(r) = sum_i g(r - x_i)`
the model's density, one normalised Gaussian `g` of standard deviation `sigma` per nucleotide;
`s` one nucleotide's density in map units times nm^3; `c` the solvent level; the noise Gaussian
of standard deviation `sigma_n`, with `V / d^3` independent measurements in a volume `V` at
resolution `d`. Weighting each voxel's square by `(V / d^3) / (V / Delta) = Delta / d^3`
(`Delta` the voxel volume) turns the voxel sum into `1/d^3` times an integral, so `V` cancels:

```
-ln L = (1 / (2 sigma_n^2 d^3)) integral (y - c - s rho)^2 dV
      = const - (s / (sigma_n^2 d^3)) sum_i y~(x_i) + (s^2 / (sigma_n^2 d^3)) sum_{i<j} G2(r_ij)
```

with `y~ = (y - c)` blurred by `g` (the map less its solvent level, as one nucleotide at the map's
resolution sees it) and `G2 = g * g`, the overlap of two sites' Gaussians,
`(4 pi sigma^2)^-3/2 exp(-r^2 / (4 sigma^2))`. Times kT this is the term, in pN nm like the rest
of the energy:

```
E = -w sum_i y~(A x_i + b) + kappa sum_{i<j} exp(-r_ij^2 / (4 sigma^2)),
w = kT s / (sigma_n^2 d^3),   kappa = w s (4 pi sigma^2)^-3/2
```

`A x + b` is the placement. Every ingredient is measured; none is set by hand:

| quantity | how it is measured |
|---|---|
| `d` | the map's stated resolution: the EMDB header beside the map (`emd-N.xml`), a header label, or `--map-resolution` |
| `sigma` | `sigma_res` (+) `sigma_nt`: `sigma_res = d / (pi sqrt 2)`, the Gaussian whose transform falls to 1/e at spatial frequency `1/d` (ChimeraX `molmap`'s convention), and `sigma_nt` = 0.199 nm, one nucleotide's mass spread about its centre along one axis, from the residue library (A, C, G, U heavy atoms, mass-weighted, rms over the four; `maprelax::nucleotide_extent`) |
| `c`, `sigma_n` | `c` the median of the solvent: every voxel farther than the model's reach from every placed site, a mask's exact zeros left out. The reach is the farthest atom of a nucleotide from its centre (0.559 nm, the same library) plus `d`. `sigma_n` the standard deviation of what the placed model leaves of the map within its reach (the default; below), or with `--map-noise solvent` the solvent's scaled median absolute deviation (`1.4826 MAD`) |
| `s` | least squares of the model's density against the map at the placed start: `s = sum_i y~(x_i) / sum_{i,j} G2(r_ij)` |

`--map-weight-scale` multiplies `w` and `kappa` together, only to show how a result depends on
them.

**The self-overlap part is needed.** Dropping it, the map part alone rewards every site for
sitting in the densest voxel. At the derived weight 6HB-C in EMD-13630 then piled into the
density: 358 hard clashes, one loop unformed, and the share of the density within 1 nm of the
model fell from 88% to 73%. With it: no hard clash, every loop formed, 96%.

**What the derivation leaves out.** (1) The count of independent measurements is `V / d^3`; a
band limit at `1/d` counted in Fourier coefficients gives `(4 pi / 3) V / d^3`, which would scale
`w` and `kappa` by 4.19. (2) The noise is taken as white and the same everywhere. It is not:
read from the deposited half maps (`(h1 - h2) / 2` passed through the map's own transfer function,
the shell-by-shell regression of the map on the half maps' mean), the noise within the model's
reach is 0.0107, 0.068 and 0.070 in EMD-13630, EMD-13592 and EMD-70040, against 0.0037, 0.025 and
0.046 more than 10 nm away, and against the solvent estimate the term uses, 0.0126, 0.035 and
0.062 (a median absolute deviation over the whole solvent, which a mean that drifts with distance
from the particle widens). A weight from the half maps' noise at the molecule would be 1.4, 0.26
and 0.79 times the solvent's. (3) Model error
(one Gaussian per nucleotide against its real density, and the coarse model's own) is not in
`sigma_n`; it would lower the weight. (1) would raise it 4.19 times, (2) moves it either way, (3)
lowers it by an amount nothing here measures: which is why every validation case is also run at
0.1x and 10x the derived weight.

**The residual instead of the solvent (`--map-noise`, residual by default).** The report also
measures what the placed model leaves of the map within its reach at the start, the standard
deviation of `y - c - s rho` over those voxels: noise and model error together, the variance a
Gaussian likelihood would estimate from its own fit, and so the noise (3) above asks for. The
weight is read from it by default (`(sigma_n / sigma_residual)^2` times the solvent weight); it is
measured, not set, and lower wherever the model misses the map. `--map-noise solvent` reads it
from the solvent's noise alone. On the three validation maps (EMD-13630, EMD-13592, EMD-70040)
the solvent's weight turned 6 to 98 of 259 to 518 stacked steps left-handed at 1x and 69 to 174
at 10x, opened kissing loops in four of those ten relaxes and ended three abnormally. The
residual's, in 14 relaxes (both hands of EMD-70040 and half maps included), turned no step,
kept every loop and converged every time, at 15 to 108 kT of elastic energy.

**Numerics.** `y~` is computed on a crop of the map (the placed model's box plus its reach plus
`maprelax::CROP_MARGIN_NM`, 2 nm), blurred one axis at a time (`density::gaussian_blur`, cut at
`KERNEL_SIGMAS` = 4 and renormalised) and interpolated by a cubic B-spline (exact at the grid
points, C2 everywhere, zero three grid steps beyond the crop), so Newton steps on it are stable.
The overlap part is switched to 0 between 4 and 5 standard deviations of `G2`
(`OVERLAP_ON_SD`, `OVERLAP_OFF_SD`) by a C2 quintic. The term reads 0 at the run's result, so the
report's map term is its change. Its pairs enter the Hessian's pattern ([numerics.md](numerics.md)).
How the relax into a map is solved is in [numerics.md](numerics.md#the-relax-into-a-map).

---

## Reproduced upstream reader behavior (`rnatwine-core/src/io/top.rs`)

Both of these stay as they are:

- The new-format branch keeps the base-only token `G` from a legacy line `0 G -1 1`, returning
  a one-character sequence instead of running the legacy loop.
- The legacy branch runs only when line 2 has no all-base token, then iterates `lines[1:]`,
  which still includes line 2, filtered by its own ACGUT check. The first nucleotide is lost
  either way.

---

## Export constants

| constant | value | source |
|---|---|---|
| `pdb::kl::KL_END_RELAX_MIN_ANG` | 2.0 A | outer KL nucleotide distance from its coarse site above which the retracted `kl_relax_ends` would move it; measured split: run centers 0.39-0.89 A, drifting ends 2.5-11.75 A |
| `pdb::kl::KL_REFIT_SITE_WEIGHT` | 1.0 | `cost = sum(bond error^2) + w * sum(site error^2)`; calibrated upstream for stiffened junctions; 0.05 and 4.0 both do worse (clashes, over-frozen bodies) |
| `pdb::kl::AA_LIB_SEP_ANG` | 13.11 A | A:A pair from the 180KL library motif (19.2 deg glycosidic angle), not the Watson-Crick generator's 10.86 A at 76.0 deg; the coarse model's 10.22 A is separate from both |
| `pdb::repair::LINK_O3_P_ANG` etc. | O3'-P 1.61 +/- 0.01, P-O5' 1.60 +/- 0.01, O5'-C5' 1.42 +/- 0.01, O3'-C5' 3.29 +/- 0.31 A | crossover phosphate rebuild targets |
| `pdb::repair::LINK_O3_C5_MAX_ANG` | 4.20 A | longest O3'-C5' a phosphate can bridge (fully extended 4.63 A, less bond-angle cost); a wider step is reported unrepaired |
| `run::pdb_source::INTER_RESIDUE_MAX_ANG` | 2.5 A | longest O3'-P still drawn as a bond; looser than the 1.45-1.75 A acceptance band (`repair::BOND_TOL_ANG`) so a 1.9 A defect still shows as connected |
| `run::camera::SIGN_DEADBAND` | 1e-6 nm | four orders below the 0.34 nm rise, far above the ~1e-13 nm projection noise |
