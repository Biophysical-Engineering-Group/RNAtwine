# Atomistic PDB export

How all-atom coordinates are produced: helix construction, the pass ordering that
attributes each nucleotide to exactly one pass, backbone repair, and the residue library.

---

## `rnatwine-pdb/src/akl_unit.rs`

### Alpha kissing-loop half-units (`akl_unit`)

From `pub fn place_akl_units(`. **Off by default.**

#### The defect it addresses

An alpha kissing loop is a four-base-pair inter-unit interface presented inside a
nine-nucleotide bulge. The exporter had no template for it: its bulge fell through to
the generic single-stranded linker path, which threads nucleotides along a geometric
bridge between the two placed flanks and knows nothing about the conformation such a
loop actually takes. The design layout is no better a source — its export declares five
base pairs per such cell at a single stamped width, the same constant it stamps on every
stem and every other kissing-loop cell in the file, with no variation from cell to cell.

#### Provenance of the template, and its authority

The template is extracted from a MODEL of an alpha-kissing-loop dimer supplied by the
author, not from a deposit: the file's only non-coordinate records are a molecular
viewer's. The author reports the assembly as experimentally validated at AFM
resolution, so the ASSEMBLY is evidenced but the ATOMIC geometry is not experimentally
determined. Place it in the hierarchy this way:

| source | authority |
| --- | --- |
| loop and branched-loop motif templates | cryo-EM deposits — strongest |
| **the aKL half-unit** | **a model of an AFM-validated assembly** |
| the design layout's declared pair geometry | one idealised constant, stamped — weakest |

Two consequences follow, and the code obeys both.

The dimer's two halves were aligned **by hand**, so the inter-unit transform is design
intent rather than an independent measurement. It is neither extracted nor used. Only
HALF the motif is taken — thirteen residues on one chain, the two flanking pairs plus
the nine-nucleotide bulge — and the partner's placement, when a bound interface is ever
placed, follows from the A-form core rather than from that alignment.

The four pairing positions are **not** copied. Measured on the source: three of the four
interface pairs are narrower at C1'-C1' than that model's own Watson-Crick stem pairs,
and two of them carry donor-acceptor contacts below 2.2 A, against 2.75-3.01 A for every
canonical pair elsewhere in the same file. The author states the interface is meant to
be proper A-form and that the manual alignment distorted it. So the core is rebuilt from
`duplex::build_strand` — an ideal A-form strand — and fitted onto the template's own core
sugar-phosphate atoms, and only the core's PLACEMENT relative to the scaffold is read off
the model. The closing wobble and the loop scaffold are copied; the core is not.

#### What it does

One rigid placement per matched site:

1. Read the thirteen-residue scaffold from the embedded asset and replace the four core
   positions with the fitted ideal strand (a template property, computed once).
2. Fit the template onto the four flanking nucleotides an EARLIER pass already placed —
   the anchor pair and the closing wobble, both strands — by Kabsch on sugar and
   phosphate atoms.
3. Emit the nine bulge nucleotides only. No stem nucleotide is overwritten, and the unit
   inherits the parent helix's pose rather than imposing one.
4. Set each emitted residue's base from the DESIGN's own identity: the scaffold supplies
   sugar and phosphate, the residue library supplies the base ring, and the two are
   related by a fit on the shared sugar atoms. The four pairing positions are free, so
   copying the template's bases would put the wrong chemistry on the right scaffold.

Atom names are primed, as every other placement pass writes them. This is not cosmetic:
the relief pass matches its ideal-geometry table by name, and the library's own asterisk
spelling — invisible in the written file, which the writer normalises — would leave these
residues with no bonded restraints at all.

#### How a site is matched, and why not by sequence

On TOPOLOGY plus the conserved scaffold, in this order: a declared pairing run that is
unpaired and exactly four positions long; the unpaired run containing it extends exactly
one nucleotide 5' and four 3'; both flanking nucleotides are paired and their partners
are ADJACENT, which is what makes the run a bulge in one duplex rather than a hairpin
loop; the 5' nucleotide is `G`; the 3' four spell `AAAU` or `CAAU`.

The four pairing positions are never read. They are the connector's programmable part —
the author states they are free, and the present designs already use eight different
strings there. Keying on them would work on today's designs and fall back **silently** to
generic linker placement on the next connector the author draws; keying on the scaffold
fails loudly instead, by not matching a site that has the wrong scaffold. `CAAU` is
admitted on the author's statement that the variant occurs; no design in the registry
exercises it.

#### Overlap with the cages

A candidate is dropped if any of its nine nucleotides is already governed by a loop,
branched or declared-motif cage, or was already claimed by an earlier pass. The test is
by nucleotide SPAN — the union of `CageCoverage::governed` and each locked motif's own
site list — never by a cell's type name, which the design-export reader treats as a
catch-all. Both skip classes are counted and printed, as `motif_lock` already does.

#### The free-connector assumption

On a single folded tile every alpha-kissing-loop connector is UNPAIRED: it has no partner
in the design, so no cage, no register restraint and no formed test. The template
evidences the interface-BOUND state only. The bound half-unit is placed on an unpaired
site anyway, because the purpose is a correct-looking full-atom export — but that is an
assumption about what a free connector looks like, not a measurement, and every such
placement is counted separately and printed as
`N bound-state-on-UNPAIRED (assumed, not measured)`. It is not deposit-grade placement.

A fully-declared (bound) pair carrying the same scaffold would arrive through the
kissing-loop path instead. Its placement needs the partner half, which no design in the
registry declares, so such a declaration is REPORTED by key and left to the kissing-loop
passes rather than placed here.

#### What it reports

`AklReport`: candidates, placements, nucleotides emitted, the
bound-state-on-unpaired count, the ideal-core rebuild residual, both skip classes with
their shared-nucleotide counts, any bound declarations by key, and per placement the
anchor-fit residual and the two seam O3'-P distances as placed and before closure. The
anchor residual is not a defect: the flanks are placed A-form by the stack pass and the
template's closing pair is a wobble, so the residual carries that difference.

#### What it does not claim

The atomic geometry is not experimentally determined (see the provenance table). The
placement on an unpaired site is an assumption. No inter-unit transform is offered, and
the coarse model is untouched — this is an export pass, and every solve number is
unchanged with the flag on.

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

### Helical stacks: the chained fit (`stack_fit`)

`stack_fit = "chained"` (the default) replaces the legacy per-piece fit.
`stack_fit = "grid"` is the legacy behaviour and is pinned in
`Flags::legacy_python()` / `ExportOptions::legacy_python()`, so the
Python-parity export path is untouched. The flag changes the exported PDB
only; no coarse term, constant or observable moves with it, and
`rnatwine relax` is byte-identical either way.

#### What the legacy fit does, and why it tears

`"grid"` cuts a stack into `ceil(len / 11)` equal-length pieces (dropping
any piece shorter than 4 bp), builds an ideal A-form duplex for each, and
fits each one INDEPENDENTLY: a grid search over
`BEND_GRID = [0, 5, 10, 20, 30, 45]` degrees of total bend crossed with
`PHASE_GRID` at 45-degree steps, scored by C1' rmsd against the coarse
sites after a free Kabsch superposition.

Two failures follow. Every piece gets its own rigid transform, so the
backbone at a piece boundary closes only if two independent fits happen to
agree — on the most curved design in the reference set, all 23 in-stack
backbone defects sat exactly at a boundary, with O3'-P reaching 18.9 A.
And the 45-degree ceiling cannot represent a piece that needs more; the
equal-length rule puts boundaries wherever the arithmetic lands, so a
piece can inherit a stack's whole curvature.

#### The splitting rule: equal turning, not equal length

`place::stack_pieces` gives every base pair a load
`max(turning / STACK_PIECE_TURN_BUDGET_DEG, 1 / STACK_PIECE_MAX_BP)` and
cuts the stack at equal CUMULATIVE load, with lengths clamped to
`[STACK_PIECE_MIN_BP, STACK_PIECE_MAX_BP]` and no piece ever dropped. The
`max` is what lets one rule serve both limits: on a straight stack the
length floor dominates and the split reproduces the legacy
`ceil(len / 11)` near-equal pieces, while in a curved region the turning
term dominates and the pieces there shrink. Boundaries therefore land
where the stack is straight.

Turning is measured on the pair-midpoint trace averaged over a FULL
`STACK_TURN_WINDOW_BP` window (`place::coarse_turning`). The average is
what makes it a bend measurement at all: raw midpoints spiral about the
helix axis at one turn per window, and their tangents measure the spiral.
The window must be full — a truncated window at a stack end leaves the
spiral in, and on a straight 12-bp stack that reads as 165 degrees of
turning that is not there. The profile is therefore measurable only for
pairs `half + 1 ..= n - half - 2` and is extended to the ends with its
nearest measured value; a stack shorter than `2 * half + 3` reports no
turning and splits on length alone.

#### The fit: one chained body

`place::stack_chain` builds the pieces, then fits them TOGETHER. Piece 0
takes a rigid placement (6 dof) initialised by Kabsch at its grid bend;
every later piece starts from its predecessor's terminal base-pair frame
advanced by one ideal A-form step, recovered as the rigid part of that
piece's bend (a Kabsch fit of the terminal pair's ideal atoms onto its
bent ones). A downstream piece therefore has NO free rigid transform: the
join is continuous by construction, and with zero bends the chain
reassembles a single continuous duplex to 1e-14 A.

The objective is the C1' rmsd against the coarse sites of the WHOLE body,
over the 6 rigid dof plus `(bend, phase)` per piece, minimised with
`powell.rs`. Bend and phase are continuous with no 45-degree ceiling;
phase wraps modulo 360 and bend is bounded only by `place::bend_bound_deg`
(below). The joint result is taken only if it is finite and better than
the start, so it can never be worse.

A greedy pass runs first: piece 0 keeps its grid `(bend, phase)`, and each
later piece optimises its own two parameters alone against its own sites
with the chain upstream held. The joint pass needs it — chained, the grid
values alone leave a 35-bp stack tens of Angstrom from its sites, outside
what Powell recovers in twenty parameters — and the gap between
`rms_init` (greedy) and `rms_c1` (joint) is what fitting the whole body
together bought over fitting the pieces in order.

The per-piece grid search remains the initialiser and nothing more. Its
45-degree ceiling does not carry into the answer: on a synthetic 11-bp
piece whose coarse trace is a 90-degree arc, the grid stops at its 45-degree
ceiling and leaves 0.975 A of C1' rmsd, while the chained fit starting from
it ends at 86.3 degrees — the largest the geometric bound allows — and
recovers the trace to 0.081 A, an order of magnitude closer
(`a_piece_far_past_the_grid_ceiling_is_fitted`). For a single-piece stack
the grid's residual IS `rms_init`, since the greedy pass leaves piece 0's
grid parameters alone.

#### The bend bound

`place::bend_bound_deg(n_bp, radial_extent)` is
`RISE_ANG / (radial_extent * w_max * BEND_TUBE_MARGIN)`, where `w_max` is
the peak of `bending::bend_weights` over the phase grid. It is an
injectivity condition read as inner-face compression: bending a solid body
onto an arc of local radius `R` scales the step of a fibre at radial
offset `r` by `(R - r) / R`, so `BEND_TUBE_MARGIN = R / r_max = 1.25`
already squeezes the extreme fibre's backbone step to a fifth of its
straight length, and at 1.0 that fibre lands on the centre of curvature
and the piece folds through itself. `BEND_ARC_CAP_DEG = 120` caps it
whatever the length.

The bound scales with piece length: 33 degrees at 4 bp, 47 at 6, 62 at 8,
86.3 at 11. Measured against the fold — the first total bend at which two
atoms three or more base pairs apart come within 3 A — it sits at 0.6 to
0.9 of the folding bend (95 to 145 degrees over the same lengths;
`the_bend_bound_is_below_the_fold`). It is deliberately the binding limit
rather than a safety net, and the split rule is what keeps a piece inside
it.

Note that `apply_bend` is isometric only along the centreline. A bent
piece's own backbone steps deviate from 1.60 A by roughly 0.01 A per
degree of total bend — 0.14 A at 20 degrees over 11 bp, 0.26 A at 40 —
and `repair::close_backbone` is what absorbs that afterwards.

#### Breaks: where no chain covers the trace

A chain of ideal A-form pieces has a FIXED arc length of `RISE_ANG` per
base pair, so it cannot cover a coarse trace that asks for more. The
quantity that obstructs it is `StackChainFit::arc_excess_ang`, the sum of
`local rise - RISE_ANG` over the stack: on the reference set it reaches
+11.7 A, across a 35-bp stack whose unbroken fit misses its sites by
14.4 A. Forcing one chain over such a stack puts the far end tens of
Angstrom away — the worst unbroken residual on the reference set is 27.4 A,
on a 31-bp stack carrying +10.4 A of excess — a helix in the wrong place,
which is a worse export than a tear at a join. The two quantities are
reported per stack (`arc_excess_ang`, `rms_one_body`) and are correlated
but not proportional: the excess is what the chain cannot supply, and how
far the far end lands depends also on where along the stack it accumulates.

**The rise here is the LOCAL SCREW rise** (`place::screw_steps`): per step,
the Kabsch motion of one base pair onto the next, projected on that
rotation's own axis. Read `StackChainFit::screw_rise_med/p90/max`. The
measure matters — an earlier windowed estimator (a one-turn midpoint chord
over eleven steps) reported 3.9 A per pair on stacks whose local rise is
A-form, because one anomalous step inside the window inflates the chord,
and on a 12-bp stack it is a single sample with no averaging at all. It
over-read by up to 0.9 A per pair and has been removed. What the screw
measure actually shows, per stack, aggregated over each design's stacks:
the **median rise is 2.78-2.85 A in every design** — A-form — while the
90th percentile is more dispersed than a single range would suggest. Its
median across a design's stacks is 2.91-3.07 A everywhere, but its largest
value per design runs 3.31 A (`origami_plus2`) to 3.37, 3.51, 3.56, 3.85,
and 4.22-4.26 A on the two boxes; the largest single step anywhere is
4.29 A. For comparison the 7PTQ deposit gives median 2.66, p90 3.38, max
4.51 by the same measure. So the relaxed model's step-rise irregularity is
comparable to real RNA and is NOT a systematic stretch: it is the
accumulation over a long stack, not any single step, that defeats the
chain.

So a body whose C1' rmsd exceeds `CHAIN_REJECT_RMS_ANG = 3.0` splits in
half and each half is chained on its own free placement, recursively, down
to single pieces. Every join inside a body stays continuous; only the
breaks the trace forces are paid for, and `StackChainFit::n_bodies` counts
them, with `rms_one_body` recording the unbroken fit's residual so each
break is auditable against the threshold it tripped. It is not a tolerance
to widen: a stack that trips it is a coarse-geometry finding, not an
exporter one. Two disclosures on the threshold as measured: the stacks
that trip it mostly do so by a wide margin (4.0, 4.3, 5.7, 6.7, 7.4, 8.9,
9.2, 11.2, 14.4, 27.4 A), but two 13-bp stacks land at 3.002 and 3.009 A —
within 0.01 A — so two of the 24 breaks on the reference set are decided at
the margin rather than forced.

Neither a rise excursion nor a kink alone predicts a break, and the report
carries both so this is checkable. `screw_kink_profile` measures the axis
direction change at a pair from the independent screw axes either side:
the broken joins carry 41.5 deg median (max 62.8) against 4.0 deg at the
joins the chain kept — but the nanopore design has 49 pairs above 20 deg,
reaching 68, with zero breaks and zero in-stack defects. A single-pair
kink is absorbed; accumulated arc length is not.

A per-piece RISE was considered as the physically-motivated fix — let each
piece carry the coarse trace's own mean rise instead of assuming A-form —
and rejected on two measurements. First, it cannot be delivered through
`bending::apply_bend` at all: `centreline` builds a polyline whose every
segment is exactly `rise` long and `apply_bend` maps a point's axial
coordinate `z` to arc length `z`, so the piece's arc length is preserved
for ANY value of `rise`. The argument sets the centreline's resolution and
the compliance-weight period, nothing else; the module is isometric as its
own header says. Second, delivering the arc length therefore requires
axially SCALING the ideal duplex before bending, and that scaling is not
free. Measured on an ideal 11-bp duplex (scale factor `s`, worst
`|O3'-P - 1.60|`, base-ring centroid step):

| `s` | rise A/bp | worst O3'-P error | base-centroid step |
|---|---|---|---|
| 1.00 | 2.810 | 0.005 A | 4.301-4.309 A |
| 1.02 | 2.866 | 0.027 A | 4.311-4.376 A |
| 1.05 | 2.951 | 0.072 A | 4.325-4.477 A |
| 1.10 | 3.091 | 0.148 A | 4.349-4.647 A |
| 1.13 | 3.175 | 0.194 A | 4.364-4.750 A |

The stacks that break need +0.36 A per pair, i.e. `s` about 1.13, which
puts the backbone step 0.194 A off ideal — outside the 0.15 A defect
tolerance BEFORE any bending, on top of the 0.01 A per degree a bend adds
— and opens the base-ring centroid step by 10%, degrading stacking. The
largest scaling with headroom, `s` about 1.05, delivers 0.14 A per pair,
roughly 40% of what is needed, so it would not close the breaks either.
Not implemented.

Cutting pieces AT the anomalous steps was implemented and measured, so
that a break lands on a step already far from A-form rather than on a
bisection midpoint. It helps one design and hurts the curved ones —
nanopore 53 defects to 50, but the rigid-lid box 74 to 79 and the flexible
box 85 to 87 — so it was reverted.

Policing the raw O3'-P step at each join instead was tried and is worse.
`repair::close_backbone` runs after placement and closes the seam
deformation a bend leaves, so a body rejected on the raw step gives up a
join the export could have held: on the reference set that variant broke
36 joins instead of 18 on the most curved design and left 80 defects
instead of 74.

#### What it reports

`ExportReport::stack_chain` carries one `StackChainFit` per stack —
pieces, bodies, measured turning and rise, whole-stack C1' rmsd (joint and
greedy), worst deviation, drift at each end, largest bend, pieces held at
the bound, and Powell's iterations, evaluations and `warnflag`.
`ExportReport::stack_joins` carries every in-stack backbone step crossing
a piece boundary with whether the chain broke there, so the claim "no
in-stack defect sits at a continuous join" is checkable against the
written PDB rather than asserted. The CLI prints the aggregate on the
`stack fit:` line and `export-pdb --stack-fit-csv <path>` writes the whole
table.

#### What it does not claim

Nothing about the coarse geometry, and in particular NOT that it is
stretched: the local screw rise is A-form at the median in every design.
Where a stack's accumulated arc excess outruns what a chain of ideal
pieces delivers the export still breaks joins, and those breaks are where
the remaining in-stack defects are. It also does not claim a piece can carry
arbitrary curvature: past the bend bound a piece would fold through
itself, and the split rule, not the fit, is what keeps it from being
asked to.

### Helical stacks: the frame-propagated fit (`stack_fit = "propagated"`)

From `rnatwine-pdb/src/propagate.rs`.

#### The defect it addresses

The chained fit is a chain of PLANAR arcs. A planar arc follows a space
curve only while the osculating plane holds still, so a stack whose
curvature plane rotates has to be cut, and where an unbroken chain misses
its sites by more than `CHAIN_REJECT_RMS_ANG` a join is broken and the
backbone tears there. Every in-stack defect sits at such a break. Raising
the bend ceiling does not help — the limit is the arc's planarity and its
fixed arc length, not the bend magnitude.

#### What it does

It places a stack by walking the stack's own coarse helical axis, one base
pair per step, with no pieces and therefore no joins and no bend at all.

1. **Recover the axis.** For each base-pair step, the rigid motion carrying
   pairs `(q, q+1)` onto `(q+1, q+2)` is a screw, and `aform::screw_params`
   returns that screw's axis LINE exactly — no axis fitting. Pair `k` is
   projected onto the line of the screw centred on it. This is the step that
   cannot be skipped: pair midpoints spiral about the axis at one turn per
   eleven pairs, so a tangent taken from them measures the spiral. On an
   ideal duplex the A-form recursion is one constant screw in world
   coordinates, so every step returns the same line and the recovered axis is
   exact — asserted in `the_recovered_axis_is_exact_on_an_ideal_duplex`, which
   measures the axis direction holding to 1.5e-6 deg across the duplex and the
   screw rise to `RISE_ANG` within 5e-3 A: exact to the precision the generator
   itself delivers, not exact in the arithmetic sense.
2. **Smooth it.** The recovered nodes carry coarse-site noise, and noise in
   an axis node is noise in base-pair geometry. `smooth_curve` minimises
   `sum |node - raw|^2 + lambda sum |second difference|^2` per component — the
   discrete cubic smoothing spline — at `AXIS_SMOOTH_LAMBDA`
   (`stack_axis_smooth`). A straight axis is a fixed point at any weight. The
   penalty deliberately COUPLES across a design-coaxial seam inside a spanned
   run; cutting it there was tried and is worse, and the constant's doc records
   the numbers.
3. **Walk it.** Each pair is placed at an arc length along the smoothed axis
   and oriented by the local tangent there, with its azimuth taken from the
   coarse rung vector — so the design's own twist is carried, not an ideal
   32.73 degrees. `Rise::Ideal` places pair `k` at `a + k * RISE_ANG` with
   `a` the least-squares offset, keeping ideal A-form geometry and paying an
   arc-length mismatch as terminal drift; `Rise::Trace`
   (`stack_fit = "propagated_trace"`) places each pair at its own axial
   position, so drift is zero and the mismatch becomes backbone strain for
   the closure pass.
4. **Place the atoms.** The ideal duplex is expressed once per pair in its
   own axis frame and that template is put back on the world frame. Base
   pairs are inclined about 19 degrees to the axis, so the frame is built
   from the rung's axis-PERPENDICULAR part and the inclination lives in the
   template; a rung is not perpendicular to the axis and the code does not
   assume it is. Handing the walk an ideal duplex returns the generator's own
   coordinates to 2.4e-3 A, median 1.4e-3. That is the generator's own
   self-consistency rather than a fitting residual: rounding of the forward
   step constants (nine significant figures) accounts for under 2e-6 A over the
   same twenty pairs, so the residual comes from the duplex construction, not
   from the walk.

#### What it reports

`ExportReport::stack_prop` carries one `PropFit` per stack: pairs, smoothed
axis length and turning, how far the smoothing moved a node, the coarse
axial spacing per step (median, p90, max), the C1' deviation from the coarse
sites (median, p90, max, whole-stack rms), the drift at each end, and the
seams inside the run. `export-pdb --stack-fit-csv` writes them as `prop`
rows.

#### What it does not claim

Not that it is better everywhere, and not that the helix class is gone by
construction. There is no join to tear, so the class collapses — on the
reference set, from 24 defects under the chained fit to 2 under
`Rise::Ideal` and 0 under `Rise::Trace` — but it reaches zero only in the
`propagated_trace` walk with `export_seam_span` off; under `Rise::Ideal`
two designs keep one each, and spanning a seam puts some back (9 and 16
respectively). On designs whose stacks are short and near-ideal the walk
places the crossover-flanking nucleotides worse than the chained fit's free
per-body superposition does, so `chained` remains the default. It also does
not fix an unrepresentable coarse trace: under `Rise::Ideal` a stack whose
axis is longer than `RISE_ANG` per pair delivers still ends far from its
sites, and the drift figures are there to say by how much.

### Exporter stacks across a design-coaxial seam (`export_seam_span`)

From `export::seam_spanned_stacks`.

The coarse model stacks across a design-coaxial seam (`coaxial_seam_stack`),
but the exporter's stacks stopped at one, so a helical run the design stacks
end to end was placed as two independently fitted bodies and the backbone
tore between them. `seam_spanned_stacks` concatenates segments joined by a
seam into one exporter stack before placement, using
`model::stacking::coaxial_seams` at the same two limits the coarse model
uses — read on the coordinates being exported, not the built ones, since a
seam the relax opened is not one the export should span.

A merged run is accepted only when its `.0` slot advances by exactly one
nucleotide at every step, which is what makes it a single 5'-to-3' duplex;
the four orientations of the two runs are tried and a seam whose merge
cannot be oriented that way is left unspanned. The coarse segment
definition, every energy term and the report are untouched — only the
exporter's grouping changes.

It is OFF by default because it does not pay. Spanning does exactly what it
was meant to — the coaxial-seam defect class falls from 20 to 12 under
`chained` and from 22 to 9 under `propagated_trace` — but the crossover
class rises from 30 to 35 and from 31 to 62 respectively, since a merged
run's ends move and the crossovers hang off them. On the scoreboard that is
141 unexplained defects to 140 under `chained` and 114 to 128 under
`propagated_trace`. Cutting the smoothing penalty at the seam, so the two
segments' curvature is independent, is worse still: 148 unexplained, and the
in-stack helix class back from 0 to 16.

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

From `kl::place_kl_rigid(case, pos_ang, seq, &variants, opts.kl_relax_ends, opts.kl_flank_motif);`.

── 3. kissing loops, as rigid library units ────────────────────────────
Overwrites `stack_atoms` duplex atoms with real KL geometry where the
two overlap — intended, and why the KL pass runs after the stacks rather
than before them.

`opts.kl_flank_motif` decides which nucleotides the unit covers, through
`kl_unit_register`. Under the adopted default the unit reaches the flank
nucleotides the coarse motif caged, and the seam-diagnostic `kl_flank`
class — the largest class on every large reference design before this —
goes to zero. What remains moves outward to the unit's own nick, where the
library's outer end meets a stack-placed stem: on the reference set the
`weld_stem_kl` class rises by 3 to 4 steps per large design against 20 to 22
`kl_flank` steps removed. At every one of those the coarse spacing is a
normal 0.509 nm, so the built geometry is sound, and the two nicks fail
differently. At the 3'-flank-into-stem nick the stem is the outlier — 3.2 to
9.9 A from its own coarse site against the unit's 0.0 to 1.8 A — and closing
it needs the stack's frame. At the stem-into-5'-flank nick the roles reverse:
the unit's 5'-most flank sits up to 3.5 A from its coarse site, because the
library's own 5' flank geometry does not quite reach where the coarse cage
put that nucleotide.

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

### KL_UNIT_LOOP_FIRST_RES

From `pub const KL_UNIT_LOOP_FIRST_RES: i32 = KL_UNIT_FIRST_RES + 2;`.

Chain K residue number of the first LOOP nucleotide of a design KL half.

The library unit spans nine residues, `KL_UNIT_FIRST_RES` through
`KL_UNIT_FIRST_RES + 8`: two unpaired 5' flank nucleotides, the six loop
nucleotides, one unpaired 3' flank, closed by the base pair at residues 2
and 12. That is the deposited `((..[[[[[[.))` context, and the offsets are
the motif's own site order — `KL_MOTIF_FLANK_C1_SITES_NM[FLANK_I_5]`,
`KL_MOTIF_C1_SITES_NM[0..6]`, `KL_MOTIF_FLANK_C1_SITES_NM[FLANK_I_3]` in
`rnatwine_core::model::kl_motif`. Superposed on the deposited half at that
register the unit reads 0.84 A C1' RMSD; slid two residues, so that the
library's 5' flanks land on loop nucleotides, 3.44 A. The test
`the_library_unit_is_the_deposited_motifs_own_half_at_the_registered_offsets`
holds the gap between the two.

### kl_motif_register

From `pub fn kl_motif_register(case: &RelaxationCase) -> BTreeMap<String, [HalfSites; 2]>`.

The two halves of every loop the deposited motif's context describes, as
`(library residue, design nucleotide)` in 5'->3' order, half I first.

Loop nucleotides take `KL_UNIT_LOOP_FIRST_RES` onward. A flank nucleotide
appears **only where `kl_motif::flank_sites` cages it**: that cage is the
deposited context and nothing else — a 5' flank pair when the stem's
5'-strand closing site sits exactly three nucleotides 5' of the loop with
both between unpaired, a 3' flank when the 3'-strand closing site sits two
3' of the loop's last with the one between unpaired. Outside it the library
unit has no geometry to offer the nucleotide, so the exporter leaves it to
the passes that follow — the hairpin motif pass, then the generic linker,
which drops a monomer on the coarse site. That is a deliberate choice, not
an omission: a branched loop's bulge half abuts its helix directly on the 5'
side and its 3' unpaired nucleotide is caged by `model::bkl_motif`, a
different deposit geometry that this library unit does not carry.

A loop is absent from the map when it is not a full six-pair loop, or its
loop nucleotides are not consecutive on both strands. The motif's site order
assumes both, and a loop without a register falls back to the run order
below.

### kl_unit_register

From `pub fn kl_unit_register(`.

Every loop's two halves as `(library residue, nucleotide)`, motif-registered
where the context allows and laid onto the detected unit run in order where
it does not.

The run order is the legacy register (`kl_flank_motif = false`): library
residues from `KL_UNIT_FIRST_RES` against `kl_unit_runs`, which lands on the
motif's order **only when the run happens to carry both 5' flank
nucleotides**. A run that does not — a branched loop's bulge half, whose
detected run is the six loop nucleotides alone — puts the library's two 5'
flank residues on loop nucleotides 1 and 2 and drops the last three unit
residues off the end. The reference unit's own shape then propagates that:
every target loop's second half is truncated to whatever the reference half
holds, and the nucleotides so dropped fall to the linker.

Halves are ordered by first nucleotide in both registers, so a reference half
and a target half always pair like with like.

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

## `rnatwine-pdb/src/relief.rs`

### All-atom steric relief

From `pub fn relieve(`.

An export can hold its backbone steps at 1.60 A and still drive two residues
through each other. The coarse model cannot see it: its hard-clash test is
0.45 nm between centre-of-mass sites and reports zero clashes on structures
whose exported all-atom geometry holds hundreds of heavy-atom pairs closer than
2.6 A. This is the same representability gap already established for curvature,
in a second degree of freedom, and it is closed in the exporter rather than in
the model.

The pass runs last, after placement, kissing-loop refit, and both closure
passes, and before the crossover records settle, so what it reports is what the
file carries. It minimises, over the Cartesian coordinates of every placed
heavy atom, four groups of restraints, each written in units of its own
restraint width so the objective is dimensionless.

#### The repulsion is soft-core, and its target is measured

A pair 0.27 A apart has to be able to escape. An inverse power gives it a
gradient no line search can use, so the term is quadratic in the overlap and
zero at and beyond the target: it can push two atoms apart and can never pull
them together, so it cannot bias the fold.

The target is not a van der Waals radius. Over the 18 367 non-bonded
heavy-atom pairs of PDB 7PTQ and 7PTL inside 4 A — hydrogens absent from both
deposits, same and adjacent residues excluded, which are the acceptance
measure's own exemptions — the distribution's lower edge is 7 pairs below
2.6 A, 36 below 2.7, 212 below 2.8, and a closest approach of 2.42 A. The
target is that distribution's pooled 0.1th percentile, 2.666 A. Two properties
make it the right choice rather than the 2.6 A criterion itself. It clears the
criterion by 0.07 A, and the repulsion is soft: at equilibrium against the
positional group a relieved pair sits about a hundredth of an Angstrom inside
the target, so a target AT the criterion would leave a tail of pairs just under
it. And it stays below the hydrogen-bond shell the same distribution puts at
2.7-2.9 A, which a target at the 1st percentile (2.79 A) would push on.

#### The bonded group is read off the library, not hand-listed

A bond is any pair of atoms inside 1.9 A in the base's ideal monomer; an angle
is any two bonds sharing a central atom. That covers the base ring and its
substituents as well as the sugar-phosphate, so relief cannot open space by
flattening a base, and a library change cannot leave a stale table behind. The
inter-residue phosphodiester bond and the four angles either side of it are
restrained on `crossover_unit`'s own constants, measured on 7PTQ.

The four sugar stereocentres are part of this group, not a fifth: bonds and
angles alone leave a centre free to invert through a planar arrangement, and a
measured run without the signed-volume term left three to eleven inverted
centres per design. With it, every design ends at zero — including the 3 to 101
centres the PLACED coordinates already had inverted, which the pass corrects.
The guard is therefore reported as a before/after pair against the ideal sign,
not as a before/after sign change: a placed centre can already be wrong, and
correcting it must not read as breaking it.

#### The stiffness ratio, and how it was chosen

As `1 / sd^2`: bonds `1 / 0.02^2`, angles `1 / 3.0^2` per square degree,
stereocentres `1 / 0.3^2` per square cubic Angstrom, repulsion `1 / 0.05^2`,
positions `1 / 0.5^2`. The three groups that matter stand at 625 : 100 : 1 —
bonded, repulsive, positional.

The two inequalities are what the ratio has to satisfy, and each is load
bearing. Bonded above repulsive means relief can never buy space by breaking
covalent geometry: a residual overlap is always cheaper than a stretched bond.
Repulsive above positional by two orders of magnitude means the positional
group is never what decides whether an overlap opens, while still holding the
fold — measured across the design panel, the median atom moves 0.07-0.11 A and
the 90th percentile 0.37-0.84 A, with whole-structure heavy-atom rmsd from the
placed coordinates of 0.30-0.79 A. The three restraint widths that set it are
the values `crossover_unit` already restrains its own fit on; only the
positional width is new, and 0.5 A is the value at which the two inequalities
hold with the largest margin on both sides.

#### It repairs torn backbone as well as opening overlaps

The same objective that clears a contact also pulls a distorted junction toward
ideal geometry, and that turns out to be the larger effect. Across the panel it
took the exported backbone-defect count from 165 to 7 and the crossover
restrained bond-angle deviation from a median of 17.7-27.1 degrees to 2.4-3.9,
against the deposits' own 3.40-6.48 degrees by the same measure. Where a
single-stranded region was torn — one design carried two 8 A O3'-P steps — the
bonded group closes the step and the repulsion loses locally, which is the
correct trade at this ratio and leaves a small number of residual contacts
around the closure. Those are reported, not tuned away.

#### Cost

Three rounds, each on a freshly built non-bonded list, each an L-BFGS-B
minimisation with a projected-gradient tolerance of 1e-4 — loose against the
solver's default of 1e-10, which an objective of 10^5 variables never reaches.
The list is a uniform-cell grid, so the pass is linear in atoms; it roughly
doubles export wall time on the largest designs, from about 26-31 s to 46-50 s.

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

## `rnatwine-pdb/src/steric.rs`

### The steric acceptance criteria

From `pub fn contacts(` and `pub fn crossover_angle_stats(`.

The O3'-P tolerance and the contact count are independent failure modes, and a
structure can pass one while failing the other: one design in the panel exported
with zero backbone defects and 17 heavy-atom pairs closer than 2.2 A. Both are
therefore reported together, on the coordinates the file carries, and neither
travels without the other.

#### What counts as a contact, and why 2.6 and 2.2 A

A contact is a heavy-atom pair closer than 2.6 A. Hydrogens are excluded — the
deposits have none — and so are pairs inside one residue and pairs of
sequence-adjacent residues, because the covalent step between consecutive
residues puts O3' and P 1.6 A apart by construction and the sugar atoms either
side of it closer than 2.6 A. Neither threshold is a textbook radius: the
closest non-bonded heavy-atom approach anywhere in 7PTQ is 2.42 A and in 7PTL
2.56 A, so 2.6 A is where deposited RNA stops, and 2.2 A is below either, so no
deposited geometry explains a pair under it.

Counts come with a per-1000-residue density, which is the only form in which
designs of different size compare. The deposited densities are 11.0 and 1.4
contacts per 1000 residues, both with zero severe.

#### The breakdown is by role pair

A contact is between two residues, so the step classification is promoted to
the residue: a nucleotide bounding a helix-jumping step is `crossover` whatever
else it is, then `coaxial_seam`, `weld`, `kl`, `flank`, `helix`,
`loop_linker`. Precedence is the enum's declaration order, and the pair is
ordered by it. Helix-jumping and coaxial-seam steps are told apart by the same
two limits the coarse model uses, `COAXIAL_STEP_MID_NM` and
`COAXIAL_STEP_RUNG_DEG`, read on the coordinates being delivered rather than the
built ones — a seam the relax opened is not a seam here either.

#### The search is a grid

A neighbour search over 55 000 atoms cannot be quadratic. Cells are the search
radius wide and 27 are scanned per atom, so cost is linear; a unit test asserts
the grid's counts and closest approach equal a brute-force double loop over the
same definition on a cloud dense enough to straddle cell boundaries.

#### The crossover bond angles

`crossover_angle_stats` scores every crossover step's restrained bond angles
with `crossover_unit::angle_deviation_as_given`, the same angle list a fit is
rejected by, so a deposited crossover and an exported one are scored
identically. Reported as the median, 90th percentile and maximum over steps of
each step's WORST angle deviation. The deposits read 5.3 / 5.6 / 6.5 degrees
(7PTQ) and 5.0 / 5.9 / 6.1 (7PTL); a median far above that is distortion the
exporter introduced.

#### Validating the measure before trusting it

The implementation is checked against the deposits before it is read on an
export: 7PTQ must report 6 contacts under 2.6 A, none under 2.2, closest
2.42 A; 7PTL 1, none, 2.56 A. Both reproduce exactly, in the Rust measure and
in the mirrored `pdb_seams.py` diagnostic, whose role vector agrees with the
Rust one nucleotide for nucleotide.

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
