# Atomistic PDB export

This file describes how all-atom coordinates are produced from the relaxed coarse model. It
covers helix construction, the pass order that gives each nucleotide to exactly one pass, the
kissing-loop and crossover units, backbone repair, steric relief, and the residue library.
`rnatwine-pdb` works in Å, while the coarse model and the renderer work in nm.

---

## Pipeline (`rnatwine-pdb/src/lib.rs`, `export.rs`)

The solver produces one coordinate per nucleotide. The exporter generates geometry that is
correct by construction and places it on that trace, in this order:

1. **Helical stacks** (`place::stack_atoms`, `stack_chain`, `propagate::stack_propagate`):
   ideal A-form per stack, fitted to the coarse trace (`stack_fit`, below). The stacks are
   most of the structure, and everything else references them.
2. **Short paired runs** (`place::place_short_paired_runs`): 1-2 bp runs without an axis of
   their own inherit the frame of the helix they abut. This pass runs before the linker pass,
   so those nucleotides get a frame.
3. **Kissing loops** (`kl::place_kl_rigid`): one rigid library unit per six-pair loop, so the
   two-fold interface survives exactly and the difference from the coarse trace appears at
   the outer ends. The pass runs after the stacks and overwrites stack atoms where they
   overlap. Each formed seven-pair loop then takes the 2BJ2 core
   (`kl120_unit::place_kl120_units`, below), each formed hand-in-hand loop the 7JQQ unit
   (`hih_unit::place_hih_units`, below), each formed loop declared on the A-form family one
   A-form stack (`aform_unit::place_aform_units`, below), and then the alpha kissing-loop half-units
   (`akl_unit`, adopted) are placed, one per arm. Then come an imported design's **grafts**
   (`place::place_graft`): locked motifs placed from the atoms they were read with
   ([docs/pdb_import.md](pdb_import.md)). After the kissing-loop refit, an imported design's
   loops and single strands whose sites still fit the input are placed from its atoms over
   the templates, and a run that no template places always is.
4. **Bulges and loop-outs** (`kl::place_aa_bulges`, `place::place_loop_outs`).
5. **Hairpins** (`place::place_hairpin`), then **everything else** (`place::place_linker`:
   one monomer at its relaxed C1', oriented at its neighbors). A free run spanning a
   molecule boundary is split in two.
6. **Whole-KL rigid refit** (`kl::refit_kl_bodies`), before closure, so closure works on the
   improved poses.
7. **Crossover linkage from the deposit prior** (`crossover_unit::close_crossovers`), then
   **backbone closure** (`repair::close_backbone`) and **crossover linkage repair**
   (`repair::repair_crossover_linkage`). Only the flexible backbone moves, and bases stay
   where the helix and the motifs put them.
8. **All-atom steric relief** (`relief::relieve`, on by default). Grafted residues are held
   fixed (`relief::relieve_holding`), and everything else moves around them.

**The order is the algorithm.** Each pass may claim only nucleotides that no earlier pass
took, so reordering two passes silently changes who owns a contested nucleotide.

**Judging an export.** `repair::backbone_defects` is the acceptance test: O3'(i)-P(i+1)
should be 1.60 Å, and the fraction inside 1.45-1.75 Å is the headline number. The steric
contact count (`steric`, below) is the second, independent one. Never read the atom count
alone, since a torn backbone has the same count as a correct one. A nonzero
`ExportReport::n_from_linkers` is normal (unpaired nucleotides without a motif). Check KL
coverage with `n_kl_units` against `kl_unit_runs`.

**Self-contained geometry.** Both residue libraries are `include_str!`'d, so a built binary
carries its own geometry and reads no files for it.

**Parallelism** (`par.rs`). Independent units (stacks, for instance) are fanned out on
scoped threads. Results are indexed by input position, never by completion order, so a
parallel run reduces in the same order as a serial one. The run's thread cap
(`RNATWINE_THREADS`, or the CLI's `--threads`; it bounds the solve too, docs/numerics.md)
pins the worker count, which is one per core when unset. **Progress** (`progress.rs`)
reports stage boundaries and each relief round and iterate through the solver's `Control`,
so a front end polls one mechanism for solve and export.

### Entry points and options

- `export(...)` returns `(atoms_by_index, report)` for a whole design. `export_pdb(...)` is
  the standalone path: take a built case plus coordinates (built or relaxed), resolve the
  sequence, place, write and measure. A coordinate count that disagrees with the topology is
  `Error::Inconsistent`, because it means coordinates of a different design.
- `resolve_sequence` prefers the `.top` beside the `.dat`, then the design `.txt`'s
  `Sequence:` block, then a random pair-consistent draw.
- `ExportOptions::random_sequence_seed`: the seed for that random draw when a design carries
  `N`/`K` placeholders. `None` gives the all-G fill (a purine ring and wrong glycosidic bond
  at every pyrimidine), kept only for comparison.
- `ExportOptions::kl_relax_ends` is **retracted**, so leave it `false`. It fixed overlaps by
  breaking flank-to-rung bonds, but the overlaps are a cost of the junction correction rather
  than a bug to relax away.
- `ExportOptions::stack_axis_flip` inverts the stack bend axis, whose SVD sign is otherwise
  undetermined. It is a test hook for attributing a coordinate deviation to that ambiguity,
  and it is outside the modeling options. Neither option is ever a GUI control.

`rnatwine-run`'s `session::export_pdb` requires the flags as a parameter, so the written file
always gets `REMARK 250` records naming the parameter set. Pass `Flags::adopted()` for built
coordinates that no solve touched.

**Kissing-loop provenance.** After the parameter set's records, which are unchanged, the
export appends `REMARK 250` records saying how each kissing loop was modeled
(`provenance::kl_lines`):

```
REMARK 250 KL FLAG kl_context_select: on
REMARK 250 KL FLAG kl_hih_motif: on
REMARK 250 KL FLAG assembly_strain_unbraced: on
REMARK 250 KL FAMILY DECLARED: none
REMARK 250 CLASP ISOMER OTHER: none
REMARK 250 KL LOOP 0_1: bKL, 6 bp, by the bKL classifier
REMARK 250 KL LOOP 0_2: 180KL, 6 bp, by length
```

- `KL FAMILY DECLARED` lists the `kl_family` entries and `CLASP ISOMER OTHER` the
  `clasp_isomer_other` keys, or `none`.
- Each `KL LOOP` line gives the family the loop was caged on (180KL, 120KL, aKL, hih, bKL,
  aform, or `duplex join`), its pair count, and how the family was chosen: `by length`, `by the
  bKL classifier`, or the context selection's reason (`by context` or `declared`). A loop the cage
  did not reach reads `not caged`, with the reason.
- A loop the library refused stops the build, so an exported file never names one.
- A record longer than 80 columns wraps onto the next record, as the parameter set's do.

---

## Helical stacks (`stack_fit`)

`stack_fit` changes the exported PDB only. Every coarse term stays as it is, and
`rnatwine relax` is byte-identical under every value.

| value | what it does |
|---|---|
| `chained` (default) | split on equal turning, fit the pieces as one chained body |
| `grid` | legacy: equal-length pieces, each fitted independently on a bend/phase grid |
| `propagated` | walk the smoothed coarse axis one pair per step at the ideal rise |
| `propagated_trace` | the same walk, each pair at its own axial position |
| `select` | fit both `propagated_trace` and `chained` per stack and take the walk only where the chain could not represent the stack (more than one body, a piece at the bend bound, or no convergence) |

### Why independent pieces tear (`grid`)

`grid` cuts a stack into `ceil(len / 11)` equal pieces, dropping any under 4 bp, and fits
each independently. The fit is a grid over `BEND_GRID = [0, 5, 10, 20, 30, 45]` degrees of
bend crossed with `PHASE_GRID` at 45° steps, scored by C1' RMSD after a free Kabsch
superposition. The backbone at a piece boundary then closes only if two independent fits
happen to agree, and the 45° ceiling cannot represent a piece that needs more.

### Splitting on equal turning

`place::stack_pieces` gives every base pair a load
`max(turning / STACK_PIECE_TURN_BUDGET_DEG, 1 / STACK_PIECE_MAX_BP)` and cuts at equal
cumulative load. Lengths are clamped to `[STACK_PIECE_MIN_BP, STACK_PIECE_MAX_BP]`, and every
piece is kept. On a straight stack the length term dominates, and the split reproduces
`ceil(len / 11)` near-equal pieces. In a curved region the turning term shrinks the pieces,
so boundaries land where the stack is straight.

Turning is measured on the pair-midpoint trace averaged over a full `STACK_TURN_WINDOW_BP`
window (`place::coarse_turning`). Raw midpoints spiral about the axis at one turn per window,
so without the full-window average their tangents measure the spiral. A truncated window
reads a straight 12-bp stack as 165° of turning. The profile is measurable for pairs
`half + 1 ..= n - half - 2` and extended to the ends with the nearest measured value. A stack
shorter than `2 * half + 3` splits on length alone.

### The chained fit

`place::stack_chain` fits the pieces together. Piece 0 has a rigid placement (6 dof),
initialized by Kabsch at its grid bend. Every later piece starts from its predecessor's
terminal base-pair frame advanced by one ideal A-form step. That step is the rigid part of the
piece's bend, from a Kabsch fit of the terminal pair's ideal atoms onto its bent ones. A
downstream piece has no free rigid transform, so a join is continuous by construction. With
zero bends the chain reassembles one duplex to 1e-14 Å.

The objective is the whole body's C1' RMSD against the coarse sites, over the 6 rigid dof plus
`(bend, phase)` per piece, minimized with `powell.rs`. Bend and phase are continuous. Phase
wraps, and bend is bounded only by `place::bend_bound_deg`. A greedy pass runs first, in which
each later piece optimizes its own two parameters against its own sites with the chain
upstream held. Chained grid values alone can leave a long stack tens of Å off, outside what
Powell recovers in twenty parameters. The joint result is taken only if it is finite and
better than the start. `rms_init` (greedy) against `rms_c1` (joint) is what the joint fit
bought.

The grid search is the initializer only. On a synthetic 11-bp piece whose trace is a 90° arc,
the grid stops at 45° with 0.975 Å C1' RMSD, and the chained fit ends at 86.3° (the bound)
with 0.081 Å (`a_piece_far_past_the_grid_ceiling_is_fitted`).

### The bend bound

`place::bend_bound_deg(n_bp, radial_extent)` = `RISE_ANG / (radial_extent * w_max * BEND_TUBE_MARGIN)`,
`w_max` being the peak of `bending::bend_weights` over the phase grid. It is an injectivity
condition read as inner-face compression. Bending onto an arc of local radius `R` scales a
fiber at radial offset `r` by `(R - r) / R`. `BEND_TUBE_MARGIN` = `R / r_max` = 1.25 therefore
already squeezes the extreme fiber's backbone step to a fifth of its straight length, and at
1.0 that fiber reaches the center of curvature and the piece folds through itself.
`BEND_ARC_CAP_DEG` = 120 caps it whatever the length.

The bound scales with piece length: 33° at 4 bp, 47 at 6, 62 at 8, and 86.3 at 11. Against
the fold it sits at 0.6-0.9 (`the_bend_bound_is_below_the_fold`). The fold is the first total
bend at which two atoms three or more pairs apart come within 3 Å, 95-145° over the same
lengths. The bound is deliberately the binding limit rather than a safety net. Its cost is that
curvature a piece cannot hold must be split across pieces or break the chain, and the split
rule is what keeps a piece inside it.

`apply_bend` is isometric only along the centerline. A bent piece's backbone steps deviate
from 1.60 Å by roughly 0.01 Å per degree of total bend (0.14 Å at 20° over 11 bp), which
`repair::close_backbone` absorbs.

### Breaks: where no chain covers the trace

A chain of ideal pieces has a fixed arc length of `RISE_ANG` per pair, so it cannot cover a
trace that asks for more. The obstruction is `StackChainFit::arc_excess_ang`, the sum of
`local rise - RISE_ANG` over the stack. Forcing one chain over such a stack puts the far end
tens of Å away, a worse export than a tear at a join. A body whose C1' RMSD exceeds
`CHAIN_REJECT_RMS_ANG` = 3.0 therefore splits in half, and each half is chained on its own
free placement, recursively down to single pieces. Every join inside a body stays
continuous. `StackChainFit::n_bodies` counts bodies and `rms_one_body` records the unbroken
residual, so each break is auditable. The threshold is a finding rather than a tolerance to
widen: a stack that trips it says something about the coarse geometry.

The rise here is the local screw rise (`place::screw_steps`, with `screw_rise_med/p90/max`).
Per step it is the Kabsch motion of one pair onto the next, projected on that rotation's axis.
The relaxed model's median screw rise is A-form (2.78-2.85 Å), and its step irregularity is
comparable to a deposit's (7PTQ: median 2.66, p90 3.38, max 4.51 Å). What defeats the chain
is accumulation over a long stack rather than a single step. A single-pair kink is absorbed
(`screw_kink_profile` reports it), whereas accumulated arc length is not.

Per-piece axial scaling to supply the missing rise is unused, for two reasons. `apply_bend`
preserves arc length for any `rise` argument. Scaling the ideal duplex axially by the ~13% the
breaking stacks need puts the backbone step ~0.19 Å off ideal (outside the 0.15 Å defect
tolerance) before any bend, and opens the base stacking step by 10%.

**Reports.** `ExportReport::stack_chain` holds one `StackChainFit` per stack: pieces, bodies,
turning, rise, joint and greedy C1' RMSD, worst deviation, end drift, largest bend, pieces at
the bound, and Powell's iterations, evaluations and `warnflag`. `ExportReport::stack_joins`
lists every in-stack backbone step crossing a piece boundary and whether the chain broke
there. "No in-stack defect sits at a continuous join" is therefore checkable against the
file. The CLI prints a `stack fit:` line, and `export-pdb --stack-fit-csv <path>` writes the
table.

### The frame-propagated walk (`propagated`, `propagated_trace`; `propagate.rs`)

The chained fit is a chain of planar arcs, which follow a space curve only while the
osculating plane holds still, so a stack whose curvature plane rotates must be cut. The walk
places a stack along its own coarse helical axis, one pair per step, without pieces, joins or
bends:

1. **Recover the axis.** For each step the rigid motion carrying pairs `(q, q+1)` onto
   `(q+1, q+2)` is a screw, and `aform::screw_params` returns its axis line exactly. Pair `k`
   is projected onto the line of the screw centered on it, since pair midpoints spiral and
   their tangent would measure the spiral. On an ideal duplex every step returns the same line
   (`the_recovered_axis_is_exact_on_an_ideal_duplex`: direction to 1.5e-6°, rise to
   `RISE_ANG` within 5e-3 Å).
2. **Smooth it.** `smooth_curve` minimizes
   `sum |node - raw|^2 + lambda sum |second difference|^2` per component (a discrete cubic
   smoothing spline) at `AXIS_SMOOTH_LAMBDA` (`stack_axis_smooth`, default 4.0). A straight
   axis is a fixed point. The penalty couples across a design-coaxial seam inside a spanned
   run, and the constant's doc records why.
3. **Walk it.** Each pair is placed at an arc length on the smoothed axis, oriented by the
   local tangent, with its azimuth from the coarse rung vector, so the design's own twist is
   carried. `Rise::Ideal` (`propagated`) places pair `k` at `a + k * RISE_ANG` (`a` the
   least-squares offset), paying arc-length mismatch as terminal drift. `Rise::Trace`
   (`propagated_trace`) places each pair at its own axial position, so drift is zero and the
   mismatch becomes backbone strain for closure.
4. **Place the atoms.** The ideal duplex is expressed once per pair in its own axis frame and
   put back on the world frame. Base pairs are inclined ~19° to the axis, so the frame is built
   from the rung's axis-perpendicular part, and the inclination lives in the template. Given
   an ideal duplex, the walk returns the generator's coordinates to 2.4e-3 Å (median 1.4e-3),
   the generator's own self-consistency.

`ExportReport::stack_prop` holds one `PropFit` per stack: pairs, smoothed axis length and
turning, smoothing displacement, coarse axial spacing, C1' deviation, end drift, and seams in
the run. `--stack-fit-csv` writes them as `prop` rows. The walk has no join to tear. On
stacks that are short and near-ideal, though, it places the crossover-flanking nucleotides
worse than the chained fit's free per-body superposition, so `chained` is the default and
`select` combines the two. Under `Rise::Ideal`, an axis longer than the ideal rise delivers
still ends off its sites, and the drift figures say by how much.

### Stacks across a design-coaxial seam (`export_seam_span`, off)

The coarse model stacks across a design-coaxial seam (`coaxial_seam_stack`), while by default
the exporter's stacks stop at one. `export::seam_spanned_stacks` concatenates segments joined
by a seam into one exporter stack. It uses `model::stacking::coaxial_seams` at the coarse
model's two limits, read on the coordinates being exported, so a seam the relax opened stays
unspanned. A merged run is accepted only when its `.0` slot advances by exactly one
nucleotide at every step (a single 5'-to-3' duplex), and the four orientations are tried.
The option is off by default because it costs more than it gains. The seam defect class
falls, but the crossover class rises more, since a merged run's ends move and the crossovers
hang off them.

---

## Kissing loops (`rnatwine-pdb/src/kl.rs`)

**One rigid unit per loop, from the library.** The motif's two-fold interface is kept
exactly, and each half is fitted independently on the solved coordinates. The half-to-half
interface the solver produced is therefore preserved, whereas a single whole-unit fit would
overwrite it with the library's own.

- `KL_MOTIFS` lists the library's kissing-loop motifs as `(chain, first residue, count)`
  (internal O3'-P 1.58-1.62 Å), and `stack_atoms` must not build these as ideal duplexes.
  Chain K (`KL_UNIT_CHAIN`) is the sequence-threaded unit: all four bases at residues 2-12 on
  a bit-identical backbone, with residues 1 and 13 single-type anchors. It is placed as one
  continuous unit, never assembled from pieces.
- `place_kl_rigid` skips loops that are open, since a formed template would invent an
  interface. The reference unit must come from geometry where the motif is formed.
  `kl_reference_unit` picks the tightest loop, and if every candidate is open, that loop is
  still splayed and would offset the whole placement coherently. The export coordinates are
  therefore tried first and the built geometry second, and a candidate is accepted only if
  some loop in it is formed. The reference keeps every base variant (they share backbone), so
  each target loop gets its own sequence rather than the reference loop's bases.
- `kl_bodies` groups half-runs into whole loops for `refit_kl_bodies`, and a run touching more
  than one loop key is dropped.

**The unit's register.** The library unit spans nine residues of chain K,
`KL_UNIT_FIRST_RES` (3) through `+ 8`. They are two unpaired 5' flank nucleotides, six loop
nucleotides (`KL_UNIT_LOOP_FIRST_RES` = 5 onward), and one unpaired 3' flank, closed by the
pair at residues 2 and 12. That is the deposited `((..[[[[[[.))` context, and the offsets are
the motif's own site order (`KL_MOTIF_FLANK_C1_SITES_NM[FLANK_I_5]`,
`KL_MOTIF_C1_SITES_NM[0..6]`, `KL_MOTIF_FLANK_C1_SITES_NM[FLANK_I_3]`). Superposed on the
deposited half at that register, the unit reads 0.84 Å C1' RMSD, and slid two residues it reads
3.44 Å (`the_library_unit_is_the_deposited_motifs_own_half_at_the_registered_offsets`).
Recalibrate `KL_UNIT_FIRST_RES` only after checking `kl_unit_runs`' boundaries.

- `kl_motif_register` gives each loop's halves as `(library residue, design nucleotide)`,
  5'->3', half I first. A flank nucleotide appears only where `kl_motif::flank_sites` cages it,
  in the deposited context. That is a 5' flank pair when the stem's 5'-strand closing site is
  exactly three nucleotides 5' of the loop with both between unpaired, and a 3' flank when the
  3'-strand closing site is two 3' of the loop's last with the one between unpaired. Outside
  that context the unit has no geometry to offer, and the nucleotide falls to the hairpin and
  linker passes. A branched loop's bulge half abuts its helix directly, and its 3' unpaired
  nucleotide is caged by `model::bkl_motif`, a geometry this unit does not carry. A loop that
  is short of a full six-pair loop, or whose loop nucleotides are not consecutive on both
  strands, has no register.
- `kl_unit_register` uses the motif register where it exists, and otherwise lays library
  residues from `KL_UNIT_FIRST_RES` onto the detected run (`kl_flank_motif = false` uses the
  run order throughout). The run order matches the motif only when the run carries both 5'
  flank nucleotides, and otherwise the library's 5' flanks land on loop nucleotides. Halves
  are ordered by first nucleotide in both registers.
- Under `kl_flank_motif` (adopted) the unit reaches the caged flanks, and the residual defects
  move to the unit's own nicks. At the 3'-flank-into-stem nick the stem is the outlier, and
  closing it needs the stack's frame. At the stem-into-5'-flank nick the unit's 5'-most flank
  can sit a few Å from its coarse site, because the library's 5' flank falls slightly short of
  where the coarse cage put it.
- `kl_unit_runs` delegates to `rnatwine_core::model::kissing_loop::kl_unit_runs` (nm in core,
  Å here) and reads `case.pos_built` rather than the export coordinates. Using those would
  change which bulge pairs are detected and so which nucleotides each half claims.
  `kl_worst_gap`, by contrast, measures the structure being exported, because the
  formed/open gate must judge the loop by what is written.
- `refit_kl_bodies` rigidly refits each whole-KL body and relaxes its six dof with
  `powell::minimize_powell` (`maxiter = 4000`). Only nucleotides inside a body move, and a
  whole-body rigid transform cannot distort the interface.

### Seven-pair loops: the 2BJ2 core (`rnatwine-pdb/src/kl120_unit.rs`)

A loop's export unit follows its pair count (`KlUnitKind::of`). Six pairs take the library
unit above and seven pairs the KL120 unit. Any other count, or a loop whose context neither
registers, takes the library unit laid onto its runs in order (`kl_unit_register`), reported
as `fallback`. The report line
`kissing-loop units: 6-bp n, KL120 n (half fit rms <= .. A, site deviation <= .. A), fallback n`
counts each, and a skipped or failed loop carries its reason in the placement record
(`KlPlacement::note`).

**Provenance.** `assets/kl120_unit.pdb` is the 18-nucleotide core of PDB 2BJ2, the minimized
average of the 1BJ2 ensemble (ColE1 inverted-loop kissing complex, Lee & Crothers 1998). It
holds chain A 7-15 and chain B 6-14, 383 heavy atoms in the residue library's names. The
loops are A8-14 (GAUGGUU) and B7-13 (AACCAUC), closed by (A7, A15) and (B6, B14). The unit
reads 2BJ2's loop pairs at C1'-C1' 10.19-10.78 Å, and 2BJ2 sits 0.63-1.08 Å backbone rms from
the eight 1BJ2 conformers over the same 18 nucleotides. Sites follow the coarse motif's order
(`model::kl120_motif`: `I1..I7` = A8-14, `J1..J7` = B13 down to B7, then the two closing
pairs; `SITE_TO_ASSET`).

**Register.** `kl120_register` takes a seven-pair loop whose loop nucleotides are consecutive
on both strands, and each stem's closing pair (`stem_closing_sites`, `KL_STEM_MAX_GAP`). A
missing closing pair leaves its sites unplaced.

**Placement.** As with the six-pair unit, each half (its seven loop nucleotides and its
closing pair, `HALF_SITES`) is fitted on its own sites, so the solved half-to-half pose is the
one written. The unit's sites are the model's: the motif's rest (`KL120_MOTIF_COM_SITES_NM`,
1BJ2's mean on the heavy-atom footing) superposed on the asset's oxRNA sites (0.92 Å rms).
The asset's own oxRNA sites sit 0.1-0.6 Å closer across every loop pair than the motif's, so
halves fitted on them land that much apart. The written loop pairs then read C1'-C1'
10.8-11.7 Å on loops solved at the motif's rest (a three-copy ring and a five-copy ring). On
the model's sites a loop solved at rest is written as the deposit's core
(`a_loop_solved_at_the_motif_rest_is_written_as_the_2bj2_core`). The half fits read
0.06-0.07 Å rms on those two structures, against 0.72 Å on the asset's own sites.

**What an export carries.** The backbone closure and steric relief then bend the closing
residues' backbones to meet the A-form stems (up to about 3 Å at an atom), while the loop
nucleotides stay within 0.8 Å. The core backbone is the 18 nucleotides' P, O1P, O2P, O5',
C5', C4', O4', C3', O3', C2', O2' and C1' (`CORE_BACKBONE`, `core_rms`). Over it the exported
cores sit 0.77-0.83 Å from 2BJ2 on the three-copy ring's three joins and 0.81-0.89 Å on the
five-copy ring's ten. The six-pair library unit wrote them 4.10-4.16 and 1.78-1.87 Å away.
Loop C1'-C1' reads 10.08-10.79 and 10.06-11.18 Å (1BJ2's conformers 9.88-11.31 Å), every
O3'-P at the cores' ends 1.589-1.617 Å, and no heavy-atom pair is under 2.2 Å.

Bases are replaced by the design's on each residue's own glycosidic frame
(`place::retype_in_frame`). A mismatch the design puts in a loop (a G.G) is therefore
written on the unit's pair geometry and left to the steric relief, so the cores are not held
through relief. A loop open on the structure being exported (`KL_FORMED_GAP_MAX_ANG`) is
skipped and reported, like the six-pair unit.

**Imported designs.** An imported design's own loop atoms replace a core only where all of
the core's placed sites still sit as read (`cores_off_source`, `SOURCE_FIT_TOL_ANG`). An
unrelaxed import writes its own atoms. A join between copies, whose halves were read apart,
or a loop the relax reshaped keeps the 2BJ2 core.

**A:A bulges.** `place_aa_bulges` places an A:A symmetric bulge as one more A-form pair,
since it is coaxially stacked (partner separation 10.2 Å, flanking C1' 9.9-10.1 Å). A 3-bp
duplex (last stack pair, A:A, next stack pair) is superposed on the placed flanking pairs,
which forces the A:A into the helix's register. Its internal geometry is then replaced by the
library template, fitted on residue A only, because fitting both residues would reproduce the
generated separation and defeat the template. `aa_pair_template` takes the A:A pair from an
in-run A:A of the design's own KL unit (`None` if there is none), centered on its midpoint.
Which endpoint pairs with which comes from the design's bulge detection. The template is
superposed on every atom the anchor pair shares with what is placed. That is usually one
anchor row, since two C1' points fix an axis but leave the rotation about it free. It is used
only where both designed bases are adenine, since `bulge_pairs` is geometric and also matches
A:U and A:C. A residue from the template already carries a correct adenine and skips the base
swap.

### Hand-in-hand loops: the 7JQQ unit (`rnatwine-pdb/src/hih_unit.rs`)

A loop the case puts on the hand-in-hand motif (`hih`) takes the 7JQQ unit after the seven-pair
cores. Wherever the pass placed a loop, the report line adds `hih n` to the kissing-loop units
and the placement census adds `hih units`.

**Provenance.** `assets/hih_unit.pdb` holds 16 residues of PDB 7JQQ, the phi29 packaging RNA
ring in a cryo-EM map (EMD-22441), with 341 heavy atoms in the residue library's names. They are
the interface K>L, the medoid of the five deposited interfaces. Chain A is the bulge side: G39,
A45-C49, G62 and C64. Chain B is the hairpin side: G78, A79, G82-U85, U87 and C88. Sites follow
the coarse motif's order of `model::hih_motif`, the eight kissing nucleotides, the bulge's two
flank pairs and the hairpin's two stem pairs (`SITE_TO_ASSET`).

**Register.** `hih_register` reads the case's own choice: a loop whose references are the hih
motif's, in the orientation the library chose. Flank and stem sites come from
`hih_motif::terminal_sites`, so a design without the deposit's topology there leaves those sites
unplaced.

**Placement.** Each half, its four kissing nucleotides and its two flank or stem pairs, is
fitted on its own sites (`HALF_SITES`). The solved half-to-half pose is therefore the one
written. Bases are retyped to the design's on their deposited glycosidic frames. The bulge's
other unpaired nucleotides, G40-A44, are left to the later passes, as the motif leaves them
uncaged. A loop open on the structure being exported is skipped and reported, like the other
loop units.

**Imported designs.** An imported design's own atoms replace a unit only where all of its placed
sites still sit as read (`hih_unit::cores_off_source`), as for the seven-pair core. A unit is
therefore never written half from the input.

### Loops on the A-form family (`rnatwine-pdb/src/aform_unit.rs`)

A loop declared on the A-form family (`kl_family = "KEY:aform"`) has no deposit unit. The library
unit, the KL120 unit and the hih unit leave it out (`aform_unit::aform_keys`), so no deposit's
atoms are written for it, whatever its length. After the hih unit, each formed such loop is placed
as one A-form stack fitted on its `2n` relaxed sites, by the fit a stem takes (`fit_one_stack`).
A loop open on the structure being exported is skipped and reported, like the other loop units.
Wherever the pass placed a loop, the report line adds `aform n` to the kissing-loop units and the
placement census adds `aform units`.

---

## Coordinates beyond a PDB's columns

A PDB coordinate column holds -999.999 to 9999.999 Å (`write::PDB_COORD_RANGE`). Past that, a
value runs into the next column and the file is misread. When a model reaches beyond it, as a
large tile in its design frame can, `write_pdb` translates the whole model to center its
bounding box on the origin and records the translation after the title
(`write::SHIFT_REMARK`). Ligands carried under `--source-numbering` move with it. A model too
large even when centered (about 2000 Å along an axis) is refused with a pointer to `.cif`,
which has no such limit and always keeps the model's own frame.

## Alpha kissing-loop half-units (`akl_unit`, adopted)

An alpha kissing loop is a four-base-pair inter-unit interface presented inside a
nine-nucleotide bulge. Without a template its bulge falls to the generic linker path, and the
design layout declares the cell at one stamped pair width like every other cell.

**Provenance.** The template is extracted from a model of an alpha-kissing-loop dimer rather
than a deposit. The assembly is reported as validated at AFM resolution, so the assembly is
evidenced but the atomic geometry is not experimentally determined:

| source | authority |
| --- | --- |
| loop and branched-loop motif templates | cryo-EM deposits: strongest |
| the aKL half-unit | a model of an AFM-validated assembly |
| the design layout's declared pair geometry | one idealized stamped constant: weakest |

The dimer's halves were aligned by hand, so the inter-unit transform is intent rather than
measurement, and it is neither extracted nor used. Only half the motif is taken: thirteen
residues, the two flanking pairs plus the nine-nucleotide bulge. The four pairing positions
are left behind. In the source, three of the four interface pairs are narrower at C1'-C1'
than its own Watson-Crick stems, and two carry donor-acceptor contacts under 2.2 Å. The core
is rebuilt from `duplex::build_strand` and fitted onto the template's core sugar-phosphate
atoms. Only its placement relative to the scaffold is read off the model.

**What it does**, per matched site:

1. take the thirteen-residue scaffold with the ideal core (computed once)
2. fit it by Kabsch on sugar and phosphate atoms onto the four flanking nucleotides an
   earlier pass placed (the anchor pair and closing wobble, both strands)
3. emit the nine bulge nucleotides only, inheriting the parent helix's pose
4. set each base from the design's own sequence (scaffold sugar-phosphate and library base
   ring, related by a fit on the shared sugar atoms)

Atom names are primed, which the relief pass needs to find their bonded restraints.

**Sites** are every half-declared connector and each half of a fully declared loop of four
pairs, whether the solve pairs it (closed or joined) or a role opened it. The template is one
arm's side of the interface, so a declared loop is placed arm by arm, each on its own flanks,
and its halves are matched without the loop's own pairs.

**Site matching is by topology and the conserved scaffold, never by the pairing sequence.** A
site has these features:

- a declared pairing run that is unpaired and exactly four long
- an unpaired run extending exactly one nucleotide 5' and four 3'
- both flanking nucleotides paired with adjacent partners (a bulge in one duplex rather than a
  hairpin)
- the 5' nucleotide `G`
- the 3' four `AAAU`, `CAAU`, `GGAU` or `UGAU` (`AKL_CLOSING_TAILS`, the platform variants).
  Every tail is placed on the AAAU model's backbone, with the design's own bases threaded on.

The four pairing positions are the connector's programmable part. Keying on them would fall
back silently to the linker path on a new connector, whereas keying on the scaffold fails
loudly.

A candidate is dropped if any of its nine nucleotides is governed by a loop, branched or
declared-motif cage, or is already claimed, and both skip classes are counted. Governance is
decided by nucleotide span (`CageCoverage::governed` plus each locked motif's sites), never by
a type name. The template evidences the bound state only. Each placement on an arm the solve
leaves unpaired (a half-declared connector, or a declared loop a role opened) is therefore
counted as `N bound-state-on-UNPAIRED (assumed, not measured)`, unlike an arm of a loop the
solve pairs. A declared four-pair loop with a half off the scaffold is placed by neither path
and is reported by key.

`AklReport` carries the candidates, placements, nucleotides emitted, the bound-state-on-unpaired
count, the core rebuild residual, the skip classes and the unmatched declarations. Per
placement it carries the anchor-fit residual and the two seam O3'-P distances. The residual is
expected rather than a defect, since the flanks are A-form and the template's closing pair is a
wobble. The coarse model is untouched.

---

## Crossover linkage from the deposit prior

`crossover_unit::close_crossovers` is on by default (`crossover_unit = "deposit"`), and
`"rotate"`, the legacy flag set, skips it.

**The defect.** At a crossover the two flanking nucleotides belong to different ideal
helices. With crossover edges rested on the deposit span, the exported C1'-C1' across a
crossover is 8.5-8.6 Å against the deposits' 8.8-9.2 Å. The two A-form sugars, however,
present O3' and P to the wrong sides, and O3'-P sits at 5-9 Å. The phosphate rotation reaches
at most `LINK_O3_C5_MAX_ANG` = 4.2 Å of O3'-C5', so alone it closes almost none.

In the deposits (88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL, 7PTK) the step closes because
nucleotide *i*, the 3' side of the first helix, flips to a C2'-endo sugar (delta ~133°, 71/88).
Nucleotide *i+1* takes one of two alpha/gamma families (F1: alpha g+, n = 34; F2: alpha g-,
n = 54) while staying C3'-endo. A rigid base-frame unit cut from the deposits leaves the
linkage open when transplanted (rebuilt O3'-P 2.6 +/- 1.0 Å), so the backbone is fitted
rather than copied.

**What it does.** For each crossover-class covalent edge (`crossover_steps`), bases,
glycosidic bonds and C1' atoms are immovable. The mobile atoms are `MOBILE_I` = C4', C3', O3',
C2', O2', C5', O5', P, OP1, OP2 of *i* and `MOBILE_J` = P, OP1, OP2, O5', C5', C4' of *i+1*.
Their Cartesian coordinates are minimized with `powell::minimize_powell` (`UNIT_XTOL` =
1e-3 Å, `UNIT_FTOL` = 1e-4, `UNIT_MAXFEV` = 200 000 per family) under sigma-scaled squared
restraints:

| term | target | width |
|---|---|---|
| intra-residue bonds of mobile atoms | the library's A-form monomer (`InternalTargets::from_monomer`) | `UNIT_BOND_SD_ANG` = 0.02 A |
| linkage O3'(i)-P, P-O5', O5'-C5' | `repair::LINK_O3_P_ANG` 1.61, `LINK_P_O5_ANG` 1.60, `LINK_O5_C5_ANG` 1.42 A | 0.02 A |
| intra-residue bond angles of mobile atoms, plus N-C1'-C2' | the monomer | `UNIT_ANGLE_SD_DEG` = 3 deg |
| C3'-O3'-P, O3'-P-O5', P-O5'-C5', O3'-P-OP | `LINK_C3_O3_P_DEG` 120.5, `LINK_O3_P_O5_DEG` 103.8, `LINK_P_O5_C5_DEG` 120.7, `LINK_O3_P_OP_DEG` 108.1 deg (means over the 543 bonded steps of 7PTQ chain C) | 3 deg |
| the four sugar stereocenters (signed volumes) | the monomer | `UNIT_CHIRAL_SD_ANG3` = 0.3 A^3 (a mirror image is 17 sigma away) |
| repulsion from placed atoms at graph distance >= 4 or in another residue | none below `UNIT_REPULSE_ANG` = 2.8 A; 1-4 pairs below `UNIT_REPULSE_14_ANG` = 2.6 A | `UNIT_REPULSE_SD_ANG` = 0.05 A |
| delta(i), epsilon(i), zeta(i), alpha(i+1), beta(i+1), gamma(i+1), delta(i+1) | the family's circular mean (`FAMILIES`) | its circular sd x `UNIT_TORSION_WEIGHT` = 1 |

Both families are fitted, and the lower objective wins. The fit is accepted when three
conditions hold. O3'-P must be inside `repair::BOND_TARGET_ANG` +/- `BOND_TOL_ANG`
(1.60 +/- 0.15 Å), and the worst restrained bond angle within `UNIT_ANGLE_MAX_DEG` = 30°. Every
moved atom must stay farther than `UNIT_CLASH_ANG` = 2.2 Å from a placed atom at graph
distance >= 3. Otherwise both nucleotides are left as placed, and the step falls to the
phosphate rotation, byte-identical to an export without the pass.

The two crossovers of a junction interdigitate. An unfitted neighbor's mobile atoms are
therefore excluded from repulsion and the clash check until that step is fitted, and steps
rejected on the first sweep are retried once every neighbor is final. Processing is in
nucleotide order and every container is a `BTreeMap`, so two runs are bit-identical.

**Reports.** `CrossoverUnitReport` gives, per step, the O3'-P before, after the fit and at the
end, the family, objective, evaluations, closest contact, bond-angle rms/max, the seven
torsions, and the method (`Prior`, `Rotation`, `Unreachable`). The CLI prints
`crossover steps N: closed-by-prior a / closed-by-rotation b / unreachable c` with the seam
defect count, and a line per step the prior left open.

**Limits of the claim.** The prior is soft: on a start that nearly closes, it alone leaves the
pucker short of C2'-endo. Where the coarse geometry demands the flip, most fitted crossovers do
go C2'-endo, but bond angles are strained by several degrees rms. The result is a restrained
closure rather than a deposit copy. Every accepted step satisfies the acceptance test, and
that is the whole claim.

---

## Backbone repair (`rnatwine-pdb/src/repair.rs`)

- `backbone_defects` returns O3'(i)-P(i+1) for every consecutive pair and those outside
  tolerance, as `(index, distance)`: the acceptance test and the defect map. A chain break is
  the first index of a new chain, so the step into it is a strand boundary rather than a
  defect. `o3p_statistics` gives the in-tolerance fraction (strict inequalities against
  literal 1.45/1.75) and the median.
- `close_backbone` rotates the 5'-phosphate group about its C4' pivot and the 3' oxygen about
  its C3' center (`CLOSURE_MOBILE_5P`: the phosphate group and the C5'/O5' it hangs from).
  The base ring, glycosidic bond and C1'-C4' core stay, preserving helical alignment. The new
  P lies on the sphere about its pivot and at `BOND_TARGET_ANG` from the partner O3'. That is
  a sphere-sphere intersection (`la::sphere_intersect`, which returns the closest reachable
  point with `exact = false` when the spheres are apart). Steps too wide to bridge are
  counted, never forced. The function takes `atoms` by value.
- `repair_crossover_linkage`: at a stack interface the two sugars may fail to present O3' and
  P to each other, so the bond is broken by orientation rather than distance. The repair
  rebuilds only P and O5' of the downstream residue on the target lengths (P at
  `LINK_O3_P_ANG` from O3' along O3'->C5'), each belonging to one step, so a repair leaves
  every neighbor as it was. Chi rotation is excluded, because it carries the sugar's other
  O3'/P along and can break good neighbors.
- `rigid_groups` returns `("kl" | "stack" | "loop", indices)`, KL units first, so a stack
  overlapping a formed KL leaves the KL's nucleotides to it. The 3-nucleotide floor is
  deliberate, since a Kabsch fit on 2 points leaves the rotation about their axis
  undetermined. Every nucleotide is still placed, and group membership is an optimization.
- `la::rotation_between` returns `-I` (improper) for antiparallel directions, reachable when
  a phosphate swings through 180°. Keep it improper, because a proper rotation there would
  change exported coordinates.

---

## All-atom steric relief

`relief::relieve` is on by default (`steric_relief`). An export can hold every backbone step
at 1.60 Å and still drive two residues through each other. The coarse model is blind to this:
its hard-clash test is 0.26 nm between COM sites (0.45 nm before P8d), and it reports zero clashes on structures
whose all-atom geometry has hundreds of heavy-atom pairs under 2.6 Å. The exporter closes the
gap.

The pass runs last, after placement, the KL refit and both closure passes, so what it reports
is what the file carries. Over the Cartesian coordinates of every placed heavy atom it
minimizes four groups of restraints, each in units of its own width so the objective is
dimensionless.

**The repulsion is soft-core, and its target is measured.** A pair 0.27 Å apart has to be
able to escape, which an inverse power's gradient prevents. The term is therefore quadratic in
the overlap and zero at and beyond the target, so it can push atoms apart and never pulls them
together. The target is an empirical contact distance rather than a van der Waals radius. The
data are the 18 367 non-bonded heavy-atom pairs of PDB 7PTQ and 7PTL inside 4 Å, with
hydrogens absent and same and adjacent residues excluded, as the acceptance measure does.
Their lower edge is 7 pairs below 2.6 Å, 36 below 2.7, and 212 below 2.8, with the closest at
2.42 Å. The target is the pooled 0.1th percentile, 2.666 Å. It clears the 2.6 Å criterion by
0.07 Å (a relieved pair settles about 0.01 Å inside the target against the positional group).
It also stays below the 2.7-2.9 Å hydrogen-bond shell that a 1st-percentile target (2.79 Å)
would push on.

**The bonded group is read off the library.** A bond is any pair inside 1.9 Å in the base's
ideal monomer, and an angle is two bonds sharing an atom. That covers base rings and
substituents as well as the sugar-phosphate, so relief cannot open space by flattening a base,
and a library change leaves no stale table. The phosphodiester bond and the four angles either
side are restrained on `crossover_unit`'s constants. The four sugar stereocenters (signed
volumes) belong to this group, because bonds and angles alone let a center invert through
planarity. The stereocenter count is reported before and after against the ideal sign, since
placed coordinates can already carry inverted centers, which the pass corrects.

**The stiffness ratio.** The stiffnesses are `1 / sd^2`: bonds `1 / 0.02^2`, angles
`1 / 3.0^2` per square degree, stereocenters `1 / 0.3^2` per square cubic Å, repulsion
`1 / 0.05^2`, and positions `1 / 0.5^2` (`RELIEF_POS_SD_ANG`). Bonded : repulsive : positional
stand at 625 : 100 : 1. Bonded above repulsive means that relief never buys space by breaking
covalent geometry. Repulsive two orders above positional means that the positional group
never decides whether an overlap opens, while it still holds the fold. The median atom moves
~0.1 Å, and the whole-structure heavy-atom RMSD from placed is well under 1 Å on the designs
measured. Only the positional width is new, and 0.5 Å is where both inequalities hold with the
largest margin (0.25 and 1.0 Å were measured against it).

**It repairs torn backbone as well.** The same objective pulls a distorted junction toward
ideal geometry, and that is the larger effect. Most exported backbone defects close, and the
crossover bond-angle deviation falls to the deposits' own range. Where a single-stranded
region was torn, the bonded group closes the step and the repulsion loses locally, leaving a
few residual contacts, which are reported.

**Cost.** The pass runs three rounds, each on a fresh non-bonded list, and each an L-BFGS-B
minimization with a projected-gradient tolerance of 1e-4. The default 1e-10 is never reached
with 10^5 variables. The list is a uniform grid, so the pass is linear in atoms. It roughly
doubles export wall time on the largest designs.

---

## Steric acceptance (`rnatwine-pdb/src/steric.rs`)

The O3'-P tolerance and the contact count are independent failure modes, since an export can
have zero backbone defects and many sub-2.2 Å pairs. Both are therefore reported together on
the coordinates the file carries.

- **Contacts.** A contact is a heavy-atom pair closer than 2.6 Å. The count excludes
  hydrogens, pairs within one residue, and pairs of sequence-adjacent residues, where the
  covalent step puts O3' and P 1.6 Å apart and nearby sugar atoms under 2.6 Å. The closest
  non-bonded approach in 7PTQ is 2.42 Å and in 7PTL 2.56 Å, so 2.6 Å is where deposited RNA
  stops, and 2.2 Å ("severe") is below both. Counts come with a per-1000-residue density, and
  the deposits read 11.0 and 1.4, both with zero severe. Validation: 7PTQ must report 6
  contacts under 2.6 Å, none under 2.2, closest 2.42 Å, and 7PTL 1, none, 2.56 Å.
- **By role pair.** The step class is promoted to the residue in the enum's declaration
  order: `crossover`, then `coaxial_seam`, `weld`, `kl`, `flank`, `helix`, `loop_linker`.
  Crossover and coaxial-seam steps are told apart by `COAXIAL_STEP_MID_NM` and
  `COAXIAL_STEP_RUNG_DEG`, on the delivered coordinates.
- **Grid search.** Cells are one search radius wide, with 27 per atom and linear cost. A unit
  test checks the search against a brute-force loop on a cloud dense enough to straddle cell
  boundaries.
- **Crossover bond angles.** `crossover_angle_stats` scores each crossover's restrained angles
  with `crossover_unit::angle_deviation_as_given` (the list a fit is rejected by). It reports
  the median, p90 and max of each step's worst deviation. The deposits read 5.3 / 5.6 / 6.5°
  (7PTQ) and 5.0 / 5.9 / 6.1 (7PTL), and a median far above that is distortion the export
  added.

---

## Construction and placement details

### A-form helix (`duplex.rs`)

`build_duplex` returns `(strand_a, strand_b)`, both 5'->3', with `strand_b[k]` pairing
`strand_a[len - 1 - k]` (reverse B for pair-aligned lists). Strand B applies the `STEP_FLIP`
dyad to each A frame. The rotation is a plain matrix product (column convention) and the
translation a row-vector product, and that asymmetry must be kept. An unknown base falls back
through `residues::lib_base` to `A`, and the `Result` is kept so a stricter library cannot
become a silent substitution. `build_strand` is exactly helical, and O3'(i)-P(i+1) closes at
1.595 Å (spread under 0.001 Å, from the finite precision of the stored step matrices).

### Placement (`place.rs`)

- The stack bend axis is the leading principal direction of the atom cloud. Its sign is fixed
  by pointing from the first strand-A residue's C1' toward the last (`oriented_axis`). Under
  `stack_fit = "grid"` a stack longer than `STACK_ARC_MAX_BP` (11, one turn, the minimum for a
  bend direction) is cut into `ceil(len / 11)` arcs. One arc cannot follow a strongly curved
  helix, and the grid search fails silently.
- `build_duplex` makes strand B the Watson-Crick complement of A, so at a non-canonical pair
  the designed base is substituted on strand B. Otherwise its ring would mismatch its
  glycosidic atom.
- `swap_base_ring` superposes the library monomer's sugar (C1' and its ring neighbors only, so
  pucker differences are irrelevant) and takes its base ring. Names are normalized to `'` for
  matching, and the caller's notation is restored. It returns `None` rather than emit a broken
  residue.
- Hairpins (`place_hairpin`, `loop_motif_chain`): chain T `AGAAAU` (GNRA) and chain U `AUUCGU`
  (UUCG), each the loop plus its closing pair. Each is superposed on every atom the closing
  pair shares with the placed pair (20+, since two C1' fix only an axis). The fit uses only
  the closing pair, so a motif can land on the wrong side of it. `HAIRPIN_MAX_SITE_DEV_ANG` =
  8.0 Å rejects that, and the caller falls back to per-nucleotide placement. Good hairpins can
  sit 5-6 Å from their coarse sites, so keep the threshold at 8.0. The designed base ring is
  substituted onto the borrowed backbone.
- Linkers (`place_linker`): one monomer per unpaired nucleotide, C1' on its relaxed site, O3'
  toward the next residue's P and P toward the previous O3'. It is deliberately a simple
  builder rather than a torsion-closing one, and the bond it leaves is reported by
  `backbone_defects`.
- Loop-outs (`place_loop_outs`): a single A crossing the major groove (flanking C1' 17.2 Å
  apart) at its relaxed C1', its base oriented to bridge the stack on one side and the A:A pair
  on the other.
- Short paired runs (`place_short_paired_runs`): a 1-bp run has no axis, and `stack_atoms`
  needs two pairs, so without this pass its base would point anywhere. A lone pair stacks on a
  neighboring helix, so a 2-bp duplex is generated. Its pair 0 (both strands) is superposed on
  the donor pair on `SUGAR_ATOMS`, and pair 1 is carried across. Source and target are
  filtered separately, so an absent atom is dropped rather than zeroed. The donor is chosen by
  distance rather than index, since these pairs sit beside a crossover, and an 8.0 Å cut
  separates an ordinary step from a crossover.
- A linker nucleotide's bridge frame has x along anchor-to-anchor and z from their midpoint
  toward its own relaxed site, so the base leans out of the groove as the fold puts it.

### Residue libraries (`residues.rs`)

The libraries are the C1'-centered monomer table (derived from
`rnatwine_core::analysis::helixfit::RNA_LIB_PDB` rather than transcribed) and the vendored
`RNA_lib.pdb` and `RNA_lib_full.pdb`, all `include_str!`'d.

- `library_variants` keys threaded variants by `(chain, resnum, restype)`. Some chains thread
  all four bases through one position, and keying on `(chain, resnum)` would merge them into
  one corrupt residue. `library_chains` returns residues in file order, with the first-seen
  type at multi-variant positions by default.
- ATOM/HETATM parsing is fixed-column and byte-indexed: chain 21, resnum 22..26, resname
  17..20, atom name 12..16, coordinates 30..38 / 38..46 / 46..54.
- `Residue` is atom name -> coordinate **in insertion order**. ATOM records follow it, so a
  reordering map writes a well-formed file with atoms permuted.
- `prime` normalizes `*` to `'`. The monomer library uses `C1*` and deposits `C1'`, and an
  exact filter on the wrong form matches nothing. `unprime` serves `stack_atoms`, which works
  in the `*` form. `SUGAR_ATOMS` lists both forms, and anything outside it is base ring.
- `rna_comp` maps an ambiguity code to itself, so with `lib_base` a partner of `N` gets `A`.

### Sequence (`seq.rs`)

- `Pcg64` reproduces numpy's PCG64 XSL-RR 128/64 seeded as `default_rng(seed)` does
  (`SeedSequence(seed).generate_state(4, uint64)`, words packed low first, then one LCG step,
  add the state, step again). A seed therefore gives the same random fill as numpy-based tools.
- `random_sequence` draws the lower index of each pair and fixes the partner by
  `wc_complement`. The A:A bulge flanking each kissing loop is forced to A on both sides
  (`NONCANONICAL_SAME_BASE`) before the canonical draw, so it is never overwritten with a
  Watson-Crick pair the library lacks.
- `read_sequence` handles both topology formats and returns empty when neither parses (a line
  with `N`/`K` fails the all-bases test), so `resolve_sequence` falls through. New-format line
  2 carries key=value annotations after each strand, so only all-base tokens are kept. The
  reader reproduces the upstream legacy quirk: the legacy branch is unreachable when line 2's
  base column is itself a valid token. Keep the quirk, since the caller's length check
  rejects the short result and falls through. `sequence_block` accepts the `.txt`'s
  `Sequence:` block only as a complete ACGU string.

### Writer (`write.rs`)

- Occupancy and B-factor carry a QRNAS restraint (with `POSRESTRAINTS=1`). Occupancy 0.00
  fixes an atom, 1.00 frees it, and `0 < occ < 1` is a spring of stiffness `1/B` kcal/mol/Å²
  at the input position. The default (1.00, 0.00) frees every atom, and `Restraint` emits
  per-nucleotide weights that hold helices and free junctions.
- `CHAIN_LETTERS`: upper case, lower case, digits (62). The index is clamped rather than
  wrapped, so strands past the 62nd are all written as `9`.
- `render_pdb` takes one residue per nucleotide in design order, world coordinates and primed
  names. `chain_breaks` gives the first index of each new chain.

### Viewer atoms (`rnatwine-run/src/pdb_source.rs`)

The viewer uses `rnatwine_pdb::export` rather than `export_pdb`, because its `Placed` map is
keyed by coarse nucleotide index, while the written PDB's residue serials wrap at 10000 and
would alias. The conversion to nm happens once (`ATOMS_ANG_TO_NM`). The file has no `CONECT`
records, so intra-residue bonds come from atom names (`BondTable`). An O3'-P bond is drawn
only under `INTER_RESIDUE_MAX_ANG`, so a torn backbone shows as a gap.
