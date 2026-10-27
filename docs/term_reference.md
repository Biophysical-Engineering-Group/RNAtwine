# Term reference

The long form for the energy terms, the model they are built on, and the checks run over
the result: geometry, constants and the reasoning behind them. Per-item documentation
(signatures, errors, panics) is in `cargo doc`. Units as in [physics.md](physics.md):
energies pN*nm, lengths nm unless marked.

---

## Configuration scope (`rnatwine-core/src/config.rs`)

A run config is TOML with `[flags]`, optional `[constants]`, `[run]`, `[assembly]` and
`[loops]`. `Config::load` / `from_toml` refuse an unknown section, an unknown flag, a flag of
the wrong type, and a `[constants]` value that differs from the compiled one
(`check_constants`; constants are read at the use site and cannot be rebound at runtime, so
`apply_constants_to_flags` routes a constant that is also a flag onto the flag and refuses a
disagreement). `[flags]` is applied on top of the adopted flags.

**Out-of-scope flags** (`OUT_OF_SCOPE_FLAGS`) name terms that are not implemented. A config
naming one is refused by name: accepting it would be a silent no-op, which is the defect the
adopted-path contract forbids. `coax_chain` is accepted only as `false`, which builds exactly
the model the config describes (so `configs/coax_off.toml` loads); `true` is refused.
**Retired flags** (`RETIRED_FLAGS`) are refused with the reason each was retired.
`check_combinations` refuses contradictory pairs (for example a template family other than
`motif` with `kl_weld_motif` or `kl_bkl_motif` on; `axis_bend` with `curvature_wall`;
`ss_linker_free` without `backbone_wall`; `twist_band` without `twist_term`).

The point-contact term that `k_rep` and `contact_mode` configure is not attached to the
solved model (see `solve/contact.rs` below); `contact_mode` accepts only `"quadratic"` and is
kept so a config round-trips. `k_rep` itself is live: it is the stiffness of the capsule term
and of the steric `contact` rule (`solve/steric.rs`, under `elastic.rs` below).

---

## Analysis

### `analysis/helixfit.rs`: all-atom duplex building and fragment fitting

Builds an all-atom duplex from the RNAbuild residue library (`RNA_LIB_PDB`, embedded once
here from `rnatwine-core/assets/RNA_lib.pdb`; other code re-exports `load_rnalib`) and fits
its bend, twist and groove phase against a target fragment. Distinct from
`model::helixfit`, which fits a coarse duplex.

- **Construction** (`build_duplex`) follows the Perl RNAbuild procedure: strand A laid 5'->3'
  with one `NT_STEP` screw applied to everything built so far after each residue, the stack
  turned over by `FLIP_STEP`, strand B laid from the reversed complement (screwing after
  every residue including the last, which moves the duplex rigidly). O3'-P must come out
  1.60 A (sd < 0.01) and cross-strand C1'-C1' 10.6 A (sd < 0.1).
- **Row-vector convention.** Rotations are applied as `p @ M`. `NT_STEP` is applied as
  translate, then Rz, Ry, Rz in row-vector order. Column-vector rotations, or a reordering,
  produce a plausible-looking helix with 2.37-3.74 A backbone bonds and C1'-C1' running
  10-26 A. `fit_ideal_is_exact` (an unbent duplex must fit itself at RMSD ~0, bend ~0) is the
  self-check to run after any change to the transforms, the padding or the bend call.
- **Screw axis** (`screw_axis`): the builder's exact step, 32.7012 deg, 2.8105 A,
  11.0088 bp/turn. Over- or under-twist (`apply_twist`: pair `i` rotated by
  `(i - (N+1)/2) * delta` about the axis, both strands together) must be about this same
  axis; an SVD-fitted axis introduces a spurious bend. The axis is read off the skew part of
  `M - I`; `AXIS_PT` is the minimum-norm solution of the rank-2 system (solved in the plane
  orthogonal to the axis, `min_norm_solve`), and any other convention moves `apply_twist`'s
  rotation center.
- **Bend axis sign** (`oriented_bend_axis`): the principal axis is oriented along strand A's
  5'->3' direction, because `apply_bend` is not symmetric under flipping it (it selects which
  end the centerline integrates from and which face `phase0_deg` picks).
- **Padding.** `build_bent` builds `PAD_5P_NT` (4) extra 5' nucleotides, scales the bend by
  padded/original length, then trims them, so the arc-end taper is outside the kept region.
  Change `PAD_5P_NT` only together with `PAD_5P_SEQ`.
- **Fitting.** `fit_fragment` is a coarse grid then coordinate-descent refine, building the
  unbent duplex once. `calibrate` fits all five shape parameters jointly across the longest
  eligible stacks, each with its own closed-form rigid placement; a pooled RMSD much above
  ~1e-3 nm means strained input or mis-identified segments.
- **Reference ranges, not bounds.** `BEND_OBSERVED_DEG_PER_BP` = (1.50, 7.87) deg/bp for
  natural helices (origami can exceed it); `TWIST_OBSERVED_DPB` = (-1.85, 1.70) deg/bp as a
  delta from `STEP_TWIST_DEG`. Twist and bend are not interchangeable: a bend-only fit
  absorbs real twist with a growing residual.
- `RnaLib` keeps per-base atom lists in file order (output row order depends on it);
  `parse_rnalib` normalises every atom name (`C1*` -> `C1'`).

### `analysis/report.rs`: the report checks

- `check` assesses a relaxation against the built structure. `termination` is `converged`,
  `iteration_cap` or `abnormal`; only the first counts as converged. `twist_reference`
  supplies a measured twist profile, else `KL_REFERENCE_TWIST_DEG`. Whether a loop was
  already closed in the export uses its **worst** rung, never the mean
  (`KL_WAS_CLOSED_MAX_NM`).
- `kabsch_align` superposes with reflection corrected, centring `mobile`, rotating, then
  adding `target`'s centroid. `kabsch_rotation_pub` is `R = Vᵀ diag(1, 1, d) Uᵀ`,
  `d = sign(det(Vᵀ Uᵀ))`, with V from the SVD of `H` and U from the SVD of `Hᵀ`: the shortcut
  `u_k = H v_k / sigma_k` loses orthonormality when `H` is near-singular.
- `local_rotations` gives each nucleotide the Kabsch rotation of its neighbourhood
  (`window` backbone neighbors either side plus its partner's window; identity below three
  neighbors). Orientation vectors are not derivable from positions but transform with the
  local frame, so written `.dat` files rotate them.
- `kl_antiparallel` is the dot product of the two loop halves' axes (near -1 when formed),
  each oriented along its own strand's nucleotide-index direction, not by pair-list position.
- `stack_rise_change` is the per-stack change in rise per pair, 0.0 (never NaN) for segments
  under two pairs; the axis is `solve::junction::stack_axis`, refitted in each geometry.
- Close-contact exclusion also covers `(i+1, j-1)` beside each pair `(i, j)`.
- `barriers` (`solve::barrier`): per term, the records whose conditioning weight is below 1
  at the scored geometry, which fade toward their worst case. A result with such records is
  held there by a barrier, not by the physics the term restrains, and the report says so:
  `conditioning barrier: N record(s) with W < 1 (term: count, lowest reading vs band top; ...)`
  on the CLI summary of a relax and of a score, and `n_barrier` with one `barrier` row per term
  in the run file's `[summary]` (absent in files written before 2026-10-17: unmeasured, not
  zero). The quantity named is the reading lowest against its band's top: a rung's or facing
  step's perpendicular length, an arm, a pair vector, a stem direction or chord (nm), an axis's
  `|cos|` or gap, a comb or window conditioning or stem-axis sum (A-form units). A reading that
  cannot be taken (no axis) counts as 0.

### `analysis/ab.rs`

`AbRow` is one design under one arm: all four report metrics plus per-KL gaps, since
formed/total alone cannot tell a closed loop from one that fails the twist check.
`out_of_plane` (third singular value of centered coordinates over `sqrt(N)`) is a fidelity
measure only, not a ranking of plausibility.

### `analysis/kl_break.rs`, `model/kl_release.rs`, `rnatwine-run/src/klbreak.rs`: loops that can break

`kl_break_test` (off) asks, after the relax, whether each closed kissing loop holds. A loop's
**release** is the elastic energy that drops when it is let go: the structure is relaxed again
warm, under the final model (`Flags::final_stage`, `quick_start`, no free copy for the strain
figure, the junction state the relax kept), once as it is and once with the loop released,
and the release is the difference. The loop **breaks** when the release exceeds
`kl_break_dg_scale x |dG| x KCAL_PER_MOL_TO_PN_NM` (6.9477 pN·nm per kcal/mol). A broken loop
re-closes when closing it again, from the structure it last held in, would cost less. Each
round makes the one change with the largest margin (ties to the first loop), then tests again
from the changed structure, until no change passes (at most `2 x groups + 1` rounds).

- **Releasing a loop** (`CaseOptions::release_kl_keys`, `RelaxationCase::released_loops`). The
  loop is built and caged exactly as when it closes; then every non-covalent stretch edge and
  bending triple with members on both of its sides is given zero stiffness, and the loop-wide
  terms (register, pose, coaxial alignment, bend balance, the capsule's pseudo-segment) leave
  it out. A side is a half, the helix segment its stem belongs to, and the loop nucleotides
  between them (`kl_release::sides`). Nothing within one side changes, so the release is the
  coupling across the loop and nothing else. Opening the loop by its role instead drops its
  pairs at build and returns the stem ends to built rests where the motif cage had set them:
  on the single tiles that alone moved stretch by 26-32 pN·nm, against releases of 18-38
  pN·nm. A loop whose two sides share a nucleotide (both halves on one helix) is reported
  `NOT TESTED` and left closed.
- **Groups.** On an exactly symmetric assembly (`state.symmetry`) a loop is tested in every
  copy at once, keyed by `base_key` (copy markers stripped: `3#2` -> `3`, `1#0->1#1` -> `1->1`),
  against `n x |dG|`, and the re-relaxes keep the symmetry. `kl_break_per_copy` tests each
  loop on its own and turns `assembly_symmetric` off for the re-relaxes, so a ring can break
  in one place. A single tile's loops are always tested one by one.
- **Free energy.** The export's `E` when it carries one. Otherwise ViennaRNA's `RNAcofold
  --noPS` on the two halves, each with one flanking base either side read on the tile
  (`RNATWINE_RNACOFOLD`, else `RNAcofold` on the `PATH`; the report names the version). Else
  `ASSUMED_KL_DG_KCAL` (-6 kcal/mol), marked `assumed` in the report.
- **Calibration** (`KL_BREAK_DG_SCALE`, 6). Every loop of the deposited tiles and
  assemblies the model is checked against is formed, so each must hold. Their ratios of
  release to `|dG|`, from the intact relaxed structures: 0.24-1.60 on three five-helix tiles,
  a 6-helix tile, two of its dimers and a three-copy ring, except the 6-helix tile's young
  isomer, whose strained clasp loop reads 5.25 (its next loop 2.51). That loop holds for hours
  before it breaks and re-forms as the other isomer, so the scale keeps it, under tension: at
  6 it holds 44 pN·nm from breaking. At 1 (the bare comparison) 15 of the 41 loop groups read
  above it. The release is an elastic energy in a coarse model whose stiffness is set for
  small deformations, and `dG` counts the loop's base pairs only, not its stacking on the
  stems; the scale absorbs both, and is a calibration, not a physical constant.
- **What it compares.** An elastic energy against a free energy of formation. The loop's
  entropy of opening, the solvent, the salt and the barrier to opening are not in the model,
  so the rule reads which loops are under the most strain, at the scale the calibration sets.
- **Report.** Per group: `dG`, the release, `ratio` (release / `|dG|` in pN·nm), the state,
  the release by energy term with the edges and triples released, and the largest stem kink
  (`stem_kinks_deg`, the swing of each pair's frame from the drawn tile about any axis normal
  to the stem) before and after the test.
- **The structure.** When a loop changes, the run ends in the tested structure (energy,
  report and coordinates); the flags shown are the run's own. Without a change the relax
  stands to the bit. The test cannot be cancelled from the app once it has started, and
  prints no progress lines.

---

## Reading the design (`rnatwine-core/src/io/`)

### `elastic_build.rs`: edges and their classes

`classify_edges` builds the edge list and class labels from coordinates in oxDNA units
(matching `crossover_threshold`). `skip_pairs` are the pairs of every open kissing loop,
whose built distance is splayed: a stack edge there would hold the loop open against its own
spring. A diagonal spans pair `(i, j)` to `(i+1, j-1)` and is skipped if either is excluded.

Reproduced defect: adjacent pairs `(0,3), (1,2)` emit two zero-length diagonals `(1,1)` and
`(2,2)`. It needs two base pairs on consecutive indices, which does not occur when every
hairpin has an unpaired loop.

`infer_crossover_rest` (read only under `crossover_rest_source = "inferred"`) takes the
shortest crossover as the reference (stretched by an unsatisfiable loop, never compressed)
and averages all crossovers within `tol_nm` of it; a plain median would split the difference
between good and defective crossovers. The adopted `deposit` path is in
[physics.md](physics.md) ("Crossover rest length").

### `pyfurnace_pk.rs`: kissing-loop connectivity

Kissing-loop connectivity comes from the `.txt` export, never from geometry: a
nearest-neighbor search on coordinates can pick the wrong register. `read_pseudoknots`
parses the `Pseudoknots info:` dict (`{'key': {'ind_fwd': [(a, b)], 'ind_rev': [(c, d)],
'E': -8.5, 'dE': 0.5}, ...}`, file order preserved; only the first range per side is used)
and the dot-bracket line.

- The halves pair **antiparallel**, `ind_fwd[0]` with `ind_rev[-1]`.
  `KissingLoop::from_ranges` is the only constructor (unequal ranges are truncated to the
  shorter, dropping the forward side's 3' tail and the reverse side's 5' tail), and
  `check_antiparallel` rejects a parallel list, which on an open loop would still give a
  plausible mean distance and show only as a scrambled twist.
- `dE` is a role hint: 1.0 closed, 0.5 open (`is_open`); some exports use 0.0 for loops
  that may be closed. Openness is decided on geometry (`open_by_geometry`: closed only if
  every pair is within `tol_nm` of the target; a partly zipped loop is open).
  `verify_against_geometry` flags a `dE = 1.0` entry that reads far or a `dE = 0.5` entry
  that reads closed.
- `pk_helices_from_structure` recovers loops from the bracket layers that the dict may not
  list: each layer is paired as a stack and consecutive `(i+1, j-1)` steps grouped into
  helices.
- **bKLs** (`detect_bkls`, `BklEvidence`): a kissing loop whose halves are asymmetric, one
  stem-flanked (a nesting bracket within `BKL_FLANK_GAP` dots), the other inside a bulge;
  often undeclared. With coordinates each candidate carries its mean pair distance and strand
  rise asymmetry; the rise asymmetry (~0 for a standard KL) is the reliable discriminator,
  pair-distance windows are not.

### `top.rs`: sequences

`read_sequence_iupac` (strands concatenated from `read_strand_sequences_iupac`, full IUPAC
alphabet, `T` folded to `U`) is the reader for real designs. `read_sequence` reproduces the
upstream four-base reader, which returns an empty sequence for any `.top` carrying a
degenerate code. `is_placeholder` is the predicate for "is this symbol a determined base",
so one reader accepts everything the exporter writes and a caller asks whether the design is
sequence-degenerate.

### `write_config.rs`: writing a `.dat`

`write_configuration` writes relaxed nm coordinates (divided by `OXU_TO_NM`) into a template
`.dat`: header, box line and untouched columns copied verbatim as text. With `pos_built`,
`local_rotations` rotates `a1`/`a3` to follow the local frame (pass it unless the motion was a
pure translation); `a3` is re-orthogonalised against `a1`, since template rounding can leave
them off perpendicular and oxView expects a right-handed frame. A particle-count mismatch or
fewer than three header lines is `Error::Format`.

`render_copies_from_str` is the writer a relaxed structure goes through
(`session::write_relaxed_dat`), for one copy or an assembly's several laid out copy after copy.
Its orientation frame is one copy as built, `RelaxationCase::copy_frame`: the design after its
layout repair, and for an assembly in its junction state, before any copy is placed. Each copy's
rotations are fitted from that frame onto the copy's own relaxed rows, with only the pairs
inside the copy as neighbors, so a copy's placement cannot enter its vectors. A copy's
built geometry would not do: it is placed and turned, not the frame the
template's vectors belong to (on a dimer whose second copy sits turned 180 degrees,
copy 0's vectors put 45% of copy 1's stem nucleotides' `a1` toward their partners; the
fitted ones, all). For one copy the output is `render_configuration_from_str`'s with the
frame's positions as `pos_built`, byte for byte.

---

## Model construction

### `model/build.rs`: the case

`build_elastic` builds an `ElasticModel` from the export. Every rest state (pairs,
diagonals, intra-helical bonds, bending angles) is taken from the built configuration, so a
correctly drawn design starts at zero energy; crossovers get `crossover_rest_nm`. Pass every
open kissing loop's pairs as `skip_pairs`.

`build_case` builds twice: once to find open kissing loops, again to omit their pairs from
the stack edges (and, under the motif template, the pairs of every closed loop the cage takes
over). Openness is judged on the **maximum** rung gap; `dE` and mean-gap tests misclassify a
splayed, partly zipped loop as closed.

- **Segments** (helix segments, `SEGMENT_MIN_BP` = 1) must not include an open loop's pairs,
  or both halves fuse into one rigid body and their separation freezes, which the
  termination label does not detect. The seam-brace finder uses `SEAM_SEGMENT_MIN_BP` = 3
  deliberately: at a floor of 1 every paired nucleotide is in a segment and no seam
  candidate survives.
- **Template resolution order:** the `kl_template_source` family, `template_from`, the
  first closed loop in this design, `reference_dat` + `reference_txt`, a closed 6-bp helix
  from the dot-bracket (only helices that measure closed; the dict need not list every loop
  nor mark the formed ones), then the baked 3HT motif. Never from an open loop (register
  undefined), so template selection never fails and a reference is optional. The choice is
  reported on `RelaxationCase::template_source`.
- **Template families** (`TemplateChoice`): `Motif` (default) takes cage, register template
  and formed test from the deposited motif and needs no reference. `Coarse` lifts a template
  off a formed loop here or in a sibling; the coarse lift is underwound relative to the
  deposits, because twist rides on the two diagonal families' asymmetry and a coarse lift can
  request only part of it. `Deposited` and `DepositedIntra` build index-free distances from
  baked constants (`KL_DEPOSITED_RUNG_NM` and two diagonals); they carry no handedness, so
  `build_case` hoists a handedness source for `ChiralityTerm`, which attaches only to the
  bendable model. `CoarseIntra` adds deposited intra-half rests to a coarse cross-half base
  and still needs a formed loop.
- `TemplateEntry`: two `(strand, offset)` sites and a rest in nm, strand `i` or `j`, offset
  from the start of the loop (index-free). A 6-bp coarse template has 16 entries: 6 rungs and
  two diagonal sets of 5, asymmetric to encode handedness.
- **Phase gate** (`opts.phase_gate`): a schedule, not a term of the energy. In a run's first
  solve, a loop whose halves have not met where the solve starts gets rungs only (distance
  restrained, relative phase free), so the halves rotate into register rather than dock
  rigidly. One rule for a loop within a copy and a join between copies: met or not met, judged
  on the rungs (`template_is_connected`), nothing else. The halves are read where the solve
  starts: the coordinates it is given (`session::PhaseGate::Start`,
  `CaseOptions::phase_gate_at`), else the build's own start (an assembly's placed start, else
  the built geometry). The final solve of every run has no gate (`session::PhaseGate::Off`): under `xo_stage`
  the final crossover stage, without it a final solve from the first solve's result whenever
  the gate held a loop. Every cage is therefore whole in the energy a run minimizes and a score
  evaluates. The loops the first solve held are `Solved::phase_scheduled` and the report's
  `phase gate` line.
- **Half-declared entries** are not an error: a loop with no partner takes no cage, register,
  formed test or pull and never becomes a `KissingLoop`. Each is classified against the
  dot-bracket on `RelaxationCase::unpaired_loops`: `External` (range not bracket-paired, the
  ordinary case) or `PartnerInStructure` (the model omits an interaction the dot-bracket
  declares; the report says so). No partner is invented.
- **Termination.** `abnormal` after zero iterations carries no `ITERATION LIMIT` text.
  `Termination::classify` reads the gradient first: `converged` is |g|_inf at or below the
  gradient stop (`lbfgs::GRAD_STOP_PN`, 1e-3 pN) at exit, whatever the exit; above it the
  label is the exit's (`iteration_cap`, `stalled`, `abnormal`) ([numerics.md](numerics.md)).

### `model/motif_rest.rs`: template-consistent motif rests

Every stretch edge, bend triple and twist step lying wholly within one motif footprint and its
abutting helices takes its rest from the motif's own geometry (2026-10-26); before, the footprint
was caged and seated on its motif but kept rests read on the drawn tile, so the relax pulled the
seated motif back toward the drawing (the relaxed ladders over-wound). Each abutting helix is
laid as the model's ideal A-form duplex from the template's two terminal pairs. Classes, by
where an element's nucleotides sit: held (every nucleotide a caged motif site; rest on the
template), seated (touches a site; rest on that footprint's laid run), run interior (no site;
rest on the ideal A-form duplex: rung 1.0221 nm, diagonal 0.8327 nm, strand step 0.5095 nm,
turn 27.23 deg). Ties between footprints go to the nearer, then copy-relatively, so every copy
of an assembly (a ring's closing copy included) chooses alike. Every other element keeps its
rest. The twist term's axis is unchanged (each step about its one-turn chord); only the rest
value changes. `PROBE_MOTIF_REST_STAGE` / `PROBE_S3C` are probe switches (release default:
stage 3, S3c off).

### `model/loop_roles.rs`: which loops close

`resolve` gives every declared loop a `Role` (`close`, `open`, `join`) and a `Source`:
`given` (the run's `[loops]`, `--role`), `saved` (`<name>.loops.toml`), `default`, `joined`
or `undecided`. Under `loop_roles_default = "ask"` (`default_role`): drawn within
`CLOSE_LOOP_NM` (4.15 nm) closes; drawn farther apart and named by a join between two copies
of the run's assembly (`AssemblySpec::sites_joined_across`; for an assembly's free copy, the
joined sites) is a join with source `joined`; anything else has no default and is
`undecided`, its `role` set to `provisional_role` (the `"drawn"` rule's: open beyond
`OPEN_LOOP_NM`, 10 nm, else close) for builds that are not solved. A loop whose halves cannot
be measured (`drawn_nm` NaN) is undecided, never closed silently. `session::require_roles`
turns any undecided loop into an `UndecidedLoops` error before a solve builds anything;
`session::build_options` (the viewer, `validate`, exports of the drawing, blueprints) does
not refuse. `roles_to_save` writes decided roles only, and not a run's `joined` default.
Role is the only input `skip_keys` reads: `open` and `join` drop the closing restraint alike.

### `model/assembly.rs`: the belt radius and the ring-start search

`belt_poses` places a ring's start at a `BeltRadius`: `Fit` (copy 0's centroid where the
join fit puts it), `Chord` (`chord_radius_nm(r_fit, turn, n) = r_fit sin(turn / 2) / sin(pi /
n)`, keeping the fit's centroid-to-centroid chord across the axis; the rise is not kept) or
`Set(r)`. `Belt` records the turn, rise, both radii and the one used; `AssemblyPlan::belt`
carries it to the run. `session::belt_radius` maps the flags (a set radius wins over
`assembly_belt_chord`). `session::solve_ring_starts` relaxes `RingStart::BeltFit`, then
`BeltChord` unless `chord_is_fit` (within `BELT_CHORD_SKIP_FRAC`, 1 %) or there is no belt,
then `Ring`, keeping the lowest final energy; `Solved::ring_starts` holds every start's
energy, the kept one and both radii, and `ring_scan` writes them per size.

### `model/helixfit.rs`: coarse duplex fitting

`ideal_duplex(n_bp, p)` is the canonical coarse A-form duplex (axis `+z`, first pair at the
origin, `a[k]` pairing `b[k]`) on oxDNA COM sites. `fit_segment` fits a segment with
`linalg::rigid_align`, which is reflection-free (a mirrored fit would report a small RMSD for
the wrong handedness), on both strands stacked so the strand phase is matched too.
`HelixFit::end` uses the module `AFORM_RISE_NM`, not the fit's own rise. `fit_all` skips
segments below `min_bp`, so fits carry their own stack index. `axis_direction` defaults to a
one-turn span, since midpoints spiral and a shorter chord measures the spiral. The derived
rest lengths are in [physics.md](physics.md).

### `model/bending.rs`: bending a point cloud

- `bend_weights(n_bp, min_frac, minor_phase_deg)`: per-step compliance, normalized to 1;
  `min_frac = 1` is isotropic, smaller values concentrate bending on one face with period
  `BP_PER_TURN`. At 11 bp per turn the grid never lands on the minor-groove minimum, so the
  realised anisotropy falls short of `1 / min_frac`.
- `centreline` returns the cumulative tangent angle and the 2-D bent centerline, arc length
  between points exactly `rise`. The first tangent is at `theta[1]` (there is no chord before
  the first point).
- `apply_bend` estimates the axis by PCA, rotates it to `+z`, applies `phase0_deg` about it to
  choose the bending face, and maps each point by the local frame interpolated at its own `z`.
  The centerline is isometric; the point map shears a base pair slightly (its two nucleotides
  sit at different `z`). The sample grid is sized `n_bp + 2` (`+1` would clamp the last
  point's weight to 0 and displace it at zero bend); `zmin` is added back after integrating
  `c`. Zero bend returns the input unchanged.
- `bend_axis_only` returns bent axis points in nm (unlike the rest of the module).
- `model/aform.rs`: a rotation about a known axis reduces the axis-point solve to an exact
  2x2 system in the perpendicular plane.

---

## Kissing-loop motifs

### `model/kl_motif.rs`: the deposited 6-bp motif

`KL_MOTIF_COM_SITES_NM`: twenty coarse sites, the 12 loop sites of a 6-bp kissing loop plus
the two terminal pairs of each abutting stem. Provenance: PDB 7PTQ chain C (4.08 A
cryo-EM), the mean of its four 6-bp loops after Kabsch superposition on the 12 loop C1'
(pairwise loop RMSD 0.28-0.46 A). Residue ranges (loop I / loop J / stem I pairs / stem J
pairs): 302-307 / 236-241 / (299,309),(298,310) / (233,243),(232,244); 329-334 / 197-202 /
(326,336),(325,337) / (194,204),(193,205); 369-374 / 171-176 / (366,376),(365,377) /
(168,178),(167,179); 402-407 / 138-143 / (399,409),(398,410) / (135,145),(134,146).

**Footing map** (`com_from_c1`). In the helix frame the radius is scaled by
`KL_MOTIF_COM_RADIAL_SCALE` (0.9292), the azimuth shifted by `KL_MOTIF_COM_AZIMUTH_RAD`
(-0.97 deg) and the height by `KL_MOTIF_COM_AXIAL_NM` (0.032 nm), the last two signed by the
strand sense (`KL_MOTIF_SENSE`). Measured on 14 stems of >= 7 bp shared by 7PTQ and a
pyFuRNAce export of the same design (per-site cylindrical offsets averaged; the two senses
agree), validated by reproducing the export stems' rung, both diagonals and the d = 1..5
intra distances to <= 0.017 nm. On the motif it gives rung 1.029 nm (`rung_nm`), diagonal A
1.305, diagonal B 0.820, intra d = 1..5 0.513 / 0.999 / 1.425 / 1.774 / 2.029 nm, welds
I6-SI1_3 1.001, J6-SI1_3 0.787, I6-SI1_5 1.535, J6-SI1_5 1.104 nm. `KL_MOTIF_C1_SITES_NM`
keeps the C1' sites so a test checks the conversion. The stem-terminal sites are mapped in
the loop frame although their stems tilt 10-13 deg off the loop axis, a misplacement up to
~0.02 nm, below the deposit's per-site uncertainty at the weld. Why the motif is on the COM
footing: [physics.md](physics.md).

**The tilted template** (`kl_template`, default `tilted`; `deposit`, the legacy value, is the
footing-mapped template above). The footing map puts the 7PTQ stems on the wrong helix
(radius 0.781 nm, strand phase 77.8 deg, stagger -0.292 nm, against 0.734 / 82.9 / -0.264 on
the beads `rnatwine import` gives the deposit and 0.748 / 82.8 / -0.253 for the model's own
helix; 0.079 nm per site), since it was calibrated on distances, which do not pin the three
apart. The tilted template (`kl_motif::TILTED`, `KL_MOTIF_TILTED_COM_SITES_NM`,
`KL_MOTIF_TILTED_FLANK_COM_SITES_NM`) reads the same four loops on the import's bead footing:
loop-superposed, the 26 x 26 site distances averaged and embedded (classical MDS, stress rms
0.0014 nm), then made exactly symmetric under the loop's pseudo two-fold: the 180-degree
rotation about a line perpendicular to the kiss axis that best maps each site onto its partner,
`Ik` <-> `J(7-k)` (pair k onto pair 7-k, halves exchanged), stem I <-> stem J, flank I 5' <->
flank J 5' and flank I 3' <-> flank J 3' (rms 0.061 nm over the 26 sites; flank 0.033). Each
loop and flank site is the mean of itself and the two-fold image of its partner. Each stem's two
welded pairs are the model's own ideal A-form unit, placed rigidly at one tilt against the kiss
axis, the mean of 7PTQ's two (11.94 and 18.91 -> 15.425 deg), stem I's azimuth and roll the
circular mean of 7PTQ's stem I and the two-fold image of its stem J (-76.01 and -109.66 deg),
stem J the two-fold image of stem I. In the template's frame (x the two-fold, z the kiss axis)
the two-fold is (x, y, z) -> (x, -y, -z) to the bit, so every rest, angle and template reads the
same from either half; a six-pair loop on it is read from its lower-numbered half, so the build
(the loop's capsules, laid from its first pair, and every cage and sum in pair order) and the
relaxed coordinates do not depend on which half a design declares first (the deposited template
reads each loop as declared). The weld then holds each stem where the deposit has it, on the
model's helix, without straining the stem's own steps. Against the deposited template: loop
distances within 0.112 nm (mean 0.046), rung 1.004 nm (1.029), welds I6-SI1_3 0.952, J6-SI1_3
0.747, I6-SI1_5 1.465, J6-SI1_5 1.078 nm (1.001 / 0.787 / 1.535 / 1.104), stem J's the same.
Fitted to each 7PTQ loop (loop sites superposed, rms over the 20 sites) it gives 0.073 nm in
either labelling of the halves (deposited template 0.090 / 0.094). One geometry serves
every reader of a six-pair loop (loop, weld and flank cages, the bend retarget, register and
pose templates, the formed test, and an assembly's placement, which fits each copy onto the
partner half of the same geometry): the library's six-pair entry is `KL_TILTED_ENTRY` under
`tilted` (`kl_library::in_force`). The bKL motif keeps its own footing-mapped sites
(`BKL_MOTIF_COM_SITES_NM`, the same map; not changed).

**The loop cage** (`loop_template`). `kl_template_source = "motif"` applies the all-pairs
cage over the 12 loop sites (66 entries: rungs, the A/B diagonals per step, the remaining
cross-half pairs, the intra-half pairs) at the closing stiffness (`k_kl`, `K_KL_PHYSICAL`)
to every loop that passes the `skip_kl_keys` gate, closed at build or open. Shorter loops
are truncated; a loop longer than every library entry is refused (`check_loop_size`).

A loop closed at build is caged because the formed test scores every loop against the
motif's profile. For such a loop `build_case` omits its 6 rungs and 10 diagonals from the
stack edges (the `skip_pairs` route), so the cage is the only restraint on those pairs. A
closed loop's pairs stay in the segment list (its stack remains a segment for the rise
report and segment-based terms); an open loop's do not. `open_loops`,
`restrained_open_loops` and `unrestrained_loops` keep their meaning; the register and pose
terms restrain every loop of 4 or more pairs. Under every other template only open loops are
caged. `RelaxationCase::cage` (`CageCoverage`) records which loops were caged, which were
closed at build, and why any was left uncaged; the CLI prints it.

The same coordinates supply, through `KlMotifRefs` on `RelaxationCase::kl_motif`, the
register/pose Kabsch template (`register_template`, 12 centered rows,
`RegisterTemplates.source = "motif"`), the formed test's reference profile
(`rung_angle_profile`: 0 / 28.6 / 58.9 / 86.7 / 113.2 / 133.2 deg under `kl_geometry`'s
unsigned rung angle) and the gap target (`rung_nm`, 1.029 nm). `report::check` takes them
from the case when present, else the constants (`KL_REFERENCE_TWIST_DEG`, `KL_TARGET_NM`),
and records which in `kl_reference_source` and `kl_gap_target_ang`. The COM profile sits
below the C1' motif's (0 / 29.4 / 60.7 / 89.5 / 117.8 / 140.3) because the footing map tilts
every rung by the same axial offset; the twist about the axis (0 / 30.8 / 63.8 / 94.7 / 126.8
/ 156.9) is unchanged.

**The weld cage** (`weld_edges`; `kl_weld_motif`, default on, motif template only) extends
each caged loop's cage to its stem-terminal pairs: every pair among the 12 loop sites and up
to 8 stem sites (190 pairs over 20 sites), rests from the motif, stiffness `k_kl`. Stem
pairs are found by sequence (`stem_terminal_sites`): from the loop's last I nucleotide
3'-ward to the first paired nucleotide whose partner lies 5' of the loop (stem I, abutting
rung 6); from the first J nucleotide likewise (stem J, abutting rung 1); then one pair
inward. A stem with fewer than two pairs is caged as far as it exists; a loop under 6 pairs
is not welded (`WeldCageReport` says why). Weld edges are appended in `build_case` after
the loop cage and before the stem braces, fixture and half cages, all of which skip edges
already present, so the motif's rests win.

**The flank cage** (`flank_sites`, `flank_edges`, `ext_cage_edges`, `motif_angle`;
`kl_flank_motif`, default on, requires `kl_weld_motif`) extends the cage to the unpaired
nucleotides between a caged loop and its stems.

- *Sites.* 26 sites (`N_SITES_EXT`): the 20 baked sites plus, per half, two 5' flank sites
  and one 3' flank site (`FLANK_I_5`, `FLANK_I_3`, `FLANK_J_5`, `FLANK_J_3`), from the same
  four 7PTQ loops through the same footing map (`KL_MOTIF_FLANK_C1_SITES_NM`,
  `KL_MOTIF_FLANK_SENSE`, `KL_MOTIF_FLANK_COM_SITES_NM`). Their scatter across the four
  loops is 0.35-0.63 A per site (`KL_MOTIF_FLANK_SPREAD_ANG`), looser than the loop's
  0.13-0.29 but tighter than the stem-terminal sites caged at `K_KL_PHYSICAL`, so they take
  the same stiffness.
- *Where.* Only in the motif's own context `((..[[[[[[.))`: a 5' flank pair when the stem's
  5'-strand closing site is exactly three nucleotides 5' of the loop's first with both
  between unpaired; a 3' flank when the 3'-strand closing site is exactly two 3' of the
  loop's last with the one between unpaired. `n_flank_sites` reports how many of six were
  found; the CLI's `flank cage` line sums them.
- *Edges.* Every pair touching a flank site, against loop, stem and flank sites, at `k_kl`,
  rests `site_dist_ext` (135 per loop with both stems), appended into the loop's
  `cage_edges` and `governed`. As cage edges they are measured by the cage ramp.
- *One rest per covalent member.* A backbone step between two motif sites (ten loop, four
  stem, ten flank steps) keeps its one backbone edge with the rest set to the motif distance
  (`covalent_rested`, `CageCoverage::n_covalent_rested`); no cage edge is laid over it. This
  holds the 0.71 nm step from the second 5' flank into the first loop nucleotide
  (`KL_MOTIF_FLANK_STEP_INTO_LOOP_NM`, 0.701-0.732 in the four loops) at its deposited
  length. `bulge_rest` and `crossover_rest` skip motif-rested steps. Every bending triple
  over three motif sites rests at the motif's angle (`motif_angle`,
  `CageCoverage::n_bends_rested`, 22 per loop); the built angle would pull against the cage.
- *`kl_release_flank`* does not decide a caged flank nucleotide (a governed site). Flanks
  the motif does not reach stay under it.
- *bKL.* The branched motif has 28 extended sites (`bkl_motif::N_SITES_EXT`), of which three
  are caged, per the two-instance 8TVZ check: the hairpin's second 5' flank (`FLANK_I_5B`,
  instances 1.26 A apart) and its 3' flank (`FLANK_I_3`, 0.79 A) at `k_kl`; the bulge's 3'
  flank (`FLANK_J_3`, 2.02 A) at `K_BKL_FLANK_J3 = K_KL_PHYSICAL * (0.44 / 2.02)^2` =
  1423.4 pN/nm (an edge touching both `fJ_3` and a C5 site takes the softer
  `K_BKL_BRANCH`). The hairpin's first 5' flank (`FLANK_I_5A`, 4.6 A apart between the
  instances, 0.37 vs 0.69 nm step) is not caged and no step through it is rested. 23 covalent
  steps are rested per bKL (ten loop, five flank, six stem, the C5 -> J6 kink at 0.83 nm, the
  C5 -> C3 opposite-strand step).

**One authority per member.** Under the motif template every nucleotide the loop, weld or
flank cage restrains is governed (`CageCoverage::governed`), and a built-rest brace with a
governed endpoint is not added: it would rest on the built pose while the cage moves the
site to the motif pose, storing the disagreement as strain. The families that yield:
`kl_half_rigid` (`add_kl_half_rigid`; what remains are pairs among a unit's flank and bulge
members), `kl_fixture` (`add_kl_fixture`), `kl_stem_braces` (`add_kl_stem_braces`),
`seam_braces` and `bulge_pairs`. The coaxial junction restraints (`COAXIAL_K_SEP`) and
`kl_coaxial` are not built-rest braces on loop members and are not filtered. The loop cage
itself yields to the covalent edge: its offset-1 intra-half entries land on the five backbone
steps per half, which keep their one edge (`CageCoverage::n_covalent_skipped`, 10 per loop).
What was dropped is recorded per family in `CageCoverage::legacy_dropped` and printed on the
CLI's cage line.

**Flag interactions.** `kl_formed_rest` is refused together with `kl_weld_motif` (two
sources of loop-to-stem weld rests). `kl_weld_motif` or `kl_bkl_motif` under any template but
`motif` is refused at config load and again by `build_case`; the message names the fix.

**Adopted and legacy sets.** `kl_template_source = "motif"`, `kl_weld_motif`,
`kl_bkl_motif`, `kl_flank_motif`, `backbone_wall`, `coaxial_seam_stack`,
`twist_axis = "one_turn"` and `kl_cage_ramp` (see [numerics.md](numerics.md)) are
`Flags::default()` and are written in `configs/adopted.toml` with the tuned physics values
and `crossover_rest_source = "deposit"`. `Flags::legacy_python()` /
`CaseOptions::legacy_python()` is the legacy set: `coarse`, no weld, no bKL motif, no ramp,
`midpoint`, span-classified crossovers on the inferred length, legacy physics values, no
covalent wall, no seam stack step, no flank cage. `configs/coax_off.toml` pins the four
geometry keys its calibration was made under, with its own physics values, and loads with
the default `crossover_rest_source`.

### `model/kl_library.rs`: selecting a motif

`KL_MOTIFS` answers "which deposited motif describes this loop". Each entry declares its
loop length (`n_bp`) and carries the all-pairs template, the register/pose template, the
formed-test profile, the gap target, the extended-site accessor, and the weld and flank cage
builders; it is a `static` table of descriptors with function pointers, so adding a motif is
adding an entry. `build_case` selects by family, then length: a loop the bKL classifier
claims takes `bkl_motif`; every other caged loop takes `covering(n_bp)`, the entry with that
pair count or else the shortest longer entry (truncated). A loop longer than every entry is
refused, and the message names the missing length:

```
KL "1" has 8 pairs; the motif library has no template for a 8-bp loop
(it describes 6, 7 bp) and refuses a longer one rather than cage part of it
```

Caging the first `n` pairs of a longer loop would change its meaning silently.

**Four-pair loops by context** (`kl_context_select`, on). A loop the four-pair entry covers is
chosen by where its halves sit. `build_case` reads each half's unpaired run on the stems, as the
import's context rule does (`kl_context::half_site`), and cages the loop on the aKL motif only
where both halves lie in an aKL bulge. That bulge is a 9-nt strand between same-direction runs of
four or more pairs: one unpaired nucleotide, the four kissing nucleotides and the 4-nt tail that
holds the A-minor run. A loop no four-pair family fits is refused with both halves' shapes, so no
loop is caged on a template its context does not fit:

```
KL "1": 4 pairs; 5' half in a strand of 9 nt at offset 1, tail 4, run 9; 3' half in a hairpin
loop of 7 nt at offset 1, tail 2, run 1
```

Under `kl_hih_motif` (on) a second family is read, the pRNA hand-in-hand motif `hih` (below). A
loop with one half in a 6-9 nt bulge strand that ends in its four kissing nucleotides, and the
other in a 5-7 nt hairpin loop with at most one nucleotide after its four, is caged on it. The refusal
then names both families' shapes. With `kl_hih_motif` off, selection is as without the family.

A declaration in `kl_family` (`KEY:aKL` or `KEY:hih`, comma-separated; a loop key, a site key or a
join's own key) decides a loop whatever its context. A declaration the halves contradict is
refused: an aKL whose halves have the hand-in-hand shape, or a hih whose halves both lie in aKL
bulges or that lacks a hairpin half. Loops of six and seven pairs keep the entry for their
length, because each length has one member and the bKL has its own classifier. A declaration is
never dropped: an aKL or hih declared on a loop of five pairs or more is refused (both describe
four pairs), as is one declared on a join on the plain duplex register (an inverted cap, or
`assembly_join_duplex`). A declared loop is left out of the bKL classifier, so it takes its
family or is refused. Under any template but `motif` a declaration of any family is refused at
the build, since no library family is caged there. The placement
walk chooses a join's register template the same way, on the tile's stems. With the flag off,
every loop of four pairs or fewer takes the aKL, as by length. Under any template but `motif`
the context flag is inert. The report's `four-pair loops` line names each loop's family and how it was
chosen (`by context` or `declared`). *In the code:* `kl_library::select`, `ContextGrid`,
`Selection`, `parse_declarations`, `refusal`, `kl_context::is_akl_half`,
`kl_context::is_hih_strand_half`, `kl_context::is_hih_hairpin_half`.

**The A-form family, by declaration** (`kl_family = "KEY:aform"`). A loop of any length, in any
context, can be declared on an ideal A-form kissing helix of its own length. The cage, register
template and formed test are a duplex join's (`duplex_join::aform_refs`; docs/assembly.md): all
pairs over the `2n` sites, the centred sites, and the ideal duplex's own twist profile and rung at
the report's default 5° tolerance. No stem is welded and no flank is caged, so the loop's stems and
unpaired flanks are held by the elastics and the backbone alone. The KL coaxial term, fitted on the
deposits' stems, leaves the loop out, as it leaves a duplex join out. The declaration is read
before the length rule: a loop longer than every entry builds, and the loop is never read by the
bKL classifier or the four-pair context rule. Nothing but a declaration chooses the family, so a
design that declares none builds as before. The placement walk gives a declared join the same
duplex. The report's `A-form loops` line lists the declared loops, and the weld and flank reports
give the reason for skipping them. *In the code:* `Family::Aform`, `Pick::entry` (`None` for this
family), `Pick::source`, `CageCoverage::aform`, `duplex_join::AFORM_SOURCE`.

`KlMotifRefs::loops` carries the scoring set for every loop the default entry does not score
(a branched loop, or another length); `KlMotifRefs::for_loop` reads it first and falls back
to the default entry. `TemplateEntry::k_scale` is a per-edge stiffness multiplier (1.0 except
where a deposit measures per-distance tolerance), carried through `truncate_template` and
the phase gate's `split_template`.

### `model/kl120_motif.rs`: the 7-bp motif

`KL120_MOTIF_COM_SITES_NM`: eighteen coarse sites, the 14 loop sites of a 7-bp kissing loop
plus the one closing pair each abutting stem contributes. Provenance: PDB 1BJ2 (solution NMR,
8 conformers; the ColE1 inverted-loop kissing complex), chain A 7-15 and chain B 6-14, the
mean after iterative superposition on the 14 loop sites. Site order `I1..I7` = A8-A14,
`J1..J7` = B13-B7 (`Jk` pairs `Ik`), then stem I's closing pair (A7, A15) and stem J's (B6,
B14).

- *One stem pair.* The measured motif boundary is the 7-bp kissing helix plus both closing
  pairs; motif-specific geometry is in the middle three steps, and a second stem pair would
  be ordinary A-form, left to the ideals.
- *No flank.* The closing pairs abut the loop directly (`((((.......))))`), so `flank_edges`
  appends no cage edge (and says so) but still collects the covalent steps between motif
  sites for resting on the motif distance.
- *Footing map.* The deposit's ordinary stems (fray excluded) fit the five-parameter duplex at
  r = 8.3964 A, delta 83.49 deg, rise 3.049 A, twist 28.37 deg, stagger -2.847 A, against
  the model's 7.553 A / 81.39 deg / 2.800 A / 32.730 deg / -2.732 A: a radial scale of
  0.899550, applied in the local frame of a three-pair window centered on each pair so it
  follows the bend (window residual 0.65 A mean, 1.18 A worst; sites move 0.84-0.90 A). Checks:
  the ordinary stem rung reads 11.54 A against a measured 11.487 +/- 0.457, the backbone step
  5.12 A against 5.134 +/- 0.233. The kissing rung is 10.3980 A (+0.1765 A against A-form,
  the same sign as the deposit's own offset); closing pairs 10.305 and 10.497 A; the two
  crossover steps 8.910 and 8.703 A, rested on the motif distance.
- *Both halves baked.* Half I onto half J through the pseudo-dyad leaves 2.34 +/- 0.20 A at
  70.1 +/- 1.8 deg on this footing across all 8 conformers, so a half plus a derived two-fold
  cannot stand in for the pair.
- *Cage tolerance* (`KL120_MOTIF_TOL_NM`). Each of the 153 site-pair distances carries its
  spread across the conformers (median 0.43 A, p90 0.69 A, ceiling 1.11 A; loosest at the
  A-side closing site). `k_scale(a, b) = min(1, (median / tol)^2)` softens a loosely
  determined distance in proportion to its variance, down to 0.148; nothing is stiffened above
  the closing stiffness.
- *Angle is a preference, not a cage.* The inter-stem angle reads 75.3-129.7 deg across the
  conformers (median 103.1, mean 104.4 +/- 20.0; estimator noise ~4-7 deg). No angular term is
  added: the bend lies inside the caged span and the cage carries it as distances, while
  carrying only one stem pair per side leaves the arm directions (30-37 deg scatter) unpinned.
  No target angle appears in the module.

### `model/bkl_motif.rs`: the branched motif

`BKL_MOTIF_COM_SITES_NM`: twenty-four coarse sites, the 12 loop sites plus the two terminal
pairs of each of the three helices a bKL abuts. One half is a hairpin loop, the other a 7-nt
bulge in an otherwise continuous helix (the bulge's closing pairs join consecutive
nucleotides of the opposite strand). Roles: **B**, the hairpin's stem (abuts rung 6 through
I6 and one unpaired nucleotide); **C5**, the helix 5' of the bulge (its closing pair abuts J6
directly); **C3**, the helix 3' of the bulge (abuts J1 through one unpaired nucleotide).
Site order `I1..I6`, `J1..J6`, B closing, B second, C5 closing (bulge strand, opposite
strand), C5 second, C3 closing, C3 second (`B_CLOSING` .. `C3_SECOND`, `LABELS`).

Provenance: PDB 8TVZ chain C (5.94 A cryo-EM), the mean of its two bKLs after superposition
on the 12 loop C1' (instances agree to 0.44 A on the loop; B 0.55 A, C3 1.66 A, C5 2.44 A).
Residue ranges (loop I / loop J / B / C5 / C3): 131-136 / 60-55 / (128,138),(127,139) /
(54,39),(53,40) / (62,38),(63,37); 315-320 / 239-234 / (312,322),(311,323) /
(233,218),(232,219) / (241,217),(242,216). Frame: z the least-squares cylinder axis of the
loop sites (radius 0.820 nm), rung 1 -> rung 6; origin on the axis at the loop centroid's
height; x = rung 1 projected perpendicular to z. The footing map is applied per instance
before averaging, the loop in its cylinder frame and each helix's terminal sites in that
helix's own frame (C5 is 118 deg off the loop axis; the loop frame would misplace it by
~0.1 nm). Since the helix frames are not recoverable from the constants, the COM sites are
baked; the loop sites alone reproduce through `com_from_c1` to 2.5e-4 nm (tested).
`BKL_MOTIF_C1_SITES_NM`, `BKL_MOTIF_SENSE` and `BKL_MOTIF_FLANK_COM_NM` keep provenance.

On the COM footing: rung 1.004 nm (`rung_nm`), diagonal A 1.259, diagonal B 0.807, intra
d = 1..5 0.512 / 1.000 / 1.436 / 1.804 / 2.089 nm, rise 0.29 nm per step. Helix axes to the
loop axis: B 13.9 deg, C3 169.5 deg (coaxial continuations; weld twists +72 / -73 deg, axial
separations 0.39 / 0.625 nm); C5 117.8 deg (`BKL_MOTIF_ANGLE_C5_VS_LOOP_DEG`), 104 deg to B,
69 deg to C3 (`BKL_MOTIF_ANGLE_C5_VS_C3_DEG`), its axis 0.212 nm from the loop axis. The
formed-test profile is 0 / 32.8 / 63.4 / 93.9 / 125.6 / 146.6 deg; the report names which
motif scored each loop (`KlDetail::reference`, `gap_target_ang`). The 78 edges touching a C5
site (`is_branch_edge`) take `K_BKL_BRANCH` (975.5 pN/nm; derivation in
[physics.md](physics.md)).

**Classification** (`classify_loops`; `kl_bkl_motif`, default on, motif template only).
Each declared half is read in place by `pyfurnace_pk::half_context`: `Hairpin` when the
nearest nesting brackets on its two sides (within `BKL_FLANK_GAP`) pair with each other,
`Bulge` when they pair with consecutive nucleotides of the opposite strand, `Flanked` when
brackets are present on both sides but neither holds, `Open` otherwise. Two equal contexts
are a standard KL; `Hairpin`/`Bulge` in either order is a bKL, the order saying which
declared half is the hairpin (templates, profile and register rows are built for that
orientation by `oriented` / `motif_site`). Where bracket evidence from `detect_bkls` exists
it must agree.

Helix roles are read off the pair list by sequence (`terminal_sites`), never by distance: B
by the stem-I rule; C5 the first paired nucleotide within `KL_STEM_MAX_GAP` 5' of J6, C3 the
first 3' of J1, their partners consecutive on the opposite strand (`C3's partner + 1 ==
C5's partner`). A bracket-classified bKL whose roles do not resolve stays on the KL motif,
recorded in `CageCoverage::bkl_fallback` and printed as
`classified as a bKL but LEFT ON THE KL MOTIF: <why>`. A bKL with a pair count other than 6 is refused (roles are read off J1 and
J6). With no structure line nothing is classified (`CageCoverage::bkl_note`).

For a mapped bKL the 12-site cage (`loop_template(hairpin)`), the register/pose template
(`register_template(hairpin)`, passed per loop to `KLRegisterTerm::from_info_with` /
`KLPoseTerm::from_info_with`) and the formed test's profile and gap target come from the bKL
motif. Under `kl_weld_motif` the weld cage (`bkl_motif::weld_edges`) completes the 24-site
cage: 210 non-loop pairs less those already on the model, B and C3 edges at `k_kl`, C5 edges
at `K_BKL_BRANCH` (`WeldCageReport { motif: "bKL", ... }`). The CLI tags per-loop lines
`[KL motif]` / `[bKL motif]` when a case mixes the two.

`HALF_NT_ACCEPTED` (9 or 6 nt) is the motif's account of the halves: the hairpin half carries
three flank nucleotides (9), the bulge half none (6). `coaxstack::coax_links` drops, at a
degree-3 segment, the neighbor least along the segment's axis; under this motif that is C5
(|cos 118 deg| = 0.47 against 0.97 and 0.98). Standard KLs are untouched by the flag.
`kl_bkl_motif = false` under the motif template puts every loop on the KL motif, for
comparison.

### `model/hih_motif.rs`: the hand-in-hand motif

`HIH_MOTIF_COM_SITES_NM` describes the pRNA hand-in-hand interface (`hih`): a four-pair kissing
loop between a bulge strand and a hairpin loop, as in the phi29 packaging RNA ring. It has sixteen
coarse sites. Half **I** is the bulge strand's four kissing nucleotides A45-C48, which end the
bulge, and half **J** the hairpin loop's four, U85 down to G82. Then come the bulge's two flank
pairs, **B5** (G39-C64) and **B3** (C49-G62), and the hairpin's closing pair **L1** (A79-U87)
with the pair outside it, **L2** (G78-C88).

**Provenance.** The sites are the consensus of the five interfaces of PDB 7JQQ, a cryo-EM map
(EMD-22441). Each interface was read on the import's sites and superposed by iterative Kabsch,
and each lies 0.57-0.87 Å from the consensus. The X-ray tetramer 3R4F, at 3.5 Å with a 6-nt
bulge, matches the kissing core to 0.99 Å over the eight kissing sites but not the flanks. The
mean rung is 1.0009 nm, the formed-gap target. The twist profile reads 0 / 35.05 / 60.43 /
93.13° from the bulge's 5' end. The register pairs G39 with C64, as 7JQQ does.

**Orientation.** The template's hairpin is half J. A loop whose hairpin is its 5' half is read
from the other end, so either order takes the same cage. The library holds one entry for each
orientation.

**Cages.** The loop cage is all 28 pairs of the eight loop sites. Under `kl_weld_motif` the weld
cage adds every edge to a flank or stem site that the model does not already carry, at `k_kl`.
Flank and stem sites are found by sequence offsets from the kissing nucleotides, never by
distance. B3 is the pair directly 3' of `I4`. B5 is welded only where five unpaired nucleotides
separate it from `I1`, as in the deposit. L1 and L2 are welded only where the hairpin loop has
two nucleotides before its four and one after. A loop of other lengths keeps its loop cage and
the welds its topology allows. The flank cage adds no edge, and the bulge's other unpaired
nucleotides (G40-A44) stay uncaged. The kink of the parent helix therefore comes from the
elastics and the assembly.

**Formed test.** The five deposited interfaces lie 1.8-7.1° from the consensus profile, so the
formed test reads this motif at `HIH_TWIST_TOL_DEG` = 7.5° rather than the 5° default. The
tolerance travels with the loop's references, and the report reads it per loop.

*In the code:* `oriented`, `motif_site`, `HIH_ENTRIES`, `hih_entry`, `loop_template`,
`weld_edges`, `WeldCageReport { motif: "hih", .. }`, `terminal_sites`, `BULGE_LEAD`,
`LOOP_LEAD`, `LOOP_TRAIL`, `flank_edges`, `MotifRefs::twist_tol_deg`, `refs`,
`rung_angle_profile`, `register_template`, `loop_nucleotides`, `SOURCE` (`hih motif`).

### `model/kissing_loop.rs`: geometry, templates and braces

Two hairpin loops pair antiparallel (`fwd[0]` with `rev[last]`). A base pair held by one
distance edge has no torsional or bending rigidity, so rungs alone leave the halves'
relative twist free; the two diagonal families differ in length and encode handedness.
Connectivity is read from the `Pseudoknots info:` block, never from geometry, and an open
loop carries no stack edges (its rungs and diagonals would cement it open).

**Templates.**

- `kl_template` lifts 16 entries from a formed 6-bp loop: `n` rungs, then the two diagonal
  families interleaved (`(i,k)-(j,k+1)` then `(i,k+1)-(j,k)` per `k`). Order matters because
  float summation is not associative. `kl_ref` must be `KissingLoop::pairs`, never a distance
  search, and never an open loop.
- `kl_template_3ht` is the baked 3HT motif in the same shape and order, the terminal fallback
  when a design has no closed loop and no reference (ranked below both). It emits one value
  per diagonal family where a live lift's values vary slightly, so comparisons are to a few
  ULPs. `KL_3HT_RUNG_NM` (1.02216 nm) is a rest length, not the formed-test target
  `KL_TARGET_NM` (they differ by 4.0e-5 nm).
- `kl_template_deposited` builds the same shape from deposited constants.
  `kl_template_intra` appends intra-half entries (per `tag in (i, j)`, ascending `d`,
  increasing offset) so each half cannot compress along its own axis;
  `KL_DEPOSITED_INTRA_NM` is indexed from `d = 1` (iteration order is append order) and is in
  nm so a real compression reads negative. `KL_TWIST_PER_STEP_MODEL_DEG` (22.5) against
  `KL_TWIST_PER_STEP_DEPOSITED_DEG` is why a coarse template cannot reach the deposited twist.
- `truncate_template` keeps constraints inside the first `n_bp` steps; `apply_template` maps
  a template onto a loop's indices in template order.

**Geometry and the formed test.**

- `kl_geometry` checks both pair distances and twist: rungs can sit at the target with tens
  of degrees of twist error. `twist_deg` is the **unsigned** angle of each rung to rung 1, so
  it saturates at 180 deg; compare only against `KL_REFERENCE_TWIST_DEG` = [0.0, 31.5, 62.8,
  93.5, 122.5, 145.0] (measured with the same convention). The dot product and `norm_np` use
  plain arithmetic, not the fused multiply-add of `geom::dot`/`geom::norm`: near an `acos`
  argument of 1.0 a 1-ulp difference becomes `~sqrt(eps)` in the angle.
- `twist_error_with` is the RMS deviation from the reference profile: below ~5 deg formed,
  above ~20 deg closed in distance in the wrong register.
- `kl_formed_report`: a twist-register test with a 5 deg tolerance; reporting uses the mean
  rung distance, openness elsewhere the maximum.
- `is_hinged_with`: closed at one end, splayed at the other, judged on the spread of rung
  distances (`HINGE_SPREAD_NM` = 0.70 nm; fewer than 3 pairs is never hinged). A hinged loop's
  diagonals encode the phase it is stuck in, so imposing them prevents closure.
- The phase gate does not read the hinge test. A join's halves read hinged by how they faced,
  so a ring's joins were caged one way from belts up to 8 nm and another from 9 nm; a tile's
  loop drawn uniformly open kept its diagonals while a join in the same state did not. Every
  loop not connected at the start now gets rungs only.
- `template_is_connected`: every rung satisfied within tolerance (halves met; phase may still
  be wrong), judged on rungs alone so the test is not circular with what it gates.
  `PHASE_LOCK_TOL_NM` (0.15 nm) is the phase-gate tolerance: diagonals engage only once rungs
  are satisfied.
- `KL_FORMED_MAX_NM` (1.15) is unused by this model. The solver's closed threshold
  (`CLOSED_FACTOR * KL_TARGET_NM` = 1.636 nm) and the exporter's (1.500 nm) answer different
  questions and stay separate.

**Braces and cages** (the built-rest families that yield to a governed site under the motif).

- `kl_stem_pairs` finds the stem pair each loop end stacks on, by sequence proximity along
  each strand, never by distance (the two loops of a formed KL are adjacent, so the nearest
  pair is often the other loop's stem). It walks outward for the first paired nucleotide not
  in this loop, +1 first then -1.
- `add_kl_stem_braces` braces each loop to its stem as a rigid A-form step (both
  cross-diagonals and both rails: an angle term would leave twist free). Rests come from the
  built geometry; an open loop (worst rung beyond `KL_TARGET_NM + SELF_REST_TOL_NM`) takes
  rests from `template_geometry` (`kl_stem_template`: medians over the design's formed loops,
  gated on every rung, not rung 0), scaled by `1 / (1 + (dev / 0.02)^2)`, and a brace that would
  store more than `OPEN_BRACE_E_CAP` (12 pN*nm, about 3 kT) in the built geometry is skipped.
  `SELF_REST_TOL_NM` equals `PHASE_LOCK_TOL_NM`; a wider bar would weld a splayed interface open
  at zero stored energy.
- `add_kl_fixture` welds each unit to the `KL_FIXTURE_TERMINAL_BP` (2, the minimum that fixes
  all six relative dof) terminal pairs of its stem, at `KL_FIXTURE_K` = 4.8e4 pN/nm
  (off-round so it stays outside the 2% stiffness match windows of `K_STACK` and
  `K_DIAGONAL_BEND`). Every weld is satisfied at build. Do not close a stem-to-loop register
  gap by re-resting the welds: the gap is closed where the unit is posed. `kl_fixture_sites`
  excludes the unit's own pairs from the terminal-pair search (else it welds the loop to
  itself); a half that is its own segment anchors on the next stack outward (inward side wins
  a tie). `kl_unit_pinned_members` pins rung and A:A bulge members and releases the remaining
  unpaired flank (`release_flank`).
- `add_kl_half_rigid` locks each half to its built conformation with all intra-half
  distances at `KL_HALF_K` = 5.0e4 pN/nm, so an open half keeps its shape while travelling.
  It must run before any force-capped term (which sizes `max_dev` to the edge list).
  `KL_HALF_K` equals `KL_STEM_K` numerically, so select on the edge block, never on `k`.
  An alpha kissing loop (four pairs) is braced arm by arm as a thirteen-nucleotide unit,
  its nine-nucleotide bulge with the two closing pairs (`akl_units`, the exporter's template
  span), with no flank released: the whole bulge is the motif. Open or closed, every arm is
  braced; a role decides a loop's pairs, never its shape. A half-declared site whose declared
  range is a four-nucleotide core in the same bulge (a self-complementary aKL connector, which
  the dot-bracket cannot pair) is braced the same way on every copy, partner or not
  (`akl_arm_units`, `akl_site_cores`); joined through `assembly_palindromic_sites`, its arm is
  the join's half and is listed once. The unit is not welded to the stacks
  beyond it (`add_kl_fixture` sees hairpin and bKL halves only): a bulge sits mid-helix, and a
  weld both ways would stiffen the helix through it.
- `append_edges` keeps all four per-edge arrays the same length and appends uncapped (`inf`).

**A:A bulges.** A 180-degree kissing loop is one coaxial helix through the A:A bulge, but the
dot-bracket calls the bulge unpaired, which severs the network where stem meets loop.
`bulge_pairs` finds unpaired nucleotides that are geometrically paired anyway, both flanked by
real pairs that are themselves partners (so the candidate continues an existing helix); it is
geometric, so any non-canonical stacked pair is found. `add_bulge_pairs` attaches them as
rungs at built rests (idempotent). `correct_bulge_rest` retargets the two over-long backbone
steps into each loop to library lengths (the exporter builds them far wider than a backbone
step, and `K_BACKBONE` would pin them there), only above `BULGE_REST_MIN_NM` = 0.60 nm (the
reference duplex step is 0.557, the export's bulge step 0.861). It works on KL-unit runs
(`kl_unit_runs`: halves of any length >= 6, grouped by strand, since the outer A:A member can
be separated by an unpaired loop-out), because the two leading steps take different lengths.
Since 2026-10-19 it does so under two conditions: only the units of loops the model restrains
as a kissing complex (a loop left open or unrestrained has no complex, and keeps its drawn
steps), and only to shorten a step (one drawn at or under its target keeps its drawn rest).
The deposits support both: across the 36 A:A flank steps of the KL deposits the steps read
0.544 nm (q10-q90 0.496-0.598) from the end and 0.755 nm (0.718-0.820) next, under both
library targets (0.70 / 0.83), so a drawn step under its target is not over-stretched.
`bend.l_avg` is untouched.

### `model/reference.rs`: axes and coaxial steps

`smoothed_axis` fits the helix axis from pair midpoints over at least one full turn (less
measures the spiral). The crate's axis routines (`solve::junction::stack_axis`,
`solve::propeller::stack_axis`, `solve::curl::exact_axis`, `solve::curl::smoothed_axis`, this
one) are each calibrated independently and must not be unified. `coaxial_steps` returns the
midpoint-to-midpoint rise (~0.427 nm, not the 0.281 nm axial rise) and the turn between
consecutive rungs along one chain; callers filter to closed loops first.

### `model/stacking.rs`: stacking struts and helix observables

A lone rung fixes backbone distance but leaves the pair free to shear; the cross-diagonals per
step supply twist resistance. Only `seam_braces` / `add_seam_braces`, the design-coaxial seam
step and the observables reach the solved model; `axial_struts`, `radial_struts` and
`coaxial_struts` belong to `stack_constraints` (viewer and staged route).

- `axial_struts` hold rise while leaving bending free (span >= 2, since a one-step chord
  shortens on bending). `radial_struts` cross the duplex over two steps and hold each pair's
  radial standoff. `coaxial_struts` brace the last `n_bp` pairs of a stack to the first of its
  coaxial partner (three edges per paired step, the third the cross-diagonal); crossovers are
  genuine hinges and are left alone. Edge sets are deduplicated and sorted where noted, since
  edge order is summation order. Rests come from `pos`: pass an unstrained configuration.
  `K_AXIAL` = 3.0e5 pN/nm (above the backbone, so stacks bend rather than telescope);
  `K_COAXIAL` = 3.0e4 (a junction is where the structure may flex).
- `seam_braces` brace pairs that stack geometrically but not in register (at a seam the helix
  hands off to a different partner strand, so the builder's register test fails and the pair
  has a bare rung). A candidate is within `max_rise_nm` of a braced neighbor with rungs
  within `max_angle_deg`; the brace makes a rigid tetrahedron. Unformed loop pairs go in
  `exclude_pairs`. `SEAM_MAX_RISE_NM` (0.45) is a rung-midpoint separation, not an A-form
  rise. `add_seam_braces` with `k_brace = None` uses the maximum existing stiffness and drops
  edges already present.
- **An assembly's seam braces are read in placement-independent frames** (`seam_braces_framed`,
  `pipeline::assembly_seam_braces`, 2026-10-26). A pair's nearest stacked partner used to be
  taken over the whole placed assembly, so two starts of one ring braced different pairs (the
  Trapazoid-120 ring of 7's belt start had 28 inter-copy braces its ring start lacked). Now each
  copy's pairs are read in that copy's own rows, and each inter-copy join's pairs in the join's
  seated pose (`JoinPlan::seat_nm`, as the capsule floors read it), with the same rise and angle
  limits. The rest and orientation are read in the winning frame. A tie within `SEAM_TIE_NM`
  (1e-9 nm, rounding) goes by copy-relative keys (copy frame first, then the join's site and the
  pair copy's role in it, then the partner's side and local index), never by declaration order.
  Unformed-loop exclusion is read per frame. Designs that are not assemblies are read as before.
- Observables: `stack_rise` (midpoints projected on the frame axis and differenced; raw
  midpoint spacing is not the rise), `orbit_radius` (collapse toward zero is the mode radial
  struts prevent, invisible to strand-local distances), `turning_angle` (axis-free, preferred
  on short stacks), `fraying` (terminal-versus-interior rise excess; a tilted axis makes it
  slightly positive on an unfrayed stack, so read it as relative).

### Design-coaxial seams as stack steps

`CoaxialSeam`, `coaxial_seams`, `seam_stack_struts`, `seam_bend_triples`,
`merge_seam_segments`; flag `coaxial_seam_stack` (default on). Why: [physics.md](physics.md).

The segmenter (`solve::rigid::helix_segments`) splits a helix wherever the pair list stops
running `(i, j) -> (i + 1, j - 1)`: at a nick, a strand change, a bulge. Without this flag a
seam between two segments stacked end to end had one backbone edge and one 300 pN/nm
coaxial-junction strut, where an interior step has two diagonals, four bending triples and a
twist step.

- **Seam test.** A pair at one end of segment `lo` and one at an end of segment `hi`, joined
  by a covalent step on one strand, with built midpoints within `COAXIAL_STEP_MID_NM` (0.6 nm)
  and rungs within `COAXIAL_STEP_RUNG_DEG` (45 degrees), the numbers
  `classify_edges_topological` uses to tell a coaxial step from a crossover. Interior pairs
  never seam; each segment end has at most one seam (nearest wins); a one-pair segment may seam
  on both sides.
- **Orientation.** The pairs are stored so slot 0 of `p1` and `p2` is one physical strand
  (`hi_swapped`), with `lo_rev` / `hi_rev` recording walk direction, so `p1 -> p2` is a
  within-segment step.
- **Added:** the twist-dominant diagonal `(p1.0, p2.1)` at raw `K_STACK` and the
  bend-sensitive `(p2.0, p1.1)` at `K_DIAGONAL_BEND_SOFT`, at built rests, appended before the
  `k_stack_scale` / `k_diagonal_bend` rescales so they land at the delivered stiffness; the two
  bending triples on the strand the chain does not continue through, at `EI_STRAND`, built
  angles (`ElasticModel::append_bend_triples`); and one merged pair run per seam chain for the
  twist term, so the seam step and the one-turn chords across it are restrained. Every other
  term and the report keep the original segments.
- **Joins between copies** (`assembly_join_stack`, adopted since 2026-10-19). A duplex join
  between copies (`AssemblyPlan::unstacked_loops`, or a join through palindromic sites,
  `AssemblyPlan::palindromic_sites`, declared on the A-form family) is one more segment, and `joint_seams` finds its two nicks by topology: a covalent step within
  one molecule, not a crossover, from the join's end pair into a stem's end pair. A design
  seam keeps its segment end. The joint seams take the same diagonals and bending triples, and
  the twist, curvature and axis-bend terms merge them into runs (`pipeline::JointStack`). Every
  record across a join rests on `seated_frame`, the run's copies posed so that each join it
  crosses sits on its ideal A-form duplex. A join the phase gate reads open where the solve
  starts (`phase_free_loops`) waits, as its cage does, for a solve from the formed join. The
  report's `joint seams` line counts them. A kissing loop declared on the A-form family (the Shu
  rings' R/L joins) is a loop, not a duplex join, and is not stacked. Off under the legacy flags.
- An existing diagonal is not doubled (counted); a seam inside one KL-coaxial stem run is left
  to that term (counted); the coaxial-junction strut stays. The CLI reports it on one
  `coaxial seams` line.
- **Nick bend (`nick_bend_scale`, H1, batch 5b).** At a true nick the bending triples a seam
  adds are at `EI_STRAND` times `nick_bend_scale`. A seam is a true nick when the backbone of the
  strand it breaks is cut there: a strand terminus on at least one side (a 3' end stacked on a 5'
  end, or a terminus stacked on a strand that runs on as a flap, as at the TO1-2 tail joins,
  whose tails pair 6 nt and leave a 2-nt 3' flap). A crossover exit, where the strand runs on
  out of the helix on both sides, keeps `EI_STRAND`. One rule by topology at a design's own seams
  and at the joint seams alike, so a nick drawn inside one design and the same nick written as a
  join between copies are softened alike. 1 is the helix's own stiffness; the default is
  0.1 (swept 0.05-0.5 on TO1-2 with the natural class, every seam softened: at 0.15 and
  below the hs start's squares are within 0.12 nm of flat and the hier start's at 0.32-0.34 nm;
  at 0.25 and above the hs start stays warped, 0.65-1.24 nm; 0.1 and the true-nick scope chosen
  by C.G., 2026-10-21). On TO1-2 the true-nick scope gives the same square warp as softening every
  seam, within 0.07 pN nm in energy (all 16 softened triples are at the joins), and it leaves the
  deposits' crossover exits stiff (8BU8: 0.8289 nm rms with every seam softened, 0.7809 with true nicks,
  0.7596 before). Only the bending triples are scaled: the seam's stacking diagonals, the twist
  step and the coaxial-junction strut keep their stiffness. The CLI reports the softened
  triples on one `nick bend` line.

---

## Model assembly (`rnatwine-core/src/pipeline.rs`)

`build_solve_model` attaches every adopted term to `case.model` in place and returns
nothing; `fold_plain` resolves `k_stack_scale`'s sentinel, assembles, then relaxes
`case.model` from `case.pos_built` at `plain_maxiter`. It is the only route. `ContactTerm` and
`ChiralityTerm` are not attached to the solved model (`CapsuleContact` is the only steric term
in it). `fold_plain_observed` adds an observer for progress and cancel; assembly is
construction and is not observable, and a cancelled fold carries no result.

**Idempotence.** Several blocks append edges, so each is guarded by a flag in
`ElasticModel::built` / the caller-owned `AssemblyState` (an explicit parameter, so a caller
cannot re-assemble onto a fresh record and double-restrain). The `k_stack_scale` rescale
guards on the recorded scale, not on edge counts, and errors only if the model has neither
scaled nor unscaled truss edges (the selector is wrong). `kl_formed_rest` is idempotent by
construction (its rest comes from a pose derived from built coordinates); a capped pose is
not the formed geometry, so callers check `PoseReport::converged`.

**Ordering constraints.**

1. Seam braces before both rescales: `add_seam_braces` defaults `k_brace` to the maximum
   existing stiffness (`K_STACK`), and the `k_stack_scale` selector matches that value, so
   braces end at `K_STACK * k_stack_scale` with the truss. Afterwards they would be
   `1/k_stack_scale` off (4x too soft at the adopted 4.0).
2. Bulge rungs at unscaled `K_STACK` (a base pair, and visible to the selector).
3. `kl_half_rigid` before any force-capped term creates `max_dev`.
4. `k_diagonal_bend`'s selector matches both build-time values (`K_DIAGONAL_BEND_SOFT` is
   the builder's default; a selector keyed only on the unsoftened value no-ops). Both
   rescales modify edges already at the build-time value, so the change reaches the model
   the caller holds.
5. `kl_formed_rest` after every term that adds loop-to-stem welds (fixture, half-rigid, stem
   braces), and at top level. `kl_bend_balance` likewise at top level: a flag nested inside
   another flag's block reads as on while its term is never built.
6. `kl_diag_scale` last in the KL work (see [physics.md](physics.md)).

**Other conventions.** `seam_segments` rebuilds segments at `SEAM_SEGMENT_MIN_BP` for the
seam-brace finder. `unformed_kl_pairs` (not closed at the built geometry) and
`open_kl_pairs` (as `build_case` judged openness) are different predicates; built-rest terms
exclude the former, since welding a step at a splayed loop's built length keeps a hinged clasp
from closing. The register term needs `reference_kl`/`reference_pos` when the design has no
formed loop (under the coarse family), or it is empty and loops close on distance at the wrong
orientation. The pose term anchors on half A at the ideal spacing, because the register
term's whole-unit fit absorbs a wrong relative pose into its own rigid dof. `kl_coaxial`
measures its rest angle from the design's formed loops (skipped if there are none);
`crossover_natural` is not zero at the built geometry by design. Kissing-loop pseudo-segments
for the capsule term are grouped by coaxial chain, and groups are derived from an ungrouped
build of the same capsule list.

---

## Energy terms (`rnatwine-core/src/solve/`)

### `axisbend.rs`: axis-bend harmonic

A two-sided harmonic on per-step helix-axis curvature, `0.5 k (kappa - kappa_built)^2` per
window, on `solve::curvature`'s observable and gradient chain. `axis_bend`, on by default,
adopted as a pair with `crossover_uncapped`, refused together with `curvature_wall`.

- **Why a second energy on one observable.** The wall prices excursions above a ceiling,
  not bending, and cannot tell a smooth arc from a kink of the same mean rate. The coarse
  helices were measured 4x too floppy and deforming locally (a uniform rigid-frame arc costs
  ~8x more than the relaxed path on the same stack): per-step shear and telescoping is the
  cheap mode. A two-sided quadratic about the built curvature prices both.
- **Rest at built.** pyFuRNAce draws straight helices, so on a straight stack built and zero
  coincide (built reads 1.3e-3 deg/step; the energy there is 0.0). Where they differ the
  design drew a bend, and resting at zero would fight the input (the twist term makes the same
  choice).
- **Read at `per_step`, never `coherent`.** Rod energy is `sum_steps 0.5 (EI/h) kappa^2`; the
  coherent reduction overlaps six steps per reading, so summing it counts each step ~6 times,
  and it low-passes away the local kinks the term targets. `curvature_scale` governs the wall
  only. The taper at register reversals and the stack cut are properties of the observable
  (see `curvature.rs`).

**Calibration: `AXIS_BEND_LP_NM` (38.9 nm), the persistence length the term adds.** Measured
by constrained relaxation through `ElasticModel::energy_gradient`: hold the end-to-end bend
of a straight 44-bp stack, relax everything else, read `Lp_eff` from `E = kT Lp theta^2 /
(2 L)`. The axis is recovered as `fit_segment` does (a midpoint-SVD window reads 24 deg of bend
on a straight stack at 3 bp). The relaxation is seeded from a uniform isometric arc at the
target bend: the end-to-end bend is unsigned and not differentiable at zero, and started
straight the same measurement lands 2.4x above the constrained minimum. At the adopted
`k_stack_scale`:

| axis_bend | +5 deg | +15 deg |
|---|---|---|
| off, k_stack_scale 0.25 | 14.38 nm | 14.36 nm |
| on, 44.9 (first derivation), 0.25 | 67.01 nm | 67.77 nm |
| on, 38.9, 0.25 (through P8d) | 60.36 nm | 60.31 nm |
| off, k_stack_scale 4.0 (P8f) | 27.41 nm | 27.80 nm |
| on, 38.9, 4.0 (P8f) | 73.38 nm | 73.41 nm |

Since P8f the test checks the measured dsRNA range, not a single target: Lipfert et al. 2014
(57 +/- 2 nm), Abels et al. 2005 (63.8 +/- 0.7 nm), Kebbekus et al. 1995 (72 +/- 7 nm), so
55-79 nm. axis_bend attaches only where a stack is drawn as a regular screw (6HB-C, 5HT); a
helix the term does not attach to (the drawn ROAD stems) bends at the truss's 27.4 nm.

The derivation `60 - Lp_truss` over-delivers by ~12% because the contributions do not add:
the term suppresses the cheap local mode, so the truss delivers more under it. The shipped
value is 15% below the derived one, and the measured total is asserted at both amplitudes
(`the_axis_bend_term_delivers_the_dsrna_persistence_length`, 20%). Raising the truss instead
does not reach 60 nm: `k_stack_scale` does not scale `K_BACKBONE`, which becomes limiting (4x
the truss buys ~1.8x the bending stiffness).

**Continuation.** `AXIS_BEND_RAMP_STAGES` (1e-3, 1e-2, 1e-1, each capped at
`AXIS_BEND_RAMP_STAGE_MAXITER`), then `K_AXIS_BEND` restored by copy for the reported final
relax; the `axis bend ramp` lines print each stage's iterations and termination. The gradient
ratio is re-measured against the built geometry under full stiffness. The stages matter only
for a structure that has to travel: where loops close in place they cost a few thousand
iterations and move energy by about 1%; where loops must move they can turn a stall into a
minimum. A stage stopping at its cap is normal.

### `bendbalance.rs`: bend imbalance across a rigid kissing loop

Restrains only the difference between the two flanking stems' angles to the through-motif
chord, leaving total bend free (a curving layout is not fought). The signal is
`s = u1·c + u2·c`, `u1`, `u2` the stems' directions at the seam and `c` the chord between the
terminal pairs; `u2` points outward the other way, so a symmetric bend gives `s = 0`. A stem's
direction uses `NSTEP` (4) steps inward; a shorter stem is omitted, not guessed. Sites are
built for closing loops only (`closing_loops`): an open loop's chord is the gap to its
partner, and balancing the stems on it swings them toward each other. A degenerate
site reports `NaN` from `imbalances`, not zero. Each of the three vectors conditions the signal:
a smoothstep taper on each length (0 at `BEND_BALANCE_COND_LO_NM` = 0.05 nm, 1 at
`BEND_BALANCE_COND_HI_NM` = 0.20 nm, twist's thresholds) fades the site toward its worst case,
`e_max = k (2 + |target|)^2 / 2` (the signal spans `[-2, 2]`), so a collapsed stem direction
or chord is a barrier, never an escape (until 2026-10-17 a vector under 1e-9 nm cost nothing). Each midpoint receives half the vector
derivative. `K_BEND_BALANCE` is in [physics.md](physics.md). The long bond at the KL-stem seam
comes from `kl_release_flank` plus the linker rest (`solve::kllinker`), not from this term.

### `capsule.rs`: capsule steric exclusion

Volumetric exclusion between helices as chains of capsules (cylinders with hemispherical
caps) along each smoothed helix centerline, energy `0.5 k (R - d)^2` in the segment-segment
distance, monotone in separation. It is the only steric term in the solved energy (point
repulsion is non-monotone and can reach zero cost when helices interpenetrate).
`uncovered_runs` finds backbone no helix capsule covers (unpaired runs, and segments shorter
than `min_bp`, which have no reliable centerline but occupy space), each run within one strand
(`CapsuleData::strand_starts`): read by index alone, the free 3' end of one molecule and the
free 5' end of the next made one run, and an assembly carried a 0.3 nm capsule from each copy's
3' end to the next copy's 5' end (10-18 nm across one three-copy ring, 829 eligible pairs) but none
from the last copy back to the first;
`segments_with_closable_loops` gives a kissing loop that closes (`closing_loops`, via
`pipeline::capsule_segments`) a pseudo-segment so a travelling clasp carries volume; `add_strand_capsules` covers the rest at the single-strand radius (nodes are
nucleotide positions; a single nucleotide gets a zero-length capsule; each run its own
synthetic helix index).

- `smoothing_matrix` is a centered moving average (window forced odd) with edge clamping, a
  clamped index hit twice getting twice the weight; this keeps the centerline from bending
  outward at the ends.
- **Eligibility** (`eligible_pairs`, the one rule every rebuild uses): different helix, no
  shared nucleotides, more than `MIN_NT_SEPARATION` apart along the backbone (nucleotides on
  different strands are never near along it). A rebuild that
  checks helix identity only pairs each strand capsule with the helix it is attached to and
  leaves the energy stuck against an unresolvable torque. `groups` also drops pairs within one
  coaxial chain; a capsule with an empty group is kept against everything.
- **Along a chain (`capsule_chain_local`, adopted 2026-09-29).** The helix and group
  exemptions keep a stack from repelling itself at its own seams, but held along a whole chain
  they let a chain fold back through itself: at a one-pair step whose drawn kink cuts the
  bending windows (the register cuts), nothing else held the angle, and a closed tile folded
  one hairpin through the next. `chain_reach` walks `CHAIN_OVERLAP_STEPS` = 7 stacking steps
  out from each capsule (a covalent link is a step, a pair one place; seven A-form rises
  make one helix diameter), and two capsules of one helix or chain are exempt only when one
  lies within the other's reach. Strand and motif capsules take the same reach (since
  2026-10-19; before, they kept the whole exemption, so an unpaired run on one coaxial chain
  never repelled that chain beyond the window: the RA-sd_L1 rings of 2 to 8 copies, hard clashes 4/3/4/0/6/0/0 before and
  0/0/0/0/6/0/0 after, at unchanged energies). On a
  straight helix the new pairs sit beyond contact and carry no energy; a pair already closer
  as drawn is floored at its drawn separation, like every other pair. The report's `capsule
  chains` line counts the pairs added. Legacy set: off.
- **Between the copies of an assembly, from the joins only.** The term is one function of the
  coordinates whatever the copies' placement. Within a copy, floors and coaxial chains are read
  from that copy's own geometry, which a rigid placement does not change: two placements of
  one ring agree in every term within 1e-12 relative, not to the bit
  (`the_same_coordinates_score_the_same_in_every_term_whatever_the_placement`).
  Coaxial chains are walked, and loops bridged, inside each copy only
  (`coaxstack::coax_chains_in_units`): two consecutive indices in different copies are no stack,
  and no chain runs from copy to copy, so no group exempts one copy's capsules from another's.
  Between copies the declared joins decide: every join seats its own motif. A pair the join
  defines is floored at its separation on the join's seat less `FLOOR_MARGIN_NM`
  (`assembly::JoinPlan::seat_nm`: the one copy's rows moved to where the join's motif seats
  them on the other's; a bKL join is placed and seated on the bKL motif, `bkl_motif`, as the
  build cages it): two capsules, each of one copy, that hold the two sides of one join
  (`JoinHalves::owns`: its halves, `JOIN_CONTACT_FLANK_NT` flanks, nick partners and its motif
  footprint), a helix capsule by any nucleotide of a side and a free-strand or motif capsule by
  a nucleotide of the join's motif footprint, and a pair with a joined loop's interface capsule (one
  covering two copies a join connects), read on the seat of the join that capsule belongs to:
  the one whose two halves it holds (`JoinHalves::owns` on a nucleotide of each copy), else the
  first join between its copies. A pair more than one join holds takes the larger of their
  seated separations, whatever order the joins are listed in
  (`bkl_joins_floor_their_contacts_alike_in_either_order`). The motif footprint
  (`RelaxationCase::motif_footprint`, per caged loop under the motif template; none for an
  A-form or duplex-register join) is every nucleotide the motif in force has a site for: the
  loop, the abutting helices' terminal pairs and the flanks (a bKL's B, C5, C3 and `fI_5a`,
  `fI_5b`, `fI_3`, `fJ_3`; a six-pair KL's stems I and J and its flanks; KL120 and aKL as their
  entries carry). On the seat the footprint stands on the motif's own geometry: the motif's
  sites, fitted on the seated loop, replace the drawn ones, and each abutting helix (its stacked
  run of design pairs) follows its terminal pairs' sites rigidly. So the floor of a contact the
  motif holds is the motif's separation, not the drawn tile's: on the drawn seat of the
  CZB12b11 cage the hairpin's 5' linker sat 1.70 / 1.76 nm from the partner copy's C5 stem,
  past the 1.30 nm full distance, while the motif holds it 0.45 / 0.75 nm from the C5 axis
  (`a_bkl_motifs_own_geometry_scores_zero_capsule_at_its_seat`). A free-strand capsule over a
  flank the motif does not place (a duplex-register or A-form join's, which has no footprint
  beyond its halves) keeps the full distance: its seat is the drawn tile's, and floored there
  the TO1-2 antiprism's sticky-end termini of the two squares closed to 0.20-0.44 nm (10 and 11
  hard clashes from the hs and hier starts, against 1 and 0). Before 2026-10-23 only two
  helix capsules held a join's sides, a free-strand capsule over a join's flank took the full
  distance, a bKL join was placed on the six-pair KL entry, and a pair took the first join
  listed; once the coaxial chains were read per copy (above) the motif's own contacts were
  priced in full (relaxed capsule 1,572.7 pN nm on the CZB12b11 cage, 7,542.6 on the LZB13
  chain of 23; 0.94 and 3.6 now). Read on the first join between the
  copies whatever the capsule (before 2026-10-23), a mutual clasp's two interfaces were floored
  on one join's seat, the C2 images apart, and the type-2 dimer's symmetric solve stalled on the
  antisymmetric remainder
  (`an_interface_capsule_is_floored_at_its_own_joins_seat_in_whatever_order_the_joins_come`).
  Every other pair between copies takes its full contact distance, as a floor read from any
  arrangement of two copies would make their overlap free (`CapsuleContact::between_copies`,
  the report's `capsule floors` line).

**Caged-motif envelopes (`motif_capsule`, off).** A caged motif is not a helix, so it is
covered only by free-strand capsules, which inherit the coaxial chain of the helix they
emerge from; a shared chain drops the pair, so the motif cannot exclude the helices it is
attached to (where measured, 27 of 41 caged nucleotides had only a free-strand capsule and 47
motif-to-helix pairs were dropped, including the closest contact). `motif_capsule` gives each
caged motif its own chain in its own group, excluding against everything but itself (the cage
already declares its internal distances), with coverage unchanged. The radius is not chosen:
`motif_radius_nm` is half the closest approach between two non-adjacent declared sites, the
largest radius free of self-overlap (0.2341 nm where measured, below the 0.30 nm free-strand
radius, so the new force is all from the grouping). It ships off: at the relaxed geometry that
reads zero hard clashes the envelope prices 2108 pN*nm, but with no stiffness continuation the
solve cannot relieve it from the built geometry: the final relax went from 246 iterations at a
2.87e-5 gradient ratio to 64 at 3.56e-4, and with `motif_boundary_brace` also on to 4 at
1.24e-2. A `k_rep` continuation like the cage and axis-bend ramps would change the decision.

**Capsule geometry and gradient.**

- `seg_seg` returns `(distance, s, t, delta)`, `delta` pointing from segment 1 to 2, by
  Ericson's three-step clamp (solve `s`, clamp; recompute `t`, clamp; recompute `s`, clamp).
  The order decides which endpoint wins on a degenerate configuration, and so the gradient;
  a zero-length segment is treated as a point.
- `accumulate`: by the envelope theorem only the explicit dependence through the four
  endpoints contributes (no `ds/dx` term); the node gradient maps back to nucleotides by
  `W^T`. A midpoint distance bound prefilters pairs exactly, changing speed, not result.
- `build_capsules`: each node is a smoothed pair midpoint (`C = smoothing @ Mid`, composed
  sparsely; `WRow` rows stay sparse); capsules join consecutive sampled nodes; stacks shorter
  than `min_bp` are skipped. Per-pair rest distance is `2r` floored at the built separation, so
  a design's own tighter packing is penalised only if it closes further.
- `segments_with_closable_loops` adds one pseudo-segment per closing kissing loop (loop
  nucleotides are unpaired and absent from `segments` at any threshold; a loop left open has
  no pair helix, and its halves may be far apart); a 6-bp loop needs `min_bp <= 6`,
  the default. Its pairs are already rungs 0..n-1, consecutive steps as a segment assumes.
  Joins between copies whose pairs continue one helix (a duplex written as adjacent half-site
  joins) take one pseudo-segment, and their floors between copies are read as one join's
  (`pipeline::capsule_loop_pairs`, `capsule_join_halves`), so the duplex is covered as when it is
  written as one join; below `min_bp` each half alone would get none, and its nucleotides strand
  capsules with no join floor.
- `capsule_groups`: two helices stacked end to end in one coaxial chain must share a group or
  they repel at the junction. A strand capsule inherits its parent chain (nearest covalently
  adjacent helix on its own strand, searched out to `STRAND_PARENT_WINDOW` = 12 nt, widening one
  nucleotide at a time and stopping at the first distance that finds any segment, so a linker between two
  helices can inherit both). A segment in no chain is its own group.
- Constants: `HELIX_RADIUS_NM` = 1.00 nm, the geometric A-form half-width (not tuned to packing
  distances, which include a ribose-zipper attraction the model lacks); `BP_PER_CAPSULE` = 4;
  `TURN_BP` = 11 (one turn cancels the midpoint spiral); `NT_PER_STRAND_CAPSULE` = 2 (one
  backbone step, so a flexible strand's capsule does not cut corners); `K_CYL` = 6000 pN/nm,
  matched to `K_REP_DEFAULT` so a volume overlap and a point clash are priced comparably;
  `MIN_NT_SEPARATION` = 6 (coaxial neighbors along the strand touch end to end).
- Monotonicity is tested: point repulsion costs 78.8 kT at 1.8 nm and 0.0 at 1.2 nm between two
  interdigitating duplexes; this term is closer-is-costlier throughout. For the
  finite-difference regimes see [numerics.md](numerics.md).

### `chirality.rs`: kissing-loop handedness

A harmonic restraint on the signed tetrahedron volume of each base-pair step of a loop
(`step_quads`: row `k` is `[i_k, j_k, i_{k+1}, j_{k+1}]`). A reflected step has the same bond
lengths and angles and the opposite volume sign, so a distance-and-angle network cannot tell
them apart. **It is attached to the bendable model only, never summed into the solved
energy.**

- "Closed" is decided by geometry: `for_loops` takes an explicit `is_open` predicate (pass
  geometry openness, the maximum rung gap). The term covers every loop, open or closed, with
  `v_ref` from a formed loop (the named `reference`, else the first geometrically closed loop),
  which is how an open loop is pulled toward the right handedness. Loop and reference are
  truncated to the shorter length.
- The sign check is an error: if more than half the built steps sit at the opposite sign to
  the reference, construction fails; the reference came from the wrong loop.
- `kl` must be the antiparallel list; a parallel one flips every sign and stays
  self-consistent, so it fails silently.
- `signed_volumes` is the scalar triple product `u . (v x w)`, six times the volume;
  `K_CHIRALITY` (550 pN/nm^5) is calibrated against that scaled value, so do not "correct" the
  factor. The cost scales as `V^2`: re-run `flip_energy` before reusing the constant on other
  geometry. The gradient is exact (`dV/db = v x w`, `dV/dc = w x u`, `dV/dd = u x v`, `dV/da`
  minus their sum).

### `coaxstack.rs`: coaxial chains

- `coax_links` returns `(seg_i, seg_j)` for helices stacked end to end along the strand. A walk
  may pass `MAX_UNPAIRED_GAP` (3) unpaired nucleotides (a stem-to-KL junction carries 2; a
  hairpin turn returns to the same segment and is rejected on that basis). An unpaired run
  between two helices is a motif junction (walked through) if adjacent to a loop's declared
  range, else a hinge (breaks the chain): both are 2 nt (`HINGE_KL_ADJACENT_NT`), so adjacency
  must decide. `drop_branches` removes a bKL's projecting branch from a segment that would sit
  at degree 3, iterating because the other end of the dropped branch can remain over degree 2.
- `kl_bridges` adds clasp loops that bridge two otherwise separate runs as chain links (a
  bridge test: a loop already inside a run would close a triangle). `coax_chains` returns
  chains largest first plus unstacked segments. `unformed_bridges` lists links from a clasp open
  at build: a built-rest term across one holds the clasp open.

### `contact.rs`: point repulsion (not in the solved energy)

`ContactTerm` does **not** implement `Term`: it cannot be attached to the solved
`ElasticModel`. (The `contact` slot of `OptionalTerms` holds the steric rule,
`steric::StericTerm`, not this term; see `elastic.rs` below.) It remains usable through
`ContactTerm::energy_gradient` for diagnostics. The inline `contact_gap` / `k_rep` path inside
`ElasticModel::energy_gradient` is a separate mechanism, dormant when `contact_gap = None`.

- Forms: `Mode::Quadratic` `0.5 k (gap - d)^2` (bounded: overlap is expensive, never
  infeasible) and `Mode::Softcore` `eps ((sigma/d)^n - 1)` with `n = 2` (a higher power gives
  forces steep enough near the floor to abort the line search), extrapolated linearly below
  `D_FLOOR_NM`.
- Designed contacts: `designed_contacts` excludes pairs in `[floor_nm, tol_nm]` at build (never
  below `DESIGNED_FLOOR_NM`); `designed_onsets` instead gives each its own built separation as
  a floor (zero at the designed separation, rising only if squeezed tighter), applied on every
  return path. `for_model` in `DesignedMode::Floor` floors only pairs not already structurally
  excluded (bonded, paired, duplex neighbourhood). The floor is always quadratic.
- Exactly coincident nucleotides are nudged onto a definite axis, not dropped (a divergent
  potential would otherwise score superposition as free). The gradient is `dE/dx`, not the
  force. The neighbor cache is a pure optimisation (`verify_cache`).
- Scale: at `k = 50` a total overlap costs 4.41 pN*nm (1.03 kT), less than the 4.4 kT of a
  5 deg/bp bend of an 11-bp stack, so a quadratic contact at that stiffness makes clashing the
  rational choice. Constants are in [physics.md](physics.md).

### `crossover.rs`: crossover angle restraint

A saturating three-point angle restraint at every crossover, pulling each toward the natural
bend a free crossover prefers.

**The one term not zero at the built geometry.** Every other adopted term rests at the input
geometry. An origami forces its crossovers parallel, so the folded state is strained, and
representing that stored tension is the point; resting this term at the built angle would
delete the only term that knows the input is strained.

**Two instances, one type.** `CrossoverAngle` is the **crossover** term over junctions
`find_junctions` classifies `crossover`, band on; and the **kl_coax** term
(`kl_coaxial_term`) over `stemA | KL | stemB` triples, no band, rest measured from the design's
formed loops.

- **Rejection** (`find_crossover_angles` returns accepted and rejected). The three-point angle
  `far_a - junction - far_b` of a real crossover is near 180 deg. A built bend beyond
  `MAX_BUILT_BEND_DEG` (75, generous) means the two centroid arms point the same way and the
  angle opens on the other side of the junction; restraining it would restrain something else,
  so it is rejected, not clamped. Centroids use `N_REF_BP` (6) pairs at each end (averaging the
  midpoint spiral while leaving a lever arm on a 13-bp stem); stacks under `MIN_STACK_BP` (8)
  are skipped. The measured angle is between centroid arms, so it is not `180 - bend`.
- **Saturation.** `rest` is the angle in radians (`pi - rest_bend`: a 24.1 deg bend is a
  155.9 deg angle). `E = cap (1 - exp(-x))`, `x = 0.5 k d^2 / cap`: harmonic for small `d`,
  saturating at `cap`, a stacking free energy (3.4 kcal/mol), what a crossover can give up. The
  gradient inherits `exp(-x)`, so a saturated crossover exerts almost no force.
- **A collapsed arm is a barrier** (`CrossoverAngle::accumulate`, since 2026-10-17). Where an
  arm - the step from the junction's centroid to a far centroid - vanishes, the angle takes
  every value within a vanishing displacement and reverses across it; the record was skipped
  below 1e-9 nm (energy 0), and a 24-tile tube's relax had parked an arm there, its energy 0 at
  the point and 25,060 pN*nm 1e-6 nm away. Each record is now `E = W E(theta) + (1 - W) e_max`:
  `W` the product of smoothstep (C1) tapers on the two arm lengths, 0 at and below
  `XO_ARM_COND_LO_NM` = 0.05 nm and 1 at and above `XO_ARM_COND_HI_NM` = 0.20 nm (twist's
  thresholds), and `e_max` the record's energy at the angle farthest from its rest or band
  (`CrossoverAngle::e_max`), so a degenerate reading is a barrier, never an escape. Both
  instances (crossover and the centroid kl_coax) carry it; at `W = 1` the record is untapered
  bit for bit.
- **The kl_coax axis form** (`KlAxisTerm`, `kl_coax_axis`, adopted) reads each stem's axis as
  the sum of the cross products of consecutive rung differences (`stem_axis`). Where they cancel
  or vanish (an untwisted stem) the axis is not determined; the record was skipped below
  1e-12 nm^2. Each stem axis is now conditioned on its mean cross product in A-form units, the
  curvature windows' quantity, with their thresholds (`AXIS_COND_LO` / `AXIS_COND_HI`, one and
  five thermal twist fluctuations), and the record fades toward its worst case at the angle
  farthest from its rest (`KlAxisTerm::e_max`).
- **The cap is optional per instance.** `crossover_uncapped` (on, adopted with `axis_bend`)
  selects the pure quadratic for the crossover instance only: `build_solve_model` passes
  `Some(KL_COAX_CAP_KCAL)` (3.4) at the `kl_coaxial_term` site and reads the flag only at the
  `CrossoverAngle::new` site. Past the cap the angle has no restoring torque while the
  crossover distance edge stays an uncapped quadratic, so the model cannot twist a crossover in
  preference to straining it. On a 74-degree fixture the capped instance reads E 22.47 pN*nm,
  `|g|_inf` 1.17, the uncapped E 71.27, `|g|_inf` 23.97.
- **Flat-bottom band** (`band`, in bend radians; zero energy and gradient inside). Measured
  worse than a single angle on the one criterion tied to experiment: over 17 designs and 94
  crossovers scored against the experimental band 9.2-26.7 deg, a single angle at 24.1 deg
  (k = 409) hit 64/94 while the band (k = 1235) hit 39/94. The band only pushes crossovers to
  the nearest edge, and with the cap far-outside crossovers feel almost nothing. Its premise
  (84% of angle variance is between sites) stands, but acting on it needs per-crossover rests.
  The adopted path runs with the band on (`crossover_band`), which is the reproduced behavior.
  `NATURAL_BEND_LO_DEG` (8.2) and the upper edge are the 10th-90th percentile bend over
  sheet/bundle RNA crossovers, excluding PX-type crossovers (a different, non-parallel
  motif).
- **KL coaxial triples** (`kl_coaxial_records`). A formed loop plus both flanking helices is
  one unit: phase must match at the interface and any offset is averaged by over- and
  under-twisting, not by kinking at the bulge. The rest is the median built angle over the
  design's formed loops (a nominal 180 would fight the export's own alignment); with no formed
  loop the term is `None`. Anchoring is per nucleotide, not pair midpoint: an open loop's
  midpoint lies in empty space and a midpoint search would skip exactly the loop that needs to
  close. The stem run walks `n_stem` pairs from the bulge nucleotide on its own strand (-1 then
  +1, first with at least 3 steps) and stops at the strand's end: the next index is another
  strand's nucleotide, often another stem's.
- **Which loops** (`kl_coax_restrains`, `pipeline::kl_coax_specs`). Every loop carrying its
  closing restraints, the 180KL, 120KL and bKL loops the rest was fitted on, except an alpha
  kissing loop (four pairs: its arms kiss side by side on their host helices with no coaxial
  stack) and an assembly join on the plain duplex register (`AssemblyPlan::unstacked_loops`: a
  sticky end under `assembly_join_duplex`, or an inverted cap), whose stems continue as one
  duplex. A loop declared on the A-form family (`CageCoverage::aform`) is left out as well: the
  term's rest was fitted on deposits, and that family describes no stem. Restraining an alpha
  loop or a duplex join at the KL rest left one record saturated at the cap per interface,
  `3.4 x 6.9477 x kl_coaxial_scale` = 141.7 pN*nm that no relax removes. The design-coaxial seam
  stacking leaves exactly these loops' stem runs to the term.
- **Numerics.** The cosine is clamped to `+/-(1 - 1e-12)`, not `+/-1`, keeping the `1/sin`
  gradient factor finite; so an exactly collinear fixture reads a nonzero energy
  (1.2349718267623545e-9, from the clamp and the cancellation in `1 - exp(-x)`), which the test
  asserts as the term's output rather than a closed form. Each centroid's force is spread evenly
  over its nucleotides. Gradient checks use an off-collinear fixture (at collinear the angle is a
  cusp).

### `curl.rs`: helix roll

Curl restrains a helix's roll about its own axis (where on the circumference a crossover
leaves) harmonically at the built azimuth, so designed curvature is free; propeller stays
comparatively free (`propeller_scale` well below curl's).

**The gradient is the energy's own** (`CurlTerm::accumulate_analytic`, since 2026-10-17). Each
record's axis is refitted per evaluation and differentiated through its fit: the azimuth is a
rotation about the axis, and the axis is the null right singular vector `v3` of the midpoint
second differences `E`, whose first-order change is `dv3 = sum_k v_k (v_k^T dM v3) / (l3 - l_k)`
for `M = E^T E` and its eigenvalues `l`; the derivative is carried from the second differences
to the midpoints and so to every nucleotide of stack A. It diverges as `l2` meets `l3`, which
the gap taper below prevents (the record reaches its worst case before), and the conditioning
weight's own derivative completes it. Checked against central differences of `CurlTerm::energy` below 1e-6
of the gradient norm, inside the tapers too. A record the closed form cannot fit (a mean-step or
boxcar fallback, degenerate stacks only) is central-differenced.

*Why it changed.* Until 2026-10-17 the gradient froze each record's axis per call and
central-differenced only the four flanking nucleotides (batched per slot and coordinate, a
nucleotide in two records' same slot accumulating twice), as the Python did: the exact
derivative of the frozen-axis energy (`e_batch`) and only an approximation of
`CurlTerm::energy`. This document said it must not be "fixed", since an axis-tracking gradient
descends another path and changes every result. The gradient check
(`SPEC_gradient_defects_2026-10-17`, defect b) found it the one term whose gradient disagreed
with its energy at every relaxed or displaced geometry of every design with curl, and the solve
cannot reach the gradient stop where that disagreement is what is left; C.G. chose to fix it in
batch 4 (2026-10-17), for every flag set: one consistent gradient serves the adopted and the
legacy set alike (the legacy references were refreshed with it). The frozen path is kept,
unchanged, as the opt-in setting `curl_frozen_axis` (off in every shipped set), for comparison
with the Python and for the frozen-axis tests (`h = 1e-5` there: the energy is a wrapped
arctangent, and at 1e-6 cancellation outweighs the truncation saved). `curl_polish` continues a
stalled final relax with the exact central difference (`accumulate_consistent`) under
`curl_frozen_axis` only; otherwise it has nothing to switch.

- `K_CURL` = 1400 pN*nm/rad^2, calibrated from base stacking, substantially stiffer than
  `K_PROPELLER`. Do not raise it without checking a kissing loop can still close.
- `exact_axis`: for an ideal helix midpoint steps share one axial component and differ by a
  rotation about the axis, so every second difference lies in the perpendicular plane and the
  axis is their null direction (smallest singular vector over all of them), exact from four
  midpoints (`MIN_EXACT_MIDPOINTS`). A straight run falls back to the mean step. On deformed
  structures it needs >= 8 midpoints to stay within ~2 deg, hence `MIN_AXIS_BP` = 8 on both
  flanking stacks; other modules' floors are separate.
- **Where a reading is not determined the record is priced at its worst case**
  (`CurlTerm::priced`): `E = W e + (1 - W) e_max`, the harmonic energy `e` faded by the
  record's conditioning `W` toward `e_max = k pi^2 / 2` (times the record's weight), its energy
  at a half-turn, so a degenerate reading is a barrier, never an escape. `W` is the product of
  three C1 smoothstep weights. The axis's (`exact_axis_weighted`): the null direction carries no
  sign; the mean step gives it one, and within `CURL_SIGN_COND_LO` = 0.1 of perpendicular to
  the mean step (`|cos|`) that sign, and the azimuth's with it, flips; where the two smallest
  singular values cross the null direction swaps with the other, and the axis turns through
  ~90 deg in one step. Tapers on `|cos|` (0 at `CURL_SIGN_COND_LO`, 1 at `CURL_SIGN_COND_HI` =
  0.5) and on the relative gap `1 - sigma_3/sigma_2` (0 at `CURL_GAP_COND_LO` = 0.03, 1 at
  `CURL_GAP_COND_HI` = 0.15); each was an energy jump the gradient check found on a 24-tile tube.
  The azimuth's (`facing_weight`): where the facing step between the two pairs' midpoints, or
  the flanking rung on A, has no length perpendicular to the axis the azimuth takes every value
  within a vanishing displacement; a taper on each perpendicular length (0 at
  `CURL_FACING_COND_LO_NM` = 0.05 nm, 1 at `CURL_FACING_COND_HI_NM` = 0.20 nm, twist's rung
  thresholds). An exact-gradient relax of the legacy Nanopore_8H_bKL fixture had collapsed one
  record's facing step from 1.23 nm (built) to 4.9e-7 nm, where its energy rose from 2.5e-13 to
  2,576 pN*nm within 1e-5 nm. At their built and relaxed geometries every record of the
  dev-test fixtures and the references, and of the regression set outside three 24-copy chains
  and the 24-tile tube, reads `|cos|` >= 0.83 and gap >= 0.27, and every record facing >= 0.26 nm
  and rung >= 0.41 nm; every record of the deposits 7PTL/7PTK/7PTQ/7PTS reads 0.88, 0.53, 0.90 nm
  and 0.98 nm. None of those is tapered (weight 1 is the untapered record bit for bit); below
  the axis tapers' tops read only records of the three chains and the tube.
- `azimuth` projects both vectors perpendicular to the axis: a pure roll, unaffected by
  propeller or axial sliding. `curl_pairs` stores `axis_nt` so the gradient knows every
  coordinate the observable depends on.
- `wrap180` uses `rem_euclid` (Rust's `%` follows the dividend's sign and would put negative
  deviations 360 deg out).

### `curvature.rs`: axis curvature

**The observable** (`curvature`): how far the duplex axis turns across one base-pair step,
from the coarse sites alone. Three constructions stack:

1. **Rung differences.** A pair offers only its rung `r_k`, inclined ~19 deg to the axis, so
   consecutive rung cross products precess (a constant 6.8 deg/step on a straight duplex). The
   inclination is the same for every pair of a straight helix and cancels in
   `g_k = r_{k+1} - r_k`, which is purely transverse whatever the twist.
2. **Window axis.** Two consecutive rung differences are transverse and differ in azimuth by
   the twist, so `a_k = normalise(g_k x g_{k+1})` is the axis exactly, for any twist profile:
   the observable is blind to twist by construction (an arbitrary per-step twist reads zero
   curvature to 1e-3 deg/step).
3. **Harmonic comb.** Under bending `a_k` errs at twice the helical frequency, swinging a
   single window between 0 and 2x the true curvature with bend phase. Weights `(1, w, 1)` sum
   that harmonic to `w + 2 cos(2 * twist)`, so `AXIS_COMB_W = -2 cos(2 * 32.73 deg)` =
   -0.830657 cancels it. It is guarded against `aform::TWIST_DEG` arithmetically, since a
   drifted weight is invisible on a straight duplex.

The reading is the angle between two combs one step apart, as `2 asin(|u - v| / 2)` (finite
derivative at zero, where an undeformed stack sits). `CURV_WINDOW_BP` = 6 pairs; a reading
belongs to the step between the combs' centers, so the outermost two steps carry none and a
stack under 6 bp is unrestrained. Calibration on the model's own built geometry (35-bp stack,
24 bend-plane phases):

| check | reading |
| --- | --- |
| straight built duplex | 1.3e-3 deg/step |
| ideal A-form, 6/12/20/35 bp | < 1e-4 deg/step |
| uniform bend 0.5 / 1 / 2 / 4 / 8 deg/bp | gain 0.9999 / 0.9990 / 0.9953 / 0.9823 / 0.9427 |
| gain vs stack length, 6-35 bp, 1 deg/bp | 0.9988-0.9995 |
| extra twist up to 10 deg/step | < 1e-3 deg/step |
| one 20 deg kink | confined to the 6 windows covering it |

`CURV_OBS_GAIN` = 0.995 is folded into the stiffness as `1 / gain^2`; it does not depend on
stack length because the window is fixed.

**`curvature_scale`** sets how far apart the two combs sit. `per_step` compares adjacent
combs (high-pass). `coherent` (default for the wall) reads one `CURV_COHERENT_WINDOW_BP` = 11
pair window (one turn at 32.73 deg) and takes the angle between its outermost combs over the 6
steps between their centers: the per-step rotation vectors telescope to that endpoint
difference, so incoherent scatter cancels and a coherent bend does not. Same threshold and
ceiling at both scales. Coherent gives up a little gain at high bend rates for a 3-4x tighter
phase spread and 7.2x rejection of site scatter, and restrains only stacks of 11 bp or more.
`axis_bend` always reads `per_step`.

| check | `per_step` | `coherent` |
| --- | --- | --- |
| straight built stack, 35 bp | max 1.21e-6 deg/step | max 1.42e-7 |
| uniform bend gain, 0.5-8 deg/bp x 24 phases | 0.9382-1.0002 | 0.9418-0.9997 |
| worst phase spread at 8 deg/bp | 0.8441-1.1117 | 0.9195-0.9685 |
| pure retwist, -5 to +10 deg/step | < 1e-3 | < 1e-3 |
| gradient vs central differences | 7.1e-7 | 2.2e-7 harmonic, 8.2e-8 walled |

**The observable is high-pass.** The axis of a two-sites-per-pair step is an ill-conditioned
function of the coordinates. On the straight built 35-bp duplex with independent Gaussian
per-site displacement (`site_roughness_reads_near_zero_at_the_coherent_scale`):

| per-site sigma | median, `per_step` | median, `coherent` |
| --- | --- | --- |
| 0.005 nm | 0.733 deg/step | 0.101 |
| 0.010 nm | 1.460 | 0.203 |
| 0.020 nm | 2.929 | 0.409 |
| 0.050 nm | 7.299 | 1.030 |
| 0.100 nm | 14.346 | 2.114 |
| 0.200 nm | 30.156 | 4.662 |

The gain is linear in scatter, about 147 deg/step per nm at `per_step` and 21 at `coherent`.
So a reading above the ceiling does not by itself mean a coherent bend: compare a stack's sum
of per-window readings with the net angle between its first and last comb (near 1 is a bend;
ratios of 8-19 have been measured on alternating truss residuals). And a deposit cannot be
scored through a site proxy: heavy-atom centroids read 8.4 deg/step and C1' 5.5 on an exported
duplex whose coarse geometry reads 0.0006, and 7PTQ's C1' scatter (rung-length sd 0.016 nm)
has a noise floor of 14.7 deg/step, its whole median.

**Conditioning: the axis reverses where the register untwists.** The angle between `g_t` and
`g_t+1` is the local twist, so the window axis is defined only while the duplex is wound; as
the twist passes zero the cross product reverses and the reading jumps to 180 deg/step (on a
12-bp stack at 8 deg twist per step, moving one site 0.02 nm does it). `AXIS_COND_LO` /
`AXIS_COND_HI` taper each axis estimate's weight to zero before that, on `|g_t x g_t+1|` in
units of `AXIS_CROSS_AFORM_NM2` = 0.166565 nm^2 (A-form reads 1.0), and a window's energy fades
with the product of its weights toward its worst case, `W E + (1 - W) e_max`, `e_max` its
energy at the largest reading its window can give (a half-turn between its end combs over its
baseline; `CurvatureTerm::e_max`, `AxisBendTerm::e_max` the farther of zero and that from its
rest): an untwisted window is a barrier, never an escape (until 2026-10-17 it cost nothing). A
window `window_axes` finds no axis for at all is priced at `e_max` too. The band sits on the thermal twist
fluctuation `sqrt(kT h / C_TORSION)` = 3.0372 deg/step: zero weight at one fluctuation of twist
(conditioning 8.670e-4), full weight at five (0.106557). The smoothstep taper carries its own
gradient (`scatter_weight_gradient`), so energy and gradient agree. At built geometry no
window is tapered on any measured design and the persistence-length calibration is unmoved; a
relaxed structure that scrambles its register tapers windows, which is the term reporting that
it is not holding those stacks.

**Stack boundaries.** `segment_split_declared` leaves seam-merged runs separate for the
curvature term (the twist term keeps its merge). `split_at_register_breaks` cuts every
seam-merged run at any step whose built reading exceeds `CURV_CEILING_DEG`: end-to-end stacking
does not make the pairing register continue, and a window across such a join reads 81-95
deg/step at build, neither a bend to price nor to decline. Cuts are found at `PerStep` and
serve both consumers; a design with no cuts is untouched.

**Threshold and ceiling.** `CURV_THRESHOLD_DEG` = 1.2 deg/step is the thermal scale at the
length that matters for back-mapping: an 11-bp segment is 3.09 nm, `sqrt(L / Lp)` at 60 nm is
13.0 deg over it, 1.18 deg per step coherently. Below it only the harmonic acts.
`CURV_CEILING_DEG` = 3.15 deg/step is inner-fibre compression: bending at curvature `k` scales
axial spacing at radial offset `r` by `(1 - k r)`; the allowance comes from the backbone step
(`COVALENT_STEP_LOWER_NM` 0.40 against `COVALENT_STEP_MEDIAN_NM` 0.51, 21.57%), applied at the
extreme fibre of the atomistic duplex (radial extent 1.102 nm, what
`rnatwine_pdb::place`'s `radial_extent` takes):

    k <= 0.215686 / 1.102 = 0.1957 rad/nm ;  h * k = 0.0550 rad = 3.15 deg

At the coarse backbone radius (0.755 nm) the same allowance gives 4.60 deg/step, and on the
mostly azimuthal backbone edge no bound; the atomistic fibre is the back-mappable criterion.
`place::bend_bound_deg`'s arc-injectivity limit is 7.75-8.25 deg/step at 4-11 bp, so
compression binds first by ~2.5x.

**The wall** (`wall_energy`, C1 at both joins): the harmonic alone up to the threshold; plus
`E_ceil * x^4` (overshoot in ceiling widths) to the ceiling; beyond it `E_ceil` plus a linear
continuation at the quartic's slope there (`4 E_ceil / span` = 5.0e4 pN*nm/rad).
`CURV_WALL_CEIL_PN_NM` = 100 kT is a barrier: at the ceiling the harmonic alone carries 0.32 kT.
The linear tail is what makes the wall searchable: an unbounded quartic reaches 2e9 pN*nm at 95
deg/step, and a line-search trial point landing there ends the run (a fully compliant built
input exited after one iteration at a 0.975 gradient ratio); with the tail the same curvature
costs 8.0e4 pN*nm and the gradient is capped.

**Built-relative onset** (`CurvatureTerm::new`). A window whose built curvature already exceeds
the ceiling has its onset raised to that built value (the design placed it; pricing it put all
of iteration 0's gradient into one step in a measured case). The onset is never lowered.
Exemptions print with the worst offenders and are kept in `AssemblyState::curvature_exempt`; an
exempted window can mark a real malformed region in the input coordinates.

**Continuation.** `CURV_RAMP_STAGES` (1e-3, 1e-2, 1e-1), then the full wall for the reported
relax. Ramping does not rescue an unsearchable wall; it only moves the failure to the last
stage.

**Stiffness.** `K_CURV` and the reason the term exists are in [physics.md](physics.md).

### Why the flag ships off

`curvature_wall` defaults to false. On six of the eight panel designs it does what it was built
for: maximum per-step curvature falls from 12-82 deg/step to 1.39-1.53, no window stays above
the ceiling, every loop stays formed, and four of the six converge. On the two largest panel
designs the coarse model cannot satisfy the ceiling: with the searchable wall, the ramp and the
built-relative onset they still end unconverged (grad ratio 0.57 and 1.55) at ~1e6 pN*nm, with
110 and 63 windows above the ceiling and a per-step maximum of 162 and 151 deg/step (higher than
the 115 and 122 without the term), and their exports get worse (seam defects 74 -> 122 and
85 -> 139, at-bound pieces 11 -> 24 and 12 -> 16, broken joins 19 -> 22 and 4 -> 5). What would
change it: the segmentation would have to stop merging motif stems into plain Watson-Crick runs,
and malformed built regions would have to be fixed upstream. `axis_bend` (adopted) prices the
same observable and is refused together with the wall.

### `elastic.rs`: the elastic model

Vertices, stretch edges, bending triples and the optional terms, with
`ElasticModel::energy_gradient` over them. `pos0` is in whatever unit the model was built in;
`io::elastic_build` builds in nm, which the tuned constants assume.

- **Bending:** `E = 1/2 (k_bend / l_avg) (theta - rest_angle)^2` per triple, `theta` the
  turning angle at the middle vertex. `l_avg` is the Voronoi length from the **rest**
  configuration (zero-length clamped to 1.0), which keeps the analytic gradient exact and a
  uniformly stretched rod's rigidity unchanged. `sin(theta)` is floored via
  `sqrt(max(1 - cos^2, 1e-12))`.
- **Edge deviation cap** (`MaxDev`): beyond `|L - rest| > max_dev` stretch energy is linear, so
  force saturates at `k_edge * max_dev`. It is `Option<f64>` per edge, not infinity, since an
  infinite value in a vectorised select can propagate NaN on an unused branch.
- **Covalent step wall** (`WallBand`, `ElasticModel::wall`; `backbone_wall`, default on).
  Inside `rest + lo <= L <= rest + hi` the edge is the plain harmonic at `K_BACKBONE`; beyond,
  `1/2 k_wall over^2` is added (C1, force growing at `K_BACKBONE + k_wall`), `k_wall` =
  `K_COVALENT_WALL`. The band is a deviation from each edge's own rest: `lo` =
  `COVALENT_STEP_LOWER_NM - COVALENT_STEP_MEDIAN_NM` = -0.11 nm, `hi` =
  `COVALENT_STEP_UPPER_NM - COVALENT_STEP_MEDIAN_NM` = +0.24 nm, so a 0.51 nm step has
  `[0.40, 0.75]` and a retargeted step (bulge and crossover-flank steps at 0.65-0.85 nm,
  degenerate steps at 0.16 nm, motif-rested steps) carries the band around its measured rest.
  Walls are set once in `build_solve_model` from `case.edge_class`; edges appended afterwards
  are unwalled, and an empty wall list leaves the stretch loop bit-identical. Why a wall and
  not a stiffer spring: [physics.md](physics.md). On the adopted path the relaxed backbone
  edges sit inside the band; the wall acts during the solve and on compressed steps. The
  report's `covalent steps` line counts edges outside their band whether or not the wall is on.

**Deposit envelope of covalent steps.** Phosphodiester-linked consecutive-residue steps of PDB
7PTQ chain C (527) and 7PTL chain B (699), heavy-atom nucleotide COM distances, the 36
crossover-class steps (0.79-1.04 nm) excluded:

| population | n | min | p1 | median | p95 | p99 | max |
|---|---|---|---|---|---|---|---|
| helix steps (both paired) | 936 | 0.381 | 0.435 | 0.507 | 0.557 | 0.579 | 0.620 |
| loop / flank / linker steps | 290 | 0.346 | 0.381 | 0.512 | 0.690 | 0.792 | 0.910 |
| all backbone-class steps | 1226 | 0.346 | 0.400 | 0.508 | 0.583 | 0.699 | 0.910 |

The lower limit 0.40 is the pooled 1st percentile; the upper 0.75 sits above the pooled 99th
(0.699; 99.5th 0.742; 6 steps above, all at loops), so no deposited step is walled, including
the 0.701-0.732 nm flank-into-loop step of every 7PTQ kissing loop.

**Absolute step-length reporting** (`analysis::report::step_split`). The count outside the band
is rest-relative and blind to steps drawn long, so the report also carries the absolute
distribution (median/p90/p99/max) at both geometries, split helical/linker, with counts over
each class's deposit envelope (`DEPOSIT_HELICAL_STEP_MAX_NM` 1.016 nm, the longest deposited
paired step; `SS_LINKER_STEP_UPPER_NM` 0.862 nm). A relaxed helical step beyond its envelope is
a duplex step stretched further than any deposited one.

### Single-stranded linker steps

`ElasticModel::set_ss_linker_edges`, `ElasticModel::ss_ceiling`; flag `ss_linker_free`, off
(the one stiffness-hierarchy flag the acceptance panel did not adopt), refused without
`backbone_wall`.

A backbone step whose **both** endpoints are unpaired in the dot-bracket (the `paired`
predicate the ssRNA bend rigidity uses) gets three changes:

1. its stiffness multiplied by `units::SS_LINKER_K_RATIO` (0.568);
2. its harmonic made one-sided above the absolute ceiling `units::SS_LINKER_STEP_UPPER_NM`
   (0.862 nm), so below it the step exerts no force and the drawn rest does not enter;
3. its wall replaced by an absolute lower limit at `COVALENT_STEP_LOWER_NM` (0.40 nm), no
   upper limit (the one-sided harmonic is the upper limit; a second quadratic at
   `K_COVALENT_WALL` would hide the softening).

A step with one unpaired endpoint is the hinge's anchor and keeps the duplex treatment.

**The defect addressed is the rest, not the stiffness.** A linker's rest is its built length
and the wall band moves with it, so a step drawn at 1.02 nm sits at its own rest, priced by
nothing. An absolute ceiling lets the wall see it.

**Why soften rather than remove.** Consecutive intra-strand C1'-C1' distances in the two
deposits, split by pairing, give `k = kT / var`:

| deposit | class | n | median | sd | p99 | max | k (pN/nm) |
|---|---|---|---|---|---|---|---|
| 7PTQ | paired | 453 | 0.5435 | 0.0630 | 0.8807 | 0.9078 | 1079 |
| 7PTQ | unpaired | 90 | 0.5611 | 0.0866 | 0.7904 | 0.8137 | 571 |
| 7PTL | paired | 599 | 0.5425 | 0.0716 | 0.9403 | 1.0156 | 836 |
| 7PTL | unpaired | 120 | 0.5682 | 0.0929 | 0.8619 | 0.8910 | 496 |

A real linker step is about 1.8x softer than a helical one (525 against 925 pooled), not free;
0.568 is the ratio of the pooled variances, and the ceiling is the larger unpaired 99th
percentile. These absolute figures are all well **below** `K_BACKBONE` (2631 pN/nm) for both
classes, and that is not a license to lower it: a coarse backbone edge is a virtual COM
distance that varies because sugar-phosphate torsions rotate, not because anything stretches.
The inextensible constraint is the atomistic O3'-P bond, which the coarse model does not
represent.

### `elastic.rs`: accumulation and the optional terms

**Accumulation.** `energy_gradient_full` returns energy, gradient, and optionally the
per-vertex split and per-term itemisation (computed in the same pass, so the itemisation
reproduces the total exactly). Order: stretch, bend, then `TERM_ORDER` (the 13 optional
slots of `OptionalTerms`), then the inline `contact_gap` repulsion. Float addition is not
associative, so the order is load-bearing; each term gets a zeroed scratch buffer added whole
(see [numerics.md](numerics.md) for the parallel evaluation that preserves this). `attached_mut`
lists the slots explicitly (so the borrow checker sees disjoint borrows), in `TERM_ORDER`. `OptionalTerms` has named `Option` slots rather than an anonymous
list, so "is the twist term on?" is a field; the inline `contact_gap` repulsion is not a slot
(the `contact` slot is the steric rule). An all-zero-stiffness bend
set skips the bend loop (the `1/sin` factor could make a zero gradient NaN). `per_vertex` is not a
partition of the total: only stretch, bending and the point contact are split (each triple's
energy shared equally over its vertices), so object terms are missing from it and the coloring is
truss strain.

The slots and why each is needed:

- `capsule`: volumetric exclusion (a point term is non-monotone for parallel duplexes).
- `crossover`: the natural crossover angle; not zero at build.
- `twist`: required for any torsional stiffness; the stack truss has `n-2` internal zero-energy
  modes for an n-bp stack and over/under-twist is one, so without it the stack re-winds at ~0 kT.
- `kl_register`, `kl_pose`: loop register and half-to-half pose (the register's whole-unit fit
  absorbs a wrong relative pose; the pose term anchors one half).
- `curl`: helix roll at a crossover, the mode that rolls a sheet or kinks a loop out of plane.
- `kl_coax`: holds `stemA | KL | stemB` collinear.
- `propeller`: prices relative rotation of two stacks joined at a crossover by a single edge (a
  ball joint otherwise).
- `bend_balance`: the difference of the two stem angles across a rigid loop; not zero at build
  when the layout is asymmetric.
- `contact` (`steric.rs`, P8d, 2026-10-27; replaces `nick_contact`): one steric rule for every
  bead pair the report's clash finder counts (`report::clashes_with`), whatever its class:
  unpaired, paired, across a nick or crossover, within a copy or between copies.
  - **Pairs.** The report's exclusions, read from the case's pairs and the coordinates alone:
    index separation at least `report::MIN_CHAIN_SEP` (12), and no base pair between `i` or a
    neighbour of it and `j` or a neighbour of it (`StericTerm::counted`, tested equal to the
    report's own finder). Nothing reads the drawing, the placement or the input order.
  - **Energy.** `1/2 k_rep (d0 - d)^2` below `d0 = CONTACT_D0_NM` = 0.28 nm, exactly 0 with zero
    gradient at and beyond it, with the existing `k_rep` flag (adopted 6000 pN/nm). No parameter
    is added.
  - **Why 0.28 nm.** It is the ground-truth line. The fixed-coordinate contact census of the 36
    imported deposits, mapped to beads by the import, has no non-excluded pair closer than
    0.287 nm (5HTA_TC, inside a motif). Across-nick pairs reach 0.364 nm and unpaired ones
    0.318 nm, and no pair of two paired nucleotides is closer than 0.528 nm. The P8c
    `nick_contact` onset, 0.47 nm, sat above 54 real across-nick pairs in 14 deposits.
  - **One constant for the rule and the report.** The report's hard-clash line is
    `report::CLASH_HARD_NM = CONTACT_D0_NM - CONTACT_REPORT_MARGIN_NM` = 0.26 nm (it was a
    separate 0.45 nm). `HARD_CLASHES_METRIC` ("hard clashes (<0.26 nm)") and the CLI and app
    labels are formatted from it, so the rule and the report cannot drift. The margin keeps a
    pair the rule holds at or above the line rather than just under it. Hard-clash counts read
    before P8d are at 0.45 nm and are not comparable.
  - **motif_check on the shared line.** The drawn-motif self-clash refusal
    (`model::motif_check`, `MOTIF_SELF_CLASH_NM`) is `CLASH_HARD_NM`, 0.26 nm (it was 0.45 nm).
    Every cell refused at 0.26 nm was also refused at 0.45 nm. No current endpoint has a refused
    cell under either line.
  - **Neighbours.** A Verlet list over `neighbor::pairs_within` out to `d0 + skin` (skin
    `contact::VERLET_SKIN_NM`, 0.30 nm), filtered by the exclusions. It is rebuilt only when
    some bead has moved more than `skin / 2` since the last build. The list is a cache: the energy
    and gradient equal a fresh search's to the bit (tested).
  - **What changed against `nick_contact`.** Across-nick pairs closer than 12 in index are
    excluded by the report rule and are no longer priced. Pairs of every other class are
    priced, but only below 0.28 nm, not 0.47 nm. At P8c's endpoints the change is confined to
    endpoints with a pair under 0.28 nm or an active `nick_contact`. Every other endpoint scores
    identically to the bit.
  - **Cost.** At fixed coordinates an evaluation costs 0.98-1.014x P8c's (LCS16 chain of 24,
    Strip_3x chain of 16, RZB14-36 double chain of 24, at 1 and 3 threads). A rebuild is a
    full grid search, so evaluations along a continuously moving path cost more: up to 2.6x in a
    straight built-to-endpoint probe.

**Relaxation reporting.** `RelaxResult::grad_norm` is the **L-infinity** norm over the free
vertices, not L2; compare across designs by `grad_ratio` = `grad_norm / grad_norm0`, and quote it
with any capped run. The observer sees the free-variable vector; the free set is sorted and
deduplicated (it fixes the parameter layout and so the iterate sequence).

### `junction.rs`: junctions between stacks

How junctions are found and classified (`coaxial`, `crossover`, `linker`) and where each rest
angle comes from; `curl`, `propeller` and `crossover` enumerate their records over
`find_junctions`'s crossover junctions.

- `find_junctions`: two stacks are joined when nucleotides are within `MAX_SEQ_GAP` in
  sequence; the classification is then geometric, because in a raster-folded origami the strand
  enters the next helix with the same index step whether that is a coaxial stack, a crossover or a
  hairpin turn. `COAXIAL_END_SEP_NM` = 0.60 nm (a real coaxial stack's terminal pairs sit about one
  rise apart; a crossover's ~2.3 nm).
- `stack_axis` is a **screw** axis: the averaged rotation axis of the frame-to-frame transform
  `R = F_{k+1}^T F_k` over `bp_frames` (x across the pair, z along the helix). A line fit to
  midpoints reads the spiral as a bent rod (tens of degrees of spurious deviation), and averaged
  step cross products rotate along the stack. Even so, its bias on inter-stack angles can exceed
  the real deviations (domain rule 7): a single design's coaxial angles must not be read as
  strain. The correct path is `junction_reference` on an undeformed design of the same series
  (same segmentation), passed back as `reference_angles`; without it crossover and linker rests
  fall back to the built angle and coaxial ones to 0 or pi. Deviation is always against the
  junction's own rest. Fewer than three pairs falls back to the end-to-end direction.
- `COAXIAL_K_THETA` does not enter the energy; a coaxial junction contributes only the stretch edge
  from `coaxial_stack_edges` at `COAXIAL_K_SEP` (300 pN/nm, between the kissing-loop and backbone
  stiffness, below the ~409 GC/GC bound). That edge joins the two closest nucleotides at the built
  geometry (angular alignment alone lets two stacks drift apart collinearly). Passing
  `COAXIAL_MIDPOINT_SEP_NM` (0.427 nm, a midpoint diagnostic) as its rest is refused, since it would
  pre-strain every coaxial junction; leave `rest_nm` as `None`.
- `CROSSOVER_K_THETA_FROM_STACKING` = 409 pN*nm/rad^2 is used only with `crossover_band` off.
  `LINKER_K_THETA_1NT` = 40 (a 1-nt linker, Lp ~ 2 nm: it stops free hinging, holds no geometry).
- `domain_groups` groups stacks into rigid domains by crossover and inter-stack backbone edges
  (plus coaxial junctions if asked), with a module-local union-find.

### `natural.rs`: natural junctions

Flag `natural_junction` (H1, batch 5b). A multi-way junction of a design's stems is **natural**
by topology alone: one loop that closes three or more stems and holds at least one unpaired
nucleotide (`unpaired_multiloops`, on the stem pairs within one strand; kissing-loop pairs and
pairs between strands left out). A crossover junction (`find_junctions`) is natural when the two
base pairs that end its stacks there both close the same natural loop. It then takes no
crossover-family record: no crossover angle, no propeller, no curl, no crossover-bend record in
the final stage. The junction is held only by what every nucleotide has (backbone, stacking
struts, bending, twist, exclusion). There is no hinge term and no new stiffness.

- Origami crossovers are perfect junctions, four (or six) stems with no unpaired nucleotide:
  every ROAD tile, PX motif and pyFuRNAce bundle in the harness set (census over 32 designs:
  none is natural). A natural junction with no unpaired nucleotide (a perfect four-way junction
  in a ribozyme) is read as a crossover: the rule cannot tell them apart.
- How the design was input does not enter: a tRNA drawn by hand and the same tRNA imported from
  a structure are classed alike.
- Reached in the set: the TO1-2 tRNA units (one loop, 5 stems and 3 unpaired, one crossover
  junction each), the pRNA monomer, and the ROCK ribozyme cores. The ROCK models carry no
  crossover-family record at those junctions, so they are unchanged.
- The CLI reports it on one `natural junctions` line.

### `klformed.rs`: open/closed classification

`closed_loops` / `open_loops` decide which loops the KL cage terms treat as travelling, judged on
the worst rung against `OPEN_LOOP_MAX_ANG`, which separates two well-separated populations; a
partly zipped loop is open. This is not the formed metric (`kl_formed_report`).
`apply_formed_rest` and `retarget_welds` (the `kl_formed_rest` flag, off) derive a formed pose by
local relaxation and re-rest the loop-to-stem welds (edges with exactly one endpoint in the unit)
on it, including open loops' welds; idempotent by construction. `POSE_MAX_ITER` (200 000) must not
be lowered below the relaxation's fixed point, and a capped pose is not the formed geometry.
`OPEN_AS_CLOSED` stays false (resting clasp welds on the formed pose worsens weld deviation and ends
abnormal). `OPEN_APPROACH_FRAC` = 1.0 brings open halves to the control rung separation
(`k_control_rung_nm`). The step size is from row sums ([numerics.md](numerics.md)).

### `kllinker.rs`: kissing-loop linker steps (not on the adopted path)

`apply_linker` retargets and stiffens the backbone steps joining a loop to its stem. It runs
after model construction and selects edges by stiffness value, so a module constant must not
equal a value another population uses. Which of the two stretched steps is which is decided by
**index position**, not rest length: after one pass the long step's rest is below the threshold
that identified it, so a length rule would reclassify it on a second pass and collapse it; the
step adjacent to a loop nucleotide is always the long one. `LINKER_K_SCALE` = 20 (2631 to ~5.3e4
pN/nm, the decade of the cage terms it resists); `LINKER_REST_MIN_NM` = 0.60 nm (a threshold,
since another term may already have retargeted a rest); `LINKER_MAX_INDEX_GAP` = 0 (only the step
touching a loop nucleotide; widening it retargets unrelated steps). The predicate is written
`<= LINKER_MAX_INDEX_GAP` to state the rule, not the value. `linker_steps` returns empty rather
than guessing when the model has no rests.

### `klregister.rs`: kissing-loop register and pose

Six rungs are independent two-point springs: they constrain distances, not the halves' relative
orientation, so a hinged loop can sit closed at one end and open at the other, and twisting a half
out of register can even lower rung energy. Judge these terms on twist and half-to-half rotation,
never on gap.

- **`KLRegisterTerm`** fits a formed loop's 12-nucleotide pose onto the whole unit by one optimal
  Kabsch fit (`targets`) and restrains harmonically toward it. The gradient is the plain
  `k (x - target)`: the derivative through the optimal `R`, `c` vanishes by the envelope theorem,
  which holds only because the fit is optimal. Do not average two half-anchored fits (that breaks
  the envelope theorem and the analytic gradient) and do not weight interface points (the fit
  stays optimal but recovers almost none of the hidden error).
- **`KLPoseTerm`** sees the half-to-half error the whole-unit fit absorbs. It uses the symmetric
  form: pairwise cross-half distances against the template's closed-loop geometry, both halves
  feeling the restraint, with an elementary exact gradient (a `1e-12` guard per length). A
  one-sided form (anchor one half by Kabsch, restrain the other) puts zero force on the anchored
  half, and its analytic gradient on that half is wrong, since the fit is the argmin of the
  half-A residual, not of this energy. Twist is not restrained (closed-loop twist varies too
  widely).
- **Templates** (`register_templates`, `RegisterTemplates`): `closed_factor` selects credible
  template sources and must not exclude any loop from restraint; every loop of 4 or more pairs is
  restrained whatever its separation (far-apart loops are the ones these terms reach). A loop is a
  source when its worst rung (not its first) is within `CLOSED_FACTOR` (1.6) of the target. Under
  the coarse family the template comes from a formed loop in this design, or from a sibling via
  `reference_kl`/`reference_pos` (valid, since it is used only as a rigid body); under the motif
  family it is the motif's (`register_templates_fixed`).
- `K_REGISTER` = 30 pN/nm per nucleotide (x `kl_register_scale` 8.0 = 240); `K_POSE` = `K_REGISTER`
  so neither dominates (x `kl_pose_scale` 2.0 = 60).
- `svd3` is a one-sided Jacobi SVD (squaring into `AᵀA` halves precision on small singular values,
  where a near-degenerate template lives), sorted descending. A zero `U` column is completed by
  Gram-Schmidt against a trial basis (a cross product fails for rank 1), so `det(U)` stays
  meaningful for the reflection fix in `kabsch`, which returns a proper rotation: a mirrored target
  must not be satisfied at zero energy.

### `propeller.rs`: crossover propeller

Signed relative rotation of two stacks about a crossover shaft, harmonic at the built value;
pivot and separation untouched. Deliberately soft (`propeller_scale` 0.15 adopted, 0.25 legacy,
against curl's 0.05 adopted and 0.5 legacy; curl still outprices it, 70 against 37). The
recorded ratio below is at the legacy pairing:
`K_CURL / (K_PROPELLER * PROPELLER_SCALE_WITH_CURL)` = 1400 / 62 = 22.57, bare curl against
effective propeller (`CURL_TO_PROPELLER_RATIO`).

- `propeller_pairs`: the observable is base-pair vectors (a midpoint lies on the axis, where
  azimuth is undefined). The shaft is the vector between the two closest base pairs (the
  crossover's own rung), not between stack centroids; among the `SHAFT_CANDIDATES` (64) closest,
  both pair vectors must be transverse to it (`TRANSVERSE_MIN_DEG`), else the crossover is left
  unrestrained rather than restrained on an ill-conditioned angle.
- **A record whose angle is not determined is a barrier** (`PropellerTerm::cond_weight`, since
  2026-10-17). Where a pair vector turns onto the shaft, or the live shaft's two midpoints meet,
  the angle takes every value within a vanishing displacement; the record was priced 0 below
  1e-9 nm. A smoothstep taper on each of those lengths (0 at `PROPELLER_COND_LO_NM` = 0.05 nm,
  1 at `PROPELLER_COND_HI_NM` = 0.20 nm, twist's thresholds) now fades it toward its worst case,
  a quarter-turn from rest (`PropellerTerm::e_max`); the central difference carries the
  weight's derivative.
- `phi` folds onto `(-90, 90]`, since a pair vector's sense depends on which strand is listed
  first.
- The gradient is a central difference over the four defining nucleotides with the axis fixed at
  construction (`rec.axis`), so it agrees with the exact derivative to truncation error (no
  frozen-axis approximation, unlike curl under `curl_frozen_axis`).
- **One-sided at the taper corners** (2026-10-26). The taper is C1 at its corners (LO, HI), so a
  central difference whose stencil straddles one is off by up to about 7% (relative), which
  stalled relaxes where a record parks there. A record whose stencil would straddle a corner, on
  the live chord or on either pair's perpendicular length, takes a second-order one-sided stencil
  at step h/10 on the side its current length lies on (2.0e-6 relative against the exact
  derivative). Every other record keeps the central difference bit for bit. The energy is
  unchanged. An analytic gradient exists for tests (`accumulate_analytic`); it is not used by
  the solve, because from far starts its trajectory crossed the twist barrier where the
  finite-difference one did not (and the reverse elsewhere: which trajectory crosses is a matter
  of rounding).
- A shaft fixed at construction is a lab-frame vector: a rigid rotation of the whole structure
  changes every record's angle, and so the energy, and each crossover is held to its built
  orientation in space. `propeller_live_shaft` reads the shaft each evaluation as the vector
  between the two records' base-pair midpoints (`live_axis`), which makes the term invariant
  under rigid motion like every other term (`every_term_is_invariant_under_a_rigid_motion_once_
  the_propeller_shaft_is_live`). The finite-difference gradient then includes the shaft's own
  motion. The live shaft is the default since 2026-10-09 (`configs/adopted.toml`);
  `Flags::legacy_python` keeps the shaft fixed at construction.
- `stack_axis` here is a line fit to one-turn-smoothed midpoints, a different routine from
  `junction::stack_axis` and `curl::exact_axis`; each term keeps its own. Stack-length floors
  differ on purpose: propeller `MIN_STACK_BP` 6, `curl::MIN_AXIS_BP` 8,
  `crossover::MIN_STACK_BP` 8.

### `rigid.rs`: rigid-body stacks

Helical stacks as rigid bodies, compliance in junctions, crossovers and unpaired loops.
`helix_segments` groups pairs into runs `(i, j), (i+1, j-1), ...` of at least `min_bp`; its
`partner` map is one-directional (`i -> j`), so the run-start test asks whether `(i-1, j+1)` is
in the list, and a symmetric map would merge runs that must stay separate (duplicate keys: last
wins). `RigidModel`, `build_rigid` and `relax_rigid_q` are reached from the fold only through
`stage_positions` under `rigid_stage` (off); `dombend` reuses the SO(3) helpers and
`attach_free_to_bodies`. The reduced solve minimizes the same `ElasticModel` energy on the design's
own rests (a restriction, not a second physics); the reduced vector is six numbers per body plus
three per free nucleotide (per-nucleotide pre-alignment tears backbones). `so3_exp` uses
`I + K + K^2/2` below `|w| = 1e-9`. `build_rigid`'s `merge_stacked` tests sequence adjacency, so
it fuses only coaxial stacks; whole-domain bodies come from `groups`
(`junction::domain_groups`), and the fold passes `merge_stacked = false`.

### `dombend.rs`: the domain-bend drive

`dom_bend` (on) runs a reduced solve before the fold: six parameters per **domain** (three
rotation in radians, three translation in nm), two per helical stack (a Cartesian bend vector in
degrees of total stack bend, driving an isometric bend of that helix), three per unpaired
nucleotide left loose. Each stack's bend vector passes through a soft-knee limiter
(`dombend::bounded_bend`) that keeps its direction: exact up to 10 deg/bp
(`DRIVE_BEND_KNEE` of the limit), then `k + w y / sqrt(1 + y^2)` in the magnitude, which meets
the straight line with equal first and second derivatives and saturates at
`DRIVE_BEND_LIMIT_DEG_PER_BP`, 15 deg/bp, so the drive can never hand the Cartesian solve a
stack bent past it (L-BFGS here takes no bounds; the Python prototype used a box at 5). The
limit is where the bend map stops giving a helix the relax can take on, measured on ideal
duplexes of 4 to 16 bp: at 15 deg/bp backbone steps stay within 0.86-1.28 of unbent and
non-neighboring sites at 0.52 of their closest approach or more; by 20 an 11-bp stack curls
onto itself (closest approach 0.31; 0.27 at 16 bp). It is not `bending::MAX_DEG_PER_BP` (5), where width and contour errors reach
about 1%. Unbounded, the drive took a one-pair edit of a test tile to 71 deg/bp and its relax failed.
That tile itself uses 12.4, and hinged designs such as the closed triangle stay under 2.2, so
the knee leaves the latter exactly as they were. The algebraic curve rather than `tanh`: its slope falls
off as a power, so a stack whose parameter has run past the limit is still pulled back. The model holds its own copy of the network,
so no rest is recomputed from a reduced iterate. The bend model is written in Angstrom
(`ANG_PER_NM` converts both ways).

- **Groups must index the same stack list the bodies are taken from.** Domains come from
  `junction::domain_groups` over `helix_segments` at `min_bp`, the same list `DomainBendModel`
  takes its stacks from. Upstream derives its groups from one stack list and applies them to
  another, so its indices name different helices; here a group index names the helix it is applied
  to.
- Every unpaired nucleotide reachable along the backbone is bound to its domain, so a cage pull is
  a torque on the domain rather than travel along a loop's own tether.
- With an assembly, `dom_bend_copy_domain` adds six rigid parameters per copy on top of its
  domains (a whole-copy motion is what a ring needs to resolve a winding mismatch); without copies
  it adds nothing.
- Ungrouping the domains gives eight parameters per stack: that is `bend_polish`, a per-stack
  bending relax run on a copy of the model at assembled stiffness, which refuses a geometry above
  the incoming energy.
- `BendStageReport` records the reduced gradient per block at the built pose (a drive that cannot
  rotate anything shows a domain block orders of magnitude under the others), before and after the
  preconditioner, and `descent_fraction_built` = `|S g_q|_2 / |g_cart|_2`: how much of the
  Cartesian descent available at the built geometry lies along the collective coordinates. It is a
  property of the starting point of this trajectory, not a label for the design.
- The preconditioner (`dom_bend_precondition`) and the stage progress test
  (`dom_bend_stage_stall`) are in [numerics.md](numerics.md); `dom_bend_schedule` picks the cage
  schedule the drive walks (`ramp` by default).

### `term.rs`: the term contract

An optional term provides `energy_gradient(&mut self, pos, grad) -> f64`, writing into a flat `3N`
buffer **zeroed on entry** (write, never read), and optionally `per_vertex_energy` into a shared,
not zeroed, accumulator (default: nothing; only stretch, bending and point contact split per
vertex). Each term's gradient is added whole in the fixed `TERM_ORDER`, because float addition is
not associative. `&mut self` because some terms are stateful (Verlet lists, cached groups); a cache
is an optimisation, and a term must never change its answer as a function of its cache.

### `twist.rs`: per-step twist

Each base-pair step rests at its built twist with a harmonic penalty. Without it the truss has
no torsional stiffness (an n-bp stack of rungs and cross-diagonals keeps `n - 2` internal
zero-energy modes, one of them coherent over/under-twist).

**Stiffness.** `K_TWIST = (C_TORSION / RISE_NM) / TWIST_OBS_GAIN^2`: a stack twisted by
`dphi_true` per step costs `0.5 (C/h) dphi_true^2` per step, and the observable moves by
`GAIN * dphi_true`, so calibrating in the observable's coordinate needs `1/GAIN^2` (omitting it
makes the term too stiff by `GAIN^2`). `TWIST_UNDER_PENALTY` (1.0, symmetric) multiplies the
undertwist side; the branch is C1 at zero. The deviation is wrapped before squaring, so crossing
`+/-pi` does not read as a full turn.

**The two observables** (`TwistAxis`, flag `twist_axis`). Both project the two rung vectors
perpendicular to a unit chord `uhat` and read `phi = atan2(uhat . (v1 x v2), v1 . v2)`
(`phi_and_grad`).

**Conditioning.** The read is undefined when either rung lies along the chord or the chord
collapses, and its gradient grows as `1/|v_perp|` at a rung and as `1/|u|` at the chord ends. So
each step carries a weight, the product of three smoothstep tapers (C1), one on each rung's
component perpendicular to the chord and one on the chord's length: 0 at and below
`TWIST_COND_LO_NM` = 0.05 nm, 1 at and above `TWIST_COND_HI_NM` = 0.20 nm. The step's energy
is `weight * E(d) + (1 - weight) * e_max`, faded toward its worst case `e_max` (its energy a
half-turn from the built twist on the costlier side, `TwistTerm::e_max`), and its gradient
`weight * E'(d) * d(phi) + (E(d) - e_max) * d(weight)`; at weight 0 it is `e_max` and exerts no
force - a degenerate read is a barrier, never an escape (until 2026-10-17 it cost nothing,
which a relax can exploit) - and at weight 1 it is the untapered step bit for bit. Each vector
is tapered on its own, so a rung along the chord is not held up by a long partner (the product
of the two perpendicular lengths, the rule before 2026-10-17, was: 0.003-0.018 nm rungs under
~0.9 nm partners passed it on three 24-copy chains and their gradient disagreed with the
energy). The thresholds sit below every healthy rung (0.328 nm at least) and chord (0.248 nm)
over 136,632 rungs of the regression set and the dev-test fixtures at their relaxed, built and
relaxed + 0.05 nm geometries; tapered are the rungs turned onto the chord on the 24-copy chains,
a 24-tile tube and one fixture (down to 0.001 nm), and collapsed chords (a synthetic hih ring's
start, 5e-11 nm). Checked against central differences across the band, both ways.

- `midpoint` (legacy): the chord between the step's own rung midpoints, tilted by the midpoint
  spiral, reading 37.2 deg/step on built stems whose true twist is 32.3 (`TWIST_OBS_GAIN` =
  1.4312). Stacks under `MIN_STACK_BP` (3) are unrestrained.
- `one_turn` (adopted): the chord between midpoints `ONE_TURN_STEPS` = 11 apart, centered on the
  step and slid to stay inside the stack (`one_turn_chord`). The spiral cancels and the observable
  reads true twist at unit gain (32.3 on the same stems; 32.73 on an ideal helix);
  `K_TWIST_ONE_TURN = C/h`. `phi_and_grad_one_turn` differentiates through all eight sites
  (rungs through `v1`, `v2`; chord ends through `u`, `+/- d(phi)/du / 2` each), summing coincident
  slots at stack edges; checked against central differences below 1e-9 of the gradient norm.
  Stacks of 8-11 bp use their whole chord. Stacks of 4-7 bp (below `MIN_ONE_TURN_BP` = 8, too
  short for the spiral to cancel) are restrained about their whole-stack chord down to
  `MIN_SHORT_STACK_BP` = 4, with the gain folded in as `k_scale = 1 / gain^2` from
  `SHORT_STACK_GAIN` = [1.045, 0.973, 0.953, 0.969] for 4-7 bp (the mean per-step change for a
  rigid 1 deg/step twist of an ideal helix; per-step spread 0.98-1.18 at 4 bp narrowing to
  0.94-1.00 at 7). An 8-bp stack reads gain 0.995 and stays at unit gain; a 3-bp stack's chord
  reads 1.158 and is left unrestrained. Short stacks matter: stems that relax to ladders or flip
  handedness are typically short, with end phases locked by cages and nothing else pricing their
  twist.

`twist_steps` drops steps touching an unformed loop's pairs (`exclude_pairs`), since welding them
at built geometry would stop the loop closing. `twist_deg` and `deviation_deg` read the term's own
observable.

**Winding defects.** `analysis::report::stack_net_twist_deviation` sums the wrapped per-step
change from built to relaxed on every stack, restrained or not; a stem with |net| above
`WINDING_DEFECT_DEG` = 180 is a `winding_defect` (a ladder or handedness flip; +31 to -36 deg/step
reads about -270). Printed on the CLI's stacks line (`stacks disturbed a/b, winding defects c`),
in the run file (`Summary::winding_defects`), the app's metrics and run list, and the A/B.

**Flipped steps** (`analysis::report::step_handedness`). A report check, not a term. Every
stacked step of a segment (pair `i·j` to `i+1·j-1`) has the handedness `sign(det[r_j - r_i,
r_{i+1} - r_i, r_{j-1} - r_i])`, `RIGHT_HANDED_STEP_SIGN` = -1 on a right-handed duplex at any
radius, groove width or pair inclination; a mirror image flips it and a rotation cannot. The
`flipped steps` line counts the steps whose sign at the scored geometry differs from the build,
with the left-handed counts at both, and lists the segments holding them (by copy for an
assembly); it is printed on `relax` and `score` beside the clashes, and the A/B table and row
carry it. A mirrored stem keeps normal pair distances and backbone steps, so neither the energy
nor the clash count sees it; a stem that flips whole also reads as a winding defect. A 60 deg
kink that opens one side of a step flips nothing (the synthetic tests); on the relax-first
five-copy ring of 2026-10-10, 4 steps flipped in every copy, the stem the winding defects name.
Two labels read the same check one way only (`FlippedStep::to_left`, `new_left_lines`): a
relax whose result has steps left-handed where the build is right-handed prints a
`handedness LEFT-HANDED` line under its gradient ratio, naming them; and `relax --start`
reads the supplied start against the build before solving (`session::start_handedness`, a
build without the one-copy reference solve, a lattice cut from the drawn tile) and prints a
`start handedness` line, a `WARNING` naming the start's mirrored steps when it has any. A start
defect is not a prediction of the result: of 120 cryo-ET particle starts of one tile,
every one had a mirrored step at the start and every one was unwound, while 7 ended with two
mirrored steps elsewhere that no start had.

**The deposit twist band (`twist_band`, opt-in, off).** `TWIST_BAND_UNDER_DEG` = 4.10,
`TWIST_BAND_OVER_DEG` = 7.94, `K_TWIST_WALL`, `TWIST_BAND_RAMP_WIDTHS` = [8.0, 4.0, 2.0]. Refused
without `twist_term`.

- *Why a band.* Unbanded, a full turn of unwinding is merely expensive, and the truss lets a step
  buy it on the bend-sensitive diagonal: `K_DIAGONAL_BEND` 8065 against the rung's effective
  7.5e4 prices unwinding 9.3x below unpairing, the reverse of RNA's order.
- *Source.* Per-step twist of every in-stack step of two deposited RNA origami, read with the
  derived axis (`fit_segment`'s Kabsch rotation, third column), 391 steps: median 33.176, sd 2.227,
  1st/99th percentiles 29.075/41.116 deg/step. The band is that central 98% interval about the
  median, applied as a deviation from each step's own rest (the covalent envelope's convention).
  The asymmetry is the deposits' (overtwist reaches nearly twice as far). The ideal 32.730 sits
  0.446 deg below the median; the thermal `sqrt(kT h / C_TORSION)` = 3.0372 deg/step is 1.35x
  narrower than the undertwist half-width.
- *Wall stiffness.* `K_TWIST_WALL = K_COVALENT_WALL * DIAGB_PER_TWIST_NM^2` = 19844
  pN*nm/rad^2 (13.03x `K_TWIST_ONE_TURN`): leaving the envelope costs what unpairing costs.
  `DIAGB_PER_TWIST_NM` = 0.514384 nm/rad is `d(diagB)/d(twist)` of an ideal step, by central
  difference on the ideal duplex.
- *Shape.* Inside the band the harmonic is untouched; beyond it stiffness rises linearly from `k`
  at the edge to `K_TWIST_WALL` one half-width out (energy cubic in the overshoot, C2 at the join).
  The band edge and wall are carried into each step's coordinate by the observable's gain.
- *Continuation.* A width schedule (what travels is a distance in the band's coordinate): stage
  one's undertwist edge is 8 x 4.10 = 32.80 deg, just above 32.73, so it bands nothing reachable;
  each stage halves. Softening the wall instead lets the structure reach ladders inside the soft
  stages and then finds every ladder step outside the full band (a measured run exited its final
  relax after one iteration with 21 ladder stacks).
- *Why it ships off.* Over ten designs, ladders (stacks whose median per-step screw rotation from
  the derived axis is below 15 deg/step) occur on one; every design's built geometry reads exactly
  32.7300 deg/step. On that design the band makes every figure worse: ladder stacks 10 -> 19,
  worst median 6.99 -> 0.83 deg/step, energy 2.67e5 -> 5.02e6, hard clashes 38 -> 72, winding
  defects 18 -> 21, helical steps past the 1.016 nm envelope 0 -> 104, out-of-band covalent steps
  135 -> 716, and the final relax exits after one iteration at grad ratio 1.8e-3. On the nine
  ladder-free designs it is near-inert (fourth significant figure, loops and clashes unchanged).
- *The measured mechanism, and what would have to change.* The band is applied in the one-turn
  chord observable, which over-reads undertwist on deformed geometry. On the flags-off relaxed
  pose of the design with ladders the chord reports 83 steps more than 32.8 deg below rest (down
  to -63.76 deg), while the derived axis reports none past -32.8 (worst -31.93, none
  counter-wound). The over-read has median factor 1.48, up to 4.47, and tracks chord length
  (correlation 0.725; those steps sit on chords of median 7.01 nm against the ideal 3.091). The
  band's steep region prices readings the calibrated observable says do not exist, so it tears the
  structure instead of unwinding ladders. A band that bites correctly needs the derived axis as the
  observable, with a gradient through the Kabsch alignment.

---

## Run-layer notes

- **Discovery** (`rnatwine-run/src/discover.rs`). A scan reads each design's `.dat` and `.txt`
  and never calls `build_case`. It reproduces the template-selection steps that do not need a
  reference: the first closed declared loop (`TemplateSource::ClosedKl`, every pair within
  0.15 nm of `KL_TARGET_NM`) and a closed 6-bp dot-bracket helix (`TemplateSource::DotBracket`,
  mean pair distance within 0.15 nm), with the same predicates as `build_case`; otherwise the
  design uses the baked 3HT motif (`Baked3ht`). The predicate is computed from the design's own
  coordinates, never a name list. `references` lists siblings that could donate a coarse template,
  as an override, ordered closed-declared before bracket-inferred, then smaller, then by name
  (`attach_offers`); see [app.md](app.md).
- **A/B** (`history.rs`). `Comparison` carries all four metrics, termination for each arm, and
  per-loop gap and twist; never energy or the formed boolean alone. `ENERGY_NOT_COMPARABLE`:
  a physics-flag change changes the objective, and rescoring both geometries under one objective
  can reverse the sign of the delta.
- **bKL recovery** (`loader::detect_bkl_units`). Undeclared pseudoknot helices reach `case.pairs`
  as ordinary pairs and are restrained as such; they are recovered structurally (one half
  stem-flanked, the other not) so they draw distinctly. An absent structure line gives an empty
  list, not an error.
- **`k_rep`** (`params::K_REP_CAVEAT`) reaches the solved energy only through the capsule term's
  stiffness, so it is never shown as a "repulsion" control.
- **Scene bonds** (`scene.rs`). `BondKind`: `Backbone` (ramp), `Crossover` (green), `Rung` (gray,
  thin), `KlFormed` (blue, thick: passes the twist-register test), `KlUnformed` (red, thick: gap
  closed, register not), and `Bkl` (violet: a recovered undeclared loop; `BklUnit` has no formed
  test, since `report::check` never scores it). `KlUnit` carries gap and twist error beside
  `formed`, and `failure_mode` separates registration failure from travel failure.
  `strain_caveat` must accompany any strain coloring: the per-vertex split is truss strain.
