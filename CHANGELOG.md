# Changelog

Versions follow the workspace `Cargo.toml`; the app bundle and the Python wheel read it
from there. A release is cut by publishing a GitHub Release tagged `v<version>`, which runs
CI and publishes the wheels (`.github/workflows/`).

## Unreleased

- **The aKL export template covers the G/GGA and G/UGA platforms** (`akl_unit::AKL_CLOSING_TAILS`).
  The exporter matched an alpha kissing-loop arm only when its bulge closed with AAAU or CAAU,
  so arms closing with GGAU or UGAU got no template unit and their bulges were written from the
  imported atoms. All four platform tails now take the template, on the AAAU model's tail
  backbone with the design's own bases threaded on. Atoms only: the coarse model braces aKL arms
  on topology and is unchanged. (result) The two three-helix strips on those platforms, as built:
  6 of 6 arms placed (0 before), 54 nt, nucleotides from input atoms 67 -> 13, worst anchor fit
  1.751 A, as on G/AAA; backbone in-tolerance 1.0000, median O3'-P 1.600 A and 0 defects, unchanged.
- **`ring-scan` takes sites joined in opposite directions** (`assembly_ui::Layout::reversed`,
  `infer`). A layout whose sites join neighbours the other way round from each other (loops 1-3
  from copy k to copy k + 1, loop 6, whose forward half sits on the other edge, from copy k + 1
  to copy k) relaxes as a chain and as a ring, but `ring-scan` refused it ("needs an [assembly]
  whose joins are a ring or a chain ..."). Each site's direction is now read from its first join
  and kept when the layout is rebuilt at another size, the ring's closing join included; the app
  keeps it when it loads such a file. A site joined both ways round is still refused.
- **Handedness labels for a supplied start and for the result** (`report::FlippedStep::to_left`,
  `StepHandedness::new_left_lines`, `session::start_handedness`). `relax --start` now reads the
  start against the build before solving and prints a `start handedness` line: a WARNING that
  names the start's stacked steps that are left-handed where the build is right-handed (segment,
  copy, pairs, as `flipped steps` names them), or that it has none. After any relax, a result
  that ends with steps left-handed where the build is right-handed carries a `handedness
  LEFT-HANDED` line beside its termination, naming them. Before, only the `flipped steps` count
  among the measures showed either, both directions pooled. (result) A 6HB-C particle start
  trapped at E 499.894465 is warned at segment 11 before solving and labelled at segment 3
  (pairs 74:339 to 76:337) after; the energy and the other metrics are unchanged.
- **A unique partner longer than a site's own palindrome is its partner**
  (`pyfurnace_pk::classify_unpaired`). The half-site verdict tested self-complementarity
  before the partner search, so a sticky end whose letters contain a short palindrome read as
  that palindrome: 9-nt sticky ends containing UGCA became a 4-bp self-complementary site, and a
  join paired 4 of their 9 bases. Exactly one other site pairing more bases than the loop's own
  palindromic run now wins; a palindrome stays the verdict when no partner pairs more (identical
  palindromic sites, or a partner no longer than the palindrome).
- **A run's threads can be capped** (`solve::pool::thread_cap`, `set_thread_cap`; the CLI's
  global `--threads N`). `RNATWINE_THREADS` capped only the PDB export; a solve of 1,000
  nucleotides or more ran up to `POOL_WORKERS` (4) term workers beside its own thread, a single
  evaluation of 4,000 or more a thread per term, and a junction-state search up to half the
  cores of conformers side by side, with no way to bound them. The variable, or `--threads`
  (which wins over it), now caps all four: the solve's own thread with its workers, an
  evaluation's term threads (in rounds), the conformers at once, and the export's workers. A
  cap of 1 is serial. Results are bit-identical with and without a cap, since the pool adds
  every term's buffer in the serial order whatever the worker count; only the wall time changes.
  (result) The 5HT-B three-tile sheet relaxed with `--threads 1`, `--threads 2` and no cap gives
  the same report and a byte-identical PDB; the 6HB-C type-1 dimer under `--threads 2` solves its
  conformers two at a time and keeps the same state at the same energy (566.128752, 7,814
  iterations, ratio 2.20e-8).
- **The KL coaxial term restrains kissing loops only** (`crossover::kl_coax_restrains`,
  `pipeline::kl_coax_specs`, `AssemblyPlan::unstacked_loops`). It built a `stemA | KL | stemB`
  record at the KL rest for every loop, so an alpha kissing loop (four pairs, arms side by side
  with no coaxial stack) and a join on the plain duplex register (a sticky end under
  `assembly_join_duplex`, an inverted cap) each carried one record saturated at the cap: a
  constant 141.7 pN*nm per interface (3.4 kcal/mol x 6.9477 x `kl_coaxial_scale` 6) that no
  relax removed, which biased ring-versus-chain closures and made assemblies with different
  interface counts incomparable. Both are now skipped, and the seam stacking takes their stem
  runs. The record's stem walk stops at a strand end instead of stepping into the next strand's
  nucleotides by index. 180KL, 120KL and bKL records are unchanged. (result) An eight-copy chain
  of a three-helix alpha-KL strip (seven interfaces of aKL joins): E 5253.927736 -> 4265.998811
  (kl_coax 992.341675 -> 0.276536), 2,813 -> 2,496 iterations, grad ratio 3.36e-5 -> 1.30e-5,
  hard clashes 10 -> 11, 37/37 loops before and after; a sticky-end tile dimer on the duplex
  register: 266.855612 -> 125.103452, its energy with `kl_coaxial` off; a six-copy ring joined
  through a 120KL: identical (3151.031963, 1,626 iterations).
- **Sequence and structure lines are read by nucleotide in multi-strand designs**
  (`pyfurnace_pk::half_context`, `pk_helices_from_structure`, `classify_unpaired`,
  `nucleotides`; the break test's loop halves, `klbreak::tile_sequence`). An assembly's
  dot-bracket carries a `&` between copies, and a multi-strand design's `Sequence:` and
  `Structure:` lines one at each strand break, while loop ranges are nucleotide indices; these
  readers indexed the lines by character, so everything after a `&` was read one nucleotide
  early per separator. bKL joins in every copy of an assembly now reach the branched-loop motif
  (before, only joins whose halves sat in copy 0; the others stayed on the KL motif with
  "classified as a bKL but LEFT ON THE KL MOTIF"). A half-declared site after a separator gets
  the sequence verdict and class of its own letters (before, a uniquely partnered sticky end
  could read "sequence undetermined" or "no complement", and "partner in the structure"), and
  the break test cofolds the loop's own halves. `classify_loops` checks ranges against the
  nucleotide count. Single-strand designs are read exactly as before. (result) The 6HB-C tile
  and the 8TVZ import relax and export identically; the 3H-4DT five-copy ring and the TetGI-T
  trimer no longer print spurious "LEFT ON THE KL MOTIF" lines for their 120KL joins, their
  energies unchanged.
- **Assembly starts are cleared of copies passing through each other** (`lattice::clear_start`,
  `assembly::clear_walk`). A lattice whose start overlaps raises its start radius (`inflate`,
  a sheet its in-plane spacing) in steps of 0.05 up to 3.0 until no copy overlaps another,
  keeping the lattice steps and tile orientations. A walk start (chains, strips, branched
  layouts) moves each copy that passes through an earlier one, with the copies placed from it,
  along the screw axis of its pose on the copy it was fitted to, in 0.25 nm steps up to 20 nm.
  Only the start moves; the build and its rests are the join fit's, so the moved joins start
  open. Ring starts and facing dimers are not cleared. A start that overlaps nothing is
  unchanged to the bit. The report gives a `start clearance:` line for each start cleared.
  (result) Of 52 reference setups re-run, the 49 whose starts were clear or are ring or facing
  starts relax identically (energy, termination, iterations, gradient ratio, hard clashes,
  loops formed). The three chains whose walk starts passed through each other change: two
  end lower with no more clashes than before (one from 17 hard clashes to 0), and one ends
  lower but stalls harder (gradient ratio 0.77 against 3.4e-3, 234 hard clashes against 167).
  A tube of three tiles around clears at x1.30 and converges with every loop formed; a tube
  of six around needs x2.50-2.75 and stalls from there.
- **The start overlap no longer counts a join's own contacts** (`JoinHalves`,
  `JOIN_CONTACT_FLANK_NT`): a pair with one nucleotide in each half of a join, each half
  widened by two nucleotides, is the seated loop (a seven-pair loop's flank sits 0.52-0.58 nm
  from its partner's half), not two copies passing through each other.
- **A lattice run reports the start it relaxed from.** The final crossover stage builds its
  own start from its own staged copy, which it does not use; the `lattice start:`, `start
  clearance:` and `start overlap:` lines are now the first stage's
  (`AssemblyPlan::start_lines`). Before, a tube's report described the final stage's unused
  start (a different tile step and overlap count).

- **Blueprint builds no longer share a temporary folder** (`blueprint::write_request`). Each
  call gets its own folder; two builds of designs with the same file stem in one process (an
  import and a build in the app, or tests in parallel) wrote the same request and result files,
  and one could read the other's drawing.
- **Test fixtures get one folder per test** (`rnatwine_fixture::scratch`): two tests building
  the same fixture in parallel shared a folder, and one could read the other's half-written
  design (an intermittent `k_stack_scale` selector failure in `axis_bend_ramp`).
- **Loops ask for a role** (`loop_roles_default = "ask"`, adopted; `model::loop_roles`). A loop
  drawn closed (halves within 4.15 nm, `CLOSE_LOOP_NM`) is closed and a loop a join uses is
  joined; any other loop has no default, and every build (relax, adjust, ring-scan, score,
  export-pdb, validate, A/B, growth, and the app's solve, lattice and growth) refuses with
  `UndecidedLoops`, naming each loop (key, pairs, halves, drawn distance) and the three ways
  to decide it: `--role KEY=ROLE` (new on every build command), `[loops]` in `--config`, or
  `rnatwine loops <design> --role k=r --save`. `"drawn"` keeps the drawn-distance rule and
  `"close"` the legacy close-everything rule. (result) Over 42 designs and 708 loops, 68 loops
  in 23 designs are undecided as lone tiles; under the 67 manuscript configs one is (ZigZag-B-2X
  loop 4 in its eight-copy chain). Joined loops that were `open` relax identically; the one
  behaviour change is Trapazoid-180 loop 8, closed before and now joined: its eight-copy strip
  reads 10495.934465 (62/62 loops) for 11832.537798 (64/64).
- **Rings start from the chord radius too** (`assembly_belt_chord`, `BeltRadius::Chord`,
  `chord_radius_nm`). The belt's radius `r_fit sin(turn / 2) / sin(pi / n)` keeps the join
  fit's copy-to-copy chord at n copies; with no radius set the ring-start search relaxes the
  belt at the fit's radius, the belt at the chord radius (skipped within 1 % of the fit's) and
  the ring, keeps the lowest, and reports all three (`ring starts relaxed`; `ring-scan`'s
  `start` column and CSV columns). (result) TetGI-T trimer: 72.092940 from the fit's radius
  (3.92 nm), 70.085490 from the chord radius (4.32 nm), kept; 2.17 nm from the C3 ring rebuilt
  from 7R6N (1.71 before), copies 7.54 nm apart (7.95). 23 ROAD ring sizes: 18 within 1 pN nm
  of the separately run starts, 4 lower (Trapazoid-120 at 3 and 5 copies by 154.2 and 96.1,
  the chord start winning), 1 higher (3H-3DT at 7, +32.6); the lowest-closure size of every
  tile is unchanged.
- **Seven-pair loops export as the 2BJ2 core** (`kl120_unit`, `assets/kl120_unit.pdb`): the
  18-nucleotide core of PDB 2BJ2 (1BJ2's minimized average), each half fitted on its own sites,
  which carry the motif's rest so a loop at rest is written as the deposit; six pairs keep the
  library unit, any other count the in-order fallback, and the report counts each
  (`kissing-loop units: 6-bp n, KL120 n, fallback n`). An imported design's own loop atoms
  replace a core only where it still sits as read. (result) On identical coordinates the
  TetGI-T trimer's three cores read 0.77-0.83 A backbone rms from 2BJ2 (4.10-4.16 before),
  loop C1'-C1' 10.08-10.79 A (8.71-14.27); the 3H-4DT five-copy ring's ten 0.81-0.89 A
  (1.78-1.87), 10.06-11.18 A; backbone in-tolerance 1.0000, median O3'-P 1.600 A and 0 defects
  on both, unchanged, and no heavy-atom pair under 2.2 A at any core.
- **Import locks short crossing pairings** (`import::crossing_locks`,
  `LOCK_CROSSING_MIN_WC` = 2). A crossing helix no loop takes (under four pairs, or released as
  fitting no kissing-loop class) with two or more consecutive Watson-Crick pairs is locked at
  its imported geometry with the two unpaired runs it joins and their closing stem pairs,
  unless a lock already holds it whole; the report lists every crossing helix not taken as a
  loop, `locked` or `free`. Tetrahymena P14 (G44-C170, C45-G169 between L2 and L5c) was
  dropped from a 7EZ0 import, its nucleotides free and the P2 arm unrestrained; it is now a
  17-nt lock, carried by the blueprint. (result) Over 55 structure inputs imported with the
  default caging, pairs and loops are unchanged everywhere and locks change in 8: P14 locked
  in 7EZ0, 7R6L, 7R6M and 7R6N (7R6N also P13, 6 pairs), the two 6-pair crossings of 8BTZ
  (PDB and mmCIF), which the report said were locked and were not, two 2-pair crossings of
  the ROAD ZigZag-B-2X model imported without its dot-bracket, and a 2-pair contact between
  the two P4-P6 molecules of 1GID joined to a ligand-pocket lock. Imports with a dot-bracket
  (every ROAD design in use) and with `--cage interactions` (7EZ0, 7R6M, 7R6N, 1GID, 8BTZ
  checked) are unchanged.
- **Retyped residues keep their phosphate oxygens** (`place::retype_in_frame`). O1P and O2P
  were read as base atoms and carried with the replacement base, so a retyped graft or imported
  residue wrote them off its phosphate (beside the template's own); they are backbone now.
- **`ring-scan`** (`rnatwine ring-scan <design> --config <ring or chain> --sizes 3-8`,
  `ring_scan`): one join layout relaxed as a ring and as an open chain of each size, with the
  closure strain `E_ring - E_chain` per size (pN·nm, per copy, kT at 4.28 pN·nm) and `--csv`.
  The chain is relaxed from its own placement and from the relaxed ring with the closing join
  removed, and the lower kept: from its own placement an open chain can wind into itself and
  relax above the ring (one six-copy chain read 6082 pN·nm from its placement, 3279 from the
  ring). (result) Four in-plane tiles: the five-copy tile ring closes at 61 kT against 138-192
  for 3-4 copies; the three 3H rings read 26 kT at six copies (3-5: 33-141), 77 kT at eight
  (5-7: 61-109) and 13 kT at five (6: 11; 3-4: 21-184).
- **Strips** (`[assembly.strip]`, the app's Strip topology; `model::assembly::strip_joins`): an
  alternating 2-fold strip, copy `k` joined to `k + 1` through each named site in turn, both
  ways, for a tile whose two connectors point different ways and fold a head-to-tail chain back
  onto itself. (result) The eight-copy strip from `sites = ["1", "8"]` writes the 14 joins
  written by hand and relaxes identically (E 11832.537798, converged, 64/64 loops).
- **Every assembly reports its start overlap** (`model::assembly::start_overlap`): nucleotide
  pairs of different copies within the clash distance (0.60 nm) where the relax starts, worst
  copy pairs first. The eight-copy strip from the drawn tile starts with none, and converges
  (the relax-first start that stalled at 13,542 was not measured this way).
- **Every assembly starts from the drawn tile** (`model::assembly`). No copy is relaxed before
  placement: the walk, the facing search and the ring and belt starts read the design's own
  tile, with a clasp named in `clasp_isomer_other` turned 180 deg on it (`isomer_start`), and
  every copy is cut from it. The single copy relaxed for the per-copy strain figure is now only
  that (`assembly_strain_report`, on; off skips its solve). `assembly_reference` and the lattice
  `folded` template are retired. A lattice keeps the staged tile as its default start: the
  72-tile tube from the drawn tile was still at E 38,284 (gradient 1.05e7) when stopped at
  3,800 s, and from the staged tile formed all 276 loops (E 23,457, 2 hard clashes) in 3,158 s.
  (result) Against the 2026-10-09 set: TetGI-T ring 79.224451 -> 72.092940, converged, 1.53 ->
  1.71 nm from the C3 ring rebuilt from 7R6N (copies 7.95 nm apart); 6HB-C type-1 dimer
  566.133599 -> 566.128752, abnormal, 1.50 -> 1.51 nm from 9SD9; type-2 679.677258 ->
  679.096349, converged, 0.84 -> 0.82 nm from 9ZCC by shape (barrels 11.97 nm apart at 3.6
  deg). The dimers' copies start 0.56 and 0.71 nm C1' rms from the drawn tile (relax-first
  1.15 and 1.11), their cores within 0.006 nm. Triangle trimer 6858.410922 -> 6693.346246,
  both converged, 0 clashes, 74/74 loops, 1283 -> 1178 s. Five-copy tile ring through its
  `--site` connectors 5525.74 (converged, 5 clashes, 0 flipped steps) -> 5455.38 (abnormal,
  5, 0); the earlier workaround through connectors bracketed as loops read 7245.39 (abnormal,
  20 clashes, 20 flipped steps). Eight-copy strip 13541.78 (stalled) -> 11832.54, converged. Single tiles
  are unchanged.
- **A loop apart at the start gets rungs only, whether within a copy or a join**
  (`model::build`, the phase gate). The gate had read a hinge test as well, so a loop drawn
  open within a tile and a join between copies were caged differently from the same distance.
  It now reads only whether the loop's halves meet where the solve starts. (result) From
  relax-first starts: 6HB-C mature 343.961925 -> 343.932007, young 572.294 -> 572.126; the
  three five-helix tiles 256.524 -> 256.560, 258.335 -> 258.093, 743.43 -> 743.26; type-1
  dimer 566.134 -> 566.371 (1.50 -> 1.54 nm from 9SD9), type-2 679.677 -> 679.420 (0.84 ->
  0.82 nm from 9ZCC); TetGI-T ring unchanged. Every loop forms under both.
- **Loops that can break** (`kl_break_test`, off; `analysis::kl_break`, `klbreak`). After the
  relax, each closed loop is opened in a warm re-relax and left open when that releases more
  elastic energy than its free energy of formation, `|dG| x 6.9477 pN·nm` per kcal/mol. `dG`
  is the export's `E`, else ViennaRNA's `RNAcofold` on the two halves with one flanking base
  each, else -6 kcal/mol, marked as assumed. On an exactly symmetric assembly a loop is
  tested in every copy at once against `n x |dG|` (`kl_break_per_copy` tests copies on their
  own). One change per round, largest margin first, a broken loop may re-close; the report
  lists each loop's release, free energy, its ratio, state, the release by term and its
  stems' largest kink before and after. A loop is let go by RELEASING it
  (`model::kl_release`): built and caged as closed, then only the coupling across its two
  sides removed. Opening it by its role instead returned the stem ends to built rests and by
  itself cost 26-32 pN·nm of stretch, which made every release negative. A placeholder site
  (halves not Watson-Crick complementary) takes the assumed energy, not its cofold. Entropy is
  not in the comparison. (result) Calibrated on the deposited set, every loop of which is
  formed (`kl_break_dg_scale` = 6): release / |dG| reads 0.24-1.60 on the five-helix tiles, the
  6HB-C mature tile, both dimers and the TetGI-T ring, and 5.25 on the young isomer's clasp
  loop (its next 2.51), which holds for hours before re-forming; at 6 it holds, 44 pN·nm from
  breaking. The five-copy tile ring and the three published 3H rings break nothing (largest
  ratio 1.62). The test adds 5-60 s to these runs.

- **`flipped steps`: a handedness check on every stacked base-pair step**
  (`analysis::report::step_handedness`). The sign of `det[r_j - r_i, r_{i+1} - r_i, r_{j-1} -
  r_i]` per step, at the build and at the scored geometry; the line counts the steps whose
  sign changed and names their segments (by copy for an assembly). Printed on `relax` and
  `score` beside the clashes, and carried by the A/B row and table. A report check, not an
  energy term. On the relax-first five-copy tile ring of 2026-10-10: 20 of 1255 steps flipped,
  4 in one stem of every copy; from the drawn start, 0.
- **An imported site can be joined** (`model::assembly::replicate`). A join naming a
  half-declared site whose sequence decides no partner (placeholder letters, several equal
  partners, no complement) was refused as undeclared; it now pairs the whole declared range
  against its partner's, as a declared loop of that length would, and the assembly notices
  say so. A `--site` key of digits alone is written `x<digits>`, so ROAD's bare connector
  symbols no longer collide with loop keys. (result) A five-copy tile ring joined through its
  six `--site` connectors relaxes to E 5525.735028, converged, 5 hard clashes, 45/45 loops,
  no flipped step; the same ring joined through connectors bracketed as loops in the
  dot-bracket read 7245.389944, abnormal, 20 clashes. That workaround also lists the
  connector nucleotides as base pairs in the single copy (its `_forces.txt`), so its free-copy
  energy differs (1487.1 against 1001.4 pN·nm) and so does the relax-first start.
- **A stamped loop is settled by the drawing at import** (`io::infer::settle_by_drawing`).
  A loop half with several equal sequence partners was listed as ambiguous; the run drawn
  closed (halves' centroids under 1.0 nm) is now taken when no rival is, its rivals dropped,
  and the choice reported. The 13 ROAD tiles imported without a dot-bracket find every
  internal loop the dot-bracket import has (12 settled on 6 tiles).
- **Untrustworthy inputs are reported before solving** (`import::untrustworthy_input`). An
  import whose rebuild keeps more than 50 severe atom clashes per 1000 nt (helices drawn
  through each other) prints `UNTRUSTWORTHY INPUT`, records it in the manifest's `[rebuild]`
  table, and every later `relax` of the design repeats it before the solve. Clean rebuilds
  read 0-13 per 1000 nt; the one ROAD build that interpenetrates, 529.
- The `KissingLoop::stiffness_pn_per_nm` docstring named 60 pN/nm for `K_KL_PHYSICAL`, which
  is 3.0e4 pN/nm.

- **A join between copies is never closed at build** (`model::build::is_join`). The placement
  walk closes the joins it seats copies by and leaves a ring's last join open, so a ring joined
  through two half-declared sites (copy k's site to copy k + 1's other site) had two joins
  treated as formed at build and one as travelling: the copies were not modelled alike
  (gradient asymmetry 0.29) and the ring stalled at E 569.9 pN·nm. Every join now travels, as
  joins through a declared loop already did, and the report counts it so. The TetGI-T ring
  through its two half-declared KL120 sites now relaxes to E 80.44 pN·nm, converged, 1.90 nm
  from the C3 ring rebuilt from 7R6N (copies alike to 2e-12); through one declared loop it is
  unchanged (79.224451, 1.53 nm), as are the 6HB-C dimers (566.133599, 679.677258). The
  remaining difference is the start: arms through a declared loop are swung open before the
  copies are placed, half-declared ones are not.
- **The app opens in dark mode**, whatever the system theme; a light / dark switch leads the
  top bar.
- **A loop joined between copies is no longer a clasp** (`clasp_joins`, off). `clasp_scale`
  (0.01) softens a clasp's hinge so a loop pulling shut within a copy can drag its junction
  into the conformer it needs; a joined loop pulls nothing through its own tile, and softening
  it only freed the arms that set how the copies sit. The 6HB-C young (type-2) dimer had relaxed
  lower inside out (walk 563.5 against facing 616.8 pN·nm), and its facing offsets ended within
  1.7-4.7 pN·nm of each other, so which one the search kept was set by the ramp protocol.
  With joins at full stiffness and converged ramp stages: type-2 facing 679.68 (kept 5 nm)
  and walk 679.23 reach the same arrangement, 0.84 and 0.87 nm from 9ZCC by shape (0.88
  before), barrels 11.9 nm apart (PDB 9.9) at 6 deg (PDB 31); type-1 566.13 (kept 4 nm), 1.50
  nm from 9SD9; TetGI-T unchanged (its KL120 stems carry no crossover records; 79.22, 1.53
  nm); five-copy tile ring 879.14 -> 921.61. Inert with `clasp_scale = 1` and for one copy.
- **An assembly's stiffness-ramp stages run to convergence** (`kl_cage_ramp_converge`, on;
  `legacy_python` off). Every stage of every assembly had stopped at
  `CAGE_RAMP_STAGE_MAXITER` (3000 iterations), so where a stage stopped, and the minimum the
  final relax reached, depended on how far the copies started from closing. Converged, the
  2026-10-09 assemblies relax lower: TetGI-T ring 79.23 -> 79.22 pN·nm and 1.95 -> 1.53 nm from
  the C3 ring rebuilt from 7R6N (copies 7.54 -> 8.23 nm apart, no contact off the joins);
  type-1 dimer 564.03 -> 563.85, 1.54 -> 1.50 nm from 9SD9; five-copy tile ring 879.46 ->
  879.14 (a test build whose stages stopped below 200,000 iterations). The type-2 dimer relaxes
  lower but further from 9ZCC: 623.11 -> 620.98, its facing search keeping 3 nm instead of 5
  nm, 0.88 -> 1.18 nm from 9ZCC by shape (barrel spacing 10.6 -> 8.8 nm against 9.9, axis 29
  -> 66 deg against 31); its offsets end within 1.7-4.7 pN·nm of each other under either
  protocol, so the order is not resolved by the energy (see `clasp_joins`). Runs take up to
  2.7 times longer (type-1, with its conformer search). The TetGI-T ring from a 7.5 nm belt now
  relaxes to E 102.38, 2.47 nm from the C3 ring: the 0.60 nm model at E 88.83 was where the
  capped stages stopped. A single copy keeps the capped stages.
- **A join between copies is caged alike from any start** (`CaseOptions::phase_gate_join_copy_nt`,
  set for every assembly). The phase gate gives a loop whose halves are apart at the start
  rungs only; its hinge test (rung-distance spread above 0.70 nm) also called a join's halves
  hinged by how they faced, so TetGI-T's joins got rungs only from belts up to 8 nm and the
  whole template from 9 nm on (116 against 242 springs between copies). A join apart at the
  start now gets rungs only whether or not it reads hinged; loops within a copy keep the hinge
  test. Below 9 nm nothing moves (TetGI-T 79.231621 and 88.827607, the dimers 564.030450 and
  623.106586, bit for bit); the five-copy tile ring 879.69 -> 879.46.
- **`CyclicSymmetry::approach`**: copy 0 of a ring moved as one rigid body (or translated
  only), every other copy following by the ring's turn, to the minimum of a given energy.
  A diagnostic, not wired into the fold: with the joins on, TetGI-T's ring docks to the same
  pose from any belt radius (6-20 nm) and relaxes to E 70.05, 2.17 nm from the C3 ring (the
  compact ring); with the joins off and a flat-bottomed capture pull, where the copies stop
  depends on the start and the capture distance.
- **A ring of three or more copies starts on a belt about its join's axis**
  (`assembly_belt`, on; `assembly_belt_radius_nm`; `model::assembly::belt_poses`). The join
  fit's motion from copy 0 to copy 1 is a screw; copy `k` starts as copy 0 turned `k * 360 /
  n` degrees about that screw's axis with no rise, so each copy keeps the orientation its join
  gives it. Only the start: the build and its rests stay the walk's, so the joins stay seated,
  and `assembly_expand`'s ring about the copy's smallest principal axis is not applied to such
  a ring. The screw is read on the copy placed from with its joined loops open, not on the
  arms a walk swings. The n-copy counterpart of the facing dimer; `legacy_python` keeps the
  walk. TetGI-T ring (three copies, KL120 joins; the fit turns 142.0 deg, rises -4.06 nm): from
  the fit's own radius, 4.02 nm, a compact ring (E 79.23 pN·nm, copies 7.52 nm apart, 1.95 nm
  from the C3 ring rebuilt from 7R6N); from `assembly_belt_radius_nm = 7.5`, 0.60 nm from that
  ring at E 88.83 (the Python prototype's 88.83 from its own 7.5 nm belt), both with the ramp
  stages capped (see `kl_cage_ramp_converge` above). No radius is
  searched. With `assembly_expand` also on (adopted) and no radius set, a ring is relaxed from
  both the belt and the ring about the copy's principal axis and the lowest final energy kept
  (`session::solve_ring_starts`), since each suits a different ring: TetGI-T keeps the belt
  (79.23 against 1,805.8, 39 hard clashes), a five-copy flat-tile ring the principal-axis ring
  (879.69 against 16,754; its join fit turns 90.1 deg, far from 72).
- **`export-pdb --built --start` writes an assembly's start**, where the relax begins (a facing
  dimer at its unsearched 4 nm offset unless `assembly_facing_offset_nm` is set; a ring on its
  belt), built as the relax's first solve builds it; plain `--built` writes the placement the
  rests are read from. The report of a two-stage relax now describes the first stage's start
  (`AssemblyPlan::start_notice`): the final stage's own build places a start from its own
  single copy, which it does not use, and the report had printed that one (the TetGI-T belt
  line read 145.3 deg where the run started from 142.0).
- **Rings are solved exactly symmetric by default** (`assembly_symmetric = true` in the adopted
  set; `legacy_python` keeps it off). An assembly that is not a ring (a lattice, an open chain,
  a join with no counterpart one copy on, or copies no turn carries onto each other;
  `model::assembly::not_a_ring`) is now built and solved without the constraint instead of
  refused, and the report's `symmetry` line says why; the build's ring projection and the
  restraint closure follow the same test, so an open chain gets no closing restraint. The knob
  now rebuilds the case when changed. At the live shaft the 6HB-C dimers' symmetric and
  unconstrained results agree within 1 pN·nm (young facing 0.88 nm from 9ZCC, mature 1.54 nm
  from 9SD9).
- **The propeller shaft is read live by default** (`propeller_live_shaft = true` in the adopted
  set; `legacy_python` keeps it fixed). Each crossover's propeller angle is read about the shaft
  through its two base-pair midpoints at every evaluation, not about a vector fixed in space at
  build, so the term is invariant under a rigid motion like every other term and prices every
  copy of an assembly alike. Against the fixed shaft on the experimental set: C1' rms to 7PTK
  -0.09 nm, 7PTS -0.09, 7PTL 0.00, 7PTQ +0.05; mean distance to the 5HT-B three-tile map +0.02.
  Energies rise 1.5-15 pN·nm on the monomers. The TetGI-T trimer has no propeller records and is
  unchanged (88.827266 pN·nm from the 7.5 nm belt either way).
  - 6HB-C dimers at the live shaft, symmetric against unconstrained from the same start agree
    within 1 pN·nm (young facing 623.1 / 622.3, walk 561.6 / 561.1; mature facing 564.0 /
    563.9, walk 565.2 / 566.0): the unconstrained minima are already symmetric. The young dimer's
    facing arrangement lies 0.88-0.90 nm from 9ZCC with its barrel axis at 29 deg (deposit 31),
    but the walk start's inside-out one (axis 87-88 deg, 1.24 nm) is 61 pN·nm lower; with the
    shaft fixed the symmetric solve had ranked facing lower only because that shaft priced the
    symmetric walk's copies differently. Mature: facing 1.53-1.54 nm from 9SD9, walk 1.62-1.66.
- **A kissing loop's coaxial stems are oriented from the stems themselves**
  (`solve::crossover::KlAxisTerm::from_records`). Each stem's axis was turned to point away from
  the loop by comparing it with the loop's midpoint at build; for an assembly's joining loop, its
  two hairpins in different copies and apart at build, that midpoint can lie beyond a stem's far
  end, and the stem was then read backwards: the formed loop sat 152 deg off its rest, at the
  cap (141.7 pN·nm per loop). The young 6HB-C dimer at the live shaft, whose arms start swung
  diagonally, carried 284.5 pN·nm of it in both joining loops (E 903.8; now 622.3). The axis
  now points from the stem's innermost pair toward its outermost. Loops formed at build read
  as before: the monomers, the mature dimer, the pentagon ring and the young dimer at the fixed
  shaft reproduce to the last digit (563.523908).
- **A ring can be solved exactly symmetric** (`assembly_symmetric`, off; `solve::symmetry`).
  The minimiser's variables are copy 0's coordinates and copy `k` is copy 0 turned `k * 360 /
  n` degrees about one axis fitted to the start; only that turn is imposed, so the radius and
  each copy's tilt and spin relax. Every solve of an assembly's fold runs so, each evaluation
  the whole assembly's energy with its gradient folded back onto copy 0. Joins that do not map
  onto themselves one copy on, and lattices, are refused. The `symmetry` report line gives
  the axis and the gradient asymmetry at the first solve's start, tagged COPIES NOT MODELLED
  ALIKE above 1e-6.
  - The start is moved onto the ring keeping each copy's shape (the mean of the copies
    superposed on copy 0, posed on the mean of the copies turned back), so a start far from
    any ring is not blended into a distorted copy.
  - The reduced pre-solves run from the ring as without the flag, then their result is put
    back on it as the lowest-energy copy's own ring: the domain-bend drive moves each copy on
    its own (one TetGI-T arm ended 6 nm apart from copy to copy). Skipping it instead cost the
    young 6HB-C dimer its fold (717.7 pN·nm; the walk start 7,155).
  - The build moves the start and the phase gate's geometry onto the ring before the gate
    reads them (`CaseOptions::symmetric_ring`), and gives every copy each stretch edge and
    bending triple any copy carries (`ring_close_restraints`): seam, brace and junction
    struts chosen by a threshold or tie on an ideal drawing fell either way by rounding from
    copy to copy. Pentagon ring: 15-30 edges added; the gradient asymmetry at the first
    solve's start falls from 1-3e-5 to 1e-13 or below, and the live-shaft ring ends at 1.3e-10
    (3.3e-3 before). Relabelling the copies of the unconstrained live-shaft ring then leaves
    its energy unchanged to the last digit (it moved stretch by 0.13-0.15 pN·nm). The placed
    copies the rests are read from stay as placed; from the walk start (`assembly_expand =
    false`) their join rests differ from copy to copy and the copies stay not alike (2.2e-3).
  - TetGI-T trimer from flat-belt starts: 7.5 nm gives copies 9.77 nm apart, 0.26 nm from
    7R6N, P9.2 13° off, 0.60 nm from the C3 ring rebuilt from 7R6N (an inferred axis), E
    88.8 pN·nm (abnormal). Results move with the start: 7 nm gives 8.90 nm apart (1.23 nm from
    that ring, E 88.7), 8 and 8.5 nm compact rings (E 149.6 and 1,110). Unconstrained, the
    start on the map ring still relaxes to a lower, compact ring (7.51 nm apart, E 70.05).
  - 6HB-C dimers: the propeller term at `propeller_live_shaft = false` treats the two copies
    differently (asymmetry 0.96 young, 0.44 mature; swapping the copies of the relaxed young
    dimer moves that term from 4.0 to 485.6 pN·nm and no other). Young, facing start: 0.97
    nm from 9ZCC, E 638.1 (abnormal), below the walk start's 657.5 (1.28 nm, axis 90°), the
    reverse of the unconstrained ranking. Mature: 1.54 nm from 9SD9 (E 596.0). With the live
    shaft the copies are alike (5e-10): young 0.85 nm at E 906.6, mature 1.54 nm at 564.0.
  - Pentagon ring: with the shaft fixed at build, the symmetric ring turned 59° about its own
    axis to lower that lab-frame term (803.7-804.9 pN·nm against 912.7 unconstrained), and the
    last stage, started from the turned ring, is not alike again (2.1e-2); with
    the live shaft it lies 0.07 nm from the unconstrained ring (879.7 against 878.6).
- **A solve's thread pool takes at most half the cores** (`solve::pool::workers_for`): the
  minimisation's own thread and its workers together, as a conformer search already does.
  Unchanged from 10 hardware threads up (4 workers); 3 on 8, 1 on 4, serial below. The
  result is bit-identical whatever the count.
- **An assembly's copies are modelled alike.** Three defects made the energy of a ring depend on
  which copy is numbered 0, so a homomeric ring could not relax symmetric: relabelling the
  copies of one relaxed TetGI-T trimer moved its energy from 1,372 to 19,583 pN·nm. Now
  the relabelled energies agree to the last digit (114.939084 pN·nm for all three orders).
  - *Strand capsules stop at strand ends* (`solve::capsule`). `uncovered_runs` joined free
    nucleotides by index, so one 0.3 nm capsule ran from each copy's free 3' end to the next
    copy's free 5' end (10-18 nm across the trimer, 829 eligible pairs) and none from the last
    copy back to the first. Runs, the backbone-gap rule and a strand capsule's parent search
    now stop at `CapsuleData::strand_starts`. This applies to any multi-strand design whose
    strand ends are unpaired.
  - *The join's `a` half is the motif's first half* (`model::assembly`). A join was ordered by
    index, which mirrored the asymmetric 120 deg motif on a ring's closing join alone.
  - *The phase gate reads the loops where the solve starts* (`CaseOptions::phase_gate_at`: a
    supplied start, an assembly's placed start, else the build). Read on the walk placement,
    two of the trimer's three joins kept rungs only (63 of 135 cage edges) through every
    stage. The final crossover stage now starts from the formed loops and cages every join
    whole. Gated loops are listed on the report's `phase gate` line.

  (result) The trimer was relaxed from the default start with nothing imposed.
  - With P6b's loop swapped for a 120KL half and seated (the seating entry below), it relaxes
    three-fold (copy-to-copy turns 119.6/121.1/120.6°) and open (copy spacing 10.4-11.1 nm),
    the arrangement of the C3 cryo-EM map. E 114.9 pN·nm, converged. Each copy sits
    0.44-0.48 nm from 7R6N, with P6b and P9.2 55-67° off.
  - With the P6b stem re-lettered in pyFuRNAce instead, it relaxes three-fold but compact
    (7.7 nm; E 32.3, abnormal).
  - 6HB-C dimers, every join now fully caged (293 edges; 243 on two joins of the young dimer
    and four of the mature one before):
    - Young (type 2): 0.891 -> 0.923 nm mean distance to 9ZCC, now converged.
    - Mature (type 1): 1.486 -> 1.433 nm to 9SD9.
  - 6HB-C monomer build check unchanged: 342.435819 / 10,297 / 4.17e-8 / 0 / 5/5.
- **A cell drawn in pyFuRNAce between carried cells is seated on them** (`seat_drawn_cells`,
  on; `model::cell_seat`). pyFuRNAce places a new cell by its join to one neighbour, and a
  carried cell's dummy ends are the import's nucleotides, so a loop swapped into a carried stem
  could land with its other end nanometres from the stem. The cell is now moved rigidly so the
  frames it expects at its ends (its `dummy_ends` in the `.json`) fit the carried nucleotides
  it bonds to, on position and stacking normal; it keeps its shape, and the report's `layout
  repair` line says what moved. Inert for designs with no carried cells (the 6HB-C build check
  is unchanged). (result) 7EZ0 with P6b's loop swapped for a `KissingLoop120` half: the half
  turned 138 deg, its join steps 0.46/2.33 -> 0.82/0.68 nm, and the half with its closing pair
  is 0.11 nm from the 120KL motif's half (0.66 as drawn). The P6b stem keeps the import's
  orientation (relaxed monomer 0.283 nm C1' RMSD to 7R6N, P6b 0.24 nm), where re-lettering the
  stem in pyFuRNAce turned it 49 deg. In the TetGI-T trimer the seated copy's joins pull P6b
  68-118 deg from 7R6N in each of the three seated starts that relaxed without jamming (E
  177-549; a fourth jammed at E 5,268 with P6b within 22 deg), against 26-51 deg and E 102.7
  for the re-lettered copy: that trimer's agreement rested on the re-lettering's turn. See
  `docs/pdb_import.md`.
- **Tests:** `rnatwine-run/tests/params_rerun.rs` writes its fixture designs once per test
  binary. Each test wrote them into the same directory, which `rnatwine_fixture::scratch`
  clears on the way in, so tests running side by side deleted each other's files.
- **Assembly exports carry the design's sequence.** An assembly's PDB/mmCIF export (relax
  `--pdb` and `export-pdb --built --config`) read one copy's `.top` against every copy's
  nucleotides, found the length wrong, and wrote a random pair-consistent sequence ("the
  design is sequence-degenerate") for every dimer, ring and tube; coarse-site scores were
  unaffected. Each copy now gets the design's letters (`rnatwine_pdb::export::resolve_sequence`).
- **`rnatwine pyfurnace-json --tall-rows`** draws every row at kissing-loop height, so a
  hairpin loop can be swapped for a kissing-loop cell in pyFuRNAce without cutting the
  strand. In a three-line row a four-line `KissingLoop120`/`KissingLoop180` half cut it
  (7EZ0: each such swap cut the 387-nt strand in two). Off by default.
- **An import's locks survive a pyFuRNAce edit.** `rnatwine pyfurnace-json` tags every cell
  with its nucleotides' import indices, letters, locks, measured positions and lock contacts;
  pyFuRNAce keeps the tags through save, load, copy and re-sequencing, and RNAtwine rebuilds
  the locks from them when it reads the edited design's `.json`, caged as measured before any
  drawn cell. A lock with a resized cell is dropped whole (resizing a locked stem releases
  its lock); replaced and duplicated cells drop out of their lock; each lock's report says
  how many sites were carried and why the rest were not. See
  `docs/pdb_import.md`.
- **The rows blueprint draws a stack that branches at a crossover.** A short segment found
  stacked on three neighbours made its whole stack drop out of the rows drawing, which then
  failed (`KeyError`) and fell back to pyFuRNAce's tree drawing (8TVZ). It now keeps the two
  neighbours that continue its helix; 8TVZ draws as rows.
- **An import's lock is caged whatever its span.** `MOTIF_LOCK_MAX_SPAN_FRACTION` (0.3226)
  now applies to drawn cells only: a natural RNA's rigid core covers 37-40% of the molecule
  (7EZ0 144 of 387 nt), and the cap refused it. 7EZ0 and 7R6N under `--cage interactions` now
  cage all five locks (215 and 213 nt, 4 locks / 71 nt before), 3F2Q its one (74 nt). This
  also changes the DEFAULT import of 3F2Q: its 65-nt contacts lock was refused before and is
  caged now.
- **Library aptamers at their deposit's geometry** (`aptamer_motif`, off): iSpinach is caged at
  the free aptamer of 5OB3 wherever a design carries it, the caged nucleotides being 5OB3's
  own interaction lock. See `docs/physics.md`.

- **Imports can lock by interaction network** (`rnatwine import --cage interactions`; the
  default stays `contacts`). H-bonds and stacks are read from the input's atoms
  (`rnatwine_pdb::contacts`), each nucleotide is a rigid body in a (6,6) pebble game
  (`rnatwine_core::analysis::rigidity`), and an interaction module of at least six anchored
  nucleotides is locked one piece per rigid component, so a motif is held where its contacts
  make it rigid and its hinges stay free. Library loops keep their templates. The locks are
  ordinary `locks.toml` entries; the default import is unchanged byte for byte. See
  `docs/pdb_import.md`.
- **Adjust adds unpaired nucleotides anywhere a pair is** (a bulge, for a new hinge). "+1 nt"
  on a paired nucleotide (RNAtwine engine; `rnatwine adjust --edit NT:+1nt`) inserts one after
  it on its strand, drawn flipped out of the helix with nothing else moved; repeated, it
  lengthens the bulge, and -1 nt on its last nucleotide removes it. A saved pyFuRNAce design
  gets the bulge in its `.json` as a one-column cell between the two halves of the split
  Stem, and the replay is now refused unless its sequence is the edited design's.
- **The quick relax says it is approximate.** After an edit in Adjust, the header over the
  view reads `QUICK RELAX ... approximate; Relax on the top bar for the final model`, the
  checkbox is "quick relax (fast, approximate)", and its hover text no longer claims the
  energy lands within 1% of a full relax: from a carried shape it can settle where a relax
  from the drawing does not go. `rnatwine adjust --quick` prints the same reminder.
- **An agent skill for driving the CLI** (`.claude/skills/rnatwine/`): what to run for each
  task, how to read the report, and a helper script for batches, reports, pinned configs and
  C1' RMSD. Claude Code loads it in any session started in a clone; see the README.
- **A final crossover stage.** After the relax, a second relax from its result
  (`xo_stage`, on by default) adds a directional bend at every crossover: each helix bends
  away from the helix it crosses to, about -8.4 degrees, the median of the 36 crossover
  records in 7PTL, 7PTK, 7PTQ and 7PTS (`solve::xobend`, stiffness `xo_bend_k`). The stage
  also rests every propeller record 16 degrees off the drawing (`xo_propeller_offset_deg`) at
  scale 1.5 (`xo_propeller_scale`), and turns the domain-bend drive off. The axis-bend term
  had held the helices straight and parallel at crossovers, where the deposits' helices
  bend and cross at a larger angle. From the drawing these terms pull the young 6HB-C
  conformer out of its basin, so they act once the fold is done. The report gives the first
  stage's energy, termination and iterations; `score` builds the final stage's model.
  (result) C1' RMSD 0.880 -> 0.869 nm on 7PTL, 0.767 -> 0.861 on 7PTK, 1.016 -> 1.162 on
  7PTQ, 1.051 -> 0.963 on 7PTS; 0.233 -> 0.210 nm mean distance to the 5HT-B three-tile map.
- **Seam stacking takes its stiffness roles from the strand.** The twist-dominant and
  bend-sensitive diagonals across a seam were assigned from the order the seam listed its
  pairs, which put the stiff bend diagonal on the twist member at about half the seams; they
  are now read from the continuous strand, as within a stack.
- **The clasp rule softens seam stacking too.** Stacking across a seam at a clasp stem's
  crossover now takes `clasp_scale` with that crossover's other restraints.
- **A dimer joined to itself through one loop both ways starts facing** (`assembly_facing`,
  on by default): the copies on the axis perpendicular to the line between the loop's halves,
  each half toward the other copy's complementary half, in the loop's isomer. Only the start
  is placed so; the build and its rests are the join fit's. The start is cut from one copy
  relaxed with the joined loop formed, in its drawn isomer and with its junctions as drawn.
  The offset between the copies' loops is chosen by the lowest final energy of relaxes from
  3, 4 and 5 nm (`assembly_facing_offset_nm`). (result) The 6HB-C type-2 dimer: axis angle
  85 -> 30 degrees (deposit 31), 1.248 -> 0.891 nm mean distance to 9ZCC; the type-1 dimer
  1.771 -> 1.53 nm C1' RMSD to 9SD9. Three relaxes instead of one for these dimers.
- **The junction-state search has no cap, and skips junctions that would break a closed
  loop.** More than 16 combinations of pivoted junctions next to the joined sites used to fail
  the run. Now a junction whose pivot would open a loop the drawing closes within the copy is
  kept as drawn (the notices name it and the loop), and every combination of the rest is
  solved.
- **The junction-state search runs once, each state through both stages.** The final crossover
  stage used to search again, every state starting from the kept state's relaxed geometry; the
  pivoted states stalled there (E 2-4e4) and each ran to its cap, so a type-1 dimer offset took
  13 minutes and could keep a different state from the first stage's.
- Seven flags (`xo_stage`, `xo_final`, `xo_bend_k`, `xo_propeller_offset_deg`,
  `xo_propeller_scale`, `assembly_facing`, `assembly_facing_offset_nm`), six of them knobs;
  `xo_stage` with `xo_final`, a negative or non-finite stage stiffness, and a facing offset
  that is not a positive distance are refused at load.

- **An assembly of an import exports its loops and locked motifs from the import's atoms in
  every copy.** The import's side files hold one copy's atoms, read where that copy sat in the
  input, but an assembly took the reading frame from its placed copies, which have been
  moved, their arms swung and junctions pivoted; so copy 0's loop and motif atoms were laid
  on the wrong frame and the rest of the copies had none. Each copy now places them from the
  import's own frame. (result) A two-copy dimer of an imported tile: 45 and 49 O3'-P links
  outside 1.5-1.7 A before, all in copy 0, none after; a single design's export is unchanged
  atom for atom.
- **Modified nucleotides are reported as an input patch.** A modified nucleotide read as its
  parent base was a note; it is now an `INPUT PATCHED` line naming each kind and count
  ("370 5MC as C"), since the modification is not modelled.

- **Relax from given coordinates, and score without solving.** `rnatwine relax --start X`
  relaxes from `X` under the model built from the design as always; `rnatwine score
  --coords X` gives the energy, per term, and the report's measures at `X` under the model a
  relax minimises, without solving; `rnatwine map-coords` writes another import's
  coordinates in this design's order (by chain, residue number and parent base), e.g. a
  deposited dimer onto a design imported from one copy. (result) `--start` at the built
  geometry relaxes bit for bit as without it on three designs; a relax's run file scores at
  its energy to the bit.
- **Pseudouridines read the right way up.** A pseudouridine's base frame was fitted by atom
  name, which reverses its stacking direction (its base joins C1' at C5); it is now fitted
  by the uridine places its atoms hold. N1-methylpseudouridine (B8H) reads as U instead of
  as a ligand. (result) A deposit carrying B8H for every U had read as 1,106 nt in 282
  strands with no loops; it reads as 1,460 nt in 2 strands with all 10 loops, its B8H
  stacking with their neighbours.
- **Loops an assembly opens are named.** The junction-state search notes each pivot that
  opens a loop the drawing closes within a copy, and the assembly block lists each such loop
  open in a copy's rest geometry or start. Behaviour is unchanged.

- **An import as a pyFuRNAce `.json`.** `rnatwine pyfurnace-json`, and **Write pyFuRNAce
  .json** in the import dialog and on the Results tab, write an imported design's pyFuRNAce
  blueprint with its kissing loops as kissing-loop cells (180KL, 120KL, and a bKL's hairpin
  cell and branch pairing), with the user's pyFuRNAce. The design is drawn one row per
  coaxial stack, the stacks found by RNAtwine: a kissing loop joins two stacks only when it
  is formed in the input, a stem continues on its row across an interior loop or bulge, a
  formed 180KL inside a row is a `KissingDimer`, and strands between rows are routed between
  them. Where that drawing cannot be made or fails the checks, pyFuRNAce's own drawing of the
  structure is used, and the report says why. Every cell carries the design's coordinates,
  joined as the design joins them, so pyFuRNAce's 3D is the design's (not the rod its drawing
  alone gives). The file is read back and written only if it carries the design's strands,
  stems and loops and pyFuRNAce's 3D export of it matches the design. A loop that cannot be
  written is left out whole and listed.
- **Relaxed coordinates to pyFuRNAce.** **Write relaxed pyFuRNAce .json** on the Results tab,
  and `rnatwine pyfurnace-json <design> --coords RELAXED.dat`, write the relaxed shape as a
  pyFuRNAce `.json`: a pyFuRNAce design keeps its own drawing, an import is drawn one row per
  coaxial stack, and every cell carries the relaxed coordinates. Written only if pyFuRNAce's
  3D export of the file is the relaxed shape. Not for an assembly's relax (several copies).
- **Fixed: Adjust's Save as said "that folder exists" after every save.** The save had
  worked; the name still pointed at the folder it had just written. The name now moves on to
  the next free one, and the folder just written is not reported as taken.
- **Fixed: importing an oxRNA `.top` + `.dat` exited with "origin entry 0 does not read"**
  after writing the design, as the rebuild tried to restore a PDB input's residue numbering.
  A configuration's import has none to restore; its exports keep their own.

- **CI runs only on a published GitHub Release**, not on pushes or pull requests, and the
  executable release workflow (`release.yml`) is removed: the CLI installs with `pip`
  (`wheels.yml`, published to PyPI on a release), and the app is built from a checkout.

- **Import reads stamped bKLs.** A bKL whose loop letters do not pair (stamped from a motif
  template) is read from its context and the drawing: a 180KL hairpin half and a bKL strand
  drawn within 1.5 nm, each the other's nearest (`source = "context"`). Two such bKLs in one
  ROAD design and one in another now import; every other design imports as before. Other
  classes are not read this way (two open 180KL halves of two layers sit as close).
- **Import of designs of 10000 nt or more.** The atom side files numbered residues 1-10000 per
  chain block, so residue 10000 overran the PDB's residue field and moved that line's
  coordinates; the rebuild then failed as too wide for a PDB. Blocks are now 9999
  (`rnatwine_core::io::side_atoms`), and older files read as written, the overrun line
  skipped. An mmCIF input gets an mmCIF rebuild, and so does a model wider than a PDB holds.
  A PDB now holds models up to about 11000 A wide (centred in the columns' range when
  centring on the origin does not fit), where it held about 2000 A.

- **Adjust edits natively** (`rnatwine_core::io::design_edit`), the default engine: no Python,
  no start-up wait, and imported designs are editable. Helix and linker edits follow
  pyFuRNAce's own drawing rules where they need no grid: on a pyFuRNAce design the index map,
  sequence, strands, structure and pseudoknot table are pyFuRNAce's own, and so is the
  drawing for 6HB-C's stem and dovetail edits and for linker edits. Where pyFuRNAce's grid
  order stretches a covalent step (at some crossovers and linkers) the native drawing keeps
  every step. A native save of a pyFuRNAce design writes its `.json`
  through pyFuRNAce when found. The pyFuRNAce engine stays (`--engine pyfurnace`, and a choice
  in the tab). Native edits can take a dovetail to length 0, as pyFuRNAce's own length
  setter can; the pyFuRNAce engine still keeps a dovetail's last pair. A Stem or Dovetail cell
  with its pairing off is editable, and editing it releases its lock, as pyFuRNAce's edit
  turns its pairing on. A lock carried from a pyFuRNAce cell keeps the cell's own shape
  (`coords_nm` in `<name>.locks.toml`), so an edit may move part of it (a kissing dimer's
  halves) and the relax restores it; an unedited working copy relaxes byte for byte as the
  design does.
- **(result)** The rigid-body (domain-bend) drive can no longer bend a helix past what the
  relax can take on. Each stack's bend passes through a soft-knee limiter: exact up to
  10 deg/bp, then saturating smoothly (`x / sqrt(1 + x^2)`) at 15 deg/bp, where ideal
  duplexes still keep every backbone step within 0.86-1.28 of its length. Before, a one-pair
  edit of 6HB-C drove four stacks to 71 deg/bp and its relax failed (E 4330, 2 clashes); now
  it relaxes to E 267.2 with none, and the edited 6HB-C dimer to 431.7 instead of 501.2.
  Designs whose drive stays under 10 deg/bp (the triangle, 27 loops closed or its default
  roles, 3HT) relax exactly as before; 6HB-C (which uses 12.4) moves by 0.005 nm or less
  against 7PTL and 7PTK, and the type-1 dimer is unchanged against 9SD9 (1.771 nm).
- **Quick relax in Adjust**, on by default: the relax after an edit, from the shape on
  screen, skips the start-up stages and runs the final relax on the same model (the flag
  `quick_start`; `rnatwine adjust --relax --quick`). On a +1 bp edit of 6HB-C 5.5 s instead
  of 9.0 (energy +0.19%); on the type-1 dimer 13.1 s instead of 25.6 (+0.88%). A
  junction-state search always runs every stage.
- **The domain-bend drive runs on the standing term threads** (from 1,000 nt), as the main
  relax does: its stages take 30-34% less time, bit-identical (6HB-C dimer, Pentagon ring x5,
  the triangle with either loop set; relaxes 6-10% faster overall).
- **Full atom keeps both geometries**: switching Relaxed / Initial shows the structure
  already built for each instead of placing the atoms again (about 2 kB per nucleotide per
  geometry, 4 kB for both).
- **(result)** A relax from a supplied start measures its gradient ratio against the built
  geometry, as after the start-up stages. Measured against the start, a quick relax from a
  shape already relaxed read as stalled and the curl polish ran to the iteration cap (480 s on
  a 6HB-C tile).
- `quick_start` now applies only to a start the caller supplies: an assembly relaxed from its
  drawing, whose copies are placed as a start of the fold's own, runs every stage whatever
  the flag (with the flag set, the Pentagon ring had relaxed to E 10,265 instead of 701.95).
- **(result)** A relax from a supplied start no longer turns `clasp_isomer_other`'s clasps:
  the start already carries them, and turning it again put each named clasp back in its drawn
  isomer. Only Adjust supplies a start.
- Clippy's default lint set is clean. The two lints that describe choices (index loops in
  the physics code, argument counts on term constructors) are allowed once, with the
  reasons, in the workspace `Cargo.toml`.

## 0.3.0 — 2026-09-30

Changes that move a relaxed result are marked **(result)**; the rest leave every relaxed
coordinate as it was.

### Adjust: length edits, relaxed as they are made

- **Adjust tab** in the app, and `rnatwine adjust` on the command line: add or remove base
  pairs in a stem or dovetail, or unpaired nucleotides in a linker, at the nucleotide
  selected in the view, as many times as wanted. Nothing is guarded: moving the spacing
  between crossovers off 11 bp multiples is how curvature is induced, and the panel states
  the change (e.g. "row 3, crossover interval 22 → 23 bp").
- Edits go through the user's own pyFuRNAce, found at run time (the app's settings,
  `RNATWINE_PYFURNACE_PYTHON`, conda, pyenv, `PATH`); RNAtwine does not depend on it. One
  pyFuRNAce process stays loaded for the session, so an edit on a 720-nt tile takes about
  0.05 s.
- Edits go to one working copy beside the design (`.rnatwine-adjust`); the design is never
  written. Undo steps back one edit at a time; Save as writes a new design folder with an
  `.edits.json` record of the edits made.
- After each edit the relax starts from the shape on screen, carried across the edit, with
  the live view on; the camera follows the structure and keeps the selected pair centred
  (a checkbox turns this off).
- Works with copies, tubes and sheets set up in Assemble: the edit is made to the tile, so
  every copy changes together, each copy's shape is carried on its own, and the relax keeps
  the junction state the last relax chose. Dendrimer growth is refused. On the command line,
  `adjust --relax` relaxes the tile alone and refuses a config with an `[assembly]` block.
- Template motifs (kissing loops, tetraloops, aptamers) are not editable; designs without a
  pyFuRNAce `.json` (imports) are not editable.

### Model

- **(result)** A kissing loop left open by its role no longer pulls its two halves
  together. The bend balance across a loop, and the capsule pseudo-segment and coaxial-chain
  link through it, are now built only for loops that close. Before, the bend balance swung
  an open loop's arms toward each other across the gap (a default triangle's arms closed by
  20–30%). Each half keeps its own braces whatever its role. Designs whose loops all close
  are unchanged; the closed-triangle and Pentagon-ring references were re-recorded.

### Speed

- A relax of 1,000 nucleotides or more evaluates its energy terms on up to four threads
  that stand for the whole minimisation, instead of one. Bit-identical to the serial
  evaluation (each term's buffer is added in the fixed order); 16–20% faster on the 6HB-C
  dimer, the Pentagon ring and the triangle, at up to 1.3× the CPU time. A conformer search
  solving several conformers at once keeps each on one core.

### Output

- `relax --write-dat` and the app's **Write relaxed .dat** now write assemblies (they were
  refused). Each nucleotide's orientation vectors are fitted from one copy as built, after
  its layout repair and in its junction state, onto its own relaxed copy, so a copy's
  placement never enters them.
- A matching `.top` is written beside every relaxed `.dat` (`<out>` with extension `.top`),
  its strands repeated once per copy, so the pair opens in oxView. An assembly's `.top` is
  refused where it would replace the design's own.

### App

- **Relax** leads the top bar as a large button, and becomes **Cancel relax** while a relax
  runs.
- One **Relaxed / Initial** switch: the full-atom view and its PDB export follow it (the
  initial export is named `<name>.initial.pdb`); the separate atoms geometry choice is gone.
- "Ball-and-stick" is renamed **Full atom**.

### Carried from the commits since 0.2.0

- `bcec3b2`: barrel dimers and clasp isomers (swung-arm start, junction stacking states,
  clasp hinges and `clasp_isomer_other`); seam chains entered at their free end;
  progressive helix stiffening (`axis_bend_onset_deg` 2.2); stall kicks.
- `22296cb`: `rnatwine import` for PDB, mmCIF and oxRNA configurations with an
  input-versus-rebuild report and an Open PDB dialog; multi-strand exports read every strand;
  loops and single strands placed from the input's atoms; chain-local capsules; curl polish;
  **(result)** curl 0.1 → 0.05 and propeller 0.25 → 0.15 from a screen against 7PTL, 7PTK
  and EMD-13592; live view through every stage; parallel conformer search with an early
  cut.

## 0.2.0 — 2026-09-27

`a66e3f5`: `loops --tsv` lists every kissing loop for other programs; install notes
corrected. Earlier history is in the git log.
