# Changelog

Versions follow the workspace `Cargo.toml`, and the app bundle and the Python wheel read it
from there. A release is cut by publishing a GitHub Release tagged `v<version>`, which runs
CI and publishes the wheels (`.github/workflows/`).

## Unreleased

- **A loop of any length can be declared on an ideal A-form kissing helix (`kl_family =
  "KEY:aform"`).** The library had families only for loops a deposit describes. A pairing no
  deposit fits, such as seven pairs between a bulge strand and a hairpin loop, was caged on the
  120KL by its length or refused by the bKL classifier, and a loop of more than seven pairs was
  refused for its length. The new A-form family takes a loop by declaration only. Its cage,
  register template and formed test are a duplex join's: an ideal A-form duplex of the loop's own
  length, tested at the default 5°. No stem is welded and no flank caged, and the KL coaxial term
  leaves the loop out, so its stems are held by the elastics and the backbone alone. The
  declaration is read before the length rule, so a loop longer than every entry builds, and neither
  the bKL classifier nor the four-pair context rule reads it. A join through a declared site is
  placed on the same duplex. The PDB export lays the loop as one A-form stack fitted to its sites,
  not a deposit unit. The report adds `aform n` to the units line and `aform units` to the census,
  and the `REMARK 250` loop record reads `aform, n bp, declared`. Nothing else chooses the family,
  so a design that declares none builds and exports as before. *Code:* `kl_library::Family::Aform`,
  `Pick::entry`, `Pick::source`, `duplex_join::aform_refs`, `AFORM_SOURCE`, `CageCoverage::aform`,
  `pipeline::kl_coax_specs`, `rnatwine-pdb/src/aform_unit.rs`.
- **An exported PDB says how each kissing loop was modeled.** The `REMARK 250` records named the
  parameter set but not which family each loop was caged on, so a file could not show whether a
  four-pair loop had been read as an aKL, a hand-in-hand or a bKL. The export now appends, after
  the unchanged parameter records, whether `kl_context_select`, `kl_hih_motif` and
  `assembly_strain_unbraced` were on, the `kl_family` declarations, the `clasp_isomer_other`
  keys, and one record per loop: its family, its pair count and how the family was chosen, or
  why the cage did not reach it. A refused loop stops the build, so no file names one. The
  `.dat` sidecar is unchanged. *Code:* `provenance::kl_lines`, `pdb_remarks_for`,
  `stamp_pdb_file_for`.
- **`ring-scan` relaxes each chain from more starts, and fits the chains to a line.** A chain
  was relaxed from its own placement and from the relaxed ring opened at its closing join. Open
  chains are floppy, so the two starts could settle tens of pN·nm apart, and that spread moved
  the closure strain. Every ring is now relaxed first. Each size's chain also starts from the
  relaxed ring opened at each join, from a chain cut from the relaxed ring one copy larger, and
  from the ring one copy smaller with one copy walked on and cleared along its screw axis. A ring
  whose copies are alike gives one start of each kind. The lowest is kept, and the table adds
  the spread of the starts. The chains' energies are fitted to `n * mu + b`, and the scan
  reports `mu`, the residuals and the closure against the fitted chain as a second column. The
  CSV keeps its columns and appends the new ones. *Code:* `ring_scan::scan`, `ChainStart`,
  `chain_from_ring`, `walk_one_more`, `fit_chain`, `fit_table`, `ScanRow::chain_spread`.
- **The per-copy strain takes the lower of two references, and the references carry no braces at
  their joined sites (`assembly_strain_unbraced`, on by default).** `E_1` was one copy relaxed
  alone from the drawn tile. Such a copy can settle above the copies of the relaxed assembly, so
  the strain came out negative and the report could only call it a lower bound. Each copy is now
  also cut from the relaxed assembly and relaxed again alone from where it sat, one copy standing
  for all when the copies are alike. `E_1` is the lower of the lone copy and the cut copies. The
  report gives every reference, marks the one used, and keeps the lower-bound note only when `E_N
  / N` is below the lower one. The one-copy build had also kept the kissing-loop braces of its
  joined sites (`kl_fixture`, `kl_stem_braces`, `kl_half_rigid`) at the drawn distances, though
  the assembly's caged joins carry none. A cut copy then started far above a copy's share of the
  assembly and relaxed back to the lone copy's pose. The references are now built without those
  braces. The change touches only the strain's reference copies, never a design run: a loop opened
  by its role there keeps its braces, which hold it structured. With the flag off, they keep them,
  as before. The lattice staged template is unchanged, and `ring-scan` skips both references,
  which its table never reported. *Code:* `session::cut_copy_references`, `CopyBaseline::e1`,
  `CutCopy`, `copies_alike`, `Flags::assembly_strain_unbraced`, `CaseOptions::unbraced_kl_keys`.
- **A bulge kissing a hairpin loop in four pairs is caged on the pRNA hand-in-hand motif
  (`kl_hih_motif`, on by default).** The library had no family for the phi29 packaging RNA's
  interface, so such a loop was caged on the aKL by length or, under the context rule, refused.
  The new `hih` motif is the consensus of the five 7JQQ interfaces on the center-of-mass
  footing: 16 sites, the eight kissing nucleotides with the bulge's two flank pairs and the
  hairpin's two stem pairs, and the register's G39-C64 pair. A loop takes it by context where
  one half is a 6-9 nt bulge strand ending in its four kissing nucleotides and the other a 5-7
  nt hairpin loop with at most one nucleotide after its four, or by `kl_family = "KEY:hih"`.
  Either half may come first. The bulge's other unpaired nucleotides stay uncaged, and the
  formed test reads the motif at 7.5°, since the deposited interfaces lie up to 7.1° from the
  consensus. The import reads such a loop as class `hih`, and `--site` may name the bulge
  strand's kissing nucleotides. The PDB export writes it as 16 residues of 7JQQ, half by half,
  and the report adds the units where any. Loops of other shapes are unchanged, and with the
  flag off every result is as before. *Code:* `Flags::kl_hih_motif`, `model::hih_motif`,
  `kl_library::HIH_ENTRIES`, `kl_context::is_hih`, `MotifRefs::twist_tol_deg`,
  `rnatwine-pdb/src/hih_unit.rs`, `assets/hih_unit.pdb`.
- **A loop of four pairs or fewer takes its motif from where its halves sit, not from its
  length (`kl_context_select`, on by default).** The library chose a kissing-loop motif by pair
  count, so every four-pair loop was caged on the aKL template without a notice, whatever its
  halves' context. A bulge kissing a hairpin loop, or a bulge without the aKL's A-minor tail,
  took the aKL's antiparallel-parents geometry. The build now reads each half's unpaired run on
  the stems, as the import's context rule does, and cages a loop on the aKL only where both
  halves lie in an aKL bulge: a 9-nt strand between same-direction runs of four or more pairs,
  one unpaired nucleotide, the four kissing nucleotides and the 4-nt tail that holds the A-minor
  run. A loop no four-pair family fits is refused with both halves' shapes, and
  `kl_family = "KEY:aKL"` declares a family for it. The placement walk chooses a join's register
  template the same way. Loops of six and seven pairs, and bKLs, are unchanged. All 45 four-pair
  loops in the drawn designs checked sit in aKL bulges on both halves and keep the aKL. With the
  flag off, every result is as before. The report gains a `four-pair loops` line. *Code:*
  `Flags::kl_context_select`, `Flags::kl_family`, `kl_library::select`, `kl_library::ContextGrid`,
  `kl_context::is_akl_half`, `build_case_from_inner`, `assembly::join_geometry`.
- **Code outside `assembly_ui` builds a `Layout` from its `Default`.** Tests and tools wrote out
  every field of `Layout`, so the `reversed` field added for sites joined in opposite directions
  had to be added at each of them, the development tests included. They now set only the fields
  they mean and take the rest from `Layout::default()` (one copy, a ring, nothing promoted), so
  a later field reaches them through one place. Behavior is unchanged: the change is to test
  code, with one new test pinning the default. *Code:* `assembly_ui::Layout::default`,
  `rnatwine-run/tests/assembly_config.rs`, `rnatwine-run/src/tests/assembly_ui.rs`.
- **A duplex join between copies can be stacked across its two nicks, as the same duplex drawn
  in one design is (`assembly_join_stack`, off by default).** A sticky end or an inverted cap
  continues a stem on each copy. The join is modeled as a helix of its own, so neither nick
  takes a seam, and the twist, curvature and axis-bend terms stop at each nick. With the flag
  on, each such join is one more segment with a seam at each nick, which takes a design seam's
  members (both diagonals and the missing bending triples), and the three terms read the runs it
  merges. Every record across a join rests where the join is seated. A join the phase gate reads
  open where the solve starts, as a ring or tube closure often is, waits unstacked with its cage,
  and the final crossover stage stacks it once formed. A seated two-copy join gives the same
  model as the duplex drawn in one design with two nicks. The flag is off by default because
  closed tubes regress with it on: they relax to higher energies, and some end far from a
  minimum. With it on, two-tile sticky-end dimers at 6 to 8 bp take 2 seams per join, the energy
  rises by 0.17-0.57 pN·nm to 122.27-122.70 pN·nm, and hard clashes fall from 0-1 to 0.
  Three-tile forks rise by 0.55-0.75 pN·nm to 183.70-183.95 pN·nm with 4 seams, and their 1-2
  hard clashes fall to 0. Six-tile chains of 6-bp joins rise by 0.86-3.06 pN·nm to
  367.24-369.49 pN·nm with 10 seams, their 4-5 hard clashes fall to 0, and both stop at the
  iteration cap. With 6-bp joins, twelve- and sixteen-tile tubes rise from 740.7 to 804.2 and
  from 997.2 to 1,054.4 pN·nm, and their 14 and 18 hard clashes fall to 0. The eight-tile tube
  of 8-bp joins rises from 492.4 to 926.9 pN·nm, and its 4 hard clashes fall to 0. The
  eight-tile tubes of 6- and 7-bp joins end far from a minimum (6,714.1 and 4,114.5 pN·nm
  against 493.5 and 1,117.0, grad ratio 7.8e-3 and 2.3e-2), because their final stage, which
  stacks the closing joins, starts far above the relax's result and its line search stops
  early. The 7-bp tubes of twelve and sixteen tiles, already far from a minimum, end higher
  (92,310.7 and 153,230.3 against 46,150.9 and 33,929.7 pN·nm). With the flag off, every result
  is as before, and with it on the report gains a `joint seams` line. *Code:*
  `Flags::assembly_join_stack`, `stacking::DuplexJoint`, `joint_seams`, `seated_frame`,
  `pipeline::JointStack`, `joint_stack`, `elastic::append_bend_triples_rested`.
- **A join on the plain duplex register builds on an A-form duplex of its own length.** A sticky
  end or an inverted cap pairs as one continuous duplex, yet its cage, register template and
  formed test came from the kissing-loop library, which describes loops of 4, 6 and 7 bp. Joins
  of 8 to 10 bp were refused ("the motif library has no template for a 9-bp loop (it describes
  4, 6, 7 bp)"). A 7-bp join took the 120° loop's cage, whose rung target of 10.398 Å held the
  duplex wider than A-form (10.221 Å). Such a join now takes all three from an ideal A-form duplex
  of its own length, made by the generator the stems' rests come from. Two-tile sticky-end dimers
  now relax to 122.1-123.3 pN·nm at 6 to 10 bp, against 222.7-223.2 pN·nm at 7 bp and a refusal
  at 8 to 10 bp before, with the join formed and at most 1 hard clash. Six-tile chains relax to
  366.3-366.4 pN·nm at 6 to 8 bp, against 869.7-871.0 pN·nm at 7 bp before, and an eight-tile
  tube of 7-bp joins falls from 2,234.1 to 1,117.0 pN·nm. Closed tubes of 8- to 10-bp tiles now
  build, but only the eight-tile 8-bp tube relaxes (492.4 pN·nm). The others end between
  21,865.7 and 1,121,070.3 pN·nm with 2 to 71 hard clashes. Relaxes descend further before the
  line search ends, so they take longer (dimers 15-64 s against 12-19 s, six-tile chains
  225-1,587 s against 19-46 s). Kissing-loop joins are unchanged, and the weld notice now names
  such a join as a duplex join. *Code:* `model::duplex_join`, `build_case_from_inner`.
- **A half-declared aKL connector's arm is now braced on every copy, joined or not.** The
  dot-bracket cannot pair a self-complementary aKL core with its own copy, so such a connector is
  declared on one side only. On a lone tile, and on every copy of an assembly that did not join it,
  its nine-nucleotide bulge was left free, while the declared aKL halves beside it were held as
  thirteen-nucleotide units. A joined site already took the aKL entry's cage, register and formed
  test, with both arms braced, so joined sites are unchanged. Each half-declared four-nucleotide core
  in the aKL bulge shape is now braced as an open declared loop's halves are. Runs that join the
  site on every copy are bit-identical. The energy rises by 4.7 pN·nm on a lone tile and by
  7.3-8.8 pN·nm per copy where an assembly leaves the site unjoined, and designs without such
  a site are unchanged. *Code:* `kissing_loop::akl_arm_units`, `akl_site_cores`,
  `add_kl_half_rigid`.
- **The aKL export template covers the G/GGA and G/UGA platforms.**
  The exporter matched an alpha kissing-loop arm only when its bulge closed with AAAU or CAAU.
  Arms closing with GGAU or UGAU got no template unit, so their bulges were written from the
  imported atoms. All four platform tails now take the template, built on the AAAU model's tail
  backbone with the design's own bases threaded on. The coarse model, based on atoms only, still
  braces aKL arms on topology and remains unchanged. (result) The two three-helix strips on those
  platforms, as built, place 6 of 6 arms (0 before) across 54 nt, with nucleotides numbered from
  input atoms 67 -> 13, and a worst anchor fit of 1.751 Å as on G/AAA. Backbone in-tolerance
  stayed at 1.0000, with median O3'-P of 1.600 Å and 0 defects, unchanged.
  *Code:* `akl_unit::AKL_CLOSING_TAILS`.
- **`ring-scan` now accepts sites joined in opposite directions.** A layout can join neighboring
  sites the other way round from each other. For example, loops 1-3 join copy k to copy k + 1,
  and loop 6 joins copy k + 1 to copy k with its forward half on the other edge. Such a layout
  relaxes as a chain and as a ring, but `ring-scan` used to refuse it, reporting that it `needs an
  [assembly] whose joins are a ring or a chain ...`. Each site's direction is now read from its
  first join and kept when the layout is rebuilt at another size, including the ring's closing
  join. The app keeps this direction when it loads such a file. A site joined both ways round is
  still refused.
  *Code:* `assembly_ui::Layout::reversed`, `infer`.
- **The tool now labels handedness for a supplied start and for a relax result.** Before, only
  the `flipped steps` count among the measures showed either direction, with both directions
  pooled together. `relax --start` now reads the start against the build before solving and
  prints a `start handedness` line. That line is a `WARNING` naming the start's stacked steps
  that are left-handed where the build is right-handed, giving segment, copy, and pairs as
  `flipped steps` names them, or it states that there are none. After any relax, a result that
  ends with steps left-handed where the build is right-handed carries a `handedness LEFT-HANDED`
  line beside its termination, naming them. (result) A particle start trapped at E 499.894465 is
  warned at segment 11 before solving and labeled at segment 3 (pairs 74:339 to 76:337) after.
  The energy and the other metrics are unchanged.
  *Code:* `report::FlippedStep::to_left`, `StepHandedness::new_left_lines`,
  `session::start_handedness`.
- **A unique partner longer than a site's own palindrome is its partner.**
  The half-site verdict tested self-complementarity before the partner search, so a sticky end
  whose letters contained a short palindrome read as that palindrome. For example, 9-nt sticky
  ends containing UGCA became a 4-bp self-complementary site, and a join paired 4 of their 9
  bases. Now exactly one other site pairing more bases than the loop's own palindromic run wins
  the verdict. A palindrome stays the verdict when no partner pairs more bases, as with identical
  palindromic sites or a partner no longer than the palindrome.
  *Code:* `pyfurnace_pk::classify_unpaired`
- **A run's threads can be capped.** The `RNATWINE_THREADS` variable capped only the PDB
  export. A solve of 1,000 nucleotides or more ran up to `POOL_WORKERS` (4) term workers
  beside its own thread. A single evaluation of 4,000 or more used a thread per term, and a
  junction-state search ran up to half the cores of conformers side by side, with no way to
  bound any of them. The variable, or `--threads` (which wins over it), now caps all four:
  the solve's own thread with its workers, an evaluation's term threads in rounds, the
  conformers at once, and the export's workers. A cap of 1 is serial. Results are
  bit-identical with and without a cap, since the pool adds every term's buffer in the
  serial order whatever the worker count. Only the wall time changes. (result) Two tested
  designs relax to the same report and state, with byte-identical output, across these cap
  settings.
  *Code:* `solve::pool::thread_cap`, `set_thread_cap`, `--threads N`.
- **The KL coaxial term restrains kissing loops only.** It previously built a `stemA | KL |
  stemB` record at the KL rest for every loop. An alpha kissing loop, with four pairs and arms
  side by side with no coaxial stack, and a join on the plain duplex register, a sticky end
  under `assembly_join_duplex` with an inverted cap, each carried one such record. Each record
  saturated at the cap, a constant 141.7 pN·nm per interface (3.4 kcal/mol x 6.9477 x
  `kl_coaxial_scale` 6), and no relax removed it. This biased ring-versus-chain closures and
  made assemblies with different interface counts incomparable. Both cases are now skipped, and
  the seam stacking takes their stem runs. The record's stem walk stops at a strand end instead
  of stepping into the next strand's nucleotides by index. 180KL, 120KL and bKL records are
  unchanged. (result) An eight-copy chain of a three-helix alpha-KL strip with seven interfaces
  of aKL joins went from E 5253.927736 to 4265.998811 (kl_coax 992.341675 to 0.276536), 2,813 to
  2,496 iterations, grad ratio 3.36e-5 to 1.30e-5, hard clashes 10 to 11, with 37/37 loops
  before and after. A sticky-end tile dimer on the duplex register went from 266.855612 to
  125.103452, its energy with `kl_coaxial` off. A six-copy ring joined through a 120KL stayed
  identical at 3151.031963, 1,626 iterations.
  *Code:* `crossover::kl_coax_restrains`, `pipeline::kl_coax_specs`, `AssemblyPlan::unstacked_loops`.
- **The sequence and structure line readers now index multi-strand designs by nucleotide
  instead of by character.** An assembly's dot-bracket notation carries a `&` between copies,
  and a multi-strand design's `Sequence:` and `Structure:` lines break at each strand junction,
  while loop ranges are nucleotide indices. These readers previously indexed the lines by
  character, so everything after a `&` was read one nucleotide early per separator. bKL joins
  in every copy of an assembly now reach the branched-loop motif. Before, only joins whose
  halves sat in copy 0 did so, and the others stayed on the KL motif with the output
  `classified as a bKL but LEFT ON THE KL MOTIF`. A half-declared site after a separator now
  gets the sequence verdict and class of its own letters. Before, a uniquely partnered sticky
  end could read `sequence undetermined` or `no complement`, and `partner in the structure`.
  The break test now cofolds the loop's own halves, and `classify_loops` checks ranges against
  the nucleotide count. Single-strand designs are read exactly as before. (result) Some designs
  relax and export identically. Other designs stop printing spurious `LEFT ON THE KL MOTIF`
  lines for their joins, and their energies stay unchanged.
  *Code:* `pyfurnace_pk::half_context`, `pk_helices_from_structure`, `classify_unpaired`,
  `nucleotides`, `klbreak::tile_sequence`, `classify_loops`.
- **Assembly starts are cleared of copies passing through each other.** A lattice whose start
  overlaps raises its start radius (`inflate`, a sheet its in-plane spacing) in steps of 0.05
  up to 3.0 until no copy overlaps another, keeping the lattice steps and tile orientations. A
  walk start (chains, strips, branched layouts) moves each copy that passes through an earlier
  one, with the copies placed from it, along the screw axis of its pose on the copy it was
  fitted to, in 0.25 nm steps up to 20 nm. Only the start moves, and the build and its rests
  are the join fit's, so the moved joins start open. Ring starts and facing dimers are not
  cleared, and a start that overlaps nothing is unchanged to the bit. The report gives a
  `start clearance:` line for each start cleared. (result) Of 52 reference setups re-run, the
  49 whose starts were clear or are ring or facing starts relax identically in energy,
  termination, iterations, gradient ratio, hard clashes, and loops formed. The three chains
  whose walk starts passed through each other change: two end lower with no more clashes than
  before, one from 17 hard clashes to 0, and one ends lower but stalls harder, with gradient
  ratio 0.77 against 3.4e-3 and 234 hard clashes against 167. A tube of three tiles around
  clears at x1.30 and converges with every loop formed. A tube of six around needs x2.50-2.75
  and stalls from there.
  *Code:* `lattice::clear_start`, `assembly::clear_walk`, `inflate`.
- **The start overlap leaves out a join's own contacts.** A pair with one nucleotide in
  each half of a join, each half widened by two nucleotides, is now recognized as the seated
  loop and not as two copies passing through each other. For a seven-pair loop, its flank sits
  0.52-0.58 nm from its partner's half.
  *Code:* `JoinHalves`, `JOIN_CONTACT_FLANK_NT`.
- **A lattice run reports the start it relaxed from.** The final crossover stage builds its
  own start from its own staged copy, but it does not use that copy. The `lattice start:`,
  `start clearance:`, and `start overlap:` lines now come from the first stage's start
  lines. Before this change, a tube's report described the final stage's unused start,
  which had a different tile step and overlap count.
  *Code:* `AssemblyPlan::start_lines`

- **Blueprint builds no longer share a temporary folder.** This change was made because two
  builds with the same file stem running in one process, such as an import and a build in the
  app or tests running in parallel, wrote the same request and result files. One build could
  then read the other's drawing. Each call now gets its own folder, so the files stay
  apart.
  *Code:* `blueprint::write_request`
- **Test fixtures now get one folder per test.** Two tests building the same fixture in
  parallel shared a folder, and one could read the other's half-written design. This caused an
  intermittent `k_stack_scale` selector failure in the `axis_bend_ramp` test.
  *Code:* `rnatwine_fixture::scratch`
- **The model now asks for an explicit role on any loop that has no default closing or
  joining rule.** The team adopted `loop_roles_default = "ask"` as the new default. A loop
  drawn closed within 4.15 nm (`CLOSE_LOOP_NM`) closes automatically, and a loop that a join
  uses joins automatically. Any other loop has no default, so every build now refuses until
  it is decided. Every build type (relax, adjust, ring-scan, score, export-pdb, validate,
  A/B, growth, and the app's solve, lattice and growth) refuses with `UndecidedLoops`. It
  names each loop by key, pairs, halves, and drawn distance, and offers three ways to decide:
  the new `--role KEY=ROLE` flag, now on every build command, `[loops]` in `--config`, or
  `rnatwine loops <design> --role k=r --save`. The `"drawn"` setting keeps the drawn-distance
  rule, and `"close"` keeps the legacy close-everything rule. (result) Over 42 designs and
  708 loops, 68 loops in 23 designs are undecided as lone tiles, and under the 67 manuscript
  configs one remains undecided. Loops joined as `open` relax the same as before, and one
  loop that was closed before is now joined instead, with its eight-copy strip reading
  10495.934465 (62/62 loops) for 11832.537798 (64/64).
  *Code:* `loop_roles_default = "ask"`, `model::loop_roles`.
- **Rings start from the chord radius too.** The belt's radius `r_fit sin(turn / 2) / sin(pi
  / n)` keeps the join fit's copy-to-copy chord at n copies. With no radius set the ring-start
  search relaxes the belt at the fit's radius, the belt at the chord radius (skipped within
  1 % of the fit's), and the ring, keeps the lowest, and reports all three (`ring starts
  relaxed`; `ring-scan`'s `start` column and CSV columns). (result) A trimer case relaxed to
  72.092940 from the fit's radius (3.92 nm) and 70.085490 from the chord radius (4.32 nm),
  keeping the lower value. A C3 ring rebuilt from 7R6N relaxed to 2.17 nm (1.71 before), with
  copies 7.54 nm apart (7.95). For 23 ROAD ring sizes, 18 land within 1 pN·nm of the
  separately run starts, 4 land lower, and 1 lands higher, with the lowest-closure size of
  every tile unchanged.
  *Code:* `assembly_belt_chord`, `BeltRadius::Chord`, `chord_radius_nm`.
- **Seven-pair loops export as the 2BJ2 core.** The core uses the 18-nucleotide core of PDB
  2BJ2, which is 1BJ2's minimized average, with each half fitted on its own sites that carry the
  motif's rest, so a loop at rest is written as the deposit. Six pairs keep the library unit, and
  any other count uses the in-order fallback, with the report counting each as `kissing-loop
  units: 6-bp n, KL120 n, fallback n`. An imported design's own loop atoms replace a core only
  where it still sits as read. (result) On identical coordinates, three cores read 0.77-0.83 Å
  backbone rms from 2BJ2 (4.10-4.16 before) with loop C1'-C1' distances of 10.08-10.79 Å
  (8.71-14.27), and ten cores read 0.81-0.89 Å (1.78-1.87) backbone rms with 10.06-11.18 Å loop
  distances. Backbone in-tolerance measured 1.0000, median O3'-P was 1.600 Å, and both had 0
  defects, unchanged, with no heavy-atom pair under 2.2 Å at any core.
  *Code:* `kl120_unit`, `assets/kl120_unit.pdb`
- **The importer locks crossing helices with two or more consecutive Watson-Crick pairs at their
  imported geometry.** A crossing helix that no loop takes, with fewer than four pairs or
  released as fitting no kissing-loop class, could carry two or more consecutive Watson-Crick
  pairs and remain unrestrained. Tetrahymena P14 (G44-C170, C45-G169 between L2 and L5c) was
  dropped from a 7EZ0 import, its nucleotides free and the P2 arm unrestrained. Such a helix is
  now locked at its imported geometry together with the two unpaired runs it joins and their
  closing stem pairs, unless a lock already holds it whole. P14 is now a 17-nt lock carried by
  the blueprint, and the report lists every crossing helix not taken as a loop as `locked` or
  `free`. (result) Over 55 structure inputs imported with the default caging leave pairs and
  loops unchanged everywhere, and locks change in 8. P14 is locked in 7EZ0, 7R6L, 7R6M, and
  7R6N, and 7R6N also locks P13 at 6 pairs. The two 6-pair crossings of 8BTZ, in both PDB and
  mmCIF form, which the report said were locked, were not. Two 2-pair crossings in the ROAD
  model imported without its dot-bracket also changed. A 2-pair contact between the two P4-P6
  molecules of 1GID was joined to a ligand-pocket lock. Imports with a dot-bracket (every ROAD
  design in use) and with `--cage interactions` (7EZ0, 7R6M, 7R6N, 1GID, 8BTZ checked) are
  unchanged.
  *Code:* `import::crossing_locks`, `LOCK_CROSSING_MIN_WC`.
- **Retyped residues keep their phosphate oxygens.** O1P and O2P were read as base atoms and
  carried with the replacement base. A retyped graft or imported residue wrote them off its
  phosphate, beside the template's own. They are backbone now.
  *Code:* `place::retype_in_frame`
- **The new `ring-scan` command relaxes one join layout as a ring and as an open chain of
  each size.** This lets the tool report the closure strain `E_ring - E_chain` per size, in
  pN·nm per copy and in kT at 4.28 pN·nm, optionally to `--csv`. The chain is relaxed from its
  own placement and from the relaxed ring with the closing join removed, and the lower value is
  kept. From its own placement, an open chain can wind into itself and relax above the ring. For
  example, one six-copy chain read 6082 pN·nm from its own placement and 3279 pN·nm from the
  ring. (result) Among four in-plane tiles, the five-copy tile ring closes at 61 kT against
  138-192 for 3-4 copies. The three 3H rings read 26 kT at six copies (3-5: 33-141), 77 kT at
  eight copies (5-7: 61-109), and 13 kT at five copies (6: 11; 3-4: 21-184).
  *Code:* `ring-scan`, `rnatwine ring-scan <design> --config <ring or chain> --sizes 3-8`,
  `ring_scan`, `--csv`.
- **The Strip topology joins copy `k` to copy `k + 1` through each named site, alternating both
  ways, for a tile whose two connectors point different ways.** This folds a head-to-tail chain
  back onto itself, forming an alternating 2-fold strip. (result) The eight-copy strip from
  `sites = ["1", "8"]` writes the same 14 joins written by hand and relaxes identically, with
  energy 11832.537798, converged, and 64/64 loops.
  *Code:* `[assembly.strip]`, `model::assembly::strip_joins`
- **Every assembly reports its start overlap.** This counts nucleotide pairs from different
  copies that fall within the clash distance (0.60 nm) at the point where the relax starts,
  listing the worst copy pairs first. The eight-copy strip from the drawn tile starts with
  none and converges (the relax-first start that stalled at 13,542 was not measured this way).
  *Code:* `model::assembly::start_overlap`
- **Every assembly starts from the drawn tile.** No copy is relaxed before placement, so the walk,
  the facing search, and the ring and belt starts all read the design's own tile, with a clasp
  named `clasp_isomer_other` turned 180° on it, called `isomer_start`, and every copy is cut from
  it. The single copy relaxed for the per-copy strain figure is now the only one relaxed, and
  turning that setting off skips its solve. The `assembly_reference` template and the lattice
  `folded` template are retired, and a lattice keeps the staged tile as its default start
  instead. The 72-tile tube from the drawn tile was still at E 38,284 (gradient 1.05e7) when
  stopped at 3,800 s. From the staged tile it formed all 276 loops (E 23,457, 2 hard clashes) in
  3,158 s. (result) Against the 2026-10-09 set, one ring energy moved 79.224451 -> 72.092940 and
  converged, ending 1.53 -> 1.71 nm from a C3 ring rebuilt from 7R6N with copies 7.95 nm apart. A
  type-1 dimer moved 566.133599 -> 566.128752, abnormal, and ended 1.50 -> 1.51 nm from 9SD9. Its
  type-2 case moved 679.677258 -> 679.096349, converged, and ended 0.84 -> 0.82 nm from 9ZCC by
  shape, with barrels 11.97 nm apart at 3.6°. The dimers' copies start 0.56 and 0.71 nm C1' rms
  from the drawn tile (relax-first 1.15 and 1.11), with their cores within 0.006 nm. A trimer
  case moved 6858.410922 -> 6693.346246, both converged, with 0 clashes, 74/74 loops, 1283 ->
  1178 s. A five-copy tile ring through its `--site` connectors moved 5525.74 (converged, 5
  clashes, 0 flipped steps) -> 5455.38 (abnormal, 5, 0). The earlier workaround through
  connectors bracketed as loops read 7245.39 (abnormal, 20 clashes, 20 flipped steps). An
  eight-copy strip moved 13541.78 (stalled) -> 11832.54, converged. Single tiles are unchanged.
  *Code:* `model::assembly`, `clasp_isomer_other`, `isomer_start`, `assembly_strain_report`,
  `assembly_reference`, `folded`
- **A loop apart at the start gets rungs only, whether within a copy or a join.** The
  gate had read a hinge test as well, so a loop drawn open within a tile and a join
  between copies were caged differently from the same distance. It now reads only
  whether the loop's halves meet where the solve starts. (result) From relax-first
  starts, the three five-helix tiles moved 256.524 -> 256.560, 258.335 -> 258.093, and
  743.43 -> 743.26. The type-1 dimer moved 566.134 -> 566.371 (1.50 -> 1.54 nm from
  9SD9), and the type-2 dimer moved 679.677 -> 679.420 (0.84 -> 0.82 nm from 9ZCC).
  Every loop forms under both.
  *Code:* `model::build`.
- **After the relax, the model tests each closed loop for release in a warm re-relax and
  leaves it open when that frees more elastic energy than its free energy of formation.**
  A loop is released, not reopened by its role. Release keeps the loop built and caged as
  closed, removing only the coupling across its two sides. By-role reopening instead returns
  the stem ends to their built rest lengths. By-role reopening by itself costs 26-32 pN·nm of
  stretch, which makes every release negative.
  Free energy of formation equals `|dG| x 6.9477 pN·nm` per kcal/mol. `dG` comes from the
  export's `E`, otherwise from ViennaRNA's `RNAcofold` on the two halves with one flanking
  base each, otherwise from an assumed -6 kcal/mol, marked as assumed.
  A placeholder site, where the halves are not Watson-Crick complementary, always takes the
  assumed energy instead of a cofold value.
  On an exactly symmetric assembly, a loop is tested in every copy at once against `n x |dG|`,
  unless `kl_break_per_copy` tests copies on their own.
  Changes are made one at a time per round, largest margin first, and a broken loop may
  re-close.
  The report lists each loop's release, free energy, ratio, state, the release by term, and
  its stems' largest kink before and after.
  Entropy is not part of the comparison.
  (result) Calibrated on the deposited set, where every loop is formed (`kl_break_dg_scale` =
  6), release/|dG| reads 0.24-1.60 across most of the calibration set, and the young isomer's
  clasp loop reads 5.25 (its next 2.51), which holds for hours before re-forming.
  At a scale of 6 that loop still holds, 44 pN·nm from breaking.
  The five-copy tile ring and the three published 3H rings break nothing (largest ratio 1.62).
  The test adds 5-60 s to these runs.
  *Code:* `kl_break_test` (off by default), `analysis::kl_break`, `klbreak`,
  `kl_break_per_copy`, `model::kl_release`, `kl_break_dg_scale`.

- **The analysis adds `flipped steps`, a handedness check on every stacked base-pair step.**
  The check is a report check and not an energy term, computing the sign of `det[r_j - r_i,
  r_{i+1} - r_i, r_{j-1} - r_i]` per step at the build and at the scored geometry. It counts the
  steps whose sign changed and names their segments, by copy for an assembly, and is printed on
  `relax` and `score` beside the clashes, carried by the A/B row and table. On the relax-first
  five-copy tile ring of 2026-10-10, 20 of 1255 steps flipped, 4 in one stem of every copy, and
  from the drawn start, 0.
  *Code:* `flipped steps`, `analysis::report::step_handedness`.
- **An imported site whose sequence does not decide a partner can now be joined instead of
  refused.** Previously such a join, naming a half-declared site with placeholder letters,
  several equal partners, or no complement, was refused as undeclared. Now it pairs the whole
  declared range against its partner's, as a declared loop of that length would, and the
  assembly notices say so. A `--site` key of digits alone is now written `x<digits>`, so
  ROAD's bare connector symbols stay apart from loop keys. (result) A five-copy tile
  ring joined through its six `--site` connectors relaxes to E 5525.735028, converged, 5 hard
  clashes, 45/45 loops, no flipped step. The same ring joined through connectors bracketed as
  loops in the dot-bracket reads 7245.389944, abnormal, 20 clashes. That workaround also
  lists the connector nucleotides as base pairs in the single copy's `_forces.txt`, so its
  free-copy energy differs (1487.1 against 1001.4 pN·nm) and so does the relax-first start.
  *Code:* `model::assembly::replicate`, `_forces.txt`.
- **A stamped loop is settled by the drawing at import.** A loop half with several equal
  sequence partners was previously listed as ambiguous. Now the run drawn closed, with
  halves' centroids under 1.0 nm, is taken when no rival run is also closed, its rivals are
  dropped, and the choice is reported. The 13 ROAD tiles imported without a dot-bracket now
  find every internal loop that the dot-bracket import finds, with 12 settled on 6 tiles.
  *Code:* `io::infer::settle_by_drawing`.
- **RNAtwine reports untrustworthy imports before it attempts to solve them.** An import
  whose rebuild keeps more than 50 severe atom clashes per 1000 nt, with helices drawn
  through each other, is flagged because such clashes mean the rebuild cannot be trusted.
  The import prints `UNTRUSTWORTHY INPUT`, records it in the manifest's `[rebuild]` table,
  and every later `relax` of the design repeats it before the solve. Clean rebuilds read
  0-13 per 1000 nt, while the one ROAD build that interpenetrates reads 529.
  *Code:* `import::untrustworthy_input`.
- **The `KissingLoop::stiffness_pn_per_nm` docstring named the wrong value for
  `K_KL_PHYSICAL`.** The docstring stated 60 pN/nm for this constant. `K_KL_PHYSICAL` is set to
  3.0e4 pN/nm.
  *Code:* `KissingLoop::stiffness_pn_per_nm`, `K_KL_PHYSICAL`.

- **Every join between copies now travels at build, matching how joins through a declared loop
  already behaved.**
  The placement walk closes the joins it seats copies by and leaves only a ring's last join
  open. A ring joined through two half-declared sites, where copy k's site joins copy k + 1's
  other site, previously had two joins treated as formed at build and one as travelling. The
  copies were not modeled alike (gradient asymmetry 0.29) and the ring stalled at E 569.9
  pN·nm. Every join now travels and the report counts it so. A ring through two half-declared
  sites now relaxes to E 80.44 pN·nm, converged, 1.90 nm from a reference ring rebuilt from
  7R6N (copies alike to 2e-12). Through one declared loop it is unchanged (79.224451, 1.53 nm),
  as are the dimers (566.133599, 679.677258). The remaining difference is the start: arms
  through a declared loop are swung open before the copies are placed, half-declared ones are
  not.
  *Code:* `model::build::is_join`
- **The app opens in dark mode regardless of the system theme.** A light / dark switch leads the
  top bar.
  *Code:* none named.
- **A loop joined between copies is no longer treated as a clasp when clasp joins are turned
  off.** A `clasp_scale` of 0.01 softens a clasp's hinge so a loop pulling shut within a copy
  can drag its junction into the conformer it needs. A joined loop pulls nothing through its
  own tile, so softening it only freed the arms that set how the copies sit. The effect on
  each case depends on its design and ramp protocol, as recorded case by case. The change is
  inert with `clasp_scale = 1` and for one copy.
  *Code:* `clasp_joins`, `clasp_scale`
- **An assembly's stiffness-ramp stages run to convergence, with `kl_cage_ramp_converge` on and
  `legacy_python` off.** Every stage of every assembly had stopped at `CAGE_RAMP_STAGE_MAXITER`
  (3000 iterations), so where a stage stopped, and the minimum the final relax reached, depended
  on how far the copies started from closing. Converged, the 2026-10-09 assemblies relax lower:
  a type-1 dimer goes 564.03 -> 563.85, 1.54 -> 1.50 nm from 9SD9, and a five-copy tile ring goes
  879.46 -> 879.14 (a test build whose stages stopped below 200,000 iterations). The type-2 dimer
  relaxes lower but further from 9ZCC: 623.11 -> 620.98, its facing search keeping 3 nm instead
  of 5 nm, 0.88 -> 1.18 nm from 9ZCC by shape (barrel spacing 10.6 -> 8.8 nm against 9.9, axis 29
  -> 66° against 31). Its offsets end within 1.7-4.7 pN·nm of each other under either protocol,
  so the order is not resolved by the energy. Runs take up to 2.7 times longer (type-1, with its
  conformer search). A ring built from a 7.5 nm belt now relaxes to E 102.38, 2.47 nm from the C3
  ring, where the 0.60 nm model at E 88.83 was where the capped stages stopped. A single copy
  keeps the capped stages.
  *Code:* `kl_cage_ramp_converge`, `legacy_python`, `CAGE_RAMP_STAGE_MAXITER`, `clasp_joins`.
- **A join between copies is caged alike from any start.** The phase gate gives a loop whose
  halves are apart at the start rungs only. Its hinge test (rung-distance spread above 0.70 nm)
  also called a join's halves hinged by how they faced. For one assembly, joins got rungs only
  from belts up to 8 nm and the whole template from 9 nm on (116 against 242 springs between
  copies). A join apart at the start now gets rungs only whether or not it reads hinged, for
  every assembly. Loops within a copy keep the hinge test. Below 9 nm nothing moves (79.231621
  and 88.827607, the dimers 564.030450 and 623.106586, bit for bit) and the five-copy tile ring
  goes 879.69 -> 879.46.
  *Code:* `CaseOptions::phase_gate_join_copy_nt`.
- **`CyclicSymmetry::approach` moves copy 0 of a ring as one rigid body, or by translation
  only, then steps each other copy by the ring's turn to the minimum of a given energy.**
  This is a diagnostic tool, not wired into the folding pipeline. In one test, with the joins
  on, the ring docked to the same pose from any belt radius (6-20 nm) and relaxed to E 70.05,
  2.17 nm from the C3 ring (the compact ring). With the joins off and a flat-bottomed capture
  pull, where the copies stop depends on the start and the capture distance.
  *Code:* `CyclicSymmetry::approach`.
- **A ring of three or more copies now starts on a belt about its join's axis.** The join fit's
  motion from copy 0 to copy 1 is a screw. Copy `k` starts as copy 0 turned `k * 360 / n`
  degrees about that screw's axis with no rise, so each copy keeps the orientation its join gives
  it. This is the n-copy counterpart of the facing dimer. Only the start changes. The build and
  its rests stay the walk's, so the joins stay seated. The ring of `assembly_expand` about the
  copy's smallest principal axis is not applied to such a ring. The screw is read on the copy
  placed from, with its joined loops open, and not on the arms a walk swings. `legacy_python`
  keeps the walk. No radius is searched. One ring had three copies and KL120 joins, and its fit
  turned 142.0° and rose -4.06 nm. From the fit's own radius of 4.02 nm, it relaxed to a compact
  ring at E 79.23 pN·nm. The copies were 7.52 nm apart, and the ring was 1.95 nm from the C3 ring
  rebuilt from 7R6N. With `assembly_belt_radius_nm = 7.5`, it came 0.60 nm from that ring at E
  88.83. The Python prototype gave 88.83 from its own 7.5 nm belt. Both runs capped the ramp
  stages (see `kl_cage_ramp_converge` above). With `assembly_expand` also on (adopted) and no
  radius set, a ring is relaxed from both the belt and the principal-axis ring. The lowest final
  energy is kept, since each start suits a different ring. The three-copy ring keeps the belt
  (79.23 against 1,805.8, 39 hard clashes). A five-copy flat-tile ring keeps the principal-axis
  ring (879.69 against 16,754). Its join fit turns 90.1°, far from 72.
  *Code:* `assembly_belt`, `assembly_belt_radius_nm`, `model::assembly::belt_poses`,
  `session::solve_ring_starts`.
- **`export-pdb --built --start` writes an assembly's start, the placement where the relax
  begins.** The final stage's own build places a start from its own single copy, which it
  does not use, and the report had printed that unused value instead of the first stage's
  actual start. The report of a two-stage relax now describes the first stage's start
  instead. The start is a facing dimer at its unsearched 4 nm offset unless
  `assembly_facing_offset_nm` is set, or a ring on its belt, built as the relax's first solve
  builds it. Plain `--built` writes the placement the rests are read from.
  *Code:* `export-pdb --built --start`, `--built`, `assembly_facing_offset_nm`,
  `AssemblyPlan::start_notice`.
- **Rings are solved exactly symmetric by default, though `legacy_python` keeps it off.** A ring
  assembly has the rotational symmetry this constraint assumes, but a lattice, an open chain, a
  join with no counterpart one copy on, or copies that no turn carries onto each other do not.
  Such a non-ring case is now built and solved without the constraint instead of being refused,
  and the report's symmetry line explains why. The build's ring projection and the restraint
  closure follow the same test, so an open chain gets no closing restraint. The knob now
  rebuilds the case when changed. At the live shaft, the dimers' symmetric and unconstrained
  results agree within 1 pN·nm (young facing 0.88 nm from 9ZCC, mature 1.54 nm from 9SD9).
  *Code:* `assembly_symmetric = true`, `legacy_python`, `model::assembly::not_a_ring`, `symmetry`.
- **The propeller shaft is read live by default.** Each crossover's propeller angle is read
  about the shaft through its two base-pair midpoints at every evaluation, not about a vector
  fixed in space at build. This makes the term invariant under a rigid motion like every other
  term, so it prices every copy of an assembly alike. Against the fixed shaft on the
  experimental set, C1' rms changes are 7PTK -0.09 nm, 7PTS -0.09, 7PTL 0.00, and 7PTQ +0.05,
  and the mean distance to the three-tile map changes by +0.02. Energies rise 1.5-15 pN·nm on
  the monomers. A trimer has no propeller records and is unchanged (88.827266 pN·nm from the
  7.5 nm belt either way). Dimers solved with the shaft live and symmetry imposed agree with
  the same dimers solved unconstrained from the same start within 1 pN·nm, since the
  unconstrained minima are already symmetric. The live shaft also removes a scoring artifact
  under which the earlier fixed-shaft solve had ranked two conformations apart only because of
  how it priced their copies differently.
  *Code:* `propeller_live_shaft = true`, `legacy_python` (keeps it fixed).
- **A kissing loop's coaxial stems are oriented from the stems themselves.** Each stem's axis
  was previously turned to point away from the loop by comparing it with the loop's midpoint at
  build. For an assembly's joining loop, whose two hairpins lie in different copies and are
  apart at build, that midpoint can lie beyond a stem's far end, causing the stem to be read
  backwards. The axis now points from the stem's innermost pair toward its outermost. The
  formed loop sat 152° off its rest, at a cap of 141.7 pN·nm per loop. One affected structure
  carried 284.5 pN·nm of this error across both joining loops, with total energy (E) dropping
  from 903.8 to 622.3 after the fix. Loops formed at build reproduce unchanged, matching to
  the last digit (563.523908).
  *Code:* `solve::crossover::KlAxisTerm::from_records`
- **A ring can now be solved exactly symmetric with the `assembly_symmetric` flag, which is off by default.**
  The minimizer's variables are copy 0's coordinates, and copy `k` is copy 0 turned `k * 360 / n`
  degrees about one axis fitted to the start. Only that turn is imposed, so the radius and each
  copy's tilt and spin relax. Every solve of an assembly's fold runs this way. Each evaluation is
  the whole assembly's energy with its gradient folded back onto copy 0. Joins that do not map onto
  themselves one copy on, and lattices, are refused. The `symmetry` report line gives the axis and
  the gradient asymmetry at the first solve's start, tagged `COPIES NOT MODELLED ALIKE` above 1e-6.
  The start is moved onto the ring keeping each copy's shape: the mean of the copies superposed on
  copy 0, posed on the mean of the copies turned back. This way a start far from any ring is not
  blended into a distorted copy. The reduced pre-solves run from the ring as without the flag. Their
  result is then put back on it as the lowest-energy copy's own ring, because the domain-bend drive
  moves each copy on its own (one arm ended 6 nm apart from copy to copy). Skipping that step
  instead cost one dimer its fold (717.7 pN·nm, against 7,155 for the walk start). The build moves
  the start and the phase gate's geometry onto the ring before the gate reads them. It also gives
  every copy each stretch edge and bending triple any copy carries. Seam, brace and junction struts
  chosen by a threshold or tie on an ideal drawing fell either way by rounding from copy to copy.
  On one ring this added 15-30 edges, and the gradient asymmetry at the first solve's start falls
  from 1-3e-5 to 1e-13 or below. The live-shaft ring ends at 1.3e-10 (3.3e-3 before). Relabeling the
  copies of the unconstrained live-shaft ring then leaves its energy unchanged to the last digit. It
  had moved stretch by 0.13-0.15 pN·nm. The placed copies the rests are read from stay as placed.
  From the walk start (`assembly_expand = false`) their join rests differ from copy to copy, and the
  copies stay not alike (2.2e-3). For one trimer from flat-belt starts, the result moves with the
  start. A 7.5 nm start gives copies 9.77 nm apart, 0.26 nm from 7R6N, P9.2 13° off, and 0.60 nm
  from the C3 ring rebuilt from 7R6N (an inferred axis), at E 88.8 pN·nm (abnormal). A 7 nm start
  gives 8.90 nm apart (1.23 nm from that ring, E 88.7). The 8 and 8.5 nm starts give compact rings
  (E 149.6 and 1,110). Unconstrained, the start on the map ring still relaxes to a lower, compact
  ring (7.51 nm apart, E 70.05). For one dimer, the propeller term at `propeller_live_shaft = false`
  treats the two copies differently (asymmetry 0.96 young, 0.44 mature). Swapping the copies of the
  relaxed young dimer moves that term from 4.0 to 485.6 pN·nm and no other. The young dimer from a
  facing start lies 0.97 nm from 9ZCC at E 638.1 (abnormal). This is below the walk start's 657.5
  (1.28 nm, axis 90°), the reverse of the unconstrained ranking. The mature dimer lies 1.54 nm from
  9SD9 (E 596.0). With the live shaft the copies are alike (5e-10). The young dimer then lies 0.85 nm
  away at E 906.6, and the mature dimer 1.54 nm away at 564.0. On the same ring as above, with the
  shaft fixed at build, the symmetric ring turned 59° about its own axis to lower that lab-frame
  term (803.7-804.9 pN·nm against 912.7 unconstrained). The last stage, started from the turned
  ring, is not alike again (2.1e-2). With the live shaft the ring lies 0.07 nm from the
  unconstrained ring (879.7 against 878.6).
  *Code:* `assembly_symmetric`, `solve::symmetry`, `CaseOptions::symmetric_ring`, `ring_close_restraints`.
- **A solve's thread pool uses at most half the available cores.** This counts the
  minimization's own thread together with its workers, matching how a conformer search
  already behaves. The pool stays unchanged from 10 hardware threads up, using 4 workers.
  It drops to 3 workers on 8 threads, to 1 worker on 4 threads, and runs serial below
  that. The result is bit-identical regardless of the thread count.
  *Code:* `solve::pool::workers_for`
- **An assembly's copies are modeled alike.** Three defects made the energy of a ring depend on
  which copy is numbered 0, so a homomeric ring could not relax symmetric. Relabeling the copies
  of one relaxed trimer moved its energy from 1,372 to 19,583 pN·nm, and now the relabeled
  energies agree to the last digit (114.939084 pN·nm for all three orders). Strand capsules
  used to join free nucleotides by index. One 0.3 nm capsule ran from each copy's free 3' end
  to the next copy's free 5' end, spanning 10-18 nm across the trimer across 829 eligible pairs,
  and none ran from the last copy back to the first. Runs, the backbone-gap rule, and a strand
  capsule's parent search now stop at strand starts. This applies to any multi-strand design
  whose strand ends are unpaired. A join used to be ordered by index, which mirrored the
  asymmetric 120° motif on a ring's closing join alone. The join's `a` half is now the motif's
  first half. The phase gate reads the loops where the solve starts, whether a supplied start,
  an assembly's placed start, or the build. Read on the walk placement, two of the trimer's
  three joins kept rungs only, 63 of 135 cage edges, through every stage. The final crossover
  stage now starts from the formed loops and cages every join whole. Gated loops are listed on
  the report's `phase gate` line.

  (result) The trimer was relaxed from the default start with nothing imposed.
  - With P6b's loop swapped for a 120KL half and seated (the seating entry below), it relaxes
    three-fold (copy-to-copy turns 119.6/121.1/120.6°) and open (copy spacing 10.4-11.1 nm),
    the arrangement of the C3 cryo-EM map. E 114.9 pN·nm, converged. Each copy sits
    0.44-0.48 nm from 7R6N, with P6b and P9.2 55-67° off.
  - With the P6b stem re-lettered in pyFuRNAce instead, it relaxes three-fold but compact
    (7.7 nm; E 32.3, abnormal).
  - Two barrel dimers now cage every join fully (293 edges, against 243 on two joins of the
    young dimer and four of the mature one before). The young (type 2) dimer moves from 0.891
    to 0.923 nm mean distance to 9ZCC and now converges. The mature (type 1) dimer moves from
    1.486 to 1.433 nm to 9SD9.
  - The monomer build check is unchanged: 342.435819 / 10,297 / 4.17e-8 / 0 / 5/5.
  *Code:* `solve::capsule`, `uncovered_runs`, `CapsuleData::strand_starts`, `a`, `model::assembly`,
  `CaseOptions::phase_gate_at`.
- **A cell drawn in pyFuRNAce between carried cells is seated on them.** This runs by default
  (`seat_drawn_cells`, on). pyFuRNAce places a new cell by its join to one neighbor. A carried
  cell's dummy ends are the import's nucleotides, so a loop swapped into a carried stem could
  land with its other end nanometers from the stem. The cell is now moved rigidly so the
  frames it expects at its ends (its `dummy_ends` in the `.json`) fit the carried nucleotides
  it bonds to, matching position and stacking normal. It keeps its shape. The report's `layout
  repair` line states what moved. It is inert for designs with no carried cells. (result) In
  7EZ0, with P6b's loop swapped for a `KissingLoop120` half, the half turned 138°, its join
  steps moved 0.46/2.33 -> 0.82/0.68 nm, and the half with its closing pair sits 0.11 nm from
  the 120KL motif's half (0.66 as drawn). The P6b stem keeps the import's orientation, with the
  relaxed monomer at 0.283 nm C1' RMSD to 7R6N and P6b at 0.24 nm. Re-lettering the stem in
  pyFuRNAce had turned it 49°. In one seated trimer, joins pulled P6b 68-118° from 7R6N across
  three seated starts that relaxed without jamming (E 177-549), while a fourth start jammed at
  E 5,268 with P6b within 22°, against 26-51° and E 102.7 for the re-lettered copy. That
  trimer's agreement rested on the re-lettering's turn. See `docs/pdb_import.md`.
  *Code:* `seat_drawn_cells`, `model::cell_seat`.
- **`rnatwine-run/tests/params_rerun.rs` writes its fixture designs once per test binary.** Each
  test had written them into the same directory, which `rnatwine_fixture::scratch` clears on the
  way in. So tests running side by side deleted each other's files.
  *Code:* `rnatwine-run/tests/params_rerun.rs`, `rnatwine_fixture::scratch`.
- **Assembly exports carry the design's sequence.** The PDB/mmCIF export for assemblies (relax
  `--pdb` and `export-pdb --built --config`) read one copy's `.top` file against every copy's
  nucleotides and found the length wrong. It then wrote a random pair-consistent sequence,
  logged as `the design is sequence-degenerate`, for every dimer, ring, and tube, though
  coarse-site scores were unaffected. Each copy now gets the design's letters.
  *Code:* `--pdb`, `export-pdb --built --config`, `rnatwine_pdb::export::resolve_sequence`.
- **The `rnatwine pyfurnace-json --tall-rows` flag draws every row at kissing-loop
  height.** This lets a hairpin loop be swapped for a kissing-loop cell in pyFuRNAce
  without cutting the strand. In a three-line row, a four-line `KissingLoop120` or
  `KissingLoop180` half cut it. For 7EZ0, each such swap cut the 387-nt strand in two.
  The flag is off by default.
  *Code:* `rnatwine pyfurnace-json --tall-rows`, `KissingLoop120`, `KissingLoop180`.
- **An import's locks survive a pyFuRNAce edit.** `rnatwine pyfurnace-json` tags every cell with
  its nucleotides' import indices, letters, locks, measured positions, and lock contacts, and
  pyFuRNAce keeps these tags through save, load, copy, and re-sequencing. RNAtwine rebuilds the
  locks from the tags when it reads the edited design's `.json`, caged as measured before any
  drawn cell. A lock with a resized cell is dropped whole because resizing a locked stem releases
  its lock. Replaced and duplicated cells drop out of their lock, and each lock's report states
  how many sites were carried and why the rest were not.
  *Code:* `docs/pdb_import.md`.
- **The rows blueprint draws a stack that branches at a crossover.** A short segment found
  stacked on three neighbors made its whole stack drop out of the rows drawing, which then
  failed with `KeyError` and fell back to pyFuRNAce's tree drawing (8TVZ). It now keeps the two
  neighbors that continue its helix, and 8TVZ draws as rows.
  *Code:* none named.
- **An import's lock is caged whatever its span.** A natural RNA's rigid core covers 37-40% of
  the molecule (7EZ0 144 of 387 nt), and the span cap had refused to cage it.
  `MOTIF_LOCK_MAX_SPAN_FRACTION` (0.3226) now applies to drawn cells only, so imports cage their
  locks regardless of span. Under `--cage interactions`, 7EZ0 and 7R6N now cage all five locks
  (215 and 213 nt, versus 4 locks and 71 nt before), and 3F2Q cages its one lock (74 nt). The
  default import of 3F2Q also changed: its 65-nt contacts lock, previously refused, is now
  caged.
  *Code:* `MOTIF_LOCK_MAX_SPAN_FRACTION`
- **Library aptamers are caged at their deposited geometry when `aptamer_motif` is off.**
  iSpinach is caged at the free aptamer of 5OB3 wherever a design carries it. The caged
  nucleotides are 5OB3's own interaction lock.
  *Code:* `aptamer_motif`, `docs/physics.md`.

- **The importer can lock structures based on their interaction network.** Use
  `rnatwine import --cage interactions`. The default stays `contacts`. H-bonds and stacks are
  read from the input's atoms (`rnatwine_pdb::contacts`). Each nucleotide is treated as a rigid
  body in a (6,6) pebble game (`rnatwine_core::analysis::rigidity`). An interaction module of
  at least six anchored nucleotides is locked one piece per rigid component. This holds a motif
  where its contacts make it rigid and leaves its hinges free. Library loops keep their
  templates. The locks are ordinary `locks.toml` entries, and the default import is unchanged
  byte for byte. See `docs/pdb_import.md`.
  *Code:* `rnatwine import --cage interactions`, `contacts`, `rnatwine_pdb::contacts`,
  `rnatwine_core::analysis::rigidity`, `locks.toml`, `docs/pdb_import.md`.
- **Adjust adds unpaired nucleotides anywhere a pair is.** This creates a bulge that can serve as
  a new hinge. An edit of `+1 nt` on a paired nucleotide inserts one nucleotide after it on its
  strand, drawn flipped out of the helix with nothing else moved. Repeated edits lengthen the
  bulge, and an edit of -1 nt on its last nucleotide removes it. A saved pyFuRNAce design gets the
  bulge in its `.json` as a one-column cell between the two halves of the split Stem, and the
  replay is now refused unless its sequence matches the edited design's.
  *Code:* `rnatwine adjust --edit NT:+1nt`.
- **The quick relax now reports its result as approximate instead of final.** A relax that
  starts from a carried shape can settle somewhere a relax starting from the drawing does
  not reach. The header above the view now reads
  `QUICK RELAX ... approximate; Relax on the top bar for the final model`, and the checkbox reads "quick relax (fast,
  approximate)". The hover text stops claiming the energy lands within 1% of a full
  relax. `rnatwine adjust --quick` prints the same reminder.
  *Code:* none named.
- **The project adds an agent skill for driving the CLI.** It documents what to run for each
  task and how to read the report, and it includes a helper script for batches, reports, pinned
  configs, and C1' RMSD. Claude Code loads it in any session started in a clone, with further
  detail in the README.
  *Code:* `.claude/skills/rnatwine/`.
- **A final crossover stage runs as a second relax seeded from the first relax's result, on by
  default, and adds a directional bend at every crossover.** The axis-bend term had held the
  helices straight and parallel at crossovers, where the deposits' helices bend and cross at a
  larger angle. It therefore runs only after the fold is complete. Each helix bends away from
  the helix it crosses to, about -8.4 degrees, the median of the 36 crossover records in 7PTL,
  7PTK, 7PTQ and 7PTS. The stage also rests every propeller record 16 degrees off the drawing at
  scale 1.5, and turns the domain-bend drive off. The report gives the first stage's energy,
  termination, and iterations. `score` builds the final stage's model. (result) C1' RMSD moved
  0.880 -> 0.869 nm on 7PTL, 0.767 -> 0.861 on 7PTK, 1.016 -> 1.162 on 7PTQ, 1.051 -> 0.963 on
  7PTS, and mean distance to the three-tile map moved 0.233 -> 0.210 nm.
  *Code:* `xo_stage`, `solve::xobend`, `xo_bend_k`, `xo_propeller_offset_deg`,
  `xo_propeller_scale`, `score`.
- **Seam stacking takes its stiffness roles from the strand.** The twist-dominant and
  bend-sensitive diagonals across a seam were assigned from the order the seam listed its
  pairs. This put the stiff bend diagonal on the twist member at about half the seams. They are
  now read from the continuous strand, as within a stack.
  *Code:* none named.
- **The clasp rule softens seam stacking too.** Stacking across a seam at a clasp stem's
  crossover now takes `clasp_scale` with that crossover's other restraints.
  *Code:* `clasp_scale`.
- **The start for a dimer joined to itself through one loop both ways now places the copies
  facing along the axis perpendicular to the line between the loop's halves, each half toward
  the other's complementary half, in the loop's isomer.** This behavior is on by default. Only
  the start is placed so. The build and its rests follow the join fit's own rules. The start is
  cut from one copy relaxed with the joined loop formed, in its drawn isomer and with its
  junctions as drawn. The offset between the copies' loops is chosen by the lowest final energy
  from relaxes run at 3, 4 and 5 nm. (result) For the type-2 dimer, axis angle 85 -> 30 degrees
  (deposit 31) and mean distance to 9ZCC 1.248 -> 0.891 nm. For the type-1 dimer, C1' RMSD to
  9SD9 1.771 -> 1.53 nm. Three relaxes instead of one for these dimers.
  *Code:* `assembly_facing`, `assembly_facing_offset_nm`.
- **The junction-state search has no cap, and skips junctions that would break a closed
  loop.** More than 16 combinations of pivoted junctions next to the joined sites used to fail
  the run. Now a junction whose pivot would open a loop that the drawing closes within the
  copy is kept as drawn, and the notices name it and the loop. Every combination of the rest
  is solved.
  *Code:* none named.
- **The junction-state search runs once, each state through both stages.** The final crossover
  stage used to search again, starting every state from the kept state's relaxed geometry. The
  pivoted states had stalled there (E 2-4e4) and each ran to its cap, so a type-1 dimer offset
  took 13 minutes and could keep a different state from the first stage's.
  *Code:* none named.
- **The loader accepts seven new configuration flags, six of them knobs.**
  The flags are `xo_stage`, `xo_final`, `xo_bend_k`, `xo_propeller_offset_deg`,
  `xo_propeller_scale`, `assembly_facing`, and `assembly_facing_offset_nm`.
  `xo_stage` combined with `xo_final`, a negative or non-finite stage stiffness, and a facing
  offset that is not a positive distance are refused at load.
  *Code:* none named.

- **An assembly of an import exports its loops and locked motifs from the import's atoms in
  every copy.** The import's side files hold one copy's atoms and record where that copy sat
  in the input. An assembly instead took its reading frame from the placed copies, whose arms
  had swung and junctions pivoted after moving, so copy 0's loop and motif atoms landed on
  the wrong frame and the other copies got none. Each copy now places its loops and motifs
  from the import's own frame. (result) A two-copy dimer of an imported tile had 45 and 49
  O3'-P links outside 1.5-1.7 Å before the fix, all of them in copy 0, and none after. A
  single design's export stays unchanged atom for atom.
  *Code:* none named.
- **Modified nucleotides are reported as an input patch.** A modified nucleotide read as its
  parent base was previously only noted, and since the modification is not modeled, this is
  now recorded explicitly. The patch now appears as an `INPUT PATCHED` line naming each kind
  and count, such as `370 5MC as C`.
  *Code:* none named.

- **RNAtwine adds options to relax from supplied coordinates, score without solving, and
  remap coordinates between imports.** `rnatwine relax --start X` relaxes from `X` under the
  model built from the design, as always. `rnatwine score --coords X` gives the energy, per
  term, and the report's measures at `X` under the model a relax minimizes, without solving.
  `rnatwine map-coords` writes another import's coordinates in this design's order, by chain,
  residue number, and parent base, for example placing a deposited dimer onto a design
  imported from one copy. (result) Running `--start` at the built geometry relaxes bit for bit
  as without it, on three designs. A relax's run file scores at its energy to the bit.
  *Code:* `rnatwine relax --start X`, `rnatwine score --coords X`, `rnatwine map-coords`.
- **The pseudouridine base frame is now fitted from the positions the uridine's atoms hold
  instead of by atom name.** Fitting by atom name had reversed the pseudouridine's stacking
  direction because its base joins C1' at C5. N1-methylpseudouridine (B8H) reads as U instead
  of as a ligand. (result) A deposit carrying B8H for every U had read as 1,106 nt in 282
  strands with no loops. It reads as 1,460 nt in 2 strands with all 10 loops, with its B8H
  stacking with their neighbors.
  *Code:* none named.
- **The junction-state search names each loop that an assembly opens.** It notes each pivot
  that opens a loop the drawing closes within a copy. The assembly block lists each such loop
  open in a copy's rest geometry or start. Behavior is unchanged.
  *Code:* none named.

- **The importer writes an imported design's pyFuRNAce `.json` blueprint with its kissing
  loops as kissing-loop cells.** Each cell carries the design's coordinates, joined as the
  design joins them, so pyFuRNAce's 3D export reflects the design rather than the rod its
  own drawing alone would give. The blueprint is available through `rnatwine pyfurnace-json`
  and a `Write pyFuRNAce .json` option in the import dialog and on the Results tab, using the
  user's pyFuRNAce, and it represents kissing loops as 180KL cells, 120KL cells, and a bKL's
  hairpin cell and branch pairing. The design is drawn one row per coaxial stack found by
  RNAtwine. A kissing loop joins two stacks only when it is formed in the input, a stem
  continues on its row across an interior loop or bulge, and a formed 180KL inside a row
  becomes a `KissingDimer`. Strands between rows are routed between them. Where that drawing
  cannot be made or fails the checks, pyFuRNAce's own drawing of the structure is used instead
  and the report explains why. The file is read back and written only if it carries the
  design's strands, stems, and loops and pyFuRNAce's 3D export of it matches the design, and a
  loop that cannot be written is left out whole and listed.
  *Code:* `rnatwine pyfurnace-json`, `KissingDimer`.
- **The exporter writes the relaxed shape to a pyFuRNAce `.json` file, available from the
  Results tab or the command line.** A pyFuRNAce design keeps its own drawing, while an
  imported one is drawn one row per coaxial stack, and every cell carries the relaxed
  coordinates. The file is written only if pyFuRNAce's 3D export of it is the relaxed shape,
  and this does not apply to an assembly's relax with several copies.
  *Code:* `rnatwine pyfurnace-json <design> --coords RELAXED.dat`.
- **Adjust's Save As no longer reports `that folder exists` right after a successful save.**
  The save had worked. The name still pointed at the folder it had just written. The name now
  moves on to the next free one, and the folder just written is not reported as taken.
  *Code:* none named.
- **Importing an oxRNA `.top` + `.dat` file no longer exits with `origin entry 0 does not
  read` after writing the design.** The rebuild tried to restore a PDB input's residue
  numbering. A configuration's import has none to restore. Its exports keep their own.
  *Code:* none named.

- **The CI pipeline now runs only on a published GitHub Release, not on pushes or pull
  requests.** The executable release workflow is removed, and the CLI installs with `pip`,
  published to PyPI on a release, while the app builds from a checkout.
  *Code:* `release.yml`, `wheels.yml`

- **Import reads stamped bKLs.** A bKL whose loop letters do not pair, stamped from a motif
  template, is read from its context and the drawing. A 180KL hairpin half and a bKL strand
  drawn within 1.5 nm count as each other's nearest neighbor. Two such bKLs in one ROAD
  design and one in another now import, and every other design imports as before. Other
  classes are not read this way. Two open 180KL halves of two layers sit as close.
  *Code:* `source = "context"`
- **The importer now correctly handles designs of 10000 nt or more.** The atom side files
  numbered residues 1-10000 per chain block, so residue 10000 overran the PDB's residue
  field and shifted that line's coordinates, causing the rebuild to fail as too wide for a
  PDB. Blocks are now limited to 9999, and older files still read as written, with the
  overrun line skipped. An mmCIF input gets an mmCIF rebuild, and so does any model wider
  than a PDB can hold. A PDB now holds models up to about 11000 Å wide, centered in the
  columns' range when centering on the origin does not fit, up from about 2000 Å before.
  *Code:* `rnatwine_core::io::side_atoms`

- **The editor now edits designs natively by default.** The native engine needs no Python and
  no start-up wait, and it lets imported designs be edited. Helix and linker edits follow
  pyFuRNAce's own drawing rules where they need no grid. On a pyFuRNAce design the index map,
  sequence, strands, structure, and pseudoknot table are pyFuRNAce's own, and so is the
  drawing for linker edits. Where pyFuRNAce's grid order stretches a covalent step, at some
  crossovers and linkers, the native drawing keeps every step. A native save of a pyFuRNAce
  design writes its `.json` through pyFuRNAce when found. The pyFuRNAce engine remains
  available, as `--engine pyfurnace` or a choice in the tab. Native edits can take a dovetail
  to length 0, as pyFuRNAce's own length setter can, and the pyFuRNAce engine still keeps a
  dovetail's last pair. A Stem or Dovetail cell with its pairing off is editable, and editing
  it releases its lock, as pyFuRNAce's edit turns its pairing on. A lock carried from a
  pyFuRNAce cell keeps the cell's own shape (`coords_nm` in `<name>.locks.toml`), so an edit
  may move part of it and the relax restores it. An unedited working copy relaxes byte for
  byte as the design does.
  *Code:* `rnatwine_core::io::design_edit`, `--engine pyfurnace`, `coords_nm`,
  `<name>.locks.toml`.
- **The rigid-body (domain-bend) drive can no longer bend a helix past what the relax can
  take on.** Each stack's bend passes through a soft-knee limiter: exact up to 10°/bp, then
  saturating smoothly (`x / sqrt(1 + x^2)`) at 15°/bp, where ideal duplexes still keep every
  backbone step within 0.86-1.28 of its length. **(result)** Before, a one-pair edit drove
  four stacks to 71°/bp and relax failed (E 4330, 2 clashes). Now it relaxes to E 267.2 with
  none, and the edited dimer reaches 431.7 instead of 501.2. Designs whose drive stays under
  10°/bp relax exactly as before. A design using 12.4 moves by 0.005 nm or less against 7PTL
  and 7PTK, and the type-1 dimer is unchanged against 9SD9 (1.771 nm).
  *Code:* none named.
- **Quick relax in Adjust skips the start-up stages and relaxes only the final model.**
  It runs after an edit, starting from the shape already on screen, and is on by
  default. On a +1 bp edit, the type-1 dimer relaxes in 13.1 s instead of 25.6 s, with
  an energy change of +0.88%. A junction-state search still runs every stage.
  *Code:* `quick_start`, `rnatwine adjust --relax --quick`.
- **The domain-bend drive now runs on the standing term threads starting from 1,000 nt,
  matching the main relax.** This makes the drive behave the same way the main relax
  step already does. Its stages run 30-34% less time and produce bit-identical results.
  Overall, relaxation runs 6-10% faster across the tested designs.
  *Code:* none named.
- **The full-atom view now keeps both the Relaxed and Initial geometries built in memory.**
  This lets switching between Relaxed and Initial show the structure already built for each
  instead of placing the atoms again. The memory cost is about 2 kB per nucleotide per
  geometry, or 4 kB for both.
  *Code:* none named.
- **(result) A relax from a supplied start measures its gradient ratio against the built
  geometry, as after the start-up stages.** Measured against the start, a quick relax from a
  shape already relaxed read as stalled, and the curl polish ran to the iteration cap (480 s
  on one tile).
  *Code:* none named.
- **`quick_start` now applies only to a start the caller supplies.** An assembly relaxed from its
  drawing, whose copies are placed as the fold's own start, must run every stage regardless of
  the flag. In one observed case, enabling the flag caused such a start to relax to an energy of
  10,265 instead of 701.95.
  *Code:* none named.
- **A relax from a supplied start no longer turns `clasp_isomer_other`'s clasps.** The start already
  carries them, and only Adjust supplies a start. **(result)** Turning it again put each named clasp
  back in its drawn isomer.
  *Code:* `clasp_isomer_other`.
- **The workspace keeps Clippy's default lint set clean.** Two lints flag intentional choices:
  index loops in the physics code and argument counts on term constructors. Both lints are
  allowed once, with reasons, in the workspace `Cargo.toml`.
  *Code:* `Cargo.toml`

## 0.3.0 — 2026-09-30

Changes that move a relaxed result are marked **(result)**. The rest leave every relaxed
coordinate as it was.

### Adjust: length edits, relaxed as they are made

- **The Adjust tab in the app and `rnatwine adjust` on the command line add or remove base
  pairs in a stem or dovetail, or unpaired nucleotides in a linker, at the nucleotide
  selected in the view.** This can be repeated as many times as wanted. Nothing is guarded,
  so moving the spacing between crossovers off 11 bp multiples is how curvature is induced.
  The panel states the change, for example `row 3, crossover interval 22 → 23 bp`.
  *Code:* `rnatwine adjust`
- **RNAtwine now finds and uses the user's own pyFuRNAce installation at run time, via the
  app's settings, `RNATWINE_PYFURNACE_PYTHON`, conda, pyenv, or `PATH`.** RNAtwine itself does
  not depend on pyFuRNAce. One pyFuRNAce process stays loaded for the session, so an edit on a
  720-nt tile takes about 0.05 s.
  *Code:* `RNATWINE_PYFURNACE_PYTHON`, `PATH`.
- **The editor saves edits to a single working copy stored beside the design, in
  `.rnatwine-adjust`, and never writes to the design itself.** Undo steps back one edit at a
  time, and Save as writes a new design folder along with an `.edits.json` record of the
  edits made.
  *Code:* none named.
- **The relax now starts from the shape on screen after each edit, carried across edits, with
  the live view on.** The camera follows the structure and keeps the selected pair centered. A
  checkbox turns this behavior off.
  *Code:* none named.
- **The editor applies a tile edit across all copies, tubes, and sheets set up in Assemble.**
  Edits are made to the tile rather than to individual copies, so every copy changes together.
  Each copy's shape is carried on its own, and the relax keeps the junction state the last relax
  chose. Dendrimer growth is refused. On the command line, `adjust --relax` relaxes the tile
  alone and refuses a config with an `[assembly]` block.
  *Code:* `adjust --relax`, `[assembly]`.
- **Template motifs such as kissing loops, tetraloops, and aptamers, along with designs lacking an
  imported pyFuRNAce `.json` file, cannot be edited.**
  These elements remain fixed within the editor.
  *Code:* none named.

### Model

- **A kissing loop left open by its role no longer pulls its two halves together.** The bend
  balance across a loop, and the capsule pseudo-segment and coaxial-chain link through it, are
  now built only for loops that close. **(result)** Before the fix, the bend balance swung an
  open loop's arms toward each other across the gap. Each half keeps its own braces whatever
  its role. Designs whose loops all close are unchanged.
  *Code:* none named.

### Speed

- **A relax of 1,000 nucleotides or more evaluates its energy terms on up to four threads
  that stand for the whole minimization, instead of one.** Each thread's term buffer is added
  in a fixed order, so the result stays bit-identical to serial evaluation. It runs 16–20%
  faster on three tested designs, at up to 1.3× the CPU time. A conformer search that solves
  several conformers at once keeps each one on a single core.
  *Code:* none named.

### Output

- **The `relax --write-dat` command and the app's Write relaxed .dat option now write
  assemblies.** Previously these commands refused assemblies. Each nucleotide's orientation
  vectors are fitted from one copy as built, after its layout repair and in its junction
  state, onto its own relaxed copy, so a copy's placement never enters them.
  *Code:* none named.
- **The exporter writes a matching `.top` file, named `<out>` with extension `.top`, beside every
  relaxed `.dat` file.** This lets the pair open together in oxView. Its strands are repeated once
  per copy, and an assembly's `.top` file is refused where it would replace the design's own `.top`
  file.
  *Code:* none named.

### App

- **The top bar leads with a large Relax button, and it changes to Cancel relax while a relax
  run is active.** This lets users start or stop a relaxation run directly from the top bar.
  *Code:* none named.
- **The viewer uses one Relaxed/Initial switch that controls both the full-atom view and its PDB
  export.** The initial export is named `<name>.initial.pdb`. The separate atoms geometry choice
  is removed.
  *Code:* none named.
- **The "Ball-and-stick" rendering mode is renamed "Full atom".**
  *Code:* none named.

### Carried from the commits since 0.2.0

- **The model adds swung-arm starts, junction stacking states, and clasp hinges for barrel
  dimer and clasp isomer conformations, including `clasp_isomer_other`.** Seam chains now enter
  at their free end, and helix stiffening increases progressively, with stall kicks added to the
  dynamics. The onset of this stiffening is set by `axis_bend_onset_deg` at 2.2.
  *Code:* `bcec3b2`, `clasp_isomer_other`, `axis_bend_onset_deg`.
- **The importer adds `rnatwine import` for PDB, mmCIF, and oxRNA configurations with an
  input-versus-rebuild report and an Open PDB dialog.** Multi-strand exports now read every
  strand, and loops and single strands are placed from the input's atoms using chain-local
  capsules, with a curl polish step. **(result)** A screen against `7PTL`, `7PTK`, and
  `EMD-13592` moved curl from 0.1 to 0.05 and propeller from 0.25 to 0.15. The importer also
  gives a live view through every stage and runs a parallel conformer search with an early
  cut.
  *Code:* `22296cb`

## 0.2.0 — 2026-09-27

`a66e3f5`: `loops --tsv` lists every kissing loop for other programs; install notes
corrected. Earlier history is in the git log.
