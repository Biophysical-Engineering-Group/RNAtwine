# Changelog

Versions follow the workspace `Cargo.toml`, and the app bundle and the Python wheel read it
from there. A release is cut by publishing a GitHub Release tagged `v<version>`, which runs
CI and publishes the wheels (`.github/workflows/`).

## Unreleased

- **The bend-sensitive diagonal comes from duplex mechanics alone.** `k_diagonal_bend` is
  8300 pN/nm (`units::K_DIAGONAL_BEND`, `configs/adopted.toml`), fitted to duplex mechanics with
  no deposited structure: with the five duplex-calibration constants held, the relaxed imported
  duplex of 40, 60 and 100 bp was fitted to the calibration's own targets at 298 K (S 350 ± 100
  pN, Lp 60 ± 3 nm, C 100 ± 5 nm, D 11.5 ± 3.3, each residual weighted by 1/half-width) over
  4000-16000 pN/nm. The parabola through 7000-9000 has its minimum at 8332 (8329 with 160 bp
  added, read tension-only as the calibration reads it), rounded to 8300 as `helix_rise_k` (848.2
  to 850) and `helix_rise_twist_k` (44.4 to 45) were. It was 8065, from a screen against 7PTL,
  7PTK and EMD-13592 (2026-09-29).
  - *The calibration at 8300.* Seven duplex sources at 40-160 bp, all converged: S 344.7-369.3
    pN, Lp 59.2-62.1 nm, C 99.0-100.6 nm and D 10.60-12.27 at 298 K (at 8065: 344.6-369.2,
    59.1-62.0, 99.5-101.0, 10.50-12.19). The twist complement's truss median on the 100-bp
    duplex is 1097 pN·nm/rad² (1090). Rerun at 8300, the joint fit that set the calibration
    constants still rounds to `helix_rise_k` 850, `helix_rise_twist_k` 45 and
    `axis_bend_lp_scale` 1.13 (optima 847.6, 43.2, 1.128), and the `twist_complement_k` bracket
    still keeps 1145 (C 99.9-100.2 nm, against 97.0-97.3 at 1120 and 102.6-103.1 at 1170); none
    is changed. `twist_scale`, which acts only with the complement off, has its optimum at
    0.0336 (0.0352 at 8065) and is left at 0.035.
  - The docs, the parameter notes and the About figures say so (docs/physics.md, "Adopted
    physics values"; the twist-stretch coupling now reads 10.6-12.3). Two comments that listed
    the adopted `curl_scale` as 0.05 and 0.1 now give 0.0159.
  - *Tests.* The no-map relax regression is re-pinned to the bits at 8300 (energy
    0x4078_a884_712e_3e68, coordinates 0x83b3_7c8b_33e9_2ccb), which cb14c3a also computes at
    8300; at 8065 this tree still gives the old pins. The edited-flag test now checks that the
    energy and the coordinates change, since at 8300 both solves take 20013 iterations.

- **The macOS build, and the app as an installed Mac app.**
  - *One command.* `scripts/bundle_macos.sh` checks the machine first (macOS, the Xcode
    command-line tools, Rust and its version against `rust-version`) and prints the command
    that installs what is missing. It ends with the full paths and sizes of `RNAtwine.app` and
    `rnatwine`, and the commands to open the app, install it and put the CLI on `PATH`.
    `--install` copies the app to `/Applications` (`~/Applications` when that is not writable),
    asking before it replaces an older copy (`--yes` does not ask; `--install-dir` picks
    another folder); `--open` shows the result in Finder; `--help` lists every option. The
    default is still an ad-hoc-signed bundle in `bin/`.
  - *Ready for distribution.* `--sign "Developer ID Application: ..."` signs each executable in
    the bundle and then the bundle, and the CLI, with the hardened runtime and a secure
    timestamp; `--deep` is no longer used. `--dmg` makes a disk image with an Applications
    shortcut. `--notarize <profile>` sends the app and the CLI to Apple's notary service in one
    zip, staples the app, and checks with `spctl`, then does the same for the disk image.
    `--dry-run` prints every command without running it. The one-time setup is in docs/app.md,
    "Signing and notarizing".
  - *The library travels with the app.* The bundle carries `library/designs/` in
    `Contents/Resources/`. An installed copy, with no repository above it, opens on its own
    copy in `~/Library/Application Support/RNAtwine/library/designs/`, filled from the bundle on
    first launch and topped up with the designs it lacks when a different bundle arrives; a
    design folder already there is never overwritten (`prefs::resolve_library`,
    `prefs::seed_library`). An app run from a checkout opens on the checkout's library, as
    before. Nothing is written inside the bundle.
  - *Mac folders.* On macOS the preferences and relax times live in
    `~/Library/Application Support/RNAtwine/`, copied once from `~/.config/rnatwine/`. The Edit
    step's working copy moved from a hidden `.rnatwine-adjust/` beside each design to the cache
    folder (`~/Library/Caches/RNAtwine/adjust/` on macOS); an old `.rnatwine-adjust/` can be
    deleted. Other platforms keep their preferences where they were. `RNAtwine --paths` prints
    the folders in use. docs/app.md, "Where the app keeps its files", lists everything written.
  - *Import asks where.* The app's import dialog shows the design folder it will write and
    **Change...** picks another place; nothing is written until **Import**. `rnatwine import`
    and capture scripts are unchanged.
  - *No `.rtrun` document type.* The windowing stack (winit 0.30 under eframe 0.36) gives the
    app no way to receive the file Finder passes at launch, so the bundle does not claim run
    files; Open... reads them.
  - Results are unchanged.
- **README rewritten for new users.** It opens with a picture of a relaxed design, says what RNAtwine does, and shows
  three features with images from the user manual (`docs/images/`, light and dark), the install command and a
  three-command example on 6HB-C. The longer reference moved to `docs/`, unchanged: building with pip and cargo
  and the Linux packages to docs/building.md, the command list, the report and how designs are found to
  docs/cli.md, and the documentation table and code layout to docs/README.md. docs/config.md and
  docs/registry.md no longer say that the repository ships no design data.

- **Relax into a map in the app, and the fitted structure in the map's frame.**
  - *Frame.* `--map-dat` and `--map-pdb` now write the structure fitted in the map's frame, the
    placement applied, so the PDB opens on the map in ChimeraX. When the map's hand is the
    mirror of the model's, the frame is the map's mirror image, the one ChimeraX's
    `volume flip #1 axis x` makes (the map reversed along x about the middle of its grid), and
    the records say so with the plane. The motion is proper, and the PDB's atoms are the model
    frame's export moved atom for atom (`session::export_pdb_moved`). `--map-frame model` writes
    the model's frame, as before. The physics is unchanged: the same numbers, a frame line and
    the C1' atoms' fit added to the block.
  - *Records.* The PDB's `REMARK 250 MAP` records and the `.dat`'s sidecar: program and
    version, map file and folder, resolution and its source, hand, frame, weight, contour, the
    mean site distance before and after (and as written, and of the C1' atoms), elastic energy
    before and after (`maprelax::MapRecord`).
  - *App.* Inspect > Compare's **Relax into map** for a density map: resolution (filled in with
    its source when the map states one), hand, weight scale, noise, an optional check map; on a
    worker with progress and Cancel. The result is a run of the session, measured where the
    relax placed it (`experiment::compare_placed`), its block shown in Compare, its fitted
    `.dat` and PDB written by Export in the map's frame. A run file does not store the map
    stage, so Save of that run says so and points to Export. Capture scripts take `map_relax`
    and `map_export`.
  - *Shared.* The CLI and the app run the same steps (`maprelax::ready`, `relax_into_map` on a
    run's parts, `finish`, `write_fitted`); a capture-runner test checks the app's files equal
    the command line's in both hands.
  - *Tests.* The map frame in both hands, measured on the ChimeraX-flipped map; the records and
    the sidecar; the two frames writing the same structure; the app against the command line.

- **Relaxation into a cryo-EM map (`rnatwine relax --map`).** Off unless a map is given: without
  `--map` every result is bit-identical to the commit before (a test pins the fixture relax's
  energy and coordinates to it).
  - *Term.* `solve/density.rs` (`DensityTerm`, slot `density`, last in `TERM_ORDER`): minus
    the log-likelihood of the map given the model's density, in pN nm. A map part,
    `-w sum_i y~(A x_i + b)`, reads the map less its solvent level, blurred to one nucleotide at
    the map's resolution and interpolated by a cubic B-spline (C2). A self-overlap part,
    `kappa sum_{i<j} exp(-r^2 / (4 sigma^2))` switched to 0 by a C2 quintic, keeps the sites from
    piling into the map's peaks (without it, at the derived weight, 6HB-C in EMD-13630 ended with
    358 hard clashes). The overlap's pairs enter the Hessian's pattern, so the coloured Hessian is exact.
  - *Weight.* `w = kT s / (sigma_n^2 d^3)`, `kappa = w s (4 pi sigma^2)^-3/2`, from the map: `d`
    its resolution (an EMDB header beside the map, a header label, or `--map-resolution`);
    `sigma_n` and the background the solvent's scaled MAD and median (beyond the model's reach, a
    mask's zeros left out); `s` the least-squares scale of the model's density at the start;
    `sigma` the resolution's Gaussian with one nucleotide's spread from the residue library.
    Nothing is set by hand; `--map-weight-scale` multiplies it to show the dependence.
    `relax --map` reads `sigma_n` by default from what the placed model leaves of the map within
    its reach (noise and model error together); `--map-noise solvent` reads it from the solvent
    alone, a stronger weight that turned helix steps left-handed on all three validation maps
    (4.9, 6.5 and 12 A), where the residual's turned none.
    docs/physics.md, "Relaxing into a map".
  - *Placement.* `compare`'s rigid fit, factored out as `experiment::place_in_map` (`compare`'s
    numbers unchanged), now also reporting the best fit in another orientation and of the
    other hand. `experiment::place_in_map_hand` and `--map-hand auto|as-read|mirror` set the
    map's hand, so models compared in one map take one hand (in EMD-70040 the clasp dimer fitted
    the mirror image better, the deposited 9ZCC and the loop-4 dimer the map as read).
  - *Solve.* `maprelax::relax_into_map`: the run's final model with the term, from the run's
    result, under the adopted schedule with the preconditioner built as soon as |g| is at or
    below 1 pN (`MAP_PRECONDITION`), since plain L-BFGS cannot reach the gradient stop at energies
    millions of pN nm below the start. docs/numerics.md, "The relax into a map".
  - *CLI.* `relax --map MAP [--map-resolution A] [--map-weight-scale X] [--map-dat F]
    [--map-pdb F] [--map-check MAP] [--map-noise solvent|residual] [--map-hand HAND]`: a
    `relax into map` block after the run's report (placement and its hand, noise, weight, the
    start's residual, elastic energy before and after, the map term, termination, clashes, loops,
    stacked steps left-handed where the build is right-handed, `compare`'s map fit and the
    correlation before and after, a half map's fit as a cross-check). The run's own outputs stay the model's minimum. docs/app.md, "Relaxing into a
    map"; the skill.
  - *Tests.* The term's gradient and coloured Hessian; the spline, blur and switch; the
    weight's ingredients measured back from a map made with them; a relax pulled toward the
    source of a simulated 8 A map; the residual weight; a set hand; the EMDB header; the no-map
    regression.

- **Render mode: the 3D view to PNG from the command line, with no window.**
  - *App.* `RNAtwine --render <script.toml> <out dir> [--only a,b] [--cpu]` draws each image of
    a script, and `RNAtwine --render-one <design.dat | run.rtrun | name> <out.png> [options]`
    one image from flags, as the 3D view alone: no panels, loop handles, labels or caption, at
    a chosen size, on a transparent ground, the view's ground or a color. The app runs headless
    and capture mode's runner puts each state on it (design, setup, run, relax, reference, view,
    geometry, colors, View options, camera, lamp). The view is drawn through the function Export
    image draws with (`image_export::draw`), on a GPU device made without a surface, or on the
    CPU rasteriser when there is no adapter, which the log and the manifest say. The camera's
    new `fit` frames everything drawn to a margin; `size` may be a width alone. Each image is
    `<name>.png`, with `manifest.json` and `render.log`; the manifest records the run on screen
    (energy, termination, hard clashes, loops formed, and the app's status line). Its numbers
    are the app's: a run file is restored under its recorded flags and scored by this
    version's model, so a run saved before a model change scores again (the young 6HB-C run
    saved at 434.200806 scores 391.649669 on this build, as the app scores it).
    docs/app.md, "Render mode".
  - *Export image.* When the CPU stands in for the GPU, a transparent ground is now kept
    transparent (it was drawn on the view's ground). *Code:* `raster::render_with`.
  - *Tests.* The script reader (every key, unknown keys, ranges, the one-image flags) and
    renders of the fixture design on the CPU: a transparent ground clear at the corners and
    opaque on the model, the size kept, the framing at its margin, the same bytes from two
    renders, and the loop handles painted only when shown; a relax and a reopened run in a
    render give the session's numbers (the relax Relax starts, and the run file it saves).

- **Crossover constants read from the deposits (model change).** The final crossover stage's
  stiffnesses and the curl stiffness are kT over the variance of the model's own readings on five
  deposits (7PTL, 7PTK, 7PTQ, 7PTS, 7QDU), and the propeller rest is their mean departure from the
  drawing: crossover bend 121.3 pN·nm/rad² (88 records; was 1000), propeller rest 12.2 degrees off
  the drawing (32 records; was 16) at `propeller_scale` 0.0927 in the final stage (23 pN·nm/rad²;
  was 1.5), and `curl_scale` 0.0159 (22.3 pN·nm/rad², 46 records; was 0.05). Each is a lower bound,
  since the spread includes model error and context. The bend rest (-8.4 degrees, the median) and
  the first relax's `propeller_scale` (0.15, which the final stage replaces) are unchanged.
  Results change. *Code:* `solve::xobend` (`XO_BEND_K`, `XO_PROPELLER_OFFSET_DEG`,
  `XO_PROPELLER_SCALE`), `units::CURL_SCALE`, `configs/adopted.toml`; the removed-flag table reads
  the three constants.

- **pRNA foot starts rebuilt on the star rings.**
  - *Library.* The 19 foot-to-foot starts (`starts/prna_foot/`) are rebuilt by the manuscript's
    generator (`build_shu2013_footfoot_starts.py`) from rings 3 to 7 relaxed on this build from
    the star ring starts. From the earlier rings the generator reproduces the 19 earlier starts
    byte for byte. `figures.csv` notes the change. No source file changes.
  - Measured on this build with this library, the 19 foot cases: 12 converge (`converged` or
    `converged_newton`) and 7 stall, none ends abnormal (with the earlier starts 12 converged,
    4 stalled and 3 ended abnormal), no hard clash, every loop formed. Energies: foot 3 603.73,
    foot 4 804.97 to 809.52, foot 5 1006.21 to 1009.24, foot 6 1207.45 to 1210.48, foot 7
    1408.70 to 1411.73, that is 100.62 per ring join (the foot-4 cases were 1618.86 to 1644.01).
- **Only H-bonds and stacks lock an imported core; an imported junction keeps its own steps.**
  - *Importer.* `rnatwine import --cage cores` (the default) locks the rigid clusters of the
    H-bond and stack network and ligand pockets, and nothing else. A base contact that passes
    neither the H-bond nor the stack test no longer locks. A junction whose helices are not
    H-bonded or stacked to one another is therefore left free to pivot: the three-way junction
    of the pRNA (7JQQ chain K), whose strands only touch. The 1SER tRNA unit imports with two
    interleaved locks of 18 and 9 nucleotides (it had one of 31), 7JQQ chain K with eight
    locks over 41 nucleotides, none joining two helices of its junction. `contacts` and
    `interactions` are unchanged.
  - *Model.* A crossover step keeps its built length, and its junction takes no
    crossover-angle, propeller, curl or crossover-bend record, when the import shaped it: a
    step with an import's lock nucleotide at either end (before, only one lying in a helix),
    and every step of an imported natural junction (three or more stems around unpaired
    nucleotides), locked or not. Before, step 96-97 at the pRNA junction was stretched from
    0.582 nm to the origami crossover's 0.920 nm, which turned H1 against the junction, and a
    3-nt bulge that kinks H1 was read as a crossover and took the final stage's 16° propeller
    offset.
  - *Library.* All 65 imported designs carry the lock files and manifest of a new import
    under this rule; each new import reproduces the design's other files, so no `.dat`, `.top`
    or loop file changes. Beside the 18 tRNA units and the two pRNA units, 25 designs change
    locks: the 13 ROAD fibers, `5HTA_TC`, the two nanorings and the strip gain tetraloop locks
    (4 to 12 nucleotides each), `CZB12b11` gains two 9-nucleotide locks, the five `RA_*` tiles
    one 9-nucleotide lock at the right-angle motif, `8BTZ_PXT` goes from 2 locks to 9 and
    `8BU8_2PXT` from 4 to 13. The `tR_*` and `w3_*` tiles keep their lock, `8BU8_2PXT_int`
    keeps the `interactions` scheme it records, and 11 kissing-loop tiles have no lock before
    or after. The library cases of those 25 designs are not measured in this entry. The five
    pRNA ring starts (`starts/prna/career_ring_starts/`) are star
    rings of the unit as built (ring 5 from rigid units placed on the old ring-5 result, the
    other sizes from that unit pose at 360/N degrees), and the ring-opened chain starts are
    regenerated from them. `figures.csv` and `designs.csv` note the changes.
  - Measured on this build with this library. pRNA rings 3 to 7: 301.86, 402.48, 503.11,
    603.73, 704.35 (`converged`, no hard clash, every loop formed), 100.62 per join whatever
    the size, the H1 arms pointing outward in the ring plane; the arm direction comes from the
    start (a ring with its arms folded inward has the same energy). Chains 3 to 7: 201.24 to
    603.73 from either start. tRNA antiprisms: `to12_hier` 327.83 (`converged_newton`),
    `to12_hs` 383.21, `to12_hsq` 327.87, `to34_ctl` and `to34_letters` 327.71 (`converged`), no
    hard clash, 12 of 12 loops, arm-on-tail bends 4.1-4.8°, units 0.29-0.34 nm rms from their
    built shape (they were 351.31, 413.71, 351.39 and 351.17 with the 31-nucleotide lock).
    Other designs with locks, against the last build: FMN riboswitch trimer 42.90 to 28.00,
    TetGI-T trimer 30.12 to 24.71, TetGI-D dimer 28.04 to 28.26 (`converged_newton`); AzoGI-T
    and the 12 tR and w3 square cases unchanged.
  - *Not done: the pRNA foot starts.* The 19 `starts/prna_foot/` files are as they were, built
    on the old rings. Of the 19 cases 12 converge, 4 end `stalled` and 3 `abnormal` (foot-3
    flat, foot-5 bend30, foot-6 bend30); the three foot-4 cases converge near 1,620-1,640,
    twice their joins' 805. They need rebuilding on the new rings.
  *Code:* `import::CageScheme::Cores`, `idealize::{natural_junction_nts,
  IdealizeReport::junction_kept}`, `RelaxationCase::junction_kept`,
  `natural::{NaturalJunctions::held, natural_junctions}`. docs/pdb_import.md ("Locks",
  "Imported helices"), docs/physics.md ("Junctions a lock holds"), docs/term_reference.md
  ("natural junctions").
- **Imported connector tails are placed on their helix.** When a design with imported
  coordinates is read, a connector site that is a single-stranded tail (it leaves the end of a
  helix and its strand pairs nowhere after it) is placed on the ideal continuation of that
  helix, fitted on the helix's last three pairs. A duplex join between copies pairs the tail
  into a helix stacked on that one, and a tail read off the continuation built a bend into the
  join. Lock nucleotides, sites inside loops and drawn designs are left as read; no design
  folder needs a new import. Of the 72 imported designs in the library, 19 have such a tail:
  the 18 tRNA units from 1SER (moved up to 0.22 nm, or 0.32 nm in the 125-nt units) and
  `ExBa_7JQQ_K_P6` (0.14 nm).
  - Measured on this build, the TO1-2 antiprism of eight tRNA units (`to12_hier`), tails as
    imported against tails placed, both with the 28-nucleotide locks the library had: 446.54
    to 300.22 pN·nm, the bend where a variable arm stacks on its tail duplex (eight stacks, four
    joins) from a median of 26.4° (largest 68.4°) to 1.7° (2.5°). Both end `converged_newton`
    with no hard clash and 12 of 12 kissing loops formed. 5HT-A, 5HT-B, 6HB-C young and a
    three-unit pRNA chain, which have no such tail, relax to the same coordinates as before.
  - *Library: the tRNA units carry the locks of a new import.* Under those 28-nucleotide locks
    (narrowed by hand) the units of the antiprism still distort by 0.59 nm rms from their built
    shape and their arms turn 34° against the core. The 18 units' `.locks.toml`,
    `.locked_atoms.pdb` and `.import.toml` are now the ones `rnatwine import` writes on this build
    (`--cage cores`): one lock of 31 nucleotides each. Their `.dat` files are unchanged (the
    import reproduces them to within one unit of the last printed digit). With them `to12_hier`
    ends at 351.31 (`converged_newton`), `to12_hs` at 413.71 and `to34_ctl` and `to34_letters` at
    351.17 (`converged`), each with no hard clash, 12 of 12 loops, the arm-on-tail bends at
    4.2-4.7° and every unit 0.31-0.33 nm rms from its built shape.
  - *Library: a new start for `to12_hsq`.* From `starts/antiprism/to12_hsq.dat` as it was, the
    setup ends in a distorted minimum with the new locks (1235.40, units up to 1.86 nm rms from
    their built shape). The file is now the `to12_hier` result in this setup's copy order, from
    which it ends at 351.39 (`converged`, no hard clash, 12 of 12); `figures.csv` notes it.
  *Code:* `idealize::{place_tail, TAIL_FIT_BP}`, `IdealizeReport::{tails, tail_moved_max_nm}`,
  `idealize::apply` takes the design's connector sites. docs/pdb_import.md ("Imported
  helices").
- **Stacks of two helices: measured twist freedom, and imported cores caged whole.** Three
  changes to how one helix is held on the next.
  - *Twist at a stack.* A step across a stack of two helices (a coaxial seam: a crossover exit,
    a junction, a nick, a bulge, a duplex join between copies) is complemented to the stiffness
    measured at such stacks instead of `K*` = 1145 pN·nm/rad²: 199 where the other strand
    leaves or ends, 141 over a one-nucleotide bulge, 65 over a longer one (`kT / sd^2` at 8.4°,
    10.0° and 14.7°, the spread of the twist across 79 stacked helix-to-helix interfaces in
    five ribosomal RNA chains: 1S72, 4YBB, 1VY4). Bend, offset and rise at the stack are held
    as before. Where the truss alone is stiffer than the target the step stays as stiff as the
    truss, which is every crossover seam of a multi-helix tile; the `twist complement` line
    counts them. The coaxial step test's rung bound goes from 45° to 60°, since the twist
    across those stacks runs to 59° at the 95th percentile and the old bound read a third of
    them as crossovers; no step of the four drawn designs below falls between the two.
  - *Locks stay whole.* An import lock keeps its paired nucleotides: they are caged where the
    idealization places their helices. Before, they left the lock, a lock left with fewer than
    three sites was dropped, and a stem then hung from the motif by one backbone step (the
    1SER tRNA unit: its cage shrank to the 21 unpaired nucleotides and the unit had three
    whole-arm modes with no stiffness). Every design with a lock file is affected.
  - *`rnatwine import --cage cores`, the new default.* Every unpaired nucleotide the structure
    holds in place is locked with what holds it, whatever the cluster's size: the rigid
    clusters of the interaction network and the clusters of unexplained base contacts, outside
    library loops and connector sites. `contacts` (the old default) and `interactions` remain
    and lock only the large clusters. The 1SER tRNA unit imports with one lock of 31
    nucleotides, including the two variable-arm contacts; 7JQQ chain K, which had no lock,
    with seven over 65 of its 123 nucleotides, the three-way junction among them. A design
    folder keeps the lock file it has until it is imported again.
  - Measured on this build, adopted before and after: 5HT-A 182.37 to 181.33 pN·nm (C1' rms to
    7PTQ 10.86 to 10.79 Å); 6HB-C young 434.20 to 425.64 (to 7PTK 6.61 to 6.76 Å); the 5HT-B
    3X sheet 517.69 to 516.11 (mean distance to EMD-13592 2.12 to 2.11 Å); 5HT-B 205.19 to
    190.66 (to 7PTS 8.25 to 9.45 Å). 5HT-B has that second minimum under the old model too
    (192.45 when started from the new result, 9.48 Å); the relax from the drawing now reaches it. All converge with
    no hard clash and every kissing loop formed; 5HT-B ends on `converged_newton`.
  *Code:* `stacking::{SeamClass, seam_class, SEAM_TWIST_SD_DEG}`, `pipeline::{seam_classes,
  twist_complement}`, `units::COAXIAL_STEP_RUNG_DEG`, `idealize::place_lock_sites`,
  `import::CageScheme::Cores`. docs/physics.md ("Twist across a stack of two helices"),
  docs/pdb_import.md ("Locks").
- **mmCIF from the app.** The Export page's full-atom export offers mmCIF (`.cif`) beside `.pdb`,
  and proposes mmCIF for a structure whose strands, residues or atoms do not fit PDB's columns
  (`rnatwine_pdb::write::pdb_holds`).
- Fixed: the thermal fluctuation written into the B-factor column reaches an mmCIF file too
  (`B_iso_or_equiv`). Before, `relax --pdb out.cif` and the app left the column at zero while
  reporting it filled.
- Fixed: the status line no longer counts designs "needing a reference" under the standard
  kissing-loop template, which never reads a reference design.
- **Panel layout and loop handles.** The A/B comparison's two tables fit the side panel: the
  values keep their width and the metrics' names and the loop table's headings wrap, where the
  tables ran past the panel's edge and cut the B column. The Import structure window opens as
  tall as the app's window allows, its dot-bracket in a four-row box, so the loops, locks and
  quality table below it are in sight. Under Start editing, the Edit step says whether the
  saved design gets its pyFuRNAce `.json`. The Build start screen resolves the loop roles, so
  the handles of a design just opened mark the loops that still need one. Capture scripts take
  `camera = { pan = [right, down] }`, the points the model is moved in the view.
- **Capture mode.** `RNAtwine --capture <script.toml> <out dir>` (from the bundle,
  `bin/RNAtwine.app/Contents/MacOS/RNAtwine --capture ...`) takes screen captures of the app's
  own window as the GPU draws it. The window opens at the script's size in points and pixels per
  point. Each shot's state is made one change at a time and checked once nothing is computing: a
  design, saved setup or run file, a relax or a relax pictured under way, the step and page, the
  view, colors, camera and lamp, a selection and its card, the windows and the unsaved-runs
  dialog, a structure or map compared with, an editing session and an edit, a loop handle,
  From-runs blocks, a file opened. The window is then written to `<name>.png`, with
  `manifest.json` (section, caption, size, the 3D view's rectangle) and `capture.log` (each
  run's four numbers and each comparison). A state not reached is logged and the run goes on;
  the user's input is ignored, Esc stops the run, and the preferences are not written.
  `rnatwine-app/capture/si.toml` and `manual.toml` are the supplementary-figure and user-manual
  sets, the manual's shots named for the manual site's figure slots. `cargo run --release -p
  rnatwine-app --example capture_shots -- <script> <out>` drives the same scripts through the
  CPU harness. docs/app.md, "Capture mode".
- **Assemblies of relaxed runs (blocks).** A config can build its assembly from saved runs:
  `[[assembly.block]] run = "ring4.rtrun"` (`count = N` uses it N times) and
  `[[assembly.block_join]]` with `a`/`b` = `{ block, copy, site }`. The blocks expand into one
  ordinary assembly (copies numbered block by block, each block's joins and kept junction state
  carried, the copies of a block of another design cut from that design), built from the
  drawings with the junction-state search off, so the relaxed blocks supply only the start.
  Each block is fitted rigidly at its joins against the blocks placed before it; a block closing
  a cycle is fitted to all its joins at once. The report gives each fit's RMS, each block join's
  residual and the start overlap. `rnatwine relax --config` and `export-pdb --built --start
  --config` read such a config; the saved run file is an ordinary assembly run.
- **Build > From runs.** The same in the app: blocks from this session's runs or `.rtrun` files,
  joins between blocks offered from each block's open sites (*both ways* for a site joined to
  itself), **Place** draws the placed start with its fits, **Relax** relaxes it as one assembly;
  the result is an ordinary run. Load and Save block config.
- The slide buttons read **Slide +1 bp** and **Slide -1 bp**; hover names the helices.
- Fixed: the PDB export could arch two duplexes into one curved helix. When both strands end
  at the same base-pair step and the pairs are numbered to run on (`((((&((((` closing on
  `))))&))))`), the coarse segment spans both duplexes even when they sit side by side. The
  exporter fitted one bent helix across them, missing the sites by up to 2 nm. Exporter
  stacks are now cut at every such step (`place::cut_at_double_nicks`), and the export's
  stack line lists the cuts. Designs without one export as before, which includes every
  library design.
- Fixed: Edit could stop with "kissing loop(s) have no role" after a length edit. An edit can move
  a loop's halves apart in the drawing, and a loop drawn closed (close by the default rule) then
  had no role. The working copy now keeps every loop's role in force when editing began
  (`adjust::pin_roles`, also in `rnatwine adjust`), and a loop that had none holds the relax
  while the tab asks for one, instead of failing every later edit.

- **Slide a loop or motif along its helix in Edit.** Any loop or motif between two helices
  slides: a kissing loop between its two hairpin stems (its partner read from the pseudoknot
  table, so loops written as dots in the structure line slide too), and an internal loop,
  bulge, alpha kissing-loop bulge or locked motif between its outer and inner helix. The two
  buttons move one pair across it, the closing pairs travelling with the motif; at the bound
  (2 pairs) a button is grayed with the reason, and caps, junctions, the exterior loop and
  strand ends say why nothing slides. In Edit a click on a loop's handle selects that loop.
  `rnatwine adjust --edit NT:slide+` / `NT:slide-`. A slide and its reverse give a pyFuRNAce
  design's files back byte for byte.
- Fixed: a kissing-loop slide put the moved pair's bases on the wrong strands. Across a kissing
  loop one stem's 5' strand continues on the other's 3' strand; the moved pair now crosses
  strands, so every base keeps its strand line.
- Fixed: Finder's list view showed the generic app icon. The 16 and 32 px icon entries are now
  the classic RGB-and-mask kind (`is32`/`il32`, `s8mk`/`l8mk`); PNG in those slots is not read.

- **Lighting is in the Camera window, as a lamp dial** (`lamp.rs`), no longer in View options.
  An ivory ball lit as the model is, in the thermal-motion knob's bakelite, with a brass lamp
  to drag: the angle round the dial sets where the light comes from, the distance in from the
  rim how high it stands. Three small knobs set fill, rim and outline for the ground on screen;
  a push-button restores the defaults. No scales; hover for values. Lighting still lasts the
  session. A focused knob keeps the arrow keys instead of passing focus on.
- **Export lists every run of the session** (energy, termination, saved or not, which is on
  screen), each with View and Save..., and Save all unsaved... writes them into a folder as
  `<design>_run<n>.rtrun`, never over a file already there. Each run's run file is kept as it
  finishes, so any run saves as it was solved; Cmd+S saves the run on screen, and the Export
  badge counts the runs the list marks not saved. Load run is gone from Export.
- **One Open... for every file the app reads**, told apart by type and the files beside it,
  with the kinds listed under it (`rnatwine_run::open`): design files and pyFuRNAce `.json`
  open as designs, PDB/mmCIF and oxRNA configurations are imported, and an `.rtrun` opens its
  design under the run's settings and restores the run: its case built as a score builds it
  and measured at its coordinates, not solved again. The status gives its energy as saved, or
  as scored under this version beside the saved one. It replaces File... and Import structure....
- **Compare runs** (Inspect > Compare, `rnatwine compare --reference <run>.rtrun`): the run on
  screen against another run of the session or a run file. A run of the same design is matched
  nucleotide for nucleotide (RMSD of the nucleotide sites after superposition, the largest
  deviation, the overlay and the colors); an assembly's identical copies are tried under each
  labelling and the one used is said. A run of another design goes through the sequence match,
  else the shape fit. The comparison follows the run on screen, not the latest solve.
- Fixed: Export's relaxed `.dat`, relaxed pyFuRNAce `.json` and full-atom PDB wrote the latest
  run whatever run was on screen; they now write the run on screen, an earlier one from its own
  case restored from its run file.
- Fixed: viewing an earlier run measured it on the latest run's case whenever the nucleotide
  counts matched. A run solved under another model (flags beyond those choosing the start,
  assembly, junction state, loop roles, reference) is now restored and drawn on its own case.
- **Compare with experiment (Inspect > Compare, `rnatwine compare`).** A PDB/mmCIF structure
  or an MRC/CCP4 map: sequence-matched chains give a C1' RMSD after superposition; anything
  else, and maps, a rigid ICP fit (mirror image tried for maps), with the mean distance, the
  share inside the contour and the share of the reference covered. The reference is drawn over
  the model and a color mode shows each nucleotide's distance. Replaces the placeholder tab.
- **Exported images have the screen's colors.** The window's surface is not sRGB, so the
  offscreen target is `Rgba8Unorm` too (it was `Rgba8UnormSrgb`, which encoded the colors a
  second time and gave a paler picture); the CPU rasteriser writes its colors as given.
- **Thermal motion** (was Breathe): one control, the mode amplitude as a share of
  sqrt(kT/lambda) at 310 K, set with a pointer knob (`knob.rs`); turning it up starts the motion.
  The mode search widens (52, 104, 208, 320 modes) until eight collective modes are found, so
  a design whose lowest modes are loose loops and unstable modes still gets motions of the
  whole. The "floppy modes limited" note is gone (a drawing safeguard, not a finding).
- **Plain tubes** for the twine view (View options, remembered).
- **Full-atom view: phosphate oxygens bonded.** The placement templates name them `OP1`/`OP2`
  and the bond table `O1P`/`O2P`; lookups now go by the normalized name, so they no longer
  float free.
- **PDB and mmCIF exports use modern atom names** (`OP1`, `OP2`, `OP3`, `C1'`) whatever the
  template or library wrote; mmCIF quotes primed names.
- The nucleotide card's context ladder colors the bracketed nucleotide and its partner as the
  rings in the view are; the View options text is shorter.

- **Driver-first closing of clasps (`kl_close_order`, `kl_close_keys`).** Under
  `kl_close_order = "driver_first"` a tile's clasps (loops with role close that the drawing
  leaves open) close one stage at a time before the usual solves: the driver alone, the others
  given the role open, each next stage adding one, in the order `kl_close_keys` names, else the
  nearest first. The schedule only: the usual solves carry every loop, so the energy function and
  `score` are unchanged and the final energy compares with a `together` run's. A driver not
  seated after its stage sets the stages aside; the report's `kl close order` lines say so.
  `"together"` (the default) is the schedule as before, bit for bit. *Code:* `kl_close`,
  `session::close_in_order`, `config::KlCloseOrder`; a two-clasp fixture
  (`rnatwine_fixture::two_open_loops`).

- **Solver speed; results unchanged (refactor step R15).** The pooled evaluation claims its terms
  longest first, by each term's time in the previous evaluation, and sums the term buffers on all
  of its threads in chunks, each entry still adding its terms in the serial order. The gradient
  buffer is reused between evaluations. Every result is bit-identical to R14's at any thread
  count; a single solve at 4 threads runs about 8% more iterations per second, and a 1-thread
  solve is unchanged. Short chains are shared under the loop roles their build resolves, not the
  roles a config states, so two setups of one design that resolve alike relax one short chain
  (4 such pairs in the library). Short-chain files from R14 are not read (new key). *Code:*
  `solve::pool` (`TermPool::finish_into`, `reorder`), `solve::elastic` (`take_grad`,
  `recycle_grad`), `session::short_chain_key`.

- **Duplex mechanics calibrated, and a per-step torsional complement (refactor step R14).** The
  twist term now also restrains each step's rise and its rise-twist coupling (`helix_rise_k`
  850 pN/nm, `helix_rise_twist_k` 45 pN/rad). On a stack of 18 bp or more the rise is read on
  three one-turn chords half a turn apart, weighted so the bp-midpoint offsets cancel and a bend
  does not read as rise; a shorter stack reads its twist chord's length. A step whose built rise
  is more than 20% off the ideal duplex's read keeps its twist part alone, and a motif re-rest
  whose rise read leaves the motif keeps the incoming rise rest; the run log's `helix rise` line
  and the provenance count both. Each twist step's stiffness is `max(0, K* - K_truss)`
  (`twist_complement_k` K* = 1145 pN·nm/rad²): `K_truss` is the bonded truss's own stiffness
  against that step's twist, `1/(b' H^-1 b)` with `H` the material Hessian of every stretch edge
  and bend triple, topology and stiffness as built, on the stacks' ideal duplexes superposed on
  the built sites (rests re-read there, so no prestress and no dependence on drawing noise). The
  run log's `twist complement` line gives the distribution and the terms the truss leaves out.
  On a ring solved as one, each step's `K_truss` is averaged over its images in the other copies,
  so the copies are modelled alike. A stack under 8 bp carries K* onto its read by the read's
  gain. The complement needs `twist_axis = "one_turn"`; `configs/coax_off.toml` pins the R14
  terms off.
  `twist_scale` (0.035) is the uniform stiffness used only with the complement off;
  `axis_bend_lp_scale` 1.13. A duplex now relaxes to S 345-369 pN, C 99.5-101 nm, D 10.5-12.2
  and Lp 59-62 nm at 298 K on all seven sources at 40-160 bp (R12: Lp 55-57 nm, C about twice
  Lipfert's). Young 6HB-C (7PTK, clasp isomer 1): C1' rms 0.715 -> 0.675 nm, no flipped step.
  A ring scan prints each ring's flipped-step count. Every flag is written to a saved run; a run
  file written before R14 lacks the new keys and reloads under the R14 values. *Code:*
  `solve::twist` (`rise_stencil`, `stencil_rise`, `set_complement`), `pipeline::twist_complement`,
  `solve::ElasticModel::truss_at`, `ring_scan::RingRow::flipped`.

- **Two rules of the bent-copy start (refactor step R12).** The short chain is also relaxed from
  seeds that put the drawn copy on its screw, at the screw's own turn and each seed turn
  (`with_drawn_copies`; LCS16's 4-copy chain 56 deg / 1,460.7 -> 173.5 deg / 504.8 pN·nm). An
  open chain's start whose unjoined copies pass through each other has its screw's rise changed
  by the least multiple of 0.25 nm that clears them (`clear_pitch`; 3H-4DT chain8 4,484 ->
  845.2 pN·nm). Short-chain files from earlier builds are not read (new key). Neither touches a
  design drawn in pyFuRNAce: none takes a bent-copy start. *Code:* `model::bent_start`,
  `session::bent_start`.
- **Imported helices are ideal A-form (refactor step R12).** Every paired region of a design's
  imported coordinates (an import manifest, or a blueprint's tagged cells) is a helix: the
  design's cWW runs of 2 bp or more, and the runs the import annotator finds that the design
  does not declare (pseudoknots, PX cohesion pairs, kissing-loop helices no template covers),
  which join the pairs. Each run is placed on the ideal duplex, piecewise over 11-bp windows. A
  motif lock's nucleotides in a run move to the helix; the rest of the lock keeps its
  coordinates, and a lock left under 3 sites is dropped. Crossover steps at a released lock or an
  added run rest at their built length. Imported stems keep their axis-bend windows: 55.5-56.4
  nm persistence length against 22-24 nm before (duplex calibration). Drawn designs are
  unchanged. The report's `motif lock` line gives the counts. Tetrahymena monomer: 3 runs added
  (P13, P14, P7), 238 nt moved, 98 lock nt released, rms to 7R6N chain A 0.283 -> 0.268 nm.
  *Code:* `model::idealize` (`apply`, `place_run`, `release_from_locks`), `CaseInputs::
  junction_kept`, `Export::carried_nt`.
- **An assembly's cage-ramp stages stop at 20,000 iterations** (`CAGE_RAMP_ASSEMBLY_STAGE_MAXITER`
  = `PRECOND_FROM_ITER`, the end of the plain phase). They had run to convergence, and in the R8
  seed study their preconditioned tails were 79 % of the staged relax and 45 % of all start time.
  A single copy keeps its 3000 cap, and the final relax at full stiffness still converges.
  Measured on 15 jobs (9 study chains, 3 deposits, 3 rings): 0.76 of the CPU (0.35-2.42 per job).
  Deposits reach the same minimum, at most 0.06 nm apart. Chains and rings move between
  neighbouring minima, 4 jobs more than 1 kT higher and 4 lower: LCS16_chain24 6160.500 ->
  5975.115, RZB13-24_chain12 2685.883 -> 2723.516, Trapazoid-120 ring5_AFM 1317.939 -> 1395.526.
  *Code:* `cageramp::stage_options`, `CAGE_RAMP_ASSEMBLY_STAGE_MAXITER`.
- **Seeded short chains, minimum-first starts and shared short chains (refactor step R8).**
  - *Seeds* (`--short-chain-seeds 4|10|20`, default 4). The bent-copy start's short chain is
    relaxed from the drawing and then again from seeds: its middle unit turned by fixed
    offsets per unit, nested so each set holds the smaller (`SHORT_CHAIN_SEED_TURNS_DEG`):
    4 = +-60, +-120; 10 adds +-10, +-20, +-30; 20 adds +-5, +-15, +-25, +-40, +-50. The seed
    relaxes run side by side. Every distinct minimum within 10 kT of the lowest
    (`SHORT_CHAIN_WINDOW_KT`) gives the long chain its own turn scan, and a ring one belt per
    minimum. Two minima are distinct when their energies differ by more than 0.1 kT or their
    middle units' screws by more than 1 degree.
  - *Minimum-first* (`SHORT_CHAIN_KEEP_MINIMA` = 3). With more than three minima, each
    minimum's first start (no extra turn) relaxes first, and only the three whose first start
    ended lowest get the rest of their seven-turn scan.
  - Measured (seed study, all starts relaxed), pN·nm: LCS16_chain24 14063.528 → 6160.500 and
    RZB13-24_chain12 2800.026 → 2685.883, both at 4 seeds; LZB15_chain22 5146.463 → 5124.679
    (4) → 5082.934 (10); LZB13_chain8 1718.826 at 4 and 1694.357 at 10. Seeds 10 and 20
    lowered some long chains by up to 11 kT more, about as much as solver settings alone move
    the best start found on these chains (±10 kT).
  - *One short chain for a ring and its chain.* The short chain no longer takes the ring
    placement flags (`assembly_expand`, `assembly_belt_chord`) or the strain report, so a ring's
    bent belt and the open chain of the same joins relax the same short chain.
  - *Shared short chains.* `--short-chains DIR` reads a short-chain set keyed by design, joins,
    flags and seeds when an earlier run left one, and leaves its own (`RNATWINE-SHORT 1`). `rnatwine
    short-chains <design> --config <cfg>` relaxes one set and nothing else.
  - `--save-starts DIR` writes every relaxed start as a run file beside the one kept.
  - `session::solve_bent_starts`, `session::distinct_short_chains`, `model::bent_start`.
- **Ring scans in two phases (refactor step R8).** `ring-scan --rings-only --save-rings DIR`
  relaxes the rings alone and saves each as `ring<n>.rtrun`. `ring-scan --chains-from DIR`
  relaxes the chains alone, their ring starts read from there (the chain's own size, and one
  copy larger and smaller where saved). One job per size each way; the per-size CSVs merge into
  the one-job table. On RZB14-25 sizes 10-15, every ring, chain and start energy matched the
  one-job scan. `ring_scan::scan_rings`, `ring_scan::scan_chains`.
- **Solver speed (refactor step R8).**
  - The L-BFGS two-loop is fused and allocates nothing. Its dot products sum eight partial
    sums in a fixed order, so the result is the same at any thread count.
  - KLRegister, KLPose, BendBalance and axis_bend no longer allocate per evaluation.
  - The curl axis is fitted by Householder QR, then a 3-row Jacobi (`linalg::svd_right_tall`).
  - The xo_bend gradient is exact (reverse mode through its atan2); it was a central
    difference, 120 readings per record per evaluation. The energy is bit-identical.
  - Per iteration at one thread: 9SD9 469 → 238 µs, ring4 420 → 207 µs, LZB13_chain8 224 →
    141 µs.
  - Last-digit changes send some solves into other basins of multi-basin designs: the same
    start reaches a reproducible minimum, but not always the one it reached before.

- **A facing dimer named for its joined loop's other isomer starts in it (refactor step R7).**
  The facing start (`model::assembly::facing_plan`) was cut with the joined loop as drawn, so
  `clasp_isomer_other` naming that loop changed only the join fit's seat. Every 6HBC_prog dimer
  of the W1 series relaxed with its joined loop in the drawn isomer, and the series' 20 runs came
  to 11 distinct states. The facing start now turns every named loop's hairpins, the joined one
  included, and its note names the isomer. Measured on the default protocol: site 1 (the 9ZCC
  setup) 466.149 → 779.626 pN·nm, barrels 11.8 nm at 6° → 8.2 nm at 57° (deposit 9.9 nm, 31°);
  sites 3, 4, 5 give states of their own; site 2 relaxes back to the drawn state.
- **`score` builds the junction state the run kept (refactor step R7).** A junction-state
  search keeps its lowest state in the run file (`[[assembly.pivot]]`), but `score --coords
  <run file>` with the run's config built the drawn state unless the config named a pivot, so it
  scored the run's coordinates under another model. Now the config's pivot wins; else the run
  file's kept state, when its copies and joins are the config's; with no config the run file's
  whole `[assembly]`. The score prints a `junction state` line. Measured: 6HBC_prog's
  type-1 dimer (kept state [474, 505, 542, 566] +1) scored 66396.929347 and scores 355.708812,
  its relax energy. `runfile::assembly_for_score`.
- **The ring start no longer changes the energy function (refactor step R6).** The ring
  construction about the copy's smallest principal axis (`assembly_expand`; the ring-start
  search's `Ring`, run with `assembly_belt = false`) replaced the walk's poses in the build, so
  the inter-copy rests came from the ring and not from the placement walk: the ring start relaxed
  under another model than the search's other starts and than a `score` of its own result under
  the run's flags. It is now a start only, as the belt is (`AssemblyPlan::start_nm`), and the
  build, its rests and the joins' seats stay the walk's. Measured: `3x_ring6` reported 1074.667
  pN·nm for coordinates that score 1102.552 (all in `stretch`); the fixed relax reports 1061.276
  and scores 1061.276. Rings whose ring and walk builds give the same rests are unchanged.
  Since P8f. `model::assembly::replicate`.
- Term evaluation does not fan out on a thread marked serial (`solve::pool::set_serial_on_this_thread`):
  the concurrent bent-copy starts gave each start up to as many term threads again. Results
  are unchanged (the sum order is fixed).
- **Bent-copy start, exact-Hessian preconditioned solver, negative-curvature check and thermal
  spread (refactor step R5).**
  - *Start* (`assembly_bent_start`, on): a chain or ring whose joins repeat every `p` copies is
    started from the open chain of `3p + 1` copies with the same joins, relaxed first. A chain
    starts as copies of that chain's bent middle unit along its screw, at seven turns (the
    short chain's own and -1.5 to +1.5 degrees a unit), each relaxed and the lowest kept (the
    starts relax several at once, each serial, within the thread cap; same result); a
    ring's search adds the bent unit's belt as a fourth start. Lattices, copies cut from
    several designs, junction pivots and join lists with no repeat start as before, with a
    notice. `model::bent_start`, `session::solve_bent_starts`.
  - *Solver*: from iteration 20,000 with |g| at or below 1 pN, L-BFGS starts its two-loop
    recursion from the inverse of the Hessian made positive definite (`L |D| L'` of the
    coloured finite-difference Hessian plus a 1e-4 pN/nm ridge, rebuilt every 200 iterations;
    `solve::hessian`, `solve::sparse_ldlt`, `solve::precond`). New stop: the Newton decrement
    at or below 0.1 kT, confirmed by the energy and the gradient (`converged_newton`). The shape
    stop no longer ends a relax; it stays for the domain-bend drive. Every term declares its
    coupled sites (`Term::couplings`). New dependency: `faer` 0.24.4 (sparse LDL^T).
  - *After the final stage*: the lowest modes by shift-invert Lanczos; a mode below -1e-3
    pN/nm is escaped along (at most three times), and the harmonic RMSF per nucleotide at 310 K
    is printed, written to `<out>.rmsf.csv` and to the `--pdb` B-factor column as RMSF in A (a
    REMARK says it is not a B-factor; 999.99 marks a nucleotide the spread does not determine)
    (`solve::modes`).
- **The agent skill is for any coding agent.** It moved from `.claude/skills/rnatwine/` to
  `skills/rnatwine/` (`SKILL.md` and `scripts/rnatwine_tools.py`), and a root `AGENTS.md` points
  agents to it with the build, test and reporting rules. `.claude/skills/rnatwine/SKILL.md` is a
  pointer, so tools that look there still find it. The skill now describes the shipped library
  and `bin/`, and its parameter example names real flags. A CLI test
  (`rnatwine-cli/src/tests/skill.rs`) checks the skill against the code: every command and
  option it writes, every flag it sets (and none removed), the shape-stop numbers it quotes,
  and every repository path it names.
- **A shape stop for long solves, and a 4M ceiling (refactor step K2).** The shape stop (`lbfgs::ShapeStop`): from
  iteration 100k of a solve on, every 20000 iterations its positions are superposed on those one window earlier, and a
  solve whose shape moved less than 0.025 nm rms stops, labelled `settled` ("shape moved < 0.025 nm over the last 20000
  iterations; NOT a minimum") everywhere a termination is reported (run summary, report, app, history, progress line).
  The iteration ceiling is raised from 400k to 4M (`lbfgs::MAXITER`, the `plain_maxiter` default and
  `configs/adopted.toml`, and the drive's `DOM_BEND_MAXITER`), so a solve that hit 400k now runs until its shape
  settles or it converges. The threshold is chosen from a calibration at 0.01, 0.025 and 0.05 nm
  ([docs/numerics.md](docs/numerics.md)).
- **One superposition (refactor step K1).** Every rigid fit is `linalg::rigid_align` (`R·p + t`), with two thin
  helpers, `linalg::rigid_fit` (adds the rms) and `linalg::align_onto` (returns the moved points). Removed:
  `klregister::{kabsch, svd3}` and their matrix helpers, `report::{kabsch_align, kabsch_rotation}`, `helixfit::kabsch`,
  `motif_lock::kabsch_rmsd`.
  - The fits agree with the old ones to roundoff on non-degenerate inputs (rotation entries within 6.2e-12, and 4.3e-11
    where the points are nearly planar, on the equivalence cases), but results are not bit-identical, and a run that sits at
    a branch point lands in another minimum: on the equivalence harness the C04 ring of two, the C08 walk (4.169 ->
    13.021, the branch point the step A sensitivity check found; the old Jacobi fit and its plain arithmetic at the two
    KL-register target fits alone give 4.169 back) and C20 converge elsewhere, and C09 moves at its 3000-iteration cap.
    The `score --bits` total energies of the 198 figure models move by at most 4.3e-14 relative. The ROAD 3H-4DT ring scan
    still picks 5, now by 4.3 kT (closure 16.9 kT at 5, 21.2 at 4; P8f had 26.4 and 26.6): ring 5 relaxes from another
    start to 681.436 pN nm (P8f 684.263) and its open chain to 609.01 (P8f 571.32).
  - Two old fits were wrong on degenerate inputs, and the merge changes what they reported. `report::kabsch_align`
    (the `RMSD from built` line, the scene's displacement colours) paired two independent SVDs, so with two equal
    singular values (a symmetric ring) its rotation was not the best one (on C05's ring of five, an rms of 2.049 nm
    where the best superposition gives 1.967).
    `rigid_align` itself returned a matrix that was not a rotation when one singular value was roundoff (three points,
    or a plane): it now drops such a direction (`RIGID_ALIGN_RANK_TOL`, 1e-12 of the largest) and rebuilds it, which
    fixes the strand-end orientations `local_rotations` writes into `.dat` files and copy placement from coplanar join
    sites, which was a shear (no figure model has such sites: their scores are unchanged; a synthetic bKL fixture did,
    and `bkl_joins_floor_their_contacts_alike_in_either_order` is ignored until it has join sites off one plane). A
    full-rank fit takes the same arithmetic as before.
- **Code that does not run is removed (refactor step A).** Every shipped output is bit-identical except the
  messages and written files listed below (checked on the equivalence harness: 198 figure-model scores and 76 CLI
  cases).
  - `score --bits` prints every energy as its exact f64 and a gradient hash.
  - The `PROBE_*` environment switches and the oracles behind them are removed, with the `PROBE motif rests:` line
    they printed unconditionally.
  - The legacy presets (`Flags::legacy_python`, `CaseOptions::legacy_python`, `ExportOptions::legacy_python`) are
    retired, and 92 flags that only ever ran at one value are removed; the code is fixed at that value. A config may
    still name a removed flag at its fixed value (every saved run does) and it is ignored; any other value is refused
    by name ([docs/config.md](docs/config.md)). Written configs and run headers no longer list them. Removed:
    `akl_unit`, `aptamer_motif`, `assembly_belt_radius_nm`, `assembly_facing`, `assembly_join_stack`, `assembly_palindromic_sites`, `assembly_place_all_joins`, `axis_bend_onset_deg`, `backbone_wall`, `bend_polish`, `bend_polish_maxiter`, `brace_long_scale`, `bulge_pairs`, `bulge_rest`, `capsule_chain_local`, `capsule_radius_nm`, `capsules`, `clasp_joins`, `clasp_retighten`, `coax_chain`, `coaxial_seam_stack`, `contact_mode`, `crossover_band`, `crossover_rest`, `crossover_rest_target`, `crossover_scale`, `curl_frozen_axis`, `curl_term`, `curvature_scale`, `curvature_wall`, `degenerate_step_repair`, `dom_bend_copy_domain`, `dom_bend_maxiter`, `dom_bend_precondition`, `dom_bend_schedule`, `dom_bend_stage_stall`, `duplex_rest_source`, `export_seam_span`, `junction_state_cut`, `junction_state_workers`, `k_rep`, `kl_bend_balance`, `kl_bend_balance_k`, `kl_bkl_motif`, `kl_break_dg_scale`, `kl_break_per_copy`, `kl_cage_ramp`, `kl_cage_ramp_converge`, `kl_coax_axis`, `kl_coaxial`, `kl_coaxial_n_stem`, `kl_coaxial_scale`, `kl_context_select`, `kl_fixture_k`, `kl_half_all`, `kl_half_k`, `kl_hih_motif`, `kl_pose_scale`, `kl_register`, `kl_register_scale`, `kl_release_flank`, `kl_stem_braces`, `kl_template`, `loop_roles_default`, `min_bp`, `motif_boundary_brace`, `motif_capsule`, `motif_lock`, `motif_lock_unpaired`, `motif_lock_validate`, `natural_junction`, `nick_bend_scale`, `propeller_live_shaft`, `propeller_term`, `reference_dat`, `reference_txt`, `rigid_stage`, `rigid_stage_maxiter`, `rigid_stage_schedule`, `seam_braces`, `seat_drawn_cells`, `segment_split_declared`, `ss_linker_free`, `stack_axis_smooth`, `stack_fit`, `stall_kick_nm`, `twist_band`, `twist_term`, `twist_under_penalty`, `xo_bend_k`, `xo_propeller_offset_deg`, `xo_propeller_scale`.
  - The code paths behind other values are gone: the staged rigid-body drive, the bending polish, the domain-bend copy
    block, the curvature wall and its ramp, the twist band, curl's frozen-axis gradient, the fixed propeller shaft,
    the centroid KL coaxial term, the caged-motif capsule envelopes, the cage/helix boundary brace, the library
    aptamer cage, the single-stranded linker ceiling, the grid and frame-propagated stack fits and the seam-spanned
    export stacks, the second loader pipeline (`load_and_solve*`, `load_built_only`) and the `render-fixtures` and
    `bench-instancing` binaries, and functions nothing calls.
  - Messages and files that change: a config writing `coax_chain = true` now gets the removed-flag message; the
    `parameters` line no longer lists `kl_bkl_motif`; the `KL FLAG kl_context_select` / `kl_hih_motif` provenance
    records are no longer written; `grow --save-joins` and growth snapshots no longer write
    `[flags] assembly_palindromic_sites = true`.
  - `curl_polish` is kept but has nothing to switch: no attached term has an approximate gradient any more.
- **`library/`: the inputs that regenerate every figure model.** 73 designs with their setups beside them and start files;
  `figures.csv` (229 commands, paths relative to `library/`); `designs.csv` (each design's origin: 4 pyFuRNAce-native,
  4 ROCK blueprints carrying imported motif 3D, 65 imported from atomistic models); `references.csv` and
  `fetch_references.py`, which fetch the compared deposits (RCSB, EMDB) instead of shipping them. Only files rnatwine
  reads are included (checked with `inventory` on every design and one relax per family). The imported designs are
  as imported; their pyFuRNAce rebuild waits on an exporter change. No code changes.
- **Stack truss stiffness `k_stack_scale` 0.25 -> 4.0 (P8f).** The adopted rescale of edges built at `K_STACK`. At
  0.25 the stems carrying joining kissing loops bent at about a quarter of dsRNA's cost, and the ROAD 3H-4DT ring scan
  picked a ring of 3; at 4.0 it picks the observed 5, narrowly (0.2 kT below 4). 7PTL/7PTK RMSD, the EMD-13592 sheet twist and its map fit are
  unchanged within 0.01 nm. Results equal P8d with `--set k_stack_scale=4.0` bit for bit (checked on 6HB-C young). Ring scans of small strained
  rings run up to 2.5x longer. Persistence length on the ideal stack: truss 27.4 nm (was 14.4), truss + axis_bend 73.4 nm
  (was 60.4); the calibration test now checks the measured dsRNA range 55-79 nm (Lipfert 2014, Abels 2005, Kebbekus 1995).
- **One steric rule for every bead pair the report counts (`contact`, P8d); `nick_contact` is removed.** Every pair
  the report's clash finder counts repels as 1/2 k_rep (d0 - d)^2 below d0 = 0.28 nm, with the existing k_rep. Those
  pairs are at least 12 apart in index, with no base pair between either nucleotide or a neighbour of it and the
  other or a neighbour of it. The energy is zero at and beyond d0. Unpaired, paired, across-nick, within-copy and
  between-copy pairs all take the same rule, read from the pairs and the coordinates alone. No parameter or flag is
  added.
  - Basis (ground truth): in a fixed-coordinate contact census of 36 imported deposits, no non-excluded pair is closer
    than 0.287 nm (5HTA_TC, inside a motif). Across-nick pairs reach 0.364 nm and unpaired ones 0.318 nm, and no pair
    of two paired nucleotides is closer than 0.528 nm. `nick_contact`'s onset, 0.47 nm, sat above 54 real across-nick
    pairs in 14 deposits.
  - One constant: the report's hard-clash line is now d0 - 0.02 = 0.26 nm (it was 0.45 nm), labelled "hard clashes
    (<0.26 nm)", and the drawn-motif self-clash check (`motif_check`) uses the same line. Hard-clash counts from
    before this entry are at 0.45 nm and are not comparable.
  - `nick_contact` (`solve/nickcontact.rs`, added above) is removed. Across-nick pairs closer than 12 in index are
    excluded by the report rule and are no longer priced.
  - Neighbours come from a Verlet list (skin 0.30 nm), rebuilt when a bead has moved half the skin. It is a cache:
    the energy and gradient equal a fresh search's to the bit.
  - CPU: one evaluation at fixed coordinates costs 0.98-1.014x the previous release (LCS16 chain of 24, Strip_3x chain
    of 16, RZB14-36 double chain of 24; 1 and 3 threads). On a smoke tier of 14 end-to-end runs (both releases at the
    same thread count) the median wall is 0.99x and the median solver time 1.05x.
  - Shipped scores: 46 of the 90 distinct endpoints score differently at their own coordinates, each with a pair under
    0.28 nm or an active `nick_contact`; these are rerun. The other 44 score identically to the bit. Example: the flat
    RA tectoRNA square relaxes to 4.100238 pN nm under both, with hard clashes under 0.26 nm 4 -> 0. The RZB14-25 rings
    keep their previous models (C.G.): their only change is `nick_contact`'s residual, about 0.007 pN nm.
  - Tests: +5 (`solve_steric`: the rule counts exactly the report's pairs; the report line sits one margin below the
    onset; zero beyond the onset, finite-difference gradient below it; the cache equals a fresh search to the bit;
    the hard-clash label names the shared line), -2 (`solve_nickcontact`). Workspace: 1551 passed, 0 failed,
    2 ignored. clippy -D warnings and fmt are clean.

- **Motif footprints relax on the motif's own geometry (template-consistent rests).** A kissing-loop or bKL join's
  footprint used to be caged and seated on its motif. Every stretch edge, bend triple and twist step inside it,
  though, kept the rest read on the drawn tile, so the relax pulled the seated motif back toward the drawing. The
  relaxed ladders over-wound: LCS27 chain of 15 at 29.0 deg per tile, pitch 6.8 nm, fit IoU 0.21.
  Now every element lying wholly within one footprint and its abutting helices takes its rest from the template,
  in one of three classes:
  - held: every nucleotide is a caged motif site; the rest is read on the template.
  - seated: the element touches a site; the rest is read on that footprint's laid run.
  - run interior: none of its nucleotides is a site; the rest is the model's ideal A-form duplex.

  Each abutting helix is laid as the model's ideal A-form duplex from the template's two terminal pairs. An element
  is classified by where its nucleotides sit. A tie between two footprints goes to the nearer one, then to the one
  on its own copy, so every copy of an assembly (a ring's closing copy included) chooses alike. All other elements
  keep their rests. No parameter or flag is added.
  Results at the release candidate:
  - LCS27: 3,522.87 pN nm, 10.6 deg per tile, straightness 0.994, IoU 0.53.
  - LZB13 chain of 23: 10.4 tiles per turn. LZB15 chain of 22: 6.4.
  - TO1-2 antiprism (hier): 696.06 pN nm (BB 1,195.56), plane spacing 6.35 nm, twist 64.8 deg.
  - Deposit 5HTA_TC: 588.33 -> 73.35 pN nm relaxed (67.05 before nick_contact), almost all of it the held KL
    duplex's stretch (-414) and twist (-87) rests.
- **A ring's KL capsule pseudo-segment is read on its own copy.** The four-pair sampling of a KL capsule read the
  strand order of the declaration, so the cut depended on which half was declared first. It now reads copy-relatively.
  At the drawn coordinates no shipped score changes (LCS27 7,461.067261, LZB13 10,919.072225).
- **kl_coax anchoring is read within each copy.** The anchoring records were read on the start placement, so a
  relax started without them scored differently from its own result. They are now read on each copy's drawn
  geometry. At the drawn coordinates only RZB14-36 changes, by -992.131560 pN nm (chain of 8: 4,471.412453 ->
  3,479.280893; ring of 9: 6,175.343725 -> 5,183.212165).
- **Bases stacked across a nick or crossover can no longer pass through each other (`nick_contact`).** No steric
  term saw such a pair. The solve has no bead repulsion, the capsules skip it, and the seam's bend triples hold it
  as a leg. Under the template rests the 3H-3DT ring of 8 pressed G249 onto U324 at 0.438 nm in every copy.
  - Which pairs: every pair, not covalently bonded, whose base-pair partners are one covalent step apart. Read from
    the case's pairs and strands, joins between copies included.
  - Energy: 1/2 k_rep (d0 - d)^2 below d0 = `CLASH_HARD_NM + FLOOR_MARGIN_NM` (0.47 nm), with the existing k_rep. Zero
    at and beyond d0, so the nick stays free to bend.
  - Effect: the 3H-3DT ring of 8 now relaxes with 0 hard clashes. At the drawn coordinates the term adds energy only
    where such a pair is closer than 0.47 nm: the 3H-3DT ring of 8 3,089.154024 -> 3,090.728013, the 3H-3DT dimer
    712.171106 -> 713.781987, and deposit 5HTA_TC 588.329304 -> 597.660667. The TO1-2 antiprism is unchanged.
- **Propeller gradient is one-sided at the twist-conditioning taper's corners.** The batched central differences
  (h = 1e-5 nm) were wrong by about 7% (relative) wherever a record's stencil straddled a corner of the taper (0.05 or
  0.20 nm), and that stalled some relaxes. Such a record now takes a second-order one-sided stencil (step h/10) on the
  side its length lies on: 2.0e-6 relative error against the exact derivative. Everywhere else the gradient is
  bit-identical to the previous release. The energy is unchanged at any coordinates.
- **Seam braces no longer depend on where a ring's copies were placed.** A seam stack brace took its partner pair from
  the whole placed assembly, so two starts of the same ring could relax different models. At the Trapazoid-120 ring of
  7, the belt start had 28 inter-copy braces that the ring start lacked (relaxed 6,523.10 pN nm, rescored
  52,512,295). Braces are now read in each copy's own geometry and in each inter-copy join's seated pose, with the
  same rise and angle limits. A tie within rounding goes copy-relatively, never by declaration order. Every start
  of a ring now relaxes and scores the same model: Trapazoid-120 rings of 3, 4 and 7 score their relaxed endpoints
  exactly from all three starts. Designs that are not assemblies are unchanged.

- **Every join seats its own motif (capsule fix, bKL regression).** Since the coaxial chains are
  walked inside each copy (`coax_chains_in_units`, 2026-10-17), a capsule pair between copies is
  floored only where a join defines it, and a branched kissing-loop join defined almost none of
  its own contacts: it was placed and seated on the six-pair KL entry its length selects, only
  two helix capsules could hold its sides, and its motif's contacts between the two copies (the
  hairpin half's 5' linker `fI_5a`/`fI_5b` against the partner copy's C5 stem, the stems'
  terminal pairs) took the full contact distance. The CZB12b11 cage of 4 relaxed to 4,456.869 pN
  nm (capsule 1,572.73; 2,109.084 with those pairs exempt as before), LZB13 chain of 23 to
  23,515.450 (capsule 7,542.57) and LZB15 chain of 22 to 21,316.746 (capsule 6,733.15), the
  LZB15 ladder wound shut (83.1 +/- 12.2 deg per tile against rev12's 31.0 +/- 14.4). Now (1) a
  six-pair join of a hairpin half with a bulge half is placed and seated on the bKL motif, as
  the build cages it (`kl_bkl_motif`; the report's motif line reads `bKL motif for 6 bp`); (2)
  each caged loop under the motif template carries its motif footprint
  (`RelaxationCase::motif_footprint`: the loop, the abutting helices' terminal pairs and the
  flanks, each nucleotide with its motif site, and each abutting helix's stacked run; none for a
  duplex-register or A-form join), which joins the join's sides (`JoinHalves::with_motif`,
  `JoinHalves::owns`); (3) between copies a pair of two one-copy capsules is floored by every
  join whose two sides they hold (a helix capsule by any nucleotide of a side, a free-strand or
  motif capsule by a motif site), at the largest of those joins' seated separations less
  `FLOOR_MARGIN_NM`, whatever order the joins are listed in; (4) on a join's seat its footprint
  stands on the motif's own geometry: the motif's sites, fitted on the seated loop, replace the
  drawn ones, and each abutting helix follows its terminal pairs' sites rigidly. No parameter or
  flag is added; the margin is unchanged. Measured against the BA tree: the cage 2,073.946
  (converged, 19,668 iterations, 8/8 formed, capsule 0.94; the rev12 coordinates score 0.233 of
  capsule, 3,740.674 before); LZB13 10,919.072 (converged, 138,057; capsule 3.62; 48.6 +/- 8.8
  deg per tile over copies 3-20, 42.3 +/- 11.6 before, rev12 36.1 +/- 9.3; C1' rms to rev12 8.78
  nm, 9.53 before); LZB15 10,485.390 (converged, 156,412; capsule 3.93; 37.2 +/- 9.8 deg per
  tile, rise 4.29 nm against rev12's 3.94; rms to rev12 8.80 nm, 12.34 before). Bit-identical
  (coordinates equal): the 5HTB_3X sheet, 5HT-A, 5HT-B, the mature and young 6HB-C, the three
  deposit fixtures, the four ROCK assemblies (AzoGI-T, FMNrsw-T, TetGI-T, TetGI-D: no KL120
  footprint floor binds), the aKL 3x ring of 6, the pRNA F-J foot of 5 (A-form joins: no
  footprint), the warm type-2 dimer. Six-pair joins move where a footprint floor binds: the
  TO1-2 antiprism from the hs start 1,179.099 (1,199.947; warp 0.46 / 0.55 nm against 0.37 /
  0.51), from the hier start 1,195.562 (1,206.727; warp 0.37 / 0.37 against 0.34 / 0.35); the
  cold and warm type-1 dimer reach the same energy (350.936161) by another path (0.037 / 0.003
  nm rms; 9SD9 / 9ZC8 1.6968 / 1.6574 nm against 1.6969 / 1.6575), the type-2 dimer cold and
  warm bit-identical. The ROAD ring guards (3H-3DT 7-9, Trapazoid-120 4-6, 3H-4DT 3-8) reproduce
  BA's ring and chain energies, closures, formed counts and clashes to the printed digit (no
  footprint floor binds there): the published sizes rank as on BA. Read on the drawn seat
  instead of the motif's geometry, the cage stayed at 4,438.185 (the drawn linker sits 1.70 /
  1.76 nm from the C5 stem, past the 1.30 nm full distance); a free-strand capsule floored over
  a duplex join's flank (no motif places it) let TO1-2's sticky-end termini close to 0.20 nm (10
  and 11 hard clashes). *Code:* `CapsuleContact::between_copies`, `JoinHalves`,
  `assembly::bkl_joins`, `build::MotifFootprint`, `pipeline::capsule_join_halves`. *Tests:*
  `a_two_copy_bkl_join_is_seated_on_the_bkl_motif`,
  `a_bkl_motifs_own_geometry_scores_zero_capsule_at_its_seat`,
  `bkl_joins_floor_their_contacts_alike_in_either_order`,
  `a_free_strand_capsule_at_a_join_is_floored_only_where_the_joins_motif_places_it`.
- **An interface capsule is floored at its own join's seat (capsule fix, H2).** Between copies,
  a pair holding a joined loop's interface capsule (one covering nucleotides of both copies)
  was floored on the seat of the first join listed between its two copies, whatever join the
  capsule belongs to. In a mutual clasp (two joins between the same two copies: the 6HB-C
  type-2 dimer's two KL1 clasps) the second loop's interface was floored on the first loop's
  seat, so a pair and its C2 image had different floors (2.000 against 1.473 nm), and the
  C2-symmetric solve stalled on the antisymmetric remainder (symmetrised |g|inf 9.35e-4 pN,
  full 4.48 pN, under the tilted KL template). Now the pair takes the seat of the join whose two
  halves the capsule holds (`JoinHalves::owns` on a nucleotide of each copy; the first join
  between the copies only when none does), and two interface capsules of different joins the
  larger of their two seated separations, so the floors no longer depend on the order of the
  joins. Floors that move (every harness assembly and ring scan checked): type-1 dimer 30 pairs,
  type-2 10 (floored 10 -> 8), TetGI-D 1, ROAD ZigZag-B-2X 98 (0 -> 98), Ribbon-9H 50
  (10 -> 60), the 3H-4DT ring scans (n pairs at size n). Measured on 1022a + the fix: the
  6HB-C dimers and TetGI-D reach the energies they had (cold type-2 677.164102 pN nm in 134,021
  iterations, 156,080 before, 0.042 nm rms from the earlier result; cold type-1 bit-identical);
  3H-4DT's published 5 at +0.756 kT/tile (+0.634 before); the two fibers move (Ribbon-9H
  11,921.839 at the iteration cap, 11,962.182 converged before; ZigZag-B-2X abnormal at 1,329
  iterations, abnormal at 86,416 before). *Code:* `CapsuleContact::between_copies`.
- **The KL motif's stems at 7PTQ's mean tilt on the model's own helix, two-fold symmetric
  (`kl_template`, H2).** The six-pair KL motif every reader of a six-pair loop takes its geometry
  from (loop, weld and flank cages, bend retarget, register and pose templates, formed test, an
  assembly's placement) is rebuilt from the same four 7PTQ loops: loop and flank sites on the
  bead footing `rnatwine import` gives the deposit (the C1' -> COM footing map put the stems on
  the wrong helix: radius 0.781 nm, strand phase 77.8 deg, stagger -0.292 nm against 0.734 /
  82.9 / -0.264 on the import beads, 0.079 nm per site), each averaged with the image of its
  partner under the loop's pseudo two-fold (`Ik` <-> `J(7-k)`, stem I <-> stem J, flank 5' <->
  5' and 3' <-> 3'; the 180-degree rotation perpendicular to the kiss axis fits the 26 sites to
  0.061 nm), and each stem's two welded pairs the model's own ideal A-form unit at one tilt
  against the kiss axis, the mean of 7PTQ's two (11.94 and 18.91 -> 15.425 deg), stem J the
  two-fold image of stem I. The template is symmetric to the bit, and a six-pair loop on it is
  read from its lower-numbered half (a loop's capsules are laid from its first pair), so a design
  builds and relaxes the same whichever half it declares first: 5HT-A with all four loops
  reversed and 6HB-C with KL1 reversed give identical energies and coordinates (the deposited
  template differs by up to 9.2 pN nm). Fit to the four 7PTQ loops: 0.073 nm per site in either
  labelling of the halves (the deposited template 0.090 / 0.094). The weld, both pairs as before,
  then holds each stem where the deposit has it without straining the stem's steps.
  `tilted` by default; `deposit`, the template before, is the legacy value (`legacy_python`),
  each loop read as declared. Measured with the capsule fix (quick tier, cold dimers, ring scans;
  against 1022a): 6HB-C barrel bend young / mature / type-1 18.9 / 20.3 / 23.5 -> 11.2 / 19.8 /
  25.4 deg (deposits 1.4 / 13.0 / 16.5), the KL band's counter-bend 0.4 / -0.2 -> 8.9 / 4.4 deg
  (deposits +16.7 / +14.9), helix 688.. 42.0 / 31.9 / 28.1 -> 36.0 / 20.9 / 24.1 deg; C1' rms
  young 0.7747 -> 0.7199, mature 0.8694 -> 0.9490, cold type-1 9SD9 1.5389 -> 1.6969 and type-2
  (9ZCC, shape) 0.8530 -> 0.8421 nm, both dimers converged with every KL formed; the 5HT-B sheet
  in EMD-13592 0.265 -> 0.243 nm (middle-tile sag 1.79 -> 2.27 nm); Table 1 5HT-A 1.2173 -> 1.1399
  (helices 470.. / 429.. 9.2 / 15.5 -> 26.9 / 23.0 deg, 7PTQ 7.6 / 15.4), 5HT-B 0.9086 -> 0.9628,
  5HTA_TC 0.7779 -> 0.7946, 8BTZ, 8BU8 and the ROCK cases bit-identical; TO1-2 square warp 0.03 /
  0.12 -> 0.37 / 0.51 nm (hs start, one hard clash) and 0.34 / 0.34 -> 0.34 / 0.35 (hier); every
  quick case converged; the ROAD ring scans' published size lowest for 3H-3DT (8) and
  Trapazoid-120 (5), 3H-4DT's 5 at +0.847 kT/tile (7 lowest; size 6's ring relaxed into a higher
  state, 2435.04 against 2305.99 pN nm on 1023a). The bKL motif keeps its footing-mapped sites.
  *Code:* `kl_motif::Geometry` (`TILTED`, `DEPOSIT`), `kl_library::KL_TILTED_ENTRY`,
  `kl_library::in_force`, `model::build` (the build's six-pair entry and its reading of a loop),
  `assembly::join_geometry` (the placement's), flag `kl_template`.
- **Natural junctions leave the crossover family (`natural_junction`, H1).** A crossover junction
  at a multi-way loop of three or more stems with an unpaired nucleotide (a tRNA's, a pRNA's, a
  ribozyme core's; never an origami crossover, which is a perfect junction) takes no crossover
  angle, propeller, curl or crossover-bend record. By topology alone; no new term or stiffness.
  On by default (`legacy_python` keeps it off). Measured (quick tier vs 1019a): TO1-2 antiprism
  1356.847 -> 1217.407 (hs) / 1220.846 (hier) pN nm, square warp 1.92/1.93 -> 1.20/1.29 (hs) and
  0.06/0.06 nm (hier); every other case bit-identical (ROCK cores are reached but carry no
  crossover-family record). *Code:* `solve::natural`, `pipeline` (the `family` filter, the
  crossover-bend filter).
- **Seam bend at true nicks softened (`nick_bend_scale`, H1).** The bending triples across a
  coaxial seam where the broken strand's backbone is cut (a strand terminus on at least one side:
  a design's own nicks and the nicks of duplex joins between copies alike) at 0.1 of
  `EI_STRAND` by default (1 before; `legacy_python` keeps 1); crossover exits keep `EI_STRAND`.
  Measured with the natural class (vs 1019a): TO1-2 square warp 0.03/0.12 (hs start, E 1172.755)
  and 0.34/0.34 nm (hier, E 1181.639); 6HB-C barrel bend unchanged (20.3, 18.9, 23.5 deg); Table 1
  rms within 0.005 nm except 8BTZ 0.2702 -> 0.2569 and 8BU8 0.7596 -> 0.7809; the cold type-1 and
  type-2 dimers 564.738298 / 677.164102 pN nm, converged, every KL formed; the ROAD ring scans put
  the published size within 1 kT/tile of the lowest for all four tiles (3H-3DT's 8: 1.054 kT on the
  10-13 library, 0.078 now). *Code:* `pipeline::seam_is_nick`, `pipeline` (design and joint seam
  bend triples).
- **An import's rebuild too wide for a PDB's coordinate columns is written as mmCIF.** The
  rebuild check read the build's span, in nm, in oxDNA units (x8.518) instead of A (x10), so a
  design 1,095 to 1,286 nm across was judged to fit the columns, written as `.pdb`, and then
  refused by the writer. The span is now read in A. *Code:* `import::largest_span_a`,
  `import::rebuild_extension`.
- **`bulge_rest` retargets only over-stretched steps of restrained kissing complexes.**
  `correct_bulge_rest` set the two leading backbone steps of every declared loop's KL-unit runs
  to the library's 0.70 / 0.83 nm whenever the drawn step was over `BULGE_REST_MIN_NM`: it
  lengthened steps drawn shorter than the target (39 of 125 retargets in 24 designs, 33 of them
  bKL A:A flanks drawn 0.808 nm), and it retargeted loops the model leaves open (RA-sd_L1 alone,
  loop 1 role-open: 19.195701 pN nm against RA-A's 0). Now (C.G.'s decision,
  finding 2(ii); both conditions chosen by the deposit census) only loops the model restrains
  as a kissing complex are retargeted, and a step is only shortened. The deposits' A:A flank
  steps read 0.544 / 0.755 nm (36 steps), under both targets; whether the library targets
  themselves should move is a calibration question left open. Measured: RA-sd_L1 and RA-sd_L5
  alone (loop 1 open) 19.195701 -> 0.000000 pN nm; RA-A alone stays 0; the Shu rings and the bKL
  chains LZB13 chain4_T, LZB13 chain8, RZB13-24 chain12 and LCS27 chain8 are identical to
  6 decimals.
  *Code:* `kissing_loop::correct_bulge_rest`, `pipeline` (the restrained loops' runs).
- **Strand and motif capsules take the chain-local exemption too (`capsule_chain_local`).**
  The exemption between two capsules of one coaxial chain held only within 7 stacking steps
  for helix capsules; a strand or motif capsule kept its group's whole exemption, so an
  unpaired run on one chain never repelled the rest of that chain, wherever it folded (C.G.'s
  decision, finding 2(i)). `chain_reach` now gives every capsule its 7-step reach.
  On the RA-sd_L1 rings of 2 to 8 copies the chain-local pairs grow from 4-16 to 106-424 and the
  hard clashes go 4/3/4/0/6/0/0 -> 0/0/0/0/6/0/0, with energies unchanged to 6 decimals
  (n x 120.277782: the clashes were removable at no cost); the Shu rings and feet are
  unchanged. *Code:* `capsule::chain_reach`.
- **Every duplex join between copies stacks across its nicks (`assembly_join_stack`,
  adopted).** C.G.'s decision: one model. A duplex join between copies (a sticky end or an
  inverted cap on the plain duplex register, or a palindromic duplex declared on the A-form
  family, as the Shu foot-to-foot P join is) is one more segment with a seam at each nick, as
  the same duplex drawn in one design is. The palindromic sites are recorded on the plan
  (`AssemblyPlan::palindromic_sites`); a kissing loop declared on the A-form family (the Shu
  rings' R/L joins) is a loop and is not stacked, so the Shu rings are unchanged to the bit.
  A duplex written as adjacent joins (a sticky end declared as two half-site joins, as the
  split nanotube tiles do because the motif library refuses joins over 7 bp) is one joint:
  joins whose pairs continue one helix are merged before the seams are found
  (`merge_continuous_joints`), so the duplex takes one segment and a seam at each nick, and no
  boundary between its halves is left unseamed. The capsule term reads them the same way: a
  closing loop takes a helix pseudo-segment only from `min_bp` (6) pairs on, so each 4- or 3-bp
  half was covered by strand capsules with no join floor, which the partner copy's stem helix
  then overlapped once the joint held it coaxial (the split model read 13,039.5 pN nm of capsule
  at the unsplit tube's relaxed shape, against 13.96); merged, the duplex takes the one
  pseudo-segment and the one set of join floors it takes written whole
  (`capsule_loop_pairs`, `capsule_join_halves`). With neither merge the split t23_7 tube4x2 rose
  from 520.533725 to 4815.061532 pN nm, and with the joint merge alone to 4978.712501. Known
  input-wording dependence, not changed here: each half-join keeps a cage of its own (a 4- and
  a 3-bp A-form duplex, not one of 7 bp) and is placed on its own, so the split and unsplit
  wordings of one tube start apart (by up to 3.95 nm on tube4x2, where the start's phase gate
  also reads a different join open) and relax to different energies (at AQ2, before this
  change: 520.533725 against 488.576123); one cage per continuous duplex is left for later.
  The flag was off by default because closed tubes regressed with it on; re-run on the
  consistent gradients: the Shu rings r3/r5/r7 are
  unchanged to the bit; the Shu feet (n = 3/5/7, seat and twist90 starts) gain 36.405047 pN nm
  in every case (624.793043 -> 661.198090 at n = 3), seat and twist90 still equal to 1e-6, and
  the P join's nicks sit at 0.404-0.406 nm under the seated reading of the build, 0.444 nm (the
  tailed design's seam G1 is drawn 0.08 nm off the ideal continuation). Closed tubes converge
  with no hard clash, narrower and rounder: t22_6 4x2/6x2/8x2 488.527591/732.734622/977.089614
  (the last at the cap; 7/12/11 clashes; outer diameter 10.1/14.1/18.3 nm) -> 766.484512/
  810.510199/1066.848919 (0 clashes; 7.6/9.2/11.0 nm); t23_7 4x2 488.576123 (4 clashes, 12.7 nm)
  -> 792.758305 (0, 8.9 nm); the split t24_8 4x2 488.471569 -> 905.320092 (0 clashes). The split
  t23_7 4x2 from its own start ends abnormal at 1588.759617; from the unsplit tube's relaxed
  shape the same model converges at 776.261466, so that is the split start's path, a section-B
  case. The legacy set keeps it off.
  *Code:* `Flags::assembly_join_stack`, `pipeline::joint_stack`,
  `stacking::merge_continuous_joints`, `pipeline::capsule_loop_pairs`,
  `pipeline::capsule_join_halves`, `AssemblyPlan::palindromic_sites`.
- **Two edit replays in one process no longer share a folder.** `adjust`'s pyFuRNAce replay
  (`replay_json`, behind undo and save) wrote into a temporary folder named by process and design
  only, and removed it when done, so two replays of one design at once (the dev tests' three
  6HBC_prog adjust tests, run in parallel) read each other's result or lost the folder mid-run: a
  different one of them failed in two of the six dev-test runs since 2026-10-16. Each replay now
  takes its own folder (`replay_dir`, a per-call counter, as the blueprint build already did).
  *Code:* `adjust::replay_dir`.
- **The start does not depend on the order the joins are written in.** The placement walk took the
  first join in declaration order with one end placed, and fitted a copy's joins in that order, so
  two configs listing the same joins differently could start, and end, apart (the 3WJ square
  `w3sq`: 346.413833 with its closing join written first, 396.315451 with it last). The joins are
  now sorted once where a spec enters (`AssemblySpec::sort_joins`, `(a.copy, b.copy, a.site,
  b.site)`, the order most configs already declare; at `from_toml`, `from_lattice` and
  `replicate`, after the declared-order checks, so a refusal still names the entry as written),
  and the walk places the lowest-numbered unplaced copy joined to the placed set, from its
  highest-numbered placed neighbour, ties by that order. A permuted join list gives a
  bit-identical start and result. This is a determinism fix, not a new start: it changes which
  walk a config gets only where the declared order chose a different one. Of the 544 multi-join
  configs under the data folders on 2026-10-17, 381 already declare the canonical order: with
  their walk unchanged they keep their results to the bit (checked: the Shu rings r3/r5/r7, the
  bKL chains LZB13 chain4_T, LZB13 chain8, RZB13-24 chain12 and LCS27 chain8, 3H-2DT ring5,
  coordinates bit-identical). The walk changes for 66 (nanotubes 16, squares mixed 16, to12 figure
  4, tRNA mixed 12, alphaKL arrays 11, origami2014 7); measured old -> new: of 15 squares, 10 end
  within 1e-5 pN nm of their old energy (w3sq 396.315451 as with its closing join written last),
  w3ladder2 1165.266413 -> 713.345717, w3ladder3 3431.558657 -> 1089.344433, w3array2 678.828374
  -> 1024.664199, tTarr2 553.871226 -> 558.839049, tTohc2 505.685353 -> 505.685365; of 5 tRNA
  mixed, 3 within 1e-3, ap_FLfree_hand 687.773967 -> 702.106121, ap_FLfree_hs 675.707604 ->
  676.912147. Configs whose declared order is not canonical change their term order, so their
  start moves at rounding level and a long solve can take another path (the bKL chain24s RZB14-36
  dbl and LZB19-47 rail3).
  *Code:* `AssemblySpec::sort_joins`, `assembly::replicate`, `assembly::place_copies`.
- **`converged` is the gradient stop, tested at every iteration.** A solve now stops wherever
  the gradient's inf-norm is at or below `GRAD_STOP_PN` (1e-3 pN), at its start or after any
  iteration; before, the stop was read only when a stall ended the iteration, and a solve that
  passed it ran on to SciPy's own tests (|g| 1e-10, or the function-reduction test). The stop
  is a property of the point, so it adds no dependence on the start or the path. `converged`
  means exactly |g|_inf at or below the stop at exit, whatever the route (the function-reduction
  exit, a line-search failure or the cap included); every other label names its exit:
  `iteration_cap`, `stalled` (new: the function-reduction test above the stop, every fresh start
  spent; it replaces the `converged (stalled: ...)` qualifier, which older run files still
  read as) or `abnormal`. The CLI's `termination` line gives |g|_inf beside every label that
  is not `converged`, a `gradient` line gives it always, and the run file's `[summary]` carries
  `grad_inf_pn` (`NaN` in older files). The gradient ratio still triggers the stall remedies
  (curl polish, stall kicks) as before and decides no label; the 1e-4 pN reclassification of
  an `abnormal` exit (`STATIONARY_GRAD_TOL`) is folded into the stop. A solve that never reaches
  the stop takes the same path as before (a run capped above it stays capped), and no plateau
  rule is added. Each solve now ends at the first iterate within the stop, so results that ran on
  below it move by a path change, not a model change. Shu rings: r3 301.8634442195 ->
  301.8634442928 pN nm (+7.3e-8; 4880 -> 3296 iterations), r5 503.1057403659 -> 503.1057403805
  (+1.5e-8; 4945 -> 3181); coordinates move by at most 1.06e-3 nm (rms 2.6e-4 nm) and 6.6e-4 nm
  (rms 2.0e-4 nm). Because every stage of a schedule stops there too, a multi-stage relax can
  reach another minimum: the three-copy fixture ring from its build ends at 857.534250 instead of
  865.271843 (xo_stage: 841.676300 instead of 865.271843), both within the stop; a relax from its
  own result moves 3e-15 nm (was 8e-10). References: 3HT 143.239090 converged in 10,536 iterations
  (was abnormal, 12,013), 5HTA 256.412958 -> 256.412959 converged (27,641; was abnormal, 29,219).
  *Code:* `lbfgs::minimize`, `Termination::{classify, Stalled}`, `RelaxResult::is_stall`,
  `RelaxationReport::grad_inf_pn`, `Summary::grad_inf_pn`.
- **A result reports the records held at a conditioning barrier.** Every degenerate reading
  is a barrier (above), and a relax can come to rest against one: at the 2026-10-17 re-measure,
  196 records of the 24-copy chains, the tube and one fixture sat at a band's top or inside it,
  none at any built or deposit geometry. The report now says so, beside the clash counts:
  `conditioning barrier: N record(s) with W < 1 (term: count, lowest reading vs band top)` on
  the CLI summary of a relax and of a score, and the same per term in the run file's
  `[summary]` (`n_barrier`, `barrier` rows; absent in older files, read as unmeasured). Nothing
  about the solve changes. *Code:* `solve::barrier` (`BarrierCount`, `BarrierTally`,
  `barriers`, `line`), `Term::barrier` and each conditioned term's `barrier`,
  `RelaxationReport::barriers`, `runfile::BarrierRow`, `Summary::barriers`.
- **Every remaining degenerate reading is a barrier.** Five more readings priced a degenerate
  geometry at zero: the curvature wall's and the axis bend's windows (their comb-axis
  conditioning taper faded to 0, and a window with no axis was skipped), the propeller (a pair
  vector along the shaft, or a live shaft whose two midpoints meet, under 1e-9 nm), bend balance
  (a stem direction or chord under 1e-9 nm) and the kl_coax axis form (a stem axis sum under
  1e-12 nm^2). Each now fades toward its worst case, `W E + (1 - W) e_max`, as every other
  conditioned reading does: the windows on their existing comb tapers (`AXIS_COND_LO` /
  `AXIS_COND_HI`), the propeller and bend balance on tapers on their vectors' lengths (0.05 /
  0.20 nm, twist's thresholds; `PROPELLER_COND_*_NM`, `BEND_BALANCE_COND_*_NM`), the kl_coax
  axis form on each stem's mean cross product in A-form units with the windows' thresholds.
  `e_max` is each record's energy at its farthest reading (`CurvatureTerm::e_max`,
  `AxisBendTerm::e_max`, `PropellerTerm::e_max`, `BendBalanceTerm::e_max`,
  `KlAxisTerm::e_max`). At weight 1 every record is untapered bit for bit. With this the rule
  holds for every term: a degenerate reading is a barrier, never an escape.
  At the re-measure before this patch, the readings it prices were escapes, never healthy
  geometry: 34 propeller records sat inside the new band (pair vectors down to 3.5e-4 nm; built
  0.80-0.96 nm) and 36 axis-bend windows of the 24-tile tube (down to 0.0013 in A-form units); no
  built or deposit record of any design reads inside a band. The references are unchanged in
  energy but one (Pentagon_tile ring5 919.924944 in 57,322 iterations against 54,162): Triangle_fix
  closed moves 1985.758649 -> 2701.454351, both at the 400,000-iteration cap, and its result has one
  left-handed stacked step (none before) and 5 hard clashes (3). Its loop halves are drawn about
  150 nm apart, so the solve travels far, and the route now differs from the first stage on; which
  of the five barriers diverts it is not traced.
  *Code:* the five `e_max`, `PropellerTerm::cond_weight`, `propeller::PROPELLER_COND_LO_NM`,
  `PROPELLER_COND_HI_NM`, `bendbalance::BEND_BALANCE_COND_LO_NM`, `BEND_BALANCE_COND_HI_NM`.
- **A twist step or crossover-bend record whose reading is not determined is a barrier, not
  free.** The twist step tapers (on each rung's length perpendicular to the chord and on the
  chord) and the crossover-bend record tapers (on its comb cross products) faded a degenerate
  reading to zero energy and no force, so a relax could lower its energy by driving a reading
  into the band. Each now fades toward the reading's worst case, as curl's and the crossover's
  do: `E = w E + (1 - w) e_max`, with `e_max` a twist step's energy a half-turn from its built
  twist on the costlier side (`TwistTerm::e_max`) and a crossover-bend record's energy a
  half-turn plus the rest's offset away (`XoBendTerm::e_max`). One form for every
  degenerate-geometry taper: a degenerate reading is a barrier, never an escape. At weight 1
  every step and record is untapered bit for bit.
  Shipped with the curl entry above as one patch; its measurements are there.
  *Code:* `TwistTerm::accumulate`, `TwistTerm::e_max`, `XoBendTerm::e_max`.
- **A crossover record whose arm has collapsed is a barrier.** Where an arm of a crossover (or
  centroid kl_coax) record - the step from the junction's centroid to a far centroid - vanishes,
  the three-point angle takes every value within a vanishing displacement and reverses across
  it. The record was skipped below 1e-9 nm (energy 0), and a 24-tile tube's relax had parked an
  arm there: energy 0 at the point, 25,060 pN*nm 1e-6 nm away (the jump the gradient check found
  at its relaxed result). Each record is now `E = W E(theta) + (1 - W) e_max`, `W` the product of
  C1 tapers on the two arm lengths (0 at `XO_ARM_COND_LO_NM` = 0.05 nm, 1 at
  `XO_ARM_COND_HI_NM` = 0.20 nm, twist's thresholds) and `e_max` the record's energy at the angle
  farthest from its rest or band (`CrossoverAngle::e_max`, capped or not). At `W = 1` the record
  is untapered bit for bit.
  The 24-tile tube of the regression set (plain duplex joins, kl_coaxial off), which the analytic
  curl gradient (before its facing taper) had sent to 367,503 pN nm through this escape, relaxes
  to 11,600.134941 (abnormal) with it. The references are unchanged to six decimals.
  *Code:* `CrossoverAngle::accumulate`, `CrossoverAngle::e_max`, `crossover::XO_ARM_COND_LO_NM`,
  `XO_ARM_COND_HI_NM`; `twist::cond_taper` is now crate-visible.
- **Curl's gradient is its energy's own, and a curl record whose reading is not determined is a
  barrier.** The gradient check found curl the one term whose gradient was not its energy's
  derivative, at every relaxed or displaced geometry of every design with curl: it froze each
  record's axis per call and differenced only the four flanking nucleotides, as the Python did
  (term_reference.md said it must not be "fixed"; C.G. chose to fix it, 2026-10-17). The axis is
  now differentiated through its fit (`CurlTerm::accumulate_analytic`): the azimuth is a rotation
  about the axis, the axis the null right singular vector of the stack's midpoint second
  differences, whose change `dv3 = sum_k v_k (v_k^T dM v3) / (l3 - l_k)` is carried to every
  nucleotide of the stack. Three readings are not determined: where the two smallest singular
  values meet the axis swaps (and that derivative diverges; an energy jump on a 24-tile tube);
  where the axis turns perpendicular to the stack's mean step its sign, taken from the mean step,
  flips; and where the facing step between the two pairs' midpoints, or the flanking rung, has no
  length perpendicular to the axis the azimuth takes every value within a vanishing displacement
  (an exact-gradient relax of one legacy fixture collapsed one record's facing
  step from 1.23 nm built to 4.9e-7 nm, its energy 2.5e-13 there and 2,576 pN*nm 1e-5 nm away).
  Each record is now `E = W e + (1 - W) e_max` (`CurlTerm::priced`): its harmonic energy faded by
  its conditioning `W` toward its worst case `e_max = k pi^2 / 2` (times its weight), the energy
  a half-turn away, so a degenerate reading is a barrier, never an escape. `W` is the product of
  C1 tapers on `|cos|` between axis and mean step (0 at `CURL_SIGN_COND_LO` = 0.1, 1 at
  `CURL_SIGN_COND_HI` = 0.5), on the relative gap `1 - sigma_3/sigma_2` (0 at
  `CURL_GAP_COND_LO` = 0.03, 1 at `CURL_GAP_COND_HI` = 0.15) and on the facing step's and the
  rung's lengths perpendicular to the axis (0 at `CURL_FACING_COND_LO_NM` = 0.05 nm, 1 at
  `CURL_FACING_COND_HI_NM` = 0.20 nm, twist's thresholds), and the gradient carries their
  derivatives. Built and relaxed records of the dev-test fixtures and the references, and of the
  regression set outside three 24-copy chains and the tube, read `|cos|` >= 0.83 and gap >= 0.27,
  every record facing >= 0.26 nm and rung >= 0.41 nm; the deposits' (7PTL, 7PTK, 7PTQ, 7PTS)
  0.88, 0.53, 0.90 and 0.98 nm. The frozen-axis path is kept unchanged as the opt-in setting
  `curl_frozen_axis`, off in every shipped set, the legacy one included: one consistent gradient
  for every flag set (the legacy goldens past 3HT were already not the Python's), and the legacy
  fixtures are refreshed with it (cause "curl exact gradient"). `curl_polish` acts only under it
  (otherwise the gradient already is the exact one).
  Measured with the twist and crossover-bend entry below, shipped with it as one patch: on the
  three-copy fixture ring each change alone leaves the relax stalled above the gradient stop (this
  one alone ends at 865.271843 pN nm and a re-relax moves it 0.019 nm; the tapers alone fail three
  of the session's start tests), and the two together reach it. References (stage AM -> this
  patch): 3HT 143.330703 -> 143.239090 pN nm, 5HTA 256.525559 -> 256.412958, Pentagon_tile ring5
  920.818617 -> 919.924944, Triangle_fix closed 1994.496835 -> 1985.758649 (at the iteration cap);
  3Arm_new (120.596559) and the nanostar dimer (241.534730) unchanged.
  The dev tests' legacy fixtures, frozen -> exact curl: lower or equal on all 23 (6HBC_prog
  4570.838271 -> 4052.685145), with longer solves (seven reach the 400,000-iteration cap). A per-term gradient
  check of the 14-case regression set, the references and the fixtures finds curl consistent at
  every geometry.
  New flag `curl_frozen_axis` (the in-scope flag count 128 -> 129, the knob count 121 -> 122).
  *Code:* `CurlTerm::accumulate_analytic`, `CurlTerm::priced`, `CurlTerm::e_max`,
  `curl::facing_weight`, `curl::exact_axis_weighted`, `curl::smoothed_axis_weighted`,
  `CurlTerm::frozen_axis`, `CurlTerm::accumulate_frozen`, `Flags::curl_frozen_axis`,
  `curl::CURL_SIGN_COND_LO`, `CURL_SIGN_COND_HI`, `CURL_GAP_COND_LO`, `CURL_GAP_COND_HI`,
  `CURL_FACING_COND_LO_NM`, `CURL_FACING_COND_HI_NM`.
- **The crossover bend prices a record only where its axes are determined.** Each of a
  record's two axes is the sum of three unit cross products of rung differences, and a cross
  product reverses through zero, so the reading and the energy jumped there (a 24-tile tube's
  record at 1.8e-10 A-form units: the energy jump the gradient check found). Each record is now
  priced at the product of its six cross products' tapers, the curvature term's own
  (`AXIS_COND_LO`, `AXIS_COND_HI`, in units of `AXIS_CROSS_AFORM_NM2`), and its gradient is the
  weighted energy's central difference. None of the 72 records of the deposits 7PTL, 7PTK, 7PTQ
  and 7PTS (36 crossovers, a record per helix, on C1' atoms) is tapered, so `XO_BEND_REST_DEG`
  stands: the smallest cross product reads 0.114 (7PTK) against 0.107. Built and relaxed records
  of the regression set and the references read 0.51 or more; tapered are six records of the
  relaxed tube and records of geometries displaced 0.05 nm. A weight of 1 prices a record as
  before, bit for bit. (result) The gradient check (14 regression cases, 6 references and 23
  fixture solves, at relaxed, built and relaxed + 0.05 nm) finds the crossover bend consistent at
  every geometry. At the same coordinates only tapered records change (5059.18 -> 4800.22 pN nm on
  the relaxed tube). Shu's rings of three and five are bit-identical, and so are the legacy
  fixtures (no final crossover stage). One reference takes another path: Triangle_fix closed
  1993.342330/51779 -> 1994.496835/43364; 3HT, 5HTA, Pentagon_tile ring of five and the two
  3Arm_new references are unchanged. *Code:* `xobend::reading_weighted`, `curvature::cond_taper`.
- **A twist step is tapered on each of its three vectors, not on a product.** A step's twist is
  read from its two rungs' components perpendicular to its chord and from the chord. The rule
  it replaces dropped the gradient (and kept the energy) where the product of the two
  perpendicular lengths fell under 0.005 nm^2 (`TWIST_DEGENERATE_PERP_NM`, documented as nm). A
  rung lying along its chord passed it under a ~0.9 nm partner: on three 24-copy chains, rungs
  of 0.003-0.018 nm gave twist gradients that were not their energy's derivative (central
  differences 1.0-1.8x off). On the synthetic five-copy hih ring the vector was the chord itself,
  5e-11 nm long at the first solve's start, under rungs 1.2-4.2 nm across. Each step is now priced
  at `weight * E(d)`, the weight the product of three C1 smoothstep tapers, one per vector, from
  0 at `TWIST_COND_LO_NM` = 0.05 nm to 1 at `TWIST_COND_HI_NM` = 0.20 nm, and the gradient carries
  the weight's derivative. At weight 0 a step costs nothing and exerts no force; at weight 1 it is
  priced as before, bit for bit. The thresholds sit below every healthy rung (0.328 nm at least)
  and chord (0.248 nm) over 136,632 rungs of the regression set, the references and the dev-test
  fixtures at their relaxed, built and relaxed + 0.05 nm geometries. (result) The gradient check
  (14 regression cases, 6 references and 23 fixture solves, at relaxed, built and relaxed + 0.05 nm)
  finds twist consistent at every geometry. At the same coordinates only steps in the taper
  change: twist energy 47963.37 -> 46059.79 pN nm on LCS16_chain24, 33918.45 -> 33740.67 on
  LZB19-47_rail3_chain24, 19118.65 -> 18847.79 on RZB14-36_dbl_chain24, and 9280.70 -> 9279.69 on
  the 24-tile tube (relaxed). Shu's rings of three and five are bit-identical (301.863444 and
  503.105740). Solves whose line searches try a geometry with a step in the taper take another
  path (3HT: 2 of 70,464 twist evaluations): references 3HT 143.332914/1400 -> 143.330703/1209,
  5HTA 256.531812/7039 -> 256.525559/8484, Triangle_fix closed 1994.184662/52172 ->
  1993.342330/51779, Pentagon_tile ring of five 922.380701/8755 -> 920.818617/14813; the 3Arm_new
  monomer and nanostar dimer are unchanged. The hih ring test asserts the report's alike check on
  every term again (twist included, below 1e-6), the per-term check at the solve's end it carried
  meanwhile removed. *Code:* `twist::TWIST_COND_LO_NM`, `twist::TWIST_COND_HI_NM`,
  `twist::StepRead`, `phi_and_grad`, `phi_and_grad_one_turn`, `TwistTerm::accumulate`.
- **The legacy flag set pins the KL axis restraint off.** `Flags::legacy_python` lists the
  values it pins and takes every other from the adopted set, and its doc said every value was
  pinned. `kl_coax_axis`, which came in on 2026-09-26 (c429c59) with its default on, was not
  listed, so the legacy runs took it: the dev tests' legacy 3HT moved from its recorded
  96.101070 pN nm (converged, 5120 iterations) to 98.849294 (10048), and has failed against
  the registry golden since. Traced by building the legacy solve at each commit: 96.101070 at
  a256b9d, 98.849294 from c429c59 on; with the axis restraint off, 96.101070 at c429c59 and at
  aed11cf. The set now pins it off, and its doc says what is pinned. Under batch 4's gradient
  stop the legacy 3HT relaxes further, to 96.090167 (abnormal, 11620 iterations, at the cap on
  fresh starts); the registry golden the dev tests read (`designs.toml`, outside the
  repository) needs that value, and its refresh is proposed with this cause. *Test:*
  `the_legacy_set_differs_from_the_adopted_set_in_exactly_forty_fields` (was thirty-nine;
  `kl_coax_axis` is the fortieth).
- **`rnatwine loops --tsv` says which half is which.** The two halves were listed in index
  order under `a_start`..`b_end`, which the docs called the 5' half first, while a design may
  declare its later range as `ind_fwd` (Pentagon_tile, the Filament designs): a program reading
  the columns as fwd/rev paired the wrong halves. The `a_*`/`b_*` columns keep index order,
  now documented as such, and four columns follow with the halves as the design declares them,
  `fwd_start fwd_end rev_start rev_end`. *Code:* `LoopInfo::declared`, `loops_tsv`.
- **Copies are separate strands to the start overlap.** The count of nucleotide pairs of
  different copies within 0.60 nm where the relax starts read the report's chain separation
  (pairs fewer than 12 nucleotides apart are neighbours) in the whole assembly's numbering, so
  copy k's 3' end against copy k + 1's 5' end was never counted (the Shu foot starts: 0.17 nm,
  reported `none`), and the walk clearance, which reads the same count, never moved a copy
  for it. Between copies no chain separation applies now; a base pair's neighbourhood is still
  left out, each neighbour within its own copy (`report::clashes_between_parts`). Test:
  `a_copys_3_end_against_the_next_copys_5_end_is_counted_at_the_start`.
- **A symmetric ring is gated where its solve starts, whoever builds it.** The solve of an
  exact ring starts from its start moved onto the ring; when the placement is itself the start
  (a walk, or the ring about the copy's principal axis), the solve moves the placement there,
  but the phase gate read the placement unmoved. On a walked ring the gate then held the
  copies' joins differently, which is what `assembly_symmetric` promises it never does. The
  build now moves the placement onto the ring for the gate in that case, so
  `build_case_assembled` with `symmetric_ring` and no `phase_gate_at` gates a ring as the
  session does, and the notice names what was moved. In the session a belt start carries a
  start of its own and is unchanged; the ring about the principal axis is exact as placed, so
  its gate's input moves only by rounding; a walked ring (`assembly_belt` and
  `assembly_expand` off) is gated alike now. Where the placement's copies admit no ring
  (copies that coincide), the notice now says the ring was not fitted; it used to say the start
  was moved when nothing was. On the synthetic five-copy A-form ring (`model_kl_library`), the
  gate held only the closing join and the relax ended at 3829.37 pN nm with the twist met; held
  alike, all five end at their gap 9.2 deg off the A-form twist, at 204.19 pN nm, and the
  report counts them unformed (`KL_FORMED_TWIST_TOL_DEG`). On the synthetic five-copy hih ring
  the gate now holds all five joins, the pre-solves take another path, and where the first solve
  starts a twist record has one long vector and one near zero: the degenerate-record rule, which
  tests their product, lets its gradient (about 1e10 pN) magnify rounding between copies, and
  the report's alike check reads 1.1e-2, all of it the twist term's (the gradient defect (a) of
  `SPEC_gradient_defects_2026-10-17`). That test now checks every term alike, to 1e-6, on the
  ring the solve ends on, and says to restore the report's check once (a) is fixed. Tests:
  `a_ring_is_gated_the_same_through_the_direct_api_as_through_the_session` (session), and the
  A-form and hih ring tests (`model_kl_library`), updated.
- **Contacts inside one copy are reported, and an import names the helices drawn through each
  other.** A start clearance moves copies apart, but a contact inside one copy of the drawn tile
  is the drawing's own, and no start removes it: ZigZag-B-2X's 83 such contacts were all of its
  final clashes. An assembly's report now prints, beside `start overlap:`, `drawn tile: N hard
  contact(s) under 0.45 nm within it: stem 157-177/185-205 against stem 239-249/259-269 (30,
  closest 0.00 nm), ...`: every contact under `CLASH_HARD_NM` by the report's own exclusions,
  grouped by the stems (named by their strands' ranges) or unpaired runs it joins. A copy cut from
  a design of its own gets its own line. `rnatwine validate` prints the same for the drawing,
  and `import` prints it for the coarse model under the quality table. Of the 13 ROAD designs,
  ZigZag-B-2X reads 83 and the others 0 to 3, each a single contact at 0.43-0.45 nm. *Code:*
  `report::hard_contacts_within`, `report::hard_contacts_line`, `Comparison::coarse_contacts`,
  `build_case_assembled`.
- **The start-overlap line describes a supplied start.** Under `relax --start` the
  `start overlap:` line counted the placement's pairs, which the relax does not start from: a
  start laid through itself could be reported as `none`. The build now reads the coordinates
  the fold is given and says so, `start overlap (the supplied start): N nucleotide pair(s)
  ...`; a start of another length, and every relax from its own placement, reads as before.
  (Ring starts were already described after their move onto the exact ring.) A two-copy
  fixture with copy 1 laid on copy 0 reports its pairs where the placement reports none, and
  `relax --start` on a dimer prints the start's count. *Code:* `CaseOptions::start_at`,
  `build_case_assembled`, `session::build_for`.
- **ring-scan says when a closure is no strain; tied ring starts are a set; a joined site is
  not "unpaired".** A ring-scan closure is `E_ring - E_chain`. A negative one, or one smaller
  than the spread of the chain's own starts, measures which chain start was kept rather than
  what closing the ring costs. The scan now prints a `WARNING` line for each (and for a negative
  closure against the fitted chain), and the CSV ends with `closure_flags` and
  `ring_starts_tied`. The ring-start search kept the first strictly lower final energy, so a
  start lower by rounding displaced an equal one. Starts within a tenth of kT of the lowest are
  now tied: the report names them, and the first in search order is kept. A half-declared site
  that an assembly joins on every copy carrying it was still listed under `KL unpaired` (with
  "no partner declared"), though its join is caged, registered and tested. It is now left out;
  a site some copy leaves free (an open chain's end) is still listed. *Code:*
  `ScanRow::closure_flags`, `ring_scan::warnings`, `session::RING_START_TIE_PN_NM`,
  `RingStarts::tied`, `AssemblyPlan::unpaired_site_copies`, `report::unpaired_outside_joins`.
- **A per-term gradient check (dev tool).** `rnatwine grad-check <design> [--config]
  [--coords] [--perturb-nm --seed] [--sample] [--h] [--rel-tol] [--tsv]` (hidden from the help)
  central-differences every term of the model `score` evaluates, each against its own analytic
  gradient, and reports for each term the coordinates where the two disagree by more than
  `TERM_REL_TOL` (1e-6) relative and above the round-off floor. The worst one is swept over
  `h` = 1e-4 to 1e-7 nm and classed: `gradient mismatch` (the differences agree with each other
  and not with the gradient), `energy jump` (the difference grows as `1/h`), `converges`
  (truncation, or a C1 boundary such as a contact's onset) or `kink or noise`. Run on Shu's rings
  of three, five and seven, 6HBC_prog and its type-1 dimer, four bKL chains, the five-copy
  3H-2DT ring, a 24-tile tube and three 24-copy chains, at the relaxed, built and relaxed +
  0.05 nm geometries, it finds three terms whose gradient is not the derivative of their energy
  or whose energy jumps: curl (its frozen-axis gradient, at every relaxed or displaced geometry
  of every design that has curl), twist (steps below `TWIST_DEGENERATE_PERP_NM`, on the three
  24-copy chains) and the crossover bend (a jump on the tube). The cosine clamp of `kl_coax` at
  exactly collinear stems also reads a 3.6e-4 pN gradient on a flat energy at 6HBC_prog's
  drawing. Every other term agrees, or disagrees only by truncation, at a C1 boundary or at a
  kink or the round-off floor (bend and axis bend at drawn geometries, capsule at contact onsets). *Code:* `gradcheck::term_gradient_probe`,
  `gradcheck::probe_terms`, `gradcheck::classify_sweep`, `ElasticModel::itemised_gradients`,
  `session::gradient_check`.
- **The contact term between copies reads the joins, never the placement.** The capsule
  term read two things across copies from an assembly's built geometry, which the placement
  sets. One was the coaxial chains that exempt a stack from repelling itself: stack ends were
  found by walking consecutive indices, which run from one copy's last nucleotide to the next
  copy's first, and a join was bridged to the helices nearest it as placed. The other was the
  floors of pairs at a joined loop's interface. Two placements of the three-copy fixture ring
  (a belt at a set radius, and the belt at the join fit's own radius) therefore priced the same
  coordinates differently in this term: scored at the set-radius build's geometry, every term
  agreed but the capsule term, 23,434.13 against 46,152.02 pN*nm, and the placement parity
  test, run on the previous tree, fails at the capsule term at the relaxed coordinates, 52.87
  against 48.09 pN*nm. Chains are now walked, and loops bridged, inside each copy only.
  Between copies the declared joins decide: two helix capsules holding the two sides of one
  join (the helices stacked across it), and a pair with a joined loop's interface capsule, are
  floored on the join's seat (its one copy moved to where the join's motif seats it on the
  other, recorded per join at the build); every other pair, a free-strand capsule over a join's
  flank included, takes its full contact distance, as before. The two placements now agree in every term within the parity test's
  tolerance of 1e-12 relative (largest difference measured: 1.3e-14 relative at the relaxed
  coordinates, 1.6e-16 at either build's geometry), not to the bit, as each copy's rests are
  read from its placed rows, a rigid image of its tile. *Code:* `coaxstack::coax_chains_in_units`,
  `CapsuleContact::between_copies`, `JoinPlan::seat_nm`, `pipeline::capsule_segments`.
- **The schedule is read where the solve starts.** The phase gate (which loops the first solve
  holds to rungs) and the cage ramp's plan (which cages are stiffened in stages) were read at
  the build's own start whatever start a solve was given. A relax from its own result therefore
  held its formed joins to rungs again and ramped their cages again, and those stages carried it
  off the minimum: on the three-copy fixture ring the result 865.566920 relaxed again to
  865.390544, 0.43 nm away (865.365175 to 865.495817, 0.27 nm, under `xo_stage`). Both are now
  read at the coordinates the solve is given, else at the build's start. This reverses the
  rule of the entry *A relax from given coordinates uses the relax's own model* below, that the
  gate reads the build's own start whatever start a solve is given. That rule kept the energy
  free of the start while the gate still changed the energy; since the gate sets the schedule
  only (the phase-gate entry below), reading it where the solve starts changes no energy. On
  its own it did not make the relax return its result; the next two entries do. *Code:* `session::PhaseGate::Start`, `CaseOptions::phase_gate_at`,
  `cageramp::plan` (its `at`).
- **A solve that stalls above a gradient stop starts afresh.** A function-reduction exit, or a
  line-search failure with an empty memory (`abnormal`), could end a solve well short of a
  minimum: the fixture ring's relax ended abnormal at 865.566920, and the same model reaches
  841.676300. Such an exit with the gradient's inf-norm above `GRAD_STOP_PN` (1e-3 pN) now
  starts the iteration again from where it stopped, its memory discarded and its first step
  sized as a first iteration's, at most `FRESH_RESTARTS` (8) times; every other exit is
  SciPy's, and `fresh_restarts = 0` is SciPy's path exactly. It applies to every solve. 1e-4 pN
  sits below the precision floor the fixture reached (about 5e-4 pN). Measured against the same
  tree with no fresh starts: of 29 dev-test numbers (22 fixtures under the legacy flags, the
  coax-off recipe, 6 references), 19 energies moved at six decimals (9 lower, 10 higher; the
  largest the five-tile ring reference, 920.874760 to 922.380701, and Box_straight_flexible_lids,
  1181.491873 to 1180.584231; the rest within 6e-4 relative), 22 iteration counts and 17 labels
  (each `converged` to `abnormal`: a function-reduction exit above the stop starts afresh, and
  the solve then ends on a line-search failure); solve time 1.06x in total, 2.8x at most. Of
  the 23 fixture solves, 19 end at the eighth fresh start still above the stop (|g|inf 7e-3 to
  0.16 pN, one at 1.9e3), one reaches it after three and three end below it without one. Shu's rings of three,
  five and seven take no fresh start and are unchanged. Where a term's gradient disagrees with its energy the fresh starts cannot help
  and the solve still ends above the stop: twist steps below `TWIST_DEGENERATE_PERP_NM`, whose
  gradient is dropped while their energy is kept (24-copy chains, |g|inf 900 to 39,000 pN),
  curl's frozen-axis gradient (a five-copy ROAD ring, 0.27 pN), and jumps in the crossover-bend
  and curl energies (a 24-tile tube, 2.7x the solve time). *Code:* `lbfgs::Options::grad_stop`,
  `lbfgs::Options::fresh_restarts`, `lbfgs::GRAD_STOP_PN`, `lbfgs::FRESH_RESTARTS`.
- **A start already at a minimum runs the final relax alone.** A supplied start whose gradient
  under the run's final model (every cage whole, the model `score` evaluates) is within
  `GRAD_STOP_PN` is at a minimum of the energy the run minimizes: the final relax alone runs
  from it, without the first solve or first crossover stage and without its start-up stages
  (`quick_start`). The same test is applied to every start, and the energy function is
  unchanged. A relax is therefore a fixed point on its own output: the fixture ring relaxed
  from its own result returns 841.676299698 and moves 7e-15 nm (6.7e-10 nm under `xo_stage`),
  where before it moved 0.43 nm; a start pushed to twice the stop takes the full schedule. The
  report's `schedule` line and the run file's `[gate] start_grad_inf_pn`, `start_stop_pn` and
  `skipped` say which stages were skipped, the start's gradient and the threshold. *Code:*
  `session::start_gradient_under_final_model`, `Solved::start_at_minimum`,
  `runfile::StartAtMinimum`, `AssemblyState::quick_skipped`.
- **The phase gate sets the schedule only; every final energy carries every cage whole.** The
  phase gate cages a loop whose halves are unmet where the build starts by its rungs only, so
  they turn into register instead of docking rigidly. Without `xo_stage` the gate held through
  the only solve, so a gated loop's non-rung template entries (84 per 7-bp join) were left out
  of the energy a run minimized. Under `xo_stage` the final stage re-read the gate at the first
  stage's result, so a loop unmet there stayed rungs-only. Which loops were gated depended on
  the placement and the path, and so did the energy function: the same coordinates scored under
  a gate that held every join and under one that held none differed six-fold on a fixture ring.
  Now the first solve is gated and the final solve of every run has no gate
  (`session::PhaseGate::Off`): the final crossover stage under `xo_stage`, otherwise a final
  solve from the first solve's result whenever the gate held a loop. A run that gated nothing
  is unchanged. `score` builds the whole-cage model always, so a relax's own result scores at
  its energy to the bit. The run file's `[gate] held` records the first solve's loops as the
  schedule. The break test's re-relaxes carry every cage whole. Every rest a cage carries is
  its library template's (no rest is read across an open join), so a whole cage is the same
  geometry a gated loop was meant to reach; results with gated loops move, and their energies
  rise. *Code:* `session::solve_blocking_spec`, `session::PhaseGate`,
  `Solved::phase_scheduled`, `Solved::gate_first`, `session::score`.
- **A relax from given coordinates uses the relax's own model.** The phase gate read the loops
  at whatever coordinates came in: `relax --start` at the supplied start, `score` at the scored
  coordinates. A relax whose joins started apart on a ring therefore minimized a model with
  those joins caged by rungs, while its own result, given back as a start or scored, was gated
  with them formed and caged in full, another model (the result scored far above its energy,
  all of the difference in stretch). The gate now reads the build's own start (an assembly's
  placement, a design's drawn tile) whatever start a solve is given, and the symmetric ring's
  decision and turn are read there too: only the ring's axis is fitted to a supplied start. This
  reverses the earlier rule that a supplied start is gated where it lies. The CLI prints a
  `phase gate` line saying which loops the first solve held. (The gate's part of this rule is
  reversed again above, *The schedule is read where the solve starts*, once the gate set the
  schedule only.) *Code:* `session::build_for`, `pipeline::fold_plain_observed`.
- **A build already at its own minimum calls no stall.** The stall test divides the final
  gradient by the one at the built geometry. A monomer whose every rest is drawn from its own
  build starts at a gradient within the solver's tolerance, so any start rounded off it (a `.dat`
  holds 6 decimals) gave a ratio of hundreds, a `stalled` label and three stall kicks at energy
  0. A ratio against a starting gradient at or below the solver's own tolerance
  (`STALL_REF_FLOOR`, the default `gtol`) is no longer read as a stall by the label, the curl
  polish, the kicks or the junction-state ranking, and the report's `grad ratio` line says so.
  *Code:* `RelaxResult::ratio_measures`, `RelaxResult::above_stall_ratio`,
  `RelaxationReport::ratio_unmeasured`.
- **An assembly can hold copies of different designs (`[[assembly.copy]] design`).** Every copy
  was cut from the one design the run names, so an assembly in which some subunits differ, such
  as one tailed subunit per ring, could not be built. A `[[assembly.copy]]` table may now name a
  `design` (any of its files, relative to the config) that the copy is cut from: its own drawn
  tile, pairs, loops, strands and letters, at its own length. The copies lie one after another,
  each at its own length, and every reader of a copy's nucleotides (the phase gate, the start
  overlap and clearance, the joint stacks, the capsule floors, the reports, the export, the source
  numbering) reads them off the layout. A join reads each end's site, and each half's context,
  on that end's own design. What reads one design's copies does not run and says so (the arm
  swing, the facing and belt starts, the ring step and the start searches, the symmetric solve,
  the per-copy strain, the junction-state search), or is refused (a lattice,
  `clasp_isomer_other`, `kl_break_test`, `ring-scan`, a relaxed `.dat`). An assembly of one design
  builds as before. *Code:* `assembly::CopyLayout`, `CopyEntry::design`, `AssemblyPlan::layout`,
  `AssemblyPlan::copy_designs`, `AssemblyPlan::half_site_cores`, `AssemblyPlan::copies_line`,
  `PlacementOptions::copy_designs`, `session::read_copy_designs`,
  `source_numbering::SourceNumbering::concat`.
- **The nucleotide stacked across a duplex join's nick is the join's own contact.** The start
  overlap left out each join's two halves, widened by two nucleotides. Where the joined helix
  continues a stem, the partner half's end stacks on the stem nucleotide paired with the half's
  flank, across the nick, about 0.5 nm off. That contact was counted as two copies passing
  through each other, so the start clearance moved the copy out by about 1 nm and the join
  started open. A join's side now also holds its nick partners, the nucleotides of the half's
  own copy paired with its flanks, for every join alike. *Code:* `assembly::JoinHalves::new`,
  `JoinHalves::fwd_nick`, `JoinHalves::rev_nick`, `JoinHalves::owns`.
- **A `kl_family` declaration is applied or refused, never dropped.** `kl_library::select` returned
  by length for a loop of five pairs or more before it read the declarations, so `KEY:aKL` or
  `KEY:hih` on such a loop was accepted and ignored: the loop was built on the 180KL or 120KL and
  the export recorded it "by length". The bKL classifier and the duplex register of an inverted
  cap took their loops before the declaration was read as well. A declaration is now read first.
  An aKL or hih on a loop of more than four pairs, or on a join on the plain duplex register, is
  refused with the reason. A declared loop is left out of the bKL classifier. Under
  `kl_template_source = "coarse"`, which cages no library family, any declaration is refused.
  The refusal's heading names declarations as well as contexts. Undeclared loops build as before.
  *Code:* `kl_library::select`, `kl_library::refusal`, `build::build_case_from`,
  `assembly::join_geometry`.
- **An assembly's copy can carry its own sequence in the export (`[[assembly.copy]]`).** Every
  copy was exported with the design's letters, so subunits that share a fold and differ in
  sequence, such as the six pRNA subunits of a ring, could not be written as such. A
  `[[assembly.copy]]` table with `copy` and `sequence` gives one copy its letters, one per
  nucleotide, A, C, G or U. The atomistic export writes them for that copy; the coarse model,
  which has no sequence, is unchanged. The export's sequence line names those copies and counts
  the declared pairs touching them that are neither Watson-Crick nor G-U. *Code:*
  `assembly::CopyEntry`, `AssemblySpec::per_copy`, `AssemblyPlan::copy_sequences`,
  `export::resolve_sequence`, `export::copy_sequence_note`.
- **`--source-numbering` numbers every copy of an assembly, a chain per copy.** The input's
  numbering covers one copy, so an export of several copies of an imported design refused with
  "the structure has more residues than the design's numbering". Copy 0 now keeps the input's
  chain IDs and residue numbers. Each later copy keeps the residue numbers on fresh chain IDs, one
  per input chain, and each copy carries its own ligands, moved with its own pocket. A one-copy
  export is unchanged. *Code:* `source_numbering::SourceNumbering::for_copies`, `fresh_chains`,
  `apply`, `Applied::copies`.
- **`export-pdb` from an assembly's run file exports the assembly.** A run file recorded the
  design paths and the flags but not the assembly, so an export from it rebuilt one copy and
  refused with "the design files changed since the run was saved", which they had not. The run
  file now records the `[assembly]` the solve built, with the junction state it kept, and the loop
  roles given for the run. The export rebuilds from them and says how many copies it rebuilt,
  and `report` names the assembly. A run file written before reads as one copy, as before. *Code:*
  `RunFile::assembly`, `RunFile::roles`, `Solved::assembly`.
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
