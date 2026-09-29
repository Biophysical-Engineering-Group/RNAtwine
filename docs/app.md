# Run layer and application

The layer both front ends share (`rnatwine-run`: session, assembly setup, history, scene
and camera, the knob specification, run files, discovery) and the desktop app built on it
(`rnatwine-app`). Per-item documentation is in `cargo doc`; this file holds the layout
of the app and the reasons behind the conventions.

---

## The app (`rnatwine-app`)

egui for the shell, wgpu for the molecular viewer. The crate holds only the renderer and
the shell: `render` (pipelines, instance buffers, depth/pick targets), `build_draw`
(scene -> GPU instances), `atomistic` (`AtomicStructure` -> GPU instances), `offscreen`
(headless PNG/pick readback), `raster` (shared draw-to-target path), `drawstate`
(egui-wgpu paint callback resources), `prefs` (remembered folder), `assemble` (the
Assemble tab's tube/sheet, dendrimer, start-screen and saved-setup widgets), `app` (the
shell). Everything headless is in `rnatwine_run` and re-exported.

Nothing in the app computes physics: every number comes from `rnatwine-core`, plus one
`energy_gradient_full` at the relaxed geometry for the per-vertex strain map.

### Top bar

The five tabs, then **Relax** and **Reset**, **Cancel** while a relax runs, **Relaxed** /
**Initial** once a result is on screen, then the representation (**Coarse** /
**Ball-and-stick**).

- **Relax** runs whatever the Assemble tab is set up for and says so: "Relax tile",
  "Relax 6 copies", "Relax tube 12 x 6", "Grow dendrimer". The Designs tab's solve
  button is the same action.
- **Reset** shows the design as pyFuRNAce drew it, built under the current flags and loop
  roles, unrelaxed. Earlier runs stay in Results. Opening a design does the same, so its
  loops can be picked before any relax. The drawing is built on a worker thread (the
  largest designs take seconds); a result for a
  design no longer open is dropped.
- **Cancel** stops the relax at its next iterate. No result is kept; the last live iterate
  stays on screen, labelled as one.
- **Relaxed** / **Initial** switch a result between its relaxed geometry and the one its
  relax started from, in the same frame (`Scene::swap_geometry`); clashes, which describe
  the relaxed geometry, are hidden on the initial one.
- **The line over the view** (`shown.rs`) says what is drawn: the initial model, a relaxed
  run (or assembly and its copies), the initial geometry of a run, or a relax in progress
  or stopped, which are never called results and are drawn in amber. It adds "settings
  changed since" when the flags, loop roles or assembly set up differ from what the drawn
  model was built or solved under; a run redrawn from the runs list carries no settings and
  is never called out of date.
- **Live view.** While a relax runs, its latest snapshot is drawn at most four times a
  second, superposed on the drawing so the view holds still (`scene::live_frame`), with
  displacement recomputed and clashes cleared; strain and bend colours stay the drawing's.
  The line names the fold's stage ("rigid-body drive, stage 2 of 3", "final relax"), which
  the fold reports through `lbfgs::Observer::on_phase`. The rigid-body drive (`dom_bend`)
  reports its iterates as positions too (`dombend::Forward`), built only when the observer
  reads them (`Observer::wants_x`), so it is drawn live and Cancel stops it. For an
  assembly the worker first sends the assembled model at the fold's start
  (`session::Live::start`, built by `loader::scene_at`, only when a view asked:
  `Live::want_start`), and the view switches to it; each growth unit and each junction state
  sends its own. The UI repaints four times a second while a worker runs, so it does not
  compete with the solve; input events still repaint at once.
- **Conformer search.** A dimer's junction-state search (`session::solve_junction_states`)
  publishes `session::StateSearch`: the status line reads which conformers are solving (the
  search runs several side by side; see docs/assembly.md), how many are scored (and stalled)
  or abandoned, the lowest so far under the search's own rule (lowest energy among the
  converged), and that the lowest converged is kept after all of them; the line over the view
  prefixes the stage with `conformer k of n`, the lowest-numbered one solving, which is the one
  drawn; the Designs panel lists every finished conformer, its energy or its abandon ratio. Each conformer starts with a one-copy
  reference solve, named in the view and stopped by Cancel (`copy_baseline_cancellable`),
  its iterates not drawn.
- **Opening another design** (`forget_design`, the same on every open path) drops its
  results, runs list, exports, assembly set-up, loop table and other-isomer choices, all of
  which name that design's loops or connectors; reopening the same design keeps the isomer
  choices. **Reset** also clears the other-isomer choices: the drawing has every clasp in its
  drawn isomer.
- **Ball-and-stick** is the full-atom view of the current run's coordinates, built once
  and cached, so switching representation re-solves and re-exports nothing. The build can
  be cancelled; a cancelled build keeps no structure.

### Tabs

| tab | holds |
|---|---|
| Designs | folder browser (rescan, registry picker when `RNATWINE_DESIGNS` is set), open a single design, import a structure (PDB, mmCIF or oxRNA; the import dialog, `import_ui.rs`, see [pdb_import.md](pdb_import.md)), the KL template reference (choose / clear), solve and cancel |
| Parameters | the knobs by group, collapsed, with an amber count on a changed group; load/save a parameter `.toml`; reset to adopted; the compiled constants. The `Assembly placement` group holds the placement flags, `Experimental` the off-by-default trials |
| Assemble | the start screen, saved setups, and three setups: Tile / copies, Tube / sheet, Dendrimer (below) |
| Results | metrics and the kissing-loop table; for a lattice the interior score (`analysis::lattice_score`); save/load run (`.rtrun`), write relaxed `.dat`, export atomistic PDB; this session's runs, with the opt-in comparison |
| View | colour mode, visibility, ball-and-stick settings, framing presets, legend, selection |

### The Assemble tab

**Start screen.** For a freshly loaded design the tab first asks what is being built:
Single tile, Ring or chain of copies, Tube or sheet, or Dendrimer. Below the choices it
lists the design's saved setups, each loadable in one click. `<` returns to this screen.

**Saved setups** (`rnatwine_run::setups`). A setup is an ordinary run config (the flags
that differ from adopted, the `[assembly]` block and the `[loops]` roles) written to
`<design>.setups/<name>.toml` beside the design. A setup saved in the app therefore runs
as `rnatwine relax <design> --config <that file>`, and a config written by hand into that
folder appears in the app's list. The row above each setup panel loads one or saves the
current setup by name. Tile / copies and Tube / sheet setups can be saved; a dendrimer
run is not a config and is not saved as a setup.

**Tile / copies.** The kissing-loop role table lists every declared loop with its role
(close / open / join, [assembly.md](assembly.md#kissing-loop-roles)): loops the drawing
leaves open first, the drawn-closed rest collapsed, with a key filter. Clicking a key
finds the loop in the view and clicking a loop in the view finds its row; roles can be
saved with the design (`<name>.loops.toml`) or reverted. Below it: half-declared sites;
the copy count (1 is the tile alone); ring or chain; which site each joined site pairs
with on the next copy (`assembly_ui::Layout::partners`); config load/save. The generated
join list is a convenience over `[[assembly.join]]`: `assembly_ui::infer` recovers the
controls from a file when it can and says so when it cannot, so a branching topology
stays loadable as a file.

**Tube / sheet.** Edits `[assembly.lattice]`: up and down sites, rows, length, closed or
open, seam, face, inflation and start template (staged / folded / drawn). **Export start
structure...** writes the lattice start without relaxing it.

**Dendrimer.** Limits (copies, time), units per relax (`--chunk`), a target density in
mg/mL, snapshots into a folder, resume from a snapshot, and a time estimate. Before Grow
is pressed the panel shows the expected wall time (`session::growth_time_estimate`) or,
with only a time limit or none, the copies expected by then (`growth_copies_within`). Each
relax is charged `GROWTH_STEP_C * nt^GROWTH_STEP_B` seconds times `GROWTH_ATTEMPTS_MEAN`,
`nt` being the assembly's nucleotides after that relax; the constants are a fit to
measured growth runs, and the panel shows x0.7 to x1.4 of the central value as the range
because that is the tile-to-tile spread of the fit. A run alone on the machine is usually
faster than the calibration runs, which ran several at a time.

### UI invariants

1. Never show `kl_formed` alone: it is a twist-register test, not a distance test.
   `scene::KlUnit::describe` prints gap and twist error together.
2. Never pool distinct KL failure populations: `scene::Scene::kl_stats` reports per
   `scene::FailureMode`.
3. The per-vertex split is truss strain only (object terms contribute nothing to it);
   `scene::Scene::strain_caveat` is the UI label.
4. A comparison is opt-in. A new solve never selects a run to compare against or switches
   tabs; the A/B appears only after "compare to" on a run, and closes with its own button
   or when the design changes.
5. No label may widen the layout. The side panel is bounded (320-640 px); run labels,
   compare labels and the status bar are shortened, with the full text on hover.
6. `ExportOptions::kl_relax_ends` and `stack_axis_flip` are never controls: the first is
   retracted, the second a test hook for the coordinate-attribution test.

A GUI cannot be launched in a headless environment (no GPU device); the app compiles and
its unit tests run there, and `render-fixtures` renders offscreen where a GPU exists.

---

## `rnatwine-run`

### Crate boundary

This crate must not name `eframe`, `wgpu`, `egui` or `rfd`: `rnatwine-cli` builds with no
GTK, X11/Wayland or Vulkan loader. CI checks `cargo tree -p rnatwine-cli`, and
`scripts/check-headless.sh` runs the same check locally. `math`, `camera`, `colour` and
`scene` live here because they compute geometry rather than pixels and `session` needs
them. A feature both front ends should have belongs in this crate.

### Session (`session.rs`)

Everything a button does, with no egui in it: find a design's files, build options,
solve off the UI thread, save the run, write a relaxed `.dat`, export a PDB, grow a
dendrimer.

- **One constructor for build options.** `build_options` turns the flags, loop roles and
  copy count into the case options for every solve (CLI and app; tile, copies, lattice,
  growth), so no front end copies a flag-borne build choice by hand.
- **One solve path.** `solve_blocking` builds, assembles, folds and scores on the calling
  thread; the worker thread, the CLI and the tests all use it. `solve_with_progress` is
  the CLI's wrapper that prints a progress line on stderr at a fixed interval.
- **Worker thread and cancel.** `SolveHandle::spawn` (and `spawn_assembled`,
  `spawn_grown`) runs the fold on a `std::thread` and streams `Progress` through an `mpsc`
  channel. Cancellation is a shared `AtomicBool` polled once per iterate. A cancelled
  solve returns no geometry (`SolveOutcome::Cancelled` has no positions field). The live
  preview is a copy taken every `PREVIEW_EVERY` iterations and drawn as a live iterate; it
  is not a minimum, is not scored, and is never promoted to a result.
- **Threading and determinism.** For a model of at least `PARALLEL_TERMS_MIN_NT`
  nucleotides the attached energy terms are evaluated concurrently
  (`std::thread::scope`), each into its own zeroed buffer, and the buffers are added in
  the fixed serial term order. The summation order is therefore the same as a serial
  evaluation and the result is bit-identical. Nothing reduces a gradient in parallel:
  floating-point addition is not associative, and a reassociated sum would make a real
  regression indistinguishable from rounding.
- **Finding siblings.** `DesignFiles::discover` accepts any file of a design and locates
  the rest by stem. Both `<stem>_forces.txt` and `<stem>.txt` end in `.txt`, so a picked
  `.txt` is disambiguated by whether its stem ends in `_forces`. The error names every
  missing required file, not just the first.
- **Sequence.** `DesignFiles::sequence` uses `io::top::read_sequence_iupac`; the four-base
  reader returns an empty sequence for any design with a degenerate code.
- **Relaxed `.dat`.** `write_relaxed_dat` uses the design's own `.dat` as the template
  (header and box copied verbatim, orientation vectors rotated to follow the relaxed
  geometry) and stamps the `E =` line from `solved.flags`, the set the structure was
  solved under.
- **Export.** `ExportSummary` carries the four numbers an export is judged by, never the
  atom count alone: a torn backbone has the same atom count as a correct structure.
  Export options are the defaults. The provenance `REMARK` records are added after the
  writer, not inside it, so the writer's output stays byte-stable; they are not atoms and
  do not affect the measurements.

### Discovery (`discover.rs`)

`scan(root)` lists a folder's designs: that directory plus one level of subdirectories,
so a scan of a working directory does not recurse into `target/`. It never fails: an
unreadable design becomes a `Loadability::Blocked` row carrying the reason, and a
`<stem>.*` group missing a required file is reported as `Incomplete`, never dropped.

- Every design with a readable triple is loadable. A design with no closed loop of its
  own resolves to the baked 3HT motif (`TemplateSource::Baked3ht`); `on_baked_default`
  lists those, for reporting, not gating.
- `Blocked` is for real defects (an unreadable `.dat`, a pseudoknot pair indexing past the
  configuration). A half-declared entry is a loop with no partner, which builds
  unrestrained, so the row carries its count (`n_unpaired_kl`,
  `n_unpaired_partner_in_structure`) instead of blocking.
- `has_placeholders` marks a sequence carrying `N`/`K`: an export then draws a random
  pair-consistent sequence.
- `TRIPLE` tests `_forces.txt` before `.txt`, since both end in `.txt`.
- `KL_TOL_NM` (0.15 nm) and `TEMPLATE_MIN_BP` (6) must match the values `build_case` uses,
  or discovery and the builder classify designs differently.
- A design can supply a template to another (`can_be_a_reference`) only if it declares a
  kissing loop and has a template of its own, not the baked default. Candidates are
  listed closed-declared before bracket-inferred, then smaller, then by name; the order
  is a stable listing, not an endorsement.

### Assembly setup (`assembly_ui.rs`, `setups.rs`)

`assembly_ui` is the copies panel's logic with no GUI: which connectors a design
declares, the ring and chain layouts, join partners, and the checks that refuse a
contradictory setup before a solve starts. `setups` reads and writes
`<design>.setups/<name>.toml` (see the Assemble tab above).

### History and A/B (`history.rs`)

A bounded history of this session's solves. Each entry stores relaxed and built
positions, the report and the `Flags`; the `RelaxationCase` is not stored (large, derived,
cheap to rebuild). `CAPACITY` bounds memory; the oldest entry is dropped, never the one
the viewer is showing.

The A/B uses `analysis::ab::AbRow` (all four metrics, clash counts, per-KL gaps, energy
last) and adds the flags each arm was solved under and the termination pairing, since a
converged arm and a capped arm are not comparable.

- Rows are in `RelaxationReport::summary` order: termination first, because it qualifies
  everything below it; the judgement metrics; diagnostics; energy.
- Loops are paired by key, not index: `min_bp` can change which loops are scored.
- `flag_diff` goes through `knobs::get`, so only differences a user could have caused
  appear, plus the reference paths, which change the physics but belong to the Designs tab.
- Any physics-flag difference changes the objective, so the energy delta is marked not
  comparable (`ENERGY_NOT_COMPARABLE`). `plain_maxiter` is the exception: it moves where
  the solver stops, not what it minimises.

### Knobs (`knobs.rs`)

The editable parameters, as data rather than widget code: every in-scope `Flags` field
except those in `NOT_KNOBS` (`coax_chain`, `reference_dat`, `reference_txt`), with its
group, widget, clamp range, provenance, and whether changing it rebuilds the case.

**Where a flag is written down.** A flag exists in three adjacent places in
`rnatwine_core::config`: its `Flags` field, its `Default` line, and its `FLAGS` table
entry (name, `get`, `set`, `help`, `note`). Reading a `[flags]` table, writing one,
`knobs::get`, `knobs::set` and every widget go through that entry's two function
pointers, so a flag that parses also serialises, and a flag the panel edits
round-trips. A `Knob` adds only the panel's concerns. Two tests hold the table to the
struct: `no_field_of_flags_is_missing_from_the_table` and
`every_table_entry_reads_and_writes_the_field_its_name_points_at`.

**One source of truth for validity.** The GUI must not construct a config the reader
would reject. `validate` round-trips the live flags through `Flags::to_toml_table` ->
`Flags::from_toml` (the reader a config file and a run file go through) and returns the
reader's own error text. Clamps (`Kind`) only stop one drag reaching an absurd value; the
round trip decides. `non_finite` is checked first, because TOML carries `nan`/`inf` and
the reader type-checks rather than range-checks.

**Not knobs.** Out-of-scope flags (`config::OUT_OF_SCOPE_FLAGS`) are absent, not greyed:
a config naming one is refused. Retired flags (`config::RETIRED_FLAGS`) are refused with
the reason they were retired. `ExportOptions::kl_relax_ends` and `stack_axis_flip` are not
modelling options. There is no multistart: the run is one deterministic relax from the
built geometry. `reference_dat`/`reference_txt` are paths owned by the Designs tab's file
picker, which checks the sibling `.txt` and names the donor design.

**`k_rep` is capsule cylinder stiffness.** The point-repulsion term `k_rep` also
configures is not attached to the solved model; the only route by which `k_rep` reaches
the solved energy is `solve::capsule::CapsuleContact`, so the knob is labelled as capsule
cylinder stiffness (`no_knob_calls_k_rep_a_repulsion_strength`).

**Template family.** `TEMPLATE_SOURCES` lists the five KL template families: `coarse`,
`deposited`, `deposited+intra`, `coarse+intra`, `motif` (the default). It is a combo
over an enum (`Kind::EnumChoice`, written through `set_template_source`), so a misspelt
name is unrepresentable. Any family but `motif` while `kl_weld_motif` or `kl_bkl_motif`
is on is refused by the reader; the panel shows the reader's message and disables solve
until the flags agree. `min_bp` and `kl_template_source` reach `build_case`, so an A/B
across either compares two topologies.

**Exports.** `to_config_toml` writes `[flags]` only, in `configs/adopted.toml`'s schema:
a `[run]` block would carry machine paths into a shared file, and `[constants]` can only
restate a compiled value. `arm_label` is `"adopted"` when nothing moved, otherwise the
deviations; `provenance_lines` is the block every exported file carries.

### Parameter panel (`params.rs`)

What the panel shows, kept headless so each constant's claim (measured, fitted against an
untraced target, or not a repulsion knob) is unit-tested against `rnatwine_core::units`.
`constants()` are compile-time values read at the use site: a runtime edit could not take
effect, so `Config::check_constants` refuses a config asking for a different value.
`Provenance` distinguishes measured or fitted values from code defaults and
`configs/adopted.toml` pins; `warns()` marks a measured value so a user moving it sees
they are departing from a fit.

### Run files (`runfile.rs`)

```text
RNATWINE-RUN 1\n
<header length in bytes, decimal>\n
<header: TOML>
<3 * n_nt little-endian f64: relaxed positions, nm>
<3 * n_nt little-endian f64: built positions, nm>
```

Coordinates are raw IEEE-754 bytes: a decimal round trip can shift a coordinate by 1 ulp,
which propagates through `acos` near 1.0 to ~sqrt(eps) in a twist angle, and a reloaded run
would report different metrics. The header's config block is `Flags`' own schema, reloaded
through the validated reader, so a header naming an out-of-scope flag fails as a config
file would. The header is edited as a `toml::Table`, never by patching the file, which is
part text and part raw bytes.

Not stored: the `RelaxationCase`. Loading rebuilds it from the design paths and re-attaches
the stored coordinates. The stored report (`Summary`: four metrics plus termination) is a
record, not recomputed on load. A half-present reference pair is refused: a design solved
with a borrowed template and reloaded without one would get different physics.

### Provenance stamps (`provenance.rs`)

A PDB or relaxed `.dat` from edited flags must say so, or it will later be read as an
adopted-path result. Both stamps carry `knobs::provenance_lines`, so the two files of one
run cannot disagree.

- PDB: `REMARK 250` records inserted after `TITLE` (at the top if there is none), each
  truncated to 80 columns.
- `.dat`: oxDNA `.dat` has no comment syntax; readers take the three-line header
  positionally. The `E =` line (index 2) is read by no reader here, so a one-line stamp is
  appended there (`dat_stamp`, deviations joined with semicolons). oxView and the oxDNA
  binary are not tested against the stamp.

### Scene (`scene.rs`)

The coarse structure reduced for drawing, with the conventions the UI depends on.

- `build_scene` takes `energy_total` and `per_vertex` from one `energy_gradient_full` call
  at the relaxed geometry, so the strain map and its caption agree.
- KL connectivity comes from the case's loop list, openness from the geometry-derived open
  list (maximum rung gap); `dE` is not consulted (`dE == 0.0` occurs for formed loops).
- `FailureMode`: a loop with a small twist error is in contact and mis-registered; one with
  a large twist error travelled across the structure. `TRAVELLED_TWIST_DEG` (45) is a
  reporting split only; `formed` stays `report::check`'s 5-degree test.
- `n_clashes` is hard clashes under `CLASH_HARD_NM` (0.45 nm), not the count of contacts
  within the 0.60 nm reporting cutoff.
- Cross-diagonals are not drawn (they would turn every duplex into an opaque ladder) and
  are reported in the stats panel.
- Displacement is measured against the built geometry after Kabsch alignment, as
  `report::check`'s RMSD is. Its colour is the percentile rank of the shift, readable across
  designs whose shifts differ by orders of magnitude; below `colour::FLAT_SPREAD_EPS` of
  spread the ramp is flat (`displacement_caveat`).
- The curvature map uses a +/-`BEND_W` (3) nucleotide window; narrower windows read almost
  no change because the model moves whole base-pair steps. Triples across a strand break
  (`break_set`, from the built coordinates) and indices within `w` of an end are unmeasured
  and not painted as unbent.
- `Scene::frame` is the canonical frame the coordinates were mapped into, carried so PDB
  atoms can be brought into the same frame; without it a correct-looking molecule is drawn
  in the wrong place.

### Camera (`camera.rs`)

Arcball camera on a quaternion (an Euler camera gimbal-locks looking down a flat design's
normal). Near and far planes derive from distance and scene radius, the near plane at
worst `distance/1000`. Orbit and pan take drags in fractions of viewport height; orbit
turns about the camera's own axes; pan moves the structure by the distance under the
cursor. A view preset rotates the camera only. `ray_point_distance` returns `None` behind
the origin, so nothing behind the camera is pickable.

**Axis-sign convention.** A singular vector's sign is arbitrary, so `canonical_frame`
fixes it from the structure alone:

1. Each axis is oriented so nucleotide 0 (the 5' terminus) has a non-negative coordinate.
2. An odd number of flips mirrors the structure, and RNA is chiral, so the third axis is
   flipped again whenever the determinant is negative.
3. A coordinate within `SIGN_DEADBAND` of zero is not a usable sign reference; the rule
   falls through to the first nucleotide (5'->3') that clears the band, then to `+1`.

`reference` passes through to `principal_frame`: supplying the built geometry makes a
built/relaxed overlay share one frame. `CanonicalFrame::apply` maps other points (atoms)
with the same transform. `framing_aspects` returns each preset's aspect ratio rather than
a recommendation.

### Colour (`colour.rs`)

Quantities compared across panels (strain, bend) use fixed absolute caps: a per-panel cap
renormalises every structure to its own worst value. Displacement uses a rank ramp within
one panel (`percentile_ranks`), with a flat-colour guard: callers test the returned
spread, not the maximum. `srgb_hex` converts to linear RGB because the surface is sRGB and
the hardware encodes. `BKL` (violet) marks an undeclared bulged kissing loop, a third kind
beside the blue/red KL pair and the green crossover.

### Renderer math (`math.rs`)

Four operations (perspective, look-at, quaternion rotation, matrix multiply), hand-rolled
rather than a framework. Conventions:

- right-handed world and view space, camera looking down -Z;
- clip depth 0..1 (wgpu, like Metal, D3D and Vulkan), not GL's -1..1;
- column vectors (`m * v`), stored column-major in `Mat4::cols`, so a `Mat4` is a WGSL
  `mat4x4<f32>` byte for byte with no transpose at upload.

`project_point` returns `None` for `w <= 0`. `look_at` picks any perpendicular when `up`
is parallel to the view direction rather than producing NaNs.

### Atomistic view (`atomistic.rs`, `pdb_source.rs`)

`AtomSource` supplies atoms to the renderer: element, position in nm (the coarse model's
unit; a PDB is in Angstrom and the implementor converts), residue index, and bonds. The
residue index must be the coarse model's nucleotide numbering: it is what resolves a click
to a nucleotide and colours atoms by nucleotide; `residues_within` checks it.

- `ATOM_COLOURING_DEFAULT` is `AtomColouring::Residue`, which under the default
  displacement colour mode is the shift-from-built map. CPK is selectable but carries no
  fold information.
- `BALL_SCALE_DEFAULT` = 1.0 on reduced ball radii; `STICK_RADIUS_NM` = 0.018, thinner than
  the smallest ball (hydrogen, 0.025).
- `build_atomistic` takes `pos_ang` in Angstrom, the same array `export_pdb` takes, so the
  viewer and an exported file describe the same atoms. `PdbAtomSource` wraps a built
  structure so the export does not rerun per frame.
- `n_backbone_gaps` counts O3'-P steps longer than `INTER_RESIDUE_MAX_ANG`, left unbonded;
  that is not the export's backbone-defect count (1.60 +/- 0.15 A band). A jump in residue
  key is a strand boundary or an unplaced nucleotide, not a gap. Bond names use prime
  notation and lookup also accepts the library's `*` form (`BondTable`); `element_of`
  takes the first alphabetic character of the atom name.

### Loader (`loader.rs`)

Registry access by name: `registry()`, `paths(name)` ([registry.md](registry.md)),
`load_and_solve`, `load_and_solve_paths`, and `load_built_only`, which returns the scene at
the built geometry (a synthetic zero-iteration result) for showing a design immediately
and for the rendering benchmark.
