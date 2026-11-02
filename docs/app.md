# Run layer and application

This file covers the layer both front ends share and the desktop app built on it. The shared
layer is `rnatwine-run`: session, assembly setup, history, scene and camera, the knob
specification, run files, and discovery. The app is `rnatwine-app`. Per-item documentation is
in `cargo doc`, and this file holds the layout of the app and the reasons behind the
conventions.

---

## The app (`rnatwine-app`)

egui draws the shell and wgpu the molecular viewer. The crate holds only the renderer and
the shell: `render` (pipelines, instance buffers, depth/pick targets), `build_draw`
(scene -> GPU instances), `atomistic` (`AtomicStructure` -> GPU instances), `offscreen`
(headless PNG/pick readback), `raster` (shared draw-to-target path), `drawstate`
(egui-wgpu paint callback resources), `prefs` (remembered folder), `assemble` (the
Assemble tab's tube/sheet, dendrimer, start-screen and saved-setup widgets), and `app` (the
shell). Everything headless is in `rnatwine_run` and re-exported.

The app computes no physics. Every number comes from `rnatwine-core`, plus one
`energy_gradient_full` at the relaxed geometry for the per-vertex strain map.

### Top bar

The light / dark switch comes first, then **Relax** in blue, the tabs, **Back to drawing**, **Reset view**, **Relaxed** /
**Initial** once a result is on screen, and then the representation (**Coarse** / **Full
atom**). The app opens dark, whatever the system theme, since its palette is chosen against
it. The switch changes the theme for the session.

- **Relax** runs whatever the Assemble tab is set up for and says so: "Relax tile",
  "Relax 6 copies", "Relax tube 12 x 6", "Grow dendrimer". While a relax runs, the same
  button, in red, is **Cancel relax**. The Designs tab's solve button is the same action.
- **Back to drawing** shows the design as pyFuRNAce drew it, built under the current flags and loop
  roles and unrelaxed. Earlier runs stay in Results. Opening a design does the same, so its
  loops can be picked before any relax. The drawing is built on a worker thread, since the
  largest designs take seconds, and a result for a design that is no longer open is dropped.
- **Reset view** frames the whole design again; it moves the camera and nothing else. Zoom,
  by scroll or trackpad pinch, stays between 0.05 and 20 times the framing distance and
  moves at most 1.25 times per input event, so the design cannot be lost from view.
- Once a relax draws its first live iterate, **truss strain** and **bending change**
  colouring switch to **shift from built**: those two are evaluated where the scene was
  built and would not move with the structure.
- **Cancel relax** stops the relax at its next iterate. The app keeps no result, and the last
  live iterate stays on screen, labeled as one.
- **Relaxed** / **Initial** switch a result between its relaxed geometry and the design as
  built from its drawing (`case.pos_built`), in the same frame (`Scene::swap_geometry`).
  Clashes describe the relaxed geometry and are hidden on the initial one. This is the one
  geometry switch: the full-atom view and its PDB export follow it (`atoms_geometry`), and
  the export is named `<name>.pdb` or `<name>.initial.pdb`.
- **The line over the view** (`shown.rs`) says what is drawn: the initial model, a relaxed
  run (or assembly and its copies), the initial geometry of a run, or a relax in progress
  or stopped. A relax in progress or stopped is drawn in amber and is never called a result.
  An imported design (an `<name>.import.toml` beside its `.dat`) opens as **AS IMPORTED**:
  the input's coordinates, not yet the model. A relax puts each recognized loop on the
  model's template and the stems on A-form; only the import's locks keep their geometry.
  The line adds "settings changed since" when the flags, loop roles or assembly setup differ
  from what the drawn model was built or solved under. A run redrawn from the runs list
  carries no settings and is never called out of date.
- **Live view.** While a relax runs, its latest snapshot is drawn at most four times a
  second, superposed on the drawing so the view holds still (`scene::live_frame`).
  Displacement is recomputed and clashes are cleared, while strain and bend colors stay the
  drawing's. The line names the fold's stage ("rigid-body drive, stage 2 of 3", "final
  relax"), which the fold reports through `lbfgs::Observer::on_phase`. The rigid-body drive
  (`dom_bend`) reports its iterates as positions too (`dombend::Forward`), built only when the
  observer reads them (`Observer::wants_x`), so it is drawn live and Cancel stops it. For an
  assembly the worker first sends the assembled model at the fold's start
  (`session::Live::start`, built by `loader::scene_at` only when a view asked:
  `Live::want_start`), and the view switches to it. Each growth unit and each junction state
  sends its own. The UI repaints four times a second while a worker runs, so it leaves the
  solve its threads, and input events still repaint at once.
- **Conformer search.** A dimer's junction-state search (`session::solve_junction_states`)
  publishes `session::StateSearch`. The status line reads which conformers are solving (the
  search runs several side by side; see docs/assembly.md) and how many are scored (and
  stalled) or abandoned. It also gives the lowest so far under the search's own rule (lowest
  energy among the converged), and says that the lowest converged is kept after all of them.
  The line over the view prefixes the stage with `conformer k of n`, the lowest-numbered one
  solving, which is the one drawn. The Designs panel lists every finished conformer with its
  energy or its abandon ratio. Each conformer starts with a one-copy reference solve, named in
  the view and stopped by Cancel (`copy_baseline_cancellable`), with its iterates undrawn. The
  run ends with the cut-copy reference solves, named and stopped the same way.
- **Opening another design** (`forget_design`, the same on every open path) drops its
  results, runs list, exports, assembly setup, loop table and other-isomer choices, all of
  which name that design's loops or connectors. Reopening the same design keeps the isomer
  choices. **Back to drawing** also clears the other-isomer choices, since the drawing has every clasp
  in its drawn isomer.
- **Full atom** is the full-atom view (drawn ball-and-stick) of the current run's
  coordinates, relaxed or initial as the switch says. Each geometry's structure is built
  once and kept (`session::PerGeometry`). Switching representation, or Relaxed / Initial
  after both have been shown, therefore re-solves and re-places nothing, and a new run drops
  both. A switch while a build runs lets it land and then builds the geometry on screen. Each
  structure costs about 2 kB per nucleotide, and both together about 4 kB. A 720-nt tile takes
  1.4 MB each, a 4,251-nt triangle 8.3 MB each, and a 100,000-nt tube would hold about 0.4 GB
  for both. The build can be cancelled, and a cancelled build keeps no structure.

### Tabs

| tab | holds |
|---|---|
| Designs | folder browser, opening on the last folder or else the repository's `library/designs/` (found above the executable or working directory; **Library** returns there), with rescan, registry picker when `RNATWINE_DESIGNS` is set, open a single design, import a structure (PDB, mmCIF or oxRNA; the import dialog, `import_ui.rs`, see [pdb_import.md](pdb_import.md)), the KL template reference (choose / clear), solve and cancel |
| Parameters | the knobs by group, collapsed, with an amber count on a changed group; load/save a parameter `.toml`; reset to adopted; the compiled constants. The `Assembly placement` group holds the placement flags, `Experimental` the off-by-default trials |
| Assemble | the start screen, saved setups, and three setups: Tile / copies, Tube / sheet, Dendrimer (below) |
| Adjust | stem, dovetail and linker length edits at the selected nucleotide, made by the user's pyFuRNAce and relaxed from the shape on screen (below) |
| Results | metrics and the kissing-loop table; for a lattice the interior score (`analysis::lattice_score`); for an imported design, **Write pyFuRNAce .json** (its blueprint, with or without a relax; [pdb_import.md](pdb_import.md)); save/load run (`.rtrun`), write relaxed `.dat`, **Write relaxed pyFuRNAce .json** (the relaxed shape, a pyFuRNAce design in its own drawing, an import as rows; not for an assembly), export atomistic PDB; this session's runs, with the opt-in comparison |
| View | color mode, visibility, full-atom settings, framing presets, legend, selection |

### The Assemble tab

**Start screen.** For a freshly loaded design the tab first asks what is being built:
Single tile, Ring or chain of copies, Tube or sheet, or Dendrimer. Below the choices it
lists the design's saved setups, each loadable in one click. `<` returns to this screen.

**Saved setups** (`rnatwine_run::setups`). A setup is an ordinary run config, written to
`<design>.setups/<name>.toml` beside the design: the flags that differ from adopted, the
`[assembly]` block and the `[loops]` roles. A setup saved in the app therefore runs as
`rnatwine relax <design> --config <that file>`, and a config written by hand into that folder
appears in the app's list. The row above each setup panel loads one or saves the current
setup by name. Tile / copies and Tube / sheet setups can be saved. A dendrimer run is
outside the config format, so it has no saved setup.

**Tile / copies.** The kissing-loop role table lists every declared loop with its role
(close / open / join, [assembly.md](assembly.md#kissing-loop-roles)). Loops the drawing leaves
open come first, and the drawn-closed rest is collapsed, with a key filter. Clicking a key
finds the loop in the view, and clicking a loop in the view finds its row. Roles can be saved
with the design (`<name>.loops.toml`) or reverted. Below the table are the half-declared
sites, the copy count (1 is the tile alone), ring or chain, which site each joined site pairs
with on the next copy (`assembly_ui::Layout::partners`), and config load/save. The generated
join list is a convenience over `[[assembly.join]]`. `assembly_ui::infer` recovers the
controls from a file when it can and says so when it cannot, so a branching topology stays
loadable as a file.

**Tube / sheet.** This panel edits `[assembly.lattice]`: up and down sites, rows, length,
closed or open, seam, face, inflation and start template (staged / folded / drawn). **Export
start structure...** writes the lattice start without relaxing it.

**Dendrimer.** The panel sets limits (copies, time), units per relax (`--chunk`), a target
density in mg/mL, snapshots into a folder, and resuming from a snapshot, and gives a time
estimate. Before Grow is pressed the panel shows the expected wall time
(`session::growth_time_estimate`) or, with only a time limit or none, the copies expected by
then (`growth_copies_within`). Each relax is charged `GROWTH_STEP_C * nt^GROWTH_STEP_B`
seconds times `GROWTH_ATTEMPTS_MEAN`, where `nt` is the assembly's nucleotides after that
relax. The constants are a fit to measured growth runs. The panel shows x0.7 to x1.4 of the
central value as the range, because that is the tile-to-tile spread of the fit. A run alone
on the machine is usually faster than the calibration runs, which ran several at a time.

### The Adjust tab

Adjust changes lengths in a design at the nucleotide selected in the view. It adds a base pair
to a helix (a stem or a dovetail) or removes one, or it adds or removes an unpaired nucleotide
in a linker. On a paired nucleotide, **+1 nt** (RNAtwine engine) instead adds an unpaired
nucleotide after it on its strand: a bulge, for a new hinge. The bulge is drawn flipped out of
the helix, one ideal step from each neighbor, and everything else stays in place. +1 nt on it
again lengthens it as a linker, and -1 nt on its last nucleotide removes it, the flanking
pairs stacking again. The relax stacks the two halves across a bulge as a coaxial seam, like
any seam. In tests a 1- or 3-nt bulge bends its helix by 12-26°, and the halves stay stacked
(`rnatwine adjust --edit NT:+1nt`). Moving the spacing between crossovers away from multiples
of 11 bp is how a design is made to curve, so every length is accepted on that count, and the
relax shows whether it relaxes well. Kissing-loop halves, alpha kissing-loop bulges, hairpin
loops, locked motifs, and every fixed motif a pyFuRNAce `.json` declares (tetraloops,
aptamers...) are fixed in length.

**Two engines** ("Edits by", chosen before a session starts; `rnatwine adjust --engine`):

- **RNAtwine** (the default; `rnatwine_core::io::design_edit`). It edits any design, imported
  structures included, with no Python and no start-up wait. It edits the design's own files:
  the `.dat`, `.top`, `.txt` with its pseudoknot table, `_forces.txt`, the locks, and an
  import's manifest, loop and locked atoms and ligands. It follows pyFuRNAce's own drawing
  rules where they can be stated without its grid.
  - A helix edit: the added pair takes the frames of the pair whose place it takes, and
    everything that pair encloses moves inward by pyFuRNAce's local helix step (32.73°, rise
    0.3287 units). A removal is the inverse, and a dovetail may go to length 0. Every covalent
    step and stem pair keeps its length. The misfit goes into the pairs and nicks crossing
    from inside to outside, kissing loops above all, as in pyFuRNAce's own redraw.
  - A linker nucleotide is drawn one single-strand step from its neighbor. Where its loop has
    an open step (a nick, a strand end, or a step drawn longer than 1.15 nm), the chain
    between the edit and that step moves one step, as pyFuRNAce redraws such a loop.
    Otherwise only the linker's run is redrawn between its two ends, with every step ideal.
  - On a pyFuRNAce design the index map, sequence, strands, structure and pseudoknot table are
    pyFuRNAce's own for the same edit. The drawing matches too for helix edits (21 in the
    development test, within 3e-6 units, and a dovetail taken to length 0 within 2e-5). It
    matches for linker edits up to a rigid motion of the whole design, which pyFuRNAce holds
    in space by another part. It differs where pyFuRNAce's grid order closes a cycle on a
    covalent step (pyFuRNAce stretches crossover steps) or draws a linker without an open step
    (pyFuRNAce stretches a step and puts a new nucleotide on its neighbor). There the native
    drawing keeps every covalent step.
  - This engine writes no pyFuRNAce `.json` itself; see Files. A bulge is written into the
    saved `.json` as pyFuRNAce linkers are drawn by hand: its Stem cell split at the bulge,
    with a one-column cell between the halves carrying the nucleotide on the clicked strand's
    line and a bare backbone on the other. A bulge inside a Dovetail cell has no such form.
    The save then writes the other files and says why there is no `.json`.
- **pyFuRNAce**: the user's own pyFuRNAce redraws the design from its `.json` after each edit,
  for a pyFuRNAce design only. It is also the only way to grow a dovetail back from length 0,
  which has no nucleotide to select.

**pyFuRNAce is an optional tool.** Its engine runs the user's own pyFuRNAce as a separate
Python process (`rnatwine_run::adjust`). The tab looks for a Python that has it in this
order: the path in its Python field (kept in the preferences file), `RNATWINE_PYFURNACE_PYTHON`,
an active conda environment, `python3` and `python` on `PATH`, and the usual conda and
Homebrew locations with their environments. Without one, the tab says where it looked, and
RNAtwine's own engine and everything else work as before. The found version is checked
against the versions whose `.json` RNAtwine reads (`pyfurnace_json::SUPPORTED_VERSIONS`).
Another version still runs, and the tab says it is untested.

**How pyFuRNAce makes an edit.** `rnatwine-run/python/pyfurnace_edit.py` is embedded in the
binary and written to a temporary folder when a session starts. It holds the design in memory
and answers one JSON request per line. On opening, it restores each cell's autopairing flag as
the file has it. pyFuRNAce's own loader turns autopairing off on every cell with a saved pair
map, which would freeze the pairs. An edit calls the cell's own length setter, writes the
designed bases back (the setter leaves placeholders), and turns autopairing on. It then checks
that the design changed by exactly the nucleotides asked, and rewrites the working copy's
`.json`, `.dat`, `.top` and `.txt`. A dovetail keeps its stored sign, and a linker drawn right
to left keeps its left end. A step that fails is rolled back with its reason, whether
pyFuRNAce raises or the design changes by other than the nucleotides asked, and the steps
before it stand. pyFuRNAce can lengthen a length-0 dovetail into a placeholder on a third
strand without complaint, which is why the change is checked. A stem keeps at least one pair.
A length-0 dovetail has no nucleotide to select, so the view cannot reach it. Each reply
carries the index map, old nucleotide to new (-1 for a removed one). An edit takes about
0.05 s on a 720-nt tile, 0.2 s at 4,000 nt and 1.7 s at 16,000 nt, after a start-up of about
a second. Both engines answer with the same index map, and an edit repeated in one request
(clicks merged) is the same as the single edits one after another.

**What is on screen afterwards.** The shape is carried across the edit
(`adjust::carry_positions`). Every nucleotide the edit keeps starts where it is on screen:
the running relax's latest iterate, a finished relax, or the last carried shape. Each new one
is placed from the new drawing by the rigid fit of its eight nearest kept neighbors. The view
follows the scene into the new drawing's frame (`Camera::follow`), so the picture holds still.
With "relax after each edit" on (the default), a relax starts from that shape at once, with
the live view, replacing any relax still running. Its result keeps the tab, the selection and
the view. Until then the line over the view says `EDITED` rather than relaxed. A relax started
from a carried shape can reach a different minimum from one started from the drawing, so the
result can depend on the order of the edits. Relax on the top bar relaxes the edited design
from its drawing.

**Quick relax** (on by default, under "relax after each edit"; the flag `quick_start`). The
shape on screen is already relaxed, so the relax after an edit skips the start-up stages and
goes straight to the final relax. The skipped stages are the rigid-body stage, the domain-bend
drive, the bending polish, and the cage, rest, curvature-wall, axis-bend and twist-band
continuations. The model is the same bit for bit, since each stage writes its assembled values
back when it ends, so only the start differs. The curl polish and the stall kicks still follow
a stalled relax. Quick relax is a fast, approximate look at each edit. From a carried shape it
can settle where a relax from the drawing would go elsewhere, most often after several pairs
are added in one place. It can also keep clashes the full relax resolves, or make some the
full relax avoids. An energy close to the full relax's may still be a different structure.
The header over the view says `QUICK RELAX ... approximate`. When the edits are done, Relax on
the top bar relaxes the edited design from its drawing with every stage, and that is the
result to use. An assembly's one-copy reference relax, from the drawing, runs every stage
either way. So does every conformer of a junction-state search after an edit that breaks the
kept state, because a carried shape is in at most one of the states. Turn quick relax off to
run every stage after each edit. A supplied start keeps the isomers it was relaxed in and is
never given the `clasp_isomer_other` turn.

**The view follows the selected pair.** With "keep the selected pair centred" on (the
default), the orbit target glides (`Camera::glide_to`, time constant `GLIDE_TAU_S`) to the
midpoint of the selected nucleotide and its partner. The partner is the base pair
(`scene::pair_partner`), else the kissing-loop pair, and the nucleotide alone when unpaired.
The target keeps following the pair as a relax moves it and as edits renumber it. Rotation and
zoom stay as set, so they turn about the pair. A pan (right- or shift-drag) stops the
following until the next click or edit.

**Repeated clicks.** `+1` and `-1` (or the `+`/`=` and `-` keys) act on the selected
nucleotide, which follows each edit. Clicks made while an edit is being made wait, merged when
they repeat the same change (`adjust::queue_click`). They are renumbered by that edit's map
when it lands (`adjust::renumber_queue`). The base choice sets what is added: a copy of the
clicked pair or base, or one named.

**Files.** Edits go to a working copy in a hidden folder beside the design,
`<design folder>/.rnatwine-adjust/<name>/`, which the design browser skips. The design itself
is never written. The saved loop roles are copied with it, since a length edit keeps the loop
keys. Undo steps back one request at a time, the shape on screen with it. Save writes the
edited design as a new folder beside the design's (`<name>_adj1`, ...), with
`<name>.edits.json`, the edits that made it, which `pyfurnace_edit.py apply` replays onto the
original. A native save of a pyFuRNAce design also writes its `.json` when pyFuRNAce is found.
The edits log is replayed through pyFuRNAce (the numbering is the same) and only the `.json`
is kept, so the saved design opens in pyFuRNAce with the same sequence, strands and structure,
while the drawing stays RNAtwine's. Without pyFuRNAce the save says it wrote no `.json`.

The design's cells whose pairing is off travel as drawn locks (`<name>.locks.toml`, naming
the export's `pyfurnace_version`, each with the cell's own shape from the `.json` as
`coords_nm`). They are so caged and checked exactly as before: an unedited working copy of
the triangle relaxes byte for byte as the design does. A drawn lock's cage holds its own
shape, so an edit may move part of one (a kissing dimer's two halves sit on different
helices), and the relax closes it, as after pyFuRNAce's own redraw. An import's lock, whose
shape is its structure as read, still refuses that. A Stem or Dovetail cell with its pairing
off stays editable. Editing it turns its pairing on, as pyFuRNAce's own edit does, so its lock
is released (the edit's line says so) and the edited design's relax stops caging it. Stop
adjusting reopens the design as it was. Opening another design ends the session.

**With an assembly.** With copies or a tube or sheet set up in Assemble, the view shows the
assembly and the edits carry it along. Dendrimer growth, which adds units one relax at a
time, is refused. A nucleotide in the view is copy `i / n` and the tile's nucleotide `i % n`.
The edit is made to the tile, so every copy changes together, and the selection stays in the
copy clicked. Each copy's shape is carried across the edit on its own (`adjust::carry_copies`,
one copy's map lifted to all by `adjust::lift_map`). The drawing is the assembly placed from
the drawn copy (`loader::assembled_scene_at`). The relax is the assembled relax that Relax
runs, from the carried shape. It keeps the junction state the last relax of the assembly
chose (`Solved::pivots`, renumbered across each edit by `adjust::renumber_pivots`) and relaxes
that state alone. Before any relax has chosen one, or when an edit breaks one of its strand
steps, it searches the states as Relax does. Like Relax, it first solves one copy alone to
place the copies, which is most of an edit's cost on a large tile. Changing the Assemble setup
takes effect at the next edit, which then starts from the new drawing.

**Without the app.** `rnatwine adjust <design> --edit NT:DELTA ... --out DIR [--relax [--quick]] [--pdb out.pdb]`
runs the same path. It makes each edit in turn and, with `--relax`, relaxes the design first
and again from the carried shape after each edit, reporting each relax on one line. `--quick`
makes the relaxes after the edits quick relaxes, as the tab's default, and ends with a
reminder to relax the written design for the final model.

### UI invariants

1. Never show `kl_formed` alone: it is a twist-register test, not a distance test.
   `scene::KlUnit::describe` prints gap and twist error together.
2. Never pool distinct KL failure populations: `scene::Scene::kl_stats` reports per
   `scene::FailureMode`.
3. The per-vertex split is truss strain only, and object terms contribute nothing to it.
   `scene::Scene::strain_caveat` is the UI label.
4. A comparison is opt-in. A new solve never selects a run to compare against or switches
   tabs. The A/B appears only after "compare to" on a run, and closes with its own button
   or when the design changes.
5. Labels stay within the layout. The side panel is bounded (320-640 px), and run labels,
   compare labels and the status bar are shortened, with the full text on hover.
6. `ExportOptions::kl_relax_ends` and `stack_axis_flip` are never controls. The first is
   retracted, and the second is a test hook for the coordinate-attribution test.

A GUI needs a GPU device, so it cannot be launched in a headless environment. The app
compiles and its unit tests run there.

---

## `rnatwine-run`

### Crate boundary

This crate must not name `eframe`, `wgpu`, `egui` or `rfd`, because `rnatwine-cli` builds
without GTK, X11/Wayland or a Vulkan loader. CI checks `cargo tree -p rnatwine-cli`, and
`scripts/check-headless.sh` runs the same check locally. `math`, `camera`, `colour` and
`scene` live here because they compute geometry rather than pixels and `session` needs
them. A feature both front ends should have belongs in this crate.

### Session (`session.rs`)

The session holds everything a button does, with no egui in it: find a design's files, build
options, solve off the UI thread, save the run, write a relaxed `.dat`, export a PDB, and grow
a dendrimer.

- **One constructor for build options.** `build_options` turns the flags, loop roles and
  copy count into the case options for every solve (CLI and app; tile, copies, lattice,
  growth). Each front end therefore takes every flag-borne build choice from it.
- **One solve path.** `solve_blocking` builds, assembles, folds and scores on the calling
  thread, and the worker thread, the CLI and the tests all use it. `solve_with_progress` is
  the CLI's wrapper that prints a progress line on stderr at a fixed interval.
- **Worker thread and cancel.** `SolveHandle::spawn` (and `spawn_assembled`,
  `spawn_grown`) runs the fold on a `std::thread` and streams `Progress` through an `mpsc`
  channel. Cancellation is a shared `AtomicBool` polled once per iterate. A cancelled
  solve returns no geometry (`SolveOutcome::Cancelled` has no positions field). The live
  preview is a copy taken every `PREVIEW_EVERY` iterations and drawn as a live iterate. It
  is a snapshot rather than a minimum: it is never scored and never promoted to a result.
- **Threading and determinism.** A minimization of at least `pool::POOL_MIN_NT`
  nucleotides evaluates its attached energy terms on up to `POOL_WORKERS` threads that stand
  for the minimization (`solve::pool`). The thread count stays within half the machine's
  hardware threads, counting its own, and within `RNATWINE_THREADS` when that is set. The app
  has no control for it, so set it in the environment the app starts in. Each term writes into
  its own zeroed buffer, and the buffers are added in the fixed serial term order. The
  summation order is therefore that of a serial evaluation, and the result is bit-identical.
  Every gradient is reduced serially: floating-point addition is not associative, and a
  reassociated sum would make a real regression indistinguishable from rounding.
- **Finding siblings.** `DesignFiles::discover` accepts any file of a design and locates
  the rest by stem. Both `<stem>_forces.txt` and `<stem>.txt` end in `.txt`, so a picked
  `.txt` is disambiguated by whether its stem ends in `_forces`. The error names every
  missing required file, beyond the first.
- **Sequence.** `DesignFiles::sequence` uses `io::top::read_sequence_iupac`, because the
  four-base reader returns an empty sequence for any design with a degenerate code.
- **Relaxed `.dat`.** `write_relaxed_dat` uses the design's own `.dat` as the template: the
  header and box are copied verbatim, and the rows are repeated for every copy of an assembly.
  Each nucleotide's orientation vectors are turned from one copy as built by the rotation of
  its neighborhood onto its own copy, so a copy's placement stays out of them
  (`write_config::render_copies_from_str`). The copy as built is `case.copy_frame`, after its
  layout repair and in its junction state. Beside the `.dat` goes the matching topology,
  `<out>` with extension `.top`: the design's own, its strands repeated per copy
  (`top::replicate_topology`). An assembly's topology is refused where it would replace the
  design's own `.top`. The flags the structure was solved under go to
  `<out>.provenance.txt`, since a comment in the `E =` line makes the file unreadable to
  oxView.
- **Export.** `ExportSummary` carries the four numbers an export is judged by, and never the
  atom count alone, since a torn backbone has the same atom count as a correct structure.
  Export options are the defaults. The provenance `REMARK` records are added after the writer
  rather than inside it, so the writer's output stays byte-stable. They are not atoms and
  leave the measurements unchanged.

### Discovery (`discover.rs`)

`scan(root)` lists a folder's designs: that directory plus one level of subdirectories,
so a scan of a working directory stays out of `target/`. The scan never fails. An
unreadable design becomes a `Loadability::Blocked` row carrying the reason, and a
`<stem>.*` group missing a required file is reported as `Incomplete` and kept in the list.

- Every design with a readable triple is loadable. A design without a closed loop of its
  own resolves to the baked 3HT motif (`TemplateSource::Baked3ht`). `on_baked_default` lists
  those for reporting, without gating them.
- `Blocked` is for real defects (an unreadable `.dat`, a pseudoknot pair indexing past the
  configuration). A half-declared entry is a loop without a partner, which builds
  unrestrained, so the row carries its count (`n_unpaired_kl`,
  `n_unpaired_partner_in_structure`) instead of blocking.
- `has_placeholders` marks a sequence carrying `N`/`K`, for which an export draws a random
  pair-consistent sequence.
- `TRIPLE` tests `_forces.txt` before `.txt`, since both end in `.txt`.
- `KL_TOL_NM` (0.15 nm) and `TEMPLATE_MIN_BP` (6) must match the values `build_case` uses,
  or discovery and the builder classify designs differently.
- A design can supply a template to another (`can_be_a_reference`) only if it declares a
  kissing loop and has a template of its own rather than the baked default. Candidates are
  listed closed-declared before bracket-inferred, then smaller, then by name. The order is a
  stable listing rather than an endorsement.

### Assembly setup (`assembly_ui.rs`, `setups.rs`)

`assembly_ui` is the copies panel's logic without a GUI: which connectors a design
declares, the ring and chain layouts, join partners, and the checks that refuse a
contradictory setup before a solve starts. `setups` reads and writes
`<design>.setups/<name>.toml` (see the Assemble tab above).

### History and A/B (`history.rs`)

The history is a bounded record of this session's solves. Each entry stores relaxed and built
positions, the report and the `Flags`. The `RelaxationCase` is left out, as it is large,
derived and cheap to rebuild. `CAPACITY` bounds memory, and the oldest entry is dropped, never
the one the viewer is showing.

The A/B uses `analysis::ab::AbRow` (all four metrics, clash counts, per-KL gaps, energy last).
It adds the flags each arm was solved under and the termination pairing, since a converged
arm and a capped arm are not comparable.

- Rows are in `RelaxationReport::summary` order: termination first, because it qualifies
  everything below it, then the judgment metrics, the diagnostics and the energy.
- Loops are paired by key rather than index, since a template change can change which loops
  are scored.
- `flag_diff` goes through `knobs::get`, so only differences a user could have caused
  appear, plus the reference paths, which change the physics but belong to the Designs tab.
- Any physics-flag difference changes the objective, so the energy delta is marked as not
  comparable (`ENERGY_NOT_COMPARABLE`). `plain_maxiter` is the exception: it moves where
  the solver stops, and the objective stays the same.

### Knobs (`knobs.rs`)

The knobs are the editable parameters, held as data rather than widget code. They are every
in-scope `Flags` field except those in `NOT_KNOBS` (`clasp_isomer_other`, `kl_family`,
`xo_final`, `quick_start`), each with its group, widget, clamp range, provenance, and whether changing
it rebuilds the case.

**Where a flag is written down.** A flag exists in three adjacent places in
`rnatwine_core::config`: its `Flags` field, its `Default` line, and its `FLAGS` table
entry (name, `get`, `set`, `help`, `note`). Reading a `[flags]` table, writing one,
`knobs::get`, `knobs::set` and every widget go through that entry's two function pointers.
A flag that parses therefore also serializes, and a flag the panel edits round-trips. A
`Knob` adds only the panel's concerns. Two tests hold the table to the struct:
`no_field_of_flags_is_missing_from_the_table` and
`every_table_entry_reads_and_writes_the_field_its_name_points_at`.

**One source of truth for validity.** The GUI must not construct a config the reader
would reject. `validate` round-trips the live flags through `Flags::to_toml_table` ->
`Flags::from_toml`, the reader a config file and a run file go through, and returns the
reader's own error text. Clamps (`Kind`) only stop one drag reaching an absurd value, and the
round trip decides. `non_finite` is checked first, because TOML carries `nan`/`inf` and the
reader type-checks rather than range-checks.

**Excluded flags.** Out-of-scope flags (`config::OUT_OF_SCOPE_FLAGS`) are absent rather than
grayed out, and a config naming one is refused. Retired flags (`config::RETIRED_FLAGS`) are
refused with the reason they were retired. `ExportOptions::kl_relax_ends` and
`stack_axis_flip` are outside the modeling options. The run is one deterministic relax from
the built geometry, without a multistart. A reference pair is owned by the Designs tab's file
picker, which checks the sibling `.txt` and names the donor design.

**`K_REP` is capsule cylinder stiffness.** It reaches the solved energy only through
`solve::capsule::CapsuleContact`; the point-repulsion term it would also configure is left out
of the solved model. It is a constant, not a knob
(`k_rep_is_not_offered_and_its_caveat_says_what_it_actually_does`).

**Template family.** `TEMPLATE_SOURCES` lists the five KL template families: `coarse`,
`deposited`, `deposited+intra`, `coarse+intra`, and `motif` (the default). It is a combo
over an enum (`Kind::EnumChoice`, written through `set_template_source`), so a misspelled
name is unrepresentable. The reader refuses any family but `motif` while `kl_weld_motif` is
on. The panel then shows the reader's message and disables solve until the flags agree.
`kl_template_source` reaches `build_case`, so an A/B across it compares two topologies.

**Exports.** `to_config_toml` writes `[flags]` only, in `configs/adopted.toml`'s schema. A
`[run]` block would carry machine paths into a shared file, and `[constants]` can only
restate a compiled value. `arm_label` is `"adopted"` when nothing moved, and otherwise the
deviations. `provenance_lines` is the block every exported file carries.

### Parameter panel (`params.rs`)

This module holds what the panel shows. It is kept headless so that each constant's claim
(measured, fitted against an untraced target, or not a repulsion knob) is unit-tested against
`rnatwine_core::units`. `constants()` are compile-time values read at the use site. A runtime
edit could not take effect, so `Config::check_constants` refuses a config asking for a
different value. `Provenance` distinguishes measured or fitted values from code defaults and
`configs/adopted.toml` pins. `warns()` marks a measured value, so a user moving it sees they
are departing from a fit.

### Run files (`runfile.rs`)

```text
RNATWINE-RUN 1\n
<header length in bytes, decimal>\n
<header: TOML>
<3 * n_nt little-endian f64: relaxed positions, nm>
<3 * n_nt little-endian f64: built positions, nm>
```

Coordinates are raw IEEE-754 bytes. A decimal round trip can shift a coordinate by 1 ulp,
which propagates through `acos` near 1.0 to ~sqrt(eps) in a twist angle, and a reloaded run
would report different metrics. The header's config block is `Flags`' own schema, reloaded
through the validated reader, so a header naming an out-of-scope flag fails as a config file
would. The header is edited as a `toml::Table`, never by patching the file, which is part text
and part raw bytes.

The run file leaves out the `RelaxationCase`. Loading rebuilds it from the design paths, the
recorded `[assembly]` (its joins, lattice and kept junction state, as `AssemblySpec::to_toml_table`
writes them) and the given loop roles (`[loops]`), and re-attaches the stored coordinates. The
header also records the loops the first solve's phase gate held to rungs (`[gate] held`), a
record of the schedule: the final solve carries every cage whole, and `score` builds that. A
relax from a start already at a minimum of that model records the start's gradient, the
threshold and the stages it skipped (`[gate] start_grad_inf_pn`, `start_stop_pn`, `skipped`;
`runfile::StartAtMinimum`). Both tables are read by the config file's own readers. A file written before they were recorded
reads as one copy with no roles given. The stored report (`Summary`: four metrics plus
termination) is a record and is read back as stored. A half-present reference pair is
refused, because a design solved with a borrowed template and reloaded without one would get
different physics.

### Provenance stamps (`provenance.rs`)

A PDB or relaxed `.dat` from edited flags must say so, or it will later be read as an
adopted-path result. Both stamps carry `knobs::provenance_lines`, so the two files of one
run agree.

- PDB: `REMARK 250` records inserted after `TITLE` (at the top if there is none), each
  truncated to 80 columns. An export's records end with its kissing loops' families
  (docs/pdb_export.md).
- `.dat`: oxDNA `.dat` has no comment syntax, and readers take the three-line header
  positionally. The `E =` line (index 2) is read by no reader here, so a one-line stamp is
  appended there (`dat_stamp`, deviations joined with semicolons). oxView and the oxDNA
  binary are untested against the stamp.

### Scene (`scene.rs`)

The scene is the coarse structure reduced for drawing, with the conventions the UI depends on.

- `build_scene` takes `energy_total` and `per_vertex` from one `energy_gradient_full` call
  at the relaxed geometry, so the strain map and its caption agree.
- KL connectivity comes from the case's loop list, and openness from the geometry-derived
  open list (maximum rung gap). `dE` is ignored, since `dE == 0.0` occurs for formed loops.
- `FailureMode`: a loop with a small twist error is in contact and mis-registered, and one
  with a large twist error traveled across the structure. `TRAVELLED_TWIST_DEG` (45) is a
  reporting split only, and `formed` stays `report::check`'s 5° test.
- `n_clashes` is hard clashes under `CLASH_HARD_NM` (0.26 nm since P8d; 0.45 nm before), rather than the count of
  contacts within the 0.60 nm reporting cutoff.
- Cross-diagonals are left undrawn, since they would turn every duplex into an opaque ladder,
  and are reported in the stats panel.
- Displacement is measured against the built geometry after Kabsch alignment, as
  `report::check`'s RMSD is. Its color is the percentile rank of the shift, readable across
  designs whose shifts differ by orders of magnitude. Below `colour::FLAT_SPREAD_EPS` of
  spread the ramp is flat (`displacement_caveat`).
- The curvature map uses a +/-`BEND_W` (3) nucleotide window. Narrower windows read almost
  no change, because the model moves whole base-pair steps. Triples across a strand break
  (`break_set`, from the built coordinates) and indices within `w` of an end are unmeasured,
  and they are left unpainted rather than painted as unbent.
- `Scene::frame` is the canonical frame the coordinates were mapped into, carried so PDB
  atoms can be brought into the same frame. Without it a correct-looking molecule is drawn
  in the wrong place.

### Camera (`camera.rs`)

The camera is an arcball on a quaternion, because an Euler camera gimbal-locks looking down a
flat design's normal. Near and far planes derive from distance and scene radius, with the near
plane at worst `distance/1000`. Orbit and pan take drags in fractions of viewport height.
Orbit turns about the camera's own axes, and pan moves the structure by the distance under the
cursor. A view preset rotates the camera only. `ray_point_distance` returns `None` behind
the origin, so only what lies in front of the camera is pickable.

**Axis-sign convention.** A singular vector's sign is arbitrary, so `canonical_frame`
fixes it from the structure alone:

1. Each axis is oriented so nucleotide 0 (the 5' terminus) has a non-negative coordinate.
2. An odd number of flips mirrors the structure, and RNA is chiral, so the third axis is
   flipped again whenever the determinant is negative.
3. A coordinate within `SIGN_DEADBAND` of zero is too close to zero to give a sign. The rule
   falls through to the first nucleotide (5'->3') that clears the band, then to `+1`.

`reference` passes through to `principal_frame`, so supplying the built geometry makes a
built/relaxed overlay share one frame. `CanonicalFrame::apply` maps other points (atoms)
with the same transform. `framing_aspects` returns each preset's aspect ratio rather than
a recommendation.

### Color (`colour.rs`)

Quantities compared across panels (strain, bend) use fixed absolute caps, since a per-panel
cap would renormalize every structure to its own worst value. Displacement uses a rank ramp
within one panel (`percentile_ranks`), with a flat-color guard: callers test the returned
spread rather than the maximum. `srgb_hex` converts to linear RGB because the surface is sRGB
and the hardware encodes. `BKL` (violet) marks an undeclared bulged kissing loop, a third kind
beside the blue/red KL pair and the green crossover.

### Renderer math (`math.rs`)

Four operations (perspective, look-at, quaternion rotation, matrix multiply) are hand-rolled
rather than taken from a framework. Conventions:

- right-handed world and view space, with the camera looking down -Z
- clip depth 0..1 (wgpu, like Metal, D3D and Vulkan), rather than GL's -1..1
- column vectors (`m * v`), stored column-major in `Mat4::cols`, so a `Mat4` is a WGSL
  `mat4x4<f32>` byte for byte with no transpose at upload

`project_point` returns `None` for `w <= 0`. `look_at` picks any perpendicular when `up`
is parallel to the view direction rather than producing NaNs.

### Atomistic view (`atomistic.rs`, `pdb_source.rs`)

`AtomSource` supplies atoms to the renderer: element, position in nm (the coarse model's
unit; a PDB is in Å and the implementor converts), residue index, and bonds. The residue
index must be the coarse model's nucleotide numbering, because it resolves a click to a
nucleotide and colors atoms by nucleotide. `residues_within` checks it.

- `ATOM_COLOURING_DEFAULT` is `AtomColouring::Residue`, which under the default
  displacement color mode is the shift-from-built map. CPK is selectable but carries no
  fold information.
- `BALL_SCALE_DEFAULT` = 1.0 on reduced ball radii. `STICK_RADIUS_NM` = 0.018 is thinner than
  the smallest ball (hydrogen, 0.025).
- `build_atomistic` takes `pos_ang` in Å, the same array `export_pdb` takes, so the viewer and
  an exported file describe the same atoms. `PdbAtomSource` wraps a built structure, so the
  export runs once rather than per frame.
- `n_backbone_gaps` counts O3'-P steps longer than `INTER_RESIDUE_MAX_ANG`, which are left
  unbonded. That count differs from the export's backbone-defect count (1.60 +/- 0.15 Å band).
  A jump in residue key is a strand boundary or an unplaced nucleotide rather than a gap. Bond
  names use prime notation, and lookup also accepts the library's `*` form (`BondTable`).
  `element_of` takes the first alphabetic character of the atom name.

### Loader (`loader.rs`)

The loader gives registry access by name: `registry()`, `paths(name)`
([registry.md](registry.md)). `load_built_files` returns the scene at the built geometry (a
synthetic zero-iteration result) for showing a design immediately; `scene_at` and
`assembled_scene_at` give the scene at given positions.
