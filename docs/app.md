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
Build step's tube/sheet, dendrimer, start-screen and saved-setup widgets), and `app` (the
shell). Everything headless is in `rnatwine_run` and re-exported.

The app computes no physics. Every number comes from `rnatwine-core`, plus one
`energy_gradient_full` at the relaxed geometry for the per-vertex strain map.

### Rail, steps and toolbar

A rail of brushed graphite runs down the left of every page (`app::rail`): the logo, whose
helix turns while anything is computed; the steps in order (**Open**, **Build**, **Inspect**,
**Edit**, **Export**) as numbered discs joined by a twine thread, the step that is on in
honey pine and the thread in color as far as it; and at the foot three buttons of one size,
**Save**, **About** and the switch to the other of dark and light. A step is enabled once it
has something to show. Opening a design goes to Build, and a finished relax to Inspect.
**Save** goes to Export and counts the runs of the session not yet written to a run file
("Save · 2", in pine). Closing
the window with unsaved runs is held back once, and a dialog offers Export, quitting anyway, or
staying. The logo and the threads take the room the window leaves: in the shortest window
(600 points) the name under the logo goes, and `rail_overlap`, held at zero by a test,
measures whether the steps reach the buttons at the foot. The status line is along the
bottom and begins with the open design (name, nucleotides on screen, loops still needing a
role). The app opens dark, whatever the system theme, since the model's palette is chosen
against it.

The toolbar over the 3D view is an island with two groups (`app::view_toolbar`). On the left,
what is drawn: **Drawing**, **Relaxed** / **Initial** once a result is on screen, and the
representation (**Coarse** / **Twine** / **Full atom**). On the right, how: the color mode (and
the twine, when Twine is drawn in its own color), **Breathe**, **View options** and **Reset
view**. Where the view is wide enough for both, they share one row across it, the second at
its right end; otherwise each takes a row and the island is as wide as the longer. **View
options** opens a window with the rest: the caption of the color mode, whether the
kissing-loop handles are drawn over the view, the tuning of the idle motion and the
turntable, four camera presets and the selection; the full-atom coloring and atom size
appear there while Full atom is drawn. Base pairs, kissing loops, crossovers and clashes are
always drawn. The color menu offers five modes (`app::COLOUR_MENU`): plain, displacement
from the drawing, flexibility, 5′ to 3′, and kissing-loop role. Strain and bend remain in
`rnatwine_run::scene::ColourMode` and are not offered.

- **Relax** is pinned under the Build page, as wide as the panel. It runs what that page is
  set up for and says so: "Relax tile", "Relax 6 copies", "Relax tube 12 x 6", with the wait
  to expect under it ("about 25 s"). While a relax runs the strip shows, top to bottom: the
  progress bar; the stage ("Relaxing: final relax"); the time so far against the time expected
  ("0:42 of about 1 min"); **Cancel relax**, in red; and **Details**, folded, with the junction
  search and the solver's iteration, energy and gradient. See *The twine elements* and *The
  wait to expect* below.
- **Drawing** shows the design as pyFuRNAce drew it, built under the current flags and loop
  roles and unrelaxed. Earlier runs stay in Inspect. Opening a design does the same, so its
  loops can be picked before any relax. The drawing is built on a worker thread, since the
  largest designs take seconds, and a result for a design that is no longer open is dropped.
- **Reset view** frames the whole design again; it moves the camera and nothing else. Zoom,
  by scroll or trackpad pinch, stays between 0.05 and 20 times the framing distance and
  moves at most 1.25 times per input event, so the design cannot be lost from view.
- Once a relax draws its first live iterate, **strain** and **bend**
  colouring switch to **displacement**: those two are evaluated where the scene was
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

### Steps

| step | holds |
|---|---|
| Open | **Library** (the repository's `library/designs/`, found above the executable or working directory), **Folder**, **File**, **Import structure** (PDB, mmCIF or oxRNA; `import_ui.rs`, see [pdb_import.md](pdb_import.md)), the registry picker when `RNATWINE_DESIGNS` is set, and the open folder's designs as cards (size, kissing loops, saved setups), found by typing part of a name. A design that cannot be built says why and does not open |
| Build | first the design's saved setups as cards, each with what it builds and a badge when it carries settings that are not the adopted ones (`setups::describe`, read from the setup's own config), then what to set up: the tile alone, copies (dimer, ring, chain), or a tube or sheet. Then the setup: loop roles, copies and topology or the lattice (below). Dendrimer growth is not offered (`rnatwine grow` has it). The design's files and its KL template are folded at the foot. **Relax** is pinned under the page |
| Inspect | **This run**: metrics and the kissing-loop table; for a lattice the interior score (`analysis::lattice_score`). **Runs**: this session's runs, those not saved marked, with the opt-in comparison. **Experiment**: the model against a deposited structure (not built yet) |
| Edit | stem, dovetail and linker length edits at the selected nucleotide, each relaxed from the shape on screen (below) |
| Export | for an imported design, **Write pyFuRNAce .json** ([pdb_import.md](pdb_import.md)); save/load run (`.rtrun`), write relaxed `.dat`, **Write relaxed pyFuRNAce .json**, export the full-atom PDB, and **Write twine model (.glb)** (below) |

**About** (`about.rs`) shows the logo and says what RNAtwine is, gives the model in three paragraphs and its
figures (the calibrated mechanics of a duplex, the crossover rest length, the capsule radius,
the steric distances, the kissing-loop templates and kT), and the credits. The wording follows
the paper; the distances are read from `rnatwine-core`. The app does not offer the parameters
for editing. When a setup or config that was loaded changes some, About lists those below the
credits with the way back to the standard ones. A config file given to `rnatwine relax
--config` is the way to run others.

**Interface text.** Labels, captions and status lines state what is on screen and what a
control does, in plain words and without emphasis in capitals. The line over the view
(`shown::Shown::label`) names the picture: `AS DRAWN`, `AS IMPORTED`, `RELAXING (stage):
iteration n`, `RELAXED, run #n`, `QUICK RELAX, run #n`, `EDITED (n edits), not yet relaxed`;
a relax in progress or stopped is drawn in the caution color. A run under the standard
parameters carries no parameter word; one under others names them.

The side panel is bounded (340 to 640 points). Every page wraps to its width: `side_overflow`
measures how much wider than the panel a page's contents were, a test holds it at zero for
every page in a 900 x 600 window, and `shell_shots` prints it. A page that did overflow is
scrolled sideways and never widens the panel, since a right panel wider than its bound is
drawn with its left edge under the view.

### Colour modes, flexibility and the idle motion

The view colours nucleotides by one of seven modes (`scene::ColourMode`): strain, bend,
flexibility, displacement, 5' to 3', KL role and plain. 5' to 3' runs each strand
from its 5' end (blue) to its 3' end (gold) and lightens all the way, so the direction reads
without the hue (`colour::strand_ramp`, `scene::strand_fractions`). In an assembly each copy's
strands start again.

**Flexibility** is the harmonic RMSF at 310 K per nucleotide, from the model's Hessian at the
relaxed geometry: the thermal spread the `relax` command reports (`session::flexibility`,
[numerics.md](numerics.md)). The ramp runs from 0 to `colour::FLEX_CAP_NM` (1 nm), a display
cap. Nucleotides the spread does not determine are drawn gray, never ramp-cold. It is computed
on a worker thread, on its own copy of the model, the first time the flexibility colours, the
idle motion or a PDB export asks for it, and belongs to one solve (`solve_serial`): a new
relax drops it. It is of the relaxed geometry of the latest relax, so the initial geometry, a
run redrawn from the runs list and a relax in progress are drawn gray.

**Breathe** (the toolbar) draws the relaxed structure, coarse or twine, swinging along its
softest modes (`breathe::Breath`). Mode `j` has the amplitude `gain * sqrt(kT / lambda_j)`,
held to `breathe::reach`: a mode soft enough for that amplitude to carry a nucleotide many
bond lengths along a straight line (a loop or end the model barely holds: the harmonic
estimate gives one design's softest mode 122 nm) is drawn only as far as changes its
most-changed backbone step by `STEP_CHANGE_MAX_NM` (0.3 nm), and the line over the view says
how many modes are held. A mode that carries its nucleotides along together, as a bend of
the whole tile does, changes no step and is not held. The controls, in View options, are
the temperature (0 to 400 K; the amplitude goes as its square root), the share of that
amplitude drawn (x0.25 by default) and how many of the softest modes are mixed (1 to 8). The
amplitudes are the model's. The speeds and phases are chosen so the loop repeats every
`breathe::PERIOD_S`, so the motion is a picture of the modes and not a trajectory. Only the
picture moves (`build_draw::build_displaced`): the scene, its colours, the metrics, the loop
table and every export stay those of the relaxed structure, and the line over the view says
the structure is drawn off its coordinates. Picking follows the structure as drawn. It is a
harmonic estimate about one minimum of a coarse model and cannot show a loop opening.

**The PDB's B-factor column.** A full-atom PDB of the relaxed geometry written from the app
carries the same column as `rnatwine relax --pdb`: the harmonic RMSF in A, with the same two
REMARK 3 records, and 999.99 for a nucleotide the spread does not determine
(`session::set_pdb_rmsf_column`). The file is written first and the column filled in when the
flexibility is known; the status line says when. A PDB of the initial geometry is left alone.

### Theme

`theme.rs` holds the app's colours, one `Palette` per mode: three grounds (behind the view,
panels, raised), text and dim text, sapphire as a fill and as text, honey pine as a fill (the step that is
on, Save with runs unsaved, a loop that joins, the bullets of the headings), sand gold as the
text of a caution, and an alert red. `theme::install` builds both egui styles from them; widgets take colours from
`theme::of(ui)` (`good`, `warn`, `alert` for the three meanings) and never from the model's
palette, whose colours are picked for the 3D view and are not all readable as text. Every
text colour is tested to 4.5 to 1 on every ground it is drawn on, in both modes. In the light
mode the model is drawn at `Palette::model_gain` of its linear brightness
(`ViewOptions::gain`), and dimmed geometry fades toward the mode's ground
(`ViewOptions::ground`). The rail is brushed graphite with white text in both modes: one even run from a lighter top
to a darker foot, the same across its width (`rail_ground`, `paint_rail`).

One scale, so that the panel reads as one instrument. Text is in four sizes: captions 13,
body and buttons 16, headings 20, and 18 for the main action and the name on the rail.
Every control is `CONTROL_H` (32 points) high: buttons, combo boxes, the wells of segmented
choices, and text fields (`theme::field`). Controls are pills (`RADIUS` 16). Buttons take the
raised ground; slider rails and checkbox wells take the line colour, so that they show
inside a window, and a slider's rail is filled in sapphire up to its handle. Choices of
which one is on stand side by side in one well (`theme::segmented`): the pages of a step, the
geometry, the representation, a loop's role, the topology. A section of a panel begins with
`theme::section`: a round bullet in honey pine and the title.

### The twine elements

`twine_ui.rs` draws the logo and the progress bar from pictures of the model's own duplex
in the twine style, built into the binary (`assets/logo.png`, `assets/twine_ring.png`,
`assets/twine_tile.png`; the window and dock icon is `assets/app_icon.png`, set at start so
that an app run outside its bundle shows it).

- **The logo** is a ring of 55 base pairs, five turns of the helix, seen head-on. While a
  relax, a full-atom build or a drawing is being computed, its two strands roll about the
  duplex axis under fixed light, one turn of the helix every `RING_TURN_S` (3.2 s):
  `assets/twine_ring.png` holds that turn as `RING_FRAMES` (24) frames, the first the logo,
  and the view is drawn again only when the next frame is due. The ring turns from the logo
  and, when the work ends, on to the end of the turn it is in, so it comes to rest as the
  logo (`ring_turn`). For a ring that closes on a whole number of turns the roll gives the
  same strand pattern as turning the ring by a fifth of a circle for each turn of the helix;
  the frames differ from a turned picture in that the light and the fibres stay put. It
  stands at the head of the rail, beside the title in About, and in the toolbar during a
  full-atom build.
- **The progress bar** is a twine duplex in a well as wide as the Relax strip, `BAR_H` (36
  points) high. Its picture is one turn of the helix, which repeats (the plies and fibres
  make whole turns in one turn of the duplex, and the turn is assembled from eight renders,
  each seen head-on, so the ends meet). Turning a helix about its axis moves its picture
  along the axis, so the bar turns by sliding the picture toward its tip (`bar_u`), at any
  frame rate. The tip stands at the fraction given and fades out over `BAR_FADE`; a relax
  just begun shows `BAR_STUB` of it.
- **What the bar measures.** A relax reports no percentage. The bar is a gauge of
  convergence (`gauge`): the fall of the gradient's infinity norm from its first value in the
  current stage toward the gradient stop (`lbfgs::GRAD_STOP_PN`), in decades, never running
  back within a stage and starting again with each stage. It says nothing of the time left;
  the line under it does.
- **The thread** between two steps of the rail is the same picture on its side
  (`Art::thread_down`), faint beyond the step that is on.

### The wait to expect

`estimate.rs` says how long a relax will take, before it and while it runs. Three sources,
best first. (1) Earlier relaxes of the same setup (design, what is relaxed, nucleotides in
all) on this computer: their median, "as last time". (2) A law of time against size,
`BASE_S * nt^EXPONENT` seconds (5.4e-4 and 1.56), scaled by the median ratio of this
computer's earlier relaxes of anything to the law. (3) The law alone. The law was fitted to
nine library designs of 91 to 1312 nucleotides, each relaxed once as a single tile on one
computer; their times lay within a factor of 1.81 of it (`SPREAD` is 1.8), and it is an
extrapolation for larger designs and for
assemblies until one has been relaxed here. The wait is worded coarsely ("under 5 s", "25 s",
"1.5 min", "1 h 10 min"); a relax that outlasts the upper end of its range says so ("3:20 so
far, longer than the 1 min expected"). Each finished relax started from the Build page is
kept, from the click to the result, in `timings.tsv` beside the preferences file (design,
what, nucleotides, seconds; the latest 400). Relaxes after a length edit are not timed.

### Loop handles

Each kissing loop has a handle over the 3D view on each of its halves (`handles.rs`): a
numbered disc in its role's colours, filled sapphire for a loop that closes, hollow for one
left open, filled gold for one that joins copies, dashed with a "?" for one with no role yet.
Halves drawn within `handles::MERGE` points share one handle. A handle with another loop's
handle within `handles::CROWD` points is drawn as a dot in its role's colour, so a large design
is not hidden under its loops; zooming in spreads them and the keys return, and a loop still
waiting for a role keeps its full handle. While a relax runs only the pinned loop is marked. The loop under the pointer, or
else the pinned one, shows a bubble naming the role and a dashed arc to its other half. The
arc runs dot to dot and is the lowest of a family of arcs on either side that stays clear of
every nucleotide on screen (`handles::route`, on an occupancy grid of the projected
structure); when none is clear it is the one crossing least. The bubble takes the place round
its dot that covers the least of the structure, the arc and the other handles. A click on a
handle pins its loop, which also finds its row in the loop table, and a second click lets it
go; a click elsewhere picks a nucleotide as before. Handles follow the structure as drawn,
the idle motion included. They are painted from the farthest to the nearest (by projected
depth), so a nearer handle lies over a farther one as the view turns, and the pointer is on
the front one of those covering it (`handles::under`). Which loops get handles (`handles::marked`): every loop in view while there are at most
`handles::MANY` (40), so a small design, or a close view of a large one, shows them all; with
more in view, only those with a reason (`handles::Need`): no role yet, a join to another
copy, a role edited this session, a closing loop the relax on screen left unformed, and the
pinned one. Copy 0's in an assembly; none in the full-atom view or when labels are hidden.

### The twine style

**Twine** draws the same coordinates, relaxed, initial or a relax in progress, with each
strand as one smooth tube, shaded as three-ply laid twine, and the base pairs and kissing-loop bonds as thin rods (`build_draw::build_twine`).
A strand is a run of nucleotides joined by backbone or crossover steps, so the twine runs
through crossovers. The tube passes through the nucleotides (Catmull-Rom,
`TWINE_SEGMENTS` a step) and carries arc length and a twist-free frame, which is what keeps
the pattern continuous from one segment to the next. Both are taken on the structure at
rest and each sample's frame is turned, by the least rotation, onto the strand as drawn, so
the pattern moves with a breathing strand and does not slide along it. The colours are the
colour mode's; with nothing mapped onto the strand (uniform) it is the colour of twine, one
of `colour::TWINES` (jute, sisal, hemp), and in an assembly copies joined to each other take
different twines (`colour::twine_of_copies`: two alternate along a chain or an even ring, an
odd ring takes the third once).
There is no twine geometry: `twine_impostor.wgsl` draws one capsule per segment and steps each
eye ray down to a height field of plies and fibres, so the outline and the grooves are the
twine's own. It costs several times the coarse view per pixel and is a style for stills. The
CPU rasteriser (`raster`) draws the plain tube. Twine segments are not in the GPU pick pass;
the app picks on the CPU against the nucleotides.

**Turntable** (View options) turns the view slowly about the vertical.

**The twine model.** Export writes what is on screen as a `.glb` mesh (`twine_mesh.rs`) for
ChimeraX, Blender and other renderers: each ply a core tube with seven fibres wound on it, or
one smooth tube a ply for a file about a quarter of the size, and base pairs as rods; every
tube is a closed surface. The colours are those on screen, per vertex. Coordinates are in
angstrom in the frame of the design's own coordinates, which is the frame of an exported PDB,
so the mesh lies on the atoms (the scene's viewing frame is undone). It is written on the UI
thread.

### Pictures of the shell without a GPU

`cargo run --release -p rnatwine-app --example shell_shots -- <library folder> <design> <out>`
writes one PNG per page, dark and light, the View options and About windows, then one per
colour mode, one of the idle motion, the loop handles at rest, under the pointer and pinned,
the handles from far off and with the view turned, the twine style (as plain tubes), the
relaxed design's twine model and PDB, and a relax two seconds in, with its bar and its
readout (`app/shots.rs`). It prints the softest modes with how far each would swing a
nucleotide, any page wider than the side panel, and the stage and gauge of the relax in
progress. The app's own egui pass is run headless and
rasterised on the CPU, with the 3D view drawn by `raster` where the paint callback sits. The
pictures show the layout, the colours and the numbers the app computes. They say nothing
about the wgpu pipelines.

### The Build step

**Start screen.** For a freshly loaded design the tab first asks what is being built:
Single tile, Ring or chain of copies, Tube or sheet, or Dendrimer. Below the choices it
lists the design's saved setups, each loadable in one click. **Setups** returns to this screen.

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

### Edit

The Edit step changes lengths in a design at the nucleotide selected in the view. It adds a base pair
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

**Two engines.** The app edits with RNAtwine's own engine. `rnatwine adjust --engine` has
both:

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
- **pyFuRNAce** (`rnatwine adjust --engine pyfurnace`, not offered in the app): the user's own
  pyFuRNAce redraws the design from its `.json` after each edit, for a pyFuRNAce design only.
  It is also the only way to grow a dovetail back from length 0, which has no nucleotide to
  select.

**pyFuRNAce is an optional tool.** In the app it is used for one thing: when an edited
pyFuRNAce design is saved, the user's own pyFuRNAce, run as a separate Python process
(`rnatwine_run::adjust`), writes the saved design's `.json`. The Edit step looks for a Python
that has it in this order: the path in the Python field of the save section (kept in the
preferences file), `RNATWINE_PYFURNACE_PYTHON`, an active conda environment, `python3` and
`python` on `PATH`, and the usual conda and Homebrew locations with their environments.
Without one, the save section says so, the saved design gets no `.json`, and everything else
works as before. The found version is checked against the versions whose `.json` RNAtwine
reads (`pyfurnace_json::SUPPORTED_VERSIONS`). Another version still runs, and the save
section says it is untested.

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
the live view, replacing any relax still running. Its result keeps the step, the selection and
the view. Until then the line over the view says `EDITED` rather than relaxed. A relax started
from a carried shape can reach a different minimum from one started from the drawing, so the
result can depend on the order of the edits. Relax in Build relaxes the edited design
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
The line over the view says `QUICK RELAX, run #n`. When the edits are done, Relax in Build
relaxes the edited design from its drawing with every stage, and that is the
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
makes the relaxes after the edits quick relaxes, as the app's default, and ends with a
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
compiles and its unit tests run there, and `shell_shots` (above) pictures the shell.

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
`<design>.setups/<name>.toml` (see the Build step above).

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
  appear, plus the reference paths, which change the physics but belong to the Build step.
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
the built geometry, without a multistart. A reference pair is owned by the Build step's file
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
- `FailureMode`: a loop the relax carried no closing restraint for (`KlUnit::left_open`:
  a role of open or join, or a released loop) is `LeftOpen`. The report has no gap or twist
  for it, so it is not judged, is listed as its own population, and gets no marker bond
  across its halves. Of the loops that were restrained, one with a small twist error is in
  contact and mis-registered, and one with a large twist error traveled across the structure. `TRAVELLED_TWIST_DEG` (45) is a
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
cursor: the app divides a drag in points by the view's height before it reaches the camera.
A pan keeps the orbit target within `PAN_REACH` framing distances of the framing's own, as
zoom keeps the distance in its range, so no drag carries the design out of reach. A view preset rotates the camera only. `fov_y` is the vertical field in a view at
least as wide as it is high; in a narrower one the field is opened (`fov_for`) so that the
horizontal field is `fov_y`, and a framing fits a view of any shape. Drawing and picking both
take it. `ray_point_distance` returns `None` behind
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
