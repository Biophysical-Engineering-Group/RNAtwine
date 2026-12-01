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
(egui-wgpu paint callback resources), `prefs` (remembered folder, where the app keeps its
files, which design library it opens), `assemble` (the
Build step's tube/sheet, dendrimer, start-screen and saved-setup widgets), and `app` (the
shell). Everything headless is in `rnatwine_run` and re-exported.

The app computes no physics. Every number comes from `rnatwine-core`, plus one
`energy_gradient_full` at the relaxed geometry for the per-vertex strain map.

### Rail, steps and toolbar

A rail of brushed graphite runs down the left of every page (`app::rail`): the logo, whose
helix turns while anything is computed; the steps in order (**Open**, **Build**, **Inspect**,
**Edit**, **Export**) as numbered discs joined by a twine thread, the step that is on in
honey pine and the thread in color as far as it; and at the foot three buttons of one size,
**Settings**, **About** and the switch to the other of dark and light. **Settings** holds the
CPU cores relaxes draw on (`pool::thread_budget`): half the cores by default (or what
`RNATWINE_THREADS` sets), from one to every core, saved in `prefs.json` (`cpu_cores`) and
applied at start. More lets the searches that relax several starts or conformers side by side
run more at once (a single solve shares its terms among at most `POOL_WORKERS` helpers);
fewer leaves the computer free. Results do not depend on it. A step is enabled once it has
something to show. Opening a design goes to Build, and a finished relax to Inspect. The
**Export** step, the one way to saving, carries a pine badge counting the runs of the
session not yet written to a run file: the runs Export's list marks not saved. **Cmd+S**
(Ctrl+S elsewhere) saves the run on screen from any page, as its **Save...** in that list
does. There is no menu bar of the app's own: the
macOS one is the window toolkit's (About, Hide, Quit). Closing
the window with unsaved runs is held back once, and a dialog offers Export, quitting anyway, or
staying. The logo and the threads take the room the window leaves: in the shortest window
(600 points) the name under the logo goes, and `rail_overlap`, held at zero by a test,
measures whether the steps reach the buttons at the foot. The status line is along the
bottom and begins with the open design (name, nucleotides on screen, loops still needing a
role). The app opens dark, whatever the system theme, since the model's palette is chosen
against it.

The toolbar over the 3D view is an island with two groups (`app::view_toolbar`). On the left,
what is drawn: **Drawn** / **Relaxed**, and the representation (**Coarse** / **Twine** /
**Full atom**). On the right, how: the **Color** menu, **Thermal motion**, **View options** and
**Camera**. Every control is always there and keeps its width whatever is chosen (a control
that cannot act is grayed, its tooltip saying why), so neither group moves. Where the view is
wide enough for both, they share one row across it, the second at its right end; otherwise
each takes a row and the island is as wide as the longer. The **Color** menu is one button as
wide for every mode (`app::colour_menu`); plain is a submenu of the plain colors of the
style drawn (the twine view's jute, sisal and hemp, `colour::TWINES`; the coarse view's
sapphire, gold and jade, `colour::PLAINS`), with "alternate copies" when an assembly is on
screen. **View options** opens a window with the caption of the color
mode, whether the kissing-loop handles are drawn over the view, the twine's plain tubes, the thermal-motion intensity and
the selection; the full-atom coloring and atom size appear there while Full atom is drawn.
**Camera** opens a window where View options stands, under the toolbar at the view's upper
left, and the two replace each other (`app::open_view_window`): **Reset view**,
four views along the structure's axes (front, long axis, second axis, quarter roll), the
turntable with its speed (5 to 90 degrees a second, 23 to start) and the lighting (see
*Lighting* below). The window scrolls when the view is too short for it. Base pairs, kissing loops, crossovers and clashes are
always drawn. The color menu offers four modes (`app::COLOUR_MENU`): plain, displacement
from the drawing, flexibility, and 5′ to 3′. Strain, bend and kissing-loop role remain in
`rnatwine_run::scene::ColourMode` and are not offered: the loop handles show each loop's role.

- **Relax** is pinned under the Build page, as wide as the panel. It runs what that page is
  set up for and says so: "Relax tile", "Relax 6 copies", "Relax tube 12 x 6", with the wait
  to expect under it ("about 25 s"). While a relax runs the strip shows, top to bottom: the
  progress bar, for the whole run; what is relaxing ("Relaxing: one-copy reference solve",
  "Relaxing: bent-copy starts: 2 of 7 relaxed, 7 at once") with its stage under it, dimmed
  ("final relax"); the time so far against the time expected ("0:42 of about 1 min"); **Cancel relax**, in red; and **Details**, folded, with the junction
  search and the solver's iteration, energy and gradient. See *The twine elements* and *The
  wait to expect* below.
- **The drawing.** Opening a design shows it as pyFuRNAce drew it, built under the current
  flags and loop roles and unrelaxed, so its loops can be picked before any relax. Until a
  relax, the drawing follows those settings: when they change it is built again once they
  have stood `REDRAW_SETTLE` (0.5 s), so a burst of edits builds once (`App::follow_drawing`).
  The design's own choices, an other isomer among them, stay. The drawing is built on a
  worker thread, since the largest designs take seconds; a result for a design that is no
  longer open is dropped, and a rebuild that fails leaves the drawing as it was.
- **Reset view** (Camera) frames the whole design again; it moves the camera and nothing else. Zoom,
  by scroll or trackpad pinch, stays between 0.05 and 20 times the framing distance and
  moves at most 1.25 times per input event, so the design cannot be lost from view.
- Once a relax draws its first live iterate, **strain** and **bend**
  colouring switch to **displacement**: those two are evaluated where the scene was
  built and would not move with the structure.
- **Cancel relax** stops the relax at its next iterate. The app keeps no result, and the last
  live iterate stays on screen, labeled as one.
- **Drawn** / **Relaxed** switch a result between the design as built from its drawing, the
  shape the relax started from (`case.pos_built`), and its relaxed geometry, in the same
  frame (`Scene::swap_geometry`); nothing is rebuilt and nothing is cleared. Before a relax
  the switch shows Drawn, grayed. Clashes describe the relaxed geometry and are hidden on the
  drawn one. This is the one
  geometry switch: the full-atom view and its PDB export follow it (`atoms_geometry`), and
  the export is named `<name>.pdb` or `<name>.initial.pdb`.
- **The view's label** (`shown.rs`), along the foot of the view, level with the Relax strip's
  bar, says what is drawn: the initial model, a relaxed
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
  The view's label prefixes the stage with `conformer k of n`, the lowest-numbered one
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
| Open | **Library** (the repository's `library/designs/` when the app runs from a checkout, else the installed app's own copy; see Where the app keeps its files), **Folder**, **Open...** (one file of any kind it reads, opened as what it is, with the kinds listed under it; below), the registry picker when `RNATWINE_DESIGNS` is set, and the open folder's designs as cards (size, kissing loops, saved setups), found by typing part of a name. A design that cannot be built says why and does not open |
| Build | first the design's saved setups as cards, each with what it builds and a badge when it carries settings that are not the adopted ones (`setups::describe`, read from the setup's own config), then what to set up: the tile alone, copies (dimer, ring, chain), a tube or sheet, or blocks from runs. Then the setup: loop roles, copies and topology or the lattice (below). Dendrimer growth is not offered (`rnatwine grow` has it). The design's files and its KL template are folded at the foot. **Relax** is pinned under the page |
| Inspect | **This run**: metrics and the kissing-loop table; for a lattice the interior score (`analysis::lattice_score`). **Runs**: this session's runs, those not saved marked, with the opt-in comparison. **Compare**: the relaxed model against a structure, a density map or another run, and Relax into map for a map (below) |
| Edit | stem, dovetail and linker length edits, and loop and motif slides, at the selected nucleotide, each relaxed from the shape on screen (below) |
| Export | for an imported design, **Write pyFuRNAce .json** ([pdb_import.md](pdb_import.md)); **Runs**: every run of the session with its energy, termination and whether it is saved and on screen, each with **View** and **Save...**, and **Save all unsaved...**; **Structures of run #n**, the run on screen: write relaxed `.dat`, **Write relaxed pyFuRNAce .json**, export the full-atom PDB (below); **Export image (.png)** and **Write twine model (.glb)** |

**About** (`about.rs`) shows the logo and says what RNAtwine is, gives the model in three paragraphs and its
figures (the calibrated mechanics of a duplex, the crossover rest length, the capsule radius,
the steric distances, the kissing-loop templates and kT), and the credits. The wording follows
the paper; the distances are read from `rnatwine-core`. The app does not offer the parameters
for editing. When a setup or config that was loaded changes some, About lists those below the
credits with the way back to the standard ones. A config file given to `rnatwine relax
--config` is the way to run others.

**Interface text.** Labels, captions and status lines state what is on screen and what a
control does, in plain words and without emphasis in capitals. The view's label
(`shown::Shown::label`) names the picture: `AS DRAWN`, `AS IMPORTED`, `RELAXING (stage):
iteration n`, `RELAXED, run #n`, `QUICK RELAX, run #n`, `EDITED (n edits), not yet relaxed`;
a relax in progress or stopped is drawn in the caution color. A run under the standard
parameters carries no parameter word; one under others names them.

The side panel is bounded (340 to 640 points). Every page wraps to its width: `side_overflow`
measures how much wider than the panel a page's contents were, a test holds it at zero for
every page in a 900 x 600 window, and `shell_shots` prints it. A page that did overflow is
scrolled sideways and never widens the panel, since a right panel wider than its bound is
drawn with its left edge under the view.

### Runs, Open and Export (`app/runs.rs`)

**Each run's run file.** A finished relax's run file (`Solved::to_runfile`) is kept with its
history id as the run is adopted, so any run in the list saves as it was solved: its own flags,
assembly and junction state, loop roles and coordinates, not the live ones. A record goes with
its run when the history drops the run or clears it with its design. **Save...** asks for a
path (`<design>_run<n>.rtrun` offered); **Save all unsaved...** asks for a folder and writes each
unsaved run there under that name, or, when a file of that name is there, beside it as
`<design>_run<n>_2.rtrun` (the first free `_k`, `open::unused_path`); a file is never replaced
unasked, and the status names the runs written under another name.

**A run relaxed into a map** is not saved to a run file. The run file has no place for the map
stage, and a file holding the fitted coordinates as an ordinary run would reopen as one. Its
Save button is off and says so, Cmd+S says so, **Save all unsaved** leaves it out, and it does
not count as unsaved when the window closes. Its record is its structures: Export writes the
fitted `.dat` and the full-atom PDB in the map's frame, with the records the command line
writes ("Relaxing into a map" below).

**The run on screen and its structures.** Export's structures are always of the run on screen,
named in the heading; with the drawing on screen there are none to write. The latest run's case
is in memory. An earlier run is exported on its own case, restored from its record on a worker
(`open::restore`, below) with the report its solve made, never on the latest run's case: its
relaxed `.dat` is byte for byte the one written while it was the latest (a test, and the
`runs_shots` harness on a library design). The panel gives its energy at its coordinates on the
restored case beside the one recorded when they differ. Its full-atom PDB is written on a worker
(`session::export_pdb`), and the B-factor column filled with its own RMSF, as for the latest run.

**Viewing an earlier run.** `show_run` measures and draws a run on the latest run's case only
when the two share one (`open::shares_case`: the same design, reference, loop roles and
assembly, its joins in any order and its junction state the same, and the same flags but for
those that choose only the start: `quick_start`, `assembly_facing_offset_nm`, `assembly_belt`,
`assembly_belt_chord`, `assembly_expand`, `assembly_bent_start`). Any other run, two dimers of
one design in different junction states, say, is restored first and drawn on its own case.
This also lets a run be viewed after the drawing has replaced the latest run's model.

**One Open.** **Open...** takes any file the app reads and opens it as what it is
(`open::classify`, by extension, case ignored, and the files beside it): a design's `.dat`,
`.txt`, `_forces.txt` or `.top` opens the design; a pyFuRNAce `.json` opens as described under
Session; a `.pdb`, `.cif`, `.mmcif` or `.ent` is imported (`import_ui.rs`, see
[pdb_import.md](pdb_import.md)); a `.dat` or `.oxdna` with only the `.top` of its name beside it
is imported as an oxRNA configuration (a `.dat` with its `.txt` is a design), and so is a `.top`
with only its `.dat`; an `.rtrun` is a saved run. Anything else is refused with the list of what
is read, which is the list under the button (`open::FORMATS`).

**Where an import writes.** An import writes a design folder, and the input's own folder may be
read-only, shared, or simply the wrong place. So the import dialog first shows the folder it
will write, `<input folder>/<input name>/` by default (`import::out_dir`), and **Change...**
picks the folder it goes into. Nothing is written until **Import**. A folder that already
exists is named as such, since the import replaces its files of the same name. Re-import writes
to the folder shown, so a changed folder takes effect there too. A capture script imports at
once into the default folder, as `rnatwine import` does without `--out`.

**A run file opened.** Its design opens under the run's flags, reference, assembly (or lattice)
and loop roles, which become the Build step's, and the run is restored on a worker, not solved
again: the case built as a score builds it, the measures and the energy taken at the stored
coordinates, and the termination, gradient, iterations and solve time as the file recorded
them. A relax from a run's coordinates stops at once only when their gradient is within the
gradient stop, which a run ended by the Newton stop, above it, is not. The run joins the
session's runs, counted saved, its record the file itself; opened in a session on the same
design, the runs already there stay. The status gives the energy as `as saved`, or as
`scored <E> under this version (saved <E>)` for a file whose recorded energy this version does
not reproduce. A design no longer where the file says is refused by name, before anything is
opened. Nothing recorded of the schedule (stages, ramp, the per-copy reference) is rebuilt.

### Colour modes, flexibility and the idle motion

The view colours nucleotides by one of seven modes (`scene::ColourMode`): strain, bend,
flexibility, displacement, 5' to 3', KL role and plain. 5' to 3' runs each strand
from its 5' end (blue) to its 3' end (gold) and lightens all the way, so the direction reads
without the hue (`colour::strand_ramp`, `scene::strand_fractions`). In an assembly each copy's
strands start again.

**Flexibility** is the harmonic RMSF at 310 K per nucleotide, from the model's Hessian at the
relaxed geometry: the thermal spread the `relax` command reports (`session::flexibility`,
[numerics.md](numerics.md)). The ramp spans the structure's own range on a log scale
(`colour::flexibility`, `Scene::rmsf_range`): teal at the 2nd percentile of the determined
nucleotides' RMSF, red at the 98th, and the caption gives both in nm. A fixed cap did not
serve: a whole tile moves 0.35 to 1.5 nm (5HTA), a 6HB-C dimer 1 to 40 nm, so under the old
1-nm cap nearly every nucleotide was red. RMSF spreads by factors, hence the log scale.
Nucleotides the spread does not determine carry a mode too soft to measure: they are the
loosest of all (the free single-stranded ends), drawn red with the caption saying so. It is computed
on a worker thread, on its own copy of the model, the first time the flexibility colours, the
idle motion or a PDB export asks for it, and belongs to one solve (`solve_serial`): a new
relax drops it. It is of the relaxed geometry of the latest relax, so the initial geometry, a
run redrawn from the runs list and a relax in progress are drawn gray.

**Thermal motion** (the toolbar; `breathe.rs` in the code) draws the relaxed structure, coarse or twine, swinging along its
softest motions of the whole (`breathe::Breath`). The modes drawn are the softest positive,
non-rigid ones (`modes::mode_kind`, as the thermal spread classes them) that move at least
`breathe::COLLECTIVE_SHARE` (a tenth) of the nucleotides, by participation ratio
(`breathe::moved`, `breathe::collective`). An assembly's loose ends are softer than any
motion of the whole: the 6HB-C type-1 dimer's twelve softest positive modes each move 3 to 8
nucleotides (one moves 115), its motions of the whole (365 to 1,127 nucleotides) come after
them, and drawing the softest eight left the structure still but for its ends. The search
therefore takes the spread's 40 lowest modes and `breathe::LOCAL_PER_COPY` (12) more for each
copy (`breathe::search_size`), doubled while fewer than `breathe::MIXED_MAX` are found, to at most `breathe::SEARCH_MAX` (320) (`breathe::widened`); with none found, Thermal motion
is grayed and says so. Mode `j` has the amplitude `gain * sqrt(kT / lambda_j)`,
held to `breathe::reach`: a mode soft enough for that amplitude to carry a nucleotide many
bond lengths along a straight line (a loop or end the model barely holds: the harmonic
estimate gives one design's softest mode 122 nm) is drawn only as far as changes its
most-changed backbone step by `STEP_CHANGE_MAX_NM` (0.3 nm), and the view's label says
how many modes are held. A mode that carries its nucleotides along together, as a bend of
the whole tile does, changes no step and is not held. One control, in View options, sets
the swing: the intensity, the share of the thermal amplitude at 310 K drawn (25 % to start,
0 to 100 %); the eight softest such modes are mixed. (Temperature and amplitude were separate
knobs, but both scaled the same swing.) Its one control is the amplitude, `gain` times each mode's sqrt(kT/lambda) at 310 K (default 25%), set by a 1950s-style pointer knob (`knob.rs`) centered in View options. It has no scale numbers, only a wedge that widens along its sweep: it is a coarse control. Drag up or right, scroll, or use the arrow keys; double-click resets; turning it up starts the motion. Thermal motion is grayed, saying why, until there is a
relaxed structure to move: it needs a relax, the latest relaxed structure on screen, the
coarse or twine view, and no relax running. The amplitudes are the model's. The speeds and phases are chosen so the loop repeats every
`breathe::PERIOD_S`, so the motion is a picture of the modes and not a trajectory. Only the
picture moves (`build_draw::build_displaced`): the scene, its colours, the metrics, the loop
table and every export stay those of the relaxed structure, and the view's label says
the structure is drawn off its coordinates. Picking follows the structure as drawn. It is a
harmonic estimate about one minimum of a coarse model and cannot show a loop opening.

**The PDB's B-factor column.** A full-atom PDB of the relaxed geometry written from the app
carries the same column as `rnatwine relax --pdb`: the harmonic RMSF in A, with the same two
REMARK 3 records, and 999.99 for a nucleotide the spread does not determine
(`session::set_pdb_rmsf_column`). The file is written first and the column filled in when the
flexibility is known; the status line says when. A PDB of the initial geometry is left alone.
The export dialog offers `.pdb` and mmCIF (`.cif`); the name's extension picks the writer, and
mmCIF is proposed first when the structure's strands, residues or atoms would clamp or wrap a PDB
field (`rnatwine_pdb::write::pdb_holds`). In an mmCIF file the RMSF goes into `B_iso_or_equiv`,
with two comment lines before the atom loop in place of the REMARK records.

### Theme

`theme.rs` holds the app's colours, one `Palette` per mode: three grounds (behind the view,
panels, raised), text and dim text, sapphire as a fill and as text, honey pine as a fill (the step that is
on, the count of runs unsaved, a loop that joins, the bullets of the headings), sand gold as the
text of a caution, and an alert red. `theme::install` builds both egui styles from them; widgets take colours from
`theme::of(ui)` (`good`, `warn`, `alert` for the three meanings) and never from the model's
palette, whose colours are picked for the 3D view and are not all readable as text. Every
text colour is tested to 4.5 to 1 on every ground it is drawn on, in both modes.

The model is drawn for the ground it sits on, through two settings of the palette.
`Palette::model_light` (`render::Lighting`) sets the shader's ambient light, a rim of light
added at the outline, and a darkening of the outline. The dark ground keeps the original
lighting (ambient 0.28, rim 0.18, no edge). The light ground uses ambient 0.46, no rim and an
edge of 0.62, because a lit outline blends into a light background while a darkened one draws
the shape like a pen line. `Palette::model_deepen` (`ViewOptions::deepen`,
`build_draw::deepened`) darkens pale colors in proportion to their luminance, up to 0.32 on
the light ground. Pale grays, straw and the selection gold then hold against the background,
and the saturated ends of the ramps keep their full strength. An earlier flat gain of 0.6
muted every color equally. Element colors in the full-atom view are not deepened. Dimmed
geometry fades toward the mode's ground (`ViewOptions::ground`). `common.wgsl::shade` and
`raster::shade` compute the same terms, so CPU pictures match the GPU. The rail is brushed graphite with white text in both modes: one even run from a lighter top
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
`assets/twine_bar.png`, `assets/twine_tile.png`; the window and dock icon is `assets/app_icon.png`, set at start so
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
  points) high: the model's A-form duplex (`helixfit::ideal_duplex` with the default helix
  parameters, so its major and minor grooves are the model's), straightened out and seen
  from the side, turning about its axis once every `TURN_S` (1.6 s). `assets/twine_bar.png` holds
  the turn as `BAR_FRAMES` (24) frames, each a strip `BAR_W` (1440) pixels long and
  `BAR_H_PX` (72) high, one under another; `twine_art.rs` renders them on the CPU with the
  twine shader's own shading (`examples/bar_frames.rs` writes the file). The bar shows the
  frame due (`bar_frame_at`) from its left end, and is drawn again only when the next frame
  is due. The tip stands at the fraction given and fades out over `BAR_FADE`; a relax just
  begun shows `BAR_STUB` of it.
- **What the bar measures.** How far the whole run has come, start to finish
  (`rnatwine_run::progress`), from what the run says of itself as it goes, never from a clock.
  A run is a sequence of parts, each weighted by its usual share of the time: an assembly's
  one-copy reference solve, its relax and its cut-copy reference solve (a one-copy solve
  weighs `(1/copies)^1.5` of the relax); on the bent-copy path the short chain, its seeds and
  the starts (7, 16 and 77 %). A part is one solve, or a batch side by side (the seeds, the
  starts, the conformers of a junction search), counted as the work done of the work done and
  left: each solve running by its own stages and gradient (`StageFollow`), each waiting as a
  whole solve, each finished as far as it had come when it stopped (a conformer cut after its
  drive counts as what it ran); the starts' two batches count as one. A solve tried at
  several settings in turn (a facing dimer's offsets) counts each try as its share. A solve is one fold, or two when a final stage follows, and a fold runs through its
  stage kinds by fixed shares (`STAGE_KINDS`: drive 12 %, staged relax 12 %, axis-bend ramp
  8 %, bend-stiffening phase-in 8 %, final relax 52 %, remedies and checks 8 %), numbered
  stages ("stage 2 of 5") splitting their kind evenly. Within the running stage the bar
  advances by the fall of the gradient's infinity norm from its first value in the stage
  toward the gradient stop (`lbfgs::GRAD_STOP_PN`), in decades (`gauge`). A stage or part
  that does not run is skipped, so the bar can jump; it never runs back (the app holds the
  largest fraction shown). The shares are a compromise between measured runs
  (`examples/stage_times.rs` prints each stage's seconds and where the bar stood as it
  began): the final relax took 37 and 54 % of 5HTA's two folds and 80 and 84 % of a chain of
  eight Strip_3x copies'. The bar says nothing of the time left; the line under it does.
- **What is relaxing.** A solve nested in the run's, the one-copy reference solve in an
  assembly's build or the cut-copy reference solve after it, runs on the run's own progress:
  its name stands before its stage in the line ("one-copy reference solve · final relax"),
  its iterations move the bar, and the reference solve's iterates are drawn when the copy is
  what is on screen (an iterate is drawn only on a scene of its size). A batch side by side
  shows the lowest-numbered solve still running: its iterates, its assembled start and its
  stage after the batch's count.
- **The thread** between two steps of the rail is the same picture on its side
  (`Art::thread_down`), faint beyond the step that is on.

### The wait to expect

`estimate.rs` says how long a relax will take, before it and while it runs. Three sources,
best first. (1) Earlier relaxes of the same setup (design, what is relaxed, nucleotides in
all) on this computer: their median, "as last time". (2) A law of time against size with the
range most relaxes of that size take, scaled by the median ratio of this computer's earlier
relaxes of anything to the law. (3) The law and its range alone. The law is the paper's: the
least-squares line, log-log, through the wall times of the 217 relaxations whose results it
uses (Supplementary Fig. solver b; tiles, assemblies, ring scans and short chains of 364 to
9,768 nucleotides, one thread each on a loaded 18-thread computer), `PAPER_BASE_S *
nt^EXPONENT` seconds (6.09e-5 and 2.138). 80 % of those runs lay between `LOW` (0.26) and
`HIGH` (3.8) times it, at every size, so before a first relax the readout is that range
("usually 30 s to 7 min"): designs of one size differ that much. `SINCE_PAPER` (0.41) scales
the paper's runs to this version at its default threads: five jobs of the paper's figure run
timed again (5HTA tile, 6HBC_prog, 5HTB_3X sheet and the 6HB-C type-1 dimer, all among the
217, and the Strip_3x_alphaKL_G_CAA chain of eight, a figure-run job the panel leaves out) took
0.61, 0.60, 0.41, 0.12 and 0.17 of their figure-run times, the assemblies gaining most from
solving their starts side by side; four of the five lie in their range and the fifth just
under it. The wait is worded coarsely ("under 5 s", "25 s", "1.5 min", "1 h 10 min",
"2 to 9 min"); a relax that outlasts the upper end of its range says so ("5:00 so far, longer
than the usual 15 s to 4 min"). Each finished relax started from the Build page is kept, from
the click to the result, in `timings.tsv` beside the preferences file (design, what,
nucleotides, seconds; the latest 400). Relaxes after a length edit are not timed.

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
go; in Edit it selects the first nucleotide of the half it marks instead, for the loop's slide,
and the loop stays pinned. A click elsewhere picks a nucleotide as before. Handles follow the structure as drawn,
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
odd ring takes the third once). The coarse view does the same with its own plain colors
(`colour::PLAINS`, `colour::cycle_of_copies`). The copies and their joins are the scene's own
(`Scene::copy_starts`, `Scene::copy_joins`, from the case it was built from), so a drawn
assembly alternates before it is relaxed, and "alternate copies" in the plain submenu turns
it off.
There is no twine geometry: `twine_impostor.wgsl` draws one capsule per segment and steps each
eye ray down to a height field of plies and fibres, so the outline and the grooves are the
twine's own. It costs several times the coarse view per pixel and is a style for stills. The
CPU rasteriser (`raster`) draws the plain tube. Twine segments are not in the GPU pick pass;
the app picks on the CPU against the nucleotides, within the tube's radius of its axis.

**Turntable** (Camera) turns the view slowly about the vertical, at the speed set there.

**The image.** Export writes the 3D view as a PNG (`image_export.rs`): what is drawn, in its colors and from its camera, at one, two or four times the view's size in points (the pixel sizes are on the buttons), on the view's ground or a transparent one. It goes through the renderer the view uses, on the app's own GPU, into an offscreen target that stores the shaders' colors as the window's surface does (`Rgba8Unorm`, not an sRGB format, so the image has the screen's colors rather than paler ones), drawn `SUPERSAMPLE` (2) times finer along each side and filtered down in linear light, weighted by coverage, so edges are smooth and a transparent ground does not darken them. An image wider than the GPU's largest texture is shrunk to it, and one too large to draw finer is drawn at its size (`image_export::sizes`). If the GPU path fails, the CPU rasteriser (`raster.rs`) stands in, the twine as plain tubes, on a transparent ground when one is asked for, and the status says so. The render mode draws through the same function (`image_export::draw`).

**The twine model.** Export writes what is on screen as a `.glb` mesh (`twine_mesh.rs`) for
ChimeraX, Blender and other renderers: each ply a core tube with seven fibres wound on it, or
one smooth tube a ply for a file about a quarter of the size, and base pairs as rods; every
tube is a closed surface. The colours are those on screen, per vertex. Coordinates are in
angstrom in the frame of the design's own coordinates, which is the frame of an exported PDB,
so the mesh lies on the atoms (the scene's viewing frame is undone). It is written on the UI
thread.

### Selecting a nucleotide

**Picking** (`app/nt_card.rs::pick_at`) hits what is drawn, on the CPU. In the coarse view it
takes the front bead or bond, with beads at 1.6 of their drawn radius. In the twine view it
takes the nucleotide whose stretch of tube the ray passes through. In the full-atom view it
takes the front ball or stick (`build_draw::pick_drawn`; balls at least 0.09 nm, sticks
0.05 nm), which selects that atom's residue and records the atom. The pointer over the view
rings the nucleotide under it before any click, and the cursor becomes a hand.

**What a selection draws** (`build_draw::Focus`). The selected nucleotide is gold. Its partner
(base pair, otherwise kissing-loop partner) is sky blue, and the pair between them is a gold
rod. The neighbors of both along their strands stay at full color while everything else
fades (View options, dim). In the coarse view the two beads are enlarged. In the twine view
each is a one-nucleotide band of the twine in its color, drawn as a collar 1.2 and 1.1 times
the tube's radius, so a band half hidden behind another strand still shows; a nucleotide on
no strand of two or more is drawn as a bead. In the full-atom view the two residues' carbons
take the two colors (every atom does when coloring by residue) and their balls are 1.3 times
larger (`atomistic::draw_atoms_focused`). Over the view, a ring with a dark halo marks the
selection and its partner whatever lies in front, with a chip naming the selection.

**View options** keeps the same sections in every view. *Model* has a size and a style
row whose meaning follows the view: the coarse spheres' radius (nm); the twine's thickness (a
multiple of `TWINE_RADIUS_NM`) and rope or tube (`ViewOptions::plain_twine`, remembered); the
full-atom balls' size and coloring by element or nucleotide. *Show* toggles the loop labels,
base-pair rods, loop and bKL bonds, crossovers, clash markers, the drawn model as an overlay
and the dimming of all but a selection. Then *Thermal motion*.

**Lighting** (Camera; `lamp.rs`, `theme::ViewLight`) sets where the light comes from and, for
the ground in use, the shadow fill, rim and outline (`render::Lighting`), with controls in the
thermal-motion knob's bakelite and no scales; hovering gives the values. The lamp dial is an
ivory ball lit under the current settings by `raster::shade`, the shader's lighting term for
term. Its brass lamp stands where the light's direction meets the ball: the angle round the dial
is the azimuth (from the right; 90° lights from above), and the lamp sits cos(elevation) of the
radius out, grazing at the rim and head-on in the middle. Drag the lamp; the wheel turns it round
(up is clockwise, one turn per `knob::SCROLL_FULL_PT`); once it is clicked the arrow keys move it
`knob::KEY_STEP` of the radius; a double click returns the direction to `render::LIGHT_DIR`.
Three small knobs (`knob.rs`) set fill, rim and outline, 0 to 1, on the ground on screen; the
other ground keeps its own, and a double click returns a knob to its ground's value
(`Palette::model_light`). The push-button returns the direction and both grounds to the
defaults. A focused knob or dial keeps the arrow keys (`knob::lock_arrows`), which egui would
otherwise use to move the focus. The lighting lasts the session and is not saved; the image
export uses it. `shell_shots` draws the window at the defaults (`8_camera_*`) and with the lamp
moved low on the left (`8_camera_lamp_*`).

**Compare** (Inspect; `app/compare.rs` on `rnatwine_run::experiment`, also `rnatwine compare`)
compares the relaxed run on screen with a PDB or mmCIF structure, deposited or modeled, an
MRC/CCP4 density map, or another run: one of this session's (**Run this session**, listing the
runs other than the one on screen) or a run file (**Open run file...**, `.rtrun`). Files are
read on a worker thread. A run is compared by its nucleotide sites, the same sites the model
has. A run of the same design (as many nucleotides, the same sequence) is matched nucleotide i
to nucleotide i (`How::ByIndex`): RMSD after Kabsch superposition and each nucleotide's
deviation. Two runs can number the identical copies of one assembly differently, so the copies
of a run of whole copies are matched under every labelling up to `RELABEL_ALL` (4) copies, and
under the cyclic shifts and their reverses above; only copies of identical sequence are
exchanged, the lowest RMSD is kept, and the panel says which labelling won and the RMSD as
numbered (`Relabel`, copies numbered from 1, model -> run). A run of another design is treated
as a structure whose chains are its strands. A run file's sequence and strands come from the
design files it names, else files of the same names beside it; when neither is found and it
names the open design, the open design's are taken and its description says so
(`Reference::for_design`). Chains whose sequence matches a design strand (semi-global
alignment; at least `experiment::MIN_IDENTITY` (0.8) of the aligned nucleotides identical,
covering at least `MIN_COVER` (a quarter) of the shorter) are compared nucleotide for
nucleotide: C1' RMSD after Kabsch superposition. Anything else is fitted by shape: the model's
C1' sites moved rigidly by ICP (`ICP_ITERS`, from four principal-axis starts) into the
reference's C1' sites, or into a map's largest 6-connected piece above a contour that encloses
`enclose` times the model's molecular volume (`NT_VOLUME_NM3` = 0.30 nm^3 a nucleotide; default
2, about the manuscript's mean + 8 sd on EMD-13592). A map's mirror image is fitted too and
kept when its mean distance is below `MIRROR_MARGIN` (0.9) of the original's, and the panel
says so. The comparison is keyed by the run on screen (its history entry's coordinates) and the
contour, so a run put on screen from the Runs list is compared in its turn; with no relaxed run
on screen there is nothing to compare. The reference is drawn over the relaxed structure in
pale lilac (`build_draw::add_reference`: a structure's C1' trace, a run's strands, a map's
surface voxels as dots; a run's only when asked, since within a nanometre of the model its
trace hides the colors), and the color mode **vs reference** colors each nucleotide by its
distance, scaled to the 95th percentile, gray where not compared. The model stays where it is;
the reference is moved. The same fit places a map for `rnatwine relax --map`
(`experiment::place_in_map`; "Relaxing into a map" below).

**Relax into map** (`app/maprelax.rs`) sits below the comparison when the reference is a density
map. It relaxes the run on screen into the map through the pipeline `rnatwine relax --map` runs
after its solve, so the two give the same coordinates for the same run and settings (a test
drives it through the capture runner and compares the files with the command line's). The form
takes the resolution in Å, filled in and labelled with its source when an EMDB header beside
the map or a header label states one, and required otherwise; the hand (auto, as read, mirror);
the weight scale (default 1); the noise (residual, the default, or solvent); and an optional
second map to check against, typically the other half map, which the relax never reads. It
runs on a worker as Relax does, with the iteration, energy and gradient on the panel and a
Cancel that keeps nothing. The result becomes a run of the session, labelled `relaxed into
<map> from run #<n>`, and is put on screen; its report's `relax into map` block (placement,
weight, energy change, termination, clashes, loops formed, handedness, map fit before and
after, shape change) is shown under the form. Compare measures a run relaxed into the map open
where the relax placed it (`experiment::compare_placed`), not by a new fit, so the colors by
distance are those of the placement the files are written in. A run relaxed into a map is not
relaxed again; its source is. The run on screen must be the latest run or one whose model is
restored, as for Export.

**The card** (`nt_card`, data from `inspect::report`) sits at the view's top right. It shows:

- **Head:** the base and index, the atom clicked, the strand and its length, the copy, and
  four buttons (5' and 3' neighbor, partner, center the view).
- **Pair:** the partner, the pair class from the two bases (Watson–Crick, G·U wobble,
  non-canonical), and the kissing loop.
- **Context:** three nucleotides either side along the strand, the pairing marks, and the
  partners read 3' to 5'.
- **Model:** how far the relax moved the nucleotide, its RMS fluctuation once that is
  computed, and up to two close contacts.
- **Structure:** the conformation once full atoms are built for the geometry on screen; in
  Inspect without them, a Build button. It gives the sugar pucker (pseudorotation phase),
  anti or syn with χ, the backbone torsions α to ζ (A-form values on hover), the C1'–C1'
  distance to the partner, stacking on each neighbor (ring centers within 4.5 Å and planes
  within 30°), and a backbone gap where O3'–P exceeds 1.8 Å.

Torsions follow the IUPAC definitions and atom names are read with `'` or `*`. The left and
right arrow keys step to the 5' and 3' neighbor, P to the partner, and Escape deselects.

### Pictures of the shell without a GPU

`cargo run --release -p rnatwine-app --example shell_shots -- <library folder> <design> <out>`
writes one PNG per page, dark and light, the View options and About windows, then one per
colour mode, one of the idle motion, the loop handles at rest, under the pointer and pinned,
the handles from far off and with the view turned, the twine style (as plain tubes), the
relaxed design's twine model and PDB, a paired nucleotide under the pointer and then
clicked with its card in each style (`19_hover_*`, `20_picked_*`), and a relax two seconds
in, with its bar and its readout (`app/shots.rs`). It prints the softest modes with how far each would swing a
nucleotide, any page wider than the side panel, and the stage and gauge of the relax in
progress. The app's own egui pass is run headless and
rasterised on the CPU, with the 3D view drawn by `raster` where the paint callback sits. The
pictures show the layout, the colours and the numbers the app computes. They say nothing
about the wgpu pipelines.

`cargo run --release -p rnatwine-app --example runs_shots -- <library folder> <design> <out>`
draws the Open page and Export with three runs under different stiffnesses: the latest on
screen, an earlier one on its own restored model, and a saved run opened from its run file in
the same session and in a new one. It prints each run's numbers, whether the earlier run's
relaxed `.dat` from its restored model matches the one written when it was the latest, and
each opened run's energy against the saved one.

`cargo run --release -p rnatwine-app --example blocks_shots -- <block config> <out> [--relax]`
loads a config of blocks through the From runs card, which opens the blocks' design, places
them and draws the card dark and light, and the start coloured by strain. With `--relax` it
relaxes through the card, draws the relax a few seconds in and the result, and prints the run's
four numbers and each joined loop's gap and twist error.

`cargo run --release -p rnatwine-app --example view_look -- <design .dat> <out> [<nt>]` draws
the 3D view alone through the real wgpu pipelines: coarse, twine and full atom, on both
grounds, with and without a selection. On a machine with no GPU adapter it falls back to
`raster` and reports that it did.

### Capture mode

`RNAtwine --capture <script.toml> <out dir>` (from the bundle,
`bin/RNAtwine.app/Contents/MacOS/RNAtwine --capture ...`) takes screen captures of the real
window (`app/capture.rs`). It opens the app's window at the script's size in points and its
pixels per point (egui is zoomed by the ratio to the screen's own scale, so a shot is laid out
the same on any screen), and for each shot makes the changes the shot names one at a time,
each once the app has settled after the last: no relax, drawing, run restore, full-atom build,
flexibility, comparison, edit, placement or import running, three frames in a row, and on the
GPU the drawing uploaded and drawn. Half a second after the last change it asks for
`ViewportCommand::Screenshot` and writes the window as the GPU drew it to `<out>/<name>.png`.
`manifest.json` records each shot (name, file, section, caption, design, theme, size in points,
pixels per point, pixels, the 3D view's rectangle in pixels for cropping, seconds, and its
problems) and `capture.log` what was done, each run's four numbers and each comparison.
Before the picture each shot's state is checked (the step and page, the design, the run on
screen, the comparison, the selection and its card, the windows, the drawing, the colors, the
thermal motion, a side panel wider than its bound); a miss is logged as a problem and the run
goes on. While it runs the user's input is dropped, Esc stops it, and the preferences are
read but not written. The window should stay in front: macOS may stop drawing a hidden window.

A shot naming the same `design`, `setup`, `run` and `relax` as the one before keeps its
session (a relax is not repeated); any other closes everything, puts the parameters back to
the adopted set and opens what the shot names, so each picture depends on its own keys only.
A relax pictured under way, or an editing session, is ended by the next shot.

The script is TOML (`app/capture/script.rs`), read strictly: an unknown key is an error.
`[window]` has `width`, `height` (points, at least 900 x 600) and `ppp`; `library` is the
design library the shots' design names are found in (the repository's when absent); `[paths]`
names folders that paths use as `{name}`. Paths are relative to the script, after `{name}`
and a leading `~`. Each `[[shot]]` takes:

| Key | Value |
|---|---|
| `name` | the file name without `.png`; letters, digits, `-`, `_`, `.`; unique |
| `section`, `caption` | copied to the manifest |
| `theme` | `light` or `dark` (default `dark`, as the app starts) |
| `themes` | a list of themes: one shot each, named `<name>-<theme>` |
| `design` | a library design by name, or the path of a `.dat` |
| `setup` | one of the design's saved setups, by name |
| `run` | a run file (`.rtrun`) to open |
| `relax` | relax as set up before the picture |
| `relax_capture_s` | picture the relax this many seconds in, then stop it |
| `press_relax` | press Relax once, as set up, without waiting: a refusal is the picture |
| `step` | `open`, `build`, `inspect`, `edit` or `export` (required) |
| `page` | Build: `start`, `setup`, `tile`, `copies`, `lattice`, `blocks`; Inspect: `run`, `compare`, `runs` |
| `view` | `coarse`, `twine` (rope), `tube` (plain tubes) or `atom` |
| `geometry` | `relaxed` (default) or `drawn`, the Drawn / Relaxed switch |
| `drawn_model` | the drawing as a pale overlay on the relaxed model (View options) |
| `atoms` | build the full-atom structure whatever the view, for the card's conformation |
| `colour` | `plain`, `displacement` (default), `flexibility`, `strand`, `reference`, `strain`, `bend`, `kl_role` |
| `camera` | `{ preset, yaw, pitch, roll, zoom, pan }`: `front`, `long`, `second` or `quarter`, then degrees and a factor (above 1 closer) from the framing of the whole model, then `pan = [right, down]`, the points the model is moved in the view as a drag moves it (to clear a window over the view) |
| `lamp` | `{ azimuth, elevation, ambient, rim, edge }`, as the Camera window sets them, for the shot's ground |
| `select` | a nucleotide index, or `"front"`: a paired one near the view's middle |
| `window` | `view_options`, `camera`, `about`, `settings`, or `quit` (the unsaved-runs dialog) |
| `reference` | a structure, density map or run file to compare with |
| `map_relax` | `true` or `{ resolution, hand, weight_scale, noise, check }`: Relax into map with the reference map, the form set so (unset keys keep the form's); a map run on screen has its source relaxed |
| `map_export` | a folder: the map run on screen's fitted `.dat` and PDB, as `<design>_run<n>.fitted.dat` and `.pdb` |
| `overlay` | draw the reference over the model (default on, off for a run) |
| `edit` | start an editing session (step `edit`) |
| `apply` | an edit at the selection: `slide+`, `slide-`, `+1bp`, `-1bp`, `+1nt`, `-1nt` |
| `compare_runs` | Inspect > Runs: compare the run on screen to the session's other run |
| `blocks` | Build > From runs: the run on screen as a block, this many times |
| `scroll` | points to scroll the side panel down (past its end stops at its end) |
| `thermal` | the thermal motion on |
| `handle` | `hover` or `pin`: the loop whose two handles stand farthest apart |
| `open` | a file opened as Open opens it: a structure opens the import dialog and imports at once into the default folder |
| `wait_s` | seconds to wait once settled, before the picture |
| `timeout_s` | seconds the state may take to settle before the shot gives up (900) |

`rnatwine-app/capture/si.toml` (the supplementary figure) and `manual.toml` (the user
manual's figures, light and dark, each shot named for the manual site's figure slot with its
caption) are the scripts in use.
`cargo run --release -p rnatwine-app --example capture_shots -- <script> <out> [--only a,b]
[--no-pictures]` drives the same runner through the CPU harness: every state is reached and
checked as in the app, and the pictures are the raster's, which say nothing about the GPU's.

### Render mode

`RNAtwine --render <script.toml> <out dir> [--only a,b] [--cpu]` (from the bundle,
`bin/RNAtwine.app/Contents/MacOS/RNAtwine --render ...`) draws the 3D view alone, for figures
and web pages: no rail, panels, loop handles, loop labels or caption over it
(`app/render_mode.rs`). No window is opened. The app runs headless, as the CPU harness runs it
(`app/shots.rs`), and capture mode's runner puts each image's state on it: the same changes in
the same order, the same wait until nothing is computing, and the same checks, each miss logged
as a problem. The view is then drawn by `image_export::draw`, the function Export image draws
with: the same drawing, colors, lighting and camera, through the same wgpu pipelines, drawn
`supersample` times finer and filtered down in linear light.

**GPU and CPU.** The GPU device is made without a surface (`offscreen::Headless`: a
high-performance adapter of the primary backends, Metal on a Mac, asked for with no compatible
surface), so the GPU path needs no window, no display and no focus. With no adapter (a
headless server, a sandbox, CI) or with `--cpu`, the CPU rasteriser (`raster.rs`) draws
instead: spheres and tubes as the view draws them, but the twine as plain tubes (the rope's
plies and fibres are the GPU's shader) and edges averaged in gamma rather than linear light.
Its pictures are previews of the GPU's. The log's first line and the manifest's `renderer`
say which drew and why; each image records `gpu` or `cpu`, and an image the GPU failed to
draw is drawn on the CPU with that failure as a problem.

Each image is `<out>/<name>.png` (RGBA, tagged sRGB). `manifest.json` records the script, the
renderer and, per image, its name, file, pixels, design, run, setup, relax, view, geometry,
colour, theme, camera with its `fit`, background, reference, renderer, supersampling, the loop
handles painted, the run on screen (`run`: its number, energy, termination, hard clashes,
loops formed, and the app's status line), seconds, and its problems. The numbers are the
app's: a design is relaxed under the adopted flags and any setup's changes, as Relax relaxes
it, and a run file is opened as Open opens one, restored under the flags it recorded and
scored by this version's model. A run saved by an earlier version can therefore score
another energy; the status line then gives both (`E scored ... under this version (saved
...)`). `render.log` records what was done, each run's
four numbers, each comparison and each image's size and drawer. The exit status is 0 when every
image was drawn as asked, 1 when one had a problem (the rest are still drawn), and 2 on an
error before any drawing, such as an invalid script. `--only` keeps the images named; a name
without its theme keeps both. As in a capture, an image naming the same `design`, `setup`,
`run` and `relax` as the one before keeps its session, so a light and dark pair relaxes once,
and the preferences are read but not written.

The script is TOML (`app/render_mode/script.rs`), read strictly with the capture script's
readers: an unknown key or a value out of range is an error naming the image. `library` and
`[paths]` are as in a capture script. Each `[[image]]` takes:

| Key | Value |
|---|---|
| `name` | the file name without `.png`; letters, digits, `-`, `_`, `.`; unique |
| `theme` | `light` or `dark` (default `dark`): the model's colors and lighting are the theme's, as on screen |
| `themes` | a list of themes: one image each, named `<name>-<theme>` |
| `design` | a library design by name, or the path of a `.dat` |
| `setup` | one of the design's saved setups, by name |
| `run` | a run file (`.rtrun`) to open |
| `relax` | relax as set up before the picture |
| `view` | `coarse` (default), `twine` (rope), `tube` (plain tubes) or `atom` |
| `geometry` | `relaxed` (default) or `drawn`, the Drawn / Relaxed switch |
| `colour` | `plain`, `displacement` (default), `flexibility`, `strand`, `reference`, `strain`, `bend`, `kl_role` |
| `camera` | `{ preset, yaw, pitch, roll, zoom, pan, fit }`: a capture's camera, then the framing. `fit` (on by default) moves the camera, its turn kept, until everything drawn (the model, the drawn overlay, the reference) fills the image but for a margin at each side of `0.05` of the side; a number from 0 to 0.45 sets the margin and `false` keeps the app's framing (the bounding sphere in the shorter side). `zoom` is then a factor from that framing, and `pan = [right, down]` moves the model by points of the image, at 2 pixels a point |
| `lamp` | `{ azimuth, elevation, ambient, rim, edge }`, as the Camera window sets them, for the image's theme |
| `show` | View options' toggles, a table of `loop_labels`, `base_pairs`, `loop_bonds`, `bkl_bonds`, `crossovers`, `clashes`, `drawn_model` and `dim_rest`, each true or false. `loop_labels` is off unless given; on, the loop handles are painted over the image as the view paints them, at 2 pixels a point, on the CPU. The rest start as the app does: on, but `drawn_model`, which the coarse view draws and the twine view does not |
| `background` | `transparent` (alpha 0 off the model, partly covered at its edges), `theme` (default: the view's ground) or `#rrggbb` |
| `size` | `[width, height]` in pixels, 16 to 8192 a side (default `[1600, 1000]`), or a width alone, the height following the framed model's shape (between a quarter and four times the width) |
| `supersample` | samples along each side of a pixel, 1 to 4 (default 2); on the GPU, cut to keep within the largest texture |
| `reference` | a structure, density map or run file to compare with: drawn over the model as Compare draws it (a structure's chains as thin rods, a map's surface as small dots), and the distances for `colour = "reference"` |
| `overlay` | draw the reference over the model (default on) |
| `timeout_s` | seconds the state may take to settle before the image gives up (900) |

One image from flags:

```text
RNAtwine --render-one <design.dat | run.rtrun | library design> <out.png>
    [--library DIR] [--setup NAME] [--relax] [--view V] [--geometry G] [--colour C]
    [--theme T] [--size WxH | --size W] [--background B | --transparent] [--supersample N]
    [--camera k=v,...] [--lamp k=v,...] [--show k=v,...] [--reference FILE]
    [--overlay true|false] [--timeout S] [--cpu]
```

Each flag is the script key of its name (`--timeout` is `timeout_s`, `--transparent` is
`background = "transparent"`), read by the same reader, so a value the script would refuse is
refused here. `--camera`, `--lamp` and `--show` take their table's keys as `k=v` pairs:
`--camera yaw=30,pitch=-20,fit=0.08`. Relative paths are from the current folder. It writes
the image and its manifest, `<name>.json`, beside it, and logs to the terminal. For example,
`RNAtwine --render-one tile.rtrun tile.png --view twine --colour plain --theme light --size
2400x1600 --transparent`.

On the GPU an image takes about a second once its state is on the app; opening a run file, a
relax or a comparison takes what it takes in the app. On the CPU a 2400-pixel image of a large
assembly takes tens of seconds.

### The Build step

**Start screen.** For a freshly loaded design the tab first asks what is being built, one
card for each kind with what it relaxes: **The tile alone**, **Dimer, ring or chain**,
**Tube or sheet**, or **From runs**. Below the choices it
lists the design's saved setups, each loadable in one click. This screen is the one place
the setup is chosen: its panel is headed by its name ("The tile alone", "Dimer, ring or
chain", "Tube or sheet", "From runs") and **‹ Setups** returns here.

**Saved setups** (`rnatwine_run::setups`). A setup is an ordinary run config, written to
`<design>.setups/<name>.toml` beside the design: the flags that differ from adopted, the
`[assembly]` block and the `[loops]` roles. A setup saved in the app therefore runs as
`rnatwine relax <design> --config <that file>`, and a config written by hand into that folder
appears in the app's list. The row above each setup panel loads one or saves the current
setup by name. Tile / copies, Tube / sheet and From runs setups can be saved. A dendrimer run is
outside the config format, so it has no saved setup.

**Tile / copies.** The kissing-loop role table lists every declared loop with its role
(close / open / join, [assembly.md](assembly.md#kissing-loop-roles)). Loops the drawing leaves
open come first, and the drawn-closed rest is collapsed, with a key filter. Each loop is one
short row (`ROW_H`, 28 points): its key, the role switch, an "isomer" toggle for the other
isomer, and, when the row has room, its drawn gap ("150 nm", in the warning color when drawn
open); a dot marks a role edited this session. The rest (the loop's ends, its gap and what
each role does) is in the key's tooltip. Over the table a summary counts the roles ("12 loops
· 9 close · 2 open · 1 join") and a **Set all** row sets every loop at once. Clicking a
key finds the loop in the view, a second click centers it, and clicking a loop in the view
finds its row. Roles can be saved
with the design (`<name>.loops.toml`) or reverted. Below the table are the half-declared
sites, the copy count (1 is the tile alone), ring or chain, which site each joined site pairs
with on the next copy (`assembly_ui::Layout::partners`), and config load/save. The generated
join list is a convenience over `[[assembly.join]]`. `assembly_ui::infer` recovers the
controls from a file when it can and says so when it cannot, so a branching topology stays
loadable as a file.

**Tube / sheet.** This panel edits `[assembly.lattice]`: up and down sites, rows, length,
closed or open, seam, face, inflation and start template (staged / folded / drawn). **Export
start structure...** writes the lattice start without relaxing it.

**From runs** (`app/blocks_card.rs`). Relaxed runs as blocks of one larger assembly, as a
config's `[[assembly.block]]` and `[[assembly.block_join]]` give it
([assembly.md](assembly.md#assemblies-of-relaxed-runs-blocks)). **Blocks** lists each run with
its block numbers, its copies, its four numbers and how many blocks it stands for. A run is
added from this session's runs (its captured run file, under Runs above) or with **Add run
file...** (`.rtrun`). **Joins between blocks** has one row per interface: the `a` end (block,
then copy and site) gives the forward half of its loop and the `b` end the reverse half. Each
end offers its block's open sites, the design's keys on the run's copies whose half no join
inside the run takes, less the halves the other rows take (`blocks_card::open_sites`,
`BlocksCard::offered`). **both ways** is offered when the two ends name one site and adds the
mirror join, `b`'s forward half to `a`'s reverse half: two joins per interface, as a site that
pairs with itself joins. Changing a block's count or removing it drops the rows that name its
blocks and renumbers the later ones.

**Load block config...** reads a config of blocks with its flags and loop roles. When no block
is of the open design it opens block 0's design first. The Build step's other config loads and
the saved setups bring a config of blocks here too. **Save block config...** writes the engine's
syntax: the flags that differ from the adopted set, the blocks with run paths relative to the
config's folder, the block joins and the loop roles. A run of this session not yet written is
saved beside the config first and counts as saved. **Save setup** writes the same into
`<design>.setups/`.

**Place** runs `rnatwine_run::blocks::assemble_blocks` on a worker under the open design, the
flags and the loop roles, and builds the scene at the start (`loader::assembled_scene_at`). The
view draws it as `BLOCKS PLACED (n blocks, m copies), not yet relaxed`. The panel gives one line
(the worst block fit, the worst join, the start-overlap pairs) over `BlockStart::lines`: each
block's fit RMS, each block join's residual and the start overlap. A refusal is shown as the
engine words it. A placement is stale once the design, flags, roles, blocks or joins change.
**Relax** (`Relax n blocks, m copies`) runs `SolveHandle::spawn_assembled_from` from a current
placement, under the flags (junction-state search off) and roles the placement returned, and
places first when there is none. The status reads `relaxing n blocks, m copies from runs:
iteration k`. The result is an ordinary run: Runs, Export, Compare and Save take it, and its run
file records the flat assembly, which Open reads as copies. Length edits do not follow a
block assembly.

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

**Sliding a loop or motif.** A loop or motif between two helices slides along them: one pair
moves across it from one helix to the other (`EditableDesign::motif` and `slide_loop`,
`adjust::Editor::slide`). With any of its nucleotides selected, the card names the two helices
and their pairs, and two buttons move the pair either way.

- **A kissing loop**: a hairpin loop and the hairpin loop the pseudoknot table pairs it with,
  whether the structure line writes the pairs as brackets or as dots. The helices are the two
  hairpins' stems: **Slide +1 bp** (this loop's stem +1 bp, its partner's -1 bp) and
  **Slide -1 bp** (the reverse). In Edit, a
  click on a loop's handle selects the first nucleotide of the half it marks (of the first
  half, for a handle the halves share), so the card offers that loop's slide; the loop stays
  pinned.
- **A motif inside a helix**: an internal loop or bulge, an alpha kissing-loop bulge, a locked
  motif or any fixed group, pairs of its own included, with one helix outside it and one
  inside: **Slide +1 bp** (outer helix +1 bp, inner -1 bp) and **Slide -1 bp** (the
  reverse). The motif is the
  selected nucleotide's loop with every fixed group (a lock; nucleotides joined by steps and
  pairs that share a fixed reason), pair and loop it touches, so each of its nucleotides gives
  the same motif.

The pair moved is the one next to the shrinking helix's closing pair. It goes next to the
growing helix's closing pair, so the motif keeps its closing pairs and the helix its length.
It keeps its bases and its traps, each base on its strand line of the continuous helix: a line
runs toward the motif on one helix and away from it on the other. Across a nested motif the two
5' strands are one line. Across a kissing loop the two hairpins face each other, so one stem's
5' strand continues on the other's 3' strand, and the moved pair crosses strands. Sliding back
gives the design's files back byte for byte. The helix that shrinks keeps at least
`SLIDE_MIN_STEM_PAIRS` (2) pairs; the button that would go past that is grayed, with the reason
under it. A slide is one edit to undo, logged as the two length edits it is made of, so a saved
design replays through pyFuRNAce into its `.json`. A loop that joins copies slides in the tile,
and every copy with it. Nothing slides at a cap (a hairpin loop that kisses no other: one
helix), a junction of three or more helices, the exterior loop, a motif with a strand end in it,
or a hairpin loop whose partner is not a hairpin loop; the card says which. `rnatwine adjust
--edit NT:slide+` (or `slide-`) scripts a slide. The pyFuRNAce engine does not slide.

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
that has it in this order: the path in the Python field (under **Start editing** and in the
save section; kept in the preferences file), `RNATWINE_PYFURNACE_PYTHON`, an active conda
environment, `python3` and `python` on `PATH`, and the usual conda and Homebrew locations with
their environments. For a pyFuRNAce design, the Edit step says under **Start editing** and in
the save section whether the saved design gets its `.json`. Without pyFuRNAce it says so, the
saved design gets no `.json`, and everything else works as before. The found version is checked against the versions whose `.json` RNAtwine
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
the view. Until then the view's label says `EDITED` rather than relaxed. A relax started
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
The view's label says `QUICK RELAX, run #n`. When the edits are done, Relax in Build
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

**Files.** Edits go to a working copy in the app's cache folder,
`<caches>/adjust/<key>/<name>/` (`adjust::work_dir`), `key` a hash of the design's folder so two
designs of one name keep apart. The working copy is scratch, so it stays out of the design's
folder, which then holds only what the user saved. The design itself is never written. Every loop's role in force when editing begins is written beside it
(`<name>.loops.toml`, `adjust::pin_roles`), since a length edit keeps the loop keys but can
move a loop's halves apart in the drawing (the misfit goes into the loops): under the default
rule a loop drawn closed would then have no role and the relax would stop. A loop that had no
role to begin with holds the relax, and the tab asks for one (close, open or join), saved with
the design. Undo steps back one request at a time, the shape on screen with it. Save writes the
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

### Where the app keeps its files

The app writes its own files to the user's Library folder on macOS, and to the platform's
configuration and cache folders elsewhere (`prefs.rs`). It never writes inside its bundle,
because a signed bundle must stay as it was signed and one in /Applications may not be
writable. It never writes scratch into a folder the user did not choose.

| what | macOS | other platforms |
|---|---|---|
| preferences, `prefs.json`, and relax times, `timings.tsv` | `~/Library/Application Support/RNAtwine/` | `$XDG_CONFIG_HOME/rnatwine/` or `~/.config/rnatwine/`; `%APPDATA%\rnatwine\` on Windows |
| an installed app's design library | `~/Library/Application Support/RNAtwine/library/designs/` | (no app bundle) |
| the Edit step's working copies | `~/Library/Caches/RNAtwine/adjust/` | `$XDG_CACHE_HOME/rnatwine/` or `~/.cache/rnatwine/`; `%LOCALAPPDATA%\rnatwine\cache\` on Windows |
| short-lived scratch (the pyFuRNAce worker, a relaxed `.dat` for a blueprint) | the system temporary folder | the same |

`RNAtwine --paths` prints the folders this copy uses and the library it opens on.

**Preferences.** On macOS a preferences file in `~/.config/rnatwine/`, where other platforms
keep it, is copied to Application Support the first time the app runs (`prefs::migrate`), with
`timings.tsv`. This happens once: only while Application Support holds no preferences, and
never over a file already there. The old folder is left as it was, so an older build still
reads its own, and it can be deleted.

**The design library.** The app opens on the design library unless the user last opened
another folder. The library is chosen once at launch (`prefs::resolve_library`), in this order:

1. A repository's `library/designs/` (beside `library/figures.csv`) above the executable. A
   checkout's app, in `bin/RNAtwine.app` or `target/release/`, opens on the library it was
   built from, and nothing is copied.
2. For an app bundle that carries the library (`Contents/Resources/library/designs/`, put
   there by `scripts/bundle_macos.sh`), the user's copy in Application Support. The first
   launch fills it from the bundle (`prefs::seed_library`). A later bundle, whose version or
   list of designs differs, adds the designs the copy lacks. A design folder already there is
   never overwritten, so a design the user changed keeps the changes, with the setups and loop
   roles saved beside it. A design the user deleted stays deleted until a different bundle
   arrives. Each folder is copied under a temporary name and then renamed, so an interrupted
   copy never passes for a design. The file `.seeded-from-bundle` records the bundle that last
   filled the copy.
3. A repository's library above the working directory, for a binary built outside the
   checkout.
4. The user's copy in Application Support, when it exists.

The **Library** button returns to the folder chosen this way.

**Everything else** the app and the CLI write goes where the user asked: a save or export
dialog, a picked folder, a script's output folder, or a command's `--out`. A few outputs go
beside the design or the input by default, each the result of a user's action: saved setups
(`<design>.setups/`), loop roles (`<name>.loops.toml`), an Edit save (a new folder beside the
design's), a pyFuRNAce `.json` opened on its own (converted into a folder beside it), and an
import (its folder, shown first and changeable, as under One Open). The CLI's `import` writes
beside its input unless `--out` names another folder.

### Signing and notarizing

`scripts/bundle_macos.sh` signs ad hoc by default. That lets a bundle built on a Mac open on
that Mac, but Gatekeeper stops a copy downloaded from the internet. A downloaded app opens
without a warning only when it is signed with a Developer ID certificate and notarized by
Apple. Both need an Apple Developer Program membership. The setup below is done once per Mac,
and nothing secret goes into the repository.

1. Create the certificate: Xcode > Settings > Accounts, the team, Manage Certificates, `+`,
   Developer ID Application (or at developer.apple.com, Certificates). It is kept in the login
   keychain, and `security find-identity -v -p codesigning` lists it by its full name,
   `Developer ID Application: <name> (<team id>)`.
2. Make an app-specific password at account.apple.com (Sign-In and Security). notarytool signs
   in with it, never with the account's own password.
3. Store the credentials in the keychain under a profile name:

   ```sh
   xcrun notarytool store-credentials rnatwine-notary \
       --apple-id <Apple ID> --team-id <team id> --password <app-specific password>
   ```

   The script is given only the profile's name; the password stays in the keychain.

Then one command signs, notarizes and packs the app:

```sh
./scripts/bundle_macos.sh --sign "Developer ID Application: <name> (<team id>)" \
    --notarize rnatwine-notary --dmg
```

It signs each executable in the bundle and then the bundle, with the hardened runtime and a
secure timestamp, and the CLI the same way. It sends the app and the CLI to Apple in one zip
and waits for the verdict, staples the ticket to the app, and checks both with `spctl`. It then
makes the disk image, signs it, has it notarized, staples it and checks it. A bare executable
cannot carry a ticket, so Gatekeeper fetches the CLI's online the first time it runs. When
Apple refuses a submission, the script stops and prints the `xcrun notarytool log` command
that says why. `--dry-run` prints every one of these commands without running it.

The hardened runtime needs no entitlements here. The app loads no plug-ins and generates no
code at run time, and the Python it runs for pyFuRNAce is a separate process.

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
  for the minimization (`solve::pool`). The thread count stays within the thread budget
  (`pool::thread_budget`): the CPU cores chosen under Settings, else `RNATWINE_THREADS` when
  that is set, else half the machine's hardware threads, counting its own. Each term writes into
  its own zeroed buffer, and the buffers are added in the fixed serial term order. The
  summation order is therefore that of a serial evaluation, and the result is bit-identical.
  Every gradient is reduced serially: floating-point addition is not associative, and a
  reassociated sum would make a real regression indistinguishable from rounding.
- **Finding siblings.** `DesignFiles::discover` accepts any file of a design and locates
  the rest by stem. Both `<stem>_forces.txt` and `<stem>.txt` end in `.txt`, so a picked
  `.txt` is disambiguated by whether its stem ends in `_forces`. The error names every
  missing required file, beyond the first.
- **A pyFuRNAce `.json`.** Open... also opens a pyFuRNAce design's `.json`. It opens as its
  export when one (`<stem>.dat` and `<stem>.txt`) no older than the `.json` lies beside it,
  or in the folder named after it (`adjust::json_export`). Otherwise the user's pyFuRNAce,
  found as the Edit step finds it, draws it into that folder (`adjust::convert_json`: the
  `.dat`, `.top`, `.txt`, its `.json`, and `_forces.txt` where pyFuRNAce can), on a thread,
  in a second or two; the `.json` picked is never rewritten. Without pyFuRNAce the message
  says so, with each Python tried.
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

### Relaxing into a map (`maprelax.rs`; `rnatwine relax --map`; Compare's Relax into map)

`rnatwine relax <design> [--config ...] --map MAP` runs the relax as without it, prints its
report and writes its outputs, and then relaxes the result into the map: the run's final model
with the density term attached ([physics.md](physics.md#relaxing-into-a-map-solvedensityrs-rnatwine-runsrcmaprelaxrs)),
from the run's result. The app's Inspect > Compare does the same from the run on screen (Relax
into map, above). The options:

| option | what it does |
|---|---|
| `--map MAP` | the map, MRC / CCP4 (as `compare` reads it) |
| `--map-resolution A` | its resolution, when neither an EMDB header beside the map (`emd-N.xml`, `emd-N-v30.xml`) nor a header label gives it; the run says where it came from |
| `--map-weight-scale X` | multiplies the derived weight, only to show a result's dependence on it (default 1) |
| `--map-dat FILE` | the structure fitted, as an oxDNA `.dat` with its `.top` beside |
| `--map-pdb FILE` | the structure fitted, exported as an atomistic PDB (mmCIF for a `.cif` name) |
| `--map-frame FRAME` | the frame `--map-dat` and `--map-pdb` are written in: `map` (default) or `model` |
| `--map-check MAP` | a second map in the first's frame that the relax never reads, typically the other half map: the fit to it before and after, in the first map's placement |
| `--map-noise FROM` | the noise the weight is read from: `residual` (default), what the placed model leaves of the map within its reach (noise and model error), or `solvent`, every voxel beyond it (noise alone; a stronger weight, which pulled helix steps left-handed on every validation map) |
| `--map-hand HAND` | the map's hand: `auto` (default; the mirror image when it fits clearly better, as `compare` chooses), `as-read` or `mirror`. A map has one hand, so models compared in one map should take the same one, the hand its deposited model sits in when there is one |

`--save`, `--write-dat` and `--pdb` keep writing the run's own result (the model's minimum), so a
run file stays what it was. The structure fitted is written only by `--map-dat` and `--map-pdb`
(in the app, by Export's structures of the map run).

**The frame.** A fitted structure is useful on the map, so it is written in the map's frame by
default: the placement the report gives applied, so the PDB and the map opened together in
ChimeraX overlap with no fitting. A map whose hand is the mirror of the model's (`auto` choosing
the mirror, or `--map-hand mirror`) holds no right-handed model as read, and a mirror image of
the model would not be the model. The structure is then written in the frame of the map's
mirror image: the map reversed along x about the plane through the middle of its grid along x,
origin and step kept, which is the map ChimeraX's `volume flip #1 axis x` makes. Open the map,
run that command, and the PDB lies in the flipped map. The motion written is always proper.
The PDB's atoms are the model frame's export moved atom for atom (`session::export_pdb_moved`):
the exporter's placement passes read the frame they run in, so placing the moved sites would
build a slightly different structure. `--map-frame model` writes the model's own frame, as
before; its records then give the placement as a matrix and a translation. A PDB whose
coordinates do not fit its columns is translated and says so; write `.cif` then.

**The records.** The PDB carries `REMARK 250 MAP ...` records after its title, before the
parameter set's: the program and version (and the commit, when the build is given
`RNATWINE_COMMIT`, which `scripts/bundle_macos.sh` sets from the checkout), the map's file and
folder, the resolution and where it came from, the hand
and both hands' fits, the frame (for the mirror, the plane and the ChimeraX command), the
weight with the derived one, its noise and its scale, the contour (to the float the fit used)
and the multiple of the model's volume it encloses, the mean site distance from the contour
before and after (`compare`'s fit), as written, and of the PDB's C1' atoms, and the elastic
energy before and after. The `.dat`'s provenance sidecar takes the same lines. The report ends
with the frame and, for the PDB, the C1' atoms' mean distance from the contour and the share
inside it, measured in the map on the file written. That number can be checked without RNAtwine:
read the map (and flip it along x for the mirror), take the contour the records give and its
largest 6-connected piece, and measure the PDB's C1' atoms.

The report's `relax into map` block: the placement (the fit `compare` makes, its hand and whether
`--map-hand` set it, and the best fit in another orientation and of the other hand: near the kept
one, the registration or the hand is ambiguous), the solvent's noise and background,
the blur, the derived weight (with the noise it was read from) and the start's depth and curvature
in the term, the residual the placed model leaves within its reach and the weight a residual noise
would give, as a fraction of the solvent's; then the stage's result: elastic energy before and
after (the run's own energy, without the map) and the map term's change split into its map and
self-overlap parts; termination, iterations, solver; hard clashes and loops formed (the four
numbers of a result, here of the fitted structure); the stacked steps left-handed where the
build is right-handed (`handedness`, the run report's count, here of the fitted structure: a
helix step the map pulled through, the sign of a weight too strong for the map); `compare`'s map numbers before and after
(mean site distance from the contoured density, the share inside the contour, the share of the
density within 1 nm of the model) and the correlation of the map with the model's density over
the voxels within the model's reach; and the shape change (RMSD from the run's result after
superposition). Reading the map takes about 0.5 s; on 6HB-C (720 nt, EMD-13630, 308^3 voxels) the
whole run took 30 s and 0.54 GiB.

The CLI and the app share the steps (`maprelax::ready`, `relax_into_map`, `finish`,
`write_fitted`) and their lines, so the app's block is the command line's but for what set the
hand and where a typed resolution came from.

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
