# Run layer and application

The layer both front ends share - session and history, scene and camera conventions, the
editable-parameter specification, run files and design discovery - and the desktop viewer
built on it.

---

## `rnatwine-app/src/lib.rs`

### Crate map and UI invariants

Native desktop application for RNAtwine: load a design, solve, view in 3D, export PDB.

egui for the shell, wgpu for the molecular viewer. The headless pipeline (discovery,
load/solve/save/export, run files, scene reduction) lives in `rnatwine_run` and is
re-exported below. This crate holds the renderer and shell: `render` (pipelines,
instance buffers, depth/pick targets), `build_draw` (scene -> GPU instances),
`atomistic` (`AtomicStructure` -> GPU instances), `offscreen` (headless PNG/pick
readback), `raster` (shared draw-to-target path), `drawstate` (egui-wgpu paint
callback resources), `prefs` (remembered folder), `app` (the egui shell).

Nothing in this crate computes physics; all numbers come from `rnatwine-core`'s
`fold_plain` and `analysis::report::check`, plus one extra `energy_gradient_full`
at the relaxed geometry for the per-vertex strain map.

Invariants the UI must respect:
1. Never show `kl_formed` alone — it is a twist-register test, not a distance test;
   `scene::KlUnit::describe` always prints gap and twist error together.
2. Never pool distinct KL failure populations — `scene::Scene::kl_stats` reports
   per `scene::FailureMode`.
3. The per-vertex split is truss strain only, not total strain (object terms
   contribute nothing); `scene::Scene::strain_caveat` is the UI label.

---

## `rnatwine-run/src/atomistic.rs`

### Atomistic seam trait

The seam for the atomistic (ball-and-stick) representation.

Defines an `AtomSource` trait plus a concrete `AtomicStructure` type that
the renderer draws; an implementation supplies atoms without the renderer,
camera, picking or PNG path needing to change.

An implementor must supply **element**, **position in nm**, and a **residue
index** per atom, plus a bond list. The residue index must match the coarse
model's nucleotide numbering: it is what lets a click on an atom resolve to a
nucleotide, and what lets per-nucleotide strain colour the atomistic view. A
wrong residue mapping makes selection silently point at the wrong nucleotide.

### Default atomistic colouring rationale

From `pub const ATOM_COLOURING_DEFAULT: AtomColouring = AtomColouring::Residue;`.

How the full-atom view is coloured on first solve.

`AtomColouring::Residue` — the nucleotide ramp, which under the default
`ColourMode::Displacement` is the "shift from start" map — not CPK. Element
composition does not vary between RNA origami designs, so CPK draws every
fold in the same speckle and cannot distinguish helix, seam or pore neck at
full-atom scale; the displacement ramp localises where this run moved
relative to its built coordinates.

A named constant rather than a literal at the app's construction site so the
choice is testable without a GPU — `RnatwineApp` cannot be built in a test.
CPK remains selectable in the View tab.

### ball_radius_nm

From `pub fn ball_radius_nm(self) -> f32`.

Ball radius in nm for ball-and-stick. Not the van der Waals radius —
these are the reduced radii ball-and-stick conventionally uses, scaled so
bonds remain visible.

### BALL_SCALE_DEFAULT

From `pub const BALL_SCALE_DEFAULT: f32 = 1.0;`.

Default multiplier on `Element::ball_radius_nm`.

1.0 draws the reduced radii that method documents. Exposed as a named constant
because the app carries it as a live setting and a magic 1.0 at the call site
reads as "no scaling implemented" rather than "scaling defaults to identity".

### STICK_RADIUS_NM

From `pub const STICK_RADIUS_NM: f32 = 0.018;`.

Bond cylinder radius for ball-and-stick, nm.

Thinner than the smallest ball radius (hydrogen's 0.025) so a stick reads as a
bond between atoms rather than as a fused tube.

### pub pos: [f32; 3],

From `pub pos: [f32; 3],`.

Position, **nm** — the same unit as the coarse model, so the two
representations superimpose without a scale factor. A PDB file is in
Angstrom; the implementor converts.

### pub residue: u32,

From `pub residue: u32,`.

Index of the nucleotide this atom belongs to, in the coarse model's
numbering. See the module docs — this is what ties the two
representations together.

### residues_within

From `pub fn residues_within(&self, n_nt: usize) -> bool`.

Whether every atom's residue index is inside `n_nt`.

Worth checking before drawing: an out-of-range index means the atomistic
and coarse models disagree about the design, and per-residue colouring
would silently index the wrong nucleotide.

### atoms

From `fn atoms(&self) -> anyhow::Result<AtomicStructure>;`.

Produce the atomistic structure for a design, in nm.

#### Errors
Implementation-defined.

### assert_eq!(

From `assert_eq!(`.

The full-atom view defaults to the nucleotide ramp, not CPK.

`AtomColouring::Residue` takes its colours from the caller's
`residue_colours`, which `app.rs` fills from
`scene.colours(opts.colour_mode, cap)` — so with `ViewOptions`'
`colour_mode` defaulting to `Displacement`, the full-atom view shows the
shift-from-built map. CPK carries no fold information: RNA's element
composition is the same in every design.

---

## `rnatwine-run/src/camera.rs`

### Camera framing & axis-sign convention

Arcball camera, and the framing transform that makes a design's default view
reproducible.

#### Axis-sign convention

`rnatwine_core::analysis::report::principal_frame` projects onto principal
axes, but a singular vector's sign is arbitrary and not reproducible across
implementations. `canonical_frame` fixes it with a rule depending only on
the structure:

1. Each axis is oriented so the **5' terminus** (nucleotide 0) has a
   non-negative coordinate on it.
2. Flipping an axis an odd number of times mirrors the structure, which is
   physically wrong (RNA is chiral). So after step 1 the **third** axis is
   flipped again whenever the determinant is negative, restoring a
   right-handed frame.
3. A coordinate within `SIGN_DEADBAND` of zero cannot be used as a sign
   reference — the comparison would be decided by float noise. The rule
   falls through to the first nucleotide (scanning 5'->3') whose coordinate
   on that axis clears the band, and to `+1` if the whole design is
   degenerate on that axis.

### Canonical-frame centroid & atom overlay

From `pub centre: [f64; 3],`.

The centroid that was subtracted before projection, in the input frame, nm.

Kept with `axes` so the transform itself — not only its result on the
nucleotide cloud — can be applied to OTHER points in the input frame. The
atomistic view needs exactly that: PDB atoms arrive in the design's own
coordinates, and drawing them beside a canonically framed coarse structure
without this transform puts a correct-looking molecule in the wrong place.

### View-preset aspect ratios

From `pub fn framing_aspects(bounds: &Bounds) -> [(ViewPreset, f32); 3]`.

The aspect ratio of each preset's view, so the UI can show the user what
each button would give them.

Returns measurements rather than a recommendation: a fixed threshold for
"reframe this" cannot be made to fire on a slab-like bundle without also
firing on designs where the alternative view is worse, so the UI offers
all the presets and lets the user read the numbers.

### apply

From `pub fn apply(&self, p: [f64; 3]) -> [f64; 3]`.

Map a point from the input frame into this canonical frame.

The same map `canonical_frame` applied to the nucleotide cloud, exposed for
callers holding other points in the same input frame (atoms, in practice).

### canonical_frame

From `pub fn canonical_frame(pos: &Positions, reference: Option<&Positions>) -> CanonicalFrame`.

Project onto principal axes with a **reproducible** sign convention.

See the module docs for the rule. `reference` is passed through to
`principal_frame` unchanged — supplying the built geometry there is what
makes a built/relaxed overlay share one frame.

### if flips[0] * flips[1] * flips[2] < 0.0

From `if flips[0] * flips[1] * flips[2] < 0.0`.

An odd number of flips is a reflection, which mirrors the structure;
RNA handedness is physical. Flipping the third axis again always
restores det = +1.

### let refp = reference.unwrap_or(pos);

From `let refp = reference.unwrap_or(pos);`.

Recomputed the same way `principal_frame` does so the two cannot drift:
the centroid comes from the REFERENCE cloud when one was supplied, and
the axes are the right singular vectors of the centred reference, with
this frame's flips folded in.

### Camera

From `pub struct Camera`.

Turntable/arcball camera orbiting a target point.

The orientation is a quaternion rather than Euler angles: an Euler camera
gimbal-locks looking straight down a design's normal, which for a flat
origami is the single most useful view there is.

### depth_range

From `pub fn depth_range(&self, scene_radius: f32) -> (f32, f32)`.

Near and far planes chosen from the current distance and scene radius.

Both are derived rather than constant, since designs span a wide size
range and a fixed near plane either clips a large one or wastes depth
range on a small one. The near plane is kept at `distance/1000` at
worst, which keeps 24-bit depth precision comfortable.

### orbit

From `pub fn orbit(&mut self, dx: f32, dy: f32)`.

Orbit by a screen drag of `(dx, dy)` in **fractions of viewport height**.

Rotation happens about the camera's own right and up axes, not world
axes, which is what makes a drag feel attached to the object regardless
of the current orientation.

### pan

From `pub fn pan(&mut self, dx: f32, dy: f32)`.

Pan by a screen drag in fractions of viewport height.

Scaled by the world height visible at the target plane, so a drag moves
the structure by the distance under the cursor at any zoom level.

### view_preset

From `pub fn view_preset(&mut self, preset: ViewPreset)`.

Snap to a named view.

A preset rotates the camera and nothing else. The geometry, the
canonical frame and every reported number are untouched — this is a
framing affordance, not a change of model.

### ray

From `pub fn ray(&self, ndc_x: f32, ndc_y: f32, aspect: f32) -> (Vec3, Vec3)`.

A world-space ray through a viewport point given in **normalised device
coordinates** (`x`, `y` each in `-1..1`, `y` up).

Returns `(origin, unit direction)`. Used by CPU picking.

### ray_point_distance

From `pub fn ray_point_distance(origin: Vec3, dir: Vec3, p: Vec3) -> Option<(f32, f32)>`.

Distance from a point to a ray, and the parameter along the ray at the
closest approach. Returns `None` when the closest approach is behind the
origin — a nucleotide behind the camera must not be pickable.

### let p = ring(64, 8.0, 1.5);

From `let p = ring(64, 8.0, 1.5);`.

`principal_frame`'s sign is arbitrary; simulate the SVD resolving it
the other way by negating an input axis, and require the canonical
frame to come out the same up to the deadband.

### let rows = vec![

From `let rows = vec![`.

`principal_frame` centres the cloud, so a nucleotide projects to zero
on every axis exactly when it sits at the centroid. These coordinates
put nucleotide 0 on the centroid while leaving three well-separated
principal extents, so only the signs are in question. Orienting
toward nucleotide 0 here would be decided by float noise.

---

## `rnatwine-run/src/colour.rs`

### Module notes

Colour ramps and the palette.

A fixed cap, not a per-panel percentile, is used for any quantity compared
across panels: a per-panel cap renormalises every structure to its own
worst value, making two panels look alike however differently they
deformed. Strain and bend therefore use absolute caps; displacement uses a
rank ramp within one panel, with a flat-colour guard so a structure that
did not move is not painted as a spurious rainbow.

### srgb_hex

From `pub fn srgb_hex(hex: u32) -> Rgb`.

sRGB hex to linear RGB.

The surface is an sRGB format, so the shader must write linear values and
let the hardware encode them; passing the sRGB byte straight through
washes every colour out.

### BKL

From `pub const BKL: u32 = 0xa0_5c_d0;`.

Undeclared bulged kissing loop. Violet, distinct from the blue/red KL
pair and from the green crossover, because a bKL is a third kind of
thing: a pseudoknot helix the dict never declared.

### thermal

From `pub fn thermal(t: f32) -> Rgb`.

Four-stop blue - straw - orange - red ramp.

Separate from `diverging`: the middle of the range carries visible hue
instead of washing out to grey, and the endpoint is a vivid red rather
than the muted brick, so moderate bending stays visible.

### percentile_ranks

From `pub fn percentile_ranks(values: &[f32]) -> (Vec<f32>, f32)`.

Rank-normalise a slice to `0..1` by sort position, returning the ranks and
the observed spread.

Linear normalisation against the maximum wastes contrast when the
quantity has a high floor: the bulk crowds into a narrow band that reads
as one flat colour. Ranking spreads the same data uniformly by
construction.

When nothing moved, the ranking of near-identical values is pure float
noise and a percentile ramp would paint a spurious rainbow. Callers must
test the returned spread, not the maximum.

---

## `rnatwine-run/src/discover.rs`

### KL_TOL_NM

From `pub const KL_TOL_NM: f64 = 0.15;`.

Tolerance on a formed kissing-loop pair distance, nm.

Matches the `build_case` default; kept as a named constant here so the
dot-bracket branch and the closed-KL branch below cannot drift apart.

### TEMPLATE_MIN_BP

From `pub const TEMPLATE_MIN_BP: usize = 6;`.

Minimum base pairs for a dot-bracket helix to be a template candidate.
Must match the value `build_case` passes to `pk_helices_from_structure`,
or this module and the builder will classify designs differently.

### Blocked

From `Blocked`.

It will not build regardless of a reference, and this is why.

Always reported: an unreadable `.dat` or a pseudoknot pair indexing past
the configuration is a real defect that the user must see in the list. A
half-declared entry is not one of these — it is a kissing loop with no
partner, which builds unrestrained, so the row carries its count
(`n_unpaired_kl`, and `n_unpaired_partner_in_structure` for the ones the
dot-bracket does pair) instead of blocking the design.

### is_loadable

From `pub fn is_loadable(&self) -> bool`.

Whether a click will produce a structure rather than an error.

Only `Self::Blocked` is not loadable; a design with no closed loop of its
own still builds via the baked 3HT motif.

### pub has_placeholders: bool,

From `pub has_placeholders: bool,`.

Whether the recovered sequence carries `N`/`K` placeholders, meaning an
export draws a RANDOM pair-consistent sequence rather than a designed
one.

### can_be_a_reference

From `fn can_be_a_reference(&self) -> bool`.

Whether this design can supply a KL template to another.

Requires: it declares at least one kissing loop, it is not the design in
trouble, and it has a template of its own (not the baked default) —
otherwise borrowing from it would just deliver the default the borrower
already has.

### Incomplete

From `pub struct Incomplete`.

A `<stem>.*` group that is missing at least one member of the triple.

Always reported, never silently dropped, so a user who exported two of
three files is told which is absent.

### on_baked_default

From `pub fn on_baked_default(&self) -> Vec<&Design>`.

Designs with no closed loop of their own, which therefore resolve to the
baked 3HT motif.

Reporting, not gating: nothing about being in this list stops a design
folding.

### TRIPLE

From `const TRIPLE: [(&str, &str); 3] = [`.

The three members of a design triple, as suffix patterns.

`_forces.txt` must be tested before `.txt`, since both end in `.txt` and
testing the shorter suffix first would misname every forces file.

### scan

From `pub fn scan(root: impl AsRef<Path>) -> Scan`.

Scan a folder for designs: this directory, plus one level of
subdirectories.

One level, not a full walk, so a scan of the workspace root does not
recurse into `target/`, `renders/`, etc.

Never fails: a design that cannot be read becomes a
`Loadability::Blocked` row carrying the reason.

### loadability: Loadability::Ready(template),

From `loadability: Loadability::Ready(template),`.

Every design with a readable triple is Ready: a design with no closed
loop of its own carries `TemplateSource::Baked3ht` rather than an error.
`Blocked` is the only non-loadable state.

### cands.sort_by(|a, b| b.3.cmp(&a.3).then(a.2.cmp(&b.2)).then(

From `cands.sort_by(|a, b| b.3.cmp(&a.3).then(a.2.cmp(&b.2)).then(a.1.cmp(&b.1)));`.

Order only, not a ranking: closed declared KL before bracket-inferred
(a declared loop's register is authoritative), then smaller, then name,
for a listing stable across filesystems. The first entry carries no
endorsement.

### if skip_no_designs("the baked-default predicate")

From `if skip_no_designs("the baked-default predicate")`.

Designs are flagged by computing the predicate rather than by a
hard-coded name list: a design is flagged exactly when it has no
dE=1.0 entry and no closed pseudoknot helix in its dot-bracket
structure, and fails `build_case` with:

  no formed KL available for a template: this design has no dE=1.0
  entry and no closed pseudoknot helix in its dot-bracket structure

---

## `rnatwine-run/src/history.rs`

### Session history and A/B comparison

A bounded history of solves in this session, and the A/B between two of them.

Every completed solve is kept, labelled with its deviation from the adopted
path, and any two can be compared side by side.

Comparisons use `rnatwine_core::analysis::ab::AbRow`, which reports all
four metrics plus clash counts and per-KL gaps, with energy last since a low
energy with many clashes is not a good structure. This module adds the
**flags** each row was solved under and the **termination** pairing, since a
converged row and a capped row are not comparable results.

An entry stores two `Positions` (relaxed and built) plus a `RelaxationReport`
and a `Flags`; `CAPACITY` bounds total memory. The `RelaxationCase` is
deliberately **not** stored: it is large and derived, and cheap to rebuild.

The ring drops the OLDEST entry, never the current one, and the entry the
viewer is showing is pinned.

### Knob diffing for A/B

From `pub fn flag_diff(a: &Flags, b: &Flags) -> Vec<String>`.

Flag-level differences between two arms, as `name: a -> b`.

Goes through `knobs::get` so a field that is not an exposed knob cannot
appear in a diff the user has no way to have caused. The reference paths
are checked explicitly since they change the physics but are owned by the
Design tab, not the knob list.

### push

From `pub fn push(&mut self, mut e: Entry, pinned: Option<usize>) -> usize`.

Record a completed solve; returns its id.
`pinned` is the id the viewer is currently showing. It is never evicted:
dropping the structure on screen to make room would be worse than
refusing the new entry.

### let metrics = vec![

From `let metrics = vec![`.

Reading order matches `RelaxationReport::summary`: the four judgement
metrics first, then diagnostics, then energy. Termination sits at the
top because it qualifies everything under it.

### let kl: Vec<KlPair> = ra

From `let kl: Vec<KlPair> = ra`.

Loops are paired by KEY, not by index: `min_bp` can change which loops
are scored, and a positional pairing would then compare one loop's gap
against a different loop's.

### let energy_incomparable = flag_changes

From `let energy_incomparable = flag_changes`.

Any physics-flag difference changes the objective function, making the
energy delta uninterpretable — see `ENERGY_NOT_COMPARABLE`. `plain_maxiter`
is the one knob that cannot: it moves where the solver stops, not what it
is minimising.

### text

From `pub fn text(&self) -> String`.

The comparison as plain text, for the CLI and for a copy-out.

Emits both `AbRow::summary()` lines, then the paired table, then the
KL detail.

### let a = entry(

From `let a = entry(`.

A physics-flag change can flip the sign of the energy delta under a
common objective versus the raw value. A comparison that shows the
raw number unqualified would rank the arms backwards.

---

## `rnatwine-run/src/knobs.rs`

### Knob specification: scope and validation

The editable parameter specification, as data rather than as widget code.

`crate::params` describes the compile-time constants, which are not
controls. This module describes the knobs that are: every in-scope field of
`rnatwine_core::config::Flags` except `coax_chain` and the two reference
paths, with the widget kind it needs, the clamp range, and where its
standing value came from.

#### Where a flag is written down

A flag exists in three adjacent places in `rnatwine_core::config` and
nowhere else: its `Flags` field, its `Default` line, and its entry in the
`FLAGS` table. That entry carries the flag's name, its label, the term it
feeds, its hazard note, and a `get`/`set` function pair. Reading a
`[flags]` table, writing one, `knobs::get`, `knobs::set` and every widget in
the parameter panel all go through those two function pointers, so the four
things that used to be written per flag independently are now one thing.
Two consequences are structural rather than tested-for: a flag that parses
must also serialise, since both walk the same table, and a flag the panel
can edit must round-trip, since the panel writes through the reader's own
setter.

What a `Knob` adds on top is the panel's own business — which group the row
sits in, which widget, what clamp range, whether the value was measured or
is a code default, and whether changing it rebuilds the case.
`no_field_of_flags_is_missing_from_the_table` enumerates `Flags`'s fields
from its derived `Debug` and requires each to have a `FLAGS` entry, so a
field added to the struct and forgotten in the table is a test failure
rather than a flag that silently reloads at its default.
`every_table_entry_reads_and_writes_the_field_its_name_points_at` moves each
flag through its own `set` and requires exactly one field of the struct to
have changed, which is the named one.


#### One source of truth for validity

The GUI must not be able to construct a config the TOML reader would reject.
Clamps alone are not enough: a clamp is a second statement of what is legal,
and a second statement is a second thing to keep in agreement. So
`validate` round-trips the live flags through `Flags::to_toml_table` ->
`Flags::from_toml` — the real reader, the one a config file and a run file
go through — and returns the reader's own error text. Clamps exist only so a
drag cannot reach an absurd value in one gesture; the round trip decides.

#### What is deliberately not a knob

* **Every out-of-scope flag** (`config::OUT_OF_SCOPE_FLAGS`, 48 of them).
  Absent, not greyed out: the term is not implemented, and a config
  naming one is an error rather than a no-op.
* **`ExportOptions::kl_relax_ends`** — retracted; not exposed.
* **`ExportOptions::stack_axis_flip`** — a test hook for the
  coordinate-attribution test, not a modelling option.
* **`multistart` / `trials`** — removed; the supported route is one
  deterministic relax from the built geometry.
* **`reference_dat` / `reference_txt`.** These ARE in-scope `Flags` fields and
  they do change the physics, but they are paths, and the Design tab already
  owns them with a file picker that checks the sibling `.txt` exists and says
  which design is supplying the template. A second, free-text way to set them
  here would be a second way to get them wrong.

#### `k_rep` is exposed as capsule cylinder stiffness

`k_rep` is absent from `params::tuned_flags()`: as a label, "repulsion
strength" would promise something it does not do, because the point term
`k_rep` also feeds is not attached to `case.model`, and the only route by
which it reaches the solved energy is
`rnatwine_core::solve::capsule::CapsuleContact`'s cylinder stiffness. Under
that name it is a real and useful knob, exposed here as capsule cylinder
stiffness; `no_knob_calls_k_rep_a_repulsion_strength` pins the label.

### Template source knob: family order and defaults

From `pub const TEMPLATE_SOURCES: &[&str] = &["coarse", "deposited", "deposited+intra", "coarse+intra", "motif"];`.

The five KL template families, in the order the panel offers them.

`motif` is the default and the adopted setting; `coarse` is the legacy family.
Written as a combo rather than a text box so the reader's rejection of a
misspelt name is unreachable from the UI. `motif` and the two `deposited*`
entries carry the "no reference needed" property the Design tab reads.
Choosing any family but `motif` while `kl_weld_motif` or `kl_bkl_motif` is on
(their defaults) is a combination the reader refuses, so the panel shows the
reader's message — which names `kl_weld_motif = false` and/or `kl_bkl_motif =
false`, whichever is on — and disables solve until the flags agree. Nothing
follows silently.

### Run files: adopted-parameter export schema

From `pub fn to_config_toml(f: &Flags) -> String`.

Render a flag set as a standalone parameter file in `configs/adopted.toml`'s
own schema, so a set the user likes is reusable from the CLI and shareable.

Emits `[flags]` only. A `[run]` block would carry this machine's paths into a
file meant to be shared, and `[constants]` can only ever restate a compiled
value — the reader refuses a differing one, since Rust reads its constants at
the use site.

### Kind

From `pub enum Kind`.

The widget a knob needs, with its clamp range.

Ranges are ergonomics, not validity — see the module docs. They are chosen so
one drag cannot reach a value that is absurd for the quantity (a negative
stiffness, a capsule bigger than the design), not so that everything inside
them is sensible.

### str

From `EnumChoice(&'static [&'static str]),`.

A combo over a field that is a Rust ENUM rather than a `String`.

Separate from `Self::Choice` because the writer differs and the type
check has to stay mechanical: a `String` field takes a `Value::Text`
straight through `knobs::set`, while an enum field needs a parse, so a
name outside the offered set has to leave the standing choice in place
rather than be stored. These write through `set_template_source`, and
the invalid state is unrepresentable rather than merely rejected.

### departs_from_a_fit

From `pub fn departs_from_a_fit(&self) -> bool`.

Whether editing this means departing from a value someone measured or
fitted, as opposed to a code default nobody has tuned.

The panel marks these: a user turning a measured constant should be able
to see that is what they are doing.

### knobs

From `pub fn knobs() -> Vec<Knob>`.

Every editable knob, in panel order.

This is **39 of `Flags`'s 41 fields** — all of them but `reference_dat` and
`reference_txt`, which the Design tab owns. `every_in_scope_flag_is_either_a_knob_or_named_as_not_one`
asserts the accounting, so a field added to `Flags` cannot quietly go
unexposed.

### template_source

From `pub fn template_source(f: &Flags) -> &'static str`.

Mutable access to the template-family choice.

The field is a `TemplateChoice`, not a `String`; the combo writes through
`set_template_source` instead of binding directly.

### set_template_source

From `pub fn set_template_source(f: &mut Flags, name: &str) -> bool`.

Set the template family from a combo selection.

Ignores an unrecognised name and leaves the previous value in place, since the
combo only offers `TEMPLATE_SOURCES`. Returns whether it changed.

### non_finite

From `pub fn non_finite(f: &Flags) -> Vec<String>`.

Every non-finite scalar in a flag set, named.

Checked before serialisation: TOML can carry `nan`/`inf`, and `Flags::from_toml`
type-checks rather than range-checks, so a NaN would otherwise round-trip cleanly
and poison every energy in the run with no error anywhere.

### validate

From `pub fn validate(f: &Flags) -> std::result::Result<(), String>`.

Round-trips a flag set through the validated config path (`to_toml_table` ->
`from_toml` -> compare) to check whether the live state is a config the reader
would accept.

#### Errors

The reader's message for an unknown, out-of-scope or wrongly-typed key; a
non-finite-value report; or a mismatch report if a field failed to survive
the round trip.

### arm_label

From `pub fn arm_label(f: &Flags) -> String`.

A short label naming this parameter set, for an A/B row or a run history
entry.

`"adopted"` when nothing has moved, otherwise the deviations.

### provenance_lines

From `pub fn provenance_lines(f: &Flags) -> Vec<String>`.

The provenance block an exported artefact carries.

A PDB or relaxed `.dat` written from edited parameters must carry these
lines, or it can be mistaken later for an adopted-path result.

### let c: Vec<&str> = knobs()

From `let c: Vec<&str> = knobs()`.

Both reach `build_case` — `min_bp` through `CaseOptions::min_kl_bp` and
`kl_template_source` through `CaseOptions::kl_template_source` — so an
A/B across either is two topologies rather than one under two parameter
sets. Every other knob touches only the solve.

---

## `rnatwine-run/src/lib.rs`

### Headless crate boundaries and KL display invariants

Headless RNAtwine pipeline: discover designs, load, solve, save, export.

Shared by the GUI (`rnatwine-app`) and the CLI (`rnatwine-cli`). This crate
must not name `eframe`, `wgpu`, `egui` or `rfd`: `rnatwine-cli` builds with no
GTK, X11/Wayland or Vulkan loader. Checked by `cargo tree -p rnatwine-cli` in
CI and by `scripts/check-headless.sh` locally.

`math`, `camera`, `colour` and `scene` are here rather than in `rnatwine-app`
because they compute geometry rather than pixels, and `session` and
`loader` need them.

Nothing in this crate computes physics: every number reported comes from
`rnatwine-core`, plus one `energy_gradient_full` at the relaxed geometry for
the per-vertex strain map.

#### Three rules this crate is required to respect

1. **Never show `kl_formed` alone.** It is a 5-degree twist-register test, not
   a distance test; `scene::KlUnit::describe` always prints gap and twist.
2. **Never pool distinct KL failure populations** — `scene::FailureMode`.
3. **The per-vertex split is not a partition of the energy.** Object terms
   contribute nothing to it, so it is truss strain, not total strain; the UI
   label is `scene::Scene::strain_caveat`.

---

## `rnatwine-run/src/loader.rs`

### registry

From `pub fn registry() -> Option<&'static Registry>`.

The design registry this process is running against, or `None`.

Re-exported so a caller that already depends on this crate does not also
have to name `rnatwine_core::registry`.

### load_and_solve

From `pub fn load_and_solve(name: &str) -> Result<Loaded>`.

Build, fold and assess a design by name.

#### Errors
Propagates from `build_case`, the assembly and the relaxation.

### load_and_solve_paths

From `pub fn load_and_solve_paths(`.

As `load_and_solve`, with explicit paths.

#### Errors
Propagates from the pipeline.

### load_built_only

From `pub fn load_built_only(name: &str) -> Result<Loaded>`.

Build a design and return the scene at the BUILT geometry, without folding.

Used by the app to show something immediately after a file is opened, and by
the benchmark, which measures rendering rather than solving.

#### Errors
Propagates from `build_case` and the assembly.

### let pos = case.pos_built.clone();

From `let pos = case.pos_built.clone();`.

A synthetic "relax result" at the built geometry: zero iterations, the
built energy. RMSD comes out 0 and every metric describes the built
structure.

---

## `rnatwine-run/src/math.rs`

### Renderer math conventions

The small amount of `f32` linear algebra the renderer needs.

Hand-rolled for the same reason `rnatwine-core` has `linalg.rs` rather than
`nalgebra`: this is four operations (perspective, look-at, quaternion
rotation, matrix multiply) against a framework's worth of transitive
dependencies. Every function here is unit-tested against a property that
would catch a transposition or a sign error, because a silently transposed
matrix produces a picture that is merely *wrong* rather than blank.

#### Conventions, stated once

* **Right-handed** world and view space, camera looking down **-Z** in view
  space. This is the OpenGL/glam convention and the one `look_at` implements.
* **Clip depth 0..1**, not -1..1. wgpu (like Metal, D3D and Vulkan) uses a
  `0..1` depth range; a GL-style perspective matrix mapping to `-1..1` puts
  half the scene behind the near plane and clips it away. `perspective`
  maps to `0..1`.
* **Column-vector convention**: `m * v` transforms `v`. Matrices are stored
  **column-major** in `Mat4::cols` so the byte layout can be handed to WGSL
  `mat4x4<f32>` directly with no transpose at upload.

### Mat4

From `pub struct Mat4`.

A 4x4 matrix, stored **column-major**: `cols[c][r]`.

That storage order is chosen so `bytemuck::cast_slice` of a `Mat4` is
directly a WGSL `mat4x4<f32>` — WGSL matrices are column-major too, so an
upload needs no transpose and there is no place for one to be forgotten.

### project_point

From `pub fn project_point(&self, p: Vec3) -> Option<[f32; 3]>`.

Transform a point (implicit `w = 1`), returning the perspective divide.

Returns `None` when `w <= 0`, i.e. the point is at or behind the eye —
dividing there produces a finite but meaningless screen position, which
is exactly the bug that puts a picked nucleotide behind the camera.

### let alt = if f[0].abs() < 0.9

From `let alt = if f[0].abs() < 0.9`.

`up` is parallel to the view direction. Pick any perpendicular
rather than emitting NaNs — an arcball can be driven exactly to
the pole, and a NaN view matrix blanks the whole frame silently.

---

## `rnatwine-run/src/params.rs`

### Parameter panel scope

What the parameter panel shows, as data rather than as widget code.

Kept headless so the claims each constant carries — measured, fitted
against an untraced target, or not a repulsion knob — are unit-tested
against `rnatwine_core::units` rather than typed into a `ui.label`.

#### What is deliberately absent

* **Every out-of-scope flag.** `rnatwine_core::config::OUT_OF_SCOPE_FLAGS`
  lists the terms that are not implemented. A config naming one is an
  error, not a no-op, and the panel must not offer what the config layer
  refuses.
* **`ExportOptions::kl_relax_ends`** — not offered as a control.
* **`ExportOptions::stack_axis_flip`** — a test hook for the
  coordinate-attribution test, not a modelling option.
* **Perturbed starts / multistart.** Not offered; the run performs one
  deterministic relax from the built geometry.

### Provenance

From `pub enum Provenance`.

How much a constant's value can be trusted, and why.

The compiled constants this module describes are measured or
definitional, but the editable knobs in `crate::knobs` are mostly
neither: they are signature defaults nobody has tuned, or values
`configs/adopted.toml` pins. This enum keeps those distinct from
genuinely measured or fitted values.

### warns

From `pub fn warns(self) -> bool`.

Whether the panel should mark this constant for the user's attention.

On an editable control, moving a measured value means departing from
a number somebody fitted, and the panel must make that visible.

### constants

From `pub fn constants() -> Vec<Row>`.

The tuned constants, with their provenance.

These are compile-time constants, not controls: Rust reads them at the
use site, so a runtime edit could not take effect, and
`Config::check_constants` refuses a config that asks for a different
value rather than accepting it as a silent no-op. The panel shows them
so a user can see what the run is using.

### tuned_flags

From `pub fn tuned_flags() -> Vec<Row>`.

The adopted-config flags the panel exposes as editable, with their note.

A flag not in this list is either out of scope (and refused by the config
layer) or not a modelling choice.

---

## `rnatwine-run/src/pdb_source.rs`

### BondTable

From `pub struct BondTable;`.

Intra-residue covalent bonds by atom name.

Names are given in `'` (prime) notation; lookup normalises, so a residue
carrying the library's `*` notation resolves identically.

### element_of

From `pub fn element_of(name: &str) -> Element`.

Element from a PDB atom name, by its leading element symbol.

The library's names are all single-element-prefixed (`P`, `O1P`, `C5*`,
`N7`), so the first alphabetic character is the element. This is the standard
fallback when the element column is absent, and the writer's own element
field is derived the same way.

### pub n_backbone_gaps: usize,

From `pub n_backbone_gaps: usize,`.

Consecutive placed residues whose O3'-P step exceeded
`INTER_RESIDUE_MAX_ANG` and were therefore left unbonded.

Not the same as the export's backbone-defect count, which uses the
tighter 1.60 +- 0.15 A band; this counts only breaks wide enough that no
bond is drawn.

### build_atomistic

From `pub fn build_atomistic(`.

Build the ball-and-stick structure for a design at given coordinates.

`pos_ang` is in **Angstrom**, as `rnatwine-pdb` expects — the same array
`export_pdb` takes, so the viewer and the exported file describe the same
atoms.

#### Errors

Propagates the exporter, including its `Inconsistent` refusal when `pos_ang`
does not match the topology.

### n_gaps += 1;

From `n_gaps += 1;`.

Only count a gap between nucleotides adjacent in the
design's numbering; a jump in the key is a strand
boundary or unplaced nucleotide, not a torn bond.

### PdbAtomSource

From `pub struct PdbAtomSource`.

An `AtomSource` over an already-built structure.

The trait is what `atomistic` asked for; the work happens in
`build_atomistic`, because a `&self`-taking trait method that ran a full
export on every call would re-export on every frame.

---

## `rnatwine-run/src/provenance.rs`

### Provenance stamps on run output files

Stamping an exported artefact with the parameters it was produced under.

A PDB or a relaxed `.dat` written from edited flags that looks like an
adopted-path result will be read months later as if it came from the standing
configuration. Both stamps carry the same text, from
`crate::knobs::provenance_lines`, so a PDB and a `.dat` from one run cannot
disagree about what that run was.

#### The `.dat` stamp goes on the `E` line, and nowhere else

An oxDNA `.dat` has **no comment syntax**: readers take the three-line header
positionally and `float` every token of the body, so a line added anywhere in
the body or the header shifts the body or fails to parse. Line index 2 — the
`E` line — is read by no reader of the format, so the
stamp is appended there. That constrains it to **one line**, which is why
`dat_stamp` flattens the deviation list; the PDB has real `REMARK` records
and gets the full block.

**oxView and the oxDNA C++ binary are not tested against the stamp.** The
header line is a place they may read more strictly than either reader here.

### pdb_remarks

From `pub fn pdb_remarks(f: &Flags) -> Vec<String>`.

PDB `REMARK` records naming the run's parameter set.

Emitted as `REMARK 250`. Every line is truncated to the 80-column PDB record
width; a reader that parses columns will mis-split a longer one.

### dat_stamp

From `pub fn dat_stamp(f: &Flags) -> String`.

The single line appended to a `.dat`'s `E =` header line.

Deviations are joined with semicolons rather than dropped, so a non-adopted
stamp always says how the run deviated, not just that it did.

### stamp_dat

From `pub fn stamp_dat(text: &str, f: &Flags) -> String`.

Append the stamp to a rendered `.dat`'s `E =` line.

Takes rendered text rather than a path so it is testable without the
filesystem and leaves the `.dat` writer untouched.

A text with fewer than three lines is returned unchanged.

### stamp_pdb

From `pub fn stamp_pdb(text: &str, f: &Flags) -> String`.

Insert `REMARK` records into a rendered PDB, directly after the `TITLE`.

Post-processes the writer's output rather than changing
`rnatwine_pdb::write::render_pdb`, whose output is asserted byte-identical
against Python's.

A text with no `TITLE` gets the remarks at the top, which is still legal —
`REMARK` has no required predecessor.

---

## `rnatwine-run/src/runfile.rs`

### Run file format

A solved run on disk.

#### Format: a TOML header and a binary coordinate block, in one file

```text
RNATWINE-RUN 1\n
<header length in bytes, decimal>\n
<header: TOML>
<3 * n_nt little-endian f64: relaxed positions, nm>
<3 * n_nt little-endian f64: built positions, nm>
```

Coordinates are raw IEEE-754 bytes, not decimal text: a decimal round trip
can shift a coordinate by 1 ulp, which propagates through `acos` near 1.0
to ~sqrt(eps) in a twist angle. `RunFile::load` asserts an exact
round trip.

The header is TOML because the config block inside it is
`rnatwine_core::config::Flags`'s own schema, reloaded through
`rnatwine_core::config::Flags::to_toml_table`.

#### What is NOT stored

The `RelaxationCase` — the elastic model, the edges, the KL templates.
The run file stores the design's **paths** and the coordinates; loading
rebuilds the case from the design files and re-attaches the stored
positions, so the case is always current and only the coordinates are
historical.

The stored report is a record of what the solve found, not a
recomputation. `RunFile::load` does not re-score; a caller that wants
metrics recomputed against the rebuilt case calls `check` itself.

### Summary

From `pub struct Summary`.

The metrics a run carries, as saved.

All four report metrics plus the termination label are stored, never
energy alone.

### save

From `pub fn save(&self, path: impl AsRef<Path>) -> Result<()>`.

Write to `path`.

#### Errors
Filesystem failures, and a coordinate-count disagreement between the two
position arrays.

### load

From `pub fn load(path: impl AsRef<Path>) -> Result<Self>`.

Read from `path`.

#### Errors
Filesystem failures, an unrecognised magic or version, a truncated
coordinate block, or a header that does not parse against the real config
schema.

### (None, None) => None,

From `(None, None) => None,`.

A half-present reference pair is refused rather than dropped: a
design solved with a borrowed KL template and reloaded without one
gets a different template and therefore different physics.

### let r = sample();

From `let r = sample();`.

The whole reason the block is binary: a decimal round trip "accurate to
1e-15" would make a reloaded run report slightly different metrics from
the solve that produced it.

### let r = sample(); (2)

From `let r = sample();`.

A design that borrowed a KL template and reloads without one gets a
different template and therefore different physics — silently. So a
header naming one half of the pair must be refused, not half-honoured.

The header is manipulated as a `toml::Table` rather than by patching
the written file: the file is part text and part raw f64 bytes, so a
string edit on it is not a well-defined operation.

### let r = sample(); (3)

From `let r = sample();`.

The run file reloads config through the real validated reader, so a
header carrying an out-of-scope flag must fail exactly as a config
file would.

---

## `rnatwine-run/src/scene.rs`

### Canonical frame carried with scene

From `pub frame: crate::camera::CanonicalFrame,`.

The canonical frame the coarse coordinates were mapped into.

Carried so other points in the design's own coordinates (e.g. PDB atoms)
can be brought into the same frame: `Self::pos` is principal-axis
projected, so drawing untransformed coordinates alongside it puts a
correct-looking molecule in the wrong place. The offset is not
proportional to structure size, so a small design looking roughly right
is not evidence the transform was applied.

### Shift-from-built colour ramp (percentile rank)

From `pub fn displacement_caveat(&self) -> String`.

What the shift-from-built ramp encodes, with its units and its cap.

The underlying quantity is |pos_relaxed - pos_built| per nucleotide in
nm, but the colour is its **percentile rank**, not the distance — this
makes it readable across designs whose absolute shifts differ by orders
of magnitude, but means two nucleotides a hue apart have not
necessarily moved by proportionally different amounts.

A different quantity from `Self::strain_caveat` (truss strain); neither
caption is reusable for the other mode.

Below `colour::FLAT_SPREAD_EPS` of spread the ramp is deliberately flat
rather than amplifying round-off into a false pattern.

### FailureMode

From `pub enum FailureMode`.

How a kissing loop failed to form, when it did.

A loop with a small twist error is in contact and merely mis-registered; a
loop with a large twist error had to travel across the structure. Averaging
the two produces a number that describes neither.

### TRAVELLED_TWIST_DEG

From `pub const TRAVELLED_TWIST_DEG: f64 = 45.0;`.

Twist error above which a failure is classed as `FailureMode::Travelled`.

This is a reporting split, not a physics threshold: `formed` remains
`report::check`'s 5-degree test, untouched.

### BEND_W

From `pub const BEND_W: usize = 3;`.

Window half-width for the curvature map, in nucleotides.

Below `W = 3` the map comes out blank: the model moves whole base-pair
steps and adjacent-triple angles are preserved almost exactly, so a
narrower window registers almost no change.

### pub n_clashes: usize,

From `pub n_clashes: usize,`.

**Hard** clashes, under `CLASH_HARD_NM` = 0.45 nm; this is
`report.n_clashes_045`, not `clash_pairs.len()`.

`clash_pairs.len()` counts every contact within the wider
`CLASH_CUTOFF_NM` = 0.60 nm reporting cutoff, and conflating the two
overstates the problem: a structure can have contacts under 0.60 nm and
zero under 0.45 nm.

### build_scene

From `pub fn build_scene(`.

Build a scene from a solved case.

`energy_total` and `per_vertex` must come from one `energy_gradient_full`
call at the relaxed geometry, so the strain map and its energy caption
agree.

### let detail_by_key: HashMap<&str, &KlDetail> =

From `let detail_by_key: HashMap<&str, &KlDetail> =`.

Connectivity comes from the case's KL list, never from geometry. Openness
comes from the geometry-derived open-loop list (max rung gap); `dE` is not
consulted, since `dE == 0.0` occurs for genuine formed loops.

### let kind = match cls

From `let kind = match cls`.

Cross-diagonals provide torsional rigidity but are not physical bonds;
drawing them would turn every duplex into an opaque ladder. They are
omitted here and reported in the stats panel instead.

### let aligned = rnatwine_core::analysis::report::kabsch_align(

From `let aligned = rnatwine_core::analysis::report::kabsch_align(pos_relaxed, &case.pos_built);`.

Displacement is measured against the built geometry after Kabsch
alignment, matching `report::check`'s rmsd_nm; without alignment a rigid
rotation would read as motion everywhere.

### break_set

From `fn break_set(p: &[[f64; 3]]) -> Vec<bool>`.

Indices `i` where the step `i -> i+1` exceeds `BREAK_NM`.

Detected from the built coordinates and used for both geometries, since a
break is a property of the design's topology, not of one relaxation.

### curvature

From `fn curvature(p: &[[f64; 3]], breaks: &[bool], w: usize) -> (Vec<f64>, Vec<bool>)`.

Turn angle across a +/-`w` window, degrees, and a per-index measured flag.

Triples spanning a strand break are skipped, and so are indices within `w`
of either end. Unmeasured indices must not be painted as "unbent".

### let r = if z[0].abs() < 0.9

From `let r = if z[0].abs() < 0.9`.

Choose the reference least aligned with z, so the cross product is never
near-degenerate: a fixed [0,1,0] reference produces NaNs for a
perfectly vertical bond.

### let clasp = unit("clasp", 9.780, 80.707, false);

From `let clasp = unit("clasp", 9.780, 80.707, false);`.

A clasp loop with a small gap but large twist error is a separate
population from body loops with small gap and small twist error;
pooling them into one mean describes neither.

---

## `rnatwine-run/src/session.rs`

### Worker thread, cancellation, and why solving is single-threaded

What the shell does when you press a button: find a design's files, solve it
off the UI thread, save the run, write a relaxed `.dat`, export a PDB.

Everything here is headless and unit-tested: nothing in this file knows about
egui, so the whole load/solve/export path can be exercised without a window.
#### The worker thread and the cancel button

`SolveHandle::spawn` runs the fold on a `std::thread` and streams
`Progress` through an `mpsc` channel. Cancellation is a shared
`AtomicBool` the observer polls once per iterate.

A cancelled solve returns **no geometry**. That is
`rnatwine_core::solve::lbfgs::Outcome`'s guarantee and this module keeps
it: `SolveOutcome::Cancelled` has no positions field. The live preview is a
separate thing — it is a *copy* taken at intervals and explicitly labelled
mid-solve, never promoted to a result.

#### Why not rayon

Not cost: a small design's iterate is tens of microseconds, close enough to a
rayon fork-join that the overhead would eat the gain, but a large one's is
~1 ms, where intra-iterate parallelism could pay.

The reason is determinism. Parallelising the gradient reduction changes the
summation order, and floating-point addition is not associative: every energy
recorded is the output of one specific sequence of iterates, and the parity
suite is written against them. A parallel reduction would move the last digits,
leaving no way to tell a real regression from reassociation.

The parallelism free of this problem is across *designs* — each solve is
independent — which belongs in a batch driver, not in the solver.

### discover

From `pub fn discover(picked: &Path) -> Result<Self>`.

Find a design's siblings from any one of its files.

The user picks `design.dat` (or the forces file, or the `.txt`) and the
rest are located from the stem. Both `<stem>_forces.txt` and `<stem>.txt`
end in `.txt`, so a picked `.txt` is disambiguated by whether its stem
ends in `_forces`.

#### Errors

Names every required file that is missing, rather than the first — a user
who is short two files should learn that in one message.

### sequence

From `pub fn sequence(&self) -> Vec<char>`.

The sequence recovered from the `.top`, or empty when there is none.

Uses `rnatwine_core::io::top::read_sequence_with_placeholders`, **not**
the plain reader: designs here carry `N`/`K` placeholders, and the plain
reader returns `[]` for them silently.

### preview

From `pub fn preview(&self) -> Option<Vec<f64>>`.

The most recent mid-solve geometry snapshot, if any.

**This is not a result.** It is the free-variable vector at some iterate,
which is not a minimum and has not been scored. A UI showing it must say
so; `rnatwine_app::app` labels it "mid-solve preview".

### solve_blocking

From `pub fn solve_blocking(`.

Build, assemble, fold and score a design, on the calling thread.

This is the single solve path shared by the worker thread, the CLI and the
tests. Returns `Ok(None)` when the observer cancelled.

#### Errors

Propagates `build_case`, the assembly and the relaxation.

### state,

From `state,`.

The assembly record travels with the result: it carries the delivered
KL-diagonal stiffness and formed-rest pose convergence, both facts
about the model this structure was solved under.

### write_relaxed_dat

From `pub fn write_relaxed_dat(solved: &Solved, out: impl AsRef<Path>) -> Result<()>`.

Write the relaxed structure as an oxDNA `.dat`.

The design's own `.dat` is the template — its header and box line are copied
verbatim and the orientation vectors are rotated to follow the relaxed
geometry.

The written file carries a one-line stamp on its `E =` header line naming the
run as adopted-path or listing its deviations — see `crate::provenance`.
The flags come from `solved.flags`, the set this structure was actually
solved under, so a stamp cannot describe a different run from the
coordinates beneath it.

#### Errors
Propagates the writer, including a particle-count mismatch, and the write
itself.

### ExportSummary

From `pub struct ExportSummary`.

The four numbers an export must be judged by.

**Never the atom count alone.** A torn backbone has the same atom count as a
correct structure; the in-tolerance fraction and the defect count are what
separate them.

### let opts = rnatwine_pdb::ExportOptions::default();

From `let opts = rnatwine_pdb::ExportOptions::default();`.

Options are DEFAULTS, not configurable from the UI: `kl_relax_ends` is
RETRACTED, and `stack_axis_flip` is a test hook for the
coordinate-attribution test. Neither is a modelling choice.

### crate::provenance::stamp_pdb_file(out.as_ref(), flags)

From `crate::provenance::stamp_pdb_file(out.as_ref(), flags)`.

Added AFTER the writer, not inside it: `rnatwine_pdb::write::render_pdb`'s
output is asserted byte-identical against a reference in
`writer_parity.rs`, and inserting records there would break that test.
REMARK records are not atoms and do not affect the measurements below.

### atomistic_for

From `pub fn atomistic_for(`.

Build the ball-and-stick structure for the viewer.

#### Errors
Propagates the exporter.
