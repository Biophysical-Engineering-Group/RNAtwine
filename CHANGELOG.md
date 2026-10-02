# Changelog

Versions follow the workspace `Cargo.toml`; the app bundle and the Python wheel read it
from there. A release is cut by publishing a GitHub Release tagged `v<version>`, which runs
CI and publishes the wheels (`.github/workflows/`).

## Unreleased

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
  drawing for 6HB-C's stem and dovetail edits and 3Arm_new's linker edits. Where pyFuRNAce's
  grid order stretches a covalent step (Elephant's crossovers, 4arm_droplet's linkers) the
  native drawing keeps every step. A native save of a pyFuRNAce design writes its `.json`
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
