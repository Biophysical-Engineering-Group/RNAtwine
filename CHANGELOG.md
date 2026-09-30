# Changelog

Versions follow the workspace `Cargo.toml`; the app bundle and the Python wheel read it
from there. A release is cut by pushing a tag `v<version>` (`.github/workflows/release.yml`).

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
