# Importing structures without a pyFuRNAce annotation

How `rnatwine import` turns an atomistic PDB or mmCIF, or a bare oxRNA configuration
(`.top` + `.dat`), into a design folder: the nucleotide frames, the strands, the pairs and
kissing loops, the regions locked at their geometry, and the manifest that records where
each came from. The folder then loads, relaxes and exports like any pyFuRNAce design, so
`export-pdb --built` gives a clean atomistic model at the input's own positions.

---

## Command

```
rnatwine import <file.pdb | file.cif | file.top file.dat> [--name N] [--out DIR]
                [--frame K] [--dot-bracket S|FILE] [--sequence S|FILE] [--site KEY=RANGE]...
                [--unlock RANGE]... [--cage contacts|interactions] [--no-rebuild]
```

Writes `<name>.dat`, `.top`, `.txt`, `_forces.txt`, `<name>.import.toml` (the manifest) and,
when present, `<name>.locks.toml`, `<name>.locked_atoms.pdb` and `<name>.ligands.pdb`, into
`<input dir>/<name>` unless `--out` says otherwise.

- `--dot-bracket`: pairs as given instead of inferred. `()` are stems, any other bracket a
  kissing loop; `&` between strands, and its breaks must be the structure's.
- `--sequence`: bases to use instead of the input's, same length. For a model built with an
  earlier or placeholder sequence (the frames are kept; pairing is re-read with these bases).
- `--site KEY=FIRST-LAST` (design index) or `KEY=CHAIN:FIRST-LAST` (the input's numbering):
  a connector half, written as a half-entry of the pseudoknot block. Its nucleotides are
  never paired on the tile. Loops are keyed `1`, `2`, ...: a key of digits alone is written
  `x<digits>` (ROAD's `X` connectors), with a note, so a bare connector symbol never collides
  with a loop key. An assembly join may name a site (`a = {copy, site = "xA"}`): when the
  site's own sequence decides its partner (a palindrome, or exactly one complementary site,
  which wins when it pairs more bases than the palindrome)
  the join pairs that core; otherwise (placeholder letters, several equal partners, no
  complement) it pairs the whole declared range against its partner's, as a declared loop
  of that length would, and the assembly notices say so. The two halves must be the same
  length, which selects the library motif.
- `--frame K`: which configuration of a multi-frame `.dat`.

## Frames (`rnatwine-pdb/src/oxframe.rs`)

oxRNA writes each nucleotide as one rigid template per base type, placed in its site's frame
(`a1`, `a3 x a1`, `a3`); the four templates are built in, measured from three oxRNA exports
that agree to 0.002 A. Fitting a template's base ring and C1' onto a residue recovers the site
(oxRNA's centre of mass, the model's footing) and both vectors: to 0.001 A on oxRNA's own
exports, and to the base's own fit (median 0.044 A) on a deposit. On 7PTQ, fitted sites match
the design sites per stem slightly better than heavy-atom centroids or C1'.

A PDB is **oxRNA's own export** when every residue sits wholly on its template, backbone
included (`placement_rms` < 0.05 A). A real structure's backbone never does.

## Reading (`rnatwine-pdb/src/pdbread.rs`)

PDB and mmCIF (author chain and numbering). Atom names are normalized (`O3*` -> `O3'`,
`O1P` -> `OP1`); the first model and each atom's first alternate location are kept;
hydrogens and water are dropped; common modified nucleotides read as their parent base.
Everything else is a ligand, written to `<name>.ligands.pdb` in the input frame.

A modified nucleotide is modelled as the unmodified RNA it stands in for (5MC as C, B8H as
U, and so on): it pairs, stacks and joins motifs exactly as that base would, and the import
says so as an input patch (`INPUT PATCHED`, and `patched = true` in the manifest). The
modification itself is not modelled, and its extra atoms (a methyl, say) are not exported.

A pseudouridine (PSU, and B8H, N1-methylpseudouridine) is uridine turned over about its
N3-C6 axis, its base joined to C1' at C5. Its frame is fitted with each ring atom under the
uridine name of the place it holds (N1 and C5, C2 and C4, O2 and O4 exchanged), so its
stacking and pairing directions read as uridine's; fitted by its own names, its stacking
direction comes out reversed. The atoms written back keep their deposited names.

## Coordinates from another import (`rnatwine map-coords`)

`map-coords` writes another import's configuration in this design's nucleotide order, so a
deposited assembly can be scored (`rnatwine score`) or relaxed from (`rnatwine relax
--start`) against the model of a design imported from one copy. Each nucleotide is found by
chain, residue number and parent base in the two imports' origin maps; `--chains A,B` names
the other import's chain for each copy. A residue with no match, or another base there, is
refused by name. A configuration imported from oxRNA files has no chains to map by.

## Strands (`rnatwine-run/src/import.rs`)

A configuration's topology gives them; a legacy topology (strands listed 3' to 5') is
reordered 5' to 3' by its neighbour columns (`io::top::read_topology_order`).

In a PDB a strand ends at a chain change or a residue with too few base atoms to fit, and,
between residues not numbered in sequence, at a site step over `BREAK_SITE_STEP_NM` (1.5 nm;
the longest step inside a strand in the deposits and oxRNA exports measured is 1.20 nm) or an
O3'-P link over `BREAK_LINK_A` (4 A). Residues numbered in sequence within a chain (the next
number, or a later insertion code) are one strand however far apart: the numbering is the
input's statement of its chains, the rebuild closes the link, and each such join is recorded
as a patch (below). Residues are taken in file order and chains are never joined: a file
that lists its fragments out of chain order, or splits one strand over chains, is for the
user to fix (ROAD's `ligate.pl` renumbers a hand-spliced model along its links).

**Patches.** Changes made to the input so that it reads as a design are listed apart from the
notes, as `patches` in the manifest with `patched = true` in its summary, and printed as
`INPUT PATCHED` lines: unbonded steps joined because the residues are numbered in sequence,
and residues dropped for too few base atoms. A patched import is one to check against the
input, and usually to fix at the source. In oxRNA's
own exports only chains end strands: its writer does not keep links bonded (up to 9.2 A
inside a strand) and a drawn-open linker can step several nm.

## Pairs and loops (`rnatwine-core/src/io/infer.rs`)

A dot-bracket given wins; else a `_forces.txt` beside a configuration; else inference:

1. **Pairs from frames.** Two nucleotides pair when points `PAIR_BASE_OFFSET_NM` (0.51 nm,
   half oxRNA's partner separation) out along each one's `a1` meet within `PAIR_TOL_NM`
   (0.325 nm, the smallest tolerance that recovers every stem pair a fitted deposit
   supports), their `a1` are antiparallel, and the bases can pair (Watson-Crick, G-U, or
   either undetermined).
2. **Stems and crossings.** Helices are kept largest first unless they cross one already
   kept; what crosses is released. A release is listed for review when the choice was close:
   within one pair of the helix it lost to, or a hairpin whose loop holds only one half of a
   kept helix of a loop's length (a branched loop reads the same either way).
3. **Kissing loops.** The drawing says which two halves meet; the sequence sets the
   register. Each released helix of at least 4 bp is a loop, unless a Watson-Crick run of a
   library loop length pairs the same two regions (each half within `REGISTER_REACH`, 3 nt),
   in which case the run is taken: a loop drawn one register off comes out in its designed
   register. Runs no drawn helix accounts for are loops drawn open, but only when the
   complement is unique (`SEQUENCE_LOOP_MIN_BP`, 6 bp, since shorter complements occur by
   chance). A half that pairs equally with two free partners, a stamped loop sequence
   repeated on a tile, is settled by the drawing (`infer::settle_by_drawing`): a run whose
   halves' centroids sit under `DRAWN_CLOSED_NM` (1.0 nm) is taken when no run it shares a
   nucleotide with is also drawn closed (`source = "sequence, the one partner drawn
   closed"`), and its rivals are dropped. What geometry does not decide is listed as
   ambiguous for the user to assign. On the 13 ROAD tiles of 2026-10-10, imported without a
   dot-bracket, this finds every internal loop the dot-bracket import has (12 of them
   settled on 6 tiles; one run stays listed on one tile). oxRNA writes random
   bases at undetermined positions, which is why a sequence run never overrides the
   drawing's choice of partner.
4. **Architecture** (`rnatwine-core/src/io/kl_context.rs`). Six crossing pairs do not make
   a kissing loop: an H-type pseudoknot pairs a hairpin's loop with a downstream strand and
   reads the same. Each loop must sit in the context its class is designed in (ROAD's motif
   table): a 180KL half at positions 3-8 of a 9-nt hairpin loop closed by 2 or more pairs
   (`((..[[[[[[.))`), a 120KL half filling a 7-nt hairpin loop (`([[[[[[[)`), a bKL's
   branch half as a 7-nt strand between same-direction runs of 2 or more, 6 kissing then 1,
   against a 180KL half (`))[[[[[[.))`), an aKL half as 1 + 4 + 4 of a 9-nt strand between
   runs of 4 or more (`((((.[[[[....((((`). Two repairs first: a hairpin loop exactly `2k`
   too long whose `k` outer nucleotides a side can pair gets those closing pairs (a deposit's
   closing pair outside the pair tolerance), and two halves whose runs both have a class's
   shape take that class's register (a loop drawn off register with undetermined bases),
   unless a pair of determined bases in it is not Watson-Crick. What still fits no class is
   released and listed (`not_a_loop` in the manifest); a structure with atoms then locks it.
   A dot-bracket's loops are classified but kept as given. Every loop's class is recorded.
5. **bKLs from context** (`kl_context::context_loops`). A bKL whose letters do not pair (an
   input whose loop letters were stamped from a motif template, not designed) and whose
   halves are not drawn close enough to pass the pair test is still read: a 180KL hairpin
   half and a bKL strand left over, their halves' centroids within
   `CONTEXT_LOOP_DRAWN_NM` (1.5 nm), each the other's nearest, are a bKL (`source =
   "context"` in the manifest). Of 965 loops found by sequence or drawn pairs in the imports
   so far, 954 sit 0.59-1.37 nm apart and the rest several nm or more (drawn open). Only the
   bKL: its strand, 7 nt between two same-direction helices, occurs in no other
   architecture, whereas two 9-nt hairpins drawn this close were two layers' open 180KL
   halves side by side in both multilayer assemblies tried (six false loops before the rule
   was limited to bKLs). The drawn geometry does not help: the true bKLs pass the pair test
   on 0-2 of their 6 pairs, as the false 180KLs do.

What cannot be recovered: a loop drawn open with an undetermined sequence (name it with
`--site`), a stamped loop of another class than the bKL, and pairs a design declares but draws
apart.

**Checked against** 36 imports, 2026-09-29: 18 pyFuRNAce configurations imported without
their `.txt`, 14 of their PDBs, and four deposits (7PTK, 7PTL, 7PTQ, 7PTS) against their
designs. The dev test `run_import` re-checks the configuration route. Strands agree on all 36,
and 19 agree exactly on both stems and loops. Every loop the 18 designs annotate (529) fits
a class. The rest:

- **Loops drawn open with placeholder sequences** (loops missing, none extra, stems exact):
  five designs, on each route imported. The loop cannot be found from either drawing or
  sequence.
- **An H-type pseudoknot** whose stem and loop roles pairing alone cannot decide (one
  configuration, no placeholders: 938 of 973 stem pairs, 63 extra; 21 of 21 loops, none
  extra). The seven crossings read as 5-bp loops fit no class and are listed as not loops.
- **Stem pairs short or extra on two designs** (72 of 77 with 2 extra on both routes;
  93 of 103 with 3 extra, and 96 of 103). Not yet diagnosed.
- **Deposits:** loops exact on all four; stems 216/216, 222/223, 282/291 and 287/291 (+1),
  where the designs themselves import exactly. The count moves with the pair tolerance, so
  these are design pairs the cryo-EM model holds outside it. They have not been examined
  pair by pair.

The architecture step changed three of the 36: the H-type configuration's seven extra loops
are gone, the configuration drawn off register (24 of 27 loops, 3 extra) now imports
exactly, and 7PTK's one under-read closing pair is restored.

## In the app

**Import structure...** on the Designs tab opens the same import on a worker thread
(`import::ImportHandle`) and shows its report to accept or decline before the design opens:
patches first, then the strand gaps and notes, the dot-bracket (editable), the kissing loops
and the locked regions with a keep box each, and the quality table. A declined loop is cleared
from the dot-bracket and a declined lock is passed as `unlock` (`import::options_with`), so
**Re-import with these choices** writes what `rnatwine import --dot-bracket ... --unlock ...`
would. **Open design** opens the folder written, and is only offered once the choices shown
are the ones written. **Write pyFuRNAce .json** beside it, offered on the same terms, writes
the design's pyFuRNAce blueprint (below); so does the same button on the Results tab while an
imported design is open, with or without a relax.

## pyFuRNAce blueprint (`rnatwine-run/src/blueprint.rs`, `python/pyfurnace_blueprint.py`, `python/pyfurnace_rows.py`)

```
rnatwine pyfurnace-json <imported design> [--out FILE.json] [--python PY]
rnatwine pyfurnace-json <design> --coords RELAXED.dat [--out FILE.json] [--python PY]
```

An imported design as a pyFuRNAce `.json`, to open and edit in pyFuRNAce, with its kissing
loops as pyFuRNAce kissing-loop cells: pyFuRNAce's own reading of a structure
(`Origami.from_structure`) keeps the stems but turns every kissing loop into plain strands.
It runs with the user's pyFuRNAce, found as Adjust finds it (`--python`,
`RNATWINE_PYFURNACE_PYTHON`, conda, PATH), and needs the import manifest for the loops and
their classes; a pyFuRNAce design has its own `.json` and is refused.

1. **Rows.** The design is drawn one row per coaxial stack (`pyfurnace_rows.py`). RNAtwine
   finds the stacks from its build of the imported design, as a relax sees them
   (`blueprint::stacks`): the helix segments, the segments stacked end to end (`coax_links`,
   a bKL's projecting helix set apart), and the segments joined through a kissing loop
   (`kl_bridges`), each loop marked formed when its widest kissing pair is within
   `UNFORMED_CLASP_NM` (1.5 nm) in the input (`clasp_gap_nm`). Only a formed loop joins two
   stacks into one row, whatever its role, so a bundle whose clasp is open in the input is
   drawn split at the clasp, into rows at the top and bottom. A stack that is not a simple
   path (a short segment at a four-way junction found stacked on its own helix and across the
   crossover) is cut into paths (`prune_to_paths`): each such segment keeps the two neighbours
   on its two ends whose helix axes are most parallel, and a ring is opened at its longest
   link. Before 2026-10-08 such a stack was left out and the drawing failed (8TVZ, a 2-bp
   segment at its middle helix's crossover). Two segments the secondary
   structure joins across an interior loop or bulge are drawn in one row with the unpaired
   letters between them, where neither end is already stacked (an aptamer stays on its
   helix's row). A stack whose segments cannot all continue one another is split into rows
   where one of them faces back.

   A row's stems are `Stem` cells, each oriented so the top line runs 5'->3' left to right:
   from the strand walk, and from the facing ends' geometry where the strand says nothing (a
   one-pair segment's two ends are the same pair). Every junction and row end is a drawn
   cell giving what each line does there: continue with its unpaired letters, turn onto the
   other line (a hairpin loop, drawn as a `KissingLoop180` / `KissingLoop120` half when it
   is one, and as a `KissingDimer` when both halves of a formed 180KL meet in the row), end,
   or leave the row. Rows are left-aligned, so every exit's column is known. pyFuRNAce joins
   strand ends between consecutive rows in left-to-right order; where the order differs, or
   a strand returns to its own row, a routing row of crossing strands goes between them, and
   a strand between rows that are not consecutive passes down a bus of vertical cells at the
   right end of each row between. Rows are ordered to keep connected rows close (a spectral
   order, then adjacent swaps); crossings are not minimised. In a row with a `KissingDimer`
   (five lines), the drawn cells are padded to its height, as pyFuRNAce carries a corner on
   to a taller row's edge but not a strand that ends crossing a backbone. Cells drawn here
   have pyFuRNAce's autopairing off: their pairs are the `Stem`s'.
2. **Fallback.** Where RNAtwine could not find the stacks, the rows cannot be drawn, their
   file fails the checks (step 5), or they leave out more loops than this drawing does, the
   stems (the `()` pairs alone) are laid out by `from_structure`, pyFuRNAce's own drawing,
   and the report says why (`layout`, `layout_note`). It may order the strands its own way;
   each is matched to the design's by its letters. Where the drawing rewrote letters (it puts
   S or K in short stems of undesigned N pairs) the stem's strands are given the design's
   letters back.
3. **Loops,** in the fallback. A hairpin half (a 180KL's or 120KL's, or a bKL's hairpin half,
   whichever of its two halves fills a 9-nt hairpin loop) becomes a `KissingLoop180` /
   `KissingLoop120` cell in place of its loop's cell and cap, facing the way the loop runs; flank letters other than
   pyFuRNAce's `AA...A` are kept, that cell's autopairing off so pyFuRNAce does not pair them
   across the loop. A bKL's strand half becomes the pairing carried by the layout's cell for
   that strand, as pyFuRNAce designs draw a bKL's branch, with its partner's energy. A loop
   either half of which cannot be written (another class, a half the layout splits between
   cells) is left out whole and listed, never written half. The rows drawing follows the same
   rules: a bKL's strand half is the pairing carried by the drawn cell of its strand.
4. **3D.** Every cell carries its nucleotides' frames from the design's `.dat` (position, a1,
   a3; each frame made orthonormal first, positions kept), each strand's dummy ends (where
   pyFuRNAce joins the next piece) the frames of the nucleotides before and after it on the
   design's strand, and every cell's coordinates locked, with `ss_assembly` off. pyFuRNAce
   joins a piece by moving it so its dummy end lands on its neighbour; here every such move is
   the identity, so pyFuRNAce's 3D is the design's however the blueprint is drawn. Without
   this, its 3D from the drawing is a long rod with single-strand linkers (8.95 to 60.04 nm
   RMSD to the import on three designs). A configuration's a1 and a3 as written may be off
   orthogonal by 1e-3; carried as they were, that added up over the joins to 0.017 nm on a
   4,251-nt design, hence the orthonormal frames.
5. **Check.** The file is read back with pyFuRNAce and written only if it has the design's
   strands, its stems exactly, exactly the loops written, and pyFuRNAce's own 3D export of it
   within 0.01 nm RMSD (after superposition) of the design, every a1 within 0.999.

**Tall rows** (`--tall-rows`). A row is drawn at three lines unless it holds a taller cell.
pyFuRNAce carries a corner on to a taller row's edge but not a strand crossing it there, so a
loop swapped in pyFuRNAce for a kissing-loop half (`KissingLoop120` or `KissingLoop180`, four
lines) cuts every strand that crosses that row's top edge: on 7EZ0 each of two such swaps cut
the strand in two (119 + 270 nt and 386 + 4 nt; pyFuRNAce gives no warning). With
`--tall-rows` every row is drawn at the height of a row holding a `KissingDimer` (one line
above and below its cells), and the same swaps keep one strand. The drawing is otherwise the
same, and the 3D check holds (0.0000 nm). Use it for a blueprint that will have kissing loops
installed.

**Cells drawn in pyFuRNAce between carried cells** (`seat_drawn_cells`, on;
`model::cell_seat`). pyFuRNAce places a new cell by its join to one neighbour, and a carried
cell's dummy ends are the import's nucleotides on either side of it, not the new cell's. A
loop swapped into a carried stem therefore lands as if its first nucleotide were the old
loop's, and its other end can miss the stem: 7EZ0's P6b loop swapped for a `KissingLoop120`
half was drawn with its ends 0.87 and 2.24 nm from where it expects the stem, and a 2.33 nm
step into the stem's 3' strand. When RNAtwine reads such a design, the cells without a tag
whose strand ends bond to carried nucleotides (cells bonded to each other move as one) are
moved rigidly so the frames they expect at those ends (pyFuRNAce's dummy ends, read from the
`.json`) fit the carried nucleotides, on position and stacking normal; a1 is left out of the
fit, since an imported nucleotide's a1 follows the import's base frame (25 deg off antiparallel
across the P6b closing pair, against 0 for pyFuRNAce's own pairs). The cell keeps its shape.
It moves only when two or more ends bond to carried nucleotides and one misses by more than
0.1 nm (`SEAT_TOL_NM`), only if it was drawn as one rigid piece of its declared frames, and the
move is kept only if it shortens the longest of its join steps; the report's `layout repair`
line says what moved and by how much. On the 7EZ0 edit the P6b loop turned 138 deg (up to
2.09 nm) and its join steps went from 0.46/2.33 to 0.82/0.68 nm, the steps pyFuRNAce draws for
the same cell on its own stem (0.82/0.67 at P9.2). The relaxed monomer stays 0.283 nm C1' RMSD
from 7R6N (0.282 as drawn) with the P6b stem 0.24 nm from it; re-lettering the stem in
pyFuRNAce instead closes the step by rebuilding the stem, which turns it 49 deg from 7R6N
(0.74 nm, 0.311 overall).

Written to `<name>_pyfurnace.json` by default, never to `<name>.json`: RNAtwine reads that
file as a pyFuRNAce drawing of the design, which this layout is not.

**Relaxed coordinates** (`--coords`, and **Write relaxed pyFuRNAce .json** on the Results
tab). Another configuration of the design, a relax's `--write-dat` say, is carried instead of
its own (`blueprint::write_with_coords`): an import is drawn as above, its stacks still those
of the imported design; a pyFuRNAce design keeps its own drawing, its own `.json` read and
every cell given the new coordinates, and the file checked as in step 5 against that file's
own strands, stems and loops. Written to `<name>_relaxed_pyfurnace.json` by default. The
configuration must be the design's length, so an assembly's relax, which holds several
copies, is refused. A pyFuRNAce design's Dovetail crossovers are strands with no nucleotides
that keep the join frames of pyFuRNAce's own build; those are cleared when coordinates are
carried, since kept they move every piece after them (8.7 nm RMSD on a 720-nt design
carrying its own configuration; 0.000 without). On 2026-09-30 two designs' relaxes and three
designs' own configurations (up to 31 loops, with Dovetails, `KissingDimer`s, drawn bKL cells
and aKLs) were carried through their own `.json` within 0.0000 nm; dev test `run_blueprint`
carries a deformed configuration (moves up to about 1 nm) through three designs' own `.json`
and an import's rows.

On 2026-09-30, 27 imports (21 designs, 180 to 15,888 nt, from PDBs and from oxRNA
configurations; 501 180KLs and 11 bKLs) were each drawn as rows with every loop written and
none left out, pyFuRNAce's 3D export of each within 0.0000 nm of the design, in up to 8 s;
none fell back. Routing rows ran from none (flat tiles and bundles) to 10 (the 15,888-nt
design). Dev test `run_blueprint` writes four designs imported from their oxRNA
configuration alone (one with an undesigned sequence; 7 bKLs among 21 loops in another) as
rows, and two without their stacks, to hold the fallback to the same checks. The user opened
blueprints with their 3D in pyFuRNAce, lengthened a stem there, and judged the rows easier to
read than the tree. No import so far has a 120KL or an aKL: the 120KL cell is checked on a
drawn hairpin pair only, and an aKL is left out.

A design that comes from pyFuRNAce keeps its own `.json` throughout (Adjust replays its edits
through pyFuRNAce on it), so only imports are drawn this way.

## Locks (`import.rs`, `rnatwine-core/src/io/locks.rs`)

A region no stem, loop or known motif explains is locked at its imported geometry:

- **Unknown motifs.** Bases in contact (heavy atoms within `LOCK_CONTACT_A`, 3.6 A) where
  the pairs do not explain the contact and at least one side is unpaired form clusters. A
  cluster with at least `LOCK_MIN_UNPAIRED` (9) unpaired nucleotides is locked: one more
  than the largest cluster in the four deposits, whose motifs (tetraloops, crossovers, kissing
  loops) the model describes (8, 7PTK).
- **Ligand pockets.** Nucleotides within `LOCK_LIGAND_A` (4.5 A) of a small molecule (two or
  more heavy atoms; a lone ion is not a pocket), their pair partners, and the clusters they
  touch.
- **Crossing pairings no loop takes** (`crossing_locks`). A crossing helix too short to be a
  loop (fewer than `LOOP_FROM_FRAMES_MIN_BP` pairs) or released as fitting no kissing-loop
  class, with at least `LOCK_CROSSING_MIN_WC` (2) consecutive Watson-Crick pairs, drawn by the
  structure's frames and not already locked whole. Its pairs are a pairing between unpaired
  runs that no stem holds, and its contact cluster can fall under the unpaired count above:
  Tetrahymena P14 (7EZ0, 7R6M), G44-C170 and C45-G169 between L2 and L5c (design indices
  22-23 / 147-148 of a 7EZ0 import), was dropped so, its nucleotides free and the P2 arm
  unrestrained. A loop is not the place for it: the library's classes are four pairs and more
  and the pairing has no kissing-loop context, so it is held as P13 is (released, then locked
  where the structure has atoms). The lock is its two runs, whole, and their closing stem
  pairs (17 nt for P14, U43-A172 with it); its contacts are its pairs. A lock it shares a
  nucleotide with takes it in; the contact locks are otherwise left as found. The report lists
  every crossing helix not taken as a loop, `locked` or `free`.

Each lock also takes every unpaired run it touches, whole (a nucleotide flipped out of the
contacts is still held), and the paired nucleotides flanking those runs, so it meets the model
only at its stems and keeps its orientation to them. `<name>.locks.toml` lists them. To free
one, decline it at import: `--unlock FIRST-LAST` (or one index; repeatable) declines every
lock holding any of those design indices, and the note line names what was declined; deleting
its entry from the file after import does the same until the next import. The
core reads the file into the same form as a pyFuRNAce export's motif cells, so
`model::motif_lock` cages them unchanged. Their geometry is measured, not drawn, so the
drawn-motif check (`motif_lock_validate`) is not applied to them: real non-helical steps and
stacks fall outside the ideal duplex's bands. A pyFuRNAce export beside a design wins over a
lock file.

At export (`place::place_graft`, after the stack and loop units and before the loop and
linker passes), a locked cell's unpaired residues are placed from their imported atoms
(`<name>.locked_atoms.pdb`), carried rigidly by the superposition of the cell's sites from
their imported to their current positions. A ligand's contact residues and their partners
are placed the same way even though paired: the ideal helix would push them into the ligand.
Their bases land exactly; backbone closure then bends the first and last residue of each run
to meet the rebuilt stems. Steric relief holds grafted residues fixed
(`relief::relieve_holding`) and moves the rest around them, since it does not see the ligand.
On the test tile this keeps the ligand clear (no ligand-RNA heavy-atom pair under 2.2 A) and
within 0.13 A of its place in the pocket through a relax.

### Locks through a pyFuRNAce edit

A blueprint tags every cell with an `rnatwine` attribute (`pyfurnace_blueprint.py`,
`tag_cells`): per strand, in the strand's own order, each nucleotide's import index (`nt`)
and letter (`seq`), its lock (`lock`, -1 for none), its position in the import's own
configuration, nm (`nm`), and the import indices it holds a lock contact with (`with`); and
every lock's site count (`sizes`). pyFuRNAce writes a motif's extra attributes into its
`.json` and sets them back on reading, and keeps them through `copy()` and re-sequencing, so
the locks travel with the cells whatever an edit does to the numbering. The blueprint is
refused if pyFuRNAce does not read the tags back.

Reading a pyFuRNAce design's `.json` (`io::pyfurnace_json`), the tags are gathered into one
measured cell per lock: its sites at the cells' new indices, its rests the import's
positions, its contacts as declared pairs. Those cells are caged first and without the
drawn-motif check (`MotifCell::measured`), and a drawn cell over the same nucleotides is
skipped. What an edit did is reported per lock: a lock any of whose cells pyFuRNAce resized
(its strands no longer match its tag) is dropped whole, since a length edit inside a measured
region changes the contacts it holds (`CARRIED_LOCK_SURVIVES_RESIZE`; RNAtwine's own Adjust
refuses such an edit outright); a cell replaced or removed carries none of its sites;
a nucleotide tagged in two cells (a copied cell) is dropped as ambiguous; re-lettered sites
are carried and counted; a lock left with fewer than `CARRIED_LOCK_MIN_SITES` (3) sites is
not caged. On 2026-10-08 the 7EZ0 blueprint carried back beside its own import gave the lock
file's cages exactly (5 locks, 215 nt, 10,748 edges, E 0.010541 against 0.010542), and after
three edits through pyFuRNAce's API (9 letters of a locked strand changed, a locked stem
lengthened by 2 bp, an unlocked one by 3) the four untouched locks were caged and lock 1,
whose stem was lengthened, was dropped. A native edit of such a design writes the carried
locks to its lock file with `measured = true`, so they stay measured.

## Interaction caging (`--cage interactions`; `import.rs`, `rnatwine-pdb/src/contacts.rs`, `rnatwine-core/src/analysis/rigidity.rs`)

The default scheme (`contacts`, above) locks a cluster of base contacts whole. Under
`interactions` the locks follow the interaction network: a motif is held where its contacts
make it rigid and left to the model where they do not. Library loops are not touched: a loop
the import classifies keeps its template cage, and the unpaired runs of its halves (flanks
included) take no part. The locks are ordinary `<name>.locks.toml` entries, caged by
`model::motif_lock` as before, so nothing downstream of the import changes; the manifest's
summary says `cage = "interactions"`.

1. **Contacts.** H-bonds between N/O atoms of different nucleotides within `HBOND_MAX_A`
   (3.5 A), both antecedent angles at least `HBOND_MIN_ANTE_DEG` (90 deg), and a base atom's
   donor-acceptor direction within `HBOND_MAX_ELEV_DEG` (45 deg) of its base plane: without
   it, the face-to-face ring N/O of stacked bases (133-215 such pairs per deposit at
   3.3-3.5 A) read as H-bonds. Each is classed by the groups it joins: base, 2'-OH, O4',
   phosphate (the phosphate oxygens and the O3'/O5' esters). Contacts with a phosphate oxygen
   are kept in the list but not used: at 4-6 A they follow the modeller's backbone (far 2'-OH
   H-bonds 6-9 per 100 nt in the cryo-EM deposits against 34 in P4-P6 at 2.5 A;
   base-phosphate 0-1 against 7). Stacks: ring centroids within `STACK_MAX_A` (5.0 A), normals
   within `STACK_MAX_ANGLE_DEG` (30 deg), lateral offset within `STACK_MAX_OFFSET_A` (3.0 A).
   The 2.0 A offset usual in the literature passes 26-32% of A-form strand steps in the
   deposits and at 2.5 A alike; at 3.0 A, 8 of the 14 strand steps of an ideal A-form duplex
   pass, which is why stems are held by their pair steps, not their stacks.
2. **Rigidity.** One rigid body per nucleotide, and the (6,6) pebble game on bar counts
   (body-bar frameworks are generically rigid by count, Tay): an H-bond 5 bars (a hinge about
   the donor-acceptor axis, as FIRST models it), a stack 6, each strand of a stem's pair step
   6, a covalent link 1 (the one constraint a chain of five torsions transmits), and a seam
   stack 3: two stem nucleotides stacked that are not a pair step, across a bulge or a
   junction. On 7PTQ, 5OB3 and P4-P6 (1GID chain A) the components equal an exact null-space
   decomposition with real geometry.
3. **Modules and locks.** An unpaired nucleotide outside library loops is anchored when it
   has a used contact with a non-neighbour, stacked when it stacks at all. Anchored and
   stacked nucleotides form modules with those they contact or are linked to, joined through
   any stem pair they touch. A module of at least `LOCK_MIN_MODULE_ANCHORED` (6) anchored
   nucleotides is split by rigid component, and a piece of at least
   `LOCK_MIN_PIECE_ANCHORED` (3) is locked with the stem nucleotides of its component that
   it touches, their partners, and every unpaired nucleotide between two of its sites.
   Ligand pockets are found as in the default scheme and merged with any lock they overlap.

The thresholds come from the test panel: the largest module in the cryo-EM origami deposits
holds 5 anchored nucleotides (7PTK), the tetraloop-receptor dock of P4-P6 7. On that panel:
7PTQ, 7PTL, 7PTK and the HIV-1 DIS kissing dimer 2D1B get no lock (as by contacts). 8TVZ gets
one of 29 nt, the iSpinach G-quadruplex core and the lower stem's terminal pairs
(87-99, 270-285; by contacts 25 nt, 89-99 and 270-283); the upper stem, beyond the U42 bulge,
is a separate rigid component and stays free. 5OB3 (iSpinach crystal) gets the same core,
33 nt, its upper stem free because the step across the bulge is a seam stack. P4-P6 gets
three: one at the domain's 5' and 3' ends (103-108, 213-220, 253, 256-260), the A-rich bulge docked in P4 (merged by a cobalt hexammine pocket
with P5c), and the GAAA tetraloop with its receptor's A-platform (223-224, 248, 250), merged
with the other pocket.

The seam-stack count decides whether a free iSpinach can bend at its bulge: welded (6), its
core and upper stem are one rigid component. The stiffness of that step is then the model's
own seam rule, not a cage.

## Loops and single strands at export

`import` writes every residue outside the stems (loops, kissing-loop halves, junction and
single strands) as read, `<name>.loop_atoms.pdb`, and a lock's residues,
`<name>.locked_atoms.pdb` (`rnatwine-core/src/io/side_atoms.rs`): design index `i` is chain
`A + i / 9999`, residue `i % 9999 + 1`, which fits the PDB's four-digit residue field. The
first remark names the block; files written before used blocks of 10000, which put residue
10000 of each block one column right (every design of 10000 nt or more), and read as they
were written with that line skipped. These files keep the input's frame in PDB columns, so an
mmCIF input with a coordinate outside -999.999 to 9999.999 A is refused before anything is
written. At export, after the templates and the
kissing-loop refit, each run of them is placed from those atoms, carried by the superposition
of its sites and two flanking sites a side, wherever those sites still sit in the input's
shape (`place::SOURCE_FIT_TOL_ANG`, 1.0 A rms); a run no template places is placed from them
regardless. Before a relax every run fits, so the pre-relax export keeps the input's loops,
kissing loops included, as drawn. After a relax, a run whose sites the relax reshaped gets
the template the model shaped them to (a relaxed 180KL's sites sit 3.0-3.4 A from the
input's). A residue whose atoms carry another base than the design's sequence
(an input read with `--sequence`) gets the design's base on its own glycosidic frame
(`place::retype_in_frame`). The placement line counts both: `from input atoms` and `input
atoms over templates`.

## Quality report (`rnatwine-pdb/src/quality.rs`)

Unless `--no-rebuild`, `import` ends by rebuilding the design at its imported positions
(`<name>_rebuild.pdb`, the pre-relax export in the input's numbering; `<name>_rebuild.cif`
for an mmCIF input, whose chain IDs and residue numbers may not fit a PDB, or a model wider
than a PDB's coordinate columns hold) and printing one row
for the input and one for the rebuild, over the same residues in design order:

- **links off**: O3'-P links within a strand more than 0.1 A from the exporter's ideal
  (`place::O3P_IDEAL_ANG`, 1.60 A), as a percent of those under 2.5 A; **breaks**: those over;
- **C3'-endo**: sugars with a pseudorotation phase from 342 round to 36 degrees;
- **clash/1k** and **severe**: heavy-atom pairs of different residues under 2.5 and 2.0 A,
  the atoms either side of a phosphodiester link excepted;
- **C1'-C1'** and **N1-N3**: medians over the design's pairs;

then the C1' rms between the two after superposition. For an oxRNA configuration only the
rebuild row is printed. On four test structures (2026-09-28) the rebuild sits 1.2-1.4 A C1'
rms from the input, with no broken link and at most 0.5% off. Severe clashes, input to
rebuild: 411 to 9, 34 to 8, 0 to 6 and 0 to 0; where the rebuild's lie has not been
examined.

**Untrustworthy inputs.** A rebuild that keeps more than `REBUILD_SEVERE_PER_1000_MAX` (50)
severe clashes per 1000 nt has helices drawn through each other, which the relax does not
pull apart. `import` then prints `UNTRUSTWORTHY INPUT` under the table (the app shows it in
the import panel), the manifest's `[rebuild]` table records `severe_clashes`, `residues`,
`severe_per_1000` and `untrustworthy`, and every later `relax` of the design prints the
warning before it solves (`import::untrustworthy_input`). Clean rebuilds of designs and
deposits read 0-13 per 1000 nt; the one ROAD build that interpenetrates reads 529.

## Source numbering (`rnatwine-run/src/source_numbering.rs`)

`export-pdb --source-numbering`, and `relax --pdb ... --source-numbering`, write the input's
chain IDs, residue numbers and insertion codes back (from the manifest's `origin`), and
append each ligand (`<name>.ligands.pdb`) carried by the superposition of its `carry_by`
sites, its lock's, the frame its grafted pocket uses. The pre-relax rebuild stays in the
input's frame, so it overlays the input directly; a relaxed model needs a superposition. A PDB
refuses chain IDs longer than one character and residue numbers outside four columns; write
`.cif` for those. A design imported from an oxRNA configuration has no input numbering (its
`origin` entries are `config N`), so its exports keep their own and there is nothing to
apply.

## Manifest (`<name>.import.toml`)

The source, a summary (nucleotides, strands, pair source, template fit, oxRNA-export flag,
link lengths, `patched`), notes, patches, one table per ligand (identity, atom count, `contacts`, `carry_by`),
and one per loop (halves, sequence, source, drawn separation,
input numbering), site, lock, connector candidate (unpaired hairpin loops of a loop-half
length), ambiguous sequence run, released crossing helix and strand break, the input
numbering of every design index (`origin`), and, after the rebuild, `[rebuild]` (its severe
clash count and whether that makes the input untrustworthy).
