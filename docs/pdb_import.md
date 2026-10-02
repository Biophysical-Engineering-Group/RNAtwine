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
                [--unlock RANGE]... [--no-rebuild]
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
  never paired on the tile.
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
   repeated on a tile, is listed as ambiguous for the user to assign. oxRNA writes random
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
   drawn split at the clasp, into rows at the top and bottom. Two segments the secondary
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
length), ambiguous sequence run, released crossing helix and strand break, and the input
numbering of every design index (`origin`).
