# Importing structures without a pyFuRNAce annotation

This file describes how `rnatwine import` turns an atomistic PDB or mmCIF, or a bare oxRNA
configuration (`.top` + `.dat`), into a design folder. The import recovers the nucleotide
frames, the strands, the pairs and kissing loops, and the regions locked at their geometry,
and writes a manifest that records where each came from. The folder then loads, relaxes and
exports like any pyFuRNAce design, so `export-pdb --built` gives a clean atomistic model at
the input's own positions.

---

## Command

```
rnatwine import <file.pdb | file.cif | file.top file.dat> [--name N] [--out DIR]
                [--frame K] [--dot-bracket S|FILE] [--sequence S|FILE] [--site KEY=RANGE]...
                [--unlock RANGE]... [--cage cores|contacts|interactions] [--no-rebuild]
                [--set kl_hih_motif=false]
```

The command writes `<name>.dat`, `.top`, `.txt`, `_forces.txt` and `<name>.import.toml` (the
manifest) into `<input dir>/<name>`, unless `--out` says otherwise. When present, it also
writes `<name>.locks.toml`, `<name>.locked_atoms.pdb` and `<name>.ligands.pdb`.

- `--dot-bracket`: pairs as given instead of inferred. `()` are stems and any other bracket
  is a kissing loop. `&` goes between strands, and its breaks must be the structure's.
- `--sequence`: bases to use instead of the input's, of the same length. This is for a model
  built with an earlier or placeholder sequence: the frames are kept, and pairing is re-read
  with these bases.
- `--site KEY=FIRST-LAST` (design index) or `KEY=CHAIN:FIRST-LAST` (the input's numbering):
  a connector half, written as a half-entry of the pseudoknot block. Its nucleotides stay
  unpaired on the tile. A site is a hairpin-loop half or, for a hand-in-hand loop, the bulge
  strand's four kissing nucleotides. Loops are keyed `1`, `2`, ..., so a key of digits alone is written
  `x<digits>` (ROAD's `X` connectors), with a note, and a bare connector symbol never collides
  with a loop key.
  - An assembly join may name a site (`a = {copy, site = "xA"}`). When the site's own sequence
    decides its partner, the join pairs that core. The sequence decides when the site is a
    palindrome or has exactly one complementary site, and the complementary site wins when it
    pairs more bases than the palindrome.
  - Otherwise (placeholder letters, several equal partners, a missing complement) the join
    pairs the whole declared range against its partner's, as a declared loop of that length
    would, and the assembly notices say so. The two halves must be the same length, which
    selects the library motif.
- `--frame K`: which configuration of a multi-frame `.dat`.
- `--set kl_hih_motif=false`: the one flag the import reads. With it off, a four-pair crossing
  between a bulge strand and a hairpin loop fits no class, so it is released and locked as
  before the hand-in-hand family.

## Frames (`rnatwine-pdb/src/oxframe.rs`)

oxRNA writes each nucleotide as one rigid template per base type, placed in its site's frame
(`a1`, `a3 x a1`, `a3`). The four templates are built in, measured from three oxRNA exports
that agree to 0.002 Å. Fitting a template's base ring and C1' onto a residue recovers the site
(oxRNA's center of mass, the model's footing) and both vectors. The fit is good to 0.001 Å on
oxRNA's own exports, and to the base's own fit (median 0.044 Å) on a deposit. On 7PTQ, fitted
sites match the design sites per stem slightly better than heavy-atom centroids or C1'.

A PDB is **oxRNA's own export** when every residue sits wholly on its template, backbone
included (`placement_rms` < 0.05 Å). A real structure's backbone always departs from it.

## Reading (`rnatwine-pdb/src/pdbread.rs`)

The reader takes PDB and mmCIF (author chain and numbering). Atom names are normalized
(`O3*` -> `O3'`, `O1P` -> `OP1`). The first model and each atom's first alternate location
are kept, hydrogens and water are dropped, and common modified nucleotides read as their
parent base. Everything else is a ligand, written to `<name>.ligands.pdb` in the input frame.

A modified nucleotide is modeled as the unmodified RNA it stands in for, such as 5MC as C
and B8H as U. It pairs, stacks and joins motifs exactly as that base would, and the import
says so as an input patch (`INPUT PATCHED`, and `patched = true` in the manifest). The
modification itself is outside the model, and its extra atoms, such as a methyl, are left out
of the export.

A pseudouridine (PSU, and B8H, N1-methylpseudouridine) is uridine turned over about its
N3-C6 axis, its base joined to C1' at C5. Its frame is fitted with each ring atom under the
uridine name of the place it holds (N1 and C5, C2 and C4, O2 and O4 exchanged), so its
stacking and pairing directions read as uridine's. Fitted by its own names, its stacking
direction comes out reversed. The atoms written back keep their deposited names.

## Coordinates from another import (`rnatwine map-coords`)

`map-coords` writes another import's configuration in this design's nucleotide order. A
deposited assembly can then be scored (`rnatwine score`) or relaxed from
(`rnatwine relax --start`) against the model of a design imported from one copy. Each
nucleotide is found by chain, residue number and parent base in the two imports' origin maps,
and `--chains A,B` names the other import's chain for each copy. A residue without a match,
or with another base there, is refused by name. A configuration imported from oxRNA files has
no chains to map by.

## Strands (`rnatwine-run/src/import.rs`)

A configuration's topology gives the strands. A legacy topology (strands listed 3' to 5') is
reordered 5' to 3' by its neighbor columns (`io::top::read_topology_order`).

In a PDB a strand ends at a chain change or at a residue with too few base atoms to fit.
Between residues numbered out of sequence, it also ends at a site step over
`BREAK_SITE_STEP_NM` = 1.5 nm or an O3'-P link over `BREAK_LINK_A` = 4 Å. The longest step
inside a strand in the deposits and oxRNA exports measured is 1.20 nm. Residues numbered in
sequence within a chain (the next number, or a later insertion code) are one strand however
far apart. The numbering is the input's statement of its chains, the rebuild closes the
link, and each such join is recorded as a patch (below). Residues are taken in file order,
and chains are never joined. A file that lists its fragments out of chain order, or splits
one strand over chains, is for the user to fix (ROAD's `ligate.pl` renumbers a hand-spliced
model along its links).

**Patches.** Changes made to the input so that it reads as a design are listed apart from the
notes. They appear as `patches` in the manifest, with `patched = true` in its summary, and are
printed as `INPUT PATCHED` lines. They are unbonded steps joined because the residues are
numbered in sequence, and residues dropped for too few base atoms. A patched import is one to
check against the input, and usually to fix at the source. In oxRNA's own exports only chains
end strands, because its writer leaves links unbonded (up to 9.2 Å inside a strand) and a
drawn-open linker can step several nm.

## Pairs and loops (`rnatwine-core/src/io/infer.rs`)

A dot-bracket given wins, then a `_forces.txt` beside a configuration, and otherwise
inference:

1. **Pairs from frames.** Two nucleotides pair when three conditions hold. Points
   `PAIR_BASE_OFFSET_NM` (0.51 nm, half oxRNA's partner separation) out along each one's `a1`
   meet within `PAIR_TOL_NM` (0.325 nm, the smallest tolerance that recovers every stem pair a
   fitted deposit supports). Their `a1` are antiparallel. The bases can pair (Watson-Crick,
   G-U, or either undetermined).
2. **Stems and crossings.** Helices are kept largest first, except one that crosses a helix
   already kept, and what crosses is released. A release is listed for review when the choice
   was close: within one pair of the helix it lost to, or a hairpin whose loop holds only one
   half of a kept helix of a loop's length (a branched loop reads the same either way).
3. **Kissing loops.** The drawing says which two halves meet, and the sequence sets the
   register.
   - Each released helix of at least 4 bp is a loop. The exception is a Watson-Crick run of a
     library loop length that pairs the same two regions (each half within `REGISTER_REACH`,
     3 nt): the run is taken instead, so a loop drawn one register off comes out in its
     designed register.
   - Runs that no drawn helix accounts for are loops drawn open, but only when the complement
     is unique (`SEQUENCE_LOOP_MIN_BP`, 6 bp, since shorter complements occur by chance).
   - A half that pairs equally with two free partners, such as a stamped loop sequence
     repeated on a tile, is settled by the drawing (`infer::settle_by_drawing`). A run whose
     halves' centroids sit under `DRAWN_CLOSED_NM` = 1.0 nm is taken when every run it shares a
     nucleotide with is drawn open (`source = "sequence, the one partner drawn closed"`), and
     its rivals are dropped. What geometry leaves undecided is listed as ambiguous for the user
     to assign.
   - On 13 ROAD tiles imported without a dot-bracket, this finds every internal loop the
     dot-bracket import has, with 12 of them settled on 6 tiles and one run still listed on one
     tile. The oxRNA writer puts random bases at undetermined positions, which is why a sequence run
     never overrides the drawing's choice of partner.
4. **Architecture** (`rnatwine-core/src/io/kl_context.rs`). Six crossing pairs alone are not
   enough to make a kissing loop, since an H-type pseudoknot pairs a hairpin's loop with a
   downstream strand and reads the same. Each loop must sit in the context its class is
   designed in (ROAD's motif table):
   - a 180KL half at positions 3-8 of a 9-nt hairpin loop closed by 2 or more pairs
     (`((..[[[[[[.))`)
   - a 120KL half filling a 7-nt hairpin loop (`([[[[[[[)`)
   - a bKL's branch half as a 7-nt strand between same-direction runs of 2 or more, 6 kissing
     then 1, against a 180KL half (`))[[[[[[.))`)
   - an aKL half as 1 + 4 + 4 of a 9-nt strand between runs of 4 or more (`((((.[[[[....((((`)
   - a hand-in-hand loop (`hih`) as four pairs between a 6-9 nt bulge strand
     that ends in its four kissing nucleotides and a 5-7 nt hairpin loop on a stem of 2 or more
     pairs, with at most one nucleotide after its four (`((.....[[[[((` against `((..]]]].))`)

   Two repairs come first. A hairpin loop exactly `2k` too long whose `k` outer nucleotides a
   side can pair gets those closing pairs (a deposit's closing pair outside the pair
   tolerance). Two halves whose runs both have a class's shape take that class's register (a
   loop drawn off register with undetermined bases), unless a pair of determined bases in it
   is not Watson-Crick. What still fits no class is released and listed (`not_a_loop` in the
   manifest), and a structure with atoms then locks it. A dot-bracket's loops are classified
   but kept as given. Every loop's class is recorded.
5. **bKLs from context** (`kl_context::context_loops`). Some bKLs have letters that fail to
   pair, because the input's loop letters were stamped from a motif template rather than
   designed, and halves drawn too far apart for the pair test. Such a bKL is still read: a
   180KL hairpin half and a bKL strand left over, their halves' centroids within
   `CONTEXT_LOOP_DRAWN_NM` = 1.5 nm, each the other's nearest, are a bKL (`source = "context"`
   in the manifest). Of 965 loops found by sequence or drawn pairs in the imports so far, 954
   sit 0.59-1.37 nm apart, and the rest several nm or more (drawn open). The rule is limited to
   the bKL, whose strand of 7 nt between two same-direction helices occurs in no other
   architecture. Two 9-nt hairpins drawn this close were, in both multilayer assemblies tried,
   two layers' open 180KL halves side by side (six false loops before the rule was limited to
   bKLs). The drawn geometry is of no help: the true bKLs pass the pair test on 0-2 of their 6
   pairs, as the false 180KLs do.

Three things stay unrecoverable: a loop drawn open with an undetermined sequence (name it
with `--site`), a stamped loop of another class than the bKL, and pairs a design declares but
draws apart.

**Checked against** 36 imports: 18 pyFuRNAce configurations imported without their `.txt`,
14 of their PDBs, and four deposits (7PTK, 7PTL, 7PTQ, 7PTS) against their designs. The dev
test `run_import` re-checks the configuration route. Strands agree on all 36, and 19 agree
exactly on both stems and loops. Every loop the 18 designs annotate (529) fits a class. The
rest:

- **Loops drawn open with placeholder sequences** (loops missing, none extra, stems exact):
  five designs, on each route imported. Neither drawing nor sequence can find the loop.
- **An H-type pseudoknot** whose stem and loop roles pairing alone cannot decide (one
  configuration without placeholders: 938 of 973 stem pairs, 63 extra; 21 of 21 loops, none
  extra). The seven crossings read as 5-bp loops fit no class and are listed as not loops.
- **Stem pairs short or extra on two designs** (72 of 77 with 2 extra on both routes;
  93 of 103 with 3 extra, and 96 of 103). These are undiagnosed.
- **Deposits:** loops exact on all four; stems 216/216, 222/223, 282/291 and 287/291 (+1),
  where the designs themselves import exactly. The count moves with the pair tolerance, so
  these are design pairs the cryo-EM model holds outside it. They are unexamined pair by
  pair.

With the architecture step, the H-type configuration imports with none of its seven extra
loops, the configuration drawn off register (24 of 27 loops, 3 extra) imports exactly, and
7PTK's one under-read closing pair is restored.

## In the app

**Import structure...** on the Open step runs the same import on a worker thread
(`import::ImportHandle`) and shows its report to accept or decline before the design opens.
The report gives the patches first, then the strand gaps and notes, the dot-bracket
(editable), the kissing loops and the locked regions with a keep box each, and the quality
table. A declined loop is cleared from the dot-bracket, and a declined lock is passed as
`unlock` (`import::options_with`). **Re-import with these choices** therefore writes what
`rnatwine import --dot-bracket ... --unlock ...` would. **Open design** opens the folder
written, and is offered only once the choices shown are the ones written. **Write pyFuRNAce
.json** beside it, offered on the same terms, writes the design's pyFuRNAce blueprint
(below). So does the same button on the Export step while an imported design is open, with or
without a relax.

## pyFuRNAce blueprint (`rnatwine-run/src/blueprint.rs`, `python/pyfurnace_blueprint.py`, `python/pyfurnace_rows.py`)

```
rnatwine pyfurnace-json <imported design> [--out FILE.json] [--python PY]
rnatwine pyfurnace-json <design> --coords RELAXED.dat [--out FILE.json] [--python PY]
```

The blueprint is an imported design written as a pyFuRNAce `.json`, to open and edit in
pyFuRNAce, with its kissing loops as pyFuRNAce kissing-loop cells. pyFuRNAce's own reading of
a structure (`Origami.from_structure`) keeps the stems but turns every kissing loop into plain
strands. The blueprint runs with the user's pyFuRNAce, found as Adjust finds it (`--python`,
`RNATWINE_PYFURNACE_PYTHON`, conda, PATH), and needs the import manifest for the loops and
their classes. A pyFuRNAce design has its own `.json` and is refused.

1. **Rows.** The design is drawn one row per coaxial stack (`pyfurnace_rows.py`).
   - RNAtwine finds the stacks from its build of the imported design, as a relax sees them
     (`blueprint::stacks`). They are the helix segments, the segments stacked end to end
     (`coax_links`, with a bKL's projecting helix set apart), and the segments joined through
     a kissing loop (`kl_bridges`). Each loop is marked formed when its widest kissing pair is
     within `UNFORMED_CLASP_NM` = 1.5 nm in the input (`clasp_gap_nm`).
   - Only a formed loop joins two stacks into one row, whatever its role. A bundle whose
     clasp is open in the input is therefore drawn split at the clasp, into rows at the top
     and bottom.
   - A stack that is not a simple path is cut into paths (`prune_to_paths`). Such a stack has
     a short segment at a four-way junction found stacked both on its own helix and across the
     crossover. Each such segment keeps the two neighbors on its two ends whose helix axes are
     most parallel, and a ring is opened at its longest link.
   - Two segments the secondary structure joins across an interior loop or bulge are drawn in
     one row with the unpaired letters between them, where neither end is already stacked (an
     aptamer stays on its helix's row). A stack whose segments cannot all continue one another
     is split into rows where one of them faces back.

   A row's stems are `Stem` cells, each oriented so the top line runs 5'->3' left to right.
   The orientation comes from the strand walk, and from the facing ends' geometry where the
   strand is silent (a one-pair segment's two ends are the same pair). Every junction and row
   end is a drawn cell giving what each line does there. A line can continue with its unpaired
   letters, turn onto the other line, end, or leave the row. A turn is a hairpin loop, drawn as
   a `KissingLoop180` / `KissingLoop120` half when it is one, and as a `KissingDimer` when
   both halves of a formed 180KL meet in the row.

   Rows are left-aligned, so every exit's column is known. pyFuRNAce joins strand ends
   between consecutive rows in left-to-right order. Where the order differs, or a strand
   returns to its own row, a routing row of crossing strands goes between them. A strand
   between rows that are not consecutive passes down a bus of vertical cells at the right end
   of each row between. Rows are ordered to keep connected rows close (a spectral order, then
   adjacent swaps), and crossings are left unminimized. In a row with a `KissingDimer` (five
   lines), the drawn cells are padded to its height. pyFuRNAce carries a corner on to a taller
   row's edge, but drops a strand that ends crossing a backbone there. Cells drawn here have
   pyFuRNAce's autopairing off, and their pairs are the `Stem`s'.
2. **Fallback.** The stems (the `()` pairs alone) are laid out by `from_structure`,
   pyFuRNAce's own drawing, in four cases: RNAtwine could not find the stacks, the rows cannot
   be drawn, their file fails the checks (step 5), or they leave out more loops than this
   drawing does. The report says why (`layout`, `layout_note`). The fallback may order the
   strands its own way, and each is matched to the design's by its letters. Where the drawing
   rewrote letters (it puts S or K in short stems of undesigned N pairs), the stem's strands
   are given the design's letters back.
3. **Loops,** in the fallback. A hairpin half becomes a `KissingLoop180` / `KissingLoop120`
   cell in place of its loop's cell and cap, facing the way the loop runs. A hairpin half is a
   180KL's or 120KL's, or a bKL's hairpin half, whichever of its two halves fills a 9-nt
   hairpin loop. Flank letters other than pyFuRNAce's `AA...A` are kept, with that cell's
   autopairing off so pyFuRNAce leaves them unpaired across the loop. A bKL's strand half
   becomes the pairing carried by the layout's cell for that strand, as pyFuRNAce designs draw
   a bKL's branch, with its partner's energy. A loop with a half that cannot be written
   (another class, a half the layout splits between cells) is left out whole and listed,
   never written half. The rows drawing follows the same rules: a bKL's strand half is the
   pairing carried by the drawn cell of its strand.
4. **3D.** Every cell carries its nucleotides' frames from the design's `.dat` (position, a1,
   a3), each frame made orthonormal first with positions kept. Each strand's dummy ends (where
   pyFuRNAce joins the next piece) carry the frames of the nucleotides before and after it on
   the design's strand. Every cell's coordinates are locked, with `ss_assembly` off. pyFuRNAce
   joins a piece by moving it so its dummy end lands on its neighbor, and here every such move
   is the identity, so pyFuRNAce's 3D is the design's however the blueprint is drawn. Without
   this, its 3D from the drawing is a long rod with single-strand linkers (8.95 to 60.04 nm
   RMSD to the import on three designs). A configuration's a1 and a3 as written may be off
   orthogonal by 1e-3. Carried as they were, that added up over the joins to 0.017 nm on a
   4,251-nt design, hence the orthonormal frames.
5. **Check.** The file is read back with pyFuRNAce and written only if four checks pass. It
   must have the design's strands, its stems exactly, and exactly the loops written.
   pyFuRNAce's own 3D export of it must lie within 0.01 nm RMSD (after superposition) of the
   design, with every a1 within 0.999.

**Tall rows** (`--tall-rows`). A row is drawn at three lines unless it holds a taller cell.
pyFuRNAce carries a corner on to a taller row's edge but drops a strand crossing it there. A
loop swapped in pyFuRNAce for a kissing-loop half (`KissingLoop120` or `KissingLoop180`, four
lines) therefore cuts every strand that crosses that row's top edge. On 7EZ0 each of two such
swaps cut the strand in two (119 + 270 nt and 386 + 4 nt), and pyFuRNAce gives no warning.
With `--tall-rows` every row is drawn at the height of a row holding a `KissingDimer` (one
line above and below its cells), and the same swaps keep one strand. The drawing is otherwise
the same, and the 3D check holds (0.0000 nm). Use it for a blueprint that will have kissing
loops installed.

**Cells drawn in pyFuRNAce between carried cells** (`model::cell_seat`). pyFuRNAce places a new cell by its join to one neighbor, and a carried
cell's dummy ends are the import's nucleotides on either side of it rather than the new
cell's. A loop swapped into a carried stem therefore lands as if its first nucleotide were the
old loop's, and its other end can miss the stem. On 7EZ0, the P6b loop swapped for a
`KissingLoop120` half was drawn with its ends 0.87 and 2.24 nm from where it expects the stem,
and with a 2.33 nm step into the stem's 3' strand.

When RNAtwine reads such a design, it moves the untagged cells whose strand ends bond to
carried nucleotides; cells bonded to each other move as one. Each such cell is moved rigidly so
the frames it expects at those ends (pyFuRNAce's dummy ends, read from the `.json`) fit the
carried nucleotides, on position and stacking normal. The fit leaves out a1, since an
imported nucleotide's a1 follows the import's base frame (25° off antiparallel across the P6b
closing pair, against 0 for pyFuRNAce's own pairs). The cell keeps its shape. It moves only
when two or more ends bond to carried nucleotides and one misses by more than 0.1 nm
(`SEAT_TOL_NM`), and only if it was drawn as one rigid piece of its declared frames. The move
is kept only if it shortens the longest of its join steps, and the report's `layout repair`
line says what moved and by how much. On the 7EZ0 edit the P6b loop turned 138° (up to 2.09
nm), and its join steps went from 0.46/2.33 to 0.82/0.68 nm, the steps pyFuRNAce draws for the
same cell on its own stem (0.82/0.67 at P9.2). The relaxed monomer stays 0.283 nm C1' RMSD from
7R6N (0.282 as drawn), with the P6b stem 0.24 nm from it. Re-lettering the stem in pyFuRNAce
instead closes the step by rebuilding the stem, which turns it 49° from 7R6N (0.74 nm, 0.311
overall).

The blueprint is written to `<name>_pyfurnace.json` by default, never to `<name>.json`.
RNAtwine reads that file as a pyFuRNAce drawing of the design, which this layout is not.

**Relaxed coordinates** (`--coords`, and **Write relaxed pyFuRNAce .json** on the Results
tab). Another configuration of the design, such as a relax's `--write-dat`, is carried
instead of its own (`blueprint::write_with_coords`). An import is drawn as above, its stacks
still those of the imported design. A pyFuRNAce design keeps its own drawing: its own `.json`
is read, every cell is given the new coordinates, and the file is checked as in step 5
against that file's own strands, stems and loops. The output goes to
`<name>_relaxed_pyfurnace.json` by default. The configuration must be the design's length, so
an assembly's relax, which holds several copies, is refused. A pyFuRNAce design's Dovetail
crossovers are strands without nucleotides that keep the join frames of pyFuRNAce's own
build. Those are cleared when coordinates are carried, since kept they move every piece after
them (8.7 nm RMSD on a 720-nt design carrying its own configuration, and 0.000 without).

Two designs' relaxes and three designs' own configurations (up to 31 loops, with Dovetails,
`KissingDimer`s, drawn bKL cells and aKLs) were carried through their own `.json` within
0.0000 nm. The dev test `run_blueprint` carries a deformed configuration (moves up to about
1 nm) through three designs' own `.json` and an import's rows.

Of 27 imports (21 designs, 180 to 15,888 nt, from PDBs and from oxRNA configurations; 501
180KLs and 11 bKLs), each was drawn as rows with every loop written and none left out. Each
had pyFuRNAce's 3D export within 0.0000 nm of the design, in up to 8 s, and none fell back.
Routing rows ran from none (flat tiles and bundles) to 10 (the 15,888-nt design). The dev test
`run_blueprint` writes four designs imported from their oxRNA configuration alone (one with an
undesigned sequence, and 7 bKLs among 21 loops in another) as rows. It writes two more without
their stacks, to hold the fallback to the same checks. Every import so far lacks a 120KL and
an aKL. The 120KL cell is checked on a drawn hairpin pair only, and an aKL is left out.

A design that comes from pyFuRNAce keeps its own `.json` throughout (Adjust replays its edits
through pyFuRNAce on it), so only imports are drawn this way.

## Locks (`import.rs`, `rnatwine-core/src/io/locks.rs`)

A region that no stem, loop or known motif explains is locked at its imported geometry:

- **Cores (`--cage cores`, the default).** Every unpaired nucleotide that H-bonds or stacks
  hold in place is locked with what holds it, whatever the size of the cluster: a bulge
  stacked on its two helix ends, a tRNA's D and T loops on each other. These are the rigid
  clusters of the interaction network ("Interaction caging" below, with both of its
  thresholds at 1), which class each contact as an H-bond or a stack. A close contact that
  passes neither test locks nothing: the strands of the 7JQQ three-way junction sit 2.5-2.8 Å
  from their partners with the donor-acceptor line 51-77° out of the base plane, no helix of
  that junction is H-bonded or stacked to another, and the junction is left free to pivot.
  Library loops and connector sites, each half's
  unpaired run with its flanks, take no part: they are their templates' and the
  joins'. A stack of one helix on the next is not locked. The model stacks it as a coaxial
  seam (docs/physics.md), so it stays coaxial and keeps the twist freedom measured at such
  stacks. On the 1SER tRNA core the scheme gives two interleaved locks of 18 and 9
  nucleotides, the D and T loops with the stem ends and the two variable-arm nucleotides they
  hold; on 7JQQ chain K eight locks over 41 of 123 nucleotides, none of them joining two
  helices of the three-way junction.
- **Unknown motifs.** Bases in contact (heavy atoms within `LOCK_CONTACT_A`, 3.6 Å) form
  clusters where the pairs leave the contact unexplained and at least one side is unpaired.
  Under `--cage contacts` a cluster with at least `LOCK_MIN_UNPAIRED` = 9 unpaired
  nucleotides is locked, and no smaller one. That is one
  more than the largest cluster in the four deposits (8, 7PTK), whose motifs (tetraloops,
  crossovers, kissing loops) the model describes.
- **Ligand pockets.** Nucleotides within `LOCK_LIGAND_A` = 4.5 Å of a small molecule (two or
  more heavy atoms; a lone ion is not a pocket), their pair partners, and the clusters they
  touch.
- **Crossing pairings no loop takes** (`crossing_locks`). A crossing helix qualifies when it
  is too short to be a loop (fewer than `LOOP_FROM_FRAMES_MIN_BP` pairs) or was released as
  fitting no kissing-loop class. It must have at least `LOCK_CROSSING_MIN_WC` = 2 consecutive
  Watson-Crick pairs, drawn by the structure's frames, and must not already be locked whole.
  - Its pairs are a pairing between unpaired runs that no stem holds, and its contact
    cluster can fall under the unpaired count above. Tetrahymena P14 (7EZ0, 7R6M), G44-C170
    and C45-G169 between L2 and L5c (design indices 22-23 / 147-148 of a 7EZ0 import), was
    dropped that way, leaving its nucleotides free and the P2 arm unrestrained.
  - A loop is the wrong place for it, because the library's classes are four pairs and more
    and the pairing has no kissing-loop context. It is held as P13 is: released, then locked
    where the structure has atoms. The lock is its two runs, whole, and their closing stem
    pairs (17 nt for P14, U43-A172 with it), and its contacts are its pairs.
  - A lock it shares a nucleotide with takes it in, and the contact locks are otherwise left
    as found. The report lists every crossing helix not taken as a loop, `locked` or `free`.

Each lock also takes every unpaired run it touches, whole, so a nucleotide flipped out of the
contacts is still held. It also takes the paired nucleotides flanking those runs, so it meets
the model only at its stems and keeps its orientation to them. `<name>.locks.toml` lists the
locks. To free one, decline it at import. `--unlock FIRST-LAST` (or one index; repeatable)
declines every lock holding any of those design indices, and the note line names what was
declined. Deleting its entry from the file after import does the same until the next import.
The core reads the file into the same form as a pyFuRNAce export's motif cells, so
`model::motif_lock` cages them unchanged. Their geometry is measured rather than drawn, so the
drawn-motif check (`model::motif_check`) is skipped for them, since real non-helical steps
and stacks fall outside the ideal duplex's bands. A pyFuRNAce export beside a design wins over
a lock file.

At export (`place::place_graft`, after the stack and loop units and before the loop and
linker passes), a locked cell's unpaired residues are placed from their imported atoms
(`<name>.locked_atoms.pdb`). They are carried rigidly by the superposition of the cell's
sites from their imported to their current positions. A ligand's contact residues and their
partners are placed the same way even though paired, since the ideal helix would push them
into the ligand. Their bases land exactly, and backbone closure then bends the first and last
residue of each run to meet the rebuilt stems. Steric relief holds grafted residues fixed
(`relief::relieve_holding`) and moves the rest around them, since it is blind to the ligand.
On the test tile this keeps the ligand clear (no ligand-RNA heavy-atom pair under 2.2 Å) and
within 0.13 Å of its place in the pocket through a relax.

### Locks through a pyFuRNAce edit

A blueprint tags every cell with an `rnatwine` attribute (`pyfurnace_blueprint.py`,
`tag_cells`). Per strand, in the strand's own order, the tag gives each nucleotide's import
index (`nt`) and letter (`seq`), its lock (`lock`, -1 for none), its position in the import's
own configuration, nm (`nm`), and the import indices it holds a lock contact with (`with`). It
also gives every lock's site count (`sizes`). pyFuRNAce writes a motif's extra attributes into
its `.json`, sets them back on reading, and keeps them through `copy()` and re-sequencing. The
locks therefore travel with the cells whatever an edit does to the numbering. The blueprint is
refused if pyFuRNAce fails to read the tags back.

When a pyFuRNAce design's `.json` is read (`io::pyfurnace_json`), the tags are gathered into
one measured cell per lock: its sites at the cells' new indices, its rests the import's
positions, and its contacts as declared pairs. Those cells are caged first and without the
drawn-motif check (`MotifCell::measured`), and a drawn cell over the same nucleotides is
skipped. What an edit did is reported per lock:

- A lock with any cell that pyFuRNAce resized (its strands no longer match its tag) is
  dropped whole, since a length edit inside a measured region changes the contacts it holds
  (`CARRIED_LOCK_SURVIVES_RESIZE`). RNAtwine's own Adjust refuses such an edit outright.
- A cell replaced or removed carries none of its sites.
- A nucleotide tagged in two cells (a copied cell) is dropped as ambiguous.
- Re-lettered sites are carried and counted.
- A lock left with fewer than `CARRIED_LOCK_MIN_SITES` = 3 sites is left uncaged.

The 7EZ0 blueprint carried back beside its own import gave the lock file's cages exactly (5
locks, 215 nt, 10,748 edges, E 0.010541 against 0.010542). After three edits through
pyFuRNAce's API (9 letters of a locked strand changed, a locked stem lengthened by 2 bp, an
unlocked one by 3), the four untouched locks were caged and lock 1, whose stem was
lengthened, was dropped. A native edit of such a design writes the carried locks to its lock
file with `measured = true`, so they stay measured.

## Imported helices (`rnatwine-core/src/model/idealize.rs`)

When a design with imported coordinates is read (`CaseInputs::read`), every paired region of
the imported coordinates is made a helix and placed on the ideal duplex the drawn designs use.

- **Why.** Imported coordinates carry base-level scatter (rung length sd about 0.05 nm, twist sd
  about 1.3 deg per step). The axis-bend comb reads it as 5-9 deg/step of curvature, above
  `CURV_CEILING_DEG`, so the term dropped nearly every window of an imported stem and the stem
  ran on the truss alone. In the duplex calibration (40-160 bp) an imported stem read 22-24 nm
  of persistence length as read and 55.5-56.4 nm idealized, within 0.2 nm of each other from
  0.03 to 0.10 nm of site scatter.
- **Which nucleotides.** Every nucleotide of a design with an import manifest
  (`<stem>.import.toml`), and the nucleotides of a pyFuRNAce blueprint's cells that carry an
  import's tag (`Export::carried_nt`). A run with none of them is left alone, so a design drawn
  in pyFuRNAce is unchanged (checked bit for bit on the drawn library designs).
- **Runs.** A cWW run is `MIN_RUN_BP` = 2 or more consecutive stacked canonical pairs (A-U,
  G-C, G-U), joined by covalent steps on both strands. The runs are the design's own and the
  ones the import annotator (`infer::frame_pairs`) finds on the imported coordinates that the
  design does not declare: pseudoknots (Tetrahymena P13, P14 and P7 in 7EZ0/7R6M designs), PX
  cohesion pairs (8BTZ, 8BU8), and kissing-loop helices no library template covers. Added runs
  join the design's pairs and get a stem's terms. A nucleotide of a declared kissing loop is in
  no run, so a library loop keeps its own cage and template.
- **Locks.** A lock keeps every nucleotide (measured cells and drawn cells the exporter could
  not infer a pairing for; a drawn stem cell is no lock). The ones that lie in a run are caged
  where the run is placed (`place_lock_sites`), so the cage braces the helix ends against the
  nucleotides they contact; every other lock nucleotide keeps its imported coordinates. A lock
  that gave its paired nucleotides up to the helices held only its unpaired ones, and a stem
  hung from it by one backbone step.
- **Placement.** A run that already fits the ideal duplex within `DRAWN_FIT_RMS_NM` = 0.005 nm
  is kept as read. A run of at most `WINDOW_BP` = 11 pairs is placed as one rigid ideal duplex;
  a longer one through every 11-pair window, each pair's frame the weighted mean of its windows'
  frames (quaternion average, triangular weights). Base-level scatter goes; a bend at the scale
  of a turn and above stays. Each pair is placed whole, `a1` along the pair and `a3` along the
  helix axis as pyFuRNAce draws them.
- **Connector tails.** A connector site (a loop or sticky end the design leaves for another
  copy to pair) that is a single-stranded tail is placed on the continuation of the helix it
  leaves (`place_tail`). A tail follows or precedes the end pair of a run on its own strand,
  and its strand runs from there to its end without pairing again. The ideal duplex is fitted
  on the run's last `TAIL_FIT_BP` = 3 pairs as placed and continued one pair per nucleotide;
  each nucleotide of the site takes the site and orientation its strand has there. Nucleotides
  beyond the site (a flap) move with the site's far end and keep their orientation. A duplex
  join between copies pairs the tail into a helix stacked on that run, so a tail read off the
  continuation builds a bend into the join: the tails of the 1SER tRNA units sit 0.22 and
  0.32 nm off it as imported, and in the TO1-2 antiprism the eight stacks of a variable arm on
  its tail duplex (four joins) relaxed at a median bend of 26.4 deg with them and 1.7 deg with
  the tails placed (same lock files). A site with a lock
  nucleotide, a site inside a loop or between two helices, and a site of a drawn design are
  left as read. The placement is made when the design is read, so a design folder needs no new
  import.
- **Junctions a lock holds.** A crossover step with a lock nucleotide at either end, or a
  nucleotide of an added run, rests at its built length rather than `CROSSOVER_REST_NM`, and
  the junction it joins takes no crossover-family record (term_reference.md, "natural
  junctions"): the structure shaped that junction (see physics.md, "Imported stems are
  idealized"). A lock nucleotide counts on a helix or off it. The steps of an imported
  natural junction (three or more stems around unpaired nucleotides) keep their built length
  too, whether or not a lock holds the junction (`natural_junction_nts`).

The report's `motif lock` line gives the counts, for example on the Tetrahymena monomer
(7EZ0): 24 cWW runs, 3 added (all crossing), 238 nt moved (rms 0.101 nm, max 0.394 nm), 98 lock
nucleotides caged at their idealized positions. A placed tail is named there too, for example
`1 single-stranded connector tail(s) placed on their helix's ideal continuation (119-124; moved
up to 0.220 nm)`.

## Interaction caging (`--cage interactions`; `import.rs`, `rnatwine-pdb/src/contacts.rs`, `rnatwine-core/src/analysis/rigidity.rs`)

`contacts` (above) locks a cluster of base contacts whole. Under
`interactions` and `cores`, the locks follow the interaction network: a motif is held where its contacts
make it rigid, and left to the model where they leave it flexible. Library loops are left
alone. A loop the import classifies keeps its template cage, and the unpaired runs of its
halves (flanks included) take no part. The locks are ordinary `<name>.locks.toml` entries,
caged by `model::motif_lock` as before, so everything downstream of the import is unchanged.
The manifest's summary says `cage = "interactions"`.

1. **Contacts.**
   - H-bonds are counted between N/O atoms of different nucleotides within `HBOND_MAX_A` = 3.5 Å, with both antecedent angles at least `HBOND_MIN_ANTE_DEG` = 90°. A base atom's
     donor-acceptor direction must lie within `HBOND_MAX_ELEV_DEG` = 45° of its base plane.
     Without that test, the face-to-face ring N/O of stacked bases (133-215 such pairs per
     deposit at 3.3-3.5 Å) read as H-bonds.
   - Each contact is classed by the groups it joins: base, 2'-OH, O4', and phosphate (the
     phosphate oxygens and the O3'/O5' esters). Contacts with a phosphate oxygen are kept in
     the list but left unused, because at 4-6 Å they follow the modeler's backbone. Far 2'-OH
     H-bonds number 6-9 per 100 nt in the cryo-EM deposits against 34 in P4-P6 at 2.5 Å, and
     base-phosphate contacts 0-1 against 7.
   - Stacks: ring centroids within `STACK_MAX_A` = 5.0 Å, normals within
     `STACK_MAX_ANGLE_DEG` = 30°, and lateral offset within `STACK_MAX_OFFSET_A` = 3.0 Å. The
     2.0 Å offset usual in the literature passes 26-32% of A-form strand steps in the deposits
     and at 2.5 Å alike. At 3.0 Å, 8 of the 14 strand steps of an ideal A-form duplex pass,
     which is why stems are held by their pair steps rather than their stacks.
2. **Rigidity.** Each nucleotide is one rigid body, and the (6,6) pebble game runs on bar
   counts (body-bar frameworks are generically rigid by count, Tay). An H-bond counts 5 bars,
   a hinge about the donor-acceptor axis as FIRST models it, and a stack 6. Each strand of
   a stem's pair step counts 6, and a covalent link 1, the one constraint a chain of five
   torsions transmits. A seam stack counts 3: two stem nucleotides stacked that are not a
   pair step, across a bulge or a junction. On 7PTQ, 5OB3 and P4-P6 (1GID chain A) the
   components equal an exact null-space decomposition with real geometry.
3. **Modules and locks.** An unpaired nucleotide outside library loops is anchored when it
   has a used contact with a non-neighbor, and stacked when it stacks at all. Anchored and
   stacked nucleotides form modules with those they contact or are linked to, joined through
   any stem pair they touch. A module of at least `LOCK_MIN_MODULE_ANCHORED` = 6 anchored
   nucleotides is split by rigid component. A piece of at least `LOCK_MIN_PIECE_ANCHORED` = 3 is locked with the stem nucleotides of its component that it touches, their partners,
   and every unpaired nucleotide between two of its sites. Ligand pockets are found as in the
   contact scheme and merged with any lock they overlap. `cores` runs the same steps with both
   thresholds at 1 and with the connector sites left out as library loops are; it makes no
   lock from base contacts alone.

The thresholds come from the test panel. The largest module in the cryo-EM origami deposits
holds 5 anchored nucleotides (7PTK), and the tetraloop-receptor dock of P4-P6 holds 7. On
that panel:

- 7PTQ, 7PTL, 7PTK and the HIV-1 DIS kissing dimer 2D1B get no lock, as by contacts.
- 8TVZ gets one of 29 nt, the iSpinach G-quadruplex core and the lower stem's terminal pairs
  (87-99, 270-285; by contacts 25 nt, 89-99 and 270-283). The upper stem, beyond the U42
  bulge, is a separate rigid component and stays free.
- 5OB3, the iSpinach crystal, gets the same core, 33 nt, its upper stem free because the step
  across the bulge is a seam stack.
- P4-P6 gets three. One is at the domain's 5' and 3' ends (103-108, 213-220, 253, 256-260).
  One is the A-rich bulge docked in P4, merged with P5c by a cobalt hexammine pocket. One is
  the GAAA tetraloop with its receptor's A-platform (223-224, 248, 250), merged with the other
  pocket.

The seam-stack count decides whether a free iSpinach can bend at its bulge. Welded (6), its
core and upper stem are one rigid component. The stiffness of that step is then the model's
own seam rule rather than a cage.

## Loops and single strands at export

`import` writes every residue outside the stems (loops, kissing-loop halves, junction and
single strands) as read, to `<name>.loop_atoms.pdb`, and a lock's residues to
`<name>.locked_atoms.pdb` (`rnatwine-core/src/io/side_atoms.rs`). Design index `i` is chain
`A + i / 9999`, residue `i % 9999 + 1`, which fits the PDB's four-digit residue field. The
first remark names the block. Files written before used blocks of 10000, which put residue
10000 of each block one column right (every design of 10000 nt or more), and they read as they
were written with that line skipped. These files keep the input's frame in PDB columns, so an
mmCIF input with a coordinate outside -999.999 to 9999.999 Å is refused before anything is
written.

At export, after the templates and the kissing-loop refit, each run of these residues is
placed from those atoms. It is carried by the superposition of its sites and two flanking
sites a side, wherever those sites still sit in the input's shape (`place::SOURCE_FIT_TOL_ANG`,
1.0 Å rms). A run that no template places is placed from them regardless. Before a relax
every run fits, so the pre-relax export keeps the input's loops, kissing loops included, as
drawn. After a relax, a run whose sites the relax reshaped gets the template the model shaped
them to (a relaxed 180KL's sites sit 3.0-3.4 Å from the input's). A residue whose atoms carry
another base than the design's sequence (an input read with `--sequence`) gets the design's
base on its own glycosidic frame (`place::retype_in_frame`). The placement line counts both:
`from input atoms` and `input atoms over templates`.

## Quality report (`rnatwine-pdb/src/quality.rs`)

Unless `--no-rebuild` is given, `import` ends by rebuilding the design at its imported
positions and printing one row for the input and one for the rebuild, over the same residues
in design order. The rebuild is `<name>_rebuild.pdb`, the pre-relax export in the input's
numbering. It is `<name>_rebuild.cif` for an mmCIF input, whose chain IDs and residue numbers
may overflow a PDB, or for a model wider than a PDB's coordinate columns hold. The columns:

- **links off**: O3'-P links within a strand more than 0.1 Å from the exporter's ideal
  (`place::O3P_IDEAL_ANG`, 1.60 Å), as a percent of those under 2.5 Å; **breaks**: those over
- **C3'-endo**: sugars with a pseudorotation phase from 342 round to 36°
- **clash/1k** and **severe**: heavy-atom pairs of different residues under 2.5 and 2.0 Å,
  the atoms either side of a phosphodiester link excepted
- **C1'-C1'** and **N1-N3**: medians over the design's pairs

The report then gives the C1' rms between the two after superposition. For an oxRNA
configuration only the rebuild row is printed. On four test structures the rebuild sits
1.2-1.4 Å C1' rms from the input, with no broken link and at most 0.5% off. Severe clashes,
input to rebuild, are 411 to 9, 34 to 8, 0 to 6 and 0 to 0. Where the rebuild's clashes lie is
unexamined.

**Untrustworthy inputs.** A rebuild that keeps more than `REBUILD_SEVERE_PER_1000_MAX` = 50
severe clashes per 1000 nt has helices drawn through each other, which the relax leaves
interpenetrated. `import` then prints `UNTRUSTWORTHY INPUT` under the table, and the app shows
it in the import panel. The manifest's `[rebuild]` table records `severe_clashes`,
`residues`, `severe_per_1000` and `untrustworthy`, and every later `relax` of the design
prints the warning before it solves (`import::untrustworthy_input`). Clean rebuilds of designs
and deposits read 0-13 per 1000 nt, and the one ROAD build that interpenetrates reads 529.

**Which helices.** Under the table `import` also names the parts of the coarse model drawn
through each other: every hard contact (under `CLASH_HARD_NM`, the report's own exclusions;
0.26 nm since P8d, 0.45 nm before) grouped by the stems it joins, each stem by its two strands'
ranges, or by a run of unpaired nucleotides (`report::hard_contacts_within`,
`Comparison::coarse_contacts`). At the 0.45 nm line the ZigZag-B-2X design (an RNAbuild import)
read 83 at its drawing (`validate`), 30 of them between stem 157-177/185-205 and stem
239-249/259-269.

## Source numbering (`rnatwine-run/src/source_numbering.rs`)

`export-pdb --source-numbering`, and `relax --pdb ... --source-numbering`, write the input's
chain IDs, residue numbers and insertion codes back (from the manifest's `origin`). They also
append each ligand (`<name>.ligands.pdb`), carried by the superposition of its `carry_by`
sites: its lock's sites, the frame its grafted pocket uses. The pre-relax rebuild stays in the
input's frame, so it overlays the input directly, while a relaxed model needs a
superposition. A PDB refuses chain IDs longer than one character and residue numbers outside
four columns, so write `.cif` for those. A design imported from an oxRNA configuration has no
input numbering (its `origin` entries are `config N`), so its exports keep their own numbering
and the option has nothing to apply.

An assembly of an imported design is numbered copy by copy, a chain per copy
(`SourceNumbering::for_copies`). Copy 0 keeps the input's chain IDs, so it still overlays the
input residue for residue. Each later copy takes fresh IDs, one per input chain in the order
the input names them, drawn from `A`-`Z`, `a`-`z`, `0`-`9` past the IDs copy 0 holds, and keeps
the input's residue numbers. After 62 one-character IDs the pool goes on in two letters (`AA`,
`AB`, ...), which only `.cif` holds. Every ligand is carried for every copy, by that copy's
pocket from copy 0's built sites (the frame the ligand was read in), under that copy's chain.

## Manifest (`<name>.import.toml`)

The manifest holds the source and a summary (nucleotides, strands, pair source, template fit,
oxRNA-export flag, link lengths, `patched`). It holds the notes, the patches, and one table
per ligand (identity, atom count, `contacts`, `carry_by`). It holds one table per loop
(halves, sequence, source, drawn separation, input numbering), site, lock, connector
candidate (unpaired hairpin loops of a loop-half length), ambiguous sequence run, released
crossing helix and strand break. It also holds the input numbering of every design index
(`origin`) and, after the rebuild, `[rebuild]` (its severe clash count and whether that makes
the input untrustworthy).
