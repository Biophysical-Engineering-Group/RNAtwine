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
are the ones written.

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
`.cif` for those.

## Manifest (`<name>.import.toml`)

The source, a summary (nucleotides, strands, pair source, template fit, oxRNA-export flag,
link lengths, `patched`), notes, patches, one table per ligand (identity, atom count, `contacts`, `carry_by`),
and one per loop (halves, sequence, source, drawn separation,
input numbering), site, lock, connector candidate (unpaired hairpin loops of a loop-half
length), ambiguous sequence run, released crossing helix and strand break, and the input
numbering of every design index (`origin`).
