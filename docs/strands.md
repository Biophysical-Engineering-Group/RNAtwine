# Strand boundaries

A design exported as several molecules numbers its nucleotides continuously. The coordinate
file therefore gives the step from the last nucleotide of one molecule to the first of the
next exactly as an ordinary covalent step. Treating index adjacency as covalent connectivity
invents a bond at every boundary.

## Where the boundaries come from

`Strands::resolve` reads them, in this order.

1. **The topology file.** Its header's second field is the strand count, and it carries
   one sequence line per strand, so the lengths are read off the file. This is the
   authority.
2. **The dot-bracket.** Its `&` characters are separators rather than particles, so the
   index of the nucleotide after one is the count of real characters before it. When a
   topology is present, the separators are a cross-check, and a disagreement is an error
   rather than a silent choice between two readings. Without a topology, they are used alone.
3. **Neither.** One molecule.

A topology whose nucleotide count differs from the coordinates' is an error, and so is a
header whose declared strand count differs from its own number of sequence lines. In both
cases the two files describe different designs.

Both topology formats are read. The modern one gives one sequence line per strand. The
legacy one gives `strand_id base 3' 5'` per nucleotide, and a run of one strand id is one
strand. The legacy shape is tested for first, because its single-character base column
would otherwise read as a one-nucleotide sequence line.

## What a boundary cuts, and what it leaves

The rule is **covalent adjacency is cut; pairing-derived structure is kept.**

Cut at a boundary:

- backbone edges (`classify_edges`, and the topological relabeling over them)
- bending triples, which walk one chain per molecule
- the exporter's chain letters and `TER` records, one chain per strand
- the O3'-P backbone-defect measurement, the backbone closure pass, and the crossover
  linkage repair
- free-run splitting before linker and hairpin placement, and the 5'/3' anchors those
  passes take
- the all-atom relief pass's covalent link restraints
- the steric measure's sequence-neighbor exemption: two strands numbered consecutively
  are sequence-near and covalently unrelated, and exempting their contact would hide a
  real overlap
- the connector scan's expansion over unpaired runs

Kept across a boundary:

- rungs, cross-diagonals, helix segments, kissing-loop cages, coaxial seams, motif locks

A duplex may legitimately span two molecules, since that is what a multi-strand assembly is
made of. A pairing-derived structure that crosses a boundary is therefore a real interaction
and is left alone. A stack across a nick is still a stack.

## The inert case

A single-molecule design resolves to one strand starting at 0. Every boundary test is then
a constant: `is_covalent_step` is true everywhere, `same_strand` is true for every pair,
`chains()` is one chain, and `split_run` is the identity. A single-molecule design's model,
solve and export are unchanged by the strand logic.
