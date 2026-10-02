# Multi-copy assembly

A design meant to be used as several joined copies cannot say so in its own export: the
pseudoknot annotation names index ranges in one molecule, so a connector whose partner
lives in another copy is declared as if it folded back on itself. The `[assembly]` block
in a run config says what the export cannot.

```toml
[assembly]
copies = 2

[[assembly.join]]
a = { copy = 0, site = "4" }
b = { copy = 1, site = "8" }

[[assembly.join]]
a = { copy = 1, site = "4" }
b = { copy = 0, site = "8" }
```

`site` is the design's own pseudoknot key. `a` contributes the forward half of its
pseudoknot and `b` the reverse half, so the pairing runs antiparallel as the design's own
declaration does; the two ends may name different keys.

`copies` is any `N >= 1`. Nothing in the code knows a ring size: the per-copy turn is
`360 / copies` and how far a join reaches comes from the join list. No `[assembly]` block
is one copy with its pseudoknots as declared; `copies = 1` with every join inside copy 0
is the same thing written down.

Every config starts from the adopted flags, so a `[flags]` block names only what it
changes.

In the app the same block is edited in the Assemble tab (Tile / copies, Tube / sheet) and
can be saved per design as `<design>.setups/<name>.toml` ([app.md](app.md)).

## Kissing-loop roles

pyFuRNAce declares every kissing loop as two halves on one strand, whether the halves pair
with each other (a clasp, a lid) or with the matching half on another copy (a connector).
Nothing in the export tells the two apart, and closing a connector on a lone tile folds the
tile. So every declared loop has a role (`model::loop_roles`):

| role | meaning |
|---|---|
| `close` | the halves pair with each other on the tile: a closing restraint |
| `open` | left free: no closing restraint |
| `join` | a connector to another copy: free on a lone tile, joined between copies in an assembly |

Per loop, the role comes from, in order: the run's `[loops]` table (a config, or the app's
edits); the design's saved `<name>.loops.toml` beside its `.dat`; the `loop_roles_default`
flag. `"drawn"` (adopted) opens a loop whose halves are drawn more than 10 nm apart and
closes the rest; `"close"` closes every loop. The 10 nm rule stands in for a reachability
test the model does not have. A role naming a loop the design does not declare is refused.

A loop's role decides only what acts across its two halves. A loop left without a closing
restraint (`RelaxationCase::closing_loops` excludes it) gets no pairs, no cage, no bend
balance across the motif, and no capsule pseudo-segment or coaxial-chain link through it, so
its two stems repel like any others. Each half keeps its own braces whatever the role: its
motif's shape and its pose on its stem. Before 2026-09-29 the bend balance and the capsule
were built for every declared loop, and the bend balance pulled open loops' halves toward
each other (a default triangle's arms closed by a third).

```toml
[loops]            # in a run config, or alone in <name>.loops.toml
"1" = "close"
"2" = "open"
"3" = "join"
```

Every solve (CLI and app; lone tile, copies, lattice, growth) builds through one
constructor, `session::build_options`, so the rule is applied the same way everywhere. A
loop left open is reported as `KL left open` and is not counted in the `KL formed`
fraction. `rnatwine loops <design>` lists the loops, those needing a decision first;
`--role 1=close --save` writes the roles file.

**Join partners.** In the copies setup each joined site pairs, on the next copy, with
itself by default or with another joined site (`assembly_ui::Layout::partners`), so a
cross-site join is set up without writing the join list by hand.

## Joins through a loop that closes on its own tile

A kissing loop the tile closes on itself (halves drawn within `OPEN_LOOP_NM`, 10 nm, whether
drawn closed or a clasp the relax pulls shut) can still join copies: two copies swap partners, each copy's 5' half pairing the other copy's 3' half. The
placement fits the next copy's half onto the partner slot of the first copy's half, and for
such a loop that slot is filled by the first copy's own other half, so the fit alone starts
the copies on top of each other.

Instead each half's hairpin arm (the stacked stem from the loop back to where the pairing
or the stack breaks, usually a crossover) is turned 90 degrees about its stem base, both
arms toward one direction, before the copies are placed (`model::arm_swing`). The drawn
arms and eight directions around the loop axis (out of the tile's plane on either side, in
the plane on either side, and the diagonals) are each placed and scored by the contacts
they start with, between copies and between an arm and its own tile; the fewest wins.
Only the start moves: the rests are the drawn ones, so the arms' hinges pull back toward
the drawing and the relax sets the angle. A copy that keeps such a loop closed starts with
its arms as drawn. The report's assembly block names the direction and every candidate's
count. When a loop's halves do not sit in two separate hairpin arms, the copies start as
the fit places them and the block says so.

### A dimer joined to itself through one loop: the facing placement

A two-copy assembly whose two joins both go through the same loop, one each way (copy 0's
loop to copy 1's and back), STARTS facing (`assembly_facing`, `facing_site`). On a single
copy, `u` is the line from the loop's forward half to its reverse half and `c` their midpoint;
`n` is perpendicular to `u` and points from the tile's centre out through `c`. Each half's
hairpin arm turns `FACING_SWING_DEG` = 45 degrees about its stem base, away from the other
half along `u`. Copy 1 is then copy 0 turned 180 degrees about `u x n` through `c + n d / 2`:
each half faces the other copy's complementary half, `d` away, in the loop's isomer.

Only the start is placed so. The build, its rests and the per-copy reference come from the
join fit above, as for any assembly. The facing start is cut from its own single copy
(`session::facing_copy`), relaxed with the joined loop formed, in its drawn isomer and with
its junctions as drawn: `u` is read on the monomer, and the facing pose itself makes the
isomer pairing, so a copy turned for `clasp_isomer_other` would be turned twice and a
junction-state pivot that opens the loop would fight it. Every junction state starts from
that copy; the state's pivots act in its rests.

The offset `d` (`assembly_facing_offset_nm`) is chosen by relaxing from each of 3, 4 and 5 nm
(`FACING_OFFSETS_NM`) and keeping the lowest final energy, without reference to any deposit;
the report lists all three. A supplied start replaces the placement and skips the search.

### Clasp isomers across a join

A join through a loop named in `clasp_isomer_other` places the partner copy from the other
isomer's interface: the motif's partner half turned 180 degrees about the loop duplex's axis.
The single copy the copies are placed from is relaxed from the named clasps' turned hairpins,
so every copy carries that isomer. On the barrel dimer deposited as 9ZCC the drawn isomer puts the barrels
11.7 nm apart at 85 degrees; the other isomer puts them 10.4 nm apart at 45 degrees, against
9.9 nm and 31 degrees in the deposit, which is a twist-corrected variant of the modelled tile.

## Junction stacking states

Four helix ends meet at a four-way junction, joined around it by four strand steps; two of
the steps stack (the helices continue coaxially across a nick) and two cross over, and the
drawing fixes which. The junction can stack the other way: each helix hands its stack to the
neighbour across a crossover, so the stacked steps become crossovers and the crossovers
stacks. Every helix end stays stacked; the junction pivots. A copy joined through a loop on
one of the junction's arms can favour the pivoted state, which the drawing never shows.

`model::junction_state::pivot` builds that state from the drawn junction's own geometry:
going around the junction in strand order, each helix end takes the pose its predecessor
(`turn = 1`) or successor (`turn = -1`) had in the drawing, and one rigid motion returns the
anchored helix (the largest piece) to its place. Every stack and crossover of the pivoted
junction then has exactly the drawn stack and crossover geometry; nothing is fitted. The
pivot is applied to the drawing before any rest is read, so the whole model is built on the
pivoted state as it is on the drawn one. Only a terminal junction pivots: its three moving
pieces are unbranched stem-loops carrying no other junction. Kissing-loop pairs are left out
when the junctions are found, since they would join the pieces a junction separates.

`assembly_junction_states` chooses when every state is tried:

- `"dimers"` (adopted): two-copy assemblies;
- `"all"`: every assembly of two or more copies that is not a lattice;
- `"off"` (the legacy set): every junction as drawn.

When it applies, each terminal junction whose moving pieces carry a joined site is solved
drawn and pivoted (both turns when they differ), every combination, and the lowest-energy
converged solve is kept. There is no cap on the number of states. The assembly block lists
every state with its energy and gradient ratio and marks the one kept; a state whose solve
stalls is never kept while another converged. Each state runs both stages of the relax (the
final crossover stage included), so the search runs once.

A junction whose pivot would open a loop the drawing closes within a copy (the loop's two
halves in pieces the pivot moves apart, `junction_state::closed_loops_split`) is kept as
drawn and not searched; the notices name the junction and the loop. The drawn stacking is the
one the design means, and a state that breaks a closed loop is not one it folds to, so these
states only cost solves. `[[assembly.pivot]]` still names any state to solve. Separately, after the copies are placed, the assembly
block lists every loop the drawing closes within the tile (widest kissing pair within
`UNFORMED_CLASP_NM`) that is open in a copy's rest geometry or its start, with both
distances; such a loop must travel to close.

## Starting from given coordinates, and scoring without a solve

`rnatwine relax --start X` relaxes from `X` (a run file's exact positions, an oxDNA `.dat`,
or a positions file; an assembly's copies one after another) instead of the built geometry
or the placed copies. The model is built from the design exactly as without it, so the
energy minimised is the same; a supplied start is not turned for `clasp_isomer_other`. The
start's path and an FNV-1a digest of its bytes are printed and written to the relaxed
`.dat`'s provenance sidecar.

`rnatwine score --coords X` builds the same case (an assembly's one-copy reference solve and
placement included, in the junction state its `[[assembly.pivot]]` names, the drawn state
otherwise; the search is not run) and evaluates `X` under the model the relax's last solve
minimises (`pipeline::score_at`: the clasps at full stiffness when the fold restores them).
Nothing moves. A relax's own positions score at its energy to the bit; a `.dat` holds 6
decimals, so its score agrees to about 1e-5. A structure the model has not relaxed (a
deposit) scores high on local deviations from the ideal helices alone, so a score compares
arrangements only between geometries relaxed in the same model.

The conformers are independent solves and run side by side (`junction_state_workers`; 0,
adopted, chooses with `session::conformer_workers`): one at a time for an assembled model of
4000 nucleotides or more, whose every solve already spreads its terms over several threads,
and below that up to half the cores the machine reports, never more than there are
conformers. The kept result does not depend on how many run at once. Memory is not the limit
(about 15 kB per nucleotide per conformer).

`junction_state_cut` (3, adopted; 0 solves every one) abandons a conformer whose energy at the
end of the rigid-body drive (`dom_bend`) exceeds that many times the lowest there among it and
the conformers before it in the search's order. It waits for those, so which are abandoned
depends on neither timing nor the worker count. An abandoned conformer is listed with its
ratio and never scored. The checkpoint and the ratio come from two dimer searches (12
conformers, 2026-09-29): at the end of the drive the kept conformer was the lowest in both;
four were abandoned, at 15.5x, and the worst of the rest sat at 2.8x. Earlier checkpoints
misrank (at the end of the staged relax one kept conformer sat 2.4x behind), and a relax's energy only falls, so no conformer can be proven worse mid-relax: the
cut is a margin, not a bound. Without `dom_bend` no conformer reaches the checkpoint and every
one is solved.

A single state is named with `[[assembly.pivot]]`, which solves only it:

```toml
[[assembly.pivot]]
steps = [474, 505, 542, 566]   # the four strand steps, by the 0-based 5' nucleotide of each
turn = 1                       # optional; 1 (the default) or -1
```

## Refusals

Read at config load, so a contradictory block never reaches a solve:

- `copies = 0`
- a join naming a copy the run does not have
- a join whose two ends are the same site of the same copy
- one `(copy, site)` supplying the forward, or the reverse, half of two joins: a loop
  has one partner
- `copies > 1` with no joins (several unconnected copies are not an assembly)
- `[assembly.lattice]` together with `[[assembly.join]]`
- an odd `rows` for a closed tube
- an unknown key anywhere in the block
- an `[[assembly.pivot]]` with other than four distinct steps, a `turn` other than 1 or
  -1, or together with a lattice

A join naming a pseudoknot key the design does not declare is refused when the model is
built, where the design's key list is in hand to name in the message; so is a pivot whose
steps are not a terminal four-way junction of the design.

## What is built

Each copy is a separate molecule, so copies are strands: no backbone edge, bending
triple, exported chain or O3'-P measurement crosses between them ([strands.md](strands.md)).

For each copy the coordinates, pairing, pseudoknot list, dot-bracket, strand boundaries
and design export are replicated at that copy's index offset. Then, for each join:

- the intra-copy pairs of both named pseudoknots are removed from the copies that name
  them, so a joined site is never also closed internally;
- the inter-copy pairing is added as a kissing loop of the same length, keyed
  `<site>#<copy>-><site>#<copy>`;
- the joined sites' brackets are cleared from the replicated dot-bracket, which cannot
  name a partner in another copy. The pairing travels on the loop list instead.

The cage, register template and formed test come from the motif-library entry the loop's
length selects, so a joined site is restrained exactly as the intra-copy loop it replaces.
`assembly_join_duplex` (off) forces the plain A-form duplex register on every join instead
of choosing it by arm type; `assembly_palindromic_sites` lets a join name a half-declared
loop whose own sequence is self-complementary.

## Placement

Copies are placed from the join geometry. Nothing in the construction knows a ring size,
an axis or a radius, and nothing assumes the assembly closes.

`assembly_reference` chooses the single-copy geometry copies are placed from: `"relaxed"`
(adopted) is one copy relaxed under the same flags with its joined sites unrestrained,
its own loops closed; `"built"` is the drawn coordinates. Either way the copies are built
from the drawn geometry, so every rest length is the drawn one, and the transform from the
geometry not in force is reported beside the one in force.

Copy 0 keeps its coordinates. The walk repeatedly takes the first join in declaration
order with exactly one end placed and carries the other copy:

- the motif entry the loop length selects supplies a register template, both halves in
  one frame (half I then half J, `2 * n_bp` rows, `J(k)` pairing `I(k)`);
- the donating half of that template is superposed on the donating loop as drawn, which
  puts the template in the world;
- the receiving half, read off the same frame, is where the partner belongs;
- the moving copy is the rigid fit of its own loop onto those points.

With `assembly_place_all_joins` (adopted) every join between the moving copy and any
placed copy enters that one fit, so a copy reached by a reciprocal pair, by three
connectors at a branch point, or closing a 2x2 block of a lattice is placed by least
squares over all of them. Off, a copy is fitted only to joins with the copy the walk
reached it from, a second one admitted only while the fit stays within one rung.

A join reaching two already-placed copies is never used for placement. That is the
wrap-around of a ring, and how far its halves end up apart is the **closure
measurement**: the turn and RMS of the rigid mismatch and the separation of the join's
pairs, against the motif's rest separation and the mean over the joins the walk used. A
join graph with no cycle has no such join, and the report says closure is not applicable.

Copies no join reaches from copy 0 form further components; each component's lowest copy
is offset clear of the occupied bounding box, with a notice, because a separation is not a
join.

**Rings.** When the join graph is exactly the ordered cycle 0-1-...-(n-1)-0
(`AssemblySpec::is_single_ring`) and `assembly_expand` is on (adopted), the copies start
from a ring construction. Every other join graph starts from the placement walk. A lattice
never takes the ring step; a notice says so if the flag is on.

Placement is computed in nanometres and written in oxDNA units; the translation is
converted, the rotation is not.

## Lattices: tubes and sheets

A checkerboard lattice of one tile is declared instead of a join list:

```toml
[assembly.lattice]
rows = 12          # around a tube (even for a closed tube), or across a sheet
length = 6         # tiles along each row
closed = true      # false: an open sheet
seam = 0           # the seam's axial offset in tiles; 0 is a straight tube
up_site = "2"      # joins a tile to the row above, half a tile along
down_site = "1"    # joins a tile to the row below, half a tile along
face = "back"      # which side faces out of a tube: back (default) | front
inflate = 1.2      # start cylinder radius over the lattice's own (default 1.2)
template = "staged"  # staged (default) | folded | drawn
```

The lattice generates its own joins (`model::lattice`), tile `(r, t)` being copy
`r * length + t`, and a written config keeps the lattice rather than the expanded join
list. A closed tube needs an even row count: the stagger would otherwise force a half-tile
step at the seam that the tile cannot make.

**The start.** A lattice never starts from the placement walk or the ring step: the walk's
seated poses are compromises between a tile's joins and do not compose into a flat
lattice. One template tile is placed on the lattice by pure translations read from
directly joined pairs in the first rows (each read in the template's own frame), and a
tube is wrapped rigidly tile by tile onto a cylinder of `inflate` times the closing
circumference, `face` outward. The copies are built as every assembly is, so the rest
lengths do not depend on the start.

**The template.** `staged` is one copy taken through the cage and axis-bend ramps, before
the final relax. `folded` is the fully relaxed copy, which is bent, so translated copies
collide once rolled. `drawn` is the design's own tile, loops open. The defaults
(`staged`, `face = "back"`, `seam = 0`) are the settings that gave the lowest energy and
fewest clashes where the alternatives were compared.

**The score.** A relaxed lattice is scored on its interior (`analysis::lattice_score`,
printed by `relax` and `export-pdb`, shown in the app's Results tab). Interior means tiles
one from each row end (two when a row is at least eight tiles long) and, for a sheet, one
row from each edge. It reports:

- interior joins formed (the report's register test) and their median twist error;
- each interior tile's rigid-fit RMSD and half-to-half bend-twist against the free tile
  (one copy relaxed with its joined sites unrestrained);
- site pairs closer than `CONTACT_NM` (0.6 nm) between tiles that share no join, over the
  whole lattice, which is how a tube folded through itself shows;
- for a tube, a least-squares cylinder through the interior tile centres, with its
  circumference and flattened width (half the circumference, what an AFM image of a
  collapsed tube measures).

All on the model's coarse sites.

## Dendrimer growth

`rnatwine grow` and the app's Dendrimer setup add one unit (or a chunk of units) at a time,
each attaching to an accessible free arm, relaxing between additions. Growth stops at a
copy count (0 for no limit), a time limit, or both; it can hold a target density (RNA
concentration in mg/mL, or an occupied volume fraction, over the sphere matching the
radius of gyration). Snapshots write `copies_NNNN.cif`, `.toml` (the join list) and
`.pos` (exact coarse positions) plus a `growth.csv` row per unit; a run resumes from a
snapshot's `.toml` and `.pos`. See `rnatwine grow --help` for every option.

## Reading the report

Inter-copy joins are reported apart from the loops the design closes inside one copy:
they are the population the assembly created, and a pooled figure describes neither. Per
join the report gives the rung gap against its target, the twist-register error, the cage
misfit (RMS and worst deviation of the loop's own cage edges from their motif distances),
and the angle between the two stems the loop joins (180 degrees is straight).

Total energy scales with the copy count, so the report also gives **per-copy strain**:
`(E_N - N * E_1) / N`, where `E_1` is one copy relaxed under the same flags with its joined
sites unrestrained. That reference carries the copy's internal energy and no join, so the
difference is what the joins cost. It is solved in the same run and named in the report.
