# Multi-copy assembly

A design meant to be used as several joined copies cannot say so in its own export. The
pseudoknot annotation names index ranges in one molecule, so a connector whose partner lives
in another copy is declared as if it folded back on itself. The `[assembly]` block in a run
config says what the export leaves out.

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
declaration does. The two ends may name different keys. The `a` half stays the motif's first
half whichever copy holds the lower index. A library motif's two halves differ: the 120° loop
rests its loop-entry steps at 0.891 and 0.870 nm. Ordering a join by index would lay the
motif mirrored on a ring's closing join alone.

`copies` is any `N >= 1`. Nothing in the code knows a ring size: the per-copy turn is `360 / copies`,
and how far a join reaches comes from the join list. A run without an `[assembly]` block is one
copy with its pseudoknots as declared. `copies = 1` with every join inside copy 0 is the same
thing written down.

Every config starts from the adopted flags, so a `[flags]` block names only what it
changes.

**A strip.** A tile whose two connectors point different ways cannot make a head-to-tail
chain, because copy 2 would land on copy 0. The strip that fits alternates 2-fold interfaces.
Copy `k` joins copy `k + 1` through one site both ways (`k`'s forward half to `k + 1`'s reverse
half and back), and the next step goes through the next site:

```toml
[assembly]
copies = 8

[assembly.strip]
sites = ["1", "8"]
```

`model::assembly::strip_joins` writes the 14 joins this means, the same list as written by
hand. A strip names at least two sites, and a strip together with `[[assembly.join]]` is
refused. A saved config writes the join list out, and the app's Strip topology reads it back.

In the app the same block is edited in the Build step (Tile / copies, Tube / sheet). It can
be saved per design as `<design>.setups/<name>.toml` ([app.md](app.md)).

**What one copy carries of its own.** A `[[assembly.copy]]` table names a copy and what it
carries that the design does not:

```toml
[[assembly.copy]]
copy = 1
sequence = "GGAAUUGUGA..."   # the copy's own letters, its strands in the design's order

[[assembly.copy]]
copy = 3
design = "../tailed/tailed.dat"   # the copy is cut from this design instead of the run's
```

**Copies of different designs (`design`).** A copy whose table names a `design` is cut from
that design: its own drawn tile, pairs, loops, strands and letters, at its own length. `design`
is any one of the design's three files (`.dat`, `.txt`, `_forces.txt`), as `relax` takes, and
a relative path is read from the config file's folder. Every other copy is the design the run
names. The copies lie one after another, each at its own length (`AssemblyPlan::layout`, a
`CopyLayout`); nothing reads a copy's nucleotides off a uniform length. A join names each
end's site in that end's own design, and its motif is chosen from the two halves' contexts,
each on its own design. A run of two n-copy rings joined by one duplex, one tailed copy per
ring, reads:

```toml
[assembly]
copies = 6                       # ring 1 is copies 0-2, ring 2 is copies 3-5
[[assembly.join]]                # ring 1: R of copy k to L of copy k + 1
a = { copy = 0, site = "R" }
b = { copy = 1, site = "L" }
# ... the other ring joins as for one design ...
[[assembly.join]]                # the two tails, one 6-bp duplex
a = { copy = 0, site = "P" }
b = { copy = 3, site = "P" }
[[assembly.copy]]
copy = 0
design = "designs/tailed/tailed.dat"
[[assembly.copy]]
copy = 3
design = "designs/tailed/tailed.dat"
[flags]
kl_family = "R:aform,L:aform,P:aform"
```

What reads one design's copies is not applied, or is refused, and says so:

- The copies start as the walk places them, cleared as any walk start is. The arm swing, the
  facing and belt starts, the ring step and the ring-start and facing-offset searches read one
  design's copies, so none runs; a notice says so.
- The symmetric ring solve declines (no turn carries one copy onto the next), and the per-copy
  strain is not reported (it is measured against one lone copy of one design); a notice says
  so. The junction-state search is not run, and a notice says so.
- A lattice, `clasp_isomer_other` and `kl_break_test` are refused, as are `ring-scan` and a
  relaxed `.dat` (export the PDB instead).
- A copy's loops take the run's design's roles by key, so a copy design that declares a loop
  the run's design does not is refused.

The export writes each copy's own letters (its design's `.txt` `Sequence:` block, unless the
table gives `sequence`), and `--source-numbering` numbers each copy from its own design's
manifest. The run file records the tables, so `export-pdb` from it rebuilds the same copies.

`sequence` gives the letters the atomistic export writes for that copy, for subunits that share
a fold and differ in sequence. The coarse model has no sequence, so the build, the solve and the
four metrics are those of the same assembly without the table. The letters are A, C, G and U,
read in capitals with whitespace and `&` (a strand break) dropped, one per nucleotide of the
design; another count is refused when the assembly is built. Copies with no table keep the
design's letters (from the `.top`, else the `.txt` `Sequence:` block, else the random
pair-consistent draw). The export's sequence line names the copies that declared letters and
counts the declared pairs with an end in one of them that are neither Watson-Crick nor G-U, so
a sequence that does not pair as the design does shows in the report.


## The bent-copy start

`assembly_bent_start` (on; `model::bent_start`, `session::bent_start`). A long chain placed from
the drawn tile's join fit starts as a nearly straight rod, and most of its relax is the slow
coiling of that rod into the helix its relaxed copies make. The open chain of `3p + 1` copies
with the same joins (`p` the repeat, `bent_start::repeat_pattern`) relaxes in under a minute to
the same local arrangement: its middle unit is bent as the long chain's interior units are, and
the screw from that unit to the next is the long chain's own. The start places copies of the
bent unit along that screw. The short chain's ends pull its turn a little off the long chain's,
so the chain is placed at seven turns (`TURN_SCAN_DEG`: the short chain's own, then -0.5, +0.5,
-1.0, +1.0, -1.5, +1.5 degrees a unit, rise and axis kept), each relaxed and the lowest final
energy kept (ties within 0.1 kT go to the first in that order); the notice lists every start's
turn, final energy, final interior turn and wall time. The starts relax several at once, each
serial on its own thread, at most the run's thread cap (`RNATWINE_THREADS`; half the cores
without one): a term evaluation's sum does not depend on its threads (`solve::pool`), so the
kept start and its coordinates are bit for bit those of the starts relaxed one after another.
On LZB13_chain23 at 4 threads the seven starts take 150 s together (one after another: 363 s),
the -1.0 degree start ends at 5378.990 pN nm and is kept (the drawn start: 5378.673 in 2736 s),
and every start's interior turn ends at 36.79-36.82 degrees.

**Seeds.** A short chain can settle in more than one arrangement, and the long chain follows the
one it starts from (LCS16: 147 degrees a copy from the drawing, 55 degrees and 1,551 pN·nm lower
from another start). So the short chain is relaxed again from seeds: its bent middle unit turned
by fixed offsets per unit (`SHORT_CHAIN_SEED_TURNS_DEG`), the first 4, 10 or 20 of them
(`--short-chain-seeds`, default 4). The sets nest: 4 is +-60 and +-120 degrees; 10 adds +-10,
+-20 and +-30; 20 adds +-5, +-15, +-25, +-40 and +-50. The seed relaxes run side by side.

**Drawn-copy seeds** (R12). A seed turns the screw but keeps the relaxed middle unit's copies, in
the conformation of the minimum the short chain fell into, and such a seed can relax straight
back into it. So a second set of seeds puts the drawn copy on the same screw
(`bent_start::with_drawn_copies`: the drawn copy, as the model reads it, superposed onto each
copy of the middle unit), at the screw's own turn and at each seed turn: 5 more relaxes at the
default 4 seeds. Under R12, LCS16's 4-copy chain fell into 56 degrees a copy (1,460.7 pN·nm),
and the seeds of that unit, +120 degrees (176) among them, all relaxed back there. With the
drawn-copy seeds its lowest minimum is the 2_1 screw the ladder is built as, 173.5 degrees at
504.8 pN·nm (1 distinct minimum within 10 kT of 10 relaxes); the short chain took 158 s against
93 s.

**Pitch clearance** (R12, open chains). A short chain is too short to see a screw that brings a
copy back onto an earlier one, and a long chain placed along a screw of nearly zero rise and
about `360/k` degrees a copy stacks copy `i + k` on copy `i`. Before an open chain's start is
relaxed, the pairs of sites closer than 0.60 nm between copies that are not joined to each
other are counted (`bent_start::clear_pitch`). When there are any, the screw's rise is changed
by the least multiple of 0.25 nm a unit (`PITCH_CLEAR_STEP_NM`), up to 3 nm
(`PITCH_CLEAR_MAX_NM`), that clears them, away from zero rise first, the turn kept. Each of the
seven turns is cleared on its own. The notice gives the count and the first start's rise. On
ROAD 3H-4DT chain8 under R12 the screw was 75.2 degrees and -0.004 nm a copy: copies 5 apart
overlapped (951 pairs). The rise went to -1.004 nm, and the seven starts ended within 0.43
pN·nm of each other at 845.2 pN·nm, against 4,484-8,476 and turn spreads of 2-16 degrees
uncleared. A ring's belt is closed and flat, with no pitch to change, so it is not cleared.

Every distinct minimum within 10 kT of the lowest (`SHORT_CHAIN_WINDOW_KT`) gives the long chain
its own seven-turn scan; two relaxes are one minimum when their energies tie (0.1 kT) and their
middle units' screws turn within 1 degree (`SHORT_CHAIN_SAME_TURN_DEG`). With more than three
minima (`SHORT_CHAIN_KEEP_MINIMA`), each minimum's first start (no extra turn) relaxes first.
Only the three whose first start ended lowest get the other six turns. The notice lists the
seeds, every minimum's energy, turn and rise, and every start's result or why it was not relaxed.

In the R8 seed study, every start relaxed, 4 seeds took LCS16_chain24 from 14,063.5 to 6,160.5
pN·nm and RZB13-24_chain12 from 2,800.0 to 2,685.9. Ten and 20 seeds lowered some long chains by
up to 11 kT more; changing only solver settings moves the best start found on these chains by
about as much.

More seeds are for a patient run. On the study's nine chain jobs, under the rule above, 10 seeds
cost 1.1-3.7 times the CPU of 4 (2.2 times over the nine) and 20 seeds 1.2-4.8 times (2.9
times). That is an estimate from the study's per-start times. At 20 seeds the best energy found
fell, per copy, by:

- 1.25 kT on RZB14-25_chain8;
- 0.71 kT on LZB13_chain8;
- 0.53 kT on LZB13_chain23;
- 0.52 kT on LZB15_chain22;
- 0.26 kT on LZB10-47_rail4_chain15;
- 0.02 kT on ROAD 3H-2DT chain8;
- nothing on LCS16 (chain8 and chain24) or RZB13-24_chain12.

No fixed seed set guarantees the lowest minimum. Going from 10 to 20 seeds found more short-chain
minima on 7 of the 9 jobs and still lowered the best on 3 of them, by 1.0-4.6 kT.

A ring takes the bent unit on the flat belt about its screw's axis (`belt_poses`): the closure
sets the turn, so there is no scan. The ring-start search relaxes it (one belt per short-chain
minimum) as a fourth start after the three below and keeps it only when it is lowest; a belt started alone (`assembly_expand`
off) takes it in place of the drawn copy. A repeat of more than one copy closes on the belt by
units. The model, its rests and every term stay the drawn design's: only the start changes.

Which assemblies take it is decided by the join list alone: a period `p` for which every
join, moved `p` copies on (round the ring for a ring), is again a join, no join spans more than
`p` copies, and consecutive units are joined; a chain must be longer than its short chain. A
lattice, copies cut from several designs, junction pivots, two copies, or no repeat start as
before, and the run says why (`bent-copy start not used: ...`). The short chain is relaxed once
per design, joins, flags and seeds in a process, so a ring scan relaxes it once. Its flags drop
the ring placement (`assembly_expand`, `assembly_belt_chord`) and the strain report, which do
not reach an open chain, so a ring and the chain of the same joins share one short chain.

`--short-chains DIR` shares short chains between processes: a run reads the set of its key
(design, joins, flags, seeds, and every loop's role as the short chain's build resolves it) from
`DIR` when an earlier run left it, and leaves its own there (`RNATWINE-SHORT 1`). The roles in
the key are the resolved ones, not the ones a config states, so two configs that state roles
differently but resolve them alike share one short chain (`session::short_chain_key`). `rnatwine short-chains <design> --config <cfg>` relaxes one set and nothing
else, so a batch can relax each set once before the jobs that read it. `--save-starts DIR` writes
every relaxed start as a run file (`start_m<k>_d<turn>.rtrun`; a ring scan's chain starts from
its rings as `chain<n>_<from>.rtrun`) beside the one kept.

## Kissing-loop roles

pyFuRNAce declares every kissing loop as two halves on one strand, whether the halves pair
with each other (a clasp, a lid) or with the matching half on another copy (a connector).
The export does not tell the two apart, and closing a connector on a lone tile folds the
tile. So every declared loop has a role (`model::loop_roles`):

| role | meaning |
|---|---|
| `close` | the halves pair with each other on the tile: a closing restraint |
| `open` | left free: no closing restraint |
| `join` | a connector to another copy: free on a lone tile, joined between copies in an assembly |

Per loop, the role comes from the first of these that names it: the run's `[loops]` table (a
config, `--role KEY=ROLE` on the command, or the app's edits), the design's saved
`<name>.loops.toml` beside its `.dat`, and the default rule. A role naming a loop outside the
design's declared loops is refused. The default rule (`loop_roles::default_role`) closes a
loop no table names when it is drawn within `CLOSE_LOOP_NM` (4.15 nm); a loop drawn farther
apart and joined across copies by the run's assembly (`AssemblySpec::sites_joined_across`) is a
join, source `joined`; any other loop is **undecided**.

The threshold is the widest loop a drawn tile closes on itself: the clasp of the
deposited barrel tile, drawn 4.148 nm apart. Every other loop drawn closed sits at 0.5-0.7
nm. A connector to another copy is declared the same way as a loop inside the tile, and the
model lacks a reachability test that would tell them apart. A loop drawn farther apart than the clasp
therefore gets its role from the run or the designer, rather than from a distance. A 10 nm
rule (the previous default) closed some connectors on their own tile (a strip tile's join drawn
9.9 nm apart folds the tile), and some internal loops it could not tell from them.

A solve waits until every loop has a role (`session::require_roles`). A relax, score, ring
scan, A/B, growth or break test, and an export that solves first, all refuse with
`UndecidedLoops`. The refusal names each loop (key, halves, drawn distance) and the three ways
to decide it: `--role KEY=ROLE` on the command, a `[loops]` table in the `--config`, or
`rnatwine loops <design> --role KEY=ROLE --save`. The refusal comes before anything is solved,
the free copy of an assembly included, and the free copy reads the assembly's joined sites as
joined. A command that only lists, looks or exports the drawing goes on. `rnatwine loops`, the
import report, the app's viewer, `validate`, `export-pdb --built` and the blueprints build an
undecided loop with the `"drawn"` rule's role (`provisional_role`) and say so. In the app the
undecided loops lead the "Needs a decision" group, marked "needs a role". Relax is refused, with
a message pointing to Assemble > Kissing loops, until each loop has a role. `open` and `join`
build the same model, and a `join` loop is also a joined site in the app's copies setup.

A loop's role decides only what acts across its two halves. A loop outside the closing
restraints (`RelaxationCase::closing_loops` excludes it) carries none of the terms that act
across its halves: pairs, a cage, the bend balance across the motif, a capsule
pseudo-segment, and a coaxial-chain link through it. Its two stems repel like any others.
Each half keeps its own braces whatever the role: its motif's shape and its pose on its stem.

```toml
[loops]            # in a run config, or alone in <name>.loops.toml
"1" = "close"
"2" = "open"
"3" = "join"
```

Every build (CLI and app; lone tile, copies, lattice, growth) resolves the roles through
one function, `session::loop_roles_for`, so the rule is applied the same way everywhere. A
loop left open is reported as `KL left open` and is left out of the `KL formed`
fraction. `rnatwine loops <design>` lists the loops, the undecided ones and those needing a
decision first. With `--config` it also lists the loops that the config's `[assembly]` joins
read as joins. `--role 1=close --save` writes the roles file, leaving out an undecided loop
and a join that the run's assembly gives.

**Join partners.** In the copies setup each joined site pairs, on the next copy, with itself
by default or with another joined site (`assembly_ui::Layout::partners`). A cross-site join is
so set up without writing the join list by hand. A site whose forward half sits on the other
edge of the tile joins the other way round (`Layout::reversed`: `a = {copy k + 1, site}`,
`b = {copy k, partner}`). A file that joins it so is read back into the same layout
(`assembly_ui::infer`, which reads each site's direction from its first join between
neighbouring copies; a two-copy ring joins each site both ways, so there the two directions are
one join list). The app keeps
that direction, though it has no control to set it.

### The closing order of clasps

A clasp is a loop with role close that the drawing leaves open: its halves more than
`DRAWN_OPEN_NM` (2 nm) apart, so the relax must pull it shut. Several clasps sealing one seam,
like a triangle's three corner loops drawn 150 nm open side by side, close in the same solves by
default (`kl_close_order = "together"`), and two can wind around each other on the way.
`kl_close_order = "driver_first"` closes them one at a time (`kl_close.rs`,
`session::close_in_order`). With the clasps in order (`kl_close_keys` first, in its order, then
the rest nearest first, ties in the design's order), one solve per clasp but the last runs
before the usual solves: the first with only the driver closing, the clasps still to come given
the role open for that solve, and each next adding one. Each stage starts where the one before
ended and is gated where it starts, so a seated clasp is caged whole and the newly closing one
is held to its rungs; stages after the first are warm starts, without the domain-bend drive,
capped at `FOLLOWER_MAXITER` (20,000) iterations and without stall kicks. The usual solves then
run from the last stage's result with every loop in its own role, so the final model, the
energy function and `score` are those of a `together` run: the schedule only, as for the phase
gate. A clasp counts as seated when its register is formed, or when its mean rung is within
`SEATED_GAP_TOL_ANG` (1.5 Å) of its target; a driver not seated after its stage sets the stages
aside, and the usual solves start from the run's start with every clasp closing together. A
clasp the run's start has already closed is not ordered, so a relax from its own result takes
no stage, and with fewer than two clasps the order is inert. Joins between copies are never
clasps. The `kl close order` report lines give the order and, per stage, the stage's energy (of
its own model, never comparable to the final one), termination, iterations and time, and the
added loop's gap against its target and its register; the record is on the result
(`Solved::kl_close`) and is not stored in the run file.

## Joins through a loop that closes on its own tile

A kissing loop that the tile closes on itself can still join copies: two copies swap
partners, each copy's 5' half pairing the other copy's 3' half. Such a loop has its halves
drawn within `OPEN_LOOP_NM` (10 nm), whether drawn closed or a clasp the relax pulls shut.
This is a geometric test of where the copies start, separate from the role rule. The placement
fits the next copy's half onto the partner slot of the first copy's half. For such a loop that
slot is filled by the first copy's own other half, so the fit alone starts the copies on top
of each other.

Instead, each half's hairpin arm is turned 90° about its stem base, both arms toward one
direction, before the copies are placed (`model::arm_swing`). The arm is the stacked stem
from the loop back to where the pairing or the stack breaks, usually a crossover. The drawn
arms and eight directions around the loop axis are each placed and scored by the contacts
they start with, between copies and between an arm and its own tile, and the fewest contacts
wins. The eight directions are out of the tile's plane on either side, in the plane on either
side, and the diagonals. Only the start moves: the rests are the drawn ones, so the arms'
hinges pull back toward the drawing and the relax sets the angle. A copy that keeps such a
loop closed starts with its arms as drawn. The report's assembly block names the direction and
every candidate's count. When a loop's halves are not on two separate hairpin arms, the copies
start as the fit places them and the block says so.

### A dimer joined to itself through one loop: the facing placement

A two-copy assembly whose two joins both go through the same loop, one each way (copy 0's
loop to copy 1's and back), starts facing (`facing_site`). On a single
copy, `u` is the line from the loop's forward half to its reverse half and `c` their
midpoint. `n` is perpendicular to `u` and points from the tile's center out through `c`. Each
half's hairpin arm turns `FACING_SWING_DEG` = 45° about its stem base, away from the other half
along `u`. Copy 1 is then copy 0 turned 180° about `u x n` through `c + n d / 2`. Each half so
faces the other copy's complementary half, `d` away, in the loop's isomer.

Only the start is placed this way, and the build and its rests come from the join fit above,
as for any assembly. The facing start is cut from the drawn tile with the junctions as drawn,
and with every loop named in `clasp_isomer_other` turned for its other isomer
(`other_isomer_start`), the joined loop included. `u` is read on that tile, and the facing pose
pairs the joined loop in the isomer its hairpins start in. Before R7 the joined loop was always
cut as drawn, so naming it did not reach it. On 6HBC_prog all 20 dimers of the W1 series relaxed
with the joined loop in the drawn isomer. With the turned start, the loop forms at every site.
At site 2 the relax returns to the drawn state (500.677 pN·nm both ways). Sites 1, 3, 4 and 5
give states of their own: 779.6, 546.6, 530.0 and 406.1 pN·nm against 466.1, 503.8, 535.7 and
355.7 drawn. At site 1 (the 9ZCC setup) the barrels sit 8.2 nm apart at 57°, against 11.8 nm and
6° drawn, and 9.9 nm and 31° in the deposit. A junction-state pivot that opens the loop would fight the facing
pose. Every junction state starts from that tile, and the state's pivots act in its rests.

The offset `d` (`assembly_facing_offset_nm`) is chosen by relaxing from each of 3, 4 and 5 nm
(`FACING_OFFSETS_NM`) and keeping the lowest final energy, without reference to any deposit.
The report lists all three. A supplied start replaces the placement and skips the search.

### A ring of three or more copies: the belt placement

A single ring starts on a flat belt (`assembly_belt`, `belt_poses`), the n-copy analogue of
the facing dimer. A single ring is the ordered cycle 0-1-...-(n-1)-0 with `n >= 3`, every join
mapped onto the next one copy on. The join fit's motion from copy 0 to copy 1 is a screw, a
turn about an axis and a rise along it. Repeated, the screw builds an open helix. The belt keeps that axis and replaces the screw by its closed counterpart: copy `k` is
copy 0, as the fit places it, turned `k * 360 / n` degrees about the axis with no rise. Each
copy so keeps the orientation its join gives it relative to the axis. Only the turn per copy
and the rise change, and the joins open by what that costs.

Copy 0 is first moved straight out from the axis until its centroid lies at the belt's radius
(`BeltRadius`). That radius is the join fit's own or the **chord radius**
(`assembly_belt_chord`, `chord_radius_nm`). The fit
places copy 1 a chord `2 r_fit sin(turn / 2)` from copy 0 across the axis. `n` copies `360 / n`
degrees apart keep that chord at `r_n = r_fit sin(turn / 2) / sin(pi / n)`, so at the chord
radius neighboring copies sit as far apart as the fit places them. The chord kept leaves out
the fit's rise, as the belt has none. At the size the fit's own turn closes (`360 / turn`
copies) the two radii agree. Above that size the fit's radius lays the copies through each
other, and below it the fit's radius sets them closer together than their joins hold them. The
start notice gives the radius used, which one it is, and the other.

Only the start is placed this way, cut from the drawn tile. The build and its rests are the
walk's, which keeps every join seated. `assembly_expand`'s ring construction, whose axis is the
copy's smallest principal axis rather than the joins', is skipped for such a ring, and a
notice says so. With `assembly_symmetric` the ring is then solved exactly symmetric from the
belt. The screw is read on the copy placed from, with its joined loops open. It is read
before the walk swings the arms for a loop that closes on the tile: the swing only keeps the
walk's copies apart, and on a belt it would turn every join away from the axis. A copy whose
partner slot is its own other half gives no turn, and the swung copy is then used. The radius
matters, since the relax keeps the arrangement the start sets. The ring-start search below
relaxes from both the fit's and the chord radius and searches only these two.

The belt and `assembly_expand`'s ring suit different rings. The belt suits a ring whose
copies sit as their joins turn them. The ring suits a flat tile drawn to lie in the ring's
plane, where the join fit of a copy against its neighbor can give a turn far from `360 / n`.
The ring is a start only, as the belt is: copy k is copy 0 turned `k * 360 / n` degrees about
the copy's smallest principal axis, so the start closes exactly, but the build, its rests and
the joins' seats are the walk's. Every start of the search below is therefore relaxed and
scored under one model, the model a `score` of the result reads under the run's own flags.
Before 2026-11-04 the ring step replaced the walk's poses in the build, so the ring start
relaxed under other inter-copy rests. On the six-copy alphaKL ring (`3x_ring6`) it reported
1074.667 pN·nm for coordinates that score 1102.552, all of the difference in `stretch`.
With `assembly_belt` and `assembly_expand` on and no radius set, the run relaxes from up to
three starts (`RingStart`): the belt at the fit's radius, the belt at the chord radius, and the
ring, and with `assembly_bent_start` a fourth, the belt of the short chain's bent unit
(`RingStart::Bent`, above). Each is a full relax with its own junction-state search. The run keeps the lowest final
energy, without reference to any deposit. Starts whose final energies lie within a tenth of kT
of the lowest (0.43 pN·nm, `session::RING_START_TIE_PN_NM`) are tied: the report names them
as a set, and the first of them in search order is kept, so rounding does not choose among
them. The report lists every start with its radius and energy (`ring starts relaxed`) and
names the flags that run the kept one alone:
`assembly_belt_chord` picks the chord radius, and `assembly_expand = false` drops the ring. The
chord start is skipped when its radius is within 1 % of the fit's (`BELT_CHORD_SKIP_FRAC`),
where it would repeat the fit's start. A set radius, a supplied start, or either flag off runs
one start only. A ring relax that terminates abnormally can settle in another minimum from a
start differing by 0.004 nm in radius.

### Clasp isomers across a join

A join through a loop named in `clasp_isomer_other` places the partner copy from the other
isomer's interface: the motif's partner half turned 180° about the loop duplex's axis. The
single copy the copies are placed from is relaxed from the named clasps' turned hairpins, so
every copy carries that isomer. The deposit 9ZCC, a twist-corrected variant of the modeled
tile, puts its barrels 9.9 nm apart at 31° (centroids, and the angle between the copies'
principal axes). Its setup is a facing dimer, and its relaxed barrels are given in the facing
section above: 11.8 nm at 6° drawn, 8.2 nm at 57° in the other isomer (R7). Before the facing
start existed, the walk placed the other isomer 10.4 nm apart at 45°.

## Junction stacking states

Four helix ends meet at a four-way junction, joined around it by four strand steps. Two of
the steps stack (the helices continue coaxially across a nick) and two cross over, and the
drawing fixes which. The junction can stack the other way: each helix hands its stack to the
neighbor across a crossover, so the stacked steps become crossovers and the crossovers
stacks. Every helix end stays stacked, and the junction pivots. A copy joined through a loop
on one of the junction's arms can favor the pivoted state, which the drawing never shows.

`model::junction_state::pivot` builds that state from the drawn junction's own geometry.
Going around the junction in strand order, each helix end takes the pose its predecessor
(`turn = 1`) or successor (`turn = -1`) had in the drawing. One rigid motion then returns the
anchored helix (the largest piece) to its place. Every stack and crossover of the pivoted
junction so has exactly the drawn stack and crossover geometry, and nothing is fitted. The
pivot is applied to the drawing before any rest is read, so the whole model is built on the
pivoted state as it is on the drawn one. Only a terminal junction pivots: its three moving
pieces are unbranched stem-loops carrying no other junction. Kissing-loop pairs are left out
when the junctions are found, since they would join the pieces a junction separates.

`assembly_junction_states` chooses when every state is tried:

- `"dimers"` (adopted): two-copy assemblies
- `"all"`: every assembly of two or more copies that is not a lattice
- `"off"` (the legacy set): every junction as drawn

When it applies, each terminal junction whose moving pieces carry a joined site is solved
drawn and pivoted (both turns when they differ), in every combination. The lowest-energy
converged solve is kept, and the number of states is uncapped. The assembly block lists
every state with its energy and gradient ratio and marks the one kept. A state whose solve
stalls is kept only when every other state also stalled. Each state runs both stages of the relax,
the final crossover stage included, so the search runs once.

A junction whose pivot would open a loop the drawing closes within a copy is kept as drawn,
and the notices name the junction and the loop. Such a pivot moves apart the pieces that hold
the loop's two halves (`junction_state::closed_loops_split`). The drawn stacking is the one
the design means, and a state that breaks a closed loop is one the design never folds to, so
searching these states would only cost solves. `[[assembly.pivot]]` still names any state to
solve.

Separately, after the copies are placed, the assembly block lists every loop the drawing
closes within the tile that is open in a copy's rest geometry or its start, with both
distances. A loop counts as closed in the drawing when its widest kissing pair is within
`UNFORMED_CLASP_NM`. Such a loop must travel to close.

## Solving a ring as exactly symmetric

`assembly_symmetric` (on; off in the legacy set) solves an assembly of two or more identical
copies as an exact cyclic ring (`solve::symmetry`). The minimizer's variables are copy 0's
coordinates. Copy `k` is copy 0 turned `k` times by `360 m / n` degrees about one axis. Here
`m` (`sectors`) is 1 for copies numbered in ring order, and another number prime to `n` for a
ring numbered out of order. Only that turn is imposed: copy 0's place and orientation relative
to the axis are its own coordinates, so the ring's radius and each copy's tilt and spin relax.
The images are proper rotations, never reflections. A single copy, and an assembly's one-copy
reference solve, are solved as without the flag.

**The ring.** The axis is fitted once per fold, to that fold's start as given, and the start
is moved onto the ring. The reduced pre-solve (`dom_bend`) then runs from it as without the
flag. It moves each copy's bodies on their own, and a stalled
drive leaves the copies apart: on the three-copy ring one arm differed by 6 nm from copy to
copy. Their result is put back on the ring by keeping one copy whole. Each copy's own ring
(the copy turned onto every place) is scored, and the lowest in energy is the start of the
first solve. A mean over the drifted copies would blend their poses into none of them.
Skipping the pre-solves instead costs the dimers their fold. The report line says which copy
was kept and how far the pre-solves' result lay from the ring.

One rigid fit of every copy onto its successor gives the turn, rounded to whole sectors.
Under that exact turn the axis point is fitted by least squares, and any rise along the axis
is dropped. The start is moved onto the nearest exact ring with each copy's shape kept. Copy
0's shape is the mean of every copy rigidly superposed on it, posed by a rigid fit onto the
mean of every copy turned back onto copy 0's place. Averaging the turned-back copies directly
would blend copies that sit at different orientations, as a placement walk's helix does, into
one distorted copy.

Every solve after that runs over copy 0: stiffness continuations, final relax, curl polish,
stall kicks and clasp retightening. Each evaluation is the whole assembly's energy at the
expansion. Its gradient is folded back onto copy 0 by turning each copy's rows into copy 0's
frame and summing, so the fold is the transpose of the expansion. The final crossover stage
refits to the first stage's exact ring. The result is symmetric to rounding, and the
observer of a solve sees every copy.

**Built for the ring.** Two things the build reads would otherwise differ from copy to copy.
The first is the phase gate, which reads where the build places the copies and sets the first
solve's schedule. The start and the gate's geometry are therefore moved onto the nearest exact
ring in the build (`CaseOptions::symmetric_ring`) before the gate reads them. From a placement walk the gate
otherwise rested the loops of different copies differently (gradient asymmetry 0.26 on the
five-copy ring). When the placement is itself the start (a walk, or the ring about the copy's
principal axis, with no separate start and no geometry given for the gate), the gate reads
the placement moved onto the exact ring, which is where the solve starts. The ring about the
principal axis is now a separate start like the belt (`AssemblyPlan::start_nm`), so it is
moved onto the exact ring as a start and the gate reads it there: the same geometry the gate
read when the ring step was the build. A caller of
`build_case_assembled` and the session therefore gate a ring alike; before this the gate read
such a placement unmoved and held only the closing join of a walked five-copy ring. The second is a restraint chosen on the built geometry by a threshold or a
tie: coaxial junction struts, seam stack steps and seam braces. On an ideal drawing such a
restraint falls either way by rounding from copy to copy. After the model is assembled, every
stretch edge and bending triple is given its image in every copy, as many times as the copy
that carries it most (`ring_close_restraints`). Images are matched by stiffness, and a present
restraint keeps its built rest. The report line under `symmetry` gives the number added:
15-30 edges on the five-copy ring, whose start asymmetry falls from 1-3e-5 to 1e-13 or below.

The placed copies the rests are read from are left as placed. A placement walk is a helix far
from any ring, and the nearest ring would open its joins. Where a walk placement leaves
copies' join rests different, the asymmetry stays and is reported (2.2e-3 on the five-copy
ring started from its walk).

**Copies modeled alike.** A symmetric minimum is a minimum of the unconstrained assembly
only when the energy treats every copy alike. Three kinds of assembly fall outside the ring: one whose
joins fail to map onto themselves one copy on (`model::assembly::not_a_ring`), a lattice, and
one whose copies no turn carries onto each other. Mapping one copy on means that a join from
copy `k` loop `s` to copy `k'` loop `s'` needs one from `k + 1`, `s` to `k' + 1`, `s'`. Such an
assembly is built and solved without the constraint, with neither start projection nor
restraint closure, and the report's `symmetry` line says why.

For a ring, the fold then checks the energy at the symmetric start: copy `k`'s gradient must
be copy 0's turned onto it. The test is `gradient_asymmetry` at most `ALIKE_TOL` = 1e-6 of the
largest component. The `symmetry` report line gives the turn, the axis, how far the start
moved and the asymmetry. Above the tolerance the line is tagged `COPIES NOT MODELLED ALIKE`,
with the cause where the fold recognizes one. The symmetric solve then still runs, to a
constrained minimum. (A propeller shaft fixed in space at build was the known cause, since a
copy turned into another's place was priced differently; the shaft is now always read live.)

Measured on a 1,158-nt three-copy ring and a 1,440-nt dimer in two forms, the symmetric
start's gradient asymmetry is at most 5.3e-10. Each
symmetric result relaxed again without the constraint returns to its energy within 1e-6
pN·nm. The solve takes fewer iterations at the same cost per evaluation, and it cannot reach
an asymmetric minimum.

## Starting from given coordinates, and scoring without a solve

`rnatwine relax --start X` relaxes from `X` instead of the built geometry or the placed
copies. `X` is a run file's exact positions, an oxDNA `.dat`, or a positions file, with an
assembly's copies one after another. The model is built from the design exactly as without
it, so the energy minimized is the same. `clasp_isomer_other` leaves a supplied start as given.
The start's path and an FNV-1a digest of its bytes are printed and written to the relaxed
`.dat`'s provenance sidecar.

**The phase gate sets the schedule, not the energy.** A loop whose halves are unmet where the
solve starts (the coordinates it is given, else the build's start: an assembly's placement, a
design's drawn tile) is caged by its rungs only in the first solve, so its halves can turn into
register instead of docking rigidly (`session::PhaseGate::Start`). The cage ramp's plan is read
at the same coordinates. An assembly's ramp stages each stop at 20,000 iterations, the end of
the plain phase (docs/numerics.md, "The cage ramp"); only the final relax at full stiffness
runs to convergence. The final solve of every run carries every cage whole: under
`xo_stage` it is the final crossover stage, and without it a final solve runs from the first
solve's result whenever the gate held a loop (the report's `phase gate` and `final solve`
lines). The energy a run minimizes is therefore one function of the coordinates, whatever the
start, the placement or the path. A supplied start whose gradient under that final model (the
model a score evaluates) is within the solver's gradient stop (`lbfgs::GRAD_STOP_PN`, 1e-3 pN
inf-norm) is already at a minimum of it: the final relax alone runs from it, without the first
solve or first crossover stage and without the start-up stages (`quick_start`), and the
report's `schedule` line and the run file's `[gate] start_grad_inf_pn`, `start_stop_pn` and
`skipped` record what was skipped. A relax from its own result therefore returns its energy
and structure (on the three-copy fixture ring, to 2e-15 relative and 7e-15 nm), and the same
coordinates score the same under any placement.

`rnatwine score --coords X` builds the same case and evaluates `X` under the model that the
relax's last solve minimizes (`pipeline::score_at`: the clasps at full stiffness when the fold
restores them; every cage whole). The case includes an assembly's one-copy reference solve and
placement, and the search is skipped. Nothing moves. The junction state is the one the
config's `[[assembly.pivot]]` names. A config that names none takes the state the run file kept
(its `[[assembly.pivot]]`), when the two describe the same copies and joins, and the score's
`junction state` line says which it used. Scoring a junction-state search's result in the drawn
state would score its coordinates under another model. Where the run file's assembly differs
from the config's, the config's assembly is scored in the drawn state, with a note. With no
config the run file's whole `[assembly]` is used (`runfile::assembly_for_score`). A relax's own positions score at its energy to the bit.
A run file records the loops its first solve held (`[gate] held`) as a record of the schedule.
A `.dat` holds 6 decimals, so the score of one matches its relax's energy to about 1e-5. A run
written before every final solve carried its cages whole may have minimized another energy, and
scores above it.
A structure from outside the model,
such as a deposit, scores high on local deviations from the ideal helices alone. A score
therefore compares arrangements only between geometries relaxed in the same model.

The conformers are independent solves and run side by side (`session::conformer_workers`
chooses the count). An assembled model of 4000
nucleotides or more runs one at a time, since its every solve already spreads its terms over
several threads. Below that size, up to half the cores the machine reports run at once, and
at most as many as there are conformers. The kept result is the same whatever the number
running at once. Memory stays small, at about 15 kB per nucleotide per conformer.

`session::JUNCTION_STATE_CUT` (3) abandons a conformer whose energy at the
end of the rigid-body drive (`dom_bend`) exceeds that many times the lowest there. The lowest
is taken over the conformer and those before it in the search's order. The cut waits for
those, so which conformers are abandoned depends neither on timing nor on the worker count. An
abandoned conformer is listed with its ratio and never scored. The checkpoint and the ratio
come from two dimer searches (12 conformers). At the end of the drive the kept conformer was
the lowest in both, four were abandoned at 15.5x, and the worst of the rest sat at 2.8x.
Earlier checkpoints misrank: at the end of the staged relax one kept conformer sat 2.4x behind.
A relax's energy only falls, so no conformer can be proven worse mid-relax, and the cut is a
margin rather than a bound. Without `dom_bend` every conformer is solved, since none reaches
the checkpoint.

A single state is named with `[[assembly.pivot]]`, which solves only it:

```toml
[[assembly.pivot]]
steps = [474, 505, 542, 566]   # the four strand steps, by the 0-based 5' nucleotide of each
turn = 1                       # optional; 1 (the default) or -1
```

## Assemblies of relaxed runs: blocks

An assembly can be built in rounds: relax a ring, then join several relaxed rings into one
array. A config names saved runs as **blocks**, and **block joins** pair a site of one block's
copy with a site of another block's copy:

```toml
[assembly]
[[assembly.block]]
run = "ring4.rtrun"      # a saved run (relax --save); relative to this config's folder
count = 2                # the run used twice: blocks 0 and 1

[[assembly.block_join]]  # one interface through loop "1", both ways
a = { block = 0, copy = 0, site = "1" }
b = { block = 1, copy = 0, site = "1" }
[[assembly.block_join]]
a = { block = 1, copy = 0, site = "1" }
b = { block = 0, copy = 0, site = "1" }
```

Blocks are numbered in entry order, `count` (default 1) per entry. `a` supplies the forward
half of its loop and `b` the reverse half, as in `[[assembly.join]]`. `rnatwine relax --config`
relaxes it, and `export-pdb --built --start --config` writes where that relax begins (plain
`--built`: the build's own placement). Every other command refuses a config of blocks and reads
the run file the relax saves.

**One assembly, built from the drawings.** The blocks expand into one flat assembly
(`model::blocks::expand`). Block `b`'s copy `k` becomes copy `first(b) + k`, the copies
numbered block by block. Every block's own joins and `[[assembly.copy]]` tables move with its
copies, and the block joins are added. The assembly is then built as any assembly is: each copy
cut from the drawn tile, every rest the drawing's, each block join caged on its motif. A strain
a block's run held (a ring closed against its tiles' preferred angle) is in its coordinates
only, so the model never rests on it, unlike an assembly imported from an exported PDB. The
blocks supply the start and nothing else.

**Junction state.** A pivot names the strand steps of one tile, and the build pivots the tile
before the copies are cut, so every copy of a design is in one stacking state. The blocks of the
run's design must have kept the same pivots, which the assembly takes unchanged; a block of
another design must be in the drawn state. The junction-state search is off for an assembly of
blocks (`assembly_junction_states = "off"`, with a notice), so each block keeps the state its
run chose.

**Designs, flags and roles.**

- The design given on the command line is the run's design. A block whose run is of another
  design (compared by file) gives each of its copies an `[[assembly.copy]] design`, under the
  rules for copies of different designs above. At least one block must be of the run's design.
- The run's flags are the config's, as for any run. A block relaxed under another
  `clasp_isomer_other` or `kl_family` is refused (`blocks::SHAPING_FLAGS`), because its copies
  would start in a shape the run's model does not describe. Any other flag that differs is
  listed in a notice.
- The loop roles are the config's (`[loops]`, `--role`) when it gives any. Otherwise they are
  the roles the blocks' runs were given, which must agree.

**Placement** (`model::blocks::place_blocks`). Block 0 stays where its run left it, to the bit.
The placement walk then places one block at a time, as it places copies. It takes the
lowest-numbered unplaced block joined to the placed ones and fits it rigidly. The fit is least
squares over every block join to the placed blocks: the block's receiving halves, as relaxed,
are fitted onto the slots the join's motif gives against their partner halves, as relaxed and
placed. This is the join fit of the walk (`AssemblyPlan::join_geoms`), each half's indices
shifted to its place in its block. A block closing a cycle, such as the fourth ring of a 2x2
array, is fitted to all of its joins at once. Its fit RMS then measures how far the cycle fails
to close with every block rigid. The report gives:

- each block's fit (RMS from the motif's slots, and turn and rise from the block it was reached
  from)
- each block join's RMS from its slot and its pairs' mean and worst separation against the
  motif's rest
- `start overlap (the blocks' start):`, the copies of different blocks placed through each
  other. No clearance moves a block.

**The relax.** The placed coordinates are a supplied start, as for `relax --start`, so the
facing offsets, the ring starts and the bent-copy start do not run. The phase gate reads that
start, so a block join left apart starts on its rungs. A supplied start skips the schedule only
when its gradient under the final model is within the solver's stop. A block join is never at
its rest when placed, so the schedule runs; the report says so whenever it is skipped.

**The run file** records the flat assembly (copies, joins, per-copy designs, pivots) and the
flags with the search off, so `report`, `score`, `export-pdb` and the app's Open read it as any
run. It does not name the block runs. The relax prints them, each with an FNV-1a digest, in its
`start` line, which `--write-dat` also writes to the `.dat`'s provenance sidecar.

Refused before anything is built, each naming the block:

- a block entry beside a flat assembly key (`copies`, `join`, `lattice`, `strip`, `copy`,
  `pivot`), an unknown key, a `count` below 1, block joins with no block
- a block join naming a block, copy or site the block does not have, or one block at both ends
- a loop half that a join inside the block, or another block join, already takes
- blocks not all joined into one assembly
- blocks of the run's design in different junction states, or a block of another design in a
  pivoted one, or no block of the run's design
- a block relaxed under another value of a flag in `SHAPING_FLAGS`, or blocks given different
  loop roles when the run gives none
- `--start` together with blocks

*For a caller holding runs in memory* (the app): `rnatwine_run::blocks::assemble_blocks` takes
the run's design, its flags, and `BlockRun`s (`BlockRun::load` for a saved run, or a finished
solve's `Solved::to_runfile`) with the block joins. It returns a `BlockStart`: the flat spec,
the flags, the roles, the start, the placement and its report lines. Relax it with
`SolveHandle::spawn_assembled_from(files with those roles, flags, reference, spec, start)`. The
app's Build > From runs card does this ([app.md](app.md#the-build-step)).

## Refusals

Read at config load, so a contradictory block never reaches a solve:

- `copies = 0`
- a join naming a copy beyond the run's copies
- a join whose two ends are the same site of the same copy
- one `(copy, site)` supplying the forward, or the reverse, half of two joins: a loop
  has one partner
- `copies > 1` with no joins (several unconnected copies are not an assembly)
- `[assembly.lattice]` together with `[[assembly.join]]`
- an odd `rows` for a closed tube
- an unknown key anywhere in the block
- an `[[assembly.pivot]]` with other than four distinct steps, a `turn` other than 1 or
  -1, or together with a lattice

A join naming a pseudoknot key outside the design's declared keys is refused when the model is
built, where the design's key list is in hand to name in the message. So is a pivot whose
steps are not a terminal four-way junction of the design.

## What is built

Each copy is a separate molecule, so copies are strands: no backbone edge, bending
triple, exported chain or O3'-P measurement crosses between them ([strands.md](strands.md)).

For each copy the coordinates, pairing, pseudoknot list, dot-bracket, strand boundaries
and design export are replicated at that copy's index offset. Then, for each join:

- the intra-copy pairs of both named pseudoknots are removed from the copies that name
  them, so a joined site is never also closed internally
- the inter-copy pairing is added as a kissing loop of the same length, keyed
  `<site>#<copy>-><site>#<copy>`
- the joined sites' brackets are cleared from the replicated dot-bracket, which cannot
  name a partner in another copy, and the pairing travels on the loop list instead

The cage, register template and formed test of a joined kissing loop come from the
motif-library entry the loop's length selects, so a joined site is restrained exactly as the
intra-copy loop it replaces. A six-pair join of a hairpin half with a bulge half is a branched
kissing loop: the build cages it on the bKL motif, and the placement walk
seats it there too (the bKL motif's 12 loop sites, oriented by which half is the hairpin; the
report's motif line reads `bKL motif for 6 bp`), so the seat the capsule term reads a join's
contacts on is the geometry its cage holds. A join on the plain duplex register (a sticky end, or an inverted
cap) is not a kissing loop. Its cage, register template and formed test come from an ideal
A-form duplex of its own length, built by the generator the stems' A-form rests come from, so
a duplex join of any length builds. A join declared on the A-form family (`kl_family =
"SITE:aform"`, or the join's own key) is a kissing loop on the same duplex, and the placement walk
seats it there. The walk and the build read the declaration alike. *In the code:*
`model::duplex_join`.

`assembly_join_duplex` (off) forces the plain A-form duplex register on every join instead
of choosing it by arm type. A join may name a half-declared loop. Its sequence chooses the paired core when it can: a self-complementary
core, or exactly one complementary half-declared loop, with the flanks staying linkers. A
unique partner that pairs more bases than the loop's own palindromic run is the partner, so
a sticky end whose letters contain a short palindrome pairs its whole duplex. When the
sequence decides nothing (placeholder letters, several equal partners, a missing complement
or sequence line), the join list names the partner and the whole declared range pairs, with a
notice. This is how a connector site named on import (`rnatwine import --site`) is joined.

A self-complementary aKL core joined this way is a four-pair loop: four nucleotides in the
aKL bulge, declared on one side. The aKL entry cages, registers and tests it, and both arms
are braced as thirteen-nucleotide units, as for a complementary aKL pair. On a copy where it
stays unjoined, and on a lone tile, its arm is braced too, as an open declared loop's halves
are. Ranges index the `Sequence:` and `Structure:` lines by nucleotide. The `&` a
multi-strand design writes between strands, and the one the replicated dot-bracket writes
between copies, are not nucleotides (`pyfurnace_pk::nucleotides`).

## Placement

Copies are placed from the join geometry. Nothing in the construction knows a ring size,
an axis or a radius, and nothing assumes the assembly closes.

**Every copy is cut from the drawn tile**, and the assembly relaxes as one object. No copy is
relaxed before it is placed, on any path: the walk, a ring's belt, a facing dimer, swung arms
and a lattice. The tile's own loops and the joins close in the same continuation, under the
same cage ramp and phase gate. The report's notices say what each start was cut from. Two
rigid moves act on the drawn tile before placement, and the notices name them. A join through
a loop the tile closes on itself swings that loop's hairpin arms clear. A clasp named in
`clasp_isomer_other` has its hairpins turned 180° about their own stems
(`model::clasp::other_isomer_start`, as a single copy starts). A facing dimer's joined loop
keeps its drawn isomer, since the facing geometry seats it. The only exception is a lattice,
which starts from the staged tile by default (`template = "staged"`; see the lattice
section). The rests are the drawn ones whatever the start.

`assembly_strain_report` (on) still relaxes one free copy, its joined sites unrestrained,
for the per-copy strain figure `(E_N - N * E_1) / N`. After the assembly's relax, it also
relaxes copies cut from it (below). Nothing is placed from either, and off skips both. `assembly_reference` (fold-first placement from that relaxed copy) is retired.

Copy 0 keeps its coordinates. The joins are put in one canonical order where a spec enters
(`AssemblySpec::sort_joins`: `(a.copy, b.copy, a.site, b.site)` ascending, at `from_toml`,
`from_lattice` and `replicate`), so the walk, its fit groups and every term see the same order
however the file lists them, and a permuted join list gives a bit-identical start and result
(since 2026-10-17; before, the walk took the first join in declaration order, and the 3WJ
squares' start moved with where the closing join was written). The walk then repeatedly places
the lowest-numbered unplaced copy joined to the placed set, from its highest-numbered placed
neighbour (ties by that order), and carries it:

- the motif entry the loop selects supplies a register template, both halves in one frame
  (half I then half J, `2 * n_bp` rows, `J(k)` pairing `I(k)`). The entry is the one for the
  loop's length, except that a four-pair join is chosen by its two halves' context on the tile
  (`PlacementOptions::kl_context_select`), as the build chooses its loops
- the donating half of that template is superposed on the donating loop as drawn, which
  puts the template in the world
- the receiving half, read off the same frame, is where the partner belongs
- the moving copy is the rigid fit of its own loop onto those points

Every join between the moving copy and any placed
copy enters that one fit. A copy reached by a reciprocal pair, by three connectors at a branch
point, or closing a 2x2 block of a lattice is so placed by least squares over all of them.
With the flag off, a copy is fitted only to joins with the copy the walk reached it from, and a
second join is admitted only while the fit stays within one rung.

A join reaching two already-placed copies is never used for placement. That join is the
wrap-around of a ring, and how far its halves end up apart is the **closure measurement**:
the turn and RMS of the rigid mismatch and the separation of the join's pairs, against the
motif's rest separation and the mean over the joins the walk used. A join graph without a cycle
has none, and the report says closure is not applicable.

Copies that no join reaches from copy 0 form further components. Each component's lowest
copy is offset clear of the occupied bounding box, with a notice, because a separation is
not a join.

**Rings.** When the join graph is exactly the ordered cycle 0-1-...-(n-1)-0
(`AssemblySpec::is_single_ring`), the copies start on the belt about the join fit's axis
(`assembly_belt`, adopted; above), and the build stays the walk's. With the belt off and
`assembly_expand` on, they start on a ring construction about the copy's smallest principal
axis, and the build stays the walk's here too. Every other join graph starts from the
placement walk. A lattice
never takes either, and a notice says so if `assembly_expand` is on.

Placement is computed in nanometers and written in oxDNA units. The translation is
converted, and the rotation is unit-free.

**Start overlap.** Every assembly's notices count the nucleotide pairs of different copies
within the report's clash distance (0.60 nm) where the relax starts, worst copy pairs first
(`start_overlap`). The count leaves out base pairs (a join formed at the start, with each
partner's neighbors) and a join's own contact: one nucleotide on each of the join's two sides.
A side is its half widened by two nucleotides (`JOIN_CONTACT_FLANK_NT`, the motifs' flanks)
and its nick partners, the nucleotides of the half's own copy paired with those flanks
(`JoinHalves::new`). A seated seven-pair loop puts a flank 0.52-0.58 nm from its partner's
half. Where the joined helix continues a stem, as a duplex join coaxial with its stems does,
the partner half's end stacks on a nick partner across the nick, about 0.5 nm off. Both are the
join rather than two copies passing through each other, for every join alike. No chain
separation applies between copies: they are separate strands, so copy k's 3' end against copy
k + 1's 5' end counts like any other pair, although their indices are adjacent
(`report::clashes_between_parts`). Until batch 4 the count skipped every pair less than 12
nucleotides apart in the whole assembly's numbering (the report's `MIN_CHAIN_SEP`, which is
for neighbours along one strand), and missed exactly those copy-boundary contacts; the walk
clearance reads the same count. Copies placed through each other start in a
minimum the relax may not leave, so the expected reading is none.

**Start clearance.** A start that overlaps is cleared before the relax by moving copies,
never by softening a term. A lattice raises its free parameter (below). A walk start (chains,
strips, branched layouts, a dimer that does not face) takes the copies in placement order,
each against the copies placed before it. A copy that overlaps is translated, together with
every copy placed from it, by the least multiple of 0.25 nm up to 20 nm that clears it
(`WALK_CLEAR_STEP_NM`, `WALK_CLEAR_MAX_NM`). When nothing clears it, the step with the fewest
pairs is taken. The move runs along the screw axis of the copy's pose on the copy it was
fitted to, on the side away from the sites it overlaps. Where that pose turns less than a
degree, the move runs along the line between their centroids instead. Only the start moves:
orientations, the build and its rests are the join fit's. The moved copy's joins to earlier
copies so start open (rungs only, under the phase gate), and every join among the moved copies
stays seated. The `start clearance:` notice names each copy moved and how far. A start that
overlaps nothing is the placement as before, to the bit. A ring's starts (the belts and the
principal-axis ring) and a facing dimer keep their own constructions without clearance, and
their `start overlap:` line still reports them, as they start after the move onto the exact
ring. A relax given its start (`relax --start`, the app's carried shape) is described at that
start, not at the placement it does not use: `start overlap (the supplied start):`
(`CaseOptions::start_at`). Before it, `drawn tile:` counts the hard contacts inside one copy
(under `CLASH_HARD_NM`, 0.26 nm since P8d and 0.45 nm before, grouped by the stems they join), which no start clears; a copy cut from a design
of its own has its own line.

Under the final crossover stage a lattice's stage builds its own start from its own staged
copy, which the stage does not use. The report's `lattice start:`, `start clearance:` and
`start overlap:` lines are the first stage's (`AssemblyPlan::start_lines`).

## Ring sizes: `ring-scan`

`rnatwine ring-scan <design> --config <ring or chain> --sizes 3-8` relaxes the config's join
layout as a ring and as an open chain of each size. Per size it prints both energies,
terminations, loops formed, the ring's hard clashes, and the **closure strain**
`E_ring - E_chain`. The closure strain is what closing the last join costs, in pN·nm, per
copy, and in kT (4.28 pN·nm). Each size's ring runs the ring-start search above. The table's
`start` column names the start kept (`belt-fit`, `belt-chord` or `ring`, or `flags` where the
flags run one start only).

**Chain starts.** An open chain is floppy, and one start does not find its minimum. Every ring
is relaxed first, and then each size's chain from several starts, the lowest kept:

- `own`, the chain's own placement
- `ring`, the relaxed ring of its size opened at each join (`ring@k` puts copy `k` first)
- `ring+1`, the chain cut from the relaxed ring one copy larger (`ring+1@k` from its copy `k`)
- `ring-1`, the relaxed ring one copy smaller, opened, with one copy more on its end

That last copy is carried by the pose between the two copies before it, so its join is seated
as theirs is. It lands on copy 0 of the closed ring, so it is moved along that pose's screw
axis by the walk's clearance steps (0.25 nm, up to 20 nm) until it overlaps no copy
(`walk_one_more`). A ring whose relaxed copies are alike (`session::copies_alike`) gives one
start of each kind, which stands for all, and a ring one copy larger or smaller is used where
the scan holds that size. The `from` column names the start kept, `spread` the highest less the
lowest final energy over the `n` starts.

**When a closure is not a strain.** After the tables the scan prints a `WARNING` line for each
size whose closure means nothing as a strain: a negative closure (the ring relaxed below its
own open chain, so no chain start reached the chain's lowest fold), a chain-start spread larger
than the closure (which start the chain is kept from moves the closure by more than its size),
or a negative closure against the fitted chain. Tied ring starts get a line too.

**The fitted chain.** The chains' energies are fitted to `E_chain = n * mu + b` by least
squares over the scanned sizes. After the table, the scan prints `mu`, `b`, each size's
residual, and the closure against the fitted chain beside the closure against its own chain.

`--csv` writes the table with extra last columns: the start kept (`ring_start`), each ring
start's final energy (`ring_belt_fit_pn_nm`, `ring_belt_chord_pn_nm`, `ring_axis_pn_nm`, empty
for a start skipped) and both belt radii (`belt_fit_radius_nm`, `belt_chord_radius_nm`). Then
come the chain starts (`chain_starts`, `chain_start_spread_pn_nm`, `chain_start_energies` as
`from=E` joined by `;`) and the fit (`chain_fit_mu_pn_nm`, `chain_fit_b_pn_nm`,
`chain_fit_pn_nm`, `chain_fit_residual_pn_nm`, `closure_fit_pn_nm`, `closure_fit_kt`), and
last the warnings as codes (`closure_flags`: `negative`, `spread`, `fit_negative`, joined by `;`)
and the tied ring starts (`ring_starts_tied`), and the bent-unit belt's final energy
(`ring_bent_belt_pn_nm`, empty when it was not relaxed). The columns before them are unchanged, so
a reader of the earlier file still reads it. The scan's
relaxes skip the per-copy strain's reference solves, since the table reports no strain.

**Two phases.** A scan can run as one job per size each way, so its sizes run side by side:
`--rings-only --save-rings DIR` relaxes the rings alone and saves each as `ring<n>.rtrun`, then
`--chains-from DIR` relaxes the chains alone, their ring starts read from the saved rings (the
chain's own size, and one copy larger and smaller where saved). Each phase's CSV has its own
columns; merged per size, they give the one-job table. On RZB14-25 sizes 10-15, every ring,
chain and start energy matched the one-job scan.

The config's `[assembly]` must be a ring or a chain whose copies each join the next through
the same sites, at any size. Each site always joins the same way round, though the direction
may differ from site to site. A ribbon joining loops 1-3 from copy k to k + 1 and loop 6 from
copy k + 1 to copy k scans, as `relax` already takes it. Its `[flags]` apply to every relax. A
strip or a lattice is refused.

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
inflate = 1.2      # start cylinder radius over the lattice's own (default 1.2); raised if copies overlap
template = "drawn"   # drawn (default) | staged
```

The lattice generates its own joins (`model::lattice`), tile `(r, t)` being copy
`r * length + t`. A written config keeps the lattice rather than the expanded join list. A
closed tube needs an even row count, because the stagger would otherwise force a half-tile
step at the seam that the tile cannot make.

**The start.** A lattice never starts from the placement walk or the ring step. The walk's
seated poses are compromises between a tile's joins and do not compose into a flat lattice.
Instead, one template tile is placed on the lattice by pure translations read from directly
joined pairs in the first rows, each read in the template's own frame. A tube is then wrapped
rigidly, tile by tile, onto a cylinder of `inflate` times the closing circumference, `face`
outward. The copies are built as every assembly is, so the rest lengths are independent of the
start.

Rigid flat tiles on a cylinder can start with a joined corner through its neighbor's. Where
the start overlaps (above), the start radius is raised from `inflate` in steps of 0.05 up to
3.0, the largest `inflate` accepted, and the first radius free of overlap is kept
(`lattice::clear_start`). A sheet spreads its copies' in-plane offsets from copy 0 the same
way, from 1.0. The lattice steps and the tile's orientation are kept, so only how far apart
the joins start changes, and a start clear at `inflate` is the configured one to the bit. The
`lattice start:` line gives the radius kept. A `start clearance:` line gives the radius it was
raised from and the pairs at each. When no value clears it, the first with the fewest pairs is
kept and the line says so. `inflate` in a written config stays as configured.

**The template.** `staged` (the default) is one copy taken through the cage and axis-bend
ramps before the final relax. It is the one exception to the drawn start that every other
assembly takes. `drawn` is the design's own tile, with its loops open. The exception is kept
because the drawn start does not finish on a large tube. A 72-tile tube from the drawn tile
was still at E 38,284 with a gradient of 1.05e7, in its fourth stage, when stopped at 3,800 s.
The staged tile reached E 23,457 with all 276 loops formed and 2 hard clashes in 3,158 s. Both
runs had the free copy's solve off, and the staged run shared the machine with other work.
`folded`, the fully relaxed copy, is retired. `face = "back"` and `seam = 0` are the settings
that gave the lowest energy and fewest clashes where the alternatives were compared.

**The score.** A relaxed lattice is scored on its interior (`analysis::lattice_score`, printed
by `relax` and `export-pdb`, shown in the app's Inspect step). Interior means tiles one from
each row end (two when a row is at least eight tiles long) and, for a sheet, one row from each
edge. The score reports:

- interior joins formed (the report's register test) and their median twist error
- each interior tile's rigid-fit RMSD and half-to-half bend-twist against the free tile
  (one copy relaxed with its joined sites unrestrained)
- site pairs closer than `CONTACT_NM` (0.6 nm) between tiles that share no join, over the
  whole lattice, which is how a tube folded through itself shows
- for a tube, a least-squares cylinder through the interior tile centers, with its
  circumference and flattened width (half the circumference, what an AFM image of a
  collapsed tube measures)

All are measured on the model's coarse sites.

## Dendrimer growth

`rnatwine grow` and the app's Dendrimer setup add one unit (or a chunk of units) at a time,
each attaching to an accessible free arm, and relax between additions. Growth stops at a copy
count (0 for no limit), a time limit, or both. It can hold a target density, as an RNA
concentration in mg/mL or an occupied volume fraction, over the sphere matching the radius of
gyration. Snapshots write `copies_NNNN.cif`, `.toml` (the join list) and `.pos` (exact coarse
positions) plus a `growth.csv` row per unit. A run resumes from a snapshot's `.toml` and
`.pos`. See `rnatwine grow --help` for every option.

## Reading the report

Inter-copy joins are reported apart from the loops the design closes inside one copy. They
are the population the assembly created, and a pooled figure describes neither. Per join the
report gives the rung gap against its target, the twist-register error, the cage misfit (RMS
and worst deviation of the loop's own cage edges from their motif distances), and the angle
between the two stems the loop joins (180° is straight).

Total energy scales with the copy count, so the report also gives **per-copy strain**:
`(E_N - N * E_1) / N`. Here `E_1` is one copy relaxed under the same flags with its joined
sites unrestrained. That reference carries the copy's internal energy and no join, so the
difference is what the joins cost. Two references are solved in the same run, and `E_1` is
the lower of them:

- the **lone copy**, relaxed from the drawn tile
- each **cut copy**, cut from the relaxed assembly and relaxed again alone from where it sat

A lone copy can settle in a basin above the one its copies reach in the assembly, which reads
as a negative strain. A cut copy starts at its in-assembly geometry and loses only the joins'
restraints, so it cannot start above a copy's share of the assembly. One copy stands for all
when the relaxed copies superpose within 1e-6 nm (`copies_alike`, an exactly symmetric ring).
Otherwise every copy is cut, a lattice's included. The report gives both references, marks
the one used, and calls the strain a lower bound only when `E_N / N` is below even the lower
one.

`assembly_strain_unbraced` (on) builds both references without the kissing-loop braces of their
joined sites (`kl_fixture`, the KL stem braces, `kl_half_rigid`). A joined site is uncaged on the
one copy, so these braces would otherwise reach it and hold its halves at the drawn distances,
which the assembly's caged joins do not. Off braces them as before. The change touches only the
strain's reference copies, never a design run or the assembly itself. A loop opened by its role
in a design run keeps these braces: they hold it structured and stacked, so it moves with its
arm as a rigid body. The lattice's staged template keeps its braces either way, and `ring-scan`
skips both references, since its table reports no strain. *In the code:*
`session::CopyBaseline::e1`, `CutCopy`, `cut_copy_references`, `StrainReference`,
`CaseOptions::unbraced_kl_keys`.
