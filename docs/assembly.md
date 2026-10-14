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
declaration does; the two ends may name different keys. The `a` half stays the motif's first
half whichever copy holds the lower index: a library motif's two halves differ (the 120 deg
loop's rest its loop-entry steps at 0.891 and 0.870 nm), and ordering a join by index laid the
motif mirrored on a ring's closing join alone.

`copies` is any `N >= 1`. Nothing in the code knows a ring size: the per-copy turn is
`360 / copies` and how far a join reaches comes from the join list. No `[assembly]` block
is one copy with its pseudoknots as declared; `copies = 1` with every join inside copy 0
is the same thing written down.

Every config starts from the adopted flags, so a `[flags]` block names only what it
changes.

**A strip.** A tile whose two connectors point different ways cannot make a head-to-tail
chain: copy 2 would land on copy 0. The strip that fits alternates 2-fold interfaces, copy
`k` joining copy `k + 1` through one site both ways (`k`'s forward half to `k + 1`'s reverse
half and back), the next step through the next site:

```toml
[assembly]
copies = 8

[assembly.strip]
sites = ["1", "8"]
```

`model::assembly::strip_joins` writes the 14 joins this means, the same list as written by
hand; a strip names at least two sites, and is refused together with `[[assembly.join]]`. A
saved config writes the join list out; the app's Strip topology reads it back.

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

Per loop, the role comes from, in order: the run's `[loops]` table (a config, `--role
KEY=ROLE` on the command, or the app's edits); the design's saved `<name>.loops.toml` beside
its `.dat`; the `loop_roles_default` flag. A role naming a loop the design does not declare
is refused.

| `loop_roles_default` | a loop no table names |
|---|---|
| `"ask"` (adopted 2026-10-13) | drawn within `CLOSE_LOOP_NM` (4.15 nm): close. Drawn farther apart and joined across copies by the run's assembly (`AssemblySpec::sites_joined_across`): join, source `joined`. Otherwise **undecided** |
| `"drawn"` (adopted until 2026-10-13) | drawn more than `OPEN_LOOP_NM` (10 nm) apart: open; otherwise close |
| `"close"` (the legacy set) | close |

The `"ask"` threshold is the widest loop a drawn tile closes on itself: the clasp of the
deposited barrel tile, drawn 4.148 nm apart; every other loop drawn closed sits at 0.5-0.7
nm. A connector to another copy is declared the same way as a loop inside the tile, and a
reachability test that would tell them apart is not in the model, so a loop drawn farther
apart than the clasp gets a role from the run or the designer, not from a distance. The
`"drawn"` rule's 10 nm closed some connectors on their own tile (a strip tile's join drawn
9.9 nm apart folded the tile) and some internal loops it could not tell from them.

A solve does not start while a loop is undecided (`session::require_roles`): a relax, score,
ring scan, A/B, growth or break test, and an export that solves first, refuse with
`UndecidedLoops`, which names each loop (key, halves, drawn distance) and the three ways to
decide it: `--role KEY=ROLE` on the command, a `[loops]` table in the `--config`, or
`rnatwine loops <design> --role KEY=ROLE --save`. The refusal comes before anything is
solved, the free copy of an assembly included; the free copy reads the assembly's joined
sites as joined. A command that only lists, looks or exports the drawing goes on: `rnatwine
loops`, the import report, the app's viewer, `validate`, `export-pdb --built` and the
blueprints build an undecided loop with the `"drawn"` rule's role (`provisional_role`) and
say so. In the app the undecided loops lead the "Needs a decision" group, marked "needs a
role", and Relax is refused with a message pointing to Assemble > Kissing loops until each
has a role. `open` and `join` build the same model; a `join` loop is also a joined site in the
app's copies setup.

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

Every build (CLI and app; lone tile, copies, lattice, growth) resolves the roles through
one function, `session::loop_roles_for`, so the rule is applied the same way everywhere. A
loop left open is reported as `KL left open` and is not counted in the `KL formed`
fraction. `rnatwine loops <design>` lists the loops, the undecided and those needing a
decision first; with `--config` the loops its `[assembly]` joins read as joins.
`--role 1=close --save` writes the roles file; an undecided loop, and a join the run's
assembly gives, are not written.

**Join partners.** In the copies setup each joined site pairs, on the next copy, with
itself by default or with another joined site (`assembly_ui::Layout::partners`), so a
cross-site join is set up without writing the join list by hand. A site whose forward half
sits on the other edge of the tile joins the other way round (`Layout::reversed`: `a = {copy
k + 1, site}`, `b = {copy k, partner}`); a file that joins it so is read back into the same
layout (`assembly_ui::infer`, which reads each site's direction from its first join), and
the app keeps it, though it has no control to set it.

## Joins through a loop that closes on its own tile

A kissing loop the tile closes on itself (halves drawn within `OPEN_LOOP_NM`, 10 nm, whether
drawn closed or a clasp the relax pulls shut; a geometric test of where the copies start,
which does not follow the role rule) can still join copies: two copies swap partners, each copy's 5' half pairing the other copy's 3' half. The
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

Only the start is placed so. The build and its rests come from the join fit above, as for
any assembly. The facing start is cut from the drawn tile, the joined loop in its drawn isomer
and the junctions as drawn: `u` is read on the tile, and the facing pose itself makes the
isomer pairing, so the joined loop is not turned for `clasp_isomer_other` (any other loop
named there is) and a junction-state pivot that opens the loop would fight it. Every junction
state starts from that tile; the state's pivots act in its rests.

The offset `d` (`assembly_facing_offset_nm`) is chosen by relaxing from each of 3, 4 and 5 nm
(`FACING_OFFSETS_NM`) and keeping the lowest final energy, without reference to any deposit;
the report lists all three. A supplied start replaces the placement and skips the search.

### A ring of three or more copies: the belt placement

A single ring (the ordered cycle 0-1-...-(n-1)-0, `n >= 3`, every join mapped onto the next
one copy on) STARTS on a flat belt (`assembly_belt`, `belt_poses`): the n-copy analogue of the
facing dimer. The join fit's motion from copy 0 to copy 1 is a screw, a turn about an axis
and a rise along it; repeated, it builds a helix that does not close. The belt keeps that
axis and replaces the screw by its closed counterpart: copy `k` is copy 0, as the fit places
it, turned `k * 360 / n` degrees about the axis with no rise. Each copy so keeps the
orientation its join gives it relative to the axis; only the turn per copy and the rise
change, and the joins open by what that costs. Copy 0 is first moved straight out from the
axis until its centroid lies at the belt's radius (`BeltRadius`): the join fit's own, the
**chord radius** (`assembly_belt_chord`, `chord_radius_nm`), or a set one
(`assembly_belt_radius_nm`). The fit places copy 1 a chord `2 r_fit sin(turn / 2)` from copy
0 across the axis; `n` copies `360 / n` degrees apart keep that chord at
`r_n = r_fit sin(turn / 2) / sin(pi / n)`, so at the chord radius neighbouring copies sit as
far apart as the fit places them. The fit's rise is not part of the chord kept, as the belt
has none. At the size the fit's own turn closes (`360 / turn` copies) the two radii agree;
above it the fit's radius lays the copies through each other, and below it closer together
than their joins hold them. The start notice gives the radius used, which one it is, and the
other.

Only the start is placed so, cut from the drawn tile.
The build and its rests are the walk's, which keeps every join seated; `assembly_expand`'s
ring construction, whose axis is the copy's smallest principal axis rather than the joins',
is not applied to such a ring, and a notice says so. With `assembly_symmetric` the ring is
then solved exactly symmetric from the belt. The screw is read on the copy placed from, its
joined loops open, not on the arms the walk swings for a loop that closes on the tile (the
swing only keeps the walk's copies apart; on a belt it would turn every join away from the
axis); a copy whose partner slot is its own other half gives no turn, and the swung copy is
used. The radius matters, since the relax keeps the arrangement the start sets; the
ring-start search below relaxes from both the fit's and the chord radius. No other radius is
searched.

The belt and `assembly_expand`'s ring suit different rings: the belt a ring whose copies sit
as their joins turn them, the ring a flat tile drawn to lie in the ring's plane, where the
join fit of a copy against its neighbour can give a turn far from `360 / n`. With
`assembly_belt` and `assembly_expand` on and no radius set, the run relaxes from up to three
starts (`RingStart`): the belt at the fit's radius, the belt at the chord radius, and the
ring. Each is a full relax with its own junction-state search; the run keeps the lowest final
energy, without reference to any deposit, and the report lists every start with its radius
and energy (`ring starts relaxed`) and names the flags that run the kept one alone
(`assembly_belt_chord` picks the chord radius, `assembly_expand = false` drops the ring). The
chord start is skipped when its radius is within 1 % of the fit's (`BELT_CHORD_SKIP_FRAC`),
where it would repeat the fit's start. A set radius, a supplied start, or either flag off runs
one start only. The TetGI-T trimer (`experimental_set_2026-10-10`, `tetgit_trimer.toml`;
fit turn 145.1 degrees, fit radius 3.92 nm, chord radius 4.32 nm) relaxes to E 72.092940 from
the fit's radius, 70.085490 from the chord radius and 11,539.14 from the ring, and keeps the
chord start. Over 23 ROAD ring sizes (`road_assemblies_2026-10-13`) the three-start search
reproduced the lowest of the separately run starts to within 1 pN nm at 18 sizes, found a
lower one at 4 (Trapazoid-120 at 3 and 5 copies by 154.2 and 96.1) and a higher one at one
(3H-3DT at 7 copies, 4,082.70 against 4,050.13): the ring relaxes terminate abnormally, and a
start differing by 0.004 nm in radius can settle in another minimum.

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

## Solving a ring as exactly symmetric

`assembly_symmetric` (on by default since 2026-10-09; off in the legacy set) solves an
assembly of two or more identical copies as an exact cyclic ring (`solve::symmetry`). The minimiser's variables are copy 0's coordinates; copy `k`
is copy 0 turned `k` times by `360 m / n` degrees about one axis, where `m` (`sectors`) is 1
for copies numbered in ring order and another number prime to `n` for a ring numbered out of
order. Only that turn is imposed: copy 0's place and orientation relative to the axis are its
own coordinates, so the ring's radius and each copy's tilt and spin relax. The images are
proper rotations, never reflections. A single copy, and an assembly's one-copy reference
solve, are solved as without the flag.

**The ring.** The axis is fitted once per fold, to that fold's start as given, and the start
is moved onto the ring. The reduced pre-solves (`rigid_stage`, `dom_bend`, `bend_polish`) then
run from it as without the flag; they move each copy's bodies on their own, and a stalled
drive leaves the copies apart (on the three-copy ring one arm differed by 6 nm from copy to
copy). Their result is put back on the ring by keeping one copy whole: each copy's own ring
(the copy turned onto every place) is scored and the lowest in energy is the start of the
first solve. A mean over the drifted copies would blend their poses into none of them.
Skipping the pre-solves instead cost the dimers their fold (young 6HB-C dimer from the facing
and walk starts 717.7 and 7,155 pN nm, against 638.1 and 657.5 with them). The report line says which copy was kept and how far
the pre-solves' result lay from the ring. One rigid fit
of every copy onto its successor gives the turn, rounded to whole sectors; under that exact
turn the axis point is fitted by least squares, and any rise along the axis is dropped. The
start is moved onto the nearest exact ring with each copy's shape kept: copy 0's shape is the
mean of every copy rigidly superposed on it, posed by a rigid fit onto the mean of every copy
turned back onto copy 0's place. (Averaging the turned-back copies directly would blend copies
that sit at different orientations, as a placement walk's helix does, into one distorted
copy.)
Every solve after that (stiffness continuations, final relax, curl polish, stall kicks, clasp
retightening) runs over copy 0. Each evaluation is the whole assembly's energy at the
expansion, its gradient folded back onto copy 0 by turning each copy's rows into copy 0's
frame and summing; the fold is the transpose of the expansion. The final crossover stage
refits to the first stage's exact ring. The result is symmetric to rounding, and the
observer of a solve sees every copy.

**Built for the ring.** Two things the build reads would otherwise differ from copy to copy.
The phase gate reads where the solve starts, so the start and the gate's geometry are moved
onto the nearest exact ring in the build (`CaseOptions::symmetric_ring`), before the gate
reads them: from a placement walk the gate otherwise rested the loops of different copies
differently (gradient asymmetry 0.26 on the five-copy ring). And restraints chosen on the
built geometry by a threshold or a tie (coaxial junction struts, seam stack steps, seam
braces) fall either way by rounding from copy to copy on an ideal drawing; after the model
is assembled every stretch edge and bending triple is given its image in every copy, as many
times as the copy that carries it most (`ring_close_restraints`; matched by stiffness, a
present restraint keeps its built rest). The report line under `symmetry` gives the number
added: 15-30 edges on the five-copy ring, whose start asymmetry falls from 1-3e-5 to 1e-13
or below. The placed
copies the rests are read from are left as placed: a placement walk is a helix far from any
ring (2.2 nm from it on the TetGI-T trimer), and the nearest ring would open its joins. Where
a walk placement leaves copies' join rests different, the asymmetry stays and is reported
(2.2e-3 on the five-copy ring started from its walk).

**Copies modelled alike.** A symmetric minimum is a minimum of the unconstrained assembly
only when the energy treats every copy alike. An assembly whose joins do not map onto
themselves one copy on (a join from copy `k` loop `s` to copy `k'` loop `s'` needs one from
`k + 1`, `s` to `k' + 1`, `s'`; `model::assembly::not_a_ring`), a lattice, or copies no turn
carries onto each other, is not a ring: it is built and solved without the constraint (no
start projection, no restraint closure), and the report's `symmetry` line says why. For a
ring, the fold then checks the energy at the
symmetric start: copy `k`'s gradient must be copy 0's turned onto it
(`gradient_asymmetry` at most `ALIKE_TOL` = 1e-6 of the largest component). The `symmetry`
report line gives the turn, the axis, how far the start moved and the asymmetry; above the
tolerance it is tagged COPIES NOT MODELLED ALIKE, with the cause where the fold recognises
one. The known cause is the propeller term at `propeller_live_shaft = false` (the default
before 2026-10-09): each crossover is read about a shaft fixed in space at build, so a copy
turned into another's place is priced differently. The symmetric solve then still runs, to a
constrained minimum.

Measured (a 1,158-nt three-copy ring with no propeller records; a 1,440-nt dimer, two forms;
timings from the first version, before the pre-solve projection and restraint closure):

- Gradient asymmetry at the symmetric start: 8.5e-12 to 3.8e-10 on the ring; 0.97 and 0.44
  on the dimers at `propeller_live_shaft = false`, 4.9e-10 and 5.3e-10 at `true`.
- Each symmetric ring result relaxed again without the constraint, through the whole staged
  fold, returns to its energy within 1e-6 pN nm (five results).
- Fewer iterations, not cheaper ones: each evaluation still costs the whole assembly. Solve
  time against the unconstrained relax from the same start, run side by side: 156 vs 260 s,
  75 vs 122 s, 68 vs 97 s, and 43 s against an unconstrained run that reached the iteration
  cap at 240 s.
- It cannot reach an asymmetric minimum: from one start the unconstrained relax broke the
  symmetry and ended 8.8 pN nm lower (iteration cap), where the symmetric one converged.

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
of choosing it by arm type; `assembly_palindromic_sites` (on) lets a join name a
half-declared loop. Its sequence chooses the paired core when it can (self-complementary, or
exactly one complementary half-declared loop; the flanks stay linkers; a unique partner that
pairs more bases than the loop's own palindromic run is the partner, so a sticky end whose
letters contain a short palindrome pairs its whole duplex); when it decides
nothing (placeholder letters, several equal partners, no complement, no sequence line), the
join list names the partner and the whole declared range pairs, with a notice. This is how a
connector site named on import (`rnatwine import --site`) is joined. Ranges index the
`Sequence:` and `Structure:` lines by nucleotide: the `&` a multi-strand design writes between
strands, and the replicated dot-bracket between copies, is not a nucleotide
(`pyfurnace_pk::nucleotides`).

## Placement

Copies are placed from the join geometry. Nothing in the construction knows a ring size,
an axis or a radius, and nothing assumes the assembly closes.

**Every copy is cut from the drawn tile**, and the assembly relaxes as one object: no copy is
relaxed before it is placed, on any path (the walk, a ring's belt, a facing dimer, swung arms,
a lattice). The tile's own loops and the joins close in the same continuation, under the
same cage ramp and phase gate. The report's notices say what each start was cut from. Two
rigid moves act on the drawn tile before placement and are named in the notices: a join
through a loop the tile closes on itself swings that loop's hairpin arms clear, and a clasp
named in `clasp_isomer_other` has its hairpins turned 180 degrees about their own stems
(`model::clasp::other_isomer_start`, as a single copy starts). A facing dimer's joined loop
keeps its drawn isomer, since the facing geometry seats it. The only exception is a
lattice, which starts from the staged tile by default (`template = "staged"`; see the lattice
section). The rests are the drawn ones whatever the start.

`assembly_strain_report` (on) still relaxes one free copy, its joined sites unrestrained,
for the per-copy strain figure `(E_N - N * E_1) / N`; nothing is placed from it, and off
skips it. `assembly_reference` (fold-first placement from that relaxed copy) is retired.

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
(`AssemblySpec::is_single_ring`), the copies start on the belt about the join fit's axis
(`assembly_belt`, adopted; above), the build staying the walk's. With the belt off and
`assembly_expand` on, they start and are built from a ring construction about the copy's
smallest principal axis. Every other join graph starts from the placement walk. A lattice
never takes either; a notice says so if `assembly_expand` is on.

Placement is computed in nanometres and written in oxDNA units; the translation is
converted, the rotation is not.

**Start overlap.** Every assembly's notices count the nucleotide pairs of different copies
within the report's clash distance (0.60 nm) where the relax starts, worst copy pairs first
(`start_overlap`). Base pairs (a join formed at the start, with each partner's neighbours) are
not counted, and neither is a join's own contact: one nucleotide in each of the join's two
halves, each half widened by two nucleotides (`JOIN_CONTACT_FLANK_NT`, the motifs' flanks). A
seated seven-pair loop puts a flank 0.52-0.58 nm from its partner's half, which is the loop and
not two copies passing through each other. Copies placed through each other start in a
minimum the relax may not leave; none is the expected reading.

**Start clearance.** A start that overlaps is cleared before the relax, by moving copies and
never by softening a term. A lattice raises its free parameter (below). A walk start (chains,
strips, branched layouts, a dimer that does not face) takes the copies in placement order, each
against the copies placed before it: one that overlaps is translated, together with every copy
placed from it, along the screw axis of its pose on the copy it was fitted to (along the line
between their centroids where that pose turns less than a degree), on the side away from the
sites it overlaps, by the least multiple of 0.25 nm up to 20 nm that clears it
(`WALK_CLEAR_STEP_NM`, `WALK_CLEAR_MAX_NM`; the fewest pairs when nothing clears it). Only the
start moves: orientations, the build and its rests are the join fit's, so the moved copy's
joins to earlier copies start open (rungs only, under the phase gate) and every join among the
moved copies stays seated. The `start clearance:` notice names each copy moved and how far. A
start that overlaps nothing is the placement as before, to the bit. A ring's starts (the belts
and the principal-axis ring) and a facing dimer keep their own constructions and are not
cleared; their `start overlap:` line still reports them.

Under the final crossover stage a lattice's stage builds its own start from its own staged copy,
which the stage does not use; the report's `lattice start:`, `start clearance:` and `start
overlap:` lines are the first stage's (`AssemblyPlan::start_lines`).

## Ring sizes: `ring-scan`

`rnatwine ring-scan <design> --config <ring or chain> --sizes 3-8` relaxes the config's join
layout as a ring and as an open chain of each size and prints, per size, both energies,
terminations, loops formed, the ring's hard clashes, and the **closure strain**
`E_ring - E_chain`: what closing the last join costs, in pN·nm, per copy, and in kT (4.28
pN·nm). Each size's ring runs the ring-start search above; the table's `start` column names
the start kept (`belt-fit`, `belt-chord` or `ring`; `flags` where the flags run one start
only). `--csv` writes the table, with the start kept (`ring_start`), each start's final
energy (`ring_belt_fit_pn_nm`, `ring_belt_chord_pn_nm`, `ring_axis_pn_nm`; empty where a start
was not run) and both belt radii (`belt_fit_radius_nm`, `belt_chord_radius_nm`) as the last
columns. The config's `[assembly]` must be a ring or a chain whose
copies each join the next through the same sites (any size), each site always the same way
round, which may differ from site to site (a ribbon joining loops 1-3 from copy k to k + 1 and
loop 6 from copy k + 1 to copy k scans; `relax` already took it); its `[flags]` apply to every
relax. A strip or a lattice is refused.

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

Rigid flat tiles on a cylinder can start with a joined corner through its neighbour's. Where
the start overlaps (above), the start radius is raised from `inflate` in steps of 0.05 up to
3.0, the largest `inflate` accepted, and the first radius with no overlap is kept
(`lattice::clear_start`); a sheet spreads its copies' in-plane offsets from copy 0 the same
way, from 1.0. The lattice steps and the tile's orientation are kept, so only how far apart the
joins start changes, and a start clear at `inflate` is the configured one to the bit. The
`lattice start:` line gives the radius kept, and a `start clearance:` line the radius it was
raised from and the pairs at each. When no value clears it, the first with the fewest pairs is
kept and the line says so. `inflate` in a written config stays as configured.

**The template.** `staged` (the default) is one copy taken through the cage and axis-bend
ramps before the final relax: the one exception to the drawn start every other assembly
takes. `drawn` is the design's own tile, loops open. The exception is kept because the drawn
start does not finish on a large tube: a 72-tile tube from the drawn tile was still at E
38,284 with a gradient of 1.05e7, in its fourth stage, when stopped at 3,800 s, where the
staged tile reached E 23,457 with all 276 loops formed, 2 hard clashes, in 3,158 s (both
with the free copy's solve off; the staged run shared the machine with other work). `folded`,
the fully relaxed copy, is retired. `face = "back"` and `seam = 0` are the settings
that gave the lowest energy and fewest clashes where the alternatives were compared.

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
