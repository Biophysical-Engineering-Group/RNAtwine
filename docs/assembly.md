# Multi-copy assembly

A design meant to be used as several copies joined into a closed shape cannot say so in
its own export: the pseudoknot annotation names index ranges in one molecule, so a
connector whose partner lives in another copy has to be declared as if it folded back on
itself. Solving that declaration solves a different structure.

The `[assembly]` block says what the export cannot.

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
pseudoknot and `b` the reverse half, so the pairing runs antiparallel exactly as the
design's own declaration does, and the two ends may name different keys.

`copies` is any `N >= 1`. Nothing in the code, the tests or the constants knows a
particular ring size: the per-copy turn is `360 / copies` and the number of steps a join
reaches forward comes from the join list. A ring of any size is a config change.

No `[assembly]` block at all is one copy with its pseudoknots exactly as declared, which
is every design's existing behaviour — the same case, the same solve, the same export.
`copies = 1` with both ends of every join in copy 0 is that behaviour written down.

## Refusals

Read at config load, so a contradictory block never reaches a solve:

- `copies = 0`
- a join naming a copy the run does not have
- a join whose two ends are the same site of the same copy
- one `(copy, site)` supplying the forward — or the reverse — half of two joins: a loop
  has one partner
- `copies > 1` with no joins, which is several unconnected copies rather than an assembly
- an unknown key anywhere in the block

A join naming a pseudoknot key the design does not declare is refused when the model is
built, where the design's own key list is in hand to name in the message.

## What is built

Each copy is a separate molecule, so the copies are strands and no backbone edge, bending
triple, exported chain or O3'-P measurement crosses between them — see `strands.md`.

For each copy the coordinates, the pairing, the pseudoknot list, the dot-bracket, the
strand boundaries and the design export are replicated with that copy's index offset.
Then, for each join:

- the intra-copy pairs of both named pseudoknots are removed from the copies that name
  them, so a site in a join is never also closed internally;
- the inter-copy pairing is added as a kissing loop of the same length, keyed
  `<site>#<copy>-><site>#<copy>`;
- the joined sites' brackets are cleared from the replicated dot-bracket, because the
  format cannot name a partner in another copy and leaving them would declare a pairing
  the model does not carry. The pairing travels on the loop list instead.

Nothing else changes. The cage, the register template and the formed test come from the
motif library entry the loop's own length selects, so a joined site is restrained exactly
as the intra-copy one it replaces.

## Placement

The copies are placed from the join geometry. Nothing in the construction knows a ring
size, an axis or a radius, and nothing assumes the assembly closes.

Copy 0 keeps the design's own coordinates. The walk then repeatedly takes the first join
in declaration order with exactly one end already placed, and carries the other copy:

- the motif entry the loop length selects supplies a **register template**, its two
  halves in one frame — half I then half J, `2 * n_bp` rows, `J(k)` pairing `I(k)`. That
  template is the library's statement of where a partner loop sits relative to a donor
  loop; the entries carry no separate partner-half transform and none is invented here.
- the donating half of that template is superposed on the donating loop as the design
  drew it, which puts the template in the world;
- the receiving half, read off the same frame, is where the partner belongs;
- the moving copy is the rigid fit of its own loop onto those points.

Every join between the same two copies enters that one fit, so a copy reached by a
reciprocal pair, or by three connectors at a branch point, is placed by least squares
over all of them. The walk counts nothing: a cycle, a chain and a tree are the same
traversal over different join lists.

A join reaching two copies the walk has already placed is never used. That is the
wrap-around of a ring, and how far its halves end up apart is the **closure
measurement** — reported as the turn and RMS of the rigid mismatch and as the
separation of the join's own pairs, against the separation the motif rests them at and
against the mean over the joins the walk did use. A join graph with no cycle produces no
such join, and the report then says closure is not applicable rather than printing a
number for it.

Copies no join reaches from copy 0 are a disconnected join list. Each further
component's lowest copy is offset clear of the bounding box already occupied, and the
notice says so, because a separation is not a join.

Placement is computed in nanometres and the coordinates it writes are in oxDNA units;
the translation is converted and the rotation is not.

## Reading the report

Inter-copy joins are reported apart from the loops the design closes inside one copy:
they are the population the assembly created, and a pooled figure describes neither. Per
join the report gives the rung gap against its own target, the twist-register error, the
cage misfit — the RMS and worst deviation of the loop's own cage edges from the motif
distances they rest on — and the angle the two stems the loop joins make, where 180
degrees is straight.

Total energy scales with the copy count and cannot be compared across copy counts, so the
report also gives **per-copy strain**: `(E_N - N * E_1) / N`, where `E_1` is one copy
relaxed under the same flags with the joined sites left unrestrained. That reference
carries the copy's own internal energy and no join, so the difference is what the joins
cost. It is solved in the same run, and the report names it, because a reader cannot
reconstruct the subtraction from a single run's output otherwise.
