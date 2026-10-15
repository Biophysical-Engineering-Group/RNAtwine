# Synthetic test designs

`rnatwine-fixture` (a dev-dependency, `publish = false`) writes complete design files for
tests, so the shipped `cargo test` suite reads only synthetic designs and needs no registry.
Tests that need real designs live in a separate dev-test crate kept beside the data, outside
this repository.

## What a fixture is

`write(tag, &plan)` writes a `.dat` / `.txt` / `_forces.txt` triple into a scratch directory
of its own and returns a `Fixture`: the paths plus the indices a test asserts against
(`first_range`, `first_key`). The directory (`scratch(tag)`) is cleared on the way in, so a
stale fixture can never pass for a result.

- **Geometry** comes from `rnatwine_core::model::helixfit::ideal_duplex` under
  `HelixParams::default`, so every declared pair sits at the model's own A-form rung length.
  A change to the five shape parameters follows through here. Coordinates are written in
  oxDNA units, as an export writes them.
- **Topology.** A design is two helices side by side, antiparallel, each carrying one loop
  block (`LOOP_BP` = 6 pairs) between two stems (`STEM_BP` = 8). Their open ends are adjacent,
  so the covalent step joining them is one crossover rest length (`CROSSOVER_REST_NM`). The
  design is one molecule whose every step is one a real backbone can take. Hairpin turns have
  `TURN_NT` = 2 unpaired nucleotides on a circular arc, every step one ideal strand step. A
  turn of zero nucleotides would make a step one rung long, which is the crossover
  classifier's own threshold.
- **Single molecule.** A kissing loop's declared indices address the dot-bracket directly,
  free of `&` separators that would displace them.

## The shapes

| constructor | design |
|---|---|
| `two_loops(tag, Declare::Both)` | an ordinary design, both loops fully declared |
| `two_loops(tag, d)` with another `Declare` | the first loop half-declared (`HalfFirst`, `HalfFirstExternal`) or absent from the dict (`DropFirst`, `DropFirstExternal`); the `*External` variants also unbracket the range, so the loop points out of the design |
| `two_loops_without_loop_traps` | loop pairs left out of the forces file, so the cage has no stack edges of its own to replace |
| `one_open_loop` | one loop declared across the two helices, open at the built geometry |
| `labelled(tag, label)` | the shape a solve test picks by label: `"open"`, `"bare"` (closed, pairs never annotated), anything else closed and fully annotated |

The dropped variants exist to be compared with the half-declared ones: the same design and
dot-bracket with the entry gone. A half-declaration must give the same model as that.
