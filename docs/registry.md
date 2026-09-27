# Design registry

How designs are located by name. The repository ships no design data, so the registry
lives with the data. The CLI and the app also take a design path directly and need no
registry for that.

The shipped `cargo test` suite does not use the registry: it runs on synthetic designs
from `rnatwine-fixture` ([fixture.md](fixture.md)). Tests that need real designs live in
a separate dev-test crate kept beside the data, outside the repository.

---

## `rnatwine-core/src/registry.rs`

### The `RNATWINE_DESIGNS` format

Unset or empty means no designs are available, which is not an error: `from_env`
returns `None` and callers skip.

Otherwise it is one or more entries joined by the platform path separator (`:` on Unix,
`;` on Windows). Each entry is one of:

| entry | meaning |
|---|---|
| a directory of per-design subdirectories | `<root>/<name>/<name>.dat` and siblings |
| a flat directory of designs | `<root>/<name>.dat` and siblings |
| a registry **file** | TOML, below |

A root is scanned for both layouts, one level deep (`scan_root`), so a folder holding
some designs loose and others in subdirectories resolves all of them. One level, not a
walk: recursing would pull `target/` and output folders into a scan of a working
directory. `rnatwine_run::discover::scan` uses the same depth rule.

A registry file:

```toml
# Paths are relative to this file unless absolute.
roots = ["../my_designs", "../more_designs"]

# Which sibling design supplies the undeformed kissing-loop reference for which design.
[references]
some_variant = "some_base"

# Optional recorded results that a design-reading test compares against.
[goldens.some_variant]
energy = 48.189811
termination = "converged"
kl_formed = 1
kl_total = 1
```

Windows paths belong in TOML literal strings (`'C:\designs'`) or use forward slashes: in
a basic string the backslash starts an escape, the file does not parse, and the fallback
below silently drops `[references]` and `[goldens]`.

A file that is not readable TOML is not an error: its parent directory is used as a
root instead (`read_registry_file`).

### Resolution

`Registry::resolve(spec)` returns `None` when the specification is empty or resolves to
no designs. An entry that does not exist is reported on stderr and skipped, so a path
list with one stale entry still delivers the roots that are there.

`registry::from_env()` is the process-wide registry, read at first use and cached.
`skip_notice(what)` is the one line a caller prints when it skips for want of design
inputs, so `grep SKIP` over a run finds every instance.

### The reference mapping

`reference_for(name)` returns the `(reference_dat, reference_txt)` pair from the
`[references]` table, or `None`. There is no computed fallback: whether a design can
supply its own kissing-loop template depends on the maximum rung gap in its built
coordinates, which is not cheap enough to decide during path resolution, and a guessed
reference would change the physics silently. A design with no entry is built with no
reference, and `build_case` reports which template it used.

A reference is read only by the `coarse` and `coarse+intra` template families. The
default `motif` family and the `deposited*` families build their template from baked
constants and never need one.

### Goldens

`golden(name)` returns the `[goldens.<design>]` table, with typed accessors
`golden_f64`, `golden_usize`, `golden_str`. `None` means no expectation was recorded;
a caller treats that as "assert the invariants and report the numbers", never as a
pass.

---

## `rnatwine-run/src/loader.rs`

`loader::paths(name)` returns the `.dat`, forces `.txt`, structure `.txt` and optional
reference pair for a named design, or `None` when no registry is configured or it holds
no design of that name. The caller skips on `None`.

---

## `rnatwine-core/src/io/pyfurnace_json.rs`

The pyFuRNAce design `.json` beside the `.dat` is the only declaration of a design's motif
cells, which `motif_lock` cages. `read(dat_path)` maps each grid cell to global nucleotide
indices.

### How a grid cell becomes a global nucleotide index

A cage applied to the wrong nucleotides is silently wrong, so the mapping mirrors the
exporter's own tracer rather than reading the picture strings by inspection. Every
character of a strand's picture occupies one grid cell, box-drawing characters included;
the corner characters turn the travel direction (one swaps the direction pair, the other
negates the swap); only IUPAC characters record a nucleotide. A `5` or `3` marks a chain
terminus, a junction the assembly cannot join through.

For each cell this gives which grid positions hold nucleotides and which cell-edge
positions are junctions, ordered as the exporter orders them: left and right edges by
growing `(y, x)`, top and bottom by growing `(x, y)`. Within a row the i-th right-edge
junction of a cell meets the i-th left-edge junction of the next; between rows the i-th
bottom-edge junction meets the i-th top-edge junction of the row below, ordered by
column. Roles need not alternate: the exporter joins strands by position adjacency and
inverts one when two like ends meet, so a cell-strand may be traversed either way, and one
traversed backwards contributes its sequence reversed.

Invariant: every cell-strand carrying a sequence occupies one contiguous run of global
indices. That reduces the problem from reproducing the exporter's two-dimensional
assembler to ordering the runs.

### The walk is accepted only against the design's own sequence

A component of the join graph with a free end is walked from it. A component with none is
closed in the drawing, and the exporter cut it at a point that depends on its own join
order, so every rotation and both directions are tried. A candidate is accepted only when
it spells one of the design's `.top` strands exactly, and only when exactly one candidate
does. Candidates are deduplicated on where they put the nucleotide-bearing runs, so two
rotations differing only in a sequence-free strand are not an ambiguity.

The check uses the full IUPAC alphabet, per strand (`read_strand_sequences_iupac`;
`read_sequence_iupac` is its concatenated form, `is_placeholder` asks whether a symbol is
determined). `read_sequence` applies the upstream four-base filter and returns an empty
sequence for a design carrying any degenerate code, against which a mapping would verify
nothing.

### Graceful absence

A missing or unparseable export, a version outside `SUPPORTED_VERSIONS`, a `.top` that
yields no strand, an unresolvable walk, or a cell whose indices do not read back its own
sequence all yield `None` and a notice. None is an error, and the export is never a
required input.

One inconsistency in the exporter's files is handled explicitly: a strand may be written
with its first and last coordinates moved into `coords.dummy_ends` while its `sequence`
still counts them. Where the counts say so the pair is spliced back; otherwise the strand
yields no coordinates and its cell is skipped rather than caged on shifted ones.
