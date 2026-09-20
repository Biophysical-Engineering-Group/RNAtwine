# Design registry

How designs are located. The repository ships no design data: an export belongs to
whoever designed it, so the registry lives with the data.

---

## `rnatwine-core/src/registry.rs`

### Resolving RNATWINE_DESIGNS entries

From `pub fn resolve(spec: &str) -> Option<Self>`.

Resolve a `RNATWINE_DESIGNS`-shaped specification.

Returns `None` when the specification is empty or resolves to no designs
at all. Entries that do not exist are reported on stderr and skipped
rather than failing the whole resolution: a path list with one stale
entry should still deliver the roots that are there.

### Reference resolution order

From `pub fn reference_for(&self, name: &str) -> Option<(PathBuf, PathBuf)>`.

The `(reference_dat, reference_txt)` pair for a design, if it takes one.

Explicit `[references]` first; then the computed fallback described in
the module docs. `None` means `build_case` is called without a
reference, which is correct for a design that carries its own closed
loop.

### The `RNATWINE_DESIGNS` format

Design inputs are located via **`RNATWINE_DESIGNS`**.

This repository ships no design data: a PyfuRNAce export (the `.dat`/`.top`
pair, forces file, and pseudoknot annotation) belongs to whoever designed
it, so the registry lives with the data, not in the repo.

#### What `RNATWINE_DESIGNS` may be

Unset or empty means no designs are available, which is not an error:
`from_env` returns `None`, and callers are expected to skip.

Otherwise it is one or more entries joined by the platform path separator
(`:` on Unix, `;` on Windows). Each entry is one of:

| entry | meaning |
|---|---|
| a directory of per-design subdirectories | `<root>/<name>/<name>.dat` and siblings |
| a flat directory of designs | `<root>/<name>.dat` and siblings |
| a registry **file** | see below |

A single root is scanned for both directory layouts, one level deep. A
folder holding some designs loose and others in subdirectories resolves
all of them.

A registry file is TOML with an optional `roots` list and an optional
`[references]` table:

```toml
#### Paths are relative to this file unless absolute.
roots = ["../my_designs", "../more_designs"]

#### Which sibling design supplies the undeformed reference for which design.
#### Omit a design and the fallback rule below decides.
[references]
some_variant = "some_base"
```

Windows paths belong in TOML **literal** strings (`'C:\designs'`) or with
forward slashes: in a basic string (`"C:\designs"`) the backslash starts an
escape, the file does not parse, and the fallback below silently drops the
`[references]` and `[goldens]` tables.

If the file is not TOML this module can read, that is not an error: the
file's own parent directory is used as a root instead.

A registry file may also carry `[goldens.<design>]` tables recording what a
design is expected to fold to. See `Registry::golden`.

#### The reference mapping is data, not code

Some designs cannot supply their own kissing-loop template, so
`build_case` wants an undeformed sibling as
`reference_dat` / `reference_txt`. Which sibling is a property of the design
set, so it lives with it, in a registry file's `[references]` table.

There is no computed fallback: whether a design can source its own template
depends on the maximum rung GAP in the built coordinates, not on `dE` and not
on the dot-bracket. A design with no entry is built with no reference, and
`build_case` reports which template it used.

### from_env

From `pub fn from_env() -> Option<Self>`.

Resolve from the environment.

`None` when `ENV_DESIGNS` is unset, empty, or points at nothing that
holds a design. Callers skip on `None`; they do not fail.

### golden

From `pub fn golden(&self, name: &str) -> Option<&toml::value::Table>`.

The recorded expectations for a design, from the registry file's
`[goldens.<design>]` table.

`None` when no registry file declared one. Callers must treat that as
"assert the invariants, report the numbers", never as "pass".

### from_env (2)

From `pub fn from_env() -> Option<&'static Registry>`.

The process-wide registry, resolved once.

`RNATWINE_DESIGNS` is read at first use and cached: a test binary's
environment does not change under it, and re-scanning per design would turn
a six-fixture loop into six directory walks.

### skip_notice

From `pub fn skip_notice(what: &str) -> String`.

The line a caller prints when it has to skip for want of design inputs.

One wording everywhere, so `grep SKIP` over a test run finds all of them and
the reader is told how to fix it exactly once.

### read_registry_file

From `fn read_registry_file(`.

Read a registry file's `roots` and `[references]`.

A file this cannot parse contributes its own directory as a root, which is
the `designs.py` case and is deliberately not an error.

### scan_root

From `fn scan_root(root: &Path) -> Vec<Design>`.

This directory plus one level of subdirectories, which covers both layouts.

One level, not a walk: recursing further would pull `target/` and output
folders into a scan of a working directory. Same depth rule as
`rnatwine_run::discover::scan`, deliberately.

---

## `rnatwine-run/src/loader.rs`

### Reference pair source

From `pub fn paths(name: &str) -> Option<(PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>)>`.

The `.dat`, forces `.txt`, structure `.txt` and optional reference pair for a
named design.

`None` when no registry is configured or it holds no design of that name —
the caller should skip, not panic.

The reference pair, when there is one, comes from the registry's own
`[references]` table; see `rnatwine_core::registry`.
---

## `rnatwine-core/src/io/pyfurnace_json.rs`

### How a grid cell becomes a global nucleotide index, and why the walk is mirrored

From `pub fn read(dat_path: &Path) -> (Option<Export>, Vec<String>)`.

A cage applied to the wrong nucleotides is silently wrong, so the mapping is not
reconstructed from the exported picture strings by inspection. It mirrors the exporter's own
tracer: every character of a strand's picture occupies one grid cell — the box-drawing ones
included — the corner characters turn the travel direction (one swaps the direction pair,
the other negates the swap), and only the IUPAC characters record a nucleotide. A `5` or `3`
marks a chain terminus, which is a junction the assembly cannot join through.

That gives, for each cell, which grid positions hold nucleotides and which cell-edge
positions are junctions, ordered as the exporter orders them: left and right edges by
growing `(y, x)`, top and bottom by growing `(x, y)`. Within a row the i-th right-edge
junction of a cell meets the i-th left-edge junction of the next; between rows the i-th
bottom-edge junction of a row meets the i-th top-edge junction of the row below, ordered by
column. Roles are not required to alternate, because the exporter joins strands by position
adjacency and inverts one when two like ends meet — so a cell-strand may be traversed either
way, and one traversed backwards contributes its sequence reversed.

The load-bearing invariant is that every cell-strand carrying a sequence occupies ONE
CONTIGUOUS run of global indices. That holds across all 6602 cell-strands of the twelve
panel designs, and it reduces the problem from reproducing the exporter's two-dimensional
assembler — alignment shifts, column insertion, the lot — to ordering the runs.

### Why the walk is accepted only against the design's own sequence

A component of the join graph with a free end is walked from it. A component with none is
closed in the drawing, and the exporter cut it at a point that depends on its own join
order, so every rotation and both directions are tried. A candidate is accepted only when
it spells one of the design's `.top` strands exactly, and only when exactly one candidate
does; candidates are deduplicated on where they put the nucleotide-bearing runs, so two
rotations differing only in the position of a sequence-free strand do not read as an
ambiguity. Over the twelve panel designs the walk reproduces every design's global sequence
exactly and verifies all 2645 declared cells, including the three-component case whose two
extra components are closed cycles.

The verification uses the full IUPAC alphabet, per strand. `read_sequence` — the parity
reader, which reproduces the upstream four-base filter — returns an EMPTY sequence for a
design carrying any degenerate code, and a mapping verified against an empty sequence
verifies nothing. There is now one file reader, `read_strand_sequences_iupac`, with
`read_sequence_iupac` as its strands-concatenated form and `is_placeholder` as the
predicate a caller uses to ask whether a symbol is determined; a narrower alphabet is not
a second reader but a silent way to lose a real design, one panel design's topology
carrying `R` and `S`.

### Graceful absence

A missing or unparseable export, a declared version outside `SUPPORTED_VERSIONS`, a `.top`
that yields no strand, an unresolvable walk, or a cell whose assigned indices do not read
back its own sequence all yield `None` and a notice. None of them is an error, and none is
a new required input: the export is read from beside the `.dat`.

One inconsistency in the exporter's own files is worked around explicitly. A strand may be
written with its first and last coordinate moved into `coords.dummy_ends` while its
`sequence` still counts them; the exporter's own loader refuses such a file. Where the
counts say so the pair is spliced back; where they say nothing coherent the strand yields no
coordinates and its cell is skipped rather than caged on shifted ones. Over the panel this
affects exactly two strands, both of one aptamer.
