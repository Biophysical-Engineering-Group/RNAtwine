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
