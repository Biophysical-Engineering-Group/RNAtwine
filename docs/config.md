# Run configs

A run config is a TOML file read by `rnatwine_core::config::Config::load` (or
`Config::from_toml` on text in hand). The CLI takes one with `--config`, and the app reads and
writes the same schema in its Build step (**Load config** / **Save config**, and saved setups). `rnatwine relax --save-config` writes the
resolved parameter set back out as a file that `--config` reloads. Per-flag meanings are in
[term_reference.md](term_reference.md). This page covers the file and the rules that apply to
every flag.

## Sections

Five top-level tables are accepted (`config::SECTIONS`), and any other is refused.

| Section | Contents |
|---|---|
| `[flags]` | flag overrides, applied on top of the adopted flag set |
| `[constants]` | dotted-path compiled constants, checked against the compiled value |
| `[run]` | `designs`, `out`, `trials`, `workers` |
| `[assembly]` | copies or a lattice instead of one tile, or blocks: saved runs joined into one assembly ([assembly.md](assembly.md)) |
| `[loops]` | kissing-loop roles per loop key ([assembly.md](assembly.md#kissing-loop-roles)) |

**Every config starts from the adopted flags.** `Flags::adopted()` is `Flags::default()`
with `configs/adopted.toml`'s `[flags]` applied: the tuned `k_diagonal_bend`, `curl_scale`,
`k_stack_scale` and `propeller_scale` values. A `[flags]` block names only what it changes, so a run with a config and the same run
without one differ only in the flags the config names. `--set key=value` (repeatable) applies
on top of `--config`, or of the adopted flags when there is none, through the same reader.

## What a config may not say

Each refusal happens at load, by name, so a config always runs with every setting it names.

- An unknown flag, or a flag given a value of the wrong type.
- An out-of-scope flag (`config::OUT_OF_SCOPE_FLAGS`). Its term is unimplemented, and
  accepting it would be a silent no-op.
- A retired flag (`config::RETIRED_FLAGS`). It is refused with the reason it was retired;
  delete the line.
- A removed flag (`config::REMOVED_FLAGS`) at any value but the one it is fixed at. Each was a
  switch no shipped config moved off its adopted value; the code now always runs at that
  value, so a config may still write it there (every run saved before the removal does) and
  it is ignored. Any other value is refused by name. One exception follows the old
  combination rule: `kl_bkl_motif = false` still loads beside a template source other than
  `motif`, where no branched motif applies. Written configs and run headers no longer list
  removed flags.
- A contradictory combination (`Flags::check_combinations`). Examples are `kl_weld_motif`
  with a template source other than `motif`, and `kl_weld_motif` with `kl_formed_rest`.
- A `[constants]` path outside the rebindable set, or a value that differs from the compiled
  one. Constants are read at the use site and stay fixed at runtime. The one constant that is
  also a flag, `model.kissing_loop.KL_STEM_K`, is routed onto `kl_stem_k`, and a disagreement
  between the two spellings is refused.

## Shipped configs

- `configs/adopted.toml`: the adopted `[flags]` block with every field written out, so a
  moved default leaves the file's meaning as it was.
- `configs/coax_off.toml`: a separate calibration with coaxial chaining off, formed-pose loop
  welds in place of the motif weld cage, the `midpoint` twist observable, a stiff stack truss
  (`k_stack_scale = 1.0`, `k_diagonal_bend = 3676.0`) and soft stem braces (`KL_STEM_K` at
  3.0e3 through `[constants]`).
  Its values are pinned in the file rather than inherited from the adopted set. Its `[run]`
  block leaves `designs` empty, because the repository ships no design data.

`rnatwine-core/tests/flag_contract.rs` checks both files against the flag sets they name,
using only files the repository ships.
