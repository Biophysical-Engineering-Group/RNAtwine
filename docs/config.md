# Run configs

A run config is a TOML file read by `rnatwine_core::config::Config::load` (or
`Config::from_toml` on text in hand). The CLI takes one with `--config`, the app reads and
writes the same schema in its Parameters tab, and `rnatwine relax --save-config` writes the
resolved parameter set back out as a file `--config` reloads. Per-flag meanings are in
[term_reference.md](term_reference.md); this page covers the file and the rules that apply
to every flag.

## Sections

Five top-level tables are accepted (`config::SECTIONS`); any other is refused.

| Section | Contents |
|---|---|
| `[flags]` | flag overrides, applied on top of the adopted flag set |
| `[constants]` | dotted-path compiled constants, checked against the compiled value |
| `[run]` | `designs`, `out`, `trials`, `workers` |
| `[assembly]` | copies or a lattice instead of one tile ([assembly.md](assembly.md)) |
| `[loops]` | kissing-loop roles per loop key ([assembly.md](assembly.md#kissing-loop-roles)) |

**Every config starts from the adopted flags.** `Flags::adopted()` is `Flags::default()`
with `configs/adopted.toml`'s `[flags]` applied (`kl_release_flank` on, and the tuned
`k_diagonal_bend`, `curl_scale`, `k_stack_scale`, `propeller_scale` and
`kl_bend_balance_k` values). A `[flags]` block names only what it changes, so a run with a
config and the same run without one differ only in the flags the config names. `--set
key=value` (repeatable) applies on top of `--config`, or of the adopted flags when there is
none, through the same reader.

## What a config may not say

Each refusal happens at load, by name, so a config never runs with a setting silently
ignored.

- An unknown flag, or a flag given a value of the wrong type.
- An out-of-scope flag (`config::OUT_OF_SCOPE_FLAGS`): its term is not implemented, and
  accepting it would be a silent no-op. `coax_chain` is accepted only as `false`, which
  builds exactly the model the config describes.
- A retired flag (`config::RETIRED_FLAGS`): refused with the reason it was retired; delete
  the line.
- A contradictory combination (`Flags::check_combinations`), for example `kl_weld_motif`
  or `kl_bkl_motif` with a template source other than `motif`, or `motif_lock_unpaired`
  without `motif_lock`.
- A `[constants]` path that is not rebindable, or a value that differs from the compiled
  one: constants are read at the use site and cannot change at runtime. The one constant
  that is also a flag, `model.kissing_loop.KL_STEM_K`, is routed onto `kl_stem_k`, and a
  disagreement between the two spellings is refused.

## Shipped configs

- `configs/adopted.toml`: the adopted `[flags]` block, every field written out, so a moved
  default cannot silently change what the file means.
- `configs/coax_off.toml`: a separate calibration with coaxial chaining off (`coax_chain =
  false`), the coarse KL template, the `midpoint` twist observable, a stiff stack truss
  (`k_stack_scale = 1.0`, `k_diagonal_bend = 3676.0`), curl on, and full-backbone capsules.
  Its values are pinned in the file rather than inherited from the adopted set. Its `[run]`
  block leaves `designs` empty, because the repository ships no design data.

`rnatwine-core/tests/flag_contract.rs` checks both files against the flag sets they name,
using only files the repository ships.
