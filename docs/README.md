# Documentation

Each module has a short header with what it does and the facts a caller needs; the
long form is in `docs/`. `cargo doc --open` gives per-item documentation. What changed in
each release is in [CHANGELOG.md](../CHANGELOG.md).

| file | contents |
|---|---|
| [building.md](building.md) | building the app and the command-line tool: pip, cargo, tests, Linux packages, running from a checkout |
| [cli.md](cli.md) | every command, the report line by line, how RNAtwine finds designs, use from pyFuRNAce |
| [term_reference.md](term_reference.md) | every energy term: geometry, constants, gradient structure; model construction; kissing-loop templates and registers; report checks |
| [config.md](config.md) | run config files: sections, what a config may not say, the shipped configs |
| [physics.md](physics.md) | units and boundaries, tuned constants and their sources, upstream behaviors reproduced on purpose |
| [numerics.md](numerics.md) | L-BFGS-B, Levenberg-Marquardt, Powell, gradient checking, the neighbor grid |
| [pdb_export.md](pdb_export.md) | helix construction, placement pass order, backbone repair, steric relief, residue libraries |
| [pdb_import.md](pdb_import.md) | `rnatwine import`: reading a PDB, mmCIF or bare oxRNA configuration into a design; pair and loop inference, locks, the manifest, what it was checked against |
| [assembly.md](assembly.md) | multi-copy assemblies: loop roles, joins, placement, tubes and sheets |
| [strands.md](strands.md) | strand boundaries and what they cut |
| [registry.md](registry.md) | the `RNATWINE_DESIGNS` format, the reference mapping, `[goldens]` |
| [app.md](app.md) | the run layer (session, scene, camera, knobs, run files) and the app on top of it |
| [fixture.md](fixture.md) | the synthetic test designs |

## Repository layout

```
rnatwine-core/      geometry, physics terms, solver, config. Depends on thiserror, serde_json, toml.
rnatwine-pdb/       all-atom PDB export from the relaxed coarse model.
rnatwine-run/       headless pipeline: discover, load, solve, assemble, save, export; knob spec.
rnatwine-app/       desktop app: renderer, egui shell, GPU instance building.
rnatwine-cli/       the `rnatwine` binary.
rnatwine-fixture/   synthetic design files for tests.

docs/               long-form reference (below).
configs/            parameter files: adopted.toml (the defaults), coax_off.toml.
assets/             application icon.
scripts/            macOS bundling, headless dependency check.
skills/rnatwine/    the agent skill for driving the CLI (see the README); AGENTS.md points to it.
```

`rnatwine-run` keeps the CLI free of GUI crates. A feature both front ends need belongs
there, and `rnatwine-app` adds only the renderer and the shell.
