# Notes for coding agents

RNAtwine relaxes RNA origami designs as elastic trusses. This repository is a Rust workspace:
`rnatwine-core` (model and solver), `rnatwine-pdb` (atomistic export), `rnatwine-run` (the
headless pipeline), `rnatwine-cli` (the `rnatwine` command) and `rnatwine-app` (the desktop app).

- **Using RNAtwine:** read [`skills/rnatwine/SKILL.md`](skills/rnatwine/SKILL.md). It says which
  commands to chain for which question and how to read a result. Its helper script is
  `skills/rnatwine/scripts/rnatwine_tools.py`.
- **The model:** `docs/physics.md`, `docs/assembly.md`, `docs/numerics.md`; what changed and when
  is in `CHANGELOG.md`; every default and its reason is in `configs/adopted.toml`.
- **Designs:** `library/designs/` holds the published designs with their saved setups, and
  `library/figures.csv` the command behind every figure model.
- **Build and test:** release builds only (`cargo build --release -p rnatwine-cli`); a debug
  build is far slower and returns slightly different energies. Before handing back a change:
  `cargo fmt --all -- --check`, `cargo clippy --workspace --all-targets -- -D warnings` and
  `cargo test --release --workspace`.
- **Keep the skill current:** a change that adds, renames or removes a command, an option or a
  flag, or moves a default the skill quotes, updates `skills/rnatwine/SKILL.md` in the same
  change. `cargo test -p rnatwine-cli skill` fails when the skill names a command, option, flag
  or path the code no longer has, or quotes the shape stop wrongly.
- **Reporting results:** a result is its four report lines together (energy, gradient ratio and
  termination, hard clashes, kissing loops formed), never energy alone. `settled` and
  `iteration_cap` are not minima, and energies are comparable only under the same flags.
