# Workflows

Both run only when a Release is published on GitHub; pushes and pull requests run
nothing. No executable or app bundle is published: the CLI installs with `pip`
(the wheels below), and the app is built from a checkout (README, "Run the app").

| file | what it does |
|---|---|
| `ci.yml` | `cargo fmt --check` and clippy; build and test the headless crates on Linux, macOS and Windows, with a check that the CLI depends on no GUI crate; build and test the app on the same three; build the macOS bundle and check its layout (not uploaded) |
| `wheels.yml` | one wheel per platform (Linux x86_64 and aarch64, macOS aarch64 and x86_64, Windows x86_64) and an sdist; install each built wheel where the runner can and run the CLI; publish to PyPI when the release's tag starts with `v` |

Things worth knowing:

- **Clippy is not run with `-D warnings`.** The toolchain is `stable`, unpinned, so a
  new compiler's lints would turn the release red with no change to the code. The job
  still fails on clippy's deny-by-default correctness lints. The two lints that
  describe choices rather than oversights are allowed once, with reasons, in the
  workspace `Cargo.toml`.
- **Linux GUI packages** are listed in `ci.yml`'s `gui` job, each with the crate
  that needs it. A missing header at build time names the `-dev` package to add.
- **PyPI** uses trusted publishing: configure the publisher on PyPI for this
  repository and `wheels.yml` before the first release that should publish.
- **The wheel's profile** is pinned to release in `pyproject.toml`, not here: a dev
  build returns different numbers.
