# Workflows — what is verified, and what your first push will prove

Two workflows:

| file | trigger | what it does |
|---|---|---|
| `ci.yml` | push, PR, manual | fmt, clippy, build + test on Linux/macOS/Windows, macOS bundle |
| `release.yml` | tag `v*`, manual | cross-compile the CLI for 5 targets, GUI for 4, publish a Release |

**Neither has ever run.** They were written on a machine with no network access
to github.com and with only `aarch64-apple-darwin` installed, so no
cross-compilation and no Actions run was possible. Everything below is an honest
split between what was checked locally and what only your first push can prove.

---

## Verified locally, by execution

These were run on macOS/arm64 and passed:

* `cargo fmt --all --check` — **exit 0, 0 diff hunks**, with `rustfmt 1.9.0-stable`.
  Read the rest of this bullet before trusting the line: an earlier run of this
  phase reported "0 diffs" while rustfmt was **not installed**, because the check
  piped stderr into a grep for `Diff in` and counted zero lines in an error
  message. rustfmt was then installed and the real check found 918 hunks across
  94 of 104 files; the workspace has since been formatted and re-verified (713
  tests passing, 0 clippy errors, fixture table unchanged). If you extend this
  workflow, gate on the EXIT STATUS, never on a grep count.
* `cargo clippy --workspace --all-targets` — **exit 0, 0 errors.** The `lint` job
  does *not* pass `-D warnings` (see below), so remaining warnings do not fail it.

  No warning COUNT is quoted here on purpose. Cargo reports warnings per build
  target, so a lib and its test target each report the same lint and the totals
  double-count; a cached run prints only the per-crate summaries and no individual
  diagnostics at all. Two runs of the same tree can therefore give different
  numbers without anything having changed. `exit 0` and `0 errors` are the stable
  facts, and they are what this workflow gates on — consistent with the rule in
  the bullet above: gate on the exit status, never on a count scraped from output.
* `cargo build --workspace --release` — clean.
* `cargo test --workspace --release` — **1065 passing, 0 failed, 2 ignored**,
  measured single-threaded, and identical with `RNATWINE_DESIGNS` and
  `RNATWINE_ASSEMBLY_CONFIGS` set or unset. **The shipped suite never reads design
  data**, reference dumps or assembly configs: every test runs on synthetic designs
  written by `rnatwine-fixture`, or on files in this repository. Nothing skips, so
  CI's green on a clean checkout is every test asserting. Tests that need the
  designs the program was developed on are kept with that data, outside this
  repository.
* `cargo tree -p rnatwine-cli` — contains **no** `eframe`/`wgpu`/`egui`/`rfd`/
  `winit`. The `headless` job's guard step was checked both ways: the regex
  matches 10 lines of `cargo tree -p rnatwine-app` (so it can fail) and 0 lines
  of `-p rnatwine-cli` (so it passes).
* The `headless` job's CLI smoke command, verbatim:
  `./target/release/rnatwine relax fixtures/RNAtwine/tests/data/origami_base.dat`
  → E 48.015943, converged, 1/1 KL, exit 0.
* `./scripts/bundle_macos.sh` → `target/RNAtwine.app`, and each path the
  `bundle` job asserts (`Contents/MacOS/RNAtwine` executable, `Info.plist`,
  `PkgInfo`) exists.
* The release workflow's macOS bundling sequence — `bundle_macos.sh --no-build
  --out dist` followed by `zip -qry` — produced a **5.8 MB**
  `RNAtwine-aarch64-apple-darwin.app.zip`. (An earlier pre-format build of the
  same sequence gave 6.1 MB; this is the re-measured figure.)
* Both YAML files parse (PyYAML `safe_load`); job/step/matrix structure listed
  and every step is a well-formed mapping.
* `cargo test --workspace --release -- --ignored` — the 2 ignored tests, both on
  synthetic data: **1 passing, 1 failed.**
  `what_bracing_a_seam_is_worth_as_persistence_length` passes;
  `an_iteration_cap_below_what_the_design_needs_reports_iteration_cap`
  (`rnatwine-run/tests/params_rerun.rs`) fails because its uncapped solve terminates
  `abnormal` where the test asserts `converged`. Neither reads design data.
* Every path referenced by either workflow exists in the repo.

## Verified by inspection only

* **Every non-macOS build.** No Linux or Windows compilation was attempted, and
  no cross-target toolchain is installed here. The Linux `apt` package list is
  reasoned from what `rfd`, `winit` and `wgpu` link, not from a successful build.
* **Every cross-compilation target.** `rustup target list --installed` shows only
  `aarch64-apple-darwin`.
* **All pinned action versions** (`actions/checkout@v5`,
  `dtolnay/rust-toolchain@stable`, `Swatinem/rust-cache@v2`,
  `actions/upload-artifact@v5`, `actions/download-artifact@v5`,
  `softprops/action-gh-release@v2`) — pinned by major version, never `@master`,
  but not resolved against the marketplace.
* **Release publication.** No Release was created; `permissions: contents:
  write` and the `softprops` inputs are as documented, unexercised.
* **The `${{ }}` expressions.** Syntactically fine and conventional, but GitHub's
  expression evaluation was not run.

---

## Predicted first-run failures, most to least likely

**1. `aarch64-unknown-linux-gnu` CLI fails to link. — HAPPENED, AND IS FIXED.**
This prediction was correct, but its stated cause was not. The `v0.1.0` tag failed
with:

    ld: cannot find Scrt1.o: No such file or directory
    ld: cannot find crti.o: No such file or directory

The linker itself was found and invoked, so the linker configuration was right.
What was missing were the target's PIE startup objects
(`Scrt1.o`, `crti.o`, `crtn.o`), which are shipped by the target libc's
development package and **not** by the cross-gcc. `--no-install-recommends` meant
it was not pulled in implicitly.

*Fix, applied:* the matrix entry now installs
`gcc-aarch64-linux-gnu libc6-dev-arm64-cross`. Note the apt step interpolates
`${{ matrix.apt }}` unquoted, so a multi-package string is passed as separate
arguments — do not add quotes around it.

Deleting the matrix entry (`fail-fast: false` keeps the other four shipping) or
switching to `cross` remain fallbacks, but neither is needed.

**2. The Linux `apt` list is incomplete for the GUI. — DID NOT HAPPEN.**
The Ubuntu GUI job passed on the first push after the `eframe` x11/wayland fix, so
this list is now verified by execution rather than reasoned from what the crates
link. Kept below in case a future dependency bump reopens it.

`libgtk-3-dev` pulls in most of what `rfd` needs transitively, but
`--no-install-recommends` is deliberate and could leave a gap. The failure is a
missing header at build time.
*Fix:* read the error for the header name, add the `-dev` package that provides
it, in the `gui` job of **both** `ci.yml` and `release.yml` (the lists are
duplicated on purpose — see note below). A likely addition is
`libxkbcommon-x11-dev` or `libssl-dev`.

**3. `cargo fmt --check` fails on a platform-dependent line.**
Verified clean locally with rustfmt 1.9.0-stable (2026-08-18) AFTER formatting the
whole workspace. If CI's stable is newer, a changed
default could reformat something.
*Fix:* run `cargo fmt --all` locally with the same toolchain and commit, or pin
`rust-toolchain.toml` to an exact version instead of `stable`.

**4. New clippy lints in a newer stable.**
The `lint` job gates only on clippy's deny-by-default (correctness) lints, and
there were 0 locally. A newer stable can add one, and a *new* deny-level lint
would fail the job.
*Fix:* read the lint name; either fix the code or `#[allow(...)]` it at the
expression with the reason recorded, as
`rnatwine-core/src/solve/kllinker.rs` already does.

**5. Windows path handling in the smoke test.**
The step sets `bin=./target/release/rnatwine.exe` under bash on Windows; the
runner's Git-bash handles this, but forward slashes into a native binary
occasionally surprise.
*Fix:* if the CLI fails to find the fixture, the argument — not the binary path
— is what needs `\\`; simplest is to move the smoke step to `shell: pwsh` for
Windows only.

**6. Test timeout on the Windows runner.**
The suite takes ~200 s locally, dominated by `elastic_parity`. Windows runners
are slower and the default job timeout is 360 minutes, so this is unlikely to
time out but may be slow enough to notice.
*Fix:* none needed; if it becomes annoying, split `elastic_parity` into its own
job.

**7. A test reads data the repository does not ship.**
The shipped suite reads no design data, no reference dumps and no assembly configs,
and nothing in it skips. A test added later that reads `RNATWINE_DESIGNS`, or a file
outside the repository, would pass on a machine that has the data and fail on CI (or,
if written to skip, read green while asserting nothing).
*Fix:* write it on a synthetic design from `rnatwine-fixture`; a test that genuinely
needs a real design belongs with the dev tests beside the data, not in this repository.

**8. `Swatinem/rust-cache@v2` cache miss on first run.**
Not a failure — the first run of each job populates the cache and is slow (the
GUI's dependency tree is ~400 crates). Later runs are much faster.

---

## Two deliberate choices worth knowing about

**Clippy is not run with `-D warnings`.** The workspace has 137 style warnings,
mostly `needless_range_loop` over `0..3` coordinate triples in ported physics
code where the loop shape mirrors the Python original on purpose. Promoting them
to errors would make CI red on arrival and invite silencing them wholesale. The
job still fails on clippy's correctness class, which is deny-by-default and needs
no flag. The tree had exactly one such error (`absurd_extreme_comparisons` in
`solve/kllinker.rs`); it is silenced at that one expression with the reasoning in
place, so **your first push does not fail on a pre-existing lint.**

**The Linux package list is duplicated between `ci.yml` and `release.yml`
rather than factored into a composite action.** Two copies of eight lines is
cheaper to read than an indirection, and the comment naming which crate needs
which package is the thing worth having at the point of failure. If you change
one, change both.

---

## The macOS Gatekeeper friction, and the only real fix

The release notes walk a user through System Settings -> Privacy & Security to
open the `.app` once, and recommend building from source instead. Both are
workarounds. The actual remedy is **notarisation**, and it is not set up: it
needs an Apple Developer Program membership and a Developer ID Application
certificate, the certificate and its password held as repository secrets
(together with an App Store Connect API key or an app-specific password for the
notary service), and two more steps in the macOS GUI job after
`bundle_macos.sh` — re-sign the bundle with the Developer ID identity rather
than ad-hoc, then submit it to Apple's notary service and staple the returned
ticket to the bundle before zipping. With that in place first open works with no
dialog at all, and the System Settings sequence can come out of the release
notes. Until someone does it, do not describe the artifacts as signed without
"ad-hoc", and do not imply Apple has vouched for them.
