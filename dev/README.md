# dev/probes — measurement probes from the port

These are the programs that produced numbers quoted in
[PORT_LOG.md](../PORT_LOG.md). They are **not** part of the build: CI does not
compile them, `cargo build` does not see them, and `cargo test` does not run
them.

## Why they are here and not in `examples/`

Two competing facts.

They are genuinely re-runnable evidence, and losing the ability to re-run them
would be a real loss. `bench_instancing.rs` is where the 44x vertex-count figure
behind the impostor renderer comes from. `nonfinite_probe.rs` is how the
non-finite parameter guard was characterised. The four `minbp_*` probes are the
investigation that found the `min_bp` restraint trap. `phase9_fold_all.rs`
produced the eleven-design fold table, and `phase9_renders.rs` the atomistic
renders. A claim in PORT_LOG that cannot be re-measured is a claim on trust.

But sixteen files named after the phase that produced them, sitting in
`examples/` on the repository front page, are noise to a newcomer — and worse,
`cargo build` compiles `examples/` by default, so every probe would become
something CI has to keep green and every reader has to skip past.

So they live in `dev/probes/`, outside any crate's source tree. Kept, findable,
cited by name from PORT_LOG, and out of the way.

## Running one

Copy it into the owning crate's `examples/` directory and run it from there:

```sh
cp dev/probes/app/phase9_fold_all.rs rnatwine-app/examples/
cargo run --release --example phase9_fold_all -p rnatwine-app
```

Some probes were written when the shared pipeline lived in `rnatwine-app`, before
the Phase 10 crate split. Those need `rnatwine_app::` changed to
`rnatwine_run::` for the moved modules (`session`, `runfile`, `loader`,
`discover`, `scene`, `camera`, `knobs`, `history`, `params`, `provenance`,
`pdb_source`, `math`, `colour`), and some reference paths outside the repository
that are now vendored under `fixtures/`.
`rnatwine-app/examples/atomistic_renders.rs` is `phase9_renders.rs` already
adapted, and is the worked example of both changes.

`layout`:

* `probes/core/` — probes over `rnatwine-core` (parsers, twist, geometry cases).
* `probes/app/` — probes needing the pipeline or the renderer.

## The one probe that is not here

`rnatwine-app/examples/atomistic_renders.rs` **is** in the build, because it
produces the renders in `renders/` that justify the full-atom colouring default
(Phase 10) and it should not be allowed to rot:

```sh
cargo run --release --example atomistic_renders -p rnatwine-app
```

It needs no GPU — it draws through the CPU rasteriser in `rnatwine-app::raster`,
which consumes the same `DrawData` and `Uniforms` the GPU path is handed.
