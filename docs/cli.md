# The command line

`rnatwine` runs every step of the app from a terminal or a script. This page lists the commands, explains the report and says how RNAtwine finds designs. The [user manual](https://biophysical-engineering-group.github.io/RNAtwine-Manual/command-line/) describes the same commands by task.

## Commands

```sh
rnatwine inventory my_design.dat                  # topology only, no solve
rnatwine loops my_design.dat --save               # kissing-loop roles -> my_design.loops.toml
rnatwine relax my_design.dat                      # solve and report
rnatwine relax my_design.dat --config configs/adopted.toml \
    --save out/d.rtrun --write-dat out/d_relaxed.dat --pdb out/d.pdb   # + out/d_relaxed.top
rnatwine relax my_design.dat --start other.dat    # relax from given coordinates, same model
rnatwine score my_design.dat --coords out/d.rtrun # energy and measures at coordinates, no solve
rnatwine map-coords mono.dat --from dimer.dat --chains A,B --out start.dat   # another import, this order
rnatwine compare my_design.dat --coords out/d.rtrun --reference 7ptq.cif      # C1' RMSD, or fit into a map (.mrc)
rnatwine compare my_design.dat --coords out/d.rtrun --reference out/e.rtrun   # two runs: RMSD of the nucleotide sites
rnatwine relax my_design.dat --map emd_1234.map --map-pdb out/d_in_map.pdb   # then relax the result into a cryo-EM map; the PDB lies in the map
rnatwine report out/d.rtrun                       # re-print a saved run
rnatwine export-pdb out/d.rtrun out/d.pdb         # export from a run file (or a design)
rnatwine validate my_design.dat                   # built geometry against covalent limits
rnatwine ab my_design.dat --set kl_diag_scale=4.0 --expect "closes the clasp loop"
rnatwine discover my_designs/                     # which designs in a folder will build
rnatwine grow my_design.dat --copies 40 --target-mg-ml 50 --snapshot-dir out/grow
rnatwine adjust my_design.dat --edit 407:+1 --relax --out out/adj   # length edits (any design; --engine pyfurnace for yours)
rnatwine pyfurnace-json imported/x.dat           # an import as a pyFuRNAce .json, kissing loops as motifs (needs pyFuRNAce)
rnatwine pyfurnace-json my_design.dat --coords out/relaxed.dat   # the relaxed shape in a pyFuRNAce .json
```

`rnatwine <command> --help` documents every option. `--set key=value` overrides one
flag through the same validated reader a config file uses, which refuses a misspelled or
out-of-scope key by name. A config with an `[assembly]` block relaxes copies or a
lattice instead of the single tile ([assembly.md](assembly.md)).

`grow` builds a dendrimer one unit (or `--chunk` units) at a time onto free arms. It
stops at `--copies` (0 means no copy limit) or `--seconds`, can hold a density with
`--target-mg-ml` or `--target-occupancy`, writes snapshots with `--snapshot-dir`, and
resumes from a snapshot with `--resume-joins copies_NNNN.toml --resume-from
copies_NNNN.pos`.

A long relax prints a progress line on stderr every 30 s, and the report goes to stdout.

## Reading the output

Four numbers describe a solve, and the report prints all four: energy, termination,
hard clashes and kissing loops formed. Read them together, never the energy alone. The
`conditioning barrier` line counts records held at a degenerate-reading barrier (weight below
1): a result is reported as resting on one when it does.
`termination` is `converged`, `iteration_cap`, `settled`, `stalled` or `abnormal`, and
every label but `converged` is a caveat on its energy: `settled` means the shape stopped
changing (less than 0.025 nm rms over the last 20000 iterations) before the gradient reached
its stop, so the structure is the run's answer but the energy is not a minimum's.

`kl_formed` is a 5-degree twist-register test, not a distance test: a loop can be
closed in distance and still read as not formed. The report prints each loop's gap
and twist error beside it for that reason.

At the adopted defaults a relax is two solves: the relax, then a final crossover stage from
its result (`xo_stage`, [physics.md](physics.md)). The four numbers are the final
stage's; its `final stage` line gives the first solve's energy, termination and iterations.

## Pointing RNAtwine at your designs

The CLI and the app take a design path directly: pass the `.dat`, and RNAtwine finds the
`.txt`, the optional `_forces.txt` and the optional `.top` beside it by stem. The designs of
the paper are in `library/designs/`, one folder per design with its saved setups
([library/README.md](../library/README.md)).

**The `_forces.txt` is optional.** It holds one `mutual_trap` per base pair, and RNAtwine
reads only the two particle indices. The `.txt` dot-bracket carries the same pairing
(round brackets plus the `PK_BRACKETS` layers), so `io::elastic_build::mutual_traps`
derives the pair set from it when the file is absent. A present file is read verbatim.
`&` separates strands in the dot-bracket and is skipped when indexing, because oxDNA
numbers particles continuously across strands.

`RNATWINE_DESIGNS` adds a registry, a name-to-design mapping that the app's design
picker and design-reading tests resolve by name:

```sh
export RNATWINE_DESIGNS=/path/to/my_designs      # <root>/<name>/<name>.dat, or flat <root>/<name>.dat
export RNATWINE_DESIGNS=/path/a:/path/b          # several roots, `;` on Windows
export RNATWINE_DESIGNS=/path/to/designs.toml    # a registry file
```

Leaving it unset means no designs, and the tests that need them skip. The file format,
the reference mapping and `[goldens]` are in [registry.md](registry.md).

## From pyFuRNAce

pyFuRNAce's Relax page runs this CLI on a single structure and lets you choose which
kissing loops close. It needs rnatwine 0.2 or newer on `PATH`, or its path in
`RNATWINE_BIN`. pyFuRNAce writes the `_forces.txt` mutual-trap file only when
`oxdna-analysis-tools` imports. RNAtwine reads that file when it is present and works
without it.
