<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/hero-dark.webp">
    <img src="docs/images/hero-light.webp" alt="The six-helix bundle 6HB-C relaxed by RNAtwine, colored along its strand" width="560">
  </picture>
</p>

# RNAtwine

RNAtwine relaxes three-dimensional models of RNA. Each nucleotide is one site of an elastic network, in which the helices bend and twist as double-stranded RNA does. The relax closes the kissing loops that hold the design together, and carries their strain through the helices to a minimum of the model's energy. A single tile relaxes in seconds to a minute, and dimers, rings, chains, tubes and sheets of many tiles in minutes to hours. The result can be compared with a deposited structure or a cryo-EM map, relaxed into the map, and saved as an all-atom model.

**[User manual](https://biophysical-engineering-group.github.io/RNAtwine-Manual/)** · [Install](#install) · [Command line](#command-line) · [Agent skill](skills/rnatwine/SKILL.md) · [Changelog](CHANGELOG.md) · [Citation](#citation)

RNAtwine is a desktop app and a command-line tool, `rnatwine`, built on one pipeline, so a run from a script and a click in the app give the same numbers. It reads designs exported from [pyFuRNAce](https://pyfurnace.de), an oxDNA `.dat` with its dot-bracket `.txt`, and imports PDB and mmCIF structures as designs. A library of 73 designs comes with it.

## What it does

<table>
<tr>
<td width="44%">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/feature_relax-dark.webp">
  <img src="docs/images/feature_relax-light.webp" alt="The five-helix tile 5HT-B relaxed and colored by how far each nucleotide moved from the drawing">
</picture>
</td>
<td>
<h3>Relax a design</h3>
Open a pyFuRNAce design and relax it, in seconds to a minute for a single tile. Each nucleotide can be colored by how far the relax moved it from the drawing.
<br><br><a href="https://biophysical-engineering-group.github.io/RNAtwine-Manual/getting-started/#a-first-relax-in-five-steps">A first relax</a>
</td>
</tr>
<tr>
<td>
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/feature_assemble-dark.webp">
  <img src="docs/images/feature_assemble-light.webp" alt="Four copies of a ring tile joined into a ring, drawn as twine">
</picture>
</td>
<td>
<h3>Build assemblies</h3>
Copies of a tile join through their connector loops into dimers, rings, chains, tubes and sheets, and relaxed runs can serve as the blocks of a larger assembly.
<br><br><a href="https://biophysical-engineering-group.github.io/RNAtwine-Manual/build/#dimer-ring-or-chain">Dimers, rings and chains</a>
</td>
</tr>
<tr>
<td>
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/feature_compare-dark.webp">
  <img src="docs/images/feature_compare-light.webp" alt="A relaxed model drawn inside the cryo-EM density map EMD-13592">
</picture>
</td>
<td>
<h3>Compare with experiment</h3>
Compare a relaxed model with a deposited structure, nucleotide by nucleotide, or with a cryo-EM map, and relax it into the map as a starting model for the density.
<br><br><a href="https://biophysical-engineering-group.github.io/RNAtwine-Manual/inspect/#compare">Compare</a>
</td>
</tr>
</table>

## Install

RNAtwine is built from this repository, because no prebuilt app is published yet. Building needs Rust 1.98 or newer, for example from [rustup](https://rustup.rs), and a C linker, which on macOS comes with the Xcode command-line tools.

On macOS, one command run from the root of a checkout builds the app and the command-line tool and installs the app:

```sh
./scripts/bundle_macos.sh --install    # builds bin/RNAtwine.app and bin/rnatwine, then copies the app to /Applications
```

The script first checks for the Xcode command-line tools and Rust, and prints the command that installs whichever is missing. When it finishes it prints the full paths of the app and the command-line tool, and the commands to open the app and to put the tool on `PATH`. `--install` copies the app to `/Applications`, or to `~/Applications` when `/Applications` is not writable, and asks before replacing an older copy. Without `--install` the script only builds. `--help` lists every option, among them signing and notarizing for distribution ([docs/app.md](docs/app.md), "Signing and notarizing").

The installed app carries the design library inside it and copies it on first launch to `~/Library/Application Support/RNAtwine/library/designs/`, where its **Library** button goes; its preferences are kept in the same folder. A bundle you build yourself opens without a warning, because nothing downloaded it.

On Linux and Windows, run the app from a checkout with `cargo run --release -p rnatwine-app`; on Linux it needs the development packages listed in [docs/building.md](docs/building.md#linux-system-packages). On any platform, `pip install .` builds the command-line tool alone and puts it on `PATH`. Always build in release mode, because a debug build relaxes a large design many times more slowly. [docs/building.md](docs/building.md) has the details: the wheel, the tests and the system packages.

## Command line

`rnatwine` runs the steps of the app from a terminal or a script, and the build script prints the command that puts it on `PATH`. Run from the root of a checkout, the commands below fetch the cryo-EM structure and map of the six-helix bundle 6HB-C, relax its design from the library, compare the result with the structure and relax it into the map:

```sh
D=library/designs/6HBC_prog/6HBC_prog.dat
curl -O https://files.rcsb.org/download/7PTL.cif
curl -O https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-13630/map/emd_13630.map.gz && gunzip emd_13630.map.gz

rnatwine relax $D --save 6hbc.rtrun --pdb 6hbc.pdb
rnatwine compare $D --coords 6hbc.rtrun --reference 7PTL.cif
rnatwine relax $D --map emd_13630.map --map-resolution 4.9 --map-pdb 6hbc_in_map.pdb
```

The first command relaxes the tile in about 20 seconds and writes the run file and an all-atom PDB. The second gives the C1′ RMSD of the relaxed model from the deposited structure, 6.77 Å. The third relaxes the model into the 4.9-Å map and writes it in the map's frame, so that it opens on the map in ChimeraX.

Read the report's energy, termination, hard clashes and kissing loops formed together, never the energy alone; [docs/cli.md](docs/cli.md) explains each line and lists every command. `rnatwine <command> --help` documents every option.

## Working with a coding agent

The repository carries a skill that teaches a coding agent to drive the CLI: [skills/rnatwine/SKILL.md](skills/rnatwine/SKILL.md). It is organized by task: relax a design and read the report, set loop roles and clasp isomers, build dimers, rings, tubes and sheets, import a PDB or mmCIF, compare a model with an experimental structure, a cryo-EM map or another run, relax into a map, edit lengths, and export for other tools. [AGENTS.md](AGENTS.md) points any agent there, with the build, test and reporting rules for changing the code.

The skill is plain Markdown with a short YAML header, so any agent that reads files can use it: point the agent at this repository and ask it to read `skills/rnatwine/SKILL.md` before running anything. A test (`cargo test -p rnatwine-cli skill`) fails when the skill names a command, option or path that the code no longer has, so the skill changes with the code. Tools that look for skills in `.claude/skills/` find a pointer to it there.

The agent still needs the `rnatwine` binary ([Install](#install)), and the skill tells it to ask before long runs and to hand back structures as PDB or mmCIF files.

## Documentation

The [user manual](https://biophysical-engineering-group.github.io/RNAtwine-Manual/) describes the app step by step and the command line by task. The reference for developers is in [docs/](docs/README.md): the energy terms, the run configs, the solver, the all-atom export and import, assemblies, and the layout of the code.

## Citation

C. Geary and K. Göpfrich, RNAtwine: predicting conformers and complexes of RNA nanostructures from their design (in preparation).

## AI use

This code was co-developed with Anthropic's Claude Science, using Claude Opus 5.5 and earlier Claude models, which wrote and revised code, tests and documentation under the author's direction. The author has reviewed and tested each function and takes full responsibility for the code.

## License

MIT; see [LICENSE](LICENSE). Copyright (c) 2026 Cody Geary.
