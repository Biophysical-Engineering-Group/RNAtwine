# RNAtwine figure library

The inputs the program reads to regenerate every figure model: designs, configs and start files. Nothing else is included:
no relaxed outputs, logs, PDB exports, scripts or reference structures. Every path is relative to this folder; run the
commands of `figures.csv` from here with `rnatwine` on the PATH, built from this repository
(`cargo build --release -p rnatwine-cli`, then `target/release/rnatwine`). The figures were made with release 85d91b7.
`runs/` and `reference/` are written by the commands and `fetch_references.py`; they are not tracked.

## Layout
- `designs/<Name>/`: one folder per design, holding only the files rnatwine reads beside a `.dat`:
  `.dat .top .txt _forces.txt .json .loops.toml .locks.toml .import.toml .loop_atoms.pdb .locked_atoms.pdb .ligands.pdb`,
  as each design has them. Published_Set designs keep their folder names (`ROAD_*`, `ROCK_*`); the others take the
  name of their design folder.
- `configs/<Name>/`: a Published_Set design's setups.
- `configs/<group>/`: every other config (ring and chain assemblies, the ROAD ring-scan configs, warm starts, exports),
  grouped by the pipeline that used it.
- `starts/<group>/`: the start files the commands give with `--start`.
- `figures.csv`: one row per figure case, with columns family, case, feeds (figures or tables), command, design, config,
  start, start_kind, source_of_command, note. Each command writes to `runs/<case>.*`.
- `designs.csv`: one row per design, with columns family, origin, motif_3d, files, bytes.
- `references.csv` and `fetch_references.py`: the deposits the figures compare with (RCSB mmCIF, EMDB maps), fetched on
  demand into `reference/`.

## Origin (`designs.csv`)
- `native`: a pyFuRNAce design in pyFuRNAce's own geometry (6HBC_prog, 5HTA, 5HTB, 5HTB_3X).
- `carries motif 3D`: the four ROCK designs. Their `.json` is RNAtwine's export of the import; most cells carry
  the imported coordinates (AzoGI-T 38/43, FMNrsw-T 24/30, TetGI-D 69/73, TetGI-T 68/70). The untagged cells are
  KL120 loops, 2-12 nt stems, one TetraLoop and one empty Utils cell, which pyFuRNAce builds. The cells listed in `motif_3d` hold the cores pyFuRNAce cannot build (locked nucleotides).
- `imported (pyFuRNAce rebuild pending)`: designs read by `rnatwine import` from atomistic models: the 13 ROAD tiles,
  bKL, alphaKL, squares and TO1-2 units, pRNA and the Table S1 deposits.
  - They wait for the exporter change that lets pyFuRNAce rebuild them (`work_A/HANDOFF_exporter_2026-10-27.md`).
  - `motif_3d` names their locks, which are the cores that would keep the imported coordinates after the rebuild.

## Read before rerunning
- **Frozen starts.** 16 starts were derived, in the pipelines, from another case's output:
  - squares flat-on-mica starts (6);
  - pRNA chains opened from rings (5);
  - bKL rings from relaxed chains (2);
  - 1023b outputs used by the RZB14-36 tier rings (3).
  They ship as the P8d (or 1023b) files, so a rerun starts from that geometry and does not re-derive it. They are
  marked `derived` in `start_kind`.
- **Two-start rings.** `RZB14-25_ring14_r1start` and `LZB14_ring18` are the lower-energy of two starts, so both
  candidate commands are listed.
- **Generated configs.** The ring-series configs (bKL own starts, alphaKL rings 5 and 7, pRNA chains) were written at run
  time by `gen_config`; they ship as written.
- **Path edits.** 15 configs name designs inside them (`design = "..."`). Only those paths were edited, to point into
  `designs/` relative to the config. Every other file is a byte copy.
- **Provenance only.** `.import.toml` files still name their original source files by absolute path. rnatwine
  never reads those paths.
