//! Headless RNAtwine driver: `inventory`, `relax`, `export-pdb`, `report`, running the same
//! pipeline the GUI runs via `rnatwine_run::session`.
//!
//! Always reports every solve metric together, never energy or `formed` alone: `termination`
//! qualifies a result and `formed` is a 5-degree twist-register test read with gap and twist.
//! `ExportOptions::kl_relax_ends` and `stack_axis_flip` are not modelling choices, so not flags.
//!
//! Long-form notes: docs/app.md

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use rnatwine_core::analysis::report::RelaxationReport;
use rnatwine_core::config::{Config, Flags};
use rnatwine_core::io::pyfurnace_pk::detect_bkls;
use rnatwine_core::io::top::read_sequence_iupac;
use rnatwine_core::io::{
    classify_edges_default, mutual_traps, read_configuration, read_pseudoknots, EdgeClass,
};
use rnatwine_core::model::AssemblySpec;
use rnatwine_core::model::Strands;
use rnatwine_core::units::MIN_BP;
use rnatwine_run::runfile::RunFile;
use rnatwine_run::session::{self, DesignFiles, Geometry, Solved};

/// Seconds between progress lines (stderr) during a long relax.
const PROGRESS_EVERY_S: f64 = 30.0;

#[derive(Parser)]
#[command(
    // Reported from the crate version, so a pip-installed build can be identified
    // against the wheel it came from. Anyone who installs a published tool tries
    // this first.
    version,
    name = "rnatwine",
    about = "Elastic relaxation of RNA origami designs",
    long_about = "Headless driver for the adopted path: one deterministic relax from \
                  the built geometry. Reads the same TOML config as the GUI."
)]
struct Cli {
    /// Threads the run draws on at once: a solve's own thread with its term workers, the
    /// conformers a junction-state search and the starts a chain relaxes side by side, and the
    /// PDB export's workers. Above half the cores, those searches run more at once. Results
    /// are the same for any count; only the wall time changes. Default: `RNATWINE_THREADS`,
    /// else half the cores.
    #[arg(long, global = true, value_name = "N")]
    threads: Option<usize>,
    /// Seeds a chain's or ring's short chain is relaxed from before its bent-copy starts: 4, 10
    /// or 20, each set holding the smaller (default 4).
    #[arg(long, global = true, value_name = "N")]
    short_chain_seeds: Option<usize>,
    /// Share short chains through this directory: a run reads the short chain of its design,
    /// joins, flags and seeds from here when an earlier run left it, and leaves its own.
    #[arg(long, global = true, value_name = "DIR")]
    short_chains: Option<PathBuf>,
    /// Save every relaxed start of a chain here as a run file (`start_m<k>_d<turn>.rtrun`,
    /// and `chain<n>_<from>.rtrun` for a ring scan's ring starts), beside the one kept.
    #[arg(long, global = true, value_name = "DIR")]
    save_starts: Option<PathBuf>,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Make a design folder from a structure with no pyFuRNAce annotation: an atomistic PDB or
    /// mmCIF, or an oxRNA configuration (`.top` + `.dat`). Pairs and kissing loops are read from
    /// the geometry and sequence unless given; a manifest records where everything came from.
    Import {
        /// A `.pdb` / `.cif`, or a `.top` and a `.dat` (a lone `.dat` finds its `.top`).
        #[arg(required = true, num_args = 1..=2)]
        input: Vec<PathBuf>,
        /// Design name (default: the input's file stem).
        #[arg(long)]
        name: Option<String>,
        /// Output folder (default: `<input dir>/<name>`).
        #[arg(long)]
        out: Option<PathBuf>,
        /// Configuration of a trajectory to read, from 0.
        #[arg(long, default_value_t = 0)]
        frame: usize,
        /// Dot-bracket to use instead of inferring pairs: a string or a file. `()` stems, other
        /// brackets kissing loops, `&` between strands.
        #[arg(long)]
        dot_bracket: Option<String>,
        /// Sequence to use instead of the input's, same length: a string or a file.
        #[arg(long)]
        sequence: Option<String>,
        /// Skip the clean rebuild at the imported positions and its quality comparison.
        #[arg(long = "no-rebuild")]
        no_rebuild: bool,
        /// A connector site, `KEY=FIRST-LAST` by design index or `KEY=CHAIN:FIRST-LAST` by the
        /// PDB's numbering; repeatable. A site may be a hairpin-loop half or a bulge strand's
        /// kissing nucleotides (a hand-in-hand loop's bulge half).
        #[arg(long = "site", value_name = "KEY=RANGE")]
        sites: Vec<String>,
        /// A flag the import reads, `--set kl_hih_motif=true` (the only one, and its only
        /// value since the flag was removed): accepted for old command lines.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Decline the lock holding any of these design indices, `FIRST-LAST` or one index;
        /// repeatable. The region then takes the model's own restraints.
        #[arg(long = "unlock", value_name = "RANGE")]
        unlock: Vec<String>,
        /// How regions no stem or library loop explains are locked: `cores` (every cluster that
        /// H-bonds or stacks hold together, whatever its size),
        /// `contacts` (only the large clusters of unexplained base contacts, each locked whole)
        /// or `interactions` (only the large interaction modules, split by rigidity).
        #[arg(long, default_value = "cores")]
        cage: String,
    },
    /// Write a pyFuRNAce blueprint (`.json`) for an imported design, its kissing loops as
    /// pyFuRNAce kissing-loop cells, with pyFuRNAce (found at run time). Drawn one row per
    /// coaxial stack, or by pyFuRNAce's own drawing where that cannot be; the file is read
    /// back and written only if it carries the design's strands, stems, loops and 3D.
    PyfurnaceJson {
        /// Any file of the imported design (its folder has `<name>.import.toml`), or, with
        /// `--coords`, of a pyFuRNAce design.
        design: PathBuf,
        /// Carry this configuration (a relax's `--write-dat`) instead of the design's own. A
        /// pyFuRNAce design then keeps its own drawing, its own `.json` given these coordinates.
        #[arg(long)]
        coords: Option<PathBuf>,
        /// Output path (default: `<name>_pyfurnace.json` beside the design, or
        /// `<name>_relaxed_pyfurnace.json` with `--coords`).
        #[arg(long)]
        out: Option<PathBuf>,
        /// The Python with pyFuRNAce; default: found (`RNATWINE_PYFURNACE_PYTHON`, conda, PATH).
        #[arg(long)]
        python: Option<PathBuf>,
        /// Draw every row at kissing-loop height, so a loop can be swapped for a kissing-loop
        /// cell in pyFuRNAce without cutting the strand (rows drawing only).
        #[arg(long)]
        tall_rows: bool,
    },
    /// Read a design's files and report its topology, without solving.
    Inventory {
        /// Any file of the design; siblings are found from the stem.
        design: PathBuf,
    },
    /// List a design's kissing loops and the role each takes (close, open or join),
    /// the loops that need a decision first; optionally save them beside the design.
    Loops {
        /// Any file of the design.
        design: PathBuf,
        /// Run config; its `[loops]` table and `[flags]` apply.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag: `--set key=value`, repeatable.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role: `--role 1=close`, repeatable.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Write the resolved roles to `<name>.loops.toml` beside the design.
        #[arg(long)]
        save: bool,
        /// Print every loop as tab-separated rows with a header, for other programs: key,
        /// bp, drawn_nm, default, role, source, the two halves' 0-based inclusive ranges in
        /// index order (`a_*`, `b_*`), and the same two as the design declares them
        /// (`fwd_*`, `rev_*`: `ind_fwd`, `ind_rev`, which may be the later range first).
        #[arg(long)]
        tsv: bool,
    },
    /// Change stem, dovetail or linker lengths through pyFuRNAce (found at run time; RNAtwine
    /// does not depend on it) and write the edited design. With `--relax`, relax the design,
    /// then after each edit relax again from the shape carried across it, as the app's Adjust
    /// tab does, reporting each relax.
    Adjust {
        /// Any file of the design. With `--engine pyfurnace`, a pyFuRNAce design (its `.json`
        /// is what is edited).
        design: PathBuf,
        /// An edit, `NT:DELTA`: at nucleotide NT (0-based, `.top` order), add (+) or remove
        /// (-) DELTA base pairs in a stem or dovetail, or unpaired nucleotides in a linker.
        /// `NT:+1nt` at a paired nucleotide adds an unpaired one after it instead (a bulge,
        /// native engine only); `bp` or `nt` may follow any DELTA. `NT:slide+` slides the
        /// loop or motif holding NT one pair along its helix (native engine only): +1 bp to
        /// its first flanking helix (a kissing loop's own stem, an internal motif's outer
        /// helix), -1 bp to the other; `NT:slide-` the reverse. Repeatable; applied in order,
        /// each NT in the numbering the edits before it left.
        #[arg(long = "edit", value_name = "NT:DELTA", required = true)]
        edits: Vec<String>,
        /// Bases for what is added: a pair with the clicked strand's base first (`GC`), or a
        /// linker base. Default: a copy of the clicked one.
        #[arg(long)]
        bases: Option<String>,
        /// Folder the edited design is written to (not the design's own).
        #[arg(long)]
        out: PathBuf,
        /// Name of the edited design; default the design's.
        #[arg(long)]
        name: Option<String>,
        /// Who makes the edits: `native` (RNAtwine itself: any design, imports included) or
        /// `pyfurnace` (the user's pyFuRNAce, on a design with its `.json`).
        #[arg(long, default_value = "native", value_parser = ["native", "pyfurnace"])]
        engine: String,
        /// The Python with pyFuRNAce; default: found (`RNATWINE_PYFURNACE_PYTHON`, conda, PATH).
        /// With the native engine it is used, when found, only to write a saved pyFuRNAce
        /// design's `.json`.
        #[arg(long)]
        python: Option<PathBuf>,
        /// Relax before the first edit and after each, from the carried shape.
        #[arg(long)]
        relax: bool,
        /// With `--relax`, relax after each edit without the start-up stages, as the app's
        /// Adjust tab does by default (the flag `quick_start`): fast and approximate, for a
        /// look at each edit; relax the written design for the final model. The first relax,
        /// from the drawing, runs every stage.
        #[arg(long, requires = "relax")]
        quick: bool,
        /// Run config, as for `relax`.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag, as for `relax`.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// With `--relax`, write the last relaxed structure as a PDB.
        #[arg(long)]
        pdb: Option<PathBuf>,
    },
    /// Solve a design and report the four metrics.
    Relax {
        /// Any file of the design.
        design: PathBuf,
        /// Run config (TOML, `configs/adopted.toml`'s schema). Omitted uses the
        /// adopted flags compiled in. An `[assembly]` given as blocks (`[[assembly.block]]`
        /// saved runs and `[[assembly.block_join]]`) relaxes them as one assembly from where
        /// the join fit places each block.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag: `--set key=value`, repeatable. Applied on top of
        /// `--config`, or the adopted flags when there is none. Validated by
        /// name the same way a config file is.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Write the resolved parameter set here as a TOML file. Reloadable
        /// with `--config`.
        #[arg(long)]
        save_config: Option<PathBuf>,
        /// Reference design stem for the KL template, when this design has no
        /// formed loop of its own. Read only under `--kl-template coarse` or
        /// `coarse+intra`; the default `motif` and the `deposited*` families
        /// build the template from baked constants.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// Which KL template family to build: `motif` (the default), `coarse`,
        /// `deposited`, `deposited+intra`, `coarse+intra`. The choice changes
        /// the answer. `coarse` needs a formed loop (this design's own or
        /// `--reference`'s) and `--set kl_weld_motif=false`, since the weld
        /// cage is on by default and has no motif to rest on under any other
        /// template. Sugar for `--set kl_template_source=<v>`.
        #[arg(long = "kl-template", value_name = "SOURCE")]
        kl_template: Option<String>,
        /// Write a run file here, so the result can be redrawn or re-exported
        /// without solving again.
        #[arg(long)]
        save: Option<PathBuf>,
        /// Write the relaxed structure as an oxDNA `.dat`.
        #[arg(long)]
        write_dat: Option<PathBuf>,
        /// Also export an atomistic PDB from the relaxed coordinates.
        #[arg(long)]
        pdb: Option<PathBuf>,
        /// With `--pdb`, for an imported design: write the input's chain IDs and residue
        /// numbers, and its ligands carried with their pockets.
        #[arg(long = "source-numbering")]
        source_numbering: bool,
        /// Start from these coordinates instead of the built ones (an assembly: instead of
        /// its placed copies): an oxDNA `.dat` in the design's order, every copy of an
        /// assembly in copy order (`map-coords` writes one from another import). The model is
        /// built from the design exactly as without it.
        #[arg(long)]
        start: Option<PathBuf>,
        /// Then relax the result into this cryo-EM map (MRC / CCP4): placed by the fit
        /// `compare` makes (the map's mirror image when it fits clearly better), the map
        /// becomes a term of the energy whose weight a Gaussian likelihood measured on the map
        /// gives (docs/physics.md). The run's own outputs (`--save`, `--write-dat`, `--pdb`)
        /// stay the model's minimum; `--map-dat` and `--map-pdb` write the structure fitted, in
        /// the map's frame (`--map-frame`).
        #[arg(long, value_name = "MAP")]
        map: Option<PathBuf>,
        /// The map's resolution, A, when no EMDB header (`emd-N.xml`) beside the map and no
        /// header label gives it.
        #[arg(long, requires = "map", value_name = "A")]
        map_resolution: Option<f64>,
        /// Multiply the map term's derived weight by this, only to show how a result depends
        /// on it.
        #[arg(long, requires = "map", value_name = "X")]
        map_weight_scale: Option<f64>,
        /// Write the structure relaxed into the map as an oxDNA `.dat` (its `.top` beside).
        #[arg(long, requires = "map")]
        map_dat: Option<PathBuf>,
        /// Export the structure relaxed into the map as an atomistic PDB (or mmCIF, by the
        /// name's extension), its REMARK records saying how it was fitted.
        #[arg(long, requires = "map")]
        map_pdb: Option<PathBuf>,
        /// The frame `--map-dat` and `--map-pdb` are written in: `map` (the default; the
        /// placement applied, so the structure opens on the map, or on its mirror image made by
        /// ChimeraX's `volume flip #1 axis x` when the hand is the mirror's) or `model` (the
        /// model's own frame, as the run's other outputs).
        #[arg(long, requires = "map", value_name = "FRAME")]
        map_frame: Option<String>,
        /// A second map in the first's frame that the relax never reads (the other half map):
        /// the model's fit to it before and after, in the first map's placement.
        #[arg(long, requires = "map", value_name = "MAP")]
        map_check: Option<PathBuf>,
        /// The noise the map's weight is read from: `residual` (the default; what the placed
        /// model leaves of the map within its reach, noise and model error together) or
        /// `solvent` (every voxel beyond the model's reach: noise alone, a stronger weight that
        /// pulled helix steps left-handed on the 4.9, 6.5 and 12 A maps of the validation).
        #[arg(long, requires = "map", value_name = "FROM")]
        map_noise: Option<String>,
        /// The map's hand: `auto` (the default; the mirror image when it fits clearly better,
        /// as `compare` chooses), `as-read` or `mirror`. A map has one hand, so models compared
        /// in one map take the same one (the hand its deposited model sits in, say).
        #[arg(long, requires = "map", value_name = "HAND")]
        map_hand: Option<String>,
    },
    /// Relax a chain's or ring's short chain from the drawing and every seed, and leave its
    /// distinct minima in `--short-chains` for the runs of the same design, joins and flags.
    ShortChains {
        /// Any file of the design.
        design: PathBuf,
        /// A config whose `[assembly]` is a chain or ring of repeating joins.
        #[arg(long)]
        config: PathBuf,
        /// Override one flag, as for `relax`.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run, as for `relax`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
    },
    /// Relax one join layout as a ring and as an open chain at several sizes, and report each
    /// ring's closure strain: the energy closing its last join costs (`E_ring - E_chain`).
    RingScan {
        /// Any file of the design.
        design: PathBuf,
        /// A config whose `[assembly]` is a ring or a chain of any size, each copy joining the
        /// next through the same sites; its `[flags]` apply to every relax.
        #[arg(long)]
        config: PathBuf,
        /// The sizes: `3-8`, `3,5,7` or `4`.
        #[arg(long, default_value = "3-8")]
        sizes: String,
        /// First phase of a scan in two: relax the rings alone, saving each as `ring<n>.rtrun`
        /// in `--save-rings`; the CSV has the ring columns.
        #[arg(long, requires = "save_rings", conflicts_with = "chains_from")]
        rings_only: bool,
        /// Where the first phase saves its rings.
        #[arg(long, value_name = "DIR")]
        save_rings: Option<PathBuf>,
        /// Second phase: relax the chains alone, their ring starts read from the first phase's
        /// `ring<n>.rtrun` here (the chain's own size, and one copy larger and smaller where
        /// saved); the CSV has the chain columns. Merge the two phases' CSVs per size.
        #[arg(long, value_name = "DIR")]
        chains_from: Option<PathBuf>,
        /// Override one flag, as for `relax`.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Write the table as CSV here.
        #[arg(long)]
        csv: Option<PathBuf>,
    },
    /// The energy, per term, and the report's measures at given coordinates, without
    /// solving: under the model a relax of the same design, config and flags minimises.
    Score {
        /// Any file of the design.
        design: PathBuf,
        /// The coordinates: a relax's run file (`--save`, exact positions), or an oxDNA
        /// `.dat` in the design's order (an assembly: every copy, in copy order), e.g. a
        /// relax's `--write-dat` (6 decimals, so the energy agrees to about 1e-5) or
        /// `map-coords` output.
        #[arg(long)]
        coords: PathBuf,
        /// Run config, as for `relax` (an `[assembly]` block scores the assembly, in the
        /// junction state its `[[assembly.pivot]]` names; else, from a run file of the same
        /// copies and joins, the state that run kept; else the drawn state).
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag, as for `relax`.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Also print each energy and every term's energy as its exact f64 (IEEE-754 bits and
        /// the round-trip decimal), and an FNV-1a hash of the gradient's bits at these
        /// coordinates and at the built geometry: for comparing two builds bit for bit.
        #[arg(long)]
        bits: bool,
    },
    /// Dev tool: central-difference every term of the model `score` evaluates at given (or
    /// built) coordinates, each against its own analytic gradient, and report every term where
    /// the two disagree (a gradient that is not the energy's derivative, or an energy jump).
    #[command(hide = true)]
    GradCheck {
        /// Any file of the design.
        design: PathBuf,
        /// The coordinates, as for `score`; the built geometry when omitted.
        #[arg(long)]
        coords: Option<PathBuf>,
        /// Run config, as for `score`.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag, as for `relax`.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role, as for `score`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Displace every coordinate by a Gaussian of this standard deviation first, nm.
        #[arg(long, default_value_t = 0.0)]
        perturb_nm: f64,
        /// Seed of the displacement.
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// Probe this many coordinates, spread over the structure; 0 probes every one.
        #[arg(long, default_value_t = 0)]
        sample: usize,
        /// Central-difference step, nm.
        #[arg(long, default_value_t = 1e-6)]
        h: f64,
        /// Relative disagreement above which a coordinate is reported.
        #[arg(long, default_value_t = rnatwine_core::solve::gradcheck::TERM_REL_TOL)]
        rel_tol: f64,
        /// Write one row per term as TSV here.
        #[arg(long)]
        tsv: Option<PathBuf>,
    },
    /// A model against a structure (PDB / mmCIF), a cryo-EM density map (MRC) or another run
    /// (`.rtrun`): the C1' RMSD of sequence-matched chains after superposition, else a rigid
    /// fit by shape (ICP); a run of the same design, the RMSD of its nucleotide sites matched
    /// nucleotide for nucleotide.
    Compare {
        /// Any file of the design.
        design: PathBuf,
        /// The model: a run file (`.rtrun`) or a `.dat` in the design's order.
        #[arg(long)]
        coords: PathBuf,
        /// The reference: `.pdb`, `.cif`, `.mrc` / `.map` / `.ccp4`, or a run file (`.rtrun`).
        #[arg(long)]
        reference: PathBuf,
        /// A map's contour encloses this many times the model's molecular volume
        /// (0.30 nm^3 a nucleotide).
        #[arg(long, default_value_t = rnatwine_run::experiment::ENCLOSE_DEFAULT)]
        enclose: f64,
        /// Each nucleotide's distance, A, as CSV here (empty where not compared).
        #[arg(long)]
        csv: Option<PathBuf>,
    },
    /// Write another import's coordinates in this design's order: each nucleotide found by
    /// its chain, residue number and residue name in both imports' origin maps.
    MapCoords {
        /// Any file of the imported design whose order to write (its `.import.toml` beside).
        design: PathBuf,
        /// The other import's `.dat` (its `.import.toml` beside), e.g. a deposited assembly.
        #[arg(long)]
        from: PathBuf,
        /// The other import's chain for each copy, in copy order, comma-separated (`A,B`):
        /// copy k takes this design's residues from that chain. Default: this design's own
        /// chains, one copy.
        #[arg(long, value_delimiter = ',')]
        chains: Vec<String>,
        /// Output `.dat`.
        #[arg(long)]
        out: PathBuf,
    },
    /// Export an atomistic PDB.
    ExportPdb {
        /// Any file of the design, or a `.rtrun` run file.
        design: PathBuf,
        /// Output path.
        out: PathBuf,
        /// Run config.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag: `--set key=value`, repeatable.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Reference design stem for the KL template.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// Export from the as-built coordinates instead of solving first.
        #[arg(long)]
        built: bool,
        /// With `--built` and an assembly: export where the relax starts (a facing dimer at
        /// its unsearched offset, a ring on its belt) instead of the placement the rests are
        /// read from.
        #[arg(long, requires = "built")]
        start: bool,
        /// For an imported design: write the input's chain IDs and residue numbers, and its
        /// ligands carried with their pockets.
        #[arg(long = "source-numbering")]
        source_numbering: bool,
        /// Write the per-piece and per-stack helical fit here as CSV.
        #[arg(long = "stack-fit-csv", value_name = "PATH")]
        stack_fit_csv: Option<PathBuf>,
    },
    /// Print the report from a saved run file, without re-solving.
    Report {
        /// A `.rtrun` run file.
        run: PathBuf,
    },
    /// Score a design's BUILT coordinates against absolute covalent limits, without
    /// solving. Reports every unreachable-linker step, compressed step and malformed
    /// rung, so a defect the design tool placed can be told from one the model or the
    /// exporter introduced. Judged against the limits in `docs/physics.md`, never
    /// against an edge's own rest — a step drawn long carries a long rest and a
    /// rest-relative test reports it as satisfied.
    Validate {
        /// Any file of the design.
        design: PathBuf,
        /// Run config. Only the build-affecting flags are read.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag: `--set key=value`, repeatable.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Reference design stem for the KL template.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// Write the per-defect provenance table here as CSV.
        #[arg(long)]
        csv: Option<PathBuf>,
        /// A per-step export diagnostic table (CSV carrying `res_i`, `res_j`, `cls` and
        /// a `*_defect` column). Turns on the acceptance test: every exported defect
        /// must sit on a built defect at the same nucleotide pair.
        #[arg(long = "export-steps", value_name = "PATH")]
        export_steps: Option<PathBuf>,
        /// Worst instances printed per class.
        #[arg(long, default_value_t = 5)]
        worst: usize,
    },
    /// Solve one design TWICE — baseline and changed — and print the A/B.
    /// Reports all four metrics and termination for both arms, plus per-KL
    /// gap and twist error.
    Ab {
        /// Any file of the design.
        design: PathBuf,
        /// Baseline config. Omitted uses the adopted flags.
        #[arg(long)]
        config: Option<PathBuf>,
        /// The change under test: `--set key=value`, repeatable. Applied to the
        /// baseline to make arm B.
        #[arg(long = "set", value_name = "KEY=VALUE", required = true)]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// Reference design stem for the KL template.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// What you expect the change to do, recorded beside what it did.
        ///
        /// Optional, and printed verbatim.
        #[arg(long)]
        expect: Option<String>,
    },
    /// Grow an assembly one unit at a time, each unit attaching to a random ACCESSIBLE
    /// free arm, relaxing between units.
    Grow {
        /// Any file of the design.
        design: PathBuf,
        /// Stop at this many copies.
        #[arg(long, default_value_t = 8)]
        copies: usize,
        /// Also stop after this many seconds, whichever comes first.
        #[arg(long)]
        seconds: Option<f64>,
        /// Seed for the arm order, so a run is reproducible.
        #[arg(long, default_value_t = 0)]
        seed: u64,
        /// Run config (TOML, `configs/adopted.toml`'s schema).
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag: `--set key=value`, repeatable.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Give one loop a role for this run: `--role 4=close`, repeatable; on top of the
        /// config's `[loops]`.
        #[arg(long = "role", value_name = "KEY=ROLE")]
        role: Vec<String>,
        /// How much overlap a site's best orientation may start with and still be taken,
        /// as a fraction of the unit's length. Permissive by default: the relaxation
        /// resolves a moderate overlap, and blocking marginal fits keeps growth on the
        /// periphery instead of branching. Tighten it if per-step relaxations get long.
        #[arg(long, default_value_t = 0.25)]
        max_overlap: f64,
        /// How many free sites a round scores before choosing the most compact. Bounded
        /// because free arms accumulate as the structure grows, so scoring every one
        /// would make late rounds cost many times early ones. Larger buys a more compact
        /// choice per round at more trial cost.
        #[arg(long, default_value_t = 16)]
        sites: usize,
        /// How a placement is chosen among the acceptable ones: 1.0 takes the most
        /// compact, 0.0 the least strained, and the default balances the two rankings
        /// with the strain term carrying the larger share.
        ///
        /// A pure density objective has no equilibrium: it takes the densest arrangement
        /// the overlap ceiling permits. Phase separation has a COEXISTENCE density, so the
        /// strain term is what sets it. The dial is COARSE: the score picks a single best
        /// candidate, so the weight only changes the outcome where two candidates cross,
        /// and the crossings move with assembly size.
        #[arg(long, default_value_t = 0.3)]
        density_weight: f64,
        /// Hold the assembly at this OCCUPIED VOLUME FRACTION (e.g. 0.06) instead of
        /// minimising its radius of gyration. Below the target units pack inward; at it,
        /// only placements that enlarge the structure keep it there, so growth moves to
        /// the surface. Occupancy is 0.5 nm^3 per nucleotide inside the sphere matching
        /// the radius of gyration.
        #[arg(long, conflicts_with = "target_mg_ml")]
        target_occupancy: Option<f64>,
        /// Hold the assembly at this RNA CONCENTRATION, mg/mL, over the same Rg-matched
        /// sphere: RNA mass from the design's sequence over the sphere's volume, converted
        /// exactly to the occupancy `--target-occupancy` takes.
        #[arg(long)]
        target_mg_ml: Option<f64>,
        /// RESUME a growth run: the join list it saved (a snapshot's `copies_NNNN.toml`, or
        /// `--save-joins` output). Needs `--resume-from`. `--copies` counts the total, and
        /// 0 grows without a copy limit.
        #[arg(long, requires = "resume_from")]
        resume_joins: Option<PathBuf>,
        /// The structure to resume from: a snapshot's `.pos` (exact coarse positions), or
        /// an exported `.cif` as a last resort. A `.cif` gives C1' sites, not coarse
        /// positions, so its backbone steps start far from the model's ~0.5 nm and the
        /// first relax is slow. Use `.pos` whenever the snapshot has one.
        #[arg(long, requires = "resume_joins")]
        resume_from: Option<PathBuf>,
        /// How many conformations a new unit may arrive in: 1 (the default) uses the built
        /// tile only; N adds N-1 relaxed tiles drawn at random from the assembly each round.
        /// A relaxed donor carries the strain of its own neighbourhood, and the placement
        /// score (starting overlap) cannot see it, so values above 1 trade strain for
        /// compactness. A round scores sites x arms x conformers placements, reported in
        /// the `tried` column; those are overlap tests, not relaxations.
        #[arg(long, default_value_t = 1)]
        conformers: usize,
        /// Units added per relaxation. Each unit in a chunk is still chosen by the same
        /// score, against the structure including the chunk's earlier (unrelaxed) units;
        /// the chunk is then relaxed once, with the retries on its last unit. 1 relaxes
        /// after every unit. Larger chunks trade how well each unit sees its neighbours'
        /// relaxed positions for fewer relaxations.
        #[arg(long, default_value_t = 1)]
        chunk: usize,
        /// Write a structure into this directory as growth proceeds, plus a
        /// `growth.csv` row per unit. Each snapshot is mmCIF with its own join list,
        /// so any member of the series can be rebuilt on its own.
        #[arg(long)]
        snapshot_dir: Option<PathBuf>,
        /// How many units between snapshots.
        #[arg(long, default_value_t = 10)]
        snapshot_every: usize,
        /// Write the grown structure as an atomistic PDB.
        #[arg(long)]
        pdb: Option<PathBuf>,
        /// Write the join list the growth produced, as an assembly config.
        #[arg(long)]
        save_joins: Option<PathBuf>,
    },
    /// Scan a FOLDER for designs and report which will build.
    ///
    /// Uses the same `rnatwine_run::discover::scan` and reference-needed
    /// verdict as the app's folder browser.
    Discover {
        /// The folder. Scanned at this level and one level of subdirectories.
        folder: PathBuf,
        /// Also print the absolute paths of each design's files.
        #[arg(long)]
        paths: bool,
    },
}

/// `rnatwine import`: write the design folder and print what was found.
/// The input-versus-rebuild table `import` ends with.
fn print_comparison(
    src: &rnatwine_run::import::Input,
    r: &rnatwine_run::import::ImportReport,
) -> Result<()> {
    use rnatwine_pdb::quality::Quality;
    let c = rnatwine_run::import::rebuild_and_compare(src, r, &Flags::adopted())?;
    println!(
        "\nquality          input versus the rebuild at the imported positions ({})",
        c.rebuild_path.display()
    );
    println!("  {}", Quality::header());
    if let Some(q) = &c.input {
        println!("  {}", q.row("input"));
    }
    println!("  {}", c.rebuild.row("rebuild (pre-relax)"));
    if let Some(x) = c.c1_rms {
        println!("  C1' rms input to rebuild {x:.2} A");
    }
    if let Some(w) = c.untrustworthy_line() {
        println!("  {w}");
    }
    let (n, groups) = &c.coarse_contacts;
    println!(
        "  {}",
        rnatwine_core::analysis::report::hard_contacts_line("the coarse model", *n, groups)
    );
    Ok(())
}

#[allow(clippy::too_many_arguments)] // one per command-line option
fn import_cmd(
    input: &[PathBuf],
    name: Option<String>,
    out: Option<PathBuf>,
    frame: usize,
    dot_bracket: Option<String>,
    sequence: Option<String>,
    sites: &[String],
    set: &[String],
    unlock: &[String],
    cage: &str,
    rebuild: bool,
) -> Result<()> {
    use rnatwine_run::import;
    let src = import::Input::from_paths(input)?;
    // The import reads one flag; any other would be accepted and ignored.
    for item in set {
        let key = item.split_once('=').map_or(item.as_str(), |(k, _)| k).trim();
        if key != "kl_hih_motif" {
            bail!("import --set {item:?}: the import reads only kl_hih_motif");
        }
    }
    apply_overrides(Flags::adopted(), set)?;
    let text_or_file = |s: Option<String>| -> Result<Option<String>> {
        Ok(match s {
            Some(v) if std::path::Path::new(&v).is_file() => Some(std::fs::read_to_string(&v)?),
            v => v,
        })
    };
    let sites = sites
        .iter()
        .map(|s| {
            s.split_once('=')
                .map(|(k, v)| (k.trim().to_string(), v.trim().to_string()))
                .with_context(|| format!("--site {s:?}: expected KEY=RANGE"))
        })
        .collect::<Result<Vec<_>>>()?;
    let opts = import::ImportOptions {
        name,
        out_dir: out,
        frame,
        dot_bracket: text_or_file(dot_bracket)?.map(|t| {
            // A file may carry a header or the sequence line; keep the structure line.
            t.lines()
                .map(str::trim)
                .rfind(|l| !l.is_empty() && l.chars().all(|c| "().[]{}<>&".contains(c)))
                .unwrap_or(t.trim())
                .to_string()
        }),
        sequence,
        sites,
        unlock: unlock
            .iter()
            .map(|s| import::parse_unlock(s))
            .collect::<Result<Vec<_>>>()?
            .concat(),
        cage: import::CageScheme::parse(cage)?,
    };
    let r = import::import(&src, &opts)?;
    println!(
        "imported {} -> {}",
        input.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(" + "),
        r.paths.dat.parent().map_or(String::new(), |p| p.display().to_string())
    );
    println!(
        "nucleotides      {} in {} strand(s) {:?}",
        r.n_nt,
        r.strand_lengths.len(),
        r.strand_lengths
    );
    if let Some((m, x)) = r.fit_rms {
        println!(
            "template fit     median {m:.3} A, max {x:.3} A{}",
            if r.oxrna_export { " (oxRNA export)" } else { "" }
        );
    }
    if let Some((m, k)) = r.links {
        println!(
            "O3'-P links      median {m:.2} A, {k} stretched (> {} A)",
            import::STRETCHED_LINK_A
        );
    }
    println!("pairs            {} ({} stem pairs)", r.pair_source, r.stems.len());
    println!("kissing loops    {}", r.loops.len());
    for (k, l) in r.loops.iter().enumerate() {
        let src = if r.pair_source == "inferred" { l.source.word() } else { r.pair_source };
        let d = r.loop_drawn_nm[k];
        let role = if d > rnatwine_core::model::loop_roles::CLOSE_LOOP_NM {
            ", needs a role unless a join uses it"
        } else {
            ""
        };
        let class =
            r.loop_class[k].map_or("no KL context", rnatwine_core::io::kl_context::KlClass::word);
        let how = if r.loop_context[k] == "as found" {
            String::new()
        } else {
            format!(", {}", r.loop_context[k])
        };
        println!(
            "  {:<3} {}-{} / {}-{}  {class} ({src}, drawn {d:.1} nm apart{role}{how})",
            k + 1,
            l.fwd.0,
            l.fwd.1,
            l.rev.0,
            l.rev.1
        );
    }
    for h in &r.halves {
        println!("  site {} {}-{}", h.key, h.range.0, h.range.1);
    }
    if !r.candidates.is_empty() {
        println!("unpaired hairpin loops (connector candidates; name them with --site):");
        for (a, b) in &r.candidates {
            println!("  {a}-{b}");
        }
    }
    for l in &r.locks {
        println!(
            "locked           {} nt at their imported geometry ({}): {}-{}",
            l.sites.len(),
            l.reason,
            l.sites[0],
            l.sites[l.sites.len() - 1]
        );
    }
    if !r.context_released.is_empty() {
        println!("not kissing loops (crossing pairs in no KL context; released, and locked where the structure has atoms):");
        for ((f, q), why) in &r.context_released {
            println!("  {}-{} / {}-{}  {why}", f.0, f.1, q.0, q.1);
        }
    }
    if !r.seq_ambiguous.is_empty() {
        println!("loop sequences with more than one free partner (stamped? assign with --site or a dot-bracket):");
        for (f, q) in &r.seq_ambiguous {
            println!("  {}-{} ~ {}-{}", f.0, f.1, q.0, q.1);
        }
    }
    if !r.crossing_left.is_empty() {
        println!("crossing helices not taken as loops:");
        let locked = |i: usize| r.locks.iter().any(|l| l.sites.binary_search(&i).is_ok());
        for &((i, j), k) in &r.crossing_left {
            let held = (0..k).all(|d| locked(i + d) && locked(j - d));
            println!(
                "  {i}-{} / {}-{j}  {k} pair(s), {}",
                i + k - 1,
                j + 1 - k,
                if held { "locked" } else { "free" }
            );
        }
    }
    if !r.ambiguous.is_empty() {
        println!("close calls between a stem and a crossing helix (review): {:?}", r.ambiguous);
    }
    for b in &r.breaks {
        println!("strand break after {}: {}", b.after, b.reason);
    }
    for n in &r.notes {
        println!("note: {n}");
    }
    for p in &r.patches {
        println!("INPUT PATCHED    {p}");
    }
    println!("manifest         {}", r.manifest.display());
    if let Some(l) = &r.ligands {
        println!("ligands          {}", l.display());
    }
    if rebuild {
        print_comparison(&src, &r)?;
    }
    Ok(())
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    if let Some(n) = cli.threads {
        if n == 0 {
            bail!("--threads takes a count of at least 1");
        }
        rnatwine_core::solve::pool::set_thread_cap(n);
    }
    session::set_start_settings(session::StartSettings {
        seeds: cli.short_chain_seeds,
        short_chain_dir: cli.short_chains.clone(),
        save_starts: cli.save_starts.clone(),
    })?;
    match cli.command {
        Command::Import {
            input,
            name,
            out,
            frame,
            dot_bracket,
            sequence,
            no_rebuild,
            sites,
            set,
            unlock,
            cage,
        } => import_cmd(
            &input,
            name,
            out,
            frame,
            dot_bracket,
            sequence,
            &sites,
            &set,
            &unlock,
            &cage,
            !no_rebuild,
        ),
        Command::PyfurnaceJson { design, coords, out, python, tall_rows } => pyfurnace_json_cmd(
            &design,
            coords.as_deref(),
            out.as_deref(),
            python.as_deref(),
            tall_rows,
        ),
        Command::Inventory { design } => inventory(&design),
        Command::Loops { design, config, set, role, save, tsv } => {
            loops_cmd(&design, config.as_deref(), &set, &role, save, tsv)
        }
        Command::Adjust {
            design,
            role,
            edits,
            bases,
            out,
            name,
            engine,
            python,
            relax,
            quick,
            config,
            set,
            pdb,
        } => adjust_cmd(
            &design,
            &edits,
            bases.as_deref(),
            &out,
            name.as_deref(),
            &engine,
            python.as_deref(),
            relax,
            quick,
            config.as_deref(),
            &set,
            &role,
            pdb.as_deref(),
        ),
        Command::Relax {
            design,
            config,
            set,
            role,
            save_config,
            reference,
            kl_template,
            save,
            write_dat,
            pdb,
            source_numbering,
            start,
            map,
            map_resolution,
            map_weight_scale,
            map_dat,
            map_pdb,
            map_check,
            map_noise,
            map_hand,
            map_frame,
        } => {
            // `--kl-template X` is exactly `--set kl_template_source=X`, appended
            // so an explicit `--set` of the same key wins by position.
            let mut set = set;
            if let Some(t) = &kl_template {
                set.insert(0, format!("kl_template_source={t}"));
            }
            let noise = rnatwine_run::maprelax::NoiseFrom::parse(
                map_noise.as_deref().unwrap_or("residual"),
            )?;
            let hand =
                rnatwine_run::experiment::Hand::parse(map_hand.as_deref().unwrap_or("auto"))?;
            let frame =
                rnatwine_run::maprelax::MapFrame::parse(map_frame.as_deref().unwrap_or("map"))?;
            let into_map = map.map(|path| IntoMap {
                path,
                resolution_ang: map_resolution,
                weight_scale: map_weight_scale.unwrap_or(1.0),
                dat: map_dat,
                pdb: map_pdb,
                check: map_check,
                noise,
                hand,
                frame,
            });
            relax(
                &design,
                config.as_deref(),
                &set,
                &role,
                save_config.as_deref(),
                reference.as_deref(),
                save.as_deref(),
                write_dat.as_deref(),
                pdb.as_deref(),
                source_numbering,
                start.as_deref(),
                into_map.as_ref(),
            )
        }
        Command::Score { design, coords, config, set, role, bits } => {
            score_cmd(&design, &coords, config.as_deref(), &set, &role, bits)
        }
        Command::ShortChains { design, config, set, role } => {
            if cli.short_chains.is_none() {
                bail!("short-chains leaves its result in --short-chains DIR; name one");
            }
            let files = design_files(&design, Some(&config), &role)?;
            let flags = load_flags(Some(&config), &set)?;
            let spec = load_assembly(Some(&config))?
                .with_context(|| format!("{} has no [assembly] block", config.display()))?;
            print_arm(&flags);
            println!("design            {}", files.name);
            println!("{}", session::relax_short_chains(&files, &flags, &spec)?);
            Ok(())
        }
        Command::RingScan {
            design,
            config,
            sizes,
            rings_only,
            save_rings,
            chains_from,
            set,
            role,
            csv,
        } => {
            let phase = match (rings_only, save_rings, chains_from) {
                (true, Some(d), _) => ScanPhase::Rings(d),
                (_, _, Some(d)) => ScanPhase::Chains(d),
                _ => ScanPhase::Both,
            };
            ring_scan_cmd(&design, &config, &sizes, &phase, &set, &role, csv.as_deref())
        }
        Command::GradCheck {
            design,
            coords,
            config,
            set,
            role,
            perturb_nm,
            seed,
            sample,
            h,
            rel_tol,
            tsv,
        } => grad_check_cmd(
            &design,
            coords.as_deref(),
            config.as_deref(),
            &set,
            &role,
            (perturb_nm, seed),
            sample,
            (h, rel_tol),
            tsv.as_deref(),
        ),
        Command::Compare { design, coords, reference, enclose, csv } => {
            compare_cmd(&design, &coords, &reference, enclose, csv.as_deref())
        }
        Command::MapCoords { design, from, chains, out } => {
            map_coords_cmd(&design, &from, &chains, &out)
        }
        Command::ExportPdb {
            design,
            out,
            config,
            set,
            role,
            reference,
            built,
            start,
            source_numbering,
            stack_fit_csv,
        } => export_pdb(
            &design,
            &out,
            config.as_deref(),
            &set,
            &role,
            reference.as_deref(),
            if built { Geometry::Built } else { Geometry::Relaxed },
            start,
            stack_fit_csv.as_deref(),
            source_numbering,
        ),
        Command::Report { run } => report_from_run(&run),
        Command::Validate { design, config, set, role, reference, csv, export_steps, worst } => {
            validate(
                &design,
                config.as_deref(),
                &set,
                &role,
                reference.as_deref(),
                csv.as_deref(),
                export_steps.as_deref(),
                worst,
            )
        }
        Command::Ab { design, config, set, role, reference, expect } => {
            ab(&design, config.as_deref(), &set, &role, reference.as_deref(), expect.as_deref())
        }
        Command::Grow {
            design,
            copies,
            seconds,
            seed,
            config,
            set,
            role,
            max_overlap,
            sites,
            density_weight,
            target_occupancy,
            target_mg_ml,
            resume_joins,
            resume_from,
            conformers,
            chunk,
            snapshot_dir,
            snapshot_every,
            pdb,
            save_joins,
        } => grow(
            &design,
            copies,
            seconds,
            seed,
            config.as_deref(),
            &set,
            &role,
            max_overlap,
            sites,
            density_weight,
            target_occupancy,
            target_mg_ml,
            resume_joins.as_deref(),
            resume_from.as_deref(),
            conformers,
            chunk,
            snapshot_dir.as_deref(),
            snapshot_every,
            pdb.as_deref(),
            save_joins.as_deref(),
        ),
        Command::Discover { folder, paths } => discover(&folder, paths),
    }
}

/// Scan a folder and print each design with the KL template it resolves to.
///
/// No design needs a reference: the baked 3HT motif is the terminal fallback.
fn discover(folder: &Path, show_paths: bool) -> Result<()> {
    let scan = rnatwine_run::discover::scan(folder);
    println!("folder            {}", scan.root.display());
    println!("directories       {} (this one plus one level of subdirectories)", scan.dirs_scanned);
    println!("designs found     {}", scan.designs.len());
    println!("incomplete        {}", scan.incomplete.len());
    // Counted, never blocking: an unpaired KL has no partner to pull on, which is a
    // model, not a fault.
    let unpaired = scan.with_unpaired_kl();
    if !unpaired.is_empty() {
        println!(
            "unpaired KLs      {} loop(s) across {} design(s), unrestrained",
            unpaired.iter().map(|d| d.n_unpaired_kl).sum::<usize>(),
            unpaired.len()
        );
    }
    println!("scan time         {:.3} s", scan.elapsed_s);

    if !scan.designs.is_empty() {
        println!("\ndesigns");
        for d in &scan.designs {
            println!("  {}", d.line());
            if show_paths {
                println!("      dat    {}", d.files.dat.display());
                println!("      forces {}", d.files.forces.display());
                println!("      txt    {}", d.files.txt.display());
                match &d.files.top {
                    Some(p) => println!("      top    {}", p.display()),
                    None => println!("      top    absent (normal; sequence falls back)"),
                }
            }
            if matches!(
                &d.loadability,
                rnatwine_run::discover::Loadability::Ready(t) if t.is_baked_default()
            ) {
                // The baked 3HT motif is the fallback here, so the ordinary command
                // needs no flags at all.
                println!(
                    "      -> no closed loop of its own, so it uses the BAKED 3HT MOTIF \
                     (built-in default). Folds as-is:"
                );
                println!("             rnatwine relax {}", d.files.dat.display());
                println!(
                    "         Overrides, if you have a better motif than 3HT's: \
                     --reference <design> lifts one off a sibling's formed loop, \
                     --kl-template deposited builds from deposited-structure constants."
                );
                if !d.references.is_empty() {
                    println!(
                        "         Siblings here that could donate one: {}",
                        d.references.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", ")
                    );
                }
            }
        }
    }

    if !scan.incomplete.is_empty() {
        println!("\nincomplete (reported, not skipped)");
        for i in &scan.incomplete {
            println!("  {}", i.line());
            println!("      in {}", i.dir.display());
        }
    }

    let needing = scan.on_baked_default();
    println!(
        "\nsummary           {} with a motif of their own, {} on the baked 3HT default, \
         {} will not build",
        // "a motif of their own" is not the same as `Ready`: every readable design
        // is `Ready`, but only some have a closed loop of their own.
        scan.designs
            .iter()
            .filter(|d| {
                matches!(
                    &d.loadability,
                    rnatwine_run::discover::Loadability::Ready(t) if !t.is_baked_default()
                )
            })
            .count(),
        needing.len(),
        scan.designs
            .iter()
            .filter(|d| matches!(
                d.loadability,
                rnatwine_run::discover::Loadability::Blocked { .. }
            ))
            .count()
    );
    if !needing.is_empty() {
        println!(
            "                  no closed loop of their own: {}",
            needing.iter().map(|d| d.name.as_str()).collect::<Vec<_>>().join(", ")
        );
        println!(
            "                  every one folds as-is on the baked 3HT motif — no --reference \
             and no --kl-template needed."
        );
    }
    println!(
        "                  A design's OWN closed loop always wins over the baked default; \
         measured motif differences from 3HT reach 3.4e-03 nm."
    );
    Ok(())
}

/// Load a config file, or the adopted flags when none is given, then apply any
/// `--set key=value` overrides.
fn load_flags(config: Option<&Path>, set: &[String]) -> Result<Flags> {
    let base = match config {
        Some(p) => {
            let c = Config::load(p).with_context(|| format!("reading {}", p.display()))?;
            c.flags
        }
        // `Flags::adopted()` is `configs/adopted.toml`'s [flags] block; a test
        // asserts the shipped file parses to exactly this. `Flags::default()`
        // alone is not the adopted physics.
        None => Flags::adopted(),
    };
    apply_overrides(base, set)
}

/// A design's files with the run config's `[loops]` roles attached, so every command
/// that takes a config resolves loop roles the same way.
fn pyfurnace_json_cmd(
    design: &Path,
    coords: Option<&Path>,
    out: Option<&Path>,
    python: Option<&Path>,
    tall_rows: bool,
) -> Result<()> {
    use rnatwine_run::{adjust, blueprint};
    let files = DesignFiles::discover(design)?;
    let out = out.map_or_else(
        || {
            if coords.is_some() {
                blueprint::relaxed_default_path(&files.dat)
            } else {
                blueprint::default_path(&files.dat)
            }
        },
        Path::to_path_buf,
    );
    // What does not need pyFuRNAce is checked before looking for it.
    match coords {
        Some(c) => blueprint::request_with_coords(&files.dat, c).map(|_| ())?,
        None => blueprint::request(&files.dat).map(|_| ())?,
    }
    let (found, tried) = adjust::find_pyfurnace(python);
    let Some(f) = found else {
        let t: Vec<String> =
            tried.iter().map(|(p, why)| format!("  {}: {why}", p.display())).collect();
        bail!(
            "no Python with pyFuRNAce found; name one with --python or {}. Tried:\n{}",
            adjust::PYTHON_ENV,
            t.join("\n")
        );
    };
    println!("{}", f.line());
    let r = blueprint::write_opts(&f.python, &files.dat, coords, &out, tall_rows)?;
    println!("design            {} ({} nt)", files.name, r.n_nt);
    if let Some(c) = coords {
        println!("coordinates       {}", c.display());
    }
    println!("blueprint         {}", r.line());
    for l in &r.loops_left {
        println!("  left out        {} {:?}/{:?}: {}", l.class, l.fwd, l.rev, l.why);
    }
    if !r.ok {
        bail!(
            "not written: the file pyFuRNAce read back differs from the design: {}",
            r.problems.join("; ")
        );
    }
    println!("written           {}", out.display());
    Ok(())
}

fn design_files(design: &Path, config: Option<&Path>, roles: &[String]) -> Result<DesignFiles> {
    let mut f = DesignFiles::discover(design)?;
    if let Some(p) = config {
        f.roles = Config::load(p).with_context(|| format!("reading {}", p.display()))?.loops;
    }
    for r in roles {
        let (k, v) =
            r.split_once('=').with_context(|| format!("--role {r:?}: expected KEY=ROLE"))?;
        f.roles.get_or_insert_with(Default::default).insert(
            k.trim().to_string(),
            rnatwine_core::model::loop_roles::Role::parse(v.trim())
                .with_context(|| format!("--role {r:?}"))?,
        );
    }
    Ok(f)
}

/// The loops a run did not close on the tile, with where each role came from (`joined`: the
/// run's assembly joins it), and any drawn open that it did close.
fn print_loop_roles(loops: &[rnatwine_core::model::loop_roles::LoopInfo]) {
    let open: Vec<String> = loops
        .iter()
        .filter(|l| !l.role.closes())
        .map(|l| {
            format!("{} {} ({:.1} nm, {})", l.key, l.role.as_str(), l.drawn_nm, l.source.as_str())
        })
        .collect();
    let closed_open: Vec<String> = loops
        .iter()
        .filter(|l| l.role.closes() && l.drawn_open())
        .map(|l| format!("{} ({:.1} nm, {})", l.key, l.drawn_nm, l.source.as_str()))
        .collect();
    println!(
        "loop roles        {} declared, {} closed on the tile; not closed: {}{}",
        loops.len(),
        loops.len() - open.len(),
        if open.is_empty() { "none".to_string() } else { open.join(", ") },
        if closed_open.is_empty() {
            String::new()
        } else {
            format!("; drawn open and closed: {}", closed_open.join(", "))
        }
    );
}

/// For a command that builds without solving: the loops it built with their provisional role
/// because nothing gave them one.
fn print_provisional(files: &DesignFiles, assembly: Option<&AssemblySpec>) -> Result<()> {
    let loops = session::loop_roles_for(files, assembly)?;
    let pending: Vec<String> = rnatwine_core::model::loop_roles::undecided(&loops)
        .iter()
        .map(|l| format!("{} {} ({:.1} nm)", l.key, l.role.as_str(), l.drawn_nm))
        .collect();
    if !pending.is_empty() {
        println!(
            "loop roles        {} loop(s) have no role and were built with the \"drawn\" rule's: {}; \
             a relax asks for them (rnatwine loops)",
            pending.len(),
            pending.join(", ")
        );
    }
    Ok(())
}

/// `rnatwine loops`: every declared loop and its role, decisions first. With `--config`, the
/// loops its `[assembly]` joins across copies are joins under the `"ask"` rule.
fn loops_cmd(
    design: &Path,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    save: bool,
    tsv: bool,
) -> Result<()> {
    use rnatwine_core::model::loop_roles::{decision_order, loops_tsv, undecided_lines};
    let files = design_files(design, config, roles)?;
    // Read for its refusals only: the roles take nothing from the flags.
    load_flags(config, set)?;
    let assembly = load_assembly(config)?;
    let loops = session::loop_roles_for(&files, assembly.as_ref())?;
    let pending = undecided_lines(&loops);
    if tsv {
        print!("{}", loops_tsv(&loops));
        if save {
            let p = session::save_roles(&files, &loops)?;
            eprintln!("roles written     {}", p.display());
        }
        if !pending.is_empty() {
            eprintln!("undecided         {} loop(s): a solve asks for a role first", pending.len());
        }
        return Ok(());
    }
    let (top, rest) = decision_order(&loops);
    println!(
        "{}: {} declared loop(s); default rule \"ask\"; saved roles {}{}",
        files.name,
        loops.len(),
        if session::roles_path(&files).exists() {
            session::roles_path(&files).display().to_string()
        } else {
            "none".into()
        },
        match &assembly {
            Some(a) => format!("; assembly of {} copies from the config", a.copies),
            None => String::new(),
        }
    );
    println!("  {:<8} {:>3} {:>9}  {:<9} {:<9} default", "loop", "bp", "drawn nm", "role", "from");
    for &i in &top {
        let l = &loops[i];
        println!(
            "  {:<8} {:>3} {:>9.1}  {:<9} {:<9} {}",
            l.key,
            l.bp,
            l.drawn_nm,
            if l.undecided() { "?" } else { l.role.as_str() },
            l.source.as_str(),
            l.default.map_or("ask", rnatwine_core::model::loop_roles::Role::as_str)
        );
    }
    if !rest.is_empty() {
        let max = rest.iter().map(|&i| loops[i].drawn_nm).fold(0.0_f64, f64::max);
        println!(
            "  ... and {} loop(s) drawn closed (halves <= {max:.1} nm apart), all close",
            rest.len()
        );
    }
    if !pending.is_empty() {
        println!(
            "undecided         {} loop(s) need a role before a relax, score or ring scan:",
            pending.len()
        );
        for l in &pending {
            println!("  {l}");
        }
        println!(
            "  give one with --role KEY=ROLE (close, open or join), in a [loops] table of the \
             --config, or save it here with --role KEY=ROLE --save"
        );
    }
    if save {
        let p = session::save_roles(&files, &loops)?;
        println!("roles written     {}", p.display());
    }
    Ok(())
}

/// The `[assembly]` block of a config file, if there is one.
///
/// Read from the same file and the same reader `load_flags` uses — an assembly is per-run
/// configuration, not a second mechanism.
fn load_assembly(config: Option<&Path>) -> Result<Option<AssemblySpec>> {
    let Some(p) = config else { return Ok(None) };
    let c = Config::load(p).with_context(|| format!("reading {}", p.display()))?;
    if c.blocks.is_some() {
        bail!(
            "{} builds its assembly from blocks (saved runs, [[assembly.block]]): `relax` and \
             `export-pdb` read such a config, and every other command reads the run file a relax \
             of it saves (--save)",
            p.display()
        );
    }
    Ok(c.assembly)
}

/// A config given as blocks (`[[assembly.block]]`): its runs read, expanded into one assembly
/// of `files` and each block placed by the join fit, the placement printed. The loop roles the
/// assembly takes go onto `files`. Also the `start` line naming every run and its digest.
/// `None` for any other config.
fn block_start(
    config: Option<&Path>,
    files: &mut DesignFiles,
    flags: &Flags,
    refs: Option<&(PathBuf, PathBuf)>,
) -> Result<Option<(rnatwine_run::blocks::BlockStart, String)>> {
    let Some(p) = config else { return Ok(None) };
    let c = Config::load(p).with_context(|| format!("reading {}", p.display()))?;
    let Some(cfg) = c.blocks else { return Ok(None) };
    let bs = rnatwine_run::blocks::assemble_config(files, flags, refs, &cfg)?;
    files.roles.clone_from(&bs.roles);
    for l in bs.lines() {
        println!("blocks            {l}");
    }
    let mut runs = Vec::new();
    for b in &cfg.blocks {
        runs.push(format!(
            "{} x{} (FNV-1a {})",
            b.run.display(),
            b.count,
            session::file_digest(&b.run)?
        ));
    }
    let line = format!(
        "start             the blocks placed by the join fit ({} nt): {}",
        bs.start.len(),
        runs.join(", ")
    );
    Ok(Some((bs, line)))
}

/// Apply `key=value` overrides through `Flags::from_toml`, the same validated
/// reader a config file goes through, so an out-of-scope or misspelled key is
/// refused by name identically. Values are parsed as TOML (`true`, `6`,
/// `"quadratic"`, ...); a bare word invalid as TOML is retried as a string.
fn apply_overrides(base: Flags, set: &[String]) -> Result<Flags> {
    if set.is_empty() {
        return Ok(base);
    }
    let mut table = base.to_toml_table();
    for item in set {
        let (key, raw) =
            item.split_once('=').with_context(|| format!("--set {item:?} is not key=value"))?;
        let key = key.trim();
        let raw = raw.trim();
        // Parse as a TOML value. `x = <raw>` is the smallest document that
        // yields one.
        let parsed = format!("x = {raw}")
            .parse::<toml::Table>()
            .ok()
            .and_then(|t| t.get("x").cloned())
            // A bare word: `--set twist_axis=midpoint` without quotes.
            .unwrap_or_else(|| toml::Value::String(raw.to_string()));
        table.insert(key.to_string(), parsed);
    }
    let flags = Flags::from_toml(&table).map_err(|e| anyhow::anyhow!("{e}"))?;
    // The same non-finite screen the GUI applies. TOML carries `nan` and `inf`
    // and the reader type-checks rather than range-checks, so a non-finite value
    // would otherwise be accepted and poison every energy in the run silently.
    let bad = rnatwine_run::knobs::non_finite(&flags);
    if !bad.is_empty() {
        bail!(
            "not a finite number: {}. The config reader accepts TOML's nan and inf literals \
             without complaint, so this is screened here rather than left to poison the solve.",
            bad.join(", ")
        );
    }
    Ok(flags)
}

/// One line naming the parameter set a run is using, printed by every
/// solving subcommand so a report is never mistaken for an adopted-path result.
fn print_arm(flags: &Flags) {
    println!("parameters        {}", rnatwine_run::knobs::arm_label(flags));
    for d in rnatwine_run::knobs::diff_from_adopted(flags) {
        let mut extra = String::new();
        if d.changes_the_case {
            extra.push_str("   [rebuilds the case, not only the solve]");
        }
        if d.departs_from_a_fit {
            extra.push_str("   [departs from a measured/fitted value]");
        }
        println!("                  {}{extra}", d.line());
    }
}

/// Resolve a `--reference` stem into the `.dat`/`.txt` pair `CaseOptions` wants.
fn reference_pair(stem: Option<&Path>) -> Result<Option<(PathBuf, PathBuf)>> {
    let Some(s) = stem else { return Ok(None) };
    let f = DesignFiles::discover(s)
        .with_context(|| format!("resolving the reference design {}", s.display()))?;
    Ok(Some((f.dat, f.txt)))
}

// ── inventory ────────────────────────────────────────────────────────────────

fn inventory(design: &Path) -> Result<()> {
    let f = DesignFiles::discover(design)?;
    let cfg = read_configuration(&f.dat)?;
    let pairs = mutual_traps(&f.forces)?;
    let pk = read_pseudoknots(&f.txt)?;
    let pos = cfg.pos_nm();
    let (strands, strand_notices) = Strands::resolve(f.top.as_deref(), Some(&f.txt), cfg.n())?;
    let es = classify_edges_default(&cfg.com, &pairs, &strands);
    // The IUPAC reader: a design's topology file can carry degenerate codes, and the
    // four-base reader returns [] for those silently.
    let seq = f.top.as_ref().map(read_sequence_iupac).unwrap_or_default();

    let bkls = pk
        .structure
        .as_deref()
        .map(|s| detect_bkls(s, &pk.kissing_loops, MIN_BP, Some(&pos)))
        .unwrap_or_default();
    let undeclared: Vec<_> = bkls.iter().filter(|b| !b.declared).collect();

    println!("design            {}", f.name);
    println!("n_nt              {}", cfg.n());
    println!(
        "strands           {} [{}], lengths {:?}",
        strands.len(),
        strands.source().as_str(),
        strands.lengths()
    );
    for n in &strand_notices {
        println!("                  {n}");
    }
    println!("box               {:?}", cfg.box_size);
    println!("pairs             {}", pairs.len());
    println!("backbone          {}", es.count(EdgeClass::Backbone));
    let n_cx = es.count(EdgeClass::Crossov);
    if n_cx == 0 {
        // Never a bare 0 — see the module docs.
        println!(
            "crossovers        0   [CAVEAT: CROSSOVER_THRESHOLD_OXU = 1.2 oU classifies none. \
             Crossover steps just under it are all read as backbone — a reproduced upstream \
             defect, not a property of the design.]"
        );
    } else {
        println!("crossovers        {n_cx}");
    }
    println!("rungs             {}", es.count(EdgeClass::Rung));
    println!(
        "diagonals         {} T / {} B",
        es.count(EdgeClass::DiagonalT),
        es.count(EdgeClass::DiagonalB)
    );
    // The design export, when the design ships one: its motif matrix is the only
    // declaration of a design's modularity, and whether its grid mapping resolves is the
    // gate `motif_lock` has to pass.
    let (export, notes) = rnatwine_core::io::pyfurnace_json::read(&f.dat);
    match &export {
        Some(e) => {
            let cand: Vec<_> = e.autopairing_off().collect();
            println!(
                "declared motifs   export v{}, {} cell(s) over {} nt, mapping verified for \
                 {}/{}; {} candidate(s) with autopairing off",
                e.version,
                e.cells.len(),
                e.n_nt,
                e.n_sequence_verified,
                e.n_sequence_verified + e.n_sequence_failed,
                cand.len()
            );
            let mut by_type: std::collections::BTreeMap<&str, (usize, usize)> =
                std::collections::BTreeMap::new();
            for c in &e.cells {
                let slot = by_type.entry(c.motif_type.as_str()).or_default();
                slot.0 += 1;
                if !c.autopairing {
                    slot.1 += 1;
                }
            }
            for (t, (n, off)) in by_type {
                println!("  {t:<18} {n:>5} cell(s), {off:>5} with autopairing off");
            }
            for c in cand {
                println!(
                    "  candidate {:<16} {:>4} nt, {:>3} declared pair(s), {:.4} of the design",
                    c.label(),
                    c.sites.len(),
                    c.pairs.len(),
                    c.sites.len() as f64 / e.n_nt.max(1) as f64
                );
            }
        }
        None => {
            for n in &notes {
                println!("declared motifs   {n}");
            }
        }
    }
    println!("declared KLs      {}", pk.kissing_loops.len());
    println!("half-declared     {}", pk.incomplete.len());
    // A half-declared entry is an unpaired KL: the class says whether the dot-bracket
    // agrees it has no partner, which is the difference between normal and a dropped
    // interaction.
    for u in rnatwine_core::io::pyfurnace_pk::classify_unpaired(&pk) {
        let range = u.range.map_or("no range".to_string(), |(a, b)| format!("{a}-{b}"));
        println!("  {:<8} [{range}]  {}", u.key, u.class.as_str());
    }
    match &f.top {
        Some(p) => println!(
            "topology          {} ({} chars{})",
            p.display(),
            seq.len(),
            if f.has_placeholders() {
                ", carries N/K placeholders — an export will draw a random pair-consistent sequence"
            } else {
                ""
            }
        ),
        None => println!(
            "topology          absent (normal; the sequence comes from the .txt or a random draw)"
        ),
    }
    println!("bKLs (undeclared) {}", undeclared.len());
    for b in &undeclared {
        println!(
            "  fwd {:?} rev {:?}  {} bp  pair {:.3} A  rise asymmetry {:.3} A",
            b.fwd_range,
            b.rev_range,
            b.helix.pairs.len(),
            b.mean_pair_ang.unwrap_or(f64::NAN),
            b.rise_asymmetry_ang.unwrap_or(f64::NAN)
        );
    }
    if !undeclared.is_empty() {
        println!(
            "  [These are pseudoknot helices no dict entry covers. `check` never scores a bKL, \
             so there is no formed/unformed result for them.]"
        );
    }
    Ok(())
}

/// Build a design and score its as-built coordinates against the absolute covalent
/// limits, with no solve.
///
/// The build-affecting flags are read the same way a solve reads them, so the edge
/// classes and open-loop verdict this scores are the ones the adopted path would use.
#[allow(clippy::too_many_arguments)]
fn validate(
    design: &Path,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    reference: Option<&Path>,
    csv: Option<&Path>,
    export_steps: Option<&Path>,
    worst: usize,
) -> Result<()> {
    use rnatwine_core::analysis::validate as builtcheck;
    use rnatwine_core::model::build::build_case;

    let f = design_files(design, config, roles)?;
    let flags = load_flags(config, set)?;
    let reference = reference.map(DesignFiles::discover).transpose()?;
    let refs = reference.as_ref().map(|r| (r.dat.clone(), r.txt.clone()));
    // The build options every solve uses, so this checks the case a solve would fold.
    let opts = session::build_options(&f, &flags, refs.as_ref(), None)?;

    let case = build_case(&f.dat, &f.forces, &f.txt, &opts)
        .with_context(|| format!("build_case({})", f.name))?;
    let v = builtcheck::validate_built(&case);

    println!("design            {}", f.name);
    print_provisional(&f, None)?;
    println!("n_nt              {}", case.n_nt());
    println!(
        "steps judged      {}   ({} crossover-class, {} with non-adjacent partners)",
        v.steps_judged, v.steps_crossover_class, v.steps_interhelix_topology
    );
    println!(
        "rungs judged      {}   (a loop judged open at build carries no rung edge; its gap \
         is its openness, not a malformed rung)",
        v.rungs_judged
    );
    println!(
        "limits            reach {:.3} nm intra / {:.3} nm helix-jumping, floor {:.3} nm, \
         rung {:.4} +- {:.3} nm",
        builtcheck::REACH_INTRA_NM,
        builtcheck::REACH_CROSSOVER_NM,
        builtcheck::STEP_FLOOR_NM,
        builtcheck::RUNG_TARGET_NM,
        builtcheck::RUNG_TOL_NM
    );
    for c in builtcheck::BuiltDefectClass::all() {
        println!("{:<18}{}", c.as_str(), v.count(c));
    }
    let (n_hard, groups) = rnatwine_core::analysis::report::hard_contacts_within(
        &case.pos_built,
        &case.pairs,
        &case.segments,
        None,
    );
    println!(
        "hard contacts     {}",
        rnatwine_core::analysis::report::hard_contacts_line("the drawing", n_hard, &groups)
    );
    // A step whose partners are not adjacent but which is not crossover-class is judged
    // against the tighter limit. Reported, not silently exempted.
    let jumping = v
        .of_class(builtcheck::BuiltDefectClass::UnreachableLinker)
        .iter()
        .filter(|d| d.topology == Some(builtcheck::StepTopology::Interhelix))
        .count();
    if jumping > 0 {
        println!(
            "                  [NOTE: {jumping} of them pair into non-adjacent partners yet \
             are not crossover-class, so they were judged against the intra reach. Under \
             the adopted crossover_rest_source they passed the coaxial test, so the strand \
             stays on one axis. Exempting them would leave {}.]",
            v.count(builtcheck::BuiltDefectClass::UnreachableLinker) - jumping
        );
    }

    for c in builtcheck::BuiltDefectClass::all() {
        let d = v.of_class(c);
        if d.is_empty() {
            continue;
        }
        println!("\nworst {} ({} total)", c.as_str(), d.len());
        for x in d.iter().take(worst) {
            println!(
                "  res {:<12} {:.4} nm   limit {:.4}   {:+.4}   {:<9} {:<11} stack {} ({} bp)",
                x.key(),
                x.length_nm,
                x.limit_nm,
                x.excess_nm,
                x.edge_class.as_str(),
                x.topology.map_or("-", rnatwine_core::analysis::validate::StepTopology::as_str),
                x.stack.map_or(String::from("-"), |k| k.to_string()),
                x.stack_bp
            );
        }
    }

    if let Some(p) = csv {
        std::fs::write(p, v.csv(&f.name)).with_context(|| format!("writing {}", p.display()))?;
        println!("\nwrote {}", p.display());
    }

    if let Some(p) = export_steps {
        let text =
            std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?;
        let rows = builtcheck::parse_export_steps(p, &text)?;
        let s = builtcheck::scoreboard(&v, &rows);
        println!("\n== acceptance test: every exported defect on a built defect");
        println!("export steps read {}", s.steps_read);
        println!("exported_defects  {}", s.exported_defects);
        println!(
            "explained_by_built {}   (same nucleotide pair as a built step defect)",
            s.explained_by_built
        );
        println!(
            "explained_by_rung  {}   (a nucleotide of the step is in a malformed rung; \
             counted apart, not as a strict match)",
            s.explained_by_rung
        );
        println!("unexplained        {}", s.unexplained);
        for (cls, n) in &s.unexplained_by_class {
            println!("  unexplained {cls:<16} {n}");
        }
        for (cls, n) in &s.explained_by_class {
            println!("  explained   {cls:<16} {n}");
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
/// `relax --map`: the map to relax the result into and where to write the structure fitted.
struct IntoMap {
    path: PathBuf,
    resolution_ang: Option<f64>,
    weight_scale: f64,
    dat: Option<PathBuf>,
    pdb: Option<PathBuf>,
    check: Option<PathBuf>,
    noise: rnatwine_run::maprelax::NoiseFrom,
    hand: rnatwine_run::experiment::Hand,
    frame: rnatwine_run::maprelax::MapFrame,
}

fn relax(
    design: &Path,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    save_config: Option<&Path>,
    reference: Option<&Path>,
    save: Option<&Path>,
    write_dat: Option<&Path>,
    pdb: Option<&Path>,
    source_numbering: bool,
    start: Option<&Path>,
    into_map: Option<&IntoMap>,
) -> Result<()> {
    if source_numbering && pdb.is_none() {
        bail!("--source-numbering applies to the --pdb export; give --pdb too");
    }
    // Read the map before the solve, so a map that does not read costs no relax.
    let map_input = match into_map {
        Some(m) => Some(rnatwine_run::maprelax::MapInput::read(&m.path, m.resolution_ang)?),
        None => None,
    };
    let check_input = match into_map.and_then(|m| m.check.as_ref().map(|c| (m, c))) {
        Some((m, c)) => {
            let r = m.resolution_ang.or(map_input.as_ref().map(|i| i.resolution_ang));
            Some(rnatwine_run::maprelax::MapInput::read(c, r)?)
        }
        None => None,
    };
    let mut files = design_files(design, config, roles)?;
    let mut flags = load_flags(config, set)?;
    let refs = reference_pair(reference)?;
    // Blocks supply the start, so a start of its own is refused.
    let blocks = block_start(config, &mut files, &flags, refs.as_ref())?;
    if blocks.is_some() && start.is_some() {
        bail!("--start with a config of blocks: the blocks are the start; give one or the other");
    }
    let assembly = match &blocks {
        Some((b, _)) => {
            flags = b.flags.clone();
            Some(b.spec.clone())
        }
        None => load_assembly(config)?,
    };

    print_arm(&flags);
    if let Some(w) = rnatwine_run::import::untrustworthy_input(&files.dat) {
        println!("input             {w}");
    }

    let (start_pos, start_line) = match (&blocks, start) {
        (Some((b, line)), _) => (Some(b.start.clone()), Some(line.clone())),
        (None, Some(p)) => {
            let pos = session::read_coords_nm(p)?;
            let line = format!(
                "start             {} ({} nt, FNV-1a {})",
                p.display(),
                pos.len(),
                session::file_digest(p)?
            );
            (Some(pos), Some(line))
        }
        (None, None) => (None, None),
    };
    if let Some(s) = &start_pos {
        print_start_handedness(&session::start_handedness(
            &files,
            &flags,
            refs.as_ref(),
            assembly.as_ref(),
            s,
        )?);
    }
    let mut solved = session::solve_with_progress_from(
        &files,
        &flags,
        refs.as_ref(),
        assembly.as_ref(),
        start_pos.as_ref(),
        PROGRESS_EVERY_S,
    )?;

    print_report(&files.name, &solved.report, &solved.case.strands, solved.build_s, solved.solve_s);
    if let Some(c) = &solved.state.curvature {
        println!("curvature         {}", c.line());
    }
    let spread = match session::thermal_spread(&mut solved) {
        Ok((sp, secs)) => {
            print_spread(
                &sp,
                secs,
                solved.case.assembly.as_ref().and_then(|a| a.layout.uniform_len()),
            );
            Some(sp)
        }
        Err(e) => {
            println!("thermal spread    not computed: {e}");
            None
        }
    };
    if let (Some(sp), Some(out)) = (&spread, save.or(pdb).or(write_dat)) {
        let csv = out.with_extension("rmsf.csv");
        session::write_spread_csv(
            &csv,
            sp,
            solved.case.assembly.as_ref().and_then(|a| a.layout.uniform_len()),
        )?;
        println!("thermal spread    per nucleotide in {}", csv.display());
    }
    if let Some(l) = &start_line {
        println!(
            "{l}; RMS from the built geometry {:.6} nm",
            solved.state.start_from_rmsd_nm.unwrap_or(f64::NAN)
        );
    }
    for n in &solved.case.linker_notices {
        println!("layout repair     {n}");
    }
    print_terms(&solved);
    print_kl_close(&solved);
    print_phase_schedule(&solved);
    print_start_at_minimum(&solved);
    if let Some(f) = &solved.first_stage {
        println!(
            "final stage       relaxed again from the relax's result (E {:.6}, {}, {} iteration(s), \
             {:.2} s) with the crossover bend on (k {:.1}), the propeller rested {:.1} deg off the drawing at \
             scale {:.2} and the domain-bend drive off; the energy above is the final stage's",
            f.energy,
            f.termination,
            f.iterations,
            f.solve_s,
            rnatwine_core::solve::xobend::XO_BEND_K,
            rnatwine_core::solve::xobend::XO_PROPELLER_OFFSET_DEG,
            rnatwine_core::solve::xobend::XO_PROPELLER_SCALE
        );
    }
    print_ramp(solved.ramp.as_ref());
    print_rest_continuation(solved.duplex_rest.as_ref());
    print_motif_lock(&solved.case.motif_lock);
    print_motif_reproduction(&solved.case.motif_lock, &solved.pos);
    print_assembly(&solved, solved.copy_baseline.as_ref());
    print_lattice_score(&solved);
    print_loop_roles(&solved.loops);
    print_assembly_extras(&solved.state);
    print_axis_bend_relaxed(&solved.case, &solved.pos);
    print_motif_extras(&solved.case, &solved.report);
    print_cage_coverage(&solved.case);
    if let Some(b) = &solved.kl_break {
        for l in b.lines() {
            println!("{l}");
        }
    }

    if let Some(p) = save_config {
        std::fs::write(p, rnatwine_run::knobs::to_config_toml(&flags))
            .with_context(|| format!("writing {}", p.display()))?;
        println!("\nparameter set     {}", p.display());
    }
    if let Some(p) = save {
        solved.to_runfile(refs.clone()).save(p)?;
        println!("\nrun saved         {}", p.display());
    }
    if let Some(p) = write_dat {
        // Carries the provenance stamp on its `E =` header line.
        let top = session::write_relaxed_dat(&solved, p)?;
        if let Some(l) = &start_line {
            // The sidecar names the start, so a run from it can't pass for one from the built
            // geometry.
            rnatwine_run::provenance::append_dat_provenance(
                p,
                l.trim_start_matches("start").trim(),
            )?;
        }
        println!("relaxed .dat      {}", p.display());
        if let Some(t) = top {
            println!("its topology      {}", t.display());
        }
    }
    if let Some(p) = pdb {
        let e = session::export_pdb(&files, &solved.case, &solved.pos, &solved.flags, p)?;
        println!("\nPDB export ({})", p.display());
        if let Some(sp) = &spread {
            let marked = session::set_pdb_rmsf_column(p, sp)?;
            println!(
                "  B-factor column: harmonic RMSF in A (not a B-factor); {marked} of {} nucleotides marked {:.2}, not determined",
                sp.rmsf_nm.len(),
                session::PDB_RMSF_SENTINEL_A
            );
        }
        if source_numbering {
            print_source_numbering(p, &files.dat, assembly.as_ref(), &solved.case, &solved.pos)?;
        }
        println!("  {}", e.line());
        println!("  {}", e.placement_line());
        println!("  {}", e.kl_unit_line());
        println!("  {}", e.crossover_line());
        for n in e.crossover_notes.iter().take(40) {
            println!("    {n}");
        }
        println!("  {}", e.stack_line());
    }
    if let (Some(m), Some(input)) = (into_map, &map_input) {
        relax_into_map(&files, &solved, m, input, check_input.as_ref())?;
    }
    Ok(())
}

/// `relax --map`: relax the run's result into the map and report it beside the run's own.
fn relax_into_map(
    files: &DesignFiles,
    solved: &session::Solved,
    m: &IntoMap,
    input: &rnatwine_run::maprelax::MapInput,
    check: Option<&rnatwine_run::maprelax::MapInput>,
) -> Result<()> {
    use rnatwine_run::maprelax;
    let opts = maprelax::MapOptions {
        weight_scale: m.weight_scale,
        noise: m.noise,
        hand: m.hand,
        frame: m.frame,
        hand_set_by: "--map-hand".to_string(),
    };
    let ready = maprelax::ready(input, &solved.pos, &opts)?;
    println!();
    for l in &ready.lines {
        println!("{l}");
    }
    let mut obs = maprelax::EveryProgress::new(PROGRESS_EVERY_S);
    let stage = maprelax::relax_into_map(solved.parts(), &ready.mm, &mut obs)?;
    let done = maprelax::finish(input, &ready, stage, check, &solved.pos, &opts)?;
    for l in &done.lines {
        println!("{l}");
    }
    if m.dat.is_some() || m.pdb.is_some() {
        // The fitted structure's own report: its sidecar gives the map stage's termination.
        let run = session::RunParts { files, report: &done.stage.report, ..solved.parts() };
        let w = maprelax::write_fitted(
            run,
            &done.stage.pos,
            input.map(),
            &done.record,
            m.dat.as_deref(),
            m.pdb.as_deref(),
        )?;
        for l in &w.lines {
            println!("{l}");
        }
    }
    Ok(())
}

/// Which part of a ring scan a run does: all of it, or one phase of two.
enum ScanPhase {
    Both,
    Rings(PathBuf),
    Chains(PathBuf),
}

fn ring_scan_cmd(
    design: &Path,
    config: &Path,
    sizes: &str,
    phase: &ScanPhase,
    set: &[String],
    roles: &[String],
    csv: Option<&Path>,
) -> Result<()> {
    use rnatwine_run::ring_scan;
    let files = design_files(design, Some(config), roles)?;
    let flags = load_flags(Some(config), set)?;
    let spec = load_assembly(Some(config))?
        .with_context(|| format!("{} has no [assembly] block to scan", config.display()))?;
    let sizes = ring_scan::parse_sizes(sizes)?;
    // Every size's layout is checked before the first relax.
    for &n in &sizes {
        ring_scan::ring_and_chain(&spec, n)?;
    }
    print_arm(&flags);
    println!("design            {}", files.name);
    println!(
        "ring scan         sizes {:?}; each size a ring and an open chain of the config's joins; \
         closure = E_ring - E_chain (pN·nm, and in kT at {} pN·nm)",
        sizes,
        ring_scan::KT_PN_NM
    );
    println!(
        "chain starts      the chain's own placement, the relaxed ring opened at each join, and \
         chains cut from the relaxed rings one copy larger and smaller where scanned; the \
         lowest is kept (from), and spread = highest - lowest over the n starts. Every ring is \
         relaxed first."
    );
    match phase {
        ScanPhase::Both => {}
        ScanPhase::Rings(d) => {
            println!("phase             rings alone, each saved in {}", d.display());
            let rows = ring_scan::scan_rings(&files, &flags, None, &spec, &sizes, Some(d), |r| {
                println!(
                    "ring {:>3}          E {:.6} pN·nm, {}, KL {}/{}, start {}, {:.0} s",
                    r.size, r.energy, r.termination, r.formed.0, r.formed.1, r.ring_start, r.wall_s
                );
                println!(
                    "         flipped steps {} of {} stacked step(s) changed handedness from the build",
                    r.flipped.0, r.flipped.1
                );
            })?;
            if let Some(p) = csv {
                std::fs::write(p, ring_scan::ring_csv(&rows))
                    .with_context(|| format!("writing {}", p.display()))?;
                println!("csv               {}", p.display());
            }
            return Ok(());
        }
        ScanPhase::Chains(d) => {
            println!("phase             chains alone, ring starts from {}", d.display());
            let rows = ring_scan::scan_chains(&files, &flags, None, &spec, &sizes, d, |r| {
                println!(
                    "chain {:>3}         E {:.6} pN·nm from {}, {}, KL {}/{}, {} starts, {:.0} s",
                    r.size,
                    r.energy,
                    r.from,
                    r.termination,
                    r.formed.0,
                    r.formed.1,
                    r.starts.len(),
                    r.wall_s
                );
            })?;
            if let Some(p) = csv {
                std::fs::write(p, ring_scan::chain_csv(&rows))
                    .with_context(|| format!("writing {}", p.display()))?;
                println!("csv               {}", p.display());
            }
            return Ok(());
        }
    }
    let header = ring_scan::table(&[]);
    println!("{}", header[0]);
    let rows = ring_scan::scan(&files, &flags, None, &spec, &sizes, |r| {
        println!("{}", ring_scan::table(std::slice::from_ref(r))[1]);
    })?;
    for line in ring_scan::fit_table(&rows) {
        println!("{line}");
    }
    for line in ring_scan::warnings(&rows) {
        println!("WARNING           {line}");
    }
    if let Some(p) = csv {
        std::fs::write(p, ring_scan::csv(&rows))
            .with_context(|| format!("writing {}", p.display()))?;
        println!("csv               {}", p.display());
    }
    Ok(())
}

fn score_cmd(
    design: &Path,
    coords: &Path,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    bits: bool,
) -> Result<()> {
    let files = design_files(design, config, roles)?;
    let flags = load_flags(config, set)?;
    print_arm(&flags);
    let at = session::read_coords_nm(coords)?;
    let run = if is_run_file(coords) { Some(RunFile::load(coords)?) } else { None };
    // A saved run records the loops its first solve's gate held: the schedule, not the energy.
    let held: Option<Vec<String>> = run.as_ref().and_then(|r| r.phase_held.clone());
    // And the junction state it kept, which the score builds unless the config names one.
    let (assembly, state_line) = rnatwine_run::runfile::assembly_for_score(
        load_assembly(config)?,
        run.as_ref().and_then(|r| r.assembly.as_ref()),
    );
    let s = session::score(&files, &flags, None, assembly.as_ref(), &at)?;
    let r = &s.report;
    println!("design            {}  ({} nt)", files.name, r.n_nt);
    println!("coordinates       {} (FNV-1a {})", coords.display(), session::file_digest(coords)?);
    println!("built in          {:.2} s", s.build_s);
    println!(
        "phase gate        none: every cage whole, as a relax's final solve carries them{}",
        match &held {
            Some(h) if !h.is_empty() => format!(
                "; the run's first solve held {} loop(s) to rungs ({}), its schedule only",
                h.len(),
                h.join(", ")
            ),
            None if is_run_file(coords) => "; the run file predates the gate record: a relax \
                 written before every final solve carried its cages whole may have minimised \
                 another energy (its log's phase gate line)"
                .to_string(),
            _ => String::new(),
        }
    );
    if let Some(line) = &state_line {
        println!("junction state    {line}");
    }
    println!("not solved        the energy at these coordinates under the model a relax minimises");
    println!();
    println!("energy            {:.6}", s.scored.energy);
    println!("energy at built   {:.6}", s.scored.energy_built);
    println!(
        "gradient          |g|_inf {:.2e} pN   [a relax is converged at or below {:.0e} pN]",
        s.scored.grad_inf,
        rnatwine_core::solve::lbfgs::GRAD_STOP_PN
    );
    println!(
        "grad ratio        {:.2e}   [|g|_inf here / at the built geometry]",
        s.scored.grad_ratio()
    );
    let mut rows = s.scored.terms.clone();
    rows.sort_by(|a, b| b.1.total_cmp(&a.1));
    let items: Vec<String> =
        rows.iter().filter(|(_, e)| e.abs() > 1.0e-9).map(|(n, e)| format!("{n} {e:.6}")).collect();
    println!("term energies     total {:.6} = {}", s.scored.energy, items.join(" + "));
    print_measures(r);
    if let Some(plan) = &s.case.assembly {
        for n in &plan.notices {
            println!("assembly          {n}");
        }
    }
    if bits {
        print_bits(s);
    }
    Ok(())
}

/// `score --bits`: every energy as its exact f64, and the gradient's bits hashed (FNV-1a over
/// each component's little-endian bytes), at the scored and at the built coordinates. The
/// gradients come from evaluating the scored model again, which returns the same energy.
fn print_bits(mut s: session::ScoredRun) {
    let fnv = |v: &[f64]| {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        for b in v.iter().flat_map(|x| x.to_bits().to_le_bytes()) {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
        h
    };
    let line = |name: &str, x: f64| println!("bits              {name} {:016x} {x:?}", x.to_bits());
    let sc = &s.scored;
    line("energy", sc.energy);
    line("energy_built", sc.energy_built);
    line("grad_inf", sc.grad_inf);
    line("grad_inf_built", sc.grad_inf_built);
    for (name, e) in &sc.terms {
        line(&format!("term {name}"), *e);
    }
    let g = s.case.model.energy_gradient_full(&s.pos, false, false).grad;
    let built = s.case.pos_built.clone();
    let g0 = s.case.model.energy_gradient_full(&built, false, false).grad;
    println!("bits              gradient {:016x} ({} components)", fnv(&g), g.len());
    println!("bits              gradient_built {:016x}", fnv(&g0));
}

#[allow(clippy::too_many_arguments)]
fn grad_check_cmd(
    design: &Path,
    coords: Option<&Path>,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    (perturb_nm, seed): (f64, u64),
    sample: usize,
    (h, rel_tol): (f64, f64),
    tsv: Option<&Path>,
) -> Result<()> {
    use rnatwine_core::solve::gradcheck;
    let files = design_files(design, config, roles)?;
    let flags = load_flags(config, set)?;
    let assembly = load_assembly(config)?;
    let at = coords.map(session::read_coords_nm).transpose()?;
    let g = session::gradient_check(
        &files,
        &flags,
        None,
        assembly.as_ref(),
        at.as_ref(),
        (perturb_nm, seed),
        sample,
        h,
        rel_tol,
    )?;
    println!("design            {}  ({} nt)", files.name, g.n_nt);
    println!(
        "coordinates       {}{}",
        coords.map_or_else(|| "the built geometry".to_string(), |c| c.display().to_string()),
        if perturb_nm > 0.0 {
            format!(", each displaced by a Gaussian of {perturb_nm} nm (seed {seed})")
        } else {
            String::new()
        }
    );
    println!(
        "probe             {} coordinate(s), central differences at h = {h:e} nm, reported above \
         {rel_tol:e} relative and the round-off floor; {:.2} s",
        g.probes.first().map_or(0, |p| p.n_probe),
        g.check_s
    );
    println!("energy            {:.6}", g.energy);
    println!();
    println!(
        "{:<16} {:>16} {:>11} {:>8} {:>7} {:>9}  {:<18} {:>14} {:>14}  class",
        "term",
        "energy",
        "|g|inf",
        "touched",
        "over",
        "worst rel",
        "worst at",
        "analytic",
        "difference"
    );
    let mut rows = Vec::new();
    for p in &g.probes {
        let at_s = p.worst.map_or_else(
            || "-".to_string(),
            |k| format!("nt {} {}", k / 3, ["x", "y", "z"][k % 3]),
        );
        let class = p.class.map_or("consistent", gradcheck::Disagreement::as_str);
        println!(
            "{:<16} {:>16.6} {:>11.3e} {:>8} {:>7} {:>9.2e}  {:<18} {:>14.6e} {:>14.6e}  {class}",
            p.term,
            p.energy,
            p.grad_inf,
            p.n_touched,
            p.n_over,
            p.worst_rel,
            at_s,
            p.worst_analytic,
            p.worst_numeric
        );
        if !p.sweep.is_empty() {
            let sw: Vec<String> =
                p.sweep.iter().map(|(hh, d)| format!("h {hh:.0e}: {d:.6e}")).collect();
            println!("{:<16} sweep {}", "", sw.join(", "));
        }
        rows.push(format!(
            "{}\t{}\t{:.9e}\t{:.6e}\t{}\t{}\t{}\t{:.6e}\t{}\t{:.9e}\t{:.9e}\t{:.3e}\t{}\t{}",
            files.name,
            p.term,
            p.energy,
            p.grad_inf,
            p.n_probe,
            p.n_touched,
            p.n_over,
            p.worst_rel,
            p.worst.map_or_else(String::new, |k| k.to_string()),
            p.worst_analytic,
            p.worst_numeric,
            p.noise,
            class,
            p.sweep.iter().map(|(hh, d)| format!("{hh:e}:{d:e}")).collect::<Vec<_>>().join(";")
        ));
    }
    if let Some(path) = tsv {
        let head =
            "design\tterm\tenergy\tgrad_inf\tprobed\ttouched\tover\tworst_rel\tworst_coord\t\
                    analytic\tdifference\tnoise\tclass\tsweep";
        std::fs::write(path, format!("{head}\n{}\n", rows.join("\n")))
            .with_context(|| format!("writing {}", path.display()))?;
        println!("written           {}", path.display());
    }
    Ok(())
}

fn compare_cmd(
    design: &Path,
    coords: &Path,
    reference: &Path,
    enclose: f64,
    csv: Option<&Path>,
) -> Result<()> {
    use rnatwine_run::experiment;
    let files = DesignFiles::discover(design)?;
    let pos = session::read_coords_nm(coords)?;
    let n = pos.len();
    let seq = experiment::design_sequence(&files, n);
    let strands = experiment::design_strands(&files, n);
    let t0 = std::time::Instant::now();
    let r = experiment::Reference::read(reference)?.for_design(&files);
    let model = experiment::Model { pos: &pos, seq: &seq, strands: &strands };
    let c = experiment::compare(&r, &model, enclose)?;
    println!("design            {}  ({n} nt, {} strand(s))", files.name, strands.len());
    println!("model             {}", coords.display());
    println!("reference         {}: {}", reference.display(), r.describe());
    for l in c.lines() {
        println!("  {l}");
    }
    println!("compared in       {:.1} s", t0.elapsed().as_secs_f64());
    if let Some(p) = csv {
        let mut out = String::from("nt,distance_ang\n");
        for (i, d) in c.per_nt_ang.iter().enumerate() {
            if d.is_finite() {
                out.push_str(&format!("{i},{d:.3}\n"));
            } else {
                out.push_str(&format!("{i},\n"));
            }
        }
        std::fs::write(p, out).with_context(|| format!("writing {}", p.display()))?;
        println!("written           {}", p.display());
    }
    Ok(())
}

fn map_coords_cmd(design: &Path, from: &Path, chains: &[String], out: &Path) -> Result<()> {
    let files = DesignFiles::discover(design)?;
    anyhow::ensure!(out != from && out != files.dat, "{} would overwrite an input", out.display());
    let (text, n) = rnatwine_run::source_numbering::map_configuration(&files.dat, from, chains)?;
    std::fs::write(out, text).with_context(|| format!("writing {}", out.display()))?;
    println!(
        "mapped            {n} nt of {} from {}{}",
        files.name,
        from.display(),
        if chains.is_empty() {
            String::new()
        } else {
            format!(", copies from chains {}", chains.join(", "))
        }
    );
    println!("written           {}", out.display());
    Ok(())
}

/// One relax's metrics on a line: energy, grad ratio, iterations, loops, clashes, time.
fn relax_line(s: &Solved) -> String {
    let r = &s.report;
    format!(
        "E {:.6}, grad ratio {:.2e}{}, {} iterations, KL {}/{}, {} hard clashes, {:.2} s",
        r.energy_final,
        r.grad_ratio,
        if r.converged {
            String::new()
        } else {
            format!(
                " ({}{})",
                r.termination.as_str(),
                grad_stop_fragment(r.termination.as_str(), r.grad_inf_pn)
            )
        },
        r.n_iter,
        r.kl_formed_n(),
        r.kl_total(),
        r.n_clashes_045,
        s.solve_s
    )
}

/// One `--edit` of `adjust`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EditStep {
    /// `NT:DELTA`, with `unpaired` for `NT:DELTAnt` (a bulge at a paired nucleotide).
    Length { delta: i64, unpaired: bool },
    /// `NT:slide+` (`grow_first`) or `NT:slide-`.
    Slide { grow_first: bool },
}

/// `NT:DELTA`, `NT:DELTAbp`, `NT:DELTAnt`, `NT:slide+` or `NT:slide-`.
fn parse_edit(e: &str) -> Result<(usize, EditStep)> {
    let (nt, d) = e.split_once(':').with_context(|| format!("--edit {e:?}: not NT:DELTA"))?;
    let nt: usize = nt.trim().parse().with_context(|| format!("--edit {e:?}: NT"))?;
    let d = d.trim();
    if let Some(way) = d.strip_prefix("slide") {
        return match way {
            "+" => Ok((nt, EditStep::Slide { grow_first: true })),
            "-" => Ok((nt, EditStep::Slide { grow_first: false })),
            _ => bail!("--edit {e:?}: a slide is NT:slide+ or NT:slide-"),
        };
    }
    let (d, unpaired) = match (d.strip_suffix("nt"), d.strip_suffix("bp")) {
        (Some(x), _) => (x, true),
        (None, Some(x)) => (x, false),
        (None, None) => (d, false),
    };
    let delta: i64 = d.trim().parse().with_context(|| format!("--edit {e:?}: DELTA"))?;
    Ok((nt, EditStep::Length { delta, unpaired }))
}

#[allow(clippy::too_many_arguments)]
fn adjust_cmd(
    design: &Path,
    edits: &[String],
    bases: Option<&str>,
    out: &Path,
    name: Option<&str>,
    engine: &str,
    python: Option<&Path>,
    relax: bool,
    quick: bool,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    pdb: Option<&Path>,
) -> Result<()> {
    use rnatwine_run::adjust;
    if pdb.is_some() && !relax {
        bail!("--pdb writes the last relaxed structure; give --relax too");
    }
    let files = design_files(design, config, roles)?;
    let engine = adjust::Engine::parse(engine)?;
    let here = files.dat.parent().map(|d| d.canonicalize().unwrap_or_else(|_| d.to_path_buf()));
    std::fs::create_dir_all(out).with_context(|| format!("creating {}", out.display()))?;
    if here.as_deref() == Some(out.canonicalize()?.as_path()) {
        bail!("--out is the design's own folder; the edited design must go elsewhere");
    }
    let steps: Vec<(usize, EditStep)> =
        edits.iter().map(|e| parse_edit(e)).collect::<Result<_>>()?;
    let mut flags = load_flags(config, set)?;
    flags.quick_start |= quick;
    if relax && load_assembly(config)?.is_some() {
        bail!(
            "{} sets up an assembly, and `adjust --relax` relaxes the tile alone; adjust an \
             assembly in the app's Adjust tab, or give a config without [assembly]",
            config.map_or_else(String::new, |p| p.display().to_string())
        );
    }
    let (found, tried) = adjust::find_pyfurnace(python);
    let name = name.unwrap_or(&files.name).to_string();
    let (mut w, n0) = match (engine, &found) {
        (adjust::Engine::Native, _) => adjust::Editor::open_native(&files, out, &name)?,
        (adjust::Engine::Pyfurnace, Some(f)) => {
            println!("{}", f.line());
            adjust::Editor::open_pyfurnace(&f.python, &files, out, &name)?
        }
        (adjust::Engine::Pyfurnace, None) => {
            let t: Vec<String> =
                tried.iter().map(|(p, why)| format!("  {}: {why}", p.display())).collect();
            bail!(
                "no Python with pyFuRNAce found; name one with --python or {}, or use \
                 --engine native. Tried:\n{}",
                adjust::PYTHON_ENV,
                t.join("\n")
            );
        }
    };
    println!("engine            {}", w.line());
    adjust::copy_roles(&files, out, &name)?;
    let mut work = DesignFiles::discover(&out.join(format!("{name}.dat")))?;
    work.roles.clone_from(&files.roles);
    // Every loop keeps the role in force now, whatever an edit does to its drawn halves.
    if let Ok(loops) = session::loop_roles(&files) {
        adjust::pin_roles(&work, &loops, None)?;
    }
    println!("design            {} ({n0} nt), working copy in {}", files.name, out.display());

    let mut current = None;
    if relax {
        let s = session::solve_blocking(&work, &flags, None, None, None)?
            .context("the first relax was cancelled")?;
        println!("relaxed           {}", relax_line(&s));
        current = Some(s);
    }
    for (k, &(nt, step)) in steps.iter().enumerate() {
        let e = match step {
            EditStep::Length { delta, unpaired } => w.edit_as(nt, delta, bases, unpaired)?,
            EditStep::Slide { grow_first } => w.slide(nt, grow_first)?,
        };
        let what = match step {
            EditStep::Length { delta, unpaired } => {
                format!("{nt}:{delta:+}{}", if unpaired { "nt" } else { "" })
            }
            EditStep::Slide { grow_first } => {
                format!("{nt}:slide{}", if grow_first { '+' } else { '-' })
            }
        };
        println!("edit {what:<12} {} ({} nt)", e.line(), e.n_nt);
        let Some(prev) = current.take() else { continue };
        let t0 = std::time::Instant::now();
        let (_, drawn) = rnatwine_run::loader::load_built_with_positions(&work, &flags, None)?;
        let start = adjust::carry_positions(&prev.pos, &e.map, &drawn)?;
        let carried_s = t0.elapsed().as_secs_f64();
        let s = session::solve_blocking(&work, &flags, None, Some(&start), None)?
            .with_context(|| format!("the relax after edit {} was cancelled", k + 1))?;
        println!(
            "  relaxed from the carried shape{} ({carried_s:.2} s to carry): {}",
            if s.state.quick_start { ", quick (approximate)" } else { "" },
            relax_line(&s)
        );
        current = Some(s);
    }
    let (n, note) = w.save(out, &name, found.as_ref().map(|f| f.python.as_path()))?;
    println!("written           {} ({n} nt), edits in {name}.edits.json", out.display());
    if let Some(note) = note {
        println!("                  {note}");
    }
    if let (Some(p), Some(s)) = (pdb, current.as_ref()) {
        let e = session::export_pdb(&work, &s.case, &s.pos, &s.flags, p)?;
        println!("PDB               {}  {}", p.display(), e.line());
    }
    if current.as_ref().is_some_and(|s| s.state.quick_start) {
        println!(
            "quick relax       approximate: it can settle where a relax from the drawing does not \
             go, most often after several pairs are added in one place. For the final model, \
             relax the written design: rnatwine relax {}",
            out.join(format!("{name}.dat")).display()
        );
    }
    Ok(())
}

/// Solve one design under two parameter sets and print the comparison.
///
/// Both arms use the same `DesignFiles` and reference; only the flags differ.
fn ab(
    design: &Path,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    reference: Option<&Path>,
    expect: Option<&str>,
) -> Result<()> {
    use rnatwine_run::history::{compare, Entry};
    use rnatwine_run::knobs;

    let files = design_files(design, config, roles)?;
    let refs = reference_pair(reference)?;
    let base = load_flags(config, &[])?;
    let changed = apply_overrides(base.clone(), set)?;

    if changed == base {
        bail!("--set produced no change; there is nothing to compare");
    }

    let solve_arm = |flags: &Flags| -> Result<Entry> {
        let s = session::solve_blocking(&files, flags, refs.as_ref(), None, None)?
            .context("canceled without an observer")?;
        Ok(Entry {
            id: 0,
            design: files.name.clone(),
            arm: knobs::arm_label(flags),
            adopted: knobs::is_adopted(flags),
            flags: flags.clone(),
            pos: s.pos.clone(),
            pos_built: s.case.pos_built.clone(),
            report: s.report.clone(),
            energy: s.energy,
            build_s: s.build_s,
            solve_s: s.solve_s,
        })
    };

    println!("design            {}", files.name);
    println!("A (baseline)      {}", knobs::arm_label(&base));
    println!("B (changed)       {}", knobs::arm_label(&changed));
    if let Some(e) = expect {
        println!("expected          {e}");
    }
    println!();

    let a = solve_arm(&base)?;
    let b = solve_arm(&changed)?;
    print!("{}", compare(&a, &b).text());

    if expect.is_some() {
        println!(
            "\nThe expectation above was recorded before the run and is NOT checked \
             automatically.\nRead the table against it: a knob that moves a metric the wrong \
             way is a finding."
        );
    }
    Ok(())
}

// ── export-pdb ───────────────────────────────────────────────────────────────

/// Apply [`rnatwine_run::source_numbering`] to `out` and say what it did.
fn print_source_numbering(
    out: &Path,
    dat: &Path,
    spec: Option<&AssemblySpec>,
    case: &rnatwine_core::model::RelaxationCase,
    now: &rnatwine_core::geom::Positions,
) -> Result<()> {
    // Each copy's own design: the run's, or the one its `[[assembly.copy]]` names.
    let copies = case.assembly.as_ref().map_or(1, |a| a.copies);
    let mut dats = vec![dat.to_path_buf(); copies];
    for (k, p) in spec.into_iter().flat_map(AssemblySpec::copy_design_paths) {
        dats[k] = DesignFiles::discover(p)?.dat;
    }
    let a = rnatwine_run::source_numbering::apply(out, &dats, &case.pos_built, now)?;
    if a == rnatwine_run::source_numbering::Applied::default() {
        return Ok(()); // imported from a configuration: nothing to restore
    }
    println!(
        "source numbering {} residues renumbered from the input; {} ligand(s), {} atoms, carried with their pockets",
        a.n_residues, a.n_ligands, a.n_ligand_atoms
    );
    if a.copies > 1 {
        println!(
            "                 {} copies, a chain per copy: copy 0 on the input's chain IDs, each later \
             copy on fresh ones",
            a.copies
        );
    }
    Ok(())
}

fn export_pdb(
    design: &Path,
    out: &Path,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    reference: Option<&Path>,
    geometry: Geometry,
    start: bool,
    stack_fit_csv: Option<&Path>,
    source_numbering: bool,
) -> Result<()> {
    // A run file short-circuits the solve: rebuild the case from the recorded
    // paths, assembly and loop roles, re-attach the recorded coordinates, export.
    if is_run_file(design) {
        let run = RunFile::load(design)?;
        let mut files = DesignFiles::discover(&run.dat)?;
        files.roles.clone_from(&run.roles);
        let case = rebuild_case(&files, &run.flags, run.reference.as_ref(), run.assembly.as_ref())?;
        if case.pos_built.len() != run.pos.len() {
            bail!(
                "the run file has {} vertices and the design now builds {} — the design \
                 files changed since the run was saved",
                run.pos.len(),
                case.pos_built.len()
            );
        }
        let pos = match geometry {
            Geometry::Built => &case.pos_built,
            Geometry::Relaxed => &run.pos,
        };
        // The exported REMARK records use the flags stored in the run file, not
        // any flags given on the command line.
        let e = session::export_pdb(&files, &case, pos, &run.flags, out)?;
        if source_numbering {
            print_source_numbering(out, &files.dat, run.assembly.as_ref(), &case, pos)?;
        }
        println!("{} ({:?}, from a saved run — not re-solved)", files.name, geometry);
        if let Some(a) = &case.assembly {
            println!("  assembly        {}, as the run built it", a.copies_line());
        }
        print_arm(&run.flags);
        println!("  {}", e.line());
        println!("  {}", e.placement_line());
        println!("  {}", e.kl_unit_line());
        println!("  {}", e.crossover_line());
        for n in e.crossover_notes.iter().take(40) {
            println!("    {n}");
        }
        println!("  {}", e.stack_line());
        print_steric(&e);
        dump_stack_fit(stack_fit_csv, &e)?;
        return Ok(());
    }

    let mut files = design_files(design, config, roles)?;
    let mut flags = load_flags(config, set)?;
    let refs = reference_pair(reference)?;
    let blocks = block_start(config, &mut files, &flags, refs.as_ref())?;
    let assembly = match &blocks {
        Some((b, _)) => {
            flags = b.flags.clone();
            Some(b.spec.clone())
        }
        None => load_assembly(config)?,
    };
    // An assembly of blocks starts where the blocks were placed.
    let block_pos = blocks.as_ref().map(|(b, _)| &b.start);
    print_arm(&flags);

    match geometry {
        Geometry::Built => {
            // `export_pdb` refuses a mismatched coordinate array, so built and
            // relaxed share one entry point safely.
            let (case, what) = if start {
                let case = rebuild_case_started(&files, &flags, refs.as_ref(), assembly.as_ref())?;
                let what = if block_pos.is_some() {
                    "the blocks placed by the join fit, where the relax begins; not relaxed"
                } else if case.assembly.as_ref().is_some_and(|a| a.start_nm.is_some()) {
                    "the assembly's start, where the relax begins; not relaxed"
                } else {
                    "built geometry, not relaxed: this build starts from it"
                };
                (case, what)
            } else {
                let case = rebuild_case(&files, &flags, refs.as_ref(), assembly.as_ref())?;
                (case, "built geometry, not relaxed")
            };
            let pos = match (start, block_pos) {
                (true, Some(b)) => b.clone(),
                (true, None) => case
                    .assembly
                    .as_ref()
                    .and_then(|a| a.start_nm.clone())
                    .unwrap_or_else(|| case.pos_built.clone()),
                (false, _) => case.pos_built.clone(),
            };
            let e = session::export_pdb(&files, &case, &pos, &flags, out)?;
            if source_numbering {
                print_source_numbering(out, &files.dat, assembly.as_ref(), &case, &pos)?;
            }
            println!("{} ({what})", files.name);
            print_provisional(&files, assembly.as_ref())?;
            // The build's notices describe its own placement, which blocks do not start from.
            if start && block_pos.is_none() {
                if let Some(a) = &case.assembly {
                    for n in &a.notices {
                        println!("  {n}");
                    }
                }
            }
            println!("  {}", e.line());
            println!("  {}", e.placement_line());
            println!("  {}", e.kl_unit_line());
            println!("  {}", e.crossover_line());
            for n in e.crossover_notes.iter().take(40) {
                println!("    {n}");
            }
            println!("  {}", e.stack_line());
            print_steric(&e);
            dump_stack_fit(stack_fit_csv, &e)?;
        }
        Geometry::Relaxed => {
            let solved = session::solve_with_progress_from(
                &files,
                &flags,
                refs.as_ref(),
                assembly.as_ref(),
                block_pos,
                PROGRESS_EVERY_S,
            )?;
            print_report(
                &files.name,
                &solved.report,
                &solved.case.strands,
                solved.build_s,
                solved.solve_s,
            );
            print_ramp(solved.ramp.as_ref());
            print_assembly_extras(&solved.state);
            print_lattice_score(&solved);
            print_loop_roles(&solved.loops);
            print_junction_states(&solved);
            let e = session::export_pdb(&files, &solved.case, &solved.pos, &solved.flags, out)?;
            if source_numbering {
                print_source_numbering(
                    out,
                    &files.dat,
                    assembly.as_ref(),
                    &solved.case,
                    &solved.pos,
                )?;
            }
            println!("\nPDB export ({})", out.display());
            println!("  {}", e.line());
            println!("  {}", e.placement_line());
            println!("  {}", e.kl_unit_line());
            println!("  {}", e.crossover_line());
            for n in e.crossover_notes.iter().take(40) {
                println!("    {n}");
            }
            println!("  {}", e.stack_line());
            print_steric(&e);
            dump_stack_fit(stack_fit_csv, &e)?;
        }
    }
    Ok(())
}

/// A relaxed lattice's interior score; nothing for any other run.
fn print_lattice_score(solved: &session::Solved) {
    match solved.lattice_score() {
        Some(Ok(sc)) => {
            for line in sc.lines() {
                println!("{line}");
            }
        }
        Some(Err(e)) => println!("lattice score     not computed: {e}"),
        None => {}
    }
}

/// The per-term energy itemisation at the relaxed geometry.
///
/// The model's own itemisation, which reproduces the reported total exactly, so a term
/// that grew when a deformation mode was removed can be named rather than inferred.
fn print_terms(solved: &session::Solved) {
    let mut model = solved.case.model.clone();
    let out = model.energy_gradient_full(&solved.pos, false, true);
    let Some(mut rows) = out.terms.clone() else { return };
    rows.sort_by(|a, b| b.1.total_cmp(&a.1));
    let items: Vec<String> =
        rows.iter().filter(|(_, e)| e.abs() > 1.0e-9).map(|(n, e)| format!("{n} {e:.6}")).collect();
    println!("term energies     total {:.6} = {}", out.energy, items.join(" + "));
}

/// The steric criteria, and the closest pairs behind them.
///
/// Printed on every export path: a contact count without the pairs that produced it
/// cannot be acted on, and the worst few name the nucleotides to look at.
fn print_steric(e: &session::ExportSummary) {
    for l in e.akl_lines() {
        println!("  {l}");
    }
    for l in e.steric_lines() {
        println!("  {l}");
    }
    for c in e.steric.pairs.iter().take(10) {
        println!(
            "    res {}-{} {}-{} {:.2} A [{}|{}]",
            c.i + 1,
            c.j + 1,
            c.name_i,
            c.name_j,
            c.d_ang,
            c.roles.0.as_str(),
            c.roles.1.as_str()
        );
    }
}

/// Write the helical-stack fit table, when a path was asked for.
fn dump_stack_fit(path: Option<&Path>, e: &session::ExportSummary) -> Result<()> {
    let Some(p) = path else { return Ok(()) };
    std::fs::write(p, e.stack_fit_csv())
        .with_context(|| format!("writing the stack fit table {}", p.display()))?;
    println!("  stack fit table   {}", p.display());
    Ok(())
}

fn is_run_file(p: &Path) -> bool {
    p.extension().is_some_and(|e| e == "rtrun")
}

fn rebuild_case(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
) -> Result<rnatwine_core::model::RelaxationCase> {
    // The build options every solve uses: a rebuild under any others would describe a
    // different case from the one the run solved.
    let opts = session::build_options(files, flags, reference, assembly)?;
    match assembly {
        None => {
            rnatwine_core::model::build::build_case(&files.dat, &files.forces, &files.txt, &opts)
        }
        Some(spec) => {
            let inputs = rnatwine_core::model::build::CaseInputs::read(
                &files.dat,
                &files.forces,
                &files.txt,
            )?;
            // The placement is part of the build: the drawn tile, or a lattice's staged template.
            let staged = session::staged_template(files, flags, reference, spec)?;
            let copy_inputs = session::read_copy_designs(spec)?;
            let mut popts = session::placement_options(flags);
            popts.lattice_template = staged.as_ref().map(|b| &b.pos);
            popts.copy_designs = &copy_inputs;
            rnatwine_core::model::build::build_case_assembled(&inputs, spec, &opts, popts)
        }
    }
    .with_context(|| format!("build_case({})", files.name))
}

/// [`rebuild_case`] as the relax's first solve builds it: its flags, the final crossover stage
/// off. The assembly's start is then the one a relax begins from (a facing dimer at its
/// unsearched offset; a ring on its belt).
fn rebuild_case_started(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
) -> Result<rnatwine_core::model::RelaxationCase> {
    let first = Flags { xo_stage: false, ..flags.clone() };
    rebuild_case(files, &first, reference, assembly)
}

// ── report ───────────────────────────────────────────────────────────────────

fn report_from_run(run: &Path) -> Result<()> {
    let r = RunFile::load(run)?;
    let s = &r.summary;
    println!("design            {}  ({} nt)", r.design, s.n_nt);
    println!("saved from        {}", r.dat.display());
    if let Some(a) = &r.assembly {
        println!("assembly          {} copies, {} join(s)", a.copies, a.joins.len());
    }
    println!();
    println!("energy            {:.6}", s.energy);
    println!(
        "termination       {}{}{}",
        s.termination_label(),
        grad_stop_fragment(&s.termination, s.grad_inf_pn),
        termination_caveat(&s.termination, s.stalled)
    );
    println!("iterations        {}", s.n_iter);
    if s.grad_inf_pn.is_finite() {
        println!("gradient          |g|_inf {:.2e} pN", s.grad_inf_pn);
    }
    if s.grad_ratio.is_finite() {
        println!("grad ratio        {:.2e}", s.grad_ratio);
    }
    println!("RMSD from built   {:.6} nm", s.rmsd_nm);
    println!(
        "hard clashes      {} (< {:.2} nm)",
        s.n_clashes_045,
        rnatwine_core::analysis::report::CLASH_HARD_NM
    );
    println!(
        "close contacts    {} ({:.2}-0.60 nm)",
        s.n_contacts_soft,
        rnatwine_core::analysis::report::CLASH_HARD_NM
    );
    if let Some(b) = &s.barriers {
        println!("conditioning barrier: {}", rnatwine_run::runfile::BarrierRow::line(b));
    }
    match s.winding_defects {
        Some(w) => println!("stacks disturbed  {}/{}, winding defects {w}", s.stacks.0, s.stacks.1),
        None => println!("stacks disturbed  {}/{}", s.stacks.0, s.stacks.1),
    }
    println!("solve time        {:.2} s", s.solve_s);
    if !s.ramp.is_empty() {
        println!(
            "cage ramp         {} stage(s), {} iteration(s) before the final relax",
            s.ramp.len(),
            s.ramp.iter().map(|st| st.n_iter).sum::<usize>()
        );
        for st in &s.ramp {
            println!(
                "  scale {:<6} {:>6} iteration(s)  E {:>14.3}  {}",
                st.scale, st.n_iter, st.energy, st.termination
            );
        }
    }
    println!();
    println!(
        "KL formed         {}/{}   [a 5-degree TWIST-REGISTER test, not a distance test]",
        s.kl_formed.0, s.kl_formed.1
    );
    for k in &s.kl_detail {
        println!(
            "  {:<8} gap {:>7.3} A   twist error {:>8.3} deg   {}   ({})",
            k.key,
            k.gap_ang,
            k.twist_error_deg,
            if k.formed { "formed " } else { "NOT reg" },
            if k.was_closed { "pre-closed" } else { "traveled" }
        );
    }
    Ok(())
}

/// The stiffness ramp: what it measured per loop, whether it ran, and each stage's
/// iterations and energy. The stage energies are under a scaled cage and are not
/// comparable to the final energy above.
fn print_ramp(ramp: Option<&rnatwine_core::solve::cageramp::RampReport>) {
    let Some(r) = ramp else { return };
    if r.per_loop.is_empty() {
        println!("cage ramp         not applicable: no motif cage to measure");
        return;
    }
    let worst = r.per_loop.values().copied().fold(0.0_f64, f64::max);
    if r.ran() {
        println!(
            "cage ramp         {} stage(s), {} iteration(s) before the final relax; triggered \
             by {} loop(s) built > {} nm from a cage rest ({})",
            r.stages.len(),
            r.n_iter(),
            r.triggered.len(),
            r.trigger_nm,
            r.triggered.join(", ")
        );
        for line in r.stage_lines() {
            println!("  {line}");
        }
    } else {
        println!(
            "cage ramp         skipped: every caged loop is built within {} nm of its cage \
             rests (worst {worst:.3} nm)",
            r.trigger_nm
        );
    }
}

/// How closely the RELAXED structure reproduces each caged motif's declared geometry.
///
/// The build-time Kabsch residual beside each cage says how far the export DREW the motif
/// from its own declared geometry; this says whether the solve ended up holding it. A
/// cage that is laid and then overruled by the rest of the model reports the same
/// build-time numbers as one that holds, so the two are separate lines.
fn print_motif_reproduction(
    rep: &rnatwine_core::model::motif_lock::MotifLockReport,
    pos: &rnatwine_core::geom::Positions,
) {
    for m in &rep.locked {
        let r = m.reproduction(pos);
        println!(
            "  reproduction    {:<16} declared pair widths held to {:.3} nm worst case; \
             whole-motif Kabsch residual against the declared geometry {:.3} nm",
            m.label, r.max_pair_err_nm, r.kabsch_rmsd_nm
        );
    }
}

/// What `motif_lock` read from the design export and caged: nothing when the design has no
/// export and no notice, else every cell, including when there was nothing to lock.
fn print_motif_lock(rep: &rnatwine_core::model::motif_lock::MotifLockReport) {
    use rnatwine_core::model::motif_lock as ml;
    if rep.version.is_empty() && rep.notices.is_empty() {
        return;
    }
    if rep.version.is_empty() {
        for n in &rep.notices {
            println!("motif lock        {n}");
        }
        return;
    }
    let declared = &rep.locked;
    println!(
        "motif lock        export v{}, {} declared cell(s), {} candidate(s) \
         (autopairing off); {} caged over {} nucleotide(s), {} new edge(s)",
        rep.version,
        rep.n_declared,
        rep.n_candidates,
        declared.len(),
        declared.iter().map(|m| m.n_sites).sum::<usize>(),
        declared.iter().map(|m| m.n_cage_edges + m.n_pair_edges).sum::<usize>()
    );
    for m in declared {
        println!(
            "  {:<16} {:>4} nt, {:>3} declared pair(s), {:>5} cage + {:>3} pair edge(s), \
             {:>4} model edge(s) re-rested; rests {:.3}-{:.3} nm; Kabsch residual of the \
             drawing against its own motif {:.3} nm",
            m.label,
            m.n_sites,
            m.n_pairs,
            m.n_cage_edges,
            m.n_pair_edges,
            m.n_rested,
            m.rest_span_nm.0,
            m.rest_span_nm.1,
            m.kabsch_rmsd_nm
        );
    }
    if !rep.skipped_no_pairs.is_empty() {
        let n: usize = rep.skipped_no_pairs.iter().map(|&(_, n)| n).sum();
        println!(
            "  SKIPPED {} candidate(s) over {n} nucleotide(s) declaring no pairing of their own: \
             nothing the A-form ideals do not already cover [motif_lock_unpaired widens this]",
            rep.skipped_no_pairs.len()
        );
    }
    if let Some((n, med, lo, hi, inside)) = rep.pair_width_summary() {
        println!(
            "  declared pair widths in the export's own geometry: n {n}, median {med:.3} nm, \
             range {lo:.3}-{hi:.3} nm, {inside} inside the A-form rung band {:.4} +- {:.3} nm \
             [the flag's justification: a pair outside that band is not held by an A-form ideal]",
            rnatwine_core::units::KL_TARGET_NM,
            ml::AFORM_RUNG_BAND_NM
        );
    }
    if rep.n_measured > 0 {
        println!(
            "  imported locks  {} cell(s) with measured geometry, caged as read (the drawn-motif check does not apply)",
            rep.n_measured
        );
    }
    if !rep.verdicts.is_empty() {
        println!(
            "  geometry check  {} candidate(s) measured against the model's own ideal duplex, \
             {} refused [motif_lock_validate]",
            rep.verdicts.len(),
            rep.refused_unphysical.len()
        );
        for v in &rep.verdicts {
            let steps = v.steps.map_or_else(
                || "no covalent step".to_string(),
                |(n, med, lo, hi)| format!("{n} step(s) {med:.4} median, {lo:.4}-{hi:.4} nm"),
            );
            let pw = v.pairs_nm.map_or_else(
                || "no declared pair".to_string(),
                |(lo, hi)| format!("{} pair(s) {lo:.4}-{hi:.4} nm", v.n_pairs),
            );
            println!(
                "    {:<14} {:>4} nt; {steps}; {pw}; closest non-neighbor {:.4} nm",
                v.label, v.n_sites, v.closest_non_neighbour_nm
            );
            println!("    {:<14} {}", "", v.line());
        }
    }
    for (label, n, frac) in &rep.skipped_span {
        println!(
            "  SKIPPED {label}: {n} nucleotide(s), {:.4} of the design, over the \
             {:.4} bound — a collapsed matrix would pin the whole structure to the drawing",
            frac,
            ml::MOTIF_LOCK_MAX_SPAN_FRACTION
        );
    }
    for (label, n) in &rep.skipped_overlap {
        println!(
            "  SKIPPED {label}: {n} nucleotide(s) already governed by a deposit-derived cage, \
             which outranks a layout export"
        );
    }
    for (label, n) in &rep.skipped_no_coords {
        println!("  SKIPPED {label}: the export declares no usable coordinates ({n} site(s))");
    }
    for n in &rep.notices {
        println!("  {n}");
    }
}

/// The duplex rest continuation: how far each retargeted rest had to travel and what
/// each stage of the walk cost. Independent of the cage ramp — a design with no caged
/// loop still walks its rests — so `with_cage` says whether a cage shared the stages.
fn print_rest_continuation(rest: Option<&rnatwine_core::solve::cageramp::RestReport>) {
    let Some(r) = rest else { return };
    println!(
        "rest continuation {} stage(s), {} iteration(s) before the final relax; {} edge(s), \
         largest move {:.3} nm; {}",
        r.stages.len(),
        r.n_iter(),
        r.n_edges,
        r.max_move_nm,
        if r.with_cage {
            "stages shared with the cage ramp"
        } else {
            "no motif cage: its own stages"
        }
    );
    for line in r.stage_lines() {
        println!("  {line}");
    }
}

fn termination_caveat(t: &str, stalled: bool) -> String {
    match t {
        // A `converged` qualified as stalled: only in a file written before the gradient stop.
        "converged" if stalled => {
            format!("   [STALLED — {}]", rnatwine_core::model::Termination::STALL_CAVEAT)
        }
        "converged" => String::new(),
        "iteration_cap" => {
            "   [CAPPED — this is NOT converged; the run hit its iteration limit]".to_string()
        }
        "settled" => format!("   [{}]", rnatwine_core::model::Termination::settle_note()),
        "stalled" => format!(
            "   [STALLED — this is NOT converged; {}]",
            rnatwine_core::model::Termination::STALL_CAVEAT
        ),
        "abnormal" => "   [ABNORMAL — suspect whatever the energy says]".to_string(),
        "converged_newton" => {
            "   [converged — the Newton decrement under the exact Hessian is at most 0.1 kT]"
                .to_string()
        }
        _ => "   [unrecognized label]".to_string(),
    }
}

/// The final gradient beside a label that is not `converged`: what the label was decided by.
/// Empty for `converged`, and for a file written before the field.
fn grad_stop_fragment(t: &str, grad_inf_pn: f64) -> String {
    if t == "converged" || !grad_inf_pn.is_finite() {
        String::new()
    } else {
        format!(
            " at |g|inf {grad_inf_pn:.2e} pN (stop {:.0e})",
            rnatwine_core::solve::lbfgs::GRAD_STOP_PN
        )
    }
}

fn print_axis_bend_relaxed(
    case: &rnatwine_core::model::build::RelaxationCase,
    pos: &rnatwine_core::geom::Positions,
) {
    let Some(t) = case.model.terms.axis_bend.as_ref() else { return };
    let (tap, off, mc, mcomb) = t.conditioning(pos);
    println!(
        "  after relax     {tap} of {} window(s) tapered and {off} fully off; smallest axis \
         estimate {mc:.3e}, smallest comb norm {mcomb:.3}",
        t.len()
    );
}

fn print_motif_extras(case: &rnatwine_core::model::RelaxationCase, r: &RelaxationReport) {
    let Some(m) = &case.kl_motif else { return };
    println!();
    println!(
        "KL template       {}   [{} loop pair(s) caged per restrained loop]",
        case.template_source.as_ref().map_or_else(|| "?".to_string(), |t| t.describe()),
        case.template.len()
    );
    println!(
        "KL reference      {}: gap target {:.3} A, twist profile {}",
        r.kl_reference_source,
        r.kl_gap_target_ang,
        m.twist_profile_deg.iter().map(|t| format!("{t:.1}")).collect::<Vec<_>>().join("/")
    );
    // Every loop the default entry does not score, once per distinct reference in use. A bKL
    // whose hairpin is the reverse half reads the same motif from its other end, and a duplex
    // join's reference is that of its own length.
    let mut seen: Vec<&rnatwine_core::model::kl_motif::MotifRefs> = Vec::new();
    for b in m.loops.values() {
        let alike = |x: &&rnatwine_core::model::kl_motif::MotifRefs| {
            x.source == b.source
                && x.hairpin == b.hairpin
                && x.twist_profile_deg.len() == b.twist_profile_deg.len()
        };
        if !seen.iter().any(alike) {
            seen.push(b);
        }
    }
    for b in seen {
        // The hairpin clause is the branched motif's orientation; an unbranched entry has
        // no such half and says nothing rather than saying "neither".
        let half = match b.hairpin {
            Some(rnatwine_core::model::build::Strand::J) => ", hairpin on the reverse half",
            Some(_) => ", hairpin on the forward half",
            None => "",
        };
        println!(
            "motif reference   {} ({} loop(s) of {} bp{half}): gap target {:.3} A, \
             twist profile {}",
            b.source,
            m.loops
                .values()
                .filter(|x| {
                    x.source == b.source
                        && x.hairpin == b.hairpin
                        && x.twist_profile_deg.len() == b.twist_profile_deg.len()
                })
                .count(),
            b.twist_profile_deg.len(),
            b.rung_nm * 10.0,
            b.twist_profile_deg.iter().map(|t| format!("{t:.1}")).collect::<Vec<_>>().join("/")
        );
    }
    for w in &m.welds {
        match (&w.skipped, w.motif) {
            (Some(why), _) => println!("  weld {:<8} NOT caged: {why}", w.key),
            (None, "bKL") => println!(
                "  weld {:<8} bKL: stem B {} pair(s), helix C3 {} pair(s), branch C5 {} pair(s) \
                 at K_BKL_BRANCH, {} edge(s) appended",
                w.key, w.n_stem_pairs_i, w.n_stem_pairs_j, w.n_branch_pairs, w.n_edges
            ),
            (None, _) => println!(
                "  weld {:<8} stem I {} pair(s), stem J {} pair(s), {} edge(s) appended",
                w.key, w.n_stem_pairs_i, w.n_stem_pairs_j, w.n_edges
            ),
        }
    }
}

/// Which loops the closing cage reached. Under the motif that is every loop, closed at
/// build included; a loop left uncaged is scored by the formed test all the same, so the
/// line says why it was left.
/// A supplied start at a minimum of the final model: the stages skipped, its gradient and the
/// threshold.
fn print_start_at_minimum(solved: &session::Solved) {
    let Some(m) = &solved.start_at_minimum else { return };
    println!(
        "schedule          the start is at a minimum of the final model (|g|inf {:.3e} pN <= \
         the gradient stop {:.1e} pN, every cage whole), so the final relax alone ran from it; \
         skipped: {}",
        m.grad_inf_pn,
        m.stop_pn,
        m.skipped.join(", ")
    );
}

/// The loops the run's first solve held to rungs, and the final solve that carried them whole.
fn print_kl_close(solved: &session::Solved) {
    let Some(k) = &solved.kl_close else { return };
    for (i, line) in k.lines().iter().enumerate() {
        println!("{}{line}", if i == 0 { "kl close order    " } else { "                  " });
    }
}

fn print_phase_schedule(solved: &session::Solved) {
    if solved.phase_scheduled.is_empty() {
        return;
    }
    let keys: Vec<String> =
        solved.phase_scheduled.iter().map(|(k, n)| format!("{k} ({n} held off)")).collect();
    println!(
        "phase gate        {} loop(s) unmet where the build starts were held to rungs in the first \
         solve, so their halves could turn into register: {}",
        solved.phase_scheduled.len(),
        keys.join(", ")
    );
    match (&solved.gate_first, &solved.first_stage) {
        (Some(f), _) => println!(
            "final solve       relaxed again from that solve's result (E {:.6}, {}, {} iteration(s), \
             {:.2} s) with every cage whole; the energy above is the final solve's",
            f.energy, f.termination, f.iterations, f.solve_s
        ),
        (None, Some(_)) => println!(
            "                  the final crossover stage below carries every cage whole"
        ),
        (None, None) => {}
    }
}

fn print_cage_coverage(case: &rnatwine_core::model::RelaxationCase) {
    let c = &case.cage;
    println!();
    println!(
        "KL cage           {} of {} loop(s) caged, {} of them closed at build{}",
        c.n_caged(),
        case.kissing_loops.len(),
        c.closed_at_build.len(),
        if c.closed_at_build.is_empty() {
            String::new()
        } else {
            format!(" ({})", c.closed_at_build.join(", "))
        }
    );
    for (key, why) in &c.uncaged {
        println!("  {key:<8} NOT caged: {why}");
    }
    if !case.phase_free_loops.is_empty() {
        let keys: Vec<String> =
            case.phase_free_loops.iter().map(|(k, n)| format!("{k} ({n} held off)")).collect();
        println!(
            "  phase gate      {} loop(s) caged by rungs only, unmet where the build starts, so they \
             can turn into register: {}",
            case.phase_free_loops.len(),
            keys.join(", ")
        );
    }
    // One authority per member: what the motif took over from the built-rest braces.
    if !c.governed.is_empty() {
        let dropped: Vec<String> =
            c.legacy_dropped.iter().map(|(fam, n)| format!("{fam} {n}")).collect();
        println!(
            "  motif governs   {} nt; {} covalent step(s) kept their built edge; {} built-rest \
             brace edge(s) dropped{}",
            c.governed.len(),
            c.n_covalent_skipped,
            c.n_legacy_dropped(),
            if dropped.is_empty() { String::new() } else { format!(" ({})", dropped.join(", ")) }
        );
    }
    // The flank cage: which flanks the motif reached, and which covalent steps it rested.
    if let Some(refs) = &case.kl_motif {
        if !refs.flanks.is_empty() {
            let n_loops = refs.flanks.iter().filter(|f| f.n_flank_sites > 0).count();
            let long: Vec<String> = refs
                .flanks
                .iter()
                .flat_map(|f| f.covalent_rested.iter())
                .filter(|(_, _, r)| *r > 0.65)
                .map(|(u, v, r)| format!("{u}-{v} {r:.3}"))
                .collect();
            println!(
                "  flank cage      {} flank nt on {} of {} loop(s); {} covalent step(s) and {} \
                 bend triple(s) rested on the motif ({} step(s) longer than 0.65 nm{})",
                c.n_flank_sites,
                n_loops,
                refs.flanks.len(),
                c.n_covalent_rested,
                c.n_bends_rested,
                long.len(),
                if long.is_empty() { String::new() } else { format!(": {}", long.join(", ")) }
            );
            for f in refs.flanks.iter().filter(|f| f.n_flank_sites == 0) {
                println!(
                    "  {:<8} no flank caged ({} motif): {}",
                    f.key,
                    f.motif,
                    f.skipped.as_deref().unwrap_or("flanks outside the motif's context")
                );
            }
        }
    }
    // The branched population, only when there is one to speak of: a design with no
    // bKL prints the line above and nothing else.
    if !c.bkl_motif.is_empty() || !c.bkl_fallback.is_empty() {
        println!(
            "bKL cage          {} loop(s) on the bKL motif ({}), {} on the KL motif",
            c.bkl_motif.len(),
            c.bkl_motif.join(", "),
            c.n_kl_motif()
        );
    }
    for (key, why) in &c.bkl_fallback {
        println!("  {key:<8} classified as a bKL but LEFT ON THE KL MOTIF: {why}");
    }
    if let Some(note) = &c.bkl_note {
        println!("  bKL classification did not run: {note}");
    }
    // Four-pair loops whose family the context or a declaration chose, grouped by the choice.
    let mut by: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for (key, how) in &c.four_pair {
        by.entry(how.as_str()).or_default().push(key.as_str());
    }
    for (how, keys) in &by {
        println!("four-pair loops   {how} ({}): {}", keys.len(), keys.join(", "));
    }
    if !c.aform.is_empty() {
        println!("A-form loops      declared ({}): {}", c.aform.len(), c.aform.join(", "));
    }
}

/// `kl_formed_rest` derives weld rests from an iteratively relaxed formed
/// pose; if that pose does not converge, treat the run's KL numbers as
/// suspect.
fn print_assembly_extras(st: &rnatwine_core::pipeline::AssemblyState) {
    // First in the pipeline, so first here. Every stage, with its pose: a multi-stage
    // pre-solve that reported only its final energy would hide which stage moved the
    // structure and which only relaxed it.
    if st.quick_start {
        println!(
            "quick start       from a supplied shape: the start-up stages were skipped \
             (quick_start) and the final relax ran on the assembled model"
        );
    }
    if let Some(s) = &st.symmetry {
        println!(
            "symmetry          solved as a C{} ring: copy k + 1 is copy k turned {:.1} deg about \
             ({:.4}, {:.4}, {:.4}) through ({:.3}, {:.3}, {:.3}) nm; the start moved {:.3} nm rms \
             onto it; gradient asymmetry {:.1e} there [0 when the copies are modelled alike; a \
             symmetric solve cannot reach an asymmetric minimum]",
            s.copies,
            s.turn_deg,
            s.axis[0],
            s.axis[1],
            s.axis[2],
            s.origin[0],
            s.origin[1],
            s.origin[2],
            s.start_offset_nm,
            s.gradient_asymmetry
        );
        if let Some((j, d)) = s.presolve_copy {
            println!(
                "                  the reduced pre-solves moved the copies apart ({d:.3} nm rms from \
                 the ring); continued from copy {j}'s own ring, the lowest in energy"
            );
        }
        if let Some((e, t)) = st.ring_closed {
            println!(
                "                  {e} stretch edge(s) and {t} bending triple(s) added so every copy \
                 carries every restraint any copy carries"
            );
        }
        if !s.alike() {
            println!(
                "                  [COPIES NOT MODELLED ALIKE — the symmetric result is a constrained \
                 minimum, not a minimum of the unconstrained assembly{}]",
                s.cause.as_ref().map_or(String::new(), |c| format!(": {c}"))
            );
        }
    } else if let Some(why) = &st.symmetry_declined {
        println!("symmetry          not solved as a ring ({why}); every copy solved on its own");
    }
    // The per-stage pose is what says whether the drive moved the structure or only relaxed
    // it, and a REJECTED handoff means the fold started from the built geometry whatever the
    // flag says.
    if let Some(s) = &st.dom_bend {
        for (k, l) in s.lines().iter().enumerate() {
            println!("{}{l}", if k == 0 { "domain bend       " } else { "  " });
        }
    }
    if !st.axis_bend_ramp.is_empty() {
        println!(
            "axis bend ramp    {} stage(s) before the final relax, {} iteration(s) total; the \
             final relax runs at full stiffness and is the one reported",
            st.axis_bend_ramp.len(),
            st.axis_bend_ramp.iter().map(|s| s.n_iter).sum::<usize>()
        );
        for stage in &st.axis_bend_ramp {
            println!("  {}", stage.line());
        }
    }
    if !st.axis_bend_phase_in.is_empty() {
        println!(
            "axis bend onset   progressive stiffening phased in at full stiffness over {} stage(s), \
             {} iteration(s); the final relax runs at the target onset",
            st.axis_bend_phase_in.len(),
            st.axis_bend_phase_in.iter().map(|s| s.n_iter).sum::<usize>()
        );
        for s in &st.axis_bend_phase_in {
            println!(
                "  onset x{:<6} {:>5} iteration(s)  E {:>16.3}  {}",
                s.scale,
                s.n_iter,
                s.energy,
                s.termination.as_str()
            );
        }
    }
    if st.n_xo_bend > 0 {
        println!(
            "crossover bend    {} record(s): each helix at a crossover bent {:.1} deg toward its \
             partner at rest (negative: away)",
            st.n_xo_bend,
            rnatwine_core::solve::xobend::XO_BEND_REST_DEG
        );
    }
    if st.n_nick_soft_design + st.n_nick_soft_joint > 0 {
        println!(
            "nick bend   {} seam bend triple(s) softened at a design's own seams, {} at joins \
             (of {} seam bend triples)",
            st.n_nick_soft_design, st.n_nick_soft_joint, st.n_seam_stack_bends
        );
    }
    if !st.natural.is_empty() {
        println!(
            "natural junctions {} multi-way loop(s) of 3+ stems with unpaired nucleotides and {} \
             junction(s) an import's lock holds: {} crossover junction(s) out of the crossover \
             angle, propeller and curl, {} crossover-bend record(s) out of the final stage \
             (perfect junctions, every origami crossover, stay crossovers)",
            st.natural.loops.len(),
            st.natural.held.len(),
            st.natural.crossovers.len(),
            st.n_xo_bend_natural
        );
    }
    if let Some(s) = &st.rise_summary {
        println!("helix rise        {s}");
    }
    if let Some(s) = &st.twist_complement {
        println!("twist complement  {s}");
    }
    if st.n_axis_bend > 0 {
        use rnatwine_core::solve::axisbend as abm;
        use rnatwine_core::solve::curvature as cvm2;
        println!(
            "axis bend         {} window(s) restrained at the per_step reduction, k {:.1} \
             pN*nm/rad^2 (Lp added {} nm); largest BUILT rest {:.3} deg/step",
            st.n_axis_bend,
            abm::K_AXIS_BEND,
            abm::AXIS_BEND_LP_NM,
            st.axis_bend_max_rest_deg
        );
        println!(
            "  register cuts   {} stack(s) cut where a seam-merged run's BUILT reading \
             exceeds {:.2} deg/step, so no window spans a junction the merge stitched \
             together",
            st.n_register_cuts,
            abm::AXIS_BEND_BUILT_MAX_DEG
        );
        let (tap, off, mc, mcomb) = st.axis_bend_cond_built;
        println!(
            "  conditioning    smallest axis estimate {mc:.3e} of the A-form cross product \
             (taper band {:.3e} to {:.3e}), smallest comb norm {mcomb:.3}; {tap} window(s) \
             tapered and {off} fully off at BUILT geometry",
            cvm2::AXIS_COND_LO,
            cvm2::AXIS_COND_HI
        );
        if !st.axis_bend_dropped.is_empty() {
            let worst = st.axis_bend_dropped.iter().map(|&(_, d)| d).fold(f64::NAN, |a: f64, d| {
                if d.is_nan() {
                    a
                } else {
                    a.max(d)
                }
            });
            let n_deg = st.axis_bend_dropped.iter().filter(|(_, d)| d.is_nan()).count();
            println!(
                "  dropped         {} window(s) whose BUILT reading is not a duplex bend \
                 (over {:.2} deg/step, worst {:.1}; {} degenerate). These stacks are NOT held \
                 by the term",
                st.axis_bend_dropped.len(),
                abm::AXIS_BEND_BUILT_MAX_DEG,
                worst,
                n_deg
            );
        }
    }
    if st.seam_stacked {
        println!(
            "coaxial seams     {} merged into stack steps ({} diagonal edge(s), {} bend triple(s); \
             {} diagonal(s) already present; {} seam(s) also hold a junction strut; {} left to \
             kl_coax; {} would also have been seam-braced)",
            st.n_seam_stack,
            st.n_seam_stack_edges,
            st.n_seam_stack_bends,
            st.n_seam_stack_dup,
            st.n_seam_stack_junction,
            st.n_seam_stack_klcoax,
            st.n_seam_stack_brace
        );
    }
    if st.n_seam_stack_joint > 0 {
        println!(
            "joint seams       {} seam(s) across the nicks of duplex joins between copies, stacked \
             as the design's own (diagonals and bend triples counted above); every stack record \
             across a joint rests where the joint is seated",
            st.n_seam_stack_joint
        );
    }
    if !st.clasp_isomer_turns.is_empty() {
        println!(
            "clasp isomers     {} hairpin(s) turned 180 deg about their stems for the other isomer: {}",
            st.clasp_isomer_turns.len(),
            st.clasp_isomer_turns
                .iter()
                .map(|t| format!("loop {} stack {} nt {}..={}", t.key, t.stack, t.first, t.last))
                .collect::<Vec<_>>()
                .join("; ")
        );
    }
    if let Some(p) = &st.curl_polish {
        println!(
            "curl polish       stalled final relax continued with curl's exact gradient: E {:.3} -> \
             {:.3}, grad ratio {:.2e} -> {:.2e}, {} iteration(s), sites moved {:.3} nm rms, {}",
            p.energy_before,
            p.energy_after,
            p.grad_ratio_before,
            p.grad_ratio_after,
            p.n_iter,
            p.rms_move_nm,
            if p.kept { "kept" } else { "discarded" }
        );
    }
    if !st.stall_kicks.is_empty() {
        println!(
            "stall kicks       {} tried on a stalled final relax, {} kept [every site displaced; a kick \
             is kept only if it converges, or ends lower at the same status]",
            st.stall_kicks.len(),
            st.stall_kicks.iter().filter(|k| k.kept).count()
        );
        for (i, k) in st.stall_kicks.iter().enumerate() {
            println!(
                "  kick {}  E {:.3} -> {:.3}  grad ratio {:.2e} -> {:.2e}  {} iteration(s)  {}",
                i + 1,
                k.energy_before,
                k.energy_after,
                k.grad_ratio_before,
                k.grad_ratio_after,
                k.n_iter,
                if k.kept { "kept" } else { "discarded" }
            );
        }
    }
    if !st.clasps.is_empty() {
        println!(
            "clasps            {} ({}); {} crossover/propeller/curl record(s) on their stems softened",
            st.clasps.len(),
            st.clasps.join(", "),
            st.n_clasp_softened,
        );
    }
    if st.n_capsule_chain_pairs > 0 {
        println!(
            "capsule chains    {} pair(s) along one coaxial chain, more than {} stacking steps \
             apart, repel (capsule_chain_local): a chain cannot fold back through itself",
            st.n_capsule_chain_pairs,
            rnatwine_core::solve::capsule::CHAIN_OVERLAP_STEPS
        );
    }
    if st.n_capsule_unfloored > 0 || st.n_capsule_seated > 0 || st.n_capsule_join_own > 0 {
        println!(
            "capsule floors    between copies: {} helix pair(s) stacked across a declared join, \
             {} pair(s) floored at a join's seat, {} changed from the placement's [the term reads \
             the joins, never the placement]",
            st.n_capsule_join_own, st.n_capsule_seated, st.n_capsule_unfloored
        );
    }

    if let Some(d) = &st.kl_diag {
        match d.k_after {
            Some(k) => println!(
                "KL diagonal boost x{} on {} edge(s)   delivered k = {:.1} pN/nm \
                 (was {:.1})   [read back off the model, not the constant]",
                d.scale,
                d.n_edges,
                k,
                d.k_before.unwrap_or(f64::NAN)
            ),
            None => println!(
                "KL diagonal boost x{}   NO KL DIAGONAL EDGES — the boost did nothing. \
                 A design whose loops carry rungs only has no diagonals to stiffen.",
                d.scale
            ),
        }
    }
    if let Some((pose, weld)) = &st.kl_formed_rest {
        println!(
            "kl_formed_rest    {} weld(s) retargeted, median rest {:.3} -> {:.3} A \
             (largest change {:.3} A)",
            weld.n_weld, weld.med_before_ang, weld.med_after_ang, weld.max_change_ang
        );
        if pose.converged {
            println!(
                "  formed pose     converged in {} iteration(s), {} nt freed across {} loop(s)",
                pose.iters, pose.free, pose.loops
            );
        } else {
            println!(
                "  formed pose     DID NOT CONVERGE ({} iteration(s), last move {:.3e} nm) \
                 — the retargeted rests do NOT rest on formed geometry, so treat this \
                 run's KL numbers as suspect.",
                pose.iters, pose.last_move_nm
            );
        }
    }
}

/// The `[assembly]` block's own report: what was built, and how each join sits.
///
/// Inter-copy joins are listed apart from the intra-copy loops throughout: they are the
/// population the assembly created, and pooling them with the loops the design closes
/// inside one copy would describe neither.
/// The junction-state lines of an assembly solved under `assembly_junction_states` (every state
/// tried and the one kept), so an exported structure says which stacking state it is.
fn print_junction_states(solved: &session::Solved) {
    let Some(plan) = solved.case.assembly.as_ref() else { return };
    if let Some(i) = plan.notices.iter().position(|n| n.starts_with("junction states:")) {
        println!();
        for n in &plan.notices[i..] {
            println!("{n}");
        }
    }
}

/// The per-copy strain against the lower of its references, each reference on its own line
/// and the one used marked; a lower bound only when `E_N / N` is below even the lower one.
fn strain_lines(b: &session::CopyBaseline, e_n: f64, copies: usize) -> Vec<String> {
    let (e1, used) = b.e1();
    let mark = |r: session::StrainReference| if r == used { "  <- E_1" } else { "" };
    let mut out = vec![format!(
        "  per-copy strain {:.3} pN.nm   [(E_N - N*E_1)/N; E_N = {:.3} over {} copies, E_1 = \
         {:.3} = the lower of two references, each ONE copy relaxed under the same flags with \
         the joined sites left unrestrained: the copy relaxed alone from the drawn tile, and \
         each copy cut from the relaxed assembly and relaxed again from where it sat; used: {}]",
        b.per_copy_strain(e_n, copies),
        e_n,
        copies,
        e1,
        match used {
            session::StrainReference::Lone => "the lone copy".to_string(),
            session::StrainReference::Cut(i) => format!("cut copy {}", b.cut[i].copy),
        }
    )];
    out.push(format!(
        "    E_1 lone copy {:>12.3}  {} , grad ratio {:.2e}, {} iteration(s){}",
        b.energy,
        b.report.termination_label(),
        b.report.grad_ratio,
        b.report.n_iter,
        mark(session::StrainReference::Lone)
    ));
    for (i, c) in b.cut.iter().enumerate() {
        out.push(format!(
            "    E_1 cut copy {} {:>11.3}  {} , grad ratio {:.2e}, {} iteration(s){}{}",
            c.copy,
            c.energy,
            c.report.termination_label(),
            c.report.grad_ratio,
            c.report.n_iter,
            if c.stands_for > 1 {
                format!("  [stands for all {} copies, which are alike]", c.stands_for)
            } else {
                String::new()
            },
            mark(session::StrainReference::Cut(i))
        ));
    }
    if b.is_lower_bound(e_n, copies) {
        out.push(
            "    [E_N/N is BELOW the lower E_1, so neither reference reached as low an internal \
             energy as a copy does in the assembly: read the strain as a LOWER bound, not a \
             measurement]"
                .to_string(),
        );
    }
    out
}

fn print_assembly(solved: &session::Solved, baseline: Option<&session::CopyBaseline>) {
    let Some(plan) = solved.case.assembly.as_ref() else { return };
    let (case, pos) = (&solved.case, &solved.pos);
    println!();
    println!("assembly          {}", plan.copies_line());
    for n in &plan.notices {
        println!("                  {n}");
    }
    print_placement(plan, pos);

    // ── per-copy strain ──
    match baseline {
        Some(b) if b.cut.is_empty() => {
            let excess = solved.energy - (plan.copies as f64) * b.energy;
            println!(
                "  per-copy strain {:.3} pN.nm   [(E_N - N*E_1)/N; E_N = {:.3} over {} copies, \
                 E_1 = {:.3} = ONE copy relaxed under the same flags with the joined sites \
                 left unrestrained, so it carries the copy's own internal energy and no \
                 join]",
                excess / plan.copies as f64,
                solved.energy,
                plan.copies,
                b.energy
            );
            println!(
                "    E_1 solve     {} , grad ratio {:.2e}, {} iteration(s){}",
                b.report.termination_label(),
                b.report.grad_ratio,
                b.report.n_iter,
                if excess < 0.0 {
                    "  [E_N/N is BELOW E_1, so the reference did not reach as low an \
                     internal energy as a copy does in the assembly: read the strain as a \
                     LOWER bound, not a measurement]"
                } else {
                    ""
                }
            );
        }
        Some(b) => {
            for line in strain_lines(b, solved.energy, plan.copies) {
                println!("{line}");
            }
        }
        None => println!(
            "  per-copy strain NOT COMPUTED — the single-copy reference solve did not run, \
             so there is no subtraction to report and the total energy above cannot be \
             compared across copy counts"
        ),
    }

    // ── per join ──
    let kl: BTreeMap<&str, &rnatwine_core::analysis::report::KlDetail> =
        solved.report.kl.iter().map(|k| (k.key.as_str(), k)).collect();
    let misfit_rows = rnatwine_core::analysis::report::cage_misfit(case, pos);
    let misfit: BTreeMap<&str, &rnatwine_core::analysis::report::CageMisfit> =
        misfit_rows.iter().map(|m| (m.key.as_str(), m)).collect();
    let by_key: BTreeMap<&str, &rnatwine_core::io::pyfurnace_pk::KissingLoop> =
        case.kissing_loops.iter().map(|k| (k.key.as_str(), k)).collect();

    let n_inter = plan.joins.iter().filter(|j| j.inter_copy).count();
    println!(
        "  joins           {} declared: {} inter-copy, {} intra-copy",
        plan.joins.len(),
        n_inter,
        plan.joins.len() - n_inter
    );
    for inter in [true, false] {
        let rows: Vec<_> = plan.joins.iter().filter(|j| j.inter_copy == inter).collect();
        if rows.is_empty() {
            continue;
        }
        println!("  {} joins", if inter { "inter-copy" } else { "intra-copy" });
        for j in rows {
            println!("    {}", join_line(&j.key, j.n_bp, &kl, &misfit, &by_key, case, pos));
        }
    }
    let intra: Vec<&String> =
        plan.intra_keys.iter().filter(|k| !plan.joins.iter().any(|j| &&j.key == k)).collect();
    if !intra.is_empty() {
        println!("  intra-copy loops the design closes ({}), same measures", intra.len());
        for k in intra {
            let n_bp = by_key.get(k.as_str()).map_or(0, |l| l.pairs.len());
            println!("    {}", join_line(k, n_bp, &kl, &misfit, &by_key, case, pos));
        }
    }
}

/// How the copies were placed, and whether the joins the placement did not use are met.
///
/// The built figures come from the placement itself and the relaxed ones from the solved
/// coordinates, printed side by side: a closure the solve delivered and one the
/// construction assumed look identical in a single column.
fn print_placement(
    plan: &rnatwine_core::model::assembly::AssemblyPlan,
    pos: &rnatwine_core::geom::Positions,
) {
    use rnatwine_core::analysis::report::copy_steps;
    if plan.copies < 2 {
        return;
    }
    println!(
        "  placement       copy 0 untransformed; every other copy fitted onto the partner \
         half of its join's motif, from the {}. Placed joins rest at {:.3} nm mean",
        plan.reference, plan.placed_rung_nm
    );
    for p in &plan.placement {
        match p.from {
            None if p.copy == 0 => {
                println!("    copy {:<3}     the {}, untransformed", p.copy, plan.reference);
            }
            None => println!("    copy {:<3}     root of a component no join reaches", p.copy),
            Some(f) => println!(
                "    copy {:<3} <- {:<3} via {:<24} fit {:.3} nm   turn {:7.2} deg   rise \
                 {:+7.3} nm",
                p.copy,
                f,
                p.joins.join(","),
                p.fit_nm,
                p.turn_deg,
                p.rise_nm
            ),
        }
    }
    if plan.closure.is_empty() {
        println!(
            "  closure         NOT APPLICABLE — no join reaches two placed copies, so the \
             join graph carries no cycle and there is no wrap-around to close"
        );
        return;
    }
    {
        println!(
            "  closure         {} join(s) reach two copies the placement had already put \
             down. MEASURED, not constructed",
            plan.closure.len()
        );
        for c in &plan.closure {
            println!(
                "    {:<24} built mismatch {:7.2} deg, {:8.3} nm rms; pairs {:8.3} nm mean, \
                 {:8.3} nm worst (motif rests them at {:.3})",
                c.key, c.turn_deg, c.rmsd_nm, c.mean_rung_nm, c.worst_rung_nm, c.target_rung_nm
            );
        }
    }
    // Copy-to-copy steps compare copies of one design.
    let Some(copy_nt) = plan.layout.uniform_len() else { return };
    let steps = copy_steps(pos, plan.copies, copy_nt);
    if steps.is_empty() {
        return;
    }
    let sum: f64 = steps.iter().map(|s| s.turn_deg).sum();
    let turns: Vec<String> = steps.iter().map(|s| format!("{:.2}", s.turn_deg)).collect();
    let (lo, hi) =
        steps.iter().fold((f64::MAX, 0.0_f64), |(a, b), s| (a.min(s.rmsd_nm), b.max(s.rmsd_nm)));
    if plan.copies < 3 {
        // Two copies give one transform read twice, so a sum around the cycle says
        // nothing that the single turn does not.
        println!(
            "  relaxed turns   copy 0 onto copy 1, Kabsch: {} deg; superposition rms \
             {:.3}-{:.3} nm",
            turns[0], lo, hi
        );
        return;
    }
    println!(
        "  relaxed turns   copy k onto copy k+1, Kabsch: {} deg; sum {:.2}, residual from \
         {:.0} deg is {:+.2}; superposition rms {:.3}-{:.3} nm. The sum is a closure \
         statement only where the copies share a turn axis",
        turns.join(" "),
        sum,
        360.0 * (sum / 360.0).round(),
        sum - 360.0 * (sum / 360.0).round(),
        lo,
        hi
    );
}

/// One loop's line: gap and register against its own targets, the cage's own misfit, and
/// the angle the two stems it joins make.
fn join_line(
    key: &str,
    n_bp: usize,
    kl: &BTreeMap<&str, &rnatwine_core::analysis::report::KlDetail>,
    misfit: &BTreeMap<&str, &rnatwine_core::analysis::report::CageMisfit>,
    by_key: &BTreeMap<&str, &rnatwine_core::io::pyfurnace_pk::KissingLoop>,
    case: &rnatwine_core::model::RelaxationCase,
    pos: &rnatwine_core::geom::Positions,
) -> String {
    let d = kl.get(key);
    let gap = d.map_or_else(
        || "gap        n/a".to_string(),
        |d| format!("gap {:7.3} A (target {:.3})", d.gap_ang, d.gap_target_ang),
    );
    let tw = d.map_or_else(
        || "twist err    n/a".to_string(),
        |d| format!("twist err {:7.2} deg", d.twist_error_deg),
    );
    let formed = d.map_or("  ?  ", |d| if d.formed { "formed" } else { "  -   " });
    let mf = misfit.get(key).map_or_else(
        || "cage       not caged".to_string(),
        |m| {
            format!(
                "cage rms {:.4} nm worst {:+.4} nm over {} edge(s)",
                m.rms_nm, m.worst_nm, m.n_edges
            )
        },
    );
    let ang = by_key
        .get(key)
        .and_then(|l| {
            rnatwine_core::analysis::report::inter_stem_angle_deg(case, pos, l, STEM_AXIS_BP)
        })
        .map_or_else(|| "inter-stem     n/a".to_string(), |a| format!("inter-stem {a:7.2} deg"));
    format!("{key:<18} {n_bp} bp  {formed}  {gap}  {tw}  {mf}  {ang}")
}

/// Base pairs averaged into each end of a stem axis for the inter-stem angle. Three is
/// the shortest run that averages out one pair's own tilt without spanning a bend.
const STEM_AXIS_BP: usize = 3;

/// The thermal spread's summary: RMSF quantiles, per copy for an assembly, and the found modes.
fn print_spread(sp: &rnatwine_core::solve::modes::Spread, secs: f64, copy_nt: Option<usize>) {
    let q = |v: &[f64]| -> (f64, f64, f64, f64) {
        let mut s = v.to_vec();
        s.sort_by(f64::total_cmp);
        (s[0], s[s.len() / 2], s[(s.len() * 9) / 10], s[s.len() - 1])
    };
    let (lo, med, p90, hi) = q(&sp.rmsf_nm);
    let count = |c: char| sp.modes.iter().filter(|m| m.1 == c).count();
    println!(
        "thermal spread    harmonic RMSF at 310 K, nm: min {lo:.3}, median {med:.3}, p90 {p90:.3}, max {hi:.3}   [{} lowest modes found: {} rigid, {} negative, {} undetermined (below {:.0e} pN/nm) left out, {} kept; {} nucleotides undetermined; {secs:.1} s]",
        sp.modes.len(),
        count('r'),
        count('-'),
        count('0'),
        rnatwine_core::solve::modes::SPREAD_FLOOR_PN_NM,
        count('+'),
        sp.undetermined.iter().filter(|&&u| u).count()
    );
    if let Some(c) = copy_nt.filter(|&c| c > 0 && sp.rmsf_nm.len() > c) {
        let per: Vec<String> = sp.rmsf_nm.chunks(c).map(|ch| format!("{:.2}", q(ch).1)).collect();
        println!("                  median per copy, nm: {}", per.join(" "));
    }
}

fn print_report(name: &str, r: &RelaxationReport, strands: &Strands, build_s: f64, solve_s: f64) {
    println!("design            {}  ({} nt)", name, r.n_nt);
    if !strands.is_single() {
        // Printed only when there is something to say: a boundary changes what a
        // backbone-step figure below counts, so the reader must see it first.
        println!(
            "strands           {} [{}], lengths {:?}; {} covalent step(s) not created at the \
             boundaries",
            strands.len(),
            strands.source().as_str(),
            strands.lengths(),
            strands.len() - 1
        );
    }
    println!("built in          {build_s:.2} s");
    println!("solved in         {solve_s:.2} s");
    println!();
    println!("energy            {:.6}", r.energy_final);
    println!(
        "termination       {}{}{}{}",
        r.termination_label(),
        r.decrement_fragment(),
        grad_stop_fragment(r.termination.as_str(), r.grad_inf_pn),
        termination_caveat(r.termination.as_str(), r.stalled)
    );
    println!("iterations        {}", r.n_iter);
    if let Some(s) = &r.solver {
        println!("solver            {s}");
    }
    println!(
        "gradient          |g|_inf {:.2e} pN   [converged at or below {:.0e} pN]",
        r.grad_inf_pn,
        rnatwine_core::solve::lbfgs::GRAD_STOP_PN
    );
    if r.ratio_unmeasured {
        println!(
            "grad ratio        {:.2e}   [final / starting |g|_inf; the starting |g|_inf is at or below \
             {:.0e} pN, rounding: the start is already a minimum, so the ratio measures nothing \
             and calls no stall]",
            r.grad_ratio,
            rnatwine_core::solve::elastic::STALL_REF_FLOOR
        );
    } else {
        println!(
            "grad ratio        {:.2e}   [final / starting |g|_inf; the stall remedies run above {:.0e}]",
            r.grad_ratio,
            rnatwine_core::solve::elastic::STALL_GRAD_RATIO
        );
    }
    // A label on the result, beside its termination: a mirrored stem keeps normal pair and
    // backbone distances, so neither the energy nor the clash count shows it.
    let left = r.steps.new_left().len();
    for l in r.steps.new_left_lines(format!(
        "handedness        LEFT-HANDED: {left} of {} stacked step(s) end left-handed where the \
         build is right-handed (a mirrored stem the solve did not unwind, not a fold of the design)",
        r.steps.n_steps
    )) {
        println!("{l}");
    }
    print_measures(r);
}

/// Before a relax from a supplied start: the start's stacked steps left-handed where the
/// build is right-handed, named as `validate` names built defects, or that it has none.
fn print_start_handedness(h: &rnatwine_core::analysis::report::StepHandedness) {
    let both = h.left_built.saturating_sub(h.flipped.iter().filter(|f| !f.to_left).count());
    let lines = h.new_left_lines(format!(
        "start handedness  WARNING: {} of {} stacked step(s) are left-handed in the start where the \
         build is right-handed; the relax begins from a mirrored stem and need not unwind it",
        h.new_left().len(),
        h.n_steps
    ));
    if lines.is_empty() {
        println!(
            "start handedness  no stacked step of the start is left-handed where the build is \
             right-handed ({} step(s); {both} left-handed in both)",
            h.n_steps
        );
    }
    for l in lines {
        println!("{l}");
    }
}

/// The report's measures of a geometry against the built one: displacement, clashes, stacks,
/// loops, poses. A score prints these without the solve lines above them.
fn print_measures(r: &RelaxationReport) {
    println!("RMSD from built   {:.6} nm  (max {:.6} nm)", r.rmsd_nm, r.max_disp_nm);
    println!(
        "hard clashes      {} (< {:.2} nm)",
        r.n_clashes_045,
        rnatwine_core::analysis::report::CLASH_HARD_NM
    );
    println!(
        "close contacts    {} ({:.2}-0.60 nm)",
        r.clash_pairs.len().saturating_sub(r.n_clashes_045),
        rnatwine_core::analysis::report::CLASH_HARD_NM
    );
    println!("conditioning barrier: {}", rnatwine_core::solve::barrier::line(&r.barriers));
    for l in r.steps.lines() {
        println!("{l}");
    }
    let worst_net = r.net_twist_deviation_deg.iter().copied().fold(0.0_f64, |m, d| {
        if d.abs() > m.abs() {
            d
        } else {
            m
        }
    });
    println!(
        "stacks disturbed  {}/{}, winding defects {}  (worst rise change {:.6} nm, worst net \
         twist {:+.1} deg; a defect is a stem whose net twist moved > {:.0} deg)",
        r.stacks_disturbed,
        r.stacks_total,
        r.winding_defects,
        r.worst_rise_change_nm,
        worst_net,
        rnatwine_core::analysis::report::WINDING_DEFECT_DEG
    );
    if r.winding_defects > 0 {
        let worst: Vec<String> = {
            let mut idx: Vec<usize> = (0..r.net_twist_deviation_deg.len())
                .filter(|&i| {
                    r.net_twist_deviation_deg[i].abs()
                        > rnatwine_core::analysis::report::WINDING_DEFECT_DEG
                })
                .collect();
            idx.sort_by(|&a, &b| {
                r.net_twist_deviation_deg[b]
                    .abs()
                    .partial_cmp(&r.net_twist_deviation_deg[a].abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            idx.iter()
                .take(8)
                .map(|&i| format!("stack {i} {:+.0} deg", r.net_twist_deviation_deg[i]))
                .collect()
        };
        println!(
            "  winding defects {}{}",
            worst.join(", "),
            if r.winding_defects > 8 { ", ..." } else { "" }
        );
    }
    if r.crossover_min_ang.is_nan() {
        println!(
            "crossover edges   none classified   [under crossover_rest_source = inferred, \
             CROSSOVER_THRESHOLD_OXU = 1.2 oU reads crossover steps just under it as \
             backbone — a reproduced upstream defect; deposit classifies by topology]"
        );
    } else {
        println!(
            "crossover edges   {} classified; built span {:.3} nm, rest {:.3} nm; relaxed \
             {:.3} - {:.3} A",
            r.crossover_n,
            r.crossover_built_nm,
            r.crossover_rest_nm,
            r.crossover_min_ang,
            r.crossover_max_ang
        );
    }
    if r.duplex_rest_retargeted > 0 || r.duplex_rest_motif_owned > 0 || r.duplex_rest_boundary > 0 {
        println!(
            "duplex rests      {} rung/diagonal rest(s) retargeted to the A-form ideal, largest \
             move {:.3} nm  [each walked from its built length across the ramp stages]",
            r.duplex_rest_retargeted, r.duplex_rest_max_move_nm
        );
    }
    if r.duplex_rest_motif_owned > 0 || r.duplex_rest_boundary > 0 {
        println!(
            "  motif boundary  {} candidate rest(s) left to the cage (both ends inside a caged \
             motif); {} of the retargets above straddle a cage boundary, which the cage \
             declares no distance for",
            r.duplex_rest_motif_owned, r.duplex_rest_boundary
        );
    }
    println!(
        "covalent steps    {} outside [{:.2}, {:.2}] nm at build, {} after relax (of {}; longest \
         {:.3} nm; the band moves with a retargeted rest)",
        r.covalent_outside_built,
        rnatwine_core::units::COVALENT_STEP_LOWER_NM,
        rnatwine_core::units::COVALENT_STEP_UPPER_NM,
        r.covalent_outside_relaxed,
        r.covalent_n,
        r.covalent_max_nm
    );

    // Absolute step lengths, which the band count above cannot see: its band moves with
    // each edge's own rest, so a step the design drew long sits at rest and is not counted.
    for (label, s) in [("built", &r.step_abs_built), ("relaxed", &r.step_abs_relaxed)] {
        for (cls, q) in [("helical", &s.helical), ("linker ", &s.linker)] {
            println!(
                "steps {cls} {label:<8} n {:>4}, median/p90/p99/max {:.3}/{:.3}/{:.3}/{:.3} nm, \
                 {} over the deposit envelope {:.3} nm",
                q.n, q.median, q.p90, q.p99, q.max, q.over, q.envelope_nm
            );
        }
    }

    {
        use rnatwine_core::analysis::report::curvature_quantiles;
        use rnatwine_core::solve::curvature::{CURV_CEILING_DEG, CURV_THRESHOLD_DEG};
        let (mb, pb, xb) = curvature_quantiles(&r.curvature_built_deg);
        let (mr, pr, xr) = curvature_quantiles(&r.curvature_deg);
        println!(
            "axis curvature    {} of {} window(s) over {:.2} deg/step and {} over {:.2} at \
             build, {} and {} after relax (deg/step median/p90/max {:.2}/{:.2}/{:.2} at build, \
             {:.2}/{:.2}/{:.2} after)",
            r.curvature_exceed_built.0,
            r.curvature_built_deg.len(),
            CURV_THRESHOLD_DEG,
            r.curvature_exceed_built.1,
            CURV_CEILING_DEG,
            r.curvature_exceed_relaxed.0,
            r.curvature_exceed_relaxed.1,
            mb,
            pb,
            xb,
            mr,
            pr,
            xr
        );
    }

    println!();
    // The fold metric, beside the loop metric because the two answer different
    // questions: a loop can close on distance while the bodies carrying it never turn.
    // Clash count is not a fold metric and is deliberately not read here.
    println!("domain pose       built    {}", r.pose_built.line());
    println!("                  relaxed  {}", r.pose.line());
    for (k, d) in r.pose.domains.iter().enumerate() {
        println!(
            "  D{:<14} {} nt [{}-{}], axis ratio {:.2}{}, Rg {:.2} nm",
            k + 1,
            d.n_nt,
            d.span_nt.0,
            d.span_nt.1,
            d.axis_ratio,
            if d.axis_defined() { "" } else { "  NOT A DIRECTION" },
            d.rg_nm
        );
    }
    if r.pose.source != rnatwine_core::analysis::report::PoseDomainSource::SequenceThirds {
        println!(
            "  thirds          built {} / relaxed {}   [the fallback partition, for comparison]",
            r.pose_thirds.0.line(),
            r.pose_thirds.1.line()
        );
    }
    println!();
    println!(
        "KL formed         {}/{}   [a 5-degree TWIST-REGISTER test, not a distance test]",
        r.kl_formed_n(),
        r.kl_total()
    );
    // Printed as a pre-closed/travelled split rather than one mean: the two
    // populations' formation rates differ enough that a single mean over both
    // would describe neither.
    let sp = r.kl_split();
    if sp.pre_closed_total > 0 {
        println!("  pre-closed      {}/{} formed", sp.pre_closed_formed, sp.pre_closed_total);
    }
    if sp.travelled_total > 0 {
        println!(
            "  traveled       {}/{} formed   [these had to MOVE, not merely re-register — \
             a different failure]",
            sp.travelled_formed, sp.travelled_total
        );
    }
    // Loops of one case can be scored by different motifs; the line says which only
    // when they do, so a case scored by one reference prints as it always has.
    let mixed = r.kl.first().is_some_and(|f| r.kl.iter().any(|k| k.reference != f.reference));
    for k in &r.kl {
        println!(
            "  {:<8} gap {:>7.3} A   twist error {:>8.3} deg   {}   ({}){}",
            k.key,
            k.gap_ang,
            k.twist_error_deg,
            if k.formed { "formed " } else { "NOT reg" },
            if k.was_closed { "pre-closed" } else { "traveled" },
            if mixed { format!("   [{}]", k.reference) } else { String::new() }
        );
    }
    if r.kl_formed_n() < r.kl_total() {
        println!(
            "  [Read gap AND twist together. A loop at ~10.03 A is in contact; it failed the \
             REGISTER test, not the distance test.]"
        );
    }
    // Inside the KL block, since the fraction above is the number a reader could
    // otherwise take these for; absent entirely when the design has none.
    if let Some(l) = r.kl_left_open_line() {
        println!("{l}");
    }
    if let Some(l) = r.unpaired_kl_line() {
        println!("{l}");
    }
    if let Some(l) = r.unpaired_kl_partner_line() {
        println!("{l}");
    }
}

/// Grow an assembly one unit at a time and report every step.
#[allow(clippy::too_many_arguments)]
fn grow(
    design: &Path,
    copies: usize,
    seconds: Option<f64>,
    seed: u64,
    config: Option<&Path>,
    set: &[String],
    roles: &[String],
    max_overlap: f64,
    site_sample: usize,
    density_weight: f64,
    target_occupancy: Option<f64>,
    target_mg_ml: Option<f64>,
    resume_joins: Option<&Path>,
    resume_from: Option<&Path>,
    conformers: usize,
    chunk: usize,
    snapshot_dir: Option<&Path>,
    snapshot_every: usize,
    pdb: Option<&Path>,
    save_joins: Option<&Path>,
) -> Result<()> {
    let files = design_files(design, config, roles)?;
    let flags = load_flags(config, set)?;
    let target_occupancy = match target_mg_ml {
        None => target_occupancy,
        Some(c) => {
            let (occ, m) = session::occupancy_target_for_design(&files, c)?;
            println!(
                "density target    {c:.1} mg/mL = occupancy {:.3}% at mean residue mass {m:.2} g/mol",
                100.0 * occ
            );
            Some(occ)
        }
    };
    let start = match (resume_joins, resume_from) {
        (Some(jp), Some(fp)) => {
            let (st, exact) = session::read_growth_start(jp, fp)?;
            println!(
                "resume from       {} copies, {} join(s) from {}; positions from {} ({})",
                st.copies,
                st.joins.len(),
                jp.display(),
                fp.display(),
                if exact { "exact" } else { "C1' sites, approximate" }
            );
            Some(st)
        }
        _ => None,
    };
    let Some(g) = session::grow_units(
        &files,
        &flags,
        None,
        copies,
        seconds,
        seed,
        max_overlap,
        site_sample,
        density_weight,
        target_occupancy,
        conformers,
        chunk,
        snapshot_dir.map(|d| (d, snapshot_every)),
        None,
        start,
    )?
    else {
        println!(
            "this design has no self-complementary free arm to grow through: growth needs a \
             half-declared loop whose own sequence is palindromic"
        );
        return Ok(());
    };
    println!(
        "growth            seed {seed}, requested {copies} copies, overlap tolerance \
         {max_overlap:.2} of a unit, {site_sample} site(s) scored per round, \
         density weight {density_weight:.2}, target occupancy {}, {conformers} conformer(s), {chunk} unit(s) per relax",
        target_occupancy.map_or("none".to_string(), |t| format!("{:.1}%", 100.0 * t))
    );
    println!("stopped           {}", g.stopped);
    println!(
        "{:<7}{:>6}{:>9}{:>7}{:>6}{:>7}{:>8}{:>8}{:>16}{:>11}{:>8}{:>8}{:>6}",
        "copies",
        "onto",
        "arm",
        "tried",
        "blkd",
        "ovlap",
        "forced",
        "Rg nm",
        "energy",
        "grad",
        "clash",
        "secs",
        "tries"
    );
    for st in &g.steps {
        println!(
            "{:<7}{:>6}{:>9}{:>7}{:>6}{:>7}{:>8}{:>8.2}{:>16.6}{:>11.2e}{:>8}{:>8.1}{:>6}",
            st.copies,
            st.attached.0,
            format!("{}>{}", st.attached.1, st.attached.2),
            st.tried,
            st.blocked,
            st.accepted,
            st.forced,
            st.rg_nm,
            st.energy,
            st.grad_ratio,
            st.clashes,
            st.secs,
            st.attempts
        );
    }
    // Branching, measured rather than assumed: a chain has two tips and no branch point,
    // a valence-three tree has many of both.
    let mut deg = std::collections::BTreeMap::<usize, usize>::new();
    for j in &g.spec.joins {
        *deg.entry(j.a.copy).or_default() += 1;
        *deg.entry(j.b.copy).or_default() += 1;
    }
    let branch = deg.values().filter(|&&d| d >= 3).count();
    let tips = deg.values().filter(|&&d| d == 1).count();
    println!(
        "topology          {} copies, {} join(s), {branch} branch point(s), {tips} tip(s){}",
        g.spec.copies,
        g.spec.joins.len(),
        if branch == 0 { "   [A CHAIN, not a tree]" } else { "" }
    );

    // The join list is an OUTPUT of the growth: which arm each unit actually attached to.
    if let Some(path) = save_joins {
        let mut t = format!(
            "# Produced by `rnatwine grow` (seed {seed}). The join list is an OUTPUT here:\n\
             # each unit attached to a randomly chosen arm that was ACCESSIBLE at the time.\n\n\
             [assembly]\ncopies = {}\n",
            g.spec.copies
        );
        for j in &g.spec.joins {
            t.push_str(&format!(
                "\n[[assembly.join]]\na = {{ copy = {}, site = \"{}\" }}\nb = {{ copy = {}, site = \"{}\" }}\n",
                j.a.copy, j.a.site, j.b.copy, j.b.site
            ));
        }
        std::fs::write(path, t)?;
        println!("joins written     {}", path.display());
    }
    if let Some(path) = pdb {
        let e = session::export_pdb(&files, &g.solved.case, &g.solved.pos, &flags, path)?;
        println!("pdb written       {} ({} atoms)", path.display(), e.n_atoms);
    }
    Ok(())
}

#[cfg(test)]
#[path = "tests/skill.rs"]
mod skill_tests;

#[cfg(test)]
#[path = "tests/adjust.rs"]
mod adjust_tests;

#[cfg(all(test, unix))]
#[path = "tests/bundle_script.rs"]
mod bundle_script_tests;
