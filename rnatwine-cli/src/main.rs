//! Headless RNAtwine driver: `inventory`, `relax`, `export-pdb`, `report`.
//!
//! Runs the same pipeline the GUI runs — `rnatwine_run::session` is the shared
//! path, not a parallel implementation — so a batch run and a click produce the
//! same numbers by construction rather than by agreement.
//!
//! # Reporting rules this binary is built around
//!
//! Every one of these is a rule PORT_LOG records, and each is enforced here
//! rather than left to the caller:
//!
//! * **All four solve metrics, never energy alone.** A low energy with 60
//!   clashes is not a good structure. [`print_report`] prints energy,
//!   termination, KL, clashes, RMSD and stacks together.
//! * **All four export numbers, never the atom count alone.** A torn backbone
//!   has the same atom count as a correct structure.
//! * **`termination` is a caveat, not a success flag.** `iteration_cap` and
//!   `abnormal` are marked; `converged` is the only value that reads clean.
//! * **Never a KL's `formed` boolean alone.** It is a 5-degree twist-register
//!   test, so 5HTA reads 0/4 with *every* rung gap closed at 10.03 A. Gap and
//!   twist error are always printed together, and `kl_split` keeps the
//!   pre-closed and travelled populations apart — 6HBC_prog's clasp loop fails
//!   at 80.6 deg against its body loops' 17.2-17.3 and their mean describes
//!   neither.
//! * **`0 crossovers` carries its caveat.** `CROSSOVER_THRESHOLD_OXU = 1.2`
//!   misses all 56 of `Nanopore_8H_bKL`'s genuine crossovers (they sit at
//!   1.1872 oU). That is a reproduced upstream defect, and a bare "0" would read
//!   as a structural fact about the design.
//!
//! # Not exposed, deliberately
//!
//! `ExportOptions::kl_relax_ends` (RETRACTED: measured in-tolerance 0.9638 ->
//! 0.9416 and defects 26 -> 42 on 6HBC_prog) and `ExportOptions::stack_axis_flip`
//! (a test hook for the coordinate-attribution test). Neither is a modelling
//! choice, so neither is a flag.

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use rnatwine_core::analysis::report::RelaxationReport;
use rnatwine_core::config::{Config, Flags};
use rnatwine_core::io::pyfurnace_pk::detect_bkls;
use rnatwine_core::io::top::read_sequence_with_placeholders;
use rnatwine_core::io::{
    classify_edges_default, read_configuration, read_mutual_traps, read_pseudoknots, EdgeClass,
};
use rnatwine_core::units::MIN_BP;
use rnatwine_run::runfile::RunFile;
use rnatwine_run::session::{self, DesignFiles, Geometry, Solved};

#[derive(Parser)]
#[command(
    name = "rnatwine",
    about = "Elastic relaxation of RNA origami designs (Rust port of RNAtwine 0.44.0)",
    long_about = "Headless driver for the adopted path: one deterministic relax from \
                  the built geometry. Reads the same TOML config as the GUI."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Read a design's files and report its topology, without solving.
    Inventory {
        /// Any file of the design; siblings are found from the stem.
        design: PathBuf,
    },
    /// Solve a design and report the four metrics.
    Relax {
        /// Any file of the design.
        design: PathBuf,
        /// Run config (TOML, `configs/adopted.toml`'s schema). Omitted uses the
        /// adopted flags compiled in.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Override one flag: `--set key=value`, repeatable. Applied on top of
        /// `--config`, or on top of the adopted flags when there is none.
        ///
        /// Goes through the **same validated reader** a config file does, so an
        /// out-of-scope or misspelled key is refused by name here exactly as it
        /// would be in a file. See `rnatwine relax --help` and the app's
        /// Parameters tab, which offers the same set.
        #[arg(long = "set", value_name = "KEY=VALUE")]
        set: Vec<String>,
        /// Write the resolved parameter set here as a TOML file, in
        /// `configs/adopted.toml`'s schema. Reloadable with `--config`, and by
        /// the app.
        #[arg(long)]
        save_config: Option<PathBuf>,
        /// Reference design stem for the KL template, when this design has no
        /// formed loop of its own.
        ///
        /// NOT NEEDED under `--kl-template deposited` or `deposited+intra`: those
        /// build the template from three baked constants, index-free, so they
        /// apply to a design with no closed loop anywhere in it.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// Which KL template family to build: `coarse` (default),
        /// `deposited`, `deposited+intra`, `coarse+intra`.
        ///
        /// `coarse` lifts the template off a formed loop — this design's own, or
        /// `--reference`'s. The two `deposited*` families need NEITHER, so they
        /// are the route for a design with no closed loop.
        ///
        /// **This changes the answer**, so it is a visible choice and not a
        /// default: on 6HBC_prog at adopted settings the twist errors go from
        /// 80.2/17.3x4 deg under `coarse` to 7.0/14.1x4 under `deposited` (both
        /// 0 of 5 formed), and the approved 5-of-5 fold used `coarse`.
        ///
        /// Sugar for `--set kl_template_source=<v>`; both go through the same
        /// validated reader.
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
        /// Reference design stem for the KL template.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// Export from the as-built coordinates instead of solving first.
        #[arg(long)]
        built: bool,
    },
    /// Print the report from a saved run file, without re-solving.
    Report {
        /// A `.rtrun` run file.
        run: PathBuf,
    },
    /// Solve one design TWICE — baseline and changed — and print the A/B.
    ///
    /// The headless form of the app's re-run-and-compare. Reports **all four
    /// metrics for both arms**, the termination label for each, and the per-KL
    /// gap and twist error, through the ported `analysis::ab` machinery rather
    /// than a second comparison written here.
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
        /// Reference design stem for the KL template.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// What you expect the change to do, recorded beside what it did.
        ///
        /// Optional, and printed verbatim. A prediction written down before the
        /// run is worth more than one recalled after it — and a knob that moves
        /// a metric the wrong way is a finding, not something to smooth over.
        #[arg(long)]
        expect: Option<String>,
    },
    /// Scan a FOLDER for designs and report which will build.
    ///
    /// The headless view of the app's folder browser: same
    /// `rnatwine_run::discover::scan`, same reference-needed verdict, so what
    /// this prints is what the browser will list.
    Discover {
        /// The folder. Scanned at this level and one level of subdirectories,
        /// which covers both the flat fixture layout and the registry's
        /// one-design-per-subdirectory layout.
        folder: PathBuf,
        /// Also print the absolute paths of each design's files.
        #[arg(long)]
        paths: bool,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Command::Inventory { design } => inventory(&design),
        Command::Relax {
            design,
            config,
            set,
            save_config,
            reference,
            kl_template,
            save,
            write_dat,
            pdb,
        } => {
            // `--kl-template X` is exactly `--set kl_template_source=X`, appended
            // so an explicit `--set` of the same key still wins by position rather
            // than the two silently disagreeing.
            let mut set = set;
            if let Some(t) = &kl_template {
                set.insert(0, format!("kl_template_source={t}"));
            }
            relax(
                &design,
                config.as_deref(),
                &set,
                save_config.as_deref(),
                reference.as_deref(),
                save.as_deref(),
                write_dat.as_deref(),
                pdb.as_deref(),
            )
        }
        Command::ExportPdb {
            design,
            out,
            config,
            set,
            reference,
            built,
        } => export_pdb(
            &design,
            &out,
            config.as_deref(),
            &set,
            reference.as_deref(),
            if built {
                Geometry::Built
            } else {
                Geometry::Relaxed
            },
        ),
        Command::Report { run } => report_from_run(&run),
        Command::Ab {
            design,
            config,
            set,
            reference,
            expect,
        } => ab(
            &design,
            config.as_deref(),
            &set,
            reference.as_deref(),
            expect.as_deref(),
        ),
        Command::Discover { folder, paths } => discover(&folder, paths),
    }
}

/// Scan a folder and print what is in it.
///
/// Every design in a folder, with the KL template each will actually resolve to.
///
/// **No design "needs a reference" any more (Phase 9).** This command used to
/// carry a reference-needed column because three of the nine registry designs
/// failed `build_case` with "no formed KL available for a template" unless
/// `--reference` supplied an undeformed sibling. The baked 3HT motif is now the
/// terminal fallback, so all three fold as they are and the column would be
/// false. What replaces it is provenance: which motif each design resolves to,
/// its own closed loop or the built-in default.
fn discover(folder: &Path, show_paths: bool) -> Result<()> {
    let scan = rnatwine_run::discover::scan(folder);
    println!("folder            {}", scan.root.display());
    println!(
        "directories       {} (this one plus one level of subdirectories)",
        scan.dirs_scanned
    );
    println!("designs found     {}", scan.designs.len());
    println!("incomplete        {}", scan.incomplete.len());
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
                // NO ROUTES TO CHOOSE FROM — Phase 9. This used to print two
                // alternatives (a deposited template, or a coarse one from a sibling
                // the user picks) because neither was a default and the design would
                // not otherwise build. It builds now: the baked 3HT motif is the
                // fallback, so the ordinary command needs no flags at all.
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
                        d.references
                            .iter()
                            .map(|c| c.name.as_str())
                            .collect::<Vec<_>>()
                            .join(", ")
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
        // "a motif of their own" is NOT the same as `Ready` any more. Every readable
        // design is `Ready`; the ones on the baked default have no motif of their
        // own, and counting them here would have said "9 with a motif of their own,
        // 3 on the baked default" out of nine designs.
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
            needing
                .iter()
                .map(|d| d.name.as_str())
                .collect::<Vec<_>>()
                .join(", ")
        );
        println!(
            "                  every one folds as-is on the baked 3HT motif — no --reference \
             and no --kl-template needed."
        );
    }
    println!(
        "                  A design's OWN closed loop always wins over the baked default: \
         five registry designs have one, and their motifs differ from 3HT's by up to \
         3.4e-03 nm."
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
        // `Flags::adopted()` is `configs/adopted.toml`'s [flags] block, and a
        // test in `rnatwine-core` asserts the shipped file parses to exactly
        // this. `Flags::default()` alone is NOT the adopted physics.
        None => Flags::adopted(),
    };
    apply_overrides(base, set)
}

/// Apply `key=value` overrides through the **real validated reader**.
///
/// Not by matching on the key here. `Flags::from_toml` is the one place that
/// knows which keys exist, which are out of scope, and what type each takes; a
/// second `match` in the CLI would be a second answer to that question, and the
/// two would drift. So each override is parsed into a `toml::Value`, merged into
/// the base flags' own serialised table, and the whole table is read back —
/// which means `--set dovetail_braces=true` produces the same by-name refusal a
/// config file would, and `--set contact_mode=linear` the same out-of-scope
/// message.
///
/// The value is parsed as TOML, so `true`, `6`, `0.25`, `"quadratic"` and `none`
/// all mean what they mean in a config file. A bare word that is not valid TOML
/// is retried as a string, which is what makes `--set contact_mode=quadratic`
/// work without shell quoting.
fn apply_overrides(base: Flags, set: &[String]) -> Result<Flags> {
    if set.is_empty() {
        return Ok(base);
    }
    let mut table = base.to_toml_table();
    for item in set {
        let (key, raw) = item
            .split_once('=')
            .with_context(|| format!("--set {item:?} is not key=value"))?;
        let key = key.trim();
        let raw = raw.trim();
        // Parse as a TOML value. `x = <raw>` is the smallest document that
        // yields one.
        let parsed = format!("x = {raw}")
            .parse::<toml::Table>()
            .ok()
            .and_then(|t| t.get("x").cloned())
            // A bare word: `--set contact_mode=quadratic` without quotes.
            .unwrap_or_else(|| toml::Value::String(raw.to_string()));
        table.insert(key.to_string(), parsed);
    }
    let flags = Flags::from_toml(&table).map_err(|e| anyhow::anyhow!("{e}"))?;
    // The same non-finite screen the GUI applies. TOML carries `nan` and `inf`
    // and the reader type-checks rather than range-checks, so `--set
    // k_stack_scale=nan` would otherwise be accepted and poison every energy in
    // the run silently. Measured: `cargo run --example nonfinite_probe`.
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

/// One line naming the parameter set a run is using.
///
/// Printed by every subcommand that solves, so a report can never be mistaken
/// for an adopted-path result when it is not one.
fn print_arm(flags: &Flags) {
    println!(
        "parameters        {}",
        rnatwine_run::knobs::arm_label(flags)
    );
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
    let pairs = read_mutual_traps(&f.forces)?;
    let pk = read_pseudoknots(&f.txt)?;
    let pos = cfg.pos_nm();
    let es = classify_edges_default(&cfg.com, &pairs);
    // The placeholder-aware reader: every design in this registry carries N/K
    // placeholders, and the plain reader returns [] for all of them silently.
    let seq = f
        .top
        .as_ref()
        .map(read_sequence_with_placeholders)
        .unwrap_or_default();

    let bkls = pk
        .structure
        .as_deref()
        .map(|s| detect_bkls(s, &pk.kissing_loops, MIN_BP, Some(&pos)))
        .unwrap_or_default();
    let undeclared: Vec<_> = bkls.iter().filter(|b| !b.declared).collect();

    println!("design            {}", f.name);
    println!("n_nt              {}", cfg.n());
    println!("box               {:?}", cfg.box_size);
    println!("pairs             {}", pairs.len());
    println!("backbone          {}", es.count(EdgeClass::Backbone));
    let n_cx = es.count(EdgeClass::Crossov);
    if n_cx == 0 {
        // Never a bare 0 — see the module docs.
        println!(
            "crossovers        0   [CAVEAT: CROSSOVER_THRESHOLD_OXU = 1.2 oU classifies none. \
             On Nanopore_8H_bKL its 56 genuine crossovers sit at 1.1872 oU and are all read as \
             backbone — a reproduced upstream defect, not a property of the design.]"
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
    println!("declared KLs      {}", pk.kissing_loops.len());
    println!("half-declared     {}", pk.incomplete.len());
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

// ── relax ────────────────────────────────────────────────────────────────────

#[allow(clippy::too_many_arguments)]
fn relax(
    design: &Path,
    config: Option<&Path>,
    set: &[String],
    save_config: Option<&Path>,
    reference: Option<&Path>,
    save: Option<&Path>,
    write_dat: Option<&Path>,
    pdb: Option<&Path>,
) -> Result<()> {
    let files = DesignFiles::discover(design)?;
    let flags = load_flags(config, set)?;
    let refs = reference_pair(reference)?;

    print_arm(&flags);

    let solved = session::solve_blocking(&files, &flags, refs.as_ref(), None)?
        .context("the solve was cancelled, which cannot happen without an observer")?;

    print_report(&files.name, &solved.report, solved.build_s, solved.solve_s);
    print_assembly_extras(&solved.state);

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
        session::write_relaxed_dat(&solved, p)?;
        println!("relaxed .dat      {}", p.display());
    }
    if let Some(p) = pdb {
        let e = session::export_pdb(&files, &solved.case, &solved.pos, &solved.flags, p)?;
        println!("\nPDB export ({})", p.display());
        println!("  {}", e.line());
    }
    Ok(())
}

// ── ab ───────────────────────────────────────────────────────────────────────

/// Solve one design under two parameter sets and print the comparison.
///
/// Both arms are solved in this process, from the same `DesignFiles` and the
/// same reference, so the only difference between them is the flags. The
/// comparison itself is `rnatwine_run::history::compare`, which is
/// `analysis::ab` plus the termination and flag pairing — the same code the app
/// shows, so a table printed here and a table on screen cannot disagree.
fn ab(
    design: &Path,
    config: Option<&Path>,
    set: &[String],
    reference: Option<&Path>,
    expect: Option<&str>,
) -> Result<()> {
    use rnatwine_run::history::{compare, Entry};
    use rnatwine_run::knobs;

    let files = DesignFiles::discover(design)?;
    let refs = reference_pair(reference)?;
    let base = load_flags(config, &[])?;
    let changed = apply_overrides(base.clone(), set)?;

    if changed == base {
        bail!("--set produced no change; there is nothing to compare");
    }

    let solve_arm = |flags: &Flags| -> Result<Entry> {
        let s = session::solve_blocking(&files, flags, refs.as_ref(), None)?
            .context("cancelled without an observer")?;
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

fn export_pdb(
    design: &Path,
    out: &Path,
    config: Option<&Path>,
    set: &[String],
    reference: Option<&Path>,
    geometry: Geometry,
) -> Result<()> {
    // A run file short-circuits the solve entirely: rebuild the case from the
    // recorded paths, re-attach the recorded coordinates, export. This is the
    // whole point of the format — a picture must not cost a fold.
    if is_run_file(design) {
        let run = RunFile::load(design)?;
        let files = DesignFiles::discover(&run.dat)?;
        let case = rebuild_case(&files, &run.flags, run.reference.as_ref())?;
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
        // The run file records the flags the run was solved under; the export's
        // REMARK records come from those, not from whatever is on the command
        // line now.
        let e = session::export_pdb(&files, &case, pos, &run.flags, out)?;
        println!(
            "{} ({:?}, from a saved run — not re-solved)",
            files.name, geometry
        );
        print_arm(&run.flags);
        println!("  {}", e.line());
        return Ok(());
    }

    let files = DesignFiles::discover(design)?;
    let flags = load_flags(config, set)?;
    let refs = reference_pair(reference)?;
    print_arm(&flags);

    match geometry {
        Geometry::Built => {
            // No solve. `export_pdb` refuses a mismatched coordinate array, so
            // built and relaxed share one entry point safely.
            let case = rebuild_case(&files, &flags, refs.as_ref())?;
            let pos = case.pos_built.clone();
            let e = session::export_pdb(&files, &case, &pos, &flags, out)?;
            println!("{} (built geometry, not relaxed)", files.name);
            println!("  {}", e.line());
        }
        Geometry::Relaxed => {
            let solved = session::solve_blocking(&files, &flags, refs.as_ref(), None)?
                .context("cancelled without an observer")?;
            print_report(&files.name, &solved.report, solved.build_s, solved.solve_s);
            print_assembly_extras(&solved.state);
            let e = session::export_pdb(&files, &solved.case, &solved.pos, &solved.flags, out)?;
            println!("\nPDB export ({})", out.display());
            println!("  {}", e.line());
        }
    }
    Ok(())
}

fn is_run_file(p: &Path) -> bool {
    p.extension().is_some_and(|e| e == "rtrun")
}

fn rebuild_case(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
) -> Result<rnatwine_core::model::RelaxationCase> {
    let mut opts = rnatwine_core::model::build::CaseOptions::new();
    if let Some((rd, rt)) = reference {
        opts = opts.with_reference(rd.clone(), rt.clone());
    }
    opts.min_kl_bp = Some(flags.min_bp);
    rnatwine_core::model::build::build_case(&files.dat, &files.forces, &files.txt, &opts)
        .with_context(|| format!("build_case({})", files.name))
}

// ── report ───────────────────────────────────────────────────────────────────

fn report_from_run(run: &Path) -> Result<()> {
    let r = RunFile::load(run)?;
    let s = &r.summary;
    println!("design            {}  ({} nt)", r.design, s.n_nt);
    println!("saved from        {}", r.dat.display());
    println!();
    println!("energy            {:.6}", s.energy);
    println!(
        "termination       {}{}",
        s.termination,
        termination_caveat(&s.termination)
    );
    println!("iterations        {}", s.n_iter);
    println!("RMSD from built   {:.6} nm", s.rmsd_nm);
    println!("hard clashes      {} (< 0.45 nm)", s.n_clashes_045);
    println!("close contacts    {} (0.45-0.60 nm)", s.n_contacts_soft);
    println!("stacks disturbed  {}/{}", s.stacks.0, s.stacks.1);
    println!("solve time        {:.2} s", s.solve_s);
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
            if k.was_closed {
                "pre-closed"
            } else {
                "travelled"
            }
        );
    }
    Ok(())
}

fn termination_caveat(t: &str) -> &'static str {
    match t {
        "converged" => "",
        "iteration_cap" => "   [CAPPED — this is NOT converged; the run hit its iteration limit]",
        "abnormal" => "   [ABNORMAL — suspect whatever the energy says]",
        _ => "   [unrecognised label]",
    }
}

/// The four metrics plus termination, together. Never energy alone.
/// The two Phase 8 terms' delivered facts, printed only when they ran.
///
/// # Why the DELIVERED stiffness and not the requested one
///
/// The KL-diagonal boost is applied by matching edges on their stiffness VALUE,
/// and `K_KL_PHYSICAL` collides with a value one of the pipeline's own rescales
/// matches on. A boost applied in the wrong place therefore lands an order of
/// magnitude low while the flag still reads `4.0` — so a report that echoed the
/// request would show a healthy run either way. This reads back what arrived.
///
/// # Why the pose's convergence
///
/// `kl_formed_rest` derives the new weld rests from an iteratively relaxed FORMED
/// pose. A capped pose is not the formed geometry, so the rests then encode
/// something else; Python warns and continues at that point. Printed here for the
/// same reason `termination` is: a number produced from a capped intermediate must
/// not be read as one produced from a converged one.
fn print_assembly_extras(st: &rnatwine_core::pipeline::AssemblyState) {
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

fn print_report(name: &str, r: &RelaxationReport, build_s: f64, solve_s: f64) {
    println!("design            {}  ({} nt)", name, r.n_nt);
    println!("built in          {build_s:.2} s");
    println!("solved in         {solve_s:.2} s");
    println!();
    println!("energy            {:.6}", r.energy_final);
    println!(
        "termination       {}{}",
        r.termination.as_str(),
        termination_caveat(r.termination.as_str())
    );
    println!("iterations        {}", r.n_iter);
    println!(
        "RMSD from built   {:.6} nm  (max {:.6} nm)",
        r.rmsd_nm, r.max_disp_nm
    );
    println!("hard clashes      {} (< 0.45 nm)", r.n_clashes_045);
    println!(
        "close contacts    {} (0.45-0.60 nm)",
        r.clash_pairs.len().saturating_sub(r.n_clashes_045)
    );
    println!(
        "stacks disturbed  {}/{}  (worst rise change {:.6} nm)",
        r.stacks_disturbed, r.stacks_total, r.worst_rise_change_nm
    );
    if r.crossover_min_ang.is_nan() {
        println!(
            "crossover edges   none classified   [CROSSOVER_THRESHOLD_OXU = 1.2 oU; on \
             Nanopore_8H_bKL all 56 genuine crossovers sit at 1.1872 oU and are read as \
             backbone. Reproduced upstream defect.]"
        );
    } else {
        println!(
            "crossover edges   {:.3} - {:.3} A",
            r.crossover_min_ang, r.crossover_max_ang
        );
    }

    println!();
    println!(
        "KL formed         {}/{}   [a 5-degree TWIST-REGISTER test, not a distance test]",
        r.kl_formed_n(),
        r.kl_total()
    );
    // The split is printed rather than a single mean: 6HBC_prog's clasp loop
    // fails at 80.6 deg against its body loops' 17.2-17.3, and one mean over the
    // two describes neither.
    let sp = r.kl_split();
    if sp.pre_closed_total > 0 {
        println!(
            "  pre-closed      {}/{} formed",
            sp.pre_closed_formed, sp.pre_closed_total
        );
    }
    if sp.travelled_total > 0 {
        println!(
            "  travelled       {}/{} formed   [these had to MOVE, not merely re-register — \
             a different failure]",
            sp.travelled_formed, sp.travelled_total
        );
    }
    for k in &r.kl {
        println!(
            "  {:<8} gap {:>7.3} A   twist error {:>8.3} deg   {}   ({})",
            k.key,
            k.gap_ang,
            k.twist_error_deg,
            if k.formed { "formed " } else { "NOT reg" },
            if k.was_closed {
                "pre-closed"
            } else {
                "travelled"
            }
        );
    }
    if r.kl_formed_n() < r.kl_total() {
        println!(
            "  [Read gap AND twist together. A loop at ~10.03 A is in contact; it failed the \
             REGISTER test, not the distance test.]"
        );
    }
}

/// Unused today but kept because it is the shape a batch driver wants: the
/// report as one line.
#[allow(dead_code)]
fn one_line(name: &str, s: &Solved) -> String {
    let r = &s.report;
    format!(
        "{name}\tE={:.6}\t{}\tKL={}/{}\tclash={}\trmsd={:.6}\tstacks={}/{}",
        r.energy_final,
        r.termination.as_str(),
        r.kl_formed_n(),
        r.kl_total(),
        r.n_clashes_045,
        r.rmsd_nm,
        r.stacks_disturbed,
        r.stacks_total
    )
}
