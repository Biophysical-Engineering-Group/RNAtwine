//! A solved run on disk: a TOML header, then two little-endian f64 coordinate blocks.
//!
//! Coordinates are raw IEEE-754 bytes, not decimal text: a decimal round trip can
//! shift a coordinate by 1 ulp, which reaches ~sqrt(eps) in a twist angle.
//! [`RunFile::load`] asserts an exact round trip, rebuilds the case from the design
//! files, and does not re-score the stored report. An assembly's run carries its `[assembly]`
//! and its given loop roles, so the case it rebuilds is the one the run solved.
//!
//! Long-form notes: docs/app.md

use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Context, Result};
use rnatwine_core::analysis::report::RelaxationReport;
use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::assembly::AssemblySpec;
use rnatwine_core::model::loop_roles::Roles;

/// Magic line. The version is bumped when the layout changes; a reader that
/// finds a version it does not know refuses rather than misreading a block.
pub const MAGIC: &str = "RNATWINE-RUN 1";

/// A saved solve.
#[derive(Debug, Clone)]
pub struct RunFile {
    /// Design name, for display.
    pub design: String,
    /// The design's `.dat`, so the case can be rebuilt.
    pub dat: PathBuf,
    /// The design's `_forces.txt`.
    pub forces: PathBuf,
    /// The design's `.txt`.
    pub txt: PathBuf,
    /// Reference `.dat` / `.txt`, when the design borrowed a KL template.
    pub reference: Option<(PathBuf, PathBuf)>,
    /// The flags the solve ran under.
    pub flags: Flags,
    /// The `[assembly]` the solve built, with the junction state it kept; `None` for one copy
    /// and in files written before assemblies were recorded.
    pub assembly: Option<AssemblySpec>,
    /// The loop roles given for the run (a config's `[loops]`, `--role`); `None` when none were.
    pub roles: Option<Roles>,
    /// The loops the phase gate of the run's first solve held to rungs, by key (`[gate] held`):
    /// the schedule's record. The final solve carries every cage whole, and a score builds that.
    /// `None` in files written before it was recorded.
    pub phase_held: Option<Vec<String>>,
    /// A supplied start already at a minimum of the run's final model, so the schedule was not
    /// run (`[gate] start_grad_inf_pn`, `start_stop_pn`, `skipped`); `None` otherwise and in
    /// files written before it was recorded.
    pub start_at_minimum: Option<StartAtMinimum>,
    /// Relaxed coordinates, nm.
    pub pos: Positions,
    /// Built coordinates, nm — stored so the built-overlay and the RMSD are
    /// available without rebuilding the case.
    pub pos_built: Positions,
    /// What the solve reported.
    pub summary: Summary,
}

/// The `[assembly]` a score of this run's coordinates builds, and a line saying which junction
/// state it takes. `from_config` is the score's own (`--config`): its `[[assembly.pivot]]`
/// wins when it names one; without, the state the run kept is taken when the config's
/// copies and joins are the run's; with no `[assembly]` at all, the run's whole one is.
#[must_use]
pub fn assembly_for_score(
    from_config: Option<AssemblySpec>,
    run: Option<&AssemblySpec>,
) -> (Option<AssemblySpec>, Option<String>) {
    let describe = |p: &[rnatwine_core::model::junction_state::JunctionPivot]| {
        p.iter().map(|j| format!("{:?} {:+}", j.steps, j.turn)).collect::<Vec<_>>().join(", ")
    };
    match (from_config, run) {
        (None, None) => (None, None),
        (Some(c), None) => (Some(c), None),
        (None, Some(r)) => {
            let line = if r.pivots.is_empty() {
                "the run file's [assembly], drawn state (the state it kept)".to_string()
            } else {
                format!("the run file's [assembly] and the state it kept: {}", describe(&r.pivots))
            };
            (Some(r.clone()), Some(line))
        }
        (Some(c), Some(r)) => {
            if !c.pivots.is_empty() {
                let line = format!("the config's [[assembly.pivot]]: {}", describe(&c.pivots));
                return (Some(c), Some(line));
            }
            let canon = |s: &AssemblySpec| {
                let mut s = s.clone();
                s.sort_joins();
                (s.copies, s.joins)
            };
            if canon(&c) != canon(r) {
                let line = "drawn state: the config's copies or joins are not the run's, so the \
                            state the run kept is not taken"
                    .to_string();
                return (Some(c), Some(line));
            }
            if r.pivots.is_empty() {
                return (Some(c), Some("drawn state, the state the run kept".to_string()));
            }
            let line =
                format!("the state the run kept (from the run file): {}", describe(&r.pivots));
            (Some(AssemblySpec { pivots: r.pivots.clone(), ..c }), Some(line))
        }
    }
}

/// A supplied start whose gradient under the run's final model (every cage whole, the model
/// a score evaluates) was within the solver's gradient stop, so only the final relax ran from
/// it, without its start-up stages.
#[derive(Debug, Clone, PartialEq)]
pub struct StartAtMinimum {
    /// The start's gradient, inf-norm over every coordinate, pN.
    pub grad_inf_pn: f64,
    /// The threshold it was within (`lbfgs::GRAD_STOP_PN`), pN.
    pub stop_pn: f64,
    /// The stages the run's schedule would otherwise have run, in order.
    pub skipped: Vec<String>,
}

/// The metrics a run carries, as saved.
///
/// All four report metrics plus the termination label are stored, never energy alone.
#[derive(Debug, Clone, PartialEq)]
pub struct Summary {
    /// Nucleotides.
    pub n_nt: usize,
    /// Final energy.
    pub energy: f64,
    /// `converged` | `iteration_cap` | `settled` | `stalled` | `abnormal` — a caveat, not a
    /// success flag.
    /// `converged` is the gradient stop; files written before it may carry a `converged` that
    /// [`Summary::stalled`] qualifies.
    pub termination: String,
    /// The `stalled` label (see `RelaxResult::stalled`); in older files, a `converged` that
    /// stalled on the function-reduction test. Absent in older files: read as `false`.
    pub stalled: bool,
    /// Final over starting gradient norm; `NaN` in older files.
    pub grad_ratio: f64,
    /// The final gradient's infinity norm, pN, which decides the label; `NaN` in older files.
    pub grad_inf_pn: f64,
    /// Iterations.
    pub n_iter: usize,
    /// Kissing loops that passed the 5-degree twist-register test, over the
    /// total. Never displayed alone — see `kl_detail`.
    pub kl_formed: (usize, usize),
    /// Per-loop gap and twist error.
    pub kl_detail: Vec<KlRow>,
    /// Contacts under 0.45 nm.
    pub n_clashes_045: usize,
    /// Contacts under 0.60 nm, minus the hard ones.
    pub n_contacts_soft: usize,
    /// Records held at a conditioning barrier, per term (weight below 1); `None` in files
    /// written before the count existed.
    pub barriers: Option<Vec<BarrierRow>>,
    /// Kabsch-aligned RMSD from built, nm.
    pub rmsd_nm: f64,
    /// Stacks whose rise moved beyond tolerance, over the total.
    pub stacks: (usize, usize),
    /// Stems whose net twist moved by more than half a turn; `None` in files written
    /// before the count existed.
    pub winding_defects: Option<usize>,
    /// Wall time of the solve, seconds.
    pub solve_s: f64,
    /// Stiffness-ramp stages taken before the final relax, in order; empty when the
    /// ramp did not run.
    pub ramp: Vec<RampRow>,
}

/// One term's records at a conditioning barrier, as saved
/// ([`rnatwine_core::solve::barrier::BarrierCount`]).
#[derive(Debug, Clone, PartialEq)]
pub struct BarrierRow {
    /// The term's slot name.
    pub term: String,
    /// Records with a weight below 1.
    pub n: usize,
    /// The reading lowest against its band's top, its value and the top.
    pub quantity: String,
    pub reading: f64,
    pub top: f64,
}

impl BarrierRow {
    /// The report's rows.
    #[must_use]
    pub fn from_counts(b: &[rnatwine_core::solve::barrier::BarrierCount]) -> Vec<Self> {
        b.iter()
            .map(|x| Self {
                term: x.term.to_string(),
                n: x.n,
                quantity: x.quantity.to_string(),
                reading: x.reading,
                top: x.top,
            })
            .collect()
    }

    /// The report line for saved rows, as [`rnatwine_core::solve::barrier::line`] prints it.
    #[must_use]
    pub fn line(rows: &[Self]) -> String {
        let n: usize = rows.iter().map(|x| x.n).sum();
        if rows.is_empty() {
            return "0 records with W < 1".to_string();
        }
        let parts: Vec<String> = rows
            .iter()
            .map(|x| {
                format!("{}: {}, {} {:.4} vs {:.4}", x.term, x.n, x.quantity, x.reading, x.top)
            })
            .collect();
        format!("{n} record(s) with W < 1 ({})", parts.join("; "))
    }
}

/// One stiffness-ramp stage, as saved.
#[derive(Debug, Clone, PartialEq)]
pub struct RampRow {
    /// Stiffness scale on the cage edges.
    pub scale: f64,
    /// Iterations the stage took.
    pub n_iter: usize,
    /// Energy at the stage's end, under the scaled stiffness.
    pub energy: f64,
    /// How the stage's relax ended.
    pub termination: String,
}

impl RampRow {
    /// From the solver's own record.
    #[must_use]
    pub fn from_stage(s: &rnatwine_core::solve::cageramp::RampStage) -> Self {
        Self {
            scale: s.scale,
            n_iter: s.n_iter,
            energy: s.energy,
            termination: s.termination.as_str().to_string(),
        }
    }
}

/// One kissing loop, as saved.
#[derive(Debug, Clone, PartialEq)]
pub struct KlRow {
    /// Assignment key.
    pub key: String,
    /// Mean rung gap, Angstrom.
    pub gap_ang: f64,
    /// RMS twist-register error, degrees.
    pub twist_error_deg: f64,
    /// Whether the register test passed.
    pub formed: bool,
    /// Whether the loop was already paired at build.
    pub was_closed: bool,
}

impl Summary {
    /// The termination label with the stall qualifier when it applies.
    #[must_use]
    pub fn termination_label(&self) -> String {
        if self.stalled && self.termination == "converged" {
            format!("{} (stalled: grad ratio {:.1e})", self.termination, self.grad_ratio)
        } else {
            self.termination.clone()
        }
    }

    /// Build from a report.
    #[must_use]
    pub fn from_report(r: &RelaxationReport, solve_s: f64) -> Self {
        Self {
            n_nt: r.n_nt,
            energy: r.energy_final,
            termination: r.termination.as_str().to_string(),
            stalled: r.stalled,
            grad_ratio: r.grad_ratio,
            grad_inf_pn: r.grad_inf_pn,
            n_iter: r.n_iter,
            kl_formed: (r.kl_formed_n(), r.kl_total()),
            kl_detail: r
                .kl
                .iter()
                .map(|k| KlRow {
                    key: k.key.clone(),
                    gap_ang: k.gap_ang,
                    twist_error_deg: k.twist_error_deg,
                    formed: k.formed,
                    was_closed: k.was_closed,
                })
                .collect(),
            n_clashes_045: r.n_clashes_045,
            n_contacts_soft: r.clash_pairs.len().saturating_sub(r.n_clashes_045),
            barriers: Some(BarrierRow::from_counts(&r.barriers)),
            rmsd_nm: r.rmsd_nm,
            stacks: (r.stacks_disturbed, r.stacks_total),
            winding_defects: Some(r.winding_defects),
            solve_s,
            ramp: Vec::new(),
        }
    }
}

impl RunFile {
    /// Write to `path`.
    ///
    /// # Errors: filesystem failures, or a coordinate-count mismatch between the position arrays.
    pub fn save(&self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        if self.pos.len() != self.pos_built.len() {
            bail!(
                "relaxed has {} vertices and built has {} — these are not the same design",
                self.pos.len(),
                self.pos_built.len()
            );
        }
        let header = self.header_toml();
        let text = toml::to_string(&header).context("rendering the run header")?;
        let mut f =
            std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?;
        writeln!(f, "{MAGIC}")?;
        writeln!(f, "{}", text.len())?;
        f.write_all(text.as_bytes())?;
        for p in [&self.pos, &self.pos_built] {
            let mut buf = Vec::with_capacity(p.as_slice().len() * 8);
            for v in p.as_slice() {
                buf.extend_from_slice(&v.to_le_bytes());
            }
            f.write_all(&buf)?;
        }
        Ok(())
    }

    /// Read from `path`.
    ///
    /// # Errors: filesystem failures, bad magic/version, truncated data, or an invalid config header.
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let mut raw = Vec::new();
        std::fs::File::open(path)
            .with_context(|| format!("opening {}", path.display()))?
            .read_to_end(&mut raw)?;

        let mut cursor = 0usize;
        let next_line = |cursor: &mut usize| -> Result<String> {
            let start = *cursor;
            let end = raw[start..]
                .iter()
                .position(|&b| b == b'\n')
                .ok_or_else(|| anyhow!("truncated run file: no newline after byte {start}"))?
                + start;
            *cursor = end + 1;
            Ok(String::from_utf8_lossy(&raw[start..end]).trim_end().to_string())
        };

        let magic = next_line(&mut cursor)?;
        if magic != MAGIC {
            bail!(
                "not an RNAtwine run file, or a version this build does not know: \
                 found {magic:?}, expected {MAGIC:?}"
            );
        }
        let n_header: usize =
            next_line(&mut cursor)?.parse().context("the header length line is not a number")?;
        let header_end = cursor + n_header;
        if header_end > raw.len() {
            bail!(
                "truncated run file: header claims {n_header} bytes, {} remain",
                raw.len() - cursor
            );
        }
        let header: toml::Table = std::str::from_utf8(&raw[cursor..header_end])
            .context("the header is not UTF-8")?
            .parse()
            .context("the header is not valid TOML")?;
        cursor = header_end;

        let this = Self::from_header(&header)?;
        let n = this.summary.n_nt;
        let want = n * 3 * 8 * 2;
        if raw.len() - cursor != want {
            bail!(
                "coordinate block is {} bytes; a {n}-nucleotide design needs {want} \
                 (two arrays of 3 f64 per nucleotide)",
                raw.len() - cursor
            );
        }
        let read_block = |cursor: &mut usize| -> Positions {
            let mut v = Vec::with_capacity(n * 3);
            for _ in 0..n * 3 {
                let mut b = [0u8; 8];
                b.copy_from_slice(&raw[*cursor..*cursor + 8]);
                v.push(f64::from_le_bytes(b));
                *cursor += 8;
            }
            Positions::from_flat(v).expect("length is a multiple of 3 by construction")
        };
        let pos = read_block(&mut cursor);
        let pos_built = read_block(&mut cursor);

        Ok(Self { pos, pos_built, ..this })
    }

    fn header_toml(&self) -> toml::Table {
        let mut t = toml::Table::new();
        let s = |x: &str| toml::Value::String(x.to_string());
        let p = |x: &Path| toml::Value::String(x.display().to_string());

        let mut design = toml::Table::new();
        design.insert("name".into(), s(&self.design));
        design.insert("dat".into(), p(&self.dat));
        design.insert("forces".into(), p(&self.forces));
        design.insert("txt".into(), p(&self.txt));
        if let Some((rd, rt)) = &self.reference {
            design.insert("reference_dat".into(), p(rd));
            design.insert("reference_txt".into(), p(rt));
        }
        t.insert("design".into(), toml::Value::Table(design));
        t.insert("flags".into(), toml::Value::Table(self.flags.to_toml_table()));
        if let Some(a) = &self.assembly {
            t.insert("assembly".into(), toml::Value::Table(a.to_toml_table()));
        }
        if let Some(r) = &self.roles {
            t.insert(
                "loops".into(),
                toml::Value::Table(rnatwine_core::model::loop_roles::roles_to_toml(r)),
            );
        }
        if self.phase_held.is_some() || self.start_at_minimum.is_some() {
            let mut g = toml::Table::new();
            if let Some(h) = &self.phase_held {
                g.insert("held".into(), toml::Value::Array(h.iter().map(|k| s(k)).collect()));
            }
            if let Some(m) = &self.start_at_minimum {
                g.insert("start_grad_inf_pn".into(), toml::Value::Float(m.grad_inf_pn));
                g.insert("start_stop_pn".into(), toml::Value::Float(m.stop_pn));
                g.insert(
                    "skipped".into(),
                    toml::Value::Array(m.skipped.iter().map(|k| s(k)).collect()),
                );
            }
            t.insert("gate".into(), toml::Value::Table(g));
        }

        let m = &self.summary;
        let mut sum = toml::Table::new();
        #[allow(clippy::cast_possible_wrap)]
        let i = |v: usize| toml::Value::Integer(v as i64);
        sum.insert("n_nt".into(), i(m.n_nt));
        sum.insert("energy".into(), toml::Value::Float(m.energy));
        sum.insert("termination".into(), s(&m.termination));
        sum.insert("stalled".into(), toml::Value::Boolean(m.stalled));
        sum.insert("grad_ratio".into(), toml::Value::Float(m.grad_ratio));
        sum.insert("grad_inf_pn".into(), toml::Value::Float(m.grad_inf_pn));
        sum.insert("n_iter".into(), i(m.n_iter));
        sum.insert("kl_formed".into(), i(m.kl_formed.0));
        sum.insert("kl_total".into(), i(m.kl_formed.1));
        sum.insert("n_clashes_045".into(), i(m.n_clashes_045));
        sum.insert("n_contacts_soft".into(), i(m.n_contacts_soft));
        if let Some(b) = &m.barriers {
            sum.insert("n_barrier".into(), i(b.iter().map(|x| x.n).sum()));
            let rows: Vec<toml::Value> = b
                .iter()
                .map(|x| {
                    let mut r = toml::Table::new();
                    r.insert("term".into(), s(&x.term));
                    r.insert("n".into(), i(x.n));
                    r.insert("quantity".into(), s(&x.quantity));
                    r.insert("reading".into(), toml::Value::Float(x.reading));
                    r.insert("top".into(), toml::Value::Float(x.top));
                    toml::Value::Table(r)
                })
                .collect();
            sum.insert("barrier".into(), toml::Value::Array(rows));
        }
        sum.insert("rmsd_nm".into(), toml::Value::Float(m.rmsd_nm));
        sum.insert("stacks_disturbed".into(), i(m.stacks.0));
        sum.insert("stacks_total".into(), i(m.stacks.1));
        if let Some(w) = m.winding_defects {
            sum.insert("winding_defects".into(), i(w));
        }
        sum.insert("solve_s".into(), toml::Value::Float(m.solve_s));
        let rows: Vec<toml::Value> = m
            .kl_detail
            .iter()
            .map(|k| {
                let mut r = toml::Table::new();
                r.insert("key".into(), s(&k.key));
                r.insert("gap_ang".into(), toml::Value::Float(k.gap_ang));
                r.insert("twist_error_deg".into(), toml::Value::Float(k.twist_error_deg));
                r.insert("formed".into(), toml::Value::Boolean(k.formed));
                r.insert("was_closed".into(), toml::Value::Boolean(k.was_closed));
                toml::Value::Table(r)
            })
            .collect();
        sum.insert("kl".into(), toml::Value::Array(rows));
        let stages: Vec<toml::Value> = m
            .ramp
            .iter()
            .map(|st| {
                let mut r = toml::Table::new();
                r.insert("scale".into(), toml::Value::Float(st.scale));
                r.insert("n_iter".into(), i(st.n_iter));
                r.insert("energy".into(), toml::Value::Float(st.energy));
                r.insert("termination".into(), s(&st.termination));
                toml::Value::Table(r)
            })
            .collect();
        sum.insert("ramp".into(), toml::Value::Array(stages));
        t.insert("summary".into(), toml::Value::Table(sum));
        t
    }

    fn from_header(t: &toml::Table) -> Result<Self> {
        let sect = |k: &str| -> Result<&toml::Table> {
            t.get(k)
                .and_then(toml::Value::as_table)
                .ok_or_else(|| anyhow!("run header has no [{k}] section"))
        };
        let d = sect("design")?;
        let get_str = |tb: &toml::Table, k: &str| -> Result<String> {
            tb.get(k)
                .and_then(|v| v.as_str())
                .map(str::to_string)
                .ok_or_else(|| anyhow!("run header: {k:?} is missing or not a string"))
        };
        let get_i = |tb: &toml::Table, k: &str| -> Result<usize> {
            let v = tb
                .get(k)
                .and_then(toml::Value::as_integer)
                .ok_or_else(|| anyhow!("run header: {k:?} is missing or not an integer"))?;
            usize::try_from(v).map_err(|_| anyhow!("run header: {k:?} is negative"))
        };
        let get_f = |tb: &toml::Table, k: &str| -> Result<f64> {
            match tb.get(k) {
                Some(toml::Value::Float(x)) => Ok(*x),
                #[allow(clippy::cast_precision_loss)]
                Some(toml::Value::Integer(x)) => Ok(*x as f64),
                _ => Err(anyhow!("run header: {k:?} is missing or not a number")),
            }
        };

        let reference = match (d.get("reference_dat"), d.get("reference_txt")) {
            (Some(a), Some(b)) => Some((
                PathBuf::from(a.as_str().unwrap_or_default()),
                PathBuf::from(b.as_str().unwrap_or_default()),
            )),
            // A half-present reference pair is refused, not dropped: reloading without a KL template used at solve time silently changes the physics.
            (None, None) => None,
            _ => bail!("run header names one of reference_dat/reference_txt but not the other"),
        };

        // A saved run records every flag it ran with, including any since retired. The run
        // is a record, not a request: a retired flag is dropped here instead of refused,
        // so every run saved before its retirement still opens.
        let mut recorded = sect("flags")?.clone();
        for (name, _) in rnatwine_core::config::RETIRED_FLAGS {
            recorded.remove(name);
        }
        let flags = Flags::from_toml(&recorded)
            .map_err(|e| anyhow!("run header's [flags] is not a valid config: {e}"))?;
        // Read through the config file's own readers, so a recorded assembly the build would
        // refuse is refused here.
        let assembly = t
            .get("assembly")
            .map(|v| -> Result<AssemblySpec> {
                let at = v
                    .as_table()
                    .ok_or_else(|| anyhow!("run header's [assembly] is not a table"))?;
                AssemblySpec::from_toml(at)
                    .map_err(|e| anyhow!("run header's [assembly] does not read: {e}"))
            })
            .transpose()?;
        let roles = t
            .get("loops")
            .map(|v| -> Result<Roles> {
                let lt =
                    v.as_table().ok_or_else(|| anyhow!("run header's [loops] is not a table"))?;
                rnatwine_core::model::loop_roles::roles_from_toml(lt)
                    .map_err(|e| anyhow!("run header's [loops] does not read: {e}"))
            })
            .transpose()?;
        let phase_held = match t.get("gate").and_then(|g| g.get("held")) {
            None => None,
            Some(v) => Some(
                v.as_array()
                    .ok_or_else(|| anyhow!("run header's [gate] held is not a list"))?
                    .iter()
                    .map(|k| {
                        k.as_str()
                            .map(str::to_string)
                            .ok_or_else(|| anyhow!("run header's [gate] held names a non-string"))
                    })
                    .collect::<Result<Vec<_>>>()?,
            ),
        };
        let start_at_minimum = match t.get("gate").and_then(|g| g.get("start_grad_inf_pn")) {
            None => None,
            Some(v) => {
                let g = &t["gate"];
                let num = |v: &toml::Value, key: &str| {
                    v.as_float()
                        .or_else(|| v.as_integer().map(|i| i as f64))
                        .ok_or_else(|| anyhow!("run header's [gate] {key} is not a number"))
                };
                let stop = g.get("start_stop_pn").ok_or_else(|| {
                    anyhow!("run header's [gate] has start_grad_inf_pn without start_stop_pn")
                })?;
                let skipped = match g.get("skipped") {
                    None => Vec::new(),
                    Some(v) => v
                        .as_array()
                        .ok_or_else(|| anyhow!("run header's [gate] skipped is not a list"))?
                        .iter()
                        .map(|k| {
                            k.as_str().map(str::to_string).ok_or_else(|| {
                                anyhow!("run header's [gate] skipped names a non-string")
                            })
                        })
                        .collect::<Result<Vec<_>>>()?,
                };
                Some(StartAtMinimum {
                    grad_inf_pn: num(v, "start_grad_inf_pn")?,
                    stop_pn: num(stop, "start_stop_pn")?,
                    skipped,
                })
            }
        };

        let s = sect("summary")?;
        let kl_detail = s
            .get("kl")
            .and_then(toml::Value::as_array)
            .map(|rows| -> Result<Vec<KlRow>> {
                rows.iter()
                    .map(|v| {
                        let r = v
                            .as_table()
                            .ok_or_else(|| anyhow!("a [[summary.kl]] entry is not a table"))?;
                        Ok(KlRow {
                            key: get_str(r, "key")?,
                            gap_ang: get_f(r, "gap_ang")?,
                            twist_error_deg: get_f(r, "twist_error_deg")?,
                            formed: r.get("formed").and_then(toml::Value::as_bool).unwrap_or(false),
                            was_closed: r
                                .get("was_closed")
                                .and_then(toml::Value::as_bool)
                                .unwrap_or(false),
                        })
                    })
                    .collect()
            })
            .transpose()?
            .unwrap_or_default();
        // Absent in files written before the ramp existed: no stage ran.
        let ramp: Vec<RampRow> = s
            .get("ramp")
            .and_then(toml::Value::as_array)
            .map(|rows| {
                rows.iter()
                    .filter_map(toml::Value::as_table)
                    .map(|r| {
                        Ok(RampRow {
                            scale: get_f(r, "scale")?,
                            n_iter: get_i(r, "n_iter")?,
                            energy: get_f(r, "energy")?,
                            termination: get_str(r, "termination")?,
                        })
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .transpose()?
            .unwrap_or_default();

        let summary = Summary {
            n_nt: get_i(s, "n_nt")?,
            energy: get_f(s, "energy")?,
            termination: get_str(s, "termination")?,
            stalled: s.get("stalled").and_then(toml::Value::as_bool).unwrap_or(false),
            grad_ratio: s.get("grad_ratio").and_then(toml::Value::as_float).unwrap_or(f64::NAN),
            grad_inf_pn: s.get("grad_inf_pn").and_then(toml::Value::as_float).unwrap_or(f64::NAN),
            n_iter: get_i(s, "n_iter")?,
            kl_formed: (get_i(s, "kl_formed")?, get_i(s, "kl_total")?),
            kl_detail,
            n_clashes_045: get_i(s, "n_clashes_045")?,
            n_contacts_soft: get_i(s, "n_contacts_soft")?,
            // Absent in files written before the count existed.
            barriers: s
                .contains_key("n_barrier")
                .then(|| {
                    s.get("barrier")
                        .and_then(toml::Value::as_array)
                        .map_or(&[][..], Vec::as_slice)
                        .iter()
                        .filter_map(toml::Value::as_table)
                        .map(|r| {
                            Ok(BarrierRow {
                                term: get_str(r, "term")?,
                                n: get_i(r, "n")?,
                                quantity: get_str(r, "quantity")?,
                                reading: get_f(r, "reading")?,
                                top: get_f(r, "top")?,
                            })
                        })
                        .collect::<Result<Vec<_>>>()
                })
                .transpose()?,
            rmsd_nm: get_f(s, "rmsd_nm")?,
            stacks: (get_i(s, "stacks_disturbed")?, get_i(s, "stacks_total")?),
            winding_defects: s
                .contains_key("winding_defects")
                .then(|| get_i(s, "winding_defects"))
                .transpose()?,
            solve_s: get_f(s, "solve_s")?,
            ramp,
        };

        Ok(Self {
            design: get_str(d, "name")?,
            dat: PathBuf::from(get_str(d, "dat")?),
            forces: PathBuf::from(get_str(d, "forces")?),
            txt: PathBuf::from(get_str(d, "txt")?),
            reference,
            flags,
            assembly,
            roles,
            phase_held,
            start_at_minimum,
            // Filled by `load` from the binary block.
            pos: Positions::from_rows(&[]),
            pos_built: Positions::from_rows(&[]),
            summary,
        })
    }
}

#[cfg(test)]
#[path = "tests/runfile.rs"]
mod tests;
