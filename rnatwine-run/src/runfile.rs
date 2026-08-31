//! A solved run on disk: the Rust equivalent of the Python `.npz` run file.
//!
//! # Why this exists
//!
//! Re-solving a design to look at it again is a repeated, avoidable cost. The
//! fixture set is 0.1-2.9 s, which is tolerable; `build_case` plus the fold on a
//! 2960-nt design is not something to pay twice for a screenshot, and the
//! Python implementation takes ~10 min on a comparable design. A run file lets a
//! result be redrawn, re-exported and re-reported without touching the solver.
//!
//! # Format: a TOML header and a binary coordinate block, in one file
//!
//! ```text
//! RNATWINE-RUN 1\n
//! <header length in bytes, decimal>\n
//! <header: TOML>
//! <3 * n_nt little-endian f64: relaxed positions, nm>
//! <3 * n_nt little-endian f64: built positions, nm>
//! ```
//!
//! **The coordinates are raw IEEE-754 bytes, not decimal text, and that is the
//! load-bearing choice.** A relaxed structure written as decimal and read back
//! is not the structure that was solved: PORT_LOG's Phase 1 finding measured
//! `serde_json`'s default float parser disagreeing with a correctly-rounded one
//! on 9.6% of the reference literals, always by 1 ulp, and 1 ulp in a coordinate
//! propagates through `acos` near 1.0 to ~sqrt(eps) in a twist angle. A run file
//! that reloads to a *nearly* identical structure would report subtly different
//! metrics from the solve that produced it, and the difference would look like a
//! physics finding. Bytes round-trip exactly; [`RunFile::load`] asserts it.
//!
//! The header is TOML because the config block inside it is
//! [`rnatwine_core::config::Flags`]'s own schema, reloaded through the real
//! validated reader — see [`rnatwine_core::config::Flags::to_toml_table`].
//!
//! # What is NOT stored
//!
//! The `RelaxationCase` — the elastic model, the edges, the KL templates. It is
//! large, it is derived, and `build_case` reproduces it from the design files in
//! well under a second on every fixture (measured: 0.02-0.09 s). The run file
//! stores the design's **paths** and the coordinates; loading rebuilds the case
//! and re-attaches the stored positions. That also means a run file cannot go
//! stale against a changed physics term while claiming otherwise: the case is
//! always current, and only the coordinates are historical.
//!
//! The stored report is therefore a **record of what the solve found**, not a
//! recomputation. [`RunFile::load`] does not re-score; a caller that wants the
//! metrics recomputed against the rebuilt case calls `check` itself, and the two
//! can then be compared — which is the useful thing to be able to do.

use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Context, Result};
use rnatwine_core::analysis::report::RelaxationReport;
use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;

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
    /// Relaxed coordinates, nm.
    pub pos: Positions,
    /// Built coordinates, nm — stored so the built-overlay and the RMSD are
    /// available without rebuilding the case.
    pub pos_built: Positions,
    /// What the solve reported.
    pub summary: Summary,
}

/// The metrics a run carries, as saved.
///
/// **All four report metrics plus the termination label, never energy alone.**
/// A low energy with 60 clashes is not a good structure, and a `RunFile` that
/// stored only the energy would let a caller display exactly that.
#[derive(Debug, Clone, PartialEq)]
pub struct Summary {
    /// Nucleotides.
    pub n_nt: usize,
    /// Final energy.
    pub energy: f64,
    /// `converged` | `iteration_cap` | `abnormal` — a caveat, not a success flag.
    pub termination: String,
    /// Iterations.
    pub n_iter: usize,
    /// Kissing loops that passed the 5-degree twist-register test, over the
    /// total. **Never displayed alone** — see `kl_detail`.
    pub kl_formed: (usize, usize),
    /// Per-loop gap and twist error, so the boolean is never the only thing
    /// available to a reader of this file.
    pub kl_detail: Vec<KlRow>,
    /// Contacts under 0.45 nm.
    pub n_clashes_045: usize,
    /// Contacts under 0.60 nm, minus the hard ones.
    pub n_contacts_soft: usize,
    /// Kabsch-aligned RMSD from built, nm.
    pub rmsd_nm: f64,
    /// Stacks whose rise moved beyond tolerance, over the total.
    pub stacks: (usize, usize),
    /// Wall time of the solve, seconds.
    pub solve_s: f64,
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
    /// Build from a report.
    #[must_use]
    pub fn from_report(r: &RelaxationReport, solve_s: f64) -> Self {
        Self {
            n_nt: r.n_nt,
            energy: r.energy_final,
            termination: r.termination.as_str().to_string(),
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
            rmsd_nm: r.rmsd_nm,
            stacks: (r.stacks_disturbed, r.stacks_total),
            solve_s,
        }
    }
}

impl RunFile {
    /// Write to `path`.
    ///
    /// # Errors
    /// Filesystem failures, and a coordinate-count disagreement between the two
    /// position arrays.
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
    /// # Errors
    /// Filesystem failures, an unrecognised magic or version, a truncated
    /// coordinate block, or a header that does not parse against the real config
    /// schema.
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
            Ok(String::from_utf8_lossy(&raw[start..end])
                .trim_end()
                .to_string())
        };

        let magic = next_line(&mut cursor)?;
        if magic != MAGIC {
            bail!(
                "not an RNAtwine run file, or a version this build does not know: \
                 found {magic:?}, expected {MAGIC:?}"
            );
        }
        let n_header: usize = next_line(&mut cursor)?
            .parse()
            .context("the header length line is not a number")?;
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

        Ok(Self {
            pos,
            pos_built,
            ..this
        })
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
        t.insert(
            "flags".into(),
            toml::Value::Table(self.flags.to_toml_table()),
        );

        let m = &self.summary;
        let mut sum = toml::Table::new();
        #[allow(clippy::cast_possible_wrap)]
        let i = |v: usize| toml::Value::Integer(v as i64);
        sum.insert("n_nt".into(), i(m.n_nt));
        sum.insert("energy".into(), toml::Value::Float(m.energy));
        sum.insert("termination".into(), s(&m.termination));
        sum.insert("n_iter".into(), i(m.n_iter));
        sum.insert("kl_formed".into(), i(m.kl_formed.0));
        sum.insert("kl_total".into(), i(m.kl_formed.1));
        sum.insert("n_clashes_045".into(), i(m.n_clashes_045));
        sum.insert("n_contacts_soft".into(), i(m.n_contacts_soft));
        sum.insert("rmsd_nm".into(), toml::Value::Float(m.rmsd_nm));
        sum.insert("stacks_disturbed".into(), i(m.stacks.0));
        sum.insert("stacks_total".into(), i(m.stacks.1));
        sum.insert("solve_s".into(), toml::Value::Float(m.solve_s));
        let rows: Vec<toml::Value> = m
            .kl_detail
            .iter()
            .map(|k| {
                let mut r = toml::Table::new();
                r.insert("key".into(), s(&k.key));
                r.insert("gap_ang".into(), toml::Value::Float(k.gap_ang));
                r.insert(
                    "twist_error_deg".into(),
                    toml::Value::Float(k.twist_error_deg),
                );
                r.insert("formed".into(), toml::Value::Boolean(k.formed));
                r.insert("was_closed".into(), toml::Value::Boolean(k.was_closed));
                toml::Value::Table(r)
            })
            .collect();
        sum.insert("kl".into(), toml::Value::Array(rows));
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
            // A half-present reference pair is refused rather than dropped: a
            // design solved with a borrowed KL template and reloaded without one
            // gets a DIFFERENT template and therefore different physics.
            (None, None) => None,
            _ => bail!("run header names one of reference_dat/reference_txt but not the other"),
        };

        let flags = Flags::from_toml(sect("flags")?)
            .map_err(|e| anyhow!("run header's [flags] is not a valid config: {e}"))?;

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
                            formed: r
                                .get("formed")
                                .and_then(toml::Value::as_bool)
                                .unwrap_or(false),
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

        let summary = Summary {
            n_nt: get_i(s, "n_nt")?,
            energy: get_f(s, "energy")?,
            termination: get_str(s, "termination")?,
            n_iter: get_i(s, "n_iter")?,
            kl_formed: (get_i(s, "kl_formed")?, get_i(s, "kl_total")?),
            kl_detail,
            n_clashes_045: get_i(s, "n_clashes_045")?,
            n_contacts_soft: get_i(s, "n_contacts_soft")?,
            rmsd_nm: get_f(s, "rmsd_nm")?,
            stacks: (get_i(s, "stacks_disturbed")?, get_i(s, "stacks_total")?),
            solve_s: get_f(s, "solve_s")?,
        };

        Ok(Self {
            design: get_str(d, "name")?,
            dat: PathBuf::from(get_str(d, "dat")?),
            forces: PathBuf::from(get_str(d, "forces")?),
            txt: PathBuf::from(get_str(d, "txt")?),
            reference,
            flags,
            // Filled by `load` from the binary block.
            pos: Positions::from_rows(&[]),
            pos_built: Positions::from_rows(&[]),
            summary,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> RunFile {
        // Coordinates chosen to be hostile to a decimal round trip: values whose
        // shortest decimal representation is long, and a subnormal-adjacent one.
        let pos = Positions::from_rows(&[
            [0.1 + 0.2, 1.0 / 3.0, std::f64::consts::PI],
            [-1.234_567_890_123_456_7e-3, 9.876_543_210_987_654e2, 1e-300],
        ]);
        let built = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]]);
        RunFile {
            design: "sample".into(),
            dat: PathBuf::from("/d/sample.dat"),
            forces: PathBuf::from("/d/sample_forces.txt"),
            txt: PathBuf::from("/d/sample.txt"),
            reference: Some((PathBuf::from("/d/ref.dat"), PathBuf::from("/d/ref.txt"))),
            flags: Flags::adopted(),
            pos,
            pos_built: built,
            summary: Summary {
                n_nt: 2,
                energy: 4571.573_056,
                termination: "abnormal".into(),
                n_iter: 6609,
                kl_formed: (0, 5),
                kl_detail: vec![
                    KlRow {
                        key: "0_1".into(),
                        gap_ang: 10.031,
                        twist_error_deg: 17.283,
                        formed: false,
                        was_closed: true,
                    },
                    KlRow {
                        key: "0_5".into(),
                        gap_ang: 9.780,
                        twist_error_deg: 80.612,
                        formed: false,
                        was_closed: false,
                    },
                ],
                n_clashes_045: 1,
                n_contacts_soft: 7,
                rmsd_nm: 0.916_181,
                stacks: (1, 32),
                solve_s: 1.3,
            },
        }
    }

    fn tmp(name: &str) -> PathBuf {
        std::env::temp_dir().join(format!("rnatwine_runfile_{name}.rtrun"))
    }

    #[test]
    fn coordinates_round_trip_bit_for_bit() {
        // The whole reason the block is binary. A decimal round trip that is
        // "accurate to 1e-15" would make a reloaded run report slightly
        // different metrics from the solve that produced it.
        let r = sample();
        let p = tmp("bits");
        r.save(&p).expect("save");
        let back = RunFile::load(&p).expect("load");
        for (a, b) in r.pos.as_slice().iter().zip(back.pos.as_slice()) {
            assert_eq!(a.to_bits(), b.to_bits(), "{a} != {b}");
        }
        for (a, b) in r.pos_built.as_slice().iter().zip(back.pos_built.as_slice()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn the_config_and_every_metric_survive_the_round_trip() {
        let r = sample();
        let p = tmp("meta");
        r.save(&p).expect("save");
        let back = RunFile::load(&p).expect("load");
        assert_eq!(back.design, r.design);
        assert_eq!(back.dat, r.dat);
        assert_eq!(back.reference, r.reference);
        // The flags come back through the real validated reader.
        assert_eq!(back.flags, r.flags);
        assert_eq!(back.summary, r.summary);
        // Termination is preserved as a caveat, not collapsed to a boolean.
        assert_eq!(back.summary.termination, "abnormal");
        // The two KL populations stay separate: 17.283 and 80.612, never a mean.
        assert_eq!(back.summary.kl_detail.len(), 2);
        assert!((back.summary.kl_detail[1].twist_error_deg - 80.612).abs() < 1e-12);
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn a_truncated_coordinate_block_is_refused_rather_than_read_short() {
        let r = sample();
        let p = tmp("trunc");
        r.save(&p).expect("save");
        let mut raw = std::fs::read(&p).expect("read");
        raw.truncate(raw.len() - 8);
        std::fs::write(&p, &raw).expect("write");
        let e = RunFile::load(&p).expect_err("must refuse");
        assert!(format!("{e}").contains("coordinate block"), "{e}");
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn a_foreign_file_is_refused_by_magic() {
        let p = tmp("foreign");
        std::fs::write(&p, b"NOT-A-RUN 9\n3\nabc").expect("write");
        let e = RunFile::load(&p).expect_err("must refuse");
        assert!(format!("{e}").contains("run file"), "{e}");
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn a_half_present_reference_pair_is_refused() {
        // A design that borrowed a KL template and reloads without one gets a
        // DIFFERENT template and therefore different physics — silently. So a
        // header naming one half of the pair must be refused, not half-honoured.
        //
        // The header is manipulated as a `toml::Table` rather than by patching
        // the written file: the file is part text and part raw f64 bytes, so a
        // string edit on it is not a well-defined operation.
        let r = sample();
        let mut header = r.header_toml();
        header
            .get_mut("design")
            .and_then(toml::Value::as_table_mut)
            .expect("[design]")
            .remove("reference_txt");
        let e = RunFile::from_header(&header).expect_err("must refuse a half-present reference");
        let m = format!("{e}");
        assert!(m.contains("reference_dat"), "{m}");

        // The other half, symmetrically.
        let mut header = r.header_toml();
        header
            .get_mut("design")
            .and_then(toml::Value::as_table_mut)
            .expect("[design]")
            .remove("reference_dat");
        assert!(RunFile::from_header(&header).is_err());

        // Both absent is the normal case for a design with its own template.
        let mut header = r.header_toml();
        let d = header
            .get_mut("design")
            .and_then(toml::Value::as_table_mut)
            .expect("[design]");
        d.remove("reference_dat");
        d.remove("reference_txt");
        let ok = RunFile::from_header(&header).expect("no reference at all is fine");
        assert_eq!(ok.reference, None);
    }

    #[test]
    fn a_header_whose_flags_are_not_a_valid_config_is_refused() {
        // The run file reloads config through the real validated reader, so a
        // header carrying an out-of-scope flag must fail exactly as a config
        // file would rather than being accepted as a near-miss.
        let r = sample();
        let mut header = r.header_toml();
        header
            .get_mut("flags")
            .and_then(toml::Value::as_table_mut)
            .expect("[flags]")
            .insert("dovetail_braces".into(), toml::Value::Boolean(false));
        let e = RunFile::from_header(&header).expect_err("must refuse");
        assert!(format!("{e}").contains("dovetail_braces"), "{e}");
    }
}
