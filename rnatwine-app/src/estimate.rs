//! How long a relax is expected to take, for the readout beside the Relax button. Three
//! sources, best first: earlier relaxes of the same setup on this computer; a law of time
//! against size, scaled by this computer's earlier relaxes of anything; the law alone. The
//! law was fitted to nine library designs of 91 to 1312 nucleotides, each relaxed once as a
//! single tile on one computer; their times lay within a factor of 1.81 of it. Times are
//! kept in a text file beside the preferences.
//!
//! Long-form notes: docs/app.md

use std::path::{Path, PathBuf};

/// The law: `BASE_S * nt^EXPONENT` seconds.
pub const BASE_S: f64 = 5.4e-4;
pub const EXPONENT: f64 = 1.56;
/// The factor either side of the law within which the fitted designs' times lay.
pub const SPREAD: f64 = 1.8;
/// The most times kept.
pub const KEPT: usize = 400;

/// One finished relax: the design, what was relaxed ("Relax tile", "Relax 6 copies"), the
/// nucleotides in it and the seconds it took from the click to the result.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub design: String,
    pub what: String,
    pub nt: usize,
    pub seconds: f64,
}

/// What to expect of a relax: the seconds, the range, and the earlier relaxes of the same
/// setup it rests on (0 when it rests on size alone).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Expect {
    pub seconds: f64,
    pub low: f64,
    pub high: f64,
    pub same: usize,
}

/// The law's time for `nt` nucleotides, seconds.
#[must_use]
pub fn by_size(nt: usize) -> f64 {
    BASE_S * (nt.max(1) as f64).powf(EXPONENT)
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

/// What to expect of relaxing `what` of `design`, `nt` nucleotides in all, given `records`.
#[must_use]
pub fn expect(design: &str, what: &str, nt: usize, records: &[Record]) -> Expect {
    let same: Vec<f64> = records
        .iter()
        .filter(|r| r.design == design && r.what == what && r.nt == nt)
        .map(|r| r.seconds)
        .collect();
    if !same.is_empty() {
        let (lo, hi) = same.iter().fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        let seconds = median(same.clone());
        return Expect {
            seconds,
            low: lo.min(seconds * 0.8),
            high: hi.max(seconds * 1.25),
            same: same.len(),
        };
    }
    // This computer against the one the law was fitted on.
    let ratios: Vec<f64> =
        records.iter().filter(|r| r.seconds > 0.0).map(|r| r.seconds / by_size(r.nt)).collect();
    let scale = if ratios.is_empty() { 1.0 } else { median(ratios).clamp(0.05, 20.0) };
    let seconds = scale * by_size(nt);
    Expect { seconds, low: seconds / SPREAD, high: seconds * SPREAD, same: 0 }
}

/// A duration in words, rounded as coarsely as an estimate deserves: "under 5 s", "25 s",
/// "2 min", "1 h 10 min".
#[must_use]
pub fn words(seconds: f64) -> String {
    let s = seconds.max(0.0);
    if s < 5.0 {
        "under 5 s".to_string()
    } else if s < 55.0 {
        format!("{} s", ((s / 5.0).round() * 5.0) as u64)
    } else if s < 600.0 {
        let half = (s / 30.0).round() / 2.0;
        if half.fract() == 0.0 {
            format!("{half:.0} min")
        } else {
            format!("{half:.1} min")
        }
    } else if s < 3570.0 {
        format!("{} min", (s / 60.0).round() as u64)
    } else {
        let m = (s / 600.0).round() as u64 * 10;
        match (m / 60, m % 60) {
            (h, 0) => format!("{h} h"),
            (h, m) => format!("{h} h {m} min"),
        }
    }
}

/// A duration as a clock: `0:42`, `12:05`, `1:02:10`.
#[must_use]
pub fn clock(seconds: f64) -> String {
    let s = seconds.max(0.0) as u64;
    if s < 3600 {
        format!("{}:{:02}", s / 60, s % 60)
    } else {
        format!("{}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60)
    }
}

/// The line under the bar while a relax runs: the time so far against the time expected.
#[must_use]
pub fn progress_line(elapsed: f64, e: &Expect) -> String {
    let usual = if e.same > 0 { "last time" } else { "expected" };
    if elapsed > e.high {
        format!("{} so far, longer than the {} {usual}", clock(elapsed), words(e.seconds))
    } else {
        format!("{} of about {}", clock(elapsed), words(e.seconds))
    }
}

/// The line beside the Relax button before a relax: what the wait will be.
#[must_use]
pub fn ahead_line(e: &Expect) -> String {
    match e.same {
        0 => format!("about {}", words(e.seconds)),
        _ => format!("about {}, as last time", words(e.seconds)),
    }
}

/// The times of this computer's finished relaxes.
#[derive(Debug, Default)]
pub struct Timings {
    pub records: Vec<Record>,
    path: Option<PathBuf>,
}

impl Timings {
    /// The times file beside the preferences file.
    #[must_use]
    pub fn path() -> Option<PathBuf> {
        crate::prefs::Prefs::path().map(|p| p.with_file_name("timings.tsv"))
    }

    /// Read the times kept at `path`; a missing or damaged file gives none, and a damaged
    /// line is passed over.
    #[must_use]
    pub fn load_from(path: Option<PathBuf>) -> Self {
        let text =
            path.as_deref().and_then(|p| std::fs::read_to_string(p).ok()).unwrap_or_default();
        let records = text
            .lines()
            .filter_map(|l| {
                let mut f = l.split('\t');
                let (design, what) = (f.next()?.to_string(), f.next()?.to_string());
                let (nt, seconds) = (f.next()?.parse().ok()?, f.next()?.parse::<f64>().ok()?);
                (seconds.is_finite() && seconds > 0.0).then_some(Record {
                    design,
                    what,
                    nt,
                    seconds,
                })
            })
            .collect();
        Self { records, path }
    }

    /// Keep one more time, and write the file; the oldest go once there are [`KEPT`].
    pub fn push(&mut self, r: Record) {
        self.records.push(r);
        if self.records.len() > KEPT {
            let extra = self.records.len() - KEPT;
            self.records.drain(..extra);
        }
        if let Some(p) = &self.path {
            let _ = self.save_to(p);
        }
    }

    fn save_to(&self, path: &Path) -> std::io::Result<()> {
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir)?;
        }
        let clean = |s: &str| s.replace(['\t', '\n'], " ");
        let text: String = self
            .records
            .iter()
            .map(|r| {
                format!("{}\t{}\t{}\t{:.2}\n", clean(&r.design), clean(&r.what), r.nt, r.seconds)
            })
            .collect();
        std::fs::write(path, text)
    }
}

#[cfg(test)]
#[path = "tests/estimate.rs"]
mod tests;
