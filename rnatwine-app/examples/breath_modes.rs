//! What the idle motion (Breathe) draws for a relaxed design: the softest kept modes, each
//! with its stiffness, its harmonic amplitude, the amplitude drawn (cut where a backbone step
//! would change too much), how many nucleotides it moves and each copy's share; and the
//! thermal spread the flexibility colours are drawn from.
//!
//! breath_modes <design .dat> [<setup .toml>]

use std::path::Path;
use std::time::Duration;

use rnatwine_app::session::{DesignFiles, SolveHandle, SolveOutcome};
use rnatwine_core::config::Flags;
use rnatwine_run::breathe::{reach, Breath, MIXED_MAX};

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() >= 2, "breath_modes <design .dat> [<setup .toml>]");
    let mut files = DesignFiles::discover(Path::new(&a[1]))?;
    let tile = files.sequence().len();
    let (flags, assembly) = match a.get(2) {
        Some(p) => {
            let cfg = rnatwine_run::setups::read_setup(Path::new(p))?;
            if cfg.loops.is_some() {
                files.roles = cfg.loops.clone();
            }
            (cfg.flags, cfg.assembly)
        }
        None => (Flags::adopted(), None),
    };
    let mut job = SolveHandle::spawn_assembled(files, flags, None, assembly);
    let s = loop {
        match job.poll() {
            Some(SolveOutcome::Done(s)) => break s,
            Some(_) => anyhow::bail!("the relax did not finish"),
            None => std::thread::sleep(Duration::from_millis(100)),
        }
    };
    let n = s.report.n_nt;
    let copies = if tile > 0 && n % tile == 0 { n / tile } else { 1 };
    println!("{n} nt, {copies} cop(ies) of {tile}; energy {:.4}", s.report.energy_final);
    let f = rnatwine_run::session::flexibility(s.case.model.clone(), &s.pos, copies)?;
    println!(
        "flexibility: {:.1} s, {} lowest modes searched, {} drawn",
        f.secs,
        f.searched,
        f.modes.len()
    );
    let mut r: Vec<f64> = f
        .spread
        .rmsf_nm
        .iter()
        .zip(&f.spread.undetermined)
        .filter(|(_, u)| !**u)
        .map(|(r, _)| *r)
        .collect();
    r.sort_by(f64::total_cmp);
    let q = |p: f64| r[((r.len() - 1) as f64 * p).round() as usize];
    let n_un = f.spread.undetermined.iter().filter(|u| **u).count();
    println!(
        "RMSF nm (determined): p2 {:.3} p10 {:.3} p50 {:.3} p90 {:.3} p98 {:.3} max {:.3}; {n_un} undetermined",
        q(0.02), q(0.1), q(0.5), q(0.9), q(0.98), q(1.0)
    );
    println!(
        "spread modes: {}",
        f.spread.modes.iter().map(|(l, c)| format!("{l:.2e}{c}")).collect::<Vec<_>>().join(" ")
    );
    // Backbone steps: consecutive nucleotides closer than a strand break.
    let p = |i: usize| s.pos.row(i);
    let d = |i: usize, j: usize| {
        let (a, b) = (p(i), p(j));
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    };
    let steps: Vec<(usize, usize)> =
        (1..n).filter(|&i| d(i - 1, i) < 0.9).map(|i| (i - 1, i)).collect();
    let b = Breath::default();
    println!(" mode  lambda pN/nm  thermal nm  drawn nm  cut   moved nt  max disp nm  copy shares");
    for (k, m) in f.modes.iter().take(usize::MAX).enumerate() {
        let w: Vec<f64> =
            (0..n).map(|i| (0..3).map(|c| m.vector[3 * i + c].powi(2)).sum()).collect();
        let tot: f64 = w.iter().sum();
        let pr = tot * tot / w.iter().map(|x| x * x).sum::<f64>();
        let thermal = (rnatwine_core::solve::modes::KT_PN_NM / m.lambda).sqrt();
        let drawn = b.amplitude(m, &steps);
        let maxd = w.iter().copied().fold(0.0, f64::max).sqrt() * drawn;
        let shares: Vec<String> = (0..copies)
            .map(|c| format!("{:.2}", w[c * tile..(c + 1) * tile].iter().sum::<f64>() / tot))
            .collect();
        println!(
            "{}{k:4}  {:11.3e}  {thermal:10.2}  {drawn:8.2}  {:4.2}  {pr:8.0}  {maxd:11.2}  {}",
            if k < MIXED_MAX { ' ' } else { '+' },
            m.lambda,
            drawn / (b.gain * thermal),
            shares.join(" ")
        );
        let _ = reach;
    }
    Ok(())
}
