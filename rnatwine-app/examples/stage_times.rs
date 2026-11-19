//! Seconds a relax spends in each stage, as the app's progress names them: a relax started as
//! the app starts one, its stage read 20 times a second. What the bar's shares are set from,
//! and how the bar runs: where it stands as each stage begins (followed as the app follows
//! it), and against the time gone by.
//!
//! stage_times <design .dat> [<setup .toml>]

use std::path::Path;
use std::time::{Duration, Instant};

use rnatwine_app::session::{DesignFiles, SolveHandle, SolveOutcome};
use rnatwine_core::config::Flags;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() >= 2, "stage_times <design .dat> [<setup .toml>]");
    let mut files = DesignFiles::discover(Path::new(&a[1]))?;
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
    let t0 = Instant::now();
    let (mut phase, mut since, mut bar_since) = (String::from("(starting)"), 0.0_f64, 0.0_f32);
    let mut rows: Vec<(String, f64, f32)> = Vec::new();
    // The bar as the app follows it: the stage's gauge from the gradient the stage began at,
    // the run's never back.
    let (mut stage, mut g0, mut within, mut bar) = (String::new(), 0.0_f64, 0.0_f32, 0.0_f32);
    let mut trace: Vec<(f64, f32)> = Vec::new();
    let outcome = loop {
        if let Some(out) = job.poll() {
            break out;
        }
        let now = t0.elapsed().as_secs_f64();
        let p = job.phase();
        if let Some(last) = job.last {
            if p != stage || g0 <= 0.0 {
                (stage, g0, within) = (p.clone(), last.grad_inf, 0.0);
            }
            let stop = rnatwine_core::solve::lbfgs::GRAD_STOP_PN;
            within = within.max(rnatwine_run::progress::stage_gauge(g0, last.grad_inf, stop));
            bar = bar.max(job.progress(within));
        }
        trace.push((now, bar));
        // With RNATWINE_GAUGE set, the gauge itself every 5 s: where each count stands.
        if std::env::var_os("RNATWINE_GAUGE").is_some() && trace.len().is_multiple_of(100) {
            let g = job.gauge();
            let part = g.parts.get(g.part).map_or("-", |p| p.0);
            let batch = g.batch.as_ref().map(|b| {
                format!(
                    "batch done {} spent {:.2} of {} at once {} running {:?}; lead part {} tries {:?} fold {:?} {:?}",
                    b.done, b.spent, b.n, b.at_once, b.running,
                    b.lead.parts.get(b.lead.part).map_or("-", |p| p.0),
                    b.lead.tries, b.lead.fold, b.lead.stage
                )
            });
            println!("  [{now:6.1} s] bar {:.3}  part {part}  {}", bar, batch.unwrap_or_default());
        }
        if !p.is_empty() && p != phase {
            rows.push((phase.clone(), now - since, bar_since));
            (phase, since, bar_since) = (p, now, bar);
        }
        std::thread::sleep(Duration::from_millis(50));
    };
    let end = t0.elapsed().as_secs_f64();
    rows.push((phase, end - since, bar_since));
    println!("  seconds   time   bar at start  stage");
    for (p, s, b) in &rows {
        println!("{s:9.2} s  {:5.1}%  {:5.1}%  {p}", 100.0 * s / end, 100.0 * b);
    }
    let at = |f: f64| trace.iter().find(|t| t.0 >= f * end).map_or(bar, |t| t.1);
    let marks: Vec<String> =
        (1..10).map(|k| format!("{}0%: {:.0}%", k, 100.0 * at(f64::from(k) / 10.0))).collect();
    println!("bar against time gone by: {}", marks.join(", "));
    match outcome {
        SolveOutcome::Done(s) => println!(
            "done in {end:.1} s: {} nt, energy {:.4}, {:?}",
            s.report.n_nt, s.report.energy_final, s.report.termination
        ),
        SolveOutcome::Failed(e) => println!("failed after {end:.1} s: {e}"),
        _ => println!("ended after {end:.1} s"),
    }
    Ok(())
}
