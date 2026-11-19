use super::*;
use crate::solve::term::Term;

/// A term whose energy depends on every coordinate and on how often it was called, so a
/// term evaluated at the wrong positions, twice, or out of turn shows.
#[derive(Debug, Clone)]
struct Probe {
    k: f64,
    calls: usize,
    panic_at: Option<usize>,
}

impl Term for Probe {
    fn name(&self) -> &'static str {
        "probe"
    }
    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.calls += 1;
        assert!(self.panic_at != Some(self.calls), "probe asked to fail");
        let mut e = 0.0;
        for (i, x) in pos.as_slice().iter().enumerate() {
            let s = (self.k * x + i as f64 * 1e-3).sin();
            e += s * s;
            grad[i] += 2.0 * s * self.k * (self.k * x + i as f64 * 1e-3).cos();
        }
        e * self.calls as f64
    }
    fn couplings(&mut self, pos: &Positions, out: &mut Vec<Vec<usize>>) {
        // Each site's energy reads that site alone.
        out.extend((0..pos.len()).map(|i| vec![i]));
    }
    fn box_clone(&self) -> Box<dyn Term> {
        Box::new(self.clone())
    }
}

fn probes(n: usize) -> Vec<Probe> {
    (0..n).map(|t| Probe { k: 0.3 + 0.7 * t as f64, calls: 0, panic_at: None }).collect()
}

fn positions(n: usize, step: usize) -> Positions {
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = (i + 3 * step) as f64 * 0.11;
            [t.cos(), t.sin(), 0.01 * (i * step) as f64]
        })
        .collect();
    Positions::from_rows(&rows)
}

#[test]
fn every_evaluation_hands_back_each_term_s_serial_result_in_attachment_order() {
    let (n, n_terms, steps) = (300, 6, 200);
    let mut serial = probes(n_terms);
    let want: Vec<Vec<(u64, Vec<u64>)>> = (0..steps)
        .map(|s| {
            let pos = positions(n, s);
            serial
                .iter_mut()
                .map(|t| {
                    let mut g = vec![0.0; n * 3];
                    let e = t.energy_gradient(&pos, &mut g);
                    (e.to_bits(), g.iter().map(|v| v.to_bits()).collect())
                })
                .collect()
        })
        .collect();
    let mut pooled = probes(n_terms);
    let refs: Vec<&mut dyn Term> = pooled.iter_mut().map(|t| t as &mut dyn Term).collect();
    let got = run(3, refs, n, |tp| {
        (0..steps)
            .map(|s| {
                tp.start(&positions(n, s));
                let mut out = Vec::new();
                tp.finish(|e, g| out.push((e.to_bits(), g.iter().map(|v| v.to_bits()).collect())));
                out
            })
            .collect::<Vec<_>>()
    });
    assert_eq!(got.len(), steps);
    for (s, (a, b)) in want.iter().zip(&got).enumerate() {
        assert!(a == b, "evaluation {s} differs from the serial one");
    }
    assert!(pooled.iter().all(|t| t.calls == steps), "each term ran once per evaluation");
}

#[test]
fn a_term_s_panic_reaches_the_caller_and_the_threads_end() {
    let mut terms = probes(4);
    terms[2].panic_at = Some(5);
    let refs: Vec<&mut dyn Term> = terms.iter_mut().map(|t| t as &mut dyn Term).collect();
    let out = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run(2, refs, 50, |tp| {
            for s in 0..10 {
                tp.start(&positions(50, s));
                tp.finish(|_, _| {});
            }
        });
    }));
    assert!(out.is_err(), "the panic was swallowed");
}

#[test]
fn small_models_serial_threads_and_single_terms_stay_serial() {
    assert_eq!(workers_for(POOL_MIN_NT - 1, 8, 18, None), 0);
    assert_eq!(workers_for(POOL_MIN_NT, 1, 18, None), 0, "one term has nothing to share");
    assert_eq!(workers_for(POOL_MIN_NT, 8, 18, None), POOL_WORKERS);
    assert_eq!(
        workers_for(POOL_MIN_NT, 3, 18, None),
        2,
        "no more workers than terms beside the caller's"
    );
    assert_eq!(
        workers_for(POOL_MIN_NT, 8, 8, None),
        3,
        "the caller and its workers take half the cores"
    );
    assert_eq!(workers_for(POOL_MIN_NT, 8, 4, None), 1);
    assert_eq!(workers_for(POOL_MIN_NT, 8, 3, None), 0, "half of three cores is the caller's own");
    assert_eq!(workers_for(POOL_MIN_NT, 8, 2, None), 0);
    assert_eq!(workers_for(POOL_MIN_NT, 8, 1, None), 0);
    let marked = std::thread::spawn(|| {
        set_serial_on_this_thread(true);
        workers_for(POOL_MIN_NT, 8, 18, None)
    })
    .join()
    .expect("thread");
    assert_eq!(marked, 0);
    assert!(!serial_on_this_thread(), "the mark is per thread");
}

#[test]
fn a_thread_cap_sets_the_budget_the_workers_and_the_minimisation_s_own_thread_share() {
    assert_eq!(workers_for(POOL_MIN_NT, 8, 18, Some(3)), 2);
    assert_eq!(workers_for(POOL_MIN_NT, 8, 18, Some(1)), 0, "one thread is the caller's own");
    assert_eq!(workers_for(POOL_MIN_NT, 8, 18, Some(64)), POOL_WORKERS, "never past the pool");
    // A budget above half the cores is the caller's to give, up to every core.
    assert_eq!(workers_for(POOL_MIN_NT, 8, 4, Some(3)), 2, "above half of four cores");
    assert_eq!(workers_for(POOL_MIN_NT, 8, 4, Some(64)), 3, "at most every core");
    assert_eq!(thread_budget(18, None), 9, "half the cores by default");
    assert_eq!((thread_budget(18, Some(16)), thread_budget(4, Some(64))), (16, 4));
    assert_eq!((thread_budget(1, None), thread_budget(18, Some(0))), (1, 1));
    let _g = CAP_TEST_LOCK.lock().unwrap_or_else(PoisonError::into_inner);
    set_thread_cap(5);
    assert_eq!(thread_cap(), Some(5));
    set_thread_cap(0);
}
