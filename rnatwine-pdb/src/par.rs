//! Scoped-thread fan-out for the export's independent work.
//!
//! Results are indexed by input position, never completion order, so a parallel run reduces
//! exactly as a serial one and sums cannot drift with the thread count. Work is handed out
//! one index at a time (unit costs differ by an order of magnitude). The run's thread cap
//! (`RNATWINE_THREADS`, or the CLI's `--threads`; `rnatwine_core::solve::pool::thread_cap`)
//! pins the worker count; unset means one per core.
//!
//! Long-form notes: docs/pdb_export.md

use std::sync::atomic::{AtomicUsize, Ordering};

/// Environment variable pinning the worker count: the run's thread cap, which bounds the
/// solve too. Its purpose here is the determinism check: results must not depend on how many
/// threads produced them, and that is only testable if the count can be set.
pub const THREADS_ENV: &str = rnatwine_core::solve::pool::THREADS_ENV;

/// Workers for `n_items` units of work: the thread cap when one is set
/// (`rnatwine_core::solve::pool::thread_cap`: `--threads`, else `RNATWINE_THREADS` above zero),
/// otherwise one per available core, and never more than there is work for.
#[must_use]
pub fn threads(n_items: usize) -> usize {
    let want = rnatwine_core::solve::pool::thread_cap()
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, std::num::NonZero::get));
    want.min(n_items).max(1)
}

/// Map `f` over `0..n`, returning the results in index order.
///
/// One worker per [`threads`], each pulling the next unclaimed index from a shared
/// counter. The result is the same `Vec` a serial `(0..n).map(f).collect()` produces,
/// which is what makes this substitutable in a byte-identical export: `f` may not
/// depend on which thread runs it, on what else has run, or on any shared mutable
/// state. A worker panic is resumed on the calling thread with its own payload, so a
/// `#[should_panic]` test still sees the message the serial path produced.
pub fn map_indexed<T, F>(n: usize, f: F) -> Vec<T>
where
    T: Send,
    F: Fn(usize) -> T + Sync,
{
    let nt = threads(n);
    if nt <= 1 {
        return (0..n).map(f).collect();
    }
    let next = AtomicUsize::new(0);
    let parts: Vec<Vec<(usize, T)>> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..nt)
            .map(|_| {
                let (next, f) = (&next, &f);
                s.spawn(move || {
                    let mut mine: Vec<(usize, T)> = Vec::new();
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        if k >= n {
                            return mine;
                        }
                        mine.push((k, f(k)));
                    }
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
    });
    let mut all: Vec<(usize, T)> = parts.into_iter().flatten().collect();
    all.sort_by_key(|(k, _)| *k);
    all.into_iter().map(|(_, v)| v).collect()
}

/// Serialises the tests that set [`THREADS_ENV`]. The variable is process-wide, so two
/// tests setting it under a parallel test run would read each other's value.
#[cfg(test)]
pub fn tests_env_guard() -> std::sync::MutexGuard<'static, ()> {
    static ENV: std::sync::Mutex<()> = std::sync::Mutex::new(());
    ENV.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
}

#[cfg(test)]
#[path = "tests/par.rs"]
mod tests;
