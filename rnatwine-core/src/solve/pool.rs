//! Attached terms evaluated on threads that stand for one minimization: started when it
//! begins, handed every evaluation, joined when it ends.
//!
//! Each term fills its own buffer and the caller adds them in [`super::elastic::TERM_ORDER`]
//! (as the serial evaluation does), so the result is bit-identical to it whichever thread ran
//! which term. Off on a thread marked [`set_serial_on_this_thread`]. A run's thread cap
//! ([`thread_cap`]: `RNATWINE_THREADS`, or the CLI's `--threads`) bounds every fan-out.
//!
//! Long-form notes: docs/numerics.md

use std::cell::Cell;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex, PoisonError, RwLock};
use std::time::{Duration, Instant};

use crate::geom::Positions;
use crate::solve::term::Term;

/// Nucleotides from which a minimization evaluates its terms on standing threads; below it
/// one evaluation is too short to pay the hand-off.
pub const POOL_MIN_NT: usize = 1000;

/// Worker threads beside the minimization's own, at most.
pub const POOL_WORKERS: usize = 4;

/// How long an idle worker spins for the next evaluation before it sleeps until woken.
/// Shorter than the minimizer's own work between two evaluations (about 200 us at 1,440 nt),
/// so a worker sleeps through it rather than spinning: on the 6HB-C dimer 300 us took 92 s of
/// CPU for a 30.0 s relax and 30 us took 47 s for 30.7 s (serial: 35.6 s for 36.0 s).
pub const POOL_SPIN: Duration = Duration::from_micros(30);

/// Environment variable capping the threads a run uses at once: a solve's own thread with its
/// term workers, the conformers a junction-state search solves side by side, a single
/// evaluation's term threads, and the PDB export's workers (which it sets). Unset, unparsable
/// or 0: no cap.
pub const THREADS_ENV: &str = "RNATWINE_THREADS";

/// A cap set by the caller ([`set_thread_cap`]); 0 is none, and [`THREADS_ENV`] is read.
static CAP: AtomicUsize = AtomicUsize::new(0);

/// Serialises the tests that set the process-wide cap.
#[cfg(test)]
pub(crate) static CAP_TEST_LOCK: Mutex<()> = Mutex::new(());

thread_local! {
    static SERIAL: Cell<bool> = const { Cell::new(false) };
}

/// Cap every later fan-out of this process at `n` threads (0: back to [`THREADS_ENV`]); the
/// CLI's `--threads`. Results do not depend on it, only the wall time.
pub fn set_thread_cap(n: usize) {
    CAP.store(n, Ordering::Relaxed);
}

/// The thread cap: [`set_thread_cap`]'s, else [`THREADS_ENV`] when it parses above zero, else
/// `None`.
#[must_use]
pub fn thread_cap() -> Option<usize> {
    match CAP.load(Ordering::Relaxed) {
        0 => std::env::var(THREADS_ENV)
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .filter(|&v| v > 0),
        n => Some(n),
    }
}

/// Mark the calling thread's minimisations serial (`true`), as a search solving several
/// conformers at once does on each of its threads so its cores are not taken twice.
pub fn set_serial_on_this_thread(on: bool) {
    SERIAL.with(|s| s.set(on));
}

/// Whether the calling thread's minimisations are serial.
#[must_use]
pub fn serial_on_this_thread() -> bool {
    SERIAL.with(Cell::get)
}

/// Workers for a minimization of `n_nt` nucleotides with `n_terms` attached terms on a
/// machine of `cores` under the thread cap `cap` ([`thread_cap`]): 0 (serial) below
/// [`POOL_MIN_NT`], with fewer than two terms, or on a serial thread. The minimization's own
/// thread and its workers together take at most half the cores, as a conformer search does,
/// so a solve leaves the rest of the machine free, and at most `cap`.
#[must_use]
pub fn workers_for(n_nt: usize, n_terms: usize, cores: usize, cap: Option<usize>) -> usize {
    if serial_on_this_thread() || n_nt < POOL_MIN_NT || n_terms < 2 {
        return 0;
    }
    let w = POOL_WORKERS.min((cores / 2).saturating_sub(1)).min(n_terms - 1);
    cap.map_or(w, |c| w.min(c.saturating_sub(1)))
}

/// One attached term, its gradient buffer and its last energy.
struct Slot<'t> {
    term: &'t mut dyn Term,
    buf: Vec<f64>,
    energy: f64,
}

const IDX: u64 = 0xffff_ffff;

/// What the minimization's thread and the workers share.
struct Shared<'t> {
    slots: Vec<Mutex<Slot<'t>>>,
    pos: RwLock<Positions>,
    /// `(evaluation << 32) | next term`: a claim names its evaluation, so a worker late from
    /// one evaluation cannot take a term of the next.
    claim: AtomicU64,
    /// Terms finished in the current evaluation.
    done: AtomicUsize,
    /// The current evaluation, 0 before the first.
    gen: AtomicU64,
    shutdown: AtomicBool,
    parked: AtomicUsize,
    sleep: Mutex<()>,
    wake: Condvar,
    panic: Mutex<Option<Box<dyn std::any::Any + Send>>>,
}

impl Shared<'_> {
    fn claim(&self, g: u64) -> Option<usize> {
        let mut v = self.claim.load(Ordering::Acquire);
        loop {
            let k = usize::try_from(v & IDX).unwrap_or(usize::MAX);
            if v >> 32 != g || k >= self.slots.len() {
                return None;
            }
            match self.claim.compare_exchange_weak(v, v + 1, Ordering::AcqRel, Ordering::Acquire) {
                Ok(_) => return Some(k),
                Err(now) => v = now,
            }
        }
    }

    fn run(&self, k: usize) {
        let out = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let pos = self.pos.read().unwrap_or_else(PoisonError::into_inner);
            let mut guard = self.slots[k].lock().unwrap_or_else(PoisonError::into_inner);
            let s = &mut *guard;
            s.buf.iter_mut().for_each(|x| *x = 0.0);
            s.energy = s.term.energy_gradient(&pos, &mut s.buf);
        }));
        if let Err(p) = out {
            self.panic.lock().unwrap_or_else(PoisonError::into_inner).get_or_insert(p);
        }
        // After both locks are released: the caller reads the slots once every term is done.
        self.done.fetch_add(1, Ordering::AcqRel);
    }

    /// The next evaluation after `seen`, or `None` at shutdown: spin for [`POOL_SPIN`], then
    /// sleep until woken.
    fn wait(&self, seen: u64) -> Option<u64> {
        let t0 = Instant::now();
        let mut spins = 0u32;
        loop {
            if self.shutdown.load(Ordering::Acquire) {
                return None;
            }
            let g = self.gen.load(Ordering::Acquire);
            if g != seen {
                return Some(g);
            }
            spins = spins.wrapping_add(1);
            if spins.is_multiple_of(64) && t0.elapsed() > POOL_SPIN {
                break;
            }
            std::hint::spin_loop();
        }
        let mut guard = self.sleep.lock().unwrap_or_else(PoisonError::into_inner);
        self.parked.fetch_add(1, Ordering::SeqCst);
        let out = loop {
            if self.shutdown.load(Ordering::SeqCst) {
                break None;
            }
            let g = self.gen.load(Ordering::SeqCst);
            if g != seen {
                break Some(g);
            }
            guard = self.wake.wait(guard).unwrap_or_else(PoisonError::into_inner);
        };
        self.parked.fetch_sub(1, Ordering::SeqCst);
        out
    }

    fn wake_all(&self) {
        if self.parked.load(Ordering::SeqCst) > 0 {
            let _held = self.sleep.lock().unwrap_or_else(PoisonError::into_inner);
            self.wake.notify_all();
        }
    }
}

/// Ends the workers when the minimization ends, by return or by panic.
struct Stop<'a, 't>(&'a Shared<'t>);

impl Drop for Stop<'_, '_> {
    fn drop(&mut self) {
        self.0.shutdown.store(true, Ordering::SeqCst);
        let _held = self.0.sleep.lock().unwrap_or_else(PoisonError::into_inner);
        self.0.wake.notify_all();
    }
}

/// The attached terms on standing threads, handed to [`run`]'s closure.
pub struct TermPool<'a, 't> {
    shared: &'a Shared<'t>,
}

impl TermPool<'_, '_> {
    /// Begin an evaluation at `pos`: the workers start on the terms.
    pub fn start(&self, pos: &Positions) {
        let sh = self.shared;
        {
            let mut p = sh.pos.write().unwrap_or_else(PoisonError::into_inner);
            if p.len() == pos.len() {
                p.as_mut_slice().copy_from_slice(pos.as_slice());
            } else {
                *p = pos.clone();
            }
        }
        let g = sh.gen.load(Ordering::Relaxed) + 1;
        sh.done.store(0, Ordering::Release);
        sh.claim.store(g << 32, Ordering::Release);
        sh.gen.store(g, Ordering::SeqCst);
        sh.wake_all();
    }

    /// Finish the evaluation begun by [`Self::start`]: take any term no worker has, wait for
    /// the rest, then hand each term's energy and gradient to `add` in attachment order.
    ///
    /// # Panics
    /// Re-raises a term's panic.
    pub fn finish(&self, mut add: impl FnMut(f64, &[f64])) {
        let sh = self.shared;
        let g = sh.gen.load(Ordering::Acquire);
        while let Some(k) = sh.claim(g) {
            sh.run(k);
        }
        while sh.done.load(Ordering::Acquire) < sh.slots.len() {
            std::hint::spin_loop();
        }
        if let Some(p) = sh.panic.lock().unwrap_or_else(PoisonError::into_inner).take() {
            std::panic::resume_unwind(p);
        }
        for slot in &sh.slots {
            let s = slot.lock().unwrap_or_else(PoisonError::into_inner);
            add(s.energy, &s.buf);
        }
    }
}

/// Run `f` with `terms` (in attachment order) on `workers` standing threads, for positions of
/// `n_nt` nucleotides. The threads end when `f` returns.
pub fn run<'t, R>(
    workers: usize,
    terms: Vec<&'t mut dyn Term>,
    n_nt: usize,
    f: impl FnOnce(&TermPool<'_, 't>) -> R,
) -> R {
    let shared = Shared {
        slots: terms
            .into_iter()
            .map(|term| Mutex::new(Slot { term, buf: vec![0.0; n_nt * 3], energy: 0.0 }))
            .collect(),
        pos: RwLock::new(Positions::from_rows(&vec![[0.0; 3]; n_nt])),
        claim: AtomicU64::new(0),
        done: AtomicUsize::new(0),
        gen: AtomicU64::new(0),
        shutdown: AtomicBool::new(false),
        parked: AtomicUsize::new(0),
        sleep: Mutex::new(()),
        wake: Condvar::new(),
        panic: Mutex::new(None),
    };
    std::thread::scope(|sc| {
        for _ in 0..workers {
            sc.spawn(|| {
                let mut seen = 0;
                while let Some(g) = shared.wait(seen) {
                    seen = g;
                    while let Some(k) = shared.claim(g) {
                        shared.run(k);
                    }
                }
            });
        }
        let _stop = Stop(&shared);
        f(&TermPool { shared: &shared })
    })
}

#[cfg(test)]
#[path = "../tests/solve_pool.rs"]
mod tests;
