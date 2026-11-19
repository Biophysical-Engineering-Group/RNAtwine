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

/// Gradient entries per chunk of the buffers' sum ([`TermPool::finish_into`]): the sum is
/// split over entries, never over terms, so every entry adds its terms in attachment order.
pub const REDUCE_CHUNK: usize = 8192;

/// Environment variable setting the threads a run draws on at once ([`thread_budget`]): a
/// solve's own thread with its term workers, the conformers a junction-state search and the
/// starts a chain relaxes side by side, a single evaluation's term threads, and the PDB
/// export's workers (which it sets). Unset, unparsable or 0: half the cores.
pub const THREADS_ENV: &str = "RNATWINE_THREADS";

/// A cap set by the caller ([`set_thread_cap`]); 0 is none, and [`THREADS_ENV`] is read.
static CAP: AtomicUsize = AtomicUsize::new(0);

/// Serialises the tests that set the process-wide cap.
#[cfg(test)]
pub(crate) static CAP_TEST_LOCK: Mutex<()> = Mutex::new(());

thread_local! {
    static SERIAL: Cell<bool> = const { Cell::new(false) };
}

/// Set the threads every later fan-out of this process draws on to `n` (0: back to
/// [`THREADS_ENV`], else half the cores), above or below the default half; the CLI's
/// `--threads` and the app's CPU setting. Results do not depend on it, only the wall time.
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

/// The threads a run draws on at once on a machine of `cores`: `cap` ([`thread_cap`]) when one
/// is set, above or below half the cores, else half the cores; at least 1 and at most `cores`.
/// A minimization's own thread with its term workers, and the conformers or starts solved side
/// by side, each take at most this many, so by default a run leaves half the machine free.
#[must_use]
pub fn thread_budget(cores: usize, cap: Option<usize>) -> usize {
    cap.unwrap_or(cores / 2).clamp(1, cores.max(1))
}

/// Workers for a minimization of `n_nt` nucleotides with `n_terms` attached terms on a
/// machine of `cores` under the thread cap `cap` ([`thread_cap`]): 0 (serial) below
/// [`POOL_MIN_NT`], with fewer than two terms, or on a serial thread. The minimization's own
/// thread and its workers together take at most the thread budget ([`thread_budget`]: half
/// the cores unless `cap` says otherwise), and never more than [`POOL_WORKERS`] workers.
#[must_use]
pub fn workers_for(n_nt: usize, n_terms: usize, cores: usize, cap: Option<usize>) -> usize {
    if serial_on_this_thread() || n_nt < POOL_MIN_NT || n_terms < 2 {
        return 0;
    }
    POOL_WORKERS.min(thread_budget(cores, cap).saturating_sub(1)).min(n_terms - 1)
}

/// One attached term and its last energy; its gradient buffer is [`Shared::bufs`]' entry.
struct Slot<'t> {
    term: &'t mut dyn Term,
    energy: f64,
}

const IDX: u64 = 0xffff_ffff;

/// What the minimization's thread and the workers share.
struct Shared<'t> {
    slots: Vec<Mutex<Slot<'t>>>,
    /// Each slot's gradient buffer: written by the thread running its term, read by every
    /// thread in the buffers' sum.
    bufs: Vec<RwLock<Vec<f64>>>,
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
    /// The buffers' sum ([`TermPool::finish_into`]): its own generation in the claims, the
    /// chunks done, and the chunks themselves, each the target's entries to add into.
    red_claim: AtomicU64,
    red_done: AtomicUsize,
    red_chunks: Vec<Mutex<Vec<f64>>>,
    /// The order terms are claimed in: claim `k` runs slot `order[k]`. Longest first, by each
    /// slot's last time ([`Self::took`]), so the longest term starts first and the threads
    /// finish together. Which thread runs a term does not change its buffer, and the buffers are
    /// added in attachment order, so the order changes no result.
    order: Vec<AtomicUsize>,
    took: Vec<AtomicU64>,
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
                Ok(_) => return Some(self.order[k].load(Ordering::Acquire)),
                Err(now) => v = now,
            }
        }
    }

    /// The next evaluation's claim order: slots by their last time, longest first (ties in
    /// attachment order). Called while no term runs.
    fn reorder(&self) {
        let mut idx: Vec<usize> = (0..self.slots.len()).collect();
        idx.sort_by_key(|&k| std::cmp::Reverse(self.took[k].load(Ordering::Relaxed)));
        for (o, k) in self.order.iter().zip(idx) {
            o.store(k, Ordering::Release);
        }
    }

    fn claim_chunk(&self, g: u64) -> Option<usize> {
        let mut v = self.red_claim.load(Ordering::Acquire);
        loop {
            let k = usize::try_from(v & IDX).unwrap_or(usize::MAX);
            if v >> 32 != g || k >= self.red_chunks.len() {
                return None;
            }
            match self.red_claim.compare_exchange_weak(
                v,
                v + 1,
                Ordering::AcqRel,
                Ordering::Acquire,
            ) {
                Ok(_) => return Some(k),
                Err(now) => v = now,
            }
        }
    }

    /// Add every buffer's entries `[c * REDUCE_CHUNK, ..)` into chunk `c`, buffer by buffer in
    /// attachment order: each entry sums exactly as the serial loop sums it.
    fn reduce_chunk(&self, c: usize) {
        let lo = c * REDUCE_CHUNK;
        let mut t = self.red_chunks[c].lock().unwrap_or_else(PoisonError::into_inner);
        for b in &self.bufs {
            let b = b.read().unwrap_or_else(PoisonError::into_inner);
            for (x, y) in t.iter_mut().zip(&b[lo..]) {
                *x += *y;
            }
        }
        drop(t);
        self.red_done.fetch_add(1, Ordering::AcqRel);
    }

    fn run(&self, k: usize) {
        let out = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let pos = self.pos.read().unwrap_or_else(PoisonError::into_inner);
            let mut guard = self.slots[k].lock().unwrap_or_else(PoisonError::into_inner);
            let s = &mut *guard;
            let mut buf = self.bufs[k].write().unwrap_or_else(PoisonError::into_inner);
            let t0 = Instant::now();
            buf.iter_mut().for_each(|x| *x = 0.0);
            s.energy = s.term.energy_gradient(&pos, &mut buf);
            self.took[k].store(
                u64::try_from(t0.elapsed().as_nanos()).unwrap_or(u64::MAX),
                Ordering::Relaxed,
            );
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

    /// Finish the evaluation begun by [`Self::start`] as [`Self::finish`] does: the terms'
    /// energies added to `energy` and their buffers into `grad`, each entry in attachment order,
    /// so the sums are [`Self::finish`]'s with an adding closure, bit for bit. The entries are
    /// split into chunks of [`REDUCE_CHUNK`] the workers share; `grad` is at most the
    /// buffers' length.
    ///
    /// # Panics
    /// Re-raises a term's panic.
    pub fn finish_into(&self, energy: &mut f64, grad: &mut [f64]) {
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
            *energy += slot.lock().unwrap_or_else(PoisonError::into_inner).energy;
        }
        sh.reorder();
        let n_chunks = grad.len().div_ceil(REDUCE_CHUNK);
        if n_chunks < 2 || n_chunks > sh.red_chunks.len() {
            for buf in &sh.bufs {
                let b = buf.read().unwrap_or_else(PoisonError::into_inner);
                for (x, y) in grad.iter_mut().zip(b.iter()) {
                    *x += *y;
                }
            }
            return;
        }
        for (c, part) in grad.chunks(REDUCE_CHUNK).enumerate() {
            let mut t = sh.red_chunks[c].lock().unwrap_or_else(PoisonError::into_inner);
            t.clear();
            t.extend_from_slice(part);
        }
        // The sum's own generation: workers take its chunks, and no term (the claim counter is
        // past every slot), and a worker late from it takes nothing of the next evaluation.
        let g2 = g + 1;
        sh.red_done.store(0, Ordering::Release);
        sh.claim.store((g2 << 32) | IDX, Ordering::Release);
        sh.red_claim.store(g2 << 32, Ordering::Release);
        sh.gen.store(g2, Ordering::SeqCst);
        sh.wake_all();
        while let Some(c) = sh.claim_chunk(g2) {
            sh.reduce_chunk(c);
        }
        while sh.red_done.load(Ordering::Acquire) < n_chunks {
            std::hint::spin_loop();
        }
        for (c, part) in grad.chunks_mut(REDUCE_CHUNK).enumerate() {
            part.copy_from_slice(&sh.red_chunks[c].lock().unwrap_or_else(PoisonError::into_inner));
        }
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
        for (slot, buf) in sh.slots.iter().zip(&sh.bufs) {
            let s = slot.lock().unwrap_or_else(PoisonError::into_inner);
            let b = buf.read().unwrap_or_else(PoisonError::into_inner);
            add(s.energy, &b);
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
    let n_terms = terms.len();
    let shared = Shared {
        bufs: (0..n_terms).map(|_| RwLock::new(vec![0.0; n_nt * 3])).collect(),
        slots: terms.into_iter().map(|term| Mutex::new(Slot { term, energy: 0.0 })).collect(),
        pos: RwLock::new(Positions::from_rows(&vec![[0.0; 3]; n_nt])),
        claim: AtomicU64::new(0),
        done: AtomicUsize::new(0),
        gen: AtomicU64::new(0),
        shutdown: AtomicBool::new(false),
        parked: AtomicUsize::new(0),
        sleep: Mutex::new(()),
        wake: Condvar::new(),
        panic: Mutex::new(None),
        red_claim: AtomicU64::new(0),
        red_done: AtomicUsize::new(0),
        red_chunks: (0..(n_nt * 3).div_ceil(REDUCE_CHUNK))
            .map(|_| Mutex::new(Vec::with_capacity(REDUCE_CHUNK)))
            .collect(),
        order: (0..n_terms).map(AtomicUsize::new).collect(),
        took: (0..n_terms).map(|_| AtomicU64::new(0)).collect(),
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
                    while let Some(c) = shared.claim_chunk(g) {
                        shared.reduce_chunk(c);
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
