//! The draw-staleness state machine, as a headless seam.
//!
//! `RnatwineApp` cannot be constructed in a test — `RnatwineApp::new` needs a live
//! wgpu render state — so the rule for *when* geometry is rebuilt and uploaded
//! lives here, where it can be tested without a GPU.
//!
//! Two facts must not share one boolean: "the CPU data is stale" and "the GPU has
//! not seen the current CPU data". [`DrawState`] splits them, so hoisting the
//! rebuild earlier in the frame cannot silently stop the upload.
//!
//! The upload debt is settled by the code that performs the upload, not by the
//! code that hopes one will happen: egui may skip `prepare` entirely, and a frame
//! that bails between the paint site and `renderer.upload` must leave the debt
//! owed. [`UploadDebt`] uses interior mutability because `prepare` takes `&self`.
//! `is_owed`/`settle` is a debt, not an event: idempotent, so a doubled `prepare`
//! cannot leave the flag set and a skipped one cannot clear it.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

/// The GPU's outstanding upload, shared with the paint callback.
///
/// Shared and interior-mutable: `app.rs` raises the debt from `&mut self`
/// while rebuilding, and `CallbackTrait::prepare` (which takes `&self`) is
/// the only code that may clear it, since it is the only code that calls
/// `renderer.upload(...)`.
///
/// `Relaxed` ordering is sufficient: this flag guards no other memory.
#[derive(Debug, Clone, Default)]
pub struct UploadDebt(Arc<AtomicBool>);

impl UploadDebt {
    /// A debt already owed — the startup state, before anything is uploaded.
    #[must_use]
    pub fn owed() -> Self {
        let d = Self::default();
        d.owe();
        d
    }

    /// Record that the GPU's buffers no longer match the CPU-side data.
    pub fn owe(&self) {
        self.0.store(true, Ordering::Relaxed);
    }

    /// Whether an upload is still outstanding.
    ///
    /// Does **not** consume it.
    #[must_use]
    pub fn is_owed(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }

    /// Clear the debt. Only for code that has just performed the upload.
    pub fn settle(&self) {
        self.0.store(false, Ordering::Relaxed);
    }
}

/// Whether the instance data is current, and whether the GPU has it — two
/// separate facts, tracked separately.
#[derive(Debug, Clone, Default)]
pub struct DrawState {
    /// The CPU-side instance data does not match the scene and view options.
    dirty: bool,
    /// The GPU's instance buffers do not match the CPU-side data.
    upload: UploadDebt,
}

impl DrawState {
    /// Stale in both senses: nothing has been built or uploaded yet.
    #[must_use]
    pub fn new() -> Self {
        Self {
            dirty: true,
            upload: UploadDebt::owed(),
        }
    }

    /// Something invalidated the picture: new geometry, a view toggle, a selection.
    pub fn mark_dirty(&mut self) {
        self.dirty = true;
    }

    /// Whether a rebuild would do work this frame.
    #[must_use]
    pub fn is_dirty(&self) -> bool {
        self.dirty
    }

    /// Whether the GPU still owes an upload.
    #[must_use]
    pub fn needs_upload(&self) -> bool {
        self.upload.is_owed()
    }

    /// A handle on the upload debt, to hand to the paint callback.
    ///
    /// A handle rather than a `bool` snapshot: it cannot be left un-settled
    /// by a frame that ends up not uploading anything.
    #[must_use]
    pub fn upload_debt(&self) -> UploadDebt {
        self.upload.clone()
    }

    /// Record that the CPU-side data has just been rebuilt.
    ///
    /// Returns whether a rebuild actually happened. Raises the upload debt:
    /// callers must not infer "needs upload" from dirtiness read after this call.
    pub fn rebuilt(&mut self) -> bool {
        if !self.dirty {
            return false;
        }
        self.dirty = false;
        self.upload.owe();
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Whether GPU callback resources exist yet, and whether egui runs
    /// `prepare` at all this frame (it does not for a callback whose rect
    /// it does not paint).
    #[derive(Clone, Copy)]
    struct Gpu {
        state_present: bool,
        prepare_runs: bool,
    }

    impl Gpu {
        /// The ordinary case: resources registered, callback prepared.
        fn ready() -> Self {
            Self {
                state_present: true,
                prepare_runs: true,
            }
        }
    }

    /// What one frame did. `uploaded` is the only measure of "the geometry
    /// reached the GPU" — set where `renderer.upload(...)` is called.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    struct Frame {
        rebuilt: bool,
        /// `instances_dirty` as passed into the callback.
        signalled: bool,
        /// `renderer.upload(...)` actually ran.
        uploaded: bool,
    }

    /// One frame of `fn ui`, in the order the real one runs, through `prepare`.
    ///
    /// Returns [`Frame`].
    fn frame_gpu(s: &mut DrawState, gpu: Gpu) -> Frame {
        // Hoisted rebuild, before any panel draws.
        let rebuilt = s.rebuilt();

        // ... panels draw ... then the viewport paint closure builds the callback.
        let debt = s.upload_debt();
        let signalled = debt.is_owed();

        // egui runs `prepare` when and if it paints the callback's rect.
        let mut uploaded = false;
        if gpu.prepare_runs {
            // Both gates must hold here: absent GpuState means prepare returns
            // early having uploaded nothing, and an unsignalled frame skips the
            // upload call. Only here does `renderer.upload(...)` run, the only
            // place the debt may be settled.
            if gpu.state_present && signalled {
                uploaded = true;
                debt.settle();
            }
        }
        Frame {
            rebuilt,
            signalled,
            uploaded,
        }
    }

    /// The ordinary frame.
    fn frame(s: &mut DrawState) -> Frame {
        frame_gpu(s, Gpu::ready())
    }

    /// An arrangement where the debt is consumed at callback construction, and
    /// `prepare` merely acts on the boolean it was handed.
    fn frame_consume_at_construction(s: &mut DrawState, gpu: Gpu) -> Frame {
        let rebuilt = s.rebuilt();
        // Debt consumed here, before anything has uploaded.
        let debt = s.upload_debt();
        let signalled = debt.is_owed();
        debt.settle(); // <- consumed HERE, before anything has uploaded
        let mut uploaded = false;
        if gpu.prepare_runs && gpu.state_present && signalled {
            uploaded = true;
        }
        Frame {
            rebuilt,
            signalled,
            uploaded,
        }
    }

    #[test]
    fn geometry_reaches_the_gpu_after_a_solve_without_any_view_tab_visit() {
        // A freshly loaded design, solved, with no View-tab interaction: one frame
        // must both rebuild and upload, or the structure is not on screen.
        let mut s = DrawState::new();
        // Consume the initial startup frame, as the real app does before a load.
        frame(&mut s);
        assert!(!s.is_dirty(), "a clean state after the first frame");

        // Solve completes on the worker thread.
        s.mark_dirty();
        let f = frame(&mut s);
        assert!(f.rebuilt, "the solve's geometry must be rebuilt");
        assert!(f.uploaded, "and it must reach the GPU in the same frame");
        assert!(
            !s.needs_upload(),
            "the debt was settled by the upload, not left pending"
        );
    }

    #[test]
    fn the_pre_phase9_arrangement_fails_this_exact_case() {
        // With the rebuild hoisted but the upload inferred from the dirty flag read
        // after rebuild, the rebuild happens and the upload never does.
        let mut s = DrawState::new();
        let hoisted_rebuild_then_old_inference = |s: &mut DrawState| -> (bool, bool) {
            let rebuilt = s.rebuilt(); // hoisted
            let inferred = s.is_dirty(); // ... but read AFTER, as the old code did
            (rebuilt, inferred)
        };
        s.mark_dirty();
        let (rebuilt, uploaded) = hoisted_rebuild_then_old_inference(&mut s);
        assert!(
            rebuilt,
            "the CPU data was rebuilt — that part always worked"
        );
        assert!(
            !uploaded,
            "and this is the defect: the inference reads false, so nothing is \
             uploaded and the viewport keeps showing stale or empty buffers"
        );
    }

    // ─── the debt must survive a frame that does not upload ──────────

    #[test]
    fn a_frame_whose_prepare_finds_no_gpu_state_leaves_the_upload_still_owed() {
        // prepare returns early without uploading when GpuState is absent;
        // the debt must remain owed, since Renderer::upload also sets
        // n_spheres/n_cylinders, which gate Renderer::draw.
        let mut s = DrawState::new();
        s.mark_dirty();

        let no_state = Gpu {
            state_present: false,
            prepare_runs: true,
        };
        let f = frame_gpu(&mut s, no_state);
        assert!(f.rebuilt, "the CPU data was rebuilt");
        assert!(f.signalled, "and the callback was told the buffers changed");
        assert!(
            !f.uploaded,
            "but `prepare` bailed before uploading anything"
        );
        assert!(
            s.needs_upload(),
            "SO THE DEBT MUST STILL BE OWED. If this fails, the flag was spent by \
             a frame that never uploaded and the geometry will never reach the GPU \
             until something re-dirties the scene."
        );

        // The next frame, with resources registered, pays it — with no further
        // `mark_dirty`.
        let f = frame(&mut s);
        assert!(!f.rebuilt, "nothing re-dirtied the scene");
        assert!(
            f.uploaded,
            "and yet the upload happens, because the debt survived"
        );
        assert!(!s.needs_upload(), "and is settled once");
    }

    #[test]
    fn consuming_at_callback_construction_loses_the_upload_forever() {
        // Identical to the case above, but settling the debt at callback
        // construction instead of after the upload runs.
        let mut s = DrawState::new();
        s.mark_dirty();

        let no_state = Gpu {
            state_present: false,
            prepare_runs: true,
        };
        let f = frame_consume_at_construction(&mut s, no_state);
        assert!(f.signalled, "the flag read true...");
        assert!(!f.uploaded, "...but nothing uploaded on this frame");
        assert!(
            !s.needs_upload(),
            "AND THIS IS THE BUG: the debt is gone. No later frame will upload, so \
             the viewport stays empty until a click re-dirties the scene — exactly \
             the reported symptom."
        );

        // Confirming the dead end: any number of good frames now upload nothing.
        for _ in 0..5 {
            let f = frame_consume_at_construction(&mut s, Gpu::ready());
            assert!(!f.uploaded, "still nothing — the opportunity was lost");
        }
    }

    #[test]
    fn a_frame_where_egui_never_runs_prepare_also_keeps_the_debt() {
        // egui need not run `prepare` for a callback whose rect it does not paint
        // (a zero-area viewport, an occluded window); the debt stays owed.
        let mut s = DrawState::new();
        s.mark_dirty();
        let not_painted = Gpu {
            state_present: true,
            prepare_runs: false,
        };
        let f = frame_gpu(&mut s, not_painted);
        assert!(!f.uploaded);
        assert!(
            s.needs_upload(),
            "unpainted frames do not discharge the debt"
        );
        assert!(frame(&mut s).uploaded, "the first painted frame does");
    }

    #[test]
    fn settling_is_idempotent_so_a_doubled_prepare_cannot_desynchronise_it() {
        // egui may run `prepare` more than once for a frame. Settling twice must
        // be harmless and must not leave the flag set for a redundant upload.
        let mut s = DrawState::new();
        s.mark_dirty();
        let debt = s.upload_debt();
        assert!(debt.is_owed());
        debt.settle();
        debt.settle();
        assert!(!debt.is_owed(), "settling twice is settling once");
        assert!(
            !s.needs_upload(),
            "and the state agrees, through the shared flag"
        );
    }

    #[test]
    fn the_debt_handle_and_the_state_are_the_same_flag() {
        // The handle handed to the callback must be a view on the state's own
        // debt, not a copy of it.
        let mut s = DrawState::new();
        frame(&mut s);
        let debt = s.upload_debt();
        assert!(!debt.is_owed());
        s.mark_dirty();
        s.rebuilt();
        assert!(
            debt.is_owed(),
            "raising the debt on the state is visible on the handle"
        );
        debt.settle();
        assert!(
            !s.needs_upload(),
            "and settling on the handle is visible on the state"
        );
    }

    #[test]
    fn a_clean_frame_rebuilds_nothing_and_uploads_nothing() {
        // The hoisted call is unconditional, so it must be free when there is
        // nothing to do; orbiting the camera must not trigger a re-upload.
        let mut s = DrawState::new();
        frame(&mut s);
        for _ in 0..10 {
            let f = frame(&mut s);
            assert!(!f.rebuilt, "a clean frame must not rebuild");
            assert!(
                !f.uploaded,
                "nor re-upload — a camera move is a uniform write only"
            );
        }
    }

    #[test]
    fn one_upload_per_rebuild_however_many_frames_pass() {
        let mut s = DrawState::new();
        frame(&mut s);
        s.mark_dirty();
        let mut uploads = 0;
        for _ in 0..5 {
            uploads += usize::from(frame(&mut s).uploaded);
        }
        assert_eq!(uploads, 1, "exactly one upload follows one invalidation");
    }

    #[test]
    fn a_rebuild_whose_frame_never_paints_still_owes_an_upload() {
        // If a frame rebuilds but returns before the viewport paints, the upload
        // must stay owed rather than being lost — it is a debt, not an event.
        let mut s = DrawState::new();
        s.mark_dirty();
        assert!(s.rebuilt());
        // The paint closure returned early; nothing settled the debt.
        assert!(s.needs_upload(), "still owed");
        assert!(
            frame(&mut s).uploaded,
            "and paid on the next frame that paints"
        );
    }

    #[test]
    fn marking_dirty_twice_before_a_rebuild_is_idempotent() {
        let mut s = DrawState::new();
        frame(&mut s);
        s.mark_dirty();
        s.mark_dirty();
        let f = frame(&mut s);
        assert!(f.rebuilt && f.uploaded);
        let f = frame(&mut s);
        assert!(!f.rebuilt && !f.uploaded);
    }
}
