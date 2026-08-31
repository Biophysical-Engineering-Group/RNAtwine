//! The draw-staleness state machine, as a headless seam.
//!
//! # Why this module exists
//!
//! `RnatwineApp` cannot be constructed in a test: `RnatwineApp::new` takes an
//! `eframe::CreationContext` and expects a live wgpu render state to register its
//! callback resources with. On this machine there is no GPU at all
//! (`MTLCreateSystemDefaultDevice()` returns NULL), so the GUI can neither run nor
//! be screenshotted. A bug in *when* the geometry is rebuilt therefore has nowhere
//! to be caught unless the rule is separable from the widgets — so it is separated
//! here, and `app.rs` holds one of these instead of two loose booleans.
//!
//! # The bug this was written for
//!
//! Reported as: after loading a design, the structure does not appear once Solve
//! finishes until the user clicks the View tab.
//!
//! The mechanism was **not** that the rebuild was gated on the View tab — the
//! viewport closure in `fn ui` runs unconditionally every frame, whichever tab is
//! showing, so the CPU-side instance data was in fact being rebuilt. What was
//! gated was the **GPU upload**. The paint site derived its "the instance buffers
//! changed" flag by reading `draw_dirty` immediately *before* calling the rebuild
//! that clears it:
//!
//! ```text
//! let uploaded = self.draw_dirty;   // true only if this frame found work
//! self.rebuild_if_needed();         // ... which it then does, clearing the flag
//! ```
//!
//! That coupling is what broke. Two facts were being carried by one boolean:
//! "the CPU data is stale" and "the GPU has not seen the current CPU data". They
//! coincide only while the rebuild happens at the paint site. [`DrawState`] splits
//! them, so hoisting the rebuild earlier in the frame — which is what makes the
//! geometry ready regardless of the active tab — cannot silently stop the upload.
//!
//! Tab switching is deliberately **not** modelled here. Landing on Results or
//! Compare after a solve is intended behaviour; the fix is that the geometry is
//! ready whichever tab shows, not that the tab stops changing.
//!
//! # The SECOND defect, Phase 10: a consumed debt that was never paid
//!
//! The user reported the same symptom again after Phase 9. Phase 9's two changes
//! — hoist the rebuild, and raise the upload flag in [`DrawState::rebuilt`] —
//! were both correct and are both still here. But the flag was still being
//! **consumed in the wrong place**.
//!
//! `app.rs` called `take_upload()` — a `mem::replace(&mut needs_upload, false)` —
//! where it *constructed* the paint callback, and passed the resulting boolean in
//! as `SceneCallback::instances_dirty`. The actual `renderer.upload(...)` happens
//! later and elsewhere, inside `CallbackTrait::prepare`, which egui runs on its
//! own schedule. Between those two points sit paths that reach neither:
//!
//! * `prepare` opens by looking up its `GpuState` in the callback resources and
//!   returning early when it is absent — no upload, and it returns having
//!   uploaded nothing while the flag is already spent.
//! * the paint site itself returns early after the consume, when `loaded` is
//!   `None` — the callback is never even constructed.
//! * egui need not run `prepare` at all for a callback whose rect it does not
//!   paint.
//!
//! On any such frame the debt was **already spent** and the geometry never
//! reached the GPU. `Renderer::upload` is also what sets `n_spheres` /
//! `n_cylinders`, and `Renderer::draw` early-returns when those are zero, so a
//! lost upload on a first solve leaves an *empty* viewport rather than a stale
//! one — which is what was reported. Clicking in the viewport cured it because
//! the pick branch calls `mark_dirty()` again, re-arming the debt for the next
//! frame.
//!
//! The fix: **the upload debt is settled by the code that performs the upload,
//! not by the code that hopes one will happen.** The debt lives in an
//! [`UploadDebt`] — a shared flag with interior mutability, because `prepare`
//! takes `&self` — which the paint site *reads* and hands to the callback, and
//! which is cleared on the far side of `renderer.upload(...)` having actually
//! run. A frame that bails anywhere in between leaves the debt owed, and the
//! next frame that does reach the upload pays it.
//!
//! `is_owed` / `settle` is a debt, not an event: idempotent, so a doubled
//! `prepare` cannot leave the flag set and a skipped one cannot clear it.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

/// The GPU's outstanding upload, shared with the paint callback.
///
/// Shared and interior-mutable because the two ends live in different places:
/// `app.rs` raises the debt from `&mut self` while rebuilding, and
/// `CallbackTrait::prepare` — which takes `&self`, and which egui may run on
/// another thread — is the only code that can honestly clear it, because it is
/// the only code that calls `renderer.upload(...)`.
///
/// `Relaxed` ordering is sufficient: this flag guards no other memory. The
/// instance data itself travels in the callback's own `Arc<DrawData>`, which
/// carries its own synchronisation.
#[derive(Debug, Clone, Default)]
pub struct UploadDebt(Arc<AtomicBool>);

impl UploadDebt {
    /// A debt already owed — the startup state, where nothing has been uploaded.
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
    /// Does **not** consume it. See the module docs for the Phase 10 defect that
    /// came of consuming at a site that might not go on to upload.
    #[must_use]
    pub fn is_owed(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }

    /// Clear the debt. **Only** for code that has just performed the upload.
    pub fn settle(&self) {
        self.0.store(false, Ordering::Relaxed);
    }
}

/// Whether the instance data is current, and whether the GPU has it.
///
/// Two separate facts. See the module docs for the defect that came of conflating
/// them, and for the second defect that came of settling the second one early.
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
    /// The callback reads it in `prepare` and settles it there, after the upload
    /// has actually run. Handing out a handle rather than a `bool` is the Phase 10
    /// fix: a boolean snapshot cannot be un-consumed when the frame that took it
    /// turns out not to upload anything.
    #[must_use]
    pub fn upload_debt(&self) -> UploadDebt {
        self.upload.clone()
    }

    /// Record that the CPU-side data has just been rebuilt.
    ///
    /// Returns whether a rebuild actually happened, which is what the frame uses to
    /// decide whether to request a repaint: a solve completing on a worker thread,
    /// or a click in a side panel, need not be followed by another frame otherwise,
    /// and the rebuilt geometry would sit in the buffer until the user moved the
    /// mouse.
    ///
    /// **Raising the upload debt here is the Phase 9 half of the fix.** It is the
    /// step the pre-Phase-9 code left to an inference at the paint site.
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

    /// Whether the GPU-side callback resources exist yet, and whether egui runs
    /// the callback's `prepare` at all this frame.
    ///
    /// Both are real conditions in `app.rs`: `prepare` looks its `GpuState` up in
    /// egui's callback resources and returns early when it is absent, and egui is
    /// under no obligation to run `prepare` for a callback whose rect it does not
    /// paint.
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

    /// What one frame did. `uploaded` is the only honest measure of "the geometry
    /// reached the GPU" — it is set where `renderer.upload(...)` is called.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    struct Frame {
        rebuilt: bool,
        /// `instances_dirty` as passed into the callback.
        signalled: bool,
        /// `renderer.upload(...)` actually ran.
        uploaded: bool,
    }

    /// One frame of `fn ui`, in the order the real one runs, THROUGH `prepare`.
    ///
    /// Modelling `prepare` is what Phase 10 added. The Phase 9 tests stopped at
    /// the paint site, where `take_upload()` was called — so a flag consumed there
    /// and never acted upon looked identical to a successful upload, and the
    /// second defect was invisible to them.
    ///
    /// Returns [`Frame`].
    fn frame_gpu(s: &mut DrawState, gpu: Gpu) -> Frame {
        // Hoisted rebuild, before any panel draws (Phase 9).
        let rebuilt = s.rebuilt();

        // ... panels draw ... then the viewport paint closure builds the callback.
        let debt = s.upload_debt();
        let signalled = debt.is_owed();

        // egui runs `prepare` when and if it paints the callback's rect.
        let mut uploaded = false;
        if gpu.prepare_runs {
            // Inside `prepare`, both gates must hold: no GpuState means an early
            // return having uploaded nothing, and an unsignalled frame skips the
            // upload call. Only when both pass does
            // `renderer.upload(...)` RUN — which is the only place the debt may
            // be settled, and the whole point of this model.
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

    /// The pre-Phase-10 arrangement, for the regression test below: the debt is
    /// CONSUMED at callback construction, and `prepare` merely acts on the
    /// boolean it was handed.
    fn frame_consume_at_construction(s: &mut DrawState, gpu: Gpu) -> Frame {
        let rebuilt = s.rebuilt();
        // `take_upload()` was a `mem::replace(&mut needs_upload, false)`.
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
        // THE PHASE 9 REGRESSION TEST. A freshly loaded design, solved: the state
        // is marked dirty by `poll_solve`'s Done arm, the app switches to Results
        // or Compare, and NO View-tab interaction occurs. One frame must both
        // rebuild and upload, or the structure is not on screen.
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
        // The first bug, reproduced against the old shape. Kept as a test because
        // it is the evidence that the fix addresses the reported symptom rather
        // than merely being a tidier arrangement: with the rebuild hoisted but the
        // upload still INFERRED from the dirty flag, the rebuild happens and the
        // upload never does.
        let mut s = DrawState::new();
        let hoisted_rebuild_then_old_inference = |s: &mut DrawState| -> (bool, bool) {
            let rebuilt = s.rebuilt(); // hoisted, as Phase 9 does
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

    // ─── Phase 10: the debt must survive a frame that does not upload ──────────

    #[test]
    fn a_frame_whose_prepare_finds_no_gpu_state_leaves_the_upload_still_owed() {
        // THE PHASE 10 REGRESSION TEST, and the one that fails on the arrangement
        // this phase replaced.
        //
        // The reported symptom: after a solve, nothing is drawn until the user
        // clicks in the viewport. `prepare` returns early when its `GpuState` is
        // absent from egui's callback resources, having uploaded nothing. If the
        // upload flag was consumed at callback CONSTRUCTION, that frame spends the
        // debt and no later frame knows an upload is still owed — the viewport
        // stays empty, because `Renderer::upload` is also what sets `n_spheres`
        // and `n_cylinders`, and `Renderer::draw` early-returns when they are 0.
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
        // `mark_dirty`, which is the point: the user should not have to click.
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
        // The defect itself, reproduced against the pre-Phase-10 shape. This is
        // the test that would have caught it: identical to the case above, but
        // settling the debt where the old `take_upload()` call sat.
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
        // The other lost-opportunity path: egui need not run `prepare` for a
        // callback whose rect it does not paint (a zero-area viewport, an occluded
        // window). Same requirement — the debt is owed until an upload happens.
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
        // egui may run `prepare` more than once for a frame (multi-viewport, a
        // re-layout). Settling twice must be harmless, and must not leave the flag
        // set for a second upload of data the GPU already has.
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
        // debt, not a copy of it. A copy is how the Phase 10 defect happened.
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
        // The other half of the requirement: the hoisted call is unconditional, so
        // it must be free when there is nothing to do. Orbiting the camera does not
        // change the instance data and must not re-upload it.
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
        // If a frame rebuilds but returns before the viewport paints (the real `ui`
        // returns early when `loaded` is None), the upload must stay owed rather
        // than being lost. This is what makes the two flags safe to separate — the
        // upload is a debt, not an event.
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
