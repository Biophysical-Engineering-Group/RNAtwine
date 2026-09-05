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
        Self { dirty: true, upload: UploadDebt::owed() }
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
#[path = "tests/drawstate.rs"]
mod tests;
