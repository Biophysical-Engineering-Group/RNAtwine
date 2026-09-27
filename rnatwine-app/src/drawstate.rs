//! The draw-staleness state machine, as a headless seam testable without a GPU.
//!
//! "The CPU data is stale" and "the GPU has not seen the current CPU data" are separate
//! facts, so hoisting the rebuild cannot silently stop the upload. The upload debt is
//! settled only by the code that performs the upload (egui may skip `prepare`), and is
//! idempotent: a doubled `prepare` cannot leave it set nor a skipped one clear it.
//!
//! Long-form notes: docs/app.md

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

/// The GPU's outstanding upload, shared with the paint callback: raised by `app.rs` while
/// rebuilding, cleared only by `CallbackTrait::prepare`, the one caller of
/// `renderer.upload(...)`. `Relaxed` suffices: this flag guards no other memory.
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

    /// Whether an upload is still outstanding. Does **not** consume it.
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

    /// A handle on the upload debt for the paint callback; unlike a `bool` snapshot it cannot
    /// be left un-settled by a frame that uploads nothing.
    #[must_use]
    pub fn upload_debt(&self) -> UploadDebt {
        self.upload.clone()
    }

    /// Record that the CPU-side data has just been rebuilt; returns whether it was. Raises the
    /// upload debt, so do not infer "needs upload" from dirtiness read after this call.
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
