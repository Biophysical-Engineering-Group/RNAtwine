//! Model assembly: everything needed to relax one design and check the outcome.

pub mod build;

// Declared up front so concurrent porting tracks never contend over this file.
pub mod aform;
pub mod bending;
pub mod bkl_motif;
pub mod helixfit;
pub mod kissing_loop;
pub mod kl_diag;
pub mod kl_motif;
pub mod reference;
pub mod stacking;

pub use build::{CageCoverage, RelaxationCase, TemplateEntry, TemplateSource, Termination};
