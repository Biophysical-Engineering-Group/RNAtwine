//! Physics terms and the solver.
//!
//! Phase 0 lands [`elastic::ElasticModel`] — the network's data — but **not**
//! `energy_gradient`; a later track owns that.

pub mod elastic;

// Declared up front so three concurrent porting tracks never contend over this
// file. Each module names its owning track in its own header; see the ownership
// table in PORT_LOG.md.
pub mod bendbalance;
pub mod capsule;
pub mod chirality;
pub mod coaxstack;
pub mod contact;
pub mod crossover;
pub mod curl;
pub mod gradcheck;
pub mod graph;
pub mod junction;
pub mod klformed;
pub mod kllinker;
pub mod klregister;
pub mod lbfgs;
pub mod neighbor;
pub mod propeller;
pub mod rigid;
pub mod term;
pub mod termcheck;
pub mod twist;

pub use elastic::{BendTriples, ElasticModel, MaxDev, OptionalTerms, StretchEdges, TERM_ORDER};
pub use term::Term;
