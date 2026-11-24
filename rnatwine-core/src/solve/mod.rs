//! Physics terms and the solver.
//!
//! [`elastic::ElasticModel`] holds the network's data; energy gradient computation lives elsewhere.

pub mod elastic;

pub mod axisbend;
pub mod barrier;
pub mod bendbalance;
pub mod cageramp;
pub mod capsule;
pub mod chirality;
pub mod coaxstack;
pub mod contact;
pub mod crossover;
pub mod curl;
pub mod curvature;
pub mod density;
pub mod dombend;
pub mod gradcheck;
pub mod graph;
pub mod hessian;
pub mod junction;
pub mod klformed;
pub mod kllinker;
pub mod klregister;
pub mod lbfgs;
pub mod modes;
pub mod natural;
pub mod neighbor;
pub mod pool;
pub mod precond;
pub mod propeller;
pub mod rigid;
pub mod sparse_ldlt;
pub mod steric;
pub mod symmetry;
pub mod term;
pub mod termcheck;
pub mod twist;
pub mod xobend;

pub use elastic::{
    BendTriples, ElasticModel, MaxDev, OptionalTerms, StretchEdges, WallBand, TERM_ORDER,
};
pub use term::Term;
