//! Errors from the atomistic exporter.

/// The crate's result alias.
pub type Result<T> = std::result::Result<T, Error>;

/// What can go wrong exporting a design.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// A residue library or template PDB could not be read as expected.
    #[error("residue library: {0}")]
    Library(String),

    /// A template PDB does not correspond 1:1 with the design.
    ///
    /// Fatal rather than a warning, and deliberately so: Python's
    /// `template_atoms` raises here because a silent off-by-one would corrupt
    /// every downstream placement, and correspondence is the whole value of
    /// passing a template.
    #[error("template mismatch: {0}")]
    Template(String),

    /// The design's own arrays disagree — a coordinate count against a topology,
    /// a sequence against a nucleotide count.
    #[error("inconsistent design: {0}")]
    Inconsistent(String),

    /// Writing the output file failed.
    #[error("writing {path}: {source}")]
    Io {
        /// The path being written.
        path: String,
        /// The underlying failure.
        #[source]
        source: std::io::Error,
    },

    /// Propagated from `rnatwine-core`.
    #[error(transparent)]
    Core(#[from] rnatwine_core::Error),
}
