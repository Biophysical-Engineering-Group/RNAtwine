//! Error type for the whole crate.

use std::path::PathBuf;

/// Crate-wide result alias.
pub type Result<T> = std::result::Result<T, Error>;

/// Everything that can go wrong reading a PyfuRNAce export or building a model.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// Filesystem failure, with the path attached (`io::Error` alone loses it).
    #[error("io error reading {path}: {source}")]
    Io {
        /// The file we were trying to read.
        path: PathBuf,
        /// Underlying OS error.
        #[source]
        source: std::io::Error,
    },

    /// A file was structurally wrong: too few lines, a row with fewer than the
    /// nine required columns, a malformed number.
    #[error("{path}: {msg}")]
    Format {
        /// The offending file.
        path: PathBuf,
        /// What was wrong.
        msg: String,
    },

    /// The `Pseudoknots info:` block was missing or would not parse.
    ///
    /// Python raises `ValueError("no 'Pseudoknots info:' section found")` here.
    #[error("{path}: {msg}")]
    Pseudoknots {
        /// The offending `.txt`.
        path: PathBuf,
        /// What was wrong.
        msg: String,
    },

    /// A kissing loop's two halves were not antiparallel.
    ///
    /// This is shared rule 2 of the port brief and it fails **quietly** if not
    /// checked: a parallel pairing gives a plausible mean distance on an open
    /// loop and only surfaces later as a scrambled twist profile.
    #[error("kissing loop {key}: pairing is not antiparallel ({detail})")]
    ParallelPairing {
        /// The KL's assignment key.
        key: String,
        /// Which indices gave it away.
        detail: String,
    },

    /// A model was built with inconsistent array lengths.
    #[error("inconsistent model: {0}")]
    Inconsistent(String),
}

impl Error {
    pub(crate) fn io(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Error::Io {
            path: path.into(),
            source,
        }
    }
    pub(crate) fn format(path: impl Into<PathBuf>, msg: impl Into<String>) -> Self {
        Error::Format {
            path: path.into(),
            msg: msg.into(),
        }
    }
    pub(crate) fn pk(path: impl Into<PathBuf>, msg: impl Into<String>) -> Self {
        Error::Pseudoknots {
            path: path.into(),
            msg: msg.into(),
        }
    }
}
