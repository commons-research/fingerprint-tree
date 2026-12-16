//! Errors of the library entry point.

use thiserror::Error;

/// Why a Fingerprint tree could not be built.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[non_exhaustive]
pub enum Error {
    /// The number of ids differs from the number of Fingerprints.
    #[error("{ids} ids but {fingerprints} fingerprints")]
    LengthMismatch { ids: usize, fingerprints: usize },
    /// Two Structures share an id.
    #[error("duplicate id `{0}`")]
    DuplicateId(String),
    /// A Fingerprint has no counts at all.
    #[error("fingerprint of `{0}` has no counts")]
    EmptyFingerprint(String),
    /// A Fingerprint is not as long as the first one.
    #[error("fingerprint of `{id}` has {found} counts, expected {expected}")]
    RaggedFingerprint {
        id: String,
        expected: usize,
        found: usize,
    },
    /// A Fingerprint is all zeros, so its Distance to anything is undefined.
    #[error("fingerprint of `{0}` is a zero fingerprint")]
    ZeroFingerprint(String),
    /// The block size is 0.
    #[error("block size must be at least 1")]
    InvalidBlockSize,
}
