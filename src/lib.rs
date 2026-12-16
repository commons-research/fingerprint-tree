//! Fingerprint trees: neighbour-joining trees over count Fingerprints.
//!
//! [`build_tree`] takes Structure ids and their Fingerprints and returns the edges of a rooted
//! tree whose Leaves are the Structures. Branch lengths come from canonical neighbour joining on
//! Tanimoto Distances (`1 − Σmin / Σmax`); the tree is rooted at the midpoint of its longest
//! leaf-to-leaf path. Negative neighbour-joining lengths become 0, the deficit going to the
//! sibling edge.
//!
//! Internal nodes are named `n<k>` and never collide with an id. With a fixed input the output is
//! the same on every run and for every rayon thread count; set the thread count by running
//! [`build_tree`] inside a rayon thread pool.

mod distance;
mod error;
mod nj;
mod tree;

use std::collections::HashSet;

pub use error::Error;

/// Settings of [`build_tree`]. Later versions add fields, so construct it with
/// [`Options::default`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Options {}

/// One branch of the tree.
#[derive(Debug, Clone, PartialEq)]
pub struct Edge {
    /// The node below the branch: a Structure id or an internal node `n<k>`.
    pub child: String,
    /// The node above the branch. The root appears only here.
    pub parent: String,
    /// Length of the branch.
    pub branch_length: f64,
}

/// A built Fingerprint tree.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct FingerprintTree {
    /// Branches in preorder from the root; empty for fewer than two Leaves.
    pub edges: Vec<Edge>,
    /// Ids of Structures left out of the tree.
    pub dropped: Vec<String>,
}

/// Builds the Fingerprint tree of `ids` and their `fingerprints`.
///
/// Distances are computed between all pairs, so memory grows with the square of the number of
/// Structures.
///
/// # Errors
///
/// [`Error::LengthMismatch`] when `ids` and `fingerprints` differ in length,
/// [`Error::DuplicateId`] for a repeated id, [`Error::EmptyFingerprint`] and
/// [`Error::RaggedFingerprint`] when Fingerprints are empty or differ in length, and
/// [`Error::ZeroFingerprint`] for an all-zero Fingerprint.
pub fn build_tree<I, F>(
    ids: &[I],
    fingerprints: &[F],
    _options: &Options,
) -> Result<FingerprintTree, Error>
where
    I: AsRef<str>,
    F: AsRef<[u32]> + Sync,
{
    if ids.len() != fingerprints.len() {
        return Err(Error::LengthMismatch {
            ids: ids.len(),
            fingerprints: fingerprints.len(),
        });
    }
    let mut seen = HashSet::with_capacity(ids.len());
    for id in ids {
        if !seen.insert(id.as_ref()) {
            return Err(Error::DuplicateId(id.as_ref().to_owned()));
        }
    }
    let expected = fingerprints.first().map_or(0, |f| f.as_ref().len());
    for (id, fingerprint) in ids.iter().zip(fingerprints) {
        let counts = fingerprint.as_ref();
        if counts.len() != expected {
            return Err(Error::RaggedFingerprint {
                id: id.as_ref().to_owned(),
                expected,
                found: counts.len(),
            });
        }
        if counts.is_empty() {
            return Err(Error::EmptyFingerprint(id.as_ref().to_owned()));
        }
        if counts.iter().all(|&c| c == 0) {
            return Err(Error::ZeroFingerprint(id.as_ref().to_owned()));
        }
    }

    let names: Vec<&str> = ids.iter().map(AsRef::as_ref).collect();
    let matrix = distance::distance_matrix(fingerprints);
    let unrooted = nj::neighbour_joining(matrix, names.len());
    Ok(FingerprintTree {
        edges: tree::rooted_edges(&unrooted, &names),
        dropped: Vec::new(),
    })
}
