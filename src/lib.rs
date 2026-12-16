//! Fingerprint trees: neighbour-joining trees over count Fingerprints.
//!
//! [`build_tree`] takes Structure ids and their Fingerprints and returns the edges of a rooted
//! tree whose Leaves are the Structures. Branch lengths come from canonical neighbour joining on
//! Tanimoto Distances (`1 − Σmin / Σmax`); the tree is rooted at the midpoint of its longest
//! leaf-to-leaf path. Negative neighbour-joining lengths become 0, the deficit going to the
//! sibling edge. iTOL rejects zero-length branches, so every length left at or below 0, twin edges
//! included, becomes ε: half the smallest positive Distance among the distinct Fingerprints (1/2
//! when there are fewer than two). Positive lengths are untouched.
//!
//! Structures with a Zero fingerprint are left out of the tree and listed in
//! [`FingerprintTree::dropped`]. Twins (identical Fingerprints) are merged before neighbour
//! joining, so it sees distinct Fingerprints only, and expanded afterwards: Twins hang as the only
//! children of one shared parent, which sits where the merged Leaf sat, on edges of length ε.
//!
//! Internal nodes are named `n<k>` and never collide with an id. With a fixed input the output is
//! the same on every run and for every rayon thread count; set the thread count by running
//! [`build_tree`] inside a rayon thread pool.

mod distance;
mod epsilon;
mod error;
mod nj;
mod tree;
mod twins;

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
    /// Ids of Structures with a Zero fingerprint, left out of the tree, in input order.
    pub dropped: Vec<String>,
}

/// Builds the Fingerprint tree of `ids` and their `fingerprints`.
///
/// Distances are computed between all pairs of distinct Fingerprints, so memory grows with the
/// square of their number.
///
/// # Errors
///
/// [`Error::LengthMismatch`] when `ids` and `fingerprints` differ in length,
/// [`Error::DuplicateId`] for a repeated id, and [`Error::EmptyFingerprint`] and
/// [`Error::RaggedFingerprint`] when Fingerprints are empty or differ in length.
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
    }

    let (kept, dropped): (Vec<usize>, Vec<usize>) =
        (0..ids.len()).partition(|&s| fingerprints[s].as_ref().iter().any(|&count| count != 0));
    let names: Vec<&str> = kept.iter().map(|&s| ids[s].as_ref()).collect();
    let kept_fingerprints: Vec<&[u32]> = kept.iter().map(|&s| fingerprints[s].as_ref()).collect();

    // The algorithm sees distinct Fingerprints only; Twins are expanded in the finished tree.
    let twins = twins::Twins::merge(&kept_fingerprints);
    let distinct: Vec<&[u32]> = twins
        .representatives()
        .into_iter()
        .map(|s| kept_fingerprints[s])
        .collect();
    let matrix = distance::distance_matrix(&distinct);
    let unrooted = twins.expand(&nj::neighbour_joining(matrix, distinct.len()));
    let mut edges = tree::rooted_edges(&unrooted, &names);
    // Twin edges are 0 until here, so rooting is not shifted by ε.
    if edges.iter().any(|edge| edge.branch_length <= 0.0) {
        let epsilon = epsilon::epsilon(&distinct);
        for edge in edges.iter_mut().filter(|edge| edge.branch_length <= 0.0) {
            edge.branch_length = epsilon;
        }
    }
    Ok(FingerprintTree {
        edges,
        dropped: dropped
            .into_iter()
            .map(|s| ids[s].as_ref().to_owned())
            .collect(),
    })
}
