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
//! [`FingerprintTree::blocks`] lists the Structure ids of each Block of the partition behind the
//! tree.
//!
//! Internal nodes are named `n<k>` and never collide with an id. With a fixed input the output is
//! the same on every run and for every rayon thread count; set the thread count by running
//! [`build_tree`] inside a rayon thread pool.

mod distance;
mod epsilon;
mod error;
mod nj;
mod partition;
mod splice;
mod tree;
mod twins;

use std::collections::HashSet;

pub use error::Error;

/// Settings of [`build_tree`]. Later versions add fields, so construct it with
/// [`Options::default`] and the `with_*` methods.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Options {
    /// Largest number of Fingerprints joined by one neighbour-joining run (default 2,000, at
    /// least 1). Inputs of at most this size give exact neighbour joining; larger ones are
    /// partitioned into blocks of at most this size.
    pub block_size: usize,
    /// Seed of all randomness in the partitioning (default 0).
    pub seed: u64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            block_size: 2000,
            seed: 0,
        }
    }
}

impl Options {
    /// Sets [`Options::block_size`].
    #[must_use]
    pub fn with_block_size(mut self, block_size: usize) -> Self {
        self.block_size = block_size;
        self
    }

    /// Sets [`Options::seed`].
    #[must_use]
    pub fn with_seed(mut self, seed: u64) -> Self {
        self.seed = seed;
        self
    }
}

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
    /// Structure ids of each Block, in Block order: the partition's fixed cluster order, read
    /// from the partition the tree was built from. A Block lists the Twins of its Fingerprints
    /// and leaves out Structures with a Zero fingerprint. An input of at most
    /// [`Options::block_size`] distinct Fingerprints is one Block holding every kept Structure;
    /// no kept Structure gives no Block.
    pub blocks: Vec<Vec<String>>,
    /// Ids of Structures with a Zero fingerprint, left out of the tree, in input order.
    pub dropped: Vec<String>,
}

/// Builds the Fingerprint tree of `ids` and their `fingerprints`.
///
/// Up to [`Options::block_size`] distinct Fingerprints are joined exactly, which needs all their
/// pairwise Distances. Beyond that they are partitioned into blocks (recursive Tanimoto k-means)
/// that are joined separately and spliced together, so peak memory is O(n + T·B²) for n Structures,
/// block size B and T rayon threads: one block's Distances per thread.
///
/// # Errors
///
/// [`Error::LengthMismatch`] when `ids` and `fingerprints` differ in length,
/// [`Error::InvalidBlockSize`] for a block size of 0, [`Error::DuplicateId`] for a repeated id,
/// and [`Error::EmptyFingerprint`] and [`Error::RaggedFingerprint`] when Fingerprints are empty
/// or differ in length.
pub fn build_tree<I, F>(
    ids: &[I],
    fingerprints: &[F],
    options: &Options,
) -> Result<FingerprintTree, Error>
where
    I: AsRef<str>,
    F: AsRef<[u32]> + Sync,
{
    if options.block_size == 0 {
        return Err(Error::InvalidBlockSize);
    }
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
    // Blocks as groups of distinct Fingerprints, in Block order.
    let (joined, groups): (_, Vec<Vec<usize>>) = if distinct.len() <= options.block_size {
        let matrix = distance::distance_matrix(&distinct);
        let joined = nj::neighbour_joining(matrix, distinct.len());
        (joined, vec![(0..distinct.len()).collect()])
    } else {
        let top = partition::partition(&distinct, options.block_size, options.seed);
        let groups = top.blocks().into_iter().map(<[usize]>::to_vec).collect();
        (splice::partitioned_tree(&distinct, &top), groups)
    };
    let blocks: Vec<Vec<String>> = groups
        .iter()
        .filter(|group| !group.is_empty())
        .map(|group| {
            group
                .iter()
                .flat_map(|&g| twins.members(g))
                .map(|&s| names[s].to_owned())
                .collect()
        })
        .collect();
    let unrooted = twins.expand(&joined);
    let mut edges = tree::rooted_edges(&unrooted, &names, &seen);
    // Twin edges are 0 until here, so rooting is not shifted by ε.
    if edges.iter().any(|edge| edge.branch_length <= 0.0) {
        let epsilon = epsilon::epsilon(&distinct);
        for edge in edges.iter_mut().filter(|edge| edge.branch_length <= 0.0) {
            edge.branch_length = epsilon;
        }
    }
    Ok(FingerprintTree {
        edges,
        blocks,
        dropped: dropped
            .into_iter()
            .map(|s| ids[s].as_ref().to_owned())
            .collect(),
    })
}
