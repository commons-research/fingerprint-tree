//! Merging Twins before neighbour joining and expanding them afterwards.
//!
//! The algorithm sees one Leaf per distinct Fingerprint. [`Twins::merge`] groups Structures by
//! Fingerprint; [`Twins::expand`] turns the tree of the distinct Fingerprints back into a tree of
//! Structures: a Leaf of a group with several Structures becomes an internal node whose only
//! children are those Structures, joined by edges of length 0 (the *twin edges*).

use std::collections::HashMap;

use crate::tree::Unrooted;

/// Structures grouped by identical Fingerprint.
pub(crate) struct Twins {
    /// Structure indices of each group, in input order; groups ordered by first member.
    groups: Vec<Vec<usize>>,
}

impl Twins {
    /// Groups the Structures `0..fingerprints.len()` by Fingerprint.
    pub(crate) fn merge<F: AsRef<[u32]>>(fingerprints: &[F]) -> Self {
        let mut group_of: HashMap<&[u32], usize> = HashMap::new();
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for (structure, fingerprint) in fingerprints.iter().enumerate() {
            let next = groups.len();
            let group = *group_of.entry(fingerprint.as_ref()).or_insert(next);
            if group == next {
                groups.push(Vec::new());
            }
            groups[group].push(structure);
        }
        Twins { groups }
    }

    /// The Structure standing for each group in neighbour joining: its first member.
    pub(crate) fn representatives(&self) -> Vec<usize> {
        self.groups.iter().map(|group| group[0]).collect()
    }

    /// Expands `tree`, whose Leaf `g` is group `g`, to a tree whose Leaf `s` is Structure `s`.
    ///
    /// Internal nodes keep their relative order and come after the Leaves; the parents of Twins
    /// follow them. The twin edges are the last edges of the result, in the range
    /// [`Unrooted::twin_edges`].
    pub(crate) fn expand(&self, tree: &Unrooted) -> Unrooted {
        debug_assert_eq!(tree.leaves, self.groups.len());
        let structures: usize = self.groups.iter().map(Vec::len).sum();
        let internal = tree.nodes - tree.leaves;
        let mut parents = structures + internal;
        // The node that takes the place of each group's Leaf.
        let place: Vec<usize> = self
            .groups
            .iter()
            .map(|group| match group[..] {
                [only] => only,
                _ => {
                    parents += 1;
                    parents - 1
                }
            })
            .collect();
        let node = |n: usize| {
            if n < tree.leaves {
                place[n]
            } else {
                n - tree.leaves + structures
            }
        };

        let mut edges: Vec<(usize, usize, f64)> = tree
            .edges
            .iter()
            .map(|&(a, b, length)| (node(a), node(b), length))
            .collect();
        let start = edges.len();
        for (group, &parent) in self.groups.iter().zip(&place) {
            if group.len() > 1 {
                edges.extend(group.iter().map(|&member| (member, parent, 0.0)));
            }
        }
        Unrooted {
            leaves: structures,
            nodes: parents,
            twin_edges: start..edges.len(),
            edges,
        }
    }
}
