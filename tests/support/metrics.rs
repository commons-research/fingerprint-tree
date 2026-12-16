//! Tree metrics shared by integration tests and examples. Test tooling, not library API: include
//! it with `#[path = "support/metrics.rs"] mod metrics;` (from `tests/`) or
//! `#[path = "../tests/support/metrics.rs"] mod metrics;` (from `examples/`).
//!
//! Trees are edge lists; a [`LeafIndex`] numbers the Leaves that both trees under comparison share.

// Each includer uses a subset of the metrics.
#![allow(dead_code)]

use std::collections::{HashMap, HashSet};

use fingerprint_tree::Edge;

/// Maps each Leaf's Structure id to its position in the shared Leaf order.
pub type LeafIndex<'a> = HashMap<&'a str, usize>;

/// Numbers `ids` in order.
pub fn leaf_index(ids: &[String]) -> LeafIndex<'_> {
    ids.iter()
        .enumerate()
        .map(|(i, id)| (id.as_str(), i))
        .collect()
}

/// The non-trivial unrooted bipartitions of a tree, each as the bitset over `index` of the side
/// that does not contain leaf 0. Multifurcations (Twins) simply contribute fewer bipartitions;
/// the two edges at a degree-2 root describe one bipartition and collapse in the set.
pub fn bipartitions(edges: &[Edge], index: &LeafIndex<'_>) -> HashSet<Vec<u64>> {
    let leaves = index.len();
    let words = leaves.div_ceil(64);
    let mut children: HashMap<&str, Vec<&str>> = HashMap::new();
    let mut non_roots = HashSet::new();
    for edge in edges {
        children.entry(&edge.parent).or_default().push(&edge.child);
        non_roots.insert(edge.child.as_str());
    }
    let root = edges
        .iter()
        .map(|e| e.parent.as_str())
        .find(|p| !non_roots.contains(p))
        .unwrap();

    // Iterative postorder: a node's set is the union of its children's.
    let mut order = vec![root];
    let mut at = 0;
    while at < order.len() {
        if let Some(below) = children.get(order[at]) {
            order.extend(below);
        }
        at += 1;
    }
    let mut sets: HashMap<&str, Vec<u64>> = HashMap::new();
    let mut found = HashSet::new();
    for &node in order.iter().rev() {
        let mut set = vec![0u64; words];
        match index.get(node) {
            Some(&leaf) => set[leaf / 64] |= 1 << (leaf % 64),
            None => {
                for child in &children[node] {
                    for (word, other) in set.iter_mut().zip(&sets.remove(child).unwrap()) {
                        *word |= other;
                    }
                }
            }
        }
        let size: usize = set
            .iter()
            .map(|w| usize::try_from(w.count_ones()).unwrap())
            .sum();
        if node != root && size >= 2 && size + 2 <= leaves {
            let mut split = set.clone();
            if split[0] & 1 == 1 {
                // Take the complement, keeping the padding bits of the last word clear.
                for word in &mut split {
                    *word = !*word;
                }
                if !leaves.is_multiple_of(64) {
                    split[words - 1] &= (1u64 << (leaves % 64)) - 1;
                }
            }
            found.insert(split);
        }
        sets.insert(node, set);
    }
    found
}

/// Robinson–Foulds distance divided by its maximum, the total number of non-trivial
/// bipartitions of both trees (which is the maximum also for non-binary trees).
pub fn normalised_rf(a: &[Edge], b: &[Edge], ids: &[String]) -> f64 {
    let index = leaf_index(ids);
    let (a, b) = (bipartitions(a, &index), bipartitions(b, &index));
    let shared = a.intersection(&b).count();
    let distance = a.len() + b.len() - 2 * shared;
    let (distance, maximum) = (
        u32::try_from(distance).unwrap(),
        u32::try_from(a.len() + b.len()).unwrap(),
    );
    f64::from(distance) / f64::from(maximum)
}

/// Clade sizes (in Leaves) of the bands of the clade tables: label, then smallest and largest
/// size, both inclusive. Same bands as `BANDS` in `examples/pathway_purity.rs`, so the reports
/// line up; keep the two in step.
pub const BANDS: [(&str, usize, usize); 4] = [
    ("2–9", 2, 9),
    ("10–99", 10, 99),
    ("100–999", 100, 999),
    ("≥1000", 1000, usize::MAX),
];

/// The set of Leaves named by `ids`, as a bitset over `index`.
pub fn leaf_set<'a>(ids: impl IntoIterator<Item = &'a str>, index: &LeafIndex<'_>) -> Vec<u64> {
    let mut set = vec![0u64; index.len().div_ceil(64)];
    for id in ids {
        let leaf = index[id];
        set[leaf / 64] |= 1 << (leaf % 64);
    }
    set
}

/// The number of Leaves in a bitset.
pub fn clade_size(set: &[u64]) -> usize {
    set.iter()
        .map(|w| usize::try_from(w.count_ones()).unwrap())
        .sum()
}

/// The non-trivial clades of a tree, sorted. A clade is the smaller side of a non-trivial
/// unrooted bipartition (see [`bipartitions`]); the side without leaf 0 when both sides are
/// equal. The unrooted view is the only one two trees with different roots can share, and the
/// smaller side is the part of the Leaves the bipartition singles out, whichever way the tree is
/// rooted, so a clade's size does not depend on where the root sits.
pub fn clades(edges: &[Edge], index: &LeafIndex<'_>) -> Vec<Vec<u64>> {
    let leaves = index.len();
    let mut found: Vec<Vec<u64>> = bipartitions(edges, index)
        .into_iter()
        .map(|mut side| {
            if 2 * clade_size(&side) > leaves {
                for word in &mut side {
                    *word = !*word;
                }
                if !leaves.is_multiple_of(64) {
                    *side.last_mut().unwrap() &= (1u64 << (leaves % 64)) - 1;
                }
            }
            side
        })
        .collect();
    found.sort_unstable();
    found
}

/// A tree prepared to measure how far Leaf sets are from its clades.
///
/// The transfer distance of a Leaf set `A` to a tree is the fewest Leaves to add to or remove
/// from `A` to make it a clade of the tree, counting every subtree (single Leaves included, so
/// the distance never exceeds `|A| - 1`) and either side of each bipartition, so it is at most
/// half the Leaves. It is 0 exactly when `A` is a clade of the tree.
pub struct Topology {
    leaves: usize,
    /// Parent of each node, `usize::MAX` for the root. Nodes are numbered so that every node
    /// precedes its parent.
    parent: Vec<usize>,
    /// Leaves under each node.
    size: Vec<usize>,
    /// The node of each Leaf of the index.
    leaf_node: Vec<usize>,
}

impl Topology {
    pub fn new(edges: &[Edge], index: &LeafIndex<'_>) -> Self {
        let mut children: HashMap<&str, Vec<&str>> = HashMap::new();
        let mut non_roots = HashSet::new();
        for edge in edges {
            children.entry(&edge.parent).or_default().push(&edge.child);
            non_roots.insert(edge.child.as_str());
        }
        let root = edges
            .iter()
            .map(|e| e.parent.as_str())
            .find(|p| !non_roots.contains(p))
            .unwrap();
        let mut order = vec![root];
        let mut at = 0;
        while at < order.len() {
            if let Some(below) = children.get(order[at]) {
                order.extend(below);
            }
            at += 1;
        }
        order.reverse();

        let number: HashMap<&str, usize> = order.iter().enumerate().map(|(i, &n)| (n, i)).collect();
        let mut parent = vec![usize::MAX; order.len()];
        for edge in edges {
            parent[number[edge.child.as_str()]] = number[edge.parent.as_str()];
        }
        let mut leaf_node = vec![usize::MAX; index.len()];
        let mut size = vec![0; order.len()];
        for (node, name) in order.iter().enumerate() {
            if let Some(&leaf) = index.get(name) {
                leaf_node[leaf] = node;
                size[node] = 1;
            }
            if parent[node] != usize::MAX {
                size[parent[node]] += size[node];
            }
        }
        Self {
            leaves: index.len(),
            parent,
            size,
            leaf_node,
        }
    }

    /// The transfer distance of the Leaf set `set` (a bitset over the index) to this tree.
    pub fn transfer_distance(&self, set: &[u64]) -> usize {
        self.distance_with(set, &mut vec![0; self.parent.len()])
    }

    /// The transfer distance of each set, in order. Restrict the sets to restrict the metric
    /// (for example to the clades that span several Blocks).
    pub fn transfer_distances(&self, sets: &[Vec<u64>]) -> Vec<usize> {
        let mut shared = vec![0; self.parent.len()];
        sets.iter()
            .map(|set| self.distance_with(set, &mut shared))
            .collect()
    }

    /// One pass over the nodes: `shared[v]` becomes the number of Leaves of `set` under `v`,
    /// which gives `|set Δ subtree(v)|`. Linear in the nodes, with no allocation.
    fn distance_with(&self, set: &[u64], shared: &mut [usize]) -> usize {
        shared.fill(0);
        let mut members = 0;
        for (at, &word) in set.iter().enumerate() {
            let mut word = word;
            while word != 0 {
                shared[self.leaf_node[at * 64 + word.trailing_zeros() as usize]] = 1;
                members += 1;
                word &= word - 1;
            }
        }
        let mut nearest = usize::MAX;
        for node in 0..self.parent.len() {
            let inside = shared[node];
            let differ = members + self.size[node] - 2 * inside;
            nearest = nearest.min(differ).min(self.leaves - differ);
            if self.parent[node] != usize::MAX {
                shared[self.parent[node]] += inside;
            }
        }
        nearest
    }
}

/// The share of `clades` recovered exactly (transfer distance 0 in `distances`, one per clade)
/// in each of [`BANDS`] by clade size; `None` for a band without clades.
pub fn recovery_by_band(clades: &[Vec<u64>], distances: &[usize]) -> [Option<f64>; BANDS.len()] {
    let mut found = [0u32; BANDS.len()];
    let mut total = [0u32; BANDS.len()];
    for (clade, &distance) in clades.iter().zip(distances) {
        let size = clade_size(clade);
        let band = BANDS
            .iter()
            .position(|&(_, low, high)| (low..=high).contains(&size))
            .expect("clades have at least two Leaves");
        total[band] += 1;
        found[band] += u32::from(distance == 0);
    }
    std::array::from_fn(|band| {
        (total[band] > 0).then(|| f64::from(found[band]) / f64::from(total[band]))
    })
}
