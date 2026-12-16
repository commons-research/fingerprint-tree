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
