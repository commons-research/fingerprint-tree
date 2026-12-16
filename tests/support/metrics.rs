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

/// Leaf-to-leaf path lengths (cophenetic distances) of a tree, one per Leaf pair in the order
/// `(0,1) (0,2) … (0,n-1) (1,2) …` over the Leaf order `ids`, ranked with ties given the average
/// of their ranks (ranks start at 1).
///
/// One traversal per Leaf fills every distance, so memory is one `f32` per pair (distances are
/// rounded to `f32`, which also makes distances that differ only by summation order tie) plus the
/// ranks. The root is just a node: a degree-2 root contributes both of its edges to a path.
pub fn cophenetic_ranks<'a>(edges: &'a [Edge], ids: &'a [String]) -> Vec<f64> {
    let leaves = ids.len();
    // Nodes 0..leaves are the Leaves, internal nodes follow.
    let mut node_of: HashMap<&'a str, usize> = ids
        .iter()
        .enumerate()
        .map(|(i, id)| (id.as_str(), i))
        .collect();
    let mut pairs = Vec::with_capacity(edges.len());
    for edge in edges {
        let mut node = |name: &'a str| {
            let next = node_of.len();
            *node_of.entry(name).or_insert(next)
        };
        pairs.push((node(&edge.parent), node(&edge.child), edge.branch_length));
    }
    let nodes = node_of.len();

    // Adjacency in compressed form: neighbours of `n` are `to[start[n]..start[n + 1]]`.
    let mut start = vec![0usize; nodes + 1];
    for &(parent, child, _) in &pairs {
        start[parent + 1] += 1;
        start[child + 1] += 1;
    }
    for n in 0..nodes {
        start[n + 1] += start[n];
    }
    let mut fill = start.clone();
    let mut to = vec![(0usize, 0f64); 2 * pairs.len()];
    for &(parent, child, length) in &pairs {
        to[fill[parent]] = (child, length);
        fill[parent] += 1;
        to[fill[child]] = (parent, length);
        fill[child] += 1;
    }

    let pair_count = leaves * leaves.saturating_sub(1) / 2;
    assert!(u32::try_from(pair_count).is_ok(), "too many Leaf pairs");
    let mut packed = Vec::with_capacity(pair_count);
    let mut distance = vec![0f64; nodes];
    let mut stack: Vec<(usize, usize)> = Vec::new();
    for from in 0..leaves {
        distance[from] = 0.0;
        stack.push((from, usize::MAX));
        let mut seen = 0;
        while let Some((at, came_from)) = stack.pop() {
            for &(next, length) in &to[start[at]..start[at + 1]] {
                if next != came_from {
                    distance[next] = distance[at] + length;
                    stack.push((next, at));
                }
            }
            seen += 1;
        }
        assert_eq!(
            seen, nodes,
            "the edges must form one tree holding every Leaf"
        );
        for &d in &distance[from + 1..leaves] {
            // Order-preserving bits of the f32, then the pair's position to sort back from.
            let bits = (d as f32).to_bits();
            let key = if bits >> 31 == 1 {
                !bits
            } else {
                bits | 1 << 31
            };
            packed.push(u64::from(key) << 32 | packed.len() as u64);
        }
    }

    packed.sort_unstable();
    let mut ranks = vec![0f64; packed.len()];
    let mut run = 0;
    while run < packed.len() {
        let key = packed[run] >> 32;
        let mut end = run + 1;
        while end < packed.len() && packed[end] >> 32 == key {
            end += 1;
        }
        // Positions run+1 ..= end share the average of their 1-based ranks.
        let average = (run + 1 + end) as f64 / 2.0;
        for &entry in &packed[run..end] {
            ranks[(entry & 0xFFFF_FFFF) as usize] = average;
        }
        run = end;
    }
    ranks
}

/// Spearman correlation of the leaf-to-leaf path lengths of two trees over all Leaf pairs of
/// `ids`: the Pearson correlation of their [`cophenetic_ranks`]. It is NaN when either tree has
/// all distances equal (no variance to correlate) or fewer than two Leaf pairs.
pub fn cophenetic_spearman(a: &[Edge], b: &[Edge], ids: &[String]) -> f64 {
    let (a, b) = (cophenetic_ranks(a, ids), cophenetic_ranks(b, ids));
    let count = a.len() as f64;
    let (mean_a, mean_b) = (a.iter().sum::<f64>() / count, b.iter().sum::<f64>() / count);
    let (mut covariance, mut variance_a, mut variance_b) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(&b) {
        let (x, y) = (x - mean_a, y - mean_b);
        covariance += x * y;
        variance_a += x * x;
        variance_b += y * y;
    }
    covariance / (variance_a * variance_b).sqrt()
}
