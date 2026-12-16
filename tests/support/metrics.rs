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

/// The tree induced on the Leaves of `leaves`: every other Leaf is removed, branches no Leaf
/// hangs from go with them, and each node left with one child is contracted into the branch
/// below it (lengths add up), so a one-child root disappears and its child becomes the root.
/// Nodes that remain keep their names. Fewer than two Leaves give no edges.
pub fn restrict(edges: &[Edge], leaves: &LeafIndex<'_>) -> Vec<Edge> {
    let mut children: HashMap<&str, Vec<(&str, f64)>> = HashMap::new();
    let mut non_roots = HashSet::new();
    for edge in edges {
        children
            .entry(&edge.parent)
            .or_default()
            .push((&edge.child, edge.branch_length));
        non_roots.insert(edge.child.as_str());
    }
    let Some(root) = edges
        .iter()
        .map(|e| e.parent.as_str())
        .find(|p| !non_roots.contains(p))
    else {
        return Vec::new();
    };

    let mut order = vec![root];
    let mut at = 0;
    while at < order.len() {
        if let Some(below) = children.get(order[at]) {
            order.extend(below.iter().map(|&(child, _)| child));
        }
        at += 1;
    }

    // What remains of each subtree: its top node and the length of the contracted path above it.
    let mut top: HashMap<&str, (&str, f64)> = HashMap::new();
    let mut induced = Vec::new();
    for &node in order.iter().rev() {
        match children.get(node) {
            None => {
                if leaves.contains_key(node) {
                    top.insert(node, (node, 0.0));
                }
            }
            Some(below) => {
                let mut kept = below.iter().filter_map(|&(child, length)| {
                    top.remove(child).map(|(n, extra)| (n, length + extra))
                });
                let Some(first) = kept.next() else { continue };
                let Some(second) = kept.next() else {
                    top.insert(node, first);
                    continue;
                };
                for (child, length) in [first, second].into_iter().chain(kept) {
                    induced.push(Edge {
                        child: child.to_owned(),
                        parent: node.to_owned(),
                        branch_length: length,
                    });
                }
                top.insert(node, (node, 0.0));
            }
        }
    }
    induced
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
    normalised_rf_of(&bipartitions(a, &index), &bipartitions(b, &index))
}

/// [`normalised_rf`] of two trees given by their [`bipartitions`]: it is NaN when neither tree
/// has a non-trivial bipartition (the maximum is zero), as for a Block of fewer than 4 Leaves.
pub fn normalised_rf_of(a: &HashSet<Vec<u64>>, b: &HashSet<Vec<u64>>) -> f64 {
    let shared = a.intersection(b).count();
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

/// The Block of each Leaf of `index`, numbered in the order of `blocks` (the Structure ids of
/// each Block). Every Leaf of the index must be in exactly one Block.
pub fn block_of_leaf(blocks: &[Vec<String>], index: &LeafIndex<'_>) -> Vec<usize> {
    let mut block_of = vec![usize::MAX; index.len()];
    for (block, ids) in blocks.iter().enumerate() {
        for id in ids {
            block_of[index[id.as_str()]] = block;
        }
    }
    assert!(
        !block_of.contains(&usize::MAX),
        "every Leaf must be in a Block"
    );
    block_of
}

/// Whether the Leaves of `clade` (a bitset over the index of `block_of`) lie in more than one
/// Block. Stops at the first Leaf outside the Block of the first.
pub fn spans_blocks(clade: &[u64], block_of: &[usize]) -> bool {
    let mut first = None;
    for (at, &word) in clade.iter().enumerate() {
        let mut word = word;
        while word != 0 {
            let block = block_of[at * 64 + word.trailing_zeros() as usize];
            if *first.get_or_insert(block) != block {
                return true;
            }
            word &= word - 1;
        }
    }
    false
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
    spearman_of_ranks(&cophenetic_ranks(a, ids), &cophenetic_ranks(b, ids))
}

/// [`cophenetic_spearman`] of two trees given by their [`cophenetic_ranks`] (same Leaf order).
pub fn spearman_of_ranks(a: &[f64], b: &[f64]) -> f64 {
    let count = a.len() as f64;
    let (mean_a, mean_b) = (a.iter().sum::<f64>() / count, b.iter().sum::<f64>() / count);
    let (mut covariance, mut variance_a, mut variance_b) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        let (x, y) = (x - mean_a, y - mean_b);
        covariance += x * y;
        variance_a += x * x;
        variance_b += y * y;
    }
    covariance / (variance_a * variance_b).sqrt()
}
