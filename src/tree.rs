//! Unrooted trees, midpoint rooting and naming of the output edges.

use std::collections::HashSet;
use std::ops::Range;

use crate::Edge;

/// An unrooted tree: leaves are nodes `0..leaves`, internal nodes follow up to `nodes`.
pub(crate) struct Unrooted {
    pub leaves: usize,
    pub nodes: usize,
    /// `(a, b, length)`, every length non-negative.
    pub edges: Vec<(usize, usize, f64)>,
    /// Indices into `edges` of the edges joining Twins to their shared parent. Rooting never
    /// changes these indices: the edge that receives the root is never a twin edge, and the
    /// edge it adds goes last.
    pub twin_edges: Range<usize>,
}

/// Where the root goes: on an existing internal node, or inside an edge.
enum RootPlace {
    Node(usize),
    /// Edge index and the distance from its first end.
    Edge(usize, f64),
}

type Adjacency = Vec<Vec<(usize, f64)>>;

fn adjacency(nodes: usize, edges: &[(usize, usize, f64)]) -> Adjacency {
    let mut adj = vec![Vec::new(); nodes];
    for &(a, b, length) in edges {
        adj[a].push((b, length));
        adj[b].push((a, length));
    }
    adj
}

/// Distance from `start` to every node and each node's neighbour towards `start`.
fn sweep(adj: &Adjacency, start: usize) -> (Vec<f64>, Vec<usize>) {
    let mut dist = vec![0.0; adj.len()];
    let mut parent = vec![usize::MAX; adj.len()];
    let mut stack = vec![start];
    while let Some(node) = stack.pop() {
        for &(next, length) in &adj[node] {
            if next != parent[node] {
                parent[next] = node;
                dist[next] = dist[node] + length;
                stack.push(next);
            }
        }
    }
    (dist, parent)
}

/// First leaf at the largest distance (smallest index on ties).
fn farthest_leaf(dist: &[f64], leaves: usize) -> usize {
    (1..leaves).fold(
        0,
        |best, leaf| {
            if dist[leaf] > dist[best] { leaf } else { best }
        },
    )
}

/// Midpoint of the longest leaf-to-leaf path.
///
/// Longest paths share their midpoint, except where zero-length edges leave several nodes at that
/// spot. The path used is the one from `a`, the lowest-index leaf farthest from leaf 0, to `b`,
/// the lowest-index leaf farthest from `a`; the root is the first node of it at or past the half.
fn midpoint(tree: &Unrooted, adj: &Adjacency) -> RootPlace {
    let (dist, _) = sweep(adj, 0);
    let a = farthest_leaf(&dist, tree.leaves);
    let (dist, parent) = sweep(adj, a);
    let b = farthest_leaf(&dist, tree.leaves);
    let mut path = vec![b];
    while *path.last().expect("path is non-empty") != a {
        path.push(parent[*path.last().expect("path is non-empty")]);
    }
    path.reverse();

    let length = dist[b];
    let half = length / 2.0;
    let tolerance = 1e-12 * length.max(1.0);
    let k = path
        .iter()
        .position(|&node| dist[node] >= half - tolerance)
        .expect("the path end is at least half way");
    let node = path[k];
    if (dist[node] - half).abs() <= tolerance {
        if node >= tree.leaves {
            return RootPlace::Node(node);
        }
        // A leaf is never the root. Only a tree of Twins of one Fingerprint has a Leaf at the
        // midpoint (its longest path has length 0); its root is the parent of all the Twins.
        let (neighbour, _) = adj[node][0];
        return RootPlace::Node(neighbour);
    }
    let prev = path[k - 1];
    edge_place(tree, prev, node, half - dist[prev])
}

/// The place `offset` from `from` along the edge joining `from` and `to`.
fn edge_place(tree: &Unrooted, from: usize, to: usize, offset: f64) -> RootPlace {
    let (index, &(a, _, _)) = tree
        .edges
        .iter()
        .enumerate()
        .find(|(_, e)| (e.0, e.1) == (from, to) || (e.0, e.1) == (to, from))
        .expect("path edges exist");
    if a == from {
        RootPlace::Edge(index, offset)
    } else {
        let length = tree.edges[index].2;
        RootPlace::Edge(index, length - offset)
    }
}

/// Roots `tree` at the midpoint of its longest leaf-to-leaf path and lists its edges.
///
/// The edges come in preorder from the root; the children of a node are ordered by their smallest
/// leaf index. Internal nodes are named `n<k>` in that preorder, `k` counting up from 0 and
/// skipping any name equal to a leaf name. The root is only ever a parent.
pub(crate) fn rooted_edges(tree: &Unrooted, leaf_names: &[&str]) -> Vec<Edge> {
    debug_assert_eq!(leaf_names.len(), tree.leaves);
    if tree.leaves < 2 {
        return Vec::new();
    }
    let adj = adjacency(tree.nodes, &tree.edges);
    let mut edges = tree.edges.clone();
    let mut nodes = tree.nodes;
    let root = match midpoint(tree, &adj) {
        RootPlace::Node(node) => node,
        RootPlace::Edge(index, offset) => {
            debug_assert!(
                !tree.twin_edges.contains(&index),
                "the root never splits the polytomy of Twins"
            );
            let (a, b, length) = edges[index];
            let root = nodes;
            nodes += 1;
            edges[index] = (a, root, offset);
            edges.push((root, b, length - offset));
            root
        }
    };

    // Root the tree: children and the smallest leaf index below each node.
    let adj = adjacency(nodes, &edges);
    let mut parent = vec![usize::MAX; nodes];
    let mut order = Vec::with_capacity(nodes);
    let mut stack = vec![root];
    while let Some(node) = stack.pop() {
        order.push(node);
        for &(next, _) in &adj[node] {
            if next != parent[node] {
                parent[next] = node;
                stack.push(next);
            }
        }
    }
    let mut first_leaf: Vec<usize> = (0..nodes)
        .map(|n| if n < tree.leaves { n } else { usize::MAX })
        .collect();
    for &node in order.iter().skip(1).rev() {
        let p = parent[node];
        first_leaf[p] = first_leaf[p].min(first_leaf[node]);
    }
    let mut children: Adjacency = vec![Vec::new(); nodes];
    for &node in order.iter().skip(1) {
        let length = adj[node]
            .iter()
            .find(|&&(n, _)| n == parent[node])
            .expect("a node knows its parent")
            .1;
        children[parent[node]].push((node, length));
    }
    for list in &mut children {
        list.sort_by_key(|&(child, _)| first_leaf[child]);
    }

    // Preorder naming and output.
    let used: HashSet<&str> = leaf_names.iter().copied().collect();
    let mut counter = 0usize;
    let mut names: Vec<String> = vec![String::new(); nodes];
    for (leaf, name) in leaf_names.iter().enumerate() {
        names[leaf] = (*name).to_owned();
    }
    let mut out = Vec::with_capacity(nodes - 1);
    let mut stack = vec![(root, usize::MAX, 0.0)];
    while let Some((node, parent, length)) = stack.pop() {
        if node >= tree.leaves {
            names[node] = loop {
                let name = format!("n{counter}");
                counter += 1;
                if !used.contains(name.as_str()) {
                    break name;
                }
            };
        }
        if parent != usize::MAX {
            out.push(Edge {
                child: names[node].clone(),
                parent: names[parent].clone(),
                branch_length: length,
            });
        }
        for &(child, child_length) in children[node].iter().rev() {
            stack.push((child, node, child_length));
        }
    }
    out
}
