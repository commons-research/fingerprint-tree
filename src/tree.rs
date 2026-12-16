//! Unrooted trees, midpoint rooting and naming of the output edges.

use std::collections::HashSet;
use std::ops::Range;

use crate::Edge;

/// One branch of an unrooted tree, joining nodes `a` and `b`; their order carries no meaning.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Branch {
    pub a: usize,
    pub b: usize,
    pub length: f64,
}

impl Branch {
    pub(crate) fn new(a: usize, b: usize, length: f64) -> Self {
        Self { a, b, length }
    }
}

/// An unrooted tree: leaves are nodes `0..leaves`, internal nodes follow up to `nodes`.
pub(crate) struct Unrooted {
    pub leaves: usize,
    pub nodes: usize,
    /// Every length non-negative.
    pub edges: Vec<Branch>,
    /// Indices into `edges` of the edges joining Twins to their shared parent. Rooting never
    /// changes these indices: the edge that receives the root is never a twin edge, and the
    /// edge it adds goes last.
    pub twin_edges: Range<usize>,
}

/// Renumbers `node` of a tree of `leaves` leaves followed by internal nodes into a larger tree:
/// leaf `l` becomes `leaf(l)` and internal node `leaves + k` becomes `first_internal + k`.
pub(crate) fn renumber(
    node: usize,
    leaves: usize,
    first_internal: usize,
    leaf: impl FnOnce(usize) -> usize,
) -> usize {
    if node < leaves {
        leaf(node)
    } else {
        first_internal + node - leaves
    }
}

/// Where the root goes: on an existing internal node, or inside an edge.
enum RootPlace {
    Node(usize),
    /// Edge index and the distance from its first end.
    Edge(usize, f64),
}

type Adjacency = Vec<Vec<(usize, f64)>>;

fn adjacency(nodes: usize, edges: &[Branch]) -> Adjacency {
    let mut adj = vec![Vec::new(); nodes];
    for edge in edges {
        adj[edge.a].push((edge.b, edge.length));
        adj[edge.b].push((edge.a, edge.length));
    }
    adj
}

/// A depth-first walk of the tree from one node.
struct Walk {
    /// Nodes in the order they were visited, the start first.
    order: Vec<usize>,
    /// Each node's neighbour towards the start; `None` for the start.
    parent: Vec<Option<usize>>,
    /// Distance from the start to every node.
    dist: Vec<f64>,
}

fn walk(adj: &Adjacency, start: usize) -> Walk {
    let mut order = Vec::with_capacity(adj.len());
    let mut parent = vec![None; adj.len()];
    let mut dist = vec![0.0; adj.len()];
    let mut stack = vec![start];
    while let Some(node) = stack.pop() {
        order.push(node);
        for &(next, length) in &adj[node] {
            if Some(next) != parent[node] {
                parent[next] = Some(node);
                dist[next] = dist[node] + length;
                stack.push(next);
            }
        }
    }
    Walk {
        order,
        parent,
        dist,
    }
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
    let a = farthest_leaf(&walk(adj, 0).dist, tree.leaves);
    let Walk { parent, dist, .. } = walk(adj, a);
    let b = farthest_leaf(&dist, tree.leaves);
    let mut path = vec![b];
    while let Some(up) = parent[path[path.len() - 1]] {
        path.push(up);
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
    let (index, edge) = tree
        .edges
        .iter()
        .enumerate()
        .find(|(_, e)| (e.a, e.b) == (from, to) || (e.a, e.b) == (to, from))
        .expect("path edges exist");
    if edge.a == from {
        RootPlace::Edge(index, offset)
    } else {
        RootPlace::Edge(index, edge.length - offset)
    }
}

/// Roots `tree` at the midpoint of its longest leaf-to-leaf path and lists its edges.
///
/// The edges come in preorder from the root; the children of a node are ordered by their smallest
/// leaf index. Internal nodes are named `n<k>` in that preorder, `k` counting up from 0 and
/// skipping any name in `taken`, which holds every Structure id, dropped ones included. The root
/// is only ever a parent.
pub(crate) fn rooted_edges(
    tree: &Unrooted,
    leaf_names: &[&str],
    taken: &HashSet<&str>,
) -> Vec<Edge> {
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
            let Branch { a, b, length } = edges[index];
            let root = nodes;
            nodes += 1;
            edges[index] = Branch::new(a, root, offset);
            edges.push(Branch::new(root, b, length - offset));
            root
        }
    };

    // Root the tree: children and the smallest leaf index below each node.
    let adj = adjacency(nodes, &edges);
    let Walk { order, parent, .. } = walk(&adj, root);
    let mut first_leaf: Vec<Option<usize>> =
        (0..nodes).map(|n| (n < tree.leaves).then_some(n)).collect();
    for &node in order.iter().skip(1).rev() {
        let up = parent[node].expect("only the root has no parent");
        first_leaf[up] = first_leaf[up].into_iter().chain(first_leaf[node]).min();
    }
    let mut children: Adjacency = vec![Vec::new(); nodes];
    for &node in order.iter().skip(1) {
        let up = parent[node].expect("only the root has no parent");
        let length = adj[node]
            .iter()
            .find(|&&(n, _)| n == up)
            .expect("a node knows its parent")
            .1;
        children[up].push((node, length));
    }
    for list in &mut children {
        list.sort_by_key(|&(child, _)| first_leaf[child]);
    }

    // Preorder naming and output.
    let mut counter = 0usize;
    let mut names: Vec<String> = vec![String::new(); nodes];
    for (leaf, name) in leaf_names.iter().enumerate() {
        names[leaf] = (*name).to_owned();
    }
    let mut out = Vec::with_capacity(nodes - 1);
    let mut stack: Vec<(usize, Option<usize>, f64)> = vec![(root, None, 0.0)];
    while let Some((node, up, length)) = stack.pop() {
        if node >= tree.leaves {
            names[node] = loop {
                let name = format!("n{counter}");
                counter += 1;
                if !taken.contains(name.as_str()) {
                    break name;
                }
            };
        }
        if let Some(up) = up {
            out.push(Edge {
                child: names[node].clone(),
                parent: names[up].clone(),
                branch_length: length,
            });
        }
        for &(child, child_length) in children[node].iter().rev() {
            stack.push((child, Some(node), child_length));
        }
    }
    out
}
