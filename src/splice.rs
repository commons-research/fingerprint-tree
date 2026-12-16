//! Neighbour joining over a partition, spliced into one unrooted tree.
//!
//! Each block is joined on its own Fingerprints plus its centre as an extra Leaf; each split
//! cluster is joined on its sub-clusters' centres plus its own centre. The tree is read as rooted
//! on the centre Leaf, which is removed: what hung from it hangs from the node it was attached
//! to, at the same place where the centre sits in the level above. That edge gets the sum of both
//! lengths. The top cluster has no centre Leaf.
//!
//! Sub-clusters are joined in parallel; each thread holds one matrix of at most
//! `max(block_size, 64) + 1` squared cells at a time, so peak memory is that times the number of
//! threads. Results are assembled in cluster order, whatever the scheduling.

use rayon::prelude::*;

use crate::distance::{Point, matrix_from};
use crate::nj::neighbour_joining;
use crate::partition::{Cluster, Content};
use crate::tree::{Branch, Unrooted, renumber};

/// Where a joined cluster hangs: the node and the length of the edge to its centre's neighbour.
type Attachment = (usize, f64);

/// The tree of one cluster. Leaf `i` is Fingerprint `i`; internal nodes are numbered
/// `leaves + k` for `k` in `0..internal`, in an order fixed by the cluster alone.
struct Joined {
    edges: Vec<Branch>,
    internal: usize,
}

/// Unrooted tree of all Fingerprints; Leaf `i` is Fingerprint `i`.
pub(crate) fn partitioned_tree<F: AsRef<[u32]> + Sync>(
    fingerprints: &[F],
    top: &Cluster,
) -> Unrooted {
    let leaves = fingerprints.len();
    let (joined, _) = join(fingerprints, top, false);
    Unrooted {
        leaves,
        nodes: leaves + joined.internal,
        edges: joined.edges,
        twin_edges: 0..0,
    }
}

/// Joins `cluster` and everything below it. With `with_centre`, also returns where the cluster
/// hangs; the top cluster returns nothing.
///
/// Sub-clusters are joined in parallel, but their trees are put together in cluster order and
/// their internal nodes numbered in that order, so the result does not depend on scheduling.
fn join<F: AsRef<[u32]> + Sync>(
    fingerprints: &[F],
    cluster: &Cluster,
    with_centre: bool,
) -> (Joined, Option<Attachment>) {
    let leaves = fingerprints.len();
    let mut edges = Vec::new();
    let mut internal = 0;
    // What each item of this level stands for: a node and the length added on its edge.
    let (points, attachments): (Vec<Point<'_>>, Vec<Attachment>) =
        match &cluster.content {
            Content::Block(members) => members
                .iter()
                .map(|&i| (Point::Counts(fingerprints[i].as_ref()), (i, 0.0)))
                .unzip(),
            Content::Split(children) => {
                let joined: Vec<(Joined, Option<Attachment>)> = children
                    .par_iter()
                    .map(|child| join(fingerprints, child, true))
                    .collect();
                let mut attachments = Vec::with_capacity(joined.len());
                for (child, attachment) in joined {
                    let shift =
                        |node: usize| renumber(node, leaves, leaves + internal, |leaf| leaf);
                    let (node, length) = attachment.expect("a child has a centre");
                    attachments.push((shift(node), length));
                    edges.extend(child.edges.into_iter().map(|branch| {
                        Branch::new(shift(branch.a), shift(branch.b), branch.length)
                    }));
                    internal += child.internal;
                }
                let points = children.iter().map(|c| Point::Mean(&c.centre)).collect();
                (points, attachments)
            }
        };
    let items = points.len();
    let mut points = points;
    if with_centre {
        points.push(Point::Mean(&cluster.centre));
    }
    let total = points.len();
    let matrix = matrix_from(total, |i, j| points[i].distance(points[j]));
    let local = neighbour_joining(matrix, total);

    let base = leaves + internal;
    internal += local.nodes - total;
    // Leaf `item` of the local tree is an item of this level and carries its attachment; the
    // centre leaf is never looked up, and internal nodes are new.
    let attachment_of = |node: usize| -> Attachment {
        let extra = attachments.get(node).map_or(0.0, |&(_, length)| length);
        (
            renumber(node, total, base, |item| attachments[item].0),
            extra,
        )
    };
    let mut hanging = None;
    for branch in &local.edges {
        if with_centre && (branch.a == items || branch.b == items) {
            let (node, extra) = attachment_of(if branch.a == items {
                branch.b
            } else {
                branch.a
            });
            hanging = Some((node, branch.length + extra));
        } else {
            let ((a, extra_a), (b, extra_b)) = (attachment_of(branch.a), attachment_of(branch.b));
            edges.push(Branch::new(a, b, branch.length + extra_a + extra_b));
        }
    }
    (Joined { edges, internal }, hanging)
}
