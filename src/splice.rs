//! Neighbour joining over a partition, spliced into one unrooted tree.
//!
//! Each block is joined on its own Fingerprints plus its centre as an extra Leaf; each split
//! cluster is joined on its sub-clusters' centres plus its own centre. The tree is read as rooted
//! on the centre Leaf, which is removed: what hung from it hangs from the node it was attached
//! to, at the same place where the centre sits in the level above. That edge gets the sum of both
//! lengths. The top cluster has no centre Leaf. Peak memory is one matrix of at most
//! `max(block_size, 64) + 1` squared cells.

use crate::distance::{Point, matrix_from};
use crate::nj::neighbour_joining;
use crate::partition::{Cluster, Content};
use crate::tree::Unrooted;

/// Where a joined cluster hangs: the node and the length of the edge to its centre's neighbour.
type Attachment = (usize, f64);

struct Builder<'a, F> {
    fingerprints: &'a [F],
    edges: Vec<(usize, usize, f64)>,
    next_node: usize,
}

/// Unrooted tree of all Fingerprints; Leaf `i` is Fingerprint `i`.
pub(crate) fn partitioned_tree<F: AsRef<[u32]> + Sync>(
    fingerprints: &[F],
    top: &Cluster,
) -> Unrooted {
    let mut builder = Builder {
        fingerprints,
        edges: Vec::new(),
        next_node: fingerprints.len(),
    };
    builder.join(top, false);
    Unrooted {
        leaves: fingerprints.len(),
        nodes: builder.next_node,
        edges: builder.edges,
        twin_edges: 0..0,
    }
}

impl<F: AsRef<[u32]> + Sync> Builder<'_, F> {
    /// Joins `cluster` and everything below it. With `with_centre`, returns where the cluster
    /// hangs; the top cluster returns nothing.
    fn join(&mut self, cluster: &Cluster, with_centre: bool) -> Option<Attachment> {
        // What each item of this level stands for: a node and the length added on its edge.
        let (points, attachments): (Vec<Point<'_>>, Vec<Attachment>) = match &cluster.content {
            Content::Block(members) => members
                .iter()
                .map(|&i| (Point::Counts(self.fingerprints[i].as_ref()), (i, 0.0)))
                .unzip(),
            Content::Split(children) => {
                let attachments: Vec<Attachment> = children
                    .iter()
                    .map(|child| self.join(child, true).expect("a child has a centre"))
                    .collect();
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

        let base = self.next_node;
        self.next_node += local.nodes - total;
        let place = |node: usize| -> Attachment {
            if node < items {
                attachments[node]
            } else {
                (base + node - total, 0.0)
            }
        };
        let mut hanging = None;
        for &(a, b, length) in &local.edges {
            if with_centre && (a == items || b == items) {
                let (node, extra) = place(if a == items { b } else { a });
                hanging = Some((node, length + extra));
            } else {
                let ((a, extra_a), (b, extra_b)) = (place(a), place(b));
                self.edges.push((a, b, length + extra_a + extra_b));
            }
        }
        hanging
    }
}
