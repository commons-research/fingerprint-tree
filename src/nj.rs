//! Canonical neighbour joining on a dense distance matrix.
//!
//! # Tie-break
//!
//! Active nodes are ordered by creation: the leaves in input order, then each joined node in join
//! order. Every round joins the pair `(p, q)`, `p < q` in that order, with the smallest
//! `Q = (k − 2)·d(p, q) − R_p − R_q`; among pairs whose `Q` differs by less than `1e-12·(1 + |Q|)`
//! the first in lexicographic `(p, q)` order wins. The result does not depend on the thread count.
//!
//! # Negative lengths
//!
//! A join whose edge length to one child is negative gets length 0 there, and the deficit is added
//! to the sibling edge, so the path between the two children keeps its Distance. At the final
//! three-way join the negative edge becomes 0 and the deficit is added to both other edges.

use rayon::prelude::*;

use crate::tree::{Branch, Unrooted};

const TIE_TOLERANCE: f64 = 1e-12;

/// Whether `candidate` beats `best` by more than the tie tolerance.
fn improves(candidate: f64, best: f64) -> bool {
    candidate < best - TIE_TOLERANCE * (1.0 + best.abs())
}

/// Neighbour-joining tree of `m` leaves from the row-major `m × m` distance matrix `d`.
///
/// Leaves are nodes `0..m`; internal nodes follow in join order.
pub(crate) fn neighbour_joining(mut d: Vec<f64>, m: usize) -> Unrooted {
    debug_assert_eq!(d.len(), m * m);
    let mut edges: Vec<Branch> = Vec::with_capacity((2 * m).saturating_sub(3));
    // Matrix slot of each active node, in creation order; the node living in each slot.
    let mut active: Vec<usize> = (0..m).collect();
    let mut node_of_slot: Vec<usize> = (0..m).collect();
    let mut next_node = m;

    while active.len() > 3 {
        let k = active.len();
        let r: Vec<f64> = active
            .par_iter()
            .map(|&i| active.iter().map(|&j| d[i * m + j]).sum())
            .collect();
        let scale = (k - 2) as f64;
        let row_best: Vec<Option<(f64, usize)>> = (0..k)
            .into_par_iter()
            .with_min_len(32)
            .map(|p| {
                let mut best: Option<(f64, usize)> = None;
                for q in p + 1..k {
                    let value = scale * d[active[p] * m + active[q]] - r[p] - r[q];
                    if best.is_none_or(|(b, _)| improves(value, b)) {
                        best = Some((value, q));
                    }
                }
                best
            })
            .collect();
        let mut winner: Option<(f64, usize, usize)> = None;
        for (p, best) in row_best.into_iter().enumerate() {
            if let Some((value, q)) = best
                && winner.is_none_or(|(b, _, _)| improves(value, b))
            {
                winner = Some((value, p, q));
            }
        }
        let (_, p, q) = winner.expect("at least four active nodes");
        let (i, j) = (active[p], active[q]);
        let dij = d[i * m + j];
        let mut li = dij / 2.0 + (r[p] - r[q]) / (2.0 * scale);
        let mut lj = dij - li;
        if li < 0.0 {
            lj += li;
            li = 0.0;
        } else if lj < 0.0 {
            li += lj;
            lj = 0.0;
        }
        let u = next_node;
        next_node += 1;
        edges.push(Branch::new(node_of_slot[i], u, li));
        edges.push(Branch::new(node_of_slot[j], u, lj));
        for &s in &active {
            if s != i && s != j {
                let joined = (d[i * m + s] + d[j * m + s] - dij) / 2.0;
                d[i * m + s] = joined;
                d[s * m + i] = joined;
            }
        }
        active.remove(q);
        active.remove(p);
        active.push(i);
        node_of_slot[i] = u;
    }

    match active[..] {
        [i, j] => edges.push(Branch::new(node_of_slot[i], node_of_slot[j], d[i * m + j])),
        [a, b, c] => {
            let (dab, dac, dbc) = (d[a * m + b], d[a * m + c], d[b * m + c]);
            let mut lengths = [
                (dab + dac - dbc) / 2.0,
                (dab + dbc - dac) / 2.0,
                (dac + dbc - dab) / 2.0,
            ];
            for x in 0..3 {
                if lengths[x] < 0.0 {
                    let deficit = lengths[x];
                    lengths[x] = 0.0;
                    for (y, length) in lengths.iter_mut().enumerate() {
                        if y != x {
                            *length += deficit;
                        }
                    }
                }
            }
            let centre = next_node;
            next_node += 1;
            for (slot, length) in [a, b, c].into_iter().zip(lengths) {
                edges.push(Branch::new(node_of_slot[slot], centre, length));
            }
        }
        _ => {}
    }
    Unrooted {
        leaves: m,
        nodes: next_node,
        edges,
        twin_edges: 0..0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn symmetric(m: usize, upper: &[f64]) -> Vec<f64> {
        let mut d = vec![0.0; m * m];
        let mut values = upper.iter();
        for i in 0..m {
            for j in i + 1..m {
                let v = *values.next().unwrap();
                d[i * m + j] = v;
                d[j * m + i] = v;
            }
        }
        d
    }

    /// Tanimoto Distances are metric and never produce a negative length without ties, so the
    /// clamping is checked on hand-made matrices.
    #[test]
    fn negative_join_length_becomes_zero_and_the_deficit_goes_to_the_sibling() {
        // d01=1 d02=0 d03=0 d12=1 d13=2 d23=0: Q = -3 for (0,1), (0,3), (1,2), (2,3); the tie
        // goes to (0,1). Its lengths are -1/4 and 5/4, so 0 and 1. The final three nodes
        // 2, 3, 4 (d23=0, d24=0, d34=1/2) get -1/4, 1/4, 1/4, so 0, 0, 0.
        let tree = neighbour_joining(symmetric(4, &[1.0, 0.0, 0.0, 1.0, 2.0, 0.0]), 4);
        assert_eq!(
            tree.edges,
            [
                Branch::new(0, 4, 0.0),
                Branch::new(1, 4, 1.0),
                Branch::new(2, 5, 0.0),
                Branch::new(3, 5, 0.0),
                Branch::new(4, 5, 0.0),
            ]
        );
    }

    #[test]
    fn negative_edge_of_the_final_three_way_join_is_clamped_and_charged_to_the_others() {
        // d01=1 d02=1 d12=3: lengths -1/2, 3/2, 3/2 become 0, 1, 1.
        let tree = neighbour_joining(symmetric(3, &[1.0, 1.0, 3.0]), 3);
        assert_eq!(
            tree.edges,
            [
                Branch::new(0, 3, 0.0),
                Branch::new(1, 3, 1.0),
                Branch::new(2, 3, 1.0),
            ]
        );
    }
}
