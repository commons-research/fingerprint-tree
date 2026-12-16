//! The tree metrics shared by the quality test and the fidelity report, checked on small
//! hand-built trees with hand-computed values.

#[path = "support/metrics.rs"]
mod metrics;

use fingerprint_tree::Edge;
use metrics::{bipartitions, cophenetic_spearman, leaf_index, normalised_rf};

/// Edges from `parent>child` pairs; branch lengths do not matter to topology metrics.
fn tree(pairs: &[&str]) -> Vec<Edge> {
    pairs
        .iter()
        .map(|pair| {
            let (parent, child) = pair.split_once('>').unwrap();
            Edge {
                child: child.to_owned(),
                parent: parent.to_owned(),
                branch_length: 1.0,
            }
        })
        .collect()
}

fn ids(names: &str) -> Vec<String> {
    names.split(' ').map(str::to_owned).collect()
}

fn rf(a: &[Edge], b: &[Edge], names: &str) -> f64 {
    normalised_rf(a, b, &ids(names))
}

fn count(edges: &[Edge], names: &str) -> usize {
    let ids = ids(names);
    bipartitions(edges, &leaf_index(&ids)).len()
}

/// Eight Leaves: ((A,B),(C,D)) and ((E,F),(G,H)) under a degree-3 root with a bridge node.
const EIGHT: &[&str] = &[
    "r>n1", "r>n2", "r>n3", "n1>A", "n1>B", "n2>C", "n2>D", "n3>n4", "n3>n5", "n4>E", "n4>F",
    "n5>G", "n5>H",
];

#[test]
fn identical_trees_have_distance_zero() {
    let a = tree(EIGHT);
    assert_eq!(rf(&a, &a, "A B C D E F G H"), 0.0);
}

#[test]
fn distance_ignores_internal_names_edge_order_and_root_placement() {
    let a = tree(&["r>n1", "r>C", "r>D", "n1>A", "n1>B"]);
    // Same unrooted tree: renamed internals, reversed edges, rooted at the other side.
    let b = tree(&["x>D", "x>C", "x>y", "y>A", "y>B"]);
    let c = tree(&["m>A", "m>B", "m>k", "k>C", "k>D"]);
    assert_eq!(rf(&a, &b, "A B C D"), 0.0);
    assert_eq!(rf(&a, &c, "A B C D"), 0.0);
}

#[test]
fn moving_one_leaf_one_step_gives_the_hand_computed_distance() {
    // Unrooted caterpillars AB|C|D|EF and AB|D|C|EF; D and C trade places.
    // Splits of the first: AB, EF, DEF. Of the second: AB, EF, CEF. Two shared of three each:
    // distance 2, maximum 6.
    let first = tree(&[
        "r>n1", "r>C", "r>n2", "n1>A", "n1>B", "n2>D", "n2>n3", "n3>E", "n3>F",
    ]);
    let second = tree(&[
        "r>n1", "r>D", "r>n2", "n1>A", "n1>B", "n2>C", "n2>n3", "n3>E", "n3>F",
    ]);
    assert_eq!(count(&first, "A B C D E F"), 3);
    assert_eq!(count(&second, "A B C D E F"), 3);
    assert_eq!(rf(&first, &second, "A B C D E F"), 2.0 / 6.0);
}

#[test]
fn fully_different_splits_give_distance_one() {
    let ab_cd = tree(&["r>n1", "r>n2", "n1>A", "n1>B", "n2>C", "n2>D"]);
    let ac_bd = tree(&["r>n1", "r>n2", "n1>A", "n1>C", "n2>B", "n2>D"]);
    assert_eq!(rf(&ab_cd, &ac_bd, "A B C D"), 1.0);
}

#[test]
fn a_twins_polytomy_contributes_fewer_bipartitions() {
    // Five Leaves. Twins A, B, C hang off one node (a polytomy): the only split is DE.
    let polytomy = tree(&["r>n1", "r>D", "r>E", "n1>A", "n1>B", "n1>C"]);
    // Resolving the polytomy as ((A,B),C) adds the split AB.
    let resolved = tree(&["r>n1", "r>D", "r>E", "n1>n2", "n1>C", "n2>A", "n2>B"]);
    assert_eq!(count(&polytomy, "A B C D E"), 1);
    assert_eq!(count(&resolved, "A B C D E"), 2);
    // Shared 1; distance 1; maximum 3.
    assert_eq!(rf(&polytomy, &resolved, "A B C D E"), 1.0 / 3.0);
}

#[test]
fn a_degree_two_root_yields_one_bipartition_not_two() {
    // Root with two children: AB and CD are the same split seen from either side.
    let rooted = tree(&["r>n1", "r>n2", "n1>A", "n1>B", "n2>C", "n2>D"]);
    assert_eq!(count(&rooted, "A B C D"), 1);
    // The same tree with a degree-3 root has the same single split.
    let unrooted = tree(&["r>n1", "r>C", "r>D", "n1>A", "n1>B"]);
    assert_eq!(count(&unrooted, "A B C D"), 1);
}

#[test]
fn eight_leaf_tree_has_the_hand_counted_bipartitions() {
    // Splits: AB, CD, EF, GH, EFGH (= ABCD); n3's side and its complement collapse.
    assert_eq!(count(&tree(EIGHT), "A B C D E F G H"), 5);
}

/// Edges from `parent>child:length` triples.
fn weighted_tree(triples: &[&str]) -> Vec<Edge> {
    triples
        .iter()
        .map(|triple| {
            let (pair, length) = triple.split_once(':').unwrap();
            let (parent, child) = pair.split_once('>').unwrap();
            Edge {
                child: child.to_owned(),
                parent: parent.to_owned(),
                branch_length: length.parse().unwrap(),
            }
        })
        .collect()
}

fn spearman(a: &[Edge], b: &[Edge], names: &str) -> f64 {
    cophenetic_spearman(a, b, &ids(names))
}

/// Pendant lengths A 1, B 2, C 4, D 8 on two cherries joined by a middle edge of length 1
/// (split over a degree-2 root): the distances AB 3, AC 6, AD 10, BC 7, BD 11, CD 12.
const AB_CD: &[&str] = &[
    "r>n1:0.5", "r>n2:0.5", "n1>A:1", "n1>B:2", "n2>C:4", "n2>D:8",
];

#[test]
fn identical_trees_have_correlation_one() {
    let a = weighted_tree(AB_CD);
    assert_eq!(spearman(&a, &a, "A B C D"), 1.0);
    let eight = tree(EIGHT);
    assert_eq!(spearman(&eight, &eight, "A B C D E F G H"), 1.0);
}

#[test]
fn correlation_ignores_root_placement_and_depends_only_on_the_order_of_distances() {
    let a = weighted_tree(AB_CD);
    // The same tree rooted at the cherry node n1 instead of on the middle edge.
    let rerooted = weighted_tree(&["n1>A:1", "n1>B:2", "n1>n2:1", "n2>C:4", "n2>D:8"]);
    assert_eq!(spearman(&a, &rerooted, "A B C D"), 1.0);
    // Different lengths, same order of the distances AB 6, AC 11, AD 19, BC 13, BD 21, CD 24
    // (AB 3, AC 6, AD 10, BC 7, BD 11, CD 12 in `a`): ranks agree, so rho is 1.
    let stretched = weighted_tree(&["m>n1:1", "m>A:2", "m>B:4", "n1>C:8", "n1>D:16"]);
    assert_eq!(spearman(&a, &stretched, "A B C D"), 1.0);
}

#[test]
fn a_swap_without_ties_gives_the_hand_computed_value() {
    // Second tree pairs A with C and B with D, middle edge 1.5: AB 4.5, AC 5, AD 10.5, BC 7.5,
    // BD 10, CD 13.5. In the pair order AB AC AD BC BD CD the first tree ranks
    // 1 2 4 3 5 6 and the second 1 2 5 3 4 6: sum of squared rank differences 2, so
    // rho = 1 - 6 * 2 / (6 * 35) = 33/35.
    let first = weighted_tree(AB_CD);
    let second = weighted_tree(&[
        "r>n1:0.75",
        "r>n2:0.75",
        "n1>A:1",
        "n1>C:4",
        "n2>B:2",
        "n2>D:8",
    ]);
    let rho = spearman(&first, &second, "A B C D");
    assert!((rho - 33.0 / 35.0).abs() < 1e-12, "{rho}");
}

#[test]
fn tied_distances_share_the_average_rank() {
    // All lengths 1. First tree AB|CD: distances 2 4 4 4 4 2 (pairs AB AC AD BC BD CD), ranks
    // 1.5 4.5 4.5 4.5 4.5 1.5. Second tree AC|BD: 4 2 4 4 2 4, ranks 4.5 1.5 4.5 4.5 1.5 4.5.
    // Both rank means are 3.5, so the deviations are -2 1 1 1 1 -2 and 1 -2 1 1 -2 1: products
    // sum to -6 over a variance sum of 12 each, rho = -1/2.
    let first = tree(&["r>n1", "r>n2", "n1>A", "n1>B", "n2>C", "n2>D"]);
    let second = tree(&["r>n1", "r>n2", "n1>A", "n1>C", "n2>B", "n2>D"]);
    let rho = spearman(&first, &second, "A B C D");
    assert_eq!(rho, -0.5);
}
