//! The tree metrics shared by the quality test and the fidelity report, checked on small
//! hand-built trees with hand-computed values.

#[path = "support/metrics.rs"]
mod metrics;

use fingerprint_tree::Edge;
use metrics::{
    Topology, bipartitions, block_of_leaf, clade_size, clades, cophenetic_spearman, leaf_index,
    leaf_set, normalised_rf, recovery_by_band, restrict, spans_blocks,
};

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

/// Edges `parent>prefix1 .. parent>prefixN`.
fn star(parent: &str, prefix: &str, n: usize) -> Vec<String> {
    (1..=n).map(|i| format!("{parent}>{prefix}{i}")).collect()
}

fn from_strings(pairs: &[String]) -> Vec<Edge> {
    tree(&pairs.iter().map(String::as_str).collect::<Vec<_>>())
}

fn names(prefix: &str, range: std::ops::RangeInclusive<usize>) -> Vec<String> {
    range.map(|i| format!("{prefix}{i}")).collect()
}

/// Leaves `a1..a10`, `b1..b6`, `c1..c8` under a degree-3 root. The clades (smaller sides) are
/// `a1..a8` (8), `a1..a10` (10), `b1..b6` (6) and `c1..c8` (8).
fn three_groups() -> (Vec<Edge>, Vec<String>) {
    let mut pairs: Vec<String> = ["r>nA", "r>nB", "r>nC", "nA>nA1", "nA>a9", "nA>a10"]
        .map(str::to_owned)
        .into();
    pairs.extend(star("nA1", "a", 8));
    pairs.extend(star("nB", "b", 6));
    pairs.extend(star("nC", "c", 8));
    let mut ids = names("a", 1..=10);
    ids.extend(names("b", 1..=6));
    ids.extend(names("c", 1..=8));
    (from_strings(&pairs), ids)
}

/// `three_groups` with leaf `a10` moved from the `a` group into the `b` group.
fn a10_moved_to_b() -> Vec<Edge> {
    let mut pairs: Vec<String> = ["r>nA", "r>nB", "r>nC", "nA>nA1", "nA>a9", "nB>a10"]
        .map(str::to_owned)
        .into();
    pairs.extend(star("nA1", "a", 8));
    pairs.extend(star("nB", "b", 6));
    pairs.extend(star("nC", "c", 8));
    from_strings(&pairs)
}

/// The (size, transfer distance) of every clade of `reference` in `other`, sorted.
fn size_and_distance(reference: &[Edge], other: &[Edge], ids: &[String]) -> Vec<(usize, usize)> {
    let index = leaf_index(ids);
    let reference = clades(reference, &index);
    let distances = Topology::new(other, &index).transfer_distances(&reference);
    let mut found: Vec<_> = reference
        .iter()
        .map(|c| clade_size(c))
        .zip(distances)
        .collect();
    found.sort_unstable();
    found
}

#[test]
fn a_clade_is_the_smaller_side_of_a_bipartition() {
    let (edges, ids) = three_groups();
    let index = leaf_index(&ids);
    let mut sizes: Vec<usize> = clades(&edges, &index)
        .iter()
        .map(|c| clade_size(c))
        .collect();
    sizes.sort_unstable();
    // The root has degree 3, so no bipartition is counted twice.
    assert_eq!(sizes, [6, 8, 8, 10]);
}

#[test]
fn clades_of_an_equal_split_take_the_side_without_the_first_leaf() {
    // Eight leaves: the bridge splits ABCD | EFGH; the clade is EFGH.
    let ids = ids("A B C D E F G H");
    let index = leaf_index(&ids);
    let found = clades(&tree(EIGHT), &index);
    assert_eq!(found.len(), 5);
    assert!(found.contains(&leaf_set(["E", "F", "G", "H"], &index)));
    assert!(!found.contains(&leaf_set(["A", "B", "C", "D"], &index)));
}

#[test]
fn identical_trees_recover_every_clade_at_transfer_distance_zero() {
    let (edges, ids) = three_groups();
    let found = size_and_distance(&edges, &edges, &ids);
    assert_eq!(found, [(6, 0), (8, 0), (8, 0), (10, 0)]);
    let index = leaf_index(&ids);
    let reference = clades(&edges, &index);
    let distances = vec![0; reference.len()];
    assert_eq!(
        recovery_by_band(&reference, &distances),
        [Some(1.0), Some(1.0), None, None]
    );
}

#[test]
fn moving_one_leaf_gives_the_hand_computed_transfer_distance() {
    // a10 leaves the a group for the b group. Clade a1..a10 is one Leaf from a1..a9; clade
    // b1..b6 is one Leaf from b1..b6+a10; a1..a8 and c1..c8 are untouched.
    let (edges, ids) = three_groups();
    let found = size_and_distance(&edges, &a10_moved_to_b(), &ids);
    assert_eq!(found, [(6, 1), (8, 0), (8, 0), (10, 1)]);
}

#[test]
fn moving_one_leaf_gives_the_hand_computed_recovery_per_band() {
    // Of the three clades of 2-9 Leaves, a1..a8 and c1..c8 are found, b1..b6 is not; the only
    // clade of 10-99 Leaves, a1..a10, is not found. No larger clades exist.
    let (edges, ids) = three_groups();
    let index = leaf_index(&ids);
    let reference = clades(&edges, &index);
    let distances = Topology::new(&a10_moved_to_b(), &index).transfer_distances(&reference);
    assert_eq!(
        recovery_by_band(&reference, &distances),
        [Some(2.0 / 3.0), Some(0.0), None, None]
    );
}

#[test]
fn bands_include_both_limits() {
    // Clades of 2, 9, 10, 99, 100, 999, 1000 and 1500 Leaves with hand-picked distances.
    let sizes = [2, 9, 10, 99, 100, 999, 1000, 1500];
    let distances = [0, 0, 0, 1, 1, 1, 0, 1];
    let reference: Vec<Vec<u64>> = sizes
        .iter()
        .map(|&size| {
            let mut set = vec![0u64; 24];
            (0..size).for_each(|bit| set[bit / 64] |= 1 << (bit % 64));
            set
        })
        .collect();
    assert_eq!(
        recovery_by_band(&reference, &distances),
        [Some(1.0), Some(0.5), Some(0.0), Some(0.5)]
    );
}

#[test]
fn clades_beyond_one_word_of_leaves_are_measured_alike() {
    // 70 Leaves in three groups of 30, 30 and 10; x30 moves into the y group.
    let groups = |moved: bool| {
        let mut pairs: Vec<String> = ["r>nX", "r>nY", "r>nZ"].map(str::to_owned).into();
        pairs.extend(star("nX", "x", if moved { 29 } else { 30 }));
        pairs.extend(star("nY", "y", 30));
        pairs.extend(star("nZ", "z", 10));
        if moved {
            pairs.push("nY>x30".to_owned());
        }
        from_strings(&pairs)
    };
    let reference = groups(false);
    let moved = groups(true);
    let mut ids = names("x", 1..=30);
    ids.extend(names("y", 1..=30));
    ids.extend(names("z", 1..=10));
    assert_eq!(
        size_and_distance(&reference, &moved, &ids),
        [(10, 0), (30, 1), (30, 1)]
    );
}

#[test]
fn a_leaf_set_that_is_a_clade_is_at_distance_zero_from_it() {
    let (edges, ids) = three_groups();
    let index = leaf_index(&ids);
    let topology = Topology::new(&edges, &index);
    let block = leaf_set(names("a", 1..=8).iter().map(String::as_str), &index);
    assert_eq!(topology.transfer_distance(&block), 0);
}

#[test]
fn a_leaf_set_one_move_from_a_clade_is_at_distance_one() {
    let (edges, ids) = three_groups();
    let index = leaf_index(&ids);
    let topology = Topology::new(&edges, &index);
    let mut leaves = names("a", 1..=8);
    leaves.push("b1".to_owned());
    let block = leaf_set(leaves.iter().map(String::as_str), &index);
    assert_eq!(topology.transfer_distance(&block), 1);
}

#[test]
fn a_scattered_leaf_set_is_at_most_its_size_minus_one_away() {
    // a1, b1, c1 share no clade; moving two Leaves onto the third reaches the Leaf itself.
    let (edges, ids) = three_groups();
    let index = leaf_index(&ids);
    let topology = Topology::new(&edges, &index);
    let block = leaf_set(["a1", "b1", "c1"], &index);
    assert_eq!(topology.transfer_distance(&block), 2);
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

/// The edges as sorted `parent>child:length` triples, to compare trees independent of edge order.
fn triples(edges: &[Edge]) -> Vec<String> {
    let mut found: Vec<String> = edges
        .iter()
        .map(|e| format!("{}>{}:{}", e.parent, e.child, e.branch_length))
        .collect();
    found.sort();
    found
}

fn restricted(edges: &[Edge], names: &str) -> Vec<String> {
    let ids = ids(names);
    triples(&restrict(edges, &leaf_index(&ids)))
}

/// ((a,b)x,(c,d)y)r with every length different, so contracted paths are checked by their sums.
const ABCD: &[&str] = &["r>x:1", "r>y:2", "x>a:3", "x>b:4", "y>c:5", "y>d:6"];

#[test]
fn restriction_keeps_the_branching_of_the_remaining_leaves() {
    let edges = weighted_tree(ABCD);
    // y keeps one child, so it is contracted into the branch to c: 2 + 5.
    assert_eq!(
        restricted(&edges, "a b c"),
        ["r>c:7", "r>x:1", "x>a:3", "x>b:4"]
    );
}

#[test]
fn restriction_contracts_every_node_left_with_one_child_and_a_one_child_root() {
    let edges = weighted_tree(ABCD);
    // x and y both contract: r joins a and c directly, over 1 + 3 and 2 + 5.
    assert_eq!(restricted(&edges, "a c"), ["r>a:4", "r>c:7"]);
    // r contracts too when one side holds every kept Leaf: x becomes the root.
    assert_eq!(restricted(&edges, "a b"), ["x>a:3", "x>b:4"]);
}

#[test]
fn restriction_to_one_leaf_has_no_branches_and_to_every_leaf_changes_nothing() {
    let edges = weighted_tree(ABCD);
    assert!(restricted(&edges, "d").is_empty());
    assert_eq!(restricted(&edges, "a b c d"), triples(&edges));
}

#[test]
fn restriction_keeps_a_polytomy_and_a_degree_two_root_of_the_remaining_leaves() {
    // r>(n1>(A,B), C, D): dropping B contracts n1 into the branch to A.
    let edges = weighted_tree(&["r>n1:1", "r>C:2", "r>D:3", "n1>A:4", "n1>B:5"]);
    assert_eq!(restricted(&edges, "A C D"), ["r>A:5", "r>C:2", "r>D:3"]);
    // Dropping D leaves r with two branches: the degree-2 root stays.
    assert_eq!(
        restricted(&edges, "A B C"),
        ["n1>A:4", "n1>B:5", "r>C:2", "r>n1:1"]
    );
}

#[test]
fn restricted_trees_compare_on_the_leaves_they_share() {
    // Both trees hold a b c d e; restricted to a b c d they are ((a,b),(c,d)) and ((a,c),(b,d)),
    // which differ in their only bipartition.
    let first = tree(&["r>x", "r>y", "x>a", "x>b", "y>z", "y>e", "z>c", "z>d"]);
    let second = tree(&["r>x", "r>y", "x>a", "x>c", "y>z", "y>e", "z>b", "z>d"]);
    let names = ids("a b c d");
    let index = leaf_index(&names);
    let (first, second) = (restrict(&first, &index), restrict(&second, &index));
    assert_eq!(normalised_rf(&first, &second, &names), 1.0);
}

#[test]
fn a_clade_spans_blocks_when_its_leaves_are_not_all_in_one() {
    let (edges, names) = three_groups();
    let index = leaf_index(&names);
    // Blocks as k-means might draw them: a1..a8 with b1; a9, a10 with b2..b6; all of c.
    let mut first = self::names("a", 1..=8);
    first.push("b1".to_owned());
    let mut second = self::names("a", 9..=10);
    second.extend(self::names("b", 2..=6));
    let blocks = [first, second, self::names("c", 1..=8)];
    let block_of = block_of_leaf(&blocks, &index);
    assert_eq!(block_of[index["a3"]], 0);
    assert_eq!(block_of[index["b6"]], 1);
    assert_eq!(block_of[index["c7"]], 2);
    let set = |ids: &[&str]| leaf_set(ids.iter().copied(), &index);
    assert!(!spans_blocks(&set(&["a1", "a8", "b1"]), &block_of));
    assert!(spans_blocks(&set(&["a1", "b2"]), &block_of));
    assert!(spans_blocks(&set(&["b1", "c1"]), &block_of));
    // The clades a1..a8 and c1..c8 sit inside a Block; a1..a10 and b1..b6 cross two.
    let sizes: Vec<usize> = clades(&edges, &index)
        .iter()
        .filter(|clade| spans_blocks(clade, &block_of))
        .map(|clade| clade_size(clade))
        .collect();
    assert_eq!(sizes.len(), 2);
    assert!(sizes.contains(&10) && sizes.contains(&6));
}
