//! Behaviour of the library entry point.

use std::collections::{HashMap, HashSet};

use fingerprint_tree::{Edge, Error, FingerprintTree, Options, build_tree};

fn build(ids: &[&str], fingerprints: &[&[u32]]) -> Result<Vec<Edge>, Error> {
    build_tree(ids, fingerprints, &Options::default()).map(|tree| tree.edges)
}

fn assert_edges(actual: &[Edge], expected: &[(&str, &str, f64)]) {
    let actual: Vec<(&str, &str, f64)> = actual
        .iter()
        .map(|e| (e.child.as_str(), e.parent.as_str(), e.branch_length))
        .collect();
    assert_eq!(actual.len(), expected.len(), "{actual:?}");
    for (a, e) in actual.iter().zip(expected) {
        assert!(
            a.0 == e.0 && a.1 == e.1 && (a.2 - e.2).abs() < 1e-12,
            "{actual:?} != {expected:?}"
        );
    }
}

/// Deterministic pseudo-random fingerprints without zero rows.
fn scattered(n: usize, width: usize) -> (Vec<String>, Vec<Vec<u32>>) {
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let ids = (0..n).map(|i| format!("s{i}")).collect();
    let fingerprints = (0..n)
        .map(|_| {
            let mut counts: Vec<u32> = (0..width).map(|_| (next() % 6) as u32).collect();
            counts[0] += 1;
            counts
        })
        .collect();
    (ids, fingerprints)
}

#[test]
fn two_structures_hang_from_a_root_at_half_their_distance() {
    // Distance 1 − 1/2.
    let edges = build(&["a", "b"], &[&[1], &[2]]).unwrap();
    assert_edges(&edges, &[("a", "n0", 0.25), ("b", "n0", 0.25)]);
}

#[test]
fn three_structures_join_at_a_root_on_the_node_in_the_middle_of_the_longest_path() {
    // d(a,b) = 1, d(a,c) = d(b,c) = 2/3: the star centre lies at the midpoint of a–b.
    let edges = build(&["a", "b", "c"], &[&[2, 0], &[0, 2], &[1, 1]]).unwrap();
    assert_edges(
        &edges,
        &[("a", "n0", 0.5), ("b", "n0", 0.5), ("c", "n0", 1.0 / 6.0)],
    );
}

#[test]
fn four_structures_with_a_tie_follow_the_documented_tie_break_and_midpoint_in_an_edge() {
    // Counts 1, 2, 4, 8: d = 1/2 for neighbours, 3/4 and 7/8 further out. Q ties between (a,b)
    // and (c,d); (a,b) joins first. The longest path a–d (29/32) is halved inside the edge
    // between the two joined nodes (7/32 long), splitting it 7/64 + 7/64.
    let edges = build(&["a", "b", "c", "d"], &[&[1], &[2], &[4], &[8]]).unwrap();
    assert_edges(
        &edges,
        &[
            ("n1", "n0", 0.109375),
            ("a", "n1", 0.34375),
            ("b", "n1", 0.15625),
            ("n2", "n0", 0.109375),
            ("c", "n2", 0.15625),
            ("d", "n2", 0.34375),
        ],
    );
}

/// The tree of counts 1, 2, 4, 8, 16 named a to e.
const FIVE_STRUCTURES: [(&str, &str, f64); 8] = [
    ("n1", "n0", 5.0 / 768.0),
    ("n2", "n1", 23.0 / 128.0),
    ("a", "n2", 31.0 / 96.0),
    ("b", "n2", 17.0 / 96.0),
    ("c", "n1", 25.0 / 128.0),
    ("n3", "n0", 133.0 / 768.0),
    ("d", "n3", 21.0 / 128.0),
    ("e", "n3", 43.0 / 128.0),
];

#[test]
fn five_structures_match_canonical_neighbour_joining_with_an_off_centre_root() {
    let edges = build(&["a", "b", "c", "d", "e"], &[&[1], &[2], &[4], &[8], &[16]]).unwrap();
    assert_edges(&edges, &FIVE_STRUCTURES);
}

#[test]
fn all_distances_equal_resolves_every_tie_by_creation_order() {
    // Every Q ties, so (a,b) joins; the final join leaves a zero edge between the two joined
    // nodes. The longest path from the lowest-index farthest leaf puts the root on a's parent.
    let edges = build(
        &["a", "b", "c", "d"],
        &[&[1, 0, 0, 0], &[0, 1, 0, 0], &[0, 0, 1, 0], &[0, 0, 0, 1]],
    )
    .unwrap();
    assert_edges(
        &edges,
        &[
            ("a", "n0", 0.5),
            ("b", "n0", 0.5),
            ("n1", "n0", 0.5),
            ("c", "n1", 0.5),
            ("d", "n1", 0.5),
        ],
    );
}

#[test]
fn internal_nodes_never_take_the_name_of_a_structure() {
    let edges = build(&["n0", "n1", "n2"], &[&[2, 0], &[0, 2], &[1, 1]]).unwrap();
    assert_edges(
        &edges,
        &[
            ("n0", "n3", 0.5),
            ("n1", "n3", 0.5),
            ("n2", "n3", 1.0 / 6.0),
        ],
    );
}

#[test]
fn internal_nodes_never_take_the_name_of_a_dropped_structure() {
    let tree = build_full(&["n0", "a", "b"], &[&[0], &[1], &[2]]);
    assert_eq!(tree.dropped, ["n0"]);
    assert_edges(&tree.edges, &[("a", "n1", 0.25), ("b", "n1", 0.25)]);
}

#[test]
fn fewer_than_two_structures_give_an_empty_tree() {
    assert!(build(&[], &[]).unwrap().is_empty());
    assert!(build(&["a"], &[&[3, 1]]).unwrap().is_empty());
}

#[test]
fn the_tree_is_connected_has_one_root_that_is_never_a_child_and_keeps_every_structure() {
    let (ids, fingerprints) = scattered(60, 5);
    let edges = build_tree(&ids, &fingerprints, &Options::default())
        .unwrap()
        .edges;

    let mut parent_of: HashMap<&str, &str> = HashMap::new();
    for edge in &edges {
        assert!(edge.branch_length > 0.0);
        assert!(
            parent_of
                .insert(edge.child.as_str(), edge.parent.as_str())
                .is_none(),
            "{} is a child twice",
            edge.child
        );
    }
    let roots: HashSet<&str> = edges
        .iter()
        .map(|e| e.parent.as_str())
        .filter(|p| !parent_of.contains_key(p))
        .collect();
    assert_eq!(roots.len(), 1, "{roots:?}");
    let root = *roots.iter().next().unwrap();
    assert!(!ids.iter().any(|id| id == root));
    for id in &ids {
        assert!(parent_of.contains_key(id.as_str()), "{id} is missing");
        let mut node = id.as_str();
        let mut steps = 0;
        while node != root {
            node = parent_of[node];
            steps += 1;
            assert!(steps <= edges.len(), "cycle above {id}");
        }
    }
    let internal = edges.len() + 1 - ids.len();
    assert!(
        parent_of.keys().filter(|k| k.starts_with('n')).count() == internal - 1,
        "internal nodes other than the root"
    );
}

#[test]
fn output_is_identical_for_every_thread_count() {
    let (ids, fingerprints) = scattered(150, 8);
    let run = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| build_tree(&ids, &fingerprints, &Options::default()).unwrap())
    };
    let one = run(1);
    assert_eq!(one, run(2));
    assert_eq!(one, run(7));
}

#[test]
fn partitioned_output_is_identical_for_every_thread_count() {
    let (ids, fingerprints) = scattered(400, 8);
    for (block_size, seed) in [(10, 0), (30, 5)] {
        let options = Options::default()
            .with_block_size(block_size)
            .with_seed(seed);
        let run = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| build_tree(&ids, &fingerprints, &options).unwrap())
        };
        let one = run(1);
        assert_eq!(one, run(4), "B={block_size}");
        assert_eq!(one, run(8), "B={block_size}");
    }
}

#[test]
fn a_repeated_id_is_an_error() {
    assert_eq!(
        build(&["a", "b", "a"], &[&[1], &[2], &[3]]),
        Err(Error::DuplicateId("a".into()))
    );
}

#[test]
fn fingerprints_of_different_lengths_are_an_error() {
    assert_eq!(
        build(&["a", "b"], &[&[1, 2], &[1]]),
        Err(Error::RaggedFingerprint {
            id: "b".into(),
            expected: 2,
            found: 1
        })
    );
}

#[test]
fn fingerprints_without_counts_are_an_error() {
    assert_eq!(
        build(&["a", "b"], &[&[], &[]]),
        Err(Error::EmptyFingerprint("a".into()))
    );
}

#[test]
fn ids_and_fingerprints_of_different_numbers_are_an_error() {
    assert_eq!(
        build(&["a", "b"], &[&[1]]),
        Err(Error::LengthMismatch {
            ids: 2,
            fingerprints: 1
        })
    );
}

fn build_full(ids: &[&str], fingerprints: &[&[u32]]) -> FingerprintTree {
    build_tree(ids, fingerprints, &Options::default()).unwrap()
}

#[test]
fn zero_fingerprints_are_dropped_reported_in_input_order_and_absent_from_the_edges() {
    let tree = build_full(
        &["z1", "a", "b", "z2"],
        &[&[0, 0], &[1, 0], &[2, 0], &[0, 0]],
    );
    assert_eq!(tree.dropped, ["z1", "z2"]);
    assert_edges(&tree.edges, &[("a", "n0", 0.25), ("b", "n0", 0.25)]);
}

#[test]
fn only_zero_fingerprints_give_an_empty_tree_and_every_id_dropped() {
    let tree = build_full(&["a", "b"], &[&[0], &[0]]);
    assert!(tree.edges.is_empty());
    assert_eq!(tree.dropped, ["a", "b"]);
}

#[test]
fn a_single_structure_beside_zero_fingerprints_gives_an_empty_tree() {
    let tree = build_full(&["z", "a"], &[&[0, 0], &[3, 1]]);
    assert!(tree.edges.is_empty());
    assert_eq!(tree.dropped, ["z"]);
}

#[test]
fn twins_hang_from_one_parent_that_sits_where_their_fingerprint_would_be_a_leaf() {
    // Without the twin a2 this is the star of three_structures: d(a,b) = 1, d(a,c) = d(b,c) = 2/3,
    // root on the centre. The twins a and a2 replace the leaf a by a parent n1 at 1/2 from the
    // centre, with both twins on ε-edges: half the smallest Distance, 2/3.
    let tree = build_full(
        &["a", "a2", "b", "c"],
        &[&[2, 0], &[2, 0], &[0, 2], &[1, 1]],
    );
    assert!(tree.dropped.is_empty());
    assert_edges(
        &tree.edges,
        &[
            ("n1", "n0", 0.5),
            ("a", "n1", 1.0 / 3.0),
            ("a2", "n1", 1.0 / 3.0),
            ("b", "n0", 0.5),
            ("c", "n0", 1.0 / 6.0),
        ],
    );
}

#[test]
fn two_distinct_fingerprints_one_of_them_twinned_root_between_the_twin_parent_and_the_other() {
    let tree = build_full(&["a", "a2", "b"], &[&[1], &[1], &[2]]);
    assert_edges(
        &tree.edges,
        &[
            ("n1", "n0", 0.25),
            ("a", "n1", 0.25),
            ("a2", "n1", 0.25),
            ("b", "n0", 0.25),
        ],
    );
}

#[test]
fn only_twins_hang_from_a_single_root_on_edges_of_the_fallback_epsilon() {
    let tree = build_full(&["a", "b", "c"], &[&[1, 2], &[1, 2], &[1, 2]]);
    assert!(tree.dropped.is_empty());
    assert_edges(
        &tree.edges,
        &[("a", "n0", 0.5), ("b", "n0", 0.5), ("c", "n0", 0.5)],
    );
    let pair = build_full(&["a", "b"], &[&[4], &[4]]);
    assert_edges(&pair.edges, &[("a", "n0", 0.5), ("b", "n0", 0.5)]);
}

#[test]
fn twin_parents_have_exactly_their_twins_as_children_and_no_other_node_has_them() {
    let (mut ids, mut fingerprints) = scattered(40, 5);
    // Twin groups of sizes 2, 3 and 4 plus a zero fingerprint, among the distinct ones.
    for (source, copies) in [(3usize, 1usize), (10, 2), (25, 3)] {
        for c in 0..copies {
            ids.push(format!("twin{source}_{c}"));
            fingerprints.push(fingerprints[source].clone());
        }
    }
    ids.push("zero".into());
    fingerprints.push(vec![0; 5]);
    let tree = build_tree(&ids, &fingerprints, &Options::default()).unwrap();
    assert_eq!(tree.dropped, ["zero"]);

    let mut children: HashMap<&str, Vec<&str>> = HashMap::new();
    let mut parent_of: HashMap<&str, &str> = HashMap::new();
    for edge in &tree.edges {
        children.entry(&edge.parent).or_default().push(&edge.child);
        parent_of.insert(&edge.child, &edge.parent);
    }
    assert!(!parent_of.contains_key("zero"));
    for source in [3usize, 10, 25] {
        let mut group: Vec<&str> = vec![ids[source].as_str()];
        group.extend(
            ids.iter()
                .filter(|id| id.starts_with(&format!("twin{source}_")))
                .map(String::as_str),
        );
        let parent = parent_of[group[0]];
        let mut under: Vec<&str> = children[parent].clone();
        under.sort_unstable();
        group.sort_unstable();
        assert_eq!(under, group);
        for member in &group {
            let edge = tree.edges.iter().find(|e| e.child == *member).unwrap();
            assert!(edge.branch_length > 0.0);
        }
    }
}

#[test]
fn twinning_leaves_the_edges_of_the_distinct_fingerprints_unchanged() {
    // Counts 1, 2, 4, 8 give the tree of four_structures_with_a_tie…. With b and d twinned, the
    // edges of the distinct fingerprints stay; each twinned Leaf becomes a parent n2 or n4 on the
    // same edge, and its twins hang from it on ε = 1/4 edges.
    let tree = build_full(
        &["a", "b", "b2", "c", "d", "d2", "d3"],
        &[&[1], &[2], &[2], &[4], &[8], &[8], &[8]],
    );
    assert_edges(
        &tree.edges,
        &[
            ("n1", "n0", 0.109375),
            ("a", "n1", 0.34375),
            ("n2", "n1", 0.15625),
            ("b", "n2", 0.25),
            ("b2", "n2", 0.25),
            ("n3", "n0", 0.109375),
            ("c", "n3", 0.15625),
            ("n4", "n3", 0.34375),
            ("d", "n4", 0.25),
            ("d2", "n4", 0.25),
            ("d3", "n4", 0.25),
        ],
    );
}

/// Smallest positive Distance among the distinct fingerprints, by brute force.
fn smallest_positive_distance(fingerprints: &[Vec<u32>]) -> f64 {
    let mut smallest = f64::INFINITY;
    for (i, a) in fingerprints.iter().enumerate() {
        for b in &fingerprints[i + 1..] {
            let min: u32 = a.iter().zip(b).map(|(x, y)| *x.min(y)).sum();
            let max: u32 = a.iter().zip(b).map(|(x, y)| *x.max(y)).sum();
            let distance = 1.0 - f64::from(min) / f64::from(max);
            if distance > 0.0 {
                smallest = smallest.min(distance);
            }
        }
    }
    smallest
}

#[test]
fn twin_and_non_positive_edges_get_epsilon_and_positive_edges_stay() {
    // Distances: d(a,b) = 1, d(a,c) = d(b,c) = 2/3, so ε = 1/3. The unclamped lengths of the
    // twinned star are 1/2, 1/2 and 1/6, all positive, and the twin edges are 0 before ε.
    let tree = build_full(
        &["a", "a2", "b", "c"],
        &[&[2, 0], &[2, 0], &[0, 2], &[1, 1]],
    );
    let length = |child: &str| {
        tree.edges
            .iter()
            .find(|e| e.child == child)
            .unwrap()
            .branch_length
    };
    let near = |actual: f64, expected: f64| assert!((actual - expected).abs() < 1e-12);
    near(length("a"), 1.0 / 3.0);
    near(length("a2"), 1.0 / 3.0);
    near(length("b"), 0.5);
    near(length("c"), 1.0 / 6.0);
    near(length("n1"), 0.5);
}

#[test]
fn twin_edges_are_half_the_smallest_positive_distance_found_by_brute_force() {
    // Wide counts give fingerprints whose count sums are spread out; the pair (0, 1) differs by
    // one count, so it is a near-neighbour pair hidden among far ones.
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut fingerprints: Vec<Vec<u32>> = (0..120)
        .map(|_| (0..7).map(|_| (next() % 400) as u32).collect())
        .collect();
    fingerprints[1] = fingerprints[0].clone();
    fingerprints[1][3] += 1;
    fingerprints[0][0] += 1;
    let expected = smallest_positive_distance(&fingerprints) / 2.0;
    let mut ids: Vec<String> = (0..fingerprints.len()).map(|i| format!("s{i}")).collect();
    ids.push("twin".into());
    fingerprints.push(fingerprints[17].clone());

    let tree = build_tree(&ids, &fingerprints, &Options::default()).unwrap();
    let twin = tree.edges.iter().find(|e| e.child == "twin").unwrap();
    assert_eq!(twin.branch_length, expected);
    assert!(tree.edges.iter().all(|e| e.branch_length > 0.0));
}

#[test]
fn every_branch_length_is_positive_for_degenerate_inputs() {
    // Equal Distances, Twins only, a lone distinct fingerprint twinned, and a zero beside Twins.
    let cases: Vec<(Vec<&str>, Vec<Vec<u32>>)> = vec![
        (
            vec!["a", "b", "c", "d", "e"],
            vec![
                vec![1, 0, 0, 0, 0],
                vec![0, 1, 0, 0, 0],
                vec![0, 0, 1, 0, 0],
                vec![0, 0, 0, 1, 0],
                vec![0, 0, 0, 0, 1],
            ],
        ),
        (vec!["a", "b"], vec![vec![3], vec![3]]),
        (vec!["a", "b", "c"], vec![vec![1, 1]; 3]),
        (
            vec!["a", "b", "z", "c"],
            vec![vec![5, 1], vec![5, 1], vec![0, 0], vec![5, 1]],
        ),
        (
            vec!["a", "b", "c", "d"],
            vec![vec![1], vec![1], vec![2], vec![2]],
        ),
    ];
    for (ids, fingerprints) in cases {
        let tree = build_tree(&ids, &fingerprints, &Options::default()).unwrap();
        assert!(!tree.edges.is_empty(), "{ids:?}");
        for edge in &tree.edges {
            assert!(edge.branch_length > 0.0, "{ids:?}: {edge:?}");
        }
    }
}

fn partitioned(
    ids: &[String],
    fingerprints: &[Vec<u32>],
    block_size: usize,
    seed: u64,
) -> Vec<Edge> {
    let options = Options::default()
        .with_block_size(block_size)
        .with_seed(seed);
    build_tree(ids, fingerprints, &options).unwrap().edges
}

#[test]
fn a_block_size_covering_every_fingerprint_gives_exact_neighbour_joining() {
    // Whatever the seed, five distinct fingerprints in blocks of at least five give the edges of
    // five_structures_match_canonical_neighbour_joining….
    let ids: Vec<String> = ["a", "b", "c", "d", "e"].map(String::from).to_vec();
    let fingerprints: Vec<Vec<u32>> = [1, 2, 4, 8, 16].map(|count| vec![count]).to_vec();
    for (block_size, seed) in [(5, 7), (1000, 99)] {
        assert_edges(
            &partitioned(&ids, &fingerprints, block_size, seed),
            &FIVE_STRUCTURES,
        );
    }
}

#[test]
fn small_blocks_still_give_a_valid_tree() {
    for (n, block_size) in [(20, 3), (35, 4), (50, 5), (50, 1)] {
        let (ids, fingerprints) = scattered(n, 8);
        let edges = partitioned(&ids, &fingerprints, block_size, 1);

        let leaves: HashSet<&str> = ids.iter().map(String::as_str).collect();
        let mut children = HashSet::new();
        for edge in &edges {
            assert!(
                edge.branch_length.is_finite() && edge.branch_length >= 0.0,
                "{edge:?}"
            );
            assert!(children.insert(edge.child.as_str()), "{edge:?} repeats");
        }
        for leaf in &leaves {
            assert!(children.contains(leaf), "leaf {leaf} missing");
        }
        let parents: HashSet<&str> = edges.iter().map(|e| e.parent.as_str()).collect();
        let roots: Vec<&&str> = parents.iter().filter(|p| !children.contains(**p)).collect();
        assert_eq!(roots.len(), 1, "n={n} B={block_size}: roots {roots:?}");
        for leaf in &leaves {
            assert!(!parents.contains(leaf), "leaf {leaf} has children");
        }
        // A tree on n leaves, all internal nodes reachable from the root.
        let internal = children.len() - leaves.len();
        assert_eq!(edges.len(), n + internal);
        let parent_of: HashMap<&str, &str> = edges
            .iter()
            .map(|e| (e.child.as_str(), e.parent.as_str()))
            .collect();
        for leaf in &leaves {
            let mut node = *leaf;
            let mut steps = 0;
            while let Some(&up) = parent_of.get(node) {
                node = up;
                steps += 1;
                assert!(steps <= edges.len(), "cycle above {leaf}");
            }
            assert_eq!(node, *roots[0]);
        }
    }
}

#[test]
fn partitioning_is_reproducible_for_a_seed() {
    let (ids, fingerprints) = scattered(60, 8);
    let first = partitioned(&ids, &fingerprints, 5, 42);
    assert_eq!(partitioned(&ids, &fingerprints, 5, 42), first);
}

#[test]
fn identical_fingerprints_beyond_a_block_still_split_into_blocks() {
    let ids: Vec<String> = (0..12).map(|i| format!("s{i}")).collect();
    let fingerprints = vec![vec![1u32, 2]; 12];
    let edges = partitioned(&ids, &fingerprints, 3, 0);
    let children: HashSet<&str> = edges.iter().map(|e| e.child.as_str()).collect();
    assert!(ids.iter().all(|id| children.contains(id.as_str())));
}

#[test]
fn a_zero_block_size_is_an_error() {
    let (ids, fingerprints) = scattered(5, 3);
    let options = Options::default().with_block_size(0);
    assert_eq!(
        build_tree(&ids, &fingerprints, &options),
        Err(Error::InvalidBlockSize)
    );
}

#[test]
fn partitioned_trees_with_twins_have_only_positive_branch_lengths() {
    let (mut ids, mut fingerprints) = scattered(150, 4);
    for source in [2usize, 40, 90] {
        ids.push(format!("twin{source}"));
        fingerprints.push(fingerprints[source].clone());
    }
    let options = Options::default().with_block_size(20);
    let tree = build_tree(&ids, &fingerprints, &options).unwrap();
    for id in &ids {
        assert!(tree.edges.iter().any(|e| &e.child == id), "{id} is missing");
    }
    for edge in &tree.edges {
        assert!(edge.branch_length > 0.0, "{edge:?}");
    }
}

fn sorted(mut block: Vec<String>) -> Vec<String> {
    block.sort();
    block
}

#[test]
fn at_or_below_the_block_size_one_block_holds_every_kept_structure() {
    let ids = ["a", "z", "b", "c"];
    let fingerprints: [&[u32]; 4] = [&[1, 0], &[0, 0], &[0, 3], &[2, 2]];
    for block_size in [3, 4, 2000] {
        let options = Options::default().with_block_size(block_size);
        let tree = build_tree(&ids, &fingerprints, &options).unwrap();
        assert_eq!(tree.blocks, vec![vec!["a", "b", "c"]], "B={block_size}");
    }
}

#[test]
fn no_kept_structure_gives_no_block() {
    let tree = build_full(&["a", "b"], &[&[0], &[0]]);
    assert!(tree.blocks.is_empty());
}

#[test]
fn twins_share_the_block_of_their_fingerprint_and_zero_fingerprints_are_in_no_block() {
    // Two well-separated groups; each holds a pair of Twins. `z` is a Zero fingerprint.
    let ids = ["a1", "a2", "a3", "z", "b1", "b2", "b3", "a4"];
    let fingerprints: [&[u32]; 8] = [
        &[9, 0],
        &[9, 0],
        &[8, 1],
        &[0, 0],
        &[0, 9],
        &[0, 9],
        &[1, 8],
        &[9, 1],
    ];
    let options = Options::default().with_block_size(4);
    let tree = build_tree(&ids, &fingerprints, &options).unwrap();
    assert_eq!(tree.blocks.len(), 2, "{:?}", tree.blocks);
    let mut blocks: Vec<Vec<String>> = tree.blocks.into_iter().map(sorted).collect();
    blocks.sort();
    assert_eq!(
        blocks,
        vec![vec!["a1", "a2", "a3", "a4"], vec!["b1", "b2", "b3"]]
    );
}

#[test]
fn every_kept_structure_is_in_exactly_one_block_of_at_most_the_block_size_distinct_fingerprints() {
    let (mut ids, mut fingerprints) = scattered(200, 8);
    // Twins of the first ten, and a Zero fingerprint.
    for i in 0..10 {
        ids.push(format!("twin{i}"));
        fingerprints.push(fingerprints[i].clone());
    }
    ids.push("zero".to_owned());
    fingerprints.push(vec![0; 8]);
    let options = Options::default().with_block_size(15).with_seed(3);
    let tree = build_tree(&ids, &fingerprints, &options).unwrap();
    assert!(tree.blocks.len() > 1);
    let mut all: Vec<&String> = tree.blocks.iter().flatten().collect();
    all.sort();
    let mut expected: Vec<&String> = ids.iter().filter(|id| *id != "zero").collect();
    expected.sort();
    assert_eq!(all, expected);
    let distinct = |block: &Vec<String>| {
        block
            .iter()
            .map(|id| &fingerprints[ids.iter().position(|i| i == id).unwrap()])
            .collect::<HashSet<_>>()
            .len()
    };
    for block in &tree.blocks {
        assert!(distinct(block) <= 15);
    }
}

#[test]
fn well_separated_groups_above_the_block_size_land_in_separate_blocks() {
    // Three groups of ten Fingerprints, each peaked on its own count.
    let mut ids = Vec::new();
    let mut fingerprints = Vec::new();
    for group in 0..3 {
        for i in 0..10u32 {
            ids.push(format!("g{group}_{i}"));
            let mut counts = vec![0u32; 3];
            counts[group] = 100 + i;
            counts[(group + 1) % 3] = i % 2;
            fingerprints.push(counts);
        }
    }
    let options = Options::default().with_block_size(10);
    let tree = build_tree(&ids, &fingerprints, &options).unwrap();
    let mut blocks: Vec<Vec<String>> = tree.blocks.into_iter().map(sorted).collect();
    blocks.sort();
    let expected: Vec<Vec<String>> = (0..3)
        .map(|g| sorted((0..10).map(|i| format!("g{g}_{i}")).collect()))
        .collect();
    assert_eq!(blocks, expected);
}
