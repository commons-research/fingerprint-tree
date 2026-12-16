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

#[test]
fn five_structures_match_canonical_neighbour_joining_with_an_off_centre_root() {
    let edges = build(&["a", "b", "c", "d", "e"], &[&[1], &[2], &[4], &[8], &[16]]).unwrap();
    assert_edges(
        &edges,
        &[
            ("n1", "n0", 5.0 / 768.0),
            ("n2", "n1", 23.0 / 128.0),
            ("a", "n2", 31.0 / 96.0),
            ("b", "n2", 17.0 / 96.0),
            ("c", "n1", 25.0 / 128.0),
            ("n3", "n0", 133.0 / 768.0),
            ("d", "n3", 21.0 / 128.0),
            ("e", "n3", 43.0 / 128.0),
        ],
    );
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
            ("n1", "n0", 0.0),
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
        assert!(edge.branch_length >= 0.0);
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
    // centre, with both twins at distance 0.
    let tree = build_full(
        &["a", "a2", "b", "c"],
        &[&[2, 0], &[2, 0], &[0, 2], &[1, 1]],
    );
    assert!(tree.dropped.is_empty());
    assert_edges(
        &tree.edges,
        &[
            ("n1", "n0", 0.5),
            ("a", "n1", 0.0),
            ("a2", "n1", 0.0),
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
            ("a", "n1", 0.0),
            ("a2", "n1", 0.0),
            ("b", "n0", 0.25),
        ],
    );
}

#[test]
fn only_twins_hang_from_a_single_root() {
    let tree = build_full(&["a", "b", "c"], &[&[1, 2], &[1, 2], &[1, 2]]);
    assert!(tree.dropped.is_empty());
    assert_edges(
        &tree.edges,
        &[("a", "n0", 0.0), ("b", "n0", 0.0), ("c", "n0", 0.0)],
    );
    let pair = build_full(&["a", "b"], &[&[4], &[4]]);
    assert_edges(&pair.edges, &[("a", "n0", 0.0), ("b", "n0", 0.0)]);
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
            assert_eq!(edge.branch_length, 0.0);
        }
    }
}

#[test]
fn the_tree_of_twinned_input_is_the_tree_of_the_distinct_fingerprints_with_the_twins_expanded() {
    // Distinct fingerprints only, then the same with b and d twinned: every other edge unchanged.
    let plain = build_full(&["a", "b", "c", "d"], &[&[1], &[2], &[4], &[8]]);
    let twinned = build_full(
        &["a", "b", "b2", "c", "d", "d2", "d3"],
        &[&[1], &[2], &[2], &[4], &[8], &[8], &[8]],
    );
    let lengths = |tree: &FingerprintTree, child: &str| {
        tree.edges
            .iter()
            .find(|e| e.child == child)
            .map(|e| e.branch_length)
    };
    // Twinned leaves b and d now name internal nodes in the plain tree's place: their edge
    // lengths move to the parents, which are looked up through the twin.
    let parent_length = |tree: &FingerprintTree, twin: &str| {
        let parent = &tree.edges.iter().find(|e| e.child == twin).unwrap().parent;
        lengths(tree, parent).unwrap()
    };
    assert_eq!(lengths(&twinned, "a"), lengths(&plain, "a"));
    assert_eq!(lengths(&twinned, "c"), lengths(&plain, "c"));
    assert_eq!(parent_length(&twinned, "b"), lengths(&plain, "b").unwrap());
    assert_eq!(parent_length(&twinned, "d"), lengths(&plain, "d").unwrap());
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
    let (ids, fingerprints) = scattered(30, 6);
    let exact = build_tree(&ids, &fingerprints, &Options::default())
        .unwrap()
        .edges;
    assert_eq!(partitioned(&ids, &fingerprints, 30, 7), exact);
    assert_eq!(partitioned(&ids, &fingerprints, 1000, 99), exact);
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
