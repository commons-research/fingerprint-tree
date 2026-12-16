//! What partitioning costs: the default-block-size tree against exact neighbour joining on the
//! committed 5,000-Structure LOTUS sample, by normalised Robinson–Foulds distance.
//!
//! Exact neighbour joining on 5,000 Fingerprints is O(n³) and takes minutes; debug builds are
//! far slower. Run it in release mode:
//!
//! ```sh
//! cargo test --release --test quality -- --ignored --nocapture
//! ```

use std::collections::{HashMap, HashSet};
use std::fs;

use fingerprint_tree::{Edge, Options, build_tree};

struct Sample {
    ids: Vec<String>,
    fingerprints: Vec<Vec<u32>>,
}

fn load_sample() -> Sample {
    let path = format!("{}/tests/fixtures/lotus_5k.tsv", env!("CARGO_MANIFEST_DIR"));
    let text = fs::read_to_string(path).unwrap();
    let mut ids = Vec::new();
    let mut fingerprints = Vec::new();
    for line in text.lines().skip(1) {
        let mut cells = line.split('\t');
        ids.push(cells.next().unwrap().to_owned());
        fingerprints.push(cells.map(|c| c.parse().unwrap()).collect());
    }
    Sample { ids, fingerprints }
}

/// The non-trivial unrooted bipartitions of a tree, each as the bitset over `index` of the side
/// that does not contain leaf 0. Multifurcations (Twins) simply contribute fewer bipartitions;
/// the two edges at a degree-2 root describe one bipartition and collapse in the set.
fn bipartitions(edges: &[Edge], index: &HashMap<&str, usize>) -> HashSet<Vec<u64>> {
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
fn normalised_rf(a: &[Edge], b: &[Edge], ids: &[String]) -> f64 {
    let index: HashMap<&str, usize> = ids
        .iter()
        .enumerate()
        .map(|(i, id)| (id.as_str(), i))
        .collect();
    let (a, b) = (bipartitions(a, &index), bipartitions(b, &index));
    let shared = a.intersection(&b).count();
    let distance = a.len() + b.len() - 2 * shared;
    let (distance, maximum) = (
        u32::try_from(distance).unwrap(),
        u32::try_from(a.len() + b.len()).unwrap(),
    );
    f64::from(distance) / f64::from(maximum)
}

#[test]
fn normalised_rf_is_zero_for_equal_trees_and_one_for_disjoint_splits() {
    // ((a,b),(c,d)) versus ((a,c),(b,d)) share no bipartition: 2 + 2 − 0 over 2 + 2.
    let ids: Vec<String> = ["a", "b", "c", "d"].map(String::from).to_vec();
    let tree = |pairs: [(&str, &str); 6]| -> Vec<Edge> {
        pairs
            .iter()
            .map(|(child, parent)| Edge {
                child: (*child).to_owned(),
                parent: (*parent).to_owned(),
                branch_length: 1.0,
            })
            .collect()
    };
    let ab_cd = tree([
        ("n1", "n0"),
        ("a", "n1"),
        ("b", "n1"),
        ("n2", "n0"),
        ("c", "n2"),
        ("d", "n2"),
    ]);
    let ac_bd = tree([
        ("n1", "n0"),
        ("a", "n1"),
        ("c", "n1"),
        ("n2", "n0"),
        ("b", "n2"),
        ("d", "n2"),
    ]);
    assert_eq!(normalised_rf(&ab_cd, &ab_cd, &ids), 0.0);
    assert_eq!(normalised_rf(&ab_cd, &ac_bd, &ids), 1.0);
}

#[test]
#[ignore = "exact neighbour joining on 5,000 Fingerprints takes minutes; run with --release"]
fn partitioned_tree_stays_close_to_exact_neighbour_joining() {
    let sample = load_sample();
    let partitioned = build_tree(&sample.ids, &sample.fingerprints, &Options::default()).unwrap();
    let exact_options = Options::default().with_block_size(sample.ids.len());
    let exact = build_tree(&sample.ids, &sample.fingerprints, &exact_options).unwrap();
    assert_eq!(partitioned.dropped, exact.dropped);

    let kept: Vec<String> = sample
        .ids
        .iter()
        .filter(|id| !exact.dropped.contains(id))
        .cloned()
        .collect();
    let rf = normalised_rf(&partitioned.edges, &exact.edges, &kept);
    eprintln!(
        "normalised RF, default B vs exact NJ on {} Structures: {rf:.4}",
        kept.len()
    );
    assert!(rf <= RF_BOUND, "normalised RF {rf} above {RF_BOUND}");
}

/// Upper bound on the normalised RF distance. Measured 0.5411 (release, seed 0, default B = 2,000
/// against exact neighbour joining, 5,000 Structures); the build is deterministic, so the bound
/// only leaves room for deliberate changes of the partitioning.
const RF_BOUND: f64 = 0.60;
