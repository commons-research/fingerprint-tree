//! What partitioning costs: the default-block-size tree against exact neighbour joining on the
//! committed 5,000-Structure LOTUS sample, by normalised Robinson–Foulds distance.
//!
//! Exact neighbour joining on 5,000 Fingerprints is O(n³) and takes minutes; debug builds are
//! far slower. Run it in release mode:
//!
//! ```sh
//! cargo test --release --test quality -- --ignored --nocapture
//! ```

use std::fs;

use fingerprint_tree::{Options, build_tree};

#[path = "support/metrics.rs"]
mod metrics;

use metrics::normalised_rf;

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
