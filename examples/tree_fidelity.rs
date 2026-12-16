//! Report the Tree fidelity of partitioned Fingerprint trees against the Exact tree.
//!
//! Usage: `cargo run --release --example tree_fidelity -- [--sample <tsv>] [--rows N]`
//!
//! The input is the committed 5,000-Structure LOTUS sample (`tests/fixtures/lotus_5k.tsv`) unless
//! `--sample` names another TSV with the same layout (header, then id and counts per row).
//! `--rows N` keeps only the first N rows: a cheap way to try the report or check that it is
//! deterministic. Exact neighbour joining on 5,000 Fingerprints takes minutes (far longer in
//! debug), so the example refuses to run in a debug build.
//!
//! # What is measured
//!
//! * The **Exact tree** is built once: one neighbour joining over every distinct Fingerprint.
//! * The **noise floor** is the same metrics between the Exact tree and the Exact trees of
//!   the [`FLOOR_SEEDS`] seeded random permutations of the input rows. It shows how much
//!   tie-breaking alone moves the Exact tree, so no number is read without it. Floor cells report
//!   the mean and the maximum.
//! * The **sweep** builds a partitioned tree for every block size in [`BLOCK_SIZES`] and every seed
//!   in [`SEEDS`]. Sweep cells report the mean and the min–max over seeds.
//!
//! Standard output holds the run settings, then one Markdown table per metric: one row per block
//! size and a floor row. The tables are deterministic for a fixed input and are meant to be
//! pasted into the README; the settings carry the machine state (threads, load average), and
//! timings go to standard error.
//!
//! # Adding a metric
//!
//! A metric is one entry of [`METRICS`]: a title, its column names and a `measure` function that
//! turns one build into one value per column. Each build, partitioned or floor, is a whole
//! [`FingerprintTree`] (`edges`, `blocks`, `dropped`), measured against the [`Reference`] (the
//! Exact tree and its Leaf ids; add fields there if a metric needs more). The generic [`render`]
//! prints every entry of [`METRICS`] with its floor row, so a new metric is one `measure`
//! function plus one entry; reuse the functions of `tests/support/metrics.rs` rather than
//! computing anything here.

use std::{env, fs, process::Command, time::Instant};

use anyhow::{Context, Result, bail};
use fingerprint_tree::{FingerprintTree, Options, build_tree};

#[path = "../tests/support/metrics.rs"]
mod metrics;

use metrics::{
    BANDS, Topology, clades, cophenetic_spearman, leaf_index, normalised_rf, recovery_by_band,
};

const BLOCK_SIZES: [usize; 6] = [2000, 1000, 500, 250, 100, 50];
const SEEDS: std::ops::Range<u64> = 0..5;
/// Seeds of the permutations whose Exact trees make the noise floor.
const FLOOR_SEEDS: [u64; 3] = [0, 1, 2];
const DEFAULT_SAMPLE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/lotus_5k.tsv");

/// What every metric is measured against.
struct Reference {
    /// The Exact tree.
    exact: FingerprintTree,
    /// Ids of the Leaves of every tree under comparison: the input ids without the dropped ones.
    kept: Vec<String>,
}

/// One table of the report.
struct Metric {
    title: &'static str,
    /// One name per value `measure` returns.
    columns: &'static [&'static str],
    /// The values of one build, one per column.
    measure: fn(&Reference, &FingerprintTree) -> Vec<f64>,
}

/// The tables of the report, in print order.
const METRICS: &[Metric] = &[
    Metric {
        title: "Normalised RF distance to the Exact tree",
        columns: &["RF"],
        measure: rf,
    },
    Metric {
        title: "Clade recovery: share of the Exact tree's non-trivial clades found exactly, by clade size (Leaves)",
        columns: &["2–9", "10–99", "100–999", "≥1000", "all"],
        measure: clade_recovery,
    },
    Metric {
        title: "Transfer distance: Leaves to move to recover an Exact-tree clade, mean over clades",
        columns: &["mean"],
        measure: transfer_distance,
    },
    Metric {
        title: "Spearman correlation of leaf-to-leaf path lengths with the Exact tree",
        columns: &["Spearman"],
        measure: spearman,
    },
];

fn rf(reference: &Reference, tree: &FingerprintTree) -> Vec<f64> {
    vec![normalised_rf(
        &tree.edges,
        &reference.exact.edges,
        &reference.kept,
    )]
}

/// The Exact tree's non-trivial clades and the transfer distance of each to `tree`.
fn clade_distances(reference: &Reference, tree: &FingerprintTree) -> (Vec<Vec<u64>>, Vec<usize>) {
    let index = leaf_index(&reference.kept);
    let exact = clades(&reference.exact.edges, &index);
    let distances = Topology::new(&tree.edges, &index).transfer_distances(&exact);
    (exact, distances)
}

/// Recovery per band of [`BANDS`], then over all clades; `NaN` (shown as `n/a`) where the Exact
/// tree has no clade of that size, for example no 1000-Leaf clade in a 1,000-row run.
fn clade_recovery(reference: &Reference, tree: &FingerprintTree) -> Vec<f64> {
    let (exact, distances) = clade_distances(reference, tree);
    let mut values: Vec<f64> = recovery_by_band(&exact, &distances)
        .into_iter()
        .map(|share| share.unwrap_or(f64::NAN))
        .collect();
    debug_assert_eq!(values.len(), BANDS.len());
    let found = distances.iter().filter(|&&d| d == 0).count();
    values.push(count(found) / count(exact.len()));
    values
}

fn transfer_distance(reference: &Reference, tree: &FingerprintTree) -> Vec<f64> {
    let (_, distances) = clade_distances(reference, tree);
    let distances: Vec<f64> = distances.into_iter().map(count).collect();
    vec![mean(&distances)]
}

fn count(n: usize) -> f64 {
    f64::from(u32::try_from(n).expect("counts fit u32"))
}

fn spearman(reference: &Reference, tree: &FingerprintTree) -> Vec<f64> {
    vec![cophenetic_spearman(
        &tree.edges,
        &reference.exact.edges,
        &reference.kept,
    )]
}

/// The values of every [`METRICS`] entry for one build: `[metric][column]`.
type Measurement = Vec<Vec<f64>>;

fn measure(reference: &Reference, tree: &FingerprintTree) -> Measurement {
    METRICS
        .iter()
        .map(|metric| (metric.measure)(reference, tree))
        .collect()
}

/// How a row's cells show the spread over its builds.
#[derive(Clone, Copy)]
enum Spread {
    /// Mean and min–max (the sweep over seeds).
    Range,
    /// Mean and maximum (the noise floor).
    Max,
}

/// The builds behind one table row.
struct Group {
    label: String,
    spread: Spread,
    builds: Vec<Measurement>,
}

struct Sample {
    ids: Vec<String>,
    fingerprints: Vec<Vec<u32>>,
}

struct Args {
    sample: String,
    rows: Option<usize>,
}

fn parse_args() -> Result<Args> {
    let mut args = Args {
        sample: DEFAULT_SAMPLE.to_owned(),
        rows: None,
    };
    let mut raw = env::args().skip(1);
    while let Some(flag) = raw.next() {
        let value = raw.next();
        match (flag.as_str(), value) {
            ("--sample", Some(path)) => args.sample = path,
            ("--rows", Some(n)) => args.rows = Some(n.parse().context("--rows takes a count")?),
            _ => bail!("usage: tree_fidelity [--sample <tsv>] [--rows N]"),
        }
    }
    Ok(args)
}

fn load_sample(args: &Args) -> Result<Sample> {
    let text =
        fs::read_to_string(&args.sample).with_context(|| format!("reading {}", args.sample))?;
    let mut ids = Vec::new();
    let mut fingerprints = Vec::new();
    for line in text.lines().skip(1).take(args.rows.unwrap_or(usize::MAX)) {
        let mut cells = line.split('\t');
        ids.push(cells.next().context("empty row")?.to_owned());
        fingerprints.push(
            cells
                .map(|c| c.parse().with_context(|| format!("count {c:?}")))
                .collect::<Result<_>>()?,
        );
    }
    Ok(Sample { ids, fingerprints })
}

/// splitmix64: small, seedable and stable across platforms.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform-enough integer in `0..n` (modulo bias is below 2^-40 for any row count).
    fn below(&mut self, n: usize) -> usize {
        let n = u64::try_from(n).expect("usize fits u64");
        usize::try_from(self.next() % n).expect("value below a usize fits usize")
    }
}

/// A seeded Fisher–Yates shuffle of `0..n`.
fn permutation(n: usize, seed: u64) -> Vec<usize> {
    let mut order: Vec<usize> = (0..n).collect();
    let mut rng = Rng(seed);
    for end in (1..n).rev() {
        order.swap(end, rng.below(end + 1));
    }
    order
}

/// The Exact tree of the sample's rows taken in `order`.
fn exact_tree_in_order(sample: &Sample, order: &[usize]) -> Result<FingerprintTree> {
    let ids: Vec<&str> = order.iter().map(|&i| sample.ids[i].as_str()).collect();
    let fingerprints: Vec<&[u32]> = order
        .iter()
        .map(|&i| sample.fingerprints[i].as_slice())
        .collect();
    let options = Options::default().with_block_size(sample.ids.len().max(1));
    Ok(build_tree(&ids, &fingerprints, &options)?)
}

fn load_average() -> String {
    Command::new("uptime")
        .output()
        .ok()
        .and_then(|out| String::from_utf8(out.stdout).ok())
        .and_then(|text| {
            let (_, rest) = text.split_once("load average")?;
            let (_, values) = rest.split_once(':')?;
            Some(values.trim().to_owned())
        })
        .unwrap_or_else(|| "unknown".to_owned())
}

fn mean(values: &[f64]) -> f64 {
    let count = u32::try_from(values.len()).expect("few builds");
    values.iter().sum::<f64>() / f64::from(count)
}

fn cell(values: &[f64], spread: Spread) -> String {
    if values.iter().any(|v| v.is_nan()) {
        return "n/a".to_owned();
    }
    let low = values.iter().copied().fold(f64::INFINITY, f64::min);
    let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mean = mean(values);
    match spread {
        Spread::Range => format!("{mean:.4} ({low:.4}–{high:.4})"),
        Spread::Max => format!("{mean:.4} (max {high:.4})"),
    }
}

/// Prints the table of `metrics[at]`: one row per group, one cell per column.
fn render(at: usize, metric: &Metric, groups: &[Group]) {
    println!("\n### {}\n", metric.title);
    println!("| Block size | {} |", metric.columns.join(" | "));
    println!("|---:|{}", "---|".repeat(metric.columns.len()));
    for group in groups {
        print!("| {} |", group.label);
        for column in 0..metric.columns.len() {
            let values: Vec<f64> = group.builds.iter().map(|build| build[at][column]).collect();
            print!(" {} |", cell(&values, group.spread));
        }
        println!();
    }
}

fn main() -> Result<()> {
    if cfg!(debug_assertions) {
        bail!("run in release mode: cargo run --release --example tree_fidelity");
    }
    let args = parse_args()?;
    let sample = load_sample(&args)?;
    let rows = sample.ids.len();

    println!("## Tree fidelity settings\n");
    println!("- build: release");
    println!("- threads: {}", rayon::current_num_threads());
    println!("- load average: {}", load_average());
    println!("- sample: {} ({rows} rows)", args.sample);
    println!(
        "- sweep: block sizes {BLOCK_SIZES:?} × seeds {}..{}; floor: {} permutations",
        SEEDS.start,
        SEEDS.end - 1,
        FLOOR_SEEDS.len()
    );

    let started = Instant::now();
    let in_order: Vec<usize> = (0..rows).collect();
    let exact = exact_tree_in_order(&sample, &in_order)?;
    eprintln!(
        "Exact tree: {} edges, {:.1}s",
        exact.edges.len(),
        started.elapsed().as_secs_f64()
    );
    let kept: Vec<String> = sample
        .ids
        .iter()
        .filter(|id| !exact.dropped.contains(id))
        .cloned()
        .collect();
    let reference = Reference { exact, kept };

    let mut floor = Group {
        label: format!("floor ({} permutations)", FLOOR_SEEDS.len()),
        spread: Spread::Max,
        builds: Vec::new(),
    };
    for seed in FLOOR_SEEDS {
        let started = Instant::now();
        let tree = exact_tree_in_order(&sample, &permutation(rows, seed))?;
        floor.builds.push(measure(&reference, &tree));
        eprintln!(
            "floor permutation {seed}: {:.1}s",
            started.elapsed().as_secs_f64()
        );
    }

    let mut groups = Vec::new();
    for block_size in BLOCK_SIZES {
        let mut group = Group {
            label: block_size.to_string(),
            spread: Spread::Range,
            builds: Vec::new(),
        };
        for seed in SEEDS {
            let started = Instant::now();
            let options = Options::default()
                .with_block_size(block_size)
                .with_seed(seed);
            let tree = build_tree(&sample.ids, &sample.fingerprints, &options)?;
            group.builds.push(measure(&reference, &tree));
            eprintln!(
                "block size {block_size}, seed {seed}: {} Blocks, {:.1}s",
                tree.blocks.len(),
                started.elapsed().as_secs_f64()
            );
        }
        groups.push(group);
    }
    groups.push(floor);

    for (at, metric) in METRICS.iter().enumerate() {
        render(at, metric, &groups);
    }
    Ok(())
}
