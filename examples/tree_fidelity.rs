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
//!   the mean and the worst build: the largest value of a distance, the smallest of a similarity
//!   (clade recovery, Spearman correlation). An Exact tree is one Block, so its between-Block
//!   cells are `n/a`.
//! * The error is attributed to its stage from the Block membership of each build: **Partition
//!   quality** (how many Leaves must move for each Block to become a clade of the Exact tree),
//!   **within-Block fidelity** (RF and transfer distance of both trees restricted to one Block's
//!   Leaves) and **between-Block fidelity** (recovery and transfer distance of the Exact-tree
//!   clades that span more than one Block). Per-Block values are averaged weighted by Block size.
//! * The **sweep** builds a partitioned tree for every block size in [`BLOCK_SIZES`] and every seed
//!   in [`SEEDS`]. Sweep cells report the mean and the min–max over seeds.
//!
//! Standard output holds the run settings, then one Markdown table per metric: one row per block
//! size and a floor row. The tables are deterministic for a fixed input and are meant to be
//! pasted into the README; the settings carry the machine state (threads, load average), and
//! timings go to standard error.
//!
//! # Reading the tables
//!
//! Every table has one row per block size and a floor row. Each metric lists whether higher or
//! lower is better, which decides which build is the floor's worst. Cells that a build does not
//! define (no clade of that size, no clade spanning Blocks) print `n/a`.

use std::{collections::HashSet, env, fs, process::Command, time::Instant};

use anyhow::{Context, Result, bail};
use fingerprint_tree::{FingerprintTree, Options, build_tree};

#[path = "../tests/support/metrics.rs"]
mod metrics;

use metrics::{
    BANDS, LeafIndex, Topology, bipartitions, block_of_leaf, clades, cophenetic_ranks, leaf_index,
    leaf_set, normalised_rf_of, recovery_by_band, restrict, spans_blocks, spearman_of_ranks,
};

const BLOCK_SIZES: [usize; 6] = [2000, 1000, 500, 250, 100, 50];
const SEEDS: std::ops::Range<u64> = 0..5;
/// Seeds of the permutations whose Exact trees make the noise floor.
const FLOOR_SEEDS: [u64; 3] = [0, 1, 2];
const DEFAULT_SAMPLE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/lotus_5k.tsv");

/// What every metric is measured against: the Exact tree and everything derived from it alone,
/// computed once for the whole run.
struct Reference<'a> {
    /// The Exact tree.
    exact: &'a FingerprintTree,
    /// Ids of the Leaves of every tree under comparison: the input ids without the dropped ones.
    kept: &'a [String],
    /// The position of each Leaf in `kept`.
    index: LeafIndex<'a>,
    /// The Exact tree's non-trivial bipartitions.
    bipartitions: HashSet<Vec<u64>>,
    /// The Exact tree's non-trivial clades.
    clades: Vec<Vec<u64>>,
    /// The Exact tree prepared for transfer distances of Leaf sets.
    topology: Topology,
    /// The ranks of the Exact tree's leaf-to-leaf path lengths.
    ranks: Vec<f64>,
}

impl<'a> Reference<'a> {
    fn new(exact: &'a FingerprintTree, kept: &'a [String]) -> Self {
        let index = leaf_index(kept);
        Self {
            bipartitions: bipartitions(&exact.edges, &index),
            clades: clades(&exact.edges, &index),
            topology: Topology::new(&exact.edges, &index),
            ranks: cophenetic_ranks(&exact.edges, kept),
            exact,
            kept,
            index,
        }
    }
}

/// One build under comparison, with what several metrics share.
struct Build<'a> {
    /// A whole [`FingerprintTree`]: `edges`, `blocks` and `dropped`.
    tree: &'a FingerprintTree,
    /// The transfer distance to `tree` of each of the Exact tree's clades, in their order.
    clade_distances: Vec<usize>,
}

impl<'a> Build<'a> {
    fn new(reference: &Reference<'_>, tree: &'a FingerprintTree) -> Self {
        let topology = Topology::new(&tree.edges, &reference.index);
        Self {
            tree,
            clade_distances: topology.transfer_distances(&reference.clades),
        }
    }
}

/// Which way a column reads, so the noise floor can report its worst case.
#[derive(Clone, Copy)]
enum Better {
    /// A distance: the worst build has the largest value.
    Lower,
    /// A similarity or recovery share: the worst build has the smallest value.
    Higher,
}

/// One column of a table.
struct Column {
    name: &'static str,
    better: Better,
}

const fn lower(name: &'static str) -> Column {
    Column {
        name,
        better: Better::Lower,
    }
}

const fn higher(name: &'static str) -> Column {
    Column {
        name,
        better: Better::Higher,
    }
}

/// One table of the report.
struct Metric {
    title: &'static str,
    /// One per value `measure` returns.
    columns: &'static [Column],
    /// The values of one build, one per column; `NaN` (shown as `n/a`) where the metric is
    /// undefined for that build.
    measure: fn(&Reference, &Build) -> Vec<f64>,
}

/// The tables of the report, in print order.
const METRICS: &[Metric] = &[
    Metric {
        title: "Normalised RF distance to the Exact tree",
        columns: &[lower("RF")],
        measure: rf,
    },
    Metric {
        title: "Clade recovery: share of the Exact tree's non-trivial clades found exactly, by clade size (Leaves)",
        columns: &[
            higher("2-9"),
            higher("10-99"),
            higher("100-999"),
            higher(">=1000"),
            higher("all"),
        ],
        measure: clade_recovery,
    },
    Metric {
        title: "Transfer distance: Leaves to move to recover an Exact-tree clade, mean over clades",
        columns: &[lower("mean")],
        measure: transfer_distance,
    },
    Metric {
        title: "Spearman correlation of leaf-to-leaf path lengths with the Exact tree",
        columns: &[higher("Spearman")],
        measure: spearman,
    },
    Metric {
        title: "Partition quality: Leaves to move for a Block to become an Exact-tree clade, mean over Blocks weighted by Block size",
        columns: &[lower("mean")],
        measure: partition_quality,
    },
    Metric {
        title: "Within-Block fidelity: both trees restricted to one Block's Leaves, mean over Blocks of 4 or more Leaves weighted by Block size",
        columns: &[lower("RF"), lower("transfer distance")],
        measure: within_block,
    },
    Metric {
        title: "Between-Block fidelity: the Exact-tree clades that span more than one Block (n/a without such clades)",
        columns: &[higher("clade recovery"), lower("transfer distance")],
        measure: between_block,
    },
];

fn rf(reference: &Reference, build: &Build) -> Vec<f64> {
    let partitioned = bipartitions(&build.tree.edges, &reference.index);
    vec![normalised_rf_of(&partitioned, &reference.bipartitions)]
}

/// Recovery per band of [`BANDS`], then over all clades; `NaN` where the Exact tree has no clade
/// of that size, for example no 1000-Leaf clade in a 1,000-row run.
fn clade_recovery(reference: &Reference, build: &Build) -> Vec<f64> {
    let mut values: Vec<f64> = recovery_by_band(&reference.clades, &build.clade_distances)
        .into_iter()
        .map(|share| share.unwrap_or(f64::NAN))
        .collect();
    debug_assert_eq!(values.len(), BANDS.len());
    values.push(share_recovered(&build.clade_distances));
    values
}

/// The share of distances that are 0; `NaN` for none.
fn share_recovered(distances: &[usize]) -> f64 {
    let found = distances.iter().filter(|&&d| d == 0).count();
    leaves_as_f64(found) / leaves_as_f64(distances.len())
}

/// The mean of distances; `NaN` for none.
fn mean_distance(distances: &[usize]) -> f64 {
    leaves_as_f64(distances.iter().sum()) / leaves_as_f64(distances.len())
}

fn transfer_distance(_: &Reference, build: &Build) -> Vec<f64> {
    vec![mean_distance(&build.clade_distances)]
}

/// A count as a float; reports never hold more than `u32::MAX`.
fn leaves_as_f64(n: usize) -> f64 {
    f64::from(u32::try_from(n).expect("counts fit u32"))
}

fn spearman(reference: &Reference, build: &Build) -> Vec<f64> {
    let ranks = cophenetic_ranks(&build.tree.edges, reference.kept);
    vec![spearman_of_ranks(&ranks, &reference.ranks)]
}

/// The mean of `(weight, value)` pairs weighted by their sizes; `NaN` for none.
fn weighted_mean(values: &[(usize, f64)]) -> f64 {
    let total: usize = values.iter().map(|&(size, _)| size).sum();
    values
        .iter()
        .map(|&(size, value)| leaves_as_f64(size) * value)
        .sum::<f64>()
        / leaves_as_f64(total)
}

fn partition_quality(reference: &Reference, build: &Build) -> Vec<f64> {
    let moves: Vec<(usize, f64)> = build
        .tree
        .blocks
        .iter()
        .map(|block| {
            let leaves = leaf_set(block.iter().map(String::as_str), &reference.index);
            (
                block.len(),
                leaves_as_f64(reference.topology.transfer_distance(&leaves)),
            )
        })
        .collect();
    vec![weighted_mean(&moves)]
}

/// RF and transfer distance of each Block's Leaves between the partitioned tree and the Exact
/// tree, each restricted to those Leaves. A Block of fewer than 4 Leaves has no non-trivial
/// bipartition and a restricted Exact tree without clades has nothing to recover; such Blocks
/// leave the mean they cannot enter.
fn within_block(reference: &Reference, build: &Build) -> Vec<f64> {
    let (mut rfs, mut transfers) = (Vec::new(), Vec::new());
    for block in build.tree.blocks.iter().filter(|block| block.len() >= 4) {
        let index = leaf_index(block);
        let partitioned = restrict(&build.tree.edges, &index);
        let exact = restrict(&reference.exact.edges, &index);
        let rf = normalised_rf_of(
            &bipartitions(&partitioned, &index),
            &bipartitions(&exact, &index),
        );
        if !rf.is_nan() {
            rfs.push((block.len(), rf));
        }
        let clades = clades(&exact, &index);
        if !clades.is_empty() {
            let distances = Topology::new(&partitioned, &index).transfer_distances(&clades);
            transfers.push((block.len(), mean_distance(&distances)));
        }
    }
    vec![weighted_mean(&rfs), weighted_mean(&transfers)]
}

/// Recovery and transfer distance over the Exact-tree clades whose Leaves lie in more than one
/// Block; `NaN` for both when there are none, as for a single Block.
fn between_block(reference: &Reference, build: &Build) -> Vec<f64> {
    let block_of = block_of_leaf(&build.tree.blocks, &reference.index);
    let distances: Vec<usize> = reference
        .clades
        .iter()
        .zip(&build.clade_distances)
        .filter(|(clade, _)| spans_blocks(clade, &block_of))
        .map(|(_, &distance)| distance)
        .collect();
    vec![share_recovered(&distances), mean_distance(&distances)]
}

/// The values of every [`METRICS`] entry for one build: `[metric][column]`.
type Measurement = Vec<Vec<f64>>;

fn measure(reference: &Reference, tree: &FingerprintTree) -> Measurement {
    let build = Build::new(reference, tree);
    METRICS
        .iter()
        .map(|metric| (metric.measure)(reference, &build))
        .collect()
}

/// How a row's cells show the spread over its builds.
#[derive(Clone, Copy)]
enum Spread {
    /// Mean and min–max (the sweep over seeds).
    Range,
    /// Mean and the worst build (the noise floor): the largest value of a distance, the
    /// smallest of a similarity.
    Worst,
}

/// The builds behind one table row.
struct Group {
    label: String,
    spread: Spread,
    builds: Vec<Measurement>,
    /// Per build: Block count, mean Block size in Leaves, build time in seconds.
    shapes: Vec<[f64; 3]>,
}

/// Block count, mean Block size and build time of one build, timed from `started`.
fn shape(tree: &FingerprintTree, started: Instant) -> [f64; 3] {
    let seconds = started.elapsed().as_secs_f64();
    let blocks = tree.blocks.len();
    let leaves: usize = tree.blocks.iter().map(Vec::len).sum();
    [
        leaves_as_f64(blocks),
        leaves_as_f64(leaves) / leaves_as_f64(blocks.max(1)),
        seconds,
    ]
}

/// Prints Block count, mean Block size and build time per group, as mean (min–max).
fn render_shapes(groups: &[Group]) {
    println!("\n### Blocks and build time\n");
    println!("| Block size | Blocks | mean Block size (Leaves) | build time (s) |");
    println!("|---:|---|---|---|");
    for group in groups {
        print!("| {} |", group.label);
        for at in 0..3 {
            let values: Vec<f64> = group.shapes.iter().map(|shape| shape[at]).collect();
            print!(" {} |", cell(&values, Spread::Range, Better::Lower));
        }
        println!();
    }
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

fn cell(values: &[f64], spread: Spread, better: Better) -> String {
    if values.iter().any(|v| v.is_nan()) {
        return "n/a".to_owned();
    }
    let low = values.iter().copied().fold(f64::INFINITY, f64::min);
    let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mean = mean(values);
    match spread {
        Spread::Range => format!("{mean:.4} ({low:.4}–{high:.4})"),
        Spread::Worst => {
            let worst = match better {
                Better::Lower => high,
                Better::Higher => low,
            };
            format!("{mean:.4} (worst {worst:.4})")
        }
    }
}

/// Prints the table of `metrics[at]`: one row per group, one cell per column.
fn render(at: usize, metric: &Metric, groups: &[Group]) {
    println!("\n### {}\n", metric.title);
    let names: Vec<&str> = metric.columns.iter().map(|column| column.name).collect();
    println!("| Block size | {} |", names.join(" | "));
    println!("|---:|{}", "---|".repeat(metric.columns.len()));
    for group in groups {
        print!("| {} |", group.label);
        for (at_column, column) in metric.columns.iter().enumerate() {
            let values: Vec<f64> = group
                .builds
                .iter()
                .map(|build| build[at][at_column])
                .collect();
            print!(" {} |", cell(&values, group.spread, column.better));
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
        "- cells: sweep rows show mean (min–max over seeds); the floor row shows mean (worst of the permutations: the largest value of a distance, the smallest of a similarity or recovery share); the Blocks and build time table shows mean (min–max) on every row"
    );
    println!(
        "- sweep: block sizes {BLOCK_SIZES:?} × seeds {}..{}; floor: {} permutations",
        SEEDS.start,
        SEEDS.end - 1,
        FLOOR_SEEDS.len()
    );

    let started = Instant::now();
    let in_order: Vec<usize> = (0..rows).collect();
    let exact = exact_tree_in_order(&sample, &in_order)?;
    println!(
        "- Exact tree: {} edges, built in {:.1}s",
        exact.edges.len(),
        started.elapsed().as_secs_f64()
    );
    let kept: Vec<String> = sample
        .ids
        .iter()
        .filter(|id| !exact.dropped.contains(id))
        .cloned()
        .collect();
    let reference = Reference::new(&exact, &kept);

    let mut floor = Group {
        label: format!("floor ({} permutations)", FLOOR_SEEDS.len()),
        spread: Spread::Worst,
        builds: Vec::new(),
        shapes: Vec::new(),
    };
    for seed in FLOOR_SEEDS {
        let order = permutation(rows, seed);
        let started = Instant::now();
        let tree = exact_tree_in_order(&sample, &order)?;
        let shape = shape(&tree, started);
        eprintln!("floor permutation {seed}: {:.1}s", shape[2]);
        floor.shapes.push(shape);
        floor.builds.push(measure(&reference, &tree));
    }

    let mut groups = Vec::new();
    for block_size in BLOCK_SIZES {
        let mut group = Group {
            label: block_size.to_string(),
            spread: Spread::Range,
            builds: Vec::new(),
            shapes: Vec::new(),
        };
        for seed in SEEDS {
            let options = Options::default()
                .with_block_size(block_size)
                .with_seed(seed);
            let started = Instant::now();
            let tree = build_tree(&sample.ids, &sample.fingerprints, &options)?;
            let shape = shape(&tree, started);
            eprintln!(
                "block size {block_size}, seed {seed}: {} Blocks, {:.1}s",
                tree.blocks.len(),
                shape[2]
            );
            group.shapes.push(shape);
            group.builds.push(measure(&reference, &tree));
        }
        groups.push(group);
    }
    groups.push(floor);

    render_shapes(&groups);
    for (at, metric) in METRICS.iter().enumerate() {
        render(at, metric, &groups);
    }
    Ok(())
}
