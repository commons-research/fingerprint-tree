//! Report how pure the clades of a Fingerprint tree are in NPClassifier pathway.
//!
//! Usage: `cargo run --release --example pathway_purity -- <edges.tsv> <metadata.csv> [--seed N]`
//!
//! Inputs: the `child`/`parent`/`branch_length` edge table written by the `fingerprint-tree`
//! CLI, and the LOTUS metadata CSV (one row per structure-organism occurrence) with the columns
//! `structure_inchikey` and `structure_taxonomy_npclassifier_01pathway`. Leaf names in the edge
//! table are 2D blocks (the InChIKey's first 14 characters, as written by `lotus_preprocess`);
//! a leaf is any node that never appears as a parent, every other node is a clade.
//!
//! # Pathway of a Structure
//!
//! Every occurrence row whose InChIKey starts with the Structure's 2D block contributes its
//! pathway cell. Empty cells are ignored. A non-empty cell may hold several pathways separated
//! by ` $ `. The Structure's pathway set is the union of all pathways seen in all its rows, so:
//!
//! * a multi-pathway Structure (e.g. `Alkaloids $ Terpenoids`) belongs to each of its pathways;
//! * rows of one block that disagree (stereoisomers or tautomers classified differently) are
//!   merged by the same union, not resolved by vote.
//!
//! A Structure with no non-empty cell, or absent from the metadata, is *unannotated*. It is
//! excluded from every purity computation (it neither counts for nor against any pathway) and is
//! counted separately in the report. It is never treated as a pathway.
//!
//! # Metric
//!
//! For a clade with `m` annotated leaves, `purity = max_p n_p / m`, where `n_p` is the number of
//! the clade's annotated leaves whose pathway set contains `p`. With single-pathway leaves this
//! is the majority-pathway fraction; a multi-pathway leaf counts toward each of its pathways, so
//! purity can be inflated slightly relative to a single-label scheme (the baseline below is
//! computed with the same rule, so the comparison stays fair). A purity of 1 means one pathway
//! covers every annotated leaf of the clade. Clades with fewer than two annotated leaves are not
//! scored (purity is trivially 1) and are counted as skipped.
//!
//! Clades are binned by their annotated-leaf count `m` (2-9, 10-99, 100-999, >=1000). Nested
//! clades are all scored, so the root and each of its descendants contribute one value apiece.
//! Per band the report gives the number of clades, mean and median purity, and the share of
//! clades with purity 1.
//!
//! # Baseline
//!
//! Purity rises as clades get smaller, whatever the tree. To make the number interpretable the
//! report adds, per band, the expected purity of a random clade of the same size: for each
//! scored clade, `m` annotated leaves are drawn uniformly without replacement from all annotated
//! leaves of the tree, the same purity is computed, and the draws are averaged (the band baseline
//! is the mean over its clades). Draws are seeded (`--seed`, default 0), so the report is
//! reproducible. A tree that carries no pathway signal scores about the baseline; a useful tree
//! scores clearly above it. The overall majority fraction (the largest pathway's share of all
//! annotated leaves, the purity of the root) is printed as the floor for large clades.

use std::collections::HashMap;

use anyhow::{Context, Result, bail};

const KEY_COLUMN: &str = "structure_inchikey";
const PATHWAY_COLUMN: &str = "structure_taxonomy_npclassifier_01pathway";
const PATHWAY_SEPARATOR: &str = " $ ";
/// (label, min annotated leaves, max annotated leaves), both inclusive.
const BANDS: [(&str, u32, u32); 4] = [
    ("2-9", 2, 9),
    ("10-99", 10, 99),
    ("100-999", 100, 999),
    (">=1000", 1000, u32::MAX),
];
/// Random draws per clade size are `BASELINE_BUDGET / m`, clamped to `1..=MAX_DRAWS`.
const BASELINE_BUDGET: usize = 200_000;
const MAX_DRAWS: usize = 20;

/// The tree as parent/child lists over interned node names.
struct Tree {
    names: Vec<String>,
    children: Vec<Vec<usize>>,
    root: usize,
}

fn read_tree(path: &str) -> Result<Tree> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .with_context(|| format!("opening {path}"))?;
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut names: Vec<String> = Vec::new();
    let mut children: Vec<Vec<usize>> = Vec::new();
    let mut has_parent: Vec<bool> = Vec::new();
    let mut intern = |name: &str| -> usize {
        *index.entry(name.to_owned()).or_insert_with(|| {
            names.push(name.to_owned());
            children.push(Vec::new());
            has_parent.push(false);
            names.len() - 1
        })
    };
    let mut edges = Vec::new();
    for record in reader.records() {
        let record = record.with_context(|| format!("reading {path}"))?;
        let (Some(child), Some(parent)) = (record.get(0), record.get(1)) else {
            bail!("{path}: edge row with fewer than two columns");
        };
        edges.push((intern(child), intern(parent)));
    }
    for (child, parent) in edges {
        if has_parent[child] {
            bail!("{path}: node {} has two parents", names[child]);
        }
        has_parent[child] = true;
        children[parent].push(child);
    }
    let mut roots = (0..names.len()).filter(|&n| !has_parent[n]);
    let (Some(root), None) = (roots.next(), roots.next()) else {
        bail!("{path}: expected exactly one root (a node that is never a child)");
    };
    Ok(Tree {
        names,
        children,
        root,
    })
}

/// A Structure's pathways gathered from its occurrence rows.
#[derive(Default)]
struct Annotation {
    /// Bit `i` set when pathway `i` of the registry occurs in any row.
    mask: u64,
    /// Distinct non-empty pathway cells seen, to count blocks whose rows disagree.
    cells: Vec<String>,
}

struct Metadata {
    pathways: Vec<String>,
    /// Keyed by 2D block; only blocks that are leaves of the tree are kept.
    blocks: HashMap<String, Annotation>,
}

fn read_metadata(path: &str, leaf_names: &HashMap<&str, usize>) -> Result<Metadata> {
    let mut reader = csv::Reader::from_path(path).with_context(|| format!("opening {path}"))?;
    let headers = reader.headers()?.clone();
    let column = |name: &str| {
        headers
            .iter()
            .position(|h| h == name)
            .with_context(|| format!("{path}: no `{name}` column"))
    };
    let (key_col, path_col) = (column(KEY_COLUMN)?, column(PATHWAY_COLUMN)?);
    let mut pathways: Vec<String> = Vec::new();
    let mut blocks: HashMap<String, Annotation> = HashMap::new();
    for record in reader.records() {
        let record = record.with_context(|| format!("reading {path}"))?;
        let key = record.get(key_col).unwrap_or_default();
        let block = key.split('-').next().unwrap_or_default();
        if !leaf_names.contains_key(block) {
            continue;
        }
        let entry = blocks.entry(block.to_owned()).or_default();
        let cell = record.get(path_col).unwrap_or_default().trim();
        if cell.is_empty() {
            continue;
        }
        if !entry.cells.iter().any(|c| c == cell) {
            entry.cells.push(cell.to_owned());
        }
        for pathway in cell.split(PATHWAY_SEPARATOR).map(str::trim) {
            let bit = match pathways.iter().position(|p| p == pathway) {
                Some(bit) => bit,
                None => {
                    if pathways.len() == 64 {
                        bail!("{path}: more than 64 distinct pathways");
                    }
                    pathways.push(pathway.to_owned());
                    pathways.len() - 1
                }
            };
            entry.mask |= 1 << bit;
        }
    }
    Ok(Metadata { pathways, blocks })
}

fn frac(numerator: u32, denominator: u32) -> f64 {
    f64::from(numerator) / f64::from(denominator)
}

/// Add one leaf's pathway set to per-pathway counts.
fn add_mask(counts: &mut [u32], mut mask: u64) {
    while mask != 0 {
        counts[mask.trailing_zeros() as usize] += 1; // u32 -> usize, lossless on supported targets
        mask &= mask - 1;
    }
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

    /// Uniform-enough integer in `0..n` (modulo bias is below 2^-40 for any leaf count).
    fn below(&mut self, n: usize) -> usize {
        let n = u64::try_from(n).expect("usize fits u64");
        usize::try_from(self.next() % n).expect("value below a usize fits usize")
    }
}

/// Expected purity of `m` annotated leaves drawn at random, memoised per size.
struct Baseline {
    leaves: Vec<u64>,
    n_pathways: usize,
    rng: Rng,
    memo: HashMap<u32, f64>,
}

impl Baseline {
    fn expected(&mut self, m: u32) -> Result<f64> {
        if let Some(&value) = self.memo.get(&m) {
            return Ok(value);
        }
        let size = usize::try_from(m)?;
        let draws = (BASELINE_BUDGET / size).clamp(1, MAX_DRAWS);
        let mut total = 0.0;
        let mut counts = vec![0u32; self.n_pathways];
        for _ in 0..draws {
            counts.fill(0);
            // Partial Fisher-Yates: after step i, leaves[i] is a uniform draw without replacement.
            for i in 0..size {
                let j = i + self.rng.below(self.leaves.len() - i);
                self.leaves.swap(i, j);
                add_mask(&mut counts, self.leaves[i]);
            }
            total += frac(counts.iter().copied().max().unwrap_or(0), m);
        }
        let value = total / f64::from(u32::try_from(draws)?);
        self.memo.insert(m, value);
        Ok(value)
    }
}

fn median(sorted: &[f64]) -> f64 {
    let mid = sorted.len() / 2;
    if sorted.len() % 2 == 1 {
        sorted[mid]
    } else {
        (sorted[mid - 1] + sorted[mid]) / 2.0
    }
}

fn parse_args() -> Result<(String, String, u64)> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [edges, metadata] => Ok((edges.clone(), metadata.clone(), 0)),
        [edges, metadata, flag, seed] if flag == "--seed" => Ok((
            edges.clone(),
            metadata.clone(),
            seed.parse().context("--seed")?,
        )),
        _ => bail!("usage: pathway_purity <edges.tsv> <metadata.csv> [--seed N]"),
    }
}

fn main() -> Result<()> {
    let (edges_path, metadata_path, seed) = parse_args()?;
    let tree = read_tree(&edges_path)?;
    let leaf_names: HashMap<&str, usize> = (0..tree.names.len())
        .filter(|&n| tree.children[n].is_empty())
        .map(|n| (tree.names[n].as_str(), n))
        .collect();
    let metadata = read_metadata(&metadata_path, &leaf_names)?;
    let n_pathways = metadata.pathways.len().max(1);

    // Leaf annotation and the report's exclusion counts.
    let mut leaf_mask: Vec<u64> = vec![0; tree.names.len()];
    let (mut missing, mut no_pathway, mut multi, mut inconsistent) =
        (0usize, 0usize, 0usize, 0usize);
    for (&name, &node) in &leaf_names {
        match metadata.blocks.get(name) {
            None => missing += 1,
            Some(a) if a.mask == 0 => no_pathway += 1,
            Some(a) => {
                leaf_mask[node] = a.mask;
                multi += usize::from(a.mask.count_ones() > 1);
                inconsistent += usize::from(a.cells.len() > 1);
            }
        }
    }
    let annotated = leaf_names.len() - missing - no_pathway;
    if annotated == 0 {
        bail!("no leaf has a pathway; nothing to score");
    }

    // Bottom-up per-pathway counts: reverse preorder visits children before parents.
    let mut preorder = Vec::with_capacity(tree.names.len());
    let mut stack = vec![tree.root];
    while let Some(node) = stack.pop() {
        preorder.push(node);
        stack.extend(&tree.children[node]);
    }
    let mut parent = vec![usize::MAX; tree.names.len()];
    for &node in &preorder {
        for &child in &tree.children[node] {
            parent[child] = node;
        }
    }
    let mut counts = vec![0u32; tree.names.len() * n_pathways];
    let mut n_annotated = vec![0u32; tree.names.len()];
    let mut scored: Vec<(u32, f64)> = Vec::new();
    let mut skipped = 0usize;
    for &node in preorder.iter().rev() {
        let at = node * n_pathways;
        if tree.children[node].is_empty() {
            if leaf_mask[node] != 0 {
                n_annotated[node] = 1;
                add_mask(&mut counts[at..at + n_pathways], leaf_mask[node]);
            }
        } else if n_annotated[node] >= 2 {
            let best = counts[at..at + n_pathways]
                .iter()
                .copied()
                .max()
                .unwrap_or(0);
            scored.push((n_annotated[node], frac(best, n_annotated[node])));
        } else {
            skipped += 1;
        }
        if node != tree.root {
            let p = parent[node];
            n_annotated[p] += n_annotated[node];
            for k in 0..n_pathways {
                counts[p * n_pathways + k] += counts[at + k];
            }
        }
    }

    // Report.
    println!("tree: {edges_path}");
    println!("metadata: {metadata_path}");
    println!("leaves (structures): {}", leaf_names.len());
    println!("  annotated: {annotated}");
    println!("    with several pathways: {multi}");
    println!("    with rows disagreeing on pathway (merged by union): {inconsistent}");
    println!("  excluded, absent from metadata: {missing}");
    println!("  excluded, no pathway in metadata: {no_pathway}");
    println!(
        "clades (internal nodes): {}",
        tree.names.len() - leaf_names.len()
    );
    println!("  skipped, fewer than 2 annotated leaves: {skipped}");
    println!("  scored: {}", scored.len());
    println!();
    let root_at = tree.root * n_pathways;
    println!("annotated leaves per pathway (a leaf counts in each of its pathways):");
    let mut per_pathway: Vec<(u32, &str)> = (0..metadata.pathways.len())
        .map(|k| (counts[root_at + k], metadata.pathways[k].as_str()))
        .collect();
    per_pathway.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(b.1)));
    for (n, name) in &per_pathway {
        println!("  {n:>8}  {name}");
    }
    let overall = frac(per_pathway[0].0, n_annotated[tree.root]);
    println!(
        "overall majority fraction (`{}`): {overall:.3}",
        per_pathway[0].1
    );
    println!();

    let mut baseline = Baseline {
        leaves: leaf_mask.iter().copied().filter(|&m| m != 0).collect(),
        n_pathways,
        rng: Rng(seed),
        memo: HashMap::new(),
    };
    println!(
        "{:<9} {:>8} {:>8} {:>8} {:>9} {:>9}",
        "band", "clades", "mean", "median", "share=1", "baseline"
    );
    for (label, low, high) in BANDS {
        let mut band: Vec<(u32, f64)> = scored
            .iter()
            .copied()
            .filter(|&(m, _)| (low..=high).contains(&m))
            .collect();
        if band.is_empty() {
            println!("{label:<9} {:>8}", 0);
            continue;
        }
        let n = u32::try_from(band.len())?;
        let mean = band.iter().map(|&(_, p)| p).sum::<f64>() / f64::from(n);
        let pure = band.iter().filter(|&&(_, p)| p == 1.0).count();
        let mut expected = 0.0;
        for &(m, _) in &band {
            expected += baseline.expected(m)?;
        }
        band.sort_by(|a, b| a.1.total_cmp(&b.1));
        let purities: Vec<f64> = band.iter().map(|&(_, p)| p).collect();
        println!(
            "{label:<9} {:>8} {mean:>8.3} {:>8.3} {:>9.3} {:>9.3}",
            band.len(),
            median(&purities),
            frac(u32::try_from(pure)?, n),
            expected / f64::from(n),
        );
    }
    Ok(())
}
