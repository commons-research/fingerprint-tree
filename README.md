# fingerprint-tree

Builds a **Fingerprint tree**, a rooted tree over Structures, from the Tanimoto Distances between their count Fingerprints (`Distance = 1 − Σmin / Σmax`). The tree is made by neighbour joining and rooted at the midpoint of its longest leaf-to-leaf path. It expresses fingerprint similarity, not evolutionary descent. Vocabulary is in [GLOSSARY.md](GLOSSARY.md).

## Command line

```sh
fingerprint-tree input.tsv -o edges.tsv [--id-column NAME] [--dropped PATH] [--block-size 2000] [--seed 0] [-j THREADS]
```

The input is a TSV with a header row and one Structure per row: an id column (the first by default) and one non-negative integer count per remaining column. The output is a `child`, `parent`, `branch_length` edge table that iTOL accepts; the root appears only as a parent and internal nodes are named `n<integer>`. Structures with a Zero fingerprint are left out of the tree and listed in the dropped file (header `id`, default `<output stem>.dropped.tsv`).

Inputs of at most `--block-size` (B) distinct Fingerprints are joined exactly; larger ones are partitioned into blocks of at most B that are joined separately and spliced, with `--seed` fixing the partitioning. Peak memory is O(n + T·B²) for n Structures and T threads: the Fingerprints plus one block's Distance matrix per thread.

Blocks and centre levels are built in parallel. `-j/--threads` sets the thread count (default: all cores); for a fixed input and `--seed` the output is byte-identical whatever the thread count. The library runs in the caller's rayon pool: call `build_tree` inside `ThreadPool::install` to choose the thread count.

## Library

```rust
let tree = fingerprint_tree::build_tree(&ids, &fingerprints, &fingerprint_tree::Options::default())?;
// tree.edges: child, parent, branch_length; tree.dropped: ids with a Zero fingerprint
```

## Branch lengths and ε

iTOL rejects zero-length branches, so every `branch_length` in the output is strictly positive. Two kinds of edge would otherwise be 0: the edges that join Twins (identical Fingerprints) to their shared parent, and edges that neighbour joining leaves at or below 0 after its negative lengths are set to 0 (the deficit moves to the sibling edge). Both get length **ε**, half the smallest positive Distance among the distinct input Fingerprints. ε is smaller than any real Distance, so it never reorders real differences, and edges that were already positive are unchanged. The tree is rooted before ε is applied, so ε does not move the root.

With fewer than two distinct Fingerprints there is no Distance to halve; ε is then 1/2, half the largest possible Distance.

## Quality and speed

### Quality: partitioned versus exact neighbour joining

`tests/quality.rs` builds the tree of the committed 5,000-Structure sample (`tests/fixtures/lotus_5k.tsv`) twice, with the default block size B = 2,000 and with B ≥ the number of distinct Fingerprints (exact neighbour joining), and compares them by normalised Robinson–Foulds distance on unrooted bipartitions of the Structures. Twins form polytomies, so the distance is divided by the total number of non-trivial bipartitions of both trees (0 = same topology, 1 = no shared bipartition). The test is ignored because exact neighbour joining on 5,000 Fingerprints takes minutes in release mode and far longer in debug:

```sh
cargo test --release --test quality -- --ignored --nocapture
```

The test asserts an upper bound of 0.60 on the default block size (B = 2,000). The tree fidelity report below breaks that single number down.

### Tree fidelity: partitioned trees versus the Exact tree

Reproduce (release mode; about 3 minutes on 8 threads, because the Exact tree of 5,000 Fingerprints is built once and every Block size and seed is compared against it):

```sh
cargo run --release --example tree_fidelity > fidelity-report.md
```

Settings of the run below: release build, 8 threads, load average 11.08 13.02 12.85 on a shared machine, the committed 5,000-Structure sample, Block sizes 2000, 1000, 500, 250, 100 and 50, seeds 0–4, and 3 permutations of the input order for the floor. Sweep cells are mean (min–max over seeds). Wall time is about 1 s per partitioned build and does not depend on the metrics.

**The floor.** The floor row rebuilds the Exact tree from permuted input orders and compares it with itself; it measures how much a metric moves from tie-breaking among equal Distances alone. Here it is exactly 0 for every metric (RF 0, clade recovery 1, Spearman 1), so tie-breaking does not explain the gap between the partitioned and Exact trees: the gap is partitioning.

| Block size | RF (normalised) | Clade recovery, all sizes | Transfer distance (Leaves) | Spearman | Partition quality (Leaves) |
|---:|---|---|---|---|---|
| 2000 | 0.5438 (0.5371–0.5501) | 0.4562 (0.4499–0.4629) | 11.75 (11.47–12.01) | 0.5435 (0.5031–0.5944) | 761.1 (712.2–793.4) |
| 1000 | 0.6058 (0.6015–0.6080) | 0.3942 (0.3920–0.3985) | 12.28 (12.06–12.49) | 0.5402 (0.5154–0.5700) | 510.7 (450.1–542.2) |
| 500 | 0.6426 (0.6333–0.6566) | 0.3574 (0.3434–0.3667) | 11.84 (11.05–12.61) | 0.5922 (0.5495–0.6584) | 233.2 (205.8–255.2) |
| 250 | 0.6688 (0.6654–0.6742) | 0.3312 (0.3258–0.3346) | 11.30 (10.87–11.56) | 0.6260 (0.5684–0.6997) | 120.3 (112.8–126.8) |
| 100 | 0.7025 (0.7011–0.7052) | 0.2975 (0.2948–0.2989) | 11.35 (10.56–11.90) | 0.6348 (0.5263–0.6872) | 46.2 (44.1–48.8) |
| 50 | 0.7230 (0.7176–0.7299) | 0.2770 (0.2701–0.2824) | 11.06 (10.34–11.77) | 0.6517 (0.5871–0.7620) | 23.7 (22.9–24.3) |
| floor | 0 | 1 | 0 | 1 | 0 |

Clade recovery by clade size, as the share of the Exact tree's non-trivial clades found exactly:

| Block size | 2–9 Leaves | 10–99 | 100–999 | ≥1000 |
|---:|---|---|---|---|
| 2000 | 0.5716 | 0.0776 | 0.0050 | 0 |
| 1000 | 0.5000 | 0.0432 | 0 | 0 |
| 500 | 0.4578 | 0.0212 | 0 | 0 |
| 250 | 0.4249 | 0.0172 | 0 | 0 |
| 100 | 0.3825 | 0.0119 | 0 | 0 |
| 50 | 0.3570 | 0.0080 | 0 | 0 |

The three causes of the gap, separated:

| Block size | Partition quality (Leaves) | Within-Block RF | Within-Block transfer distance | Between-Block clade recovery | Between-Block transfer distance |
|---:|---:|---:|---:|---:|---:|
| 2000 | 761.1 | 0.5141 | 7.24 | 0 | 50.5 |
| 1000 | 510.7 | 0.5652 | 6.44 | 0 | 43.8 |
| 500 | 233.2 | 0.5848 | 4.72 | 0 | 33.5 |
| 250 | 120.3 | 0.5992 | 3.81 | 0 | 27.5 |
| 100 | 46.2 | 0.6055 | 2.40 | 0 | 23.9 |
| 50 | 23.7 | 0.5872 | 1.59 | 0 | 20.8 |

(Within-Block columns are means over Blocks of 4 or more Leaves, weighted by Block size, with both trees restricted to one Block's Leaves. Partition quality is the mean number of Leaves to move for a Block to become a clade of the Exact tree, weighted by Block size. Between-Block columns score only the Exact-tree clades that span more than one Block.)

**What it shows.** These numbers are the baseline for any change to the partitioning; compare a new partitioning against them at the same sample, seeds and Block sizes.

- **Partition quality** is poor and scales with the Block size: at B = 2,000 a Block needs about 760 Leaves moved, about a third of its size, to become an Exact-tree clade; at B = 50 about 24, nearly half. Blocks are not clades of the Exact tree at any size, so the cut is the main source of loss.
- **Between Blocks**, no Exact-tree clade that spans Blocks is recovered at any Block size. Exact recovery is therefore uninformative there; the transfer distance is the number to watch (about 51 Leaves at B = 2,000, falling to about 21 at B = 50).
- **Within Blocks**, the subtrees still differ from the Exact tree: RF is 0.51–0.61 with about 1.6–7.2 Leaves to move per clade. Smaller Blocks lower the transfer distance but not the RF.
- Across Block sizes, RF rises and exact clade recovery falls as B shrinks, while the mean transfer distance over all clades stays near 11–12 Leaves and Spearman correlation of path lengths improves slightly (0.54 to 0.65). Exact recovery is high only for small clades (57% of clades of 2–9 Leaves at B = 2,000) and almost zero from 10 Leaves up.

Whether the biological signal survives is scored separately by the `pathway_purity` example.

### Speed: full LOTUS

```sh
just bench path/to/biosynfoni.tsv [-j N]
```

runs `lotus_preprocess` on Biosynfoni's per-occurrence table (untimed), then times the release CLI with default options on the result, and prints wall time, peak RSS, cores and the load average before and after. Extra arguments go to the CLI.

Measured on the 260413 LOTUS table (709,740 occurrence rows, 151,885 Structures, ~105k distinct non-zero Fingerprints, default B = 2,000, all 8 cores of an Apple-silicon Mac, load average 9.5 before and 31.8 after, other jobs were running): wall **43.8 s** (312 s user), peak RSS **484 MB**, 279,687 edges. An earlier run on the same machine, also while other jobs were running, took 108.9 s with all cores and 375.7 s with `-j 1` (peak RSS 196 MB), so timings vary with load and should be read with the load average.
