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

Reproduce (release mode; a few minutes on 8 threads, mostly the Exact tree of 5,000 Fingerprints and its 3 permuted rebuilds for the floor, which are built once and compared with every Block size and seed):

```sh
cargo run --release --example tree_fidelity > fidelity-report.md
```

Settings of the run below: release build, 8 threads, load average 3.50 3.65 6.46, the committed 5,000-Structure sample, Block sizes 2000, 1000, 500, 250, 100 and 50, seeds 0–4, and 3 permutations of the input order for the floor. Sweep cells are mean (min–max over seeds); floor cells are the mean and the worst of the 3 permutations (the largest value of a distance, the smallest of a similarity or recovery share). The Exact tree took 34.5 s.

**The floor.** The floor row rebuilds the Exact tree from permuted input orders and compares it with itself; it measures how much a metric moves from tie-breaking among equal Distances alone. Here it is exactly 0 for every distance and 1 for every similarity (RF 0, clade recovery 1, Spearman 1), so tie-breaking does not explain the gap between the partitioned and Exact trees: the gap is partitioning.

Blocks are much smaller than B. Build times exclude the metrics; every row of this table is mean (min–max).

#### Blocks and build time

| Block size | Blocks | mean Block size (Leaves) | build time (s) |
|---:|---|---|---|
| 2000 | 4.0000 (4.0000–4.0000) | 1250.0000 (1250.0000–1250.0000) | 1.9568 (1.7154–2.1250) |
| 1000 | 8.2000 (8.0000–9.0000) | 611.1111 (555.5556–625.0000) | 0.5966 (0.4445–0.6951) |
| 500 | 16.6000 (16.0000–18.0000) | 301.8791 (277.7778–312.5000) | 0.1579 (0.1301–0.1859) |
| 250 | 33.2000 (32.0000–35.0000) | 150.7305 (142.8571–156.2500) | 0.0605 (0.0510–0.0765) |
| 100 | 85.2000 (82.0000–91.0000) | 58.7719 (54.9451–60.9756) | 0.1929 (0.0477–0.4979) |
| 50 | 166.2000 (160.0000–175.0000) | 30.1118 (28.5714–31.2500) | 0.0617 (0.0427–0.1037) |
| floor (3 permutations) | 1.0000 (1.0000–1.0000) | 5000.0000 (5000.0000–5000.0000) | 34.5892 (33.2893–36.2497) |

#### Normalised RF distance to the Exact tree

| Block size | RF |
|---:|---|
| 2000 | 0.5438 (0.5371–0.5501) |
| 1000 | 0.6058 (0.6015–0.6080) |
| 500 | 0.6426 (0.6333–0.6566) |
| 250 | 0.6688 (0.6654–0.6742) |
| 100 | 0.7025 (0.7011–0.7052) |
| 50 | 0.7230 (0.7176–0.7299) |
| floor (3 permutations) | 0.0000 (worst 0.0000) |

#### Clade recovery: share of the Exact tree's non-trivial clades found exactly, by clade size (Leaves)

| Block size | 2-9 | 10-99 | 100-999 | >=1000 | all |
|---:|---|---|---|---|---|
| 2000 | 0.5716 (0.5649–0.5785) | 0.0776 (0.0713–0.0849) | 0.0050 (0.0000–0.0063) | 0.0000 (0.0000–0.0000) | 0.4562 (0.4499–0.4629) |
| 1000 | 0.5000 (0.4957–0.5085) | 0.0432 (0.0314–0.0514) | 0.0000 (0.0000–0.0000) | 0.0000 (0.0000–0.0000) | 0.3942 (0.3920–0.3985) |
| 500 | 0.4578 (0.4408–0.4689) | 0.0212 (0.0168–0.0273) | 0.0000 (0.0000–0.0000) | 0.0000 (0.0000–0.0000) | 0.3574 (0.3434–0.3667) |
| 250 | 0.4249 (0.4189–0.4294) | 0.0172 (0.0126–0.0220) | 0.0000 (0.0000–0.0000) | 0.0000 (0.0000–0.0000) | 0.3312 (0.3258–0.3346) |
| 100 | 0.3825 (0.3789–0.3849) | 0.0119 (0.0094–0.0147) | 0.0000 (0.0000–0.0000) | 0.0000 (0.0000–0.0000) | 0.2975 (0.2948–0.2989) |
| 50 | 0.3570 (0.3492–0.3627) | 0.0080 (0.0031–0.0157) | 0.0000 (0.0000–0.0000) | 0.0000 (0.0000–0.0000) | 0.2770 (0.2701–0.2824) |
| floor (3 permutations) | 1.0000 (worst 1.0000) | 1.0000 (worst 1.0000) | 1.0000 (worst 1.0000) | 1.0000 (worst 1.0000) | 1.0000 (worst 1.0000) |

#### Transfer distance: Leaves to move to recover an Exact-tree clade, mean over clades

| Block size | mean |
|---:|---|
| 2000 | 11.7521 (11.4694–12.0112) |
| 1000 | 12.2807 (12.0647–12.4937) |
| 500 | 11.8358 (11.0538–12.6132) |
| 250 | 11.3006 (10.8695–11.5642) |
| 100 | 11.3462 (10.5561–11.8960) |
| 50 | 11.0623 (10.3442–11.7658) |
| floor (3 permutations) | 0.0000 (worst 0.0000) |

#### Spearman correlation of leaf-to-leaf path lengths with the Exact tree

| Block size | Spearman |
|---:|---|
| 2000 | 0.5435 (0.5031–0.5944) |
| 1000 | 0.5402 (0.5154–0.5700) |
| 500 | 0.5922 (0.5495–0.6584) |
| 250 | 0.6260 (0.5684–0.6997) |
| 100 | 0.6348 (0.5263–0.6872) |
| 50 | 0.6517 (0.5871–0.7620) |
| floor (3 permutations) | 1.0000 (worst 1.0000) |

#### Partition quality: Leaves to move for a Block to become an Exact-tree clade, mean over Blocks weighted by Block size

| Block size | mean |
|---:|---|
| 2000 | 761.1186 (712.2296–793.4166) |
| 1000 | 510.7349 (450.0766–542.1930) |
| 500 | 233.2120 (205.8462–255.2488) |
| 250 | 120.3385 (112.8300–126.8372) |
| 100 | 46.1962 (44.1078–48.7850) |
| 50 | 23.7431 (22.8986–24.2756) |
| floor (3 permutations) | 0.0000 (worst 0.0000) |

#### Within-Block fidelity: both trees restricted to one Block's Leaves, mean over Blocks of 4 or more Leaves weighted by Block size

| Block size | RF | transfer distance |
|---:|---|---|
| 2000 | 0.5141 (0.5092–0.5202) | 7.2392 (7.1939–7.2718) |
| 1000 | 0.5652 (0.5619–0.5700) | 6.4363 (6.0218–6.6728) |
| 500 | 0.5848 (0.5766–0.6023) | 4.7214 (4.4949–4.9358) |
| 250 | 0.5992 (0.5978–0.6012) | 3.8075 (3.6611–3.9560) |
| 100 | 0.6055 (0.5988–0.6079) | 2.4012 (2.3161–2.4721) |
| 50 | 0.5872 (0.5830–0.5899) | 1.5887 (1.5591–1.6010) |
| floor (3 permutations) | 0.0000 (worst 0.0000) | 0.0000 (worst 0.0000) |

#### Between-Block fidelity: the Exact-tree clades that span more than one Block (n/a without such clades)

| Block size | clade recovery | transfer distance |
|---:|---|---|
| 2000 | 0.0000 (0.0000–0.0000) | 50.5062 (47.6368–52.8396) |
| 1000 | 0.0000 (0.0000–0.0000) | 43.7636 (40.6247–45.4586) |
| 500 | 0.0000 (0.0000–0.0000) | 33.4964 (31.4026–37.0502) |
| 250 | 0.0000 (0.0000–0.0000) | 27.5091 (26.6742–28.6259) |
| 100 | 0.0000 (0.0000–0.0000) | 23.9025 (22.4943–24.7341) |
| 50 | 0.0000 (0.0000–0.0000) | 20.8431 (19.7014–22.0731) |
| floor (3 permutations) | n/a | n/a |

(Within-Block columns are means over Blocks of 4 or more Leaves, weighted by Block size, with both trees restricted to one Block's Leaves. Partition quality is the mean number of Leaves to move for a Block to become a clade of the Exact tree, weighted by Block size. Between-Block columns score only the Exact-tree clades that span more than one Block.)

**What it shows.** These numbers are the baseline for any change to the partitioning; compare a new partitioning against them at the same sample, seeds and Block sizes.

- **Partition quality** is poor and scales with the Block size: at B = 2,000 (Blocks of about 1,250 Leaves) a Block needs about 760 Leaves moved, over half its size, to become an Exact-tree clade; at B = 50 (Blocks of about 30 Leaves) about 24, most of the Block. Blocks are not clades of the Exact tree at any size, so the cut is the main source of loss.
- **Between Blocks**, no Exact-tree clade that spans Blocks is recovered at any Block size. Exact recovery is therefore uninformative there; the transfer distance is the number to watch (about 51 Leaves at B = 2,000, falling to about 21 at B = 50).
- **Within Blocks**, the subtrees still differ from the Exact tree: RF is 0.51–0.61 with about 1.6–7.2 Leaves to move per clade. Smaller Blocks lower the transfer distance but not the RF.
- Across Block sizes, RF rises and exact clade recovery falls as B shrinks, while the mean transfer distance over all clades stays near 11–12 Leaves and Spearman correlation of path lengths improves slightly (0.54 to 0.65). Exact recovery is high only for small clades (57% of clades of 2-9 Leaves at B = 2,000) and almost zero from 10 Leaves up.

Whether the biological signal survives is scored separately by the `pathway_purity` example.

### Speed: full LOTUS

```sh
just bench path/to/biosynfoni.tsv [-j N]
```

runs `lotus_preprocess` on Biosynfoni's per-occurrence table (untimed), then times the release CLI with default options on the result, and prints wall time, peak RSS, cores and the load average before and after. Extra arguments go to the CLI.

Measured on the 260413 LOTUS table (709,740 occurrence rows, 151,885 Structures, ~105k distinct non-zero Fingerprints, default B = 2,000, all 8 cores of an Apple-silicon Mac, load average 9.5 before and 31.8 after, other jobs were running): wall **43.8 s** (312 s user), peak RSS **484 MB**, 279,687 edges. An earlier run on the same machine, also while other jobs were running, took 108.9 s with all cores and 375.7 s with `-j 1` (peak RSS 196 MB), so timings vary with load and should be read with the load average.
