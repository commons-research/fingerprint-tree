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

Measured (seed 0, release, 8 cores, load average ≈ 10 on the shared machine): normalised RF **0.5411**, wall 36 s for both builds, peak RSS 252 MB. The test asserts an upper bound of 0.60. About half of the non-trivial bipartitions differ between the partitioned and the exact tree on this sample; RF counts every differing split equally, however small the clade. How much biological signal survives is scored by the `pathway_purity` example.

### Speed: full LOTUS

```sh
just bench path/to/biosynfoni.tsv [-j N]
```

runs `lotus_preprocess` on Biosynfoni's per-occurrence table (untimed), then times the release CLI with default options on the result, and prints wall time, peak RSS, cores and the load average before and after. Extra arguments go to the CLI.

Measured on the 260413 LOTUS table (709,740 occurrence rows, 151,885 Structures, ~105k distinct non-zero Fingerprints, default B = 2,000, all 8 cores of an Apple-silicon Mac, load average 9.5 before and 31.8 after, other jobs were running): wall **43.8 s** (312 s user), peak RSS **484 MB**, 279,687 edges. An earlier run on the same machine, also while other jobs were running, took 108.9 s with all cores and 375.7 s with `-j 1` (peak RSS 196 MB), so timings vary with load and should be read with the load average.
