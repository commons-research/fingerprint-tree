# fingerprint-tree

Builds a **Fingerprint tree**, a rooted tree over Structures, from the Tanimoto Distances between their count Fingerprints (`Distance = 1 − Σmin / Σmax`). The tree is made by neighbour joining and rooted at the midpoint of its longest leaf-to-leaf path. It expresses fingerprint similarity, not evolutionary descent. Vocabulary is in [GLOSSARY.md](GLOSSARY.md).

## Command line

```sh
fingerprint-tree input.tsv -o edges.tsv [--id-column NAME] [--dropped PATH] [-j THREADS]
```

The input is a TSV with a header row and one Structure per row: an id column (the first by default) and one non-negative integer count per remaining column. The output is a `child`, `parent`, `branch_length` edge table that iTOL accepts; the root appears only as a parent and internal nodes are named `n<integer>`. Structures with a Zero fingerprint are left out of the tree and listed in the dropped file (header `id`, default `<output stem>.dropped.tsv`).

Blocks and centre levels are built in parallel. `-j/--threads` sets the thread count (default: all cores); for a fixed input and `--seed` the output is byte-identical whatever the thread count. The library runs in the caller's rayon pool: call `build_tree` inside `ThreadPool::install` to choose the thread count.

## Library

```rust
let tree = fingerprint_tree::build_tree(&ids, &fingerprints, &fingerprint_tree::Options::default())?;
// tree.edges: child, parent, branch_length; tree.dropped: ids with a Zero fingerprint
```

## Branch lengths and ε

iTOL rejects zero-length branches, so every `branch_length` in the output is strictly positive. Two kinds of edge would otherwise be 0: the edges that join Twins (identical Fingerprints) to their shared parent, and edges that neighbour joining leaves at or below 0 after its negative lengths are set to 0 (the deficit moves to the sibling edge). Both get length **ε**, half the smallest positive Distance among the distinct input Fingerprints. ε is smaller than any real Distance, so it never reorders real differences, and edges that were already positive are unchanged. The tree is rooted before ε is applied, so ε does not move the root.

With fewer than two distinct Fingerprints there is no Distance to halve; ε is then 1/2, half the largest possible Distance.
