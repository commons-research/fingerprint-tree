# Partitioned neighbour joining on Tanimoto distances

A Fingerprint tree must be built for 1e5 to 1e6 structures in sub-quadratic memory, so we build it with partitioned neighbour joining: structures are split recursively into blocks of at most B fingerprints, exact NJ runs inside each block and on the block centres, and the block trees are spliced into the centre tree. Fingerprints are counts of substructures, not homologous characters evolving along a tree, so the result is a similarity hierarchy, not a phylogeny.

## Considered Options

- **Maximum parsimony, maximum likelihood, Bayesian inference**: need a character-evolution model that fingerprint counts do not have, and none builds a tree of 1e5 taxa in reasonable time.
- **Exact neighbour joining**: O(n²) memory (about 22 GB at 1e5 distinct fingerprints, 2 TB at 1e6) and O(n³) time.
- **Single linkage from a minimum spanning tree**: exact and cheap, but chains on chemical data into unreadable caterpillar trees.
- **FastTree-style approximate NJ**: its profile arithmetic assumes sequence alignments; adapting it to count Tanimoto is research.
- **Sparse average linkage on a k-nearest-neighbour graph**: needs an approximate neighbour index and careful graph merging; more moving parts than v1 warrants.

## Consequences

Joins between blocks are approximate. Each block is joined exactly on its own fingerprints, but NJ's choices depend on every fingerprint in the matrix, so even a block's internal topology can differ from exact NJ on all fingerprints. With B at least the number of distinct fingerprints, the result equals exact NJ.
