# Fingerprint tree

A tree over structures, built from the distances between their count fingerprints. Its branches express fingerprint similarity, not evolutionary descent.

## Language

**Fingerprint**:
A vector of non-negative counts describing one structure; every fingerprint in one tree has the same length.
_Avoid_: vector, profile

**Structure**:
One molecule, identified by its 2D connectivity; stereoisomers are the same structure.
_Avoid_: compound, molecule (when the identity matters)

**Leaf**:
One **Structure** in a **Fingerprint tree**.
_Avoid_: tip, OTU, taxon

**Twins**:
**Leaves** whose **Fingerprints** are identical; they share one parent and sit at distance zero from it.
_Avoid_: duplicates

**Zero fingerprint**:
A **Fingerprint** whose counts are all zero; its distance to anything is undefined, so its **Structure** is left out of the tree and reported.

**Distance**:
One minus the count Tanimoto similarity of two **Fingerprints**.
_Avoid_: dissimilarity, Soergel (in user-facing text)

**Fingerprint tree**:
A rooted tree whose **Leaves** are **Structures**, built by a distance-based method from **Distances**.
_Avoid_: phylogeny, phylogenetic tree, dendrogram

**Block**:
A group of at most B distinct **Fingerprints** that is joined on its own by exact neighbour joining. An input of at most B distinct **Fingerprints** is one Block.
_Avoid_: chunk, bucket

**Exact tree**:
The **Fingerprint tree** built by one neighbour joining over all distinct **Fingerprints**, so one **Block**; the reference that **Tree fidelity** is measured against.

**Partition quality**:
How well the **Blocks** follow the clades of the **Exact tree**; a property of the grouping alone.

**Tree fidelity**:
How close a **Fingerprint tree** built from **Blocks** is to the **Exact tree**.
_Avoid_: accuracy (unqualified)
