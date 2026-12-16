//! Partitioning of Fingerprints into blocks by recursive Tanimoto k-means.
//!
//! A set of more than `block_size` Fingerprints is split into `min(⌈n / B⌉, 64)` clusters by
//! k-means with k-means++ seeding; each cluster is split again until it holds at most `B`
//! Fingerprints. Cluster centres are mean count vectors. All randomness comes from the seed, and
//! each cluster derives its own seed from its parent's, so clusters are independent units whose
//! results come back in a fixed order.

use rayon::prelude::*;

use crate::distance::distance;

/// Largest number of clusters one split makes.
const MAX_FAN_OUT: usize = 64;
/// Lloyd iterations after seeding, at most.
const MAX_ITERATIONS: usize = 20;

/// A cluster of Fingerprints and its centre, their mean count vector.
pub(crate) struct Cluster {
    pub centre: Vec<f64>,
    pub content: Content,
}

pub(crate) enum Content {
    /// At most `block_size` Fingerprints, by index in ascending order.
    Block(Vec<usize>),
    /// Sub-clusters in a fixed order.
    Split(Vec<Cluster>),
}

impl Cluster {
    /// The members of every block below this cluster, in the fixed cluster order.
    pub(crate) fn blocks(&self) -> Vec<&[usize]> {
        let mut blocks = Vec::new();
        self.collect_blocks(&mut blocks);
        blocks
    }

    fn collect_blocks<'a>(&'a self, blocks: &mut Vec<&'a [usize]>) {
        match &self.content {
            Content::Block(members) => blocks.push(members),
            Content::Split(children) => {
                for child in children {
                    child.collect_blocks(blocks);
                }
            }
        }
    }
}

/// Partitions `fingerprints`, which must be non-empty and of equal length, into blocks of at most
/// `block_size` (at least 1).
pub(crate) fn partition<F: AsRef<[u32]> + Sync>(
    fingerprints: &[F],
    block_size: usize,
    seed: u64,
) -> Cluster {
    split(
        fingerprints,
        (0..fingerprints.len()).collect(),
        block_size,
        seed,
    )
}

fn split<F: AsRef<[u32]> + Sync>(
    fingerprints: &[F],
    members: Vec<usize>,
    block_size: usize,
    seed: u64,
) -> Cluster {
    let centre = mean(fingerprints, &members);
    if members.len() <= block_size {
        return Cluster {
            centre,
            content: Content::Block(members),
        };
    }
    let k = members.len().div_ceil(block_size).min(MAX_FAN_OUT);
    let mut groups = k_means(fingerprints, &members, k, seed);
    if groups.len() < 2 {
        // No spread to separate on (identical Fingerprints): cut by index instead.
        groups = members
            .chunks(members.len().div_ceil(k))
            .map(<[usize]>::to_vec)
            .collect();
    }
    // Clusters are independent and `collect` keeps their order, so the result does not depend on
    // how they are scheduled.
    let children = groups
        .into_par_iter()
        .enumerate()
        .map(|(i, group)| split(fingerprints, group, block_size, child_seed(seed, i)))
        .collect();
    Cluster {
        centre,
        content: Content::Split(children),
    }
}

/// Smallest number of Fingerprints worth a task of their own when summing counts.
const SUM_GRAIN: usize = 1024;

/// Mean count vector of `members`, which must not be empty.
fn mean<F: AsRef<[u32]> + Sync>(fingerprints: &[F], members: &[usize]) -> Vec<f64> {
    let (sums, _) = group_sums(fingerprints, members, 1, |_| 0);
    let size = members.len() as f64;
    sums.into_iter().map(|s| s as f64 / size).collect()
}

/// Count sums and sizes of `groups` groups of `members`, which must not be empty: the member at
/// position `i` belongs to group `group_of(i)`. The sums of group `g` are
/// `sums[g * width..(g + 1) * width]`. Integer sums are exact, so they do not depend on how the
/// work is divided.
fn group_sums<F, G>(
    fingerprints: &[F],
    members: &[usize],
    groups: usize,
    group_of: G,
) -> (Vec<u64>, Vec<u64>)
where
    F: AsRef<[u32]> + Sync,
    G: Fn(usize) -> usize + Sync,
{
    let width = fingerprints[members[0]].as_ref().len();
    let zeroed = || (vec![0u64; groups * width], vec![0u64; groups]);
    (0..members.len())
        .into_par_iter()
        .with_min_len(SUM_GRAIN)
        .fold(zeroed, |(mut sums, mut sizes), i| {
            let g = group_of(i);
            sizes[g] += 1;
            let counts = fingerprints[members[i]].as_ref();
            for (sum, &count) in sums[g * width..(g + 1) * width].iter_mut().zip(counts) {
                *sum += u64::from(count);
            }
            (sums, sizes)
        })
        .reduce(zeroed, |(mut sums, mut sizes), (part_sums, part_sizes)| {
            for (t, p) in sums.iter_mut().zip(part_sums) {
                *t += p;
            }
            for (t, p) in sizes.iter_mut().zip(part_sizes) {
                *t += p;
            }
            (sums, sizes)
        })
}

fn child_seed(seed: u64, index: usize) -> u64 {
    SplitMix64(seed ^ (index as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)).next()
}

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// k-means over `members` with k-means++ seeding. Returns the non-empty groups, each in ascending
/// member order, ordered by cluster index.
fn k_means<F: AsRef<[u32]> + Sync>(
    fingerprints: &[F],
    members: &[usize],
    k: usize,
    seed: u64,
) -> Vec<Vec<usize>> {
    let point = |i: usize| fingerprints[members[i]].as_ref();
    let mut rng = SplitMix64(seed);

    // k-means++: each next centre is drawn with probability proportional to the squared Distance
    // to the nearest centre so far.
    let first = (rng.unit() * members.len() as f64) as usize;
    let mut centres: Vec<Vec<f64>> = vec![point(first).iter().map(|&c| f64::from(c)).collect()];
    let mut nearest: Vec<f64> = (0..members.len())
        .into_par_iter()
        .map(|i| distance(point(i), &centres[0]).powi(2))
        .collect();
    while centres.len() < k {
        let total: f64 = nearest.iter().sum();
        let chosen = if total > 0.0 {
            let target = rng.unit() * total;
            let mut cumulative = 0.0;
            let mut chosen = None;
            for (i, &w) in nearest.iter().enumerate() {
                cumulative += w;
                if w > 0.0 {
                    chosen = Some(i);
                    if cumulative > target {
                        break;
                    }
                }
            }
            chosen.expect("a positive total has a positive weight")
        } else {
            (rng.unit() * members.len() as f64) as usize
        };
        let centre: Vec<f64> = point(chosen).iter().map(|&c| f64::from(c)).collect();
        nearest
            .par_iter_mut()
            .enumerate()
            .for_each(|(i, w)| *w = w.min(distance(point(i), &centre).powi(2)));
        centres.push(centre);
    }

    // Empty until the first pass assigns every member.
    let mut assignment: Vec<usize> = Vec::new();
    for _ in 0..MAX_ITERATIONS {
        let next: Vec<usize> = (0..members.len())
            .into_par_iter()
            .map(|i| {
                let mut best = (f64::INFINITY, 0);
                for (c, centre) in centres.iter().enumerate() {
                    let d = distance(point(i), centre);
                    if d < best.0 {
                        best = (d, c);
                    }
                }
                best.1
            })
            .collect();
        if next == assignment {
            break;
        }
        assignment = next;
        let width = centres[0].len();
        let (sums, sizes) = group_sums(fingerprints, members, k, |i| assignment[i]);
        for (c, (centre, &size)) in centres.iter_mut().zip(&sizes).enumerate() {
            if size > 0 {
                for (x, &s) in centre.iter_mut().zip(&sums[c * width..(c + 1) * width]) {
                    *x = s as f64 / size as f64;
                }
            }
        }
    }

    let mut groups = vec![Vec::new(); k];
    for (i, &c) in assignment.iter().enumerate() {
        groups[c].push(members[i]);
    }
    groups.retain(|g| !g.is_empty());
    groups
}
