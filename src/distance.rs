//! Distance between Fingerprints: one minus count Tanimoto, `1 − Σmin / Σmax`.

use rayon::prelude::*;

/// Distance between two non-zero Fingerprints or cluster centres (mean counts) of equal length,
/// whether `u32` or `f64` counts.
///
/// Both must have a positive count sum, otherwise the Distance is undefined. Count sums of
/// `u32` counts are exact in `f64` far beyond any realistic Fingerprint length.
pub(crate) fn distance<A, B>(a: &[A], b: &[B]) -> f64
where
    A: Copy + Into<f64>,
    B: Copy + Into<f64>,
{
    debug_assert_eq!(a.len(), b.len());
    let (mut sum_min, mut sum_max) = (0.0f64, 0.0f64);
    for (&x, &y) in a.iter().zip(b) {
        let (x, y): (f64, f64) = (x.into(), y.into());
        sum_min += x.min(y);
        sum_max += x.max(y);
    }
    debug_assert!(sum_max > 0.0, "distance to a Zero fingerprint is undefined");
    1.0 - sum_min / sum_max
}

/// A Fingerprint or a cluster centre.
#[derive(Clone, Copy)]
pub(crate) enum Point<'a> {
    Counts(&'a [u32]),
    Mean(&'a [f64]),
}

impl Point<'_> {
    pub(crate) fn distance(self, other: Point<'_>) -> f64 {
        match (self, other) {
            (Point::Counts(a), Point::Counts(b)) => distance(a, b),
            (Point::Counts(a), Point::Mean(b)) | (Point::Mean(b), Point::Counts(a)) => {
                distance(a, b)
            }
            (Point::Mean(a), Point::Mean(b)) => distance(a, b),
        }
    }
}

/// Dense symmetric `m × m` matrix with a zero diagonal and `cell(i, j)` off it, row-major.
pub(crate) fn matrix_from<C: Fn(usize, usize) -> f64 + Sync>(m: usize, cell: C) -> Vec<f64> {
    let mut matrix = vec![0.0; m * m];
    if m == 0 {
        return matrix;
    }
    matrix.par_chunks_mut(m).enumerate().for_each(|(i, row)| {
        for (j, value) in row.iter_mut().enumerate() {
            if i != j {
                *value = cell(i, j);
            }
        }
    });
    matrix
}

/// Dense symmetric `m × m` matrix of pairwise Distances, row-major, with a zero diagonal.
pub(crate) fn distance_matrix<F: AsRef<[u32]> + Sync>(fingerprints: &[F]) -> Vec<f64> {
    matrix_from(fingerprints.len(), |i, j| {
        distance(fingerprints[i].as_ref(), fingerprints[j].as_ref())
    })
}
