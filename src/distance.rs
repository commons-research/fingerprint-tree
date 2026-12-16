//! Distance between Fingerprints: one minus count Tanimoto, `1 − Σmin / Σmax`.

use rayon::prelude::*;

/// Distance between two non-zero Fingerprints of equal length.
///
/// Both Fingerprints must have a positive count sum, otherwise the Distance is undefined.
pub(crate) fn distance(a: &[u32], b: &[u32]) -> f64 {
    debug_assert_eq!(a.len(), b.len());
    let (mut sum_min, mut sum_max) = (0u64, 0u64);
    for (&x, &y) in a.iter().zip(b) {
        sum_min += u64::from(x.min(y));
        sum_max += u64::from(x.max(y));
    }
    debug_assert!(sum_max > 0, "distance to a Zero fingerprint is undefined");
    1.0 - sum_min as f64 / sum_max as f64
}

/// Dense symmetric `m × m` matrix of pairwise Distances, row-major, with a zero diagonal.
pub(crate) fn distance_matrix<F: AsRef<[u32]> + Sync>(fingerprints: &[F]) -> Vec<f64> {
    let m = fingerprints.len();
    let mut matrix = vec![0.0; m * m];
    if m == 0 {
        return matrix;
    }
    matrix.par_chunks_mut(m).enumerate().for_each(|(i, row)| {
        let a = fingerprints[i].as_ref();
        for (j, cell) in row.iter_mut().enumerate() {
            if i != j {
                *cell = distance(a, fingerprints[j].as_ref());
            }
        }
    });
    matrix
}
