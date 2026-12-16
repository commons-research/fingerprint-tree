//! ε, the length given to every branch that would otherwise not be strictly positive.
//!
//! iTOL rejects zero-length branches, so twin edges and every length left at or below 0 by the
//! negative-length fix-up become ε: half the smallest positive Distance among the distinct
//! Fingerprints. ε is smaller than every real Distance, so it never reorders anything.
//!
//! The smallest Distance is found without a distance matrix, so it scales with the number of
//! Fingerprints and not its square.
//!
//! # Pruning
//!
//! With count sums `s_a ≤ s_b`, `Σmin ≤ s_a` and `Σmax ≥ s_b`, so
//! `Distance(a, b) = 1 − Σmin / Σmax ≥ (s_b − s_a) / s_b`. Fingerprints sorted by count sum are
//! scanned in pairs; for a fixed `a` that bound only grows with `s_b`, so the scan of `a` stops
//! at the first `b` whose bound exceeds the smallest Distance found so far. No pair that could
//! hold a smaller Distance is skipped, so the result is exact; as a minimum it does not depend
//! on the order of the parallel scan.

use std::sync::atomic::{AtomicU64, Ordering};

use rayon::prelude::*;

use crate::distance::distance;

/// ε when fewer than two distinct Fingerprints leave no Distance to halve: half the largest
/// possible Distance, 1.
const FALLBACK: f64 = 0.5;

/// Relative slack on the pruning bound, absorbing floating-point rounding of the Distances.
const SLACK: f64 = 1e-9;

/// Half the smallest positive Distance among the pairs of `fingerprints`, or [`FALLBACK`] when
/// there is none. The Fingerprints must be non-zero and of equal length.
pub(crate) fn epsilon<F: AsRef<[u32]> + Sync>(fingerprints: &[F]) -> f64 {
    smallest_positive_distance(fingerprints).map_or(FALLBACK, |smallest| smallest / 2.0)
}

fn smallest_positive_distance<F: AsRef<[u32]> + Sync>(fingerprints: &[F]) -> Option<f64> {
    let n = fingerprints.len();
    let sums: Vec<u64> = fingerprints
        .iter()
        .map(|f| f.as_ref().iter().map(|&c| u64::from(c)).sum())
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by_key(|&i| (sums[i], i));

    // Positive finite floats order like their bits, so the shared minimum is an atomic integer.
    let best = AtomicU64::new(f64::INFINITY.to_bits());
    let offer = |a: usize, b: usize| {
        let d = distance(fingerprints[a].as_ref(), fingerprints[b].as_ref());
        // Most pairs do not improve; a plain load keeps them off the shared cache line.
        if d > 0.0 && d.to_bits() < best.load(Ordering::Relaxed) {
            best.fetch_min(d.to_bits(), Ordering::Relaxed);
        }
    };
    // Neighbours in count sum give a first bound, so the scan below prunes from the start.
    for pair in order.windows(2) {
        offer(pair[0], pair[1]);
    }
    (0..n).into_par_iter().for_each(|x| {
        let a = order[x];
        for &b in &order[x + 1..] {
            let bound = (sums[b] - sums[a]) as f64 / sums[b] as f64;
            if bound > f64::from_bits(best.load(Ordering::Relaxed)) * (1.0 + SLACK) {
                break;
            }
            offer(a, b);
        }
    });
    let smallest = f64::from_bits(best.into_inner());
    smallest.is_finite().then_some(smallest)
}
