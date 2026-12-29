//! The largest singular value of a sparse matrix, as the Scala `SpectralNorm` estimates it.

use crate::kkt::norm2;
use crate::reproducible::max;
use crate::sparse::SparseMatrix;

const MAX_STEPS: usize = 1000;
const INTERVAL: usize = 10;
const TOLERANCE: f64 = 1e-7;

/// `||A||_2`, from below, by Golub and Kahan's bidiagonalisation (Lanczos on `A'A`).
///
/// After `j` steps the norm of a bidiagonal matrix of order `j` is the best estimate any
/// combination of the vectors power iteration has seen by then can give, so this needs far fewer
/// products where the largest singular values lie close together, as in a large network's matrix.
/// It stops when ten steps have added less than `1e-7` of the estimate.
///
/// The vectors are not kept orthogonal to each other. That makes the small matrix repeat singular
/// values it has found, and never go past the largest.
pub(crate) fn estimate(a: &SparseMatrix) -> f64 {
    let at = a.transpose();
    let mut v = start(a.cols);
    let mut u = vec![0.0; a.rows];
    let mut w = vec![0.0; a.cols];
    let mut av = vec![0.0; a.rows];

    // The small matrix B: `alpha` on the diagonal, `beta` above it. Kept as `T = B'B`.
    let mut diagonal = Vec::new();
    let mut off = Vec::new();

    let mut beta = 0.0;
    let mut found = 0.0;
    let mut previous = 0.0;
    let mut going = normalise(&mut v) > 0.0;
    while going {
        // u := A v - beta u
        a.multiply_into(&v, &mut av);
        for (ui, avi) in u.iter_mut().zip(&av) {
            *ui = avi - beta * *ui;
        }
        let alpha = normalise(&mut u);
        diagonal.push(alpha * alpha + beta * beta);
        // v := A'u - alpha v
        at.multiply_into(&u, &mut w);
        for (wi, vi) in w.iter_mut().zip(&v) {
            *wi -= alpha * vi;
        }
        beta = normalise(&mut w);
        off.push(alpha * beta);
        std::mem::swap(&mut v, &mut w);
        let steps = diagonal.len();

        // An exact end: the vectors span a space `A` maps into itself. `normalise` gives no NaN.
        let ended = alpha <= 0.0 || beta <= 0.0;
        if ended || steps.is_multiple_of(INTERVAL) || steps == MAX_STEPS {
            found = largest_eigenvalue(&diagonal, &off).sqrt();
            going = !ended && steps < MAX_STEPS && found - previous > TOLERANCE * found;
            previous = found;
        }
    }
    found
}

/// Of the symmetric tridiagonal matrix, positive semidefinite here, by bisection. The last entry
/// of `off` lies outside it.
fn largest_eigenvalue(diagonal: &[f64], off: &[f64]) -> f64 {
    let n = diagonal.len();
    // Gershgorin's bound above; the largest diagonal entry below.
    let mut high = 0.0;
    let mut low = 0.0;
    for i in 0..n {
        let before = if i > 0 { off[i - 1].abs() } else { 0.0 };
        let after = if i < n - 1 { off[i].abs() } else { 0.0 };
        high = max(high, diagonal[i] + (before + after));
        low = max(low, diagonal[i]);
    }
    // Whether every eigenvalue is under `s`: whether the pivots of `T - s I` are all negative.
    let above = |s: f64| {
        let mut pivot = diagonal[0] - s;
        let mut j = 1;
        while j < n && pivot < 0.0 {
            pivot = diagonal[j] - s - off[j - 1] * off[j - 1] / pivot;
            j += 1;
        }
        pivot < 0.0
    };
    let mut halvings = 0;
    while halvings < 60 && high - low > 1e-15 * high {
        let middle = low + 0.5 * (high - low);
        if above(middle) {
            high = middle;
        } else {
            low = middle;
        }
        halvings += 1;
    }
    low
}

/// Divide by the 2-norm, which is returned; left alone, with 0 returned, if that is not positive
/// and finite.
fn normalise(a: &mut [f64]) -> f64 {
    let norm = norm2(a);
    if norm > 0.0 && norm.is_finite() {
        for v in a {
            *v /= norm;
        }
        norm
    } else {
        0.0
    }
}

/// Entries that are the same everywhere and have no pattern a matrix could be orthogonal to: a
/// linear congruential generator's, between -1/2 and 1/2.
fn start(n: usize) -> Vec<f64> {
    let mut seed: u64 = 1;
    (0..n)
        .map(|_| {
            seed = (seed * 48271) % 2147483647;
            seed as f64 / 2147483647.0 - 0.5
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(rows: usize, cols: usize, entries: Vec<(usize, usize, f64)>) -> SparseMatrix {
        SparseMatrix::from_triplets(rows, cols, entries)
    }

    #[test]
    fn finds_the_norms_that_are_known() {
        let close = |a: &SparseMatrix, want: f64| {
            let got = estimate(a);
            assert!((got - want).abs() <= 1e-6 * want, "{got}, expected {want}");
        };
        close(&matrix(1, 1, vec![(0, 0, -3.0)]), 3.0);
        close(
            &matrix(3, 3, vec![(0, 0, 1.0), (1, 1, -7.0), (2, 2, 2.0)]),
            7.0,
        );
        // [[3, 0], [4, 5]] has singular values sqrt(45) and sqrt(5).
        close(
            &matrix(2, 2, vec![(0, 0, 3.0), (1, 0, 4.0), (1, 1, 5.0)]),
            45f64.sqrt(),
        );
    }

    #[test]
    fn an_empty_matrix_has_norm_zero() {
        for (rows, cols) in [(4, 3), (0, 3), (4, 0)] {
            assert_eq!(estimate(&matrix(rows, cols, vec![])), 0.0);
        }
    }
}
