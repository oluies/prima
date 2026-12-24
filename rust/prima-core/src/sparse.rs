//! Compressed sparse row matrices.

/// A matrix in CSR form: row `r`'s entries are `col_indices[row_ptr[r]..row_ptr[r+1]]` with
/// the matching `values`, sorted by column within a row.
#[derive(Clone, Debug, PartialEq)]
pub struct SparseMatrix {
    pub rows: usize,
    pub cols: usize,
    pub row_ptr: Vec<usize>,
    pub col_indices: Vec<usize>,
    pub values: Vec<f64>,
}

impl SparseMatrix {
    /// From `(row, col, value)` triplets in any order, as the Scala `fromTriplets` does:
    /// sorted by row then column, duplicates summed, and an entry that sums to exactly zero
    /// dropped.
    ///
    /// # Panics
    /// On an index out of range or a non-finite value. An infinite entry survives
    /// construction but turns a scaling factor into zero later, far from its cause.
    pub fn from_triplets(rows: usize, cols: usize, mut entries: Vec<(usize, usize, f64)>) -> Self {
        for &(r, c, v) in &entries {
            assert!(r < rows, "row index {r} out of range [0, {rows})");
            assert!(c < cols, "column index {c} out of range [0, {cols})");
            assert!(v.is_finite(), "entry at ({r}, {c}) is not finite: {v}");
        }
        // Stable, so duplicates are summed in input order, as Java's object sort does.
        entries.sort_by_key(|a| (a.0, a.1));
        let mut row_ptr = vec![0usize; rows + 1];
        let mut col_indices = Vec::with_capacity(entries.len());
        let mut values = Vec::with_capacity(entries.len());
        let mut i = 0;
        while i < entries.len() {
            let (r, c, mut v) = entries[i];
            let mut j = i + 1;
            while j < entries.len() && entries[j].0 == r && entries[j].1 == c {
                v += entries[j].2;
                j += 1;
            }
            // Each entry was finite, but duplicates are summed and the sum can overflow; the check
            // above exists for what an infinite coefficient does to scaling.
            assert!(
                v.is_finite(),
                "entries at ({r}, {c}) sum to a value that is not finite: {v}"
            );
            if v != 0.0 {
                col_indices.push(c);
                values.push(v);
                row_ptr[r + 1] += 1;
            }
            i = j;
        }
        for r in 0..rows {
            row_ptr[r + 1] += row_ptr[r];
        }
        SparseMatrix {
            rows,
            cols,
            row_ptr,
            col_indices,
            values,
        }
    }

    pub fn nnz(&self) -> usize {
        self.values.len()
    }

    /// `out = self * x`, each row summed in column order.
    pub fn multiply_into(&self, x: &[f64], out: &mut [f64]) {
        assert_eq!(x.len(), self.cols);
        assert_eq!(out.len(), self.rows);
        // One slice of each array per row, zipped, rather than three indexed reads per entry:
        // the same products added in the same order, with two bounds checks fewer each. This is
        // half of a solve's time, and the change made TIMES demo12 9.5% faster end to end.
        for (r, o) in out.iter_mut().enumerate() {
            let (start, end) = (self.row_ptr[r], self.row_ptr[r + 1]);
            let mut s = 0.0;
            for (&c, &v) in self.col_indices[start..end]
                .iter()
                .zip(&self.values[start..end])
            {
                s += v * x[c];
            }
            *o = s;
        }
    }

    pub fn multiply(&self, x: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.rows];
        self.multiply_into(x, &mut out);
        out
    }

    pub fn transpose(&self) -> SparseMatrix {
        let mut entries = Vec::with_capacity(self.nnz());
        for r in 0..self.rows {
            for k in self.row_ptr[r]..self.row_ptr[r + 1] {
                entries.push((self.col_indices[k], r, self.values[k]));
            }
        }
        SparseMatrix::from_triplets(self.cols, self.rows, entries)
    }
    /// Largest absolute value in row `r`.
    pub fn row_max_abs(&self, r: usize) -> f64 {
        self.values[self.row_ptr[r]..self.row_ptr[r + 1]]
            .iter()
            .fold(0.0, |m, v| if v.abs() > m { v.abs() } else { m })
    }

    /// `sum |a|^alpha` over row `r`, for Pock-Chambolle scaling.
    pub fn row_abs_pow_sum(&self, r: usize, alpha: f64) -> f64 {
        let mut s = 0.0;
        for v in &self.values[self.row_ptr[r]..self.row_ptr[r + 1]] {
            s += crate::reproducible::pow(v.abs(), alpha);
        }
        s
    }

    /// `diag(row_scale) * self * diag(col_scale)`, same sparsity.
    pub fn scaled_by(&self, row_scale: &[f64], col_scale: &[f64]) -> SparseMatrix {
        let mut values = vec![0.0; self.nnz()];
        for r in 0..self.rows {
            let rs = row_scale[r];
            for p in self.row_ptr[r]..self.row_ptr[r + 1] {
                values[p] = self.values[p] * rs * col_scale[self.col_indices[p]];
            }
        }
        SparseMatrix {
            values,
            ..self.clone()
        }
    }

    /// Largest absolute row sum.
    pub fn norm_inf(&self) -> f64 {
        let mut m = 0.0;
        for r in 0..self.rows {
            let mut s = 0.0;
            for v in &self.values[self.row_ptr[r]..self.row_ptr[r + 1]] {
                s += v.abs();
            }
            if s > m {
                m = s;
            }
        }
        m
    }

    /// Largest absolute column sum.
    pub fn norm1(&self) -> f64 {
        self.transpose().norm_inf()
    }

    /// `sqrt(||A||_1 ||A||_inf)`, an upper bound on the spectral norm.
    pub fn spectral_norm_bound(&self) -> f64 {
        (self.norm1() * self.norm_inf()).sqrt()
    }

    /// Euclidean norm of each row, computed as `max * ||row / max||` so it does not overflow.
    pub fn row_norms(&self) -> Vec<f64> {
        (0..self.rows)
            .map(|r| {
                let mx = self.row_max_abs(r);
                if mx > 0.0 {
                    let mut s = 0.0;
                    for v in &self.values[self.row_ptr[r]..self.row_ptr[r + 1]] {
                        let t = v / mx;
                        s += t * t;
                    }
                    mx * s.sqrt()
                } else {
                    0.0
                }
            })
            .collect()
    }

    /// Euclidean norm of each column, the same overflow-safe way.
    pub fn column_norms(&self) -> Vec<f64> {
        let mut maxima = vec![0.0f64; self.cols];
        for (k, &c) in self.col_indices.iter().enumerate() {
            let a = self.values[k].abs();
            if a > maxima[c] {
                maxima[c] = a;
            }
        }
        let mut acc = vec![0.0f64; self.cols];
        for (k, &c) in self.col_indices.iter().enumerate() {
            let mx = maxima[c];
            if mx > 0.0 {
                let t = self.values[k] / mx;
                acc[c] += t * t;
            }
        }
        for c in 0..self.cols {
            acc[c] = if maxima[c] > 0.0 {
                maxima[c] * acc[c].sqrt()
            } else {
                0.0
            };
        }
        acc
    }
}
