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
        for (r, o) in out.iter_mut().enumerate() {
            let mut s = 0.0;
            for k in self.row_ptr[r]..self.row_ptr[r + 1] {
                s += self.values[k] * x[self.col_indices[k]];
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
}
