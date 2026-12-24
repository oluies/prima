//! The LP in canonical form, and the builder that produces it.

use crate::sparse::SparseMatrix;

/// Minimise `objective . x + objective_offset` subject to
/// `A[0..num_equalities] x = rhs[0..num_equalities]`, `A[num_equalities..] x >= rhs[..]`, and
/// `lower <= x <= upper`, where a bound may be infinite.
///
/// Equalities first, so the dual cone is a suffix: their duals are free, the rest are
/// non-negative.
#[derive(Clone, Debug, PartialEq)]
pub struct LpProblem {
    pub objective: Vec<f64>,
    pub objective_offset: f64,
    pub constraint_matrix: SparseMatrix,
    pub rhs: Vec<f64>,
    pub num_equalities: usize,
    pub lower: Vec<f64>,
    pub upper: Vec<f64>,
}

impl LpProblem {
    pub fn num_variables(&self) -> usize {
        self.objective.len()
    }

    pub fn num_constraints(&self) -> usize {
        self.rhs.len()
    }

    /// `offset + c . x`, summed starting from the offset as the Scala `primalObjective` does.
    /// Adding the offset last gives the same number mathematically but not always the same
    /// bits, and presolve makes the offset non-zero.
    pub fn primal_objective(&self, x: &[f64]) -> f64 {
        let mut s = self.objective_offset;
        for (c, v) in self.objective.iter().zip(x) {
            s += c * v;
        }
        s
    }
}

impl LpProblem {
    /// A problem from its parts, the matrix in CSR, checked: the error says what is wrong
    /// rather than a panic further in. The language bindings build their problems here.
    ///
    /// Duplicate entries in a row are summed and exact zeros dropped, as
    /// [`SparseMatrix::from_triplets`] does; column indices need not be sorted.
    #[allow(clippy::too_many_arguments)]
    pub fn from_csr(
        objective: Vec<f64>,
        objective_offset: f64,
        indptr: &[usize],
        indices: &[usize],
        values: &[f64],
        rhs: Vec<f64>,
        num_equalities: usize,
        lower: Vec<f64>,
        upper: Vec<f64>,
    ) -> Result<LpProblem, String> {
        let (n, m) = (objective.len(), rhs.len());
        if lower.len() != n || upper.len() != n {
            return Err(format!(
                "bounds have {} and {} entries for {n} variables",
                lower.len(),
                upper.len()
            ));
        }
        if num_equalities > m {
            return Err(format!("{num_equalities} equalities among {m} rows"));
        }
        if !objective_offset.is_finite() || objective.iter().any(|v| !v.is_finite()) {
            return Err("the objective is not finite".into());
        }
        if rhs.iter().any(|v| !v.is_finite()) {
            return Err("the right-hand side is not finite".into());
        }
        for (j, (&l, &u)) in lower.iter().zip(&upper).enumerate() {
            if l.is_nan() || u.is_nan() || l > u || l == f64::INFINITY || u == f64::NEG_INFINITY {
                return Err(format!(
                    "variable {j} has an empty or invalid box [{l}, {u}]"
                ));
            }
        }
        if indptr.len() != m + 1 || indptr[0] != 0 || indices.len() != values.len() {
            return Err(
                "the matrix is not CSR with one pointer per row and one more, starting at 0".into(),
            );
        }
        let mut triplets = Vec::with_capacity(values.len());
        for r in 0..m {
            let (start, end) = (indptr[r], indptr[r + 1]);
            if start > end || end > values.len() {
                return Err(format!(
                    "row {r}'s pointers [{start}, {end}) are out of order or range"
                ));
            }
            for k in start..end {
                let (c, v) = (indices[k], values[k]);
                if c >= n {
                    return Err(format!("row {r} has column {c}, outside [0, {n})"));
                }
                if !v.is_finite() {
                    return Err(format!("the entry at ({r}, {c}) is not finite"));
                }
                triplets.push((r, c, v));
            }
            // Duplicates in a row are summed by from_triplets, which panics if a sum overflows.
            // Summed here first, in the order it will sum them (a stable sort by column keeps the
            // input order), so that input is an error, as every other bad input here is.
            let mut row: Vec<(usize, f64)> = triplets[triplets.len() - (end - start)..]
                .iter()
                .map(|&(_, c, v)| (c, v))
                .collect();
            row.sort_by_key(|&(c, _)| c);
            let mut k = 0;
            while k < row.len() {
                let (c, mut sum) = row[k];
                let mut j = k + 1;
                while j < row.len() && row[j].0 == c {
                    sum += row[j].1;
                    j += 1;
                }
                if !sum.is_finite() {
                    return Err(format!(
                        "the entries at ({r}, {c}) sum to a value that is not finite"
                    ));
                }
                k = j;
            }
        }
        // The rows above cannot run past the entries, but they can stop short of them, and the
        // entries after the last pointer would be dropped without a word.
        if indptr[m] != values.len() {
            return Err(format!(
                "the row pointers end at {}, before the last of the {} entries",
                indptr[m],
                values.len()
            ));
        }
        Ok(LpProblem {
            objective,
            objective_offset,
            constraint_matrix: SparseMatrix::from_triplets(m, n, triplets),
            rhs,
            num_equalities,
            lower,
            upper,
        })
    }
}

/// Where a row the caller added ended up in the canonical problem.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RowExpansion {
    /// Kept as written: an equality, or `a.x >= lo`.
    Direct(usize),
    /// Only an upper bound, `a.x <= hi`, stored as `-a.x >= -hi`.
    Negated(usize),
    /// Both bounds: `a.x >= lo` and `-a.x >= -hi`.
    Range(usize, usize),
}

/// The standard-form duals read back in the rows the caller added, as the Scala
/// `RowTranslation.originalDuals` does: a negated row's multiplier changes sign, and a range
/// row's is the difference of its two halves, one number for one row.
pub fn original_duals(expansions: &[RowExpansion], standard: &[f64]) -> Vec<f64> {
    expansions
        .iter()
        .map(|e| match *e {
            RowExpansion::Direct(r) => standard[r],
            RowExpansion::Negated(r) => -standard[r],
            RowExpansion::Range(lo, hi) => standard[lo] - standard[hi],
        })
        .collect()
}

struct Row {
    coefficients: Vec<(usize, f64)>,
    lo: f64,
    hi: f64,
}

/// Builds an [`LpProblem`] from rows in the caller's order, as the Scala `LpBuilder` does.
///
/// Columns start unbounded with zero cost. `build` puts equalities first, then the
/// inequalities in the order they were added; a row bounded on both sides becomes two.
pub struct LpBuilder {
    objective: Vec<f64>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    offset: f64,
    rows: Vec<Row>,
}

impl LpBuilder {
    pub fn new(num_variables: usize) -> Self {
        LpBuilder {
            objective: vec![0.0; num_variables],
            lower: vec![f64::NEG_INFINITY; num_variables],
            upper: vec![f64::INFINITY; num_variables],
            offset: 0.0,
            rows: Vec::new(),
        }
    }

    pub fn num_variables(&self) -> usize {
        self.objective.len()
    }

    /// Add a column with its bounds and cost; returns its index.
    pub fn add_variable(&mut self, lo: f64, hi: f64, cost: f64) -> usize {
        assert!(
            lo <= hi,
            "new variable has empty bound interval [{lo}, {hi}]"
        );
        self.objective.push(cost);
        self.lower.push(lo);
        self.upper.push(hi);
        self.objective.len() - 1
    }

    pub fn objective_coefficient(&mut self, variable: usize, value: f64) -> &mut Self {
        self.check(variable);
        self.objective[variable] = value;
        self
    }

    pub fn objective_offset(&mut self, value: f64) -> &mut Self {
        self.offset = value;
        self
    }

    pub fn bounds(&mut self, variable: usize, lo: f64, hi: f64) -> &mut Self {
        self.check(variable);
        assert!(
            lo <= hi,
            "variable {variable} has empty bound interval [{lo}, {hi}]"
        );
        self.lower[variable] = lo;
        self.upper[variable] = hi;
        self
    }

    /// `lo <= a.x <= hi`; infinities for one-sided rows, `lo == hi` for an equality.
    pub fn constraint(&mut self, coefficients: Vec<(usize, f64)>, lo: f64, hi: f64) -> &mut Self {
        assert!(lo <= hi, "constraint has empty range [{lo}, {hi}]");
        assert!(
            !(lo == f64::NEG_INFINITY && hi == f64::INFINITY),
            "constraint is unbounded on both sides and would have no effect"
        );
        for &(v, _) in &coefficients {
            self.check(v);
        }
        self.rows.push(Row {
            coefficients,
            lo,
            hi,
        });
        self
    }

    pub fn equality(&mut self, coefficients: Vec<(usize, f64)>, value: f64) -> &mut Self {
        self.constraint(coefficients, value, value)
    }

    pub fn greater_than(&mut self, coefficients: Vec<(usize, f64)>, lo: f64) -> &mut Self {
        self.constraint(coefficients, lo, f64::INFINITY)
    }

    pub fn less_than(&mut self, coefficients: Vec<(usize, f64)>, hi: f64) -> &mut Self {
        self.constraint(coefficients, f64::NEG_INFINITY, hi)
    }

    fn check(&self, variable: usize) {
        assert!(
            variable < self.objective.len(),
            "variable index {variable} out of range [0, {})",
            self.objective.len()
        );
    }

    pub fn build(&self) -> (LpProblem, Vec<RowExpansion>) {
        let mut entries = Vec::new();
        let mut rhs = Vec::new();
        let mut expansions = vec![RowExpansion::Direct(0); self.rows.len()];
        fn emit(
            entries: &mut Vec<(usize, usize, f64)>,
            rhs: &mut Vec<f64>,
            coefficients: &[(usize, f64)],
            sign: f64,
            value: f64,
        ) -> usize {
            let r = rhs.len();
            for &(v, a) in coefficients {
                entries.push((r, v, sign * a));
            }
            rhs.push(sign * value);
            r
        }
        for (i, row) in self.rows.iter().enumerate() {
            if row.lo == row.hi {
                expansions[i] = RowExpansion::Direct(emit(
                    &mut entries,
                    &mut rhs,
                    &row.coefficients,
                    1.0,
                    row.lo,
                ));
            }
        }
        let num_equalities = rhs.len();
        for (i, row) in self.rows.iter().enumerate() {
            if row.lo != row.hi {
                let has_lo = row.lo != f64::NEG_INFINITY;
                let has_hi = row.hi != f64::INFINITY;
                expansions[i] = if has_lo && has_hi {
                    let a = emit(&mut entries, &mut rhs, &row.coefficients, 1.0, row.lo);
                    let b = emit(&mut entries, &mut rhs, &row.coefficients, -1.0, row.hi);
                    RowExpansion::Range(a, b)
                } else if has_lo {
                    RowExpansion::Direct(emit(
                        &mut entries,
                        &mut rhs,
                        &row.coefficients,
                        1.0,
                        row.lo,
                    ))
                } else {
                    RowExpansion::Negated(emit(
                        &mut entries,
                        &mut rhs,
                        &row.coefficients,
                        -1.0,
                        row.hi,
                    ))
                };
            }
        }
        let m = rhs.len();
        let problem = LpProblem {
            objective: self.objective.clone(),
            objective_offset: self.offset,
            constraint_matrix: SparseMatrix::from_triplets(m, self.objective.len(), entries),
            rhs,
            num_equalities,
            lower: self.lower.clone(),
            upper: self.upper.clone(),
        };
        (problem, expansions)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `x + y >= 1` over two columns in `[0, inf)`, with the given changes.
    fn csr(
        indptr: &[usize],
        indices: &[usize],
        values: &[f64],
        lower: Vec<f64>,
    ) -> Result<LpProblem, String> {
        LpProblem::from_csr(
            vec![1.0, 1.0],
            0.0,
            indptr,
            indices,
            values,
            vec![1.0],
            0,
            lower,
            vec![f64::INFINITY; 2],
        )
    }

    #[test]
    fn from_csr_builds_what_it_is_given() {
        let p = csr(&[0, 2], &[1, 0], &[2.0, 3.0], vec![0.0, 0.0]).unwrap();
        // Unsorted columns are sorted, as from_triplets does.
        assert_eq!(p.constraint_matrix.col_indices, vec![0, 1]);
        assert_eq!(p.constraint_matrix.values, vec![3.0, 2.0]);
    }

    #[test]
    fn from_csr_reports_rather_than_panics() {
        let ok = vec![0.0, 0.0];
        let cases: [(Result<LpProblem, String>, &str); 7] = [
            (csr(&[0, 1], &[2], &[1.0], ok.clone()), "outside [0, 2)"),
            (csr(&[0, 1], &[0], &[f64::NAN], ok.clone()), "not finite"),
            (
                csr(&[0, 3], &[0], &[1.0], ok.clone()),
                "out of order or range",
            ),
            (csr(&[1, 1], &[0], &[1.0], ok.clone()), "not CSR"),
            (csr(&[0, 0], &[0], &[1.0], ok.clone()), "before the last"),
            // Finite entries whose duplicate sum overflows: an error here, not a panic in
            // from_triplets, which the language bindings would surface as a crash.
            (
                csr(&[0, 2], &[0, 0], &[1e308, 1e308], ok.clone()),
                "sum to a value that is not finite",
            ),
            (
                csr(&[0, 1], &[0], &[1.0], vec![0.0, f64::INFINITY]),
                "empty or invalid box",
            ),
        ];
        for (got, want) in cases {
            let e = got.expect_err(want);
            assert!(e.contains(want), "{e:?} should mention {want:?}");
        }
    }
}
