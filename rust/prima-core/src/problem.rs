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
