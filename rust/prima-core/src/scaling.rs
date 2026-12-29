//! Diagonal rescaling of the problem before PDHG: Ruiz equilibration, then one Pock-Chambolle
//! step, as the Scala `Scaling` does.
//!
//! The scaled problem is `min (Dc c) . x~` subject to `(Dr A Dc) x~ (= or >=) Dr q` and
//! `l / Dc <= x~ <= u / Dc`, with `x = Dc x~` and `y = Dr y~`.

use std::sync::{Arc, OnceLock};

use crate::problem::LpProblem;
use crate::sparse::SparseMatrix;
use crate::spectral_norm;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScalingParams {
    pub ruiz_iterations: usize,
    pub apply_pock_chambolle: bool,
    pub pock_chambolle_alpha: f64,
}

impl Default for ScalingParams {
    fn default() -> Self {
        ScalingParams {
            ruiz_iterations: 10,
            apply_pock_chambolle: true,
            pock_chambolle_alpha: 1.0,
        }
    }
}

impl ScalingParams {
    pub const NONE: ScalingParams = ScalingParams {
        ruiz_iterations: 0,
        apply_pock_chambolle: false,
        pock_chambolle_alpha: 1.0,
    };
}

pub struct ScaledProblem {
    pub problem: LpProblem,
    pub row_scale: Vec<f64>,
    pub col_scale: Vec<f64>,
    /// See [`spectral_norm`](Self::spectral_norm).
    norm: Arc<OnceLock<f64>>,
}

impl ScaledProblem {
    /// The scaled matrix's spectral norm, estimated from below. Kept with the plan, because
    /// branch-and-bound solves every node over one scaled matrix. Only
    /// [`PdhgMethod::Halpern`](crate::PdhgMethod::Halpern) reads it, so the default method does
    /// not pay for it.
    pub(crate) fn spectral_norm(&self) -> f64 {
        *self
            .norm
            .get_or_init(|| spectral_norm::estimate(&self.problem.constraint_matrix))
    }

    pub fn unscale_primal(&self, x: &[f64]) -> Vec<f64> {
        x.iter().zip(&self.col_scale).map(|(v, d)| v * d).collect()
    }

    pub fn unscale_dual(&self, y: &[f64]) -> Vec<f64> {
        y.iter().zip(&self.row_scale).map(|(v, d)| v * d).collect()
    }

    pub fn scale_primal(&self, x: &[f64]) -> Vec<f64> {
        x.iter().zip(&self.col_scale).map(|(v, d)| v / d).collect()
    }
}

pub fn scale(problem: &LpProblem, params: &ScalingParams) -> ScaledProblem {
    plan(problem, params).apply_to(problem)
}

/// The half of a scaling that reads only the constraint matrix: the equilibrated matrix and
/// the accumulated factors. Branch-and-bound solves the same matrix under many boxes, so it
/// derives this once and applies it per node, as the Scala `ScalingPlan` does.
pub(crate) struct ScalingPlan {
    matrix: SparseMatrix,
    row_scale: Vec<f64>,
    col_scale: Vec<f64>,
    norm: Arc<OnceLock<f64>>,
}

impl ScalingPlan {
    /// This equilibration applied to a problem over the matrix it was derived from. The
    /// factors mean nothing for another matrix, and the failure would be silent; only the
    /// shape is checked here, so this stays crate-private, and its one caller, the
    /// branch-and-bound search, hands every node the root's matrix by construction.
    pub(crate) fn apply_to(&self, problem: &LpProblem) -> ScaledProblem {
        let (row_scale, col_scale) = (&self.row_scale, &self.col_scale);
        let n = problem.num_variables();
        let m = problem.num_constraints();
        assert!(
            n == col_scale.len() && m == row_scale.len(),
            "a scaling plan was applied to a problem of another shape"
        );
        let objective = (0..n)
            .map(|i| problem.objective[i] * col_scale[i])
            .collect();
        // The factors are strictly positive, so infinite bounds pass through with their sign.
        let lower = (0..n).map(|i| problem.lower[i] / col_scale[i]).collect();
        let upper = (0..n).map(|i| problem.upper[i] / col_scale[i]).collect();
        let rhs = (0..m).map(|r| problem.rhs[r] * row_scale[r]).collect();
        ScaledProblem {
            problem: LpProblem {
                objective,
                objective_offset: problem.objective_offset,
                constraint_matrix: self.matrix.clone(),
                rhs,
                num_equalities: problem.num_equalities,
                lower,
                upper,
            },
            row_scale: row_scale.clone(),
            col_scale: col_scale.clone(),
            norm: Arc::clone(&self.norm),
        }
    }
}

pub(crate) fn plan(problem: &LpProblem, params: &ScalingParams) -> ScalingPlan {
    let m = problem.num_constraints();
    let n = problem.num_variables();
    let mut row_scale = vec![1.0; m];
    let mut col_scale = vec![1.0; n];
    let mut matrix: SparseMatrix = problem.constraint_matrix.clone();
    let mut row_factor = vec![0.0; m];
    let mut col_factor = vec![0.0; n];

    for _ in 0..params.ruiz_iterations {
        for (r, f) in row_factor.iter_mut().enumerate() {
            let norm = matrix.row_max_abs(r);
            *f = if norm > 0.0 { 1.0 / norm.sqrt() } else { 1.0 };
        }
        let t = matrix.transpose();
        for (c, f) in col_factor.iter_mut().enumerate() {
            let norm = t.row_max_abs(c);
            *f = if norm > 0.0 { 1.0 / norm.sqrt() } else { 1.0 };
        }
        matrix = matrix.scaled_by(&row_factor, &col_factor);
        accumulate(&mut row_scale, &row_factor);
        accumulate(&mut col_scale, &col_factor);
    }
    if params.apply_pock_chambolle {
        let alpha = params.pock_chambolle_alpha;
        for (r, f) in row_factor.iter_mut().enumerate() {
            let s = matrix.row_abs_pow_sum(r, 2.0 - alpha);
            *f = if s > 0.0 { 1.0 / s.sqrt() } else { 1.0 };
        }
        let t = matrix.transpose();
        for (c, f) in col_factor.iter_mut().enumerate() {
            let s = t.row_abs_pow_sum(c, alpha);
            *f = if s > 0.0 { 1.0 / s.sqrt() } else { 1.0 };
        }
        matrix = matrix.scaled_by(&row_factor, &col_factor);
        accumulate(&mut row_scale, &row_factor);
        accumulate(&mut col_scale, &col_factor);
    }

    ScalingPlan {
        matrix,
        row_scale,
        col_scale,
        norm: Arc::default(),
    }
}

fn accumulate(cumulative: &mut [f64], factor: &[f64]) {
    for (c, f) in cumulative.iter_mut().zip(factor) {
        *c *= f;
    }
}
