//! KKT error of a primal-dual pair, as the Scala `Kkt.evaluate` computes it.

use crate::problem::LpProblem;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KktError {
    pub primal_residual_norm: f64,
    pub dual_residual_norm: f64,
    pub primal_objective: f64,
    pub dual_objective: f64,
}

impl KktError {
    pub fn duality_gap(&self) -> f64 {
        self.primal_objective - self.dual_objective
    }

    pub fn absolute_gap(&self) -> f64 {
        self.duality_gap().abs()
    }

    pub fn is_finite(&self) -> bool {
        self.primal_residual_norm.is_finite()
            && self.dual_residual_norm.is_finite()
            && self.primal_objective.is_finite()
            && self.dual_objective.is_finite()
    }

    /// The error a restart is judged by, with the primal and dual sides balanced by the primal
    /// weight.
    pub fn weighted(&self, primal_weight: f64) -> f64 {
        let gap = self.duality_gap();
        (primal_weight * self.primal_residual_norm * self.primal_residual_norm
            + (self.dual_residual_norm * self.dual_residual_norm) / primal_weight
            + gap * gap)
            .sqrt()
    }
}

/// An error against PDLP-style relative tolerances: each criterion gets an absolute slack plus
/// a share of the matching data norm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Convergence {
    pub error: KktError,
    pub primal_tolerance: f64,
    pub dual_tolerance: f64,
    pub gap_tolerance: f64,
}

impl Convergence {
    pub fn converged(&self) -> bool {
        self.error.is_finite()
            && self.error.primal_residual_norm <= self.primal_tolerance
            && self.error.dual_residual_norm <= self.dual_tolerance
            && self.error.absolute_gap() <= self.gap_tolerance
    }
}

pub fn convergence(
    error: KktError,
    rhs_norm: f64,
    objective_norm: f64,
    eps_abs: f64,
    eps_rel: f64,
) -> Convergence {
    Convergence {
        error,
        primal_tolerance: eps_abs + eps_rel * rhs_norm,
        dual_tolerance: eps_abs + eps_rel * objective_norm,
        gap_tolerance: eps_abs
            + eps_rel * (error.primal_objective.abs() + error.dual_objective.abs()),
    }
}

pub fn norm2(a: &[f64]) -> f64 {
    a.iter().map(|v| v * v).sum::<f64>().sqrt()
}

/// Evaluate `x` and `y` against `problem`.
///
/// `x` is assumed to lie in its box and `y` in the dual cone; neither is re-checked. The dual
/// objective is `offset + rhs . y` plus, for each variable, its reduced cost times the bound
/// that cost pushes it against; a reduced cost pushing towards an infinite bound cannot be
/// absorbed and counts as dual residual instead.
pub fn evaluate(problem: &LpProblem, x: &[f64], y: &[f64]) -> KktError {
    let ax = problem.constraint_matrix.multiply(x);
    let aty = problem.constraint_matrix.transpose().multiply(y);
    evaluate_with(problem, x, y, &ax, &aty)
}

/// [`evaluate`] with `A x` and `A' y` already known, as the solver has them.
pub fn evaluate_with(
    problem: &LpProblem,
    x: &[f64],
    y: &[f64],
    ax: &[f64],
    aty: &[f64],
) -> KktError {
    let primal_sq = primal_residual_squared(problem, ax);
    let primal_obj = problem.primal_objective(x);

    let mut dual_obj = problem.objective_offset;
    for (q, yi) in problem.rhs.iter().zip(y) {
        dual_obj += q * yi;
    }
    let mut dual_sq = 0.0;
    for i in 0..problem.num_variables() {
        let reduced = problem.objective[i] - aty[i];
        if reduced > 0.0 {
            let l = problem.lower[i];
            if l == f64::NEG_INFINITY {
                dual_sq += reduced * reduced
            } else {
                dual_obj += l * reduced
            }
        } else if reduced < 0.0 {
            let u = problem.upper[i];
            if u == f64::INFINITY {
                dual_sq += reduced * reduced
            } else {
                dual_obj += u * reduced
            }
        }
    }
    KktError {
        primal_residual_norm: primal_sq.sqrt(),
        dual_residual_norm: dual_sq.sqrt(),
        primal_objective: primal_obj,
        dual_objective: dual_obj,
    }
}

/// Equalities must hold exactly; `>=` rows contribute only their shortfall.
pub fn primal_residual_squared(problem: &LpProblem, ax: &[f64]) -> f64 {
    let n_eq = problem.num_equalities;
    let mut sum = 0.0;
    for i in 0..problem.num_constraints() {
        let r = if i < n_eq {
            ax[i] - problem.rhs[i]
        } else {
            (problem.rhs[i] - ax[i]).max(0.0)
        };
        sum += r * r;
    }
    sum
}
