//! Infeasibility and unboundedness certificates, as the Scala `Certificates` computes them.
//!
//! Each returns a dimensionless violation, or `None` when the direction cannot be a
//! certificate at all. Violations are scaled per row or per column before they are summed:
//! dividing a total by one matrix norm afterwards would let a large coefficient elsewhere hide
//! a genuine residual.
//!
//! A direction also has to gain enough for its violation to be small against: see [`weighed`].

use crate::problem::LpProblem;
use crate::reproducible::hypot;

const GAIN_OVER_SHORTFALL: f64 = 100.0;
const GAIN_OVER_ROUNDING: f64 = 1e-13;
/// Far above any tolerance in use.
const REFUSED: f64 = 0.1;

/// `shortfall`, or at least [`REFUSED`] if the direction gains too little. A gain `g` with
/// shortfall `s` only proves that a solution is larger than about `g / s`, and a gain that
/// rounding left of larger terms proves nothing. `gain` is per unit of the direction and `scale`
/// the largest datum it is made of. Scala's `Certificates` has the reasoning.
fn weighed(shortfall: f64, gain: f64, scale: f64) -> f64 {
    if shortfall >= REFUSED || gain > scale * (GAIN_OVER_ROUNDING + GAIN_OVER_SHORTFALL * shortfall)
    {
        shortfall
    } else {
        REFUSED
    }
}

/// How far `y` is from proving the primal problem infeasible: a dual ray with `q . y > 0`
/// whose reduced costs the bounds absorb and that stays in the dual cone.
pub fn primal_infeasibility(problem: &LpProblem, y: &[f64], aty: Option<&[f64]>) -> Option<f64> {
    primal_infeasibility_with(problem, y, aty, &problem.constraint_matrix.column_norms())
}

/// [`primal_infeasibility`] with the matrix's column norms supplied. A solve tests a
/// certificate at every checkpoint, twice, and the norms depend only on the matrix: Scala
/// holds them in a `lazy val`, and this is how a caller here computes them once.
// `!(value > 0.0)` and not `value <= 0.0`: the negated form is also true for NaN, so a NaN
// value is refused as a certificate rather than slipping through.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn primal_infeasibility_with(
    problem: &LpProblem,
    y: &[f64],
    aty: Option<&[f64]>,
    column_norms: &[f64],
) -> Option<f64> {
    let m = problem.num_constraints();
    let n = problem.num_variables();
    let norm_sq: f64 = y.iter().map(|v| v * v).sum();
    if norm_sq <= 0.0 || !norm_sq.is_finite() {
        return None;
    }
    let norm = norm_sq.sqrt();
    let computed;
    let aty = match aty {
        Some(a) => a,
        None => {
            computed = problem.constraint_matrix.transpose().multiply(y);
            &computed
        }
    };
    let mut value = 0.0;
    let mut scale = 0.0f64;
    for i in 0..m {
        value += problem.rhs[i] * y[i];
        if y[i] != 0.0 {
            scale = scale.max(problem.rhs[i].abs());
        }
    }
    // A non-finite norm passes through as infinite rather than dividing a residual to zero; an
    // empty column has nothing to scale.
    let scaled = |reduced: f64, j: usize| -> f64 {
        let cj = column_norms[j];
        if !cj.is_finite() {
            f64::INFINITY
        } else if cj > 0.0 {
            reduced / cj
        } else {
            0.0
        }
    };
    let mut residual_sq = 0.0;
    for i in 0..n {
        let reduced = -aty[i];
        if reduced > 0.0 {
            let l = problem.lower[i];
            if l == f64::NEG_INFINITY {
                let s = scaled(reduced, i);
                residual_sq += s * s;
            } else {
                value += l * reduced;
                if l != 0.0 {
                    scale = scale.max(l.abs() * column_norms[i]);
                }
            }
        } else if reduced < 0.0 {
            let u = problem.upper[i];
            if u == f64::INFINITY {
                let s = scaled(reduced, i);
                residual_sq += s * s;
            } else {
                value += u * reduced;
                if u != 0.0 {
                    scale = scale.max(u.abs() * column_norms[i]);
                }
            }
        }
    }
    let mut cone_sq = 0.0;
    for &v in &y[problem.num_equalities..m] {
        if v < 0.0 {
            cone_sq += v * v;
        }
    }
    if !(value > 0.0) || !value.is_finite() {
        return None;
    }
    let r = hypot(residual_sq.sqrt() / norm, cone_sq.sqrt() / norm);
    r.is_finite().then(|| weighed(r, value / norm, scale))
}

/// How far `d` is from proving the problem unbounded: a primal ray with `c . d < 0` that keeps
/// every row and finite bound.
pub fn dual_infeasibility(problem: &LpProblem, d: &[f64], kd: Option<&[f64]>) -> Option<f64> {
    dual_infeasibility_with(problem, d, kd, &problem.constraint_matrix.row_norms())
}

/// [`dual_infeasibility`] with the matrix's row norms supplied; see
/// [`primal_infeasibility_with`].
// `!(value > 0.0)` and not `value <= 0.0`: the negated form is also true for NaN, so a NaN
// value is refused as a certificate rather than slipping through.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn dual_infeasibility_with(
    problem: &LpProblem,
    d: &[f64],
    kd: Option<&[f64]>,
    row_norms: &[f64],
) -> Option<f64> {
    let m = problem.num_constraints();
    let n = problem.num_variables();
    let n_eq = problem.num_equalities;
    let norm_sq: f64 = d.iter().map(|v| v * v).sum();
    if norm_sq <= 0.0 || !norm_sq.is_finite() {
        return None;
    }
    let norm = norm_sq.sqrt();
    let mut value = 0.0;
    let mut scale = 0.0f64;
    for i in 0..n {
        value += problem.objective[i] * d[i];
        if d[i] != 0.0 {
            scale = scale.max(problem.objective[i].abs());
        }
    }
    if !(value < 0.0) || !value.is_finite() {
        return None;
    }
    let computed;
    let kd = match kd {
        Some(a) => a,
        None => {
            computed = problem.constraint_matrix.multiply(d);
            &computed
        }
    };
    // A violation that is exactly zero is short-circuited before the norm is consulted:
    // propagating infinity for it would discard a direction lying in that row's null space.
    let scaled_row = |v: f64, r: usize| -> f64 {
        let ri = row_norms[r];
        if v == 0.0 {
            0.0
        } else if !ri.is_finite() {
            f64::INFINITY
        } else if ri > 0.0 {
            v / ri
        } else {
            0.0
        }
    };
    let mut row_sq = 0.0;
    for (i, &v) in kd.iter().enumerate().take(m) {
        if i < n_eq || v < 0.0 {
            let s = scaled_row(v, i);
            row_sq += s * s;
        }
    }
    let mut bound_sq = 0.0;
    for i in 0..n {
        let di = d[i];
        if (di > 0.0 && problem.upper[i] != f64::INFINITY)
            || (di < 0.0 && problem.lower[i] != f64::NEG_INFINITY)
        {
            bound_sq += di * di;
        }
    }
    let r = hypot(row_sq.sqrt() / norm, bound_sq.sqrt() / norm);
    r.is_finite().then(|| weighed(r, -value / norm, scale))
}

/// Primal infeasibility first, then unboundedness, each against `tolerance`.
pub fn classify(
    problem: &LpProblem,
    x: &[f64],
    y: &[f64],
    tolerance: f64,
    kx: Option<&[f64]>,
    kty: Option<&[f64]>,
) -> Option<crate::pdhg::SolveStatus> {
    classify_with(
        problem,
        x,
        y,
        tolerance,
        kx,
        kty,
        &problem.constraint_matrix.column_norms(),
        &problem.constraint_matrix.row_norms(),
    )
}

/// [`classify`] with the matrix's column and row norms supplied.
#[allow(clippy::too_many_arguments)]
pub fn classify_with(
    problem: &LpProblem,
    x: &[f64],
    y: &[f64],
    tolerance: f64,
    kx: Option<&[f64]>,
    kty: Option<&[f64]>,
    column_norms: &[f64],
    row_norms: &[f64],
) -> Option<crate::pdhg::SolveStatus> {
    use crate::pdhg::SolveStatus;
    if primal_infeasibility_with(problem, y, kty, column_norms).is_some_and(|v| v <= tolerance) {
        Some(SolveStatus::PrimalInfeasible)
    } else if dual_infeasibility_with(problem, x, kx, row_norms).is_some_and(|v| v <= tolerance) {
        Some(SolveStatus::DualInfeasible)
    } else {
        None
    }
}
