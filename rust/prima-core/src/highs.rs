//! HiGHS behind the same types: an [`LpProblem`] in, an [`LpSolution`] out. Needs the `highs`
//! feature, which compiles HiGHS from its C++ source and so wants CMake, a C++ compiler and
//! libclang; it does not build for `wasm32-unknown-unknown`.
//!
//! HiGHS is a simplex and interior-point solver. It ends at a vertex, exact but for rounding,
//! and on small and medium problems it is far faster than PDHG. The bit-for-bit agreement
//! between Prima's ports says nothing about this module: it calls another solver.

use std::ops::Bound;

use ::highs::{ColProblem, HighsModelStatus, Sense, SolvedModel};

use crate::clock::Instant;
use crate::kkt::{self, KktError};
use crate::pdhg::{LpSolution, SolveStatus};
use crate::problem::LpProblem;

#[derive(Clone, Debug, PartialEq)]
pub struct HighsParams {
    pub time_limit_millis: Option<u64>,
    pub presolve: bool,
}

impl Default for HighsParams {
    fn default() -> Self {
        HighsParams {
            time_limit_millis: None,
            presolve: true,
        }
    }
}

/// Solve `problem` with HiGHS.
///
/// The solution carries numbers only when the status is `Optimal`; otherwise every vector is
/// NaN. The duals have Prima's sign, each the derivative of the objective with respect to its
/// row's right-hand side, and `kkt` is computed here from the point and the duals. `restarts` is
/// zero, and the final step size and primal weight are NaN: they mean nothing to a simplex.
pub fn solve(problem: &LpProblem, params: &HighsParams) -> LpSolution {
    let start = Instant::now();
    let mut solved = run(problem, params, params.presolve, start);
    if params.presolve
        && matches!(&solved, Some(s) if s.status() == HighsModelStatus::UnboundedOrInfeasible)
    {
        // Presolve can prove "one of the two" without learning which. The simplex tells.
        solved = run(problem, params, false, start);
    }
    let status = solved
        .as_ref()
        .map_or(SolveStatus::NumericalError, |s| status_of(problem, s));

    let (n, m) = (problem.num_variables(), problem.num_constraints());
    let nan = f64::NAN;
    let mut solution = LpSolution {
        status,
        primal: vec![nan; n],
        dual: vec![nan; m],
        reduced_costs: vec![nan; n],
        objective_value: nan,
        dual_objective_value: nan,
        iterations: 0,
        restarts: 0,
        solve_time_millis: 0,
        kkt: KktError {
            primal_residual_norm: nan,
            dual_residual_norm: nan,
            primal_objective: nan,
            dual_objective: nan,
        },
        final_step_size: nan,
        final_primal_weight: nan,
    };
    if let Some(s) = solved {
        solution.iterations = count(s.simplex_iteration_count()) + count(s.ipm_iteration_count());
        if status == SolveStatus::Optimal {
            let point = s.get_solution();
            solution.primal = point.columns().to_vec();
            solution.dual = point.dual_rows().to_vec();
            solution.reduced_costs = point.dual_columns().to_vec();
            solution.kkt = kkt::evaluate(problem, &solution.primal, &solution.dual);
            solution.objective_value = solution.kkt.primal_objective;
            solution.dual_objective_value = solution.kkt.dual_objective;
        }
    }
    solution.solve_time_millis = start.elapsed().as_millis() as u64;
    solution
}

/// One run of HiGHS, or `None` if it failed to take the problem or to run. The time limit is
/// what is left of it since `start`.
fn run(
    problem: &LpProblem,
    params: &HighsParams,
    presolve: bool,
    start: Instant,
) -> Option<SolvedModel> {
    let mut lp = ColProblem::new();
    let rows: Vec<_> = (0..problem.num_constraints())
        .map(|r| {
            let q = problem.rhs[r];
            let upper = if r < problem.num_equalities {
                q
            } else {
                f64::INFINITY
            };
            lp.add_row((at(q), at(upper)))
        })
        .collect();
    let columns = problem.constraint_matrix.transpose();
    for j in 0..problem.num_variables() {
        let range = columns.row_ptr[j]..columns.row_ptr[j + 1];
        let entries = range.map(|p| (rows[columns.col_indices[p]], columns.values[p]));
        lp.add_column(
            problem.objective[j],
            (at(problem.lower[j]), at(problem.upper[j])),
            entries,
        );
    }

    let mut model = lp.try_optimise(Sense::Minimise).ok()?;
    model.make_quiet();
    if !presolve {
        model.set_option("presolve", "off");
    }
    if let Some(limit) = params.time_limit_millis {
        let left = limit as f64 / 1e3 - start.elapsed().as_secs_f64();
        model.set_option("time_limit", left.max(0.0));
    }
    model.try_solve().ok()
}

/// HiGHS's wrapper wants "no bound" said, not passed as an infinite number.
fn at(bound: f64) -> Bound<f64> {
    if bound.is_infinite() {
        Bound::Unbounded
    } else {
        Bound::Included(bound)
    }
}

fn count(iterations: i64) -> usize {
    usize::try_from(iterations).unwrap_or(0)
}

fn status_of(problem: &LpProblem, solved: &SolvedModel) -> SolveStatus {
    match solved.status() {
        HighsModelStatus::Optimal => SolveStatus::Optimal,
        // No columns. The rows then say `0 = q` or `0 >= q`, which HiGHS does not look at.
        HighsModelStatus::ModelEmpty => {
            let activity = vec![0.0; problem.num_constraints()];
            if kkt::primal_residual_squared(problem, &activity) == 0.0 {
                SolveStatus::Optimal
            } else {
                SolveStatus::PrimalInfeasible
            }
        }
        HighsModelStatus::Infeasible => SolveStatus::PrimalInfeasible,
        HighsModelStatus::Unbounded => SolveStatus::DualInfeasible,
        HighsModelStatus::ReachedTimeLimit => SolveStatus::TimeLimit,
        HighsModelStatus::ReachedIterationLimit => SolveStatus::IterationLimit,
        _ => SolveStatus::NumericalError,
    }
}
