//! HiGHS behind the same types: an [`LpProblem`] in, an [`LpSolution`] out. Needs the `highs`
//! feature, which compiles HiGHS from its C++ source and so wants CMake, a C++ compiler and
//! libclang; it does not build for `wasm32-unknown-unknown`.
//!
//! HiGHS is a simplex and interior-point solver. It ends at a vertex, exact but for rounding,
//! and on small and medium problems it is far faster than PDHG. The bit-for-bit agreement
//! between Prima's ports says nothing about this module: it calls another solver.

use ::highs::{ColProblem, HighsModelStatus, Model, SolvedModel};
use highs_sys::{
    Highs_passLp, HighsInt, MATRIX_FORMAT_ROW_WISE, OBJECTIVE_SENSE_MINIMIZE, STATUS_ERROR,
};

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
///
/// The status is `NumericalError` for a problem with a number that is not finite where it should
/// be, and for one with a coefficient other than zero of 1e-12 or less, which HiGHS would drop.
pub fn solve(problem: &LpProblem, params: &HighsParams) -> LpSolution {
    let start = Instant::now();
    let solved = run(problem, params);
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

/// HiGHS takes a coefficient this small or smaller for zero, and cannot be told not to.
const DROPPED: f64 = 1e-12;

/// HiGHS after running on the problem, or `None` if it was not given the problem, did not take it,
/// or failed to run.
fn run(problem: &LpProblem, params: &HighsParams) -> Option<SolvedModel> {
    if !can_be_given(problem) {
        return None;
    }
    let mut model = Model::try_new(ColProblem::default()).ok()?;
    model.make_quiet();
    // The options first: HiGHS applies them as it takes the problem. By default it drops
    // coefficients up to 1e-9 and takes finite bounds from 1e20 for infinite, saying so in the
    // log at most, and then answers for the problem that is left.
    model.set_option("small_matrix_value", DROPPED);
    model.set_option("large_matrix_value", f64::INFINITY);
    model.set_option("infinite_bound", f64::INFINITY);
    model.set_option("infinite_cost", f64::INFINITY);
    if !params.presolve {
        model.set_option("presolve", "off");
    }
    if let Some(limit) = params.time_limit_millis {
        model.set_option("time_limit", limit as f64 / 1e3);
    }
    pass(problem, &mut model)?;
    model.try_solve().ok()
}

/// The problem as HiGHS's C interface takes it. The safe wrapper would hand it over before the
/// options are set.
fn pass(problem: &LpProblem, model: &mut Model) -> Option<()> {
    let a = &problem.constraint_matrix;
    let starts = indices(&a.row_ptr)?;
    let columns = indices(&a.col_indices)?;
    let (n, m) = (
        HighsInt::try_from(a.cols).ok()?,
        HighsInt::try_from(a.rows).ok()?,
    );
    let nonzeros = HighsInt::try_from(a.nnz()).ok()?;
    // `A x = q` for the equalities, `A x >= q` for the rest.
    let mut row_upper = problem.rhs.clone();
    row_upper[problem.num_equalities..].fill(f64::INFINITY);
    // SAFETY: `model` holds a live HiGHS instance. `can_be_given` has checked that the vectors
    // have the lengths the counts say, which is all HiGHS reads, and it copies what it keeps. It
    // checks the row pointers and the column indices itself.
    let status = unsafe {
        Highs_passLp(
            model.as_mut_ptr(),
            n,
            m,
            nonzeros,
            MATRIX_FORMAT_ROW_WISE,
            OBJECTIVE_SENSE_MINIMIZE,
            problem.objective_offset,
            problem.objective.as_ptr(),
            problem.lower.as_ptr(),
            problem.upper.as_ptr(),
            problem.rhs.as_ptr(),
            row_upper.as_ptr(),
            starts.as_ptr(),
            columns.as_ptr(),
            a.values.as_ptr(),
        )
    };
    (status != STATUS_ERROR).then_some(())
}

fn indices(from: &[usize]) -> Option<Vec<HighsInt>> {
    from.iter().map(|&i| HighsInt::try_from(i).ok()).collect()
}

/// The parts fit one another, every number that has to be finite is, and there is no coefficient
/// that HiGHS would drop. The fields of a problem are public, so nothing else vouches for this.
fn can_be_given(problem: &LpProblem) -> bool {
    let a = &problem.constraint_matrix;
    let (n, m) = (problem.num_variables(), problem.num_constraints());
    let fits = a.cols == n
        && a.rows == m
        && problem.lower.len() == n
        && problem.upper.len() == n
        && problem.num_equalities <= m
        && a.row_ptr.len() == m + 1
        && a.col_indices.len() == a.values.len();
    let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
    fits && problem.objective_offset.is_finite()
        && finite(&problem.objective)
        && finite(&problem.rhs)
        && a.values
            .iter()
            .all(|v| v.is_finite() && (*v == 0.0 || v.abs() > DROPPED))
        && problem.lower.iter().zip(&problem.upper).all(|(l, u)| {
            !l.is_nan() && !u.is_nan() && *l != f64::INFINITY && *u != f64::NEG_INFINITY
        })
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
