//! Mixed-precision PDHG, ported from the Scala `MixedPrecision`: a cheap pass on a backend
//! without double precision, then a double-precision refinement warm-started from it.
//!
//! A first-order method is a good fit for this, because it does not need an accurate answer
//! from the device -- only a good starting point. Single precision carries about seven
//! digits, so the device pass is run to a loose tolerance (1e-5 by default) and the CPU
//! finishes it. On a backend that supports double precision the device pass is skipped and
//! this is an ordinary solve.
//!
//! Every decision follows the Scala one: the tolerances and limits of the reduced pass, the
//! split of a time limit between the passes, re-testing a device certificate in full
//! precision before trusting it, and a cold refinement when the device pass diverged.

use crate::certificates;
use crate::kernels::{F64Kernels, Kernels};
use crate::pdhg::{self, LpSolution, PdhgParams, SolveStatus, WarmStart};
use crate::problem::LpProblem;
use crate::reproducible::max;

/// How the two passes divide the work.
#[derive(Clone, Debug, PartialEq)]
pub struct MixedParams {
    /// Tolerance for the reduced-precision pass. Asking float32 for much below 1e-5 chases
    /// noise the refinement would redo anyway.
    pub reduced_tolerance: f64,
    /// Iteration ceiling for the reduced-precision pass.
    pub reduced_max_iterations: usize,
    /// Refine even when the reduced pass reported a conclusive status.
    pub always_refine: bool,
    /// Share of a caller's time limit given to the reduced pass, in (0, 1).
    pub reduced_time_share: f64,
}

impl Default for MixedParams {
    fn default() -> Self {
        MixedParams {
            reduced_tolerance: 1e-5,
            reduced_max_iterations: 20_000,
            always_refine: false,
            reduced_time_share: 0.5,
        }
    }
}

impl MixedParams {
    /// The first thing wrong with the parameters.
    pub fn check(&self) -> Result<(), String> {
        // NaN fails this too, as Scala's `require(reducedTolerance > 0.0)` does.
        if self.reduced_tolerance.is_nan() || self.reduced_tolerance <= 0.0 {
            return Err(format!(
                "reduced_tolerance must be positive, got {}",
                self.reduced_tolerance
            ));
        }
        if self.reduced_max_iterations == 0 {
            return Err("reduced_max_iterations must be positive".into());
        }
        let share = self.reduced_time_share;
        if share.is_nan() || share <= 0.0 || share >= 1.0 {
            return Err(format!(
                "reduced_time_share must lie in (0, 1), got {}",
                self.reduced_time_share
            ));
        }
        Ok(())
    }
}

/// Both passes' outcome, so the cost of each is visible.
#[derive(Clone, Debug, PartialEq)]
pub struct MixedResult {
    pub solution: LpSolution,
    pub reduced_iterations: usize,
    pub reduced_restarts: usize,
    pub reduced_millis: u64,
    pub refinement_iterations: usize,
    pub refinement_millis: u64,
    pub refined: bool,
}

impl MixedResult {
    pub fn total_iterations(&self) -> usize {
        self.reduced_iterations + self.refinement_iterations
    }
}

/// Run the reduced-precision pass on `device`, then refine in double precision.
///
/// # Panics
/// On invalid parameters, as [`pdhg::solve`] does.
pub fn solve(
    problem: &LpProblem,
    params: &PdhgParams,
    device: &dyn Kernels,
    mixed: &MixedParams,
    cancelled: &dyn Fn() -> bool,
) -> MixedResult {
    if let Err(e) = mixed.check() {
        panic!("{e}");
    }
    if device.supports_float64() {
        let solution = pdhg::solve_on(problem, params, device, None, cancelled);
        return MixedResult {
            reduced_iterations: 0,
            reduced_restarts: 0,
            reduced_millis: 0,
            refinement_iterations: solution.iterations,
            refinement_millis: solution.solve_time_millis,
            refined: false,
            solution,
        };
    }

    let reduced_params = PdhgParams {
        eps_abs: max(params.eps_abs, mixed.reduced_tolerance),
        eps_rel: max(params.eps_rel, mixed.reduced_tolerance),
        max_iterations: params.max_iterations.min(mixed.reduced_max_iterations),
        // A time limit is for the whole solve, not each pass.
        time_limit_millis: params.time_limit_millis.map(|limit| {
            let share = (limit as f64 * mixed.reduced_time_share) as u64;
            share.max(1)
        }),
        // Certificate residuals from float32 products carry ~1e-7 relative noise; held to
        // the caller's 1e-8 no certificate could ever pass on the device.
        infeasibility_tolerance: max(params.infeasibility_tolerance, mixed.reduced_tolerance),
        ..params.clone()
    };
    let reduced = pdhg::solve_on(problem, &reduced_params, device, None, cancelled);

    // A device certificate was established at the loosened tolerance from float32 products,
    // so it is re-tested here in double precision at the caller's own before it is trusted.
    let certificate_holds = matches!(
        reduced.status,
        SolveStatus::PrimalInfeasible | SolveStatus::DualInfeasible
    ) && certificates::classify(
        problem,
        &reduced.primal,
        &reduced.dual,
        params.infeasibility_tolerance,
        None,
        None,
    ) == Some(reduced.status);

    if !mixed.always_refine && certificate_holds {
        return MixedResult {
            reduced_iterations: reduced.iterations,
            reduced_restarts: reduced.restarts,
            reduced_millis: reduced.solve_time_millis,
            refinement_iterations: 0,
            refinement_millis: 0,
            refined: false,
            solution: reduced,
        };
    }

    let refinement_params = PdhgParams {
        time_limit_millis: params
            .time_limit_millis
            .map(|limit| limit.saturating_sub(reduced.solve_time_millis).max(1)),
        ..params.clone()
    };
    // A diverged float32 pass leaves infinities behind; there is then nothing to start from,
    // and the refinement runs cold rather than refusing the warm start with a panic.
    let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
    let warm = (finite(&reduced.primal) && finite(&reduced.dual))
        .then(|| WarmStart::from_solution(&reduced));
    let refined = pdhg::solve_on(
        problem,
        &refinement_params,
        &F64Kernels,
        warm.as_ref(),
        cancelled,
    );
    MixedResult {
        reduced_iterations: reduced.iterations,
        reduced_restarts: reduced.restarts,
        reduced_millis: reduced.solve_time_millis,
        refinement_iterations: refined.iterations,
        refinement_millis: refined.solve_time_millis,
        refined: true,
        solution: refined,
    }
}
