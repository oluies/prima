//! Restarted primal-dual hybrid gradient (PDLP-style), ported from the Scala `Pdhg`.
//!
//! Each piece follows its Scala counterpart in order, so the two take the same path through
//! the same problem: diagonal scaling first, then projected PDHG steps with an adaptive step
//! size, step-size-weighted averages over each restart period, a check every
//! `evaluation_frequency` iterations for convergence, infeasibility and whether to restart from
//! the current point or the average, and a primal weight rebalanced at each restart. Termination
//! is judged on the original problem, not the scaled one.

use crate::clock::Instant;

use crate::certificates;
use crate::kernels::{F64Kernels, Kernels};
use crate::kkt::{self, KktError};
use crate::problem::LpProblem;
use crate::reproducible::{min, pow};
use crate::scaling::{self, ScaledProblem, ScalingParams};
use crate::sparse::SparseMatrix;

/// The least tolerance a certificate from a float32 backend is held to.
const FLOAT32_TOLERANCE: f64 = 1e-6;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolveStatus {
    Optimal,
    PrimalInfeasible,
    DualInfeasible,
    IterationLimit,
    TimeLimit,
    NumericalError,
    /// The caller asked the solve to stop before it reached any conclusion.
    Interrupted,
}

impl SolveStatus {
    /// The name the Scala enum gives it, which the fixtures record.
    pub fn name(&self) -> &'static str {
        match self {
            SolveStatus::Optimal => "Optimal",
            SolveStatus::PrimalInfeasible => "PrimalInfeasible",
            SolveStatus::DualInfeasible => "DualInfeasible",
            SolveStatus::IterationLimit => "IterationLimit",
            SolveStatus::TimeLimit => "TimeLimit",
            SolveStatus::NumericalError => "NumericalError",
            SolveStatus::Interrupted => "Interrupted",
        }
    }

    /// Whether the status settles the problem, as Scala's `isConclusive`: an optimum or a
    /// certificate, as against a limit, a numerical failure or a cancellation.
    pub fn is_conclusive(&self) -> bool {
        matches!(
            self,
            SolveStatus::Optimal | SolveStatus::PrimalInfeasible | SolveStatus::DualInfeasible
        )
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct PdhgParams {
    pub eps_abs: f64,
    pub eps_rel: f64,
    pub max_iterations: usize,
    pub time_limit_millis: Option<u64>,
    pub evaluation_frequency: usize,
    pub scaling: ScalingParams,
    pub infeasibility_tolerance: f64,
    pub restart_sufficient_reduction: f64,
    pub restart_necessary_reduction: f64,
    pub restart_artificial_fraction: f64,
    pub primal_weight_smoothing: f64,
}

impl Default for PdhgParams {
    fn default() -> Self {
        PdhgParams {
            eps_abs: 1e-8,
            eps_rel: 1e-8,
            max_iterations: 100_000,
            time_limit_millis: None,
            evaluation_frequency: 64,
            scaling: ScalingParams::default(),
            infeasibility_tolerance: 1e-8,
            restart_sufficient_reduction: 0.2,
            restart_necessary_reduction: 0.8,
            restart_artificial_fraction: 0.36,
            primal_weight_smoothing: 0.5,
        }
    }
}

impl PdhgParams {
    /// Check the parameters, as the Scala case class does on construction.
    ///
    /// # Panics
    /// With the first problem [`check`](Self::check) finds.
    pub fn validate(&self) {
        if let Err(e) = self.check() {
            panic!("{e}");
        }
    }

    /// The first thing wrong with the parameters, for a caller that reports rather than panics.
    pub fn check(&self) -> Result<(), String> {
        let fail = |ok: bool, msg: String| if ok { Ok(()) } else { Err(msg) };
        fail(
            self.eps_abs >= 0.0,
            format!("eps_abs must be non-negative, got {}", self.eps_abs),
        )?;
        fail(
            self.eps_rel >= 0.0,
            format!("eps_rel must be non-negative, got {}", self.eps_rel),
        )?;
        fail(
            self.max_iterations > 0,
            "max_iterations must be positive".into(),
        )?;
        fail(
            self.evaluation_frequency > 0,
            "evaluation_frequency must be positive".into(),
        )?;
        fail(
            (0.0..=1.0).contains(&self.primal_weight_smoothing),
            format!(
                "primal_weight_smoothing must lie in [0, 1], got {}",
                self.primal_weight_smoothing
            ),
        )?;
        fail(
            self.restart_sufficient_reduction > 0.0
                && self.restart_sufficient_reduction <= self.restart_necessary_reduction,
            "restart_sufficient_reduction must be positive and no greater than restart_necessary_reduction".into(),
        )?;
        fail(
            self.restart_artificial_fraction > 0.0 && self.restart_artificial_fraction <= 1.0,
            format!(
                "restart_artificial_fraction must lie in (0, 1], got {}",
                self.restart_artificial_fraction
            ),
        )?;
        fail(
            self.infeasibility_tolerance >= 0.0,
            "infeasibility_tolerance must be non-negative".into(),
        )
    }
}

/// A starting point in the caller's coordinates, optionally with the step size and primal
/// weight a previous solve ended on.
#[derive(Clone, Debug, PartialEq)]
pub struct WarmStart {
    pub primal: Vec<f64>,
    pub dual: Vec<f64>,
    pub step_size: Option<f64>,
    pub primal_weight: Option<f64>,
}

impl WarmStart {
    /// From a previous solution. Refuses one whose vectors are not finite.
    pub fn from_solution(solution: &LpSolution) -> Self {
        assert!(
            solution.primal.iter().all(|v| v.is_finite()),
            "warm start rejected: the source solution's primal vector is not finite"
        );
        assert!(
            solution.dual.iter().all(|v| v.is_finite()),
            "warm start rejected: the source solution has no usable dual vector"
        );
        let positive = |v: f64| (v.is_finite() && v > 0.0).then_some(v);
        WarmStart {
            primal: solution.primal.clone(),
            dual: solution.dual.clone(),
            step_size: positive(solution.final_step_size),
            primal_weight: positive(solution.final_primal_weight),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct LpSolution {
    pub status: SolveStatus,
    pub primal: Vec<f64>,
    pub dual: Vec<f64>,
    pub reduced_costs: Vec<f64>,
    pub objective_value: f64,
    pub dual_objective_value: f64,
    pub iterations: usize,
    pub restarts: usize,
    pub solve_time_millis: u64,
    pub kkt: KktError,
    pub final_step_size: f64,
    pub final_primal_weight: f64,
}

/// Solve `problem` with `params`, starting from zero.
pub fn solve(problem: &LpProblem, params: &PdhgParams) -> LpSolution {
    solve_with(problem, params, None, &|| false)
}

/// Solve with an optional warm start and a cancellation flag, read at each checkpoint.
pub fn solve_with(
    problem: &LpProblem,
    params: &PdhgParams,
    warm_start: Option<&WarmStart>,
    cancelled: &dyn Fn() -> bool,
) -> LpSolution {
    solve_on(problem, params, &F64Kernels, warm_start, cancelled)
}

/// Solve on a given kernel backend, as the Scala `Pdhg.solveWith` does: [`F64Kernels`] is
/// the reference every other entry point uses; [`crate::kernels::F32Kernels`] runs the
/// iteration in single precision, as [`crate::mixed_precision`] does for its first pass.
pub fn solve_on(
    problem: &LpProblem,
    params: &PdhgParams,
    kernels: &dyn Kernels,
    warm_start: Option<&WarmStart>,
    cancelled: &dyn Fn() -> bool,
) -> LpSolution {
    params.validate();
    let scaled = scaling::scale(problem, &params.scaling);
    Solve::new(problem, params, kernels, scaled, warm_start, cancelled).run()
}

/// As [`solve_with`], with the equilibration derived beforehand from the same matrix.
pub(crate) fn solve_planned(
    problem: &LpProblem,
    params: &PdhgParams,
    plan: &scaling::ScalingPlan,
    warm_start: Option<&WarmStart>,
) -> LpSolution {
    params.validate();
    Solve::new(
        problem,
        params,
        &F64Kernels,
        plan.apply_to(problem),
        warm_start,
        &|| false,
    )
    .run()
}

/// Accepted steps before the step size is taken regardless of the curvature limit.
const MAX_STEP_TRIALS: usize = 60;

struct Solve<'a> {
    problem: &'a LpProblem,
    params: &'a PdhgParams,
    cancelled: &'a dyn Fn() -> bool,
    /// The backend, and the problem's data as it holds them: the scaled matrix and its
    /// transpose, the cost, right-hand side and box. Host-side work -- the step-size rule,
    /// the KKT evaluation, unscaling -- reads `scaled` in full precision.
    k: &'a dyn Kernels,
    matrix: SparseMatrix,
    matrix_t: SparseMatrix,
    cost: Vec<f64>,
    rhs: Vec<f64>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    scaled: ScaledProblem,
    rhs_norm: f64,
    objective_norm: f64,
    n: usize,
    m: usize,
    n_eq: usize,

    x: Vec<f64>,
    y: Vec<f64>,
    kx: Vec<f64>,
    kty: Vec<f64>,
    x_next: Vec<f64>,
    y_next: Vec<f64>,
    x_bar: Vec<f64>,
    kx_bar: Vec<f64>,
    dx: Vec<f64>,
    dy: Vec<f64>,
    kdx: Vec<f64>,

    sum_x: Vec<f64>,
    sum_y: Vec<f64>,
    sum_kx: Vec<f64>,
    sum_kty: Vec<f64>,
    avg_x: Vec<f64>,
    avg_y: Vec<f64>,
    avg_kx: Vec<f64>,
    avg_kty: Vec<f64>,

    x_restart: Vec<f64>,
    y_restart: Vec<f64>,

    host_x: Vec<f64>,
    host_y: Vec<f64>,
    host_kx: Vec<f64>,
    host_kty: Vec<f64>,
    /// The original matrix's column and row norms, which the certificate tests scale by: of
    /// the matrix alone, so computed once here rather than at every checkpoint.
    column_norms: Vec<f64>,
    row_norms: Vec<f64>,

    step_size: f64,
    primal_weight: f64,
    weight_sum: f64,
    iteration: usize,
    restarts: usize,
    last_restart_it: usize,
    error_at_restart: f64,
    last_candidate: f64,
    start: Instant,
}

impl<'a> Solve<'a> {
    fn new(
        problem: &'a LpProblem,
        params: &'a PdhgParams,
        k: &'a dyn Kernels,
        scaled: ScaledProblem,
        warm_start: Option<&WarmStart>,
        cancelled: &'a dyn Fn() -> bool,
    ) -> Self {
        let n = problem.num_variables();
        let m = problem.num_constraints();
        let sp = &scaled.problem;
        let matrix = k.upload_matrix(&sp.constraint_matrix);
        let matrix_t = k.upload_matrix(&sp.constraint_matrix.transpose());
        let (cost, rhs) = (k.upload(&sp.objective), k.upload(&sp.rhs));
        let (lower, upper) = (k.upload(&sp.lower), k.upload(&sp.upper));
        let mut s = Solve {
            problem,
            params,
            cancelled,
            k,
            matrix,
            cost,
            rhs,
            lower,
            upper,
            rhs_norm: kkt::norm2(&problem.rhs),
            objective_norm: kkt::norm2(&problem.objective),
            matrix_t,
            n,
            m,
            n_eq: problem.num_equalities,
            x: vec![0.0; n],
            y: vec![0.0; m],
            kx: vec![0.0; m],
            kty: vec![0.0; n],
            x_next: vec![0.0; n],
            y_next: vec![0.0; m],
            x_bar: vec![0.0; n],
            kx_bar: vec![0.0; m],
            dx: vec![0.0; n],
            dy: vec![0.0; m],
            kdx: vec![0.0; m],
            sum_x: vec![0.0; n],
            sum_y: vec![0.0; m],
            sum_kx: vec![0.0; m],
            sum_kty: vec![0.0; n],
            avg_x: vec![0.0; n],
            avg_y: vec![0.0; m],
            avg_kx: vec![0.0; m],
            avg_kty: vec![0.0; n],
            x_restart: vec![0.0; n],
            y_restart: vec![0.0; m],
            host_x: vec![0.0; n],
            host_y: vec![0.0; m],
            host_kx: vec![0.0; m],
            host_kty: vec![0.0; n],
            column_norms: problem.constraint_matrix.column_norms(),
            row_norms: problem.constraint_matrix.row_norms(),
            scaled,
            step_size: 0.0,
            primal_weight: 1.0,
            weight_sum: 0.0,
            iteration: 0,
            restarts: 0,
            last_restart_it: 0,
            error_at_restart: f64::INFINITY,
            last_candidate: f64::INFINITY,
            start: Instant::now(),
        };
        s.initialise(warm_start);
        s
    }

    fn sp(&self) -> &LpProblem {
        &self.scaled.problem
    }

    fn initialise(&mut self, warm_start: Option<&WarmStart>) {
        // PDHG is stable only while `eta ||K||_2 <= 1`, so the first step comes from an upper
        // bound on the spectral norm; the adaptive rule grows it from there.
        let bound = self.sp().constraint_matrix.spectral_norm_bound();
        // A hint that is given has to be usable, as in Scala's `Pdhg.initialise`: a zero step never
        // moves the iterates and a zero primal weight divides by zero in `step`.
        if let Some(ws) = warm_start {
            for (name, hint) in [
                ("step size", ws.step_size),
                ("primal weight", ws.primal_weight),
            ] {
                if let Some(v) = hint {
                    assert!(
                        v.is_finite() && v > 0.0,
                        "warm start {name} must be finite and positive, got {v}"
                    );
                }
            }
        }
        self.step_size = warm_start
            .and_then(|w| w.step_size)
            .unwrap_or(if bound > 0.0 { 1.0 / bound } else { 1.0 });
        let c_norm = kkt::norm2(&self.sp().objective);
        let q_norm = kkt::norm2(&self.sp().rhs);
        self.primal_weight =
            warm_start
                .and_then(|w| w.primal_weight)
                .unwrap_or(if c_norm > 0.0 && q_norm > 0.0 {
                    c_norm / q_norm
                } else {
                    1.0
                });

        // x starts at zero projected into the box, or at the warm start scaled in and
        // projected; y at zero, or the warm start scaled in and put back in the cone.
        let mut start_primal = match warm_start {
            Some(ws) => {
                assert_eq!(
                    ws.primal.len(),
                    self.n,
                    "warm start has {} primal entries, expected {}",
                    ws.primal.len(),
                    self.n
                );
                assert!(
                    ws.primal.iter().all(|v| v.is_finite()),
                    "warm start primal vector is not finite"
                );
                self.scaled.scale_primal(&ws.primal)
            }
            None => vec![0.0; self.n],
        };
        let sp = &self.scaled.problem;
        for (v, (&l, &u)) in start_primal.iter_mut().zip(sp.lower.iter().zip(&sp.upper)) {
            *v = if *v < l {
                l
            } else if *v > u {
                u
            } else {
                *v
            };
        }
        self.x = self.k.upload(&start_primal);
        if let Some(ws) = warm_start {
            assert_eq!(
                ws.dual.len(),
                self.m,
                "warm start has {} dual entries, expected {}",
                ws.dual.len(),
                self.m
            );
            assert!(
                ws.dual.iter().all(|v| v.is_finite()),
                "warm start dual vector is not finite"
            );
            let start_dual: Vec<f64> = (0..self.m)
                .map(|r| {
                    let v = ws.dual[r] / self.scaled.row_scale[r];
                    if r >= self.n_eq && v < 0.0 { 0.0 } else { v }
                })
                .collect();
            self.y = self.k.upload(&start_dual);
        }
        self.k.spmv(&self.matrix, &self.x, &mut self.kx);
        self.k.spmv(&self.matrix_t, &self.y, &mut self.kty);
        self.x_restart.copy_from_slice(&self.x);
        self.y_restart.copy_from_slice(&self.y);
        self.reset_averages();
    }

    fn reset_averages(&mut self) {
        self.weight_sum = 0.0;
        self.sum_x.fill(0.0);
        self.sum_kty.fill(0.0);
        self.sum_y.fill(0.0);
        self.sum_kx.fill(0.0);
    }

    fn run(mut self) -> LpSolution {
        let initial = self.evaluate_current();
        if self.converged(&initial) {
            return self.finish(SolveStatus::Optimal, initial);
        }
        self.error_at_restart = initial.weighted(self.primal_weight);
        let mut outcome: Option<(SolveStatus, KktError)> = None;
        while outcome.is_none() {
            let movement = self.step();
            self.iteration += 1;
            if movement == 0.0 {
                // A fixed point is a saddle point of the Lagrangian; whether it is optimal is
                // decided on a freshly computed `Kx`.
                self.k.spmv(&self.matrix, &self.x, &mut self.kx);
                let error = self.evaluate_current();
                let status = if self.converged(&error) {
                    SolveStatus::Optimal
                } else {
                    SolveStatus::NumericalError
                };
                outcome = Some((status, error));
            } else if self
                .iteration
                .is_multiple_of(self.params.evaluation_frequency)
            {
                outcome = self.checkpoint();
                if outcome.is_none() {
                    if (self.cancelled)() {
                        outcome = Some((SolveStatus::Interrupted, self.evaluate_current()));
                    } else if self.timed_out() {
                        outcome = Some((SolveStatus::TimeLimit, self.evaluate_current()));
                    }
                }
            }
            if outcome.is_none() && self.iteration >= self.params.max_iterations {
                outcome = Some((SolveStatus::IterationLimit, self.evaluate_current()));
            }
        }
        let (status, error) = outcome.unwrap();
        self.finish(status, error)
    }

    fn step(&mut self) -> f64 {
        let mut movement;
        let mut trials = 0;
        loop {
            trials += 1;
            let tau = self.step_size / self.primal_weight;
            let sigma = self.step_size * self.primal_weight;
            let k = self.k;
            k.primal_step(
                &self.x,
                &self.kty,
                &self.cost,
                &self.lower,
                &self.upper,
                tau,
                &mut self.x_next,
            );
            // Extrapolate the primal before the dual sees it.
            k.axpby(2.0, &self.x_next, -1.0, &self.x, &mut self.x_bar);
            k.spmv(&self.matrix, &self.x_bar, &mut self.kx_bar);
            k.dual_step(
                &self.y,
                &self.kx_bar,
                &self.rhs,
                sigma,
                self.n_eq,
                &mut self.y_next,
            );
            k.axpby(1.0, &self.x_next, -1.0, &self.x, &mut self.dx);
            k.axpby(1.0, &self.y_next, -1.0, &self.y, &mut self.dy);
            // K dx = (K xBar - K x) / 2, from the extrapolation: no extra sparse product.
            k.axpby(0.5, &self.kx_bar, -0.5, &self.kx, &mut self.kdx);
            // `||dx||^2`, `||dy||^2` and `dy' K dx` in one pass, each the number the separate
            // kernel returns; see `Kernels::squared_norms_and_dot`. The interaction is computed
            // even when the movement turns out to be zero, where it is not read.
            let (dx_sq, dy_sq, dy_kdx) = k.squared_norms_and_dot(&self.dx, &self.dy, &self.kdx);
            movement = 0.5 * (self.primal_weight * dx_sq + dy_sq / self.primal_weight);
            if movement == 0.0 {
                break;
            }
            let interaction = dy_kdx.abs();
            let limit = if interaction > 0.0 {
                movement / interaction
            } else {
                f64::INFINITY
            };
            // Converge towards the largest step the measured curvature allows, but never grow
            // faster than the cap, so one lucky iteration cannot blow the step size up.
            let t = (self.iteration + 1) as f64;
            let next_by_rule = (1.0 - pow(t, -0.3)) * limit;
            let next_by_cap = (1.0 + pow(t, -0.6)) * self.step_size;
            let proposed = min(next_by_rule, next_by_cap);
            let accepted = self.step_size <= limit || trials >= MAX_STEP_TRIALS;
            if accepted {
                // K xNext = (K xBar + K x) / 2, again from the extrapolation.
                k.axpby_into(0.5, &self.kx_bar, 0.5, &mut self.kx);
                self.x.copy_from_slice(&self.x_next);
                self.y.copy_from_slice(&self.y_next);
                k.spmv(&self.matrix_t, &self.y, &mut self.kty);
                self.accumulate(self.step_size);
            }
            if proposed.is_finite() && proposed > 0.0 {
                self.step_size = proposed;
            }
            if accepted {
                break;
            }
        }
        movement
    }

    fn accumulate(&mut self, weight: f64) {
        self.weight_sum += weight;
        let k = self.k;
        k.axpby_into(weight, &self.x, 1.0, &mut self.sum_x);
        k.axpby_into(weight, &self.y, 1.0, &mut self.sum_y);
        k.axpby_into(weight, &self.kx, 1.0, &mut self.sum_kx);
        k.axpby_into(weight, &self.kty, 1.0, &mut self.sum_kty);
    }

    /// Whether what is in the host buffers is a certificate.
    ///
    /// Products computed in float32 are off by about 1e-7 of their terms, which can make a
    /// shortfall look like none. So what passes on them is tested again on products computed
    /// here in double precision (oluies/prima#90), at a tolerance float32 iterates can meet.
    fn classify(&self) -> Option<SolveStatus> {
        let test = |tolerance: f64, kx: Option<&[f64]>, kty: Option<&[f64]>| {
            certificates::classify_with(
                self.problem,
                &self.host_x,
                &self.host_y,
                tolerance,
                kx,
                kty,
                &self.column_norms,
                &self.row_norms,
            )
        };
        let tolerance = self.params.infeasibility_tolerance;
        let found = test(tolerance, Some(&self.host_kx), Some(&self.host_kty))?;
        let holds = self.k.supports_float64()
            || test(tolerance.max(FLOAT32_TOLERANCE), None, None) == Some(found);
        holds.then_some(found)
    }

    fn checkpoint(&mut self) -> Option<(SolveStatus, KktError)> {
        // Recompute K x rather than trust the incremental update's accumulated rounding.
        self.k.spmv(&self.matrix, &self.x, &mut self.kx);
        let current = self.evaluate_current();
        if self.converged(&current) {
            return Some((SolveStatus::Optimal, current));
        }
        if let Some(status) = self.classify() {
            return Some((status, current));
        }
        let current_error = current.weighted(self.primal_weight);
        let average = (self.weight_sum > 0.0).then(|| self.evaluate_average());
        if let Some(avg) = average
            && self.converged(&avg)
        {
            return Some((SolveStatus::Optimal, avg));
        }
        // The average is tested for a certificate too, as in Scala's `Pdhg.checkpoint` (see the
        // note there, and #27): the current iterate can orbit the Farkas ray while the average
        // settles on it. `evaluate_average` has just left the average in the host buffers, so
        // `classify` reads it and `finish` returns it as the certificate.
        if let Some(avg) = average
            && let Some(status) = self.classify()
        {
            return Some((status, avg));
        }
        let average_error = average.map_or(f64::INFINITY, |a| a.weighted(self.primal_weight));
        let use_average = average_error < current_error;
        let candidate = min(current_error, average_error);
        if self.should_restart(candidate) {
            self.restart_at(use_average);
        } else {
            self.last_candidate = candidate;
        }
        None
    }

    fn evaluate_average(&mut self) -> KktError {
        let inv = 1.0 / self.weight_sum;
        let k = self.k;
        k.scale(inv, &self.sum_x, &mut self.avg_x);
        k.scale(inv, &self.sum_y, &mut self.avg_y);
        k.scale(inv, &self.sum_kx, &mut self.avg_kx);
        k.scale(inv, &self.sum_kty, &mut self.avg_kty);
        self.evaluate_vectors(true)
    }

    fn evaluate_current(&mut self) -> KktError {
        self.evaluate_vectors(false)
    }

    /// Copy the current (or average) iterate to the host buffers in original coordinates and
    /// evaluate it against the original problem.
    fn evaluate_vectors(&mut self, average: bool) -> KktError {
        let (x, y, kx, kty) = if average {
            (&self.avg_x, &self.avg_y, &self.avg_kx, &self.avg_kty)
        } else {
            (&self.x, &self.y, &self.kx, &self.kty)
        };
        for i in 0..self.n {
            self.host_x[i] = x[i] * self.scaled.col_scale[i];
            self.host_kty[i] = kty[i] / self.scaled.col_scale[i];
        }
        for r in 0..self.m {
            self.host_y[r] = y[r] * self.scaled.row_scale[r];
            self.host_kx[r] = kx[r] / self.scaled.row_scale[r];
        }
        kkt::evaluate_with(
            self.problem,
            &self.host_x,
            &self.host_y,
            &self.host_kx,
            &self.host_kty,
        )
    }

    fn converged(&self, error: &KktError) -> bool {
        kkt::convergence(
            *error,
            self.rhs_norm,
            self.objective_norm,
            self.params.eps_abs,
            self.params.eps_rel,
        )
        .converged()
    }

    fn should_restart(&self, candidate: f64) -> bool {
        let p = self.params;
        let sufficient = candidate <= p.restart_sufficient_reduction * self.error_at_restart;
        let necessary = candidate <= p.restart_necessary_reduction * self.error_at_restart
            && candidate > self.last_candidate;
        let artificial = (self.iteration - self.last_restart_it) as f64
            >= p.restart_artificial_fraction * self.iteration as f64;
        sufficient || necessary || artificial
    }

    fn restart_at(&mut self, use_average: bool) {
        if use_average {
            self.x.copy_from_slice(&self.avg_x);
            self.y.copy_from_slice(&self.avg_y);
            self.kx.copy_from_slice(&self.avg_kx);
            self.kty.copy_from_slice(&self.avg_kty);
        }
        let k = self.k;
        k.axpby(1.0, &self.x, -1.0, &self.x_restart, &mut self.dx);
        k.axpby(1.0, &self.y, -1.0, &self.y_restart, &mut self.dy);
        let primal_moved = k.squared_norm(&self.dx).sqrt();
        let dual_moved = k.squared_norm(&self.dy).sqrt();
        if primal_moved > 0.0 && dual_moved > 0.0 {
            let theta = self.params.primal_weight_smoothing;
            // A power mean of the measured ratio and the current weight, as the Scala solver
            // computes it: exp(theta ln a + (1 - theta) ln w) without a logarithm.
            let next = pow(dual_moved / primal_moved, theta) * pow(self.primal_weight, 1.0 - theta);
            if next.is_finite() && next > 0.0 {
                self.primal_weight = next;
            }
        }
        self.x_restart.copy_from_slice(&self.x);
        self.y_restart.copy_from_slice(&self.y);
        self.reset_averages();
        self.restarts += 1;
        self.last_restart_it = self.iteration;
        self.error_at_restart = self.evaluate_current().weighted(self.primal_weight);
        self.last_candidate = f64::INFINITY;
    }

    fn timed_out(&self) -> bool {
        self.params
            .time_limit_millis
            .is_some_and(|limit| self.start.elapsed().as_millis() as u64 >= limit)
    }

    /// The host buffers already hold the iterate this status refers to, in original
    /// coordinates, because every terminal path evaluates last.
    fn finish(self, status: SolveStatus, error: KktError) -> LpSolution {
        let reduced_costs = (0..self.n)
            .map(|i| self.problem.objective[i] - self.host_kty[i])
            .collect();
        LpSolution {
            status,
            primal: self.host_x,
            dual: self.host_y,
            reduced_costs,
            objective_value: error.primal_objective,
            dual_objective_value: error.dual_objective,
            iterations: self.iteration,
            restarts: self.restarts,
            solve_time_millis: self.start.elapsed().as_millis() as u64,
            kkt: error,
            final_step_size: self.step_size,
            final_primal_weight: self.primal_weight,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn check_reports_what_validate_would_panic_on() {
        assert!(PdhgParams::default().check().is_ok());
        let bad = PdhgParams {
            max_iterations: 0,
            ..PdhgParams::default()
        };
        assert_eq!(bad.check().unwrap_err(), "max_iterations must be positive");
        assert!(std::panic::catch_unwind(|| bad.validate()).is_err());
    }
}
