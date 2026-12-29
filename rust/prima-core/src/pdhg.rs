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
use crate::halpern::HalpernSolve;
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

/// How the iterates of PDHG are accelerated.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PdhgMethod {
    /// An adaptive step, and restarts at the current iterate or the average, whichever is better:
    /// the method of PDLP.
    #[default]
    Average,
    /// A constant step reflected and drawn back to the last restart point, which needs no
    /// average.
    ///
    /// On real models it took about half the iterations of [`Average`](Self::Average), and an
    /// iteration costs no more; on some it takes longer. Newer and less tried. It follows its own
    /// restart and weight rules: of the restart parameters it reads
    /// `restart_artificial_fraction`, and it does not read `primal_weight_smoothing`. Of a
    /// [`WarmStart`] it reads the point, and neither the step size nor the weight.
    Halpern,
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
    /// Which form of the method to run. Presolve, mixed precision, branch-and-bound and the
    /// modelling layer pass it on.
    pub method: PdhgMethod,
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
            method: PdhgMethod::Average,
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
    run(
        Base::new(problem, params, kernels, scaled, cancelled),
        warm_start,
    )
}

/// As [`solve_with`], with the equilibration derived beforehand from the same matrix.
pub(crate) fn solve_planned(
    problem: &LpProblem,
    params: &PdhgParams,
    plan: &scaling::ScalingPlan,
    warm_start: Option<&WarmStart>,
) -> LpSolution {
    params.validate();
    let scaled = plan.apply_to(problem);
    run(
        Base::new(problem, params, &F64Kernels, scaled, &|| false),
        warm_start,
    )
}

fn run(base: Base, warm_start: Option<&WarmStart>) -> LpSolution {
    match base.params.method {
        PdhgMethod::Average => Solve::new(base, warm_start).run(),
        PdhgMethod::Halpern => HalpernSolve::new(base, warm_start).run(),
    }
}

/// Accepted steps before the step size is taken regardless of the curvature limit.
const MAX_STEP_TRIALS: usize = 60;

/// What the methods of [`PdhgMethod`] have in common, as Scala's `PdhgSolve`: the equilibrated
/// problem on the backend, where to start, and the evaluation of an iterate against the problem
/// as it was given.
pub(crate) struct Base<'a> {
    pub(crate) problem: &'a LpProblem,
    pub(crate) params: &'a PdhgParams,
    pub(crate) cancelled: &'a dyn Fn() -> bool,
    /// The backend, and the problem's data as it holds them: the scaled matrix and its
    /// transpose, the cost, right-hand side and box. Host-side work -- the step-size rule,
    /// the KKT evaluation, unscaling -- reads `scaled` in full precision.
    pub(crate) k: &'a dyn Kernels,
    pub(crate) matrix: SparseMatrix,
    pub(crate) matrix_t: SparseMatrix,
    pub(crate) cost: Vec<f64>,
    pub(crate) rhs: Vec<f64>,
    pub(crate) lower: Vec<f64>,
    pub(crate) upper: Vec<f64>,
    pub(crate) scaled: ScaledProblem,
    rhs_norm: f64,
    objective_norm: f64,
    pub(crate) n: usize,
    pub(crate) m: usize,
    pub(crate) n_eq: usize,

    // The iterate last evaluated, in original coordinates.
    host_x: Vec<f64>,
    host_y: Vec<f64>,
    host_kx: Vec<f64>,
    host_kty: Vec<f64>,
    /// The original matrix's column and row norms, which the certificate tests scale by: of
    /// the matrix alone, so computed once here rather than at every checkpoint.
    column_norms: Vec<f64>,
    row_norms: Vec<f64>,
    start: Instant,
}

impl<'a> Base<'a> {
    fn new(
        problem: &'a LpProblem,
        params: &'a PdhgParams,
        k: &'a dyn Kernels,
        scaled: ScaledProblem,
        cancelled: &'a dyn Fn() -> bool,
    ) -> Self {
        let n = problem.num_variables();
        let m = problem.num_constraints();
        let sp = &scaled.problem;
        Base {
            problem,
            params,
            cancelled,
            k,
            matrix: k.upload_matrix(&sp.constraint_matrix),
            matrix_t: k.upload_matrix(&sp.constraint_matrix.transpose()),
            cost: k.upload(&sp.objective),
            rhs: k.upload(&sp.rhs),
            lower: k.upload(&sp.lower),
            upper: k.upload(&sp.upper),
            rhs_norm: kkt::norm2(&problem.rhs),
            objective_norm: kkt::norm2(&problem.objective),
            n,
            m,
            n_eq: problem.num_equalities,
            host_x: vec![0.0; n],
            host_y: vec![0.0; m],
            host_kx: vec![0.0; m],
            host_kty: vec![0.0; n],
            column_norms: problem.constraint_matrix.column_norms(),
            row_norms: problem.constraint_matrix.row_norms(),
            scaled,
            start: Instant::now(),
        }
    }

    /// Zero projected into the box, or the warm start scaled in and projected.
    pub(crate) fn start_primal(&self, warm_start: Option<&WarmStart>) -> Vec<f64> {
        let mut start = match warm_start {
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
        for (v, (&l, &u)) in start.iter_mut().zip(sp.lower.iter().zip(&sp.upper)) {
            *v = if *v < l {
                l
            } else if *v > u {
                u
            } else {
                *v
            };
        }
        start
    }

    /// Zero, or the warm start scaled in and put back in the cone.
    pub(crate) fn start_dual(&self, warm_start: Option<&WarmStart>) -> Vec<f64> {
        let Some(ws) = warm_start else {
            return vec![0.0; self.m];
        };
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
        (0..self.m)
            .map(|r| {
                let v = ws.dual[r] / self.scaled.row_scale[r];
                if r >= self.n_eq && v < 0.0 { 0.0 } else { v }
            })
            .collect()
    }

    /// Copy an iterate and its products to the host buffers in original coordinates and evaluate
    /// it against the original problem.
    pub(crate) fn evaluate(&mut self, x: &[f64], y: &[f64], kx: &[f64], kty: &[f64]) -> KktError {
        for i in 0..self.n {
            self.host_x[i] = x[i] * self.scaled.col_scale[i];
            self.host_kty[i] = kty[i] / self.scaled.col_scale[i];
        }
        for r in 0..self.m {
            self.host_y[r] = y[r] * self.scaled.row_scale[r];
            self.host_kx[r] = kx[r] / self.scaled.row_scale[r];
        }
        self.evaluate_host()
    }

    fn evaluate_host(&self) -> KktError {
        kkt::evaluate_with(
            self.problem,
            &self.host_x,
            &self.host_y,
            &self.host_kx,
            &self.host_kty,
        )
    }

    /// Whether what is in the host buffers is a certificate.
    ///
    /// Products computed in float32 are off by about 1e-7 of their terms, which can make a
    /// shortfall look like none. So what passes on them is tested again on products computed
    /// here in double precision (oluies/prima#90), at a tolerance float32 iterates can meet.
    pub(crate) fn classify(&self) -> Option<SolveStatus> {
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

    /// The verdict on the direction in the host buffers, and its evaluation, with its products
    /// computed from it in the problem's own units and in double precision.
    pub(crate) fn confirmed(&mut self) -> Option<(SolveStatus, KktError)> {
        let a = &self.problem.constraint_matrix;
        a.multiply_into(&self.host_x, &mut self.host_kx);
        a.transpose()
            .multiply_into(&self.host_y, &mut self.host_kty);
        self.classify().map(|status| (status, self.evaluate_host()))
    }

    pub(crate) fn converged(&self, error: &KktError) -> bool {
        kkt::convergence(
            *error,
            self.rhs_norm,
            self.objective_norm,
            self.params.eps_abs,
            self.params.eps_rel,
        )
        .converged()
    }

    pub(crate) fn timed_out(&self) -> bool {
        self.params
            .time_limit_millis
            .is_some_and(|limit| self.start.elapsed().as_millis() as u64 >= limit)
    }

    /// The host buffers already hold the iterate this status refers to, in original
    /// coordinates, because every terminal path evaluates last.
    pub(crate) fn finish(
        self,
        status: SolveStatus,
        error: KktError,
        iterations: usize,
        restarts: usize,
        final_step_size: f64,
        final_primal_weight: f64,
    ) -> LpSolution {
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
            iterations,
            restarts,
            solve_time_millis: self.start.elapsed().as_millis() as u64,
            kkt: error,
            final_step_size,
            final_primal_weight,
        }
    }
}

/// One solve by [`PdhgMethod::Average`].
struct Solve<'a> {
    base: Base<'a>,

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

    step_size: f64,
    primal_weight: f64,
    weight_sum: f64,
    iteration: usize,
    restarts: usize,
    last_restart_it: usize,
    error_at_restart: f64,
    last_candidate: f64,
}

impl<'a> Solve<'a> {
    fn new(base: Base<'a>, warm_start: Option<&WarmStart>) -> Self {
        let (n, m) = (base.n, base.m);
        let mut s = Solve {
            base,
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
            step_size: 0.0,
            primal_weight: 1.0,
            weight_sum: 0.0,
            iteration: 0,
            restarts: 0,
            last_restart_it: 0,
            error_at_restart: f64::INFINITY,
            last_candidate: f64::INFINITY,
        };
        s.initialise(warm_start);
        s
    }

    fn initialise(&mut self, warm_start: Option<&WarmStart>) {
        // PDHG is stable only while `eta ||K||_2 <= 1`, so the first step comes from an upper
        // bound on the spectral norm; the adaptive rule grows it from there.
        let bound = self
            .base
            .scaled
            .problem
            .constraint_matrix
            .spectral_norm_bound();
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
        let c_norm = kkt::norm2(&self.base.scaled.problem.objective);
        let q_norm = kkt::norm2(&self.base.scaled.problem.rhs);
        self.primal_weight =
            warm_start
                .and_then(|w| w.primal_weight)
                .unwrap_or(if c_norm > 0.0 && q_norm > 0.0 {
                    c_norm / q_norm
                } else {
                    1.0
                });

        self.x = self.base.k.upload(&self.base.start_primal(warm_start));
        self.y = self.base.k.upload(&self.base.start_dual(warm_start));
        self.base.k.spmv(&self.base.matrix, &self.x, &mut self.kx);
        self.base
            .k
            .spmv(&self.base.matrix_t, &self.y, &mut self.kty);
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
        if self.base.converged(&initial) {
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
                self.base.k.spmv(&self.base.matrix, &self.x, &mut self.kx);
                let error = self.evaluate_current();
                let status = if self.base.converged(&error) {
                    SolveStatus::Optimal
                } else {
                    SolveStatus::NumericalError
                };
                outcome = Some((status, error));
            } else if self
                .iteration
                .is_multiple_of(self.base.params.evaluation_frequency)
            {
                outcome = self.checkpoint();
                if outcome.is_none() {
                    if (self.base.cancelled)() {
                        outcome = Some((SolveStatus::Interrupted, self.evaluate_current()));
                    } else if self.base.timed_out() {
                        outcome = Some((SolveStatus::TimeLimit, self.evaluate_current()));
                    }
                }
            }
            if outcome.is_none() && self.iteration >= self.base.params.max_iterations {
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
            let k = self.base.k;
            k.primal_step(
                &self.x,
                &self.kty,
                &self.base.cost,
                &self.base.lower,
                &self.base.upper,
                tau,
                &mut self.x_next,
            );
            // Extrapolate the primal before the dual sees it.
            k.axpby(2.0, &self.x_next, -1.0, &self.x, &mut self.x_bar);
            k.spmv(&self.base.matrix, &self.x_bar, &mut self.kx_bar);
            k.dual_step(
                &self.y,
                &self.kx_bar,
                &self.base.rhs,
                sigma,
                self.base.n_eq,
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
                k.spmv(&self.base.matrix_t, &self.y, &mut self.kty);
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
        let k = self.base.k;
        k.axpby_into(weight, &self.x, 1.0, &mut self.sum_x);
        k.axpby_into(weight, &self.y, 1.0, &mut self.sum_y);
        k.axpby_into(weight, &self.kx, 1.0, &mut self.sum_kx);
        k.axpby_into(weight, &self.kty, 1.0, &mut self.sum_kty);
    }

    fn checkpoint(&mut self) -> Option<(SolveStatus, KktError)> {
        // Recompute K x rather than trust the incremental update's accumulated rounding.
        self.base.k.spmv(&self.base.matrix, &self.x, &mut self.kx);
        let current = self.evaluate_current();
        if self.base.converged(&current) {
            return Some((SolveStatus::Optimal, current));
        }
        if let Some(status) = self.base.classify() {
            return Some((status, current));
        }
        let current_error = current.weighted(self.primal_weight);
        let average = (self.weight_sum > 0.0).then(|| self.evaluate_average());
        if let Some(avg) = average
            && self.base.converged(&avg)
        {
            return Some((SolveStatus::Optimal, avg));
        }
        // The average is tested for a certificate too, as in Scala's `Pdhg.checkpoint` (see the
        // note there, and #27): the current iterate can orbit the Farkas ray while the average
        // settles on it. `evaluate_average` has just left the average in the host buffers, so
        // `classify` reads it and `finish` returns it as the certificate.
        if let Some(avg) = average
            && let Some(status) = self.base.classify()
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
        let k = self.base.k;
        k.scale(inv, &self.sum_x, &mut self.avg_x);
        k.scale(inv, &self.sum_y, &mut self.avg_y);
        k.scale(inv, &self.sum_kx, &mut self.avg_kx);
        k.scale(inv, &self.sum_kty, &mut self.avg_kty);
        self.base
            .evaluate(&self.avg_x, &self.avg_y, &self.avg_kx, &self.avg_kty)
    }

    fn evaluate_current(&mut self) -> KktError {
        self.base.evaluate(&self.x, &self.y, &self.kx, &self.kty)
    }

    fn finish(self, status: SolveStatus, error: KktError) -> LpSolution {
        self.base.finish(
            status,
            error,
            self.iteration,
            self.restarts,
            self.step_size,
            self.primal_weight,
        )
    }

    fn should_restart(&self, candidate: f64) -> bool {
        let p = self.base.params;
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
        let k = self.base.k;
        k.axpby(1.0, &self.x, -1.0, &self.x_restart, &mut self.dx);
        k.axpby(1.0, &self.y, -1.0, &self.y_restart, &mut self.dy);
        let primal_moved = k.squared_norm(&self.dx).sqrt();
        let dual_moved = k.squared_norm(&self.dy).sqrt();
        if primal_moved > 0.0 && dual_moved > 0.0 {
            let theta = self.base.params.primal_weight_smoothing;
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
