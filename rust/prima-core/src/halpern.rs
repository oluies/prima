//! Restarted Halpern PDHG, [`PdhgMethod::Halpern`](crate::PdhgMethod::Halpern), ported from the
//! Scala `HalpernSolve` operation for operation.
//!
//! With `T(z)` one step of primal-dual hybrid gradient from `z = (x, y)` and `z0` the point of the
//! last restart, the `k`-th iteration of a period is
//!
//! ```text
//! z := (k+1)/(k+2) (2 T(z) - z) + 1/(k+2) z0
//! ```
//!
//! a step taken twice as far as PDHG takes it, and drawn back to where the period began. Lu and
//! Yang, "Restarted Halpern PDHG for Linear Programming" (arXiv 2407.16144), show that it converges
//! linearly on a linear program without averaging. The restarts, the constant step and the rule for
//! the primal weight are those of cuPDLPx (arXiv 2507.14051), with its constants.
//!
//! What is judged and returned is `T(z)`, which is in its box and its cone; `z` is in neither.

use crate::kkt::{self, KktError};
use crate::pdhg::{Base, LpSolution, SolveStatus, WarmStart};
use crate::reproducible::{max, pow};

// cuPDLPx's constants, section 5 of the paper.
const STEP_FRACTION: f64 = 0.998;
const SUFFICIENT_REDUCTION: f64 = 0.2;
const NECESSARY_REDUCTION: f64 = 0.5;
const PROPORTIONAL_GAIN: f64 = 0.99;
const INTEGRAL_GAIN: f64 = 0.01;
const ERROR_DECAY: f64 = 0.3;

/// Well above rounding, and well below a way that matters; see [`HalpernSolve::restart`].
const LEAST_WAY: f64 = 1e-9;

/// The same for a float32 backend, whose rounding is about 1e-7 (oluies/prima#102).
const LEAST_WAY_FLOAT32: f64 = 1e-4;

pub(crate) struct HalpernSolve<'a> {
    base: Base<'a>,

    // The iterate `z`, and `K'y` for the next step.
    x: Vec<f64>,
    y: Vec<f64>,
    kty: Vec<f64>,

    // `T(z)` and, where it is evaluated, its products.
    xt: Vec<f64>,
    yt: Vec<f64>,
    kxt: Vec<f64>,
    ktyt: Vec<f64>,

    // `z0` and its products.
    x0: Vec<f64>,
    y0: Vec<f64>,
    kx0: Vec<f64>,
    kty0: Vec<f64>,

    x_bar: Vec<f64>,
    kx_bar: Vec<f64>,
    dx: Vec<f64>,
    dy: Vec<f64>,
    kdx: Vec<f64>,
    ktdy: Vec<f64>,

    step_size: f64,
    primal_weight: f64,
    /// The running product of the weight's past errors, each to a power that fades.
    past_errors: f64,
    iteration: usize,
    restarts: usize,
}

impl<'a> HalpernSolve<'a> {
    pub(crate) fn new(base: Base<'a>, warm_start: Option<&WarmStart>) -> Self {
        let (n, m) = (base.n, base.m);
        // The method converges for any constant step under `1 / ||K||`. The estimate comes from
        // below, and far nearer than the 0.2% this leaves.
        let norm = base.scaled.spectral_norm();
        let step_size = if norm > 0.0 {
            STEP_FRACTION / norm
        } else {
            1.0
        };
        // cuPDLPx divides the cost and the right-hand sides, bounds included, by these norms and
        // starts the weight at 1. Dividing them is a change of units, which comes to starting it
        // here.
        let sp = &base.scaled.problem;
        let finite = |v: &&f64| v.is_finite();
        let sides: Vec<f64> = (sp.rhs.iter())
            .chain(sp.lower.iter().filter(finite))
            .chain(sp.upper.iter().filter(finite))
            .copied()
            .collect();
        let primal_weight = (kkt::norm2(&sp.objective) + 1.0) / (kkt::norm2(&sides) + 1.0);
        HalpernSolve {
            x: base.k.upload(&base.start_primal(warm_start)),
            y: base.k.upload(&base.start_dual(warm_start)),
            kty: vec![0.0; n],
            xt: vec![0.0; n],
            yt: vec![0.0; m],
            kxt: vec![0.0; m],
            ktyt: vec![0.0; n],
            x0: vec![0.0; n],
            y0: vec![0.0; m],
            kx0: vec![0.0; m],
            kty0: vec![0.0; n],
            x_bar: vec![0.0; n],
            kx_bar: vec![0.0; m],
            dx: vec![0.0; n],
            dy: vec![0.0; m],
            kdx: vec![0.0; m],
            ktdy: vec![0.0; n],
            step_size,
            primal_weight,
            past_errors: 1.0,
            iteration: 0,
            restarts: 0,
            base,
        }
    }

    pub(crate) fn run(mut self) -> LpSolution {
        let k = self.base.k;
        k.spmv(&self.base.matrix, &self.x, &mut self.kx0);
        k.spmv(&self.base.matrix_t, &self.y, &mut self.kty);
        let initial = self.base.evaluate(&self.x, &self.y, &self.kx0, &self.kty);
        if self.base.converged(&initial) {
            return self.finish(SolveStatus::Optimal, initial);
        }
        self.x0.copy_from_slice(&self.x);
        self.y0.copy_from_slice(&self.y);
        self.kty0.copy_from_slice(&self.kty);

        let mut in_period = 0usize;
        let mut first_move = 0.0;
        let mut previous_move = f64::INFINITY;
        loop {
            self.step();
            self.iteration += 1;
            if in_period == 0 {
                // `K x` is at hand, `x` being `x0`, and `K dx = (K xBar - K x) / 2`.
                k.axpby(0.5, &self.kx_bar, -0.5, &self.kx0, &mut self.kdx);
                first_move = self.movement();
                previous_move = first_move;
            }

            let params = self.base.params;
            let last = self.iteration >= params.max_iterations;
            let mut restarting = false;
            if last || self.iteration.is_multiple_of(params.evaluation_frequency) {
                k.spmv(&self.base.matrix, &self.xt, &mut self.kxt);
                k.spmv(&self.base.matrix_t, &self.yt, &mut self.ktyt);
                if let Some((status, error)) = self.verdict(last) {
                    return self.finish(status, error);
                }
                // `K dx` again without a product: `K xBar = 2 K xT - K x`.
                k.axpby(1.0, &self.kx_bar, -1.0, &self.kxt, &mut self.kdx);
                let moved = self.movement();
                restarting = in_period > 0
                    && (moved <= SUFFICIENT_REDUCTION * first_move
                        || (moved <= NECESSARY_REDUCTION * first_move && moved > previous_move)
                        || in_period as f64
                            >= params.restart_artificial_fraction * self.iteration as f64);
                previous_move = moved;
            }

            if restarting {
                self.restart();
                in_period = 0;
            } else {
                let keep = (in_period as f64 + 1.0) / (in_period as f64 + 2.0);
                let back = 1.0 / (in_period as f64 + 2.0);
                k.axpby_into(2.0 * keep, &self.xt, -keep, &mut self.x);
                k.axpby_into(back, &self.x0, 1.0, &mut self.x);
                k.axpby_into(2.0 * keep, &self.yt, -keep, &mut self.y);
                k.axpby_into(back, &self.y0, 1.0, &mut self.y);
                k.spmv(&self.base.matrix_t, &self.y, &mut self.kty);
                in_period += 1;
            }
        }
    }

    /// `(xt, yt) := T(x, y)`.
    fn step(&mut self) {
        let b = &self.base;
        b.k.primal_step(
            &self.x,
            &self.kty,
            &b.cost,
            &b.lower,
            &b.upper,
            self.step_size / self.primal_weight,
            &mut self.xt,
        );
        b.k.axpby(2.0, &self.xt, -1.0, &self.x, &mut self.x_bar);
        b.k.spmv(&b.matrix, &self.x_bar, &mut self.kx_bar);
        b.k.dual_step(
            &self.y,
            &self.kx_bar,
            &b.rhs,
            self.step_size * self.primal_weight,
            b.n_eq,
            &mut self.yt,
        );
    }

    /// `||z - T(z)||` in the norm the method contracts in, given `K dx` for `dx = xt - x`:
    /// `w/s ||dx||^2 + 2 dy' K dx + ||dy||^2 / (s w)`, `s` being the step and `w` the primal
    /// weight. It is zero at a solution and only there, and never grows within a period.
    fn movement(&mut self) -> f64 {
        let k = self.base.k;
        k.axpby(1.0, &self.xt, -1.0, &self.x, &mut self.dx);
        k.axpby(1.0, &self.yt, -1.0, &self.y, &mut self.dy);
        let (dx_sq, dy_sq, dy_kdx) = k.squared_norms_and_dot(&self.dx, &self.dy, &self.kdx);
        let square = self.primal_weight / self.step_size * dx_sq
            + 2.0 * dy_kdx
            + dy_sq / (self.step_size * self.primal_weight);
        // Below zero only by rounding, the step being under `1 / ||K||`.
        max(0.0, square).sqrt()
    }

    /// How the solve ends, if `T(z)`, its products just computed, ends it.
    fn verdict(&mut self, last: bool) -> Option<(SolveStatus, KktError)> {
        let error = self
            .base
            .evaluate(&self.xt, &self.yt, &self.kxt, &self.ktyt);
        if self.base.converged(&error) {
            return Some((SolveStatus::Optimal, error));
        }
        if let Some(status) = self.base.classify() {
            return Some((status, error));
        }
        // On a problem without a solution the iterates run away along a certificate. How far they
        // have come since the restart points along it better than where they are. The evaluation
        // puts it where `classify` and `finish` read, so it is what is returned.
        let k = self.base.k;
        k.axpby(1.0, &self.xt, -1.0, &self.x0, &mut self.dx);
        k.axpby(1.0, &self.yt, -1.0, &self.y0, &mut self.dy);
        k.axpby(1.0, &self.kxt, -1.0, &self.kx0, &mut self.kdx);
        k.axpby(1.0, &self.ktyt, -1.0, &self.kty0, &mut self.ktdy);
        self.base
            .evaluate(&self.dx, &self.dy, &self.kdx, &self.ktdy);
        // Those products are differences of rounded ones, and once the solve has stalled nothing
        // but rounding. So they only say when to look: what decides is the products of the drift
        // itself.
        if self.base.classify().is_some()
            && let Some(ended) = self.base.confirmed()
        {
            return Some(ended);
        }
        let stop = if last {
            SolveStatus::IterationLimit
        } else if (self.base.cancelled)() {
            SolveStatus::Interrupted
        } else if self.base.timed_out() {
            SolveStatus::TimeLimit
        } else {
            return None;
        };
        // The point again, which the drift has replaced in the host's copy.
        let error = self
            .base
            .evaluate(&self.xt, &self.yt, &self.kxt, &self.ktyt);
        Some((stop, error))
    }

    /// Begin a period at `T(z)`, with the primal weight set by how far each block came in the last.
    ///
    /// The error is the weight times the ratio of the primal's way to the dual's, which is 1 when
    /// the two are balanced. This is cuPDLPx's rule for the logarithm of the weight, with its
    /// gains, written with powers: they are computed alike on every platform, see
    /// [`crate::reproducible`].
    ///
    /// A way counts as at least [`LEAST_WAY`] of the block's own size, or as none if the block has
    /// not moved at all, which leaves the weight as it is. Without that, where one block converges
    /// first, its way shrinks to rounding, the weight follows it there, and the other block never
    /// settles (oluies/prima#98).
    fn restart(&mut self) {
        let k = self.base.k;
        k.axpby(1.0, &self.xt, -1.0, &self.x0, &mut self.dx);
        k.axpby(1.0, &self.yt, -1.0, &self.y0, &mut self.dy);
        let least = if k.supports_float64() {
            LEAST_WAY
        } else {
            LEAST_WAY_FLOAT32
        };
        let way = |moved: &[f64], at: &[f64]| {
            let came = k.squared_norm(moved).sqrt();
            if came > 0.0 {
                max(came, least * k.squared_norm(at).sqrt())
            } else {
                0.0
            }
        };
        let error = self.primal_weight * way(&self.dx, &self.xt) / way(&self.dy, &self.yt);
        if error > 0.0 && error.is_finite() {
            let errors = pow(self.past_errors, ERROR_DECAY) * error;
            let next =
                self.primal_weight * pow(error, -PROPORTIONAL_GAIN) * pow(errors, -INTEGRAL_GAIN);
            if next > 0.0 && next.is_finite() {
                self.past_errors = errors;
                self.primal_weight = next;
            }
        }
        self.x0.copy_from_slice(&self.xt);
        self.y0.copy_from_slice(&self.yt);
        self.kx0.copy_from_slice(&self.kxt);
        self.kty0.copy_from_slice(&self.ktyt);
        self.x.copy_from_slice(&self.xt);
        self.y.copy_from_slice(&self.yt);
        self.kty.copy_from_slice(&self.ktyt);
        self.restarts += 1;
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
}
