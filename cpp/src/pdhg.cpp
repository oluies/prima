#include "prima/pdhg.hpp"

#include <chrono>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

#include "kernels.hpp"
#include "prima/certificates.hpp"
#include "prima/reproducible.hpp"

namespace prima {

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

//! Accepted steps before the step size is taken regardless of the curvature limit.
constexpr std::size_t MAX_STEP_TRIALS = 60U;

bool AllFinite(const std::vector<double> &v) {
	bool finite = true;
	for (const double x : v) {
		if (!std::isfinite(x)) {
			finite = false;
		}
	}
	return finite;
}

std::optional<double> Positive(double v) {
	return (std::isfinite(v) && (v > 0.0)) ? std::optional<double>(v) : std::nullopt;
}

struct Outcome {
	SolveStatus status = SolveStatus::NUMERICAL_ERROR;
	KktError error;
};

//! One solve: the state Rust's `Solve` struct holds, field for field.
class Solver {
public:
	Solver(const LpProblem &problem, const PdhgParams &params, ScaledProblem scaled, const WarmStart *warm_start,
	       const std::atomic<bool> *cancelled);

	LpSolution Run();

private:
	void Initialise(const WarmStart *warm_start);
	void ResetAverages();
	double Step();
	void Accumulate(double weight);
	std::optional<Outcome> Checkpoint();
	KktError EvaluateAverage();
	KktError EvaluateCurrent();
	KktError EvaluateVectors(bool average);
	[[nodiscard]] bool Converged(const KktError &error) const;
	[[nodiscard]] bool ShouldRestart(double candidate) const;
	void RestartAt(bool use_average);
	[[nodiscard]] bool TimedOut() const;
	[[nodiscard]] bool Cancelled() const;
	[[nodiscard]] std::uint64_t ElapsedMillis() const;
	LpSolution Finish(SolveStatus status, const KktError &error);

	const LpProblem &problem_;
	const PdhgParams &params_;
	const std::atomic<bool> *cancelled_;
	ScaledProblem scaled_;
	SparseMatrix matrix_t_;
	double rhs_norm_;
	double objective_norm_;
	std::size_t n_;
	std::size_t m_;
	std::size_t n_eq_;

	std::vector<double> x_;
	std::vector<double> y_;
	std::vector<double> kx_;
	std::vector<double> kty_;
	std::vector<double> x_next_;
	std::vector<double> y_next_;
	std::vector<double> x_bar_;
	std::vector<double> kx_bar_;
	std::vector<double> dx_;
	std::vector<double> dy_;
	std::vector<double> kdx_;

	std::vector<double> sum_x_;
	std::vector<double> sum_y_;
	std::vector<double> sum_kx_;
	std::vector<double> sum_kty_;
	std::vector<double> avg_x_;
	std::vector<double> avg_y_;
	std::vector<double> avg_kx_;
	std::vector<double> avg_kty_;

	std::vector<double> x_restart_;
	std::vector<double> y_restart_;

	std::vector<double> host_x_;
	std::vector<double> host_y_;
	std::vector<double> host_kx_;
	std::vector<double> host_kty_;
	//! The original matrix's column and row norms, which the certificate tests scale by. They
	//! depend on the matrix alone, so they are computed once here rather than twice at every
	//! checkpoint, where each was a pass over the matrix and an allocation. On TIMES demo12
	//! after presolve, 30,000 iterations with a checkpoint every 64, a solve took 1.32 s of CPU
	//! with the norms recomputed and 1.28 s with them held (best of 30 solves each), about 3%.
	std::vector<double> column_norms_;
	std::vector<double> row_norms_;

	double step_size_;
	double primal_weight_;
	double weight_sum_;
	std::size_t iteration_;
	std::size_t restarts_;
	std::size_t last_restart_it_;
	double error_at_restart_;
	double last_candidate_;
	std::chrono::steady_clock::time_point start_;
};

Solver::Solver(const LpProblem &problem, const PdhgParams &params, ScaledProblem scaled, const WarmStart *warm_start,
               const std::atomic<bool> *cancelled)
    : problem_(problem), params_(params), cancelled_(cancelled), scaled_(std::move(scaled)),
      matrix_t_(scaled_.problem.constraint_matrix.Transpose()), rhs_norm_(Norm2(problem.rhs)),
      objective_norm_(Norm2(problem.objective)), n_(problem.NumVariables()), m_(problem.NumConstraints()),
      n_eq_(problem.num_equalities), x_(n_, 0.0), y_(m_, 0.0), kx_(m_, 0.0), kty_(n_, 0.0), x_next_(n_, 0.0),
      y_next_(m_, 0.0), x_bar_(n_, 0.0), kx_bar_(m_, 0.0), dx_(n_, 0.0), dy_(m_, 0.0), kdx_(m_, 0.0), sum_x_(n_, 0.0),
      sum_y_(m_, 0.0), sum_kx_(m_, 0.0), sum_kty_(n_, 0.0), avg_x_(n_, 0.0), avg_y_(m_, 0.0), avg_kx_(m_, 0.0),
      avg_kty_(n_, 0.0), x_restart_(n_, 0.0), y_restart_(m_, 0.0), host_x_(n_, 0.0), host_y_(m_, 0.0),
      host_kx_(m_, 0.0), host_kty_(n_, 0.0), column_norms_(problem.constraint_matrix.ColumnNorms()),
      row_norms_(problem.constraint_matrix.RowNorms()), step_size_(0.0), primal_weight_(1.0), weight_sum_(0.0),
      iteration_(0U), restarts_(0U), last_restart_it_(0U), error_at_restart_(INF), last_candidate_(INF),
      start_(std::chrono::steady_clock::now()) {
	Initialise(warm_start);
}

void Solver::Initialise(const WarmStart *warm_start) {
	const LpProblem &sp = scaled_.problem;
	// PDHG is stable only while eta ||K||_2 <= 1, so the first step comes from an upper bound
	// on the spectral norm; the adaptive rule grows it from there.
	const double bound = sp.constraint_matrix.SpectralNormBound();
	const double default_step = (bound > 0.0) ? (1.0 / bound) : 1.0;
	step_size_ = ((warm_start != nullptr) && warm_start->step_size.has_value()) ? *warm_start->step_size : default_step;
	const double c_norm = Norm2(sp.objective);
	const double q_norm = Norm2(sp.rhs);
	const double default_weight = ((c_norm > 0.0) && (q_norm > 0.0)) ? (c_norm / q_norm) : 1.0;
	primal_weight_ = ((warm_start != nullptr) && warm_start->primal_weight.has_value()) ? *warm_start->primal_weight
	                                                                                    : default_weight;

	// x starts at zero projected into the box, or at the warm start scaled in and projected;
	// y at zero, or the warm start scaled in and put back in the cone.
	std::vector<double> start_primal =
	    (warm_start != nullptr) ? scaled_.ScalePrimal(warm_start->primal) : std::vector<double>(n_, 0.0);
	for (std::size_t i = 0U; i < n_; i++) {
		const double l = sp.lower[i];
		const double u = sp.upper[i];
		const double v = start_primal[i];
		if (v < l) {
			start_primal[i] = l;
		} else if (v > u) {
			start_primal[i] = u;
		} else {
			// In the box already (or NaN, which passes through as in Scala).
		}
	}
	x_ = std::move(start_primal);
	if (warm_start != nullptr) {
		for (std::size_t r = 0U; r < m_; r++) {
			const double v = warm_start->dual[r] / scaled_.row_scale[r];
			y_[r] = ((r >= n_eq_) && (v < 0.0)) ? 0.0 : v;
		}
	}
	kernels::Spmv(sp.constraint_matrix, x_, kx_);
	kernels::Spmv(matrix_t_, y_, kty_);
	x_restart_ = x_;
	y_restart_ = y_;
	ResetAverages();
}

void Solver::ResetAverages() {
	weight_sum_ = 0.0;
	sum_x_.assign(n_, 0.0);
	sum_kty_.assign(n_, 0.0);
	sum_y_.assign(m_, 0.0);
	sum_kx_.assign(m_, 0.0);
}

LpSolution Solver::Run() {
	const KktError initial = EvaluateCurrent();
	if (Converged(initial)) {
		return Finish(SolveStatus::OPTIMAL, initial);
	}
	error_at_restart_ = initial.Weighted(primal_weight_);
	std::optional<Outcome> outcome;
	while (!outcome.has_value()) {
		const double movement = Step();
		iteration_ += 1U;
		if (movement == 0.0) {
			// A fixed point is a saddle point of the Lagrangian; whether it is optimal is
			// decided on a freshly computed Kx.
			kernels::Spmv(scaled_.problem.constraint_matrix, x_, kx_);
			const KktError error = EvaluateCurrent();
			const SolveStatus status = Converged(error) ? SolveStatus::OPTIMAL : SolveStatus::NUMERICAL_ERROR;
			outcome = Outcome {status, error};
		} else if ((iteration_ % params_.evaluation_frequency) == 0U) {
			outcome = Checkpoint();
			if (!outcome.has_value()) {
				if (Cancelled()) {
					outcome = Outcome {SolveStatus::INTERRUPTED, EvaluateCurrent()};
				} else if (TimedOut()) {
					outcome = Outcome {SolveStatus::TIME_LIMIT, EvaluateCurrent()};
				} else {
					// Neither: carry on.
				}
			}
		} else {
			// Between checkpoints.
		}
		if ((!outcome.has_value()) && (iteration_ >= params_.max_iterations)) {
			outcome = Outcome {SolveStatus::ITERATION_LIMIT, EvaluateCurrent()};
		}
	}
	return Finish(outcome->status, outcome->error);
}

double Solver::Step() {
	const SparseMatrix &matrix = scaled_.problem.constraint_matrix;
	const LpProblem &sp = scaled_.problem;
	double movement = 0.0;
	std::size_t trials = 0U;
	bool done = false;
	while (!done) {
		trials += 1U;
		const double tau = step_size_ / primal_weight_;
		const double sigma = step_size_ * primal_weight_;
		kernels::PrimalStep(x_, kty_, sp.objective, sp.lower, sp.upper, tau, x_next_);
		// Extrapolate the primal before the dual sees it.
		kernels::Axpby(2.0, x_next_, -1.0, x_, x_bar_);
		kernels::Spmv(matrix, x_bar_, kx_bar_);
		kernels::DualStep(y_, kx_bar_, sp.rhs, sigma, n_eq_, y_next_);
		kernels::Axpby(1.0, x_next_, -1.0, x_, dx_);
		kernels::Axpby(1.0, y_next_, -1.0, y_, dy_);
		// K dx = (K xBar - K x) / 2, from the extrapolation: no extra sparse product.
		kernels::Axpby(0.5, kx_bar_, -0.5, kx_, kdx_);
		// ||dx||^2, ||dy||^2 and dy' K dx in one pass, each the number the separate kernel
		// returns; see kernels::SquaredNormsAndDot. The interaction is computed even when the
		// movement turns out to be zero, where it is not read.
		const kernels::NormsAndDot sums = kernels::SquaredNormsAndDot(dx_, dy_, kdx_);
		const double dx_sq = sums.x_squared_norm;
		const double dy_sq = sums.y_squared_norm;
		movement = 0.5 * (primal_weight_ * dx_sq + dy_sq / primal_weight_);
		if (movement == 0.0) {
			done = true;
		} else {
			const double interaction = std::fabs(sums.y_dot_z);
			const double limit = (interaction > 0.0) ? (movement / interaction) : INF;
			// Converge towards the largest step the measured curvature allows, but never grow
			// faster than the cap, so one lucky iteration cannot blow the step size up.
			const double t = static_cast<double>(iteration_ + 1U);
			const double next_by_rule = (1.0 - reproducible::Pow(t, -0.3)) * limit;
			const double next_by_cap = (1.0 + reproducible::Pow(t, -0.6)) * step_size_;
			const double proposed = reproducible::Min(next_by_rule, next_by_cap);
			const bool accepted = (step_size_ <= limit) || (trials >= MAX_STEP_TRIALS);
			if (accepted) {
				// K xNext = (K xBar + K x) / 2, again from the extrapolation.
				kernels::AxpbyInto(0.5, kx_bar_, 0.5, kx_);
				x_ = x_next_;
				y_ = y_next_;
				kernels::Spmv(matrix_t_, y_, kty_);
				Accumulate(step_size_);
			}
			if (std::isfinite(proposed) && (proposed > 0.0)) {
				step_size_ = proposed;
			}
			done = accepted;
		}
	}
	return movement;
}

void Solver::Accumulate(double weight) {
	weight_sum_ += weight;
	kernels::AxpbyInto(weight, x_, 1.0, sum_x_);
	kernels::AxpbyInto(weight, y_, 1.0, sum_y_);
	kernels::AxpbyInto(weight, kx_, 1.0, sum_kx_);
	kernels::AxpbyInto(weight, kty_, 1.0, sum_kty_);
}

std::optional<Outcome> Solver::Checkpoint() {
	// Recompute K x rather than trust the incremental update's accumulated rounding.
	kernels::Spmv(scaled_.problem.constraint_matrix, x_, kx_);
	const KktError current = EvaluateCurrent();
	if (Converged(current)) {
		return Outcome {SolveStatus::OPTIMAL, current};
	}
	const std::optional<SolveStatus> current_certificate = ClassifyWith(
	    problem_, host_x_, host_y_, params_.infeasibility_tolerance, &host_kx_, &host_kty_, column_norms_, row_norms_);
	if (current_certificate.has_value()) {
		return Outcome {*current_certificate, current};
	}
	const double current_error = current.Weighted(primal_weight_);
	std::optional<KktError> average;
	if (weight_sum_ > 0.0) {
		average = EvaluateAverage();
	}
	if (average.has_value() && Converged(*average)) {
		return Outcome {SolveStatus::OPTIMAL, *average};
	}
	// The average is tested for a certificate too, as in Scala's Pdhg.checkpoint (#27): the
	// current iterate can orbit the Farkas ray while the average settles on it. EvaluateAverage
	// has just left the average in the host buffers, so Classify reads it and Finish returns it
	// as the certificate.
	if (average.has_value()) {
		const std::optional<SolveStatus> average_certificate =
		    ClassifyWith(problem_, host_x_, host_y_, params_.infeasibility_tolerance, &host_kx_, &host_kty_,
		                 column_norms_, row_norms_);
		if (average_certificate.has_value()) {
			return Outcome {*average_certificate, *average};
		}
	}
	const double average_error = average.has_value() ? average->Weighted(primal_weight_) : INF;
	const bool use_average = average_error < current_error;
	const double candidate = reproducible::Min(current_error, average_error);
	if (ShouldRestart(candidate)) {
		RestartAt(use_average);
	} else {
		last_candidate_ = candidate;
	}
	return std::nullopt;
}

KktError Solver::EvaluateAverage() {
	const double inv = 1.0 / weight_sum_;
	kernels::ScaleInto(inv, sum_x_, avg_x_);
	kernels::ScaleInto(inv, sum_y_, avg_y_);
	kernels::ScaleInto(inv, sum_kx_, avg_kx_);
	kernels::ScaleInto(inv, sum_kty_, avg_kty_);
	return EvaluateVectors(true);
}

KktError Solver::EvaluateCurrent() {
	return EvaluateVectors(false);
}

KktError Solver::EvaluateVectors(bool average) {
	// Copy the current (or average) iterate to the host buffers in original coordinates and
	// evaluate it against the original problem.
	const std::vector<double> &x = average ? avg_x_ : x_;
	const std::vector<double> &y = average ? avg_y_ : y_;
	const std::vector<double> &kx = average ? avg_kx_ : kx_;
	const std::vector<double> &kty = average ? avg_kty_ : kty_;
	for (std::size_t i = 0U; i < n_; i++) {
		host_x_[i] = x[i] * scaled_.col_scale[i];
		host_kty_[i] = kty[i] / scaled_.col_scale[i];
	}
	for (std::size_t r = 0U; r < m_; r++) {
		host_y_[r] = y[r] * scaled_.row_scale[r];
		host_kx_[r] = kx[r] / scaled_.row_scale[r];
	}
	return EvaluateWith(problem_, host_x_, host_y_, host_kx_, host_kty_);
}

bool Solver::Converged(const KktError &error) const {
	return ConvergenceOf(error, rhs_norm_, objective_norm_, params_.eps_abs, params_.eps_rel).Converged();
}

bool Solver::ShouldRestart(double candidate) const {
	const bool sufficient = candidate <= (params_.restart_sufficient_reduction * error_at_restart_);
	const bool necessary =
	    (candidate <= (params_.restart_necessary_reduction * error_at_restart_)) && (candidate > last_candidate_);
	const bool artificial = static_cast<double>(iteration_ - last_restart_it_) >=
	                        (params_.restart_artificial_fraction * static_cast<double>(iteration_));
	return sufficient || necessary || artificial;
}

void Solver::RestartAt(bool use_average) {
	if (use_average) {
		x_ = avg_x_;
		y_ = avg_y_;
		kx_ = avg_kx_;
		kty_ = avg_kty_;
	}
	kernels::Axpby(1.0, x_, -1.0, x_restart_, dx_);
	kernels::Axpby(1.0, y_, -1.0, y_restart_, dy_);
	const double primal_moved = std::sqrt(kernels::SquaredNorm(dx_));
	const double dual_moved = std::sqrt(kernels::SquaredNorm(dy_));
	if ((primal_moved > 0.0) && (dual_moved > 0.0)) {
		const double theta = params_.primal_weight_smoothing;
		// A power mean of the measured ratio and the current weight, as the Scala solver
		// computes it: exp(theta ln a + (1 - theta) ln w) without a logarithm.
		const double next =
		    reproducible::Pow(dual_moved / primal_moved, theta) * reproducible::Pow(primal_weight_, 1.0 - theta);
		if (std::isfinite(next) && (next > 0.0)) {
			primal_weight_ = next;
		}
	}
	x_restart_ = x_;
	y_restart_ = y_;
	ResetAverages();
	restarts_ += 1U;
	last_restart_it_ = iteration_;
	error_at_restart_ = EvaluateCurrent().Weighted(primal_weight_);
	last_candidate_ = INF;
}

std::uint64_t Solver::ElapsedMillis() const {
	const auto elapsed = std::chrono::steady_clock::now() - start_;
	const std::chrono::milliseconds::rep millis =
	    std::chrono::duration_cast<std::chrono::milliseconds>(elapsed).count();
	return (millis > 0) ? static_cast<std::uint64_t>(millis) : 0U;
}

bool Solver::TimedOut() const {
	return params_.time_limit_millis.has_value() && (ElapsedMillis() >= *params_.time_limit_millis);
}

bool Solver::Cancelled() const {
	return (cancelled_ != nullptr) && cancelled_->load();
}

LpSolution Solver::Finish(SolveStatus status, const KktError &error) {
	// The host buffers already hold the iterate this status refers to, in original
	// coordinates, because every terminal path evaluates last.
	LpSolution s;
	s.reduced_costs.assign(n_, 0.0);
	for (std::size_t i = 0U; i < n_; i++) {
		s.reduced_costs[i] = problem_.objective[i] - host_kty_[i];
	}
	s.status = status;
	s.primal = host_x_;
	s.dual = host_y_;
	s.objective_value = error.primal_objective;
	s.dual_objective_value = error.dual_objective;
	s.iterations = iteration_;
	s.restarts = restarts_;
	s.solve_time_millis = ElapsedMillis();
	s.kkt = error;
	s.final_step_size = step_size_;
	s.final_primal_weight = primal_weight_;
	return s;
}

Status CheckWarmStart(const WarmStart &ws, std::size_t n, std::size_t m) {
	if (ws.primal.size() != n) {
		return Status::Failure("warm start has " + std::to_string(ws.primal.size()) + " primal entries, expected " +
		                       std::to_string(n));
	}
	if (!AllFinite(ws.primal)) {
		return Status::Failure("warm start primal vector is not finite");
	}
	if (ws.dual.size() != m) {
		return Status::Failure("warm start has " + std::to_string(ws.dual.size()) + " dual entries, expected " +
		                       std::to_string(m));
	}
	if (!AllFinite(ws.dual)) {
		return Status::Failure("warm start dual vector is not finite");
	}
	// A hint that is given has to be usable, as in Scala and Rust: a zero step never moves the
	// iterates and a zero primal weight divides by zero in Step.
	if (ws.step_size.has_value() && (!std::isfinite(*ws.step_size) || (*ws.step_size <= 0.0))) {
		return Status::Failure("warm start step size must be finite and positive");
	}
	if (ws.primal_weight.has_value() && (!std::isfinite(*ws.primal_weight) || (*ws.primal_weight <= 0.0))) {
		return Status::Failure("warm start primal weight must be finite and positive");
	}
	return Status::Ok();
}

} // namespace

Status PdhgParams::Check() const {
	if (!(eps_abs >= 0.0)) {
		return Status::Failure("eps_abs must be non-negative, got " + std::to_string(eps_abs));
	}
	if (!(eps_rel >= 0.0)) {
		return Status::Failure("eps_rel must be non-negative, got " + std::to_string(eps_rel));
	}
	if (max_iterations == 0U) {
		return Status::Failure("max_iterations must be positive");
	}
	if (evaluation_frequency == 0U) {
		return Status::Failure("evaluation_frequency must be positive");
	}
	if ((!(primal_weight_smoothing >= 0.0)) || (!(primal_weight_smoothing <= 1.0))) {
		return Status::Failure("primal_weight_smoothing must lie in [0, 1], got " +
		                       std::to_string(primal_weight_smoothing));
	}
	if ((!(restart_sufficient_reduction > 0.0)) || (!(restart_sufficient_reduction <= restart_necessary_reduction))) {
		return Status::Failure("restart_sufficient_reduction must be positive and no greater than "
		                       "restart_necessary_reduction");
	}
	if ((!(restart_artificial_fraction > 0.0)) || (!(restart_artificial_fraction <= 1.0))) {
		return Status::Failure("restart_artificial_fraction must lie in (0, 1], got " +
		                       std::to_string(restart_artificial_fraction));
	}
	if (!(infeasibility_tolerance >= 0.0)) {
		return Status::Failure("infeasibility_tolerance must be non-negative");
	}
	return Status::Ok();
}

Expected<WarmStart> WarmStart::FromSolution(const LpSolution &solution) {
	if (!AllFinite(solution.primal)) {
		return Expected<WarmStart>::Failure("warm start rejected: the source solution's primal vector is not finite");
	}
	if (!AllFinite(solution.dual)) {
		return Expected<WarmStart>::Failure("warm start rejected: the source solution has no usable dual vector");
	}
	WarmStart ws;
	ws.primal = solution.primal;
	ws.dual = solution.dual;
	ws.step_size = Positive(solution.final_step_size);
	ws.primal_weight = Positive(solution.final_primal_weight);
	return Expected<WarmStart>::Ok(std::move(ws));
}

Expected<LpSolution> Solve(const LpProblem &problem, const PdhgParams &params) {
	return SolveWith(problem, params, nullptr, nullptr);
}

Expected<LpSolution> SolveWith(const LpProblem &problem, const PdhgParams &params, const WarmStart *warm_start,
                               const std::atomic<bool> *cancelled) {
	const Status valid = params.Check();
	if (!valid.IsOk()) {
		return Expected<LpSolution>::From(valid);
	}
	const Status shape = problem.CheckShape();
	if (!shape.IsOk()) {
		return Expected<LpSolution>::From(shape);
	}
	if (warm_start != nullptr) {
		const Status ws = CheckWarmStart(*warm_start, problem.NumVariables(), problem.NumConstraints());
		if (!ws.IsOk()) {
			return Expected<LpSolution>::From(ws);
		}
	}
	Solver solver(problem, params, Scale(problem, params.scaling), warm_start, cancelled);
	return Expected<LpSolution>::Ok(solver.Run());
}

} // namespace prima
