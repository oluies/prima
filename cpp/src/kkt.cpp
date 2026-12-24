#include "prima/kkt.hpp"

#include <cmath>
#include <limits>

namespace prima {

namespace {
constexpr double INF = std::numeric_limits<double>::infinity();
} // namespace

double KktError::DualityGap() const {
	return primal_objective - dual_objective;
}

double KktError::AbsoluteGap() const {
	return std::fabs(DualityGap());
}

bool KktError::IsFinite() const {
	return std::isfinite(primal_residual_norm) && std::isfinite(dual_residual_norm) &&
	       std::isfinite(primal_objective) && std::isfinite(dual_objective);
}

double KktError::Weighted(double primal_weight) const {
	const double gap = DualityGap();
	return std::sqrt(primal_weight * primal_residual_norm * primal_residual_norm +
	                 (dual_residual_norm * dual_residual_norm) / primal_weight + gap * gap);
}

bool Convergence::Converged() const {
	return error.IsFinite() && (error.primal_residual_norm <= primal_tolerance) &&
	       (error.dual_residual_norm <= dual_tolerance) && (error.AbsoluteGap() <= gap_tolerance);
}

Convergence ConvergenceOf(const KktError &error, double rhs_norm, double objective_norm, double eps_abs,
                          double eps_rel) {
	Convergence c;
	c.error = error;
	c.primal_tolerance = eps_abs + eps_rel * rhs_norm;
	c.dual_tolerance = eps_abs + eps_rel * objective_norm;
	c.gap_tolerance = eps_abs + eps_rel * (std::fabs(error.primal_objective) + std::fabs(error.dual_objective));
	return c;
}

double Norm2(const std::vector<double> &a) {
	double s = 0.0;
	for (const double v : a) {
		s += v * v;
	}
	return std::sqrt(s);
}

Expected<KktError> Evaluate(const LpProblem &problem, const std::vector<double> &x, const std::vector<double> &y) {
	const Status shape = problem.CheckShape();
	if (!shape.IsOk()) {
		return Expected<KktError>::From(shape);
	}
	if ((x.size() != problem.NumVariables()) || (y.size() != problem.NumConstraints())) {
		return Expected<KktError>::Failure("the primal or dual vector has the wrong length for the problem");
	}
	const std::vector<double> ax = problem.constraint_matrix.Multiply(x);
	const std::vector<double> aty = problem.constraint_matrix.Transpose().Multiply(y);
	return Expected<KktError>::Ok(EvaluateWith(problem, x, y, ax, aty));
}

KktError EvaluateWith(const LpProblem &problem, const std::vector<double> &x, const std::vector<double> &y,
                      const std::vector<double> &ax, const std::vector<double> &aty) {
	Require(y.size() == problem.NumConstraints(), "EvaluateWith: y has the wrong length");
	Require(aty.size() == problem.NumVariables(), "EvaluateWith: aty has the wrong length");
	const double primal_sq = PrimalResidualSquared(problem, ax);
	const double primal_obj = problem.PrimalObjective(x);

	double dual_obj = problem.objective_offset;
	for (std::size_t i = 0U; i < problem.rhs.size(); i++) {
		dual_obj += problem.rhs[i] * y[i];
	}
	double dual_sq = 0.0;
	for (std::size_t i = 0U; i < problem.NumVariables(); i++) {
		const double reduced = problem.objective[i] - aty[i];
		if (reduced > 0.0) {
			const double l = problem.lower[i];
			if (l == -INF) {
				dual_sq += reduced * reduced;
			} else {
				dual_obj += l * reduced;
			}
		} else if (reduced < 0.0) {
			const double u = problem.upper[i];
			if (u == INF) {
				dual_sq += reduced * reduced;
			} else {
				dual_obj += u * reduced;
			}
		} else {
			// No reduced cost (or NaN): nothing to absorb.
		}
	}
	KktError e;
	e.primal_residual_norm = std::sqrt(primal_sq);
	e.dual_residual_norm = std::sqrt(dual_sq);
	e.primal_objective = primal_obj;
	e.dual_objective = dual_obj;
	return e;
}

double PrimalResidualSquared(const LpProblem &problem, const std::vector<double> &ax) {
	Require(ax.size() == problem.NumConstraints(), "PrimalResidualSquared: ax has the wrong length");
	const std::size_t n_eq = problem.num_equalities;
	double sum = 0.0;
	for (std::size_t i = 0U; i < problem.NumConstraints(); i++) {
		// std::fmax is Rust's f64::max: a NaN shortfall gives 0. The sign of a zero does not
		// matter once squared.
		const double r = (i < n_eq) ? (ax[i] - problem.rhs[i]) : std::fmax(problem.rhs[i] - ax[i], 0.0);
		sum += r * r;
	}
	return sum;
}

} // namespace prima
