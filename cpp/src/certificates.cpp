#include "prima/certificates.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "prima/reproducible.hpp"

namespace prima {

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

double SquaredSum(const std::vector<double> &v) {
	double s = 0.0;
	for (const double x : v) {
		s += x * x;
	}
	return s;
}

//! A reduced cost divided by its column's norm. A non-finite norm passes through as infinite
//! rather than dividing a residual to zero; an empty column has nothing to scale.
double ScaledByColumn(double reduced, double column_norm) {
	double s = 0.0;
	if (!std::isfinite(column_norm)) {
		s = INF;
	} else if (column_norm > 0.0) {
		s = reduced / column_norm;
	} else {
		s = 0.0;
	}
	return s;
}

//! A row violation divided by its row's norm. A violation that is exactly zero is
//! short-circuited before the norm is consulted: propagating infinity for it would discard a
//! direction lying in that row's null space.
double ScaledByRow(double v, double row_norm) {
	double s = 0.0;
	if (v == 0.0) {
		s = 0.0;
	} else if (!std::isfinite(row_norm)) {
		s = INF;
	} else if (row_norm > 0.0) {
		s = v / row_norm;
	} else {
		s = 0.0;
	}
	return s;
}

constexpr double GAIN_OVER_SHORTFALL = 100.0;
constexpr double GAIN_OVER_ROUNDING = 1e-13;
//! Far above any tolerance in use.
constexpr double REFUSED = 0.1;

//! `shortfall`, or at least REFUSED if the direction gains too little. A gain g with shortfall s
//! only proves that a solution is larger than about g / s, and a gain that rounding left of
//! larger terms proves nothing. `gain` is per unit of the direction and `scale` the largest
//! datum it is made of. Scala's `Certificates` has the reasoning.
double Weighed(double shortfall, double gain, double scale) {
	const bool counts =
	    (shortfall >= REFUSED) || (gain > (scale * (GAIN_OVER_ROUNDING + (GAIN_OVER_SHORTFALL * shortfall))));
	return counts ? shortfall : REFUSED;
}

} // namespace

std::optional<double> PrimalInfeasibility(const LpProblem &problem, const std::vector<double> &y,
                                          const std::vector<double> *aty) {
	return PrimalInfeasibilityWith(problem, y, aty, problem.constraint_matrix.ColumnNorms());
}

std::optional<double> PrimalInfeasibilityWith(const LpProblem &problem, const std::vector<double> &y,
                                              const std::vector<double> *aty, const std::vector<double> &column_norms) {
	const std::size_t m = problem.NumConstraints();
	const std::size_t n = problem.NumVariables();
	const double norm_sq = SquaredSum(y);
	if ((norm_sq <= 0.0) || (!std::isfinite(norm_sq))) {
		return std::nullopt;
	}
	const double norm = std::sqrt(norm_sq);
	std::vector<double> computed;
	if (aty == nullptr) {
		computed = problem.constraint_matrix.Transpose().Multiply(y);
	}
	const std::vector<double> &kty = (aty == nullptr) ? computed : *aty;

	double value = 0.0;
	double scale = 0.0;
	for (std::size_t i = 0U; i < m; i++) {
		value += problem.rhs[i] * y[i];
		if (y[i] != 0.0) {
			scale = std::max(scale, std::abs(problem.rhs[i]));
		}
	}
	double residual_sq = 0.0;
	for (std::size_t i = 0U; i < n; i++) {
		const double reduced = -kty[i];
		if (reduced > 0.0) {
			const double l = problem.lower[i];
			if (l == -INF) {
				const double s = ScaledByColumn(reduced, column_norms[i]);
				residual_sq += s * s;
			} else {
				value += l * reduced;
				if (l != 0.0) {
					scale = std::max(scale, std::abs(l) * column_norms[i]);
				}
			}
		} else if (reduced < 0.0) {
			const double u = problem.upper[i];
			if (u == INF) {
				const double s = ScaledByColumn(reduced, column_norms[i]);
				residual_sq += s * s;
			} else {
				value += u * reduced;
				if (u != 0.0) {
					scale = std::max(scale, std::abs(u) * column_norms[i]);
				}
			}
		} else {
			// No reduced cost: nothing to absorb.
		}
	}
	double cone_sq = 0.0;
	for (std::size_t r = problem.num_equalities; r < m; r++) {
		const double v = y[r];
		if (v < 0.0) {
			cone_sq += v * v;
		}
	}
	// !(value > 0.0) rather than value <= 0.0: the negated form is also true for NaN, so a NaN
	// value is refused as a certificate rather than slipping through.
	if ((!(value > 0.0)) || (!std::isfinite(value))) {
		return std::nullopt;
	}
	const double r = reproducible::Hypot(std::sqrt(residual_sq) / norm, std::sqrt(cone_sq) / norm);
	return std::isfinite(r) ? std::optional<double>(Weighed(r, value / norm, scale)) : std::nullopt;
}

std::optional<double> DualInfeasibility(const LpProblem &problem, const std::vector<double> &d,
                                        const std::vector<double> *kd) {
	return DualInfeasibilityWith(problem, d, kd, problem.constraint_matrix.RowNorms());
}

std::optional<double> DualInfeasibilityWith(const LpProblem &problem, const std::vector<double> &d,
                                            const std::vector<double> *kd, const std::vector<double> &row_norms) {
	const std::size_t m = problem.NumConstraints();
	const std::size_t n = problem.NumVariables();
	const std::size_t n_eq = problem.num_equalities;
	const double norm_sq = SquaredSum(d);
	if ((norm_sq <= 0.0) || (!std::isfinite(norm_sq))) {
		return std::nullopt;
	}
	const double norm = std::sqrt(norm_sq);
	double value = 0.0;
	double scale = 0.0;
	for (std::size_t i = 0U; i < n; i++) {
		value += problem.objective[i] * d[i];
		if (d[i] != 0.0) {
			scale = std::max(scale, std::abs(problem.objective[i]));
		}
	}
	// As above: a NaN value is refused.
	if ((!(value < 0.0)) || (!std::isfinite(value))) {
		return std::nullopt;
	}
	std::vector<double> computed;
	if (kd == nullptr) {
		computed = problem.constraint_matrix.Multiply(d);
	}
	const std::vector<double> &kx = (kd == nullptr) ? computed : *kd;
	double row_sq = 0.0;
	for (std::size_t i = 0U; i < m; i++) {
		const double v = kx[i];
		if ((i < n_eq) || (v < 0.0)) {
			const double s = ScaledByRow(v, row_norms[i]);
			row_sq += s * s;
		}
	}
	double bound_sq = 0.0;
	for (std::size_t i = 0U; i < n; i++) {
		const double di = d[i];
		if (((di > 0.0) && (problem.upper[i] != INF)) || ((di < 0.0) && (problem.lower[i] != -INF))) {
			bound_sq += di * di;
		}
	}
	const double r = reproducible::Hypot(std::sqrt(row_sq) / norm, std::sqrt(bound_sq) / norm);
	return std::isfinite(r) ? std::optional<double>(Weighed(r, -value / norm, scale)) : std::nullopt;
}

std::optional<SolveStatus> Classify(const LpProblem &problem, const std::vector<double> &x,
                                    const std::vector<double> &y, double tolerance, const std::vector<double> *kx,
                                    const std::vector<double> *kty) {
	return ClassifyWith(problem, x, y, tolerance, kx, kty, problem.constraint_matrix.ColumnNorms(),
	                    problem.constraint_matrix.RowNorms());
}

std::optional<SolveStatus> ClassifyWith(const LpProblem &problem, const std::vector<double> &x,
                                        const std::vector<double> &y, double tolerance, const std::vector<double> *kx,
                                        const std::vector<double> *kty, const std::vector<double> &column_norms,
                                        const std::vector<double> &row_norms) {
	const std::optional<double> primal = PrimalInfeasibilityWith(problem, y, kty, column_norms);
	if (primal.has_value() && (*primal <= tolerance)) {
		return SolveStatus::PRIMAL_INFEASIBLE;
	}
	const std::optional<double> dual = DualInfeasibilityWith(problem, x, kx, row_norms);
	if (dual.has_value() && (*dual <= tolerance)) {
		return SolveStatus::DUAL_INFEASIBLE;
	}
	return std::nullopt;
}

} // namespace prima
