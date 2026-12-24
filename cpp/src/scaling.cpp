#include "prima/scaling.hpp"

#include <cmath>
#include <utility>

namespace prima {

namespace {

void Accumulate(std::vector<double> &cumulative, const std::vector<double> &factor) {
	for (std::size_t i = 0U; i < cumulative.size(); i++) {
		cumulative[i] *= factor[i];
	}
}

} // namespace

ScalingParams ScalingParams::None() {
	ScalingParams p;
	p.ruiz_iterations = 0U;
	p.apply_pock_chambolle = false;
	p.pock_chambolle_alpha = 1.0;
	return p;
}

std::vector<double> ScaledProblem::UnscalePrimal(const std::vector<double> &x) const {
	std::vector<double> out(x.size(), 0.0);
	for (std::size_t i = 0U; i < x.size(); i++) {
		out[i] = x[i] * col_scale[i];
	}
	return out;
}

std::vector<double> ScaledProblem::UnscaleDual(const std::vector<double> &y) const {
	std::vector<double> out(y.size(), 0.0);
	for (std::size_t i = 0U; i < y.size(); i++) {
		out[i] = y[i] * row_scale[i];
	}
	return out;
}

std::vector<double> ScaledProblem::ScalePrimal(const std::vector<double> &x) const {
	std::vector<double> out(x.size(), 0.0);
	for (std::size_t i = 0U; i < x.size(); i++) {
		out[i] = x[i] / col_scale[i];
	}
	return out;
}

ScaledProblem Scale(const LpProblem &problem, const ScalingParams &params) {
	const std::size_t m = problem.NumConstraints();
	const std::size_t n = problem.NumVariables();
	std::vector<double> row_scale(m, 1.0);
	std::vector<double> col_scale(n, 1.0);
	SparseMatrix matrix = problem.constraint_matrix;
	std::vector<double> row_factor(m, 0.0);
	std::vector<double> col_factor(n, 0.0);

	for (std::size_t it = 0U; it < params.ruiz_iterations; it++) {
		for (std::size_t r = 0U; r < m; r++) {
			const double norm = matrix.RowMaxAbs(r);
			row_factor[r] = (norm > 0.0) ? (1.0 / std::sqrt(norm)) : 1.0;
		}
		const SparseMatrix t = matrix.Transpose();
		for (std::size_t c = 0U; c < n; c++) {
			const double norm = t.RowMaxAbs(c);
			col_factor[c] = (norm > 0.0) ? (1.0 / std::sqrt(norm)) : 1.0;
		}
		matrix = matrix.ScaledBy(row_factor, col_factor);
		Accumulate(row_scale, row_factor);
		Accumulate(col_scale, col_factor);
	}
	if (params.apply_pock_chambolle) {
		const double alpha = params.pock_chambolle_alpha;
		for (std::size_t r = 0U; r < m; r++) {
			const double s = matrix.RowAbsPowSum(r, 2.0 - alpha);
			row_factor[r] = (s > 0.0) ? (1.0 / std::sqrt(s)) : 1.0;
		}
		const SparseMatrix t = matrix.Transpose();
		for (std::size_t c = 0U; c < n; c++) {
			const double s = t.RowAbsPowSum(c, alpha);
			col_factor[c] = (s > 0.0) ? (1.0 / std::sqrt(s)) : 1.0;
		}
		matrix = matrix.ScaledBy(row_factor, col_factor);
		Accumulate(row_scale, row_factor);
		Accumulate(col_scale, col_factor);
	}

	ScaledProblem scaled;
	scaled.problem.objective.assign(n, 0.0);
	scaled.problem.lower.assign(n, 0.0);
	scaled.problem.upper.assign(n, 0.0);
	for (std::size_t i = 0U; i < n; i++) {
		scaled.problem.objective[i] = problem.objective[i] * col_scale[i];
		// The factors are strictly positive, so infinite bounds pass through with their sign.
		scaled.problem.lower[i] = problem.lower[i] / col_scale[i];
		scaled.problem.upper[i] = problem.upper[i] / col_scale[i];
	}
	scaled.problem.rhs.assign(m, 0.0);
	for (std::size_t r = 0U; r < m; r++) {
		scaled.problem.rhs[r] = problem.rhs[r] * row_scale[r];
	}
	scaled.problem.objective_offset = problem.objective_offset;
	scaled.problem.constraint_matrix = std::move(matrix);
	scaled.problem.num_equalities = problem.num_equalities;
	scaled.row_scale = std::move(row_scale);
	scaled.col_scale = std::move(col_scale);
	return scaled;
}

} // namespace prima
