//===----------------------------------------------------------------------===//
// prima/scaling.hpp
//
// Diagonal rescaling of the problem before PDHG: Ruiz equilibration, then one Pock-Chambolle
// step, as the Scala `Scaling` does.
//
// The scaled problem is min (Dc c) . x~ subject to (Dr A Dc) x~ (= or >=) Dr q and
// l / Dc <= x~ <= u / Dc, with x = Dc x~ and y = Dr y~.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_SCALING_HPP
#define PRIMA_SCALING_HPP

#include <cstddef>
#include <vector>

#include "prima/problem.hpp"

namespace prima {

struct ScalingParams {
	std::size_t ruiz_iterations = 10U;
	bool apply_pock_chambolle = true;
	double pock_chambolle_alpha = 1.0;

	//! No scaling at all.
	static ScalingParams None();
};

struct ScaledProblem {
	LpProblem problem;
	std::vector<double> row_scale;
	std::vector<double> col_scale;

	[[nodiscard]] std::vector<double> UnscalePrimal(const std::vector<double> &x) const;
	[[nodiscard]] std::vector<double> UnscaleDual(const std::vector<double> &y) const;
	[[nodiscard]] std::vector<double> ScalePrimal(const std::vector<double> &x) const;
};

//! Precondition: problem.CheckShape() holds.
[[nodiscard]] ScaledProblem Scale(const LpProblem &problem, const ScalingParams &params);

} // namespace prima

#endif // PRIMA_SCALING_HPP
