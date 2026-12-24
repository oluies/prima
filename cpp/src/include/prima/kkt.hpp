//===----------------------------------------------------------------------===//
// prima/kkt.hpp
//
// The KKT error of a primal-dual pair, as the Scala `Kkt.evaluate` computes it.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_KKT_HPP
#define PRIMA_KKT_HPP

#include <vector>

#include "prima/expected.hpp"
#include "prima/problem.hpp"

namespace prima {

struct KktError {
	double primal_residual_norm = 0.0;
	double dual_residual_norm = 0.0;
	double primal_objective = 0.0;
	double dual_objective = 0.0;

	[[nodiscard]] double DualityGap() const;
	[[nodiscard]] double AbsoluteGap() const;
	[[nodiscard]] bool IsFinite() const;
	//! The error a restart is judged by, the primal and dual sides balanced by the primal
	//! weight.
	[[nodiscard]] double Weighted(double primal_weight) const;
};

//! An error against PDLP-style relative tolerances: each criterion gets an absolute slack plus
//! a share of the matching data norm.
struct Convergence {
	KktError error;
	double primal_tolerance = 0.0;
	double dual_tolerance = 0.0;
	double gap_tolerance = 0.0;

	[[nodiscard]] bool Converged() const;
};

[[nodiscard]] Convergence ConvergenceOf(const KktError &error, double rhs_norm, double objective_norm, double eps_abs,
                                        double eps_rel);

//! sqrt of the sum of squares, summed in order.
[[nodiscard]] double Norm2(const std::vector<double> &a);

//! Evaluate x and y against the problem.
//!
//! x is assumed to lie in its box and y in the dual cone; neither is re-checked. The dual
//! objective is offset + rhs . y plus, for each variable, its reduced cost times the bound
//! that cost pushes it against; a reduced cost pushing towards an infinite bound cannot be
//! absorbed and counts as dual residual instead. Fails on a malformed problem or vectors of
//! the wrong length.
Expected<KktError> Evaluate(const LpProblem &problem, const std::vector<double> &x, const std::vector<double> &y);

//! Evaluate with A x and A' y already known, as the solver has them. Preconditions: every
//! vector has the length the problem implies.
[[nodiscard]] KktError EvaluateWith(const LpProblem &problem, const std::vector<double> &x,
                                    const std::vector<double> &y, const std::vector<double> &ax,
                                    const std::vector<double> &aty);

//! Equalities must hold exactly; >= rows contribute only their shortfall.
[[nodiscard]] double PrimalResidualSquared(const LpProblem &problem, const std::vector<double> &ax);

} // namespace prima

#endif // PRIMA_KKT_HPP
