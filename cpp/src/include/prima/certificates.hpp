//===----------------------------------------------------------------------===//
// prima/certificates.hpp
//
// Infeasibility and unboundedness certificates, as the Scala `Certificates` computes them.
//
// Each returns a dimensionless violation, or nothing when the direction cannot be a
// certificate at all. Violations are scaled per row or per column before they are summed:
// dividing a total by one matrix norm afterwards would let a large coefficient elsewhere hide
// a genuine residual.
//
// Preconditions, for all three: the problem passes CheckShape and each vector has the length
// the problem implies.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_CERTIFICATES_HPP
#define PRIMA_CERTIFICATES_HPP

#include <optional>
#include <vector>

#include "prima/problem.hpp"
#include "prima/solve_status.hpp"

namespace prima {

//! How far y is from proving the primal problem infeasible: a dual ray with q . y > 0 whose
//! reduced costs the bounds absorb and that stays in the dual cone. `aty`, if given, is A' y.
[[nodiscard]] std::optional<double> PrimalInfeasibility(const LpProblem &problem, const std::vector<double> &y,
                                                        const std::vector<double> *aty);

//! How far d is from proving the problem unbounded: a primal ray with c . d < 0 that keeps
//! every row and finite bound. `kd`, if given, is A d.
[[nodiscard]] std::optional<double> DualInfeasibility(const LpProblem &problem, const std::vector<double> &d,
                                                      const std::vector<double> *kd);

//! Primal infeasibility first, then unboundedness, each against `tolerance`.
[[nodiscard]] std::optional<SolveStatus> Classify(const LpProblem &problem, const std::vector<double> &x,
                                                  const std::vector<double> &y, double tolerance,
                                                  const std::vector<double> *kx, const std::vector<double> *kty);

} // namespace prima

#endif // PRIMA_CERTIFICATES_HPP
