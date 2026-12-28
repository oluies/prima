//===----------------------------------------------------------------------===//
// prima/certificates.hpp
//
// Infeasibility and unboundedness certificates, as the Scala `Certificates` computes them.
//
// Each returns a dimensionless violation, or nothing when the direction cannot be a
// certificate at all. Violations are scaled per row or per column before they are summed:
// dividing a total by one matrix norm afterwards would let a large coefficient elsewhere hide
// a genuine residual. A direction whose value is too small for its violation to count, or no more
// than rounding, is given a violation of at least 0.1, which no tolerance in use accepts.
//
// Each has a ...With form that takes the matrix's column or row norms from the caller. The
// norms depend on the matrix alone, and a solve tests for a certificate twice at every
// checkpoint, so the solver computes them once and passes them in (Scala holds them in a
// `lazy val` on the matrix). The plain forms compute the norms and call the ...With forms.
//
// Preconditions, for all: the problem passes CheckShape and each vector has the length the
// problem implies; supplied norms are the problem's own ColumnNorms() and RowNorms().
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

//! PrimalInfeasibility with the matrix's column norms supplied.
[[nodiscard]] std::optional<double> PrimalInfeasibilityWith(const LpProblem &problem, const std::vector<double> &y,
                                                            const std::vector<double> *aty,
                                                            const std::vector<double> &column_norms);

//! How far d is from proving the problem unbounded: a primal ray with c . d < 0 that keeps
//! every row and finite bound. `kd`, if given, is A d.
[[nodiscard]] std::optional<double> DualInfeasibility(const LpProblem &problem, const std::vector<double> &d,
                                                      const std::vector<double> *kd);

//! DualInfeasibility with the matrix's row norms supplied.
[[nodiscard]] std::optional<double> DualInfeasibilityWith(const LpProblem &problem, const std::vector<double> &d,
                                                          const std::vector<double> *kd,
                                                          const std::vector<double> &row_norms);

//! Primal infeasibility first, then unboundedness, each against `tolerance`.
[[nodiscard]] std::optional<SolveStatus> Classify(const LpProblem &problem, const std::vector<double> &x,
                                                  const std::vector<double> &y, double tolerance,
                                                  const std::vector<double> *kx, const std::vector<double> *kty);

//! Classify with the matrix's column and row norms supplied.
[[nodiscard]] std::optional<SolveStatus> ClassifyWith(const LpProblem &problem, const std::vector<double> &x,
                                                      const std::vector<double> &y, double tolerance,
                                                      const std::vector<double> *kx, const std::vector<double> *kty,
                                                      const std::vector<double> &column_norms,
                                                      const std::vector<double> &row_norms);

} // namespace prima

#endif // PRIMA_CERTIFICATES_HPP
