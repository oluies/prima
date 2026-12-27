//===----------------------------------------------------------------------===//
// prima/highs.hpp
//
// HiGHS behind the same types: an LpProblem in, an LpSolution out. A library of its own,
// `prima_highs`, built only with -DPRIMA_HIGHS=ON, which looks for an installed HiGHS;
// prima/prima.hpp does not include this header.
//
// HiGHS is a simplex and interior-point solver. It ends at a vertex, exact but for rounding,
// and on small and medium problems it is far faster than PDHG. The bit-for-bit agreement
// between Prima's ports says nothing about this file: it calls another solver.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_HIGHS_HPP
#define PRIMA_HIGHS_HPP

#include <cstdint>
#include <optional>

#include "prima/expected.hpp"
#include "prima/pdhg.hpp"
#include "prima/problem.hpp"

namespace prima {

struct HighsParams {
	std::optional<std::uint64_t> time_limit_millis;
	bool presolve = true;
};

//! Solve `problem` with HiGHS.
//!
//! The solution carries numbers only when the status is OPTIMAL; otherwise every vector is
//! NaN. The duals have Prima's sign, each the derivative of the objective with respect to its
//! row's right-hand side, and `kkt` is computed here from the point and the duals. `restarts`
//! is zero, and the final step size and primal weight are NaN: they mean nothing to a simplex.
//!
//! Fails on a problem whose parts do not fit together, on one too large for HiGHS's 32-bit
//! indices, and on one with a coefficient other than zero of 1e-12 or less, which HiGHS would
//! drop.
Expected<LpSolution> SolveWithHighs(const LpProblem &problem, const HighsParams &params);

} // namespace prima

#endif // PRIMA_HIGHS_HPP
