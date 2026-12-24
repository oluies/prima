//===----------------------------------------------------------------------===//
// prima/solve_status.hpp
//
// How a solve ended.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_SOLVE_STATUS_HPP
#define PRIMA_SOLVE_STATUS_HPP

#include <cstdint>

namespace prima {

enum class SolveStatus : std::uint8_t {
	OPTIMAL,
	PRIMAL_INFEASIBLE,
	DUAL_INFEASIBLE,
	ITERATION_LIMIT,
	TIME_LIMIT,
	NUMERICAL_ERROR,
	//! The caller asked the solve to stop before it reached any conclusion.
	INTERRUPTED
};

//! The name the Scala enum gives it, which the fixtures record: "Optimal", ...
[[nodiscard]] const char *SolveStatusName(SolveStatus status);

//! Whether the status settles the problem, as Scala's `isConclusive`: an optimum or a
//! certificate, as against a limit, a numerical failure or a cancellation.
[[nodiscard]] bool IsConclusive(SolveStatus status);

} // namespace prima

#endif // PRIMA_SOLVE_STATUS_HPP
