#include "prima/solve_status.hpp"

namespace prima {

const char *SolveStatusName(SolveStatus status) {
	switch (status) {
	case SolveStatus::OPTIMAL:
		return "Optimal";
	case SolveStatus::PRIMAL_INFEASIBLE:
		return "PrimalInfeasible";
	case SolveStatus::DUAL_INFEASIBLE:
		return "DualInfeasible";
	case SolveStatus::ITERATION_LIMIT:
		return "IterationLimit";
	case SolveStatus::TIME_LIMIT:
		return "TimeLimit";
	case SolveStatus::NUMERICAL_ERROR:
		return "NumericalError";
	case SolveStatus::INTERRUPTED:
		return "Interrupted";
	default:
		return "Unknown";
	}
}

bool IsConclusive(SolveStatus status) {
	return (status == SolveStatus::OPTIMAL) || (status == SolveStatus::PRIMAL_INFEASIBLE) ||
	       (status == SolveStatus::DUAL_INFEASIBLE);
}

} // namespace prima
