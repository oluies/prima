#include "prima/highs.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include <interfaces/highs_c_api.h>

#include "prima/kkt.hpp"

namespace prima {

namespace {

using Clock = std::chrono::steady_clock;

struct Destroy {
	void operator()(void *highs) const {
		Highs_destroy(highs);
	}
};
using Highs = std::unique_ptr<void, Destroy>;

std::vector<HighsInt> Indices(const std::vector<std::size_t> &from) {
	std::vector<HighsInt> to;
	to.reserve(from.size());
	for (const std::size_t v : from) {
		to.push_back(static_cast<HighsInt>(v));
	}
	return to;
}

bool Fits(std::size_t count) {
	return count <= static_cast<std::size_t>(std::numeric_limits<HighsInt>::max());
}

//! HiGHS takes a coefficient this small or smaller for zero, and cannot be told not to.
const double DROPPED = 1e-12;

//! Options that stop HiGHS from changing the problem as it reads it. By default it drops
//! coefficients up to 1e-9 and takes finite bounds from 1e20 for infinite, saying so in the log
//! at most, and then answers for the problem that is left.
bool TakeAsGiven(void *highs) {
	const double inf = std::numeric_limits<double>::infinity();
	return (Highs_setDoubleOptionValue(highs, "small_matrix_value", DROPPED) != kHighsStatusError) &&
	       (Highs_setDoubleOptionValue(highs, "large_matrix_value", inf) != kHighsStatusError) &&
	       (Highs_setDoubleOptionValue(highs, "infinite_bound", inf) != kHighsStatusError) &&
	       (Highs_setDoubleOptionValue(highs, "infinite_cost", inf) != kHighsStatusError);
}

//! HiGHS after running on the problem, or null if it failed to take the problem or to run.
Highs Run(const LpProblem &problem, const HighsParams &params) {
	const SparseMatrix &a = problem.constraint_matrix;
	const std::vector<HighsInt> starts = Indices(a.row_ptr);
	const std::vector<HighsInt> columns = Indices(a.col_indices);
	// `A x = q` for the equalities, `A x >= q` for the rest.
	std::vector<double> row_upper(problem.NumConstraints(), std::numeric_limits<double>::infinity());
	for (std::size_t r = 0U; r < problem.num_equalities; ++r) {
		row_upper[r] = problem.rhs[r];
	}

	Highs highs(Highs_create());
	// The options first: HiGHS applies them as it takes the problem.
	bool ok =
	    (Highs_setBoolOptionValue(highs.get(), "output_flag", 0) != kHighsStatusError) && TakeAsGiven(highs.get());
	if (!params.presolve) {
		ok = ok && (Highs_setStringOptionValue(highs.get(), "presolve", "off") != kHighsStatusError);
	}
	if (params.time_limit_millis.has_value()) {
		const double limit = static_cast<double>(params.time_limit_millis.value()) / 1000.0;
		ok = ok && (Highs_setDoubleOptionValue(highs.get(), "time_limit", limit) != kHighsStatusError);
	}
	ok = ok && (Highs_passLp(highs.get(), static_cast<HighsInt>(a.cols), static_cast<HighsInt>(a.rows),
	                         static_cast<HighsInt>(a.Nnz()), kHighsMatrixFormatRowwise, kHighsObjSenseMinimize,
	                         problem.objective_offset, problem.objective.data(), problem.lower.data(),
	                         problem.upper.data(), problem.rhs.data(), row_upper.data(), starts.data(), columns.data(),
	                         a.values.data()) != kHighsStatusError);
	ok = ok && (Highs_run(highs.get()) != kHighsStatusError);
	if (!ok) {
		highs.reset();
	}
	return highs;
}

SolveStatus StatusOf(const LpProblem &problem, HighsInt status) {
	SolveStatus result = SolveStatus::NUMERICAL_ERROR;
	if (status == kHighsModelStatusOptimal) {
		result = SolveStatus::OPTIMAL;
	} else if (status == kHighsModelStatusModelEmpty) {
		// No columns. The rows then say `0 = q` or `0 >= q`, which HiGHS does not look at.
		const std::vector<double> activity(problem.NumConstraints(), 0.0);
		const bool feasible = !(PrimalResidualSquared(problem, activity) > 0.0);
		result = feasible ? SolveStatus::OPTIMAL : SolveStatus::PRIMAL_INFEASIBLE;
	} else if (status == kHighsModelStatusInfeasible) {
		result = SolveStatus::PRIMAL_INFEASIBLE;
	} else if (status == kHighsModelStatusUnbounded) {
		result = SolveStatus::DUAL_INFEASIBLE;
	} else if (status == kHighsModelStatusTimeLimit) {
		result = SolveStatus::TIME_LIMIT;
	} else if (status == kHighsModelStatusIterationLimit) {
		result = SolveStatus::ITERATION_LIMIT;
	} else {
		// Everything else is a failure of one kind or another.
	}
	return result;
}

void SetToNan(LpSolution &solution) {
	const double nan = std::numeric_limits<double>::quiet_NaN();
	std::fill(solution.primal.begin(), solution.primal.end(), nan);
	std::fill(solution.dual.begin(), solution.dual.end(), nan);
	std::fill(solution.reduced_costs.begin(), solution.reduced_costs.end(), nan);
	solution.kkt = KktError {nan, nan, nan, nan};
	solution.final_step_size = nan;
	solution.final_primal_weight = nan;
}

std::size_t Count(const Highs &highs, const char *name) {
	HighsInt value = 0;
	const bool known = Highs_getIntInfoValue(highs.get(), name, &value) == kHighsStatusOk;
	return (known && (value > 0)) ? static_cast<std::size_t>(value) : 0U;
}

} // namespace

Expected<LpSolution> SolveWithHighs(const LpProblem &problem, const HighsParams &params) {
	const Status shape = problem.CheckShape();
	if (!shape.IsOk()) {
		return Expected<LpSolution>::From(shape);
	}
	const std::size_t n = problem.NumVariables();
	const std::size_t m = problem.NumConstraints();
	if (!Fits(n) || !Fits(m) || !Fits(problem.constraint_matrix.Nnz())) {
		return Expected<LpSolution>::Failure("the problem is too large for HiGHS's 32-bit indices");
	}

	for (const double v : problem.constraint_matrix.values) {
		if ((v != 0.0) && (std::abs(v) <= DROPPED)) {
			return Expected<LpSolution>::Failure("a coefficient is under 1e-12, which HiGHS would take for zero");
		}
	}

	const Clock::time_point start = Clock::now();
	const Highs highs = Run(problem, params);

	LpSolution solution;
	solution.primal.resize(n);
	solution.dual.resize(m);
	solution.reduced_costs.resize(n);
	SetToNan(solution);
	if (highs != nullptr) {
		solution.status = StatusOf(problem, Highs_getModelStatus(highs.get()));
		solution.iterations = Count(highs, "simplex_iteration_count") + Count(highs, "ipm_iteration_count");
	}
	if (solution.status == SolveStatus::OPTIMAL) {
		std::vector<double> activity(m, 0.0);
		if (n == 0U) {
			// HiGHS has no solution to give. Zero is optimal for every row that `0` satisfies.
			solution.dual = std::move(activity);
		} else if (Highs_getSolution(highs.get(), solution.primal.data(), solution.reduced_costs.data(),
		                             activity.data(), solution.dual.data()) == kHighsStatusError) {
			return Expected<LpSolution>::Failure("HiGHS reported an optimum and no solution");
		} else {
			// The solution is in place.
		}
		Expected<KktError> kkt = Evaluate(problem, solution.primal, solution.dual);
		if (!kkt.HasValue()) {
			return Expected<LpSolution>::Failure(kkt.Message());
		}
		solution.kkt = kkt.Value();
		if (!solution.kkt.IsFinite()) {
			// A NaN in the problem, which HiGHS lets through in the objective.
			solution.status = SolveStatus::NUMERICAL_ERROR;
			SetToNan(solution);
		}
	}
	solution.objective_value = solution.kkt.primal_objective;
	solution.dual_objective_value = solution.kkt.dual_objective;
	solution.solve_time_millis =
	    static_cast<std::uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - start).count());
	return Expected<LpSolution>::Ok(std::move(solution));
}

} // namespace prima
