#include "prima/highs.hpp"

#include <algorithm>
#include <chrono>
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

//! One run of HiGHS, or null if it failed to take the problem or to run. The time limit is
//! what is left of it since `start`.
Highs Run(const LpProblem &problem, const HighsParams &params, bool presolve, Clock::time_point start) {
	const SparseMatrix &a = problem.constraint_matrix;
	const std::vector<HighsInt> starts = Indices(a.row_ptr);
	const std::vector<HighsInt> columns = Indices(a.col_indices);
	// `A x = q` for the equalities, `A x >= q` for the rest.
	std::vector<double> row_upper(problem.NumConstraints(), std::numeric_limits<double>::infinity());
	for (std::size_t r = 0U; r < problem.num_equalities; ++r) {
		row_upper[r] = problem.rhs[r];
	}

	Highs highs(Highs_create());
	bool ok = Highs_setBoolOptionValue(highs.get(), "output_flag", 0) != kHighsStatusError;
	if (!presolve) {
		ok = (Highs_setStringOptionValue(highs.get(), "presolve", "off") != kHighsStatusError) && ok;
	}
	if (params.time_limit_millis.has_value()) {
		const double limit = static_cast<double>(params.time_limit_millis.value()) / 1000.0;
		const double spent = std::chrono::duration<double>(Clock::now() - start).count();
		ok = (Highs_setDoubleOptionValue(highs.get(), "time_limit", std::max(0.0, limit - spent)) !=
		      kHighsStatusError) &&
		     ok;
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

	const Clock::time_point start = Clock::now();
	Highs highs = Run(problem, params, params.presolve, start);
	if (params.presolve && (highs != nullptr) &&
	    (Highs_getModelStatus(highs.get()) == kHighsModelStatusUnboundedOrInfeasible)) {
		// Presolve can prove "one of the two" without learning which. The simplex tells.
		highs = Run(problem, params, false, start);
	}

	const double nan = std::numeric_limits<double>::quiet_NaN();
	LpSolution solution;
	solution.primal.assign(n, nan);
	solution.dual.assign(m, nan);
	solution.reduced_costs.assign(n, nan);
	solution.kkt = KktError {nan, nan, nan, nan};
	solution.final_step_size = nan;
	solution.final_primal_weight = nan;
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
	}
	solution.objective_value = solution.kkt.primal_objective;
	solution.dual_objective_value = solution.kkt.dual_objective;
	solution.solve_time_millis =
	    static_cast<std::uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - start).count());
	return Expected<LpSolution>::Ok(std::move(solution));
}

} // namespace prima
