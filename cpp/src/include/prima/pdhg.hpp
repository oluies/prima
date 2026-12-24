//===----------------------------------------------------------------------===//
// prima/pdhg.hpp
//
// Restarted primal-dual hybrid gradient (PDLP-style), ported from the Rust `pdhg.rs`, which
// is held bit for bit to the Scala `Pdhg`.
//
// Each piece follows its Scala counterpart in order, so the implementations take the same
// path through the same problem: diagonal scaling first, then projected PDHG steps with an
// adaptive step size, step-size-weighted averages over each restart period, a check every
// evaluation_frequency iterations for convergence, infeasibility (on the current iterate and
// on the average) and whether to restart from the current point or the average, and a primal
// weight rebalanced at each restart. Termination is judged on the original problem, not the
// scaled one.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_PDHG_HPP
#define PRIMA_PDHG_HPP

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "prima/expected.hpp"
#include "prima/kkt.hpp"
#include "prima/problem.hpp"
#include "prima/scaling.hpp"
#include "prima/solve_status.hpp"

namespace prima {

struct PdhgParams {
	double eps_abs = 1e-8;
	double eps_rel = 1e-8;
	std::size_t max_iterations = 100000U;
	std::optional<std::uint64_t> time_limit_millis;
	std::size_t evaluation_frequency = 64U;
	ScalingParams scaling;
	double infeasibility_tolerance = 1e-8;
	double restart_sufficient_reduction = 0.2;
	double restart_necessary_reduction = 0.8;
	double restart_artificial_fraction = 0.36;
	double primal_weight_smoothing = 0.5;

	//! The first thing wrong with the parameters, as the Scala case class checks them.
	Status Check() const;
};

struct LpSolution {
	SolveStatus status = SolveStatus::NUMERICAL_ERROR;
	std::vector<double> primal;
	std::vector<double> dual;
	std::vector<double> reduced_costs;
	double objective_value = 0.0;
	double dual_objective_value = 0.0;
	std::size_t iterations = 0U;
	std::size_t restarts = 0U;
	std::uint64_t solve_time_millis = 0U;
	KktError kkt;
	double final_step_size = 0.0;
	double final_primal_weight = 0.0;
};

//! A starting point in the caller's coordinates, optionally with the step size and primal
//! weight a previous solve ended on.
struct WarmStart {
	std::vector<double> primal;
	std::vector<double> dual;
	std::optional<double> step_size;
	std::optional<double> primal_weight;

	//! From a previous solution. Refuses one whose vectors are not finite.
	static Expected<WarmStart> FromSolution(const LpSolution &solution);
};

//! Solve `problem` with `params`, starting from zero.
Expected<LpSolution> Solve(const LpProblem &problem, const PdhgParams &params);

//! Solve with an optional warm start (nullptr for none) and an optional cancellation flag
//! (nullptr for none), read at each checkpoint: once it is set the solve stops with
//! SolveStatus::INTERRUPTED.
Expected<LpSolution> SolveWith(const LpProblem &problem, const PdhgParams &params, const WarmStart *warm_start,
                               const std::atomic<bool> *cancelled);

} // namespace prima

#endif // PRIMA_PDHG_HPP
