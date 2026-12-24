//===----------------------------------------------------------------------===//
// prima/presolve.hpp
//
// Presolve and postsolve with duals, ported from the Rust `presolve.rs` (the Scala
// `Presolve`).
//
// Four exact reductions, applied in passes until nothing changes: a column whose bounds
// coincide is fixed; a row with no live entries either holds outright or proves the problem
// infeasible; a row with one live entry becomes a bound on that column; a column in no live
// row is set by its cost alone. Each is logged so Restore can map a solution of the reduced
// problem back to the original, duals included, undoing them newest first, so the rows that
// caused a column to be fixed are priced after that column's reduced cost is known.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_PRESOLVE_HPP
#define PRIMA_PRESOLVE_HPP

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

#include "prima/expected.hpp"
#include "prima/pdhg.hpp"
#include "prima/problem.hpp"
#include "prima/solve_status.hpp"

namespace prima {

struct PresolveStats {
	std::size_t fixed_columns = 0U;
	std::size_t empty_columns = 0U;
	std::size_t empty_rows = 0U;
	std::size_t singleton_rows = 0U;

	[[nodiscard]] std::size_t Total() const;
};

class PresolveResult;

//! Presolve with the pass limit given: passes stop once one changes nothing, or after
//! max_passes.
Expected<PresolveResult> PresolveWith(const LpProblem &problem, std::size_t max_passes);

class PresolveResult {
public:
	//! One logged reduction, for Restore.
	enum class UndoKind : std::uint8_t { FIXED_COLUMN, EMPTY_COLUMN, EMPTY_ROW, SINGLETON_ROW };
	struct Undo {
		UndoKind kind = UndoKind::EMPTY_ROW;
		//! The column (FIXED_COLUMN, EMPTY_COLUMN) or row (EMPTY_ROW, SINGLETON_ROW).
		std::size_t index = 0U;
		//! SINGLETON_ROW: the column the row bounds.
		std::size_t column = 0U;
		//! FIXED_COLUMN, EMPTY_COLUMN: the value the column takes.
		double value = 0.0;
		//! EMPTY_COLUMN: its reduced cost.
		double reduced_cost = 0.0;
		//! SINGLETON_ROW: the row's coefficient and the bound it implies.
		double coefficient = 0.0;
		double bound = 0.0;
	};

	//! The accessors returning references are ref-qualified (rule 6.8.4): there is no reference
	//! into a temporary result to be had.
	[[nodiscard]] const LpProblem &Original() const &;
	[[nodiscard]] const LpProblem &Original() const && = delete;
	[[nodiscard]] const PresolveStats &Stats() const &;
	[[nodiscard]] const PresolveStats &Stats() const && = delete;
	[[nodiscard]] bool ProvenInfeasible() const;
	//! An improving direction was removed with its column: the original is unbounded if the
	//! rest is feasible, which only the reduced solve can say.
	[[nodiscard]] bool UnboundedIfFeasible() const;
	[[nodiscard]] std::optional<SolveStatus> ProvenStatus() const;

	//! The problem left to solve; empty when presolve already proved the status.
	[[nodiscard]] const std::optional<LpProblem> &Reduced() const &;
	[[nodiscard]] const std::optional<LpProblem> &Reduced() const && = delete;

	//! Solve the reduced problem and map the answer back, falling back to the original when
	//! the reduced solve ends at its iteration limit, as Scala's PresolveResult.solve (#27).
	//! The iterations and time reported are the sum of both solves. Fails when presolve
	//! already proved the status: there is nothing to solve.
	Expected<LpSolution> Solve(const PdhgParams &params, const std::atomic<bool> *cancelled) const;

	//! Map a solution of the reduced problem back onto the original, duals included. Fails
	//! when presolve already proved the status (restoring would fabricate a solution) or when
	//! the solution does not fit the reduced problem.
	Expected<LpSolution> Restore(const LpSolution &solution) const;

private:
	//! Only PresolveWith makes one, as in Scala and Rust: Restore uses the undo records and the
	//! maps as indices into the original, and trusts them because presolve computed them.
	friend Expected<PresolveResult> PresolveWith(const LpProblem &problem, std::size_t max_passes);

	PresolveResult(LpProblem original, std::optional<LpProblem> reduced, PresolveStats stats, std::vector<Undo> undo,
	               std::vector<std::size_t> column_map, std::vector<std::size_t> row_map, bool proven_infeasible,
	               bool unbounded_if_feasible, std::vector<std::pair<std::size_t, double>> improving_directions);

	LpProblem original_;
	std::optional<LpProblem> reduced_;
	PresolveStats stats_;
	//! In the order the reductions were made; Restore walks it backwards.
	std::vector<Undo> undo_;
	std::vector<std::size_t> column_map_;
	std::vector<std::size_t> row_map_;
	bool proven_infeasible_;
	bool unbounded_if_feasible_;
	//! Each column removed because the objective runs away along it, with the sign it runs in;
	//! their sum is the recession direction a restored DUAL_INFEASIBLE reports, as in Scala.
	std::vector<std::pair<std::size_t, double>> improving_directions_;
};

//! Reduce `problem` as far as the exact rules allow, in at most 20 passes (the Scala default).
Expected<PresolveResult> Presolve(const LpProblem &problem);

} // namespace prima

#endif // PRIMA_PRESOLVE_HPP
