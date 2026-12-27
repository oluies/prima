#include "prima/presolve.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "prima/kkt.hpp"
#include "prima/reproducible.hpp"

namespace prima {

namespace {

// Java's min and max, NaN and signed zeros included, as the Scala presolve uses them.
using reproducible::Max;
using reproducible::Min;

//! Whether a row or column is still in the problem. Not std::vector<bool> (rule 26.3.1).
enum class Liveness : std::uint8_t { REMOVED, LIVE };

struct Entry {
	std::size_t index = 0U;
	double value = 0.0;
};

//! The live entries of CSR row `r` of `matrix`, given which of its columns are live.
std::vector<Entry> LiveEntries(const SparseMatrix &matrix, std::size_t r, const std::vector<Liveness> &alive) {
	std::vector<Entry> entries;
	for (std::size_t p = matrix.row_ptr[r]; p < matrix.row_ptr[r + 1U]; p++) {
		const std::size_t c = matrix.col_indices[p];
		if (alive[c] == Liveness::LIVE) {
			entries.push_back(Entry {c, matrix.values[p]});
		}
	}
	return entries;
}

bool HasLiveEntry(const SparseMatrix &matrix, std::size_t r, const std::vector<Liveness> &alive) {
	bool found = false;
	for (std::size_t p = matrix.row_ptr[r]; p < matrix.row_ptr[r + 1U]; p++) {
		if (alive[matrix.col_indices[p]] == Liveness::LIVE) {
			found = true;
		}
	}
	return found;
}

//! cost - K_j'y over the rows whose duals are restored so far; rows still to come in the undo
//! log hold zero and contribute nothing yet.
double Priced(double cost, const SparseMatrix &transpose, std::size_t column, const std::vector<double> &dual) {
	double rc = cost;
	for (std::size_t p = transpose.row_ptr[column]; p < transpose.row_ptr[column + 1U]; p++) {
		rc -= transpose.values[p] * dual[transpose.col_indices[p]];
	}
	return rc;
}

//! For each original column, the bounds it had in the problem the reduced solve saw: the
//! reduced problem's for a column that survived, and on both sides the value of one that was
//! removed.
struct SeenBounds {
	std::vector<double> below;
	std::vector<double> above;
};

SeenBounds BoundsTheReducedSolveSaw(const LpProblem &original, const LpProblem &reduced,
                                    const std::vector<std::size_t> &column_map,
                                    const std::vector<PresolveResult::Undo> &undo) {
	SeenBounds seen;
	seen.below = original.lower;
	seen.above = original.upper;
	for (std::size_t j = 0U; j < column_map.size(); j++) {
		seen.below[column_map[j]] = reduced.lower[j];
		seen.above[column_map[j]] = reduced.upper[j];
	}
	for (const PresolveResult::Undo &u : undo) {
		if ((u.kind == PresolveResult::UndoKind::FIXED_COLUMN) || (u.kind == PresolveResult::UndoKind::EMPTY_COLUMN)) {
			seen.below[u.index] = u.value;
			seen.above[u.index] = u.value;
		}
	}
	return seen;
}

//! The dual of a singleton row, and what is left of its column's reduced cost. `rc` is the
//! reduced cost the row may claim, and `seen` the bounds the reduced solve saw.
void PriceSingletonRow(std::size_t num_equalities, const PresolveResult::Undo &u, const SeenBounds &seen, double rc,
                       std::vector<double> &dual, std::vector<double> &reduced) {
	const std::size_t index = u.index;
	const std::size_t column = u.column;
	const double coefficient = u.coefficient;
	const double bound = u.bound;
	// A positive reduced cost is charged to the lower bound, a negative one to the upper, as
	// Evaluate and PrimalInfeasibility do.
	const double held = (rc > 0.0) ? seen.below[column] : seen.above[column];
	// Priced only when it is the bound that holds the column's cost, and only with a price in
	// the cone: a >= row cannot pull. Not by how near the point is to the bound, which is only
	// as near as the solve's tolerance: at 1e-7 that dropped the dual of a binding row (#80).
	const bool on_bound = std::fabs(held - bound) <= (1e-7 * Max(1.0, std::fabs(bound)));
	const double price = (coefficient != 0.0) ? (rc / coefficient) : 0.0;
	const bool in_cone = (index < num_equalities) || (price >= 0.0);
	// A >= row whose bound was beaten, by the column's own or by another row's, never held the
	// column: pricing it would put the dual on a right-hand side other than the binding one.
	// Left unpriced, the cost stays on the column's reduced cost.
	bool dominated = false;
	if (index >= num_equalities) {
		dominated = (coefficient > 0.0) ? (bound < seen.below[column]) : (bound > seen.above[column]);
	}
	if (on_bound && (!dominated) && (coefficient != 0.0) && (!std::isnan(rc)) && (rc != 0.0) && in_cone) {
		dual[index] = price;
		// The cost moves to the row rather than being counted twice; a second row on the
		// same column finds nothing left to claim. (Read from the column, not `rc`: for a ray
		// `rc` has no cost in it.)
		reduced[column] = reduced[column] - coefficient * price;
	} else {
		dual[index] = 0.0;
	}
}

//! The mutable state of one presolve run.
struct Reduction {
	std::vector<Liveness> col_alive;
	std::vector<Liveness> row_alive;
	std::vector<double> lower;
	std::vector<double> upper;
	//! The contribution of already-fixed variables, subtracted from each row's right-hand side.
	std::vector<double> fixed_shift;
	std::vector<double> fixed_value;
	std::vector<PresolveResult::Undo> undo;
	PresolveStats stats;
	bool infeasible = false;
	bool unbounded_if_feasible = false;
	std::vector<std::pair<std::size_t, double>> improving;
	bool changed = false;
};

//! Whether a column with these live entries can be folded into its rows at `value`. Folding
//! moves a * value to each right-hand side; where that would leave one that is not finite (the
//! product overflows, or two of them do with opposite signs) the column stays in the problem.
bool Foldable(const LpProblem &problem, const std::vector<Entry> &entries, double value, const Reduction &s) {
	bool foldable = true;
	for (const Entry &e : entries) {
		if (!std::isfinite(problem.rhs[e.index] - (s.fixed_shift[e.index] + e.value * value))) {
			foldable = false;
		}
	}
	return foldable;
}

//! Variables pinned by their own bounds carry no freedom.
void FixPinnedColumns(const LpProblem &problem, const SparseMatrix &transpose, Reduction &s) {
	for (std::size_t c = 0U; c < s.col_alive.size(); c++) {
		if ((s.col_alive[c] == Liveness::LIVE) && (s.lower[c] == s.upper[c]) && std::isfinite(s.lower[c])) {
			const double value = s.lower[c];
			const std::vector<Entry> entries = LiveEntries(transpose, c, s.row_alive);
			if (Foldable(problem, entries, value, s)) {
				s.col_alive[c] = Liveness::REMOVED;
				s.fixed_value[c] = value;
				s.stats.fixed_columns += 1U;
				PresolveResult::Undo u;
				u.kind = PresolveResult::UndoKind::FIXED_COLUMN;
				u.index = c;
				u.value = value;
				s.undo.push_back(u);
				for (const Entry &e : entries) {
					s.fixed_shift[e.index] += e.value * value;
				}
				s.changed = true;
			}
		}
	}
}

//! An empty row either holds outright or proves the problem infeasible.
void ReduceEmptyRow(const LpProblem &problem, std::size_t r, double adjusted, bool is_equality, Reduction &s) {
	// Scaled, not absolute: `adjusted` carries the rounding of every fixed column in the row,
	// which grows with the row's magnitude.
	const double magnitude = Max(std::fabs(problem.rhs[r]), std::fabs(s.fixed_shift[r]));
	const double scale = std::isfinite(magnitude) ? (1e-9 * Max(1.0, magnitude)) : 1e-9;
	const bool holds = is_equality ? (std::fabs(adjusted) <= scale) : (adjusted <= scale);
	if (!holds) {
		s.infeasible = true;
	} else {
		s.row_alive[r] = Liveness::REMOVED;
		s.stats.empty_rows += 1U;
		PresolveResult::Undo u;
		u.kind = PresolveResult::UndoKind::EMPTY_ROW;
		u.index = r;
		s.undo.push_back(u);
		s.changed = true;
	}
}

//! One entry: a bound on that variable in disguise.
void ReduceSingletonRow(std::size_t r, const Entry &entry, double adjusted, bool is_equality, Reduction &s) {
	const std::size_t col = entry.index;
	const double a = entry.value;
	const double bound = adjusted / a;
	double lo = s.lower[col];
	double hi = s.upper[col];
	if (is_equality) {
		lo = Max(lo, bound);
		hi = Min(hi, bound);
	} else if (a > 0.0) {
		lo = Max(lo, bound);
	} else {
		hi = Min(hi, bound);
	}
	// Infinite operands are compared directly: scaling by a non-finite magnitude gives NaN,
	// which would silently widen the box.
	bool contradictory = false;
	if ((!std::isfinite(lo)) || (!std::isfinite(hi))) {
		contradictory = lo > hi;
	} else {
		contradictory = lo > (hi + 1e-9 * Max(1.0, Max(std::fabs(lo), std::fabs(hi))));
	}
	if (contradictory) {
		s.infeasible = true;
	} else {
		s.lower[col] = lo;
		s.upper[col] = Max(hi, lo);
		s.row_alive[r] = Liveness::REMOVED;
		s.stats.singleton_rows += 1U;
		PresolveResult::Undo u;
		u.kind = PresolveResult::UndoKind::SINGLETON_ROW;
		u.index = r;
		u.column = col;
		u.coefficient = a;
		u.bound = bound;
		s.undo.push_back(u);
		s.changed = true;
	}
}

void ReduceRows(const LpProblem &problem, Reduction &s) {
	const SparseMatrix &matrix = problem.constraint_matrix;
	std::size_t r = 0U;
	while ((r < problem.NumConstraints()) && (!s.infeasible)) {
		if (s.row_alive[r] == Liveness::LIVE) {
			const std::vector<Entry> entries = LiveEntries(matrix, r, s.col_alive);
			const double adjusted = problem.rhs[r] - s.fixed_shift[r];
			const bool is_equality = r < problem.num_equalities;
			if (entries.empty()) {
				ReduceEmptyRow(problem, r, adjusted, is_equality, s);
			} else if ((entries.size() == 1U) && std::isfinite(adjusted / entries[0].value)) {
				ReduceSingletonRow(r, entries[0], adjusted, is_equality, s);
			} else {
				// Two or more live entries: nothing exact to do here. Nor with one whose bound
				// is not a number a double holds (the division overflows): the row stays.
			}
		}
		r += 1U;
	}
}

//! Variables in no surviving row are decided by their cost alone.
void ReduceEmptyColumns(const LpProblem &problem, const SparseMatrix &transpose, Reduction &s) {
	for (std::size_t c = 0U; c < problem.NumVariables(); c++) {
		if ((s.col_alive[c] == Liveness::LIVE) && (!HasLiveEntry(transpose, c, s.row_alive))) {
			const double cost = problem.objective[c];
			double at = 0.0;
			if (cost > 0.0) {
				at = s.lower[c];
			} else if (cost < 0.0) {
				at = s.upper[c];
			} else if (std::isfinite(s.lower[c])) {
				at = s.lower[c];
			} else if (std::isfinite(s.upper[c])) {
				at = s.upper[c];
			} else {
				at = 0.0;
			}
			s.col_alive[c] = Liveness::REMOVED;
			s.stats.empty_columns += 1U;
			PresolveResult::Undo u;
			u.kind = PresolveResult::UndoKind::EMPTY_COLUMN;
			u.index = c;
			u.reduced_cost = cost;
			if (!std::isfinite(at)) {
				// The objective runs away along this column. Unbounded only if the rest is
				// feasible, which the reduced solve settles.
				s.unbounded_if_feasible = true;
				// Down when the cost is positive (the lower bound is the infinite one).
				s.improving.emplace_back(c, (cost > 0.0) ? -1.0 : 1.0);
				// Restored at zero, or at the bound nearest it: a solve that ends without a
				// conclusion still returns a point, and that point is inside the box.
				if (s.lower[c] > 0.0) {
					u.value = s.lower[c];
				} else if (s.upper[c] < 0.0) {
					u.value = s.upper[c];
				} else {
					u.value = 0.0;
				}
			} else {
				s.fixed_value[c] = at;
				u.value = at;
			}
			s.undo.push_back(u);
			s.changed = true;
		}
	}
}

} // namespace

std::size_t PresolveStats::Total() const {
	return fixed_columns + empty_columns + empty_rows + singleton_rows;
}

PresolveResult::PresolveResult(LpProblem original, std::optional<LpProblem> reduced, PresolveStats stats,
                               std::vector<Undo> undo, std::vector<std::size_t> column_map,
                               std::vector<std::size_t> row_map, bool proven_infeasible, bool unbounded_if_feasible,
                               std::vector<std::pair<std::size_t, double>> improving_directions)
    : original_(std::move(original)), reduced_(std::move(reduced)), stats_(stats), undo_(std::move(undo)),
      column_map_(std::move(column_map)), row_map_(std::move(row_map)), proven_infeasible_(proven_infeasible),
      unbounded_if_feasible_(unbounded_if_feasible), improving_directions_(std::move(improving_directions)) {
}

const LpProblem &PresolveResult::Original() const & {
	return original_;
}

const PresolveStats &PresolveResult::Stats() const & {
	return stats_;
}

bool PresolveResult::ProvenInfeasible() const {
	return proven_infeasible_;
}

bool PresolveResult::UnboundedIfFeasible() const {
	return unbounded_if_feasible_;
}

std::optional<SolveStatus> PresolveResult::ProvenStatus() const {
	return proven_infeasible_ ? std::optional<SolveStatus>(SolveStatus::PRIMAL_INFEASIBLE) : std::nullopt;
}

const std::optional<LpProblem> &PresolveResult::Reduced() const & {
	return reduced_;
}

Expected<LpSolution> PresolveResult::Solve(const PdhgParams &params, const std::atomic<bool> *cancelled) const {
	if (!reduced_.has_value()) {
		return Expected<LpSolution>::Failure("presolve already established the status; there is nothing to solve");
	}
	Expected<LpSolution> reduced_solve = SolveWith(*reduced_, params, nullptr, cancelled);
	if (!reduced_solve.HasValue()) {
		return reduced_solve;
	}
	Expected<LpSolution> first = Restore(reduced_solve.Value());
	if ((!first.HasValue()) || (first.Value().status != SolveStatus::ITERATION_LIMIT)) {
		return first;
	}
	PdhgParams fallback = params;
	if (params.time_limit_millis.has_value()) {
		const std::uint64_t limit = *params.time_limit_millis;
		const std::uint64_t spent = first.Value().solve_time_millis;
		fallback.time_limit_millis = (spent < limit) ? (limit - spent) : 0U;
	}
	Expected<LpSolution> second = SolveWith(original_, fallback, nullptr, cancelled);
	if (!second.HasValue()) {
		return second;
	}
	const std::size_t iterations = first.Value().iterations + second.Value().iterations;
	const std::uint64_t millis = first.Value().solve_time_millis + second.Value().solve_time_millis;
	const SolveStatus fallback_status = second.Value().status;
	LpSolution kept = IsConclusive(fallback_status) ? std::move(second.Value()) : std::move(first.Value());
	// As in Scala and Rust: a fallback the caller cancelled or the clock stopped reports that,
	// with the presolved point.
	if ((fallback_status == SolveStatus::INTERRUPTED) || (fallback_status == SolveStatus::TIME_LIMIT)) {
		kept.status = fallback_status;
	}
	kept.iterations = iterations;
	kept.solve_time_millis = millis;
	return Expected<LpSolution>::Ok(std::move(kept));
}

Expected<LpSolution> PresolveResult::Restore(const LpSolution &solution) const {
	if (!reduced_.has_value()) {
		return Expected<LpSolution>::Failure(
		    "presolve already established the status; restoring a reduced solution would fabricate one");
	}
	if ((solution.primal.size() != column_map_.size()) || (solution.reduced_costs.size() != column_map_.size()) ||
	    (solution.dual.size() != row_map_.size())) {
		return Expected<LpSolution>::Failure("the solution does not fit the reduced problem");
	}
	const LpProblem &original = original_;
	const std::size_t n = original.NumVariables();
	const std::size_t m = original.NumConstraints();
	std::vector<double> primal(n, 0.0);
	std::vector<double> dual(m, 0.0);
	std::vector<double> reduced(n, 0.0);

	for (std::size_t j = 0U; j < column_map_.size(); j++) {
		primal[column_map_[j]] = solution.primal[j];
		reduced[column_map_[j]] = solution.reduced_costs[j];
	}
	for (std::size_t r = 0U; r < row_map_.size(); r++) {
		dual[row_map_[r]] = solution.dual[r];
	}

	// A PRIMAL_INFEASIBLE dual is a ray, a proof that no point satisfies the rows and the
	// bounds, and it has to stay one against the original. The reduced proof leans on the
	// bounds of the reduced problem, some of which presolve made out of singleton rows; the
	// original has those rows and not those bounds. So a singleton row is priced from the ray
	// alone (-K_j'y, no cost in it) and against the bound the reduced proof used for its
	// column, not from the reduced cost and the point, which mean nothing here.
	const bool ray = (solution.status == SolveStatus::PRIMAL_INFEASIBLE);
	const SeenBounds seen = BoundsTheReducedSolveSaw(original, *reduced_, column_map_, undo_);

	const SparseMatrix transpose = original.constraint_matrix.Transpose();
	for (std::size_t k = undo_.size(); k > 0U; k--) {
		const Undo &u = undo_[k - 1U];
		switch (u.kind) {
		case UndoKind::FIXED_COLUMN:
			primal[u.index] = u.value;
			// Now, not after the loop: the singleton rows that pinned this column come next and
			// price themselves from it.
			reduced[u.index] = Priced(original.objective[u.index], transpose, u.index, dual);
			break;
		case UndoKind::EMPTY_COLUMN:
			primal[u.index] = u.value;
			reduced[u.index] = u.reduced_cost;
			break;
		case UndoKind::EMPTY_ROW:
			dual[u.index] = 0.0;
			break;
		case UndoKind::SINGLETON_ROW: {
			const double rc = ray ? Priced(0.0, transpose, u.column, dual) : reduced[u.column];
			PriceSingletonRow(original.num_equalities, u, seen, rc, dual, reduced);
			break;
		}
		default:
			break;
		}
	}

	const SolveStatus status = (unbounded_if_feasible_ && (solution.status == SolveStatus::OPTIMAL))
	                               ? SolveStatus::DUAL_INFEASIBLE
	                               : solution.status;
	// A DUAL_INFEASIBLE result carries its certificate in `primal`: the direction, not the
	// restored feasible point.
	if (status == SolveStatus::DUAL_INFEASIBLE) {
		if (solution.status == SolveStatus::OPTIMAL) {
			// The reduced problem has an optimum, so the direction is all in the columns
			// removed as unbounded.
			std::fill(primal.begin(), primal.end(), 0.0);
		} else {
			// The reduced solve found a direction of its own, and the kept columns hold it. A
			// removed column was fixed or sat at a finite bound: it does not move along any
			// direction, and its value, which the loop above wrote, is not part of one.
			for (const Undo &u : undo_) {
				if ((u.kind == UndoKind::FIXED_COLUMN) || (u.kind == UndoKind::EMPTY_COLUMN)) {
					primal[u.index] = 0.0;
				}
			}
		}
		// Either way the columns removed as unbounded improve the objective too, and are in no
		// row the direction could break.
		for (const auto &d : improving_directions_) {
			primal[d.first] = d.second;
		}
	}
	const Expected<KktError> restored_kkt = Evaluate(original, primal, dual);
	if (!restored_kkt.HasValue()) {
		return Expected<LpSolution>::Failure(restored_kkt.Message());
	}
	LpSolution restored = solution;
	// An optimal point whose objective in the original is not finite is not a success, by the
	// test Solve puts to its own. The other verdicts do not rest on the objective.
	restored.status = ((status == SolveStatus::OPTIMAL) && (!restored_kkt.Value().IsFinite()))
	                      ? SolveStatus::NUMERICAL_ERROR
	                      : status;
	restored.objective_value = original.PrimalObjective(primal);
	restored.dual_objective_value = restored_kkt.Value().dual_objective;
	restored.kkt = restored_kkt.Value();
	restored.primal = std::move(primal);
	restored.dual = std::move(dual);
	restored.reduced_costs = std::move(reduced);
	// Unset (zero, as in a default LpSolution): the step size and primal weight the reduced
	// solve ended on are in the reduced problem's scaling, and a warm start of the original
	// must not take them.
	restored.final_step_size = 0.0;
	restored.final_primal_weight = 0.0;
	return Expected<LpSolution>::Ok(std::move(restored));
}

Expected<PresolveResult> Presolve(const LpProblem &problem) {
	return PresolveWith(problem, 20U);
}

Expected<PresolveResult> PresolveWith(const LpProblem &problem, std::size_t max_passes) {
	const Status shape = problem.CheckShape();
	if (!shape.IsOk()) {
		return Expected<PresolveResult>::From(shape);
	}
	const std::size_t n = problem.NumVariables();
	const std::size_t m = problem.NumConstraints();
	const SparseMatrix transpose = problem.constraint_matrix.Transpose();

	Reduction s;
	s.col_alive.assign(n, Liveness::LIVE);
	s.row_alive.assign(m, Liveness::LIVE);
	s.lower = problem.lower;
	s.upper = problem.upper;
	s.fixed_shift.assign(m, 0.0);
	s.fixed_value.assign(n, 0.0);

	std::size_t pass = 0U;
	s.changed = true;
	while (s.changed && (pass < max_passes) && (!s.infeasible)) {
		s.changed = false;
		pass += 1U;
		FixPinnedColumns(problem, transpose, s);
		ReduceRows(problem, s);
		if (!s.infeasible) {
			ReduceEmptyColumns(problem, transpose, s);
		}
	}

	if (s.infeasible) {
		return Expected<PresolveResult>::Ok(
		    PresolveResult(problem, std::nullopt, s.stats, {}, {}, {}, true, false, {}));
	}

	// Renumber what survives, keeping a map back to the original indices.
	std::vector<std::size_t> column_map;
	std::vector<std::size_t> row_map;
	for (std::size_t i = 0U; i < n; i++) {
		if (s.col_alive[i] == Liveness::LIVE) {
			column_map.push_back(i);
		}
	}
	for (std::size_t i = 0U; i < m; i++) {
		if (s.row_alive[i] == Liveness::LIVE) {
			row_map.push_back(i);
		}
	}
	std::vector<std::size_t> old_to_new_col(n, 0U);
	for (std::size_t k = 0U; k < column_map.size(); k++) {
		old_to_new_col[column_map[k]] = k;
	}

	LpBuilder builder(column_map.size());
	// Fixed variables contribute a constant to the objective.
	double offset = problem.objective_offset;
	for (std::size_t i = 0U; i < n; i++) {
		if (s.col_alive[i] == Liveness::REMOVED) {
			offset += problem.objective[i] * s.fixed_value[i];
		}
	}
	// Where that constant is not finite (a product overflows, or the sum does) it is left out:
	// the reduced problem has the same solutions without it, and with it no solve could end
	// OPTIMAL. Restore says so where the original's objective is what was asked for.
	builder.ObjectiveOffset(std::isfinite(offset) ? offset : problem.objective_offset);
	for (std::size_t k = 0U; k < column_map.size(); k++) {
		const std::size_t old = column_map[k];
		const Status cost = builder.ObjectiveCoefficient(k, problem.objective[old]);
		const Status box = builder.Bounds(k, s.lower[old], s.upper[old]);
		if ((!cost.IsOk()) || (!box.IsOk())) {
			return Expected<PresolveResult>::Failure(cost.IsOk() ? box.Message() : cost.Message());
		}
	}
	for (const std::size_t old : row_map) {
		std::vector<Term> terms;
		for (const Entry &e : LiveEntries(problem.constraint_matrix, old, s.col_alive)) {
			terms.push_back(Term {old_to_new_col[e.index], e.value});
		}
		const double value = problem.rhs[old] - s.fixed_shift[old];
		const Status added = (old < problem.num_equalities) ? builder.Equality(std::move(terms), value)
		                                                    : builder.GreaterThan(std::move(terms), value);
		if (!added.IsOk()) {
			return Expected<PresolveResult>::From(added);
		}
	}
	Expected<BuiltProblem> built = builder.Build();
	if (!built.HasValue()) {
		return Expected<PresolveResult>::Failure(built.Message());
	}
	return Expected<PresolveResult>::Ok(PresolveResult(problem, std::move(built.Value().problem), s.stats,
	                                                   std::move(s.undo), std::move(column_map), std::move(row_map),
	                                                   false, s.unbounded_if_feasible, std::move(s.improving)));
}

} // namespace prima
