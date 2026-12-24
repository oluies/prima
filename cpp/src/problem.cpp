#include "prima/problem.hpp"

#include <cmath>
#include <limits>
#include <string>
#include <utility>

namespace prima {

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

bool AllFinite(const std::vector<double> &v) {
	bool finite = true;
	for (const double x : v) {
		if (!std::isfinite(x)) {
			finite = false;
		}
	}
	return finite;
}

std::string Number(double v) {
	return std::to_string(v);
}

//! Append row `coefficients` times `sign`, with right-hand side sign * value; its index.
std::size_t Emit(std::vector<Triplet> &entries, std::vector<double> &rhs, const std::vector<Term> &coefficients,
                 double sign, double value) {
	const std::size_t r = rhs.size();
	for (const Term &t : coefficients) {
		entries.push_back(Triplet {r, t.variable, sign * t.coefficient});
	}
	rhs.push_back(sign * value);
	return r;
}

} // namespace

std::size_t LpProblem::NumVariables() const {
	return objective.size();
}

std::size_t LpProblem::NumConstraints() const {
	return rhs.size();
}

double LpProblem::PrimalObjective(const std::vector<double> &x) const {
	Require(x.size() == objective.size(), "PrimalObjective: x has the wrong length");
	double s = objective_offset;
	for (std::size_t i = 0U; i < objective.size(); i++) {
		s += objective[i] * x[i];
	}
	return s;
}

Status LpProblem::CheckShape() const {
	Status matrix = constraint_matrix.CheckShape();
	if (!matrix.IsOk()) {
		return matrix;
	}
	const std::size_t n = objective.size();
	const std::size_t m = rhs.size();
	if ((constraint_matrix.cols != n) || (constraint_matrix.rows != m)) {
		return Status::Failure("the matrix is " + std::to_string(constraint_matrix.rows) + " by " +
		                       std::to_string(constraint_matrix.cols) + " for " + std::to_string(m) + " rows and " +
		                       std::to_string(n) + " variables");
	}
	if ((lower.size() != n) || (upper.size() != n)) {
		return Status::Failure("bounds have " + std::to_string(lower.size()) + " and " + std::to_string(upper.size()) +
		                       " entries for " + std::to_string(n) + " variables");
	}
	if (num_equalities > m) {
		return Status::Failure(std::to_string(num_equalities) + " equalities among " + std::to_string(m) + " rows");
	}
	return Status::Ok();
}

Expected<LpProblem> LpProblem::FromCsr(std::vector<double> objective, double objective_offset,
                                       const std::vector<std::size_t> &indptr, const std::vector<std::size_t> &indices,
                                       const std::vector<double> &values, std::vector<double> rhs,
                                       std::size_t num_equalities, std::vector<double> lower,
                                       std::vector<double> upper) {
	const std::size_t n = objective.size();
	const std::size_t m = rhs.size();
	if ((lower.size() != n) || (upper.size() != n)) {
		return Expected<LpProblem>::Failure("bounds have " + std::to_string(lower.size()) + " and " +
		                                    std::to_string(upper.size()) + " entries for " + std::to_string(n) +
		                                    " variables");
	}
	if (num_equalities > m) {
		return Expected<LpProblem>::Failure(std::to_string(num_equalities) + " equalities among " + std::to_string(m) +
		                                    " rows");
	}
	if ((!std::isfinite(objective_offset)) || (!AllFinite(objective))) {
		return Expected<LpProblem>::Failure("the objective is not finite");
	}
	if (!AllFinite(rhs)) {
		return Expected<LpProblem>::Failure("the right-hand side is not finite");
	}
	for (std::size_t j = 0U; j < n; j++) {
		const double l = lower[j];
		const double u = upper[j];
		if (std::isnan(l) || std::isnan(u) || (l > u) || (l == INF) || (u == -INF)) {
			return Expected<LpProblem>::Failure("variable " + std::to_string(j) + " has an empty or invalid box [" +
			                                    Number(l) + ", " + Number(u) + "]");
		}
	}
	if ((indptr.size() != (m + 1U)) || (indptr[0] != 0U) || (indices.size() != values.size())) {
		return Expected<LpProblem>::Failure(
		    "the matrix is not CSR with one pointer per row and one more, starting at 0");
	}
	std::vector<Triplet> triplets;
	triplets.reserve(values.size());
	for (std::size_t r = 0U; r < m; r++) {
		const std::size_t start = indptr[r];
		const std::size_t end = indptr[r + 1U];
		if ((start > end) || (end > values.size())) {
			return Expected<LpProblem>::Failure("row " + std::to_string(r) + "'s pointers [" + std::to_string(start) +
			                                    ", " + std::to_string(end) + ") are out of order or range");
		}
		for (std::size_t k = start; k < end; k++) {
			const std::size_t c = indices[k];
			const double v = values[k];
			if (c >= n) {
				return Expected<LpProblem>::Failure("row " + std::to_string(r) + " has column " + std::to_string(c) +
				                                    ", outside [0, " + std::to_string(n) + ")");
			}
			if (!std::isfinite(v)) {
				return Expected<LpProblem>::Failure("the entry at (" + std::to_string(r) + ", " + std::to_string(c) +
				                                    ") is not finite");
			}
			triplets.push_back(Triplet {r, c, v});
		}
	}
	// The rows above cannot run past the entries, but they can stop short of them, and the
	// entries after the last pointer would be dropped without a word.
	if (indptr[m] != values.size()) {
		return Expected<LpProblem>::Failure("the row pointers end at " + std::to_string(indptr[m]) +
		                                    ", before the last of the " + std::to_string(values.size()) + " entries");
	}
	Expected<SparseMatrix> matrix = SparseMatrix::FromTriplets(m, n, std::move(triplets));
	if (!matrix.HasValue()) {
		return Expected<LpProblem>::Failure(matrix.Message());
	}
	LpProblem p;
	p.objective = std::move(objective);
	p.objective_offset = objective_offset;
	p.constraint_matrix = std::move(matrix.Value());
	p.rhs = std::move(rhs);
	p.num_equalities = num_equalities;
	p.lower = std::move(lower);
	p.upper = std::move(upper);
	return Expected<LpProblem>::Ok(std::move(p));
}

std::vector<double> OriginalDuals(const std::vector<RowExpansion> &expansions, const std::vector<double> &standard) {
	std::vector<double> duals;
	duals.reserve(expansions.size());
	for (const RowExpansion &e : expansions) {
		switch (e.kind) {
		case RowExpansionKind::DIRECT:
			duals.push_back(standard[e.first]);
			break;
		case RowExpansionKind::NEGATED:
			duals.push_back(-standard[e.first]);
			break;
		case RowExpansionKind::RANGE:
			duals.push_back(standard[e.first] - standard[e.second]);
			break;
		default:
			duals.push_back(0.0);
			break;
		}
	}
	return duals;
}

LpBuilder::LpBuilder(std::size_t num_variables)
    : objective_(num_variables, 0.0), lower_(num_variables, -INF), upper_(num_variables, INF), offset_(0.0) {
}

std::size_t LpBuilder::NumVariables() const {
	return objective_.size();
}

Expected<std::size_t> LpBuilder::AddVariable(double lo, double hi, double cost) {
	if (!(lo <= hi)) {
		return Expected<std::size_t>::Failure("new variable has empty bound interval [" + Number(lo) + ", " +
		                                      Number(hi) + "]");
	}
	objective_.push_back(cost);
	lower_.push_back(lo);
	upper_.push_back(hi);
	return Expected<std::size_t>::Ok(objective_.size() - 1U);
}

Status LpBuilder::ObjectiveCoefficient(std::size_t variable, double value) {
	const Status ok = Check(variable);
	if (ok.IsOk()) {
		objective_[variable] = value;
	}
	return ok;
}

void LpBuilder::ObjectiveOffset(double value) {
	offset_ = value;
}

Status LpBuilder::Bounds(std::size_t variable, double lo, double hi) {
	Status ok = Check(variable);
	if (!ok.IsOk()) {
		return ok;
	}
	if (!(lo <= hi)) {
		return Status::Failure("variable " + std::to_string(variable) + " has empty bound interval [" + Number(lo) +
		                       ", " + Number(hi) + "]");
	}
	lower_[variable] = lo;
	upper_[variable] = hi;
	return Status::Ok();
}

Status LpBuilder::Constraint(std::vector<Term> coefficients, double lo, double hi) {
	if (!(lo <= hi)) {
		return Status::Failure("constraint has empty range [" + Number(lo) + ", " + Number(hi) + "]");
	}
	if ((lo == -INF) && (hi == INF)) {
		return Status::Failure("constraint is unbounded on both sides and would have no effect");
	}
	for (const Term &t : coefficients) {
		const Status ok = Check(t.variable);
		if (!ok.IsOk()) {
			return ok;
		}
	}
	rows_.push_back(Row {std::move(coefficients), lo, hi});
	return Status::Ok();
}

Status LpBuilder::Equality(std::vector<Term> coefficients, double value) {
	return Constraint(std::move(coefficients), value, value);
}

Status LpBuilder::GreaterThan(std::vector<Term> coefficients, double lo) {
	return Constraint(std::move(coefficients), lo, INF);
}

Status LpBuilder::LessThan(std::vector<Term> coefficients, double hi) {
	return Constraint(std::move(coefficients), -INF, hi);
}

Status LpBuilder::Check(std::size_t variable) const {
	if (variable >= objective_.size()) {
		return Status::Failure("variable index " + std::to_string(variable) + " out of range [0, " +
		                       std::to_string(objective_.size()) + ")");
	}
	return Status::Ok();
}

Expected<BuiltProblem> LpBuilder::Build() const {
	std::vector<Triplet> entries;
	std::vector<double> rhs;
	std::vector<RowExpansion> expansions(rows_.size());
	for (std::size_t i = 0U; i < rows_.size(); i++) {
		const Row &row = rows_[i];
		if (row.lo == row.hi) {
			expansions[i] =
			    RowExpansion {RowExpansionKind::DIRECT, Emit(entries, rhs, row.coefficients, 1.0, row.lo), 0U};
		}
	}
	const std::size_t num_equalities = rhs.size();
	for (std::size_t i = 0U; i < rows_.size(); i++) {
		const Row &row = rows_[i];
		if (row.lo != row.hi) {
			const bool has_lo = (row.lo != -INF);
			const bool has_hi = (row.hi != INF);
			if (has_lo && has_hi) {
				const std::size_t a = Emit(entries, rhs, row.coefficients, 1.0, row.lo);
				const std::size_t b = Emit(entries, rhs, row.coefficients, -1.0, row.hi);
				expansions[i] = RowExpansion {RowExpansionKind::RANGE, a, b};
			} else if (has_lo) {
				expansions[i] =
				    RowExpansion {RowExpansionKind::DIRECT, Emit(entries, rhs, row.coefficients, 1.0, row.lo), 0U};
			} else {
				expansions[i] =
				    RowExpansion {RowExpansionKind::NEGATED, Emit(entries, rhs, row.coefficients, -1.0, row.hi), 0U};
			}
		}
	}
	const std::size_t m = rhs.size();
	Expected<SparseMatrix> matrix = SparseMatrix::FromTriplets(m, objective_.size(), std::move(entries));
	if (!matrix.HasValue()) {
		return Expected<BuiltProblem>::Failure(matrix.Message());
	}
	BuiltProblem built;
	built.problem.objective = objective_;
	built.problem.objective_offset = offset_;
	built.problem.constraint_matrix = std::move(matrix.Value());
	built.problem.rhs = std::move(rhs);
	built.problem.num_equalities = num_equalities;
	built.problem.lower = lower_;
	built.problem.upper = upper_;
	built.expansions = std::move(expansions);
	return Expected<BuiltProblem>::Ok(std::move(built));
}

} // namespace prima
