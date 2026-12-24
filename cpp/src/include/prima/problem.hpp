//===----------------------------------------------------------------------===//
// prima/problem.hpp
//
// The LP in canonical form, and the builder that produces it.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_PROBLEM_HPP
#define PRIMA_PROBLEM_HPP

#include <cstddef>
#include <cstdint>
#include <vector>

#include "prima/expected.hpp"
#include "prima/sparse.hpp"

namespace prima {

//! Minimise objective . x + objective_offset subject to A[0, num_equalities) x = rhs[..],
//! A[num_equalities, m) x >= rhs[..], and lower <= x <= upper, where a bound may be infinite.
//!
//! Equalities first, so the dual cone is a suffix: their duals are free, the rest are
//! non-negative.
struct LpProblem {
	std::vector<double> objective;
	double objective_offset = 0.0;
	SparseMatrix constraint_matrix;
	std::vector<double> rhs;
	std::size_t num_equalities = 0U;
	std::vector<double> lower;
	std::vector<double> upper;

	[[nodiscard]] std::size_t NumVariables() const;
	[[nodiscard]] std::size_t NumConstraints() const;

	//! offset + c . x, summed starting from the offset as the Scala `primalObjective` does.
	//! Adding the offset last gives the same number mathematically but not always the same
	//! bits, and presolve makes the offset non-zero.
	[[nodiscard]] double PrimalObjective(const std::vector<double> &x) const;

	//! Whether every vector has the length the matrix implies and the CSR arrays are
	//! consistent. The solver entry points check this before they index anything.
	Status CheckShape() const;

	//! A problem from its parts, the matrix in CSR, checked: the error says what is wrong.
	//! Duplicate entries in a row are summed and exact zeros dropped, as FromTriplets does;
	//! column indices need not be sorted.
	static Expected<LpProblem> FromCsr(std::vector<double> objective, double objective_offset,
	                                   const std::vector<std::size_t> &indptr, const std::vector<std::size_t> &indices,
	                                   const std::vector<double> &values, std::vector<double> rhs,
	                                   std::size_t num_equalities, std::vector<double> lower,
	                                   std::vector<double> upper);
};

//! Where a row the caller added ended up in the canonical problem.
enum class RowExpansionKind : std::uint8_t {
	//! Kept as written: an equality, or a.x >= lo. Row `first`.
	DIRECT,
	//! Only an upper bound, a.x <= hi, stored as -a.x >= -hi. Row `first`.
	NEGATED,
	//! Both bounds: a.x >= lo is row `first`, -a.x >= -hi is row `second`.
	RANGE
};

struct RowExpansion {
	RowExpansionKind kind = RowExpansionKind::DIRECT;
	std::size_t first = 0U;
	std::size_t second = 0U;
};

//! The standard-form duals read back in the rows the caller added, as the Scala
//! `RowTranslation.originalDuals` does: a negated row's multiplier changes sign, and a range
//! row's is the difference of its two halves, one number for one row.
[[nodiscard]] std::vector<double> OriginalDuals(const std::vector<RowExpansion> &expansions,
                                                const std::vector<double> &standard);

//! One coefficient of a row being added.
struct Term {
	std::size_t variable = 0U;
	double coefficient = 0.0;
};

//! A problem the builder made, and where each added row went.
struct BuiltProblem {
	LpProblem problem;
	std::vector<RowExpansion> expansions;
};

//! Builds an LpProblem from rows in the caller's order, as the Scala `LpBuilder` does.
//!
//! Columns start unbounded with zero cost. Build puts equalities first, then the
//! inequalities in the order they were added; a row bounded on both sides becomes two.
class LpBuilder {
public:
	explicit LpBuilder(std::size_t num_variables);

	[[nodiscard]] std::size_t NumVariables() const;

	//! Add a column with its bounds and cost; returns its index.
	Expected<std::size_t> AddVariable(double lo, double hi, double cost);
	Status ObjectiveCoefficient(std::size_t variable, double value);
	void ObjectiveOffset(double value);
	Status Bounds(std::size_t variable, double lo, double hi);
	//! lo <= a.x <= hi; infinities for one-sided rows, lo == hi for an equality.
	Status Constraint(std::vector<Term> coefficients, double lo, double hi);
	Status Equality(std::vector<Term> coefficients, double value);
	Status GreaterThan(std::vector<Term> coefficients, double lo);
	Status LessThan(std::vector<Term> coefficients, double hi);

	Expected<BuiltProblem> Build() const;

private:
	struct Row {
		std::vector<Term> coefficients;
		double lo = 0.0;
		double hi = 0.0;
	};
	Status Check(std::size_t variable) const;

	std::vector<double> objective_;
	std::vector<double> lower_;
	std::vector<double> upper_;
	double offset_;
	std::vector<Row> rows_;
};

} // namespace prima

#endif // PRIMA_PROBLEM_HPP
