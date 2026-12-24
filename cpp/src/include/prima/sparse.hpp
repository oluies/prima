//===----------------------------------------------------------------------===//
// prima/sparse.hpp
//
// Compressed sparse row matrices, as the Scala `SparseMatrix` and the Rust `sparse.rs`.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_SPARSE_HPP
#define PRIMA_SPARSE_HPP

#include <cstddef>
#include <vector>

#include "prima/expected.hpp"

namespace prima {

//! One entry of a matrix being assembled.
struct Triplet {
	std::size_t row = 0U;
	std::size_t col = 0U;
	double value = 0.0;
};

//! A matrix in CSR form: row r's entries are col_indices[row_ptr[r] .. row_ptr[r+1]) with the
//! matching values, sorted by column within a row.
struct SparseMatrix {
	std::size_t rows = 0U;
	std::size_t cols = 0U;
	std::vector<std::size_t> row_ptr;
	std::vector<std::size_t> col_indices;
	std::vector<double> values;

	//! From triplets in any order, as Scala's `fromTriplets`: sorted by row then column (a
	//! stable sort, so duplicates are summed in input order), duplicates summed, and an entry
	//! that sums to exactly zero dropped. Fails on an index out of range or a non-finite value.
	static Expected<SparseMatrix> FromTriplets(std::size_t rows, std::size_t cols, std::vector<Triplet> entries);

	//! Whether the CSR arrays are consistent with each other and with rows and cols.
	Status CheckShape() const;

	[[nodiscard]] std::size_t Nnz() const;

	//! out = this * x, each row summed in column order. Preconditions: x.size() == cols,
	//! out.size() == rows.
	void MultiplyInto(const std::vector<double> &x, std::vector<double> &out) const;
	[[nodiscard]] std::vector<double> Multiply(const std::vector<double> &x) const;

	[[nodiscard]] SparseMatrix Transpose() const;

	//! The largest absolute value in row r.
	[[nodiscard]] double RowMaxAbs(std::size_t r) const;
	//! sum |a|^alpha over row r, for Pock-Chambolle scaling.
	[[nodiscard]] double RowAbsPowSum(std::size_t r, double alpha) const;
	//! diag(row_scale) * this * diag(col_scale), the same sparsity.
	[[nodiscard]] SparseMatrix ScaledBy(const std::vector<double> &row_scale,
	                                    const std::vector<double> &col_scale) const;
	//! The largest absolute row sum.
	[[nodiscard]] double NormInf() const;
	//! The largest absolute column sum.
	[[nodiscard]] double Norm1() const;
	//! sqrt(||A||_1 ||A||_inf), an upper bound on the spectral norm.
	[[nodiscard]] double SpectralNormBound() const;
	//! The Euclidean norm of each row, as max * ||row / max|| so that it cannot overflow.
	[[nodiscard]] std::vector<double> RowNorms() const;
	//! The Euclidean norm of each column, the same overflow-safe way.
	[[nodiscard]] std::vector<double> ColumnNorms() const;
};

//! Shape, structure and values equal, the values compared with == as Rust's PartialEq does.
bool operator==(const SparseMatrix &a, const SparseMatrix &b);
bool operator!=(const SparseMatrix &a, const SparseMatrix &b);

} // namespace prima

#endif // PRIMA_SPARSE_HPP
