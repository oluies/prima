#include "prima/sparse.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

#include "prima/reproducible.hpp"

namespace prima {

namespace {

//! CSR from triplets already known to be in range and finite.
SparseMatrix Assemble(std::size_t rows, std::size_t cols, std::vector<Triplet> entries) {
	// Stable, so duplicates are summed in input order, as Java's object sort does.
	std::stable_sort(entries.begin(), entries.end(), [](const Triplet &a, const Triplet &b) {
		return (a.row < b.row) || ((a.row == b.row) && (a.col < b.col));
	});
	SparseMatrix m;
	m.rows = rows;
	m.cols = cols;
	m.row_ptr.assign(rows + 1U, 0U);
	m.col_indices.reserve(entries.size());
	m.values.reserve(entries.size());
	std::size_t i = 0U;
	while (i < entries.size()) {
		const std::size_t r = entries[i].row;
		const std::size_t c = entries[i].col;
		double v = entries[i].value;
		std::size_t j = i + 1U;
		while ((j < entries.size()) && (entries[j].row == r) && (entries[j].col == c)) {
			v += entries[j].value;
			j += 1U;
		}
		if (v != 0.0) {
			m.col_indices.push_back(c);
			m.values.push_back(v);
			m.row_ptr[r + 1U] += 1U;
		}
		i = j;
	}
	for (std::size_t r = 0U; r < rows; r++) {
		m.row_ptr[r + 1U] += m.row_ptr[r];
	}
	return m;
}

} // namespace

Expected<SparseMatrix> SparseMatrix::FromTriplets(std::size_t rows, std::size_t cols, std::vector<Triplet> entries) {
	for (const Triplet &t : entries) {
		if (t.row >= rows) {
			return Expected<SparseMatrix>::Failure("row index " + std::to_string(t.row) + " out of range [0, " +
			                                       std::to_string(rows) + ")");
		}
		if (t.col >= cols) {
			return Expected<SparseMatrix>::Failure("column index " + std::to_string(t.col) + " out of range [0, " +
			                                       std::to_string(cols) + ")");
		}
		if (!std::isfinite(t.value)) {
			// An infinite entry would survive construction but turn a scaling factor into zero
			// later, far from its cause.
			return Expected<SparseMatrix>::Failure("entry at (" + std::to_string(t.row) + ", " + std::to_string(t.col) +
			                                       ") is not finite");
		}
	}
	SparseMatrix m = Assemble(rows, cols, std::move(entries));
	// Each entry was finite, but Assemble sums duplicates and the sum can overflow; the check
	// above exists for what an infinite coefficient does to scaling.
	for (const double v : m.values) {
		if (!std::isfinite(v)) {
			return Expected<SparseMatrix>::Failure("duplicate entries sum to a value that is not finite");
		}
	}
	return Expected<SparseMatrix>::Ok(std::move(m));
}

Status SparseMatrix::CheckShape() const {
	if ((row_ptr.size() != (rows + 1U)) || (row_ptr[0] != 0U)) {
		return Status::Failure("the matrix does not have one row pointer per row and one more, starting at 0");
	}
	if ((col_indices.size() != values.size()) || (row_ptr[rows] != values.size())) {
		return Status::Failure("the matrix's last row pointer does not match its number of entries");
	}
	for (std::size_t r = 0U; r < rows; r++) {
		if (row_ptr[r] > row_ptr[r + 1U]) {
			return Status::Failure("row " + std::to_string(r) + "'s pointers are out of order");
		}
	}
	for (const std::size_t c : col_indices) {
		if (c >= cols) {
			return Status::Failure("column index " + std::to_string(c) + " out of range [0, " + std::to_string(cols) +
			                       ")");
		}
	}
	return Status::Ok();
}

std::size_t SparseMatrix::Nnz() const {
	return values.size();
}

void SparseMatrix::MultiplyInto(const std::vector<double> &x, std::vector<double> &out) const {
	Require(x.size() == cols, "MultiplyInto: x has the wrong length");
	Require(out.size() == rows, "MultiplyInto: out has the wrong length");
	for (std::size_t r = 0U; r < rows; r++) {
		double s = 0.0;
		for (std::size_t k = row_ptr[r]; k < row_ptr[r + 1U]; k++) {
			s += values[k] * x[col_indices[k]];
		}
		out[r] = s;
	}
}

std::vector<double> SparseMatrix::Multiply(const std::vector<double> &x) const {
	std::vector<double> out(rows, 0.0);
	MultiplyInto(x, out);
	return out;
}

SparseMatrix SparseMatrix::Transpose() const {
	std::vector<Triplet> entries;
	entries.reserve(Nnz());
	for (std::size_t r = 0U; r < rows; r++) {
		for (std::size_t k = row_ptr[r]; k < row_ptr[r + 1U]; k++) {
			entries.push_back(Triplet {col_indices[k], r, values[k]});
		}
	}
	return Assemble(cols, rows, std::move(entries));
}

double SparseMatrix::RowMaxAbs(std::size_t r) const {
	double m = 0.0;
	for (std::size_t k = row_ptr[r]; k < row_ptr[r + 1U]; k++) {
		const double a = std::fabs(values[k]);
		if (a > m) {
			m = a;
		}
	}
	return m;
}

double SparseMatrix::RowAbsPowSum(std::size_t r, double alpha) const {
	double s = 0.0;
	for (std::size_t k = row_ptr[r]; k < row_ptr[r + 1U]; k++) {
		s += reproducible::Pow(std::fabs(values[k]), alpha);
	}
	return s;
}

SparseMatrix SparseMatrix::ScaledBy(const std::vector<double> &row_scale, const std::vector<double> &col_scale) const {
	Require(row_scale.size() == rows, "ScaledBy: row_scale has the wrong length");
	Require(col_scale.size() == cols, "ScaledBy: col_scale has the wrong length");
	SparseMatrix m = *this;
	for (std::size_t r = 0U; r < rows; r++) {
		const double rs = row_scale[r];
		for (std::size_t p = row_ptr[r]; p < row_ptr[r + 1U]; p++) {
			m.values[p] = values[p] * rs * col_scale[col_indices[p]];
		}
	}
	return m;
}

double SparseMatrix::NormInf() const {
	double m = 0.0;
	for (std::size_t r = 0U; r < rows; r++) {
		double s = 0.0;
		for (std::size_t k = row_ptr[r]; k < row_ptr[r + 1U]; k++) {
			s += std::fabs(values[k]);
		}
		if (s > m) {
			m = s;
		}
	}
	return m;
}

double SparseMatrix::Norm1() const {
	return Transpose().NormInf();
}

double SparseMatrix::SpectralNormBound() const {
	return std::sqrt(Norm1() * NormInf());
}

std::vector<double> SparseMatrix::RowNorms() const {
	std::vector<double> norms(rows, 0.0);
	for (std::size_t r = 0U; r < rows; r++) {
		const double mx = RowMaxAbs(r);
		if (mx > 0.0) {
			double s = 0.0;
			for (std::size_t k = row_ptr[r]; k < row_ptr[r + 1U]; k++) {
				const double t = values[k] / mx;
				s += t * t;
			}
			norms[r] = mx * std::sqrt(s);
		}
	}
	return norms;
}

std::vector<double> SparseMatrix::ColumnNorms() const {
	std::vector<double> maxima(cols, 0.0);
	for (std::size_t k = 0U; k < col_indices.size(); k++) {
		const std::size_t c = col_indices[k];
		const double a = std::fabs(values[k]);
		if (a > maxima[c]) {
			maxima[c] = a;
		}
	}
	std::vector<double> acc(cols, 0.0);
	for (std::size_t k = 0U; k < col_indices.size(); k++) {
		const std::size_t c = col_indices[k];
		const double mx = maxima[c];
		if (mx > 0.0) {
			const double t = values[k] / mx;
			acc[c] += t * t;
		}
	}
	for (std::size_t c = 0U; c < cols; c++) {
		acc[c] = (maxima[c] > 0.0) ? (maxima[c] * std::sqrt(acc[c])) : 0.0;
	}
	return acc;
}

bool operator==(const SparseMatrix &a, const SparseMatrix &b) {
	return (a.rows == b.rows) && (a.cols == b.cols) && (a.row_ptr == b.row_ptr) && (a.col_indices == b.col_indices) &&
	       (a.values == b.values);
}

bool operator!=(const SparseMatrix &a, const SparseMatrix &b) {
	return !(a == b);
}

} // namespace prima
