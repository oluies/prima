//===----------------------------------------------------------------------===//
// kernels.hpp (internal)
//
// The float64 vector operations PDHG runs on: the Scala `ScalaKernels`, the Rust
// `F64Kernels`. Every operation is the same arithmetic in the same order as the reference;
// a multiply and an add are never fused (the build passes -ffp-contract=off).
//
// An operation that writes into one of its own inputs in Scala (axpby(w, x, 1, s, s)) is
// AxpbyInto here. IEEE addition is commutative, so a*x + b*y written in place is the same
// number.
//
// Preconditions, for all: the vectors have the lengths the operation implies.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_KERNELS_HPP
#define PRIMA_KERNELS_HPP

#include <cstddef>
#include <vector>

#include "prima/sparse.hpp"

namespace prima {
namespace kernels {

//! out = a x
void Spmv(const SparseMatrix &a, const std::vector<double> &x, std::vector<double> &out);
//! out = alpha x + beta y
void Axpby(double alpha, const std::vector<double> &x, double beta, const std::vector<double> &y,
           std::vector<double> &out);
//! y = alpha x + beta y
void AxpbyInto(double alpha, const std::vector<double> &x, double beta, std::vector<double> &y);
//! out = alpha x
void ScaleInto(double alpha, const std::vector<double> &x, std::vector<double> &out);
[[nodiscard]] double Dot(const std::vector<double> &x, const std::vector<double> &y);
[[nodiscard]] double SquaredNorm(const std::vector<double> &x);
//! out = clamp(x - tau (c - K' y), lower, upper)
void PrimalStep(const std::vector<double> &x, const std::vector<double> &kty, const std::vector<double> &cost,
                const std::vector<double> &lower, const std::vector<double> &upper, double tau,
                std::vector<double> &out);
//! out = y + sigma (q - K xBar), projected onto the dual cone past the equalities.
void DualStep(const std::vector<double> &y, const std::vector<double> &kx_bar, const std::vector<double> &rhs,
              double sigma, std::size_t num_equalities, std::vector<double> &out);

} // namespace kernels
} // namespace prima

#endif // PRIMA_KERNELS_HPP
