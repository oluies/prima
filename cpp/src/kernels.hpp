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

//! What SquaredNormsAndDot returns.
struct NormsAndDot {
	double x_squared_norm;
	double y_squared_norm;
	double y_dot_z;
};

//! SquaredNorm(x), SquaredNorm(y) and Dot(y, z) in one pass: the three sums the step-size rule
//! takes each iteration, over the primal movement x and the dual movement y with z = K dx. x
//! may be longer or shorter than y; y and z are one length.
//!
//! Each result is to the bit what the separate function returns: the sums are independent,
//! each has its own accumulator, and each adds its terms in the separate function's order.
//! Only the loop is shared, over the indices the vectors have in common, and the longer side
//! finishes alone.
//!
//! A strict left-to-right sum is one dependency chain, so it costs a floating-point add's
//! latency per element and the compiler may not reorder it; chains in one loop overlap, so the
//! three cost about what the longest one does. On TIMES demo12 after presolve (4,469 columns,
//! 2,825 rows; 30,000 iterations; the best CPU time of 30 solves of each build, on an Apple M5
//! Pro) a solve took 1.33 s with three separate sums and 1.31 s with the two over y fused; then,
//! with the certificate norms held as well, 1.28 s with those two fused and 1.22 s with all
//! three. Solver::Step is the caller.
[[nodiscard]] NormsAndDot SquaredNormsAndDot(const std::vector<double> &x, const std::vector<double> &y,
                                             const std::vector<double> &z);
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
