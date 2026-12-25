#include "kernels.hpp"

namespace prima {
namespace kernels {

namespace {

//! step clamped into [lower, upper], the comparisons in the Scala order: a NaN step is
//! neither below nor above and passes through, as it does there.
double Clamp(double step, double lower, double upper) {
	if (step < lower) {
		return lower;
	}
	return (step > upper) ? upper : step;
}

} // namespace

void Spmv(const SparseMatrix &a, const std::vector<double> &x, std::vector<double> &out) {
	a.MultiplyInto(x, out);
}

void Axpby(double alpha, const std::vector<double> &x, double beta, const std::vector<double> &y,
           std::vector<double> &out) {
	Require((x.size() == out.size()) && (y.size() == out.size()), "Axpby: length mismatch");
	for (std::size_t i = 0U; i < out.size(); i++) {
		out[i] = alpha * x[i] + beta * y[i];
	}
}

void AxpbyInto(double alpha, const std::vector<double> &x, double beta, std::vector<double> &y) {
	Require(x.size() == y.size(), "AxpbyInto: length mismatch");
	for (std::size_t i = 0U; i < y.size(); i++) {
		y[i] = alpha * x[i] + beta * y[i];
	}
}

void ScaleInto(double alpha, const std::vector<double> &x, std::vector<double> &out) {
	Require(x.size() == out.size(), "ScaleInto: length mismatch");
	for (std::size_t i = 0U; i < out.size(); i++) {
		out[i] = alpha * x[i];
	}
}

double Dot(const std::vector<double> &x, const std::vector<double> &y) {
	Require(x.size() == y.size(), "Dot: length mismatch");
	double s = 0.0;
	for (std::size_t i = 0U; i < x.size(); i++) {
		s += x[i] * y[i];
	}
	return s;
}

double SquaredNorm(const std::vector<double> &x) {
	double s = 0.0;
	for (const double v : x) {
		s += v * v;
	}
	return s;
}

NormsAndDot SquaredNormsAndDot(const std::vector<double> &x, const std::vector<double> &y,
                               const std::vector<double> &z) {
	Require(y.size() == z.size(), "SquaredNormsAndDot: length mismatch");
	const std::size_t common = (x.size() < y.size()) ? x.size() : y.size();
	double xx = 0.0;
	double yy = 0.0;
	double yz = 0.0;
	for (std::size_t i = 0U; i < common; i++) {
		xx += x[i] * x[i];
		yy += y[i] * y[i];
		yz += y[i] * z[i];
	}
	// One of these two loops has nothing left to do.
	for (std::size_t i = common; i < x.size(); i++) {
		xx += x[i] * x[i];
	}
	for (std::size_t i = common; i < y.size(); i++) {
		yy += y[i] * y[i];
		yz += y[i] * z[i];
	}
	return NormsAndDot {xx, yy, yz};
}

void PrimalStep(const std::vector<double> &x, const std::vector<double> &kty, const std::vector<double> &cost,
                const std::vector<double> &lower, const std::vector<double> &upper, double tau,
                std::vector<double> &out) {
	Require((x.size() == out.size()) && (kty.size() == out.size()) && (cost.size() == out.size()) &&
	            (lower.size() == out.size()) && (upper.size() == out.size()),
	        "PrimalStep: length mismatch");
	for (std::size_t i = 0U; i < out.size(); i++) {
		const double step = x[i] - tau * (cost[i] - kty[i]);
		out[i] = Clamp(step, lower[i], upper[i]);
	}
}

void DualStep(const std::vector<double> &y, const std::vector<double> &kx_bar, const std::vector<double> &rhs,
              double sigma, std::size_t num_equalities, std::vector<double> &out) {
	Require((y.size() == out.size()) && (kx_bar.size() == out.size()) && (rhs.size() == out.size()),
	        "DualStep: length mismatch");
	for (std::size_t i = 0U; i < out.size(); i++) {
		const double step = y[i] + sigma * (rhs[i] - kx_bar[i]);
		out[i] = ((i < num_equalities) || (step > 0.0)) ? step : 0.0;
	}
}

} // namespace kernels
} // namespace prima
