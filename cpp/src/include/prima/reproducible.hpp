//===----------------------------------------------------------------------===//
// prima/reproducible.hpp
//
// The functions on the solver path whose last bit differs between libraries, computed
// exactly as the Scala implementation's `Reproducible` computes them (and the Rust port's
// `reproducible.rs`):
//
// - Pow is fdlibm's e_pow.c, the algorithm Java's StrictMath.pow implements, ported from
//   the Rust `libm` crate's port of it. The platform's std::pow is not used: libm
//   implementations disagree in the last bit often enough to send PDHG down another path.
// - Hypot uses only correctly rounded IEEE operations, scaled by the larger argument.
// - Min and Max are java.lang.Math's: NaN if either argument is NaN, and -0.0 below 0.0.
//   std::fmin and std::fmax return the other argument for a NaN.
// - JavaRound is java.lang.Math.round(double) as a double: ties towards +infinity.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_REPRODUCIBLE_HPP
#define PRIMA_REPRODUCIBLE_HPP

namespace prima {
namespace reproducible {

[[nodiscard]] double Pow(double x, double y);
[[nodiscard]] double Hypot(double a, double b);
[[nodiscard]] double Min(double a, double b);
[[nodiscard]] double Max(double a, double b);
[[nodiscard]] double JavaRound(double x);

} // namespace reproducible
} // namespace prima

#endif // PRIMA_REPRODUCIBLE_HPP
