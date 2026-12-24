#include "prima/reproducible.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace prima {
namespace reproducible {

namespace {

// -- IEEE words --------------------------------------------------------------------------------
//
// fdlibm works on the two 32-bit halves of a double. The halves are read and written through
// memcpy, the one well-defined way to reinterpret an object's bytes in C++17, and the signed
// view of a word is computed arithmetically rather than by a conversion whose result C++17
// leaves implementation-defined.

std::uint64_t Bits(double x) {
	std::uint64_t u = 0U;
	static_assert(sizeof(u) == sizeof(x), "double is not 64 bits");
	std::memcpy(&u, &x, sizeof(u));
	return u;
}

double FromBits(std::uint64_t u) {
	double x = 0.0;
	std::memcpy(&x, &u, sizeof(x));
	return x;
}

std::uint32_t HighWord(double x) {
	return static_cast<std::uint32_t>(Bits(x) >> 32U);
}

std::uint32_t LowWord(double x) {
	return static_cast<std::uint32_t>(Bits(x) & 0xffffffffU);
}

double WithHighWord(double x, std::uint32_t hi) {
	return FromBits((Bits(x) & 0x00000000ffffffffU) | (static_cast<std::uint64_t>(hi) << 32U));
}

double WithLowWord(double x, std::uint32_t lo) {
	return FromBits((Bits(x) & 0xffffffff00000000U) | static_cast<std::uint64_t>(lo));
}

//! The two's-complement value of a word.
std::int32_t ToSigned(std::uint32_t u) {
	constexpr std::uint32_t SIGN_BIT = 0x80000000U;
	std::int32_t result = 0;
	if (u < SIGN_BIT) {
		result = static_cast<std::int32_t>(u);
	} else {
		// u - 2^32, as -(~u) - 1: ~u is below 2^31, so every step is in range.
		result = -static_cast<std::int32_t>(~u) - 1;
	}
	return result;
}

//! A word's bits from its signed value (modular, as unsigned conversion is defined).
std::uint32_t ToUnsigned(std::int32_t i) {
	return static_cast<std::uint32_t>(i);
}

//! A non-negative value below 2^31 as a signed word.
std::int32_t Small(std::uint32_t u) {
	return static_cast<std::int32_t>(u & 0x7fffffffU);
}

constexpr double TWO53 = 9007199254740992.0; // 0x43400000_00000000
constexpr double HUGE_VALUE = 1.0e300;
constexpr double TINY = 1.0e-300;

// Polynomial coefficients for (3/2)*(log(x)-2s-2/3*s**3).
constexpr double L1 = 5.99999999999994648725e-01;      // 0x3fe33333_33333303
constexpr double L2 = 4.28571428578550184252e-01;      // 0x3fdb6db6_db6fabff
constexpr double L3 = 3.33333329818377432918e-01;      // 0x3fd55555_518f264d
constexpr double L4 = 2.72728123808534006489e-01;      // 0x3fd17460_a91d4101
constexpr double L5 = 2.30660745775561754067e-01;      // 0x3fcd864a_93c9db65
constexpr double L6 = 2.06975017800338417784e-01;      // 0x3fca7e28_4a454eef
constexpr double P1 = 1.66666666666666019037e-01;      // 0x3fc55555_5555553e
constexpr double P2 = -2.77777777770155933842e-03;     // 0xbf66c16c_16bebd93
constexpr double P3 = 6.61375632143793436117e-05;      // 0x3f11566a_af25de2c
constexpr double P4 = -1.65339022054652515390e-06;     // 0xbebbbd41_c5d26bf1
constexpr double P5 = 4.13813679705723846039e-08;      // 0x3e663769_72bea4d0
constexpr double LG2 = 6.93147180559945286227e-01;     // 0x3fe62e42_fefa39ef
constexpr double LG2_H = 6.93147182464599609375e-01;   // 0x3fe62e43_00000000
constexpr double LG2_L = -1.90465429995776804525e-09;  // 0xbe205c61_0ca86c39
constexpr double OVT = 8.0085662595372944372e-017;     // -(1024-log2(ovfl+.5ulp))
constexpr double CP = 9.61796693925975554329e-01;      // 0x3feec709_dc3a03fd = 2/(3ln2)
constexpr double CP_H = 9.61796700954437255859e-01;    // 0x3feec709_e0000000 = (float)cp
constexpr double CP_L = -7.02846165095275826516e-09;   // 0xbe3e2fe0_145b01f5 = tail of cp_h
constexpr double IVLN2 = 1.44269504088896338700e+00;   // 0x3ff71547_652b82fe = 1/ln2
constexpr double IVLN2_H = 1.44269502162933349609e+00; // 0x3ff71547_60000000 = 24b 1/ln2
constexpr double IVLN2_L = 1.92596299112661746887e-08; // 0x3e54ae0b_f85ddf44 = 1/ln2 tail
constexpr double DP_H1 = 5.84962487220764160156e-01;   // 0x3fe2b803_40000000
constexpr double DP_L1 = 1.35003920212974897128e-08;   // 0x3E4CFDEB, 0x43CFD006

//! bp[k], dp_h[k], dp_l[k] of e_pow.c, for k in {0, 1}.
double Bp(std::int32_t k) {
	return (k == 0) ? 1.0 : 1.5;
}
double DpH(std::int32_t k) {
	return (k == 0) ? 0.0 : DP_H1;
}
double DpL(std::int32_t k) {
	return (k == 0) ? 0.0 : DP_L1;
}

//! Whether y is an integer, and its parity, for x < 0: 0 not an integer, 1 odd, 2 even.
std::int32_t IntegerKind(std::int32_t iy, std::uint32_t ly) {
	std::int32_t yisint = 0;
	if (iy >= 0x43400000) {
		yisint = 2;
	} else if (iy >= 0x3ff00000) {
		const std::int32_t k = (iy / 0x100000) - 0x3ff; // the exponent; iy >= 0
		if (k > 20) {
			const std::uint32_t shift = static_cast<std::uint32_t>(52 - k);
			const std::uint32_t j = ly >> shift;
			if ((j << shift) == ly) {
				yisint = 2 - static_cast<std::int32_t>(j & 1U);
			}
		} else if (ly == 0U) {
			const std::uint32_t shift = static_cast<std::uint32_t>(20 - k);
			const std::uint32_t uiy = static_cast<std::uint32_t>(iy);
			const std::uint32_t j = uiy >> shift;
			if ((j << shift) == uiy) {
				yisint = 2 - static_cast<std::int32_t>(j & 1U);
			}
		} else {
			// y has a fractional part in its low word.
		}
	} else {
		// |y| < 1 and not zero: not an integer.
	}
	return yisint;
}

//! log2(|x|) in two pieces, t1 + t2, for |x| not close to 1 (e_pow.c's general case).
void Log2Split(double ax_in, std::int32_t ix_in, double &t1, double &t2) {
	double ax = ax_in;
	std::int32_t ix = ix_in;
	std::int32_t n = 0;
	if (ix < 0x00100000) {
		// Subnormal x.
		ax *= TWO53;
		n -= 53;
		ix = Small(HighWord(ax));
	}
	n += (ix / 0x100000) - 0x3ff;
	const std::int32_t j = Small(ToUnsigned(ix) & 0x000fffffU);
	// Determine the interval.
	std::int32_t k = 0;
	ix = Small(ToUnsigned(j) | 0x3ff00000U); // normalise ix
	if (j <= 0x3988E) {
		k = 0; // |x| < sqrt(3/2)
	} else if (j < 0xBB67A) {
		k = 1; // |x| < sqrt(3)
	} else {
		k = 0;
		n += 1;
		ix -= 0x00100000;
	}
	ax = WithHighWord(ax, ToUnsigned(ix));

	// ss = s_h + s_l = (x-1)/(x+1) or (x-1.5)/(x+1.5)
	const double u0 = ax - Bp(k);
	const double v0 = 1.0 / (ax + Bp(k));
	const double ss = u0 * v0;
	const double s_h = WithLowWord(ss, 0U);
	// t_h = ax + bp[k], high part
	const double t_h0 =
	    WithHighWord(0.0, ((ToUnsigned(ix) >> 1U) | 0x20000000U) + 0x00080000U + (ToUnsigned(k) << 18U));
	const double t_l0 = ax - (t_h0 - Bp(k));
	const double s_l = v0 * ((u0 - s_h * t_h0) - s_h * t_l0);

	// log(ax)
	const double s2a = ss * ss;
	double r = s2a * s2a * (L1 + s2a * (L2 + s2a * (L3 + s2a * (L4 + s2a * (L5 + s2a * L6)))));
	r += s_l * (s_h + ss);
	const double s2 = s_h * s_h;
	const double t_h = WithLowWord(3.0 + s2 + r, 0U);
	const double t_l = r - ((t_h - 3.0) - s2);

	// u + v = ss * (1 + ...)
	const double u = s_h * t_h;
	const double v = s_l * t_h + t_l * ss;

	// 2/(3log2) * (ss + ...)
	const double p_h = WithLowWord(u + v, 0U);
	const double p_l = v - (p_h - u);
	const double z_h = CP_H * p_h; // cp_h + cp_l = 2/(3*log2)
	const double z_l = CP_L * p_h + p_l * CP + DpL(k);

	// log2(ax) = (ss + ...) * 2/(3*log2) = n + dp_h + z_h + z_l
	const double t = static_cast<double>(n);
	t1 = WithLowWord(((z_h + z_l) + DpH(k)) + t, 0U);
	t2 = z_l - (((t1 - t) - DpH(k)) - z_h);
}

//! 2^(p_h + p_l) times the sign s, given z = p_l + p_h in range (e_pow.c's final step).
double Exp2Split(double p_l, double p_h_in, double s) {
	double p_h = p_h_in;
	const double z0 = p_l + p_h;
	const std::uint32_t ju = HighWord(z0);
	const std::int32_t j = ToSigned(ju);
	const std::int32_t i = Small(ju);
	std::int32_t k = (i / 0x100000) - 0x3ff;
	std::int32_t n = 0;
	if (i > 0x3fe00000) {
		// |z| > 0.5: n = [z + 0.5]. Here k >= -1, so the shift is in range.
		n = j + static_cast<std::int32_t>(0x00100000U >> static_cast<std::uint32_t>(k + 1));
		k = (Small(ToUnsigned(n)) / 0x100000) - 0x3ff; // the new k for n, now >= 0
		const double t = WithHighWord(0.0, ToUnsigned(n) & ~(0x000fffffU >> static_cast<std::uint32_t>(k)));
		n = Small(((ToUnsigned(n) & 0x000fffffU) | 0x00100000U) >> static_cast<std::uint32_t>(20 - k));
		if (j < 0) {
			n = -n;
		}
		p_h -= t;
	}
	const double t = WithLowWord(p_l + p_h, 0U);
	const double u = t * LG2_H;
	const double v = (p_l - (t - p_h)) * LG2 + t * LG2_L;
	double z = u + v;
	const double w = v - (z - u);
	const double tt = z * z;
	const double t1 = z - tt * (P1 + tt * (P2 + tt * (P3 + tt * (P4 + tt * P5))));
	const double r = (z * t1) / (t1 - 2.0) - (w + z * w);
	z = 1.0 - (r - z);
	// j += n << 20, in modular arithmetic: the bits fdlibm computes in a signed int.
	const std::uint32_t jz = HighWord(z) + (ToUnsigned(n) << 20U);
	if (ToSigned(jz) < 0x00100000) {
		// Subnormal output. std::scalbn is exact up to the one final rounding IEEE requires.
		z = std::scalbn(z, n);
	} else {
		z = WithHighWord(z, jz);
	}
	return s * z;
}

} // namespace

// pow(x, y) = x**y, as fdlibm's e_pow.c computes it. Where fdlibm makes a NaN as (x-x)/(x-x),
// this returns quiet_NaN(): the same value, though not always the same sign bit, which nothing
// on the solver path reads. Its special cases, in order:
//  (anything) ** 0 is 1; 1 ** (anything) is 1; (anything except 1) ** NaN is NaN;
//  NaN ** (anything except 0) is NaN; +-(|x| > 1) ** +inf is +inf, ** -inf is +0;
//  +-(|x| < 1) ** +inf is +0, ** -inf is +inf; -1 ** +-inf is 1; and the signed zeros and
//  infinities as C99 Annex F gives them. A negative x to a non-integer power is NaN.
double Pow(double x, double y) {
	const std::uint32_t hxu = HighWord(x);
	const std::uint32_t lx = LowWord(x);
	const std::uint32_t hyu = HighWord(y);
	const std::uint32_t ly = LowWord(y);
	const std::int32_t hx = ToSigned(hxu);
	const std::int32_t hy = ToSigned(hyu);
	const std::int32_t ix = Small(hxu);
	const std::int32_t iy = Small(hyu);

	// x**0 = 1, even if x is NaN.
	if ((iy == 0) && (ly == 0U)) {
		return 1.0;
	}
	// 1**y = 1, even if y is NaN.
	if ((hx == 0x3ff00000) && (lx == 0U)) {
		return 1.0;
	}
	// NaN if either argument is NaN.
	if ((ix > 0x7ff00000) || ((ix == 0x7ff00000) && (lx != 0U)) || (iy > 0x7ff00000) ||
	    ((iy == 0x7ff00000) && (ly != 0U))) {
		return x + y;
	}

	const std::int32_t yisint = (hx < 0) ? IntegerKind(iy, ly) : 0;

	if (ly == 0U) {
		if (iy == 0x7ff00000) {
			// y is +-inf.
			double result = 0.0;
			if ((ix == 0x3ff00000) && (lx == 0U)) {
				result = 1.0; // (-1)**+-inf is 1
			} else if (ix >= 0x3ff00000) {
				result = (hy >= 0) ? y : 0.0; // (|x|>1)**+-inf = inf, 0
			} else {
				result = (hy >= 0) ? 0.0 : -y; // (|x|<1)**+-inf = 0, inf
			}
			return result;
		}
		if (iy == 0x3ff00000) {
			// y is +-1.
			return (hy >= 0) ? x : (1.0 / x);
		}
		if (hy == 0x40000000) {
			return x * x; // y is 2
		}
		if ((hy == 0x3fe00000) && (hx >= 0)) {
			return std::sqrt(x); // y is 0.5 and x >= +0
		}
	}

	const double ax = std::fabs(x);
	if ((lx == 0U) && ((ix == 0x7ff00000) || (ix == 0) || (ix == 0x3ff00000))) {
		// x is +-0, +-inf or +-1.
		double z = ax;
		if (hy < 0) {
			z = 1.0 / z;
		}
		if (hx < 0) {
			if ((ix == 0x3ff00000) && (yisint == 0)) {
				z = std::numeric_limits<double>::quiet_NaN(); // (-1)**non-int is NaN
			} else if (yisint == 1) {
				z = -z; // (x<0)**odd = -(|x|**odd)
			} else {
				// An even power of a negative x keeps |x|**y.
			}
		}
		return z;
	}

	double s = 1.0; // the sign of the result
	if (hx < 0) {
		if (yisint == 0) {
			return std::numeric_limits<double>::quiet_NaN(); // (x<0)**(non-int) is NaN
		}
		if (yisint == 1) {
			s = -1.0; // (x<0)**(odd int)
		}
	}

	double t1 = 0.0;
	double t2 = 0.0;
	if (iy > 0x41e00000) {
		// |y| > 2**31.
		if (iy > 0x43f00000) {
			// |y| > 2**64: must overflow or underflow.
			if (ix <= 0x3fefffff) {
				return (hy < 0) ? (HUGE_VALUE * HUGE_VALUE) : (TINY * TINY);
			}
			// e_pow.c tests ix >= 0x3ff00000 here, which always holds once ix > 0x3fefffff.
			return (hy > 0) ? (HUGE_VALUE * HUGE_VALUE) : (TINY * TINY);
		}
		// Over- or underflow if x is not close to one.
		if (ix < 0x3fefffff) {
			return (hy < 0) ? (s * HUGE_VALUE * HUGE_VALUE) : (s * TINY * TINY);
		}
		if (ix > 0x3ff00000) {
			return (hy > 0) ? (s * HUGE_VALUE * HUGE_VALUE) : (s * TINY * TINY);
		}
		// Now |1-x| is tiny <= 2**-20, enough to compute log(x) by x-x^2/2+x^3/3-x^4/4.
		const double t = ax - 1.0; // t has 20 trailing zeros
		const double w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25));
		const double u = IVLN2_H * t; // ivln2_h has 21 significant bits
		const double v = t * IVLN2_L - w * IVLN2;
		t1 = WithLowWord(u + v, 0U);
		t2 = v - (t1 - u);
	} else {
		Log2Split(ax, ix, t1, t2);
	}

	// Split y into y1 + y2 and compute (y1 + y2) * (t1 + t2).
	const double y1 = WithLowWord(y, 0U);
	const double p_l = (y - y1) * t1 + y * t2;
	const double p_h = y1 * t1;
	const double z = p_l + p_h;
	const std::uint32_t ju = HighWord(z);
	const std::uint32_t iu = LowWord(z);
	const std::int32_t j = ToSigned(ju);

	if (j >= 0x40900000) {
		// z >= 1024
		if ((j != 0x40900000) || (iu != 0U)) {
			return s * HUGE_VALUE * HUGE_VALUE; // z > 1024: overflow
		}
		if ((p_l + OVT) > (z - p_h)) {
			return s * HUGE_VALUE * HUGE_VALUE; // overflow
		}
	} else if (Small(ju) >= 0x4090cc00) {
		// z <= -1075
		if ((ju != 0xc090cc00U) || (iu != 0U)) {
			return s * TINY * TINY; // z < -1075: underflow
		}
		if (p_l <= (z - p_h)) {
			return s * TINY * TINY; // underflow
		}
	} else {
		// In range.
	}
	return Exp2Split(p_l, p_h, s);
}

double Hypot(double a, double b) {
	const double x = std::fabs(a);
	const double y = std::fabs(b);
	if (std::isnan(x) || std::isnan(y)) {
		return std::numeric_limits<double>::quiet_NaN();
	}
	const double m = (x > y) ? x : y;
	if ((m == 0.0) || std::isinf(m)) {
		return m;
	}
	const double p = x / m;
	const double q = y / m;
	return m * std::sqrt(p * p + q * q);
}

double Min(double a, double b) {
	// a if it is NaN; b if both are zeros and b is -0.0; otherwise the smaller, b on a tie.
	const bool negative_zero_b = (a == 0.0) && (b == 0.0) && std::signbit(b);
	const bool take_a = std::isnan(a) || ((!negative_zero_b) && (a <= b));
	return take_a ? a : b;
}

double Max(double a, double b) {
	// a if it is NaN; b if both are zeros and a is -0.0; otherwise the larger, b on a tie.
	const bool negative_zero_a = (a == 0.0) && (b == 0.0) && std::signbit(a);
	const bool take_a = std::isnan(a) || ((!negative_zero_a) && (a >= b));
	return take_a ? a : b;
}

double JavaRound(double x) {
	constexpr double LONG_MAX_AS_DOUBLE = 9223372036854775807.0; // rounds to 2^63
	constexpr double LONG_MIN_AS_DOUBLE = -9223372036854775808.0;
	if (std::isnan(x)) {
		return 0.0;
	}
	if (x >= LONG_MAX_AS_DOUBLE) {
		return LONG_MAX_AS_DOUBLE;
	}
	if (x <= LONG_MIN_AS_DOUBLE) {
		return LONG_MIN_AS_DOUBLE;
	}
	const double f = std::floor(x);
	// Exact: x - floor(x) is representable for every finite x.
	return ((x - f) < 0.5) ? f : (f + 1.0);
}

} // namespace reproducible
} // namespace prima
