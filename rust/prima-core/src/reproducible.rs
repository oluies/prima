//! The two transcendental functions the solver path uses, computing exactly the bits the Scala
//! implementation's `Reproducible` computes.
//!
//! Rust's `f64::powf` and Java's `Math.pow` disagree in the last bit for 776 of the first 4,000
//! iteration numbers, which was enough for this port to take a different path from the Scala
//! one on five of seventeen fixtures. So:
//!
//! - `pow` is the `libm` crate's port of fdlibm's `e_pow.c`, the algorithm Java's
//!   `StrictMath.pow` implements; checked bit for bit against it.
//! - `hypot` uses correctly rounded IEEE operations alone, scaled by the larger argument so it
//!   cannot overflow, and so has one answer everywhere. `libm`'s `hypot` and `log` follow musl
//!   rather than fdlibm and do not match Java's.

#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    libm::pow(x, y)
}

pub fn hypot(a: f64, b: f64) -> f64 {
    let x = a.abs();
    let y = b.abs();
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    let m = if x > y { x } else { y };
    if m == 0.0 || m.is_infinite() {
        return m;
    }
    let p = x / m;
    let q = y / m;
    m * (p * p + q * q).sqrt()
}

/// `java.lang.Math.min`: NaN if either argument is NaN, and `-0.0` below `0.0`.
///
/// Not `f64::min`, which returns the other argument when one is NaN. The step-size rule meets
/// exactly that case on its first iteration -- `(1 - 1^-0.3) * limit` is `0 * inf` when the
/// measured limit is infinite -- and Java keeps the old step where Rust's `min` doubled it,
/// sending a run down a different path from there on.
pub fn min(a: f64, b: f64) -> f64 {
    if a.is_nan() {
        a
    } else if a == 0.0 && b == 0.0 && b.is_sign_negative() {
        b
    } else if a <= b {
        a
    } else {
        b
    }
}

/// `java.lang.Math.round(double)` as a double: the nearest whole number with ties towards
/// positive infinity, NaN to zero, and anything beyond `Long`'s range clamped to its ends.
///
/// Not `f64::round`, which breaks ties away from zero: Java rounds -2.5 to -2, Rust to -3.
pub fn java_round(x: f64) -> f64 {
    const LONG_MAX: f64 = 9_223_372_036_854_775_807.0; // rounds to 2^63
    const LONG_MIN: f64 = -9_223_372_036_854_775_808.0;
    if x.is_nan() {
        return 0.0;
    }
    if x >= LONG_MAX {
        return LONG_MAX;
    }
    if x <= LONG_MIN {
        return LONG_MIN;
    }
    let f = x.floor();
    // Exact: `x - floor(x)` is representable for every finite x.
    if x - f < 0.5 { f } else { f + 1.0 }
}

/// `java.lang.Math.max`: NaN if either argument is NaN, and `0.0` above `-0.0`.
pub fn max(a: f64, b: f64) -> f64 {
    if a.is_nan() {
        a
    } else if a == 0.0 && b == 0.0 && a.is_sign_negative() {
        b
    } else if a >= b {
        a
    } else {
        b
    }
}
