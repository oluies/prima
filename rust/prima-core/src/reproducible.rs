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
