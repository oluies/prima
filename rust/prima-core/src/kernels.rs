//! The vector operations PDHG runs on, behind one interface, as the Scala `Kernels` trait has
//! them: the float64 reference ([`F64Kernels`], the Scala `ScalaKernels`), a float32
//! backend ([`F32Kernels`], the Scala `Float32Kernels`), and the reference with its
//! reductions widened to SIMD lanes ([`SimdKernels`], the Scala `VectorKernels`).
//!
//! The float32 backend stands in for an accelerator without double precision. Vectors stay
//! `f64` storage, but every value an operation produces is rounded to single precision, and
//! every input is read through `as f32` first, so the arithmetic is IEEE single throughout --
//! the same operations, in the same order, as the JVM performs with `toFloat`. Rust neither
//! widens `f32` arithmetic nor fuses a multiply and an add unasked, and neither does Java, so
//! the two compute the same bits; the conformance tests hold them to it.
//!
//! An operation that writes into one of its own inputs in Scala (`axpby(w, x, 1, s, s)`) is
//! [`Kernels::axpby_into`] here, because a slice cannot be both borrowed and mutably borrowed.
//! IEEE addition is commutative, so `a*x + b*y` written in place is the same number.

use crate::sparse::SparseMatrix;

/// What a backend can do.
pub trait Kernels {
    /// The Scala backend's name: `scala-reference` or `scala-float32`.
    fn name(&self) -> &'static str;
    /// Whether the backend computes in double precision. A backend that does not needs a
    /// double-precision refinement before its answer is trusted; see [`crate::mixed_precision`].
    fn supports_float64(&self) -> bool;

    /// A host vector as the backend holds it.
    fn upload(&self, data: &[f64]) -> Vec<f64>;
    /// A matrix as the backend holds it.
    fn upload_matrix(&self, m: &SparseMatrix) -> SparseMatrix;

    /// `out = a x`.
    fn spmv(&self, a: &SparseMatrix, x: &[f64], out: &mut [f64]);
    /// `out = alpha x + beta y`.
    fn axpby(&self, alpha: f64, x: &[f64], beta: f64, y: &[f64], out: &mut [f64]);
    /// `y = alpha x + beta y`: [`Kernels::axpby`] with `out` aliasing `y`.
    fn axpby_into(&self, alpha: f64, x: &[f64], beta: f64, y: &mut [f64]);
    /// `out = alpha x`.
    fn scale(&self, alpha: f64, x: &[f64], out: &mut [f64]);
    fn dot(&self, x: &[f64], y: &[f64]) -> f64;
    fn squared_norm(&self, x: &[f64]) -> f64;
    /// `(squared_norm(x), squared_norm(y), dot(y, z))` in one pass: the three sums the
    /// step-size rule takes each iteration, over the primal movement `x` and the dual movement
    /// `y` with `z = K dx`. `x` may be longer or shorter than `y`; `y` and `z` are one length.
    ///
    /// Each result is to the bit what the separate kernel returns: the sums are independent,
    /// each has its own accumulator, and each adds its terms in the separate kernel's order.
    /// Only the loop is shared, over the indices the vectors have in common, and the longer
    /// side finishes alone.
    ///
    /// A strict left-to-right sum is one dependency chain, so it costs a floating-point add's
    /// latency per element and no compiler may reorder it; chains in one loop overlap, so the
    /// three cost about what the longest one does. On TIMES demo12 after presolve (4,469
    /// columns, 2,825 rows; 30,000 iterations; the best CPU time of 30 solves of each build, on
    /// an Apple M5 Pro) a solve took 1.50 s with three separate sums, 1.44 s with the two over
    /// `y` fused, and 1.37 s with all three, 8% in all. [`crate::pdhg`]'s step is the caller.
    ///
    /// # Panics
    /// When `y` and `z` differ in length.
    fn squared_norms_and_dot(&self, x: &[f64], y: &[f64], z: &[f64]) -> (f64, f64, f64);
    /// `out = clamp(x - tau (c - K^T y), lower, upper)`.
    #[allow(clippy::too_many_arguments)]
    fn primal_step(
        &self,
        x: &[f64],
        kty: &[f64],
        cost: &[f64],
        lower: &[f64],
        upper: &[f64],
        tau: f64,
        out: &mut [f64],
    );
    /// `out = y + sigma (q - K xBar)`, projected onto the dual cone past the equalities.
    fn dual_step(
        &self,
        y: &[f64],
        kx_bar: &[f64],
        rhs: &[f64],
        sigma: f64,
        num_equalities: usize,
        out: &mut [f64],
    );
}

/// The float64 reference.
#[derive(Clone, Copy, Debug, Default)]
pub struct F64Kernels;

impl Kernels for F64Kernels {
    fn name(&self) -> &'static str {
        "scala-reference"
    }

    fn supports_float64(&self) -> bool {
        true
    }

    fn upload(&self, data: &[f64]) -> Vec<f64> {
        data.to_vec()
    }

    fn upload_matrix(&self, m: &SparseMatrix) -> SparseMatrix {
        m.clone()
    }

    fn spmv(&self, a: &SparseMatrix, x: &[f64], out: &mut [f64]) {
        a.multiply_into(x, out);
    }

    fn axpby(&self, alpha: f64, x: &[f64], beta: f64, y: &[f64], out: &mut [f64]) {
        for i in 0..out.len() {
            out[i] = alpha * x[i] + beta * y[i];
        }
    }

    fn axpby_into(&self, alpha: f64, x: &[f64], beta: f64, y: &mut [f64]) {
        for i in 0..y.len() {
            y[i] = alpha * x[i] + beta * y[i];
        }
    }

    fn scale(&self, alpha: f64, x: &[f64], out: &mut [f64]) {
        for i in 0..out.len() {
            out[i] = alpha * x[i];
        }
    }

    fn dot(&self, x: &[f64], y: &[f64]) -> f64 {
        let mut s = 0.0;
        for i in 0..x.len() {
            s += x[i] * y[i];
        }
        s
    }

    fn squared_norm(&self, x: &[f64]) -> f64 {
        let mut s = 0.0;
        for v in x {
            s += v * v;
        }
        s
    }

    fn squared_norms_and_dot(&self, x: &[f64], y: &[f64], z: &[f64]) -> (f64, f64, f64) {
        assert_eq!(y.len(), z.len(), "squared_norms_and_dot: length mismatch");
        let common = x.len().min(y.len());
        let (mut xx, mut yy, mut yz) = (0.0, 0.0, 0.0);
        for ((a, b), c) in x[..common].iter().zip(&y[..common]).zip(&z[..common]) {
            xx += a * a;
            yy += b * b;
            yz += b * c;
        }
        // One of these two loops has nothing left to do.
        for a in &x[common..] {
            xx += a * a;
        }
        for (b, c) in y[common..].iter().zip(&z[common..]) {
            yy += b * b;
            yz += b * c;
        }
        (xx, yy, yz)
    }

    fn primal_step(
        &self,
        x: &[f64],
        kty: &[f64],
        cost: &[f64],
        lower: &[f64],
        upper: &[f64],
        tau: f64,
        out: &mut [f64],
    ) {
        for i in 0..out.len() {
            let step = x[i] - tau * (cost[i] - kty[i]);
            out[i] = clamp(step, lower[i], upper[i]);
        }
    }

    fn dual_step(
        &self,
        y: &[f64],
        kx_bar: &[f64],
        rhs: &[f64],
        sigma: f64,
        num_equalities: usize,
        out: &mut [f64],
    ) {
        for i in 0..out.len() {
            let step = y[i] + sigma * (rhs[i] - kx_bar[i]);
            out[i] = if i < num_equalities || step > 0.0 {
                step
            } else {
                0.0
            };
        }
    }
}

/// `step` clamped into `[lower, upper]`, the comparisons in the Scala order: a NaN step is
/// neither below nor above and passes through, as it does there.
#[inline]
fn clamp(step: f64, lower: f64, upper: f64) -> f64 {
    if step < lower {
        lower
    } else if step > upper {
        upper
    } else {
        step
    }
}

/// Single-precision arithmetic over `f64` storage, the Scala `Float32Kernels`.
#[derive(Clone, Copy, Debug, Default)]
pub struct F32Kernels;

/// `v.toFloat.toDouble`.
#[inline]
fn r(v: f64) -> f64 {
    v as f32 as f64
}

impl Kernels for F32Kernels {
    fn name(&self) -> &'static str {
        "scala-float32"
    }

    fn supports_float64(&self) -> bool {
        false
    }

    /// Rounded to single precision, except that an infinite bound stays infinite. (A finite
    /// value beyond `f32`'s range rounds to infinity, as `toFloat` does.)
    fn upload(&self, data: &[f64]) -> Vec<f64> {
        data.iter()
            .map(|&v| if v.is_infinite() { v } else { r(v) })
            .collect()
    }

    fn upload_matrix(&self, m: &SparseMatrix) -> SparseMatrix {
        SparseMatrix {
            values: m.values.iter().map(|&v| r(v)).collect(),
            ..m.clone()
        }
    }

    fn spmv(&self, a: &SparseMatrix, x: &[f64], out: &mut [f64]) {
        for (row, o) in out.iter_mut().enumerate().take(a.rows) {
            let mut acc = 0.0f32;
            for p in a.row_ptr[row]..a.row_ptr[row + 1] {
                acc += a.values[p] as f32 * x[a.col_indices[p]] as f32;
            }
            *o = acc as f64;
        }
    }

    fn axpby(&self, alpha: f64, x: &[f64], beta: f64, y: &[f64], out: &mut [f64]) {
        let (a, b) = (alpha as f32, beta as f32);
        for i in 0..out.len() {
            out[i] = (a * x[i] as f32 + b * y[i] as f32) as f64;
        }
    }

    fn axpby_into(&self, alpha: f64, x: &[f64], beta: f64, y: &mut [f64]) {
        let (a, b) = (alpha as f32, beta as f32);
        for i in 0..y.len() {
            y[i] = (a * x[i] as f32 + b * y[i] as f32) as f64;
        }
    }

    fn scale(&self, alpha: f64, x: &[f64], out: &mut [f64]) {
        let a = alpha as f32;
        for i in 0..out.len() {
            out[i] = (a * x[i] as f32) as f64;
        }
    }

    fn dot(&self, x: &[f64], y: &[f64]) -> f64 {
        let mut s = 0.0f32;
        for i in 0..x.len() {
            s += x[i] as f32 * y[i] as f32;
        }
        s as f64
    }

    fn squared_norm(&self, x: &[f64]) -> f64 {
        let mut s = 0.0f32;
        for &v in x {
            let v = v as f32;
            s += v * v;
        }
        s as f64
    }

    fn squared_norms_and_dot(&self, x: &[f64], y: &[f64], z: &[f64]) -> (f64, f64, f64) {
        assert_eq!(y.len(), z.len(), "squared_norms_and_dot: length mismatch");
        let common = x.len().min(y.len());
        let (mut xx, mut yy, mut yz) = (0.0f32, 0.0f32, 0.0f32);
        for ((&a, &b), &c) in x[..common].iter().zip(&y[..common]).zip(&z[..common]) {
            let (a, b) = (a as f32, b as f32);
            xx += a * a;
            yy += b * b;
            yz += b * c as f32;
        }
        for &a in &x[common..] {
            let a = a as f32;
            xx += a * a;
        }
        for (&b, &c) in y[common..].iter().zip(&z[common..]) {
            let b = b as f32;
            yy += b * b;
            yz += b * c as f32;
        }
        (xx as f64, yy as f64, yz as f64)
    }

    fn primal_step(
        &self,
        x: &[f64],
        kty: &[f64],
        cost: &[f64],
        lower: &[f64],
        upper: &[f64],
        tau: f64,
        out: &mut [f64],
    ) {
        let t = tau as f32;
        for i in 0..out.len() {
            let step = (x[i] as f32 - t * (cost[i] as f32 - kty[i] as f32)) as f64;
            out[i] = clamp(step, lower[i], upper[i]);
        }
    }

    fn dual_step(
        &self,
        y: &[f64],
        kx_bar: &[f64],
        rhs: &[f64],
        sigma: f64,
        num_equalities: usize,
        out: &mut [f64],
    ) {
        let s = sigma as f32;
        for i in 0..out.len() {
            let step = (y[i] as f32 + s * (rhs[i] as f32 - kx_bar[i] as f32)) as f64;
            out[i] = if i < num_equalities || step > 0.0 {
                step
            } else {
                0.0
            };
        }
    }
}

/// The float64 kernels with their reductions widened to `LANES` independent accumulators,
/// the Scala `VectorKernels`.
///
/// What Scala widens and what it leaves, kept: `dot` and `squared_norm` -- the reductions,
/// which no compiler will vectorise on its own because floating-point addition does not
/// associate -- and `primal_step`. The rest is [`F64Kernels`], which a compiler vectorises
/// already. Stable Rust has no portable SIMD type, but a fixed array of `LANES` accumulators
/// updated lane by lane is the shape LLVM turns into vector instructions; `LANES` is a
/// parameter so each width can be measured, as the Scala notes insist it must be.
///
/// **Not bit-identical to the scalar kernels**, by construction. A reduction into `LANES`
/// partial sums adds in a different order: the lanes in order, `0` to `LANES - 1`, then the
/// tail. Java leaves the order of `reduceLanes` unspecified and picks the lane count from the
/// machine, so there is no single Scala answer to match bit for bit either; both are held to
/// the scalar reference within a tolerance, and so is a whole solve. `primal_step` is
/// bit-identical: its clamp is applied per lane in the scalar order.
///
/// **Opt-in, and measure before choosing a width.** `examples/simd_bench.rs` on an Apple
/// Silicon machine (two doubles per hardware vector):
///
/// ```text
///             reductions   whole solve   iterations
/// scalar        1.00x        1.00x         5,184
/// simd-2        1.82x        1.04x         5,184
/// simd-4        1.83x        0.80x         6,912
/// simd-8        4.36x        1.10x         5,184
/// ```
///
/// The reductions are genuinely faster -- more independent accumulators hide the latency of
/// a floating-point add even where the hardware holds two lanes -- but a solve is dominated by
/// the scalar sparse products, and a reordered sum can lengthen PDHG's path: four lanes took
/// a third more iterations here, as the Scala notes record four lanes doing on `scigrid-de`
/// (18,624 against 14,848). So nothing selects this by default.
#[derive(Clone, Copy, Debug, Default)]
pub struct SimdKernels<const LANES: usize>;

impl<const LANES: usize> SimdKernels<LANES> {
    /// `sum of x[i] * y[i]` in `LANES` partial sums, the lanes added in order, then the tail.
    fn reduce(x: &[f64], y: &[f64]) -> f64 {
        let mut acc = [0.0f64; LANES];
        let (xs, xt) = x.as_chunks::<LANES>();
        let (ys, yt) = y.as_chunks::<LANES>();
        for (a, b) in xs.iter().zip(ys) {
            for j in 0..LANES {
                // A separate multiply and add, not `mul_add`: the scalar reference does them
                // separately, and the tolerance it is held to is for reordering, not for that.
                acc[j] += a[j] * b[j];
            }
        }
        let mut sum = 0.0;
        for v in acc {
            sum += v;
        }
        for (a, b) in xt.iter().zip(yt) {
            sum += a * b;
        }
        sum
    }
}

impl<const LANES: usize> Kernels for SimdKernels<LANES> {
    fn name(&self) -> &'static str {
        match LANES {
            2 => "simd-2",
            4 => "simd-4",
            8 => "simd-8",
            _ => "simd",
        }
    }

    fn supports_float64(&self) -> bool {
        true
    }

    fn upload(&self, data: &[f64]) -> Vec<f64> {
        F64Kernels.upload(data)
    }

    fn upload_matrix(&self, m: &SparseMatrix) -> SparseMatrix {
        F64Kernels.upload_matrix(m)
    }

    /// Scalar, for the reason the Scala notes measure: a CSR row is a gather, bound by the
    /// memory it walks, and widening its arithmetic does not move that bound.
    fn spmv(&self, a: &SparseMatrix, x: &[f64], out: &mut [f64]) {
        F64Kernels.spmv(a, x, out);
    }

    fn axpby(&self, alpha: f64, x: &[f64], beta: f64, y: &[f64], out: &mut [f64]) {
        F64Kernels.axpby(alpha, x, beta, y, out);
    }

    fn axpby_into(&self, alpha: f64, x: &[f64], beta: f64, y: &mut [f64]) {
        F64Kernels.axpby_into(alpha, x, beta, y);
    }

    fn scale(&self, alpha: f64, x: &[f64], out: &mut [f64]) {
        F64Kernels.scale(alpha, x, out);
    }

    fn dot(&self, x: &[f64], y: &[f64]) -> f64 {
        Self::reduce(x, y)
    }

    fn squared_norm(&self, x: &[f64]) -> f64 {
        Self::reduce(x, x)
    }

    /// The same `LANES` partial sums for each, added in the same order, so each result is the
    /// one the separate kernel gives. Not fused: these are already `LANES` chains each.
    fn squared_norms_and_dot(&self, x: &[f64], y: &[f64], z: &[f64]) -> (f64, f64, f64) {
        assert_eq!(y.len(), z.len(), "squared_norms_and_dot: length mismatch");
        (Self::reduce(x, x), Self::reduce(y, y), Self::reduce(y, z))
    }

    /// Lane by lane in fixed-size chunks, so the compiler can widen it; per element it is
    /// exactly the scalar step and clamp, so the result is bit-identical.
    fn primal_step(
        &self,
        x: &[f64],
        kty: &[f64],
        cost: &[f64],
        lower: &[f64],
        upper: &[f64],
        tau: f64,
        out: &mut [f64],
    ) {
        let n = out.len();
        let bound = n - n % LANES;
        let mut i = 0;
        while i < bound {
            for j in i..i + LANES {
                let step = x[j] - tau * (cost[j] - kty[j]);
                out[j] = clamp(step, lower[j], upper[j]);
            }
            i += LANES;
        }
        for j in bound..n {
            let step = x[j] - tau * (cost[j] - kty[j]);
            out[j] = clamp(step, lower[j], upper[j]);
        }
    }

    fn dual_step(
        &self,
        y: &[f64],
        kx_bar: &[f64],
        rhs: &[f64],
        sigma: f64,
        num_equalities: usize,
        out: &mut [f64],
    ) {
        F64Kernels.dual_step(y, kx_bar, rhs, sigma, num_equalities, out);
    }
}

/// Proofs for [Kani](https://model-checking.github.io/kani/), run with `cargo kani`. They are
/// about the float64 kernels, which every other backend is tested against.
#[cfg(kani)]
mod proofs {
    use super::*;

    const LENGTH: usize = 2;

    /// Any number of magnitude at most 1e100. A product of two is then at most 1e200 and a
    /// sum of a few such products is finite, so Kani's own checks, that no operation overflows
    /// or produces a NaN, hold as well as the assertions.
    fn bounded() -> f64 {
        kani::any_where(|v: &f64| v.abs() <= 1e100)
    }

    fn bounded_vector() -> [f64; LENGTH] {
        [bounded(), bounded()]
    }

    /// A primal step lands inside the variable's box, for any box (lower <= upper, either
    /// bound infinite or not) and any step size.
    #[kani::proof]
    #[kani::unwind(4)]
    fn a_primal_step_lands_in_the_box() {
        let (x, kty, cost) = (bounded_vector(), bounded_vector(), bounded_vector());
        let lower: [f64; LENGTH] = kani::any();
        let upper: [f64; LENGTH] = kani::any();
        let tau = bounded();
        let n: usize = kani::any_where(|n| *n <= LENGTH);
        for i in 0..n {
            kani::assume(lower[i] <= upper[i]);
        }
        let mut out = [0.0; LENGTH];
        F64Kernels.primal_step(
            &x[..n],
            &kty[..n],
            &cost[..n],
            &lower[..n],
            &upper[..n],
            tau,
            &mut out[..n],
        );
        for i in 0..n {
            assert!(lower[i] <= out[i] && out[i] <= upper[i]);
        }
    }

    /// A dual step leaves the multiplier of every inequality row non-negative: such a row's
    /// multiplier is the step if that is positive and zero otherwise.
    #[kani::proof]
    #[kani::unwind(4)]
    fn a_dual_step_keeps_inequality_multipliers_non_negative() {
        let (y, kx, rhs) = (bounded_vector(), bounded_vector(), bounded_vector());
        let sigma = bounded();
        let n: usize = kani::any_where(|n| *n <= LENGTH);
        let equalities: usize = kani::any_where(|e| *e <= n);
        let mut out = [0.0; LENGTH];
        F64Kernels.dual_step(
            &y[..n],
            &kx[..n],
            &rhs[..n],
            sigma,
            equalities,
            &mut out[..n],
        );
        for i in equalities..n {
            assert!(out[i] >= 0.0);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn float32_rounds_every_result_and_keeps_infinite_bounds() {
        let k = F32Kernels;
        let up = k.upload(&[0.1, f64::INFINITY, f64::NEG_INFINITY, 1e39]);
        assert_eq!(up[0], 0.1f32 as f64);
        assert_eq!(up[1], f64::INFINITY);
        assert_eq!(up[2], f64::NEG_INFINITY);
        // Finite but past f32's range: rounds to infinity, as `toFloat` does.
        assert_eq!(up[3], f64::INFINITY);
        // 0.1 + 0.2 in single precision is not the double-precision sum rounded.
        let mut out = [0.0];
        k.axpby(1.0, &[0.1], 1.0, &[0.2], &mut out);
        assert_eq!(out[0], (0.1f32 + 0.2f32) as f64);
    }

    #[test]
    fn the_in_place_form_is_the_same_number() {
        for k in [&F64Kernels as &dyn Kernels, &F32Kernels] {
            let (x, y) = ([0.3, -1.7, 2.9], [1.1, 0.4, -0.6]);
            let mut out = [0.0; 3];
            k.axpby(0.25, &x, 1.0, &y, &mut out);
            let mut y2 = y;
            k.axpby_into(0.25, &x, 1.0, &mut y2);
            assert_eq!(out.map(f64::to_bits), y2.map(f64::to_bits), "{}", k.name());
        }
    }

    /// The fused reduction is the three separate ones to the bit, on every backend, with the
    /// first vector shorter than, as long as and longer than the other two, and either side
    /// empty. Values of mixed sign and magnitude, so a sum added in any other order, or one
    /// accumulator fed another's terms, shows in the last bits.
    #[test]
    fn the_fused_reduction_is_the_three_separate_ones_to_the_bit() {
        let backends: [&dyn Kernels; 5] = [
            &F64Kernels,
            &F32Kernels,
            &SimdKernels::<2>,
            &SimdKernels::<4>,
            &SimdKernels::<8>,
        ];
        let lengths = [0, 1, 2, 3, 7, 8, 9, 64, 1000, 1001];
        for k in backends {
            for nx in lengths {
                for ny in lengths {
                    let x = values(nx, 7 + nx as u64);
                    let (y, z) = (values(ny, 31 + ny as u64), values(ny, 53 + ny as u64));
                    let (xx, yy, yz) = k.squared_norms_and_dot(&x, &y, &z);
                    let who = format!("{} at {nx} and {ny}", k.name());
                    assert_eq!(xx.to_bits(), k.squared_norm(&x).to_bits(), "{who}: x");
                    assert_eq!(yy.to_bits(), k.squared_norm(&y).to_bits(), "{who}: y");
                    assert_eq!(yz.to_bits(), k.dot(&y, &z).to_bits(), "{who}: y.z");
                }
            }
        }
        // And not vacuously: on these values the three sums differ from one another and from a
        // reversed sum, so the bit comparisons above can fail.
        let (x, y, z) = (values(1000, 1007), values(1001, 1032), values(1001, 1054));
        let (xx, yy, yz) = F64Kernels.squared_norms_and_dot(&x, &y, &z);
        assert_ne!(xx.to_bits(), yy.to_bits());
        assert_ne!(yy.to_bits(), yz.to_bits());
        let reversed: f64 = x.iter().rev().map(|v| v * v).sum();
        assert_ne!(xx.to_bits(), reversed.to_bits());
    }

    #[test]
    #[should_panic(expected = "length mismatch")]
    fn the_fused_reduction_refuses_mismatched_lengths() {
        let _ = F64Kernels.squared_norms_and_dot(&[1.0], &[1.0, 2.0], &[1.0]);
    }

    /// A deterministic sequence spread over several magnitudes and both signs.
    fn values(n: usize, seed: u64) -> Vec<f64> {
        let mut state = seed;
        (0..n)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let u = (state >> 11) as f64 / (1u64 << 53) as f64;
                (u - 0.5) * 10f64.powi((state % 7) as i32 - 3)
            })
            .collect()
    }

    fn check_lanes<const L: usize>() {
        let simd = SimdKernels::<L>;
        for n in [0, 1, L - 1, L, L + 1, 2 * L + 3, 1000, 1001] {
            let (x, y) = (values(n, 1 + n as u64), values(n, 99 + n as u64));
            // Reordering a sum of n products moves it by at most about n ulps of the sum of
            // their magnitudes; that is the whole difference allowed, and nothing more.
            let magnitude: f64 = x.iter().zip(&y).map(|(a, b)| (a * b).abs()).sum();
            let bound = (n as f64 + 1.0) * f64::EPSILON * magnitude;
            let (d, r) = (simd.dot(&x, &y), F64Kernels.dot(&x, &y));
            assert!((d - r).abs() <= bound, "simd-{L} dot at n={n}: {d} vs {r}");
            let (q, rq) = (simd.squared_norm(&x), F64Kernels.squared_norm(&x));
            let mq: f64 = x.iter().map(|v| v * v).sum();
            assert!(
                (q - rq).abs() <= (n as f64 + 1.0) * f64::EPSILON * mq,
                "simd-{L} norm at n={n}"
            );

            // Everything else is the scalar arithmetic per element, so it is held exactly --
            // the primal step's clamp included, with infinite and inverted boxes in it.
            let lower: Vec<f64> = (0..n)
                .map(|i| match i % 4 {
                    0 => f64::NEG_INFINITY,
                    1 => -0.1,
                    2 => 0.2,
                    _ => 0.0,
                })
                .collect();
            let upper: Vec<f64> = (0..n)
                .map(|i| match i % 4 {
                    0 => f64::INFINITY,
                    1 => 0.1,
                    2 => 0.1,
                    _ => 0.0,
                })
                .collect();
            let (mut a, mut b) = (vec![0.0; n], vec![0.0; n]);
            simd.primal_step(&x, &y, &x, &lower, &upper, 0.37, &mut a);
            F64Kernels.primal_step(&x, &y, &x, &lower, &upper, 0.37, &mut b);
            let bits = |v: &[f64]| v.iter().map(|f| f.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&a), bits(&b), "simd-{L} primal_step at n={n}");
            simd.dual_step(&x, &y, &x, 0.37, n / 2, &mut a);
            F64Kernels.dual_step(&x, &y, &x, 0.37, n / 2, &mut b);
            assert_eq!(bits(&a), bits(&b), "simd-{L} dual_step at n={n}");
            simd.axpby(0.3, &x, -1.7, &y, &mut a);
            F64Kernels.axpby(0.3, &x, -1.7, &y, &mut b);
            assert_eq!(bits(&a), bits(&b), "simd-{L} axpby at n={n}");
        }
    }

    #[test]
    fn simd_reductions_agree_within_rounding_and_the_rest_exactly() {
        check_lanes::<2>();
        check_lanes::<4>();
        check_lanes::<8>();
    }
}
