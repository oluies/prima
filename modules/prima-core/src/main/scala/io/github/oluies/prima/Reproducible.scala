package io.github.oluies.prima

/** The only two transcendental functions the solver path uses, written so that another
  * implementation can compute exactly the same bits.
  *
  * `math.pow`, `math.log`, `math.exp` and `math.hypot` are `java.lang.Math`'s, which the JDK
  * allows to be one ulp from the true result and lets differ by JVM and CPU. One ulp in a step
  * size is enough for two implementations of the same algorithm to take different paths: the
  * Rust port first agreed with this one on 12 of 17 fixtures and drifted on the other five,
  * and the cause was `Math.pow` and Rust's `powf` disagreeing in the last bit for 776 of the
  * first 4,000 iteration numbers.
  *
  *   - `pow` is `StrictMath.pow`: fdlibm's algorithm, exactly, on every JVM. The Rust port
  *     uses the `libm` crate's port of the same fdlibm source, checked bit for bit against it.
  *   - `hypot` is computed from correctly rounded IEEE operations alone -- a division, a
  *     multiply-add, `sqrt` -- scaled by the larger argument so it cannot overflow. That is
  *     what `hypot` is for here, and unlike a library `hypot` it has one answer everywhere.
  *
  * A logarithm is deliberately absent: the restart's primal-weight update is a power mean,
  * `a^theta * w^(1 - theta)`, and is written that way rather than through `exp` and `log`.
  */
object Reproducible:

  /** `StrictMath.pow` on the JVM; on Scala.js, which has none, the engine's. See [[PlatformPow]]. */
  inline def pow(x: Double, y: Double): Double = PlatformPow.pow(x, y)

  def hypot(a: Double, b: Double): Double =
    val x = math.abs(a)
    val y = math.abs(b)
    if x.isNaN || y.isNaN then Double.NaN
    else
      val m = if x > y then x else y
      if m == 0.0 || m.isInfinite then m
      else
        val p = x / m
        val q = y / m
        m * math.sqrt(p * p + q * q)
