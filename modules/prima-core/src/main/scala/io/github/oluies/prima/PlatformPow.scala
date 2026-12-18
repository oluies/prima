package io.github.oluies.prima

/** `pow` for [[Reproducible]] on the JVM: `StrictMath.pow`, fdlibm's algorithm exactly, the same
  * bits on every JVM and the same bits the Rust port's `libm` computes.
  *
  * Scala.js has no `StrictMath`, so the JavaScript build excludes this file and compiles
  * `modules/prima-core-js/src/main/scala/.../PlatformPowJs.scala` in its place.
  */
private[prima] object PlatformPow:
  inline def pow(x: Double, y: Double): Double = StrictMath.pow(x, y)
