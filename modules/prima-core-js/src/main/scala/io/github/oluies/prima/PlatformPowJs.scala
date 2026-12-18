package io.github.oluies.prima

/** `pow` for [[Reproducible]] on Scala.js, which implements no `java.lang.StrictMath`.
  *
  * The JavaScript engine's `Math.pow`, so results here can differ from the JVM's in the last bit,
  * as they always could: a browser's `Math.pow` was never Java's. The bit-for-bit agreement the
  * Rust port is held to is with the JVM build; the Scala.js suites check answers to tolerance.
  */
private[prima] object PlatformPow:
  inline def pow(x: Double, y: Double): Double = math.pow(x, y)
