package io.github.oluies.prima
package kernels

/** The reference implementation: pure Scala, single threaded, IEEE double
  * throughout.
  *
  * This is the correctness oracle every other backend is measured against, so
  * it favours being obviously right over being fast. It still uses primitive
  * arrays and `while` loops rather than collection combinators, because boxed
  * higher-order iteration in the inner loop would make the oracle slow enough
  * to stop being usable on the larger validation instances.
  *
  * Reductions accumulate in a plain `Double` in index order. That is
  * deterministic, which matters more here than the extra accuracy a compensated
  * sum would buy: a GPU backend reduces in tree order and will differ from any
  * host ordering anyway, so agreement is asserted within a tolerance rather
  * than exactly.
  */
final class ScalaKernels extends Kernels:

  type Vec = Array[Double]
  type Mat = SparseMatrix

  val capabilities: KernelCapabilities =
    KernelCapabilities(name = "scala-reference", device = "cpu", supportsFloat64 = true)

  def allocate(n: Int): Array[Double] = new Array[Double](n)

  def upload(data: Array[Double]): Array[Double] = data.clone()

  def download(v: Array[Double], into: Array[Double]): Unit =
    System.arraycopy(v, 0, into, 0, v.length)

  def uploadMatrix(m: SparseMatrix): SparseMatrix = m

  def length(v: Array[Double]): Int = v.length

  def close(): Unit = ()

  def spmv(a: SparseMatrix, x: Array[Double], out: Array[Double]): Unit =
    a.multiplyInto(x, out)

  // The loops from here on are in `KernelLoops`, where they are proved; each one's comment
  // there says what is proved of it.
  def axpby(alpha: Double, x: Array[Double], beta: Double, y: Array[Double], out: Array[Double]): Unit =
    KernelLoops.axpby(alpha, x, beta, y, out, 0, out.length)

  def scale(alpha: Double, x: Array[Double], out: Array[Double]): Unit =
    KernelLoops.scale(alpha, x, out)

  def copy(src: Array[Double], dst: Array[Double]): Unit =
    System.arraycopy(src, 0, dst, 0, src.length)

  def dot(x: Array[Double], y: Array[Double]): Double = KernelLoops.dot(x, y)

  def squaredNorm(x: Array[Double]): Double = KernelLoops.squaredNorm(x)

  def squaredNormsAndDot(x: Array[Double], y: Array[Double], z: Array[Double], out: Array[Double]): Unit =
    KernelLoops.squaredNormsAndDot(x, y, z, out)

  def primalStep(
      x: Array[Double],
      ktY: Array[Double],
      cost: Array[Double],
      lower: Array[Double],
      upper: Array[Double],
      tau: Double,
      out: Array[Double],
  ): Unit = KernelLoops.primalStep(x, ktY, cost, lower, upper, tau, out, 0, out.length)

  def dualStep(
      y: Array[Double],
      kxBar: Array[Double],
      rhs: Array[Double],
      sigma: Double,
      numEqualities: Int,
      out: Array[Double],
  ): Unit = KernelLoops.dualStep(y, kxBar, rhs, sigma, numEqualities, out, 0, out.length)

end ScalaKernels

object ScalaKernels:
  def apply(): ScalaKernels = new ScalaKernels
