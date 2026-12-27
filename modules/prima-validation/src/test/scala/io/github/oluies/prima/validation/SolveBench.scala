package io.github.oluies.prima
package validation

import io.github.oluies.prima.kernels.{ParallelKernels, ScalaKernels}
import io.github.oluies.prima.mps.MpsReader

/** `SolveBench FILE.mps ROUNDS` times the solve for `bench/run.py`, as `bench/rust` does.
  *
  * The rounds run in one JVM, so the first carry its warm-up; the script says how it reads them.
  * `-Dprima.threads=N`, for N above 1, solves on `ParallelKernels(N)`.
  */
object SolveBench:
  def main(args: Array[String]): Unit =
    val problem = MpsReader.fromFile(java.nio.file.Path.of(args(0))).problem
    val params  = PdhgParams(maxIterations = 30_000)
    val threads = Integer.getInteger("prima.threads", 1).intValue
    val kernels = if threads > 1 then ParallelKernels(threads) else ScalaKernels()
    try
      (1 to args(1).toInt).foreach { _ =>
        val start = System.nanoTime()
        val s     = Pdhg.solveWith(problem, params, kernels)
        val ms    = (System.nanoTime() - start) / 1e6
        val bits  = java.lang.Double.doubleToRawLongBits(s.objectiveValue)
        println(s"${s.status} ${s.iterations} ${s.restarts} $bits ${"%.1f".formatLocal(java.util.Locale.ROOT, ms)}")
      }
    finally kernels.close()
