package io.github.oluies.prima

import io.github.oluies.prima.kernels.{Kernels, ParallelKernels, ScalaKernels}
import java.util.concurrent.atomic.{AtomicBoolean, AtomicInteger}
import scala.concurrent.duration.*
import scala.util.Random

// In a file of its own so that the Scala.js build, which has no threads, can leave it out.

/** The parallel backend against the same contract as every other, and against the reference bit
  * for bit.
  *
  * `minWork = 0` throughout, or the small vectors here would all take the sequential path, and
  * the number of threads is given to the constructor, which does not cap it, so that a machine
  * with two cores divides the work as finely as one with twenty.
  */
class ParallelKernelsSuite extends KernelContractSuite("scala-parallel"):

  def newKernels(): Kernels = new ParallelKernels(threads = 3, minWork = 0)

  // Three spinning threads on two busy cores are slow, and these tests are not about speed.
  override val munitTimeout: Duration = 3.minutes

  private def withThreads[A](threads: Int)(f: ParallelKernels => A): A =
    val k = new ParallelKernels(threads, minWork = 0)
    try f(k)
    finally k.close()

  private def bits(v: Array[Double]): List[Long] = v.iterator.map(java.lang.Double.doubleToRawLongBits).toList

  private val special = Array(0.0, -0.0, Double.PositiveInfinity, Double.NegativeInfinity, Double.NaN, Double.MinPositiveValue)

  private def vector(n: Int, r: Random): Array[Double] =
    Array.fill(n)(if r.nextInt(8) == 0 then special(r.nextInt(special.length)) else r.nextGaussian())

  test("every kernel gives the reference's bits, at any length and number of threads") {
    val ref = ScalaKernels()
    for threads <- Seq(1, 2, 3, 7) do
      withThreads(threads) { k =>
        for n <- (0 to 70) :+ 1003 do
          val r     = Random(n)
          val v     = Array.fill(5)(vector(n, r))
          val a     = new Array[Double](n)
          val b     = new Array[Double](n)
          val where = s"$n elements, $threads threads"

          k.axpby(1.7, v(0), -0.3, v(1), a)
          ref.axpby(1.7, v(0), -0.3, v(1), b)
          assertEquals(bits(a), bits(b), s"axpby, $where")

          k.primalStep(v(0), v(1), v(2), v(3), v(4), 0.7, a)
          ref.primalStep(v(0), v(1), v(2), v(3), v(4), 0.7, b)
          assertEquals(bits(a), bits(b), s"primalStep, $where")

          for equalities <- Seq(0, n / 2, n) do
            k.dualStep(v(0), v(1), v(2), 0.7, equalities, a)
            ref.dualStep(v(0), v(1), v(2), 0.7, equalities, b)
            assertEquals(bits(a), bits(b), s"dualStep with $equalities equalities, $where")

          // In place, as the solver calls it.
          val inPlace = v(0).clone()
          k.axpby(1.7, inPlace, -0.3, v(1), inPlace)
          ref.axpby(1.7, v(0), -0.3, v(1), b)
          assertEquals(bits(inPlace), bits(b), s"axpby in place, $where")
      }
  }

  /** `rows` rows, most of them short, some empty and one with an entry in every column. */
  private def matrix(rows: Int, cols: Int, r: Random): SparseMatrix =
    val entries =
      for
        i <- 0 until rows
        j <- 0 until cols
        if i == rows / 3 || (i % 4 != 1 && r.nextInt(6) == 0)
      yield (i, j, r.nextGaussian())
    SparseMatrix.fromTriplets(rows, cols, entries)

  test("the matrix product gives the reference's bits, whatever the rows look like") {
    val ref = ScalaKernels()
    for threads <- Seq(1, 2, 3, 7) do
      withThreads(threads) { k =>
        for rows <- Seq(0, 1, 2, 5, 8, 9, 64, 301) do
          val r = Random(rows)
          val m = matrix(rows, 40, r)
          val x = Array.fill(40)(r.nextGaussian())
          // Not zeros: a row nobody wrote has to show.
          val a = Array.fill(rows)(99.0)
          val b = Array.fill(rows)(-99.0)
          k.spmv(k.uploadMatrix(m), x, a)
          ref.spmv(m, x, b)
          assertEquals(bits(a), bits(b), s"$rows rows, $threads threads")
      }
  }

  test("the shares cover every row once and are about equal in work") {
    val m = matrix(4000, 40, Random(1))
    for threads <- Seq(1, 2, 3, 7) do
      val cuts = ParallelKernels.rowCuts(m, threads)
      assertEquals(cuts.head, 0)
      assertEquals(cuts.last, m.rows)
      assertEquals(cuts.toList, cuts.sorted.toList)
      val shares = cuts.toSeq.sliding(2).map(c => m.rowPtr(c(1)) - m.rowPtr(c(0)) + 3.0 * (c(1) - c(0))).toSeq
      assert(shares.max < 1.1 * shares.sum / threads, s"$threads threads: $shares")
    // A few heavy rows are divided too.
    val heavy = SparseMatrix.fromTriplets(12, 2000, for i <- 0 until 12; j <- 0 until 2000 yield (i, j, 1.0))
    assertEquals(ParallelKernels.rowCuts(heavy, 4).toList, List(0, 3, 6, 9, 12))
  }

  test("an idle backend holds none of the caller's arrays") {
    withThreads(3) { k =>
      val arrays = java.lang.ref.WeakReference(new Array[Double](1 << 20))
      k.axpby(1.0, arrays.get, 1.0, arrays.get, arrays.get)
      val deadline = 30.seconds.fromNow
      while arrays.get != null && deadline.hasTimeLeft() do
        System.gc()
        Thread.sleep(10)
      assertEquals(arrays.get, null)
    }
  }

  test("a solve ends at the same point after the same iterations") {
    withThreads(3) { k =>
      for i <- LpFixtures.conclusive; method <- PdhgMethod.values do
        val params   = PdhgParams(method = method)
        val expected = Pdhg.solve(i.problem, params)
        val actual   = Pdhg.solveWith(i.problem, params, k)
        assertEquals(actual.status, expected.status, i.name)
        assertEquals(actual.iterations, expected.iterations, i.name)
        assertEquals(bits(Unsafe.raw(actual.primal)), bits(Unsafe.raw(expected.primal)), i.name)
        assertEquals(bits(Unsafe.raw(actual.dual)), bits(Unsafe.raw(expected.dual)), i.name)
    }
  }

  test("an exception in a worker reaches the caller, and the backend still works") {
    withThreads(3) { k =>
      val n   = 64
      val x   = Array.fill(n)(1.0)
      val out = new Array[Double](n)
      // Too short by one, so only the last share, a worker's, runs off the end.
      intercept[ArrayIndexOutOfBoundsException](k.axpby(1.0, x.take(n - 1), 1.0, x, out))
      k.axpby(1.0, x, 1.0, x, out)
      assertEquals(out.toList, List.fill(n)(2.0))
    }
  }

  test("run waits for the workers when the caller's own share throws") {
    val crew = new ParallelKernels.Crew(4, 1_000_000L)
    try
      val finished = AtomicInteger(0)
      val e = intercept[IllegalArgumentException] {
        crew.run { t =>
          if t == 0 then throw IllegalArgumentException("mine")
          Thread.sleep(50)
          finished.incrementAndGet()
        }
      }
      assertEquals(e.getMessage, "mine")
      assertEquals(finished.get, 3)
    finally crew.close()
  }

  test("workers that have gone to sleep are woken, every time") {
    val crew = new ParallelKernels.Crew(3, spinNanos = 0L)
    try
      val done = AtomicInteger(0)
      // Without a pause the jobs meet the workers on their way to sleep, with one, asleep.
      (1 to 5_000).foreach(_ => crew.run(_ => done.incrementAndGet()))
      (1 to 20).foreach { _ => Thread.sleep(2); crew.run(_ => done.incrementAndGet()) }
      assertEquals(done.get, 3 * 5_020)
    finally crew.close()
  }

  test("close ends the threads, can be repeated, and leaves an error for later calls") {
    val k = new ParallelKernels(3, minWork = 32)
    assertEquals(k.crew.workers.count(_.isAlive), 2)
    k.close()
    k.close()
    assertEquals(k.crew.workers.count(_.isAlive), 0)
    // Either side of `minWork`: whether it fails must not depend on the size of the problem.
    for n <- Seq(4, 64) do
      val v = new Array[Double](n)
      intercept[IllegalStateException](k.axpby(1.0, v, 1.0, v, v))
  }

  test("close works on an interrupted thread and keeps the interruption") {
    val stillInterrupted = AtomicBoolean(false)
    val k                = new ParallelKernels(3, minWork = 0)
    val t = Thread { () =>
      Thread.currentThread().interrupt()
      k.close()
      stillInterrupted.set(Thread.currentThread().isInterrupted)
    }
    t.start()
    t.join()
    assertEquals(k.crew.workers.count(_.isAlive), 0)
    assert(stillInterrupted.get)
  }

  test("closing from another thread ends a run in progress with an error, and never hangs it") {
    // A spin of zero, so that the workers are often asleep, or on their way, when the two meet.
    for spin <- Seq(0L, 1_000_000L); round <- 1 to 100 do
      val crew  = new ParallelKernels.Crew(3, spin)
      val ended = AtomicBoolean(false)
      val runs  = AtomicInteger(0)
      val runner = Thread { () =>
        try while true do { crew.run(_ => ()); runs.incrementAndGet() }
        catch case _: IllegalStateException => ended.set(true)
      }
      runner.setDaemon(true)
      runner.start()
      while runs.get < round % 7 do Thread.onSpinWait()
      crew.close()
      runner.join(10_000)
      assert(ended.get, s"round $round with a spin of $spin ns: the run neither finished nor failed")
      assertEquals(crew.workers.count(_.isAlive), 0)
  }

  test("a job that closes its own backend still finishes") {
    val crew = new ParallelKernels.Crew(3, 1_000_000L)
    val done = AtomicInteger(0)
    crew.run { t =>
      if t == 0 then crew.close()
      done.incrementAndGet()
    }
    assertEquals(done.get, 3)
    intercept[IllegalStateException](crew.run(_ => ()))
  }

  test("the number of threads is at least one and at most the processors") {
    intercept[IllegalArgumentException](ParallelKernels(0))
    val k = ParallelKernels(Int.MaxValue)
    try
      assertEquals(k.threads, Runtime.getRuntime.availableProcessors)
      assertEquals(k.capabilities.name, s"scala-parallel-${k.threads}")
      assert(k.capabilities.supportsFloat64)
    finally k.close()
  }

end ParallelKernelsSuite
