package io.github.oluies.prima
package kernels

import java.util.concurrent.atomic.{AtomicInteger, AtomicIntegerArray, AtomicReference}
import java.util.concurrent.locks.LockSupport
import scala.annotation.nowarn

/** The reference kernels with the matrix product and the vector updates divided
  * between threads. Every result has the same bits as [[ScalaKernels]]'s.
  *
  * Opt-in, and the caller closes it:
  * {{{
  * val kernels = ParallelKernels(4)
  * try Pdhg.solveWith(problem, params, kernels)
  * finally kernels.close()
  * }}}
  *
  * ==Why the bits do not move==
  *
  * Only work whose elements do not depend on each other is divided. A row of the
  * matrix product is one sum, computed by one thread in column order; an entry of
  * `axpby`, `primalStep` or `dualStep` is a function of the inputs' entries at that
  * index. Where the divisions fall, and so the number of threads, cannot be seen in
  * a result. `dot`, `squaredNorm` and `squaredNormsAndDot` are single sums over a whole
  * vector: dividing one changes the order of its additions, and with it the
  * iterates and the iteration count (see [[VectorKernels]] for what that costs). They
  * run on the calling thread, unchanged, and they bound what more threads can give.
  *
  * ==What it costs==
  *
  * The workers wait for the next kernel by spinning, because an operation lasts
  * microseconds and waking a sleeping thread takes longer than that. So during a
  * solve each of them occupies a core whether or not it has work, and this buys
  * elapsed time with processor time. It is for one large solve on a machine with cores to
  * spare. To solve many problems, give each its own thread and [[ScalaKernels]].
  *
  * Medians of five solves on an Apple M5 Pro (18 cores) that other programs were using too,
  * four threads against [[ScalaKernels]]: 1.6x as fast on TIMES demo12 (4,469 columns after
  * presolve), 3.0x on a made-up problem of 60,552 columns and 2.1x on one of 605,520, for 1.5 to 2.4
  * times the processor time. Six threads were at best 6% faster than four, and slower on
  * demo12. With four such solves running at once, four threads each took up to twice as
  * long as [[ScalaKernels]].
  *
  * A worker with nothing to do for [[ParallelKernels.SpinNanos]] goes to sleep, so a
  * backend that is open but idle costs nothing but its threads.
  *
  * As with every backend, one instance serves one solve at a time.
  *
  * @param threads
  *   how many threads share the work, the calling thread included
  * @param minWork
  *   vectors shorter than this, and matrices with less than this many nonzeros (a row
  *   counting as [[ParallelKernels.RowCost]] of them), are left to the calling thread
  */
final class ParallelKernels private[prima] (val threads: Int, minWork: Int) extends Kernels:
  import ParallelKernels.*

  type Vec = Array[Double]
  type Mat = DividedMatrix

  private[prima] val crew = Crew(threads, SpinNanos)
  private val reference   = ScalaKernels()

  val capabilities: KernelCapabilities =
    KernelCapabilities(name = s"scala-parallel-$threads", device = "cpu", supportsFloat64 = true)

  export reference.{allocate, copy, dot, download, length, scale, squaredNorm, squaredNormsAndDot, upload}

  /** Stop the workers and wait for them to end. Idempotent, and safe while another thread is
    * solving on this backend: that solve then ends with an `IllegalStateException`.
    */
  def close(): Unit = crew.close()

  def uploadMatrix(m: SparseMatrix): DividedMatrix = DividedMatrix(m, rowCuts(m, threads))

  def spmv(a: DividedMatrix, x: Array[Double], out: Array[Double]): Unit =
    val m = a.matrix
    if work(m, m.rows) < minWork then
      crew.requireOpen()
      m.multiplyInto(x, out)
    else
      val cuts = a.cuts
      crew.run(t => multiplyRows(m.rowPtrRaw, m.colIndicesRaw, m.valuesRaw, x, out, cuts(t), cuts(t + 1)))

  def axpby(alpha: Double, x: Array[Double], beta: Double, y: Array[Double], out: Array[Double]): Unit =
    divide(out.length)((from, until) => axpbyRange(alpha, x, beta, y, out, from, until))

  def primalStep(
      x: Array[Double],
      ktY: Array[Double],
      cost: Array[Double],
      lower: Array[Double],
      upper: Array[Double],
      tau: Double,
      out: Array[Double],
  ): Unit =
    divide(out.length)((from, until) => primalRange(x, ktY, cost, lower, upper, tau, out, from, until))

  def dualStep(
      y: Array[Double],
      kxBar: Array[Double],
      rhs: Array[Double],
      sigma: Double,
      numEqualities: Int,
      out: Array[Double],
  ): Unit =
    divide(out.length)((from, until) => dualRange(y, kxBar, rhs, sigma, numEqualities, out, from, until))

  /** Run `body` over `[0, n)`, in one piece or in one piece per thread. */
  private inline def divide(n: Int)(inline body: (Int, Int) => Unit): Unit =
    if n < minWork then
      crew.requireOpen()
      body(0, n)
    else crew.run(t => body(cut(n, t, threads), cut(n, t + 1, threads)))

end ParallelKernels

object ParallelKernels:

  /** How long a worker spins for its next piece of work before it sleeps.
    *
    * Longer than the gaps inside a solve, which are the reductions and, every few
    * dozen iterations, a convergence test. At 50 us the workers slept between the
    * products of a 600,000-column problem and it was 10% slower.
    */
  private[prima] val SpinNanos: Long = 300_000L

  /** Below this, handing the work over takes as long as doing it. */
  private[prima] val MinWork: Int = 4096

  /** What a row of the matrix product costs beside its nonzeros, in nonzeros. */
  private[prima] val RowCost: Int = 3

  /** A backend that divides its work between `threads` threads, the calling thread being
    * one of them.
    *
    * No more than the processors the JVM reports: a thread without a core of its own is one
    * the others wait for. The number in use is [[ParallelKernels.threads]].
    */
  def apply(threads: Int): ParallelKernels =
    require(threads >= 1, s"threads must be at least 1, got $threads")
    new ParallelKernels(math.min(threads, Runtime.getRuntime.availableProcessors), MinWork)

  /** A matrix, and the rows at which each thread's share of it begins. */
  final class DividedMatrix private[prima] (
      private[prima] val matrix: SparseMatrix,
      private[prima] val cuts: Array[Int],
  )

  private def work(m: SparseMatrix, row: Int): Long = m.rowPtrRaw(row) + RowCost.toLong * row

  /** Rows in shares of about equal work. A share may be empty. With few rows, rounding to whole
    * lines would cost more balance than it saves.
    */
  private[prima] def rowCuts(m: SparseMatrix, threads: Int): Array[Int] =
    val total = work(m, m.rows)
    val cuts  = new Array[Int](threads + 1)
    var row   = 0
    var t     = 1
    while t < threads do
      while row < m.rows && work(m, row) < total * t / threads do row += 1
      cuts(t) = if m.rows < 64 * threads then row else wholeLines(row)
      t += 1
    cuts(threads) = m.rows
    cuts

  /** Where share `t` of `n` elements begins. */
  private[prima] def cut(n: Int, t: Int, threads: Int): Int =
    if t == threads then n else wholeLines((n.toLong * t / threads).toInt)

  /** Shares begin at multiples of 8 doubles, a 64-byte cache line, so that two threads have
    * little cause to write to the same one. It cannot be exact: the JVM does not align arrays.
    */
  private def wholeLines(i: Int): Int = i & ~7

  // `KernelLoops`' loops over a range. Those are proved and take whole arrays; that these agree
  // with them to the bit is what `ParallelKernelsSuite` checks.

  private def multiplyRows(
      ptr: Array[Int],
      columns: Array[Int],
      entries: Array[Double],
      x: Array[Double],
      out: Array[Double],
      from: Int,
      until: Int,
  ): Unit =
    var r = from
    var p = ptr(from)
    while r < until do
      val e   = ptr(r + 1)
      var acc = 0.0
      while p < e do
        acc += entries(p) * x(columns(p))
        p += 1
      out(r) = acc
      r += 1

  private def axpbyRange(
      alpha: Double,
      x: Array[Double],
      beta: Double,
      y: Array[Double],
      out: Array[Double],
      from: Int,
      until: Int,
  ): Unit =
    var i = from
    while i < until do
      out(i) = alpha * x(i) + beta * y(i)
      i += 1

  private def primalRange(
      x: Array[Double],
      ktY: Array[Double],
      cost: Array[Double],
      lower: Array[Double],
      upper: Array[Double],
      tau: Double,
      out: Array[Double],
      from: Int,
      until: Int,
  ): Unit =
    var i = from
    while i < until do
      val step   = x(i) - tau * (cost(i) - ktY(i))
      val lo     = lower(i)
      val hi     = upper(i)
      val capped = if step > hi then hi else step
      out(i) = if step < lo then lo else capped
      i += 1

  private def dualRange(
      y: Array[Double],
      kxBar: Array[Double],
      rhs: Array[Double],
      sigma: Double,
      numEqualities: Int,
      out: Array[Double],
      from: Int,
      until: Int,
  ): Unit =
    var i    = from
    val free = math.min(until, numEqualities)
    while i < free do
      out(i) = y(i) + sigma * (rhs(i) - kxBar(i))
      i += 1
    while i < until do
      val step = y(i) + sigma * (rhs(i) - kxBar(i))
      out(i) = if step > 0.0 then step else 0.0
      i += 1

  /** `threads - 1` worker threads that do one job at a time with the thread that calls [[run]].
    *
    * A `ForkJoinPool` or an executor would do the same and take tens of microseconds over each
    * hand-over, which is longer than most of the jobs.
    */
  private[prima] final class Crew(threads: Int, spinNanos: Long):

    // `job` is a plain field: it is written before `epoch` and read after it, and `epoch` is volatile.
    private var job: Int => Unit    = Idle
    @volatile private var epoch     = 0
    @volatile private var stopping  = false
    private val pending             = AtomicInteger(0)
    private val failure             = AtomicReference[Throwable](null)
    private val asleep              = AtomicIntegerArray(threads)

    private[prima] val workers: Array[Thread] =
      Array.tabulate(threads - 1) { i =>
        val worker = Thread(() => serve(i + 1), s"prima-kernels-${i + 1}")
        // So that a backend nobody closed does not keep the JVM from exiting.
        worker.setDaemon(true)
        worker
      }

    // Last, when every field has its value. A thread that cannot be started must not leave the
    // ones before it behind.
    locally {
      var started = false
      try
        workers.foreach(_.start())
        started = true
      finally if !started then close()
    }

    def requireOpen(): Unit =
      if stopping then throw IllegalStateException("this ParallelKernels has been closed")

    /** `f(t)` for every `t` below `threads`, each on its own thread and `f(0)` on this one.
      *
      * Returns when all have finished, even if one throws, because the others are still writing
      * to the caller's arrays. The exception is then thrown here; if several were, one of them.
      */
    def run(f: Int => Unit): Unit = synchronized {
      requireOpen()
      job = f
      pending.set(threads - 1)
      epoch += 1
      // A worker sets its flag and then looks at `epoch` again; this changes `epoch` and then looks
      // at the flags. One of the two sees the other, so no worker sleeps through a job.
      var i = 1
      while i < threads do
        if asleep.get(i) == 1 then LockSupport.unpark(workers(i - 1))
        i += 1
      attempt(0)
      var spins = 0
      while pending.get() != 0 do
        // The shares are equal, so the others are nearly done, unless one of them has lost its
        // core to something else. Then this one may be the core it needs.
        if spins < SpinsBeforeYield then
          spins += 1
          Thread.onSpinWait()
        else Thread.`yield`()
      // It holds the caller's arrays, and an idle backend should not.
      job = Idle
      if failure.get() != null then throw failure.getAndSet(null)
    }

    /** Stop the workers and wait for them to end, also when this thread has been interrupted, as
      * it has when a cancelled solve is being cleaned up. The interruption is kept.
      *
      * That solve may still be running on another thread, which polls for its cancellation only now
      * and then. So this and `run` exclude each other: this waits for the job in hand, which lasts
      * microseconds, and the next `run` throws.
      */
    def close(): Unit = synchronized {
      stopping = true
      workers.foreach(LockSupport.unpark)
      var interrupted = false
      workers.foreach { worker =>
        while worker.isAlive do
          try worker.join()
          catch case _: InterruptedException => interrupted = true
      }
      if interrupted then Thread.currentThread().interrupt()
    }

    /** Everything is caught, the errors too: a worker that died would leave `run` waiting for it. */
    @nowarn("id=E235")
    private def attempt(t: Int): Unit =
      try job(t)
      catch case e: Throwable => failure.compareAndSet(null, e)

    private def serve(id: Int): Unit =
      var seen = 0
      while awaitJob(id, seen) do
        seen = epoch
        attempt(id)
        pending.decrementAndGet()

    /** Wait until `epoch` is not `seen`. False if the crew is stopping instead; a job that has been
      * given out is done first, since `run` waits for it.
      */
    private def awaitJob(id: Int, seen: Int): Boolean =
      var since = System.nanoTime()
      var spins = 0
      while epoch == seen && !stopping do
        Thread.onSpinWait()
        spins += 1
        // Reading the clock costs more than looking at `epoch`, so it is read now and then.
        if (spins & 255) == 0 && System.nanoTime() - since > spinNanos then
          asleep.set(id, 1)
          if epoch == seen && !stopping then LockSupport.park(this)
          asleep.set(id, 0)
          since = System.nanoTime()
      epoch != seen

  end Crew

  private val Idle: Int => Unit = _ => ()

  private val SpinsBeforeYield = 10_000

end ParallelKernels
