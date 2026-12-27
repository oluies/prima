package io.github.oluies.prima
package kernels

//@ import stainless.lang.*
//@ import KernelSpecs.*

/** The loops of the reference kernels that are proved, on arrays alone.
  *
  * [[ScalaKernels]] and [[SparseMatrix]] call these over the whole of a vector or
  * matrix, and [[ParallelKernels]] over the part that is a thread's. They are here,
  * apart from those, so that Stainless can read the file: it accepts primitive arrays and
  * `while` loops but not most of what surrounds them elsewhere.
  *
  * The lines that begin `//@` are the contracts: preconditions, loop
  * invariants, termination measures and the lemmas they call on. To the
  * compiler they are comments. `stainless/verify.sh` removes the `//@` and
  * gives the result, which is this file and nothing else, to Stainless, so
  * what is proved is the code that runs. `stainless/KernelSpecs.scala` holds the
  * predicates and lemmas the contracts name, and `stainless/README.md` says
  * what the proofs establish.
  */
private[prima] object KernelLoops:

  /** `out := A x` in rows `from` up to `until`, for the CSR matrix with these
    * arrays.
    *
    * Proved: for any well-formed matrix, of any size, and any range of its
    * rows, every read and write is in bounds and the loops end.
    *
    * The arrays are read through locals and each row's end is the next row's
    * start, so a row costs one read of the pointer array and not two. The
    * products are added in column order. The product is half of a solve's
    * time, and written this way it took 4 to 7% less CPU time on TIMES
    * demo12's matrix and its transpose, over four runs.
    */
  def multiplyInto(
      rows: Int,
      cols: Int,
      ptr: Array[Int],
      columns: Array[Int],
      entries: Array[Double],
      x: Array[Double],
      out: Array[Double],
      from: Int,
      until: Int,
  ): Unit =
    //@ require(wellFormed(rows, cols, ptr, columns, entries) && x.length == cols && out.length == rows)
    //@ require(0 <= from && from <= until && until <= rows)
    //@ monotoneFrom(ptr, 0, from)
    //@ pointerBelowLast(ptr, from)
    val n = until
    var r = from
    var p = ptr(from)
    //@ (
    while r < n do
      //@ decreases(n - r)
      //@ pointerStep(ptr, r)
      //@ pointerBelowLast(ptr, r + 1)
      val e   = ptr(r + 1)
      var acc = 0.0
      //@ (
      while p < e do
        //@ decreases(e - p)
        //@ columnAt(columns, cols, columns.length, p)
        acc += entries(p) * x(columns(p))
        p += 1
      //@ ).invariant(0 <= p && p <= e && e <= entries.length)
      out(r) = acc
      r += 1
    //@ ).invariant(from <= r && r <= n && out.length == rows && 0 <= p && p <= entries.length && (r == n || (p == ptr(r) && monotone(ptr, r))))

  /** `out := clamp(x - tau (c - K'y), lower, upper)` from `from` up to `until`.
    *
    * Proved: for vectors of any length and any numbers, the infinities and NaN
    * included, every entry written is inside its box or is NaN, wherever each
    * box is one (neither bound NaN, lower <= upper). A NaN can only come from
    * the step itself, never from the clamping.
    */
  def primalStep(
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
    //@ {
    //@ require(x.length == out.length && ktY.length == out.length && cost.length == out.length && lower.length == out.length && upper.length == out.length)
    //@ require(boxes(lower, upper, lower.length))
    //@ require(0 <= from && from <= until && until <= out.length)
    var i = from
    val n = until
    //@ (
    while i < n do
      //@ decreases(n - i)
      val step = x(i) - tau * (cost(i) - ktY(i))
      //@ boxAt(lower, upper, lower.length, i)
      // Clamping written as two comparisons rather than min/max so that an
      // infinite bound passes the candidate through untouched even when the
      // candidate is itself infinite. Both bounds are read before either
      // comparison: read inside a branch, they keep the JIT from replacing the
      // branches with selects, and a step that hits its bounds irregularly
      // then pays for a misprediction at each.
      val lo      = lower(i)
      val hi      = upper(i)
      val capped  = if step > hi then hi else step
      val clamped = if step < lo then lo else capped
      //@ inBoxFrame(out, lower, upper, from, i, i, clamped)
      out(i) = clamped
      i += 1
    //@ ).invariant(from <= i && i <= n && out.length == lower.length && inBox(out, lower, upper, from, i))
    //@ }.ensuring(_ => inBox(out, lower, upper, from, until))

  /** `out := y + sigma (q - K xBar)`, projected onto the non-negative numbers
    * for the inequality rows, which follow the `numEqualities` equality rows;
    * from row `from` up to `until`.
    *
    * Proved: for vectors of any length and any numbers, the multiplier written
    * for every inequality row is non-negative and is not NaN.
    */
  def dualStep(
      y: Array[Double],
      kxBar: Array[Double],
      rhs: Array[Double],
      sigma: Double,
      numEqualities: Int,
      out: Array[Double],
      from: Int,
      until: Int,
  ): Unit =
    //@ {
    //@ require(y.length == out.length && kxBar.length == out.length && rhs.length == out.length)
    //@ require(0 <= numEqualities && numEqualities <= out.length)
    //@ require(0 <= from && from <= until && until <= out.length)
    //@ val first = firstInequality(numEqualities, from, until)
    val n    = until
    val free = if until < numEqualities then until else numEqualities
    var i    = from
    // Equality rows: the dual is free, so no projection.
    //@ (
    while i < free do
      //@ decreases(free - i)
      out(i) = y(i) + sigma * (rhs(i) - kxBar(i))
      i += 1
    //@ ).invariant(from <= i && (i <= free || i == from) && out.length == y.length)
    // Inequality rows (`K x >= q`): the dual is non-negative.
    //@ (
    while i < n do
      //@ decreases(n - i)
      val step = y(i) + sigma * (rhs(i) - kxBar(i))
      val projected = if step > 0.0 then step else 0.0
      //@ nonNegativeFrame(out, first, i, i, projected)
      out(i) = projected
      i += 1
    //@ ).invariant(first <= i && i <= n && out.length == y.length && nonNegative(out, first, i))
    //@ }.ensuring(_ => nonNegative(out, firstInequality(numEqualities, from, until), until))

  /** `out := alpha x + beta y` from `from` up to `until`. `out` may be `x` or `y`.
    *
    * Proved: every read and write is in bounds and the loop ends.
    */
  def axpby(
      alpha: Double,
      x: Array[Double],
      beta: Double,
      y: Array[Double],
      out: Array[Double],
      from: Int,
      until: Int,
  ): Unit =
    //@ require(x.length == out.length && y.length == out.length)
    //@ require(0 <= from && from <= until && until <= out.length)
    var i = from
    val n = until
    //@ (
    while i < n do
      //@ decreases(n - i)
      out(i) = alpha * x(i) + beta * y(i)
      i += 1
    //@ ).invariant(from <= i && i <= n && out.length == x.length)

  /** `out := alpha x`. `out` may be `x`.
    *
    * Proved: every read and write is in bounds and the loop ends.
    */
  def scale(alpha: Double, x: Array[Double], out: Array[Double]): Unit =
    //@ require(x.length == out.length)
    var i = 0
    val n = out.length
    //@ (
    while i < n do
      //@ decreases(n - i)
      out(i) = alpha * x(i)
      i += 1
    //@ ).invariant(0 <= i && i <= n && out.length == n)

  /** `x . y`, summed in index order.
    *
    * Proved: the result is `sumOfProducts(x, y, n)`, the sum written as a
    * recursion, of the vectors as they were passed in; to the bit, taking all
    * NaNs as one value.
    */
  def dot(x: Array[Double], y: Array[Double]): Double =
    //@ {
    //@ require(x.length == y.length)
    var s = 0.0
    var i = 0
    val n = x.length
    //@ (
    while i < n do
      //@ decreases(n - i)
      s += x(i) * y(i)
      i += 1
    //@ ).invariant(0 <= i && i <= n && s.equiv(sumOfProducts(x, y, i)))
    s
    //@ }.ensuring(res => res.equiv(sumOfProducts(old(x), old(y), old(x).length)))

  /** `x . x`, summed in index order.
    *
    * Proved: the result is `sumOfProducts(x, x, n)`, as for `dot`.
    */
  def squaredNorm(x: Array[Double]): Double =
    //@ {
    var s = 0.0
    var i = 0
    val n = x.length
    //@ (
    while i < n do
      //@ decreases(n - i)
      s += x(i) * x(i)
      i += 1
    //@ ).invariant(0 <= i && i <= n && s.equiv(sumOfProducts(x, x, i)))
    s
    //@ }.ensuring(res => res.equiv(sumOfProducts(old(x), old(x), old(x).length)))

  /** `out := (x . x, y . y, y . z)` in one pass.
    *
    * Proved: the three results are the ones `squaredNorm(x)`, `squaredNorm(y)`
    * and `dot(y, z)` are proved to return, to the bit, taking all NaNs as one
    * value. That is for `x` of any length, `y` and `z` of any one length, and
    * any numbers. `Pdhg.step` takes these in place of the separate sums, so
    * its path, the fixtures and the SPARK port, which takes the sums
    * separately, agree only while this holds.
    */
  def squaredNormsAndDot(x: Array[Double], y: Array[Double], z: Array[Double], out: Array[Double]): Unit =
    //@ {
    //@ require(y.length == z.length && out.length >= 3)
    // Three accumulators, each fed in index order. They are separate
    // dependency chains, so the processor overlaps them.
    val nx     = x.length
    val ny     = y.length
    val common = if nx <= ny then nx else ny
    var xx     = 0.0
    var yy     = 0.0
    var yz     = 0.0
    var i      = 0
    //@ (
    while i < common do
      //@ decreases(common - i)
      val a = x(i)
      val b = y(i)
      xx += a * a
      yy += b * b
      yz += b * z(i)
      i += 1
    //@ ).invariant(0 <= i && i <= common && xx.equiv(sumOfProducts(x, x, i)) && yy.equiv(sumOfProducts(y, y, i)) && yz.equiv(sumOfProducts(y, z, i)))
    // One of these two loops has nothing left to do.
    var j = common
    //@ (
    while j < nx do
      //@ decreases(nx - j)
      xx += x(j) * x(j)
      j += 1
    //@ ).invariant(common <= j && j <= nx && xx.equiv(sumOfProducts(x, x, j)))
    j = common
    //@ (
    while j < ny do
      //@ decreases(ny - j)
      val b = y(j)
      yy += b * b
      yz += b * z(j)
      j += 1
    //@ ).invariant(common <= j && j <= ny && yy.equiv(sumOfProducts(y, y, j)) && yz.equiv(sumOfProducts(y, z, j)))
    out(0) = xx
    out(1) = yy
    out(2) = yz
    //@ }.ensuring(_ => out(0).equiv(sumOfProducts(old(x), old(x), old(x).length)) && out(1).equiv(sumOfProducts(old(y), old(y), old(y).length)) && out(2).equiv(sumOfProducts(old(y), old(z), old(y).length)))
