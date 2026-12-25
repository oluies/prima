package io.github.oluies.prima
package kernels

import stainless.lang.*

/** The predicates and lemmas that the contracts in `KernelLoops.scala` name.
  *
  * Read by Stainless only; nothing here is compiled into Prima. Stainless has
  * no quantifier over array indices that its solvers handle well, so "for every
  * index below `to`" is a recursive function, and each fact about one index
  * that follows from it is a lemma proved by induction.
  */
object KernelSpecs:

  // ---- the matrix ----

  /** Row pointers never decrease, from row `from` on. */
  def monotone(ptr: Array[Int], from: Int): Boolean = {
    require(0 <= from && from < ptr.length)
    decreases(ptr.length - from)
    if from == ptr.length - 1 then true
    else ptr(from) <= ptr(from + 1) && monotone(ptr, from + 1)
  }

  /** Every column index below `to` names a column. */
  def columnsInRange(columns: Array[Int], cols: Int, to: Int): Boolean = {
    require(0 <= to && to <= columns.length)
    decreases(to)
    if to == 0 then true
    else 0 <= columns(to - 1) && columns(to - 1) < cols && columnsInRange(columns, cols, to - 1)
  }

  /** What the product relies on: one pointer per row and one more, starting at
    * zero, never decreasing and ending at the number of entries, and every
    * column in range. It does not ask that columns be sorted within a row,
    * which `SparseMatrix` guarantees and the product does not need.
    */
  def wellFormed(rows: Int, cols: Int, ptr: Array[Int], columns: Array[Int], entries: Array[Double]): Boolean =
    rows >= 0 && cols >= 0 && rows < Int.MaxValue && ptr.length == rows + 1 &&
      ptr(0) == 0 && monotone(ptr, 0) &&
      ptr(rows) == entries.length && columns.length == entries.length &&
      columnsInRange(columns, cols, columns.length)

  /** A row ends no earlier than it starts, and the rows after it are in order too. */
  def pointerStep(ptr: Array[Int], r: Int): Unit = {
    require(0 <= r && r < ptr.length - 1 && monotone(ptr, r))
  }.ensuring(_ => ptr(r) <= ptr(r + 1) && monotone(ptr, r + 1))

  /** No pointer passes the last one. */
  def pointerBelowLast(ptr: Array[Int], r: Int): Unit = {
    require(0 <= r && r < ptr.length && monotone(ptr, r))
    decreases(ptr.length - r)
    if r < ptr.length - 1 then pointerBelowLast(ptr, r + 1)
  }.ensuring(_ => ptr(r) <= ptr(ptr.length - 1))

  /** The column index at `k` names a column. */
  def columnAt(columns: Array[Int], cols: Int, to: Int, k: Int): Unit = {
    require(0 <= k && k < to && to <= columns.length && columnsInRange(columns, cols, to))
    decreases(to)
    if k != to - 1 then columnAt(columns, cols, to - 1, k)
  }.ensuring(_ => 0 <= columns(k) && columns(k) < cols)

  // ---- the primal step ----

  /** Every box below `to` is one: neither bound NaN, lower <= upper. Either bound may be infinite. */
  def boxes(lower: Array[Double], upper: Array[Double], to: Int): Boolean = {
    require(0 <= to && to <= lower.length && upper.length == lower.length)
    decreases(to)
    if to == 0 then true
    else
      val j = to - 1
      !lower(j).isNaN && !upper(j).isNaN && lower(j) <= upper(j) && boxes(lower, upper, j)
  }

  /** Every entry of `out` below `to` is NaN or lies in its box. */
  def inBox(out: Array[Double], lower: Array[Double], upper: Array[Double], to: Int): Boolean = {
    require(0 <= to && to <= out.length && lower.length == out.length && upper.length == out.length)
    decreases(to)
    if to == 0 then true
    else
      val j = to - 1
      (out(j).isNaN || (lower(j) <= out(j) && out(j) <= upper(j))) && inBox(out, lower, upper, j)
  }

  /** The box at `k` is one. */
  def boxAt(lower: Array[Double], upper: Array[Double], to: Int, k: Int): Unit = {
    require(0 <= k && k < to && to <= lower.length && upper.length == lower.length && boxes(lower, upper, to))
    decreases(to)
    if k != to - 1 then boxAt(lower, upper, to - 1, k)
  }.ensuring(_ => !lower(k).isNaN && !upper(k).isNaN && lower(k) <= upper(k))

  /** Writing at or above `to` leaves `inBox` below `to` as it was. */
  def inBoxFrame(out: Array[Double], lower: Array[Double], upper: Array[Double], to: Int, k: Int, v: Double): Unit = {
    require(0 <= to && to <= k && k < out.length && lower.length == out.length && upper.length == out.length)
    require(inBox(out, lower, upper, to))
    decreases(to)
    if to > 0 then inBoxFrame(out, lower, upper, to - 1, k, v)
  }.ensuring(_ => inBox(out.updated(k, v), lower, upper, to))

  // ---- the dual step ----

  /** Every entry of `out` from `from` up to `to` is non-negative, and so not NaN. */
  def nonNegative(out: Array[Double], from: Int, to: Int): Boolean = {
    require(0 <= from && from <= to && to <= out.length)
    decreases(to - from)
    if to == from then true
    else !out(to - 1).isNaN && out(to - 1) >= 0.0 && nonNegative(out, from, to - 1)
  }

  /** Writing at or above `to` leaves `nonNegative` below `to` as it was. */
  def nonNegativeFrame(out: Array[Double], from: Int, to: Int, k: Int, v: Double): Unit = {
    require(0 <= from && from <= to && to <= k && k < out.length && nonNegative(out, from, to))
    decreases(to - from)
    if to > from then nonNegativeFrame(out, from, to - 1, k, v)
  }.ensuring(_ => nonNegative(out.updated(k, v), from, to))

  // ---- the reductions ----

  /** `x(0) y(0) + x(1) y(1) + ...` over the first `to` entries, added from the
    * left starting at zero: what the reductions compute, as a definition. The
    * contracts compare with it by `equiv`, which is equality of the bits apart
    * from telling one NaN from another; `==` would not do, since a sum that is
    * NaN does not equal itself.
    */
  def sumOfProducts(x: Array[Double], y: Array[Double], to: Int): Double = {
    require(0 <= to && to <= x.length && to <= y.length)
    decreases(to)
    if to == 0 then 0.0
    else sumOfProducts(x, y, to - 1) + x(to - 1) * y(to - 1)
  }
