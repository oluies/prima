package io.github.oluies.prima.playground

import io.github.oluies.prima.LpProblem
import io.github.oluies.prima.mps.MpsInstance

import scala.scalajs.js
import scala.scalajs.js.JSConverters.*

/** HiGHS's answer to a model Prima has solved. */
final case class HighsAnswer(status: String, objective: Option[Double], iterations: Option[Int], millis: Double)

/** The same model solved by HiGHS, a solver that shares no code with Prima.
  *
  * The page supplies `solveWithHighs`, which is `linprog` from `prima-lp/highs`, and loads it and
  * HiGHS's 4 MB of WebAssembly only when it is first called.
  */
object Highs:

  /** Solve, and pass on the answer, or why there is none. */
  def solve(instance: MpsInstance, integer: Boolean, settings: Settings)(done: Either[String, HighsAnswer] => Unit): Unit =
    val options = js.Dynamic.literal(
      timeLimit = settings.timeLimitMillis / 1000.0,
      presolve = settings.presolve,
    )
    try
      js.Dynamic.global.solveWithHighs(problem(instance, integer), options)
        .`then`(
          (r: js.Dynamic) => done(Right(answer(r, instance.problem.objectiveOffset, integer))),
          (e: js.Any) => done(Left(s"HiGHS gave no answer: $e")),
        )
    // A page without the function, or a browser without what it uses.
    catch case e: js.JavaScriptException => done(Left(s"HiGHS could not be loaded: ${e.getMessage}"))

  /** The model as `linprog` takes it: `A_eq x = b_eq` for the first rows, and the rest, which
    * Prima has as `G x >= h`, as `-G x <= -h`.
    */
  def problem(instance: MpsInstance, integer: Boolean): js.Dynamic =
    val p   = instance.problem
    val m   = p.numEqualities
    val cut = p.constraintMatrix.rowPtr(m)
    val nnz = p.constraintMatrix.nnz
    def bound(v: Double): js.Any = if v.isInfinite then null else v
    js.Dynamic.literal(
      c = p.objective.toSeq.toJSArray,
      A_eq = matrix(p, 0, m, 0, cut, 1.0),
      b_eq = p.rhs.toSeq.take(m).toJSArray,
      A_ub = matrix(p, m, p.numConstraints, cut, nnz, -1.0),
      b_ub = p.rhs.toSeq.drop(m).map(-_).toJSArray,
      bounds = (0 until p.numVariables).map(j => js.Array(bound(p.variableLower(j)), bound(p.variableUpper(j)))).toJSArray,
      integrality =
        (0 until p.numVariables).map(j => if integer && instance.integerColumns.contains(j) then 1 else 0).toJSArray,
    )

  private def matrix(p: LpProblem, from: Int, until: Int, start: Int, end: Int, sign: Double): js.Dynamic =
    val a = p.constraintMatrix
    js.Dynamic.literal(
      indptr = (from to until).map(a.rowPtr(_) - start).toJSArray,
      indices = (start until end).map(a.colIndices(_)).toJSArray,
      data = (start until end).map(sign * a.values(_)).toJSArray,
      shape = js.Array(until - from, p.numVariables),
    )

  /** `linprog` minimises `c x`; the model's constant is added here. */
  def answer(r: js.Dynamic, offset: Double, integer: Boolean): HighsAnswer =
    val found = r.x.length.asInstanceOf[Int] > 0
    HighsAnswer(
      status = r.status.asInstanceOf[String],
      objective = Option.when(found)(r.fun.asInstanceOf[Double] + offset),
      iterations = Option.when(!integer)(r.iterations.asInstanceOf[Int]),
      millis = r.solveTime.asInstanceOf[Double] * 1000,
    )

  /** What the two answers say of each other. The names of the statuses are the same ones. */
  def verdict(prima: Outcome, highs: HighsAnswer): (Boolean, String) =
    (prima.objective, highs.objective) match
      case (Some(a), Some(b)) =>
        val gap = math.abs(a - b) / math.max(1.0, math.abs(b))
        if gap <= 1e-9 then (true, "They agree.")
        else if gap <= 1e-5 then (true, s"They agree: the objectives are ${Run.sci(gap)} apart, relatively.")
        else (false, s"They do not agree: the objectives are ${Run.sci(gap)} apart, relatively.")
      case (None, None) if prima.status == highs.status => (true, "They agree.")
      case _                                            => (false, "They do not agree.")
