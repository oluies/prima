package io.github.oluies.prima.playground

import io.github.oluies.prima.{
  BnbParams,
  BranchAndBound,
  LpProblem,
  LpSolution,
  MilpSolution,
  Pdhg,
  PdhgMethod,
  PdhgParams,
  Presolve,
  RowExpansion,
  SolveStatus,
}
import io.github.oluies.prima.mps.{MpsInstance, MpsParseException, MpsReader}

/** What the page lets a reader change. */
final case class Settings(
    tolerance: Double = 1e-8,
    maxIterations: Int = 100_000,
    presolve: Boolean = true,
    /** Honour the model's integer columns. Off, the MILP is solved as its LP relaxation. */
    integer: Boolean = true,
    maxNodes: Int = 10_000,
    timeLimitMillis: Long = 20_000,
    /** Iterations between convergence checks. The library's default is 64; the playground
      * checks every 8, so a small model's trace has points and its solve stops nearer the
      * iteration where it converged, at the price of more checks.
      */
    evaluationFrequency: Int = 8,
    /** For an LP, and for every node of a branch-and-bound. */
    method: PdhgMethod = PdhgMethod.Average,
):
  def lp: PdhgParams =
    PdhgParams(
      epsAbs = tolerance,
      epsRel = tolerance,
      maxIterations = maxIterations,
      timeLimitMillis = Some(timeLimitMillis),
      evaluationFrequency = evaluationFrequency,
      method = method,
    )

object Settings:
  /** What the page calls a method. */
  def nameOf(method: PdhgMethod): String = method match
    case PdhgMethod.Average => "averaging"
    case PdhgMethod.Halpern => "Halpern"

/** The KKT error after a given number of iterations. */
final case class TracePoint(
    iterations: Int,
    primalResidual: Double,
    dualResidual: Double,
    gap: Double,
)

final case class VariableRow(
    name: String,
    lower: Double,
    upper: Double,
    integer: Boolean,
    value: Double,
    /** `None` for a MILP, where branch-and-bound reports no duals. */
    reducedCost: Option[Double],
)

final case class ConstraintRow(
    name: String,
    lower: Double,
    upper: Double,
    activity: Double,
    dual: Option[Double],
)

/** A finished solve, in the model's own names and row numbering. */
final case class Outcome(
    instance: MpsInstance,
    /** Solved as a MILP, by branch-and-bound. */
    milp: Boolean,
    status: String,
    conclusive: Boolean,
    objective: Option[Double],
    /** The point found, if any: the incumbent for a MILP, PDHG's iterate for an LP. */
    point: Option[IArray[Double]],
    /** For a MILP, the LP relaxation's optimum, which the plot shows beside the incumbent. */
    relaxation: Option[IArray[Double]],
    facts: Seq[(String, String)],
    variables: IndexedSeq[VariableRow],
    constraints: IndexedSeq[ConstraintRow],
    trace: IndexedSeq[TracePoint],
    millis: Long,
)

object Run:

  /** Parse, solve and tabulate. A parse error is returned rather than thrown. */
  def apply(mps: String, settings: Settings): Either[String, Outcome] =
    parse(mps).map(solve(_, settings))

  def parse(mps: String): Either[String, MpsInstance] =
    try Right(MpsReader.fromString(mps, "model"))
    catch
      case e: MpsParseException        => Left(e.getMessage)
      case e: IllegalArgumentException => Left(e.getMessage)

  def solve(instance: MpsInstance, settings: Settings): Outcome =
    val started = System.currentTimeMillis()
    if settings.integer && instance.isMixedInteger then solveMilp(instance, settings, started)
    else solveLp(instance, settings, started)

  /** One LP solve, through presolve when asked.
    *
    * With `fallback`, the library's own path: a presolved solve that hits its iteration limit is
    * tried again on the original (`PresolveResult.solve`, #27). The trace's capped solves stop
    * at their cap by design, so they go without it, or each would run twice.
    */
  def lp(problem: LpProblem, params: PdhgParams, presolve: Boolean, fallback: Boolean = false): LpSolution =
    if !presolve then Pdhg.solve(problem, params)
    else
      val p = Presolve(problem)
      p.provenStatus match
        // Presolve settled it outright: solve the original, which reaches the same verdict
        // and, unlike a bare status, comes with vectors to show.
        case Some(_)          => Pdhg.solve(problem, params)
        case None if fallback => p.solve(params)
        case None             => p.restore(Pdhg.solve(p.reduced, params))

  /** The KKT error at doubling iteration caps, up to the cap that finished the solve.
    *
    * PDHG has no progress callback, so each point is its own solve, stopped at that many
    * iterations. The method is deterministic, so every capped solve follows the same path as
    * the full one and the points lie on its curve. The doubling bounds the extra work at about
    * that of one more solve.
    */
  def trace(problem: LpProblem, settings: Settings, finalIterations: Int): IndexedSeq[TracePoint] =
    val base = settings.lp
    val caps = Iterator
      .iterate(base.evaluationFrequency)(_ * 2)
      .takeWhile(_ < finalIterations)
      .toIndexedSeq
    val points = caps.map { cap =>
      val s = lp(problem, base.copy(maxIterations = cap), settings.presolve)
      point(s)
    }
    points.filter(_.iterations > 0).distinctBy(_.iterations)

  /** The convergence trace of the solve `s` reports, and a note when the fallback ran.
    *
    * One solve cannot pass its own limit, so a count above it means `PresolveResult.solve` ran
    * the original after the presolved solve ran out. Which answer it kept decides which path
    * the trace follows: the original's if that one was conclusive (`s` is then the original's
    * solve, its count the sum of both), the presolved one's otherwise. Either way the curve ends
    * on the answer shown, counted in its own solve's iterations.
    */
  def traceOf(problem: LpProblem, settings: Settings, s: LpSolution): (IndexedSeq[TracePoint], Option[String]) =
    val limit    = settings.lp.maxIterations
    val fellBack = settings.presolve && s.iterations > limit
    if !fellBack then ((trace(problem, settings, s.iterations) :+ point(s)).distinctBy(_.iterations), None)
    else if s.status.isConclusive then
      val own = s.iterations - limit
      val original = settings.copy(presolve = false)
      (
        (trace(problem, original, own) :+ point(s).copy(iterations = own)).distinctBy(_.iterations),
        Some(s"the presolved solve hit its limit of $limit; the original was solved after it, in $own"),
      )
    else
      (
        (trace(problem, settings, limit) :+ point(s).copy(iterations = limit)).distinctBy(_.iterations),
        Some(s"the presolved solve hit its limit of $limit, and so did the original; the presolved answer is shown"),
      )

  private def point(s: LpSolution): TracePoint =
    TracePoint(s.iterations, s.kkt.primalResidualNorm, s.kkt.dualResidualNorm, s.kkt.absoluteGap)

  private def solveLp(instance: MpsInstance, settings: Settings, started: Long): Outcome =
    val problem = instance.problem
    val s       = lp(problem, settings.lp, settings.presolve, fallback = true)
    val millis  = System.currentTimeMillis() - started
    val (history, fallback) = traceOf(problem, settings, s)
    val duals   = instance.translation.originalDuals(s.dual)
    val optimal = s.status == SolveStatus.Optimal
    Outcome(
      instance = instance,
      milp = false,
      status = s.status.toString,
      conclusive = s.status.isConclusive,
      objective = Option.when(optimal)(s.objectiveValue),
      point = Option.when(s.status != SolveStatus.PrimalInfeasible)(s.primal),
      relaxation = None,
      facts = Seq(
        "method"            -> Settings.nameOf(settings.method),
        "iterations"        -> s.iterations.toString,
        "restarts"          -> s.restarts.toString,
        "primal residual"   -> sci(s.kkt.primalResidualNorm),
        "dual residual"     -> sci(s.kkt.dualResidualNorm),
        "duality gap"       -> sci(s.kkt.absoluteGap),
        "dual objective"    -> num(s.dualObjectiveValue),
      ) ++ presolveFact(problem, settings) ++ fallback.map("fallback" -> _),
      variables = variables(instance, s.primal, Some(s.reducedCosts)),
      constraints = constraints(instance, s.primal, Some(duals)),
      trace = history,
      millis = millis,
    )

  private def solveMilp(instance: MpsInstance, settings: Settings, started: Long): Outcome =
    val problem = instance.problem
    val params = BnbParams(
      lp = settings.lp.copy(timeLimitMillis = None),
      maxNodes = settings.maxNodes,
      timeLimitMillis = Some(settings.timeLimitMillis),
    )
    val m: MilpSolution = BranchAndBound.solve(problem, instance.integerColumns, params)
    val millis          = System.currentTimeMillis() - started
    val relaxed         = lp(problem, settings.lp, settings.presolve)
    val found           = m.primal.nonEmpty
    Outcome(
      instance = instance,
      milp = true,
      status = m.status.toString,
      conclusive = m.status.isConclusive,
      objective = Option.when(found)(m.objectiveValue),
      point = Option.when(found)(m.primal),
      relaxation = Option.when(relaxed.status == SolveStatus.Optimal)(relaxed.primal),
      facts = Seq(
        "method"             -> Settings.nameOf(settings.method),
        "nodes explored"     -> m.nodesExplored.toString,
        "unproven nodes"     -> m.unprovenNodes.toString,
        "best bound"         -> num(m.bestBound),
        "gap"                -> (if found then sci(m.gap) else "-"),
        "relaxation"         -> (if relaxed.status == SolveStatus.Optimal then num(relaxed.objectiveValue)
                                 else relaxed.status.toString),
      ),
      variables = variables(instance, if found then m.primal else IArray.fill(problem.numVariables)(Double.NaN), None),
      constraints =
        constraints(instance, if found then m.primal else IArray.fill(problem.numVariables)(Double.NaN), None),
      trace = IndexedSeq.empty,
      millis = millis,
    )

  private def presolveFact(problem: LpProblem, settings: Settings): Seq[(String, String)] =
    if !settings.presolve then Seq("presolve" -> "off")
    else
      val stats = Presolve(problem).stats
      Seq("presolve" -> (if stats.isEmpty then "nothing to remove" else s"${stats.total} reductions"))

  private def variables(
      instance: MpsInstance,
      x: IArray[Double],
      reducedCosts: Option[IArray[Double]],
  ): IndexedSeq[VariableRow] =
    val p = instance.problem
    instance.columnNames.indices.map { j =>
      VariableRow(
        name = instance.columnNames(j),
        lower = p.variableLower(j),
        upper = p.variableUpper(j),
        integer = instance.integerColumns.contains(j),
        value = x(j),
        reducedCost = reducedCosts.map(_(j)),
      )
    }

  /** Each original row's two-sided bounds and activity, recovered from its standard-form rows. */
  private def constraints(
      instance: MpsInstance,
      x: IArray[Double],
      duals: Option[IArray[Double]],
  ): IndexedSeq[ConstraintRow] =
    val p   = instance.problem
    val ax  = if x.exists(_.isNaN) then IArray.fill(p.numConstraints)(Double.NaN) else p.constraintMatrix.multiply(x)
    val eqs = p.numEqualities
    instance.rowNames.indices.map { r =>
      val (lo, hi, activity) = instance.translation.expansionOf(r) match
        case RowExpansion.Direct(s) =>
          (p.rhs(s), if s < eqs then p.rhs(s) else Double.PositiveInfinity, ax(s))
        case RowExpansion.Negated(s) => (Double.NegativeInfinity, -p.rhs(s), -ax(s))
        case RowExpansion.Range(lower, upper) => (p.rhs(lower), -p.rhs(upper), ax(lower))
      ConstraintRow(instance.rowNames(r), lo, hi, activity, duals.map(_(r)))
    }

  def num(v: Double): String =
    if v.isNaN then "-"
    else if v.isPosInfinity then "+inf"
    else if v.isNegInfinity then "-inf"
    else
      val rounded = math.rint(v * 1e6) / 1e6
      val s       = if rounded == 0.0 then "0" else f"$rounded%.6f".reverse.dropWhile(_ == '0').reverse
      s.stripSuffix(".")

  def sci(v: Double): String = if v.isNaN then "-" else f"$v%.2e"
