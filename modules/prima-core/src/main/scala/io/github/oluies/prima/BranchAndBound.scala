package io.github.oluies.prima

import io.github.oluies.prima.kernels.{Kernels, ScalaKernels}
import scala.collection.mutable

/** How a mixed-integer solve ended. */
enum MilpStatus:
  /** An optimal solution, proven within the gap tolerances. */
  case Optimal

  /** A feasible integer solution, but the gap was not closed before a limit was
    * reached. `bestBound` says how much might still be on the table.
    */
  case Feasible

  /** No integer solution exists. */
  case Infeasible

  /** The relaxation is unbounded, so the integer problem is unbounded or
    * infeasible. Which of the two is not determined here, for the same reason
    * [[Presolve]] reports `unboundedIfFeasible` rather than picking.
    */
  case Unbounded

  /** A limit was reached with no integer solution found, so nothing is known. */
  case NoSolutionFound

  def isConclusive: Boolean = this match
    case Optimal | Infeasible | Unbounded    => true
    case Feasible | NoSolutionFound          => false

/** Result of a branch-and-bound solve. */
final case class MilpSolution(
    status: MilpStatus,
    /** The incumbent, with integer coordinates snapped to whole numbers. Empty
      * when no integer solution was found.
      */
    primal: IArray[Double],
    objectiveValue: Double,
    /** The best proven bound: no integer solution has an objective below it, to
      * within the tolerances of the relaxations. It covers the nodes not explored
      * and those given up, see [[unprovenNodes]]. Equals [[objectiveValue]] to
      * within the gap tolerance when [[status]] is `Optimal`.
      */
    bestBound: Double,
    nodesExplored: Int,
    /** Nodes given up without a proof that they hold nothing better than
      * [[primal]].
      *
      * A node whose relaxation ends without a conclusive status is branched, or
      * split where its point is integral, and its children can settle it. With
      * every integer column fixed there is nothing left to split, and it is given
      * up. It is counted unless its parent's bound already rules it out. Non-zero means `Optimal` would be
      * overstating the result, so the status is downgraded.
      */
    unprovenNodes: Int,
    solveTimeMillis: Long,
):
  def gap: Double = math.abs(objectiveValue - bestBound)

  override def toString: String =
    f"MilpSolution($status, obj=$objectiveValue%.10g, bound=$bestBound%.10g, " +
      f"nodes=$nodesExplored, unproven=$unprovenNodes, ${solveTimeMillis}ms)"

/** Controls for [[BranchAndBound]]. */
final case class BnbParams(
    /** Tolerances for each node's LP relaxation. */
    lp: PdhgParams = PdhgParams.default,

    /** How far from a whole number a variable may sit and still count as
      * integral.
      *
      * Cannot be tighter than the LP's own feasibility tolerance in any useful
      * way: a first-order method returns a point satisfying its constraints to
      * roughly `epsAbs`, so demanding integrality far below that just branches
      * forever on noise.
      */
    integralityTolerance: Double = 1e-6,

    /** Absolute and relative gap at which the incumbent is declared optimal. */
    gapAbs: Double = 1e-6,
    gapRel: Double = 1e-6,

    /** Safety margin subtracted from a node's bound before pruning against the
      * incumbent.
      *
      * This is the correction that makes branch-and-bound sound on top of an
      * '''inexact''' bound, and it has no counterpart in a simplex-based
      * implementation. Simplex returns a vertex whose objective is exact to
      * round-off, so `bound >= incumbent` is a safe pruning test. A first-order
      * method returns a point whose objective is accurate only to its own
      * convergence tolerance, so a node whose true bound is slightly below the
      * incumbent can report slightly above it — and pruning on that discards
      * the subtree containing the optimum, silently, returning a suboptimal
      * answer labelled `Optimal`.
      *
      * The margin is scaled by the node's own duality gap, so it adapts to how
      * well each relaxation actually converged rather than assuming the
      * requested tolerance was achieved.
      */
    pruningSafetyFactor: Double = 10.0,

    maxNodes: Int = 100_000,

    /** Wall clock for the whole search, bounding each relaxation within it too.
      *
      * Not only the node loop: see `nodeLp` in [[BranchAndBound.solve]] for why
      * a bound the loop alone enforces is no bound at all once one relaxation
      * stops converging.
      */
    timeLimitMillis: Option[Long] = None,

    /** Warm-start each child from its parent's solution.
      *
      * A child differs from its parent in exactly one variable bound, so the
      * parent's iterate is usually an excellent starting point — this is the
      * property that makes a first-order method attractive inside
      * branch-and-bound at all. Left switchable because NOTES records how far a
      * warm start can move the iteration count on a dense instance, in either
      * direction.
      */
    warmStart: Boolean = true,
)

/** Branch-and-bound over a linear relaxation solved by [[Pdhg]].
  *
  * ==Why this is not the textbook algorithm==
  *
  * Branch-and-bound is normally described on top of an '''exact''' bound, and
  * every published correctness argument assumes one. Prima is a first-order
  * method: it returns a point converged to a tolerance, not a vertex, so the
  * objective it reports for a node is accurate only to roughly that tolerance.
  *
  * Two things follow, and both are handled explicitly rather than hoped past.
  *
  * '''Pruning needs a margin.''' A node whose true bound sits just below the
  * incumbent can report just above it, and pruning on that discards the subtree
  * holding the optimum while reporting success. So a node is pruned only when
  * its bound exceeds the incumbent by more than a multiple of that node's own
  * duality gap — the achieved accuracy, not the requested one. The cost is
  * exploring some nodes that an exact solver would have cut.
  *
  * '''A non-conclusive relaxation cannot be trusted either way.''' If a node's
  * LP hits its iteration limit, its objective is not a bound at all: pruning on
  * it is unsound, and so is declaring its solution integral. Such a node is
  * branched rather than pruned, under the bound it inherited. Where its point is
  * integral there is no fraction to branch on, and it is split at the value of its
  * widest integer column, into the value itself and what lies on either side. One
  * with every integer column fixed is given up, its bound goes into the answer's, and
  * an answer it could still improve on is `Feasible` rather than `Optimal` — see
  * [[MilpSolution.unprovenNodes]].
  *
  * ==A relaxation that will not converge==
  *
  * Fixing integer columns can leave a relaxation much harder than its parent's,
  * and such a one is most often settled by presolving it, which takes the fixed
  * columns out. That gives up the parent's solution as a start, and most nodes do
  * well from it. So presolve is the second try, and the first is cut short once it
  * has taken `Patience` times the root's iterations. On the models of
  * oluies/prima#104 this and the split above, together, prove optima that neither
  * proves reliably alone.
  *
  * ==Search==
  *
  * Branching on the most fractional integer variable. Until there is an incumbent
  * the search dives, taking the child on the side the relaxation's value is nearer
  * to: an incumbent is what makes pruning possible at all. From then on it takes
  * the open node with the lowest bound, which is where a better answer can be and
  * which has to be explored anyway before the search can end. Always rounding
  * down, and depth-first throughout, took four times the nodes on a capacity
  * expansion model and up to twice on random ones (oluies/prima#104).
  *
  * An open node holds its box and its parent's solution, so this could keep far
  * more in memory than diving does. Past `OpenEntries` numbers it dives again.
  */
object BranchAndBound:

  /** How many numbers the open nodes may hold, at a node's rows and columns each, while the search
    * still picks among them: a few hundred megabytes.
    */
  private val OpenEntries = 10_000_000L

  /** A node's first try gets this many times the iterations of the root, and never less than
    * `LeastPatience`.
    */
  private val Patience      = 2L
  private val LeastPatience = 10_000L

  /** Solve `problem` with the given columns constrained to integers.
    *
    * Binary variables are just integer variables whose bounds are `[0, 1]`; no
    * separate concept is needed.
    */
  def solve(
      problem: LpProblem,
      integers: Set[Int],
      params: BnbParams = BnbParams(),
  ): MilpSolution =
    // One set of kernels for the whole search rather than one per node. `Pdhg.solve`
    // allocates and closes its own, which is right for a single LP and wasteful
    // across the thousands of relaxations a branch-and-bound tree can hold.
    val kernels = ScalaKernels()
    try solveWith(problem, integers, params, kernels)
    finally kernels.close()

  /** As [[solve]], against a caller-supplied kernel backend. */
  def solveWith(
      problem: LpProblem,
      integers: Set[Int],
      params: BnbParams,
      kernels: Kernels,
  ): MilpSolution =
    integers.foreach { j =>
      require(
        j >= 0 && j < problem.numVariables,
        s"integer column $j is out of range [0, ${problem.numVariables})",
      )
    }
    val started = System.currentTimeMillis()

    // Equilibrated once for the whole search rather than once per node.
    //
    // Every node is this matrix with two different bound vectors, and the
    // equilibration reads only the matrix -- so a search of 423 nodes was
    // deriving the same factors 423 times, which measured as 86% of the
    // solver's allocation and 4% to 25% of a node's solve. `Scaling.plan` is
    // that derivation; applying it per node is one pass over `n + m` values.
    //
    // The nodes below build their sub-problems with `problem.constraintMatrix`
    // itself, so the reference check inside `applyTo` holds by construction.
    val plan = Some(Scaling.plan(problem, params.lp.scaling))

    // The LP parameters for one node, carrying what is left of the search's
    // wall clock.
    //
    // `outOfTime` below is checked between nodes, so by itself it bounds the
    // search in units of whole nodes. For a healthy node that distinction does
    // not matter -- its relaxation converges in a few hundred iterations -- but
    // the state this limit exists for is the other one, where a relaxation stops
    // converging and runs to `lp.maxIterations` instead. That is a thousandfold
    // rise in the cost of one node, and one such node overruns a wall-clock
    // bound by however long it takes, uninterrupted: a search given ten minutes
    // held a CI runner for nearly two hours that way, with the limit set and
    // doing nothing.
    //
    // So the bound goes down into the relaxation as well, where it comes back as
    // `SolveStatus.TimeLimit`. That is not conclusive, which is exactly the
    // handling this needs: the node is branched, split or given up, its objective is not
    // treated as a bound and prunes nothing, and an integral iterate from it
    // cannot become the incumbent. A degenerate search ends as `Feasible` with
    // the loss recorded rather than as an opaque kill.
    //
    // Intersected with any limit the caller already put on `params.lp`, so
    // folding the search's budget in can only tighten a per-LP one, never
    // extend it. The floor of 1ms keeps `Some(0)` from meaning "no limit" by
    // arithmetic accident once the clock has moved past `started`.
    def nodeLp: PdhgParams =
      params.timeLimitMillis match
        case None => params.lp
        case Some(limit) =>
          val left = limit - (System.currentTimeMillis() - started)
          val cap  = params.lp.timeLimitMillis.fold(left)(math.min(_, left))
          params.lp.copy(timeLimitMillis = Some(math.max(1L, cap)))

    if integers.isEmpty then
      // No integrality to enforce, so the relaxation *is* the answer. Worth
      // short-circuiting rather than running one node, so a caller can hand this
      // a pure LP without paying for the machinery.
      val root = Pdhg.solveWith(problem, nodeLp, kernels, scaling = plan)
      val status = root.status match
        case SolveStatus.Optimal          => MilpStatus.Optimal
        case SolveStatus.PrimalInfeasible => MilpStatus.Infeasible
        case SolveStatus.DualInfeasible   => MilpStatus.Unbounded
        case _                            => MilpStatus.NoSolutionFound
      // The same invariant the main path keeps: `primal` is empty unless there
      // is an answer, and the objective is not a number a caller can use when
      // there is not. Returning the relaxation's iterate for an infeasible
      // problem would contradict the scaladoc and mislead any caller that
      // branches on `primal.nonEmpty`.
      val solved = status == MilpStatus.Optimal
      return MilpSolution(
        status = status,
        primal = if solved then root.primal else IArray.empty,
        objectiveValue = if solved then root.objectiveValue else Double.PositiveInfinity,
        bestBound = if solved then root.objectiveValue else Double.NegativeInfinity,
        nodesExplored = 1,
        unprovenNodes = if root.status.isConclusive then 0 else 1,
        solveTimeMillis = System.currentTimeMillis() - started,
      )

    val ordered = integers.toIndexedSeq.sorted

    final case class Node(
        lower: IArray[Double],
        upper: IArray[Double],
        /** The parent's bound with its own safety margin already subtracted, so
          * comparing it against the incumbent is sound without re-deriving the
          * margin here.
          *
          * `-infinity` when the parent's relaxation was not conclusive, because
          * such an objective is not a bound at all and must never prune.
          */
        safeBound: Double,
        warm: Option[Pdhg.WarmStart],
    )

    // Appended to and, in a dive, taken from the end.
    val open = mutable.ArrayBuffer[Node]()
    open.append(Node(problem.variableLower, problem.variableUpper, Double.NegativeInfinity, None))

    var incumbent: IArray[Double] = IArray.empty
    var incumbentValue            = Double.PositiveInfinity
    var nodes                     = 0
    // The bounds of the nodes given up.
    val abandoned     = mutable.ArrayBuffer[Double]()
    var rootUnbounded             = false

    // The iterations of the root's relaxation, once it has settled.
    var rootIterations = Long.MaxValue / Patience

    // A node's relaxation, or `None` where presolve proves that it has no point.
    def relax(sub: LpProblem, warm: Option[Pdhg.WarmStart]): Option[LpSolution] =
      val all      = nodeLp
      val patience = math.max(Patience * rootIterations, LeastPatience)
      val first = Pdhg.solveWith(
        sub,
        all.copy(maxIterations = math.min(all.maxIterations.toLong, patience).toInt),
        kernels,
        warmStart = if params.warmStart then warm else None,
        scaling = plan,
      )
      first.status match
        case SolveStatus.IterationLimit | SolveStatus.NumericalError =>
          val presolved = Presolve(sub)
          // With nothing taken out, a try that had every iteration and no start would only be repeated.
          val repeat = presolved.stats.isEmpty && patience >= all.maxIterations && (warm.isEmpty || !params.warmStart)
          if presolved.provenStatus.isDefined then None
          else if repeat then Some(first)
          else
            val second = presolved.restore(Pdhg.solveWith(presolved.reduced, nodeLp, kernels))
            Some(if second.status.isConclusive then second else first)
        case _ => Some(first)

    // Which open node is next: the last in a dive, else the one with the lowest
    // bound, the latest of equals.
    def next: Int =
      val last = open.size - 1
      if incumbent.isEmpty || open.size.toLong * (problem.numVariables + problem.numConstraints) > OpenEntries then last
      else
        var best = last
        var i    = last - 1
        while i >= 0 do
          if open(i).safeBound < open(best).safeBound then best = i
          i -= 1
        best

    def outOfTime: Boolean =
      params.timeLimitMillis.exists(System.currentTimeMillis() - started > _)

    while open.nonEmpty && nodes < params.maxNodes && !outOfTime do
      val node = open.remove(next)

      // Prune before solving, against the *margin-corrected* parent bound.
      //
      // This test used to be exact — `parentBound <= incumbentValue - 0.0`, with
      // the `- 0.0` a placeholder that was never filled in — which bypassed the
      // entire correctness argument this module rests on. A node whose true
      // bound sat just below the incumbent but reported a fraction above it was
      // discarded unsolved, and the post-solve margin below never ran for it, so
      // the subtree holding the optimum could be dropped and the answer still
      // labelled `Optimal`. Skipping a node here has to meet exactly the bar
      // that pruning one after solving does.
      // Written as a negation so a NaN bound falls through to *solving*. `<`
      // would be false for NaN and skip the node -- no children, no `unproven`
      // increment, the same silent subtree loss this margin exists to prevent,
      // reached by a different route. `safe` is forced to -infinity below when
      // it cannot be computed, and this is the second line of defence.
      if !skipsBeforeSolving(node.safeBound, incumbentValue, incumbent.nonEmpty) then
        val sub = LpProblem(
          objective = problem.objective,
          constraintMatrix = problem.constraintMatrix,
          rhs = problem.rhs,
          numEqualities = problem.numEqualities,
          variableLower = node.lower,
          variableUpper = node.upper,
          objectiveOffset = problem.objectiveOffset,
        )

        val relaxed = relax(sub, node.warm)
        nodes += 1
        if nodes == 1 then relaxed.filter(_.status.isConclusive).foreach(r => rootIterations = r.iterations)

        relaxed.foreach(relaxation => relaxation.status match
          case SolveStatus.PrimalInfeasible =>
            () // No integer point here either.

          case SolveStatus.DualInfeasible =>
            // An unbounded relaxation at the root says the integer problem is
            // unbounded or infeasible. Deeper it should be impossible for a
            // bounded formulation — but "should be" is a statement about
            // mathematics and this is a numerical method: PDHG declares dual
            // infeasibility on a Farkas certificate that passed a tolerance
            // test, so a spurious one deeper in the tree would silently drop a
            // subtree that might hold the optimum. Recorded, so the bound and
            // the status say what may have been lost.
            if nodes == 1 then rootUnbounded = true else abandoned.append(node.safeBound)

          case status =>
            val conclusive = status.isConclusive
            val bound = relaxation.objectiveValue

            // The margin that makes pruning sound on an inexact bound. Scaled by
            // this node's achieved duality gap rather than the requested
            // tolerance, so a relaxation that converged poorly is trusted less.
            val slack =
              params.pruningSafetyFactor *
                math.max(math.abs(relaxation.kkt.absoluteGap), params.lp.epsAbs)

            // What children may prune against: the bound less its margin, or what
            // this node was given if that says more, as it does where this
            // relaxation was not conclusive. A child's box is inside both.
            val safe = math.max(node.safeBound, safeBoundOf(conclusive, bound, slack))

            val prunable = conclusive && incumbent.nonEmpty && safe >= incumbentValue

            if !prunable then
              val fractional = mostFractional(relaxation.primal, ordered, params.integralityTolerance)

              fractional match
                case None if conclusive =>
                  // Integral, and the bound is trustworthy: a candidate.
                  //
                  // The incumbent's value is the objective of the point actually
                  // returned, not the relaxation's. Those differ: each integer
                  // coordinate moves by up to `integralityTolerance` when
                  // snapped, so the discrepancy is bounded by that times the sum
                  // of the integer columns' costs — which for
                  // unit-commitment-scale coefficients is orders of magnitude
                  // above the `gapAbs` the result claims to have closed. Reporting
                  // an objective that is not `c'x` at the reported `x` would make
                  // every downstream comparison measure the snap rather than the
                  // answer.
                  val snapped = snap(relaxation.primal, ordered)
                  val value   = problem.primalObjective(snapped)
                  if value < incumbentValue then
                    incumbentValue = value
                    incumbent = snapped

                case None =>
                  // Integral but the relaxation never converged, so neither its
                  // objective nor its feasibility is established. Recording it
                  // as an incumbent would put an unverified point into the
                  // answer. Smaller boxes may be easier; with none to be had the
                  // node is given up.
                  widest(node.lower, node.upper, ordered).map(j => j -> math.round(relaxation.primal(j)).toDouble) match
                    case Some((j, value)) if value >= node.lower(j) && value <= node.upper(j) =>
                      // A fractional bound can leave no whole number on its side.
                      if value - 1.0 >= node.lower(j) then
                        open.append(Node(node.lower, lowerTo(node.upper, j, value - 1.0), safe, None))
                      if value + 1.0 <= node.upper(j) then
                        open.append(Node(raise(node.lower, j, value + 1.0), node.upper, safe, None))
                      open.append(Node(raise(node.lower, j, value), lowerTo(node.upper, j, value), safe, None))
                    case _ => abandoned.append(safe)

                case Some(j) =>
                  val value = relaxation.primal(j)
                  val floor  = math.floor(value)
                  val ceil   = math.ceil(value)
                  // `Pdhg.WarmStart` throws when its preconditions fail -- a
                  // non-finite primal or dual today -- and a NumericalError node
                  // can have a primal finite enough to yield a branching
                  // variable while its dual is poisoned. That would abort the
                  // whole search from inside a branch the design says is merely
                  // counted, silently, since warm starting is on by default.
                  //
                  // Guarded by attempting the construction rather than by
                  // restating its preconditions here: a second copy of them
                  // would stop covering the case the day the factory grows a
                  // third, and the aborted search would come back unobservably.
                  val warm =
                    if params.warmStart then scala.util.Try(Pdhg.WarmStart(relaxation)).toOption
                    else None

                  // The side the value is nearer to goes last, where a dive takes it first.
                  def below() =
                    if floor >= node.lower(j) then
                      open.append(Node(node.lower, lowerTo(node.upper, j, floor), safe, warm))
                  def above() =
                    if ceil <= node.upper(j) then
                      open.append(Node(raise(node.lower, j, ceil), node.upper, safe, warm))
                  if value - floor > 0.5 then
                    below()
                    above()
                  else
                    above()
                    below()
        )

    val elapsed = System.currentTimeMillis() - started
    // The best a subtree not explored, or given up, could still deliver, by the
    // same margin-corrected bounds the pruning test uses. One about which nothing is
    // known contributes `-infinity`.
    val bound    = (open.iterator.map(_.safeBound) ++ abandoned).foldLeft(incumbentValue)(math.min)
    val unproven = abandoned.count(!skipsBeforeSolving(_, incumbentValue, incumbent.nonEmpty))

    val status =
      if rootUnbounded then MilpStatus.Unbounded
      else if incumbent.isEmpty && open.isEmpty && unproven == 0 then MilpStatus.Infeasible
      else if incumbent.isEmpty then MilpStatus.NoSolutionFound
      else if unproven > 0 then MilpStatus.Feasible
      else if open.isEmpty then MilpStatus.Optimal
      else if closed(incumbentValue, bound, params) then MilpStatus.Optimal
      else MilpStatus.Feasible

    MilpSolution(
      status = status,
      primal = incumbent,
      objectiveValue = incumbentValue,
      bestBound = bound,
      nodesExplored = nodes,
      unprovenNodes = unproven,
      solveTimeMillis = elapsed,
    )

  /** Whether a node can be discarded without being solved.
    *
    * Extracted so the NaN case is decidable in a test rather than only reachable
    * through a search that never produces one. Written as a negation of `>=`
    * because `safeBound < incumbent` is '''false''' for NaN, which would skip the
    * node — no children, no `unproven` increment — the same silent subtree loss
    * the margin exists to prevent, reached by a different route.
    */
  private[prima] def skipsBeforeSolving(
      safeBound: Double,
      incumbent: Double,
      haveIncumbent: Boolean,
  ): Boolean =
    haveIncumbent && safeBound >= incumbent

  /** The bound a node's children may prune against.
    *
    * `-infinity` means "nothing is known about this subtree", the only safe
    * reading of a bound that is absent or not a number. An inconclusive
    * relaxation has no bound at all; a conclusive one can still yield NaN if its
    * objective or KKT gap is NaN, since `math.max(NaN, eps)` propagates it.
    */
  private[prima] def safeBoundOf(conclusive: Boolean, bound: Double, slack: Double): Double =
    if !conclusive then Double.NegativeInfinity
    else
      val candidate = bound - slack
      if candidate.isFinite then candidate else Double.NegativeInfinity

  /** The integer column with the most room, the first of equals, or `None` if all are fixed. */
  private def widest(lower: IArray[Double], upper: IArray[Double], integers: IndexedSeq[Int]): Option[Int] =
    var best = -1
    var room = 0.0
    integers.foreach { j =>
      val r = upper(j) - lower(j)
      if r >= 1.0 && r > room then
        best = j
        room = r
    }
    Option.when(best >= 0)(best)

  private def closed(incumbent: Double, bound: Double, params: BnbParams): Boolean =
    val absolute = math.abs(incumbent - bound)
    absolute <= params.gapAbs ||
      absolute <= params.gapRel * math.max(1.0, math.abs(incumbent))

  /** The integer column furthest from a whole number, or `None` if all are
    * integral.
    *
    * Most-fractional rather than first-fractional: branching on a variable at
    * 0.5 splits the feasible set in two, where branching on one at 0.999 makes
    * one child almost identical to its parent and gets very little done.
    */
  private def mostFractional(
      x: IArray[Double],
      integers: IndexedSeq[Int],
      tolerance: Double,
  ): Option[Int] =
    var best     = -1
    var worstGap = tolerance
    integers.foreach { j =>
      val gap = math.abs(x(j) - math.round(x(j)).toDouble)
      if gap > worstGap then
        worstGap = gap
        best = j
    }
    if best < 0 then None else Some(best)

  /** A mutable copy of `a`.
    *
    * `IArray.toArray` is the one-call form and is deprecated: it clones and then
    * casts the clone to `Array[T]` unchecked, which is sound only when the
    * element type is exactly the runtime one. Copying into an array allocated
    * here as `Double` needs no cast to be sound in the first place.
    */
  private def mutableCopy(a: IArray[Double]): Array[Double] =
    val out = new Array[Double](a.length)
    a.copyToArray(out)
    out

  /** The solution with integer coordinates snapped to whole numbers.
    *
    * Each moves by at most `integralityTolerance`, so any constraint residual
    * this introduces is bounded by that times the row's 1-norm. Returning
    * `0.9999999` for a commitment decision would push that rounding onto every
    * caller, and they would not all do it the same way.
    */
  private def snap(x: IArray[Double], integers: IndexedSeq[Int]): IArray[Double] =
    val out = mutableCopy(x)
    integers.foreach(j => out(j) = math.round(out(j)).toDouble)
    IArray.unsafeFromArray(out)

  private def raise(bounds: IArray[Double], j: Int, value: Double): IArray[Double] =
    val out = mutableCopy(bounds)
    out(j) = math.max(out(j), value)
    IArray.unsafeFromArray(out)

  private def lowerTo(bounds: IArray[Double], j: Int, value: Double): IArray[Double] =
    val out = mutableCopy(bounds)
    out(j) = math.min(out(j), value)
    IArray.unsafeFromArray(out)
