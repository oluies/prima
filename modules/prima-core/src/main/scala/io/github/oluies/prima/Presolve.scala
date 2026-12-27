package io.github.oluies.prima

import io.github.oluies.prima.kernels.ScalaKernels

import scala.collection.mutable

/** Problem reductions applied before the iteration, and undone after it.
  *
  * A first-order method spends its whole budget on the constraint matrix it is
  * given, so anything removable is pure waste. Netlib measures what these
  * reductions buy: feasible coverage goes from 14 of 19 to 16 of 19, and four
  * infeasible instances are settled here without iterating at all.
  *
  * Every reduction here is '''exact''' — none is a heuristic or a tolerance
  * judgement. A variable whose bounds coincide has one possible value; a row
  * with one entry is a bound in disguise; a row with no entries either holds or
  * proves the problem infeasible. Approximate reductions exist and are where
  * most of the remaining performance is, but they can change the answer, and
  * that is a different kind of decision from these.
  *
  * ==Postsolve==
  *
  * Reductions are only usable if the original solution can be recovered, and
  * for this project that means '''duals as well as primal values''' — nodal
  * prices are a first-class output of the power-system layer above, not a
  * diagnostic. Each reduction therefore records what it needs to invert itself,
  * and [[PresolveResult.restore]] replays that in reverse.
  */
object Presolve:

  /** What was removed, and how to put it back. */
  private[prima] enum Undo:
    /** A variable pinned to a single value by its own bounds. */
    case FixedColumn(index: Int, value: Double)

    /** A variable appearing in no row, driven to whichever bound its cost
      * prefers.
      */
    case EmptyColumn(index: Int, value: Double, reducedCost: Double)

    /** A row with no entries. It constrains nothing and its dual is zero. */
    case EmptyRow(index: Int)

    /** A row with one entry, absorbed into that variable's bounds.
      *
      * `bound` is the value this row implied. Without it, postsolve cannot tell
      * whether this row is the one holding the variable in place or merely a
      * slack row that happens to mention it — and a slack row must be priced at
      * zero.
      */
    case SingletonRow(index: Int, column: Int, coefficient: Double, bound: Double)

  final case class Stats(
      fixedColumns: Int,
      emptyColumns: Int,
      emptyRows: Int,
      singletonRows: Int,
  ):
    def total: Int = fixedColumns + emptyColumns + emptyRows + singletonRows
    def isEmpty: Boolean = total == 0

    override def toString: String =
      s"fixed=$fixedColumns emptyCols=$emptyColumns emptyRows=$emptyRows singletonRows=$singletonRows"

  /** A reduced problem plus everything needed to map a solution back. */
  final class PresolveResult private[prima] (
      val original: LpProblem,
      private val reducedOrNull: LpProblem,
      val stats: Stats,
      private val undo: List[Undo],
      private val columnMap: Array[Int],
      private val rowMap: Array[Int],
      val provenInfeasible: Boolean,
      val unboundedIfFeasible: Boolean,
      /** For each column removed because the objective runs away along it, the column and the
        * sign it runs in. Their sum is a recession direction of the original problem -- the
        * columns are in no surviving row, and each moves only towards an infinite bound -- along
        * which the objective falls, so it is what a restored `DualInfeasible` reports as its
        * certificate.
        */
      private val improvingDirections: List[(Int, Double)] = Nil,
  ):

    /** A status presolve established on its own.
      *
      * Only infeasibility qualifies. An improving direction along a removed
      * column is '''not''' a proof of unboundedness by itself: unboundedness is
      * a statement about the objective over a '''non-empty''' feasible set, and
      * presolve never establishes that the rest of the problem is feasible.
      * See [[unboundedIfFeasible]], which the reduced solve resolves.
      *
      * When this is set the reduced problem is not a usable stand-in for the
      * original — the evidence lives in the reduction, not in anything a solver
      * could rediscover — so [[reduced]] and [[restore]] refuse rather than
      * hand back something that looks solvable.
      */
    def provenStatus: Option[SolveStatus] =
      Option.when(provenInfeasible)(SolveStatus.PrimalInfeasible)

    /** The reduced problem, when there is one to solve.
      *
      * Its objective has the removed columns' share in its constant, unless that share is past
      * the double range, when the constant is the original's own.
      */
    def reduced: LpProblem =
      provenStatus.foreach { status =>
        throw IllegalStateException(
          s"presolve already established $status; there is nothing to solve. Check provenStatus first."
        )
      }
      reducedOrNull

    /** Solve the reduced problem and map the answer back, falling back to the original when the
      * reduced solve ends at its iteration limit.
      *
      * Presolve's reductions are exact, but they change the geometry PDHG iterates in, and on
      * some infeasible problems the reduced form converges on its certificate far more slowly
      * than the original: noaidi's `store-bank` network at a hundredfold load (#27) certifies in
      * 41,920 iterations as written and needs 97,856 presolved. A solve the reduced problem did
      * not finish is therefore tried once more on the original, with the same parameters and
      * whatever is left of the time limit; the original's answer is kept only if it is
      * conclusive, and the restored one otherwise. If the original's solve was cancelled or ran
      * out of time, the restored point is returned with that status rather than its own.
      *
      * Only the iteration limit triggers this. A time limit has no budget left to spend, a
      * cancellation was asked for, and a conclusive status needs no second opinion. The price
      * is on a hard feasible problem that hits the limit, which then spends it twice; the
      * iterations and time reported are the sum of both solves, so that cost is not hidden.
      */
    def solve(params: PdhgParams = PdhgParams.default, cancelled: () => Boolean = () => false): LpSolution =
      val kernels = ScalaKernels()
      try
        val first = restore(Pdhg.solveWith(reduced, params, kernels, cancelled))
        if first.status != SolveStatus.IterationLimit then first
        else
          val remaining = params.timeLimitMillis.map(t => math.max(0L, t - first.solveTimeMillis))
          val second    = Pdhg.solveWith(original, params.copy(timeLimitMillis = remaining), kernels, cancelled)
          // The presolved point is kept when the original did not settle the problem, but a
          // fallback that was cancelled or ran out of time reports that, not the first run's
          // iteration limit: the caller asked it to stop, or its budget ran out.
          val kept =
            if second.status.isConclusive then second
            else if second.status == SolveStatus.Interrupted || second.status == SolveStatus.TimeLimit then
              first.copy(status = second.status)
            else first
          kept.copy(
            iterations = first.iterations + second.iterations,
            solveTimeMillis = first.solveTimeMillis + second.solveTimeMillis,
          )
      finally kernels.close()

    /** Map a solution of the reduced problem back onto the original.
      *
      * The objective is recomputed from the restored primal rather than carried
      * across, so a mistake in the mapping shows up as a changed objective
      * rather than as a plausible number attached to the wrong vector.
      */
    def restore(solution: LpSolution): LpSolution =
      provenStatus.foreach { status =>
        throw IllegalStateException(
          s"presolve already established $status; restoring a reduced solution would fabricate one."
        )
      }
      val n = original.numVariables
      val m = original.numConstraints

      val primal  = new Array[Double](n)
      val dual    = new Array[Double](m)
      val reduced0 = new Array[Double](n)

      var j = 0
      while j < columnMap.length do
        val target = columnMap(j)
        if target >= 0 then
          primal(target) = solution.primal(j)
          reduced0(target) = solution.reducedCosts(j)
        j += 1

      var r = 0
      while r < rowMap.length do
        val target = rowMap(r)
        if target >= 0 then dual(target) = solution.dual(r)
        r += 1

      // `cost - K_j'y` over the rows whose duals are already restored. Rows still to
      // come in `undo` hold zero, so they contribute nothing yet.
      val transpose = original.constraintMatrix.transpose
      def priced(cost: Double, column: Int): Double =
        var rc = cost
        var p  = transpose.rowPtr(column)
        while p < transpose.rowPtr(column + 1) do
          rc -= transpose.values(p) * dual(transpose.colIndices(p))
          p += 1
        rc
      def reducedCostNow(column: Int): Double = priced(original.objectiveRaw(column), column)

      // A `PrimalInfeasible` dual is a ray, a proof that no point satisfies the rows and the
      // bounds, and it has to stay one against the original. The reduced proof leans on the
      // bounds of the reduced problem, some of which presolve made out of singleton rows; the
      // original has those rows and not those bounds. So a singleton row is priced from the
      // ray alone -- `-K_j'y`, no cost in it -- and against the bound the reduced proof used
      // for its column, not from the reduced cost and the point, which mean nothing here.
      // Without this the example in PresolveSuite restored a dual that scored 8.6e-6 against
      // a tolerance of 1e-8, under a status that says it is a certificate.
      val ray = solution.status == SolveStatus.PrimalInfeasible
      // For each original column, the bounds it had in the problem the reduced solve saw: the
      // reduced problem's for a column that survived, and on both sides the value of one that
      // was removed.
      val boundBelow = new Array[Double](n)
      val boundAbove = new Array[Double](n)
      var k          = 0
      while k < columnMap.length do
        boundBelow(columnMap(k)) = reducedOrNull.lowerRaw(k)
        boundAbove(columnMap(k)) = reducedOrNull.upperRaw(k)
        k += 1
      def removedAt(index: Int, value: Double): Unit =
        boundBelow(index) = value
        boundAbove(index) = value
      undo.foreach {
        case Undo.FixedColumn(index, value)    => removedAt(index, value)
        case Undo.EmptyColumn(index, value, _) => removedAt(index, value)
        case _                                 => ()
      }

      undo.foreach {
        case Undo.FixedColumn(index, value) =>
          primal(index) = value
          // Computed now, not left for later. `undo` runs newest first, so every
          // row that survived the fix or was removed after it already has its
          // dual, and the rows that CAUSED the fix -- singleton rows that pinned
          // its bounds together -- come next and need this value to price
          // themselves. Left as NaN until the end, those rows priced at zero and
          // the whole cost stayed on the column, where `Kkt.evaluate` measures it
          // against the column's ORIGINAL bounds, which do not hold it: TIMES
          // demo12 restored with a dual residual of 41.7 that way.
          reduced0(index) = reducedCostNow(index)
        case Undo.EmptyColumn(index, value, cost) =>
          primal(index) = value
          reduced0(index) = cost
        case Undo.EmptyRow(index) =>
          dual(index) = 0.0
        case Undo.SingletonRow(index, column, coefficient, bound) =>
          // The row was folded into a bound, so it is priced only when it is the bound that
          // holds the column's cost. `Kkt.evaluate` and `Certificates.primalInfeasibility`
          // charge a positive reduced cost to the lower bound and a negative one to the
          // upper, so the row that supplied that bound takes it. Any other row is slack, and
          // pricing it would leave the reduced cost no longer equal to `c - K'y`.
          //
          // Not by how near the point is to the bound: a solve leaves it only as near as its
          // tolerance, and a test at 1e-7 then found no row binding, dropped the dual and
          // left the cost on a column with no bound to hold it (#80).
          val rc      = if ray then priced(0.0, column) else reduced0(column)
          val held    = if rc > 0.0 then boundBelow(column) else boundAbove(column)
          val onBound = math.abs(held - bound) <= 1e-7 * math.max(1.0, math.abs(bound))
          val price   = if coefficient != 0.0 then rc / coefficient else 0.0
          // A `>=` row can only push, so only a non-negative price is a dual of it.
          // When two singleton rows pin a column from both sides both are on the
          // bound, and the one whose price would be negative is the side the cost
          // is not pressing against; it is slack in the dual sense and the other
          // row claims the cost when its turn comes.
          val inCone = index < original.numEqualities || price >= 0.0
          // A `>=` row whose bound was beaten, by the column's own or by another row's, never
          // held the column: `x >= -5e-8` beside `x >= 0` is slack at x = 0, yet x = 0 sits within the
          // tolerance above of -5e-8. Pricing it put a dual on a row with a different
          // right-hand side from the bound actually binding, and the dual objective off by
          // `price * (bound - lower)` -- -50 against a primal of 0 in the PresolveSuite case,
          // still reported Optimal. Left unpriced, the cost stays on the column's reduced
          // cost, where KKT values it at the column's own bound. An equality row binds always.
          val dominated =
            index >= original.numEqualities &&
              (if coefficient > 0.0 then bound < boundBelow(column)
               else bound > boundAbove(column))
          if onBound && !dominated && coefficient != 0.0 && !rc.isNaN && rc != 0.0 && inCone then
            dual(index) = price
            // Transfer the reduced cost to the row rather than counting it in
            // both places. A second singleton row on the same column then sees
            // nothing left to claim and correctly prices at zero. (Read from the column,
            // not `rc`: for a ray `rc` has no cost in it.)
            reduced0(column) = reduced0(column) - coefficient * price
          else dual(index) = 0.0
      }

      // An improving direction was removed with its column, so the reduced
      // problem cannot express the unboundedness. It can, however, settle the
      // question the direction left open: if the remaining rows are feasible
      // then the original is unbounded, and if they are not then the original
      // is simply infeasible and the direction proved nothing.
      val status =
        if unboundedIfFeasible && solution.status == SolveStatus.Optimal then
          SolveStatus.DualInfeasible
        else solution.status

      // A `DualInfeasible` result carries its certificate in `primal`, as `Pdhg`'s does: the
      // direction, not a feasible point, which is what the restored point would otherwise be.
      if status == SolveStatus.DualInfeasible then
        if solution.status == SolveStatus.Optimal then
          // The reduced problem has an optimum, so the direction is all in the columns
          // removed as unbounded.
          java.util.Arrays.fill(primal, 0.0)
        else
          // The reduced solve found a direction of its own, and the kept columns hold it. A
          // removed column was fixed or sat at a finite bound: it does not move along any
          // direction, and its value, which the loop above wrote, is not part of one. With
          // z fixed at 5 beside a direction of length 4e5, the 5 alone put the certificate's
          // shortfall at 1.2e-5 against 1e-8.
          undo.foreach {
            case Undo.FixedColumn(index, _)    => primal(index) = 0.0
            case Undo.EmptyColumn(index, _, _) => primal(index) = 0.0
            case _                             => ()
          }
        // Either way the columns removed as unbounded improve the objective too, and are in
        // no row the direction could break.
        improvingDirections.foreach((column, sign) => primal(column) = sign)

      val restoredPrimal = Unsafe.wrap(primal)
      val restoredKkt    = Kkt.evaluate(original, primal, dual)
      solution.copy(
        // An optimal point whose objective in the original is not finite is not a success, by
        // the test `Pdhg` puts to its own. The other verdicts do not rest on the objective.
        status =
          if status == SolveStatus.Optimal && !restoredKkt.isFinite then SolveStatus.NumericalError
          else status,
        primal = restoredPrimal,
        dual = Unsafe.wrap(dual),
        reducedCosts = Unsafe.wrap(reduced0),
        objectiveValue = original.primalObjective(restoredPrimal),
        // From the restored pair against the original, as `Pdhg` sets its own --
        // not the reduced solve's, which describes a different problem.
        dualObjectiveValue = restoredKkt.dualObjective,
        kkt = restoredKkt,
        // Unset: the step size and primal weight the reduced solve ended on are in the
        // reduced problem's scaling, and a warm start of the original must not take them.
        finalStepSize = Double.NaN,
        finalPrimalWeight = Double.NaN,
      )

  end PresolveResult

  /** Reduce `problem` as far as the exact rules allow.
    *
    * Applied repeatedly until nothing changes, because the reductions feed each
    * other: folding a singleton row into a bound can fix a variable, and
    * removing a fixed variable can empty a row.
    */
  def apply(problem: LpProblem, maxPasses: Int = 20): PresolveResult =
    val n = problem.numVariables
    val m = problem.numConstraints

    val colAlive = Array.fill(n)(true)
    val rowAlive = Array.fill(m)(true)
    val lower    = problem.lowerRaw.clone()
    val upper    = problem.upperRaw.clone()
    val rhs      = problem.rhsRaw.clone()
    // Contribution of already-fixed variables, subtracted from each row's rhs.
    val fixedShift = new Array[Double](m)
    val fixedValue = new Array[Double](n)

    val undo = mutable.ListBuffer.empty[Undo]
    var fixedColumns  = 0
    var emptyColumns  = 0
    var emptyRows     = 0
    var singletonRows = 0
    var infeasible    = false
    var unboundedIfFeasible = false
    val improving           = mutable.ArrayBuffer.empty[(Int, Double)]

    val matrix    = problem.constraintMatrix
    val transpose = matrix.transpose

    def rowEntries(r: Int): Seq[(Int, Double)] =
      (matrix.rowPtr(r) until matrix.rowPtr(r + 1))
        .map(p => (matrix.colIndices(p), matrix.values(p)))
        .filter((c, _) => colAlive(c))

    def colEntries(c: Int): Seq[(Int, Double)] =
      (transpose.rowPtr(c) until transpose.rowPtr(c + 1))
        .map(p => (transpose.colIndices(p), transpose.values(p)))
        .filter((r, _) => rowAlive(r))

    // Folding a column into its rows moves `a * value` to each right-hand side. Where that
    // would leave one that is not finite -- the product overflows, or two of them do with
    // opposite signs -- the column stays in the problem and this answers false. A NaN shift
    // used to pass the contradiction test below and reach the builder as a NaN bound.
    def fixColumn(c: Int, value: Double): Boolean =
      val entries  = colEntries(c)
      val foldable = entries.forall((r, a) => (rhs(r) - (fixedShift(r) + a * value)).isFinite)
      if foldable then
        colAlive(c) = false
        fixedValue(c) = value
        fixedColumns += 1
        undo.prepend(Undo.FixedColumn(c, value))
        entries.foreach { (r, a) => fixedShift(r) += a * value }
      foldable

    var pass    = 0
    var changed = true
    while changed && pass < maxPasses && !infeasible do
      changed = false
      pass += 1

      // Variables pinned by their own bounds carry no freedom.
      var c = 0
      while c < n && !infeasible do
        if colAlive(c) && lower(c) == upper(c) && lower(c).isFinite && fixColumn(c, lower(c)) then
          changed = true
        c += 1

      var r = 0
      while r < m && !infeasible do
        if rowAlive(r) then
          val entries  = rowEntries(r)
          val adjusted = rhs(r) - fixedShift(r)
          val isEquality = r < problem.numEqualities

          if entries.isEmpty then
            // Nothing left to satisfy it with: either it holds outright or the
            // problem has no solution at all.
            // Scaled, not absolute: `adjusted` accumulates over every fixed
            // column in the row, so its rounding error grows with the row's
            // magnitude. At the 1e6-1e7 coefficients common in Netlib, an
            // absolute 1e-9 would be inside the cancellation error, and a false
            // positive here declares a feasible problem infeasible.
            val magnitude = math.max(math.abs(rhs(r)), math.abs(fixedShift(r)))
            val scale     = if magnitude.isFinite then 1e-9 * math.max(1.0, magnitude) else 1e-9
            val holds = if isEquality then math.abs(adjusted) <= scale else adjusted <= scale
            if !holds then infeasible = true
            else
              rowAlive(r) = false
              emptyRows += 1
              undo.prepend(Undo.EmptyRow(r))
              changed = true
          else if entries.length == 1 && (adjusted / entries.head._2).isFinite then
            // One entry means the row is a bound on that variable in disguise. Unless the
            // bound is not a number a double holds (the division overflows); then the row
            // stays.
            val (col, a) = entries.head
            val bound    = adjusted / a
            var lo       = lower(col)
            var hi       = upper(col)
            if isEquality then
              lo = math.max(lo, bound)
              hi = math.min(hi, bound)
            else if a > 0.0 then lo = math.max(lo, bound)
            else hi = math.min(hi, bound)

            // Scaling by a non-finite magnitude yields NaN, and NaN comparisons
            // are false -- which would silently widen the box instead of proving
            // infeasibility. Infinite operands are compared directly.
            val contradictory =
              if !lo.isFinite || !hi.isFinite then lo > hi
              else lo > hi + 1e-9 * math.max(1.0, math.max(math.abs(lo), math.abs(hi)))
            if contradictory then infeasible = true
            else
              lower(col) = lo
              upper(col) = math.max(hi, lo)
              rowAlive(r) = false
              singletonRows += 1
              undo.prepend(Undo.SingletonRow(r, col, a, bound))
              changed = true
        r += 1

      // Variables in no surviving row are decided by their cost alone.
      c = 0
      while c < n && !infeasible do
        if colAlive(c) && colEntries(c).isEmpty then
          val cost = problem.objectiveRaw(c)
          val at =
            if cost > 0.0 then lower(c)
            else if cost < 0.0 then upper(c)
            else if lower(c).isFinite then lower(c)
            else if upper(c).isFinite then upper(c)
            else 0.0
          if !at.isFinite then
            // The objective runs away along this variable and no surviving row
            // stops it. That is unboundedness *if the rest of the problem is
            // feasible* -- nothing here establishes that it is, and on an
            // infeasible problem the correct answer is still infeasible. The
            // reduction proceeds and the reduced solve resolves the flag.
            unboundedIfFeasible = true
            // Down when the cost is positive (the lower bound is the infinite one), up otherwise.
            improving += ((c, if cost > 0.0 then -1.0 else 1.0))
            colAlive(c) = false
            emptyColumns += 1
            // Restored at zero, or at the bound nearest it: a solve that ends without a
            // conclusion still returns a point, and that point is inside the box.
            val value =
              if lower(c) > 0.0 then lower(c)
              else if upper(c) < 0.0 then upper(c)
              else 0.0
            undo.prepend(Undo.EmptyColumn(c, value, cost))
          else
            colAlive(c) = false
            fixedValue(c) = at
            emptyColumns += 1
            undo.prepend(Undo.EmptyColumn(c, at, cost))
          changed = true
        c += 1

    val stats = Stats(fixedColumns, emptyColumns, emptyRows, singletonRows)

    if infeasible then
      new PresolveResult(
        problem, problem, stats, Nil, Array.empty, Array.empty,
        provenInfeasible = true,
        unboundedIfFeasible = false,
      )
    else
      // Renumber what survives, keeping a map back to the original indices.
      val columnMap = Array.fill(n)(-1)
      val rowMap    = Array.fill(m)(-1)
      var nextCol   = 0
      var i         = 0
      while i < n do
        if colAlive(i) then
          columnMap(nextCol) = i
          nextCol += 1
        i += 1
      var nextRow = 0
      i = 0
      while i < m do
        if rowAlive(i) then
          rowMap(nextRow) = i
          nextRow += 1
        i += 1

      val oldToNewCol = Array.fill(n)(-1)
      i = 0
      while i < nextCol do
        oldToNewCol(columnMap(i)) = i
        i += 1

      val builder = LpProblem.builder(nextCol)
      // Fixed variables contribute a constant to the objective.
      var offset = problem.objectiveOffset
      i = 0
      while i < n do
        if !colAlive(i) then offset += problem.objectiveRaw(i) * fixedValue(i)
        i += 1
      // Where that constant is not finite -- a product overflows, or the sum does -- it is left
      // out: the reduced problem has the same solutions without it, and with it no solve could
      // end `Optimal`. `restore` says so where the original's objective is what was asked for.
      builder.objectiveOffset(if offset.isFinite then offset else problem.objectiveOffset)

      i = 0
      while i < nextCol do
        val old = columnMap(i)
        builder.objectiveCoefficient(i, problem.objectiveRaw(old))
        builder.bounds(i, lower(old), upper(old))
        i += 1

      // Equalities must still precede inequalities, and the builder handles
      // that ordering itself.
      i = 0
      while i < nextRow do
        val old     = rowMap(i)
        val entries = rowEntries(old).map((c, a) => (oldToNewCol(c), a))
        val value   = rhs(old) - fixedShift(old)
        if old < problem.numEqualities then builder.equalityConstraint(entries, value)
        else builder.greaterThan(entries, value)
        i += 1

      val (reducedProblem, _) = builder.build()
      new PresolveResult(
        problem,
        reducedProblem,
        stats,
        undo.toList,
        java.util.Arrays.copyOf(columnMap, nextCol),
        java.util.Arrays.copyOf(rowMap, nextRow),
        provenInfeasible = false,
        unboundedIfFeasible = unboundedIfFeasible,
        improvingDirections = improving.toList,
      )

end Presolve
