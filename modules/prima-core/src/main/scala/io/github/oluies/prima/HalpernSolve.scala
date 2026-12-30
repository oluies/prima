package io.github.oluies.prima

import io.github.oluies.prima.kernels.Kernels

/** One solve by restarted Halpern PDHG, [[PdhgMethod.Halpern]].
  *
  * With `T(z)` one step of primal-dual hybrid gradient from `z = (x, y)` and `z0` the point of the
  * last restart, the `k`-th iteration of a period is
  *
  * {{{
  *   z := (k+1)/(k+2) (2 T(z) - z) + 1/(k+2) z0
  * }}}
  *
  * a step taken twice as far as PDHG takes it, and drawn back to where the period began. Lu and
  * Yang, "Restarted Halpern PDHG for Linear Programming" (arXiv 2407.16144), show that it converges
  * linearly on a linear program without averaging. The restarts, the constant step and the rule for
  * the primal weight are those of cuPDLPx (arXiv 2507.14051), with its constants.
  *
  * What is judged and returned is `T(z)`, which is in its box and its cone; `z` is in neither.
  *
  * An iteration takes two sparse products, as [[Pdhg]]'s does, and an evaluation two more.
  */
private[prima] final class HalpernSolve(
    problem: LpProblem,
    params: PdhgParams,
    kernels: Kernels,
    cancelled: () => Boolean,
    warmStart: Option[Pdhg.WarmStart],
    plan: Option[ScalingPlan],
) extends PdhgSolve(problem, params, kernels, warmStart, plan):
  import HalpernSolve.*

  // The iterate `z`, and `K'y` for the next step.
  private val x   = k.upload(startPrimal())
  private val y   = k.upload(startDual())
  private val ktY = k.allocate(n)

  // `T(z)` and, where it is evaluated, its products.
  private val xT   = k.allocate(n)
  private val yT   = k.allocate(m)
  private val kxT  = k.allocate(m)
  private val ktYT = k.allocate(n)

  // `z0` and its products.
  private val x0   = k.allocate(n)
  private val y0   = k.allocate(m)
  private val kx0  = k.allocate(m)
  private val ktY0 = k.allocate(n)

  private val xBar  = k.allocate(n)
  private val kxBar = k.allocate(m)
  private val dx    = k.allocate(n)
  private val dy    = k.allocate(m)
  private val kdx   = k.allocate(m)
  private val ktDy  = k.allocate(n)
  private val sums  = new Array[Double](3)

  // The method converges for any constant step under `1 / ||K||`. The estimate comes from below,
  // and far nearer than the 0.2% this leaves.
  private val stepSize =
    val norm = sp.constraintMatrix.spectralNorm
    if norm > 0.0 then StepFraction / norm else 1.0

  // cuPDLPx divides the cost and the right-hand sides, bounds included, by these norms and starts
  // the weight at 1. Dividing them is a change of units, which comes to starting it here.
  private var primalWeight =
    (Kkt.norm2(sp.objectiveRaw) + 1.0) / (Kkt.norm2(sp.rhsRaw ++ finite(sp.lowerRaw) ++ finite(sp.upperRaw)) + 1.0)

  // The running product of the weight's past errors, each to a power that fades.
  private var pastErrors = 1.0

  private var iteration = 0
  private var restarts  = 0

  def run(): LpSolution =
    k.spmv(matrix, x, kx0)
    k.spmv(matrixTranspose, y, ktY)
    val initial = evaluate(x, y, kx0, ktY)
    if converged(initial) then finish(SolveStatus.Optimal, initial, 0, 0, stepSize, primalWeight)
    else
      k.copy(x, x0)
      k.copy(y, y0)
      k.copy(ktY, ktY0)

      var inPeriod     = 0
      var firstMove    = 0.0
      var previousMove = Double.PositiveInfinity
      var result: Option[LpSolution] = None

      while result.isEmpty do
        step()
        iteration += 1
        if inPeriod == 0 then
          // `K x` is at hand, `x` being `x0`, and `K dx = (K xBar - K x) / 2`.
          k.axpby(0.5, kxBar, -0.5, kx0, kdx)
          firstMove = movement()
          previousMove = firstMove

        val last       = iteration >= params.maxIterations
        var restarting = false
        if last || iteration % params.evaluationFrequency == 0 then
          k.spmv(matrix, xT, kxT)
          k.spmv(matrixTranspose, yT, ktYT)
          result = verdict(last)
          if result.isEmpty then
            // `K dx` again without a product: `K xBar = 2 K xT - K x`.
            k.axpby(1.0, kxBar, -1.0, kxT, kdx)
            val move = movement()
            restarting = inPeriod > 0 && (
              move <= SufficientReduction * firstMove
                || (move <= NecessaryReduction * firstMove && move > previousMove)
                || inPeriod.toDouble >= params.restartArtificialFraction * iteration.toDouble
            )
            previousMove = move

        if restarting then
          restart()
          inPeriod = 0
        else if result.isEmpty then
          val keep = (inPeriod + 1.0) / (inPeriod + 2.0)
          val back = 1.0 / (inPeriod + 2.0)
          k.axpby(2.0 * keep, xT, -keep, x, x)
          k.axpby(1.0, x, back, x0, x)
          k.axpby(2.0 * keep, yT, -keep, y, y)
          k.axpby(1.0, y, back, y0, y)
          k.spmv(matrixTranspose, y, ktY)
          inPeriod += 1

      result.get

  /** `(xT, yT) := T(x, y)`. */
  private def step(): Unit =
    k.primalStep(x, ktY, cost, lower, upper, stepSize / primalWeight, xT)
    k.axpby(2.0, xT, -1.0, x, xBar)
    k.spmv(matrix, xBar, kxBar)
    k.dualStep(y, kxBar, rhs, stepSize * primalWeight, nEq, yT)

  /** `||z - T(z)||` in the norm the method contracts in, given `K dx` for `dx = xT - x`:
    * `w/s ||dx||^2 + 2 dy' K dx + ||dy||^2 / (s w)`, `s` being the step and `w` the primal weight.
    * It is zero at a solution and only there, and never grows within a period.
    */
  private def movement(): Double =
    k.axpby(1.0, xT, -1.0, x, dx)
    k.axpby(1.0, yT, -1.0, y, dy)
    k.squaredNormsAndDot(dx, dy, kdx, sums)
    val square =
      primalWeight / stepSize * sums(0) + 2.0 * sums(2) + sums(1) / (stepSize * primalWeight)
    // Below zero only by rounding, the step being under `1 / ||K||`.
    math.sqrt(math.max(0.0, square))

  /** The solve's result, if `T(z)`, its products just computed, ends it. */
  private def verdict(last: Boolean): Option[LpSolution] =
    def ends(status: SolveStatus, error: KktError) =
      Some(finish(status, error, iteration, restarts, stepSize, primalWeight))

    val error = evaluate(xT, yT, kxT, ktYT)
    if converged(error) then ends(SolveStatus.Optimal, error)
    else
      classify() match
        case Some(status) => ends(status, error)
        case None         =>
          // On a problem without a solution the iterates run away along a certificate. How far
          // they have come since the restart points along it better than where they are: of the
          // directions tried it settled the most problems soonest. The evaluation puts it where
          // `classify` and `finish` read, so it is what is returned.
          k.axpby(1.0, xT, -1.0, x0, dx)
          k.axpby(1.0, yT, -1.0, y0, dy)
          k.axpby(1.0, kxT, -1.0, kx0, kdx)
          k.axpby(1.0, ktYT, -1.0, ktY0, ktDy)
          evaluate(dx, dy, kdx, ktDy)
          // Those products are differences of rounded ones. Once the solve has stalled they are
          // nothing but rounding, and on a problem with a solution can be zero where the drift's own
          // are not, which reads as a proof that it has none. So they only say when to look: what
          // decides is the products of the drift itself.
          classify().flatMap(_ => confirmed()) match
            case Some((status, drift)) => ends(status, drift)
            case None                  =>
              val stop =
                if last then Some(SolveStatus.IterationLimit)
                else if cancelled() then Some(SolveStatus.Interrupted)
                else if timedOut then Some(SolveStatus.TimeLimit)
                else None
              // The point again, which the drift has replaced in the host's copy.
              stop.flatMap(ends(_, evaluate(xT, yT, kxT, ktYT)))

  /** The verdict on the direction in the host's copy, and its evaluation, with its products computed
    * from it in the problem's own units and in double precision.
    */
  private def confirmed(): Option[(SolveStatus, KktError)] =
    problem.constraintMatrix.multiplyInto(hostX, hostKx)
    problem.constraintMatrix.transpose.multiplyInto(hostY, hostKtY)
    classify().map(_ -> Kkt.evaluate(problem, hostX, hostY, hostKx, hostKtY))

  /** Begin a period at `T(z)`, with the primal weight set by how far each block came in the last.
    *
    * The error is the weight times the ratio of the primal's way to the dual's, which is 1 when the
    * two are balanced. This is cuPDLPx's rule for the logarithm of the weight, with its gains,
    * written with powers: they are computed alike on every platform, see [[Reproducible]].
    *
    * A way counts as at least `LeastWay` of the block's own size, or as none if the block has not
    * moved at all, which leaves the weight as it is. Without that, where one block
    * converges first, its way shrinks to rounding, the weight follows it there, and the other block
    * never settles (oluies/prima#98). cuPDLPx guards against this in its code by going back to an
    * earlier weight once the residuals are far apart. That took up to five times the iterations
    * where every variable is bounded, for the dual residual is then zero from the start.
    */
  private def restart(): Unit =
    k.axpby(1.0, xT, -1.0, x0, dx)
    k.axpby(1.0, yT, -1.0, y0, dy)
    val error = primalWeight * way(dx, xT) / way(dy, yT)
    if error > 0.0 && error.isFinite then
      val errors = Reproducible.pow(pastErrors, ErrorDecay) * error
      val next = primalWeight * Reproducible.pow(error, -ProportionalGain) * Reproducible.pow(errors, -IntegralGain)
      if next > 0.0 && next.isFinite then
        pastErrors = errors
        primalWeight = next

    k.copy(xT, x0)
    k.copy(yT, y0)
    k.copy(kxT, kx0)
    k.copy(ktYT, ktY0)
    k.copy(xT, x)
    k.copy(yT, y)
    k.copy(ktYT, ktY)
    restarts += 1

  private val leastWay = if k.capabilities.supportsFloat64 then LeastWay else LeastWayFloat32

  private def way(moved: k.Vec, at: k.Vec): Double =
    val came = math.sqrt(k.squaredNorm(moved))
    if came > 0.0 then math.max(came, leastWay * math.sqrt(k.squaredNorm(at))) else 0.0

end HalpernSolve

private[prima] object HalpernSolve:
  // cuPDLPx's constants, section 5 of the paper.
  private val StepFraction        = 0.998
  private val SufficientReduction = 0.2
  private val NecessaryReduction  = 0.5
  private val ProportionalGain    = 0.99
  private val IntegralGain        = 0.01
  private val ErrorDecay          = 0.3

  // Well above rounding, and well below a way that matters. On 3,800 random problems anything from
  // 1e-8 to 1e-10 did as well.
  private val LeastWay = 1e-9

  // The same for a float32 backend, whose rounding is about 1e-7 (oluies/prima#102).
  private val LeastWayFloat32 = 1e-4

  private def finite(bounds: Array[Double]): Array[Double] = bounds.filter(_.isFinite)
