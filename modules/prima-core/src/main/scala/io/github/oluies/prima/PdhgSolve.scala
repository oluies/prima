package io.github.oluies.prima

import io.github.oluies.prima.kernels.Kernels

/** What the methods of [[PdhgMethod]] have in common: the equilibrated problem on the device, where
  * to start, and the evaluation of an iterate against the problem as it was given.
  */
private[prima] abstract class PdhgSolve(
    problem: LpProblem,
    params: PdhgParams,
    protected val k: Kernels,
    warmStart: Option[Pdhg.WarmStart],
    plan: Option[ScalingPlan],
):

  protected val n   = problem.numVariables
  protected val m   = problem.numConstraints
  protected val nEq = problem.numEqualities

  // The supplied plan, or one derived here. Identical either way: a plan is
  // the matrix-only half of what `Scaling.apply` computes, and applying it
  // runs the same arithmetic over the cost, the right-hand side and the box.
  protected val scaled   = plan.fold(Scaling(problem, params.scaling))(_.applyTo(problem))
  protected val sp       = scaled.problem
  protected val rowScale = scaled.rowScale
  protected val colScale = scaled.colScale

  // Termination is judged on the original problem, so its data norms are the
  // ones the relative tolerances are measured against.
  protected val rhsNorm       = Kkt.norm2(problem.rhsRaw)
  protected val objectiveNorm = Kkt.norm2(problem.objectiveRaw)

  protected val matrix          = k.uploadMatrix(sp.constraintMatrix)
  protected val matrixTranspose = k.uploadMatrix(sp.constraintMatrix.transpose)

  protected val cost  = k.upload(sp.objectiveRaw)
  protected val rhs   = k.upload(sp.rhsRaw)
  protected val lower = k.upload(sp.lowerRaw)
  protected val upper = k.upload(sp.upperRaw)

  // Host mirrors, in original (unscaled) coordinates.
  protected val hostX   = new Array[Double](n)
  protected val hostY   = new Array[Double](m)
  protected val hostKx  = new Array[Double](m)
  protected val hostKtY = new Array[Double](n)

  protected val startNanos = System.nanoTime()

  // -- the starting point, scaled --------------------------------------------

  protected def startPrimal(): Array[Double] =
    // Without a warm start, x begins at zero projected into the box — zero
    // itself need not satisfy the bounds — and y at zero, which is always in
    // the cone. A warm start is given in the caller's coordinates and has to
    // be scaled in, then projected, since a point from a different precision
    // or a parent subproblem is not guaranteed to be feasible here.
    val start = warmStart match
      case Some(ws) =>
        require(
          ws.primal.length == n,
          s"warm start has ${ws.primal.length} primal entries, expected $n",
        )
        require(ws.primal.forall(_.isFinite), "warm start primal vector is not finite")
        // `scalePrimal` allocates its own output and never writes to its
        // argument, so passing the read-only view directly is correct.
        scaled.scalePrimal(Unsafe.raw(ws.primal))
      case None => new Array[Double](n)

    var i = 0
    while i < n do
      val l = sp.lowerRaw(i)
      val u = sp.upperRaw(i)
      val v = start(i)
      start(i) = if v < l then l else if v > u then u else v
      i += 1
    start

  protected def startDual(): Array[Double] =
    val start = new Array[Double](m)
    warmStart.foreach { ws =>
      require(ws.dual.length == m, s"warm start has ${ws.dual.length} dual entries, expected $m")
      require(ws.dual.forall(_.isFinite), "warm start dual vector is not finite")
      var r = 0
      while r < m do
        val v = Unsafe.raw(ws.dual)(r) / rowScale(r)
        // Equality multipliers are free; inequality multipliers must be in
        // the cone, and a warm start may not respect that.
        start(r) = if r >= nEq && v < 0.0 then 0.0 else v
        r += 1
    }
    start

  // -- evaluation ------------------------------------------------------------

  /** Evaluate a scaled iterate against the '''original''' problem.
    *
    * Tolerances have to mean something in the user's units, not in the
    * equilibrated ones, so everything is mapped back first. That costs no
    * sparse products: because the scaling is diagonal, the original matrix
    * products are the scaled ones divided elementwise by the same diagonals.
    */
  protected def evaluate(xv: k.Vec, yv: k.Vec, kxv: k.Vec, ktYv: k.Vec): KktError =
    k.download(xv, hostX)
    k.download(yv, hostY)
    k.download(kxv, hostKx)
    k.download(ktYv, hostKtY)
    unscaleInPlace()
    Kkt.evaluate(problem, hostX, hostY, hostKx, hostKtY)

  protected def unscaleInPlace(): Unit =
    var i = 0
    while i < n do
      hostX(i) *= colScale(i)
      hostKtY(i) /= colScale(i)
      i += 1
    var r = 0
    while r < m do
      hostY(r) *= rowScale(r)
      hostKx(r) /= rowScale(r)
      r += 1

  /** Certificates are tested on the host mirror, which [[evaluate]] has just
    * filled with the unscaled iterate and its matrix products.
    *
    * Products computed in float32 are off by about 1e-7 of their terms, which can make a shortfall
    * look like none. So what passes on them is tested again on products computed here in double
    * precision (oluies/prima#90). That test is no tighter than float32 iterates can meet: held to
    * the default 1e-8 it would refuse true certificates too.
    */
  protected def classify(): Option[SolveStatus] =
    val tolerance = params.infeasibilityTolerance
    val found     = Certificates.classify(problem, hostX, hostY, tolerance, hostKx, hostKtY)
    if k.capabilities.supportsFloat64 then found
    else
      found.filter { status =>
        Certificates.classify(problem, hostX, hostY, math.max(tolerance, PdhgSolve.Float32Tolerance)).contains(status)
      }

  protected def converged(error: KktError): Boolean =
    Kkt.convergence(error, rhsNorm, objectiveNorm, params.epsAbs, params.epsRel).converged

  protected def timedOut: Boolean = params.timeLimitMillis.exists(elapsedMillis >= _)

  protected def elapsedMillis: Long = (System.nanoTime() - startNanos) / 1000000L

  // -- result --------------------------------------------------------------

  protected def finish(
      status: SolveStatus,
      error: KktError,
      iterations: Int,
      restarts: Int,
      stepSize: Double,
      primalWeight: Double,
  ): LpSolution =
    // `hostX`/`hostY` already hold the unscaled iterate this status refers to,
    // because every terminal path runs through `evaluate` last.
    val reduced = new Array[Double](n)
    var i       = 0
    while i < n do
      reduced(i) = problem.objectiveRaw(i) - hostKtY(i)
      i += 1

    LpSolution(
      status = status,
      primal = Unsafe.wrap(hostX.clone()),
      dual = Unsafe.wrap(hostY.clone()),
      reducedCosts = Unsafe.wrap(reduced),
      objectiveValue = error.primalObjective,
      dualObjectiveValue = error.dualObjective,
      iterations = iterations,
      restarts = restarts,
      solveTimeMillis = elapsedMillis,
      kkt = error,
      finalStepSize = stepSize,
      finalPrimalWeight = primalWeight,
    )

end PdhgSolve

private[prima] object PdhgSolve:
  /** The least tolerance a certificate from a float32 backend is held to. */
  private val Float32Tolerance = 1e-6
