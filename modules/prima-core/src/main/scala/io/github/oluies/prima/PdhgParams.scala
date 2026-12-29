package io.github.oluies.prima

/** How the iterates of PDHG are accelerated. */
enum PdhgMethod:
  /** An adaptive step, and restarts at the current iterate or the average, whichever is better: the
    * method of PDLP. The default, and the one every implementation of Prima has.
    */
  case Average

  /** A constant step reflected and drawn back to the last restart point, which needs no average.
    *
    * On real models it took about half the iterations of [[Average]], and an iteration costs no
    * more; on some it takes longer. Newer and less tried, and in Scala and Rust only. It follows its own
    * restart and weight rules: of the restart parameters it reads `restartArtificialFraction`, and it
    * does not read `primalWeightSmoothing`.
    */
  case Halpern

/** Tuning for the restarted PDHG method.
  *
  * Defaults follow PDLP. The restart and step-size constants in particular are
  * not free parameters to taste — they come from the paper's experiments and
  * changing them mostly makes things worse.
  */
final case class PdhgParams(
    /** Absolute slack allowed on each termination criterion. */
    epsAbs: Double = 1e-8,

    /** Slack proportional to the problem's own data norms. */
    epsRel: Double = 1e-8,

    maxIterations: Int = 100_000,

    timeLimitMillis: Option[Long] = None,

    /** How often to leave the inner loop to test convergence and restarts.
      *
      * Every evaluation costs a device-to-host copy, so testing each iteration
      * would dominate the run on a GPU; testing too rarely wastes iterations
      * past the point of convergence.
      */
    evaluationFrequency: Int = 64,

    scaling: ScalingParams = ScalingParams.default,

    /** How close a Farkas direction must come to being exact before the solver
      * is willing to declare infeasibility on its strength.
      */
    infeasibilityTolerance: Double = 1e-8,

    /** Restart as soon as the KKT error has fallen this far since the last
      * restart, without waiting for anything else.
      */
    restartSufficientReduction: Double = 0.2,

    /** Restart on this much reduction, but only once progress has stalled. */
    restartNecessaryReduction: Double = 0.8,

    /** Restart unconditionally once the current period has run this long
      * relative to the whole solve, which bounds how much work a period can
      * waste when the error measure is uninformative.
      */
    restartArtificialFraction: Double = 0.36,

    /** Weight on the new estimate when re-balancing primal against dual
      * progress at a restart. `0` freezes the primal weight, `1` discards
      * history.
      */
    primalWeightSmoothing: Double = 0.5,

    /** Which form of the method to run. Presolve, branch-and-bound and the modelling layer pass it
      * on.
      */
    method: PdhgMethod = PdhgMethod.Average,
):
  require(epsAbs >= 0.0, s"epsAbs must be non-negative, got $epsAbs")
  require(epsRel >= 0.0, s"epsRel must be non-negative, got $epsRel")
  require(maxIterations > 0, s"maxIterations must be positive, got $maxIterations")
  require(evaluationFrequency > 0, s"evaluationFrequency must be positive, got $evaluationFrequency")
  require(
    primalWeightSmoothing >= 0.0 && primalWeightSmoothing <= 1.0,
    s"primalWeightSmoothing must lie in [0, 1], got $primalWeightSmoothing",
  )
  require(
    restartSufficientReduction > 0.0 && restartSufficientReduction <= restartNecessaryReduction,
    "restartSufficientReduction must be positive and no greater than restartNecessaryReduction",
  )
  // Zero would make the artificial criterion fire at every checkpoint, throwing
  // away the running average before it can ever be the better candidate — a
  // silent collapse in convergence rather than a configuration error.
  require(
    restartArtificialFraction > 0.0 && restartArtificialFraction <= 1.0,
    s"restartArtificialFraction must lie in (0, 1], got $restartArtificialFraction",
  )
  // Negative would make every certificate test fail, silently disabling
  // infeasibility detection.
  require(
    infeasibilityTolerance >= 0.0,
    s"infeasibilityTolerance must be non-negative, got $infeasibilityTolerance",
  )

object PdhgParams:
  val default: PdhgParams = PdhgParams()

  /** Loose tolerances, for a first pass or for a subproblem inside a
    * branch-and-bound tree where an exact bound is not yet worth paying for.
    */
  val loose: PdhgParams = PdhgParams(epsAbs = 1e-6, epsRel = 1e-6)
