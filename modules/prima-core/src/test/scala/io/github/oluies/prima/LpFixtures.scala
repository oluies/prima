package io.github.oluies.prima

import scala.collection.mutable
import scala.util.Random

/** LP instances with known answers, in rough order of difficulty.
  *
  * The optima here were derived by hand or by inspection of the merit order,
  * not by running a solver, so they are an independent check rather than a
  * record of what some implementation happened to produce.
  */
object LpFixtures:

  final case class Instance(
      name: String,
      problem: LpProblem,
      expectedObjective: Option[Double],
      expectedPrimal: Option[Seq[Double]] = None,
      expectedStatus: SolveStatus = SolveStatus.Optimal,
  )

  private def inf  = Double.PositiveInfinity
  private def ninf = Double.NegativeInfinity

  /** `min x` subject to `x >= 3`, `x` in `[0, 10]`. Optimum 3. */
  val tinyLowerBound: Instance =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, 0.0, 10.0)
    b.greaterThan(Seq(0 -> 1.0), 3.0)
    Instance("tiny-lower-bound", b.build()._1, Some(3.0), Some(Seq(3.0)))

  /** The textbook product mix, as a minimisation.
    *
    * `max 3a + 5b` subject to `a <= 4`, `2b <= 12`, `3a + 2b <= 18`, both
    * non-negative. The optimum is `(2, 6)` with value 36, so minimising the
    * negated objective gives -36.
    */
  val productMix: Instance =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, -3.0)
    b.objectiveCoefficient(1, -5.0)
    b.bounds(0, 0.0, inf)
    b.bounds(1, 0.0, inf)
    b.lessThan(Seq(0 -> 1.0), 4.0)
    b.lessThan(Seq(1 -> 2.0), 12.0)
    b.lessThan(Seq(0 -> 3.0, 1 -> 2.0), 18.0)
    Instance("product-mix", b.build()._1, Some(-36.0), Some(Seq(2.0, 6.0)))

  /** `min 2x + 3y` subject to `x + y = 10`, `x` in `[0,6]`, `y` in `[0,10]`.
    * The cheaper variable saturates its bound: `x = 6`, `y = 4`, value 24.
    */
  val equalitySplit: Instance =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 2.0)
    b.objectiveCoefficient(1, 3.0)
    b.bounds(0, 0.0, 6.0)
    b.bounds(1, 0.0, 10.0)
    b.equalityConstraint(Seq(0 -> 1.0, 1 -> 1.0), 10.0)
    Instance("equality-split", b.build()._1, Some(24.0), Some(Seq(6.0, 4.0)))

  /** A degenerate vertex: the inequality and the equality are both tight at the
    * optimum and the optimal basis is not unique. `min x + y` subject to
    * `x + y >= 2`, `x - y = 0`, both in `[0, 5]`. Optimum `(1, 1)`, value 2.
    */
  val degenerate: Instance =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1.0)
    b.objectiveCoefficient(1, 1.0)
    b.bounds(0, 0.0, 5.0)
    b.bounds(1, 0.0, 5.0)
    b.greaterThan(Seq(0 -> 1.0, 1 -> 1.0), 2.0)
    b.equalityConstraint(Seq(0 -> 1.0, 1 -> -1.0), 0.0)
    Instance("degenerate", b.build()._1, Some(2.0), Some(Seq(1.0, 1.0)))

  /** Variables that are free in sign, which exercises the dual residual path
    * where a reduced cost has no finite bound to be absorbed by.
    * `min x - y` subject to `x + y = 0`, both in `[-1, 1]`. Optimum `(-1, 1)`.
    */
  val freeSign: Instance =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1.0)
    b.objectiveCoefficient(1, -1.0)
    b.bounds(0, -1.0, 1.0)
    b.bounds(1, -1.0, 1.0)
    b.equalityConstraint(Seq(0 -> 1.0, 1 -> 1.0), 0.0)
    Instance("free-sign", b.build()._1, Some(-2.0), Some(Seq(-1.0, 1.0)))

  /** A range constraint, which the builder must split into two rows.
    * `min x` subject to `2 <= x + y <= 5`, `y = 0` fixed by its bounds,
    * `x` in `[-10, 10]`. Optimum `x = 2`.
    */
  val rangeRow: Instance =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, -10.0, 10.0)
    b.bounds(1, 0.0, 0.0)
    b.constraint(Seq(0 -> 1.0, 1 -> 1.0), 2.0, 5.0)
    Instance("range-row", b.build()._1, Some(2.0), Some(Seq(2.0, 0.0)))

  /** `x >= 1` and `x <= 0` on a free variable: no feasible point exists. */
  val infeasible: Instance =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, ninf, inf)
    b.greaterThan(Seq(0 -> 1.0), 1.0)
    b.lessThan(Seq(0 -> 1.0), 0.0)
    Instance("infeasible", b.build()._1, None, None, SolveStatus.PrimalInfeasible)

  /** `min -x` with `x >= 0` and no upper bound: unbounded below. */
  val unbounded: Instance =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, -1.0)
    b.bounds(0, 0.0, inf)
    b.greaterThan(Seq(0 -> 1.0), 0.0)
    Instance("unbounded", b.build()._1, None, None, SolveStatus.DualInfeasible)

  /** Economic dispatch over a two-bus network and two snapshots — the shape
    * PyPSA's linear optimal power flow reduces to, in miniature.
    *
    * Two buses joined by one line of 30 MW capacity. Generators: `g1` at bus A
    * (10/MWh, 120 MW), `g2` at bus A (30/MWh, 100 MW), `g3` at bus B
    * (20/MWh, 90 MW). Loads are (100, 50) at the first snapshot and (80, 70) at
    * the second.
    *
    * Snapshot 1 dispatches on merit order alone: `g1` at 120, `g3` at 30, with
    * 20 MW flowing A to B, costing 1800. Snapshot 2 needs 40 MW across the line
    * but the limit is 30, so the line saturates and 10 MW of demand at B must be
    * met by the more expensive `g3` instead of `g1`: `g1` 110, `g3` 40, costing
    * 1900. Total 3700, with the line's dual pricing the congestion.
    *
    * Variables are ordered `[g1, g2, g3, flow]` per snapshot.
    */
  val economicDispatch: Instance =
    val snapshots = 2
    val loadsA    = Array(100.0, 80.0)
    val loadsB    = Array(50.0, 70.0)
    val costs     = Array(10.0, 30.0, 20.0)
    val caps      = Array(120.0, 100.0, 90.0)
    val lineLimit = 30.0

    val b = LpProblem.builder(4 * snapshots)
    for t <- 0 until snapshots do
      val base = 4 * t
      for g <- 0 until 3 do
        b.objectiveCoefficient(base + g, costs(g))
        b.bounds(base + g, 0.0, caps(g))
      b.bounds(base + 3, -lineLimit, lineLimit)
      // Bus A: local generation less the export equals local load.
      b.equalityConstraint(Seq(base -> 1.0, (base + 1) -> 1.0, (base + 3) -> -1.0), loadsA(t))
      // Bus B: local generation plus the import equals local load.
      b.equalityConstraint(Seq((base + 2) -> 1.0, (base + 3) -> 1.0), loadsB(t))

    Instance(
      "economic-dispatch",
      b.build()._1,
      Some(3700.0),
      Some(Seq(120.0, 0.0, 30.0, 20.0, 110.0, 0.0, 40.0, 30.0)),
    )

  /** Everything with a finite optimum, for suites that sweep the ladder. */
  val optimal: Seq[Instance] =
    Seq(tinyLowerBound, productMix, equalitySplit, degenerate, freeSign, rangeRow, economicDispatch)

  val conclusive: Seq[Instance] = optimal ++ Seq(infeasible, unbounded)

  /** oluies/prima#27: noaidi's `tech-capacity-limit` network at a hundredfold load, which
    * nothing can be built to meet, as the LP linopy writes for it (30 rows, 13 columns,
    * 4 equalities). Infeasible, and HiGHS agrees. Presolve folds 19 singleton rows into
    * bounds, and on the reduced problem the current dual iterate orbits the Farkas ray without
    * reaching it: before the average was tested too, PDHG ran to its iteration limit there while
    * the original was certified. Exported from the model exactly, in standard form.
    */
  val presolveHidesInfeasibility: Instance =
    val matrix = SparseMatrix.fromTriplets(
      30,
      13,
      Seq(
        (0, 3, 1.0), (0, 4, 1.0), (0, 6, 1.0), (0, 11, -1.0), (1, 5, 1.0), (1, 11, 1.0),
        (2, 7, 1.0), (2, 8, 1.0), (2, 10, 1.0), (2, 12, -1.0), (3, 9, 1.0), (3, 12, 1.0),
        (4, 0, 1.0), (5, 1, 1.0), (6, 2, 1.0), (7, 2, -1.0), (8, 3, 1.0), (9, 7, 1.0),
        (10, 3, -1.0), (11, 7, -1.0), (12, 4, 1.0), (13, 5, 1.0), (14, 6, 1.0), (15, 8, 1.0),
        (16, 9, 1.0), (17, 10, 1.0), (18, 0, 1.0), (18, 4, -1.0), (19, 1, 0.5), (19, 5, -1.0),
        (20, 2, 0.8), (20, 6, -1.0), (21, 0, 0.5), (21, 8, -1.0), (22, 1, 1.0), (22, 9, -1.0),
        (23, 2, 0.2), (23, 10, -1.0), (24, 11, 1.0), (25, 12, 1.0), (26, 11, -1.0), (27, 12, -1.0),
        (28, 0, -1.0), (28, 1, -1.0), (29, 1, -1.0),
      ),
    )
    val problem = LpProblem(
      objective = IArray(100.0, 90.0, 60.0, 80.0, 0.0, 0.0, 0.0, 80.0, 0.0, 0.0, 0.0, 0.0, 0.0),
      constraintMatrix = matrix,
      rhs = IArray(10000.0, 5000.0, 6000.0, 8000.0, 0.0, 0.0, 0.0, -50.0, 0.0, 0.0, -300.0, -300.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -500.0, -500.0, -500.0, -500.0, -120.0, -40.0),
      numEqualities = 4,
      variableLower = IArray(ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf),
      variableUpper = IArray(inf, inf, inf, inf, inf, inf, inf, inf, inf, inf, inf, inf, inf),
    )
    Instance("presolve-hides-infeasibility", problem, None, None, SolveStatus.PrimalInfeasible)

  /** Problems with an optimum that a direction gaining no more than it falls short by used to
    * decide: this one was called infeasible after 64 iterations.
    */
  val gainlessInfeasibility: Instance =
    val b = LpProblem.builder(3)
    Seq(-13.5, -88.5, 35961.3).zipWithIndex.foreach((c, j) => b.objectiveCoefficient(j, c))
    Seq(0.0, 5.7, 110.0).zipWithIndex.foreach((l, j) => b.bounds(j, l, inf))
    b.equalityConstraint(Seq(1 -> 2.3, 2 -> 0.78), 98.91)
    b.greaterThan(Seq(0 -> -0.75, 2 -> -0.2), -119.5)
    Instance("gainless-infeasibility", b.build()._1, Some(3953483.55), None, SolveStatus.Optimal)

  /** As [[gainlessInfeasibility]], and called unbounded. */
  val gainlessUnboundedness: Instance =
    val b = LpProblem.builder(5)
    Seq(561542.8, 0.0, 1803637.558, -270483.9, 0.792).zipWithIndex.foreach((c, j) => b.objectiveCoefficient(j, c))
    Seq(0.0, 7800000.0, 0.0, 0.0, 0.0).zipWithIndex.foreach((l, j) => b.bounds(j, l, inf))
    b.equalityConstraint(Seq(0 -> 0.13, 2 -> -1.0, 3 -> -1.5), 0.0)
    b.equalityConstraint(Seq(2 -> 0.074, 3 -> -1.7, 4 -> -0.024), -0.0528)
    b.equalityConstraint(Seq(0 -> -1.0, 2 -> 0.53, 3 -> 0.5), 0.0)
    Instance("gainless-unboundedness", b.build()._1, Some(1.7424), None, SolveStatus.Optimal)

  /** As [[gainlessUnboundedness]], and called unbounded only on float32 kernels, whose rounded
    * products hide what the direction falls short by.
    */
  val gainlessInFloat32: Instance =
    val b = LpProblem.builder(4)
    Seq(1200000.0, -182.9, 2400000.0, 708.0).zipWithIndex.foreach((c, j) => b.objectiveCoefficient(j, c))
    (0 until 4).foreach(j => b.bounds(j, 0.0, inf))
    b.equalityConstraint(Seq(1 -> 0.31, 3 -> -1.2), 0.0)
    Instance("gainless-in-float32", b.build()._1, Some(0.0), None, SolveStatus.Optimal)

  /** oluies/prima#98, noaidi's `signed` network: its dual converges so much faster than its primal
    * that the Halpern method's weight followed it down to rounding, and the solve stalled.
    */
  val dualConvergesFirst: Instance =
    val matrix = SparseMatrix.fromTriplets(
      12,
      30,
      Seq(
        (0, 0, 1.0), (0, 1, 1.0), (0, 3, -1.0), (1, 2, 1.0), (1, 3, 1.0), (1, 4, -1.0),
        (1, 5, 1.0), (1, 9, -1.0), (2, 10, 1.0), (2, 11, 1.0), (2, 13, -1.0), (3, 12, 1.0),
        (3, 13, 1.0), (3, 14, -1.0), (3, 15, 1.0), (3, 19, -1.0), (4, 20, 1.0), (4, 21, 1.0),
        (4, 23, -1.0), (5, 22, 1.0), (5, 23, 1.0), (5, 24, -1.0), (5, 25, 1.0), (5, 29, -1.0),
        (6, 4, 1.1111111111111112), (6, 5, -0.9), (6, 6, 1.0), (6, 7, 1.0), (7, 6, -1.0), (7, 14, 1.1111111111111112),
        (7, 15, -0.9), (7, 16, 1.0), (7, 17, 1.0), (8, 16, -1.0), (8, 24, 1.1111111111111112), (8, 25, -0.9),
        (8, 26, 1.0), (8, 27, 1.0), (9, 8, 1.0), (9, 9, 1.0), (10, 8, -1.0), (10, 18, 1.0),
        (10, 19, 1.0), (11, 18, -1.0), (11, 28, 1.0), (11, 29, 1.0),
      ),
    )
    val problem = LpProblem(
      objective = IArray(10.0, -20.0, 30.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.5, 10.0, -20.0, 40.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.5, 10.0, -20.0, 35.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.5),
      constraintMatrix = matrix,
      rhs = IArray(50.0, 95.0, 60.0, 110.0, 40.0, 85.0, 20.0, 0.0, 0.0, 5.0, 0.0, 0.0),
      numEqualities = 12,
      variableLower = IArray(0.0, 0.0, 0.0, -60.0, 0.0, 0.0, 0.0, 0.0, 0.0, ninf, 0.0, 0.0, 0.0, -60.0, 0.0, 0.0, 0.0, 0.0, 0.0, ninf, 0.0, 0.0, 0.0, -60.0, 0.0, 0.0, 0.0, 0.0, 0.0, ninf),
      variableUpper = IArray(300.0, 30.0, 300.0, 60.0, 20.0, 20.0, 40.0, 0.0, 15.0, inf, 300.0, 30.0, 300.0, 60.0, 20.0, 20.0, 40.0, 0.0, 15.0, inf, 300.0, 30.0, 300.0, 60.0, 20.0, 20.0, 40.0, 0.0, 15.0, inf),
    )
    Instance("dual-converges-first", problem, Some(2971.6), None, SolveStatus.Optimal)

  /** oluies/prima#27 again: noaidi's `store-bank` network at a hundredfold load (86 rows,
    * 49 columns, 24 equalities), infeasible as HiGHS also finds. Unlike
    * [[presolveHidesInfeasibility]] its presolved form is slower, not stuck: the average
    * certifies it in 97,856 iterations against the original's 41,920, which is what
    * `PresolveResult.solve`'s fallback to the original is for. Exported from the model exactly.
    */
  val presolveSlowsInfeasibility: Instance =
    val matrix = SparseMatrix.fromTriplets(
      86,
      49,
      Seq(
        (0, 1, 1.0), (0, 2, 1.0), (0, 31, 1.0), (0, 32, 1.0), (0, 33, 1.0), (1, 3, 1.0),
        (1, 4, 1.0), (1, 34, 1.0), (1, 35, 1.0), (1, 36, 1.0), (2, 5, 1.0), (2, 6, 1.0),
        (2, 37, 1.0), (2, 38, 1.0), (2, 39, 1.0), (3, 7, 1.0), (3, 8, 1.0), (3, 40, 1.0),
        (3, 41, 1.0), (3, 42, 1.0), (4, 9, 1.0), (4, 10, 1.0), (4, 43, 1.0), (4, 44, 1.0),
        (4, 45, 1.0), (5, 11, 1.0), (5, 12, 1.0), (5, 46, 1.0), (5, 47, 1.0), (5, 48, 1.0),
        (6, 13, -1.0), (6, 31, -2.0), (7, 14, -1.0), (7, 29, 0.9025), (7, 32, -2.0), (8, 15, -1.0),
        (8, 33, -2.0), (9, 13, 0.9603999999999999), (9, 16, -1.0), (9, 34, -2.0), (10, 14, 0.9025), (10, 17, -1.0),
        (10, 35, -2.0), (11, 15, 0.9801), (11, 18, -1.0), (11, 36, -2.0), (12, 16, 0.9603999999999999), (12, 19, -1.0),
        (12, 37, -2.0), (13, 17, 0.9025), (13, 20, -1.0), (13, 38, -2.0), (14, 18, 0.9801), (14, 21, -1.0),
        (14, 39, -2.0), (15, 19, 0.9603999999999999), (15, 22, -1.0), (15, 40, -2.0), (16, 20, 0.9025), (16, 23, -1.0),
        (16, 41, -2.0), (17, 21, 0.9801), (17, 24, -1.0), (17, 42, -2.0), (18, 22, 0.9603999999999999), (18, 25, -1.0),
        (18, 43, -2.0), (19, 23, 0.9025), (19, 26, -1.0), (19, 44, -2.0), (20, 24, 0.9801), (20, 27, -1.0),
        (20, 45, -2.0), (21, 25, 0.9603999999999999), (21, 28, -1.0), (21, 46, -2.0), (22, 26, 0.9025), (22, 29, -1.0),
        (22, 47, -2.0), (23, 27, 0.9801), (23, 30, -1.0), (23, 48, -2.0), (24, 0, 1.0), (25, 0, -1.0),
        (26, 1, 1.0), (27, 2, 1.0), (28, 3, 1.0), (29, 4, 1.0), (30, 5, 1.0), (31, 6, 1.0),
        (32, 7, 1.0), (33, 8, 1.0), (34, 9, 1.0), (35, 10, 1.0), (36, 11, 1.0), (37, 12, 1.0),
        (38, 1, -1.0), (39, 2, -1.0), (40, 3, -1.0), (41, 4, -1.0), (42, 5, -1.0), (43, 6, -1.0),
        (44, 7, -1.0), (45, 8, -1.0), (46, 9, -1.0), (47, 10, -1.0), (48, 11, -1.0), (49, 12, -1.0),
        (50, 13, 1.0), (51, 14, 1.0), (52, 16, 1.0), (53, 17, 1.0), (54, 19, 1.0), (55, 20, 1.0),
        (56, 22, 1.0), (57, 23, 1.0), (58, 25, 1.0), (59, 26, 1.0), (60, 28, 1.0), (61, 29, 1.0),
        (62, 13, -1.0), (63, 14, -1.0), (64, 16, -1.0), (65, 17, -1.0), (66, 19, -1.0), (67, 20, -1.0),
        (68, 22, -1.0), (69, 23, -1.0), (70, 25, -1.0), (71, 26, -1.0), (72, 28, -1.0), (73, 29, -1.0),
        (74, 15, 1.0), (75, 18, 1.0), (76, 21, 1.0), (77, 24, 1.0), (78, 27, 1.0), (79, 30, 1.0),
        (80, 0, 1.0), (80, 15, -1.0), (81, 0, 1.0), (81, 18, -1.0), (82, 0, 1.0), (82, 21, -1.0),
        (83, 0, 1.0), (83, 24, -1.0), (84, 0, 1.0), (84, 27, -1.0), (85, 0, 1.0), (85, 30, -1.0),
      ),
    )
    val problem = LpProblem(
      objective = IArray(
        12.0, 30.0, 750.0, 36.0, 750.0, 63.0, 750.0, 54.0, 750.0, 42.0,
        750.0, 69.0, 750.0, 0.0, 0.8999999999999999, 0.0, 0.0, 0.8999999999999999, 0.0, 0.0,
        0.8999999999999999, 0.0, 0.0, 0.8999999999999999, 0.0, 0.0, 0.8999999999999999, 0.0, 0.0, 0.8999999999999999,
        0.0, 3.0, 12.0, 6.0, 3.0, 12.0, 6.0, 3.0, 12.0, 6.0,
        3.0, 12.0, 6.0, 3.0, 12.0, 6.0, 3.0, 12.0, 6.0,
      ),
      constraintMatrix = matrix,
      rhs = IArray(
        30000.0, 4000.0, 5000.0, 29000.0, 6000.0, 7000.0, -90.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, -60.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -120.0, -400.0,
        -120.0, -400.0, -120.0, -400.0, -120.0, -400.0, -120.0, -400.0, -120.0, -400.0,
        20.0, 0.0, 20.0, 0.0, 20.0, 0.0, 20.0, 0.0, 20.0, 0.0,
        20.0, 0.0, -100.0, -150.0, -100.0, -150.0, -100.0, -150.0, -100.0, -150.0,
        -100.0, -150.0, -100.0, -150.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        -0.0, -0.0, -0.0, -0.0, -0.0, -0.0,
      ),
      numEqualities = 24,
      variableLower = IArray(
        ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf,
        ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf,
        ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf,
        ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf,
        ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf, ninf,
      ),
      variableUpper = IArray(
        inf, inf, inf, inf, inf, inf, inf, inf, inf, inf,
        inf, inf, inf, inf, inf, inf, inf, inf, inf, inf,
        inf, inf, inf, inf, inf, inf, inf, inf, inf, inf,
        inf, inf, inf, inf, inf, inf, inf, inf, inf, inf,
        inf, inf, inf, inf, inf, inf, inf, inf, inf,
      ),
    )
    Instance("presolve-slows-infeasibility", problem, None, None, SolveStatus.PrimalInfeasible)

  /** A random sparse LP that is feasible and bounded by construction.
    *
    * Every variable gets a finite box, which bounds the objective; the
    * right-hand sides are taken from a point inside that box, which guarantees a
    * feasible point exists. Without both, a random instance is overwhelmingly
    * likely to be infeasible and would test nothing.
    */
  def randomFeasible(
      seed: Long,
      numVariables: Int,
      numEqualities: Int,
      numInequalities: Int,
      density: Double = 0.3,
  ): LpProblem =
    val rng     = new Random(seed)
    val builder = LpProblem.builder(numVariables)

    val witness = new Array[Double](numVariables)
    for i <- 0 until numVariables do
      val lo = -10.0 + rng.nextDouble() * 5.0
      val hi = lo + 1.0 + rng.nextDouble() * 20.0
      builder.bounds(i, lo, hi)
      witness(i) = lo + rng.nextDouble() * (hi - lo)
      builder.objectiveCoefficient(i, rng.nextGaussian() * 5.0)

    def randomRow(): Seq[(Int, Double)] =
      val row = mutable.ArrayBuffer.empty[(Int, Double)]
      for j <- 0 until numVariables do
        if rng.nextDouble() < density then row += ((j, rng.nextGaussian() * 2.0))
      // A row with no entries constrains nothing and would be dropped, so force
      // at least one coefficient.
      if row.isEmpty then row += ((rng.nextInt(numVariables), 1.0))
      row.toSeq

    def valueAt(row: Seq[(Int, Double)]): Double = row.map((j, a) => a * witness(j)).sum

    for _ <- 0 until numEqualities do
      val row = randomRow()
      builder.equalityConstraint(row, valueAt(row))

    for _ <- 0 until numInequalities do
      val row = randomRow()
      // Slack below the witness point keeps it feasible while leaving the row
      // able to bind elsewhere.
      builder.greaterThan(row, valueAt(row) - rng.nextDouble() * 5.0)

    builder.build()._1

  /** A problem with a solution, whose variables have no upper bound and whose solution, multipliers
    * and, if `shifted`, lower bounds are of sizes up to `10^spread`. Without the bounds above, a
    * direction has to earn a certificate; with the sizes, a small change of one entry is lost in
    * the rounding of a product.
    */
  def solvable(seed: Int, spread: Double, shifted: Boolean): LpProblem =
    val rng        = new Random(seed)
    val n          = 3 + rng.nextInt(8)
    val m          = 2 + rng.nextInt(5)
    val equalities = rng.nextInt(m + 1)
    def size()     = math.pow(10.0, rng.nextDouble() * spread)
    val x          = Array.fill(n)(if rng.nextBoolean() then size() else 0.0)
    val y = Array.tabulate(m)(i =>
      if i < equalities then rng.nextGaussian() * size() else if rng.nextBoolean() then size() else 0.0,
    )
    val low = if shifted then x.clone() else new Array[Double](n)
    if shifted then (0 until n).foreach(j => if rng.nextBoolean() then x(j) += size())
    val rows = Array.fill(m)((0 until n).filter(_ => rng.nextDouble() < 0.5).map(_ -> rng.nextGaussian()))
    // Costs and right-hand sides that make `x` and `y` optimal.
    val b = LpProblem.builder(n)
    (0 until n).foreach { j =>
      val priced = (0 until m).map(i => y(i) * rows(i).collect { case (`j`, a) => a }.sum).sum
      b.bounds(j, low(j), inf)
      b.objectiveCoefficient(j, priced + (if x(j) > low(j) then 0.0 else size()))
    }
    (0 until m).filter(rows(_).nonEmpty).foreach { i =>
      val value = rows(i).map((j, a) => a * x(j)).sum
      if i < equalities then b.equalityConstraint(rows(i), value)
      else b.greaterThan(rows(i), value - (if y(i) > 0.0 then 0.0 else size()))
    }
    b.build()._1

end LpFixtures
