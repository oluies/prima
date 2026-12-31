package io.github.oluies.prima

import java.nio.file.{Files, Paths}

import io.github.oluies.prima.FixtureExport.{ints, nums, problemFields, str}

/** Writes the branch-and-bound fixtures as JSON, beside the LP ones.
  *
  * Each file holds a problem in canonical form (the same fields as an LP fixture), the integer
  * columns, the search parameters, and what Scala's [[BranchAndBound]] made of it: the status,
  * the incumbent, its objective, the best bound, and the path -- nodes explored and unproven
  * relaxations. Another implementation of the same search on the same arithmetic should explore
  * the same nodes and reach the same bits.
  *
  * An objective or bound can be infinite here with either sign, which `null` cannot tell apart,
  * so these two are written as numbers when finite and as the strings `"Infinity"`,
  * `"-Infinity"` or `"NaN"` otherwise.
  *
  * {{{ sbt "primaCore/Test/runMain io.github.oluies.prima.MilpFixtureExport fixtures/milp" }}}
  */
object MilpFixtureExport:

  private val base = BnbParams(lp = PdhgParams(epsAbs = 1e-9, epsRel = 1e-9))

  private def signed(d: Double): String = if d.isFinite then d.toString else str(d.toString)

  private def json(name: String, p: LpProblem, integers: Set[Int], params: BnbParams): String =
    val s  = BranchAndBound.solve(p, integers, params)
    val lp = params.lp
    s"""{
       |  "name": ${str(name)},
       |${problemFields(p, "  ")},
       |  "integers": ${ints(integers.toSeq.sorted)},
       |  "params": {"eps_abs": ${lp.epsAbs}, "eps_rel": ${lp.epsRel}, "max_iterations": ${lp.maxIterations}, "integrality_tolerance": ${params.integralityTolerance}, "gap_abs": ${params.gapAbs}, "gap_rel": ${params.gapRel}, "pruning_safety_factor": ${params.pruningSafetyFactor}, "max_nodes": ${params.maxNodes}, "warm_start": ${params.warmStart}},
       |  "scala": {"status": ${str(s.status.toString)}, "objective": ${signed(s.objectiveValue)}, "best_bound": ${signed(s.bestBound)}, "nodes": ${s.nodesExplored}, "unproven": ${s.unprovenNodes}, "primal": ${nums(s.primal)}}
       |}
       |""".stripMargin

  /** maximise 5a + 4b subject to 6a + 4b <= 24, a + 2b <= 6, a and b in [0, 10]. */
  private def knapsackish: LpProblem =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, -5.0)
    b.objectiveCoefficient(1, -4.0)
    b.bounds(0, 0.0, 10.0)
    b.bounds(1, 0.0, 10.0)
    b.lessThan(Seq((0, 6.0), (1, 4.0)), 24.0)
    b.lessThan(Seq((0, 1.0), (1, 2.0)), 6.0)
    b.build()._1

  /** The sixteen-item 0-1 knapsack BranchAndBoundSuite's margin test searches. */
  private def knapsack16: LpProblem =
    val values  = Seq(41.0, 50, 49, 59, 45, 47, 12, 33, 21, 44, 51, 19, 28, 37, 40, 25)
    val weights = Seq(31.0, 27, 12, 34, 22, 19, 8, 16, 11, 24, 29, 9, 14, 20, 23, 13)
    val b       = LpProblem.builder(values.length)
    values.zipWithIndex.foreach((v, i) => b.objectiveCoefficient(i, -v))
    values.indices.foreach(i => b.bounds(i, 0.0, 1.0))
    b.lessThan(weights.zipWithIndex.map((w, i) => (i, w)), 120.0)
    b.build()._1

  /** A binary beside two continuous columns that two rows couple, which presolve cannot solve. */
  private def coupled: LpProblem =
    val b = LpProblem.builder(3)
    (0 until 3).foreach(j => b.objectiveCoefficient(j, 1.0).bounds(j, 0.0, if j == 0 then 1.0 else 10.0))
    b.greaterThan(Seq((0, 1.0), (1, 2.0), (2, 1.0)), 3.0)
    b.greaterThan(Seq((1, 1.0), (2, 2.0)), 3.0)
    b.build()._1

  /** Integer columns with a bound half a unit from where they start, beside two coupled ones. */
  private def fractionalBounds: LpProblem =
    val b = LpProblem.builder(4)
    b.bounds(0, -0.5, 1.0).bounds(1, -1.0, 0.5)
    (2 to 3).foreach(j => b.objectiveCoefficient(j, 1.0).bounds(j, 0.0, 10.0))
    b.greaterThan(Seq((2, 2.0), (3, 1.0)), 3.0)
    b.greaterThan(Seq((2, 1.0), (3, 2.0)), 3.0)
    b.build()._1

  /** 2x = 1 with x integer in [0, 1]: a feasible relaxation and no integer point. */
  private def twoXIsOne: LpProblem =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, 0.0, 1.0)
    b.equalityConstraint(Seq((0, 2.0)), 1.0)
    b.build()._1

  /** Best two of three binaries worth 3, 2 and 4. */
  private def bestTwoOfThree: LpProblem =
    val b = LpProblem.builder(3)
    Seq(-3.0, -2.0, -4.0).zipWithIndex.foreach((c, i) => b.objectiveCoefficient(i, c))
    (0 until 3).foreach(i => b.bounds(i, 0.0, 1.0))
    b.lessThan(Seq((0, 1.0), (1, 1.0), (2, 1.0)), 2.0)
    b.build()._1

  /** A column with a negative cost and nothing to stop it. */
  private def unboundedColumn: LpProblem =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, -1.0)
    b.bounds(0, 0.0, Double.PositiveInfinity)
    b.build()._1

  /** x = 5 with x in [0, 1]: infeasible already as an LP. */
  private def outsideTheBox: LpProblem =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, 0.0, 1.0)
    b.equalityConstraint(Seq((0, 1.0)), 5.0)
    b.build()._1

  /** Negative integers: min x + y with 2x >= -7, 2x + 2y >= -9, x, y in [-10, 10] integer.
    * The relaxation sits at half-integers below zero, where rounding conventions differ.
    */
  private def negativeHalves: LpProblem =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1.0)
    b.objectiveCoefficient(1, 1.0)
    b.bounds(0, -10.0, 10.0)
    b.bounds(1, -10.0, 10.0)
    b.greaterThan(Seq((0, 2.0)), -7.0)
    b.greaterThan(Seq((0, 2.0), (1, 2.0)), -9.0)
    b.build()._1

  def main(args: Array[String]): Unit =
    val out = Paths.get(args.headOption.getOrElse("fixtures/milp"))
    Files.createDirectories(out)
    def write(name: String, p: LpProblem, integers: Set[Int], params: BnbParams = base): Unit =
      Files.writeString(out.resolve(s"$name.json"), json(name, p, integers, params))
      println(s"wrote $name")
    write("knapsack-both-integer", knapsackish, Set(0, 1))
    write("knapsack-first-integer", knapsackish, Set(0))
    write("knapsack-no-integers", knapsackish, Set.empty)
    write("knapsack-cold", knapsackish, Set(0, 1), base.copy(warmStart = false))
    write("knapsack-one-node", knapsackish, Set(0, 1), base.copy(maxNodes = 1))
    write(
      "knapsack-starved",
      knapsackish,
      Set(0, 1),
      base.copy(lp = PdhgParams(epsAbs = 1e-14, epsRel = 1e-14, maxIterations = 2)),
    )
    // Some nodes' first tries are cut short, at twice the root's iterations.
    val (maintenance, statuses) = LpFixtures.maintenance
    write("maintenance", maintenance, statuses)
    write("coupled-starved", coupled, Set(0), base.copy(lp = PdhgParams(epsAbs = 1e-14, epsRel = 1e-14, maxIterations = 2)))
    write("fractional-bounds-starved", fractionalBounds, Set(0, 1), base.copy(lp = PdhgParams(epsAbs = 1e-14, epsRel = 1e-14, maxIterations = 2)))
    write("two-x-is-one", twoXIsOne, Set(0))
    write("best-two-of-three", bestTwoOfThree, Set(0, 1, 2))
    write("unbounded-column", unboundedColumn, Set(0))
    write("outside-the-box", outsideTheBox, Set.empty)
    write("negative-halves", negativeHalves, Set(0, 1))
    val all = (0 until 16).toSet
    write("knapsack16-no-margin", knapsack16, all, base.copy(pruningSafetyFactor = 0.0))
    write("knapsack16", knapsack16, all)
    write("knapsack16-no-pruning", knapsack16, all, base.copy(pruningSafetyFactor = 1e9))
