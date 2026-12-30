package io.github.oluies.prima

import java.nio.file.{Files, Path, Paths}

import io.github.oluies.prima.kernels.Float32Kernels

/** Writes the LP fixtures as JSON, for implementations in other languages to test against.
  *
  * Each file holds one problem in Prima's canonical form -- minimise `c'x + offset` subject to
  * the first `numEqualities` rows of `Ax` equal to `b`, the rest at least `b`, and `x` in its
  * box -- with the matrix in CSR. Beside it: the answer derived by hand where the fixture has
  * one, and the answer Scala Prima reaches, primal, dual and KKT error, so another
  * implementation can be checked against both what is true and what this one computes.
  *
  * JSON has no infinity, so an infinite bound is written as `null`: `null` in `lower` means
  * minus infinity, in `upper` plus infinity. Every other number is Java's `Double.toString`,
  * which round-trips exactly.
  *
  * {{{ sbt "primaCore/Test/runMain io.github.oluies.prima.FixtureExport fixtures/lp" }}}
  */
object FixtureExport:

  private val params = PdhgParams(epsAbs = 1e-9, epsRel = 1e-9, maxIterations = 200_000)

  /** The iteration ceiling `presolve.solved` is exported at: under what `presolve-slows-
    * infeasibility`'s reduced form needs and over what its original does, so the fallback runs.
    */
  private val FallbackCeiling = 50_000

  /** The device pass on its own: PDHG on `Float32Kernels` at the tolerance and iteration
    * ceiling `MixedPrecision` gives it by default.
    */
  private val float32Params = PdhgParams(epsAbs = 1e-5, epsRel = 1e-5, maxIterations = 20_000)

  private[prima] def num(d: Double): String = if d.isFinite then d.toString else "null"
  private[prima] def nums(a: Iterable[Double]): String = a.map(num).mkString("[", ",", "]")
  private[prima] def ints(a: Iterable[Int]): String = a.mkString("[", ",", "]")
  private[prima] def str(s: String): String = "\"" + s.replace("\\", "\\\\").replace("\"", "\\\"") + "\""

  /** A problem's fields as JSON members, each line indented by `pad`. */
  private[prima] def problemFields(p: LpProblem, pad: String): String =
    val m = p.constraintMatrix
    Seq(
      s"\"rows\": ${p.numConstraints}",
      s"\"cols\": ${p.numVariables}",
      s"\"num_equalities\": ${p.numEqualities}",
      s"\"objective\": ${nums(p.objectiveRaw)}",
      s"\"objective_offset\": ${num(p.objectiveOffset)}",
      s"\"rhs\": ${nums(p.rhsRaw)}",
      s"\"lower\": ${nums(p.lowerRaw)}",
      s"\"upper\": ${nums(p.upperRaw)}",
      s"\"row_ptr\": ${ints(m.rowPtrRaw)}",
      s"\"col_indices\": ${ints(m.colIndicesRaw.take(m.nnz))}",
      s"\"values\": ${nums(m.valuesRaw.take(m.nnz))}",
    ).map(pad + _).mkString(",\n")

  /** A solution as a JSON object: the outcome, the path, and for an optimum the vectors and the
    * KKT error recomputed from them against `p`.
    */
  private def solutionJson(p: LpProblem, s: LpSolution, certificate: Boolean = false): String =
    val sb = StringBuilder()
    sb ++= "{"
    sb ++= s"\"status\": ${str(s.status.toString)}"
    // The path as well as the destination: another implementation of the same algorithm on the
    // same arithmetic should take the same number of iterations and restarts.
    sb ++= s", \"iterations\": ${s.iterations}, \"restarts\": ${s.restarts}"
    if s.status == SolveStatus.Optimal then
      sb ++= s", \"objective\": ${num(s.objectiveValue)}"
      sb ++= s", \"primal\": ${nums(s.primal)}"
      sb ++= s", \"dual\": ${nums(s.dual)}"
      sb ++= s", \"reduced_costs\": ${nums(s.reducedCosts)}"
      // Recomputed from the reported pair, so it is exactly what another implementation's
      // `Kkt::evaluate` on the same vectors has to reproduce.
      val k = Kkt.evaluate(p, Unsafe.raw(s.primal), Unsafe.raw(s.dual))
      sb ++= s", \"kkt\": {\"primal_residual_norm\": ${num(k.primalResidualNorm)}, " +
        s"\"dual_residual_norm\": ${num(k.dualResidualNorm)}, " +
        s"\"primal_objective\": ${num(k.primalObjective)}, \"dual_objective\": ${num(k.dualObjective)}}"
    // The vector a certificate status was declared on: the dual for primal infeasibility, the
    // primal for unboundedness. Written so the claim can be re-checked outside the solver, as
    // `lean/FixtureCheck.lean` does in exact arithmetic. Only for a solve of `p` itself: a
    // restored status was settled on the reduced problem, or by presolve's
    // `unboundedIfFeasible`, so the restored vectors are not a certificate for `p` and are not
    // offered as one.
    if certificate then
      s.status match
        case SolveStatus.PrimalInfeasible => sb ++= s", \"certificate\": ${nums(s.dual)}"
        case SolveStatus.DualInfeasible   => sb ++= s", \"certificate\": ${nums(s.primal)}"
        case _                            => ()
    sb ++= "}"
    sb.result()

  /** What presolve made of `p`, and the solve of the reduced problem mapped back.
    *
    * The reduced problem is written whole, so another implementation's presolve can be compared
    * field by field, and the restored answer with its path, so its postsolve can be too.
    */
  private def presolveJson(p: LpProblem): String =
    val r  = Presolve(p)
    val st = r.stats
    val sb = StringBuilder()
    sb ++= "{\n"
    sb ++= s"    \"stats\": {\"fixed_columns\": ${st.fixedColumns}, \"empty_columns\": ${st.emptyColumns}, " +
      s"\"empty_rows\": ${st.emptyRows}, \"singleton_rows\": ${st.singletonRows}},\n"
    sb ++= s"    \"proven_infeasible\": ${r.provenInfeasible},\n"
    sb ++= s"    \"unbounded_if_feasible\": ${r.unboundedIfFeasible}"
    if r.provenStatus.isEmpty then
      sb ++= ",\n    \"reduced\": {\n" + problemFields(r.reduced, "      ") + "\n    },\n"
      sb ++= s"    \"restored\": ${solutionJson(p, r.restore(Pdhg.solve(r.reduced, params)))},\n"
      // `PresolveResult.solve`, which falls back to the original when the reduced solve hits its
      // limit (#27). At a ceiling below `params`', so the fallback is taken where it matters.
      sb ++= s"    \"fallback_max_iterations\": $FallbackCeiling,\n"
      sb ++= s"    \"solved\": ${solutionJson(p, r.solve(params.copy(maxIterations = FallbackCeiling)))}"
    sb ++= "\n  }"
    sb.result()

  def json(name: String, p: LpProblem, expected: Option[LpFixtures.Instance]): String =
    val sb = StringBuilder()
    sb ++= "{\n"
    sb ++= s"  \"name\": ${str(name)},\n"
    sb ++= problemFields(p, "  ") + ",\n"
    expected.foreach { e =>
      sb ++= "  \"expected\": {"
      sb ++= s"\"status\": ${str(e.expectedStatus.toString)}"
      e.expectedObjective.foreach(o => sb ++= s", \"objective\": ${num(o)}")
      e.expectedPrimal.foreach(x => sb ++= s", \"primal\": ${nums(x)}")
      sb ++= "},\n"
    }
    sb ++= s"  \"scala\": ${solutionJson(p, Pdhg.solve(p, params), certificate = true)},\n"
    sb ++= s"  \"presolve\": ${presolveJson(p)},\n"
    // The same problem on a float32 backend, and through mixed precision: both paths, so
    // another implementation's single-precision kernels and its two-pass driver are each
    // checked, the second warm-started from the first.
    val float32 = Pdhg.solveWith(p, float32Params, Float32Kernels())
    sb ++= s"  \"float32\": ${solutionJson(p, float32, certificate = true)},\n"
    // The other method, on both precisions.
    val halpern = Pdhg.solve(p, params.copy(method = PdhgMethod.Halpern))
    sb ++= s"  \"halpern\": ${solutionJson(p, halpern, certificate = true)},\n"
    val halpern32 = Pdhg.solveWith(p, float32Params.copy(method = PdhgMethod.Halpern), Float32Kernels())
    sb ++= s"  \"halpern_float32\": ${solutionJson(p, halpern32, certificate = true)},\n"
    val mixed = MixedPrecision.solve(p, params, Float32Kernels())
    sb ++= s"  \"mixed\": {\"reduced_iterations\": ${mixed.reducedIterations}, " +
      s"\"reduced_restarts\": ${mixed.reducedRestarts}, " +
      s"\"refinement_iterations\": ${mixed.refinementIterations}, \"refined\": ${mixed.refined}, " +
      s"\"solution\": ${solutionJson(p, mixed.solution, certificate = true)}}\n"
    sb ++= "}\n"
    sb.result()

  def main(args: Array[String]): Unit =
    val out = Paths.get(args.headOption.getOrElse("fixtures/lp"))
    Files.createDirectories(out)
    def write(name: String, text: String): Unit =
      Files.writeString(out.resolve(s"$name.json"), text)
      println(s"wrote $name")
    LpFixtures.conclusive.foreach(i => write(i.name, json(i.name, i.problem, Some(i))))
    // The same seeds and shapes PresolveSuite sweeps.
    (1L to 8L).foreach { seed =>
      val name = s"random-feasible-$seed"
      write(name, json(name, LpFixtures.randomFeasible(seed, 40, 8, 14, 0.25), None))
    }
    // PresolveSuite's regression for the dual-restore bug: x pinned at 1.5 by two singleton rows
    // beside a coupling row, so the column is fixed by a later pass than the rows that fix it.
    for
      cost       <- Seq(3.0, -3.0)
      upperFirst <- Seq(false, true)
      free       <- Seq(false, true)
    do
      val name = s"pinned-by-rows-cost${if cost > 0 then "pos" else "neg"}-" +
        s"${if upperFirst then "upper" else "lower"}-first-${if free then "free" else "bounded"}"
      write(name, json(name, pinnedByRows(cost, upperFirst, if free then Double.NegativeInfinity else 0.0), None))
    // PresolveSuite's regression for a singleton row the column's own bound dominates:
    // restore must leave `x >= -5e-8` unpriced beside `x >= 0`.
    write("dominated-singleton-row", json("dominated-singleton-row", dominatedSingletonRow, None))
    // #27: an infeasible model whose presolved form the current dual iterate never certifies,
    // so the presolve path's status holds the average-iterate certificate test in place.
    val hidden = LpFixtures.presolveHidesInfeasibility
    write(hidden.name, json(hidden.name, hidden.problem, Some(hidden)))
    val slow = LpFixtures.presolveSlowsInfeasibility
    write(slow.name, json(slow.name, slow.problem, Some(slow)))
    // #86 and #90: solvable, and called infeasible and unbounded by directions that gain nothing.
    Seq(LpFixtures.gainlessInfeasibility, LpFixtures.gainlessUnboundedness, LpFixtures.gainlessInFloat32)
      .foreach(i => write(i.name, json(i.name, i.problem, Some(i))))
    // #98: the Halpern method stalled on it.
    val first = LpFixtures.dualConvergesFirst
    write(first.name, json(first.name, first.problem, Some(first)))

  /** min 1e9*x over x in [0, inf) and the singleton row x >= -5e-8, which x's bound beats. */
  private def dominatedSingletonRow: LpProblem =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1e9)
    b.bounds(0, 0.0, Double.PositiveInfinity)
    b.greaterThan(Seq(0 -> 1.0), -5e-8)
    b.build()._1

  /** min cost*x + y over x + y >= 2 and two singleton rows pinning x at 1.5. */
  private def pinnedByRows(cost: Double, upperFirst: Boolean, xLower: Double): LpProblem =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, cost)
    b.objectiveCoefficient(1, 1.0)
    b.bounds(0, xLower, Double.PositiveInfinity)
    b.bounds(1, 0.0, Double.PositiveInfinity)
    b.greaterThan(Seq(0 -> 1.0, 1 -> 1.0), 2.0)
    if upperFirst then
      b.lessThan(Seq(0 -> 1.0), 1.5)
      b.greaterThan(Seq(0 -> 1.0), 1.5)
    else
      b.greaterThan(Seq(0 -> 1.0), 1.5)
      b.lessThan(Seq(0 -> 1.0), 1.5)
    b.build()._1
