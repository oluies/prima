package org.noaidi.prima

import java.nio.file.{Files, Path, Paths}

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
  * {{{ sbt "primaCore/Test/runMain org.noaidi.prima.FixtureExport fixtures/lp" }}}
  */
object FixtureExport:

  private val params = PdhgParams(epsAbs = 1e-9, epsRel = 1e-9, maxIterations = 200_000)

  private def num(d: Double): String = if d.isFinite then d.toString else "null"
  private def nums(a: Iterable[Double]): String = a.map(num).mkString("[", ",", "]")
  private def ints(a: Iterable[Int]): String = a.mkString("[", ",", "]")
  private def str(s: String): String = "\"" + s.replace("\\", "\\\\").replace("\"", "\\\"") + "\""

  def json(name: String, p: LpProblem, expected: Option[LpFixtures.Instance]): String =
    val m  = p.constraintMatrix
    val sb = StringBuilder()
    sb ++= "{\n"
    sb ++= s"  \"name\": ${str(name)},\n"
    sb ++= s"  \"rows\": ${p.numConstraints},\n"
    sb ++= s"  \"cols\": ${p.numVariables},\n"
    sb ++= s"  \"num_equalities\": ${p.numEqualities},\n"
    sb ++= s"  \"objective\": ${nums(p.objectiveRaw)},\n"
    sb ++= s"  \"objective_offset\": ${num(p.objectiveOffset)},\n"
    sb ++= s"  \"rhs\": ${nums(p.rhsRaw)},\n"
    sb ++= s"  \"lower\": ${nums(p.lowerRaw)},\n"
    sb ++= s"  \"upper\": ${nums(p.upperRaw)},\n"
    sb ++= s"  \"row_ptr\": ${ints(m.rowPtrRaw)},\n"
    sb ++= s"  \"col_indices\": ${ints(m.colIndicesRaw.take(m.nnz))},\n"
    sb ++= s"  \"values\": ${nums(m.valuesRaw.take(m.nnz))},\n"
    expected.foreach { e =>
      sb ++= "  \"expected\": {"
      sb ++= s"\"status\": ${str(e.expectedStatus.toString)}"
      e.expectedObjective.foreach(o => sb ++= s", \"objective\": ${num(o)}")
      e.expectedPrimal.foreach(x => sb ++= s", \"primal\": ${nums(x)}")
      sb ++= "},\n"
    }
    val s = Pdhg.solve(p, params)
    sb ++= "  \"scala\": {"
    sb ++= s"\"status\": ${str(s.status.toString)}"
    // The path as well as the destination: another implementation of the same algorithm on the
    // same arithmetic should take the same number of iterations and restarts.
    sb ++= s", \"iterations\": ${s.iterations}, \"restarts\": ${s.restarts}"
    if s.status == SolveStatus.Optimal then
      sb ++= s", \"objective\": ${num(s.objectiveValue)}"
      sb ++= s", \"primal\": ${nums(s.primal)}"
      sb ++= s", \"dual\": ${nums(s.dual)}"
      // Recomputed from the reported pair, so it is exactly what another implementation's
      // `Kkt::evaluate` on the same vectors has to reproduce.
      val k = Kkt.evaluate(p, Unsafe.raw(s.primal), Unsafe.raw(s.dual))
      sb ++= s", \"kkt\": {\"primal_residual_norm\": ${num(k.primalResidualNorm)}, " +
        s"\"dual_residual_norm\": ${num(k.dualResidualNorm)}, " +
        s"\"primal_objective\": ${num(k.primalObjective)}, \"dual_objective\": ${num(k.dualObjective)}}"
    sb ++= "}\n}\n"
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
