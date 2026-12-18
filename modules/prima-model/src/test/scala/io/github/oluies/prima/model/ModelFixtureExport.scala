package io.github.oluies.prima
package model

import java.nio.file.{Files, Paths}

import io.github.oluies.prima.FixtureExport.{nums, problemFields, str}

/** Writes the modelling-layer fixtures: models built in code, which another implementation
  * builds again in its own code, and what this one compiled them to and made of the answer.
  *
  * A model cannot be serialised -- it is a program -- so each one here is written a second
  * time beside the Rust conformance test, in the same order. What is compared is what
  * matters: the compiled `LpProblem`, field by field, and the solution read back through
  * the model -- objective, primal, duals in the caller's own rows, reduced costs -- with any
  * sign flip a maximisation needs.
  *
  * {{{ sbt "primaModel/Test/runMain io.github.oluies.prima.model.ModelFixtureExport fixtures/model" }}}
  */
object ModelFixtureExport:

  private val params = PdhgParams(epsAbs = 1e-9, epsRel = 1e-9, maxIterations = 200_000)

  /** Dispatch 120 from coal (30, up to 100) and gas (60, up to 50): the price is gas's. */
  def dispatch: Model =
    val m    = Model("dispatch")
    val coal = m.variable("coal", 0.0, 100.0)
    val gas  = m.variable("gas", 0.0, 50.0)
    m.subjectTo("load", coal + gas === 120.0)
    m.minimise(coal * 30.0 + gas * 60.0)
    m

  /** The classic product mix, maximised: three `<=` rows and a negated objective. */
  def productMix: Model =
    val m = Model("product-mix")
    val x = m.variable("doors")
    val y = m.variable("windows")
    m.subjectTo("plant 1", x <= 4.0)
    m.subjectTo("plant 2", y * 2.0 <= 12.0)
    m.subjectTo("plant 3", x * 3.0 + y * 2.0 <= 18.0)
    m.maximise(x * 3.0 + y * 5.0)
    m

  /** Ranges, constants on both sides, expression against expression, duplicates that
    * cancel, division, negation, a sum and a free variable.
    */
  def rangesAndConstants: Model =
    val m = Model("ranges-and-constants")
    val a = m.variable("a", 0.0, 10.0)
    val b = m.variable("b", -5.0, 5.0)
    val c = m.free("c")
    val d = m.variable("d", 1.0, 8.0)
    m.subjectTo("range", (a + b * 2.0 - 1.0).between(0.0, 6.0))
    m.subjectTo("balance", a + c + 2.0 === b - c + d / 2.0)
    m.subjectTo("sum", Linear.sum(Seq(a, b, d)) >= 3.0)
    m.subjectTo("cancelled", (a * 2.0 + d - a * 2.0 + c) <= 4.0)
    m.subjectTo("negated", -(a - d) >= -6.0)
    m.minimise(a + b * 3.0 + d * 0.5 + c * 0.25 + 7.0)
    m

  /** Rows whose constant is zero, so the sign of a zero right-hand side is compared too. */
  def zeroBounds: Model =
    val m = Model("zero-bounds")
    val x = m.variable("x", 0.0, 3.0)
    val y = m.variable("y", 0.0, 3.0)
    val z = m.variable("z", 0.0, 3.0)
    m.subjectTo("x below y", x <= y)
    m.subjectTo("y below z", y - z <= 0.0)
    m.subjectTo("z at least x", z >= x)
    m.subjectTo("total", x + y + z === 6.0)
    m.maximise(x * 2.0 + y + z * 0.5)
    m

  val all: Seq[Model] = Seq(dispatch, productMix, rangesAndConstants, zeroBounds)

  def json(m: Model): String =
    val compiled = m.compile()
    val s        = compiled.interpret(Pdhg.Solver(params))
    val u        = s.underlying
    // Read back through the model's own accessors, so the export carries any sign flip a
    // maximisation needs. The handles are rebuilt by index: this file is in the package.
    val column   = (j: Int) => new Variable(j, "", 0.0, 0.0, m)
    val primal   = (0 until m.numVariables).map(j => s.value(column(j)))
    val duals    = (0 until m.numConstraints).map(i => s.dual(new ConstraintRef(i, "", m)))
    val reduced  = (0 until m.numVariables).map(j => s.reducedCost(column(j)))
    s"""{
       |  "name": ${str(m.name)},
       |${problemFields(compiled.problem, "  ")},
       |  "scala": {"status": ${str(s.status.toString)}, "iterations": ${u.iterations}, "restarts": ${u.restarts}, "objective": ${s.objectiveValue}, "primal": ${nums(primal)}, "duals": ${nums(duals)}, "reduced_costs": ${nums(reduced)}}
       |}
       |""".stripMargin

  def main(args: Array[String]): Unit =
    val out = Paths.get(args.headOption.getOrElse("fixtures/model"))
    Files.createDirectories(out)
    all.foreach { m =>
      Files.writeString(out.resolve(s"${m.name}.json"), json(m))
      println(s"wrote ${m.name}")
    }
