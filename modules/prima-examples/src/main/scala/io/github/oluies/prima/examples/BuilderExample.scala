package io.github.oluies.prima.examples

import io.github.oluies.prima.{LpProblem, LpSolution, Pdhg, PdhgParams}

/** The same dispatch written against the core directly, with column and row indices.
  *
  * `LpProblem.builder` is what the modelling layer compiles to. Constraints keep the order
  * they were added in for the caller; `build()` also returns the translation to the solver's
  * own row order, which puts equalities first.
  *
  * {{{ sbt "primaExamples/runMain io.github.oluies.prima.examples.BuilderExample" }}}
  */
object BuilderExample:

  def solve(): LpSolution =
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 30.0) // coal
    b.objectiveCoefficient(1, 60.0) // gas
    b.bounds(0, 0.0, 100.0)
    b.bounds(1, 0.0, 50.0)
    b.equalityConstraint(Seq(0 -> 1.0, 1 -> 1.0), 120.0)
    val (problem, _) = b.build()
    Pdhg.solve(problem, PdhgParams(epsAbs = 1e-9, epsRel = 1e-9))

  def main(args: Array[String]): Unit =
    val s = solve()
    println(s"$s")
    println(f"coal ${s.primal(0)}%.3f, gas ${s.primal(1)}%.3f, load dual ${s.dual(0)}%.3f")
