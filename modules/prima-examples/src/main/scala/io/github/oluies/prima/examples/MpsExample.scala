package io.github.oluies.prima.examples

import io.github.oluies.prima.{Kkt, LpSolution, Pdhg, PdhgParams, Presolve}
import io.github.oluies.prima.mps.MpsReader

/** An LP from MPS text, through presolve and back, with the KKT error of the answer.
  *
  * The second row is a singleton -- a bound on `x2` in disguise -- so presolve folds it into
  * `x2`'s bounds and solves a smaller problem. `restore` maps the answer back, duals included,
  * and its KKT error is measured against the ORIGINAL problem, which is the check that matters.
  *
  * {{{ sbt "primaExamples/runMain io.github.oluies.prima.examples.MpsExample" }}}
  */
object MpsExample:

  val text: String =
    """NAME          TINY
      |ROWS
      | N  COST
      | G  DEMAND
      | G  MINX2
      | L  CAP
      |COLUMNS
      |    X1        COST         2.0   DEMAND       1.0
      |    X1        CAP          1.0
      |    X2        COST         3.0   DEMAND       1.0
      |    X2        MINX2        1.0   CAP          1.0
      |RHS
      |    RHS       DEMAND       4.0   MINX2        1.0
      |    RHS       CAP          6.0
      |ENDATA
      |""".stripMargin

  def solve(): LpSolution =
    val problem   = MpsReader.fromString(text, "tiny").problem
    val presolved = Presolve(problem)
    presolved.restore(Pdhg.solve(presolved.reduced, PdhgParams(epsAbs = 1e-9, epsRel = 1e-9)))

  def main(args: Array[String]): Unit =
    val problem = MpsReader.fromString(text, "tiny").problem
    println(s"presolve: ${Presolve(problem).stats}")
    val s = solve()
    println(s"$s")
    println(f"x1 ${s.primal(0)}%.4f, x2 ${s.primal(1)}%.4f, objective ${s.objectiveValue}%.6f")
    println(s"KKT against the original problem: ${s.kkt}")
