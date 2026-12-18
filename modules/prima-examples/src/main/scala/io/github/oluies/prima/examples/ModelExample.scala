package io.github.oluies.prima.examples

import io.github.oluies.prima.model.Model
import io.github.oluies.prima.{Pdhg, PdhgParams}

/** Economic dispatch in the modelling layer: two generators, one load, and the price it sets.
  *
  * Coal is cheap but capped at 100 MW, gas covers the rest, so gas is the marginal unit and the
  * load's dual -- what one more MW of demand would cost -- is gas's 60 per MWh.
  *
  * {{{ sbt "primaExamples/runMain io.github.oluies.prima.examples.ModelExample" }}}
  */
object ModelExample:

  final case class Result(coal: Double, gas: Double, cost: Double, price: Double)

  def solve(): Result =
    val m    = Model("dispatch")
    val coal = m.variable("coal", 0.0, 100.0)
    val gas  = m.variable("gas", 0.0, 50.0)
    val load = m.subjectTo("load", coal + gas === 120.0)
    m.minimise(coal * 30.0 + gas * 60.0)

    val answer = m.solve(Pdhg.Solver(PdhgParams(epsAbs = 1e-9, epsRel = 1e-9)))
    Result(answer(coal), answer(gas), answer.objectiveValue, answer.dual(load))

  def main(args: Array[String]): Unit =
    val r = solve()
    println(f"coal ${r.coal}%.3f MW, gas ${r.gas}%.3f MW, cost ${r.cost}%.2f, price at the load ${r.price}%.2f")
