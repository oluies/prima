package io.github.oluies.prima.examples

import io.github.oluies.prima.SolveStatus

/** Each example's answer, asserted, so the examples cannot quietly stop being true. */
class ExamplesSuite extends munit.FunSuite:

  test("the modelling example dispatches coal first and prices the load at gas") {
    val r = ModelExample.solve()
    assertEqualsDouble(r.coal, 100.0, 1e-6)
    assertEqualsDouble(r.gas, 20.0, 1e-6)
    assertEqualsDouble(r.cost, 4200.0, 1e-6)
    assertEqualsDouble(r.price, 60.0, 1e-6)
  }

  test("the builder example reaches the same answer as the model") {
    val s = BuilderExample.solve()
    assertEquals(s.status, SolveStatus.Optimal)
    assertEqualsDouble(s.objectiveValue, 4200.0, 1e-6)
    assertEqualsDouble(s.primal(0), 100.0, 1e-6)
    assertEqualsDouble(s.primal(1), 20.0, 1e-6)
  }

  test("the MPS example solves through presolve with a dual valid for the original") {
    // min 2 x1 + 3 x2 s.t. x1 + x2 >= 4, x2 >= 1, x1 + x2 <= 6: x2 = 1, x1 = 3, cost 9.
    val s = MpsExample.solve()
    assertEquals(s.status, SolveStatus.Optimal)
    assertEqualsDouble(s.objectiveValue, 9.0, 1e-6)
    assertEqualsDouble(s.primal(0), 3.0, 1e-6)
    assertEqualsDouble(s.primal(1), 1.0, 1e-6)
    assert(s.kkt.dualResidualNorm <= 1e-6, s"${s.kkt}")
    assertEqualsDouble(s.dualObjectiveValue, 9.0, 1e-6)
  }
