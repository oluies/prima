package io.github.oluies.prima
package ortools

import com.google.ortools.linearsolver.MPSolver

class HighsSolverSuite extends munit.FunSuite:

  private val highs = OrToolsSolver.highs()

  private def assertObjective(actual: Double, expected: Double, clue: String): Unit =
    assertEqualsDouble(actual, expected, 1e-6 * math.max(1.0, math.abs(expected)), clue)

  test("every conclusive fixture reaches its status, and its objective if it has one") {
    LpFixtures.conclusive.foreach { instance =>
      val solution = highs.solve(instance.problem)
      assertEquals(solution.status, instance.expectedStatus, instance.name)
      instance.expectedObjective.foreach { expected =>
        assertObjective(solution.objectiveValue, expected, instance.name)
        assert(solution.kkt.primalResidualNorm < 1e-6, s"${instance.name}: ${solution.kkt}")
      }
    }
  }

  test("random problems agree with GLOP") {
    (1 to 20).foreach { seed =>
      val problem = LpFixtures.randomFeasible(seed, numVariables = 30, numEqualities = 5, numInequalities = 15)
      val theirs  = highs.solve(problem)
      assertEquals(theirs.status, SolveStatus.Optimal, s"seed $seed")
      assertObjective(theirs.objectiveValue, OrToolsSolver().solve(problem).objectiveValue, s"seed $seed")
    }
  }

  test("the duals are NaN and not the numbers OR-Tools gives, by every name it has for HiGHS") {
    val problem = LpFixtures.economicDispatch.problem
    Seq("HIGHS", "HIGHS_LP", "HIGHS_LINEAR_PROGRAMMING").foreach { backend =>
      val solution = OrToolsSolver(OrToolsSolver.Options(backend = backend)).solve(problem)
      assertEquals(solution.status, SolveStatus.Optimal, backend)
      assert(solution.dual.forall(_.isNaN), backend)
      assert(solution.reducedCosts.forall(_.isNaN), backend)
      assert(solution.dualObjectiveValue.isNaN, backend)
    }
  }

  test("OR-Tools still returns the row's activity as its dual") {
    // `min x` with `x >= 3`: the row's dual is 1 and its activity 3. When this fails OR-Tools has
    // been fixed. Then report the duals, after checking the reduced costs, and delete this.
    OrToolsSolver.load()
    val solver = MPSolver.createSolver("HIGHS_LP")
    try
      val x = solver.makeNumVar(0.0, 10.0, "x")
      val r = solver.makeConstraint(3.0, MPSolver.infinity(), "r")
      r.setCoefficient(x, 1.0)
      solver.objective().setCoefficient(x, 1.0)
      solver.objective().setMinimization()
      assertEquals(solver.solve(), MPSolver.ResultStatus.OPTIMAL)
      assertEqualsDouble(r.dualValue(), 3.0, 1e-9, "OR-Tools' HiGHS duals have changed; see the comment here")
    finally solver.delete()
  }

  test("a problem HiGHS would change gets no answer, not the answer to another problem") {
    def problem(coefficient: Double, lower: Double, rhs: Double) =
      val b = LpProblem.builder(1)
      b.objectiveCoefficient(0, 1.0)
      b.bounds(0, lower, Double.PositiveInfinity)
      b.greaterThan(Seq(0 -> coefficient), rhs)
      b.build()._1
    // As it stands each has an optimum. HiGHS alone calls the first infeasible and the next two
    // unbounded, and refuses the fourth.
    Seq(problem(1e-10, 0.0, 1.0), problem(1.0, -1e20, -1e21), problem(1.0, Double.NegativeInfinity, -1e20),
      problem(1e16, 0.0, 1e16)).foreach { p =>
      val solution = highs.solve(p)
      assertEquals(solution.status, SolveStatus.NumericalError)
      assert(solution.primal.forall(_.isNaN))
    }
    // Just inside.
    assertObjective(highs.solve(problem(1e-8, 0.0, 1.0)).objectiveValue, 1e8, "coefficient 1e-8")
  }

  test("a time limit is reported as one, with no numbers") {
    val problem  = LpFixtures.randomFeasible(1, numVariables = 600, numEqualities = 100, numInequalities = 300)
    val solution = OrToolsSolver.highs(timeLimitMillis = Some(1)).solve(problem)
    assertEquals(solution.status, SolveStatus.TimeLimit)
    assert(solution.primal.forall(_.isNaN))
    assert(solution.objectiveValue.isNaN)
  }

  test("parameters are refused, since OR-Tools would drop them") {
    val solver = OrToolsSolver(OrToolsSolver.Options(backend = "HIGHS_LP", parameters = Some("presolve: off")))
    intercept[IllegalArgumentException](solver.solve(LpFixtures.tinyLowerBound.problem))
  }

end HighsSolverSuite
