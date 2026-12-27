package io.github.oluies.prima

/** Presolve, and above all postsolve.
  *
  * A reduction that removes the wrong thing usually produces an infeasible or
  * obviously wrong answer, which is easy to notice. A postsolve that maps back
  * incorrectly produces a well-formed solution to the original problem that is
  * simply not the optimum — and it will pass any test that only checks the
  * reduced problem. So the standard applied throughout is: solving with
  * presolve must give the same objective, primal and dual as solving without.
  */
class PresolveSuite extends munit.FunSuite:

  private val params = PdhgParams(epsAbs = 1e-9, epsRel = 1e-9, maxIterations = 100_000)

  /** Solve twice — reduced then restored, against direct — and require them to
    * agree on everything a caller can observe.
    */
  private def agrees(problem: LpProblem, hint: String): Unit =
    val direct = Pdhg.solve(problem, params)
    val result = Presolve(problem)

    result.provenStatus match
      case Some(proven) =>
        assertEquals(proven, direct.status, s"$hint: presolve proved a different status")
        // A proof means there is nothing to solve, and both entry points must
        // refuse rather than hand back something that looks usable.
        intercept[IllegalStateException](result.reduced)
        intercept[IllegalStateException](result.restore(direct))
      case None =>
        val restored = result.restore(Pdhg.solve(result.reduced, params))
        assertEquals(restored.status, direct.status, s"$hint: status differs")

        if direct.status == SolveStatus.Optimal then
          assertEqualsDouble(
            restored.objectiveValue,
            direct.objectiveValue,
            1e-6 * math.max(1.0, math.abs(direct.objectiveValue)),
            s"$hint: objective differs",
          )
          // The restored point must satisfy the *original* constraints, not the
          // reduced ones — that is what postsolve is for.
          val kx = problem.constraintMatrix.multiply(restored.primal)
          for r <- 0 until problem.numConstraints do
            if r < problem.numEqualities then
              assertEqualsDouble(kx(r), problem.rhs(r), 1e-6, s"$hint: equality row $r")
            else assert(kx(r) >= problem.rhs(r) - 1e-6, s"$hint: inequality row $r violated")
          for i <- 0 until problem.numVariables do
            assert(
              restored.primal(i) >= problem.variableLower(i) - 1e-6 &&
                restored.primal(i) <= problem.variableUpper(i) + 1e-6,
              s"$hint: variable $i outside its original bounds",
            )

          // The dual side, which is where postsolve actually goes wrong. Duals
          // are not unique on degenerate instances so they are not compared
          // elementwise against the direct solve; what is asserted is that the
          // restored dual is a valid dual of the ORIGINAL problem.
          for r <- problem.numEqualities until problem.numConstraints do
            assert(
              restored.dual(r) >= -1e-6,
              s"$hint: row $r has dual ${restored.dual(r)}, outside the cone for a >= row",
            )

          // Reduced costs must still be c - K'y against the original data.
          val ktY = problem.constraintMatrix.transpose.multiply(restored.dual)
          for i <- 0 until problem.numVariables do
            assertEqualsDouble(
              restored.reducedCosts(i),
              problem.objective(i) - ktY(i),
              1e-6,
              s"$hint: reduced cost $i is not c - K'y",
            )

          // Both objectives must describe the restored pair against the original,
          // as `Pdhg` reports them for its own: not one restored and the other
          // carried across from the reduced solve.
          assertEquals(
            restored.dualObjectiveValue,
            restored.kkt.dualObjective,
            s"$hint: dual objective is not the restored pair's",
          )

          // And the pair must actually be optimal for the original, not merely
          // well-formed. This is the assertion that would have caught a slack row
          // being priced.
          val convergence = Kkt.convergence(
            restored.kkt,
            Kkt.norm2(problem.rhsRaw),
            Kkt.norm2(problem.objectiveRaw),
            1e-6,
            1e-6,
          )
          assert(
            convergence.converged,
            s"$hint: restored pair is not optimal for the original: ${restored.kkt}",
          )

  // `conclusive`, not `optimal`: the infeasible and unbounded fixtures are
  // exactly the ones presolve can silently mishandle, by proving nothing or by
  // deleting the column the unboundedness lived on.
  LpFixtures.conclusive.foreach { instance =>
    test(s"presolve preserves the answer on ${instance.name}") {
      agrees(instance.problem, instance.name)
    }
  }

  test("an unbounded objective survives presolve") {
    // min -x with x >= 0 and no upper bound: the row folds into a bound, x is
    // left in no row, and its cost drives it to infinity. Removing the column
    // without recording that would leave an empty problem reporting Optimal.
    val result = Presolve(LpFixtures.unbounded.problem)
    assert(result.unboundedIfFeasible, s"the improving direction was lost: ${result.stats}")
    // Not a proof on its own -- the remaining rows must also be feasible.
    assertEquals(result.provenStatus, None)
    val restored = result.restore(Pdhg.solve(result.reduced, params))
    assertEquals(restored.status, SolveStatus.DualInfeasible, s"$restored")
  }

  test("an improving direction on an infeasible problem is not unboundedness") {
    // `min -x` with x free of every row, alongside two rows that contradict each
    // other. x gives an improving direction to infinity, but the problem has no
    // feasible point at all, so the answer is infeasible -- not unbounded.
    // Treating the direction as a proof reports the wrong conclusive status.
    val b = LpProblem.builder(3)
    b.objectiveCoefficient(0, -1.0)
    b.bounds(0, 0.0, Double.PositiveInfinity)
    b.bounds(1, 0.0, Double.PositiveInfinity)
    b.bounds(2, 0.0, Double.PositiveInfinity)
    b.greaterThan(Seq(1 -> 1.0, 2 -> 1.0), 10.0)
    b.lessThan(Seq(1 -> 1.0, 2 -> 1.0), 1.0)
    val problem = b.build()._1

    val direct = Pdhg.solve(problem, params)
    assertEquals(direct.status, SolveStatus.PrimalInfeasible, s"$direct")

    val result = Presolve(problem)
    assert(result.unboundedIfFeasible, "the improving direction should still be noticed")
    assertEquals(result.provenStatus, None, "an improving direction is not a proof by itself")

    val restored = result.restore(Pdhg.solve(result.reduced, params))
    assertEquals(
      restored.status,
      SolveStatus.PrimalInfeasible,
      s"an infeasible problem was reported as unbounded: $restored",
    )
  }

  test("a slack singleton row is priced at zero, not from the reduced cost") {
    // `rangeRow` splits into two singleton rows on the same column once y is
    // fixed. Only the binding one may carry a price; pricing both gives the
    // second a negative dual on a `>=` row.
    val problem  = LpFixtures.rangeRow.problem
    val result   = Presolve(problem)
    val restored = result.restore(Pdhg.solve(result.reduced, params))

    assertEqualsDouble(restored.objectiveValue, 2.0, 1e-6)
    for r <- problem.numEqualities until problem.numConstraints do
      assert(restored.dual(r) >= -1e-9, s"row $r priced at ${restored.dual(r)}")
    assertEqualsDouble(restored.kkt.absoluteGap, 0.0, 1e-5, s"duality gap: ${restored.kkt}")
  }

  /** `min cost*x + y` over `x + y >= 2` and two singleton rows pinning x at 1.5.
    *
    * The rows fold into x's bounds, the bounds meet, and the next pass fixes x --
    * so on restore the `FixedColumn` is undone before the rows that caused it.
    * x's reduced cost, `cost - 1` once the coupling row's dual of 1 is back,
    * belongs to whichever pinning row its sign makes binding. Left on x itself it
    * is measured against x's ORIGINAL bounds, which do not hold it: TIMES demo12
    * restored with a dual residual of 41.7 and a dual objective 0.18% low that
    * way, from duals that were 1.9e-8 accurate before restore.
    */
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

  for
    cost       <- Seq(3.0, -3.0)
    upperFirst <- Seq(false, true)
    xLower     <- Seq(0.0, Double.NegativeInfinity)
  do
    val hint =
      s"x pinned by its singleton rows, cost $cost, ${if upperFirst then "upper" else "lower"} " +
        s"row first, x >= $xLower"
    test(s"a column fixed by its own singleton rows restores a valid dual: $hint") {
      val problem = pinnedByRows(cost, upperFirst, xLower)
      val result  = Presolve(problem)
      assert(result.stats.fixedColumns >= 1, s"the fixture no longer fixes x: ${result.stats}")
      agrees(problem, hint)
    }

  /** `min 1e9 x` over `x >= 0`, with a singleton row `x >= -5e-8` the column's own bound beats.
    *
    * Presolve folds the row into x's bounds, where it changes nothing, and sets x to 0 by its
    * cost. x = 0 is within restore's 1e-7 of the row's bound, so restore used to price the row:
    * a dual of 1e9 on a row whose right-hand side is -5e-8 puts the dual objective at -50 while
    * the primal is 0, and the status stayed Optimal. The row never held x -- its own lower bound
    * did -- so the cost belongs on x's reduced cost. Found by CodeRabbit on the Rust port, which
    * had faithfully copied it.
    */
  private def dominatedSingletonRow: LpProblem =
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1e9)
    b.bounds(0, 0.0, Double.PositiveInfinity)
    b.greaterThan(Seq(0 -> 1.0), -5e-8)
    b.build()._1

  test("a singleton row its column's own bound dominates is not priced") {
    val problem  = dominatedSingletonRow
    val result   = Presolve(problem)
    val restored = result.restore(Pdhg.solve(result.reduced, params))
    assertEqualsDouble(restored.objectiveValue, 0.0, 1e-9)
    assertEqualsDouble(restored.dual(0), 0.0, 0.0, s"the slack row was priced: ${restored.dual(0)}")
    assertEqualsDouble(restored.kkt.dualObjective, 0.0, 1e-9, s"dual objective: ${restored.kkt}")
    agrees(problem, "dominated singleton row")
  }

  test("presolve preserves the answer on random sparse instances") {
    (1L to 8L).foreach { seed =>
      agrees(LpFixtures.randomFeasible(seed, 40, 8, 14, 0.25), s"random seed $seed")
    }
  }

  test("a variable pinned by its own bounds is removed and restored") {
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1.0)
    b.objectiveCoefficient(1, 5.0)
    b.bounds(0, 0.0, 10.0)
    b.bounds(1, 3.0, 3.0) // fixed
    b.greaterThan(Seq(0 -> 1.0, 1 -> 1.0), 4.0)
    val problem = b.build()._1

    val result = Presolve(problem)
    assertEquals(result.stats.fixedColumns, 1)
    // Everything else follows: with y fixed the row becomes a singleton on x,
    // which folds into x's bounds and leaves x in no row at all. Counting exact
    // survivors would be asserting the cascade's route rather than its result.
    assertEquals(result.reduced.numVariables, 0, s"${result.stats}")

    val restored = result.restore(Pdhg.solve(result.reduced, params))
    assertEquals(restored.status, SolveStatus.Optimal, s"$restored")
    assertEqualsDouble(restored.primal(1), 3.0, 1e-9, "the fixed variable lost its value")
    // x >= 1 once y = 3 is substituted, so the optimum is 1 + 15.
    assertEqualsDouble(restored.objectiveValue, 16.0, 1e-6)
  }

  test("a singleton row becomes a bound and its dual is recovered") {
    // min x subject to 2x >= 6 -- the row alone determines the answer, so its
    // price is the whole marginal cost and postsolve must reconstruct it.
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, 0.0, 100.0)
    b.greaterThan(Seq(0 -> 2.0), 6.0)
    val problem = b.build()._1

    val result = Presolve(problem)
    assertEquals(result.stats.singletonRows, 1)
    assertEquals(result.reduced.numConstraints, 0)

    val restored = result.restore(Pdhg.solve(result.reduced, params))
    assertEqualsDouble(restored.primal(0), 3.0, 1e-6)
    assertEqualsDouble(restored.objectiveValue, 3.0, 1e-6)
    // Relaxing the row by one unit lowers the cost by 1/2.
    assertEqualsDouble(restored.dual(0), 0.5, 1e-5, "singleton row dual not recovered")
  }

  test("an empty row that holds is dropped and priced at zero") {
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, 2.0, 2.0) // fixing this empties the row below
    b.greaterThan(Seq(0 -> 1.0), 1.0)
    val problem = b.build()._1

    val result = Presolve(problem)
    assert(!result.provenInfeasible)
    val restored = result.restore(Pdhg.solve(result.reduced, params))
    assertEqualsDouble(restored.objectiveValue, 2.0, 1e-6)
    assertEqualsDouble(restored.dual(0), 0.0, 1e-9)
  }

  test("an empty row that cannot hold proves infeasibility outright") {
    // Fixing x at 0 leaves the row demanding 0 >= 5.
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, 0.0, 0.0)
    b.greaterThan(Seq(0 -> 1.0), 5.0)
    val problem = b.build()._1

    val result = Presolve(problem)
    assert(result.provenInfeasible, "presolve should have proven this infeasible without iterating")
  }

  test("contradictory bounds from a singleton row prove infeasibility") {
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 1.0)
    b.bounds(0, 0.0, 1.0)
    b.greaterThan(Seq(0 -> 1.0), 5.0) // forces x >= 5 against x <= 1
    val problem = b.build()._1
    assert(Presolve(problem).provenInfeasible)
  }

  test("a variable in no row is set from its cost alone") {
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1.0)
    b.objectiveCoefficient(1, -2.0) // wants to be as large as possible
    b.bounds(0, 0.0, 10.0)
    b.bounds(1, 0.0, 4.0)
    b.greaterThan(Seq(0 -> 1.0), 3.0) // only mentions x
    val problem = b.build()._1

    val result = Presolve(problem)
    // At least y, and in practice x too once its singleton row is folded away.
    assert(result.stats.emptyColumns >= 1, s"${result.stats}")
    val restored = result.restore(Pdhg.solve(result.reduced, params))
    assertEqualsDouble(restored.primal(1), 4.0, 1e-9, "the free variable went the wrong way")
    assertEqualsDouble(restored.objectiveValue, 3.0 - 8.0, 1e-6)
  }

  test("reductions cascade across passes") {
    // Fixing z empties a row, which turns another into a singleton, which fixes
    // a variable. One pass would catch none of the later steps.
    val b = LpProblem.builder(3)
    b.objectiveCoefficient(0, 1.0)
    b.objectiveCoefficient(1, 1.0)
    b.objectiveCoefficient(2, 1.0)
    b.bounds(0, 0.0, 10.0)
    b.bounds(1, 0.0, 10.0)
    b.bounds(2, 5.0, 5.0)
    b.equalityConstraint(Seq(2 -> 1.0), 5.0)
    b.equalityConstraint(Seq(0 -> 1.0, 2 -> 1.0), 9.0)
    b.equalityConstraint(Seq(0 -> 1.0, 1 -> 1.0), 6.0)
    val problem = b.build()._1

    val result = Presolve(problem)
    assertEquals(result.reduced.numVariables, 0, s"expected everything to reduce away: ${result.stats}")
    val restored = result.restore(Pdhg.solve(result.reduced, params))
    // z = 5, x = 4, y = 2.
    assertEqualsDouble(restored.primal(2), 5.0, 1e-9)
    assertEqualsDouble(restored.primal(0), 4.0, 1e-6)
    assertEqualsDouble(restored.primal(1), 2.0, 1e-6)
    assertEqualsDouble(restored.objectiveValue, 11.0, 1e-6)
  }

  test("a problem with nothing to reduce is passed through unchanged") {
    val problem = LpFixtures.economicDispatch.problem
    val result  = Presolve(problem)
    assert(result.stats.isEmpty, s"unexpected reductions: ${result.stats}")
    assertEquals(result.reduced.numVariables, problem.numVariables)
    assertEquals(result.reduced.numConstraints, problem.numConstraints)
  }

  // ---- PresolveResult.solve: the fallback to the original (#27) ----

  test("a presolved solve that runs out of iterations is retried on the original") {
    // store-bank presolved needs 97,856 iterations to certify, the original 41,920; at 50,000
    // only the original finishes.
    val problem = LpFixtures.presolveSlowsInfeasibility.problem
    val ceiling = PdhgParams.default.copy(maxIterations = 50_000)
    val pre     = Presolve(problem)
    assertEquals(
      pre.restore(Pdhg.solve(pre.reduced, ceiling)).status,
      SolveStatus.IterationLimit,
      "the reduced solve must run out at this ceiling, or the fallback is not exercised",
    )
    val solved = pre.solve(ceiling)
    assertEquals(solved.status, SolveStatus.PrimalInfeasible, s"$solved")
    // Both solves' work is reported: the reduced one's full ceiling plus the original's.
    assertEquals(solved.iterations, 50_000 + Pdhg.solve(problem, ceiling).iterations)
    val shortfall = Certificates.primalInfeasibility(problem, Array.from(solved.dual))
    assert(shortfall.exists(_ <= ceiling.infeasibilityTolerance), s"shortfall $shortfall")
  }

  test("when the original runs out too, the presolved answer is kept and both are counted") {
    val problem = LpFixtures.presolveSlowsInfeasibility.problem
    val tight   = PdhgParams.default.copy(maxIterations = 640)
    val pre     = Presolve(problem)
    val solved  = pre.solve(tight)
    assertEquals(solved.status, SolveStatus.IterationLimit)
    assertEquals(solved.iterations, 2 * 640)
    val restored = pre.restore(Pdhg.solve(pre.reduced, tight))
    assertEquals(solved.primal.toSeq, restored.primal.toSeq, "the presolved answer is the one kept")
  }

  test("a presolved solve that finishes is returned as restore would return it") {
    (LpFixtures.optimal.map(_.problem) :+ LpFixtures.presolveHidesInfeasibility.problem).foreach { problem =>
      val pre = Presolve(problem)
      if pre.provenStatus.isEmpty then
        val solved   = pre.solve(params)
        val restored = pre.restore(Pdhg.solve(pre.reduced, params))
        assertEquals(solved.status, restored.status)
        assertEquals(solved.iterations, restored.iterations)
        assertEquals(solved.primal.toSeq, restored.primal.toSeq)
        assertEquals(solved.dual.toSeq, restored.dual.toSeq)
    }
  }

  test("a restored DualInfeasible carries a recession direction, not a feasible point") {
    // min -x over x, u, v >= 0 with u + v = 1: x is in no row and runs away upwards.
    val b = LpProblem.builder(3)
    b.objectiveCoefficient(0, -1.0)
    (0 until 3).foreach(j => b.bounds(j, 0.0, Double.PositiveInfinity))
    b.equalityConstraint(Seq(1 -> 1.0, 2 -> 1.0), 1.0)
    val problem = b.build()._1
    val pre     = Presolve(problem)
    assert(pre.unboundedIfFeasible)
    val s = pre.restore(Pdhg.solve(pre.reduced, params))
    assertEquals(s.status, SolveStatus.DualInfeasible)
    assertEquals(s.primal.toSeq, Seq(1.0, 0.0, 0.0))
    val shortfall = Certificates.dualInfeasibility(problem, Array.from(s.primal))
    assert(shortfall.exists(_ <= params.infeasibilityTolerance), s"shortfall $shortfall")
  }

  test("a fallback that is cancelled reports Interrupted, with the presolved point") {
    // At 640 iterations neither store-bank solve finishes. Cancellation is polled at every
    // evaluation, 10 of them in the first solve; the 11th poll, the fallback's first, cancels.
    val problem = LpFixtures.presolveSlowsInfeasibility.problem
    val tight   = PdhgParams.default.copy(maxIterations = 640)
    var polls   = 0
    val solved  = Presolve(problem).solve(tight, () => { polls += 1; polls > 10 })
    assertEquals(solved.status, SolveStatus.Interrupted)
    val restored = Presolve(problem).restore(Pdhg.solve(Presolve(problem).reduced, tight))
    assertEquals(solved.primal.toSeq, restored.primal.toSeq)
  }

  test("presolve does not fold a shift or a bound that is not finite") {
    // 10 z1 - 10 z2 + x >= 0 and x + y >= 1, z1 and z2 fixed at 1e308: each product overflows,
    // with opposite signs, so the row's shift would be NaN.
    val inf = Double.PositiveInfinity
    val b   = LpProblem.builder(4)
    b.objectiveCoefficient(2, 1.0).objectiveCoefficient(3, 1.0)
    b.bounds(0, 1e308, 1e308).bounds(1, 1e308, 1e308).bounds(2, 0.0, inf).bounds(3, 0.0, inf)
    b.greaterThan(Seq(0 -> 10.0, 1 -> -10.0, 2 -> 1.0), 0.0)
    b.greaterThan(Seq(2 -> 1.0, 3 -> 1.0), 1.0)
    val p   = b.build()._1
    val pre = Presolve(p)
    assertEquals(pre.provenStatus, None)
    // Neither column can be folded into the row, so both stay and nothing else follows.
    assertEquals(pre.stats.total, 0)
    assertEquals(pre.reduced.rhs.toSeq, p.rhs.toSeq)
    assertEquals(pre.reduced.variableLower.toSeq, p.variableLower.toSeq)
    assertEquals(pre.reduced.variableUpper.toSeq, p.variableUpper.toSeq)
    assertEquals(pre.reduced.constraintMatrix.values.toSeq, p.constraintMatrix.values.toSeq)

    // 1e-300 x >= 1e10 with x >= 0: the bound it implies, 1e310, is not a double. The row stays.
    val c = LpProblem.builder(2)
    c.objectiveCoefficient(0, 1.0).objectiveCoefficient(1, 1.0)
    c.bounds(0, 0.0, inf).bounds(1, 0.0, inf)
    c.greaterThan(Seq(0 -> 1e-300), 1e10)
    c.greaterThan(Seq(0 -> 1.0, 1 -> 1.0), 1.0)
    val q    = c.build()._1
    val kept = Presolve(q)
    assertEquals(kept.provenStatus, None)
    assertEquals(kept.stats.singletonRows, 0)
    assertEquals(kept.reduced.rhs.toSeq, q.rhs.toSeq)
    assertEquals(kept.reduced.variableLower.toSeq, q.variableLower.toSeq)
    assertEquals(kept.reduced.variableUpper.toSeq, q.variableUpper.toSeq)
  }

  test("a restored DualInfeasible from a reduced DualInfeasible solve is a ray") {
    // min -x - y with x - y + z >= 0, x, y >= 0 and z fixed at 5: the reduced solve itself ends
    // DualInfeasible, and z's value has no place in the direction.
    val inf = Double.PositiveInfinity
    val b   = LpProblem.builder(3)
    b.objectiveCoefficient(0, -1.0).objectiveCoefficient(1, -1.0)
    b.bounds(0, 0.0, inf).bounds(1, 0.0, inf).bounds(2, 5.0, 5.0)
    b.greaterThan(Seq(0 -> 1.0, 1 -> -1.0, 2 -> 1.0), 0.0)
    val problem = b.build()._1
    val pre     = Presolve(problem)
    val reduced = Pdhg.solve(pre.reduced, PdhgParams.default)
    assertEquals(reduced.status, SolveStatus.DualInfeasible)
    val s = pre.restore(reduced)
    assertEquals(s.status, SolveStatus.DualInfeasible)
    assertEquals(s.primal(2), 0.0)
    val shortfall = Certificates.dualInfeasibility(problem, Array.from(s.primal))
    assert(shortfall.exists(_ <= PdhgParams.default.infeasibilityTolerance), s"shortfall $shortfall")
  }

  test("a restored PrimalInfeasible prices a singleton row as part of the ray") {
    // x free, y >= 0, x >= 1 and -x - y >= 0. Presolve folds x >= 1 into x's lower bound, and
    // the reduced proof leans on that bound; the original's has to put the weight on the row.
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1.0).objectiveCoefficient(1, 1.0)
    b.bounds(1, 0.0, Double.PositiveInfinity)
    b.greaterThan(Seq(0 -> 1.0), 1.0)
    b.greaterThan(Seq(0 -> -1.0, 1 -> -1.0), 0.0)
    val problem = b.build()._1
    val pre     = Presolve(problem)
    assertEquals(pre.stats.singletonRows, 1)
    val reduced = Pdhg.solve(pre.reduced, PdhgParams.default)
    assertEquals(reduced.status, SolveStatus.PrimalInfeasible)
    val s = pre.restore(reduced)
    assertEquals(s.status, SolveStatus.PrimalInfeasible)
    // The row takes exactly what its column's bound carried in the reduced proof.
    assertEquals(s.dual.toSeq, Seq(reduced.dual(0), reduced.dual(0)))
    val shortfall = Certificates.primalInfeasibility(problem, Array.from(s.dual))
    assert(shortfall.exists(_ <= PdhgParams.default.infeasibilityTolerance), s"shortfall $shortfall")
  }

  test("a column removed as unbounded is restored inside its bounds") {
    // min -x + u + v with x in [3, inf) in no row, and u + 2v >= 2 over u, v >= 0.
    val inf = Double.PositiveInfinity
    val b   = LpProblem.builder(3)
    b.objectiveCoefficient(0, -1.0).objectiveCoefficient(1, 1.0).objectiveCoefficient(2, 1.0)
    b.bounds(0, 3.0, inf).bounds(1, 0.0, inf).bounds(2, 0.0, inf)
    b.greaterThan(Seq(1 -> 1.0, 2 -> 2.0), 2.0)
    val pre = Presolve(b.build()._1)
    assert(pre.unboundedIfFeasible)
    val short = PdhgParams.default.copy(maxIterations = 3)
    val s     = pre.restore(Pdhg.solve(pre.reduced, short))
    assertEquals(s.status, SolveStatus.IterationLimit)
    assertEquals(s.primal(0), 3.0)
    // The same with the infinite side below: x in (-inf, -3] with cost 1.
    val c = LpProblem.builder(2)
    c.objectiveCoefficient(0, 1.0).objectiveCoefficient(1, 1.0)
    c.bounds(0, Double.NegativeInfinity, -3.0).bounds(1, 0.0, inf)
    c.greaterThan(Seq(1 -> 1.0), 1.0)
    val below = Presolve(c.build()._1)
    // Nothing is left to iterate on, so this one ends Optimal and becomes the direction.
    val d = below.restore(Pdhg.solve(below.reduced, short))
    assertEquals(d.status, SolveStatus.DualInfeasible)
    assertEquals(d.primal.toSeq, Seq(-1.0, 0.0))
  }

  test("a constant past the double range does not hide what the rest of the problem is") {
    // x fixed at 1e200 with cost 1e200: its share of the objective is not a double. Beside it
    // u + v >= 2 at costs 1 and 2, and w in no row. The constant used to go into the reduced
    // problem as an infinity, whose solve then never ended Optimal, and the unbounded case
    // needs it to.
    val inf = Double.PositiveInfinity
    def problem(costOfW: Double, infeasible: Boolean): LpProblem =
      val b = LpProblem.builder(4)
      b.bounds(0, 1e200, 1e200).bounds(1, 0.0, inf).bounds(2, 0.0, inf).bounds(3, 0.0, inf)
      Seq(1e200, 1.0, 2.0, costOfW).zipWithIndex.foreach((c, j) => b.objectiveCoefficient(j, c))
      b.greaterThan(Seq(1 -> 1.0, 2 -> 1.0), 2.0)
      if infeasible then b.greaterThan(Seq(1 -> -1.0, 2 -> -1.0), -1.0)
      b.build()._1
    def solved(p: LpProblem): LpSolution =
      val pre = Presolve(p)
      assert(pre.reduced.objectiveOffset.isFinite, "the reduced problem's constant")
      pre.solve(params)

    val unbounded = solved(problem(-1.0, infeasible = false))
    assertEquals(unbounded.status, SolveStatus.DualInfeasible)
    assertEquals(unbounded.primal.toSeq, Seq(0.0, 0.0, 0.0, 1.0))

    assertEquals(solved(problem(1.0, infeasible = true)).status, SolveStatus.PrimalInfeasible)

    // The point is optimal but its objective is not a number to report, so neither is the
    // solve a success; the point comes back all the same.
    val feasible = solved(problem(1.0, infeasible = false))
    assertEquals(feasible.status, SolveStatus.NumericalError)
    assertEquals(feasible.objectiveValue, inf)
    assertEquals(feasible.primal(0), 1e200)
    assertEqualsDouble(feasible.primal(1), 2.0, 1e-6)
  }

  test("a restored solution carries no step size or primal weight") {
    // x fixed at 2 leaves u + 2v >= 2 behind; the reduced solve's step size and primal weight
    // belong to that problem's scaling, not the original's.
    val inf = Double.PositiveInfinity
    val b   = LpProblem.builder(3)
    (0 until 3).foreach(j => b.objectiveCoefficient(j, 1.0))
    b.bounds(0, 2.0, 2.0).bounds(1, 0.0, inf).bounds(2, 0.0, inf)
    b.greaterThan(Seq(0 -> 1.0, 1 -> 1.0, 2 -> 2.0), 4.0)
    val pre     = Presolve(b.build()._1)
    val reduced = Pdhg.solve(pre.reduced, params)
    assert(reduced.finalStepSize > 0.0 && reduced.finalPrimalWeight > 0.0)
    val s = pre.restore(reduced)
    assertEquals(s.status, SolveStatus.Optimal)
    assert(s.finalStepSize.isNaN && s.finalPrimalWeight.isNaN)
    val ws = Pdhg.WarmStart(s)
    assertEquals((ws.stepSize, ws.primalWeight), (None, None))
    // `solve` returns the restored solution, so the same holds there; when it falls back to
    // the original and that solve is not conclusive either, the restored point is still what
    // comes back.
    val solved = pre.solve(params)
    assert(solved.finalStepSize.isNaN && solved.finalPrimalWeight.isNaN)
    val limited = pre.solve(PdhgParams.default.copy(maxIterations = 3))
    assertEquals(limited.status, SolveStatus.IterationLimit)
    assert(limited.finalStepSize.isNaN && limited.finalPrimalWeight.isNaN)
  }

  test("a singleton row is priced by the bound its column's cost leans on, however far the point is from it (#80)") {
    // x is free but for two rows, 0 <= x and x <= 1045, which presolve folds into its box, and
    // x + y >= 4 stays. The reduced answers are written out as a solve at a loose tolerance
    // leaves them: x near its bound and not on it, with the cost the bound holds in its reduced
    // cost. At 1e-7 the row did not count as binding, and its dual came back zero.
    def restored(cost: Double, x: Double, y: Double, reducedCost: Double): LpSolution =
      val b = LpProblem.builder(2)
      b.objectiveCoefficient(0, cost).objectiveCoefficient(1, 1.0)
      b.bounds(0, Double.NegativeInfinity, Double.PositiveInfinity).bounds(1, 0.0, 10.0)
      b.greaterThan(Seq(0 -> 1.0), 0.0)
      b.greaterThan(Seq(0 -> -1.0), -1045.0)
      b.greaterThan(Seq(0 -> 1.0, 1 -> 1.0), 4.0)
      val pre = Presolve(b.build()._1)
      assertEquals(pre.stats.singletonRows, 2)
      pre.restore(
        Pdhg.solve(pre.reduced, params).copy(
          status = SolveStatus.Optimal,
          primal = IArray(x, y),
          dual = IArray(1.0),
          reducedCosts = IArray(reducedCost, 0.0),
        )
      )

    val low = restored(cost = 3.0, x = 3e-4, y = 3.9997, reducedCost = 2.0)
    assertEquals(low.dual.toSeq, Seq(2.0, 0.0, 1.0))
    assertEquals(low.reducedCosts.toSeq, Seq(0.0, 0.0))
    assertEquals(low.kkt.dualResidualNorm, 0.0)

    val high = restored(cost = -3.0, x = 1044.7, y = 0.0, reducedCost = -4.0)
    assertEquals(high.dual.toSeq, Seq(0.0, 4.0, 1.0))
    assertEquals(high.reducedCosts.toSeq, Seq(0.0, 0.0))
    assertEquals(high.kkt.dualResidualNorm, 0.0)
  }

  test("of two singleton rows with nearly one bound, the one that supplied it takes the cost") {
    // x >= 0 and then x >= -5e-8, which is slack at 0 and within the 1e-7 that counts as the same
    // bound. Newest first, the slack row is seen first; with a cost of 1e9 on it the dual
    // objective was -50 against a primal of 0.
    val b = LpProblem.builder(2)
    b.objectiveCoefficient(0, 1e9 + 1.0).objectiveCoefficient(1, 1.0)
    b.bounds(0, Double.NegativeInfinity, Double.PositiveInfinity).bounds(1, 0.0, 10.0)
    b.greaterThan(Seq(0 -> 1.0), 0.0)
    b.greaterThan(Seq(0 -> 1.0), -5e-8)
    b.greaterThan(Seq(0 -> 1.0, 1 -> 1.0), 4.0)
    val pre = Presolve(b.build()._1)
    val s = pre.restore(
      Pdhg.solve(pre.reduced, params).copy(
        status = SolveStatus.Optimal,
        primal = IArray(0.0, 4.0),
        dual = IArray(1.0),
        reducedCosts = IArray(1e9, 0.0),
      )
    )
    assertEquals(s.dual.toSeq, Seq(1e9, 0.0, 1.0))
    assertEquals(s.dualObjectiveValue, 4.0)
  }
