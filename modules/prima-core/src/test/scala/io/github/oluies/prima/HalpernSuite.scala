package io.github.oluies.prima

import io.github.oluies.prima.kernels.{Float32Kernels, ScalaKernels}
import java.util.concurrent.atomic.AtomicInteger

/** [[PdhgMethod.Halpern]]: the promises [[PdhgSuite]] holds the default method to. */
class HalpernSuite extends munit.FunSuite:

  private val params = PdhgParams(epsAbs = 1e-9, epsRel = 1e-9, maxIterations = 200_000, method = PdhgMethod.Halpern)

  private def relative(a: Double, b: Double): Double = math.abs(a - b) / math.max(1.0, math.abs(b))

  /** The step puts it in the scaled box. Undoing the scaling can move it by a rounding error, with
    * either method.
    */
  private def assertInBox(p: LpProblem, s: LpSolution, name: String): Unit =
    (0 until p.numVariables).foreach { j =>
      val slack = 1e-14 * math.abs(s.primal(j))
      assert(s.primal(j) >= p.variableLower(j) - slack && s.primal(j) <= p.variableUpper(j) + slack, s"$name: variable $j")
    }

  /** An optimum that is one: feasible, dual feasible, and with no gap, on the problem as given. */
  private def assertOptimal(p: LpProblem, s: LpSolution, name: String): Unit =
    assertEquals(s.status, SolveStatus.Optimal, name)
    val kkt = Kkt.evaluate(p, Unsafe.raw(s.primal).clone(), Unsafe.raw(s.dual).clone())
    assert(kkt.primalResidualNorm < 1e-6, s"$name: $kkt")
    assert(kkt.dualResidualNorm < 1e-6, s"$name: $kkt")
    assert(relative(kkt.dualObjective, kkt.primalObjective) < 1e-6, s"$name: $kkt")
    assertEqualsDouble(s.objectiveValue, kkt.primalObjective, 1e-6 * math.max(1.0, math.abs(kkt.primalObjective)), name)
    assertInBox(p, s, name)
    (p.numEqualities until p.numConstraints).foreach(i => assert(s.dual(i) >= 0.0, name))

  test("every fixture with an optimum reaches it") {
    LpFixtures.optimal.foreach { i =>
      val s = Pdhg.solve(i.problem, params)
      assertOptimal(i.problem, s, i.name)
      i.expectedObjective.foreach(e => assert(relative(s.objectiveValue, e) < 1e-6, s"${i.name}: ${s.objectiveValue}"))
      i.expectedPrimal.foreach(_.zip(s.primal).foreach((e, x) => assertEqualsDouble(x, e, 1e-5, i.name)))
    }
  }

  test("random problems reach the optimum the default method does") {
    (1 to 40).foreach { seed =>
      val p = LpFixtures.randomFeasible(seed, numVariables = 30, numEqualities = 6, numInequalities = 18)
      val s = Pdhg.solve(p, params)
      assertOptimal(p, s, s"seed $seed")
      val other = Pdhg.solve(p, params.copy(method = PdhgMethod.Average))
      assert(relative(s.objectiveValue, other.objectiveValue) < 1e-6, s"seed $seed: ${s.objectiveValue} ${other.objectiveValue}")
    }
  }

  /** `p` and the row `c x <= under`, which no point satisfies if that is less than its optimum. */
  private def cut(p: LpProblem, under: Double): LpProblem =
    val row = p.objective.zipWithIndex.collect { case (c, j) if c != 0.0 => (0, j, -c) }
    LpProblem(
      p.objective,
      SparseMatrix.vstack(Seq(p.constraintMatrix, SparseMatrix.fromTriplets(1, p.numVariables, row))),
      p.rhs :+ -under,
      p.numEqualities,
      p.variableLower,
      p.variableUpper,
      p.objectiveOffset,
    )

  test("infeasibility is proven, and the dual returned is the proof") {
    val cuts = (1 to 20).map { seed =>
      val p = LpFixtures.randomFeasible(seed, numVariables = 30, numEqualities = 6, numInequalities = 18)
      val z = Pdhg.solve(p, params).objectiveValue
      s"seed $seed" -> cut(p, z - 0.1 * (1.0 + math.abs(z)))
    }
    (cuts :+ (LpFixtures.infeasible.name -> LpFixtures.infeasible.problem)).foreach { (name, p) =>
      val s = Pdhg.solve(p, params)
      assertEquals(s.status, SolveStatus.PrimalInfeasible, name)
      val shortfall = Certificates.primalInfeasibility(p, Unsafe.raw(s.dual).clone())
      assert(shortfall.exists(_ <= 2 * params.infeasibilityTolerance), s"$name: $shortfall")
    }
  }

  test("unboundedness is proven, and the primal returned is the proof") {
    // The first two variables may grow together: every row has room for it, and the cost falls.
    val open = (1 to 20).map { seed =>
      val r = scala.util.Random(seed)
      val b = LpProblem.builder(6)
      (0 until 6).foreach { j =>
        b.objectiveCoefficient(j, if j < 2 then -1.0 - r.nextDouble() else r.nextGaussian())
        b.bounds(j, 0.0, if j < 2 then Double.PositiveInfinity else 5.0)
      }
      b.equalityConstraint(Seq(0 -> 1.0, 1 -> -1.0, 2 -> r.nextGaussian()), 0.0)
      (0 until 4).foreach(_ => b.greaterThan(Seq(0 -> r.nextDouble(), 1 -> r.nextDouble(), 3 -> r.nextGaussian(), 4 -> 1.0), 1.0))
      s"seed $seed" -> b.build()._1
    }
    (open :+ (LpFixtures.unbounded.name -> LpFixtures.unbounded.problem)).foreach { (name, p) =>
      val s = Pdhg.solve(p, params)
      assertEquals(s.status, SolveStatus.DualInfeasible, name)
      val shortfall = Certificates.dualInfeasibility(p, Unsafe.raw(s.primal).clone())
      assert(shortfall.exists(_ <= 2 * params.infeasibilityTolerance), s"$name: $shortfall")
    }
  }

  /** A problem with a solution, whose variables have no upper bound and whose solution and
    * multipliers are of many sizes. Without the bounds a direction has to earn a certificate, and
    * with the sizes a small change of one entry is lost in the rounding of a product.
    */
  private def solvable(seed: Int): LpProblem =
    val r           = scala.util.Random(seed)
    val n           = 3 + r.nextInt(8)
    val m           = 2 + r.nextInt(5)
    val equalities  = r.nextInt(m + 1)
    def size()      = 1.0 + 9.0 * r.nextDouble()
    val x           = Array.fill(n)(if r.nextBoolean() then size() else 0.0)
    val y           = Array.tabulate(m)(i => if i < equalities then r.nextGaussian() * size() else if r.nextBoolean() then size() else 0.0)
    val rows        = Array.fill(m)((0 until n).filter(_ => r.nextDouble() < 0.5).map(_ -> r.nextGaussian()))
    val b           = LpProblem.builder(n)
    // Costs and right-hand sides that make `x` and `y` optimal.
    (0 until n).foreach { j =>
      val priced = (0 until m).map(i => y(i) * rows(i).collect { case (`j`, a) => a }.sum).sum
      b.bounds(j, 0.0, Double.PositiveInfinity)
      b.objectiveCoefficient(j, priced + (if x(j) > 0.0 then 0.0 else size()))
    }
    (0 until m).filter(rows(_).nonEmpty).foreach { i =>
      val value = rows(i).map((j, a) => a * x(j)).sum
      if i < equalities then b.equalityConstraint(rows(i), value)
      else b.greaterThan(rows(i), value - (if y(i) > 0.0 then 0.0 else size()))
    }
    b.build()._1

  test("a solve that can only stall is never called infeasible or unbounded") {
    // Nothing meets these tolerances, so the solve goes on after rounding has stopped it. The way
    // since the last restart is then rounding too, and must not pass for a certificate.
    val never = params.copy(epsAbs = 0.0, epsRel = 0.0, maxIterations = 5_000, evaluationFrequency = 7)
    for
      seed   <- 1 to 200
      single <- Seq(true, false)
    do
      val s = Pdhg.solveWith(solvable(seed), never, if single then Float32Kernels() else ScalaKernels())
      assert(
        s.status == SolveStatus.IterationLimit || s.status == SolveStatus.Optimal,
        s"seed $seed, single $single: ${s.status} after ${s.iterations}",
      )
  }

  test("a warm start from the answer needs no iterations, and from a neighbour's reaches the answer") {
    (1 to 10).foreach { seed =>
      val p     = LpFixtures.randomFeasible(seed, numVariables = 30, numEqualities = 6, numInequalities = 18)
      val first = Pdhg.solve(p, params)
      val again = Pdhg.solveWith(p, params.copy(epsAbs = 1e-8, epsRel = 1e-8), ScalaKernels(), warmStart = Some(Pdhg.WarmStart(first)))
      assertEquals((again.status, again.iterations), (SolveStatus.Optimal, 0), s"seed $seed")

      val dearer = LpProblem(p.objective.map(_ * 1.01), p.constraintMatrix, p.rhs, p.numEqualities, p.variableLower, p.variableUpper, p.objectiveOffset)
      assertOptimal(dearer, Pdhg.solveWith(dearer, params, ScalaKernels(), warmStart = Some(Pdhg.WarmStart(first))), s"seed $seed, dearer")
    }
  }

  test("presolve and branch-and-bound pass the method on") {
    val i = LpFixtures.economicDispatch
    val s = Presolve(i.problem).solve(params)
    assertOptimal(i.problem, s, i.name)
    assertNotEquals(s.iterations, Presolve(i.problem).solve(params.copy(method = PdhgMethod.Average)).iterations)

    val values  = Seq(41.0, 50, 49, 59, 45, 47, 12, 33, 21, 44, 51, 19, 28, 37, 40, 25)
    val weights = Seq(31.0, 27, 12, 34, 22, 19, 8, 16, 11, 24, 29, 9, 14, 20, 23, 13)
    val b       = LpProblem.builder(16)
    values.zipWithIndex.foreach((v, j) => b.objectiveCoefficient(j, -v).bounds(j, 0.0, 1.0))
    b.lessThan(weights.zipWithIndex.map((w, j) => j -> w), 120.0)
    val best = BranchAndBound.solve(b.build()._1, (0 until 16).toSet, BnbParams(lp = params))
    assertEquals(best.status, MilpStatus.Optimal)
    assertEqualsDouble(best.objectiveValue, -271.0, 1e-6)
  }

  test("a problem without rows, or without a cost, is solved") {
    val b = LpProblem.builder(3)
    b.objectiveCoefficient(0, 1.0).objectiveCoefficient(1, -1.0)
    (0 until 3).foreach(j => b.bounds(j, -1.0, 2.0))
    val rowless = b.build()._1
    assertOptimal(rowless, Pdhg.solve(rowless, params), "no rows")

    val c = LpProblem.builder(2)
    c.bounds(0, 0.0, 10.0).bounds(1, 0.0, 10.0)
    c.greaterThan(Seq(0 -> 1.0, 1 -> 2.0), 4.0)
    val costless = c.build()._1
    assertOptimal(costless, Pdhg.solve(costless, params), "no cost")
  }

  test("the limits stop it where they say, with the point it had") {
    val p = LpFixtures.randomFeasible(3, numVariables = 60, numEqualities = 12, numInequalities = 40)
    // Not a multiple of the evaluation frequency.
    val capped = Pdhg.solve(p, params.copy(maxIterations = 100))
    assertEquals((capped.status, capped.iterations), (SolveStatus.IterationLimit, 100))
    val kkt = Kkt.evaluate(p, Unsafe.raw(capped.primal).clone(), Unsafe.raw(capped.dual).clone())
    assertEqualsDouble(capped.objectiveValue, kkt.primalObjective, 1e-9 * math.max(1.0, math.abs(kkt.primalObjective)))
    assertInBox(p, capped, "capped")

    val asked   = AtomicInteger(0)
    val stopped = Pdhg.solveWith(p, params.copy(epsAbs = 0.0, epsRel = 0.0), ScalaKernels(), cancelled = () => asked.incrementAndGet() == 2)
    assertEquals((stopped.status, stopped.iterations), (SolveStatus.Interrupted, 128))

    assertEquals(Pdhg.solve(p, params.copy(epsAbs = 0.0, epsRel = 0.0, timeLimitMillis = Some(0))).status, SolveStatus.TimeLimit)
  }

  test("it runs in single precision, to what that allows") {
    val i = LpFixtures.economicDispatch
    val s = Pdhg.solveWith(i.problem, params.copy(epsAbs = 1e-4, epsRel = 1e-4), Float32Kernels())
    assertEquals(s.status, SolveStatus.Optimal)
    assert(relative(s.objectiveValue, i.expectedObjective.get) < 1e-3, s"${s.objectiveValue}")
  }

end HalpernSuite

class SpectralNormSuite extends munit.FunSuite:

  private def diagonal(d: Seq[Double]) = SparseMatrix.fromTriplets(d.size, d.size, d.zipWithIndex.map((v, i) => (i, i, v)))

  test("the norm of matrices whose norm is known") {
    assertEqualsDouble(SpectralNorm.estimate(SparseMatrix.fromTriplets(1, 1, Seq((0, 0, -3.0)))), 3.0, 1e-12)
    assertEqualsDouble(SpectralNorm.estimate(diagonal(Seq(1.0, -7.0, 2.0))), 7.0, 1e-6)
    // Ones: its only singular value that is not zero is sqrt(rows * columns).
    val ones = SparseMatrix.fromTriplets(30, 20, for i <- 0 until 30; j <- 0 until 20 yield (i, j, 1.0))
    assertEqualsDouble(SpectralNorm.estimate(ones), math.sqrt(600.0), 1e-6)
    // [[3, 0], [4, 5]] has the singular values sqrt(45) and sqrt(5).
    val small = SparseMatrix.fromTriplets(2, 2, Seq((0, 0, 3.0), (1, 0, 4.0), (1, 1, 5.0)))
    assertEqualsDouble(SpectralNorm.estimate(small), math.sqrt(45.0), 1e-9)
  }

  test("nothing to measure is zero") {
    assertEquals(SpectralNorm.estimate(SparseMatrix.zeros(4, 3)), 0.0)
    assertEquals(SpectralNorm.estimate(SparseMatrix.zeros(0, 3)), 0.0)
    assertEquals(SpectralNorm.estimate(SparseMatrix.zeros(4, 0)), 0.0)
  }

  test("singular values that crowd the largest do not hide it, and it is never exceeded") {
    // The difference operator's are 2 sin(k pi / 2(n+1)): the largest within 3e-6 of the next here.
    val n    = 1000
    val path = SparseMatrix.fromTriplets(n + 1, n, (0 until n).flatMap(j => Seq((j, j, 1.0), (j + 1, j, -1.0))))
    val norm = 2.0 * math.sin(n * math.Pi / (2.0 * (n + 1)))
    val got  = SpectralNorm.estimate(path)
    // Well inside the 0.2% that the step size leaves.
    assert(got <= norm * (1 + 1e-12) && got >= norm * (1 - 1e-4), s"$got against $norm")
  }

end SpectralNormSuite
