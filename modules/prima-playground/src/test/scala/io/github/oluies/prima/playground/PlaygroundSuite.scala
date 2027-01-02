package io.github.oluies.prima.playground

import io.github.oluies.prima.PdhgMethod

class PlaygroundSuite extends munit.FunSuite:

  private val settings = Settings()

  private def run(e: Example, s: Settings = settings): Outcome =
    Run(e.mps, s).fold(err => fail(s"${e.id} did not parse: $err"), identity)

  private def assertClose(actual: Double, expected: Double, tol: Double = 1e-5)(using munit.Location): Unit =
    assert(math.abs(actual - expected) <= tol, s"$actual is not within $tol of $expected")

  test("every example parses") {
    Examples.all.foreach(e => assert(Run.parse(e.mps).isRight, e.id))
  }

  test("example ids are unique, so the picker can key on them") {
    assertEquals(Examples.all.map(_.id).distinct.size, Examples.all.size)
  }

  test("product mix reaches the vertex (2, 6) at -36") {
    val o = run(Examples.productMix)
    assertEquals(o.status, "Optimal")
    assertClose(o.objective.get, -36.0)
    assertClose(o.point.get(0), 2.0)
    assertClose(o.point.get(1), 6.0)
  }

  test("the binding row reports its activity at its bound, and an idle row its slack") {
    val o      = run(Examples.productMix)
    val byName = o.constraints.map(c => c.name -> c).toMap
    assertEquals(byName("PLANT3").upper, 18.0)
    assert(byName("PLANT3").lower.isNegInfinity)
    assertClose(byName("PLANT3").activity, 18.0)
    assertClose(byName("PLANT1").activity, 2.0)
    // An idle row prices at zero; a binding one does not.
    assertClose(byName("PLANT1").dual.get, 0.0, 1e-4)
    assert(math.abs(byName("PLANT3").dual.get) > 0.1)
  }

  test("the blend costs 9, with or without presolve") {
    Seq(true, false).foreach { presolve =>
      val o = run(Examples.diet, settings.copy(presolve = presolve))
      assertEquals(o.status, "Optimal", s"presolve=$presolve")
      assertClose(o.objective.get, 9.0)
    }
  }

  test("transportation costs 515, and every demand row is met exactly") {
    val o = run(Examples.transport)
    assertEquals(o.status, "Optimal")
    assertClose(o.objective.get, 515.0, 1e-3)
    o.constraints.filter(_.name.startsWith("DEMAND")).foreach { c =>
      assertEquals(c.lower, c.upper)
      assertClose(c.activity, c.lower, 1e-4)
    }
  }

  test("the integer program finds (4, 0) at -20, where its relaxation reaches -21") {
    val o = run(Examples.integerPlane)
    assert(o.milp)
    assertEquals(o.status, "Optimal")
    assertClose(o.objective.get, -20.0)
    assertEquals(o.point.get.toSeq, Seq(4.0, 0.0))
    assertClose(o.relaxation.get(0), 3.0)
    assertClose(o.relaxation.get(1), 1.5)

    val relaxed = run(Examples.integerPlane, settings.copy(integer = false))
    assert(!relaxed.milp)
    assertClose(relaxed.objective.get, -21.0)
  }

  test("the knapsack carries items 2, 4 and 5 for a value of 125") {
    val o = run(Examples.knapsack)
    assertEquals(o.status, "Optimal")
    assertClose(o.objective.get, -125.0)
    assertEquals(o.variables.filter(_.value > 0.5).map(_.name), IndexedSeq("I2", "I4", "I5"))
    assert(o.variables.forall(v => v.integer && v.lower == 0.0 && v.upper == 1.0))
  }

  test("the Halpern method gives every example the same verdict and objective, by its own path") {
    val halpern = settings.copy(method = PdhgMethod.Halpern)
    val pairs   = Examples.all.map(e => (e.id, run(e), run(e, halpern)))
    pairs.foreach { (id, a, h) =>
      assertEquals(h.status, a.status, id)
      assertEquals(h.objective.isDefined, a.objective.isDefined, id)
      a.objective.zip(h.objective).foreach((x, y) => assertClose(y, x, 1e-4 * (1.0 + math.abs(x))))
      assertEquals(h.facts.toMap.get("method"), Some("Halpern"), id)
      if !h.milp && h.conclusive then assertEquals(h.trace.last.iterations.toString, h.facts.toMap.apply("iterations"), id)
    }
    assert(pairs.exists((_, a, h) => a.facts.toMap.get("iterations") != h.facts.toMap.get("iterations")), "no example tells them apart")
  }

  test("infeasibility and unboundedness are proven, not timed out") {
    val inf = run(Examples.infeasible)
    assertEquals(inf.status, "PrimalInfeasible")
    assert(inf.conclusive)
    assertEquals(inf.objective, None)
    val unb = run(Examples.unbounded)
    assertEquals(unb.status, "DualInfeasible")
    assert(unb.conclusive)
  }

  test("the trace climbs in iterations and ends at the solve it describes") {
    val o = run(Examples.transport)
    assert(o.trace.size >= 2, s"only ${o.trace.size} points")
    assertEquals(o.trace.map(_.iterations), o.trace.map(_.iterations).sorted.distinct)
    assertEquals(o.trace.last.iterations.toString, o.facts.toMap.apply("iterations"))
  }

  // `traceOf` after `PresolveResult.solve`'s fallback (#27). Each test hands it what the library
  // reports in that case: the kept solve, its count summed with the other's.

  test("when the original's answer was kept, the trace follows the original to that answer") {
    val p        = Run.parse(Examples.transport.mps).toOption.get.problem
    val settings = Settings(maxIterations = 1_000)
    val original = io.github.oluies.prima.Pdhg.solve(p, settings.lp)
    assert(original.status.isConclusive, s"$original")
    val reported      = original.copy(iterations = original.iterations + 1_000)
    val (trace, note) = Run.traceOf(p, settings, reported)
    assertEquals(trace.last.iterations, original.iterations, "ends on the answer, in its own count")
    assertEquals(trace.last.primalResidual, original.kkt.primalResidualNorm)
    assertEquals(
      trace.init.map(_.iterations),
      Run.trace(p, settings.copy(presolve = false), original.iterations).map(_.iterations),
      "the original's path, not the presolved one",
    )
    assert(note.exists(_.contains("the original was solved after it")), s"$note")
  }

  test("when both solves ran out, the trace follows the presolved path and ends at the limit") {
    val p         = Run.parse(Examples.transport.mps).toOption.get.problem
    val settings  = Settings(maxIterations = 64)
    val presolved = Run.lp(p, settings.lp, presolve = true)
    assertEquals(presolved.status.toString, "IterationLimit")
    val (trace, note) = Run.traceOf(p, settings, presolved.copy(iterations = 2 * 64))
    assertEquals(trace.last.iterations, 64)
    assertEquals(trace.last.primalResidual, presolved.kkt.primalResidualNorm)
    assert(note.exists(_.contains("and so did the original")), s"$note")
  }

  test("without a fallback there is no note, and the trace ends on the solve") {
    val p             = Run.parse(Examples.transport.mps).toOption.get.problem
    val s             = Run.lp(p, Settings().lp, presolve = true, fallback = true)
    val (trace, note) = Run.traceOf(p, Settings(), s)
    assertEquals(note, None)
    assertEquals(trace.last.iterations, s.iterations)
  }

  test("HiGHS is given the same model: equalities, the other rows negated, open bounds as null") {
    // min 2x - y + 5, x + y = 4, x >= 1 as a row, x free, y integer in [0, 3]
    val mps =
      """NAME T
        |ROWS
        | N COST
        | E SUM
        | G LOW
        |COLUMNS
        | X COST 2 SUM 1
        | X LOW 1
        | MARKER MARKER 'MARKER' 'INTORG'
        | Y COST -1 SUM 1
        | MARKER MARKER 'MARKER' 'INTEND'
        |RHS
        | RHS SUM 4 LOW 1
        | RHS COST -5
        |BOUNDS
        | FR BND X
        | UP BND Y 3
        |ENDATA
        |""".stripMargin
    val instance = Run.parse(mps).fold(fail(_), identity)
    def json(integer: Boolean) = scala.scalajs.js.JSON.stringify(Highs.problem(instance, integer))
    val lp =
      """{"c":[2,-1],"A_eq":{"indptr":[0,2],"indices":[0,1],"data":[1,1],"shape":[1,2]},"b_eq":[4],""" +
        """"A_ub":{"indptr":[0,1],"indices":[0],"data":[-1],"shape":[1,2]},"b_ub":[-1],""" +
        """"bounds":[[null,null],[0,3]],"integrality":"""
    assertEquals(json(integer = true), lp + "[0,1]}")
    assertEquals(json(integer = false), lp + "[0,0]}")
    assertClose(instance.problem.objectiveOffset, 5.0)
  }

  test("HiGHS's answer is held against Prima's") {
    val o = run(Examples.productMix)
    def highs(status: String, objective: Option[Double]) = HighsAnswer(status, objective, Some(1), 1.0)
    assert(Highs.verdict(o, highs("Optimal", Some(-36.0)))._1)
    assert(!Highs.verdict(o, highs("Optimal", Some(-35.9)))._1)
    assert(!Highs.verdict(o, highs("PrimalInfeasible", None))._1)
  }

  test("a parse error is returned, not thrown") {
    val r = Run.parse("ROWS\n N COST\n Q BAD\nENDATA\n")
    assert(r.isLeft)
    assert(r.left.toOption.get.contains("BAD"), r.toString)
  }

  test("the product-mix region is the pentagon with the textbook vertices") {
    val inst  = Run.parse(Examples.productMix.mps).toOption.get
    val plane = Geometry.plane(inst, Nil).get
    val expected = Set(Pt(0, 0), Pt(4, 0), Pt(4, 3), Pt(2, 6), Pt(0, 6))
    assertEquals(plane.polygon.size, 5)
    expected.foreach { v =>
      assert(plane.polygon.exists(p => math.abs(p.x - v.x) < 1e-9 && math.abs(p.y - v.y) < 1e-9), s"$v missing")
    }
    assert(plane.polygon.forall(plane.view.contains))
  }

  test("an infeasible region is empty, and only two-variable models have a plane") {
    val inf = Run.parse(Examples.infeasible.mps).toOption.get
    assertEquals(Geometry.plane(inf, Nil).get.polygon, IndexedSeq.empty)
    val transport = Run.parse(Examples.transport.mps).toOption.get
    assertEquals(Geometry.plane(transport, Nil), None)
  }

  test("an unbounded region is cut off by the view rather than lost") {
    val unb   = Run.parse(Examples.unbounded.mps).toOption.get
    val plane = Geometry.plane(unb, Nil).get
    assert(plane.polygon.size >= 3)
  }

  test("the lattice marks exactly the feasible integer points") {
    val inst  = Run.parse(Examples.integerPlane.mps).toOption.get
    val plane = Geometry.plane(inst, Nil).get
    val pts   = plane.lattice().get.collect { case (p, true) => (p.x.toInt, p.y.toInt) }.toSet
    assert(pts.contains((4, 0)) && pts.contains((3, 1)) && pts.contains((0, 3)))
    assert(!pts.contains((3, 2)) && !pts.contains((4, 1)) && !pts.contains((-1, 0)))
  }

  test("numbers print without trailing zeros") {
    assertEquals(Run.num(2.0), "2")
    assertEquals(Run.num(-36.000000001), "-36")
    assertEquals(Run.num(1.5), "1.5")
    assertEquals(Run.num(Double.PositiveInfinity), "+inf")
  }
