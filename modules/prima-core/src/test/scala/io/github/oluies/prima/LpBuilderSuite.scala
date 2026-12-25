package io.github.oluies.prima

class LpBuilderSuite extends munit.FunSuite:

  test("equalities are ordered before inequalities regardless of insertion order") {
    val b = LpProblem.builder(2)
    b.greaterThan(Seq(0 -> 1.0), 1.0)
    b.equalityConstraint(Seq(1 -> 1.0), 5.0)
    b.lessThan(Seq(0 -> 1.0), 9.0)
    b.equalityConstraint(Seq(0 -> 1.0, 1 -> 1.0), 7.0)

    val (problem, _) = b.build()
    assertEquals(problem.numEqualities, 2)
    assertEquals(problem.numConstraints, 4)
    // The two equalities landed in rows 0 and 1, in the order they were added.
    assertEquals(problem.rhs(0), 5.0)
    assertEquals(problem.rhs(1), 7.0)
  }

  test("a `<=` row is negated into `>=` form") {
    val b = LpProblem.builder(1)
    b.lessThan(Seq(0 -> 2.0), 8.0)
    val (problem, translation) = b.build()

    assertEquals(problem.numEqualities, 0)
    assertEquals(problem.constraintMatrix(0, 0), -2.0)
    assertEquals(problem.rhs(0), -8.0)
    assertEquals(translation.expansionOf(0), RowExpansion.Negated(0))
  }

  test("a range row becomes two rows and its dual recombines them") {
    val b = LpProblem.builder(1)
    b.constraint(Seq(0 -> 1.0), 2.0, 5.0)
    val (problem, translation) = b.build()

    assertEquals(problem.numConstraints, 2)
    assertEquals(problem.rhs(0), 2.0)
    assertEquals(problem.rhs(1), -5.0)
    assertEquals(translation.expansionOf(0), RowExpansion.Range(0, 1))

    // Only the lower side is priced: the recovered dual is that price.
    assertEquals(translation.originalDuals(IArray(3.0, 0.0)).toList, List(3.0))
    // Only the upper side is priced: the sign flips back.
    assertEquals(translation.originalDuals(IArray(0.0, 4.0)).toList, List(-4.0))
  }

  test("duals of a negated row come back with the caller's sign convention") {
    val b = LpProblem.builder(1)
    b.lessThan(Seq(0 -> 1.0), 3.0)
    val (_, translation) = b.build()
    assertEquals(translation.originalDuals(IArray(2.0)).toList, List(-2.0))
  }

  test("a row unbounded on both sides is rejected rather than silently dropped") {
    val b = LpProblem.builder(1)
    intercept[IllegalArgumentException] {
      b.constraint(Seq(0 -> 1.0), Double.NegativeInfinity, Double.PositiveInfinity)
    }
  }

  test("empty bound intervals are rejected") {
    val b = LpProblem.builder(1)
    intercept[IllegalArgumentException](b.bounds(0, 5.0, 1.0))
  }

  test("every builder method rejects an out-of-range variable the same way") {
    val b = LpProblem.builder(2)
    intercept[IllegalArgumentException](b.objectiveCoefficient(2, 1.0))
    intercept[IllegalArgumentException](b.bounds(-1, 0.0, 1.0))
    intercept[IllegalArgumentException](b.greaterThan(Seq(5 -> 1.0), 0.0))
  }

  test("non-finite objective coefficients are rejected") {
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, Double.PositiveInfinity)
    b.bounds(0, 0.0, 1.0)
    b.greaterThan(Seq(0 -> 1.0), 0.0)
    intercept[IllegalArgumentException](b.build())
  }

  test("primalObjective includes the offset") {
    val b = LpProblem.builder(1)
    b.objectiveCoefficient(0, 2.0)
    b.bounds(0, 0.0, 10.0)
    b.objectiveOffset(100.0)
    b.greaterThan(Seq(0 -> 1.0), 1.0)
    val (problem, _) = b.build()
    assertEquals(problem.primalObjective(IArray(3.0)), 106.0)
  }

  test("an objective offset shifts the optimum by exactly that much") {
    val base = LpFixtures.equalitySplit.problem
    val shifted = LpProblem(
      objective = base.objective,
      constraintMatrix = base.constraintMatrix,
      rhs = base.rhs,
      numEqualities = base.numEqualities,
      variableLower = base.variableLower,
      variableUpper = base.variableUpper,
      objectiveOffset = -1000.0,
    )
    val solution = Pdhg.solve(shifted)
    assertEquals(solution.status, SolveStatus.Optimal)
    assertEqualsDouble(solution.objectiveValue, 24.0 - 1000.0, 1e-6)
  }

  test("a column added after a row widens the matrix and leaves earlier rows alone") {
    // `addVariable` is the whole point of the builder's columns being growable, and its
    // only exercise was through a suite that begins every case with `assume(fixtures)` --
    // so without the NordPSA reference data on disk it had no coverage at all.
    //
    // The interesting part is not that the column exists. It is that a row emitted
    // *before* it must end up with no entry in it, because a row is stored as the
    // coefficients it was given and nothing back-fills a zero.
    val b = LpProblem.builder(1)
    b.bounds(0, 0.0, 10.0)
    b.objectiveCoefficient(0, 1.0)
    b.greaterThan(Seq(0 -> 1.0), 2.0)

    val added = b.addVariable(0.0, 5.0, -2.0)
    assertEquals(added, 1, "the new column should take the next index")
    assertEquals(b.numVariables, 2)
    b.lessThan(Seq(added -> 1.0), 4.0)

    val (problem, _) = b.build()
    assertEquals(problem.numVariables, 2)
    assertEquals(problem.constraintMatrix.cols, 2, "the matrix did not widen")
    assertEqualsDouble(problem.variableLower(added), 0.0, 1e-12)
    assertEqualsDouble(problem.variableUpper(added), 5.0, 1e-12)
    assertEqualsDouble(problem.objective(added), -2.0, 1e-12, "the declared cost was lost")

    // The first row, emitted before the column existed, must not have acquired an entry
    // in it.
    val firstRowEntries =
      (0 until problem.constraintMatrix.cols).filter(c => problem.constraintMatrix(0, c) != 0.0)
    assert(
      !firstRowEntries.contains(added),
      s"a row emitted before the column has an entry in it: columns $firstRowEntries",
    )
  }

  test("growing past the initial capacity keeps every column's bounds") {
    // Walks well past the initial capacity so the arrays double more than once, and
    // checks every column still carries what it was declared with -- the property a
    // botched `copyOf` or an off-by-one in the length would break.
    //
    // Not a test of the fresh tail's contents: nothing can read it. `addVariable` writes
    // all three values before incrementing the count, and `checkVariable` refuses any
    // index at or past it.
    val b = LpProblem.builder(0)
    val indices = (0 until 40).map(i => b.addVariable(-i.toDouble, i.toDouble, i.toDouble))
    assertEquals(b.numVariables, 40)
    // One row, so the problem is well-formed; the assertion is about the bounds.
    b.lessThan(Seq(indices.last -> 1.0), 100.0)
    val (problem, _) = b.build()
    assertEquals(problem.numVariables, 40)
    indices.foreach { i =>
      assertEqualsDouble(problem.variableLower(i), -i.toDouble, 1e-12, s"lower of column $i")
      assertEqualsDouble(problem.variableUpper(i), i.toDouble, 1e-12, s"upper of column $i")
      assertEqualsDouble(problem.objective(i), i.toDouble, 1e-12, s"cost of column $i")
    }
  }

  test("appending to a builder whose capacity equals its declared count keeps the head") {
    // The shape production uses, and the one neither other case covered. `Lopf` builds
    // with `LpProblem.builder(bounds.length)` -- ~336 declared columns -- and
    // `TerminalValue` then appends, so `columns == objective.length` already holds at
    // construction and the very first `addVariable` has to grow from a capacity that is
    // neither zero nor a power of two. `builder(0)` grows from the 16-element floor and
    // `builder(1)` never grows at all, so a `grow` that mis-sized or copied only part of
    // the head would have passed both.
    //
    // Most of the declared columns are left unbounded on purpose: that is what a column
    // `Lopf` declares but never bounds looks like, and a grow that rewrote the head
    // rather than copying it would turn them into `[0, 0]` -- a pinned column, which
    // changes the problem silently rather than failing.
    val declared = 20
    val b = LpProblem.builder(declared)
    assertEquals(b.numVariables, declared)
    b.bounds(0, -1.0, 1.0)
    b.objectiveCoefficient(0, 7.0)
    b.greaterThan(Seq(0 -> 1.0), -0.5)

    val appended = b.addVariable(2.0, 3.0, -4.0)
    assertEquals(appended, declared, "the appended column should follow the declared ones")
    b.lessThan(Seq(appended -> 1.0), 3.0)

    val (problem, _) = b.build()
    assertEquals(problem.numVariables, declared + 1)
    // The bounded head column kept what it was given.
    assertEqualsDouble(problem.variableLower(0), -1.0, 1e-12)
    assertEqualsDouble(problem.variableUpper(0), 1.0, 1e-12)
    assertEqualsDouble(problem.objective(0), 7.0, 1e-12)
    // The untouched head columns are still unbounded, not pinned at zero.
    (1 until declared).foreach { j =>
      assert(problem.variableLower(j).isNegInfinity, s"column $j lost its unbounded lower")
      assert(problem.variableUpper(j).isPosInfinity, s"column $j lost its unbounded upper")
      assertEqualsDouble(problem.objective(j), 0.0, 1e-12, s"column $j gained a cost")
    }
    // And the appended column carries its own.
    assertEqualsDouble(problem.variableLower(appended), 2.0, 1e-12)
    assertEqualsDouble(problem.variableUpper(appended), 3.0, 1e-12)
    assertEqualsDouble(problem.objective(appended), -4.0, 1e-12)
  }


  // The builder keeps its rows in primitive arrays and lays the matrix out without a tuple
  // per entry. What it builds must be what the tuple version built, so that version is kept
  // here, as it was, to hold it to: every array and every row expansion, on rows written in
  // any column order with repeated columns, cancellations, zeros and every kind of bound.

  private def bits(values: IArray[Double]): List[Long] =
    values.toList.map(java.lang.Double.doubleToRawLongBits)

  /** `LpBuilder.build` as it was before the rows moved into primitive arrays. */
  private def referenceBuild(
      columns: Int,
      rows: Seq[(Seq[(Int, Double)], Double, Double)],
  ): (SparseMatrix, List[Double], Int, List[RowExpansion]) =
    val indexed        = rows.zipWithIndex
    val equalityRows   = indexed.filter { case ((_, lo, hi), _) => lo == hi }
    val inequalityRows = indexed.filter { case ((_, lo, hi), _) => lo != hi }
    val entries        = scala.collection.mutable.ArrayBuffer.empty[(Int, Int, Double)]
    val rhs            = scala.collection.mutable.ArrayBuffer.empty[Double]
    val expansions     = new Array[RowExpansion](rows.length)

    def emit(coefficients: Seq[(Int, Double)], sign: Double, value: Double): Int =
      val r = rhs.length
      coefficients.foreach { (v, a) => entries += ((r, v, sign * a)) }
      rhs += sign * value
      r

    equalityRows.foreach { case ((coefficients, lo, _), original) =>
      expansions(original) = RowExpansion.Direct(emit(coefficients, 1.0, lo))
    }
    val numEqualities = rhs.length
    inequalityRows.foreach { case ((coefficients, lo, hi), original) =>
      val hasLo = !lo.isNegInfinity
      val hasHi = !hi.isPosInfinity
      expansions(original) =
        if hasLo && hasHi then RowExpansion.Range(emit(coefficients, 1.0, lo), emit(coefficients, -1.0, hi))
        else if hasLo then RowExpansion.Direct(emit(coefficients, 1.0, lo))
        else RowExpansion.Negated(emit(coefficients, -1.0, hi))
    }
    (SparseMatrix.fromTriplets(rhs.length, columns, entries), rhs.toList, numEqualities, expansions.toList)

  private def assertBuildsTheReference(
      columns: Int,
      rows: Seq[(Seq[(Int, Double)], Double, Double)],
      hint: String,
  ): Unit =
    val b = LpProblem.builder(columns)
    rows.foreach((coefficients, lo, hi) => b.constraint(coefficients, lo, hi))
    val (problem, translation)                    = b.build()
    val (matrix, rhs, numEqualities, expansions) = referenceBuild(columns, rows)
    val built                                     = problem.constraintMatrix
    assertEquals(built.rows, matrix.rows, s"$hint: rows")
    assertEquals(built.cols, matrix.cols, s"$hint: columns")
    assertEquals(built.rowPtr.toList, matrix.rowPtr.toList, s"$hint: row pointers")
    assertEquals(built.colIndices.toList, matrix.colIndices.toList, s"$hint: column indices")
    assertEquals(bits(built.values), bits(matrix.values), s"$hint: values, to the bit")
    assertEquals(bits(problem.rhs), rhs.map(java.lang.Double.doubleToRawLongBits), s"$hint: right-hand side")
    assertEquals(problem.numEqualities, numEqualities, s"$hint: equalities")
    assertEquals(translation.numOriginalRows, rows.length, s"$hint: original rows")
    assertEquals(rows.indices.map(translation.expansionOf).toList, expansions, s"$hint: row expansions")

  test("the builder lays out what the tuple version did: hand-written rows of every kind") {
    val inf = Double.PositiveInfinity
    assertBuildsTheReference(
      4,
      Seq(
        // A range row out of column order, with a repeated column that does not associate.
        (Seq(3 -> 0.1, 0 -> 5.0, 3 -> 0.2, 3 -> 0.3), -1.0, 2.0),
        // An equality after an inequality: it moves to the front.
        (Seq(1 -> 1.0, 0 -> -1.0), 4.0, 4.0),
        // `<=`, negated; with a pair that cancels and an explicit zero, both dropped.
        (Seq(2 -> 1.5, 2 -> -1.5, 1 -> 0.0, 3 -> 2.0), -inf, 9.0),
        // `>=`.
        (Seq(0 -> 1.0), 0.5, inf),
        // A row with no coefficients at all keeps its place and its right-hand side.
        (Seq.empty, 0.0, 1.0),
        (Seq.empty, 3.0, 3.0),
      ),
      "hand-written",
    )
  }

  test("the builder lays out what the tuple version did: generated rows") {
    val random = new scala.util.Random(38L)
    (0 until 150).foreach { trial =>
      val columns = 1 + random.nextInt(10)
      val rows = Seq.fill(random.nextInt(12)) {
        val coefficients = Seq.fill(random.nextInt(2 * columns + 1)) {
          val value = random.nextInt(6) match
            case 0 => 0.0
            case 1 => 0.1
            case 2 => -0.1
            case 3 => 1e16
            case 4 => -1e16
            case _ => random.nextDouble() - 0.5
          random.nextInt(columns) -> value
        }
        val lo = random.nextDouble() - 0.5
        random.nextInt(4) match
          case 0 => (coefficients, lo, lo)
          case 1 => (coefficients, lo, lo + random.nextDouble())
          case 2 => (coefficients, lo, Double.PositiveInfinity)
          case _ => (coefficients, Double.NegativeInfinity, lo)
      }
      assertBuildsTheReference(columns, rows, s"trial $trial")
    }
  }

  test("enough rows and entries to grow the builder's arrays several times over") {
    // 16 rows and 64 entries are where the row arrays start; this passes both many times.
    val columns = 7
    val rows = (0 until 500).map { r =>
      val coefficients = (0 until (r % 9)).map(k => ((r + 3 * k) % columns) -> (1.0 + r * 0.5 - k))
      if r % 5 == 0 then (coefficients, r.toDouble, r.toDouble) else (coefficients, -1.0 - r, r.toDouble)
    }
    assertBuildsTheReference(columns, rows, "500 rows")
  }

  test("a row refused for one of its indices leaves the builder as it was") {
    val b = LpProblem.builder(2)
    b.greaterThan(Seq(0 -> 1.0), 1.0)
    // The first two coefficients are fine and the third is not: nothing of the row may stay.
    intercept[IllegalArgumentException](b.greaterThan(Seq(0 -> 4.0, 1 -> 5.0, 2 -> 6.0), 0.0))
    assertEquals(b.rowCount, 1)
    b.lessThan(Seq(1 -> 2.0), 3.0)
    val (problem, translation) = b.build()
    assertEquals(translation.numOriginalRows, 2)
    assertEquals(problem.constraintMatrix.toDense.map(_.toList).toList, List(List(1.0, 0.0), List(0.0, -2.0)))
    assertEquals(problem.rhs.toList, List(1.0, -3.0))
  }

  test("build can be called again, and lays out arrays of its own each time") {
    val b = LpProblem.builder(2)
    b.constraint(Seq(0 -> 1.0, 1 -> 2.0), 1.0, 4.0)
    b.equalityConstraint(Seq(1 -> 2.0, 0 -> 1.0), 2.0)

    val (first, _)  = b.build()
    val (second, _) = b.build()
    val expected    = List(List(1.0, 2.0), List(1.0, 2.0), List(-1.0, -2.0))
    assertEquals(first.constraintMatrix.toDense.map(_.toList).toList, expected)
    // `build` hands its arrays to the matrix, which sorts them in place, so a second build
    // must start from the rows as they were added and not from what the first left behind.
    assertEquals(second.constraintMatrix.toDense.map(_.toList).toList, expected)
    assert(first.constraintMatrix.valuesRaw ne second.constraintMatrix.valuesRaw)
    assertEquals(first.rhs.toList, second.rhs.toList)

    // And a row added after a build joins the next one.
    b.lessThan(Seq(0 -> 3.0), 6.0)
    val (third, _) = b.build()
    assertEquals(third.constraintMatrix.toDense.map(_.toList).toList, expected :+ List(-3.0, 0.0))
  }

  test("a coefficient that is not finite is refused at build, naming its standard-form row") {
    val b = LpProblem.builder(2)
    b.greaterThan(Seq(0 -> 1.0), 1.0)
    b.equalityConstraint(Seq(1 -> Double.NaN), 2.0)
    // The equality is standard-form row 0, whichever order the rows were added in.
    interceptMessage[IllegalArgumentException]("requirement failed: entry at (0, 1) is not finite: NaN")(b.build())
  }
