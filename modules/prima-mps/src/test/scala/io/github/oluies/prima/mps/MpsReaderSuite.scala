package io.github.oluies.prima
package mps

/** Tests for the MPS reader.
  *
  * The risk in a format reader is not that it fails to parse — that is loud and
  * immediate. It is that a convention is implemented differently from everyone
  * else's, producing a valid LP that solves cleanly to the wrong answer. Every
  * convention `MpsReader` documents is therefore pinned here, most of them by
  * solving the parsed problem and checking the optimum against one derived by
  * hand.
  */
class MpsReaderSuite extends munit.FunSuite:

  private val params = PdhgParams(epsAbs = 1e-9, epsRel = 1e-9)

  private def solve(mps: String): LpSolution =
    Pdhg.solve(MpsReader.fromString(mps).problem, params)

  // min x + y  s.t.  x + y >= 2,  x <= 3,  x,y >= 0  ->  optimum 2
  private val basic =
    """NAME          BASIC
      |ROWS
      | N  COST
      | G  LIM1
      | L  LIM2
      |COLUMNS
      |    X         COST      1.0        LIM1      1.0
      |    X         LIM2      1.0
      |    Y         COST      1.0        LIM1      1.0
      |RHS
      |    RHS       LIM1      2.0        LIM2      3.0
      |ENDATA
      |""".stripMargin

  test("a minimal instance parses and solves to its hand-derived optimum") {
    val instance = MpsReader.fromString(basic)
    assertEquals(instance.name, "BASIC")
    assertEquals(instance.columnNames, IndexedSeq("X", "Y"))
    assertEquals(instance.rowNames, IndexedSeq("LIM1", "LIM2"))
    assert(!instance.isMixedInteger)

    val solution = Pdhg.solve(instance.problem, params)
    assertEquals(solution.status, SolveStatus.Optimal, s"$solution")
    assertEqualsDouble(solution.objectiveValue, 2.0, 1e-6)
  }

  test("comments, blank lines and tabs are ignored") {
    val decorated = basic.linesIterator
      .flatMap(l => Iterator("* a comment", "", l.replace("    ", "\t")))
      .mkString("\n")
    val solution = solve(decorated)
    assertEquals(solution.status, SolveStatus.Optimal, s"$solution")
    assertEqualsDouble(solution.objectiveValue, 2.0, 1e-6)
  }

  test("the first N row is the objective and later N rows are dropped") {
    val withFreeRow =
      """NAME          FREEROW
        |ROWS
        | N  COST
        | N  IGNORED
        | G  LIM1
        |COLUMNS
        |    X         COST      1.0        IGNORED   99.0
        |    X         LIM1      1.0
        |RHS
        |    RHS       LIM1      4.0        IGNORED   1234.0
        |ENDATA
        |""".stripMargin
    val instance = MpsReader.fromString(withFreeRow)
    // The free row contributes neither a constraint nor an objective term.
    assertEquals(instance.rowNames, IndexedSeq("LIM1"))
    assertEquals(instance.problem.numConstraints, 1)

    val solution = Pdhg.solve(instance.problem, params)
    assertEqualsDouble(solution.objectiveValue, 4.0, 1e-6)
  }

  test("an RHS on the objective row becomes a negated objective constant") {
    // The convention is not universal, so it is pinned: RHS 10 on the objective
    // shifts the optimum by -10, not +10.
    val withConstant = basic.replace(
      "    RHS       LIM1      2.0        LIM2      3.0",
      "    RHS       LIM1      2.0        LIM2      3.0\n    RHS       COST      10.0",
    )
    val solution = solve(withConstant)
    assertEquals(solution.status, SolveStatus.Optimal, s"$solution")
    assertEqualsDouble(solution.objectiveValue, 2.0 - 10.0, 1e-6)
  }

  test("RANGES on a G row extends upwards from the right-hand side") {
    // 2 <= x <= 2 + |3| = 5, minimising x gives 2; maximise by negating.
    val mps =
      """NAME          RG
        |ROWS
        | N  COST
        | G  R1
        |COLUMNS
        |    X         COST      -1.0       R1        1.0
        |RHS
        |    RHS       R1        2.0
        |RANGES
        |    RNG       R1        3.0
        |ENDATA
        |""".stripMargin
    val solution = solve(mps)
    assertEquals(solution.status, SolveStatus.Optimal, s"$solution")
    // min -x subject to 2 <= x <= 5 -> x = 5
    assertEqualsDouble(solution.objectiveValue, -5.0, 1e-6)
  }

  test("RANGES on an L row extends downwards from the right-hand side") {
    // x <= 5 with range 3 gives 2 <= x <= 5; minimising x gives 2.
    val mps =
      """NAME          RL
        |ROWS
        | N  COST
        | L  R1
        |COLUMNS
        |    X         COST      1.0        R1        1.0
        |RHS
        |    RHS       R1        5.0
        |RANGES
        |    RNG       R1        3.0
        |BOUNDS
        | FR BND       X
        |ENDATA
        |""".stripMargin
    val solution = solve(mps)
    assertEqualsDouble(solution.objectiveValue, 2.0, 1e-6)
  }

  test("RANGES on an E row takes its direction from the sign of the range") {
    // This is the only place in MPS where a sign carries this meaning, so both
    // directions are pinned.
    def optimum(range: String, cost: Double): Double =
      val mps =
        s"""NAME          RE
           |ROWS
           | N  COST
           | E  R1
           |COLUMNS
           |    X         COST      $cost       R1        1.0
           |RHS
           |    RHS       R1        10.0
           |RANGES
           |    RNG       R1        $range
           |BOUNDS
           | FR BND       X
           |ENDATA
           |""".stripMargin
      val s = Pdhg.solve(MpsReader.fromString(mps).problem, params)
      assertEquals(s.status, SolveStatus.Optimal, s"$s")
      s.objectiveValue

    // Positive range: 10 <= x <= 12.
    assertEqualsDouble(optimum("2.0", 1.0), 10.0, 1e-6)
    assertEqualsDouble(optimum("2.0", -1.0), -12.0, 1e-6)
    // Negative range: 8 <= x <= 10.
    assertEqualsDouble(optimum("-2.0", 1.0), 8.0, 1e-6)
    assertEqualsDouble(optimum("-2.0", -1.0), -10.0, 1e-6)
  }

  private def boundsOf(bounds: String): (Double, Double) =
    val mps =
      s"""NAME          BND
         |ROWS
         | N  COST
         | G  R1
         |COLUMNS
         |    X         COST      1.0        R1        1.0
         |RHS
         |    RHS       R1        -1000.0
         |BOUNDS
         |$bounds
         |ENDATA
         |""".stripMargin
    val p = MpsReader.fromString(mps).problem
    (p.variableLower(0), p.variableUpper(0))

  test("bound types map to the intervals they are supposed to") {
    assertEquals(boundsOf(" UP BND       X         4.0"), (0.0, 4.0))
    assertEquals(boundsOf(" LO BND       X         -2.0"), (-2.0, Double.PositiveInfinity))
    assertEquals(boundsOf(" FX BND       X         7.0"), (7.0, 7.0))
    assertEquals(boundsOf(" FR BND       X"), (Double.NegativeInfinity, Double.PositiveInfinity))
    assertEquals(boundsOf(" MI BND       X"), (Double.NegativeInfinity, Double.PositiveInfinity))
    assertEquals(boundsOf(" PL BND       X"), (0.0, Double.PositiveInfinity))
    assertEquals(boundsOf(" BV BND       X"), (0.0, 1.0))
  }

  test("a valueless bound type tolerates an ignored value field") {
    // Writers that emit a value on FR/MI/PL/BV are not rare. Reading the column
    // name off the last token would invent a variable named "0.0" and leave the
    // real one at its defaults -- a different feasible region, solved cleanly to
    // the wrong answer.
    assertEquals(boundsOf(" MI BND       X         0.0"), (Double.NegativeInfinity, Double.PositiveInfinity))
    assertEquals(boundsOf(" FR BND       X         0.0"), (Double.NegativeInfinity, Double.PositiveInfinity))
  }

  test("a BOUNDS entry for a column that never appeared is rejected") {
    // Unknown rows were already rejected; unknown columns used to be invented
    // on demand, which is what made the failure above silent.
    intercept[MpsParseException] {
      MpsReader.fromString(
        "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\nBOUNDS\n UP BND  NOSUCHCOL  4.0\nENDATA\n"
      )
    }
  }

  test("a valueless bound resolves the column with the set name omitted") {
    // ` MI X 0.0` -- no bound-set name, but an ignored value present. Position
    // alone cannot tell this from ` MI BND X`, so the column is identified by
    // membership in COLUMNS.
    assertEquals(boundsOf(" MI X         0.0"), (Double.NegativeInfinity, Double.PositiveInfinity))
    assertEquals(boundsOf(" FR X"), (Double.NegativeInfinity, Double.PositiveInfinity))
  }

  test("a valueless bound's ignored value names no column, even when a column has that name") {
    // Columns "0" and "7": ` MI BND 7 0` frees 7, whose ignored value happens to be "0".
    // Taking the last token naming a column freed column 0 instead.
    val text = (bound: String) =>
      "ROWS\n N  C\n G  R1\nCOLUMNS\n    0    R1   1.0\n    7    R1   1.0\n" +
        s"BOUNDS\n$bound\nENDATA\n"
    val mi = MpsReader.fromString(text(" MI BND  7  0")).problem
    assertEquals(mi.variableLower(1), Double.NegativeInfinity, "7 freed below")
    assertEquals(mi.variableLower(0), 0.0, "0 left at its default")
    val miNoSet = MpsReader.fromString(text(" MI 7  0")).problem
    assertEquals(miNoSet.variableLower(1), Double.NegativeInfinity, "no set name: 7 freed below")
    // Columns "1" and "17": ` BV BND 17 1` makes 17 binary, not 1.
    val bvText = "ROWS\n N  C\n G  R1\nCOLUMNS\n    1    R1   1.0\n    17   R1   1.0\n" +
      "BOUNDS\n BV BND  17  1\nENDATA\n"
    val bv = MpsReader.fromString(bvText)
    assertEquals(bv.integerColumns, Set(1), "17 (index 1) is the binary column")
    assertEquals(bv.problem.variableUpper(1), 1.0)
    assertEquals(bv.problem.variableUpper(0), Double.PositiveInfinity)
  }

  test("what counts as an ignored value is plain decimal, the same in every reader") {
    // `FR X INF` with columns X and INF, and `FR X 1D` with columns X and 1D: the last field
    // names a column and is not a plain decimal number, so it is the column. Each language's
    // own number parser disagreed here (Java reads `1D`, Rust and C++ read `INF`).
    for name <- Seq("INF", "1D", "nan", "0x1p3") do
      val p = MpsReader.fromString(
        s"ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    $name    R1   1.0\nBOUNDS\n FR X  $name\nENDATA\n"
      ).problem
      assertEquals(p.variableLower(1), Double.NegativeInfinity, s"$name is the column freed")
      assertEquals(p.variableLower(0), 0.0, s"X is the set name, with $name")
    // A plain decimal last field is the ignored value, and a numeric column can still be named.
    val q = MpsReader.fromString(
      "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    7    R1   1.0\nBOUNDS\n FR X  -1.5e3\n FR BND  7\nENDATA\n"
    ).problem
    assertEquals(q.variableLower(0), Double.NegativeInfinity, "FR X -1.5e3 frees X")
    assertEquals(q.variableLower(1), Double.NegativeInfinity, "FR BND 7 frees 7")
  }

  test("a bound that takes a value names its column in the field before the value") {
    // ` UP X Z 5.0` with columns X and Y: Z is the column field and names nothing, so the line
    // is rejected rather than bounding the set-name column X.
    intercept[MpsParseException] {
      MpsReader.fromString(
        "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    Y    R1   1.0\n" +
          "BOUNDS\n UP X  Z  5.0\nENDATA\n"
      )
    }
  }

  test("a bound-set name that equals a column's names the set, not the column") {
    // With columns X and Y, `UP X Y 5.0` is set X, column Y. Taking the first token that names a
    // column gave X the bound and left Y at its defaults.
    val text = (set: String) =>
      "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    Y    R1   1.0\n" +
        s"BOUNDS\n UP $set  Y  5.0\n FR $set  X\nENDATA\n"
    Seq("X", "Y", "BND").foreach { set =>
      val p = MpsReader.fromString(text(set)).problem
      assertEquals(p.variableUpper(1), 5.0, s"set $set: Y's upper bound")
      assertEquals(p.variableLower(0), Double.NegativeInfinity, s"set $set: X freed")
      assertEquals(p.variableUpper(0), Double.PositiveInfinity, s"set $set: X's upper bound untouched")
    }
  }

  test("a BOUNDS line carrying two entries is rejected, not misassigned") {
    // Taking the value from the last token would give X the bound meant for the
    // second entry and drop that entry entirely -- a different feasible region.
    intercept[MpsParseException] {
      MpsReader.fromString(
        "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    Y    R1   1.0\n" +
          "BOUNDS\n UP BND  X  4.0  Y  5.0\nENDATA\n"
      )
    }
  }

  test("MI leaves the upper bound alone rather than forcing it to zero") {
    // Older readers set the upper bound to zero here. The difference is
    // invisible until an instance relies on it.
    assertEquals(boundsOf(" MI BND       X\n UP BND2      X         5.0"), (Double.NegativeInfinity, 5.0))
  }

  test("a negative UP bound drives an implicit lower bound to negative infinity") {
    // Without this the domain would be the empty interval [0, -3].
    assertEquals(boundsOf(" UP BND       X         -3.0"), (Double.NegativeInfinity, -3.0))
  }

  test("an explicit lower bound survives a later negative UP bound") {
    assertEquals(boundsOf(" LO BND       X         -9.0\n UP BND       X         -3.0"), (-9.0, -3.0))
  }

  test("integer markers are recorded rather than silently relaxed") {
    val mps =
      """NAME          INT
        |ROWS
        | N  COST
        | G  R1
        |COLUMNS
        |    MARKER                 'MARKER'                 'INTORG'
        |    X         COST      1.0        R1        1.0
        |    MARKER                 'MARKER'                 'INTEND'
        |    Y         COST      1.0        R1        1.0
        |RHS
        |    RHS       R1        1.0
        |ENDATA
        |""".stripMargin
    val instance = MpsReader.fromString(mps)
    assert(instance.isMixedInteger, "the integer column was not recorded")
    assertEquals(instance.integerColumns, Set(0))
  }

  test("duplicate coefficients in the objective accumulate") {
    val mps =
      """NAME          DUP
        |ROWS
        | N  COST
        | G  R1
        |COLUMNS
        |    X         COST      1.0
        |    X         COST      2.0        R1        1.0
        |RHS
        |    RHS       R1        5.0
        |ENDATA
        |""".stripMargin
    val solution = solve(mps)
    // Cost is 1 + 2 = 3 per unit, x driven to 5 by the row.
    assertEqualsDouble(solution.objectiveValue, 15.0, 1e-6)
  }

  test("an infeasible instance is still parsed and then reported infeasible") {
    val mps =
      """NAME          INFEAS
        |ROWS
        | N  COST
        | G  R1
        | L  R2
        |COLUMNS
        |    X         COST      1.0        R1        1.0
        |    X         R2        1.0
        |RHS
        |    RHS       R1        5.0        R2        1.0
        |BOUNDS
        | FR BND       X
        |ENDATA
        |""".stripMargin
    val solution = solve(mps)
    assertEquals(solution.status, SolveStatus.PrimalInfeasible, s"$solution")
  }

  test("malformed input is rejected with a message naming the problem") {
    intercept[MpsParseException](MpsReader.fromString("ROWS\n X  BAD\nENDATA\n"))
    intercept[MpsParseException](MpsReader.fromString("ROWS\n G  R1\nENDATA\n")) // no objective
    intercept[MpsParseException] {
      MpsReader.fromString("ROWS\n N  C\n G  R1\nCOLUMNS\n    X    NOSUCHROW   1.0\nENDATA\n")
    }
    intercept[MpsParseException] {
      MpsReader.fromString("ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   notanumber\nENDATA\n")
    }
  }

  test("OBJSENSE MAX is rejected rather than silently minimised") {
    val mps = "OBJSENSE\n    MAX\nROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\nENDATA\n"
    intercept[MpsParseException](MpsReader.fromString(mps))
  }

  private def mps(columns: String, rhs: String, bounds: String): String =
    s"ROWS\n N  C\n G  R1\nCOLUMNS\n${columns}RHS\n${rhs}BOUNDS\n${bounds}ENDATA\n"

  test("an MPS entry listed twice whose sum overflows is an error") {
    val e = intercept[MpsParseException] {
      MpsReader.fromString(mps("    X    R1   1e308\n    X    R1   1e308\n", "", ""))
    }
    assert(e.getMessage.contains("not finite"), e.getMessage)
    // A sum that stays finite is still merged.
    val ok = MpsReader.fromString(mps("    X    R1   1.0\n    X    R1   2.0\n", "", ""))
    assertEquals(ok.problem.constraintMatrix.values.toSeq, Seq(3.0))
  }

  test("an MPS number past the double range reads as infinity or zero") {
    // An infinite bound is a bound left open; a coefficient too small to hold is zero.
    val p = MpsReader
      .fromString(
        mps(
          "    X    R1   1.0\n    Y    R1   1e-400\n    Y    C    1.0\n",
          "    RHS  R1   1.0\n",
          " UP BND  X  1e400\n LO BND  Y  -1e400\n",
        )
      )
      .problem
    assertEquals(p.variableUpper.toSeq, Seq(Double.PositiveInfinity, Double.PositiveInfinity))
    assertEquals(p.variableLower.toSeq, Seq(0.0, Double.NegativeInfinity))
    assertEquals(p.constraintMatrix.colIndices.toSeq, Seq(0))
    assertEquals(p.constraintMatrix.values.toSeq, Seq(1.0))
  }

  test("which tokens are numbers is the same in the three readers") {
    // The Rust and C++ tests of the same name have the same tokens. Each used to leave this
    // to its language's parser: Java's refused `inf` and took `1D` and `0x1p3`.
    def read(bounds: String) = MpsReader.fromString(mps("    X    R1   1.0\n", "", bounds)).problem
    for token <- Seq("inf", "Inf", "INF", "infinity", "Infinity", "INFINITY") do
      for up <- Seq(token, s"+$token") do
        val p = read(s" UP BND  X  5\n UP BND  X  $up\n")
        assertEquals(p.variableUpper(0), Double.PositiveInfinity, up)
      val p = read(s" LO BND  X  -$token\n")
      assertEquals(p.variableLower(0), Double.NegativeInfinity, s"-$token")
    for (token, value) <- Seq("7" -> 7.0, "+7." -> 7.0, ".5" -> 0.5, "1E+2" -> 100.0, "-0.25e1" -> -2.5) do
      assertEquals(read(s" UP BND  X  $token\n").variableUpper(0), value, token)
    for token <- Seq("nan", "NaN", "NAN", "+nan", "-NaN") do
      val e = intercept[MpsParseException](read(s" UP BND  X  $token\n"))
      assert(e.getMessage.contains("not finite"), s"$token: ${e.getMessage}")
    for token <- Seq(
        "1D", "1d", "2.5f", "2.5F", "0x10", "0x1p3", "infin", "infinite", "inf.", "+-inf", "--1",
        "nan(1)", ".", "+", "e5", "1e", "1e+", "1_000", "1,5",
        // A dotless i, which Java's equalsIgnoreCase takes for an i, and an Arabic-Indic one.
        "\u0131nf", "\u0661",
      )
    do
      val e = intercept[MpsParseException](read(s" UP BND  X  $token\n"))
      assert(e.getMessage.contains(s"'$token' is not a number"), s"$token: ${e.getMessage}")
  }

  test("an MPS value that is not finite where one is needed is an error") {
    val x = "    X    R1   1.0\n"
    val cases = Seq(
      mps("    X    R1   1e400\n", "", "")       -> "row 'R1'",
      mps("    X    C    1e400\n", "", "")       -> "objective",
      mps(x, "    RHS  R1   1e400\n", "")        -> "right-hand side",
      mps(x, "    RHS  C    1e400\n", "")        -> "objective",
      mps(x, "", " FX BND  X  1e400\n")          -> "bound",
      mps(x, "", " LO BND  X  1e400\n")          -> "bound",
      mps(x, "", " UP BND  X  -1e400\n")         -> "bound",
      mps(x, "", " UP BND  X  NaN\n")            -> "bound",
      s"ROWS\n N  C\n G  R1\nCOLUMNS\n${x}RANGES\n    RNG  R1   NaN\nENDATA\n" -> "range",
    )
    cases.foreach { (text, want) =>
      val e = intercept[MpsParseException](MpsReader.fromString(text))
      assert(e.getMessage.contains(want) && e.getMessage.contains("not finite"), s"${e.getMessage} should mention $want")
    }
  }

