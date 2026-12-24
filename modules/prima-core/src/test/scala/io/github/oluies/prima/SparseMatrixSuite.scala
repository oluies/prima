package io.github.oluies.prima

class SparseMatrixSuite extends munit.FunSuite:

  test("triplets are canonicalised: sorted, duplicates summed, zeros dropped") {
    val m = SparseMatrix.fromTriplets(
      2,
      3,
      Seq((1, 2, 5.0), (0, 1, 2.0), (0, 1, 3.0), (1, 0, 1.0), (0, 0, 4.0), (0, 0, -4.0)),
    )
    // (0,0) cancelled to zero and must not be stored; (0,1) summed to 5.
    assertEquals(m.nnz, 3)
    assertEquals(m.colIndices.toList, List(1, 0, 2))
    assertEquals(m.values.toList, List(5.0, 1.0, 5.0))
    assertEquals(m(0, 1), 5.0)
    assertEquals(m(0, 0), 0.0)
    assertEquals(m(1, 2), 5.0)
  }

  test("rows may be empty and still index correctly") {
    val m = SparseMatrix.fromTriplets(3, 2, Seq((0, 0, 1.0), (2, 1, 2.0)))
    assertEquals(m.rowPtr.toList, List(0, 1, 1, 2))
    assertEquals(m.multiply(IArray(3.0, 4.0)).toList, List(3.0, 0.0, 8.0))
  }

  test("transpose round-trips and matches the dense transpose") {
    val m = SparseMatrix.fromDense(
      Seq(Seq(1.0, 0.0, 2.0), Seq(0.0, 3.0, 0.0), Seq(4.0, 5.0, 6.0)),
      cols = 3,
    )
    val t = m.transpose
    assertEquals(t.rows, 3)
    assertEquals(t.cols, 3)
    for r <- 0 until 3; c <- 0 until 3 do assertEquals(t(c, r), m(r, c), s"($r,$c)")
    val back = t.transpose
    assertEquals(back.values.toList, m.values.toList)
    assertEquals(back.colIndices.toList, m.colIndices.toList)
  }

  test("transpose of a non-square matrix keeps column indices ascending") {
    val m = SparseMatrix.fromTriplets(2, 4, Seq((0, 3, 1.0), (0, 1, 2.0), (1, 0, 3.0), (1, 3, 4.0)))
    val t = m.transpose
    assertEquals(t.rows, 4)
    assertEquals(t.cols, 2)
    for r <- 0 until t.rows do
      val slice = (t.rowPtr(r) until t.rowPtr(r + 1)).map(t.colIndices.apply)
      assertEquals(slice, slice.sorted, s"row $r of the transpose is unsorted")
  }

  test("multiply agrees with the dense product") {
    val dense = Seq(Seq(1.0, 2.0, 0.0), Seq(0.0, -1.0, 3.0))
    val m     = SparseMatrix.fromDense(dense, cols = 3)
    val x     = IArray(2.0, 3.0, 4.0)
    val expected = dense.map(row => row.zip(x.toList).map(_ * _).sum)
    assertEquals(m.multiply(x).toList, expected)
  }

  test("vstack concatenates rows and preserves each block") {
    val a = SparseMatrix.fromDense(Seq(Seq(1.0, 2.0)), cols = 2)
    val b = SparseMatrix.fromDense(Seq(Seq(0.0, 3.0), Seq(4.0, 0.0)), cols = 2)
    val s = SparseMatrix.vstack(Seq(a, b))
    assertEquals(s.rows, 3)
    assertEquals(s.nnz, 4)
    assertEquals(s.toDense.map(_.toList).toList, List(List(1.0, 2.0), List(0.0, 3.0), List(4.0, 0.0)))
  }

  test("vstack handles an empty block in the middle") {
    val a = SparseMatrix.fromDense(Seq(Seq(1.0, 2.0)), cols = 2)
    val s = SparseMatrix.vstack(Seq(a, SparseMatrix.zeros(2, 2), a))
    assertEquals(s.rows, 4)
    assertEquals(s.nnz, 4)
    assertEquals(s.multiply(IArray(1.0, 1.0)).toList, List(3.0, 0.0, 0.0, 3.0))
  }

  test("norms") {
    val m = SparseMatrix.fromDense(Seq(Seq(1.0, -2.0), Seq(3.0, 0.0)), cols = 2)
    assertEquals(m.maxAbs, 3.0)
    assertEquals(m.normInf, 3.0) // row 0 sums to 3, row 1 to 3
    assertEqualsDouble(m.normFrobenius, math.sqrt(14.0), 1e-12)
  }

  test("spectralNormBound is an upper bound, including where normInf is not") {
    // Diagonal: largest singular value is the largest |entry|, and both induced
    // norms agree with it.
    val diagonal = SparseMatrix.fromTriplets(3, 3, Seq((0, 0, 2.0), (1, 1, -7.0), (2, 2, 3.0)))
    assertEqualsDouble(diagonal.norm1, 7.0, 1e-12)
    assertEqualsDouble(diagonal.normInf, 7.0, 1e-12)
    assert(diagonal.spectralNormBound >= 7.0 - 1e-12)

    // A column of ones is the counterexample to using normInf alone: its
    // spectral norm is sqrt(m) while every row sums to 1.
    val m      = 25
    val column = SparseMatrix.fromTriplets(m, 1, (0 until m).map(r => (r, 0, 1.0)))
    assertEqualsDouble(column.normInf, 1.0, 1e-12)
    assertEqualsDouble(column.norm1, m.toDouble, 1e-12)
    assertEqualsDouble(column.spectralNormBound, math.sqrt(m.toDouble), 1e-12)
    assert(column.spectralNormBound > column.normInf)
  }

  test("non-finite entries are rejected at construction") {
    // An infinite entry survives arithmetic but turns a scaling factor into
    // zero, surfacing much later as a NaN variable bound.
    intercept[IllegalArgumentException] {
      SparseMatrix.fromTriplets(1, 1, Seq((0, 0, Double.PositiveInfinity)))
    }
    intercept[IllegalArgumentException] {
      SparseMatrix.fromTriplets(1, 1, Seq((0, 0, Double.NaN)))
    }
  }

  test("scaledBy applies row and column diagonals") {
    val m      = SparseMatrix.fromDense(Seq(Seq(1.0, 2.0), Seq(3.0, 4.0)), cols = 2)
    val scaled = m.scaledBy(Array(2.0, 10.0), Array(1.0, 0.5))
    assertEquals(scaled.toDense.map(_.toList).toList, List(List(2.0, 2.0), List(30.0, 20.0)))
  }

  test("construction rejects out-of-range indices") {
    interceptMessage[IllegalArgumentException]("requirement failed: row index 2 out of range [0, 2)") {
      SparseMatrix.fromTriplets(2, 2, Seq((2, 0, 1.0)))
    }
  }

  test("duplicate entries whose sum overflows are rejected like an infinite entry") {
    intercept[IllegalArgumentException](SparseMatrix.fromTriplets(1, 1, Seq((0, 0, 1e308), (0, 0, 1e308))))
    // A finite sum of duplicates is still merged.
    assertEquals(SparseMatrix.fromTriplets(1, 1, Seq((0, 0, 1e308), (0, 0, -1e307)))(0, 0), 1e308 - 1e307)
  }

  // `fromRowGrouped` is `LpBuilder`'s way into a matrix without a tuple per entry. Its
  // contract is `fromTriplets`' answer, so that is what it is held to: the same arrays.

  private def sameArrays(actual: SparseMatrix, expected: SparseMatrix, hint: String): Unit =
    assertEquals(actual.rows, expected.rows, s"$hint: rows")
    assertEquals(actual.cols, expected.cols, s"$hint: cols")
    assertEquals(actual.rowPtr.toList, expected.rowPtr.toList, s"$hint: row pointers")
    assertEquals(actual.colIndices.toList, expected.colIndices.toList, s"$hint: column indices")
    assertEquals(
      actual.values.toList.map(java.lang.Double.doubleToRawLongBits),
      expected.values.toList.map(java.lang.Double.doubleToRawLongBits),
      s"$hint: values, to the bit",
    )

  /** `fromRowGrouped` on rows given as `(column, value)` lists, in exact-size arrays. */
  private def grouped(cols: Int, rows: Seq[Seq[(Int, Double)]]): SparseMatrix =
    val rowPtr = rows.scanLeft(0)(_ + _.length).toArray
    SparseMatrix.fromRowGrouped(rows.length, cols, rowPtr, rows.flatten.map(_._1).toArray, rows.flatten.map(_._2).toArray)

  private def viaTriplets(cols: Int, rows: Seq[Seq[(Int, Double)]]): SparseMatrix =
    SparseMatrix.fromTriplets(rows.length, cols, rows.zipWithIndex.flatMap((row, r) => row.map((c, v) => (r, c, v))))

  test("fromRowGrouped sorts each row by column, sums duplicates in the order given and drops zeros") {
    val rows = Seq(
      // Out of order, with a duplicate column whose terms do not associate: summed as
      // (0.1 + 0.2) + 0.3, which is not 0.1 + (0.2 + 0.3).
      Seq(3 -> 0.1, 0 -> 5.0, 3 -> 0.2, 1 -> -2.0, 3 -> 0.3),
      Seq.empty,
      // A duplicate that cancels exactly, an explicit zero, and a negative zero: all dropped.
      Seq(2 -> 1.5, 2 -> -1.5, 1 -> 0.0, 0 -> -0.0, 4 -> 7.0),
      // Already in order: the path that sorts nothing.
      Seq(0 -> 1.0, 1 -> 2.0, 1 -> 3.0, 4 -> 4.0),
    )
    val m = grouped(5, rows)
    sameArrays(m, viaTriplets(5, rows), "hand-written rows")
    assertEquals(m.rowPtr.toList, List(0, 3, 3, 4, 7))
    assertEquals(m.colIndices.toList, List(0, 1, 3, 4, 0, 1, 4))
    assertEquals(m.values.toList, List(5.0, -2.0, (0.1 + 0.2) + 0.3, 7.0, 1.0, 5.0, 4.0))
    assertNotEquals((0.1 + 0.2) + 0.3, 0.1 + (0.2 + 0.3), "the order of the sum has to matter for this to test it")
  }

  test("fromRowGrouped is fromTriplets on generated rows with repeats, cancellations and any order") {
    val random = new scala.util.Random(20261225L)
    (0 until 200).foreach { trial =>
      val cols = 1 + random.nextInt(12)
      val rows = Seq.fill(random.nextInt(9)) {
        Seq.fill(random.nextInt(3 * cols)) {
          // A few distinct magnitudes and both signs, so repeats of a column often cancel
          // exactly and often do not associate.
          val value = random.nextInt(6) match
            case 0 => 0.0
            case 1 => 0.1
            case 2 => -0.1
            case 3 => 1e16
            case 4 => -1e16
            case _ => random.nextDouble() - 0.5
          random.nextInt(cols) -> value
        }
      }
      sameArrays(grouped(cols, rows), viaTriplets(cols, rows), s"trial $trial")
    }
  }

  test("fromRowGrouped refuses what fromTriplets refuses, in the same words") {
    def message(body: => Any): String = intercept[IllegalArgumentException](body).getMessage
    val infinite = Seq(Seq(0 -> 1.0), Seq(1 -> 2.0, 0 -> Double.PositiveInfinity))
    assertEquals(message(grouped(2, infinite)), message(viaTriplets(2, infinite)))
    assertEquals(message(grouped(2, infinite)), "requirement failed: entry at (1, 0) is not finite: Infinity")
    val nan = Seq(Seq(1 -> Double.NaN))
    assertEquals(message(grouped(2, nan)), message(viaTriplets(2, nan)))
    val overflow = Seq(Seq.empty, Seq(1 -> 1e308, 0 -> 1.0, 1 -> 1e308))
    assertEquals(message(grouped(2, overflow)), message(viaTriplets(2, overflow)))
    assertEquals(
      message(grouped(2, overflow)),
      "requirement failed: entries at (1, 1) sum to a value that is not finite: Infinity",
    )
    val outOfRange = Seq(Seq(2 -> 1.0))
    assertEquals(message(grouped(2, outOfRange)), message(viaTriplets(2, outOfRange)))
    // An entry that is not finite is reported before a sum that overflows in an earlier row,
    // because every entry is checked before any are merged.
    val both = Seq(Seq(0 -> 1e308, 0 -> 1e308), Seq(0 -> Double.NaN))
    assertEquals(message(grouped(1, both)), message(viaTriplets(1, both)))
    assertEquals(message(grouped(1, both)), "requirement failed: entry at (1, 0) is not finite: NaN")
  }

  test("fromRowGrouped takes the arrays over when nothing is merged, and trims them when something is") {
    val cols   = Array(1, 0, 2)
    val values = Array(2.0, 1.0, 3.0)
    val kept   = SparseMatrix.fromRowGrouped(2, 3, Array(0, 2, 3), cols, values)
    assert(kept.colIndicesRaw eq cols, "the column array should have been taken over, not copied")
    assert(kept.valuesRaw eq values, "the value array should have been taken over, not copied")
    assertEquals(kept.toDense.map(_.toList).toList, List(List(1.0, 2.0, 0.0), List(0.0, 0.0, 3.0)))

    val merged = SparseMatrix.fromRowGrouped(1, 3, Array(0, 3), Array(1, 1, 2), Array(2.0, 1.0, 0.0))
    assertEquals(merged.nnz, 1)
    assertEquals(merged.colIndices.toList, List(1))
    assertEquals(merged.values.toList, List(3.0))
  }

  test("fromRowGrouped refuses row pointers that do not describe the entries") {
    intercept[IllegalArgumentException](SparseMatrix.fromRowGrouped(2, 2, Array(0, 1), Array(0), Array(1.0)))
    intercept[IllegalArgumentException](SparseMatrix.fromRowGrouped(1, 2, Array(0, 2), Array(0), Array(1.0)))
    intercept[IllegalArgumentException](SparseMatrix.fromRowGrouped(2, 2, Array(0, 2, 1), Array(0, 1), Array(1.0, 2.0)))
    intercept[IllegalArgumentException](SparseMatrix.fromRowGrouped(1, 2, Array(1, 1), Array(0), Array(1.0)))
  }
