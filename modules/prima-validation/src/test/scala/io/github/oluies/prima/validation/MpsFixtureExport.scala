package io.github.oluies.prima
package validation

import java.nio.file.{Files, Path, Paths}
import java.util.zip.GZIPInputStream

import scala.io.Source
import scala.util.Using

import io.github.oluies.prima.mps.MpsReader

/** Writes what Scala's MPS reader makes of each file, for other implementations to match.
  *
  * Not the parsed problem itself -- for demo12 that would be another copy of a CC BY dataset --
  * but its shape and checksums. The sums are weighted by position, so a parse that puts rows or
  * columns in a different order, or swaps a bound, gives different numbers even with the same
  * values. Here rather than in prima-mps because prima-mps's tests also compile to Scala.js,
  * which has neither the files nor gzip.
  *
  * {{{ sbt "primaValidation/Test/runMain io.github.oluies.prima.validation.MpsFixtureExport fixtures/mps <file.mps[.gz]>..." }}}
  */
object MpsFixtureExport:

  private def read(path: Path): LpProblem =
    val stream =
      if path.toString.endsWith(".gz") then GZIPInputStream(Files.newInputStream(path))
      else Files.newInputStream(path)
    Using.resource(Source.fromInputStream(stream, "UTF-8"))(s => MpsReader.fromLines(s.getLines(), path.getFileName.toString).problem)

  private def num(d: Double): String = if d.isFinite then d.toString else "null"

  def summary(name: String, p: LpProblem): String =
    val m = p.constraintMatrix
    var byRow, byCol, abs = 0.0
    var r = 0
    while r < p.numConstraints do
      var k = m.rowPtrRaw(r)
      while k < m.rowPtrRaw(r + 1) do
        val v = m.valuesRaw(k)
        byRow += v * (r + 1); byCol += v * (m.colIndicesRaw(k) + 1); abs += math.abs(v)
        k += 1
      r += 1
    def weighted(a: Array[Double]): Double =
      a.indices.foldLeft(0.0)((acc, i) => if a(i).isFinite then acc + a(i) * (i + 1) else acc)
    def finite(a: Array[Double]): Int = a.count(_.isFinite)
    s"""{
       |  "name": "$name",
       |  "rows": ${p.numConstraints},
       |  "cols": ${p.numVariables},
       |  "nnz": ${m.nnz},
       |  "num_equalities": ${p.numEqualities},
       |  "objective_offset": ${num(p.objectiveOffset)},
       |  "values_weighted_by_row": ${num(byRow)},
       |  "values_weighted_by_col": ${num(byCol)},
       |  "values_abs_sum": ${num(abs)},
       |  "objective_weighted": ${num(weighted(p.objectiveRaw))},
       |  "rhs_weighted": ${num(weighted(p.rhsRaw))},
       |  "lower_weighted": ${num(weighted(p.lowerRaw))},
       |  "upper_weighted": ${num(weighted(p.upperRaw))},
       |  "lower_finite": ${finite(p.lowerRaw)},
       |  "upper_finite": ${finite(p.upperRaw)}
       |}
       |""".stripMargin

  def main(args: Array[String]): Unit =
    val out = Paths.get(args.head)
    Files.createDirectories(out)
    args.tail.map(Paths.get(_)).foreach { path =>
      val name = path.getFileName.toString.stripSuffix(".gz").stripSuffix(".mps")
      Files.writeString(out.resolve(s"$name.summary.json"), summary(name, read(path)))
      println(s"wrote $name")
    }
