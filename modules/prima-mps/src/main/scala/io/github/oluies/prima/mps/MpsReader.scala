package io.github.oluies.prima
package mps

import scala.collection.mutable
import scala.io.Source
import scala.util.Using

/** A problem read from an MPS file, with the names kept.
  *
  * Names are not needed to solve anything, but a corpus instance that
  * disagrees with its published optimum is far easier to investigate when the
  * offending row can be named.
  */
final case class MpsInstance(
    name: String,
    problem: LpProblem,
    translation: RowTranslation,
    rowNames: IndexedSeq[String],
    columnNames: IndexedSeq[String],
    integerColumns: Set[Int],
):
  /** MPS can express integer variables, which this solver cannot yet handle.
    * Callers should check rather than silently solve the relaxation.
    */
  def isMixedInteger: Boolean = integerColumns.nonEmpty

  def columnIndex(name: String): Option[Int] = columnNames.indexOf(name) match
    case -1 => None
    case i  => Some(i)

final class MpsParseException(message: String) extends RuntimeException(message)

/** A reader for the MPS format, covering the linear-programming subset.
  *
  * MPS is old, loosely specified, and full of conventions that differ between
  * implementations. Every such choice below is spelled out rather than left to
  * the reader of the code, because a silently different convention does not
  * produce a parse error — it produces a different LP that solves cleanly to
  * the wrong answer, which is the worst possible failure for a test corpus.
  *
  * Deliberate decisions:
  *
  *   - '''Tokens are whitespace-separated''', not read from fixed columns. The
  *     specification puts fields at columns 2-3, 5-12, 15-22 and so on, which
  *     matters only for names containing spaces. No Netlib instance has one,
  *     and free-format files are common enough that column-based parsing would
  *     reject files every other reader accepts.
  *   - '''The first `N` row is the objective'''; later `N` rows are free rows
  *     and are dropped. They constrain nothing, and passing them on would
  *     produce rows unbounded on both sides.
  *   - '''An `RHS` entry on the objective row is negated''' to give the
  *     objective constant. This is the usual convention and the one Netlib
  *     assumes, but it is not universal — some writers mean it unnegated.
  *   - '''`MI` sets only the lower bound''' to negative infinity, leaving the
  *     upper bound alone. Some older readers also force the upper bound to
  *     zero.
  *   - '''A negative `UP` bound on a variable still at its default lower bound
  *     of zero also drives the lower bound to negative infinity.''' Without
  *     this the variable would have an empty domain. The rule is widely
  *     implemented and surprising enough to be worth naming.
  */
object MpsReader:

  private enum Sense:
    case Less, Greater, Equal

  private final class RowSpec(val name: String, val sense: Sense):
    var rhs: Double             = 0.0
    var range: Option[Double]   = None
    val entries                 = mutable.ArrayBuffer.empty[(Int, Double)]

  private final class ColSpec(val name: String, val index: Int):
    var lower: Double      = 0.0
    var upper: Double      = Double.PositiveInfinity
    var objective: Double  = 0.0
    var isInteger: Boolean = false
    // Whether a bound entry set the lower bound, as opposed to it still being
    // the implicit zero. The negative-UP rule below depends on the difference.
    var lowerExplicit: Boolean = false

  def fromFile(path: java.nio.file.Path): MpsInstance =
    Using.resource(Source.fromFile(path.toFile))(s => fromLines(s.getLines(), path.getFileName.toString))

  def fromString(content: String, fallbackName: String = "inline"): MpsInstance =
    fromLines(content.linesIterator, fallbackName)

  def fromLines(lines: Iterator[String], fallbackName: String): MpsInstance =
    var problemName   = fallbackName
    var objectiveName = ""
    var objConstant   = 0.0
    var section       = ""
    var integerBlock  = false

    val rows        = mutable.LinkedHashMap.empty[String, RowSpec]
    val cols        = mutable.LinkedHashMap.empty[String, ColSpec]
    val freeRows    = mutable.Set.empty[String]

    def column(name: String): ColSpec =
      cols.getOrElseUpdate(name, new ColSpec(name, cols.size))

    def requireRow(name: String, context: String): Option[RowSpec] =
      if freeRows.contains(name) then None
      else if name == objectiveName then None
      else
        rows.get(name) match
          case Some(r) => Some(r)
          case None    => throw MpsParseException(s"$context refers to unknown row '$name'")

    lines.foreach { rawLine =>
      // A line is a comment if it starts with `*`, and blank lines are ignored.
      val line = rawLine.replace('\t', ' ')
      if line.trim.nonEmpty && !line.startsWith("*") then
        val isHeader = !line.startsWith(" ")
        val tokens   = line.trim.split("\\s+").toIndexedSeq

        if isHeader then
          section = tokens.head.toUpperCase
          section match
            case "NAME"     => if tokens.length > 1 then problemName = tokens(1)
            case "OBJSENSE" =>
              // The sense may sit on the header line or on an indented line
              // below it; both forms occur in the wild. Only `MAX` changes
              // anything, and it is rejected rather than silently solved with
              // the wrong sign.
              if tokens.length > 1 then checkObjSense(tokens(1))
            case _ => ()
        else
          section match
            case "ROWS" =>
              if tokens.length < 2 then throw MpsParseException(s"malformed ROWS entry: '$line'")
              val kind = tokens(0).toUpperCase
              val name = tokens(1)
              kind match
                case "N" =>
                  // First N row is the objective; the rest are free rows that
                  // constrain nothing.
                  if objectiveName.isEmpty then objectiveName = name else freeRows += name
                case "L" => rows(name) = new RowSpec(name, Sense.Less)
                case "G" => rows(name) = new RowSpec(name, Sense.Greater)
                case "E" => rows(name) = new RowSpec(name, Sense.Equal)
                case other => throw MpsParseException(s"unknown row type '$other' for row '$name'")

            case "COLUMNS" =>
              if tokens.contains("'MARKER'") then
                // Integrality markers bracket integer columns.
                if tokens.exists(_.equalsIgnoreCase("'INTORG'")) then integerBlock = true
                else if tokens.exists(_.equalsIgnoreCase("'INTEND'")) then integerBlock = false
              else
                if tokens.length < 3 then throw MpsParseException(s"malformed COLUMNS entry: '$line'")
                val col = column(tokens(0))
                if integerBlock then col.isInteger = true
                pairs(tokens.tail, line, "COLUMNS").foreach { (rowName, value) =>
                  if rowName == objectiveName then col.objective += value
                  else if !freeRows.contains(rowName) then
                    requireRow(rowName, "COLUMNS").foreach(_.entries += ((col.index, value)))
                }

            case "RHS" =>
              // The leading set name is optional. Entries are (row, value)
              // pairs, so an odd token count means a name is present and an
              // even one means it is not.
              val fields = dropSetName(tokens)
              pairs(fields, line, "RHS").foreach { (rowName, value) =>
                if rowName == objectiveName then objConstant = -value
                else if !freeRows.contains(rowName) then
                  requireRow(rowName, "RHS").foreach(_.rhs = value)
              }

            case "RANGES" =>
              val fields = dropSetName(tokens)
              pairs(fields, line, "RANGES").foreach { (rowName, value) =>
                requireRow(rowName, "RANGES").foreach(_.range = Some(value))
              }

            case "BOUNDS" =>
              if tokens.length < 2 then throw MpsParseException(s"malformed BOUNDS entry: '$line'")
              val kind = tokens(0).toUpperCase
              // `FR`, `MI`, `PL` and `BV` carry no value — but writers that emit
              // an ignored one anyway are not rare, and taking the last token as
              // the column name then invents a variable called "0.0" and leaves
              // the real one at its defaults. That is a different feasible
              // region solved cleanly to the wrong answer, so the name is read
              // from its field position instead.
              val valueless = Set("FR", "MI", "PL", "BV")

              // The bound-set name is optional, and the valueless kinds may still
              // carry an ignored value, so the column's field depends on the kind and
              // the field count:
              //   - a kind that takes a value has it last, and the column just before
              //     it: `UP X 5` or `UP BND X 5`;
              //   - a valueless kind with four fields is `FR BND X 0`, the column
              //     third; with two, `FR X`;
              //   - with three, `FR BND X` and `FR X 0` both occur. The last field is
              //     the column when it names one and is not a plain decimal number
              //     (`isPlainDecimal`), the ignored value otherwise.
              // Column names can be anything, numbers included, so membership alone
              // (first or last match) misplaced `MI BND 7 0` with a column called "0",
              // and a set name equal to a column's took that column's bound.
              val candidates: IndexedSeq[String] =
                if !valueless.contains(kind) then
                  if tokens.length < 3 then
                    throw MpsParseException(s"BOUNDS entry has no value: '$line'")
                  IndexedSeq(tokens(tokens.length - 2))
                else tokens.length match
                  case 2 => IndexedSeq(tokens(1))
                  case 3 =>
                    val last = tokens(2)
                    if cols.contains(last) && !isPlainDecimal(last) then IndexedSeq(last)
                    else IndexedSeq(tokens(1), last)
                  case _ => IndexedSeq(tokens(2))
              val colName = candidates.find(cols.contains).getOrElse {
                // Unknown columns used to be invented on demand, unlike unknown
                // rows which are rejected. That asymmetry is what made a
                // misresolved name silent rather than loud.
                throw MpsParseException(
                  s"BOUNDS names no column declared in COLUMNS (tried ${candidates.mkString(", ")}) in: '$line'"
                )
              }

              // One entry per line. Four fields is the widest legitimate form for
              // either kind — type, set name, column, value — where the value is
              // ignored for the valueless types. Anything beyond that is a
              // second entry, which would otherwise take the value slot and
              // silently give this column the other entry's bound.
              if tokens.length > 4 then
                throw MpsParseException(
                  s"BOUNDS entry carries more fields than one bound uses: '$line'"
                )

              val col = column(colName)
              def value: Double =
                parseNumber(tokens.last, line)

              kind match
                case "UP" =>
                  col.upper = value
                  // A negative upper bound on a variable still at the default
                  // lower bound of zero would leave an empty domain, so the
                  // lower bound goes to negative infinity.
                  if value < 0.0 && !col.lowerExplicit then col.lower = Double.NegativeInfinity
                case "LO" =>
                  col.lower = value
                  col.lowerExplicit = true
                case "FX" =>
                  col.lower = value
                  col.upper = value
                  col.lowerExplicit = true
                case "FR" =>
                  col.lower = Double.NegativeInfinity
                  col.upper = Double.PositiveInfinity
                  col.lowerExplicit = true
                case "MI" =>
                  col.lower = Double.NegativeInfinity
                  col.lowerExplicit = true
                case "PL" => col.upper = Double.PositiveInfinity
                case "BV" =>
                  col.lower = 0.0
                  col.upper = 1.0
                  col.isInteger = true
                  col.lowerExplicit = true
                case "LI" =>
                  col.lower = value
                  col.isInteger = true
                  col.lowerExplicit = true
                case "UI" =>
                  col.upper = value
                  col.isInteger = true
                case other => throw MpsParseException(s"unknown bound type '$other' on '$colName'")

            // The indented continuation of an OBJSENSE header.
            case "OBJSENSE"    => checkObjSense(tokens.head)
            case "ENDATA" | "" => ()
            case other         => throw MpsParseException(s"unexpected data in section '$other'")
    }

    if objectiveName.isEmpty then throw MpsParseException("no objective row (an N row) was declared")

    build(problemName, objConstant, rows.values.toIndexedSeq, cols.values.toIndexedSeq)

  private def checkObjSense(token: String): Unit =
    val sense = token.toUpperCase
    if sense.startsWith("MAX") then
      throw MpsParseException("OBJSENSE MAX is not supported; the solver minimises")

  /** Drop the optional leading set name from an RHS or RANGES line.
    *
    * The name is present in most files and absent in some. Since the payload is
    * (row, value) pairs, parity settles it: an odd count carries a name.
    */
  private def dropSetName(tokens: IndexedSeq[String]): IndexedSeq[String] =
    if tokens.length % 2 == 1 then tokens.tail else tokens

  /** Split trailing tokens into (name, value) pairs. */
  private def pairs(fields: Seq[String], line: String, section: String): Seq[(String, Double)] =
    if fields.length % 2 != 0 then
      throw MpsParseException(s"$section entry has an unpaired field: '$line'")
    fields.grouped(2).map(p => (p(0), parseNumber(p(1), line))).toSeq

  /** Whether `token` is written as a plain decimal number: an optional sign, digits with an
    * optional point, and an optional exponent.
    *
    * Deliberately not this language's number parser. A BOUNDS line asks it to tell an ignored
    * value from a column name, and the Rust and C++ readers must give the same answer: Java
    * would read `1D` and `0x1p3` as numbers, Rust `inf` and `NAN`, and a model with a column so
    * named would then load as a different LP in each. The three implement this one grammar.
    */
  private[mps] def isPlainDecimal(token: String): Boolean =
    val n = token.length
    var i = 0
    def digits(): Int =
      val start = i
      while i < n && token.charAt(i) >= '0' && token.charAt(i) <= '9' do i += 1
      i - start
    if i < n && (token.charAt(i) == '+' || token.charAt(i) == '-') then i += 1
    var mantissa = digits()
    if i < n && token.charAt(i) == '.' then
      i += 1
      mantissa += digits()
    if mantissa == 0 then false
    else if i == n then true
    else if token.charAt(i) != 'e' && token.charAt(i) != 'E' then false
    else
      i += 1
      if i < n && (token.charAt(i) == '+' || token.charAt(i) == '-') then i += 1
      digits() > 0 && i == n

  /** A number: a plain decimal, or `inf`, `infinity` or `nan` in any case, each with an
    * optional sign.
    *
    * The Rust and C++ readers take the same tokens. Java's parser is asked only for a plain
    * decimal, since left to itself it refuses `inf`, which other programs write for an open
    * bound, and takes `1D` and `0x1p3`.
    */
  private def parseNumber(token: String, line: String): Double =
    if isPlainDecimal(token) then token.toDouble
    else
      val negative = token.startsWith("-")
      val word     = if negative || token.startsWith("+") then token.substring(1) else token
      // Letter by letter and in ASCII alone: `equalsIgnoreCase` takes a dotless i for an i.
      def is(name: String): Boolean =
        word.length == name.length && word.indices.forall { i =>
          val c = word.charAt(i)
          c == name.charAt(i) || (c >= 'A' && c <= 'Z' && c + 32 == name.charAt(i).toInt)
        }
      if is("inf") || is("infinity") then
        if negative then Double.NegativeInfinity else Double.PositiveInfinity
      else if is("nan") then Double.NaN
      else throw MpsParseException(s"'$token' is not a number, in: '$line'")

  /** The first column of a row whose coefficient is not finite, or whose coefficients, listed
    * more than once, sum to a value that is not.
    *
    * Summed in the order `SparseMatrix.fromTriplets` will sum them (a stable sort by column
    * keeps the order they were listed in), which refuses such a sum with a `require`; the
    * reader reports it as a parse error, with the names.
    */
  private def columnNotFinite(entries: collection.Seq[(Int, Double)]): Option[Int] =
    val sorted = entries.sortBy(_._1)
    var found  = Option.empty[Int]
    var k      = 0
    while k < sorted.length && found.isEmpty do
      val c   = sorted(k)._1
      var sum = sorted(k)._2
      var j   = k + 1
      while j < sorted.length && sorted(j)._1 == c do
        sum += sorted(j)._2
        j += 1
      if !sum.isFinite then found = Some(c)
      k = j
    found

  private def build(
      name: String,
      objectiveConstant: Double,
      rows: IndexedSeq[RowSpec],
      cols: IndexedSeq[ColSpec],
  ): MpsInstance =
    // A token past the double range reads as an infinity, as Java and Rust's `str::parse`
    // read it, and `NaN` is a token too. An infinite bound is a bound left open. Anywhere
    // else a value that is not finite is refused here, by name, in the three readers alike;
    // the builder would refuse some with an `IllegalArgumentException` that names an index.
    if !objectiveConstant.isFinite then
      throw MpsParseException("the objective's constant is not finite")
    val builder = LpProblem.builder(cols.length)
    builder.objectiveOffset(objectiveConstant)

    cols.foreach { c =>
      if !c.objective.isFinite then
        throw MpsParseException(s"column '${c.name}' has an objective coefficient that is not finite")
      builder.objectiveCoefficient(c.index, c.objective)
      if c.lower > c.upper then
        throw MpsParseException(s"column '${c.name}' has empty bounds [${c.lower}, ${c.upper}]")
      if c.lower.isNaN || c.upper.isNaN || c.lower.isPosInfinity || c.upper.isNegInfinity then
        throw MpsParseException(
          s"column '${c.name}' has a bound that is not finite where it has to be: [${c.lower}, ${c.upper}]"
        )
      builder.bounds(c.index, c.lower, c.upper)
    }

    rows.foreach { r =>
      if !r.rhs.isFinite then
        throw MpsParseException(s"row '${r.name}' has a right-hand side that is not finite")
      if r.range.exists(_.isNaN) then
        throw MpsParseException(s"row '${r.name}' has a range that is not finite")
      columnNotFinite(r.entries).foreach { c =>
        throw MpsParseException(
          s"row '${r.name}' has a coefficient on column '${cols(c).name}' that is not finite"
        )
      }
      val (lo, hi) = bracket(r)
      builder.constraint(r.entries.toSeq, lo, hi)
    }

    val (problem, translation) = builder.build()
    MpsInstance(
      name = name,
      problem = problem,
      translation = translation,
      rowNames = rows.map(_.name),
      columnNames = cols.map(_.name),
      integerColumns = cols.filter(_.isInteger).map(_.index).toSet,
    )

  /** Turn a row's sense, right-hand side and optional range into two-sided
    * bounds.
    *
    * The RANGES semantics are the least intuitive part of the format and differ
    * by row type. For `G` the range extends upwards from the right-hand side,
    * for `L` downwards, and for `E` the direction is taken from the '''sign of
    * the range value''' — which is the only place in MPS where a sign carries
    * that meaning.
    */
  private def bracket(r: RowSpec): (Double, Double) =
    r.range match
      case None =>
        r.sense match
          case Sense.Less    => (Double.NegativeInfinity, r.rhs)
          case Sense.Greater => (r.rhs, Double.PositiveInfinity)
          case Sense.Equal   => (r.rhs, r.rhs)
      case Some(range) =>
        val width = math.abs(range)
        r.sense match
          case Sense.Greater => (r.rhs, r.rhs + width)
          case Sense.Less    => (r.rhs - width, r.rhs)
          case Sense.Equal   => if range >= 0.0 then (r.rhs, r.rhs + width) else (r.rhs - width, r.rhs)

end MpsReader
