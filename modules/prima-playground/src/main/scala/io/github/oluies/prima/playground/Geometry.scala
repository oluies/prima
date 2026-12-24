package io.github.oluies.prima.playground

import io.github.oluies.prima.RowExpansion
import io.github.oluies.prima.mps.MpsInstance

final case class Pt(x: Double, y: Double)

/** `a·p >= b`, or `a·p = b` when `equality`. */
final case class Boundary(name: String, a1: Double, a2: Double, b: Double, equality: Boolean):
  def slack(p: Pt): Double = a1 * p.x + a2 * p.y - b
  def holds(p: Pt, tol: Double): Boolean =
    if equality then math.abs(slack(p)) <= tol else slack(p) >= -tol

final case class Box(xMin: Double, xMax: Double, yMin: Double, yMax: Double):
  def width: Double  = xMax - xMin
  def height: Double = yMax - yMin
  def corners: IndexedSeq[Pt] =
    IndexedSeq(Pt(xMin, yMin), Pt(xMax, yMin), Pt(xMax, yMax), Pt(xMin, yMax))
  def contains(p: Pt): Boolean = p.x >= xMin && p.x <= xMax && p.y >= yMin && p.y <= yMax

/** The feasible region of a two-variable model, for drawing.
  *
  * @param polygon the feasible set clipped to `view`, counter-clockwise; empty when the model
  *   is infeasible, two points when equalities cut it to a segment
  * @param boundaries one per constraint side and finite bound, named after its row
  */
final case class Plane(
    view: Box,
    polygon: IndexedSeq[Pt],
    boundaries: IndexedSeq[Boundary],
    /** The cost vector: the objective falls fastest along its negation. */
    cost: Pt,
):
  /** The integer points in view, each with whether it is feasible; `None` if there are too many. */
  def lattice(limit: Int = 1500): Option[IndexedSeq[(Pt, Boolean)]] =
    val xs = math.ceil(view.xMin).toLong to math.floor(view.xMax).toLong
    val ys = math.ceil(view.yMin).toLong to math.floor(view.yMax).toLong
    if xs.size.toLong * ys.size.toLong > limit then None
    else
      Some(for
        x <- xs.toIndexedSeq
        y <- ys
        p = Pt(x.toDouble, y.toDouble)
      yield (p, boundaries.forall(_.holds(p, 1e-9))))

object Geometry:

  /** The plane of a two-variable model, or `None` for any other size. `marks` are points the
    * view must include, such as the solution.
    */
  def plane(instance: MpsInstance, marks: Seq[Pt]): Option[Plane] =
    val p = instance.problem
    if p.numVariables != 2 then None
    else
      val bounds = boundariesOf(instance)
      val view   = viewFor(bounds, marks)
      Some(Plane(view, clip(view.corners, bounds), bounds, Pt(p.objective(0), p.objective(1))))

  def boundariesOf(instance: MpsInstance): IndexedSeq[Boundary] =
    val p   = instance.problem
    val m   = p.constraintMatrix
    val eqs = p.numEqualities
    // Each standard-form row back to the name of the model row it came from.
    val names = new Array[String](p.numConstraints)
    instance.rowNames.indices.foreach { r =>
      instance.translation.expansionOf(r) match
        case RowExpansion.Direct(s)       => names(s) = instance.rowNames(r)
        case RowExpansion.Negated(s)      => names(s) = instance.rowNames(r)
        case RowExpansion.Range(lo, hi) =>
          names(lo) = instance.rowNames(r)
          names(hi) = instance.rowNames(r)
    }
    val rows = (0 until p.numConstraints).map { s =>
      Boundary(Option(names(s)).getOrElse(s"row $s"), m(s, 0), m(s, 1), p.rhs(s), s < eqs)
    }
    val cols = instance.columnNames
    val bnds = (0 until 2).flatMap { j =>
      val (u1, u2) = if j == 0 then (1.0, 0.0) else (0.0, 1.0)
      val lo       = p.variableLower(j)
      val hi       = p.variableUpper(j)
      if lo.isFinite && hi.isFinite && lo == hi then Seq(Boundary(s"${cols(j)} fixed", u1, u2, lo, true))
      else
        Seq(
          Option.when(lo.isFinite)(Boundary(s"${cols(j)} >= ${Run.num(lo)}", u1, u2, lo, false)),
          Option.when(hi.isFinite)(Boundary(s"${cols(j)} <= ${Run.num(hi)}", -u1, -u2, -hi, false)),
        ).flatten
    }
    (rows ++ bnds).filter(b => b.a1 != 0.0 || b.a2 != 0.0)

  /** A square-ish window around every vertex the boundaries make and every mark, padded. */
  def viewFor(bounds: IndexedSeq[Boundary], marks: Seq[Pt]): Box =
    val vertices = for
      i <- bounds.indices
      j <- (i + 1) until bounds.size
      v <- intersect(bounds(i), bounds(j))
    yield v
    val pts = (vertices ++ marks :+ Pt(0, 0)).filter(p =>
      p.x.isFinite && p.y.isFinite && math.abs(p.x) < 1e7 && math.abs(p.y) < 1e7
    )
    // Where the feasible region is bounded, frame it; otherwise frame every vertex.
    val feasible = pts.filter(p => bounds.forall(_.holds(p, 1e-7)))
    val framed   = if feasible.size >= 2 then feasible ++ marks.filter(_.x.isFinite) :+ Pt(0, 0) else pts
    val xs       = framed.map(_.x)
    val ys       = framed.map(_.y)
    val span     = math.max(math.max(xs.max - xs.min, ys.max - ys.min), 1.0)
    val pad      = span * 0.25
    val cx       = (xs.max + xs.min) / 2
    val cy       = (ys.max + ys.min) / 2
    val half     = span / 2 + pad
    Box(cx - half, cx + half, cy - half, cy + half)

  def intersect(a: Boundary, b: Boundary): Option[Pt] =
    val det = a.a1 * b.a2 - a.a2 * b.a1
    if math.abs(det) < 1e-12 then None
    else Some(Pt((a.b * b.a2 - a.a2 * b.b) / det, (a.a1 * b.b - a.b * b.a1) / det))

  /** Sutherland–Hodgman: the polygon cut by each half-plane in turn. An equality cuts twice,
    * once from each side, which leaves the segment on its line.
    */
  def clip(polygon: IndexedSeq[Pt], bounds: IndexedSeq[Boundary]): IndexedSeq[Pt] =
    val halves = bounds.flatMap { b =>
      if b.equality then Seq(b.copy(equality = false), Boundary(b.name, -b.a1, -b.a2, -b.b, false))
      else Seq(b)
    }
    halves.foldLeft(polygon)(cut)

  private def cut(poly: IndexedSeq[Pt], h: Boundary): IndexedSeq[Pt] =
    if poly.isEmpty then poly
    else
      val tol = 1e-9 * math.max(1.0, math.abs(h.b))
      val out = IndexedSeq.newBuilder[Pt]
      poly.indices.foreach { i =>
        val cur  = poly(i)
        val next = poly((i + 1) % poly.size)
        val sc   = h.slack(cur)
        val sn   = h.slack(next)
        if sc >= -tol then out += cur
        if (sc >= -tol) != (sn >= -tol) && sc != sn then
          val t = sc / (sc - sn)
          out += Pt(cur.x + t * (next.x - cur.x), cur.y + t * (next.y - cur.y))
      }
      dedupe(out.result())

  private def dedupe(poly: IndexedSeq[Pt]): IndexedSeq[Pt] =
    val eps = 1e-9
    val kept = poly.foldLeft(Vector.empty[Pt]) { (acc, p) =>
      if acc.nonEmpty && math.abs(acc.last.x - p.x) < eps && math.abs(acc.last.y - p.y) < eps then acc
      else acc :+ p
    }
    if kept.size > 1 && math.abs(kept.head.x - kept.last.x) < eps && math.abs(kept.head.y - kept.last.y) < eps
    then kept.init
    else kept
