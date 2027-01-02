package io.github.oluies.prima.playground

import io.github.oluies.prima.PdhgMethod
import com.raquo.laminar.api.L
import com.raquo.laminar.api.L.{*, given}
import com.raquo.laminar.api.L.svg as S
import org.scalajs.dom

import scala.scalajs.js.timers.setTimeout

/** The page: pick or paste an MPS model, set the solver, solve, read the answer.
  *
  * Everything the page shows comes from [[Run]] and [[Geometry]]; this file only lays it
  * out. The solve runs on the page's own thread, after a short timeout so the "solving"
  * line paints first. The models it ships with take milliseconds; a pasted one is held to
  * [[Settings.timeLimitMillis]].
  */
object App:

  private val tolerances = Seq(1e-4, 1e-6, 1e-8, 1e-10)

  def main(args: Array[String]): Unit =
    val start = Option(dom.window.location.hash.stripPrefix("#")).flatMap(Examples.byId)
    // A deferred script runs once the document is parsed, so the container is there; its
    // "Loading" line is replaced rather than left above the app.
    val container = dom.document.getElementById("app")
    container.innerHTML = ""
    render(container, page(start.getOrElse(Examples.productMix)))

  private def page(first: Example): HtmlElement =
    val example  = Var(Option(first))
    val text     = Var(first.mps)
    val settings = Var(Settings())
    val result   = Var(Option.empty[Either[String, Outcome]])
    val busy     = Var(false)

    def solve(): Unit =
      busy.set(true)
      setTimeout(20) {
        try result.set(Some(Run(text.now(), settings.now())))
        catch case scala.util.control.NonFatal(e) => result.set(Some(Left(s"the solve failed: ${e.getMessage}")))
        finally busy.set(false)
      }

    def choose(id: String): Unit =
      Examples.byId(id).foreach { e =>
        example.set(Some(e))
        text.set(e.mps)
        dom.window.history.replaceState(null, "", s"#${e.id}")
        solve()
      }

    div(
      onMountCallback(_ => solve()),
      div(
        cls := "settings",
        fieldSet(
          cls := "model",
          legend("Model"),
          label(
            span("Example"),
            select(
              Examples.all.map(e => option(value := e.id, e.title)),
              option(value := "custom", "Your own (edited)"),
              value <-- example.signal.map(_.fold("custom")(_.id)),
              onChange.mapToValue --> (id => if id != "custom" then choose(id)),
            ),
          ),
          p(cls := "readout", child.text <-- example.signal.map(_.fold("Edited MPS text.")(_.about))),
          label(
            span("MPS (free format; the objective is minimised)"),
            textArea(
              rows := 18,
              spellCheck := false,
              value <-- text.signal,
              onInput.mapToValue --> { t =>
                text.set(t)
                if example.now().exists(_.mps != t) then example.set(None)
              },
            ),
          ),
        ),
        fieldSet(
          legend("Solver"),
          label(
            span("Method (Halpern is newer: fewer iterations on most large models, often more on small ones)"),
            select(
              PdhgMethod.values.toSeq.map { m =>
                option(
                  value := m.toString,
                  Settings.nameOf(m).capitalize + (if m == PdhgMethod.Average then ", the default" else ""),
                )
              },
              value <-- settings.signal.map(_.method.toString),
              onChange.mapToValue --> (v => settings.update(_.copy(method = PdhgMethod.valueOf(v)))),
            ),
          ),
          label(
            span("Tolerance (absolute and relative)"),
            select(
              tolerances.map(t => option(value := t.toString, f"$t%.0e")),
              value <-- settings.signal.map(_.tolerance.toString),
              onChange.mapToValue --> (v => settings.update(_.copy(tolerance = v.toDouble))),
            ),
          ),
          label(
            span("Iteration limit"),
            input(
              typ := "number",
              minAttr := "64",
              stepAttr := "64",
              value <-- settings.signal.map(_.maxIterations.toString),
              onChange.mapToValue --> (v =>
                v.toIntOption.filter(_ > 0).foreach(n => settings.update(_.copy(maxIterations = n)))
              ),
            ),
          ),
          label(
            span("Evaluation interval (iterations between convergence checks; the library's default is 64)"),
            select(
              Seq(8, 16, 32, 64).map(n => option(value := n.toString, n.toString)),
              value <-- settings.signal.map(_.evaluationFrequency.toString),
              onChange.mapToValue --> (v => settings.update(_.copy(evaluationFrequency = v.toInt))),
            ),
          ),
          checkbox("Presolve", settings.signal.map(_.presolve), b => settings.update(_.copy(presolve = b))),
          checkbox(
            "Integer columns are integer (branch-and-bound); off solves the LP relaxation",
            settings.signal.map(_.integer),
            b => settings.update(_.copy(integer = b)),
          ),
          label(
            span("Node limit (branch-and-bound)"),
            input(
              typ := "number",
              minAttr := "1",
              value <-- settings.signal.map(_.maxNodes.toString),
              onChange.mapToValue --> (v =>
                v.toIntOption.filter(_ > 0).foreach(n => settings.update(_.copy(maxNodes = n)))
              ),
            ),
          ),
          p(
            cls := "readout",
            "PDHG, the first-order method behind PDLP, from prima-core compiled to JavaScript. " +
              "Each solve stops after 20 seconds.",
          ),
        ),
      ),
      div(
        cls := "actions",
        button(
          cls := "primary",
          disabled <-- busy.signal,
          child.text <-- busy.signal.map(if _ then "Solving…" else "Solve"),
          onClick --> (_ => solve()),
        ),
        span(
          cls := "status",
          child.text <-- busy.signal.combineWith(result.signal).map {
            case (true, _)              => "Solving in this page…"
            case (_, Some(Right(o)))    => s"Solved in ${o.millis} ms."
            case (_, Some(Left(_)))     => "The model did not parse."
            case (_, None)              => ""
          },
        ),
      ),
      child <-- result.signal.map {
        case None              => emptyNode
        case Some(Left(error)) => pre(cls := "error", error)
        case Some(Right(o))    => outcome(o, settings.now())
      },
    )

  private def checkbox(text: String, checked: Signal[Boolean], set: Boolean => Unit): HtmlElement =
    label(
      cls := "check",
      input(typ := "checkbox", L.checked <-- checked, onClick.mapToChecked --> set),
      text,
    )

  private def outcome(o: Outcome, settings: Settings): HtmlElement =
    div(
      div(
        cls := "result",
        h3(
          span(cls := (if o.conclusive then "good" else "warn"), o.status),
          o.objective.map(v => span(s"  objective ${Run.num(v)}")).toSeq,
          span(cls := "readout", if o.milp then "  branch-and-bound" else "  restarted PDHG"),
        ),
        dl(
          cls := "facts",
          ("variables" -> o.instance.problem.numVariables.toString) +:
            ("constraints" -> o.instance.rowNames.size.toString) +:
            o.facts map { case (k, v) => div(dt(k), dd(v)) },
        ),
        highsCheck(o, settings),
      ),
      div(
        cls := "plots",
        div(h3("Feasible region"), regionView(o)),
        div(h3("Convergence"), convergenceView(o)),
      ),
      h2("Variables"),
      table(
        thead(tr(th("name"), th("lower"), th("upper"), th("value"), th(if o.milp then "" else "reduced cost"))),
        tbody(o.variables.map { v =>
          tr(
            td(v.name, if v.integer then span(cls := "readout", " int") else emptyNode),
            td(Run.num(v.lower)),
            td(Run.num(v.upper)),
            td(Run.num(v.value)),
            td(v.reducedCost.fold("")(Run.num)),
          )
        }),
      ),
      h2("Constraints"),
      table(
        thead(tr(th("name"), th("lower"), th("upper"), th("activity"), th(if o.milp then "" else "dual"))),
        tbody(o.constraints.map { c =>
          tr(td(c.name), td(Run.num(c.lower)), td(Run.num(c.upper)), td(Run.num(c.activity)), td(c.dual.fold("")(Run.num)))
        }),
      ),
    )

  /** A button that has HiGHS solve the same model, and then the two answers side by side. */
  private def highsCheck(o: Outcome, settings: Settings): HtmlElement =
    val answer = Var(Option.empty[Either[String, HighsAnswer]])
    val asked  = Var(false)
    def ask(): Unit =
      asked.set(true)
      Highs.solve(o.instance, o.milp, settings)(a => answer.set(Some(a)))
    div(
      cls := "check-highs",
      aria.live := "polite",
      child <-- asked.signal.combineWith(answer.signal).map {
        case (false, _)              => button("Check with HiGHS", onClick --> (_ => ask()))
        case (true, None)            => p(cls := "readout", "Loading HiGHS and solving…")
        case (true, Some(Left(why))) => p(cls := "warn", why)
        case (true, Some(Right(h)))  =>
          val (agree, verdict) = Highs.verdict(o, h)
          def row(name: String, status: String, objective: Option[Double], time: String) =
            tr(td(name), td(status), td(objective.fold("-")(Run.num)), td(time))
          div(
            p(cls := (if agree then "good" else "warn"), verdict),
            table(
              thead(tr(th("solver"), th("status"), th("objective"), th("time"))),
              tbody(
                row("Prima", o.status, o.objective, s"${o.millis} ms"),
                row("HiGHS", h.status, h.objective, f"${h.millis}%.1f ms"),
              ),
            ),
            p(
              cls := "readout",
              "HiGHS is a simplex solver in WebAssembly, made for models this size; Prima is a first-order " +
                "method, here in JavaScript. A model can have several solutions with one objective.",
            ),
          )
      },
    )

  // ---- The feasible region, for two-variable models ----

  private val W = 420.0
  private val M = 34.0

  private def regionView(o: Outcome): Element =
    val marks = (o.point.toSeq ++ o.relaxation.toSeq).filter(_.forall(_.isFinite)).map(v => Pt(v(0), v(1)))
    Geometry.plane(o.instance, marks) match
      case None => p(cls := "readout", s"Drawn for two-variable models; this one has ${o.instance.problem.numVariables}.")
      case Some(plane) =>
        val b               = plane.view
        def sx(x: Double)   = M + (x - b.xMin) / b.width * (W - 2 * M)
        def sy(y: Double)   = W - M - (y - b.yMin) / b.height * (W - 2 * M)
        def at(p: Pt)       = s"${sx(p.x)},${sy(p.y)}"
        val names           = o.instance.columnNames
        val integer         = o.instance.integerColumns.nonEmpty
        val ticksX          = ticks(b.xMin, b.xMax)
        val ticksY          = ticks(b.yMin, b.yMax)
        S.svg(
          S.cls := "chart",
          S.viewBox := s"0 0 $W $W",
          S.role := "img",
          aria.label := s"Feasible region of ${o.instance.name} in ${names(0)} and ${names(1)}",
          // Grid and axes, recessive.
          ticksX.map(t => S.line(S.cls := "grid", S.x1 := sx(t).toString, S.x2 := sx(t).toString, S.y1 := M.toString, S.y2 := (W - M).toString)),
          ticksY.map(t => S.line(S.cls := "grid", S.y1 := sy(t).toString, S.y2 := sy(t).toString, S.x1 := M.toString, S.x2 := (W - M).toString)),
          ticksX.map(t => S.text(S.cls := "tick", S.x := sx(t).toString, S.y := (W - M + 14).toString, S.textAnchor := "middle", Run.num(t))),
          ticksY.map(t => S.text(S.cls := "tick", S.x := (M - 5).toString, S.y := (sy(t) + 4).toString, S.textAnchor := "end", Run.num(t))),
          S.text(S.cls := "axis-name", S.x := (W - M).toString, S.y := (W - 4).toString, S.textAnchor := "end", names(0)),
          S.text(S.cls := "axis-name", S.x := "4", S.y := (M - 10).toString, names(1)),
          // The region itself.
          if plane.polygon.size >= 3 then S.polygon(S.cls := "region", S.points := plane.polygon.map(at).mkString(" "))
          else if plane.polygon.size == 2 then S.polyline(S.cls := "region-edge", S.points := plane.polygon.map(at).mkString(" "))
          else S.text(S.cls := "tick", S.x := (W / 2).toString, S.y := (W / 2).toString, S.textAnchor := "middle", "empty: no point satisfies every row"),
          // Each constraint's line, named at its end.
          plane.boundaries.flatMap { bd =>
            crossing(b, bd).toSeq.flatMap { case (p, q) =>
              val end = if sx(q.x) >= sx(p.x) then q else p
              Seq(
                S.line(S.cls := (if bd.equality then "boundary eq" else "boundary"), S.x1 := sx(p.x).toString, S.y1 := sy(p.y).toString, S.x2 := sx(q.x).toString, S.y2 := sy(q.y).toString,
                  S.titleTag(bd.name)),
                S.text(S.cls := "boundary-name", S.x := (sx(end.x) - 3).toString, S.y := (sy(end.y) - 4).toString, S.textAnchor := "end", bd.name),
              )
            }
          },
          // Integer points, for a model with integer columns.
          (if integer then plane.lattice().getOrElse(Nil) else Nil).map { case (pt, ok) =>
            S.circle(S.cls := (if ok then "lattice ok" else "lattice"), S.cx := sx(pt.x).toString, S.cy := sy(pt.y).toString, S.r := (if ok then "2.6" else "1.6"))
          },
          o.relaxation.filter(_.forall(_.isFinite)).map { r =>
            val pt = Pt(r(0), r(1))
            S.g(
              S.circle(S.cls := "relaxation", S.cx := sx(pt.x).toString, S.cy := sy(pt.y).toString, S.r := "6", S.titleTag(s"LP relaxation (${Run.num(pt.x)}, ${Run.num(pt.y)})")),
              S.text(S.cls := "mark-name", S.x := (sx(pt.x) + 9).toString, S.y := (sy(pt.y) - 8).toString, "relaxation"),
            )
          }.toSeq,
          o.point.filter(_ => o.objective.isDefined).filter(_.forall(_.isFinite)).map { v =>
            val pt  = Pt(v(0), v(1))
            val dir = arrow(plane.cost, b)
            S.g(
              iso(plane.cost, pt, b).map { case (p, q) =>
                S.line(S.cls := "iso", S.x1 := sx(p.x).toString, S.y1 := sy(p.y).toString, S.x2 := sx(q.x).toString, S.y2 := sy(q.y).toString)
              }.toSeq,
              dir.map { d =>
                S.line(S.cls := "descent", S.x1 := sx(pt.x).toString, S.y1 := sy(pt.y).toString, S.x2 := sx(pt.x + d.x).toString, S.y2 := sy(pt.y + d.y).toString,
                  S.markerEnd := "url(#head)")
              }.toSeq,
              S.circle(S.cls := "optimum", S.cx := sx(pt.x).toString, S.cy := sy(pt.y).toString, S.r := "5.5",
                S.titleTag(s"${if o.milp then "incumbent" else "solution"} (${Run.num(pt.x)}, ${Run.num(pt.y)})")),
              S.text(S.cls := "mark-name", S.x := (sx(pt.x) + 9).toString, S.y := (sy(pt.y) + 16).toString, s"(${Run.num(pt.x)}, ${Run.num(pt.y)})"),
            )
          }.toSeq,
          S.defs(
            S.marker(S.idAttr := "head", S.viewBox := "0 0 10 10", S.refX := "8", S.refY := "5", S.markerWidth := "6", S.markerHeight := "6", S.orient := "auto",
              S.path(S.cls := "head", S.d := "M0,0 L10,5 L0,10 z")),
          ),
        )

  /** Where a boundary's line crosses the view, as two points. */
  private def crossing(b: Box, bd: Boundary): Option[(Pt, Pt)] =
    val hits = Seq(
      Option.when(bd.a2 != 0)(Pt(b.xMin, (bd.b - bd.a1 * b.xMin) / bd.a2)),
      Option.when(bd.a2 != 0)(Pt(b.xMax, (bd.b - bd.a1 * b.xMax) / bd.a2)),
      Option.when(bd.a1 != 0)(Pt((bd.b - bd.a2 * b.yMin) / bd.a1, b.yMin)),
      Option.when(bd.a1 != 0)(Pt((bd.b - bd.a2 * b.yMax) / bd.a1, b.yMax)),
    ).flatten.filter(p => p.x >= b.xMin - 1e-9 && p.x <= b.xMax + 1e-9 && p.y >= b.yMin - 1e-9 && p.y <= b.yMax + 1e-9)
    if hits.size < 2 then None
    else
      val pairs = for p <- hits; q <- hits yield (p, q)
      Some(pairs.maxBy { case (p, q) => math.hypot(p.x - q.x, p.y - q.y) })

  /** The objective's level line through `pt`. */
  private def iso(c: Pt, pt: Pt, b: Box): Option[(Pt, Pt)] =
    if c.x == 0 && c.y == 0 then None else crossing(b, Boundary("", c.x, c.y, c.x * pt.x + c.y * pt.y, true))

  /** The direction the objective falls, an eighth of the view long. */
  private def arrow(c: Pt, b: Box): Option[Pt] =
    val n = math.hypot(c.x, c.y)
    Option.when(n > 0)(Pt(-c.x / n * b.width / 8, -c.y / n * b.height / 8))

  private def ticks(lo: Double, hi: Double): Seq[Double] =
    val raw  = (hi - lo) / 5
    val mag  = math.pow(10, math.floor(math.log10(raw)))
    val step = Seq(1.0, 2.0, 5.0, 10.0).map(_ * mag).find(_ >= raw).getOrElse(10 * mag)
    val first = math.ceil(lo / step) * step
    Iterator.iterate(first)(_ + step).takeWhile(_ <= hi + 1e-9).map(t => if math.abs(t) < step * 1e-9 then 0.0 else t).toSeq

  // ---- Convergence: KKT error against iterations ----

  private val series: Seq[(String, String, TracePoint => Double)] = Seq(
    ("primal residual", "s1", _.primalResidual),
    ("dual residual", "s2", _.dualResidual),
    ("duality gap", "s3", _.gap),
  )

  private def convergenceView(o: Outcome): Element =
    if o.milp then
      p(cls := "readout", "Branch-and-bound solves an LP at every node; the trace is drawn for LPs. " +
        "Turn off the integer setting to see the relaxation converge.")
    else if o.trace.size < 2 then
      p(cls := "readout", s"Converged in ${o.trace.headOption.fold(0)(_.iterations)} iterations, " +
        "inside the first evaluation: nothing to draw.")
    else
      val pts = o.trace
      // A log axis has no place for an exact zero: such a reading breaks its line rather than
      // being drawn at an invented floor. The table still lists it.
      def ok(v: Double) = v > 0 && v.isFinite
      val xs = pts.map(t => math.log10(t.iterations.toDouble))
      val ys = for t <- pts; (_, _, f) <- series; v = f(t); if ok(v) yield math.log10(v)
      val (x0, x1) = (xs.min, math.max(xs.max, xs.min + 1e-6))
      val (y0, y1) =
        if ys.isEmpty then (-1.0, 1.0) else (math.floor(ys.min), math.ceil(math.max(ys.max, ys.min + 1)))
      val (cw, ch) = (W, W * 0.8)
      val right    = 108.0
      def sx(v: Double) = M + 10 + (v - x0) / (x1 - x0) * (cw - M - 10 - right)
      def sy(v: Double) = ch - M + 4 - (v - y0) / (y1 - y0) * (ch - 2 * M)
      val decades = (y0.toInt to y1.toInt).filter(d => (y1 - y0) <= 8 || d % 2 == 0)
      // Iteration ticks, skipping any that would crowd the one before; the last always shows.
      val tickIters = pts.map(_.iterations).foldRight(List.empty[Int]) { (it, kept) =>
        kept match
          case next :: _ if sx(math.log10(next)) - sx(math.log10(it)) < 26 => kept
          case _                                                         => it :: kept
      }
      // Each series' last reading, named at the line's end; names pushed apart so none overlap.
      val ends = series.flatMap { case (name, _, f) =>
        pts.reverse.find(t => ok(f(t))).map(t => name -> sy(math.log10(f(t))))
      }.sortBy(_._2)
      val placed = ends.foldLeft(Vector.empty[(String, Double)]) { case (acc, (name, y)) =>
        acc :+ (name -> acc.lastOption.fold(y)((_, prev) => math.max(y, prev + 13)))
      }.toMap
      val lastX = sx(x1)
      div(
        S.svg(
          S.cls := "chart",
          S.viewBox := s"0 0 $cw $ch",
          S.role := "img",
          aria.label := "KKT error of each capped solve against its iteration count, both on log scales",
          decades.map(d => S.line(S.cls := "grid", S.x1 := sx(x0).toString, S.x2 := sx(x1).toString, S.y1 := sy(d).toString, S.y2 := sy(d).toString)),
          decades.map(d => S.text(S.cls := "tick", S.x := (sx(x0) - 6).toString, S.y := (sy(d) + 4).toString, S.textAnchor := "end", s"1e$d")),
          tickIters.map(it => S.text(S.cls := "tick", S.x := sx(math.log10(it)).toString, S.y := (ch - M + 20).toString, S.textAnchor := "middle", it.toString)),
          S.text(S.cls := "axis-name", S.x := sx(x1).toString, S.y := (ch - 4).toString, S.textAnchor := "end", "iterations"),
          series.map { case (name, slot, f) =>
            val coords = pts.map(t => (t, f(t), sx(math.log10(t.iterations))))
            // Runs of drawable readings, one polyline each.
            val runs = coords.foldLeft(Vector(Vector.empty[(Double, Double)])) { case (acc, (_, v, x)) =>
              if ok(v) then acc.init :+ (acc.last :+ (x -> sy(math.log10(v))))
              else if acc.last.isEmpty then acc
              else acc :+ Vector.empty
            }.filter(_.nonEmpty)
            S.g(
              runs.map(r => S.polyline(S.cls := s"series $slot", S.points := r.map((a, b) => s"$a,$b").mkString(" "))),
              coords.collect { case (t, v, x) if ok(v) =>
                val y = sy(math.log10(v))
                S.g(
                  S.circle(S.cls := s"dot $slot", S.cx := x.toString, S.cy := y.toString, S.r := "3.2"),
                  // A hit target bigger than the mark, carrying the reading.
                  S.circle(S.cls := "hit", S.cx := x.toString, S.cy := y.toString, S.r := "10",
                    S.titleTag(s"$name after ${t.iterations} iterations: ${Run.sci(v)}")),
                )
              },
              placed.get(name).toSeq.map(y =>
                S.text(S.cls := "series-name", S.x := (lastX + 8).toString, S.y := (y + 4).toString, name)
              ),
            )
          },
        ),
        div(
          cls := "legend",
          series.map { case (name, slot, _) => span(span(cls := s"swatch $slot"), name) },
        ),
        htmlTag("details")(
          htmlTag("summary")("Table"),
          table(
            thead(tr(th("iterations"), series.map(s => th(s._1)))),
            tbody(pts.map(t => tr(td(t.iterations.toString), series.map(s => td(Run.sci(s._3(t))))))),
          ),
        ),
        p(cls := "readout", "Each point is a solve stopped at that many iterations; the last is the solve above. " +
          "The method is deterministic, so they all follow one path."),
      )
