package io.github.oluies.prima.playground

/** A model to start from: MPS text, and a line on what it shows.
  *
  * MPS because it is the one text format Prima reads, and the reader is cross-compiled, so
  * what the page solves is exactly what `MpsReader.fromString` makes of the text. The reader
  * minimises (`OBJSENSE MAX` is refused), so a maximisation is written with its objective
  * negated, and each says so.
  */
final case class Example(id: String, title: String, about: String, mps: String)

object Examples:

  val productMix: Example = Example(
    "product-mix",
    "Product mix (2 variables)",
    "Maximise 3x + 5y profit under three capacities, written as minimising -3x - 5y. " +
      "The optimum is the vertex (2, 6), with objective -36.",
    """NAME          PRODUCT-MIX
      |ROWS
      | N  PROFIT
      | L  PLANT1
      | L  PLANT2
      | L  PLANT3
      |COLUMNS
      |    X         PROFIT      -3.0   PLANT1       1.0
      |    X         PLANT3       3.0
      |    Y         PROFIT      -5.0   PLANT2       2.0
      |    Y         PLANT3       2.0
      |RHS
      |    RHS       PLANT1       4.0   PLANT2      12.0
      |    RHS       PLANT3      18.0
      |ENDATA
      |""".stripMargin,
  )

  val diet: Example = Example(
    "diet",
    "Least-cost blend (2 variables)",
    "Meet a demand of 4 at least cost, with at least 1 of the dearer input and a capacity of 6. " +
      "The MINX2 row is a bound in disguise, which presolve folds into Y's bounds.",
    """NAME          BLEND
      |ROWS
      | N  COST
      | G  DEMAND
      | G  MINX2
      | L  CAP
      |COLUMNS
      |    X         COST         2.0   DEMAND       1.0
      |    X         CAP          1.0
      |    Y         COST         3.0   DEMAND       1.0
      |    Y         MINX2        1.0   CAP          1.0
      |RHS
      |    RHS       DEMAND       4.0   MINX2        1.0
      |    RHS       CAP          6.0
      |ENDATA
      |""".stripMargin,
  )

  val transport: Example = Example(
    "transport",
    "Transportation (6 variables)",
    "Two plants ship to three markets at per-unit costs. Supplies are capacities and demands " +
      "are equalities; the duals on the demand rows are the delivered price at each market.",
    """NAME          TRANSPORT
      |ROWS
      | N  COST
      | L  SUPPLYA
      | L  SUPPLYB
      | E  DEMAND1
      | E  DEMAND2
      | E  DEMAND3
      |COLUMNS
      |    A1        COST         4.0   SUPPLYA      1.0
      |    A1        DEMAND1      1.0
      |    A2        COST         6.0   SUPPLYA      1.0
      |    A2        DEMAND2      1.0
      |    A3        COST         9.0   SUPPLYA      1.0
      |    A3        DEMAND3      1.0
      |    B1        COST         5.0   SUPPLYB      1.0
      |    B1        DEMAND1      1.0
      |    B2        COST         3.0   SUPPLYB      1.0
      |    B2        DEMAND2      1.0
      |    B3        COST         7.0   SUPPLYB      1.0
      |    B3        DEMAND3      1.0
      |RHS
      |    RHS       SUPPLYA     50.0   SUPPLYB     60.0
      |    RHS       DEMAND1     30.0   DEMAND2     40.0
      |    RHS       DEMAND3     35.0
      |ENDATA
      |""".stripMargin,
  )

  val integerPlane: Example = Example(
    "integer-plane",
    "Integer program (2 variables)",
    "Maximise 5x + 4y with both integer, written as minimising -5x - 4y. The relaxation's " +
      "optimum is (3, 1.5) at -21; branch-and-bound finds the integer point (4, 0) at -20.",
    """NAME          INTEGER-PLANE
      |ROWS
      | N  OBJ
      | L  C1
      | L  C2
      |COLUMNS
      |    MARKER                 'MARKER'                 'INTORG'
      |    X         OBJ         -5.0   C1           6.0
      |    X         C2           1.0
      |    Y         OBJ         -4.0   C1           4.0
      |    Y         C2           2.0
      |    MARKER                 'MARKER'                 'INTEND'
      |RHS
      |    RHS       C1          24.0   C2           6.0
      |ENDATA
      |""".stripMargin,
  )

  val knapsack: Example = Example(
    "knapsack",
    "Knapsack (5 binaries)",
    "Pick items of the given values and weights to carry the most value within a capacity of " +
      "15, as minimising the negated value. Binary variables are integers bounded by [0, 1].",
    """NAME          KNAPSACK
      |ROWS
      | N  VALUE
      | L  WEIGHT
      |COLUMNS
      |    I1        VALUE      -10.0   WEIGHT       5.0
      |    I2        VALUE      -40.0   WEIGHT       4.0
      |    I3        VALUE      -30.0   WEIGHT       6.0
      |    I4        VALUE      -50.0   WEIGHT       3.0
      |    I5        VALUE      -35.0   WEIGHT       7.0
      |RHS
      |    RHS       WEIGHT      15.0
      |BOUNDS
      | BV BND       I1
      | BV BND       I2
      | BV BND       I3
      | BV BND       I4
      | BV BND       I5
      |ENDATA
      |""".stripMargin,
  )

  val infeasible: Example = Example(
    "infeasible",
    "Infeasible (2 variables)",
    "x + y may not exceed 1 and must reach 3. PDHG proves this with a Farkas certificate " +
      "rather than by running out of iterations.",
    """NAME          INFEASIBLE
      |ROWS
      | N  OBJ
      | L  ATMOST
      | G  ATLEAST
      |COLUMNS
      |    X         OBJ          1.0   ATMOST       1.0
      |    X         ATLEAST      1.0
      |    Y         OBJ          1.0   ATMOST       1.0
      |    Y         ATLEAST      1.0
      |RHS
      |    RHS       ATMOST       1.0   ATLEAST      3.0
      |ENDATA
      |""".stripMargin,
  )

  val unbounded: Example = Example(
    "unbounded",
    "Unbounded (2 variables)",
    "Minimise -x - y with only x - y <= 1: the objective falls without limit along (1, 1), " +
      "which the solver reports as dual infeasibility.",
    """NAME          UNBOUNDED
      |ROWS
      | N  OBJ
      | L  C1
      |COLUMNS
      |    X         OBJ         -1.0   C1           1.0
      |    Y         OBJ         -1.0   C1          -1.0
      |RHS
      |    RHS       C1           1.0
      |ENDATA
      |""".stripMargin,
  )

  val all: IndexedSeq[Example] =
    IndexedSeq(productMix, diet, transport, integerPlane, knapsack, infeasible, unbounded)

  def byId(id: String): Option[Example] = all.find(_.id == id)
