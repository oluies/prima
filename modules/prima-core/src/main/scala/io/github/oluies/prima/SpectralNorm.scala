package io.github.oluies.prima

/** The largest singular value of a sparse matrix. */
private[prima] object SpectralNorm:

  private val MaxSteps  = 1000
  private val Interval  = 10
  private val Tolerance = 1e-7

  /** `||A||_2`, from below, by Golub and Kahan's bidiagonalisation (Lanczos on `A'A`).
    *
    * After `j` steps the norm of a bidiagonal matrix of order `j` is the best estimate any
    * combination of the vectors power iteration has seen by then can give, so this needs far fewer
    * products where the largest singular values lie close together, as in a large network's matrix.
    * It stops when ten steps have added less than `1e-7` of the estimate.
    *
    * The vectors are not kept orthogonal to each other. That makes the small matrix repeat singular
    * values it has found, and never go past the largest.
    */
  def estimate(a: SparseMatrix): Double =
    val at = a.transpose
    var v  = start(a.cols)
    var u  = new Array[Double](a.rows)
    var w  = new Array[Double](a.cols)
    val av = new Array[Double](a.rows)

    // The small matrix B: `alpha` on the diagonal, `beta` above it. Kept as `T = B'B`.
    val diagonal = new Array[Double](MaxSteps)
    val off      = new Array[Double](MaxSteps)

    var beta     = 0.0
    var steps    = 0
    var found    = 0.0
    var previous = 0.0
    var going    = normalise(v) > 0.0
    while going do
      // u := A v - beta u
      a.multiplyInto(v, av)
      var i = 0
      while i < u.length do
        u(i) = av(i) - beta * u(i)
        i += 1
      val alpha = normalise(u)
      diagonal(steps) = alpha * alpha + beta * beta
      // v := A'u - alpha v
      at.multiplyInto(u, w)
      i = 0
      while i < v.length do
        w(i) -= alpha * v(i)
        i += 1
      beta = normalise(w)
      off(steps) = alpha * beta
      val swap = v
      v = w
      w = swap
      steps += 1

      // An exact end: the vectors span a space `A` maps into itself.
      val ended = !(alpha > 0.0) || !(beta > 0.0)
      if ended || steps % Interval == 0 || steps == MaxSteps then
        found = math.sqrt(largestEigenvalue(diagonal, off, steps))
        going = !ended && steps < MaxSteps && found - previous > Tolerance * found
        previous = found
    found

  /** Of the symmetric tridiagonal matrix of order `n`, positive semidefinite here, by bisection. */
  private def largestEigenvalue(diagonal: Array[Double], off: Array[Double], n: Int): Double =
    // Gershgorin's bound above; the largest diagonal entry below.
    var high = 0.0
    var low  = 0.0
    var i    = 0
    while i < n do
      val beside = (if i > 0 then math.abs(off(i - 1)) else 0.0) + (if i < n - 1 then math.abs(off(i)) else 0.0)
      high = math.max(high, diagonal(i) + beside)
      low = math.max(low, diagonal(i))
      i += 1
    // Whether every eigenvalue is under `s`: whether the pivots of `T - s I` are all negative.
    def above(s: Double): Boolean =
      var pivot = diagonal(0) - s
      var j     = 1
      while j < n && pivot < 0.0 do
        pivot = diagonal(j) - s - off(j - 1) * off(j - 1) / pivot
        j += 1
      pivot < 0.0
    var halvings = 0
    while halvings < 60 && high - low > 1e-15 * high do
      val middle = low + 0.5 * (high - low)
      if above(middle) then high = middle else low = middle
      halvings += 1
    low

  /** Divide by the 2-norm, which is returned; left alone if that is not positive. */
  private def normalise(a: Array[Double]): Double =
    val norm = Kkt.norm2(a)
    if norm > 0.0 && norm.isFinite then
      var i = 0
      while i < a.length do
        a(i) /= norm
        i += 1
      norm
    else 0.0

  /** Entries that are the same everywhere and have no pattern a matrix could be orthogonal to: a
    * linear congruential generator's, between -1/2 and 1/2.
    */
  private def start(n: Int): Array[Double] =
    var seed = 1L
    Array.fill(n) {
      seed = (seed * 48271L) % 2147483647L
      seed.toDouble / 2147483647.0 - 0.5
    }

end SpectralNorm
