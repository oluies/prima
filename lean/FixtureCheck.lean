import Lean.Data.Json

/-!
# Fixture checker

Re-checks, in exact rational arithmetic, the answers Scala Prima wrote into `fixtures/lp/*.json`:

* for every `Optimal` solve: that the primal is in its box and the dual in its cone (what
  `Kkt.evaluate` assumes), and that the primal residual, dual residual and duality gap, recomputed
  exactly from the exported vectors, meet the tolerance that solve was run at;
* for every `PrimalInfeasible` solve: that the exported dual has a positive certificate value
  and a shortfall within Prima's infeasibility tolerance, and the radius `farkas_radius` then
  guarantees;
* for every `DualInfeasible` solve: that the exported primal has `c·d < 0` and a shortfall within
  the tolerance, and whether the origin, clamped into the box, is a feasible point, which is the
  hypothesis `unbounded` needs and the test itself does not supply.

Numbers are read as the binary64 values Prima held: each JSON decimal is parsed exactly and
rounded to the nearest double, ties to even, which recovers the double Java's
`Double.toString` printed. `--decimal` uses the decimals as written instead.

The fixture is not trusted to be well formed. Every array is checked against the problem's
`rows` and `cols` before it is used, and a fixture fails, with the reason, when

* an array has the wrong length, `row_ptr` is not a monotone sequence from 0 to the number of
  entries, or a column index is out of range;
* one of the five solves (`scala`, `float32`, `halpern`, `halpern_float32`, `mixed.solution`) is
  missing;
* a status is not one this checker knows what to do with (see `checkSolve`);
* the `scala` status differs from `expected.status`, where the fixture has an `expected`.

After the per-fixture reports it prints how many solves were checked, by kind, and which were
skipped and why, so a caller can require a number of checks and not merely a number of files.

This program is not verified. It computes the quantities the theorems in `PrimaProofs/` are
stated over; the link between the two is that the definitions match, which is by inspection.

Exits 1 if any check fails, 2 on a bad command line.
-/

open Lean

namespace FixtureCheck

/-! ## Numbers -/

def pow2 (e : Int) : Rat :=
  if e ≥ 0 then (2 : Rat) ^ e.toNat else 1 / (2 : Rat) ^ (-e).toNat

/-- Round to nearest, ties to even. -/
def roundHalfEven (r : Rat) : Int :=
  let f := r.floor
  let frac := r - f
  if frac < 1/2 then f
  else if frac > 1/2 then f + 1
  else if f % 2 == 0 then f else f + 1

/-- The binary64 value nearest to `r` (ties to even), including subnormals. A value too large
for binary64 comes back as `2^1024` or more, which `num` rejects. -/
def toBinary64 (r : Rat) : Rat :=
  if r == 0 then 0
  else
    let s : Rat := if r < 0 then -1 else 1
    let a := r * s
    -- `a = num/den`; start from the bit-length estimate and correct it.
    let est : Int := (a.num.natAbs.log2 : Int) - (a.den.log2 : Int)
    let rec fix (e : Int) (fuel : Nat) : Int :=
      match fuel with
      | 0 => e
      | fuel + 1 =>
        if a < pow2 e then fix (e - 1) fuel
        else if a ≥ pow2 (e + 1) then fix (e + 1) fuel
        else e
    -- `2^e ≤ a < 2^(e+1)`; the significand has 53 bits, so the unit is `2^(e-52)`,
    -- but never finer than the smallest subnormal, `2^-1074`.
    let e := fix est 8
    let unit := max (e - 52) (-1074)
    s * (roundHalfEven (a / pow2 unit) : Rat) * pow2 unit

def ofJsonNumber (n : JsonNumber) : Rat :=
  (n.mantissa : Rat) / (10 : Rat) ^ n.exponent

/-- A float for display only.

Not `Float.ofInt r.num / Float.ofNat r.den`: when numerator and denominator are both beyond the
Float range that is `∞ / ∞`, a NaN, for a ratio that may be an ordinary number. Instead the
quotient is taken in integers, scaled by a power of two so that it keeps about 64 significant
bits, and the power of two is put back with `scaleB`, which overflows to `∞` and underflows to
`0` as the true value does. -/
def toFloat (r : Rat) : Float :=
  if r.num == 0 then 0
  else
    let shift : Int := 64 - ((r.num.natAbs.log2 : Int) - (r.den.log2 : Int))
    let den : Int := r.den
    let q : Int :=
      if shift ≥ 0 then (r.num * 2 ^ shift.toNat) / den
      else r.num / (den * 2 ^ (-shift).toNat)
    (Float.ofInt q).scaleB (-shift)

/-- Scientific notation with four significant digits, for display only. -/
def sci (v : Float) : String :=
  if v == 0 then "0"
  else if v.isNaN || v.isInf then toString v
  else
    let e := (Float.log10 v.abs).floor
    let m := v / Float.pow 10 e
    -- `m` in [1, 10) up to rounding; four digits after rounding.
    let m4 := (m * 1000).round / 1000
    let (m4, e) := if m4.abs ≥ 10 then (m4 / 10, e + 1) else (m4, e)
    let parts := (toString m4).splitOn "."
    let digits := parts.headD "" ++ "." ++ ((parts.getD 1 "000").take 3)
    s!"{digits}e{e.toInt64}"

def fmt (r : Rat) : String := sci (toFloat r)

/-- `√a ≤ b + c·√d` for `a, d ≥ 0` and `b, c ≥ 0`, decided exactly: square both sides, then
the remaining `√d` term once more. -/
def sqrtLeAffineSqrt (a b c d : Rat) : Bool :=
  let rest := a - b * b - c * c * d
  rest ≤ 0 || rest * rest ≤ 4 * b * b * c * c * d

/-! ## Reading

Nothing below indexes an array the fixture supplied. Lengths are checked by `expectLen` where an
array is read, and the arithmetic walks arrays in step with `zip`, so there is no out-of-range
read to fall back on a default, and no pair of arrays that `zip` would silently cut to the
shorter one. -/

def field (j : Json) (k : String) : Except String Json :=
  match j.getObjVal? k with
  | .ok v => pure v
  | .error _ => throw s!"`{k}` is missing"

def expectLen (what : String) (want got : Nat) (unit : String) : Except String Unit :=
  unless got == want do
    throw s!"`{what}` has {got} entries; expected {want}, one per {unit}"

def num (round : Bool) (j : Json) : Except String Rat :=
  match j with
  | .num n =>
    let r := ofJsonNumber n
    if !round then pure r
    else
      let b := toBinary64 r
      if b.abs ≥ pow2 1024 then throw s!"{n} is outside the binary64 range" else pure b
  | other => throw s!"expected a number, got {other.compress}"

def nums (round : Bool) (j : Json) : Except String (Array Rat) := do
  (← j.getArr?).mapM (num round)

def optNums (round : Bool) (j : Json) : Except String (Array (Option Rat)) := do
  (← j.getArr?).mapM fun v => if v.isNull then pure none else some <$> num round v

def natsOf (j : Json) : Except String (Array Nat) := do
  (← j.getArr?).mapM fun v => v.getNat?

/-- The array at `k`, which must have `want` entries. -/
def numsOfLen (round : Bool) (j : Json) (k : String) (want : Nat) (unit : String) :
    Except String (Array Rat) := do
  let a ← nums round (← field j k)
  expectLen k want a.size unit
  pure a

def optNumsOfLen (round : Bool) (j : Json) (k : String) (want : Nat) (unit : String) :
    Except String (Array (Option Rat)) := do
  let a ← optNums round (← field j k)
  expectLen k want a.size unit
  pure a

/-! ## Problems -/

/-- A problem whose shape has been checked: `K` has `m` rows of `n` entries and `Kt`, its
transpose, `n` rows of `m`; `q` has `m` entries; `c`, `lower` and `upper` have `n`. -/
structure Problem where
  m : Nat
  n : Nat
  numEq : Nat
  K : Array (Array Rat)
  Kt : Array (Array Rat)
  q : Array Rat
  c : Array Rat
  offset : Rat
  lower : Array (Option Rat)
  upper : Array (Option Rat)

def parseProblem (round : Bool) (j : Json) : Except String Problem := do
  let m ← (← field j "rows").getNat?
  let n ← (← field j "cols").getNat?
  let numEq ← (← field j "num_equalities").getNat?
  unless numEq ≤ m do
    throw s!"`num_equalities` is {numEq}; the problem has {m} rows"
  let rowPtr ← natsOf (← field j "row_ptr")
  let cols ← natsOf (← field j "col_indices")
  let vals ← nums round (← field j "values")
  unless rowPtr.size == m + 1 do
    throw s!"`row_ptr` has {rowPtr.size} entries; the problem has {m} rows, so it needs {m + 1}"
  unless cols.size == vals.size do
    throw s!"`col_indices` has {cols.size} entries and `values` has {vals.size}"
  unless rowPtr[0]? == some 0 do
    throw "`row_ptr` does not start at 0"
  unless rowPtr.back? == some vals.size do
    throw s!"`row_ptr` ends at {rowPtr.back?.getD 0}; there are {vals.size} entries"
  -- Row `i` is the entries from `row_ptr[i]` up to `row_ptr[i+1]`: the consecutive pairs.
  let mut K : Array (Array Rat) := #[]
  let mut i := 0
  for (a, b) in rowPtr.zip (rowPtr.extract 1 rowPtr.size) do
    unless a ≤ b do
      throw s!"`row_ptr` decreases from {a} to {b} at row {i}"
    -- `a ≤ b` for every pair and the last is `vals.size`, so each span is inside the entries.
    let mut row : Array Rat := Array.replicate n 0
    for (col, v) in (cols.extract a b).zip (vals.extract a b) do
      unless col < n do
        throw s!"`col_indices` names column {col} in row {i}; the problem has {n} columns"
      -- CSR may in principle repeat an entry; the dense matrix holds their sum.
      row := row.modify col (· + v)
    K := K.push row
    i := i + 1
  pure {
    m, n, numEq, K
    -- Every row of `K` has `n` entries, so the default is never taken.
    Kt := (Array.range n).map fun col => K.map (·.getD col 0)
    q := ← numsOfLen round j "rhs" m "row"
    c := ← numsOfLen round j "objective" n "column"
    offset := ← num round (← field j "objective_offset")
    lower := ← optNumsOfLen round j "lower" n "column"
    upper := ← optNumsOfLen round j "upper" n "column" }

namespace Problem

/-- `a·b`. The two must have the same length, which every caller has checked: `zip` would cut
the longer one short without a word. -/
def dot (a b : Array Rat) : Rat := (a.zip b).foldl (fun s (u, v) => s + u * v) 0

def normSq (a : Array Rat) : Rat := dot a a

/-- `Kx`, for `x` of length `n`. -/
def Kx (P : Problem) (x : Array Rat) : Array Rat := P.K.map (dot · x)

/-- `Kᵀy`, for `y` of length `m`. -/
def Kty (P : Problem) (y : Array Rat) : Array Rat := P.Kt.map (dot · y)

/-- Each column's bounds, lower then upper. -/
def box (P : Problem) : Array (Option Rat × Option Rat) := P.lower.zip P.upper

/-- `absorbed` and `unabsorbed` of `PrimaProofs/LP.lean`, for a column with these bounds. -/
def split (bounds : Option Rat × Option Rat) (r : Rat) : Rat × Rat :=
  if r > 0 then (match bounds.1 with | some a => (a * r, 0) | none => (0, r))
  else if r < 0 then (match bounds.2 with | some b => (b * r, 0) | none => (0, r))
  else (0, 0)

/-- The squared Euclidean norm of how far `x`, of length `n`, leaves its box. -/
def boxViolationSq (P : Problem) (x : Array Rat) : Rat :=
  (P.box.zip x).foldl (init := 0) fun v ((lower, upper), xj) =>
    let lo := match lower with | some a => max (a - xj) 0 | none => 0
    let hi := match upper with | some b => max (xj - b) 0 | none => 0
    v + lo * lo + hi * hi

/-- The squared Euclidean norm of how far `y`, of length `m`, leaves the dual cone: the
negative parts of its inequality rows, which are the rows from `numEq` on. -/
def coneViolationSq (P : Problem) (y : Array Rat) : Rat :=
  (y.extract P.numEq y.size).foldl (init := 0) fun v yi => v + (max (-yi) 0) ^ 2

def primalResidualSq (P : Problem) (x : Array Rat) : Rat :=
  let slack := (P.Kx x).zipWith (· - ·) P.q
  let eq := (slack.extract 0 P.numEq).foldl (init := 0) fun s d => s + d ^ 2
  (slack.extract P.numEq slack.size).foldl (init := eq) fun s d => s + (max (-d) 0) ^ 2

def feasible (P : Problem) (x : Array Rat) : Bool :=
  P.boxViolationSq x == 0 && P.primalResidualSq x == 0

end Problem

/-! ## Checks -/

structure Outcome where
  ok : Bool
  lines : Array String

def okLine (ok : Bool) (s : String) : String := (if ok then "  ok    " else "  FAIL  ") ++ s

/-- How the checks are applied. `round`: read numbers as binary64 (the default). `strict`: hold
every solve to the exact hypotheses of the theorems and to the nominal tolerance it ran at. -/
structure Config where
  round : Bool := true
  strict : Bool := false

/-- An `Optimal` solve at tolerance `eps` (absolute and relative alike, as the fixtures use).

`Kkt.evaluate` does not measure how far `x` leaves its box or `y` its cone, on the grounds that
both hold by construction. They hold in the scaled space PDHG iterates in; unscaling multiplies
by the column and row scales and rounds, so the exported `x` can sit a rounding error outside a
bound. By default that is accepted when its Euclidean norm is within the primal tolerance (the
cone violation within the dual tolerance) and reported; `--strict` requires both to be zero, as
`optimal_of_kkt` does. -/
def checkOptimal (cfg : Config) (P : Problem) (s : Json) (eps : Rat) :
    Except String Outcome := do
  let x ← numsOfLen cfg.round s "primal" P.n "column"
  let y ← numsOfLen cfg.round s "dual" P.m "row"
  let rc ← numsOfLen cfg.round s "reduced_costs" P.n "column"
  let boxSq := P.boxViolationSq x
  let coneSq := P.coneViolationSq y
  let pRes := P.primalResidualSq x
  let r := (P.Kty y).zipWith (fun kty cj => cj - kty) P.c
  let mut dRes : Rat := 0
  let mut dual : Rat := P.offset + Problem.dot P.q y
  for (bounds, rj) in P.box.zip r do
    let (ab, un) := Problem.split bounds rj
    dual := dual + ab
    dRes := dRes + un * un
  let primal := P.offset + Problem.dot P.c x
  -- `Kkt.convergence`: `epsAbs + epsRel * ‖q‖`, `epsAbs + epsRel * ‖c‖`, and for the gap
  -- `epsAbs + epsRel * (|primal| + |dual|)`.
  let qSq := Problem.normSq P.q
  let cSq := Problem.normSq P.c
  let pOk := sqrtLeAffineSqrt pRes eps eps qSq
  let dOk := sqrtLeAffineSqrt dRes eps eps cSq
  let boxOk := if cfg.strict then boxSq == 0 else sqrtLeAffineSqrt boxSq eps eps qSq
  let coneOk := if cfg.strict then coneSq == 0 else sqrtLeAffineSqrt coneSq eps eps cSq
  let gap := primal - dual
  let gapTol := eps + eps * (primal.abs + dual.abs)
  let gOk := gap.abs ≤ gapTol
  -- The exported reduced costs against `c - Kᵀy` recomputed: information, not a check.
  let rcDiff := (r.zip rc).foldl (fun v (a, b) => max v (a - b).abs) 0
  let within (sq : Rat) (what : String) : String :=
    if sq == 0 then s!"{what}: exactly"
    else s!"{what}: outside by {sci (Float.sqrt (toFloat sq))} (2-norm)" ++
      (if cfg.strict then "" else ", within the tolerance; not checked by Kkt.evaluate")
  pure {
    ok := boxOk && coneOk && pOk && dOk && gOk
    lines := #[
      okLine boxOk (within boxSq "primal in its box"),
      okLine coneOk (within coneSq "dual in its cone"),
      okLine pOk s!"primal residual {sci (Float.sqrt (toFloat pRes))} within tolerance",
      okLine dOk s!"dual residual {sci (Float.sqrt (toFloat dRes))} within tolerance",
      okLine gOk s!"gap {fmt gap} within {fmt gapTol} (primal {fmt primal}, dual {fmt dual})",
      s!"        exported reduced costs differ from c - K'y by at most {fmt rcDiff}" ] }

/-- A `PrimalInfeasible` solve: the Farkas test of `Certificates.primalInfeasibility`, on the
solve's `certificate`, which must have one entry per row. -/
def checkFarkas (cfg : Config) (P : Problem) (s : Json) (tol declared : Rat) :
    Except String Outcome := do
  let y ← numsOfLen cfg.round s "certificate" P.m "row"
  let r := (P.Kty y).map (- ·)
  let mut value := Problem.dot P.q y
  let mut resSq : Rat := 0
  let mut maxColSq : Rat := 0
  for ((bounds, rj), column) in (P.box.zip r).zip P.Kt do
    let (ab, un) := Problem.split bounds rj
    value := value + ab
    let cn := Problem.normSq column
    maxColSq := max maxColSq cn
    if cn != 0 then resSq := resSq + un * un / cn
  let coneSq := P.coneViolationSq y
  let ySq := Problem.normSq y
  let valueOk := value > 0 && ySq > 0
  let shortSq := if ySq > 0 then (resSq + coneSq) / ySq else 0
  let shortOk := shortSq ≤ tol * tol
  let short := Float.sqrt (toFloat shortSq)
  let mut lines := #[
    okLine valueOk s!"certificate value {fmt value} > 0",
    okLine shortOk s!"shortfall {sci short} within {fmt tol} \
      (reduced-cost term^2 {fmt (resSq / ySq)}, cone term^2 {fmt (coneSq / ySq)})" ]
  if shortOk && shortSq > declared * declared then
    lines := lines.push s!"        over the {fmt declared} the solve declared it at"
  if valueOk && shortOk then
    if shortSq == 0 then
      lines := lines.push "        shortfall exactly 0: infeasible (farkas_of_shortfall_zero)"
    else
      -- `farkas_radius` with ε the shortfall itself.
      let yN := Float.sqrt (toFloat ySq)
      let radius := toFloat value / (short * yN)
      lines := lines.push s!"        no feasible x with certNorm y x < {sci radius} (farkas_radius)"
      if coneSq == 0 then
        let rE := radius / Float.sqrt (toFloat maxColSq)
        lines := lines.push s!"        no feasible x with ‖x‖₂ < {sci rE} (farkas_radius_euclidean)"
  pure { ok := valueOk && shortOk, lines }

/-- A `DualInfeasible` solve: the recession test of `Certificates.dualInfeasibility`, on the
solve's `certificate`, which must have one entry per column. -/
def checkRay (cfg : Config) (P : Problem) (s : Json) (tol declared : Rat) :
    Except String Outcome := do
  let d ← numsOfLen cfg.round s "certificate" P.n "column"
  let cd := Problem.dot P.c d
  let mut rowSq : Rat := 0
  let mut i := 0
  for (kdi, row) in (P.Kx d).zip P.K do
    let v := if i < P.numEq then kdi else min kdi 0
    let rn := Problem.normSq row
    if rn != 0 then rowSq := rowSq + v * v / rn
    i := i + 1
  let mut boundSq : Rat := 0
  for ((lower, upper), dj) in P.box.zip d do
    if (dj > 0 && upper.isSome) || (dj < 0 && lower.isSome) then
      boundSq := boundSq + dj * dj
  let dSq := Problem.normSq d
  let valueOk := cd < 0 && dSq > 0
  let shortSq := if dSq > 0 then (rowSq + boundSq) / dSq else 0
  let shortOk := shortSq ≤ tol * tol
  -- The hypothesis `unbounded` needs and the test does not establish: a feasible point. Only
  -- the obvious candidate is tried.
  let x0 := P.box.map fun (lower, upper) =>
    let lo := match lower with | some a => max a 0 | none => 0
    match upper with | some b => min b lo | none => lo
  let witness := P.feasible x0
  let mut lines := #[
    okLine valueOk s!"c·d = {fmt cd} < 0",
    okLine shortOk s!"shortfall {sci (Float.sqrt (toFloat shortSq))} within {fmt tol}" ]
  if shortOk && shortSq > declared * declared then
    lines := lines.push s!"        over the {fmt declared} the solve declared it at"
  if valueOk && shortOk then
    if shortSq == 0 && witness then
      lines := lines.push "        exact recession direction, and the clamped origin is \
        feasible: unbounded (unbounded_of_dualShortfall_zero)"
    else if shortSq == 0 then
      lines := lines.push "        exact recession direction; no feasible point checked, so \
        unboundedness is not established"
    else
      lines := lines.push "        approximate recession direction only: nothing is proved"
  pure { ok := valueOk && shortOk, lines }

/-! ## Solves -/

/-- A solve a fixture holds: where it is, the tolerance it was run at, the infeasibility
tolerance it declared a certificate at, the one this checker holds that certificate to, and
whether its status is the one the fixture's `expected` names.

`scala` and `mixed` end at 1e-9 (a mixed solve that ends `Optimal` has always been refined), and
certify at `infeasibilityTolerance`, 1e-8: the mixed driver re-tests a device certificate in
double precision at the caller's tolerance before it returns one.

`float32` is PDHG on the single-precision kernels at 1e-5, and declares certificates at 1e-8 as
well, but measures them from float32 products. Prima itself does not trust such a certificate
at 1e-8: `MixedPrecision` loosens the device's tolerance to `reducedTolerance`, 1e-5, for that
reason, and re-tests. So by default a `float32` certificate is held to 1e-5 here, and a
shortfall between 1e-8 and 1e-5 is reported; `--strict` holds it to 1e-8.

`expected` is the answer a fixture was written down with, by hand, and the `scala` solve is the
reference the ports are held to, so those two must agree. `float32` at 20,000 iterations may
stop short of it, and `mixed` is compared with `scala` by the conformance suites, not here. -/
structure Solve where
  name : String
  path : List String
  eps : Rat
  declaredTol : Rat
  checkedTol : Bool → Rat   -- by `strict`
  holdsExpected : Bool

def solveTable : Array Solve :=
  let e (k : Nat) : Rat := 1 / 10 ^ k
  #[{ name := "scala", path := ["scala"], eps := e 9, declaredTol := e 8,
      checkedTol := fun _ => e 8, holdsExpected := true },
    { name := "float32", path := ["float32"], eps := e 5, declaredTol := e 8,
      checkedTol := fun strict => if strict then e 8 else e 5, holdsExpected := false },
    { name := "halpern", path := ["halpern"], eps := e 9, declaredTol := e 8,
      checkedTol := fun _ => e 8, holdsExpected := true },
    { name := "halpern_float32", path := ["halpern_float32"], eps := e 5, declaredTol := e 8,
      checkedTol := fun strict => if strict then e 8 else e 5, holdsExpected := false },
    { name := "mixed.solution", path := ["mixed", "solution"], eps := e 9, declaredTol := e 8,
      checkedTol := fun _ => e 8, holdsExpected := false }]

inductive Kind where
  | optimal | farkas | ray

/-- What became of one solve: checked, or set aside for a stated reason. -/
inductive SolveResult where
  | checked (kind : Kind) (status : String) (outcome : Outcome)
  | skipped (status : String) (reason : String)

/-- One solve of a fixture.

Every fixture must hold all five solves, so a missing one is an error. What is done with a
solve goes by its status, and the list is closed:

* `Optimal`, `PrimalInfeasible`, `DualInfeasible`: checked. The last two must carry a
  `certificate`, and `Optimal` must not: the exporter writes one for those two statuses only.
* `IterationLimit`: skipped. The solve ran out of iterations and claims nothing, so there is
  nothing to check; the skip is counted and listed in the summary. `float32`, at 20,000
  iterations, ends this way on `presolve-slows-infeasibility`.
* `TimeLimit`, `Interrupted`, `NumericalError`: an error. The exporter sets no time limit and
  never cancels a solve, and a numerical error in a reference solve is a defect, so a fixture
  holding one of these was not produced as `fixtures/README.md` describes.
* anything else: an error. A misspelled status would otherwise pass unchecked.

For the `scala` solve the status must also be the fixture's `expected.status`, when the fixture
has an `expected`. -/
def checkSolve (cfg : Config) (P : Problem) (j : Json) (sv : Solve) :
    Except String SolveResult := do
  let s ← sv.path.foldlM (fun v k => (v.getObjVal? k).mapError fun _ => "the solve is missing") j
  let status ← (← field s "status").getStr?
  if sv.holdsExpected then
    if let .ok expected := j.getObjVal? "expected" then
      let want ← (← field expected "status").getStr?
      unless status == want do
        throw s!"status {status}, but `expected.status` is {want}"
  let hasCertificate := (s.getObjVal? "certificate").toOption.isSome
  let tol := sv.checkedTol cfg.strict
  match status with
  | "Optimal" =>
    if hasCertificate then throw "an Optimal solve carries a `certificate`"
    pure (.checked .optimal status (← checkOptimal cfg P s sv.eps))
  | "PrimalInfeasible" => pure (.checked .farkas status (← checkFarkas cfg P s tol sv.declaredTol))
  | "DualInfeasible" => pure (.checked .ray status (← checkRay cfg P s tol sv.declaredTol))
  | "IterationLimit" =>
    if hasCertificate then throw "an IterationLimit solve carries a `certificate`"
    pure (.skipped status "no verdict to check")
  | "TimeLimit" | "Interrupted" | "NumericalError" =>
    throw s!"status {status}, which no exported solve should end with"
  | other => throw s!"unrecognised status {other.quote}"

/-- How many solves were checked, by kind, and the ones skipped, each with its reason. -/
structure Tally where
  optimal : Nat := 0
  farkas : Nat := 0
  ray : Nat := 0
  skipped : Array String := #[]

def Tally.checked (t : Tally) : Nat := t.optimal + t.farkas + t.ray

def Tally.count (t : Tally) : Kind → Tally
  | .optimal => { t with optimal := t.optimal + 1 }
  | .farkas => { t with farkas := t.farkas + 1 }
  | .ray => { t with ray := t.ray + 1 }

/-- Checks one fixture, prints its report, and returns whether it passed with the tally grown
by what was checked. A solve that fails a check is counted; one that could not be read is not. -/
def checkFile (cfg : Config) (path : System.FilePath) (tally : Tally) : IO (Bool × Tally) := do
  let name := path.fileName.getD path.toString
  let text? ← try some <$> IO.FS.readFile path catch _ => pure none
  let parsed : Except String (Json × Problem) := do
    let some text := text? | throw "cannot be read as text"
    let j ← Json.parse text
    pure (j, ← parseProblem cfg.round j)
  match parsed with
  | .error e =>
    IO.println s!"FAIL {name}: {e}"
    pure (false, tally)
  | .ok (j, P) =>
    let mut ok := true
    let mut out := #[]
    let mut tally := tally
    for sv in solveTable do
      match checkSolve cfg P j sv with
      | .error e =>
        out := out.push (okLine false s!"{sv.name}: {e}")
        ok := false
      | .ok (.skipped status reason) =>
        out := out.push s!"  {sv.name}: {status}, skipped: {reason}"
        tally := { tally with skipped := tally.skipped.push s!"{name} {sv.name}: {status}, {reason}" }
      | .ok (.checked kind status o) =>
        out := out.push s!"  {sv.name}: {status}"
        out := out ++ o.lines
        ok := ok && o.ok
        tally := tally.count kind
    IO.println s!"{if ok then "ok  " else "FAIL"} {name}"
    out.forM IO.println
    pure (ok, tally)

def usage : String :=
  "usage: fixturecheck [--strict] [--decimal] [a fixture, or a directory of them; \
    ../fixtures/lp by default]"

end FixtureCheck

def main (args : List String) : IO UInt32 := do
  let (options, paths) := args.partition (·.startsWith "--")
  -- A mistyped `--strict` must not quietly run the default checks.
  if let some bad := options.find? (!["--strict", "--decimal"].contains ·) then
    IO.eprintln s!"unknown option {bad}\n{FixtureCheck.usage}"
    return 2
  if paths.length > 1 then
    IO.eprintln FixtureCheck.usage
    return 2
  let cfg : FixtureCheck.Config :=
    { round := !options.contains "--decimal", strict := options.contains "--strict" }
  let target : System.FilePath := paths.head?.getD "../fixtures/lp"
  unless ← target.pathExists do
    IO.eprintln s!"{target} does not exist"
    return 1
  let files ←
    if ← target.isDir then
      pure ((← target.readDir).filter (·.fileName.endsWith ".json")
        |>.map (·.path) |>.qsort (·.toString < ·.toString))
    else pure #[target]
  if files.isEmpty then
    IO.eprintln s!"no fixtures in {target}"
    return 1
  let mut failed := #[]
  let mut tally : FixtureCheck.Tally := {}
  for f in files do
    let (ok, t) ← FixtureCheck.checkFile cfg f tally
    tally := t
    unless ok do failed := failed.push (f.fileName.getD f.toString)
  IO.println ""
  -- The two lines below are what a caller puts floors on: the number of solves checked and the
  -- number of fixtures that passed.
  IO.println s!"solves checked: {tally.checked} ({tally.optimal} optimal, {tally.farkas} Farkas, \
    {tally.ray} ray); skipped: {tally.skipped.size}"
  for s in tally.skipped do IO.println s!"  skipped  {s}"
  if failed.isEmpty then
    IO.println s!"all {files.size} fixtures pass ({if cfg.round then "binary64" else "decimal"} \
      data{if cfg.strict then ", strict" else ""})"
    return 0
  else
    IO.println s!"{failed.size} of {files.size} fixtures fail: {failed.toList}"
    return 1
