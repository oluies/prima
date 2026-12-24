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

This program is not verified. It computes the quantities the theorems in `PrimaProofs/` are
stated over; the link between the two is that the definitions match, which is by inspection.

Exits 1 if any check fails.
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

/-- The binary64 value nearest to `r` (ties to even), including subnormals. Overflow is not
handled: no fixture value is near it. -/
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

/-- A float for display only. -/
def toFloat (r : Rat) : Float :=
  Float.ofInt r.num / Float.ofNat r.den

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
    let digits := toString m4
    let digits := (digits.splitOn ".").head! ++ "." ++
      (((digits.splitOn ".").getD 1 "000").take 3)
    s!"{digits}e{e.toInt64}"

def fmt (r : Rat) : String := sci (toFloat r)

/-- `√a ≤ b + c·√d` for `a, d ≥ 0` and `b, c ≥ 0`, decided exactly: square both sides, then
the remaining `√d` term once more. -/
def sqrtLeAffineSqrt (a b c d : Rat) : Bool :=
  let rest := a - b * b - c * c * d
  rest ≤ 0 || rest * rest ≤ 4 * b * b * c * c * d

/-! ## Problems -/

structure Problem where
  m : Nat
  n : Nat
  numEq : Nat
  K : Array (Array Rat)   -- dense, `m` rows of `n`
  q : Array Rat
  c : Array Rat
  offset : Rat
  lower : Array (Option Rat)
  upper : Array (Option Rat)

abbrev M := ExceptT String IO

def field (j : Json) (k : String) : Except String Json := j.getObjVal? k

def num (round : Bool) (j : Json) : Except String Rat :=
  match j with
  | .num n => let r := ofJsonNumber n; pure (if round then toBinary64 r else r)
  | other => throw s!"expected a number, got {other.compress}"

def nums (round : Bool) (j : Json) : Except String (Array Rat) := do
  (← j.getArr?).mapM (num round)

def optNums (round : Bool) (j : Json) : Except String (Array (Option Rat)) := do
  (← j.getArr?).mapM fun v => if v.isNull then pure none else some <$> num round v

def natsOf (j : Json) : Except String (Array Nat) := do
  (← j.getArr?).mapM fun v => v.getNat?

def parseProblem (round : Bool) (j : Json) : Except String Problem := do
  let m ← (← field j "rows").getNat?
  let n ← (← field j "cols").getNat?
  let numEq ← (← field j "num_equalities").getNat?
  let rowPtr ← natsOf (← field j "row_ptr")
  let cols ← natsOf (← field j "col_indices")
  let vals ← nums round (← field j "values")
  let mut K : Array (Array Rat) := Array.replicate m (Array.replicate n 0)
  for i in [0:m] do
    for p in [rowPtr[i]!:rowPtr[i+1]!] do
      -- CSR may in principle repeat an entry; the dense matrix holds their sum.
      K := K.modify i fun row => row.modify cols[p]! (· + vals[p]!)
  pure {
    m, n, numEq, K
    q := ← nums round (← field j "rhs")
    c := ← nums round (← field j "objective")
    offset := ← num round (← field j "objective_offset")
    lower := ← optNums round (← field j "lower")
    upper := ← optNums round (← field j "upper") }

namespace Problem

def Kx (P : Problem) (x : Array Rat) : Array Rat :=
  (Array.range P.m).map fun i => (Array.range P.n).foldl (fun s j => s + P.K[i]![j]! * x[j]!) 0

def Kty (P : Problem) (y : Array Rat) : Array Rat :=
  (Array.range P.n).map fun j => (Array.range P.m).foldl (fun s i => s + P.K[i]![j]! * y[i]!) 0

def colNormSq (P : Problem) (j : Nat) : Rat :=
  (Array.range P.m).foldl (fun s i => s + P.K[i]![j]! * P.K[i]![j]!) 0

def rowNormSq (P : Problem) (i : Nat) : Rat :=
  (Array.range P.n).foldl (fun s j => s + P.K[i]![j]! * P.K[i]![j]!) 0

/-- `absorbed` and `unabsorbed` of `PrimaProofs/LP.lean`, for column `j`. -/
def split (P : Problem) (j : Nat) (r : Rat) : Rat × Rat :=
  if r > 0 then (match P.lower[j]! with | some a => (a * r, 0) | none => (0, r))
  else if r < 0 then (match P.upper[j]! with | some b => (b * r, 0) | none => (0, r))
  else (0, 0)

/-- The squared Euclidean norm of how far `x` leaves its box. -/
def boxViolationSq (P : Problem) (x : Array Rat) : Rat :=
  (Array.range P.n).foldl (init := 0) fun v j =>
    let lo := match P.lower[j]! with | some a => max (a - x[j]!) 0 | none => 0
    let hi := match P.upper[j]! with | some b => max (x[j]! - b) 0 | none => 0
    v + lo * lo + hi * hi

/-- The squared Euclidean norm of how far `y` leaves the dual cone. -/
def coneViolationSq (P : Problem) (y : Array Rat) : Rat :=
  (Array.range P.m).foldl (init := 0) fun v i =>
    if i < P.numEq then v else v + (max (-y[i]!) 0) ^ 2

def primalResidualSq (P : Problem) (x : Array Rat) : Rat :=
  let kx := P.Kx x
  (Array.range P.m).foldl (init := 0) fun s i =>
    if i < P.numEq then s + (kx[i]! - P.q[i]!) ^ 2
    else s + (max (P.q[i]! - kx[i]!) 0) ^ 2

def feasible (P : Problem) (x : Array Rat) : Bool :=
  P.boxViolationSq x == 0 && P.primalResidualSq x == 0

def dot (a b : Array Rat) : Rat := (a.zip b).foldl (fun s (u, v) => s + u * v) 0

def normSq (a : Array Rat) : Rat := dot a a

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
  let x ← nums cfg.round (← field s "primal")
  let y ← nums cfg.round (← field s "dual")
  let rc ← nums cfg.round (← field s "reduced_costs")
  let boxSq := P.boxViolationSq x
  let coneSq := P.coneViolationSq y
  let pRes := P.primalResidualSq x
  let r := (P.Kty y).zipWith (fun kty cj => cj - kty) P.c
  let mut dRes : Rat := 0
  let mut dual : Rat := P.offset + Problem.dot P.q y
  for j in [0:P.n] do
    let (ab, un) := P.split j r[j]!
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

/-- A `PrimalInfeasible` solve: the Farkas test of `Certificates.primalInfeasibility`. -/
def checkFarkas (P : Problem) (y : Array Rat) (tol declared : Rat) : Outcome := Id.run do
  let r := (P.Kty y).map (- ·)
  let mut value := Problem.dot P.q y
  let mut resSq : Rat := 0
  let mut maxColSq : Rat := 0
  for j in [0:P.n] do
    let (ab, un) := P.split j r[j]!
    value := value + ab
    let cn := P.colNormSq j
    maxColSq := max maxColSq cn
    if cn != 0 then resSq := resSq + un * un / cn
  let mut coneSq : Rat := 0
  for i in [P.numEq:P.m] do
    if y[i]! < 0 then coneSq := coneSq + y[i]! * y[i]!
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

/-- A `DualInfeasible` solve: the recession test of `Certificates.dualInfeasibility`. -/
def checkRay (P : Problem) (d : Array Rat) (tol declared : Rat) : Outcome := Id.run do
  let cd := Problem.dot P.c d
  let kd := P.Kx d
  let mut rowSq : Rat := 0
  for i in [0:P.m] do
    let v := if i < P.numEq then kd[i]! else min kd[i]! 0
    let rn := P.rowNormSq i
    if rn != 0 then rowSq := rowSq + v * v / rn
  let mut boundSq : Rat := 0
  for j in [0:P.n] do
    let dj := d[j]!
    if (dj > 0 && P.upper[j]!.isSome) || (dj < 0 && P.lower[j]!.isSome) then
      boundSq := boundSq + dj * dj
  let dSq := Problem.normSq d
  let valueOk := cd < 0 && dSq > 0
  let shortSq := if dSq > 0 then (rowSq + boundSq) / dSq else 0
  let shortOk := shortSq ≤ tol * tol
  -- The hypothesis `unbounded` needs and the test does not establish: a feasible point. Only
  -- the obvious candidate is tried.
  let x0 := (Array.range P.n).map fun j =>
    let lo := match P.lower[j]! with | some a => max a 0 | none => 0
    match P.upper[j]! with | some b => min b lo | none => lo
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

/-- A solve a fixture holds: where it is, the tolerance it was run at, the infeasibility
tolerance it declared a certificate at, and the one this checker holds that certificate to.

`scala` and `mixed` end at 1e-9 (a mixed solve that ends `Optimal` has always been refined), and
certify at `infeasibilityTolerance`, 1e-8: the mixed driver re-tests a device certificate in
double precision at the caller's tolerance before it returns one.

`float32` is PDHG on the single-precision kernels at 1e-5, and declares certificates at 1e-8 as
well, but measures them from float32 products. Prima itself does not trust such a certificate
at 1e-8: `MixedPrecision` loosens the device's tolerance to `reducedTolerance`, 1e-5, for that
reason, and re-tests. So by default a `float32` certificate is held to 1e-5 here, and a
shortfall between 1e-8 and 1e-5 is reported; `--strict` holds it to 1e-8. -/
structure Solve where
  name : String
  path : List String
  eps : Rat
  declaredTol : Rat
  checkedTol : Bool → Rat   -- by `strict`

def solveTable : Array Solve :=
  let e (k : Nat) : Rat := 1 / 10 ^ k
  #[{ name := "scala", path := ["scala"], eps := e 9, declaredTol := e 8, checkedTol := fun _ => e 8 },
    { name := "float32", path := ["float32"], eps := e 5, declaredTol := e 8,
      checkedTol := fun strict => if strict then e 8 else e 5 },
    { name := "mixed", path := ["mixed", "solution"], eps := e 9, declaredTol := e 8,
      checkedTol := fun _ => e 8 }]

def checkFile (cfg : Config) (path : System.FilePath) : IO Bool := do
  let text ← IO.FS.readFile path
  let result : Except String (Bool × Array String) := do
    let j ← Json.parse text
    let P ← parseProblem cfg.round j
    let mut ok := true
    let mut out := #[]
    for sv in solveTable do
      let some s := sv.path.foldlM (fun v k => (v.getObjVal? k).toOption) j | continue
      let status ← (← field s "status").getStr?
      let tol := sv.checkedTol cfg.strict
      let outcome? : Option Outcome ← match status with
        | "Optimal" => some <$> checkOptimal cfg P s sv.eps
        | "PrimalInfeasible" => do
          pure (some (checkFarkas P (← nums cfg.round (← field s "certificate")) tol
            sv.declaredTol))
        | "DualInfeasible" => do
          pure (some (checkRay P (← nums cfg.round (← field s "certificate")) tol
            sv.declaredTol))
        | _ => pure none
      match outcome? with
      | none => out := out.push s!"  {sv.name}: {status}, nothing to check"
      | some o =>
        out := out.push s!"  {sv.name}: {status}"
        out := out ++ o.lines
        ok := ok && o.ok
    pure (ok, out)
  match result with
  | .error e =>
    IO.println s!"FAIL {path.fileName.getD ""}: {e}"
    pure false
  | .ok (ok, out) =>
    IO.println s!"{if ok then "ok  " else "FAIL"} {path.fileName.getD ""}"
    out.forM IO.println
    pure ok

end FixtureCheck

def main (args : List String) : IO UInt32 := do
  let cfg : FixtureCheck.Config :=
    { round := !args.contains "--decimal", strict := args.contains "--strict" }
  let dir : System.FilePath :=
    (args.filter (!·.startsWith "--")).head?.getD "../fixtures/lp"
  let files := (← dir.readDir).filter (·.fileName.endsWith ".json")
    |>.map (·.path) |>.qsort (·.toString < ·.toString)
  if files.isEmpty then
    IO.eprintln s!"no fixtures in {dir}"
    return 1
  let mut failed := #[]
  for f in files do
    unless ← FixtureCheck.checkFile cfg f do failed := failed.push (f.fileName.getD "")
  IO.println ""
  if failed.isEmpty then
    IO.println s!"all {files.size} fixtures pass ({if cfg.round then "binary64" else "decimal"} \
      data{if cfg.strict then ", strict" else ""})"
    return 0
  else
    IO.println s!"{failed.size} of {files.size} fixtures fail: {failed.toList}"
    return 1
