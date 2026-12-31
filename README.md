# Prima

[![Maven Central](https://img.shields.io/maven-central/v/io.github.oluies/prima-core_3?label=Maven%20Central)](https://central.sonatype.com/namespace/io.github.oluies)
[![PyPI](https://img.shields.io/pypi/v/prima-lp?label=PyPI)](https://pypi.org/project/prima-lp/)
[![npm](https://img.shields.io/npm/v/prima-lp?label=npm)](https://www.npmjs.com/package/prima-lp)
[![crates.io](https://img.shields.io/crates/v/prima-lp?label=crates.io)](https://crates.io/crates/prima-lp)

A first-order linear programming solver: restarted PDHG (the PDLP family) with presolve, duals
and a modelling layer on top. Written in Scala 3 for the JVM and Scala.js, with a Rust port in
[`rust/`](rust/) held to the Scala implementation bit for bit. Over the Rust port sit Python
bindings ([`rust/prima-py`](rust/prima-py/)) and a WebAssembly build for JavaScript
([`rust/prima-wasm`](rust/prima-wasm/js/)), both published as `prima-lp`.

The LP core is also ported to C++17 ([`cpp/`](cpp/)) and to SPARK Ada ([`ada/`](ada/)), each
held to the same answers, and [`lean/`](lean/) has Lean 4 proofs about the checks the solver
reports its statuses from. [Implementations](#implementations) says what each one covers.

Prima started inside [noaidi](https://github.com/oluies/noaidi), a port of PyPSA to Scala, and was
moved here with its git history. Its packages, `org.noaidi.prima` and `org.noaidi.model` there,
are `io.github.oluies.prima` and `io.github.oluies.prima.model` here, matching the Maven group.

Try it in the browser: the [Prima playground](https://oluies.github.io/prima/playground.html) solves LPs and
MILPs in the page, from the same Scala sources compiled to JavaScript, and can check each answer
against HiGHS there.

The [benchmarks](https://oluies.github.io/prima/benchmarks.html) time the same solve in six
implementations and on several threads, compare Prima with HiGHS, and show where the time goes.

## Modules

| Module | What it is | Published |
| --- | --- | --- |
| `prima-core` | LP model, sparse matrix, kernel interface, restarted PDHG, presolve and postsolve with duals, KKT checks, branch-and-bound for MILP. No third-party dependencies. | JVM and Scala.js |
| `prima-model` | Modelling layer: named variables, linear expressions, constraints, duals in the caller's own terms. Solved by whichever `LpSolver` it is handed. | JVM and Scala.js |
| `prima-mps` | MPS reader for the standard LP corpora. | JVM and Scala.js |
| `prima-zio` | ZIO effect boundary: solves on the blocking pool, cooperative interruption. | JVM |
| `prima-ojalgo` | ojAlgo behind the same solver interface, as a CPU fallback and correctness oracle. | JVM |
| `prima-ortools` | OR-Tools (GLOP, PDLP and HiGHS) behind the same interface, as a further oracle. | not published: its natives are per platform |
| `prima-validation` | Prima against ojAlgo over a ladder of instances, and the TIMES demo12 model. | no |
| `prima-netlib` | The Netlib LP corpus, downloaded on first run. Not in the root build. | no |
| `prima-playground` | The [browser playground](https://oluies.github.io/prima/playground.html): edit an MPS model, solve it in the page, see the solution, the duals, the convergence and, in two variables, the feasible region, and check the answer against HiGHS. Scala.js and Laminar over `prima-core` and `prima-mps`. | no: deployed to GitHub Pages |
| `prima-cyfra` | GPU spike: the `Kernels` operations on Vulkan through Cyfra. Correct, and far too slow. Not in the root build. | no |
| `prima-examples` | Runnable examples, each with a test that asserts its answer. | no |

## Installing

The latest release is **0.7.1** (2026-12-31), published from one tag to all four registries.

| For | Package | Coordinates |
| --- | --- | --- |
| Scala, JVM | [Maven Central](https://central.sonatype.com/namespace/io.github.oluies) | `io.github.oluies:prima-core_3:0.7.1` |
| Scala.js | Maven Central | `io.github.oluies:prima-core_sjs1_3:0.7.1` |
| Python 3.10+ | [PyPI](https://pypi.org/project/prima-lp/) | `prima-lp==0.7.1` |
| JavaScript (Node 20+, browsers) | [npm](https://www.npmjs.com/package/prima-lp) | `prima-lp@0.7.1` |
| Rust | [crates.io](https://crates.io/crates/prima-lp) | `prima-lp = "0.7"` |

### Scala, from Maven Central

Needs **Scala 3.10 or later**, because the artifacts carry 3.10 TASTy and an older compiler
cannot read it, and **JDK 21 or later**.

```scala
// sbt
libraryDependencies ++= Seq(
  "io.github.oluies" %% "prima-core"  % "0.7.1",
  "io.github.oluies" %% "prima-model" % "0.7.1",   // the modelling layer, optional
)
```

```scala
//> using dep io.github.oluies::prima-core:0.7.1   // scala-cli
```

| Module | What it adds | JVM | Scala.js |
| --- | --- | --- | --- |
| `prima-core` | the solver: PDHG, presolve, duals, branch-and-bound | `prima-core_3` | `prima-core_sjs1_3` |
| `prima-model` | named variables, expressions, constraints, duals | `prima-model_3` | `prima-model_sjs1_3` |
| `prima-mps` | MPS reader | `prima-mps_3` | `prima-mps_sjs1_3` |
| `prima-zio` | ZIO effects, interruption | `prima-zio_3` | |
| `prima-ojalgo` | ojAlgo behind the same `LpSolver` | `prima-ojalgo_3` | |

`prima-core` has no third-party dependencies. Its SIMD kernels use `jdk.incubator.vector` and
are opt-in: only a caller that constructs `VectorKernels` needs
`--add-modules=jdk.incubator.vector` on the JVM.

A large solve can use several threads, on the JVM, and gives the same answer to the last bit:

```scala
val kernels = ParallelKernels(4)   // io.github.oluies.prima.kernels
try Pdhg.solveWith(problem, params, kernels)
finally kernels.close()
```

Four threads made a solve of scigrid-de, a power-system model of 60,552 columns, 2.4 times as fast,
and one of TIMES demo12, which has 4,485, 1.8 times. More threads added little. They spin between
operations and need cores to themselves: with several solves running at once this was up to twice
as slow as the default, so there, run each solve on one thread.

**Scala.js** needs **Scala.js 1.23.0 or later**, which the artifacts are built with; an older
linker fails with missing classes. Name the platform artifact: `%%%` in sbt where the Scala.js
plugin provides it, the explicit suffix where it does not, and `::` before the version in
scala-cli.

```scala
libraryDependencies += "io.github.oluies" %%% "prima-core" % "0.7.1"           // sbt with %%%
libraryDependencies += "io.github.oluies" %  "prima-core_sjs1_3" % "0.7.1"    // sbt without it
```

```scala
//> using dep io.github.oluies::prima-core::0.7.1   // scala-cli, with --js
//> using jsVersion 1.23.0
```

### Python, from PyPI

```bash
pip install prima-lp       # or: uv add prima-lp
```

Wheels for Linux (x86_64, aarch64), macOS (arm64, x86_64) and Windows (x64), one per platform
for every CPython from 3.10. It imports as `prima_lp`; see [Python](#python).

### JavaScript, from npm

```bash
npm install prima-lp
```

Node 20 or later, or any browser with WebAssembly; call `await init()` once before solving.
See [JavaScript](#javascript).

### Rust, from crates.io

```toml
[dependencies]
prima-lp = "0.7"     # or: cargo add prima-lp
```

It imports as `prima_lp`. One dependency, `libm`, and it builds for `wasm32-unknown-unknown`
too. See [Rust](#rust).

## Using it

A dispatch problem in the modelling layer, with the price the load sets:

```scala
import io.github.oluies.prima.model.Model
import io.github.oluies.prima.{Pdhg, PdhgParams}

val m    = Model("dispatch")
val coal = m.variable("coal", 0.0, 100.0)
val gas  = m.variable("gas", 0.0, 50.0)
val load = m.subjectTo("load", coal + gas === 120.0)
m.minimise(coal * 30.0 + gas * 60.0)

val answer = m.solve(Pdhg.Solver(PdhgParams(epsAbs = 1e-9, epsRel = 1e-9)))
answer(coal)       // 100.0
answer.dual(load)  // 60.0: gas is the marginal unit
```

`modules/prima-examples` has this and two more: the same problem through the low-level
`LpProblem.builder`, and an LP read from MPS text, presolved, solved and restored with its KKT
error against the original problem. Run one with:

```bash
sbt "primaExamples/runMain io.github.oluies.prima.examples.ModelExample"
```

### The Halpern method

A newer form of the method, restarted Halpern PDHG, can be chosen instead of the default. It is in
Scala from 0.5.0, and in Rust, Python and JavaScript from 0.6.0; use 0.6.1 or later, as
it could stall at tight tolerances before, and 0.6.2 or later on float32 kernels. The Blood port has it too.

```scala
Pdhg.solve(problem, PdhgParams(method = PdhgMethod.Halpern))
```

```rust
solve(&problem, &PdhgParams { method: PdhgMethod::Halpern, ..Default::default() })
```

```python
linprog(c, A_ub, b_ub, method="halpern")
```

```js
linprog(problem, { method: "halpern" })
```

On 15 variants of five real models it took 1.8 times fewer iterations at a tolerance of 1e-4 and 2.4
times fewer at 1e-6, over those both methods solved. In Scala, on one thread, demo12 was 3.5 times as
fast at 1e-4, and scigrid-de 1.4 times at 1e-4 and 2.2 times at 1e-6; in Rust demo12 was 2.8 times as
fast. It is not always faster: one variant took a third more iterations.

Its answers are as accurate as the tolerance asks, but not bit for bit those of the default. Scala
and Rust give the same bits as each other, and so does `ParallelKernels`. [References](#references) has the papers.

### HiGHS instead of Prima

[HiGHS](https://highs.dev) is a simplex and interior-point solver. On small and medium problems it
is far faster than a first-order method, and it is a check on Prima's answer. Every
implementation can hand it the same problem and take the answer back in the same types. It is
always optional: nothing is installed or compiled for it unless you ask.

| Language | Call | Where HiGHS comes from |
| --- | --- | --- |
| Scala | `OrToolsSolver.highs()`, in `prima-ortools`, which is not published | inside OR-Tools |
| Python | `linprog(..., method="highs")` | SciPy, already a dependency |
| JavaScript | `linprog` from `prima-lp/highs` | the npm package `highs` |
| Rust | `prima_lp::highs::solve`, with the feature `highs` | compiled from source |
| C++ | `prima::SolveWithHighs`, with `-DPRIMA_HIGHS=ON` | an installed HiGHS |
| SPARK Ada | `Prima.Highs.Solve`, outside the proved code | an unpacked HiGHS release |
| Blood | `prima_highs.solve` | an unpacked HiGHS release |

All report duals except Scala: OR-Tools 9.15 returns wrong ones for HiGHS, so they are `NaN`.
Python and JavaScript also take integer variables. HiGHS drops any coefficient of 1e-12 or less, so
a problem with one is refused; through OR-Tools the limits are tighter, and the scaladoc of
`OrToolsSolver.highs` gives them. The published packages have had this since 0.4.0.

## Building and testing

sbt 2 and a JDK from 21 up. The JVM tests fork with `--add-modules=jdk.incubator.vector` for the
SIMD kernels.

```bash
sbt testFull                       # the aggregated modules
sbt crossJs                        # the Scala.js suites
sbt primaOrtools/testFull          # OR-Tools oracle, needs its natives for your platform
sbt primaNetlib/testFull           # Netlib, downloads the corpus on first run
```

Use `testFull` rather than `test`: under sbt 2 `test` is incremental and can pass having run
nothing. CI runs every suite above except Netlib under `-Werror` on JDK 21, 25 and 27, plus a
JDK 28 early-access leg that reports without gating, and checks that the expected number of
tests actually ran.

## Testing and validation

A solver can be wrong in several ways: the answer, the status it reports, one implementation
against another, or the code failing part way. No one method catches them all, so each has its
own.

| Question | Checked by | Leaves open |
| --- | --- | --- |
| Is the answer right? | Other solvers and published optima | Models unlike those tried |
| Do the implementations agree? | Shared fixtures, bit for bit | Inputs no fixture has |
| Does a status mean what it says? | Lean proofs and an exact re-check | The floating-point code |
| Can the code fail at run time? | SPARK, Stainless and Kani proofs | What each proof does not cover |
| Does a fixed bug stay fixed? | A regression test in each language that had it | Bugs nobody has found |
| Did the checks run? | Minimum counts in CI | Whether they are the right checks |

### The answer, against other solvers

These share no code with Prima. Objectives are compared, not solutions, since a problem can have
many optimal points.

- **ojAlgo** (`prima-validation`): its simplex solver on a ladder of LPs and random sparse ones,
  to a relative 1e-6, and its mixed-integer solver on random MILPs. Branch-and-bound on a
  first-order method prunes with inexact bounds, so an exact solver is the check that no better
  answer was thrown away.
- **OR-Tools** (`prima-ortools`): GLOP and PDLP.
- **HiGHS**, in every language: on random problems and Prima's own in Scala and Python, and on all
  32 shared LP fixtures in the others.
- **Netlib** (`prima-netlib`): when Prima claims an optimum it has to be the published one, and
  it may never claim one for the infeasible problems. It does not solve them all; a named subset
  has to be solved. The corpus is a download, so this is run by hand and not in CI.
- **TIMES demo12**, an IEA-ETSAP energy-system model of 3,233 rows: the objective against the
  value HiGHS and GAMS/CPLEX agree on, and the dual against the original problem through presolve.
  The model data is CC BY 4.0; see `modules/prima-validation/src/test/resources/times/demo12/`.

### The implementations, against each other

Scala exports `fixtures/`: LPs, MILPs, MPS files and models, with the answers it reaches. The
ports and bindings are held to those files bit for bit, iteration counts included, and the ports
to the certificates of infeasible and unbounded problems too. CI also has Scala compute the fixtures again and fails if one changes, so
an edit to Scala cannot leave the others agreeing with answers it no longer gives.
[Implementations](#implementations) says what each one covers.

### The status, by proof

`lean/` proves in Lean 4 that the certificate and KKT checks mean what Prima reports from them:
infeasible, unbounded (given a feasible point) or optimal. It also re-checks every answer and
certificate in the LP fixtures in exact rational arithmetic. At the tolerance Prima accepts, a
certificate of infeasibility proves less than an exact one: that no feasible point lies within an
explicit radius, not that none exists. The proofs are about the mathematics of the checks, not
about any implementation's code or its floating point.

### The code, by proof

| Tool | On | Proves | For |
| --- | --- | --- | --- |
| [SPARK](ada/README.md) | the Ada port of the core | no overflow, bad index, division by zero or uninitialised read | all inputs |
| [Stainless](stainless/README.md) | the loops of the Scala reference kernels | bounds and termination; a primal step lands in its box or is NaN; a dual step keeps an inequality's multiplier non-negative; three sums in one pass equal the separate ones | arrays of any size, given matching lengths and a well-formed matrix |
| [Kani](#rust) | six properties of the Rust core | bounds, the same two facts about the steps, and which MPS tokens are plain decimals | small sizes only |

SPARK proves a port, so it says nothing directly about the Scala or Rust code; the fixtures are
what tie the port to them. Stainless and Kani read the source that is compiled and shipped. The
C++ port is checked with sanitizers, clang-tidy and cppcheck instead.

### Keeping the checks honest

- CI fails if fewer tests, theorems, proofs or fixtures ran than expected, so a suite that
  quietly stops running does not pass.
- Checkers are tested on what they must refuse: the Lean one on malformed fixtures, and the
  Stainless and Kani contracts were each tried against code broken on purpose.
- A fix starts from a test that fails without it. Where the same code exists in several
  languages, so does the test.

### What none of this shows

That Prima converges on your model. First-order methods can be slow on some problems, and then
Prima reports that it hit its iteration limit, not an answer.

Large TIMES models expose a known weakness of PDLP-family solvers: their objective is a single
variable defined by a chain of equality rows, which leaves the method almost no cost signal.
Substituting that chain away moves the costs onto the columns that incur them, and turns a
diverging solve into a converging one. Doing that inside presolve is planned work.

## Implementations

Scala is the reference. It exports `fixtures/`: problems in canonical form with the answers it
reaches, and every other implementation is tested against those files.

| | Where | Covers | Against the fixtures | Published |
| --- | --- | --- | --- | --- |
| Scala 3 | `modules/` | everything | writes them | Maven Central, JVM and Scala.js |
| Rust | `rust/prima-core` | everything | bit for bit, same iterations and restarts | crates.io |
| Python | `rust/prima-py` | bindings over Rust | Scala's exact bits | PyPI |
| JavaScript | `rust/prima-wasm` | Rust as WebAssembly | Scala's exact bits | npm |
| C++17 | `cpp/` | LP core and MPS reader | bit for bit | no |
| SPARK Ada | `ada/` | LP core | bit for bit | no |
| Blood | `blood/` | LP core, an experiment on a pre-alpha compiler | bit for bit | no |
| Lean 4 | `lean/` | proofs, and an exact re-check | checks Scala's answers | no |

"LP core" is the sparse matrix, the LP problem, scaling, restarted PDHG, KKT evaluation, the
infeasibility certificates and presolve. The C++, SPARK and Blood ports leave out mixed precision,
the SIMD kernels, branch-and-bound and the modelling layer, C++ and SPARK also the Halpern method,
and SPARK and Blood also the MPS reader, warm starts, time limits and cancellation.

Bit for bit covers the solution of an optimal solve, with its status, iterations and restarts,
and in the Rust, C++, SPARK and Blood ports the certificate of an infeasible or unbounded one.

## Rust

`rust/` is a port of Prima to Rust, aiming at parity with the Scala implementation and held to
it: the Scala side exports fixtures to `fixtures/` -- problems in canonical form with the answers
Scala reaches -- and `rust/prima-core/tests/conformance.rs` checks the Rust code against them.

So far: the sparse matrix, `LpProblem` and its builder, the MPS reader, KKT evaluation, scaling,
the infeasibility certificates, restarted PDHG on float64 or float32 kernels, mixed precision,
presolve with postsolve, branch-and-bound, the modelling layer and SIMD kernels.
On every fixture the Rust solver takes **exactly** the Scala one's path, the same iterations and
restarts, and the MILP search the same tree, not merely the same answer; `rust/README.md` says
what that took. The SIMD kernels are there too, opt-in and held to Scala's answers within
tolerance rather than bit for bit, since a widened sum adds in a different order.

```bash
cd rust && cargo test
```

Six properties of the core are also proved with [Kani](https://model-checking.github.io/kani/),
a bounded model checker, for every input within small stated bounds and not only for the inputs
a test tries: the matrix-vector product and the row maxima read nothing out of bounds on any
well-formed matrix of 2 by 2 with up to three entries; a primal step lands inside its box and a
dual step keeps an inequality's multiplier non-negative, for any numbers up to 1e100; and the
MPS reader's test for a plain decimal accepts every string of digits, signed or not, and nothing made of other
characters, for tokens of up to six bytes. The harnesses are the `proofs` modules beside the
code, compiled only under Kani.

```bash
cargo install --locked kani-verifier --version 0.69.0 && cargo kani setup   # once
cd rust/prima-core && cargo kani                                            # about four minutes
```

That is far short of what the SPARK port proves, which is every run-time check in the core.
Kani could not finish the proofs tried for `from_triplets`, `from_csr`, `scaled_by` and the fused
reductions within seven minutes each at the smallest useful bounds, so those rest on the tests alone. The
likely causes, not measured one by one, are the standard library's sort, the formatting of
numbers into error messages, and proving two sequences of floating-point products equal.

It is on crates.io as [`prima-lp`](https://crates.io/crates/prima-lp) (`prima-core` and `prima`
were taken), imported as `prima_lp`; the directory keeps its name. Its documentation is on
[docs.rs](https://docs.rs/prima-lp).

## C++

`cpp/` is a port of Prima's LP core to C++17, following the Rust port function by function and
held to the same fixtures: the sparse matrix, `LpProblem` and its builder, KKT evaluation, the
certificates, scaling, restarted PDHG on float64, presolve with postsolve, and the MPS reader.
On every fixture it takes Scala's path and reaches Scala's answer bit for bit. It builds with
DuckDB 2.0's tooling (CMake settings, Makefile targets, clang-format 11.0.1, Catch2). It is
written with MISRA C++:2023 in view and checked with clang-tidy, cppcheck and the sanitizers,
which cover part of that standard; this is not a certified compliance claim.
[`cpp/MISRA.md`](cpp/MISRA.md) records rule by rule what is checked, what was reviewed by hand
and where the code deviates. `cpp/README.md` has the details.

```bash
cd cpp && make && build/release/test/run
```

## SPARK

`ada/` ports the core to SPARK Ada: the sparse matrix, the LP, scaling, KKT evaluation, the
certificates, restarted PDHG and presolve. gnatprove proves it free of run-time errors (SPARK
Silver: 1,831 checks, none unproved), and it is held to the same fixtures as the Rust port, bit
for bit. That is a proof that the code cannot overflow, index out of range or divide by zero,
not that it computes the right answer; the fixtures are the evidence for that. `ada/README.md`
says what is proved, the one assumption and the one body outside SPARK, and where it departs
from Scala to make the proofs go through.

```bash
cd ada && alr build && alr exec -- gnatprove -P prima_spark.gpr -j0   # the proofs take minutes
cd tests && alr build && ./bin/conformance ../../fixtures/lp
```

## Lean

`lean/` is a Lake project on Lean 4 and Mathlib. `PrimaProofs/` holds the theorems; `fixturecheck`
re-verifies every fixture's answer and certificate in exact rational arithmetic and exits
non-zero on a failure.

```bash
cd lean && lake exe cache get && lake build && lake exe fixturecheck
```

## Python

`rust/prima-py` is a Python package, `prima-lp`, over the Rust port: `linprog` in the shape of
`scipy.optimize.linprog`, dense or `scipy.sparse` input, duals in scipy's sign convention, and
`integrality` for branch-and-bound.

```python
from prima_lp import linprog

res = linprog(c=[30, 60], A_eq=[[1, 1]], b_eq=[120], bounds=[(0, 100), (0, 50)])
res.x, res.eqlin_marginals   # (array([100., 20.]), array([60.]))
```

With `prima-lp[pypsa]`, `prima_lp.linopy` makes it the solver behind linopy and PyPSA:
`optimize(network)` in place of `network.optimize()`.

It is built with PyO3 and maturin against the stable ABI, so one wheel per platform covers
CPython 3.10 and later. The solve releases the interpreter and stops on Ctrl-C. Its tests check
it against scipy's HiGHS, and on the shared fixtures they require Scala's exact bits.
`rust/prima-py/README.md` has the details. Install it with `pip install prima-lp`.

## JavaScript

`rust/prima-wasm` compiles the Rust port to WebAssembly, and `rust/prima-wasm/js` is an npm
package, also `prima-lp`, with the same `linprog` as the Python one. It runs in Node 20+ and in
browsers, and the module is about 125 KB.

```js
import { init, linprog } from "prima-lp";

await init();
const res = linprog({ c: [30, 60], A_eq: [[1, 1]], b_eq: [120], bounds: [[0, 100], [0, 50]] });
res.eqlinMarginals;   // Float64Array [60.0000000000...]
```

A solve blocks the thread that calls it, so in a browser it belongs in a Web Worker. On the
shared fixtures the WebAssembly build reaches Scala's bits too: WebAssembly's floating point is
IEEE 754 throughout, and the solver's only transcendental function is fdlibm's `pow` in pure
Rust. The `clock` module swaps `std::time::Instant`, which panics on `wasm32-unknown-unknown`,
for `performance.now()`. `rust/prima-wasm/js/README.md` has the details. Install it with `npm install prima-lp`.

## References

The methods Prima implements, and where they come from:

- **PDHG.** A. Chambolle and T. Pock, "A First-Order Primal-Dual Algorithm for Convex Problems with
  Applications to Imaging", *Journal of Mathematical Imaging and Vision* 40 (2011), 120-145.
  [doi:10.1007/s10851-010-0251-1](https://doi.org/10.1007/s10851-010-0251-1)
- **PDLP, the default method.** D. Applegate, M. Díaz, O. Hinder, H. Lu, M. Lubin, B. O'Donoghue and
  W. Schudy, "Practical Large-Scale Linear Programming using Primal-Dual Hybrid Gradient" (2021).
  [arXiv:2106.04756](https://arxiv.org/abs/2106.04756). The scaling, the adaptive step, the restarts
  and the primal weight follow it.
- **Halpern's iteration.** B. Halpern, "Fixed points of nonexpanding maps", *Bulletin of the American
  Mathematical Society* 73 (1967), 957-961.
  [doi:10.1090/S0002-9904-1967-11864-0](https://doi.org/10.1090/S0002-9904-1967-11864-0). Each step is
  drawn back towards the starting point, by less every time.
- **Restarted Halpern PDHG.** H. Lu and J. Yang, "Restarted Halpern PDHG for Linear Programming"
  (2024). [arXiv:2407.16144](https://arxiv.org/abs/2407.16144)
- **cuPDLPx, whose restarts, constant step and primal weight the Halpern method takes.** H. Lu,
  Z. Peng and J. Yang, "cuPDLPx: A Further Enhanced GPU-Based First-Order Solver for Linear
  Programming" (2025). [arXiv:2507.14051](https://arxiv.org/abs/2507.14051)

## Contributing

`main` is protected: changes arrive as pull requests, and the required CI checks -- the source
checks, the JVM tests on JDK 21, 25 and 27, the validation reports, the Rust job, the Python job
on 3.10 and 3.15, the JavaScript job on Node 20 and 26, and the C++, SPARK, Lean, Kani and
Stainless jobs -- have to pass before one merges. The JDK 28 early-access leg and the Blood
job report without gating.

## Releasing

A `vX.Y.Z` tag on `main` runs `release.yml`, `release-python.yml`, `release-npm.yml` and
`release-crates.yml`, which publish to Maven Central, PyPI, npm and crates.io. PyPI, npm and
crates.io use trusted publishing, so no token is stored for them. [RELEASING.md](RELEASING.md) covers the one-time setup for each registry and
the steps for each release.

## Licence

Apache-2.0; see `LICENSE`. Two dependencies carry other licences: Cyfra, used only by the
unpublished `prima-cyfra` module, is LGPL-2.1; OR-Tools is Apache-2.0. The demo12 test model is
CC BY 4.0, attributed in its own directory.
