# prima-lp

A first-order linear programming solver: restarted PDHG, the PDLP family, with presolve,
duals, branch-and-bound for integer columns, mixed precision and a modelling layer. It is the
Rust port of [Prima](https://github.com/oluies/prima), held bit for bit to the Scala
implementation through shared fixtures, and the engine behind the `prima-lp` Python and npm
packages. Its one dependency is `libm`, for an exactly reproducible `pow` (and `web-time` on
WebAssembly, for a clock).

```toml
[dependencies]
prima-lp = "0.3"
```

```rust
use prima_lp::model::{Linear, Model};
use prima_lp::{PdhgParams, pdhg};

let mut m = Model::new("dispatch");
let coal = m.variable("coal", 0.0, 100.0);
let gas = m.variable("gas", 0.0, 50.0);
let load = m.subject_to("load", (coal + gas).equals(120.0));
m.minimise(coal * 30.0 + gas * 60.0);

let params = PdhgParams { eps_abs: 1e-9, eps_rel: 1e-9, ..Default::default() };
let answer = m.solve(|p| pdhg::solve(p, &params));
answer[coal];        // 100.0
answer.dual(load);   // 60.0: the price the load sets, gas being the marginal unit
```

## What is in it

- `pdhg`: restarted PDHG with an adaptive step, restarts, primal-weight updates, warm starts,
  time limits and infeasibility certificates.
- `presolve`: fixed and empty columns, empty and singleton rows, with duals mapped back.
- `milp`: branch-and-bound that prunes only with a margin scaled to each relaxation's own
  duality gap, and never reports `Optimal` on a relaxation that did not converge.
- `mixed_precision`: a float32 pass, then a double-precision refinement warm-started from it.
- `model`: variables, expressions with `+ - * /`, constraints, and duals in your own rows.
- `kernels`: the vector operations behind one trait, in float64, float32 and an opt-in SIMD
  form; `mps` reads MPS files.
- `highs`, behind the feature of that name: the same `LpProblem` solved by
  [HiGHS](https://highs.dev), a simplex solver, with the same `LpSolution` back. It is the faster
  choice for small and medium problems. The feature compiles HiGHS, so it needs CMake, a C++
  compiler and libclang.

## What to expect from a first-order method

PDHG converges to a tolerance, not to a vertex: an answer is accurate to about `eps_rel`, and on
a degenerate problem may sit inside an optimal face rather than at a corner. In exchange each
iteration is a pair of sparse matrix-vector products, and memory grows only with the nonzeros.
It compiles to `wasm32-unknown-unknown` as well, where its clock is `performance.now()`.

Apache-2.0.
