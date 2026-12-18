# Prima in Rust

A port of Prima to Rust, aiming at parity with the Scala implementation and held to the same
answers: `prima-core/tests/conformance.rs` reads everything in `../fixtures` and checks it
against what Scala computed.

```bash
cargo test
```

## Status

| Piece | State |
| --- | --- |
| Sparse matrix (CSR from triplets, transpose, products) | done |
| `LpProblem` and `LpBuilder` (equalities first, ranges split, `<=` negated) | done |
| KKT evaluation | done, reproduces Scala's on every fixture |
| MPS reader | done, parses `tiny` and TIMES demo12 to Scala's checksums |
| Ruiz and Pock-Chambolle scaling | done |
| Infeasibility and unboundedness certificates | done |
| Restarted PDHG: adaptive step, averages, restarts, primal weight, warm start, time limit | done, takes Scala's exact path on every fixture |
| Presolve and postsolve with duals | done, same reduced problem and restored answer as Scala, bit for bit |
| Branch-and-bound MILP: margin-corrected pruning, warm-started children, time limit | done, explores Scala's tree node for node on every MILP fixture |
| Python bindings (`prima-py`, the `prima-lp` package): `linprog` in scipy's shape, MILP | done, Scala's bits on the shared fixtures from Python too |
| WebAssembly build and JavaScript package (`prima-wasm`, `prima-lp` on npm) | done, Scala's bits on the shared fixtures in WebAssembly too |
| Kernel backends (`kernels`): float64 reference and float32, behind one `Kernels` trait | done, the float32 path takes Scala's single-precision steps bit for bit |
| Mixed precision (`mixed_precision`): a float32 pass, then a warm-started float64 refinement | done, Scala's two passes, iterations and answer on every fixture |
| Modelling layer (`model`): named variables, expressions with operators, constraints, duals in the caller's rows, maximisation | done, compiles Scala's problems bit for bit and reads back the same answers |
| SIMD kernels (`SimdKernels<LANES>`): the reductions widened to 2, 4 or 8 lanes, the rest the scalar arithmetic | done, held to Scala's answers within solver tolerance on every fixture (a reordered sum cannot match bits); opt-in, see `examples/simd_bench.rs` |

## Same path, not just the same answer

`pdhg_takes_scalas_path_on_every_fixture` requires the Rust solver to take exactly as many
iterations and restarts as the Scala one on each fixture. Two things had to be true for that:

- The solver's only transcendental functions are computed identically in both: `pow` through
  fdlibm (Java's `StrictMath.pow`, the `libm` crate here), `hypot` from correctly rounded IEEE
  operations, and no logarithm. `Math.pow` and `f64::powf` differ in the last bit often enough to
  send six of seventeen fixtures down a different path. See `src/reproducible.rs`.
- `min` and `max` follow Java's `Math.min` and `Math.max`, NaN and signed zeros included
  (`reproducible::{min, max}`). Rust's `f64::min(NaN, x)` returns `x`; Java's returns NaN. The
  step-size rule meets that case on its first iteration, `0 * inf` when the curvature limit is
  infinite, and Rust doubled the step where Java kept it.
- Branch-and-bound rounds the way `java.lang.Math.round` does, ties towards positive infinity
  (`reproducible::java_round`); `f64::round` breaks them away from zero.
- The fixtures are read with serde_json's `float_roundtrip`, without which a coefficient can
  come in an ulp off.

The conformance tests now compare objectives, primal, dual and reduced-cost vectors bit for bit,
not to a tolerance: a 1e-9 tolerance is what let the `min` difference through.
