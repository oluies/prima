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
| Presolve and postsolve with duals | next |
| Modelling layer, branch-and-bound MILP, SIMD kernels | later, for parity |

## Same path, not just the same answer

`pdhg_takes_scalas_path_on_every_fixture` requires the Rust solver to take exactly as many
iterations and restarts as the Scala one on each fixture. Two things had to be true for that:

- The solver's only transcendental functions are computed identically in both: `pow` through
  fdlibm (Java's `StrictMath.pow`, the `libm` crate here), `hypot` from correctly rounded IEEE
  operations, and no logarithm. `Math.pow` and `f64::powf` differ in the last bit often enough to
  send six of seventeen fixtures down a different path. See `src/reproducible.rs`.
- The fixtures are read with serde_json's `float_roundtrip`, without which a coefficient can
  come in an ulp off.
