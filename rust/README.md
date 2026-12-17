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
| Scaling, restarted PDHG | next |
| Presolve and postsolve with duals | after PDHG |
| Modelling layer, branch-and-bound MILP, SIMD kernels | later, for parity |
