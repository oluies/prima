# prima-lp for JavaScript

Prima from JavaScript: a first-order linear programming solver (restarted PDHG, the PDLP family)
with presolve, duals and branch-and-bound for integer columns. It is the Rust port of
[Prima](https://github.com/oluies/prima), compiled to WebAssembly, and runs in Node 20+ and in
browsers. The whole module is about 125 KB.

```js
import { init, linprog } from "prima-lp";

await init();

// Dispatch 120 MW from coal (30/MWh, up to 100 MW) and gas (60/MWh, up to 50 MW).
const res = linprog({ c: [30, 60], A_eq: [[1, 1]], b_eq: [120], bounds: [[0, 100], [0, 50]] });
res.status;           // "Optimal"
res.x;                // Float64Array [100, 19.9999999999...]
res.eqlinMarginals;   // Float64Array [60.0000000000...]: gas is the marginal unit
```

The problem has the same fields as `scipy.optimize.linprog` and the Python `prima-lp`: `c`,
`A_ub`, `b_ub`, `A_eq`, `b_eq`, `bounds` and `integrality`.

- **Matrices** are dense arrays of rows, or CSR objects `{ indptr, indices, data, shape }`.
- **`bounds`** is one `[lo, hi]` pair for every column, or one pair per column, with `null`
  meaning no bound.
- **`integrality`** is non-zero for an integer column; a single number applies to all columns.
- **Options** go in a second argument: `tol`, `maxIterations`, `timeLimit` (seconds), `presolve`,
  `maxNodes`, `gap`, and `method`: `"halpern"` for restarted Halpern PDHG, a newer form of the
  method that needs fewer iterations on most large models and more on some.
- **The marginals** follow scipy's sign convention: each one is the derivative of the optimal
  objective with respect to its right-hand side.

`index.d.ts` has the types.

## What to expect

- **Accuracy:** PDHG converges to a tolerance, `tol` (1e-8 by default), not to a vertex. As
  above, the answer is accurate to about that tolerance, not to round-off.
- **Blocking:** a solve runs to completion on the thread that calls it. In a browser, call it
  from a Web Worker (`new Worker(url, { type: "module" })` can import this package as it is).
- **No interrupt:** use `timeLimit` to bound a solve.
- **Errors:** a malformed problem throws a `RangeError`, and one the solver rejects (NaN or
  infinite coefficients, an empty box) throws an `Error`. Neither damages the module: checks
  run before the solver, so it never panics.
- **Same answers as Scala:** on Prima's shared fixtures, the WebAssembly build takes the same
  iterations and reaches the same bits as the Scala and native Rust ones. The tests check this.

## HiGHS

`prima-lp/highs` has the same `init` and `linprog`, solved by [HiGHS](https://highs.dev), a
simplex solver. It is the faster choice for small and medium problems, and a check on Prima's
answer. It needs the npm package [`highs`](https://www.npmjs.com/package/highs), whose module
is 4 MB; nothing else in `prima-lp` imports it.

```bash
npm install prima-lp highs
```

```js
import { init, linprog } from "prima-lp/highs";

await init();
linprog({ c: [30, 60], A_eq: [[1, 1]], b_eq: [120], bounds: [[0, 100], [0, 50]] });
```

## Loading

`init()` loads the module once. In Node it reads the `.wasm` file next to `index.js`. In a
browser it fetches it from the same place, and a bundler that understands `new URL(...,
import.meta.url)` copies it into the build. You can also pass a URL, a `Response` or the bytes
yourself: `await init(bytes)`.

## Building

You need Rust with the `wasm32-unknown-unknown` target, and `wasm-pack`.

```bash
cd rust/prima-wasm/js
npm run build    # wasm-pack: ../src -> pkg/
npm install      # `highs`, for the tests of prima-lp/highs
npm test         # node --test
```

It is on npm as [`prima-lp`](https://www.npmjs.com/package/prima-lp):

```bash
npm install prima-lp
```
