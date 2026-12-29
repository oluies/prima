// prima-lp: Prima's Rust solver from JavaScript, through WebAssembly.
//
// `linprog` takes a problem the way scipy.optimize.linprog (and the Python `prima-lp`) does,
// builds Prima's canonical form -- equalities first, then `A_ub x <= b_ub` negated into
// `>=` rows, the matrix in CSR -- and hands it to the module built from `src/lib.rs`.
//
//   import { init, linprog } from "prima-lp";
//   await init();
//   const res = linprog({ c: [30, 60], A_eq: [[1, 1]], b_eq: [120], bounds: [[0, 100], [0, 50]] });
//   res.x;                // Float64Array [100, 20]
//   res.eqlinMarginals;   // Float64Array [60]: gas is the marginal unit

import wasmInit, { solveLp, solveMilp } from "./pkg/prima_wasm.js";
import { EMPTY, parse } from "./problem.js";

let ready = null;

/**
 * Load the WebAssembly module, once. In Node the bytes are read from beside this file; in a
 * browser or a bundler, `input` may be a URL, a `Response` or the bytes, and defaults to the
 * module's own URL.
 */
export function init(input) {
  ready ??= (async () => {
    if (input === undefined && typeof process !== "undefined" && process.versions?.node) {
      const { readFile } = await import("node:fs/promises");
      input = await readFile(new URL("./pkg/prima_wasm_bg.wasm", import.meta.url));
    }
    await wasmInit(input === undefined ? undefined : { module_or_path: input });
  })();
  return ready;
}

/**
 * Minimise `c . x` subject to `A_ub x <= b_ub`, `A_eq x = b_eq` and `bounds`; see index.d.ts.
 * Throws a `RangeError` for a malformed problem and an `Error` for one the solver rejects.
 */
export function linprog(problem, options = {}) {
  if (ready === null) throw new Error("call `await init()` before `linprog`");
  const {
    tol = 1e-8,
    maxIterations = 100_000,
    timeLimit = undefined,
    presolve = true,
    maxNodes = 100_000,
    gap = 1e-6,
    method = "prima",
  } = options;
  if (method !== "prima" && method !== "halpern") {
    throw new RangeError(`method must be "prima" or "halpern", got ${JSON.stringify(method)}`);
  }
  const halpern = method === "halpern";
  const { cost, eq, ub, rhsEq, rhsUb, lower, upper, integers } = parse(problem);

  // Equalities first, then the `<=` rows negated into `>=`.
  const shift = eq.indptr[eq.rows];
  const args = [
    cost,
    0,
    Uint32Array.from([...eq.indptr, ...ub.indptr.slice(1).map((p) => p + shift)]),
    Uint32Array.from([...eq.indices, ...ub.indices]),
    Float64Array.from([...eq.data, ...ub.data.map((v) => -v)]),
    Float64Array.from([...rhsEq, ...rhsUb.map((v) => -v)]),
    eq.rows,
    lower,
    upper,
  ];

  if (integers.length > 0) {
    const r = solveMilp(
      ...args, Uint32Array.from(integers), tol, tol, maxIterations, timeLimit, maxNodes, gap, gap, halpern,
    );
    return {
      status: r.status,
      success: r.status === "Optimal",
      x: r.x,
      fun: r.objective,
      eqlinMarginals: EMPTY,
      ineqlinMarginals: EMPTY,
      reducedCosts: EMPTY,
      iterations: 0,
      solveTime: r.solveTime,
      bestBound: r.bestBound,
      nodes: r.nodes,
    };
  }

  const r = solveLp(...args, tol, tol, maxIterations, timeLimit, presolve, halpern);
  if (r.x === undefined) {
    // Presolve settled it: no point and no multiplier to report.
    return {
      status: r.status, success: false, x: EMPTY, fun: NaN, eqlinMarginals: EMPTY,
      ineqlinMarginals: EMPTY, reducedCosts: EMPTY, iterations: 0, solveTime: 0,
    };
  }
  const optimal = r.status === "Optimal";
  return {
    status: r.status,
    success: optimal,
    x: r.x,
    fun: optimal ? r.objective : NaN,
    eqlinMarginals: r.dual.slice(0, eq.rows),
    // d(objective)/d(b_ub) = -(dual of the negated row), scipy's sign convention.
    ineqlinMarginals: r.dual.slice(eq.rows).map((v) => -v),
    reducedCosts: r.reducedCosts,
    iterations: r.iterations,
    solveTime: r.solveTime,
  };
}

/** The canonical-form entry points, for a caller that already has the CSR arrays. */
export { solveLp, solveMilp };
