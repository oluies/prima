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

const EMPTY = new Float64Array(0);

/** A CSR matrix with `cols` columns from a dense array of rows or a `{ indptr, indices, data,
 * shape }` object, as scipy's `csr_array` holds it. */
function csr(a, cols, name) {
  if (a == null) return { rows: 0, indptr: [0], indices: [], data: [] };
  if (Array.isArray(a)) {
    const indptr = [0];
    const indices = [];
    const data = [];
    a.forEach((row, r) => {
      if (row.length !== cols) {
        throw new RangeError(`${name} row ${r} has ${row.length} entries, expected ${cols}`);
      }
      row.forEach((v, c) => {
        if (v !== 0) {
          indices.push(c);
          data.push(v);
        }
      });
      indptr.push(indices.length);
    });
    return { rows: a.length, indptr, indices, data };
  }
  const { indptr, indices, data, shape } = a;
  if (!shape || shape[1] !== cols) {
    throw new RangeError(`${name} has shape ${shape}, expected [rows, ${cols}]`);
  }
  return { rows: shape[0], indptr: [...indptr], indices: [...indices], data: [...data] };
}

function vector(b, rows, name) {
  const v = b == null ? [] : [...b];
  if (v.length !== rows) throw new RangeError(`${name} has ${v.length} entries for ${rows} rows`);
  return v;
}

/** `[lo, hi]` for every column, or one pair per column; `null` for no bound. */
function boxes(bounds, n) {
  const isPair = (b) =>
    Array.isArray(b) && b.length === 2 && b.every((v) => v === null || typeof v === "number");
  const pairs =
    bounds === undefined ? Array(n).fill([0, null]) : isPair(bounds) ? Array(n).fill(bounds) : [...bounds];
  if (pairs.length !== n) throw new RangeError(`${pairs.length} bounds for ${n} variables`);
  return [
    Float64Array.from(pairs, ([lo]) => (lo === null ? -Infinity : lo)),
    Float64Array.from(pairs, ([, hi]) => (hi === null ? Infinity : hi)),
  ];
}

/**
 * Minimise `c . x` subject to `A_ub x <= b_ub`, `A_eq x = b_eq` and `bounds`; see index.d.ts.
 * Throws a `RangeError` for a malformed problem and an `Error` for one the solver rejects.
 */
export function linprog(problem, options = {}) {
  if (ready === null) throw new Error("call `await init()` before `linprog`");
  const { c, A_ub, b_ub, A_eq, b_eq, bounds, integrality } = problem;
  const {
    tol = 1e-8,
    maxIterations = 100_000,
    timeLimit = undefined,
    presolve = true,
    maxNodes = 100_000,
    gap = 1e-6,
  } = options;
  const cost = Float64Array.from(c);
  const n = cost.length;
  const eq = csr(A_eq, n, "A_eq");
  const ub = csr(A_ub, n, "A_ub");
  const rhsEq = vector(b_eq, eq.rows, "b_eq");
  const rhsUb = vector(b_ub, ub.rows, "b_ub");
  const [lower, upper] = boxes(bounds, n);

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
  const integers =
    integrality == null
      ? []
      : typeof integrality === "number"
        ? integrality
          ? [...Array(n).keys()]
          : []
        : [...integrality].flatMap((v, j) => (v ? [j] : []));

  if (integers.length > 0) {
    const r = solveMilp(...args, Uint32Array.from(integers), tol, tol, maxIterations, timeLimit, maxNodes, gap, gap);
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

  const r = solveLp(...args, tol, tol, maxIterations, timeLimit, presolve);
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
