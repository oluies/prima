// prima-lp/highs: the same `linprog`, solved by HiGHS, from the npm package `highs`.
//
//   npm install prima-lp highs
//
//   import { init, linprog } from "prima-lp/highs";
//   await init();
//   linprog({ c: [30, 60], A_eq: [[1, 1]], b_eq: [120], bounds: [[0, 100], [0, 50]] });
//
// An entry point of its own so that nothing else in prima-lp imports `highs`, which is an
// optional dependency and thirty times the size.

import load from "highs";

import { EMPTY, parse } from "./problem.js";

let ready = null;
let highs = null;

/** Load HiGHS, once. `options` go to the `highs` package's loader: `locateFile` and the like. */
export function init(options) {
  ready ??= load(options).then((loaded) => {
    highs = loaded;
  });
  return ready;
}

/** HiGHS takes no smaller feasibility tolerance. */
const MIN_TOL = 1e-10;

/** HiGHS takes a coefficient this small or smaller for zero, and cannot be told not to. */
const DROPPED = 1e-12;

/**
 * Options that stop HiGHS from changing the problem as it reads it. By default it drops
 * coefficients up to 1e-9 and takes finite bounds from 1e20 for infinite, and then answers for the
 * problem that is left. The package takes only finite options.
 */
const AS_GIVEN = {
  small_matrix_value: DROPPED,
  large_matrix_value: Number.MAX_VALUE,
  infinite_bound: Number.MAX_VALUE,
  infinite_cost: Number.MAX_VALUE,
};

/** `prima-lp`'s `linprog`, with the same arguments, checks and result; see highs.d.ts. */
export function linprog(problem, options = {}) {
  if (highs === null) throw new Error("call `await init()` before `linprog`");
  const { cost, rhsEq, rhsUb, lower, upper, integers, ...given } = parse(problem);
  const eq = canonical(given.eq);
  const ub = canonical(given.ub);
  const {
    tol = 1e-8,
    maxIterations = 100_000,
    timeLimit = undefined,
    presolve = true,
    maxNodes = 100_000,
    gap = 1e-6,
  } = options;
  check({ cost, eq, ub, rhsEq, rhsUb, lower, upper, tol, maxIterations, timeLimit });
  const n = cost.length;
  if (n === 0) return withoutColumns(rhsEq, rhsUb);
  const milp = integers.length > 0;
  const { variableType, modelStatus } = highs.constants;

  const shift = eq.data.length;
  const integrality = new Int32Array(n).fill(variableType.continuous);
  for (const j of integers) integrality[j] = variableType.integer;
  const data = {
    numCols: n,
    numRows: eq.rows + ub.rows,
    colCost: cost,
    colLower: lower,
    colUpper: upper,
    rowLower: [...rhsEq, ...rhsUb.map(() => -Infinity)],
    rowUpper: [...rhsEq, ...rhsUb],
    matrix: {
      format: "csr",
      numRows: eq.rows + ub.rows,
      numCols: n,
      starts: [...eq.indptr, ...ub.indptr.slice(1).map((p) => p + shift)],
      indices: [...eq.indices, ...ub.indices],
      values: [...eq.data, ...ub.data],
    },
    ...(milp ? { integrality } : {}),
  };

  const start = performance.now();
  const seconds = () => (performance.now() - start) / 1000;
  const model = highs.createModel();
  try {
    const feasibility = Math.max(tol, MIN_TOL);
    // The options first: HiGHS applies them as it takes the problem.
    model.options.set({
      ...AS_GIVEN,
      output_flag: false,
      presolve: presolve ? "choose" : "off",
      primal_feasibility_tolerance: feasibility,
      dual_feasibility_tolerance: feasibility,
      simplex_iteration_limit: maxIterations,
      ipm_iteration_limit: maxIterations,
      ...(timeLimit === undefined ? {} : { time_limit: timeLimit }),
      ...(milp
        ? { mip_max_nodes: maxNodes, mip_rel_gap: gap, mip_abs_gap: gap, mip_feasibility_tolerance: feasibility }
        : {}),
    });
    model.passModel(data);
    let status = model.run().modelStatus;
    if (presolve && status === modelStatus.unboundedOrInfeasible) {
      // Presolve can prove "one of the two" of a MILP without learning which. Without it HiGHS
      // does. The time limit stays as it is: HiGHS counts the runs of one model together.
      model.options.set({ presolve: "off" });
      model.clearSolver();
      status = model.run().modelStatus;
    }
    return milp ? milpResult(model, status, seconds()) : lpResult(model, status, eq.rows, seconds());
  } finally {
    // HiGHS's memory is in the WebAssembly heap, which the garbage collector does not see.
    model.dispose();
  }
}

/** The matrix with the entries of each row that name one column summed, as Prima takes them.
 * HiGHS refuses a matrix that has any. */
function canonical({ rows, indptr, indices, data }) {
  const out = { rows, indptr: [0], indices: [], data: [] };
  for (let r = 0; r < rows; r++) {
    const row = new Map();
    for (let k = indptr[r]; k < indptr[r + 1]; k++) row.set(indices[k], (row.get(indices[k]) ?? 0) + data[k]);
    for (const [column, value] of row) {
      out.indices.push(column);
      out.data.push(value);
    }
    out.indptr.push(out.data.length);
  }
  return out;
}

/** What Prima refuses, refused here too, where HiGHS would answer in its own way. */
function check({ cost, eq, ub, rhsEq, rhsUb, lower, upper, tol, maxIterations, timeLimit }) {
  const refuse = (message) => {
    throw new Error(message);
  };
  if (!(tol >= 0)) refuse(`tol must be non-negative, got ${tol}`);
  if (!(maxIterations > 0)) refuse(`maxIterations must be positive, got ${maxIterations}`);
  if (timeLimit !== undefined && !(timeLimit >= 0 && timeLimit < Infinity)) {
    refuse(`timeLimit must be non-negative, got ${timeLimit}`);
  }
  const finite = (values, name) => {
    if (!values.every(Number.isFinite)) refuse(`${name} is not finite`);
  };
  finite(cost, "objective");
  finite(rhsEq, "b_eq");
  finite(rhsUb, "b_ub");
  for (const [matrix, name] of [[eq, "A_eq"], [ub, "A_ub"]]) {
    finite(matrix.data, `a coefficient of ${name}`);
    if (matrix.data.some((v) => v !== 0 && Math.abs(v) <= DROPPED)) {
      refuse(`a coefficient of ${name} is ${DROPPED} or less, which HiGHS would take for zero`);
    }
  }
  lower.forEach((lo, j) => {
    if (!(lo <= upper[j]) || lo === Infinity || upper[j] === -Infinity) {
      refuse(`variable ${j} has an empty or invalid box [${lo}, ${upper[j]}]`);
    }
  });
}

/** Nothing to solve: the rows say `0 = b` and `0 <= b`. HiGHS would not look at them. */
function withoutColumns(rhsEq, rhsUb) {
  const feasible = rhsEq.every((b) => b === 0) && rhsUb.every((b) => b >= 0);
  return {
    status: feasible ? "Optimal" : "PrimalInfeasible",
    success: feasible,
    x: EMPTY,
    fun: feasible ? 0 : NaN,
    eqlinMarginals: feasible ? new Float64Array(rhsEq.length) : EMPTY,
    ineqlinMarginals: feasible ? new Float64Array(rhsUb.length) : EMPTY,
    reducedCosts: EMPTY,
    iterations: 0,
    solveTime: 0,
  };
}

function lpResult(model, code, equalities, solveTime) {
  const { modelStatus: s } = highs.constants;
  const status =
    {
      [s.optimal]: "Optimal",
      [s.infeasible]: "PrimalInfeasible",
      [s.unbounded]: "DualInfeasible",
      [s.iterationLimit]: "IterationLimit",
      [s.timeLimit]: "TimeLimit",
    }[code] ?? "NumericalError";
  const count = (name) => Math.max(0, Number(model.info.get(name)));
  const result = {
    status, success: false, x: EMPTY, fun: NaN, eqlinMarginals: EMPTY, ineqlinMarginals: EMPTY,
    reducedCosts: EMPTY, solveTime,
    iterations: count("simplex_iteration_count") + count("ipm_iteration_count"),
  };
  if (status !== "Optimal") return result;
  const { colValue, colDual, rowDual } = model.getSolution();
  return {
    ...result,
    success: true,
    x: colValue,
    fun: model.getObjectiveValue(),
    eqlinMarginals: rowDual.slice(0, equalities),
    ineqlinMarginals: rowDual.slice(equalities),
    reducedCosts: colDual,
  };
}

function milpResult(model, code, solveTime) {
  const { modelStatus: s } = highs.constants;
  const FEASIBLE = 2; // kSolutionStatusFeasible
  const incumbent = Number(model.info.get("primal_solution_status")) === FEASIBLE;
  // `Unbounded` is of the relaxation, as it is from Prima: the problem may be infeasible.
  const status =
    code === s.optimal
      ? "Optimal"
      : code === s.infeasible
        ? "Infeasible"
        : code === s.unbounded || code === s.unboundedOrInfeasible
          ? "Unbounded"
          : incumbent
            ? "Feasible"
            : "NoSolutionFound";
  const found = status === "Optimal" || status === "Feasible";
  return {
    status,
    success: status === "Optimal",
    x: found ? model.getSolution().colValue : EMPTY,
    fun: found ? model.getObjectiveValue() : Infinity,
    eqlinMarginals: EMPTY,
    ineqlinMarginals: EMPTY,
    reducedCosts: EMPTY,
    iterations: 0,
    solveTime,
    // As from Prima: once the search has ended without a solution, nothing is better than none.
    bestBound: found || status === "NoSolutionFound" ? Number(model.info.get("mip_dual_bound")) : Infinity,
    nodes: Math.max(0, Number(model.info.get("mip_node_count"))),
  };
}
