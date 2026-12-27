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

/** `prima-lp`'s `linprog`, with the same arguments, checks and result; see highs.d.ts. */
export function linprog(problem, options = {}) {
  if (highs === null) throw new Error("call `await init()` before `linprog`");
  const { cost, eq, ub, rhsEq, rhsUb, lower, upper, integers } = parse(problem);
  check(cost, eq, ub, rhsEq, rhsUb, lower, upper);
  const {
    tol = 1e-8,
    maxIterations = 100_000,
    timeLimit = Infinity,
    presolve = true,
    maxNodes = 100_000,
    gap = 1e-6,
  } = options;
  const n = cost.length;
  const milp = integers.length > 0;
  const { variableType, modelStatus } = highs.constants;

  const shift = eq.indptr[eq.rows];
  const integrality = new Int32Array(n).fill(variableType.continuous);
  for (const j of integers) integrality[j] = variableType.integer;
  const model = highs.createModel({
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
  });

  const start = performance.now();
  const seconds = () => (performance.now() - start) / 1000;
  try {
    const feasibility = Math.max(tol, MIN_TOL);
    model.options.set({
      output_flag: false,
      presolve: presolve ? "choose" : "off",
      // The package takes only finite options.
      time_limit: Math.min(timeLimit, Number.MAX_VALUE),
      primal_feasibility_tolerance: feasibility,
      dual_feasibility_tolerance: feasibility,
      simplex_iteration_limit: maxIterations,
      ipm_iteration_limit: maxIterations,
      ...(milp ? { mip_max_nodes: maxNodes, mip_rel_gap: gap, mip_abs_gap: gap } : {}),
    });
    let status = model.run().modelStatus;
    if (!milp && presolve && status === modelStatus.unboundedOrInfeasible) {
      // Presolve can prove "one of the two" without learning which. The simplex tells. The time
      // limit stays as it is: HiGHS counts the runs of one model together.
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

/** What Prima refuses, refused here too, where HiGHS would answer in its own way. */
function check(cost, eq, ub, rhsEq, rhsUb, lower, upper) {
  const finite = (values, name) => {
    if (!values.every(Number.isFinite)) throw new Error(`${name} is not finite`);
  };
  finite(cost, "objective");
  finite(eq.data, "a coefficient of A_eq");
  finite(ub.data, "a coefficient of A_ub");
  finite(rhsEq, "b_eq");
  finite(rhsUb, "b_ub");
  lower.forEach((lo, j) => {
    if (!(lo <= upper[j]) || lo === Infinity || upper[j] === -Infinity) {
      throw new Error(`variable ${j} has an empty or invalid box [${lo}, ${upper[j]}]`);
    }
  });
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
    bestBound: Number(model.info.get("mip_dual_bound")),
    nodes: Math.max(0, Number(model.info.get("mip_node_count"))),
  };
}
