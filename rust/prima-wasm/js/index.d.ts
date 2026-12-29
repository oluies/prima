/** A CSR matrix as scipy's `csr_array` holds it. */
export interface CsrMatrix {
  indptr: ArrayLike<number>;
  indices: ArrayLike<number>;
  data: ArrayLike<number>;
  shape: [rows: number, cols: number];
}

/** Dense rows or a CSR matrix. */
export type Matrix = number[][] | CsrMatrix;

/** `null` for no bound on that side. */
export type Bound = [lo: number | null, hi: number | null];

export interface Problem {
  c: ArrayLike<number>;
  A_ub?: Matrix;
  b_ub?: ArrayLike<number>;
  A_eq?: Matrix;
  b_eq?: ArrayLike<number>;
  /** One pair for every column, or one per column. Default `[0, null]`. */
  bounds?: Bound | Bound[];
  /** Non-zero for an integer column; a single number applies to all. */
  integrality?: number | ArrayLike<number>;
}

export interface Options {
  /** PDHG's absolute and relative tolerance. Default 1e-8. */
  tol?: number;
  maxIterations?: number;
  /** Seconds, for the whole solve or MILP search. */
  timeLimit?: number;
  /** For LPs. Default true. */
  presolve?: boolean;
  maxNodes?: number;
  /** The MILP's absolute and relative optimality gap. Default 1e-6. */
  gap?: number;
  /** `"halpern"` is restarted Halpern PDHG, a newer form of Prima's method that needs fewer
   * iterations on most large models and more on some. Default `"prima"`. `prima-lp/highs` does
   * not read it. */
  method?: "prima" | "halpern";
}

export type Status =
  | "Optimal"
  | "Feasible"
  | "PrimalInfeasible"
  | "DualInfeasible"
  | "Infeasible"
  | "Unbounded"
  | "IterationLimit"
  | "TimeLimit"
  | "NumericalError"
  | "NoSolutionFound";

export interface Result {
  status: Status;
  success: boolean;
  /** Empty when there is no point to report. */
  x: Float64Array;
  /** `NaN` when there is no answer, `Infinity` for a MILP with no incumbent. */
  fun: number;
  /** d(fun)/d(b_eq), as scipy reports it; empty for a MILP. */
  eqlinMarginals: Float64Array;
  /** d(fun)/d(b_ub): non-positive on a binding row of a minimisation; empty for a MILP. */
  ineqlinMarginals: Float64Array;
  reducedCosts: Float64Array;
  iterations: number;
  /** Seconds. */
  solveTime: number;
  /** For a MILP: the best proven bound. */
  bestBound?: number;
  nodes?: number;
}

/** Load the WebAssembly module; call once, before `linprog`. */
export function init(input?: URL | Response | BufferSource | WebAssembly.Module): Promise<void>;

/** Minimise `c . x` subject to `A_ub x <= b_ub`, `A_eq x = b_eq` and `bounds`. Blocks until done:
 * in a browser, call it from a Web Worker. */
export function linprog(problem: Problem, options?: Options): Result;

/** The canonical-form LP solve: `A[0..numEqualities] x = rhs`, the rest `>= rhs`, CSR. */
export function solveLp(
  objective: Float64Array, offset: number, indptr: Uint32Array, indices: Uint32Array,
  data: Float64Array, rhs: Float64Array, numEqualities: number, lower: Float64Array,
  upper: Float64Array, epsAbs: number, epsRel: number, maxIterations: number,
  timeLimit: number | undefined, presolve: boolean, halpern?: boolean,
): Record<string, unknown>;

/** The canonical-form branch-and-bound. */
export function solveMilp(
  objective: Float64Array, offset: number, indptr: Uint32Array, indices: Uint32Array,
  data: Float64Array, rhs: Float64Array, numEqualities: number, lower: Float64Array,
  upper: Float64Array, integers: Uint32Array, epsAbs: number, epsRel: number,
  maxIterations: number, timeLimit: number | undefined, maxNodes: number, gapAbs: number,
  gapRel: number, halpern?: boolean,
): Record<string, unknown>;
