import type { Options, Problem, Result } from "./index.js";

export type { Bound, CsrMatrix, Matrix, Options, Problem, Result, Status } from "./index.js";

/** Passed to the loader of the npm package `highs`. */
export interface LoaderOptions {
  /** Where to find `highs.wasm`, if not beside the package's own script. */
  locateFile?(file: string): string;
  wasmBinary?: ArrayBuffer | ArrayBufferView;
  wasmModule?: WebAssembly.Module;
}

/** Load HiGHS; call once, before `linprog`. */
export function init(options?: LoaderOptions): Promise<void>;

/**
 * `prima-lp`'s `linprog` with HiGHS as the solver: the same problem, options and result. HiGHS is
 * a simplex solver: `tol` is its feasibility tolerance and `maxIterations` counts simplex
 * iterations. When the status is not `Optimal`, an LP's vectors are empty. Blocks until done.
 */
export function linprog(problem: Problem, options?: Options): Result;
