// prima-lp in Node: behaviour, and Scala's bits on the shared fixtures through WebAssembly.

import assert from "node:assert/strict";
import { readdirSync, readFileSync } from "node:fs";
import { before, describe, test } from "node:test";

import { init, linprog, solveLp, solveMilp } from "../index.js";

const FIXTURES = new URL("../../../../fixtures/", import.meta.url);
const close = (a, b, tol = 1e-6) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b));

before(() => init());

describe("linprog", () => {
  test("the dispatch example and its price", () => {
    const r = linprog({ c: [30, 60], A_eq: [[1, 1]], b_eq: [120], bounds: [[0, 100], [0, 50]] });
    assert.equal(r.status, "Optimal");
    assert.ok(r.success);
    assert.ok(close(r.x[0], 100) && close(r.x[1], 20), `${r.x}`);
    assert.ok(close(r.fun, 4200, 1e-8));
    assert.ok(close(r.eqlinMarginals[0], 60), `${r.eqlinMarginals}`);
  });

  test("marginals follow scipy's sign convention", () => {
    // min -x - y st x + 2y <= 4, 3x + y <= 6: optimum (1.6, 1.2), marginals -0.4 and -0.2.
    const r = linprog({ c: [-1, -1], A_ub: [[1, 2], [3, 1]], b_ub: [4, 6] });
    assert.equal(r.status, "Optimal");
    assert.ok(close(r.fun, -2.8, 1e-8), `${r.fun}`);
    assert.ok(close(r.ineqlinMarginals[0], -0.4) && close(r.ineqlinMarginals[1], -0.2), `${r.ineqlinMarginals}`);
  });

  test("a CSR matrix gives the same answer as the dense one", () => {
    const dense = linprog({ c: [-1, -1], A_ub: [[1, 2], [3, 1]], b_ub: [4, 6] });
    const sparse = linprog({
      c: [-1, -1],
      A_ub: { indptr: [0, 2, 4], indices: [0, 1, 0, 1], data: [1, 2, 3, 1], shape: [2, 2] },
      b_ub: [4, 6],
    });
    assert.deepEqual(sparse.x, dense.x);
    assert.equal(sparse.fun, dense.fun);
  });

  test("infeasible and unbounded", () => {
    assert.equal(linprog({ c: [1], A_eq: [[1]], b_eq: [5], bounds: [0, 1] }).status, "PrimalInfeasible");
    const raw = linprog({ c: [1], A_eq: [[1]], b_eq: [5], bounds: [0, 1] }, { presolve: false });
    assert.equal(raw.status, "PrimalInfeasible");
    assert.equal(linprog({ c: [-1, 0], A_ub: [[0, 1]], b_ub: [1] }).status, "DualInfeasible");
  });

  test("integrality goes to branch-and-bound", () => {
    const p = { c: [-5, -4], A_ub: [[6, 4], [1, 2]], b_ub: [24, 6], bounds: [0, 10] };
    assert.ok(close(linprog(p).fun, -21, 1e-7));
    const r = linprog({ ...p, integrality: 1 });
    assert.equal(r.status, "Optimal");
    assert.deepEqual([...r.x], [4, 0]);
    assert.equal(r.fun, -20);
    assert.ok(r.nodes > 1);
  });

  test("the sixteen-item knapsack", () => {
    const values = [41, 50, 49, 59, 45, 47, 12, 33, 21, 44, 51, 19, 28, 37, 40, 25];
    const weights = [31, 27, 12, 34, 22, 19, 8, 16, 11, 24, 29, 9, 14, 20, 23, 13];
    const r = linprog(
      { c: values.map((v) => -v), A_ub: [weights], b_ub: [120], bounds: [0, 1], integrality: 1 },
    );
    assert.equal(r.status, "Optimal");
    assert.equal(r.fun, -271);
  });

  test("bounds: free, and one pair per column", () => {
    assert.ok(close(linprog({ c: [1], A_ub: [[-1]], b_ub: [3], bounds: [null, null] }).x[0], -3));
    const r = linprog({ c: [1, 1], bounds: [[1, 2], [-1, null]] });
    assert.ok(close(r.x[0], 1, 1e-9) && close(r.x[1], -1, 1e-9), `${r.x}`);
  });

  for (const [name, problem, message] of [
    ["a row of the wrong width", { c: [1, 1], A_ub: [[1, 1, 1]], b_ub: [1] }, /A_ub row 0 has 3/],
    ["a right-hand side of the wrong length", { c: [1], A_ub: [[1]], b_ub: [1, 2] }, /b_ub has 2/],
    ["an empty box", { c: [1], bounds: [[2, 1]] }, /empty or invalid box/],
    ["a NaN cost", { c: [NaN] }, /objective is not finite/],
    ["an infinite coefficient", { c: [1], A_ub: [[Infinity]], b_ub: [1] }, /not finite/],
    ["too few bounds", { c: [1, 1], bounds: [[0, 1]] }, /1 bounds for 2 variables/],
  ]) {
    test(`bad input throws, not aborts: ${name}`, () => {
      assert.throws(() => linprog(problem), message);
      // And the module still works afterwards: a panic would have poisoned it.
      assert.equal(linprog({ c: [1], bounds: [0, 1] }).status, "Optimal");
    });
  }
});

const json = (dir) =>
  readdirSync(new URL(dir, FIXTURES))
    .filter((f) => f.endsWith(".json"))
    .sort()
    .map((f) => JSON.parse(readFileSync(new URL(`${dir}${f}`, FIXTURES), "utf8")));

// JSON has no infinity: `null` is minus infinity in `lower`, plus infinity elsewhere.
const floats = (a, nullAs = NaN) => Float64Array.from(a, (v) => (v === null ? nullAs : v));
const canonical = (d) => [
  floats(d.objective), d.objective_offset, Uint32Array.from(d.row_ptr), Uint32Array.from(d.col_indices),
  floats(d.values), floats(d.rhs), d.num_equalities, floats(d.lower, -Infinity), floats(d.upper, Infinity),
];
const signed = (v) => (typeof v === "string" ? Number(v) : v);

describe("method", () => {
  const cover = { c: [30, 60], A_eq: [[1, 1]], b_eq: [120], bounds: [[0, 100], [0, 50]] };
  test("halpern reaches the same optimum, for an LP and a MILP", () => {
    for (const problem of [cover, { ...cover, integrality: 1 }]) {
      const r = linprog(problem, { method: "halpern" });
      assert.equal(r.status, "Optimal");
      assert.ok(Math.abs(r.fun - 4200) < 1e-3, `${r.fun}`);
    }
  });
  test("an unknown one is refused", () => {
    assert.throws(() => linprog(cover, { method: "simplex" }), RangeError);
  });
});

describe("the shared fixtures, bit for bit", () => {
  const lp = json("lp/");
  test("there are LP fixtures", () => assert.ok(lp.length >= 25, `${lp.length}`));
  for (const d of lp) {
    for (const section of ["scala", "halpern"]) test(`LP ${d.name}, ${section}`, () => {
      const r = solveLp(...canonical(d), 1e-9, 1e-9, 200_000, undefined, false, section === "halpern");
      const want = d[section];
      assert.equal(r.status, want.status);
      assert.deepEqual([r.iterations, r.restarts], [want.iterations, want.restarts]);
      if (want.status === "Optimal") {
        assert.ok(Object.is(r.objective, want.objective), `${r.objective} vs ${want.objective}`);
        assert.deepEqual([...r.x], want.primal);
        assert.deepEqual([...r.dual], want.dual);
      }
    });
  }

  const milp = json("milp/");
  test("there are MILP fixtures", () => assert.ok(milp.length >= 14, `${milp.length}`));
  for (const d of milp) {
    const p = d.params;
    // Fixtures that vary a search setting the binding leaves at its default are skipped, and
    // say so, rather than passing having checked nothing.
    const skip =
      !p.warm_start ? "turns warm starts off, which the binding does not expose"
      : p.pruning_safety_factor !== 10 ? "varies the pruning margin, which the binding does not expose"
      : p.integrality_tolerance !== 1e-6 ? "varies the integrality tolerance"
      : false;
    test(`MILP ${d.name}`, { skip }, () => {
      const r = solveMilp(
        ...canonical(d), Uint32Array.from(d.integers), p.eps_abs, p.eps_rel, p.max_iterations,
        undefined, p.max_nodes, p.gap_abs, p.gap_rel,
      );
      const want = d.scala;
      assert.equal(r.status, want.status);
      assert.deepEqual([r.nodes, r.unprovenNodes], [want.nodes, want.unproven]);
      assert.ok(Object.is(r.objective, signed(want.objective)), `${r.objective}`);
      assert.ok(Object.is(r.bestBound, signed(want.best_bound)), `${r.bestBound}`);
      assert.deepEqual([...r.x], want.primal);
    });
  }
});
