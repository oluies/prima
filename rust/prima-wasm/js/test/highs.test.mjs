// prima-lp/highs: the same problems, options and results as prima-lp, solved by HiGHS.

import assert from "node:assert/strict";
import { readdirSync, readFileSync } from "node:fs";
import { before, describe, test } from "node:test";

import * as highs from "../highs.js";
import * as prima from "../index.js";

const FIXTURES = new URL("../../../../fixtures/lp/", import.meta.url);
const close = (a, b, tol = 1e-6) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b));
const allClose = (a, b, what) => {
  assert.equal(a.length, b.length, what);
  a.forEach((v, i) => assert.ok(close(v, b[i]), `${what}: ${a} vs ${b}`));
};

before(() => Promise.all([prima.init(), highs.init()]));

describe("prima-lp/highs", () => {
  test("every field is what prima-lp gives", () => {
    const problem = {
      c: [30, 60, 5], A_ub: [[0, 0, -1]], b_ub: [-2], A_eq: [[1, 1, 0]], b_eq: [120],
      bounds: [[0, 100], [0, 50], [0, null]],
    };
    const [want, got] = [prima.linprog(problem), highs.linprog(problem)];
    assert.deepEqual(Object.keys(got).sort(), Object.keys(want).sort());
    assert.equal(got.status, "Optimal");
    assert.ok(got.success && close(got.fun, want.fun));
    for (const f of ["x", "eqlinMarginals", "ineqlinMarginals", "reducedCosts"]) allClose(got[f], want[f], f);
    allClose(got.reducedCosts, [-30, 0, 0], "reducedCosts");
    assert.ok(got.x instanceof Float64Array);
  });

  test("a problem without an optimum has prima-lp's status", () => {
    for (const problem of [
      { c: [1], A_ub: [[1]], b_ub: [-1] },
      { c: [-1] },
      { c: [-1, 0], A_ub: [[-1, 1]], b_ub: [4] },
      { c: [-1, 0], A_ub: [[0, 1], [0, -1]], b_ub: [1, -2] },
      { c: [1], bounds: [0.2, 0.8], integrality: 1 },
      { c: [-1], integrality: 1 },
      { c: [], A_eq: { indptr: [0, 0], indices: [], data: [], shape: [1, 0] }, b_eq: [1] },
      // HiGHS's presolve proves this one "unbounded or infeasible".
      {
        c: [-4, -1, 5, 1], A_eq: [[3, 0, -4, 2], [3, 0, -4, 3]], b_eq: [-6, -2],
        bounds: [[-2, null], [1, null], [-1, 4], [-2, 2]], integrality: 1,
      },
    ]) {
      const [want, got] = [prima.linprog(problem), highs.linprog(problem)];
      assert.equal(got.status, want.status, JSON.stringify(problem));
      assert.equal(got.x.length, 0);
      assert.ok(Object.is(got.fun, want.fun), `${got.fun} vs ${want.fun}`);
      assert.equal(got.bestBound, want.bestBound);
      assert.ok(!got.success);
    }
  });

  test("a MILP", () => {
    const problem = { c: [-5, -4], A_ub: [[6, 4], [1, 2]], b_ub: [24, 6], bounds: [0, 10], integrality: 1 };
    const [want, got] = [prima.linprog(problem), highs.linprog(problem)];
    assert.deepEqual(Object.keys(got).sort(), Object.keys(want).sort());
    assert.equal(got.status, "Optimal");
    allClose(got.x, [4, 0], "x");
    assert.ok(close(got.fun, -20) && close(got.bestBound, -20));
  });

  test("the problem that was given, and not one HiGHS made of it", () => {
    // HiGHS's defaults drop the first coefficient, take the next two bounds for infinite and refuse
    // the fourth problem.
    for (const [problem, x] of [
      [{ A_ub: [[-1e-10]], b_ub: [-1] }, 1e10],
      [{ bounds: [-1e20, null] }, -1e20],
      [{ A_ub: [[-1]], b_ub: [1e20], bounds: [null, null] }, -1e20],
      [{ A_ub: [[-1e16]], b_ub: [-1e16] }, 1],
      // Two entries for one column, which are summed.
      [{ A_ub: { indptr: [0, 2], indices: [0, 0], data: [-1, -1], shape: [1, 1] }, b_ub: [-4] }, 2],
    ]) {
      const r = highs.linprog({ c: [1], ...problem });
      assert.equal(r.status, "Optimal", JSON.stringify(problem));
      assert.ok(close(r.x[0], x), `${r.x} for ${JSON.stringify(problem)}`);
    }
    assert.throws(() => highs.linprog({ c: [1], A_ub: [[-1e-12]], b_ub: [-1] }), /HiGHS would take for zero/);
  });

  test("no columns", () => {
    const problem = { c: [], A_ub: { indptr: [0, 0], indices: [], data: [], shape: [1, 0] }, b_ub: [1] };
    const [want, got] = [prima.linprog(problem), highs.linprog(problem)];
    assert.equal(got.status, "Optimal");
    assert.equal(got.fun, want.fun);
    assert.equal(got.ineqlinMarginals.length, want.ineqlinMarginals.length);
  });

  test("the limits", () => {
    // A fixed generator, so that the problem is the same every time.
    let seed = 1;
    const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
    const rows = Array.from({ length: 100 }, () => Array.from({ length: 200 }, random));
    const cover = {
      c: Array.from({ length: 200 }, random),
      A_ub: rows.map((row) => row.map((v) => -v)),
      b_ub: rows.map((row) => -row.reduce((a, b) => a + b) / 3),
    };
    assert.equal(highs.linprog(cover, { maxIterations: 3 }).status, "IterationLimit");
    const stopped = highs.linprog(cover, { timeLimit: 0 });
    assert.equal(stopped.status, "TimeLimit");
    assert.equal(stopped.x.length, 0);

    const pack = {
      c: Array.from({ length: 60 }, () => -random()),
      A_ub: Array.from({ length: 30 }, () => Array.from({ length: 60 }, () => 1 + Math.floor(59 * random()))),
      b_ub: Array(30).fill(600),
      bounds: [0, 1],
      integrality: 1,
    };
    const feasible = highs.linprog(pack, { maxNodes: 1 });
    assert.equal(feasible.status, "Feasible");
    assert.ok(feasible.x.length === 60 && feasible.bestBound < feasible.fun, `${feasible.fun}`);
    assert.equal(highs.linprog(pack, { timeLimit: 0 }).status, "NoSolutionFound");
  });

  for (const [name, problem, options] of [
    ["a row of the wrong width", { c: [1, 1], A_ub: [[1, 1, 1]], b_ub: [1] }],
    ["an empty box", { c: [1], bounds: [[2, 1]] }],
    ["a NaN cost", { c: [NaN] }],
    ["an infinite coefficient", { c: [1], A_ub: [[Infinity]], b_ub: [1] }],
    ["a NaN right-hand side", { c: [1], A_ub: [[1]], b_ub: [NaN] }],
    ["a NaN tolerance", { c: [1] }, { tol: NaN }],
    ["a negative time limit", { c: [1] }, { timeLimit: -1 }],
  ]) {
    test(`refuses what prima-lp refuses: ${name}`, () => {
      assert.throws(() => prima.linprog(problem, options));
      assert.throws(() => highs.linprog(problem, options));
      assert.equal(highs.linprog({ c: [1], bounds: [0, 1] }).status, "Optimal");
    });
  }

  test("agrees with Scala on every shared LP fixture", () => {
    const files = readdirSync(FIXTURES).filter((f) => f.endsWith(".json"));
    assert.ok(files.length >= 28, `${files.length}`);
    for (const f of files) {
      const d = JSON.parse(readFileSync(new URL(f, FIXTURES), "utf8"));
      const m = d.num_equalities;
      const cut = d.row_ptr[m];
      const problem = {
        c: d.objective,
        A_eq: { indptr: d.row_ptr.slice(0, m + 1), indices: d.col_indices.slice(0, cut), data: d.values.slice(0, cut), shape: [m, d.cols] },
        b_eq: d.rhs.slice(0, m),
        // `G x >= h`, negated.
        A_ub: {
          indptr: d.row_ptr.slice(m).map((p) => p - cut), indices: d.col_indices.slice(cut),
          data: d.values.slice(cut).map((v) => -v), shape: [d.rows - m, d.cols],
        },
        b_ub: d.rhs.slice(m).map((v) => -v),
        bounds: d.lower.map((lo, j) => [lo, d.upper[j]]),
      };
      const r = highs.linprog(problem);
      assert.equal(r.status, d.scala.status, f);
      if (r.success) assert.ok(close(r.fun + d.objective_offset, d.scala.objective), `${f}: ${r.fun}`);
    }
  });
});
