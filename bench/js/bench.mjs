// node bench.mjs FILE.json ROUNDS: times the solve in the WebAssembly build, as bench/rust does.
// run.py copies it beside an installed `prima-lp`.
import { readFileSync } from "node:fs";
import { init, solveLp } from "prima-lp";

const d = JSON.parse(readFileSync(process.argv[2], "utf8"));
const floats = (a, nullAs = NaN) => Float64Array.from(a, (v) => (v === null ? nullAs : v));
const args = [
  floats(d.objective), d.objective_offset, Uint32Array.from(d.row_ptr), Uint32Array.from(d.col_indices),
  floats(d.values), floats(d.rhs), d.num_equalities, floats(d.lower, -Infinity), floats(d.upper, Infinity),
];
await init();
for (let i = Number(process.argv[3]); i > 0; i--) {
  const start = performance.now();
  const r = solveLp(...args, 1e-8, 1e-8, 30_000, undefined, false);
  const ms = performance.now() - start;
  const bits = new BigUint64Array(new Float64Array([r.objective]).buffer)[0];
  console.log(`${r.status} ${r.iterations} ${r.restarts} ${bits} ${ms.toFixed(1)}`);
}
