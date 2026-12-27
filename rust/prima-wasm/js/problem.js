// What `linprog` does to a problem before any solver sees it, shared by the two that solve it.

export const EMPTY = new Float64Array(0);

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

/** The problem checked and in arrays: the two matrices in CSR, the boxes, and the indices of the
 * integer columns. Throws a `RangeError` for a malformed one. */
export function parse({ c, A_ub, b_ub, A_eq, b_eq, bounds, integrality }) {
  const cost = Float64Array.from(c);
  const n = cost.length;
  const eq = csr(A_eq, n, "A_eq");
  const ub = csr(A_ub, n, "A_ub");
  const rhsEq = vector(b_eq, eq.rows, "b_eq");
  const rhsUb = vector(b_ub, ub.rows, "b_ub");
  const [lower, upper] = boxes(bounds, n);
  const integers =
    integrality == null
      ? []
      : typeof integrality === "number"
        ? integrality
          ? [...Array(n).keys()]
          : []
        : [...integrality].flatMap((v, j) => (v ? [j] : []));
  return { cost, eq, ub, rhsEq, rhsUb, lower, upper, integers };
}
