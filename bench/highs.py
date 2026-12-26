"""Prima and HiGHS, each through its Python package, on one problem solved to an optimum.

`uv run --with prima-lp==VERSION --with scipy highs.py FILE.json ROUNDS` prints a JSON object.
"""

import json
import sys
import time

import numpy as np
import scipy
import scipy.sparse as sp
from prima_lp import linprog as prima
from scipy.optimize import linprog as highs

with open(sys.argv[1]) as f:
    d = json.load(f)
a = sp.csr_matrix((d["values"], d["col_indices"], d["row_ptr"]), shape=(d["rows"], d["cols"]))
eq, rhs = d["num_equalities"], np.array(d["rhs"])
bounds = [(lo, hi) for lo, hi in zip(d["lower"], d["upper"], strict=True)]
problem = {
    "c": d["objective"], "A_ub": -a[eq:], "b_ub": -rhs[eq:], "A_eq": a[:eq], "b_eq": rhs[:eq], "bounds": bounds,
}


def timed(solve):
    start = time.perf_counter()
    r = solve()
    return time.perf_counter() - start, r


solvers = {
    "HiGHS dual simplex": lambda: highs(**problem, method="highs-ds"),
    "HiGHS interior point": lambda: highs(**problem, method="highs-ipm"),
    "Prima, 1e-4": lambda: prima(**problem, tol=1e-4, max_iterations=5_000_000),
    "Prima, 1e-8": lambda: prima(**problem, tol=1e-8, max_iterations=5_000_000),
}
out = []
for name, solve in solvers.items():
    runs = [timed(solve) for _ in range(int(sys.argv[2]))]
    r = runs[0][1]
    # scipy's status is 0 for an optimum, Prima's is the word.
    if r.status not in (0, "Optimal"):
        sys.exit(f"{name}: status {r.status}")
    iterations = int(r.nit if name.startswith("HiGHS") else r.iterations)
    out.append({"name": name, "seconds": min(t for t, _ in runs), "objective": r.fun, "iterations": iterations})
print(json.dumps({"scipy": scipy.__version__, "solvers": out}))
