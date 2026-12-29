# prima-lp

Prima from Python: a first-order linear programming solver (restarted PDHG, the PDLP family)
with presolve, duals and branch-and-bound for integer columns. It is the Rust port of
[Prima](https://github.com/oluies/prima), which is held bit for bit to the Scala implementation.
This package is a thin layer over it.

```python
from prima_lp import linprog

# Dispatch 120 MW from coal (30/MWh, up to 100 MW) and gas (60/MWh, up to 50 MW).
res = linprog(c=[30, 60], A_eq=[[1, 1]], b_eq=[120], bounds=[(0, 100), (0, 50)])
res.status  # 'Optimal'
res.x  # array([100., 20.])
res.eqlin_marginals  # array([60.]): the price the load sets, gas being the marginal unit
```

`linprog` takes its arguments the way `scipy.optimize.linprog` does: dense or `scipy.sparse`
matrices, `bounds` as one `(lo, hi)` pair or one per column with `None` for unbounded, and
`integrality` to make columns integer. The marginals follow scipy's sign convention: each one
is the derivative of the optimal objective with respect to its right-hand side.

```python
# max 5a + 4b subject to 6a + 4b <= 24, a + 2b <= 6, with a and b whole numbers
res = linprog(c=[-5, -4], A_ub=[[6, 4], [1, 2]], b_ub=[24, 6], bounds=(0, 10), integrality=1)
res.x, res.fun, res.nodes  # (array([4., 0.]), -20.0, 5)
```

`method="highs"` hands the same problem to [HiGHS](https://highs.dev), which SciPy includes, and
returns the same `Result`. It is the faster choice for small and medium problems, and a check on
Prima's answer:

```python
linprog(c=[30, 60], A_eq=[[1, 1]], b_eq=[120], bounds=[(0, 100), (0, 50)], method="highs")
```

## With PyPSA and linopy

`prima_lp.linopy` makes Prima the solver behind linopy, and so behind PyPSA. It solves the
model linopy builds and writes the answer back through linopy's own `assign_result`, so PyPSA's
dispatch, flows, prices and statistics read it as they would read HiGHS's:

```python
import pypsa
from prima_lp.linopy import optimize

n = pypsa.Network("my-network")
optimize(n)  # in place of n.optimize(solver_name="highs")
n.buses_t.marginal_price
```

For a linopy model built directly, `prima_lp.linopy.solve(model)` replaces `model.solve()`.
Duals follow HiGHS's convention: the derivative of the objective, in the model's own sense,
with respect to the row's right-hand side. Integer variables go to branch-and-bound, which
reports no duals. It needs linopy 0.10 and PyPSA 1.x, and so Python 3.11 or later:

```bash
pip install "prima-lp[pypsa]"
```

Where the optimum is not unique -- prices on a network with two congested corridors in the
same hour, a dispatch between tied generators -- Prima and HiGHS can both be right and return
different answers. The tests compare them on networks where the answer is unique.

## What to expect from a first-order method

PDHG converges to a tolerance, `tol` (1e-8 by default), not to a vertex. An answer is accurate
to about that tolerance, not to round-off, and on degenerate problems it may sit at a point on
an optimal face rather than at a corner. In exchange, each iteration is only a pair of sparse
matrix-vector products, and memory grows with the number of nonzeros. The branch-and-bound
search allows for that inexactness: it prunes only with a safety margin scaled by each node's
duality gap, and it never reports `Optimal` on the strength of a relaxation that did not
converge.

## Behaviour

- The solve releases the interpreter, so other threads keep running, and Ctrl-C stops an LP at
  its next checkpoint, raising `KeyboardInterrupt`.
- Bad input (wrong shapes, NaN or infinite coefficients, an empty box) raises `ValueError`.
- `presolve=True` (the default) removes fixed columns, empty rows and columns and singleton
  rows, and maps the duals back onto the original rows.
- `method="halpern"` solves by restarted Halpern PDHG, a newer form of the method that needs
  fewer iterations on most large models and more on some.
- `time_limit` is in seconds and applies to the whole MILP search, each relaxation included.

## Installing

```bash
pip install prima-lp       # or: uv add prima-lp
```

Wheels for Linux (x86_64, aarch64), macOS (arm64, x86_64) and Windows (x64). They use the
stable ABI, so one wheel per platform serves CPython 3.10 and later. NumPy and SciPy come with
it.

## Building from source

You need a Rust toolchain:

```bash
cd rust/prima-py
uv venv && uv pip install maturin pytest numpy scipy
uv run maturin develop --release
uv run pytest
```

The tests compare against scipy's HiGHS, and on Prima's shared fixtures they require the same
iterations, restarts and bits Scala computed.
