"""``linprog`` in scipy's shape, mapped onto Prima's canonical form.

Prima solves ``min c.x + offset`` subject to ``A_eq x = b_eq`` (the first rows) and
``G x >= h`` (the rest), with ``lo <= x <= hi``. scipy's ``A_ub x <= b_ub`` becomes
``-A_ub x >= -b_ub``, and the duals are mapped back to scipy's convention: the marginals are
the derivatives of the optimal objective with respect to ``b_eq`` and ``b_ub``, so an
upper-bound row that binds on a minimisation has a non-positive one.
"""

import time
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Literal, TypeAlias, cast

import numpy as np
import numpy.typing as npt
import scipy.optimize
import scipy.sparse as sp

from prima_lp import _core

# `TypeAlias` rather than the `type` statement: the floor is Python 3.10, where PyPSA's is.
Bound: TypeAlias = tuple[float | None, float | None]
MatrixLike: TypeAlias = npt.ArrayLike | sp.sparray | sp.spmatrix

Status = Literal[
    "Optimal",
    "Feasible",
    "PrimalInfeasible",
    "DualInfeasible",
    "Infeasible",
    "Unbounded",
    "IterationLimit",
    "TimeLimit",
    "NumericalError",
    "Interrupted",
    "NoSolutionFound",
]

Method = Literal["prima", "highs"]

_EMPTY = np.empty(0)


@dataclass(frozen=True)
class Result:
    """What a solve found.

    ``x`` is empty when there is no point to report. The marginals and reduced costs are
    reported for LPs only, and empty for a MILP or when presolve settled the status alone.
    """

    status: Status
    x: npt.NDArray[np.float64]
    fun: float
    eqlin_marginals: npt.NDArray[np.float64]
    ineqlin_marginals: npt.NDArray[np.float64]
    reduced_costs: npt.NDArray[np.float64]
    iterations: int
    solve_time: float
    #: The best proven bound, for a MILP; equal to ``fun`` within the gap when optimal.
    best_bound: float | None = None
    nodes: int | None = None

    @property
    def success(self) -> bool:
        return self.status == "Optimal"


def _matrix(a: MatrixLike | None, n: int, name: str) -> sp.csr_array:
    if a is None:
        return sp.csr_array((0, n))
    m = sp.csr_array(a, dtype=np.float64)
    if m.ndim != 2 or m.shape[1] != n:
        raise ValueError(f"{name} has shape {m.shape}, expected (rows, {n})")
    return m


def _vector(b: npt.ArrayLike | None, rows: int, name: str) -> npt.NDArray[np.float64]:
    v = np.zeros(0) if b is None else np.asarray(b, dtype=np.float64).ravel()
    if v.shape != (rows,):
        raise ValueError(f"{name} has {v.size} entries for {rows} rows")
    return v


def _one_pair(b: object) -> bool:
    """`(lo, hi)` for every column, as scipy allows, rather than one pair per column."""
    return (
        isinstance(b, (tuple, list)) and len(b) == 2 and all(v is None or np.isscalar(v) for v in b)
    )


def _bounds(bounds: Bound | Sequence[Bound] | None, n: int) -> tuple[np.ndarray, np.ndarray]:
    def side(v: float | None, inf: float) -> float:
        return inf if v is None else float(v)

    if bounds is None:
        pairs: list[Bound] = [(0.0, None)] * n
    elif _one_pair(bounds):
        pairs = [cast(Bound, tuple(bounds))] * n
    else:
        pairs = list(cast(Sequence[Bound], bounds))
        if len(pairs) != n:
            raise ValueError(f"{len(pairs)} bounds for {n} variables")
    lower = np.array([side(lo, -np.inf) for lo, _ in pairs], dtype=np.float64)
    upper = np.array([side(hi, np.inf) for _, hi in pairs], dtype=np.float64)
    return lower, upper


#: HiGHS takes no smaller feasibility tolerance.
_HIGHS_MIN_TOL = 1e-10


def _highs_lp(problem: dict[str, Any], options: dict[str, Any]) -> Result:
    start = time.perf_counter()
    r = scipy.optimize.linprog(**problem, method="highs", options=options)
    if r.status == 4 and "unbounded or infeasible" in r.message and options["presolve"]:
        # Presolve can prove "one of the two" without learning which. The simplex tells.
        r = scipy.optimize.linprog(**problem, method="highs", options=options | {"presolve": False})
    elapsed = time.perf_counter() - start

    # SciPy gives both limits the one status, and names them only in the message.
    limit: Status = "TimeLimit" if "Time limit" in r.message else "IterationLimit"
    names: dict[int, Status] = {
        0: "Optimal",
        1: limit,
        2: "PrimalInfeasible",
        3: "DualInfeasible",
    }
    status = names.get(r.status, "NumericalError")
    if status != "Optimal":
        return Result(status, _EMPTY, np.nan, _EMPTY, _EMPTY, _EMPTY, int(r.nit), elapsed)
    return Result(
        status=status,
        x=r.x,
        fun=float(r.fun),
        eqlin_marginals=r.eqlin.marginals,
        ineqlin_marginals=r.ineqlin.marginals,
        reduced_costs=r.lower.marginals + r.upper.marginals,
        iterations=int(r.nit),
        solve_time=elapsed,
    )


def _highs_milp(
    cost: np.ndarray,
    rows: list[tuple[sp.csr_array, Any, Any]],
    lower: np.ndarray,
    upper: np.ndarray,
    integers: np.ndarray,
    options: dict[str, Any],
) -> Result:
    start = time.perf_counter()
    r = scipy.optimize.milp(
        cost,
        integrality=integers.astype(int),
        bounds=scipy.optimize.Bounds(lower, upper),
        constraints=[scipy.optimize.LinearConstraint(*row) for row in rows if row[0].shape[0]],
        options={k: v for k, v in options.items() if v is not None},
    )
    elapsed = time.perf_counter() - start
    status: Status
    if r.x is not None:
        status = "Optimal" if r.status == 0 else "Feasible"
    elif r.status == 2:
        status = "Infeasible"
    elif "unbounded" in r.message:
        # `Unbounded` is of the relaxation, as it is from Prima: the problem may be infeasible.
        status = "Unbounded"
    else:
        status = "NoSolutionFound"
    return Result(
        status=status,
        x=_EMPTY if r.x is None else r.x,
        fun=np.nan if r.x is None else float(r.fun),
        eqlin_marginals=_EMPTY,
        ineqlin_marginals=_EMPTY,
        reduced_costs=_EMPTY,
        iterations=0,
        solve_time=elapsed,
        best_bound=r.mip_dual_bound,
        nodes=r.mip_node_count,
    )


def linprog(
    c: npt.ArrayLike,
    A_ub: MatrixLike | None = None,
    b_ub: npt.ArrayLike | None = None,
    A_eq: MatrixLike | None = None,
    b_eq: npt.ArrayLike | None = None,
    bounds: Bound | Sequence[Bound] | None = (0, None),
    integrality: npt.ArrayLike | None = None,
    *,
    tol: float = 1e-8,
    max_iterations: int = 100_000,
    time_limit: float | None = None,
    presolve: bool = True,
    max_nodes: int = 100_000,
    gap: float = 1e-6,
    method: Method = "prima",
) -> Result:
    """Minimise ``c @ x`` subject to ``A_ub @ x <= b_ub``, ``A_eq @ x == b_eq`` and ``bounds``.

    The arguments mean what they do in ``scipy.optimize.linprog``: matrices dense or
    ``scipy.sparse``, ``bounds`` one ``(lo, hi)`` pair for all columns or one per column with
    ``None`` for no bound, and ``integrality`` non-zero for an integer column.

    ``tol`` is PDHG's relative and absolute tolerance: a first-order method converges to a
    tolerance rather than to a vertex, so an answer is accurate to about ``tol`` and not to
    round-off. ``time_limit`` is in seconds. ``gap`` is the MILP's absolute and relative
    optimality gap. ``presolve`` applies to LPs.

    ``method="highs"`` solves with HiGHS, which SciPy includes, and returns the same ``Result``.
    HiGHS is a simplex solver: far faster than Prima on small and medium problems, and it ends
    at a vertex. ``presolve`` then applies to MILPs too, ``max_nodes`` is as described, and for
    a MILP ``gap`` is the relative gap alone and ``tol`` has no effect.
    """
    if method not in ("prima", "highs"):
        raise ValueError(f"method must be 'prima' or 'highs', got {method!r}")
    cost = np.asarray(c, dtype=np.float64).ravel()
    n = cost.size
    a_eq, a_ub = _matrix(A_eq, n, "A_eq"), _matrix(A_ub, n, "A_ub")
    rhs_eq = _vector(b_eq, a_eq.shape[0], "b_eq")
    rhs_ub = _vector(b_ub, a_ub.shape[0], "b_ub")
    lower, upper = _bounds(bounds, n)

    integers = np.zeros(n, dtype=bool)
    if integrality is not None:
        integers |= np.asarray(integrality) != 0

    if method == "highs":
        if integers.any():
            return _highs_milp(
                cost,
                [(a_ub, -np.inf, rhs_ub), (a_eq, rhs_eq, rhs_eq)],
                lower,
                upper,
                integers,
                {
                    "presolve": presolve,
                    "node_limit": max_nodes,
                    "mip_rel_gap": gap,
                    "time_limit": time_limit,
                },
            )
        return _highs_lp(
            {
                "c": cost,
                "A_ub": a_ub,
                "b_ub": rhs_ub,
                "A_eq": a_eq,
                "b_eq": rhs_eq,
                "bounds": np.column_stack([lower, upper]),
            },
            {
                "presolve": presolve,
                "maxiter": max_iterations,
                "time_limit": time_limit,
                "primal_feasibility_tolerance": max(tol, _HIGHS_MIN_TOL),
                "dual_feasibility_tolerance": max(tol, _HIGHS_MIN_TOL),
            },
        )

    # Equalities first, then the `<=` rows negated into `>=`.
    a = sp.csr_array(sp.vstack([a_eq, -a_ub], format="csr"), dtype=np.float64)
    a.sum_duplicates()
    rhs = np.concatenate([rhs_eq, -rhs_ub])
    problem = (
        cost,
        0.0,
        a.indptr.astype(np.int64),
        a.indices.astype(np.int64),
        a.data,
        rhs,
        a_eq.shape[0],
        lower,
        upper,
    )
    if integers.any():
        r = _core.solve_milp(
            *problem,
            np.flatnonzero(integers).tolist(),
            eps_abs=tol,
            eps_rel=tol,
            max_iterations=max_iterations,
            time_limit=time_limit,
            max_nodes=max_nodes,
            gap_abs=gap,
            gap_rel=gap,
        )
        return Result(
            status=r["status"],
            x=r["x"],
            fun=r["objective"],
            eqlin_marginals=_EMPTY,
            ineqlin_marginals=_EMPTY,
            reduced_costs=_EMPTY,
            iterations=0,
            solve_time=r["solve_time"],
            best_bound=r["best_bound"],
            nodes=r["nodes"],
        )

    r = _core.solve_lp(
        *problem,
        eps_abs=tol,
        eps_rel=tol,
        max_iterations=max_iterations,
        time_limit=time_limit,
        presolve=presolve,
    )
    if "x" not in r:
        # Presolve settled it: there is no point and no multiplier to report.
        return Result(r["status"], _EMPTY, np.nan, _EMPTY, _EMPTY, _EMPTY, 0, 0.0)
    optimal = r["status"] == "Optimal"
    dual = r["dual"]
    m_eq = a_eq.shape[0]
    return Result(
        status=r["status"],
        x=r["x"],
        fun=r["objective"] if optimal else np.nan,
        eqlin_marginals=dual[:m_eq],
        # d(objective)/d(b_ub) = -(dual of the negated row).
        ineqlin_marginals=-dual[m_eq:],
        reduced_costs=r["reduced_costs"],
        iterations=r["iterations"],
        solve_time=r["solve_time"],
    )
