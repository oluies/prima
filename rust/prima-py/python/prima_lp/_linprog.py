"""``linprog`` in scipy's shape, mapped onto Prima's canonical form.

Prima solves ``min c.x + offset`` subject to ``A_eq x = b_eq`` (the first rows) and
``G x >= h`` (the rest), with ``lo <= x <= hi``. scipy's ``A_ub x <= b_ub`` becomes
``-A_ub x >= -b_ub``, and the duals are mapped back to scipy's convention: the marginals are
the derivatives of the optimal objective with respect to ``b_eq`` and ``b_ub``, so an
upper-bound row that binds on a minimisation has a non-positive one.
"""

import time
import warnings
from collections.abc import Callable, Sequence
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

Method = Literal["prima", "halpern", "highs"]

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
#: HiGHS's ``mip_feasibility_tolerance``: how far from a whole number an integer column may be.
_HIGHS_INTEGRALITY = 1e-6

#: HiGHS takes a coefficient this small or smaller for zero, and cannot be told not to.
_HIGHS_DROPPED = 1e-12

#: Options that stop HiGHS from changing the problem as it reads it. By default it drops
#: coefficients up to 1e-9 and takes finite bounds from 1e20 for infinite, and then answers for
#: the problem that is left.
_HIGHS_AS_GIVEN = {
    "small_matrix_value": _HIGHS_DROPPED,
    "large_matrix_value": np.inf,
    "infinite_bound": np.inf,
    "infinite_cost": np.inf,
}


def _check_for_highs(
    cost: np.ndarray,
    rows: Sequence[tuple[sp.csr_array, np.ndarray]],
    lower: np.ndarray,
    upper: np.ndarray,
    tol: float,
    max_iterations: int,
    time_limit: float | None,
) -> None:
    """Refuse what Prima refuses, in its words. SciPy lets some of it through to an answer."""
    if not tol >= 0:
        raise ValueError(f"tol must be non-negative, got {tol}")
    if max_iterations <= 0:
        raise ValueError("max_iterations must be positive")
    if time_limit is not None and not 0 <= time_limit < np.inf:
        raise ValueError(f"time_limit must be non-negative, got {time_limit}")
    if not np.isfinite(cost).all():
        raise ValueError("the objective is not finite")
    for a, b in rows:
        if not np.isfinite(b).all():
            raise ValueError("the right-hand side is not finite")
        if not np.isfinite(a.data).all():
            raise ValueError("a coefficient is not finite")
        if ((a.data != 0) & (abs(a.data) <= _HIGHS_DROPPED)).any():
            raise ValueError("a coefficient is 1e-12 or less, which HiGHS would take for zero")
    bad = ~(lower <= upper) | (lower == np.inf) | (upper == -np.inf)
    if bad.any():
        j = int(np.flatnonzero(bad)[0])
        raise ValueError(f"variable {j} has an empty or invalid box [{lower[j]}, {upper[j]}]")


def _run_highs(
    solve: Callable[[dict[str, Any]], Any], options: dict[str, Any]
) -> tuple[Any, float]:
    """SciPy's result and the seconds it took."""
    start = time.perf_counter()
    with warnings.catch_warnings():
        # SciPy passes on the options it does not know, and says that it does. SciPy 1.11 also
        # says that it does not, for values it calls out of range, and passes them on too.
        warnings.filterwarnings("ignore", message="Unrecognized options detected")
        warnings.filterwarnings("ignore", message='Option ".*" is ".*", but only values in')
        r = solve(options | _HIGHS_AS_GIVEN)
        if "unbounded or infeasible" in r.message and options["presolve"]:
            # Presolve can prove "one of the two" without learning which. Without it HiGHS does.
            again = options | {"presolve": False}
            if options["time_limit"] is not None:
                left = options["time_limit"] - (time.perf_counter() - start)
                again["time_limit"] = max(0.0, left)
            r = solve(again | _HIGHS_AS_GIVEN)
    return r, time.perf_counter() - start


def _highs_lp(problem: dict[str, Any], options: dict[str, Any]) -> Result:
    r, elapsed = _run_highs(
        lambda o: scipy.optimize.linprog(**problem, method="highs", options=o), options
    )
    # SciPy gives both limits the one status, and names them only in the message.
    limit: Status = "TimeLimit" if "Time limit" in r.message else "IterationLimit"
    names: dict[int, Status] = {
        0: "Optimal",
        1: limit,
        2: "PrimalInfeasible",
        3: "DualInfeasible",
    }
    status = names.get(r.status, "NumericalError")
    if status == "PrimalInfeasible" and "Model error" in r.message:
        # SciPy's status for a problem HiGHS would not take, too.
        status = "NumericalError"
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
    # HiGHS 1.12, which SciPy 1.18 has, can return a wrong optimum where presolve meets a fractional
    # bound on an integer column. The whole numbers inside are the same problem. A bound that is
    # whole to HiGHS's own tolerance stays that number, and a box left empty is infeasible.
    lower = np.where(integers, np.ceil(lower - _HIGHS_INTEGRALITY), lower)
    upper = np.where(integers, np.floor(upper + _HIGHS_INTEGRALITY), upper)

    def solve(o: dict[str, Any]) -> Any:
        return scipy.optimize.milp(
            cost,
            integrality=integers.astype(int),
            bounds=scipy.optimize.Bounds(lower, upper),
            constraints=[scipy.optimize.LinearConstraint(*row) for row in rows if row[0].shape[0]],
            options={k: v for k, v in o.items() if v is not None},
        )

    r, elapsed = _run_highs(solve, options)
    status: Status
    if r.x is not None:
        status = "Optimal" if r.status == 0 else "Feasible"
    elif r.status == 2 and "Model error" not in r.message:
        status = "Infeasible"
    elif "unbounded" in r.message:
        # `Unbounded` is of the relaxation, as it is from Prima: the problem may be infeasible.
        status = "Unbounded"
    else:
        status = "NoSolutionFound"
    # Without a solution Prima's bound is infinite: nothing is better once the search has ended,
    # and everything may be if it was stopped. SciPy gives no numbers then.
    bound = -np.inf if status == "NoSolutionFound" else np.inf
    return Result(
        status=status,
        x=_EMPTY if r.x is None else r.x,
        fun=np.inf if r.x is None else float(r.fun),
        eqlin_marginals=_EMPTY,
        ineqlin_marginals=_EMPTY,
        reduced_costs=_EMPTY,
        iterations=0,
        solve_time=elapsed,
        best_bound=bound if r.x is None or r.mip_dual_bound is None else float(r.mip_dual_bound),
        nodes=0 if r.mip_node_count is None else int(r.mip_node_count),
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

    ``method="halpern"`` solves with Prima by restarted Halpern PDHG, a newer form of its method
    that needs fewer iterations on most large models and more on some.

    ``method="highs"`` solves with HiGHS, which SciPy includes, and returns the same ``Result``.
    HiGHS is a simplex solver: far faster than Prima on small and medium problems, and it ends
    at a vertex. ``presolve`` then applies to MILPs too, and for a MILP ``gap`` is the relative
    gap alone and ``tol`` and ``max_iterations`` have no effect. A coefficient other than zero of
    1e-12 or less is refused, since HiGHS would drop it.
    """
    if method not in ("prima", "halpern", "highs"):
        raise ValueError(f"method must be 'prima', 'halpern' or 'highs', got {method!r}")
    cost = np.asarray(c, dtype=np.float64).ravel()
    n = cost.size
    a_eq, a_ub = _matrix(A_eq, n, "A_eq"), _matrix(A_ub, n, "A_ub")
    rhs_eq = _vector(b_eq, a_eq.shape[0], "b_eq")
    rhs_ub = _vector(b_ub, a_ub.shape[0], "b_ub")
    lower, upper = _bounds(bounds, n)

    integers = np.zeros(n, dtype=bool)
    if integrality is not None:
        integers |= np.asarray(integrality) != 0

    # Without columns there is nothing to solve, and SciPy refuses the problem: Prima answers.
    if method == "highs" and n > 0:
        _check_for_highs(
            cost, [(a_eq, rhs_eq), (a_ub, rhs_ub)], lower, upper, tol, max_iterations, time_limit
        )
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
            halpern=method == "halpern",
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
        halpern=method == "halpern",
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
