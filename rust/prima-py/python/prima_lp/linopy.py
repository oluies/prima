"""Prima as the solver behind linopy, and so behind PyPSA.

PyPSA builds a linopy model and hands it to a solver; this solves that model with Prima and
writes the answer back through linopy's own ``Model.assign_result``, so everything downstream
-- PyPSA's dispatch, flows, ``marginal_price``, statistics -- reads it as it would read HiGHS's::

    import pypsa
    from prima_lp.linopy import optimize

    n = pypsa.Network("my-network")
    status, condition = optimize(n)          # in place of n.optimize(solver_name="highs")
    n.buses_t.marginal_price

or, for a linopy model built directly, ``solve(model)`` in place of ``model.solve()``.

Duals follow the convention linopy's HiGHS solver reports: each is the derivative of the
objective, in the model's own sense, with respect to the row's right-hand side. Integer
variables go to Prima's branch-and-bound, which reports no duals.

A first-order method converges to a tolerance (``tol``, 1e-8 by default), not to a vertex: on
a problem whose optimum is not unique -- a dispatch with tied costs, prices on a degenerate
network -- Prima and a simplex solver can both be right and still return different points.

Needs ``linopy`` (``pip install prima-lp[linopy]``), and PyPSA for :func:`optimize`
(``prima-lp[pypsa]``). Both need Python 3.11 or later, where the rest of ``prima_lp`` runs on
3.10.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any, Literal

import numpy as np
import scipy.sparse as sp
from linopy.common import values_to_lookup_array
from linopy.constants import Result, Solution, Status

from prima_lp._linprog import Result as PrimaResult
from prima_lp._linprog import linprog

#: Prima's statuses as linopy termination conditions.
_CONDITION = {
    "Optimal": "optimal",
    "Feasible": "suboptimal",
    "PrimalInfeasible": "infeasible",
    "Infeasible": "infeasible",
    "DualInfeasible": "infeasible_or_unbounded",
    "Unbounded": "infeasible_or_unbounded",
    "IterationLimit": "iteration_limit",
    "TimeLimit": "time_limit",
    "NoSolutionFound": "terminated_by_limit",
    "NumericalError": "imprecise",
    "Interrupted": "user_interrupt",
}


def _split_duals(
    res: PrimaResult, eq: np.ndarray, le: np.ndarray, ge: np.ndarray, flip: float
) -> np.ndarray:
    """Per-row duals in linopy's convention, from ``linprog``'s marginals.

    ``linprog`` reports d(objective)/d(rhs) for the equality rows and the ``<=`` rows; a ``>=``
    row went in negated, so its marginal is with respect to ``-b`` and changes sign. A
    maximisation was solved as a minimisation of ``-c``, so every dual changes sign back.
    """
    dual = np.full(eq.size, np.nan)
    if res.eqlin_marginals.size or res.ineqlin_marginals.size:
        n_le = int(le.sum())
        dual[eq] = res.eqlin_marginals
        dual[le] = res.ineqlin_marginals[:n_le]
        dual[ge] = -res.ineqlin_marginals[n_le:]
    return flip * dual


def solve(
    model: Any,
    *,
    tol: float = 1e-8,
    max_iterations: int = 200_000,
    time_limit: float | None = None,
    presolve: bool = True,
    max_nodes: int = 100_000,
    gap: float = 1e-6,
    method: Literal["prima", "halpern"] = "prima",
) -> tuple[str, str]:
    """Solve a linopy model with Prima and assign the result to it.

    ``method="halpern"`` solves by restarted Halpern PDHG, as in :func:`prima_lp.linprog`. For
    HiGHS, use linopy's own ``solve``.

    Returns linopy's ``(status, termination_condition)``, as ``Model.solve`` does.
    """
    if method not in ("prima", "halpern"):
        raise ValueError(f"method must be 'prima' or 'halpern', got {method!r}")
    m = model.matrices
    sense = np.asarray(m.sense)
    b = np.asarray(m.b, dtype=np.float64)
    c = np.asarray(m.c, dtype=np.float64)
    a = sp.csr_array(m.A) if m.A is not None else sp.csr_array((0, c.size))
    flip = -1.0 if model.objective.sense == "max" else 1.0
    eq, le, ge = sense == "=", sense == "<", sense == ">"

    vtypes = np.asarray(m.vtypes) if m.vtypes is not None else np.array([])
    integer = np.isin(vtypes, ["I", "B"])

    res = linprog(
        flip * c,
        A_ub=sp.vstack([a[le], -a[ge]], format="csr"),
        b_ub=np.concatenate([b[le], -b[ge]]),
        A_eq=a[eq],
        b_eq=b[eq],
        bounds=list(zip(np.asarray(m.lb, np.float64), np.asarray(m.ub, np.float64), strict=True)),
        integrality=integer if integer.any() else None,
        tol=tol,
        max_iterations=max_iterations,
        time_limit=time_limit,
        presolve=presolve,
        max_nodes=max_nodes,
        gap=gap,
        method=method,
    )

    status = Status.from_termination_condition(_CONDITION.get(res.status, "unknown"))
    if res.x.size == 0:
        return model.assign_result(Result(status, None, solver_name="prima"))

    dual = _split_duals(res, eq, le, ge, flip)
    # `fun` is NaN unless the solve is optimal, but linopy reports a time- or iteration-limited
    # solve as status "ok" with its point, and HiGHS gives the objective at that point; so the
    # objective is computed from the point whenever there is one.
    objective = flip * res.fun if res.success else float(c @ res.x)
    solution = Solution(
        values_to_lookup_array(res.x, np.asarray(m.vlabels), size=model._xCounter),
        values_to_lookup_array(dual, np.asarray(m.clabels), size=model._cCounter)
        if not integer.any()
        else np.array([]),
        objective,
    )
    return model.assign_result(Result(status, solution, solver_name="prima"))


def optimize(
    network: Any,
    *,
    extra_functionality: Callable[[Any, Any], None] | None = None,
    assign_all_duals: bool = False,
    solver_options: dict[str, Any] | None = None,
    **model_options: Any,
) -> tuple[str, str]:
    """``network.optimize()`` with Prima as the solver.

    The same steps as PyPSA's own ``optimize``: build the model with ``model_options`` (passed
    to ``network.optimize.create_model``: ``snapshots``, ``multi_investment_periods`` and the
    rest), apply ``extra_functionality``, solve, and on success assign the solution and duals
    and run PyPSA's post-processing. ``solver_options`` go to :func:`solve`.
    """
    network.optimize.create_model(**model_options)
    if extra_functionality is not None:
        extra_functionality(network, model_options.get("snapshots", network.snapshots))
    status, condition = solve(network.model, **(solver_options or {}))
    if status == "ok":
        network.optimize.assign_solution()
        network.optimize.assign_duals(assign_all_duals)
        network.optimize.post_processing()
    return status, condition
