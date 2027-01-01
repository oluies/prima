"""prima_lp against scipy's HiGHS, and against what Scala Prima computed on the shared fixtures."""

import json
import warnings
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint
from scipy.optimize import linprog as highs
from scipy.optimize import milp as highs_milp

from prima_lp import _core, linprog

FIXTURES = Path(__file__).resolve().parents[3] / "fixtures"


def dispatch() -> dict[str, Any]:
    return {"c": [30, 60], "A_eq": [[1, 1]], "b_eq": [120], "bounds": [(0, 100), (0, 50)]}


def test_the_dispatch_example_and_its_price():
    res = linprog(**dispatch())
    assert res.success, res
    np.testing.assert_allclose(res.x, [100, 20], atol=1e-6)
    assert res.fun == pytest.approx(30 * 100 + 60 * 20, rel=1e-8)
    np.testing.assert_allclose(res.eqlin_marginals, [60], rtol=1e-6)


def test_marginals_follow_scipys_sign_convention():
    # min -x - y st x + 2y <= 4, 3x + y <= 6: both rows bind, so both marginals are non-zero,
    # and on a minimisation scipy reports them non-positive.
    args: dict[str, Any] = {"c": [-1, -1], "A_ub": [[1, 2], [3, 1]], "b_ub": [4, 6]}
    ours, theirs = linprog(**args), highs(**args, method="highs")
    assert ours.success
    assert ours.fun == pytest.approx(theirs.fun, rel=1e-7)
    np.testing.assert_allclose(ours.ineqlin_marginals, theirs.ineqlin.marginals, atol=1e-6)
    assert (ours.ineqlin_marginals <= 1e-9).all()


@pytest.mark.parametrize("presolve", [True, False])
@pytest.mark.parametrize("seed", range(6))
def test_random_feasible_lps_agree_with_highs(seed, presolve):
    rng = np.random.default_rng(seed)
    n, m_ub, m_eq = 30, 12, 5
    a_ub = sp.random_array((m_ub, n), density=0.3, rng=rng)
    a_eq = sp.random_array((m_eq, n), density=0.3, rng=rng)
    x0 = rng.uniform(0, 1, n)  # feasible by construction
    args: dict[str, Any] = {
        "c": rng.uniform(-1, 1, n),
        "A_ub": a_ub,
        "b_ub": a_ub @ x0 + rng.uniform(0, 1, m_ub),
        "A_eq": a_eq,
        "b_eq": a_eq @ x0,
        "bounds": (0, 2),
    }
    ours, theirs = linprog(**args, presolve=presolve, tol=1e-9), highs(**args, method="highs")
    assert ours.success and theirs.success, ours
    assert ours.fun == pytest.approx(theirs.fun, rel=1e-6, abs=1e-6)


def test_infeasible_and_unbounded():
    assert linprog(c=[1], A_eq=[[1]], b_eq=[5], bounds=(0, 1)).status == "PrimalInfeasible"
    res = linprog(c=[1], A_eq=[[1]], b_eq=[5], bounds=(0, 1), presolve=False)
    assert res.status == "PrimalInfeasible"
    assert not res.success
    assert linprog(c=[-1, 0], A_ub=[[0, 1]], b_ub=[1]).status == "DualInfeasible"


def test_integrality_goes_to_branch_and_bound():
    # max 5a + 4b st 6a + 4b <= 24, a + 2b <= 6: the relaxation is (3, 1.5), the integer
    # optimum (4, 0).
    args: dict[str, Any] = {
        "c": [-5, -4],
        "A_ub": [[6, 4], [1, 2]],
        "b_ub": [24, 6],
        "bounds": (0, 10),
    }
    relaxed = linprog(**args)
    assert relaxed.fun == pytest.approx(-21, rel=1e-7)
    res = linprog(**args, integrality=[1, 1])
    assert res.status == "Optimal", res
    np.testing.assert_array_equal(res.x, [4, 0])
    assert res.fun == -20
    assert res.nodes is not None and res.nodes > 1
    assert res.best_bound == pytest.approx(-20, abs=1e-6)


def test_a_binary_knapsack_agrees_with_highs():
    values = np.array([41.0, 50, 49, 59, 45, 47, 12, 33, 21, 44, 51, 19, 28, 37, 40, 25])
    weights = np.array([31.0, 27, 12, 34, 22, 19, 8, 16, 11, 24, 29, 9, 14, 20, 23, 13])
    ours = linprog(-values, A_ub=[weights], b_ub=[120], bounds=(0, 1), integrality=1)
    theirs = highs_milp(
        -values,
        constraints=LinearConstraint([weights], -np.inf, 120),
        bounds=Bounds(0, 1),
        integrality=np.ones(16),
    )
    assert ours.status == "Optimal"
    assert ours.fun == pytest.approx(theirs.fun, abs=1e-9)


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"c": [1, 1], "A_ub": [[1, 1, 1]], "b_ub": [1]}, "A_ub has shape"),
        ({"c": [1], "A_ub": [[1]], "b_ub": [1, 2]}, "b_ub has 2 entries"),
        ({"c": [1], "bounds": [(2, 1)]}, "empty or invalid box"),
        ({"c": [np.nan]}, "objective is not finite"),
        ({"c": [1], "A_ub": [[np.inf]], "b_ub": [1]}, "not finite"),
        ({"c": [1, 1], "bounds": [(0, 1)]}, "1 bounds for 2 variables"),
    ],
)
def test_bad_input_is_a_value_error_not_a_panic(kwargs, message):
    with pytest.raises(ValueError, match=message):
        linprog(**kwargs)


def test_bounds_forms():
    free = linprog(c=[1], A_ub=[[-1]], b_ub=[3], bounds=(None, None))
    assert free.x[0] == pytest.approx(-3, abs=1e-6)
    per_column = linprog(c=[1, 1], bounds=[(1, 2), (-1, None)])
    np.testing.assert_allclose(per_column.x, [1, -1], atol=1e-9)


def _array(values, null_as):
    return np.array([null_as if v is None else v for v in values], dtype=np.float64)


def _lp_fixtures():
    return sorted((FIXTURES / "lp").glob("*.json"))


@pytest.mark.parametrize("section", ["scala", "halpern"])
@pytest.mark.parametrize("path", _lp_fixtures(), ids=lambda p: p.stem)
def test_reaches_scalas_bits_on_the_shared_fixtures(path, section):
    # The binding adds nothing between Python and the Rust core, which the conformance tests
    # hold to Scala bit for bit; so the same holds from here.
    d = json.loads(path.read_text())
    r = _core.solve_lp(
        _array(d["objective"], np.nan),
        d["objective_offset"],
        np.array(d["row_ptr"], dtype=np.int64),
        np.array(d["col_indices"], dtype=np.int64),
        _array(d["values"], np.nan),
        _array(d["rhs"], np.nan),
        d["num_equalities"],
        _array(d["lower"], -np.inf),
        _array(d["upper"], np.inf),
        eps_abs=1e-9,
        eps_rel=1e-9,
        max_iterations=200_000,
        time_limit=None,
        presolve=False,
        halpern=section == "halpern",
    )
    want = d[section]
    assert r["status"] == want["status"]
    assert (r["iterations"], r["restarts"]) == (want["iterations"], want["restarts"])
    if want["status"] == "Optimal":
        assert r["objective"] == want["objective"]
        np.testing.assert_array_equal(r["x"], want["primal"])
        np.testing.assert_array_equal(r["dual"], want["dual"])


def test_the_interpreter_is_released_while_solving():
    # Another thread's clock readings, counted only in the middle half of the Rust call: the
    # Python work either side of it would let the thread run even if the solve held the
    # interpreter, which is what an earlier version of this test measured and passed on.
    import threading
    import time

    m, n = 400, 800
    a = sp.csr_array(sp.random_array((m, n), density=0.02, rng=np.random.default_rng(1)))
    args = (
        np.ones(n),
        0.0,
        a.indptr.astype(np.int64),
        a.indices.astype(np.int64),
        a.data,
        np.ones(m),
        0,
        np.zeros(n),
        np.full(n, np.inf),
    )
    stamps: list[float] = []
    done = threading.Event()

    def tick():
        while not done.is_set():
            stamps.append(time.perf_counter())

    t = threading.Thread(target=tick)
    t.start()
    while not stamps:
        pass
    start = time.perf_counter()
    try:
        r = _core.solve_lp(
            *args,
            eps_abs=1e-9,
            eps_rel=1e-9,
            max_iterations=200_000,
            time_limit=None,
            presolve=False,
        )
    finally:
        end = time.perf_counter()
        done.set()
        t.join()
    assert r["iterations"] > 0
    quarter = (end - start) / 4
    assert end - start > 0.05, f"the solve took {end - start:.3f}s, too short to judge"
    during = [s for s in stamps if start + quarter < s < end - quarter]
    assert len(during) > 100, f"{len(during)} ticks in the middle of a {end - start:.2f}s solve"


def test_ctrl_c_stops_a_solve_and_raises_keyboard_interrupt():
    # In a child process, so the signal cannot reach pytest itself. The solve is set never to
    # converge; without the signal check it would run to a billion iterations.
    import subprocess
    import sys

    script = """
import os, signal, threading
import numpy as np, scipy.sparse as sp
from prima_lp import linprog
a = sp.random_array((2000, 4000), density=0.005, rng=np.random.default_rng(2))
threading.Timer(0.3, lambda: os.kill(os.getpid(), signal.SIGINT)).start()
try:
    r = linprog(np.ones(4000), A_ub=-a, b_ub=-np.ones(2000), tol=1e-14,
                max_iterations=10**9, presolve=False)
    print("finished", r.status)
except KeyboardInterrupt:
    print("interrupted")
"""
    out = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=120
    )
    assert out.stdout.strip() == "interrupted", out.stdout + out.stderr


def test_highs_returns_the_same_result_as_prima():
    # Every field a caller reads, on a problem with both kinds of row and a unique dual.
    args: dict[str, Any] = {
        "c": [30, 60, 5],
        "A_ub": [[0, 0, -1]],
        "b_ub": [-2],
        "A_eq": [[1, 1, 0]],
        "b_eq": [120],
        "bounds": [(0, 100), (0, 50), (0, None)],
    }
    ours, theirs = linprog(**args), linprog(**args, method="highs")
    assert ours.status == theirs.status == "Optimal"
    assert theirs.fun == pytest.approx(ours.fun, rel=1e-7)
    np.testing.assert_allclose(theirs.x, ours.x, atol=1e-6)
    np.testing.assert_allclose(theirs.eqlin_marginals, ours.eqlin_marginals, atol=1e-6)
    np.testing.assert_allclose(theirs.ineqlin_marginals, ours.ineqlin_marginals, atol=1e-6)
    np.testing.assert_allclose(theirs.reduced_costs, ours.reduced_costs, atol=1e-6)
    np.testing.assert_allclose(theirs.reduced_costs, [-30, 0, 0], atol=1e-6)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"c": [1], "A_ub": [[1]], "b_ub": [-1]},
        {"c": [-1]},
        {"c": [-1, 0], "A_ub": [[-1, 1]], "b_ub": [4]},
        {"c": [1], "bounds": (0.2, 0.8), "integrality": 1},
        {"c": [-1], "integrality": 1},
        {"c": [], "A_ub": np.zeros((1, 0)), "b_ub": [-1]},
        # HiGHS's presolve proves this one "unbounded or infeasible".
        {
            "c": [-4, -1, 5, 1],
            "A_eq": [[3, 0, -4, 2], [3, 0, -4, 3]],
            "b_eq": [-6, -2],
            "bounds": [(-2, None), (1, None), (-1, 4), (-2, 2)],
            "integrality": 1,
        },
    ],
)
def test_highs_gives_a_problem_without_an_optimum_primas_status(kwargs):
    ours, theirs = linprog(**kwargs), linprog(**kwargs, method="highs")
    assert theirs.status == ours.status
    assert theirs.x.size == 0
    np.testing.assert_equal(theirs.fun, ours.fun)
    assert theirs.best_bound == ours.best_bound
    assert (theirs.nodes is None) == (ours.nodes is None)


def test_highs_solves_a_milp():
    kwargs: dict[str, Any] = {
        "c": [-5, -4],
        "A_ub": [[6, 4], [1, 2]],
        "b_ub": [23, 6],
        "A_eq": [[1, -1]],
        "b_eq": [1],
        "bounds": (0, 10),
        "integrality": 1,
    }
    ours, theirs = linprog(**kwargs), linprog(**kwargs, method="highs")
    assert ours.status == theirs.status == "Optimal"
    np.testing.assert_allclose(theirs.x, ours.x, atol=1e-6)
    assert theirs.best_bound == pytest.approx(ours.fun)
    assert theirs.nodes is not None


def test_highs_is_right_where_an_integer_column_has_a_fractional_bound():
    # SciPy 1.18's HiGHS answers -90 when it is given these bounds as they are.
    res = linprog(
        [-4, 8, 20],
        A_ub=[[8, 0, 0], [-1, -1, 4], [5, -4, 8], [7, -2, 0], [7, 1, 0]],
        b_ub=[56, 21, 91, 53, 49],
        bounds=[(0, 25.7), (-2.5, 22.5), (-2.5, 23.2)],
        integrality=[1, 1, 0],
        method="highs",
    )
    assert res.status == "Optimal"
    assert res.fun == pytest.approx(-94)
    np.testing.assert_allclose(res.x, [7, -2, -2.5], atol=1e-6)


@pytest.mark.parametrize("method", ["prima", "highs"])
def test_the_whole_numbers_in_a_fractional_box(method: Literal["prima", "highs"]):
    def least(lo, hi, cost=1):
        return linprog([cost], bounds=(lo, hi), integrality=1, method=method)

    assert least(0.5, 2.5).fun == pytest.approx(1)
    assert least(0.5, 2.5, cost=-1).fun == pytest.approx(-2)
    assert least(-2.5, None).fun == pytest.approx(-2)
    # Whole but for rounding, and none at all.
    assert least(2 + 1e-9, 5).fun == pytest.approx(2)
    assert least(0.2, 0.8).status == "Infeasible"


def test_highs_reports_the_limit_it_reached():
    rng = np.random.default_rng(1)
    a = rng.random((300, 500))
    kwargs: dict[str, Any] = {"c": rng.random(500), "A_ub": -a, "b_ub": -a.sum(1) / 3}
    assert linprog(**kwargs, method="highs", time_limit=1e-3).status == "TimeLimit"
    assert linprog(**kwargs, method="highs", max_iterations=5).status == "IterationLimit"

    a = rng.integers(1, 60, (30, 60))
    kwargs = {"c": -rng.random(60), "A_ub": a, "b_ub": a.sum(1) / 3, "bounds": (0, 1)}
    stopped = linprog(**kwargs, integrality=1, method="highs", max_nodes=1)
    assert stopped.status == "Feasible"
    assert stopped.best_bound is not None and stopped.best_bound < stopped.fun
    stopped = linprog(**kwargs, integrality=1, method="highs", time_limit=1e-4)
    assert stopped.status == "NoSolutionFound"


@pytest.mark.parametrize("integrality", [None, 1])
@pytest.mark.parametrize(
    ("kwargs", "x"),
    [
        # HiGHS's defaults drop the first coefficient, take the next two bounds for infinite and
        # refuse the last problem.
        ({"A_ub": [[-1e-10]], "b_ub": [-1]}, 1e10),
        ({"bounds": (-1e20, None)}, -1e20),
        ({"A_ub": [[-1]], "b_ub": [1e20], "bounds": (None, None)}, -1e20),
        ({"A_ub": [[-1e16]], "b_ub": [-1e16]}, 1),
    ],
)
def test_highs_answers_for_the_problem_it_was_given(kwargs, x, integrality):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        res = linprog([1], **kwargs, integrality=integrality, method="highs")
    assert res.status == "Optimal"
    np.testing.assert_allclose(res.x, [x], rtol=1e-6)


@pytest.mark.parametrize("integrality", [None, 1])
@pytest.mark.parametrize(
    "kwargs",
    [
        {"c": [np.nan]},
        {"c": [1], "A_ub": [[np.nan]], "b_ub": [1]},
        {"c": [1], "A_ub": [[1]], "b_ub": [np.nan]},
        {"c": [1], "A_ub": [[1]], "b_ub": [np.inf]},
        {"c": [1], "bounds": (2, 1)},
        {"c": [1], "bounds": (np.nan, 1)},
        {"c": [1], "tol": np.nan},
        {"c": [1], "max_iterations": 0},
        {"c": [1], "time_limit": -1},
        {"c": [1], "time_limit": np.nan},
    ],
)
def test_highs_refuses_what_prima_refuses(kwargs, integrality):
    for method in ("prima", "highs"):
        with pytest.raises(ValueError):
            linprog(**kwargs, integrality=integrality, method=method)


def test_highs_refuses_a_coefficient_it_would_drop():
    with pytest.raises(ValueError, match="HiGHS would take for zero"):
        linprog([1], A_ub=[[-1e-12]], b_ub=[-1], method="highs")


@pytest.mark.parametrize("integrality", [None, 1])
def test_halpern_reaches_the_same_optimum(integrality):
    res = linprog(
        [30, 60],
        A_eq=[[1, 1]],
        b_eq=[120],
        bounds=[(0, 100), (0, 50)],
        integrality=integrality,
        method="halpern",
    )
    assert res.status == "Optimal"
    assert res.fun == pytest.approx(4200, rel=1e-6)


def test_an_unknown_method_is_refused():
    with pytest.raises(ValueError, match="method"):
        linprog([1], method="simplex")  # ty: ignore[invalid-argument-type]
