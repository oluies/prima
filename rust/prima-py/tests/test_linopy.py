"""prima_lp.linopy against linopy's HiGHS: the same models, the same answers.

Skipped when linopy or HiGHS is not installed (`pip install prima-lp[pypsa] highspy`).
"""

import logging
import warnings

import numpy as np
import pytest

linopy = pytest.importorskip("linopy")
pytest.importorskip("highspy")

from prima_lp.linopy import optimize, solve  # noqa: E402

logging.getLogger("linopy").setLevel(logging.ERROR)
logging.getLogger("pypsa").setLevel(logging.ERROR)


def small(sense: str):
    """A >= row, a <= row and an equality, all binding or not by design."""
    m = linopy.Model()
    x = m.add_variables(lower=0, upper=10, name="x")
    y = m.add_variables(lower=0, upper=10, name="y")
    m.add_constraints(x >= 2, name="ge")
    m.add_constraints(y <= 4, name="le")
    m.add_constraints(x + y == 7, name="eq")
    m.add_objective(3 * x + y if sense == "min" else -3 * x - y, sense=sense)
    return m


def answers(m):
    return (
        m.objective.value,
        {k: v.solution.values.copy() for k, v in m.variables.items()},
        {k: c.dual.values.copy() for k, c in m.constraints.items()},
    )


def assert_same(ours, theirs, tol=1e-6):
    (o1, x1, d1), (o2, x2, d2) = ours, theirs
    assert o1 == pytest.approx(o2, rel=tol, abs=tol)
    for k in x2:
        np.testing.assert_allclose(x1[k], x2[k], atol=tol * 10, err_msg=k)
    for k in d2:
        np.testing.assert_allclose(d1[k], d2[k], atol=tol * 10, err_msg=k)


@pytest.mark.parametrize("sense", ["min", "max"])
def test_signs_of_every_dual_match_highs(sense):
    ours, theirs = small(sense), small(sense)
    assert solve(ours) == ("ok", "optimal")
    theirs.solve(solver_name="highs")
    assert_same(answers(ours), answers(theirs))
    # The convention, spelled out: d(objective)/d(rhs) in the model's own sense.
    flip = 1.0 if sense == "min" else -1.0
    assert float(ours.constraints["eq"].dual) == pytest.approx(3.0 * flip, abs=1e-6)
    assert float(ours.constraints["le"].dual) == pytest.approx(-2.0 * flip, abs=1e-6)


def random_model(seed):
    rng = np.random.default_rng(seed)
    n, m_ = 25, 12
    a = rng.uniform(0, 1, (m_, n)) * (rng.uniform(0, 1, (m_, n)) < 0.4)
    x0 = rng.uniform(0, 1, n)
    model = linopy.Model()
    x = model.add_variables(lower=0, upper=2, coords=[range(n)], name="x")
    for i in range(m_):
        row = (x * a[i]).sum()
        model.add_constraints(row <= float(a[i] @ x0) + 0.5, name=f"cap{i}")
    model.add_constraints(x.sum() >= 3.0, name="demand")
    model.add_objective((x * rng.uniform(-1, 1, n)).sum())
    return model


@pytest.mark.parametrize("seed", range(4))
def test_random_lps_agree_with_highs(seed):
    ours, theirs = random_model(seed), random_model(seed)
    status, condition = solve(ours, tol=1e-9)
    assert (status, condition) == ("ok", "optimal")
    theirs.solve(solver_name="highs")
    assert ours.objective.value == pytest.approx(theirs.objective.value, rel=1e-7, abs=1e-7)


def test_integer_variables_go_to_branch_and_bound():
    values = np.array([41.0, 50, 49, 59, 45, 47, 12, 33, 21, 44, 51, 19, 28, 37, 40, 25])
    weights = np.array([31.0, 27, 12, 34, 22, 19, 8, 16, 11, 24, 29, 9, 14, 20, 23, 13])

    def knapsack():
        m = linopy.Model()
        x = m.add_variables(binary=True, coords=[range(16)], name="take")
        m.add_constraints((x * weights).sum() <= 120, name="weight")
        m.add_objective((x * values).sum(), sense="max")
        return m

    ours, theirs = knapsack(), knapsack()
    assert solve(ours) == ("ok", "optimal")
    theirs.solve(solver_name="highs")
    assert ours.objective.value == pytest.approx(theirs.objective.value)
    assert ours.objective.value == 271.0
    # Not the chosen items: this knapsack has more than one optimal selection, so comparing
    # them would test which tie each solver breaks. That Prima's selection is whole, fits and
    # is worth the optimum is the claim.
    take = ours.variables["take"].solution.values
    np.testing.assert_array_equal(take, np.round(take))
    assert take @ weights <= 120
    assert take @ values == 271.0


def test_an_infeasible_model_is_reported_as_one():
    m = linopy.Model()
    x = m.add_variables(lower=0, upper=1, name="x")
    m.add_constraints(x >= 5, name="impossible")
    m.add_objective(1 * x)
    status, condition = solve(m, presolve=False)
    assert (status, condition) == ("warning", "infeasible")


def three_buses():
    pypsa = pytest.importorskip("pypsa")
    n = pypsa.Network()
    n.set_snapshots(range(3))
    for bus in ["north", "middle", "south"]:
        n.add("Bus", bus, v_nom=380.0)
    n.add("Line", "north-middle", bus0="north", bus1="middle", x=0.1, r=0.01, s_nom=150)
    n.add("Line", "middle-south", bus0="middle", bus1="south", x=0.1, r=0.01, s_nom=80)
    # Only middle-south can congest. With a second corridor binding in the same snapshot the
    # nodal prices stop being unique -- a dual face, where HiGHS and Prima are both right and
    # disagree -- and the comparison below would measure tie-breaking instead.
    n.add("Line", "north-south", bus0="north", bus1="south", x=0.2, r=0.02, s_nom=1000)
    n.add("Generator", "hydro", bus="north", p_nom=300, marginal_cost=5.0)
    n.add("Generator", "gas", bus="south", p_nom=200, marginal_cost=60.0)
    n.add("Generator", "coal", bus="middle", p_nom=100, marginal_cost=30.0)
    n.add("Load", "city", bus="south", p_set=[150.0, 220.0, 180.0])
    n.add("Load", "town", bus="middle", p_set=[60.0, 40.0, 90.0])
    return n


def test_pypsa_optimises_with_prima_as_it_does_with_highs():
    ours, theirs = three_buses(), three_buses()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert optimize(ours, solver_options={"tol": 1e-9}) == ("ok", "optimal")
        theirs.optimize(solver_name="highs")
    assert ours.objective == pytest.approx(theirs.objective, rel=1e-7)
    np.testing.assert_allclose(ours.generators_t.p.values, theirs.generators_t.p.values, atol=1e-4)
    np.testing.assert_allclose(
        ours.buses_t.marginal_price.values, theirs.buses_t.marginal_price.values, atol=1e-4
    )
    # The congested corridor prices the south above the north, which is the point of a
    # network model: the test would pass vacuously on a copper plate.
    south, north = ours.buses_t.marginal_price[["south", "north"]].iloc[1]
    assert south > north + 1.0


def test_halpern_is_passed_on_from_pypsa():
    ours, theirs = three_buses(), three_buses()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        options = {"tol": 1e-9, "method": "halpern"}
        assert optimize(ours, solver_options=options) == ("ok", "optimal")
        theirs.optimize(solver_name="highs")
    assert ours.objective == pytest.approx(theirs.objective, rel=1e-7)


def test_a_method_that_is_not_primas_is_refused():
    with pytest.raises(ValueError, match="method"):
        solve(small("min"), method="highs")  # ty: ignore[invalid-argument-type]


def test_a_solve_stopped_by_a_limit_reports_its_point_and_its_objective():
    # As linopy reports HiGHS stopped by a limit: status "ok", condition not "optimal", a point
    # and the objective at that point -- not NaN, which would read as "no answer at all".
    m = random_model(7)
    status, condition = solve(m, tol=1e-14, max_iterations=64, presolve=False)
    assert (status, condition) == ("ok", "iteration_limit")
    x = m.variables["x"].solution.values
    assert np.isfinite(x).all()
    assert np.isfinite(m.objective.value)
