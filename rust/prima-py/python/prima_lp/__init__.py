"""Prima from Python: restarted PDHG linear programming and branch-and-bound, in Rust.

``linprog`` takes a problem the way ``scipy.optimize.linprog`` does and returns a frozen
``Result``::

    import numpy as np
    from prima_lp import linprog

    # dispatch 120 MW from coal (30/MWh, up to 100) and gas (60/MWh, up to 50)
    res = linprog(c=[30, 60], A_eq=[[1, 1]], b_eq=[120], bounds=[(0, 100), (0, 50)])
    res.x                  # array([100., 20.])
    res.eqlin_marginals    # array([60.]): gas is the marginal unit

Pass ``integrality`` to make columns integer, and the problem goes to branch-and-bound.
"""

from prima_lp._linprog import Result, linprog

__all__ = ["Result", "linprog"]
