"""The Rust extension. Prima's canonical form in, plain dicts of NumPy arrays out; see `linprog`
for the friendly side."""

from typing import Any

import numpy as np
import numpy.typing as npt

_F = npt.NDArray[np.float64]
_I = npt.NDArray[np.int64]

def solve_lp(
    objective: _F,
    offset: float,
    indptr: _I,
    indices: _I,
    data: _F,
    rhs: _F,
    num_equalities: int,
    lower: _F,
    upper: _F,
    *,
    eps_abs: float,
    eps_rel: float,
    max_iterations: int,
    time_limit: float | None,
    presolve: bool,
    halpern: bool = False,
) -> dict[str, Any]: ...
def solve_milp(
    objective: _F,
    offset: float,
    indptr: _I,
    indices: _I,
    data: _F,
    rhs: _F,
    num_equalities: int,
    lower: _F,
    upper: _F,
    integers: list[int],
    *,
    eps_abs: float,
    eps_rel: float,
    max_iterations: int,
    time_limit: float | None,
    max_nodes: int,
    gap_abs: float,
    gap_rel: float,
    halpern: bool = False,
) -> dict[str, Any]: ...
