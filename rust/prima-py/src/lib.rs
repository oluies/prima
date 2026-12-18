//! `prima_lp._core`: the Rust solver behind the `prima_lp` Python package.
//!
//! Deliberately thin. It takes a problem already in Prima's canonical form -- minimise
//! `c . x + offset` with the first `num_equalities` rows of `A x` equal to `b` and the rest at
//! least `b`, `x` in its box, `A` in CSR -- checks it, solves it with the interpreter released,
//! and hands back arrays. Turning a `linprog`-style call into that form, and the result into
//! something friendly, is the Python side's job (`python/prima_lp/`), where it is easier to read
//! and to change.
//!
//! Every check that `prima_core` would make with a panic is made here first and raised as a
//! `ValueError`, so a bad input never reaches Python as a `PanicException`.

use std::sync::Mutex;

use numpy::{PyArray1, PyReadonlyArray1};
use prima_core::milp::{self, BnbParams, MilpSolution};
use prima_core::{LpProblem, LpSolution, PdhgParams, SparseMatrix, WarmStart, presolve};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Build and check the canonical problem.
#[allow(clippy::too_many_arguments)]
fn problem(
    objective: PyReadonlyArray1<f64>,
    offset: f64,
    indptr: PyReadonlyArray1<i64>,
    indices: PyReadonlyArray1<i64>,
    data: PyReadonlyArray1<f64>,
    rhs: PyReadonlyArray1<f64>,
    num_equalities: usize,
    lower: PyReadonlyArray1<f64>,
    upper: PyReadonlyArray1<f64>,
) -> PyResult<LpProblem> {
    let objective = objective.as_slice()?.to_vec();
    let rhs = rhs.as_slice()?.to_vec();
    let lower = lower.as_slice()?.to_vec();
    let upper = upper.as_slice()?.to_vec();
    let (indptr, indices, data) = (indptr.as_slice()?, indices.as_slice()?, data.as_slice()?);
    let (n, m) = (objective.len(), rhs.len());
    let bad = |msg: String| Err(PyValueError::new_err(msg));

    if lower.len() != n || upper.len() != n {
        return bad(format!(
            "bounds have {} and {} entries for {n} variables",
            lower.len(),
            upper.len()
        ));
    }
    if num_equalities > m {
        return bad(format!("{num_equalities} equalities among {m} rows"));
    }
    if !offset.is_finite() || objective.iter().any(|v| !v.is_finite()) {
        return bad("the objective is not finite".into());
    }
    if rhs.iter().any(|v| !v.is_finite()) {
        return bad("the right-hand side is not finite".into());
    }
    for (j, (&l, &u)) in lower.iter().zip(&upper).enumerate() {
        if l.is_nan() || u.is_nan() || l > u || l == f64::INFINITY || u == f64::NEG_INFINITY {
            return bad(format!(
                "variable {j} has an empty or invalid box [{l}, {u}]"
            ));
        }
    }
    if indptr.len() != m + 1 || indptr[0] != 0 || indices.len() != data.len() {
        return bad(
            "the matrix is not a valid CSR matrix with one pointer per row and one more".into(),
        );
    }
    let mut triplets = Vec::with_capacity(data.len());
    for r in 0..m {
        let (start, end) = (indptr[r], indptr[r + 1]);
        if start > end || end as usize > data.len() {
            return bad(format!(
                "row {r}'s pointers [{start}, {end}) are out of order or range"
            ));
        }
        for k in start as usize..end as usize {
            let (c, v) = (indices[k], data[k]);
            if c < 0 || c as usize >= n {
                return bad(format!("row {r} has column {c}, outside [0, {n})"));
            }
            if !v.is_finite() {
                return bad(format!("the entry at ({r}, {c}) is not finite"));
            }
            triplets.push((r, c as usize, v));
        }
    }
    Ok(LpProblem {
        objective,
        objective_offset: offset,
        constraint_matrix: SparseMatrix::from_triplets(m, n, triplets),
        rhs,
        num_equalities,
        lower,
        upper,
    })
}

fn lp_params(
    eps_abs: f64,
    eps_rel: f64,
    max_iterations: usize,
    time_limit: Option<f64>,
) -> PyResult<PdhgParams> {
    if !(eps_abs > 0.0 && eps_rel >= 0.0) {
        return Err(PyValueError::new_err("tolerances must be positive"));
    }
    if max_iterations == 0 {
        return Err(PyValueError::new_err("max_iterations must be positive"));
    }
    let time_limit_millis = match time_limit {
        None => None,
        Some(t) if t >= 0.0 && t.is_finite() => Some((t * 1000.0).ceil() as u64),
        Some(t) => {
            return Err(PyValueError::new_err(format!(
                "time_limit must be non-negative, got {t}"
            )));
        }
    };
    Ok(PdhgParams {
        eps_abs,
        eps_rel,
        max_iterations,
        time_limit_millis,
        ..PdhgParams::default()
    })
}

fn lp_result<'py>(py: Python<'py>, s: LpSolution) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("status", s.status.name())?;
    d.set_item("x", PyArray1::from_vec(py, s.primal))?;
    d.set_item("dual", PyArray1::from_vec(py, s.dual))?;
    d.set_item("reduced_costs", PyArray1::from_vec(py, s.reduced_costs))?;
    d.set_item("objective", s.objective_value)?;
    d.set_item("dual_objective", s.dual_objective_value)?;
    d.set_item("iterations", s.iterations)?;
    d.set_item("restarts", s.restarts)?;
    d.set_item("solve_time", s.solve_time_millis as f64 / 1000.0)?;
    d.set_item("primal_residual", s.kkt.primal_residual_norm)?;
    d.set_item("dual_residual", s.kkt.dual_residual_norm)?;
    Ok(d)
}

/// Solve an LP in canonical form. Ctrl-C stops the solve at its next checkpoint and raises
/// `KeyboardInterrupt`; the interpreter is released while it runs.
#[pyfunction]
#[pyo3(signature = (objective, offset, indptr, indices, data, rhs, num_equalities, lower, upper,
                    *, eps_abs, eps_rel, max_iterations, time_limit, presolve))]
#[allow(clippy::too_many_arguments)]
fn solve_lp<'py>(
    py: Python<'py>,
    objective: PyReadonlyArray1<f64>,
    offset: f64,
    indptr: PyReadonlyArray1<i64>,
    indices: PyReadonlyArray1<i64>,
    data: PyReadonlyArray1<f64>,
    rhs: PyReadonlyArray1<f64>,
    num_equalities: usize,
    lower: PyReadonlyArray1<f64>,
    upper: PyReadonlyArray1<f64>,
    eps_abs: f64,
    eps_rel: f64,
    max_iterations: usize,
    time_limit: Option<f64>,
    presolve: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let p = problem(
        objective,
        offset,
        indptr,
        indices,
        data,
        rhs,
        num_equalities,
        lower,
        upper,
    )?;
    let params = lp_params(eps_abs, eps_rel, max_iterations, time_limit)?;
    // A signal handler that raised is kept and re-raised once the solve has stopped.
    let interrupt: Mutex<Option<PyErr>> = Mutex::new(None);
    let outcome = py.detach(|| {
        let cancelled = || {
            Python::attach(|py| match py.check_signals() {
                Ok(()) => false,
                Err(e) => {
                    *interrupt.lock().expect("not poisoned") = Some(e);
                    true
                }
            })
        };
        if presolve {
            let r = presolve::presolve(&p);
            match r.proven_status() {
                Some(status) => Err(status),
                None => Ok(r.restore(&prima_core::pdhg::solve_with(
                    r.reduced(),
                    &params,
                    None::<&WarmStart>,
                    &cancelled,
                ))),
            }
        } else {
            Ok(prima_core::pdhg::solve_with(&p, &params, None, &cancelled))
        }
    });
    if let Some(e) = interrupt.into_inner().expect("not poisoned") {
        return Err(e);
    }
    match outcome {
        Ok(s) => lp_result(py, s),
        Err(status) => {
            // Settled by presolve alone: a status and nothing else.
            let d = PyDict::new(py);
            d.set_item("status", status.name())?;
            Ok(d)
        }
    }
}

fn milp_result<'py>(py: Python<'py>, s: MilpSolution) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("status", s.status.name())?;
    d.set_item("x", PyArray1::from_vec(py, s.primal))?;
    d.set_item("objective", s.objective_value)?;
    d.set_item("best_bound", s.best_bound)?;
    d.set_item("nodes", s.nodes_explored)?;
    d.set_item("unproven_nodes", s.unproven_nodes)?;
    d.set_item("solve_time", s.solve_time_millis as f64 / 1000.0)?;
    Ok(d)
}

/// Branch-and-bound over the PDHG relaxation, with the given columns integer.
#[pyfunction]
#[pyo3(signature = (objective, offset, indptr, indices, data, rhs, num_equalities, lower, upper,
                    integers, *, eps_abs, eps_rel, max_iterations, time_limit, max_nodes,
                    gap_abs, gap_rel))]
#[allow(clippy::too_many_arguments)]
fn solve_milp<'py>(
    py: Python<'py>,
    objective: PyReadonlyArray1<f64>,
    offset: f64,
    indptr: PyReadonlyArray1<i64>,
    indices: PyReadonlyArray1<i64>,
    data: PyReadonlyArray1<f64>,
    rhs: PyReadonlyArray1<f64>,
    num_equalities: usize,
    lower: PyReadonlyArray1<f64>,
    upper: PyReadonlyArray1<f64>,
    integers: Vec<usize>,
    eps_abs: f64,
    eps_rel: f64,
    max_iterations: usize,
    time_limit: Option<f64>,
    max_nodes: usize,
    gap_abs: f64,
    gap_rel: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let p = problem(
        objective,
        offset,
        indptr,
        indices,
        data,
        rhs,
        num_equalities,
        lower,
        upper,
    )?;
    let n = p.num_variables();
    if let Some(j) = integers.iter().find(|&&j| j >= n) {
        return Err(PyValueError::new_err(format!(
            "integer column {j} is outside [0, {n})"
        )));
    }
    let lp = lp_params(eps_abs, eps_rel, max_iterations, None)?;
    let params = BnbParams {
        time_limit_millis: lp_params(eps_abs, eps_rel, max_iterations, time_limit)?
            .time_limit_millis,
        lp,
        max_nodes,
        gap_abs,
        gap_rel,
        ..BnbParams::default()
    };
    let s = py.detach(|| milp::solve(&p, &integers, &params));
    milp_result(py, s)
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(solve_lp, m)?)?;
    m.add_function(wrap_pyfunction!(solve_milp, m)?)?;
    Ok(())
}
