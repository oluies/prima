//! `prima_lp._core`: the Rust solver behind the `prima_lp` Python package.
//!
//! Deliberately thin. It takes a problem already in Prima's canonical form -- minimise
//! `c . x + offset` with the first `num_equalities` rows of `A x` equal to `b` and the rest at
//! least `b`, `x` in its box, `A` in CSR -- checks it, solves it with the interpreter released,
//! and hands back arrays. Turning a `linprog`-style call into that form, and the result into
//! something friendly, is the Python side's job (`python/prima_lp/`), where it is easier to read
//! and to change.
//!
//! The problem and parameters go through `prima_lp`'s non-panicking checks
//! (`LpProblem::from_csr`, `PdhgParams::check`), and a failure is raised as a `ValueError`, so
//! bad input never reaches Python as a `PanicException`.

use std::sync::Mutex;

use numpy::{PyArray1, PyReadonlyArray1};
use prima_lp::milp::{self, BnbParams, MilpSolution};
use prima_lp::{LpProblem, LpSolution, PdhgMethod, PdhgParams, presolve};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Indices from NumPy's signed integers, refusing a negative one.
fn indices(a: &[i64], what: &str) -> PyResult<Vec<usize>> {
    a.iter()
        .map(|&v| usize::try_from(v).map_err(|_| PyValueError::new_err(format!("{what} has {v}"))))
        .collect()
}

/// Build and check the canonical problem; `LpProblem::from_csr` makes the checks.
#[allow(clippy::too_many_arguments)]
fn problem(
    objective: PyReadonlyArray1<f64>,
    offset: f64,
    indptr: PyReadonlyArray1<i64>,
    col_indices: PyReadonlyArray1<i64>,
    data: PyReadonlyArray1<f64>,
    rhs: PyReadonlyArray1<f64>,
    num_equalities: usize,
    lower: PyReadonlyArray1<f64>,
    upper: PyReadonlyArray1<f64>,
) -> PyResult<LpProblem> {
    LpProblem::from_csr(
        objective.as_slice()?.to_vec(),
        offset,
        &indices(indptr.as_slice()?, "the row pointer array")?,
        &indices(col_indices.as_slice()?, "the column index array")?,
        data.as_slice()?,
        rhs.as_slice()?.to_vec(),
        num_equalities,
        lower.as_slice()?.to_vec(),
        upper.as_slice()?.to_vec(),
    )
    .map_err(PyValueError::new_err)
}

fn lp_params(
    eps_abs: f64,
    eps_rel: f64,
    max_iterations: usize,
    time_limit: Option<f64>,
    halpern: bool,
) -> PyResult<PdhgParams> {
    let method = if halpern {
        PdhgMethod::Halpern
    } else {
        PdhgMethod::Average
    };
    let time_limit_millis = match time_limit {
        None => None,
        Some(t) if t >= 0.0 && t.is_finite() => Some((t * 1000.0).ceil() as u64),
        Some(t) => {
            return Err(PyValueError::new_err(format!(
                "time_limit must be non-negative, got {t}"
            )));
        }
    };
    let params = PdhgParams {
        eps_abs,
        eps_rel,
        max_iterations,
        time_limit_millis,
        method,
        ..PdhgParams::default()
    };
    params.check().map_err(PyValueError::new_err)?;
    Ok(params)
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
                    *, eps_abs, eps_rel, max_iterations, time_limit, presolve,
                    halpern = false))]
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
    halpern: bool,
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
    let params = lp_params(eps_abs, eps_rel, max_iterations, time_limit, halpern)?;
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
                // Falls back to the original problem when the reduced solve hits its
                // iteration limit (#27).
                None => Ok(r.solve(&params, &cancelled)),
            }
        } else {
            Ok(prima_lp::pdhg::solve_with(&p, &params, None, &cancelled))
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
                    gap_abs, gap_rel, halpern = false))]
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
    halpern: bool,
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
    let lp = lp_params(eps_abs, eps_rel, max_iterations, None, halpern)?;
    let params = BnbParams {
        time_limit_millis: lp_params(eps_abs, eps_rel, max_iterations, time_limit, halpern)?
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
