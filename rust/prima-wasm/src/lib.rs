//! The Rust solver compiled to WebAssembly, behind the `prima-lp` npm package.
//!
//! As thin as the Python binding: a problem in Prima's canonical form comes in as typed arrays
//! -- minimise `c . x + offset` with the first `numEqualities` rows of `A x` equal to `b` and
//! the rest at least `b`, `x` in its box, `A` in CSR -- and a plain object of `Float64Array`s
//! goes back. `js/index.js` turns a `linprog`-style call into that form.
//!
//! Input is checked by `prima_lp`'s non-panicking checks and a failure thrown as an `Error`:
//! a panic inside WebAssembly aborts the module rather than throwing anything a caller can catch.
//!
//! A solve runs to completion on the thread that called it. In a browser, call it from a Web
//! Worker; there is no interrupt, so `timeLimit` is the way to bound one.

use js_sys::{Float64Array, Object, Reflect};
use prima_lp::milp::{self, BnbParams};
use prima_lp::{LpProblem, LpSolution, PdhgMethod, PdhgParams, presolve};
use wasm_bindgen::prelude::*;

fn widen(a: &[u32]) -> Vec<usize> {
    a.iter().map(|&v| v as usize).collect()
}

#[allow(clippy::too_many_arguments)]
fn problem(
    objective: Vec<f64>,
    offset: f64,
    indptr: &[u32],
    indices: &[u32],
    data: &[f64],
    rhs: Vec<f64>,
    num_equalities: u32,
    lower: Vec<f64>,
    upper: Vec<f64>,
) -> Result<LpProblem, String> {
    LpProblem::from_csr(
        objective,
        offset,
        &widen(indptr),
        &widen(indices),
        data,
        rhs,
        num_equalities as usize,
        lower,
        upper,
    )
}

fn lp_params(
    eps_abs: f64,
    eps_rel: f64,
    max_iterations: u32,
    time_limit: Option<f64>,
    halpern: Option<bool>,
) -> Result<PdhgParams, String> {
    let method = if halpern == Some(true) {
        PdhgMethod::Halpern
    } else {
        PdhgMethod::Average
    };
    let time_limit_millis = match time_limit {
        None => None,
        Some(t) if t >= 0.0 && t.is_finite() => Some((t * 1000.0).ceil() as u64),
        Some(t) => return Err(format!("timeLimit must be non-negative, got {t}")),
    };
    let params = PdhgParams {
        eps_abs,
        eps_rel,
        max_iterations: max_iterations as usize,
        time_limit_millis,
        method,
        ..PdhgParams::default()
    };
    params.check()?;
    Ok(params)
}

/// A plain object from `(key, value)` pairs.
fn object(fields: &[(&str, JsValue)]) -> Object {
    let o = Object::new();
    for (k, v) in fields {
        // `Reflect::set` on a fresh ordinary object cannot fail.
        let _ = Reflect::set(&o, &JsValue::from_str(k), v);
    }
    o
}

fn floats(v: &[f64]) -> JsValue {
    Float64Array::from(v).into()
}

fn lp_result(s: &LpSolution) -> Object {
    object(&[
        ("status", s.status.name().into()),
        ("x", floats(&s.primal)),
        ("dual", floats(&s.dual)),
        ("reducedCosts", floats(&s.reduced_costs)),
        ("objective", s.objective_value.into()),
        ("dualObjective", s.dual_objective_value.into()),
        ("iterations", (s.iterations as f64).into()),
        ("restarts", (s.restarts as f64).into()),
        ("solveTime", (s.solve_time_millis as f64 / 1000.0).into()),
    ])
}

/// Solve an LP in canonical form. Throws on invalid input.
#[wasm_bindgen(js_name = solveLp)]
#[allow(clippy::too_many_arguments)]
pub fn solve_lp(
    objective: Vec<f64>,
    offset: f64,
    indptr: Vec<u32>,
    indices: Vec<u32>,
    data: Vec<f64>,
    rhs: Vec<f64>,
    num_equalities: u32,
    lower: Vec<f64>,
    upper: Vec<f64>,
    eps_abs: f64,
    eps_rel: f64,
    max_iterations: u32,
    time_limit: Option<f64>,
    presolve: bool,
    halpern: Option<bool>,
) -> Result<Object, JsError> {
    let p = problem(
        objective,
        offset,
        &indptr,
        &indices,
        &data,
        rhs,
        num_equalities,
        lower,
        upper,
    )
    .map_err(|e| JsError::new(&e))?;
    let params = lp_params(eps_abs, eps_rel, max_iterations, time_limit, halpern)
        .map_err(|e| JsError::new(&e))?;
    if !presolve {
        return Ok(lp_result(&prima_lp::solve(&p, &params)));
    }
    let r = presolve::presolve(&p);
    Ok(match r.proven_status() {
        // Settled by presolve alone: a status and nothing else.
        Some(status) => object(&[("status", status.name().into())]),
        // Falls back to the original problem when the reduced solve hits its iteration limit (#27).
        None => lp_result(&r.solve(&params, &|| false)),
    })
}

/// Branch-and-bound over the PDHG relaxation, the given columns integer. Throws on invalid input.
#[wasm_bindgen(js_name = solveMilp)]
#[allow(clippy::too_many_arguments)]
pub fn solve_milp(
    objective: Vec<f64>,
    offset: f64,
    indptr: Vec<u32>,
    indices: Vec<u32>,
    data: Vec<f64>,
    rhs: Vec<f64>,
    num_equalities: u32,
    lower: Vec<f64>,
    upper: Vec<f64>,
    integers: Vec<u32>,
    eps_abs: f64,
    eps_rel: f64,
    max_iterations: u32,
    time_limit: Option<f64>,
    max_nodes: u32,
    gap_abs: f64,
    gap_rel: f64,
    halpern: Option<bool>,
) -> Result<Object, JsError> {
    let p = problem(
        objective,
        offset,
        &indptr,
        &indices,
        &data,
        rhs,
        num_equalities,
        lower,
        upper,
    )
    .map_err(|e| JsError::new(&e))?;
    let n = p.num_variables();
    let integers = widen(&integers);
    if let Some(j) = integers.iter().find(|&&j| j >= n) {
        return Err(JsError::new(&format!(
            "integer column {j} is outside [0, {n})"
        )));
    }
    let with_limit = lp_params(eps_abs, eps_rel, max_iterations, time_limit, halpern)
        .map_err(|e| JsError::new(&e))?;
    let params = BnbParams {
        time_limit_millis: with_limit.time_limit_millis,
        lp: PdhgParams {
            time_limit_millis: None,
            ..with_limit
        },
        max_nodes: max_nodes as usize,
        gap_abs,
        gap_rel,
        ..BnbParams::default()
    };
    let s = milp::solve(&p, &integers, &params);
    Ok(object(&[
        ("status", s.status.name().into()),
        ("x", floats(&s.primal)),
        ("objective", s.objective_value.into()),
        ("bestBound", s.best_bound.into()),
        ("nodes", (s.nodes_explored as f64).into()),
        ("unprovenNodes", (s.unproven_nodes as f64).into()),
        ("solveTime", (s.solve_time_millis as f64 / 1000.0).into()),
    ]))
}
