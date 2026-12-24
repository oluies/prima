//! Regressions from review, each the Rust half of a Scala test of the same name (CodeRabbit's
//! review of the C++ port, which mirrors this code, found them; Scala and Rust shared them).

use std::cell::Cell;
use std::fs;
use std::path::Path;

use prima_lp::certificates::dual_infeasibility;
use prima_lp::pdhg::{self, WarmStart};
use prima_lp::{LpBuilder, LpProblem, PdhgParams, SolveStatus, SparseMatrix, presolve};
use serde_json::Value;

fn params() -> PdhgParams {
    PdhgParams {
        eps_abs: 1e-9,
        eps_rel: 1e-9,
        max_iterations: 100_000,
        ..Default::default()
    }
}

/// A fixture's problem, through `from_csr`'s own checks. `null` bounds are infinite.
fn fixture(name: &str) -> LpProblem {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../fixtures/lp/{name}.json"));
    let d: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
    let floats = |k: &str, null: f64| -> Vec<f64> {
        d[k].as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap_or(null))
            .collect()
    };
    let ints = |k: &str| -> Vec<usize> {
        d[k].as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap() as usize)
            .collect()
    };
    LpProblem::from_csr(
        floats("objective", f64::NAN),
        d["objective_offset"].as_f64().unwrap(),
        &ints("row_ptr"),
        &ints("col_indices"),
        &floats("values", f64::NAN),
        floats("rhs", f64::NAN),
        d["num_equalities"].as_u64().unwrap() as usize,
        floats("lower", f64::NEG_INFINITY),
        floats("upper", f64::INFINITY),
    )
    .unwrap()
}

#[test]
#[should_panic(expected = "sum to a value that is not finite")]
fn duplicate_entries_whose_sum_overflows_are_rejected() {
    SparseMatrix::from_triplets(1, 1, vec![(0, 0, 1e308), (0, 0, 1e308)]);
}

#[test]
fn a_finite_sum_of_duplicates_is_still_merged() {
    let m = SparseMatrix::from_triplets(1, 1, vec![(0, 0, 1e308), (0, 0, -1e307)]);
    assert_eq!(m.values, vec![1e308 - 1e307]);
}

#[test]
fn csr_whose_last_pointer_stops_short_of_the_entries_is_rejected() {
    // One row whose pointers end at 0 while one entry is supplied: that entry would be dropped.
    let r = LpProblem::from_csr(
        vec![1.0],
        0.0,
        &[0, 0],
        &[0],
        &[2.0],
        vec![1.0],
        0,
        vec![0.0],
        vec![f64::INFINITY],
    );
    assert!(r.is_err(), "{r:?}");
}

#[test]
fn warm_start_hints_must_be_finite_and_positive_when_given() {
    let p = fixture("product-mix");
    for bad in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        for (step, weight) in [(Some(bad), None), (None, Some(bad))] {
            let ws = WarmStart {
                primal: vec![0.0; p.num_variables()],
                dual: vec![0.0; p.num_constraints()],
                step_size: step,
                primal_weight: weight,
            };
            let r =
                std::panic::catch_unwind(|| pdhg::solve_with(&p, &params(), Some(&ws), &|| false));
            assert!(
                r.is_err(),
                "hint step={step:?} weight={weight:?} was accepted"
            );
        }
    }
    // Absent hints still mean the defaults.
    let ws = WarmStart {
        primal: vec![0.0; p.num_variables()],
        dual: vec![0.0; p.num_constraints()],
        step_size: None,
        primal_weight: None,
    };
    assert_eq!(
        pdhg::solve_with(&p, &params(), Some(&ws), &|| false).status,
        SolveStatus::Optimal
    );
}

#[test]
fn a_restored_dual_infeasible_carries_a_recession_direction() {
    // min -x over x, u, v >= 0 with u + v = 1: x is in no row and runs away upwards.
    let mut b = LpBuilder::new(3);
    b.objective_coefficient(0, -1.0);
    for j in 0..3 {
        b.bounds(j, 0.0, f64::INFINITY);
    }
    b.equality(vec![(1, 1.0), (2, 1.0)], 1.0);
    let problem = b.build().0;
    let pre = presolve(&problem);
    assert!(pre.unbounded_if_feasible);
    let s = pre.restore(&prima_lp::solve(pre.reduced(), &params()));
    assert_eq!(s.status, SolveStatus::DualInfeasible);
    assert_eq!(s.primal, vec![1.0, 0.0, 0.0]);
    let shortfall = dual_infeasibility(&problem, &s.primal, None);
    assert!(
        shortfall.is_some_and(|v| v <= params().infeasibility_tolerance),
        "{shortfall:?}"
    );
}

#[test]
fn a_fallback_that_is_cancelled_reports_interrupted_with_the_presolved_point() {
    // At 640 iterations neither store-bank solve finishes. Cancellation is polled at every
    // evaluation, 10 of them in the first solve; the 11th, the fallback's first, cancels.
    let problem = fixture("presolve-slows-infeasibility");
    let tight = PdhgParams {
        max_iterations: 640,
        ..Default::default()
    };
    let polls = Cell::new(0);
    let pre = presolve(&problem);
    let solved = pre.solve(&tight, &|| {
        polls.set(polls.get() + 1);
        polls.get() > 10
    });
    assert_eq!(solved.status, SolveStatus::Interrupted);
    let restored = pre.restore(&prima_lp::solve(pre.reduced(), &tight));
    assert_eq!(solved.primal, restored.primal);
}

#[test]
fn a_bound_set_name_that_equals_a_columns_names_the_set_not_the_column() {
    for set in ["X", "Y", "BND"] {
        let text = format!(
            "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    Y    R1   1.0\n\
             BOUNDS\n UP {set}  Y  5.0\n FR {set}  X\nENDATA\n"
        );
        let p = prima_lp::mps::from_str(&text, "t").unwrap().problem;
        assert_eq!(p.upper[1], 5.0, "set {set}: Y's upper bound");
        assert_eq!(p.lower[0], f64::NEG_INFINITY, "set {set}: X freed");
        assert_eq!(
            p.upper[0],
            f64::INFINITY,
            "set {set}: X's upper bound untouched"
        );
    }
}

#[test]
fn a_valueless_bounds_ignored_value_names_no_column_even_when_a_column_has_that_name() {
    // Columns "0" and "7": ` MI BND 7 0` frees 7; its ignored value happens to be "0".
    let text = |bound: &str| {
        format!(
            "ROWS\n N  C\n G  R1\nCOLUMNS\n    0    R1   1.0\n    7    R1   1.0\nBOUNDS\n{bound}\nENDATA\n"
        )
    };
    let mi = prima_lp::mps::from_str(&text(" MI BND  7  0"), "t")
        .unwrap()
        .problem;
    assert_eq!(mi.lower[1], f64::NEG_INFINITY, "7 freed below");
    assert_eq!(mi.lower[0], 0.0, "0 left at its default");
    let no_set = prima_lp::mps::from_str(&text(" MI 7  0"), "t")
        .unwrap()
        .problem;
    assert_eq!(
        no_set.lower[1],
        f64::NEG_INFINITY,
        "no set name: 7 freed below"
    );
    // Columns "1" and "17": ` BV BND 17 1` makes 17 binary, not 1.
    let bv = prima_lp::mps::from_str(
        "ROWS\n N  C\n G  R1\nCOLUMNS\n    1    R1   1.0\n    17   R1   1.0\nBOUNDS\n BV BND  17  1\nENDATA\n",
        "t",
    )
    .unwrap();
    assert_eq!(bv.problem.upper[1], 1.0, "17 (index 1) is binary");
    assert_eq!(bv.problem.upper[0], f64::INFINITY);
}

#[test]
fn a_bound_that_takes_a_value_names_its_column_in_the_field_before_the_value() {
    // ` UP X Z 5.0` with columns X and Y: Z is the column field and names nothing.
    let r = prima_lp::mps::from_str(
        "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    Y    R1   1.0\nBOUNDS\n UP X  Z  5.0\nENDATA\n",
        "t",
    );
    assert!(r.is_err(), "{:?}", r.map(|i| i.problem.upper));
}

#[test]
fn what_counts_as_an_ignored_value_is_plain_decimal_the_same_in_every_reader() {
    // As the Scala test of the same name: `FR X INF` with columns X and INF frees INF.
    for name in ["INF", "1D", "nan", "0x1p3"] {
        let text = format!(
            "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    {name}    R1   1.0\nBOUNDS\n FR X  {name}\nENDATA\n"
        );
        let p = prima_lp::mps::from_str(&text, "t").unwrap().problem;
        assert_eq!(p.lower[1], f64::NEG_INFINITY, "{name} is the column freed");
        assert_eq!(p.lower[0], 0.0, "X is the set name, with {name}");
    }
    let q = prima_lp::mps::from_str(
        "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    7    R1   1.0\nBOUNDS\n FR X  -1.5e3\n FR BND  7\nENDATA\n",
        "t",
    )
    .unwrap()
    .problem;
    assert_eq!(q.lower[0], f64::NEG_INFINITY, "FR X -1.5e3 frees X");
    assert_eq!(q.lower[1], f64::NEG_INFINITY, "FR BND 7 frees 7");
}
