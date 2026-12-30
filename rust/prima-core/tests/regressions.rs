//! Regressions from review, each the Rust half of a Scala test of the same name (CodeRabbit's
//! review of the C++ port, which mirrors this code, found them; Scala and Rust shared them).

use std::cell::Cell;
use std::fs;
use std::path::Path;

use prima_lp::certificates::{dual_infeasibility, primal_infeasibility};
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

// The known bugs of the next review round, each again the Rust half of a Scala and a C++ test.

#[test]
fn presolve_does_not_fold_a_shift_or_a_bound_that_is_not_finite() {
    // 10 z1 - 10 z2 + x >= 0 and x + y >= 1, z1 and z2 fixed at 1e308: each product overflows,
    // with opposite signs, so the row's shift would be NaN.
    let inf = f64::INFINITY;
    let p = LpProblem::from_csr(
        vec![0.0, 0.0, 1.0, 1.0],
        0.0,
        &[0, 3, 5],
        &[0, 1, 2, 2, 3],
        &[10.0, -10.0, 1.0, 1.0, 1.0],
        vec![0.0, 1.0],
        0,
        vec![1e308, 1e308, 0.0, 0.0],
        vec![1e308, 1e308, inf, inf],
    )
    .unwrap();
    let pre = presolve(&p);
    assert_eq!(pre.proven_status(), None);
    // Neither column can be folded into the row, so both stay and nothing else follows.
    assert_eq!(pre.stats.total(), 0);
    assert_eq!(pre.reduced(), &p);

    // 1e-300 x >= 1e10 with x >= 0: the bound it implies, 1e310, is not a double. The row stays.
    let q = LpProblem::from_csr(
        vec![1.0, 1.0],
        0.0,
        &[0, 1, 3],
        &[0, 0, 1],
        &[1e-300, 1.0, 1.0],
        vec![1e10, 1.0],
        0,
        vec![0.0, 0.0],
        vec![inf, inf],
    )
    .unwrap();
    let pre = presolve(&q);
    assert_eq!(pre.proven_status(), None);
    assert_eq!(pre.stats.singleton_rows, 0);
    assert_eq!(pre.reduced(), &q);
}

fn mps(columns: &str, rhs: &str, bounds: &str) -> String {
    format!("ROWS\n N  C\n G  R1\nCOLUMNS\n{columns}RHS\n{rhs}BOUNDS\n{bounds}ENDATA\n")
}

#[test]
fn an_mps_entry_listed_twice_whose_sum_overflows_is_an_error() {
    let text = mps("    X    R1   1e308\n    X    R1   1e308\n", "", "");
    let e = prima_lp::mps::from_str(&text, "t").unwrap_err();
    assert!(e.0.contains("not finite"), "{e}");
    // A sum that stays finite is still merged.
    let text = mps("    X    R1   1.0\n    X    R1   2.0\n", "", "");
    let ok = prima_lp::mps::from_str(&text, "t").unwrap();
    assert_eq!(ok.problem.constraint_matrix.values, vec![3.0]);
}

#[test]
fn an_mps_number_past_the_double_range_reads_as_infinity_or_zero() {
    // An infinite bound is a bound left open; a coefficient too small to hold is zero.
    let text = mps(
        "    X    R1   1.0\n    Y    R1   1e-400\n    Y    C    1.0\n",
        "    RHS  R1   1.0\n",
        " UP BND  X  1e400\n LO BND  Y  -1e400\n",
    );
    let p = prima_lp::mps::from_str(&text, "t").unwrap().problem;
    assert_eq!(p.upper, vec![f64::INFINITY, f64::INFINITY]);
    assert_eq!(p.lower, vec![0.0, f64::NEG_INFINITY]);
    assert_eq!(p.constraint_matrix.col_indices, vec![0]);
    assert_eq!(p.constraint_matrix.values, vec![1.0]);
}

#[test]
fn which_tokens_are_numbers_is_the_same_in_the_three_readers() {
    // As the Scala and C++ tests of the same name, with the same tokens.
    let read =
        |bounds: String| prima_lp::mps::from_str(&mps("    X    R1   1.0\n", "", &bounds), "t");
    for token in ["inf", "Inf", "INF", "infinity", "Infinity", "INFINITY"] {
        for up in [token.to_string(), format!("+{token}")] {
            let p = read(format!(" UP BND  X  5\n UP BND  X  {up}\n")).expect(&up);
            assert_eq!(p.problem.upper[0], f64::INFINITY, "{up}");
        }
        let p = read(format!(" LO BND  X  -{token}\n")).expect(token);
        assert_eq!(p.problem.lower[0], f64::NEG_INFINITY, "-{token}");
    }
    let decimals = [
        ("7", 7.0),
        ("+7.", 7.0),
        (".5", 0.5),
        ("1E+2", 100.0),
        ("-0.25e1", -2.5),
    ];
    for (token, value) in decimals {
        let p = read(format!(" UP BND  X  {token}\n")).expect(token);
        assert_eq!(p.problem.upper[0], value, "{token}");
    }
    for token in ["nan", "NaN", "NAN", "+nan", "-NaN"] {
        let e = read(format!(" UP BND  X  {token}\n")).expect_err(token);
        assert!(e.0.contains("not finite"), "{token}: {e}");
    }
    let refused = [
        "1D",
        "1d",
        "2.5f",
        "2.5F",
        "0x10",
        "0x1p3",
        "infin",
        "infinite",
        "inf.",
        "+-inf",
        "--1",
        "nan(1)",
        ".",
        "+",
        "e5",
        "1e",
        "1e+",
        "1_000",
        "1,5",
        // A dotless i, which Java's equalsIgnoreCase takes for an i, and an Arabic-Indic one.
        "\u{131}nf",
        "\u{661}",
    ];
    for token in refused {
        let e = read(format!(" UP BND  X  {token}\n")).expect_err(token);
        assert!(
            e.0.contains(&format!("'{token}' is not a number")),
            "{token}: {e}"
        );
    }
}

#[test]
fn an_mps_value_that_is_not_finite_where_one_is_needed_is_an_error() {
    let x = "    X    R1   1.0\n";
    let cases = [
        (mps("    X    R1   1e400\n", "", ""), "row 'R1'"),
        (mps("    X    C    1e400\n", "", ""), "objective"),
        (mps(x, "    RHS  R1   1e400\n", ""), "right-hand side"),
        (mps(x, "    RHS  C    1e400\n", ""), "objective"),
        (mps(x, "", " FX BND  X  1e400\n"), "bound"),
        (mps(x, "", " LO BND  X  1e400\n"), "bound"),
        (mps(x, "", " UP BND  X  -1e400\n"), "bound"),
        (mps(x, "", " UP BND  X  NaN\n"), "bound"),
        (
            format!("ROWS\n N  C\n G  R1\nCOLUMNS\n{x}RANGES\n    RNG  R1   NaN\nENDATA\n"),
            "range",
        ),
    ];
    for (text, want) in cases {
        let e = prima_lp::mps::from_str(&text, "t").expect_err(want);
        assert!(
            e.0.contains(want) && e.0.contains("not finite"),
            "{e} should mention {want:?}"
        );
    }
}

#[test]
fn a_restored_dual_infeasible_from_a_reduced_dual_infeasible_solve_is_a_ray() {
    // min -x - y with x - y + z >= 0, x, y >= 0 and z fixed at 5: the reduced solve itself ends
    // DualInfeasible, and z's value has no place in the direction.
    let mut b = LpBuilder::new(3);
    b.objective_coefficient(0, -1.0);
    b.objective_coefficient(1, -1.0);
    b.bounds(0, 0.0, f64::INFINITY);
    b.bounds(1, 0.0, f64::INFINITY);
    b.bounds(2, 5.0, 5.0);
    b.greater_than(vec![(0, 1.0), (1, -1.0), (2, 1.0)], 0.0);
    let problem = b.build().0;
    let pre = presolve(&problem);
    let reduced = prima_lp::solve(pre.reduced(), &PdhgParams::default());
    assert_eq!(reduced.status, SolveStatus::DualInfeasible);
    let s = pre.restore(&reduced);
    assert_eq!(s.status, SolveStatus::DualInfeasible);
    assert_eq!(s.primal[2], 0.0);
    let shortfall = dual_infeasibility(&problem, &s.primal, None);
    assert!(
        shortfall.is_some_and(|v| v <= PdhgParams::default().infeasibility_tolerance),
        "{shortfall:?}"
    );
}

#[test]
fn a_restored_primal_infeasible_prices_a_singleton_row_as_part_of_the_ray() {
    // x free, y >= 0, x >= 1 and -x - y >= 0. Presolve folds x >= 1 into x's lower bound, and
    // the reduced proof leans on that bound; the original's has to put the weight on the row.
    let mut b = LpBuilder::new(2);
    b.objective_coefficient(0, 1.0);
    b.objective_coefficient(1, 1.0);
    b.bounds(1, 0.0, f64::INFINITY);
    b.greater_than(vec![(0, 1.0)], 1.0);
    b.greater_than(vec![(0, -1.0), (1, -1.0)], 0.0);
    let problem = b.build().0;
    let pre = presolve(&problem);
    assert_eq!(pre.stats.singleton_rows, 1);
    let reduced = prima_lp::solve(pre.reduced(), &PdhgParams::default());
    assert_eq!(reduced.status, SolveStatus::PrimalInfeasible);
    let s = pre.restore(&reduced);
    assert_eq!(s.status, SolveStatus::PrimalInfeasible);
    // The row takes exactly what its column's bound carried in the reduced proof.
    assert_eq!(s.dual, vec![reduced.dual[0], reduced.dual[0]]);
    let shortfall = primal_infeasibility(&problem, &s.dual, None);
    assert!(
        shortfall.is_some_and(|v| v <= PdhgParams::default().infeasibility_tolerance),
        "{shortfall:?}"
    );
}

/// min -x + u + v with x in [3, inf) in no row, and u + 2v >= 2 over u, v >= 0.
fn unbounded_column_with_a_lower_bound() -> LpProblem {
    let mut b = LpBuilder::new(3);
    b.objective_coefficient(0, -1.0);
    b.objective_coefficient(1, 1.0);
    b.objective_coefficient(2, 1.0);
    b.bounds(0, 3.0, f64::INFINITY);
    b.bounds(1, 0.0, f64::INFINITY);
    b.bounds(2, 0.0, f64::INFINITY);
    b.greater_than(vec![(1, 1.0), (2, 2.0)], 2.0);
    b.build().0
}

#[test]
fn a_column_removed_as_unbounded_is_restored_inside_its_bounds() {
    let problem = unbounded_column_with_a_lower_bound();
    let pre = presolve(&problem);
    assert!(pre.unbounded_if_feasible);
    let short = PdhgParams {
        max_iterations: 3,
        ..Default::default()
    };
    let s = pre.restore(&prima_lp::solve(pre.reduced(), &short));
    assert_eq!(s.status, SolveStatus::IterationLimit);
    assert_eq!(s.primal[0], 3.0);
    // The same with the infinite side below: x in (-inf, -3] with cost 1.
    let mut b = LpBuilder::new(2);
    b.objective_coefficient(0, 1.0);
    b.objective_coefficient(1, 1.0);
    b.bounds(0, f64::NEG_INFINITY, -3.0);
    b.bounds(1, 0.0, f64::INFINITY);
    b.greater_than(vec![(1, 1.0)], 1.0);
    let problem = b.build().0;
    let pre = presolve(&problem);
    // Nothing is left to iterate on, so this one ends Optimal and becomes the direction.
    let s = pre.restore(&prima_lp::solve(pre.reduced(), &short));
    assert_eq!(s.status, SolveStatus::DualInfeasible);
    assert_eq!(s.primal, vec![-1.0, 0.0]);
}

#[test]
fn a_constant_past_the_double_range_does_not_hide_what_the_rest_of_the_problem_is() {
    // x fixed at 1e200 with cost 1e200: its share of the objective is not a double. Beside it
    // u + v >= 2 at costs 1 and 2, and w in no row. The constant used to go into the reduced
    // problem as an infinity, whose solve then never ended Optimal, and the unbounded case
    // needs it to.
    let solved = |cost_of_w: f64, infeasible: bool| {
        let mut b = LpBuilder::new(4);
        b.bounds(0, 1e200, 1e200);
        for j in 1..4 {
            b.bounds(j, 0.0, f64::INFINITY);
        }
        for (j, c) in [1e200, 1.0, 2.0, cost_of_w].into_iter().enumerate() {
            b.objective_coefficient(j, c);
        }
        b.greater_than(vec![(1, 1.0), (2, 1.0)], 2.0);
        if infeasible {
            b.greater_than(vec![(1, -1.0), (2, -1.0)], -1.0);
        }
        let pre = presolve(&b.build().0);
        assert!(pre.reduced().objective_offset.is_finite());
        pre.solve(&params(), &|| false)
    };

    let unbounded = solved(-1.0, false);
    assert_eq!(unbounded.status, SolveStatus::DualInfeasible);
    assert_eq!(unbounded.primal, vec![0.0, 0.0, 0.0, 1.0]);

    assert_eq!(solved(1.0, true).status, SolveStatus::PrimalInfeasible);

    // The point is optimal but its objective is not a number to report, so neither is the
    // solve a success; the point comes back all the same.
    let feasible = solved(1.0, false);
    assert_eq!(feasible.status, SolveStatus::NumericalError);
    assert_eq!(feasible.objective_value, f64::INFINITY);
    assert_eq!(feasible.primal[0], 1e200);
    assert!((feasible.primal[1] - 2.0).abs() < 1e-6);
}

#[test]
fn a_restored_solution_carries_no_step_size_or_primal_weight() {
    // x fixed at 2 leaves u + 2v >= 2 behind; the reduced solve's step size and primal weight
    // belong to that problem's scaling, not the original's.
    let mut b = LpBuilder::new(3);
    for j in 0..3 {
        b.objective_coefficient(j, 1.0);
    }
    b.bounds(0, 2.0, 2.0);
    b.bounds(1, 0.0, f64::INFINITY);
    b.bounds(2, 0.0, f64::INFINITY);
    b.greater_than(vec![(0, 1.0), (1, 1.0), (2, 2.0)], 4.0);
    let problem = b.build().0;
    let pre = presolve(&problem);
    let reduced = prima_lp::solve(pre.reduced(), &params());
    assert!(reduced.final_step_size > 0.0 && reduced.final_primal_weight > 0.0);
    let s = pre.restore(&reduced);
    assert_eq!(s.status, SolveStatus::Optimal);
    assert!(s.final_step_size.is_nan() && s.final_primal_weight.is_nan());
    let ws = WarmStart::from_solution(&s);
    assert_eq!((ws.step_size, ws.primal_weight), (None, None));
    // `solve` returns the restored solution, so the same holds there; when it falls back to
    // the original and that solve is not conclusive either, the restored point is still what
    // comes back.
    let solved = pre.solve(&params(), &|| false);
    assert!(solved.final_step_size.is_nan() && solved.final_primal_weight.is_nan());
    let short = PdhgParams {
        max_iterations: 3,
        ..Default::default()
    };
    let limited = pre.solve(&short, &|| false);
    assert_eq!(limited.status, SolveStatus::IterationLimit);
    assert!(limited.final_step_size.is_nan() && limited.final_primal_weight.is_nan());
}

// The certificate tests with the matrix's norms supplied, as `Solve` calls them. The functions
// that compute the norms themselves are wrappers over these, so comparing the two would compare
// a call with itself; these assert what the answers have to be.

#[test]
fn supplied_norms_certify_what_is_infeasible_or_unbounded_and_nothing_else() {
    use prima_lp::certificates::{
        classify_with, dual_infeasibility_with, primal_infeasibility_with,
    };
    let tol = params().infeasibility_tolerance;
    let norms = |p: &LpProblem| {
        (
            p.constraint_matrix.column_norms(),
            p.constraint_matrix.row_norms(),
        )
    };

    let p = fixture("infeasible");
    let s = prima_lp::solve(&p, &params());
    let (cols, rows) = norms(&p);
    assert_eq!(s.status, SolveStatus::PrimalInfeasible);
    let shortfall = primal_infeasibility_with(&p, &s.dual, None, &cols);
    assert!(
        shortfall.is_some_and(|v| v <= tol),
        "infeasible: {shortfall:?}"
    );
    assert_eq!(
        classify_with(&p, &s.primal, &s.dual, tol, None, None, &cols, &rows),
        Some(SolveStatus::PrimalInfeasible)
    );

    let p = fixture("unbounded");
    let s = prima_lp::solve(&p, &params());
    let (cols, rows) = norms(&p);
    assert_eq!(s.status, SolveStatus::DualInfeasible);
    let shortfall = dual_infeasibility_with(&p, &s.primal, None, &rows);
    assert!(
        shortfall.is_some_and(|v| v <= tol),
        "unbounded: {shortfall:?}"
    );
    assert_eq!(
        classify_with(&p, &s.primal, &s.dual, tol, None, None, &cols, &rows),
        Some(SolveStatus::DualInfeasible)
    );

    let p = fixture("product-mix");
    let s = prima_lp::solve(&p, &params());
    let (cols, rows) = norms(&p);
    assert_eq!(s.status, SolveStatus::Optimal);
    assert_eq!(
        classify_with(&p, &s.primal, &s.dual, tol, None, None, &cols, &rows),
        None
    );
}

#[test]
fn the_supplied_norms_are_the_ones_the_shortfall_is_scaled_by() {
    use prima_lp::certificates::{dual_infeasibility_with, primal_infeasibility_with};
    // x in [0, inf) with the row 3x >= 1, which is feasible. y = 1 has value 1 and a reduced
    // cost of -3 against an infinite upper bound: a shortfall of 3 over the column's norm of 3.
    let mut b = LpBuilder::new(1);
    b.bounds(0, 0.0, f64::INFINITY);
    b.greater_than(vec![(0, 3.0)], 1.0);
    let p = b.build().0;
    assert_eq!(p.constraint_matrix.column_norms(), vec![3.0]);
    assert_eq!(
        primal_infeasibility_with(&p, &[1.0], None, &[3.0]),
        Some(1.0)
    );
    // Twice the norm halves it: the argument is what scales, not something recomputed.
    assert_eq!(
        primal_infeasibility_with(&p, &[1.0], None, &[6.0]),
        Some(0.5)
    );

    // min -x over x free, with the row -3x >= 1.
    let mut b = LpBuilder::new(1);
    b.objective_coefficient(0, -1.0);
    b.bounds(0, f64::NEG_INFINITY, f64::INFINITY);
    b.greater_than(vec![(0, -3.0)], 1.0);
    let p = b.build().0;
    assert_eq!(p.constraint_matrix.row_norms(), vec![3.0]);
    // d = 1: c.d = -1 < 0, and (Kd) = -3 on a >= row, a violation of 3 over the row's norm.
    assert_eq!(dual_infeasibility_with(&p, &[1.0], None, &[3.0]), Some(1.0));
    assert_eq!(dual_infeasibility_with(&p, &[1.0], None, &[6.0]), Some(0.5));
}

#[test]
fn a_singleton_row_is_priced_by_the_bound_its_columns_cost_leans_on() {
    // #80. x is free but for two rows, 0 <= x and x <= 1045, which presolve folds into its box.
    // The reduced answers are written out as a solve at a loose tolerance leaves them: x near its
    // bound and not on it, with the cost the bound holds in its reduced cost.
    let restored = |cost: f64, x: f64, y: f64, reduced_cost: f64| {
        let mut b = LpBuilder::new(2);
        b.objective_coefficient(0, cost)
            .objective_coefficient(1, 1.0);
        b.bounds(0, f64::NEG_INFINITY, f64::INFINITY)
            .bounds(1, 0.0, 10.0);
        b.greater_than(vec![(0, 1.0)], 0.0);
        b.greater_than(vec![(0, -1.0)], -1045.0);
        b.greater_than(vec![(0, 1.0), (1, 1.0)], 4.0);
        let pre = presolve(&b.build().0);
        assert_eq!(pre.stats.singleton_rows, 2);
        let mut reduced = prima_lp::solve(pre.reduced(), &params());
        reduced.status = SolveStatus::Optimal;
        reduced.primal = vec![x, y];
        reduced.dual = vec![1.0];
        reduced.reduced_costs = vec![reduced_cost, 0.0];
        pre.restore(&reduced)
    };
    let low = restored(3.0, 3e-4, 3.9997, 2.0);
    assert_eq!(low.dual, vec![2.0, 0.0, 1.0]);
    assert_eq!(low.reduced_costs, vec![0.0, 0.0]);
    assert_eq!(low.kkt.dual_residual_norm, 0.0);
    let high = restored(-3.0, 1044.7, 0.0, -4.0);
    assert_eq!(high.dual, vec![0.0, 4.0, 1.0]);
    assert_eq!(high.reduced_costs, vec![0.0, 0.0]);
    assert_eq!(high.kkt.dual_residual_norm, 0.0);
}

#[test]
fn of_two_singleton_rows_with_nearly_one_bound_the_one_that_supplied_it_takes_the_cost() {
    // x >= 0 and then x >= -5e-8, which is slack at 0 and within the 1e-7 that counts as the same
    // bound. Newest first, the slack row is seen first; with a cost of 1e9 on it the dual
    // objective was -50 against a primal of 0.
    let mut b = LpBuilder::new(2);
    b.objective_coefficient(0, 1e9 + 1.0)
        .objective_coefficient(1, 1.0);
    b.bounds(0, f64::NEG_INFINITY, f64::INFINITY)
        .bounds(1, 0.0, 10.0);
    b.greater_than(vec![(0, 1.0)], 0.0);
    b.greater_than(vec![(0, 1.0)], -5e-8);
    b.greater_than(vec![(0, 1.0), (1, 1.0)], 4.0);
    let pre = presolve(&b.build().0);
    let mut reduced = prima_lp::solve(pre.reduced(), &params());
    reduced.status = SolveStatus::Optimal;
    reduced.primal = vec![0.0, 4.0];
    reduced.dual = vec![1.0];
    reduced.reduced_costs = vec![1e9, 0.0];
    let s = pre.restore(&reduced);
    assert_eq!(s.dual, vec![1e9, 0.0, 1.0]);
    assert_eq!(s.dual_objective_value, 4.0);
}

#[test]
fn halpern_reaches_the_same_answers_through_presolve_and_branch_and_bound() {
    use prima_lp::PdhgMethod::Halpern;
    let halpern = PdhgParams {
        method: Halpern,
        ..params()
    };
    let p = fixture("economic-dispatch");
    let (a, h) = (
        prima_lp::solve(&p, &params()),
        prima_lp::solve(&p, &halpern),
    );
    let presolved = presolve(&p).solve(&halpern, &|| false);
    for s in [&h, &presolved] {
        assert_eq!(s.status, SolveStatus::Optimal);
        assert!((s.objective_value - a.objective_value).abs() < 1e-5 * a.objective_value.abs());
    }
    assert_ne!(a.iterations, h.iterations, "the method was not passed on");
    // Starting from its own answer takes no iterations.
    let again = prima_lp::pdhg::solve_with(
        &p,
        &halpern,
        Some(&prima_lp::WarmStart::from_solution(&h)),
        &|| false,
    );
    assert_eq!((again.status, again.iterations), (SolveStatus::Optimal, 0));

    // max 5x + 4y over 6x + 4y <= 24, x + 2y <= 6, integers: 20 at (4, 0).
    let mut b = LpBuilder::new(2);
    b.objective_coefficient(0, -5.0)
        .objective_coefficient(1, -4.0);
    b.bounds(0, 0.0, 10.0).bounds(1, 0.0, 10.0);
    b.greater_than(vec![(0, -6.0), (1, -4.0)], -24.0);
    b.greater_than(vec![(0, -1.0), (1, -2.0)], -6.0);
    let bnb = prima_lp::BnbParams {
        lp: halpern,
        ..Default::default()
    };
    let s = prima_lp::milp::solve(&b.build().0, &[0, 1], &bnb);
    assert_eq!(s.status, prima_lp::MilpStatus::Optimal);
    assert!(
        (s.objective_value + 20.0).abs() < 1e-5,
        "{}",
        s.objective_value
    );
}

#[test]
fn halpern_never_calls_a_stalled_solvable_problem_infeasible_or_unbounded() {
    use prima_lp::kernels::{F32Kernels, F64Kernels, Kernels};
    let never = PdhgParams {
        eps_abs: 0.0,
        eps_rel: 0.0,
        max_iterations: 5_000,
        evaluation_frequency: 7,
        method: prima_lp::PdhgMethod::Halpern,
        ..Default::default()
    };
    for name in [
        "gainless-infeasibility",
        "gainless-unboundedness",
        "gainless-in-float32",
        "degenerate",
        "free-sign",
        "random-feasible-1",
    ] {
        let kernels: [&dyn Kernels; 2] = [&F64Kernels, &F32Kernels];
        for k in kernels {
            let s = prima_lp::pdhg::solve_on(&fixture(name), &never, k, None, &|| false);
            assert!(
                matches!(s.status, SolveStatus::IterationLimit | SolveStatus::Optimal),
                "{name} on {}: {:?}",
                k.name(),
                s.status
            );
        }
    }
}

#[test]
fn halpern_stops_at_its_limits_with_the_point_it_had() {
    use std::cell::Cell;
    // max x + y with x + y <= 5 and x, y in [2, 3]. The certificate test leaves the way since the
    // last restart where the point was, and no way between two points of that box lies in it.
    let mut b = LpBuilder::new(2);
    b.objective_coefficient(0, -1.0)
        .objective_coefficient(1, -1.0);
    b.bounds(0, 2.0, 3.0).bounds(1, 2.0, 3.0);
    b.greater_than(vec![(0, -1.0), (1, -1.0)], -5.0);
    let p = b.build().0;
    let never = PdhgParams {
        eps_abs: 0.0,
        eps_rel: 0.0,
        evaluation_frequency: 2,
        method: prima_lp::PdhgMethod::Halpern,
        ..Default::default()
    };
    let is_the_point = |s: &prima_lp::LpSolution| {
        assert!(s.primal.iter().all(|v| (2.0..=3.0).contains(v)), "{s:?}");
        assert!(s.dual[0] >= 0.0, "{s:?}");
        let k = prima_lp::evaluate(&p, &s.primal, &s.dual);
        assert_eq!(s.objective_value, k.primal_objective);
    };

    // Between two evaluations.
    let capped = PdhgParams {
        max_iterations: 5,
        ..never.clone()
    };
    let s = prima_lp::solve(&p, &capped);
    assert_eq!((s.status, s.iterations), (SolveStatus::IterationLimit, 5));
    is_the_point(&s);

    let polls = Cell::new(0);
    let second = || {
        polls.set(polls.get() + 1);
        polls.get() == 2
    };
    let s = prima_lp::pdhg::solve_with(&p, &never, None, &second);
    assert_eq!((s.status, s.iterations), (SolveStatus::Interrupted, 4));
    is_the_point(&s);

    let timed = PdhgParams {
        time_limit_millis: Some(0),
        ..never
    };
    let s = prima_lp::solve(&p, &timed);
    assert_eq!((s.status, s.iterations), (SolveStatus::TimeLimit, 2));
    is_the_point(&s);
}

#[test]
fn halpern_proves_what_branch_and_bound_needs_of_it() {
    // Node LPs where one block does not move at all in a period. Counting that as a small way took
    // the weight off, and half of such searches ended without a proof.
    let mut seed = 5u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((seed >> 33) % 50) as f64 + 5.0
    };
    for case in 0..12 {
        let value: Vec<f64> = (0..12).map(|_| next()).collect();
        let weight: Vec<f64> = (0..12).map(|_| next()).collect();
        let mut b = LpBuilder::new(12);
        for (j, v) in value.iter().enumerate() {
            b.objective_coefficient(j, -v).bounds(j, 0.0, 1.0);
        }
        let room = (weight.iter().sum::<f64>() * 0.35).round();
        b.greater_than(weight.iter().map(|w| -w).enumerate().collect(), -room);
        let p = b.build().0;
        let solved = |method| {
            let lp = PdhgParams {
                max_iterations: 20_000,
                method,
                ..params()
            };
            let bnb = prima_lp::BnbParams {
                lp,
                ..Default::default()
            };
            prima_lp::milp::solve(&p, &(0..12).collect::<Vec<_>>(), &bnb)
        };
        let s = solved(prima_lp::PdhgMethod::Halpern);
        assert_eq!(s.status, prima_lp::MilpStatus::Optimal, "case {case}");
        let other = solved(prima_lp::PdhgMethod::Average);
        assert!(
            (s.objective_value - other.objective_value).abs() < 1e-6,
            "case {case}"
        );
    }
}
