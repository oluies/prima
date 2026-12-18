//! The Rust core against what the Scala implementation exported to `../fixtures`.
//!
//! Regenerate the fixtures from the repository root with
//! `sbt "primaCore/Test/runMain io.github.oluies.prima.FixtureExport fixtures/lp"`,
//! `sbt "primaCore/Test/runMain io.github.oluies.prima.MilpFixtureExport fixtures/milp"` and
//! `sbt "primaValidation/Test/runMain io.github.oluies.prima.validation.MpsFixtureExport fixtures/mps ..."`.

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use prima_core::{LpProblem, SparseMatrix, evaluate, mps};
use serde_json::Value;

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// `null` is an infinite bound: minus infinity in `lower`, plus infinity everywhere else.
fn floats(v: &Value, null_as: f64) -> Vec<f64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap_or(null_as))
        .collect()
}

fn usizes(v: &Value) -> Vec<usize> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as usize)
        .collect()
}

fn problem(d: &Value) -> LpProblem {
    let rows = d["rows"].as_u64().unwrap() as usize;
    let cols = d["cols"].as_u64().unwrap() as usize;
    LpProblem {
        objective: floats(&d["objective"], f64::NAN),
        objective_offset: d["objective_offset"].as_f64().unwrap(),
        constraint_matrix: SparseMatrix {
            rows,
            cols,
            row_ptr: usizes(&d["row_ptr"]),
            col_indices: usizes(&d["col_indices"]),
            values: floats(&d["values"], f64::NAN),
        },
        rhs: floats(&d["rhs"], f64::NAN),
        num_equalities: d["num_equalities"].as_u64().unwrap() as usize,
        lower: floats(&d["lower"], f64::NEG_INFINITY),
        upper: floats(&d["upper"], f64::INFINITY),
    }
}

fn lp_fixtures() -> Vec<(String, Value)> {
    fixtures_in("fixtures/lp")
}

fn fixtures_in(dir: &str) -> Vec<(String, Value)> {
    let mut out: Vec<_> = fs::read_dir(repo().join(dir))
        .unwrap_or_else(|e| panic!("{dir} is missing: {e}"))
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .map(|p| {
            (
                p.file_stem().unwrap().to_string_lossy().into_owned(),
                serde_json::from_str(&fs::read_to_string(&p).unwrap()).unwrap(),
            )
        })
        .collect();
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * a.abs().max(b.abs()).max(1.0)
}

#[test]
fn every_lp_fixture_is_a_consistent_problem() {
    let fixtures = lp_fixtures();
    assert!(
        fixtures.len() >= 17,
        "only {} LP fixtures found",
        fixtures.len()
    );
    for (name, d) in &fixtures {
        let p = problem(d);
        let m = &p.constraint_matrix;
        assert_eq!(m.row_ptr.len(), m.rows + 1, "{name}");
        assert_eq!(*m.row_ptr.last().unwrap(), m.nnz(), "{name}");
        assert_eq!(p.objective.len(), m.cols, "{name}");
        assert_eq!(p.rhs.len(), m.rows, "{name}");
        assert!(p.num_equalities <= m.rows, "{name}");
        for i in 0..p.num_variables() {
            assert!(
                p.lower[i] <= p.upper[i],
                "{name}: column {i} has an empty box"
            );
        }
        // Rebuilt through `from_triplets`, the matrix must come back identical: sorted rows,
        // no duplicates, no explicit zeros -- what Scala's `fromTriplets` guarantees.
        let mut triplets = Vec::new();
        for r in 0..m.rows {
            for k in m.row_ptr[r]..m.row_ptr[r + 1] {
                triplets.push((r, m.col_indices[k], m.values[k]));
            }
        }
        triplets.reverse();
        assert_eq!(
            &SparseMatrix::from_triplets(m.rows, m.cols, triplets),
            m,
            "{name}"
        );
    }
}

#[test]
fn kkt_of_scalas_answers_matches_scala() {
    let mut checked = 0;
    for (name, d) in lp_fixtures() {
        let s = &d["scala"];
        if s["status"] != "Optimal" {
            continue;
        }
        let p = problem(&d);
        let k = evaluate(
            &p,
            &floats(&s["primal"], f64::NAN),
            &floats(&s["dual"], f64::NAN),
        );
        let want = &s["kkt"];
        // The residual norms are sums of squares of tiny numbers, so they are compared with
        // an absolute floor as well; the objectives to the last few bits.
        let pairs = [
            ("primal_residual_norm", k.primal_residual_norm),
            ("dual_residual_norm", k.dual_residual_norm),
            ("primal_objective", k.primal_objective),
            ("dual_objective", k.dual_objective),
        ];
        for (field, got) in pairs {
            let w = want[field].as_f64().unwrap();
            assert!(
                (got - w).abs() <= 1e-12 * w.abs().max(1.0),
                "{name}.{field}: rust {got} scala {w}"
            );
        }
        checked += 1;
    }
    assert!(checked >= 15, "only {checked} optimal fixtures checked");
}

#[test]
fn hand_derived_optima_are_what_scala_reached() {
    // A guard on the fixtures themselves: Scala's recorded answer agrees with the answer the
    // fixture was written down with, so a Rust solver held to either is held to both.
    for (name, d) in lp_fixtures() {
        let Some(want) = d["expected"]["objective"].as_f64() else {
            continue;
        };
        let got = d["scala"]["objective"].as_f64().unwrap();
        assert!(
            close(got, want, 1e-7),
            "{name}: scala {got}, expected {want}"
        );
    }
}

fn read_mps(path: &Path) -> String {
    let mut text = String::new();
    if path.extension().is_some_and(|x| x == "gz") {
        flate2::read::GzDecoder::new(fs::File::open(path).unwrap())
            .read_to_string(&mut text)
            .unwrap();
    } else {
        text = fs::read_to_string(path).unwrap();
    }
    text
}

fn weighted(a: &[f64]) -> f64 {
    a.iter()
        .enumerate()
        .filter(|(_, v)| v.is_finite())
        .map(|(i, v)| v * (i + 1) as f64)
        .sum()
}

fn check_mps(path: &Path, summary: &Path) {
    let inst = mps::from_str(&read_mps(path), "fixture").unwrap();
    let p = &inst.problem;
    let m = &p.constraint_matrix;
    let want: Value = serde_json::from_str(&fs::read_to_string(summary).unwrap()).unwrap();
    let name = want["name"].as_str().unwrap();

    assert_eq!(
        m.rows as u64,
        want["rows"].as_u64().unwrap(),
        "{name}: rows"
    );
    assert_eq!(
        m.cols as u64,
        want["cols"].as_u64().unwrap(),
        "{name}: cols"
    );
    assert_eq!(m.nnz() as u64, want["nnz"].as_u64().unwrap(), "{name}: nnz");
    assert_eq!(
        p.num_equalities as u64,
        want["num_equalities"].as_u64().unwrap(),
        "{name}: equalities"
    );
    assert_eq!(
        p.lower.iter().filter(|v| v.is_finite()).count() as u64,
        want["lower_finite"].as_u64().unwrap(),
        "{name}"
    );
    assert_eq!(
        p.upper.iter().filter(|v| v.is_finite()).count() as u64,
        want["upper_finite"].as_u64().unwrap(),
        "{name}"
    );

    let (mut by_row, mut by_col, mut abs) = (0.0, 0.0, 0.0);
    for r in 0..m.rows {
        for k in m.row_ptr[r]..m.row_ptr[r + 1] {
            let v = m.values[k];
            by_row += v * (r + 1) as f64;
            by_col += v * (m.col_indices[k] + 1) as f64;
            abs += v.abs();
        }
    }
    let sums = [
        ("objective_offset", p.objective_offset),
        ("values_weighted_by_row", by_row),
        ("values_weighted_by_col", by_col),
        ("values_abs_sum", abs),
        ("objective_weighted", weighted(&p.objective)),
        ("rhs_weighted", weighted(&p.rhs)),
        ("lower_weighted", weighted(&p.lower)),
        ("upper_weighted", weighted(&p.upper)),
    ];
    for (field, got) in sums {
        let w = want[field].as_f64().unwrap();
        assert!(close(got, w, 1e-12), "{name}.{field}: rust {got} scala {w}");
    }
}

#[test]
fn mps_reader_parses_tiny_as_scala_does() {
    let root = repo();
    check_mps(
        &root.join("fixtures/mps/tiny.mps"),
        &root.join("fixtures/mps/tiny.summary.json"),
    );
}

#[test]
fn mps_reader_parses_times_demo12_as_scala_does() {
    let root = repo();
    check_mps(
        &root.join("modules/prima-validation/src/test/resources/times/demo12/demo12.mps.gz"),
        &root.join("fixtures/mps/demo12.summary.json"),
    );
}

/// The parameters `FixtureExport` solved with.
fn fixture_params() -> prima_core::PdhgParams {
    prima_core::PdhgParams {
        eps_abs: 1e-9,
        eps_rel: 1e-9,
        max_iterations: 200_000,
        ..Default::default()
    }
}

#[test]
fn pdhg_reaches_scalas_answer_on_every_fixture() {
    let params = fixture_params();
    let mut report = Vec::new();
    for (name, d) in lp_fixtures() {
        let p = problem(&d);
        let s = prima_core::solve(&p, &params);
        let want = &d["scala"];
        assert_eq!(
            s.status.name(),
            want["status"].as_str().unwrap(),
            "{name}: status"
        );
        if let Some(obj) = want["objective"].as_f64() {
            // Bit for bit: the same algorithm on the same arithmetic. A 1e-9 tolerance here hid
            // a difference in how `min` treats NaN, which changed the step size on iteration 1.
            assert_eq!(
                s.objective_value.to_bits(),
                obj.to_bits(),
                "{name}: rust objective {} scala {obj}",
                s.objective_value
            );
            assert_bits(
                &name,
                "primal",
                &s.primal,
                &floats(&want["primal"], f64::NAN),
            );
            assert_bits(&name, "dual", &s.dual, &floats(&want["dual"], f64::NAN));
            assert_bits(
                &name,
                "reduced_costs",
                &s.reduced_costs,
                &floats(&want["reduced_costs"], f64::NAN),
            );
        }
        if let Some(obj) = d["expected"]["objective"].as_f64() {
            assert!(
                close(s.objective_value, obj, 1e-7),
                "{name}: rust objective {} expected {obj}",
                s.objective_value
            );
        }
        report.push(format!(
            "{name}: iterations rust {} scala {}, restarts rust {} scala {}",
            s.iterations, want["iterations"], s.restarts, want["restarts"]
        ));
    }
    println!("{}", report.join("\n"));
}

#[test]
fn pdhg_takes_scalas_path_on_every_fixture() {
    // Same algorithm, same operations in the same order: the iteration and restart counts
    // should agree exactly, not merely the answer.
    let params = fixture_params();
    let mut differ = Vec::new();
    for (name, d) in lp_fixtures() {
        let s = prima_core::solve(&problem(&d), &params);
        let want = &d["scala"];
        let (wi, wr) = (
            want["iterations"].as_u64().unwrap() as usize,
            want["restarts"].as_u64().unwrap() as usize,
        );
        if s.iterations != wi || s.restarts != wr {
            differ.push(format!(
                "{name}: rust {}/{} scala {wi}/{wr}",
                s.iterations, s.restarts
            ));
        }
    }
    assert!(
        differ.is_empty(),
        "iterations/restarts differ from Scala:\n{}",
        differ.join("\n")
    );
}

fn reduced_problem(d: &Value) -> LpProblem {
    problem(d)
}

fn assert_bits(name: &str, field: &str, got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{name}.{field}: length");
    for (i, (g, w)) in got.iter().zip(want).enumerate() {
        assert_eq!(
            g.to_bits(),
            w.to_bits(),
            "{name}.{field}[{i}]: rust {g} scala {w}"
        );
    }
}

#[test]
fn presolve_reduces_every_fixture_as_scala_does() {
    let mut checked = 0;
    for (name, d) in lp_fixtures() {
        let want = &d["presolve"];
        let r = prima_core::presolve(&problem(&d));
        let st = &want["stats"];
        assert_eq!(
            r.stats.fixed_columns as u64,
            st["fixed_columns"].as_u64().unwrap(),
            "{name}: fixed columns"
        );
        assert_eq!(
            r.stats.empty_columns as u64,
            st["empty_columns"].as_u64().unwrap(),
            "{name}: empty columns"
        );
        assert_eq!(
            r.stats.empty_rows as u64,
            st["empty_rows"].as_u64().unwrap(),
            "{name}: empty rows"
        );
        assert_eq!(
            r.stats.singleton_rows as u64,
            st["singleton_rows"].as_u64().unwrap(),
            "{name}: singleton rows"
        );
        assert_eq!(
            r.proven_infeasible,
            want["proven_infeasible"].as_bool().unwrap(),
            "{name}: proven infeasible"
        );
        assert_eq!(
            r.unbounded_if_feasible,
            want["unbounded_if_feasible"].as_bool().unwrap(),
            "{name}: unbounded flag"
        );
        if r.proven_infeasible {
            continue;
        }
        // The reduced problem bit for bit: same rows in the same order, same matrix, same box.
        // Compared as bits, not with `==`, which takes -0.0 for +0.0.
        let (got, w) = (r.reduced(), reduced_problem(&want["reduced"]));
        assert_bits(&name, "reduced.objective", &got.objective, &w.objective);
        assert_bits(
            &name,
            "reduced.objective_offset",
            &[got.objective_offset],
            &[w.objective_offset],
        );
        assert_bits(&name, "reduced.rhs", &got.rhs, &w.rhs);
        assert_bits(&name, "reduced.lower", &got.lower, &w.lower);
        assert_bits(&name, "reduced.upper", &got.upper, &w.upper);
        assert_bits(
            &name,
            "reduced.matrix.values",
            &got.constraint_matrix.values,
            &w.constraint_matrix.values,
        );
        let (gm, wm) = (&got.constraint_matrix, &w.constraint_matrix);
        assert_eq!(
            (
                gm.rows,
                gm.cols,
                &gm.row_ptr,
                &gm.col_indices,
                got.num_equalities
            ),
            (
                wm.rows,
                wm.cols,
                &wm.row_ptr,
                &wm.col_indices,
                w.num_equalities
            ),
            "{name}: reduced problem structure"
        );
        checked += 1;
    }
    assert!(checked >= 20, "only {checked} reduced problems compared");
}

#[test]
fn presolve_then_restore_takes_scalas_path_and_answer() {
    let params = fixture_params();
    let mut checked = 0;
    for (name, d) in lp_fixtures() {
        let want = &d["presolve"]["restored"];
        if want.is_null() {
            continue;
        }
        let r = prima_core::presolve(&problem(&d));
        let s = r.restore(&prima_core::solve(r.reduced(), &params));
        assert_eq!(
            s.status.name(),
            want["status"].as_str().unwrap(),
            "{name}: status"
        );
        assert_eq!(
            s.iterations as u64,
            want["iterations"].as_u64().unwrap(),
            "{name}: iterations"
        );
        assert_eq!(
            s.restarts as u64,
            want["restarts"].as_u64().unwrap(),
            "{name}: restarts"
        );
        if want["status"] == "Optimal" {
            assert_eq!(
                s.objective_value.to_bits(),
                want["objective"].as_f64().unwrap().to_bits(),
                "{name}: objective rust {:?} scala {}",
                s.objective_value,
                want["objective"]
            );
            assert_bits(
                &name,
                "primal",
                &s.primal,
                &floats(&want["primal"], f64::NAN),
            );
            assert_bits(&name, "dual", &s.dual, &floats(&want["dual"], f64::NAN));
            assert_bits(
                &name,
                "reduced_costs",
                &s.reduced_costs,
                &floats(&want["reduced_costs"], f64::NAN),
            );
            let k = &want["kkt"];
            assert!(
                close(
                    s.kkt.dual_objective,
                    k["dual_objective"].as_f64().unwrap(),
                    1e-12
                ),
                "{name}: dual objective"
            );
            assert!(
                (s.kkt.dual_residual_norm - k["dual_residual_norm"].as_f64().unwrap()).abs()
                    <= 1e-12,
                "{name}: dual residual rust {} scala {}",
                s.kkt.dual_residual_norm,
                k["dual_residual_norm"]
            );
        }
        checked += 1;
    }
    assert!(checked >= 23, "only {checked} restored solutions compared");
}

/// A MILP objective or bound: a number when finite, else `"Infinity"`, `"-Infinity"` or `"NaN"`.
fn signed(v: &Value) -> f64 {
    match v {
        Value::String(s) if s == "Infinity" => f64::INFINITY,
        Value::String(s) if s == "-Infinity" => f64::NEG_INFINITY,
        Value::String(s) if s == "NaN" => f64::NAN,
        other => other.as_f64().unwrap(),
    }
}

#[test]
fn branch_and_bound_explores_scalas_tree_and_reaches_its_answer() {
    let fixtures = fixtures_in("fixtures/milp");
    assert!(
        fixtures.len() >= 14,
        "only {} MILP fixtures found",
        fixtures.len()
    );
    for (name, d) in &fixtures {
        let p = &d["params"];
        let params = prima_core::BnbParams {
            lp: prima_core::PdhgParams {
                eps_abs: p["eps_abs"].as_f64().unwrap(),
                eps_rel: p["eps_rel"].as_f64().unwrap(),
                max_iterations: p["max_iterations"].as_u64().unwrap() as usize,
                ..Default::default()
            },
            integrality_tolerance: p["integrality_tolerance"].as_f64().unwrap(),
            gap_abs: p["gap_abs"].as_f64().unwrap(),
            gap_rel: p["gap_rel"].as_f64().unwrap(),
            pruning_safety_factor: p["pruning_safety_factor"].as_f64().unwrap(),
            max_nodes: p["max_nodes"].as_u64().unwrap() as usize,
            time_limit_millis: None,
            warm_start: p["warm_start"].as_bool().unwrap(),
        };
        let s = prima_core::milp::solve(&problem(d), &usizes(&d["integers"]), &params);
        let want = &d["scala"];
        assert_eq!(
            s.status.name(),
            want["status"].as_str().unwrap(),
            "{name}: status"
        );
        // The path: the same tree, node for node.
        assert_eq!(
            (s.nodes_explored as u64, s.unproven_nodes as u64),
            (
                want["nodes"].as_u64().unwrap(),
                want["unproven"].as_u64().unwrap()
            ),
            "{name}: nodes explored, unproven"
        );
        assert_bits(
            name,
            "objective",
            &[s.objective_value],
            &[signed(&want["objective"])],
        );
        assert_bits(
            name,
            "best_bound",
            &[s.best_bound],
            &[signed(&want["best_bound"])],
        );
        assert_bits(
            name,
            "primal",
            &s.primal,
            &floats(&want["primal"], f64::NAN),
        );
    }
}

/// One solution object against Scala's: status, path, and for an optimum every bit.
fn assert_solution(name: &str, what: &str, s: &prima_core::LpSolution, want: &Value) {
    assert_eq!(
        s.status.name(),
        want["status"].as_str().unwrap(),
        "{name}.{what}: status"
    );
    assert_eq!(
        (s.iterations as u64, s.restarts as u64),
        (
            want["iterations"].as_u64().unwrap(),
            want["restarts"].as_u64().unwrap()
        ),
        "{name}.{what}: iterations, restarts"
    );
    if s.status == prima_core::SolveStatus::Optimal {
        assert_bits(
            name,
            &format!("{what}.objective"),
            &[s.objective_value],
            &[want["objective"].as_f64().unwrap()],
        );
        assert_bits(
            name,
            &format!("{what}.primal"),
            &s.primal,
            &floats(&want["primal"], f64::NAN),
        );
        assert_bits(
            name,
            &format!("{what}.dual"),
            &s.dual,
            &floats(&want["dual"], f64::NAN),
        );
    }
}

#[test]
fn float32_kernels_take_scalas_single_precision_path() {
    let params = prima_core::PdhgParams {
        eps_abs: 1e-5,
        eps_rel: 1e-5,
        max_iterations: 20_000,
        ..Default::default()
    };
    let mut checked = 0;
    for (name, d) in lp_fixtures() {
        let s = prima_core::pdhg::solve_on(
            &problem(&d),
            &params,
            &prima_core::kernels::F32Kernels,
            None,
            &|| false,
        );
        assert_solution(&name, "float32", &s, &d["float32"]);
        checked += 1;
    }
    assert!(checked >= 25, "only {checked} float32 solves compared");
}

#[test]
fn mixed_precision_takes_scalas_two_passes() {
    let mut checked = 0;
    for (name, d) in lp_fixtures() {
        let want = &d["mixed"];
        let r = prima_core::mixed_precision::solve(
            &problem(&d),
            &fixture_params(),
            &prima_core::kernels::F32Kernels,
            &Default::default(),
            &|| false,
        );
        assert_eq!(
            (
                r.reduced_iterations as u64,
                r.reduced_restarts as u64,
                r.refinement_iterations as u64,
                r.refined
            ),
            (
                want["reduced_iterations"].as_u64().unwrap(),
                want["reduced_restarts"].as_u64().unwrap(),
                want["refinement_iterations"].as_u64().unwrap(),
                want["refined"].as_bool().unwrap()
            ),
            "{name}: reduced iterations and restarts, refinement iterations, refined"
        );
        assert_solution(&name, "mixed", &r.solution, &want["solution"]);
        checked += 1;
    }
    assert!(checked >= 25, "only {checked} mixed solves compared");
}
