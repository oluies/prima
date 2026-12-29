//! The Rust core against what the Scala implementation exported to `../fixtures`.
//!
//! Regenerate the fixtures from the repository root with
//! `sbt "primaCore/Test/runMain io.github.oluies.prima.FixtureExport fixtures/lp"`,
//! `sbt "primaCore/Test/runMain io.github.oluies.prima.MilpFixtureExport fixtures/milp"` and
//! `sbt "primaValidation/Test/runMain io.github.oluies.prima.validation.MpsFixtureExport fixtures/mps ..."`.

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use prima_lp::{LpProblem, SparseMatrix, evaluate, mps};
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
        fixtures.len() >= 28,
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
    assert!(checked >= 24, "only {checked} optimal fixtures checked");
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
fn fixture_params() -> prima_lp::PdhgParams {
    prima_lp::PdhgParams {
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
    let mut certificates = 0;
    for (name, d) in lp_fixtures() {
        let p = problem(&d);
        let s = prima_lp::solve(&p, &params);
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
        certificates += assert_certificate(&name, "scala", &s, want);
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
    println!("{certificates} certificates compared bit for bit");
    // Four today: infeasible, presolve-hides-infeasibility, presolve-slows-infeasibility and
    // unbounded.
    assert!(
        certificates >= 4,
        "only {certificates} scala certificates compared"
    );
}

#[test]
fn pdhg_takes_scalas_path_on_every_fixture() {
    // Same algorithm, same operations in the same order: the iteration and restart counts
    // should agree exactly, not merely the answer.
    let params = fixture_params();
    let mut differ = Vec::new();
    for (name, d) in lp_fixtures() {
        let s = prima_lp::solve(&problem(&d), &params);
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

/// The restarted Halpern method, on both precisions: Scala's path, answer and certificate.
#[test]
fn halpern_takes_scalas_path_and_reaches_its_answer() {
    use prima_lp::PdhgMethod::Halpern;
    let double = prima_lp::PdhgParams {
        method: Halpern,
        ..fixture_params()
    };
    let single = prima_lp::PdhgParams {
        eps_abs: 1e-5,
        eps_rel: 1e-5,
        max_iterations: 20_000,
        ..double.clone()
    };
    let (mut optima, mut certificates) = (0, 0);
    for (name, d) in lp_fixtures() {
        let p = problem(&d);
        let runs: [(&str, _, &dyn prima_lp::kernels::Kernels); 2] = [
            ("halpern", &double, &prima_lp::kernels::F64Kernels),
            ("halpern_float32", &single, &prima_lp::kernels::F32Kernels),
        ];
        for (section, params, kernels) in runs {
            let want = &d[section];
            let s = prima_lp::pdhg::solve_on(&p, params, kernels, None, &|| false);
            let what = format!("{name}.{section}");
            assert_eq!(s.status.name(), want["status"].as_str().unwrap(), "{what}");
            assert_eq!(
                (s.iterations as u64, s.restarts as u64),
                (
                    want["iterations"].as_u64().unwrap(),
                    want["restarts"].as_u64().unwrap()
                ),
                "{what}: iterations, restarts"
            );
            if want["status"] == "Optimal" {
                for (field, got) in [
                    ("primal", &s.primal),
                    ("dual", &s.dual),
                    ("reduced_costs", &s.reduced_costs),
                ] {
                    assert_bits(&what, field, got, &floats(&want[field], f64::NAN));
                }
                let objective = want["objective"].as_f64().unwrap();
                assert_bits(&what, "objective", &[s.objective_value], &[objective]);
                optima += 1;
            }
            certificates += assert_certificate(&name, section, &s, want);
        }
    }
    assert!(optima >= 50, "only {optima} optima compared");
    assert!(
        certificates >= 6,
        "only {certificates} certificates compared"
    );
}

fn reduced_problem(d: &Value) -> LpProblem {
    problem(d)
}

/// The vector a certificate status was declared on, against the fixture's `certificate`, bit for
/// bit: the dual for `PrimalInfeasible`, the primal for `DualInfeasible`. Returns how many
/// certificates were compared, 0 or 1, for the caller's floor.
///
/// A fixture solve with a certificate status and no `certificate`, or with one beside any other
/// status, fails: the exporter writes the field for exactly these two statuses.
fn assert_certificate(name: &str, what: &str, s: &prima_lp::LpSolution, want: &Value) -> usize {
    let got = match want["status"].as_str().unwrap() {
        "PrimalInfeasible" => &s.dual,
        "DualInfeasible" => &s.primal,
        other => {
            assert!(
                want.get("certificate").is_none(),
                "{name}.{what}: a certificate beside status {other}"
            );
            return 0;
        }
    };
    assert!(
        want["certificate"].is_array(),
        "{name}.{what}: {} without a certificate",
        want["status"]
    );
    assert_bits(
        name,
        &format!("{what}.certificate"),
        got,
        &floats(&want["certificate"], f64::NAN),
    );
    1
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
        let r = prima_lp::presolve(&problem(&d));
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
    assert!(checked >= 27, "only {checked} reduced problems compared");
}

/// `PresolveResult::solve`, with its fallback to the original when the reduced solve hits the
/// ceiling (#27): the same verdict, path and summed iteration count as Scala's.
#[test]
fn presolve_solve_falls_back_as_scala_does() {
    let mut checked = 0;
    let mut fell_back = 0;
    for (name, d) in lp_fixtures() {
        let pre = &d["presolve"];
        let want = &pre["solved"];
        if want.is_null() {
            continue;
        }
        let params = prima_lp::PdhgParams {
            max_iterations: pre["fallback_max_iterations"].as_u64().unwrap() as usize,
            ..fixture_params()
        };
        let s = prima_lp::presolve(&problem(&d)).solve(&params, &|| false);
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
        // Vectors travel for an optimum only, as for `restored`.
        if want["status"] == "Optimal" {
            assert_bits(&name, "dual", &s.dual, &floats(&want["dual"], f64::NAN));
        }
        if s.iterations > params.max_iterations {
            fell_back += 1;
        }
        checked += 1;
    }
    assert!(checked > 0, "no fixture has a presolve solve to check");
    assert!(
        fell_back > 0,
        "no fixture took the fallback, so it went untested"
    );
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
        let r = prima_lp::presolve(&problem(&d));
        let s = r.restore(&prima_lp::solve(r.reduced(), &params));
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
    assert!(checked >= 27, "only {checked} restored solutions compared");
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
        let params = prima_lp::BnbParams {
            lp: prima_lp::PdhgParams {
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
        let s = prima_lp::milp::solve(&problem(d), &usizes(&d["integers"]), &params);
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

/// One solution object against Scala's: status, path, for an optimum every bit, and for a
/// certificate status the certificate's. Returns the number of certificates compared.
fn assert_solution(name: &str, what: &str, s: &prima_lp::LpSolution, want: &Value) -> usize {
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
    if s.status == prima_lp::SolveStatus::Optimal {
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
    assert_certificate(name, what, s, want)
}

#[test]
fn float32_kernels_take_scalas_single_precision_path() {
    let params = prima_lp::PdhgParams {
        eps_abs: 1e-5,
        eps_rel: 1e-5,
        max_iterations: 20_000,
        ..Default::default()
    };
    let mut checked = 0;
    let mut certificates = 0;
    for (name, d) in lp_fixtures() {
        let s = prima_lp::pdhg::solve_on(
            &problem(&d),
            &params,
            &prima_lp::kernels::F32Kernels,
            None,
            &|| false,
        );
        certificates += assert_solution(&name, "float32", &s, &d["float32"]);
        checked += 1;
    }
    assert!(checked >= 28, "only {checked} float32 solves compared");
    assert!(
        certificates >= 3,
        "only {certificates} float32 certificates compared"
    );
}

#[test]
fn mixed_precision_takes_scalas_two_passes() {
    let mut checked = 0;
    let mut certificates = 0;
    for (name, d) in lp_fixtures() {
        let want = &d["mixed"];
        let r = prima_lp::mixed_precision::solve(
            &problem(&d),
            &fixture_params(),
            &prima_lp::kernels::F32Kernels,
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
        certificates += assert_solution(&name, "mixed", &r.solution, &want["solution"]);
        checked += 1;
    }
    assert!(checked >= 28, "only {checked} mixed solves compared");
    assert!(
        certificates >= 4,
        "only {certificates} mixed certificates compared"
    );
}

// -- the modelling layer ----------------------------------------------------------------------
//
// The four models `ModelFixtureExport.scala` builds, built again here line for line: a model is
// a program, so it travels as code and is compared on what it compiles to and what comes back.

mod models {
    use prima_lp::model::{Expr, Linear, Model};

    pub fn dispatch() -> Model {
        let mut m = Model::new("dispatch");
        let coal = m.variable("coal", 0.0, 100.0);
        let gas = m.variable("gas", 0.0, 50.0);
        m.subject_to("load", (coal + gas).equals(120.0));
        m.minimise(coal * 30.0 + gas * 60.0);
        m
    }

    pub fn product_mix() -> Model {
        let mut m = Model::new("product-mix");
        let x = m.nonnegative("doors");
        let y = m.nonnegative("windows");
        m.subject_to("plant 1", x.le(4.0));
        m.subject_to("plant 2", (y * 2.0).le(12.0));
        m.subject_to("plant 3", (x * 3.0 + y * 2.0).le(18.0));
        m.maximise(x * 3.0 + y * 5.0);
        m
    }

    pub fn ranges_and_constants() -> Model {
        let mut m = Model::new("ranges-and-constants");
        let a = m.variable("a", 0.0, 10.0);
        let b = m.variable("b", -5.0, 5.0);
        let c = m.free("c");
        let d = m.variable("d", 1.0, 8.0);
        m.subject_to("range", (a + b * 2.0 - 1.0).between(0.0, 6.0));
        m.subject_to("balance", (a + c + 2.0).equals(b - c + d / 2.0));
        m.subject_to("sum", Expr::sum([a, b, d]).ge(3.0));
        m.subject_to("cancelled", (a * 2.0 + d - a * 2.0 + c).le(4.0));
        m.subject_to("negated", (-(a - d)).ge(-6.0));
        m.minimise(a + b * 3.0 + d * 0.5 + c * 0.25 + 7.0);
        m
    }

    pub fn zero_bounds() -> Model {
        let mut m = Model::new("zero-bounds");
        let x = m.variable("x", 0.0, 3.0);
        let y = m.variable("y", 0.0, 3.0);
        let z = m.variable("z", 0.0, 3.0);
        m.subject_to("x below y", x.le(y));
        m.subject_to("y below z", (y - z).le(0.0));
        m.subject_to("z at least x", z.ge(x));
        m.subject_to("total", (x + y + z).equals(6.0));
        m.maximise(x * 2.0 + y + z * 0.5);
        m
    }
}

#[test]
fn models_compile_and_solve_as_scalas_do() {
    let built = [
        models::dispatch(),
        models::product_mix(),
        models::ranges_and_constants(),
        models::zero_bounds(),
    ];
    let fixtures = fixtures_in("fixtures/model");
    assert_eq!(fixtures.len(), built.len(), "one fixture per model");
    for m in &built {
        let (name, d) = fixtures
            .iter()
            .find(|(n, _)| n == m.name())
            .unwrap_or_else(|| panic!("no fixture for {}", m.name()));
        // The compiled problem, bit for bit and entry for entry.
        let compiled = m.compile();
        let (got, want) = (compiled.problem(), problem(d));
        assert_bits(name, "objective", &got.objective, &want.objective);
        assert_bits(
            name,
            "objective_offset",
            &[got.objective_offset],
            &[want.objective_offset],
        );
        assert_bits(name, "rhs", &got.rhs, &want.rhs);
        assert_bits(name, "lower", &got.lower, &want.lower);
        assert_bits(name, "upper", &got.upper, &want.upper);
        assert_bits(
            name,
            "values",
            &got.constraint_matrix.values,
            &want.constraint_matrix.values,
        );
        assert_eq!(
            (
                &got.constraint_matrix.row_ptr,
                &got.constraint_matrix.col_indices,
                got.num_equalities
            ),
            (
                &want.constraint_matrix.row_ptr,
                &want.constraint_matrix.col_indices,
                want.num_equalities
            ),
            "{name}: structure"
        );

        // And what comes back through the model: sign flips, range duals, the lot.
        let s = m.solve(|p| prima_lp::solve(p, &fixture_params()));
        let w = &d["scala"];
        assert_eq!(
            s.status.name(),
            w["status"].as_str().unwrap(),
            "{name}: status"
        );
        assert_eq!(
            (s.underlying.iterations as u64, s.underlying.restarts as u64),
            (
                w["iterations"].as_u64().unwrap(),
                w["restarts"].as_u64().unwrap()
            ),
            "{name}: path"
        );
        assert_bits(
            name,
            "objective",
            &[s.objective_value],
            &[w["objective"].as_f64().unwrap()],
        );
        assert_bits(name, "primal", s.primal(), &floats(&w["primal"], f64::NAN));
        assert_bits(name, "duals", s.duals(), &floats(&w["duals"], f64::NAN));
        assert_bits(
            name,
            "reduced_costs",
            s.reduced_costs(),
            &floats(&w["reduced_costs"], f64::NAN),
        );
    }
}

/// The SIMD kernels reorder two reductions, so they cannot take Scala's exact path; what they
/// have to do is reach the same answer. Every fixture, at every lane count: the same status,
/// and for an optimum the same objective to the solver's own tolerance.
fn simd_solves_every_fixture<K: prima_lp::kernels::Kernels>(k: &K) {
    let params = fixture_params();
    for (name, d) in lp_fixtures() {
        let want = &d["scala"];
        let s = prima_lp::pdhg::solve_on(&problem(&d), &params, k, None, &|| false);
        assert_eq!(
            s.status.name(),
            want["status"].as_str().unwrap(),
            "{} {name}: status",
            k.name()
        );
        if s.status == prima_lp::SolveStatus::Optimal {
            let w = want["objective"].as_f64().unwrap();
            assert!(
                close(s.objective_value, w, 1e-7),
                "{} {name}: objective {} against Scala's {w}",
                k.name(),
                s.objective_value
            );
        }
    }
}

#[test]
fn simd_kernels_reach_scalas_answers() {
    simd_solves_every_fixture(&prima_lp::kernels::SimdKernels::<2>);
    simd_solves_every_fixture(&prima_lp::kernels::SimdKernels::<4>);
    simd_solves_every_fixture(&prima_lp::kernels::SimdKernels::<8>);
}

/// HiGHS shares no code with either Prima, so this checks the translation to it and Scala's
/// recorded answers at once. Within a tolerance: the bits are Prima's alone.
#[cfg(feature = "highs")]
mod highs {
    use super::*;
    use prima_lp::highs::{HighsParams, solve};
    use prima_lp::{LpBuilder, SolveStatus};

    #[test]
    fn highs_agrees_with_scala_on_every_fixture() {
        for (name, d) in lp_fixtures() {
            let p = problem(&d);
            let s = solve(&p, &HighsParams::default());
            let want = &d["scala"];
            assert_eq!(
                s.status.name(),
                want["status"].as_str().unwrap(),
                "{name}: status"
            );
            let Some(obj) = want["objective"].as_f64() else {
                assert!(s.primal.iter().chain(&s.dual).all(|v| v.is_nan()), "{name}");
                assert!(s.objective_value.is_nan(), "{name}");
                continue;
            };
            assert!(
                close(s.objective_value, obj, 1e-6),
                "{name}: {} scala {obj}",
                s.objective_value
            );
            // The duals may be another optimal set than Scala's, so they are held to what makes
            // them optimal: signs and stationarity (the residual), and no gap.
            assert!(s.kkt.primal_residual_norm < 1e-6, "{name}: {:?}", s.kkt);
            assert!(s.kkt.dual_residual_norm < 1e-6, "{name}: {:?}", s.kkt);
            assert!(
                close(s.dual_objective_value, obj, 1e-6),
                "{name}: {:?}",
                s.kkt
            );
            assert!(
                s.dual[p.num_equalities..].iter().all(|y| *y >= -1e-9),
                "{name}: {:?}",
                s.dual
            );
            let aty = p.constraint_matrix.transpose().multiply(&s.dual);
            for (j, r) in s.reduced_costs.iter().enumerate() {
                assert!(
                    close(*r, p.objective[j] - aty[j], 1e-6),
                    "{name}: reduced cost {j}"
                );
            }
        }
    }

    #[test]
    fn highs_settles_a_problem_without_columns_by_its_rows() {
        for (rhs, status) in [
            (0.0, SolveStatus::Optimal),
            (1.0, SolveStatus::PrimalInfeasible),
        ] {
            let p = LpProblem {
                objective: vec![],
                objective_offset: 7.0,
                constraint_matrix: SparseMatrix::from_triplets(1, 0, vec![]),
                rhs: vec![rhs],
                num_equalities: 0,
                lower: vec![],
                upper: vec![],
            };
            assert_eq!(
                solve(&p, &HighsParams::default()).status,
                status,
                "0 >= {rhs}"
            );
        }
    }

    #[test]
    fn highs_reports_unbounded_and_infeasible_apart_with_and_without_presolve() {
        for presolve in [true, false] {
            let params = HighsParams {
                presolve,
                ..Default::default()
            };
            let mut unbounded = LpBuilder::new(2);
            unbounded.objective_coefficient(0, -1.0);
            unbounded
                .bounds(0, 0.0, f64::INFINITY)
                .bounds(1, 0.0, f64::INFINITY);
            unbounded.less_than(vec![(0, -1.0), (1, 1.0)], 4.0);
            assert_eq!(
                solve(&unbounded.build().0, &params).status,
                SolveStatus::DualInfeasible
            );
            // Both unbounded in `x0` and impossible in `x1`: infeasible is the answer.
            unbounded
                .greater_than(vec![(1, 1.0)], 2.0)
                .less_than(vec![(1, 1.0)], 1.0);
            assert_eq!(
                solve(&unbounded.build().0, &params).status,
                SolveStatus::PrimalInfeasible
            );
        }
    }

    /// `min x + 7` with `a x >= q` and `x >= lower`.
    fn one_row(a: f64, q: f64, lower: f64) -> LpProblem {
        LpProblem {
            objective: vec![1.0],
            objective_offset: 7.0,
            constraint_matrix: SparseMatrix {
                rows: 1,
                cols: 1,
                row_ptr: vec![0, 1],
                col_indices: vec![0],
                values: vec![a],
            },
            rhs: vec![q],
            num_equalities: 0,
            lower: vec![lower],
            upper: vec![f64::INFINITY],
        }
    }

    #[test]
    fn highs_answers_for_the_problem_it_was_given() {
        // HiGHS's defaults drop the first coefficient, take the next two bounds for infinite and
        // refuse the last problem.
        for (p, x) in [
            (one_row(1e-10, 1.0, 0.0), 1e10),
            (one_row(1.0, -1e21, -1e20), -1e20),
            (one_row(1.0, -1e20, f64::NEG_INFINITY), -1e20),
            (one_row(1e16, 1e16, 0.0), 1.0),
        ] {
            let s = solve(&p, &HighsParams::default());
            assert_eq!(s.status, SolveStatus::Optimal, "{p:?}");
            assert!(close(s.primal[0], x, 1e-6), "{p:?}: {}", s.primal[0]);
            assert!(
                close(s.objective_value, x + 7.0, 1e-6),
                "{p:?}: {}",
                s.objective_value
            );
        }
    }

    #[test]
    fn highs_gives_no_answer_for_a_problem_it_cannot_be_given() {
        let nan_cost = LpProblem {
            objective: vec![f64::NAN],
            ..one_row(1.0, 1.0, 0.0)
        };
        let short = LpProblem {
            upper: vec![],
            ..one_row(1.0, 1.0, 0.0)
        };
        for p in [
            one_row(1e-12, 1.0, 0.0),
            one_row(1.0, f64::INFINITY, 0.0),
            one_row(1.0, f64::NAN, 0.0),
            one_row(1.0, 1.0, f64::NAN),
            nan_cost,
            short,
        ] {
            let s = solve(&p, &HighsParams::default());
            assert_eq!(s.status, SolveStatus::NumericalError, "{p:?}");
            assert!(s.objective_value.is_nan(), "{p:?}");
        }
    }

    #[test]
    fn highs_stops_at_its_time_limit() {
        let params = HighsParams {
            time_limit_millis: Some(0),
            ..Default::default()
        };
        let (_, d) = lp_fixtures()
            .into_iter()
            .find(|(n, _)| n == "random-feasible-8")
            .unwrap();
        let s = solve(&problem(&d), &params);
        assert_eq!(s.status, SolveStatus::TimeLimit);
        assert!(s.objective_value.is_nan());
    }
}
