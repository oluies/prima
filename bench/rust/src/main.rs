//! `prima-bench FILE.mps ROUNDS` times the solve; `prima-bench FILE.mps --json` writes the problem in
//! the form of `fixtures/lp`, for the implementations without an MPS reader.

use prima_lp::{LpProblem, PdhgParams};

fn json(p: &LpProblem) -> String {
    // `{:?}` is the shortest decimal that reads back as the same double.
    let floats = |v: &[f64]| {
        let one = |x: &f64| if x.is_finite() { format!("{x:?}") } else { "null".into() };
        v.iter().map(one).collect::<Vec<_>>().join(",")
    };
    let a = &p.constraint_matrix;
    format!(
        "{{\"rows\":{},\"cols\":{},\"num_equalities\":{},\"objective\":[{}],\"objective_offset\":{:?},\
         \"rhs\":[{}],\"lower\":[{}],\"upper\":[{}],\"row_ptr\":{:?},\"col_indices\":{:?},\"values\":[{}]}}",
        a.rows,
        a.cols,
        p.num_equalities,
        floats(&p.objective),
        p.objective_offset,
        floats(&p.rhs),
        floats(&p.lower),
        floats(&p.upper),
        a.row_ptr,
        a.col_indices,
        floats(&a.values)
    )
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).expect("the MPS file");
    let p = prima_lp::mps::from_str(&text, "bench").expect("an MPS model").problem;
    if args[2] == "--json" {
        println!("{}", json(&p));
        return;
    }
    let params = PdhgParams { max_iterations: 30_000, ..Default::default() };
    for _ in 0..args[2].parse().expect("a number of rounds") {
        let start = std::time::Instant::now();
        let s = prima_lp::solve(&p, &params);
        let ms = start.elapsed().as_secs_f64() * 1e3;
        println!("{} {} {} {} {ms:.1}", s.status.name(), s.iterations, s.restarts, s.objective_value.to_bits());
    }
}
