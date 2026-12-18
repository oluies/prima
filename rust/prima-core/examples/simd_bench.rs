//! How much the SIMD kernels buy, on this machine.
//!
//!     cargo run --release --example simd_bench
//!
//! Two measurements, because the Scala notes show they can disagree: the reductions on their
//! own, and a whole solve, where a reordered sum can change the iteration count.

use std::hint::black_box;
use std::time::Instant;

use prima_core::kernels::{F64Kernels, Kernels, SimdKernels};
use prima_core::{LpBuilder, PdhgParams, pdhg};

fn values(n: usize, seed: u64) -> Vec<f64> {
    let mut s = seed;
    (0..n)
        .map(|_| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        })
        .collect()
}

fn time_reductions(k: &dyn Kernels, x: &[f64], y: &[f64]) -> f64 {
    let reps = 400;
    let start = Instant::now();
    let mut acc = 0.0;
    for _ in 0..reps {
        acc += k.dot(black_box(x), black_box(y));
        acc += k.squared_norm(black_box(x));
    }
    black_box(acc);
    start.elapsed().as_secs_f64() * 1e6 / reps as f64
}

/// A random feasible LP: `rows` inequality rows with `per_row` nonzeros over `cols` columns.
fn random_lp(rows: usize, cols: usize, per_row: usize) -> prima_core::LpProblem {
    let mut b = LpBuilder::new(cols);
    let costs = values(cols, 7);
    let x0: Vec<f64> = values(cols, 8).iter().map(|v| v + 0.5).collect();
    for (j, c) in costs.iter().enumerate() {
        b.bounds(j, 0.0, 2.0);
        b.objective_coefficient(j, *c);
    }
    let coef = values(rows * per_row, 9);
    let pick = values(rows * per_row, 10);
    for r in 0..rows {
        let mut row: Vec<(usize, f64)> = (0..per_row)
            .map(|k| {
                let j = ((pick[r * per_row + k] + 0.5) * cols as f64) as usize % cols;
                (j, coef[r * per_row + k])
            })
            .collect();
        row.sort_by_key(|e| e.0);
        row.dedup_by_key(|e| e.0);
        let activity: f64 = row.iter().map(|&(j, a)| a * x0[j]).sum();
        b.less_than(row, activity + 0.5);
    }
    b.build().0
}

fn main() {
    let n = 1_000_000;
    let (x, y) = (values(n, 1), values(n, 2));
    println!("dot + squared_norm on {n} doubles, microseconds per pair:");
    let base = time_reductions(&F64Kernels, &x, &y);
    println!("  scalar   {base:8.1}");
    for (name, k) in [
        ("simd-2", &SimdKernels::<2> as &dyn Kernels),
        ("simd-4", &SimdKernels::<4>),
        ("simd-8", &SimdKernels::<8>),
    ] {
        let t = time_reductions(k, &x, &y);
        println!("  {name}   {t:8.1}   {:.2}x", base / t);
    }

    let problem = random_lp(4_000, 8_000, 12);
    let params = PdhgParams {
        eps_abs: 1e-6,
        eps_rel: 1e-6,
        max_iterations: 50_000,
        ..Default::default()
    };
    println!("\nwhole solve, 4,000 x 8,000, 12 nonzeros a row, 1e-6:");
    let mut base_ms = 0.0;
    for (name, k) in [
        ("scalar", &F64Kernels as &dyn Kernels),
        ("simd-2", &SimdKernels::<2>),
        ("simd-4", &SimdKernels::<4>),
        ("simd-8", &SimdKernels::<8>),
    ] {
        let start = Instant::now();
        let s = pdhg::solve_on(&problem, &params, k, None, &|| false);
        let ms = start.elapsed().as_secs_f64() * 1e3;
        if name == "scalar" {
            base_ms = ms;
        }
        println!(
            "  {name:7} {:?} {:6} iterations {:8.1} ms   {:.2}x   objective {:.10}",
            s.status,
            s.iterations,
            ms,
            base_ms / ms,
            s.objective_value
        );
    }
}
