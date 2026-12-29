//! Prima's core in Rust: the LP model, sparse matrix, MPS reader, KKT checks, scaling,
//! infeasibility certificates, the restarted PDHG solver on float64 or float32 kernels,
//! mixed-precision solves, presolve with postsolve, and branch-and-bound for mixed-integer
//! problems.
//!
//! A port of the Scala `prima-core`, held to the same answers by the fixtures in `../fixtures`:
//! every fixture the Scala side exports is read here and checked against what Scala computed.

pub mod certificates;
mod clock;
mod halpern;
#[cfg(feature = "highs")]
pub mod highs;
pub mod kernels;
pub mod kkt;
pub mod milp;
pub mod mixed_precision;
pub mod model;
pub mod mps;
pub mod pdhg;
pub mod presolve;
pub mod problem;
pub mod reproducible;
pub mod scaling;
pub mod sparse;
mod spectral_norm;

pub use kkt::{KktError, evaluate};
pub use milp::{BnbParams, MilpSolution, MilpStatus};
pub use pdhg::{LpSolution, PdhgMethod, PdhgParams, SolveStatus, WarmStart, solve};
pub use presolve::{PresolveResult, presolve};
pub use problem::{LpBuilder, LpProblem};
pub use sparse::SparseMatrix;

/// The crate README's examples, compiled and run as doctests, so the page crates.io shows
/// cannot drift from the API it describes.
#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
