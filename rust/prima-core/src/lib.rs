//! Prima's core in Rust: the LP model, sparse matrix, MPS reader and KKT checks.
//!
//! A port of the Scala `prima-core`, held to the same answers by the fixtures in `../fixtures`:
//! every fixture the Scala side exports is read here and checked against what Scala computed.

pub mod kkt;
pub mod mps;
pub mod problem;
pub mod sparse;

pub use kkt::{KktError, evaluate};
pub use problem::{LpBuilder, LpProblem};
pub use sparse::SparseMatrix;
