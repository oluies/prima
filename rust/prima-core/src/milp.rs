//! Branch-and-bound over the PDHG relaxation, ported from the Scala `BranchAndBound`.
//!
//! The bound each node reports is a first-order method's, accurate only to its convergence
//! tolerance, so the search differs from the textbook one in two ways, both kept from Scala:
//!
//! - **Pruning needs a margin.** A node is pruned only when its bound beats the incumbent by
//!   more than `pruning_safety_factor` times that node's own duality gap, both after solving
//!   and, against the parent's margin-corrected bound, before.
//! - **An inconclusive relaxation proves nothing.** Its objective is no bound and its point is
//!   no incumbent. It is branched under the bound it inherited, and its children can settle it.
//!   Where its point is integral it is split at the value of its widest integer column. With every
//!   integer column fixed it is given up: its bound goes into the answer's, and an answer it could
//!   still improve on is `Feasible`, not `Optimal`.
//! - **A relaxation that takes long is presolved.** Fixing integer columns can leave one much
//!   harder than its parent's, and taking the fixed columns out most often settles it. That gives
//!   up the warm start, so it is the second try, once the first has had twice the root's
//!   iterations.
//!
//! The search branches on the most fractional integer column. It dives until there is an
//! incumbent, taking the child the relaxation's value is nearer to, and then takes the open node
//! with the lowest bound. Each child is warm-started from its parent. Every step follows the Scala
//! one in order and in its arithmetic (Java `min`, `max` and `round` included), so on the same
//! problem the two explore the same nodes and return the same bits; `tests/conformance.rs` holds
//! them to that.

use crate::clock::Instant;

use crate::pdhg::{self, LpSolution, PdhgParams, SolveStatus, WarmStart};
use crate::presolve::presolve;
use crate::problem::LpProblem;
use crate::reproducible::{java_round, max, min};
use crate::scaling;

/// How a mixed-integer solve ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MilpStatus {
    /// An optimal solution, proven within the gap tolerances.
    Optimal,
    /// A feasible integer solution, but the gap was not closed before a limit.
    Feasible,
    /// No integer solution exists.
    Infeasible,
    /// The relaxation is unbounded: the integer problem is unbounded or infeasible.
    Unbounded,
    /// A limit was reached with no integer solution found.
    NoSolutionFound,
}

impl MilpStatus {
    /// The name the Scala enum gives it, which the fixtures record.
    pub fn name(&self) -> &'static str {
        match self {
            MilpStatus::Optimal => "Optimal",
            MilpStatus::Feasible => "Feasible",
            MilpStatus::Infeasible => "Infeasible",
            MilpStatus::Unbounded => "Unbounded",
            MilpStatus::NoSolutionFound => "NoSolutionFound",
        }
    }

    pub fn is_conclusive(&self) -> bool {
        matches!(
            self,
            MilpStatus::Optimal | MilpStatus::Infeasible | MilpStatus::Unbounded
        )
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct MilpSolution {
    pub status: MilpStatus,
    /// The incumbent, integer coordinates snapped to whole numbers; empty when none was found.
    pub primal: Vec<f64>,
    /// `c . x + offset` at `primal`; `+inf` when there is no incumbent.
    pub objective_value: f64,
    /// The best proven bound: no integer solution has an objective below it, to within the
    /// tolerances of the relaxations. It covers the nodes not explored and those given up.
    pub best_bound: f64,
    pub nodes_explored: usize,
    /// Nodes given up without a proof that they hold nothing better than `primal`: the
    /// relaxation ended without a conclusive status and every integer column was fixed.
    /// Non-zero rules out `Optimal`.
    pub unproven_nodes: usize,
    pub solve_time_millis: u64,
}

impl MilpSolution {
    pub fn gap(&self) -> f64 {
        (self.objective_value - self.best_bound).abs()
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct BnbParams {
    /// Tolerances for each node's relaxation.
    pub lp: PdhgParams,
    /// How far from a whole number an integer column may sit and still count as integral.
    pub integrality_tolerance: f64,
    pub gap_abs: f64,
    pub gap_rel: f64,
    /// Multiple of a node's own duality gap subtracted from its bound before it may prune.
    pub pruning_safety_factor: f64,
    pub max_nodes: usize,
    /// Wall clock for the whole search, passed down into each relaxation as well, so one node
    /// that stops converging cannot overrun it.
    pub time_limit_millis: Option<u64>,
    /// Start each child from its parent's solution.
    pub warm_start: bool,
}

impl Default for BnbParams {
    fn default() -> Self {
        BnbParams {
            lp: PdhgParams::default(),
            integrality_tolerance: 1e-6,
            gap_abs: 1e-6,
            gap_rel: 1e-6,
            pruning_safety_factor: 10.0,
            max_nodes: 100_000,
            time_limit_millis: None,
            warm_start: true,
        }
    }
}

/// How many numbers the open nodes may hold, at a node's rows and columns each, while the search
/// still picks among them: a few hundred megabytes. Past it the search dives.
const OPEN_ENTRIES: usize = 10_000_000;

/// A node's first try gets this many times the iterations of the root, and never less than
/// [`LEAST_PATIENCE`].
const PATIENCE: usize = 2;
const LEAST_PATIENCE: usize = 10_000;

struct Node {
    lower: Vec<f64>,
    upper: Vec<f64>,
    /// The parent's bound less its margin, or what the parent was given if that says more;
    /// `-inf` when nothing is known.
    safe_bound: f64,
    warm: Option<WarmStart>,
}

/// Solve `problem` with the columns in `integers` constrained to whole numbers. Binary
/// variables are integer columns with bounds `[0, 1]`.
///
/// # Panics
/// On an integer column out of range.
pub fn solve(problem: &LpProblem, integers: &[usize], params: &BnbParams) -> MilpSolution {
    let n = problem.num_variables();
    for &j in integers {
        assert!(j < n, "integer column {j} is out of range [0, {n})");
    }
    let started = Instant::now();
    let elapsed = || started.elapsed().as_millis() as u64;
    let plan = scaling::plan(problem, &params.lp.scaling);

    // The relaxation's parameters with what is left of the search's clock folded in; never
    // looser than a limit already on `params.lp`, and never `Some(0)`.
    let node_lp = || match params.time_limit_millis {
        None => params.lp.clone(),
        Some(limit) => {
            let left = limit as i128 - elapsed() as i128;
            let cap = params
                .lp
                .time_limit_millis
                .map_or(left, |l| left.min(l as i128));
            PdhgParams {
                time_limit_millis: Some(cap.max(1) as u64),
                ..params.lp.clone()
            }
        }
    };

    if integers.is_empty() {
        let root = pdhg::solve_planned(problem, &node_lp(), &plan, None);
        let status = match root.status {
            SolveStatus::Optimal => MilpStatus::Optimal,
            SolveStatus::PrimalInfeasible => MilpStatus::Infeasible,
            SolveStatus::DualInfeasible => MilpStatus::Unbounded,
            _ => MilpStatus::NoSolutionFound,
        };
        let solved = status == MilpStatus::Optimal;
        return MilpSolution {
            status,
            primal: if solved { root.primal } else { Vec::new() },
            objective_value: if solved {
                root.objective_value
            } else {
                f64::INFINITY
            },
            best_bound: if solved {
                root.objective_value
            } else {
                f64::NEG_INFINITY
            },
            nodes_explored: 1,
            unproven_nodes: usize::from(!is_conclusive(root.status)),
            solve_time_millis: elapsed(),
        };
    }

    let mut ordered = integers.to_vec();
    ordered.sort_unstable();
    ordered.dedup();

    // One problem for every node: only its box changes, so the plan's matrix is its matrix.
    let mut sub = problem.clone();
    // Appended to and, in a dive, taken from the end.
    let mut open = vec![Node {
        lower: problem.lower.clone(),
        upper: problem.upper.clone(),
        safe_bound: f64::NEG_INFINITY,
        warm: None,
    }];
    let mut incumbent: Vec<f64> = Vec::new();
    let mut incumbent_value = f64::INFINITY;
    let mut nodes = 0usize;
    // The bounds of the nodes given up.
    let mut abandoned: Vec<f64> = Vec::new();
    let mut root_unbounded = false;
    // The iterations of the root's relaxation, once it has settled.
    let mut root_iterations = usize::MAX / PATIENCE;
    let out_of_time = || params.time_limit_millis.is_some_and(|l| elapsed() > l);

    while !open.is_empty() && nodes < params.max_nodes && !out_of_time() {
        let dive =
            incumbent.is_empty() || open.len() * (n + problem.num_constraints()) > OPEN_ENTRIES;
        let node = open.remove(next_of(&open, dive));
        // A negation, so a NaN bound is solved rather than skipped.
        if skips_before_solving(node.safe_bound, incumbent_value, !incumbent.is_empty()) {
            continue;
        }
        sub.lower.clone_from(&node.lower);
        sub.upper.clone_from(&node.upper);
        let warm = if params.warm_start {
            node.warm.as_ref()
        } else {
            None
        };
        let all = node_lp();
        let patience = (PATIENCE * root_iterations).max(LEAST_PATIENCE);
        let first_try = PdhgParams {
            max_iterations: all.max_iterations.min(patience),
            ..all.clone()
        };
        let relaxation = match pdhg::solve_planned(&sub, &first_try, &plan, warm) {
            first
                if matches!(
                    first.status,
                    SolveStatus::IterationLimit | SolveStatus::NumericalError
                ) =>
            {
                let presolved = presolve(&sub);
                if presolved.proven_status().is_some() {
                    nodes += 1;
                    continue;
                }
                // With nothing taken out, a try that had every iteration and no start would only
                // be repeated.
                if presolved.stats.total() == 0 && patience >= all.max_iterations && warm.is_none()
                {
                    first
                } else {
                    let second = presolved.restore(&pdhg::solve(presolved.reduced(), &node_lp()));
                    if is_conclusive(second.status) {
                        second
                    } else {
                        first
                    }
                }
            }
            first => first,
        };
        nodes += 1;
        if nodes == 1 && is_conclusive(relaxation.status) {
            root_iterations = relaxation.iterations;
        }

        match relaxation.status {
            SolveStatus::PrimalInfeasible => {}
            SolveStatus::DualInfeasible => {
                // Unbounded at the root says the MILP is unbounded or infeasible; deeper it is a
                // certificate that passed a tolerance test on a bounded formulation, so counted.
                if nodes == 1 {
                    root_unbounded = true;
                } else {
                    abandoned.push(node.safe_bound);
                }
            }
            status => {
                let conclusive = is_conclusive(status);
                let bound = relaxation.objective_value;
                let slack = params.pruning_safety_factor
                    * max(relaxation.kkt.absolute_gap().abs(), params.lp.eps_abs);
                // Or what this node was given, if that says more. A child's box is inside both.
                let safe = max(node.safe_bound, safe_bound_of(conclusive, bound, slack));
                let prunable = conclusive && !incumbent.is_empty() && safe >= incumbent_value;
                if !prunable {
                    match most_fractional(
                        &relaxation.primal,
                        &ordered,
                        params.integrality_tolerance,
                    ) {
                        None if conclusive => {
                            // The incumbent's value is the objective at the snapped point, not
                            // the relaxation's.
                            let snapped = snap(&relaxation.primal, &ordered);
                            let value = problem.primal_objective(&snapped);
                            if value < incumbent_value {
                                incumbent_value = value;
                                incumbent = snapped;
                            }
                        }
                        // Integral but unconverged: not a verified point. Smaller boxes may be
                        // easier; with none to be had the node is given up.
                        None => match widest(&node.lower, &node.upper, &ordered)
                            .map(|j| (j, java_round(relaxation.primal[j])))
                        {
                            Some((j, value))
                                if value >= node.lower[j] && value <= node.upper[j] =>
                            {
                                let mut part = |lo: f64, hi: f64| {
                                    let (mut lower, mut upper) =
                                        (node.lower.clone(), node.upper.clone());
                                    lower[j] = lo;
                                    upper[j] = hi;
                                    open.push(Node {
                                        lower,
                                        upper,
                                        safe_bound: safe,
                                        warm: None,
                                    });
                                };
                                // A fractional bound can leave no whole number on its side.
                                if value - 1.0 >= node.lower[j] {
                                    part(node.lower[j], value - 1.0);
                                }
                                if value + 1.0 <= node.upper[j] {
                                    part(value + 1.0, node.upper[j]);
                                }
                                part(value, value);
                            }
                            _ => abandoned.push(safe),
                        },
                        Some(j) => {
                            let value = relaxation.primal[j];
                            let floor = value.floor();
                            let ceil = value.ceil();
                            let warm = if params.warm_start {
                                warm_start_of(&relaxation)
                            } else {
                                None
                            };
                            let above = (ceil <= node.upper[j]).then(|| {
                                let mut lower = node.lower.clone();
                                lower[j] = max(lower[j], ceil);
                                Node {
                                    lower,
                                    upper: node.upper.clone(),
                                    safe_bound: safe,
                                    warm: warm.clone(),
                                }
                            });
                            let below = (floor >= node.lower[j]).then(|| {
                                let mut upper = node.upper;
                                upper[j] = min(upper[j], floor);
                                Node {
                                    lower: node.lower,
                                    upper,
                                    safe_bound: safe,
                                    warm,
                                }
                            });
                            // The side the value is nearer to goes last, where a dive takes it
                            // first.
                            if value - floor > 0.5 {
                                open.extend(below);
                                open.extend(above);
                            } else {
                                open.extend(above);
                                open.extend(below);
                            }
                        }
                    }
                }
            }
        }
    }

    // The best a subtree not explored, or given up, could still deliver, with Java's NaN handling.
    let bound = (open.iter().map(|n| n.safe_bound))
        .chain(abandoned.iter().copied())
        .fold(incumbent_value, min);
    let unproven = (abandoned.iter())
        .filter(|&&b| !skips_before_solving(b, incumbent_value, !incumbent.is_empty()))
        .count();
    let status = if root_unbounded {
        MilpStatus::Unbounded
    } else if incumbent.is_empty() && open.is_empty() && unproven == 0 {
        MilpStatus::Infeasible
    } else if incumbent.is_empty() {
        MilpStatus::NoSolutionFound
    } else if unproven > 0 {
        MilpStatus::Feasible
    } else if open.is_empty() || closed(incumbent_value, bound, params) {
        MilpStatus::Optimal
    } else {
        MilpStatus::Feasible
    };
    MilpSolution {
        status,
        best_bound: bound,
        primal: incumbent,
        objective_value: incumbent_value,
        nodes_explored: nodes,
        unproven_nodes: unproven,
        solve_time_millis: elapsed(),
    }
}

/// Which open node is next: the last in a dive, else the one with the lowest bound, the latest of
/// equals.
fn next_of(open: &[Node], dive: bool) -> usize {
    let last = open.len() - 1;
    let mut best = last;
    if !dive {
        for i in (0..last).rev() {
            if open[i].safe_bound < open[best].safe_bound {
                best = i;
            }
        }
    }
    best
}

/// The integer column with the most room, the first of equals, or `None` if all are fixed.
fn widest(lower: &[f64], upper: &[f64], integers: &[usize]) -> Option<usize> {
    let mut best = None;
    let mut room = 0.0;
    for &j in integers {
        let r = upper[j] - lower[j];
        if r >= 1.0 && r > room {
            best = Some(j);
            room = r;
        }
    }
    best
}

fn is_conclusive(s: SolveStatus) -> bool {
    matches!(
        s,
        SolveStatus::Optimal | SolveStatus::PrimalInfeasible | SolveStatus::DualInfeasible
    )
}

/// Whether a node can be discarded unsolved. `>=` is false for NaN, so a bound that is not a
/// number is solved rather than skipped.
fn skips_before_solving(safe_bound: f64, incumbent: f64, have_incumbent: bool) -> bool {
    have_incumbent && safe_bound >= incumbent
}

/// The bound a node's children may prune against: `-inf`, "nothing known", unless the
/// relaxation was conclusive and the margin-corrected bound is finite.
fn safe_bound_of(conclusive: bool, bound: f64, slack: f64) -> f64 {
    let candidate = bound - slack;
    if conclusive && candidate.is_finite() {
        candidate
    } else {
        f64::NEG_INFINITY
    }
}

/// The Scala `Try(Pdhg.WarmStart(relaxation)).toOption`: declined, not a panic, when a vector
/// is not finite -- a `NumericalError` node can yield a branching column with a poisoned dual.
fn warm_start_of(s: &LpSolution) -> Option<WarmStart> {
    let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
    (finite(&s.primal) && finite(&s.dual)).then(|| WarmStart::from_solution(s))
}

fn closed(incumbent: f64, bound: f64, params: &BnbParams) -> bool {
    let absolute = (incumbent - bound).abs();
    absolute <= params.gap_abs || absolute <= params.gap_rel * max(1.0, incumbent.abs())
}

/// The integer column furthest from a whole number, first in column order on a tie.
fn most_fractional(x: &[f64], integers: &[usize], tolerance: f64) -> Option<usize> {
    let mut best = None;
    let mut worst_gap = tolerance;
    for &j in integers {
        let gap = (x[j] - java_round(x[j])).abs();
        if gap > worst_gap {
            worst_gap = gap;
            best = Some(j);
        }
    }
    best
}

fn snap(x: &[f64], integers: &[usize]) -> Vec<f64> {
    let mut out = x.to_vec();
    for &j in integers {
        out[j] = java_round(out[j]);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_nan_bound_is_never_a_licence_to_skip_a_node() {
        assert!(!skips_before_solving(f64::NAN, 1.0, true));
        assert!(skips_before_solving(2.0, 1.0, true));
        assert!(!skips_before_solving(2.0, 1.0, false));
    }

    #[test]
    fn a_bound_that_cannot_be_computed_becomes_negative_infinity() {
        assert_eq!(safe_bound_of(true, f64::NAN, 1.0), f64::NEG_INFINITY);
        assert_eq!(safe_bound_of(true, 1.0, f64::NAN), f64::NEG_INFINITY);
        assert_eq!(safe_bound_of(false, 1.0, 0.5), f64::NEG_INFINITY);
        assert_eq!(safe_bound_of(true, 1.0, 0.5), 0.5);
    }

    #[test]
    fn a_warm_start_from_an_unusable_solution_is_declined() {
        let mut s = pdhg::solve(
            &LpProblem {
                objective: vec![1.0],
                objective_offset: 0.0,
                constraint_matrix: crate::SparseMatrix::from_triplets(1, 1, vec![(0, 0, 1.0)]),
                rhs: vec![0.0],
                num_equalities: 0,
                lower: vec![0.0],
                upper: vec![1.0],
            },
            &PdhgParams::default(),
        );
        assert!(warm_start_of(&s).is_some());
        s.dual[0] = f64::NAN;
        assert!(warm_start_of(&s).is_none());
    }

    #[test]
    fn an_out_of_range_integer_column_is_rejected() {
        let p = LpProblem {
            objective: vec![1.0],
            objective_offset: 0.0,
            constraint_matrix: crate::SparseMatrix::from_triplets(0, 1, vec![]),
            rhs: vec![],
            num_equalities: 0,
            lower: vec![0.0],
            upper: vec![1.0],
        };
        let r = std::panic::catch_unwind(|| solve(&p, &[0, 7], &BnbParams::default()));
        assert!(r.is_err());
    }
}
