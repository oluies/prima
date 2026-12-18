//! The modelling layer, ported from the Scala `prima-model`: named variables, linear
//! expressions, constraints, and duals read back in the caller's own rows.
//!
//! ```
//! use prima_core::model::{Model, Linear};
//! use prima_core::{PdhgParams, pdhg};
//!
//! let mut m = Model::new("dispatch");
//! let coal = m.variable("coal", 0.0, 100.0);
//! let gas = m.variable("gas", 0.0, 50.0);
//! let load = m.subject_to("load", (coal + gas).equals(120.0));
//! m.minimise(coal * 30.0 + gas * 60.0);
//!
//! let params = PdhgParams { eps_abs: 1e-9, eps_rel: 1e-9, ..Default::default() };
//! let answer = m.solve(|p| pdhg::solve(p, &params));
//! assert!((answer.value(coal) - 100.0).abs() < 1e-6);
//! assert!((answer.dual(load) - 60.0).abs() < 1e-6); // gas is the marginal unit
//! ```
//!
//! A model never names its solver: [`Model::solve`] takes any function from an [`LpProblem`]
//! to an [`LpSolution`], as the Scala layer takes an `LpSolver`. It compiles to exactly the
//! problem the Scala `Model.compile` builds -- terms collapsed in the order written, zeros
//! dropped, a maximisation negated -- so the two are held to the same fixtures.
//!
//! Rust cannot make `<=` return a constraint, so the comparisons are methods: [`Linear::le`],
//! [`Linear::ge`], [`Linear::equals`] and [`Linear::between`], each taking a number or another
//! expression. Misuse that the Scala layer rejects with `require` -- a variable from another
//! model, an empty range, a NaN bound, a variable created after the model was compiled --
//! panics here with the same message.

use std::collections::HashMap;
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::pdhg::{LpSolution, SolveStatus};
use crate::problem::{LpBuilder, LpProblem, RowExpansion, original_duals};

/// Each model's identity, so a handle from one cannot be used in another.
static NEXT_MODEL: AtomicU64 = AtomicU64::new(1);

/// A decision variable: a handle on a column of the model that made it.
///
/// Identity is the handle's own: two variables with the same name are two variables.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Var {
    model: u64,
    column: usize,
}

/// A handle on a row, for reading its dual back.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ConstraintRef {
    model: u64,
    row: usize,
}

/// A weighted sum of variables plus a constant. Terms are kept as written, duplicates
/// included, and collapsed when the model compiles, so building a long row is linear.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Expr {
    terms: Vec<(Var, f64)>,
    constant: f64,
}

impl Expr {
    /// A constant on its own.
    pub fn constant(value: f64) -> Self {
        Expr {
            terms: Vec::new(),
            constant: value,
        }
    }

    /// The sum of many linear things in one pass, as the Scala `Linear.sum`.
    pub fn sum<L: Into<Expr>>(parts: impl IntoIterator<Item = L>) -> Expr {
        let mut out = Expr::default();
        for part in parts {
            let e = part.into();
            out.terms.extend(e.terms);
            out.constant += e.constant;
        }
        out
    }

    pub fn constant_term(&self) -> f64 {
        self.constant
    }

    fn scaled(mut self, by: f64) -> Expr {
        for (_, c) in &mut self.terms {
            *c *= by;
        }
        self.constant *= by;
        self
    }

    /// The expression without its constant, and that constant.
    fn split(self) -> (Expr, f64) {
        let c = self.constant;
        (
            Expr {
                terms: self.terms,
                constant: 0.0,
            },
            c,
        )
    }
}

impl From<Var> for Expr {
    fn from(v: Var) -> Expr {
        Expr {
            terms: vec![(v, 1.0)],
            constant: 0.0,
        }
    }
}

impl From<f64> for Expr {
    fn from(value: f64) -> Expr {
        Expr::constant(value)
    }
}

/// `lower <= a'x <= upper`, the constant already moved to the bounds.
#[derive(Clone, Debug, PartialEq)]
pub struct Constraint {
    expression: Expr,
    lower: f64,
    upper: f64,
}

impl Constraint {
    /// # Panics
    /// On a NaN bound, an empty range, or a row unbounded on both sides, as the Scala
    /// `Constraint` refuses them.
    fn new(expression: Expr, lower: f64, upper: f64) -> Self {
        assert!(
            !lower.is_nan() && !upper.is_nan(),
            "constraint bounds must be numbers, got [{lower}, {upper}]"
        );
        assert!(
            lower <= upper,
            "constraint has an empty range [{lower}, {upper}]"
        );
        assert!(
            !(lower == f64::NEG_INFINITY && upper == f64::INFINITY),
            "constraint is unbounded on both sides and would have no effect"
        );
        Constraint {
            expression,
            lower,
            upper,
        }
    }

    pub fn is_equality(&self) -> bool {
        self.lower == self.upper
    }

    pub fn lower(&self) -> f64 {
        self.lower
    }

    pub fn upper(&self) -> f64 {
        self.upper
    }
}

/// What a variable and an expression can both do: the comparisons that make constraints.
///
/// Each moves `self - other`'s constant `c` to the bound as `0.0 - c`, not `-c`: the two
/// differ only for a zero constant, where `-c` is `-0.0` and the Scala layer's `bound - c` is
/// `+0.0`, and the sign of a zero right-hand side is a bit the fixtures compare.
pub trait Linear: Into<Expr> + Sized {
    /// `self <= bound`, any constant folded into the bound.
    fn le(self, bound: impl Into<Expr>) -> Constraint {
        let (body, c) = (self.into() - bound.into()).split();
        Constraint::new(body, f64::NEG_INFINITY, 0.0 - c)
    }

    /// `self >= bound`.
    fn ge(self, bound: impl Into<Expr>) -> Constraint {
        let (body, c) = (self.into() - bound.into()).split();
        Constraint::new(body, 0.0 - c, f64::INFINITY)
    }

    /// `self == value`, as a constraint. Named so it cannot be mistaken for `PartialEq`.
    fn equals(self, value: impl Into<Expr>) -> Constraint {
        let (body, c) = (self.into() - value.into()).split();
        Constraint::new(body, 0.0 - c, 0.0 - c)
    }

    /// `lower <= self <= upper`, kept as one row so its dual comes back as one number.
    fn between(self, lower: f64, upper: f64) -> Constraint {
        let (body, c) = self.into().split();
        Constraint::new(body, lower - c, upper - c)
    }
}

impl Linear for Var {}
impl Linear for Expr {}

// -- arithmetic -------------------------------------------------------------------------------
//
// The Scala operators, for every pairing of variable, expression and number that reads
// naturally: `x + y`, `x * 3.0`, `3.0 * x`, `e - 1.0`, `-x`. Subtraction is addition of the
// negation, as there.

macro_rules! linear_ops {
    ($lhs:ty) => {
        impl<R: Into<Expr>> Add<R> for $lhs {
            type Output = Expr;
            fn add(self, rhs: R) -> Expr {
                let (mut a, b): (Expr, Expr) = (self.into(), rhs.into());
                a.terms.extend(b.terms);
                a.constant += b.constant;
                a
            }
        }
        impl<R: Into<Expr>> Sub<R> for $lhs {
            type Output = Expr;
            fn sub(self, rhs: R) -> Expr {
                let b: Expr = rhs.into();
                self + b.scaled(-1.0)
            }
        }
        impl Mul<f64> for $lhs {
            type Output = Expr;
            fn mul(self, by: f64) -> Expr {
                Expr::from(self).scaled(by)
            }
        }
        impl Mul<$lhs> for f64 {
            type Output = Expr;
            fn mul(self, e: $lhs) -> Expr {
                Expr::from(e).scaled(self)
            }
        }
        impl Div<f64> for $lhs {
            type Output = Expr;
            /// # Panics
            /// On a zero divisor, as the Scala layer refuses one.
            fn div(self, divisor: f64) -> Expr {
                assert!(divisor != 0.0, "cannot divide a linear expression by zero");
                Expr::from(self).scaled(1.0 / divisor)
            }
        }
        impl Neg for $lhs {
            type Output = Expr;
            fn neg(self) -> Expr {
                Expr::from(self).scaled(-1.0)
            }
        }
    };
}

linear_ops!(Var);
linear_ops!(Expr);

/// Which way the objective goes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sense {
    Minimise,
    Maximise,
}

struct Column {
    name: String,
    lower: f64,
    upper: f64,
}

/// A linear program written in its own terms.
pub struct Model {
    id: u64,
    name: String,
    columns: Vec<Column>,
    constraints: Vec<(String, Constraint)>,
    objective: Expr,
    sense: Sense,
}

impl Model {
    pub fn new(name: impl Into<String>) -> Self {
        Model {
            id: NEXT_MODEL.fetch_add(1, Ordering::Relaxed),
            name: name.into(),
            columns: Vec::new(),
            constraints: Vec::new(),
            objective: Expr::default(),
            sense: Sense::Minimise,
        }
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn num_variables(&self) -> usize {
        self.columns.len()
    }

    pub fn num_constraints(&self) -> usize {
        self.constraints.len()
    }

    /// A variable in `[lower, upper]`; either may be infinite.
    ///
    /// # Panics
    /// On a NaN bound or an empty interval.
    pub fn variable(&mut self, name: impl Into<String>, lower: f64, upper: f64) -> Var {
        let name = name.into();
        assert!(
            !lower.is_nan() && !upper.is_nan(),
            "variable {name} has a bound that is not a number"
        );
        assert!(
            lower <= upper,
            "variable {name} has an empty bound interval [{lower}, {upper}]"
        );
        self.columns.push(Column { name, lower, upper });
        Var {
            model: self.id,
            column: self.columns.len() - 1,
        }
    }

    /// A variable bounded below at zero, which is what most of them are.
    pub fn nonnegative(&mut self, name: impl Into<String>) -> Var {
        self.variable(name, 0.0, f64::INFINITY)
    }

    /// A variable with no bounds -- a phase angle, a net flow.
    pub fn free(&mut self, name: impl Into<String>) -> Var {
        self.variable(name, f64::NEG_INFINITY, f64::INFINITY)
    }

    /// The name a variable was given.
    pub fn name_of(&self, v: Var) -> &str {
        self.own(v, "the variable");
        &self.columns[v.column].name
    }

    fn own(&self, v: Var, what: &str) {
        assert!(
            v.model == self.id,
            "{what} uses a variable that belongs to a different model"
        );
    }

    pub fn subject_to(&mut self, name: impl Into<String>, constraint: Constraint) -> ConstraintRef {
        let name = name.into();
        for (v, _) in &constraint.expression.terms {
            self.own(*v, &format!("constraint {name}"));
        }
        self.constraints.push((name, constraint));
        ConstraintRef {
            model: self.id,
            row: self.constraints.len() - 1,
        }
    }

    pub fn minimise(&mut self, objective: impl Into<Expr>) -> &mut Self {
        self.set_objective(objective.into(), Sense::Minimise)
    }

    pub fn maximise(&mut self, objective: impl Into<Expr>) -> &mut Self {
        self.set_objective(objective.into(), Sense::Maximise)
    }

    fn set_objective(&mut self, objective: Expr, sense: Sense) -> &mut Self {
        for (v, _) in &objective.terms {
            self.own(*v, "the objective");
        }
        self.objective = objective;
        self.sense = sense;
        self
    }

    /// Freeze the model into the standard form a solver takes. A snapshot: the model may keep
    /// growing, and a solution taken from this does not see what was added later.
    pub fn compile(&self) -> CompiledModel {
        let mut b = LpBuilder::new(self.columns.len());
        for (j, c) in self.columns.iter().enumerate() {
            b.bounds(j, c.lower, c.upper);
        }
        let direction = if self.sense == Sense::Maximise {
            -1.0
        } else {
            1.0
        };
        for (column, c) in collapse(&self.objective.terms) {
            b.objective_coefficient(column, direction * c);
        }
        b.objective_offset(direction * self.objective.constant);
        for (_, c) in &self.constraints {
            b.constraint(collapse(&c.expression.terms), c.lower, c.upper);
        }
        let (problem, expansions) = b.build();
        CompiledModel {
            model: self.id,
            name: self.name.clone(),
            problem,
            expansions,
            sense: self.sense,
            constraint_names: self.constraints.iter().map(|(n, _)| n.clone()).collect(),
        }
    }

    /// Compile and solve with whatever `solver` is.
    pub fn solve(&self, solver: impl FnOnce(&LpProblem) -> LpSolution) -> Solution {
        let compiled = self.compile();
        let solution = solver(&compiled.problem);
        compiled.interpret(solution)
    }
}

/// Duplicate terms summed in the order first written, and exact zeros dropped, as the Scala
/// `collapse` does: two compilations of one model give identical matrices.
fn collapse(terms: &[(Var, f64)]) -> Vec<(usize, f64)> {
    let mut order: Vec<(usize, f64)> = Vec::new();
    let mut at: HashMap<usize, usize> = HashMap::new();
    for &(v, c) in terms {
        match at.get(&v.column) {
            Some(&i) => order[i].1 += c,
            None => {
                at.insert(v.column, order.len());
                order.push((v.column, c));
            }
        }
    }
    order.retain(|&(_, c)| c != 0.0);
    order
}

/// A model frozen into standard form, and what is needed to read a solution back.
pub struct CompiledModel {
    model: u64,
    name: String,
    problem: LpProblem,
    expansions: Vec<RowExpansion>,
    sense: Sense,
    constraint_names: Vec<String>,
}

impl CompiledModel {
    pub fn problem(&self) -> &LpProblem {
        &self.problem
    }

    /// Interpret a solution obtained elsewhere.
    ///
    /// # Panics
    /// If the solution is not for this problem.
    pub fn interpret(&self, solution: LpSolution) -> Solution {
        assert!(
            solution.primal.len() == self.problem.num_variables(),
            "solution has {} variables, this model has {}",
            solution.primal.len(),
            self.problem.num_variables()
        );
        assert!(
            solution.dual.len() == self.problem.num_constraints(),
            "solution has {} duals, this model compiled to {} rows",
            solution.dual.len(),
            self.problem.num_constraints()
        );
        // A maximisation was solved negated, so everything carrying the objective's sign
        // comes back the other way.
        let flip = if self.sense == Sense::Maximise {
            -1.0
        } else {
            1.0
        };
        let duals = original_duals(&self.expansions, &solution.dual)
            .into_iter()
            .map(|d| flip * d)
            .collect();
        let reduced_costs = solution.reduced_costs.iter().map(|r| flip * r).collect();
        Solution {
            model: self.model,
            name: self.name.clone(),
            status: solution.status,
            objective_value: flip * solution.objective_value,
            primal: solution.primal.clone(),
            duals,
            reduced_costs,
            constraint_names: self.constraint_names.clone(),
            underlying: solution,
        }
    }
}

/// A solution, in the model's own terms.
pub struct Solution {
    model: u64,
    name: String,
    pub status: SolveStatus,
    pub objective_value: f64,
    primal: Vec<f64>,
    duals: Vec<f64>,
    reduced_costs: Vec<f64>,
    constraint_names: Vec<String>,
    /// The solver's own report: iterations, residuals, timings.
    pub underlying: LpSolution,
}

impl Solution {
    pub fn is_optimal(&self) -> bool {
        self.status == SolveStatus::Optimal
    }

    /// Ownership is not enough on its own: a variable added after the model was compiled
    /// belongs to it and still has no column here.
    fn within(&self, index: usize, size: usize, what: &str) -> usize {
        assert!(
            index < size,
            "no {what} {index} in this solution: it was created after the model was \
             compiled, which took a snapshot of {size}"
        );
        index
    }

    fn own(&self, model: u64, what: &str) {
        assert!(
            model == self.model,
            "{what} belongs to a different model than {}",
            self.name
        );
    }

    pub fn value(&self, v: Var) -> f64 {
        self.own(v.model, "the variable");
        self.primal[self.within(v.column, self.primal.len(), "column")]
    }

    /// The multiplier on a row, in the orientation it was written in. May be NaN for a
    /// backend that does not report duals.
    pub fn dual(&self, c: ConstraintRef) -> f64 {
        self.own(c.model, "the constraint");
        self.duals[self.within(c.row, self.duals.len(), "row")]
    }

    pub fn reduced_cost(&self, v: Var) -> f64 {
        self.own(v.model, "the variable");
        self.reduced_costs[self.within(v.column, self.reduced_costs.len(), "column")]
    }

    /// Every variable's value, in the order the variables were created.
    pub fn primal(&self) -> &[f64] {
        &self.primal
    }

    /// Every constraint's dual, in the order the constraints were added: one per constraint,
    /// a range row's included, whatever standard form made of it.
    pub fn duals(&self) -> &[f64] {
        &self.duals
    }

    /// Every variable's reduced cost, in the order the variables were created.
    pub fn reduced_costs(&self) -> &[f64] {
        &self.reduced_costs
    }

    /// The name a constraint was added with.
    pub fn constraint_name(&self, c: ConstraintRef) -> &str {
        self.own(c.model, "the constraint");
        &self.constraint_names[self.within(c.row, self.constraint_names.len(), "row")]
    }
}

impl std::ops::Index<Var> for Solution {
    type Output = f64;
    fn index(&self, v: Var) -> &f64 {
        self.own(v.model, "the variable");
        &self.primal[self.within(v.column, self.primal.len(), "column")]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn duplicates_collapse_in_order_and_zeros_drop() {
        let mut m = Model::new("m");
        let (x, y, z) = (m.free("x"), m.free("y"), m.free("z"));
        let e = x * 2.0 + y + x * 3.0 + z - z;
        assert_eq!(collapse(&e.terms), vec![(x.column, 5.0), (y.column, 1.0)]);
    }

    #[test]
    fn constants_move_to_the_bounds() {
        let mut m = Model::new("m");
        let x = m.nonnegative("x");
        let c = (x + 4.0).le(10.0);
        assert_eq!((c.lower(), c.upper()), (f64::NEG_INFINITY, 6.0));
        let r = (x - 1.0).between(0.0, 3.0);
        assert_eq!((r.lower(), r.upper()), (1.0, 4.0));
        let e = x.equals(x * 0.5 + 2.0);
        assert!(e.is_equality());
        assert_eq!(e.upper(), 2.0);
    }

    #[test]
    #[should_panic(expected = "belongs to a different model")]
    fn a_variable_from_another_model_is_refused() {
        let mut a = Model::new("a");
        let mut b = Model::new("b");
        let x = a.nonnegative("x");
        b.nonnegative("y");
        b.subject_to("bad", x.le(1.0));
    }

    #[test]
    #[should_panic(expected = "created after the model was compiled")]
    fn a_variable_added_after_compiling_has_no_value() {
        let mut m = Model::new("m");
        let x = m.variable("x", 0.0, 1.0);
        m.minimise(x);
        let s = m.solve(|p| crate::pdhg::solve(p, &Default::default()));
        let late = m.nonnegative("late");
        s.value(late);
    }

    #[test]
    #[should_panic(expected = "empty range")]
    fn an_empty_range_is_refused() {
        let mut m = Model::new("m");
        let x = m.nonnegative("x");
        x.between(2.0, 1.0);
    }
}
