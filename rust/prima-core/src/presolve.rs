//! Presolve and postsolve with duals, ported from the Scala `Presolve`.
//!
//! Four exact reductions, applied in passes until nothing changes: a column whose bounds
//! coincide is fixed; a row with no live entries either holds outright or proves the problem
//! infeasible; a row with one live entry becomes a bound on that column; a column in no live row
//! is set by its cost alone. Each is logged so `restore` can map a solution of the reduced
//! problem back to the original, duals included -- undoing them newest first, so the rows that
//! caused a column to be fixed are priced after that column's reduced cost is known.

use crate::kkt;
use crate::pdhg::{self, LpSolution, PdhgParams, SolveStatus};
use crate::problem::{LpBuilder, LpProblem};
// Java's min and max, NaN and signed zeros included, as the Scala presolve uses them.
use crate::reproducible::{max, min};
use crate::sparse::SparseMatrix;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Undo {
    FixedColumn {
        index: usize,
        value: f64,
    },
    EmptyColumn {
        index: usize,
        value: f64,
        reduced_cost: f64,
    },
    EmptyRow {
        index: usize,
    },
    SingletonRow {
        index: usize,
        column: usize,
        coefficient: f64,
        bound: f64,
    },
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Stats {
    pub fixed_columns: usize,
    pub empty_columns: usize,
    pub empty_rows: usize,
    pub singleton_rows: usize,
}

impl Stats {
    pub fn total(&self) -> usize {
        self.fixed_columns + self.empty_columns + self.empty_rows + self.singleton_rows
    }
}

pub struct PresolveResult {
    pub original: LpProblem,
    reduced: Option<LpProblem>,
    pub stats: Stats,
    /// In the order the reductions were made; `restore` walks it backwards.
    undo: Vec<Undo>,
    column_map: Vec<usize>,
    row_map: Vec<usize>,
    pub proven_infeasible: bool,
    /// An improving direction was removed with its column: the original is unbounded if the
    /// rest is feasible, which only the reduced solve can say.
    pub unbounded_if_feasible: bool,
    /// Each column removed because the objective runs away along it, with the sign it runs in;
    /// their sum is the recession direction a restored `DualInfeasible` reports, as in Scala.
    improving_directions: Vec<(usize, f64)>,
}

impl PresolveResult {
    pub fn proven_status(&self) -> Option<SolveStatus> {
        self.proven_infeasible
            .then_some(SolveStatus::PrimalInfeasible)
    }

    /// The problem left to solve. Its objective has the removed columns' share in its constant,
    /// unless that share is past the double range, when the constant is the original's own.
    ///
    /// # Panics
    /// When presolve already proved the status: there is nothing to solve.
    pub fn reduced(&self) -> &LpProblem {
        if let Some(status) = self.proven_status() {
            panic!(
                "presolve already established {status:?}; there is nothing to solve. Check proven_status first."
            );
        }
        self.reduced
            .as_ref()
            .expect("a reduced problem exists when no status is proven")
    }

    /// Solve the reduced problem and map the answer back, falling back to the original when the
    /// reduced solve ends at its iteration limit; as Scala's `PresolveResult.solve`, whose note
    /// gives the reason (#27). The iterations and time reported are the sum of both solves.
    ///
    /// # Panics
    /// When presolve already proved the status: there is nothing to solve.
    pub fn solve(&self, params: &PdhgParams, cancelled: &dyn Fn() -> bool) -> LpSolution {
        let first = self.restore(&pdhg::solve_with(self.reduced(), params, None, cancelled));
        if first.status != SolveStatus::IterationLimit {
            return first;
        }
        let fallback = PdhgParams {
            time_limit_millis: params
                .time_limit_millis
                .map(|t| t.saturating_sub(first.solve_time_millis)),
            ..params.clone()
        };
        let second = pdhg::solve_with(&self.original, &fallback, None, cancelled);
        let (iterations, millis) = (
            first.iterations + second.iterations,
            first.solve_time_millis + second.solve_time_millis,
        );
        // As Scala's `PresolveResult.solve`: a fallback the caller cancelled or the clock stopped
        // reports that, with the presolved point.
        let kept = if second.status.is_conclusive() {
            second
        } else if matches!(
            second.status,
            SolveStatus::Interrupted | SolveStatus::TimeLimit
        ) {
            LpSolution {
                status: second.status,
                ..first
            }
        } else {
            first
        };
        LpSolution {
            iterations,
            solve_time_millis: millis,
            ..kept
        }
    }

    /// Map a solution of the reduced problem back onto the original, duals included.
    ///
    /// # Panics
    /// When presolve already proved the status: restoring would fabricate a solution.
    pub fn restore(&self, solution: &LpSolution) -> LpSolution {
        if let Some(status) = self.proven_status() {
            panic!(
                "presolve already established {status:?}; restoring a reduced solution would fabricate one."
            );
        }
        let original = &self.original;
        let n = original.num_variables();
        let m = original.num_constraints();
        let mut primal = vec![0.0; n];
        let mut dual = vec![0.0; m];
        let mut reduced0 = vec![0.0; n];

        for (j, &target) in self.column_map.iter().enumerate() {
            primal[target] = solution.primal[j];
            reduced0[target] = solution.reduced_costs[j];
        }
        for (r, &target) in self.row_map.iter().enumerate() {
            dual[target] = solution.dual[r];
        }

        let transpose = original.constraint_matrix.transpose();
        // `cost - K_j'y` over the rows whose duals are restored so far; rows still to come in
        // the undo log hold zero and contribute nothing yet.
        let priced = |cost: f64, column: usize, dual: &[f64]| -> f64 {
            let mut rc = cost;
            for p in transpose.row_ptr[column]..transpose.row_ptr[column + 1] {
                rc -= transpose.values[p] * dual[transpose.col_indices[p]];
            }
            rc
        };
        let reduced_cost_now =
            |column: usize, dual: &[f64]| priced(original.objective[column], column, dual);

        // A `PrimalInfeasible` dual is a ray, a proof that no point satisfies the rows and the
        // bounds, and it has to stay one against the original. The reduced proof leans on the
        // bounds of the reduced problem, some of which presolve made out of singleton rows; the
        // original has those rows and not those bounds. So a singleton row is priced from the
        // ray alone -- `-K_j'y`, no cost in it -- and against the bound the reduced proof used
        // for its column, not from the reduced cost and the point, which mean nothing here.
        let ray = solution.status == SolveStatus::PrimalInfeasible;
        let (bound_below, bound_above) = self.bounds_the_reduced_solve_saw();

        for u in self.undo.iter().rev() {
            match *u {
                Undo::FixedColumn { index, value } => {
                    primal[index] = value;
                    // Now, not after the loop: the singleton rows that pinned this column come
                    // next and price themselves from it.
                    reduced0[index] = reduced_cost_now(index, &dual);
                }
                Undo::EmptyColumn {
                    index,
                    value,
                    reduced_cost,
                } => {
                    primal[index] = value;
                    reduced0[index] = reduced_cost;
                }
                Undo::EmptyRow { index } => dual[index] = 0.0,
                Undo::SingletonRow {
                    index,
                    column,
                    coefficient,
                    bound,
                } => {
                    // Priced only when it is the bound that holds the column's cost, and only
                    // with a price in the cone: a `>=` row cannot pull. A positive reduced cost
                    // is charged to the lower bound and a negative one to the upper, as
                    // `kkt::evaluate` and `certificates::primal_infeasibility` do. Not by how
                    // near the point is to the bound, which is only as near as the solve's
                    // tolerance: at 1e-7 that dropped the dual of a binding row (#80).
                    let rc = if ray {
                        priced(0.0, column, &dual)
                    } else {
                        reduced0[column]
                    };
                    let held = if rc > 0.0 {
                        bound_below[column]
                    } else {
                        bound_above[column]
                    };
                    let on_bound = (held - bound).abs() <= 1e-7 * max(1.0, bound.abs());
                    let price = if coefficient != 0.0 {
                        rc / coefficient
                    } else {
                        0.0
                    };
                    let in_cone = index < original.num_equalities || price >= 0.0;
                    // A `>=` row whose bound was beaten, by the column's own or by another
                    // row's, never held the column: pricing
                    // it would put the dual on a right-hand side other than the binding one.
                    // Left unpriced, the cost stays on the column's reduced cost.
                    let dominated = index >= original.num_equalities
                        && if coefficient > 0.0 {
                            bound < bound_below[column]
                        } else {
                            bound > bound_above[column]
                        };
                    if on_bound
                        && !dominated
                        && coefficient != 0.0
                        && !rc.is_nan()
                        && rc != 0.0
                        && in_cone
                    {
                        dual[index] = price;
                        // The cost moves to the row rather than being counted twice; a second
                        // row on the same column finds nothing left to claim.
                        // (Read from the column, not `rc`: for a ray `rc` has no cost in it.)
                        reduced0[column] -= coefficient * price;
                    } else {
                        dual[index] = 0.0;
                    }
                }
            }
        }

        let status = if self.unbounded_if_feasible && solution.status == SolveStatus::Optimal {
            SolveStatus::DualInfeasible
        } else {
            solution.status
        };
        // A `DualInfeasible` result carries its certificate in `primal`: the direction, not the
        // restored feasible point.
        if status == SolveStatus::DualInfeasible {
            if solution.status == SolveStatus::Optimal {
                // The reduced problem has an optimum, so the direction is all in the columns
                // removed as unbounded.
                primal.iter_mut().for_each(|v| *v = 0.0);
            } else {
                // The reduced solve found a direction of its own, and the kept columns hold it.
                // A removed column was fixed or sat at a finite bound: it does not move along
                // any direction, and its value, which the loop above wrote, is not part of one.
                for u in &self.undo {
                    if let Undo::FixedColumn { index, .. } | Undo::EmptyColumn { index, .. } = *u {
                        primal[index] = 0.0;
                    }
                }
            }
            // Either way the columns removed as unbounded improve the objective too, and are in
            // no row the direction could break.
            for &(column, sign) in &self.improving_directions {
                primal[column] = sign;
            }
        }
        let restored_kkt = kkt::evaluate(original, &primal, &dual);
        // An optimal point whose objective in the original is not finite is not a success, by the
        // test `pdhg` puts to its own. The other verdicts do not rest on the objective.
        let status = if status == SolveStatus::Optimal && !restored_kkt.is_finite() {
            SolveStatus::NumericalError
        } else {
            status
        };
        LpSolution {
            status,
            objective_value: original.primal_objective(&primal),
            dual_objective_value: restored_kkt.dual_objective,
            kkt: restored_kkt,
            primal,
            dual,
            reduced_costs: reduced0,
            // Unset: the step size and primal weight the reduced solve ended on are in the
            // reduced problem's scaling, and a warm start of the original must not take them.
            final_step_size: f64::NAN,
            final_primal_weight: f64::NAN,
            ..solution.clone()
        }
    }
}

impl PresolveResult {
    /// For each original column, the bounds it had in the problem the reduced solve saw: the
    /// reduced problem's for a column that survived, and on both sides the value of one that
    /// was removed.
    fn bounds_the_reduced_solve_saw(&self) -> (Vec<f64>, Vec<f64>) {
        let mut below = self.original.lower.clone();
        let mut above = self.original.upper.clone();
        if let Some(reduced) = &self.reduced {
            for (j, &target) in self.column_map.iter().enumerate() {
                below[target] = reduced.lower[j];
                above[target] = reduced.upper[j];
            }
        }
        for u in &self.undo {
            if let Undo::FixedColumn { index, value } | Undo::EmptyColumn { index, value, .. } = *u
            {
                below[index] = value;
                above[index] = value;
            }
        }
        (below, above)
    }
}

/// Reduce `problem` as far as the exact rules allow, in at most 20 passes -- the Scala default.
pub fn presolve(problem: &LpProblem) -> PresolveResult {
    presolve_with(problem, 20)
}

/// [`presolve`] with the pass limit given: passes stop once one changes nothing, or after
/// `max_passes`.
pub fn presolve_with(problem: &LpProblem, max_passes: usize) -> PresolveResult {
    let n = problem.num_variables();
    let m = problem.num_constraints();
    let matrix: &SparseMatrix = &problem.constraint_matrix;
    let transpose = matrix.transpose();

    let mut col_alive = vec![true; n];
    let mut row_alive = vec![true; m];
    let mut lower = problem.lower.clone();
    let mut upper = problem.upper.clone();
    let rhs = problem.rhs.clone();
    // Contribution of already-fixed variables, subtracted from each row's right-hand side.
    let mut fixed_shift = vec![0.0; m];
    let mut fixed_value = vec![0.0; n];

    let mut undo = Vec::new();
    let mut stats = Stats::default();
    let mut infeasible = false;
    let mut unbounded_if_feasible = false;
    let mut improving: Vec<(usize, f64)> = Vec::new();

    let row_entries = |r: usize, col_alive: &[bool]| -> Vec<(usize, f64)> {
        (matrix.row_ptr[r]..matrix.row_ptr[r + 1])
            .map(|p| (matrix.col_indices[p], matrix.values[p]))
            .filter(|&(c, _)| col_alive[c])
            .collect()
    };
    let col_entries = |c: usize, row_alive: &[bool]| -> Vec<(usize, f64)> {
        (transpose.row_ptr[c]..transpose.row_ptr[c + 1])
            .map(|p| (transpose.col_indices[p], transpose.values[p]))
            .filter(|&(r, _)| row_alive[r])
            .collect()
    };

    let mut pass = 0;
    let mut changed = true;
    while changed && pass < max_passes && !infeasible {
        changed = false;
        pass += 1;

        // Variables pinned by their own bounds carry no freedom.
        let mut c = 0;
        while c < n && !infeasible {
            if col_alive[c] && lower[c] == upper[c] && lower[c].is_finite() {
                let value = lower[c];
                let entries = col_entries(c, &row_alive);
                // Folding the column into its rows moves `a * value` to each right-hand side.
                // Where that would leave one that is not finite -- the product overflows, or
                // two of them do with opposite signs -- the column stays in the problem.
                let foldable = entries
                    .iter()
                    .all(|&(r, a)| (rhs[r] - (fixed_shift[r] + a * value)).is_finite());
                if foldable {
                    col_alive[c] = false;
                    fixed_value[c] = value;
                    stats.fixed_columns += 1;
                    undo.push(Undo::FixedColumn { index: c, value });
                    for (r, a) in entries {
                        fixed_shift[r] += a * value;
                    }
                    changed = true;
                }
            }
            c += 1;
        }

        let mut r = 0;
        while r < m && !infeasible {
            if row_alive[r] {
                let entries = row_entries(r, &col_alive);
                let adjusted = rhs[r] - fixed_shift[r];
                let is_equality = r < problem.num_equalities;
                if entries.is_empty() {
                    // Scaled, not absolute: `adjusted` carries the rounding of every fixed
                    // column in the row, which grows with the row's magnitude.
                    let magnitude = max(rhs[r].abs(), fixed_shift[r].abs());
                    let scale = if magnitude.is_finite() {
                        1e-9 * max(1.0, magnitude)
                    } else {
                        1e-9
                    };
                    let holds = if is_equality {
                        adjusted.abs() <= scale
                    } else {
                        adjusted <= scale
                    };
                    if !holds {
                        infeasible = true;
                    } else {
                        row_alive[r] = false;
                        stats.empty_rows += 1;
                        undo.push(Undo::EmptyRow { index: r });
                        changed = true;
                    }
                } else if entries.len() == 1 && (adjusted / entries[0].1).is_finite() {
                    // One entry: a bound on that variable in disguise. Unless the bound is not
                    // a number a double holds (the division overflows); then the row stays.
                    let (col, a) = entries[0];
                    let bound = adjusted / a;
                    let mut lo = lower[col];
                    let mut hi = upper[col];
                    if is_equality {
                        lo = max(lo, bound);
                        hi = min(hi, bound);
                    } else if a > 0.0 {
                        lo = max(lo, bound);
                    } else {
                        hi = min(hi, bound);
                    }
                    // Infinite operands are compared directly: scaling by a non-finite
                    // magnitude gives NaN, which would silently widen the box.
                    let contradictory = if !lo.is_finite() || !hi.is_finite() {
                        lo > hi
                    } else {
                        lo > hi + 1e-9 * max(1.0, max(lo.abs(), hi.abs()))
                    };
                    if contradictory {
                        infeasible = true;
                    } else {
                        lower[col] = lo;
                        upper[col] = max(hi, lo);
                        row_alive[r] = false;
                        stats.singleton_rows += 1;
                        undo.push(Undo::SingletonRow {
                            index: r,
                            column: col,
                            coefficient: a,
                            bound,
                        });
                        changed = true;
                    }
                }
            }
            r += 1;
        }

        // Variables in no surviving row are decided by their cost alone.
        let mut c = 0;
        while c < n && !infeasible {
            if col_alive[c] && col_entries(c, &row_alive).is_empty() {
                let cost = problem.objective[c];
                let at = if cost > 0.0 {
                    lower[c]
                } else if cost < 0.0 {
                    upper[c]
                } else if lower[c].is_finite() {
                    lower[c]
                } else if upper[c].is_finite() {
                    upper[c]
                } else {
                    0.0
                };
                col_alive[c] = false;
                stats.empty_columns += 1;
                if !at.is_finite() {
                    // The objective runs away along this column. Unbounded only if the rest is
                    // feasible, which the reduced solve settles.
                    unbounded_if_feasible = true;
                    // Down when the cost is positive (the lower bound is the infinite one).
                    improving.push((c, if cost > 0.0 { -1.0 } else { 1.0 }));
                    // Restored at zero, or at the bound nearest it: a solve that ends without
                    // a conclusion still returns a point, and that point is inside the box.
                    let value = if lower[c] > 0.0 {
                        lower[c]
                    } else if upper[c] < 0.0 {
                        upper[c]
                    } else {
                        0.0
                    };
                    undo.push(Undo::EmptyColumn {
                        index: c,
                        value,
                        reduced_cost: cost,
                    });
                } else {
                    fixed_value[c] = at;
                    undo.push(Undo::EmptyColumn {
                        index: c,
                        value: at,
                        reduced_cost: cost,
                    });
                }
                changed = true;
            }
            c += 1;
        }
    }

    if infeasible {
        return PresolveResult {
            original: problem.clone(),
            reduced: None,
            stats,
            undo: Vec::new(),
            column_map: Vec::new(),
            row_map: Vec::new(),
            proven_infeasible: true,
            unbounded_if_feasible: false,
            improving_directions: Vec::new(),
        };
    }

    // Renumber what survives, keeping a map back to the original indices.
    let column_map: Vec<usize> = (0..n).filter(|&i| col_alive[i]).collect();
    let row_map: Vec<usize> = (0..m).filter(|&i| row_alive[i]).collect();
    let mut old_to_new_col = vec![usize::MAX; n];
    for (new, &old) in column_map.iter().enumerate() {
        old_to_new_col[old] = new;
    }

    let mut builder = LpBuilder::new(column_map.len());
    // Fixed variables contribute a constant to the objective.
    let mut offset = problem.objective_offset;
    for i in 0..n {
        if !col_alive[i] {
            offset += problem.objective[i] * fixed_value[i];
        }
    }
    // Where that constant is not finite -- a product overflows, or the sum does -- it is left
    // out: the reduced problem has the same solutions without it, and with it no solve could
    // end `Optimal`. `restore` says so where the original's objective is what was asked for.
    builder.objective_offset(if offset.is_finite() {
        offset
    } else {
        problem.objective_offset
    });
    for (new, &old) in column_map.iter().enumerate() {
        builder.objective_coefficient(new, problem.objective[old]);
        builder.bounds(new, lower[old], upper[old]);
    }
    for &old in &row_map {
        let entries: Vec<(usize, f64)> = row_entries(old, &col_alive)
            .into_iter()
            .map(|(c, a)| (old_to_new_col[c], a))
            .collect();
        let value = rhs[old] - fixed_shift[old];
        if old < problem.num_equalities {
            builder.equality(entries, value);
        } else {
            builder.greater_than(entries, value);
        }
    }
    let (reduced, _) = builder.build();

    PresolveResult {
        original: problem.clone(),
        reduced: Some(reduced),
        stats,
        undo,
        column_map,
        row_map,
        proven_infeasible: false,
        unbounded_if_feasible,
        improving_directions: improving,
    }
}
