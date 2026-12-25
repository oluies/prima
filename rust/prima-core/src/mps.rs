//! A reader for the linear-programming subset of MPS, with the Scala reader's conventions.
//!
//! A silently different convention does not produce a parse error -- it produces a different
//! LP that solves cleanly to the wrong answer -- so every choice the Scala `MpsReader` makes is
//! made here the same way, and `tests/conformance.rs` checks the result against what Scala
//! parsed from the same files:
//!
//! - Tokens are whitespace-separated, not read from fixed columns.
//! - The first `N` row is the objective; later `N` rows are free rows and are dropped.
//! - An `RHS` entry on the objective row is negated to give the objective constant.
//! - `MI` sets only the lower bound to minus infinity.
//! - A negative `UP` on a column still at its implicit lower bound of zero also moves the
//!   lower bound to minus infinity, or the domain would be empty.
//! - `OBJSENSE MAX` is refused rather than solved with the wrong sign.

use std::collections::{HashMap, HashSet};
use std::fmt;

use crate::problem::{LpBuilder, LpProblem, RowExpansion};

#[derive(Debug, Clone, PartialEq)]
pub struct MpsError(pub String);

impl fmt::Display for MpsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for MpsError {}

/// A problem read from MPS, with its names kept for diagnosis.
#[derive(Debug, Clone)]
pub struct MpsInstance {
    pub name: String,
    pub problem: LpProblem,
    pub translation: Vec<RowExpansion>,
    pub row_names: Vec<String>,
    pub column_names: Vec<String>,
    pub integer_columns: HashSet<usize>,
}

impl MpsInstance {
    pub fn is_mixed_integer(&self) -> bool {
        !self.integer_columns.is_empty()
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Sense {
    Less,
    Greater,
    Equal,
}

struct RowSpec {
    name: String,
    sense: Sense,
    rhs: f64,
    range: Option<f64>,
    entries: Vec<(usize, f64)>,
}

struct ColSpec {
    name: String,
    lower: f64,
    upper: f64,
    objective: f64,
    is_integer: bool,
    // Whether a bound set the lower bound, rather than it still being the implicit zero.
    lower_explicit: bool,
}

fn err<T>(message: String) -> Result<T, MpsError> {
    Err(MpsError(message))
}

/// Whether `token` is written as a plain decimal number: an optional sign, digits with an
/// optional point, and an optional exponent. The same grammar as Scala's `isPlainDecimal` and
/// C++'s `IsPlainDecimal`, and deliberately not `str::parse::<f64>`, which also reads `inf` and
/// `NAN`: a BOUNDS line uses this to tell an ignored value from a column name, and the three
/// readers have to agree on it.
fn is_plain_decimal(token: &str) -> bool {
    let b = token.as_bytes();
    let n = b.len();
    let mut i = 0;
    let digits = |i: &mut usize| {
        let start = *i;
        while *i < n && b[*i].is_ascii_digit() {
            *i += 1;
        }
        *i - start
    };
    if i < n && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let mut mantissa = digits(&mut i);
    if i < n && b[i] == b'.' {
        i += 1;
        mantissa += digits(&mut i);
    }
    if mantissa == 0 {
        return false;
    }
    if i == n {
        return true;
    }
    if b[i] != b'e' && b[i] != b'E' {
        return false;
    }
    i += 1;
    if i < n && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    digits(&mut i) > 0 && i == n
}

fn parse_number(token: &str, line: &str) -> Result<f64, MpsError> {
    token
        .parse::<f64>()
        .map_err(|_| MpsError(format!("'{token}' is not a number, in: '{line}'")))
}

/// Split trailing tokens into (name, value) pairs.
fn pairs<'a>(
    fields: &[&'a str],
    line: &str,
    section: &str,
) -> Result<Vec<(&'a str, f64)>, MpsError> {
    if !fields.len().is_multiple_of(2) {
        return err(format!("{section} entry has an unpaired field: '{line}'"));
    }
    fields
        .chunks(2)
        .map(|p| Ok((p[0], parse_number(p[1], line)?)))
        .collect()
}

/// The set name on an RHS or RANGES line is optional; the payload is pairs, so an odd count
/// carries one.
fn drop_set_name<'a, 'b>(tokens: &'b [&'a str]) -> &'b [&'a str] {
    if tokens.len() % 2 == 1 {
        &tokens[1..]
    } else {
        tokens
    }
}

fn check_obj_sense(token: &str) -> Result<(), MpsError> {
    if token.to_uppercase().starts_with("MAX") {
        return err("OBJSENSE MAX is not supported; the solver minimises".into());
    }
    Ok(())
}

pub fn from_str(content: &str, fallback_name: &str) -> Result<MpsInstance, MpsError> {
    from_lines(content.lines(), fallback_name)
}

pub fn from_lines<'a, I>(lines: I, fallback_name: &str) -> Result<MpsInstance, MpsError>
where
    I: IntoIterator<Item = &'a str>,
{
    let mut problem_name = fallback_name.to_string();
    let mut objective_name = String::new();
    let mut obj_constant = 0.0;
    let mut section = String::new();
    let mut integer_block = false;

    let mut rows: Vec<RowSpec> = Vec::new();
    let mut row_index: HashMap<String, usize> = HashMap::new();
    let mut cols: Vec<ColSpec> = Vec::new();
    let mut col_index: HashMap<String, usize> = HashMap::new();
    let mut free_rows: HashSet<String> = HashSet::new();

    for raw in lines {
        let line = raw.replace('\t', " ");
        if line.trim().is_empty() || line.starts_with('*') {
            continue;
        }
        let is_header = !line.starts_with(' ');
        let tokens: Vec<&str> = line.split_whitespace().collect();

        if is_header {
            section = tokens[0].to_uppercase();
            match section.as_str() {
                "NAME" => {
                    if tokens.len() > 1 {
                        problem_name = tokens[1].to_string();
                    }
                }
                "OBJSENSE" if tokens.len() > 1 => {
                    check_obj_sense(tokens[1])?;
                }
                _ => {}
            }
            continue;
        }

        // `None` for a row the data can name but that carries nothing: a free row, or the
        // objective. An unknown row is an error.
        let require_row = |name: &str, context: &str| -> Result<Option<usize>, MpsError> {
            if free_rows.contains(name) || name == objective_name {
                Ok(None)
            } else {
                match row_index.get(name) {
                    Some(&i) => Ok(Some(i)),
                    None => err(format!("{context} refers to unknown row '{name}'")),
                }
            }
        };

        match section.as_str() {
            "ROWS" => {
                if tokens.len() < 2 {
                    return err(format!("malformed ROWS entry: '{line}'"));
                }
                let name = tokens[1].to_string();
                let sense = match tokens[0].to_uppercase().as_str() {
                    "N" => {
                        if objective_name.is_empty() {
                            objective_name = name
                        } else {
                            free_rows.insert(name);
                        }
                        continue;
                    }
                    "L" => Sense::Less,
                    "G" => Sense::Greater,
                    "E" => Sense::Equal,
                    other => return err(format!("unknown row type '{other}' for row '{name}'")),
                };
                // A repeated name replaces the earlier row in place, as a map update does.
                let spec = RowSpec {
                    name: name.clone(),
                    sense,
                    rhs: 0.0,
                    range: None,
                    entries: Vec::new(),
                };
                match row_index.get(&name) {
                    Some(&i) => rows[i] = spec,
                    None => {
                        row_index.insert(name, rows.len());
                        rows.push(spec);
                    }
                }
            }
            "COLUMNS" => {
                if tokens.contains(&"'MARKER'") {
                    if tokens.iter().any(|t| t.eq_ignore_ascii_case("'INTORG'")) {
                        integer_block = true;
                    } else if tokens.iter().any(|t| t.eq_ignore_ascii_case("'INTEND'")) {
                        integer_block = false;
                    }
                    continue;
                }
                if tokens.len() < 3 {
                    return err(format!("malformed COLUMNS entry: '{line}'"));
                }
                let c = *col_index.entry(tokens[0].to_string()).or_insert_with(|| {
                    cols.push(ColSpec {
                        name: tokens[0].to_string(),
                        lower: 0.0,
                        upper: f64::INFINITY,
                        objective: 0.0,
                        is_integer: false,
                        lower_explicit: false,
                    });
                    cols.len() - 1
                });
                if integer_block {
                    cols[c].is_integer = true;
                }
                for (row_name, value) in pairs(&tokens[1..], &line, "COLUMNS")? {
                    if row_name == objective_name {
                        cols[c].objective += value;
                    } else if !free_rows.contains(row_name)
                        && let Some(r) = require_row(row_name, "COLUMNS")?
                    {
                        rows[r].entries.push((c, value));
                    }
                }
            }
            "RHS" => {
                for (row_name, value) in pairs(drop_set_name(&tokens), &line, "RHS")? {
                    if row_name == objective_name {
                        obj_constant = -value;
                    } else if !free_rows.contains(row_name)
                        && let Some(r) = require_row(row_name, "RHS")?
                    {
                        rows[r].rhs = value;
                    }
                }
            }
            "RANGES" => {
                for (row_name, value) in pairs(drop_set_name(&tokens), &line, "RANGES")? {
                    if let Some(r) = require_row(row_name, "RANGES")? {
                        rows[r].range = Some(value);
                    }
                }
            }
            "BOUNDS" => {
                if tokens.len() < 2 {
                    return err(format!("malformed BOUNDS entry: '{line}'"));
                }
                let kind = tokens[0].to_uppercase();
                // The column's field depends on the kind and the field count, as in Scala's
                // reader (see the note there): a kind that takes a value has the column just
                // before it; a valueless kind has it third of four or second of two, and of
                // three it is the last field when that names a column and is not a number.
                // Membership alone misplaced `MI BND 7 0` with a column called "0".
                let valueless = matches!(kind.as_str(), "FR" | "MI" | "PL" | "BV");
                let candidates: Vec<&str> = if !valueless {
                    if tokens.len() < 3 {
                        return err(format!("BOUNDS entry has no value: '{line}'"));
                    }
                    vec![tokens[tokens.len() - 2]]
                } else {
                    match tokens.len() {
                        2 => vec![tokens[1]],
                        3 if col_index.contains_key(tokens[2]) && !is_plain_decimal(tokens[2]) => {
                            vec![tokens[2]]
                        }
                        3 => vec![tokens[1], tokens[2]],
                        _ => vec![tokens[2]],
                    }
                };
                let Some(&col_name) = candidates.iter().find(|t| col_index.contains_key(**t))
                else {
                    return err(format!(
                        "BOUNDS names no column declared in COLUMNS (tried {}) in: '{line}'",
                        candidates.join(", ")
                    ));
                };
                if tokens.len() > 4 {
                    return err(format!(
                        "BOUNDS entry carries more fields than one bound uses: '{line}'"
                    ));
                }
                let c = col_index[col_name];
                let value = || parse_number(tokens[tokens.len() - 1], &line);
                let col = &mut cols[c];
                match kind.as_str() {
                    "UP" => {
                        let v = value()?;
                        col.upper = v;
                        if v < 0.0 && !col.lower_explicit {
                            col.lower = f64::NEG_INFINITY;
                        }
                    }
                    "LO" => {
                        col.lower = value()?;
                        col.lower_explicit = true;
                    }
                    "FX" => {
                        let v = value()?;
                        col.lower = v;
                        col.upper = v;
                        col.lower_explicit = true;
                    }
                    "FR" => {
                        col.lower = f64::NEG_INFINITY;
                        col.upper = f64::INFINITY;
                        col.lower_explicit = true;
                    }
                    "MI" => {
                        col.lower = f64::NEG_INFINITY;
                        col.lower_explicit = true;
                    }
                    "PL" => col.upper = f64::INFINITY,
                    "BV" => {
                        col.lower = 0.0;
                        col.upper = 1.0;
                        col.is_integer = true;
                        col.lower_explicit = true;
                    }
                    "LI" => {
                        col.lower = value()?;
                        col.is_integer = true;
                        col.lower_explicit = true;
                    }
                    "UI" => {
                        col.upper = value()?;
                        col.is_integer = true;
                    }
                    other => return err(format!("unknown bound type '{other}' on '{col_name}'")),
                }
            }
            "OBJSENSE" => check_obj_sense(tokens[0])?,
            "ENDATA" | "" => {}
            other => return err(format!("unexpected data in section '{other}'")),
        }
    }

    if objective_name.is_empty() {
        return err("no objective row (an N row) was declared".into());
    }
    build(problem_name, obj_constant, rows, cols)
}

/// A row's sense, right-hand side and optional range as two-sided bounds. For `G` a range
/// extends upwards, for `L` downwards, and for `E` its sign decides the direction.
fn bracket(r: &RowSpec) -> (f64, f64) {
    match r.range {
        None => match r.sense {
            Sense::Less => (f64::NEG_INFINITY, r.rhs),
            Sense::Greater => (r.rhs, f64::INFINITY),
            Sense::Equal => (r.rhs, r.rhs),
        },
        Some(range) => {
            let width = range.abs();
            match r.sense {
                Sense::Greater => (r.rhs, r.rhs + width),
                Sense::Less => (r.rhs - width, r.rhs),
                Sense::Equal => {
                    if range >= 0.0 {
                        (r.rhs, r.rhs + width)
                    } else {
                        (r.rhs - width, r.rhs)
                    }
                }
            }
        }
    }
}

/// The first column of a row whose coefficient is not finite, or whose coefficients, listed
/// more than once, sum to a value that is not. Summed in the order `SparseMatrix::from_triplets`
/// will sum them (a stable sort by column keeps the order they were listed in), which panics
/// on such a sum; the reader reports it.
fn column_not_finite(entries: &[(usize, f64)]) -> Option<usize> {
    let mut sorted = entries.to_vec();
    sorted.sort_by_key(|&(c, _)| c);
    let mut k = 0;
    while k < sorted.len() {
        let (c, mut sum) = sorted[k];
        let mut j = k + 1;
        while j < sorted.len() && sorted[j].0 == c {
            sum += sorted[j].1;
            j += 1;
        }
        if !sum.is_finite() {
            return Some(c);
        }
        k = j;
    }
    None
}

fn build(
    name: String,
    objective_constant: f64,
    rows: Vec<RowSpec>,
    cols: Vec<ColSpec>,
) -> Result<MpsInstance, MpsError> {
    // A token past the double range reads as an infinity, as `str::parse` and Java read it,
    // and `NaN` is a token too. An infinite bound is a bound left open. Anywhere else a value
    // that is not finite is refused here, by name, in the three readers alike; the builder
    // would panic on some and pass others on to the solver.
    if !objective_constant.is_finite() {
        return err("the objective's constant is not finite".into());
    }
    let mut builder = LpBuilder::new(cols.len());
    builder.objective_offset(objective_constant);
    for (i, c) in cols.iter().enumerate() {
        if !c.objective.is_finite() {
            return err(format!(
                "column '{}' has an objective coefficient that is not finite",
                c.name
            ));
        }
        builder.objective_coefficient(i, c.objective);
        if c.lower > c.upper {
            return err(format!(
                "column '{}' has empty bounds [{}, {}]",
                c.name, c.lower, c.upper
            ));
        }
        if c.lower.is_nan()
            || c.upper.is_nan()
            || c.lower == f64::INFINITY
            || c.upper == f64::NEG_INFINITY
        {
            return err(format!(
                "column '{}' has a bound that is not finite where it has to be: [{}, {}]",
                c.name, c.lower, c.upper
            ));
        }
        builder.bounds(i, c.lower, c.upper);
    }
    for r in &rows {
        if !r.rhs.is_finite() {
            return err(format!(
                "row '{}' has a right-hand side that is not finite",
                r.name
            ));
        }
        if r.range.is_some_and(f64::is_nan) {
            return err(format!("row '{}' has a range that is not finite", r.name));
        }
        if let Some(c) = column_not_finite(&r.entries) {
            return err(format!(
                "row '{}' has a coefficient on column '{}' that is not finite",
                r.name, cols[c].name
            ));
        }
        let (lo, hi) = bracket(r);
        builder.constraint(r.entries.clone(), lo, hi);
    }
    let (problem, translation) = builder.build();
    Ok(MpsInstance {
        name,
        problem,
        translation,
        row_names: rows.iter().map(|r| r.name.clone()).collect(),
        column_names: cols.iter().map(|c| c.name.clone()).collect(),
        integer_columns: cols
            .iter()
            .enumerate()
            .filter(|(_, c)| c.is_integer)
            .map(|(i, _)| i)
            .collect(),
    })
}

/// Proofs for [Kani](https://model-checking.github.io/kani/), run with `cargo kani`.
#[cfg(kani)]
mod proofs {
    use super::*;

    const LENGTH: usize = 6;

    /// For every ASCII token of up to `LENGTH` bytes, `is_plain_decimal` reads nothing out of
    /// bounds, and a token it accepts is made of digits, signs, a point and an exponent letter
    /// only, with at least one digit. So `inf`, `nan` and a column name such as `e1` are never
    /// taken for numbers, whatever their case.
    #[kani::proof]
    #[kani::unwind(8)]
    fn a_plain_decimal_is_made_of_number_characters() {
        let bytes: [u8; LENGTH] = kani::any();
        let len: usize = kani::any_where(|n| *n <= LENGTH);
        kani::assume(bytes[..len].iter().all(|b| b.is_ascii()));
        let token = std::str::from_utf8(&bytes[..len]).unwrap();
        if is_plain_decimal(token) {
            let mut digits = 0;
            for b in &bytes[..len] {
                assert!(b.is_ascii_digit() || matches!(b, b'+' | b'-' | b'.' | b'e' | b'E'));
                if b.is_ascii_digit() {
                    digits += 1;
                }
            }
            assert!(digits > 0);
            assert!(bytes[0].is_ascii_digit() || matches!(bytes[0], b'+' | b'-' | b'.'));
        }
    }

    /// Digits, with or without a sign before them, are always accepted. A sign alone is not a
    /// number, so at least one digit has to follow it.
    #[kani::proof]
    #[kani::unwind(8)]
    fn digits_are_a_plain_decimal() {
        let bytes: [u8; LENGTH] = kani::any();
        let len: usize = kani::any_where(|n| *n >= 1 && *n <= LENGTH);
        let signed = matches!(bytes[0], b'+' | b'-');
        let first_digit = usize::from(signed);
        kani::assume(first_digit < len);
        kani::assume(bytes[first_digit..len].iter().all(|b| b.is_ascii_digit()));
        kani::cover!(signed);
        assert!(is_plain_decimal(
            std::str::from_utf8(&bytes[..len]).unwrap()
        ));
    }
}
