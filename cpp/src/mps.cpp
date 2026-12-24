#include "prima/mps.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace prima {

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

enum class Sense : std::uint8_t { LESS, GREATER, EQUAL };

struct RowSpec {
	std::string name;
	Sense sense = Sense::EQUAL;
	double rhs = 0.0;
	std::optional<double> range;
	std::vector<Term> entries;
};

struct ColSpec {
	std::string name;
	double lower = 0.0;
	double upper = INF;
	double objective = 0.0;
	bool is_integer = false;
	//! Whether a bound set the lower bound, rather than it still being the implicit zero.
	bool lower_explicit = false;
};

struct NamedValue {
	std::string name;
	double value = 0.0;
};

// -- characters ----------------------------------------------------------------------------------
//
// ASCII only, without <cctype> (rule 24.5.1), whose results depend on the locale.

bool IsSpace(char c) {
	return (c == ' ') || (c == '\t') || (c == '\n') || (c == '\v') || (c == '\f') || (c == '\r');
}

//! ASCII letters upper-cased by table rather than by arithmetic on character codes (rule 7.0.3).
std::string ToUpperAscii(const std::string &s) {
	const std::string lower = "abcdefghijklmnopqrstuvwxyz";
	const std::string upper = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
	std::string out = s;
	for (char &c : out) {
		const std::size_t k = lower.find(c);
		if (k != std::string::npos) {
			c = upper[k];
		}
	}
	return out;
}

bool EqualsIgnoreCase(const std::string &a, const char *b) {
	return ToUpperAscii(a) == ToUpperAscii(std::string(b));
}

//! The lines of `content`, as Rust's str::lines: split at '\n', a trailing '\r' removed, and
//! no empty line after a final newline.
std::vector<std::string> Lines(const std::string &content) {
	std::vector<std::string> lines;
	std::size_t start = 0U;
	while (start < content.size()) {
		std::size_t end = content.find('\n', start);
		const bool last = (end == std::string::npos);
		if (last) {
			end = content.size();
		}
		std::string line = content.substr(start, end - start);
		if ((!line.empty()) && (line.back() == '\r')) {
			line.pop_back();
		}
		lines.push_back(std::move(line));
		start = last ? content.size() : (end + 1U);
	}
	return lines;
}

std::vector<std::string> Tokens(const std::string &line) {
	std::vector<std::string> tokens;
	std::size_t i = 0U;
	while (i < line.size()) {
		while ((i < line.size()) && IsSpace(line[i])) {
			i += 1U;
		}
		const std::size_t start = i;
		while ((i < line.size()) && (!IsSpace(line[i]))) {
			i += 1U;
		}
		if (i > start) {
			tokens.push_back(line.substr(start, i - start));
		}
	}
	return tokens;
}

//! Whether `token` is written as a plain decimal number: an optional sign, digits with an
//! optional point, and an optional exponent. The same grammar as Scala's isPlainDecimal and
//! Rust's is_plain_decimal, and deliberately not ParseDouble, which also reads `inf` and `NAN`:
//! a BOUNDS line uses this to tell an ignored value from a column name, and the three readers
//! have to agree on it.
bool IsPlainDecimal(const std::string &token) {
	const std::size_t n = token.size();
	std::size_t i = 0U;
	if ((i < n) && ((token[i] == '+') || (token[i] == '-'))) {
		i += 1U;
	}
	std::size_t mantissa = 0U;
	while ((i < n) && (token[i] >= '0') && (token[i] <= '9')) {
		i += 1U;
		mantissa += 1U;
	}
	if ((i < n) && (token[i] == '.')) {
		i += 1U;
		while ((i < n) && (token[i] >= '0') && (token[i] <= '9')) {
			i += 1U;
			mantissa += 1U;
		}
	}
	bool plain = (mantissa > 0U);
	if (plain && (i < n)) {
		plain = (token[i] == 'e') || (token[i] == 'E');
		if (plain) {
			i += 1U;
			if ((i < n) && ((token[i] == '+') || (token[i] == '-'))) {
				i += 1U;
			}
			std::size_t exponent = 0U;
			while ((i < n) && (token[i] >= '0') && (token[i] <= '9')) {
				i += 1U;
				exponent += 1U;
			}
			plain = (exponent > 0U) && (i == n);
		}
	}
	return plain;
}

//! A number as Rust's f64::from_str reads one: an optional sign, then decimal digits with an
//! optional point and exponent, or inf, infinity or nan in any case; correctly rounded.
std::optional<double> ParseDouble(const std::string &token) {
	std::string body = token;
	bool negate = false;
	if ((!body.empty()) && ((body[0] == '+') || (body[0] == '-'))) {
		negate = (body[0] == '-');
		body.erase(0U, 1U);
	}
	if (body.empty() || (body[0] == '+') || (body[0] == '-')) {
		return std::nullopt;
	}
	// from_chars would accept nan(...), which Rust does not.
	if (body.find('(') != std::string::npos) {
		return std::nullopt;
	}
	double value = 0.0;
	const char *first = body.data();
	const char *last = first + body.size(); // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
	const std::from_chars_result parsed = std::from_chars(first, last, value, std::chars_format::general);
	if ((parsed.ec != std::errc()) || (parsed.ptr != last)) {
		return std::nullopt;
	}
	return negate ? -value : value;
}

//! A number, or an error naming the token and the line it came from.
Expected<double> ParseNumber(const std::string &token, const std::string &line) {
	const std::optional<double> v = ParseDouble(token);
	if (!v.has_value()) {
		return Expected<double>::Failure("'" + token + "' is not a number, in: '" + line + "'");
	}
	return Expected<double>::Ok(*v);
}

//! tokens[from, end) as (name, value) pairs.
Expected<std::vector<NamedValue>> Pairs(const std::vector<std::string> &tokens, std::size_t from,
                                        const std::string &line, const char *section) {
	const std::size_t count = (tokens.size() > from) ? (tokens.size() - from) : 0U;
	if ((count % 2U) != 0U) {
		return Expected<std::vector<NamedValue>>::Failure(std::string(section) + " entry has an unpaired field: '" +
		                                                  line + "'");
	}
	std::vector<NamedValue> out;
	for (std::size_t k = from; (k + 1U) < tokens.size(); k += 2U) {
		const Expected<double> v = ParseNumber(tokens[k + 1U], line);
		if (!v.HasValue()) {
			return Expected<std::vector<NamedValue>>::Failure(v.Message());
		}
		out.push_back(NamedValue {tokens[k], v.Value()});
	}
	return Expected<std::vector<NamedValue>>::Ok(std::move(out));
}

//! The set name on an RHS or RANGES line is optional; the payload is pairs, so an odd count
//! carries one. The index of the first payload token.
std::size_t PayloadStart(const std::vector<std::string> &tokens) {
	return ((tokens.size() % 2U) == 1U) ? 1U : 0U;
}

Status CheckObjSense(const std::string &token) {
	if (ToUpperAscii(token).rfind("MAX", 0U) == 0U) {
		return Status::Failure("OBJSENSE MAX is not supported; the solver minimises");
	}
	return Status::Ok();
}

//! Everything read so far.
class Reader {
public:
	explicit Reader(std::string fallback_name) : problem_name_(std::move(fallback_name)) {
	}

	Status Line(const std::string &raw);
	Expected<MpsInstance> Finish() const;

private:
	Status Header(const std::vector<std::string> &tokens);
	Status Rows(const std::vector<std::string> &tokens, const std::string &line);
	Status Columns(const std::vector<std::string> &tokens, const std::string &line);
	Status Rhs(const std::vector<std::string> &tokens, const std::string &line);
	Status Ranges(const std::vector<std::string> &tokens, const std::string &line);
	Status Bounds(const std::vector<std::string> &tokens, const std::string &line);
	//! The index of a row the data names; nothing for a row that carries nothing (a free row,
	//! or the objective); an error for an unknown row.
	Status RequireRow(const std::string &name, const char *context, std::optional<std::size_t> &index) const;

	std::string problem_name_;
	std::string objective_name_;
	double obj_constant_ = 0.0;
	std::string section_;
	bool integer_block_ = false;
	std::vector<RowSpec> rows_;
	std::unordered_map<std::string, std::size_t> row_index_;
	std::vector<ColSpec> cols_;
	std::unordered_map<std::string, std::size_t> col_index_;
	std::unordered_set<std::string> free_rows_;
};

Status Reader::Line(const std::string &raw) {
	std::string line = raw;
	for (char &c : line) {
		if (c == '\t') {
			c = ' ';
		}
	}
	const std::vector<std::string> tokens = Tokens(line);
	if (tokens.empty() || (line[0] == '*')) {
		return Status::Ok();
	}
	if (line[0] != ' ') {
		return Header(tokens);
	}
	if (section_ == "ROWS") {
		return Rows(tokens, line);
	}
	if (section_ == "COLUMNS") {
		return Columns(tokens, line);
	}
	if (section_ == "RHS") {
		return Rhs(tokens, line);
	}
	if (section_ == "RANGES") {
		return Ranges(tokens, line);
	}
	if (section_ == "BOUNDS") {
		return Bounds(tokens, line);
	}
	if (section_ == "OBJSENSE") {
		return CheckObjSense(tokens[0]);
	}
	if ((section_ == "ENDATA") || section_.empty()) {
		return Status::Ok();
	}
	return Status::Failure("unexpected data in section '" + section_ + "'");
}

Status Reader::Header(const std::vector<std::string> &tokens) {
	section_ = ToUpperAscii(tokens[0]);
	if ((section_ == "NAME") && (tokens.size() > 1U)) {
		problem_name_ = tokens[1];
	} else if ((section_ == "OBJSENSE") && (tokens.size() > 1U)) {
		return CheckObjSense(tokens[1]);
	} else {
		// Any other header only changes the section.
	}
	return Status::Ok();
}

Status Reader::RequireRow(const std::string &name, const char *context, std::optional<std::size_t> &index) const {
	index = std::nullopt;
	if ((free_rows_.count(name) > 0U) || (name == objective_name_)) {
		return Status::Ok();
	}
	const auto found = row_index_.find(name);
	if (found == row_index_.end()) {
		return Status::Failure(std::string(context) + " refers to unknown row '" + name + "'");
	}
	index = found->second;
	return Status::Ok();
}

Status Reader::Rows(const std::vector<std::string> &tokens, const std::string &line) {
	if (tokens.size() < 2U) {
		return Status::Failure("malformed ROWS entry: '" + line + "'");
	}
	const std::string &name = tokens[1];
	const std::string kind = ToUpperAscii(tokens[0]);
	Sense sense = Sense::EQUAL;
	if (kind == "N") {
		if (objective_name_.empty()) {
			objective_name_ = name;
		} else {
			static_cast<void>(free_rows_.insert(name));
		}
		return Status::Ok();
	}
	if (kind == "L") {
		sense = Sense::LESS;
	} else if (kind == "G") {
		sense = Sense::GREATER;
	} else if (kind == "E") {
		sense = Sense::EQUAL;
	} else {
		return Status::Failure("unknown row type '" + kind + "' for row '" + name + "'");
	}
	RowSpec spec;
	spec.name = name;
	spec.sense = sense;
	// A repeated name replaces the earlier row in place, as a map update does.
	const auto found = row_index_.find(name);
	if (found != row_index_.end()) {
		rows_[found->second] = std::move(spec);
	} else {
		row_index_[name] = rows_.size();
		rows_.push_back(std::move(spec));
	}
	return Status::Ok();
}

Status Reader::Columns(const std::vector<std::string> &tokens, const std::string &line) {
	bool marker = false;
	for (const std::string &t : tokens) {
		if (t == "'MARKER'") {
			marker = true;
		}
	}
	if (marker) {
		bool intorg = false;
		bool intend = false;
		for (const std::string &t : tokens) {
			intorg = intorg || EqualsIgnoreCase(t, "'INTORG'");
			intend = intend || EqualsIgnoreCase(t, "'INTEND'");
		}
		if (intorg) {
			integer_block_ = true;
		} else if (intend) {
			integer_block_ = false;
		} else {
			// Some other marker: ignored.
		}
		return Status::Ok();
	}
	if (tokens.size() < 3U) {
		return Status::Failure("malformed COLUMNS entry: '" + line + "'");
	}
	std::size_t c = 0U;
	const auto found = col_index_.find(tokens[0]);
	if (found != col_index_.end()) {
		c = found->second;
	} else {
		c = cols_.size();
		ColSpec spec;
		spec.name = tokens[0];
		cols_.push_back(std::move(spec));
		col_index_[tokens[0]] = c;
	}
	if (integer_block_) {
		cols_[c].is_integer = true;
	}
	const Expected<std::vector<NamedValue>> pairs = Pairs(tokens, 1U, line, "COLUMNS");
	if (!pairs.HasValue()) {
		return Status::Failure(pairs.Message());
	}
	for (const NamedValue &p : pairs.Value()) {
		if (p.name == objective_name_) {
			cols_[c].objective += p.value;
		} else if (free_rows_.count(p.name) == 0U) {
			std::optional<std::size_t> r;
			const Status ok = RequireRow(p.name, "COLUMNS", r);
			if (!ok.IsOk()) {
				return ok;
			}
			if (r.has_value()) {
				rows_[*r].entries.push_back(Term {c, p.value});
			}
		} else {
			// A free row: dropped.
		}
	}
	return Status::Ok();
}

Status Reader::Rhs(const std::vector<std::string> &tokens, const std::string &line) {
	const Expected<std::vector<NamedValue>> pairs = Pairs(tokens, PayloadStart(tokens), line, "RHS");
	if (!pairs.HasValue()) {
		return Status::Failure(pairs.Message());
	}
	for (const NamedValue &p : pairs.Value()) {
		if (p.name == objective_name_) {
			obj_constant_ = -p.value;
		} else if (free_rows_.count(p.name) == 0U) {
			std::optional<std::size_t> r;
			const Status ok = RequireRow(p.name, "RHS", r);
			if (!ok.IsOk()) {
				return ok;
			}
			if (r.has_value()) {
				rows_[*r].rhs = p.value;
			}
		} else {
			// A free row: dropped.
		}
	}
	return Status::Ok();
}

Status Reader::Ranges(const std::vector<std::string> &tokens, const std::string &line) {
	const Expected<std::vector<NamedValue>> pairs = Pairs(tokens, PayloadStart(tokens), line, "RANGES");
	if (!pairs.HasValue()) {
		return Status::Failure(pairs.Message());
	}
	for (const NamedValue &p : pairs.Value()) {
		std::optional<std::size_t> r;
		const Status ok = RequireRow(p.name, "RANGES", r);
		if (!ok.IsOk()) {
			return ok;
		}
		if (r.has_value()) {
			rows_[*r].range = p.value;
		}
	}
	return Status::Ok();
}

Status Reader::Bounds(const std::vector<std::string> &tokens, const std::string &line) {
	if (tokens.size() < 2U) {
		return Status::Failure("malformed BOUNDS entry: '" + line + "'");
	}
	const std::string kind = ToUpperAscii(tokens[0]);
	// The column's field depends on the kind and the field count, as in Scala's reader (see the
	// note there): a kind that takes a value has the column just before it; a valueless kind has
	// it third of four or second of two, and of three it is the last field when that names a
	// column and is not a number. Membership alone misplaced `MI BND 7 0` with a column "0".
	const bool valueless = (kind == "FR") || (kind == "MI") || (kind == "PL") || (kind == "BV");
	std::vector<std::size_t> candidates;
	if (!valueless) {
		if (tokens.size() < 3U) {
			return Status::Failure("BOUNDS entry has no value: '" + line + "'");
		}
		candidates.push_back(tokens.size() - 2U);
	} else if (tokens.size() == 2U) {
		candidates.push_back(1U);
	} else if (tokens.size() == 3U) {
		if ((col_index_.count(tokens[2]) > 0U) && !IsPlainDecimal(tokens[2])) {
			candidates.push_back(2U);
		} else {
			candidates.push_back(1U);
			candidates.push_back(2U);
		}
	} else {
		candidates.push_back(2U);
	}
	std::optional<std::size_t> column;
	std::string tried;
	for (const std::size_t k : candidates) {
		if (!tried.empty()) {
			tried += ", ";
		}
		tried += tokens[k];
		if ((!column.has_value()) && (col_index_.count(tokens[k]) > 0U)) {
			column = col_index_.find(tokens[k])->second;
		}
	}
	if (!column.has_value()) {
		return Status::Failure("BOUNDS names no column declared in COLUMNS (tried " + tried + ") in: '" + line + "'");
	}
	if (tokens.size() > 4U) {
		return Status::Failure("BOUNDS entry carries more fields than one bound uses: '" + line + "'");
	}
	ColSpec &col = cols_[*column];
	const std::string &value_token = tokens[tokens.size() - 1U];
	if (valueless) {
		if (kind == "FR") {
			col.lower = -INF;
			col.upper = INF;
			col.lower_explicit = true;
		} else if (kind == "MI") {
			col.lower = -INF;
			col.lower_explicit = true;
		} else if (kind == "PL") {
			col.upper = INF;
		} else {
			// BV
			col.lower = 0.0;
			col.upper = 1.0;
			col.is_integer = true;
			col.lower_explicit = true;
		}
		return Status::Ok();
	}
	if ((kind != "UP") && (kind != "LO") && (kind != "FX") && (kind != "LI") && (kind != "UI")) {
		return Status::Failure("unknown bound type '" + kind + "' on '" + col.name + "'");
	}
	const Expected<double> parsed = ParseNumber(value_token, line);
	if (!parsed.HasValue()) {
		return Status::Failure(parsed.Message());
	}
	const double v = parsed.Value();
	if (kind == "UP") {
		col.upper = v;
		if ((v < 0.0) && (!col.lower_explicit)) {
			col.lower = -INF;
		}
	} else if (kind == "LO") {
		col.lower = v;
		col.lower_explicit = true;
	} else if (kind == "FX") {
		col.lower = v;
		col.upper = v;
		col.lower_explicit = true;
	} else if (kind == "LI") {
		col.lower = v;
		col.is_integer = true;
		col.lower_explicit = true;
	} else {
		// UI
		col.upper = v;
		col.is_integer = true;
	}
	return Status::Ok();
}

//! A row's sense, right-hand side and optional range as two-sided bounds. For G a range
//! extends upwards, for L downwards, and for E its sign decides the direction.
std::pair<double, double> Bracket(const RowSpec &r) {
	std::pair<double, double> b(r.rhs, r.rhs);
	if (!r.range.has_value()) {
		if (r.sense == Sense::LESS) {
			b = std::make_pair(-INF, r.rhs);
		} else if (r.sense == Sense::GREATER) {
			b = std::make_pair(r.rhs, INF);
		} else {
			b = std::make_pair(r.rhs, r.rhs);
		}
	} else {
		const double range = *r.range;
		const double width = std::fabs(range);
		if (r.sense == Sense::GREATER) {
			b = std::make_pair(r.rhs, r.rhs + width);
		} else if (r.sense == Sense::LESS) {
			b = std::make_pair(r.rhs - width, r.rhs);
		} else if (range >= 0.0) {
			b = std::make_pair(r.rhs, r.rhs + width);
		} else {
			b = std::make_pair(r.rhs - width, r.rhs);
		}
	}
	return b;
}

Expected<MpsInstance> Reader::Finish() const {
	if (objective_name_.empty()) {
		return Expected<MpsInstance>::Failure("no objective row (an N row) was declared");
	}
	LpBuilder builder(cols_.size());
	builder.ObjectiveOffset(obj_constant_);
	for (std::size_t i = 0U; i < cols_.size(); i++) {
		const ColSpec &c = cols_[i];
		const Status cost = builder.ObjectiveCoefficient(i, c.objective);
		if (!cost.IsOk()) {
			return Expected<MpsInstance>::From(cost);
		}
		if (c.lower > c.upper) {
			return Expected<MpsInstance>::Failure("column '" + c.name + "' has empty bounds [" +
			                                      std::to_string(c.lower) + ", " + std::to_string(c.upper) + "]");
		}
		const Status box = builder.Bounds(i, c.lower, c.upper);
		if (!box.IsOk()) {
			return Expected<MpsInstance>::From(box);
		}
	}
	for (const RowSpec &r : rows_) {
		const std::pair<double, double> b = Bracket(r);
		const Status added = builder.Constraint(r.entries, b.first, b.second);
		if (!added.IsOk()) {
			return Expected<MpsInstance>::Failure("row '" + r.name + "': " + added.Message());
		}
	}
	Expected<BuiltProblem> built = builder.Build();
	if (!built.HasValue()) {
		return Expected<MpsInstance>::Failure(built.Message());
	}
	MpsInstance instance;
	instance.name = problem_name_;
	instance.problem = std::move(built.Value().problem);
	instance.translation = std::move(built.Value().expansions);
	for (const RowSpec &r : rows_) {
		instance.row_names.push_back(r.name);
	}
	for (std::size_t i = 0U; i < cols_.size(); i++) {
		instance.column_names.push_back(cols_[i].name);
		if (cols_[i].is_integer) {
			instance.integer_columns.push_back(i);
		}
	}
	return Expected<MpsInstance>::Ok(std::move(instance));
}

} // namespace

bool MpsInstance::IsMixedInteger() const {
	return !integer_columns.empty();
}

Expected<MpsInstance> ReadMps(const std::string &content, const std::string &fallback_name) {
	Reader reader(fallback_name);
	for (const std::string &line : Lines(content)) {
		const Status ok = reader.Line(line);
		if (!ok.IsOk()) {
			return Expected<MpsInstance>::From(ok);
		}
	}
	return reader.Finish();
}

} // namespace prima
