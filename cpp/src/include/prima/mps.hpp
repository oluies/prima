//===----------------------------------------------------------------------===//
// prima/mps.hpp
//
// A reader for the linear-programming subset of MPS, with the Scala reader's conventions.
//
// A silently different convention does not produce a parse error: it produces a different
// LP that solves cleanly to the wrong answer. So every choice the Scala MpsReader makes is
// made here the same way (as the Rust `mps.rs` does), and the conformance tests check the
// result against what Scala parsed from the same files:
//
// - Tokens are whitespace-separated, not read from fixed columns.
// - The first N row is the objective; later N rows are free rows and are dropped.
// - An RHS entry on the objective row is negated to give the objective constant.
// - MI sets only the lower bound to minus infinity.
// - A negative UP on a column still at its implicit lower bound of zero also moves the lower
//   bound to minus infinity, or the domain would be empty.
// - OBJSENSE MAX is refused rather than solved with the wrong sign.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_MPS_HPP
#define PRIMA_MPS_HPP

#include <cstddef>
#include <string>
#include <vector>

#include "prima/expected.hpp"
#include "prima/problem.hpp"

namespace prima {

//! A problem read from MPS, with its names kept for diagnosis.
struct MpsInstance {
	std::string name;
	LpProblem problem;
	std::vector<RowExpansion> translation;
	std::vector<std::string> row_names;
	std::vector<std::string> column_names;
	//! The integer columns, in increasing order.
	std::vector<std::size_t> integer_columns;

	[[nodiscard]] bool IsMixedInteger() const;
};

//! Parse MPS text. `fallback_name` names the problem when the file has no NAME line.
Expected<MpsInstance> ReadMps(const std::string &content, const std::string &fallback_name);

} // namespace prima

#endif // PRIMA_MPS_HPP
