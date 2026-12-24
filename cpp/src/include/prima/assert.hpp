//===----------------------------------------------------------------------===//
// prima/assert.hpp
//
// Internal preconditions: checked in debug builds and when built with FORCE_ASSERT (the
// relassert build), as DuckDB's D_ASSERT is; compiled to nothing otherwise. A function,
// not a macro, so it has a type and obeys scope.
//
// These guard contracts between the library's own functions (vector lengths that the
// callers fix by construction). Input from a caller is checked and reported through
// Status or Expected instead.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_ASSERT_HPP
#define PRIMA_ASSERT_HPP

namespace prima {

//! Whether preconditions are checked in this build.
[[nodiscard]] bool AssertionsEnabled();

//! Abort with `message` if assertions are on and `condition` does not hold.
void Require(bool condition, const char *message);

} // namespace prima

#endif // PRIMA_ASSERT_HPP
