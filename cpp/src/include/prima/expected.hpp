//===----------------------------------------------------------------------===//
// prima/expected.hpp
//
// Results without exceptions. Every public function that can fail on its input returns
// a Status or an Expected<T> carrying a message, so no exception crosses the API and the
// library builds with -fno-exceptions.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_EXPECTED_HPP
#define PRIMA_EXPECTED_HPP

#include <optional>
#include <string>
#include <utility>

#include "prima/assert.hpp"

namespace prima {

//! Success, or a message saying what is wrong.
class [[nodiscard]] Status {
public:
	static Status Ok() {
		return Status(true, std::string());
	}
	static Status Failure(std::string message) {
		return Status(false, std::move(message));
	}
	[[nodiscard]] bool IsOk() const {
		return ok_;
	}
	//! Ref-qualified (rule 6.8.4): a temporary's message is returned by value, not as a
	//! reference into an object about to be destroyed.
	[[nodiscard]] const std::string &Message() const & {
		return message_;
	}
	[[nodiscard]] std::string Message() && {
		return std::move(message_);
	}
	//! A const temporary has nothing to move from, and a reference into it would dangle once
	//! the full-expression ends: refused at compile time.
	[[nodiscard]] std::string Message() const && = delete;

private:
	Status(bool ok, std::string message) : ok_(ok), message_(std::move(message)) {
	}
	bool ok_;
	std::string message_;
};

//! A value, or a message saying why there is none.
template <typename T>
class [[nodiscard]] Expected {
public:
	static Expected Ok(T value) {
		Expected result;
		result.value_.emplace(std::move(value));
		return result;
	}
	static Expected Failure(std::string message) {
		Expected result;
		result.message_ = std::move(message);
		return result;
	}
	//! The failure of a Status, carried over to a result of this type.
	static Expected From(const Status &status) {
		return Failure(status.Message());
	}
	[[nodiscard]] bool HasValue() const {
		return value_.has_value();
	}
	//! The value. A precondition, checked when assertions are on: HasValue(). Ref-qualified
	//! (rule 6.8.4): a temporary gives up its value rather than a reference into itself.
	[[nodiscard]] const T &Value() const & {
		Require(value_.has_value(), "Expected::Value called on a failure");
		// Checked by Require, which clang-tidy cannot see through.
		return *value_; // NOLINT(bugprone-unchecked-optional-access)
	}
	[[nodiscard]] T &Value() & {
		Require(value_.has_value(), "Expected::Value called on a failure");
		return *value_; // NOLINT(bugprone-unchecked-optional-access)
	}
	[[nodiscard]] T Value() && {
		Require(value_.has_value(), "Expected::Value called on a failure");
		return std::move(*value_); // NOLINT(bugprone-unchecked-optional-access)
	}
	//! As for Message: a const temporary's value is refused rather than left to dangle.
	[[nodiscard]] T Value() const && = delete;
	[[nodiscard]] const std::string &Message() const & {
		return message_;
	}
	[[nodiscard]] std::string Message() && {
		return std::move(message_);
	}
	//! A const temporary has nothing to move from, and a reference into it would dangle once
	//! the full-expression ends: refused at compile time.
	[[nodiscard]] std::string Message() const && = delete;

private:
	Expected() = default;
	std::optional<T> value_;
	std::string message_;
};

} // namespace prima

#endif // PRIMA_EXPECTED_HPP
