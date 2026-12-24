// Reading the shared fixtures in ../fixtures (formats in fixtures/README.md).

#ifndef PRIMA_TEST_FIXTURES_HPP
#define PRIMA_TEST_FIXTURES_HPP

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "json.hpp"
#include "prima/prima.hpp"

namespace prima_test {

using Json = nlohmann::json;

std::string RepoRoot();

//! Every `*.json` in `dir` (relative to the repository root), sorted by file stem.
std::vector<std::pair<std::string, Json>> FixturesIn(const std::string &dir);
std::vector<std::pair<std::string, Json>> LpFixtures();

Json ReadJsonFile(const std::string &path);

//! A JSON array of numbers; `null` stands for `null_as` (an infinite bound).
std::vector<double> Floats(const Json &v, double null_as);
std::vector<std::size_t> Sizes(const Json &v);

//! The problem in a fixture's canonical-form fields, taken as given (not rebuilt).
prima::LpProblem Problem(const Json &d);

//! The parameters Scala's FixtureExport solved with: 1e-9 and 200,000 iterations.
prima::PdhgParams FixtureParams();

//! A file's contents, gunzipped when it ends in .gz.
std::string ReadText(const std::string &path);

std::uint64_t Bits(double x);

//! Relative closeness with a floor of 1, as the Rust conformance test's `close`.
bool Close(double a, double b, double rel);

} // namespace prima_test

#endif // PRIMA_TEST_FIXTURES_HPP
