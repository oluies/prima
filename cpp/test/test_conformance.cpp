// The C++ core against what the Scala implementation exported to ../fixtures: the checks
// rust/prima-core/tests/conformance.rs makes, for the part of Prima this port covers.
//
// Not checked here, because the code they exercise is out of this port's scope: the
// `halpern`, `halpern_float32`, `float32` and `mixed` sections of each LP fixture (the Halpern
// method, single-precision kernels and the mixed-precision solve), fixtures/milp (branch-and-bound) and fixtures/model
// (the modelling layer).
//
// The bar is the Rust suite's: bit for bit wherever it compares bits, and where it allows a
// tolerance (the KKT of Scala's vectors, the MPS checksums) this suite also counts how many
// agree bit for bit and requires all of them to.

#include <cmath>
#include <limits>
#include <sstream>

#include "catch.hpp"
#include "fixtures.hpp"

using prima_test::Bits;
using prima_test::Close;
using prima_test::Floats;
using prima_test::Json;
using prima_test::Problem;

namespace {

const double NAN_VALUE = std::numeric_limits<double>::quiet_NaN();

//! Every element bit for bit; the mismatches listed, empty when there are none.
std::string BitDifferences(const std::string &name, const std::string &field, const std::vector<double> &got,
                           const std::vector<double> &want) {
	std::ostringstream out;
	if (got.size() != want.size()) {
		out << name << "." << field << ": length " << got.size() << " against " << want.size() << "\n";
		return out.str();
	}
	for (std::size_t i = 0; i < got.size(); i++) {
		if (Bits(got[i]) != Bits(want[i])) {
			out.precision(17);
			out << name << "." << field << "[" << i << "]: c++ " << got[i] << " scala " << want[i] << "\n";
		}
	}
	return out.str();
}

prima::LpSolution SolveOrFail(const prima::LpProblem &p, const prima::PdhgParams &params) {
	prima::Expected<prima::LpSolution> s = prima::Solve(p, params);
	REQUIRE(s.HasValue());
	return s.Value();
}

prima::PresolveResult PresolveOrFail(const prima::LpProblem &p) {
	prima::Expected<prima::PresolveResult> r = prima::Presolve(p);
	REQUIRE(r.HasValue());
	return r.Value();
}

} // namespace

TEST_CASE("every LP fixture is a consistent problem", "[conformance]") {
	const auto fixtures = prima_test::LpFixtures();
	REQUIRE(fixtures.size() >= 28U);
	for (const auto &f : fixtures) {
		INFO(f.first);
		const prima::LpProblem p = Problem(f.second);
		REQUIRE(p.CheckShape().IsOk());
		const prima::SparseMatrix &m = p.constraint_matrix;
		CHECK(m.row_ptr.back() == m.Nnz());
		for (std::size_t i = 0; i < p.NumVariables(); i++) {
			CHECK(p.lower[i] <= p.upper[i]);
		}
		// Rebuilt through FromTriplets, the matrix must come back identical: sorted rows, no
		// duplicates, no explicit zeros, as Scala's fromTriplets guarantees.
		std::vector<prima::Triplet> triplets;
		for (std::size_t r = 0; r < m.rows; r++) {
			for (std::size_t k = m.row_ptr[r]; k < m.row_ptr[r + 1]; k++) {
				triplets.push_back(prima::Triplet {r, m.col_indices[k], m.values[k]});
			}
		}
		std::reverse(triplets.begin(), triplets.end());
		const auto rebuilt = prima::SparseMatrix::FromTriplets(m.rows, m.cols, triplets);
		REQUIRE(rebuilt.HasValue());
		CHECK(rebuilt.Value() == m);
	}
}

TEST_CASE("the KKT of Scala's answers matches Scala's", "[conformance][kkt]") {
	std::size_t checked = 0;
	std::size_t bit_exact = 0;
	std::size_t fields = 0;
	for (const auto &f : prima_test::LpFixtures()) {
		const Json &s = f.second.at("scala");
		if (s.at("status") != "Optimal") {
			continue;
		}
		INFO(f.first);
		const prima::LpProblem p = Problem(f.second);
		const auto k = prima::Evaluate(p, Floats(s.at("primal"), NAN_VALUE), Floats(s.at("dual"), NAN_VALUE));
		REQUIRE(k.HasValue());
		const Json &want = s.at("kkt");
		const std::pair<const char *, double> pairs[] = {{"primal_residual_norm", k.Value().primal_residual_norm},
		                                                 {"dual_residual_norm", k.Value().dual_residual_norm},
		                                                 {"primal_objective", k.Value().primal_objective},
		                                                 {"dual_objective", k.Value().dual_objective}};
		for (const auto &pair : pairs) {
			INFO(pair.first);
			const double w = want.at(pair.first).get<double>();
			// The Rust suite's tolerance...
			CHECK(std::fabs(pair.second - w) <= 1e-12 * std::max(std::fabs(w), 1.0));
			// ...and the bar this port is held to: the same bits.
			CHECK(Bits(pair.second) == Bits(w));
			bit_exact += (Bits(pair.second) == Bits(w)) ? 1U : 0U;
			fields += 1U;
		}
		checked += 1U;
	}
	CHECK(checked >= 24U);
	CHECK(bit_exact == fields);
	WARN("KKT of Scala's vectors: " << checked << " optimal fixtures, " << bit_exact << "/" << fields
	                                << " fields bit for bit");
}

TEST_CASE("hand-derived optima are what Scala reached", "[conformance]") {
	for (const auto &f : prima_test::LpFixtures()) {
		const Json &d = f.second;
		if (!d.contains("expected") || !d.at("expected").contains("objective")) {
			continue;
		}
		INFO(f.first);
		CHECK(Close(d.at("scala").at("objective").get<double>(), d.at("expected").at("objective").get<double>(), 1e-7));
	}
}

namespace {

double Weighted(const std::vector<double> &a) {
	double s = 0.0;
	for (std::size_t i = 0; i < a.size(); i++) {
		if (std::isfinite(a[i])) {
			s += a[i] * static_cast<double>(i + 1);
		}
	}
	return s;
}

std::size_t CountFinite(const std::vector<double> &a) {
	return static_cast<std::size_t>(std::count_if(a.begin(), a.end(), [](double v) { return std::isfinite(v); }));
}

void CheckMps(const std::string &path, const std::string &summary) {
	const auto inst = prima::ReadMps(prima_test::ReadText(path), "fixture");
	INFO(inst.Message());
	REQUIRE(inst.HasValue());
	const prima::LpProblem &p = inst.Value().problem;
	const prima::SparseMatrix &m = p.constraint_matrix;
	const Json want = prima_test::ReadJsonFile(summary);
	INFO(want.at("name").get<std::string>());
	CHECK(m.rows == want.at("rows").get<std::size_t>());
	CHECK(m.cols == want.at("cols").get<std::size_t>());
	CHECK(m.Nnz() == want.at("nnz").get<std::size_t>());
	CHECK(p.num_equalities == want.at("num_equalities").get<std::size_t>());
	CHECK(CountFinite(p.lower) == want.at("lower_finite").get<std::size_t>());
	CHECK(CountFinite(p.upper) == want.at("upper_finite").get<std::size_t>());

	double by_row = 0.0;
	double by_col = 0.0;
	double abs = 0.0;
	for (std::size_t r = 0; r < m.rows; r++) {
		for (std::size_t k = m.row_ptr[r]; k < m.row_ptr[r + 1]; k++) {
			const double v = m.values[k];
			by_row += v * static_cast<double>(r + 1);
			by_col += v * static_cast<double>(m.col_indices[k] + 1);
			abs += std::fabs(v);
		}
	}
	const std::pair<const char *, double> sums[] = {{"objective_offset", p.objective_offset},
	                                                {"values_weighted_by_row", by_row},
	                                                {"values_weighted_by_col", by_col},
	                                                {"values_abs_sum", abs},
	                                                {"objective_weighted", Weighted(p.objective)},
	                                                {"rhs_weighted", Weighted(p.rhs)},
	                                                {"lower_weighted", Weighted(p.lower)},
	                                                {"upper_weighted", Weighted(p.upper)}};
	for (const auto &s : sums) {
		INFO(s.first);
		const double w = want.at(s.first).get<double>();
		CHECK(Close(s.second, w, 1e-12));
		// The checksums are sums in a fixed order over the same parsed values, so they agree
		// bit for bit too when the reader made the same problem.
		CHECK(Bits(s.second) == Bits(w));
	}
}

} // namespace

TEST_CASE("the MPS reader parses tiny as Scala does", "[conformance][mps]") {
	const std::string root = prima_test::RepoRoot();
	CheckMps(root + "/fixtures/mps/tiny.mps", root + "/fixtures/mps/tiny.summary.json");
}

TEST_CASE("the MPS reader parses TIMES demo12 as Scala does", "[conformance][mps]") {
	const std::string root = prima_test::RepoRoot();
	CheckMps(root + "/modules/prima-validation/src/test/resources/times/demo12/demo12.mps.gz",
	         root + "/fixtures/mps/demo12.summary.json");
}

TEST_CASE("PDHG reaches Scala's answer, bit for bit, by Scala's path", "[conformance][pdhg]") {
	const prima::PdhgParams params = prima_test::FixtureParams();
	std::size_t fixtures = 0;
	std::size_t optimal = 0;
	std::size_t same_path = 0;
	std::size_t certificates = 0;
	std::ostringstream report;
	for (const auto &f : prima_test::LpFixtures()) {
		const std::string &name = f.first;
		INFO(name);
		const Json &d = f.second;
		const Json &want = d.at("scala");
		const prima::LpSolution s = SolveOrFail(Problem(d), params);
		CHECK(std::string(prima::SolveStatusName(s.status)) == want.at("status").get<std::string>());
		// The path: the same algorithm on the same arithmetic takes the same number of
		// iterations and restarts, not merely reaches the same answer.
		const bool path = (s.iterations == want.at("iterations").get<std::size_t>()) &&
		                  (s.restarts == want.at("restarts").get<std::size_t>());
		CHECK(s.iterations == want.at("iterations").get<std::size_t>());
		CHECK(s.restarts == want.at("restarts").get<std::size_t>());
		same_path += path ? 1U : 0U;
		if (want.contains("objective") && want.at("objective").is_number()) {
			const double obj = want.at("objective").get<double>();
			CHECK(Bits(s.objective_value) == Bits(obj));
			CHECK(BitDifferences(name, "primal", s.primal, Floats(want.at("primal"), NAN_VALUE)).empty());
			CHECK(BitDifferences(name, "dual", s.dual, Floats(want.at("dual"), NAN_VALUE)).empty());
			CHECK(BitDifferences(name, "reduced_costs", s.reduced_costs, Floats(want.at("reduced_costs"), NAN_VALUE))
			          .empty());
			optimal += 1U;
		}
		// The vector a certificate status was declared on, bit for bit: the dual for
		// PrimalInfeasible, the primal for DualInfeasible. The exporter writes `certificate`
		// for exactly these two statuses, so one missing here, or present beside another
		// status, fails.
		const std::string status = want.at("status").get<std::string>();
		if (status == "PrimalInfeasible" || status == "DualInfeasible") {
			REQUIRE(want.contains("certificate"));
			const std::vector<double> &got = (status == "PrimalInfeasible") ? s.dual : s.primal;
			CHECK(BitDifferences(name, "certificate", got, Floats(want.at("certificate"), NAN_VALUE)).empty());
			certificates += 1U;
		} else {
			CHECK_FALSE(want.contains("certificate"));
		}
		if (d.contains("expected") && d.at("expected").contains("objective")) {
			CHECK(Close(s.objective_value, d.at("expected").at("objective").get<double>(), 1e-7));
		}
		report << name << ": " << prima::SolveStatusName(s.status) << ", iterations " << s.iterations << "/"
		       << want.at("iterations") << ", restarts " << s.restarts << "/" << want.at("restarts") << "\n";
		fixtures += 1U;
	}
	CHECK(fixtures >= 28U);
	// Four today: infeasible, presolve-hides-infeasibility, presolve-slows-infeasibility and
	// unbounded.
	CHECK(certificates >= 4U);
	WARN("PDHG: " << fixtures << " fixtures, " << same_path << " on Scala's path, " << optimal << " optima and "
	              << certificates << " certificates compared bit for bit\n"
	              << report.str());
}

TEST_CASE("presolve reduces every fixture as Scala does", "[conformance][presolve]") {
	std::size_t checked = 0;
	for (const auto &f : prima_test::LpFixtures()) {
		const std::string &name = f.first;
		INFO(name);
		const Json &want = f.second.at("presolve");
		const prima::PresolveResult r = PresolveOrFail(Problem(f.second));
		const Json &st = want.at("stats");
		CHECK(r.Stats().fixed_columns == st.at("fixed_columns").get<std::size_t>());
		CHECK(r.Stats().empty_columns == st.at("empty_columns").get<std::size_t>());
		CHECK(r.Stats().empty_rows == st.at("empty_rows").get<std::size_t>());
		CHECK(r.Stats().singleton_rows == st.at("singleton_rows").get<std::size_t>());
		CHECK(r.ProvenInfeasible() == want.at("proven_infeasible").get<bool>());
		CHECK(r.UnboundedIfFeasible() == want.at("unbounded_if_feasible").get<bool>());
		if (r.ProvenInfeasible()) {
			CHECK_FALSE(r.Reduced().has_value());
			continue;
		}
		REQUIRE(r.Reduced().has_value());
		// The reduced problem bit for bit: same rows in the same order, same matrix, same box.
		// Compared as bits, not with ==, which takes -0.0 for +0.0.
		const prima::LpProblem &got = *r.Reduced();
		const prima::LpProblem w = Problem(want.at("reduced"));
		CHECK(BitDifferences(name, "reduced.objective", got.objective, w.objective).empty());
		CHECK(Bits(got.objective_offset) == Bits(w.objective_offset));
		CHECK(BitDifferences(name, "reduced.rhs", got.rhs, w.rhs).empty());
		CHECK(BitDifferences(name, "reduced.lower", got.lower, w.lower).empty());
		CHECK(BitDifferences(name, "reduced.upper", got.upper, w.upper).empty());
		CHECK(BitDifferences(name, "reduced.values", got.constraint_matrix.values, w.constraint_matrix.values).empty());
		CHECK(got.constraint_matrix.rows == w.constraint_matrix.rows);
		CHECK(got.constraint_matrix.cols == w.constraint_matrix.cols);
		CHECK(got.constraint_matrix.row_ptr == w.constraint_matrix.row_ptr);
		CHECK(got.constraint_matrix.col_indices == w.constraint_matrix.col_indices);
		CHECK(got.num_equalities == w.num_equalities);
		checked += 1U;
	}
	CHECK(checked >= 27U);
	WARN("presolve: " << checked << " reduced problems compared bit for bit");
}

TEST_CASE("PresolveResult::Solve falls back to the original as Scala's does", "[conformance][presolve]") {
	std::size_t checked = 0;
	std::size_t fell_back = 0;
	for (const auto &f : prima_test::LpFixtures()) {
		const std::string &name = f.first;
		const Json &pre = f.second.at("presolve");
		if (!pre.contains("solved") || pre.at("solved").is_null()) {
			continue;
		}
		INFO(name);
		const Json &want = pre.at("solved");
		prima::PdhgParams params = prima_test::FixtureParams();
		params.max_iterations = pre.at("fallback_max_iterations").get<std::size_t>();
		const prima::PresolveResult r = PresolveOrFail(Problem(f.second));
		const auto solved = r.Solve(params, nullptr);
		REQUIRE(solved.HasValue());
		const prima::LpSolution &s = solved.Value();
		CHECK(std::string(prima::SolveStatusName(s.status)) == want.at("status").get<std::string>());
		CHECK(s.iterations == want.at("iterations").get<std::size_t>());
		CHECK(s.restarts == want.at("restarts").get<std::size_t>());
		// Vectors travel for an optimum only, as for `restored`.
		if (want.at("status") == "Optimal") {
			CHECK(BitDifferences(name, "dual", s.dual, Floats(want.at("dual"), NAN_VALUE)).empty());
		}
		if (s.iterations > params.max_iterations) {
			fell_back += 1U;
		}
		checked += 1U;
	}
	CHECK(checked > 0U);
	// Otherwise the fallback went untested.
	CHECK(fell_back > 0U);
	WARN("presolve solve: " << checked << " fixtures, " << fell_back << " took the fallback");
}

TEST_CASE("presolve then restore takes Scala's path to Scala's answer", "[conformance][presolve]") {
	const prima::PdhgParams params = prima_test::FixtureParams();
	std::size_t checked = 0;
	for (const auto &f : prima_test::LpFixtures()) {
		const std::string &name = f.first;
		const Json &pre = f.second.at("presolve");
		if (!pre.contains("restored") || pre.at("restored").is_null()) {
			continue;
		}
		INFO(name);
		const Json &want = pre.at("restored");
		const prima::PresolveResult r = PresolveOrFail(Problem(f.second));
		REQUIRE(r.Reduced().has_value());
		const auto restored = r.Restore(SolveOrFail(*r.Reduced(), params));
		REQUIRE(restored.HasValue());
		const prima::LpSolution &s = restored.Value();
		CHECK(std::string(prima::SolveStatusName(s.status)) == want.at("status").get<std::string>());
		CHECK(s.iterations == want.at("iterations").get<std::size_t>());
		CHECK(s.restarts == want.at("restarts").get<std::size_t>());
		if (want.at("status") == "Optimal") {
			CHECK(Bits(s.objective_value) == Bits(want.at("objective").get<double>()));
			CHECK(BitDifferences(name, "primal", s.primal, Floats(want.at("primal"), NAN_VALUE)).empty());
			CHECK(BitDifferences(name, "dual", s.dual, Floats(want.at("dual"), NAN_VALUE)).empty());
			CHECK(BitDifferences(name, "reduced_costs", s.reduced_costs, Floats(want.at("reduced_costs"), NAN_VALUE))
			          .empty());
			const Json &k = want.at("kkt");
			CHECK(Close(s.kkt.dual_objective, k.at("dual_objective").get<double>(), 1e-12));
			CHECK(std::fabs(s.kkt.dual_residual_norm - k.at("dual_residual_norm").get<double>()) <= 1e-12);
		}
		checked += 1U;
	}
	CHECK(checked >= 27U);
	WARN("presolve then restore: " << checked << " restored solutions compared");
}
