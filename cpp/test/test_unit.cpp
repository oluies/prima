// Unit tests: the behaviour the fixtures do not pin down, chiefly the reporting of bad input
// (which the Rust port does by panicking and this one by returning a Status or Expected).

#include <atomic>
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>

#include "catch.hpp"
#include "fixtures.hpp"
#include "kernels.hpp"

using prima_test::Bits;

namespace {
const double INF = std::numeric_limits<double>::infinity();
const double NAN_VALUE = std::numeric_limits<double>::quiet_NaN();
} // namespace

TEST_CASE("Java's min and max, not std::fmin and std::fmax", "[reproducible]") {
	using prima::reproducible::Max;
	using prima::reproducible::Min;
	CHECK(std::isnan(Min(NAN_VALUE, 1.0)));
	CHECK(std::isnan(Min(1.0, NAN_VALUE)));
	CHECK(std::isnan(Max(NAN_VALUE, 1.0)));
	CHECK(std::isnan(Max(1.0, NAN_VALUE)));
	CHECK(std::signbit(Min(0.0, -0.0)));
	CHECK(std::signbit(Min(-0.0, 0.0)));
	CHECK_FALSE(std::signbit(Max(0.0, -0.0)));
	CHECK_FALSE(std::signbit(Max(-0.0, 0.0)));
	CHECK(Min(2.0, 3.0) == 2.0);
	CHECK(Max(2.0, 3.0) == 3.0);
}

TEST_CASE("Java's round breaks ties towards positive infinity", "[reproducible]") {
	using prima::reproducible::JavaRound;
	CHECK(JavaRound(-2.5) == -2.0);
	CHECK(JavaRound(2.5) == 3.0);
	CHECK(JavaRound(-0.4) == 0.0);
	CHECK(JavaRound(NAN_VALUE) == 0.0);
	CHECK(JavaRound(1e300) == 9223372036854775807.0);
	CHECK(JavaRound(-1e300) == -9223372036854775808.0);
}

TEST_CASE("pow's special cases are fdlibm's", "[reproducible]") {
	using prima::reproducible::Pow;
	CHECK(Pow(NAN_VALUE, 0.0) == 1.0);
	CHECK(Pow(1.0, NAN_VALUE) == 1.0);
	CHECK(std::isnan(Pow(2.0, NAN_VALUE)));
	CHECK(Pow(-1.0, INF) == 1.0);
	CHECK(Pow(2.0, INF) == INF);
	CHECK(Pow(0.5, INF) == 0.0);
	CHECK(Pow(2.0, -INF) == 0.0);
	CHECK(Pow(0.0, -1.0) == INF);
	CHECK(Pow(-0.0, -3.0) == -INF);
	CHECK(std::signbit(Pow(-0.0, 3.0)));
	CHECK(std::isnan(Pow(-2.0, 0.5)));
	CHECK(Pow(-2.0, 3.0) == -8.0);
	CHECK(Pow(2.0, 20.0) == 1048576.0);
	CHECK(Pow(9.0, 0.5) == 3.0);
	CHECK(Pow(3.0, 2.0) == 9.0);
	CHECK(Pow(10.0, -1.0) == 0.1);
	CHECK(Pow(2.0, -1074.0) == std::numeric_limits<double>::denorm_min());
	CHECK(Pow(2.0, 1024.0) == INF);
	// Exact powers of two through the general path.
	for (int k = -60; k <= 60; k++) {
		INFO(k);
		CHECK(Pow(2.0, static_cast<double>(k)) == std::ldexp(1.0, k));
	}
}

TEST_CASE("hypot scales by the larger argument", "[reproducible]") {
	using prima::reproducible::Hypot;
	CHECK(Hypot(3.0, 4.0) == 5.0);
	CHECK(Hypot(-3.0, 4.0) == 5.0);
	CHECK(Hypot(0.0, 0.0) == 0.0);
	CHECK(Hypot(INF, 1.0) == INF);
	CHECK(std::isnan(Hypot(NAN_VALUE, 1.0)));
	CHECK(Hypot(1e300, 1e300) == 1e300 * std::sqrt(2.0));
}

TEST_CASE("FromTriplets sums duplicates in order, drops zeros and refuses bad input", "[sparse]") {
	const auto m = prima::SparseMatrix::FromTriplets(2, 3, {{1, 2, 1.0}, {0, 1, 2.0}, {1, 2, -1.0}, {0, 0, 3.0}});
	REQUIRE(m.HasValue());
	CHECK(m.Value().row_ptr == std::vector<std::size_t> {0, 2, 2});
	CHECK(m.Value().col_indices == std::vector<std::size_t> {0, 1});
	CHECK(m.Value().values == std::vector<double> {3.0, 2.0});
	CHECK_FALSE(prima::SparseMatrix::FromTriplets(2, 3, {{2, 0, 1.0}}).HasValue());
	CHECK_FALSE(prima::SparseMatrix::FromTriplets(2, 3, {{0, 3, 1.0}}).HasValue());
	CHECK_FALSE(prima::SparseMatrix::FromTriplets(2, 3, {{0, 0, INF}}).HasValue());
	const prima::SparseMatrix t = m.Value().Transpose();
	CHECK(t.rows == 3);
	CHECK(t.cols == 2);
	CHECK(t.Multiply({1.0, 1.0}) == std::vector<double> {3.0, 2.0, 0.0});
	CHECK(m.Value().ColumnNorms() == std::vector<double> {3.0, 2.0, 0.0});
	CHECK(m.Value().RowNorms() == std::vector<double> {3.0 * std::sqrt(1.0 + (2.0 / 3.0) * (2.0 / 3.0)), 0.0});
}

namespace {
prima::Expected<prima::LpProblem> Csr(const std::vector<std::size_t> &indptr, const std::vector<std::size_t> &indices,
                                      const std::vector<double> &values, const std::vector<double> &lower) {
	return prima::LpProblem::FromCsr({1.0, 1.0}, 0.0, indptr, indices, values, {1.0}, 0, lower, {INF, INF});
}

bool Mentions(const std::string &message, const std::string &what) {
	return message.find(what) != std::string::npos;
}
} // namespace

TEST_CASE("FromCsr builds what it is given and reports rather than aborts", "[problem]") {
	const auto p = Csr({0, 2}, {1, 0}, {2.0, 3.0}, {0.0, 0.0});
	REQUIRE(p.HasValue());
	// Unsorted columns are sorted, as FromTriplets does.
	CHECK(p.Value().constraint_matrix.col_indices == std::vector<std::size_t> {0, 1});
	CHECK(p.Value().constraint_matrix.values == std::vector<double> {3.0, 2.0});

	const std::vector<double> ok = {0.0, 0.0};
	CHECK(Mentions(Csr({0, 1}, {2}, {1.0}, ok).Message(), "outside [0, 2)"));
	CHECK(Mentions(Csr({0, 1}, {0}, {NAN_VALUE}, ok).Message(), "not finite"));
	CHECK(Mentions(Csr({0, 3}, {0}, {1.0}, ok).Message(), "out of order or range"));
	CHECK(Mentions(Csr({1, 1}, {0}, {1.0}, ok).Message(), "not CSR"));
	CHECK(Mentions(Csr({0, 1}, {0}, {1.0}, {0.0, INF}).Message(), "empty or invalid box"));
}

TEST_CASE("the builder puts equalities first and expands ranges", "[problem]") {
	prima::LpBuilder b(2);
	REQUIRE(b.LessThan({{0, 1.0}, {1, 1.0}}, 4.0).IsOk());
	REQUIRE(b.Equality({{0, 1.0}}, 1.0).IsOk());
	REQUIRE(b.Constraint({{1, 2.0}}, -1.0, 3.0).IsOk());
	CHECK_FALSE(b.Constraint({{0, 1.0}}, 2.0, 1.0).IsOk());
	CHECK_FALSE(b.Constraint({{0, 1.0}}, -INF, INF).IsOk());
	CHECK_FALSE(b.GreaterThan({{5, 1.0}}, 0.0).IsOk());
	CHECK_FALSE(b.Bounds(0, 1.0, 0.0).IsOk());
	const auto built = b.Build();
	REQUIRE(built.HasValue());
	const prima::LpProblem &p = built.Value().problem;
	CHECK(p.num_equalities == 1);
	CHECK(p.rhs == std::vector<double> {1.0, -4.0, -1.0, -3.0});
	const auto &e = built.Value().expansions;
	REQUIRE(e.size() == 3);
	CHECK(e[0].kind == prima::RowExpansionKind::NEGATED);
	CHECK(e[1].kind == prima::RowExpansionKind::DIRECT);
	CHECK(e[2].kind == prima::RowExpansionKind::RANGE);
	CHECK(prima::OriginalDuals(e, {5.0, 2.0, 3.0, 1.0}) == std::vector<double> {-2.0, 5.0, 2.0});
}

TEST_CASE("the solver reports bad parameters, shapes and warm starts", "[pdhg]") {
	const auto fixtures = prima_test::LpFixtures();
	const prima::LpProblem p = prima_test::Problem(fixtures.front().second);
	prima::PdhgParams params;
	CHECK(params.Check().IsOk());
	params.max_iterations = 0;
	CHECK(params.Check().Message() == "max_iterations must be positive");
	CHECK_FALSE(prima::Solve(p, params).HasValue());
	params = prima::PdhgParams();
	params.primal_weight_smoothing = NAN_VALUE;
	CHECK_FALSE(params.Check().IsOk());

	prima::LpProblem broken = p;
	broken.rhs.push_back(1.0);
	CHECK_FALSE(prima::Solve(broken, prima::PdhgParams()).HasValue());

	prima::WarmStart ws;
	ws.primal.assign(p.NumVariables() + 1, 0.0);
	ws.dual.assign(p.NumConstraints(), 0.0);
	CHECK_FALSE(prima::SolveWith(p, prima::PdhgParams(), &ws, nullptr).HasValue());
}

TEST_CASE("a warm start from the answer converges at once", "[pdhg]") {
	const auto fixtures = prima_test::FixturesIn("fixtures/lp");
	std::size_t found = 0;
	for (const auto &f : fixtures) {
		if (f.first != "product-mix") {
			continue;
		}
		found += 1U;
		const prima::LpProblem p = prima_test::Problem(f.second);
		const auto first = prima::Solve(p, prima_test::FixtureParams());
		REQUIRE(first.HasValue());
		REQUIRE(first.Value().status == prima::SolveStatus::OPTIMAL);
		const auto ws = prima::WarmStart::FromSolution(first.Value());
		REQUIRE(ws.HasValue());
		const auto again = prima::SolveWith(p, prima_test::FixtureParams(), &ws.Value(), nullptr);
		REQUIRE(again.HasValue());
		CHECK(again.Value().status == prima::SolveStatus::OPTIMAL);
		// An optimal warm start is converged on arrival; a solve that ignored it would repeat
		// the cold solve's iterations.
		CHECK(again.Value().iterations < first.Value().iterations);
	}
	// A missing fixture would otherwise leave the loop body, and so the test, unrun.
	REQUIRE(found == 1U);
}

TEST_CASE("cancellation and the time limit stop a solve at a checkpoint", "[pdhg]") {
	const auto fixtures = prima_test::LpFixtures();
	std::size_t found = 0;
	for (const auto &f : fixtures) {
		if (f.first != "presolve-slows-infeasibility") {
			continue;
		}
		found += 1U;
		const prima::LpProblem p = prima_test::Problem(f.second);
		const std::atomic<bool> cancelled(true);
		const auto s = prima::SolveWith(p, prima_test::FixtureParams(), nullptr, &cancelled);
		REQUIRE(s.HasValue());
		CHECK(s.Value().status == prima::SolveStatus::INTERRUPTED);
		CHECK(s.Value().iterations == prima_test::FixtureParams().evaluation_frequency);

		prima::PdhgParams timed = prima_test::FixtureParams();
		timed.time_limit_millis = 0U;
		const auto t = prima::Solve(p, timed);
		REQUIRE(t.HasValue());
		CHECK(t.Value().status == prima::SolveStatus::TIME_LIMIT);
		CHECK(t.Value().iterations == timed.evaluation_frequency);
	}
	// A missing fixture would otherwise leave the loop body, and so the test, unrun.
	REQUIRE(found == 1U);
}

TEST_CASE("a proven status leaves nothing to solve or restore", "[presolve]") {
	std::size_t found = 0;
	for (const auto &f : prima_test::LpFixtures()) {
		if (f.first != "infeasible") {
			continue;
		}
		found += 1U;
		const auto r = prima::Presolve(prima_test::Problem(f.second));
		REQUIRE(r.HasValue());
		REQUIRE(r.Value().ProvenInfeasible());
		CHECK(r.Value().ProvenStatus() == prima::SolveStatus::PRIMAL_INFEASIBLE);
		CHECK_FALSE(r.Value().Solve(prima::PdhgParams(), nullptr).HasValue());
		CHECK_FALSE(r.Value().Restore(prima::LpSolution()).HasValue());
	}
	// A missing fixture would otherwise leave the loop body, and so the test, unrun.
	REQUIRE(found == 1U);
}

TEST_CASE("the MPS reader's conventions and errors", "[mps]") {
	const std::string text = "NAME demo\n"
	                         "ROWS\n"
	                         " N obj\n"
	                         " N spare\n"
	                         " L cap\n"
	                         " G floor\n"
	                         " E bal\n"
	                         "COLUMNS\n"
	                         "    MARKER 'MARKER' 'INTORG'\n"
	                         " x obj 1 cap 1\n"
	                         "    MARKER 'MARKER' 'INTEND'\n"
	                         " x spare 9 floor 1\n"
	                         " y obj -2 cap 1\n"
	                         " y bal 1\n"
	                         "RHS\n"
	                         " RHS obj 5 cap 4\n"
	                         " floor 1\n"
	                         "RANGES\n"
	                         " R bal -2\n"
	                         "BOUNDS\n"
	                         " UP BND y -1\n"
	                         " MI x\n"
	                         "ENDATA\n";
	const auto inst = prima::ReadMps(text, "fallback");
	INFO(inst.Message());
	REQUIRE(inst.HasValue());
	const prima::MpsInstance &m = inst.Value();
	CHECK(m.name == "demo");
	CHECK(m.integer_columns == std::vector<std::size_t> {0});
	CHECK(m.row_names == std::vector<std::string> {"cap", "floor", "bal"});
	const prima::LpProblem &p = m.problem;
	CHECK(p.objective_offset == -5.0);
	CHECK(p.objective == std::vector<double> {1.0, -2.0});
	CHECK(p.lower == std::vector<double> {-INF, -INF});
	CHECK(p.upper == std::vector<double> {INF, -1.0});
	// Rows: bal is an equality ranged downwards to [-2, 0], so a range pair; cap is negated.
	CHECK(p.num_equalities == 0);
	CHECK(p.rhs == std::vector<double> {-4.0, 1.0, -2.0, -0.0});

	CHECK_FALSE(prima::ReadMps("ROWS\n L c\nENDATA\n", "x").HasValue());
	CHECK(Mentions(prima::ReadMps("OBJSENSE MAX\n", "x").Message(), "OBJSENSE MAX"));
	CHECK(Mentions(prima::ReadMps("ROWS\n N obj\nCOLUMNS\n x nope 1\n", "x").Message(), "unknown row"));
	CHECK(Mentions(prima::ReadMps("ROWS\n N obj\nCOLUMNS\n x obj 1x\n", "x").Message(), "not a number"));
	CHECK(Mentions(prima::ReadMps("ROWS\n N obj\nCOLUMNS\n x obj 1\nBOUNDS\n XX B x 1\n", "x").Message(),
	               "unknown bound type"));
	CHECK(Mentions(prima::ReadMps("ROWS\n N obj\nCOLUMNS\n x obj 1\nBOUNDS\n UP B z 1\n", "x").Message(),
	               "names no column"));
}

TEST_CASE("the README's example solves as it says", "[readme]") {
	prima::LpBuilder b(2);
	REQUIRE(b.Bounds(0, 0.0, 4.0).IsOk());
	REQUIRE(b.Bounds(1, 0.0, 6.0).IsOk());
	REQUIRE(b.LessThan({{0, 3.0}, {1, 2.0}}, 18.0).IsOk());
	REQUIRE(b.ObjectiveCoefficient(0, -3.0).IsOk());
	REQUIRE(b.ObjectiveCoefficient(1, -5.0).IsOk());
	prima::Expected<prima::BuiltProblem> built = b.Build();
	REQUIRE(built.HasValue());
	prima::Expected<prima::LpSolution> s = prima::Solve(built.Value().problem, prima::PdhgParams());
	REQUIRE(s.HasValue());
	CHECK(s.Value().status == prima::SolveStatus::OPTIMAL);
	CHECK(std::fabs(s.Value().objective_value + 36.0) < 1e-6);
}

// Regressions from review (CodeRabbit on the C++ port; the Scala and Rust originals shared them
// and carry tests of the same names). The cancelled-fallback case is tested there only: C++ takes
// cancellation as an atomic flag, which a test cannot raise between the two solves without a
// timing-dependent thread, and the code is the same three lines.

TEST_CASE("duplicate entries whose sum overflows are rejected like an infinite entry", "[sparse]") {
	const double big = 1e308;
	CHECK_FALSE(prima::SparseMatrix::FromTriplets(1U, 1U, {{0U, 0U, big}, {0U, 0U, big}}).HasValue());
	const auto merged = prima::SparseMatrix::FromTriplets(1U, 1U, {{0U, 0U, big}, {0U, 0U, -1e307}});
	REQUIRE(merged.HasValue());
	CHECK(merged.Value().values == std::vector<double> {big - 1e307});
}

TEST_CASE("CSR whose last pointer stops short of the entries is rejected", "[problem]") {
	const double inf = std::numeric_limits<double>::infinity();
	const auto r = prima::LpProblem::FromCsr({1.0}, 0.0, {0U, 0U}, {0U}, {2.0}, {1.0}, 0U, {0.0}, {inf});
	REQUIRE_FALSE(r.HasValue());
	CHECK(r.Message().find("before the last") != std::string::npos);
}

TEST_CASE("a warm start's step size and primal weight must be finite and positive when given", "[pdhg]") {
	std::size_t found = 0;
	for (const auto &f : prima_test::FixturesIn("fixtures/lp")) {
		if (f.first != "product-mix") {
			continue;
		}
		found += 1U;
		const prima::LpProblem p = prima_test::Problem(f.second);
		prima::WarmStart ws;
		ws.primal.assign(p.NumVariables(), 0.0);
		ws.dual.assign(p.NumConstraints(), 0.0);
		for (const double bad : {0.0, -1.0, std::numeric_limits<double>::infinity(), std::nan("")}) {
			prima::WarmStart step = ws;
			step.step_size = bad;
			CHECK_FALSE(prima::SolveWith(p, prima_test::FixtureParams(), &step, nullptr).HasValue());
			prima::WarmStart weight = ws;
			weight.primal_weight = bad;
			CHECK_FALSE(prima::SolveWith(p, prima_test::FixtureParams(), &weight, nullptr).HasValue());
		}
		// Absent hints still mean the defaults.
		const auto ok = prima::SolveWith(p, prima_test::FixtureParams(), &ws, nullptr);
		REQUIRE(ok.HasValue());
		CHECK(ok.Value().status == prima::SolveStatus::OPTIMAL);
	}
	// A missing fixture would otherwise leave the loop body, and so the test, unrun.
	REQUIRE(found == 1U);
}

TEST_CASE("a restored DualInfeasible carries a recession direction, not a feasible point", "[presolve]") {
	// min -x over x, u, v >= 0 with u + v = 1: x is in no row and runs away upwards.
	const double inf = std::numeric_limits<double>::infinity();
	prima::LpBuilder b(3U);
	REQUIRE(b.ObjectiveCoefficient(0U, -1.0).IsOk());
	for (std::size_t j = 0U; j < 3U; j++) {
		REQUIRE(b.Bounds(j, 0.0, inf).IsOk());
	}
	REQUIRE(b.Equality({{1U, 1.0}, {2U, 1.0}}, 1.0).IsOk());
	const auto built = b.Build();
	REQUIRE(built.HasValue());
	const prima::LpProblem &problem = built.Value().problem;
	const auto pre = prima::Presolve(problem);
	REQUIRE(pre.HasValue());
	REQUIRE(pre.Value().UnboundedIfFeasible());
	const auto reduced = prima::Solve(*pre.Value().Reduced(), prima_test::FixtureParams());
	REQUIRE(reduced.HasValue());
	const auto s = pre.Value().Restore(reduced.Value());
	REQUIRE(s.HasValue());
	CHECK(s.Value().status == prima::SolveStatus::DUAL_INFEASIBLE);
	CHECK(s.Value().primal == std::vector<double> {1.0, 0.0, 0.0});
	const auto shortfall = prima::DualInfeasibility(problem, s.Value().primal, nullptr);
	REQUIRE(shortfall.has_value());
	CHECK(*shortfall <= prima_test::FixtureParams().infeasibility_tolerance);
}

TEST_CASE("a bound-set name that equals a column's names the set, not the column", "[mps]") {
	for (const std::string set : {"X", "Y", "BND"}) {
		const std::string text = "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    Y    R1   1.0\n"
		                         "BOUNDS\n UP " +
		                         set + "  Y  5.0\n FR " + set + "  X\nENDATA\n";
		const auto inst = prima::ReadMps(text, "t");
		REQUIRE(inst.HasValue());
		const prima::LpProblem &p = inst.Value().problem;
		INFO("set " << set);
		CHECK(p.upper[1] == 5.0);
		CHECK(p.lower[0] == -std::numeric_limits<double>::infinity());
		CHECK(p.upper[0] == std::numeric_limits<double>::infinity());
	}
}

TEST_CASE("a valueless bound's ignored value names no column, even when a column has that name", "[mps]") {
	// Columns "0" and "7": ` MI BND 7 0` frees 7; its ignored value happens to be "0".
	const double inf = std::numeric_limits<double>::infinity();
	const auto text = [](const std::string &bound) {
		return "ROWS\n N  C\n G  R1\nCOLUMNS\n    0    R1   1.0\n    7    R1   1.0\nBOUNDS\n" + bound + "\nENDATA\n";
	};
	const auto mi = prima::ReadMps(text(" MI BND  7  0"), "t");
	REQUIRE(mi.HasValue());
	CHECK(mi.Value().problem.lower[1] == -inf);
	CHECK(mi.Value().problem.lower[0] == 0.0);
	const auto no_set = prima::ReadMps(text(" MI 7  0"), "t");
	REQUIRE(no_set.HasValue());
	CHECK(no_set.Value().problem.lower[1] == -inf);
	// Columns "1" and "17": ` BV BND 17 1` makes 17 binary, not 1.
	const auto bv = prima::ReadMps(
	    "ROWS\n N  C\n G  R1\nCOLUMNS\n    1    R1   1.0\n    17   R1   1.0\nBOUNDS\n BV BND  17  1\nENDATA\n", "t");
	REQUIRE(bv.HasValue());
	CHECK(bv.Value().problem.upper[1] == 1.0);
	CHECK(bv.Value().problem.upper[0] == inf);
}

TEST_CASE("a bound that takes a value names its column in the field before the value", "[mps]") {
	// ` UP X Z 5.0` with columns X and Y: Z is the column field and names nothing.
	const auto r = prima::ReadMps(
	    "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    Y    R1   1.0\nBOUNDS\n UP X  Z  5.0\nENDATA\n", "t");
	CHECK_FALSE(r.HasValue());
}

TEST_CASE("what counts as an ignored value is plain decimal, the same in every reader", "[mps]") {
	// As the Scala test of the same name: `FR X INF` with columns X and INF frees INF.
	const double inf = std::numeric_limits<double>::infinity();
	for (const std::string name : {"INF", "1D", "nan", "0x1p3"}) {
		const std::string text = "ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    " + name +
		                         "    R1   1.0\nBOUNDS\n FR X  " + name + "\nENDATA\n";
		const auto inst = prima::ReadMps(text, "t");
		REQUIRE(inst.HasValue());
		INFO("column " << name);
		CHECK(inst.Value().problem.lower[1] == -inf);
		CHECK(inst.Value().problem.lower[0] == 0.0);
	}
	const auto q = prima::ReadMps("ROWS\n N  C\n G  R1\nCOLUMNS\n    X    R1   1.0\n    7    R1   1.0\n"
	                              "BOUNDS\n FR X  -1.5e3\n FR BND  7\nENDATA\n",
	                              "t");
	REQUIRE(q.HasValue());
	CHECK(q.Value().problem.lower[0] == -inf);
	CHECK(q.Value().problem.lower[1] == -inf);
}

// The known bugs of the next review round, each again the C++ third of a Scala and a Rust test.

TEST_CASE("presolve does not fold a shift or a bound that is not finite", "[presolve]") {
	// 10 z1 - 10 z2 + x >= 0 and x + y >= 1, z1 and z2 fixed at 1e308: each product overflows,
	// with opposite signs, so the row's shift would be NaN.
	const auto p = prima::LpProblem::FromCsr({0.0, 0.0, 1.0, 1.0}, 0.0, {0U, 3U, 5U}, {0U, 1U, 2U, 2U, 3U},
	                                         {10.0, -10.0, 1.0, 1.0, 1.0}, {0.0, 1.0}, 0U, {1e308, 1e308, 0.0, 0.0},
	                                         {1e308, 1e308, INF, INF});
	REQUIRE(p.HasValue());
	const auto pre = prima::Presolve(p.Value());
	INFO(pre.Message());
	REQUIRE(pre.HasValue());
	CHECK_FALSE(pre.Value().ProvenStatus().has_value());
	// Neither column can be folded into the row, so both stay and nothing else follows.
	CHECK(pre.Value().Stats().Total() == 0U);
	REQUIRE(pre.Value().Reduced().has_value());
	CHECK(pre.Value().Reduced()->rhs == p.Value().rhs);
	CHECK(pre.Value().Reduced()->lower == p.Value().lower);
	CHECK(pre.Value().Reduced()->upper == p.Value().upper);
	CHECK(pre.Value().Reduced()->constraint_matrix.values == p.Value().constraint_matrix.values);

	// 1e-300 x >= 1e10 with x >= 0: the bound it implies, 1e310, is not a double. The row stays.
	const auto q = prima::LpProblem::FromCsr({1.0, 1.0}, 0.0, {0U, 1U, 3U}, {0U, 0U, 1U}, {1e-300, 1.0, 1.0},
	                                         {1e10, 1.0}, 0U, {0.0, 0.0}, {INF, INF});
	REQUIRE(q.HasValue());
	const auto kept = prima::Presolve(q.Value());
	REQUIRE(kept.HasValue());
	CHECK_FALSE(kept.Value().ProvenStatus().has_value());
	CHECK(kept.Value().Stats().singleton_rows == 0U);
	REQUIRE(kept.Value().Reduced().has_value());
	CHECK(kept.Value().Reduced()->rhs == q.Value().rhs);
	CHECK(kept.Value().Reduced()->lower == q.Value().lower);
	CHECK(kept.Value().Reduced()->upper == q.Value().upper);
}

namespace {
std::string Mps(const std::string &columns, const std::string &rhs, const std::string &bounds) {
	return "ROWS\n N  C\n G  R1\nCOLUMNS\n" + columns + "RHS\n" + rhs + "BOUNDS\n" + bounds + "ENDATA\n";
}
} // namespace

TEST_CASE("an MPS entry listed twice whose sum overflows is an error", "[mps]") {
	const auto e = prima::ReadMps(Mps("    X    R1   1e308\n    X    R1   1e308\n", "", ""), "t");
	REQUIRE_FALSE(e.HasValue());
	// By the names in the file, as the Scala and Rust readers report it.
	CHECK(Mentions(e.Message(), "row 'R1' has a coefficient on column 'X' that is not finite"));
	// A sum that stays finite is still merged.
	const auto ok = prima::ReadMps(Mps("    X    R1   1.0\n    X    R1   2.0\n", "", ""), "t");
	REQUIRE(ok.HasValue());
	CHECK(ok.Value().problem.constraint_matrix.values == std::vector<double> {3.0});
}

TEST_CASE("an MPS number past the double range reads as infinity or zero", "[mps]") {
	// An infinite bound is a bound left open; a coefficient too small to hold is zero.
	const auto inst = prima::ReadMps(Mps("    X    R1   1.0\n    Y    R1   1e-400\n    Y    C    1.0\n",
	                                     "    RHS  R1   1.0\n", " UP BND  X  1e400\n LO BND  Y  -1e400\n"),
	                                 "t");
	INFO(inst.Message());
	REQUIRE(inst.HasValue());
	const prima::LpProblem &p = inst.Value().problem;
	CHECK(p.upper == std::vector<double> {INF, INF});
	CHECK(p.lower == std::vector<double> {0.0, -INF});
	CHECK(p.constraint_matrix.col_indices == std::vector<std::size_t> {0U});
	CHECK(p.constraint_matrix.values == std::vector<double> {1.0});
	// Where the magnitude lies does not depend on how the digits are written.
	for (const std::string big : {"0.001e500", "100000e399", "+1E+400", "00012.5e400"}) {
		const auto up = prima::ReadMps(Mps("    X    R1   1.0\n", "", " UP BND  X  " + big + "\n"), "t");
		INFO(big << ": " << up.Message());
		REQUIRE(up.HasValue());
		CHECK(up.Value().problem.upper[0] == INF);
	}
	for (const std::string small : {"1000e-500", "0.00001e-399", "-1E-400", "0.0e999999999999999999999"}) {
		const auto up = prima::ReadMps(Mps("    X    R1   1.0\n", "", " UP BND  X  " + small + "\n"), "t");
		INFO(small << ": " << up.Message());
		REQUIRE(up.HasValue());
		CHECK(up.Value().problem.upper[0] == 0.0);
	}
}

TEST_CASE("which tokens are numbers is the same in the three readers", "[mps]") {
	// As the Scala and Rust tests of the same name, with the same tokens.
	const auto read = [](const std::string &bounds) {
		return prima::ReadMps(Mps("    X    R1   1.0\n", "", bounds), "t");
	};
	for (const std::string token : {"inf", "Inf", "INF", "infinity", "Infinity", "INFINITY"}) {
		for (const std::string &up : {token, "+" + token}) {
			const auto p = read(" UP BND  X  5\n UP BND  X  " + up + "\n");
			INFO(up << ": " << p.Message());
			REQUIRE(p.HasValue());
			CHECK(p.Value().problem.upper[0] == INF);
		}
		const auto p = read(" LO BND  X  -" + token + "\n");
		INFO("-" << token << ": " << p.Message());
		REQUIRE(p.HasValue());
		CHECK(p.Value().problem.lower[0] == -INF);
	}
	const std::vector<std::pair<std::string, double>> decimals = {
	    {"7", 7.0}, {"+7.", 7.0}, {".5", 0.5}, {"1E+2", 100.0}, {"-0.25e1", -2.5}};
	for (const auto &d : decimals) {
		const auto p = read(" UP BND  X  " + d.first + "\n");
		INFO(d.first << ": " << p.Message());
		REQUIRE(p.HasValue());
		CHECK(p.Value().problem.upper[0] == d.second);
	}
	for (const std::string token : {"nan", "NaN", "NAN", "+nan", "-NaN"}) {
		const auto e = read(" UP BND  X  " + token + "\n");
		INFO(token << ": " << e.Message());
		REQUIRE_FALSE(e.HasValue());
		CHECK(Mentions(e.Message(), "not finite"));
	}
	// The last two are UTF-8: a dotless i, which Java's equalsIgnoreCase takes for an i, before
	// "nf", and an Arabic-Indic one.
	for (const std::string token :
	     {"1D",     "1d", "2.5f", "2.5F", "0x10", "0x1p3", "infin", "infinite", "inf.",       "+-inf",   "--1",
	      "nan(1)", ".",  "+",    "e5",   "1e",   "1e+",   "1_000", "1,5",      "\xC4\xB1nf", "\xD9\xA1"}) {
		const auto e = read(" UP BND  X  " + token + "\n");
		INFO(token << ": " << e.Message());
		REQUIRE_FALSE(e.HasValue());
		CHECK(Mentions(e.Message(), "'" + token + "' is not a number"));
	}
}

TEST_CASE("an MPS value that is not finite where one is needed is an error", "[mps]") {
	const std::string x = "    X    R1   1.0\n";
	const std::vector<std::pair<std::string, std::string>> cases = {
	    {Mps("    X    R1   1e400\n", "", ""), "row 'R1'"},
	    {Mps("    X    C    1e400\n", "", ""), "objective"},
	    {Mps(x, "    RHS  R1   1e400\n", ""), "right-hand side"},
	    {Mps(x, "    RHS  C    1e400\n", ""), "objective"},
	    {Mps(x, "", " FX BND  X  1e400\n"), "bound"},
	    {Mps(x, "", " LO BND  X  1e400\n"), "bound"},
	    {Mps(x, "", " UP BND  X  -1e400\n"), "bound"},
	    {Mps(x, "", " UP BND  X  NaN\n"), "bound"},
	    {"ROWS\n N  C\n G  R1\nCOLUMNS\n" + x + "RANGES\n    RNG  R1   NaN\nENDATA\n", "range"},
	};
	for (const auto &c : cases) {
		const auto e = prima::ReadMps(c.first, "t");
		INFO(c.second << ": " << e.Message());
		REQUIRE_FALSE(e.HasValue());
		CHECK(Mentions(e.Message(), c.second));
		CHECK(Mentions(e.Message(), "not finite"));
	}
}

TEST_CASE("a restored DualInfeasible from a reduced DualInfeasible solve is a ray", "[presolve]") {
	// min -x - y with x - y + z >= 0, x, y >= 0 and z fixed at 5: the reduced solve itself ends
	// DualInfeasible, and z's value has no place in the direction.
	prima::LpBuilder b(3U);
	REQUIRE(b.ObjectiveCoefficient(0U, -1.0).IsOk());
	REQUIRE(b.ObjectiveCoefficient(1U, -1.0).IsOk());
	REQUIRE(b.Bounds(0U, 0.0, INF).IsOk());
	REQUIRE(b.Bounds(1U, 0.0, INF).IsOk());
	REQUIRE(b.Bounds(2U, 5.0, 5.0).IsOk());
	REQUIRE(b.GreaterThan({{0U, 1.0}, {1U, -1.0}, {2U, 1.0}}, 0.0).IsOk());
	const auto built = b.Build();
	REQUIRE(built.HasValue());
	const prima::LpProblem &problem = built.Value().problem;
	const auto pre = prima::Presolve(problem);
	REQUIRE(pre.HasValue());
	const auto reduced = prima::Solve(*pre.Value().Reduced(), prima::PdhgParams());
	REQUIRE(reduced.HasValue());
	REQUIRE(reduced.Value().status == prima::SolveStatus::DUAL_INFEASIBLE);
	const auto s = pre.Value().Restore(reduced.Value());
	REQUIRE(s.HasValue());
	CHECK(s.Value().status == prima::SolveStatus::DUAL_INFEASIBLE);
	CHECK(s.Value().primal[2] == 0.0);
	const auto shortfall = prima::DualInfeasibility(problem, s.Value().primal, nullptr);
	REQUIRE(shortfall.has_value());
	CHECK(*shortfall <= prima::PdhgParams().infeasibility_tolerance);
}

TEST_CASE("a restored PrimalInfeasible prices a singleton row as part of the ray", "[presolve]") {
	// x free, y >= 0, x >= 1 and -x - y >= 0. Presolve folds x >= 1 into x's lower bound, and
	// the reduced proof leans on that bound; the original's has to put the weight on the row.
	prima::LpBuilder b(2U);
	REQUIRE(b.ObjectiveCoefficient(0U, 1.0).IsOk());
	REQUIRE(b.ObjectiveCoefficient(1U, 1.0).IsOk());
	REQUIRE(b.Bounds(1U, 0.0, INF).IsOk());
	REQUIRE(b.GreaterThan({{0U, 1.0}}, 1.0).IsOk());
	REQUIRE(b.GreaterThan({{0U, -1.0}, {1U, -1.0}}, 0.0).IsOk());
	const auto built = b.Build();
	REQUIRE(built.HasValue());
	const prima::LpProblem &problem = built.Value().problem;
	const auto pre = prima::Presolve(problem);
	REQUIRE(pre.HasValue());
	CHECK(pre.Value().Stats().singleton_rows == 1U);
	const auto reduced = prima::Solve(*pre.Value().Reduced(), prima::PdhgParams());
	REQUIRE(reduced.HasValue());
	REQUIRE(reduced.Value().status == prima::SolveStatus::PRIMAL_INFEASIBLE);
	const auto s = pre.Value().Restore(reduced.Value());
	REQUIRE(s.HasValue());
	CHECK(s.Value().status == prima::SolveStatus::PRIMAL_INFEASIBLE);
	// The row takes exactly what its column's bound carried in the reduced proof.
	CHECK(s.Value().dual == std::vector<double> {reduced.Value().dual[0], reduced.Value().dual[0]});
	const auto shortfall = prima::PrimalInfeasibility(problem, s.Value().dual, nullptr);
	REQUIRE(shortfall.has_value());
	CHECK(*shortfall <= prima::PdhgParams().infeasibility_tolerance);
}

TEST_CASE("a column removed as unbounded is restored inside its bounds", "[presolve]") {
	// min -x + u + v with x in [3, inf) in no row, and u + 2v >= 2 over u, v >= 0.
	prima::LpBuilder b(3U);
	REQUIRE(b.ObjectiveCoefficient(0U, -1.0).IsOk());
	REQUIRE(b.ObjectiveCoefficient(1U, 1.0).IsOk());
	REQUIRE(b.ObjectiveCoefficient(2U, 1.0).IsOk());
	REQUIRE(b.Bounds(0U, 3.0, INF).IsOk());
	REQUIRE(b.Bounds(1U, 0.0, INF).IsOk());
	REQUIRE(b.Bounds(2U, 0.0, INF).IsOk());
	REQUIRE(b.GreaterThan({{1U, 1.0}, {2U, 2.0}}, 2.0).IsOk());
	const auto built = b.Build();
	REQUIRE(built.HasValue());
	const auto pre = prima::Presolve(built.Value().problem);
	REQUIRE(pre.HasValue());
	CHECK(pre.Value().UnboundedIfFeasible());
	prima::PdhgParams brief;
	brief.max_iterations = 3U;
	const auto reduced = prima::Solve(*pre.Value().Reduced(), brief);
	REQUIRE(reduced.HasValue());
	const auto s = pre.Value().Restore(reduced.Value());
	REQUIRE(s.HasValue());
	CHECK(s.Value().status == prima::SolveStatus::ITERATION_LIMIT);
	CHECK(s.Value().primal[0] == 3.0);
	// The same with the infinite side below: x in (-inf, -3] with cost 1.
	prima::LpBuilder c(2U);
	REQUIRE(c.ObjectiveCoefficient(0U, 1.0).IsOk());
	REQUIRE(c.ObjectiveCoefficient(1U, 1.0).IsOk());
	REQUIRE(c.Bounds(0U, -INF, -3.0).IsOk());
	REQUIRE(c.Bounds(1U, 0.0, INF).IsOk());
	REQUIRE(c.GreaterThan({{1U, 1.0}}, 1.0).IsOk());
	const auto below_built = c.Build();
	REQUIRE(below_built.HasValue());
	const auto below = prima::Presolve(below_built.Value().problem);
	REQUIRE(below.HasValue());
	// Nothing is left to iterate on, so this one ends Optimal and becomes the direction.
	const auto below_reduced = prima::Solve(*below.Value().Reduced(), brief);
	REQUIRE(below_reduced.HasValue());
	const auto d = below.Value().Restore(below_reduced.Value());
	REQUIRE(d.HasValue());
	CHECK(d.Value().status == prima::SolveStatus::DUAL_INFEASIBLE);
	CHECK(d.Value().primal == std::vector<double> {-1.0, 0.0});
}

TEST_CASE("a constant past the double range does not hide what the rest of the problem is", "[presolve]") {
	// x fixed at 1e200 with cost 1e200: its share of the objective is not a double. Beside it
	// u + v >= 2 at costs 1 and 2, and w in no row. The constant used to go into the reduced
	// problem as an infinity, whose solve then never ended OPTIMAL, and the unbounded case
	// needs it to.
	const auto solved = [](double cost_of_w, bool infeasible) {
		prima::LpBuilder b(4U);
		REQUIRE(b.Bounds(0U, 1e200, 1e200).IsOk());
		const std::vector<double> costs = {1e200, 1.0, 2.0, cost_of_w};
		for (std::size_t j = 0U; j < 4U; j++) {
			REQUIRE(b.ObjectiveCoefficient(j, costs[j]).IsOk());
			if (j > 0U) {
				REQUIRE(b.Bounds(j, 0.0, INF).IsOk());
			}
		}
		REQUIRE(b.GreaterThan({{1U, 1.0}, {2U, 1.0}}, 2.0).IsOk());
		if (infeasible) {
			REQUIRE(b.GreaterThan({{1U, -1.0}, {2U, -1.0}}, -1.0).IsOk());
		}
		const auto built = b.Build();
		REQUIRE(built.HasValue());
		const auto pre = prima::Presolve(built.Value().problem);
		REQUIRE(pre.HasValue());
		CHECK(std::isfinite(pre.Value().Reduced()->objective_offset));
		const auto s = pre.Value().Solve(prima_test::FixtureParams(), nullptr);
		REQUIRE(s.HasValue());
		return s.Value();
	};

	const prima::LpSolution unbounded = solved(-1.0, false);
	CHECK(unbounded.status == prima::SolveStatus::DUAL_INFEASIBLE);
	CHECK(unbounded.primal == std::vector<double> {0.0, 0.0, 0.0, 1.0});

	CHECK(solved(1.0, true).status == prima::SolveStatus::PRIMAL_INFEASIBLE);

	// The point is optimal but its objective is not a number to report, so neither is the
	// solve a success; the point comes back all the same.
	const prima::LpSolution feasible = solved(1.0, false);
	CHECK(feasible.status == prima::SolveStatus::NUMERICAL_ERROR);
	CHECK(feasible.objective_value == INF);
	CHECK(feasible.primal[0] == 1e200);
	CHECK(std::abs(feasible.primal[1] - 2.0) < 1e-6);
}

TEST_CASE("a restored solution carries no step size or primal weight", "[presolve]") {
	// x fixed at 2 leaves u + 2v >= 2 behind; the reduced solve's step size and primal weight
	// belong to that problem's scaling, not the original's.
	prima::LpBuilder b(3U);
	for (std::size_t j = 0U; j < 3U; j++) {
		REQUIRE(b.ObjectiveCoefficient(j, 1.0).IsOk());
	}
	REQUIRE(b.Bounds(0U, 2.0, 2.0).IsOk());
	REQUIRE(b.Bounds(1U, 0.0, INF).IsOk());
	REQUIRE(b.Bounds(2U, 0.0, INF).IsOk());
	REQUIRE(b.GreaterThan({{0U, 1.0}, {1U, 1.0}, {2U, 2.0}}, 4.0).IsOk());
	const auto built = b.Build();
	REQUIRE(built.HasValue());
	const auto pre = prima::Presolve(built.Value().problem);
	REQUIRE(pre.HasValue());
	const auto reduced = prima::Solve(*pre.Value().Reduced(), prima_test::FixtureParams());
	REQUIRE(reduced.HasValue());
	CHECK(reduced.Value().final_step_size > 0.0);
	CHECK(reduced.Value().final_primal_weight > 0.0);
	const auto s = pre.Value().Restore(reduced.Value());
	REQUIRE(s.HasValue());
	CHECK(s.Value().status == prima::SolveStatus::OPTIMAL);
	// Zero is this type's unset, as in a default LpSolution; Scala and Rust use NaN.
	CHECK(s.Value().final_step_size == 0.0);
	CHECK(s.Value().final_primal_weight == 0.0);
	const auto ws = prima::WarmStart::FromSolution(s.Value());
	REQUIRE(ws.HasValue());
	CHECK_FALSE(ws.Value().step_size.has_value());
	CHECK_FALSE(ws.Value().primal_weight.has_value());
	// Solve returns the restored solution, so the same holds there; when it falls back to the
	// original and that solve is not conclusive either, the restored point is still what comes
	// back.
	const auto solved = pre.Value().Solve(prima_test::FixtureParams(), nullptr);
	REQUIRE(solved.HasValue());
	CHECK(solved.Value().final_step_size == 0.0);
	CHECK(solved.Value().final_primal_weight == 0.0);
	prima::PdhgParams brief;
	brief.max_iterations = 3U;
	const auto limited = pre.Value().Solve(brief, nullptr);
	REQUIRE(limited.HasValue());
	CHECK(limited.Value().status == prima::SolveStatus::ITERATION_LIMIT);
	CHECK(limited.Value().final_step_size == 0.0);
	CHECK(limited.Value().final_primal_weight == 0.0);
}

TEST_CASE("only presolve makes a PresolveResult", "[presolve]") {
	// Restore indexes with the undo records and the maps it holds, so nothing but the presolve
	// that computed them may supply them; Scala and Rust keep the constructor to themselves too.
	using Indices = std::vector<std::size_t>;
	const bool constructible =
	    std::is_constructible<prima::PresolveResult, prima::LpProblem, std::optional<prima::LpProblem>,
	                          prima::PresolveStats, std::vector<prima::PresolveResult::Undo>, Indices, Indices, bool,
	                          bool, std::vector<std::pair<std::size_t, double>>>::value;
	CHECK_FALSE(constructible);
	// A result presolve made is still an ordinary value.
	CHECK(std::is_copy_constructible<prima::PresolveResult>::value);
	CHECK(std::is_move_constructible<prima::PresolveResult>::value);
}

namespace {
//! A deterministic sequence spread over several magnitudes and both signs, as the Rust
//! kernel tests generate theirs.
std::vector<double> MixedValues(std::size_t n, std::uint64_t seed) {
	std::vector<double> out;
	out.reserve(n);
	std::uint64_t state = seed;
	for (std::size_t i = 0U; i < n; i++) {
		state = state * 6364136223846793005ULL + 1442695040888963407ULL;
		const double u = static_cast<double>(state >> 11U) / 9007199254740992.0;
		out.push_back((u - 0.5) * std::pow(10.0, static_cast<double>(state % 7U) - 3.0));
	}
	return out;
}
} // namespace

TEST_CASE("the fused reduction is the three separate ones to the bit", "[kernels]") {
	// Mixed signs and magnitudes, so a sum added in any other order, or one accumulator fed
	// another's terms, shows in the last bits; with x shorter than, as long as and longer than
	// y, and either side empty.
	const std::vector<std::size_t> lengths = {0U, 1U, 2U, 3U, 7U, 8U, 9U, 64U, 1000U, 1001U};
	for (const std::size_t nx : lengths) {
		for (const std::size_t ny : lengths) {
			const std::vector<double> x = MixedValues(nx, 7U + nx);
			const std::vector<double> y = MixedValues(ny, 31U + ny);
			const std::vector<double> z = MixedValues(ny, 53U + ny);
			const prima::kernels::NormsAndDot sums = prima::kernels::SquaredNormsAndDot(x, y, z);
			CAPTURE(nx, ny);
			CHECK(Bits(sums.x_squared_norm) == Bits(prima::kernels::SquaredNorm(x)));
			CHECK(Bits(sums.y_squared_norm) == Bits(prima::kernels::SquaredNorm(y)));
			CHECK(Bits(sums.y_dot_z) == Bits(prima::kernels::Dot(y, z)));
		}
	}
	// And not vacuously: here the three sums differ from one another, and a norm from the same
	// terms added in reverse, so the comparisons above can fail.
	const std::vector<double> x = MixedValues(1000U, 1007U);
	const std::vector<double> y = MixedValues(1001U, 1032U);
	const std::vector<double> z = MixedValues(1001U, 1054U);
	const prima::kernels::NormsAndDot sums = prima::kernels::SquaredNormsAndDot(x, y, z);
	CHECK(Bits(sums.x_squared_norm) != Bits(sums.y_squared_norm));
	CHECK(Bits(sums.y_squared_norm) != Bits(sums.y_dot_z));
	double reversed = 0.0;
	for (std::size_t i = x.size(); i > 0U; i--) {
		reversed += x[i - 1U] * x[i - 1U];
	}
	CHECK(Bits(sums.x_squared_norm) != Bits(reversed));
}

// The certificate tests with the matrix's norms supplied, as the solver calls them. The
// functions that compute the norms themselves call these, so comparing the two would compare
// a call with itself; these assert what the answers have to be.

TEST_CASE("the supplied norms are the ones the shortfall is scaled by", "[certificates]") {
	// x in [0, inf) with the row 3x >= 1, which is feasible. y = 1 has value 1 and a reduced
	// cost of -3 against an infinite upper bound: a shortfall of 3 over the column's norm of 3.
	prima::LpBuilder primal(1U);
	REQUIRE(primal.Bounds(0U, 0.0, INF).IsOk());
	REQUIRE(primal.GreaterThan({{0U, 3.0}}, 1.0).IsOk());
	const auto p = primal.Build();
	REQUIRE(p.HasValue());
	const prima::LpProblem &feasible = p.Value().problem;
	REQUIRE(feasible.constraint_matrix.ColumnNorms() == std::vector<double> {3.0});
	const std::vector<double> one = {1.0};
	CHECK(prima::PrimalInfeasibilityWith(feasible, one, nullptr, {3.0}) == std::optional<double>(1.0));
	// Twice the norm halves it: the argument is what scales, not something recomputed.
	CHECK(prima::PrimalInfeasibilityWith(feasible, one, nullptr, {6.0}) == std::optional<double>(0.5));
	// The plain form computes the norm itself and so gives the first answer.
	CHECK(prima::PrimalInfeasibility(feasible, one, nullptr) == std::optional<double>(1.0));

	// min -x over x free, with the row -3x >= 1. d = 1 has c.d = -1 < 0 and (Kd) = -3 on a >=
	// row: a violation of 3 over the row's norm of 3.
	prima::LpBuilder dual(1U);
	REQUIRE(dual.ObjectiveCoefficient(0U, -1.0).IsOk());
	REQUIRE(dual.Bounds(0U, -INF, INF).IsOk());
	REQUIRE(dual.GreaterThan({{0U, -3.0}}, 1.0).IsOk());
	const auto d = dual.Build();
	REQUIRE(d.HasValue());
	const prima::LpProblem &bounded = d.Value().problem;
	REQUIRE(bounded.constraint_matrix.RowNorms() == std::vector<double> {3.0});
	CHECK(prima::DualInfeasibilityWith(bounded, one, nullptr, {3.0}) == std::optional<double>(1.0));
	CHECK(prima::DualInfeasibilityWith(bounded, one, nullptr, {6.0}) == std::optional<double>(0.5));
	CHECK(prima::DualInfeasibility(bounded, one, nullptr) == std::optional<double>(1.0));

	// ClassifyWith passes each norm to the test it belongs to. With the true norms neither
	// direction is a certificate at a tolerance of 0.75; with the column norm doubled the
	// dual ray's shortfall is 0.5 and it is one, and likewise the primal ray with the row
	// norm doubled.
	CHECK_FALSE(prima::ClassifyWith(feasible, one, one, 0.75, nullptr, nullptr, {3.0}, {3.0}).has_value());
	CHECK(prima::ClassifyWith(feasible, one, one, 0.75, nullptr, nullptr, {6.0}, {3.0}) ==
	      std::optional<prima::SolveStatus>(prima::SolveStatus::PRIMAL_INFEASIBLE));
	CHECK_FALSE(prima::ClassifyWith(bounded, one, {-1.0}, 0.75, nullptr, nullptr, {3.0}, {3.0}).has_value());
	CHECK(prima::ClassifyWith(bounded, one, {-1.0}, 0.75, nullptr, nullptr, {3.0}, {6.0}) ==
	      std::optional<prima::SolveStatus>(prima::SolveStatus::DUAL_INFEASIBLE));
}

TEST_CASE("supplied norms certify what is infeasible or unbounded and nothing else", "[certificates]") {
	const double tol = prima_test::FixtureParams().infeasibility_tolerance;
	std::size_t seen = 0U;
	for (const auto &f : prima_test::LpFixtures()) {
		std::optional<prima::SolveStatus> expected;
		if (f.first == "infeasible") {
			expected = prima::SolveStatus::PRIMAL_INFEASIBLE;
		} else if (f.first == "unbounded") {
			expected = prima::SolveStatus::DUAL_INFEASIBLE;
		} else if (f.first != "product-mix") {
			continue;
		}
		seen += 1U;
		CAPTURE(f.first);
		const prima::LpProblem p = prima_test::Problem(f.second);
		const auto s = prima::Solve(p, prima_test::FixtureParams());
		REQUIRE(s.HasValue());
		CHECK(s.Value().status == (expected.has_value() ? *expected : prima::SolveStatus::OPTIMAL));
		const std::vector<double> columns = p.constraint_matrix.ColumnNorms();
		const std::vector<double> rows = p.constraint_matrix.RowNorms();
		CHECK(prima::ClassifyWith(p, s.Value().primal, s.Value().dual, tol, nullptr, nullptr, columns, rows) ==
		      expected);
		// The plain form and the form given the problem's own norms are the same computation.
		const auto plain = prima::PrimalInfeasibility(p, s.Value().dual, nullptr);
		const auto with = prima::PrimalInfeasibilityWith(p, s.Value().dual, nullptr, columns);
		REQUIRE(plain.has_value() == with.has_value());
		if (plain.has_value()) {
			CHECK(Bits(*plain) == Bits(*with));
		}
	}
	CHECK(seen == 3U);
}

TEST_CASE("a singleton row is priced by the bound its column's cost leans on", "[presolve]") {
	// #80. x is free but for two rows, 0 <= x and x <= 1045, which presolve folds into its box. The
	// reduced answers are written out as a solve at a loose tolerance leaves them: x near its bound
	// and not on it, with the cost the bound holds in its reduced cost.
	const auto restored = [](double cost, double x, double y, double reduced_cost) {
		prima::LpBuilder b(2U);
		REQUIRE(b.ObjectiveCoefficient(0U, cost).IsOk());
		REQUIRE(b.ObjectiveCoefficient(1U, 1.0).IsOk());
		REQUIRE(b.Bounds(0U, -INF, INF).IsOk());
		REQUIRE(b.Bounds(1U, 0.0, 10.0).IsOk());
		REQUIRE(b.GreaterThan({{0U, 1.0}}, 0.0).IsOk());
		REQUIRE(b.GreaterThan({{0U, -1.0}}, -1045.0).IsOk());
		REQUIRE(b.GreaterThan({{0U, 1.0}, {1U, 1.0}}, 4.0).IsOk());
		const auto built = b.Build();
		REQUIRE(built.HasValue());
		const auto pre = prima::Presolve(built.Value().problem);
		REQUIRE(pre.HasValue());
		const auto solved = prima::Solve(*pre.Value().Reduced(), prima_test::FixtureParams());
		REQUIRE(solved.HasValue());
		prima::LpSolution reduced = solved.Value();
		reduced.status = prima::SolveStatus::OPTIMAL;
		reduced.primal = {x, y};
		reduced.dual = {1.0};
		reduced.reduced_costs = {reduced_cost, 0.0};
		auto s = pre.Value().Restore(reduced);
		REQUIRE(s.HasValue());
		return std::move(s).Value();
	};
	const prima::LpSolution low = restored(3.0, 3e-4, 3.9997, 2.0);
	CHECK(low.dual == std::vector<double> {2.0, 0.0, 1.0});
	CHECK(low.reduced_costs == std::vector<double> {0.0, 0.0});
	CHECK(low.kkt.dual_residual_norm == 0.0);
	const prima::LpSolution high = restored(-3.0, 1044.7, 0.0, -4.0);
	CHECK(high.dual == std::vector<double> {0.0, 4.0, 1.0});
	CHECK(high.reduced_costs == std::vector<double> {0.0, 0.0});
	CHECK(high.kkt.dual_residual_norm == 0.0);
}

TEST_CASE("of two singleton rows with nearly one bound, the one that supplied it takes the cost", "[presolve]") {
	// x >= 0 and then x >= -5e-8, which is slack at 0 and within the 1e-7 that counts as the same
	// bound. Newest first, the slack row is seen first; with a cost of 1e9 on it the dual objective
	// was -50 against a primal of 0.
	prima::LpBuilder b(2U);
	REQUIRE(b.ObjectiveCoefficient(0U, 1e9 + 1.0).IsOk());
	REQUIRE(b.ObjectiveCoefficient(1U, 1.0).IsOk());
	REQUIRE(b.Bounds(0U, -INF, INF).IsOk());
	REQUIRE(b.Bounds(1U, 0.0, 10.0).IsOk());
	REQUIRE(b.GreaterThan({{0U, 1.0}}, 0.0).IsOk());
	REQUIRE(b.GreaterThan({{0U, 1.0}}, -5e-8).IsOk());
	REQUIRE(b.GreaterThan({{0U, 1.0}, {1U, 1.0}}, 4.0).IsOk());
	const auto built = b.Build();
	REQUIRE(built.HasValue());
	const auto pre = prima::Presolve(built.Value().problem);
	REQUIRE(pre.HasValue());
	const auto solved = prima::Solve(*pre.Value().Reduced(), prima_test::FixtureParams());
	REQUIRE(solved.HasValue());
	prima::LpSolution reduced = solved.Value();
	reduced.status = prima::SolveStatus::OPTIMAL;
	reduced.primal = {0.0, 4.0};
	reduced.dual = {1.0};
	reduced.reduced_costs = {1e9, 0.0};
	const auto s = pre.Value().Restore(reduced);
	REQUIRE(s.HasValue());
	CHECK(s.Value().dual == std::vector<double> {1e9, 0.0, 1.0});
	CHECK(s.Value().dual_objective_value == 4.0);
}
