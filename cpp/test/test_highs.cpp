// The HiGHS backend against Scala's recorded answers. HiGHS shares no code with either Prima, so
// this checks the translation to it and the fixtures at once. Within a tolerance: the bits are
// Prima's alone. Built only with -DPRIMA_HIGHS=ON.

#include <cmath>
#include <limits>

#include "catch.hpp"
#include "fixtures.hpp"
#include "prima/highs.hpp"

using prima::HighsParams;
using prima::LpProblem;
using prima::LpSolution;
using prima::SolveStatus;
using prima_test::Close;
using prima_test::Json;

namespace {

LpSolution Solved(const LpProblem &problem, const HighsParams &params = HighsParams()) {
	auto s = prima::SolveWithHighs(problem, params);
	REQUIRE(s.HasValue());
	return std::move(s).Value();
}

} // namespace

TEST_CASE("HiGHS agrees with Scala on every LP fixture", "[highs]") {
	const auto fixtures = prima_test::LpFixtures();
	REQUIRE(fixtures.size() >= 28U);
	for (const auto &[name, d] : fixtures) {
		INFO(name);
		const LpProblem p = prima_test::Problem(d);
		const LpSolution s = Solved(p);
		const Json &want = d["scala"];
		REQUIRE(prima::SolveStatusName(s.status) == want["status"].get<std::string>());
		if (s.status != SolveStatus::OPTIMAL) {
			CHECK(std::isnan(s.objective_value));
			for (const double v : s.primal) {
				CHECK(std::isnan(v));
			}
			continue;
		}
		const double objective = want["objective"].get<double>();
		CHECK(Close(s.objective_value, objective, 1e-6));
		// The duals may be another optimal set than Scala's, so they are held to what makes them
		// optimal: their signs, stationarity (the residual) and no gap.
		CHECK(s.kkt.primal_residual_norm < 1e-6);
		CHECK(s.kkt.dual_residual_norm < 1e-6);
		CHECK(Close(s.dual_objective_value, objective, 1e-6));
		for (std::size_t r = p.num_equalities; r < s.dual.size(); ++r) {
			CHECK(s.dual[r] >= -1e-9);
		}
		const std::vector<double> aty = p.constraint_matrix.Transpose().Multiply(s.dual);
		for (std::size_t j = 0U; j < aty.size(); ++j) {
			CHECK(Close(s.reduced_costs[j], p.objective[j] - aty[j], 1e-6));
		}
	}
}

TEST_CASE("HiGHS tells unbounded from infeasible, with and without presolve", "[highs]") {
	const double inf = std::numeric_limits<double>::infinity();
	for (const bool presolve : {true, false}) {
		HighsParams params;
		params.presolve = presolve;
		prima::LpBuilder b(2U);
		REQUIRE(b.ObjectiveCoefficient(0U, -1.0).IsOk());
		REQUIRE(b.Bounds(0U, 0.0, inf).IsOk());
		REQUIRE(b.Bounds(1U, 0.0, inf).IsOk());
		REQUIRE(b.LessThan({{0U, -1.0}, {1U, 1.0}}, 4.0).IsOk());
		CHECK(Solved(b.Build().Value().problem, params).status == SolveStatus::DUAL_INFEASIBLE);
		// Still unbounded in the first variable, and now impossible in the second.
		REQUIRE(b.GreaterThan({{1U, 1.0}}, 2.0).IsOk());
		REQUIRE(b.LessThan({{1U, 1.0}}, 1.0).IsOk());
		CHECK(Solved(b.Build().Value().problem, params).status == SolveStatus::PRIMAL_INFEASIBLE);
	}
}

TEST_CASE("HiGHS: a problem without columns is settled by its rows", "[highs]") {
	LpProblem p;
	p.constraint_matrix = prima::SparseMatrix::FromTriplets(1U, 0U, {}).Value();
	p.rhs = {0.0};
	CHECK(Solved(p).status == SolveStatus::OPTIMAL);
	p.rhs = {1.0};
	CHECK(Solved(p).status == SolveStatus::PRIMAL_INFEASIBLE);
}

TEST_CASE("HiGHS answers for the problem it was given", "[highs]") {
	const double inf = std::numeric_limits<double>::infinity();
	const auto one_row = [](double coefficient, double rhs, double lower) {
		LpProblem p;
		p.objective = {1.0};
		p.objective_offset = 7.0;
		p.constraint_matrix = prima::SparseMatrix::FromTriplets(1U, 1U, {{0U, 0U, coefficient}}).Value();
		p.rhs = {rhs};
		p.lower = {lower};
		p.upper = {std::numeric_limits<double>::infinity()};
		return p;
	};
	// HiGHS's defaults drop the first coefficient, take the next two bounds for infinite and
	// refuse the last problem.
	for (const auto &[problem, x] : {std::pair {one_row(1e-10, 1.0, 0.0), 1e10},
	                                 {one_row(1.0, -1e21, -1e20), -1e20},
	                                 {one_row(1.0, -1e20, -inf), -1e20},
	                                 {one_row(1e16, 1e16, 0.0), 1.0}}) {
		const LpSolution s = Solved(problem);
		REQUIRE(s.status == SolveStatus::OPTIMAL);
		CHECK(Close(s.primal[0], x, 1e-6));
		CHECK(Close(s.objective_value, x + 7.0, 1e-6));
		CHECK(Close(s.dual_objective_value, x + 7.0, 1e-6));
	}
	CHECK_FALSE(prima::SolveWithHighs(one_row(1e-12, 1.0, 0.0), HighsParams()).HasValue());

	LpProblem p = one_row(1.0, 1.0, 0.0);
	p.objective = {std::numeric_limits<double>::quiet_NaN()};
	const LpSolution s = Solved(p);
	CHECK(s.status == SolveStatus::NUMERICAL_ERROR);
	CHECK(std::isnan(s.primal[0]));
}

TEST_CASE("HiGHS: the time limit, and a malformed problem", "[highs]") {
	for (const auto &[name, d] : prima_test::LpFixtures()) {
		if (name == "random-feasible-8") {
			LpProblem p = prima_test::Problem(d);
			HighsParams params;
			params.time_limit_millis = 0U;
			const LpSolution s = Solved(p, params);
			CHECK(s.status == SolveStatus::TIME_LIMIT);
			CHECK(std::isnan(s.objective_value));
			p.lower.pop_back();
			CHECK_FALSE(prima::SolveWithHighs(p, params).HasValue());
			return;
		}
	}
	FAIL("the fixture is missing");
}
