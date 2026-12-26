// bench FILE.mps ROUNDS: times the solve, as bench/rust does.
#include "prima/prima.hpp"

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

int main(int argc, char **argv) {
	if (argc != 3) {
		return 2;
	}
	std::ifstream in(argv[1]);
	std::stringstream text;
	text << in.rdbuf();
	const auto inst = prima::ReadMps(text.str(), "bench");
	if (!inst.HasValue()) {
		std::fprintf(stderr, "%s\n", inst.Message().c_str());
		return 1;
	}
	prima::PdhgParams params;
	params.max_iterations = 30000U;
	for (int i = std::atoi(argv[2]); i > 0; i--) {
		const auto start = std::chrono::steady_clock::now();
		const auto s = prima::Solve(inst.Value().problem, params);
		const std::chrono::duration<double, std::milli> ms = std::chrono::steady_clock::now() - start;
		if (!s.HasValue()) {
			return 1;
		}
		const prima::LpSolution &v = s.Value();
		std::uint64_t bits = 0U;
		std::memcpy(&bits, &v.objective_value, sizeof(bits));
		const bool limit = v.status == prima::SolveStatus::ITERATION_LIMIT;
		std::printf("%s %zu %zu %llu %.1f\n", limit ? "IterationLimit" : "other", v.iterations, v.restarts,
		            static_cast<unsigned long long>(bits), ms.count());
	}
	return 0;
}
