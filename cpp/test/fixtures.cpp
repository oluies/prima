#include "fixtures.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <dirent.h>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <zlib.h>

namespace prima_test {

std::string RepoRoot() {
	return PRIMA_REPO_ROOT;
}

Json ReadJsonFile(const std::string &path) {
	std::ifstream in(path);
	if (!in) {
		throw std::runtime_error("cannot open " + path);
	}
	return Json::parse(in);
}

std::vector<std::pair<std::string, Json>> FixturesIn(const std::string &dir) {
	const std::string full = RepoRoot() + "/" + dir;
	DIR *d = opendir(full.c_str());
	if (d == nullptr) {
		throw std::runtime_error(dir + " is missing");
	}
	std::vector<std::string> stems;
	for (dirent *e = readdir(d); e != nullptr; e = readdir(d)) {
		const std::string name = e->d_name;
		const std::string suffix = ".json";
		if (name.size() > suffix.size() && name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0) {
			stems.push_back(name.substr(0, name.size() - suffix.size()));
		}
	}
	closedir(d);
	std::sort(stems.begin(), stems.end());
	std::vector<std::pair<std::string, Json>> out;
	for (const std::string &stem : stems) {
		out.emplace_back(stem, ReadJsonFile(full + "/" + stem + ".json"));
	}
	return out;
}

std::vector<std::pair<std::string, Json>> LpFixtures() {
	return FixturesIn("fixtures/lp");
}

std::vector<double> Floats(const Json &v, double null_as) {
	std::vector<double> out;
	for (const Json &x : v) {
		out.push_back(x.is_null() ? null_as : x.get<double>());
	}
	return out;
}

std::vector<std::size_t> Sizes(const Json &v) {
	std::vector<std::size_t> out;
	for (const Json &x : v) {
		out.push_back(x.get<std::size_t>());
	}
	return out;
}

prima::LpProblem Problem(const Json &d) {
	const double nan = std::numeric_limits<double>::quiet_NaN();
	const double inf = std::numeric_limits<double>::infinity();
	prima::LpProblem p;
	p.objective = Floats(d.at("objective"), nan);
	p.objective_offset = d.at("objective_offset").get<double>();
	p.constraint_matrix.rows = d.at("rows").get<std::size_t>();
	p.constraint_matrix.cols = d.at("cols").get<std::size_t>();
	p.constraint_matrix.row_ptr = Sizes(d.at("row_ptr"));
	p.constraint_matrix.col_indices = Sizes(d.at("col_indices"));
	p.constraint_matrix.values = Floats(d.at("values"), nan);
	p.rhs = Floats(d.at("rhs"), nan);
	p.num_equalities = d.at("num_equalities").get<std::size_t>();
	p.lower = Floats(d.at("lower"), -inf);
	p.upper = Floats(d.at("upper"), inf);
	return p;
}

prima::PdhgParams FixtureParams() {
	prima::PdhgParams params;
	params.eps_abs = 1e-9;
	params.eps_rel = 1e-9;
	params.max_iterations = 200000U;
	return params;
}

std::string ReadText(const std::string &path) {
	const std::string gz = ".gz";
	if (path.size() > gz.size() && path.compare(path.size() - gz.size(), gz.size(), gz) == 0) {
		gzFile f = gzopen(path.c_str(), "rb");
		if (f == nullptr) {
			throw std::runtime_error("cannot open " + path);
		}
		std::string text;
		char buffer[1 << 16];
		int n = 0;
		while ((n = gzread(f, buffer, sizeof(buffer))) > 0) {
			text.append(buffer, static_cast<std::size_t>(n));
		}
		const int status = gzclose(f);
		if (n < 0 || status != Z_OK) {
			throw std::runtime_error("cannot decompress " + path);
		}
		return text;
	}
	std::ifstream in(path, std::ios::binary);
	if (!in) {
		throw std::runtime_error("cannot open " + path);
	}
	std::ostringstream s;
	s << in.rdbuf();
	return s.str();
}

std::uint64_t Bits(double x) {
	std::uint64_t u = 0;
	std::memcpy(&u, &x, sizeof(u));
	return u;
}

bool Close(double a, double b, double rel) {
	// Equal values are close, matching infinities included; any other non-finite pair is not,
	// where the formula below would compare infinity with infinity and accept it.
	if (a == b) {
		return true;
	}
	if (!std::isfinite(a) || !std::isfinite(b)) {
		return false;
	}
	return std::fabs(a - b) <= rel * std::max(std::max(std::fabs(a), std::fabs(b)), 1.0);
}

} // namespace prima_test
