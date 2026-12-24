#include "prima/assert.hpp"

#include <cstdlib>
#include <iostream>

namespace prima {

bool AssertionsEnabled() {
#if defined(DEBUG) || defined(PRIMA_FORCE_ASSERT)
	return true;
#else
	return false;
#endif
}

void Require(bool condition, const char *message) {
	if (AssertionsEnabled() && (!condition)) {
		std::cerr << "prima: precondition failed: " << message << '\n';
		// A broken internal contract: there is no meaningful state to return to. See the
		// deviation from rule 18.5.2 in MISRA.md.
		std::abort();
	}
}

} // namespace prima
