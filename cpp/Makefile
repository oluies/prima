# A wrapper around CMake in the shape of DuckDB's Makefile (checked against duckdb v2.0.1):
# the same target names, Ninja when it is installed, and build directories build/<type>.
.PHONY: all opt release debug reldebug relassert unittest unittest_release unittest_relassert \
	format-check format-fix tidy-check cppcheck clean

all: release
opt: release
unit: unittest

GENERATOR ?=
WARNINGS_AS_ERRORS ?=
DISABLE_SANITIZER_FLAG ?=
CMAKE_VARS ?=

PYTHON ?= python3
CI_CPU_COUNT := $(shell nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 1)

# Ninja is the default generator when it is installed, as in DuckDB.
ifeq ($(GEN),)
ifneq ($(shell ninja --version 2>/dev/null),)
GEN := ninja
endif
endif
ifeq ($(GEN),ninja)
	GENERATOR=-G "Ninja"
endif

ifeq (${TREAT_WARNINGS_AS_ERRORS}, 1)
	WARNINGS_AS_ERRORS=-DTREAT_WARNINGS_AS_ERRORS=1
endif
ifeq (${TREAT_WARNINGS_AS_ERRORS}, 0)
	WARNINGS_AS_ERRORS=-DTREAT_WARNINGS_AS_ERRORS=0
endif
ifeq (${DISABLE_SANITIZER}, 1)
	DISABLE_SANITIZER_FLAG=-DENABLE_SANITIZER=FALSE -DENABLE_UBSAN=0
endif
ifeq (${DISABLE_UBSAN}, 1)
	DISABLE_SANITIZER_FLAG:=${DISABLE_SANITIZER_FLAG} -DENABLE_UBSAN=0
endif
ifeq (${RELEASE_SANITIZER}, 1)
	DISABLE_SANITIZER_FLAG:=${DISABLE_SANITIZER_FLAG} -DRELEASE_SANITIZER=1
endif

define cmake_build
	mkdir -p ./$(1) && \
	cd $(1) && \
	cmake $(GENERATOR) ${WARNINGS_AS_ERRORS} ${DISABLE_SANITIZER_FLAG} ${CMAKE_VARS} $(3) -DCMAKE_BUILD_TYPE=$(2) ../.. && \
	cmake --build . --config $(2) --parallel $(CI_CPU_COUNT)
endef

debug:
	$(call cmake_build,build/debug,Debug,)

release:
	$(call cmake_build,build/release,Release,)

reldebug:
	$(call cmake_build,build/reldebug,RelWithDebInfo,)

# RelWithDebInfo with assertions forced on, and with them the sanitizers (as in DuckDB).
relassert:
	$(call cmake_build,build/relassert,RelWithDebInfo,-DFORCE_ASSERT=1)

unittest: debug
	build/debug/test/run $(T)

unittest_release: release
	build/release/test/run $(T)

unittest_relassert: relassert
	build/relassert/test/run $(T)

# clang-format 11.0.1, the version DuckDB pins, from a virtual environment of its own.
FORMAT_VENV ?= .cache/format-venv
FORMAT_BIN := $(FORMAT_VENV)/bin/clang-format

$(FORMAT_BIN):
	uv venv --quiet $(FORMAT_VENV)
	uv pip install --quiet --python $(FORMAT_VENV)/bin/python clang-format==11.0.1

format-check: $(FORMAT_BIN)
	$(PYTHON) scripts/format.py --check --clang-format $(FORMAT_BIN)

format-fix: $(FORMAT_BIN)
	$(PYTHON) scripts/format.py --fix --clang-format $(FORMAT_BIN)

# clang-tidy 23.1.8 from PyPI by default, so every machine runs the same checks with the same
# version; CLANG_TIDY=/path/to/clang-tidy uses another (the checks may then differ).
# The compile commands come from clang where it is installed, so clang-tidy reads the flags of
# the compiler it is built on rather than GCC's.
TIDY_CXX ?= $(shell command -v clang++ 2>/dev/null)
TIDY_VENV ?= .cache/tidy-venv
TIDY_BIN := $(TIDY_VENV)/bin/clang-tidy
CLANG_TIDY ?= $(TIDY_BIN)

$(TIDY_BIN):
	uv venv --quiet $(TIDY_VENV)
	uv pip install --quiet --python $(TIDY_VENV)/bin/python clang-tidy==23.1.8

# Configure for clang-tidy (compile commands for the library alone), then run it on every
# library source, as DuckDB's tidy-check does with its run-clang-tidy.py.
tidy-check: $(if $(filter $(TIDY_BIN),$(CLANG_TIDY)),$(TIDY_BIN))
	mkdir -p ./build/tidy && \
	cd build/tidy && \
	cmake $(GENERATOR) ${CMAKE_VARS} -DCLANG_TIDY=1 -DCMAKE_BUILD_TYPE=Debug $(if $(TIDY_CXX),-DCMAKE_CXX_COMPILER=$(TIDY_CXX)) ../.. && \
	cd ../.. && \
	$(PYTHON) scripts/tidy.py --build build/tidy --clang-tidy $(CLANG_TIDY) -j $(CI_CPU_COUNT)

CPPCHECK ?= cppcheck

# cppcheck's ordinary checks, all of them. Its misra addon is for MISRA C 2012, which does not
# apply to C++, so it is not used; see MISRA.md. Two suppressions, both for reasons that hold
# library-wide: unusedFunction, because the library's public functions are called by its users
# and tests, not by itself; useStlAlgorithm, because the explicit loops state the order of
# every floating-point sum, which is the bit-for-bit contract, where std::accumulate leaves it
# to the reader to know that it folds left.
cppcheck:
	$(CPPCHECK) --enable=all --inconclusive --error-exitcode=1 --std=c++17 --language=c++ \
		--check-level=exhaustive --inline-suppr --suppress=missingIncludeSystem \
		--suppress=checkersReport --suppress=unusedFunction --suppress=useStlAlgorithm \
		-I src/include -I src --quiet src

clean:
	rm -rf build
