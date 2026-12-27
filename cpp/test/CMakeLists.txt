find_package(ZLIB REQUIRED)

# The test binary is build/<type>/test/run, as DuckDB's runner is.
add_executable(run main.cpp fixtures.cpp test_conformance.cpp test_unit.cpp)
target_link_libraries(run PRIVATE prima ZLIB::ZLIB)
if(PRIMA_HIGHS)
  target_sources(run PRIVATE test_highs.cpp)
  target_link_libraries(run PRIVATE prima_highs)
endif()
target_include_directories(
  run SYSTEM PRIVATE ${PROJECT_SOURCE_DIR}/third_party/catch
                     ${PROJECT_SOURCE_DIR}/third_party/nlohmann)
# The library's internal headers, for the unit tests of what has no public face: the kernels.
target_include_directories(run PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_compile_options(run PRIVATE ${PRIMA_WARNINGS})
# GCC 15 with ASan and UBSan reports -Wmaybe-uninitialized inside libstdc++'s <regex>
# (std::function in the NFA states), reached through Catch2's header, and -Werror makes it
# fatal: it failed the relassert build on Ubuntu 26.04's GCC 15.2 in CI. The warning is a
# known false positive under sanitizers and sits in the standard library, not in Prima, so it
# is silenced for the test binary alone; the library keeps every warning (CMakeLists.txt).
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_compile_options(run PRIVATE -Wno-maybe-uninitialized)
endif()
# The fixtures live at the repository root, shared with the Scala and Rust implementations.
target_compile_definitions(run PRIVATE PRIMA_REPO_ROOT="${PROJECT_SOURCE_DIR}/..")
