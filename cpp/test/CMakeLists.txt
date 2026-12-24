find_package(ZLIB REQUIRED)

# The test binary is build/<type>/test/run, as DuckDB's runner is.
add_executable(run main.cpp fixtures.cpp test_conformance.cpp test_unit.cpp)
target_link_libraries(run PRIVATE prima ZLIB::ZLIB)
target_include_directories(
  run SYSTEM PRIVATE ${PROJECT_SOURCE_DIR}/third_party/catch
                     ${PROJECT_SOURCE_DIR}/third_party/nlohmann)
target_compile_options(run PRIVATE ${PRIMA_WARNINGS})
# The fixtures live at the repository root, shared with the Scala and Rust implementations.
target_compile_definitions(run PRIVATE PRIMA_REPO_ROOT="${PROJECT_SOURCE_DIR}/..")
