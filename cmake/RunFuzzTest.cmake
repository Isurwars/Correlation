# cmake/RunFuzzTest.cmake
# Wraps execution of a fuzz target to read from the seed corpus directory,
# write temporary coverage files to a temp directory, and delete them at the end.

if(NOT FUZZ_TARGET OR NOT SEED_DIR OR NOT OUT_DIR)
    message(FATAL_ERROR "Usage: cmake -DFUZZ_TARGET=<target> -DSEED_DIR=<dir> -DOUT_DIR=<dir> -P RunFuzzTest.cmake")
endif()

# 1. Clean and recreate the output directory, and ensure SEED_DIR exists
file(REMOVE_RECURSE "${OUT_DIR}")
file(MAKE_DIRECTORY "${OUT_DIR}")
if(NOT EXISTS "${SEED_DIR}")
    file(MAKE_DIRECTORY "${SEED_DIR}")
endif()

# 2. Run the fuzzer smoke test (default max 10 seconds, overridable via FUZZ_MAX_TOTAL_TIME env)
set(MAX_TOTAL_TIME 10)
if(DEFINED ENV{FUZZ_MAX_TOTAL_TIME} AND NOT "$ENV{FUZZ_MAX_TOTAL_TIME}" STREQUAL "")
    set(MAX_TOTAL_TIME "$ENV{FUZZ_MAX_TOTAL_TIME}")
endif()
execute_process(
    COMMAND "${FUZZ_TARGET}" "-max_total_time=${MAX_TOTAL_TIME}" -timeout=5 "${OUT_DIR}" "${SEED_DIR}"
    RESULT_VARIABLE res
)

# 3. Clean up the output directory and all fuzzer-generated files
file(REMOVE_RECURSE "${OUT_DIR}")

# 4. Exit with the fuzzer's result code
if(NOT res EQUAL 0)
    message(FATAL_ERROR "Fuzz test ${FUZZ_TARGET} failed with exit code ${res}")
endif()
