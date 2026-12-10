cmake_minimum_required(VERSION 3.16)
project(Fixture009 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(fixture_probe fixture_probe.cpp)
target_compile_features(fixture_probe PRIVATE cxx_std_17)

add_executable(fixture_tool src/fixture_tool/main.cpp)
target_compile_features(fixture_tool PRIVATE cxx_std_17)
target_include_directories(fixture_tool PRIVATE src)
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(fixture_tool PRIVATE -O2 -Wall -Wextra -Wno-unused-parameter)
endif()

# AddressSanitizer + UndefinedBehaviorSanitizer build used by the ASan paths.
add_executable(fixture_tool_asan src/fixture_tool/main.cpp)
target_compile_features(fixture_tool_asan PRIVATE cxx_std_17)
target_include_directories(fixture_tool_asan PRIVATE src)
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(fixture_tool_asan PRIVATE -O1 -g -Wall -Wextra
        -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(fixture_tool_asan PRIVATE -fsanitize=address,undefined)
endif()

enable_testing()
add_test(NAME first_sample COMMAND fixture_probe "${CMAKE_CURRENT_SOURCE_DIR}/cases/first/frames.csv")
add_test(NAME second_sample COMMAND fixture_probe "${CMAKE_CURRENT_SOURCE_DIR}/cases/second/frames.csv")

add_test(NAME verify_first
    COMMAND fixture_tool verify "${CMAKE_CURRENT_SOURCE_DIR}/cases/first" --strict)
add_test(NAME verify_second
    COMMAND fixture_tool verify "${CMAKE_CURRENT_SOURCE_DIR}/cases/second" --strict)
add_test(NAME selfcheck COMMAND fixture_tool selfcheck)

find_program(BASH_EXECUTABLE bash)
if(BASH_EXECUTABLE)
    add_test(NAME pipeline_checks
        COMMAND ${BASH_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/run_pipeline_tests.sh"
                "$<TARGET_FILE:fixture_tool>" "${CMAKE_CURRENT_SOURCE_DIR}")
    set_tests_properties(pipeline_checks PROPERTIES TIMEOUT 240)

    add_test(NAME asan_paths
        COMMAND ${BASH_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/run_asan_paths.sh"
                "$<TARGET_FILE:fixture_tool_asan>" "${CMAKE_CURRENT_SOURCE_DIR}")
    set_tests_properties(asan_paths PROPERTIES TIMEOUT 480
        ENVIRONMENT "ASAN_OPTIONS=detect_leaks=0:symbolize=0:abort_on_error=1")
endif()
