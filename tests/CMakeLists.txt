## @file CMakeLists.txt
# @brief Check fixture identity and register unit, regression and consumer tests.
# @author Watson

if(NOT TARGET GTest::gtest_main)
  find_package(GTest 1.14 QUIET)
endif()
if(NOT TARGET GTest::gtest_main)
  include(FetchContent)
  set(INSTALL_GTEST OFF)
  set(BUILD_GMOCK OFF)
  set(gtest_force_shared_crt ON)
  FetchContent_Declare(googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG 52eb8108c5bdec04579160ae17225d66034bd723) # v1.17.0
  FetchContent_MakeAvailable(googletest)
endif()
find_package(Threads REQUIRED)
include(GoogleTest)

add_executable(msis21_tests
  integration/test_public_api.cpp unit/test_fortran_reader.cpp ../src/parameters/fortran_unformatted_reader.cpp
  unit/test_parm_reader.cpp unit/test_utils.cpp unit/test_gfn.cpp unit/test_gfn_nonlinear.cpp
  unit/test_tfn.cpp unit/test_dfn.cpp unit/test_calc.cpp unit/test_gtd8d.cpp
  regression/test_golden_vectors.cpp regression/test_invariants.cpp)
target_include_directories(msis21_tests PRIVATE ../src "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(msis21_tests PRIVATE msis21::msis21 GTest::gtest_main Threads::Threads)
target_compile_definitions(msis21_tests PRIVATE MSIS21_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
if(MSIS21_BUILD_FRAMES)
  target_sources(msis21_tests PRIVATE regression/test_time_coords.cpp)
  target_link_libraries(msis21_tests PRIVATE msis21::frames)
endif()
gtest_discover_tests(msis21_tests DISCOVERY_MODE PRE_TEST)
if(MSIS21_BUILD_VALIDATION)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME msis21.comparator COMMAND "${Python3_EXECUTABLE}" -B
           "${PROJECT_SOURCE_DIR}/validation/test_compare.py")
endif()

set(data "${PROJECT_SOURCE_DIR}/data")
## @brief Stop configuration when an upstream fixture has changed.
# @param name File relative to the model data directory.
# @param expected SHA-256 digest of the original bytes.
function(check_reference name expected)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${data}/${name}")
  file(SHA256 "${data}/${name}" actual)
  if(NOT actual STREQUAL expected)
    message(FATAL_ERROR "Unexpected NRLMSIS 2.1 reference data in ${name} (SHA-256 ${actual})")
  endif()
endfunction()
check_reference(msis21.parm a322a749f368e73117dd20f3fdcf7389dabc5509f4c27073cc5580999381b508)
check_reference(msis2.1_test_in.txt 1fb1948af99ee9243de7fa350e5d57ceb2e38c3b176a627877c711aea41c4716)
check_reference(msis2.1_test_ref_dp.txt 59210a442f175b6b3f9e15034856989eea46d54ddb4fe3057a289a77512b7ce3)
if(MSIS21_BUILD_CLI)
  set(benchmark "")
  if(TARGET msis21_benchmark_cli)
    set(benchmark "$<TARGET_FILE:msis21_benchmark_cli>")
  endif()
  add_test(NAME msis21.cli COMMAND ${CMAKE_COMMAND}
    "-DCLI=$<TARGET_FILE:msis21_cli>" "-DPROFILE=$<TARGET_FILE:msis21_profile_cli>"
    "-DBENCHMARK=${benchmark}" "-DDATA=${data}" -P "${CMAKE_CURRENT_SOURCE_DIR}/integration/cli_checks.cmake")
  add_test(NAME msis21.sample COMMAND msis21_sample "${data}/msis21.parm")
endif()

# A sanitizer-instrumented static archive requires matching consumer linker flags.
# Exercise independent consumers in the regular Debug and Release jobs.
if(MSIS21_INSTALL AND PROJECT_IS_TOP_LEVEL AND NOT CMAKE_CXX_FLAGS MATCHES "sanitize")
  add_test(NAME msis21.consumer COMMAND ${CMAKE_COMMAND}
    "-DSOURCE=${PROJECT_SOURCE_DIR}" "-DBINARY=${PROJECT_BINARY_DIR}"
    "-DCXX=${CMAKE_CXX_COMPILER}" "-DCONFIG=$<CONFIG>" "-DGENERATOR=${CMAKE_GENERATOR}"
    "-DINCLUDE_DIR=${CMAKE_INSTALL_INCLUDEDIR}" "-DDATA_DIR=${CMAKE_INSTALL_DATADIR}"
    "-DPACKAGE_DIR=${msis21_config_dir}"
    "-DWITH_FRAMES=${MSIS21_BUILD_FRAMES}" -P "${CMAKE_CURRENT_SOURCE_DIR}/consumer/check.cmake")
endif()
