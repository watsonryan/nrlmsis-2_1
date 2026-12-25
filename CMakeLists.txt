## @file CMakeLists.txt
# @brief Build the C++23 model, optional frames, applications, benchmarks and tests.
# @author Watson

cmake_minimum_required(VERSION 3.25)
project(nrlmsis21_cpp VERSION 0.2.0 LANGUAGES CXX)

include(GNUInstallDirs)
option(MSIS21_WARNINGS_AS_ERRORS "Treat project warnings as errors" OFF)
option(MSIS21_ENABLE_FP_STRICT "Disable floating-point contraction" ON)
option(MSIS21_STRICT_PARITY_CPP "Enable additional strict floating-point flags" OFF)
option(MSIS21_BUILD_TESTS "Build GoogleTest and integration tests" OFF)
option(MSIS21_BUILD_CLI "Build command-line tools and the SI example" OFF)
option(MSIS21_BUILD_BENCHMARKS "Build the benchmark executable" OFF)
option(MSIS21_BUILD_FRAMES "Build the optional time, frames and EOP library" OFF)
option(MSIS21_BUILD_VALIDATION "Build the Fortran comparison driver" OFF)
option(MSIS21_INSTALL "Generate installation and CMake package rules" ${PROJECT_IS_TOP_LEVEL})

## @brief Set the language standard, warnings and floating-point policy.
# @param target Project library or executable to configure.
function(msis21_configure target)
  target_compile_features(${target} PUBLIC cxx_std_23)
  set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF
                        COMPILE_WARNING_AS_ERROR "${MSIS21_WARNINGS_AS_ERRORS}")
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4 /utf-8)
    if(MSIS21_STRICT_PARITY_CPP)
      target_compile_options(${target} PRIVATE /fp:strict)
    endif()
  elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    if(MSIS21_ENABLE_FP_STRICT)
      target_compile_options(${target} PRIVATE -ffp-contract=off)
    endif()
    if(MSIS21_STRICT_PARITY_CPP)
      target_compile_options(${target} PRIVATE -fno-fast-math -frounding-math)
    endif()
  endif()
endfunction()

add_library(msis21 STATIC
  src/model.cpp src/parameters/parm_reader.cpp src/physics/utils.cpp src/physics/gfn.cpp
  src/physics/tfn.cpp src/physics/dfn.cpp src/physics/calc.cpp src/gtd8d.cpp)
add_library(msis21::msis21 ALIAS msis21)
msis21_configure(msis21)
target_include_directories(msis21 PRIVATE src)
target_sources(msis21 PUBLIC FILE_SET HEADERS BASE_DIRS include FILES
  include/msis21/msis21.hpp include/msis21/model.hpp include/msis21/input.hpp
  include/msis21/output.hpp include/msis21/error.hpp include/msis21/legacy.hpp
  include/msis21/options.hpp include/msis21/status.hpp include/msis21/types.hpp
  include/msis21/detail/gtd8d.hpp)
set(msis21_install_targets msis21)

if(MSIS21_BUILD_FRAMES)
  add_library(msis21_frames STATIC src/eop.cpp)
  add_library(msis21::frames ALIAS msis21_frames)
  set_target_properties(msis21_frames PROPERTIES EXPORT_NAME frames)
  msis21_configure(msis21_frames)
  target_compile_definitions(msis21_frames INTERFACE MSIS21_WITH_FRAMES=1)
  target_sources(msis21_frames PUBLIC FILE_SET HEADERS BASE_DIRS include FILES
    include/msis21/constants.hpp include/msis21/coordinates.hpp
    include/msis21/eop.hpp include/msis21/time_transforms.hpp)
  list(APPEND msis21_install_targets msis21_frames)
endif()

## @brief Create a command-line program linked to the model.
# @param name Executable target name.
# @param source Source file containing the entry point.
function(msis21_program name source)
  add_executable(${name} ${source})
  msis21_configure(${name})
  target_link_libraries(${name} PRIVATE msis21::msis21)
endfunction()

if(MSIS21_BUILD_CLI)
  msis21_program(msis21_cli apps/msis_cli.cpp)
  msis21_program(msis21_profile_cli apps/msis_profile_cli.cpp)
  msis21_program(msis21_sample examples/sample.cpp)
endif()
if(MSIS21_BUILD_BENCHMARKS)
  find_package(Threads REQUIRED)
  msis21_program(msis21_benchmark_cli benchmarks/msis_benchmark_cli.cpp)
  target_include_directories(msis21_benchmark_cli PRIVATE apps)
  target_link_libraries(msis21_benchmark_cli PRIVATE Threads::Threads)
endif()
if(MSIS21_BUILD_VALIDATION)
  msis21_program(msis21_compare validation/compare.cpp)
endif()

if(MSIS21_INSTALL)
  include(cmake/install.cmake)
endif()
if(MSIS21_BUILD_TESTS)
  if(PROJECT_IS_TOP_LEVEL)
    include(CTest)
  endif()
  if(BUILD_TESTING)
    add_subdirectory(tests)
  endif()
endif()
