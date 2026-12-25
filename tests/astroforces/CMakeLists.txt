## @file CMakeLists.txt
# @brief Compile the production Astroforces adapter against an installed NRLMSIS package.
# @author Watson

cmake_minimum_required(VERSION 3.25)
project(msis21_astroforces_check LANGUAGES CXX)

set(ASTROFORCES_SOURCE_DIR "" CACHE PATH "Optional local Astroforces 0.3 source tree")
find_package(msis21 0.2 CONFIG REQUIRED COMPONENTS core frames)
set(MSIS21_PARM "${CMAKE_CURRENT_SOURCE_DIR}/../../data/msis21.parm" CACHE FILEPATH
    "NRLMSIS 2.1 reference coefficients")
if(NOT EXISTS "${MSIS21_PARM}")
  message(FATAL_ERROR "Set MSIS21_PARM to the reference msis21.parm file")
endif()
if(ASTROFORCES_SOURCE_DIR)
  set(ASTROFORCES_BUILD_NRLMSIS21 ON)
  add_subdirectory("${ASTROFORCES_SOURCE_DIR}" astroforces EXCLUDE_FROM_ALL)
else()
  find_package(astroforces 0.3 CONFIG REQUIRED COMPONENTS space_weather nrlmsis21)
endif()
add_executable(weather_check weather_check.cpp)
target_compile_features(weather_check PRIVATE cxx_std_23)
target_link_libraries(weather_check PRIVATE astroforces::space_weather astroforces::nrlmsis21)
enable_testing()
add_test(NAME astroforces_weather_mapping COMMAND weather_check
  "${CMAKE_CURRENT_SOURCE_DIR}/synthetic.csv" "${MSIS21_PARM}")
