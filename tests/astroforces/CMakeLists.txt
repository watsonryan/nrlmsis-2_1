## @file CMakeLists.txt
# @brief Compile the production Astroforces adapter against an installed NRLMSIS package.
# @author Watson

cmake_minimum_required(VERSION 3.25)
project(msis21_astroforces_check LANGUAGES CXX)

set(ASTROFORCES_SOURCE_DIR "" CACHE PATH "Local Astroforces source checkout")
set(MSIS21_PARM "${CMAKE_CURRENT_SOURCE_DIR}/../../data/msis21.parm" CACHE FILEPATH
    "NRLMSIS 2.1 reference coefficients")
set(provider "${ASTROFORCES_SOURCE_DIR}/libs/space-weather/src/celestrak_csv_provider.cpp")
set(adapter "${ASTROFORCES_SOURCE_DIR}/libs/adapters/src/nrlmsis21_adapter.cpp")
if(NOT EXISTS "${provider}" OR NOT EXISTS "${adapter}")
  message(FATAL_ERROR "Set ASTROFORCES_SOURCE_DIR to a checkout with the migrated NRLMSIS adapter and CelesTrak provider")
endif()
if(NOT EXISTS "${MSIS21_PARM}")
  message(FATAL_ERROR "Set MSIS21_PARM to the reference msis21.parm file")
endif()

# Exercise the installed consumer interface. Compile only the production adapter and provider,
# without configuring unrelated models or downloading their dependencies.
find_package(msis21 0.1 CONFIG REQUIRED COMPONENTS core frames)
add_executable(weather_check weather_check.cpp "${provider}" "${adapter}")
target_include_directories(weather_check PRIVATE
  "${ASTROFORCES_SOURCE_DIR}/libs/adapters/include"
  "${ASTROFORCES_SOURCE_DIR}/libs/core/include"
  "${ASTROFORCES_SOURCE_DIR}/libs/space-weather/include")
target_link_libraries(weather_check PRIVATE msis21::msis21 msis21::frames)
enable_testing()
add_test(NAME astroforces_weather_mapping COMMAND weather_check
  "${CMAKE_CURRENT_SOURCE_DIR}/synthetic.csv" "${MSIS21_PARM}")
