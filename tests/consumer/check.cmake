## @file check.cmake
# @brief Build and run downstream clients in fresh source and installation trees.
# @author Watson

cmake_minimum_required(VERSION 3.25)
## @brief Stop the consumer test on a failed subprocess.
# @param ARGV Command and arguments.
function(run)
  execute_process(COMMAND ${ARGV} COMMAND_ERROR_IS_FATAL ANY)
endfunction()

# Each run uses a fresh tree so a stale header or package cannot hide a broken install.
string(RANDOM LENGTH 10 suffix)
set(work "${BINARY}/consumer-${suffix}")
file(MAKE_DIRECTORY "${work}")
file(READ "${SOURCE}/examples/sample.cpp" sample)
file(READ "${SOURCE}/README.md" readme)
string(FIND "${readme}" "${sample}" sample_position)
if(sample_position EQUAL -1)
  message(FATAL_ERROR "README.md must contain the tested examples/sample.cpp")
endif()
file(COPY "${SOURCE}/data/msis21.parm" "${SOURCE}/examples/sample.cpp" DESTINATION "${work}")
file(COPY "${SOURCE}/tests/consumer/CMakeLists.txt" "${SOURCE}/tests/consumer/frame_check.cpp" DESTINATION "${work}/project")
set(install_config "")
if(CONFIG)
  set(install_config --config "${CONFIG}")
else()
  set(CONFIG Release)
endif()
run("${CMAKE_COMMAND}" --install "${BINARY}" --prefix "${work}/original" ${install_config})
file(RENAME "${work}/original" "${work}/relocated")
foreach(notice IN ITEMS LICENSE THIRD_PARTY_NOTICES.md nrlmsis2.1_license.txt)
  if(NOT EXISTS "${work}/relocated/${DATA_DIR}/licenses/msis21/${notice}")
    message(FATAL_ERROR "Missing installed notice ${notice}")
  endif()
endforeach()
foreach(mode IN ITEMS installed embedded)
  set(args "-DMSIS21_PREFIX=${work}/relocated" "-DINCLUDE_DIR=${INCLUDE_DIR}"
           "-Dmsis21_DIR=${work}/relocated/${PACKAGE_DIR}" "-DWITH_FRAMES=${WITH_FRAMES}")
  if(mode STREQUAL "embedded")
    set(args "-DMSIS21_SOURCE=${SOURCE}")
  endif()
  run("${CMAKE_COMMAND}" -G "${GENERATOR}" -S "${work}/project" -B "${work}/${mode}"
      "-DCMAKE_CXX_COMPILER=${CXX}" "-DCMAKE_BUILD_TYPE=${CONFIG}"
      "-DSAMPLE=${work}/sample.cpp" "-DPARM=${work}/msis21.parm"
      "-DABSENT=${work}/absent.parm" ${args})
  run("${CMAKE_COMMAND}" --build "${work}/${mode}" --config "${CONFIG}" --parallel 4)
  run("${CMAKE_CTEST_COMMAND}" --test-dir "${work}/${mode}" -C "${CONFIG}"
      --no-tests=error --output-on-failure)
endforeach()
