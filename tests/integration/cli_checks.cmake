## @file cli_checks.cmake
# @brief Check CLI output and failure diagnostics from outside the source tree.
# @author Watson

cmake_minimum_required(VERSION 3.25)
# Concurrent runs and retries must not share bad.txt or a stale coefficient file.
string(RANDOM LENGTH 12 suffix)
set(work "${CMAKE_CURRENT_BINARY_DIR}/cli-checks-${suffix}")
file(MAKE_DIRECTORY "${work}")
set(parm --parm "${DATA}/msis21.parm")
set(point 70178 64800 400 0 0 18 150 150 4)

## @brief Run a CLI command with a timeout and verify both output streams.
# @param expected Output pattern on success, failure for a diagnostic or output_failure for exit 4.
# @param ARGN Program and arguments to execute.
function(check_command expected)
  execute_process(COMMAND ${ARGN} WORKING_DIRECTORY "${work}" TIMEOUT 30
                  RESULT_VARIABLE code OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(expected STREQUAL "failure" OR expected STREQUAL "output_failure")
    if(NOT code MATCHES "^[1-9][0-9]*$" OR NOT out STREQUAL "" OR err STREQUAL ""
        OR (expected STREQUAL "output_failure" AND NOT code STREQUAL "4"))
      message(FATAL_ERROR "Expected a diagnostic only from ${ARGN} (exit ${code})\n${out}\n${err}")
    endif()
  elseif(NOT code STREQUAL "0" OR NOT err STREQUAL "" OR NOT out MATCHES "${expected}")
    message(FATAL_ERROR "Unexpected output from ${ARGN} (exit ${code})\n${out}\n${err}")
  endif()
  set(stdout "${out}" PARENT_SCOPE)
endfunction()

# A write to a read-only descriptor can fail as late as the final flush.
if(UNIX)
  set(read_only_stdout /bin/sh -c [=[exec "$@" 1</dev/null]=] sh)
  check_command(output_failure ${read_only_stdout} "${CLI}" ${parm} ${point})
  check_command(output_failure ${read_only_stdout} "${PROFILE}" ${parm} 400 400 1)
  if(SAMPLE)
    check_command(output_failure ${read_only_stdout} "${SAMPLE}" "${DATA}/msis21.parm")
  endif()
  if(BENCHMARK)
    check_command(output_failure ${read_only_stdout} "${BENCHMARK}"
                  ${parm} --inputs "${DATA}/msis2.1_test_in.txt" 1)
  endif()
  foreach(program IN ITEMS "${CLI}" "${PROFILE}" "${BENCHMARK}")
    if(program)
      check_command(output_failure ${read_only_stdout} "${program}" --help)
    endif()
  endforeach()
endif()

check_command("g/cm.3.*cm.-3.*K" "${CLI}" --help)
check_command("^status=Ok.*rho=3[.]3853654[0-9]*e-15 .* t=1[.]1582837[0-9]*e[+]0*3" "${CLI}" ${parm} ${point})
# The independently computed MSISCALC oxygen result distinguishes decimal inputs
# from values rounded to binary32 at the CLI boundary.
check_command(" o=3[.]61309958[0-9]*e[+]0*9 " "${CLI}" ${parm} 70338 71881 52.1 66.3 259.3 13.25 158.3 152.4 5)
check_command("^status=Ok" "${CLI}" ${parm} 70178 64800 1e-99 0 0 18 150 150 4)
check_command(failure "${CLI}" ${point})
check_command(failure "${CLI}" --parm nope ${point})
check_command(failure "${CLI}" ${parm} 70178x 64800 400 0 0 18 150 150 4)
foreach(alt IN ITEMS garbage 400junk 1e50 1e-999 nan inf 2001)
  check_command(failure "${CLI}" ${parm} 70178 64800 ${alt} 0 0 18 150 150 4)
endforeach()

check_command("^# alt_km rho_g_cm3 o_g_cm3 ao_g_cm3 status\n" "${PROFILE}" ${parm} 400 399.9 0.05)
string(REGEX MATCHALL "\n" lines "${stdout}")
list(LENGTH lines nlines)
if(NOT nlines EQUAL 4 OR NOT stdout MATCHES "\n399[.]95 ")
  message(FATAL_ERROR "Lost profile rows or precision\n${stdout}")
endif()
check_command(" NA NA 0\n$" "${PROFILE}" ${parm} 0 0 1)
check_command(failure "${PROFILE}" --parm nope)
check_command(failure "${PROFILE}" ${parm} 400 401 1)
check_command("\n399[.]999999 " "${PROFILE}" ${parm} 400 399.99999 0.000001)
string(REGEX MATCHALL "\n" lines "${stdout}")
list(LENGTH lines nlines)
if(NOT nlines EQUAL 12 OR NOT stdout MATCHES "\n399[.]99999 ")
  message(FATAL_ERROR "Expected 11 distinct millimetre-spaced heights\n${stdout}")
endif()
# Even adjacent binary64 heights need distinct labels in the text output.
check_command("\n399[.]99999999999994 " "${PROFILE}" ${parm} 400 399.99999999999994 5.684341886080802e-14)
# Rounding must not turn a step several times the whole span into an extra row.
foreach(range IN ITEMS "400;399.99999999999994;3e-13" "1e-16;0;4e-16")
  check_command("^# [^\n]*\n[^\n]+\n$" "${PROFILE}" ${parm} ${range})
endforeach()
# The final decimal step can round above the end as well as below it.
check_command("\n0[.]1 [^\n]+\n$" "${PROFILE}" ${parm} 1 0.1 0.3)
foreach(step IN ITEMS 0 -1 1e-24 0.00001 20junk nan inf)
  check_command(failure "${PROFILE}" ${parm} 400 390 ${step})
endforeach()

if(BENCHMARK)
  set(inputs --inputs "${DATA}/msis2.1_test_in.txt")
  check_command("load_us=" "${BENCHMARK}" ${parm} ${inputs} 1)
  foreach(name IN ITEMS single scalar batch profile prepared_profile epoch storm concurrent)
    if(NOT stdout MATCHES "workload=${name} [^\n]*repeats=1 [^\n]*sink=")
      message(FATAL_ERROR "Missing benchmark workload ${name}\n${stdout}")
    endif()
  endforeach()
  check_command(failure "${BENCHMARK}" --parm nope ${inputs} 1)
  check_command(failure "${BENCHMARK}" ${parm} ${inputs} 1junk)
  check_command(failure "${BENCHMARK}" ${parm} ${inputs} 0)
  set(header "iyd sec alt glat glong stl f107a f107 Ap\n")
  foreach(row IN ITEMS "" "70178 64800 400" "70178 64800 400 0 0 18 150 150 4 junk"
                       "70178 64800 400 91 0 18 150 150 4" "70178 64800 400 0 0 18 150 150 nan")
    file(WRITE "${work}/bad.txt" "${header}${row}\n")
    check_command(failure "${BENCHMARK}" ${parm} --inputs bad.txt 1)
  endforeach()
endif()
