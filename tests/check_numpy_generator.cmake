# Check a NumPy generator. CACHE_FILE records a successful local check of INPUTS.
cmake_minimum_required(VERSION 3.29)

execute_process(
  COMMAND "${PYTHON_EXE}" -c "import numpy, sys; print(sys.version); print(numpy.__version__)"
  RESULT_VARIABLE _numpy_rc
  OUTPUT_VARIABLE _runtime ERROR_QUIET)
if(NOT _numpy_rc EQUAL 0)
  if(REQUIRE_GENERATORS)
    message(FATAL_ERROR "${NAME} pin: no numpy, and HS_REQUIRE_GENERATORS is ON")
  endif()
  message(STATUS "${NAME} pin: no numpy; skipping")
  cmake_language(EXIT ${SKIP_CODE})
endif()

# CI always regenerates; local runs reuse only a successful identical check.
if(CACHE_FILE AND NOT REQUIRE_GENERATORS)
  set(_inputs "${GENERATOR}" "${CMAKE_CURRENT_LIST_FILE}" ${INPUTS})
  set(_signature "${PYTHON_EXE};${_runtime};${CMAKE_HOST_SYSTEM}")
  foreach(_input IN LISTS _inputs)
    file(SHA256 "${_input}" _hash)
    string(APPEND _signature ";${_hash}")
  endforeach()
  string(SHA256 _signature "${_signature}")
  if(EXISTS "${CACHE_FILE}")
    file(READ "${CACHE_FILE}" _cached)
    if(_cached STREQUAL _signature)
      message(STATUS "${NAME} pin: identical inputs previously regenerated successfully")
      return()
    endif()
  endif()
endif()

execute_process(
  COMMAND "${PYTHON_EXE}" "${GENERATOR}" --check
  RESULT_VARIABLE _rc
  ERROR_VARIABLE _err)
if(NOT _rc EQUAL 0)
  message(FATAL_ERROR "${GENERATOR} --check failed (${_rc}):\n${_err}")
endif()

if(CACHE_FILE AND NOT REQUIRE_GENERATORS)
  file(WRITE "${CACHE_FILE}" "${_signature}")
endif()
message(STATUS "${NAME} pin: generator --check passed")
