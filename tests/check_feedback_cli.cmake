# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0

cmake_minimum_required(VERSION 3.29)

set(base "${CAPTURE}.cli")
set(alias "${base}.link")
file(COPY_FILE "${CAPTURE}" "${base}")
file(SHA256 "${base}" original)
file(CREATE_LINK "${base}" "${alias}")

function(expect_rejection diagnosis)
  execute_process(COMMAND "${BIN}" ${ARGN} RESULT_VARIABLE status
                  OUTPUT_VARIABLE output ERROR_VARIABLE diagnostic)
  file(SHA256 "${base}" actual)
  if(NOT status STREQUAL "1" OR NOT original STREQUAL actual OR
      NOT "${output}${diagnostic}" MATCHES "${diagnosis}")
    message(FATAL_ERROR "Expected ${diagnosis} with capture preserved: ${ARGN}\n"
      "Got status ${status}, capture ${actual} (expected ${original}): ${output}${diagnostic}")
  endif()
endfunction()

expect_rejection("requires two distinct" --check-comparator "${base}" "${base}")
expect_rejection("requires two distinct" --check-comparator "${base}" "${alias}")
set(missing "${base}.missing")
file(REMOVE "${missing}")
expect_rejection("cannot stat capture" --check-comparator "${base}" "${missing}")
expect_rejection("cannot stat capture" --check-comparator "${missing}" "${base}")
foreach(frames IN ITEMS "12x" "0" "-1" "2147483648")
  expect_rejection("^usage:" --dump "${base}" "${frames}")
endforeach()
foreach(mode IN ITEMS --compare --check-comparator)
  expect_rejection("^usage:" "${mode}" "${base}" "${base}" extra)
endforeach()
file(WRITE "${base}.invalid" "invalid divergence dump")
execute_process(
  COMMAND "${BIN}" --compare "${base}.invalid" "${base}"
  RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE diagnostic)
if(NOT status STREQUAL "1" OR NOT output STREQUAL "" OR
   NOT diagnostic MATCHES "not a divergence dump")
  message(FATAL_ERROR "Expected invalid dump diagnosis on stderr, got ${status}: ${output}${diagnostic}")
endif()
file(REMOVE "${base}.invalid")
file(REMOVE "${alias}" "${base}")
