# Required Notice: Copyright 2026 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0

cmake_minimum_required(VERSION 3.29)

function(expect_replay_failure name value diagnostic)
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env --unset=HS_FACE_AUDIT_PIX
      --unset=HS_FACE_AUDIT_IMAGES --unset=HS_ISLAMICSTARS_ONLY CI= HS_MESH_CAPTURE_ONLY=3
      HS_REPLAY_PRESET=6 HS_REPLAY_TRANS_SPEED=4 HS_REPLAY_FRAMES=1
      "${name}=${value}" "${TEST_BIN}" effects
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr
    TIMEOUT 60)
  if(NOT "${result}" STREQUAL "1" OR
     NOT "${stdout}${stderr}" MATCHES "${diagnostic}")
    message(FATAL_ERROR "${name}=${value} returned ${result}: ${stdout}${stderr}")
  endif()
endfunction()

expect_replay_failure(HS_FACE_AUDIT_PIX /dev/full
  "pixel audit capture must write and close")
expect_replay_failure(HS_FACE_AUDIT_IMAGES /dev/full
  "image audit capture must write and close")

foreach(lever IN ITEMS HS_MESH_CAPTURE_ONLY HS_ISLAMICSTARS_ONLY)
  foreach(value IN ITEMS "true" "3x" "2147483648")
    expect_replay_failure("${lever}" "${value}" "${lever} must be an integer")
  endforeach()
endforeach()
foreach(frames IN ITEMS "0" "-1" "garbage" "1x" "2147483648")
  expect_replay_failure(HS_REPLAY_FRAMES "${frames}"
    "HS_REPLAY_FRAMES must be a positive integer")
endforeach()
foreach(preset IN ITEMS "six" "-1" "6x")
  expect_replay_failure(HS_REPLAY_PRESET "${preset}"
    "HS_REPLAY_PRESET must be a nonnegative integer")
endforeach()
foreach(speed IN ITEMS "fast" "4x" "nan" "inf" "0.99" "8.01")
  expect_replay_failure(HS_REPLAY_TRANS_SPEED "${speed}"
    "HS_REPLAY_TRANS_SPEED must be a finite number")
endforeach()
