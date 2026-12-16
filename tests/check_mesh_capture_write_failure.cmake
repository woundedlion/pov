# Required Notice: Copyright 2026 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0

function(expect_capture_failure output diagnostic)
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env --unset=HS_FACE_AUDIT_PIX
      --unset=HS_FACE_AUDIT_IMAGES CI= HS_MESH_CAPTURE_ONLY=3
      HS_REPLAY_PRESET=6 HS_REPLAY_TRANS_SPEED=4 HS_REPLAY_FRAMES=1
      "${output}=/dev/full" "${TEST_BIN}" effects
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr
    TIMEOUT 60)
  if(NOT "${result}" STREQUAL "1" OR
     NOT "${stdout}${stderr}" MATCHES "${diagnostic} audit capture must write and close")
    message(FATAL_ERROR "${output} returned ${result}: ${stdout}${stderr}")
  endif()
endfunction()

expect_capture_failure(HS_FACE_AUDIT_PIX pixel)
expect_capture_failure(HS_FACE_AUDIT_IMAGES image)

function(expect_replay_failure name value diagnostic)
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env --unset=HS_FACE_AUDIT_PIX
      --unset=HS_FACE_AUDIT_IMAGES CI= HS_MESH_CAPTURE_ONLY=3
      HS_REPLAY_PRESET=6 HS_REPLAY_TRANS_SPEED=4 HS_REPLAY_FRAMES=1
      "${name}=${value}" "${TEST_BIN}" effects
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr
    TIMEOUT 60)
  if(NOT "${result}" STREQUAL "1" OR
     NOT "${stdout}${stderr}" MATCHES "${name} must be a ${diagnostic}")
    message(FATAL_ERROR "${name}=${value} returned ${result}: ${stdout}${stderr}")
  endif()
endfunction()

foreach(frames IN ITEMS "0" "-1" "garbage" "1x" "2147483648")
  expect_replay_failure(HS_REPLAY_FRAMES "${frames}" "positive integer")
endforeach()
foreach(preset IN ITEMS "six" "-1" "6x")
  expect_replay_failure(HS_REPLAY_PRESET "${preset}" "nonnegative integer")
endforeach()
foreach(speed IN ITEMS "fast" "4x" "nan" "inf")
  expect_replay_failure(HS_REPLAY_TRANS_SPEED "${speed}" "finite number")
endforeach()
