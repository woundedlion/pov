cmake_minimum_required(VERSION 3.29)
include("${CMAKE_CURRENT_LIST_DIR}/gate_selftest.cmake")
hs_gate_workspace("${CALL_GATE}")
file(MAKE_DIRECTORY "${WORK}/tests/alpha")
set(_header [=[#include "tests/alpha/guards.h"
inline int run_alpha_tests() {
  test_guard();
  return 0;
}
]=])
set(_part [=[inline void test_guard() {
  HS_EXPECT_TRUE(true);
}
]=])
file(WRITE "${WORK}/tests/test_alpha.h" "${_header}")
file(WRITE "${WORK}/tests/alpha/guards.h" "${_part}")
file(WRITE "${WORK}/run_tests.cpp" [=[#include "tests/test_alpha.h"
#define HS_TEST_MODULE_LIST(X)
X("alpha", hs_test::alpha::run_alpha_tests, false)
#define HS_TEST_MODULE_ENTRY
]=])

function(check_gate gate should_pass diagnostic)
  hs_run_gate("${gate}" _result _output)
  hs_expect_gate_verdict("${_result}" "${_output}" "${should_pass}" "${diagnostic}")
endfunction()

check_gate("${INCLUDE_GATE}" TRUE "includes match the roster")
check_gate("${CALL_GATE}" TRUE "all 1 case definitions")
file(APPEND "${WORK}/tests/alpha/guards.h" [=[// tests/*.h
inline void test_uncalled() {
  HS_EXPECT_TRUE(true);
}
/** */
]=])
check_gate("${CALL_GATE}" FALSE "test case defined but never reached")
file(WRITE "${WORK}/tests/alpha/guards.h" "${_part}")
file(APPEND "${WORK}/tests/alpha/guards.h" [=[struct Probe {
  static void test_member() {
    HS_EXPECT_TRUE(true);
  }
  static void check_helper() {}
};
]=])
check_gate("${CALL_GATE}" FALSE "test case defined but never reached")
file(WRITE "${WORK}/tests/driver.cpp" "HS_RUN(Probe::test_member);\n")
check_gate("${CALL_GATE}" TRUE "all 2 case definitions")
file(REMOVE "${WORK}/tests/driver.cpp")
file(WRITE "${WORK}/tests/alpha/guards.h" "${_part}")
file(APPEND "${WORK}/tests/alpha/guards.h" "inline int run_sub_tests() { return 0; }\n")
check_gate("${INCLUDE_GATE}" FALSE "module entry point is absent from roster")
file(WRITE "${WORK}/tests/alpha/guards.h" "${_part}")
string(REPLACE "  test_guard();\n" "" _missing_call "${_header}")
file(WRITE "${WORK}/tests/test_alpha.h" "${_missing_call}")
check_gate("${CALL_GATE}" FALSE "test case defined but never reached")
file(WRITE "${WORK}/tests/test_alpha.h" "${_header}")
string(REPLACE "  HS_EXPECT_TRUE(true);\n" "" _missing_assertion "${_part}")
file(WRITE "${WORK}/tests/alpha/guards.h" "${_missing_assertion}")
check_gate("${CALL_GATE}" FALSE "test cases reach no assertion")
set(_static_helper [=[namespace {
  static void assert_guard(int x, int lower, int offset) noexcept;
  static void assert_guard(int x, int lower = {}, int offset = {}) noexcept {
    HS_EXPECT_TRUE(x + offset > lower);
  }
}
inline void test_guard() {
  assert_guard(1);
}
]=])
file(WRITE "${WORK}/tests/alpha/guards.h" "${_static_helper}")
check_gate("${CALL_GATE}" TRUE "all 1 case definitions")
string(REPLACE "HS_EXPECT_TRUE(x + offset > lower);" "" _empty_helper "${_static_helper}")
file(WRITE "${WORK}/tests/alpha/guards.h" "${_empty_helper}")
check_gate("${CALL_GATE}" FALSE "test cases reach no assertion")
file(WRITE "${WORK}/tests/alpha/guards.h" "${_part}")
string(REPLACE "#include \"tests/alpha/guards.h\"\n" "" _missing_include "${_header}")
file(WRITE "${WORK}/tests/test_alpha.h" "${_missing_include}")
check_gate("${INCLUDE_GATE}" FALSE "owner must include its section once")
file(WRITE "${WORK}/tests/test_alpha.h" "${_header}")
string(REPLACE "#include" "/*#include" _commented "${_header}")
string(REPLACE "guards.h\"" "guards.h\"*/" _commented "${_commented}")
file(WRITE "${WORK}/tests/test_alpha.h" "${_commented}")
check_gate("${INCLUDE_GATE}" FALSE "owner must include its section once")
file(WRITE "${WORK}/tests/test_alpha.h" "${_header}")
file(MAKE_DIRECTORY "${WORK}/core/alpha")
file(WRITE "${WORK}/core/alpha/guards.h" "${_part}")
check_gate("${INCLUDE_GATE}" FALSE "section header shadows an engine include")
check_gate("${CALL_GATE}" FALSE "section header shadows an engine include")
file(REMOVE "${WORK}/core/alpha/guards.h")
file(WRITE "${WORK}/tests/test_alpha.h" "${_missing_include}")
file(RENAME "${WORK}/tests/alpha/guards.h" "${WORK}/tests/alpha/guards.hpp")
check_gate("${INCLUDE_GATE}" FALSE "owner must include its section once")
string(REPLACE "guards.h" "guards.hpp" _hpp "${_missing_call}")
file(WRITE "${WORK}/tests/test_alpha.h" "${_hpp}")
check_gate("${CALL_GATE}" FALSE "test case defined but never reached")
string(REPLACE "guards.h" "guards.hpp" _hpp "${_header}")
file(WRITE "${WORK}/tests/test_alpha.h" "${_hpp}")
check_gate("${INCLUDE_GATE}" TRUE "includes match the roster")
check_gate("${CALL_GATE}" TRUE "all 1 case definitions")
file(MAKE_DIRECTORY "${WORK}/tests/effects")
file(WRITE "${WORK}/tests/effects/sample.h" [=[inline void test_effect_sample() {
  HS_EXPECT_TRUE(true);
}
]=])
set(_effect_entry [=[inline int run_effects_tests() {
  run_effect_case_sample();
  return 0;
}
]=])
file(WRITE "${WORK}/tests/test_effects.h" "${_effect_entry}")
file(WRITE "${WORK}/tests/run_effect_cases_sample.cpp" [=[#include "tests/effects/sample.h"
void run_effect_case_sample() {
  test_effect_sample();
}
namespace hs_test::module_runners {
int run_sample_tests() {
  run_effect_case_sample();
  return 0;
}
}
]=])
file(WRITE "${WORK}/run_tests.cpp" [=[#include "tests/test_alpha.h"
#include "tests/test_effects.h"
#define HS_TEST_MODULE_LIST(X)
X("alpha", hs_test::alpha::run_alpha_tests, false)
X("effects", hs_test::effects_tests::run_effects_tests, true)
#define HS_TEST_MODULE_ENTRY
]=])
check_gate("${INCLUDE_GATE}" TRUE "includes match the roster")
check_gate("${CALL_GATE}" TRUE "all 2 case definitions")
string(REPLACE "  run_effect_case_sample();
" "" _missing_effect_call "${_effect_entry}")
file(WRITE "${WORK}/tests/test_effects.h" "${_missing_effect_call}")
check_gate("${CALL_GATE}" FALSE "test_effects.h:test_effect_sample")

hs_gate_workspace("${CALL_GATE}")
file(MAKE_DIRECTORY "${WORK}/tests/color")
set(_modulation_include "#include \"tests/color/modulation.h\"\n")
set(_color_entry [=[#include "tests/color/guards.h"
inline int run_color_tests() {
  test_guard();
  return 0;
}
]=])
file(WRITE "${WORK}/tests/test_color.h" "${_modulation_include}${_color_entry}")
file(WRITE "${WORK}/tests/color/guards.h" "\n")
file(WRITE "${WORK}/tests/color/modulation.h" "${_part}")
file(WRITE "${WORK}/run_tests.cpp" [=[#include "tests/test_color.h"
#define HS_TEST_MODULE_LIST(X)
X("color", hs_test::color::run_color_tests, false)
#define HS_TEST_MODULE_ENTRY
]=])
check_gate("${INCLUDE_GATE}" TRUE "includes match the roster")
check_gate("${CALL_GATE}" TRUE "all 1 case definitions")
file(WRITE "${WORK}/tests/test_color.h" "${_color_entry}")
file(WRITE "${WORK}/tests/color/guards.h" "${_modulation_include}")
check_gate("${INCLUDE_GATE}" FALSE "color/modulation.h: owner must include its section once")
check_gate("${CALL_GATE}" FALSE "color/modulation.h: owner must include its section once")

hs_gate_workspace("${CALL_GATE}")
file(MAKE_DIRECTORY "${WORK}/tests/pattern" "${WORK}/tests/pullback")
file(WRITE "${WORK}/tests/test_pullback.h" "#include \"tests/pattern/fields.h\"\n")
file(WRITE "${WORK}/tests/pattern/fields.h" "#include \"tests/pullback/extra.h\"\n")
file(WRITE "${WORK}/tests/pullback/extra.h" "${_part}")
check_gate("${INCLUDE_GATE}" FALSE "pullback/extra.h: owner must include its section once")
check_gate("${CALL_GATE}" FALSE "pullback/extra.h: owner must include its section once")

# An off-roster header's drivers must be called from another file.
hs_gate_workspace("${CALL_GATE}")
file(WRITE "${WORK}/tests/off_roster_headers.cmake"
  "set(HS_OFF_ROSTER_HEADER_NAMES \"test_offset.h\")\n")
foreach(_driver IN ITEMS run_offset_tests run_offset_cases)
  file(WRITE "${WORK}/tests/test_offset.h" "#pragma once
${_part}inline int ${_driver}() {
  HS_RUN(test_guard);
  return 0;
}
")
  file(WRITE "${WORK}/tests/driver.cpp" "int main() { return ${_driver}(); }\n")
  check_gate("${CALL_GATE}" TRUE "test case call check: all [12] case definitions")
  file(WRITE "${WORK}/tests/driver.cpp" "int main() { return 0; }\n")
  check_gate("${CALL_GATE}" FALSE "test case defined but never reached: test_offset.h:${_driver}")
endforeach()

message(STATUS "test section controls passed")
