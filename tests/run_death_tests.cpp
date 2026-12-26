/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Death test module and its child-process entry points.
 */
#include "core/engine/engine.h"

#include "tests/test_death.h"

namespace hs_test::module_runners {

HS_FORWARD_MODULE(death_tests, run_death_tests)

/** @brief Records the executable for death-test children.
 * @param path Invocation path, or null if unavailable. */
void set_death_self_exe(const char *path) { death_tests::set_self_exe(path); }

/** @brief Runs a death case in the child process.
 * @param name Registered case name. */
void run_death_child_case(const char *name) {
  death_tests::run_child_case(name);
}

} // namespace hs_test::module_runners
