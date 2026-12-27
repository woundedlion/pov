/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Scoped control of planar pole-run splitting.
 */
#pragma once

#include "core/platform/build_features.h"
#include "core/render/plot/chords.h"

namespace hs_test {

#if HS_ENABLE_TEST_HOOKS
/** @brief Restores the planar pole-run splitting flag on scope exit. */
struct ScopedPoleRunSplit {
  /** @brief Flag value restored on destruction. */
  bool saved = Plot::g_planar_chords_split_pole_runs;
  /** @brief Overrides the flag.
   * @param enabled Whether pole runs split. */
  explicit ScopedPoleRunSplit(bool enabled) {
    Plot::g_planar_chords_split_pole_runs = enabled;
  }
  /** @brief Restores the saved flag. */
  ~ScopedPoleRunSplit() { Plot::g_planar_chords_split_pole_runs = saved; }
  ScopedPoleRunSplit(const ScopedPoleRunSplit &) = delete;
  ScopedPoleRunSplit &operator=(const ScopedPoleRunSplit &) = delete;
};
#endif

} // namespace hs_test
