/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Fixtures for event tracing, stream merging and supersample filtering. */

#include "core/render/ray/shade.h"
#include "core/render/sdf/lattice.h"
#include "core/render/sdf/lattice_trace.h"
#include "tests/test_harness.h"
#include "tests/test_fixture.h"
#include "tests/pixel_test_util.h"

#include <array>

namespace hs_test::ray_event_tests {

/** @brief Synthetic streams with one fixed head event each. */
struct Streams {
  static constexpr size_t STREAM_COUNT = 5;
  std::array<Raycast::Contribution, STREAM_COUNT> heads{};
  std::array<bool, STREAM_COUNT> live{true, true, true, true, true};
  /// When true, advancing leaves the stream active at the same head.
  bool stalled = false;
  bool active(size_t i) const { return live[i]; }
  float distance(size_t i) const { return heads[i].t; }
  Raycast::Contribution candidate(size_t i) const { return heads[i]; }
  void advance(size_t i) { live[i] = stalled; }
};

/** @brief Synthetic streams with a one-event merge group. */
struct SingleGroupStreams : Streams {
  /// Maximum number of events admitted to a merge group.
  static constexpr size_t GROUP_CAPACITY = 1;
};
} // namespace hs_test::ray_event_tests
