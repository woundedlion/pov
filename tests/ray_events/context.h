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
  /// Number of synthetic streams.
  static constexpr size_t STREAM_COUNT = 5;
  /// Fixed head event for each stream.
  std::array<Raycast::Contribution, STREAM_COUNT> heads{};
  /// Whether each stream still has a pending event.
  std::array<bool, STREAM_COUNT> live{true, true, true, true, true};
  /// When true, advancing leaves the stream active at the same head.
  bool stalled = false;
  /** @param i Stream index.
   * @return Whether the stream has a pending event. */
  bool active(size_t i) const { return live[i]; }
  /** @param i Stream index.
   * @return Ray distance to the head event. */
  float distance(size_t i) const { return heads[i].t; }
  /** @param i Stream index.
   * @return Head event for the stream. */
  Raycast::Contribution candidate(size_t i) const { return heads[i]; }
  /** @brief Ends the stream unless stalled.
   * @param i Stream index. */
  void advance(size_t i) { live[i] = stalled; }
};

/** @brief Synthetic streams with one distinct contribution per merge window. */
struct SingleGroupStreams : Streams {
  /// Maximum distinct (identity, material, verified) tuples per merge window.
  static constexpr size_t GROUP_CAPACITY = 1;
};
} // namespace hs_test::ray_event_tests
