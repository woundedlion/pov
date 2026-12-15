/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Host unit tests for the Phantasm synchronization core (hardware/pov_sync.h)
 * — the spec §12 test plan (docs/specs/phantasm_frame_sync_spec.md).
 */
#pragma once

/** @file
 * @brief Shared pov sync test fixtures. */

#include "core/math/periodic.h"
#include "hardware/pov_handoff.h"
#include "hardware/pov_submit_gate.h"
#include "hardware/pov_sync.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <limits>
#include <vector>

namespace hs_test::pov_sync_tests {

using namespace pov::sync;

// ── Ring helpers ────────────────────────────────────────────────────────────

/**
 * @brief Circular distance between two columns on a ring.
 * @param a First column index.
 * @param b Second column index.
 * @param w Ring width (columns per revolution).
 * @return Shortest distance around the ring, in columns, in [0, w/2].
 */
constexpr int32_t circ_dist(int32_t a, int32_t b, int32_t w) {
  const int32_t d = math::wrap_positive(a - b, w);
  return d > w / 2 ? w - d : d;
}

/** @brief Friend access to board state and scheduling for sync tests. */
struct SyncBoardTestAccess {
  /** @param b Board under test.
   * @return Mutable phase tracker. */
  static Flywheel &flywheel(SyncBoard &b) { return b.fly; }
  /** @param b Board under test.
   * @return Mutable effect schedule. */
  static ContentTracker &content(SyncBoard &b) { return b.content_tracker; }
  /** @param b Board under test.
   * @return Outgoing pulse scheduler. */
  static SymbolEmitter &emitter(SyncBoard &b) { return b.emitter; }
  /** @brief Publishes the initial build for a chosen effect.
   * @param b Board under test.
   * @param effect_index Playlist index at boot. */
  static void select_boot_effect(SyncBoard &b, int effect_index) {
    b.content_tracker.effect_index = effect_index;
    b.publish_build(effect_index);
  }
  /** @brief Schedules a due beacon outside the tick loop.
   * @param b Board under test.
   * @param now Board-local cycle count. */
  static void maybe_schedule_beacon(SyncBoard &b, uint32_t now) {
    int32_t position = -1;
    b.maybe_schedule_beacon(now, position);
  }
  /** @param b Board under test.
   * @return Phase tracker. */
  static const Flywheel &flywheel(const SyncBoard &b) { return b.fly; }
  /** @param b Board under test.
   * @return Effect schedule. */
  static const ContentTracker &content(const SyncBoard &b) {
    return b.content_tracker;
  }
  /** @param b Board under test.
   * @return Current phase lock state. */
  static LockState lock(const SyncBoard &b) { return b.fly.lock(); }
  /** @param b Board under test.
   * @return Board protocol settings. */
  static const Config &config(const SyncBoard &b) { return b.protocol_config; }
};

/** @param b Board under test.
 * @return Mutable phase tracker. */
inline Flywheel &flywheel_mut(SyncBoard &b) {
  return SyncBoardTestAccess::flywheel(b);
}
/** @param b Board under test.
 * @return Mutable effect schedule. */
inline ContentTracker &content_mut(SyncBoard &b) {
  return SyncBoardTestAccess::content(b);
}
/** @param b Board under test.
 * @return Phase tracker. */
inline const Flywheel &flywheel(const SyncBoard &b) {
  return SyncBoardTestAccess::flywheel(b);
}
/** @param b Board under test.
 * @return Effect schedule. */
inline const ContentTracker &content(const SyncBoard &b) {
  return SyncBoardTestAccess::content(b);
}
/** @param b Board under test.
 * @return Current phase lock state. */
inline LockState lock(const SyncBoard &b) {
  return SyncBoardTestAccess::lock(b);
}
/** @param b Board under test.
 * @return Board protocol settings. */
inline const Config &config(const SyncBoard &b) {
  return SyncBoardTestAccess::config(b);
}

/** @brief Uses the shipping Phantasm clock, rotor speed and width with
 *  uniform default effect durations.
 * @param effects Playlist length.
 * @return Full-rate Phantasm configuration. */
inline Config shipping_config(int effects = 4) {
  return phantasm_config(600000000u, 480u, 288, effects);
}

constexpr uint32_t PERIOD = 37500000u; /**< Cycles per half-rev at full rate. */
constexpr uint32_t COL = PERIOD / 144u; /**< Cycles per column at full rate. */
constexpr uint64_t REV = 2ull * PERIOD; /**< Cycles per rev at full rate. */

/**
 * @brief Feeds a five-digit beacon train into a board, spaced exactly as
 *        SymbolEmitter::schedule_beacon emits it.
 * @param board Board under test.
 * @param cfg Protocol configuration.
 * @param col Cycles per column at the run's rate.
 * @param start Cycle at which digit 0 opens.
 * @param d The five encoded digits.
 * @return The cycle just past the last digit's trailing gap.
 */
inline uint32_t feed_beacon_train(SyncBoard &board, const Config &cfg,
                                  uint32_t col, uint32_t start,
                                  const uint8_t d[5]) {
  uint32_t f = start;
  for (int i = 0; i < 5; ++i) {
    const uint32_t span =
        static_cast<uint32_t>(d[i] * cfg.beacon_pitch_cols) * col;
    const BurstSnapshot s{static_cast<uint32_t>(d[i]) + 1u, f, f + span};
    board.tick(f + span + static_cast<uint32_t>(cfg.gap_timeout_cols) * col,
               &s);
    f += span + static_cast<uint32_t>(cfg.gap_timeout_cols + 1) * col;
  }
  return f;
}
/**
 * @brief Builds full-rate Phantasm timing with a shortened content cadence.
 * @param effects Number of effects in the test playlist.
 * @return A valid Config.
 */
inline Config test_config(int effects = 4) {
  Config c = shipping_config(effects);
  c.revs_per_effect = 40;
  c.beacon_period_revs = 8;
  c.refractory_revs = 8;
  return c;
}

} // namespace hs_test::pov_sync_tests
