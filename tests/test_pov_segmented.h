/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file test_pov_segmented.h
 * @brief Host tests for segmented POV driver logic.
 */
#pragma once

#include "core/render/canvas.h"
#include "hardware/pov_handoff.h"
#include "hardware/pov_segment_map.h"
#include "hardware/pov_segment_frame.h"
#include "hardware/pov_submit_gate.h"
#include "tests/test_fixture.h"
#include "tests/pov_tiling_test_util.h"
#include "tests/test_harness.h"

#include <atomic>
#include <chrono>
#include <thread>
#include <vector>

namespace hs_test {
namespace pov_segmented_tests {

using pov::EffectHandoff;
using pov::decode_segment_id;
using pov::segment_clip;
using pov::segment_clip_applies;
using pov::segment_id_strap_count;
using pov::segment_map;
using pov::segment_pixel_base;
using pov::segment_row_stride;
using pov::SegmentClip;
using pov::SegmentMap;
using pov::segment_x_col;
using pov::segment_y;
using pov::SubmitAction;
using pov::SubmitGate;
using pov::SyncPulseGate;
using pov::window_start_us;

static_assert(window_start_us(0, 480) == 0);
static_assert(window_start_us(1, 480) == 62500);
static_assert(window_start_us(3, 480) == 187500);
static_assert(window_start_us(1, 7) == 4285714);
static_assert(window_start_us(1ULL << 32, 480) == (1ULL << 32) * 62500);
static_assert(pov::segment_presentation_interval(1, 480).t0 == 0);
static_assert(pov::segment_presentation_interval(1, 480).t1 == 62500);
static_assert(pov::segment_presentation_interval(2, 480).t0 == 62500);
static_assert(pov::segment_presentation_interval(2, 480).t1 == 125000);
static_assert(pov::segment_presentation_interval(3, 7).t0 == 8571428);
static_assert(pov::segment_presentation_interval(3, 7).t1 == 12857142);
static_assert(segment_map(1, 288, 4).y_base == 143);
static_assert(segment_map(1, 288, 4).y_step == -1);
static_assert(segment_map(1, 288, 8).y_base == 36);
static_assert(segment_map(2, 288, 8).y_base == 143);
static_assert(segment_map(3, 288, 8).y_base == 107);
static_assert(segment_id_strap_count(8) == 3);
static_assert(decode_segment_id(0b010, 8) == 5);
static_assert(segment_x_col(true, 0, 288) == 144);
static_assert(segment_pixel_base(segment_map(1, 288, 4), 7, 288) ==
              143 * 288 + 7);
static_assert(segment_row_stride(segment_map(1, 288, 4), 288) == -288);
static_assert(segment_row_stride(segment_map(0, 288, 4), 288) == 288);
static_assert(segment_clip(segment_map(0, 288, 4), true, 288, 4, 288).x0 == 0);
static_assert(segment_clip(segment_map(0, 288, 4), true, 288, 4, 288).x1 ==
              144);
static_assert(segment_clip(segment_map(2, 288, 4), true, 288, 4, 288).x0 ==
              144);
static_assert(segment_clip(segment_map(1, 288, 4), true, 288, 4, 288).y0 == 72);

/**
 * @brief Assert the N segments tile both arm columns exactly once at column @p x.
 * @param S Total LED count across all segments.
 * @param N Number of segments.
 * @param w Canvas width in columns (rotation resolution).
 * @param x Rotation column sampled by arm A (arm B samples (x+w/2)%w).
 * @details The N segments must tile exactly the two sampled columns, each row
 * covered once.
 */
inline void check_tiling(int S, int N, int w, int x) {
  HS_CONTEXT("rotation column", x);
  const int pps = S / N;
  const int rows = S / 2;
  const int col_a = x;
  const int col_b = (x + w / 2) % w;

  std::vector<int> cover(static_cast<size_t>(w) * rows, 0);
  int writes = 0;

  for (int seg = 0; seg < N; ++seg) {
    const SegmentMap m = segment_map(seg, S, N);
    const int x_col = segment_x_col(m.arm_b, x, w);
    HS_EXPECT_TRUE(x_col >= 0 && x_col < w);
    if (x_col < 0 || x_col >= w)
      continue; // keep an out-of-range column out of the cover grid

    int prev_y = -1;
    for (int i = 0; i < pps; ++i) {
      const int y = segment_y(m, i);
      HS_EXPECT_TRUE(y >= 0 && y < rows);
      if (y < 0 || y >= rows)
        continue;
      // The accumulated stride recurrence must equal segment_y per pixel.
      const int off =
          segment_pixel_base(m, x_col, w) + i * segment_row_stride(m, w);
      HS_EXPECT_EQ(off, y * w + x_col);
      // Interior ordering: rows advance by the segment's unit y_step, so a
      // scrambled-but-bijective interior fails here, not just covered-once.
      if (i > 0)
        HS_EXPECT_EQ(y - prev_y, m.y_step);
      prev_y = y;
      cover[static_cast<size_t>(x_col) * rows + y]++;
      ++writes;
    }
  }

  HS_EXPECT_EQ(writes, S);

  check_arm_column_coverage(cover, w, rows, col_a, col_b);
}

/**
 * @brief Verify per-segment SegmentMap fields for the 4-segment layout.
 */
inline void test_segment_derivation() {
  // Phantasm config: N=4, S=288 -> ROWS=144, PPS=72.
  const int S = 288, N = 4;

  const SegmentMap s0 = segment_map(0, S, N); // arm A, top
  HS_EXPECT_FALSE(s0.arm_b);
  HS_EXPECT_EQ(s0.y_base, 0);
  HS_EXPECT_EQ(s0.y_step, 1);

  const SegmentMap s1 = segment_map(1, S, N); // arm A, bottom (reversed)
  HS_EXPECT_FALSE(s1.arm_b);
  HS_EXPECT_EQ(s1.y_base, 143);
  HS_EXPECT_EQ(s1.y_step, -1);

  const SegmentMap s2 = segment_map(2, S, N); // arm B, top
  HS_EXPECT_TRUE(s2.arm_b);
  HS_EXPECT_EQ(s2.y_base, 0);
  HS_EXPECT_EQ(s2.y_step, 1);

  const SegmentMap s3 = segment_map(3, S, N); // arm B, bottom (reversed)
  HS_EXPECT_TRUE(s3.arm_b);
  HS_EXPECT_EQ(s3.y_base, 143);
  HS_EXPECT_EQ(s3.y_step, -1);

  // Strip endpoints: the top strip runs N pole (y=0) -> junction (y=PPS-1);
  // the bottom strip runs S pole (y=ROWS-1) -> junction (y=ROWS-PPS), reversed.
  HS_EXPECT_EQ(segment_y(s0, 0), 0);
  HS_EXPECT_EQ(segment_y(s0, 71), 71);
  HS_EXPECT_EQ(segment_y(s1, 0), 143);
  HS_EXPECT_EQ(segment_y(s1, 71), 72);
}

/**
 * @brief Verify every row band and strip direction in the 8-segment layout.
 */
inline void test_eight_segment_derivation() {
  const int S = 288;
  const int N = 8;
  const int EXPECTED_BASE[N] = {0, 36, 143, 107, 0, 36, 143, 107};
  const int EXPECTED_STEP[N] = {1, 1, -1, -1, 1, 1, -1, -1};

  for (int seg = 0; seg < N; ++seg) {
    const SegmentMap m = segment_map(seg, S, N);
    HS_EXPECT_EQ(m.arm_b, seg >= N / 2);
    HS_EXPECT_EQ(m.y_base, EXPECTED_BASE[seg]);
    HS_EXPECT_EQ(m.y_step, EXPECTED_STEP[seg]);
  }

  HS_EXPECT_EQ(segment_y(segment_map(0, S, N), 35), 35);
  HS_EXPECT_EQ(segment_y(segment_map(1, S, N), 35), 71);
  HS_EXPECT_EQ(segment_y(segment_map(2, S, N), 35), 108);
  HS_EXPECT_EQ(segment_y(segment_map(3, S, N), 35), 72);
}

/**
 * @brief Verify strap counts and active-low decoding for every supported mode.
 */
inline void test_segment_id_straps() {
  HS_EXPECT_EQ(segment_id_strap_count(2), 1);
  HS_EXPECT_EQ(segment_id_strap_count(4), 2);
  HS_EXPECT_EQ(segment_id_strap_count(8), 3);

  for (int id = 0; id < 8; ++id) {
    const int raw = (~id) & 7;
    HS_EXPECT_EQ(decode_segment_id(raw, 8), id);
  }
  for (int id = 0; id < 4; ++id) {
    const int raw = (~id) & 3;
    HS_EXPECT_EQ(decode_segment_id(raw, 4), id);
  }
  for (int id = 0; id < 2; ++id) {
    const int raw = (~id) & 1;
    HS_EXPECT_EQ(decode_segment_id(raw, 2), id);
  }
}

/**
 * @brief Verify arm-B column offset and wrap behavior.
 * @details Arm-B columns sit half an image (w/2) ahead of the rotation column
 * and wrap modulo w; arm A samples the column unshifted.
 */
inline void test_arm_b_offset() {
  const int W = 288;
  HS_EXPECT_EQ(segment_x_col(false, 0, W), 0);
  HS_EXPECT_EQ(segment_x_col(false, 17, W), 17);
  HS_EXPECT_EQ(segment_x_col(true, 0, W), 144);
  HS_EXPECT_EQ(segment_x_col(true, 144, W), 0);   // wraps to the seam
  HS_EXPECT_EQ(segment_x_col(true, 287, W), 143); // (287 + 144) % 288
}

/**
 * @brief Verify per-window clip rectangles tile the canvas for one layout.
 * @param S Total LED count.
 * @param N Segment count.
 * @param w Canvas width.
 */
inline void check_segment_clips(int S, int N, int w) {
  const int rows = S / 2;
  const int pps = S / N;

  for (bool arm_a_left : {true, false}) {
    HS_CONTEXT("segments, arm A left", N, arm_a_left);
    std::vector<int> cover(static_cast<size_t>(w) * rows, 0);
    for (int seg = 0; seg < N; ++seg) {
      const SegmentMap m = segment_map(seg, S, N);
      const SegmentClip c = segment_clip(m, arm_a_left, S, N, w);

      const bool valid_bounds = 0 <= c.x0 && c.x0 <= c.x1 && c.x1 <= w &&
                                0 <= c.y0 && c.y0 <= c.y1 && c.y1 <= rows;
      HS_EXPECT_TRUE(valid_bounds);
      if (!valid_bounds)
        continue;

      HS_EXPECT_EQ(c.x1 - c.x0, w / 2);
      HS_EXPECT_EQ(c.y1 - c.y0, pps);
      const int expected_y0 = m.y_step > 0 ? m.y_base : m.y_base - (pps - 1);
      HS_EXPECT_EQ(c.y0, expected_y0);
      const int rotation_start = arm_a_left ? 0 : w / 2;
      for (int rotation = rotation_start; rotation < rotation_start + w / 2;
           ++rotation) {
        const int sampled_column = segment_x_col(m.arm_b, rotation, w);
        HS_EXPECT_GE(sampled_column, c.x0);
        HS_EXPECT_LT(sampled_column, c.x1);
      }

      for (int y = c.y0; y < c.y1; ++y)
        for (int x = c.x0; x < c.x1; ++x)
          cover[static_cast<size_t>(x) * rows + y]++;
    }
    for (size_t i = 0; i < cover.size(); ++i)
      HS_EXPECT_EQ(cover[i], 1);
  }
}

/**
 * @brief Verify clips for every supported segment count.
 */
inline void test_segment_clip() {
  check_segment_clips(/*S=*/288, /*N=*/2, /*w=*/288);
  check_segment_clips(/*S=*/288, /*N=*/4, /*w=*/288);
  check_segment_clips(/*S=*/288, /*N=*/8, /*w=*/288);
}

/**
 * @brief The clip gate keeps the full canvas for any effect that reads
 *        cross-segment or prior-frame state, from the Effect flags the driver
 *        consults.
 */
inline void test_segment_clip_applies() {
  static_assert(segment_clip_applies(false, false));
  static_assert(!segment_clip_applies(true, false));
  static_assert(!segment_clip_applies(false, true));
  static_assert(!segment_clip_applies(true, true));

  {
    StubEffect plain(8, 4, EffectConfig{});
    HS_EXPECT_TRUE(segment_clip_applies(plain));
  }
  {
    StubEffect persisting(8, 4, {.persist = true});
    HS_EXPECT_FALSE(segment_clip_applies(persisting));
  }
  {
    StubEffect full(8, 4, {.full_frame = true});
    HS_EXPECT_FALSE(segment_clip_applies(full));
  }
}

/// Address-only payload for ownership checks.
struct FakeEffect {};

/// Observable events in a flywheel wake.
enum class WakeStep : uint8_t {
  LOW,
  TICK,
  HIGH,
  BUILD_GEN,
  ADVANCE,
  ENVELOPE,
  SUBMIT,
};

/// Effect stub that records display advances.
struct WakeEffect {
  std::vector<WakeStep> *steps = nullptr; ///< Wake event log.

  /// Records a display advance.
  void advance_display() { steps->push_back(WakeStep::ADVANCE); }
};

/// Scripted decisions for one flywheel tick.
struct WakeActions {
  bool pulse = false;         ///< Request a sync pulse.
  bool commit = false;        ///< Epoch deadline reached.
  bool join_boundary = false; ///< ZERO crossing on the join grid.
  bool dark = false;          ///< Request black output.
  bool flip = false;          ///< Open a display window.
  bool zero_crossing = false; ///< Opening flip crossed ZERO.
  int32_t render_column = -1; ///< Column to submit, or negative if idle.
  uint32_t flip_count = 1;    ///< Accepted boundaries on a flip.
  uint32_t adoption_flip = 1; ///< One-based commit or join flip index.
};

/// Exception marking the end of a failed commit.
struct CommitFailureExit {};

/// Non-returning commit policy that inspects pulse state before exit.
struct NoreturnCommitFailure {
  SyncPulseGate *sync_pulse;    ///< Pulse gate under test.
  bool *settled_before_failure; ///< Receives the deferred-low flag.

  /// Captures the pulse state and throws CommitFailureExit.
  [[noreturn]] void operator()() const {
    *settled_before_failure = sync_pulse->low_deferred();
    throw CommitFailureExit{};
  }
};

/**
 * @brief Teardown handshake: request, then ISR service acks and drops the live
 * pointer.
 */
inline void test_release_handshake() {
  EffectHandoff<FakeEffect> h;
  FakeEffect e;
  h.adopt(&e, 7);
  HS_EXPECT_EQ(h.live(), &e);

  h.request_release();
  HS_EXPECT_FALSE(h.release_complete()); // req bumped, not yet acked
  HS_EXPECT_EQ(h.live(), &e);            // ISR still holds it until serviced

  h.service_release();
  HS_EXPECT_TRUE(h.release_complete());
  HS_EXPECT_EQ(h.live(), nullptr); // dropped before the foreground frees it

  // A second service with no outstanding request is a no-op.
  h.service_release();
  HS_EXPECT_TRUE(h.release_complete());
  HS_EXPECT_EQ(h.live(), nullptr);
}

/**
 * @brief Two release requests before a single service still reconcile.
 * @details The ack copies the whole request count, so one service clears the
 * backlog.
 */
inline void test_release_backlog_reconciles() {
  EffectHandoff<FakeEffect> h;
  FakeEffect e;
  h.adopt(&e, 1);
  h.request_release();
  h.request_release();
  HS_EXPECT_FALSE(h.release_complete());
  h.service_release();
  HS_EXPECT_TRUE(h.release_complete());
  HS_EXPECT_EQ(h.live(), nullptr);
}

/**
 * @brief Commit adopts the pending effect matching the local build request.
 */
inline void test_commit_adopt_matching_gen() {
  EffectHandoff<FakeEffect> h;
  FakeEffect e;
  h.publish(&e, 42);

  const auto p = h.pending_acquire();
  HS_EXPECT_EQ(p.effect, &e);
  HS_EXPECT_EQ(p.gen, 42u);
  HS_EXPECT_TRUE(h.committable(p, 42));
  HS_EXPECT_FALSE(h.committable(p, 43));

  h.adopt(p.effect, p.gen);
  HS_EXPECT_EQ(h.live(), &e);
  HS_EXPECT_TRUE(h.consumed(42));
  HS_EXPECT_FALSE(h.consumed(41));
}

/**
 * @brief Commit guard rejects a never-published or cleared pending slot.
 */
inline void test_commit_guard_rejects_empty_and_cleared() {
  EffectHandoff<FakeEffect> h;
  const auto empty = h.pending_acquire();
  HS_EXPECT_EQ(empty.effect, nullptr);
  HS_EXPECT_FALSE(h.committable(empty, 0));

  FakeEffect e;
  h.publish(&e, 5);
  h.clear_pending();
  const auto cleared = h.pending_acquire();
  HS_EXPECT_EQ(cleared.effect, nullptr);
  HS_EXPECT_FALSE(h.committable(cleared, 5));
}

/**
 * @brief Join adopts the requested build only once.
 */
inline void test_join_adopt_and_gen_gating() {
  EffectHandoff<FakeEffect> h;
  FakeEffect e;
  h.publish(&e, 9);

  const auto p = h.pending_acquire();
  HS_EXPECT_FALSE(h.joinable(p, 8));
  HS_EXPECT_TRUE(h.joinable(p, 9));

  h.adopt(p.effect, p.gen);
  HS_EXPECT_EQ(h.live(), &e);

  // Already consumed: the same generation must not re-adopt.
  const auto again = h.pending_acquire();
  HS_EXPECT_FALSE(h.joinable(again, 9));
}

/**
 * @brief Full teardown→publish→commit cycle across two generations.
 * @details No live effect is adopted while a release is outstanding.
 */
inline void test_full_handoff_cycle() {
  EffectHandoff<FakeEffect> h;
  FakeEffect e1, e2;

  // Generation 1 goes live.
  h.publish(&e1, 1);
  auto p1 = h.pending_acquire();
  HS_EXPECT_TRUE(h.committable(p1, 1));
  h.adopt(p1.effect, p1.gen);
  HS_EXPECT_EQ(h.live(), &e1);
  HS_EXPECT_TRUE(h.consumed(1));

  int step = 0;
  FakeEffect *built = pov::rebuild_effect(
      h, 2,
      [&] {
        HS_EXPECT_EQ(step++, 0);
        HS_EXPECT_FALSE(h.release_complete());
        HS_EXPECT_EQ(h.pending_acquire().effect, nullptr);
        h.service_release();
        const auto wake = h.apply_wake({.commit = true, .build_gen = 1});
        HS_EXPECT_FALSE(wake.adopted);
        HS_EXPECT_EQ(h.live(), nullptr);
      },
      [&] {
        HS_EXPECT_EQ(step++, 1);
        HS_EXPECT_EQ(h.live(), nullptr);
        HS_EXPECT_EQ(h.pending_acquire().effect, nullptr);
      },
      [&] {
        HS_EXPECT_EQ(step++, 2);
        return &e2;
      },
      [&](auto publish) {
        HS_EXPECT_EQ(step++, 3);
        HS_EXPECT_EQ(h.pending_acquire().effect, nullptr);
        publish();
        HS_EXPECT_EQ(h.pending_acquire().effect, &e2);
      });
  HS_EXPECT_EQ(built, &e2);
  HS_EXPECT_EQ(step, 4);
  auto p2 = h.pending_acquire();
  HS_EXPECT_EQ(p2.effect, &e2);
  HS_EXPECT_TRUE(h.committable(p2, 2));
  h.adopt(p2.effect, p2.gen);
  HS_EXPECT_EQ(h.live(), &e2);
  HS_EXPECT_TRUE(h.consumed(2));
}

/**
 * @brief The display window starts at index zero with arm A on the left.
 */
inline void test_default_display_window() {
  EffectHandoff<FakeEffect> h;
  const auto window = h.current_window();
  HS_EXPECT_EQ(window.index, 0u);
  HS_EXPECT_TRUE(window.arm_a_left);
}

/**
 * @brief The flywheel ISR's per-wake handoff sequence.
 * @details Pins the teardown handshake ahead of the adopt, the join arm's dark
 * gate, the window publish ahead of the reported advance, and the live re-read
 * after the adopt.
 */
inline void test_apply_wake_sequence() {
  FakeEffect e1, e2;

  // Teardown handshake first: a release outstanding at a commit deadline must
  // not drop the effect this wake adopts.
  {
    EffectHandoff<FakeEffect> h;
    h.adopt(&e1, 1);
    h.request_release();
    h.publish(&e2, 2);
    const auto w = h.apply_wake({.commit = true, .build_gen = 2});
    HS_EXPECT_TRUE(h.release_complete());
    HS_EXPECT_TRUE(w.commit_ok);
    HS_EXPECT_TRUE(w.adopted);
    HS_EXPECT_EQ(w.live, &e2);
    HS_EXPECT_EQ(h.live(), &e2);
  }

  {
    EffectHandoff<FakeEffect> h;
    h.adopt(&e1, 41);
    h.publish(&e2, 42);
    const auto w =
        h.apply_wake({.commit = true, .dark = true, .build_gen = 42});
    HS_EXPECT_TRUE(w.commit_ok);
    HS_EXPECT_TRUE(w.adopted);
    HS_EXPECT_EQ(w.live, &e2);
    HS_EXPECT_EQ(h.live(), &e2);
    HS_EXPECT_TRUE(w.dark);
  }

  // Commit deadline with nothing committable: no adopt, caller traps.
  {
    EffectHandoff<FakeEffect> h;
    const auto w = h.apply_wake({.commit = true, .build_gen = 3});
    HS_EXPECT_FALSE(w.commit_ok);
    HS_EXPECT_FALSE(w.adopted);
    HS_EXPECT_EQ(w.live, nullptr);
    HS_EXPECT_TRUE(w.dark);
  }

  {
    EffectHandoff<FakeEffect> h;
    h.publish(&e1, 4);
    const auto blocked =
        h.apply_wake({.join_boundary = true, .dark = true, .build_gen = 4});
    HS_EXPECT_FALSE(blocked.adopted);
    HS_EXPECT_EQ(h.live(), nullptr);

    const auto stale = h.apply_wake({.join_boundary = true, .build_gen = 5});
    HS_EXPECT_FALSE(stale.adopted);

    const auto joined = h.apply_wake({.join_boundary = true, .build_gen = 4});
    HS_EXPECT_TRUE(joined.adopted);
    HS_EXPECT_EQ(joined.live, &e1);
    HS_EXPECT_FALSE(joined.dark);

    // Already consumed: an occupied board does not re-join.
    const auto again = h.apply_wake({.join_boundary = true, .build_gen = 4});
    HS_EXPECT_FALSE(again.adopted);
  }

  {
    EffectHandoff<FakeEffect> h;
    h.adopt(&e1, 4);
    h.publish(&e2, 5);
    const auto occupied = h.apply_wake({.join_boundary = true, .build_gen = 5});
    HS_EXPECT_FALSE(occupied.adopted);
    HS_EXPECT_TRUE(occupied.dark);
    HS_EXPECT_EQ(h.live(), &e1);
  }

  // The window half is published within the wake that reports the advance, so
  // the foreground released by advance_display() reads this wake's crossing.
  {
    EffectHandoff<FakeEffect> h;
    h.adopt(&e1, 6);
    const auto half =
        h.apply_wake({.flip = true, .zero_crossing = false, .build_gen = 6});
    HS_EXPECT_TRUE(half.advance);
    HS_EXPECT_FALSE(h.current_window().arm_a_left);
    HS_EXPECT_EQ(h.current_window().index, 1u);
    const auto zero = h.apply_wake(
        {.flip = true, .zero_crossing = true, .build_gen = 6, .flip_count = 3});
    HS_EXPECT_TRUE(zero.advance);
    HS_EXPECT_TRUE(h.current_window().arm_a_left);
    HS_EXPECT_EQ(h.current_window().index, 4u);

    // A wake with no flip neither advances nor republishes the window.
    const auto still = h.apply_wake({.build_gen = 6});
    HS_EXPECT_FALSE(still.advance);
    HS_EXPECT_TRUE(h.current_window().arm_a_left);
    HS_EXPECT_EQ(h.current_window().index, 4u);

    h.publish(&e2, 7);
    const auto commit = h.apply_wake({.commit = true,
                                      .flip = true,
                                      .zero_crossing = false,
                                      .build_gen = 7,
                                      .flip_count = 3,
                                      .adoption_flip = 2});
    HS_EXPECT_TRUE(commit.adopted);
    HS_EXPECT_FALSE(h.current_window().arm_a_left);
    HS_EXPECT_EQ(h.current_window().index, 1u);
  }

  // live is read after the adopt: an effect taken live this wake flips this
  // wake, and the matching generation can render immediately.
  {
    EffectHandoff<FakeEffect> h;
    h.publish(&e1, 7);
    const auto w = h.apply_wake({.commit = true,
                                 .dark = false,
                                 .flip = true,
                                 .zero_crossing = true,
                                 .build_gen = 7});
    HS_EXPECT_TRUE(w.adopted);
    HS_EXPECT_TRUE(w.advance);
    HS_EXPECT_FALSE(w.dark);

    // A live effect still flips through the dark commit window.
    const auto blanked =
        h.apply_wake({.dark = true, .flip = true, .build_gen = 7});
    HS_EXPECT_TRUE(blanked.advance);
    HS_EXPECT_TRUE(blanked.dark);

    // Released: nothing to advance, and the gate goes dark.
    h.request_release();
    const auto empty =
        h.apply_wake({.flip = true, .zero_crossing = true, .build_gen = 7});
    HS_EXPECT_FALSE(empty.advance);
    HS_EXPECT_TRUE(empty.dark);
    HS_EXPECT_EQ(empty.live, nullptr);
  }
}

/** @brief run_wake_sequence orders one wake's sync pin, tick, adopt, advance, envelope and submit. */
inline void test_composed_wake_sequence() {
  std::vector<WakeStep> steps;
  WakeEffect effect{&steps};
  EffectHandoff<WakeEffect> handoff;
  SubmitGate submit_gate;
  SyncPulseGate sync_pulse;

  handoff.publish(&effect, 9);
  HS_EXPECT_FALSE(sync_pulse.settle(/*pulse=*/true, /*did_render=*/false));

  pov::run_wake_sequence(
      sync_pulse, submit_gate, handoff,
      pov::WakeHooks{
          .tick =
              [&] {
                steps.push_back(WakeStep::TICK);
                return WakeActions{.pulse = true,
                                   .commit = true,
                                   .flip = true,
                                   .zero_crossing = true,
                                   .render_column = 17,
                                   .flip_count = 3,
                                   .adoption_flip = 2};
              },
          .build_gen =
              [&] {
                steps.push_back(WakeStep::BUILD_GEN);
                return 9u;
              },
          .drive_sync =
              [&](bool high) {
                steps.push_back(high ? WakeStep::HIGH : WakeStep::LOW);
              },
          .commit_failure = [] { HS_EXPECT_TRUE(false); },
          .set_envelope =
              [&](WakeEffect *live, int32_t column) {
                HS_EXPECT_EQ(live, &effect);
                HS_EXPECT_EQ(column, 17);
                steps.push_back(WakeStep::ENVELOPE);
              },
          .submit =
              [&](SubmitAction action, WakeEffect *live, int32_t column) {
                HS_EXPECT_EQ(action, SubmitAction::COLUMN);
                HS_EXPECT_EQ(live, &effect);
                HS_EXPECT_EQ(column, 17);
                steps.push_back(WakeStep::SUBMIT);
                return true;
              },
          .advance = [](WakeEffect *effect) { effect->advance_display(); },
      });

  const std::vector<WakeStep> expected = {
      WakeStep::LOW,       WakeStep::TICK,    WakeStep::HIGH,
      WakeStep::BUILD_GEN, WakeStep::ADVANCE, WakeStep::ENVELOPE,
      WakeStep::SUBMIT,    WakeStep::LOW,
  };
  HS_EXPECT_EQ(steps.size(), expected.size());
  for (size_t i = 0; i < steps.size() && i < expected.size(); ++i)
    HS_EXPECT_EQ(steps[i], expected[i]);
  HS_EXPECT_EQ(handoff.live(), &effect);
  HS_EXPECT_EQ(handoff.current_window().index, 1u);
  HS_EXPECT_FALSE(sync_pulse.low_deferred());
  HS_EXPECT_FALSE(submit_gate.resubmit_pending());
}

/** @brief A missed commit settles a same-wake pulse before its policy runs. */
inline void test_commit_failure_settles_sync_pulse() {
  {
    EffectHandoff<WakeEffect> handoff;
    SubmitGate submit_gate;
    SyncPulseGate sync_pulse;
    bool sync_high = false;
    bool settled_before_failure = false;

    pov::run_wake_sequence(
        sync_pulse, submit_gate, handoff,
        pov::WakeHooks{
            .tick = [] { return WakeActions{.pulse = true, .commit = true}; },
            .build_gen = [] { return 4u; },
            .drive_sync = [&](bool high) { sync_high = high; },
            .commit_failure =
                [&] { settled_before_failure = sync_pulse.low_deferred(); },
            .set_envelope = [](WakeEffect *,
                               int32_t) { HS_EXPECT_TRUE(false); },
            .submit =
                [](SubmitAction, WakeEffect *, int32_t) {
                  HS_EXPECT_TRUE(false);
                  return false;
                },
            .advance = [](WakeEffect *effect) { effect->advance_display(); },
        });

    HS_EXPECT_TRUE(settled_before_failure);
    HS_EXPECT_TRUE(sync_pulse.low_deferred());
    HS_EXPECT_TRUE(sync_high);
    if (sync_pulse.take_deferred_low())
      sync_high = false;
    HS_EXPECT_FALSE(sync_high);
    HS_EXPECT_FALSE(sync_pulse.low_deferred());
  }

  {
    EffectHandoff<WakeEffect> handoff;
    SubmitGate submit_gate;
    SyncPulseGate sync_pulse;
    bool settled_before_failure = false;
    bool escaped = false;

    try {
      pov::run_wake_sequence(
          sync_pulse, submit_gate, handoff,
          pov::WakeHooks{
              .tick = [] { return WakeActions{.pulse = true, .commit = true}; },
              .build_gen = [] { return 4u; },
              .drive_sync = [](bool) {},
              .commit_failure =
                  NoreturnCommitFailure{&sync_pulse, &settled_before_failure},
              .set_envelope = [](WakeEffect *,
                                 int32_t) { HS_EXPECT_TRUE(false); },
              .submit =
                  [](SubmitAction, WakeEffect *, int32_t) {
                    HS_EXPECT_TRUE(false);
                    return false;
                  },
              .advance = [](WakeEffect *effect) { effect->advance_display(); },
          });
    } catch (const CommitFailureExit &) {
      escaped = true;
    }

    HS_EXPECT_TRUE(escaped);
    HS_EXPECT_TRUE(settled_before_failure);
    HS_EXPECT_TRUE(sync_pulse.low_deferred());
  }
}

/// Stamps the active clip with the frame number in red.
class PhaseEffect : public Effect {
public:
  /** @brief Configures the test effect's frame requirements.
   * @param clipped_clear Whether clearing may stop at the clip boundary.
   * @param full_frame Whether rendering needs the entire canvas.
   * @param persist Whether pixels persist between frames.
   * @param skip Whether the effect may skip frames. */
  explicit PhaseEffect(bool clipped_clear, bool full_frame = false,
                       bool persist = false, bool skip = false)
      : Effect(8, 4,
               EffectConfig{.persist = persist,
                            .full_frame = full_frame,
                            .reads_outside_band = !clipped_clear,
                            .can_skip_frames = skip}) {}

  /// Paints the current clip with a new stamp.
  void draw_frame() override {
    Canvas canvas(*this);
    paint(canvas);
  }

  /** @return Latest frame stamp, or zero before drawing. */
  [[nodiscard]] uint16_t last_stamp() const { return stamp; }

private:
  void paint(Canvas &canvas) {
    ++stamp;
    const ClipRegion bounds = clip();
    for (int y = bounds.y_start; y < bounds.y_end; ++y)
      for (int x = bounds.x_start; x < bounds.x_end; ++x)
        canvas(x, y) = Pixel(stamp, 0, 0);
  }

  uint16_t stamp = 0;
};

/// Source of the display window at buffer release.
inline EffectHandoff<Effect> *phase_handoff = nullptr;
inline int phase_segment_id = 0;    ///< Segment under test.
inline int phase_segment_count = 4; ///< Segments in the test layout.

/// Binds the buffer-ready hook's segment context for one test scope.
struct PhaseSegmentScope {
  /** @brief Selects a segment for phase checks.
   * @param handoff Source of display windows.
   * @param id Zero-based segment index.
   * @param count Total segments. */
  PhaseSegmentScope(EffectHandoff<Effect> &handoff, int id, int count) {
    phase_handoff = &handoff;
    phase_segment_id = id;
    phase_segment_count = count;
  }

  /// Resets the test layout and releases the handoff reference.
  ~PhaseSegmentScope() {
    phase_handoff = nullptr;
    phase_segment_id = 0;
    phase_segment_count = 4;
  }
};

/** @brief Computes the active segment's clip.
 * @param arm_a_left Whether arm A sweeps the left half.
 * @return Segment bounds for this window. */
inline SegmentClip phase_clip(bool arm_a_left) {
  return segment_clip(segment_map(phase_segment_id, 8, phase_segment_count),
                      arm_a_left, 8, phase_segment_count, 8);
}

/** @brief Applies the selected window's clip.
 * @param effect Effect to clip.
 * @param arm_a_left Whether arm A sweeps the left half. */
inline void set_phase_clip(Effect &effect, bool arm_a_left) {
  const SegmentClip clip = phase_clip(arm_a_left);
  effect.set_clip(clip.y0, clip.y1, clip.x0, clip.x1);
}

/** @brief Selects the clip at buffer release.
 * @param effect Effect about to render. */
inline void prepare_phase_clip(Effect &effect) {
  const SegmentMap map = segment_map(phase_segment_id, 8, phase_segment_count);
  pov::prepare_segment_frame(effect, map, 8, phase_segment_count,
                             phase_handoff->current_window());
}

/** @brief Checks the displayed stamp in opposite half-windows.
 * @param effect Source of displayed pixels.
 * @param stamp Expected frame stamp.
 * @param arm_a_left Whether arm A sweeps the left half.
 * @return Whether only the active half has the stamp at the probe row. */
inline bool phase_frame_matches(const PhaseEffect &effect, uint16_t stamp,
                                bool arm_a_left) {
  const SegmentClip clip = phase_clip(arm_a_left);
  const int opposite_x = (clip.x0 + 4) % 8;
  return effect.get_pixel(clip.x0, clip.y0).r == stamp &&
         effect.get_pixel(opposite_x, clip.y0).r != stamp;
}

/** @brief Probes the displayed frame outside the clip.
 * @param effect Source of displayed pixels.
 * @param arm_a_left Whether arm A sweeps the left half.
 * @return Whether the opposite half retains a nonzero stamp. */
inline bool phase_frame_keeps_offband(const PhaseEffect &effect,
                                      bool arm_a_left) {
  const SegmentClip clip = phase_clip(arm_a_left);
  return effect.get_pixel((clip.x0 + 4) % 8, clip.y0).r != 0;
}

/// Clip-phase scheduler totals.
struct PhaseRun {
  int frames = 0;       ///< Displayed frames checked.
  int mismatches = 0;   ///< Frames stamped for the wrong window.
  int offband_kept = 0; ///< Correctly phased frames retaining off-band pixels.
};

/**
 * @brief Scores one displayed frame's clip phase and off-band residue.
 * @param result Run totals.
 * @param effect Effect after the flip.
 * @param stamp Stamp of the displayed frame.
 * @param arm_a_left Arm the displayed window sweeps.
 * @param expect_mismatch Whether the frame was clipped for another window.
 * @param clipped_clear Whether the effect clears only its clip.
 * @details The residue is read only from a correctly phased frame: a
 * mispainted half puts fresh pixels where the seed is sampled.
 */
inline void score_phase_frame(PhaseRun &result, const PhaseEffect &effect,
                              uint16_t stamp, bool arm_a_left,
                              bool expect_mismatch, bool clipped_clear) {
  ++result.frames;
  const bool mismatch = !phase_frame_matches(effect, stamp, arm_a_left);
  HS_EXPECT_EQ(mismatch, expect_mismatch);
  if (mismatch) {
    ++result.mismatches;
    return;
  }
  const bool offband = phase_frame_keeps_offband(effect, arm_a_left);
  HS_EXPECT_EQ(offband, clipped_clear);
  if (offband)
    ++result.offband_kept;
}

/** @brief Waits for a handoff within the test deadline.
 * @tparam Done Completion predicate type.
 * @param done True once the wait can end.
 * @return False on timeout. */
template <typename Done> [[nodiscard]] bool spin_until(Done &&done) {
  const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::seconds(30);
  while (!done()) {
    if (std::chrono::steady_clock::now() >= deadline)
      return false;
    std::this_thread::yield();
  }
  return true;
}

/** @brief Simulates alternating display windows.
 * @param post_wait Whether to choose the clip after buffer release.
 * @param clipped_clear Whether to clear only the active clip.
 * @return Frame counts and clip-phase results. */
inline PhaseRun run_phase_scheduler(bool post_wait, bool clipped_clear) {
  PhaseRun result;
  EffectHandoff<Effect> handoff;
  PhaseEffect effect(clipped_clear);
  const PhaseSegmentScope phase(handoff, 0, 4);

  // Seed both buffers full-canvas: only a whole-buffer clear can erase what
  // lands outside the segment clips the run then uses.
  effect.set_clip(0, 4, 0, 8);
  effect.draw_frame();
  effect.advance_display();
  effect.draw_frame();
  effect.advance_display();

  bool selected_arm = true;
  effect.set_scheduled_frame(1);
  set_phase_clip(effect, selected_arm);
  effect.draw_frame();
  if (post_wait)
    effect.set_buffer_ready_hook(prepare_phase_clip);
  handoff.adopt(&effect, 1);

  effect.advance_display();
  {
    HS_CONTEXT("flip", 0);
    score_phase_frame(result, effect, effect.last_stamp(), true, false,
                      clipped_clear);
  }

  selected_arm = !handoff.current_window().arm_a_left;
  if (!post_wait)
    set_phase_clip(effect, selected_arm);
  effect.draw_frame();

  for (int flip = 1; flip < 16; ++flip) {
    HS_CONTEXT("flip", flip);
    const uint16_t queued_stamp = effect.last_stamp();
    const bool queued_arm = selected_arm;
    selected_arm = !handoff.current_window().arm_a_left;
    if (!post_wait)
      set_phase_clip(effect, selected_arm);

    std::atomic<bool> draw_returned{false};
    const unsigned long spins_before = Canvas::buffer_free_spin_count();
    std::thread foreground([&] {
      effect.draw_frame();
      draw_returned.store(true, std::memory_order_release);
    });

    HS_EXPECT_TRUE(spin_until([&] {
      return Canvas::buffer_free_spin_count() != spins_before ||
             draw_returned.load(std::memory_order_acquire);
    }));
    HS_EXPECT_FALSE(draw_returned.load(std::memory_order_acquire));

    const bool zero_crossing = (flip % 2) == 0;
    handoff.apply_wake(
        {.flip = true, .zero_crossing = zero_crossing, .build_gen = 1});
    effect.advance_display();
    foreground.join();

    score_phase_frame(result, effect, queued_stamp, zero_crossing,
                      !post_wait && queued_arm != zero_crossing, clipped_clear);
  }

  effect.set_buffer_ready_hook(nullptr);
  return result;
}

/**
 * @brief Verifies segment clipping is selected after buffer acquisition.
 * @details Every draw blocks on the displayed buffer. A clip sampled before
 * the block targets the window the draw began in, so it shows the
 * alternating-window phase error; the buffer-ready hook never does. The
 * clip-only clear leaves the seed outside the band intact where the
 * whole-buffer clear erases it.
 */
inline void test_clip_phase_after_buffer_release() {
  const PhaseRun pre_wait = run_phase_scheduler(false, false);
  HS_EXPECT_GT(pre_wait.mismatches, 0);
  HS_EXPECT_EQ(pre_wait.offband_kept, 0);

  const PhaseRun generic = run_phase_scheduler(true, false);
  HS_EXPECT_EQ(generic.mismatches, 0);
  HS_EXPECT_EQ(generic.offband_kept, 0);

  const PhaseRun clipped_clear = run_phase_scheduler(true, true);
  HS_EXPECT_EQ(clipped_clear.mismatches, 0);
  HS_EXPECT_EQ(clipped_clear.offband_kept, clipped_clear.frames);
}

/**
 * @brief preserve_segment_half retains the inactive arm half's previous image
 *        across 0-5 missed flips, then shows the new half beside it.
 */
inline void test_segment_half_survives_missed_boundaries() {
  for (bool clipped_clear : {false, true}) {
    for (int count : {2, 4, 8}) {
      for (int id = 0; id < count; ++id) {
        for (bool target_left : {false, true}) {
          for (int missed = 0; missed <= 5; ++missed) {
            HS_CONTEXT("segments", count);
            HS_CONTEXT("segment", id);
            HS_CONTEXT("missed windows", missed);
            HS_CONTEXT("clipped clear", clipped_clear);
            HS_CONTEXT("target left", target_left);
            PhaseEffect effect(clipped_clear);
            const SegmentMap map = segment_map(id, 8, count);
            const SegmentClip clip =
                segment_clip(map, target_left, 8, count, 8);
            effect.set_clip(clip.y0, clip.y1, 0, 8);
            effect.draw_frame();
            effect.advance_display();
            effect.set_buffer_complete_hook(pov::preserve_segment_half);
            EffectHandoff<Effect> handoff;
            handoff.apply_wake({.flip = true, .zero_crossing = !target_left});
            handoff.adopt(&effect, 1);
            HS_EXPECT_EQ(handoff.current_window().arm_a_left, !target_left);
            effect.set_clip(clip.y0, clip.y1, clip.x0, clip.x1);
            {
              Canvas canvas(effect);
              HS_EXPECT_FALSE(canvas.fixed_display_band());
              for (int y = clip.y0; y < clip.y1; ++y)
                for (int x = 0; x < 8; ++x)
                  canvas(x, y) =
                      Pixel(x >= clip.x0 && x < clip.x1 ? 2 : 9, 0, 0);
              for (int boundary = 0; boundary < missed; ++boundary) {
                const bool left =
                    boundary % 2 == 0 ? target_left : !target_left;
                const auto wake =
                    handoff.apply_wake({.flip = true, .zero_crossing = left});
                HS_EXPECT_EQ(handoff.current_window().arm_a_left, left);
                if (wake.advance)
                  wake.live->advance_display();
                for (int y = clip.y0; y < clip.y1; ++y)
                  for (int x = 0; x < 8; ++x)
                    HS_EXPECT_EQ(effect.get_pixel(x, y).r, 1);
              }
            }
            const auto wake = handoff.apply_wake(
                {.flip = true,
                 .zero_crossing =
                     missed % 2 == 0 ? target_left : !target_left});
            HS_EXPECT_EQ(handoff.current_window().arm_a_left,
                         missed % 2 == 0 ? target_left : !target_left);
            if (wake.advance)
              wake.live->advance_display();
            for (int y = clip.y0; y < clip.y1; ++y)
              for (int x = 0; x < 8; ++x)
                HS_EXPECT_EQ(effect.get_pixel(x, y).r,
                             x >= clip.x0 && x < clip.x1 ? 2 : 1);
          }
        }
      }
    }
  }
}

/** @brief Segments catch up at column wakes without publishing future or in-flight frames. */
inline void test_late_segment_publication() {
  for (bool clipped_clear : {false, true}) {
    for (int count : {2, 4, 8}) {
      for (int id = 0; id < count; ++id) {
        for (int missed = 0; missed <= 5; ++missed) {
          for (bool initial_left : {false, true}) {
            HS_CONTEXT("segments", count);
            HS_CONTEXT("segment", id);
            HS_CONTEXT("missed windows", missed);
            HS_CONTEXT("clipped clear", clipped_clear);
            HS_CONTEXT("initial left", initial_left);
            EffectHandoff<Effect> handoff;
            const PhaseSegmentScope phase(handoff, id, count);
            PhaseEffect effect(clipped_clear);
            const SegmentMap map = segment_map(id, 8, count);
            const SegmentClip band = segment_clip(map, true, 8, count, 8);
            pov::SyncPulseGate pulse;
            pov::SubmitGate submit;
            bool left = initial_left;
            uint32_t window_index = 0;
            auto wake = [&](bool boundary, bool initial = false) {
              if (boundary && !initial) {
                ++window_index;
                left = !left;
              }
              pov::run_wake_sequence(
                  pulse, submit, handoff,
                  pov::WakeHooks{
                      .tick =
                          [&] {
                            return WakeActions{.commit = initial,
                                               .flip = boundary,
                                               .zero_crossing = left,
                                               .render_column = 1};
                          },
                      .build_gen = [] { return 1u; },
                      .drive_sync = [](bool) {},
                      .commit_failure = [] {},
                      .set_envelope = [](Effect *, int32_t) {},
                      .submit =
                          [&](SubmitAction action, Effect *e, int32_t) {
                            HS_EXPECT_EQ(action, SubmitAction::COLUMN);
                            pov::publish_segment_frame(*e, handoff);
                            return true;
                          },
                      .advance =
                          [&](Effect *e) {
                            pov::publish_segment_frame(*e, handoff);
                          },
                  });
            };
            pov::prime_segment_frame(effect, band, prepare_phase_clip);
            handoff.publish(&effect, 1);
            wake(true, true);
            HS_EXPECT_TRUE(effect.buffer_free());
            uint16_t expected[2] = {1, 1};
            for (uint16_t stamp = 2; stamp <= 9; ++stamp) {
              const bool target_left = initial_left != ((stamp - 1) % 2 != 0);
              const bool pixel_left = map.arm_b ? !target_left : target_left;
              {
                Canvas canvas(effect);
                HS_EXPECT_EQ(canvas.scheduled_frame(), stamp);
                const ClipRegion clip = canvas.clip();
                HS_EXPECT_EQ(clip.x_start, pixel_left ? 0 : 4);
                for (int y = clip.y_start; y < clip.y_end; ++y)
                  for (int x = clip.x_start; x < clip.x_end; ++x)
                    canvas(x, y) = Pixel(stamp, 0, 0);
                if (stamp == 2) {
                  for (int skip = 0; skip < missed; ++skip) {
                    wake(true);
                    HS_EXPECT_EQ(effect.get_pixel(0, band.y0).r, expected[0]);
                    HS_EXPECT_EQ(effect.get_pixel(4, band.y0).r, expected[1]);
                  }
                }
              }
              const bool due = stamp <= window_index + 1;
              wake(false);
              HS_EXPECT_EQ(effect.buffer_free(), due);
              if (!due) {
                HS_EXPECT_EQ(effect.get_pixel(0, band.y0).r, expected[0]);
                HS_EXPECT_EQ(effect.get_pixel(4, band.y0).r, expected[1]);
                wake(true);
              }
              HS_EXPECT_TRUE(effect.buffer_free());
              expected[pixel_left ? 0 : 1] = stamp;
              for (int y = band.y0; y < band.y1; ++y)
                for (int x = 0; x < 8; ++x)
                  HS_EXPECT_EQ(effect.get_pixel(x, y).r, expected[x / 4]);
            }
          }
        }
      }
    }
  }
}

/** @brief Skipping effects clip and publish into the next open window. */
inline void test_skip_frame_targets_next_window() {
  constexpr int SEGMENTS = 4;
  for (int id = 0; id < SEGMENTS; ++id) {
    for (int missed = 0; missed <= 5; ++missed) {
      HS_CONTEXT("segment", id);
      HS_CONTEXT("missed windows", missed);
      EffectHandoff<Effect> handoff;
      const PhaseSegmentScope phase(handoff, id, SEGMENTS);
      PhaseEffect effect(true, false, false, true);
      const SegmentMap map = segment_map(id, 8, SEGMENTS);
      const SegmentClip band = segment_clip(map, true, 8, SEGMENTS, 8);
      pov::prime_segment_frame(effect, band, prepare_phase_clip);
      handoff.adopt(&effect, 1);
      pov::publish_segment_frame(effect, handoff);
      HS_EXPECT_TRUE(effect.buffer_free());

      const auto flip = [&] {
        handoff.apply_wake(
            {.flip = true,
             .zero_crossing = !handoff.current_window().arm_a_left});
      };
      for (int n = 0; n < missed; ++n)
        flip();

      effect.draw_frame();
      const pov::DisplayWindow open = handoff.current_window();
      const int next_x = segment_sweeps_left(map, !open.arm_a_left) ? 0 : 4;
      HS_EXPECT_EQ(effect.scheduled_frame(), open.index + 2);
      HS_EXPECT_EQ(effect.clip().x_start, next_x);

      pov::publish_segment_frame(effect, handoff);
      HS_EXPECT_FALSE(effect.buffer_free());
      HS_EXPECT_EQ(effect.get_pixel(next_x, band.y0).r, 1);
      flip();
      pov::publish_segment_frame(effect, handoff);
      HS_EXPECT_TRUE(effect.buffer_free());
      HS_EXPECT_EQ(effect.get_pixel(next_x, band.y0).r, 2);
    }
  }
}

/** @brief Full-frame and persistent effects publish when due on either arm half. */
inline void test_segment_publication_exclusions() {
  for (bool full_frame : {false, true}) {
    for (bool persist : {false, true}) {
      if (!full_frame && !persist)
        continue;
      for (bool left : {false, true}) {
        EffectHandoff<Effect> handoff;
        PhaseEffect effect(true, full_frame, persist);
        effect.set_clip(0, 4, 0, 4);
        effect.set_scheduled_frame(2);
        effect.draw_frame();
        pov::publish_segment_frame(effect, handoff);
        HS_EXPECT_FALSE(effect.buffer_free());
        handoff.apply_wake({.flip = true, .zero_crossing = left});
        pov::publish_segment_frame(effect, handoff);
        HS_EXPECT_TRUE(effect.buffer_free());
        HS_EXPECT_EQ(effect.get_pixel(0, 0).r, 1);
      }
    }
  }
}

/** @brief Catch-up preserves both feedback buffers through normal draws. */
inline void test_segment_feedback_catch_up() {
  class FeedbackEffect : public Effect {
  public:
    FeedbackEffect()
        : Effect(8, 4, {.full_frame = true, .replaces_frame = true}) {}

    void draw_frame() override {
      Canvas canvas(*this);
      const Pixel *previous = canvas.prev_data();
      for (int i = 0; i < 32; ++i) {
        const uint32_t color = 2u * previous[(i + 1) % 32].r + canvas(i).r +
                               canvas.frame_number() + i;
        canvas(i) = Pixel(static_cast<uint16_t>(color), 0, 0);
      }
    }
  };

  auto render = [](int missed) {
    EffectHandoff<Effect> handoff;
    const PhaseSegmentScope phase(handoff, 0, 4);
    FeedbackEffect effect;
    pov::prime_segment_frame(effect, phase_clip(true), prepare_phase_clip);
    pov::publish_segment_frame(effect, handoff);
    for (uint32_t logical = 2; logical <= 9; ++logical) {
      effect.draw_frame();
      HS_EXPECT_EQ(effect.scheduled_frame(), logical);
      const auto flip = [&] {
        handoff.apply_wake(
            {.flip = true,
             .zero_crossing = !handoff.current_window().arm_a_left});
      };
      if (logical == 2)
        for (int n = 0; n < missed; ++n)
          flip();
      if (logical > handoff.current_window().index + 1)
        flip();
      pov::publish_segment_frame(effect, handoff);
      HS_EXPECT_TRUE(effect.buffer_free());
    }
    HS_EXPECT_EQ(handoff.current_window().index, 8u);
    return std::vector<Pixel>(effect.display_buffer(),
                              effect.display_buffer() + 32);
  };
  const auto reference = render(0);
  for (int missed : {1, 2, 5})
    HS_EXPECT_TRUE(render(missed) == reference);
}

/** @brief Publication predicates run only for completed, pending frames. */
inline void test_pending_frame_publication_predicate() {
  PhaseEffect effect(true);
  int calls = 0;
  auto accept = [&] {
    ++calls;
    return true;
  };
  effect.advance_display_if(accept);
  HS_EXPECT_EQ(calls, 0);
  {
    Canvas canvas(effect);
    effect.advance_display_if(accept);
    HS_EXPECT_EQ(calls, 0);
  }
  effect.advance_display_if([] { return false; });
  HS_EXPECT_FALSE(effect.buffer_free());
  effect.advance_display_if(accept);
  HS_EXPECT_EQ(calls, 1);
  HS_EXPECT_TRUE(effect.buffer_free());
  effect.advance_display_if(accept);
  HS_EXPECT_EQ(calls, 1);
}

/** @brief Segment priming fixes the display band and fills both arm halves. */
inline void test_prime_segment_frame() {
  EffectHandoff<Effect> handoff;
  const PhaseSegmentScope phase(handoff, 0, 4);
  PhaseEffect effect(true);
  const SegmentClip clip = phase_clip(true);
  pov::prime_segment_frame(effect, clip, prepare_phase_clip);
  effect.advance_display();
  for (int y = clip.y0; y < clip.y1; ++y)
    for (int x = 0; x < 8; ++x)
      HS_EXPECT_EQ(effect.get_pixel(x, y).r, 1);

  effect.draw_frame();
  effect.advance_display();
  for (int y = clip.y0; y < clip.y1; ++y)
    for (int x = 0; x < 8; ++x)
      HS_EXPECT_EQ(effect.get_pixel(x, y).r, x >= 4 ? 2 : 1);
  effect.set_buffer_ready_hook(nullptr);
  effect.set_buffer_complete_hook(nullptr);
  Canvas canvas(effect);
  HS_EXPECT_TRUE(canvas.fixed_display_band());
}

/** @brief Full-frame and persistent effects keep their whole canvas during segment draws. */
inline void test_segment_clip_exclusions() {
  EffectHandoff<Effect> handoff;
  const PhaseSegmentScope phase(handoff, 0, 4);
  for (bool full_frame : {false, true}) {
    for (bool persist : {false, true}) {
      if (!full_frame && !persist)
        continue;
      HS_CONTEXT("full frame, persist", full_frame, persist);
      PhaseEffect effect(true, full_frame, persist);
      pov::prime_segment_frame(effect, phase_clip(true), prepare_phase_clip);
      effect.advance_display();
      effect.draw_frame();
      effect.advance_display();
      HS_EXPECT_EQ(effect.clip().x_start, 0);
      HS_EXPECT_EQ(effect.clip().x_end, 8);
      HS_EXPECT_EQ(effect.clip().y_start, 0);
      HS_EXPECT_EQ(effect.clip().y_end, 4);
      for (int y = 0; y < 4; ++y)
        for (int x = 0; x < 8; ++x)
          HS_EXPECT_EQ(effect.get_pixel(x, y).r, 2);
      Canvas canvas(effect);
      HS_EXPECT_FALSE(canvas.fixed_display_band());
    }
  }
}

/** @brief Payload whose access is ordered only by EffectHandoff. */
struct HandoffCell {
  uint32_t gen = 0;   ///< Published generation.
  uint32_t check = 0; ///< Checksum of the published generation.
};

/** @brief Computes the handoff payload checksum.
 * @param gen Published generation.
 * @return Expected checksum. */
inline uint32_t handoff_check(uint32_t gen) { return gen * 2654435761u + 17u; }

/** @brief Result of a two-thread handoff run. */
struct HandoffRun {
  int adopted = 0;        ///< Successful adoptions.
  int live_reads = 0;     ///< Reads of the live payload.
  int payload_faults = 0; ///< Generation and checksum mismatches.
  bool timed_out = false; ///< Waiting for consumption timed out.
};

/**
 * @brief Drives publish/adopt and the teardown handshake from two real threads.
 * @param generations Number of generations to publish.
 * @return Adoption, read, checksum and timeout results.
 * @details Reuses one payload slot so TSan observes the protocol's ordering
 * between the ISR's reads and the foreground's next write.
 */
inline HandoffRun run_concurrent_handoff(int generations) {
  HandoffRun result;
  EffectHandoff<HandoffCell> handoff;
  HandoffCell cell;
  std::atomic<uint32_t> build_gen{0};
  std::atomic<bool> stop{false};
  std::atomic<int> adopted{0};
  std::atomic<int> live_reads{0};
  std::atomic<int> payload_faults{0};

  std::thread isr([&] {
    while (!stop.load(std::memory_order_relaxed)) {
      const auto wake = handoff.apply_wake(
          {.join_boundary = true,
           .flip = true,
           .zero_crossing = true,
           .build_gen = build_gen.load(std::memory_order_relaxed)});
      if (wake.adopted)
        adopted.fetch_add(1, std::memory_order_relaxed);
      if (wake.live != nullptr) {
        const uint32_t gen = wake.live->gen;
        const uint32_t check = wake.live->check;
        live_reads.fetch_add(1, std::memory_order_relaxed);
        if (check != handoff_check(gen))
          payload_faults.fetch_add(1, std::memory_order_relaxed);
      }
      std::this_thread::yield();
    }
  });

  for (int g = 1; g <= generations && !result.timed_out; ++g) {
    const uint32_t gen = static_cast<uint32_t>(g);
    const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(30);
    pov::rebuild_effect(
        handoff, gen,
        [&] {
          HS_CHECK(std::chrono::steady_clock::now() < deadline,
                   "concurrent handoff release timed out");
          std::this_thread::yield();
        },
        [] {},
        [&] {
          cell.gen = gen;
          cell.check = handoff_check(gen);
          build_gen.store(gen, std::memory_order_relaxed);
          return &cell;
        },
        [](auto &&publish) { publish(); });
    if (!spin_until([&] { return handoff.consumed(gen); }))
      result.timed_out = true;
  }

  stop.store(true, std::memory_order_relaxed);
  isr.join();

  result.adopted = adopted.load(std::memory_order_relaxed);
  result.live_reads = live_reads.load(std::memory_order_relaxed);
  result.payload_faults = payload_faults.load(std::memory_order_relaxed);
  return result;
}

/** @brief Runs the acquire/release protocol against a concurrent ISR thread. */
inline void test_handoff_release_acquire_across_threads() {
  constexpr int GENERATIONS = 32;
  const HandoffRun run = run_concurrent_handoff(GENERATIONS);
  HS_EXPECT_FALSE(run.timed_out);
  HS_EXPECT_EQ(run.adopted, GENERATIONS);
  HS_EXPECT_GE(run.live_reads, GENERATIONS);
  HS_EXPECT_EQ(run.payload_faults, 0);
}

/**
 * @brief A column dropped on DMA overrun is re-submitted on the next wake.
 * @details The flywheel reports render_column < 0 for the remaining wakes of a
 * column it has already decided to draw; the retry re-submits the frame still
 * packed in back_frame() until the transport takes it.
 */
inline void test_submit_retries_dropped_column() {
  SubmitGate g;

  const SubmitAction first = g.choose(/*dark=*/false, /*render_column=*/5);
  HS_EXPECT_EQ(first, SubmitAction::COLUMN);
  HS_EXPECT_FALSE(g.settle(first, /*accepted=*/false)); // overrun drop
  HS_EXPECT_TRUE(g.resubmit_pending());

  // Same column, so the flywheel offers nothing new: retry rather than idle.
  const SubmitAction retry = g.choose(false, -1);
  HS_EXPECT_EQ(retry, SubmitAction::RESUBMIT);
  HS_EXPECT_FALSE(g.settle(retry, false)); // still busy
  HS_EXPECT_TRUE(g.resubmit_pending());

  const SubmitAction retry2 = g.choose(false, -1);
  HS_EXPECT_EQ(retry2, SubmitAction::RESUBMIT);
  HS_EXPECT_TRUE(g.settle(retry2, true));
  HS_EXPECT_FALSE(g.resubmit_pending());

  // Nothing outstanding: an idempotent wake submits nothing.
  HS_EXPECT_EQ(g.choose(false, -1), SubmitAction::NONE);
  HS_EXPECT_FALSE(g.settle(SubmitAction::NONE, false));
}

/**
 * @brief An accepted column leaves nothing to retry, and a fresh column wins.
 * @details Once the arm advances, the time-correct column supersedes the stale
 * packed one — the driver must never back-fill
 * (phantasm_frame_sync_spec.md §4.1).
 */
inline void test_submit_fresh_column_supersedes_retry() {
  SubmitGate g;
  HS_EXPECT_TRUE(g.settle(g.choose(false, 5), true));
  HS_EXPECT_FALSE(g.resubmit_pending());

  HS_EXPECT_FALSE(g.settle(g.choose(false, 6), false));
  HS_EXPECT_TRUE(g.resubmit_pending());

  // The arm advanced before the retry wake: pack column 7, drop column 6.
  const SubmitAction fresh = g.choose(false, 7);
  HS_EXPECT_EQ(fresh, SubmitAction::COLUMN);
  HS_EXPECT_TRUE(g.settle(fresh, true));
  HS_EXPECT_FALSE(g.resubmit_pending());
}

/**
 * @brief The fail-dark black frame latches only once the transport accepts it.
 * @details The latch clears again on the first lit wake.
 */
inline void test_submit_dark_latch_gates_on_acceptance() {
  SubmitGate g;

  const SubmitAction dropped = g.choose(/*dark=*/true, 12);
  HS_EXPECT_EQ(dropped, SubmitAction::BLACK);
  HS_EXPECT_FALSE(g.settle(dropped, false));
  HS_EXPECT_FALSE(g.dark_latched());

  const SubmitAction again = g.choose(true, 12);
  HS_EXPECT_EQ(again, SubmitAction::BLACK);
  HS_EXPECT_TRUE(g.settle(again, true));
  HS_EXPECT_TRUE(g.dark_latched());

  // Latched: the rest of the dark window costs no transport traffic.
  HS_EXPECT_EQ(g.choose(true, 12), SubmitAction::NONE);
  HS_EXPECT_TRUE(g.dark_latched());

  HS_EXPECT_EQ(g.choose(false, 0), SubmitAction::COLUMN);
  HS_EXPECT_FALSE(g.dark_latched());
}

/**
 * @brief Going dark discards a pending image-column retry.
 * @details The black frame repacks the same back buffer, and a column from
 * before the dark window is stale by the time the display lights again.
 */
inline void test_submit_dark_discards_pending_column() {
  SubmitGate g;
  HS_EXPECT_FALSE(g.settle(g.choose(false, 12), false));
  HS_EXPECT_TRUE(g.resubmit_pending());

  HS_EXPECT_EQ(g.choose(true, 12), SubmitAction::BLACK);
  HS_EXPECT_FALSE(g.resubmit_pending());
}

/**
 * @brief Records the production wake sequence's sync-pin writes.
 */
struct SyncPinTrace {
  SyncPulseGate gate;       ///< Sync pulse timing state.
  std::vector<bool> writes; /**< Pin writes in order; true = HIGH. */
  bool high = false;        /**< Pin level after the last write. */

  SubmitGate submit_gate;            ///< Column retry and dark latch state.
  EffectHandoff<WakeEffect> handoff; ///< Live effect ownership.
  std::vector<WakeStep> steps;       ///< Recorded effect events.
  WakeEffect effect{&steps};         ///< Payload for the simulated ISR.

  /** @brief Initializes a sync trace.
   * @param adopt Whether to start with a live effect. */
  explicit SyncPinTrace(bool adopt = true) {
    if (adopt) {
      handoff.publish(&effect, 1u);
      handoff.apply_wake({.commit = true, .build_gen = 1u});
    }
  }

  /** @brief Runs a wake and checks the submission.
   * @param pulse Whether the tick requests a pulse.
   * @param accepted Simulated submission result.
   * @param expected Expected submit action.
   * @param render_column Requested column, or negative if idle. */
  void wake(bool pulse, bool accepted,
            SubmitAction expected = SubmitAction::COLUMN,
            int32_t render_column = 0) {
    int submits = 0;
    pov::run_wake_sequence(
        gate, submit_gate, handoff,
        pov::WakeHooks{
            .tick =
                [=] {
                  return WakeActions{.pulse = pulse,
                                     .render_column = render_column};
                },
            .build_gen = [] { return 1u; },
            .drive_sync = [this](bool level) { drive(level); },
            .commit_failure = [] {},
            .set_envelope = [](WakeEffect *live,
                               int32_t) { HS_EXPECT_TRUE(live != nullptr); },
            .submit =
                [&](SubmitAction action, WakeEffect *, int32_t) {
                  ++submits;
                  HS_EXPECT_EQ(action, expected);
                  return accepted;
                },
            .advance = [](WakeEffect *effect) { effect->advance_display(); },
        });
    HS_EXPECT_EQ(submits, expected == SubmitAction::NONE ? 0 : 1);
  }

  /** @brief Records a sync write.
   * @param level True for HIGH. */
  void drive(bool level) {
    writes.push_back(level);
    high = level;
  }

  /** @brief Reads a recorded sync level.
   * @param i Zero-based write index.
   * @return True for HIGH, false for LOW or a missing write. */
  bool at(size_t i) const { return i < writes.size() && writes[i]; }
};

/**
 * @brief A pulse on a wake that renders is widthed and dropped in that wake.
 * @details The rising edge precedes the LED work
 * (phantasm_frame_sync_spec.md §5.2), so the render is what gives the pulse
 * its width; the pin is LOW again before the ISR returns.
 */
inline void test_sync_pulse_widthed_by_render() {
  SyncPinTrace t;
  t.wake(/*pulse=*/true, /*accepted=*/true);

  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(2));
  HS_EXPECT_TRUE(t.at(0));
  HS_EXPECT_FALSE(t.at(1));
  HS_EXPECT_FALSE(t.high);
  HS_EXPECT_FALSE(t.gate.low_deferred());

  // The next wake has nothing to complete, so it touches the pin not at all.
  t.wake(false, false);
  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(2));
}

/**
 * @brief A pulse on a wake that renders nothing stays HIGH into the next wake.
 */
inline void test_sync_pulse_deferred_across_wake_boundary() {
  SyncPinTrace t;
  t.wake(/*pulse=*/true, /*accepted=*/false, SubmitAction::NONE, -1);

  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(1));
  HS_EXPECT_TRUE(t.high); // held across the ISR boundary
  HS_EXPECT_TRUE(t.gate.low_deferred());

  t.wake(false, false);
  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(2));
  HS_EXPECT_FALSE(t.at(1));
  HS_EXPECT_FALSE(t.high);
  HS_EXPECT_FALSE(t.gate.low_deferred());

  // The latch is one-shot: a later render-only wake emits no second drop.
  t.wake(false, true);
  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(2));
}

/**
 * @brief Back-to-back deferred pulses stay distinct edges.
 * @details When two successive submits are rejected, the second wake drops
 * the held pulse before raising the next.
 */
inline void test_sync_pulse_deferred_drop_precedes_next_pulse() {
  SyncPinTrace t;
  t.wake(/*pulse=*/true, /*accepted=*/false);
  t.wake(/*pulse=*/true, /*accepted=*/false);

  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(3));
  HS_EXPECT_TRUE(t.at(0));
  HS_EXPECT_FALSE(t.at(1)); // the held pulse falls before the next rises
  HS_EXPECT_TRUE(t.at(2));
  HS_EXPECT_TRUE(t.high);
  HS_EXPECT_TRUE(t.gate.low_deferred());

  t.wake(/*pulse=*/true, /*accepted=*/true);
  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(6));
  HS_EXPECT_FALSE(t.at(3));
  HS_EXPECT_TRUE(t.at(4));
  HS_EXPECT_FALSE(t.at(5));
  HS_EXPECT_FALSE(t.gate.low_deferred());
}

/**
 * @brief A rendering wake without a pulse leaves the sync pin alone.
 * @details Only the master's scheduled pulse may drive the shared wire.
 */
inline void test_sync_pulse_render_without_pulse_is_silent() {
  SyncPinTrace t;
  t.wake(/*pulse=*/false, /*accepted=*/true);
  HS_EXPECT_TRUE(t.writes.empty());
  HS_EXPECT_FALSE(t.gate.low_deferred());

  SyncPulseGate g;
  HS_EXPECT_FALSE(g.settle(/*pulse=*/false, /*did_render=*/false));
  HS_EXPECT_FALSE(g.low_deferred());
  HS_EXPECT_FALSE(g.take_deferred_low());
}

/** @brief A rejected column keeps a pulse high until the next wake. */
inline void test_sync_pulse_rejected_column_defers_low() {
  SyncPinTrace trace;
  trace.wake(true, false, SubmitAction::COLUMN);
  HS_EXPECT_TRUE(trace.submit_gate.resubmit_pending());
  HS_EXPECT_TRUE(trace.high);
  HS_EXPECT_TRUE(trace.gate.low_deferred());
  trace.wake(false, true, SubmitAction::COLUMN);
  HS_EXPECT_FALSE(trace.high);
  HS_EXPECT_FALSE(trace.gate.low_deferred());
  HS_EXPECT_EQ(trace.writes.size(), size_t{2});
}

/** @brief A latched-dark wake defers its pulse without submitting a frame. */
inline void test_sync_pulse_latched_dark_none_defers_low() {
  SyncPinTrace trace(false);
  trace.wake(false, true, SubmitAction::BLACK);
  HS_EXPECT_TRUE(trace.submit_gate.dark_latched());
  trace.wake(true, false, SubmitAction::NONE);
  HS_EXPECT_TRUE(trace.high);
  HS_EXPECT_TRUE(trace.gate.low_deferred());
  trace.wake(false, false, SubmitAction::NONE);
  HS_EXPECT_FALSE(trace.high);
  HS_EXPECT_FALSE(trace.gate.low_deferred());
  HS_EXPECT_EQ(trace.writes.size(), size_t{2});
}

/**
 * @brief A RESUBMIT wake leaves a same-wake sync pulse drop for the next wake.
 */
inline void test_sync_pulse_resubmit_defers_low() {
  SyncPinTrace t;
  t.submit_gate.settle(SubmitAction::COLUMN, false);
  t.wake(true, true, SubmitAction::RESUBMIT, -1);
  HS_EXPECT_FALSE(t.submit_gate.resubmit_pending());
  HS_EXPECT_TRUE(t.high);
  HS_EXPECT_TRUE(t.gate.low_deferred());
  t.wake(false, false);
  HS_EXPECT_FALSE(t.high);
  HS_EXPECT_EQ(t.writes.size(), static_cast<size_t>(2));
}

/**
 * @brief Module entry point: run the segmented-POV cases.
 * @return Number of failures recorded by the module.
 */
inline int run_pov_segmented_tests() {
  hs_test::ModuleFixture fixture("pov_segmented");

  HS_RUN(test_segment_derivation);
  HS_RUN(test_eight_segment_derivation);
  HS_RUN(test_segment_id_straps);
  HS_RUN(test_arm_b_offset);
  HS_RUN(test_segment_clip);
  HS_RUN(test_segment_clip_applies);

  HS_RUN(test_release_handshake);
  HS_RUN(test_release_backlog_reconciles);
  HS_RUN(test_commit_adopt_matching_gen);
  HS_RUN(test_commit_guard_rejects_empty_and_cleared);
  HS_RUN(test_join_adopt_and_gen_gating);
  HS_RUN(test_full_handoff_cycle);
  HS_RUN(test_default_display_window);
  HS_RUN(test_apply_wake_sequence);
  HS_RUN(test_composed_wake_sequence);
  HS_RUN(test_commit_failure_settles_sync_pulse);
  HS_RUN(test_clip_phase_after_buffer_release);
  HS_RUN(test_prime_segment_frame);
  HS_RUN(test_segment_clip_exclusions);
  HS_RUN(test_late_segment_publication);
  HS_RUN(test_skip_frame_targets_next_window);
  HS_RUN(test_segment_feedback_catch_up);
  HS_RUN(test_pending_frame_publication_predicate);
  HS_RUN(test_segment_publication_exclusions);
  HS_RUN(test_segment_half_survives_missed_boundaries);
  HS_RUN(test_handoff_release_acquire_across_threads);

  HS_RUN(test_submit_retries_dropped_column);
  HS_RUN(test_submit_fresh_column_supersedes_retry);
  HS_RUN(test_submit_dark_latch_gates_on_acceptance);
  HS_RUN(test_submit_dark_discards_pending_column);

  HS_RUN(test_sync_pulse_widthed_by_render);
  HS_RUN(test_sync_pulse_deferred_across_wake_boundary);
  HS_RUN(test_sync_pulse_deferred_drop_precedes_next_pulse);
  HS_RUN(test_sync_pulse_render_without_pulse_is_silent);
  HS_RUN(test_sync_pulse_rejected_column_defers_low);
  HS_RUN(test_sync_pulse_latched_dark_none_defers_low);
  HS_RUN(test_sync_pulse_resubmit_defers_low);

  // Full-canvas tiling across representative rotation columns, including the
  // x=0 and x=w/2 frame boundaries and the wrap seam.
  for (int x : {0, 1, 143, 144, 287})
    HS_RUN(check_tiling, /*S=*/288, /*N=*/4, /*w=*/288, x);

  for (int x : {0, 1, 143, 144, 287})
    HS_RUN(check_tiling, /*S=*/288, /*N=*/8, /*w=*/288, x);

  // N=2: a single (non-reversed) segment owns each arm's full column.
  for (int x : {0, 1, 47, 48, 95})
    HS_RUN(check_tiling, /*S=*/288, /*N=*/2, /*w=*/96, x);

  // Small config swept over every rotation column: S=8, N=4 -> ROWS=4, PPS=2.
  for (int x = 0; x < 8; ++x)
    HS_RUN(check_tiling, /*S=*/8, /*N=*/4, /*w=*/8, x);

  for (int x = 0; x < 16; ++x)
    HS_RUN(check_tiling, /*S=*/16, /*N=*/8, /*w=*/16, x);

  return fixture.result();
}

} // namespace pov_segmented_tests
} // namespace hs_test
