/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Timeline scheduling and lifecycle contracts. */

#include "core/animation/animation.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/animation/canvas_fixture.h"
#include "tests/fd_capture_util.h"
#include <array>
#include <limits>
#include <type_traits>

namespace hs_test::animation_tests {

/** @brief Callback edits to an event gate apply to both rotation passes next frame. */
inline void test_timeline_pause_changes_during_dispatch() {
  for (const bool HOLD : {false, true}) {
    math::Orientation<16> o;
    bool paused = false;
    Timeline tl;
    tl.add(0, Animation::PeriodicTimer(2, [&](Canvas &) { paused = !paused; },
                                       {.repeat = false}));
    tl.add_pausable(0,
                    Animation::Rotation<96, 16>(o, math::Z_AXIS, math::PI_F, 10,
                                                math::ease_linear),
                    &paused);
    tl.step(fake_canvas());
    HS_EXPECT_GT(o.length(), 1);
    const float start = o.orient(math::X_AXIS, 0).x;
    const float end = o.orient(math::X_AXIS, o.length() - 1).x;
    HS_EXPECT_GT(start - end, 0.01f);
    paused = HOLD;
    tl.step(fake_canvas());
    HS_EXPECT_EQ(paused, !HOLD);
    HS_EXPECT_NEAR(o.orient(math::X_AXIS, 0).x, HOLD ? start : end, 1e-5f);
    tl.step(fake_canvas());
    HS_EXPECT_NEAR(o.orient(math::X_AXIS, 0).x, end, 1e-5f);
  }
}

/** @brief A one-shot rotation keeps its final blur for one frame, then collapses it. */
inline void test_timeline_one_shot_rotation_collapses_final_history() {
  for (const bool PAUSE_AFTER_COMPLETION : {false, true}) {
    math::Orientation<16> o;
    Timeline tl;
    bool paused = false;
    int completions = 0;
    tl.add_pausable(0,
                    Animation::Rotation<96, 16>(o, math::Z_AXIS, math::PI_F, 10,
                                                math::ease_linear)
                        .then([&]() { ++completions; }),
                    &paused);
    for (int frame = 1; frame < 10; ++frame) {
      tl.step(fake_canvas());
      HS_EXPECT_EQ(completions, 0);
    }
    tl.step(fake_canvas());
    HS_EXPECT_EQ(completions, 1);
    HS_EXPECT_GT(o.length(), 1);
    HS_EXPECT_EQ(tl.event_count(), 1);
    paused = PAUSE_AFTER_COMPLETION;
    tl.step(fake_canvas());
    HS_EXPECT_EQ(o.length(), 1);
    HS_EXPECT_NEAR(o.orient(math::X_AXIS, 0).x, -1.0f, 1e-5f);
    HS_EXPECT_EQ(completions, 1);
    HS_EXPECT_EQ(tl.event_count(), 0);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(o.length(), 1);
    HS_EXPECT_EQ(completions, 1);
  }
}

/** @brief A completed rotation shell survives compaction and skips a retired owner's history. */
inline void test_timeline_completed_rotation_compaction_and_owner_cancel() {
  math::Orientation<16> o;
  Timeline tl;
  float lead = 0.0f;
  int owner = 0;
  int completions = 0;
  tl.add(0, Animation::Transition(lead, 1.0f, 1, math::ease_linear));
  tl.add_get(0,
             Animation::Rotation<96, 16>(o, math::Z_AXIS, math::PI_F / 2, 1,
                                         math::ease_linear)
                 .then([&]() { ++completions; }),
             Timeline::Pin::UNPINNED, nullptr, &owner);
  tl.step(fake_canvas());
  HS_EXPECT_EQ(tl.event_count(), 1);
  HS_EXPECT_EQ(completions, 1);
  HS_EXPECT_GT(o.length(), 1);
  tl.cancel_owner(&owner);
  o.set(math::Quaternion());
  o.push(math::make_rotation(math::X_AXIS, math::PI_F / 4));
  tl.step(fake_canvas());
  HS_EXPECT_EQ(o.length(), 2);
  HS_EXPECT_EQ(tl.event_count(), 0);
  HS_EXPECT_EQ(completions, 1);
}

/** @brief Finishing or canceling a repeating rotation keeps one final history collapse. */
inline void test_timeline_repeating_rotation_callback_retires_once() {
  struct EndingRotation : Animation::Rotation<96, 16> {
    explicit EndingRotation(math::Orientation<16> &o)
        : Animation::Rotation<96, 16>(o, math::Z_AXIS, math::PI_F / 2, 1,
                                      math::ease_linear, {.repeat = true}) {}
    void finish_now() { finish(); }
  };
  for (const bool FINISH : {false, true}) {
    math::Orientation<16> o;
    Timeline tl;
    int completions = 0;
    auto *rotation = tl.add_get(0, EndingRotation(o), Timeline::Pin::UNPINNED);
    rotation->then([rotation, &completions, FINISH]() {
      ++completions;
      if (FINISH)
        rotation->finish_now();
      else
        rotation->cancel();
    });
    tl.step(fake_canvas());
    HS_EXPECT_EQ(completions, 1);
    HS_EXPECT_EQ(tl.event_count(), 1);
    HS_EXPECT_GT(o.length(), 1);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(completions, 1);
    HS_EXPECT_EQ(tl.event_count(), 0);
    HS_EXPECT_EQ(o.length(), 1);
  }
}

/** @brief A retired running rotation leaves its former target untouched. */
inline void test_timeline_running_rotation_owner_retirement_skips_collapse() {
  math::Orientation<16> orientation;
  Timeline timeline;
  int owner = 0;
  timeline.add_get(0,
                   Animation::Rotation<96, 16>(orientation, math::Z_AXIS,
                                               math::PI_F, 10,
                                               math::ease_linear),
                   Timeline::Pin::UNPINNED, nullptr, &owner);
  timeline.step(fake_canvas());
  HS_EXPECT_GT(orientation.length(), 1);
  timeline.cancel_owner(&owner);
  orientation.set(math::Quaternion());
  orientation.push(math::make_rotation(math::X_AXIS, math::PI_F / 4));
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(orientation.length(), 2);
  HS_EXPECT_EQ(timeline.event_count(), 0);
}

/** @brief A retired event slot can retain a new driver's final history. */
inline void test_timeline_retired_slot_reuse() {
  math::Orientation<16> retired_orientation, current_orientation;
  Timeline timeline;
  int owner = 0;
  timeline.add_get(0,
                   Animation::Rotation<96, 16>(retired_orientation,
                                               math::Z_AXIS, math::PI_F, 10,
                                               math::ease_linear),
                   Timeline::Pin::UNPINNED, nullptr, &owner);
  timeline.cancel_owner(&owner);
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(timeline.event_count(), 0);
  int completions = 0;
  timeline.add(0,
               Animation::Rotation<96, 16>(current_orientation, math::Z_AXIS,
                                           math::PI_F / 2, 1, math::ease_linear)
                   .then([&] { ++completions; }));
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(completions, 1);
  HS_EXPECT_EQ(timeline.event_count(), 1);
  HS_EXPECT_GT(current_orientation.length(), 1);
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(completions, 1);
  HS_EXPECT_EQ(timeline.event_count(), 0);
  HS_EXPECT_EQ(current_orientation.length(), 1);
}

/** @brief Moving a retired animation leaves an empty, unretired source. */
inline void test_timeline_retired_event_move() {
  math::Orientation<16> orientation;
  Timeline timeline;
  int owner = 0;
  timeline.add_get(0,
                   Animation::Rotation<96, 16>(orientation, math::Z_AXIS,
                                               math::PI_F, 10,
                                               math::ease_linear),
                   Timeline::Pin::UNPINNED, nullptr, &owner);
  timeline.cancel_owner(&owner);
  auto &source = global_timeline_events[0];
  static_assert(!std::is_copy_constructible_v<TimelineEvent>);
  static_assert(!std::is_copy_assignable_v<TimelineEvent>);
  static_assert(!std::is_move_constructible_v<TimelineEvent>);
  static_assert(!std::is_move_assignable_v<TimelineEvent>);
  TimelineEvent destination;
  source.move_into(destination);
  HS_EXPECT_TRUE(source.animation() == nullptr);
  HS_EXPECT_FALSE(source.retired);
  HS_EXPECT_TRUE(destination.animation() != nullptr);
  HS_EXPECT_TRUE(destination.retired);
  destination.destroy();
  HS_EXPECT_TRUE(destination.animation() == nullptr);
  HS_EXPECT_FALSE(destination.retired);
}

/**
 * @brief Verifies two animations sharing one Orientation COMPOSE their
 * sub-frame motion-blur history within a frame instead of clobbering it.
 * @details With composition the oldest sub-frame (index 0) still reflects the
 * pre-frame orientation (identity here).
 */
inline void test_timeline_shared_orientation_composes_motion_blur() {
  using Ori = math::Orientation<16>;
  Ori o; // identity, single frame
  Timeline tl;
  // Two quarter-turn rotations about the same axis, each completing in one frame.
  tl.add(0, Animation::Rotation<288, 16>(o, math::Z_AXIS, math::PI_F / 2, 1,
                                         math::ease_linear));
  tl.add(0, Animation::Rotation<288, 16>(o, math::Z_AXIS, math::PI_F / 2, 1,
                                         math::ease_linear));
  tl.step(fake_canvas());

  HS_EXPECT_GE(o.length(), 2);
  // Oldest sub-frame is the pre-frame orientation (identity): +X stays +X.
  math::Vector oldest = o.orient(math::X_AXIS, 0);
  HS_EXPECT_NEAR(oldest.x, 1.0f, 1e-3f);
  HS_EXPECT_NEAR(oldest.y, 0.0f, 1e-3f);
  // Newest reflects both rotations (a half turn): +X -> -X.
  math::Vector newest = o.orient(math::X_AXIS, o.length() - 1);
  HS_EXPECT_NEAR(newest.x, -1.0f, 1e-3f);
}

/**
 * @brief Verifies every distinct Orientation is still collapsed exactly once
 * when the distinct count exceeds step()'s id cache and the pass falls back to
 * rescanning the earlier events.
 * @details Each Orientation carries a two-frame history into the frame, so a
 * collapse leaves the +90 pose as the oldest sub-frame (+X -> +Y) while a
 * skipped one leaves the identity it started at (+X stays +X).
 */
inline void test_timeline_collapse_past_id_cache() {
  struct CountedRotation : Animation::Rotation<288, 16> {
    int &collapses;

    CountedRotation(math::Orientation<16> &orientation, int &collapses)
        : Animation::Rotation<288, 16>(orientation, math::Z_AXIS,
                                       math::PI_F / 2, 1, math::ease_linear),
          collapses(collapses) {}

    void collapse_orientation() override {
      ++collapses;
      Animation::Rotation<288, 16>::collapse_orientation();
    }
  };

  constexpr int N = Timeline::MAX_COLLAPSE_IDS + 2;
  math::Orientation<16> orientations[N];
  int collapses[N] = {};
  Timeline tl;
  for (int i = 0; i < N; ++i) {
    orientations[i].push(math::make_rotation(math::Z_AXIS, math::PI_F / 2));
    tl.add(0, CountedRotation(orientations[i], collapses[i]));
  }
  tl.add(0, CountedRotation(orientations[N - 1], collapses[N - 1]));
  tl.step(fake_canvas());

  for (int i = 0; i < N; ++i) {
    math::Vector oldest = orientations[i].orient(math::X_AXIS, 0);
    HS_EXPECT_NEAR(oldest.y, 1.0f, 1e-3f);
    HS_EXPECT_EQ(collapses[i], 1);
  }
}

/**
 * @brief Verifies Timeline schedules events by delay and removes
 * completed one-shots so later events can run after earlier ones finish.
 * @details An event added with in_frames > 0 stays dormant until its delay
 * elapses, then steps.
 */
inline void test_timeline_sequences_events_by_start_frame() {
  Timeline tl;
  float a = 0.0f, b = 0.0f;
  tl.add(0,
         Animation::Transition(a, 10.0f, 2, math::ease_linear)); // starts now
  tl.add(3, Animation::Transition(b, 20.0f, 2,
                                  math::ease_linear)); // delayed 3 frames

  tl.step(fake_canvas()); // t=1
  HS_EXPECT_GT(a, 0.0f);
  HS_EXPECT_NEAR(b, 0.0f, 1e-6f);

  tl.step(fake_canvas()); // t=2: a completes and is removed
  HS_EXPECT_NEAR(a, 10.0f, 1e-3f);
  HS_EXPECT_NEAR(b, 0.0f, 1e-6f); // still dormant (delay 3)
  HS_EXPECT_EQ(tl.event_count(), 1);

  tl.step(fake_canvas()); // t=3: b starts
  HS_EXPECT_GT(b, 0.0f);
  HS_EXPECT_LT(b, 20.0f);

  tl.step(fake_canvas()); // t=4: b completes
  HS_EXPECT_NEAR(b, 20.0f, 1e-3f);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/**
 * @brief Verifies event-level pause freezes delays, steps, and callbacks.
 * @details A one-frame event ahead of the pausable one completes first, so the
 * pause gate must survive the compaction that relocates the pausable event.
 */
inline void test_timeline_pausable_event_uses_active_time() {
  Timeline tl;
  bool paused = true;
  float lead = 0.0f;
  float value = 0.0f;
  float ambient = 0.0f;
  int completions = 0;
  tl.add(0, Animation::Transition(lead, 1.0f, 1, math::ease_linear));
  tl.add_pausable(
      3, Animation::Transition(value, 9.0f, 3, math::ease_linear).then([&]() {
        ++completions;
      }),
      &paused);
  tl.add(0, Animation::Transition(ambient, 1.0f, 2, math::ease_linear));

  for (int i = 0; i < 5; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_NEAR(lead, 1.0f, 1e-6f);
  HS_EXPECT_NEAR(value, 0.0f, 1e-6f);
  HS_EXPECT_NEAR(ambient, 1.0f, 1e-6f);
  HS_EXPECT_EQ(completions, 0);

  paused = false;
  tl.step(fake_canvas());
  tl.step(fake_canvas());
  HS_EXPECT_NEAR(value, 0.0f, 1e-6f);
  tl.step(fake_canvas());
  HS_EXPECT_NEAR(value, 3.0f, 1e-6f);

  paused = true;
  for (int i = 0; i < 5; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_NEAR(value, 3.0f, 1e-6f);
  HS_EXPECT_EQ(completions, 0);

  paused = false;
  tl.step(fake_canvas());
  HS_EXPECT_NEAR(value, 6.0f, 1e-6f);
  tl.step(fake_canvas());
  HS_EXPECT_NEAR(value, 9.0f, 1e-6f);
  HS_EXPECT_EQ(completions, 1);
}

/**
 * @brief A delay ending as the frame counter reaches its maximum runs normally.
 */
inline void test_timeline_accepts_maximum_start_frame() {
  Timeline tl;
  global_timeline_t = UINT32_MAX - 2;
  float value = 0.0f;
  tl.add(2, Animation::Transition(value, 1.0f, 1, math::ease_linear));

  tl.step(fake_canvas());
  HS_EXPECT_NEAR(value, 0.0f, 1e-6f);
  tl.step(fake_canvas());
  HS_EXPECT_NEAR(value, 1.0f, 1e-6f);
  HS_EXPECT_EQ(global_timeline_t, UINT32_MAX);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/** @brief Pending, perpetual, and repeating events survive frame rollover. */
inline void test_timeline_rollover_preserves_eligibility() {
  struct Perpetual : Animation::AnimationBase<Perpetual> {
    int &steps;
    int &collapses;
    Perpetual(int &steps, int &collapses)
        : steps(steps), collapses(collapses) {}
    void step(Canvas &canvas) override {
      AnimationBase::step(canvas);
      ++steps;
    }
    const void *orientation_id() const override { return &collapses; }
    void collapse_orientation() override { ++collapses; }
  };
  Timeline tl;
  global_timeline_t = UINT32_MAX - 2;
  int steps = 0, collapses = 0, completions = 0;
  float delayed = 0.0f, repeating = 0.0f;
  tl.add(0, Perpetual(steps, collapses));
  tl.add(3,
         Animation::Transition(delayed, 1.0f, 1, math::ease_linear).then([&]() {
           ++completions;
         }));
  tl.add(0, Animation::Mutation(repeating, [](float p) { return p; }, 2,
                                math::ease_linear, {.repeat = true}));
  for (int frame = 1; frame <= 6; ++frame) {
    tl.step(fake_canvas());
    HS_EXPECT_EQ(steps, frame);
    HS_EXPECT_EQ(collapses, frame);
    HS_EXPECT_EQ(completions, frame < 3 ? 0 : 1);
    HS_EXPECT_NEAR(delayed, frame < 3 ? 0.0f : 1.0f, 1e-6f);
    HS_EXPECT_NEAR(repeating, frame % 2 ? 0.5f : 1.0f, 1e-6f);
  }
  global_timeline_t += 0x80000000u;
  tl.step(fake_canvas());
  HS_EXPECT_EQ(steps, 7);
  HS_EXPECT_EQ(collapses, 7);
}

/** @brief Paused delays and held sprites retain active time across rollover. */
inline void test_timeline_paused_rollover_preserves_active_time() {
  Timeline tl;
  global_timeline_t = UINT32_MAX - 1;
  bool paused = true;
  float delayed = 0.0f;
  int completions = 0, draws = 0;
  tl.add_pausable(
      3, Animation::Transition(delayed, 1.0f, 1, math::ease_linear).then([&]() {
        ++completions;
      }),
      &paused);
  tl.add_pausable(0, Animation::Sprite([&](Canvas &, float) { ++draws; }, -1),
                  &paused);
  for (int i = 0; i < 4; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_EQ(draws, 4);
  HS_EXPECT_EQ(delayed, 0.0f);
  HS_EXPECT_EQ(completions, 0);
  paused = false;
  tl.step(fake_canvas());
  tl.step(fake_canvas());
  HS_EXPECT_EQ(delayed, 0.0f);
  tl.step(fake_canvas());
  HS_EXPECT_EQ(delayed, 1.0f);
  HS_EXPECT_EQ(completions, 1);
  HS_EXPECT_EQ(draws, 7);
}

/** @brief Timer resets and period edits use elapsed frames across rollover. */
inline void test_timers_rollover_preserves_intervals() {
  struct AgedPeriodic : Animation::PeriodicTimer {
    using PeriodicTimer::PeriodicTimer;
    void age(uint32_t frame) {
      t = frame;
      reset();
    }
  };
  struct AgedRandom : Animation::RandomTimer {
    using RandomTimer::RandomTimer;
    void age(uint32_t frame) {
      t = frame;
      reset();
    }
  };
  int periodic_calls = 0, random_calls = 0;
  AgedPeriodic periodic(3, [&](Canvas &) { ++periodic_calls; },
                        {.repeat = true});
  AgedRandom random({.min = 3, .max = 3, .repeat = true},
                    [&](Canvas &) { ++random_calls; });
  periodic.age(UINT32_MAX - 4);
  random.age(UINT32_MAX - 4);
  for (int frame = 1; frame <= 9; ++frame) {
    periodic.step(fake_canvas());
    random.step(fake_canvas());
    HS_EXPECT_EQ(periodic_calls, frame / 3);
    HS_EXPECT_EQ(random_calls, frame / 3);
  }
  periodic.age(UINT32_MAX - 1);
  periodic.set_period(4);
  for (int frame = 1; frame <= 4; ++frame) {
    periodic.step(fake_canvas());
    HS_EXPECT_EQ(periodic_calls, frame < 4 ? 3 : 4);
  }
}

/**
 * @brief Verifies a repeating animation rewinds at the end of each cycle
 * instead of being removed, replaying the curve.
 * @details Mutation writes f(easing(t/duration)) each step, so after completion
 * and rewind the next step drops back to the mid-cycle value.
 */
inline void test_timeline_repeating_animation_rewinds_each_cycle() {
  Timeline tl;
  float v = -1.0f;
  tl.add(0, Animation::Mutation(v, [](float e) { return e; }, 2,
                                math::ease_linear, {.repeat = true}));

  tl.step(fake_canvas()); // t=1 -> v = eased(0.5) = 0.5
  HS_EXPECT_NEAR(v, 0.5f, 1e-3f);
  tl.step(fake_canvas()); // t=2 -> v = eased(1.0) = 1.0, done -> rewind
  HS_EXPECT_NEAR(v, 1.0f, 1e-3f);
  tl.step(fake_canvas()); // rewound to t=1 -> v = 0.5
  HS_EXPECT_NEAR(v, 0.5f, 1e-3f);

  HS_EXPECT_EQ(tl.event_count(), 1);
}

/**
 * @brief Verifies a canceled repeating animation is removed, not rewound and
 * replayed forever.
 * @details cancel() makes done() permanently true and repeats() false, so
 * Timeline routes the event through the removal branch.
 */
inline void test_timeline_cancel_removes_repeating_animation() {
  Timeline tl;
  float v = -1.0f;
  auto *h = tl.add_get(0,
                       Animation::Mutation(v, [](float e) { return e; }, 2,
                                           math::ease_linear, {.repeat = true}),
                       Timeline::Pin::PINNED);
  tl.step(fake_canvas());
  tl.step(fake_canvas()); // completes a cycle, rewinds, and stays (repeating)
  HS_EXPECT_EQ(tl.event_count(), 1);

  const float before_cancel = v;
  h->cancel();
  tl.step(fake_canvas()); // canceled: done() && !repeats() -> removed
  HS_EXPECT_EQ(tl.event_count(), 0);
  HS_EXPECT_EQ(v, before_cancel);

  // A removed event stops stepping: v stays frozen instead of oscillating.
  const float v_frozen = v;
  for (int i = 0; i < 6; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_NEAR(v, v_frozen, 1e-6f);
}

/**
 * @brief Verifies a repeating animation canceled from inside its own .then()
 * fires the callback exactly once and is removed in that frame.
 * @details A cancel taken in the repeating branch leaves the animation done()
 * and non-repeating; .then() must not fire again from the removal branch.
 */
inline void test_timeline_repeating_canceled_in_callback_fires_then_once() {
  Timeline tl;
  float v = -1.0f;
  struct {
    int thens = 0;
    Animation::Mutation *anim = nullptr;
  } st;
  st.anim = tl.add_get(0,
                       Animation::Mutation(v, [](float e) { return e; }, 2,
                                           math::ease_linear, {.repeat = true})
                           .then([&st]() {
                             st.thens++;
                             st.anim->cancel();
                           }),
                       Timeline::Pin::PINNED);
  tl.step(fake_canvas());
  tl.step(fake_canvas()); // first cycle completes; the callback cancels
  HS_EXPECT_EQ(st.thens, 1);
  HS_EXPECT_EQ(tl.event_count(), 0);
  for (int i = 0; i < 4; ++i)
    tl.step(fake_canvas()); // cycles complete at t=4, 6 without the cancel
  HS_EXPECT_EQ(st.thens, 1);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/** @brief Counts redraws while an event is paused. */
struct PausedProbe : Animation::AnimationBase<PausedProbe> {
  int *draws; ///< Paused redraw counter.
  /** @brief Binds the paused redraw counter.
   * @param count Counter to increment. */
  explicit PausedProbe(int &count) : draws(&count) {}
  /** @brief Counts a paused redraw. */
  void step_paused(Canvas &) override { ++*draws; }
};

/** @brief Cancellation suppresses due timer callbacks and paused drawing. */
inline void test_timeline_cancel_suppresses_step_side_effects() {
  {
    Timeline tl;
    int fires = 0;
    auto *timer =
        tl.add_get(0,
                   Animation::PeriodicTimer(3, [&](Canvas &) { ++fires; },
                                            {.repeat = true}),
                   Timeline::Pin::PINNED);
    tl.step(fake_canvas());
    tl.step(fake_canvas());
    timer->cancel();
    tl.step(fake_canvas());
    HS_EXPECT_EQ(fires, 0);
    HS_EXPECT_EQ(tl.event_count(), 0);
  }
  {
    Timeline tl;
    int draws = 0;
    bool paused = true;
    auto *probe =
        tl.add_get(0, PausedProbe(draws), Timeline::Pin::PINNED, &paused);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(draws, 1);
    probe->cancel();
    tl.step(fake_canvas());
    HS_EXPECT_EQ(draws, 1);
    HS_EXPECT_EQ(tl.event_count(), 0);
  }
}

/** @brief Paused redraws begin only when the event reaches its start frame. */
inline void test_timeline_paused_event_redraws_from_start_frame() {
  for (int delay : {0, 1}) {
    Timeline tl;
    int draws = 0;
    bool paused = true;
    tl.add_pausable(delay, PausedProbe(draws), &paused);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(draws, 1);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(draws, 2);
  }

  Timeline tl;
  int draws = 0;
  bool paused = true;
  tl.add_pausable(3, PausedProbe(draws), &paused);
  for (int i = 0; i < 3; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_EQ(draws, 0);
  paused = false;
  tl.step(fake_canvas());
  tl.step(fake_canvas());
  paused = true;
  tl.step(fake_canvas());
  HS_EXPECT_EQ(draws, 1);
}

/**
 * @brief Verifies cancel() fires the animation's .then() as the event is
 * removed.
 * @details cancel() reaches Timeline's removal branch through done(), so the
 * post callback runs there.
 */
inline void test_timeline_cancel_fires_post_callback() {
  Timeline tl;
  float v = -1.0f;
  int thens = 0;
  tl.add(0, Animation::Mutation(
                v, [](float e) { return e; }, 8, math::ease_linear)
                .then([&]() { thens++; }));
  tl.step(fake_canvas());
  HS_EXPECT_EQ(thens, 0);
  HS_EXPECT_EQ(tl.event_count(), 1);

  if (tl.event_count() == 1)
    static_cast<Animation::Mutation *>(global_timeline_events[0].animation())
        ->cancel();
  tl.step(fake_canvas());
  HS_EXPECT_EQ(tl.event_count(), 0);
  HS_EXPECT_EQ(thens, 1);
}

/**
 * @brief Cancellation before the start frame removes paused and unpaused events.
 */
inline void test_timeline_cancel_before_start() {
  for (bool paused : {false, true}) {
    Timeline tl;
    float value = -1.0f;
    int callbacks = 0;
    auto *event =
        tl.add_get(100,
                   Animation::Mutation(value, [](float e) { return e; }, 4,
                                       math::ease_linear, {.repeat = true})
                       .then([&] { ++callbacks; }),
                   Timeline::Pin::PINNED, &paused);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(tl.event_count(), 1);
    event->cancel();
    tl.step(fake_canvas());
    HS_EXPECT_EQ(tl.event_count(), 0);
    HS_EXPECT_EQ(value, -1.0f);
    HS_EXPECT_EQ(callbacks, 1);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(callbacks, 1);
  }
}

/** @brief Cancellation of a started, paused event fires its callback once. */
inline void test_timeline_cancel_while_paused_removes_event() {
  Timeline tl;
  bool paused = false;
  float v = -1.0f;
  int thens = 0;
  auto *h = tl.add_get(0,
                       Animation::Mutation(v, [](float e) { return e; }, 4,
                                           math::ease_linear, {.repeat = true})
                           .then([&]() { thens++; }),
                       Timeline::Pin::PINNED, &paused);
  tl.step(fake_canvas()); // starts while unpaused
  HS_EXPECT_EQ(tl.event_count(), 1);

  paused = true;
  tl.step(fake_canvas()); // paused hold keeps the event
  HS_EXPECT_EQ(tl.event_count(), 1);
  HS_EXPECT_EQ(thens, 0);

  h->cancel();
  tl.step(fake_canvas()); // canceled while paused: removed, .then() fires
  HS_EXPECT_EQ(tl.event_count(), 0);
  HS_EXPECT_EQ(thens, 1);

  // Removal is final: no further callbacks from later paused frames.
  for (int i = 0; i < 3; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_EQ(thens, 1);
}

/**
 * @brief Verifies step() compacts the event array when a non-repeating event is
 * removed, and relocated survivors keep stepping from their new positions.
 */
inline void test_timeline_compaction_preserves_later_events() {
  Timeline tl;
  float a = 0.0f, b = 0.0f, c = 0.0f;
  tl.add(0, Animation::Transition(a, 10.0f, 1,
                                  math::ease_linear)); // completes at t=1
  tl.add(0, Animation::Transition(b, 100.0f, 5,
                                  math::ease_linear)); // in-flight survivor
  tl.add(0, Animation::Transition(c, 200.0f, 5,
                                  math::ease_linear)); // in-flight survivor
  HS_EXPECT_EQ(tl.event_count(), 3);

  tl.step(fake_canvas()); // t=1: a done+removed; b,c step once and shift down
  HS_EXPECT_NEAR(a, 10.0f, 1e-3f);
  HS_EXPECT_GT(b, 0.0f);
  HS_EXPECT_GT(c, 0.0f);
  HS_EXPECT_EQ(tl.event_count(), 2);
  float b_after1 = b, c_after1 = c;

  for (int i = 0; i < 4; ++i)
    tl.step(fake_canvas()); // t=2..5: finish the relocated survivors
  HS_EXPECT_GT(b, b_after1);
  HS_EXPECT_GT(c, c_after1);
  HS_EXPECT_NEAR(b, 100.0f, 1e-2f);
  HS_EXPECT_NEAR(c, 200.0f, 1e-2f);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/**
 * @brief Verifies .then() fires on completion and a callback may schedule a
 * follow-up on the same Timeline mid-step.
 * @details The follow-up is added this frame but only runs on the next.
 */
inline void test_timeline_then_chains_follow_up_event() {
  Timeline tl;
  float a = 0.0f, b = 0.0f;
  // 'a' completes in one frame; its .then() schedules 'b' to start immediately.
  tl.add(0, Animation::Transition(a, 10.0f, 1, math::ease_linear).then([&]() {
    tl.add(0, Animation::Transition(b, 20.0f, 1, math::ease_linear));
  }));

  tl.step(fake_canvas()); // t=1: a completes -> callback adds b (gap-filled in)
  HS_EXPECT_NEAR(a, 10.0f, 1e-3f);
  HS_EXPECT_NEAR(b, 0.0f, 1e-6f); // b added this frame, not yet run
  HS_EXPECT_EQ(tl.event_count(), 1);

  tl.step(fake_canvas()); // t=2: the chained event runs and completes
  HS_EXPECT_NEAR(b, 20.0f, 1e-3f);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/**
 * @brief Verifies a repeating timer routes its hook through post_callback() so
 * an attached .then() fires on every trigger.
 * @details A repeating timer never reaches done(), so the Timeline never fires
 * its .then().
 */
inline void test_repeating_timer_fires_then_each_cycle() {
  Timeline tl;
  int triggers = 0, thens = 0;
  tl.add(0, Animation::PeriodicTimer(3, [&](Canvas &) { triggers++; },
                                     {.repeat = true})
                .then([&]() { thens++; }));
  for (int i = 0; i < 9; ++i)
    tl.step(fake_canvas()); // triggers at t=3,6,9
  HS_EXPECT_EQ(triggers, 3);
  HS_EXPECT_EQ(thens, 3);
}

/**
 * @brief Verifies a repeating timer canceled from inside its own callback fires
 * .then() exactly once and is removed.
 * @details Cancellation completes through Timeline without rescheduling or
 * consuming another random delay draw.
 */
inline void test_repeating_timer_canceled_in_callback_fires_then_once() {
  const hs_test::ScopedRng saved_rng(1337);
  Timeline tl;
  int thens = 0;
  struct {
    int triggers = 0;
    Animation::RandomTimer *timer = nullptr;
  } st;
  st.timer =
      tl.add_get(0,
                 Animation::RandomTimer({.min = 3, .max = 3, .repeat = true},
                                        [&st](Canvas &) {
                                          st.triggers++;
                                          st.timer->cancel();
                                        })
                     .then([&]() { thens++; }),
                 Timeline::Pin::PINNED);
  auto expected_rng = hs::random();
  for (int i = 0; i < 9; ++i)
    tl.step(fake_canvas()); // would trigger at t=3,6,9 without the cancel
  HS_EXPECT_EQ(st.triggers, 1);
  HS_EXPECT_EQ(thens, 1);
  HS_EXPECT_EQ(global_timeline_num_events, 0);
  HS_EXPECT_EQ(hs::random()(), expected_rng());
}

/** @brief A repeating timer may finish during its own completion callback. */
inline void test_timer_then_self_finish_completes_once() {
  struct EndingTimer : Animation::PeriodicTimer {
    EndingTimer()
        : Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}) {}
    void finish_now() { finish(); }
  };
  Timeline tl;
  int completions = 0;
  auto *timer = tl.add_get(0, EndingTimer{}, Timeline::Pin::UNPINNED);
  timer->then([&] {
    ++completions;
    timer->finish_now();
  });
  tl.step(fake_canvas());
  HS_EXPECT_EQ(completions, 1);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/** @brief Verifies cancellation within a timer's completion callback does not re-enter it. */
inline void test_timer_then_self_cancellation_completes_once() {
  for (bool random : {false, true}) {
    Timeline tl;
    struct {
      int triggers = 0;
      int completions = 0;
      Animation::PeriodicTimer *periodic = nullptr;
      Animation::RandomTimer *random = nullptr;
    } state;
    auto trigger = [&state](Canvas &) { ++state.triggers; };
    auto complete = [&state]() {
      ++state.completions;
      if (state.periodic)
        state.periodic->cancel();
      else
        state.random->cancel();
    };
    if (random)
      state.random = tl.add_get(
          0,
          Animation::RandomTimer({.min = 1, .max = 1, .repeat = true}, trigger)
              .then(complete),
          Timeline::Pin::PINNED);
    else
      state.periodic = tl.add_get(
          0,
          Animation::PeriodicTimer(1, trigger, {.repeat = true}).then(complete),
          Timeline::Pin::PINNED);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(state.triggers, 1);
    HS_EXPECT_EQ(state.completions, 1);
    HS_EXPECT_EQ(tl.event_count(), 0);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(state.completions, 1);
  }
}

/**
 * @brief Verifies clear() destroys all events and leaves the timeline reusable,
 * without rewinding the global frame cursor.
 * @details The frame cursor is shared, so a runtime clear() leaves it running.
 */
inline void test_timeline_clear_destroys_events_keeping_frame() {
  Timeline tl;
  float a = 0.0f;
  tl.add(0, Animation::Transition(a, 10.0f, 5, math::ease_linear));
  tl.step(fake_canvas());
  HS_EXPECT_EQ(tl.event_count(), 1);
  HS_EXPECT_EQ(global_timeline_t, 1u);

  tl.clear();
  HS_EXPECT_EQ(tl.event_count(), 0);
  HS_EXPECT_EQ(global_timeline_t, 1u); // cursor keeps running

  // Reusable after clear().
  float b = 0.0f;
  tl.add(0, Animation::Transition(b, 5.0f, 1, math::ease_linear));
  tl.step(fake_canvas());
  HS_EXPECT_NEAR(b, 5.0f, 1e-3f);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/** @brief Clear destroys a canceled pinned event in the same frame. */
inline void test_timeline_clear_canceled_pin() {
  Timeline timeline;
  auto *event = timeline.add_get(
      0, Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}),
      Timeline::Pin::PINNED);
  HS_EXPECT_EQ(timeline.event_count(), 1);
  event->cancel();
  timeline.clear();
  HS_EXPECT_EQ(timeline.event_count(), 0);
}

/**
 * @brief Verifies construction/destruction tears down a pinned event and
 * rewinds the frame cursor, where the public clear() would trap.
 * @details The pin guard covers the runtime API only.
 */
inline void test_timeline_instance_boundary_reclaims_pinned_event() {
  {
    Timeline tl;
    tl.add_get(0,
               Animation::PeriodicTimer(1, [](Canvas &) {}, {.repeat = true}),
               Timeline::Pin::PINNED);
    tl.step(fake_canvas());
    HS_EXPECT_EQ(tl.event_count(), 1);
    HS_EXPECT_EQ(global_timeline_t, 1u);
  }
  HS_EXPECT_EQ(global_timeline_num_events, 0);
  HS_EXPECT_EQ(global_timeline_t, 0u); // cursor rewound at the boundary

  // A fresh instance starts from a clean, unpinned table.
  Timeline tl;
  HS_EXPECT_EQ(tl.event_count(), 0);
  tl.clear(); // no pinned event survived, so the guard passes
}

/** @brief Counts timeline drop-log lines, or returns -1 if capture fails.
 * @tparam Fn Captured operation type.
 * @param fn Operation whose output is captured.
 * @return Drop-log count, or -1 on capture failure. */
template <typename Fn> int count_timeline_drop_logs(Fn &&fn) {
  const auto text = capture_stdout(std::forward<Fn>(fn));
  if (!text)
    return -1;
  int lines = 0;
  for (size_t pos = 0;
       (pos = text->find("failed to add animation", pos)) != std::string::npos;
       ++pos)
    ++lines;
  return lines;
}

/** @brief Required events preserve active-time scheduling and accept the last slot. */
inline void test_timeline_required_add_active_time_and_last_slot() {
  for (const bool PAUSABLE : {false, true}) {
    Timeline timeline;
    bool paused = PAUSABLE;
    float value = 0.0f;
    int completions = 0;
    const uint32_t dropped = Timeline::dropped_events();
    auto &result = timeline.add_required(
        2, Animation::Transition(value, 42.0f, 1, math::ease_linear).then([&] {
          ++completions;
        }),
        PAUSABLE ? &paused : nullptr);
    HS_EXPECT_TRUE(&result == &timeline);
    if (PAUSABLE) {
      timeline.step(fake_canvas());
      timeline.step(fake_canvas());
      HS_EXPECT_EQ(value, 0.0f);
      HS_EXPECT_EQ(completions, 0);
      HS_EXPECT_EQ(timeline.event_count(), 1);
      paused = false;
    }
    timeline.step(fake_canvas());
    HS_EXPECT_EQ(value, 0.0f);
    HS_EXPECT_EQ(completions, 0);
    timeline.step(fake_canvas());
    HS_EXPECT_EQ(value, 42.0f);
    HS_EXPECT_EQ(completions, 1);
    HS_EXPECT_EQ(timeline.event_count(), 0);
    timeline.step(fake_canvas());
    HS_EXPECT_EQ(completions, 1);
    HS_EXPECT_EQ(Timeline::dropped_events(), dropped);
  }
  Timeline timeline;
  float sink = 0.0f, required = 0.0f;
  int completions = 0;
  const uint32_t dropped = Timeline::dropped_events();
  for (int i = 0; i < Timeline::MAX_EVENTS - 1; ++i)
    timeline.add(0, Animation::Transition(sink, 1.0f, 10, math::ease_linear));
  timeline.add_required(
      0, Animation::Transition(required, 9.0f, 1, math::ease_linear).then([&] {
        ++completions;
      }));
  HS_EXPECT_EQ(timeline.remaining(), 0);
  HS_EXPECT_EQ(timeline.event_count(), Timeline::MAX_EVENTS);
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(required, 9.0f);
  HS_EXPECT_EQ(completions, 1);
  HS_EXPECT_EQ(timeline.event_count(), Timeline::MAX_EVENTS - 1);
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped);
}

/**
 * @brief Verifies add() is bounded by MAX_EVENTS (the shared global array
 * size): once full, a further add is rejected rather than overrunning, and the
 * once-per-episode drop log re-arms when the table drains.
 */
inline void test_timeline_full_guard_rejects_overflow() {
  Timeline tl;
  float sink = 0.0f;
  HS_EXPECT_EQ(tl.remaining(), Timeline::MAX_EVENTS);
  // Fill to capacity (these events share one float).
  for (int i = 0; i < Timeline::MAX_EVENTS; ++i)
    tl.add(0, Animation::Transition(sink, 1.0f, 10, math::ease_linear));
  HS_EXPECT_EQ(tl.event_count(), Timeline::MAX_EVENTS);
  HS_EXPECT_EQ(tl.remaining(), 0);

  // The overflow event has its own target so a silent enqueue would show up.
  float rejected = 0.0f;
  const uint32_t dropped_before = Timeline::dropped_events();
  HS_EXPECT_EQ(count_timeline_drop_logs([&] {
                 for (int i = 0; i < 2; ++i)
                   tl.add(0, Animation::Transition(rejected, 42.0f, 10,
                                                   math::ease_linear));
               }),
               1);
  HS_EXPECT_EQ(tl.event_count(), Timeline::MAX_EVENTS);
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped_before + 2);

  tl.step(fake_canvas());
  HS_EXPECT_NEAR(rejected, 0.0f, 1e-6f); // never ran

  // Draining the table ends the saturation episode: the next overflow logs
  // again rather than riding the first episode's flag.
  for (int i = 0; i < 64 && tl.event_count() > 0; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_EQ(tl.event_count(), 0);
  for (int i = 0; i < Timeline::MAX_EVENTS; ++i)
    tl.add(0, Animation::Transition(sink, 1.0f, 10, math::ease_linear));
  HS_EXPECT_EQ(count_timeline_drop_logs([&] {
                 tl.add(0, Animation::Transition(rejected, 42.0f, 10,
                                                 math::ease_linear));
               }),
               1);
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped_before + 3);
}

/** @brief Discarding the last event re-arms the saturation log. */
inline void test_timeline_discard_unpinned_rearms_drop_log() {
  Timeline timeline;
  float sink = 0.0f;
  const auto add_owned = [&] {
    timeline.add_get(0,
                     Animation::Transition(sink, 1.0f, 10, math::ease_linear),
                     Timeline::Pin::UNPINNED, nullptr, &sink);
  };
  for (int i = 0; i < Timeline::MAX_EVENTS; ++i)
    add_owned();
  HS_EXPECT_EQ(count_timeline_drop_logs(add_owned), 1);
  HS_EXPECT_TRUE(timeline.discard_unpinned(&sink));
  HS_EXPECT_EQ(timeline.event_count(), 0);
  for (int i = 0; i < Timeline::MAX_EVENTS; ++i)
    add_owned();
  HS_EXPECT_EQ(count_timeline_drop_logs(add_owned), 1);
}

/** @brief Discarding interleaved owned events keeps every other event live. */
inline void test_timeline_discard_unpinned_compacts_survivors() {
  Timeline timeline;
  const int owner = 0;
  std::array<int, 4> fires{};
  for (int i = 0; i < 4; ++i)
    timeline.add_get(
        0,
        Animation::PeriodicTimer(1, [&fires, i](Canvas &) { ++fires[i]; },
                                 {.repeat = true}),
        Timeline::Pin::UNPINNED, nullptr, i % 2 == 0 ? &owner : nullptr);
  HS_EXPECT_TRUE(Timeline::has_owner(&owner));
  HS_EXPECT_TRUE(timeline.discard_unpinned(&owner));
  HS_EXPECT_EQ(timeline.event_count(), 2);
  HS_EXPECT_FALSE(Timeline::has_owner(&owner));
  timeline.step(fake_canvas());
  HS_EXPECT_TRUE((fires == std::array<int, 4>{0, 1, 0, 1}));
}

/** @brief A discard that would move a pinned event changes nothing. */
inline void test_timeline_discard_unpinned_refuses_to_move_pinned() {
  Timeline timeline;
  const int owner = 0;
  int owned_fires = 0, pinned_fires = 0;
  timeline.add_get(0,
                   Animation::PeriodicTimer(1, [&](Canvas &) { ++owned_fires; },
                                            {.repeat = true}),
                   Timeline::Pin::UNPINNED, nullptr, &owner);
  auto *pinned = timeline.add_get(
      0,
      Animation::PeriodicTimer(1, [&](Canvas &) { ++pinned_fires; },
                               {.repeat = true}),
      Timeline::Pin::PINNED);
  HS_EXPECT_FALSE(timeline.discard_unpinned(&owner));
  HS_EXPECT_EQ(timeline.event_count(), 2);
  HS_EXPECT_TRUE(Timeline::has_owner(&owner));
  pinned->set_period(2);
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(owned_fires, 1);
  HS_EXPECT_EQ(pinned_fires, 0);
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(owned_fires, 2);
  HS_EXPECT_EQ(pinned_fires, 1);
}

/** @brief Clear hook that counts its invocations through its own ctx.
 * @param ctx Pointer to the invocation counter. */
inline void count_clear_hook(void *ctx) { ++*static_cast<int *>(ctx); }

/**
 * @brief Verifies remove_clear_hook() unregisters by ctx, leaves the surviving
 *        hooks registered, and ignores a ctx that was never added.
 * @details The removal backfills the hole with the last entry, so dropping the
 * first of several must not drop the one moved into its place.
 */
inline void test_timeline_remove_clear_hook_unregisters_by_ctx() {
  Timeline tl;
  int first = 0;
  int second = 0;
  tl.add_clear_hook(&first, count_clear_hook);
  tl.add_clear_hook(&second, count_clear_hook);

  tl.clear();
  HS_EXPECT_EQ(first, 1);
  HS_EXPECT_EQ(second, 1);

  // Removing the first entry backfills it with the second.
  tl.remove_clear_hook(&first);
  tl.clear();
  HS_EXPECT_EQ(first, 1);
  HS_EXPECT_EQ(second, 2);

  // An unregistered ctx is a no-op, not a removal of whatever is left.
  int absent = 0;
  tl.remove_clear_hook(&absent);
  tl.clear();
  HS_EXPECT_EQ(absent, 0);
  HS_EXPECT_EQ(second, 3);

  tl.remove_clear_hook(&second);
  tl.clear();
  HS_EXPECT_EQ(first, 1);
  HS_EXPECT_EQ(second, 3);

  struct Observer {
    Timeline &timeline;
    int calls = 0;
  } observer{tl};
  tl.add_clear_hook(&observer, [](void *ctx) {
    auto &self = *static_cast<Observer *>(ctx);
    ++self.calls;
    self.timeline.remove_clear_hook(ctx);
  });
  tl.add_clear_hook(&second, count_clear_hook);
  tl.clear();
  HS_EXPECT_EQ(observer.calls, 1);
  HS_EXPECT_EQ(second, 4);
  tl.clear();
  HS_EXPECT_EQ(observer.calls, 1);
  HS_EXPECT_EQ(second, 5);
}

/** @brief Removing a pending clear hook cancels its current and future calls. */
inline void test_timeline_cancel_pending_clear_hook() {
  Timeline tl;
  struct Remover {
    Timeline &timeline;
    int cancelled = 0;
  } remover{tl};
  int last = 0;
  tl.add_clear_hook(&remover, [](void *ctx) {
    auto &self = *static_cast<Remover *>(ctx);
    self.timeline.remove_clear_hook(&self.cancelled);
  });
  tl.add_clear_hook(&remover.cancelled, count_clear_hook);
  tl.add_clear_hook(&last, count_clear_hook);
  for (int pass = 1; pass <= 2; ++pass) {
    tl.clear();
    HS_EXPECT_EQ(remover.cancelled, 0);
    HS_EXPECT_EQ(last, pass);
  }
}

/**
 * @brief Verifies a non-repeating RandomTimer fires exactly once, at a frame
 * within the requested inclusive [min, max] delay window.
 */
inline void test_random_timer_fires_within_range() {
  const hs_test::ScopedRng saved_rng(1337);
  Timeline tl;
  struct {
    int fires = 0;
    int fire_frame = -1;
    int frame = 0;
  } st;
  tl.add(0, Animation::RandomTimer({.min = 3, .max = 7}, [&st](Canvas &) {
           st.fires++;
           st.fire_frame = st.frame;
         }));
  for (st.frame = 1; st.frame <= 12; ++st.frame)
    tl.step(fake_canvas());
  HS_EXPECT_EQ(st.fires, 1);
  HS_EXPECT_GE(st.fire_frame, 3);
  HS_EXPECT_LE(st.fire_frame, 7);

  bool saw_minimum = false;
  bool saw_maximum = false;
  for (uint32_t seed = 0; seed < 64; ++seed) {
    hs::random().seed(seed);
    st.fires = 0;
    st.fire_frame = -1;
    tl.add(0, Animation::RandomTimer({.min = 3, .max = 4}, [&st](Canvas &) {
             ++st.fires;
             st.fire_frame = st.frame;
           }));
    for (st.frame = 1; st.frame <= 6; ++st.frame)
      tl.step(fake_canvas());
    HS_EXPECT_EQ(st.fires, 1);
    HS_EXPECT_GE(st.fire_frame, 3);
    HS_EXPECT_LE(st.fire_frame, 4);
    saw_minimum |= st.fire_frame == 3;
    saw_maximum |= st.fire_frame == 4;
  }
  HS_EXPECT_TRUE(saw_minimum);
  HS_EXPECT_TRUE(saw_maximum);
}

/** @brief A zero-delay RandomTimer fires on the next step, and on every step when repeating. */
inline void test_random_timer_zero_delay_fires_next_step() {
  int fires = 0;
  Animation::RandomTimer once({.min = 0, .max = 0}, [&](Canvas &) { ++fires; });
  once.step(fake_canvas());
  HS_EXPECT_EQ(fires, 1);
  HS_EXPECT_TRUE(once.done());

  fires = 0;
  Animation::RandomTimer repeating({.min = 0, .max = 0, .repeat = true},
                                   [&](Canvas &) { ++fires; });
  for (int frame = 1; frame <= 3; ++frame) {
    repeating.step(fake_canvas());
    HS_EXPECT_EQ(fires, frame);
    HS_EXPECT_FALSE(repeating.done());
  }
}

/**
 * @brief Verifies a one-shot timer ends by completion, not cancellation.
 * @details Timeline's pin-completion guard exempts is_canceled() animations.
 */
inline void test_one_shot_timer_ends_by_completion_not_cancel() {
  Animation::PeriodicTimer periodic(2, [](Canvas &) {}, {.repeat = false});
  periodic.step(fake_canvas());
  HS_EXPECT_FALSE(periodic.done());
  periodic.step(fake_canvas()); // t=2: fires and ends itself
  HS_EXPECT_TRUE(periodic.done());
  HS_EXPECT_FALSE(periodic.is_canceled());
  HS_EXPECT_FALSE(periodic.repeats());

  Animation::RandomTimer random({.min = 2, .max = 2}, [](Canvas &) {});
  random.step(fake_canvas());
  HS_EXPECT_FALSE(random.done());
  random.step(fake_canvas());
  HS_EXPECT_TRUE(random.done());
  HS_EXPECT_FALSE(random.is_canceled());
}

/** @brief Rewinding a timer restarts its delay and preserves cancellation. */
inline void test_timer_rewind() {
  int fires = 0;
  Animation::PeriodicTimer repeating(3, [&](Canvas &) { ++fires; },
                                     {.repeat = true});
  repeating.step(fake_canvas());
  repeating.step(fake_canvas());
  repeating.rewind();
  repeating.step(fake_canvas());
  repeating.step(fake_canvas());
  HS_EXPECT_EQ(fires, 0);
  repeating.step(fake_canvas());
  HS_EXPECT_EQ(fires, 1);

  Animation::RandomTimer once({.min = 2, .max = 2}, [&](Canvas &) { ++fires; });
  once.step(fake_canvas());
  once.step(fake_canvas());
  HS_EXPECT_TRUE(once.done());
  once.rewind();
  HS_EXPECT_FALSE(once.done());
  once.step(fake_canvas());
  HS_EXPECT_EQ(fires, 2);
  once.step(fake_canvas());
  HS_EXPECT_EQ(fires, 3);
  HS_EXPECT_TRUE(once.done());

  repeating.cancel();
  repeating.rewind();
  HS_EXPECT_TRUE(repeating.done());
  HS_EXPECT_TRUE(repeating.is_canceled());
}

/**
 * @brief A repeating animation that ends itself through the protected finish().
 */
class SelfFinishing : public Animation::AnimationBase<SelfFinishing> {
public:
  /** @brief Sets the self-termination frame.
   * @param at Frame at which to finish. */
  explicit SelfFinishing(uint32_t at) : AnimationBase(100, true), at(at) {}

  /** @brief Advances until the self-termination frame.
   * @param canvas Frame context. */
  void step(Canvas &canvas) override {
    AnimationBase::step(canvas);
    if (t >= at)
      finish();
  }

private:
  uint32_t at; /**< Frame at which the animation ends itself. */
};

/**
 * @brief Verifies finish() terminates a repeating animation instead of leaving
 * it done() && repeats().
 * @details Timeline rewinds and re-fires the .then() of anything reporting both.
 */
inline void test_finish_terminates_a_repeating_animation() {
  SelfFinishing anim(2);
  anim.step(fake_canvas());
  HS_EXPECT_FALSE(anim.done());
  anim.step(fake_canvas());
  HS_EXPECT_TRUE(anim.done());
  HS_EXPECT_FALSE(anim.repeats());
  HS_EXPECT_FALSE(anim.is_canceled());

  Timeline tl;
  int fires = 0;
  tl.add(0, SelfFinishing(2).then([&fires]() { fires++; }));
  for (int i = 0; i < 6; ++i)
    tl.step(fake_canvas());
  HS_EXPECT_EQ(fires, 1);
  HS_EXPECT_EQ(tl.event_count(), 0);
}

/**
 * @brief Verifies PeriodicTimer::set_period restarts the active-frame delay.
 */
inline void test_periodic_timer_set_period_reschedules_from_now() {
  struct {
    int fire_frame = -1;
    int fires = 0;
    int frame = 0;
  } st;
  Animation::PeriodicTimer timer(5,
                                 [&st](Canvas &) {
                                   st.fires++;
                                   st.fire_frame = st.frame;
                                 },
                                 {.repeat = true});
  st.frame = 1;
  timer.step(fake_canvas());
  timer.set_period(3);
  for (st.frame = 2; st.frame <= 4; ++st.frame)
    timer.step(fake_canvas());
  HS_EXPECT_EQ(st.fires, 1);
  HS_EXPECT_EQ(st.fire_frame, 4);
}

/**
 * @brief Verifies PeriodicTimer::set_period called every frame with an
 * unchanged period still lets the timer fire.
 * @details Period 4 over 8 frames must fire at t=4 and t=8; non-positive periods
 * clamp to one frame and keep firing under repeated set_period calls.
 */
inline void test_periodic_timer_set_period_unchanged_does_not_defer() {
  for (int period : {0, -1, std::numeric_limits<int>::min()}) {
    int calls = 0;
    Animation::PeriodicTimer clamped(period, [&](Canvas &) { ++calls; },
                                     {.repeat = true});
    for (int frame = 0; frame < 3; ++frame) {
      clamped.step(fake_canvas());
      HS_EXPECT_EQ(calls, frame + 1);
    }
    clamped.set_period(10);
    clamped.step(fake_canvas());
    HS_EXPECT_EQ(calls, 3);
    clamped.set_period(period);
    clamped.step(fake_canvas());
    HS_EXPECT_EQ(calls, 4);
  }
  struct {
    int fires = 0;
  } st;
  Animation::PeriodicTimer timer(4, [&st](Canvas &) { st.fires++; },
                                 {.repeat = true});
  for (int frame = 1; frame <= 8; ++frame) {
    timer.set_period(4); // live-slider write with no change
    timer.step(fake_canvas());
    HS_EXPECT_EQ(st.fires, frame / 4);
  }
  HS_EXPECT_EQ(st.fires, 2);
}

/** @brief Completing an owned Progress preserves later timers and scene time. */
inline void test_timeline_step_owner_compaction() {
  Timeline timeline;
  int fires[3]{};
  const int token = 0;
  auto add_timer = [&](int i) {
    timeline.add(0, Animation::PeriodicTimer(
                        1, [&, i](Canvas &) { ++fires[i]; }, {.repeat = true}));
  };
  add_timer(0);
  timeline.add_get(0, Animation::Progress([](float) {}, 1, math::ease_linear),
                   Timeline::Pin::UNPINNED, nullptr, &token);
  add_timer(1);
  add_timer(2);
  const auto frame = Timeline::frame();
  HS_EXPECT_TRUE(timeline.step_owner(fake_canvas(), &token));
  HS_EXPECT_FALSE(Timeline::has_owner(&token));
  HS_EXPECT_EQ(timeline.event_count(), 3);
  HS_EXPECT_EQ(Timeline::frame(), frame);
  for (int count : fires)
    HS_EXPECT_EQ(count, 0);
  timeline.step(fake_canvas());
  for (int count : fires)
    HS_EXPECT_EQ(count, 1);
}

/** @brief Mid-step additions survive overlapping compaction beside an active event. */
inline void test_timeline_overlapping_midstep_compaction() {
  Timeline timeline;
  float completed = 0.0f, survivor = 0.0f;
  float added[3] = {};
  timeline.add(
      0, Animation::Transition(completed, 1.0f, 1, math::ease_linear).then([&] {
        for (float &value : added)
          timeline.add(
              0, Animation::Transition(value, 1.0f, 2, math::ease_linear));
      }));
  timeline.add(0, Animation::Transition(survivor, 1.0f, 3, math::ease_linear));
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(timeline.event_count(), 4);
  HS_EXPECT_NEAR(survivor, 1.0f / 3.0f, 1e-6f);
  for (float value : added)
    HS_EXPECT_EQ(value, 0.0f);
  timeline.step(fake_canvas());
  HS_EXPECT_EQ(timeline.event_count(), 4);
  HS_EXPECT_NEAR(survivor, 2.0f / 3.0f, 1e-6f);
  for (float value : added)
    HS_EXPECT_EQ(value, 0.5f);
}

} // namespace hs_test::animation_tests
