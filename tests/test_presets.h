/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Preset transitions, admission saturation, re-arm rejection, and fade cancellation.
 */
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string_view>
#include <tuple>
#include <vector>

#include "core/control/choreography.h"
#include "core/control/fields.h"
#include "core/control/params.h"
#include "core/control/presets.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace presets_tests {

/**
 * @brief Minimal stand-in payload for exercising the preset table.
 */
struct DummyParams {
  int id;
};

/** @brief Range predicate every entry of the fixture satisfies. */
constexpr bool id_below_four(const DummyParams &d) { return d.id < 4; }
/** @brief Range predicate the fixture's last entry fails. */
constexpr bool id_below_three(const DummyParams &d) { return d.id < 3; }
/** @brief Range predicate the fixture's first entry fails. */
constexpr bool id_above_one(const DummyParams &d) { return d.id > 1; }

/** @brief The fixture's entries, as a constant expression. */
constexpr std::array<PresetEntry<DummyParams>, 3> CONST_ENTRIES{{
    {DummyParams{1}},
    {DummyParams{2}},
    {DummyParams{3}},
}};

static_assert(all_presets_in_ranges(CONST_ENTRIES, id_below_four));
static_assert(!all_presets_in_ranges(CONST_ENTRIES, id_below_three));

/**
 * @brief all_presets_in_ranges() passes only if every entry satisfies the
 * predicate.
 */
inline void test_all_presets_in_ranges_folds_predicate() {
  auto entries = CONST_ENTRIES;
  HS_EXPECT_TRUE(all_presets_in_ranges(entries, id_below_four));
  HS_EXPECT_FALSE(all_presets_in_ranges(entries, id_below_three));
  HS_EXPECT_FALSE(all_presets_in_ranges(entries, id_above_one));
}

/** @brief Discrete fields accept midpoint and snap. Midpoint switches at 0.5. */
inline void test_discrete_field_curves() {
  struct Knobs {
    bool enabled;
    float amount;
  };
  struct Preset {
    Knobs knobs;
  };
  using Control::Field;
  using Control::FieldCurve;
  using Control::FieldGroup;
  Field<Knobs, bool> enabled{"enabled", &Knobs::enabled, "Enabled", {}};
  const Field<Knobs, float> amount{"amount", &Knobs::amount, "Amount", {}};
  const auto supported = [&](FieldCurve curve) {
    enabled.curve = curve;
    return Control::curves_supported(
        std::tuple{FieldGroup{&Preset::knobs, std::tuple{amount, enabled}}});
  };
  HS_EXPECT_TRUE(supported(FieldCurve::MIDPOINT));
  HS_EXPECT_TRUE(supported(FieldCurve::SNAP));
  HS_EXPECT_FALSE(supported(FieldCurve::LERP));
  HS_EXPECT_EQ(Control::apply_curve(FieldCurve::MIDPOINT, 2.0f, 4.0f, 0.49f),
               2.0f);
  HS_EXPECT_EQ(Control::apply_curve(FieldCurve::MIDPOINT, 2.0f, 4.0f, 0.5f),
               4.0f);
}

// --- apply_if_changed -------------------------------------------------------

/**
 * @brief Verifies apply_if_changed invokes the callable only when the value changes.
 * @details On a change, `last` latches the new value.
 */
inline void test_apply_if_changed() {
  int last = 5;
  int applied = -1;
  int call_count = 0;

  apply_if_changed(5, last, [&](int v) {
    applied = v;
    ++call_count;
  });
  HS_EXPECT_EQ(call_count, 0);
  HS_EXPECT_EQ(last, 5);

  apply_if_changed(8, last, [&](int v) {
    applied = v;
    ++call_count;
  });
  HS_EXPECT_EQ(call_count, 1);
  HS_EXPECT_EQ(applied, 8);
  HS_EXPECT_EQ(last, 8);

  apply_if_changed(8, last, [&](int v) {
    applied = v;
    ++call_count;
  });
  HS_EXPECT_EQ(call_count, 1);
  HS_EXPECT_EQ(last, 8);
}

/** @brief Params whose default differs from preset 0, so the startup source is
    observable. */
struct BootParams {
  float value = -1.0f;
};

/**
 * @brief Effect declaring PRESET_IDS and a static preset(index), no
 *        initial_params().
 * @details Preset 0 carries a value the struct default cannot produce.
 */
struct PresetZeroBootEffect
    : public ChoreographedEffect<PresetZeroBootEffect, BootParams> {
  static constexpr std::array<std::string_view, 2> PRESET_IDS{"first",
                                                              "second"};
  static constexpr uint16_t PRESET_DWELL_FRAMES = 60;
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;

  static constexpr PresetEntry<BootParams> preset(size_t index) {
    return {{index == 0 ? 7.0f : 9.0f}, Segue::Preset::Snap{}};
  }
  static constexpr bool valid_params(const BootParams &value) {
    return value.value >= 0.0f;
  }

  PresetZeroBootEffect() : ChoreographedEffect(8, 8) {}
  void draw_frame() override {}

  float boot_value() const { return params.value; }

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        PresetZeroBootEffect,
        Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                             &PresetZeroBootEffect::preset>,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &PresetZeroBootEffect::valid_params>>{};
  }
};

/**
 * @brief Verifies a PRESET_IDS-shaped effect boots at preset(0).
 */
inline void test_preset_zero_supplies_startup_params() {
  hs_test::reset_globals();
  PresetZeroBootEffect effect;
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  HS_EXPECT_EQ(effect.boot_value(),
               PresetZeroBootEffect::preset(0).params.value);
  HS_EXPECT_NE(effect.boot_value(), BootParams{}.value);
}

/** @brief Params for the dwell-override fixture; presets carry distinct
    values so a snap is observable. */
struct HoldParams {
  float value = 0.0f;
};

/**
 * @brief Two-preset snapping effect exposing the choreography's dwell controls.
 * @details Snap segues land the preset change on the frame the dwell retires.
 */
struct HoldEffect : public ChoreographedEffect<HoldEffect, HoldParams> {
  static constexpr std::array<std::string_view, 2> PRESET_IDS{"first",
                                                              "second"};
  static constexpr std::array<uint16_t, 2> PRESET_DWELLS{13, 40};
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;

  static constexpr PresetEntry<HoldParams> preset(size_t index) {
    return {{index == 0 ? 1.0f : 2.0f}, Segue::Preset::Snap{}};
  }
  static constexpr bool valid_params(const HoldParams &) { return true; }

  HoldEffect() : ChoreographedEffect(8, 8) {}
  void draw_frame() override {}

  void arm() { begin_choreography(); }
  void hold(uint16_t frames) { hold_initial_preset(frames); }
  void tick() { step_choreography(); }
  float value() const { return params.value; }

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        HoldEffect,
        Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                             &HoldEffect::preset>,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &HoldEffect::valid_params>>{};
  }
};

/**
 * @brief Verifies hold_initial_preset() replaces the dwell for the first
 *        transition only, and that zero holds nothing.
 */
inline void test_hold_initial_preset_overrides_first_dwell() {
  hs_test::reset_globals();
  HoldEffect effect;
  effect.arm();
  HS_EXPECT_EQ(effect.getPresetCount(), size_t{2});
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});

  effect.hold(3);
  effect.tick();
  effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  HS_EXPECT_EQ(effect.value(), HoldEffect::preset(1).params.value);

  static_assert(HoldEffect::cycle_frames() == 53);
  for (uint16_t f = 1; f < HoldEffect::PRESET_DWELLS[1]; ++f)
    effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});

  // Zero holds nothing: the next frame starts the transition.
  effect.hold(0);
  effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
}

/** @brief Preset fixture with saturated animation admission. */
struct SaturatedPresetEffect
    : ChoreographedEffect<SaturatedPresetEffect, HoldParams> {
  static constexpr std::array<std::string_view, 2> PRESET_IDS{"first",
                                                              "second"};
  static constexpr uint16_t PRESET_DWELL_FRAMES = 40;
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  SaturatedPresetEffect() : ChoreographedEffect(8, 8) {}
  static constexpr PresetEntry<HoldParams> preset(size_t index) {
    return {{index == 0 ? 1.0f : 2.0f},
            Segue::Preset::Lerp{4, math::ease_linear}};
  }
  static constexpr bool valid_params(const HoldParams &) { return true; }
  void draw_frame() override {}
  void arm() { begin_choreography(); }
  void tick() { step_choreography(); }
  bool attempt() { return advance_preset(); }
  float value() const { return params.value; }
  bool blending() const { return transition.active; }
  void blend_params(float t) {
    params.value = transition.from.value +
                   (transition.to.value - transition.from.value) * t;
  }
  void saturate() {
    for (size_t i = 0; i < Timeline::MAX_EVENTS; ++i)
      timeline.add(0, Animation::PeriodicTimer(1, [](Canvas &) {}));
  }
  void cancel() { parameter_written(); }
  void step_events(Canvas &canvas) { timeline.step(canvas); }
  void set_value(float value) { params.value = value; }
  void add_timer(int &ticks) {
    timeline.add(0, Animation::PeriodicTimer(1, [&ticks](Canvas &) { ++ticks; },
                                             {.repeat = true}));
  }
  void progress(float value) { run_transition(value); }
  uint16_t elapsed() const { return transition.elapsed_frames; }

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        SaturatedPresetEffect,
        Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                             &SaturatedPresetEffect::preset>,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &SaturatedPresetEffect::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::BLEND_PARAMS,
                             &SaturatedPresetEffect::blend_params>>{};
  }
};

inline void test_preset_saturation_veto_restarts_dwell() {
  hs_test::reset_globals();
  SaturatedPresetEffect effect;
  Canvas canvas(effect);
  effect.arm();
  for (int i = 0; i < 10; ++i)
    effect.tick();
  effect.saturate();
  HS_EXPECT_FALSE(effect.attempt());
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  HS_EXPECT_EQ(effect.value(), 1.0f);
  HS_EXPECT_FALSE(effect.blending());
  effect.step_events(canvas);
  HS_EXPECT_EQ(Timeline::remaining(), Timeline::MAX_EVENTS);
  for (int i = 1; i < SaturatedPresetEffect::PRESET_DWELL_FRAMES; ++i)
    effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  HS_EXPECT_TRUE(effect.blending());
}

/** @brief Lerp fixture with a private veto for departures from 1 to 2. */
struct AdmissionPresetEffect
    : ChoreographedEffect<AdmissionPresetEffect, HoldParams> {
  static constexpr std::array<std::string_view, 2> PRESET_IDS{"first",
                                                              "second"};
  static constexpr uint16_t PRESET_DWELL_FRAMES = 40;
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  AdmissionPresetEffect() : ChoreographedEffect(8, 8) {}
  static constexpr PresetEntry<HoldParams> preset(size_t index) {
    return {{index == 0 ? 1.0f : 2.0f},
            Segue::Preset::Lerp{4, math::ease_linear}};
  }
  static constexpr bool valid_params(const HoldParams &) { return true; }
  void draw_frame() override {}
  void arm() { begin_choreography(); }
  bool attempt() { return advance_preset(); }
  float value() const { return params.value; }
  bool blending() const { return transition.active; }
  void blend_params(float t) {
    params.value = transition.from.value +
                   (transition.to.value - transition.from.value) * t;
  }

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        AdmissionPresetEffect,
        Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                             &AdmissionPresetEffect::preset>,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &AdmissionPresetEffect::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::TRANSITION_ADMITTED,
                             &AdmissionPresetEffect::transition_admitted>,
        Control::HookBinding<Control::ChoreographyHook::BLEND_PARAMS,
                             &AdmissionPresetEffect::blend_params>>{};
  }

private:
  /** @brief Refuses the departure from value 1 to value 2.
   * @param from Departing parameters.
   * @param to Target parameters.
   * @return False only for 1 -> 2. */
  static bool transition_admitted(const HoldParams &from,
                                  const HoldParams &to) {
    return !(from.value == 1.0f && to.value == 2.0f);
  }
};

/** @brief A private admission hook vetoes only the forward automatic Lerp. */
inline void test_transition_admitted_refuses_departure() {
  hs_test::reset_globals();
  AdmissionPresetEffect effect;
  effect.arm();
  HS_EXPECT_FALSE(effect.attempt());
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  HS_EXPECT_FALSE(effect.blending());
  HS_EXPECT_EQ(effect.value(), 1.0f);

  HS_EXPECT_TRUE(effect.selectPreset(1));
  HS_EXPECT_EQ(effect.value(), 2.0f);
  HS_EXPECT_TRUE(effect.attempt());
  HS_EXPECT_TRUE(effect.blending());
}

/** @brief Preset fixture for fade cancellation. */
struct FadePresetEffect : ChoreographedEffect<FadePresetEffect, HoldParams> {
  using Origin = PresetChangeOrigin;
  struct Notification {
    PresetChange change;
    size_t visible_index;
    bool active;
    float opacity;
  };
  static constexpr std::array<std::string_view, 2> PRESET_IDS{"first",
                                                              "second"};
  static constexpr uint16_t PRESET_DWELL_FRAMES = 40;
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  FadePresetEffect() : ChoreographedEffect(8, 8) {}
  static constexpr PresetEntry<HoldParams> preset(size_t index) {
    return {{index == 0 ? 1.0f : 2.0f}, Segue::Preset::Fade{4}};
  }
  static constexpr bool valid_params(const HoldParams &) { return true; }
  void draw_frame() override {}
  void arm() { begin_choreography(); }
  bool attempt() { return advance_preset(); }
  void clear_timeline() { timeline.clear(); }
  void step_events(Canvas &canvas) { timeline.step(canvas); }
  void tick() { step_choreography(); }
  bool active() const { return transition.active; }
  void progress(float value) { run_transition(value); }
  void cancel() { parameter_written(); }
  void edit(float value) {
    params.value = value;
    parameter_written();
  }
  void set_preset_opacity(float value) { opacity = value; }
  void preset_changed(const PresetChange &change) override {
    notifications.push_back(
        {change, getPresetIndex(), transition.active, opacity});
    if (cancel_from_notification)
      cancel();
  }
  float value() const { return params.value; }
  float opacity = 1.0f;
  bool cancel_from_notification = false;
  std::vector<Notification> notifications;

  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        FadePresetEffect,
        Control::HookBinding<Control::ChoreographyHook::PRESET_ROW,
                             &FadePresetEffect::preset>,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &FadePresetEffect::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::PRESET_OPACITY,
                             &FadePresetEffect::set_preset_opacity>>{};
  }
};

inline void test_timeline_clear_releases_fade() {
  hs_test::reset_globals();
  FadePresetEffect effect;
  effect.arm();
  HS_EXPECT_TRUE(effect.attempt());
  effect.progress(0.25f);
  HS_EXPECT_TRUE(effect.active());
  HS_EXPECT_EQ(effect.opacity, 0.5f);
  const size_t notifications = effect.notifications.size();
  effect.clear_timeline();
  HS_EXPECT_FALSE(effect.active());
  HS_EXPECT_EQ(effect.opacity, 1.0f);
  HS_EXPECT_SIZE_OR_RETURN(effect.notifications, notifications + 1);
  const auto &notification = effect.notifications.back();
  HS_EXPECT_EQ(notification.change.from, size_t{1});
  HS_EXPECT_EQ(notification.change.to, size_t{0});
  HS_EXPECT_TRUE(notification.change.origin ==
                 FadePresetEffect::Origin::RESTORED);
  HS_EXPECT_EQ(notification.visible_index, size_t{0});
  HS_EXPECT_FALSE(notification.active);
  HS_EXPECT_EQ(notification.opacity, 1.0f);
  HS_EXPECT_EQ(effect.getPresetIndex(), 0u);
  HS_EXPECT_EQ(effect.value(), 1.0f);
  for (uint16_t frame = 1; frame < FadePresetEffect::PRESET_DWELL_FRAMES;
       ++frame) {
    effect.tick();
    HS_EXPECT_EQ(effect.getPresetIndex(), 0u);
    HS_EXPECT_FALSE(effect.active());
  }
  effect.tick();
  HS_EXPECT_EQ(effect.getPresetIndex(), 0u);
  HS_EXPECT_TRUE(effect.active());
}

inline void test_cancelled_fade_notifies_committed_index() {
  enum class Cancel { EDIT, RESTORE, MANUAL_FROM, MANUAL_TO, SYNCHRONIZED };
  for (const bool adopted : {false, true}) {
    for (const Cancel action :
         {Cancel::EDIT, Cancel::RESTORE, Cancel::MANUAL_FROM, Cancel::MANUAL_TO,
          Cancel::SYNCHRONIZED}) {
      hs_test::reset_globals();
      FadePresetEffect effect;
      effect.arm();
      HS_EXPECT_TRUE(effect.attempt());
      effect.progress(adopted ? 0.5f : 0.25f);
      HS_EXPECT_EQ(effect.notifications.size(), size_t{1});
      const bool replacement = action == Cancel::MANUAL_FROM ||
                               action == Cancel::MANUAL_TO ||
                               action == Cancel::SYNCHRONIZED;
      const size_t index =
          replacement ? size_t(action == Cancel::MANUAL_TO) : size_t(adopted);
      float expected_value = float(index + 1);
      switch (action) {
      case Cancel::EDIT:
        effect.cancel_from_notification = true;
        effect.edit(3.0f);
        expected_value = 3.0f;
        break;
      case Cancel::RESTORE:
        HS_EXPECT_TRUE(effect.restore_parameters({1, {4.0f}}));
        expected_value = 4.0f;
        break;
      case Cancel::MANUAL_FROM:
      case Cancel::MANUAL_TO:
        HS_EXPECT_TRUE(effect.selectPreset(index));
        break;
      case Cancel::SYNCHRONIZED:
        HS_EXPECT_TRUE(effect.synchronizePreset(index));
        break;
      }
      const size_t count = replacement || !adopted ? 2 : 1;
      HS_EXPECT_EQ(effect.notifications.size(), count);
      if (count == 2 && effect.notifications.size() == count) {
        const auto &notification = effect.notifications.back();
        HS_EXPECT_EQ(notification.change.from, size_t{1});
        HS_EXPECT_EQ(notification.change.to, index);
        const auto origin = action == Cancel::SYNCHRONIZED
                                ? FadePresetEffect::Origin::SYNCHRONIZED
                            : replacement ? FadePresetEffect::Origin::MANUAL
                                          : FadePresetEffect::Origin::RESTORED;
        HS_EXPECT_TRUE(notification.change.origin == origin);
        HS_EXPECT_EQ(notification.visible_index, index);
        HS_EXPECT_FALSE(notification.active);
        HS_EXPECT_EQ(notification.opacity, 1.0f);
      }
      effect.cancel();
      effect.progress(1.0f);
      HS_EXPECT_EQ(effect.notifications.size(), count);
      HS_EXPECT_EQ(effect.getPresetIndex(), index);
      HS_EXPECT_EQ(effect.value(), expected_value);
      HS_EXPECT_EQ(effect.opacity, 1.0f);
    }
  }
}

/** @brief Fade navigation follows the displayed endpoint. */
inline void test_fade_navigation_matches_display() {
  for (const bool adopted : {false, true}) {
    for (const bool next : {false, true}) {
      hs_test::reset_globals();
      FadePresetEffect effect;
      effect.arm();
      HS_EXPECT_TRUE(effect.attempt());
      effect.progress(adopted ? 0.5f : 0.25f);
      HS_EXPECT_EQ(effect.getPresetIndex(), size_t(adopted));
      HS_EXPECT_TRUE(next ? effect.nextPreset() : effect.previousPreset());
      HS_EXPECT_EQ(effect.getPresetIndex(), size_t(!adopted));
      HS_EXPECT_EQ(effect.value(), adopted ? 1.0f : 2.0f);
      HS_EXPECT_FALSE(effect.active());
    }
  }
  for (const size_t target : {size_t{0}, size_t{1}}) {
    hs_test::reset_globals();
    FadePresetEffect effect;
    effect.arm();
    HS_EXPECT_TRUE(effect.attempt());
    effect.progress(0.25f);
    HS_EXPECT_TRUE(effect.synchronizePreset(target));
    HS_EXPECT_EQ(effect.getPresetIndex(), target);
    HS_EXPECT_EQ(effect.value(), float(target + 1));
    HS_EXPECT_FALSE(effect.active());
  }
}

inline void test_cancelled_fade_names_visible_preset() {
  hs_test::reset_globals();
  FadePresetEffect effect;
  effect.arm();
  HS_EXPECT_TRUE(effect.attempt());
  effect.progress(0.25f);
  effect.cancel();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  HS_EXPECT_EQ(effect.value(), 1.0f);
  HS_EXPECT_EQ(effect.opacity, 1.0f);
  HS_EXPECT_TRUE(effect.attempt());
  effect.progress(0.5f);
  effect.cancel();
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  HS_EXPECT_EQ(effect.value(), 2.0f);
}

inline void test_cancelled_crossfade_event_cannot_step_replacement() {
  hs_test::reset_globals();
  SaturatedPresetEffect effect;
  Canvas canvas(effect);
  effect.arm();
  HS_EXPECT_TRUE(effect.attempt());
  effect.step_events(canvas);
  effect.cancel();
  HS_EXPECT_TRUE(effect.attempt());
  effect.step_events(canvas);
  HS_EXPECT_EQ(effect.elapsed(), uint16_t{1});

  int ticks = 0;
  effect.add_timer(ticks);
  for (int i = 0; i <= Timeline::MAX_EVENTS; ++i)
    HS_EXPECT_TRUE(effect.start_document_transition(0, 1));
  HS_EXPECT_EQ(Timeline::event_count(), 2);
  for (uint16_t frame = 1; frame <= 4; ++frame) {
    effect.step_events(canvas);
    HS_EXPECT_EQ(effect.elapsed(), frame);
  }
  HS_EXPECT_FALSE(effect.blending());
  HS_EXPECT_EQ(effect.value(), 2.0f);
  HS_EXPECT_EQ(Timeline::event_count(), 1);
  HS_EXPECT_EQ(ticks, 4);
}

inline void test_preset_crossfade_rejects_rearming() {
  hs_test::reset_globals();
  SaturatedPresetEffect effect;
  effect.arm();
  HS_EXPECT_TRUE(effect.attempt());
  HS_EXPECT_FALSE(effect.attempt());
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  HS_EXPECT_TRUE(effect.blending());
}

/** @brief Completed interpolation adopts the exact authored endpoint. */
inline void test_completed_crossfade_adopts_exact_endpoint() {
  hs_test::reset_globals();
  SaturatedPresetEffect effect;
  effect.arm();
  effect.set_value(1e9f);
  HS_EXPECT_TRUE(effect.attempt());
  for (int frame = 0; frame < 4; ++frame)
    effect.progress(1.0f);
  HS_EXPECT_FALSE(effect.blending());
  HS_EXPECT_EQ(effect.value(), SaturatedPresetEffect::preset(1).params.value);
  HS_EXPECT_TRUE(effect.restore_parameters(effect.serialize_parameters()));
  HS_EXPECT_EQ(effect.value(), SaturatedPresetEffect::preset(1).params.value);
}

/** @brief Automatic departures share the completing frame with the next dwell. */
inline void test_cycle_frames_conservative_departure_slack() {
  const auto probe = []<typename FX>() {
    reset_globals();
    FX effect;
    Canvas canvas(effect);
    effect.arm();
    size_t previous = effect.getPresetIndex();
    int departures = 0, first_frame = -1;
    constexpr int DWELL = FX::PRESET_DWELL_FRAMES;
    constexpr int DEPARTURE = Segue::Preset::frames(FX::preset(0).segue);
    static_assert(FX::cycle_frames() == 2 * DWELL + DEPARTURE);
    for (int frame = 1; frame <= 3 * (DWELL + DEPARTURE); ++frame) {
      effect.step_events(canvas);
      effect.tick();
      if (effect.getPresetIndex() != previous) {
        if (departures++ == 0)
          first_frame = frame;
        else {
          HS_EXPECT_EQ(frame - first_frame, DWELL + DEPARTURE - 1);
          break;
        }
        previous = effect.getPresetIndex();
      }
    }
    HS_EXPECT_EQ(departures, 2);
  };
  probe.template operator()<SaturatedPresetEffect>();
  probe.template operator()<FadePresetEffect>();
}

/** @brief Counts target adoption separately from blend completion. */
template <bool Fades>
struct FinishBlendProbe
    : ChoreographedEffect<FinishBlendProbe<Fades>, HoldParams> {
  static constexpr std::array<std::string_view, 2> PRESET_IDS{"first",
                                                              "second"};
  static constexpr uint16_t PRESET_DWELL_FRAMES = 8;
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  int adoptions = 0;
  int finishes = 0;
  FinishBlendProbe()
      : ChoreographedEffect<FinishBlendProbe<Fades>, HoldParams>(8, 8) {}
  static constexpr PresetEntry<HoldParams> preset(size_t index) {
    const HoldParams value{index == 0 ? 1.0f : 2.0f};
    if constexpr (Fades)
      return {value, Segue::Preset::Fade{4}};
    else
      return {value, Segue::Preset::Lerp{4, math::ease_linear}};
  }
  static constexpr bool valid_params(const HoldParams &) { return true; }
  void draw_frame() override {}
  void arm() {
    this->begin_choreography();
    adoptions = finishes = 0;
  }
  bool attempt() { return this->advance_preset(); }
  void progress(float value) { this->run_transition(value); }
  void adopt_params(const HoldParams &value) {
    this->params = value;
    ++adoptions;
  }
  void finish_blend(const HoldParams &value) {
    this->params = value;
    ++finishes;
  }
  void blend_params(float value) {
    this->params.value =
        this->transition.from.value +
        (this->transition.to.value - this->transition.from.value) * value;
  }
  void set_preset_opacity(float) {}
  static consteval auto choreography_hooks() {
    using Kind = Control::ChoreographyHook;
    return Control::HookSet<
        FinishBlendProbe,
        Control::HookBinding<Kind::PRESET_ROW, &FinishBlendProbe::preset>,
        Control::HookBinding<Kind::VALID_PARAMS,
                             &FinishBlendProbe::valid_params>,
        Control::HookBinding<Kind::ADOPT_PARAMS,
                             &FinishBlendProbe::adopt_params>,
        Control::HookBinding<Kind::FINISH_BLEND,
                             &FinishBlendProbe::finish_blend>,
        Control::HookBinding<Kind::BLEND_PARAMS,
                             &FinishBlendProbe::blend_params>,
        Control::HookBinding<Kind::PRESET_OPACITY,
                             &FinishBlendProbe::set_preset_opacity>>{};
  }
};

/** @brief Automatic Lerp/Fade completion uses FINISH_BLEND; manual snaps adopt. */
inline void test_finish_blend_dispatch() {
  const auto probe = []<bool Fades>() {
    hs_test::reset_globals();
    FinishBlendProbe<Fades> effect;
    effect.arm();
    HS_EXPECT_TRUE(effect.attempt());
    effect.progress(0.25f);
    HS_EXPECT_EQ(effect.finishes, 0);
    effect.progress(0.5f);
    HS_EXPECT_EQ(effect.finishes, Fades ? 1 : 0);
    effect.progress(0.75f);
    effect.progress(1.0f);
    HS_EXPECT_EQ(effect.finishes, 1);
    HS_EXPECT_EQ(effect.adoptions, 0);
    effect.finishes = 0;
    HS_EXPECT_TRUE(effect.selectPreset(0));
    HS_EXPECT_EQ(effect.adoptions, 1);
    HS_EXPECT_EQ(effect.finishes, 0);
  };
  probe.template operator()<false>();
  probe.template operator()<true>();
}

/** @brief Parameter set of the ChoreographedEffect probes: one animated float. */
struct ChoreoProbeParams {
  /** @brief Normalized level controlled by the probe choreography. */
  float level = 0.0f;
};

/**
 * @brief Probe pinning a Segue::Preset::Fade departure.
 * @details Records every set_preset_opacity sample and the parameter level.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 */
template <int W, int H>
class FadeChoreoProbe
    : public ChoreographedEffect<FadeChoreoProbe<W, H>, ChoreoProbeParams> {
  using Choreography =
      ChoreographedEffect<FadeChoreoProbe<W, H>, ChoreoProbeParams>;
  friend Choreography;

public:
  /** @brief Parameter block exposed by the probe. */
  using Params = ChoreoProbeParams;
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Transition applied when the current preset departs. */
  static constexpr Segue::Preset::Fade DEPARTURE{8, math::ease_in_out_sin};
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 12;
  /** @brief Authored parameter blocks and transitions of the probe presets. */
  static constexpr std::array<PresetEntry<Params>, 3> PRESETS = {
      {{{0.25f}, DEPARTURE}, {{0.5f}, DEPARTURE}, {{0.75f}, DEPARTURE}}};

  /** @brief Checks whether the probe level lies in its accepted range.
   * @param p Candidate probe controls.
   * @return Whether the probe accepts the level.
   */
  static bool valid_params(const Params &p) {
    return p.level >= 0.0f && p.level <= 1.0f;
  }

  /** @brief Constructs the fade choreography probe. */
  FadeChoreoProbe() : Choreography(W, H) {}

  /** @brief Starts the probe choreography. */
  void init() override { this->begin_choreography(); }

  /** @brief Steps the probe timeline and preset choreography. */
  void draw_frame() override {
    Canvas canvas(*this);
    this->timeline.step(canvas);
    this->step_choreography();
  }

  /** @brief Live level, which a preset change snaps.
   * @return Current normalized choreography level.
   */
  float level() const { return this->params.level; }

  int opacity_samples = 0;     /**< Opacity samples the base fed. */
  float min_opacity = 2.0f;    /**< Lowest opacity sample seen. */
  float last_opacity = -1.0f;  /**< Most recent opacity sample. */
  float dimming_level = -1.0f; /**< Level while the opacity last fell. */
  float rising_level = -1.0f;  /**< Level while the opacity last rose. */

private:
  void set_preset_opacity(float value) {
    ++opacity_samples;
    if (value < last_opacity && value > 0.0f)
      dimming_level = this->params.level;
    else if (value > last_opacity)
      rising_level = this->params.level;
    last_opacity = value;
    min_opacity = std::min(min_opacity, value);
  }

public:
  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        FadeChoreoProbe,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &FadeChoreoProbe::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::PRESET_OPACITY,
                             &FadeChoreoProbe::set_preset_opacity>>{};
  }
};

/**
 * @brief Probe pinning the Segue::Preset::Lerp transition hooks.
 * @details Counts transition_armed and blend_params calls and writes the blend
 * itself, so a cancelled crossfade shows up as a blend that stops writing.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @tparam Animated Whether to register "Level" as an animated parameter so
 *         manual edits pause animations.
 */
template <int W, int H, bool Animated = true>
class LerpChoreoProbe
    : public ChoreographedEffect<LerpChoreoProbe<W, H, Animated>,
                                 ChoreoProbeParams> {
  using Choreography =
      ChoreographedEffect<LerpChoreoProbe<W, H, Animated>, ChoreoProbeParams>;
  friend Choreography;

public:
  /** @brief Parameter block exposed by the probe. */
  using Params = ChoreoProbeParams;
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Transition applied when the current preset departs. */
  static constexpr Segue::Preset::Lerp DEPARTURE{8, math::ease_linear};
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 12;
  /** @brief Authored parameter blocks and transitions of the probe presets. */
  static constexpr std::array<PresetEntry<Params>, 2> PRESETS = {
      {{{0.0f}, DEPARTURE}, {{1.0f}, DEPARTURE}}};

  /** @brief Checks whether the probe level lies in its accepted range.
   * @param p Candidate probe controls.
   * @return Whether the probe accepts the level.
   */
  static bool valid_params(const Params &p) {
    return p.level >= 0.0f && p.level <= 1.0f;
  }

  /** @brief Constructs the lerp choreography probe. */
  LerpChoreoProbe() : Choreography(W, H) {}

  /** @brief Starts the probe choreography. */
  void init() override {
    if constexpr (Animated)
      this->register_animated_param("Level", &this->params.level, 0.0f, 1.0f);
    else
      this->register_param("Level", &this->params.level, 0.0f, 1.0f);
    this->begin_choreography();
  }

  /** @brief Steps the probe timeline and preset choreography. */
  void draw_frame() override {
    Canvas canvas(*this);
    this->timeline.step(canvas);
    this->step_choreography();
  }

  /** @brief Live level, which the blend rewrites every frame it runs.
   * @return Current normalized choreography level.
   */
  float level() const { return this->params.level; }

  int armed_count = 0;        /**< transition_armed calls seen. */
  float armed_target = -1.0f; /**< Level the last arming named. */
  int blend_calls = 0;        /**< blend_params calls seen. */

private:
  void transition_armed(const Params &target) {
    ++armed_count;
    armed_target = target.level;
  }

  void blend_params(float progress) {
    ++blend_calls;
    this->params.level = hs::lerp(this->transition.from.level,
                                  this->transition.to.level, progress);
  }

public:
  /** @brief Explicit choreography customization bindings.
   * @return Type-only hook list. */
  static consteval auto choreography_hooks() {
    return Control::HookSet<
        LerpChoreoProbe,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &LerpChoreoProbe::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::TRANSITION_ARMED,
                             &LerpChoreoProbe::transition_armed>,
        Control::HookBinding<Control::ChoreographyHook::BLEND_PARAMS,
                             &LerpChoreoProbe::blend_params>>{};
  }
};

/**
 * @brief Pins a Segue::Preset::Fade departure.
 * @details After the dwell the departing preset holds while the opacity falls,
 * the next preset is adopted in the dark and holds while it rises back to
 * full, the cadence wraps the table, and a pause shows full opacity.
 */
inline void test_choreography_fade_departure() {
  using FX = FadeChoreoProbe<8, 8>;
  constexpr int DWELL = FX::PRESET_DWELL_FRAMES;
  constexpr int FADE = FX::DEPARTURE.frames;

  reset_globals();
  FX effect;
  effect.init();
  HS_EXPECT_EQ(effect.getPresetCount(), size_t{3});
  hs_test::run_frames(effect, DWELL);
  HS_EXPECT_EQ(effect.opacity_samples, 0);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  HS_EXPECT_EQ(effect.level(), 0.25f);

  hs_test::run_frames(effect, FADE / 4);
  HS_EXPECT_LT(fabsf(effect.last_opacity - 0.70710678f), 1e-5f);
  hs_test::run_frames(effect, FADE + 1 - FADE / 4);
  HS_EXPECT_EQ(effect.opacity_samples, FADE);
  HS_EXPECT_EQ(effect.dimming_level, 0.25f);
  HS_EXPECT_EQ(effect.rising_level, 0.5f);
  HS_EXPECT_LE(effect.min_opacity, 1e-3f);
  HS_EXPECT_EQ(effect.last_opacity, 1.0f);
  HS_EXPECT_EQ(effect.level(), 0.5f);

  // The cadence wraps the table back to the first preset.
  int frames = 0;
  while (effect.getPresetIndex() != 0 && frames < 4 * (DWELL + FADE)) {
    hs_test::run_frames(effect, 1);
    ++frames;
  }
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  hs_test::run_frames(effect, FADE + 1);
  HS_EXPECT_EQ(effect.level(), 0.25f);

  // Paused mid-fade: full opacity, and no advance while paused.
  HS_EXPECT_TRUE(effect.selectPreset(0));
  effect.setAnimationsPaused(false);
  hs_test::run_frames(effect, DWELL + 2);
  HS_EXPECT_LT(effect.last_opacity, 1.0f);
  const size_t held = effect.getPresetIndex();
  effect.setAnimationsPaused(true);
  hs_test::run_frames(effect, 2 * (DWELL + FADE));
  HS_EXPECT_EQ(effect.last_opacity, 1.0f);
  HS_EXPECT_EQ(effect.getPresetIndex(), held);
  HS_EXPECT_TRUE(effect.selectPreset(0));
  hs_test::run_frames(effect, 1);
  HS_EXPECT_EQ(effect.last_opacity, 1.0f);
  HS_EXPECT_EQ(effect.level(), 0.25f);
}

/** @brief A paused fade resumes its opacity samples and adopts its target. */
inline void test_choreography_fade_resumes_after_pause() {
  using FX = FadeChoreoProbe<8, 8>;
  reset_globals();
  FX effect;
  effect.init();
  hs_test::run_frames(effect, FX::PRESET_DWELL_FRAMES + 2);
  HS_EXPECT_LT(effect.last_opacity, 1.0f);
  effect.setAnimationsPaused(true);
  hs_test::run_frames(effect, 2 * FX::DEPARTURE.frames);
  HS_EXPECT_EQ(effect.last_opacity, 1.0f);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  effect.setAnimationsPaused(false);
  hs_test::run_frames(effect, 1);
  HS_EXPECT_LT(effect.last_opacity, 1.0f);
  hs_test::run_frames(effect, FX::DEPARTURE.frames);
  HS_EXPECT_EQ(effect.last_opacity, 1.0f);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  HS_EXPECT_EQ(effect.level(), 0.5f);
}

/**
 * @brief Pins the two Segue::Preset::Lerp transition hooks.
 * @details transition_armed fires once per automatic crossfade, with the
 * incoming preset; parameter_written ends the crossfade in flight, so
 * the blend stops rewriting the value the write just landed.
 */
inline void test_choreography_lerp_transition_hooks() {
  const auto check = []<bool Animated>() {
    using FX = LerpChoreoProbe<8, 8, Animated>;
    reset_globals();
    FX effect;
    effect.init();
    HS_EXPECT_EQ(effect.armed_count, 0);
    HS_EXPECT_EQ(effect.level(), 0.0f);

    // The dwell's last frame arms the crossfade to PRESETS[1].
    hs_test::run_frames(effect, FX::PRESET_DWELL_FRAMES);
    HS_EXPECT_EQ(effect.armed_count, 1);
    HS_EXPECT_EQ(effect.armed_target, 1.0f);
    HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});

    // Mid-crossfade the level is strictly between the endpoints.
    hs_test::run_frames(effect, FX::DEPARTURE.frames / 2);
    HS_EXPECT_GT(effect.blend_calls, 0);
    HS_EXPECT_GT(effect.level(), 0.0f);
    HS_EXPECT_LT(effect.level(), 1.0f);

    const int blends = effect.blend_calls;
    HS_EXPECT_EQ(effect.updateParameter("Level", 0.3f),
                 ParamSetResult::APPLIED);
    hs_test::run_frames(effect, Animated ? 2 * FX::DEPARTURE.frames
                                         : FX::DEPARTURE.frames / 2);
    HS_EXPECT_EQ(effect.blend_calls, blends);
    HS_EXPECT_EQ(effect.level(), 0.3f);
    HS_EXPECT_EQ(effect.armed_count, 1);
    HS_EXPECT_EQ(effect.animations_paused(), Animated);
  };
  check.template operator()<true>();
  check.template operator()<false>();
}

/** @brief Capture settles a running Lerp but preserves paused and edited values. */
inline void test_settle_preset_blend() {
  using FX = LerpChoreoProbe<8, 8, false>;
  reset_globals();
  FX effect;
  effect.init();
  PresetHost &host = effect;
  hs_test::run_frames(effect,
                      FX::PRESET_DWELL_FRAMES + FX::DEPARTURE.frames / 2);
  const float held = effect.level();
  HS_EXPECT_GT(held, 0.0f);
  HS_EXPECT_LT(held, 1.0f);
  host.setAnimationsPaused(true);
  host.settlePresetBlend();
  HS_EXPECT_EQ(effect.level(), held);
  host.setAnimationsPaused(false);
  host.settlePresetBlend();
  HS_EXPECT_EQ(host.getPresetIndex(), size_t{1});
  HS_EXPECT_EQ(effect.level(), FX::PRESETS[1].params.level);
  HS_EXPECT_FALSE(host.animations_paused());
  hs_test::run_frames(effect, 1);
  HS_EXPECT_EQ(effect.level(), FX::PRESETS[1].params.level);

  HS_EXPECT_EQ(effect.updateParameter("Level", 0.3f), ParamSetResult::APPLIED);
  HS_EXPECT_FALSE(host.animations_paused());
  host.settlePresetBlend();
  HS_EXPECT_EQ(effect.level(), 0.3f);
}

/** @brief Pausing holds an in-flight preset blend and permits manual tuning. */
inline void test_choreography_lerp_pause_policy() {
  using FX = LerpChoreoProbe<8, 8>;
  reset_globals();
  FX effect;
  effect.init();
  effect.setAnimationsPaused(true);
  hs_test::run_frames(effect, 2 * FX::PRESET_DWELL_FRAMES);
  HS_EXPECT_EQ(effect.armed_count, 0);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  effect.setAnimationsPaused(false);
  hs_test::run_frames(effect, FX::PRESET_DWELL_FRAMES + 3);
  const float held = effect.level();
  const int blends = effect.blend_calls;
  const size_t preset = effect.getPresetIndex();
  HS_EXPECT_GT(held, 0.0f);
  HS_EXPECT_LT(held, 1.0f);
  effect.setAnimationsPaused(true);
  hs_test::run_frames(effect, 2 * FX::PRESET_DWELL_FRAMES);
  HS_EXPECT_EQ(effect.level(), held);
  HS_EXPECT_EQ(effect.blend_calls, blends);
  HS_EXPECT_EQ(effect.getPresetIndex(), preset);
  effect.setAnimationsPaused(false);
  hs_test::run_frames(effect, FX::DEPARTURE.frames);
  HS_EXPECT_EQ(effect.level(), 1.0f);

  HS_EXPECT_TRUE(effect.selectPreset(0));
  effect.setAnimationsPaused(false);
  hs_test::run_frames(effect, FX::PRESET_DWELL_FRAMES + 3);
  effect.setAnimationsPaused(true);
  const int edited_blends = effect.blend_calls;
  HS_EXPECT_EQ(effect.updateParameter("Level", 0.3f), ParamSetResult::APPLIED);
  hs_test::run_frames(effect, 2 * FX::PRESET_DWELL_FRAMES);
  HS_EXPECT_EQ(effect.level(), 0.3f);
  HS_EXPECT_EQ(effect.blend_calls, edited_blends);
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
}

static_assert(Segue::Preset::clear_step(5) == 4);
static_assert(Segue::Preset::clear_step(42) == 22);
static_assert(Segue::Preset::clear_step(65535) == 32769);
static_assert(!Segue::Preset::freezes_outgoing(Segue::Preset::Snap{}));
static_assert(!Segue::Preset::freezes_outgoing(Segue::Preset::Melt{0}));
static_assert(!Segue::Preset::valid_polar(Segue::Preset::Melt{4}));
static_assert(!Segue::Preset::valid_polar(Segue::Preset::Crumble{1}));
static_assert(!Segue::Preset::valid_polar(Segue::Preset::Melt{42, 1.1f}));
static_assert(!Segue::Preset::valid_polar(Segue::Preset::Crumble{42, -0.1f}));
static_assert(!Segue::Preset::valid_polar(Segue::Preset::Melt{
    5, std::numeric_limits<float>::quiet_NaN()}));

/** @brief Mixed live and frozen departures on a moving timeline. */
struct PolarProbe : ChoreographedEffect<PolarProbe, HoldParams> {
  static constexpr std::array<std::string_view, 5> PRESET_IDS{
      "grains", "sheet", "blend", "fade", "collapse"};
  static constexpr uint16_t PRESET_DWELL_FRAMES = 64;
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  static constexpr std::array<PresetEntry<HoldParams>, 5> PRESETS{{
      {{1.0f}, Segue::Preset::Crumble{}},
      {{2.0f}, Segue::Preset::Melt{12, 0.5f, false, math::ease_in_out_sin}},
      {{3.0f}, Segue::Preset::Lerp{5, math::ease_linear, true}},
      {{4.0f}, Segue::Preset::Fade{5, math::ease_linear, true}},
      {{5.0f}, Segue::Preset::Collapse{5, math::ease_linear, true}},
  }};

  static consteval bool supports_departure(const Segue::Preset::Departure &) {
    return true;
  }
  static constexpr bool valid_params(const HoldParams &) { return true; }
  void set_envelope(float value) { envelope = value; }
  void capture_frozen_lerp() { ++captures; }
  void release_departure() { ++releases; }
  void finish(const HoldParams &target) {
    params = target;
    ++adoptions;
  }
  void blend(float t) {
    params.value = hs::lerp(transition.from.value, transition.to.value, t);
  }

  static consteval auto choreography_hooks() {
    return Control::HookSet<
        PolarProbe,
        Control::HookBinding<Control::ChoreographyHook::VALID_PARAMS,
                             &PolarProbe::valid_params>,
        Control::HookBinding<Control::ChoreographyHook::BLEND_PARAMS,
                             &PolarProbe::blend>,
        Control::HookBinding<Control::ChoreographyHook::PRESET_OPACITY,
                             &PolarProbe::set_envelope>,
        Control::HookBinding<Control::ChoreographyHook::PRESET_HEIGHT,
                             &PolarProbe::set_envelope>,
        Control::HookBinding<Control::ChoreographyHook::FINISH_BLEND,
                             &PolarProbe::finish>>{};
  }

  PolarProbe() : ChoreographedEffect(8, 8) {
    begin_choreography();
    timer = timeline.add_get(
        0,
        Animation::PeriodicTimer(1, [this](Canvas &) { ++ticks; },
                                 {.repeat = true}),
        Timeline::Pin::PINNED);
    timeline.add(0, Animation::PeriodicTimer(1, [](Canvas &) {}));
    timeline.add(2,
                 Animation::PeriodicTimer(1, [this](Canvas &) { ++delayed; }));
  }
  void draw_frame() override {
    Canvas canvas(*this);
    if (transition.holding() && !transition.pending)
      step_frozen(canvas);
    else
      timeline.step(canvas);
    step_choreography();
    transition.pending = false;
  }
  void tick() {
    draw_frame();
    advance_display();
  }
  using ChoreographedEffect::params;
  using ChoreographedEffect::timeline;
  using ChoreographedEffect::transition;
  using ChoreographedEffect::advance_preset;
  Animation::PeriodicTimer *timer = nullptr;
  float envelope = 1.0f;
  int ticks = 0, delayed = 0, adoptions = 0, captures = 0, releases = 0;
};

inline void test_polar_dispatch_and_handoff() {
  hs_test::reset_globals();
  HS_EXPECT_EQ(Segue::Preset::polar_progress(6, 42, math::ease_out_elastic),
               1.0f);
  HS_EXPECT_EQ(Segue::Preset::polar_progress(26, 42, math::ease_out_elastic),
               1.0f);
  PolarProbe probe;
  HS_EXPECT_TRUE(probe.start_document_transition(0, 1));
  probe.tick();
  HS_EXPECT_EQ(probe.transition.seed,
               Pullback::instance_hash("grains", "sheet"));
  HS_EXPECT_EQ(probe.transition.elapsed_frames, 0);
  HS_EXPECT_EQ(Timeline::event_count(), 3);
  for (int step = 1; step <= 42; ++step) {
    const float before = probe.envelope;
    probe.setAnimationsPaused(true);
    probe.tick();
    HS_EXPECT_EQ(probe.transition.elapsed_frames, step - 1);
    HS_EXPECT_EQ(probe.envelope, before);
    probe.setAnimationsPaused(false);
    probe.tick();
    HS_EXPECT_EQ(probe.transition.elapsed_frames, step);
    HS_EXPECT_EQ(probe.transition.descent(),
                 step > 2 && step < 42 ? float((step - 2) % 20) / 20 : 0.0f);
    HS_EXPECT_EQ(probe.getPresetIndex(), size_t(step >= 22));
    HS_EXPECT_EQ(probe.adoptions, int(step >= 22));
    HS_EXPECT_EQ(probe.releases, int(step >= 22));
    HS_EXPECT_EQ(probe.envelope, step == 22 ? 0.0f : 1.0f);
    HS_EXPECT_EQ(probe.transition.active, step < 42);
    HS_EXPECT_EQ(Timeline::event_count(), 1 + int(step <= 22) + int(step < 42));
    if (step <= 22) {
      HS_EXPECT_EQ(probe.ticks, 1);
      HS_EXPECT_EQ(Timeline::frame(), 1u);
      HS_EXPECT_EQ(probe.delayed, 0);
    }
  }
  HS_EXPECT_EQ(probe.delayed, 1);
  HS_EXPECT_TRUE(probe.advance_preset());
  const int initial = probe.ticks;
  for (int step = 0; step <= 12; ++step) {
    probe.tick();
    HS_EXPECT_EQ(probe.ticks, initial + 1 + step);
    HS_EXPECT_EQ(probe.transition.elapsed_frames, step);
    HS_EXPECT_EQ(probe.transition.descent(),
                 step > 2 && step < 12
                     ? math::ease_in_out_sin(float((step - 2) % 5) / 5)
                     : 0.0f);
    HS_EXPECT_EQ(probe.envelope, step == 7 ? 0.0f : 1.0f);
    HS_EXPECT_EQ(probe.adoptions, 1 + int(step >= 7));
  }
}

inline void test_frozen_blend_and_midpoint() {
  for (size_t edge : {2u, 3u, 4u}) {
    hs_test::reset_globals();
    PolarProbe probe;
    HS_EXPECT_TRUE(probe.start_document_transition(edge, (edge + 1) % 5));
    probe.tick();
    for (int step = 1; step <= 5; ++step) {
      probe.tick();
      if (edge == 2) {
        HS_EXPECT_EQ(probe.captures, step);
        HS_EXPECT_NEAR(probe.params.value, 3.0f + float(step) / 5, 1e-6f);
        HS_EXPECT_EQ(probe.adoptions, int(step == 5));
      } else {
        HS_EXPECT_NEAR(probe.envelope, fabsf(1.0f - 2.0f * step / 5), 1e-6f);
        HS_EXPECT_EQ(probe.adoptions, int(step >= 3));
      }
      HS_EXPECT_EQ(probe.releases, int(edge != 2 && step >= 3));
      if (edge == 2 || step <= 3)
        HS_EXPECT_EQ(probe.ticks, 1);
      if (step == 2) {
        probe.setAnimationsPaused(true);
        probe.tick();
        HS_EXPECT_EQ(probe.captures, edge == 2 ? 2 : 0);
        HS_EXPECT_EQ(probe.envelope, 1.0f);
        HS_EXPECT_EQ(probe.ticks, 1);
        probe.setAnimationsPaused(false);
      }
    }
    HS_EXPECT_FALSE(probe.transition.active);
    HS_EXPECT_FALSE(Timeline::has_owner(&probe.transition.serial));
  }
}

inline void test_frozen_dispatch_rejects_stale_owner() {
  for (bool duplicate : {false, true}) {
    hs_test::reset_globals();
    PolarProbe probe;
    HS_EXPECT_TRUE(probe.start_document_transition(0, 1));
    probe.tick();
    auto *owner = &probe.transition.serial;
    if (duplicate)
      probe.timeline.add_get(
          0, Animation::Progress([](float) {}, 3, math::ease_linear),
          Timeline::Pin::UNPINNED, nullptr, owner);
    else
      probe.timeline.cancel_owner(owner);
    probe.tick();
    HS_EXPECT_FALSE(probe.transition.active);
    HS_EXPECT_EQ(probe.getPresetIndex(), 0u);
    HS_EXPECT_EQ(probe.ticks, 1);
    HS_EXPECT_TRUE(probe.advance_preset());
    probe.tick();
    probe.tick();
    HS_EXPECT_EQ(probe.transition.elapsed_frames, 1);
    HS_EXPECT_EQ(probe.ticks, 2);
  }
}

inline void test_frozen_callback_and_clear() {
  hs_test::reset_globals();
  PolarProbe probe;
  probe.timeline.add(0, Animation::PeriodicTimer(1, [&probe](Canvas &) {
                       HS_EXPECT_TRUE(probe.advance_preset());
                     }));
  probe.tick();
  HS_EXPECT_TRUE(probe.transition.holding());
  HS_EXPECT_EQ(probe.transition.elapsed_frames, 0);
  probe.tick();
  HS_EXPECT_EQ(probe.transition.elapsed_frames, 1);
  probe.timer->cancel();
  int count = Timeline::event_count();
  probe.timeline.add_clear_hook(&count, [](void *value) {
    HS_EXPECT_EQ(*static_cast<int *>(value), Timeline::event_count());
  });
  probe.timeline.clear();
  HS_EXPECT_EQ(Timeline::event_count(), 0);
  HS_EXPECT_FALSE(probe.transition.active);
  HS_EXPECT_EQ(probe.releases, 1);
  HS_EXPECT_EQ(probe.getPresetIndex(), 0u);
}

/**
 * @brief Runs the preset choreography test cases.
 * @return The module's failure count.
 */
inline int run_presets_tests() {
  hs_test::ModuleFixture fixture("presets");

  HS_RUN(test_frozen_callback_and_clear);
  HS_RUN(test_polar_dispatch_and_handoff);
  HS_RUN(test_frozen_blend_and_midpoint);
  HS_RUN(test_frozen_dispatch_rejects_stale_owner);
  HS_RUN(test_finish_blend_dispatch);
  HS_RUN(test_cycle_frames_conservative_departure_slack);
  HS_RUN(test_all_presets_in_ranges_folds_predicate);
  HS_RUN(test_discrete_field_curves);
  HS_RUN(test_apply_if_changed);
  HS_RUN(test_preset_zero_supplies_startup_params);
  HS_RUN(test_hold_initial_preset_overrides_first_dwell);
  HS_RUN(test_preset_saturation_veto_restarts_dwell);
  HS_RUN(test_transition_admitted_refuses_departure);
  HS_RUN(test_preset_crossfade_rejects_rearming);
  HS_RUN(test_completed_crossfade_adopts_exact_endpoint);
  HS_RUN(test_fade_navigation_matches_display);
  HS_RUN(test_cancelled_fade_names_visible_preset);
  HS_RUN(test_timeline_clear_releases_fade);
  HS_RUN(test_cancelled_fade_notifies_committed_index);
  HS_RUN(test_cancelled_crossfade_event_cannot_step_replacement);
  HS_RUN(test_choreography_fade_departure);
  HS_RUN(test_choreography_fade_resumes_after_pause);
  HS_RUN(test_choreography_lerp_transition_hooks);
  HS_RUN(test_settle_preset_blend);
  HS_RUN(test_choreography_lerp_pause_policy);

  return fixture.result();
}

} // namespace presets_tests
} // namespace hs_test
