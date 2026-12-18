/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file preset_departure.h
 * @brief Automatic preset departure policies. */

#include <cstdint>
#include <variant>
#include "core/engine/concepts.h"
#include "core/math/easing.h"

namespace Segue {
/**
 * @brief Preset-transition policies: how ChoreographedEffect carries an
 * AUTOMATIC preset change onto its target parameter set.
 * @details Each preset names the policy it departs by (PresetEntry::segue),
 * whichever preset comes next. MANUAL and SYNCHRONIZED changes always snap.
 */
namespace Preset {

/** @brief Departure: adopt the next preset immediately; no transition state. */
struct Snap {};

/**
 * @brief Departure: parameter-space crossfade. ChoreographedEffect drives
 * the BLEND_PARAMS hook from the departing to the next set, defaulting to
 * described-field interpolation.
 */
struct Lerp {
  uint16_t frames = 0; /**< Frames the parameter crossfade spans. */
  EasingFn easing =
      math::ease_linear;        /**< Easing applied to the blend progress. */
  bool freeze_outgoing = false; ///< Hold simulation until handoff.
};

/**
 * @brief Dims the departing preset, adopts the next when eased progress
 * reaches 0.5, then brightens it to full.
 * @details Opacity reaches zero only on a frame whose eased progress is
 * exactly 0.5. ChoreographedEffect feeds opacity to the PRESET_OPACITY
 * hook and holds full opacity while paused.
 */
struct Fade {
  uint16_t frames =
      0; /**< Dim/brighten duration; zero selects an immediate snap. */
  EasingFn easing = math::ease_linear; ///< Easing applied to fade progress.
  bool freeze_outgoing = false;        ///< Hold simulation until handoff.
};

/** @brief Compresses screen latitude to the equator, swaps presets when
 * eased progress reaches 0.5 and expands the incoming image. */
struct Collapse {
  uint16_t frames = 0; ///< Total duration in frames, or zero to snap.
  EasingFn easing = math::ease_linear; ///< Easing applied to collapse progress.
  bool freeze_outgoing = false;        ///< Hold simulation until handoff.
};

/** @brief Release individual grains toward the south pole. */
struct Crumble {
  uint16_t frames = 42;                ///< Duration including both falls.
  float noise = 0.65f;                 ///< Grain release jitter in [0, 1].
  bool freeze_outgoing = true;         ///< Hold each pose during its fall.
  EasingFn easing = math::ease_linear; ///< Curve for descent and arrival.
};

/** @brief Stretch the image along draining meridians. */
struct Melt {
  uint16_t frames = 42;        ///< Duration including both falls.
  float viscosity = 0.55f;     ///< Initial resistance to motion in [0, 1].
  bool freeze_outgoing = true; ///< Hold simulation until handoff.
  EasingFn easing = math::ease_linear; ///< Curve for descent and arrival.
};

/** @brief The clear draw between the two falls.
 * @param frames Timed polar duration, at least five steps.
 * @return One-based clear step. */
constexpr uint16_t clear_step(uint16_t frames) {
  return static_cast<uint16_t>((uint32_t{frames} + 3) / 2);
}

/** @brief Ease the two moving phases separately, leaving the handoff fixed.
 * @param step Current evaluation in [0, frames].
 * @param frames Timed polar duration, at least five steps.
 * @param curve Easing for each phase.
 * @return Local clock for the current fall. */
inline float polar_progress(uint16_t step, uint16_t frames, EasingFn curve) {
  const uint16_t clear = clear_step(frames);
  if (step <= 2 || step == clear)
    return 0.0f;
  if (step == frames)
    return 1.0f;
  const uint16_t start = step < clear ? 2 : clear;
  const uint16_t end = step < clear ? clear : frames;
  return hs::clamp(curve(static_cast<float>(step - start) / (end - start)),
                   0.0f, 1.0f);
}

/** @brief How a preset departs: the policy of the automatic transition that
 * leaves it. */
using Departure = std::variant<Snap, Lerp, Fade, Collapse, Crumble, Melt>;

namespace detail {

/** @brief Timing controls shared by departure policies. */
struct Timing {
  uint16_t frames;      ///< Transition duration in frames.
  EasingFn easing;      ///< Curve applied to transition progress.
  bool freeze_outgoing; ///< Whether the source stays frozen until handoff.
};

/** @param departure Preset policy.
 * @return Timing of the active policy. */
constexpr Timing timing(const Departure &departure) {
  static_assert(std::variant_size_v<Departure> == 6,
                "Update departure timing for new policies");
  const auto from = [](const auto &policy) {
    return Timing{policy.frames, policy.easing, policy.freeze_outgoing};
  };
  if (const auto *lerp = std::get_if<Lerp>(&departure))
    return from(*lerp);
  if (const auto *fade = std::get_if<Fade>(&departure))
    return from(*fade);
  if (const auto *collapse = std::get_if<Collapse>(&departure))
    return from(*collapse);
  if (const auto *crumble = std::get_if<Crumble>(&departure))
    return from(*crumble);
  if (const auto *melt = std::get_if<Melt>(&departure))
    return from(*melt);
  return {0, math::ease_linear, false};
}

} // namespace detail

/** @brief Easing applied to transition progress.
 *  @param departure Preset transition policy.
 *  @return The selected curve, or linear for a snap. */
constexpr EasingFn easing(const Departure &departure) {
  return detail::timing(departure).easing;
}

/** @brief Frames a departure spans; zero for Snap.
 *  @param departure Departure policy to measure.
 *  @return Duration in frames. */
constexpr uint16_t frames(const Departure &departure) {
  return detail::timing(departure).frames;
}

/** @param departure Resolved preset policy.
 * @return Whether simulation stops for outgoing draws. */
constexpr bool freezes_outgoing(const Departure &departure) {
  const auto timing = detail::timing(departure);
  return timing.frames && timing.freeze_outgoing;
}

/** @param departure Preset policy.
 * @return Whether this edge has a nonzero polar descent. */
constexpr bool polar(const Departure &departure) {
  return (std::holds_alternative<Crumble>(departure) ||
          std::holds_alternative<Melt>(departure)) &&
         frames(departure) != 0;
}

/** @param departure Crumble or Melt policy.
 * @return Noise or viscosity. */
constexpr float polar_control(const Departure &departure) {
  if (const auto *crumble = std::get_if<Crumble>(&departure))
    return crumble->noise;
  return std::get<Melt>(departure).viscosity;
}

/** @param departure Preset policy.
 * @return Whether any polar duration and control are valid. */
constexpr bool valid_polar(const Departure &departure) {
  if (!std::holds_alternative<Crumble>(departure) &&
      !std::holds_alternative<Melt>(departure))
    return true;
  const float control = polar_control(departure);
  return (!frames(departure) || frames(departure) >= 5) && control >= 0.0f &&
         control <= 1.0f;
}

} // namespace Preset
} // namespace Segue
