/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file snapshot.h
 * @brief Chain-operator runtime state snapshot codecs.
 */

#include "core/platform/build_features.h"
#if HS_ENABLE_CHAIN_INTERPRETER

#include <bit>
#include "core/render/pullback/operators.h"

namespace Pullback::Interp {

namespace Detail {
/**
 * @brief Whether @p value is a finite normalized phase in [0, 1).
 * @param value Phase to check.
 * @return True when admissible.
 */
inline bool snapshot_phase(float value) {
  return Pattern::finite(value) && value >= 0.0f && value < 1.0f;
}
/** @brief Checks a binary64 ripple phase.
 * @param value Phase to check.
 * @return Whether the phase is finite and in [0, 1). */
inline bool snapshot_phase(double value) {
  constexpr uint64_t EXPONENT = 0x7ff0000000000000ULL;
  return (std::bit_cast<uint64_t>(value) & EXPONENT) != EXPONENT &&
         value >= 0.0 && value < 1.0;
}
/**
 * @brief Whether @p value is a finite angle with magnitude below 2π.
 * @param value Angle in radians.
 * @return True when admissible.
 */
inline bool snapshot_angle(float value) {
  return Pattern::finite(value) && fabsf(value) < math::TWO_PI_F;
}
/**
 * @brief Whether @p value is a finite unit vector.
 * @param value Vector to check.
 * @return True when admissible.
 */
inline bool snapshot_unit(const math::Vector &value) {
  return Pattern::finite(value.x) && Pattern::finite(value.y) &&
         Pattern::finite(value.z) &&
         fabsf(math::dot(value, value) - 1.0f) < 1e-4f;
}
/**
 * @brief Whether @p value is a finite unit quaternion.
 * @param value Quaternion to check.
 * @return True when admissible.
 */
inline bool snapshot_unit(const math::Quaternion &value) {
  return Pattern::finite(value.r) && Pattern::finite(value.v.x) &&
         Pattern::finite(value.v.y) && Pattern::finite(value.v.z) &&
         fabsf(math::dot(value, value) - 1.0f) < 1e-4f;
}
} // namespace Detail

/** @brief Snapshot codec of the per-frame probability sampling clock. */
template <> struct RuntimeStateCodec<Op::ProbabilityClockState> {
  /** @brief Captures the sampling seed and frame.
   * @param state Clock state.
   * @return Probability clock snapshot. */
  static RuntimeSnapshot capture(const Op::ProbabilityClockState &state) {
    return ProbabilityClockSnapshot{state.seed, state.frame};
  }

  /** @brief Restores the sampling seed and frame.
   * @param state Destination clock.
   * @param snapshot Captured clock.
   * @return False on a different snapshot kind. */
  static bool restore(Op::ProbabilityClockState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<ProbabilityClockSnapshot>(&snapshot);
    if (!value)
      return false;
    state.seed = value->seed;
    state.frame = value->frame;
    return true;
  }
};

/** @brief Snapshot codec of Op::SpatialWalkState. */
template <> struct RuntimeStateCodec<Op::SpatialWalkState> {
  /**
   * @brief Captures @p state.
   * @param state State to capture.
   * @return A SpatialWalkSnapshot.
   */
  static RuntimeSnapshot capture(const Op::SpatialWalkState &state) {
    return SpatialWalkSnapshot{state.noise_seed, state.walk_time,
                               state.position,   state.direction,
                               state.wander,     state.angular_velocity,
                               state.spin_phase};
  }
  /**
   * @brief Restores @p state from a SpatialWalkSnapshot.
   * @param state State to overwrite.
   * @param snapshot Captured snapshot.
   * @return False, leaving @p state untouched, on a wrong kind or
   *         an out-of-range value.
   */
  static bool restore(Op::SpatialWalkState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<SpatialWalkSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_unit(value->position) ||
        !Detail::snapshot_unit(value->direction) ||
        fabsf(math::dot(value->position, value->direction)) > 1e-3f ||
        !Detail::snapshot_unit(value->wander) ||
        !Pattern::finite(value->angular_velocity) ||
        !Detail::snapshot_angle(value->spin_phase))
      return false;
    Op::init_walk(state, value->noise_seed);
    state.walk_time = value->walk_time;
    state.position = value->position;
    state.direction = value->direction;
    state.wander = value->wander;
    state.angular_velocity = value->angular_velocity;
    state.spin_phase = value->spin_phase;
    return true;
  }
};

/** @brief Snapshot codec of Op::TwistOrbitState. */
template <> struct RuntimeStateCodec<Op::TwistOrbitState> {
  /** @brief Captures the twist origin angles.
   * @param state State to capture.
   * @return Angle clocks in the primary and secondary slots. */
  static RuntimeSnapshot capture(const Op::TwistOrbitState &state) {
    return SourceClockSnapshot{state.phi, state.lambda, 0.0f};
  }
  /** @brief Restores the twist origin angles.
   * @param state State to overwrite.
   * @param snapshot Captured angle clocks.
   * @return False without modifying state if the snapshot is invalid. */
  static bool restore(Op::TwistOrbitState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<SourceClockSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_angle(value->primary) ||
        !Detail::snapshot_angle(value->secondary) || value->angle != 0.0f)
      return false;
    state = {value->primary, value->secondary};
    return true;
  }
};

/** @brief Snapshot codec of Op::SourceClockState. */
template <> struct RuntimeStateCodec<Op::SourceClockState> {
  /**
   * @brief Captures @p state.
   * @param state State to capture.
   * @return A SourceClockSnapshot.
   */
  static RuntimeSnapshot capture(const Op::SourceClockState &state) {
    return SourceClockSnapshot{state.primary, state.secondary, state.angle};
  }
  /**
   * @brief Restores @p state from a SourceClockSnapshot.
   * @param state State to overwrite.
   * @param snapshot Captured snapshot.
   * @return False, leaving @p state untouched, on a wrong kind or
   *         an out-of-range value.
   */
  static bool restore(Op::SourceClockState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<SourceClockSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_angle(value->primary) ||
        !Detail::snapshot_angle(value->secondary) ||
        !Detail::snapshot_angle(value->angle))
      return false;
    state = {value->primary, value->secondary, value->angle};
    return true;
  }
};

/** @brief Snapshot codec of the accumulated field drift. */
template <> struct RuntimeStateCodec<Op::FieldPhaseState> {
  /** @brief Captures field drift.
   * @param state Field clock.
   * @return Clock snapshot. */
  static RuntimeSnapshot capture(const Op::FieldPhaseState &state) {
    return SourceClockSnapshot{state.phase, 0.0f, 0.0f};
  }
  /** @brief Restores field drift.
   * @param state Field clock.
   * @param snapshot Retained clock snapshot.
   * @return Whether the snapshot is valid. */
  static bool restore(Op::FieldPhaseState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<SourceClockSnapshot>(&snapshot);
    if (!value || !Detail::snapshot_angle(value->primary) ||
        value->secondary != 0.0f || value->angle != 0.0f)
      return false;
    state.phase = value->primary;
    return true;
  }
};

/** @brief Snapshot codec of Op::NoisePhaseState. */
template <> struct RuntimeStateCodec<Op::NoisePhaseState> {
  /**
   * @brief Captures @p state.
   * @param state State to capture.
   * @return A NoiseClockSnapshot.
   */
  static RuntimeSnapshot capture(const Op::NoisePhaseState &state) {
    return NoiseClockSnapshot{state.phase, state.noise_seed};
  }
  /**
   * @brief Restores @p state from a NoiseClockSnapshot.
   * @param state State to overwrite.
   * @param snapshot Captured snapshot.
   * @return False, leaving @p state untouched, on a wrong kind or
   *         an out-of-range value.
   */
  static bool restore(Op::NoisePhaseState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<NoiseClockSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_phase(value->phase))
      return false;
    state.noise_seed = value->noise_seed;
    init_effect_noise(state.noise, state.noise_seed);
    state.phase = value->phase;
    return true;
  }
};

/** @brief Captures and restores the planar source families' clocks. */
template <> struct RuntimeStateCodec<Op::PlanarSourceState> {
  /** @brief Captures the active and inactive families' clocks.
   * @param state State to capture.
   * @return The planar source runtime snapshot. */
  static RuntimeSnapshot capture(const Op::PlanarSourceState &state) {
    using ClockCodec = RuntimeStateCodec<Op::SourceClockState>;
    using NoiseCodec = RuntimeStateCodec<Op::NoisePhaseState>;
    return PlanarSourceClockSnapshot{
        std::get<SourceClockSnapshot>(ClockCodec::capture(state.grid)),
        std::get<SourceClockSnapshot>(ClockCodec::capture(state.twin_wave)),
        std::get<NoiseClockSnapshot>(NoiseCodec::capture(state.noise))};
  }

  /** @brief Restores each family clock atomically.
   * @param state State to restore.
   * @param snapshot Runtime snapshot.
   * @return True on a valid planar source snapshot. */
  static bool restore(Op::PlanarSourceState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<PlanarSourceClockSnapshot>(&snapshot);
    if (value == nullptr)
      return false;
    auto proposed = state;
    using ClockCodec = RuntimeStateCodec<Op::SourceClockState>;
    using NoiseCodec = RuntimeStateCodec<Op::NoisePhaseState>;
    if (!ClockCodec::restore(proposed.grid, value->grid) ||
        !ClockCodec::restore(proposed.twin_wave, value->twin_wave) ||
        !NoiseCodec::restore(proposed.noise, value->noise))
      return false;
    state = proposed;
    return true;
  }
};

/** @brief Snapshot codec for normalized phase clocks. */
template <> struct RuntimeStateCodec<Op::PeriodicPhase<1.0f>> {
  /**
   * @brief Captures @p state.
   * @param state State to capture.
   * @return A PhaseClockSnapshot.
   */
  static RuntimeSnapshot capture(const Op::PeriodicPhase<1.0f> &state) {
    return PhaseClockSnapshot{state.phase};
  }
  /**
   * @brief Restores @p state from a PhaseClockSnapshot.
   * @param state State to overwrite.
   * @param snapshot Captured snapshot.
   * @return False, leaving @p state untouched, on a wrong kind or
   *         an out-of-range value.
   */
  static bool restore(Op::PeriodicPhase<1.0f> &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<PhaseClockSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_phase(value->phase))
      return false;
    state.phase = value->phase;
    return true;
  }
};

/** @brief Snapshot codec of Op::WarpPhaseState. */
template <>
struct RuntimeStateCodec<Op::WarpPhaseState>
    : RuntimeStateCodec<Op::PeriodicPhase<1.0f>> {};

/** @brief Snapshot codec of Op::RipplePhaseState. */
template <> struct RuntimeStateCodec<Op::RipplePhaseState> {
  /**
   * @brief Captures @p state.
   * @param state State to capture.
   * @return A RippleClockSnapshot.
   */
  static RuntimeSnapshot capture(const Op::RipplePhaseState &state) {
    return static_cast<const RippleClockSnapshot &>(state);
  }
  /**
   * @brief Restores @p state from a RippleClockSnapshot.
   * @param state State to overwrite.
   * @param snapshot Captured snapshot.
   * @return False, leaving @p state untouched, on a wrong kind or
   *         an out-of-range value.
   */
  static bool restore(Op::RipplePhaseState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<RippleClockSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_phase(value->phase))
      return false;
    for (const auto &wave : value->waves)
      if (!Pattern::finite(wave.age) ||
          wave.age < SphereAnimation::RIPPLE_MIN_SNAPSHOT_AGE ||
          wave.age > SphereAnimation::RIPPLE_RETIRED_AGE)
        return false;
    static_cast<RippleClockSnapshot &>(state) = *value;
    return true;
  }
};

/** @brief Snapshot codec of Op::AffineClockState. */
template <> struct RuntimeStateCodec<Op::AffineClockState> {
  /**
   * @brief Captures @p state.
   * @param state State to capture.
   * @return An AffineClockSnapshot.
   */
  static RuntimeSnapshot capture(const Op::AffineClockState &state) {
    return AffineClockSnapshot{state.phase, state.rotation};
  }
  /**
   * @brief Restores @p state from an AffineClockSnapshot.
   * @param state State to overwrite.
   * @param snapshot Captured snapshot.
   * @return False, leaving @p state untouched, on a wrong kind or
   *         an out-of-range value.
   */
  static bool restore(Op::AffineClockState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<AffineClockSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_phase(value->phase) ||
        !Detail::snapshot_angle(value->rotation))
      return false;
    state = {value->phase, value->rotation};
    return true;
  }
};

/** @brief Snapshot codec of Op::ColorClockState. */
template <> struct RuntimeStateCodec<Op::ColorClockState> {
  /**
   * @brief Captures @p state.
   * @param state State to capture.
   * @return A ColorClockSnapshot.
   */
  static RuntimeSnapshot capture(const Op::ColorClockState &state) {
    return ColorClockSnapshot{state.oscillation_phase};
  }
  /**
   * @brief Restores @p state from a ColorClockSnapshot.
   * @param state State to overwrite.
   * @param snapshot Captured snapshot.
   * @return False, leaving @p state untouched, on a wrong kind or
   *         an out-of-range value.
   */
  static bool restore(Op::ColorClockState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<ColorClockSnapshot>(&snapshot);
    if (value == nullptr || !Detail::snapshot_phase(value->oscillation_phase))
      return false;
    state.oscillation_phase = value->oscillation_phase;
    return true;
  }
};

/** @brief Snapshot codec of one modulation clock. */
template <> struct RuntimeStateCodec<Op::ModulationClockState> {
  /** @brief Captures the source clock.
   * @param state Clock state.
   * @return Captured clock. */
  static RuntimeSnapshot capture(const Op::ModulationClockState &state) {
    return ModulationClockSnapshot{state.modulation};
  }
  /** @brief Restores a validated source clock.
   * @param state State to update.
   * @param snapshot Captured clock.
   * @return Whether the clock is valid. */
  static bool restore(Op::ModulationClockState &state,
                      const RuntimeSnapshot &snapshot) {
    const auto *value = std::get_if<ModulationClockSnapshot>(&snapshot);
    if (!value ||
        !Detail::snapshot_phase(value->modulation.phase.phase_turns) ||
        (!value->modulation.initialized &&
         value->modulation.phase.phase_turns != 0.0f) ||
        value->modulation.version != ColorModulation::RECIPE_VERSION ||
        static_cast<unsigned>(value->modulation.source) >
            static_cast<unsigned>(Pattern::SourceKind::DISPLACEMENT))
      return false;
    state.modulation = value->modulation;
    return true;
  }
};

} // namespace Pullback::Interp

#endif
