/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Palette controls and mapping weights. */

#include "core/math/scalar_kernels.h"
#include "core/math/3dmath.h"
#include "core/color/palette_selection.h"
#include "core/render/pullback/contract.h"
#include "core/render/pullback/fields.h"
#include "core/color/hue_rotation_lut.h"

namespace Pullback::Color {

/** @brief Which cycling generated palette a colour stage reads; indexes
    `FrameContext::palettes`. */
enum class PaletteMode : uint8_t {
  TRIADIC = 0,       ///< Triadic-harmony palette.
  COMPLEMENTARY = 1, ///< Complementary-harmony palette.
  ANALOGOUS = 2,     ///< Analogous-harmony palette.
  JOURNEY = 3        ///< Evolving three-key gradients.
};
/// Palette harmony mode wire values, by `PaletteMode` value.
inline constexpr const char *PALETTE_MODE_IDS[] = {"triadic", "complementary",
                                                   "analogous", "journey"};
static_assert(std::size(PALETTE_MODE_IDS) ==
              static_cast<size_t>(PaletteMode::JOURNEY) + 1);
/// Fixed hue relationships preceding Journey.
inline constexpr PaletteHarmony PALETTE_MODE_HARMONIES[] = {
    PaletteHarmony::TRIADIC, PaletteHarmony::COMPLEMENTARY,
    PaletteHarmony::ANALOGOUS};
static_assert(std::size(PALETTE_MODE_HARMONIES) ==
              static_cast<size_t>(PaletteMode::JOURNEY));

/** @brief Motion of the offset into the palette. */
enum class PalettePhaseMotion : uint8_t {
  SINE = 0,   ///< Sinusoidal oscillation.
  TRIANGLE,   ///< Linear oscillation between the two depth limits.
  CONTINUOUS, ///< One palette turn per clock turn.
};

/// Wire ids of the palette phase motion modes.
inline constexpr const char *PHASE_MOTION_IDS[] = {"sine", "triangle",
                                                   "continuous"};
static_assert(std::size(PHASE_MOTION_IDS) ==
              static_cast<size_t>(PalettePhaseMotion::CONTINUOUS) + 1);

/** @brief How a transparent mapping gap interacts with the palette curve. */
enum class PaletteGapMode : uint8_t {
  FIT = 0,  ///< Fit the full palette into each lit run.
  MASK = 1, ///< Keep the palette uncompressed and mask alpha over the gap.
};
/// Wire ids of palette gap modes, by `PaletteGapMode` value.
inline constexpr const char *GAP_MODE_IDS[] = {"fit", "mask"};
static_assert(std::size(GAP_MODE_IDS) ==
              static_cast<size_t>(PaletteGapMode::MASK) + 1);

/** @brief Alpha fade envelope inside each lit run when mapping gap > 0. */
enum class PaletteGapProfile : uint8_t {
  SYMMETRIC = 0, ///< Equal 15% quintic fade on both ends.
  COMET = 1,     ///< Crisp 5% leading head and long 55% trailing fade.
  PULSE = 2,     ///< Full 50%/50% smooth bell fade with no flat plateau.
};
/// Wire ids of palette gap edge profiles, by `PaletteGapProfile` value.
inline constexpr const char *GAP_PROFILE_IDS[] = {"symmetric", "comet",
                                                  "pulse"};
static_assert(std::size(GAP_PROFILE_IDS) ==
              static_cast<size_t>(PaletteGapProfile::PULSE) + 1);

/** @brief Applies the palette clock to a mapping offset.
 * @param phase Base mapping phase.
 * @param depth Oscillation amplitude.
 * @param clock Current clock phase in turns.
 * @param motion Motion selector.
 * @return Palette offset in turns. */
HS_HOT_INLINE inline float oscillated_mapping_offset(float phase, float depth,
                                                     float clock,
                                                     uint8_t motion = 0) {
  switch (static_cast<PalettePhaseMotion>(motion)) {
  case PalettePhaseMotion::CONTINUOUS:
    return phase + clock;
  case PalettePhaseMotion::TRIANGLE:
    return phase +
           depth * (2.0f * math::unit_bell(math::wrap_t(clock + 0.25f)) - 1.0f);
  default:
    return phase + depth * math::fast_sinf(math::TWO_PI_F * clock);
  }
}

/** @brief Curve from the wrapped palette phase to the palette coordinate. */
enum class PaletteMapping : uint8_t {
  CUP = 0,    ///< `math::unit_cup` of the phase.
  BELL = 1,   ///< `math::unit_bell` of the phase.
  LINEAR = 2, ///< The phase itself.
  REVERSE = 3 ///< One minus the phase.
};

/** @brief Shape of the value-driven brightness gain. */
enum class BrightnessEnvelope : uint8_t {
  NONE = 0,      ///< Constant gain of 1.
  CUP = 1,       ///< `math::unit_cup` of the value.
  BELL = 2,      ///< `math::unit_bell` of the value.
  ASCENDING = 3, ///< Rises linearly with the value.
  DESCENDING = 4 ///< Falls linearly with the value.
};
/// Brightness envelope wire values, by `BrightnessEnvelope` value.
inline constexpr const char *BRIGHTNESS_ENVELOPE_IDS[] = {
    "none", "cup", "bell", "ascending", "descending"};
static_assert(std::size(BRIGHTNESS_ENVELOPE_IDS) ==
              static_cast<size_t>(BrightnessEnvelope::DESCENDING) + 1);

/// Gate of the brightness controls: live for every envelope but NONE.
inline constexpr TopologyGate BRIGHTNESS_ENVELOPE_GATE{
    "brightness-envelope",
    live_values(BrightnessEnvelope::CUP, BrightnessEnvelope::BELL,
                BrightnessEnvelope::ASCENDING, BrightnessEnvelope::DESCENDING)};

/** @brief Continuous palette and hue controls. */
struct ColorControls {
  /// Absolute limit of the phase speed control.
  static constexpr float MAX_PHASE_OSCILLATION_SPEED = 0.01f;
  /// Upper limit of the cycling generated palette speed multiplier.
  static constexpr float MAX_PALETTE_CYCLE_SPEED = 16.0f;
  /// Upper limit of the transparent gap length in palette-run units.
  static constexpr float MAX_MAPPING_GAP = 8.0f;
  /// Lower limit of the palette repeat frequency.
  static constexpr float MIN_MAPPING_FREQUENCY = 0.125f;

  float palette_chroma =
      PALETTE_DEFAULT_CHROMA; /**< Chroma the generated palettes are baked
                                      at. */
  /** Cycling generated palette speed multiplier. */
  float palette_cycle_speed = 1.0f;
  /** Palette repeats across the value range. */
  float mapping_frequency = 1.0f;
  float mapping_phase = 0.0f; /**< Offset into the palette. */
  float mapping_gap = 0.0f;   /**< Transparent gap length in palette runs. */
  float phase_oscillation_depth = 0.0f; /**< Amplitude of the mapping-phase
                                             oscillation; unused by continuous
                                             motion. */
  /** Signed palette-clock speed in turns per frame. Continuous motion boosts
   * the magnitude above half range. */
  float phase_oscillation_speed = 0.0f;
  float brightness_bottom = 0.0f; /**< Gain at the envelope's low point. */
  float brightness_top = 1.0f;    /**< Gain at the envelope's high point. */
  float opacity_low =
      1.0f; /**< Alpha gain at field value 0 (after any transfer). */
  float opacity_high =
      1.0f; /**< Alpha gain at field value 1 (after any transfer). */

  /// Parameter registry: id, member, label, range and curve per field.
  static constexpr auto FIELDS = std::array{
      Field<ColorControls>{"palette-chroma", &ColorControls::palette_chroma,
                           nullptr, 0.0f, 1.0f, FieldCurve::LERP},
      Field<ColorControls>{"palette-cycle-speed",
                           &ColorControls::palette_cycle_speed, nullptr, 0.0f,
                           MAX_PALETTE_CYCLE_SPEED, FieldCurve::LERP},
      Field<ColorControls>{
          "mapping-frequency", &ColorControls::mapping_frequency, nullptr,
          MIN_MAPPING_FREQUENCY, 32.0f, FieldCurve::LOG_POSITIVE},
      Field<ColorControls>{"mapping-phase", &ColorControls::mapping_phase,
                           nullptr, -1.0f, 1.0f, FieldCurve::LERP},
      Field<ColorControls>{"mapping-gap", &ColorControls::mapping_gap, nullptr,
                           0.0f, MAX_MAPPING_GAP, FieldCurve::LERP},
      Field<ColorControls>{"phase-oscillation-depth",
                           &ColorControls::phase_oscillation_depth, nullptr,
                           0.0f, 1.0f, FieldCurve::LERP},
      Field<ColorControls>{"phase-oscillation-speed",
                           &ColorControls::phase_oscillation_speed, nullptr,
                           -MAX_PHASE_OSCILLATION_SPEED,
                           MAX_PHASE_OSCILLATION_SPEED, FieldCurve::LERP},
      Field<ColorControls>{
          "brightness-bottom", &ColorControls::brightness_bottom, nullptr, 0.0f,
          1.0f, FieldCurve::LERP, FieldGate::ALWAYS, BRIGHTNESS_ENVELOPE_GATE},
      Field<ColorControls>{"brightness-top", &ColorControls::brightness_top,
                           nullptr, 0.0f, 1.0f, FieldCurve::LERP,
                           FieldGate::ALWAYS, BRIGHTNESS_ENVELOPE_GATE},
      Field<ColorControls>{"value-opacity-low", &ColorControls::opacity_low,
                           nullptr, 0.0f, 1.0f, FieldCurve::LERP},
      Field<ColorControls>{"value-opacity-high", &ColorControls::opacity_high,
                           nullptr, 0.0f, 1.0f, FieldCurve::LERP},
  };

  /** @brief Copies the controls both palette endpoints read from the sampled
   *         column frame.
   *  @param column Controls supplying mapping, oscillation, brightness and
   *  opacity. */
  constexpr void assign_column_controls(const ColorControls &column) {
    palette_cycle_speed = column.palette_cycle_speed;
    mapping_frequency = column.mapping_frequency;
    mapping_phase = column.mapping_phase;
    mapping_gap = column.mapping_gap;
    phase_oscillation_depth = column.phase_oscillation_depth;
    phase_oscillation_speed = column.phase_oscillation_speed;
    brightness_bottom = column.brightness_bottom;
    brightness_top = column.brightness_top;
    opacity_low = column.opacity_low;
    opacity_high = column.opacity_high;
  }
  constexpr bool operator==(const ColorControls &) const = default;
};
static_assert(field_ids_unique<ColorControls>());
static_assert(field_defaults_in_range<ColorControls>());

/** @brief Composed-effect controls with a snapped palette mapping curve. */
struct ColorParams : ColorControls {
  PaletteMapping palette_mapping = PaletteMapping::LINEAR; ///< Mapping curve.
  /// How mapping-gap interacts with the palette curve (`PaletteGapMode`).
  uint8_t mapping_gap_mode = static_cast<uint8_t>(PaletteGapMode::FIT);
  /// Alpha fade profile inside each lit run (`PaletteGapProfile`).
  uint8_t mapping_gap_profile =
      static_cast<uint8_t>(PaletteGapProfile::SYMMETRIC);
  /// The ColorControls fields; `palette_mapping`, `mapping_gap_mode` and
  /// `mapping_gap_profile` have no field entry.
  static constexpr auto FIELDS = concat_fields<ColorParams>(
      ColorControls::FIELDS, std::array<Field<ColorParams>, 0>{});
  /** @brief Copies the controls both palette endpoints read from the sampled
   *         column frame.
   *  @param column Controls supplying the column-sampled fields. */
  constexpr void assign_column_controls(const ColorParams &column) {
    ColorControls::assign_column_controls(column);
    palette_mapping = column.palette_mapping;
    mapping_gap_mode = column.mapping_gap_mode;
    mapping_gap_profile = column.mapping_gap_profile;
  }
  constexpr bool operator==(const ColorParams &) const = default;
};
static_assert(field_ids_unique<ColorParams>());
static_assert(field_defaults_in_range<ColorParams>());

/** @brief Builds the numeric palette-selection schema.
 * @tparam Owner Family inheriting AuthoredPaletteSelection.
 * @tparam Named Whether fields supply display labels.
 * @param generated Gate of generated palette controls.
 * @param mutating Gate of cosine mutation strength.
 * @param gradient Gate of RGB gradient stops.
 * @return Ordered palette selection fields. */
template <typename Owner, bool Named>
constexpr auto palette_selection_fields(TopologyGate generated = {},
                                        TopologyGate mutating = {},
                                        TopologyGate gradient = {}) {
  constexpr TopologyGate JOURNEY_GATE =
      Named ? TopologyGate{}
            : TopologyGate{"palette-mode", live_values(PaletteMode::JOURNEY)};
  return std::array{
      Field<Owner>{"palette-hue", &Owner::palette_hue,
                   Named ? "Palette Hue" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, generated},
      Field<Owner>{"palette-spread", &Owner::palette_spread,
                   Named ? "Palette Spread" : nullptr, 0.0f, 0.25f,
                   FieldCurve::LERP, FieldGate::ALWAYS, generated},
      Field<Owner>{"palette-lightness", &Owner::palette_lightness,
                   Named ? "Palette Lightness" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, generated},
      Field<Owner>{"palette-lightness-range", &Owner::palette_lightness_range,
                   Named ? "Palette Lightness Range" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, generated},
      Field<Owner>{"palette-mutation", &Owner::palette_mutation,
                   Named ? "Palette Mutation" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, mutating},
      Field<Owner>{"gradient-start-r", &Owner::gradient_start_r,
                   Named ? "Gradient Start R" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-start-g", &Owner::gradient_start_g,
                   Named ? "Gradient Start G" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-start-b", &Owner::gradient_start_b,
                   Named ? "Gradient Start B" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-middle-r", &Owner::gradient_middle_r,
                   Named ? "Gradient Middle R" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-middle-g", &Owner::gradient_middle_g,
                   Named ? "Gradient Middle G" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-middle-b", &Owner::gradient_middle_b,
                   Named ? "Gradient Middle B" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-end-r", &Owner::gradient_end_r,
                   Named ? "Gradient End R" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-end-g", &Owner::gradient_end_g,
                   Named ? "Gradient End G" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"gradient-end-b", &Owner::gradient_end_b,
                   Named ? "Gradient End B" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, gradient},
      Field<Owner>{"palette-diversity", &Owner::palette_diversity,
                   Named ? "Palette Diversity" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, JOURNEY_GATE},
      Field<Owner>{"palette-contrast", &Owner::palette_contrast,
                   Named ? "Palette Contrast" : nullptr, 0.0f, 1.0f,
                   FieldCurve::LERP, FieldGate::ALWAYS, JOURNEY_GATE},
  };
}

/// Number of numeric palette-selection fields.
inline constexpr size_t PALETTE_SELECTION_FIELD_COUNT =
    palette_selection_fields<AuthoredPaletteSelection, false>().size();

/** @brief Advances the palette clock by one simulation frame.
 * @param phase Clock in turns.
 * @param speed Signed phase speed control.
 * @param motion Motion selector.
 * @return Wrapped clock in turns. */
inline float advance_palette_phase(float phase, float speed, uint8_t motion) {
  if (motion == static_cast<uint8_t>(PalettePhaseMotion::CONTINUOUS)) {
    constexpr float BASE_MAX = ColorControls::MAX_PHASE_OSCILLATION_SPEED;
    constexpr float CONTINUOUS_MAX = 0.25f;
    const float upper_half = fmaxf(0.0f, 2.0f * fabsf(speed) / BASE_MAX - 1.0f);
    const float boost =
        (CONTINUOUS_MAX - BASE_MAX) * upper_half * upper_half * upper_half;
    speed += copysignf(boost, speed);
  }
  return math::wrap_t(phase + speed);
}

/** @brief Full authored palette controls for composed pipelines. */
struct AuthoredColorParams : ColorParams, AuthoredPaletteSelection {
  uint8_t palette_mode = 0; ///< Cycling palette mode.
  BrightnessEnvelope brightness_envelope =
      BrightnessEnvelope::NONE; ///< Value envelope.
  uint8_t phase_motion = 0;     ///< Palette clock mode.
  /// Numeric palette selection and mapping controls.
  static const std::array<Field<AuthoredColorParams>,
                          ColorParams::FIELDS.size() +
                              PALETTE_SELECTION_FIELD_COUNT>
      FIELDS;
  /** @brief Copies the controls both palette endpoints read from the sampled
   *         column frame.
   *  @param column Controls supplying the column-sampled fields. */
  constexpr void assign_column_controls(const AuthoredColorParams &column) {
    ColorParams::assign_column_controls(column);
    brightness_envelope = column.brightness_envelope;
    phase_motion = column.phase_motion;
  }
  constexpr bool operator==(const AuthoredColorParams &) const = default;
};
// ARM GCC needs the complete class for secondary-base member offsets.
inline constexpr std::array<Field<AuthoredColorParams>,
                            ColorParams::FIELDS.size() +
                                PALETTE_SELECTION_FIELD_COUNT>
    AuthoredColorParams::FIELDS = concat_fields<AuthoredColorParams>(
        ColorParams::FIELDS,
        palette_selection_fields<AuthoredColorParams, true>());
static_assert(field_ids_unique<AuthoredColorParams>());
static_assert(field_defaults_in_range<AuthoredColorParams>());

/** @brief Whether two color families define the same palette endpoints.
 * @details Controls copied by `assign_column_controls` are excluded; every
 * other control is compared.
 * @tparam Controls Color family type.
 * @param a First family.
 * @param b Second family.
 * @return True when the families differ only in column-sampled controls. */
template <typename Controls>
HS_FLASH_INLINE constexpr bool same_palette_controls(const Controls &a,
                                                     const Controls &b) {
  Controls shared = a;
  shared.assign_column_controls(b);
  return shared == b;
}

/** @brief Blend weights over a compact enum.
 * @tparam N Number of enum values. */
template <size_t N> struct EnumWeights {
  static_assert(N > 0 && N < 256);
  static constexpr uint8_t MIXED = 0xff; ///< No exact value.
  std::array<float, N> values{};         ///< Weight per enum value.
  uint8_t exact = MIXED;                 ///< Selected index, when exact.

  HS_HOT_INLINE constexpr EnumWeights() = default;

  /**
   * @brief Weights selecting exactly one value.
   * @tparam Value Enum or index type.
   * @param value Value to select.
   * @return Unit weight on the selected index.
   */
  template <typename Value> static constexpr EnumWeights single(Value value) {
    EnumWeights result;
    result.values[static_cast<size_t>(value)] = 1.0f;
    result.exact = static_cast<uint8_t>(value);
    return result;
  }

  /**
   * @brief Interpolates two weight sets.
   * @param a Weights at progress 0.
   * @param b Weights at progress 1.
   * @param progress Blend amount.
   * @return Component-wise blend with exact endpoint fast paths.
   */
  static HS_FLASH_INLINE constexpr EnumWeights
  lerp_components(const EnumWeights &a, const EnumWeights &b, float progress) {
    return interpolate(a, b, progress);
  }

  /**
   * @brief Interpolates two weight sets with the shared palette placement.
   * @param a Weights at progress 0.
   * @param b Weights at progress 1.
   * @param progress Blend amount.
   * @return Interpolated weights.
   */
  static HS_ITCM_MEMBER constexpr EnumWeights
  lerp(const EnumWeights &a, const EnumWeights &b, float progress) {
    return interpolate(a, b, progress);
  }

private:
  static HS_HOT_INLINE constexpr EnumWeights
  interpolate(const EnumWeights &a, const EnumWeights &b, float progress) {
    if (a.exact == b.exact && a.exact < a.values.size())
      return a;
    if (progress <= 0.0f)
      return a;
    if (progress >= 1.0f)
      return b;
    EnumWeights result;
    for (size_t index = 0; index < result.values.size(); ++index)
      result.values[index] =
          a.values[index] + (b.values[index] - a.values[index]) * progress;
    return result;
  }
};

/** @brief Blend weights over the palette-mapping curves. */
using PaletteMappingWeights = EnumWeights<4>;

using ::HueRotationLutView;
using ::UNIT_OPEN_MAX;
using ::prepare_hue_rotation_lut;
using ::sample_hue_rotation_lut;

/// Symmetric fade fraction at each end of a gapped palette run. All profiles
/// ramp their fades linearly for gaps below this fraction.
inline constexpr float MAPPING_GAP_EDGE_FADE = 0.15f;

/** @brief Mapped palette coordinate and gap alpha multiplier for one sample. */
struct PaletteMappingSample {
  float coordinate; ///< Palette coordinate in [0, 1].
  float alpha;      ///< Gap alpha factor in [0, 1]; 1 when gap is 0.
};

/**
 * @brief Evaluates one palette mapping curve at a unit cycle phase.
 * @param phase Cycle phase in [0, 1].
 * @param mapping Curve applied to the phase.
 * @return Palette coordinate in [0, 1].
 */
__attribute__((always_inline)) inline float
palette_mapping_curve(float phase, PaletteMapping mapping) {
  switch (mapping) {
  case PaletteMapping::CUP:
    return math::unit_cup(phase);
  case PaletteMapping::BELL:
    return math::unit_bell(phase);
  case PaletteMapping::LINEAR:
    return phase;
  case PaletteMapping::REVERSE:
    return 1.0f - phase;
  }
  return phase;
}

/**
 * @brief Evaluates blended palette mapping curves at a unit cycle phase.
 * @param phase Cycle phase in [0, 1].
 * @param weights Per-curve blend weights.
 * @return Weighted sum of the curves in [0, 1].
 */
__attribute__((always_inline)) inline float
palette_mapping_curve(float phase, const PaletteMappingWeights &weights) {
  if (weights.exact < weights.values.size())
    return palette_mapping_curve(phase,
                                 static_cast<PaletteMapping>(weights.exact));
  const float cup = math::unit_cup(phase);
  const float bell = 1.0f - cup;
  return weights.values[static_cast<size_t>(PaletteMapping::CUP)] * cup +
         weights.values[static_cast<size_t>(PaletteMapping::BELL)] * bell +
         weights.values[static_cast<size_t>(PaletteMapping::LINEAR)] * phase +
         weights.values[static_cast<size_t>(PaletteMapping::REVERSE)] *
             (1.0f - phase);
}

/**
 * @brief Maps a field value to a palette coordinate through one curve.
 * @param value Field value in [0, 1].
 * @param mapping Curve applied to the wrapped phase.
 * @param frequency Palette repeats across the value range.
 * @param offset Phase offset, in palette cycles.
 * @return Palette coordinate in [0, 1]; `value` unchanged for the identity
 * LINEAR mapping.
 */
__attribute__((always_inline)) inline float
palette_mapping_coordinate(float value, PaletteMapping mapping, float frequency,
                           float offset) {
  if (mapping == PaletteMapping::LINEAR && frequency == 1.0f && offset == 0.0f)
    return value;
  const float phase =
      math::wrap_t(fminf(value, UNIT_OPEN_MAX) * frequency + offset);
  return palette_mapping_curve(phase, mapping);
}

/**
 * @brief Maps a field value to a palette coordinate through blended curves.
 * @param value Field value in [0, 1].
 * @param weights Per-curve blend weights.
 * @param frequency Palette repeats across the value range.
 * @param offset Phase offset, in palette cycles.
 * @return Weighted sum of the curves at the wrapped phase.
 */
__attribute__((always_inline)) inline float
palette_mapping_coordinate(float value, const PaletteMappingWeights &weights,
                           float frequency, float offset) {
  if (weights.exact < weights.values.size())
    return palette_mapping_coordinate(
        value, static_cast<PaletteMapping>(weights.exact), frequency, offset);
  const float phase =
      math::wrap_t(fminf(value, UNIT_OPEN_MAX) * frequency + offset);
  return palette_mapping_curve(phase, weights);
}

/**
 * @brief Evaluates the smooth alpha fade inside a gapped palette run.
 * @param u Normalized position within the lit run, in [0, 1].
 * @param gap Positive gap length in palette runs.
 * @param profile Fade envelope shape (`SYMMETRIC`, `COMET`, or `PULSE`).
 * @return Alpha multiplier in [0, 1], fading smoothly to 0 at both ends.
 */
__attribute__((always_inline)) inline float palette_gap_edge_alpha(
    float u, float gap,
    PaletteGapProfile profile = PaletteGapProfile::SYMMETRIC) {
  const float ramp =
      fminf(gap, MAPPING_GAP_EDGE_FADE) * (1.0f / MAPPING_GAP_EDGE_FADE);
  float fade_in = MAPPING_GAP_EDGE_FADE * ramp;
  float fade_out = fade_in;
  if (profile == PaletteGapProfile::COMET) {
    fade_in = 0.05f * ramp;
    fade_out = 0.55f * ramp;
  } else if (profile == PaletteGapProfile::PULSE) {
    fade_in = 0.5f * ramp;
    fade_out = 0.5f * ramp;
  }
  if (u < fade_in)
    return math::quintic_kernel(u / fade_in);
  const float tail = 1.0f - u;
  if (tail < fade_out)
    return math::quintic_kernel(tail / fade_out);
  return 1.0f;
}

/** @brief Position in a palette cycle with a transparent gap. */
struct PaletteGapPosition {
  float phase; ///< Fraction of the complete cycle.
  float pos;   ///< Position in lit-run lengths.

  /// @return True from the end of the lit run until the cycle wraps.
  bool in_gap() const { return pos >= 1.0f; }
};

/** @brief Wraps a field value over one lit run and its gap.
 * @param value Field value in [0, 1].
 * @param frequency Cycles across the unit value range.
 * @param offset Phase offset in cycles.
 * @param gap Gap length in lit runs.
 * @return Cycle phase and stretched position. */
__attribute__((always_inline)) inline PaletteGapPosition
palette_gap_position(float value, float frequency, float offset, float gap) {
  const float phase =
      math::wrap_t(fminf(value, UNIT_OPEN_MAX) * frequency + offset);
  return {phase, phase * (1.0f + gap)};
}

/**
 * @brief Maps a field value into a palette coordinate and transparent-gap
 * alpha.
 * @tparam Mapping `PaletteMapping` or `PaletteMappingWeights`.
 * @param value Field value in [0, 1].
 * @param mapping Curve or blended weights applied to each active run.
 * @param frequency Palette-plus-gap cycles across the unit value range.
 * @param offset Phase offset, in cycles.
 * @param gap Transparent gap length relative to one lit run, in [0, 8].
 * @param mode Whether the palette fits the lit run or stays uncompressed.
 * @param profile Edge fade profile inside each lit run.
 * @return Palette coordinate and gap alpha multiplier.
 */
template <typename Mapping>
__attribute__((always_inline)) inline PaletteMappingSample
palette_mapping_sample(
    float value, const Mapping &mapping, float frequency, float offset,
    float gap, PaletteGapMode mode = PaletteGapMode::FIT,
    PaletteGapProfile profile = PaletteGapProfile::SYMMETRIC) {
  if (gap <= 0.0f)
    return {palette_mapping_coordinate(value, mapping, frequency, offset),
            1.0f};
  const auto cycle = palette_gap_position(value, frequency, offset, gap);
  if (cycle.in_gap())
    return {0.0f, 0.0f};
  const float coord_phase =
      mode == PaletteGapMode::MASK ? cycle.phase : cycle.pos;
  return {palette_mapping_curve(coord_phase, mapping),
          palette_gap_edge_alpha(cycle.pos, gap, profile)};
}

/**
 * @brief Computes only the transparent-gap alpha multiplier of a field value.
 * @param value Field value in [0, 1].
 * @param frequency Palette-plus-gap cycles across the unit value range.
 * @param offset Phase offset, in cycles.
 * @param gap Transparent gap length relative to one lit run, in [0, 8].
 * @param profile Edge fade profile inside each lit run.
 * @return Gap alpha multiplier in [0, 1]; 1 when `gap <= 0`.
 */
__attribute__((always_inline)) inline float palette_mapping_gap_alpha(
    float value, float frequency, float offset, float gap,
    PaletteGapProfile profile = PaletteGapProfile::SYMMETRIC) {
  if (gap <= 0.0f)
    return 1.0f;
  const auto cycle = palette_gap_position(value, frequency, offset, gap);
  if (cycle.in_gap())
    return 0.0f;
  return palette_gap_edge_alpha(cycle.pos, gap, profile);
}

/**
 * @brief Brightness gain of a field value under an envelope.
 * @param value Field value in [0, 1].
 * @param envelope Envelope shape.
 * @param bottom Gain where the shape is 0.
 * @param top Gain where the shape is 1.
 * @return 1 for BrightnessEnvelope::NONE, else lerp(bottom, top, shape).
 */
__attribute__((always_inline)) inline float
brightness_envelope_gain(float value, BrightnessEnvelope envelope, float bottom,
                         float top) {
  float shape = 1.0f;
  switch (envelope) {
  case BrightnessEnvelope::NONE:
    return 1.0f;
  case BrightnessEnvelope::CUP:
    shape = math::unit_cup(value);
    break;
  case BrightnessEnvelope::BELL:
    shape = math::unit_bell(value);
    break;
  case BrightnessEnvelope::ASCENDING:
    shape = value;
    break;
  case BrightnessEnvelope::DESCENDING:
    shape = 1.0f - value;
    break;
  }
  return hs::lerp(bottom, top, shape);
}

} // namespace Pullback::Color
