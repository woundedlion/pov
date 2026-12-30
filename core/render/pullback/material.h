/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/math/scalar_kernels.h"
#include "core/render/shading.h"
#include "core/render/pullback/contract.h"
#include "core/render/pullback/fields.h"
#include "core/math/3dmath.h"

/**
 * @file material.h
 * @brief Weight, transfer and coverage policies.
 */

namespace Pullback {

/** @brief Projection-coverage modes consumed by the Sample crossing. */
enum class ProjectionCoverageMode : uint8_t {
  NONE = 0,             ///< Full coverage.
  WEIGHT = 1,           ///< Projection weight.
  WEIGHT_SQUARED = 2,   ///< Squared projection weight.
  EDGE_FADE = 3,        ///< Smoothstep fade toward a fade-eligible edge.
  EDGE_FADE_SQUARED = 4 ///< Squared edge fade.
};

/** @brief Checks whether coverage reads projection edge distance.
 * @param mode Projection coverage policy.
 * @return True for edge-fade policies. */
constexpr bool requires_edge_distance(ProjectionCoverageMode mode) {
  return mode == ProjectionCoverageMode::EDGE_FADE ||
         mode == ProjectionCoverageMode::EDGE_FADE_SQUARED;
}

/** @brief Raw-signal weighting modes consumed by the Sample crossing. */
enum class WeightMode : uint8_t {
  NONE = 0,      ///< Raw field unweighted.
  PROJECTION = 1 ///< Raw field scaled by the projection weight.
};

/// Raw-signal weighting choices shared by Sample parameter families.
inline constexpr const char *WEIGHT_MODE_IDS[] = {"none", "projection"};
static_assert(std::size(WEIGHT_MODE_IDS) ==
              static_cast<size_t>(WeightMode::PROJECTION) + 1);
/// Coverage choices in ProjectionCoverageMode order.
inline constexpr const char *COVERAGE_MODE_IDS[] = {
    "none", "weight", "weight-squared", "edge-fade", "edge-fade-squared"};
static_assert(std::size(COVERAGE_MODE_IDS) ==
              static_cast<size_t>(ProjectionCoverageMode::EDGE_FADE_SQUARED) +
                  1);
/// Activation relation of the crossing's edge-fade width.
inline constexpr TopologyGate COVERAGE_EDGE_FADE_GATE{
    "coverage-mode", live_values(ProjectionCoverageMode::EDGE_FADE,
                                 ProjectionCoverageMode::EDGE_FADE_SQUARED)};

namespace Weight {

/** @brief Weight policy that leaves the field unweighted. */
struct None : ApproximationDefaults {
  /**
   * @brief Passes the field through.
   * @tparam FrameState Frame state type; unused.
   * @param field Field value.
   * @return `field`.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float
  apply(float field, const ProjectionProvenance &, const FrameState &) {
    return field;
  }
};

/** @brief Weight policy scaling the field by the projection weight. */
struct Projection : ApproximationDefaults {
  /**
   * @brief Scales the field by the projection's value weight.
   * @tparam FrameState Frame state type; unused.
   * @param field Field value.
   * @param provenance Projection provenance of the sample.
   * @return `field * provenance.value_weight`.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float
  apply(float field, const ProjectionProvenance &provenance,
        const FrameState &) {
    return field * provenance.value_weight;
  }
};

/** @brief Applies the weight policy a mode selects.
 * @tparam FrameState Frame state type; unused by the policies.
 * @param mode Weight mode; values past PROJECTION weight by projection.
 * @param field Field value.
 * @param provenance Projection provenance of the sample.
 * @param frame Current frame.
 * @return The weighted field value. */
template <typename FrameState>
HS_HOT_INLINE inline float select(WeightMode mode, float field,
                                  const ProjectionProvenance &provenance,
                                  const FrameState &frame) {
  switch (mode) {
  case WeightMode::NONE:
    return None::apply(field, provenance, frame);
  case WeightMode::PROJECTION:
    break;
  }
  return Projection::apply(field, provenance, frame);
}

} // namespace Weight

namespace Transfer {

/** @brief Value placeholder for a chain with no value-stage parameters. */
struct NoValueParams {
  /// Empty parameter registry.
  static constexpr std::array<Field<NoValueParams>, 0> FIELDS{};
};
static_assert(field_ids_unique<NoValueParams>());
static_assert(field_defaults_in_range<NoValueParams>());

/**
 * @brief Value parameters for the iso band
 *        (Pullback::Transfer::IsoContour).
 */
struct IsoValueParams {
  constexpr bool operator==(const IsoValueParams &) const = default;

  float iso_level = 0.5f;  /**< Field value the band is centered on. */
  float iso_width = 0.05f; /**< Half-width of the band's plateau. */

  /// Parameter registry: id, member, label, range and curve per field.
  static constexpr auto FIELDS = std::array{
      Field<IsoValueParams>{"iso-level", &IsoValueParams::iso_level,
                            "Iso Level", 0.0f, 1.0f, FieldCurve::LERP},
      Field<IsoValueParams>{"iso-width", &IsoValueParams::iso_width,
                            "Iso Width", 1.0f / 1024.0f, 1.0f,
                            FieldCurve::LOG_POSITIVE},
  };
};
static_assert(field_ids_unique<IsoValueParams>());
static_assert(field_defaults_in_range<IsoValueParams>());

/** @brief Cosine-band transfer controls. */
struct SmoothBandsParams {
  constexpr bool operator==(const SmoothBandsParams &) const = default;

  float band_count = 4.0f; ///< Bands across the unit value.
  float band_phase = 0.0f; ///< Band offset in radians.
  /// Numeric controls and interpolation curves.
  static constexpr auto FIELDS = std::array{
      Field<SmoothBandsParams>{"band-count", &SmoothBandsParams::band_count,
                               "Band Count", 1.0f, 32.0f, FieldCurve::SNAP},
      Field<SmoothBandsParams>{"band-phase", &SmoothBandsParams::band_phase,
                               "Band Phase", 0.0f, math::TWO_PI_F,
                               FieldCurve::SHORTEST_PERIODIC},
  };
};
static_assert(field_ids_unique<SmoothBandsParams>());
static_assert(field_defaults_in_range<SmoothBandsParams>());

/** @brief Fragment register read by Fragment Coordinate. */
struct FragmentCoordinateParams {
  constexpr bool operator==(const FragmentCoordinateParams &) const = default;

  static constexpr uint8_t IDENTITY = 0;     ///< Normalized identity.
  static constexpr uint8_t PROGRESS = 1;     ///< Progress along a whole curve.
  static constexpr uint8_t SEGMENT = 2;      ///< Progress along one piece.
  static constexpr uint8_t DEPTH = 3;        ///< Depth into a region.
  static constexpr uint8_t EQUAL_COUNT = 0;  ///< Same band count everywhere.
  static constexpr uint8_t EQUAL_LENGTH = 1; ///< Bands of nominal length.

  uint8_t read = IDENTITY;       ///< Index into READS.
  uint8_t spacing = EQUAL_COUNT; ///< Index into SPACINGS.
  float repeats = 1; ///< Bands per curve, piece or region, or per 2pi radians.

  /// Register choices.
  static constexpr const char *READS[] = {"identity", "progress", "segment",
                                          "depth"};
  static_assert(std::size(READS) == DEPTH + 1);
  /// Band spacing choices.
  static constexpr const char *SPACINGS[] = {"equal-count", "equal-length"};
  static_assert(std::size(SPACINGS) == EQUAL_LENGTH + 1);
  /// Activation of the spacing selector.
  static constexpr TopologyGate SPAN_GATE{"read", live_values(PROGRESS, DEPTH)};
  /// Activation of the repeat count.
  static constexpr TopologyGate BAND_GATE{
      "read", live_values(PROGRESS, SEGMENT, DEPTH)};
  /// Register and spacing selectors.
  static constexpr auto TOPOLOGY =
      std::array{TopologyField<FragmentCoordinateParams>{
                     "read", &FragmentCoordinateParams::read, READS, IDENTITY},
                 TopologyField<FragmentCoordinateParams>{
                     "spacing", &FragmentCoordinateParams::spacing, SPACINGS,
                     EQUAL_COUNT, false, SPAN_GATE}};
  /// Numeric controls and interpolation curves.
  static constexpr auto FIELDS = std::array{Field<FragmentCoordinateParams>{
      "repeats", &FragmentCoordinateParams::repeats, "Repeats", 1, 32,
      FieldCurve::SNAP, FieldGate::ALWAYS, BAND_GATE}};

  /** @brief Checks the authored band count.
   * @return Refusal for fractional counts, otherwise null. */
  const char *refusal() const {
    return repeats == roundf(repeats) ? nullptr
                                      : "Repeats must be a whole number";
  }

  /** @brief Convention the selected read needs from its producer.
   * @return Weakest convention carrying the read register. */
  constexpr FragmentConvention requirement() const {
    switch (read) {
    case PROGRESS:
    case SEGMENT:
      return FragmentConvention::CURVE;
    case DEPTH:
      return FragmentConvention::REGION;
    default:
      return FragmentConvention::IDENTITY;
    }
  }
};
static_assert(field_ids_unique<FragmentCoordinateParams>());
static_assert(field_defaults_in_range<FragmentCoordinateParams>());

/** @brief Reads one fragment register as a unit field value.
 * @param fragment Registers of a convention that supplies the read.
 * @param params Register and band controls.
 * @return Palette coordinate in [0, 1]. Bands wrap to [0, 1) except at
 *         saturated depth, which returns 1. */
inline float fragment_coordinate(const Fragment &fragment,
                                 const FragmentCoordinateParams &params) {
  if (params.read == FragmentCoordinateParams::IDENTITY)
    return fragment.v3;
  if (params.read == FragmentCoordinateParams::SEGMENT &&
      params.repeats == 1.0f)
    return math::wrap_t(fragment.v2);
  const float repeats = roundf(params.repeats);
  if (params.read == FragmentCoordinateParams::SEGMENT)
    return math::wrap_t(repeats * (fragment.v2 - floorf(fragment.v2)));
  if (params.read == FragmentCoordinateParams::DEPTH && fragment.v0 >= 1.0f)
    return 1.0f;
  float bands = repeats;
  if (params.spacing == FragmentCoordinateParams::EQUAL_LENGTH &&
      fragment.v0 > 0)
    bands = fmaxf(
        1.0f, roundf(repeats * fragment.v1 / (math::TWO_PI_F * fragment.v0)));
  return math::wrap_t(bands * fragment.v0);
}

/** @brief Fragment register read.
 * @tparam State Control provider. */
template <typename State>
struct FragmentCoordinate : ApproximationDefaults, TransferRole {
  using Prepared = FragmentCoordinateParams;     ///< Sample-time controls.
  using FrameState = typename State::FrameState; ///< Bound frame.
  /// Weakest convention any read accepts.
  static constexpr FragmentConvention FRAGMENT_INPUT =
      FragmentConvention::IDENTITY;
  /// Provider contract.
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::ProviderFor<State, Binding> && requires(const FrameState &frame) {
        {
          State::params(frame)
        } -> std::convertible_to<FragmentCoordinateParams>;
      };

  /** @brief Samples the controls.
   * @param frame Bound frame.
   * @return Prepared controls. */
  static Prepared prepare(const FrameState &frame) {
    return State::params(frame);
  }

  /** @brief Shades one visible hit.
   * @param fragment Producer registers.
   * @param prepared Sample-time controls.
   * @return Palette coordinate in [0, 1]. Bands wrap to [0, 1) except at
   *         saturated depth, which returns 1. */
  static float apply(float, const Fragment &fragment, const FrameState &,
                     const Prepared &prepared) {
    return fragment_coordinate(fragment, prepared);
  }
};

/** @brief Transfer peaking at mid-value: `math::unit_bell`. */
struct Ridge : ApproximationDefaults, TransferRole {
  /**
   * @brief Applies the ridge transfer.
   * @tparam FrameState Frame state type; unused.
   * @param value Field value in [0, 1].
   * @return `math::unit_bell(value)`.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float apply(float value,
                                                    const FrameState &) {
    return math::unit_bell(value);
  }
};

/** @brief Shared iso-band kernel: a unit plateau of half-width @p width
    around @p level, falling to zero across a second half-width.
    @param value Field value.
    @param level Contour level.
    @param width Nonnegative half-width. Zero covers only `value == level`.
    @return Band weight in [0, 1]. */
__attribute__((always_inline)) inline float
iso_contour(float value, float level, float width) {
  const float distance = fabsf(value - level);
  return 1.0f - Detail::smooth_ramp_or_step(width, 2.0f * width, distance);
}

/** @brief Shared banding kernel: @p band_count cosine bands over the unit
    value, offset by @p band_phase.
    @param value Field value in [0, 1].
    @param band_count Bands across the unit value.
    @param band_phase Phase offset, radians.
    @return Band weight in [0, 1]. */
__attribute__((always_inline)) inline float
smooth_bands(float value, float band_count, float band_phase) {
  return 0.5f - 0.5f * math::fast_cosf(math::TWO_PI_F * band_count * value +
                                       band_phase);
}

/**
 * @brief IsoContour material policy.
 * @tparam State Provider with Binding and FrameState types and
 * iso_level(frame), iso_width(frame) accessors.
 */
template <typename State>
struct IsoContour : ApproximationDefaults, TransferRole {
  /**
   * @brief Whether `State` is a provider for `Binding` with every accessor
   * this policy reads.
   * @tparam Binding Chain binding to check against.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::ProviderFor<State, Binding> &&
      requires(const typename Binding::FrameState &frame) {
        { State::iso_level(frame) } -> std::same_as<float>;
        { State::iso_width(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Applies this frame's iso band.
   * @tparam FrameState Frame state of the provider's binding.
   * @param value Field value.
   * @param frame Frame state the level and width are read from.
   * @return iso_contour() of `value`.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float apply(float value,
                                                    const FrameState &frame) {
    return iso_contour(value, State::iso_level(frame), State::iso_width(frame));
  }
};

/**
 * @brief SmoothBands material policy.
 * @tparam State Provider with Binding and FrameState types and
 * band_count(frame), band_phase(frame) accessors.
 */
template <typename State>
struct SmoothBands : ApproximationDefaults, TransferRole {
  /**
   * @brief Whether `State` is a provider for `Binding` with every accessor
   * this policy reads.
   * @tparam Binding Chain binding to check against.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::ProviderFor<State, Binding> &&
      requires(const typename Binding::FrameState &frame) {
        { State::band_count(frame) } -> std::same_as<float>;
        { State::band_phase(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Applies this frame's cosine bands.
   * @tparam FrameState Frame state of the provider's binding.
   * @param value Field value.
   * @param frame Frame state the band count and phase are read from.
   * @return smooth_bands() of `value`, in [0, 1].
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float apply(float value,
                                                    const FrameState &frame) {
    return smooth_bands(value, State::band_count(frame),
                        State::band_phase(frame));
  }
};

} // namespace Transfer

/**
 * @brief Coverage vocabulary of the Sample crossing: mutually exclusive modes
 *        over the projection provenance, consumed exactly once per chain.
 */
namespace ProjectionCoverage {

/** @brief Full coverage regardless of provenance. */
struct None : ApproximationDefaults {
  /**
   * @brief Full coverage.
   * @tparam FrameState Frame state type; unused.
   * @return 1.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float
  apply(const ProjectionProvenance &, const FrameState &) {
    return 1.0f;
  }
};

/** @brief Coverage equal to the projection weight. */
struct Weight : ApproximationDefaults {
  /**
   * @brief Coverage from the projection weight.
   * @tparam FrameState Frame state type; unused.
   * @param provenance Projection provenance of the sample.
   * @return `provenance.value_weight`.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float
  apply(const ProjectionProvenance &provenance, const FrameState &) {
    return provenance.value_weight;
  }
};

/** @brief Coverage equal to the squared projection weight. */
struct WeightSquared : ApproximationDefaults {
  /**
   * @brief Coverage from the squared projection weight.
   * @tparam FrameState Frame state type; unused.
   * @param provenance Projection provenance of the sample.
   * @return `provenance.value_weight` squared.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float
  apply(const ProjectionProvenance &provenance, const FrameState &) {
    return provenance.value_weight * provenance.value_weight;
  }
};

using Detail::edge_fade;

/** @brief Squared attenuation toward a projection edge.
 * @param provenance Projection metadata.
 * @param width Fade band width in projection edge-distance units.
 * @return Square of the edge-fade coverage. */
HS_HOT_INLINE inline float
edge_fade_squared(const ProjectionProvenance &provenance, float width) {
  const float fade = edge_fade(provenance, width);
  return fade * fade;
}

/** @brief Applies the coverage policy a mode selects.
 * @tparam FrameState Frame state type; unused by the policies.
 * @param mode Coverage mode; values past EDGE_FADE_SQUARED cover by weight.
 * @param provenance Projection provenance of the sample.
 * @param edge_width Edge-fade width; read only under edge-fade coverage.
 * @param frame Current frame.
 * @return Coverage in [0, 1]. */
template <typename FrameState>
HS_HOT_INLINE inline float select(ProjectionCoverageMode mode,
                                  const ProjectionProvenance &provenance,
                                  float edge_width, const FrameState &frame) {
  switch (mode) {
  case ProjectionCoverageMode::NONE:
    return None::apply(provenance, frame);
  case ProjectionCoverageMode::WEIGHT_SQUARED:
    return WeightSquared::apply(provenance, frame);
  case ProjectionCoverageMode::EDGE_FADE:
    return edge_fade(provenance, edge_width);
  case ProjectionCoverageMode::EDGE_FADE_SQUARED:
    return edge_fade_squared(provenance, edge_width);
  case ProjectionCoverageMode::WEIGHT:
    break;
  }
  return Weight::apply(provenance, frame);
}

/**
 * @brief EdgeFade material policy.
 * @tparam State Provider with Binding and FrameState types and
 * edge_width(frame) accessors.
 */
template <typename State> struct EdgeFade : ApproximationDefaults {
  /**
   * @brief Whether `State` is a provider for `Binding` with every accessor
   * this policy reads.
   * @tparam Binding Chain binding to check against.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::ProviderFor<State, Binding> &&
      requires(const typename Binding::FrameState &frame) {
        { State::edge_width(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Coverage fading toward the projection's fade-eligible edge.
   * @tparam FrameState Frame state of the provider's binding.
   * @param provenance Projection provenance of the sample.
   * @param frame Frame state the edge width is read from.
   * @return `edge_fade(provenance, edge_width)`.
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float
  apply(const ProjectionProvenance &provenance, const FrameState &frame) {
    return edge_fade(provenance, State::edge_width(frame));
  }
};

/** @brief Squared attenuation toward a projection edge.
 * @tparam State Provider of the edge width. */
template <typename State> struct EdgeFadeSquared : EdgeFade<State> {
  /** @brief Squares the existing edge-fade attenuation.
   * @tparam FrameState Provider frame state.
   * @param provenance Projection metadata.
   * @param frame Current frame.
   * @return The square of the edge-fade coverage. */
  template <typename FrameState>
  static float apply(const ProjectionProvenance &provenance,
                     const FrameState &frame) {
    return edge_fade_squared(provenance, State::edge_width(frame));
  }
};

/** @brief Parameters for projection edge-fade coverage. */
struct EdgeValueParams {
  constexpr bool operator==(const EdgeValueParams &) const = default;

  /** Fade band width in the projection's edge-distance units; 0 makes the edge
      a hard cut. */
  float edge_width = 0.1f;

  /// Parameter registry: id, member, label, range and curve per field.
  static constexpr auto FIELDS = std::array{
      edge_width_field(&EdgeValueParams::edge_width),
  };
};
static_assert(field_ids_unique<EdgeValueParams>());
static_assert(field_defaults_in_range<EdgeValueParams>());

} // namespace ProjectionCoverage

namespace ValueCoverage {

/** @brief Parameters for a value-dependent coverage cut. */
struct CutoutValueParams {
  constexpr bool operator==(const CutoutValueParams &) const = default;

  float cutout_threshold = 0.5f; /**< Value the cut steps through. */
  float cutout_softness = 0.05f; /**< Half-width of the step's ramp. */

  /// Parameter registry: id, member, label, range and curve per field.
  static constexpr auto FIELDS = std::array{
      Field<CutoutValueParams>{
          "cutout-threshold", &CutoutValueParams::cutout_threshold,
          "Cutout Threshold", 0.0f, 1.0f, FieldCurve::LERP},
      Field<CutoutValueParams>{
          "cutout-softness", &CutoutValueParams::cutout_softness,
          "Cutout Softness", 1.0f / 1024.0f, 0.5f, FieldCurve::LOG_POSITIVE},
  };
};
static_assert(field_ids_unique<CutoutValueParams>());
static_assert(field_defaults_in_range<CutoutValueParams>());

/** @brief Shared cutout kernel: a smooth step through @p threshold with a
    half-width of @p width.
    @param value Field value.
    @param threshold Cutout threshold.
    @param width Step half-width; 0 gives a hard cut.
    @return Coverage in [0, 1]. */
__attribute__((always_inline)) inline float
value_cutout(float value, float threshold, float width) {
  return Detail::smooth_ramp_or_step(threshold - width, threshold + width,
                                     value);
}

/**
 * @brief Value-dependent coverage cut for Stage::ApplyCoverage.
 * @details Reads the current FIELD value and nothing else, so a chain may
 * legally place it before, between, or after transfers.
 * @tparam State Provider with Binding and FrameState types and
 * cutout_threshold(frame), cutout_softness(frame) accessors.
 */
template <typename State>
struct ValueCutout : ApproximationDefaults, CoverageRole {
  /**
   * @brief Whether `State` is a provider for `Binding` with every accessor
   * this policy reads.
   * @tparam Binding Chain binding to check against.
   */
  template <typename Binding>
  static constexpr bool PROVIDER_VALID =
      Detail::ProviderFor<State, Binding> &&
      requires(const typename Binding::FrameState &frame) {
        { State::cutout_threshold(frame) } -> std::same_as<float>;
        { State::cutout_softness(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Coverage factor of this frame's cutout.
   * @tparam FrameState Frame state of the provider's binding.
   * @param value Field value.
   * @param frame Frame state the threshold and softness are read from.
   * @return value_cutout() of `value`, in [0, 1].
   */
  template <typename FrameState>
  __attribute__((always_inline)) static float apply(float value,
                                                    const FrameState &frame) {
    return value_cutout(value, State::cutout_threshold(frame),
                        State::cutout_softness(frame));
  }
};

} // namespace ValueCoverage

} // namespace Pullback
