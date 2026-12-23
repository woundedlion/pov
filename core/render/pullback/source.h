/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cmath>

#include "core/pattern/noise.h"
#include "core/pattern/sphere_cells.h"
#include "core/pattern/sphere_knotwork.h"
#include "core/pattern/sphere_truchet.h"
#include "core/pattern/sources.h"

#include "core/math/projection_patterns.h"
#include "core/render/pullback/color_state.h"
#include "core/render/pullback/contract.h"
#include "core/render/pullback/fields.h"
#include "core/render/pullback/translation_lattice.h"
#include "core/math/3dmath.h"

/**
 * @file source.h
 * @brief Scalar source-field policies.
 */

namespace Pullback {

namespace Source {

/// Translations from the live plane to each source endpoint's repeat lattice.
struct EndpointOffsets {
  /// Offset into the outgoing source lattice.
  math::Complex from{};
  /// Offset into the incoming source lattice.
  math::Complex to{};
};

/** @brief Borrows canonical controls for a shared source kernel.
 * @tparam Base Canonical source controls.
 * @tparam Params Provider controls.
 * @param params Provider parameter family.
 * @return Canonical base when available, otherwise the provider controls. */
template <typename Base, typename Params>
HS_HOT_INLINE const auto &source_kernel_params(const Params &params) {
  if constexpr (std::derived_from<Params, Base>)
    return static_cast<const Base &>(params);
  else
    return params;
}

/**
 * @brief Source parameters for the coupled sine grid
 *        (Pullback::Source::Grid).
 */
struct GridSourceParams : Pattern::GridSourceParams {
  constexpr bool operator==(const GridSourceParams &) const = default;

  /// translation_lattice() is axis-aligned for every parameter value.
  static constexpr bool RECTANGULAR_TRANSLATION_LATTICE = true;
  /** @brief Per-parameter id, member, label, range and curve. */
  static constexpr auto FIELDS = std::array{
      Field<GridSourceParams>{"pattern-freq", &GridSourceParams::pattern_freq,
                              "Pattern Freq", Pattern::SOURCE_FREQUENCY.min,
                              Pattern::SOURCE_FREQUENCY.max, FieldCurve::LERP},
      Field<GridSourceParams>{"speed", &GridSourceParams::speed, "Speed", 0.0f,
                              Pattern::SOURCE_SPEED.max, FieldCurve::LERP},
      Field<GridSourceParams>{"complexity", &GridSourceParams::complexity,
                              "Complexity", Pattern::GRID_COMPLEXITY.min,
                              Pattern::GRID_COMPLEXITY.max, FieldCurve::LERP},
      Field<GridSourceParams>{"pattern-mix", &GridSourceParams::pattern_mix,
                              "Pattern Mix", Pattern::GRID_PATTERN_MIX.min,
                              Pattern::GRID_PATTERN_MIX.max, FieldCurve::LERP},
  };
};
static_assert(field_ids_unique<GridSourceParams>());
static_assert(field_defaults_in_range<GridSourceParams>());

/** @brief Square translation symmetry of the coupled grid.
    @details Holds wherever the frequency-scaled coordinates stay inside
    `projections::STEREO_PATTERN_ARG_LIMIT`, beyond which the source clamps.
    @param params Grid controls.
    @return Square lattice of period `2pi / pattern_freq`. */
constexpr TranslationLattice
translation_lattice(const GridSourceParams &params) {
  return square_lattice(math::TWO_PI_F / params.pattern_freq);
}

/**
 * @brief Source parameters for the two-wave interference field
 *        (Pullback::Source::TwinWave).
 */
struct TwinWaveSourceParams : Pattern::TwinWaveSourceParams {
  constexpr bool operator==(const TwinWaveSourceParams &) const = default;

  /** @brief Per-parameter id, member, label, range and curve. */
  static constexpr auto FIELDS = std::array{
      Field<TwinWaveSourceParams>{
          "pattern-freq", &TwinWaveSourceParams::pattern_freq, "Pattern Freq",
          0.1f, 20.0f, FieldCurve::LERP},
      Field<TwinWaveSourceParams>{"speed", &TwinWaveSourceParams::speed,
                                  "Speed", 0.0f, Pattern::SOURCE_SPEED.max,
                                  FieldCurve::LERP},
      Field<TwinWaveSourceParams>{"drift",
                                  &TwinWaveSourceParams::secondary_rate,
                                  "Drift", 0.0f, 1.25f, FieldCurve::LERP},
      Field<TwinWaveSourceParams>{
          "angle-speed", &TwinWaveSourceParams::angle_rate,
          "Source Angle Speed", 0.0f, Pattern::SOURCE_ANGLE_RATE.max,
          FieldCurve::LERP},
  };
};
static_assert(field_ids_unique<TwinWaveSourceParams>());
static_assert(field_defaults_in_range<TwinWaveSourceParams>());

/** @brief Source parameters for parallel plane bands. */
struct BandsSourceParams : Pattern::BandsSourceParams {
  constexpr bool operator==(const BandsSourceParams &) const = default;

  /** @brief Numeric source controls. */
  static constexpr auto FIELDS = std::array{
      Field<BandsSourceParams>{"pattern-freq", &BandsSourceParams::pattern_freq,
                               "Pattern Freq", Pattern::SOURCE_FREQUENCY.min,
                               Pattern::SOURCE_FREQUENCY.max, FieldCurve::LERP},
      Field<BandsSourceParams>{
          "angle", &BandsSourceParams::angle, "Angle", Pattern::BANDS_ANGLE.min,
          Pattern::BANDS_ANGLE.max, FieldCurve::SHORTEST_PERIODIC},
  };
};
static_assert(field_ids_unique<BandsSourceParams>());
static_assert(field_defaults_in_range<BandsSourceParams>());

/** @brief Translation symmetry of parallel bands within the unclamped source domain.
 * @param params Band frequency and orientation.
 * @return A rotated square lattice with one band-normal period. */
inline TranslationLattice translation_lattice(const BandsSourceParams &params) {
  const float period = math::TWO_PI_F / params.pattern_freq;
  const float cosine = cosf(params.angle), sine = sinf(params.angle);
  return {{period * cosine, period * sine}, {-period * sine, period * cosine}};
}

/**
 * @brief Source parameters for the stationary spiral field
 *        (Pullback::Source::Spiral).
 */
struct SpiralSourceParams : Pattern::SpiralSourceParams {
  constexpr bool operator==(const SpiralSourceParams &) const = default;

  /// Input coordinate conventions.
  static constexpr const char *COORDINATE_SYSTEM_IDS[] = {"plane",
                                                          "equirectangular"};
  static_assert(
      std::size(COORDINATE_SYSTEM_IDS) ==
      static_cast<size_t>(Pattern::SpiralCoordinateSystem::EQUIRECTANGULAR) +
          1);
  /// Activation of spherical winding-center controls.
  static constexpr TopologyGate CENTER_GATE{
      "coordinate-system",
      live_values(Pattern::SpiralCoordinateSystem::EQUIRECTANGULAR)};
  /** @brief Per-parameter id, member, label, range and curve. */
  static constexpr auto FIELDS = std::array{
      Field<SpiralSourceParams>{"pattern-freq",
                                &SpiralSourceParams::pattern_freq,
                                "Pattern Freq", 0.1f, 20.0f, FieldCurve::LERP},
      Field<SpiralSourceParams>{"arms", &SpiralSourceParams::arms,
                                "Spiral Arms", Pattern::SPIRAL_ARMS.min,
                                Pattern::SPIRAL_ARMS.max, FieldCurve::SNAP},
      Field<SpiralSourceParams>{
          "center-azimuth", &SpiralSourceParams::center_azimuth,
          "Center Azimuth", Pattern::SPIRAL_AZIMUTH.min,
          Pattern::SPIRAL_AZIMUTH.max, FieldCurve::SHORTEST_PERIODIC,
          FieldGate::ALWAYS, CENTER_GATE},
      Field<SpiralSourceParams>{"center-polar",
                                &SpiralSourceParams::center_polar,
                                "Center Polar Angle", Pattern::SPIRAL_POLAR.min,
                                Pattern::SPIRAL_POLAR.max, FieldCurve::LERP,
                                FieldGate::ALWAYS, CENTER_GATE},
  };
  /// Input chart selector.
  static constexpr auto TOPOLOGY = std::array{TopologyField<SpiralSourceParams>{
      "coordinate-system", &SpiralSourceParams::coordinate_system,
      COORDINATE_SYSTEM_IDS,
      static_cast<uint8_t>(Pattern::SpiralCoordinateSystem::PLANE)}};
};
static_assert(field_ids_unique<SpiralSourceParams>());
static_assert(field_defaults_in_range<SpiralSourceParams>());

/**
 * @brief Source parameters for the noise-contour sources
 *        (Pullback::Source::ProjectedNoise).
 */
struct NoiseSourceParams : Pattern::NoiseSourceParams {
  constexpr bool operator==(const NoiseSourceParams &) const = default;

  /** @brief Per-parameter id, member, label, range and curve. */
  static constexpr auto FIELDS = std::array{
      Field<NoiseSourceParams>{"noise-scale", &NoiseSourceParams::noise_scale,
                               "Source Noise Scale", Pattern::MIN_NOISE_SCALE,
                               Pattern::MAX_NOISE_SCALE,
                               FieldCurve::LOG_POSITIVE},
      Field<NoiseSourceParams>{"noise-contrast",
                               &NoiseSourceParams::noise_contrast,
                               "Source Noise Contrast", 0.0f,
                               Pattern::MAX_NOISE_CONTRAST, FieldCurve::LERP},
      Field<NoiseSourceParams>{
          "noise-speed", &NoiseSourceParams::noise_time_rate,
          "Source Noise Speed", -Pattern::MAX_NOISE_TIME_RATE,
          Pattern::MAX_NOISE_TIME_RATE, FieldCurve::LERP},
  };
};
static_assert(field_ids_unique<NoiseSourceParams>());
static_assert(field_defaults_in_range<NoiseSourceParams>());

/**
 * @brief Source family selecting the plane-domain noise contour
 *        (Pullback::Source::ProjectedNoise): the field is sampled in the
 *        projected chart, so it carries the projection's distortion.
 */
struct ProjectedNoiseSourceParams : NoiseSourceParams {
  constexpr bool operator==(const ProjectedNoiseSourceParams &) const = default;

  static constexpr char OPERATOR_ID[] =
      "sample.projected-noise.v2"; ///< Catalog identity.
};

/** @brief Sphere-domain octave noise controls. */
struct SphericalNoiseSourceParams : NoiseSourceParams {
  constexpr bool operator==(const SphericalNoiseSourceParams &) const = default;

  uint8_t basis =
      static_cast<uint8_t>(math::NoiseBasis::SIMPLEX); ///< Octave basis.
  static constexpr char OPERATOR_ID[] =
      "sample.spherical-noise.v1"; ///< Catalog identity.
  /// Noise basis selector.
  static constexpr auto TOPOLOGY =
      std::array{TopologyField<SphericalNoiseSourceParams>{
          "basis", &SphericalNoiseSourceParams::basis, math::NOISE_BASIS_IDS,
          0}};
};
static_assert(field_ids_unique<SphericalNoiseSourceParams>());
static_assert(field_defaults_in_range<SphericalNoiseSourceParams>());

/** @brief Canonical sphere-noise recipe from source controls.
 * @param params Sphere-domain source controls.
 * @return Octave-contour noise recipe. */
inline Pattern::NoiseParams
sphere_noise_recipe(const SphericalNoiseSourceParams &params) {
  return {params.noise_scale, params.noise_time_rate,
          static_cast<math::NoiseBasis>(params.basis), params.noise_contrast,
          Pattern::NoiseVariant::OCTAVE_CONTOUR};
}

/** @brief Spherical cell layout and scalar controls. */
struct SphericalCellsSourceParams : Pattern::SphereCellsParams {
  constexpr bool operator==(const SphericalCellsSourceParams &) const = default;

  static constexpr const char *OPERATOR_ID =
      "sample.spherical-cells.v1"; ///< Catalog identity.
  /// Canonical seed layouts.
  static constexpr const char *LAYOUT_IDS[] = {
      "tetrahedron", "cube",      "octahedron", "dodecahedron",
      "icosahedron", "fibonacci", "scattered"};
  /// Lit geometry choices.
  static constexpr const char *OUTPUT_IDS[] = {"borders", "cells"};
  static_assert(std::size(LAYOUT_IDS) ==
                static_cast<size_t>(Pattern::SphereCellLayout::SCATTERED) + 1);
  static_assert(std::size(OUTPUT_IDS) ==
                static_cast<size_t>(Pattern::SphereCellOutput::CELLS) + 1);
  /// Activation of variable-density layouts.
  static constexpr TopologyGate COUNT_GATE{
      "layout", live_values(Pattern::SphereCellLayout::FIBONACCI,
                            Pattern::SphereCellLayout::SCATTERED)};
  /// Activation of scattered seed placement.
  static constexpr TopologyGate SEED_GATE{
      "layout", live_values(Pattern::SphereCellLayout::SCATTERED)};
  /// Activation of border-width controls.
  static constexpr TopologyGate BORDER_GATE{
      "output", live_values(Pattern::SphereCellOutput::BORDERS)};
  /// Numeric source controls.
  static constexpr auto FIELDS = std::array{
      Field<SphericalCellsSourceParams>{
          "count", &SphericalCellsSourceParams::count, "Cell Count",
          Pattern::MIN_SPHERE_CELL_COUNT,
          static_cast<float>(Pattern::SphereCells::MAX_CELLS), FieldCurve::SNAP,
          FieldGate::ALWAYS, COUNT_GATE},
      Field<SphericalCellsSourceParams>{
          "seed", &SphericalCellsSourceParams::seed, "Seed",
          Pattern::PATTERN_SEED.min, Pattern::PATTERN_SEED.max,
          FieldCurve::SNAP, FieldGate::ALWAYS, SEED_GATE},
      Field<SphericalCellsSourceParams>{
          "line-thickness", &SphericalCellsSourceParams::line_thickness,
          "Line Thickness", Pattern::SPHERE_CELL_LINE_THICKNESS.min,
          Pattern::SPHERE_CELL_LINE_THICKNESS.max, FieldCurve::LERP,
          FieldGate::ALWAYS, BORDER_GATE},
      Field<SphericalCellsSourceParams>{
          "line-softness", &SphericalCellsSourceParams::line_softness,
          "Line Softness", Pattern::SPHERE_CELL_LINE_SOFTNESS.min,
          Pattern::SPHERE_CELL_LINE_SOFTNESS.max, FieldCurve::LOG_POSITIVE,
          FieldGate::ALWAYS, BORDER_GATE},
  };
  /// Seed layout and output selectors.
  static constexpr auto TOPOLOGY = std::array{
      TopologyField<SphericalCellsSourceParams>{
          "layout", &SphericalCellsSourceParams::layout, LAYOUT_IDS,
          static_cast<uint8_t>(Pattern::SphereCellLayout::ICOSAHEDRON)},
      TopologyField<SphericalCellsSourceParams>{
          "output", &SphericalCellsSourceParams::output, OUTPUT_IDS,
          static_cast<uint8_t>(Pattern::SphereCellOutput::BORDERS)},
  };
};
static_assert(field_ids_unique<SphericalCellsSourceParams>());
static_assert(field_defaults_in_range<SphericalCellsSourceParams>());

/** @brief Spherical Truchet weave layout and stroke controls. */
struct SphericalTruchetSourceParams : Pattern::SphereTruchetParams {
  constexpr bool
  operator==(const SphericalTruchetSourceParams &) const = default;

  static constexpr const char *OPERATOR_ID =
      "sample.spherical-truchet.v1"; ///< Catalog identity.
  /// Base polyhedron choices.
  static constexpr auto &SOLID_IDS = Pattern::QUAD_GRID_SOLID_IDS;
  /// Face symmetry choices.
  static constexpr const char *SYMMETRY_IDS[] = {"symmetric", "random"};
  static_assert(std::size(SYMMETRY_IDS) ==
                static_cast<size_t>(Pattern::SphereTruchetSymmetry::RANDOM) +
                    1);
  /// Symmetric breakwall ordering choices.
  static constexpr const char *STYLE_IDS[] = {"framed-medallions", "woven-core",
                                              "diagonal-braids", "seeded"};
  static_assert(std::size(STYLE_IDS) ==
                static_cast<size_t>(Pattern::SphereTruchetStyle::SEEDED) + 1);
  /// Ribbon cross-section profile choices.
  static constexpr const char *PROFILE_IDS[] = {"solid", "hollow", "carved",
                                                "calligraphic", "beaded"};
  static_assert(std::size(PROFILE_IDS) ==
                static_cast<size_t>(Pattern::KnotworkProfile::BEADED) + 1);
  /// Lit geometry choices.
  static constexpr const char *OUTPUT_IDS[] = {"ribbons", "regions"};
  static_assert(std::size(OUTPUT_IDS) ==
                static_cast<size_t>(Pattern::SphereTruchetOutput::REGIONS) + 1);
  /// Activation of ribbon border and profile controls.
  static constexpr TopologyGate RIBBON_GATE{
      "output", live_values(Pattern::SphereTruchetOutput::RIBBONS)};
  /// Activation of the symmetric breakwall style dropdown.
  static constexpr TopologyGate SYMMETRIC_GATE{
      "symmetry", live_values(Pattern::SphereTruchetSymmetry::SYMMETRIC)};
  /// Numeric source controls.
  static constexpr auto FIELDS = std::array{
      Field<SphericalTruchetSourceParams>{
          "density", &SphericalTruchetSourceParams::density, "Grid Density",
          Pattern::SPHERE_TRUCHET_DENSITY.min,
          Pattern::SPHERE_TRUCHET_DENSITY.max, FieldCurve::SNAP},
      Field<SphericalTruchetSourceParams>{
          "weave", &SphericalTruchetSourceParams::weave, "Weave Crossings",
          Pattern::SPHERE_TRUCHET_WEAVE.min, Pattern::SPHERE_TRUCHET_WEAVE.max,
          FieldCurve::LERP},
      Field<SphericalTruchetSourceParams>{
          "seed", &SphericalTruchetSourceParams::seed, "Seed",
          Pattern::PATTERN_SEED.min, Pattern::PATTERN_SEED.max,
          FieldCurve::SNAP},
      Field<SphericalTruchetSourceParams>{
          "line-thickness", &SphericalTruchetSourceParams::line_thickness,
          "Line Thickness", Pattern::SPHERE_TRUCHET_LINE_THICKNESS.min,
          Pattern::SPHERE_TRUCHET_LINE_THICKNESS.max, FieldCurve::LERP},
      Field<SphericalTruchetSourceParams>{
          "line-softness", &SphericalTruchetSourceParams::line_softness,
          "Line Softness", Pattern::SPHERE_TRUCHET_LINE_SOFTNESS.min,
          Pattern::SPHERE_TRUCHET_LINE_SOFTNESS.max, FieldCurve::LERP},
      Field<SphericalTruchetSourceParams>{
          "border", &SphericalTruchetSourceParams::border, "Ribbon Border",
          Pattern::RIBBON_BORDER.min, Pattern::RIBBON_BORDER.max,
          FieldCurve::LERP, FieldGate::ALWAYS, RIBBON_GATE},
  };
  /// Solid, symmetry, breakwall style and scalar output selectors.
  static constexpr auto TOPOLOGY = std::array{
      TopologyField<SphericalTruchetSourceParams>{
          "solid", &SphericalTruchetSourceParams::solid, SOLID_IDS,
          static_cast<uint8_t>(Pattern::QuadGridSolid::CUBE)},
      TopologyField<SphericalTruchetSourceParams>{
          "symmetry", &SphericalTruchetSourceParams::symmetry, SYMMETRY_IDS,
          static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::SYMMETRIC)},
      TopologyField<SphericalTruchetSourceParams>{
          "style", &SphericalTruchetSourceParams::style, STYLE_IDS,
          static_cast<uint8_t>(Pattern::SphereTruchetStyle::FRAMED_MEDALLIONS),
          false, SYMMETRIC_GATE},
      TopologyField<SphericalTruchetSourceParams>{
          "output", &SphericalTruchetSourceParams::output, OUTPUT_IDS,
          static_cast<uint8_t>(Pattern::SphereTruchetOutput::RIBBONS)},
      TopologyField<SphericalTruchetSourceParams>{
          "profile", &SphericalTruchetSourceParams::profile, PROFILE_IDS, 0,
          false, RIBBON_GATE},
  };
};
static_assert(field_ids_unique<SphericalTruchetSourceParams>());
static_assert(field_defaults_in_range<SphericalTruchetSourceParams>());

/** @brief Spherical polygon knotwork controls with selectable ports per edge. */
struct SphericalKnotworkSourceParams : Pattern::SphereKnotworkParams {
  constexpr bool
  operator==(const SphericalKnotworkSourceParams &) const = default;

  static constexpr const char *OPERATOR_ID =
      "sample.spherical-knotwork.v1"; ///< Catalog identity.
  /// Base meshes in registry order.
  static constexpr auto &SOLID_IDS = Pattern::KNOTWORK_SOLID_IDS;
  /// Ports per polygon edge choices.
  static constexpr const char *PORTS_IDS[] = {"two", "four", "six"};
  static_assert(std::size(PORTS_IDS) ==
                static_cast<size_t>(Pattern::KnotworkPorts::SIX) + 1);
  /// Face symmetry choices.
  static constexpr const char *SYMMETRY_IDS[] = {"symmetric", "random",
                                                 "dual-face", "zonal"};
  static_assert(std::size(SYMMETRY_IDS) ==
                static_cast<size_t>(Pattern::KnotworkSymmetry::ZONAL) + 1);
  /// Ribbon curvature style choices.
  static constexpr const char *CURVE_IDS[] = {
      "celtic",   "islamic",   "baroque",   "girih",  "ogee",
      "gothic",   "clover",    "s-curve",   "spiral", "lobed",
      "teardrop", "roundover", "serpentine"};
  static_assert(std::size(CURVE_IDS) ==
                static_cast<size_t>(Pattern::KnotworkCurve::SERPENTINE) + 1);
  /// Band and center-ring motif choices.
  static constexpr const char *MOTIF_IDS[] = {
      "parallel",    "framed-rosette", "scalloped-star", "twisted-rope",
      "ringed-star", "counter-weave",  "nested-rosette", "vertex-rings",
      "helix-braid", "guilloche",      "triskele",       "lotus",
      "solomon",     "chainmail",      "meander",        "vesica",
      "basketry",    "tree-of-life",   "ouroboros"};
  static_assert(std::size(MOTIF_IDS) ==
                static_cast<size_t>(Pattern::KnotworkMotif::OUROBOROS) + 1);
  /// Face overrides share the main choice order after the inheritance sentinel.
  static constexpr auto with_inherit =
      []<size_t N>(const char *const (&ids)[N]) {
        struct FaceChoices {
          const char *ids[N + 1];
        } choices{};
        choices.ids[0] = "inherit";
        for (size_t i = 0; i < N; ++i)
          choices.ids[i + 1] = ids[i];
        return choices;
      };
  static constexpr auto FACE_MOTIF_IDS =
      with_inherit(MOTIF_IDS); ///< Motif overrides.
  static constexpr auto FACE_CURVE_IDS =
      with_inherit(CURVE_IDS); ///< Curve overrides.
  /// Face center decorations.
  static constexpr const char *CENTER_IDS[] = {"auto", "none",   "ring",
                                               "star", "flower", "concentric"};
  static_assert(std::size(CENTER_IDS) ==
                static_cast<size_t>(Pattern::KnotworkCenter::CONCENTRIC) + 1);
  /// Vertex decorations.
  static constexpr const char *VERTEX_IDS[] = {"none", "loop", "trefoil",
                                               "medallion"};
  static_assert(std::size(VERTEX_IDS) ==
                static_cast<size_t>(Pattern::KnotworkVertex::MEDALLION) + 1);
  /// Stroke profiles.
  static constexpr auto &PROFILE_IDS =
      SphericalTruchetSourceParams::PROFILE_IDS;
  /// Lit geometry choices.
  static constexpr const char *OUTPUT_IDS[] = {"ribbons", "cell-glow"};
  static_assert(std::size(OUTPUT_IDS) ==
                static_cast<size_t>(Pattern::KnotworkOutput::CELL_GLOW) + 1);
  /// Identity register numberings.
  static constexpr const char *IDENTITY_IDS[] = {"strand", "topology"};
  static_assert(std::size(IDENTITY_IDS) ==
                static_cast<size_t>(Pattern::KnotworkIdentity::TOPOLOGY) + 1);
  /// Activation of the random-face seed slider.
  static constexpr TopologyGate RANDOM_GATE{
      "symmetry", live_values(Pattern::KnotworkSymmetry::RANDOM)};
  /// Activation of the ribbon-only controls.
  static constexpr TopologyGate RIBBON_GATE{
      "output", live_values(Pattern::KnotworkOutput::RIBBONS)};
  /// Numeric source controls.
  static constexpr auto FIELDS = std::array{
      Field<SphericalKnotworkSourceParams>{
          "weave", &SphericalKnotworkSourceParams::weave, "Weave Crossings",
          Pattern::SPHERE_KNOTWORK_WEAVE.min,
          Pattern::SPHERE_KNOTWORK_WEAVE.max, FieldCurve::LERP},
      Field<SphericalKnotworkSourceParams>{
          "seed", &SphericalKnotworkSourceParams::seed, "Seed",
          Pattern::PATTERN_SEED.min, Pattern::PATTERN_SEED.max,
          FieldCurve::SNAP, FieldGate::ALWAYS, RANDOM_GATE},
      Field<SphericalKnotworkSourceParams>{
          "line-thickness", &SphericalKnotworkSourceParams::line_thickness,
          "Line Thickness", Pattern::SPHERE_KNOTWORK_LINE_THICKNESS.min,
          Pattern::SPHERE_KNOTWORK_LINE_THICKNESS.max, FieldCurve::LERP},
      Field<SphericalKnotworkSourceParams>{
          "line-softness", &SphericalKnotworkSourceParams::line_softness,
          "Line Softness", Pattern::SPHERE_KNOTWORK_LINE_SOFTNESS.min,
          Pattern::SPHERE_KNOTWORK_LINE_SOFTNESS.max, FieldCurve::LERP},
      Field<SphericalKnotworkSourceParams>{
          "border", &SphericalKnotworkSourceParams::border, "Ribbon Border",
          Pattern::RIBBON_BORDER.min, Pattern::RIBBON_BORDER.max,
          FieldCurve::LERP, FieldGate::ALWAYS, RIBBON_GATE},
  };
  /** @brief Holds geometry controls at the current frame during column sampling.
   * @param value Interpolated column controls.
   * @param to Current frame controls. */
  static void sample_extra(SphericalKnotworkSourceParams &value,
                           const SphericalKnotworkSourceParams &,
                           const SphericalKnotworkSourceParams &to, float) {
    value.weave = to.weave;
    value.line_thickness = to.line_thickness;
    value.line_softness = to.line_softness;
    value.seed = to.seed;
    value.border = to.border;
  }

  /// Knotwork topology and appearance selectors.
  static constexpr auto TOPOLOGY = std::array{
      TopologyField<SphericalKnotworkSourceParams>{
          "solid", &SphericalKnotworkSourceParams::solid, SOLID_IDS,
          static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON)},
      TopologyField<SphericalKnotworkSourceParams>{
          "ports", &SphericalKnotworkSourceParams::ports, PORTS_IDS,
          static_cast<uint8_t>(Pattern::KnotworkPorts::TWO)},
      TopologyField<SphericalKnotworkSourceParams>{
          "symmetry", &SphericalKnotworkSourceParams::symmetry, SYMMETRY_IDS,
          static_cast<uint8_t>(Pattern::KnotworkSymmetry::SYMMETRIC)},
      TopologyField<SphericalKnotworkSourceParams>{
          "curve", &SphericalKnotworkSourceParams::curve, CURVE_IDS,
          static_cast<uint8_t>(Pattern::KnotworkCurve::CELTIC)},
      TopologyField<SphericalKnotworkSourceParams>{
          "motif", &SphericalKnotworkSourceParams::motif, MOTIF_IDS,
          static_cast<uint8_t>(Pattern::KnotworkMotif::PARALLEL)},
      TopologyField<SphericalKnotworkSourceParams>{
          "profile", &SphericalKnotworkSourceParams::profile, PROFILE_IDS,
          static_cast<uint8_t>(Pattern::KnotworkProfile::SOLID)},
      TopologyField<SphericalKnotworkSourceParams>{
          "output", &SphericalKnotworkSourceParams::output, OUTPUT_IDS,
          static_cast<uint8_t>(Pattern::KnotworkOutput::RIBBONS)},
      TopologyField<SphericalKnotworkSourceParams>{
          "identity", &SphericalKnotworkSourceParams::identity, IDENTITY_IDS,
          static_cast<uint8_t>(Pattern::KnotworkIdentity::STRAND), false,
          RIBBON_GATE},
      TopologyField<SphericalKnotworkSourceParams>{
          "small-motif", &SphericalKnotworkSourceParams::small_motif,
          FACE_MOTIF_IDS.ids, 0},
      TopologyField<SphericalKnotworkSourceParams>{
          "small-curve", &SphericalKnotworkSourceParams::small_curve,
          FACE_CURVE_IDS.ids, 0},
      TopologyField<SphericalKnotworkSourceParams>{
          "middle-motif", &SphericalKnotworkSourceParams::middle_motif,
          FACE_MOTIF_IDS.ids, 0},
      TopologyField<SphericalKnotworkSourceParams>{
          "middle-curve", &SphericalKnotworkSourceParams::middle_curve,
          FACE_CURVE_IDS.ids, 0},
      TopologyField<SphericalKnotworkSourceParams>{
          "center", &SphericalKnotworkSourceParams::center, CENTER_IDS,
          static_cast<uint8_t>(Pattern::KnotworkCenter::NONE)},
      TopologyField<SphericalKnotworkSourceParams>{
          "vertex", &SphericalKnotworkSourceParams::vertex, VERTEX_IDS, 0},
  };
};
static_assert(field_ids_unique<SphericalKnotworkSourceParams>());
static_assert(field_defaults_in_range<SphericalKnotworkSourceParams>());

/** @brief Fragment the selected knotwork output supplies.
 * @param params Source controls.
 * @return CLOSED_CURVE for ribbons; REGION for cell glow. */
constexpr FragmentConvention
knotwork_fragment(const SphericalKnotworkSourceParams &params) {
  return params.output ==
                 static_cast<uint8_t>(Pattern::KnotworkOutput::CELL_GLOW)
             ? FragmentConvention::REGION
             : FragmentConvention::CLOSED_CURVE;
}

/** @brief Persistent LRU crossing, Sector-0 grid, and prepared-recipe store
 *         for spherical knotwork. */
class SphereKnotworkStore {
public:
  /** @brief Constructs an empty knotwork store. */
  HS_FLASH_MEMBER SphereKnotworkStore() {}

  /** @brief Whether two parameter sets share the dynamic cache.
   * @return Always true so preset crossfades keep using the store. */
  static constexpr bool same_geometry(const SphericalKnotworkSourceParams &,
                                      const SphericalKnotworkSourceParams &) {
    return true;
  }

  /** @brief Pre-warms the prepared weave and grid cache for @p params.
   * @param params Live knotwork parameters.
   * @return True when @p params missed the cache and rebuilt a slot. */
  HS_FLASH_MEMBER bool refresh(const SphericalKnotworkSourceParams &params) {
    bool rebuilt = false;
    (void)prepare_impl(params, rebuilt);
    return rebuilt;
  }

  /** @brief Resolves or builds a cached Prepared recipe inside the store.
   * @param params Live knotwork parameters.
   * @return Borrowed reference valid until the recipe is evicted. */
  HS_LATE_FLASH_MEMBER const Pattern::SphereKnotwork::Prepared &
  prepare(const SphericalKnotworkSourceParams &params) const {
    const Slot &last = slots[most_recent];
    if (last.valid && last.params == params)
      return last.prepared;
    bool rebuilt = false;
    return prepare_impl(params, rebuilt);
  }

  /** @brief Points a frame at this store.
   * @tparam Frame Composed frame state.
   * @param frame Frame to bind. */
  template <typename Frame> void bind(Frame &frame) const {
    frame.source_store = this;
  }

private:
  static constexpr size_t SLOTS = 2; ///< Both endpoints across a crossfade.

  struct Slot {
    SphericalKnotworkSourceParams params{};
    Pattern::SphereKnotwork::Prepared prepared{};
    bool valid = false;
  };

  HS_FLASH_MEMBER const Pattern::SphereKnotwork::Prepared &
  prepare_impl(const SphericalKnotworkSourceParams &params,
               bool &rebuilt) const {
    size_t victim = 1 - most_recent;
    for (size_t i = 0; i < SLOTS; ++i) {
      if (slots[i].valid && slots[i].params == params) {
        most_recent = i;
        rebuilt = false;
        return slots[i].prepared;
      }
      if (!slots[i].valid)
        victim = i;
    }
    Slot &dst = slots[victim];
    dst.params = params;
    most_recent = victim;
    dst.valid = true;
    const Slot &other = slots[1 - victim];
    dst.prepared.reset(params, crossings, solids, &grids,
                       other.valid ? &other.prepared : nullptr);
    rebuilt = true;
    return dst.prepared;
  }

  mutable Pattern::knotwork_detail::FaceWeaveCache crossings{};
  mutable Pattern::knotwork_detail::SectorGridCache grids{};
  mutable Pattern::knotwork_detail::PolygonSolidCache solids{};
  mutable std::array<Slot, SLOTS> slots{};
  mutable size_t most_recent = 0;
};

/** @brief Knotwork geometry owned by a pipeline with a strand material. */
struct StrandKnotworkStore : SphereKnotworkStore {
  Pattern::SphereKnotwork::MetricCache metrics; ///< Retained endpoint metrics.
};

/** @brief Packs ribbon coverage and any underlay with the incoming path.
 * @param input Incoming sphere position and path.
 * @param sampled Ribbon value and coverages.
 * @return Field layers carrying the input position and path. */
HS_HOT_INLINE inline LayeredFieldSample
ribbon_layers(const SphereSample &input, Pattern::ribbon::Sample sampled) {
  LayeredFieldSample out{sampled.value, sampled.coverage, input.dir,
                         input.path_length};
  if (sampled.under_coverage > 0.0f)
    out.set_underlay(sampled.under_value, sampled.under_coverage,
                     sampled.under_transmission);
  else if (sampled.under2_coverage > 0.0f && sampled.under2_trans1 < 1.0f)
    out.set_underlay_caster(sampled.under_value);
  if (sampled.under2_coverage > 0.0f)
    out.set_underlay2(sampled.under2_value, sampled.under2_coverage,
                      sampled.under2_trans0, sampled.under2_trans1);
  if (sampled.top_z_blend < 1.0f)
    out.set_top_z_blend(sampled.top_z_blend);
  return out;
}

/** @brief Samples and shades each visible strand before layer packing.
 * @tparam Material Callable taking a field value and a closed strand.
 * @param input Incoming sphere position and path.
 * @param prepared Geometry at the selected endpoint.
 * @param metrics Arc length table, or null for a bypassed material.
 * @param material Bound transfer.
 * @param palette Adjacent palette with the column's mapping controls.
 * @return Shaded field layers. */
template <typename Material>
inline LayeredFieldSample
sample_strands(const SphereSample &input,
               const Pattern::SphereKnotwork::Prepared &prepared,
               const Pattern::SphereKnotwork::Metrics *metrics,
               Material material,
               const Color::GeneratedPaletteState *palette = nullptr) {
  const auto sampled = Pattern::SphereKnotwork::sample(
      Pattern::SphereDirection::from_unit(input.dir), prepared, metrics,
      [&](float value, float t, float s, float piece, float identity)
          HS_HOT_INLINE {
            const Fragment fragment{input.dir, t, s, piece, identity};
            const float result = material(value, fragment);
            HS_AUDIT_CHECK(result >= 0 && result <= 1,
                           "fragment transfer must remain in [0, 1]");
            return result;
          },
      [palette](float value) HS_HOT_INLINE {
        if (!palette || palette->mapping_gap <= 0.0f)
          return true;
        const auto cycle = Color::palette_gap_position(
            value, palette->mapping_frequency, palette->mapping_offset,
            palette->mapping_gap);
        return !cycle.in_gap() && cycle.pos > 0.0f;
      });
  return ribbon_layers(input, sampled);
}

/** @brief Fill topology gate of the cell-primitive controls. */
inline constexpr TopologyGate TESSELLATION_CELLS_GATE{
    "fill", live_values(Pattern::TessellationFill::CELLS)};
/** @brief Fill topology gate of the edge-band controls. */
inline constexpr TopologyGate TESSELLATION_EDGES_GATE{
    "fill", live_values(Pattern::TessellationFill::EDGES)};

/** @brief Field table of the tessellation controls @p Owner carries.
 * @details The cell and edge controls are gated on the fill topology only when
 * @p Owner carries both.
 * @tparam Owner Tessellation parameter family.
 * @tparam Members Complete base of @p Owner declaring its controls.
 * @return Cell scale, then the cell-primitive and edge-band fields. */
template <typename Owner, typename Members>
consteval auto tessellation_fields() {
  constexpr bool CELLS = requires(Members members) { members.cell_radius; };
  constexpr bool EDGES = requires(Members members) { members.line_thickness; };
  static_assert(CELLS || EDGES);
  const Field<Owner> scale{"cell-scale",
                           &Owner::cell_scale,
                           "Cell Scale",
                           Pattern::TESSELLATION_SCALE.min,
                           Pattern::TESSELLATION_SCALE.max,
                           FieldCurve::LOG_POSITIVE};
  const auto cells = [](TopologyGate gate) {
    if constexpr (CELLS)
      return std::array{
          Field<Owner>{"cell-shape", &Owner::cell_shape, "Cell Shape",
                       Pattern::TESSELLATION_CELL_SHAPE.min,
                       Pattern::TESSELLATION_CELL_SHAPE.max, FieldCurve::LERP,
                       FieldGate::ALWAYS, gate},
          Field<Owner>{"cell-softness", &Owner::cell_softness, "Cell Softness",
                       Pattern::TESSELLATION_CELL_SOFTNESS.min,
                       Pattern::TESSELLATION_CELL_SOFTNESS.max,
                       FieldCurve::LOG_POSITIVE, FieldGate::ALWAYS, gate},
          Field<Owner>{"cell-radius", &Owner::cell_radius, "Cell Radius",
                       Pattern::TESSELLATION_CELL_RADIUS.min,
                       Pattern::TESSELLATION_CELL_RADIUS.max, FieldCurve::LERP,
                       FieldGate::ALWAYS, gate},
      };
    else
      return std::array<Field<Owner>, 0>{};
  };
  const auto edges = [](TopologyGate gate) {
    if constexpr (EDGES)
      return std::array{
          Field<Owner>{"line-thickness", &Owner::line_thickness,
                       "Line Thickness",
                       Pattern::TESSELLATION_LINE_THICKNESS.min,
                       Pattern::TESSELLATION_LINE_THICKNESS.max,
                       FieldCurve::LOG_POSITIVE, FieldGate::ALWAYS, gate},
          Field<Owner>{"line-softness", &Owner::line_softness, "Line Softness",
                       Pattern::TESSELLATION_LINE_SOFTNESS.min,
                       Pattern::TESSELLATION_LINE_SOFTNESS.max,
                       FieldCurve::LOG_POSITIVE, FieldGate::ALWAYS, gate},
      };
    else
      return std::array<Field<Owner>, 0>{};
  };
  constexpr bool GATED = CELLS && EDGES;
  const auto primitive =
      cells(GATED ? TESSELLATION_CELLS_GATE : TopologyGate{});
  const auto band = edges(GATED ? TESSELLATION_EDGES_GATE : TopologyGate{});
  std::array<Field<Owner>, 1 + primitive.size() + band.size()> out{};
  out[0] = scale;
  for (size_t index = 0; index < primitive.size(); ++index)
    out[1 + index] = primitive[index];
  for (size_t index = 0; index < band.size(); ++index)
    out[1 + primitive.size() + index] = band[index];
  return out;
}

/** @brief Translation symmetry of a tessellation.
    @param kind Cell shape.
    @param cell_scale Lattice periods per plane unit.
    @return Square lattice for square cells, else the hexagonal lattice, both
    of period `1 / cell_scale`. */
constexpr TranslationLattice
tessellation_lattice(Pattern::TessellationKind kind, float cell_scale) {
  const float period = 1.0f / cell_scale;
  return kind == Pattern::TessellationKind::SQUARE ? square_lattice(period)
                                                   : hexagonal_lattice(period);
}

/** @brief Source parameters for the static tessellation with both fills'
    controls, gated on a `fill` topology the deriving family declares. */
struct TessellationSourceParams : Pattern::TessellationSourceParams {
  constexpr bool operator==(const TessellationSourceParams &) const = default;

  /** @brief Per-parameter id, member, label, range and curve. */
  static constexpr auto FIELDS =
      tessellation_fields<TessellationSourceParams,
                          Pattern::TessellationSourceParams>();
};
static_assert(field_ids_unique<TessellationSourceParams>());
static_assert(field_defaults_in_range<TessellationSourceParams>());

/** @brief Pattern controls one tessellation fill reads.
 * @tparam Fill Cell primitives or edge band. */
template <Pattern::TessellationFill Fill>
using TessellationControls =
    std::conditional_t<Fill == Pattern::TessellationFill::CELLS,
                       Pattern::TessellationCellParams,
                       Pattern::TessellationEdgeParams>;

/**
 * @brief Tessellation source controls with a compile-time kind and fill
 *        (Pullback::Source::Tessellation).
 * @tparam Kind Cell shape.
 * @tparam Fill Cell primitives or edge band; selects the carried controls.
 */
template <Pattern::TessellationKind Kind, Pattern::TessellationFill Fill>
struct FixedTessellationParams : TessellationControls<Fill> {
  constexpr bool operator==(const FixedTessellationParams &) const = default;

  static constexpr Pattern::TessellationKind KIND = Kind; ///< Cell shape.
  static constexpr Pattern::TessellationFill FILL = Fill; ///< Fill.
  /// translation_lattice() is axis-aligned for every parameter value.
  static constexpr bool RECTANGULAR_TRANSLATION_LATTICE =
      Kind == Pattern::TessellationKind::SQUARE;
  /** @brief Per-parameter id, member, label, range and curve. */
  static constexpr auto FIELDS =
      tessellation_fields<FixedTessellationParams,
                          TessellationControls<Fill>>();
};

/** @brief Square-cell tessellation controls. */
using SquareCellsParams =
    FixedTessellationParams<Pattern::TessellationKind::SQUARE,
                            Pattern::TessellationFill::CELLS>;
static_assert(field_ids_unique<SquareCellsParams>());
static_assert(field_defaults_in_range<SquareCellsParams>());

/** @brief Translation symmetry of a fixed tessellation.
    @tparam Kind Cell shape.
    @tparam Fill Fill.
    @param params Tessellation controls.
    @return `tessellation_lattice` of @p Kind. */
template <Pattern::TessellationKind Kind, Pattern::TessellationFill Fill>
constexpr TranslationLattice
translation_lattice(const FixedTessellationParams<Kind, Fill> &params) {
  return tessellation_lattice(Kind, params.cell_scale);
}

/** @brief A parameter provider whose `prepare` builds the source's per-frame
    state. */
template <typename State, typename Binding>
concept StateProvider = Detail::ParamsProvider<State, Binding> &&
                        requires(const typename Binding::FrameState &frame) {
                          State::prepare(frame);
                        };

/**
 * @brief TwinWave source policy.
 * @tparam State Provider with Binding and FrameState types and
 * params(frame), prepare(frame) accessors.
 */
template <typename State> struct TwinWave : PrepareFromState<State> {
  using Binding = typename State::Binding; ///< Binding of the provider `State`.
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the pattern
   *        frequency, rotation and both phases.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      StateProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::params(frame).pattern_freq } -> std::convertible_to<float>;
        { State::prepare(frame).angle_cos } -> std::convertible_to<float>;
        { State::prepare(frame).angle_sin } -> std::convertible_to<float>;
        { State::prepare(frame).primary } -> std::convertible_to<float>;
        { State::prepare(frame).secondary } -> std::convertible_to<float>;
      };

  /// Phases `State::prepare` resolves for the frame.
  using Prepared = StatePrepared<State>;

  /**
   * @brief Samples the signed field.
   * @param input Plane carrier; its coords are sampled.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Field value in [-1, 1].
   */
  __attribute__((always_inline)) static float sample(const PlaneSample &input,
                                                     const FrameState &frame,
                                                     const Prepared &prepared) {
    const auto &params = State::params(frame);
    return Pattern::twin_wave(
        Pattern::PlanePosition{projections::stereo_pattern_args(
            input.coords, params.pattern_freq)},
        prepared);
  }
};

/** @brief Parallel bands in the projection plane.
 * @tparam State Provider with Binding, FrameState and params(frame). */
template <typename State> struct Bands : ApproximationDefaults {
  using Binding = typename State::Binding;       ///< Provider binding.
  using FrameState = typename State::FrameState; ///< Provider frame state.
  using Prepared =
      Pattern::PlaneBands::Prepared; ///< Frequency and orientation.

  /** @brief Whether the provider supplies band controls.
   * @tparam CandidateBinding Binding being checked. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ParamsProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::params(frame).pattern_freq } -> std::convertible_to<float>;
        { State::params(frame).angle } -> std::convertible_to<float>;
      };

  /** @brief Prepares band orientation.
   * @param frame Frame state.
   * @return Immutable band inputs. */
  HS_FLASH_INLINE static Prepared prepare(const FrameState &frame) {
    const auto &params = State::params(frame);
    return Pattern::PlaneBands::prepare({params.pattern_freq, params.angle},
                                        {});
  }
  /** @brief Samples the projected plane.
   * @param input Plane carrier.
   * @param frame Frame state.
   * @param prepared Immutable band inputs.
   * @return Signed field value in [-1, 1]. */
  __attribute__((always_inline)) static float sample(const PlaneSample &input,
                                                     const FrameState &frame,
                                                     const Prepared &prepared) {
    (void)frame;
    return Pattern::PlaneBands::sample({input.coords}, prepared);
  }
};

/**
 * @brief Stationary spiral source policy.
 * @tparam State Provider with Binding and FrameState types and
 * params(frame) accessors.
 */
template <typename State> struct Spiral : ApproximationDefaults {
  using Binding = typename State::Binding; ///< Binding of the provider `State`.
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the pattern
   *        spiral controls.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ParamsProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        static_cast<const Pattern::SpiralSourceParams &>(State::params(frame));
      };

  using Prepared =
      Pattern::PlaneSpiral::Prepared; ///< Prepared winding geometry.

  /** @brief Prepares the arm count and winding-center frame.
   * @param frame Frame state.
   * @return Immutable spiral geometry. */
  HS_FLASH_INLINE static Prepared prepare(const FrameState &frame) {
    return Pattern::PlaneSpiral::prepare(
        static_cast<const Pattern::SpiralSourceParams &>(State::params(frame)),
        {});
  }

  /**
   * @brief Samples the signed field.
   * @param input Plane carrier; its coords are sampled.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Field value in [-1, 1].
   */
  __attribute__((always_inline)) static float sample(const PlaneSample &input,
                                                     const FrameState &frame,
                                                     const Prepared &prepared) {
    (void)frame;
    return Pattern::PlaneSpiral::sample({input.coords}, prepared);
  }
};

/**
 * @brief Grid source policy.
 * @tparam State Provider with Binding and FrameState types and
 * params(frame), prepare(frame) accessors.
 */
template <typename State> struct Grid : PrepareFromState<State> {
  using Binding = typename State::Binding; ///< Binding of the provider `State`.
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the grid
   *        parameters and coupling phase.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      StateProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::params(frame).pattern_freq } -> std::convertible_to<float>;
        { State::params(frame).pattern_mix } -> std::convertible_to<float>;
        { State::params(frame).complexity } -> std::convertible_to<float>;
        { State::prepare(frame).primary } -> std::convertible_to<float>;
      };

  /// Phases `State::prepare` resolves for the frame.
  using Prepared = StatePrepared<State>;

  /**
   * @brief Samples the signed field.
   * @param input Plane carrier; its coords are sampled.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Field value in [-1, 1].
   */
  __attribute__((always_inline)) static float sample(const PlaneSample &input,
                                                     const FrameState &frame,
                                                     const Prepared &prepared) {
    const auto &params = State::params(frame);
    return Pattern::grid(
        Pattern::PlanePosition{projections::stereo_pattern_args(
            input.coords, params.pattern_freq)},
        source_kernel_params<GridSourceParams>(params), prepared);
  }
};

/**
 * @brief Tessellation source policy.
 * @tparam State Provider with Binding and FrameState types and a
 * params(frame) accessor.
 * @tparam KindV Cell shape.
 * @tparam FillV Cell primitives or edge band.
 */
template <typename State, Pattern::TessellationKind KindV,
          Pattern::TessellationFill FillV>
struct Tessellation : ApproximationDefaults {
  using Binding = typename State::Binding; ///< Binding of the provider `State`.
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /// Whether this policy can sample a baked hex field.
  static constexpr bool APPROXIMATE =
      KindV == Pattern::TessellationKind::HEXAGONAL &&
      FillV == Pattern::TessellationFill::CELLS &&
      requires(const FrameState &frame) { frame.hex_tables; };
  /// Oracle for the baked hex-cell field, when enabled.
  static constexpr auto ORACLE = APPROXIMATE
                                     ? ApproximationOracleId::HEX_CELL_ENDPOINTS
                                     : ApproximationOracleId::NONE;
  /// Error metrics of the optional baked field.
  static constexpr auto METRICS = [] {
    if constexpr (APPROXIMATE)
      return std::array{ApproximationMetric{ApproximationDomain::SOURCE_FIELD,
                                            ApproximationAggregation::MAXIMUM,
                                            0.012f, "signed field units"},
                        ApproximationMetric{ApproximationDomain::FRAMEBUFFER,
                                            ApproximationAggregation::MEAN,
                                            8.0f, "channel code"}};
    else
      return ApproximationDefaults::METRICS;
  }();

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the controls
   *        `FillV` reads.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ParamsProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::params(frame).cell_scale } -> std::convertible_to<float>;
      } &&
      (FillV == Pattern::TessellationFill::CELLS ? requires(const typename CandidateBinding::FrameState &frame) {
        { State::params(frame).cell_shape } -> std::convertible_to<float>;
        { State::params(frame).cell_softness } -> std::convertible_to<float>;
        { State::params(frame).cell_radius } -> std::convertible_to<float>;
      } : requires(const typename CandidateBinding::FrameState &frame) {
        { State::params(frame).line_thickness } -> std::convertible_to<float>;
        { State::params(frame).line_softness } -> std::convertible_to<float>;
      });

  /// Affine translation adjustments for a source morph.
  struct Prepared {
    /// Translations into the two endpoint lattices.
    EndpointOffsets endpoint_offsets{};
  };

  /// Whether the provider supports fixed-tessellation endpoint sampling.
  static constexpr bool MORPHS =
      requires(const PlaneSample &input, const FrameState &frame) {
        State::template sample_source_endpoints<KindV, FillV>(
            input, frame, EndpointOffsets{});
      };

  /** @brief Initializes endpoint offsets before binding the neighboring warp.
   * @return Prepared source with zero offsets. */
  static Prepared prepare(const FrameState &)
    requires MORPHS
  {
    return {};
  }

  /** @brief Samples the signed field at the projected plane coordinate.
   * @param input Projected plane sample.
   * @param frame Column frame.
   * @param prepared Endpoint translation offsets, if available.
   * @return Signed field value. */
  HS_HOT_INLINE static float sample(const PlaneSample &input,
                                    const FrameState &frame,
                                    const Prepared &prepared = {}) {
    if constexpr (MORPHS)
      if (frame.source_morph.mixed())
        return State::template sample_source_endpoints<KindV, FillV>(
            input, frame, prepared.endpoint_offsets);
    return Pattern::tessellation<KindV, FillV>(
        Pattern::PlanePosition{input.coords},
        source_kernel_params<TessellationControls<FillV>>(
            State::params(frame)));
  }
};

/**
 * @brief ProjectedNoise source policy.
 * @tparam State Provider with Binding and FrameState types and
 * noise(frame), noise_scale(frame), noise_time(frame),
 * noise_contrast(frame) accessors.
 * @tparam BasisV Noise basis.
 */
template <typename State, math::NoiseBasis BasisV>
struct ProjectedNoise : ApproximationDefaults {
  using Binding = typename State::Binding; ///< Binding of the provider `State`.
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the noise
   *        generator, scale, time and contrast.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ProviderFor<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::noise(frame) } -> std::same_as<const FastNoiseLite &>;
        { State::noise_scale(frame) } -> std::same_as<float>;
        { State::noise_time(frame) } -> std::same_as<float>;
        { State::noise_contrast(frame) } -> std::same_as<float>;
      };

  /// Noise-space loop offset for the frame's noise time.
  using Prepared = math::Vector;

  /**
   * @brief Resolves the loop offset for the frame's noise time.
   * @param frame Frame state.
   * @return Offset added to the noise-space coordinate.
   */
  HS_FLASH_INLINE static Prepared prepare(const FrameState &frame) {
    return math::noise_projected_loop_offset(State::noise_time(frame));
  }

  /**
   * @brief Samples the signed field.
   * @param input Plane carrier; its coords are sampled.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Field value in [-1, 1].
   */
  __attribute__((always_inline)) static float sample(const PlaneSample &input,
                                                     const FrameState &frame,
                                                     const Prepared &prepared) {
    return Pattern::plane_noise_contour(State::noise(frame), BasisV,
                                        input.coords, State::noise_scale(frame),
                                        prepared, State::noise_contrast(frame));
  }
};

/** @brief Sphere-domain noise using the shared immutable noise kernel.
 * @tparam State Provider of parameters, generator and loop phase. */
template <typename State> struct SphericalNoise : ApproximationDefaults {
  using Binding = typename State::Binding;         ///< Bound pipeline.
  using FrameState = typename State::FrameState;   ///< Current frame.
  using Prepared = Pattern::SphereNoise::Prepared; ///< Immutable sphere noise.

  /** @brief Whether the provider supplies the sphere-noise inputs.
   * @tparam CandidateBinding Binding being checked. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ParamsProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::noise(frame) } -> std::same_as<const FastNoiseLite &>;
        { State::noise_time(frame) } -> std::same_as<float>;
        {
          sphere_noise_recipe(State::params(frame))
        } -> std::same_as<Pattern::NoiseParams>;
      };

  /** @brief Resolves the source's immutable noise recipe.
   * @param frame Current frame.
   * @return Prepared noise source. */
  static Prepared prepare(const FrameState &frame) {
    const auto &params = State::params(frame);
    return Pattern::SphereNoise::prepare(sphere_noise_recipe(params),
                                         {State::noise_time(frame)},
                                         State::noise(frame));
  }

  /** @brief Samples the signed spherical noise field.
   * @param input Sphere direction.
   * @param frame Current frame.
   * @param prepared Immutable source recipe.
   * @return Scalar in [-1, 1]. */
  static float sample(const SphereSample &input, const FrameState &frame,
                      const Prepared &prepared) {
    (void)frame;
    return Pattern::SphereNoise::sample(
        Pattern::SphereDirection::admit(input.dir), prepared);
  }
};

/** @brief Spherical cells using the shared seed and Voronoi kernel.
 * @tparam State Provider of spherical cell parameters. */
template <typename State> struct SphericalCells : ApproximationDefaults {
  using Binding = typename State::Binding;         ///< Bound pipeline.
  using FrameState = typename State::FrameState;   ///< Current frame.
  using Prepared = Pattern::SphereCells::Prepared; ///< Immutable cell pattern.

  /** @brief Whether the provider supplies the canonical cell recipe.
   * @tparam CandidateBinding Binding being checked. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ParamsProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        static_cast<const Pattern::SphereCellsParams &>(State::params(frame));
      };

  /** @brief Builds the source's seed layout.
   * @param frame Current frame.
   * @return Immutable cell pattern. */
  static Prepared prepare(const FrameState &frame) {
    return Pattern::SphereCells::prepare(State::params(frame));
  }

  /** @brief Samples the signed cell field.
   * @param input Sphere direction.
   * @param frame Current frame.
   * @param prepared Immutable cell pattern.
   * @return Scalar in [-1, 1]. */
  static float sample(const SphereSample &input, const FrameState &frame,
                      const Prepared &prepared) {
    (void)frame;
    return Pattern::SphereCells::sample(
        Pattern::SphereDirection::admit(input.dir), prepared);
  }
};

/** @brief Spherical Truchet weave on the selected solid's quad grid.
 * @tparam State Provider of spherical Truchet parameters. */
template <typename State> struct SphericalTruchet : ApproximationDefaults {
  static constexpr bool LAYERED = true;          ///< Emits optional underlay.
  using Binding = typename State::Binding;       ///< Bound pipeline.
  using FrameState = typename State::FrameState; ///< Current frame.
  using Prepared = Pattern::SphereTruchet::Prepared; ///< Immutable controls.

  /** @brief Whether the provider supplies the canonical Truchet recipe.
   * @tparam CandidateBinding Binding being checked. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ParamsProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        static_cast<const Pattern::SphereTruchetParams &>(State::params(frame));
      };

  /** @brief Prepares the source's immutable controls.
   * @param frame Current frame.
   * @return Immutable Truchet pattern. */
  static Prepared prepare(const FrameState &frame) {
    return Pattern::SphereTruchet::prepare(State::params(frame));
  }

  /** @brief Samples the Truchet field value and alpha coverage.
   * @param input Sphere direction and carried path length.
   * @param frame Current frame.
   * @param prepared Immutable Truchet pattern.
   * @return Field sample with coverage fading across softness and underpasses. */
  static LayeredFieldSample sample(const SphereSample &input,
                                   const FrameState &frame,
                                   const Prepared &prepared) {
    (void)frame;
    const auto sampled = Pattern::SphereTruchet::sample(
        Pattern::SphereDirection::admit(input.dir), prepared);
    return ribbon_layers(input, sampled);
  }
};

/** @brief Spherical polygon knotwork with selectable ports per edge.
 * @tparam State Provider of spherical knotwork parameters. */
template <typename State> struct SphericalKnotwork : ApproximationDefaults {
  /// Registers supplied to an adjacent material.
  static constexpr auto FRAGMENT_OUTPUT = FragmentConvention::CLOSED_CURVE;
  static constexpr bool LAYERED = true;          ///< Emits optional underlay.
  using Binding = typename State::Binding;       ///< Bound pipeline.
  using FrameState = typename State::FrameState; ///< Current frame.

  /** @brief Lightweight handle to the store-cached prepared knotwork recipe. */
  struct Prepared {
    const Pattern::SphereKnotwork::Prepared *view =
        nullptr; ///< Store-owned prepared recipe.
  };

  /** @brief Whether the provider supplies the canonical knotwork recipe.
   * @tparam CandidateBinding Binding being checked. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      Detail::ParamsProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { frame.source_store != nullptr } -> std::convertible_to<bool>;
        static_cast<const SphereKnotworkStore *>(frame.source_store)
            ->prepare(State::params(frame));
      };

  /** @brief Resolves the column's cached knotwork controls from the source store.
   * @param frame Current frame.
   * @return Borrowed handle to the store-owned prepared recipe. */
  static Prepared prepare(const FrameState &frame) {
    HS_CHECK(frame.source_store != nullptr,
             "spherical knotwork: missing source store");
    return {&static_cast<const SphereKnotworkStore *>(frame.source_store)
                 ->prepare(State::params(frame))};
  }

  /** @brief Binds distances for a fragment-consuming pipeline.
   * @param frame Stored source parameters.
   * @param prepared Borrowed geometry.
   * @return Corresponding loop metrics. */
  static const auto &prepare_metrics(const FrameState &frame,
                                     const Prepared &prepared) {
    const auto *store =
        static_cast<const SphereKnotworkStore *>(frame.source_store);
    return static_cast<const StrandKnotworkStore *>(store)->metrics.prepare(
        *prepared.view);
  }

  /** @brief Evaluates the adjacent material on each visible hit.
   * @tparam Material Per-hit transfer.
   * @param input Sphere position and path length.
   * @param prepared Borrowed geometry.
   * @param metrics Matching prepared distances.
   * @param material Bound transfer.
   * @param palette Adjacent generated palette, if present.
   * @return Shaded layers. */
  template <typename Material>
  static LayeredFieldSample
  sample_fragments(const SphereSample &input, const Prepared &prepared,
                   const void *metrics, Material material,
                   const Color::GeneratedPaletteState *palette = nullptr) {
    return sample_strands(
        input, *prepared.view,
        static_cast<const Pattern::SphereKnotwork::Metrics *>(metrics),
        material, palette);
  }

  /** @brief Samples the knotwork field value and alpha coverage.
   * @param input Sphere direction and carried path length.
   * @param frame Current frame.
   * @param prepared Borrowed handle to the store-owned knotwork recipe.
   * @return Field sample with inward-faded coverage. */
  static LayeredFieldSample sample(const SphereSample &input,
                                   const FrameState &frame,
                                   const Prepared &prepared) {
    (void)frame;
    const auto sampled = Pattern::SphereKnotwork::sample(
        Pattern::SphereDirection::from_unit(input.dir), *prepared.view);
    return ribbon_layers(input, sampled);
  }
};

} // namespace Source

} // namespace Pullback
