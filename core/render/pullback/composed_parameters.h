/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <span>
#include <string_view>
#include <type_traits>
#include "core/render/pullback/composed_providers.h"
#include "core/render/pullback/spatial_walk.h"

/** @file composed_parameters.h
 * @brief Parameter-kind enums, uses_* predicates, interpolation, range
 * validation and runtime storage for composed effects.
 */

namespace Pullback {

/**
 * @brief Interpolates one parameter family across a preset transition.
 * @details Driven by the family's field table; each field moves on the curve
 * its descriptor names. Modulation interpolates within a topology and takes
 * the target immediately when topology changes; other untabled members snap
 * to @p b once progress reaches 1.
 * @param a Value at progress 0.
 * @param b Value at progress 1.
 * @param t Progress fraction.
 * @return The interpolated family.
 */
template <Pullback::HasFields T>
inline T interpolate(const T &a, const T &b, float t) {
  T out = Pullback::Fields::interpolate(a, b, t);
  if constexpr (requires { out.modulation; })
    out.modulation = Modulation::interpolate(a.modulation, b.modulation, t);
  return out;
}

/** @brief Interpolates signed field angles while retaining potential topology.
 * @param a Outgoing field controls.
 * @param b Incoming field controls.
 * @param t Transition progress.
 * @return Interpolated controls in the signed angle domain. */
inline PotentialParams interpolate(const PotentialParams &a,
                                   const PotentialParams &b, float t) {
  PotentialParams out = Fields::interpolate(a, b, t);
  PotentialParams::sample_extra(out, a, b, t);
  return out;
}

/** @brief Writes one interpolated parameter family, allowing either endpoint to alias the result.
 * @param result Destination parameter family.
 * @param from Outgoing parameters.
 * @param to Incoming parameters.
 * @param progress Incoming endpoint weight. */
template <HasFields Family>
inline void sample_parameter_family(Family &result, const Family &from,
                                    const Family &to, float progress) {
  result = interpolate(from, to, progress);
}

/** @brief Writes a nested modulation recipe without copying its containing family.
 * @param result Destination modulation recipe.
 * @param from Outgoing recipe.
 * @param to Incoming recipe.
 * @param progress Incoming endpoint weight. */
HS_SIZE_FLASH_MEMBER inline void
sample_modulation_controls(Modulation::Config &result,
                           const Modulation::Config &from,
                           const Modulation::Config &to, float progress) {
  result = Modulation::interpolate(from, to, progress);
}

/** @brief Samples the controls inside a typed modulation family.
 * @param result Destination modulation family.
 * @param from Outgoing family.
 * @param to Incoming family.
 * @param progress Incoming endpoint weight. */
template <Pattern::SourceKind Source, Pattern::Evaluation Evaluation,
          bool Dynamic, bool Path>
inline void sample_parameter_family(
    Modulation::Params<Source, Evaluation, Dynamic, Path> &result,
    const Modulation::Params<Source, Evaluation, Dynamic, Path> &from,
    const Modulation::Params<Source, Evaluation, Dynamic, Path> &to,
    float progress) {
  sample_modulation_controls(result.modulation, from.modulation, to.modulation,
                             progress);
}

/**
 * @brief Writes interpolated parameter families into existing storage.
 * @tparam Resources Parameter resources.
 * @param out Destination parameter set; may alias either endpoint.
 * @param from Parameters at progress 0.
 * @param to Parameters at progress 1.
 * @param progress Progress fraction, already eased by the caller.
 */
template <typename... Resources>
inline void interpolate_into(
    ComposedDetail::ParameterSet<ComposedDetail::ResourceList<Resources...>>
        &out,
    const ComposedDetail::ParameterSet<
        ComposedDetail::ResourceList<Resources...>> &from,
    const ComposedDetail::ParameterSet<
        ComposedDetail::ResourceList<Resources...>> &to,
    float progress) {
  (sample_parameter_family(out.template get<Resources::KEY>(),
                           from.template get<Resources::KEY>(),
                           to.template get<Resources::KEY>(), progress),
   ...);
}

/** @brief Interpolates a parameter set family by family.
 * @tparam Resources Parameter resources.
 * @param from Outgoing parameters.
 * @param to Incoming parameters.
 * @param progress Eased transition progress.
 * @return Interpolated parameter set. */
template <typename... Resources>
inline ComposedDetail::ParameterSet<ComposedDetail::ResourceList<Resources...>>
interpolate(const ComposedDetail::ParameterSet<
                ComposedDetail::ResourceList<Resources...>> &from,
            const ComposedDetail::ParameterSet<
                ComposedDetail::ResourceList<Resources...>> &to,
            float progress) {
  ComposedDetail::ParameterSet<ComposedDetail::ResourceList<Resources...>> out;
  interpolate_into(out, from, to, progress);
  return out;
}

/**
 * @brief Whether every field of a parameter family is inside its authored
 *        range.
 * @details Ranges come from the family's field table.
 * @tparam T Parameter family with a field table.
 * @param value Family to check.
 * @return True when every field is in range.
 */
template <Pullback::HasFields T> inline bool valid(const T &value) {
  if constexpr (requires { value.modulation; })
    return Modulation::valid(value.modulation) &&
           T::supports_source(value.modulation.source) &&
           (T::DYNAMIC || value.modulation.evaluation == T::EVALUATION);
  else
    return Pullback::Fields::valid(value);
}

/** @brief Validates ripple controls and scheduler topology.
 * @param value Ripple controls.
 * @return Whether the numeric and topology fields are admitted. */
inline bool valid(const SphereAnimation::BurstRippleParams &value) {
  return Pullback::Fields::valid(value) &&
         value.burst_size < SphereAnimation::RIPPLE_WAVES_PER_BURST &&
         value.random_center <= 1;
}

/** @brief Validates arbitrary-potential controls and harmonic domains.
 * @param value Field controls.
 * @return Whether the controls are admitted. */
inline bool valid(const PotentialParams &value) {
  return Fields::valid(value) && Surface::valid_terms(value);
}

/** @brief Whether a palette mapping is a declared curve.
 * @param mapping Curve to check.
 * @return True for a `Color::PaletteMapping` enumerator. */
inline bool valid_palette_mapping(Color::PaletteMapping mapping) {
  return static_cast<uint8_t>(mapping) <=
         static_cast<uint8_t>(Pullback::Color::PaletteMapping::REVERSE);
}

/** @brief Checks the palette mapping and gap selectors.
 * @param p Color controls.
 * @return Whether all mapping selectors are in range. */
inline bool valid_mapping_selectors(const ColorParams &p) {
  return valid_palette_mapping(p.palette_mapping) &&
         p.mapping_gap_mode < std::size(Color::GAP_MODE_IDS) &&
         p.mapping_gap_profile < std::size(Color::GAP_PROFILE_IDS);
}

/** @brief Validates color controls and selectors.
 * @param p Color family.
 * @return Whether all controls and selector ordinals are valid. */
inline bool valid(const ColorParams &p) {
  return Pullback::Fields::valid(p) && valid_mapping_selectors(p);
}

/** @brief Validates authored source controls and selectors.
 * @param p Authored color family.
 * @return Whether all controls and selector ordinals are valid. */
inline bool valid(const Color::AuthoredColorParams &p) {
  return Fields::valid(p) && valid_mapping_selectors(p) &&
         p.palette_type <=
             static_cast<uint8_t>(AuthoredPaletteType::MUTATING) &&
         p.phase_motion < std::size(Color::PHASE_MOTION_IDS) &&
         p.palette_mode < std::size(Color::PALETTE_MODE_IDS) &&
         p.palette_harmony <= static_cast<uint8_t>(PaletteHarmony::SQUARE) &&
         p.palette_lightness_curve <= static_cast<uint8_t>(AxisCurve::CUP) &&
         p.palette_name < std::size(AUTHORED_PALETTE_NAME_IDS) &&
         p.palette_name_b < std::size(AUTHORED_PALETTE_NAME_IDS) &&
         static_cast<size_t>(p.brightness_envelope) <
             std::size(Color::BRIGHTNESS_ENVELOPE_IDS);
}

/// Warning for a refused color family.
inline constexpr const char *INVALID_COLOR_CONFIGURATION =
    "invalid color configuration";

/** @brief Warning naming why a family is refused.
 * @details Modulation families report `Modulation::INVALID_CONFIGURATION`,
 * color families `INVALID_COLOR_CONFIGURATION`, families declaring a
 * `RANGE_WARNING` that warning, and other families
 * `Surface::FIELD_RANGE_WARNING`.
 * @tparam Family Parameter family.
 * @param family Family to check.
 * @return Null when `valid(family)`, otherwise the family's warning. */
template <typename Family> inline const char *refusal(const Family &family) {
  if (valid(family))
    return nullptr;
  if constexpr (requires { family.modulation; })
    return Modulation::INVALID_CONFIGURATION;
  else if constexpr (std::is_base_of_v<ColorParams, Family>)
    return INVALID_COLOR_CONFIGURATION;
  else if constexpr (requires { Family::RANGE_WARNING; })
    return Family::RANGE_WARNING;
  else
    return Surface::FIELD_RANGE_WARNING;
}

/**
 * @brief Whether every family of a parameter set is in range.
 * @tparam Resources The set's parameter resources.
 * @param params Parameter set to check.
 * @return True only when every declared instance passes.
 */
template <typename... Resources>
inline bool valid(const ComposedDetail::ParameterSet<
                  ComposedDetail::ResourceList<Resources...>> &params) {
  bool result = true;
  params.visit([&]<typename Resource>(const auto &family) {
    result = valid(family) && result;
  });
  return result;
}

/** @brief Hue-rotation LUT storage; empty when the effect never rotates hue. */
template <bool Enabled> struct OptionalHueRotationLut {};
/** @brief Persistent dodecahedral matrices, empty when disabled.
 * @tparam Enabled Whether reflection matrices are owned. */
template <bool Enabled> struct OptionalDodecahedralMatrices {};
/** @brief Persistent face classifiers, empty when disabled.
 * @tparam Enabled Whether classifier maps are owned. */
template <bool Enabled> struct OptionalDodecahedralFaces {};
/** @brief Immutable cube-face classifiers owned by one effect instance. */
template <> struct OptionalDodecahedralFaces<true> {
  std::array<uint8_t, 6 * lenses::DodecahedralTable::FACE_STEPS *
                          lenses::DodecahedralTable::FACE_STEPS>
      dodecahedral_faces; ///< Face-major exact classifier bytes.
};
/** @brief Immutable reflection matrices owned by one effect instance. */
template <> struct OptionalDodecahedralMatrices<true> {
  std::array<lenses::DodecahedralTable::Matrix,
             lenses::DodecahedralTable::GROUP.count>
      dodecahedral_matrices; ///< Exact copy of the canonical group matrices.
};
/** @brief Interval base storage, empty unless the spec opts in.
 * @tparam Enabled Whether the effect owns palette base caches.
 * @tparam Values Palette-coordinate nodes per cached time row. */
template <bool Enabled, int Values = 64> struct OptionalPaletteLabLut {};
/** @brief Final hue-cache storage, empty unless the spec opts in.
 * @tparam Enabled Whether interval RGB caches are owned.
 * @tparam MidpointOnly Whether only one qualified time row is stored. */
template <bool Enabled, bool MidpointOnly = false>
struct OptionalPaletteRgbLut {};
/** @brief Retained and current final hue tables. */
template <bool MidpointOnly> struct OptionalPaletteRgbLut<true, MidpointOnly> {
  std::array<PaletteRgbHueLutImpl<MidpointOnly>, 2>
      palette_rgb_luts; ///< Ping-pong interval tables.
};
/** @brief Ping-pong interval bases retained across consecutive frames. */
template <int Values> struct OptionalPaletteLabLut<true, Values> {
  std::array<PaletteLabLutStorage<Values>, 2>
      palette_lab_luts;         ///< Previous and current bases.
  uint8_t palette_lab_slot = 0; ///< Most recently baked base.
};
/** @brief Enabled hue-rotation LUT storage. */
template <> struct OptionalHueRotationLut<true> {
  /// Palette colours by palette coordinate and hue-rotation step.
  std::array<Pixel, Pullback::Color::HueRotationLutView::SIZE> hue_rotation_lut;
  /** Palette bake the resident table was built from; 0 matches no bake,
      forcing the first build. */
  uint32_t hue_rotation_lut_bake = 0;
  HueRotationGamutMask hue_rotation_gamut; ///< Resident hue table cell flags.

  /** @brief Rebakes the hue table when its palette generation changes.
   * @param palette Base palette for the hue table.
   * @param generation Identity of the palette bake. */
  HS_SIZE_FLASH_MEMBER void
  refresh_hue_rotation_lut(const BakedPalette &palette, uint32_t generation) {
    if (hue_rotation_lut_bake != generation) {
      Color::prepare_hue_rotation_lut(
          std::span<Pixel, Color::HueRotationLutView::SIZE>(hue_rotation_lut),
          palette, &hue_rotation_gamut);
      hue_rotation_lut_bake = generation;
    }
  }
};

/** @brief Projection-walk noise storage; empty when disabled. */
template <bool Enabled> struct ProjectionWalkNoise {};
/** @brief Enabled projection-walk noise storage. */
template <> struct ProjectionWalkNoise<true> {
  FastNoiseLite projection_walk_noise; ///< Noise driving the projection walk.
};

/** @brief Shared outer-camera noise storage; empty when unused. */
template <bool Enabled> struct OuterCameraNoise {};
/// Noise storage for an enabled outer camera.
template <> struct OuterCameraNoise<true> {
  FastNoiseLite outer_walk_noise; ///< Noise driving the camera walk.
};

/** @brief Accumulates Y spin modulo one turn.
 * @param spin Current spin in radians.
 * @param rate Radians per frame.
 * @return Updated spin. */
HS_O3_FN HS_HOT_INLINE inline float advance_frame_spin(float spin, float rate) {
  return fmodf(spin + rate, math::TWO_PI_F);
}

/** @brief Accumulates a fraction of the current walk step.
 * @param current Current walk orientation.
 * @param previous Previous walk orientation, updated to @p current.
 * @param fraction Fraction of the walk delta absorbed.
 * @param wander Accumulated walk deltas.
 * @return Updated wander rotation. */
HS_O3_FN HS_HOT_INLINE inline math::Quaternion
absorb_wander_step(const math::Quaternion &current, math::Quaternion &previous,
                   float fraction, const math::Quaternion &wander) {
  const math::Quaternion delta = current * previous.conjugate();
  previous = current;
  return math::absorb_rotation_delta(delta.normalized(), fraction, wander);
}

/** @brief Shared outer-camera clocks; empty when unused. */
template <bool Enabled> struct OuterCameraState {
  /// Inverse outer-camera orientation.
  /// @return Identity rotation.
  math::Quaternion camera_conjugate() const { return {}; }
};
/// Clocks and orientation for an enabled outer camera.
template <> struct OuterCameraState<true> {
  math::Orientation<> outer_walk;       ///< Random-walk orientation.
  math::Quaternion outer_walk_previous; ///< Previous walk orientation.
  math::Quaternion outer_wander;        ///< Accumulated scaled walk deltas.
  math::Quaternion outer_conjugate; ///< Inverse spin-times-wander orientation.
  float camera_spin = 0.0f;         ///< Accumulated Y spin, radians.

  /// Inverse outer-camera orientation.
  /// @return Conjugate of the accumulated spin and wander.
  math::Quaternion camera_conjugate() const { return outer_conjugate; }

  /** @brief Absorbs the walk's frame delta and rebuilds the inverse camera.
   * @tparam Spin Whether the camera spins about Y.
   * @param wander Fraction of the walk delta absorbed. */
  template <bool Spin> HS_FLASH_MEMBER void update_camera_frame(float wander) {
    outer_wander = absorb_wander_step(outer_walk.get(), outer_walk_previous,
                                      wander, outer_wander);
    if constexpr (Spin)
      outer_conjugate =
          SphereAnimation::spin_wander_conjugate(camera_spin, outer_wander);
    else
      outer_conjugate = outer_wander.conjugate();
  }
};

/** @brief Persistent projection-walk state; empty when disabled. */
template <bool Enabled> struct ProjectionWalkState {
  /** @brief Inverse projection frame rotation.
      @return The identity: a static projection never rotates. */
  math::Quaternion frame_conjugate() const { return math::Quaternion(); }
};
/** @brief Enabled projection-walk state. */
template <> struct ProjectionWalkState<true> {
  math::Orientation<> projection_walk; ///< Random-walk orientation.
  /** Walk orientation at the previous frame, for the per-frame delta. */
  math::Quaternion projection_walk_previous;
  /** Accumulated walk deltas, each scaled by the wander parameter. */
  math::Quaternion projection_wander;
  /** Inverse of spin * frame base * `projection_wander`. */
  math::Quaternion projection_conjugate;
  float projection_spin = 0.0f; ///< Spin about Y, radians, |value| < 2 pi.

  /** @brief Inverse projection frame rotation.
      @return `projection_conjugate`. */
  math::Quaternion frame_conjugate() const { return projection_conjugate; }

  /** @brief Absorbs the walk's frame delta and rebuilds the inverse frame.
   * @param wander Fraction of the walk delta absorbed.
   * @param tilted Whether the frame spins on projection_frame_base(true). */
  HS_FLASH_MEMBER void update_projection_frame(float wander, bool tilted) {
    projection_wander =
        absorb_wander_step(projection_walk.get(), projection_walk_previous,
                           wander, projection_wander);
    projection_conjugate = (math::make_rotation(math::Y_AXIS, projection_spin) *
                            projection_frame_base(tilted) * projection_wander)
                               .conjugate();
  }
};

/** @brief Sphere-to-plane projection of a composed effect's Stage::Project. */
enum class ProjectionKind : uint8_t {
  STEREOGRAPHIC,      ///< Stereographic plane.
  GNOMONIC_FOLDED,    ///< Gnomonic plane with both hemispheres folded together.
  EQUIRECTANGULAR,    ///< Longitude/latitude plane.
  FOLDED_SINUSOIDAL,  ///< Sinusoidal plane with folded lobes.
  PEIRCE_SQUARE_FAST, ///< Approximate Peirce quincuncial square.
  PEIRCE,             ///< Peirce quincuncial plane in a selectable layout.
  BONNE,              ///< Bonne pseudoconic plane.
  AIROCEAN,           ///< Airocean (Dymaxion) icosahedral net.
  GNOMONIC,           ///< Gnomonic plane over a selectable hemisphere.
  TETRAHEDRAL,        ///< Tetrahedron face atlas.
  CUBIC,              ///< Cube face atlas.
  OCTAHEDRAL,         ///< Octahedron face atlas.
  DODECAHEDRAL,       ///< Dodecahedron face atlas.
  ICOSAHEDRAL,        ///< Icosahedron face atlas.
  CUBED_SPHERE,       ///< Equiangular cubed-sphere unit square.
  NONE                ///< No projection stage.
};

/** @brief Whether a projection is a polyhedral atlas.
 * @param projection Projection kind.
 * @return Whether the kind tiles the faces of a Platonic solid. */
constexpr bool is_polyhedral_atlas(ProjectionKind projection) {
  return projection == ProjectionKind::TETRAHEDRAL ||
         projection == ProjectionKind::CUBIC ||
         projection == ProjectionKind::OCTAHEDRAL ||
         projection == ProjectionKind::DODECAHEDRAL ||
         projection == ProjectionKind::ICOSAHEDRAL;
}

/** @brief Whether a projection reads the central meridian.
 * @param projection Projection kind.
 * @return Whether meridian controls affect the selected kernel. */
constexpr bool uses_central_meridian(ProjectionKind projection) {
  return projection == ProjectionKind::EQUIRECTANGULAR ||
         projection == ProjectionKind::FOLDED_SINUSOIDAL ||
         projection == ProjectionKind::PEIRCE ||
         projection == ProjectionKind::BONNE ||
         projection == ProjectionKind::AIROCEAN ||
         projection == ProjectionKind::CUBED_SPHERE ||
         is_polyhedral_atlas(projection);
}

/** @brief Whether a projection reads singularity attenuation.
 * @param projection Projection kind.
 * @return Whether singularity controls affect the selected kernel. */
constexpr bool uses_singularity_fade(ProjectionKind projection) {
  return projection == ProjectionKind::STEREOGRAPHIC ||
         projection == ProjectionKind::GNOMONIC_FOLDED ||
         projection == ProjectionKind::GNOMONIC ||
         projection == ProjectionKind::PEIRCE ||
         projection == ProjectionKind::EQUIRECTANGULAR ||
         projection == ProjectionKind::PEIRCE_SQUARE_FAST;
}

/** @brief Whether a projection reads the coordinate scale.
 * @param projection Projection kind.
 * @return Whether the scale control affects the selected kernel. */
constexpr bool uses_coordinate_scale(ProjectionKind projection) {
  return projection == ProjectionKind::PEIRCE ||
         projection == ProjectionKind::PEIRCE_SQUARE_FAST ||
         projection == ProjectionKind::BONNE ||
         projection == ProjectionKind::AIROCEAN ||
         projection == ProjectionKind::CUBED_SPHERE ||
         is_polyhedral_atlas(projection);
}

/** @brief Optional transfer curve an effect's material stage composes. */
enum class TransferKind : uint8_t {
  NONE,               ///< No transfer curve.
  ISO_CONTOUR,        ///< Band around an iso-level of the field.
  RIDGE,              ///< Bell peaking at mid-value.
  SMOOTH_BANDS,       ///< Cosine bands.
  FRAGMENT_COORDINATE ///< Fragment register read.
};

/** @brief Optional value-dependent coverage stage after sampling. */
enum class FieldCoverageKind : uint8_t {
  NONE,        ///< No coverage stage.
  VALUE_CUTOUT ///< Coverage cut out by the sampled value.
};

/** @brief Extended controls for atlas and selectable-hemisphere projections. */
struct AtlasProjectionParams : ProjectionParams {
  constexpr bool operator==(const AtlasProjectionParams &) const = default;

  float coordinate_scale = 1.0f;               ///< Plane coordinate scale.
  float layout_scroll = 0.0f;                  ///< Peirce strip translation.
  float standard_parallel = math::PI_F / 4.0f; ///< Bonne reference latitude.
  float area_correction = 0.0f; ///< Polyhedral atlas blend toward equal area.
  uint8_t layout = 1;           ///< Peirce, Airocean or cubed-sphere layout.
  uint8_t hemisphere = 0;       ///< Gnomonic or Bonne hemisphere.
  uint8_t frame = static_cast<uint8_t>(
      ProjectionFrame::SPIN_WANDER); ///< ProjectionFrame topology value.
  /// Projection fields and atlas-specific controls.
  static constexpr auto FIELDS = concat_fields<AtlasProjectionParams>(
      ProjectionParams::FIELDS,
      std::array{
          Field<AtlasProjectionParams>{
              "coordinate-scale", &AtlasProjectionParams::coordinate_scale,
              "Coordinate Scale", 0.25f, 4.0f, FieldCurve::LOG_POSITIVE,
              FieldGate::COORDINATE_SCALE},
          Field<AtlasProjectionParams>{
              "layout-scroll", &AtlasProjectionParams::layout_scroll,
              "Layout Scroll", -1.0f, 1.0f, FieldCurve::LERP,
              FieldGate::LAYOUT_SCROLL},
          Field<AtlasProjectionParams>{
              "standard-parallel", &AtlasProjectionParams::standard_parallel,
              "Standard Parallel", 0.0f, math::PI_F / 2.0f, FieldCurve::LERP,
              FieldGate::STANDARD_PARALLEL},
          Field<AtlasProjectionParams>{
              "area-correction", &AtlasProjectionParams::area_correction,
              "Area Correction", 0.0f, 1.0f, FieldCurve::LERP,
              FieldGate::AREA_CORRECTION}});
  /// Catalog ids of the atlas layouts.
  static constexpr auto &LAYOUT_IDS = Projection::PEIRCE_LAYOUT_IDS;
  /// Catalog ids of the hemisphere modes.
  static constexpr auto &HEMISPHERE_IDS = Projection::GNOMONIC_HEMISPHERE_IDS;
  /// Frame, layout and hemisphere selectors.
  static constexpr auto TOPOLOGY = std::array{
      TopologyField<AtlasProjectionParams>{
          "frame", &AtlasProjectionParams::frame, PROJECTION_FRAME_IDS,
          static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER)},
      TopologyField<AtlasProjectionParams>{
          "layout", &AtlasProjectionParams::layout, LAYOUT_IDS, 1},
      TopologyField<AtlasProjectionParams>{
          "hemisphere", &AtlasProjectionParams::hemisphere, HEMISPHERE_IDS, 0}};
};

/** @brief Checks whether projection topology permits motion.
 * @tparam Params Keyed parameter set.
 * @param params Authored controls.
 * @return False for an identity projection frame. */
template <typename Params>
constexpr bool projection_frame_active(const Params &params) {
  if constexpr (requires { params.template get<"projection">().frame; })
    return params.template get<"projection">().frame !=
           static_cast<uint8_t>(ProjectionFrame::IDENTITY);
  return true;
}

/** @brief Checks whether projection poses share a frame.
 * @tparam Params Keyed parameter set.
 * @param a Outgoing controls.
 * @param b Incoming controls.
 * @return True for a fixed frame or equal frame selectors. */
template <typename Params>
constexpr bool same_projection_frame(const Params &a, const Params &b) {
  if constexpr (requires { a.template get<"projection">().frame; })
    return a.template get<"projection">().frame ==
           b.template get<"projection">().frame;
  return true;
}

/** @brief Selects topology options for a composed projection field.
 * @param kind Composed projection kind.
 * @param field Topology field identifier.
 * @param options Default topology options.
 * @return Options for this projection kind and field. */
constexpr std::span<const char *const>
projection_topology_options(ProjectionKind kind, std::string_view field,
                            std::span<const char *const> options) {
  if (kind == ProjectionKind::BONNE && field == "hemisphere")
    return Projection::BONNE_HEMISPHERE_IDS;
  if (kind == ProjectionKind::AIROCEAN && field == "layout")
    return Projection::AIROCEAN_LAYOUT_IDS;
  if (kind == ProjectionKind::CUBED_SPHERE && field == "layout")
    return Projection::CUBED_SPHERE_LAYOUT_IDS;
  return options;
}

/** @brief Checks topology fields with projection-specific option counts.
 * @param kind Composed projection kind.
 * @param params Projection controls.
 * @return Whether the kind-specific selectors are in range. */
constexpr bool valid_projection_topology(ProjectionKind kind,
                                         const AtlasProjectionParams &params) {
  return (kind != ProjectionKind::BONNE ||
          params.hemisphere < std::size(Projection::BONNE_HEMISPHERE_IDS)) &&
         (kind != ProjectionKind::AIROCEAN ||
          params.layout < std::size(Projection::AIROCEAN_LAYOUT_IDS)) &&
         (kind != ProjectionKind::CUBED_SPHERE ||
          params.layout < std::size(Projection::CUBED_SPHERE_LAYOUT_IDS));
}

} // namespace Pullback
