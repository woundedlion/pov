/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/math/cube_projection.h"
#include "core/math/math_constants.h"
#include "core/math/polyhedral_atlas.h"
#include "core/math/projections.h"
#include "core/mesh/solid_tables.h"
#include "core/pattern/polyhedron_quad_grid.h"
#include "core/render/pullback/contract.h"
#include "core/render/pullback/fields.h"

/**
 * @file projection.h
 * @brief Sphere-to-plane projection policies.
 */

namespace Pullback {

/** @brief Base orientation that a projection frame's spin and wander
    compose onto.
    @param tilted Whether the frame is the tilted spin-wander frame.
    @return The quarter-turn about X taking -Z onto -Y when @p tilted, which
    puts the chart pole on the sphere's -Z axis; otherwise the identity. */
inline math::Quaternion projection_frame_base(bool tilted) {
  return tilted ? math::make_rotation(math::Vector(0, 0, -1),
                                      math::Vector(0, -1, 0))
                : math::Quaternion();
}

/** @brief Projection orientation policy. */
enum class ProjectionFrame : uint8_t {
  IDENTITY,          ///< Fixed identity frame.
  SPIN_WANDER,       ///< Spin and wander on the identity base.
  SPIN_WANDER_TILTED ///< Spin and wander on the tilted base.
};

/** @brief Frame topology values, in ProjectionFrame order. */
inline constexpr const char *PROJECTION_FRAME_IDS[] = {
    "identity", "spin-wander", "spin-wander-tilted"};
static_assert(std::size(PROJECTION_FRAME_IDS) ==
              static_cast<size_t>(ProjectionFrame::SPIN_WANDER_TILTED) + 1);

namespace Projection {

/** @brief Versioned catalog ids of the projection operators. */
namespace OperatorId {
/// Stereographic projection.
inline constexpr const char *STEREOGRAPHIC = "project.stereographic.v2";
/// Gnomonic projection.
inline constexpr const char *GNOMONIC = "project.gnomonic.v2";
/// Equirectangular projection.
inline constexpr const char *EQUIRECTANGULAR = "project.equirectangular.v2";
/// Folded sinusoidal projection.
inline constexpr const char *FOLDED_SINUSOIDAL = "project.folded-sinusoidal.v2";
/// Fast Peirce square projection.
inline constexpr const char *PEIRCE_SQUARE_FAST =
    "project.peirce-square-fast.v3";
/// Peirce quincuncial projection.
inline constexpr const char *PEIRCE = "project.peirce.v3";
/// Bonne projection.
inline constexpr const char *BONNE = "project.bonne.v3";
/// Airocean projection.
inline constexpr const char *AIROCEAN = "project.airocean.v3";
/// Tetrahedral projection.
inline constexpr const char *TETRAHEDRAL = "project.tetrahedral.v1";
/// Cubic projection.
inline constexpr const char *CUBIC = "project.cubic.v1";
/// Octahedral projection.
inline constexpr const char *OCTAHEDRAL = "project.octahedral.v1";
/// Dodecahedral projection.
inline constexpr const char *DODECAHEDRAL = "project.dodecahedral.v1";
/// Icosahedral projection.
inline constexpr const char *ICOSAHEDRAL = "project.icosahedral.v1";
/// Cubed sphere projection.
inline constexpr const char *CUBED_SPHERE = "project.cubed-sphere.v1";
} // namespace OperatorId

/** @brief Gnomonic hemisphere selection; MIRRORED reflects y < 0 across
    the equator, while FOLDED overlays antipodes. */
enum class GnomonicHemisphere : uint8_t { FOLDED, FRONT, BACK, MIRRORED };

/** @brief Bonne hemisphere catalog values. */
inline constexpr const char *BONNE_HEMISPHERE_IDS[] = {"north", "south"};

/** @brief Airocean layout catalog values. */
inline constexpr const char *AIROCEAN_LAYOUT_IDS[] = {"vertical", "horizontal"};

/** @brief Equiangular cubed-sphere face layout mode. */
enum class CubedSphereLayout : uint8_t { UNFOLDED, FOLDED };

/** @brief Checks for the folded cubed-sphere layout.
 * @param layout Cubed-sphere layout ordinal.
 * @return True for folded faces. */
constexpr bool is_folded_cube(uint8_t layout) {
  return layout == static_cast<uint8_t>(CubedSphereLayout::FOLDED);
}

/** @brief Cubed-sphere layout catalog values in CubedSphereLayout order. */
inline constexpr const char *CUBED_SPHERE_LAYOUT_IDS[] = {"unfolded", "folded"};
static_assert(std::size(CUBED_SPHERE_LAYOUT_IDS) ==
              static_cast<size_t>(CubedSphereLayout::FOLDED) + 1);

/** @brief Hemisphere catalog values in GnomonicHemisphere order. */
inline constexpr const char *GNOMONIC_HEMISPHERE_IDS[] = {"folded", "front",
                                                          "back", "mirrored"};
static_assert(std::size(GNOMONIC_HEMISPHERE_IDS) ==
              static_cast<size_t>(GnomonicHemisphere::MIRRORED) + 1);

/** @brief Layout catalog values in projections::PeirceLayout order. */
inline constexpr const char *PEIRCE_LAYOUT_IDS[] = {"diamond", "square",
                                                    "horizontal", "vertical"};
static_assert(std::size(PEIRCE_LAYOUT_IDS) ==
              static_cast<size_t>(projections::PeirceLayout::VERTICAL) + 1);

/** @brief Projection and camera parameters. */
struct ProjectionParams {
  constexpr bool operator==(const ProjectionParams &) const = default;

  float singularity_fade = 1.0f; /**< Sharpness of the singularity attenuation:
                                      1 fades to the regular locus; 20 confines
                                      the fade to a narrow cap. */
  float spin_rate = 0.0f; /**< Per-frame spin of the projection frame about Y;
                                only read under `ANIMATED_PROJECTION`. */
  float wander = 0.0f;    /**< Fraction of the projection random-walk delta
                                absorbed each frame. */
  float camera_wander = 0.0f;    /**< Same, for the outer camera random walk. */
  float central_meridian = 0.0f; /**< Central meridian handed to projections
                                      that take one, in radians. */

  /** @brief Per-parameter id, member, label, range, curve and gate. */
  static constexpr auto FIELDS = std::array{
      Field<ProjectionParams>{"singularity-fade",
                              &ProjectionParams::singularity_fade,
                              "Singularity Fade", 1.0f, 20.0f, FieldCurve::LERP,
                              FieldGate::SINGULARITY_FADE},
      Field<ProjectionParams>{"projection-spin-speed",
                              &ProjectionParams::spin_rate,
                              "Projection Spin Speed", 0.0f, 0.05f,
                              FieldCurve::LERP, FieldGate::ANIMATED_PROJECTION},
      Field<ProjectionParams>{"projection-wander", &ProjectionParams::wander,
                              "Projection Wander", 0.0f, 1.0f, FieldCurve::LERP,
                              FieldGate::ANIMATED_PROJECTION},
      Field<ProjectionParams>{"camera-wander", &ProjectionParams::camera_wander,
                              "Camera Wander", 0.0f, 1.0f, FieldCurve::LERP,
                              FieldGate::OUTER_CAMERA},
      Field<ProjectionParams>{
          "central-meridian", &ProjectionParams::central_meridian,
          "Central Meridian", 0.0f, math::TWO_PI_F,
          FieldCurve::SHORTEST_PERIODIC, FieldGate::CENTRAL_MERIDIAN},
  };
};
static_assert(field_ids_unique<ProjectionParams>());
static_assert(field_defaults_in_range<ProjectionParams>());

/** @brief `ProjectionProvenance::flags` bit set on folded sinusoidal and
 * folded cubed-sphere samples. Other kernels assign their own per-point flags.
 * @details `projections::ProjectionTrait::FOLDED` identifies folded projections. */
inline constexpr uint8_t FOLDED_FLAG = 1U << 0;
/** Render-space divisor floor that caps gnomonic coordinates near 1000. */
inline constexpr float GNOMONIC_AXIS_EPS = 1e-3f;

/**
 * @brief Rational singularity weight f^2 r / (f^2 r + s), with r and s the
 *        squared distances and f the fade sharpness floored at 1e-3.
 * @param regular_distance_sq Squared-distance term that vanishes at the
 *                            singularity.
 * @param singular_distance_sq Squared-distance term that vanishes at the
 *                             regular locus.
 * @param singularity_fade Attenuation sharpness: 1 reaches the regular locus;
 *                         20 confines the fade to a narrow cap.
 * @return Weight in [0, 1]: 0 at the singularity, 1 on the regular locus.
 */
__attribute__((always_inline)) inline float
singularity_attenuation(float regular_distance_sq, float singular_distance_sq,
                        float singularity_fade) {
  const float pf = singularity_fade > 1e-3f ? singularity_fade : 1e-3f;
  const float scaled_distance_sq = pf * pf * regular_distance_sq;
  return scaled_distance_sq / (scaled_distance_sq + singular_distance_sq);
}

/**
 * @brief Singularity weight of the equirectangular projection, singular at the
 *        y = +-1 poles.
 * @param input Unit direction in the projection frame.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @return Weight in [0, 1]; 0 at the poles.
 */
__attribute__((always_inline)) inline float
equirectangular_weight(const math::Vector &input, float singularity_fade) {
  return singularity_attenuation(input.x * input.x + input.z * input.z,
                                 input.y * input.y, singularity_fade);
}

/**
 * @brief Singularity weight of the Peirce projection, singular at the four
 *        equatorial points midway between the meridian-rotated x and z axes.
 * @param input Unit direction in the projection frame.
 * @param meridian_cos Cosine of the central meridian.
 * @param meridian_sin Sine of the central meridian.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @param folded Also fade toward the |x| = |z| fold diagonals of the y < 0
 *        hemisphere (DIAMOND and SQUARE layouts).
 * @return Weight in [0, 1]; 0 at a singularity.
 */
__attribute__((always_inline)) inline float
peirce_weight(const math::Vector &input, float meridian_cos, float meridian_sin,
              float singularity_fade, bool folded) {
  const auto rotated =
      projections::rotate_to_meridian(input, meridian_cos, meridian_sin);
  const float singular_cosine =
      (fabsf(rotated.z) + fabsf(rotated.x)) * math::INV_SQRT_2;
  float sin_distance_sq = fmaxf(0.0f, 1.0f - singular_cosine * singular_cosine);
  if (folded && input.y < 0.0f) {
    const float fold_sine =
        fabsf(fabsf(rotated.z) - fabsf(rotated.x)) * math::INV_SQRT_2;
    sin_distance_sq = fminf(sin_distance_sq, fold_sine * fold_sine);
  }
  return singularity_attenuation(
      sin_distance_sq, fmaxf(0.0f, 1.0f - sin_distance_sq), singularity_fade);
}

/** @brief `peirce_weight` for the folded (DIAMOND/SQUARE) layouts.
    @param input Unit direction in the projection frame.
    @param central_meridian Central meridian, in radians.
    @param singularity_fade Attenuation sharpness, as in
           `singularity_attenuation`.
    @return Weight in [0, 1]; 0 at a singularity. */
__attribute__((always_inline)) inline float
peirce_folded_weight(const math::Vector &input, float central_meridian,
                     float singularity_fade) {
  return peirce_weight(input, cosf(central_meridian), sinf(central_meridian),
                       singularity_fade, true);
}

/**
 * @brief Stereographic projection, singular at the +Y pole.
 * @param input Unit direction in the projection frame.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @return Plane coordinates and provenance; edge distance is 1 - y.
 */
__attribute__((always_inline)) inline ProjectionResult
stereographic(const math::Vector &input, float singularity_fade) {
  const math::Complex coords = projections::stereo(input);
  return {coords,
          {.region_id = 0,
           .component_id = 0,
           .boundary_flags = static_cast<uint8_t>(ProjectionBoundary::SINGULAR),
           .fade_edge_distance = fmaxf(0.0f, 1.0f - input.y),
           .value_weight = singularity_attenuation(fmaxf(0.0f, 1.0f - input.y),
                                                   fmaxf(0.0f, 1.0f + input.y),
                                                   singularity_fade),
           .flags = 0,
           .traits = projections::projection_traits(
               projections::ProjectionTrait::SINGULAR)}};
}

/**
 * @brief Sinusoidal projection folded about the central meridian.
 * @param input Unit direction in the projection frame.
 * @param central_meridian Fold meridian, in radians.
 * @return Plane coordinates and provenance; `region_id` is 1 on the
 *         negative-longitude half. No edge distance.
 */
#if defined(__EMSCRIPTEN__)
__attribute__((noinline))
#else
__attribute__((always_inline))
#endif
inline ProjectionResult folded_sinusoidal(const math::Vector &input,
                                          float central_meridian) {
  float longitude;
  const math::Complex coords =
      projections::folded_sinusoidal(input, central_meridian, &longitude);
  return {coords,
          {.region_id = static_cast<uint8_t>(longitude < 0.0f),
           .component_id = 0,
           .boundary_flags = 0,
           .fade_edge_distance = projections::NO_EDGE_DISTANCE,
           .value_weight = 1.0f,
           .flags = FOLDED_FLAG,
           .traits = projections::projection_traits(
               projections::ProjectionTrait::FOLDED)}};
}

/**
 * @brief Equirectangular projection cut at the antimeridian.
 * @param input Unit direction in the projection frame.
 * @param central_meridian Longitude at the image centre, in radians.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @return Plane coordinates and provenance; edge distance is pi - |re|.
 */
__attribute__((always_inline)) inline ProjectionResult
equirectangular(const math::Vector &input, float central_meridian,
                float singularity_fade) {
  const math::Complex coords =
      projections::equirectangular(input, central_meridian);
  return {coords,
          {.region_id = 0,
           .component_id = 0,
           .boundary_flags = static_cast<uint8_t>(ProjectionBoundary::CUT),
           .fade_edge_distance = math::PI_F - fabsf(coords.re),
           .value_weight = equirectangular_weight(input, singularity_fade),
           .flags = 0,
           .traits = projections::projection_traits(
               projections::ProjectionTrait::CUT,
               projections::ProjectionTrait::SINGULAR)}};
}

/**
 * @brief Gnomonic projection (x / y, z / y), or (x / |y|, z / |y|) in
 *        mirrored mode, singular on the y = 0 circle.
 * @param input Unit direction in the projection frame; |y| is floored at
 *        `GNOMONIC_AXIS_EPS`.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @param hemisphere Half kept; `domain_coverage` is 0 outside it.
 * @return Plane coordinates and provenance; `region_id` and `component_id`
 *         are 1 for y < 0.
 */
__attribute__((always_inline)) inline ProjectionResult
gnomonic(const math::Vector &input, float singularity_fade,
         GnomonicHemisphere hemisphere) {
  float y = input.y;
  if (fabsf(y) < GNOMONIC_AXIS_EPS)
    y = y < 0.0f ? -GNOMONIC_AXIS_EPS : GNOMONIC_AXIS_EPS;
  if (hemisphere == GnomonicHemisphere::MIRRORED)
    y = fabsf(y);
  const math::Complex coords(input.x / y, input.z / y);
  const bool folded = hemisphere == GnomonicHemisphere::FOLDED ||
                      hemisphere == GnomonicHemisphere::MIRRORED;
  const bool in_domain =
      folded || (hemisphere == GnomonicHemisphere::FRONT ? input.y >= 0.0f
                                                         : input.y < 0.0f);
  return {coords,
          {.region_id = static_cast<uint8_t>(input.y < 0.0f),
           .component_id = static_cast<uint8_t>(input.y < 0.0f),
           .boundary_flags = static_cast<uint8_t>(
               static_cast<uint8_t>(ProjectionBoundary::CUT) |
               static_cast<uint8_t>(ProjectionBoundary::SINGULAR)),
           .fade_edge_distance = fabsf(input.y),
           .value_weight = singularity_attenuation(
               input.y * input.y, input.x * input.x + input.z * input.z,
               singularity_fade),
           .flags = 0,
           .traits = projections::projection_traits(
               projections::ProjectionTrait::CUT,
               projections::ProjectionTrait::SINGULAR,
               folded ? projections::ProjectionTrait::FOLDED
                      : projections::ProjectionTrait::NONE),
           .edge_class = 0,
           .domain_coverage = in_domain ? 1.0f : 0.0f}};
}

/**
 * @brief Wraps a kernel result as a ProjectionResult.
 * @param result Kernel output.
 * @param coordinate_scale Factor applied to the coordinates; its magnitude
 *        scales `fade_edge_distance`.
 * @param value_weight Weight stored in the provenance.
 * @return The scaled result with the kernel's provenance.
 */
__attribute__((always_inline)) inline ProjectionResult
from_kernel(const projections::ProjectionKernelResult &result,
            float coordinate_scale, float value_weight = 1.0f) {
  return {{result.coords.re * coordinate_scale,
           result.coords.im * coordinate_scale},
          {.region_id = result.region_id,
           .component_id = result.component_id,
           .boundary_flags = result.boundary_flags,
           .fade_edge_distance =
               result.fade_edge_distance * fabsf(coordinate_scale),
           .value_weight = value_weight,
           .flags = result.flags,
           .traits = result.traits,
           .edge_class = result.edge_class}};
}

/**
 * @brief Bonne pseudoconical equal-area projection.
 * @param input Unit direction in the projection frame.
 * @param central_meridian Longitude of the image axis, in radians.
 * @param standard_parallel Signed standard parallel, in radians.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @return Plane coordinates and provenance.
 */
__attribute__((always_inline)) inline ProjectionResult
bonne(const math::Vector &input, float central_meridian,
      float standard_parallel, float coordinate_scale) {
  return from_kernel(
      projections::bonne_projection(input, central_meridian, standard_parallel),
      coordinate_scale);
}

/**
 * @brief Peirce quincuncial projection with a precomputed meridian rotation
 * for its singularity weight.
 * @param input Unit direction in the projection frame.
 * @param central_meridian Longitude of the image axis, in radians.
 * @param layout A `projections::PeirceLayout` value.
 * @param layout_scroll Fraction of a period to translate a strip layout by.
 * @param edge_distance_required Measure `fade_edge_distance`; when false it
 *        is `projections::NO_EDGE_DISTANCE` times |@p coordinate_scale|.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @param meridian_cos Cosine of @p central_meridian.
 * @param meridian_sin Sine of @p central_meridian.
 * @return Plane coordinates and provenance.
 */
__attribute__((always_inline)) inline ProjectionResult
peirce(const math::Vector &input, float central_meridian, uint8_t layout,
       float layout_scroll, bool edge_distance_required, float coordinate_scale,
       float singularity_fade, float meridian_cos, float meridian_sin) {
  return from_kernel(
      projections::peirce_projection(
          input, central_meridian,
          static_cast<projections::PeirceLayout>(layout), layout_scroll,
          edge_distance_required),
      coordinate_scale,
      peirce_weight(
          input, meridian_cos, meridian_sin, singularity_fade,
          layout == static_cast<uint8_t>(projections::PeirceLayout::DIAMOND) ||
              layout ==
                  static_cast<uint8_t>(projections::PeirceLayout::SQUARE)));
}

/**
 * @brief Peirce quincuncial projection.
 * @param input Unit direction in the projection frame.
 * @param central_meridian Longitude of the image axis, in radians.
 * @param layout A `projections::PeirceLayout` value.
 * @param layout_scroll Fraction of a period to translate a strip layout by.
 * @param edge_distance_required Measure `fade_edge_distance`; when false it
 *        is `projections::NO_EDGE_DISTANCE` times |@p coordinate_scale|.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @return Plane coordinates and provenance.
 */
__attribute__((always_inline)) inline ProjectionResult
peirce(const math::Vector &input, float central_meridian, uint8_t layout,
       float layout_scroll, bool edge_distance_required, float coordinate_scale,
       float singularity_fade) {
  return peirce(input, central_meridian, layout, layout_scroll,
                edge_distance_required, coordinate_scale, singularity_fade,
                cosf(central_meridian), sinf(central_meridian));
}

/**
 * @brief Approximate square-layout Peirce projection at a zero central
 *        meridian.
 * @param input Unit direction in the projection frame.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @param singularity_fade Attenuation sharpness, as in
 *        `singularity_attenuation`.
 * @return Plane coordinates and provenance.
 */
__attribute__((always_inline)) inline ProjectionResult
peirce_fast_square(const math::Vector &input, float coordinate_scale,
                   float singularity_fade) {
  return from_kernel(projections::peirce_projection_fast_square(input),
                     coordinate_scale,
                     peirce_folded_weight(input, 0.0f, singularity_fade));
}

/** @brief A provider that hands out the projection frame's conjugate
    rotation. */
template <typename State, typename Binding>
concept FrameProvider = Detail::ProviderFor<State, Binding> &&
                        requires(const typename Binding::FrameState &frame) {
                          {
                            State::conjugate(frame)
                          } -> std::same_as<const math::Quaternion &>;
                        };

/** @brief Exact projection base whose frame conjugate is the provider
    @p State's. */
template <typename State>
struct FrameConjugateFromState : ApproximationDefaults {
  /**
   * @brief Rotation taking world directions into the projection frame.
   * @param frame Frame state.
   * @return `State`'s frame conjugate.
   */
  __attribute__((always_inline)) static const math::Quaternion &
  frame_conjugate(const typename State::FrameState &frame) {
    return State::conjugate(frame);
  }
};

/**
 * @brief Airocean icosahedral net.
 * @param input Unit direction in the projection frame.
 * @param central_meridian Longitude of the net's axis, in radians.
 * @param horizontal Turn the finished net a quarter turn.
 * @param edge_distance_required Measure the per-edge cut distances.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @return Plane coordinates and provenance.
 */
__attribute__((always_inline)) inline ProjectionResult
airocean(const math::Vector &input, float central_meridian, bool horizontal,
         bool edge_distance_required, float coordinate_scale) {
  return from_kernel(
      projections::airocean_projection_meridian(
          input, central_meridian, horizontal, edge_distance_required),
      coordinate_scale);
}

/**
 * @brief Airocean icosahedral net with a precomputed meridian rotation.
 * @param input Unit direction in the projection frame.
 * @param horizontal Turn the finished net a quarter turn.
 * @param edge_distance_required Measure the per-edge cut distances.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @param meridian_cos Cosine of the central meridian.
 * @param meridian_sin Sine of the central meridian.
 * @return Plane coordinates and provenance.
 */
__attribute__((always_inline)) inline ProjectionResult
airocean(const math::Vector &input, bool horizontal,
         bool edge_distance_required, float coordinate_scale,
         float meridian_cos, float meridian_sin) {
  return from_kernel(projections::airocean_projection(input, meridian_cos,
                                                      meridian_sin, horizontal,
                                                      edge_distance_required),
                     coordinate_scale);
}

/** @brief Unfolds a polyhedral atlas with a precomputed meridian rotation.
 * @tparam Solid Polyhedron defining the atlas.
 * @param input Unit direction in the projection frame.
 * @param meridian_cos Cosine of the central meridian.
 * @param meridian_sin Sine of the central meridian.
 * @param area_correction Strength of the per-face area correction.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @return Plane coordinates and face provenance. */
template <typename Solid>
__attribute__((always_inline)) inline ProjectionResult
polyhedral_atlas(const math::Vector &input, float meridian_cos,
                 float meridian_sin, float area_correction,
                 float coordinate_scale) {
  return from_kernel(projections::polyhedral_atlas_projection(
                         projections::POLYHEDRAL_ATLAS<Solid>, input,
                         meridian_cos, meridian_sin, area_correction),
                     coordinate_scale);
}

/** @brief Equiangular quad-solid projection onto the unit square [0, 1]^2.
 * @param input Unit direction in the projection frame.
 * @param meridian_cos Cosine of the central meridian.
 * @param meridian_sin Sine of the central meridian.
 * @param folded Fold each face into the D4 eighth-triangle for seam-free cuts.
 * @param coordinate_scale Factor applied to the plane coordinates.
 * @param table Cached quad table from Pattern::quad_solid_table(), or null for
 *              the cube fast path.
 * @return Plane coordinates and face provenance. */
__attribute__((always_inline)) inline ProjectionResult
cubed_sphere(const math::Vector &input, float meridian_cos, float meridian_sin,
             bool folded, float coordinate_scale,
             const Pattern::QuadSolidTable *table = nullptr) {
  const auto rotated =
      projections::rotate_to_meridian(input, meridian_cos, meridian_sin);
  const Pattern::QuadFaceSample face =
      Pattern::project_quad_solid_face(rotated, table);
  if (folded) {
    const math::UnitSquarePoint pt = math::fold_unit_square_d4(face.u, face.v);
    return {math::Complex(pt.u * coordinate_scale, pt.v * coordinate_scale),
            {.region_id = face.face,
             .component_id = 0,
             .boundary_flags = 0,
             .fade_edge_distance = projections::NO_EDGE_DISTANCE,
             .value_weight = 1.0f,
             .flags = FOLDED_FLAG,
             .traits = projections::projection_traits(
                 projections::ProjectionTrait::FOLDED)}};
  }
  const float edge_dist =
      fminf(fminf(face.u, 1.0f - face.u), fminf(face.v, 1.0f - face.v));
  return {math::Complex(face.u * coordinate_scale, face.v * coordinate_scale),
          {.region_id = face.face,
           .component_id = 0,
           .boundary_flags =
               projections::projection_boundary(ProjectionBoundary::CUT),
           .fade_edge_distance = fabsf(edge_dist * coordinate_scale),
           .value_weight = 1.0f,
           .flags = 0,
           .traits = projections::projection_traits(
               projections::ProjectionTrait::CUT)}};
}

/** @brief Bonne pseudoconical equal-area projection; `North` picks the sign of
    the standard parallel, and so the hemisphere the cone opens toward.
 * @tparam State Frame-state provider.
 * @tparam North Whether the standard parallel opens north.
 */
template <typename State, bool North>
struct Bonne : FrameConjugateFromState<State> {
  /// `fade_edge_distance` is always measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = true;
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate, central meridian, standard parallel and
   *        coordinate scale.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
        { State::standard_parallel(frame) } -> std::same_as<float>;
        { State::coordinate_scale(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame) {
    const float hemisphere = North ? 1.0f : -1.0f;
    return bonne(input, State::central_meridian(frame),
                 hemisphere * State::standard_parallel(frame),
                 State::coordinate_scale(frame));
  }
};

/** @brief Stereographic projection: conformal, with one singular pole the
    singularity fade attenuates.
 * @tparam State Frame-state provider.
 */
template <typename State>
struct Stereographic : FrameConjugateFromState<State> {
  /// `fade_edge_distance` is always measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = true;
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate and singularity fade.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::singularity_fade(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame) {
    return stereographic(input, State::singularity_fade(frame));
  }
};

/** @brief Sinusoidal projection with the azimuth folded about the central
    meridian: both hemispheres share one image, and there is no singular locus
    to attenuate.
 * @tparam State Frame-state provider.
 */
template <typename State>
struct FoldedSinusoidal : FrameConjugateFromState<State> {
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate and central meridian.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame) {
    return folded_sinusoidal(input, State::central_meridian(frame));
  }
};

/** @brief Equirectangular projection: cut at the antimeridian, with both
    poles attenuated by the singularity fade.
 * @tparam State Frame-state provider.
 */
template <typename State>
struct Equirectangular : FrameConjugateFromState<State> {
  /// `fade_edge_distance` is always measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = true;
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate, central meridian and singularity fade.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
        { State::singularity_fade(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame) {
    return equirectangular(input, State::central_meridian(frame),
                           State::singularity_fade(frame));
  }
  /** @brief Whether the projection rotation leaves finite directions unchanged. */
  struct Prepared {
    bool identity; ///< The rotation's vector part is zero.
  };

  /** @brief Checks the rotation once per prepared frame.
   * @param frame Projection frame.
   * @return Local-frame admission. */
  static Prepared prepare(const FrameState &frame) {
    const auto &v = State::conjugate(frame).v;
    return {v.x == 0.0f && v.y == 0.0f && v.z == 0.0f};
  }

  /** @brief Whether the incoming direction is already projection-local.
   * @param prepared Frame admission.
   * @return True for an identity rotation. */
  static bool in_local_frame(const Prepared &prepared) {
    return prepared.identity;
  }

  /** @brief Projects a direction already in the local frame.
   * @param input Local direction.
   * @param frame Projection controls.
   * @return Plane coordinates and provenance. */
  static ProjectionResult project(const math::Vector &input,
                                  const FrameState &frame, const Prepared &) {
    return project(input, frame);
  }
};

/** @brief Gnomonic projection about the Y axis, singular on the y = 0 great
    circle; `Hemisphere` folds the two halves together or keeps one.
 * @tparam State Frame-state provider.
 * @tparam Hemisphere Hemisphere selection or folding mode.
 */
template <typename State, GnomonicHemisphere Hemisphere>
struct Gnomonic : FrameConjugateFromState<State> {
  /// `fade_edge_distance` is always measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = true;
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate and singularity fade.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::singularity_fade(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame) {
    return gnomonic(input, State::singularity_fade(frame), Hemisphere);
  }
};

/** @brief Central-meridian rotation prepared once per frame. */
struct PreparedMeridian {
  float cosine; ///< Cosine of the central meridian.
  float sine;   ///< Sine of the central meridian.

  /**
   * @brief Prepares the rotation for one central meridian.
   * @param angle Central meridian, in radians.
   * @return Cosine and sine of @p angle.
   */
  static PreparedMeridian from_angle(float angle) {
    return {cosf(angle), sinf(angle)};
  }
};

/** @brief Shared meridian preparation and inline-prepared projection.
 *  @tparam Derived Projection implementing the prepared overload.
 *  @tparam State Central-meridian frame provider. */
template <typename Derived, typename State> struct MeridianPrepared {
  using FrameState = typename State::FrameState; ///< Provider frame state.
  using Prepared = PreparedMeridian;             ///< Cached meridian rotation.
  /** @brief Prepares the frame's meridian rotation.
   *  @param frame Provider frame state.
   *  @return Cached meridian rotation. */
  static Prepared prepare(const FrameState &frame) {
    return Prepared::from_angle(State::central_meridian(frame));
  }
  /** @brief Projects with inline meridian preparation.
   *  @param input Unit direction in the projection frame.
   *  @param frame Provider frame state.
   *  @return Plane coordinates and provenance. */
  static ProjectionResult project(const math::Vector &input,
                                  const FrameState &frame) {
    return Derived::project(input, frame, prepare(frame));
  }
};

/** @brief Peirce quincuncial projection, conformal but for four singularities;
    `Layout` picks diamond, square or strip tiling and `EdgeDistanceRequired`
    makes the kernel compute edge distance unconditionally.
 * @tparam State Frame-state provider.
 * @tparam Layout Diamond, square or strip layout.
 * @tparam EdgeDistanceRequired Whether to measure edge distance.
 */
template <typename State, uint8_t Layout, bool EdgeDistanceRequired>
struct Peirce
    : FrameConjugateFromState<State>,
      MeridianPrepared<Peirce<State, Layout, EdgeDistanceRequired>, State> {
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.
  using Prepared = PreparedMeridian; ///< Per-frame central-meridian rotation.

  using MeridianPrepared<Peirce<State, Layout, EdgeDistanceRequired>,
                         State>::project;

  /// Whether `fade_edge_distance` is measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = EdgeDistanceRequired;

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate, central meridian, layout scroll, coordinate
   *        scale and singularity fade.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
        { State::layout_scroll(frame) } -> std::same_as<float>;
        { State::coordinate_scale(frame) } -> std::same_as<float>;
        { State::singularity_fade(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame,
          const Prepared &prepared) {
    return peirce(input, State::central_meridian(frame), Layout,
                  State::layout_scroll(frame), EdgeDistanceRequired,
                  State::coordinate_scale(frame),
                  State::singularity_fade(frame), prepared.cosine,
                  prepared.sine);
  }
};

/** @brief Approximation bounds of the fast square Peirce path. */
inline constexpr std::array<ApproximationMetric, 3> PEIRCE_FAST_SQUARE_METRICS{{
    {ApproximationDomain::PROJECTED_COORDINATE,
     ApproximationAggregation::MAXIMUM, 1.2e-3f, "plane units"},
    {ApproximationDomain::PROJECTED_EDGE_DISTANCE,
     ApproximationAggregation::MAXIMUM, 2e-4f,
     "radians * abs(coordinate_scale)"},
    {ApproximationDomain::FRAMEBUFFER, ApproximationAggregation::MAXIMUM,
     256.0f, "channel code"},
}};

/** @brief Approximate square-layout Peirce projection; the provider must pin
    the central meridian to zero.
 * @tparam State Frame-state provider.
 */
template <typename State>
struct PeirceFastSquare : FrameConjugateFromState<State> {
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.

  /// `fade_edge_distance` is always measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = true;
  /// Takes the approximate fast-square kernel.
  static constexpr bool APPROXIMATE = true;
  /// Reference the approximation is checked against.
  static constexpr ApproximationOracleId ORACLE =
      ApproximationOracleId::PEIRCE_FAST_SQUARE;
  static constexpr std::array<ApproximationMetric, 3> METRICS =
      PEIRCE_FAST_SQUARE_METRICS; ///< Approximation error bounds.

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate, coordinate scale and singularity fade, and
   *        pins the central meridian to zero.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        requires State::ZERO_CENTRAL_MERIDIAN;
        { State::coordinate_scale(frame) } -> std::same_as<float>;
        { State::singularity_fade(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame) {
    return peirce_fast_square(input, State::coordinate_scale(frame),
                              State::singularity_fade(frame));
  }
};

/**
 * @brief Square-layout Peirce projection taking the approximate path only at a
 *        zero central meridian.
 * @details The approximation oracle and metrics are inherited from
 * PeirceFastSquare and so cover the whole policy; off a zero central meridian
 * it runs the exact quincuncial kernel and those bounds are slack.
 * @tparam State Frame-state provider.
 */
template <typename State>
struct PeirceSquare : PeirceFastSquare<State>,
                      MeridianPrepared<PeirceSquare<State>, State> {
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.
  using Prepared = PreparedMeridian; ///< Per-frame central-meridian rotation.

  using MeridianPrepared<PeirceSquare<State>, State>::project;

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate, central meridian, coordinate scale and singularity fade.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
        { State::coordinate_scale(frame) } -> std::same_as<float>;
        { State::singularity_fade(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame,
          const Prepared &prepared) {
    if (State::central_meridian(frame) == 0.0f)
      return peirce_fast_square(input, State::coordinate_scale(frame),
                                State::singularity_fade(frame));
    return peirce(input, State::central_meridian(frame),
                  static_cast<uint8_t>(projections::PeirceLayout::SQUARE), 0.0f,
                  true, State::coordinate_scale(frame),
                  State::singularity_fade(frame), prepared.cosine,
                  prepared.sine);
  }
};

/** @brief Central projection onto a solid's faces, laid out as separate
 *         tiles.
 *  @tparam State Frame-state provider.
 *  @tparam Solid Solid table read by projections::make_polyhedral_atlas(). */
template <typename State, typename Solid>
struct PolyhedralAtlas
    : FrameConjugateFromState<State>,
      MeridianPrepared<PolyhedralAtlas<State, Solid>, State> {
  using FrameState = typename State::FrameState; ///< Provider frame state.
  using Prepared = PreparedMeridian;             ///< Cached meridian rotation.
  using MeridianPrepared<PolyhedralAtlas<State, Solid>, State>::project;
  /// Whether cut distances are measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = true;

  /** @brief Whether the provider supplies the projection frame, scale and
   *         area correction.
   *  @tparam CandidateBinding Binding being checked. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
        { State::coordinate_scale(frame) } -> std::same_as<float>;
        { State::area_correction(frame) } -> std::same_as<float>;
      };

  /** @brief Projects a direction in the projection frame.
   *  @param input Unit direction.
   *  @param frame Frame state.
   *  @param prepared Cached meridian rotation.
   *  @return Scaled atlas coordinates and face provenance. */
  static ProjectionResult project(const math::Vector &input,
                                  const FrameState &frame,
                                  const Prepared &prepared) {
    return polyhedral_atlas<Solid>(input, prepared.cosine, prepared.sine,
                                   State::area_correction(frame),
                                   State::coordinate_scale(frame));
  }
};

/** @brief Tetrahedral atlas of four triangular tiles.
 *  @tparam State Frame-state provider. */
template <typename State>
using Tetrahedral = PolyhedralAtlas<State, Solids::Tetrahedron>;
/** @brief Cubic atlas of six square tiles.
 *  @tparam State Frame-state provider. */
template <typename State> using Cubic = PolyhedralAtlas<State, Solids::Cube>;
/** @brief Octahedral atlas of eight triangular tiles.
 *  @tparam State Frame-state provider. */
template <typename State>
using Octahedral = PolyhedralAtlas<State, Solids::Octahedron>;
/** @brief Dodecahedral atlas of twelve pentagonal tiles.
 *  @tparam State Frame-state provider. */
template <typename State>
using Dodecahedral = PolyhedralAtlas<State, Solids::Dodecahedron>;
/** @brief Icosahedral atlas of twenty triangular tiles.
 *  @tparam State Frame-state provider. */
template <typename State>
using Icosahedral = PolyhedralAtlas<State, Solids::Icosahedron>;

/** @brief Equiangular cubed-sphere projection onto the unit square.
 * @tparam State Frame-state provider.
 * @tparam Folded Fold each face into the D4 eighth-triangle. */
template <typename State, bool Folded>
struct CubedSphere : FrameConjugateFromState<State>,
                     MeridianPrepared<CubedSphere<State, Folded>, State> {
  using FrameState = typename State::FrameState; ///< Provider frame state.
  using Prepared = PreparedMeridian;             ///< Cached meridian rotation.
  using MeridianPrepared<CubedSphere<State, Folded>, State>::project;
  /// Whether cut distances are measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = !Folded;

  /** @brief Whether the provider supplies frame, meridian and coordinate scale.
   * @tparam CandidateBinding Binding being checked. */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
        { State::coordinate_scale(frame) } -> std::same_as<float>;
      };

  /** @brief Projects a direction in the projection frame.
   * @param input Unit direction.
   * @param frame Frame state.
   * @param prepared Cached meridian rotation.
   * @return Scaled cubed-sphere coordinates and provenance. */
  static ProjectionResult project(const math::Vector &input,
                                  const FrameState &frame,
                                  const Prepared &prepared) {
    return cubed_sphere(input, prepared.cosine, prepared.sine, Folded,
                        State::coordinate_scale(frame));
  }
};

/** @brief Airocean icosahedral net; `Horizontal` turns the finished net a
    quarter turn and `EdgeDistanceRequired` makes the kernel compute the
     per-edge cut distances unconditionally.
 * @tparam State Frame-state provider.
 * @tparam Horizontal Whether to turn the net a quarter turn.
 * @tparam EdgeDistanceRequired Whether to measure cut distances. */
template <typename State, bool Horizontal, bool EdgeDistanceRequired>
struct Airocean
    : FrameConjugateFromState<State>,
      MeridianPrepared<Airocean<State, Horizontal, EdgeDistanceRequired>,
                       State> {
  /// Binding of the frame-state provider `State`.
  using Binding = typename State::Binding;
  using FrameState = typename State::FrameState; ///< Frame state `State` reads.
  using Prepared = PreparedMeridian; ///< Per-frame central-meridian rotation.

  using MeridianPrepared<Airocean<State, Horizontal, EdgeDistanceRequired>,
                         State>::project;

  /// Whether `fade_edge_distance` is measured.
  static constexpr bool EDGE_DISTANCE_AVAILABLE = EdgeDistanceRequired;

  /**
   * @brief Whether `State` under @p CandidateBinding supplies the frame
   *        conjugate, central meridian and coordinate scale.
   * @tparam CandidateBinding Binding being checked.
   */
  template <typename CandidateBinding>
  static constexpr bool PROVIDER_VALID =
      FrameProvider<State, CandidateBinding> &&
      requires(const typename CandidateBinding::FrameState &frame) {
        { State::central_meridian(frame) } -> std::same_as<float>;
        { State::coordinate_scale(frame) } -> std::same_as<float>;
      };

  /**
   * @brief Projects a direction given in the projection frame.
   * @param input Unit direction in the projection frame.
   * @param frame Frame state.
   * @param prepared This frame's `prepare` result.
   * @return Plane coordinates and provenance.
   */
  __attribute__((always_inline)) static ProjectionResult
  project(const math::Vector &input, const FrameState &frame,
          const Prepared &prepared) {
    return airocean(input, Horizontal, EdgeDistanceRequired,
                    State::coordinate_scale(frame), prepared.cosine,
                    prepared.sine);
  }
};

} // namespace Projection

} // namespace Pullback
