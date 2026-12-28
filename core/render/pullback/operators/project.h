/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include "core/render/pullback/operators/common.h"
#include "core/render/pullback/projection.h"

/**
 * @file project.h
 * @brief SPHERE→PLANE crossing operator models with identity or spin/wander
 *        projection frames.
 */

namespace Pullback {

namespace Interp {

namespace Op {

/** @brief Activation relation of the spin and wander rates, which the
    identity frame neither advances nor reads. */
inline constexpr TopologyGate SPIN_WANDER_FRAME_GATE{
    "frame", live_values(ProjectionFrame::SPIN_WANDER,
                         ProjectionFrame::SPIN_WANDER_TILTED)};

/** @brief Shared projection frame topology followed by family-specific fields.
 *  @tparam Params Projection parameter family.
 *  @tparam Extra Additional topology field types.
 *  @param extra Family-specific topology fields.
 *  @return The "frame" field, defaulting to spin-wander, then @p extra. */
template <typename Params, typename... Extra>
constexpr std::array<TopologyField<Params>, 1 + sizeof...(Extra)>
projection_frame_topology(const Extra &...extra) {
  return {
      TopologyField<Params>{"frame", &Params::frame, PROJECTION_FRAME_IDS,
                            static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER)},
      extra...};
}

/** @brief Parameter family of the projection operators.
    @details Projections with a singular locus read `singularity-fade`.
    `RegularProjectChainParams` omits it from the schema. */
struct ProjectChainParams {
  /** ProjectionFrame topology value. */
  uint8_t frame = static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER);
  /** Singularity attenuation sharpness, [1, 20]; 1 is the widest fade. */
  float singularity_fade = 1.0f;
  float spin_rate = 0.0f; /**< Per-frame spin about Y, in radians. */
  float wander = 0.0f;    /**< Fraction of the walk delta absorbed per frame. */

  static constexpr auto FIELDS = std::array{
      Field<ProjectChainParams>{
          "singularity-fade", &ProjectChainParams::singularity_fade,
          "Singularity Fade", 1.0f, 20.0f, FieldCurve::LERP},
      Field<ProjectChainParams>{
          "projection-spin-speed", &ProjectChainParams::spin_rate,
          "Projection Spin Speed", 0.0f, 0.05f, FieldCurve::LERP,
          FieldGate::ALWAYS, SPIN_WANDER_FRAME_GATE},
      Field<ProjectChainParams>{
          "projection-wander", &ProjectChainParams::wander, "Projection Wander",
          0.0f, 1.0f, FieldCurve::LERP, FieldGate::ALWAYS,
          SPIN_WANDER_FRAME_GATE},
  };
  static constexpr auto TOPOLOGY =
      projection_frame_topology<ProjectChainParams>();
};

/** @brief ProjectChainParams extended with the central meridian the
    meridian-consuming projections read. */
struct MeridianProjectChainParams : ProjectChainParams {
  float central_meridian = 0.0f; /**< Central meridian, in radians. */

  static constexpr auto FIELDS = concat_fields<MeridianProjectChainParams>(
      ProjectChainParams::FIELDS,
      std::array{Field<MeridianProjectChainParams>{
          "central-meridian", &MeridianProjectChainParams::central_meridian,
          "Central Meridian", 0.0f, math::TWO_PI_F,
          FieldCurve::SHORTEST_PERIODIC}});
};
static_assert(appended_block_size_matches<MeridianProjectChainParams,
                                          ProjectChainParams, 4>(),
              "appended parameter block must have the expected rounded size");
static_assert(
    [] {
      constexpr MeridianProjectChainParams CHAIN_DEFAULTS{};
      constexpr Projection::ProjectionParams COMPOSED_DEFAULTS{};
      for (const auto &chain : MeridianProjectChainParams::FIELDS) {
        bool matched = false;
        for (const auto &composed : Projection::ProjectionParams::FIELDS) {
          if (std::string_view(chain.id) != composed.id)
            continue;
          matched = true;
          if (chain.min != composed.min || chain.max != composed.max ||
              chain.curve != composed.curve ||
              std::string_view(chain.name) != composed.name ||
              CHAIN_DEFAULTS.*chain.member !=
                  COMPOSED_DEFAULTS.*composed.member)
            return false;
        }
        if (!matched)
          return false;
      }
      return true;
    }(),
    "chain and composed projection parameter domains must agree");

/** @brief Projection parameters without a singularity-fade control. */
struct RegularProjectChainParams : MeridianProjectChainParams {
  static constexpr auto FIELDS = [] {
    std::array<Field<MeridianProjectChainParams>,
               MeridianProjectChainParams::FIELDS.size() - 1>
        out{};
    size_t index = 0;
    for (const auto &field : MeridianProjectChainParams::FIELDS)
      if (std::string_view(field.id) != "singularity-fade")
        out[index++] = field;
    return concat_fields<RegularProjectChainParams>(
        out, std::array<Field<RegularProjectChainParams>, 0>{});
  }();
};

/** @brief Prepared projection frame conjugate. */
struct ProjectOrientation {
  math::Quaternion conjugate; ///< Conjugate of the projection frame rotation.
};
/** @brief Projection frame with cached meridian trigonometry. */
struct MeridianProjectOrientation : ProjectOrientation {
  float meridian_cos; ///< cos of the central meridian.
  float meridian_sin; ///< sin of the central meridian.
};

/** @brief Shared projection walk state, frame conjugate, and family call. */
template <typename Derived, typename ParamsT, bool CacheMeridian = false>
struct ProjectOpModel : ValueStateModel<SpatialWalkState> {
  static constexpr bool EDGE_DISTANCE_AVAILABLE = true;
  using Input = SphereSample;
  using Output = PlaneSample;
  using Params = ParamsT;
  using Prepared = std::conditional_t<CacheMeridian, MeridianProjectOrientation,
                                      ProjectOrientation>;

  static void init(State &state, InstanceId id) {
    init_walk(state, static_cast<int32_t>(id.stable_hash));
  }
  /** @brief Bound for projection families with capped or bounded coordinates.
   *  @return Twice `projections::STEREO_INF`. */
  static float plane_bound(const Params &, float) {
    return 2.0f * projections::STEREO_INF;
  }
  static void validate_frame(const Params &params) {
    HS_CHECK(params.frame <=
                 static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER_TILTED),
             "projection operator: invalid frame policy");
  }
  static void advance(State &state, const Params &params) {
    validate_frame(params);
    if (params.frame != static_cast<uint8_t>(ProjectionFrame::IDENTITY))
      advance_walk(state, params.wander, params.spin_rate);
  }
  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &state) {
    validate_frame(params);
    Prepared prepared{};
    if (params.frame == static_cast<uint8_t>(ProjectionFrame::IDENTITY))
      prepared.conjugate = math::Quaternion();
    else
      prepared.conjugate =
          (math::make_rotation(math::Y_AXIS, state.spin_phase) *
           projection_frame_base(
               params.frame ==
               static_cast<uint8_t>(ProjectionFrame::SPIN_WANDER_TILTED)) *
           state.wander)
              .conjugate();
    if constexpr (CacheMeridian) {
      prepared.meridian_cos = cosf(params.central_meridian);
      prepared.meridian_sin = sinf(params.central_meridian);
    }
    return prepared;
  }
  static PlaneSample run(const SphereSample &input, const FrameContext &,
                         const Params &params, const Prepared &prepared) {
    const math::Vector local = math::rotate(input.dir, prepared.conjugate);
    if constexpr (CacheMeridian)
      return Kernel::project(input, local,
                             Derived::project(local, params, prepared));
    else
      return Kernel::project(input, local, Derived::project(local, params));
  }
};

/** @brief SPHERE→PLANE crossing: the stereographic projection. */
struct ProjectStereographic
    : ProjectOpModel<ProjectStereographic, ProjectChainParams> {
  static constexpr const char *ID = Projection::OperatorId::STEREOGRAPHIC;
  static constexpr const char *NAME = "Stereographic";

  /** @brief Bound at the stereographic pole cap. @return The bound. */
  static float plane_bound(const Params &, float) {
    return sqrtf(STEREO_NORM_SQUARED_EXCESS_BOUND +
                 2.0f * projections::STEREO_POLE_EPS) /
           projections::STEREO_POLE_EPS;
  }

  static ProjectionResult project(const math::Vector &local,
                                  const Params &params) {
    return Projection::stereographic(local, params.singularity_fade);
  }
};

/** @brief SPHERE→PLANE crossing: the folded sinusoidal projection. */
struct ProjectFoldedSinusoidal
    : ProjectOpModel<ProjectFoldedSinusoidal, RegularProjectChainParams> {
  static constexpr bool EDGE_DISTANCE_AVAILABLE = false;
  static constexpr const char *ID = Projection::OperatorId::FOLDED_SINUSOIDAL;
  static constexpr const char *NAME = "Folded Sinusoidal";

  static ProjectionResult project(const math::Vector &local,
                                  const Params &params) {
    return Projection::folded_sinusoidal(local, params.central_meridian);
  }
};

/** @brief SPHERE→PLANE crossing: the equirectangular projection. */
struct ProjectEquirectangular
    : ProjectOpModel<ProjectEquirectangular, MeridianProjectChainParams> {
  static constexpr const char *ID = Projection::OperatorId::EQUIRECTANGULAR;
  static constexpr const char *NAME = "Equirectangular";

  static ProjectionResult project(const math::Vector &local,
                                  const Params &params) {
    return Projection::equirectangular(local, params.central_meridian,
                                       params.singularity_fade);
  }
};

using Projection::GNOMONIC_HEMISPHERE_IDS;

/** @brief Parameter family of project.gnomonic.v2. */
struct GnomonicChainParams : ProjectChainParams {
  /** Projection::GnomonicHemisphere topology value. */
  uint8_t hemisphere =
      static_cast<uint8_t>(Projection::GnomonicHemisphere::FOLDED);

  static constexpr auto TOPOLOGY =
      projection_frame_topology<GnomonicChainParams>(
          TopologyField<GnomonicChainParams>{
              "hemisphere", &GnomonicChainParams::hemisphere,
              GNOMONIC_HEMISPHERE_IDS,
              static_cast<uint8_t>(Projection::GnomonicHemisphere::FOLDED)});
};
static_assert(
    appended_block_size_matches<GnomonicChainParams, ProjectChainParams, 1>(),
    "appended parameter block must have the expected rounded size");

/** @brief SPHERE→PLANE crossing: the gnomonic projection under a hemisphere
    topology. */
struct ProjectGnomonic : ProjectOpModel<ProjectGnomonic, GnomonicChainParams> {
  static constexpr const char *ID = Projection::OperatorId::GNOMONIC;
  static constexpr const char *NAME = "Gnomonic";

  static Prepared prepare(const FrameContext &ctx, const Params &params,
                          const State &state) {
    HS_CHECK(params.hemisphere <=
                 static_cast<uint8_t>(Projection::GnomonicHemisphere::MIRRORED),
             "project.gnomonic: invalid hemisphere");
    return ProjectOpModel::prepare(ctx, params, state);
  }
  static ProjectionResult project(const math::Vector &local,
                                  const Params &params) {
    return Projection::gnomonic(
        local, params.singularity_fade,
        static_cast<Projection::GnomonicHemisphere>(params.hemisphere));
  }
};

/** @brief Default layout of the Peirce projection. */
inline constexpr uint8_t PEIRCE_SQUARE_LAYOUT =
    static_cast<uint8_t>(projections::PeirceLayout::SQUARE);

/** @brief Hemisphere topology values of project.bonne.v3. */
using Projection::BONNE_HEMISPHERE_IDS;
static_assert(std::size(BONNE_HEMISPHERE_IDS) == 2);

/** @brief Default standard-parallel magnitude of project.bonne.v3. */
inline constexpr float BONNE_STANDARD_PARALLEL = math::PI_F * 0.25f;

/** @brief Parameter family of project.bonne.v3. */
struct BonneChainParams : RegularProjectChainParams {
  /** Standard-parallel magnitude, radians in [0, π/2]. */
  float standard_parallel = BONNE_STANDARD_PARALLEL;
  uint8_t hemisphere = 0; /**< 0 north, 1 south. */

  static constexpr auto FIELDS = concat_fields<BonneChainParams>(
      RegularProjectChainParams::FIELDS,
      std::array{Field<BonneChainParams>{
          "standard-parallel", &BonneChainParams::standard_parallel,
          "Standard Parallel", 0.0f, math::PI_F * 0.5f, FieldCurve::LERP}});
  static constexpr auto TOPOLOGY = projection_frame_topology<BonneChainParams>(
      TopologyField<BonneChainParams>{"hemisphere",
                                      &BonneChainParams::hemisphere,
                                      BONNE_HEMISPHERE_IDS, 0});
};
static_assert(appended_block_size_matches<BonneChainParams,
                                          MeridianProjectChainParams, 5>(),
              "appended parameter block must have the expected rounded size");

/** @brief Layout topology values of project.airocean.v3. */
using Projection::AIROCEAN_LAYOUT_IDS;

static_assert(std::size(AIROCEAN_LAYOUT_IDS) == 2);

/** @brief Parameter family of project.airocean.v3. */
struct AiroceanChainParams : RegularProjectChainParams {
  uint8_t layout = 0; /**< 0 vertical, 1 horizontal. */

  static constexpr auto TOPOLOGY =
      projection_frame_topology<AiroceanChainParams>(
          TopologyField<AiroceanChainParams>{
              "layout", &AiroceanChainParams::layout, AIROCEAN_LAYOUT_IDS, 0});
};
static_assert(appended_block_size_matches<AiroceanChainParams,
                                          RegularProjectChainParams, 1>(),
              "appended parameter block must have the expected rounded size");

/**
 * @brief A projection family extended with a coordinate scale.
 * @tparam Base The projection param family.
 */
template <typename Base> struct ScaledProjectParams : Base {
  float coordinate_scale = 1.0f; /**< Plane coordinate scale, [0.25, 4]. */
  static constexpr auto FIELDS = concat_fields<ScaledProjectParams>(
      Base::FIELDS,
      std::array{Field<ScaledProjectParams>{
          "coordinate-scale", &ScaledProjectParams::coordinate_scale,
          "Coordinate Scale", 0.25f, 4.0f, FieldCurve::LOG_POSITIVE}});
};

using Projection::PEIRCE_LAYOUT_IDS;

/** @brief Parameter family of project.peirce.v3. */
struct PeirceChainParams : ScaledProjectParams<MeridianProjectChainParams> {
  /** Strip-layout translation, fraction of a period in [-1, 1]. */
  float layout_scroll = 0.0f;
  /** projections::PeirceLayout topology value. */
  uint8_t layout = PEIRCE_SQUARE_LAYOUT;
  static constexpr auto FIELDS = concat_fields<PeirceChainParams>(
      ScaledProjectParams<MeridianProjectChainParams>::FIELDS,
      std::array{Field<PeirceChainParams>{
          "layout-scroll", &PeirceChainParams::layout_scroll, "Layout Scroll",
          -1.0f, 1.0f, FieldCurve::LERP, FieldGate::ALWAYS,
          TopologyGate{"layout",
                       live_values(projections::PeirceLayout::HORIZONTAL,
                                   projections::PeirceLayout::VERTICAL)}}});
  static constexpr auto TOPOLOGY = projection_frame_topology<PeirceChainParams>(
      TopologyField<PeirceChainParams>{"layout", &PeirceChainParams::layout,
                                       PEIRCE_LAYOUT_IDS,
                                       PEIRCE_SQUARE_LAYOUT});
};

/** @brief SPHERE→PLANE crossing: the Peirce quincuncial projection under a
    layout topology. */
struct ProjectPeirceV3
    : ProjectOpModel<ProjectPeirceV3, PeirceChainParams, true> {
  static constexpr const char *ID = Projection::OperatorId::PEIRCE;
  static constexpr const char *NAME = "Peirce Layout";
  static Prepared prepare(const FrameContext &ctx, const Params &params,
                          const State &state) {
    HS_CHECK(params.layout < std::size(PEIRCE_LAYOUT_IDS),
             "project.peirce: invalid layout");
    return ProjectOpModel::prepare(ctx, params, state);
  }
  static ProjectionResult project(const math::Vector &local,
                                  const Params &params,
                                  const Prepared &prepared) {
    return Projection::peirce(local, params.central_meridian, params.layout,
                              params.layout_scroll, MEASURE_EDGE_DISTANCE,
                              params.coordinate_scale, params.singularity_fade,
                              prepared.meridian_cos, prepared.meridian_sin);
  }
};

/** @brief SPHERE→PLANE crossing: the approximate square Peirce projection. */
struct ProjectPeirceSquareFastV3
    : ProjectOpModel<ProjectPeirceSquareFastV3,
                     ScaledProjectParams<ProjectChainParams>> {
  static constexpr const char *ID = Projection::OperatorId::PEIRCE_SQUARE_FAST;
  static constexpr const char *NAME = "Peirce Scaled Fast Square";
  static constexpr bool APPROXIMATE = true;
  static constexpr ApproximationOracleId ORACLE =
      ApproximationOracleId::PEIRCE_FAST_SQUARE;
  static constexpr auto METRICS = Projection::PEIRCE_FAST_SQUARE_METRICS;
  static ProjectionResult project(const math::Vector &local,
                                  const Params &params) {
    return Projection::peirce_fast_square(local, params.coordinate_scale,
                                          params.singularity_fade);
  }
};

/** @brief SPHERE→PLANE crossing: the scaled Bonne projection. */
struct ProjectBonneV3
    : ProjectOpModel<ProjectBonneV3, ScaledProjectParams<BonneChainParams>> {
  static constexpr const char *ID = Projection::OperatorId::BONNE;
  static constexpr const char *NAME = "Bonne Scaled";
  static Prepared prepare(const FrameContext &ctx, const Params &params,
                          const State &state) {
    HS_CHECK(params.hemisphere < std::size(BONNE_HEMISPHERE_IDS),
             "project.bonne: invalid hemisphere");
    return ProjectOpModel::prepare(ctx, params, state);
  }
  static ProjectionResult project(const math::Vector &local,
                                  const Params &params) {
    const float hemisphere = params.hemisphere == 0 ? 1.0f : -1.0f;
    return Projection::bonne(local, params.central_meridian,
                             hemisphere * params.standard_parallel,
                             params.coordinate_scale);
  }
};

/** @brief SPHERE→PLANE crossing: the scaled Airocean projection. */
struct ProjectAiroceanV3
    : ProjectOpModel<ProjectAiroceanV3,
                     ScaledProjectParams<AiroceanChainParams>, true> {
  static constexpr const char *ID = Projection::OperatorId::AIROCEAN;
  static constexpr const char *NAME = "Airocean Scaled";
  static Prepared prepare(const FrameContext &ctx, const Params &params,
                          const State &state) {
    HS_CHECK(params.layout < std::size(AIROCEAN_LAYOUT_IDS),
             "project.airocean: invalid layout");
    return ProjectOpModel::prepare(ctx, params, state);
  }
  static ProjectionResult project(const math::Vector &local,
                                  const Params &params,
                                  const Prepared &prepared) {
    return Projection::airocean(local, params.layout == 1,
                                MEASURE_EDGE_DISTANCE, params.coordinate_scale,
                                prepared.meridian_cos, prepared.meridian_sin);
  }
};

/** @brief Catalog identity of a polyhedral atlas operator.
 *  @tparam Solid Solid table. */
template <typename Solid> struct PolyhedralAtlasIdentity;
/** @brief Tetrahedral atlas identity. */
template <> struct PolyhedralAtlasIdentity<Solids::Tetrahedron> {
  static constexpr const char *ID =
      Projection::OperatorId::TETRAHEDRAL;                 ///< Operator id.
  static constexpr const char *NAME = "Tetrahedral Atlas"; ///< Display name.
};
/** @brief Cubic atlas identity. */
template <> struct PolyhedralAtlasIdentity<Solids::Cube> {
  static constexpr const char *ID =
      Projection::OperatorId::CUBIC;                 ///< Operator id.
  static constexpr const char *NAME = "Cubic Atlas"; ///< Display name.
};
/** @brief Octahedral atlas identity. */
template <> struct PolyhedralAtlasIdentity<Solids::Octahedron> {
  static constexpr const char *ID =
      Projection::OperatorId::OCTAHEDRAL;                 ///< Operator id.
  static constexpr const char *NAME = "Octahedral Atlas"; ///< Display name.
};
/** @brief Dodecahedral atlas identity. */
template <> struct PolyhedralAtlasIdentity<Solids::Dodecahedron> {
  static constexpr const char *ID =
      Projection::OperatorId::DODECAHEDRAL;                 ///< Operator id.
  static constexpr const char *NAME = "Dodecahedral Atlas"; ///< Display name.
};
/** @brief Icosahedral atlas identity. */
template <> struct PolyhedralAtlasIdentity<Solids::Icosahedron> {
  static constexpr const char *ID =
      Projection::OperatorId::ICOSAHEDRAL;                 ///< Operator id.
  static constexpr const char *NAME = "Icosahedral Atlas"; ///< Display name.
};

/** @brief Parameter family of the polyhedral atlas operators. */
struct PolyhedralAtlasChainParams
    : ScaledProjectParams<RegularProjectChainParams> {
  /** Blend toward equal area, [0, 1]. */
  float area_correction = 0.0f;
  static constexpr auto FIELDS = concat_fields<PolyhedralAtlasChainParams>(
      ScaledProjectParams<RegularProjectChainParams>::FIELDS,
      std::array{Field<PolyhedralAtlasChainParams>{
          "area-correction", &PolyhedralAtlasChainParams::area_correction,
          "Area Correction", 0.0f, 1.0f, FieldCurve::LERP}});
};

/** @brief SPHERE-to-PLANE crossing: central projection onto a solid's
    faces, laid out as separate tiles.
    @tparam Solid Solid table. */
template <typename Solid>
struct ProjectPolyhedralAtlas
    : ProjectOpModel<ProjectPolyhedralAtlas<Solid>, PolyhedralAtlasChainParams,
                     true> {
  static constexpr const char *ID = PolyhedralAtlasIdentity<Solid>::ID;
  static constexpr const char *NAME = PolyhedralAtlasIdentity<Solid>::NAME;

  /** @brief Bounds the scaled polyhedral atlas coordinates.
   * @param params Atlas controls.
   * @return Maximum plane radius. */
  static float plane_bound(const PolyhedralAtlasChainParams &params, float) {
    return 1.001f * projections::POLYHEDRAL_ATLAS<Solid>.radius *
           fabsf(params.coordinate_scale);
  }

  static ProjectionResult project(const math::Vector &local,
                                  const PolyhedralAtlasChainParams &params,
                                  const MeridianProjectOrientation &prepared) {
    return Projection::polyhedral_atlas<Solid>(
        local, prepared.meridian_cos, prepared.meridian_sin,
        params.area_correction, params.coordinate_scale);
  }
};

/// Tetrahedral atlas operator.
using ProjectTetrahedral = ProjectPolyhedralAtlas<Solids::Tetrahedron>;
/// Cubic atlas operator.
using ProjectCubic = ProjectPolyhedralAtlas<Solids::Cube>;
/// Octahedral atlas operator.
using ProjectOctahedral = ProjectPolyhedralAtlas<Solids::Octahedron>;
/// Dodecahedral atlas operator.
using ProjectDodecahedral = ProjectPolyhedralAtlas<Solids::Dodecahedron>;
/// Icosahedral atlas operator.
using ProjectIcosahedral = ProjectPolyhedralAtlas<Solids::Icosahedron>;

/** @brief Layout topology values of project.cubed-sphere.v1. */
using Projection::CUBED_SPHERE_LAYOUT_IDS;

/** @brief Parameter family of project.cubed-sphere.v1. */
struct CubedSphereChainParams : RegularProjectChainParams {
  uint8_t solid = 0;  /**< Pattern::QuadGridSolid selector. */
  uint8_t layout = 0; /**< 0 unfolded, 1 D4-folded. */

  static constexpr auto TOPOLOGY =
      projection_frame_topology<CubedSphereChainParams>(
          TopologyField<CubedSphereChainParams>{
              "solid", &CubedSphereChainParams::solid,
              Pattern::QUAD_GRID_SOLID_IDS, 0},
          TopologyField<CubedSphereChainParams>{"layout",
                                                &CubedSphereChainParams::layout,
                                                CUBED_SPHERE_LAYOUT_IDS, 0});
};
static_assert(appended_block_size_matches<CubedSphereChainParams,
                                          RegularProjectChainParams, 2>(),
              "appended parameter block must have the expected rounded size");

/** @brief SPHERE→PLANE crossing: polyhedral quad/kite unit square per face,
 * cut at face edges in the unfolded layout. */
struct ProjectCubedSphere
    : ProjectOpModel<ProjectCubedSphere,
                     ScaledProjectParams<CubedSphereChainParams>, true> {
  static constexpr const char *ID = Projection::OperatorId::CUBED_SPHERE;
  static constexpr const char *NAME = "Cubed Sphere";

  /** @brief Whether the selected layout measures distance to a cut.
   * @param params Projection controls.
   * @return True for the unfolded layout. */
  static bool edge_distance_available(const Params &params) {
    return !Projection::is_folded_cube(params.layout);
  }

  /** @brief Bounds the scaled polyhedral-grid coordinates.
   * @param params Projection controls.
   * @return Maximum plane radius. */
  static float plane_bound(const Params &params, float) {
    const float corner =
        Projection::is_folded_cube(params.layout) ? 0.708f : 1.415f;
    return corner * fabsf(params.coordinate_scale);
  }

  static Prepared prepare(const FrameContext &ctx, const Params &params,
                          const State &state) {
    HS_CHECK(params.solid < std::size(Pattern::QUAD_GRID_SOLID_IDS),
             "project.cubed-sphere: invalid solid");
    HS_CHECK(params.layout < std::size(CUBED_SPHERE_LAYOUT_IDS),
             "project.cubed-sphere: invalid layout");
    (void)Pattern::quad_solid_table(
        static_cast<Pattern::QuadGridSolid>(params.solid));
    return ProjectOpModel::prepare(ctx, params, state);
  }

  static ProjectionResult project(const math::Vector &local,
                                  const Params &params,
                                  const Prepared &prepared) {
    return Projection::cubed_sphere(
        local, prepared.meridian_cos, prepared.meridian_sin,
        Projection::is_folded_cube(params.layout), params.coordinate_scale,
        Pattern::quad_solid_table(
            static_cast<Pattern::QuadGridSolid>(params.solid)));
  }
};

} // namespace Op

} // namespace Interp

} // namespace Pullback

#endif // HS_ENABLE_CHAIN_INTERPRETER
