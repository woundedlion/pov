/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include "core/math/projection_patterns.h"

#include "core/render/pullback/operators/common.h"
#include "core/render/pullback/authored_sample.h"

/**
 * @file sample.h
 * @brief Scalar source crossing operator models.
 */

namespace Pullback {

namespace Interp {

namespace Op {

/** @brief Source phase clocks.
 * @details Values are equivalent modulo their periods; column-time samples
 * may lie outside the canonical ranges. */
struct SourceClockState {
  float primary = 0.0f;   ///< Primary phase, radians modulo 2pi.
  float secondary = 0.0f; ///< Secondary phase, radians modulo 2pi.
  float angle = 0.0f;     ///< Rotation angle, radians modulo 2pi.
};

/** @brief Prepared frame clocks of SourceClockState. */
struct SourceClockInterval {
  Spacetime::ClockInterval primary;   ///< Prepared primary interval.
  Spacetime::ClockInterval secondary; ///< Prepared secondary interval.
  Spacetime::ClockInterval angle;     ///< Prepared angle interval.
};

/** @brief Prepares the clocks between consecutive endpoints.
 * @param from Previous state.
 * @param to Current state.
 * @return Prepared interval. */
inline SourceClockInterval temporal_interval(const SourceClockState &from,
                                             const SourceClockState &to) {
  return {{from.primary, to.primary, math::TWO_PI_F},
          {from.secondary, to.secondary, math::TWO_PI_F},
          {from.angle, to.angle, math::TWO_PI_F}};
}

/** @brief Applies the prepared clocks to a column state.
 * @tparam Params Operator parameter block.
 * @param out Copy of the current state.
 * @param interval Prepared frame interval.
 * @param fraction Frame fraction in [0, 1]. */
template <typename Params>
void temporal_sample(SourceClockState &out, const SourceClockInterval &interval,
                     const Params &, float fraction) {
  out.primary = interval.primary.sample(fraction);
  out.secondary = interval.secondary.sample(fraction);
  out.angle = interval.angle.sample(fraction);
}

/** @brief Sample crossing weighting of the raw field. */
using WeightMode = Pullback::WeightMode;
/** @brief Sample crossing coverage policy. */
using ProjectionCoverageMode = Pullback::ProjectionCoverageMode;

/** @brief Shared weight topology values, in WeightMode order. */
using Pullback::WEIGHT_MODE_IDS;
/** @brief Shared coverage topology values, in ProjectionCoverageMode order. */
using Pullback::COVERAGE_MODE_IDS;

/**
 * @brief Bounds the Sample crossing's topology enum8s.
 * @details The per-pixel switches rely on this check and carry no guard.
 * @param weight_mode Raw `WeightMode` value.
 * @param coverage_mode Raw `ProjectionCoverageMode` value.
 */
inline void check_sample_topology(uint8_t weight_mode, uint8_t coverage_mode) {
  HS_CHECK(weight_mode <= static_cast<uint8_t>(WeightMode::PROJECTION),
           "sample operator: invalid weight mode");
  HS_CHECK(coverage_mode <=
               static_cast<uint8_t>(ProjectionCoverageMode::EDGE_FADE_SQUARED),
           "sample operator: invalid projection coverage mode");
}

/** @brief The Sample crossing's weight switch over the shared policies.
 *  @param weight_mode Checked `WeightMode` value.
 *  @param raw Raw source value.
 *  @param provenance Projection provenance of the plane sample.
 *  @param ctx Frame context.
 *  @return The weighted field value. */
inline float weighted_field(uint8_t weight_mode, float raw,
                            const ProjectionProvenance &provenance,
                            const FrameContext &ctx) {
  return Weight::select(static_cast<WeightMode>(weight_mode), raw, provenance,
                        ctx);
}

/** @brief The Sample crossing's coverage switch over the shared policies.
 *  @param coverage_mode Checked `ProjectionCoverageMode` value.
 *  @param provenance Projection provenance of the plane sample.
 *  @param edge_width Edge-fade width; read only under edge-fade coverage.
 *  @param ctx Frame context.
 *  @return Coverage in [0, 1]. */
inline float projection_coverage(uint8_t coverage_mode,
                                 const ProjectionProvenance &provenance,
                                 float edge_width, const FrameContext &ctx) {
  return ProjectionCoverage::select(
      static_cast<ProjectionCoverageMode>(coverage_mode), provenance,
      edge_width, ctx);
}

/** @brief Whether sample coverage consumes projection edge distance.
 * @param coverage_mode Checked ProjectionCoverageMode value.
 * @return True for either edge-fade mode. */
inline bool sample_requires_edge_distance(uint8_t coverage_mode) {
  const auto mode = static_cast<ProjectionCoverageMode>(coverage_mode);
  return mode == ProjectionCoverageMode::EDGE_FADE ||
         mode == ProjectionCoverageMode::EDGE_FADE_SQUARED;
}

/** @brief Builds the field carrier from a raw source value under the family's
    weight and coverage enum8s.
    @tparam Params Sample crossing parameter family.
    @param input Plane sample the value was read at.
    @param raw Raw source value.
    @param params Family parameters.
    @param ctx Frame context.
    @return The field carrier. */
template <typename Params>
__attribute__((always_inline)) inline FieldSample
finish_sample(const PlaneSample &input, float raw, const Params &params,
              const FrameContext &ctx) {
  return Kernel::sample(
      input, weighted_field(params.weight_mode, raw, input.provenance, ctx),
      projection_coverage(params.coverage_mode, input.provenance,
                          params.edge_width, ctx));
}

/** @brief Shared Sample crossing for planar operators.
 * @tparam Derived Planar operator that provides the raw field sample. */
template <typename Derived> struct PlanarFieldFinish {
  /** @brief Samples a planar source and crosses to the weighted field.
   * @tparam Params Planar operator parameter type.
   * @tparam Prepared Planar operator prepared state.
   * @param input Projected sample point.
   * @param ctx Frame context.
   * @param params Source, weight and coverage controls.
   * @param prepared Prepared source state.
   * @return Weighted field and coverage. */
  template <typename Params, typename Prepared>
  static FieldSample run(const PlaneSample &input, const FrameContext &ctx,
                         const Params &params, const Prepared &prepared) {
    return finish_source(input, Derived::sample(input, params, prepared),
                         params, ctx);
  }

  /** @brief Applies the Sample crossing to a raw field.
   * @tparam Params Planar operator parameter type.
   * @param input Projected sample point.
   * @param raw Signed field value.
   * @param params Weight and coverage controls.
   * @param ctx Frame context.
   * @return Weighted field and coverage. */
  template <typename Params>
  static FieldSample finish_source(const PlaneSample &input, float raw,
                                   const Params &params,
                                   const FrameContext &ctx) {
    return finish_sample(input, raw, params, ctx);
  }
};

/** @brief Base of the Sample crossings driven by the shared phase clocks:
    the crossing's topology check plus the clock block they all prepare. */
struct SourceClockModel : ValueStateModel<SourceClockState> {
  template <typename Params>
  static void advance(State &state, const Params &params) {
    Pattern::advance_clocks(params, state.primary, state.secondary,
                            state.angle);
  }

  using Prepared = Pattern::PreparedSource;

  template <typename Params>
  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &state) {
    check_sample_topology(params.weight_mode, params.coverage_mode);
    return Pattern::prepare_phases(state.primary, state.secondary, state.angle);
  }
};

/** @brief Parameter family of sample.grid.v4: the grid source fields plus the
    crossing's edge width and topology enum8s. */
using GridSampleParams = Source::AuthoredGridSampleParams;

/** @brief Edge-distance admission for an operator with coverage modes. */
struct SampleCoverageEdgeDistance {
  /** @brief Whether the selected coverage consumes projection edge distance.
   * @tparam Params Operator parameter type.
   * @param params Operator parameters.
   * @return True for edge-fade modes. */
  template <typename Params>
  static bool requires_edge_distance(const Params &params) {
    return sample_requires_edge_distance(params.coverage_mode);
  }
};

/** @brief Raw coupled grid field of a grid source block.
 * @param input Projected sample.
 * @param params Grid controls.
 * @param prepared Prepared grid clocks.
 * @return Raw grid field. */
inline float grid_field(const PlaneSample &input,
                        const Source::GridSourceParams &params,
                        const Pattern::PreparedSource &prepared) {
  return Pattern::grid(Pattern::PlanePosition{projections::stereo_pattern_args(
                           input.coords, params.pattern_freq)},
                       params, prepared);
}

/** @brief Raw two-wave interference field of a twin-wave source block.
 * @param input Projected sample.
 * @param params Twin-wave controls.
 * @param prepared Prepared twin-wave clocks.
 * @return Raw twin-wave field. */
inline float twin_wave_field(const PlaneSample &input,
                             const Source::TwinWaveSourceParams &params,
                             const Pattern::PreparedSource &prepared) {
  return Pattern::twin_wave(
      Pattern::PlanePosition{
          projections::stereo_pattern_args(input.coords, params.pattern_freq)},
      prepared);
}

/** @brief PLANE→FIELD crossing: the coupled sine grid source with topology
    weight and coverage modes. */
struct SampleGridV4 : SourceClockModel,
                      PlanarFieldFinish<SampleGridV4>,
                      SampleCoverageEdgeDistance {
  static constexpr const char *ID = "sample.grid.v4";
  static constexpr const char *NAME = "Grid";
  using Input = PlaneSample;
  using Output = FieldSample;
  using Params = GridSampleParams;

  /** @brief Translation symmetry of the grid.
   * @param params Grid controls.
   * @return The square translation lattice. */
  static TranslationLattice translation_lattice(const Params &params) {
    return Source::translation_lattice(params);
  }
  /** @brief Samples the animated grid before crossing weights are applied.
   * @param input Projected sample.
   * @param params Grid controls at the sample time.
   * @param prepared Prepared grid clocks.
   * @return Raw grid field. */
  static float sample(const PlaneSample &input, const Params &params,
                      const Prepared &prepared) {
    return grid_field(input, params, prepared);
  }
};

/** @brief Parameter family of sample.twin-wave.v3. */
using TwinWaveSampleParams = Source::AuthoredTwinWaveSampleParams;

/** @brief PLANE→FIELD crossing: the two-wave interference source. */
struct SampleTwinWaveV3 : SourceClockModel,
                          PlanarFieldFinish<SampleTwinWaveV3>,
                          SampleCoverageEdgeDistance {
  static constexpr const char *ID = "sample.twin-wave.v3";
  static constexpr const char *NAME = "Twin Wave Extended Drift";
  using Input = PlaneSample;
  using Output = FieldSample;
  using Params = TwinWaveSampleParams;

  /** @brief Samples the twin wave before crossing weights are applied.
   * @param input Projected sample.
   * @param params Wave controls at the sample time.
   * @param prepared Prepared twin-wave clocks.
   * @return Raw twin-wave field. */
  static float sample(const PlaneSample &input, const Params &params,
                      const Prepared &prepared) {
    return twin_wave_field(input, params, prepared);
  }
};

/** @brief Parameter family of sample.bands.v1. */
using BandsSampleParams = Source::AuthoredBandsSampleParams;

/** @brief Plane-to-field crossing: parallel sine bands in the projection plane. */
struct SampleBands : StatelessModel,
                     PlanarFieldFinish<SampleBands>,
                     SampleCoverageEdgeDistance {
  static constexpr const char *ID = "sample.bands.v1";
  static constexpr const char *NAME = "Bands";
  using Input = PlaneSample;
  using Output = FieldSample;
  using Params = BandsSampleParams;
  using Prepared = Pattern::PlaneBands::Prepared;

  /** @brief Translation symmetry of the bands.
   * @param params Band controls.
   * @return The oriented translation lattice. */
  static TranslationLattice translation_lattice(const Params &params) {
    return Source::translation_lattice(params);
  }

  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &) {
    check_sample_topology(params.weight_mode, params.coverage_mode);
    return Pattern::PlaneBands::prepare(params, {});
  }
  /** @brief Samples the bands before crossing weights are applied.
   * @param input Projected sample.
   * @param prepared Prepared band field.
   * @return Raw band field. */
  static float sample(const PlaneSample &input, const Params &,
                      const Prepared &prepared) {
    return Pattern::PlaneBands::sample({input.coords}, prepared);
  }
};

/** @brief Parameter family of sample.spiral.v3. */
using SpiralSampleParams = Source::AuthoredSpiralSampleParams;

/** @brief PLANE→FIELD crossing: the stationary spiral source; zero arms draw
    concentric rings. */
struct SampleSpiralV3 : StatelessModel,
                        PlanarFieldFinish<SampleSpiralV3>,
                        SampleCoverageEdgeDistance {
  static constexpr const char *ID = "sample.spiral.v3";
  static constexpr const char *NAME = "Spiral";
  using Input = PlaneSample;
  using Output = FieldSample;
  using Params = SpiralSampleParams;
  using Prepared =
      Pattern::PlaneSpiral::Prepared; ///< Prepared winding geometry.

  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &) {
    check_sample_topology(params.weight_mode, params.coverage_mode);
    return Pattern::PlaneSpiral::prepare(params, {});
  }
  /** @brief Samples the spiral before crossing weights are applied.
   * @param input Projected sample.
   * @param prepared Prepared spiral field.
   * @return Raw spiral field. */
  static float sample(const PlaneSample &input, const Params &,
                      const Prepared &prepared) {
    return Pattern::PlaneSpiral::sample({input.coords}, prepared);
  }
};

/** @brief Kind topology values, in Pattern::TessellationKind order. */
inline constexpr const char *TESSELLATION_KIND_IDS[] = {"triangular", "square",
                                                        "hexagonal"};
static_assert(std::size(TESSELLATION_KIND_IDS) ==
              static_cast<size_t>(Pattern::TessellationKind::HEXAGONAL) + 1);
/** @brief Fill topology values, in Pattern::TessellationFill order. */
inline constexpr const char *TESSELLATION_FILL_IDS[] = {"cells", "edges"};
static_assert(std::size(TESSELLATION_FILL_IDS) ==
              static_cast<size_t>(Pattern::TessellationFill::EDGES) + 1);

/** @brief Parameter family of sample.tessellation.v3. */
struct TessellationSampleParams : Source::TessellationSourceParams {
  /** Edge-fade band width; read only under edge-fade coverage. */
  float edge_width = 0.1f;
  /** WeightMode topology value. */
  uint8_t weight_mode = static_cast<uint8_t>(WeightMode::PROJECTION);
  /** ProjectionCoverageMode topology value. */
  uint8_t coverage_mode = static_cast<uint8_t>(ProjectionCoverageMode::WEIGHT);
  /** Pattern::TessellationKind topology value. */
  uint8_t kind = static_cast<uint8_t>(Pattern::TessellationKind::SQUARE);
  /** Pattern::TessellationFill topology value. */
  uint8_t fill = static_cast<uint8_t>(Pattern::TessellationFill::CELLS);

  static constexpr auto FIELDS = concat_fields<TessellationSampleParams>(
      Source::TessellationSourceParams::FIELDS,
      sample_crossing_fields<TessellationSampleParams>());
  static constexpr auto TOPOLOGY =
      sample_crossing_topology<TessellationSampleParams>(
          TopologyField<TessellationSampleParams>{
              "kind", &TessellationSampleParams::kind, TESSELLATION_KIND_IDS,
              static_cast<uint8_t>(Pattern::TessellationKind::SQUARE)},
          TopologyField<TessellationSampleParams>{
              "fill", &TessellationSampleParams::fill, TESSELLATION_FILL_IDS,
              static_cast<uint8_t>(Pattern::TessellationFill::CELLS)});
};
static_assert(sample_crossing_defaults_match<TessellationSampleParams>());

/** @brief Raw cell or edge field of a tessellation source block.
 * @param input Projected sample.
 * @param params Cell controls.
 * @param kind Cell primitive.
 * @param fill Cell interior or edge bands.
 * @return Raw tessellation field. */
inline float tessellation_field(const PlaneSample &input,
                                const Source::TessellationSourceParams &params,
                                Pattern::TessellationKind kind,
                                Pattern::TessellationFill fill) {
  return Pattern::tessellation(Pattern::PlanePosition{input.coords}, params,
                               kind, fill);
}

/** @brief PLANE to FIELD crossing: static square, hexagonal or triangular cell
    primitives or edge bands. */
struct SampleTessellation : StatelessModel,
                            PlanarFieldFinish<SampleTessellation>,
                            SampleCoverageEdgeDistance {
  static constexpr const char *ID = "sample.tessellation.v3";
  static constexpr const char *NAME = "Tessellation";
  using Input = PlaneSample;
  using Output = FieldSample;
  using Params = TessellationSampleParams;
  struct Prepared {};

  /** @brief Translation symmetry of the selected tessellation.
   * @param params Tessellation kind and scale.
   * @return The translation lattice in plane units. */
  static TranslationLattice translation_lattice(const Params &params) {
    return Source::tessellation_lattice(
        static_cast<Pattern::TessellationKind>(params.kind), params.cell_scale);
  }
  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &) {
    check_sample_topology(params.weight_mode, params.coverage_mode);
    HS_CHECK(params.kind <=
                 static_cast<uint8_t>(Pattern::TessellationKind::HEXAGONAL),
             "sample.tessellation: invalid kind");
    HS_CHECK(params.fill <=
                 static_cast<uint8_t>(Pattern::TessellationFill::EDGES),
             "sample.tessellation: invalid fill");
    return {};
  }
  /** @brief Samples the selected tessellation before crossing weights are applied.
   * @param input Projected sample.
   * @param params Cell and fill controls.
   * @return Raw tessellation field. */
  static float sample(const PlaneSample &input, const Params &params,
                      const Prepared &) {
    return tessellation_field(
        input, params, static_cast<Pattern::TessellationKind>(params.kind),
        static_cast<Pattern::TessellationFill>(params.fill));
  }
};

/** @brief Parameter family of sample.projected-noise.v2. */
struct ProjectedNoiseSampleParams : Source::NoiseSourceParams {
  /** Edge-fade band width; read only under edge-fade coverage. */
  float edge_width = 0.1f;
  /** WeightMode topology value. */
  uint8_t weight_mode = static_cast<uint8_t>(WeightMode::PROJECTION);
  /** ProjectionCoverageMode topology value. */
  uint8_t coverage_mode = static_cast<uint8_t>(ProjectionCoverageMode::WEIGHT);
  /** math::NoiseBasis topology value. */
  uint8_t basis = static_cast<uint8_t>(math::NoiseBasis::SIMPLEX);

  static constexpr auto FIELDS = concat_fields<ProjectedNoiseSampleParams>(
      Source::NoiseSourceParams::FIELDS,
      sample_crossing_fields<ProjectedNoiseSampleParams>());
  static constexpr auto TOPOLOGY =
      sample_crossing_topology<ProjectedNoiseSampleParams>(
          TopologyField<ProjectedNoiseSampleParams>{
              "basis", &ProjectedNoiseSampleParams::basis, NOISE_BASIS_IDS,
              static_cast<uint8_t>(math::NoiseBasis::SIMPLEX)});
};
static_assert(sample_crossing_defaults_match<ProjectedNoiseSampleParams>());

/** @brief The noise sources' prepared block: the owned noise field plus this
    frame's loop offset. */
struct PreparedNoiseSource {
  const FastNoiseLite *noise; ///< The instance-owned noise field.
  math::Vector loop_offset;   ///< Lattice offset of this frame's loop phase.
};

/** @brief Raw projected-plane noise contour of a noise source block.
 * @param input Projected sample.
 * @param params Noise scale and contrast.
 * @param basis Noise basis.
 * @param prepared Prepared noise generator and loop offset.
 * @return Raw projected-noise field; zero outside the noise plane domain. */
inline float projected_noise_field(const PlaneSample &input,
                                   const Source::NoiseSourceParams &params,
                                   math::NoiseBasis basis,
                                   const PreparedNoiseSource &prepared) {
  return Pattern::plane_noise_contour(*prepared.noise, basis, input.coords,
                                      params.noise_scale, prepared.loop_offset,
                                      params.noise_contrast);
}

/** @brief PLANE→FIELD crossing: the projected-plane noise contour source. */
struct SampleProjectedNoise : PhaseClockModel<NoisePhaseState>,
                              PlanarFieldFinish<SampleProjectedNoise>,
                              SampleCoverageEdgeDistance {
  static constexpr const char *ID =
      Source::ProjectedNoiseSourceParams::OPERATOR_ID;
  static constexpr const char *NAME = "Projected Noise";
  using Input = PlaneSample;
  using Output = FieldSample;
  using Params = ProjectedNoiseSampleParams;
  using Prepared = PreparedNoiseSource;

  static void init(State &state, InstanceId id) { init_noise_phase(state, id); }
  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &state) {
    check_sample_topology(params.weight_mode, params.coverage_mode);
    check_noise_basis(params.basis);
    return {&state.noise, math::noise_projected_loop_offset(state.phase)};
  }
  /** @brief Samples projected noise before crossing weights are applied.
   * @param input Projected sample.
   * @param params Noise scale, contrast and basis.
   * @param prepared Prepared noise generator and loop offset.
   * @return Raw projected-noise field. */
  static float sample(const PlaneSample &input, const Params &params,
                      const Prepared &prepared) {
    return projected_noise_field(
        input, params, static_cast<math::NoiseBasis>(params.basis), prepared);
  }
};

/** @brief SPHERE→FIELD crossing using the canonical spherical noise kernel. */
struct SampleSphericalNoise : PhaseClockModel<NoisePhaseState> {
  static constexpr const char *ID =
      Source::SphericalNoiseSourceParams::OPERATOR_ID;
  static constexpr const char *NAME = "Spherical Noise";
  using Input = SphereSample;
  using Output = FieldSample;
  using Params = Source::SphericalNoiseSourceParams;
  using Prepared = Pattern::SphereNoise::Prepared;

  static void init(State &state, InstanceId id) { init_noise_phase(state, id); }
  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &state) {
    return Pattern::SphereNoise::prepare(Source::sphere_noise_recipe(params),
                                         {state.phase}, state.noise);
  }
  static FieldSample run(const SphereSample &input, const FrameContext &,
                         const Params &, const Prepared &prepared) {
    return Kernel::sample(
        input, Pattern::SphereNoise::sample(
                   Pattern::SphereDirection::admit(input.dir), prepared));
  }
};

/** @brief SPHERE→FIELD crossing using the canonical spherical cell kernel. */
struct SampleSphericalCells : StatelessModel {
  static constexpr const char *ID =
      Source::SphericalCellsSourceParams::OPERATOR_ID;
  static constexpr const char *NAME = "Spherical Cells";
  using Input = SphereSample;
  using Output = FieldSample;
  using Params = Source::SphericalCellsSourceParams;
  using Prepared = Pattern::SphereCells::Prepared;

  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &) {
    return Pattern::SphereCells::prepare(params);
  }
  static FieldSample run(const SphereSample &input, const FrameContext &,
                         const Params &, const Prepared &prepared) {
    return Kernel::sample(
        input, Pattern::SphereCells::sample(
                   Pattern::SphereDirection::admit(input.dir), prepared));
  }

  /// Convention the default output supplies.
  static constexpr auto FRAGMENT_OUTPUT = FragmentConvention::CURVE;
  /// Borders supply curves and cells supply regions.
  static constexpr FragmentSource FRAGMENTS{
      "output",
      {1, 1},
      [](void *, bool) {},
      [](const void *params) {
        return static_cast<const Params *>(params)->output ==
                       static_cast<uint8_t>(Pattern::SphereCellOutput::CELLS)
                   ? FragmentConvention::REGION
                   : FragmentConvention::CURVE;
      },
      [](void *, bool, const uint8_t *prepared) -> const void * {
        return prepared;
      },
      [](const void *in, void *out, const FrameContext &, const void *,
         const uint8_t *prepared) {
        const auto &input = *static_cast<const SphereSample *>(in);
        const auto &binding =
            *std::launder(reinterpret_cast<const FragmentBinding *>(
                prepared - sizeof(FragmentBinding)));
        Pattern::SphereCells::Registers registers;
        FieldSample sample = Kernel::sample(
            input,
            Pattern::SphereCells::sample(
                Pattern::SphereDirection::admit(input.dir),
                *std::launder(reinterpret_cast<const Prepared *>(prepared)),
                &registers));
        sample.value =
            binding(sample.value, {input.dir, registers.v0, registers.v1,
                                   registers.v2, registers.v3});
        ::new (out) LayeredFieldSample(sample);
      }};
};

/** @brief SPHERE→FIELD crossing using the canonical spherical Truchet kernel. */
struct SampleSphericalTruchet : StatelessModel {
  static constexpr const char *ID =
      Source::SphericalTruchetSourceParams::OPERATOR_ID;
  static constexpr const char *NAME = "Spherical Truchet";
  using Input = SphereSample;
  using Output = LayeredFieldSample;
  using Params = Source::SphericalTruchetSourceParams;
  using Prepared = Pattern::SphereTruchet::Prepared;

  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &) {
    return Pattern::SphereTruchet::prepare(params);
  }
  static LayeredFieldSample run(const SphereSample &input, const FrameContext &,
                                const Params &, const Prepared &prepared) {
    const auto sampled = Pattern::SphereTruchet::sample(
        Pattern::SphereDirection::admit(input.dir), prepared);
    return Source::ribbon_layers(input, sampled);
  }

  /// Convention the default output supplies.
  static constexpr auto FRAGMENT_OUTPUT = FragmentConvention::CURVE;
  /// Ribbons supply curves and regions supply regions.
  static constexpr FragmentSource FRAGMENTS{
      "output",
      {1, 1},
      [](void *, bool) {},
      [](const void *params) {
        return static_cast<const Params *>(params)->output ==
                       static_cast<uint8_t>(
                           Pattern::SphereTruchetOutput::REGIONS)
                   ? FragmentConvention::REGION
                   : FragmentConvention::CURVE;
      },
      [](void *, bool, const uint8_t *prepared) -> const void * {
        return prepared;
      },
      [](const void *in, void *out, const FrameContext &, const void *,
         const uint8_t *prepared) {
        const auto &input = *static_cast<const SphereSample *>(in);
        const auto &binding =
            *std::launder(reinterpret_cast<const FragmentBinding *>(
                prepared - sizeof(FragmentBinding)));
        const auto sampled = Pattern::SphereTruchet::sample(
            Pattern::SphereDirection::admit(input.dir),
            *std::launder(reinterpret_cast<const Prepared *>(prepared)),
            [&](float value, const Pattern::SphereTruchet::Registers &hit) {
              return binding(value,
                             {input.dir, hit.v0, hit.v1, hit.v2, hit.v3});
            });
        ::new (out) LayeredFieldSample(Source::ribbon_layers(input, sampled));
      }};
};

/** @brief Instance-local crossing and segment-grid cache for spherical knotwork. */
struct SphericalKnotworkState {
  mutable Pattern::knotwork_detail::FaceWeaveSlots<1>
      crossings{}; ///< Each interpreted endpoint owns a separate state.
  mutable Pattern::knotwork_detail::SectorGridCache
      grids{}; ///< Sector-0 grids.
  mutable Pattern::knotwork_detail::PolygonSolidCache
      solids{}; ///< Solid tables.
};

/** @brief SPHERE→FIELD crossing using the polygon knotwork kernel. */
struct SampleSphericalKnotwork : ValueStateModel<SphericalKnotworkState> {
  static constexpr const char *ID =
      Source::SphericalKnotworkSourceParams::OPERATOR_ID;
  static constexpr const char *NAME = "Spherical Knotwork";
  using Input = SphereSample;
  using Output = LayeredFieldSample;
  using Params = Source::SphericalKnotworkSourceParams;
  using Prepared = Pattern::SphereKnotwork::Prepared;
  /// Convention the default output supplies.
  static constexpr auto FRAGMENT_OUTPUT = FragmentConvention::CLOSED_CURVE;
  /// Retained and current geometry.
  using Cache = Pattern::SphereKnotwork::MetricCache;
  /// Geometry for a program with no temporal storage.
  using FixedCache = Pattern::SphereKnotwork::MetricSlots<1>;
  static_assert(std::is_trivially_destructible_v<Cache> &&
                std::is_trivially_destructible_v<FixedCache>);
  static_assert(sizeof(Cache) <= sizeof(State) &&
                alignof(Cache) <= alignof(State));

  /// The column image of a clockless source has no state of its own.
  static constexpr FragmentSource FRAGMENTS{
      "output",
      {sizeof(FixedCache), alignof(FixedCache)},
      [](void *storage, bool temporal) {
        if (temporal)
          ::new (storage) Cache{};
        else
          ::new (storage) FixedCache{};
      },
      [](const void *params) {
        return Source::knotwork_fragment(*static_cast<const Params *>(params));
      },
      [](void *storage, bool temporal,
         const uint8_t *prepared) -> const void * {
        const auto &geometry =
            *std::launder(reinterpret_cast<const Prepared *>(prepared));
        return temporal
                   ? &static_cast<Cache *>(storage)->prepare(geometry)
                   : &static_cast<FixedCache *>(storage)->prepare(geometry);
      },
      [](const void *in, void *out, const FrameContext &, const void *params,
         const uint8_t *prepared) {
        const auto &input = *static_cast<const SphereSample *>(in);
        const auto &geometry =
            *std::launder(reinterpret_cast<const Prepared *>(prepared));
        if (Source::knotwork_fragment(*static_cast<const Params *>(params)) ==
            FragmentConvention::NONE) {
          ::new (out) LayeredFieldSample(Source::ribbon_layers(
              input,
              Pattern::SphereKnotwork::sample(
                  Pattern::SphereDirection::from_unit(input.dir), geometry)));
          return;
        }
        const auto &binding =
            *std::launder(reinterpret_cast<const FragmentBinding *>(
                prepared - sizeof(FragmentBinding)));
        ::new (out) LayeredFieldSample(Source::sample_strands(
            input, geometry,
            static_cast<const Pattern::SphereKnotwork::Metrics *>(
                binding.metrics),
            binding));
      }};

  /** @brief Leaves the clone's caches empty until its next prepare.
   * @return Status::OK. */
  static Status migrate(State &, const State &, InstanceId) {
    return Status::OK;
  }

  static void advance(State &, const Params &) {}

  static Prepared prepare(const FrameContext &, const Params &params,
                          const State &state) {
    return Prepared(params, state.crossings, state.solids, &state.grids);
  }
  static LayeredFieldSample run(const SphereSample &input, const FrameContext &,
                                const Params &, const Prepared &prepared) {
    const auto sampled = Pattern::SphereKnotwork::sample(
        Pattern::SphereDirection::from_unit(input.dir), prepared);
    return Source::ribbon_layers(input, sampled);
  }
};

} // namespace Op

} // namespace Interp

} // namespace Pullback

#endif // HS_ENABLE_CHAIN_INTERPRETER
