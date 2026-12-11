/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for pattern parameter and state guards. */

#include "tests/death/context.h"
#include "core/pattern/sphere_knotwork.h"
#include "core/pattern/sphere_truchet.h"
#include "core/render/pullback/source.h"

namespace hs_test::death_tests {

/** @brief Spherical cells reject an unknown layout ID. */
inline void case_pattern_sphere_cells_invalid_prepare() {
  Pattern::SphereCells::Params params;
  (void)Pattern::SphereCells::prepare(params);
  death_admitted();
  params.layout = 255;
  (void)Pattern::SphereCells::prepare(params);
}

/** @brief Spherical knotwork rejects an unknown motif. */
inline void case_pattern_sphere_knotwork_invalid_motif() {
  Pattern::SphereKnotwork::Params params;
  params.motif = opaque<uint8_t>(
      static_cast<uint8_t>(Pattern::KnotworkMotif::HELIX_BRAID) + 1);
  (void)Pattern::SphereKnotwork::prepare(params);
}

/** @brief Spherical knotwork ID outputs require a strand ID cache. */
inline void case_pattern_sphere_knotwork_missing_id_cache() {
  Pattern::SphereKnotwork::Params params;
  params.output = static_cast<uint8_t>(Pattern::KnotworkOutput::STRAND_ID);
  static Pattern::knotwork_detail::FaceWeaveCache crossings{};
  static Pattern::knotwork_detail::PolygonSolidCache solids{};
  Pattern::SphereKnotwork::Prepared prepared;
  prepared.reset(params, crossings, solids, nullptr, nullptr);
}

/** @brief Pullback SphericalKnotwork rejects a frame without a source store. */
inline void case_pattern_sphere_knotwork_missing_source_store() {
  struct Frame {
    const void *source_store = nullptr;
    Pullback::Source::SphericalKnotworkSourceParams params{};
  };
  struct State {
    using Binding = void;
    using FrameState = Frame;
    static const Pullback::Source::SphericalKnotworkSourceParams &
    params(const Frame &frame) {
      return frame.params;
    }
  };
  Frame frame{};
  (void)Pullback::Source::SphericalKnotwork<State>::prepare(frame);
}

/** @brief Spherical Truchet rejects an unknown style. */
inline void case_pattern_sphere_truchet_invalid_style() {
  Pattern::SphereTruchet::Params params;
  params.style = opaque<uint8_t>(
      static_cast<uint8_t>(Pattern::SphereTruchetStyle::SEEDED) + 1);
  (void)Pattern::SphereTruchet::prepare(params);
}

/** @brief Directional sine preparation rejects a zero-length axis. */
inline void case_pattern_sine_invalid_axis() {
  Pattern::SineParams params;
  (void)Pattern::DirectionalSine::prepare(params, {});
  death_admitted();
  params.axis = math::Vector(0.0f, 0.0f, 0.0f);
  (void)Pattern::DirectionalSine::prepare(params, {});
}
/** @brief Directional sine advance rejects an infinite phase. */
inline void case_pattern_sine_invalid_state() {
  const Pattern::SineParams params;
  (void)Pattern::DirectionalSine::advance({}, params);
  death_admitted();
  (void)Pattern::DirectionalSine::advance(
      {std::numeric_limits<float>::infinity()}, params);
}
/** @brief Spherical interference advance rejects a zero-length secondary axis. */
inline void case_pattern_interference_invalid_advance() {
  Pattern::InterferenceParams params;
  (void)Pattern::SphereInterference::advance({}, params);
  death_admitted();
  params.axis_b = math::Vector(0.0f, 0.0f, 0.0f);
  (void)Pattern::SphereInterference::advance({}, params);
}
/** @brief Spherical interference preparation rejects a negative secondary frequency. */
inline void case_pattern_interference_invalid_prepare() {
  Pattern::InterferenceParams params;
  (void)Pattern::SphereInterference::prepare(params, {});
  death_admitted();
  params.frequency_b = -1.0f;
  (void)Pattern::SphereInterference::prepare(params, {});
}
/** @brief Spherical grid advance rejects a zero-length secondary axis. */
inline void case_pattern_grid_invalid_advance() {
  Pattern::GridParams params;
  (void)Pattern::SphereSmoothGrid::advance({}, params);
  death_admitted();
  params.axis_b = math::Vector(0.0f, 0.0f, 0.0f);
  (void)Pattern::SphereSmoothGrid::advance({}, params);
}
/** @brief Spherical grid preparation rejects a zero-length secondary axis. */
inline void case_pattern_grid_invalid_prepare() {
  Pattern::GridParams params;
  (void)Pattern::SphereSmoothGrid::prepare(params, {});
  death_admitted();
  params.axis_b = math::Vector(0.0f, 0.0f, 0.0f);
  (void)Pattern::SphereSmoothGrid::prepare(params, {});
}
/** @brief Spherical noise advance rejects NaN speed. */
inline void case_pattern_noise_invalid_advance() {
  Pattern::NoiseParams params;
  (void)Pattern::SphereNoise::advance({}, params);
  death_admitted();
  params.speed = std::numeric_limits<float>::quiet_NaN();
  (void)Pattern::SphereNoise::advance({}, params);
}
/** @brief Spherical noise preparation requires a positive scale. */
inline void case_pattern_noise_invalid_prepare() {
  Pattern::NoiseParams params;
  const FastNoiseLite generator;
  (void)Pattern::SphereNoise::prepare(params, {}, generator);
  death_admitted();
  params.scale = 0.0f;
  (void)Pattern::SphereNoise::prepare(params, {}, generator);
}
/** @brief Planar interference advance rejects an infinite speed. */
inline void case_pattern_radian_invalid_advance() {
  Pattern::PlaneInterference::Params params;
  (void)Pattern::PlaneInterference::advance({}, params);
  death_admitted();
  params.speed = std::numeric_limits<float>::infinity();
  (void)Pattern::PlaneInterference::advance({}, params);
}
/** @brief Planar interference preparation rejects phase beyond the wrapped interval. */
inline void case_pattern_radian_invalid_prepare() {
  Pattern::PlaneInterference::Params params;
  (void)Pattern::PlaneInterference::prepare(params, {});
  death_admitted();
  (void)Pattern::PlaneInterference::prepare(params, {0.0f, 0.0f, 100.0f});
}
/** @brief Planar bands reject an infinite angle. */
inline void case_pattern_bands_invalid_prepare() {
  Pattern::PlaneBands::Params params;
  (void)Pattern::PlaneBands::prepare(params, {});
  death_admitted();
  params.angle = std::numeric_limits<float>::infinity();
  (void)Pattern::PlaneBands::prepare(params, {});
}
/** @brief A planar spiral rejects a negative arm count. */
inline void case_pattern_spiral_invalid_prepare() {
  Pattern::PlaneSpiral::Params params;
  (void)Pattern::PlaneSpiral::prepare(params, {});
  death_admitted();
  params.arms = -1.0f;
  (void)Pattern::PlaneSpiral::prepare(params, {});
}
/** @brief Tessellation preparation rejects a negative cell radius. */
inline void case_pattern_tessellation_invalid_prepare() {
  using Cells = Pattern::PlaneTessellation<Pattern::TessellationKind::SQUARE,
                                           Pattern::TessellationFill::CELLS>;
  Cells::Params params;
  (void)Cells::prepare(params, {});
  death_admitted();
  params.cell_radius = -1.0f;
  (void)Cells::prepare(params, {});
}
/** @brief Planar noise advance rejects an infinite clock value. */
inline void case_pattern_plane_noise_invalid_advance() {
  Pattern::PlaneNoise::Params params;
  (void)Pattern::PlaneNoise::advance({}, params);
  death_admitted();
  (void)Pattern::PlaneNoise::advance({std::numeric_limits<float>::infinity()},
                                     params);
}
/** @brief Planar noise preparation rejects an unknown basis. */
inline void case_pattern_plane_noise_invalid_prepare() {
  Pattern::PlaneNoise::Params params;
  const FastNoiseLite generator;
  (void)Pattern::PlaneNoise::prepare(params, {}, generator,
                                     math::NoiseBasis::SIMPLEX);
  death_admitted();
  (void)Pattern::PlaneNoise::prepare(params, {}, generator,
                                     static_cast<math::NoiseBasis>(3));
}

/** @brief Sphere direction admission rejects an infinite vector. */
inline void case_pattern_direction_infinite() {
  (void)Pattern::SphereDirection::from(math::Vector(opaque(INFINITY), 0, 0));
}

/** @brief A spherical sample direction cannot be the zero vector. */
inline void case_pattern_direction_invalid() {
  (void)Pattern::SphereDirection::from(math::Vector(opaque(0.0f), 0.0f, 0.0f));
}

/** @brief A cube LUT cannot project the zero vector. */
inline void case_pattern_cube_invalid_direction() {
  (void)Pattern::prepare_sphere_lut_sample(
      math::Vector(opaque(0.0f), 0.0f, 0.0f));
}

} // namespace hs_test::death_tests
