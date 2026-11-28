/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file chamber_noise_cache.h
 * @brief Retained noise samples over a gnomonic chart of a lens chamber. */

#include "core/math/reflection_group.h"
#include "core/render/pullback/modulation.h"

namespace Pullback::Modulation {

/** @brief Exact component equality of two quaternions.
 * @param a First quaternion.
 * @param b Second quaternion.
 * @return Whether every component compares equal. */
HS_HOT_INLINE inline bool exact_same(const math::Quaternion &a,
                                     const math::Quaternion &b) {
  return a.r == b.r && a.v.x == b.v.x && a.v.y == b.v.y && a.v.z == b.v.z;
}

/** @brief Gnomonic chart frame and tangent-plane bounds over one chamber.
 * @details Chart point (u, v) is the direction u * u_axis + axis + v * v_axis
 * in lens-output coordinates; the three axes are orthonormal and
 * right-handed. */
struct ChamberGeometry {
  math::Vector u_axis{1.0f, 0.0f, 0.0f}; ///< Chart x direction.
  math::Vector axis{0.0f, 1.0f, 0.0f};   ///< Chart centre.
  math::Vector v_axis{0.0f, 0.0f, 1.0f}; ///< Chart y direction.
  float u_min = 0.0f;                    ///< Lower u bound.
  float u_max = 0.0f;                    ///< Upper u bound.
  float v_min = 0.0f;                    ///< Lower v bound.
  float v_max = 0.0f;                    ///< Upper v bound.
};

namespace ChamberDetail {
/** @brief Tangent-plane padding around a chamber's vertices. */
inline constexpr float MARGIN = 0.004f;

/** @brief Compile-time unit vector.
 * @param v Nonzero vector.
 * @return v / |v|. */
consteval math::Vector unit(const math::Vector &v) {
  return v * (1.0f / math::constexpr_sqrt(math::dot(v, v)));
}

/** @brief Compile-time ceiling of a nonnegative value.
 * @param x Nonnegative value.
 * @return Smallest integer not below x. */
consteval int ceiling(float x) {
  const int floor = static_cast<int>(x);
  return static_cast<float>(floor) < x ? floor + 1 : floor;
}
} // namespace ChamberDetail

/**
 * @brief Chart about the vertex centroid of a three-mirror chamber.
 * @param mirrors Inward unit normals of the chamber walls.
 * @return Frame and padded tangent bounds of the chamber's vertices.
 */
consteval ChamberGeometry
chamber_geometry(const std::array<math::Vector, 3> &mirrors) {
  std::array<math::Vector, 3> corners{};
  for (int i = 0; i < 3; ++i) {
    auto corner = math::cross(mirrors[(i + 1) % 3], mirrors[(i + 2) % 3]);
    if (math::dot(corner, mirrors[i]) < 0.0f)
      corner = corner * -1.0f;
    corners[i] = ChamberDetail::unit(corner);
  }
  ChamberGeometry chart;
  chart.axis = ChamberDetail::unit(corners[0] + corners[1] + corners[2]);
  chart.u_axis = ChamberDetail::unit(
      corners[0] - chart.axis * math::dot(corners[0], chart.axis));
  chart.v_axis = math::cross(chart.u_axis, chart.axis);
  chart.u_min = chart.v_min = 1e30f;
  chart.u_max = chart.v_max = -1e30f;
  for (const auto &corner : corners) {
    const float depth = math::dot(corner, chart.axis);
    const float u = math::dot(corner, chart.u_axis) / depth;
    const float v = math::dot(corner, chart.v_axis) / depth;
    chart.u_min = u < chart.u_min ? u : chart.u_min;
    chart.u_max = u > chart.u_max ? u : chart.u_max;
    chart.v_min = v < chart.v_min ? v : chart.v_min;
    chart.v_max = v > chart.v_max ? v : chart.v_max;
  }
  chart.u_min -= ChamberDetail::MARGIN;
  chart.u_max += ChamberDetail::MARGIN;
  chart.v_min -= ChamberDetail::MARGIN;
  chart.v_max += ChamberDetail::MARGIN;
  return chart;
}

/** @brief Dodecahedral chamber charted about its five-fold vertex. */
inline constexpr ChamberGeometry DODECAHEDRAL_CHAMBER = {
    .u_min = -0.002f, .u_max = 0.385f, .v_min = -0.002f, .v_max = 0.622f};
/** @brief Tetrahedral chamber chart. */
inline constexpr ChamberGeometry TETRAHEDRAL_CHAMBER =
    chamber_geometry(lenses::TETRAHEDRAL_MIRRORS);
/** @brief Octahedral chamber chart. */
inline constexpr ChamberGeometry OCTAHEDRAL_CHAMBER =
    chamber_geometry(lenses::OCTAHEDRAL_MIRRORS);
/** @brief Triangular-prism chamber chart. */
inline constexpr ChamberGeometry TRIANGULAR_PRISM_CHAMBER =
    chamber_geometry(lenses::TRIANGULAR_PRISM_MIRRORS);
/** @brief Square-prism chamber chart. */
inline constexpr ChamberGeometry SQUARE_PRISM_CHAMBER =
    chamber_geometry(lenses::SQUARE_PRISM_MIRRORS);
/** @brief Pentagonal-prism chamber chart. */
inline constexpr ChamberGeometry PENTAGONAL_PRISM_CHAMBER =
    chamber_geometry(lenses::PENTAGONAL_PRISM_MIRRORS);
/** @brief Hexagonal-prism chamber chart. */
inline constexpr ChamberGeometry HEXAGONAL_PRISM_CHAMBER =
    chamber_geometry(lenses::HEXAGONAL_PRISM_MIRRORS);
/** @brief Octagonal-prism chamber chart. */
inline constexpr ChamberGeometry OCTAGONAL_PRISM_CHAMBER =
    chamber_geometry(lenses::OCTAGONAL_PRISM_MIRRORS);
/** @brief Azimuthal twelfth-turn wedge, charted within 60 degrees of the
 * equator; directions nearer the poles take the direct fallback. */
inline constexpr ChamberGeometry AZIMUTHAL_WEDGE_CHAMBER = {
    .u_axis = {-0.2588190451f, 0.0f, 0.9659258263f},
    .axis = {0.9659258263f, 0.0f, 0.2588190451f},
    .v_axis = {0.0f, 1.0f, 0.0f},
    .u_min = -0.2679491924f - ChamberDetail::MARGIN,
    .u_max = 0.2679491924f + ChamberDetail::MARGIN,
    .v_min = -1.7320508076f,
    .v_max = 1.7320508076f};

/** @brief Qualified envelope shared by every chamber chart. */
struct ChamberQualification {
  /// Noise scale at which the dodecahedral chart's pitch was qualified.
  static constexpr float QUALIFIED_SCALE = 2.4029531f;
  /// Largest tangent-plane cell edge, in noise lattice units.
  static constexpr float LATTICE_PITCH =
      QUALIFIED_SCALE *
      (DODECAHEDRAL_CHAMBER.v_max - DODECAHEDRAL_CHAMBER.v_min) / 23.0f;
  /// Largest cached clock step.
  static constexpr float MAX_CLOCK_STEP = 0.00021f;
  /// Squared quaternion step bound at the qualified scale.
  static constexpr float QUALIFIED_PROJECTION_STEP_SQ = 4e-6f;
};

/** @brief Compile-time sized chart of one chamber for noise up to a scale.
 * @tparam GEOMETRY Chart frame and bounds.
 * @tparam SCALE Largest cached noise scale; smaller values select the
 *         qualified scale. */
template <const ChamberGeometry &GEOMETRY, float SCALE>
struct ChamberChart : ChamberQualification {
  /// Largest noise scale the chart resolves.
  static constexpr float MAX_SCALE =
      SCALE > QUALIFIED_SCALE ? SCALE : QUALIFIED_SCALE;
  static constexpr float U_MIN = GEOMETRY.u_min; ///< Lower u bound.
  static constexpr float U_MAX = GEOMETRY.u_max; ///< Upper u bound.
  static constexpr float V_MIN = GEOMETRY.v_min; ///< Lower v bound.
  static constexpr float V_MAX = GEOMETRY.v_max; ///< Upper v bound.
  /// Chart samples along u.
  static constexpr int U_STEPS =
      ChamberDetail::ceiling((U_MAX - U_MIN) * MAX_SCALE / LATTICE_PITCH -
                             1e-3f) +
      1;
  /// Chart samples along v.
  static constexpr int V_STEPS =
      ChamberDetail::ceiling((V_MAX - V_MIN) * MAX_SCALE / LATTICE_PITCH -
                             1e-3f) +
      1;
  /// Squared quaternion step bound scaled to the largest noise scale.
  static constexpr float MAX_PROJECTION_STEP_SQ =
      QUALIFIED_PROJECTION_STEP_SQ * (QUALIFIED_SCALE / MAX_SCALE) *
      (QUALIFIED_SCALE / MAX_SCALE);
  /// Whether the chart frame differs from the lens-output frame.
  static constexpr bool ROTATED = GEOMETRY.u_axis.x != 1.0f ||
                                  GEOMETRY.axis.y != 1.0f ||
                                  GEOMETRY.v_axis.z != 1.0f;
  /// Rotation taking chart coordinates to lens-output coordinates.
  static constexpr math::Quaternion FRAME = [] {
    const auto &u = GEOMETRY.u_axis, &a = GEOMETRY.axis, &v = GEOMETRY.v_axis;
    const float trace = u.x + a.y + v.z;
    if (trace > 0.0f) {
      const float s = 2.0f * math::constexpr_sqrt(trace + 1.0f);
      return math::Quaternion(0.25f * s, (a.z - v.y) / s, (v.x - u.z) / s,
                              (u.y - a.x) / s);
    }
    if (u.x > a.y && u.x > v.z) {
      const float s = 2.0f * math::constexpr_sqrt(1.0f + u.x - a.y - v.z);
      return math::Quaternion((a.z - v.y) / s, 0.25f * s, (a.x + u.y) / s,
                              (v.x + u.z) / s);
    }
    if (a.y > v.z) {
      const float s = 2.0f * math::constexpr_sqrt(1.0f + a.y - u.x - v.z);
      return math::Quaternion((v.x - u.z) / s, (a.x + u.y) / s, 0.25f * s,
                              (v.y + a.z) / s);
    }
    const float s = 2.0f * math::constexpr_sqrt(1.0f + v.z - u.x - a.y);
    return math::Quaternion((u.y - a.x) / s, (v.x + u.z) / s, (v.y + a.z) / s,
                            0.25f * s);
  }();
  static_assert(U_STEPS >= 2 && V_STEPS >= 2);

  /** @brief Inverse column projection into chart coordinates.
   * @param projection Column projection orientation.
   * @return Rotation from projection-local directions to the chart. */
  HS_HOT_INLINE static math::Quaternion
  to_chart(const math::Quaternion &projection) {
    if constexpr (ROTATED)
      return (projection * FRAME).conjugate();
    else
      return projection.conjugate();
  }
};

/** @brief Dodecahedral chart at the qualified scale. */
using DodecahedralChamberChart = ChamberChart<DODECAHEDRAL_CHAMBER, 0.0f>;
static_assert(DodecahedralChamberChart::U_STEPS == 16 &&
              DodecahedralChamberChart::V_STEPS == 24 &&
              !DodecahedralChamberChart::ROTATED);

/** @brief Base of every chamber patch; frame views borrow patches through it. */
struct ChamberSamples {};

/** @brief One immutable endpoint sampled on a chamber chart.
 * @tparam Chart Chart bounds, resolution and frame. */
template <typename Chart> struct ChamberChartPatch : ChamberSamples {
  using ChartType = Chart;                       ///< Chart of the samples.
  static constexpr int U_STEPS = Chart::U_STEPS; ///< Chart samples along u.
  static constexpr int V_STEPS = Chart::V_STEPS; ///< Chart samples along v.
  static constexpr float U_MIN = Chart::U_MIN;   ///< Lower u bound.
  static constexpr float U_MAX = Chart::U_MAX;   ///< Upper u bound.
  static constexpr float V_MIN = Chart::V_MIN;   ///< Lower v bound.
  static constexpr float V_MAX = Chart::V_MAX;   ///< Upper v bound.
  std::array<float, U_STEPS * V_STEPS> values{}; ///< Row-major scalar samples.
  Pattern::NoiseParams recipe{};                 ///< Baked source recipe.
  math::Quaternion projection; ///< Endpoint projection orientation.
  float phase = 0.0f;          ///< Endpoint source clock.
  int32_t seed = 0;            ///< Endpoint generator seed.
  bool active = false;         ///< Whether samples have been published.

  /** @brief Tests whether the chart resolves a direct-noise recipe.
   * @param config Authored direct-noise controls.
   * @return Whether this source admits chamber caching. */
  static bool eligible(const Config &config) { return admits(config); }

  /** @brief Tests clock seams and antipodal projection steps.
   * @param a_phase Previous clock in [0, 1).
   * @param a Previous projection.
   * @param b_phase Current clock in [0, 1).
   * @param b Current projection.
   * @return Whether interpolation stays inside the cache step envelope. */
  static bool continuous(float a_phase, const math::Quaternion &a,
                         float b_phase, const math::Quaternion &b) {
    return within_steps(a_phase, a, b_phase, b);
  }

  /** @brief Exact identity of the source and endpoint projection.
   * @param source Immutable direct source.
   * @param orientation Expected projection.
   * @return Whether this patch still describes that endpoint. */
  bool matches(const Prepared &source,
               const math::Quaternion &orientation) const {
    return describes<ChamberChartPatch>(source, orientation);
  }

  /** @brief Bakes an endpoint without changing its direct source policy.
   * @param source Immutable prepared noise.
   * @param orientation Endpoint projection orientation. */
  HS_FLASH_MEMBER void bake(const Prepared &source,
                            const math::Quaternion &orientation) {
    if constexpr (Chart::ROTATED)
      sample_chart(source, orientation * Chart::FRAME);
    else
      sample_chart(source, orientation);
    recipe = source.config.noise;
    seed = source.config.seed;
    phase = source.state.phase.phase_turns;
    projection = orientation;
    active = true;
  }

  /** @brief Samples noise at every chart point.
   * @param source Immutable prepared noise.
   * @param to_source Rotation from chart coordinates to the noise frame. */
  __attribute__((always_inline)) void
  sample_chart(const Prepared &source, const math::Quaternion &to_source) {
    const auto &noise = std::get<0>(source.source);
    for (int y = 0; y < V_STEPS; ++y) {
      const float v = V_MIN + (V_MAX - V_MIN) * y / (V_STEPS - 1);
      for (int x = 0; x < U_STEPS; ++x) {
        const float u = U_MIN + (U_MAX - U_MIN) * x / (U_STEPS - 1);
        const math::Vector chamber = math::Vector(u, 1.0f, v).normalized();
        const auto coordinate =
            Pattern::SphereDirection::admit(math::rotate(chamber, to_source));
        values[y * U_STEPS + x] = Pattern::bounded_scalar(
            Pattern::SphereNoise::sample(coordinate, noise));
      }
    }
  }

  /** @brief Recipe admission shared by every patch type.
   * @param config Authored direct-noise controls.
   * @return Whether the chart resolves the recipe. */
  __attribute__((always_inline)) static bool admits(const Config &config) {
    return config.enabled &&
           config.version == ColorModulation::RECIPE_VERSION &&
           config.source == Pattern::SourceKind::NOISE &&
           config.evaluation == Pattern::Evaluation::DIRECT &&
           config.noise.variant == Pattern::NoiseVariant::CONFIGURED_SINGLE &&
           config.noise.scale <= Chart::MAX_SCALE;
  }

  /** @brief Step envelope shared by every patch type.
   * @param a_phase Previous clock in [0, 1).
   * @param a Previous projection.
   * @param b_phase Current clock in [0, 1).
   * @param b Current projection.
   * @return Whether interpolation stays inside the cache step envelope. */
  __attribute__((always_inline)) static bool
  within_steps(float a_phase, const math::Quaternion &a, float b_phase,
               const math::Quaternion &b) {
    float delta = b_phase - a_phase;
    if (delta > 0.5f)
      delta -= 1.0f;
    if (delta < -0.5f)
      delta += 1.0f;
    const auto difference = a.v - b.v;
    const auto opposite = a.v + b.v;
    const float distance =
        (a.r - b.r) * (a.r - b.r) + math::dot(difference, difference);
    const float antipodal =
        (a.r + b.r) * (a.r + b.r) + math::dot(opposite, opposite);
    return fabsf(delta) <= Chart::MAX_CLOCK_STEP &&
           fminf(distance, antipodal) <= Chart::MAX_PROJECTION_STEP_SQ;
  }

  /** @brief Endpoint identity shared by every patch type.
   * @tparam Self Patch type whose recipe admission applies.
   * @param source Immutable direct source.
   * @param orientation Expected projection.
   * @return Whether this patch still describes that endpoint. */
  template <typename Self>
  __attribute__((always_inline)) bool
  describes(const Prepared &source, const math::Quaternion &orientation) const {
    return active && Self::eligible(source.config) &&
           recipe == source.config.noise && seed == source.config.seed &&
           phase == source.state.phase.phase_turns &&
           exact_same(projection, orientation);
  }

  /** @brief Bilinear scalar at admitted chart coordinates.
   * @param x Lower horizontal sample index.
   * @param y Lower vertical sample index.
   * @param u Horizontal interpolation weight.
   * @param v Vertical interpolation weight.
   * @return Baked scalar. */
  HS_HOT_INLINE float sample(int x, int y, float u, float v) const {
    const float a =
        hs::lerp(values[y * U_STEPS + x], values[y * U_STEPS + x + 1], u);
    const float b = hs::lerp(values[(y + 1) * U_STEPS + x],
                             values[(y + 1) * U_STEPS + x + 1], u);
    return hs::lerp(a, b, v);
  }
};

/** @brief Endpoint patch over the dodecahedral chart, with non-template
 *  entry points. */
struct ChamberNoisePatch : ChamberChartPatch<DodecahedralChamberChart> {
  /** @brief Tests whether the chart resolves a direct-noise recipe.
   * @param config Authored direct-noise controls.
   * @return Whether this source admits chamber caching. */
  static bool eligible(const Config &config) { return admits(config); }

  /** @brief Tests clock seams and antipodal projection steps.
   * @param a_phase Previous clock in [0, 1).
   * @param a Previous projection.
   * @param b_phase Current clock in [0, 1).
   * @param b Current projection.
   * @return Whether interpolation stays inside the cache step envelope. */
  static bool continuous(float a_phase, const math::Quaternion &a,
                         float b_phase, const math::Quaternion &b) {
    return within_steps(a_phase, a, b_phase, b);
  }

  /** @brief Exact identity of the source and endpoint projection.
   * @param source Immutable direct source.
   * @param orientation Expected projection.
   * @return Whether this patch still describes that endpoint. */
  bool matches(const Prepared &source,
               const math::Quaternion &orientation) const {
    return describes<ChamberNoisePatch>(source, orientation);
  }

  /** @brief Bakes an endpoint without changing its direct source policy.
   * @param source Immutable prepared noise.
   * @param orientation Endpoint projection orientation. */
  HS_FLASH_MEMBER void bake(const Prepared &source,
                            const math::Quaternion &orientation) {
    const auto &noise = std::get<0>(source.source);
    for (int y = 0; y < V_STEPS; ++y) {
      const float v = V_MIN + (V_MAX - V_MIN) * y / (V_STEPS - 1);
      for (int x = 0; x < U_STEPS; ++x) {
        const float u = U_MIN + (U_MAX - U_MIN) * x / (U_STEPS - 1);
        const math::Vector chamber = math::Vector(u, 1.0f, v).normalized();
        const auto coordinate =
            Pattern::SphereDirection::admit(math::rotate(chamber, orientation));
        values[y * U_STEPS + x] = Pattern::bounded_scalar(
            Pattern::SphereNoise::sample(coordinate, noise));
      }
    }
    recipe = source.config.noise;
    seed = source.config.seed;
    phase = source.state.phase.phase_turns;
    projection = orientation;
    active = true;
  }
};

/** @brief Endpoint patch type of a chart.
 * @tparam Chart Chart of the samples. */
template <typename Chart>
using ChamberPatchFor =
    std::conditional_t<std::is_same_v<Chart, DodecahedralChamberChart>,
                       ChamberNoisePatch, ChamberChartPatch<Chart>>;

/** @brief A borrowed patch with its expected immutable orientation. */
struct ChamberNoiseView {
  /// Retained runtime-owned samples, of the frame's `ChamberPatchFor` type.
  const ChamberSamples *patch = nullptr;
  math::Quaternion projection; ///< Expected endpoint orientation.
};

/** @brief Alternating endpoint storage for the chamber noise approximation.
 * @tparam Chart Chart of the retained samples. */
template <typename Chart> struct ChamberNoiseCache {
  using Patch = ChamberPatchFor<Chart>; ///< Endpoint samples.
  std::array<Patch, 2> patches{};       ///< Retained and current endpoints.
  uint8_t slot = 0;                     ///< Current endpoint slot.
  math::Quaternion observed_projection; ///< Last observed endpoint orientation.
  float observed_phase = 0.0f;          ///< Last observed endpoint clock.
  bool observed = false; ///< Whether the preceding observation was eligible.
  bool accepted = false; ///< Whether that observation admitted a bake.

  /** @brief Reuses a matching endpoint or replaces the noncurrent slot.
   * @param source Immutable direct noise source.
   * @param orientation Endpoint projection orientation.
   * @return Current published samples, or an inactive view. */
  ChamberNoiseView prepare(const Prepared &source,
                           const math::Quaternion &orientation) {
    const float phase = source.state.phase.phase_turns;
    if (!Patch::eligible(source.config) || !(phase >= 0.0f && phase < 1.0f)) {
      observed = false;
      return {};
    }
    const bool repeated = observed && observed_phase == phase &&
                          exact_same(observed_projection, orientation);
    if (patches[slot].matches(source, orientation)) {
      if (!repeated || !accepted) {
        observed_projection = orientation;
        observed_phase = phase;
        observed = true;
        accepted = true;
      }
      return {&patches[slot], orientation};
    }
    if (repeated && !accepted)
      return {};
    accepted =
        !observed || Patch::continuous(observed_phase, observed_projection,
                                       phase, orientation);
    observed_projection = orientation;
    observed_phase = phase;
    observed = true;
    if (!accepted)
      return {};
    slot ^= 1;
    patches[slot].bake(source, orientation);
    return {&patches[slot], orientation};
  }
};

/** @brief Samples two endpoint patches at one column's chamber coordinate.
 * @tparam Patch Endpoint patch type of the chart.
 * @param sphere Projection-local sphere direction.
 * @param to_chamber Column's inverse projection into chart coordinates.
 * @param previous Previous endpoint patch.
 * @param current Current endpoint patch.
 * @param fraction Column fraction in [0, 1].
 * @param scalar Receives the interpolated scalar on success.
 * @return Whether the direction lies inside the retained chart. */
template <typename Patch>
HS_HOT_INLINE inline bool
sample_chamber_noise(const math::Vector &sphere,
                     const math::Quaternion &to_chamber, const Patch &previous,
                     const Patch &current, float fraction, float &scalar) {
  const math::Vector chamber = math::rotate(sphere, to_chamber);
  if (!(chamber.y > 0.0f))
    return false;
  const float inverse = 1.0f / chamber.y;
  const float u = chamber.x * inverse;
  const float v = chamber.z * inverse;
  if (!(u >= Patch::U_MIN && u <= Patch::U_MAX && v >= Patch::V_MIN &&
        v <= Patch::V_MAX))
    return false;
  const float x = (u - Patch::U_MIN) *
                  ((Patch::U_STEPS - 1) / (Patch::U_MAX - Patch::U_MIN));
  const float y = (v - Patch::V_MIN) *
                  ((Patch::V_STEPS - 1) / (Patch::V_MAX - Patch::V_MIN));
  const int ix = std::min(static_cast<int>(x), Patch::U_STEPS - 2);
  const int iy = std::min(static_cast<int>(y), Patch::V_STEPS - 2);
  scalar = hs::lerp(previous.sample(ix, iy, x - ix, y - iy),
                    current.sample(ix, iy, x - ix, y - iy), fraction);
  return true;
}

} // namespace Pullback::Modulation
