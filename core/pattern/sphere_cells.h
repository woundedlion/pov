/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_cells.h
 * @brief Scalar spherical Voronoi patterns over canonical point layouts. */

#include "core/math/scalar_noise.h"
#include "core/math/scalar_kernels.h"
#include <array>
#include <span>

#include "core/math/spherical.h"
#include "core/mesh/solid_tables.h"
#include "core/pattern/field.h"

namespace Pattern {

/** @brief Seed layout of a spherical cell pattern. */
enum class SphereCellLayout : uint8_t {
  TETRAHEDRON,
  CUBE,
  OCTAHEDRON,
  DODECAHEDRON,
  ICOSAHEDRON,
  FIBONACCI,
  SCATTERED
};

/** @brief Scalar drawn inside each spherical Voronoi cell. */
enum class SphereCellOutput : uint8_t { BORDERS, CENTERS, CELL_VALUE };

/** @brief Passive spherical cell controls. */
struct SphereCellsParams {
  constexpr bool operator==(const SphereCellsParams &) const = default;

  float count = 42.0f; ///< Rounded seed count for generated layouts.
  float seed = 0.0f; ///< Rounded seed for scattered positions and cell values.
  float line_thickness = 0.06f; ///< Border half-width in mean cell spacings.
  float line_softness = 0.025f; ///< Border fade width in mean cell spacings.
  uint8_t layout =
      static_cast<uint8_t>(SphereCellLayout::ICOSAHEDRON); ///< Seed layout.
  uint8_t output =
      static_cast<uint8_t>(SphereCellOutput::BORDERS); ///< Scalar output.
};

/** @brief Exact spherical Voronoi cells with frame-prepared seed positions. */
struct SphereCells {
  using Coordinate = SphereDirection;      ///< Admitted unit direction.
  using Params = SphereCellsParams;        ///< Seed layout and scalar controls.
  static constexpr size_t MAX_CELLS = 128; ///< Maximum prepared seed count.

  /** @brief Immutable seed positions and output controls. */
  struct Prepared {
    std::array<math::Vector, MAX_CELLS> centers{}; ///< Unit seed positions.
    uint32_t count = 0;                            ///< Active seed positions.
    uint32_t seed = 0;                             ///< Cell-value hash stream.
    float distance_scale = 1.0f; ///< Inverse square root of mean cell area.
    float line_thickness = 0.0f; ///< Border half-width in mean cell spacings.
    float line_softness = 0.0f;  ///< Border fade width in mean cell spacings.
    SphereCellOutput output = SphereCellOutput::BORDERS; ///< Scalar output.

    /** @brief Constructs empty prepared storage. */
    Prepared() = default;
    /** @brief Builds seed positions directly in the result storage.
     * @param params Seed and output controls. */
    explicit Prepared(const Params &params);
  };

  /** @brief Checks the finite bounded cell recipe.
   * @param params Seed and output controls.
   * @return Whether preparation admits the recipe. */
  static bool valid(const Params &params) {
    return parameter_in_range(params.count, MIN_SPHERE_CELL_COUNT,
                              static_cast<float>(MAX_CELLS)) &&
           parameter_in_range(params.seed, SPHERE_CELL_SEED) &&
           parameter_in_range(params.line_thickness,
                              SPHERE_CELL_LINE_THICKNESS) &&
           parameter_in_range(params.line_softness,
                              SPHERE_CELL_LINE_SOFTNESS) &&
           params.layout <= static_cast<uint8_t>(SphereCellLayout::SCATTERED) &&
           params.output <= static_cast<uint8_t>(SphereCellOutput::CELL_VALUE);
  }

  /** @brief Resolves the canonical or generated unit seed positions.
   * @param params Seed and output controls.
   * @return Immutable cell pattern. */
  static Prepared prepare(const Params &params) { return Prepared(params); }

  /** @brief Samples the cell borders, center falloff or stable cell value.
   * @param coordinate Unit sphere direction.
   * @param prepared Immutable cell pattern.
   * @return Scalar in [-1, 1]. */
  static float sample(const Coordinate &coordinate, const Prepared &prepared) {
    HS_AUDIT_CHECK(prepared.count >= 4 && prepared.count <= MAX_CELLS);
    const auto &point = coordinate.value();
    size_t nearest = 0;
    float nearest_distance = math::distance_squared(point, prepared.centers[0]);
    for (size_t index = 1; index < prepared.count; ++index) {
      const float distance =
          math::distance_squared(point, prepared.centers[index]);
      if (distance < nearest_distance) {
        nearest = index;
        nearest_distance = distance;
      }
    }
    if (prepared.output == SphereCellOutput::CELL_VALUE)
      return 2.0f *
                 math::hash01(static_cast<uint32_t>(nearest), prepared.seed) -
             1.0f;
    if (prepared.output == SphereCellOutput::CENTERS) {
      const float distance =
          math::angle_between(point, prepared.centers[nearest]) *
          prepared.distance_scale;
      return 1.0f - 2.0f * hs::clamp(distance, 0.0f, 1.0f);
    }
    float edge_sine = 1.0f;
    for (size_t index = 0; index < prepared.count; ++index) {
      if (index == nearest)
        continue;
      const auto normal = prepared.centers[nearest] - prepared.centers[index];
      const float length_squared = math::dot(normal, normal);
      if (length_squared < math::EPS_NORMALIZE_SQ)
        continue;
      const float sine = math::dot(point, normal) / sqrtf(length_squared);
      edge_sine = fminf(edge_sine, sine);
    }
    const float distance =
        asinf(hs::clamp(edge_sine, 0.0f, 1.0f)) * prepared.distance_scale;
    return 1.0f - 2.0f * math::smooth_ramp(prepared.line_thickness,
                                           prepared.line_thickness +
                                               prepared.line_softness,
                                           distance);
  }
};

inline SphereCells::Prepared::Prepared(const Params &params) {
  HS_CHECK(valid(params), "sphere cells: invalid parameters");
  seed = static_cast<uint32_t>(lroundf(params.seed));
  output = static_cast<SphereCellOutput>(params.output);
  line_thickness = params.line_thickness;
  line_softness = params.line_softness;
  std::span<const math::Vector> solid;
  switch (static_cast<SphereCellLayout>(params.layout)) {
  case SphereCellLayout::TETRAHEDRON:
    solid = Solids::Tetrahedron::vertices;
    break;
  case SphereCellLayout::CUBE:
    solid = Solids::Cube::vertices;
    break;
  case SphereCellLayout::OCTAHEDRON:
    solid = Solids::Octahedron::vertices;
    break;
  case SphereCellLayout::DODECAHEDRON:
    solid = Solids::Dodecahedron::vertices;
    break;
  case SphereCellLayout::ICOSAHEDRON:
    solid = Solids::Icosahedron::vertices;
    break;
  case SphereCellLayout::FIBONACCI:
  case SphereCellLayout::SCATTERED:
    break;
  }
  if (!solid.empty()) {
    count = static_cast<uint32_t>(solid.size());
    std::copy(solid.begin(), solid.end(), centers.begin());
  } else {
    count = static_cast<uint32_t>(lroundf(params.count));
    hs::Pcg32 random(seed);
    for (size_t index = 0; index < count; ++index) {
      centers[index] =
          params.layout == static_cast<uint8_t>(SphereCellLayout::FIBONACCI)
              ? math::fib_spiral(static_cast<int>(count), 0.5f,
                                 static_cast<int>(index))
              : math::random_vector(random);
    }
  }
  distance_scale = sqrtf(static_cast<float>(count) / (4.0f * math::PI_F));
}

} // namespace Pattern
