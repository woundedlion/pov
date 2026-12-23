/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_cells.h
 * @brief Scalar spherical Voronoi patterns over canonical point layouts. */

#include "core/math/scalar_noise.h"
#include "core/math/scalar_kernels.h"
#include <algorithm>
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

/** @brief Geometry a spherical cell pattern lights. */
enum class SphereCellOutput : uint8_t { BORDERS, CELLS };

/** @brief Passive spherical cell controls. */
struct SphereCellsParams {
  constexpr bool operator==(const SphereCellsParams &) const = default;

  float count = 42.0f;          ///< Rounded seed count for generated layouts.
  float seed = 0.0f;            ///< Rounded seed for scattered positions.
  float line_thickness = 0.06f; ///< Border half-width in mean cell spacings.
  float line_softness = 0.025f; ///< Border fade width in mean cell spacings.
  uint8_t layout =
      static_cast<uint8_t>(SphereCellLayout::ICOSAHEDRON); ///< Seed layout.
  uint8_t output =
      static_cast<uint8_t>(SphereCellOutput::BORDERS); ///< Lit geometry.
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
    float distance_scale = 1.0f; ///< Inverse square root of mean cell area.
    float line_thickness = 0.0f; ///< Border half-width in mean cell spacings.
    float line_softness = 0.0f;  ///< Border fade width in mean cell spacings.
    SphereCellOutput output = SphereCellOutput::BORDERS; ///< Lit geometry.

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
           parameter_in_range(params.seed, PATTERN_SEED) &&
           parameter_in_range(params.line_thickness,
                              SPHERE_CELL_LINE_THICKNESS) &&
           parameter_in_range(params.line_softness,
                              SPHERE_CELL_LINE_SOFTNESS) &&
           params.layout <= static_cast<uint8_t>(SphereCellLayout::SCATTERED) &&
           params.output <= static_cast<uint8_t>(SphereCellOutput::CELLS);
  }

  /** @brief Resolves the canonical or generated unit seed positions.
   * @param params Seed and output controls.
   * @return Immutable cell pattern. */
  static Prepared prepare(const Params &params) { return Prepared(params); }

  /** @brief Curve or region registers at a sample. */
  struct Registers {
    float v0; ///< Border progress, or cell depth.
    float v1; ///< Border arc length, or depth times the cell inradius.
    float v2; ///< Border pair plus progress, or seed index.
    float v3; ///< Normalized border pair, or normalized seed index.
  };

  /** @brief Samples the cell borders or the depth of each cell.
   * @param coordinate Unit sphere direction.
   * @param prepared Immutable cell pattern.
   * @param registers Receives the lit geometry's registers when non-null.
   * @return Scalar in [-1, 1]. */
  static float sample(const Coordinate &coordinate, const Prepared &prepared,
                      Registers *registers = nullptr) {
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
    // Border sine as edge_dot / sqrt(edge_length_squared).
    float edge_dot = 1.0f;
    float edge_length_squared = 1.0f;
    const bool measure_cell =
        registers != nullptr && prepared.output == SphereCellOutput::CELLS;
    float min_chord_squared = 4.0f;
    size_t neighbor = nearest;
    for (size_t index = 0; index < prepared.count; ++index) {
      if (index == nearest)
        continue;
      const auto normal = prepared.centers[nearest] - prepared.centers[index];
      const float length_squared = math::dot(normal, normal);
      if (length_squared < math::EPS_NORMALIZE_SQ)
        continue;
      if (measure_cell)
        min_chord_squared = std::min(min_chord_squared, length_squared);
      const float dot = fmaxf(math::dot(point, normal), 0.0f);
      if (dot * dot * edge_length_squared <
          edge_dot * edge_dot * length_squared) {
        edge_dot = dot;
        edge_length_squared = length_squared;
        neighbor = index;
      }
    }
    const float edge_sine = edge_dot / sqrtf(edge_length_squared);
    const float border = asinf(hs::clamp(edge_sine, 0.0f, 1.0f));
    if (prepared.output == SphereCellOutput::CELLS) {
      const float center =
          math::angle_between(point, prepared.centers[nearest]);
      const float depth =
          border + center > 0.0f
              ? hs::clamp(border / (border + center), 0.0f, 1.0f)
              : 1.0f;
      if (registers != nullptr) {
        const float inradius = asinf(0.5f * sqrtf(min_chord_squared));
        *registers = {depth, depth * inradius, static_cast<float>(nearest),
                      static_cast<float>(nearest) /
                          static_cast<float>(prepared.count - 1)};
      }
      return 2.0f * depth - 1.0f;
    }
    if (registers != nullptr)
      *registers = border_registers(point, prepared, nearest, neighbor);
    const float distance = border * prepared.distance_scale;
    return 1.0f - 2.0f * math::smooth_ramp(prepared.line_thickness,
                                           prepared.line_thickness +
                                               prepared.line_softness,
                                           distance);
  }

private:
  /** @brief Locates a point's foot on the border between two seeds.
   * @param point Unit sample direction.
   * @param prepared Immutable cell pattern.
   * @param first One seed of the border.
   * @param second Its neighbor across the border.
   * @return Curve registers of the border arc. */
  static Registers border_registers(const math::Vector &point,
                                    const Prepared &prepared, size_t first,
                                    size_t second) {
    const size_t low = std::min(first, second);
    const size_t high = std::max(first, second);
    const size_t count = prepared.count;
    const float pair =
        static_cast<float>(low * count - low * (low + 1) / 2 + high - low - 1);
    const float pairs = static_cast<float>(count * (count - 1) / 2);
    const Registers none{0.0f, 0.0f, pair, pair / (pairs - 1.0f)};
    const auto axis =
        (prepared.centers[low] - prepared.centers[high]).normalized();
    const auto foot = point - axis * math::dot(point, axis);
    if (math::dot(foot, foot) < math::EPS_NORMALIZE_SQ || low == high)
      return none;
    const auto along = foot.normalized();
    const auto across = math::cross(axis, along);
    float start = -math::PI_F;
    float end = math::PI_F;
    for (size_t index = 0; index < count; ++index) {
      if (index == low || index == high)
        continue;
      const auto wall = prepared.centers[low] - prepared.centers[index];
      const float bearing =
          atan2f(math::dot(across, wall), math::dot(along, wall));
      start = std::max(start, bearing - 0.5f * math::PI_F);
      end = std::min(end, bearing + 0.5f * math::PI_F);
    }
    const float length = end - start;
    if (length <= 0.0f)
      return none;
    const float progress = hs::clamp(-start / length, 0.0f, 1.0f);
    return {progress, progress * length, piece_register(pair, progress),
            none.v3};
  }
};

inline SphereCells::Prepared::Prepared(const Params &params) {
  HS_CHECK(valid(params), "sphere cells: invalid parameters");
  const auto seed = static_cast<uint32_t>(lroundf(params.seed));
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
