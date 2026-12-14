/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_tiling_edges.h @brief Sphere tiling edge queries. */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

#include "core/math/cube_projection.h"
#include "core/math/rotation_math.h"
#include "core/math/scalar_kernels.h"
#include "core/math/vector.h"
#include "core/platform/attributes.h"

namespace Pullback::Source {

/// Finite great-circle arc oriented from the lower vertex index.
struct SphereTilingEdge {
  uint16_t a;          ///< Start vertex.
  uint16_t b;          ///< End vertex.
  math::Vector normal; ///< Arc plane normal.
  math::Vector from_a; ///< Arc tangent at the start.
  math::Vector from_b; ///< Reverse arc tangent at the end.
  float inv_length;    ///< Reciprocal angular length, or zero for a point.
};

/** @brief Arc record of the edge between two unit vertices.
 * @param first Lower vertex index.
 * @param last Upper vertex index.
 * @param vertices Unit vertex directions.
 * @return The oriented arc, or a point record when the vertices coincide. */
inline SphereTilingEdge
make_tiling_edge(uint16_t first, uint16_t last,
                 std::span<const math::Vector> vertices) {
  const auto &from = vertices[first];
  const auto &to = vertices[last];
  const auto cross = math::cross(from, to);
  const float length = cross.length();
  if (length > 0.0f) {
    const auto normal = cross / length;
    const float arc = atan2f(length, math::dot(from, to));
    return {first,
            last,
            normal,
            math::cross(normal, from),
            math::cross(to, normal),
            1.0f / arc};
  }
  return {first, last, {}, {}, {}, 0.0f};
}

/// Edge palette coordinate and coverage.
struct SphereTilingEdgeValue {
  float value;    ///< Arc fraction.
  float coverage; ///< Coverage after applying width and softness.
};

/// Prepared angular limits for an edge and its inward coverage fade.
struct SphereTilingEdgeBand {
  float inner;        ///< Angular distance where the inward fade starts.
  float outer;        ///< Angular half-width beyond which coverage is zero.
  float sine_squared; ///< Squared sine of the outer angle.

  /** @brief Prepares an inward coverage fade within the edge half-width.
   * @param line_thickness Full edge width in degrees.
   * @param line_softness Total fade width in degrees, clamped to the edge. */
  SphereTilingEdgeBand(float line_thickness, float line_softness);
};

namespace tiling_edges_detail {

/** @brief Converts unit-sphere angular separation to squared chord distance.
 * @param angle Central angle in radians.
 * @return Squared Euclidean distance between the directions. */
inline float chord_squared(float angle) {
  const float half = sinf(0.5f * angle);
  return 4.0f * half * half;
}

/** @brief Converts squared chord distance to unit-sphere angular separation.
 * @param distance_squared Nonnegative squared Euclidean distance, capped at 4.
 * @return Central angle in radians. */
inline float chord_angle(float distance_squared) {
  return 2.0f * asinf(0.5f * sqrtf(std::min(4.0f, distance_squared)));
}

/** @brief Finds the grid cell containing a dominant cube-face projection.
 * @param point Dominant face and its projected coordinates.
 * @param steps Positive cell count along one face axis.
 * @return Flattened cell index in face, row, column order. */
inline int cell_at(const math::CubeFaceProjection &point, int steps) {
  const auto [face, u, v, major] = point;
  const float half_steps = 0.5f * steps;
  const float scale = half_steps / major;
  const auto x =
      hs::clamp(static_cast<int>(u * scale + half_steps), 0, steps - 1);
  const auto y =
      hs::clamp(static_cast<int>(v * scale + half_steps), 0, steps - 1);
  return (face * steps + y) * steps + x;
}

/** @brief Projects a direction and finds its cubemap cell.
 * @param direction Nonzero query direction.
 * @param steps Positive cell count along one face axis.
 * @return Flattened cell index in face, row, column order. */
inline int cell_at(const math::Vector &direction, int steps) {
  return cell_at(math::project_cube_face(direction), steps);
}

/** @brief Tests whether the projected direction lies between the arc endpoints.
 * @param edge Oriented finite arc.
 * @param direction Unit query direction.
 * @return True if the arc has positive length and contains the projected foot. */
inline bool projects_to_arc(const SphereTilingEdge &edge,
                            const math::Vector &direction) {
  return edge.inv_length > 0.0f && math::dot(edge.from_a, direction) >= 0.0f &&
         math::dot(edge.from_b, direction) >= 0.0f;
}

/** @brief Measures distance to the nearer arc endpoint.
 * @param edge Arc with vertex indices into @p vertices.
 * @param direction Unit query direction.
 * @param vertices Unit vertex directions.
 * @return Squared chord distance to the nearer endpoint. */
inline float endpoint_chord_squared(const SphereTilingEdge &edge,
                                    const math::Vector &direction,
                                    std::span<const math::Vector> vertices) {
  return std::min(math::distance_squared(direction, vertices[edge.a]),
                  math::distance_squared(direction, vertices[edge.b]));
}

/** @brief Measures distance to the nearest point on a finite arc.
 * @param edge Arc with vertex indices into @p vertices.
 * @param direction Unit query direction.
 * @param vertices Unit vertex directions.
 * @return Squared chord distance to the projected foot or the closer endpoint. */
inline float edge_chord_squared(const SphereTilingEdge &edge,
                                const math::Vector &direction,
                                std::span<const math::Vector> vertices) {
  if (projects_to_arc(edge, direction)) {
    const float sine = math::dot(edge.normal, direction);
    const float sine_sq = std::min(1.0f, sine * sine);
    return 2.0f * sine_sq / (1.0f + sqrtf(1.0f - sine_sq));
  }
  return endpoint_chord_squared(edge, direction, vertices);
}

/** @brief Finds the palette coordinate along an oriented arc.
 * @param edge Arc with vertex indices into @p vertices.
 * @param direction Unit query direction.
 * @param vertices Unit vertex directions.
 * @param narrow Permits a small-angle approximation for the projected arc position.
 * @param interior Whether the far endpoint test is already satisfied.
 * @return Arc fraction in [0, 1], using the nearer end outside the arc and zero for point edges. */
inline float edge_position(const SphereTilingEdge &edge,
                           const math::Vector &direction,
                           std::span<const math::Vector> vertices,
                           bool narrow = false, bool interior = false) {
  if (edge.inv_length == 0.0f)
    return 0.0f;
  const float from_start = math::dot(edge.from_a, direction);
  const float start_dot = math::dot(vertices[edge.a], direction);
  if (from_start > 0.0f &&
      (interior || math::dot(edge.from_b, direction) > 0.0f)) {
    float angle;
    if (narrow && from_start <= 0.25f * start_dot) {
      const float t = from_start / start_dot;
      const float t2 = t * t;
      // The first omitted atan term is at most 0.25^11 / 11 radians.
      angle = t * (1.0f +
                   t2 * (-1.0f / 3.0f +
                         t2 * (1.0f / 5.0f + t2 * (-1.0f / 7.0f + t2 / 9.0f))));
    } else
      angle = atan2f(from_start, start_dot);
    return hs::clamp(angle * edge.inv_length, 0.0f, 1.0f);
  }
  return start_dot >= math::dot(vertices[edge.b], direction) ? 0.0f : 1.0f;
}

/** @brief Conservative squared-plane-sine cutoff for the best arc distance.
 * @param best Squared sine of the current distance limit.
 * @return Plane limit with rounding slack. */
HS_HOT_INLINE inline float candidate_plane_limit(float best) {
  return best * 1.00001f + 1.0e-9f;
}

/** @brief Measures the squared sine of the nearest distance to an arc.
 * @param edge Arc with vertex indices into @p vertices.
 * @param direction Unit query direction.
 * @param vertices Unit vertex directions.
 * @param plane Squared sine of the distance to the arc's great circle.
 * @param interior Whether the arc contains every projected foot in the cell.
 * @return Squared sine of the distance within the admitted band. */
HS_HOT_INLINE inline float
candidate_distance(const SphereTilingEdge &edge, const math::Vector &direction,
                   std::span<const math::Vector> vertices, float plane,
                   bool interior) {
  float distance = plane;
  if (!interior && !projects_to_arc(edge, direction)) {
    const float chord =
        std::min(2.0f, endpoint_chord_squared(edge, direction, vertices));
    distance = chord * (1.0f - 0.25f * chord);
  }
  return distance;
}

/** @brief Finishes the selected arc sample.
 * @param edge Arc with vertex indices into @p vertices.
 * @param direction Unit query direction.
 * @param vertices Unit vertex directions.
 * @param band Prepared edge width and fringe.
 * @param distance_squared Squared sine of the distance to the arc.
 * @param narrow Permits small-angle approximations within the narrow band.
 * @param interior Whether the arc contains every projected foot in the cell.
 * @return Arc palette coordinate and coverage. */
HS_HOT_INLINE inline SphereTilingEdgeValue
finish_edge(const SphereTilingEdge &edge, const math::Vector &direction,
            std::span<const math::Vector> vertices,
            const SphereTilingEdgeBand &band, float distance_squared,
            bool narrow = false, bool interior = false) {
  const float sine = sqrtf(distance_squared);
  const float angle =
      narrow ? sine * (1.0f + distance_squared / 6.0f) : asinf(sine);
  const float distance = std::min(band.outer, angle);
  return {edge_position(edge, direction, vertices, narrow, interior),
          1.0f - math::smooth_ramp(band.inner, band.outer, distance)};
}

} // namespace tiling_edges_detail

inline SphereTilingEdgeBand::SphereTilingEdgeBand(float line_thickness,
                                                  float line_softness) {
  constexpr float DEGREES_TO_RADIANS = math::PI_F / 180.0f;
  const float half_width_degrees = 0.5f * line_thickness;
  inner = fmaxf(0.0f, half_width_degrees - 0.5f * line_softness) *
          DEGREES_TO_RADIANS;
  outer = half_width_degrees * DEGREES_TO_RADIANS;
  const float sine = sinf(outer);
  sine_squared = sine * sine;
}

/// Narrow-band cubemap shared by the denser baked solids.
struct SphereTilingNarrowIndex {
  static constexpr int STEPS = 48; ///< Cells along one cube face axis.
  static constexpr float OUTER =
      1.5f * (math::PI_F / 180.0f); ///< Outer angle limit.
  static constexpr uint16_t INTERIOR =
      0x4000; ///< Arc contains every projected foot.
  static constexpr uint16_t LAST = 0x8000; ///< Last candidate in the cell.
  std::span<const uint16_t> cells; ///< Empty, single candidate, or list index.
  std::span<const uint16_t> candidates; ///< Multi-edge lists with flagged IDs.

  /** @brief Looks up the grid cell for the narrow-band index.
   * @param projection Dominant cube face and projected coordinates.
   * @return Flattened cell index in the narrow-band cubemap. */
  static int cell_for(const math::CubeFaceProjection &projection) {
    return tiling_edges_detail::cell_at(projection, STEPS);
  }
};

/// Edge sink that discards the selected edge.
struct IgnoreTilingEdge {
  /** @brief Discards an edge index. */
  void operator()(uint16_t) const {}
};

/// Non-owning cubemap index over projected mesh edges.
struct SphereTilingEdgeView {
  std::span<const math::Vector> vertices;  ///< Unit vertex directions.
  std::span<const SphereTilingEdge> edges; ///< Arcs in vertex index order.
  std::span<const uint32_t> offsets;       ///< Cell offsets into candidate_ids.
  std::span<const uint16_t> candidate_ids; ///< Candidate arc IDs.
  int steps = 0;                           ///< Cells along one cube face axis.
  SphereTilingNarrowIndex narrow{};        ///< Optional narrow-band candidates.

  /** @brief Samples edge color position and coverage.
   * @param unit_direction Direction in the solid frame.
   * @param band Prepared edge width and fringe.
   * @return Edge palette coordinate and coverage. */
  SphereTilingEdgeValue sample(const math::Vector &unit_direction,
                               const SphereTilingEdgeBand &band) const {
    return sample(unit_direction, band,
                  math::project_cube_face(unit_direction));
  }

  /** @brief Samples edges using a shared cube-face projection.
   * @param unit_direction Direction in the solid frame.
   * @param band Prepared edge width and fringe.
   * @param projection Dominant cube face for the unit direction.
   * @return Edge palette coordinate and coverage. */
  SphereTilingEdgeValue
  sample(const math::Vector &unit_direction, const SphereTilingEdgeBand &band,
         const math::CubeFaceProjection &projection) const {
    return sample(unit_direction, band, projection,
                  SphereTilingNarrowIndex::cell_for(projection));
  }

  /** @brief Samples edges using a shared projection and narrow cell.
   * @param unit_direction Direction in the solid frame.
   * @param band Prepared edge width and fringe.
   * @param projection Dominant cube face for the unit direction.
   * @param narrow_cell Cell in the fixed-resolution narrow index.
   * @param found Receives the index of a covering edge.
   * @tparam Found Edge index sink.
   * @details Without a coarse index, band.outer must be at most
   * SphereTilingNarrowIndex::OUTER.
   * @return Edge palette coordinate and coverage. */
  template <typename Found = IgnoreTilingEdge>
  HS_HOT_INLINE SphereTilingEdgeValue
  sample(const math::Vector &unit_direction, const SphereTilingEdgeBand &band,
         const math::CubeFaceProjection &projection, int narrow_cell,
         Found found = {}) const {
    if (edges.empty())
      return {};
    uint16_t direct = 0;
    if (!narrow.cells.empty() && band.outer <= SphereTilingNarrowIndex::OUTER) {
      direct = narrow.cells[narrow_cell];
      if (direct == 0)
        return {};
      constexpr uint16_t SINGLE_INTERIOR =
          SphereTilingNarrowIndex::LAST | SphereTilingNarrowIndex::INTERIOR;
      if ((direct & SINGLE_INTERIOR) == SINGLE_INTERIOR) {
        const uint16_t id = direct & ~SINGLE_INTERIOR;
        const auto &edge = edges[id];
        const float sin_distance = math::dot(edge.normal, unit_direction);
        const float distance = sin_distance * sin_distance;
        if (distance >= band.sine_squared)
          return {};
        found(id);
        return finish(edge, unit_direction, band, distance, true, true);
      }
    }
    return sample_candidates(unit_direction, band, projection, direct, found);
  }

private:
  HS_HOT_INLINE SphereTilingEdgeValue finish(const SphereTilingEdge &edge,
                                             const math::Vector &unit_direction,
                                             const SphereTilingEdgeBand &band,
                                             float distance_squared,
                                             bool use_narrow,
                                             bool interior) const {
    return tiling_edges_detail::finish_edge(edge, unit_direction, vertices,
                                            band, distance_squared, use_narrow,
                                            interior);
  }

  template <typename Found>
  HS_HOT_FLASH_MEMBER SphereTilingEdgeValue sample_candidates(
      const math::Vector &unit_direction, const SphereTilingEdgeBand &band,
      const math::CubeFaceProjection &projection, uint16_t direct,
      Found found) const {
    using namespace tiling_edges_detail;
    std::span<const uint16_t> candidates;
    const bool use_narrow = direct != 0;
    if (use_narrow) {
      if (direct & SphereTilingNarrowIndex::LAST)
        candidates = std::span<const uint16_t>(&direct, 1);
      else
        candidates = narrow.candidates.subspan(direct - 1);
    } else {
      HS_AUDIT_CHECK(!offsets.empty(),
                     "sphere tiling: a wide band requires the coarse index");
      const int cell = cell_at(projection, steps);
      const size_t begin = offsets[cell];
      candidates = candidate_ids.subspan(begin, offsets[cell + 1] - begin);
    }

    // Squared sine orders distances within the admitted band below 90 degrees.
    float best = band.sine_squared;
    float plane_limit = candidate_plane_limit(best);
    const SphereTilingEdge *selected = nullptr;
    bool selected_interior = false;
    const uint16_t interior_flag =
        use_narrow ? SphereTilingNarrowIndex::INTERIOR : 0;
    const uint16_t last_flag = use_narrow ? SphereTilingNarrowIndex::LAST : 0;
    const uint16_t index_mask = ~(interior_flag | last_flag);
    for (uint16_t candidate : candidates) {
      const auto &edge = edges[candidate & index_mask];
      const float sine = math::dot(edge.normal, unit_direction);
      const float plane = sine * sine;
      if (plane <= plane_limit) {
        const bool interior = (candidate & interior_flag) != 0;
        const float distance =
            candidate_distance(edge, unit_direction, vertices, plane, interior);
        if (distance < best) {
          best = distance;
          plane_limit = candidate_plane_limit(best);
          selected = &edge;
          selected_interior = interior;
        }
      }
      if (candidate & last_flag)
        break;
    }
    if (!selected)
      return {};
    found(static_cast<uint16_t>(selected - edges.data()));
    return finish(*selected, unit_direction, band, best, use_narrow,
                  selected_interior);
  }
};

} // namespace Pullback::Source
