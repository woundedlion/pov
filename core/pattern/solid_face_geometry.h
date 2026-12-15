/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file solid_face_geometry.h
 * @brief Face planes and antipodal selectors for spherical patterns. */

#include <array>
#include <cstddef>
#include <cstdint>

#include "core/mesh/mesh.h"
#include "core/platform/attributes.h"

namespace Pattern::solid_face_detail {

/// Outward plane and selector of a convex solid face.
struct FacePlane {
  math::Vector center;   ///< Mean of the face vertices.
  math::Vector normal;   ///< Outward unit normal.
  float height;          ///< Plane distance along the normal.
  math::Vector selector; ///< Normal divided by height.
};

/**
 * @param mesh Convex solid enclosing the origin.
 * @param face_start Offset of the first face index.
 * @param sides Number of vertices on the face.
 * @return Outward face plane and its selector.
 */
HS_FLASH_MEMBER inline FacePlane face_plane(const PolyMesh &mesh,
                                            size_t face_start, uint8_t sides) {
  math::Vector center(0.0f, 0.0f, 0.0f);
  for (uint8_t k = 0; k < sides; ++k)
    center = center + mesh.vertices[mesh.faces[face_start + k]];
  center = center * (1.0f / static_cast<float>(sides));

  math::Vector normal(0.0f, 0.0f, 0.0f);
  for (uint8_t k = 0; k < sides; ++k) {
    const math::Vector &a = mesh.vertices[mesh.faces[face_start + k]];
    const math::Vector &b =
        mesh.vertices[mesh.faces[face_start + ((k + 1) % sides)]];
    normal = normal + math::cross(a - center, b - center);
  }
  if (math::dot(normal, center) < 0.0f)
    normal = normal * -1.0f;
  normal = normal.normalized();

  const float height = math::dot(normal, center);
  return {center, normal, height, normal * (1.0f / height)};
}

/**
 * @tparam SelectorAt Callable taking a face index and returning its selector.
 * @tparam PAIR_CAP Capacity of the output pair table.
 * @param selector_at Accessor for the distinct face selectors.
 * @param num_faces Number of selectors, at most 2 * PAIR_CAP.
 * @param antipodes Output face pairs in selector order.
 * @return Pair count, or zero if the selectors are not fully paired.
 */
template <typename SelectorAt, size_t PAIR_CAP>
HS_FLASH_MEMBER inline uint8_t pair_antipodal_selectors(
    SelectorAt selector_at, size_t num_faces,
    std::array<std::array<uint8_t, 2>, PAIR_CAP> &antipodes) {
  if ((num_faces & 1u) != 0u)
    return 0u;
  uint8_t pair_count = 0u;
  for (size_t f = 0; f < num_faces; ++f) {
    const math::Vector sf = selector_at(f);
    const float tol_sq = 1.0e-6f * math::dot(sf, sf);
    size_t g = 0;
    for (; g < num_faces; ++g) {
      const math::Vector sum = sf + selector_at(g);
      if (math::dot(sum, sum) < tol_sq)
        break;
    }
    if (g == num_faces)
      return 0u;
    if (f < g)
      antipodes[pair_count++] = {static_cast<uint8_t>(f),
                                 static_cast<uint8_t>(g)};
  }
  return pair_count * 2u == num_faces ? pair_count : 0u;
}

/** @brief Face selected by the largest directional projection. */
struct NearestFace {
  uint8_t index;    ///< Face index.
  float projection; ///< Direction dotted with the face selector.
};

/** @brief Finds the face reached first by a ray from the solid's centre.
 * @tparam SelectorAt Callable returning a selector for a face index.
 * @tparam PAIR_CAP Capacity of the antipodal pair table.
 * @param dir Ray direction.
 * @param selector_at Accessor for the face selectors.
 * @param antipodes Table of opposite face pairs.
 * @param pair_count Number of pairs, zero for an unpaired solid.
 * @param face_count Number of faces.
 * @return The face and its directional projection. */
template <typename SelectorAt, size_t PAIR_CAP>
HS_HOT_INLINE NearestFace
nearest_face(const math::Vector &dir, SelectorAt selector_at,
             const std::array<std::array<uint8_t, 2>, PAIR_CAP> &antipodes,
             uint8_t pair_count, uint8_t face_count) {
  if (pair_count != 0) {
    // Resolve the sign and fetch the opposite face only for the winning pair.
    size_t best = 0;
    const auto dot_at = [&](size_t pair) HS_HOT_INLINE {
      return math::dot(dir, selector_at(antipodes[pair][0]));
    };
    float projection = dot_at(0);
    const auto consider = [&](size_t pair, float d) HS_HOT_INLINE {
      if (fabsf(d) > fabsf(projection)) {
        projection = d;
        best = pair;
      }
    };
    // Overlap independent dot products, retaining first-face wins on ties.
    size_t pair = 1;
    for (; pair + 1 < pair_count; pair += 2) {
      const float a = dot_at(pair);
      const float b = dot_at(pair + 1);
      consider(pair, a);
      consider(pair + 1, b);
    }
    if (pair < pair_count)
      consider(pair, dot_at(pair));
    return {antipodes[best][projection < 0.0f], fabsf(projection)};
  }

  NearestFace nearest{0, math::dot(dir, selector_at(0))};
  for (uint8_t face = 1; face < face_count; ++face) {
    const float d = math::dot(dir, selector_at(face));
    if (d > nearest.projection)
      nearest = {face, d};
  }
  return nearest;
}

} // namespace Pattern::solid_face_detail
