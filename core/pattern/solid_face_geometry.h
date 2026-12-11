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

} // namespace Pattern::solid_face_detail
