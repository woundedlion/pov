/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <array>
#include "core/render/filter/world_orient.h"
#include "core/render/filter/world_replicate.h"
#include "core/math/geometry.h"
#include "core/color/color.h"

/**
 * @file world_vertex_replicate.h
 * @brief Filter::World::VertexReplicate: emits one copy of the geometry per
 * vertex of a solid, rotated from the first vertex onto each.
 */

namespace Filter {
namespace World {

/**
 * @brief Replicates geometry onto the vertices of a solid.
 * @tparam N Number of copies, one per vertex.
 * @details Precomputes rotation quaternions from vertex[0] to each other vertex.
 * Every copy carries the source age unchanged (replication is spatial).
 */
template <int N>
class VertexReplicate : public SelectedCopy<VertexReplicate<N>> {
  static_assert(N > 0, "VertexReplicate requires at least one vertex");

public:
  static constexpr bool rigid_world_transform = true; ///< Preserves geodesics.
  /**
   * @brief Builds from a vertex array, precomputing rotations vertices[0] → each.
   * @tparam VertexArray Sized, indexable container of at least N unit vectors.
   * @param vertices Vertex positions; rotations map vertices[0] onto each
   * vertex. The first N are used; traps when shorter or not unit length.
   */
  template <typename VertexArray> VertexReplicate(const VertexArray &vertices) {
    set_vertices(vertices);
  }

  /**
   * @brief Rebuilds the rotations from a new vertex array.
   * @tparam VertexArray Sized, indexable container of at least N unit vectors.
   * @param vertices Vertex positions; rotations map vertices[0] onto each
   * vertex. The first N are used; traps when shorter or not unit length.
   */
  template <typename VertexArray>
  void set_vertices(const VertexArray &vertices) {
    HS_CHECK(std::size(vertices) >= static_cast<size_t>(N),
             "VertexReplicate: vertex array is smaller than replica count");
    for (int i = 0; i < N; ++i)
      rotations[i] = math::make_rotation(vertices[0], vertices[i]);
  }

  /** @brief Number of independently walked spatial copies.
   * @return Available spatial copy count. */
  int copy_count() const { return N; }

  /** @brief The pose a scan pulls pixel directions back through.
   * @param copy Copy index in [0, N).
   * @param poses Receives the copy's rotation.
   * @return 1. */
  int pose_history(int copy, math::Quaternion *poses) const {
    poses[0] = rotations[copy];
    return 1;
  }

  /**
   * @brief Emits one rotated copy of the point per stored vertex rotation.
   * @param v World-space point to replicate.
   * @param color Source color, forwarded unchanged to every copy.
   * @param age Temporal age channel (frames), shared by every copy.
   * @param alpha Blend alpha in [0, 1], forwarded unchanged.
   * @tparam PassFnT Downstream callback type.
   * @param pass Downstream 3D callback.
   */
  template <typename PassFnT>
  void plot(const math::Vector &v, const ::Pixel &color, float age, float alpha,
            PassFnT &&pass) {
    for (int i = 0; i < N; ++i) {
      pass(math::rotate(v, rotations[i]), color, age, alpha);
    }
  }

  /**
   * @brief Re-emits a clip-cull edge under every stored vertex rotation.
   * @tparam FwdFn Downstream cull continuation
   *         `bool(const Vector&, const Vector&, const Basis*)`.
   * @param a,b Edge endpoints in world space (pre-rotation).
   * @param pb Optional planar basis, rotated alongside the endpoints.
   * @param forward Tail-of-pipeline cull continuation.
   * @return True if any vertex copy of the edge could intersect the clip band.
   * @details Mirrors plot().
   */
  template <typename FwdFn>
  bool cull_edge(const math::Vector &a, const math::Vector &b,
                 const math::Basis *pb, FwdFn &&forward) const {
    for (int i = 0; i < N; ++i) {
      if (forward_rotated_edge(a, b, pb, rotations[i], forward))
        return true;
    }
    return false;
  }

private:
  friend class SelectedCopy<VertexReplicate<N>>;

  /** @brief Transforms a point into the selected copy.
   * @param v Source point.
   * @return Selected copy position. */
  HS_HOT_INLINE math::Vector selected_point(const math::Vector &v) const {
    return math::rotate(v, rotations[this->selected_copy]);
  }

  std::array<math::Quaternion, N>
      rotations; /**< Rotation from vertices[0] to each vertex. */
};

} // namespace World
} // namespace Filter
