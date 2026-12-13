/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file kd_tree.h
 * @brief KDTree and its nearest-point query structures.
 */

#include "core/math/3dmath.h"
#include "core/memory.h"

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

/**
 * @brief A single node of the KDTree.
 */
struct KDNode {
  /**
   * @brief Copy of the split point (not an index into the source array) to
   * avoid lifetime dependence on that array.
   */
  math::Vector point;
  uint16_t original_index = 0; /**< Index of this point in the source array. */
  int16_t axis = 0;            /**< Splitting axis: 0=x, 1=y, 2=z. */
  int16_t left = -1;           /**< Left child node index, or -1 if none. */
  int16_t right = -1;          /**< Right child node index, or -1 if none. */
};

/**
 * @brief A single neighbor returned by KDTree::nearest().
 * @details Carries the squared distance the search already computed.
 */
struct Neighbor {
  math::Vector point;          /**< Copy of the neighbor's position. */
  uint16_t original_index = 0; /**< Index of this point in the source array. */
  float d_sq = 0.0f;           /**< Squared distance from the query point. */
};

/**
 * @brief k-d Tree over 3D points using arena storage; supports k-nearest
 * neighbor search.
 */
class KDTree {
public:
  static constexpr int MAX_K =
      5; /**< Maximum number of neighbors a query may request. */

  /** @brief Contiguous nearest neighbors, ordered by distance. */
  struct Neighbors {
    std::array<Neighbor, MAX_K> values; ///< Slots; only [0, count) are valid.
    size_t count = 0; ///< Number of valid neighbors, at most MAX_K.
    /** @brief Number of valid neighbors.
     *  @return `count`. */
    size_t size() const { return count; }
    /** @brief Whether no neighbor was found.
     *  @return True when `count` is zero. */
    bool empty() const { return count == 0; }
    /** @brief Neighbor at rank i (0 = nearest).
     *  @param i Rank in [0, count).
     *  @return The i-th nearest neighbor. */
    const Neighbor &operator[](size_t i) const {
      HS_AUDIT_CHECK(i < count, "KDTree::Neighbors index out of range");
      return values[i];
    }
    /** @brief Iterator to the nearest neighbor.
     *  @return Pointer to the first slot. */
    const Neighbor *begin() const { return values.data(); }
    /** @brief Past-the-end iterator over the valid neighbors.
     *  @return Pointer one past the last valid slot. */
    const Neighbor *end() const { return values.data() + count; }
  };

  /**
   * @brief Upper bound on source points, set by the int16_t node-link range.
   * @details One node per point, and node indices flow through int16_t
   * left/right links, so the point count must fit in [0, MAX_POINTS]. This also
   * bounds original_index (uint16_t) since indices stay below the count.
   */
  static constexpr size_t MAX_POINTS = static_cast<size_t>(INT16_MAX) + 1;

  /** @brief Most levels a tree of MAX_POINTS median splits descends. */
  static constexpr int MAX_DEPTH = 16;
  static_assert((size_t{1} << MAX_DEPTH) > MAX_POINTS,
                "KDTree traversal stack is shallower than the deepest tree");

  /**
   * @brief Constructs an empty tree with no nodes.
   */
  KDTree() = default;

  /**
   * @brief Builds the tree from a span of points using arena storage.
   * @param arena Arena used for node storage and temporary index sorting.
   * @param points Source points. Every coordinate must be finite (traps via
   * HS_CHECK otherwise).
   * @details Allocates one node per point in the arena. The scratch index array
   * is scoped to a ScratchScope so its arena offset rewinds once build() returns.
   * Retains N * sizeof(KDNode) bytes and peaks a further N * sizeof(int) over
   * that (N points).
   */
  HS_FLASH_MEMBER KDTree(Arena &arena, std::span<const math::Vector> points) {
    if (points.empty())
      return;

    size_t count = points.size();
    HS_CHECK(
        count <= MAX_POINTS,
        "KDTree source point count exceeds int16_t child-link index range");
    nodes.bind(arena, count);

    ScratchScope scratch(arena);
    int *indices = arena.allocate_n<int>(count);
    for (size_t i = 0; i < count; ++i) {
      // A NaN coordinate compares equivalent to every value, which breaks the
      // strict weak ordering build()'s comparator owes std::nth_element.
      HS_CHECK(std::isfinite(points[i].x) && std::isfinite(points[i].y) &&
                   std::isfinite(points[i].z),
               "KDTree source point is not finite");
      indices[i] = static_cast<int>(i);
    }

    build(points, indices, count, 0);
  }

  /**
   * @brief Whether the tree holds no points.
   * @return True for a default-constructed, moved-from or empty-span tree.
   */
  bool empty() const { return nodes.empty(); }

  /**
   * @brief Finds the k nearest neighbors of target, sorted closest-first.
   * @param target Finite query point, in world units; all components must be finite.
   * @param k Number of neighbors to return; MUST be <= MAX_K (traps via HS_CHECK
   *        otherwise). Soft-capped at the point count.
   * @pre Squared distances from the query to source points are finite.
   * @return Buffer of neighbors (point + source index + squared distance), closest first.
   */
  Neighbors nearest(const math::Vector &target, size_t k = 1) const {
    return nearest(target, k, FLT_MAX);
  }

  /**
   * @brief nearest() among points within a squared distance of target.
   * @param target Finite query point, in world units.
   * @param k Number of neighbors to return; at most MAX_K.
   * @param bound_sq Squared distance within which at least k points lie,
   *        as the distance to known points; prunes the search from the start.
   * @return The k nearest neighbors, closest first.
   */
  Neighbors nearest(const math::Vector &target, size_t k,
                    float bound_sq) const {
    return search<false>(
        target, k, 0.0f,
        [&](const KDNode &node) {
          return math::distance_squared(node.point, target);
        },
        bound_sq);
  }

  /**
   * @brief Finds the k nearest of points that have moved since the tree was
   *        built, sorted closest-first.
   * @param target Finite query point, in world units.
   * @param k Number of neighbors to return; at most MAX_K.
   * @param drift Upper bound on any point's distance from its built position.
   * @param distance_sq Callable (uint16_t original index) returning the
   *        squared distance from @p target to that point's moved position.
   * @param bound_sq Moved squared distance within which at least k points
   *        lie; FLT_MAX when unknown.
   * @return Neighbors ranked by moved distance; `point` is the built position
   * and `d_sq` the moved squared distance.
   */
  template <typename DistanceFn>
  HS_HOT_FLASH_MEMBER Neighbors nearest_moved(const math::Vector &target,
                                              size_t k, float drift,
                                              DistanceFn &&distance_sq,
                                              float bound_sq = FLT_MAX) const {
    return search<true>(
        target, k, drift,
        [&](const KDNode &node) { return distance_sq(node.original_index); },
        bound_sq);
  }

private:
  /**
   * @brief k-nearest search shared by the fixed and moved-point queries.
   * @tparam MOVING Whether points lie within @p drift of their nodes.
   * @param target Query point, in world units.
   * @param k Number of neighbors to return; at most MAX_K.
   * @param drift Bound on a point's distance from its node; MOVING only.
   * @param distance_sq Callable (const KDNode &) returning the squared
   *        distance from @p target to the node's point.
   * @param bound_sq Squared distance within which at least k points lie.
   * @return Neighbors ranked by that distance, ties by source index.
   */
  template <bool MOVING, typename DistanceFn>
  __attribute__((always_inline)) Neighbors search(const math::Vector &target,
                                                  size_t k, float drift,
                                                  DistanceFn &&distance_sq,
                                                  float bound_sq) const {
    Neighbors result;
    HS_CHECK(k <= static_cast<size_t>(MAX_K),
             "KDTree::nearest k exceeds MAX_K");
    if (nodes.empty() || k == 0)
      return result;
    // A k above the point count would never fill the set or prune.
    k = std::min(k, nodes.size());

    auto *best = result.values.data();
    size_t &count = result.count;

    // Cached pruning bound; the caller's bound until the set fills to k.
    float worst_d_sq = bound_sq;
    size_t worst_i = 0;
    auto recompute_worst = [&]() __attribute__((always_inline)) {
      worst_d_sq = -1.0f;
      worst_i = 0;
      for (size_t i = 0; i < count; ++i) {
        if (best[i].d_sq > worst_d_sq ||
            (best[i].d_sq == worst_d_sq &&
             best[i].original_index > best[worst_i].original_index)) {
          worst_d_sq = best[i].d_sq;
          worst_i = i;
        }
      }
    };

    auto offer_candidate = [&](float d_sq,
                               int idx) __attribute__((always_inline)) {
      if (count < k) {
        best[count++] = {nodes[idx].point, nodes[idx].original_index, d_sq};
        if (count == k)
          recompute_worst();
      } else if (d_sq < worst_d_sq ||
                 (d_sq == worst_d_sq &&
                  nodes[idx].original_index < best[worst_i].original_index)) {
        best[worst_i] = {nodes[idx].point, nodes[idx].original_index, d_sq};
        recompute_worst();
      }
    };

    // Depth-first, near child first; a far child waits with its distance
    // from the splitting plane until the near subtree has tightened the bound.
    struct Pending {
      int node;        ///< Far child node index.
      float axis_dist; ///< Signed query distance from the splitting plane.
    };
    std::array<Pending, MAX_DEPTH> pending;
    int waiting = 0;
    int node_idx = 0;
    for (;;) {
      while (node_idx != -1) {
        const KDNode &node = nodes[node_idx];
        const float d_sq = distance_sq(node);
        if (d_sq <= worst_d_sq)
          offer_candidate(d_sq, node_idx);
        const float axis_dist = (node.axis == 0)   ? (target.x - node.point.x)
                                : (node.axis == 1) ? (target.y - node.point.y)
                                                   : (target.z - node.point.z);
        const int far = axis_dist < 0 ? node.right : node.left;
        if (far != -1) {
          HS_AUDIT_CHECK(waiting < MAX_DEPTH);
          pending[waiting++] = {far, axis_dist};
        }
        node_idx = axis_dist < 0 ? node.left : node.right;
      }
      while (node_idx == -1 && waiting > 0) {
        const Pending next = pending[--waiting];
        if constexpr (MOVING) {
          // Round the plane bound inward before cancellation against drift.
          const float reach =
              fabsf(next.axis_dist) * (1.0f - FLT_EPSILON) - drift;
          if (reach <= 0.0f || reach * reach <= worst_d_sq)
            node_idx = next.node;
        } else if (next.axis_dist * next.axis_dist <= worst_d_sq) {
          node_idx = next.node;
        }
      }
      if (node_idx == -1)
        break;
    }

    const auto before = [](const Neighbor &a, const Neighbor &b) {
      return a.d_sq != b.d_sq ? a.d_sq < b.d_sq
                              : a.original_index < b.original_index;
    };
    for (size_t i = 1; i < count; ++i) {
      const Neighbor value = best[i];
      size_t j = i;
      while (j > 0 && before(value, best[j - 1])) {
        best[j] = best[j - 1];
        --j;
      }
      best[j] = value;
    }
    return result;
  }

  ArenaVector<KDNode>
      nodes; /**< Arena-backed node pool, one entry per point. */

  /**
   * @brief Recursively builds a balanced subtree over indices[0..count).
   * @param points Source points indexed by entries of `indices`.
   * @param indices Scratch index array, partitioned in place by this call.
   * @param count Number of indices in this subtree.
   * @param depth Recursion depth; selects the split axis as depth % 3.
   * @return Root node index of the built subtree, or -1 if empty.
   */
  HS_FLASH_MEMBER int build(std::span<const math::Vector> points, int *indices,
                            int count, int depth) {
    if (count <= 0)
      return -1;

    int axis = depth % 3;
    int mid = count / 2;

    auto *start = indices;
    auto *end = indices + count;

    // Total order (axis value, then source index) so axis ties build a
    // deterministic tree.
    std::nth_element(start, start + mid, end, [&](int a, int b) {
      float va = (axis == 0)   ? points[a].x
                 : (axis == 1) ? points[a].y
                               : points[a].z;
      float vb = (axis == 0)   ? points[b].x
                 : (axis == 1) ? points[b].y
                               : points[b].z;
      return va != vb ? va < vb : a < b;
    });

    int median_idx = indices[mid];

    int new_node_idx = static_cast<int>(nodes.size());
    nodes.emplace_back();
    nodes[new_node_idx].point = points[median_idx];
    nodes[new_node_idx].original_index = static_cast<uint16_t>(median_idx);
    nodes[new_node_idx].axis = static_cast<int16_t>(axis);

    nodes[new_node_idx].left =
        static_cast<int16_t>(build(points, start, mid, depth + 1));
    nodes[new_node_idx].right = static_cast<int16_t>(
        build(points, start + mid + 1, count - mid - 1, depth + 1));

    return new_node_idx;
  }
};
