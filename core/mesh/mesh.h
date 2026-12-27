/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file mesh.h
 * @brief PolyMesh and the half-edge mesh representation the renderer and the
 *        mesh operators are written against.
 */

#include "core/math/3dmath.h"
#include "core/math/geometry.h"
#include "core/math/scalar_noise.h"
#include "core/mesh/mesh_state.h"
#include "core/memory.h"

#include <algorithm>
#include <cmath>
#include <concepts>

/**
 * @brief A simple dynamic mesh structure compatible with MeshOps templates.
 */
struct PolyMesh {
  ArenaVector<math::Vector> vertices; /**< Vertex positions. */
  ArenaVector<uint8_t> face_counts;   /**< Number of sides for each face. */
  ArenaVector<uint16_t> faces;        /**< Flat per-face vertex index list. */
  /**
   * @brief Per-face topology class id, as filled by
   * classify_faces_by_topology.
   * @details Empty until classified; clone() copies it.
   */
  ArenaVector<uint16_t> topology;
  /**
   * @brief MeshOps::connectivity_key of the faces @ref topology was classified
   * for; 0 until classified.
   */
  uint32_t topology_key = 0;

  /**
   * @brief Constructs an empty mesh with no allocated storage.
   */
  PolyMesh() = default;

  /**
   * @brief Resets all arrays to empty without releasing arena storage.
   * @details Every arena binding survives; a mesh whose arena has since been
   * reset or rewound must be replaced instead (`mesh = PolyMesh()`).
   */
  inline void clear() {
    vertices.clear();
    face_counts.clear();
    faces.clear();
    topology.clear();
    topology_key = 0;
  }

  /**
   * @brief Returns a pointer to the face side-count array.
   * @return Pointer to the contiguous uint8_t per-face side counts.
   * @details Unified accessor; PolyMesh always owns its data, so this forwards.
   */
  const uint8_t *get_face_counts_data() const { return face_counts.data(); }

  /**
   * @brief Returns the number of faces.
   * @return Count of entries in the face side-count array.
   */
  size_t get_face_counts_size() const { return face_counts.size(); }

  /**
   * @brief Returns a pointer to the flat face index array.
   * @return Pointer to the contiguous uint16_t per-face vertex indices.
   * @details Unified accessor; PolyMesh always owns its data, so this forwards.
   */
  const uint16_t *get_faces_data() const { return faces.data(); }

  /**
   * @brief Returns the total number of face vertex indices.
   * @return Count of entries in the flat face index array.
   */
  size_t get_faces_size() const { return faces.size(); }

  /**
   * @brief Returns the number of vertices in the mesh.
   * @return Vertex count.
   */
  size_t num_vertices() const { return vertices.size(); }
  /**
   * @brief Returns the number of faces in the mesh.
   * @return Face count (equal to the active face-counts size).
   */
  size_t num_faces() const { return get_face_counts_size(); }

  /**
   * @brief Deep-copies src into dst from the given arena.
   * @param src Source mesh to copy from.
   * @param dst Destination mesh, populated in place.
   * @param arena Arena supplying storage for the destination arrays.
   * @details Cloneable hook (Persist<PolyMesh>); delegates to MeshOps::clone.
   */
  static void clone(const PolyMesh &src, PolyMesh &dst, Arena &arena);
};

/**
 * @brief The mutable storage and accessor interface shared by PolyMesh and MeshState.
 * @details MeshState's extras (face_offsets, set_owned/set_borrowed) stay
 * outside the concept; templates probe for them with `requires`.
 */
template <typename M>
concept MeshLike = requires(M &mesh, const M &const_mesh, Arena &arena) {
  { mesh.vertices } -> std::same_as<ArenaVector<math::Vector> &>;
  { mesh.face_counts } -> std::same_as<ArenaVector<uint8_t> &>;
  { mesh.faces } -> std::same_as<ArenaVector<uint16_t> &>;
  { mesh.topology } -> std::same_as<ArenaVector<uint16_t> &>;
  { mesh.topology_key } -> std::same_as<uint32_t &>;
  mesh.clear();
  { const_mesh.get_face_counts_data() } -> std::same_as<const uint8_t *>;
  { const_mesh.get_face_counts_size() } -> std::same_as<size_t>;
  { const_mesh.get_faces_data() } -> std::same_as<const uint16_t *>;
  { const_mesh.get_faces_size() } -> std::same_as<size_t>;
  { const_mesh.num_vertices() } -> std::same_as<size_t>;
  { const_mesh.num_faces() } -> std::same_as<size_t>;
  M::clone(const_mesh, mesh, arena);
};

constexpr uint16_t HE_NONE =
    0xFFFF; /**< Null index sentinel for half-edge connectivity. */

/**
 * @brief One directed half of an undirected edge in the half-edge mesh.
 */
struct HalfEdge {
  uint16_t vertex = HE_NONE; /**< Vertex at the end of this half-edge. */
  uint16_t face = HE_NONE;   /**< Face this half-edge belongs to. */
  uint16_t next = HE_NONE;   /**< Next half-edge in the face loop. */
  uint16_t prev = HE_NONE;   /**< Previous half-edge in the face loop. */
  uint16_t pair = HE_NONE;   /**< Opposite half-edge. */
};

/**
 * @brief Mesh face; entry point into its bordering half-edge loop.
 */
struct HEFace {
  uint16_t half_edge =
      HE_NONE; /**< One of the half-edges bordering this face. */
};

HS_O3_BEGIN

/**
 * @brief Record used to pair opposite half-edges by their undirected
 * (min_v, max_v) vertex key.
 */
struct HalfEdgePairRecord {
  uint16_t min_v; /**< Lower vertex index. */
  uint16_t max_v; /**< Upper vertex index. */
  uint16_t he;    /**< Half-edge index. */
};

/**
 * @brief Fills one half-edge record with the canonical undirected edge key.
 * @param rec Record to populate.
 * @param u One edge endpoint vertex index.
 * @param v The other edge endpoint vertex index.
 * @param he The half-edge index this record represents.
 */
inline void fill_edge_record(HalfEdgePairRecord &rec, uint16_t u, uint16_t v,
                             uint16_t he) {
  rec.min_v = std::min(u, v);
  rec.max_v = std::max(u, v);
  rec.he = he;
}

/**
 * @brief Sorts half-edge pair records in place by (min_v, max_v).
 * @param records Records to sort.
 * @param n Record count.
 */
[[maybe_unused]] HS_COLD static void
sort_edge_records(HalfEdgePairRecord *records, size_t n) {
  std::sort(records, records + n,
            [](const HalfEdgePairRecord &a, const HalfEdgePairRecord &b) {
              if (a.min_v != b.min_v)
                return a.min_v < b.min_v;
              return a.max_v < b.max_v;
            });
}
/**
 * @brief Sorts half-edge records by (min_v, max_v) and calls set_pair(heA, heB)
 * once per matched opposite-edge pair.
 * @tparam SetPairFn Callable invoked as set_pair(heA, heB) to link a matched pair.
 * @param records Array of half-edge pair records; sorted in place by edge key.
 * @param n Number of records in the array.
 * @param set_pair Callback linking the two half-edges of each interior edge.
 * @details Traps on a non-manifold edge (>2 half-edges sharing one undirected
 * edge). A record whose min_v is HE_NONE is never paired.
 */
template <typename SetPairFn>
inline void pair_half_edges(HalfEdgePairRecord *records, size_t n,
                            SetPairFn set_pair) {
  sort_edge_records(records, n);

  for (size_t i = 0; i < n;) {
    if (records[i].min_v == HE_NONE) {
      ++i;
      continue;
    }
    size_t j = i + 1;
    while (j < n && records[j].min_v == records[i].min_v &&
           records[j].max_v == records[i].max_v)
      ++j;
    // A 2-manifold mesh shares each undirected edge between 1 (boundary) or 2
    // (interior) half-edges; a run of >2 is a non-manifold edge.
    HS_CHECK(j - i <= 2, "non-manifold edge: >2 half-edges share an edge");
    if (j - i == 2)
      set_pair(records[i].he, records[i + 1].he);
    i = j;
  }
}

/**
 * @brief Requires face side counts to span the flat face-index array exactly.
 * @param counts Per-face side counts.
 * @param num_faces Number of entries in @p counts.
 * @param total_indices Length of the flat face-index array.
 */
HS_COLD static inline void require_flat_face_length(const uint8_t *counts,
                                                    size_t num_faces,
                                                    size_t total_indices) {
  size_t counted_indices = 0;
  for (size_t i = 0; i < num_faces; ++i) {
    const size_t count = counts[i];
    HS_CHECK(count <= total_indices - counted_indices,
             "mesh face counts exceed flat index length");
    counted_indices += count;
  }
  HS_CHECK(counted_indices == total_indices,
           "mesh face counts do not span flat index length");
}

class HalfEdgeMesh;
/**
 * @brief Inclusive representable bounds enforced by mesh builders and operators.
 * @details Indices use uint16_t with HE_NONE/REFERENCED/UNREFERENCED
 * sentinels. Face degree uses uint8_t. Exceeding a bound traps before
 * conversion. Arena byte capacity is independent.
 */
namespace MeshLimits {
inline constexpr size_t MAX_VERTEX_INDEX = INT16_MAX; ///< Largest vertex index.
/// Vertex count ceiling.
inline constexpr size_t MAX_VERTICES = MAX_VERTEX_INDEX + 1;
/// Half-edge count ceiling.
inline constexpr size_t MAX_HALF_EDGES = UINT16_MAX;
inline constexpr size_t MAX_FACES = UINT16_MAX; ///< Face count ceiling.
/// Largest face degree (sides per face).
inline constexpr int MAX_FACE_DEGREE = UINT8_MAX;
} // namespace MeshLimits

/**
 * @brief Fills a HalfEdgeMesh's connectivity arrays from a flat (vertex count,
 * per-face side counts, flat face-index list) representation.
 * @param out Half-edge mesh whose arrays are bound and populated.
 * @param arena Arena supplying storage for the half-edge arrays and scratch.
 * @param num_verts Vertex count (positions themselves are not read here).
 * @param counts Per-face side counts.
 * @param num_faces Number of faces (length of @p counts).
 * @param faces_arr Flat per-face vertex index list.
 * @param total_indices Length of @p faces_arr.
 * @details Emits one half-edge per face index, links each face's next/prev loop,
 * then pairs opposite half-edges by undirected vertex key. Traps on mismatched
 * flat face lengths, an empty face list, a 16-bit index overflow, a zero-side
 * face, an out-of-range vertex index, a non-manifold edge, or a pair of faces
 * wound the same way around a shared edge.
 */
[[maybe_unused]] HS_COLD static void
build_half_edge_mesh(HalfEdgeMesh &out, Arena &arena, size_t num_verts,
                     const uint8_t *counts, size_t num_faces,
                     const uint16_t *faces_arr, size_t total_indices);

/**
 * @brief Half-edge connectivity built from a flat face list, giving O(1)
 * adjacency (next/prev/pair) for traversal-based mesh operators.
 */
class HalfEdgeMesh {
public:
  ArenaVector<HEFace> faces; /**< Per-face half-edge loop entry points. */
  ArenaVector<HalfEdge>
      half_edges; /**< Directed half-edges with next/prev/pair links. */

  /** @brief Builds half-edge connectivity from a mesh's flat face lists.
   * @tparam M MeshLike source type.
   * @param arena Storage for half-edge arrays and transient pairing records.
   * @param mesh Source vertices and connectivity, which may be borrowed.
   * @details Transient pairing records are rewound before return. */
  template <MeshLike M> explicit HalfEdgeMesh(Arena &arena, const M &mesh) {
    build_half_edge_mesh(*this, arena, mesh.vertices.size(),
                         mesh.get_face_counts_data(),
                         mesh.get_face_counts_size(), mesh.get_faces_data(),
                         mesh.get_faces_size());
  }
};

[[maybe_unused]] HS_COLD static void
build_half_edge_mesh(HalfEdgeMesh &out, Arena &arena, size_t num_verts,
                     const uint8_t *counts, size_t num_faces,
                     const uint16_t *faces_arr, size_t total_indices) {
  require_flat_face_length(counts, num_faces, total_indices);
  // Vertices carry narrow_index's ceiling; total_indices counts half-edges,
  // stored as uint16_t.
  HS_CHECK(num_verts <= MeshLimits::MAX_VERTICES &&
               total_indices <= MeshLimits::MAX_HALF_EDGES,
           "half-edge mesh exceeds 16-bit index range");
  // The pairing-record allocation below rejects a zero-size request.
  HS_CHECK(total_indices > 0,
           "half-edge mesh requires at least one face index");

  out.faces.bind(arena, num_faces);
  out.half_edges.bind(arena, total_indices);

  size_t face_offset = 0;
  size_t he_idx = 0;

  {
    ScratchScope arena_guard(arena);
    HalfEdgePairRecord *records =
        arena.allocate_n<HalfEdgePairRecord>(total_indices);

    for (size_t fi = 0; fi < num_faces; ++fi) {
      int count = counts[fi];

      // A zero-count face would mis-link its half_edge to the next face. A
      // 2-gon is accepted: its two directed edges pair with each other.
      HS_CHECK(count > 0, "half-edge mesh face has zero sides");

      out.faces.emplace_back();
      uint16_t current_face_idx = static_cast<uint16_t>(out.faces.size() - 1);
      size_t face_start_he_idx = he_idx;

      for (int i = 0; i < count; ++i) {
        out.half_edges.emplace_back();
      }

      for (int i = 0; i < count; ++i) {
        uint16_t u = faces_arr[face_offset + i];
        uint16_t v = faces_arr[face_offset + (i + 1) % count];
        HS_CHECK(u < num_verts && v < num_verts,
                 "half-edge mesh face index out of range");

        uint16_t he_index = static_cast<uint16_t>(face_start_he_idx + i);
        HalfEdge &he = out.half_edges[he_index];
        he.vertex = v;
        he.face = current_face_idx;
        he.next = static_cast<uint16_t>(face_start_he_idx + (i + 1) % count);
        he.prev =
            static_cast<uint16_t>(face_start_he_idx + (i - 1 + count) % count);

        fill_edge_record(records[he_idx], u, v, he_index);

        he_idx++;
      }
      out.faces[current_face_idx].half_edge =
          static_cast<uint16_t>(face_start_he_idx);
      face_offset += count;
    }

    pair_half_edges(records, total_indices, [&](uint16_t a, uint16_t b) {
      // Equal heads mean both faces wind the same way around the shared edge.
      HS_CHECK(out.half_edges[a].vertex != out.half_edges[b].vertex,
               "half-edge mesh faces are inconsistently wound");
      out.half_edges[a].pair = b;
      out.half_edges[b].pair = a;
    });
  }
}

namespace MeshOps {

/**
 * @brief Sums the positions of one face's vertices — the unnormalized
 * centroid, leaving the degenerate-face policy to the caller.
 * @param vertices Vertex positions the face indices address.
 * @param faces Flat per-face vertex index list.
 * @param off Start of this face's span in `faces`.
 * @param n Side count of this face.
 * @return Sum of the face's vertex positions.
 */
__attribute__((always_inline)) inline math::Vector
face_vertex_sum(const math::Vector *vertices, const uint16_t *faces, size_t off,
                int n) {
  math::Vector c(0.0f, 0.0f, 0.0f);
  for (int k = 0; k < n; ++k)
    c = c + vertices[faces[off + k]];
  return c;
}

/**
 * @brief Fills a caller-allocated array with every face's unit centroid.
 * @param m Mesh whose faces are reduced.
 * @param out Receives one unit vector per face, in emission order.
 */
HS_FLASH_MEMBER inline void face_centroids_into(const PolyMesh &m,
                                                math::Vector *out) {
  size_t off = 0;
  for (size_t f = 0; f < m.face_counts.size(); ++f) {
    const int n = m.face_counts[f];
    out[f] =
        face_vertex_sum(m.vertices.data(), m.faces.data(), off, n).normalized();
    off += n;
  }
}

/**
 * @brief Finds the nearest unit point by squared distance.
 * @param c Unit query point.
 * @param points Array of unit points.
 * @param n Point count.
 * @return First index at minimum distance, or zero for an empty array.
 */
inline __attribute__((always_inline)) size_t
nearest_point(const math::Vector &c, const math::Vector *points, size_t n) {
  size_t best = 0;
  float best_d = 1e9f;
  for (size_t j = 0; j < n; ++j) {
    const math::Vector d = c - points[j];
    const float dsq = math::dot(d, d);
    if (dsq < best_d) {
      best_d = dsq;
      best = j;
    }
  }
  return best;
}

// ---------------------------------------------------------------------------
// Shared topology helpers
// ---------------------------------------------------------------------------

/**
 * @brief Narrow a freshly-appended container index to the mesh topology index
 * type, trapping on a budget bump that pushes it past the representable range.
 * @param i Container index to narrow.
 * @return The index as a uint16_t.
 * @details The vertex cap reserves the HE_NONE/REFERENCED/UNREFERENCED
 * sentinel range.
 */
inline uint16_t narrow_index(size_t i) {
  HS_CHECK(i <= MeshLimits::MAX_VERTEX_INDEX,
           "mesh index exceeds topology vertex range (oversized mesh?)");
  return static_cast<uint16_t>(i);
}

/**
 * @brief Trapping int -> uint8_t cast for a face's side count.
 * @param count Face side count to narrow.
 * @return The side count as a uint8_t.
 * @details Traps outside [0, UINT8_MAX] instead of wrapping.
 */
inline uint8_t narrow_face_count(int count) {
  HS_CHECK(count >= 0 && count <= MeshLimits::MAX_FACE_DEGREE,
           "mesh face side count exceeds uint8_t range");
  return static_cast<uint8_t>(count);
}

/**
 * @brief Appends one face's half-edge start offset to a face_offsets array.
 * @param face_offsets Destination offsets array, already bound.
 * @param current_offset Cumulative half-edge offset the face starts at.
 * @param count The face's side count.
 * @details face_offsets indexes half-edges, so it is bounded by UINT16_MAX.
 * The face's end offset is checked against the bound.
 */
inline void push_face_offset(ArenaVector<uint16_t> &face_offsets,
                             int current_offset, int count) {
  HS_CHECK(static_cast<size_t>(current_offset) + count <=
               MeshLimits::MAX_HALF_EDGES,
           "mesh face_offsets exceeds 16-bit index range");
  face_offsets.push_back(static_cast<uint16_t>(current_offset));
}

/**
 * @brief Direction a vertex orbit walks its incident half-edges.
 * @details The two step rules traverse the same vertex in opposite senses, so a
 * face emitted from one needs its winding flipped against the other.
 */
enum class OrbitDir : uint8_t {
  PREV_PAIR, /**< Step prev->pair. */
  PAIR_NEXT, /**< Step pair->next. */
};

/** @brief Walks a closed face loop within its traversal limit.
 * @tparam VisitorFn Callable accepting the current half-edge index.
 * @param he_mesh Half-edge connectivity to walk.
 * @param start First half-edge of the face.
 * @param limit Maximum number of visited half-edges.
 * @param visitor Invoked once for each half-edge index. */
template <typename VisitorFn>
HS_HOT_INLINE inline void face_loop(const HalfEdgeMesh &he_mesh, uint16_t start,
                                    int limit, VisitorFn &&visitor) {
  uint16_t current = start;
  int visited = 0;
  do {
    HS_CHECK(visited < limit, "face_loop: traversal exceeded side limit");
    visitor(current);
    ++visited;
    current = he_mesh.half_edges[current].next;
  } while (current != start);
}

/** @brief Visits each distinct origin in first half-edge order.
 * @tparam VisitorFn Callable accepting a half-edge index and its origin index.
 * @param he_mesh Half-edge connectivity to walk.
 * @param visited_verts Scratch flags, one per source vertex.
 * @param vertex_count Number of source vertices.
 * @param visitor Invoked with the first outgoing half-edge of each origin. */
template <typename VisitorFn>
HS_HOT_INLINE inline void
for_each_vertex_origin(const HalfEdgeMesh &he_mesh, bool *visited_verts,
                       size_t vertex_count, VisitorFn &&visitor) {
  std::fill_n(visited_verts, vertex_count, false);
  for (size_t i = 0; i < he_mesh.half_edges.size(); ++i) {
    const auto he_idx = static_cast<uint16_t>(i);
    const HalfEdge &he = he_mesh.half_edges[he_idx];
    const uint16_t origin_idx = he_mesh.half_edges[he.prev].vertex;
    if (visited_verts[origin_idx])
      continue;
    visited_verts[origin_idx] = true;
    visitor(he_idx, origin_idx);
  }
}

/**
 * @brief Visit half-edges around a vertex.
 * @details The walk stops at an unpaired half-edge. At a boundary vertex it
 * covers only the fan reachable from @p start_idx in direction `DIR`.
 * @tparam DIR Traversal direction.
 * @tparam VisitorFn Callable accepting the current half-edge index (uint16_t).
 * @param he_mesh Half-edge connectivity to walk.
 * @param start_idx Half-edge index at which the orbit begins.
 * @param visitor Invoked once per visited half-edge with its index.
 */
template <OrbitDir DIR, typename VisitorFn>
inline void vertex_orbit(const HalfEdgeMesh &he_mesh, uint16_t start_idx,
                         VisitorFn &&visitor) {
  uint16_t curr_idx = start_idx;
  int count = 0;
  // Anti-hang guard: a corrupt/non-manifold half-edge graph would otherwise
  // spin forever.
  const int max_orbit = static_cast<int>(he_mesh.half_edges.size());
  do {
    HS_CHECK(count < max_orbit, "vertex_orbit: corrupt orbit");
    const HalfEdge &curr_he = he_mesh.half_edges[curr_idx];
    visitor(curr_idx);
    count++;

    if constexpr (DIR == OrbitDir::PREV_PAIR) {
      if (he_mesh.half_edges[curr_he.prev].pair == HE_NONE)
        break;
      curr_idx = he_mesh.half_edges[curr_he.prev].pair;
    } else {
      if (curr_he.pair == HE_NONE)
        break;
      curr_idx = he_mesh.half_edges[curr_he.pair].next;
    }
  } while (curr_idx != start_idx);
}

/**
 * @brief Unit midpoint of the undirected edge a half-edge lies on.
 * @param he_mesh Half-edge connectivity supplying the tail vertex.
 * @param mesh Source mesh supplying the endpoint positions.
 * @param he_idx Half-edge to measure; its pair yields the same position except
 *   in the antipodal fallback, which follows each half-edge's own head.
 * @return The normalized midpoint, or the head endpoint's direction when the
 *   endpoints are antipodal and the midpoint is degenerate.
 */
inline math::Vector edge_midpoint(const HalfEdgeMesh &he_mesh,
                                  const PolyMesh &mesh, uint16_t he_idx) {
  const HalfEdge &he = he_mesh.half_edges[he_idx];
  const math::Vector &head = mesh.vertices[he.vertex];
  const math::Vector &tail = mesh.vertices[he_mesh.half_edges[he.prev].vertex];
  return math::normalized_or((head + tail) * 0.5f,
                             math::normalized_or(head, math::X_AXIS));
}

/**
 * @brief Emit one output vertex per undirected edge at its normalized midpoint,
 *   mapping both half-edges to it.
 * @tparam EdgeFn Callable (const HalfEdge &) invoked once per emitted vertex.
 * @param he_mesh Half-edge connectivity to walk.
 * @param mesh Source mesh supplying the endpoint positions.
 * @param out_vertices Destination midpoint vertices.
 * @param edge_to_vert Caller-allocated uint16_t[I] map, pre-filled with HE_NONE
 *   and filled here for both halves of each edge.
 * @param edge_fn Per-edge hook for a caller carrying a parallel payload; runs
 *   after the midpoint vertex is pushed and mapped into edge_to_vert.
 * @details The degenerate (antipodal) midpoint falls back to an endpoint.
 *   Requires a closed manifold; an unpaired half-edge traps.
 */
template <typename EdgeFn>
HS_FLASH_INLINE inline void
emit_edge_midpoints(const HalfEdgeMesh &he_mesh, const PolyMesh &mesh,
                    ArenaVector<math::Vector> &out_vertices,
                    uint16_t *edge_to_vert, EdgeFn &&edge_fn) {
  for (size_t i = 0; i < he_mesh.half_edges.size(); ++i) {
    if (edge_to_vert[i] != HE_NONE)
      continue;
    const HalfEdge &he = he_mesh.half_edges[i];
    HS_CHECK(he.pair != HE_NONE, "emit_edge_midpoints: unpaired half-edge");

    out_vertices.push_back(
        edge_midpoint(he_mesh, mesh, static_cast<uint16_t>(i)));

    uint16_t new_idx = narrow_index(out_vertices.size() - 1);
    edge_to_vert[i] = new_idx;
    edge_to_vert[he.pair] = new_idx;
    edge_fn(he);
  }
}

/**
 * @brief Trap if the mesh has a boundary (any unpaired half-edge) or a vertex
 * whose incident half-edges split into more than one fan.
 * @param he_mesh Half-edge connectivity to validate.
 * @param scratch Arena for the per-vertex fan sizes (LIFO-restored on return).
 * Requires 2 * (largest referenced vertex index + 1) bytes, plus alignment.
 * @param op Operator name, interpolated into the trap message on failure.
 * @details Each vertex's fan walk length is checked against its incident
 * half-edge count, so a bowtie vertex traps.
 */
HS_COLD static inline void require_closed_manifold(const HalfEdgeMesh &he_mesh,
                                                   Arena &scratch,
                                                   const char *op) {
  const size_t num_half_edges = he_mesh.half_edges.size();
  // The fan-size allocation below rejects a zero-size request.
  HS_CHECK(num_half_edges > 0, "MeshOps::%s requires a non-empty mesh", op);
  for (size_t i = 0; i < num_half_edges; ++i) {
    HS_CHECK(he_mesh.half_edges[i].pair != HE_NONE,
             "MeshOps::%s requires a closed manifold (unpaired half-edge)", op);
  }

  size_t num_verts = 0;
  for (size_t i = 0; i < num_half_edges; ++i) {
    const size_t v = he_mesh.half_edges[i].vertex;
    num_verts = std::max(num_verts, v + 1);
  }

  ScratchScope scratch_guard(scratch);
  uint16_t *fan_size = scratch.allocate_n<uint16_t>(num_verts);
  std::fill_n(fan_size, num_verts, static_cast<uint16_t>(0));
  auto origin_of = [&](size_t he_idx) {
    return he_mesh.half_edges[he_mesh.half_edges[he_idx].prev].vertex;
  };
  for (size_t i = 0; i < num_half_edges; ++i)
    fan_size[origin_of(i)]++;

  for (size_t i = 0; i < num_half_edges; ++i) {
    const uint16_t origin = origin_of(i);
    // A zeroed entry marks a vertex whose fan has already been walked.
    if (fan_size[origin] == 0)
      continue;
    size_t walked = 0;
    uint16_t curr = static_cast<uint16_t>(i);
    do {
      walked++;
      curr = he_mesh.half_edges[he_mesh.half_edges[curr].prev].pair;
    } while (curr != i && walked <= num_half_edges);
    HS_CHECK(walked == fan_size[origin],
             "MeshOps::%s requires a vertex manifold (split vertex fan)", op);
    fan_size[origin] = 0;
  }
}

/**
 * @brief Trap if a caller-supplied half-edge mesh does not describe @p mesh.
 * @param he_mesh Prebuilt connectivity handed to an operator's reuse overload.
 * @param mesh Source mesh the operator reads positions and census from.
 * @param op Operator name, interpolated into the trap message on failure.
 * @details Checks the census, the per-face side counts, the vertex range and
 * each loop's head vertices.
 */
HS_COLD static inline void
require_matching_half_edges(const HalfEdgeMesh &he_mesh, const PolyMesh &mesh,
                            const char *op) {
  HS_CHECK(he_mesh.faces.size() == mesh.get_face_counts_size() &&
               he_mesh.half_edges.size() == mesh.get_faces_size(),
           "MeshOps::%s: half-edge mesh census differs from the source mesh",
           op);
  // Half-edge loops are laid out contiguously in face order, so matching loop
  // entry offsets pin the per-face side counts, not just their total.
  const uint8_t *face_counts = mesh.get_face_counts_data();
  size_t face_offset = 0;
  for (size_t fi = 0; fi < he_mesh.faces.size(); ++fi) {
    HS_CHECK(static_cast<size_t>(he_mesh.faces[fi].half_edge) == face_offset,
             "MeshOps::%s: half-edge mesh face sides differ from the source "
             "mesh",
             op);
    face_offset += face_counts[fi];
  }
  HS_CHECK(face_offset == he_mesh.half_edges.size(),
           "MeshOps::%s: half-edge mesh census differs from the source mesh",
           op);
  // Each loop's head vertices must be the source face's own indices.
  const uint16_t *faces = mesh.get_faces_data();
  const size_t num_verts = mesh.vertices.size();
  face_offset = 0;
  for (size_t fi = 0; fi < he_mesh.faces.size(); ++fi) {
    const size_t count = face_counts[fi];
    for (size_t k = 0; k < count; ++k) {
      const uint16_t head = he_mesh.half_edges[face_offset + k].vertex;
      HS_CHECK(head < num_verts,
               "MeshOps::%s: half-edge mesh vertex outside the source mesh",
               op);
      HS_CHECK(head == faces[face_offset + (k + 1) % count],
               "MeshOps::%s: half-edge mesh loops different faces than the "
               "source mesh",
               op);
    }
    face_offset += count;
  }
}

/**
 * @brief Compiles a PolyMesh into a static MeshState.
 * @param src Source dynamic mesh to compile.
 * @param dst Destination MeshState, unbound and repopulated in place.
 * @param geom_arena Arena supplying storage for the destination arrays.
 * @param scratch Scratch arena for the transient old->new vertex remap
 * (LIFO-restored before return).
 * @details Removes degenerate faces (faces with < 3 vertices), then compacts
 * the vertex array to the set the surviving faces reference. Traps if
 * geom_arena aliases scratch, the flat face lengths disagree, a surviving face
 * indexes past the source vertex array, a compacted vertex index exceeds
 * `MeshLimits::MAX_VERTEX_INDEX`, or the cumulative face offset exceeds the
 * 16-bit range. The destination topology array is empty on return.
 */
HS_COLD static inline void compile(const PolyMesh &src, MeshState &dst,
                                   Arena &geom_arena, Arena &scratch) {
  HS_CHECK(&geom_arena != &scratch,
           "MeshOps::compile geom_arena must not alias scratch");
  require_flat_face_length(src.get_face_counts_data(),
                           src.get_face_counts_size(), src.get_faces_size());
  // Unbind, not clear(): a reused MeshState's bindings may name blocks its
  // arena has already reclaimed.
  dst = MeshState();

  size_t valid_faces = 0;
  size_t valid_indices = 0;

  for (size_t i = 0; i < src.face_counts.size(); ++i) {
    if (src.face_counts[i] >= 3) {
      valid_faces++;
      valid_indices += src.face_counts[i];
    }
  }

  // Old->new vertex remap. UNREFERENCED is an unused slot, REFERENCED a vertex
  // seen on a surviving face but not yet numbered; both sit above the
  // INT16_MAX index bound, so neither aliases a compacted index.
  constexpr uint16_t UNREFERENCED = 0xFFFF;
  constexpr uint16_t REFERENCED = 0xFFFE;
  ScratchScope scratch_guard(scratch);
  const size_t src_vertex_count = src.vertices.size();
  uint16_t *remap = src_vertex_count > 0
                        ? scratch.allocate_n<uint16_t>(src_vertex_count)
                        : nullptr;
  for (size_t i = 0; i < src_vertex_count; ++i)
    remap[i] = UNREFERENCED;

  // Flag every vertex referenced by a surviving face.
  size_t referenced_vertices = 0;
  {
    size_t scan_offset = 0;
    for (size_t i = 0; i < src.face_counts.size(); ++i) {
      int count = src.face_counts[i];
      if (count >= 3) {
        for (int k = 0; k < count; ++k) {
          uint16_t v = src.faces[scan_offset + k];
          HS_CHECK(v < src_vertex_count, "mesh face index out of range");
          if (remap[v] == UNREFERENCED) {
            remap[v] = REFERENCED;
            referenced_vertices++;
          }
        }
      }
      scan_offset += count;
    }
  }

  // Number and copy the referenced vertices in source order, dropping orphans.
  dst.vertices.bind(geom_arena, referenced_vertices);
  for (size_t i = 0; i < src_vertex_count; ++i) {
    if (remap[i] == REFERENCED) {
      remap[i] = narrow_index(dst.vertices.size());
      dst.vertices.push_back(src.vertices[i]);
    }
  }

  dst.face_counts.bind(geom_arena, valid_faces);
  dst.faces.bind(geom_arena, valid_indices);
  dst.face_offsets.bind(geom_arena, valid_faces);

  size_t offset = 0;
  int current_offset = 0;
  for (size_t i = 0; i < src.face_counts.size(); ++i) {
    int count = src.face_counts[i];
    if (count >= 3) {
      dst.face_counts.push_back(narrow_face_count(count));
      push_face_offset(dst.face_offsets, current_offset, count);
      for (int k = 0; k < count; ++k) {
        dst.faces.push_back(remap[src.faces[offset + k]]);
      }
      current_offset += count;
    }
    offset += count;
  }
}

/**
 * @brief Performs a strict deep copy of a mesh into a target arena.
 * @tparam MeshT MeshLike mesh type (PolyMesh or MeshState).
 * @param src Source mesh to copy from.
 * @param dst Destination mesh, populated in place from the given arena.
 * @param arena Arena supplying storage for the destination arrays.
 * @details MeshState delegates to MeshState::clone. Traps if src aliases dst.
 */
template <MeshLike MeshT>
inline void clone(const MeshT &src, MeshT &dst, Arena &arena) {
  HS_CHECK(&src != &dst, "MeshOps::clone src must not alias dst");
  if constexpr (requires { dst.face_offsets; }) {
    MeshState::clone(src, dst, arena);
  } else {
    dst = MeshT();
    copy_vector(dst.vertices, src.vertices.data(), src.vertices.size(), arena);
    copy_vector(dst.face_counts, src.get_face_counts_data(),
                src.get_face_counts_size(), arena);
    copy_vector(dst.faces, src.get_faces_data(), src.get_faces_size(), arena);

    copy_vector(dst.topology, src.topology.data(), src.topology.size(), arena);
    dst.topology_key = src.topology_key;
  }
}

/**
 * @brief Mixes a value into a running hash seed.
 * @param seed Running hash seed, updated in place.
 * @param v Value to fold into the seed.
 */
static inline void hash_combine(uint32_t &seed, uint32_t v) {
  seed ^= v + 0x9e3779b9 + (seed << 6) + (seed >> 2);
}

/**
 * @brief Derives the classifier's base hash from a canonical face key.
 * @param count Face vertex count.
 * @param sorted_angles Corner angle class ids in ascending order;
 * read only when @p count >= 3.
 * @return Base face hash.
 */
static inline uint32_t face_topology_base_hash(int count,
                                               const int *sorted_angles) {
  uint32_t hash = 0x12345678;
  hash_combine(hash, static_cast<uint32_t>(count));
  if (count >= 3)
    for (int k = 0; k < count; ++k)
      hash_combine(hash, static_cast<uint32_t>(sorted_angles[k]));
  return math::fmix32(hash);
}

/**
 * @brief Hashes a mesh's face connectivity into a single identifying key.
 * @param face_counts Per-face vertex counts.
 * @param F Face count.
 * @param faces Flat per-face vertex indices.
 * @param I Flat index count.
 * @return Nonzero key over the whole connectivity; 0 is reserved for "unkeyed".
 * @details Hashes every count and index in order.
 */
static inline uint32_t connectivity_key(const uint8_t *face_counts, size_t F,
                                        const uint16_t *faces, size_t I) {
  uint32_t hash = 0x9e3779b9;
  hash_combine(hash, static_cast<uint32_t>(F));
  hash_combine(hash, static_cast<uint32_t>(I));
  for (size_t i = 0; i < F; ++i)
    hash_combine(hash, face_counts[i]);
  for (size_t i = 0; i < I; ++i)
    hash_combine(hash, faces[i]);
  hash = math::fmix32(hash);
  return hash == 0 ? 1u : hash;
}

/**
 * @brief Mixes a neighboring face's hash into its fold contribution.
 * @param face_hash Neighbor's face hash.
 * @return Contribution to fold into the neighbor accumulator.
 */
static inline uint32_t neighbor_topology_contribution(uint32_t face_hash) {
  hash_combine(face_hash, 0);
  return math::fmix32(face_hash);
}

/**
 * @brief Folds neighboring face hashes into a face's classifier hash.
 * @param face_hash Face's current hash.
 * @param neighbor_acc Accumulated neighbor contributions.
 * @return Folded face hash.
 */
static inline uint32_t fold_face_topology_hash(uint32_t face_hash,
                                               uint32_t neighbor_acc) {
  hash_combine(face_hash, neighbor_acc);
  return math::fmix32(face_hash);
}

/**
 * @brief Measures the unsigned angle between the two edges at a corner.
 * @param prev Previous vertex.
 * @param curr Corner vertex.
 * @param next Next vertex.
 * @return Corner angle in [0, 180] degrees, or zero for a degenerate edge.
 * Reflex corners report 360 degrees minus the interior angle.
 */
__attribute__((always_inline)) inline float
face_corner_angle_deg(const math::Vector &prev, const math::Vector &curr,
                      const math::Vector &next) {
  const math::Vector e1 = prev - curr;
  const math::Vector e2 = next - curr;
  const float m1 = math::dot(e1, e1);
  const float m2 = math::dot(e2, e2);
  if (m1 <= math::EPS_LEN_SQ || m2 <= math::EPS_LEN_SQ)
    return 0.0f;
  const math::Vector cross = math::cross(e1, e2);
  const float ang = atan2f(sqrtf(math::dot(cross, cross)), math::dot(e1, e2));
  return ang * 180.0f / math::PI_F;
}

/// Maximum gap between adjacent angles in the same corner class, in degrees.
inline constexpr float FACE_ANGLE_GAP_DEG = 0.1f;

/** @brief Hashes vertex counts and sorted corner angle classes.
 * @param face_counts Per-face vertex counts.
 * @param face_count Number of faces.
 * @param faces Flat vertex-index stream.
 * @param index_count Length of the vertex-index stream.
 * @param vertices Source positions.
 * @param scratch_a Corner class scratch storage.
 * @param scratch_b Angle and sorting scratch storage.
 * @param face_hashes Receives base hashes.
 * @param final_hashes Receives initial hashes. */
HS_HOT_INLINE static inline void
hash_face_geometry(const uint8_t *face_counts, size_t face_count,
                   const uint16_t *faces, size_t index_count,
                   const ArenaVector<math::Vector> &vertices, Arena &scratch_a,
                   Arena &scratch_b, ArenaVector<uint32_t> &face_hashes,
                   ArenaVector<uint32_t> &final_hashes) {
  ScratchScope class_scope(scratch_a);
  uint16_t *classes = scratch_a.allocate_n<uint16_t>(index_count);
  int max_count = 0;
  {
    ScratchScope angle_scope(scratch_b);
    float *angles = scratch_b.allocate_n<float>(index_count);
    uint16_t *order = scratch_b.allocate_n<uint16_t>(index_count);
    const size_t vertex_count = vertices.size();
    size_t offset = 0;
    size_t measured = 0;
    for (size_t i = 0; i < face_count; ++i) {
      const int count = face_counts[i];
      max_count = std::max(max_count, count);
      if (count >= 3) {
        for (int k = 0; k < count; ++k) {
          HS_CHECK(faces[offset + k] < vertex_count,
                   "mesh face index out of range");
        }
        for (int k = 0; k < count; ++k) {
          const int prev_k = k == 0 ? count - 1 : k - 1;
          const int next_k = k + 1 == count ? 0 : k + 1;
          const size_t corner = offset + k;
          angles[corner] = face_corner_angle_deg(
              vertices[faces[offset + prev_k]], vertices[faces[corner]],
              vertices[faces[offset + next_k]]);
          HS_CHECK(hs::finite(angles[corner]),
                   "mesh corner angle is nonfinite");
          order[measured++] = static_cast<uint16_t>(corner);
        }
      }
      offset += count;
    }
    std::sort(order, order + measured,
              [&](uint16_t a, uint16_t b) { return angles[a] < angles[b]; });
    uint16_t angle_class = 0;
    float previous = measured ? angles[order[0]] : 0.0f;
    for (size_t i = 0; i < measured; ++i) {
      const uint16_t corner = order[i];
      const float angle = angles[corner];
      if (angle - previous > FACE_ANGLE_GAP_DEG)
        ++angle_class;
      classes[corner] = angle_class;
      previous = angle;
    }
  }

  int *sorted = scratch_a.allocate_n<int>(max_count);
  size_t offset = 0;
  for (size_t i = 0; i < face_count; ++i) {
    const int count = face_counts[i];
    if (count >= 3) {
      std::copy_n(classes + offset, count, sorted);
      for (int k = 1; k < count; ++k) {
        const int value = sorted[k];
        int j = k;
        for (; j > 0 && value < sorted[j - 1]; --j)
          sorted[j] = sorted[j - 1];
        sorted[j] = value;
      }
    }
    const uint32_t hash = face_topology_base_hash(count, sorted);
    face_hashes.push_back(hash);
    final_hashes.push_back(hash);
    offset += count;
  }
}

/** @brief Folds paired-edge neighbor classes into the face hashes.
 * @param face_counts Per-face vertex counts.
 * @param face_count Number of faces.
 * @param faces Flat vertex-index stream.
 * @param index_count Number of indices.
 * @param scratch_a Half-edge scratch storage.
 * @param scratch_b Pairing-record scratch storage.
 * @param face_hashes Base hashes.
 * @param final_hashes Receives neighbor-folded hashes. */
HS_HOT_INLINE static inline void
fold_neighbor_hashes(const uint8_t *face_counts, size_t face_count,
                     const uint16_t *faces, size_t index_count,
                     Arena &scratch_a, Arena &scratch_b,
                     const ArenaVector<uint32_t> &face_hashes,
                     ArenaVector<uint32_t> &final_hashes) {
  ScratchScope temp_topo(scratch_a);

  uint16_t *he_to_face = scratch_a.allocate_n<uint16_t>(index_count);
  uint16_t *pair_array = scratch_a.allocate_n<uint16_t>(index_count);
  std::fill_n(pair_array, index_count, HE_NONE);

  {
    ScratchScope temp_records(scratch_b);
    HalfEdgePairRecord *records =
        scratch_b.allocate_n<HalfEdgePairRecord>(index_count);

    size_t he_idx = 0;
    size_t face_offset = 0;
    for (size_t fi = 0; fi < face_count; ++fi) {
      int count = face_counts[fi];
      if (count < 3) {
        // Reserve a degenerate face's half-edge slots with the never-pair
        // sentinel, keeping indexing aligned and a 2-gon unpaired.
        for (int k = 0; k < count; ++k) {
          fill_edge_record(records[he_idx], HE_NONE, HE_NONE,
                           static_cast<uint16_t>(he_idx));
          he_to_face[he_idx] = static_cast<uint16_t>(fi);
          he_idx++;
        }
        face_offset += count;
        continue;
      }
      for (int k = 0; k < count; ++k) {
        uint16_t u = faces[face_offset + k];
        uint16_t v = faces[face_offset + (k + 1 == count ? 0 : k + 1)];
        fill_edge_record(records[he_idx], u, v, static_cast<uint16_t>(he_idx));
        he_to_face[he_idx] = static_cast<uint16_t>(fi);
        he_idx++;
      }
      face_offset += count;
    }

    pair_half_edges(records, index_count, [&](uint16_t a, uint16_t b) {
      pair_array[a] = b;
      pair_array[b] = a;
    });
  }

  // The wrapping sum makes class identity the multiset of neighbour hashes,
  // not their cyclic order.
  size_t offset = 0;
  for (size_t fi = 0; fi < face_count; ++fi) {
    int count = face_counts[fi];
    uint32_t neighbor_acc = 0;
    for (int k = 0; k < count; ++k) {
      uint16_t p_idx = pair_array[offset + k];
      if (p_idx != HE_NONE) {
        neighbor_acc +=
            neighbor_topology_contribution(face_hashes[he_to_face[p_idx]]);
      }
    }
    final_hashes[fi] = fold_face_topology_hash(face_hashes[fi], neighbor_acc);
    offset += count;
  }
}

/**
 * @brief Colors faces by vertex count, corner angles and neighbor topology.
 * @param face_counts Flat per-face vertex counts.
 * @param face_count Number of faces.
 * @param faces Flat vertex-index stream.
 * @param index_count Number of flat vertex indices.
 * @param vertices Source vertex positions.
 * @param topology Destination face classes.
 * @param key Destination connectivity key.
 * @param scratch_a Hashes, corner classes, half-edge maps and final hash sort.
 * @param scratch_b Corner angles and their sort order, then half-edge
 *        pairing records.
 * @param persistent Arena backing the topology array.
 * @details All three arenas may alias. Topology is bound before scratch scopes.
 */
[[maybe_unused]] HS_COLD static void
classify_faces_impl(const uint8_t *face_counts, size_t face_count,
                    const uint16_t *faces, size_t index_count,
                    const ArenaVector<math::Vector> &vertices,
                    ArenaVector<uint16_t> &topology, uint32_t &key,
                    Arena &scratch_a, Arena &scratch_b, Arena &persistent) {
  // Validate before publishing topology_key.
  require_flat_face_length(face_counts, face_count, index_count);

  HS_CHECK(vertices.size() <= MeshLimits::MAX_VERTICES &&
               index_count <= MeshLimits::MAX_HALF_EDGES &&
               face_count <= MeshLimits::MAX_FACES,
           "classify_faces_by_topology exceeds 16-bit index range");

  // Bound before the scratch guard: persistent may alias scratch_a.
  topology.bind(persistent, face_count);
  // A face-less mesh has nothing to classify, and the half-edge and node
  // allocations below reject zero-size requests.
  if (face_count == 0) {
    key = 0;
    return;
  }
  key = connectivity_key(face_counts, face_count, faces, index_count);
  for (size_t i = 0; i < face_count; ++i) {
    topology.push_back(0);
  }

  ScratchScope scratch_a_guard(scratch_a);

  // All faces zero-sided: no edges to hash, and the half-edge allocations below
  // reject zero-size requests. Every face keeps the class 0 pushed above.
  if (index_count == 0)
    return;

  ArenaVector<uint32_t> face_hashes;
  face_hashes.bind(scratch_a, face_count);

  ArenaVector<uint32_t> final_hashes;
  final_hashes.bind(scratch_a, face_count);

  hash_face_geometry(face_counts, face_count, faces, index_count, vertices,
                     scratch_a, scratch_b, face_hashes, final_hashes);

  fold_neighbor_hashes(face_counts, face_count, faces, index_count, scratch_a,
                       scratch_b, face_hashes, final_hashes);

  /**
   * @brief Sortable pairing of a face's final topology hash with its index.
   */
  struct HashNode {
    uint32_t hash;     /**< Final topology hash for the face. */
    int original_face; /**< Index of the face in the original mesh order. */
  };
  HashNode *nodes = scratch_a.allocate_n<HashNode>(face_count);

  for (size_t fi = 0; fi < face_count; ++fi) {
    nodes[fi] = {final_hashes[fi], static_cast<int>(fi)};
  }

  auto hash_greater = [](const HashNode &a, const HashNode &b) {
    return a.hash > b.hash;
  };
  std::sort(nodes, nodes + face_count, hash_greater);

  int current_id = 0;
  topology[nodes[0].original_face] = 0;
  for (size_t i = 1; i < face_count; ++i) {
    if (nodes[i].hash != nodes[i - 1].hash) {
      current_id++;
    }
    topology[nodes[i].original_face] = static_cast<uint16_t>(current_id);
  }
}

/** @brief Classifies mesh faces by topology (see classify_faces_impl).
 * @tparam M MeshLike source type.
 * @param mesh Mesh whose topology array and key receive the classification.
 * @param scratch_a Hashes, corner classes, half-edge maps and final hash sort.
 * @param scratch_b Corner angles and their sort order, then half-edge
 *        pairing records.
 * @param persistent Storage for the topology array when it must grow. */
template <MeshLike M>
[[maybe_unused]] HS_FLASH_MEMBER static void
classify_faces_by_topology(M &mesh, Arena &scratch_a, Arena &scratch_b,
                           Arena &persistent) {
  classify_faces_impl(mesh.get_face_counts_data(), mesh.get_face_counts_size(),
                      mesh.get_faces_data(), mesh.get_faces_size(),
                      mesh.vertices, mesh.topology, mesh.topology_key,
                      scratch_a, scratch_b, persistent);
}

HS_O3_END

} // namespace MeshOps

inline void PolyMesh::clone(const PolyMesh &src, PolyMesh &dst, Arena &arena) {
  MeshOps::clone(src, dst, arena);
}
