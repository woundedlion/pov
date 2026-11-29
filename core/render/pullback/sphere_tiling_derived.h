/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_tiling_derived.h
 * @brief Spherical tiling edges whose arc records are derived per sample. */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <span>
#include <utility>
#include "core/render/pullback/sphere_tiling.h"

namespace Pullback::Source {

/// Coarse cubemap index over projected mesh edges whose arc records are
/// rebuilt from vertex pairs as samples test them.
struct SphereTilingDerivedEdgeView {
  std::span<const math::Vector> vertices; ///< Unit vertex directions.
  /// Edge vertex pairs, lower index in the high half.
  std::span<const uint32_t> vertex_pairs;
  std::span<const uint32_t> offsets;       ///< Cell offsets into candidates.
  std::span<const uint16_t> candidate_ids; ///< Candidate IDs, unless packed.
  /// Byte-packed candidate IDs; `offsets` then count bytes.
  std::span<const uint8_t> packed_ids;
  int steps = 0; ///< Cells along one cube face axis.

  /** @brief Samples edge color position and coverage.
   * @param unit_direction Direction in the solid frame.
   * @param band Prepared edge width and fringe.
   * @return Edge palette coordinate and coverage, matching a stored-record
   * build's coarse index. */
  SphereTilingEdgeValue sample(const math::Vector &unit_direction,
                               const SphereTilingEdgeBand &band) const {
    return sample(unit_direction, band,
                  math::project_cube_face(unit_direction));
  }

  /** @brief Samples edges using a shared cube-face projection.
   * @details An unnormalized plane test screens each candidate; survivors
   * rebuild their record and repeat the stored-record comparison.
   * @param unit_direction Direction in the solid frame.
   * @param band Prepared edge width and fringe.
   * @param projection Dominant cube face for the unit direction.
   * @return Edge palette coordinate and coverage. */
  HS_HOT_FLASH_MEMBER SphereTilingEdgeValue
  sample(const math::Vector &unit_direction, const SphereTilingEdgeBand &band,
         const math::CubeFaceProjection &projection) const {
    using namespace tiling_edges_detail;
    constexpr float SCREEN_SLACK = 1.001f;
    if (vertex_pairs.empty())
      return {};
    const int cell = cell_at(projection, steps);
    float best = band.sine_squared;
    float plane_limit = best * 1.00001f + 1.0e-9f;
    SphereTilingEdge selected;
    bool found = false;
    const auto consider = [&](uint16_t id) HS_HOT_INLINE {
      const uint32_t pair = vertex_pairs[id];
      const auto first = static_cast<uint16_t>(pair >> 16);
      const auto last = static_cast<uint16_t>(pair & UINT16_MAX);
      const auto cross = math::cross(vertices[first], vertices[last]);
      const float side = math::dot(cross, unit_direction);
      if (side * side > plane_limit * SCREEN_SLACK * math::dot(cross, cross))
        return;
      const SphereTilingEdge edge = make_tiling_edge(first, last, vertices);
      const float sine = math::dot(edge.normal, unit_direction);
      const float plane = sine * sine;
      if (plane > plane_limit)
        return;
      float distance = plane;
      if (!projects_to_arc(edge, unit_direction)) {
        const float chord = std::min(
            2.0f, endpoint_chord_squared(edge, unit_direction, vertices));
        distance = chord * (1.0f - 0.25f * chord);
      }
      if (distance < best) {
        best = distance;
        plane_limit = best * 1.00001f + 1.0e-9f;
        selected = edge;
        found = true;
      }
    };
    if (candidate_ids.empty()) {
      uint32_t at = offsets[cell];
      const uint32_t end = offsets[cell + 1];
      const auto read_id = [&] {
        const auto id =
            static_cast<uint16_t>(packed_ids[at] | packed_ids[at + 1] << 8);
        at += 2;
        return id;
      };
      if (at < end) {
        uint16_t id = read_id();
        consider(id);
        while (at < end) {
          const uint8_t step = packed_ids[at++];
          id = step != 0 ? static_cast<uint16_t>(id + step) : read_id();
          consider(id);
        }
      }
    } else {
      for (uint32_t i = offsets[cell]; i < offsets[cell + 1]; ++i)
        consider(candidate_ids[i]);
    }
    if (!found)
      return {};
    const float distance = std::min(band.outer, asinf(sqrtf(best)));
    return {edge_position(selected, unit_direction, vertices),
            1.0f - math::smooth_ramp(band.half_width, band.outer, distance)};
  }
};

/**
 * @brief Builds a registry solid's edges with derived arc records and the
 *        coarse index into a caller-owned block.
 * @details Keeps the unit vertices and the sorted edge vertex pairs in place of
 * stored arc records, for solids whose records outgrow the block, and builds
 * the coarse index SphereTilingGeometry::build would, optionally with its
 * candidate IDs packed into bytes. The face topology waits at the block's top
 * until the index build, so generation and the index transients fit the
 * engine scratch.
 */
class SphereTilingDerivedBuilder {
  using Geometry = SphereTilingGeometry;
  using Block = Geometry::Block;
  using MeshCopy = Geometry::MeshCopy;
  using EdgeKey = Geometry::EdgeKey;
  template <typename T> using Tail = Geometry::Tail<T>;

public:
  /** @brief Builds a registry solid's derived-record geometry into a block.
   * @param registry_index Index into the solids registry.
   * @param block Destination storage; also hosts mesh generation and the face
   *        topology until the index build.
   * @param scratch_a Transient storage for index rows.
   * @param scratch_b Transient storage for index sweeps.
   * @param packed Whether the coarse candidate IDs are packed into bytes.
   * @return Geometry viewing @p block; view() reads it. Traps when the block
   * is too small. */
  static HS_FLASH_MEMBER Geometry build(size_t registry_index,
                                        std::span<uint8_t> block,
                                        Arena &scratch_a, Arena &scratch_b,
                                        bool packed) {
    ScratchScope keep_a(scratch_a);
    ScratchScope keep_b(scratch_b);
    Geometry geometry;
    std::pair<MeshCopy, size_t> copied;
    {
      HS_PROFILE(tiling_mesh);
      copied = copy_mesh(Solids::get_entry(registry_index), block);
    }
    const auto &[mesh, topology] = copied;
    Block lower(block.first(topology));
    {
      HS_PROFILE(tiling_edges);
      geometry.vertices = {lower.take<math::Vector>(mesh.positions.size()),
                           mesh.positions.size()};
      geometry.face_offsets = unique_edges(mesh, lower);
    }
    const auto derived = [&geometry](size_t id) {
      return derived_edge(geometry, id);
    };
    const size_t edge_count = geometry.face_offsets.size();
    const float reach =
        geometry.face_center_reach(mesh, geometry.face_offsets, derived);
    Block output(block);
    output.take<uint8_t>(lower.used());
    {
      HS_PROFILE(tiling_coarse);
      if (packed)
        geometry.narrow_candidates = geometry.build_edge_index<PackedIds>(
            edge_count, derived, reach, output, scratch_a, scratch_b);
      else
        geometry.edge_ids = geometry.build_edge_index<Tail<uint16_t>>(
            edge_count, derived, reach, output, scratch_a, scratch_b);
    }
    geometry.used = output.used();
    return geometry;
  }

  /** @brief Views a build() geometry with its coarse index.
   * @param geometry Geometry build() returned.
   * @return Vertex pairs and candidates owned by its block. */
  static SphereTilingDerivedEdgeView view(const Geometry &geometry) {
    return {
        geometry.vertices,
        geometry.face_offsets,
        geometry.edge_offsets,
        geometry.edge_ids,
        {reinterpret_cast<const uint8_t *>(geometry.narrow_candidates.data()),
         geometry.narrow_candidates.size() * sizeof(uint16_t)},
        geometry.steps};
  }

private:
  // A derived geometry keeps its sorted edge keys in `face_offsets`.
  static HS_FLASH_MEMBER SphereTilingEdge derived_edge(const Geometry &g,
                                                       size_t id) {
    return make_tiling_edge(
        static_cast<uint16_t>(g.face_offsets[id] >> 16),
        static_cast<uint16_t>(g.face_offsets[id] & UINT16_MAX), g.vertices);
  }

  // Generates in the block like SphereTilingGeometry::copy_mesh(), keeps the
  // face topology at the block's top above generation's used space, and moves
  // the normalized positions to the block's start as its unit vertices.
  // Returns the topology's offset, which bounds the records it must outlive.
  static HS_FLASH_MEMBER std::pair<MeshCopy, size_t>
  copy_mesh(const Solids::Entry &entry, std::span<uint8_t> block) {
    constexpr size_t ALIGN = alignof(std::max_align_t);
    const auto base = reinterpret_cast<uintptr_t>(block.data());
    const uintptr_t top =
        (base + block.size() - 2 * sizeof(Arena)) & ~(alignof(Arena) - 1);
    // no death case: the budget test builds every admitted solid in place.
    HS_CHECK(top > base + 2 * ALIGN,
             "sphere tiling: no block room for mesh generation");
    const size_t half = ((top - base) / 2) & ~(ALIGN - 1);
    auto *arenas = reinterpret_cast<Arena *>(top);
    Arena *a = ::new (static_cast<void *>(arenas)) Arena(block.data(), half);
    Arena *b = ::new (static_cast<void *>(arenas + 1))
        Arena(block.data() + half, top - base - half);
    MeshCopy copy;
    uintptr_t topology;
    {
      PolyMesh mesh = entry.generate(*a, *b);
      // no death case: the tiling test builds every solid in the fixed registry.
      HS_CHECK(mesh.num_faces() < Geometry::NO_FACE,
               "sphere tiling: too many faces");
      const size_t count = mesh.vertices.size();
      topology = (top - mesh.face_counts.size() -
                  mesh.faces.size() * sizeof(uint16_t)) &
                 ~(alignof(uint16_t) - 1);
      // no death case: the budget test builds every admitted solid in place.
      HS_CHECK(topology >= base + half + b->get_high_water_mark() &&
                   topology >= base + count * sizeof(math::Vector),
               "sphere tiling: no block room for the mesh topology");
      auto *indices = reinterpret_cast<uint16_t *>(topology);
      auto *counts = reinterpret_cast<uint8_t *>(indices + mesh.faces.size());
      std::copy(mesh.faces.begin(), mesh.faces.end(), indices);
      std::copy(mesh.face_counts.begin(), mesh.face_counts.end(), counts);
      for (size_t i = 0; i < count; ++i)
        mesh.vertices[i] = mesh.vertices[i].normalized();
      // The positions lie at or above the block's start, so a forward copy
      // there keeps every unread position.
      auto *positions = reinterpret_cast<math::Vector *>(block.data());
      std::copy(mesh.vertices.begin(), mesh.vertices.end(), positions);
      copy.positions = {positions, count};
      copy.indices = {indices, mesh.faces.size()};
      copy.counts = {counts, mesh.face_counts.size()};
    }
    std::destroy_at(b);
    std::destroy_at(a);
    return {copy, static_cast<size_t>(topology - base)};
  }

  // Sorted distinct edge keys, kept in the block.
  static HS_FLASH_MEMBER std::span<const EdgeKey>
  unique_edges(const MeshCopy &mesh, Block &block) {
    const auto room = block.free<EdgeKey>();
    Arena keys(reinterpret_cast<uint8_t *>(room.data()),
               room.size() * sizeof(EdgeKey));
    const auto distinct = Geometry::unique_edges(mesh, keys);
    return {block.take<EdgeKey>(distinct.size()), distinct.size()};
  }

  // Ascending candidate IDs, one cell list after another, as bytes: a list's
  // first ID in two bytes, then each ID's step from the last in one, or a zero
  // byte and the ID in two. Kept as 16-bit words; the last may be padded.
  class PackedIds {
    Tail<uint8_t> bytes;
    uint16_t last = 0;
    bool open = false;

  public:
    explicit PackedIds(Block &block) : bytes(block) {}

    void push(uint16_t id) {
      const auto step = static_cast<uint16_t>(id - last);
      if (open && step <= UINT8_MAX) {
        bytes.push(static_cast<uint8_t>(step));
      } else {
        if (open)
          bytes.push(0);
        bytes.push(static_cast<uint8_t>(id & UINT8_MAX));
        bytes.push(static_cast<uint8_t>(id >> 8));
      }
      last = id;
      open = true;
    }

    uint32_t close() {
      open = false;
      return static_cast<uint32_t>(bytes.size());
    }

    std::span<const uint16_t> commit() {
      if (bytes.size() % 2 != 0)
        bytes.push(0);
      const auto written = bytes.commit();
      return {reinterpret_cast<const uint16_t *>(written.data()),
              written.size() / 2};
    }
  };
};

} // namespace Pullback::Source
