/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_tiling_derived.h
 * @brief Spherical tiling edges whose arc records are derived per sample. */

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <span>
#include <type_traits>
#include <utility>
#include "core/render/pullback/sphere_tiling.h"

namespace Pullback::Source {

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
  using CellRange = Geometry::CellRange;
  using CellLimit = Geometry::CellLimit;
  using GridRow = Geometry::GridRow;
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
    const float reach = face_center_reach(geometry, mesh);
    Block output(block);
    output.take<uint8_t>(lower.used());
    {
      HS_PROFILE(tiling_coarse);
      if (packed)
        build_index<true>(geometry, reach, output, scratch_a, scratch_b);
      else
        build_index<false>(geometry, reach, output, scratch_a, scratch_b);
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

  // SphereTilingGeometry::build_edge_index() over derived records; packed
  // candidate IDs keep their cell offsets in bytes.
  template <bool PACKED>
  static HS_FLASH_MEMBER __attribute__((flatten)) void
  build_index(Geometry &g, float nearest_reach, Block &block, Arena &scratch,
              Arena &rows) {
    using namespace tiling_edges_detail;
    ScratchScope transient(scratch);
    const int steps = Geometry::edge_steps(g.face_offsets.size());
    g.steps = steps;
    const int cells = 6 * steps * steps;
    auto *offsets = block.take<uint32_t>(cells + 1);
    offsets[0] = 0;
    auto *row_reach = scratch.make_n<float>(6 * steps);
    GridRow grid(steps, scratch);
    const float resolved = chord_squared(nearest_reach);
    float widest = 0.0f;
    sweep_cells(
        g, steps, nearest_reach, [&](int, int) { return nearest_reach; },
        scratch, rows,
        [&](int face, int x, int y, std::span<const uint16_t> near) {
          grid.load(face, y);
          float nearest = nearest_chord(g, grid.centers[x], near);
          if (near.empty() || nearest > resolved)
            nearest = nearest_chord_full(g, grid.centers[x]);
          offsets[(face * steps + y) * steps + x + 1] =
              std::bit_cast<uint32_t>(nearest);
          const float angle =
              Geometry::cell_limit(nearest, grid.radius_chords[x]).angle;
          float &reach = row_reach[face * steps + y];
          reach = std::max(reach, angle);
          widest = std::max(widest, angle);
        });
    std::conditional_t<PACKED, PackedIds, Tail<uint16_t>> ids(block);
    sweep_cells(
        g, steps, widest,
        [&](int face, int y) { return row_reach[face * steps + y]; }, scratch,
        rows,
        [&](int face, int x, int y, std::span<const uint16_t> near) {
          grid.load(face, y);
          const auto &center = grid.centers[x];
          uint32_t &slot = offsets[(face * steps + y) * steps + x + 1];
          const float nearest = std::bit_cast<float>(slot);
          const float radius_chord = grid.radius_chords[x];
          const CellLimit bounds = Geometry::cell_limit(nearest, radius_chord);
          float limit = bounds.exact ? bounds.upper : -1.0f;
          for (uint16_t id : near) {
            const SphereTilingEdge edge = derived_edge(g, id);
            const float sine = math::dot(edge.normal, center);
            if (Geometry::beyond(sine * sine, bounds.upper))
              continue;
            const float chord = edge_chord_squared(edge, center, g.vertices);
            if (chord > bounds.upper)
              continue;
            if (chord > bounds.lower) {
              if (limit < 0.0f)
                limit = Geometry::coarse_limit(nearest, radius_chord);
              if (chord > limit)
                continue;
            }
            ids.push(id);
          }
          if constexpr (PACKED)
            slot = ids.close();
          else
            slot = static_cast<uint32_t>(ids.size());
        });
    if constexpr (PACKED)
      g.narrow_candidates = ids.commit();
    else
      g.edge_ids = ids.commit();
    g.edge_offsets = {offsets, static_cast<size_t>(cells) + 1};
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

  // SphereTilingGeometry::nearest_chord() over derived records.
  static float nearest_chord(const Geometry &g, const math::Vector &direction,
                             std::span<const uint16_t> near) {
    using namespace tiling_edges_detail;
    size_t first = 0;
    float least = 2.0f;
    for (size_t i = 0; i < near.size(); ++i) {
      const float sine = math::dot(derived_edge(g, near[i]).normal, direction);
      if (sine * sine < least) {
        least = sine * sine;
        first = i;
      }
    }
    if (near.empty())
      return 4.0f;
    float nearest =
        edge_chord_squared(derived_edge(g, near[first]), direction, g.vertices);
    for (size_t i = 0; i < near.size(); ++i) {
      const SphereTilingEdge edge = derived_edge(g, near[i]);
      const float sine = math::dot(edge.normal, direction);
      if (i != first && !Geometry::beyond(sine * sine, nearest))
        nearest =
            std::min(nearest, edge_chord_squared(edge, direction, g.vertices));
    }
    return nearest;
  }

  // SphereTilingGeometry::nearest_chord_full() over derived records.
  static HS_FLASH_MEMBER float
  nearest_chord_full(const Geometry &g, const math::Vector &direction) {
    using namespace tiling_edges_detail;
    float nearest = 4.0f;
    for (size_t id = 0; id < g.face_offsets.size(); ++id)
      nearest = std::min(nearest, edge_chord_squared(derived_edge(g, id),
                                                     direction, g.vertices));
    return nearest;
  }

  // SphereTilingGeometry::face_center_reach() over derived records.
  static HS_FLASH_MEMBER float face_center_reach(const Geometry &g,
                                                 const MeshCopy &mesh) {
    using namespace tiling_edges_detail;
    const auto keys = g.face_offsets;
    float farthest = 0.0f;
    size_t offset = 0;
    for (uint8_t sides : mesh.counts) {
      const auto ids = mesh.indices.subspan(offset, sides);
      offset += sides;
      math::Vector sum{};
      for (uint16_t id : ids)
        sum += g.vertices[id];
      const auto center = math::normalized_or(sum, g.vertices[ids.front()]);
      float nearest = 4.0f;
      uint16_t previous = ids.back();
      for (uint16_t id : ids) {
        const auto match = std::lower_bound(keys.begin(), keys.end(),
                                            Geometry::edge_key(previous, id));
        nearest = std::min(
            nearest,
            edge_chord_squared(
                derived_edge(g, static_cast<size_t>(match - keys.begin())),
                center, g.vertices));
        previous = id;
      }
      farthest = std::max(farthest, chord_angle(nearest));
    }
    return farthest;
  }

  // SphereTilingGeometry::sweep_cells() over derived records: each face's
  // ranges are sized by a counting pass, and a row visits runs of cells whose
  // lists fit the scratch.
  template <typename RowReach, typename Visit>
  static HS_FLASH_MEMBER __attribute__((flatten)) void
  sweep_cells(const Geometry &g, int steps, float cap_reach,
              RowReach &&row_reach, Arena &lists, Arena &work, Visit &&visit) {
    constexpr float SWEEP_MARGIN = Geometry::SWEEP_MARGIN;
    ScratchScope transient(lists);
    const size_t lists_mark = lists.get_offset();
    const size_t edge_total = g.face_offsets.size();
    std::array<uint32_t, SphereTilingNarrowIndex::STEPS + 1> begin;
    std::array<uint32_t, SphereTilingNarrowIndex::STEPS + 1> starts;
    std::array<uint32_t, SphereTilingNarrowIndex::STEPS> next;
    const float step = 2.0f / steps;
    for (int face = 0; face < 6; ++face) {
      size_t count = 0;
      CellRange probe;
      for (size_t id = 0; id < edge_total; ++id)
        count += g.cell_range(derived_edge(g, id), cap_reach + SWEEP_MARGIN,
                              face, steps, probe);
      lists.set_offset(lists_mark);
      auto *ranges = lists.allocate_n<CellRange>(std::max<size_t>(count, 1));
      count = 0;
      for (size_t id = 0; id < edge_total; ++id)
        if (g.cell_range(derived_edge(g, id), cap_reach + SWEEP_MARGIN, face,
                         steps, ranges[count]))
          ranges[count++].edge = static_cast<uint16_t>(id);
      ScratchScope face_scope(work);
      const size_t slots = std::max<size_t>(count, 1);
      auto *order = work.allocate_n<uint16_t>(slots);
      auto *live = work.allocate_n<uint16_t>(slots);
      auto *merged = work.allocate_n<uint16_t>(slots);
      auto *spans = work.allocate_n<uint8_t>(2 * slots);
      const size_t room =
          (work.get_capacity() - work.get_offset()) / sizeof(uint16_t) -
          alignof(uint16_t);
      auto *row = work.allocate_n<uint16_t>(room);
      std::fill_n(starts.begin(), steps + 1, 0u);
      for (size_t i = 0; i < count; ++i)
        ++starts[ranges[i].y0 + 1];
      for (int y = 0; y < steps; ++y)
        starts[y + 1] += starts[y];
      std::copy_n(starts.begin(), steps, next.begin());
      for (size_t i = 0; i < count; ++i)
        order[next[ranges[i].y0]++] = static_cast<uint16_t>(i);
      size_t live_count = 0;
      for (int y = 0; y < steps; ++y) {
        size_t merged_count = 0;
        size_t fresh = starts[y];
        for (size_t i = 0; i < live_count; ++i) {
          const uint16_t kept = live[i];
          for (; fresh < starts[y + 1] && order[fresh] < kept; ++fresh)
            merged[merged_count++] = order[fresh];
          if (ranges[kept].y1 >= y)
            merged[merged_count++] = kept;
        }
        for (; fresh < starts[y + 1]; ++fresh)
          merged[merged_count++] = order[fresh];
        std::swap(live, merged);
        live_count = merged_count;
        const float v = -1.0f + step * (y + 0.5f);
        const float reach = row_reach(face, y) + SWEEP_MARGIN;
        const float sine = reach < 0.5f * math::PI_F ? sinf(reach) : 1.0f;
        std::fill_n(begin.begin(), steps + 1, 0u);
        for (size_t i = 0; i < live_count; ++i) {
          const CellRange &range = ranges[live[i]];
          uint8_t &first = spans[2 * i];
          uint8_t &last = spans[2 * i + 1];
          first = range.x0;
          last = range.x1;
          if (!Geometry::arc_span(derived_edge(g, range.edge), face,
                                  range.long_arc, v, sine, steps, first,
                                  last)) {
            first = 1;
            last = 0;
            continue;
          }
          for (int x = first; x <= last; ++x)
            ++begin[x + 1];
        }
        for (int x = 0; x < steps; ++x)
          begin[x + 1] += begin[x];
        for (int x0 = 0; x0 < steps;) {
          int x1 = x0 + 1;
          while (x1 < steps && begin[x1 + 1] - begin[x0] <= room)
            ++x1;
          // no death case: the budget test builds every admitted solid.
          HS_CHECK(begin[x1] - begin[x0] <= room,
                   "sphere tiling: sweep cell exceeds scratch");
          for (int x = x0; x < x1; ++x)
            next[x] = begin[x] - begin[x0];
          for (size_t i = 0; i < live_count; ++i) {
            const int from = std::max<int>(spans[2 * i], x0);
            const int to = std::min<int>(spans[2 * i + 1], x1 - 1);
            for (int x = from; x <= to; ++x)
              row[next[x]++] = ranges[live[i]].edge;
          }
          for (int x = x0; x < x1; ++x)
            visit(face, x, y,
                  std::span<const uint16_t>(row + begin[x] - begin[x0],
                                            begin[x + 1] - begin[x]));
          x0 = x1;
        }
      }
    }
  }
};

} // namespace Pullback::Source
