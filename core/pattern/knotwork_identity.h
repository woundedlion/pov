/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file knotwork_identity.h
 * @brief Closed-loop identity numbering for spherical knotwork. */

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

#include "core/math/scalar_noise.h"
#include "core/memory.h"
#include "core/pattern/knotwork_solid.h"
#include "core/pattern/knotwork_weave.h"

namespace Pattern {

/** @brief Per-face symmetry mode of spherical polygon knotwork. */
enum class KnotworkSymmetry : uint8_t { SYMMETRIC, RANDOM, DUAL_FACE, ZONAL };

/** @brief Numbering of the closed-curve identity register. */
enum class KnotworkIdentity : uint8_t {
  STRAND, ///< One value per closed loop.
  /// One value per congruent ribbon and center loop class. Vertex loops use
  /// their normalized height.
  TOPOLOGY
};

namespace knotwork_detail {

inline constexpr size_t MAX_WEAVES = 20; ///< Sum of distinct face sizes.

/** @brief Exact routing and numbering key of the closed-curve identities. */
struct StrandIdKey {
  KnotworkSolid solid = KnotworkSolid::TETRAHEDRON; ///< Solid geometry.
  uint8_t bands = 0;                                ///< Strands per edge.
  KnotworkSymmetry symmetry = KnotworkSymmetry::SYMMETRIC; ///< Symmetry mode.
  KnotworkMotif motif = KnotworkMotif::PARALLEL;           ///< Band motif.
  uint8_t small_motif = 0;  ///< Override on smallest faces.
  uint8_t middle_motif = 0; ///< Override on intermediate faces.
  KnotworkCenter center = KnotworkCenter::NONE; ///< Center loop selection.
  KnotworkIdentity identity = KnotworkIdentity::STRAND; ///< Numbering.
  uint8_t vertex_curves = 0; ///< Independent curves per vertex.
  std::array<uint8_t, PolygonSolidTable::MAX_FACES>
      face_base_skip{}; ///< Per-face resolved base skip.

  constexpr bool operator==(const StrandIdKey &) const = default;
};

/** @param table Solid connectivity.
 * @param face Source face.
 * @param shape Local routing.
 * @param side Starting edge.
 * @param band Starting band.
 * @return Global index after crossing the exit edge. */
inline HS_FLASH_MEMBER int ribbon_successor(const PolygonSolidTable &table,
                                            int face, const RibbonShape &shape,
                                            int side, int band) {
  const int edge = (side + shape.skip_for(band)) % shape.sides;
  const auto twin = table.twins[table.face_he_offset[face] + edge];
  const int next_band = shape.mate_band(band);
  return (table.face_he_offset[twin.face] + twin.edge) * shape.bands +
         next_band;
}

/** @brief Numbers the closed ribbon loops and each centered face's first
 *         center curve.
 * @tparam Ribbon Oriented interval with a loop index.
 * @param key Routing and numbering.
 * @param table Solid connectivity table.
 * @param weaves Prepared face weaves.
 * @param face_weave Face-to-weave map.
 * @param owner Face index for each half-edge.
 * @param intervals Measured ribbons in half-edge and band order.
 * @param ribbon_loops Number of closed ribbon loops.
 * @param values Destination holding one entry per ribbon loop in walk order,
 *        then one per centered face in face order.
 * @return Number of distinct identities. */
template <typename Ribbon>
inline HS_FLASH_MEMBER uint16_t number_strand_loops(
    const StrandIdKey &key, const PolygonSolidTable &table,
    const std::array<const FaceWeave *, MAX_WEAVES> &weaves,
    const std::array<uint8_t, PolygonSolidTable::MAX_FACES> &face_weave,
    const uint8_t *owner, std::span<const Ribbon> intervals,
    uint16_t ribbon_loops, uint16_t *values) {
  const size_t bands = key.bands;
  const auto has_center = [&](int f) HS_FLASH_INLINE {
    return weaves[face_weave[f]]->shape.ornament() != KnotworkCenter::NONE;
  };
  bool has_rings = false;
  for (uint8_t f = 0; f < table.face_count; ++f)
    has_rings |= has_center(f);
  const bool zonal = key.symmetry == KnotworkSymmetry::ZONAL;
  const size_t max_loops =
      ribbon_loops + (has_rings ? static_cast<size_t>(table.face_count) : 0u);

  ScratchScope keep_a(scratch_arena_a);
  ScratchScope keep_b(scratch_arena_b);

  uint16_t *ring_loop =
      has_rings ? scratch_arena_a.allocate_n<uint16_t>(table.face_count)
                : nullptr;

  uint32_t *base_hash = scratch_arena_b.allocate_n<uint32_t>(max_loops);
  uint32_t *final_hash = scratch_arena_b.allocate_n<uint32_t>(max_loops);
  uint32_t *neighbor_acc = scratch_arena_b.allocate_n<uint32_t>(max_loops);

  auto *length = scratch_arena_a.make_n<uint16_t>(ribbon_loops);
  auto *step_acc = scratch_arena_b.make_n<uint32_t>(ribbon_loops);
  for (size_t cur = 0; cur < intervals.size(); ++cur) {
    const uint16_t loop = intervals[cur].loop;
    const size_t he = cur / bands;
    const int b = static_cast<int>(cur % bands);
    const uint8_t f = owner[he];
    const RibbonShape &shape = weaves[face_weave[f]]->shape;
    const int sides = shape.sides;
    const int skip = shape.skip_for(b);
    const int sym_band = std::min(b, shape.mate_band(b));
    const uint32_t polar_tag =
        zonal ? static_cast<uint32_t>(table.faces[f].polar_q) : 0u;
    const uint32_t token =
        static_cast<uint32_t>(sides) | (static_cast<uint32_t>(skip) << 5) |
        (static_cast<uint32_t>(sym_band) << 10) | (polar_tag << 14);
    step_acc[loop] += math::fmix32(token);
    ++length[loop];
  }
  for (uint16_t loop = 0; loop < ribbon_loops; ++loop)
    base_hash[loop] =
        math::fmix32((length[loop] << 1) ^ (step_acc[loop] * 0x9E3779B1u));

  uint16_t num_loops = ribbon_loops;
  if (has_rings) {
    for (uint8_t f = 0; f < table.face_count; ++f) {
      if (!has_center(f))
        continue;
      ring_loop[f] = num_loops;
      const RibbonShape &shape = weaves[face_weave[f]]->shape;
      const uint32_t polar_tag =
          zonal ? static_cast<uint32_t>(table.faces[f].polar_q) : 0u;
      const uint32_t token = 1u | (static_cast<uint32_t>(shape.sides) << 1) |
                             (static_cast<uint32_t>(shape.base_skip) << 6) |
                             (polar_tag << 12);
      base_hash[num_loops] = math::fmix32(token ^ 0xA5A50001u);
      ++num_loops;
    }
  }

  // One-hop neighbor fold over shared faces.
  std::fill_n(neighbor_acc, num_loops, 0u);
  for (uint8_t f = 0; f < table.face_count; ++f) {
    const auto face =
        intervals.subspan(static_cast<size_t>(table.face_he_offset[f]) * bands,
                          static_cast<size_t>(table.faces[f].sides) * bands);
    uint32_t face_acc = 0;
    for (const auto &entry : face)
      face_acc += math::fmix32(base_hash[entry.loop]);
    if (has_center(f))
      face_acc += math::fmix32(base_hash[ring_loop[f]]);

    for (const auto &entry : face)
      neighbor_acc[entry.loop] +=
          face_acc - math::fmix32(base_hash[entry.loop]);
    if (has_center(f)) {
      const uint16_t loop = ring_loop[f];
      neighbor_acc[loop] += face_acc - math::fmix32(base_hash[loop]);
    }
  }

  for (uint16_t loop = 0; loop < num_loops; ++loop) {
    final_hash[loop] =
        math::fmix32(base_hash[loop] ^ (neighbor_acc[loop] * 0x85EBCA6Bu));
  }

  uint16_t *order = scratch_arena_a.allocate_n<uint16_t>(num_loops);
  for (uint16_t loop = 0; loop < num_loops; ++loop)
    order[loop] = loop;
  constexpr uint16_t GAPS[] = {701, 301, 132, 57, 23, 10, 4, 1};
  for (uint16_t gap : GAPS) {
    for (uint16_t i = gap; i < num_loops; ++i) {
      const uint16_t key_loop = order[i];
      const uint32_t key_hash = final_hash[key_loop];
      uint16_t j = i;
      while (j >= gap) {
        const uint16_t prev = order[j - gap];
        const uint32_t prev_hash = final_hash[prev];
        if (prev_hash > key_hash || (prev_hash == key_hash && prev < key_loop))
          break;
        order[j] = prev;
        j = static_cast<uint16_t>(j - gap);
      }
      order[j] = key_loop;
    }
  }
  uint16_t id_count = 0;
  if (key.identity == KnotworkIdentity::TOPOLOGY) {
    if (num_loops > 0) {
      uint16_t current_class = 0;
      values[order[0]] = 0;
      for (uint16_t i = 1; i < num_loops; ++i) {
        if (final_hash[order[i]] != final_hash[order[i - 1]])
          ++current_class;
        values[order[i]] = current_class;
      }
      id_count = static_cast<uint16_t>(current_class + 1);
    }
  } else {
    for (uint16_t i = 0; i < num_loops; ++i)
      values[order[i]] = i;
    id_count =
        num_loops +
        (key.center == KnotworkCenter::CONCENTRIC ? table.face_count : 0) +
        table.vertex_count * key.vertex_curves;
  }

  return id_count;
}

} // namespace knotwork_detail
} // namespace Pattern
