/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_knotwork.h
 * @brief Seam-free polygon knotwork with 2, 4 or 6 ports per edge over base meshes. */

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <new>
#include <span>
#include <type_traits>

#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/math/spherical.h"
#include "core/memory.h"
#include "core/pattern/field.h"
#include "core/pattern/ribbon.h"
#include "core/pattern/knotwork_weave.h"
#include "core/pattern/solid_face_geometry.h"

namespace Pattern {

/** @brief Even port counts per polygon edge (keeps total ports even on every
 *        K-gon so every port pairs cleanly without dangling ends). */
enum class KnotworkPorts : uint8_t { TWO, FOUR, SIX };

/** @brief Per-face symmetry mode of spherical polygon knotwork. */
enum class KnotworkSymmetry : uint8_t { SYMMETRIC, RANDOM, DUAL_FACE, ZONAL };

/** @brief Ornament surrounding each shared vertex. */
enum class KnotworkVertex : uint8_t { NONE, LOOP, TREFOIL, MEDALLION };

/** @brief Lit geometry of spherical polygon knotwork. */
enum class KnotworkOutput : uint8_t { RIBBONS, CELL_GLOW };

/** @brief Numbering of the closed-curve identity register. */
enum class KnotworkIdentity : uint8_t {
  STRAND, ///< One value per closed loop.
  /// One value per congruent ribbon and center loop class. Vertex loops use
  /// their normalized height.
  TOPOLOGY
};

/** @brief Passive spherical polygon knotwork controls. */
struct SphereKnotworkParams {
  HS_FLASH_INLINE constexpr bool
  operator==(const SphereKnotworkParams &) const = default;

  float weave = 1.0f; ///< Star weave order / crossing density in [0, 1].
  float seed = 0.0f;  ///< Rounded seed for random face selection.
  /// Ribbon half-width as a fraction of the edge arc at two ports per edge.
  /// Scaled by 3 / (ports + 1).
  float line_thickness = 0.11f;
  float line_softness = 0.05f / 0.11f; ///< Fade fraction of the half-width.
  float border =
      0.0f; ///< Contrasting edge width as a fraction of ribbon half-width.
  uint8_t solid =
      static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON); ///< Registry solid.
  uint8_t ports =
      static_cast<uint8_t>(KnotworkPorts::TWO); ///< Ports per polygon edge.
  uint8_t symmetry = static_cast<uint8_t>(
      KnotworkSymmetry::SYMMETRIC); ///< Face symmetry mode.
  uint8_t curve =
      static_cast<uint8_t>(KnotworkCurve::CELTIC); ///< Ribbon curvature style.
  uint8_t motif =
      static_cast<uint8_t>(KnotworkMotif::PARALLEL); ///< Band motif.
  uint8_t profile =
      static_cast<uint8_t>(KnotworkProfile::SOLID); ///< Ribbon profile style.
  uint8_t output =
      static_cast<uint8_t>(KnotworkOutput::RIBBONS); ///< Lit geometry.
  uint8_t identity = static_cast<uint8_t>(
      KnotworkIdentity::STRAND); ///< Identity register numbering.
  uint8_t small_motif = 0; ///< Smallest faces, zero inherits or motif plus one.
  uint8_t small_curve = 0; ///< Smallest faces, zero inherits or curve plus one.
  uint8_t middle_motif =
      0; ///< Intermediate faces, zero inherits or motif plus one.
  uint8_t middle_curve =
      0; ///< Intermediate faces, zero inherits or curve plus one.
  uint8_t center =
      static_cast<uint8_t>(KnotworkCenter::NONE); ///< Face ornament.
  uint8_t vertex =
      static_cast<uint8_t>(KnotworkVertex::NONE); ///< Vertex ornament.
};

namespace knotwork_detail {

/** @brief Map from edge-normalized face coordinates to outward rays. */
struct FacePlaneLift {
  math::Vector origin; ///< Unsigned ray through the face origin.
  math::Vector x;      ///< Unsigned ray change per unit x.
  math::Vector y;      ///< Unsigned ray change per unit y.
  bool inward;         ///< The unsigned rays point into the sphere.

  /** @param face Polygon face frame with tangent axes. */
  HS_HOT_INLINE explicit FacePlaneLift(const PolygonFaceFrame &face)
      : origin(math::cross(face.ex, face.ey)),
        x(math::cross(face.ey, face.selector)),
        y(math::cross(face.selector, face.ex)),
        inward(math::dot(origin, face.selector) < 0) {}

  /** @param p Point in edge-normalized face coordinates.
   * @return Outward ray through the point, not normalized. */
  HS_HOT_INLINE math::Vector lift(FacePoint2D p) const {
    const auto ray = origin + x * p.x + y * p.y;
    return inward ? ray * -1.0f : ray;
  }
};

/** @brief Gnomonic frame common to all incident faces. */
struct VertexFrame {
  math::Vector axis; ///< Outward vertex direction.
  math::Vector x;    ///< Initial tangent.
  math::Vector y;    ///< Positive angular direction.
  float depth;       ///< Circumradius in edge units.

  /** @param table Solid geometry.
   * @param vertex Mesh vertex index. */
  HS_HOT_FLASH_MEMBER VertexFrame(const PolygonSolidTable &table, int vertex) {
    const auto owner = table.incident[vertex];
    const auto &face = table.faces[owner.face];
    const int side_k = face.sides - MIN_POLYGON_SIDES;
    depth = 1.0f / table.side_edge_len[side_k];
    if (table.catalan()) {
      axis = table.vertices[vertex];
    } else {
      axis = FacePlaneLift(face)
                 .lift((*table.polygons)[side_k].vertices[owner.edge])
                 .normalized();
    }
    const math::Vector pole =
        fabsf(axis.y) < 0.95f ? math::Vector{0, 1, 0} : math::Vector{1, 0, 0};
    x = math::cross(axis, pole).normalized();
    y = math::cross(axis, x);
  }

  /** @param dir Direction to project.
   * @return Tangent position in edge units. */
  HS_HOT_INLINE FacePoint2D project(math::Vector dir) const {
    const float k = depth / fmaxf(1e-6f, math::dot(dir, axis));
    return {math::dot(dir, x) * k, math::dot(dir, y) * k};
  }
};

/** @brief Ordered, alternating visits around a closed vertex ornament. */
struct VertexCrossings {
  /** @brief One visit by an oriented ribbon. */
  struct Visit {
    uint16_t t;      ///< Angular position in Q0.16 turns.
    uint16_t ribbon; ///< Global entry with vertex-over in bit 15.
  };
  std::array<Visit, 8> visits{}; ///< Cyclic crossings.
  uint16_t count = 0;            ///< Number of visits.

  /** @param t Normalized position.
   * @param ribbon Crossing strand.
   * @param over Whether the vertex loop passes over the ribbon.
   * @return False for unresolved contacts. */
  HS_FLASH_MEMBER bool insert(float t, int ribbon, bool over) {
    if (count == static_cast<int>(visits.size()))
      return false;
    const auto phase =
        static_cast<uint16_t>(static_cast<unsigned>(t * 65536.0f));
    int i = count;
    while (i > 0 && visits[i - 1].t > phase) {
      visits[i] = visits[i - 1];
      --i;
    }
    visits[i] = {phase, static_cast<uint16_t>(ribbon | (over ? 0x8000 : 0))};
    ++count;
    return true;
  }

  /** @param t Normalized position.
   * @param crossing Nearest crossing ribbon.
   * @return Smooth signed elevation. */
  HS_HOT_INLINE float sample(float t, int &crossing) const {
    if (!count)
      return 0;
    const float u = t * 65536.0f;
    int next = 0;
    while (next < count && visits[next].t < u)
      ++next;
    const auto &a = visits[next == 0 ? count - 1 : next - 1];
    const auto &b = visits[next == count ? 0 : next];
    const float lo = a.t - (next == 0 ? 65536.0f : 0.0f);
    const float hi = b.t + (next == count ? 65536.0f : 0.0f);
    crossing = (u - lo < hi - u ? a.ribbon : b.ribbon) & 0x7fff;
    const float v = (u - lo) / (hi - lo);
    return ((a.ribbon & 0x8000) ? 1.0f : -1.0f) *
           (1.0f - 2.0f * v * v * (3.0f - 2.0f * v));
  }
};

/** @brief Shared vertex centerlines and per-vertex crossing order. */
struct VertexWeave {
  std::array<VertexCrossings, PolygonSolidTable::MAX_VERTICES>
      crossings{};                  ///< Ordered knots.
  std::array<Ornament, 2> curves{}; ///< Loop and optional inner circle.
};

inline constexpr size_t MAX_WEAVES = 20; ///< Sum of distinct face sizes.

/** @brief Per-(weave, band) cache of sorted ribbon crossing parameters. */
struct VertexCrossingCache {
  static constexpr size_t SLOTS =
      MAX_WEAVES * MAX_BANDS;              ///< Total (weave, band) slots.
  static constexpr size_t CAPACITY = 3072; ///< Cached crossing parameter cap.
  static_assert(MAX_WEAVES <= 32,
                "VertexCrossingCache bitmask requires MAX_WEAVES <= 32");
  static_assert(CAPACITY * sizeof(float) + 2 * SLOTS * sizeof(uint16_t) +
                        2 * alignof(std::max_align_t) <=
                    DEFAULT_SCRATCH_B_SIZE,
                "VertexCrossingCache exceeds scratch_arena_b");

  float *ts = nullptr;       ///< Packed sorted crossing parameters.
  uint16_t *begin = nullptr; ///< First entry index per (weave, band) slot.
  uint16_t *count = nullptr; ///< Entry count per (weave, band) slot.
  size_t used = 0;           ///< Populated parameter count.
  uint32_t cached = 0;       ///< Bitmask of weaves stored in the cache.
  uint32_t overflowed = 0;   ///< Bitmask of weaves that exceeded capacity.

  /** @brief Allocates backing arrays from @p arena under an active scope.
   * @param arena Scratch arena providing backing storage. */
  explicit HS_FLASH_MEMBER VertexCrossingCache(Arena &arena)
      : ts(arena.allocate_n<float>(CAPACITY)),
        begin(arena.allocate_n<uint16_t>(SLOTS)),
        count(arena.allocate_n<uint16_t>(SLOTS)) {}

  /** @brief Visits each crossing parameter along @p band of weave @p weave_idx.
   * @tparam Visit Callback invoked with each crossing parameter in strand order.
   * @param weave_idx Index into the prepared weaves table.
   * @param weave Prepared face weave.
   * @param polygon Canonical polygon geometry for @p weave.
   * @param band Starting band on edge zero.
   * @param visit Callback receiving each crossing parameter. */
  template <typename Visit>
  HS_FLASH_MEMBER void visit(uint8_t weave_idx, const FaceWeave &weave,
                             const PolygonGeometry &polygon, int band,
                             Visit &&visit) {
    const uint32_t bit = uint32_t{1} << weave_idx;
    if ((cached & bit) == 0u) {
      ScratchScope scope_a(scratch_arena_a);
      auto *lines = scratch_arena_a.allocate_n<FaceWeave::Lines>(1);
      weave.fill_centerlines(polygon, *lines);
      bool storing = (overflowed & bit) == 0u;
      bool fit = true;
      uint16_t n = 0;
      const auto on_crossing = [&](float t, float, float, int, bool)
                                   HS_FLASH_INLINE {
                                     if (storing) {
                                       if (used < CAPACITY) {
                                         ts[used++] = t;
                                         ++n;
                                       } else {
                                         fit = false;
                                       }
                                     } else {
                                       visit(t);
                                     }
                                   };
      if (storing) {
        const size_t saved = used;
        for (int b = 0; b < weave.shape.bands; ++b) {
          const size_t slot = static_cast<size_t>(weave_idx) * MAX_BANDS +
                              static_cast<size_t>(b);
          begin[slot] = static_cast<uint16_t>(used);
          n = 0;
          weave.visit_crossings(*lines, b, on_crossing);
          count[slot] = n;
        }
        if (fit) {
          cached |= bit;
        } else {
          used = saved;
          overflowed |= bit;
        }
      }
      if ((cached & bit) == 0u) {
        storing = false;
        weave.visit_crossings(*lines, band, on_crossing);
        return;
      }
    }
    const size_t slot =
        static_cast<size_t>(weave_idx) * MAX_BANDS + static_cast<size_t>(band);
    const float *row = ts + begin[slot];
    const uint16_t n = count[slot];
    for (uint16_t k = 0; k < n; ++k)
      visit(row[k]);
  }
};

/** @brief Instance-local weave orders for concurrently prepared recipes. */
template <size_t Endpoints> struct FaceWeaveSlots {
  std::array<VertexWeave, Endpoints> vertices{}; ///< Endpoint vertex weaves.
  std::array<FaceWeave, Endpoints * MAX_WEAVES>
      weaves{}; ///< Complete cached orders.
  std::array<uint32_t, Endpoints * MAX_WEAVES> ticks{}; ///< LRU use timestamps.
  uint32_t clock = 0; ///< Monotonic access clock.

  /** @brief Preserves LRU ordering across a batch of weave acquisitions.
   * @param count Maximum clock advances in the batch. */
  HS_FLASH_MEMBER void reserve_ticks(uint32_t count) {
    if (clock <= UINT32_MAX - count)
      return;
    const auto prior = ticks;
    clock = 0;
    for (size_t i = 0; i < prior.size(); ++i) {
      if (prior[i] == 0)
        continue;
      uint32_t rank = 1;
      for (uint32_t tick : prior)
        rank += tick != 0 && tick < prior[i];
      ticks[i] = rank;
      ++clock;
    }
  }

  /** @pre Call reserve_ticks before acquiring a batch of weaves.
   * @param shape Strand geometry.
   * @param polygon Regular polygon for the shape's side count.
   * @param outer Line half-width driving lateral 3D rope clearance.
   * @param keep Weaves reserved by another prepared recipe.
   * @return Cached 3D weave for this shape and radius. */
  HS_FLASH_MEMBER const FaceWeave &
  get(const RibbonShape &shape, const PolygonGeometry &polygon,
      float outer = 0.0f, std::span<const FaceWeave *const> keep = {}) {
    size_t victim = weaves.size();
    for (size_t i = 0; i < weaves.size(); ++i) {
      if (weaves[i].shape.sides != 0 && weaves[i].shape == shape &&
          weaves[i].relax_radius == outer) {
        ticks[i] = ++clock;
        return weaves[i];
      }
      if ((victim == weaves.size() || ticks[i] < ticks[victim]) &&
          std::find(keep.begin(), keep.end(), &weaves[i]) == keep.end())
        victim = i;
    }
    // no death case: each recipe can use at most MAX_WEAVES.
    HS_CHECK(victim != weaves.size(), "sphere knotwork: no free face weave");
    FaceWeave &weave = weaves[victim];
    ticks[victim] = ++clock;
    weave.reset();
    weave.shape = shape;
    weave.prepare(polygon, outer);
    return weave;
  }
};

using FaceWeaveCache = FaceWeaveSlots<2>; ///< Retained and incoming recipes.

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
  const int next_band = shape.is_twisted() ? shape.bands - 1 - band : band;
  return (table.face_he_offset[twin.face] + twin.edge) * shape.bands +
         next_band;
}

/** @brief Counts returned by `number_strand_loops`. */
struct StrandLoopIds {
  uint16_t ribbon_loops = 0; ///< Ribbon loops numbered in walk order.
  uint16_t count = 0;        ///< Distinct identities.
};

/** @brief Numbers the closed ribbon loops and each centered face's first
 *         center curve.
 * @param key Routing and numbering.
 * @param table Solid connectivity table.
 * @param weaves Prepared per-weave crossing tables.
 * @param face_weave Face-to-weave map.
 * @param values Destination holding one entry per ribbon loop in walk order,
 *        then one per centered face in face order.
 * @return Ribbon loop and identity counts. */
inline HS_FLASH_MEMBER StrandLoopIds number_strand_loops(
    const StrandIdKey &key, const PolygonSolidTable &table,
    const std::array<const FaceWeave *, MAX_WEAVES> &weaves,
    const std::array<uint8_t, PolygonSolidTable::MAX_FACES> &face_weave,
    uint16_t *values) {
  const int bands = static_cast<int>(key.bands);
  const auto has_center = [&](int f) HS_FLASH_INLINE {
    return weaves[face_weave[f]]->shape.ornament() != KnotworkCenter::NONE;
  };
  bool has_rings = false;
  for (uint8_t f = 0; f < table.face_count; ++f)
    has_rings |= has_center(f);
  const bool zonal = key.symmetry == KnotworkSymmetry::ZONAL;
  const size_t total_strands =
      static_cast<size_t>(table.half_edge_count) * static_cast<size_t>(bands);
  const size_t max_loops =
      total_strands + (has_rings ? static_cast<size_t>(table.face_count) : 0u);

  ScratchScope keep_a(scratch_arena_a);
  ScratchScope keep_b(scratch_arena_b);

  constexpr uint16_t UNVISITED = 0xFFFFu;
  uint16_t *loop_of = scratch_arena_a.allocate_n<uint16_t>(total_strands);
  std::fill_n(loop_of, total_strands, UNVISITED);
  uint16_t *ring_loop =
      has_rings ? scratch_arena_a.allocate_n<uint16_t>(table.face_count)
                : nullptr;
  uint8_t *he_face = scratch_arena_a.allocate_n<uint8_t>(table.half_edge_count);
  uint8_t *he_edge = scratch_arena_a.allocate_n<uint8_t>(table.half_edge_count);

  uint32_t *base_hash = scratch_arena_b.allocate_n<uint32_t>(max_loops);
  uint32_t *final_hash = scratch_arena_b.allocate_n<uint32_t>(max_loops);
  uint32_t *neighbor_acc = scratch_arena_b.allocate_n<uint32_t>(max_loops);

  for (uint8_t f = 0; f < table.face_count; ++f) {
    const uint16_t base = table.face_he_offset[f];
    const uint8_t sides = table.faces[f].sides;
    for (uint8_t s = 0; s < sides; ++s) {
      he_face[base + s] = f;
      he_edge[base + s] = s;
    }
  }

  uint16_t num_loops = 0;
  for (size_t start = 0; start < total_strands; ++start) {
    if (loop_of[start] != UNVISITED)
      continue;
    size_t cur = start;
    uint32_t length = 0;
    uint32_t step_acc = 0;
    do {
      loop_of[cur] = num_loops;
      const size_t he = cur / static_cast<size_t>(bands);
      const int b = static_cast<int>(cur % static_cast<size_t>(bands));
      const uint8_t f = he_face[he];
      const int s = static_cast<int>(he_edge[he]);
      const RibbonShape &shape = weaves[face_weave[f]]->shape;
      const int sides = shape.sides;
      const int skip = shape.skip_for(b);
      const int sym_band = shape.is_twisted() ? std::min(b, bands - 1 - b) : b;
      const uint32_t polar_tag =
          zonal ? static_cast<uint32_t>(table.faces[f].polar_q) : 0u;
      const uint32_t token =
          static_cast<uint32_t>(sides) | (static_cast<uint32_t>(skip) << 5) |
          (static_cast<uint32_t>(sym_band) << 10) | (polar_tag << 14);
      step_acc += math::fmix32(token);
      ++length;

      cur = ribbon_successor(table, f, shape, s, b);
    } while (cur != start);

    base_hash[num_loops] =
        math::fmix32((length << 1) ^ (step_acc * 0x9E3779B1u));
    ++num_loops;
  }
  const uint16_t ribbon_loops = num_loops;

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
    const uint16_t base = table.face_he_offset[f];
    const uint8_t sides = table.faces[f].sides;
    uint32_t face_acc = 0;
    for (uint8_t s = 0; s < sides; ++s) {
      for (int b = 0; b < bands; ++b) {
        const uint16_t loop = loop_of[(static_cast<size_t>(base) + s) *
                                          static_cast<size_t>(bands) +
                                      static_cast<size_t>(b)];
        face_acc += math::fmix32(base_hash[loop]);
      }
    }
    if (has_center(f))
      face_acc += math::fmix32(base_hash[ring_loop[f]]);

    for (uint8_t s = 0; s < sides; ++s) {
      for (int b = 0; b < bands; ++b) {
        const uint16_t loop = loop_of[(static_cast<size_t>(base) + s) *
                                          static_cast<size_t>(bands) +
                                      static_cast<size_t>(b)];
        neighbor_acc[loop] += face_acc - math::fmix32(base_hash[loop]);
      }
    }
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

  return {ribbon_loops, id_count};
}

inline constexpr size_t MAX_SECTOR_SEGS =
    180; ///< Sector-0 segment budget before full-scan fallback.
#if defined(ARDUINO)
inline constexpr size_t MAX_CELL_REFS = 1280; ///< Shipping grid capacity.
#else
inline constexpr size_t MAX_CELL_REFS = 1600; ///< Workbench grid capacity.
#endif

/// Distance over which the heights of two legs blend, in search radii.
inline constexpr float LEG_BLEND = 0.5f;
/// Largest change of a crossing's order that a grid cell leaves unblended.
inline constexpr float LEG_STEP = 0.03f;

/** @brief Excess distance at which another leg stops contributing.
 * @details The blend ends before the search radius drops the farther leg.
 * @param distance Distance of the nearest leg.
 * @param limit Maximum distance of any leg.
 * @return Blend width. */
HS_HOT_INLINE inline float leg_span(float distance, float limit) {
  return fminf(LEG_BLEND * limit, limit - distance);
}

/** @brief Blends the height of a farther leg into the nearest one.
 * @param near_z Height of the nearest leg.
 * @param far_z Height of the farther leg.
 * @param span Blend width; must be positive.
 * @param overlap Blend width left past the excess distance, in (0, span].
 * @return Blended height. */
HS_HOT_INLINE inline float blend_legs(float near_z, float far_z, float span,
                                      float overlap) {
  const float near_weight = span * span;
  const float far_weight = overlap * overlap;
  return (near_weight * near_z + far_weight * far_z) /
         (near_weight + far_weight);
}

/** @brief A sector arc and its strand metadata. */
struct SectorSegHot {
  static constexpr int LEG = 32; ///< Low five bits identify the strand.
  // mark_corners can flag vertices 3 through segments - 3, inclusive.
  static_assert(MAX_STRANDS <= LEG && MAX_STRAND_SEGMENTS - 5 < 256 / LEG);
  static_assert(FaceWeave::MAX_LEGS <= 256 / LEG);
  math::SphericalArc arc; ///< Great-circle frame.
  uint8_t group;          ///< Strand and leg between successive splits.
  uint8_t s_local;        ///< Local side index in [0, sides).
  uint8_t band;           ///< Band index in [0, bands).
  uint8_t seg_idx;        ///< Segment index along the strand.
};

/** @brief Sector-0 segment lists grouped by strand within each cell. */
struct PrecomputedGrid {
  /** @brief Coarse grid for dense weaves. */
  struct Coarse {
    SectorSegHot segments[MAX_SECTOR_SEGS]; ///< Candidate arcs.
    uint16_t offsets[65];                   ///< CSR offsets for 8x8 cells.
    uint8_t refs[MAX_CELL_REFS];            ///< Arc indices in strand order.
  };
  /** @brief Shorter candidate lists for sparse weaves. */
  struct Fine {
    static constexpr int SIDE = 32;        ///< Subdivided grid resolution.
    static constexpr uint8_t END_LEG = 64; ///< Last span of one leg.
    /// First span of a leg whose height blends with the leg before it.
    static constexpr uint8_t BLEND = 128;
    SectorSegHot segments[END_LEG];         ///< Candidate arcs.
    uint16_t offsets[SIDE * SIDE + 1];      ///< CSR offsets.
    math::SphericalArc joins[MAX_BANDS][2]; ///< Canonical first and last arcs.
    uint8_t skip[MAX_BANDS];                ///< Entry-to-exit edge strides.
    float join_limit;   ///< Edge distance beyond which both end caps clip.
    uint8_t refs[3584]; ///< Arc indices in strand order.
  };
  /** @brief Canonical arcs for full-distance cell queries. */
  struct Glow {
    math::SphericalArc arcs[MAX_BANDS][MAX_STRAND_SEGMENTS]; ///< Per band.
  };
  static_assert(sizeof(Fine) <= sizeof(Coarse));
  static_assert(sizeof(Glow) <= sizeof(Coarse));
  union {
    Coarse coarse; ///< Initial sector grid.
    Fine fine;     ///< Subdivision for a weave that fits.
    Glow glow;     ///< Full-distance scan cache.
  };
  /// Starts with empty coarse lists.
  PrecomputedGrid() : coarse{} {}
  uint8_t side = 8;         ///< Active resolution.
  bool grid_valid = false;  ///< Whether the segment grid fits.
  float grid_min_x = 0.0f;  ///< Sector-0 grid origin x.
  float grid_min_y = 0.0f;  ///< Sector-0 grid origin y.
  float grid_inv_dx = 1.0f; ///< Cells per unit along x.
  float grid_inv_dy = 1.0f; ///< Cells per unit along y.
  float t_step = 0.2f;      ///< 1 / seg_count.
};

/** @brief One strand leg seen from a point of a grid cell. */
struct CellLeg {
  int strand; ///< Grid strand, or negative for a center curve.
  float dist; ///< Distance to the leg.
  float z;    ///< Height at the nearest point.
};
/// Largest number of legs in a grid cell, including the center curves.
inline constexpr size_t MAX_CELL_LEGS = PrecomputedGrid::Fine::END_LEG + 2;

/** @brief Finds strands whose order over a crossing changes between two legs.
 * @param weave Prepared ribbon shapes.
 * @param segments Candidate arcs.
 * @param begin First reference in the cell.
 * @param end End of the cell's references.
 * @param turning Strands with several legs in the cell.
 * @param low Lower cell corner in face coordinates.
 * @param high Upper cell corner in face coordinates.
 * @param h Face height in edge units.
 * @param t_step Curve parameter per segment.
 * @param limit Search radius.
 * @param outer Largest stroke radius.
 * @param slack Distance error between samples.
 * @param legs Workspace of MAX_CELL_LEGS entries.
 * @return Bit per strand whose legs need separate heights. */
inline HS_FLASH_MEMBER unsigned
blended_strands(const FaceWeave &weave, const SectorSegHot *segments,
                const uint8_t *begin, const uint8_t *end, unsigned turning,
                FacePoint2D low, FacePoint2D high, float h, float t_step,
                float limit, float outer, float slack, CellLeg *legs) {
  const FacePoint2D samples[] = {
      {0.5f * (low.x + high.x), 0.5f * (low.y + high.y)},
      low,
      {high.x, low.y},
      {low.x, high.y},
      high};
  unsigned pending = turning;
  unsigned blended = 0;
  for (const auto &q : samples) {
    if (!pending)
      break;
    const auto u = math::gnomonic_lift(q.x, q.y, h);
    int count = 0;
    for (const auto *it = begin; it != end;) {
      float best = 1.0e9f, t = 0.0f;
      const SectorSegHot *seg = nullptr;
      uint8_t packed;
      do {
        packed = *it++;
        const auto &candidate =
            segments[packed & (PrecomputedGrid::Fine::END_LEG - 1)];
        float along;
        const float d2 = weave.bends[candidate.band].project(
            u, candidate.arc, candidate.seg_idx, along);
        if (d2 < best) {
          best = d2;
          seg = &candidate;
          t = (static_cast<float>(candidate.seg_idx) + along) * t_step;
        }
      } while (!(packed & PrecomputedGrid::Fine::END_LEG));
      legs[count++] = {seg->group & (SectorSegHot::LEG - 1), sqrtf(best),
                       weave.sample_z(seg->band, t)};
    }
    const int grid_legs = count;
    for (int c = 0; c < weave.center_count(); ++c)
      legs[count++] = {-1 - c, weave.center_curve(c).nearest(q).dist,
                       weave.sample_ring_z(q, weave.shape.sides, c)};
    for (int i = 0; i < grid_legs;) {
      int stop = i + 1, near = i;
      for (; stop < grid_legs && legs[stop].strand == legs[i].strand; ++stop)
        if (legs[stop].dist < legs[near].dist)
          near = stop;
      const float span = (pending >> legs[i].strand) & 1u
                             ? leg_span(legs[near].dist, limit) + slack
                             : 0.0f;
      for (int j = i; j < stop && span > 0.0f; ++j) {
        const float excess = legs[j].dist - legs[near].dist - slack;
        if (j == near || excess >= span)
          continue;
        const float z = legs[near].z;
        const float mixed =
            blend_legs(z, legs[j].z, span, span - fmaxf(0.0f, excess));
        const bool lit = legs[near].dist < outer + slack;
        for (int k = 0; k < count; ++k)
          if ((k < i || k >= stop) && legs[k].dist < limit + slack &&
              (lit || legs[k].dist < outer + slack) &&
              fabsf(ribbon::crossing_order(mixed - legs[k].z) -
                    ribbon::crossing_order(z - legs[k].z)) > LEG_STEP)
            blended |= 1u << legs[i].strand;
      }
      i = stop;
    }
    pending &= ~blended;
  }
  return blended;
}

/**
 * @brief Subdivides the sector grid when the finer lists fit.
 * @param grid Coarse grid, replaced only on success.
 * @param segments Number of arcs in the coarse grid.
 * @param h Face height in edge units.
 * @param shadow_angle Angular reach of the widest shadow.
 * @param padding Extra sine distance per projected span.
 * @param weave Prepared ribbon shapes.
 * @param polygon Canonical face polygon geometry.
 * @param outer Largest stroke radius.
 */
inline HS_FLASH_MEMBER void
refine_sector_grid(PrecomputedGrid &grid, size_t segments, float h,
                   float shadow_angle, const float *padding,
                   const FaceWeave &weave, const PolygonGeometry &polygon,
                   float outer) {
  using Fine = PrecomputedGrid::Fine;
  if (segments > std::extent_v<decltype(Fine::segments)>)
    return;
  constexpr int SIDE = Fine::SIDE;
  constexpr int SCALE = SIDE / 8;
  ScratchScope scope(scratch_arena_a);
  auto &fine = *scratch_arena_a.make<Fine>();
  auto &legs = *scratch_arena_a.make<std::array<CellLeg, MAX_CELL_LEGS>>();
  const float dx = 1.0f / (SCALE * grid.grid_inv_dx);
  const float dy = 1.0f / (SCALE * grid.grid_inv_dy);
  // Gnomonic lift stretches distances by at most 1/h. The cap and
  // normal projections are orthogonal, so their norm is nonexpansive.
  const float radius = 0.5f * sqrtf(dx * dx + dy * dy) / h + 1e-5f;
  const float limit = sinf(shadow_angle);
  const bool faired = weave.shape.faired_interior();
  const float leg_reach = faired ? limit : LEG_BLEND * limit;
  const auto v0 = polygon.vertices[0], v1 = polygon.vertices[1];
  const FacePoint2D edge{v0.x + v1.x, v0.y + v1.y};
  const float edge_offset = edge.x * v0.x + edge.y * v0.y + 1.0e-3f;
  // Allowance for points between the samples of a cell.
  const float slack = 0.125f * radius;
  uint16_t count = 0;
  for (int y = 0; y < SIDE; ++y) {
    for (int x = 0; x < SIDE; ++x) {
      fine.offsets[y * SIDE + x] = count;
      const int parent = (y / SCALE) * 8 + x / SCALE;
      const int end = grid.coarse.offsets[parent + 1];
      const int start = grid.coarse.offsets[parent];
      if (start == end)
        continue;
      const auto center =
          math::gnomonic_lift(grid.grid_min_x + (x + 0.5f) * dx,
                              grid.grid_min_y + (y + 0.5f) * dy, h);
      // Bound the unbent arc distance over this cell, then allow for the
      // maximum bow of each span. Compare spans on the same leg, and legs of
      // the same strand up to their blend distance.
      const auto group_of = [&](int i) HS_FLASH_INLINE {
        return grid.coarse.segments[grid.coarse.refs[i]].group;
      };
      const auto first = count;
      float lower[Fine::END_LEG];
      float strand_bound[MAX_STRANDS];
      unsigned turning = 0;
      int strand = -1;
      float strand_upper = limit;
      int previous = -1;
      for (int i = start; i < end;) {
        const int begin = i;
        const auto group = group_of(i);
        const auto bound = [&](int j, float &low) HS_FLASH_INLINE {
          const auto ref = grid.coarse.refs[j];
          const auto &arc = grid.coarse.segments[ref].arc;
          const float dn = math::dot(center, arc.normal);
          const float cap = math::spherical_arc_cap_sin_sq(center, arc.caps);
          const float distance = sqrtf(dn * dn + cap);
          const float margin = radius + padding[ref];
          low = distance - margin;
          return distance + margin;
        };
        if ((group & (SectorSegHot::LEG - 1)) != strand) {
          strand = group & (SectorSegHot::LEG - 1);
          strand_upper = limit;
          float low;
          for (int j = i;
               j < end && (group_of(j) & (SectorSegHot::LEG - 1)) == strand;
               ++j)
            strand_upper = fminf(strand_upper, bound(j, low));
          strand_bound[strand] = strand_upper;
        }
        float upper = fminf(limit, strand_upper + leg_reach);
        do {
          upper = fminf(upper, bound(i, lower[grid.coarse.refs[i]]));
          ++i;
        } while (i < end && group_of(i) == group);
        const auto leg = count;
        for (int j = begin; j < i; ++j) {
          if (lower[grid.coarse.refs[j]] > upper)
            continue;
          if (count == std::size(fine.refs))
            return;
          fine.refs[count++] = grid.coarse.refs[j];
        }
        if (count != leg) {
          fine.refs[count - 1] |= Fine::END_LEG;
          if (previous == strand) {
            turning |= 1u << strand;
            fine.refs[leg] |= Fine::BLEND;
          }
          previous = strand;
        }
      }
      if (!turning)
        continue;
      const float x0 = grid.grid_min_x + x * dx, y0 = grid.grid_min_y + y * dy;
      // Queries fold into the triangle between the origin and edge zero.
      const auto beyond = [&](FacePoint2D n, float offset) HS_FLASH_INLINE {
        return n.x * (n.x > 0.0f ? x0 : x0 + dx) +
                   n.y * (n.y > 0.0f ? y0 : y0 + dy) >
               offset;
      };
      if (faired || beyond({-v1.y, v1.x}, 1.0e-3f) || beyond(edge, edge_offset))
        continue;
      const unsigned blended = blended_strands(
          weave, grid.coarse.segments, fine.refs + first, fine.refs + count,
          turning, {x0, y0}, {x0 + dx, y0 + dy}, h, grid.t_step, limit, outer,
          slack, legs.data());
      const auto stop = count;
      count = first;
      for (int i = first; i < stop; ++i) {
        const auto ref = fine.refs[i];
        const auto seg = ref & (Fine::END_LEG - 1);
        const int id =
            grid.coarse.segments[seg].group & (SectorSegHot::LEG - 1);
        if (blended & (1u << id)) {
          fine.refs[count++] = ref;
        } else if (lower[seg] <= strand_bound[id]) {
          if (count != first) {
            const auto prior = fine.refs[count - 1] & (Fine::END_LEG - 1);
            if ((grid.coarse.segments[prior].group & (SectorSegHot::LEG - 1)) ==
                id)
              fine.refs[count - 1] &= Fine::END_LEG - 1;
          }
          fine.refs[count++] = static_cast<uint8_t>(seg | Fine::END_LEG);
        }
      }
    }
  }
  fine.offsets[SIDE * SIDE] = count;
  std::copy_n(grid.coarse.segments, segments, fine.segments);
  ::new (&grid.fine) Fine(fine);
  grid.grid_inv_dx *= SCALE;
  grid.grid_inv_dy *= SCALE;
  grid.side = SIDE;
}

/** @brief Builds the great-circle arc of one canonical strand segment.
 * @param line Canonical strand polyline.
 * @param segment Index of the start point.
 * @param h Face height in edge units.
 * @return Oriented great-circle arc. */
inline HS_FLASH_INLINE math::SphericalArc join_arc(const RibbonPolyline &line,
                                                   int segment, float h) {
  const auto a = line.points[segment], b = line.points[segment + 1];
  return math::make_spherical_arc(math::gnomonic_lift(a.x, a.y, h),
                                  math::gnomonic_lift(b.x, b.y, h));
}

/**
 * @brief Builds a conservative Sector-0 segment grid.
 * @param grid Output sector grid to populate.
 * @param weave Prepared 3D face weave holding relaxed canonical centerlines.
 * @param polygon Canonical face polygon geometry.
 * @param shadow_angle Angular search radius in radians.
 * @param outer Largest stroke radius.
 */
inline HS_FLASH_MEMBER void build_sector_grid(PrecomputedGrid &grid,
                                              const FaceWeave &weave,
                                              const PolygonGeometry &polygon,
                                              float shadow_angle, float outer) {
  grid.grid_valid = false;
  ::new (&grid.coarse) PrecomputedGrid::Coarse;
  grid.side = 8;
  const RibbonShape &shape = weave.shape;
  const float h_over_edge = shape.depth;
  const int sides = shape.sides;
  const int bands = shape.bands;
  const auto &canonical = weave.canonical;
  const int nseg = canonical[0].segments;
  grid.t_step = 1.0f / static_cast<float>(nseg);

  const FacePoint2D v0 = polygon.vertices[0];
  const FacePoint2D v1 = polygon.vertices[1];
  const float min_x = fminf(0.0f, v1.x) - 1.0e-3f;
  const float max_x = v0.x + 1.0e-3f;
  const float min_y = -1.0e-3f;
  const float max_y = v1.y + 1.0e-3f;
  const float cell_dx = (max_x - min_x) * 0.125f;
  const float cell_dy = (max_y - min_y) * 0.125f;
  grid.grid_min_x = min_x;
  grid.grid_min_y = min_y;
  grid.grid_inv_dx = 1.0f / cell_dx;
  grid.grid_inv_dy = 1.0f / cell_dy;

  // Sampling folds every query into the triangle (origin, v0, v1).
  uint64_t sector_cells = 0;
  math::Vector cell_u[64]{};
  float cell_reach[64]{};
  const auto normal = polygon.normals[0];
  for (int cy = 0; cy < 8; ++cy) {
    const float y = min_y + static_cast<float>(cy) * cell_dy;
    const float y_hi = y + cell_dy;
    const float qy = y + 0.5f * cell_dy;
    for (int cx = 0; cx < 8; ++cx) {
      const float x = min_x + static_cast<float>(cx) * cell_dx;
      const float upper = polygon.inradius + normal.x * x + normal.y * y;
      const float left = v1.y * (x + cell_dx) - v1.x * (v1.x < 0.0f ? y_hi : y);
      if (upper >= -1.0e-4f && left >= -1.0e-4f) {
        const int cell = (cy << 3) | cx;
        sector_cells |= uint64_t{1} << cell;
        const float x_hi = x + cell_dx;
        const float qx = x + 0.5f * cell_dx;
        const math::Vector center = math::gnomonic_lift(qx, qy, h_over_edge);
        cell_u[cell] = center;
        const FacePoint2D corners[4] = {
            {x, y}, {x_hi, y}, {x, y_hi}, {x_hi, y_hi}};
        float cos_min = 1.0f;
        for (int c = 0; c < 4; ++c) {
          const math::Vector corner =
              math::gnomonic_lift(corners[c].x, corners[c].y, h_over_edge);
          const float dot_val = math::dot(center, corner);
          if (dot_val < cos_min)
            cos_min = dot_val;
        }
        const float cell_angle = acosf(hs::clamp(cos_min, -1.0f, 1.0f));
        const float total = cell_angle + shadow_angle;
        if (total >= 0.5f * math::PI_F) {
          cell_reach[cell] = 1.01f;
        } else {
          cell_reach[cell] = sinf(total);
        }
      }
    }
  }

  size_t seg_total = 0;
  uint8_t cell_counts[64]{};
  ScratchScope keep_a(scratch_arena_a);
  auto *padding = scratch_arena_a.allocate_n<float>(MAX_SECTOR_SEGS);
  uint64_t *seg_cell_mask =
      scratch_arena_a.allocate_n<uint64_t>(MAX_SECTOR_SEGS);
  std::fill_n(seg_cell_mask, MAX_SECTOR_SEGS, uint64_t{0});

  for (int s = 0; s < sides; ++s) {
    const auto rot = polygon.rotations[s];
    for (int b = 0; b < bands; ++b) {
      math::Vector su[MAX_STRAND_SEGMENTS + 1];
      for (int k = 0; k <= nseg; ++k) {
        const auto p = rotate_edge(canonical[b].points[k], rot);
        su[k] = math::gnomonic_lift(p.x, p.y, h_over_edge);
      }
      int group = s * bands + b;
      for (int k = 0; k < nseg; ++k) {
        if (weave.legs[b] & (1u << k))
          group += SectorSegHot::LEG;
        const math::SphericalArc arc =
            math::make_spherical_arc(su[k], su[k + 1]);
        // Bound this span's bow separately. A tight turn need not expand
        // the search radius of every other span in the sector.
        const auto &bends = weave.bends[b];
        const float pad = bends.span_pad(k, (su[k + 1] - su[k]).length());
        uint64_t cmask = 0ull;
        uint64_t tmp = sector_cells;
        while (tmp != 0ull) {
          const int cell = __builtin_ctzll(tmp);
          tmp &= tmp - 1ull;
          float h_tmp = 0.0f;
          const float limit = cell_reach[cell] + pad;
          if (math::spherical_arc_sin_dist_sq(cell_u[cell], arc, h_tmp) <=
              limit * limit)
            cmask |= (1ull << cell);
        }
        if (cmask == 0ull)
          continue;
        if (seg_total >= MAX_SECTOR_SEGS)
          return;
        grid.coarse.segments[seg_total] = {
            arc, static_cast<uint8_t>(group), static_cast<uint8_t>(s),
            static_cast<uint8_t>(b), static_cast<uint8_t>(k)};
        padding[seg_total] = pad;
        seg_cell_mask[seg_total] = cmask;
        tmp = cmask;
        while (tmp != 0ull) {
          const int cell = __builtin_ctzll(tmp);
          tmp &= tmp - 1ull;
          ++cell_counts[cell];
        }
        ++seg_total;
      }
    }
  }

  uint16_t total_refs = 0;
  for (int c = 0; c < 64; ++c) {
    grid.coarse.offsets[c] = total_refs;
    total_refs = static_cast<uint16_t>(total_refs + cell_counts[c]);
  }
  grid.coarse.offsets[64] = total_refs;
  if (total_refs > MAX_CELL_REFS)
    return;

  uint16_t write_pos[64];
  for (int c = 0; c < 64; ++c)
    write_pos[c] = grid.coarse.offsets[c];
  for (size_t i = 0; i < seg_total; ++i) {
    uint64_t tmp = seg_cell_mask[i];
    while (tmp != 0ull) {
      const int cell = __builtin_ctzll(tmp);
      tmp &= tmp - 1ull;
      grid.coarse.refs[write_pos[cell]++] = static_cast<uint8_t>(i);
    }
  }
  refine_sector_grid(grid, seg_total, h_over_edge, shadow_angle, padding, weave,
                     polygon, outer);
  if (grid.side == PrecomputedGrid::Fine::SIDE) {
    const float inv = 1.0f / sqrtf(h_over_edge * h_over_edge +
                                   polygon.inradius * polygon.inradius);
    const float c = h_over_edge * inv;
    const float s = polygon.inradius * inv;
    float limit_sq = 0.0f;
    const auto bound = [&](int edge, math::Vector cap,
                           math::Vector other) HS_SIZE_FLASH_MEMBER {
      const auto n = polygon.normals[edge];
      const math::Vector inward{n.x * c, n.y * c, s};
      const math::Vector mid{-n.x * s, -n.y * s, c};
      // The opposite sector sees the shared midpoint in front of it.
      // Both cap and (cap - other)/2 must project negative to clip at
      // this port. Their deviations from inward bound those projections
      // on a unit ray. A negative midpoint component only helps.
      const auto bound_plane = [&](math::Vector plane) HS_SIZE_FLASH_MEMBER {
        const auto delta =
            plane - inward - mid * fminf(math::dot(plane, mid), 0.0f);
        limit_sq = fmaxf(limit_sq, math::dot(delta, delta));
      };
      bound_plane(cap);
      bound_plane((cap - other) * 0.5f);
    };
    for (int b = 0; b < bands; ++b) {
      const auto &line = canonical[b];
      grid.fine.skip[b] = static_cast<uint8_t>(shape.skip_for(b));
      grid.fine.joins[b][0] = join_arc(line, 0, h_over_edge);
      grid.fine.joins[b][1] = join_arc(line, line.segments - 1, h_over_edge);
      const auto &first = grid.fine.joins[b][0].caps;
      const auto &last = grid.fine.joins[b][1].caps;
      bound(0, first.start, first.end);
      bound(shape.skip_for(b), last.end, last.start);
    }
    // Allow for roundoff between the two local frames.
    grid.fine.join_limit = sqrtf(limit_sq) + 1.0e-4f;
  }
  grid.grid_valid = true;
}

/** @brief Instance-local LRU cache of Sector-0 segment grids.
 * @tparam Endpoints Number of concurrently prepared recipes. */
template <size_t Endpoints> struct SectorGridSlots {
  static_assert(Endpoints == 1 || Endpoints == 2);
  /// A mixed solid can need three grids. A single recipe can cache another weave.
  static constexpr size_t SLOTS = Endpoints == 1 ? 4 : 6;

  /** @brief Key identifying one Sector-0 grid build. */
  struct Key {
    RibbonShape shape{};       ///< Strand geometry.
    float relax_radius = 0.0f; ///< Physical warp half-width.
    float shadow_limit = 0.0f; ///< Padded strand query distance.
    float outer = 0.0f;        ///< Largest stroke radius.
    bool valid = false;        ///< Whether this slot is populated.
    bool cell_glow = false;    ///< Cache canonical arcs for cell distances.
    constexpr bool operator==(const Key &) const = default;
  };

  /** @brief One cached Sector-0 grid entry and LRU timestamp. */
  struct Slot {
    Key key{};              ///< Geometry key.
    uint32_t tick = 0;      ///< Last-use clock tick.
    PrecomputedGrid grid{}; ///< Precomputed Sector-0 segment CSR grid.
  };

  std::array<Slot, SLOTS> slots{}; ///< Cached Sector-0 segment grids.
  uint32_t clock = 0;              ///< Monotonic access clock.

  /** @param weave Prepared 3D face weave holding relaxed canonical centerlines.
   * @param polygon Regular polygon for the shape's side count.
   * @param shadow_limit Maximum relevant spherical sine distance.
   * @param shadow_angle Maximum spherical distance in radians.
   * @param outer Largest stroke radius.
   * @param keep Grids reserved by another prepared recipe.
   * @param acquired Grids acquired for the recipe under construction.
   * @param cell_glow Cache canonical arcs for full-distance scans.
   * @return Cached grid or nullptr if all slots are reserved. */
  HS_FLASH_MEMBER const PrecomputedGrid *
  get(const FaceWeave &weave, const PolygonGeometry &polygon,
      float shadow_limit, float shadow_angle, float outer,
      std::span<const PrecomputedGrid *const> keep,
      std::span<const PrecomputedGrid *const> acquired, bool cell_glow) {
    const Key key{weave.shape, weave.relax_radius, shadow_limit, outer,
                  true,        cell_glow};
    size_t victim = SLOTS;
    for (size_t i = 0; i < SLOTS; ++i) {
      if (slots[i].key == key) {
        slots[i].tick = ++clock;
        return &slots[i].grid;
      }
      if ((victim == SLOTS || slots[i].tick < slots[victim].tick) &&
          std::find(keep.begin(), keep.end(), &slots[i].grid) == keep.end() &&
          std::find(acquired.begin(), acquired.end(), &slots[i].grid) ==
              acquired.end())
        victim = i;
    }
    if (victim == SLOTS)
      return nullptr;
    Slot &dst = slots[victim];
    dst.key = key;
    dst.tick = ++clock;
    if (cell_glow) {
      auto &grid = dst.grid;
      grid.side = 0;
      grid.grid_valid = false;
      ::new (&grid.glow) PrecomputedGrid::Glow;
      for (int b = 0; b < weave.shape.bands; ++b) {
        const auto &line = weave.canonical[b];
        for (int i = 0; i < line.segments; ++i)
          grid.glow.arcs[b][i] = join_arc(line, i, weave.shape.depth);
      }
    } else {
      build_sector_grid(dst.grid, weave, polygon, shadow_angle, outer);
    }
    return &dst.grid;
  }
};

using SectorGridCache = SectorGridSlots<2>; ///< Retained and incoming grids.

} // namespace knotwork_detail

/** @param solid Selected base mesh.
 * @return Immutable cached polygon table for standalone queries. */
inline const PolygonSolidTable *polygon_solid_table(KnotworkSolid solid) {
  static std::array<PolygonSolidTable, Solids::BASE_MESH_COUNT> tables{};
  HS_CHECK(static_cast<size_t>(solid) < tables.size(),
           "polygon_solid_table: invalid solid");
  auto &table = tables[static_cast<size_t>(solid)];
  if (!table.ready)
    knotwork_detail::build_polygon_solid_table(
        solid, table, knotwork_detail::polygon_geometries());
  return &table;
}

/** @brief Analytic polygon knotwork with 2, 4 or 6 ports per edge on
 *        Platonic, Archimedean and Catalan solids. */
struct SphereKnotwork {
  using Coordinate = SphereDirection;  ///< Admitted unit direction.
  using Params = SphereKnotworkParams; ///< Solid, motif and stroke controls.

  using Sample = ribbon::Sample; ///< Visible ribbon layers.

  /** @brief Immutable prepared knotwork controls. */
  struct Prepared {
    const PolygonSolidTable *table = nullptr; ///< Cached solid face frames.
    knotwork_detail::StrandIdKey ids{}; ///< Routing and identity numbering.
    float cell_denom = 1.0f;            ///< Solid-wide cell glow scale.
    float inner = 0.06f;                ///< Inward alpha fade start.
    float outer = 0.11f;                ///< Ribbon half-width.
    float inv_outer = 9.09f;            ///< Reciprocal ribbon half-width.
    float inv_span = 13.986f;           ///< Reciprocal shadow ramp width.
    float shadow_limit = 0.165f;        ///< Max relevant strand distance.
    float shadow_limit_sq = 0.027225f;  ///< Squared shadow limit.
    float join_limit = 0.165f;          ///< Reach of adjoining face end spans.
    float vertex_max_outer = 0.061f;    ///< Vertex ornament half-width cap.
    float vertex_cull_cos = 0.0f;       ///< Cosine threshold for vertex cull.
    KnotworkProfile profile = KnotworkProfile::SOLID; ///< Ribbon profile style.
    KnotworkOutput output = KnotworkOutput::RIBBONS;  ///< Scalar output.
    KnotworkVertex vertex = KnotworkVertex::NONE;     ///< Vertex ornament.
    bool corner_glow_search = false; ///< Glow distances span adjacent faces.
    const knotwork_detail::VertexWeave *vertex_weave =
        nullptr;         ///< Shared vertex curves.
    float border = 0.0f; ///< Fraction of the ribbon width reserved for edging.
    /// Crossing tables indexed by face weave (borrowed from FaceWeaveCache).
    std::array<const knotwork_detail::FaceWeave *, knotwork_detail::MAX_WEAVES>
        weaves{};
    /// Cached Sector-0 grids by weave. Null or !grid_valid means full scan.
    std::array<const knotwork_detail::PrecomputedGrid *,
               knotwork_detail::MAX_WEAVES>
        grids{};
    /// Index of each face's weave.
    std::array<uint8_t, PolygonSolidTable::MAX_FACES> face_weave{};

    float return_join_limit = 0.0f; ///< Edge reach of same-edge return spans.
    /// First (high nibble) and last (low nibble) reachable interior spans.
    uint8_t join_span_ranges[knotwork_detail::MAX_WEAVES]
                            [knotwork_detail::MAX_BANDS]{};

    /** @brief Bounds same-edge return spans that reach their port edge.
     * @param weave_count Number of prepared face weaves. */
    HS_SIZE_FLASH_MEMBER void prepare_join_spans(uint8_t weave_count) {
      using namespace knotwork_detail;
      static_assert(MAX_STRAND_SEGMENTS <= 16);
      for (uint8_t w = 0; w < weave_count; ++w) {
        const auto &weave = *weaves[w];
        const int k = weave.shape.sides - MIN_POLYGON_SIDES;
        const auto normal = (*table->polygons)[k].normals[0];
        const float cosine = table->side_cos_inradius[k];
        const math::Vector inward{normal.x * cosine, normal.y * cosine,
                                  table->side_sin_inradius[k]};
        const float depth = table->side_h_over_edge[k];
        for (int b = 0; b < weave.shape.bands; ++b) {
          if (weave.shape.skip_for(b) != 0)
            continue;
          const auto &line = weave.canonical[b];
          const auto lift = [&](int i) {
            return math::gnomonic_lift(line.points[i].x, line.points[i].y,
                                       depth);
          };
          const auto first_port = lift(0);
          const auto last_port = lift(line.segments);
          const auto edge_mid = (first_port + last_port).normalized();
          const auto &poly = (*table->polygons)[k];
          const auto first_corner = math::gnomonic_lift(
              poly.vertices[0].x, poly.vertices[0].y, depth);
          const auto last_corner = math::gnomonic_lift(
              poly.vertices[1].x, poly.vertices[1].y, depth);
          const bool forward = math::dot(first_corner, first_port) >
                               math::dot(first_corner, last_port);
          // Port dominance at the ends of each edge interval holds throughout it.
          const math::Vector probes[] = {first_corner, edge_mid, last_corner};
          const float cap_dots[] = {
              math::dot(first_corner, forward ? first_port : last_port),
              fmaxf(math::dot(edge_mid, first_port),
                    math::dot(edge_mid, last_port)),
              math::dot(last_corner, forward ? last_port : first_port)};
          auto before = lift(1);
          int first_span = 0;
          int last_span = 0;
          for (int i = 1; i + 1 < line.segments; ++i) {
            const auto after = lift(i + 1);
            const auto &bends = weave.bends[b];
            const float pad = bends.span_pad(i, (after - before).length());
            const float edge_bound =
                fminf(math::dot(inward, before), math::dot(inward, after)) -
                pad;
            if (edge_bound <= shadow_limit + 1.0e-5f) {
              const float max_sine = fminf(0.9999f, shadow_limit + pad);
              const float angle_pad = pad / sqrtf(1.0f - max_sine * max_sine);
              const auto arc = math::make_spherical_arc(before, after);
              bool competes = false;
              for (int j = 0; j < 3; ++j) {
                const auto ray = probes[j];
                float best_dot =
                    fmaxf(math::dot(ray, before), math::dot(ray, after));
                if (math::dot(ray, arc.caps.start) > 0.0f &&
                    math::dot(ray, arc.caps.end) > 0.0f) {
                  const float dn = math::dot(ray, arc.normal);
                  best_dot = sqrtf(fmaxf(0.0f, 1.0f - dn * dn));
                }
                const float sine =
                    sqrtf(fmaxf(0.0f, 1.0f - best_dot * best_dot));
                competes |=
                    sine <= angle_pad ||
                    best_dot + (sine + angle_pad) * angle_pad + 1.0e-6f >=
                        cap_dots[j];
              }
              if (competes || edge_bound < angle_pad ||
                  table->misaligned_mixed_edges || weave.folds(b)) {
                const float sine = hs::clamp(edge_bound, 0.0f, 1.0f);
                const float reach = shadow_limit * sqrtf(1.0f - sine * sine) -
                                    sine * sqrtf(1.0f - shadow_limit_sq);
                return_join_limit = fmaxf(return_join_limit, reach + 1.0e-5f);
                if (first_span == 0)
                  first_span = i;
                last_span = i;
              }
            }
            before = after;
          }
          join_span_ranges[w][b] =
              static_cast<uint8_t>((first_span << 4) | last_span);
        }
      }
    }

    /** @return Curves per vertex. */
    HS_HOT_INLINE int vertex_count() const {
      return vertex == KnotworkVertex::MEDALLION
                 ? 2
                 : vertex != KnotworkVertex::NONE;
    }

    /** @param dst Destination for vertex crossing lists.
     * @param scale Curve radius adjustment.
     * @param cache Per-(weave, band) crossing parameter cache.
     * @return Whether every contact is resolved. */
    HS_FLASH_MEMBER bool
    build_vertices(knotwork_detail::VertexWeave &dst, float scale,
                   knotwork_detail::VertexCrossingCache &cache) const {
      using namespace knotwork_detail;
      const float depth =
          1.0f / table->side_edge_len[table->max_sides - MIN_POLYGON_SIDES];
      const auto radius = [&](float f) HS_FLASH_INLINE {
        return depth * tanf(f * table->edge_arc) * scale;
      };
      dst.curves[0] =
          vertex == KnotworkVertex::TREFOIL
              ? Ornament{radius(0.18f), depth, 3, radius(0.061f), 8}
              : Ornament{
                    radius(vertex == KnotworkVertex::MEDALLION ? 0.24f : 0.20f),
                    depth};
      dst.curves[1] = {radius(0.043f), depth};
      const auto &curve = dst.curves[0];
      const float bound = curve.radius + curve.amplitude;
      for (int v = 0; v < table->vertex_count; ++v) {
        const VertexFrame frame(*table, v);
        auto &crossings = dst.crossings[v];
        crossings.count = 0;
        auto corner = table->incident[v];
        do {
          const auto &face = table->faces[corner.face];
          const uint8_t weave_idx = face_weave[corner.face];
          const auto &weave = *weaves[weave_idx];
          const auto &polygon =
              (*table->polygons)[face.sides - MIN_POLYGON_SIDES];
          const auto vertex_point = polygon.vertices[corner.edge];
          // In-face distances shrink by a factor no smaller than cos(tilt).
          const float height =
              table->side_height[face.sides - MIN_POLYGON_SIDES];
          const float margin = table->catalan() ? 0.0f : bound / height;
          const FacePlaneLift plane(face);
          const auto ray = [&](FacePoint2D p) HS_FLASH_INLINE {
            if (table->catalan())
              return FaceSector(*table, corner.face,
                                math::angular_sector(p.x, p.y, face.sides))
                  .lift(p);
            return plane.lift(p);
          };
          for (int side = 0; side < face.sides; ++side) {
            const auto rot = polygon.rotations[side];
            const auto local = unrotate_edge(vertex_point, rot);
            for (int band = 0; band < weave.shape.bands; ++band) {
              const auto &line = weave.canonical[band];
              if (!table->catalan() && line.outside(local, margin))
                continue;
              const int index = (table->face_he_offset[corner.face] + side) *
                                    weave.shape.bands +
                                band;
              const auto lift = [&](FacePoint2D p) HS_FLASH_INLINE {
                return ray(rotate_edge(p, rot));
              };
              auto previous = lift(line.points[0]);
              auto p = frame.project(previous);
              for (int i = 1; i <= line.segments; ++i) {
                const auto current = lift(line.points[i]);
                const auto q = frame.project(current);
                float t;
                const float d = dist_segment_squared({}, p, q, t);
                if (vertex == KnotworkVertex::MEDALLION &&
                    d <= dst.curves[1].radius * dst.curves[1].radius)
                  return false;
                if (d <= bound * bound) {
                  bool valid = true;
                  const auto record = [&](float h) HS_FLASH_MEMBER {
                    const auto hit = curve.nearest(lerp_point(p, q, h));
                    if (h < 1e-5f || h > 1.0f - 1e-5f) {
                      valid = false;
                      return;
                    }
                    // A new closed contour reverses the checkerboard inside it.
                    const bool inside =
                        curve.nearest(lerp_point(p, q, h - 1e-5f)).inside;
                    bool ribbon_over = ((band & 1) == 0) != inside;
                    const float x = h * math::dot(previous, frame.axis);
                    const float y = (1 - h) * math::dot(current, frame.axis);
                    const float position =
                        (i - 1 + x / (x + y)) / line.segments;
                    cache.visit(weave_idx, weave, polygon, band,
                                [&](float t) HS_FLASH_INLINE {
                                  if (fabsf(t - position) < 1e-5f)
                                    valid = false;
                                  if (t < position)
                                    ribbon_over = !ribbon_over;
                                });
                    if (!crossings.insert(hit.t, index, !ribbon_over))
                      valid = false;
                  };
                  if (!curve.intersect(p, q, record) || !valid)
                    return false;
                }
                p = q;
                previous = current;
              }
            }
          }
          const auto twin =
              table->twins[table->face_he_offset[corner.face] + corner.edge];
          corner = {twin.face,
                    static_cast<uint8_t>((twin.edge + 1) %
                                         table->faces[twin.face].sides)};
        } while (corner.face != table->incident[v].face);
        if (crossings.count % 2)
          return false;
        for (int i = 0; i < crossings.count; ++i) {
          const auto &a = crossings.visits[i];
          const auto &b = crossings.visits[(i + 1) % crossings.count];
          if (static_cast<uint16_t>(b.t - a.t) < 8 ||
              ((a.ribbon ^ b.ribbon) & 0x8000) == 0)
            return false;
        }
      }
      return true;
    }

    /** @brief Resolves vertex ornament crossings across scale retries.
     * @param dst Destination for vertex crossing lists. */
    HS_FLASH_MEMBER void
    resolve_vertices(knotwork_detail::VertexWeave &dst) const {
      using namespace knotwork_detail;
      ScratchScope scope_b(scratch_arena_b);
      VertexCrossingCache cache(scratch_arena_b);
      float scale = 1.0f;
      while (!build_vertices(dst, scale, cache)) {
        scale *= 0.92f;
        // no death case: the centerlines leave an open neighborhood of each vertex.
        HS_CHECK(scale > 1e-5f, "sphere knotwork: unresolved vertex crossings");
      }
    }

    /** @brief Bounds neighbor end caps in the sampling face's coordinates.
     * @return Largest edge distance at which a mixed-face join can contribute. */
    HS_SIZE_FLASH_MEMBER float mixed_join_limit() const {
      using namespace knotwork_detail;
      const auto port_frame = [&](int f, int edge, int band,
                                  int end) HS_SIZE_FLASH_MEMBER {
        const auto &face = table->faces[f];
        const int k = face.sides - MIN_POLYGON_SIDES;
        const auto &fine = grids[face_weave[f]]->fine;
        const int side =
            (edge + face.sides - (end ? fine.skip[band] : 0)) % face.sides;
        const auto rot = (*table->polygons)[k].rotations[side];
        const auto world = [&](math::Vector v) HS_FLASH_INLINE {
          return table->to_world(face, rotate_edge(v, rot));
        };
        const auto &arc = fine.joins[band][end];
        return math::SphericalArc{world(arc.normal),
                                  {world(end ? arc.caps.end : arc.caps.start),
                                   world(end ? arc.caps.start : arc.caps.end)}};
      };
      float limit_sq = 0.0f;
      for (int f = 0; f < table->face_count; ++f) {
        const auto &face = table->faces[f];
        const auto k = face.sides - MIN_POLYGON_SIDES;
        for (int edge = 0; edge < face.sides; ++edge) {
          const auto twin = table->twins[table->face_he_offset[f] + edge];
          const auto w = face_weave[twin.face];
          const auto &other = *weaves[w];
          const auto n = (*table->polygons)[k].normals[edge];
          const auto inward =
              table->to_world(face, {n.x * table->side_cos_inradius[k],
                                     n.y * table->side_cos_inradius[k],
                                     table->side_sin_inradius[k]});
          for (int band = 0; band < other.shape.bands; ++band) {
            for (int end = 0; end < 2; ++end) {
              const auto remote = port_frame(twin.face, twin.edge, band, end);
              // Both projections must be negative to clip at the shared port.
              const auto bound = [&](math::Vector v) HS_FLASH_INLINE {
                auto residual = inward + v;
                residual = residual -
                           face.selector *
                               fminf(0.0f, math::dot(residual, face.selector) /
                                               math::dot(face.selector,
                                                         face.selector));
                limit_sq = fmaxf(limit_sq, math::dot(residual, residual));
              };
              const auto tangent = remote.caps.start;
              bound(tangent);
              bound((tangent - remote.caps.end) * 0.5f);
              if (!table->misaligned_mixed_edges ||
                  face.sides == other.shape.sides)
                continue;

              // A lit clipped cap lies within this chord radius of its port.
              // The two world projection axes need not be orthonormal.
              const auto normal = remote.normal;
              const float scale_sq = fminf(math::dot(tangent, tangent),
                                           math::dot(normal, normal)) -
                                     fabsf(math::dot(tangent, normal));
              if (scale_sq <= shadow_limit_sq)
                return shadow_limit;
              const float sine_sq = shadow_limit_sq / scale_sq;
              const float radius =
                  sqrtf(2.0f * sine_sq / (1.0f + sqrtf(1.0f - sine_sq)));
              auto port = math::cross(tangent, normal).normalized();
              if (math::dot(port, face.selector) < 0.0f)
                port = -port;
              if (math::dot(port, face.selector) <=
                  radius * face.selector.length())
                return shadow_limit;
              const auto upper = [&](math::Vector v) {
                return math::dot(port, v) + radius * v.length();
              };

              const auto &local = *weaves[face_weave[f]];
              const bool twist = (end ? other : local).shape.is_twisted();
              const int b = twist ? local.shape.bands - 1 - band : band;
              const auto here = port_frame(f, edge, b, !end);
              const auto delta = math::dot(here.normal, normal) < 0.0f
                                     ? here.normal + normal
                                     : here.normal - normal;
              // Port bend displacement is bounded by max(t^3 (1-t)) = 27/256.
              const float slope = std::abs(
                  local.bends[b].slope(end ? 1 : MAX_STRAND_SEGMENTS - 1));
              const float pad = (here.caps.start + here.caps.end).length() *
                                slope *
                                (27.0f / (256.0f * RibbonBends::SLOPE_SCALE));
              const float error =
                  fabsf(math::dot(port, delta)) + radius * delta.length() + pad;
              const float far = fmaxf(0.0f, upper(-here.caps.end));
              // Beyond this edge distance the local span starts in front of
              // the ray and beats the clipped cap even at the far endpoint.
              const float reach = fmaxf(
                  upper(inward - here.caps.start),
                  upper(inward + tangent) +
                      sqrtf(error * (2.0f * shadow_limit + error) + far * far));
              limit_sq = fmaxf(limit_sq, reach * reach);
            }
          }
        }
      }
      return sqrtf(limit_sq) + 1.0e-4f;
    }

    /** @brief Constructs default prepared controls. */
    Prepared() = default;
    /** @brief Validates and prepares knotwork controls backed by caller caches.
     * @param params Passive knotwork controls.
     * @param crossings Instance-owned crossing cache.
     * @param solids Instance-owned polyhedron table cache.
     * @param grid_cache Optional instance-owned Sector-0 segment grid cache. */
    template <size_t Endpoints>
    HS_FLASH_MEMBER Prepared(
        const Params &params,
        knotwork_detail::FaceWeaveSlots<Endpoints> &crossings,
        knotwork_detail::PolygonSolidSlots<Endpoints> &solids,
        knotwork_detail::SectorGridSlots<Endpoints> *grid_cache = nullptr) {
      reset(params, crossings, solids, grid_cache);
    }

    /** @brief Resets and prepares knotwork controls in place.
     * @param params Passive knotwork controls.
     * @param crossings Instance-owned crossing cache.
     * @param solids Instance-owned polyhedron table cache.
     * @param grid_cache Optional instance-owned Sector-0 segment grid cache.
     * @param keep Another prepared recipe borrowing from the same caches. */
    template <size_t Endpoints>
    HS_FLASH_MEMBER void
    reset(const Params &params,
          knotwork_detail::FaceWeaveSlots<Endpoints> &crossings,
          knotwork_detail::PolygonSolidSlots<Endpoints> &solids,
          knotwork_detail::SectorGridSlots<Endpoints> *grid_cache = nullptr,
          const Prepared *keep = nullptr) {
      using namespace knotwork_detail;
      HS_CHECK(valid(params), "sphere knotwork: invalid parameters");
      weaves = {};
      grids = {};
      face_weave = {};
      const auto solid = static_cast<KnotworkSolid>(params.solid);
      table = solids.get(solid, keep ? keep->table : nullptr);
      cell_denom = fmaxf(
          0.05f * table->edge_arc,
          0.45f *
              table->side_sin_inradius[table->max_sides - MIN_POLYGON_SIDES]);
      const uint32_t seed = static_cast<uint32_t>(lroundf(params.seed));
      const int bands = static_cast<int>(params.ports) + 1;
      const int ports = bands * 2;
      const float width_scale = 3.0f / static_cast<float>(ports + 1);
      const float relax_outer = params.line_thickness * width_scale;
      const float outer_rad =
          fminf(relax_outer * table->edge_arc, 0.45f * math::PI_F);
      const float inner_rad = outer_rad * (1.0f - params.line_softness);
      outer = sinf(outer_rad);
      inner = sinf(inner_rad);
      inv_outer = outer > 1.0e-4f ? 1.0f / outer : 0.0f;
      vertex = static_cast<KnotworkVertex>(params.vertex);
      border = params.border;
      profile = static_cast<KnotworkProfile>(params.profile);
      output = static_cast<KnotworkOutput>(params.output);
      const float max_outer = (profile == KnotworkProfile::CALLIGRAPHIC ||
                               profile == KnotworkProfile::BEADED)
                                  ? outer * ribbon::MAX_PROFILE_SCALE
                                  : outer;
      const float span = fmaxf(0.01f * table->edge_arc, max_outer * 0.65f);
      inv_span = 1.0f / span;
      // Cell joins and vertex elevation blending use the full search span.
      const float reach =
          output == KnotworkOutput::RIBBONS && vertex == KnotworkVertex::NONE
              ? ribbon::SHADOW_GAP * span
              : span;
      shadow_limit = fminf(max_outer * 0.85f + reach, 0.99f);
      shadow_limit_sq = shadow_limit * shadow_limit;
      const float shadow_angle = asinf(shadow_limit);
      join_limit = shadow_limit;
      vertex_max_outer =
          sinf(fminf(0.061f * table->edge_arc, 0.45f * math::PI_F));
      vertex_cull_cos =
          cosf(fminf(0.32f * table->edge_arc + shadow_angle, math::PI_F));

      const auto symmetry = static_cast<KnotworkSymmetry>(params.symmetry);
      std::array<std::array<uint8_t, MAX_POLYGON_SIDES>,
                 MAX_POLYGON_SIDES - MIN_POLYGON_SIDES + 1>
          shape_ids{};
      ids = {};
      ids.solid = solid;
      ids.bands = static_cast<uint8_t>(bands);
      ids.symmetry = symmetry;
      ids.motif = static_cast<KnotworkMotif>(params.motif);
      ids.small_motif = params.small_motif;
      ids.middle_motif = params.middle_motif;
      ids.center = static_cast<KnotworkCenter>(params.center);
      ids.identity = static_cast<KnotworkIdentity>(params.identity);
      if (ids.identity == KnotworkIdentity::STRAND)
        ids.vertex_curves = static_cast<uint8_t>(vertex_count());

      const auto keep_weaves =
          keep ? std::span<const FaceWeave *const>{keep->weaves}
               : std::span<const FaceWeave *const>{};
      crossings.reserve_ticks(MAX_WEAVES);
      uint8_t next = 0;
      for (uint8_t f = 0; f < table->face_count; ++f) {
        const int sides = table->faces[f].sides;
        const int max_idx = sides - 1;
        const float scaled = params.weave * static_cast<float>(max_idx);
        int idx = 0;
        float order_frac = 0.0f;
        if (symmetry == KnotworkSymmetry::SYMMETRIC) {
          idx = hs::clamp(static_cast<int>(lroundf(scaled)), 0, max_idx);
          order_frac = scaled - static_cast<float>(idx);
        } else if (symmetry == KnotworkSymmetry::RANDOM) {
          const int limit = std::min(static_cast<int>(ceilf(scaled)), max_idx);
          idx = std::min(static_cast<int>(math::hash01(f, seed) *
                                          static_cast<float>(limit + 1)),
                         limit);
        } else if (symmetry == KnotworkSymmetry::DUAL_FACE) {
          const int primary =
              hs::clamp(static_cast<int>(lroundf(scaled)), 0, max_idx);
          if (table->max_sides > table->min_sides) {
            if (sides == static_cast<int>(table->max_sides))
              idx = primary;
            else if (sides == static_cast<int>(table->min_sides))
              idx = max_idx - primary;
            else
              idx = (primary + (max_idx >> 1)) % (max_idx + 1);
          } else {
            idx = (f & 1u) != 0u ? (max_idx - primary) : primary;
          }
        } else {
          const float eq = 1.0f - static_cast<float>(table->faces[f].polar_q) *
                                      (1.0f / 255.0f);
          idx = hs::clamp(static_cast<int>(lroundf(scaled * eq)), 0, max_idx);
        }

        uint8_t &id = shape_ids[sides - MIN_POLYGON_SIDES][idx];
        if (id == 0) {
          // no death case: the solid registry fits the face weave budget.
          HS_CHECK(next < weaves.size(), "sphere knotwork: weave budget");
          const int half = sides / 2;
          const int raw = idx - 1;
          int skip = raw >= half ? raw + 1 : raw;
          if (idx == 0)
            skip = sides - 1;
          else if (idx == 1)
            skip = 0;
          else if (idx == max_idx)
            skip = half;
          const auto resolve = [&](uint8_t base, uint8_t small,
                                   uint8_t middle) HS_FLASH_INLINE {
            if (sides == table->max_sides)
              return base;
            const uint8_t choice = sides == table->min_sides ? small : middle;
            return choice ? static_cast<uint8_t>(choice - 1) : base;
          };
          const auto motif = static_cast<KnotworkMotif>(
              resolve(params.motif, params.small_motif, params.middle_motif));
          const auto curve = static_cast<KnotworkCurve>(
              resolve(params.curve, params.small_curve, params.middle_curve));
          float base_pull = 0.36f;
          if (curve == KnotworkCurve::ISLAMIC)
            base_pull = 0.16f;
          else if (curve == KnotworkCurve::BAROQUE)
            base_pull = 0.56f;
          else if (curve == KnotworkCurve::GIRIH)
            base_pull = 0.24f;
          else if (curve == KnotworkCurve::GOTHIC)
            base_pull = 0.34f;
          else if (curve == KnotworkCurve::CLOVER)
            base_pull = 0.44f;
          const float corner_pull = hs::clamp(base_pull + 0.08f, 0.16f, 0.62f);

          const RibbonShape shape = {
              hs::clamp(base_pull - 0.04f * order_frac, 0.12f, 0.62f),
              corner_pull,
              static_cast<uint8_t>(sides),
              static_cast<uint8_t>(bands),
              static_cast<uint8_t>(skip),
              curve,
              motif,
              ids.center,
              table->side_h_over_edge[sides - MIN_POLYGON_SIDES]};
          const auto &polygon = (*table->polygons)[sides - MIN_POLYGON_SIDES];
          weaves[next] =
              &crossings.get(shape, polygon, relax_outer, keep_weaves);
          id = ++next;
        }
        face_weave[f] = id - 1;
        ids.face_base_skip[f] = weaves[face_weave[f]]->shape.base_skip;
      }

      std::memset(join_span_ranges, 0, sizeof(join_span_ranges));
      return_join_limit = 0.0f;
      corner_glow_search = next > 1 || weaves[0]->shape.deformed() ||
                           weaves[0]->shape.is_twisted();
      if (next > 1)
        prepare_join_spans(next);

      vertex_weave = nullptr;
      if (vertex_count() > 0) {
        auto &dst =
            crossings
                .vertices[Endpoints > 1 && keep &&
                          keep->vertex_weave == &crossings.vertices.front()];
        resolve_vertices(dst);
        vertex_weave = &dst;
      }
      if (grid_cache != nullptr && next <= SectorGridSlots<Endpoints>::SLOTS) {
        using GridPointers = std::span<const PrecomputedGrid *const>;
        const auto keep_grids = keep ? GridPointers{keep->grids}.first(
                                           SectorGridSlots<Endpoints>::SLOTS)
                                     : GridPointers{};
        float reach_limit = 0.0f;
        for (uint8_t w = 0; w < next; ++w) {
          const int side_k = weaves[w]->shape.sides - MIN_POLYGON_SIDES;
          const auto &polygon = (*table->polygons)[side_k];
          grids[w] = grid_cache->get(*weaves[w], polygon, shadow_limit,
                                     shadow_angle, max_outer, keep_grids,
                                     GridPointers{grids}.first(w),
                                     output == KnotworkOutput::CELL_GLOW);
          const auto *g = grids[w];
          reach_limit =
              fmaxf(reach_limit, g && g->side == PrecomputedGrid::Fine::SIDE
                                     ? g->fine.join_limit
                                     : shadow_limit);
        }
        // Catalan sectors distort the canonical return distance.
        if (table->min_sides == table->max_sides &&
            (!table->catalan() || return_join_limit == 0.0f))
          join_limit =
              fminf(shadow_limit, fmaxf(reach_limit, return_join_limit));
        else if (!table->catalan() &&
                 (!table->misaligned_mixed_edges ||
                  return_join_limit == 0.0f) &&
                 reach_limit < shadow_limit)
          join_limit =
              fminf(shadow_limit, fmaxf(return_join_limit, mixed_join_limit()));
      }
    }
  };

  using SegmentLengths = knotwork_detail::SegmentLengths; ///< Canonical metric.
  /** @brief Strand registers for a hit on the oriented centerline. */
  struct Strand {
    float progress; ///< Whole-loop fraction.
    float distance; ///< Source radians.
    float piece;    ///< Table entry plus the oriented fraction along it.
    float identity; ///< Loop identity in [0, 1].
  };

  /** @brief Measured circumference of a nonempty loop. */
  struct Loop {
    float length = 0; ///< Source radians.

    /** @param radians Measured circumference. */
    HS_FLASH_MEMBER void set(float radians) {
      // no death case: every admitted curve has at least two distinct points.
      HS_CHECK(std::isfinite(radians) && radians > 0,
               "sphere knotwork: invalid loop length");
      length = radians;
    }
  };

  /** @brief Oriented distances shared by the prepared face weaves. */
  struct Metrics {
    static constexpr size_t MAX_ENTRIES =
        knotwork_detail::MAX_GLOBAL_STRANDS +
        PolygonSolidTable::MAX_HALF_EDGES +
        4; ///< Euler bound on ribbons and pairs of ornament curves.
    static constexpr size_t MAX_LOOPS =
        knotwork_detail::MAX_GLOBAL_STRANDS /
        2; ///< Ribbon loops visit at least two faces.
    static constexpr size_t MAX_IDENTITIES =
        MAX_LOOPS + PolygonSolidTable::MAX_HALF_EDGES +
        4; ///< Ribbon loops and the Euler bound on ornament curve pairs.
    static constexpr float IDENTITY_SCALE =
        1.0f / 65535.0f; ///< Decodes a stored identity onto [0, 1].
    /** @brief Loop and Q0.16 endpoint progress for one oriented ribbon. */
    struct Ribbon {
      uint16_t loop;  ///< Index into the loop length table.
      uint16_t begin; ///< Entry fraction in Q0.16.
      uint16_t end;   ///< Exit fraction in Q0.16, with zero denoting one turn.
    };
    /// Oriented loop intervals indexed by entry half-edge and band.
    std::array<Ribbon, knotwork_detail::MAX_GLOBAL_STRANDS> intervals{};
    std::array<Loop, MAX_LOOPS> loops{}; ///< Ribbon loop lengths.
    std::array<uint16_t, MAX_IDENTITIES>
        identity{}; ///< Per-loop identity in units of `IDENTITY_SCALE`.
    knotwork_detail::StrandIdKey ids{}; ///< Routing and identity numbering.
    std::array<std::array<Loop, 2>, knotwork_detail::MAX_WEAVES>
        center_lengths{}; ///< Congruent center loops.
    std::array<knotwork_detail::Ornament::HalfLobe, knotwork_detail::MAX_WEAVES>
        center_arcs{};                                ///< Center lobe prefixes.
    knotwork_detail::Ornament::HalfLobe vertex_arc{}; ///< Vertex lobe prefixes.
    std::array<Loop, 2> vertex_lengths{}; ///< Congruent vertex loops.
    std::array<uint16_t, PolygonSolidTable::MAX_FACES>
        centers{}; ///< First loop on each face.
    std::array<std::array<SegmentLengths, knotwork_detail::MAX_BANDS>,
               knotwork_detail::MAX_WEAVES>
        segments{}; ///< Rotationally shared metrics.
    std::array<knotwork_detail::RibbonShape, knotwork_detail::MAX_WEAVES>
        shapes{}; ///< Canonical geometry key.
    std::array<uint8_t, PolygonSolidTable::MAX_FACES>
        face_weave{};          ///< Per-face routing.
    uint16_t ribbon_loops = 0; ///< First face loop index.
    uint16_t vertices = 0;     ///< First vertex loop index.
    uint16_t count = 0;        ///< Total loops.
    uint16_t ribbons = 0;      ///< Total ribbon entries.
    KnotworkVertex vertex{};   ///< Vertex geometry.
    float outer = 0;           ///< Sine of the ribbon's angular half-width.

    /** @param p Prepared geometry.
     * @return Whether this table describes the final centerlines. */
    HS_FLASH_INLINE bool matches(const Prepared &p) const {
      if (!count || vertex != p.vertex || outer != p.outer ||
          face_weave != p.face_weave || ids != p.ids)
        return false;
      for (size_t i = 0; i < p.weaves.size() && p.weaves[i]; ++i)
        if (shapes[i] != p.weaves[i]->shape)
          return false;
      return true;
    }

    /** @param p Prepared geometry. */
    HS_FLASH_MEMBER void build(const Prepared &p) {
      using namespace knotwork_detail;
      const auto &table = *p.table;
      vertex = p.vertex;
      outer = p.outer;
      face_weave = p.face_weave;
      ids = p.ids;
      const int bands = p.weaves[0]->shape.bands;
      ribbons = static_cast<uint16_t>(table.half_edge_count * bands);
      count = 0;
      ScratchScope keep(scratch_arena_a);
      auto *owner = scratch_arena_a.allocate_n<uint8_t>(table.half_edge_count);
      auto *distance_at = scratch_arena_a.allocate_n<float>(ribbons);
      auto *numbers =
          scratch_arena_a.allocate_n<uint16_t>(ribbons + table.face_count);
      const auto numbered =
          number_strand_loops(ids, table, p.weaves, face_weave, numbers);
      const float scale = numbered.count > 1
                              ? 1.0f / static_cast<float>(numbered.count - 1)
                              : 0.0f;
      const auto encode = [](float value) HS_FLASH_INLINE {
        return static_cast<uint16_t>(
            lroundf(hs::clamp(value, 0.0f, 1.0f) / IDENTITY_SCALE));
      };
      const bool per_loop = ids.identity == KnotworkIdentity::STRAND;
      std::array<bool, knotwork_detail::MAX_WEAVES> measured{};
      for (int f = 0; f < table.face_count; ++f) {
        const auto &face = table.faces[f];
        std::fill_n(owner + table.face_he_offset[f], face.sides, f);
        const auto w = face_weave[f];
        if (measured[w])
          continue;
        measured[w] = true;
        const auto &weave = *p.weaves[w];
        shapes[w] = weave.shape;
        for (int c = 0; c < weave.center_count(); ++c)
          center_lengths[w][c].set(
              weave.center_curve(c).measure(center_arcs[w]));
        for (int b = 0; b < bands; ++b) {
          const auto &line = weave.canonical[b];
          auto &lengths = segments[w][b].prefix;
          for (int i = 0; i < line.segments; ++i)
            lengths[i + 1] =
                lengths[i] + SegmentLengths::arc(line.points[i],
                                                 line.points[i + 1],
                                                 weave.shape.depth);
          const float length = lengths[line.segments];
          segments[w][b].inv_length = 1.0f / length;
          segments[w][b].arc_scale = length * length * (1.0f / 6.0f);
        }
      }

      constexpr uint16_t UNVISITED = 0xffff;
      std::fill_n(intervals.begin(), ribbons, Ribbon{UNVISITED, 0, 0});
      for (int start = 0; start < ribbons; ++start) {
        if (intervals[start].loop != UNVISITED)
          continue;
        int current = start;
        double distance = 0;
        do {
          const int he = current / bands, b = current % bands;
          const int f = owner[he], w = face_weave[f];
          auto &entry = intervals[current];
          entry.loop = count;
          distance_at[current] = static_cast<float>(distance);
          distance += segments[w][b].prefix[p.weaves[w]->canonical[b].segments];
          current = ribbon_successor(table, f, shapes[w],
                                     he - table.face_he_offset[f], b);
          entry.end = static_cast<uint16_t>(current);
        } while (current != start);
        loops[count++].set(static_cast<float>(distance));
      }
      for (int i = 0; i < ribbons; ++i) {
        auto &entry = intervals[i];
        entry.begin = static_cast<uint16_t>(
            fminf(65535.0f,
                  distance_at[i] / loops[entry.loop].length * 65536.0f + 0.5f));
      }
      // The exit port borrows its successor's quantized entry, including the seam.
      for (int i = 0; i < ribbons; ++i)
        intervals[i].end = intervals[intervals[i].end].begin;
      // Convert vertex distances to fractions once the loop walk is complete.
      for (size_t w = 0; w < measured.size(); ++w) {
        if (!measured[w])
          continue;
        for (int b = 0; b < bands; ++b) {
          auto &curve = segments[w][b];
          const int n = p.weaves[w]->canonical[b].segments;
          for (int j = 1; j < n; ++j)
            curve.prefix[j] *= curve.inv_length;
          curve.prefix[n] = 1.0f;
        }
      }
      ribbon_loops = count;
      // no death case: both walks start at the same entries and successors.
      HS_CHECK(numbered.ribbon_loops == ribbon_loops,
               "sphere knotwork: loop numbering mismatch");
      for (int loop = 0; loop < ribbon_loops; ++loop)
        identity[loop] = encode(numbers[loop] * scale);
      int ring = ribbon_loops;
      for (int f = 0; f < table.face_count; ++f) {
        centers[f] = count;
        const auto &weave = *p.weaves[face_weave[f]];
        if (weave.shape.ornament() == KnotworkCenter::NONE)
          continue;
        const float first = numbers[ring++];
        const float second =
            per_loop
                ? static_cast<float>(numbered.count -
                                     table.vertex_count * ids.vertex_curves -
                                     table.face_count + f)
                : first;
        for (int c = 0; c < weave.center_count(); ++c)
          identity[count++] = encode((c ? second : first) * scale);
      }
      vertices = count;
      for (int c = 0; c < p.vertex_count(); ++c)
        vertex_lengths[c].set(p.vertex_weave->curves[c].measure(vertex_arc));
      for (int v = 0; v < table.vertex_count; ++v) {
        const float height =
            0.5f + 0.5f * knotwork_detail::VertexFrame(table, v).axis.y;
        const int first =
            numbered.count - (table.vertex_count - v) * ids.vertex_curves;
        for (int c = 0; c < p.vertex_count(); ++c)
          identity[count++] =
              encode(per_loop ? static_cast<float>(first + c) * scale : height);
      }
    }

    /** @param p Prepared geometry.
     * @param face Source face.
     * @param side Entry edge.
     * @param band Entry band.
     * @param hit Position along the spherical centerline.
     * @return Strand attributes at the closest point. */
    HS_HOT_INLINE Strand ribbon(const Prepared &p, int face, int side, int band,
                                knotwork_detail::ArcHit hit) const {
      const auto &curve = segments[face_weave[face]][band];
      return ribbon(p, face, side, band,
                    curve.prefix[hit.segment] + hit.radians * curve.inv_length);
    }

    /** @param p Prepared geometry.
     * @param face Source face.
     * @param side Entry edge.
     * @param band Entry band.
     * @param fraction Position along the ribbon in [0, 1].
     * @return Strand attributes at that position. */
    HS_HOT_INLINE Strand ribbon(const Prepared &p, int face, int side, int band,
                                float fraction) const {
      const int w = face_weave[face];
      const int index =
          (p.table->face_he_offset[face] + side) * shapes[w].bands + band;
      const auto &entry = intervals[index];
      const float start = entry.begin * (1.0f / 65536.0f);
      const float end = entry.end ? entry.end * (1.0f / 65536.0f) : 1.0f;
      const float progress = start + fraction * (end - start);
      const float t_loop = progress >= 1.0f ? 0.0f : progress;
      return {t_loop, t_loop * loops[entry.loop].length,
              piece_register(static_cast<float>(index), fraction),
              identity[entry.loop] * IDENTITY_SCALE};
    }

    /** @param id Loop index.
     * @param curve Shared loop length.
     * @param progress Normalized distance on a closed single-piece curve.
     * @return Ornament strand attributes. */
    HS_HOT_INLINE Strand closed(int id, const Loop &curve,
                                float progress) const {
      if (progress >= 1.0f)
        progress = 0;
      return {progress, progress * curve.length,
              piece_register(static_cast<float>(ribbons + id - ribbon_loops),
                             progress),
              identity[id] * IDENTITY_SCALE};
    }
  };

  /** @brief Instance-local arc tables for retained endpoints.
   * @tparam Slots Number of independent live recipes. */
  template <size_t Slots> struct MetricSlots {
    static_assert(Slots == 1 || Slots == 2);
    mutable std::array<Metrics, Slots> entries{}; ///< Endpoint tables.
    mutable unsigned recent = 0;                  ///< Last accessed slot.
    mutable unsigned builds = 0;                  ///< Cache misses.

    /** @param p Prepared recipe.
     * @param keep Another live endpoint.
     * @return Borrowed distances for this recipe. */
    HS_LATE_FLASH_MEMBER const Metrics &
    prepare(const Prepared &p, const Metrics *keep = nullptr) const {
      if (entries[recent].matches(p))
        return entries[recent];
      if constexpr (Slots > 1) {
        recent = 1 - recent;
        if (entries[recent].matches(p))
          return entries[recent];
        if (&entries[recent] == keep)
          recent = 1 - recent;
      }
      entries[recent].build(p);
      ++builds;
      return entries[recent];
    }
  };

  using MetricCache = MetricSlots<2>; ///< Retained endpoint distances.

  /** @brief Checks the finite bounded knotwork recipe.
   * @param params Knotwork controls.
   * @return Whether preparation admits the recipe. */
  HS_SIZE_FLASH_MEMBER static bool valid(const Params &params) {
    return parameter_in_range(params.weave, SPHERE_KNOTWORK_WEAVE) &&
           parameter_in_range(params.seed, PATTERN_SEED) &&
           parameter_in_range(params.line_thickness,
                              SPHERE_KNOTWORK_LINE_THICKNESS) &&
           parameter_in_range(params.line_softness,
                              SPHERE_KNOTWORK_LINE_SOFTNESS) &&
           params.solid < Solids::BASE_MESH_COUNT &&
           params.ports <= static_cast<uint8_t>(KnotworkPorts::SIX) &&
           params.symmetry <= static_cast<uint8_t>(KnotworkSymmetry::ZONAL) &&
           params.curve <= static_cast<uint8_t>(KnotworkCurve::SERPENTINE) &&
           params.motif <= static_cast<uint8_t>(KnotworkMotif::OUROBOROS) &&
           params.small_motif <=
               static_cast<uint8_t>(KnotworkMotif::OUROBOROS) + 1 &&
           params.middle_motif <=
               static_cast<uint8_t>(KnotworkMotif::OUROBOROS) + 1 &&
           params.small_curve <=
               static_cast<uint8_t>(KnotworkCurve::SERPENTINE) + 1 &&
           params.middle_curve <=
               static_cast<uint8_t>(KnotworkCurve::SERPENTINE) + 1 &&
           params.center <= static_cast<uint8_t>(KnotworkCenter::CONCENTRIC) &&
           params.vertex <= static_cast<uint8_t>(KnotworkVertex::MEDALLION) &&
           parameter_in_range(params.border, RIBBON_BORDER) &&
           params.profile <= static_cast<uint8_t>(KnotworkProfile::BEADED) &&
           params.output <= static_cast<uint8_t>(KnotworkOutput::CELL_GLOW) &&
           params.identity <= static_cast<uint8_t>(KnotworkIdentity::TOPOLOGY);
  }

  /** @brief Resolves immutable knotwork controls using caller-owned caches.
   * @details The result borrows cache storage. A later call on the same caches
   * can overwrite it. Each call with a vertex ornament replaces the
   * previous vertex weave.
   * @param params Knotwork controls.
   * @param crossings Instance-owned crossing cache.
   * @param solids Instance-owned polyhedron table cache.
   * @param grid_cache Optional Sector-0 segment grid cache.
   * @return Prepared knotwork pattern. */
  static Prepared
  prepare(const Params &params, knotwork_detail::FaceWeaveCache &crossings,
          knotwork_detail::PolygonSolidCache &solids,
          knotwork_detail::SectorGridCache *grid_cache = nullptr) {
    return Prepared(params, crossings, solids, grid_cache);
  }

  /** @brief Standalone helper for direct kernel callers without a store.
   * @details The result borrows cache storage. A later call to this overload
   * can overwrite it. Each call with a vertex ornament replaces the
   * previous vertex weave.
   * @param params Knotwork controls.
   * @return Prepared knotwork pattern backed by process-local test caches. */
  static Prepared prepare(const Params &params) {
    static knotwork_detail::FaceWeaveCache standalone_crossings{};
    static knotwork_detail::PolygonSolidCache standalone_solids{};
    return Prepared(params, standalone_crossings, standalone_solids);
  }

  /// Synthetic strand index for center ornaments.
  static constexpr int RING_STRAND = -1;
  /// Synthetic strand index for vertex ornaments.
  static constexpr int VERTEX_STRAND = -2;
  /// Maximum nearby candidate strands tracked per sphere pixel.
  static constexpr int MAX_NEAR = 12;

  /** @brief Nearest candidate strand record collected for pixel shading. */
  struct NearStrand {
    float dist;    ///< Spherical sine distance to the strand centerline.
    float t;       ///< Normalized curve parameter along the strand in [0, 1].
    float z;       ///< Smooth 3D weave elevation at the nearest point.
    int8_t strand; ///< Strand slot or negative ornament sentinel.
    uint8_t side;  ///< Local polygon edge or ornament curve index.
    uint8_t band;  ///< Band index in [0, bands).
    bool resolved; ///< Whether the strand attributes are already resolved.
  };

  /** @brief Inserts a candidate strand into the bounded closest-strand list.
   * @param near Fixed-capacity array of candidate strands.
   * @param near_count Active count in @p near, updated in place.
   * @param entry Candidate strand.
   * @return Assigned slot, or -1 when discarded. */
  HS_HOT_INLINE static int push_near(NearStrand *near, int &near_count,
                                     const NearStrand &entry) {
    if (__builtin_expect(near_count < MAX_NEAR, 1)) {
      near[near_count] = entry;
      return near_count++;
    }
    return replace_farthest(near, entry);
  }

  /** @param near Full candidate list.
   * @param entry Candidate strand.
   * @return Replaced slot, or -1 if the new strand is too far away. */
  HS_SIZE_FLASH_MEMBER static int replace_farthest(NearStrand *near,
                                                   const NearStrand &entry) {
    int slot = 0;
    for (int k = 1; k < MAX_NEAR; ++k)
      if (near[k].dist > near[slot].dist)
        slot = k;
    if (entry.dist >= near[slot].dist)
      return -1;
    near[slot] = entry;
    return slot;
  }

  /** @brief Folds another leg into its strand's nearest hit.
   * @details Heights blend as the legs approach the same distance, so the
   * weave order is continuous where the nearest leg changes.
   * @param hit Nearest hit on the strand, updated in place.
   * @param leg Hit on another leg.
   * @param limit Maximum distance of either hit.
   * @return Whether @p leg became the nearest hit. */
  HS_HOT_INLINE static bool merge_leg(NearStrand &hit, const NearStrand &leg,
                                      float limit) {
    const bool nearer = leg.dist < hit.dist;
    const float excess = fabsf(leg.dist - hit.dist);
    float far_z = leg.z;
    if (nearer) {
      far_z = hit.z;
      hit = leg;
    }
    const float span = knotwork_detail::leg_span(hit.dist, limit);
    const float overlap = span - excess;
    if (overlap > 0.0f)
      hit.z = knotwork_detail::blend_legs(hit.z, far_z, span, overlap);
    return nearer;
  }

  /** @brief Finds the nearest arc per strand or material leg in one grid cell.
   * @tparam FINE Whether the grid is subdivided.
   * @param grid Sector grid with references grouped by strand.
   * @param cell Selected cell.
   * @param u_eval Sector-local query.
   * @param weave Prepared ribbon shapes.
   * @param sector Rotation back to the source sector.
   * @param near Output candidates.
   * @param shadow_limit Maximum distance.
   * @param metrics Whether folds separate material coordinates.
   * @param need_height Whether a lone hit needs its elevation.
   * @return Number of nearby strands. */
  template <bool FINE>
  HS_HOT_INLINE static int
  scan_cell(const knotwork_detail::PrecomputedGrid &grid, int cell,
            const math::Vector &u_eval, const knotwork_detail::FaceWeave &weave,
            int sector, NearStrand *near, float shadow_limit, bool metrics,
            bool need_height) {
    using namespace knotwork_detail;
    using Fine = PrecomputedGrid::Fine;
    const auto &lists = [&]() -> const auto & {
      if constexpr (FINE)
        return grid.fine;
      else
        return grid.coarse;
    }();
    constexpr uint8_t NONE = 255;
    static_assert(MAX_SECTOR_SEGS <= NONE);
    const auto *segments = lists.segments;
    const auto *it = lists.refs + lists.offsets[cell];
    const auto *end = lists.refs + lists.offsets[cell + 1];
    const int sides = weave.shape.sides;
    const int bands = weave.shape.bands;
    const float limit_sq = shadow_limit * shadow_limit;
    const bool separate = metrics && weave.shape.faired_interior();
    int near_count = 0;
    unsigned held = SectorSegHot::LEG; // Strand of the last hit.
    while (it != end) {
      unsigned group;
      bool fused;
      if constexpr (FINE) {
        fused = (*it & Fine::BLEND) && held != SectorSegHot::LEG && !separate;
      } else {
        group = segments[*it].group;
        fused = (group & (SectorSegHot::LEG - 1)) == held && !separate;
      }
      uint8_t best_ref = NONE;
      float best_d2 = limit_sq;
      if (__builtin_expect(fused, 0)) {
        const float dist = near[near_count - 1].dist;
        const float reach = dist + leg_span(dist, shadow_limit);
        best_d2 = reach * reach;
      } else if constexpr (FINE) {
        held = SectorSegHot::LEG;
      }
      float best_h = 0.0f;
      bool last;
      do {
        const uint8_t packed = *it++;
        const uint8_t ref = FINE ? packed & (Fine::END_LEG - 1) : packed;
        if constexpr (FINE)
          last = (packed & Fine::END_LEG) != 0;
        else
          last = it == end || segments[*it].group != group;
        const auto &seg = segments[ref];
        const float dn = math::dot(u_eval, seg.arc.normal);
        const float ta = math::dot(u_eval, seg.arc.caps.start);
        const float tb = math::dot(u_eval, seg.arc.caps.end);
        float h;
        const float d2 =
            weave.bends[seg.band].distance_sq(seg.seg_idx, dn, ta, tb, h);
        if (d2 < best_d2) {
          best_h = h;
          best_d2 = d2;
          best_ref = ref;
        }
      } while (!last);
      if (best_ref == NONE)
        continue;
      const auto &seg = segments[best_ref];
      const float t = (static_cast<float>(seg.seg_idx) + best_h) * grid.t_step;
      // A lone solid strand needs no weave height.
      const float z = near_count || it != end || need_height
                          ? weave.sample_z(seg.band, t)
                          : 0.0f;
      int s_orig = static_cast<int>(seg.s_local) + sector;
      if (s_orig >= sides)
        s_orig -= sides;
      const NearStrand hit{sqrtf(best_d2),
                           t,
                           z,
                           static_cast<int8_t>(s_orig * bands + seg.band),
                           static_cast<uint8_t>(s_orig),
                           seg.band,
                           false};
      if (__builtin_expect(fused, 0)) {
        merge_leg(near[near_count - 1], hit, shadow_limit);
        continue;
      }
      const int slot = push_near(near, near_count, hit);
      held = slot == near_count - 1 ? seg.group & (SectorSegHot::LEG - 1)
                                    : SectorSegHot::LEG;
    }
    return near_count;
  }

  /** @copydoc scan_cell */
  HS_HOT_ITCM_MEMBER static int
  sample_grid(const knotwork_detail::PrecomputedGrid &grid, int cell,
              const math::Vector &u_eval,
              const knotwork_detail::FaceWeave &weave, int sector,
              NearStrand *near, float shadow_limit, bool metrics,
              bool need_height) {
#if defined(__arm__)
    // Offsets the scan loops within ITCM; the function's entry stays aligned.
    asm volatile("b.w 1f\n.space 16\n1:");
#endif
    return scan_cell<true>(grid, cell, u_eval, weave, sector, near,
                           shadow_limit, metrics, need_height);
  }

  /** @copydoc scan_cell */
  HS_SIZE_FLASH_MEMBER static int
  sample_coarse_grid(const knotwork_detail::PrecomputedGrid &grid, int cell,
                     const math::Vector &u_eval,
                     const knotwork_detail::FaceWeave &weave, int sector,
                     NearStrand *near, float shadow_limit, bool metrics,
                     bool need_height) {
    return scan_cell<false>(grid, cell, u_eval, weave, sector, near,
                            shadow_limit, metrics, need_height);
  }

  /** @brief Full-scan fallback evaluating all face polylines on the unit sphere.
   * @param q 2D gnomonic face coordinates.
   * @param u_x Face-local unit ray x-component.
   * @param u_y Face-local unit ray y-component.
   * @param u_z Face-local unit ray outward normal component.
   * @param h_over_edge Face plane height divided by edge length.
   * @param polygon Regular polygon geometry for the face side count.
   * @param weave Prepared face weave centerlines and height LUTs.
   * @param prepared Immutable knotwork controls.
   * @param cell_glow Whether CELL_GLOW minimum strand distance is required.
   * @param near Fixed-capacity closest-strand buffer.
   * @param near_count Active strand count in @p near.
   * @param min_strand_dist Running minimum spherical sine distance across strands.
   * @param face_idx Containing face.
   * @param attributes Resolved attributes indexed by the candidate slot.
   * @param metrics Bound strand metrics when shading a fragment. */
  HS_SIZE_FLASH_MEMBER static void sample_full_scan(
      knotwork_detail::FacePoint2D q, float u_x, float u_y, float u_z,
      float h_over_edge, const knotwork_detail::PolygonGeometry &polygon,
      const knotwork_detail::FaceWeave &weave, const Prepared &prepared,
      bool cell_glow, NearStrand *near, int &near_count, float &min_strand_dist,
      int face_idx, Strand *attributes, const Metrics *metrics) {
    using namespace knotwork_detail;
    const int sides = weave.shape.sides;
    const int bands = weave.shape.bands;
    const float shadow_limit = prepared.shadow_limit;
    const bool separate = metrics && weave.shape.faired_interior();
    float cull_margin_2d = 0.0f;
    if (!cell_glow) {
      const float r_poly = polygon.vertices[0].x;
      const float theta_max = atan2f(r_poly, h_over_edge);
      const float total_angle =
          theta_max + asinf(fminf(1.0f, shadow_limit + weave.bend_margin()));
      cull_margin_2d = total_angle < 1.50f
                           ? h_over_edge * tanf(total_angle) - r_poly
                           : 1.0e6f;
    }
    for (int s = 0; s < sides; ++s) {
      const auto rot = polygon.rotations[s];
      const auto local = unrotate_edge(q, rot);
      const auto local_u = unrotate_edge(math::Vector{u_x, u_y, u_z}, rot);
      for (int b = 0; b < bands; ++b) {
        const auto &line = weave.canonical[b];
        if (!cell_glow && line.outside(local, cull_margin_2d))
          continue;
        unsigned stops = (1u << line.segments) | weave.legs[b];
        int previous = -1;
        int first = 0;
        while (stops) {
          const int end = std::countr_zero(stops);
          stops &= stops - 1;
          ArcHit hit;
          const auto *grid = prepared.grids[prepared.face_weave[face_idx]];
          const auto *arcs = cell_glow && grid ? grid->glow.arcs[b] : nullptr;
          const SegDist seg = dist_polyline_sphere(
              local_u, line, h_over_edge, metrics ? &hit : nullptr,
              &weave.bends[b], first, end, arcs);
          first = end;
          if (cell_glow && seg.dist < min_strand_dist)
            min_strand_dist = seg.dist;
          if (seg.dist >= shadow_limit)
            continue;
          const NearStrand leg{seg.dist,
                               seg.t,
                               weave.sample_z(b, seg.t),
                               static_cast<int8_t>(s * bands + b),
                               static_cast<uint8_t>(s),
                               static_cast<uint8_t>(b),
                               true};
          if (separate || previous < 0) {
            previous = push_near(near, near_count, leg);
            if (previous < 0)
              continue;
          } else if (!merge_leg(near[previous], leg, shadow_limit)) {
            continue;
          }
          if (metrics)
            attributes[previous] =
                metrics->ribbon(prepared, face_idx, s, b, hit);
        }
      }
    }
  }

  /** @brief Projects a ray into a neighboring face.
   * @param dir Unit sampling direction.
   * @param table Solid geometry.
   * @param twin Neighboring half-edge.
   * @param k Polygon geometry index.
   * @param unit Face-local unit ray on success.
   * @param check_sector Reject distant Catalan sectors during corner search.
   * @return Whether the ray was retained. */
  HS_HOT_INLINE static bool neighbor_unit(const math::Vector &dir,
                                          const PolygonSolidTable &table,
                                          PolygonEdgeTwin twin, int k,
                                          math::Vector &unit,
                                          bool check_sector) {
    using namespace knotwork_detail;
    if (table.catalan()) {
      FacePoint2D point{};
      const FaceSector sector(table, twin.face, twin.edge);
      const float weight = sector.project(dir, point);
      if (check_sector && weight <= -1.0f)
        return false;
      unit = math::gnomonic_lift(point.x, point.y, table.side_h_over_edge[k]);
    } else {
      const auto &face = table.faces[twin.face];
      const float edge = table.side_edge_len[k];
      unit = {math::dot(dir, face.ex) * edge, math::dot(dir, face.ey) * edge,
              math::dot(dir, face.selector) * table.side_height[k]};
    }
    return true;
  }

  /** @brief Finds closer strands across the faces incident to a corner.
   * @param dir Unit sampling direction.
   * @param prepared Resolved knotwork.
   * @param face Containing face.
   * @param corner Vertex index within the face.
   * @param best Current minimum sine distance.
   * @param stop Face already visited from the other end of the edge.
   * @return Minimum sine distance across the corner fan. */
  HS_SIZE_FLASH_MEMBER static float
  corner_glow_distance(const math::Vector &dir, const Prepared &prepared,
                       uint8_t face, int corner, float best, int stop = -1) {
    using namespace knotwork_detail;
    const auto &table = *prepared.table;
    auto next = table.twins[table.face_he_offset[face] + corner];
    while (next.face != face && next.face != stop) {
      const auto twin = next;
      const auto &neighbor = table.faces[twin.face];
      next = table.twins[table.face_he_offset[twin.face] +
                         (twin.edge + 1) % neighbor.sides];
      const int k = neighbor.sides - MIN_POLYGON_SIDES;
      const auto &polygon = (*table.polygons)[k];
      const auto &weave = *prepared.weaves[prepared.face_weave[twin.face]];
      const float depth = table.side_h_over_edge[k];
      const float edge = table.side_edge_len[k];
      math::Vector unit;
      if (!neighbor_unit(dir, table, twin, k, unit, true))
        continue;
      const float z = unit.z;
      const float pad = weave.bend_margin() + 1e-5f;
      for (int s = 0; s < neighbor.sides; ++s) {
        const auto u = unrotate_edge(unit, polygon.rotations[s]);
        for (int b = 0; b < weave.shape.bands; ++b) {
          const auto &line = weave.canonical[b];
          // Project the bounding box planes, each scaled by at most unit length.
          const float reach = (best + pad) / edge;
          if (line.points[line.min_x].x * z - depth * u.x > reach ||
              depth * u.x - line.points[line.max_x].x * z > reach ||
              line.points[line.min_y].y * z - depth * u.y > reach ||
              depth * u.y - line.points[line.max_y].y * z > reach)
            continue;
          const auto *grid = prepared.grids[prepared.face_weave[twin.face]];
          const auto hit =
              dist_polyline_sphere(u, line, depth, nullptr, &weave.bends[b], 0,
                                   0, grid ? grid->glow.arcs[b] : nullptr);
          best = fminf(best, hit.dist);
        }
      }
    }
    return best;
  }

  /** @brief Projects onto the reachable spans of a same-edge return.
   * @param prepared Prepared ribbon controls.
   * @param other Neighboring weave.
   * @param b Neighboring band.
   * @param range Packed interior span interval.
   * @param shaded Whether folds separate material coordinates.
   * @param q Neighbor-local unit direction.
   * @param segment Port span on entry, closest span on return.
   * @param arc Frame of the selected span.
   * @return Squared distance, capped at the shadow limit for rejected hits. */
  HS_SIZE_FLASH_MEMBER static float
  project_return(const Prepared &prepared,
                 const knotwork_detail::FaceWeave &other, int b, unsigned range,
                 bool shaded, const math::Vector &q, int &segment,
                 math::SphericalArc &arc) {
    using namespace knotwork_detail;
    const bool start = segment != 0;
    const auto &line = other.canonical[b];
    const auto &bends = other.bends[b];
    unsigned spans = (1u << ((range & 15u) + 1u)) - (1u << (range >> 4));
    const unsigned folds = shaded ? other.folds(b) : 0u;
    if (folds) {
      const unsigned after = start ? std::bit_floor(folds) : folds & -folds;
      spans &= start ? ~(after - 1u) : after - 1u;
    } else {
      spans |= 1u << (start ? 0 : line.segments - 1);
    }
    float closest_t;
    float best = bends.project(q, arc, segment, closest_t);
    if (folds && !prepared.table->misaligned_mixed_edges &&
        closest_t == (start ? 1.0f : 0.0f))
      best = prepared.shadow_limit_sq;
    while (spans) {
      const int i = std::countr_zero(spans);
      spans &= spans - 1;
      const auto candidate = join_arc(line, i, other.shape.depth);
      float t;
      const float d2 = bends.project(q, candidate, i, t);
      if (d2 < best || (!folds && d2 == best && i < segment)) {
        best = d2;
        segment = i;
        closest_t = t;
        arc = candidate;
      }
    }
    // An unfolded same-edge return contributes through its closest port half.
    if (!folds && (segment + closest_t >= line.segments * 0.5f) != start)
      return prepared.shadow_limit_sq;
    return best;
  }

  /** @brief Evaluates adjoining ribbon spans across a shared polygon edge.
   * @param dir Admitted unit sphere direction.
   * @param face_idx Index of the containing solid face.
   * @param sector Containing C_K sector index.
   * @param weave Prepared face weave for the current face.
   * @param prepared Immutable knotwork controls.
   * @param near Fixed-capacity closest-strand buffer.
   * @param near_count Active strand count in @p near.
   * @param min_strand_dist Running minimum spherical sine distance across strands.
   * @param attributes Resolved attributes indexed by the candidate slot.
   * @param metrics Bound strand metrics when shading a fragment. */
  HS_HOT_FLASH_MEMBER static void
  sample_cross_edge_join(const math::Vector &dir, uint8_t face_idx, int sector,
                         const knotwork_detail::FaceWeave &weave,
                         const Prepared &prepared, NearStrand *near,
                         int &near_count, float &min_strand_dist,
                         Strand *attributes, const Metrics *metrics) {
    using namespace knotwork_detail;
    const auto &table = *prepared.table;
    const auto twin = table.twins[table.face_he_offset[face_idx] + sector];
    const auto other_idx = prepared.face_weave[twin.face];
    const auto &other = *prepared.weaves[other_idx];
    const auto *grid = prepared.grids[other_idx];
    const int sides = weave.shape.sides;
    const int bands = weave.shape.bands;
    const int n_sides = other.shape.sides;
    const uint8_t n_side_k = static_cast<uint8_t>(n_sides - MIN_POLYGON_SIDES);
    const auto &neighbor = (*table.polygons)[n_side_k];
    const float n_h = table.side_h_over_edge[n_side_k];
    math::Vector nu;
    neighbor_unit(dir, table, twin, n_side_k, nu, false);
    const float shadow_limit_sq = prepared.shadow_limit_sq;
    const auto *fine = grid && grid->side == PrecomputedGrid::Fine::SIDE
                           ? &grid->fine
                           : nullptr;
    const bool mixed = n_sides != sides;
    const bool keep_cap = mixed && table.misaligned_mixed_edges;
    const auto *ranges =
        &other != &weave ? prepared.join_span_ranges[other_idx] : nullptr;
    const auto join = [&](int band, int adjacent_band,
                          bool start) HS_SIZE_FLASH_MEMBER {
      const auto &line = other.canonical[adjacent_band];
      int segment = start ? line.segments - 1 : 0;
      int s_n = twin.edge;
      if (start) {
        s_n -= fine ? fine->skip[adjacent_band]
                    : other.shape.skip_for(adjacent_band);
        if (s_n < 0)
          s_n += n_sides;
      }
      const auto local_nu = unrotate_edge(nu, neighbor.rotations[s_n]);
      auto arc = fine ? fine->joins[adjacent_band][start]
                      : join_arc(line, segment, n_h);
      float d2;
      if (__builtin_expect(ranges && ranges[adjacent_band], 0)) {
        d2 = project_return(prepared, other, adjacent_band,
                            ranges[adjacent_band], metrics != nullptr, local_nu,
                            segment, arc);
      } else {
        const float ta = math::dot(local_nu, arc.caps.start);
        const float tb = math::dot(local_nu, arc.caps.end);
        float t;
        d2 = other.bends[adjacent_band].distance_sq(
            segment, math::dot(local_nu, arc.normal), ta, tb, t);
        if (!keep_cap && t == (start ? 1.0f : 0.0f))
          return;
      }
      if (d2 >= shadow_limit_sq)
        return;
      const int side =
          start ? sector
                : (sector + sides - weave.shape.skip_for(band)) % sides;
      const float dist = sqrtf(d2);
      min_strand_dist = fminf(min_strand_dist, dist);
      const int8_t strand = static_cast<int8_t>(side * bands + band);
      const float u = start ? 0.0f : 1.0f;
      NearStrand candidate{dist,
                           u,
                           weave.sample_z(band, u),
                           strand,
                           static_cast<uint8_t>(side),
                           static_cast<uint8_t>(band),
                           true};
      // Both pieces belong to the same ribbon. Avoid a false crossing.
      int slot = -1;
      for (int i = 0; i < near_count; ++i) {
        if (near[i].strand != strand)
          continue;
        if (const unsigned folds = metrics ? weave.folds(band) : 0u) {
          const float vertex = near[i].t * weave.canonical[band].segments;
          if (start ? vertex > std::countr_zero(folds) + 1.0e-5f
                    : vertex < std::bit_width(folds) - 1 - 1.0e-5f)
            continue;
        }
        if (dist >= near[i].dist)
          return;
        near[i] = candidate;
        slot = i;
        break;
      }
      if (slot < 0)
        slot = push_near(near, near_count, candidate);
      if (metrics && slot >= 0) {
        attributes[slot] =
            metrics->ribbon(prepared, twin.face, s_n, adjacent_band,
                            ArcHit::project(segment, local_nu, arc));
      }
    };
    for (int b = 0; b < bands; ++b) {
      join(b, other.shape.is_twisted() ? bands - 1 - b : b, true);
      const int exit_band = weave.shape.is_twisted() ? bands - 1 - b : b;
      join(exit_band, b, false);
    }
  }

  /** @brief Samples braided strands and alpha coverage on the sphere.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable knotwork controls.
   * @return Field value and alpha coverage, each in [0, 1]. */
  static Sample sample(const Coordinate &coordinate, const Prepared &prepared) {
    return sample_impl(coordinate, prepared, nullptr, nullptr);
  }

  /** @brief Samples the original field when the material has no active binding.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable knotwork controls.
   * @param metrics Prepared distances, or null to bypass the transfer.
   * @param material Per-hit transfer.
   * @param visible Optional visibility test for overflowing ribbon layers.
   * @return Layered material value and coverage. */
  template <typename Material, typename Visible = std::nullptr_t>
  static Sample sample(const Coordinate &coordinate, const Prepared &prepared,
                       const Metrics *metrics, const Material &material,
                       const Visible &visible = nullptr) {
    if constexpr (std::is_same_v<Material, std::nullptr_t>)
      return sample(coordinate, prepared);
    else
      return sample_impl(coordinate, prepared, metrics, material, visible);
  }

  /** @brief Shades each hit before compositing.
   * @tparam Material Read-only field transfer.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable knotwork controls.
   * @param metrics Prepared distances.
   * @param material Callable accepting the original field and curve or region
   *        registers.
   * @return Layered material value and coverage. */
  template <typename Material>
  static Sample sample(const Coordinate &coordinate, const Prepared &prepared,
                       const Metrics &metrics, const Material &material) {
    return sample(coordinate, prepared, &metrics, material);
  }

private:
  /** @brief Resolves a vertex crossing on either side of a ribbon join.
   * @param prepared Resolved knotwork.
   * @param face Containing face.
   * @param ribbon Global crossing ribbon.
   * @param near Nearby face strands.
   * @return Local strand index or -1 when no continuation is in range. */
  HS_SIZE_FLASH_MEMBER static int
  local_crossing(const Prepared &prepared, uint8_t face, int ribbon,
                 std::span<const NearStrand> near) {
    using namespace knotwork_detail;
    if (ribbon < 0)
      return -1;
    const auto &table = *prepared.table;
    const auto &shape = prepared.weaves[prepared.face_weave[face]]->shape;
    const int base = table.face_he_offset[face];
    const int local = ribbon - base * shape.bands;
    if (local >= 0 && local < shape.sides * shape.bands)
      return local;
    for (const auto &hit : near) {
      if (ribbon_successor(table, face, shape, hit.side, hit.band) == ribbon)
        return hit.strand;
      const auto twin = table.twins[base + hit.side];
      const auto &other =
          prepared.weaves[prepared.face_weave[twin.face]]->shape;
      const int band =
          other.is_twisted() ? other.bands - 1 - hit.band : hit.band;
      const int side =
          (twin.edge + other.sides - other.skip_for(band)) % other.sides;
      if ((table.face_he_offset[twin.face] + side) * other.bands + band ==
          ribbon)
        return hit.strand;
    }
    return -1;
  }

  template <typename Material, typename Visible = std::nullptr_t>
  HS_HOT_FLASH_MEMBER static Sample
  sample_impl(const Coordinate &coordinate, const Prepared &prepared,
              const Metrics *fragments, const Material &material,
              const Visible &visible = nullptr) {
    using namespace knotwork_detail;
    constexpr bool SHADE = !std::is_same_v<Material, std::nullptr_t>;
    const PolygonSolidTable &table = *prepared.table;
    const math::Vector &dir = coordinate.value();

    auto [face_idx, nearest] = table.select_face(dir);
    FacePoint2D q;
    math::Vector unit;
    if (table.catalan()) {
      q = project_catalan(table, dir, face_idx);
      unit = math::gnomonic_lift(
          q.x, q.y,
          table.side_h_over_edge[table.max_sides - MIN_POLYGON_SIDES]);
    } else {
      const auto &face = table.faces[face_idx];
      const int k = face.sides - MIN_POLYGON_SIDES;
      const float dx_dot = math::dot(dir, face.ex);
      const float dy_dot = math::dot(dir, face.ey);
      const float inv_dot = 1.0f / fmaxf(1.0e-5f, nearest);
      q = {dx_dot * inv_dot, dy_dot * inv_dot};
      unit = {dx_dot * table.side_edge_len[k], dy_dot * table.side_edge_len[k],
              nearest * table.side_height[k]};
    }

    const uint8_t weave_idx = prepared.face_weave[face_idx];
    const FaceWeave &weave = *prepared.weaves[weave_idx];
    const RibbonShape &shape = weave.shape;
    const int sides = shape.sides;
    const uint8_t side_k = static_cast<uint8_t>(sides - MIN_POLYGON_SIDES);
    const PolygonGeometry &polygon = (*table.polygons)[side_k];
    const float h_over_edge = table.side_h_over_edge[side_k];
    const float u_x = unit.x, u_y = unit.y, u_z = unit.z;

    const float inner = prepared.inner;
    const float outer = prepared.outer;
    const float inv_span = prepared.inv_span;
    const bool cell_glow = prepared.output == KnotworkOutput::CELL_GLOW;
    const Metrics *const metrics = cell_glow ? nullptr : fragments;

    int vertex_ribbon = -1;
    NearStrand near[MAX_NEAR];
    Strand attributes[SHADE ? MAX_NEAR : 1];
    int near_count = 0;
    float min_strand_dist = 1.0e9f;

    const int sector = math::angular_sector(q.x, q.y, sides);
    const auto &edge_normal = polygon.normals[sector];
    const float edge_sin = (u_x * edge_normal.x + u_y * edge_normal.y) *
                               table.side_cos_inradius[side_k] +
                           u_z * table.side_sin_inradius[side_k];
    const bool ornaments =
        prepared.vertex_weave || shape.ornament() != KnotworkCenter::NONE;
    const bool check_neighbor = edge_sin < prepared.join_limit;
    math::Vector u_eval{};
    const PrecomputedGrid *grid = prepared.grids[weave_idx];
    if (__builtin_expect(!cell_glow && grid != nullptr && grid->grid_valid,
                         1)) {
      const auto rot_m = polygon.rotations[sector];
      const auto q_eval = unrotate_edge(q, rot_m);
      u_eval = unrotate_edge(unit, rot_m);
      const int cx = hs::clamp(
          static_cast<int>((q_eval.x - grid->grid_min_x) * grid->grid_inv_dx),
          0, grid->side - 1);
      const int cy = hs::clamp(
          static_cast<int>((q_eval.y - grid->grid_min_y) * grid->grid_inv_dy),
          0, grid->side - 1);
      const int cell = cy * grid->side + cx;
      const bool fine = grid->side == PrecomputedGrid::Fine::SIDE;
      const bool need_height = check_neighbor || ornaments;
      near_count = fine ? sample_grid(*grid, cell, u_eval, weave, sector, near,
                                      prepared.shadow_limit, metrics != nullptr,
                                      need_height)
                        : sample_coarse_grid(*grid, cell, u_eval, weave, sector,
                                             near, prepared.shadow_limit,
                                             metrics != nullptr, need_height);
    } else {
      sample_full_scan(q, u_x, u_y, u_z, h_over_edge, polygon, weave, prepared,
                       cell_glow, near, near_count, min_strand_dist, face_idx,
                       SHADE ? attributes : nullptr, metrics);
    }

    if (check_neighbor)
      sample_cross_edge_join(dir, face_idx, sector, weave, prepared, near,
                             near_count, min_strand_dist,
                             SHADE ? attributes : nullptr, metrics);

    const auto nearest_corner = [&]() {
      const auto a = polygon.vertices[sector], b = polygon.vertices[sector + 1];
      return q.x * (a.x - b.x) + q.y * (a.y - b.y) >= 0 ? sector
                                                        : (sector + 1) % sides;
    };
    if (cell_glow && prepared.corner_glow_search &&
        edge_sin < min_strand_dist) {
      const int corner = table.catalan() ? sector : nearest_corner();
      min_strand_dist = corner_glow_distance(dir, prepared, face_idx, corner,
                                             min_strand_dist);
      if (table.catalan()) {
        const auto twin = table.twins[table.face_he_offset[face_idx] + sector];
        min_strand_dist =
            corner_glow_distance(dir, prepared, face_idx, (sector + 1) % sides,
                                 min_strand_dist, twin.face);
      }
    }

    if (__builtin_expect(ornaments, 0)) {
      const auto visit_ornaments = [&]() HS_SIZE_FLASH_MEMBER {
        const float shadow_limit = prepared.shadow_limit;
        if (prepared.vertex_weave) {
          const int corner = nearest_corner();
          const auto u =
              math::gnomonic_lift(polygon.vertices[corner].x,
                                  polygon.vertices[corner].y, h_over_edge);
          if (table.catalan() || cell_glow ||
              u.x * u_x + u.y * u_y + u.z * u_z > prepared.vertex_cull_cos) {
            const auto v =
                table.corner[table.face_he_offset[face_idx] + corner];
            const VertexFrame basis(table, v);
            const auto local = basis.project(dir);
            for (int c = 0; c < prepared.vertex_count(); ++c) {
              const auto &curve = prepared.vertex_weave->curves[c];
              const auto result = curve.nearest(
                  local, metrics ? &metrics->vertex_arc : nullptr);
              min_strand_dist = fminf(min_strand_dist, result.dist);
              if (result.inside && c == 0) {
                for (int i = 0; i < near_count; ++i)
                  near[i].z = -near[i].z;
              }
              if (result.dist >= shadow_limit)
                continue;
              float z = 0;
              if (c == 0) {
                const auto &crossings = prepared.vertex_weave->crossings[v];
                z = crossings.sample(result.t, vertex_ribbon);
                vertex_ribbon =
                    local_crossing(prepared, face_idx, vertex_ribbon,
                                   {near, static_cast<size_t>(near_count)});
                float room = shadow_limit;
                int partner = -1;
                for (int i = 0; i < near_count; ++i) {
                  if (near[i].strand == vertex_ribbon)
                    partner = i;
                  else
                    room = fminf(room, near[i].dist);
                }
                if (partner >= 0) {
                  const float blend =
                      1.0f -
                      math::smooth_ramp(0.0f, fmaxf(room, 1e-6f), result.dist);
                  auto &elevation = near[partner].z;
                  elevation += (-z - elevation) * blend;
                }
              }
              NearStrand entry{result.dist,
                               result.t,
                               z,
                               VERTEX_STRAND,
                               static_cast<uint8_t>(c),
                               0,
                               true};
              const int slot = push_near(near, near_count, entry);
              if (metrics && slot >= 0)
                attributes[slot] = metrics->closed(
                    metrics->vertices + v * prepared.vertex_count() + c,
                    metrics->vertex_lengths[c], result.arc);
            }
          }
        }

        for (int c = 0; c < weave.center_count(); ++c) {
          const auto curve = weave.center_curve(c);
          const auto hit = curve.nearest(
              q, metrics ? &metrics->center_arcs[weave_idx] : nullptr);
          min_strand_dist = fminf(min_strand_dist, hit.dist);
          if (hit.dist >= shadow_limit || (q.x * q.x + q.y * q.y) < 1e-10f)
            continue;
          NearStrand entry{hit.dist,
                           hit.t,
                           weave.sample_ring_z(q, sides, c),
                           RING_STRAND,
                           static_cast<uint8_t>(c),
                           0,
                           true};
          const int slot = push_near(near, near_count, entry);
          if (metrics && slot >= 0)
            attributes[slot] =
                metrics->closed(metrics->centers[face_idx] + c,
                                metrics->center_lengths[weave_idx][c], hit.arc);
        }
      };
      visit_ornaments();
    }

    const auto glow = [&](float coverage) HS_SIZE_FLASH_MEMBER -> Sample {
      float cell = hs::clamp((min_strand_dist - outer) / prepared.cell_denom,
                             0.0f, 1.0f);
      if constexpr (SHADE)
        if (fragments) {
          const float span =
              asinf(fminf(outer + prepared.cell_denom, 1.0f)) - asinf(outer);
          const float face = static_cast<float>(face_idx);
          const float last = static_cast<float>(
              table.face_count > 1 ? table.face_count - 1 : 1);
          cell = material(cell, cell, cell * span, face, face / last);
        }
      return {cell, coverage};
    };

    if (near_count == 0)
      return cell_glow ? glow(1.0f) : Sample{0.0f, 0.0f};

    using ribbon::StrandProfile;
    const auto ornamental_or_variable_profile =
        [&](int i) HS_SIZE_FLASH_MEMBER -> StrandProfile {
      if (near[i].strand == VERTEX_STRAND)
        return {fminf(0.72f, prepared.vertex_max_outer * prepared.inv_outer),
                0.0f};
      if (near[i].strand == RING_STRAND &&
          shape.ornament() != KnotworkCenter::RING)
        return {fminf(0.8f, 0.14f * table.side_sin_inradius[side_k] *
                                prepared.inv_outer),
                0.0f};
      return ribbon::profile(prepared.profile, near[i].t);
    };

    const auto strand_profile = [&](int i) HS_HOT_INLINE -> StrandProfile {
      if (near[i].strand >= 0 && prepared.profile == KnotworkProfile::SOLID)
        return {1.0f, 0.0f};
      return ornamental_or_variable_profile(i);
    };
    const auto strand_value =
        [&](int i, StrandProfile profile, float *alpha = nullptr)
            HS_HOT_FLASH_MEMBER -> float {
      float hole = 1.0f;
      if (alpha) {
        *alpha = ribbon::coverage(prepared.profile, inner * profile.scale,
                                  outer * profile.scale, near[i].dist, hole);
        if (metrics && i > 0 && near[i].strand >= 0 &&
            near[i].strand == near[i - 1].strand) {
          // Both legs share a cap. Fade in the second over a quarter segment.
          const float span =
              fabsf(near[i].t - near[i - 1].t) * MAX_STRAND_SEGMENTS;
          *alpha *= math::cubic_kernel(4.0f * span);
        }
        if (*alpha <= 0.0f)
          return 0.0f;
      }
      // A fragment transfer can replace the field without reading its shading.
      const auto field = [&]() HS_HOT_INLINE {
        const float scale_i = profile.scale;
        const float outer_i = outer * scale_i;
        float out_val = 0.0f;
        if (prepared.output == KnotworkOutput::RIBBONS) {
          const float inv_outer_i =
              scale_i == 1.0f ? prepared.inv_outer
                              : (outer_i > 1.0e-4f ? 1.0f / outer_i : 0.0f);
          const float norm_d =
              hs::clamp(near[i].dist * inv_outer_i, 0.0f, 1.0f);
          out_val = ribbon::value(prepared.profile, profile, norm_d, hole);
        }
        if (prepared.border > 0.0f)
          out_val = ribbon::border_value(
              out_val, prepared.border,
              hs::clamp(near[i].dist / outer_i, 0.0f, 1.0f));
        return out_val;
      };
      if constexpr (SHADE) {
        if (!metrics)
          return field();
        const auto &candidate = near[i];
        Strand hit;
        if (candidate.resolved) {
          hit = attributes[i];
        } else {
          const int band = candidate.band;
          const auto &lengths = metrics->segments[weave_idx][band];
          hit = metrics->ribbon(
              prepared, face_idx, candidate.side, band,
              lengths.at(candidate.t, weave.canonical[band].segments));
        }
        return material(field(), hit.progress, hit.distance, hit.piece,
                        hit.identity);
      }
      return field();
    };
    const auto strand_alpha_val =
        [&](int i, StrandProfile profile, float &out_a, float &out_val)
            HS_HOT_INLINE -> bool {
      out_val = strand_value(i, profile, &out_a);
      return out_a > 0.0f;
    };

    // A single nearby strand has no crossings.
    if (near_count == 1) {
      float a0 = 0.0f;
      float v0 = 0.0f;
      const bool lit = strand_alpha_val(0, strand_profile(0), a0, v0);
      if (cell_glow)
        return glow(1.0f - (lit ? a0 : 0.0f));
      return lit ? Sample{v0, a0} : Sample{0.0f, 0.0f};
    }

    const auto pairs_cross = [&](int i, int j) HS_HOT_INLINE -> bool {
      if (near[i].strand == VERTEX_STRAND || near[j].strand == VERTEX_STRAND) {
        const auto &loop = near[near[i].strand == VERTEX_STRAND ? i : j];
        const auto &ribbon = near[near[i].strand == VERTEX_STRAND ? j : i];
        return loop.side == 0 && ribbon.strand >= 0 &&
               ribbon.strand == vertex_ribbon;
      }
      const bool i_ring = near[i].strand == RING_STRAND;
      const bool j_ring = near[j].strand == RING_STRAND;
      if (i_ring || j_ring) {
        const auto &ribbon = near[i_ring ? j : i];
        const auto &center = near[i_ring ? i : j];
        return ribbon.strand >= 0 &&
               (weave.crosses[ribbon.band] &
                (uint32_t{1} << (RING_OTHER + center.side))) != 0u;
      }
      const bool i_first = near[i].strand < near[j].strand;
      const auto &a = near[i_first ? i : j];
      const auto &b = near[i_first ? j : i];
      const int relative = b.strand - a.strand + a.band;
      return (weave.crosses[a.band] & (uint32_t{1} << relative)) != 0u;
    };

    // Fast path: two nearby strands ordered by 3D rope elevation z.
    if (near_count == 2 && !cell_glow) {
      float a0 = 0.0f, v0 = 0.0f;
      float a1 = 0.0f, v1 = 0.0f;
      const auto profile0 = strand_profile(0);
      const auto profile1 = strand_profile(1);
      const bool lit0 = strand_alpha_val(0, profile0, a0, v0);
      const bool lit1 = strand_alpha_val(1, profile1, a1, v1);
      if (!lit0 && !lit1)
        return {0.0f, 0.0f};
      const float dz = near[0].z - near[1].z;
      const bool first_top =
          fabsf(dz) > 1.0e-4f ? (dz > 0.0f) : (near[0].dist < near[1].dist);
      const int top_i = first_top ? 0 : 1;
      const float top_a = first_top ? a0 : a1;
      float top_val = first_top ? v0 : v1;
      const float bot_a = first_top ? a1 : a0;
      const float bot_val = first_top ? v1 : v0;
      if (bot_a <= 0.0f)
        return {top_val, top_a};
      float trans = 1.0f;
      if (pairs_cross(0, 1)) {
        const int bot_i = 1 - top_i;
        const float scale_top = first_top ? profile0.scale : profile1.scale;
        trans = ribbon::transmission(near[top_i].z - near[bot_i].z,
                                     near[top_i].dist, inner * scale_top,
                                     outer * scale_top, inv_span);
        if (top_a <= 0.0f && trans < 1.0f)
          top_val = strand_value(top_i, first_top ? profile0 : profile1);
      }
      return ribbon::compose(top_val, top_a, bot_val, bot_a, dz, trans);
    }

    // Keep the short layer-count dispatch in the instruction stream on Phantasm.
    const auto layered = [&]() HS_SIZE_FLASH_MEMBER
#if defined(ARDUINO) && defined(__GNUC__) && !defined(__clang__) &&            \
    defined(__OPTIMIZE_SIZE__)
        __attribute__((optimize("no-jump-tables")))
#endif
    -> Sample {
      StrandProfile profiles[MAX_NEAR];
      float raw_alpha[MAX_NEAR];
      float raw_val[MAX_NEAR];
      int order_idx[MAX_NEAR];
      uint16_t lit_mask = 0u;
      int order_len = 0;
      for (int i = 0; i < near_count; ++i) {
        profiles[i] = strand_profile(i);
        float a_i = 0.0f;
        float val_i = 0.0f;
        if (!strand_alpha_val(i, profiles[i], a_i, val_i)) {
          raw_alpha[i] = 0.0f;
          raw_val[i] = 0.0f;
        } else {
          raw_alpha[i] = a_i;
          raw_val[i] = val_i;
          lit_mask = static_cast<uint16_t>(lit_mask | (1u << i));
          order_idx[order_len++] = i;
        }
      }

      // Sort by descending elevation, closer strand first for near-ties.
      for (int pos = 1; pos < order_len; ++pos) {
        const int key = order_idx[pos];
        const float kz = near[key].z;
        const float kd = near[key].dist;
        int p = pos;
        while (p > 0) {
          const int prev = order_idx[p - 1];
          if (kz > near[prev].z + 1.0e-4f ||
              (fabsf(kz - near[prev].z) <= 1.0e-4f && kd < near[prev].dist)) {
            order_idx[p] = prev;
            --p;
          } else {
            break;
          }
        }
        order_idx[p] = key;
      }

      const auto pair_transmission = [&](int i, int j)
                                         HS_HOT_FLASH_MEMBER -> float {
        if (!pairs_cross(i, j))
          return 1.0f;
        const float strength =
            ribbon::transmission_strength(near[j].z - near[i].z);
        if (strength <= 0.0f)
          return 1.0f;
        const float outer_j = outer * profiles[j].scale;
        const float inner_j = inner * profiles[j].scale;
        return ribbon::transmission_at_strength(strength, near[j].dist, inner_j,
                                                outer_j, inv_span);
      };

      if (!cell_glow) {
        if (order_len == 0)
          return {0.0f, 0.0f};

        if (order_len == 1) {
          const int i = order_idx[0];
          int c0 = -1, c1 = -1;
          float t0 = 1.0f, t1 = 1.0f;
          for (int j = 0; j < near_count; ++j) {
            if (j == i || near[j].z <= near[i].z)
              continue;
            const float t = pair_transmission(i, j);
            if (t >= 1.0f)
              continue;
            if (t < t0) {
              if (c0 >= 0) {
                t1 *= t0;
                if (c1 < 0)
                  c1 = c0;
              }
              c0 = j;
              t0 = t;
            } else {
              t1 *= t;
              if (c1 < 0)
                c1 = j;
            }
          }
          if (c0 < 0)
            return {raw_val[i], raw_alpha[i]};
          const float v0 = strand_value(c0, profiles[c0]);
          if (c1 < 0)
            return {v0, 0.0f, raw_val[i], raw_alpha[i], t0};
          const float v1 = strand_value(c1, profiles[c1]);
          return {v0, 0.0f, v1, 0.0f, 1.0f, raw_val[i], raw_alpha[i], t0, t1};
        }

        if (order_len == 2) {
          const int top_i = order_idx[0];
          const int bot_i = order_idx[1];
          const float dz = near[top_i].z - near[bot_i].z;
          const float t_tb = pair_transmission(bot_i, top_i);
          int caster = -1;
          float best_prod = 1.0f;
          float caster_t_top = 1.0f;
          float caster_t_bot = 1.0f;
          for (int j = 0; j < near_count; ++j) {
            if ((lit_mask & (1u << j)) != 0u)
              continue;
            const float tt =
                near[j].z > near[top_i].z ? pair_transmission(top_i, j) : 1.0f;
            const float tb =
                near[j].z > near[bot_i].z ? pair_transmission(bot_i, j) : 1.0f;
            const float prod = tt * tb;
            if (prod < best_prod) {
              best_prod = prod;
              caster = j;
              caster_t_top = tt;
              caster_t_bot = tb;
            }
          }
          if (caster < 0)
            return ribbon::compose(raw_val[top_i], raw_alpha[top_i],
                                   raw_val[bot_i], raw_alpha[bot_i], dz, t_tb);
          const float caster_val = strand_value(caster, profiles[caster]);
          const float z_blend = math::smooth_ramp(0.0f, 0.25f, fabsf(dz));
          return {caster_val,       0.0f,         raw_val[top_i],
                  raw_alpha[top_i], caster_t_top, raw_val[bot_i],
                  raw_alpha[bot_i], caster_t_bot, t_tb,
                  z_blend};
        }

        // Three or more overlapping lit strands: pack the 3 most visible
        // distinct layers front-to-back with deferred pairwise crossing
        // transmission.
        if constexpr (!std::is_same_v<Visible, std::nullptr_t>) {
          if (order_len > 3) {
            int count = 0;
            for (int pos = 0; pos < order_len; ++pos) {
              const int i = order_idx[pos];
              if (visible(raw_val[i]))
                order_idx[count++] = i;
            }
            if (count == 0)
              return {0.0f, 0.0f};
            order_len = count;
          }
        }
        const auto layer_trans = [&](int ti, uint16_t m) HS_HOT_INLINE {
          float t = 1.0f;
          while (m != 0u) {
            const int ci = __builtin_ctz(m);
            m = static_cast<uint16_t>(m & (m - 1u));
            if (near[ci].z > near[ti].z)
              t *= pair_transmission(ti, ci);
          }
          return t;
        };
        // Strands without coverage here still shade the strands below them.
        uint16_t casters = 0u;
        for (int j = 0; j < near_count; ++j) {
          if ((lit_mask & (1u << j)) != 0u)
            continue;
          if constexpr (!std::is_same_v<Visible, std::nullptr_t>) {
            if (!visible(strand_value(j, profiles[j])))
              continue;
          }
          casters = static_cast<uint16_t>(casters | (1u << j));
        }
        if (casters != 0u)
          for (int pos = 0; pos < order_len; ++pos)
            raw_alpha[order_idx[pos]] *= layer_trans(order_idx[pos], casters);
        int rep[3]{};
        float val[3]{};
        float cov[3]{};
        uint16_t mask[3]{};
        // Transmission of slot 0 over 1, 0 over 2 and 1 over 2.
        float t01 = 1.0f, t02 = 1.0f, t12 = 1.0f;
        float weight[3]; // Visible opacity of each slot.
        float through = 1.0f;
        uint16_t dropped = 0u;
        bool ranked = false;
        int n = 0;
        for (int pos = 0; pos < order_len; ++pos) {
          const int i = order_idx[pos];
          const float a = raw_alpha[i];
          const float v = raw_val[i];
          int match = -1;
          for (int k = 0; k < n; ++k) {
            if (fabsf(v - val[k]) <= 1.0e-4f) {
              match = k;
              break;
            }
          }
          if (match >= 0) {
            // Layers packed between the equal values shade this strand too.
            const float transmitted =
                a * layer_trans(i, static_cast<uint16_t>(mask[0] | mask[1] |
                                                         mask[2] | dropped));
            cov[match] += transmitted * (1.0f - cov[match]);
            mask[match] = static_cast<uint16_t>(mask[match] | (1u << i));
            if (ranked) {
              weight[match] += transmitted * through;
              through *= 1.0f - transmitted;
            }
            continue;
          }
          if (n < 3) {
            rep[n] = i;
            val[n] = v;
            cov[n] = a;
            mask[n] = static_cast<uint16_t>(1u << i);
            ++n;
            continue;
          }
          // The faintest layer gives way when a fourth one arrives.
          if (!ranked) {
            ranked = true;
            t01 = layer_trans(rep[1], mask[0]);
            t02 = layer_trans(rep[2], mask[0]);
            t12 = layer_trans(rep[2], mask[1]);
            weight[0] = cov[0];
            through = 1.0f - cov[0];
            const float a1 = cov[1] * t01, a2 = cov[2] * t02 * t12;
            weight[1] = a1 * through;
            through *= 1.0f - a1;
            weight[2] = a2 * through;
            through *= 1.0f - a2;
          }
          int faint = weight[1] < weight[0] ? 1 : 0;
          if (weight[2] < weight[faint])
            faint = 2;
          const float least = weight[faint];
          float shaded = a;
          float above[3];
          bool hidden = shaded * through <= least;
          for (int k = 0; k < 3 && !hidden; ++k) {
            above[k] = layer_trans(i, mask[k]);
            shaded *= above[k];
            hidden = shaded * through <= least;
          }
          if (!hidden && dropped != 0u) {
            const float t = layer_trans(i, dropped);
            shaded *= t;
            hidden = shaded * through <= least;
            above[faint] *= t;
          }
          if (hidden) {
            dropped = static_cast<uint16_t>(dropped | (1u << i));
            continue;
          }
          // A dropped layer still shades the ones below it.
          dropped = static_cast<uint16_t>(dropped | mask[faint]);
          if (faint == 0) {
            cov[1] *= t01;
            cov[2] *= t02;
            t01 = t12;
          } else if (faint == 1) {
            cov[2] *= t12;
            t01 = t02;
          }
          const float hidden_by = above[faint];
          for (int k = faint; k < 2; ++k) {
            rep[k] = rep[k + 1];
            val[k] = val[k + 1];
            cov[k] = cov[k + 1];
            mask[k] = mask[k + 1];
            weight[k] = weight[k + 1];
            above[k] = above[k + 1];
          }
          t02 = above[0];
          t12 = above[1];
          rep[2] = i;
          val[2] = v;
          cov[2] = a * hidden_by;
          mask[2] = static_cast<uint16_t>(1u << i);
          weight[2] = shaded * through;
          through *= 1.0f - shaded;
        }
        if (n == 1)
          return {val[0], cov[0]};
        if (!ranked)
          t01 = layer_trans(rep[1], mask[0]);
        if (n == 2) {
          const float dz = fabsf(near[rep[0]].z - near[rep[1]].z);
          return ribbon::compose(val[0], cov[0], val[1], cov[1], dz, t01);
        }
        if (!ranked) {
          t02 = layer_trans(rep[2], mask[0]);
          t12 = layer_trans(rep[2], mask[1]);
        }
        const float z_blend = math::smooth_ramp(
            0.0f, 0.25f, fmaxf(0.0f, near[rep[0]].z - near[rep[1]].z));
        return {val[0], cov[0], val[1], cov[1], t01,
                val[2], cov[2], t02,    t12,    z_blend};
      }

      // Cell-glow path: front-to-back max coverage across shadowed lit strands.
      float coverage = 0.0f;
      float transmittance = 1.0f;
      for (int pos = 0; pos < order_len && transmittance > 1.0e-4f; ++pos) {
        const int i = order_idx[pos];
        float shadow = 1.0f;
        for (int prev = 0; prev < pos; ++prev)
          shadow *= pair_transmission(i, order_idx[prev]);
        for (int j = 0; j < near_count; ++j) {
          if ((lit_mask & (1u << j)) == 0u && near[j].z > near[i].z)
            shadow *= pair_transmission(i, j);
        }
        const float a_i = raw_alpha[i] * shadow;
        if (a_i <= 0.0f)
          continue;
        const float vis = a_i * transmittance;
        transmittance *= (1.0f - a_i);
        if (vis > coverage)
          coverage = vis;
      }
      return glow(1.0f - coverage);
    };
    return layered();
  }
};

} // namespace Pattern
