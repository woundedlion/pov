/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file knotwork_grid.h
 * @brief Sector-0 segment grids for polygon knotwork sampling, and their cache. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <new>
#include <span>
#include <type_traits>

#include "core/math/spherical.h"
#include "core/memory.h"
#include "core/pattern/knotwork_weave.h"
#include "core/pattern/ribbon.h"

namespace Pattern {
namespace knotwork_detail {

inline constexpr size_t MAX_SECTOR_SEGS =
    180; ///< Sector-0 segment budget before full-scan fallback.
/// Coarse grid reference budget on the device.
inline constexpr size_t SHIPPING_CELL_REFS = 1280;
#if defined(ARDUINO)
/// Active grid capacity.
inline constexpr size_t MAX_CELL_REFS = SHIPPING_CELL_REFS;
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
  static constexpr int LEG = 32;        ///< Group increment between legs.
  static constexpr int NO_STRAND = LEG; ///< Outside the packed strand range.

  /** @param group Packed strand and leg.
   * @return Strand index. */
  static constexpr int strand_of(int group) { return group & (LEG - 1); }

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
  uint16_t coarse_refs = 0; ///< Coarse reference count for a valid grid.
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
      legs[count++] = {SectorSegHot::strand_of(seg->group), sqrtf(best),
                       weave.sample_z(seg->band, t)};
    }
    const int grid_legs = count;
    for (int c = 0; c < weave.center_count(); ++c)
      legs[count++] = {-1 - c, weave.center_curve(c).nearest(q).dist,
                       weave.sample_ring_z(q, c)};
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
        if (SectorSegHot::strand_of(group) != strand) {
          strand = SectorSegHot::strand_of(group);
          strand_upper = limit;
          float low;
          for (int j = i;
               j < end && SectorSegHot::strand_of(group_of(j)) == strand; ++j)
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
        const int id = SectorSegHot::strand_of(grid.coarse.segments[seg].group);
        if (blended & (1u << id)) {
          fine.refs[count++] = ref;
        } else if (lower[seg] <= strand_bound[id]) {
          if (count != first) {
            const auto prior = fine.refs[count - 1] & (Fine::END_LEG - 1);
            if (SectorSegHot::strand_of(grid.coarse.segments[prior].group) ==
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
  grid.coarse_refs = total_refs;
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
} // namespace Pattern
