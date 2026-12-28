/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <utility>
#include "core/math/geometry.h"
#include "core/render/sdf/common.h"

/**
 * @file face_lut.h
 * @brief Congruence-class canonical distance LUTs: ClassLut, its baker, and
 * the canonical-to-projection alignment helpers.
 */

namespace SDF {

// --- Congruence-class canonical distance LUTs --------------------------------
// Optional static-mesh LUTs; see face_class_bake.h.

/** Minimum squared normalized correlation for a valid class-LUT alignment;
 *  below this the face is too deformed and keeps the exact path. */
inline constexpr float ALIGN_MIN_CORR_SQ = 0.25f;
/** Maximum per-vertex deviation from the aligned canonical shape (as a multiple
 *  of the LUT cell diagonal) before a face keeps the exact path. The facility
 *  fits only meshes that hold still per spawn (face_class_bake.h). */
inline constexpr float ALIGN_MAX_DEV_DIAGS = 0.25f;

/**
 * @brief Canonical congruence-class signed-distance LUT, baked once per
 *        spawned mesh.
 * @details Distances are in canonical gnomonic plane units, quantized to int16
 * over the LUT box diameter. The domain (bounding box + BOUNDS_MARGIN_WIDE) is
 * not a superset of the max_dist_sq cull disk, so the grid clamp in PreparedFace::distance_projected
 * is required to keep the fetch in bounds.
 */
struct ClassLut {
  const int16_t *data =
      nullptr;  /**< n*n quantized signed distances (row-major). */
  int n = 0;    /**< Grid resolution per axis. */
  float cx = 0; ///< Canonical bounding-box center x.
  float cy = 0; ///< Canonical bounding-box center y.
  /// Half-extent in x (+ margin).
  float half_x = 0;
  /// Half-extent in y (+ margin).
  float half_y = 0;
  float inv_step_x = 0; /**< Reciprocal cell width. */
  float inv_step_y = 0; /**< Reciprocal cell height. */
  float safe_dist = 0;  /**< Cell diagonal (sign-pure interpolation bound). */
  float dequant = 0;    /**< int16 -> plane-unit scale. */
};

/** @brief Coordinate bounds of a canonical polygon.
 * @param xy Vertex x/y pairs.
 * @param count Number of vertices.
 * @return Minimum x, maximum x, minimum y, maximum y. */
HS_FLASH_INLINE inline std::array<float, 4>
canonical_polygon_box(const float *xy, int count) {
  std::array<float, 4> box{FLT_MAX, -FLT_MAX, FLT_MAX, -FLT_MAX};
  for (int i = 0; i < count; ++i) {
    box[0] = std::min(box[0], xy[2 * i]);
    box[1] = std::max(box[1], xy[2 * i]);
    box[2] = std::min(box[2], xy[2 * i + 1]);
    box[3] = std::max(box[3], xy[2 * i + 1]);
  }
  return box;
}

/** @brief Margin-expanded canonical LUT half extents.
 * @param min_x Minimum polygon x-coordinate.
 * @param max_x Maximum polygon x-coordinate.
 * @param min_y Minimum polygon y-coordinate.
 * @param max_y Maximum polygon y-coordinate.
 * @pre Each minimum is at most its corresponding maximum.
 * @return Half extents in x and y, widened by BOUNDS_MARGIN_WIDE. */
inline std::pair<float, float>
canonical_lut_half_extents(float min_x, float max_x, float min_y, float max_y) {
  return {(max_x - min_x) * 0.5f + BOUNDS_MARGIN_WIDE,
          (max_y - min_y) * 0.5f + BOUNDS_MARGIN_WIDE};
}

/**
 * @brief Bakes the signed point-to-polygon distance field of a canonical
 *        centered 2D polygon into an int16 grid.
 * @param poly_xy Centered polygon vertices, x/y pairs.
 * @param count Vertex count (>= 3).
 * @param n Grid resolution per axis (>= 2).
 * @param out Storage for n*n quantized samples.
 * @param lut Receives the domain/quantization parameters, with data = out.
 * @details Exact per-edge walk with crossing-test sign, over the bounding box
 * + BOUNDS_MARGIN_WIDE. Quantization scale is the box diameter, an upper bound
 * on any in-box distance.
 */
inline void build_canonical_distance_lut(const float *poly_xy, int count, int n,
                                         int16_t *out, ClassLut &lut) {
  HS_CHECK(count >= 3,
           "build_canonical_distance_lut requires at least 3 polygon vertices");
  HS_CHECK(n >= 2, "build_canonical_distance_lut requires a grid resolution "
                   "of at least 2");
  const auto [min_x, max_x, min_y, max_y] =
      canonical_polygon_box(poly_xy, count);
  lut.cx = (min_x + max_x) * 0.5f;
  lut.cy = (min_y + max_y) * 0.5f;
  const auto half_extents =
      canonical_lut_half_extents(min_x, max_x, min_y, max_y);
  lut.half_x = half_extents.first;
  lut.half_y = half_extents.second;
  lut.n = n;
  lut.inv_step_x = (n - 1) / (2.0f * lut.half_x);
  lut.inv_step_y = (n - 1) / (2.0f * lut.half_y);
  float step_x = (2.0f * lut.half_x) / (n - 1);
  float step_y = (2.0f * lut.half_y) / (n - 1);
  // The plane SDF is 1-Lipschitz, so a zero anywhere in a cell puts every
  // corner within one cell diagonal of it; a min corner magnitude above the
  // diagonal guarantees a sign-pure cell (safe to interpolate).
  lut.safe_dist = sqrtf(step_x * step_x + step_y * step_y);
  float dmax = 2.0f * sqrtf(lut.half_x * lut.half_x + lut.half_y * lut.half_y);
  lut.dequant = dmax / 32767.0f;
  float quant = 32767.0f / dmax;

  for (int gy = 0; gy < n; ++gy) {
    float qy = (lut.cy - lut.half_y) + gy * step_y;
    for (int gx = 0; gx < n; ++gx) {
      float qx = (lut.cx - lut.half_x) + gx * step_x;
      float d_sq = FLT_MAX;
      bool inside = false;
      for (int i = 0; i < count; ++i) {
        float vx = poly_xy[2 * i], vy = poly_xy[2 * i + 1];
        int i2 = (i + 1 == count) ? 0 : i + 1;
        float ex = poly_xy[2 * i2] - vx, ey = poly_xy[2 * i2 + 1] - vy;
        const float inv_len_sq = inverse_segment_length_sq(ex * ex + ey * ey);
        const float dsq =
            clamped_segment_dsq(vx, vy, ex, ey, inv_len_sq, qx, qy);
        if (dsq < d_sq)
          d_sq = dsq;
        if ((vy > qy) != (poly_xy[2 * i2 + 1] > qy)) {
          float ix = vx + (qy - vy) * ex / ey;
          if (qx < ix)
            inside = !inside;
        }
      }
      float d = (inside ? -1.0f : 1.0f) * sqrtf(d_sq);
      out[gy * n + gx] =
          static_cast<int16_t>(hs::clamp(d * quant, -32767.0f, 32767.0f));
    }
  }
  lut.data = out;
}

/**
 * @brief Accumulated complex correlation between a canonical polygon and a
 *        centered projection (see align_correlate).
 */
struct AlignCorr {
  float rr; ///< Real part of the sum of canon_k * conj(z'_k).
  float ri; ///< Imaginary part of the sum of canon_k * conj(z'_k).
  float cc; ///< Sum of |canon_k|^2.
  float zz; ///< Sum of |z'_k|^2.
};

/**
 * @brief Pairs canonical vertices with a centered 2D projection under a cyclic
 *        vertex offset + optional reflection.
 * @tparam GetZ Accessor invoked as get_z(j, zx, zy), returning the centered
 *         projection vertex j.
 * @tparam Visit Invoked as visit(k, zx, zy) for canonical vertex k and its
 *         paired projection vertex, already conjugated for the mirror family.
 * @param count Vertex count.
 * @param vert_offset Projection index corresponding to canonical vertex 0.
 * @param reflected Mirror family: conjugate each vertex and walk the
 *        projection indices in reverse (a mirrored face winds the opposite way
 *        in a consistently-wound mesh).
 * @param get_z Centered-projection vertex accessor.
 * @param visit Per-correspondence sink.
 * @details The single source of the (offset, reflected) correspondence
 * convention.
 */
template <typename GetZ, typename Visit>
inline void align_walk(int count, int vert_offset, bool reflected, GetZ get_z,
                       Visit visit) {
  int j = vert_offset;
  for (int k = 0; k < count; ++k) {
    float zx, zy;
    get_z(j, zx, zy);
    if (reflected) {
      zy = -zy;
      if (--j < 0)
        j = count - 1;
    } else {
      if (++j == count)
        j = 0;
    }
    visit(k, zx, zy);
  }
}

/**
 * @brief Correlates a canonical polygon against a centered 2D projection under
 *        a cyclic vertex offset + optional reflection.
 * @tparam GetZ Accessor invoked as get_z(j, zx, zy), returning the centered
 *         projection vertex j.
 * @param canon_xy Canonical centered polygon, x/y pairs, canonical order.
 * @param count Vertex count.
 * @param vert_offset Projection index corresponding to canonical vertex 0.
 * @param reflected Mirror family (see align_walk).
 * @param get_z Centered-projection vertex accessor.
 * @return The correlation sums; the least-squares residual is
 *         cc + zz - 2*|r|, and the optimal rotation is r / |r|.
 */
template <typename GetZ>
inline AlignCorr align_correlate(const float *canon_xy, int count,
                                 int vert_offset, bool reflected, GetZ get_z) {
  AlignCorr a{0.0f, 0.0f, 0.0f, 0.0f};
  align_walk(count, vert_offset, reflected, get_z,
             [&](int k, float zx, float zy) {
               float cx = canon_xy[2 * k], cy = canon_xy[2 * k + 1];
               // canon * conj(z)
               a.rr += cx * zx + cy * zy;
               a.ri += cy * zx - cx * zy;
               a.cc += cx * cx + cy * cy;
               a.zz += zx * zx + zy * zy;
             });
  return a;
}

/**
 * @brief Fits a rotation and measures the worst aligned vertex deviation.
 * @tparam GetZ Centered-projection vertex accessor type.
 * @param canon_xy Interleaved canonical coordinates.
 * @param count Vertex count.
 * @param vert_offset Projection index corresponding to canonical vertex 0.
 * @param reflected Whether the projection is mirrored.
 * @param a Correlation sums from the matching vertex walk.
 * @param get_z Centered-projection vertex accessor.
 * @param c Fitted rotation cosine.
 * @param s Fitted rotation sine.
 * @param max_dev_sq Worst squared vertex deviation.
 * @return Whether the correlation supports a rotation fit.
 */
template <typename GetZ>
inline bool align_fit(const float *canon_xy, int count, int vert_offset,
                      bool reflected, const AlignCorr &a, GetZ get_z, float &c,
                      float &s, float &max_dev_sq) {
  const float r2 = a.rr * a.rr + a.ri * a.ri;
  if (!(r2 > ALIGN_MIN_CORR_SQ * a.cc * a.zz))
    return false;
  const float inv_r = 1.0f / sqrtf(r2);
  c = a.rr * inv_r;
  s = a.ri * inv_r;
  max_dev_sq = 0.0f;
  align_walk(count, vert_offset, reflected, get_z,
             [&](int k, float x, float y) {
               const float dx = canon_xy[2 * k] - (c * x - s * y);
               const float dy = canon_xy[2 * k + 1] - (s * x + c * y);
               const float dev_sq = dx * dx + dy * dy;
               if (dev_sq > max_dev_sq)
                 max_dev_sq = dev_sq;
             });
  return true;
}

} // namespace SDF
