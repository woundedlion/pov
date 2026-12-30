/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <optional>
#include "core/math/pixel_mapping.h"
#include "core/math/spherical.h"
#include "core/render/scan/pullback_chain.h"
#include "core/render/sdf/common.h"

/**
 * @file mapped_band.h
 * @brief Stroke coverage bounds for per-pixel pullback scans.
 */
namespace Scan {

/** @brief A stroke's coverage band in its shape's space. */
struct SourceBand {
  math::SphericalCap outer; ///< Cap holding every covered direction.
  math::SphericalCap hole;  ///< Cap whose interior no covered direction enters.
};

/**
 * @brief The band a shape's stroke covers, when the shape reports one.
 * @tparam ShapeT Shape type.
 * @param shape Shape whose `band_caps(outer, hole)` bounds the directions its
 *        distance() reports inside the stroke.
 * @return The band, or none for a solid, a shape of mixed solidity, or one
 *         without `band_caps`.
 * @details A stroke covers a pixel only where its distance is negative, which
 * a positive stretch does not change, so the band bounds its pulled-back
 * pixels at any stretch.
 */
template <typename ShapeT>
std::optional<SourceBand> source_band(const ShapeT &shape) {
  if constexpr (!ShapeT::is_solid && !SDF::mixed_solidity<ShapeT> &&
                requires(math::SphericalCap &cap) {
                  shape.band_caps(cap, cap);
                }) {
    SourceBand band;
    shape.band_caps(band.outer, band.hole);
    return band;
  } else {
    return std::nullopt;
  }
}

/**
 * @brief The rows of one screen column a cap and a hole can reach.
 * @details Built from screen caps whose pixels pull back into a shape's band;
 * each test keeps MAPPED_CAP_SLACK on the inclusive side.
 */
struct MappedColumnBand {
  float outer_side = 0.0f;   ///< Outer axis along the column's azimuth.
  float outer_up = 0.0f;     ///< Outer axis Y component.
  float outer_floor = -2.0f; ///< Least cosine kept; below -1 keeps every row.
  float hole_side = 0.0f;    ///< Hole axis along the column's azimuth.
  float hole_up = 0.0f;      ///< Hole axis Y component.
  float hole_ceiling = 2.0f; ///< Greatest cosine kept; above 1 keeps every row.

  /**
   * @brief Whether a row of the column can reach the band.
   * @param sp,cp Sine and cosine of the row's colatitude.
   * @return False only where the pixel lies outside the outer cap or inside
   *         the hole by more than the slack.
   */
  HS_HOT_INLINE bool admits(float sp, float cp) const {
    return sp * outer_side + cp * outer_up >= outer_floor &&
           sp * hole_side + cp * hole_up <= hole_ceiling;
  }

  /**
   * @brief Narrows a row range to the rows the outer cap can reach.
   * @tparam H Canvas height in rows.
   * @param y_lo First row, inclusive; raised.
   * @param y_hi Last row, inclusive; lowered.
   * @details Takes the colatitudes where the column's great semicircle meets
   * the cap widened by a second slack, joined into one range, then rounds
   * outward to whole rows; admits() decides each row within it.
   */
  template <int H> void narrow_rows(int &y_lo, int &y_hi) const {
    const float radius = sqrtf(outer_side * outer_side + outer_up * outer_up);
    const float floor_cosine = outer_floor - MAPPED_CAP_SLACK;
    if (floor_cosine <= -radius)
      return;
    if (floor_cosine >= radius) {
      y_hi = y_lo - 1;
      return;
    }
    const float centre = atan2f(outer_side, outer_up);
    const float half = acosf(floor_cosine / radius);
    float north = math::PI_F, south = 0.0f;
    for (const float turn : {-2.0f * math::PI_F, 0.0f, 2.0f * math::PI_F}) {
      const float lo = fmaxf(centre - half + turn, 0.0f);
      const float hi = fminf(centre + half + turn, math::PI_F);
      if (lo <= hi) {
        north = fminf(north, lo);
        south = fmaxf(south, hi);
      }
    }
    if (north > south) {
      y_hi = y_lo - 1;
      return;
    }
    y_lo = std::max(y_lo, static_cast<int>(floorf(math::phi_to_y<H>(north))));
    y_hi = std::min(y_hi, static_cast<int>(ceilf(math::phi_to_y<H>(south))));
  }
};

/**
 * @brief The screen caps of one sweep time whose pixels pull back into a
 *        shape's band.
 */
struct MappedBandCaps {
  math::SphericalCap outer{}; ///< Screen image of the band's outer cap.
  math::SphericalCap hole{};  ///< Screen image of the band's hole.
  bool outer_mapped = false;  ///< Whether `outer` bounds the band.
  bool hole_mapped = false;   ///< Whether `hole` bounds the band.

  /**
   * @brief Maps a band through one sweep time's stages.
   * @tparam Pixels Scan::MappedPixels type.
   * @param pixels Per-pixel pullback of the selected copy.
   * @param band Shape-space band.
   * @param c First-arm column of the sweep time.
   * @details A cap covering the sphere, an empty one, or one the stages do
   * not map bounds nothing.
   */
  template <typename Pixels>
  HS_HOT_INLINE MappedBandCaps(const Pixels &pixels, const SourceBand &band,
                               int c)
      : outer(band.outer), hole(band.hole) {
    outer_mapped = outer.cosine > -1.0f && outer.cosine < 1.0f &&
                   pixels.display_cap(c, outer);
    hole_mapped = hole.cosine > -1.0f && hole.cosine < 1.0f &&
                  pixels.display_cap(c, hole);
  }

  /**
   * @brief The caps along one column of the sweep time.
   * @tparam W,H Canvas dimensions.
   * @param x Column on either arm.
   * @return The column's band.
   */
  template <int W, int H> HS_HOT_INLINE MappedColumnBand column(int x) const {
    MappedColumnBand out;
    const float cos_theta = math::TrigLUT<W, H>::cos_theta_data()[x];
    const float sin_theta = math::TrigLUT<W, H>::sin_theta[x];
    if (outer_mapped) {
      out.outer_side = outer.axis.x * cos_theta + outer.axis.z * sin_theta;
      out.outer_up = outer.axis.y;
      out.outer_floor = outer.cosine - MAPPED_CAP_SLACK;
    }
    if (hole_mapped) {
      out.hole_side = hole.axis.x * cos_theta + hole.axis.z * sin_theta;
      out.hole_up = hole.axis.y;
      out.hole_ceiling = hole.cosine + MAPPED_CAP_SLACK;
    }
    return out;
  }
};

} // namespace Scan
