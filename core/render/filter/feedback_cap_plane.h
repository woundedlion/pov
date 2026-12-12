/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
#include <cmath>
#include <cstdint>
#include "core/math/3dmath.h"
#include "core/math/pixel_mapping.h"
#include "core/math/spherical_field.h"

/**
 * @file feedback_cap_plane.h
 * @brief Filter::Pixel::FeedbackCapPlane: the pole cap-plane coordinates the
 * feedback filter interpolates polar warp offsets in.
 */

namespace Filter {

namespace Pixel {

/**
 * @brief Cap-plane encoding of polar warp offsets and their conversion back
 * to field coordinates.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details A cap plane lays each direction's angle from a pole along its
 * longitude, so offsets near the pole stay bounded where equirect longitude
 * offsets blow up as 1/sin(phi). Offsets are stored as CapOffset in
 * CAP_SCALE units per radian.
 */
template <int W, int H> struct FeedbackCapPlane {
  /// Spherical field layout of the W x H canvas.
  using SphereField = hs::SphericalFieldLayout<W, H>;

  /** @brief Cap-plane offset units per radian. */
  static constexpr float CAP_SCALE = 8192.0f;

  /** @brief An offset in a pole's cap plane, CAP_SCALE units per radian. */
  struct CapOffset {
    int16_t u; ///< Offset along world x, CAP_SCALE units per radian.
    int16_t v; ///< Offset along world z, CAP_SCALE units per radian.
  };

  /** @brief A point in a pole's cap plane: the angle from that pole, in
   *  radians, laid along the point's longitude. */
  struct CapPoint {
    float u; ///< Component along world x, in radians.
    float v; ///< Component along world z, in radians.
  };

  /** @brief A polar cell's cap-plane offset at its left edge and its change
   *  across the cell, both blended between the cell's two rings. */
  struct CapCell {
    CapPoint left;  ///< Offset at the cell's left column, in radians.
    CapPoint slope; ///< Change from left to right column, in radians.
  };

  /** @brief Cap-plane coordinates of a direction, from the north pole or,
   *  with @p south, from the south pole.
   *  @param v Unit direction.
   *  @param south Measure from the south pole.
   *  @return Cap-plane offset in radians; zero at the pole itself. */
  __attribute__((noinline)) static CapPoint cap_point(const math::Vector &v,
                                                      bool south) {
    const float horizontal = sqrtf(v.x * v.x + v.z * v.z);
    const float axial = south ? -v.y : v.y;
    if (!(horizontal > 1e-9f))
      return {axial < 0.0f ? math::PI_F : 0.0f, 0.0f};
    const float scale = math::precise_atan2(horizontal, axial) / horizontal;
    return {v.x * scale, v.z * scale};
  }

  /** @brief Quantizes a cap-plane offset in radians, saturating at the
   *  int16_t range.
   *  @param u Offset along world x, in radians.
   *  @param v Offset along world z, in radians.
   *  @return Fixed-point offset in CAP_SCALE units. */
  static CapOffset encode_cap(float u, float v) {
    auto quantize = [](float c) {
      const float scaled = hs::clamp(c * CAP_SCALE, -32767.0f, 32767.0f);
      return static_cast<int16_t>(scaled + (scaled < 0.0f ? -0.5f : 0.5f));
    };
    return {quantize(u), quantize(v)};
  }

  /**
   * @brief Encoded offsets @p a and @p b blended by @p mix, truncated.
   * @param a Offset at @p mix = 0.
   * @param b Offset at @p mix = 1.
   * @param mix Blend weight in [0,1].
   * @return Blended offset.
   */
  static __attribute__((always_inline)) CapOffset
  lerp_offset(const CapOffset &a, const CapOffset &b, float mix) {
    return {static_cast<int16_t>(hs::lerp(static_cast<float>(a.u),
                                          static_cast<float>(b.u), mix)),
            static_cast<int16_t>(hs::lerp(static_cast<float>(a.v),
                                          static_cast<float>(b.v), mix))};
  }

  /**
   * @brief Encoded offset @p o scaled by @p scale, saturating at the int16_t
   * range.
   * @param o Offset to scale.
   * @param scale Factor.
   * @return Scaled offset.
   */
  static CapOffset scale_offset(const CapOffset &o, float scale) {
    return {static_cast<int16_t>(hs::clamp(o.u * scale, -32767.0f, 32767.0f)),
            static_cast<int16_t>(hs::clamp(o.v * scale, -32767.0f, 32767.0f))};
  }

  /**
   * @brief Decodes a cell's four encoded corners, blended by the row weights.
   * @param a,b Upper and lower offsets at the left edge.
   * @param c,d Upper and lower offsets at the right edge.
   * @param wy0 Weight of the upper ring.
   * @param wy1 Weight of the lower ring.
   * @return Decoded cell, in radians.
   */
  static __attribute__((always_inline)) CapCell
  decode_cell(const CapOffset &a, const CapOffset &b, const CapOffset &c,
              const CapOffset &d, float wy0, float wy1) {
    constexpr float INVERSE_CAP = 1.0f / CAP_SCALE;
    const float left_u = (a.u * wy0 + b.u * wy1) * INVERSE_CAP;
    const float left_v = (a.v * wy0 + b.v * wy1) * INVERSE_CAP;
    return {{left_u, left_v},
            {(c.u * wy0 + d.u * wy1) * INVERSE_CAP - left_u,
             (c.v * wy0 + d.v * wy1) * INVERSE_CAP - left_v}};
  }

  /**
   * @brief Source coordinates of one lane of a polar row.
   * @param cell The lane's decoded cell.
   * @param x The lane's column.
   * @param cap_angle The row's angle from its pole, in radians.
   * @param north Whether the row's pole is the north pole.
   * @param midpoint Whether the lane stands for its column pair.
   * @param fx The lane's fraction across @p cell.
   * @return The lane's source coordinates.
   */
  static __attribute__((always_inline)) typename SphereField::Coordinates
  polar_lane(const CapCell &cell, int x, float cap_angle, bool north,
             bool midpoint, float fx) {
    const CapPoint p = cap_lane(cell, x, cap_angle, midpoint, fx);
    return {math::precise_atan2(p.v, p.u) * (W / (2.0f * math::PI_F)),
            cap_row(p, north)};
  }

private:
  /**
   * @brief A polar lane's target in the cap plane: its own column at the
   *        row's cap angle plus the cell's offset at @p fx.
   * @details A half-resolution lane stands for its column pair, so its
   * column turns half a column past the even column.
   */
  static __attribute__((always_inline)) CapPoint cap_lane(
      const CapCell &cell, int x, float cap_angle, bool midpoint, float fx) {
    constexpr float HALF_COLUMN = math::PI_F / W;
    constexpr float HALF_COLUMN_COS =
        1.0f - HALF_COLUMN * HALF_COLUMN * 0.5f +
        HALF_COLUMN * HALF_COLUMN * HALF_COLUMN * HALF_COLUMN * (1.0f / 24.0f);
    constexpr float HALF_COLUMN_SIN =
        HALF_COLUMN - HALF_COLUMN * HALF_COLUMN * HALF_COLUMN * (1.0f / 6.0f) +
        HALF_COLUMN * HALF_COLUMN * HALF_COLUMN * HALF_COLUMN * HALF_COLUMN *
            (1.0f / 120.0f);
    float cosine = math::TrigLUT<W, H>::cos_theta(x);
    float sine = math::TrigLUT<W, H>::sin_theta[x];
    if (midpoint) {
      const float turned = cosine * HALF_COLUMN_COS - sine * HALF_COLUMN_SIN;
      sine = cosine * HALF_COLUMN_SIN + sine * HALF_COLUMN_COS;
      cosine = turned;
    }
    return {cap_angle * cosine + cell.left.u + cell.slope.u * fx,
            cap_angle * sine + cell.left.v + cell.slope.v * fx};
  }

  /** @brief Field row of a cap angle from the north or the south pole. */
  static __attribute__((always_inline)) float cap_row(const CapPoint &p,
                                                      bool north) {
    const float length_sq = fmaxf(p.u * p.u + p.v * p.v, 1e-12f);
    const float angle = length_sq * math::fast_rsqrt(length_sq);
    return SphereField::Geometry::phi_to_row(north ? angle
                                                   : math::PI_F - angle);
  }
};

} // namespace Pixel

} // namespace Filter
