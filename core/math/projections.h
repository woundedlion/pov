/*
 * Airocean constants/transforms and Peirce coefficients derived from PROJ
 * commit 71eb06bfa597ed1e6d673723fc509e7604fe72af.
 *
 * Copyright (c) 2000, Frank Warmerdam
 * Copyright (c) 2019, 2020, 2021, 2022, 2023, 2024 PROJ contributors
 * Copyright (c) 2005, 2006, 2009 Gerald I. Evenden
 * Copyright (c) 2020 Kristian Evers
 * Copyright (c) 2021 Toby C Wilkinson
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to
 * deal in the Software without restriction, including without limitation the
 * rights to use, copy, modify, merge, publish, distribute, sublicense, and/or
 * sell copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS
 * IN THE SOFTWARE.
 */
#pragma once

/**
 * @file projections.h
 * @brief Sphere-to-plane projection kernels: folded sinusoidal,
 *        equirectangular, Bonne, Peirce quincuncial, and Fuller Airocean.
 * @details Kernels are pure and frame-independent; the caller applies the
 * coordinate scale and the pole attenuation.
 */

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <type_traits>

#include "core/math/periodic.h"
#include "core/math/math_constants.h"
#include "core/math/stereographic.h"

namespace projections {

/** @brief Topological properties a projection's image carries at its edges. */
enum class ProjectionTrait : uint8_t {
  NONE = 0,
  /** Image is torn along a seam; the two sides do not join. */
  CUT = 1U << 0,
  /** Seam sides are geometrically continuous. */
  GLUED = 1U << 1,
  /** Image tiles along an axis. */
  PERIODIC = 1U << 2,
  /** A hemisphere is reflected into the other's image. */
  FOLDED = 1U << 3,
  /** Image has at least one point of infinite scale. */
  SINGULAR = 1U << 4
};

/**
 * @brief Packs any number of traits into one mask.
 * @tparam Traits Deduced ProjectionTrait pack.
 * @param traits Traits to encode.
 * @return The union of the given traits; 0 for none.
 */
template <typename... Traits>
constexpr uint8_t projection_traits(Traits... traits) {
  static_assert((std::is_same_v<Traits, ProjectionTrait> && ...),
                "projection_traits packs ProjectionTrait values");
  return static_cast<uint8_t>((0u | ... | static_cast<uint8_t>(traits)));
}

/**
 * @brief Boundary kind a kernel reports alongside `fade_edge_distance`.
 * @details Classifies the boundary that distance is measured toward, not
 * whether the sample has reached it.
 */
enum class ProjectionBoundary : uint8_t {
  NONE = 0,
  /** The measured edge is a cut. */
  CUT = 1U << 0,
  /** The measured edge carries a locus of infinite scale. */
  SINGULAR = 1U << 1
};

/**
 * @brief Widens one boundary kind to the packed boundary mask.
 * @param a Boundary kind to encode.
 * @return The mask holding just that kind.
 */
constexpr uint8_t projection_boundary(ProjectionBoundary a) {
  return static_cast<uint8_t>(a);
}

/**
 * @brief `fade_edge_distance` when no edge distance was measured. Larger than
 *        any real distance a kernel produces, so it also seeds their nearest-
 *        edge searches.
 */
inline constexpr float NO_EDGE_DISTANCE = 65536.0f;
/// Square of `NO_EDGE_DISTANCE`, for squared-distance searches.
inline constexpr float NO_EDGE_DISTANCE_SQUARED =
    NO_EDGE_DISTANCE * NO_EDGE_DISTANCE;

/** @brief One projection kernel's plane coordinates plus its seam metadata. */
struct ProjectionKernelResult {
  /** Plane position in the kernel's native units. */
  math::Complex coords{};
  /** Which sheet of an interrupted image the point fell in. */
  uint8_t region_id = 0;
  /** Disconnected component within the region. */
  uint8_t component_id = 0;
  /** ProjectionBoundary mask for the edge `fade_edge_distance` measures to. */
  uint8_t boundary_flags = 0;
  /** Distance to the nearest fade-eligible boundary. Bonne uses along-parallel
   *  arc radians. Peirce uses spherical radians to a singularity, fold meridian
   *  or torn equator. Airocean uses plane units and the polyhedral atlas scales
   *  plane units with the point.
   *  NO_EDGE_DISTANCE when skipped or no such boundary exists. */
  float fade_edge_distance = NO_EDGE_DISTANCE;
  /** Kernel-specific per-point flags. */
  uint8_t flags = 0;
  /** ProjectionTrait mask for the image sheet, or nearest edge in Airocean. */
  uint8_t traits = 0;
  /** Identity of the nearest edge, shared by both sides of a glued seam. */
  uint8_t edge_class = 0;
};

/**
 * @brief Wraps a longitude into [-pi, pi).
 * @param longitude Angle in radians, unbounded.
 * @return The same direction expressed in [-pi, pi). The range is half-open:
 *         the antimeridian always lands on -pi, so a caller partitioning the
 *         range gets it on the negative side only.
 * @details After the pi shift, negative sums are at least half an ulp of
 *         TWO_PI_F, whose odd mantissa rounds them below the period.
 */
inline float wrap_longitude(float longitude) {
  return math::wrap_positive_closed(longitude + math::PI_F, math::TWO_PI_F) -
         math::PI_F;
}

/** @brief Rotates a direction into the central meridian's frame.
 * @param v Direction in the sphere frame.
 * @param cosine Cosine of the central meridian.
 * @param sine Sine of the central meridian.
 * @return Direction with longitude relative to the central meridian. */
HS_HOT_INLINE constexpr math::Vector
rotate_to_meridian(const math::Vector &v, float cosine, float sine) {
  return {v.x * cosine + v.z * sine, v.y, v.z * cosine - v.x * sine};
}

/**
 * @brief Folded sinusoidal (Sanson-Flamsteed) pseudocylindrical projection.
 * @param v Unit direction on the sphere.
 * @param central_meridian Longitude placed at the image's axis, in radians.
 * @param signed_longitude Optional output of the wrapped meridian-relative longitude.
 * @return Plane coordinates in radians with approximate angular terms:
 *         absolute azimuth tapered by cos(latitude), against latitude.
 * @details Folding the azimuth about the central meridian maps both
 * hemispheres onto one image, so the antimeridian carries no seam; the
 * cos(latitude) taper collapses each pole to a point.
 */
HS_O3_FN inline math::Complex
folded_sinusoidal(const math::Vector &v, float central_meridian = 0.0f,
                  float *signed_longitude = nullptr) {
  const float longitude =
      wrap_longitude(math::fast_atan2(v.z, v.x) - central_meridian);
  if (signed_longitude != nullptr)
    *signed_longitude = longitude;
  const float radius = sqrtf(v.x * v.x + v.z * v.z);
  return {std::fabs(longitude) * radius,
          0.5f * math::PI_F - math::fast_acos(v.y)};
}

/**
 * @brief Equirectangular (plate carree) cylindrical projection.
 * @param v Unit direction on the sphere.
 * @param central_meridian Longitude placed at the image's axis, in radians.
 * @return Plane coordinates in radians with approximate angular terms:
 *         wrapped longitude against latitude.
 * @details Longitude is periodic, so the image is cut at the antimeridian and
 * each pole spreads across a full image row.
 */
HS_O3_FN inline math::Complex equirectangular(const math::Vector &v,
                                              float central_meridian = 0.0f) {
  return {wrap_longitude(math::fast_atan2(v.z, v.x) - central_meridian),
          0.5f * math::PI_F - math::fast_acos(v.y)};
}

/**
 * @brief Bonne pseudoconical equal-area projection.
 * @param v Unit direction on the sphere.
 * @param central_meridian Longitude placed at the image's axis, in radians.
 * @param standard_parallel Latitude of the parallel held true to scale, in
 *        radians; the sign selects the hemisphere the cone opens toward, 0
 *        degenerates to the sinusoidal limit and +/-pi/2 to the polar (Werner)
 *        limit.
 * @return Plane coordinates in radians, with `fade_edge_distance` set to the
 *         along-parallel arc distance to the antimeridian cut.
 */
HS_O3_FN inline ProjectionKernelResult
bonne_projection(const math::Vector &v, float central_meridian,
                 float standard_parallel) {
  const float longitude = wrap_longitude(atan2f(v.z, v.x) - central_meridian);
  const float y = hs::clamp(v.y, -1.0f, 1.0f);
  const float latitude = asinf(y);
  const float cos_latitude = sqrtf(fmaxf(0.0f, 1.0f - y * y));
  const float cut_distance = cos_latitude * (math::PI_F - fabsf(longitude));
  math::Complex coords;
  if (fabsf(standard_parallel) <= 0x1p-126f) {
    coords = math::Complex(longitude * cos_latitude, latitude);
  } else {
    const float c = fabsf(standard_parallel) == 0.5f * math::PI_F
                        ? 0.0f
                        : cosf(standard_parallel) / sinf(standard_parallel);
    const float rho = c + standard_parallel - latitude;
    float e = 0.0f;
    if (fabsf(rho) > 1e-7f)
      e = longitude * cos_latitude / rho;
    const float half_sine = sinf(0.5f * e);
    coords =
        math::Complex(rho * sinf(e), latitude - standard_parallel +
                                         2.0f * rho * half_sine * half_sine);
  }
  return {.coords = coords,
          .region_id = static_cast<uint8_t>(longitude < 0.0f),
          .component_id = 0,
          .boundary_flags = projection_boundary(ProjectionBoundary::CUT),
          .fade_edge_distance = fmaxf(0.0f, cut_distance),
          .flags = 0,
          .traits = projection_traits(ProjectionTrait::CUT),
          .edge_class = 0};
}

/// Peirce elliptic modulus and diagonal rotation factor.
inline constexpr float PEIRCE_INV_SQRT_TWO = math::INV_SQRT_2;
/// Quarter period of the Peirce elliptic integral.
inline constexpr float PEIRCE_K = 1.8540746773013719f;
/// Reflected sheet offset.
inline constexpr float PEIRCE_SHIFT = 2.0f * PEIRCE_K;
/// Absolute y below which equatorial amplitudes need a stable evaluation.
inline constexpr float PEIRCE_EQUATOR_PRECISION_BAND = 0.005f;
/// Longitudes separating the southern Peirce sectors.
inline constexpr std::array PEIRCE_SEAMS = {
    -0.75f * math::PI_F, -0.25f * math::PI_F, 0.25f * math::PI_F,
    0.75f * math::PI_F};

/// Traits common to the folded Peirce sheets.
inline constexpr uint8_t PEIRCE_FOLDED_TRAITS =
    projection_traits(ProjectionTrait::GLUED, ProjectionTrait::FOLDED,
                      ProjectionTrait::PERIODIC, ProjectionTrait::SINGULAR);

/** @brief Combines the angles to the Peirce diagonal axes.
 * @param cos_a Cosine of the first angle.
 * @param cos_b Cosine of the second angle.
 * @return Clamped cosines of the sum and difference, respectively. */
HS_HOT_INLINE inline std::array<float, 2> peirce_cosines(float cos_a,
                                                         float cos_b) {
  const float sin_product =
      sqrtf(fmaxf(0.0f, (1.0f - cos_a * cos_a) * (1.0f - cos_b * cos_b)));
  const float cos_sum = hs::clamp(cos_a * cos_b - sin_product, -1.0f, 1.0f);
  const float cos_difference =
      hs::clamp(cos_a * cos_b + sin_product, -1.0f, 1.0f);
  return {cos_sum, cos_difference};
}

/** @brief Southern Peirce sector of a wrapped longitude.
 * @param longitude Wrapped longitude in radians.
 * @return Sector index in [1, 4]. */
HS_HOT_INLINE constexpr uint8_t peirce_sector(float longitude) {
  if (longitude < PEIRCE_SEAMS[0] || longitude >= PEIRCE_SEAMS[3])
    return 1;
  if (longitude < PEIRCE_SEAMS[1])
    return 2;
  if (longitude < PEIRCE_SEAMS[2])
    return 3;
  return 4;
}

/** @brief Reflects a southern sector onto its outer sheet.
 * @param sector Sector index in [1, 4].
 * @param x In/out horizontal coordinate.
 * @param y In/out vertical coordinate.
 */
HS_HOT_INLINE constexpr void peirce_fold_south(uint8_t sector, float &x,
                                               float &y) {
  if (sector == 1) {
    y = PEIRCE_SHIFT - y;
  } else if (sector == 2) {
    x = -PEIRCE_SHIFT - x;
  } else if (sector == 3) {
    y = -PEIRCE_SHIFT - y;
  } else {
    x = PEIRCE_SHIFT - x;
  }
}

/** @brief Rotates the Peirce diamond into the square layout.
 * @param x In/out horizontal coordinate.
 * @param y In/out vertical coordinate.
 */
HS_HOT_INLINE constexpr void peirce_rotate_square(float &x, float &y) {
  const float old_x = x;
  x = PEIRCE_INV_SQRT_TWO * (x - y);
  y = PEIRCE_INV_SQRT_TWO * (old_x + y);
}

/**
 * @brief Incomplete elliptic integral of the first kind at modulus 1/sqrt(2).
 * @param phi Amplitude in radians, |phi| <= pi/2.
 * @return F(phi, 1/sqrt(2)); F(pi/2) is the quarter period.
 * @details Clenshaw recurrence over a Chebyshev expansion in
 * y = 2*(2*phi/pi)^2 - 1, with `C` in descending order and C0 applied halved.
 * The coefficients are a PROJ fit.
 */
inline float peirce_elliptic_integral(float phi) {
  constexpr float C0 = 2.19174570831038f;
  constexpr float C[] = {-8.58691003636495e-7f, 2.02692115653689e-7f,
                         3.12960480765314e-5f,  5.30394739921063e-5f,
                         -0.0012804644680613f,  -0.00575574836830288f,
                         0.0914203033408211f};
  float y = phi * (2.0f / math::PI_F);
  y = 2.0f * y * y - 1.0f;
  const float y2 = 2.0f * y;
  float d1 = 0.0f;
  float d2 = 0.0f;
  for (float coefficient : C) {
    const float previous = d1;
    d1 = y2 * d1 - d2 + coefficient;
    d2 = previous;
  }
  return phi * (y * d1 - d2 + 0.5f * C0);
}

/**
 * @brief Longitude of a direction, snapped onto the quincuncial sector seams.
 * @param v Unit direction on the sphere.
 * @param central_meridian Longitude placed at the image's axis, in radians.
 * @return The wrapped longitude, or the exact sector boundary when within a
 *         tie epsilon of one so both sides of a seam agree; pi/2 on the poles.
 */
inline float peirce_sector_longitude(const math::Vector &v,
                                     float central_meridian) {
  if (v.x == 0.0f && v.z == 0.0f)
    return 0.5f * math::PI_F;
  float longitude = wrap_longitude(atan2f(v.z, v.x) - central_meridian);
  constexpr float TIE_EPSILON = 2e-6f;
  for (float boundary : PEIRCE_SEAMS)
    if (fabsf(longitude - boundary) <= TIE_EPSILON)
      return boundary;
  return longitude;
}

/** @brief Arrangement of the Peirce projection sheets. */
enum class PeirceLayout : uint8_t { DIAMOND, SQUARE, HORIZONTAL, VERTICAL };

/**
 * @brief Peirce quincuncial projection, conformal except at four singularities.
 * @param v Unit direction on the sphere.
 * @param central_meridian Longitude placed at the image's axis, in radians.
 * @param layout DIAMOND or SQUARE (the diamond turned 45 degrees) folds the
 *        southern hemisphere into four triangles around the northern square.
 *        HORIZONTAL and VERTICAL lay the hemispheres side by side and tile.
 * @param scroll Fraction of a full period to translate a strip layout by;
 *        ignored for DIAMOND and SQUARE.
 * @param calculate_edge_distance When false, `fade_edge_distance` is left at
 *        NO_EDGE_DISTANCE and the inverse-trig calls that compute it are
 *        skipped.
 * @return Plane coordinates in elliptic-integral units. The southern fold
 *         reflects about +/-PEIRCE_K and strips repeat every 4 * PEIRCE_K.
 * @details A strip layout glues only the pair of equator quarters its
 * reflection holds fixed; the other pair tears, so HORIZONTAL and VERTICAL carry CUT
 * alongside GLUED and measure the torn side's distance to the equator.
 */
HS_O3_FN inline ProjectionKernelResult
peirce_projection(const math::Vector &v, float central_meridian,
                  PeirceLayout layout, float scroll,
                  bool calculate_edge_distance = true) {
  const bool folded_layout =
      layout == PeirceLayout::DIAMOND || layout == PeirceLayout::SQUARE;
  const bool strip_layout =
      layout == PeirceLayout::HORIZONTAL || layout == PeirceLayout::VERTICAL;
  HS_AUDIT_CHECK(folded_layout || strip_layout,
                 "Peirce projection: invalid layout");
  const float longitude = peirce_sector_longitude(v, central_meridian);
  const float sl = sinf(longitude);
  const float cl = cosf(longitude);
  const float y = hs::clamp(v.y, -1.0f, 1.0f);
  const float cp = sqrtf(fmaxf(0.0f, 1.0f - y * y));
  const float cos_a =
      hs::clamp(cp * (sl + cl) * PEIRCE_INV_SQRT_TWO, -1.0f, 1.0f);
  const float cos_b =
      hs::clamp(cp * (sl - cl) * PEIRCE_INV_SQRT_TWO, -1.0f, 1.0f);
  const auto [cos_sum, cos_difference] = peirce_cosines(cos_a, cos_b);
  float m = asinf(sqrtf(fmaxf(0.0f, 1.0f + fminf(0.0f, cos_sum))));
  float n = asinf(sqrtf(fabsf(1.0f - fmaxf(0.0f, cos_difference))));
  if (fabsf(y) < PEIRCE_EQUATOR_PRECISION_BAND) {
    // Rationalize the cancelling angle terms and retain both amplitude legs.
    const float y_sq = y * y;
    const float product = cos_a * cos_b;
    const float stable_sine =
        sqrtf((y_sq + cos_a * cos_a) * (y_sq + cos_b * cos_b));
    const float sum = product > 0.0f ? -y_sq / (stable_sine + product)
                                     : product - stable_sine;
    const float difference =
        product < 0.0f ? y_sq / (stable_sine - product) : product + stable_sine;
    const float m_complement = hs::clamp(-sum, 0.0f, 1.0f);
    const float n_complement = hs::clamp(difference, 0.0f, 1.0f);
    m = atan2f(sqrtf(1.0f - m_complement), sqrtf(m_complement));
    n = atan2f(sqrtf(1.0f - n_complement), sqrtf(n_complement));
  }
  if (sl < 0.0f)
    m = -m;
  if (cl > 0.0f)
    n = -n;
  float x = peirce_elliptic_integral(m);
  float projected_y = peirce_elliptic_integral(n);
  uint8_t region = 0;
  uint8_t flags = 0;
  if (v.y < 0.0f) {
    flags = 1;
    region = peirce_sector(longitude);
    if (folded_layout)
      peirce_fold_south(region, x, projected_y);
  }
  if (layout == PeirceLayout::SQUARE) {
    peirce_rotate_square(x, projected_y);
  } else if (layout == PeirceLayout::HORIZONTAL) {
    if (v.y < 0.0f)
      x = PEIRCE_SHIFT - x;
    x -= PEIRCE_K;
    x += scroll * 2.0f * PEIRCE_SHIFT;
    x = math::wrap_positive(x + PEIRCE_SHIFT, 2.0f * PEIRCE_SHIFT) -
        PEIRCE_SHIFT;
  } else if (layout == PeirceLayout::VERTICAL) {
    if (v.y < 0.0f)
      projected_y = PEIRCE_SHIFT - projected_y;
    projected_y -= PEIRCE_K;
    projected_y += scroll * 2.0f * PEIRCE_SHIFT;
    projected_y =
        math::wrap_positive(projected_y + PEIRCE_SHIFT, 2.0f * PEIRCE_SHIFT) -
        PEIRCE_SHIFT;
  }
  const float rotated_x = cp * cl;
  const float rotated_z = cp * sl;
  float edge = NO_EDGE_DISTANCE;
  uint8_t boundary = 0;
  if (calculate_edge_distance) {
    boundary = projection_boundary(ProjectionBoundary::SINGULAR);
    // The four singularities are the poles of the two diagonal axes cos_a and
    // cos_b measure from, so the nearest sits at acos of the larger magnitude.
    edge = acosf(hs::clamp(fmaxf(fabsf(cos_a), fabsf(cos_b)), 0.0f, 1.0f));
    if (v.y < 0.0f && folded_layout) {
      const float fold_sine =
          cp * fabsf(fabsf(sl) - fabsf(cl)) * PEIRCE_INV_SQRT_TWO;
      edge = fminf(edge, asinf(hs::clamp(fold_sine, 0.0f, 1.0f)));
    }
    // HORIZONTAL reflects in x: the |sin| >= |cos| equator quarters stay glued.
    // VERTICAL reflects in y and tears the complementary pair.
    const bool torn = layout == PeirceLayout::HORIZONTAL ? fabsf(cl) > fabsf(sl)
                      : layout == PeirceLayout::VERTICAL ? fabsf(sl) > fabsf(cl)
                                                         : false;
    if (torn) {
      const float equator = asinf(fabsf(y));
      if (equator < edge) {
        edge = equator;
        boundary = projection_boundary(ProjectionBoundary::CUT);
      }
    }
  }
  uint8_t edge_class = fabsf(rotated_x) >= fabsf(rotated_z)
                           ? static_cast<uint8_t>(rotated_x < 0.0f)
                           : static_cast<uint8_t>(2 + (rotated_z < 0.0f));
  if (layout == PeirceLayout::HORIZONTAL)
    edge_class = 4;
  else if (layout == PeirceLayout::VERTICAL)
    edge_class = 5;
  uint8_t traits = PEIRCE_FOLDED_TRAITS;
  if (strip_layout)
    traits =
        static_cast<uint8_t>(traits | projection_traits(ProjectionTrait::CUT));
  return {.coords = math::Complex(x, projected_y),
          .region_id = region,
          .component_id = 0,
          .boundary_flags = boundary,
          .fade_edge_distance = edge,
          .flags = flags,
          .traits = traits,
          .edge_class = edge_class};
}

/**
 * @brief Fast square-layout Peirce projection at central meridian 0.
 * @param v Unit direction on the sphere.
 * @return Square-layout coordinates and seam metadata with approximate angular
 *         terms.
 */
HS_O3_FN inline ProjectionKernelResult
peirce_projection_fast_square(const math::Vector &v) {
  // Equatorial inverse-trig endpoints amplify rotation rounding.
  if (fabsf(v.y) < PEIRCE_EQUATOR_PRECISION_BAND)
    return peirce_projection(v, 0.0f, PeirceLayout::SQUARE, 0.0f);
  const float horizontal_sq = v.x * v.x + v.z * v.z;
  const float diagonal_delta = fabsf(v.x) - fabsf(v.z);
  // Longitude rounding near a snapped seam affects both sheet and edge.
  if (horizontal_sq < 1e-12f ||
      diagonal_delta * diagonal_delta <= horizontal_sq * 2e-11f)
    return peirce_projection(v, 0.0f, PeirceLayout::SQUARE, 0.0f);
  const float cos_a = hs::clamp((v.z + v.x) * PEIRCE_INV_SQRT_TWO, -1.0f, 1.0f);
  const float cos_b = hs::clamp((v.z - v.x) * PEIRCE_INV_SQRT_TWO, -1.0f, 1.0f);
  const auto [cos_sum, cos_difference] = peirce_cosines(cos_a, cos_b);
  float m = 0.5f * math::PI_F -
            math::fast_acos(sqrtf(fmaxf(0.0f, 1.0f + fminf(0.0f, cos_sum))));
  float n = 0.5f * math::PI_F -
            math::fast_acos(sqrtf(fabsf(1.0f - fmaxf(0.0f, cos_difference))));
  if (v.z < 0.0f)
    m = -m;
  if (v.x > 0.0f)
    n = -n;
  uint8_t sector;
  uint8_t edge_class;
  if (diagonal_delta > 0.0f) {
    sector = v.x < 0.0f ? 1 : 3;
    edge_class = v.x < 0.0f ? 1 : 0;
  } else {
    sector = v.z < 0.0f ? 2 : 4;
    edge_class = v.z < 0.0f ? 3 : 2;
  }
  float x = peirce_elliptic_integral(m);
  float projected_y = peirce_elliptic_integral(n);
  uint8_t region = 0;
  uint8_t flags = 0;
  if (v.y < 0.0f) {
    flags = 1;
    region = sector;
    peirce_fold_south(sector, x, projected_y);
  }
  peirce_rotate_square(x, projected_y);
  float edge = math::fast_acos(fmaxf(fabsf(cos_a), fabsf(cos_b)));
  if (v.y < 0.0f) {
    const float fold_sine =
        fabsf(fabsf(v.z) - fabsf(v.x)) * PEIRCE_INV_SQRT_TWO;
    edge = fminf(edge, 0.5f * math::PI_F - math::fast_acos(fold_sine));
  }
  if (fabsf(v.y) >= 1.0f)
    edge_class = 0;
  return {.coords = math::Complex(x, projected_y),
          .region_id = region,
          .component_id = 0,
          .boundary_flags = projection_boundary(ProjectionBoundary::SINGULAR),
          .fade_edge_distance = edge,
          .flags = flags,
          .traits = PEIRCE_FOLDED_TRAITS,
          .edge_class = edge_class};
}

/**
 * @brief A direction in the Airocean kernel's own axis convention.
 * @details PROJ's icosahedron tables are authored with z up, so the kernel
 * permutes the engine's y-up Vector into this type on entry.
 */
struct AiroceanVector {
  float x; ///< Engine x rotated by the central meridian.
  float y; ///< Engine z rotated by the central meridian.
  float z; ///< Engine y (the up axis).
};

/** @brief A point in the Airocean unfolded plane. */
struct AiroceanPoint {
  float x; ///< Horizontal net coordinate.
  float y; ///< Vertical net coordinate.
};

/**
 * @brief Vertices of the 23 spherical triangles the Airocean net unfolds.
 * @details Two icosahedron faces are subdivided so the net cuts through ocean.
 * Vertex order carries the sign convention airocean_contains tests against;
 * reversing a face's winding inverts it.
 */
inline constexpr AiroceanVector AIROCEAN_FACES[][3] = {
    {{0.4201524267f, 0.0781452494f, 0.9040825506f},
     {0.5188367303f, 0.8354203804f, 0.1813318376f},
     {0.9950094394f, -0.09134779528f, 0.04014717588f}},
    {{0.4201524267f, 0.0781452494f, 0.9040825506f},
     {-0.4146822253f, 0.6559624054f, 0.6306758079f},
     {0.5188367303f, 0.8354203804f, 0.1813318376f}},
    {{0.4201524267f, 0.0781452494f, 0.9040825506f},
     {-0.5154559599f, -0.3817168983f, 0.7672009925f},
     {-0.4146822253f, 0.6559624054f, 0.6306758079f}},
    {{0.4201524267f, 0.0781452494f, 0.9040825506f},
     {0.3557814025f, -0.8435800025f, 0.4022342266f},
     {-0.5154559599f, -0.3817168983f, 0.7672009925f}},
    {{0.4201524267f, 0.0781452494f, 0.9040825506f},
     {0.9950094394f, -0.09134779528f, 0.04014717588f},
     {0.3557814025f, -0.8435800025f, 0.4022342266f}},
    {{0.9950094394f, -0.09134779528f, 0.04014717588f},
     {0.5188367303f, 0.8354203804f, 0.1813318376f},
     {0.5154559599f, 0.3817168983f, -0.7672009925f}},
    {{0.5154559599f, 0.3817168983f, -0.7672009925f},
     {0.5188367303f, 0.8354203804f, 0.1813318376f},
     {-0.3557814025f, 0.8435800025f, -0.4022342266f}},
    {{-0.3557814025f, 0.8435800025f, -0.4022342266f},
     {0.5188367303f, 0.8354203804f, 0.1813318376f},
     {-0.4146822253f, 0.6559624054f, 0.6306758079f}},
    {{-0.5154559599f, -0.3817168983f, 0.7672009925f},
     {-0.9950094394f, 0.09134779528f, -0.04014717588f},
     {-0.4146822253f, 0.6559624054f, 0.6306758079f}},
    {{-0.5154559599f, -0.3817168983f, 0.7672009925f},
     {-0.5188367303f, -0.8354203804f, -0.1813318376f},
     {-0.9950094394f, 0.09134779528f, -0.04014717588f}},
    {{-0.5154559599f, -0.3817168983f, 0.7672009925f},
     {0.3557814025f, -0.8435800025f, 0.4022342266f},
     {-0.5188367303f, -0.8354203804f, -0.1813318376f}},
    {{-0.5188367303f, -0.8354203804f, -0.1813318376f},
     {0.3557814025f, -0.8435800025f, 0.4022342266f},
     {0.4146822253f, -0.6559624054f, -0.6306758079f}},
    {{0.4146822253f, -0.6559624054f, -0.6306758079f},
     {0.3557814025f, -0.8435800025f, 0.4022342266f},
     {0.9950094394f, -0.09134779528f, 0.04014717588f}},
    {{0.5154559599f, 0.3817168983f, -0.7672009925f},
     {0.4146822253f, -0.6559624054f, -0.6306758079f},
     {0.9950094394f, -0.09134779528f, 0.04014717588f}},
    {{-0.4201524267f, -0.0781452494f, -0.9040825506f},
     {-0.3557814025f, 0.8435800025f, -0.4022342266f},
     {-0.9950094394f, 0.09134779528f, -0.04014717588f}},
    {{-0.4201524267f, -0.0781452494f, -0.9040825506f},
     {-0.9950094394f, 0.09134779528f, -0.04014717588f},
     {-0.5188367303f, -0.8354203804f, -0.1813318376f}},
    {{-0.4201524267f, -0.0781452494f, -0.9040825506f},
     {-0.5188367303f, -0.8354203804f, -0.1813318376f},
     {0.4146822253f, -0.6559624054f, -0.6306758079f}},
    {{-0.4201524267f, -0.0781452494f, -0.9040825506f},
     {0.4146822253f, -0.6559624054f, -0.6306758079f},
     {0.5154559599f, 0.3817168983f, -0.7672009925f}},
    {{-0.3557814025f, 0.8435800025f, -0.4022342266f},
     {-0.3879669146f, 0.3827173765f, -0.6531583886f},
     {0.5154559599f, 0.3817168983f, -0.7672009925f}},
    {{-0.4201524267f, -0.0781452494f, -0.9040825506f},
     {0.5154559599f, 0.3817168983f, -0.7672009925f},
     {-0.3879669146f, 0.3827173765f, -0.6531583886f}},
    {{-0.9950094394f, 0.09134779528f, -0.04014717588f},
     {-0.3557814025f, 0.8435800025f, -0.4022342266f},
     {-0.5884910224f, 0.5302967344f, 0.0627648018f}},
    {{-0.3557814025f, 0.8435800025f, -0.4022342266f},
     {-0.4146822253f, 0.6559624054f, 0.6306758079f},
     {-0.5884910224f, 0.5302967344f, 0.0627648018f}},
    {{-0.9950094394f, 0.09134779528f, -0.04014717588f},
     {-0.5884910224f, 0.5302967344f, 0.0627648018f},
     {-0.4146822253f, 0.6559624054f, 0.6306758079f}}};

/// Face count of the Airocean net.
inline constexpr size_t AIROCEAN_FACE_COUNT = std::size(AIROCEAN_FACES);
static_assert(AIROCEAN_FACE_COUNT <= UINT8_MAX);

/**
 * @brief Cross product in the Airocean axis convention.
 * @param a Left operand.
 * @param b Right operand.
 * @return a x b.
 */
constexpr AiroceanVector airocean_cross(const AiroceanVector &a,
                                        const AiroceanVector &b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

/** @brief Unnormalized edge normals of each `AIROCEAN_FACES` face. */
struct AiroceanEdgeNormals {
  /// values[face][i]: normal of the edge opposite vertex i of that face.
  AiroceanVector values[AIROCEAN_FACE_COUNT][3]{};

  /// Computes the edge normals from the icosahedron's oriented faces.
  constexpr AiroceanEdgeNormals() {
    for (size_t face = 0; face < AIROCEAN_FACE_COUNT; ++face) {
      values[face][0] =
          airocean_cross(AIROCEAN_FACES[face][1], AIROCEAN_FACES[face][2]);
      values[face][1] =
          airocean_cross(AIROCEAN_FACES[face][2], AIROCEAN_FACES[face][0]);
      values[face][2] =
          airocean_cross(AIROCEAN_FACES[face][0], AIROCEAN_FACES[face][1]);
    }
  }
};

/// Edge normals of `AIROCEAN_FACES`, computed at compile time.
inline constexpr AiroceanEdgeNormals AIROCEAN_EDGE_NORMALS{};
/// Half-space slack of airocean_contains(); admits points on shared edges.
inline constexpr float AIROCEAN_CONTAINS_EPS = 1e-7f;
/** Floor on the gnomonic ray's plane component. */
inline constexpr float AIROCEAN_RAY_EPS = 1e-6f;
/**
 * @brief Each face's vertex centroid, unnormalized.
 * @details Supplies the plane offset the gnomonic ray is scaled onto.
 */
inline constexpr AiroceanVector AIROCEAN_CENTERS[] = {
    {0.6446661988f, 0.2740726115f, 0.375187188f},
    {0.1747689772f, 0.5231760117f, 0.5720300654f},
    {-0.1699952529f, 0.1174635855f, 0.7673197837f},
    {0.08682595643f, -0.3823838838f, 0.6911725899f},
    {0.5903144229f, -0.2855941828f, 0.4488213177f},
    {0.6764340432f, 0.3752631611f, -0.1819073264f},
    {0.2261704292f, 0.6869057604f, -0.3293677939f},
    {-0.08387563251f, 0.7783209294f, 0.1365911396f},
    {-0.6417158749f, 0.1218644341f, 0.4525765415f},
    {-0.6764340432f, -0.3752631611f, 0.1819073264f},
    {-0.2261704292f, -0.6869057604f, 0.3293677939f},
    {0.08387563251f, -0.7783209294f, -0.1365911396f},
    {0.5884910224f, -0.5302967344f, -0.0627648018f},
    {0.6417158749f, -0.1218644341f, -0.4525765415f},
    {-0.5903144229f, 0.2855941828f, -0.4488213177f},
    {-0.6446661988f, -0.2740726115f, -0.375187188f},
    {-0.1747689772f, -0.5231760117f, -0.5720300654f},
    {0.1699952529f, -0.1174635855f, -0.7673197837f},
    {-0.0760974524f, 0.5360047591f, -0.6075312026f},
    {-0.09755446046f, 0.2287630085f, -0.7748139772f},
    {-0.6464272881f, 0.4884081774f, -0.1265388669f},
    {-0.4529848834f, 0.6766130474f, 0.09706879436f},
    {-0.6660608957f, 0.4258689784f, 0.2177644779f}};
/**
 * @brief Each face's unit plane normal; coplanar sub-triangles repeat a row.
 */
inline constexpr AiroceanVector AIROCEAN_NORMALS[] = {
    {0.8112534709f, 0.3448953238f, 0.4721387736f},
    {0.2199307791f, 0.658369178f, 0.7198475379f},
    {-0.2139234835f, 0.147817183f, 0.9656017935f},
    {0.1092625279f, -0.4811951573f, 0.8697775121f},
    {0.7428567302f, -0.3593941678f, 0.5648005937f},
    {0.8512303986f, 0.4722343789f, -0.2289137389f},
    {0.284614807f, 0.8644080973f, -0.4144792552f},
    {-0.105549815f, 0.9794457296f, 0.171887461f},
    {-0.807540758f, 0.1533552486f, 0.5695261995f},
    {-0.8512303986f, -0.4722343789f, 0.2289137389f},
    {-0.284614807f, -0.8644080973f, 0.4144792552f},
    {0.105549815f, -0.9794457296f, -0.171887461f},
    {0.7405621474f, -0.6673299565f, -0.07898376463f},
    {0.807540758f, -0.1533552486f, -0.5695261995f},
    {-0.7428567302f, 0.3593941678f, -0.5648005937f},
    {-0.8112534709f, -0.3448953238f, -0.4721387736f},
    {-0.2199307791f, -0.658369178f, -0.7198475379f},
    {0.2139234835f, -0.147817183f, -0.9656017935f},
    {-0.1092625279f, 0.4811951573f, -0.8697775121f},
    {-0.1092625279f, 0.4811951573f, -0.8697775121f},
    {-0.7405621474f, 0.6673299565f, 0.07898376463f},
    {-0.7405621474f, 0.6673299565f, 0.07898376463f},
    {-0.7405621474f, 0.6673299565f, 0.07898376463f}};

/** @brief Distance of each face's plane along its unit normal. */
inline constexpr auto AIROCEAN_PLANE_OFFSETS = [] {
  static_assert(std::size(AIROCEAN_CENTERS) == AIROCEAN_FACE_COUNT);
  static_assert(std::size(AIROCEAN_NORMALS) == AIROCEAN_FACE_COUNT);
  std::array<float, AIROCEAN_FACE_COUNT> offsets{};
  for (size_t face = 0; face < offsets.size(); ++face) {
    const AiroceanVector &center = AIROCEAN_CENTERS[face];
    const AiroceanVector &normal = AIROCEAN_NORMALS[face];
    offsets[face] =
        center.x * normal.x + center.y * normal.y + center.z * normal.z;
  }
  return offsets;
}();

/**
 * @brief Each face's vertices once unfolded into the plane, in AIROCEAN_FACES
 *        vertex order.
 * @details Two faces that share a glued edge carry bit-identical endpoints for it,
 * so edges match by coordinate equality rather than by tolerance.
 */
inline constexpr AiroceanPoint AIROCEAN_PLANAR_FACES[][3] = {
    {{1.821185995f, 3.154386673f},
     {1.821185995f, 4.205848897f},
     {2.731778992f, 3.680117785f}},
    {{1.821185995f, 3.154386673f},
     {0.9105929973f, 3.680117785f},
     {1.821185995f, 4.205848897f}},
    {{1.821185995f, 3.154386673f},
     {0.9105929973f, 2.628655561f},
     {0.9105929973f, 3.680117785f}},
    {{1.821185995f, 3.154386673f},
     {1.821185995f, 2.102924448f},
     {0.9105929973f, 2.628655561f}},
    {{1.821185995f, 3.154386673f},
     {2.731778992f, 3.680117785f},
     {2.731778992f, 2.628655561f}},
    {{2.731778992f, 3.680117785f},
     {1.821185995f, 4.205848897f},
     {2.731778992f, 4.731580009f}},
    {{1.821185995f, 5.257311121f},
     {1.821185995f, 4.205848897f},
     {0.9105929973f, 4.731580009f}},
    {{0.9105929973f, 4.731580009f},
     {1.821185995f, 4.205848897f},
     {0.9105929973f, 3.680117785f}},
    {{0.9105929973f, 2.628655561f},
     {0.0f, 3.154386673f},
     {0.9105929973f, 3.680117785f}},
    {{0.9105929973f, 2.628655561f},
     {0.9105929973f, 1.577193336f},
     {0.0f, 2.102924448f}},
    {{0.9105929973f, 2.628655561f},
     {1.821185995f, 2.102924448f},
     {0.9105929973f, 1.577193336f}},
    {{0.9105929973f, 1.577193336f},
     {1.821185995f, 2.102924448f},
     {1.821185995f, 1.051462224f}},
    {{1.821185995f, 1.051462224f},
     {1.821185995f, 2.102924448f},
     {2.731778992f, 1.577193336f}},
    {{1.821185995f, 0.0f},
     {1.821185995f, 1.051462224f},
     {2.731778992f, 0.5257311121f}},
    {{0.0f, 5.257311121f}, {0.9105929973f, 4.731580009f}, {0.0f, 4.205848897f}},
    {{0.0f, 1.051462224f}, {0.0f, 2.102924448f}, {0.9105929973f, 1.577193336f}},
    {{0.9105929973f, 0.5257311121f},
     {0.9105929973f, 1.577193336f},
     {1.821185995f, 1.051462224f}},
    {{0.9105929973f, 0.5257311121f},
     {1.821185995f, 1.051462224f},
     {1.821185995f, 0.0f}},
    {{0.9105929973f, 4.731580009f},
     {0.4552964987f, 4.994445565f},
     {0.9105929973f, 5.783042233f}},
    {{0.9105929973f, 0.5257311121f},
     {1.821185995f, 0.0f},
     {0.9105929973f, 0.0f}},
    {{0.0f, 4.205848897f},
     {0.9105929973f, 4.731580009f},
     {0.6070619982f, 4.205848897f}},
    {{0.9105929973f, 4.731580009f},
     {0.9105929973f, 3.680117785f},
     {0.6070619982f, 4.205848897f}},
    {{0.0f, 3.154386673f},
     {0.3035309991f, 3.680117785f},
     {0.9105929973f, 3.680117785f}}};
/**
 * @brief Per-face affine map from the gnomonic point on the face plane to the
 *        unfolded plane.
 * @details Row `r` holds `{ax, ay, az, b}`, evaluated as
 * `out[r] = ax*q.x + ay*q.y + az*q.z + b`.
 */
inline constexpr float AIROCEAN_TRANSFORMS[][2][4] = {
    {{0.5771127853f, -0.6019490725f, -0.5519041105f, 2.124716994f},
     {0.09385435001f, 0.7202114479f, -0.6873767753f, 3.680117785f}},
    {{0.9709901201f, -0.2187361325f, -0.09660585362f, 1.517654996f},
     {0.09385435001f, 0.7202114479f, -0.6873767753f, 3.680117785f}},
    {{0.9721374115f, -0.06476823822f, 0.2252863255f, 1.214123996f},
     {0.09584151699f, 0.9868916636f, -0.1298431665f, 3.154386673f}},
    {{0.9921258754f, -0.001098710673f, -0.1252399307f, 1.517654996f},
     {0.061220482f, 0.876612807f, 0.4772861187f, 2.628655561f}},
    {{0.280304148f, -0.5991800397f, -0.7499419075f, 2.428247993f},
     {0.6079419899f, 0.7154153424f, -0.3443652491f, 3.154386673f}},
    {{0.2596066191f, -0.7580069591f, -0.5983559587f, 2.428247993f},
     {-0.4560824616f, 0.4499112594f, -0.7678337365f, 4.205848897f}},
    {{0.9586365701f, -0.2580860646f, 0.1200312867f, 1.517654996f},
     {-0.003215303703f, -0.4314976531f, -0.902108329f, 4.731580009f}},
    {{0.9928349404f, 0.09405868119f, 0.07370037669f, 1.214123996f},
     {0.05601801133f, 0.1784349382f, -0.9823558191f, 4.205848897f}},
    {{0.5819727896f, 0.05026939416f, 0.8116530418f, 0.6070619982f},
     {0.09584151699f, 0.9868916636f, -0.1298431665f, 3.154386673f}},
    {{0.5247823075f, -0.7686380597f, 0.3657855423f, 0.6070619982f},
     {0.003215303703f, 0.4314976531f, 0.902108329f, 2.102924448f}},
    {{0.9586365701f, -0.2580860646f, 0.1200312867f, 1.214123996f},
     {0.003215303703f, 0.4314976531f, 0.902108329f, 2.102924448f}},
    {{0.9928349404f, 0.09405868119f, 0.07370037669f, 1.517654996f},
     {-0.05601801133f, -0.1784349382f, 0.9823558191f, 1.577193336f}},
    {{0.6696489291f, 0.7230710214f, 0.1695246581f, 2.124716994f},
     {-0.05601801133f, -0.1784349382f, 0.9823558191f, 1.577193336f}},
    {{0.5819727896f, 0.05026939416f, 0.8116530418f, 2.124716994f},
     {-0.09584151699f, -0.9868916636f, 0.1298431665f, 0.5257311121f}},
    {{0.3863411333f, 0.9191578806f, 0.07674189989f, 0.3035309991f},
     {0.5467215079f, -0.1611974646f, -0.8216513678f, 4.731580009f}},
    {{0.2072761413f, -0.9246959463f, 0.3193336941f, 0.3035309991f},
     {-0.5467215079f, 0.1611974646f, 0.8216513678f, 1.577193336f}},
    {{0.9709901201f, -0.2187361325f, -0.09660585362f, 1.214123996f},
     {-0.09385435001f, -0.7202114479f, 0.6873767753f, 1.051462224f}},
    {{0.9721374115f, -0.06476823822f, 0.2252863255f, 1.517654996f},
     {-0.09584151699f, -0.9868916636f, 0.1298431665f, 0.5257311121f}},
    {{0.5490814303f, 0.7586196048f, 0.3507219383f, 0.6070619982f},
     {0.8285959708f, -0.4392579149f, -0.347104021f, 5.257311121f}},
    {{0.9921258754f, -0.001098710673f, -0.1252399307f, 1.214123996f},
     {-0.061220482f, -0.876612807f, -0.4772861187f, 0.0f}},
    {{0.6696489291f, 0.7230710214f, 0.1695246581f, 0.6070619982f},
     {0.05601801133f, 0.1784349382f, -0.9823558191f, 4.205848897f}},
    {{0.6696489291f, 0.7230710214f, 0.1695246581f, 0.6070619982f},
     {0.05601801133f, 0.1784349382f, -0.9823558191f, 4.205848897f}},
    {{0.2863114437f, 0.2070063213f, 0.9355074239f, 0.3035309991f},
     {0.6079419899f, 0.7154153424f, -0.3443652491f, 3.680117785f}}};

/** @brief Extent of the unfolded net along its second axis, the axis the
 *         quarter-turn layout reflects about. */
inline constexpr float AIROCEAN_NET_HEIGHT = 5.78304223331047f;

/**
 * @brief The net's torn edges as parallel (face, edge) arrays.
 * @details Authoring form of AIROCEAN_CUT_MASKS, one half-edge per index.
 */
inline constexpr uint8_t AIROCEAN_CUT_FACES[] = {
    3,  4,  4,  5,  5,  6,  6,  8,  9,  12, 12, 13, 13,
    14, 14, 15, 15, 16, 18, 18, 19, 19, 20, 21, 22, 22};
/** @brief Edge index within the face at the same position in
 *         AIROCEAN_CUT_FACES. */
inline constexpr uint8_t AIROCEAN_CUT_EDGES[] = {0, 1, 2, 1, 2, 0, 2, 0, 2,
                                                 1, 2, 1, 2, 0, 2, 0, 2, 0,
                                                 1, 2, 1, 2, 2, 1, 0, 1};

static_assert(std::size(AIROCEAN_CUT_FACES) == std::size(AIROCEAN_CUT_EDGES));
static_assert([] {
  for (size_t i = 0; i < std::size(AIROCEAN_CUT_FACES); ++i) {
    if (AIROCEAN_CUT_FACES[i] >= AIROCEAN_FACE_COUNT ||
        AIROCEAN_CUT_EDGES[i] >= 3)
      return false;
  }
  return true;
}());

/** @brief Per face, a bit per edge index set when that edge is torn. */
inline constexpr auto AIROCEAN_CUT_MASKS = [] {
  std::array<uint8_t, AIROCEAN_FACE_COUNT> masks{};
  for (size_t i = 0; i < std::size(AIROCEAN_CUT_FACES); ++i)
    masks[AIROCEAN_CUT_FACES[i]] |= 1u << AIROCEAN_CUT_EDGES[i];
  return masks;
}();

/** @brief Face carrying the split Airocean edge. */
inline constexpr uint8_t AIROCEAN_SPLIT_FACE = 14;
/** @brief Split edge within its face. */
inline constexpr uint8_t AIROCEAN_SPLIT_EDGE = 0;
/** @brief Face glued to the second half of the split edge. */
inline constexpr uint8_t AIROCEAN_SPLIT_PARTNER = 18;
/** @brief Glued edge within the partner face. */
inline constexpr uint8_t AIROCEAN_SPLIT_PARTNER_EDGE = 0;
/** @brief Partner vertex at the split midpoint. */
inline constexpr uint8_t AIROCEAN_SPLIT_PARTNER_VERTEX = 1;
static_assert([] {
  const auto &a =
      AIROCEAN_PLANAR_FACES[AIROCEAN_SPLIT_FACE][AIROCEAN_SPLIT_EDGE];
  const auto &b =
      AIROCEAN_PLANAR_FACES[AIROCEAN_SPLIT_FACE][(AIROCEAN_SPLIT_EDGE + 1) % 3];
  const auto &midpoint = AIROCEAN_PLANAR_FACES[AIROCEAN_SPLIT_PARTNER]
                                              [AIROCEAN_SPLIT_PARTNER_VERTEX];
  const float dx = midpoint.x - (a.x + b.x) * 0.5f;
  const float dy = midpoint.y - (a.y + b.y) * 0.5f;
  return (AIROCEAN_CUT_MASKS[AIROCEAN_SPLIT_PARTNER] &
          (1u << AIROCEAN_SPLIT_PARTNER_EDGE)) == 0 &&
         (dx < 0 ? -dx : dx) <= 1e-6f && (dy < 0 ? -dy : dy) <= 1e-6f;
}());

/**
 * @brief Per (face, edge), the identity of that unfolded planar edge.
 * @details The identity is `canonical_face * 3 + canonical_edge`, where the
 * canonical half-edge is the lowest-numbered face carrying the same planar
 * segment, so both halves of a glued seam report the same value.
 */
inline constexpr uint8_t AIROCEAN_EDGE_IDENTITIES[][3] = {
    {0, 1, 2},    {3, 4, 0},    {6, 7, 3},    {9, 10, 6},   {2, 13, 14},
    {1, 16, 17},  {18, 19, 20}, {19, 4, 23},  {24, 25, 7},  {27, 28, 29},
    {10, 31, 27}, {31, 34, 35}, {34, 37, 38}, {39, 40, 41}, {42, 43, 44},
    {45, 28, 47}, {48, 35, 50}, {50, 39, 53}, {54, 55, 56}, {53, 58, 59},
    {43, 61, 62}, {23, 64, 61}, {66, 67, 25}};
static_assert(std::size(AIROCEAN_PLANAR_FACES) == AIROCEAN_FACE_COUNT);
static_assert(std::size(AIROCEAN_TRANSFORMS) == AIROCEAN_FACE_COUNT);
static_assert(std::size(AIROCEAN_EDGE_IDENTITIES) == AIROCEAN_FACE_COUNT);

/**
 * @brief Reports whether a face's edge is torn rather than glued.
 * @param face Face index in [0, AIROCEAN_FACE_COUNT).
 * @param edge Edge index in [0, 3).
 * @return True when the net tears along that edge.
 */
inline bool airocean_edge_is_cut(uint8_t face, uint8_t edge) {
  return (AIROCEAN_CUT_MASKS[face] & (1U << edge)) != 0;
}

/**
 * @brief Shared identity of a face's edge.
 * @param face Face index in [0, AIROCEAN_FACE_COUNT).
 * @param edge Edge index in [0, 3).
 * @return The identity shared by both halves of a glued seam.
 */
inline uint8_t airocean_edge_identity(uint8_t face, uint8_t edge) {
  return AIROCEAN_EDGE_IDENTITIES[face][edge];
}

/**
 * @brief Half-space determinant of a direction against one face edge.
 * @param p Direction; need not be normalized.
 * @param face Face index in [0, AIROCEAN_FACE_COUNT).
 * @param opposite_vertex Vertex index in [0, 3) opposite the tested edge.
 * @return Dot of `p` with the edge normal; <= 0 on the face's side.
 */
inline float airocean_edge_halfspace(const AiroceanVector &p, uint8_t face,
                                     uint8_t opposite_vertex) {
  const AiroceanVector &normal =
      AIROCEAN_EDGE_NORMALS.values[face][opposite_vertex];
  return p.x * normal.x + p.y * normal.y + p.z * normal.z;
}

/**
 * @brief Tests a direction against a spherical triangle.
 * @param p Direction to test; need not be normalized.
 * @param face Face index in [0, AIROCEAN_FACE_COUNT).
 * @return True when all half-space determinants are within
 *         AIROCEAN_CONTAINS_EPS of the triangle's cone.
 */
inline bool airocean_contains(const AiroceanVector &p, uint8_t face) {
  return airocean_edge_halfspace(p, face, 0) <= AIROCEAN_CONTAINS_EPS &&
         airocean_edge_halfspace(p, face, 1) <= AIROCEAN_CONTAINS_EPS &&
         airocean_edge_halfspace(p, face, 2) <= AIROCEAN_CONTAINS_EPS;
}

/**
 * @brief How far outside a spherical triangle a direction falls.
 * @param p Direction to test; need not be normalized.
 * @param face Face index in [0, AIROCEAN_FACE_COUNT).
 * @return Largest positive half-space determinant, or 0 if none is positive.
 */
inline float airocean_outside_score(const AiroceanVector &p, uint8_t face) {
  return fmaxf(0.0f, fmaxf(airocean_edge_halfspace(p, face, 0),
                           fmaxf(airocean_edge_halfspace(p, face, 1),
                                 airocean_edge_halfspace(p, face, 2))));
}

/**
 * @brief Squared distance from a point to a segment.
 * @param p Query point.
 * @param a Segment start.
 * @param b Segment end; equal to `a` degenerates to the point distance.
 * @return The squared distance, in the unfolded plane's units.
 */
constexpr float point_segment_distance_squared(const AiroceanPoint &p,
                                               const AiroceanPoint &a,
                                               const AiroceanPoint &b) {
  const float dx = b.x - a.x;
  const float dy = b.y - a.y;
  const float denom = dx * dx + dy * dy;
  const float t = denom == 0.0f
                      ? 0.0f
                      : hs::clamp(((p.x - a.x) * dx + (p.y - a.y) * dy) / denom,
                                  0.0f, 1.0f);
  const float ex = p.x - (a.x + t * dx);
  const float ey = p.y - (a.y + t * dy);
  return ex * ex + ey * ey;
}

/**
 * @brief Distance from a point to a segment.
 * @param p Query point.
 * @param a Segment start.
 * @param b Segment end.
 * @return The distance, in the unfolded plane's units.
 */
inline float point_segment_distance(const AiroceanPoint &p,
                                    const AiroceanPoint &a,
                                    const AiroceanPoint &b) {
  return sqrtf(point_segment_distance_squared(p, a, b));
}

/** @brief Torn segments of the unfolded net, clipped at the split vertex. */
inline constexpr auto AIROCEAN_CUT_SEGMENTS = [] {
  std::array<std::array<AiroceanPoint, 2>, std::size(AIROCEAN_CUT_FACES)>
      cuts{};
  for (size_t i = 0; i < cuts.size(); ++i) {
    const auto face = AIROCEAN_CUT_FACES[i];
    const auto edge = AIROCEAN_CUT_EDGES[i];
    cuts[i][0] = AIROCEAN_PLANAR_FACES[face][edge];
    cuts[i][1] = face == AIROCEAN_SPLIT_FACE && edge == AIROCEAN_SPLIT_EDGE
                     ? AIROCEAN_PLANAR_FACES[AIROCEAN_SPLIT_PARTNER]
                                            [AIROCEAN_SPLIT_PARTNER_VERTEX]
                     : AIROCEAN_PLANAR_FACES[face][(edge + 1) % 3];
  }
  return cuts;
}();

static_assert([] {
  for (const auto &face : AIROCEAN_PLANAR_FACES)
    for (const auto &v : face)
      if (std::none_of(AIROCEAN_CUT_SEGMENTS.begin(),
                       AIROCEAN_CUT_SEGMENTS.end(), [&](const auto &cut) {
                         return v.x == cut[0].x && v.y == cut[0].y;
                       }))
        return false;
  return true;
}());

/**
 * @brief Per face, torn segments that can contribute to the fade distance.
 * @details Each corner lies on a cut. The region closer to that corner
 * than to a segment is convex. Testing the corner, adjacent edge midpoints
 * and centroid covers its entire quadrilateral.
 */
inline constexpr auto AIROCEAN_FADE_MASKS = [] {
  static_assert(AIROCEAN_CUT_SEGMENTS.size() <= 32);
  std::array<uint32_t, AIROCEAN_FACE_COUNT> masks{};
  for (size_t face = 0; face < AIROCEAN_FACE_COUNT; ++face) {
    const auto &triangle = AIROCEAN_PLANAR_FACES[face];
    const auto &[a, b, c] = triangle;
    const AiroceanPoint center{(a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3};
    for (size_t i = 0; i < AIROCEAN_CUT_SEGMENTS.size(); ++i) {
      const auto &[start, end] = AIROCEAN_CUT_SEGMENTS[i];
      auto competes = [&](const AiroceanPoint &p, const AiroceanPoint &corner) {
        return point_segment_distance_squared(p, start, end) <=
               point_segment_distance_squared(p, corner, corner) + 1e-5f;
      };
      for (int edge = 0; edge < 3; ++edge) {
        const auto &v = triangle[edge];
        const auto &w = triangle[(edge + 1) % 3];
        const AiroceanPoint mid{(v.x + w.x) * 0.5f, (v.y + w.y) * 0.5f};
        if (competes(v, v) || competes(center, v) || competes(mid, v) ||
            competes(mid, w)) {
          masks[face] |= 1u << i;
          break;
        }
      }
    }
  }
  return masks;
}();

/**
 * @brief Fuller Airocean (Dymaxion) projection onto the unfolded icosahedral
 *        net.
 * @param v Unit direction on the sphere.
 * @param c Cosine of the central-meridian longitude.
 * @param s Sine of the central-meridian longitude.
 * @param horizontal Rotates the finished net a quarter turn.
 * @param calculate_edge_distance When false, `fade_edge_distance` is left at
 *        NO_EDGE_DISTANCE and the per-edge cut distances are skipped.
 * @return Plane coordinates on the net, with `region_id` set to the face and
 *         `edge_class` to the nearest face edge's shared identity. Fade
 *         distance spans the whole net.
 * @details Each direction is assigned to the spherical triangle that contains
 * it, gnomonically projected onto that face's plane, then mapped by the face's
 * affine transform. Face 14's first edge is half torn and half glued, so its
 * cut distance runs to face 18's vertex and its identity switches partway
 * along.
 */
HS_O3_FN inline ProjectionKernelResult
airocean_projection(const math::Vector &v, float c, float s, bool horizontal,
                    bool calculate_edge_distance) {
  const auto rotated = rotate_to_meridian(v, c, s);
  const AiroceanVector p{rotated.x, rotated.z, rotated.y};
  uint8_t face = 0;
  for (; face < AIROCEAN_FACE_COUNT; ++face)
    if (airocean_contains(p, face))
      break;
  if (face == AIROCEAN_FACE_COUNT) {
    // A far-from-unit direction can score above the sentinel on every face.
    face = 0;
    float best_score = NO_EDGE_DISTANCE;
    for (uint8_t candidate = 0; candidate < AIROCEAN_FACE_COUNT; ++candidate) {
      const float score = airocean_outside_score(p, candidate);
      if (score < best_score) {
        best_score = score;
        face = candidate;
      }
    }
  }
  const AiroceanVector &normal = AIROCEAN_NORMALS[face];
  const float ray = p.x * normal.x + p.y * normal.y + p.z * normal.z;
  // The outside-score fallback can settle on a face the ray does not cross, so
  // floor the divisor; copysignf keys on the sign bit, so -0.0f floors negative.
  const float divisor =
      fabsf(ray) < AIROCEAN_RAY_EPS ? copysignf(AIROCEAN_RAY_EPS, ray) : ray;
  const float scale = AIROCEAN_PLANE_OFFSETS[face] / divisor;
  const AiroceanVector q{p.x * scale, p.y * scale, p.z * scale};
  const float (&transform)[2][4] = AIROCEAN_TRANSFORMS[face];
  AiroceanPoint output{transform[0][0] * q.x + transform[0][1] * q.y +
                           transform[0][2] * q.z + transform[0][3],
                       transform[1][0] * q.x + transform[1][1] * q.y +
                           transform[1][2] * q.z + transform[1][3]};
  uint8_t edge_class = 0;
  float face_edge_distance_squared = NO_EDGE_DISTANCE_SQUARED;
  for (uint8_t candidate = 0; candidate < 3; ++candidate) {
    const AiroceanPoint &a = AIROCEAN_PLANAR_FACES[face][candidate];
    const AiroceanPoint &b = AIROCEAN_PLANAR_FACES[face][(candidate + 1) % 3];
    const float distance_squared = point_segment_distance_squared(output, a, b);
    if (distance_squared < face_edge_distance_squared) {
      face_edge_distance_squared = distance_squared;
      edge_class = candidate;
    }
  }
  bool cut_edge = airocean_edge_is_cut(face, edge_class);
  uint8_t edge_identity = airocean_edge_identity(face, edge_class);
  if (face == AIROCEAN_SPLIT_FACE && edge_class == AIROCEAN_SPLIT_EDGE) {
    const AiroceanPoint &a =
        AIROCEAN_PLANAR_FACES[AIROCEAN_SPLIT_FACE][AIROCEAN_SPLIT_EDGE];
    const AiroceanPoint &b =
        AIROCEAN_PLANAR_FACES[AIROCEAN_SPLIT_FACE]
                             [(AIROCEAN_SPLIT_EDGE + 1) % 3];
    const float dx = b.x - a.x;
    const float dy = b.y - a.y;
    const float t =
        ((output.x - a.x) * dx + (output.y - a.y) * dy) / (dx * dx + dy * dy);
    cut_edge = t <= 0.5f;
    if (!cut_edge)
      edge_identity = airocean_edge_identity(AIROCEAN_SPLIT_PARTNER,
                                             AIROCEAN_SPLIT_PARTNER_EDGE);
  }
  float edge = NO_EDGE_DISTANCE;
  if (calculate_edge_distance) {
    // Every path to a cut leaves the face through one of its edges.
    float nearest =
        cut_edge ? face_edge_distance_squared : NO_EDGE_DISTANCE_SQUARED;
    if (!cut_edge)
      for (auto mask = AIROCEAN_FADE_MASKS[face]; mask; mask &= mask - 1) {
        const auto &[a, b] = AIROCEAN_CUT_SEGMENTS[std::countr_zero(mask)];
        nearest = fminf(nearest, point_segment_distance_squared(output, a, b));
      }
    edge = sqrtf(nearest);
  }
  if (horizontal)
    output = {AIROCEAN_NET_HEIGHT - output.y, output.x};
  return {.coords = math::Complex(output.x, output.y),
          .region_id = face,
          .component_id = 0,
          .boundary_flags = projection_boundary(calculate_edge_distance
                                                    ? ProjectionBoundary::CUT
                                                    : ProjectionBoundary::NONE),
          .fade_edge_distance = edge,
          .flags = 0,
          .traits = projection_traits(cut_edge ? ProjectionTrait::CUT
                                               : ProjectionTrait::GLUED),
          .edge_class = edge_identity};
}

/**
 * @brief airocean_projection() with the central meridian given as an angle.
 * @param v Unit direction on the sphere.
 * @param central_meridian Central-meridian longitude, radians.
 * @param horizontal Rotates the finished net a quarter turn.
 * @param calculate_edge_distance When false, per-edge cut distances are
 *        skipped and `fade_edge_distance` stays at NO_EDGE_DISTANCE.
 * @return Plane coordinates on the net, as airocean_projection().
 */
HS_O3_FN inline ProjectionKernelResult
airocean_projection_meridian(const math::Vector &v, float central_meridian,
                             bool horizontal,
                             bool calculate_edge_distance = true) {
  return airocean_projection(v, cosf(central_meridian), sinf(central_meridian),
                             horizontal, calculate_edge_distance);
}

} // namespace projections
