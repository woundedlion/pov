/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include "core/math/geometry.h"
#include "core/render/sdf/common.h"
#include "core/render/shapes.h"

/**
 * @file shapes.h
 * @brief The polygon, star, flower, line and polyline leaves.
 */

namespace SDF {

/** @brief Cap bounds shared by leaves.
 * @tparam Derived Leaf carrying cap; get_horizontal_intervals also reads its
 *         sign. */
template <typename Derived> struct CapBoundedLeaf {
  /** @brief Maps the cap latitude band to inclusive rows.
   * @tparam H Canvas height.
   * @return Padded row bounds. */
  template <int H> Bounds get_vertical_bounds() const {
    const auto &cap = static_cast<const Derived &>(*this).cap;
    return phi_bounds_to_rows<H>(cap.phi_min, cap.phi_max);
  }

  /** @brief Copies the leaf with bounds covering an angular sweep.
   * @param arc Largest point displacement in radians.
   * @return Leaf with expanded cap bounds. */
  Derived swept(float arc) const {
    const auto &leaf = static_cast<const Derived &>(*this);
    Derived out = leaf;
    out.cap = swept_cap(leaf.cap, arc);
    return out;
  }

  /** @brief Emits one padded bounding-cap row interval.
   * @tparam W Canvas width.
   * @tparam H Canvas height.
   * @tparam OutputIt Interval sink.
   * @param y Row index.
   * @param out Sink accepting start and end.
   * @return True for a handled row; false requests a full scan. */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    const auto &leaf = static_cast<const Derived &>(*this);
    const auto &cap = leaf.cap;
    return emit_padded_cap_row<W, H>(leaf.sign, cap.cos_radius, cap.sin_radius,
                                     cap.ny, cap.r_val, cap.alpha_angle, y,
                                     out);
  }
};

/** @brief Azimuth coordinates for a regular shape. */
struct SectorFold {
  float phase_origin;      ///< Centre of the first sector in radians.
  float sector;            ///< Sector width in radians.
  float reciprocal_sector; ///< Sectors per radian.

  /** @brief Prepares the sector coordinates.
   * @param sides Number of sectors, at least three.
   * @param phase_origin Azimuth of the first sector centre in radians.
   * @return Fold for the equally spaced sectors. */
  static SectorFold make(int sides, float phase_origin) {
    return {phase_origin, math::TWO_PI_F / sides,
            static_cast<float>(sides) / math::TWO_PI_F};
  }

  /** @brief Measures azimuth from the first sector centre.
   * @param p Unit point on the sphere.
   * @param basis Corner frame.
   * @return Unfolded azimuth in radians. */
  HS_HOT_INLINE float azimuth(const math::Vector &p,
                              const math::Basis &basis) const {
    return basis_azimuth(p, basis.u, basis.w, -phase_origin);
  }

  /** @brief Folds an azimuth into one sector.
   * @param angle Unfolded azimuth in radians.
   * @return Signed offset from the nearest sector centre in radians. */
  HS_HOT_INLINE float fold(float angle) const {
    return centered_sector_angle(angle, sector, reciprocal_sector);
  }
};

/**
 * @brief Calculates signed distance to a planar polygon.
 * @details Register semantics: the DistanceResult table (row: PlanarPolygon).
 */
struct PlanarPolygon : CapBoundedLeaf<PlanarPolygon> {
  math::Basis basis;  /**< Corner frame (v = polygon axis). */
  float circumradius; /**< Angular radius from center to vertex (radians). */
  int sides;          /**< Number of polygon sides. */
  SectorFold sectors; ///< Azimuth fold in the corner frame.
  float apothem;      /**< Precomputed inradius (radians). */
  CapBounds cap; /**< Circumscribed cap: axis projection, row band, radius. */
  float sign;    /**< +1 fills the polygon, -1 its complement. */
  static constexpr bool is_solid =
      true; /**< Polygon renders as a filled region. */

  /**
   * @brief Prepares a filled planar polygon.
   * @param polygon Polygon to fill. Past radius 1 the shape fills the
   *        complement of the polygon about the corner frame's axis.
   */
  explicit PlanarPolygon(const Render::Polygon &polygon)
      : basis(polygon.corner_basis()), sides(polygon.sides),
        sign(polygon.folded() ? -1.0f : 1.0f) {
    HS_CHECK(sides >= 3, "SDF PlanarPolygon: sides must be at least 3");
    const float radius = polygon.corner_radius();
    HS_CHECK(radius > 0.0f, "SDF PlanarPolygon: radius must be positive");
    circumradius = polygon.corner_polar();
    sectors = SectorFold::make(sides, polygon.phase_origin);
    apothem = circumradius * cosf(math::PI_F / sides);

    cap = cap_bounds(basis.v, circumradius, polygon.folded());
  }

  /**
   * @brief Signed distance to the planar polygon edge, writing into res.
   * @tparam ComputeUVs When true, also computes the normalized radial t.
   * @param p Point on sphere (normalized).
   * @param res Output result; dist = polar*cos(local) - apothem clamped below
   *        by polar - circumradius, raw_dist = polar angle from center, t =
   *        polar/circumradius when ComputeUVs.
   * @note `polar*cos(local) - apothem` is the azimuthal-equidistant chart's
   *       distance to the edge line: exact along the apothem inside the
   *       circumscribed disc, under-estimating near the sector corners
   *       (gradient cos(PI/sides) there), and over-reporting beyond the disc.
   *       The disc term `polar - circumradius` is a lower bound of the true
   *       distance; the max of the two is not, so it is for scanline shading,
   *       not a march-safe metric.
   * @note The circumscribed cap includes the disc-clamped AA fringe.
   */
  template <bool ComputeUVs = true>
  HS_HOT_INLINE void distance(const math::Vector &p,
                              DistanceResult &res) const {
    float polar =
        math::fast_acos(hs::clamp(math::dot(p, basis.v), -1.0f, 1.0f));

    const float local = sectors.fold(sectors.azimuth(p, basis));

    float dist_edge =
        fmaxf(polar * math::fast_cosf(local) - apothem, polar - circumradius);
    float t_val = 0.0f;
    if constexpr (ComputeUVs)
      t_val = polar / circumradius;

    res = DistanceResult(sign * dist_edge, t_val, polar, 0.0f, apothem);
  }
};

/**
 * @brief Calculates signed distance to a spherical polygon (great-circle
 * edges).
 * @details Uses sector folding plus a precomputed great-circle plane normal for
 * O(1) per-pixel distance to the edge great circle. Past a vertex it is a
 * lower bound; see distance().
 * Register semantics: the DistanceResult table (row: SphericalPolygon).
 */
struct SphericalPolygon : CapBoundedLeaf<SphericalPolygon> {
  math::Basis basis;  /**< Corner frame (v = polygon axis). */
  int sides;          /**< Number of polygon sides. */
  SectorFold sectors; ///< Azimuth fold in the corner frame.
  float circumradius; /**< Angular distance from center to vertex (radians). */
  float edge_nv;      /**< Edge normal dotted with the center axis. */
  float edge_nu;      /**< Edge normal dotted with the u-axis. */
  CapBounds cap; /**< Circumscribed cap: axis projection, row band, radius. */
  float sign;    /**< +1 fills the polygon, -1 its complement. */
  static constexpr bool is_solid =
      true; /**< Polygon renders as a filled region. */

  /**
   * @brief Prepares a filled spherical polygon.
   * @param polygon Polygon to fill. Past radius 1 the shape fills the
   *        complement of the polygon about the corner frame's axis.
   */
  explicit SphericalPolygon(const Render::Polygon &polygon)
      : basis(polygon.corner_basis()), sides(polygon.sides),
        sign(polygon.folded() ? -1.0f : 1.0f) {
    HS_CHECK(sides >= 3, "SDF SphericalPolygon: sides must be at least 3");
    const float radius = polygon.corner_radius();
    HS_CHECK(radius > 0.0f, "SDF SphericalPolygon: radius must be positive");
    sectors = SectorFold::make(sides, polygon.phase_origin);
    circumradius = polygon.corner_polar();

    // The edge plane spans w and v*cos_r + u*c in the folded frame.
    const float cos_r = cosf(circumradius);
    const float c = sinf(circumradius) * cosf(math::PI_F / sides);
    const float inv = 1.0f / sqrtf(cos_r * cos_r + c * c);
    edge_nv = -c * inv;
    edge_nu = cos_r * inv;

    cap = cap_bounds(basis.v, circumradius, polygon.folded());
  }

  /**
   * @brief Signed distance to the spherical polygon, writing into res.
   * @tparam ComputeUVs When true, also computes the normalized radial t.
   * @param p Point on sphere (normalized).
   * @param res Output result; dist = signed angular distance to the nearest
   *        great-circle edge clamped below by polar - circumradius, raw_dist =
   *        polar angle, t = polar/circumradius when ComputeUVs.
   * @note The folded edge dot measures distance to the whole great circle, not
   *       the edge arc, so past a vertex it under-estimates with a radial
   *       gradient of cos(PI/sides). The circumscribed-disc distance
   *       `polar - circumradius` is the tighter bound out there; both are lower
   *       bounds of the true distance, so the max of the two is too.
   * @note The circumscribed cap includes the disc-clamped AA fringe.
   */
  template <bool ComputeUVs = true>
  HS_HOT_INLINE void distance(const math::Vector &p,
                              DistanceResult &res) const {
    float cos_p = hs::clamp(math::dot(p, basis.v), -1.0f, 1.0f);
    float polar = math::fast_acos(cos_p);

    const float local = sectors.fold(sectors.azimuth(p, basis));

    float sin_p = sqrtf(fmaxf(0.0f, 1.0f - cos_p * cos_p));
    float dp = edge_nv * cos_p + edge_nu * math::fast_cosf(local) * sin_p;
    float dist_edge =
        fmaxf(asinf(hs::clamp(dp, -1.0f, 1.0f)), polar - circumradius);

    float t_val = 0.0f;
    if constexpr (ComputeUVs)
      t_val = polar / circumradius;
    res = DistanceResult(sign * dist_edge, t_val, polar, 0.0f, circumradius);
  }

  /**
   * @brief Signed edge-plane dot for sine-domain solid antialiasing.
   * @param p Point on sphere (normalized).
   * @return Signed sine-domain distance, with a hemisphere bound away from
   *         the edge.
   * @note Carries distance()'s circumscribed-disc clamp in the sine domain:
   *       sin(polar - circumradius) expands to sin_p*cos_cap - cos_p*sin_cap,
   *       so the tighter bound past a vertex costs no transcendental here.
   *       The hemisphere bound can dominate only beyond angular distance PI/2.
   */
  float sine_distance(const math::Vector &p) const {
    float cos_p = hs::clamp(math::dot(p, basis.v), -1.0f, 1.0f);
    float sin_p = sqrtf(fmaxf(0.0f, 1.0f - cos_p * cos_p));

    const float local = sectors.fold(sectors.azimuth(p, basis));
    float dp = edge_nv * cos_p + edge_nu * math::fast_cosf(local) * sin_p;
    float disc = sin_p * cap.cos_radius - cos_p * cap.sin_radius;
    return sign * fmaxf(hs::clamp(dp, -cos_p, 1.0f), disc);
  }
};

/**
 * @brief Calculates signed distance to a star shape.
 * @details Register semantics: the DistanceResult table (row: Star).
 */
struct Star : CapBoundedLeaf<Star> {
  math::Basis basis;  /**< Corner frame (v = star axis). */
  int sides;          /**< Number of star points. */
  SectorFold sectors; ///< Azimuth fold in the corner frame.
  static constexpr bool is_solid =
      true; /**< Star renders as a filled region. */

  float edge_nx;      ///< Edge plane normal x-component.
  float edge_ny;      ///< Edge plane normal y-component.
  float plane_d;      ///< Edge plane offset.
  float circumradius; /**< Angular radius from center to point tip (radians). */
  CapBounds cap; /**< Circumscribed cap: axis projection, row band, radius. */
  float sign;    /**< +1 fills the star, -1 its complement. */

  /**
   * @brief Prepares a filled star.
   * @param star Star to fill. Past radius 1 the shape fills the complement of
   *        the star about the corner frame's axis.
   */
  HS_HOT_FLASH_MEMBER explicit Star(const Render::Star &star)
      : basis(star.corner_basis()), sides(star.sides),
        sign(star.folded() ? -1.0f : 1.0f) {
    HS_CHECK(sides >= 3, "SDF Star: sides must be at least 3");
    const float radius = star.corner_radius();
    HS_CHECK(radius > 0.0f, "SDF Star: radius must be positive");
    sectors = SectorFold::make(sides, star.phase_origin);
    const float outer_radius = star.corner_polar();
    const float inner_radius = star.inner_polar();
    float angle_step = math::PI_F / sides;

    float v_t = outer_radius;
    float v_vx = inner_radius * cosf(angle_step);
    float v_vy = inner_radius * sinf(angle_step);

    float dx = v_vx - v_t;
    float dy = v_vy;
    float len = sqrtf(dx * dx + dy * dy);
    edge_nx = -dy / len;
    edge_ny = dx / len;
    plane_d = -(edge_nx * v_t);
    circumradius = outer_radius;

    cap = cap_bounds(basis.v, outer_radius, star.folded());
  }

  /**
   * @brief Cap bounding the star, for bounds re-centred on another axis.
   * @param axis Receives the cap axis.
   * @param radius Receives the cap's angular radius (radians).
   * @return False for a complement star, which no cap bounds.
   */
  bool bounding_cap(math::Vector &axis, float &radius) const {
    axis = basis.v;
    radius = circumradius;
    return sign > 0.0f;
  }

  /**
   * @brief Bounds proxy covering the star turned onto another axis and swept
   *        by an arc.
   * @param axis Axis the star's centre is turned onto (unit).
   * @param arc Largest arc any point of the turned star moves (radians).
   * @pre bounding_cap() returns true.
   * @return Copy whose bounds and intervals cover the turned, swept star.
   */
  Star moved(const math::Vector &axis, float arc) const {
    Star out = *this;
    out.cap = moved_cap(cap, basis.v, axis, arc + MOVED_AXIS_SLACK);
    return out;
  }

  /**
   * @brief Signed distance to the star, writing into res.
   * @tparam ComputeUVs When true, also stores the normalized azimuth t.
   * @param p Point on sphere (normalized).
   * @param res Output result; dist = signed distance to the nearest point edge,
   *        raw_dist = polar distance from center, t = corner-frame azimuth in
   *        turns from the first tip, the Render::Star corner progress, when
   *        ComputeUVs (0 otherwise).
   * @note The folded edge half-plane has radial gradient |edge_nx| at a tip;
   *       the circumscribed-disc distance `scan_dist - circumradius` is the
   *       tighter bound there. The edge term is a chart-plane distance and
   *       over-reports beyond the disc. The disc term is a lower bound of the
   *       true distance; the max of the two is not, so it is for scanline
   *       shading, not a march-safe metric.
   * @note The circumscribed cap includes the disc-clamped AA fringe.
   */
  template <bool ComputeUVs = true>
  HS_HOT_INLINE void distance(const math::Vector &p,
                              DistanceResult &res) const {
    float scan_dist =
        math::fast_acos(hs::clamp(math::dot(p, basis.v), -1.0f, 1.0f));
    const float azimuth = sectors.azimuth(p, basis);
    const float local_azimuth = std::abs(sectors.fold(azimuth));

    float px = scan_dist * math::fast_cosf(local_azimuth);
    float py = scan_dist * math::fast_sinf(local_azimuth);

    float dist_edge = fmaxf(-(px * edge_nx + py * edge_ny + plane_d),
                            scan_dist - circumradius);

    float t = 0.0f;
    if constexpr (ComputeUVs)
      t = math::wrap_t(azimuth / math::TWO_PI_F);
    res = DistanceResult(sign * dist_edge, t, scan_dist, 0.0f, circumradius);
  }
};

/**
 * @brief Calculates signed distance to a flower shape.
 * @details Register semantics: the DistanceResult table (row: Flower).
 */
struct Flower : CapBoundedLeaf<Flower> {
  math::Basis basis;     /**< Corner frame (-v = flower center). */
  int sides;             /**< Number of petals. */
  SectorFold sectors;    ///< Azimuth fold in the corner frame.
  float circumradius;    /**< Angular radius from the antipode to petal tip
                         (radians). */
  float apothem;         /**< Petal inradius offset (PI - outer radius). */
  math::Vector antipode; /**< Antipode of the flower axis (scan origin). */
  CapBounds cap; /**< Cap about the antipode: projection, row band, radius. */
  float sign;    /**< +1 fills the flower, -1 its complement. */
  static constexpr bool is_solid =
      true; /**< Flower renders as a filled region. */

  /**
   * @brief Prepares a filled flower.
   * @param flower Flower to fill. Past radius 1 the shape fills the
   *        complement of the flower about its centre.
   */
  explicit Flower(const Render::Flower &flower)
      : basis(flower.corner_basis()), sides(flower.sides),
        sign(flower.folded() ? -1.0f : 1.0f) {
    HS_CHECK(sides >= 3, "SDF Flower: sides must be at least 3");
    const float radius = flower.corner_radius();
    HS_CHECK(radius > 0.0f, "SDF Flower: radius must be positive");
    sectors = SectorFold::make(sides, flower.phase_origin);
    float outer = flower.corner_polar();
    apothem = math::PI_F - outer;
    circumradius = outer;
    antipode = -basis.v;

    cap = cap_bounds(antipode, circumradius, flower.folded());
  }

  /**
   * @brief Signed distance to the flower, writing into res.
   * @tparam ComputeUVs When true, also computes the normalized scan-distance t.
   * @param p Point on sphere (normalized).
   * @param res Output result; dist = signed distance from the petal edge,
   *        raw_dist = scan distance from the antipode, t =
   *        scan_dist/circumradius when ComputeUVs.
   * @note The antipodal cap includes the unit-gradient petal-tip AA fringe.
   */
  template <bool ComputeUVs = true>
  HS_HOT_INLINE void distance(const math::Vector &p,
                              DistanceResult &res) const {
    float scan_dist =
        math::fast_acos(hs::clamp(math::dot(p, antipode), -1.0f, 1.0f));
    float polar = math::PI_F - scan_dist;

    const float local = sectors.fold(sectors.azimuth(p, basis));

    float dist_edge = polar * math::fast_cosf(local) - apothem;
    float t_val = 0.0f;
    if constexpr (ComputeUVs)
      t_val = scan_dist / circumradius;

    res =
        DistanceResult(sign * -dist_edge, t_val, scan_dist, 0.0f, circumradius);
  }
};

/**
 * @brief Signed distance to a great-circle arc segment of given thickness.
 * @details Register semantics: the DistanceResult table (stroke row: Line).
 *
 * Antipodal endpoints select no arc; the shape degrades to the full great
 * circle through them, bounded and culled as such.
 */
struct Line : CapBoundedLeaf<Line> {
  math::Vector a;  ///< First arc endpoint (unit vector).
  math::Vector b;  ///< Second arc endpoint (unit vector).
  float thickness; /**< Half-width of the stroke (radians). */

  math::Vector n;      /**< Great-circle plane normal of the arc. */
  math::Vector edge_a; ///< Inward arc-start half-plane normal.
  math::Vector edge_b; ///< Inward arc-end half-plane normal.
  /// Arc length in radians. Antipodal endpoints span a full great circle (2*pi).
  float len;

  math::Vector mid; /**< Arc midpoint axis (bounding-cap center). */
  /// Bounding cap about `mid`, with the arc's latitude band.
  CapBounds cap{};
  bool cap_horiz_valid =
      false; /**< False when the cap yields no horizontal cull: a ~vertical cap
                axis, or antipodal endpoints (whose rendered great circle no cap
                bounds). */
  static constexpr bool is_solid = false; /**< Line renders as a stroke. */

  Line() = default;

  /**
   * @brief Builds a great-circle arc segment from two endpoints.
   * @param start First endpoint (unit vector).
   * @param end Second endpoint (unit vector).
   * @param th Half-width of the stroke (radians).
   */
  HS_FLASH_MEMBER Line(const math::Vector &start, const math::Vector &end,
                       float th)
      : a(start), b(end), thickness(th) {
    // A negative half-width inverts the band, culling every probe.
    HS_CHECK(thickness >= 0.0f, "Line: negative stroke half-width");
    len = math::angle_between(a, b);
    bool antipodal = false;
    math::Vector cr = math::cross(a, b);
    // |cross| = sin of the endpoint separation; EPS_CROSS_SQ bounds the arc
    // plane's direction error, not just whether the cross normalizes.
    if (cr.x * cr.x + cr.y * cr.y + cr.z * cr.z < math::EPS_CROSS_SQ) {
      // sin collapses at both ends of the range; the dot's sign separates them.
      if (math::dot(a, b) < 0.0f) {
        // Antipodal endpoints (len ~ π) leave the arc plane undefined: any great
        // circle through them serves, and distance() then measures the whole
        // circle rather than an arc. Pick a plane through the endpoints.
        antipodal = true;
        n = math::tangent_axis(a, 0.9f);
      } else {
        // Coincident endpoints: the arc is the point `a`. len is zeroed so
        // distance() takes the same branch.
        len = 0.0f;
        n = math::Vector(0, 0, 0);
      }
    } else {
      n = cr.normalized();
    }
    edge_a = math::cross(n, a);
    edge_b = math::cross(b, n);

    const float phi_a = acosf(hs::clamp(a.y, -1.0f, 1.0f));
    const float phi_b = acosf(hs::clamp(b.y, -1.0f, 1.0f));
    float phi_lo = std::min(phi_a, phi_b);
    float phi_hi = std::max(phi_a, phi_b);
    refine_phi_from_arc_extremum(n, a, b, phi_lo, phi_hi);
    float margin = thickness + BOUNDS_MARGIN;

    const math::Vector midpoint =
        math::dot(a, b) < 0.0f ? edge_a + edge_b : a + b;
    mid = math::normalized_or(midpoint, math::X_AXIS);
    const AxisProjection axis = project_axis(mid);
    // A cap wider than pi covers the sphere; cos turns back up past pi, so an
    // unclamped radius would report a tighter cap than the arc occupies.
    float cap_radius =
        std::min(len * 0.5f + thickness + 3.0f * ANNULAR_ANGLE_PAD, math::PI_F);
    cap = {axis.ny,
           axis.r_val,
           axis.alpha_angle,
           std::max(0.0f, phi_lo - margin),
           std::min(math::PI_F, phi_hi + margin),
           cap_radius,
           cosf(cap_radius),
           sinf(cap_radius)};
    cap_horiz_valid = cap.r_val >= MIN_HORIZONTAL_PROJ;

    if (antipodal) {
      len = 2.0f * math::PI_F;
      // The rendered geometry is the full great circle of `n`, which spans the
      // latitudes between its two extrema and every azimuth: no half-circle cap
      // bounds it, so drop the horizontal cull.
      float peak = sqrtf(std::max(0.0f, 1.0f - n.y * n.y));
      cap.phi_min = std::max(0.0f, acosf(peak) - margin);
      cap.phi_max = std::min(math::PI_F, acosf(-peak) + margin);
      cap_horiz_valid = false;
    }
  }

  /** @brief Pads the half-width for Scan bound trigonometry.
   * @param th Stroke half-width in radians.
   * @return Half-width including annular, quantization and azimuth error padding. */
  static constexpr float scan_pad(float th) {
    return th + 3.0f * ANNULAR_ANGLE_PAD + SCAN_AZIMUTH_QUANTUM +
           static_cast<float>(math::FAST_ATAN2_MAX_ERROR);
  }

  /**
   * @brief Builds a great-circle arc segment from precomputed Scan pool fields
   *        without inverse-trigonometric calls on arcs up to a quarter turn.
   * @param start First endpoint (unit vector).
   * @param end Second endpoint (unit vector).
   * @param th Half-width of the stroke (radians).
   * @param cos_th_pad Cosine of the half-width from scan_pad().
   * @param sin_th_pad Sine of the half-width from scan_pad().
   * @param lat_a_rad Quantized latitude of @p start (radians).
   * @param lat_b_rad Quantized latitude of @p end (radians).
   * @param lat_quantum Latitude quantization step (radians).
   * @param cap_az_rad Quantized azimuth of the arc midpoint axis (radians).
   * @param arc_len Rounded-up arc length from pool storage (radians).
   * @param turned Whether latitude turns strictly inside the arc.
   * @return Constructed SDF::Line with bounds containing Line(start, end, th).
   */
  HS_HOT_FLASH_MEMBER static Line
  from_scan_stored(const math::Vector &start, const math::Vector &end, float th,
                   float cos_th_pad, float sin_th_pad, float lat_a_rad,
                   float lat_b_rad, float lat_quantum, float cap_az_rad,
                   float arc_len, bool turned) {
    return from_scan<false>(start, end, th, cos_th_pad, sin_th_pad, arc_len,
                            lat_a_rad, lat_b_rad, lat_quantum, cap_az_rad,
                            turned);
  }

  /** @brief Builds an arc and its bounds from rotated Scan endpoints.
   * @param start Rotated first endpoint.
   * @param end Rotated second endpoint.
   * @param th Stroke half-width in radians.
   * @param cos_th_pad Cosine of the half-width from scan_pad().
   * @param sin_th_pad Sine of the half-width from scan_pad().
   * @param arc_len Rounded-up arc length in radians.
   * @return Line prepared in raster space. */
  HS_HOT_INLINE static Line from_scan_rotated(const math::Vector &start,
                                              const math::Vector &end, float th,
                                              float cos_th_pad,
                                              float sin_th_pad, float arc_len) {
    return from_scan<true>(start, end, th, cos_th_pad, sin_th_pad, arc_len);
  }

private:
  template <bool Rotated>
  HS_HOT_INLINE static Line
  from_scan(const math::Vector &start, const math::Vector &end, float th,
            float cos_th_pad, float sin_th_pad, float arc_len,
            float lat_a_rad = 0.0f, float lat_b_rad = 0.0f,
            float lat_quantum = 0.0f, float cap_az_rad = 0.0f,
            bool turned = false) {
    HS_CHECK(th >= 0.0f, "Line: negative stroke half-width");
    const math::Vector cr = math::cross(start, end);
    const float cr2 = cr.x * cr.x + cr.y * cr.y + cr.z * cr.z;
    const float dot_ab = hs::clamp(math::dot(start, end), -1.0f, 1.0f);
    if (dot_ab < 0.0f || (cr2 >= math::EPS_CROSS_SQ && arc_len > math::PI_F))
      return Line(start, end, th);

    Line out;
    out.a = start;
    out.b = end;
    out.thickness = th;
    if (cr2 < math::EPS_CROSS_SQ) {
      out.len = 0.0f;
      out.n = math::Vector(0, 0, 0);
      out.edge_a = math::Vector(0, 0, 0);
      out.edge_b = math::Vector(0, 0, 0);
    } else {
      out.n = cr * (1.0f / sqrtf(cr2));
      out.edge_a = math::cross(out.n, start);
      out.edge_b = math::cross(end, out.n);
      out.len = arc_len;
    }

    float phi_a;
    float phi_b;
    float phi_pad;
    if constexpr (Rotated) {
      phi_a = math::fast_acos(hs::clamp(start.y, -1.0f, 1.0f));
      phi_b = math::fast_acos(hs::clamp(end.y, -1.0f, 1.0f));
      phi_pad = MOVED_AXIS_SLACK;
      turned = (out.edge_a.y > 0.0f) != (-out.edge_b.y > 0.0f);
    } else {
      phi_a = 0.5f * math::PI_F - lat_a_rad;
      phi_b = 0.5f * math::PI_F - lat_b_rad;
      phi_pad = lat_quantum;
    }
    float phi_lo = fminf(phi_a, phi_b) - phi_pad;
    float phi_hi = fmaxf(phi_a, phi_b) + phi_pad;
    if (turned && cr2 >= math::EPS_CROSS_SQ) {
      const bool north_turn = (out.edge_a.y > 0.0f) ||
                              (out.edge_a.y == 0.0f && out.edge_b.y >= 0.0f);
      if constexpr (Rotated) {
        const float peak = sqrtf(fmaxf(0.0f, 1.0f - out.n.y * out.n.y));
        const float phi_ext = math::fast_acos(north_turn ? peak : -peak);
        phi_lo = fminf(phi_lo, phi_ext - phi_pad);
        phi_hi = fmaxf(phi_hi, phi_ext + phi_pad);
      } else {
        if (north_turn)
          phi_lo -= 0.5f * out.len;
        else
          phi_hi += 0.5f * out.len;
      }
    }
    const float margin = th + BOUNDS_MARGIN;

    out.mid = math::normalized_or(start + end, math::X_AXIS);
    const float r_val = sqrtf(out.mid.x * out.mid.x + out.mid.z * out.mid.z);
    if constexpr (Rotated)
      cap_az_rad = math::fast_atan2(out.mid.z, out.mid.x);
    const float cos_half = sqrtf(fmaxf(0.0f, 0.5f * (1.0f + dot_ab)));
    const float sin_half = sqrtf(fmaxf(0.0f, 0.5f * (1.0f - dot_ab)));
    const float radius =
        out.len * 0.5f + th + 3.0f * ANNULAR_ANGLE_PAD + SCAN_AZIMUTH_QUANTUM;
    const float cap_radius =
        fminf(Rotated ? radius + static_cast<float>(math::FAST_ATAN2_MAX_ERROR)
                      : radius,
              math::PI_F);
    float cos_rad = cos_half * cos_th_pad - sin_half * sin_th_pad;
    float sin_rad = sin_half * cos_th_pad + cos_half * sin_th_pad;
    if (cap_radius >= math::PI_F) {
      cos_rad = -1.0f;
      sin_rad = 0.0f;
    }
    out.cap = {out.mid.y,
               r_val,
               cap_az_rad,
               fmaxf(0.0f, phi_lo - margin),
               fminf(math::PI_F, phi_hi + margin),
               cap_radius,
               cos_rad,
               sin_rad};
    out.cap_horiz_valid = r_val >= MIN_HORIZONTAL_PROJ;
    return out;
  }

public:
  /**
   * @brief Signed distance to the arc segment, writing into res.
   * @tparam ComputeUVs Accepted for interface parity; the arc stores no UVs.
   * @param p Point on sphere (normalized).
   * @param res Output result; dist = unsigned segment distance minus thickness,
   *        raw_dist = unsigned angular distance to the segment.
   */
  template <bool ComputeUVs = true>
  HS_HOT_INLINE void distance(const math::Vector &p,
                              DistanceResult &res) const {
    if (len < 1e-6f) {
      float dist = math::fast_acos(hs::clamp(math::dot(p, a), -1.0f, 1.0f));
      res = DistanceResult(dist - thickness, 0.0f, dist, 0.0f, thickness);
      return;
    }

    float dist_seg = 0.0f;
    if (len > math::PI_F ||
        (math::dot(p, edge_a) >= 0.0f && math::dot(p, edge_b) >= 0.0f)) {
      const float d_plane = math::dot(p, n);
      dist_seg =
          0.5f * math::PI_F - math::fast_acos(fminf(fabsf(d_plane), 1.0f));
    } else {
      dist_seg = math::fast_acos(
          hs::clamp(fmaxf(math::dot(p, a), math::dot(p, b)), -1.0f, 1.0f));
    }

    res = DistanceResult(dist_seg - thickness, 0.0f, dist_seg, 0.0f, thickness);
  }

  /**
   * @brief Out-of-line distance for degenerate or >pi arcs.
   * @param p Point on sphere (normalized).
   * @param res Output distance result.
   */
  HS_FLASH_MEMBER void distance_fallback(const math::Vector &p,
                                         DistanceResult &res) const {
    distance<false>(p, res);
  }

  /**
   * @brief Emits the bounding-cap interval for one scanline row.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True if the row was handled; false requests a full scan (also when
   *         the cap has no horizontal projection).
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    if (!cap_horiz_valid)
      return false;

    math::TrigLUT<W, H>::ensure();
    float cos_phi = math::TrigLUT<W, H>::cos_phi[y];
    float sin_phi = math::TrigLUT<W, H>::sin_phi[y];

    return emit_cap_interval<W>(cap.cos_radius, cap.ny, cap.r_val,
                                cap.alpha_angle, cos_phi, sin_phi, out);
  }
};

/** @brief One arc member inside an SDF::Polyline group. */
struct PolylineMember {
  Line line{};                 ///< Underlying great-circle arc SDF.
  float weight = 1.0f;         ///< Member ownership weight in [0, 1].
  math::Vector clip_n[2]{};    ///< Inward great-circle clip plane normals.
  uint8_t clip_count = 0u;     ///< Active clip plane count in [0, 2].
  uint8_t clip_inclusive = 0u; ///< Bit c set => dot(p, clip_n[c]) == 0 is kept.
};

namespace detail {

/** @brief Merges per-member bounding-cap scanline spans for a polyline row.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 * @tparam MAX_LINES Member ceiling sizing the scratch span buffer.
 * @tparam Swept When true, expands each member's cap by @p sweep_arc.
 * @tparam OutputIt Interval sink invoked as out(float start, float end).
 * @param members Non-owning polyline member slice.
 * @param count Active member count.
 * @param y Row index.
 * @param cos_phi Cosine of row @p y colatitude.
 * @param sin_phi Sine of row @p y colatitude.
 * @param sweep_arc Angular sweep padding in radians (read when Swept).
 * @param cos_sweep Cosine of @p sweep_arc (read when Swept).
 * @param sin_sweep Sine of @p sweep_arc (read when Swept).
 * @param out Interval sink.
 * @return True when spans were handled; false requests a full-row scan. */
template <int W, int H, size_t MAX_LINES, bool Swept, typename OutputIt>
HS_HOT_INLINE bool
polyline_horizontal_intervals(const PolylineMember *members, uint8_t count,
                              int y, float cos_phi, float sin_phi,
                              [[maybe_unused]] float sweep_arc,
                              [[maybe_unused]] float cos_sweep,
                              [[maybe_unused]] float sin_sweep, OutputIt out) {
  ScratchScope scope(scratch_arena_b);
  auto &buf = scratch_spans<SpanBuffer<MAX_LINES>>(scope);
  for (uint8_t i = 0u; i < count; ++i) {
    const PolylineMember &m = members[i];
    if (m.weight <= 0.0f)
      continue;
    float lo = m.line.cap.phi_min;
    float hi = m.line.cap.phi_max;
    if constexpr (Swept) {
      lo = fmaxf(0.0f, lo - sweep_arc);
      hi = fminf(math::PI_F, hi + sweep_arc);
    }
    const Bounds mb = phi_bounds_to_rows<H>(lo, hi);
    if (y < mb.y_min || y > mb.y_max)
      continue;
    if (!m.line.cap_horiz_valid)
      return false;
    float cos_cap = m.line.cap.cos_radius;
    if constexpr (Swept) {
      const float r_sw = fminf(m.line.cap.radius + sweep_arc, math::PI_F);
      cos_cap = r_sw >= math::PI_F ? -1.0f
                                   : m.line.cap.cos_radius * cos_sweep -
                                         m.line.cap.sin_radius * sin_sweep;
    }
    const bool ok = emit_cap_interval<W>(
        cos_cap, m.line.cap.ny, m.line.cap.r_val, m.line.cap.alpha_angle,
        cos_phi, sin_phi,
        [&](float s, float e) HS_HOT_INLINE { push_interval(buf, s, e); });
    if (!ok)
      return false;
  }
  if (buf.is_empty())
    return true;
  merge_intervals(buf, out);
  return true;
}

} // namespace detail

/**
 * @brief Lightweight swept/moved bounds proxy referencing an SDF::Polyline's
 *        member array in scratch memory.
 * @tparam MAX_LINES Maximum members in the owning polyline.
 */
template <size_t MAX_LINES> struct PolylineSweptProxy {
  static constexpr bool is_solid = false; ///< Bounds for a stroked shape.

  const PolylineMember *members = nullptr; ///< Non-owning member slice.
  uint8_t count = 0u;                      ///< Number of members.
  bool single_cap = false;     ///< Use moved enclosing cap directly.
  CapBounds moved_group_cap{}; ///< Moved/swept single group cap.
  float sweep_arc = 0.0f;      ///< Angular sweep padding (radians).
  float cos_sweep = 1.0f;      ///< cos(sweep_arc).
  float sin_sweep = 0.0f;      ///< sin(sweep_arc).
  float phi_min = math::PI_F;  ///< Static lower colatitude bound.
  float phi_max = 0.0f;        ///< Static upper colatitude bound.

  /** @brief Inclusive swept row bounds.
   * @tparam H Canvas height in rows.
   * @return Padded row bounds, or BOUNDS_CULLED if empty. */
  template <int H> Bounds get_vertical_bounds() const {
    if (count == 0u)
      return BOUNDS_CULLED;
    if (single_cap)
      return phi_bounds_to_rows<H>(moved_group_cap.phi_min,
                                   moved_group_cap.phi_max);
    if (phi_min > phi_max)
      return BOUNDS_CULLED;
    return phi_bounds_to_rows<H>(fmaxf(0.0f, phi_min - sweep_arc),
                                 fminf(math::PI_F, phi_max + sweep_arc));
  }

  /** @brief Emits swept scanline spans for row @p y.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink invoked as out(float start, float end).
   * @param y Row index.
   * @param out Interval sink.
   * @return True when handled; false requests a full-row scan. */
  template <int W, int H, typename OutputIt>
  HS_HOT_FLASH_MEMBER bool get_horizontal_intervals(int y, OutputIt out) const {
    if (count == 0u)
      return true;
    math::TrigLUT<W, H>::ensure();
    const float cos_phi = math::TrigLUT<W, H>::cos_phi[y];
    const float sin_phi = math::TrigLUT<W, H>::sin_phi[y];
    if (single_cap) {
      return emit_cap_interval<W>(
          moved_group_cap.cos_radius, moved_group_cap.ny, moved_group_cap.r_val,
          moved_group_cap.alpha_angle, cos_phi, sin_phi, out);
    }
    return detail::polyline_horizontal_intervals<W, H, MAX_LINES, true>(
        members, count, y, cos_phi, sin_phi, sweep_arc, cos_sweep, sin_sweep,
        out);
  }
};

/**
 * @brief Weighted union of up to @p MAX_LINES clipped SDF::Line members.
 * @tparam MAX_LINES Compile-time member ceiling sizing scanline span buffers.
 * @details Register semantics: the DistanceResult table (row: Polyline);
 * `aux` carries the winning member index as float (or -1 on miss).
 */
template <size_t MAX_LINES> struct Polyline {
  static_assert(MAX_LINES <= UINT8_MAX);
  static constexpr bool is_solid = false;       ///< Stroke coverage.
  static constexpr size_t CAPACITY = MAX_LINES; ///< Member arc capacity.

  const PolylineMember *members = nullptr;   ///< Non-owning member slice.
  uint8_t count = 0u;                        ///< Active member count.
  CapBounds group_cap{};                     ///< Enclosing group cap.
  math::Vector group_axis{1.0f, 0.0f, 0.0f}; ///< Enclosing cap axis.
  float phi_min = math::PI_F;                ///< Group minimum colatitude.
  float phi_max = 0.0f;                      ///< Group maximum colatitude.
  bool has_bounding_cap = false; ///< True when <pi/2 cap bounds group.

  /** @brief Binds a single positive-weight short arc with a hemisphere-strict cap.
   * @param member Member in scratch or persistent storage.
   * @return True if the member was bound. */
  HS_HOT_INLINE bool bind_single(const PolylineMember *member) {
    const Line &line = member->line;
    if (member->weight <= 0.0f || line.len > math::PI_F ||
        line.cap.radius >= 0.5f * math::PI_F)
      return false;

    members = member;
    count = 1u;
    group_axis = line.mid;
    group_cap = line.cap;
    phi_min = line.cap.phi_min;
    phi_max = line.cap.phi_max;
    has_bounding_cap = true;
    return true;
  }

  /** @brief Binds a member array and computes enclosing vertical/cap bounds.
   * @param mems Pointer to @p n members in scratch or persistent storage.
   * @param n Number of members in [0, MAX_LINES].
   * @param hint_axis Optional enclosing cap axis (normalized internally). */
  HS_HOT_FLASH_MEMBER void finalize(const PolylineMember *mems, size_t n,
                                    const math::Vector *hint_axis = nullptr) {
    HS_CHECK(n <= MAX_LINES, "Polyline: member count exceeds MAX_LINES");
    members = mems;
    count = static_cast<uint8_t>(n);
    phi_min = math::PI_F;
    phi_max = 0.0f;
    has_bounding_cap = false;
    group_cap = {};

    math::Vector axis_sum(0.0f, 0.0f, 0.0f);
    uint8_t pos_count = 0u;
    bool full_circle = false;
    for (uint8_t i = 0u; i < count; ++i) {
      const PolylineMember &m = members[i];
      if (m.weight <= 0.0f)
        continue;
      ++pos_count;
      phi_min = fminf(phi_min, m.line.cap.phi_min);
      phi_max = fmaxf(phi_max, m.line.cap.phi_max);
      axis_sum += m.line.mid;
      if (m.line.len > math::PI_F)
        full_circle = true;
    }
    if (pos_count == 0u)
      return;

    if (hint_axis) {
      group_axis = math::normalized_or(*hint_axis, math::X_AXIS);
    } else {
      group_axis = math::normalized_or(axis_sum, members[0].line.mid);
    }

    float max_rad = 0.0f;
    for (uint8_t i = 0u; i < count; ++i) {
      const PolylineMember &m = members[i];
      if (m.weight <= 0.0f)
        continue;
      const float dist_mid =
          math::fast_acos(
              hs::clamp(math::dot(group_axis, m.line.mid), -1.0f, 1.0f)) +
          MOVED_AXIS_SLACK;
      max_rad = fmaxf(max_rad, dist_mid + m.line.cap.radius);
    }
    if (!full_circle && max_rad < 0.5f * math::PI_F) {
      has_bounding_cap = true;
      const AxisProjection ap = project_axis(group_axis);
      group_cap = {ap.ny,   ap.r_val, ap.alpha_angle, phi_min,
                   phi_max, max_rad,  cosf(max_rad),  sinf(max_rad)};
    }
  }

  /** @brief Inclusive vertical row bounds spanning every active member.
   * @tparam H Canvas height in rows.
   * @return Padded row bounds, or BOUNDS_CULLED when empty. */
  template <int H> Bounds get_vertical_bounds() const {
    if (count == 0u || phi_min > phi_max)
      return BOUNDS_CULLED;
    return phi_bounds_to_rows<H>(phi_min, phi_max);
  }

  /** @brief Reports whether one hemisphere-strict bounding cap encloses the group.
   * @param axis Receives unit cap axis.
   * @param radius Receives angular cap radius (radians).
   * @return True when @p axis and @p radius bound all positive-weight members. */
  bool bounding_cap(math::Vector &axis, float &radius) const {
    if (!has_bounding_cap)
      return false;
    axis = group_axis;
    radius = group_cap.radius;
    return true;
  }

  /** @brief Returns a lightweight bounds proxy swept by @p arc radians.
   * @param arc Angular sweep magnitude (radians).
   * @return Proxy referencing this polyline's members. */
  PolylineSweptProxy<MAX_LINES> swept(float arc) const {
    PolylineSweptProxy<MAX_LINES> proxy;
    proxy.members = members;
    proxy.count = count;
    proxy.single_cap = false;
    proxy.sweep_arc = arc;
    proxy.cos_sweep = cosf(arc);
    proxy.sin_sweep = sinf(arc);
    proxy.phi_min = phi_min;
    proxy.phi_max = phi_max;
    return proxy;
  }

  /** @brief Returns a bounds proxy re-centred onto @p axis and widened by @p arc.
   * @param axis Destination cap axis (unit).
   * @param arc Angular sweep margin (radians).
   * @pre bounding_cap() returns true.
   * @return Moved single-cap bounds proxy. */
  PolylineSweptProxy<MAX_LINES> moved(const math::Vector &axis,
                                      float arc) const {
    PolylineSweptProxy<MAX_LINES> proxy;
    proxy.members = members;
    proxy.count = count;
    proxy.single_cap = true;
    proxy.moved_group_cap =
        moved_cap(group_cap, group_axis, axis, arc + MOVED_AXIS_SLACK);
    return proxy;
  }

  /** @brief Emits merged horizontal scanline spans for row @p y.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Interval sink.
   * @param y Row index.
   * @param out Interval sink accepting (float start, float end).
   * @return True when spans were handled; false requests a full-row scan. */
  template <int W, int H, typename OutputIt>
  HS_HOT_FLASH_MEMBER bool get_horizontal_intervals(int y, OutputIt out) const {
    if (count == 0u)
      return true;
    if (count == 1u && members[0].weight > 0.0f)
      return members[0].line.template get_horizontal_intervals<W, H>(y, out);
    math::TrigLUT<W, H>::ensure();
    return detail::polyline_horizontal_intervals<W, H, MAX_LINES, false>(
        members, count, y, math::TrigLUT<W, H>::cos_phi[y],
        math::TrigLUT<W, H>::sin_phi[y], 0.0f, 1.0f, 0.0f, out);
  }

  /**
   * @brief Evaluates the largest contribution or the nearest clipped stroke on a miss.
   * @tparam ComputeUVs Selects the direct evaluator for a lone positive-weight,
   *         unclipped member; t is 0 either way.
   * @param p Unit query direction on the sphere.
   * @param res Output distance result; `aux` holds winning member index or -1.
   */
  template <bool ComputeUVs = true>
  HS_HOT_INLINE void distance(const math::Vector &p,
                              DistanceResult &res) const {
    evaluate_distance<ComputeUVs, false>(p, res, nullptr);
    if (res.aux >= 0.0f)
      return;
    if (ComputeUVs && count == 1u && members[0].weight > 0.0f &&
        members[0].clip_count == 0u)
      return;
    res.dist = res.raw_dist = miss_distance(p);
  }

  /**
   * @brief Evaluates distance and unweighted coverage of the winning member.
   * @tparam ComputeUVs Forwarded on the single-member UV path.
   * @tparam NeedClearance Whether a miss needs a clearance bound.
   * @param p Unit query direction on the sphere.
   * @param res Winning distance result or a safe miss clearance.
   * @param coverage Winning stroke coverage, zero on a miss.
   */
  template <bool ComputeUVs = true, bool NeedClearance = true>
  HS_HOT_INLINE void distance_and_coverage(const math::Vector &p,
                                           DistanceResult &res,
                                           float &coverage) const {
    evaluate_distance<ComputeUVs, NeedClearance>(p, res, &coverage);
  }

private:
  /** @brief Clearance for CSG operations that negate the distance.
   * @param p Unit query direction.
   * @return Minimum clipped clearance, or FAR_SENTINEL without active members. */
  HS_FLASH_MEMBER float miss_distance(const math::Vector &p) const {
    float nearest = FAR_SENTINEL;
    for (uint8_t i = 0u; i < count; ++i) {
      const PolylineMember &m = members[i];
      if (m.weight <= 0.0f)
        continue;
      DistanceResult line;
      m.line.distance<false>(p, line);
      float clearance = fmaxf(0.0f, line.dist);
      for (uint8_t c = 0u; c < m.clip_count; ++c) {
        const float dp = math::dot(p, m.clip_n[c]);
        if (dp < 0.0f)
          clearance = fmaxf(clearance, 0.5f * math::PI_F -
                                           math::fast_acos(fminf(-dp, 1.0f)));
      }
      nearest = fminf(nearest, clearance);
    }
    return nearest;
  }

  static HS_HOT_INLINE bool beyond_clip_plane(const PolylineMember &member,
                                              uint8_t plane, float dp) {
    return member.clip_inclusive & (1u << plane) ? dp < 0.0f : dp <= 0.0f;
  }

  template <bool ComputeUVs, bool NeedClearance>
  HS_HOT_INLINE void evaluate_distance(const math::Vector &p,
                                       DistanceResult &res,
                                       float *coverage) const {
    if constexpr (ComputeUVs) {
      if (count == 1u && members[0].weight > 0.0f &&
          members[0].clip_count == 0u) {
        members[0].line.template distance<true>(p, res);
        res.aux = res.dist < 0.0f ? 0.0f : -1.0f;
        if (coverage)
          *coverage = stroke_coverage(res.dist, res.size);
        return;
      }
    }

    if (coverage)
      *coverage = 0.0f;
    float best_contrib = 0.0f;
    DistanceResult best_res{};
    float min_miss = NeedClearance ? FAR_SENTINEL : 0.0f;
    DistanceResult mr;
    const auto record_miss = [&](float clearance) HS_HOT_INLINE {
      if constexpr (NeedClearance) {
        if (clearance < min_miss)
          min_miss = clearance;
      }
    };

    for (uint8_t i = 0u; i < count; ++i) {
      const PolylineMember &m = members[i];
      if (m.weight <= 0.0f)
        continue;

      const bool bounded_line = m.line.len >= 1e-6f && m.line.len <= math::PI_F;
      if (bounded_line && count > 1u) {
        const float dot_mid = math::dot(p, m.line.mid);
        if (dot_mid < m.line.cap.cos_radius) {
          if constexpr (NeedClearance) {
            if (best_contrib <= 0.0f) {
              const float cap_clear =
                  (m.line.cap.cos_radius - dot_mid) - MOVED_AXIS_SLACK;
              if (cap_clear > 0.0f && cap_clear < min_miss)
                min_miss = cap_clear;
              else if (cap_clear <= 0.0f)
                min_miss = 0.0f;
            }
          }
          continue;
        }
      }

      if constexpr (!NeedClearance) {
        bool clipped = false;
        for (uint8_t c = 0u; c < m.clip_count; ++c) {
          if (beyond_clip_plane(m, c, math::dot(p, m.clip_n[c]))) {
            clipped = true;
            break;
          }
        }
        if (clipped)
          continue;
      }

      if (bounded_line) {
        const float th = m.line.thickness;
        if (math::dot(p, m.line.edge_a) >= 0.0f &&
            math::dot(p, m.line.edge_b) >= 0.0f) {
          const float dn = fabsf(math::dot(p, m.line.n));
          if (dn >= th) {
            if (best_contrib <= 0.0f)
              record_miss(dn - th);
            continue;
          }
          const float dist_seg =
              0.5f * math::PI_F - math::fast_acos(fminf(dn, 1.0f));
          mr = DistanceResult(dist_seg - th, 0.0f, dist_seg, 0.0f, th);
        } else {
          const float dot_end =
              fmaxf(math::dot(p, m.line.a), math::dot(p, m.line.b));
          const float cos_th_lb = 1.0f - 0.5f * th * th;
          if (dot_end < cos_th_lb) {
            if (best_contrib <= 0.0f)
              record_miss(cos_th_lb - dot_end);
            continue;
          }
          const float dist_seg =
              math::fast_acos(hs::clamp(dot_end, -1.0f, 1.0f));
          mr = DistanceResult(dist_seg - th, 0.0f, dist_seg, 0.0f, th);
        }
      } else {
        m.line.distance_fallback(p, mr);
      }
      if constexpr (NeedClearance) {
        for (uint8_t c = 0u; c < m.clip_count; ++c) {
          const float dp = math::dot(p, m.clip_n[c]);
          if (beyond_clip_plane(m, c, dp)) {
            const float d_clip =
                dp < 0.0f
                    ? (0.5f * math::PI_F - math::fast_acos(fminf(-dp, 1.0f)))
                    : 0.0f;
            if (d_clip > mr.dist)
              mr.dist = d_clip;
          }
        }
        record_miss(mr.dist > 0.0f ? mr.dist : 0.0f);
      }

      const float alpha = stroke_coverage(mr.dist, mr.size);
      const float contrib = alpha * m.weight;
      if (contrib > 0.0f &&
          (contrib > best_contrib ||
           (contrib == best_contrib && mr.dist < best_res.dist))) {
        best_contrib = contrib;
        best_res = mr;
        best_res.aux = static_cast<float>(i);
        if (coverage)
          *coverage = alpha;
      }
    }

    if (best_contrib > 0.0f) {
      res = best_res;
    } else {
      res = DistanceResult(min_miss, 0.0f, min_miss, -1.0f, 1.0f);
    }
  }
};

// Leaf roster for the CSG composition contract.
static_assert(SDFShape<PlanarPolygon>);
static_assert(SDFShape<SphericalPolygon>);
static_assert(SDFShape<Star>);
static_assert(SDFShape<Flower>);
static_assert(SDFShape<Line>);
static_assert(SDFShape<Polyline<16>>);
static_assert(SweptBounded<Polyline<16>>);

} // namespace SDF
