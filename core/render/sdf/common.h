/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <type_traits>
#include <utility>
#include "core/math/geometry.h"
#include "core/math/scalar_kernels.h"
#include "core/platform/constants.h"
#include "core/render/render_policy.h"
#include "core/memory.h"
#include "core/containers/static_circular_buffer.h"

/**
 * @file common.h
 * @brief The scanline contract shared by SDF shapes.
 */

namespace SDF {

// --- Rasterization constants ------------------------------------------------
/** Angular margin on line and mesh row bands. */
inline constexpr float BOUNDS_MARGIN = 0.05f;
/** Margin on cap and distorted-ring row bands, face cull radii and
 * class-LUT boxes. */
inline constexpr float BOUNDS_MARGIN_WIDE = 0.1f;
/** Minimum horizontal projection length for interval culling. */
inline constexpr float MIN_HORIZONTAL_PROJ = 0.01f;
/** Epsilon for near-zero denominators in interval math. */
inline constexpr float INTERVAL_DENOM_EPS = 1e-6f;
/** Annular angle slack covering `math::FAST_ACOS_PEAK_ERROR`. */
inline constexpr float ANNULAR_ANGLE_PAD = 6e-5f;
static_assert(ANNULAR_ANGLE_PAD >= math::FAST_ACOS_PEAK_ERROR);

/// One step of the signed 16-bit Scan cap azimuth, in radians.
inline constexpr float SCAN_AZIMUTH_QUANTUM = math::PI_F / 32767.0f;
/** Threshold for near-pole ring approximation safety. */
inline constexpr float POLE_SAFE_MARGIN = 0.05f;
/** Ring thickness ceiling as a fraction of tan(target_angle) for the
 *  linearized centerline distance; bounds the curvature term of its relative
 *  error at half this. The absolute thickness limit bounds the sine error. */
inline constexpr float RING_LINEARIZE_TAN_FRAC = 0.1f;
/** Ring half-width ceiling in radians for the linearized centerline distance. */
inline constexpr float RING_LINEARIZE_MAX_THICKNESS = 0.5f;
/** Pole-on-boundary tolerance, as a fraction of a face's 2D circumradius. */
inline constexpr float POLE_BOUNDARY_TOL = 1e-3f;
/** Inner/outer radius ratio for star shapes. */
inline constexpr float STAR_INNER_RATIO = Render::STAR_INNER_RATIO;
/** Minimum inradius-to-circumradius ratio used to floor PreparedFace::size,
 *  preventing degenerate near-zero inradii from collapsing AA. */
inline constexpr float MIN_SIZE_RADIUS_RATIO = 0.25f;
/** Gnomonic face size below which the tangent-plane distance metric is used. */
inline constexpr float LINEAR_FACE_SIZE = 0.2f;
/** Distance reported in place of a true one past a shape's reject band, far
 *  enough that no AA reach or CSG blend reads it as near-surface. */
inline constexpr float FAR_SENTINEL = 100.0f;

/** @brief Extends colatitude bounds at an interior great-circle extremum.
 * @param n Unit arc-plane normal.
 * @param v1 First endpoint.
 * @param v2 Second endpoint.
 * @param min_phi Lower colatitude bound, in radians.
 * @param max_phi Upper colatitude bound, in radians. */
inline __attribute__((always_inline)) void
refine_phi_from_arc_extremum(const math::Vector &n, const math::Vector &v1,
                             const math::Vector &v2, float &min_phi,
                             float &max_phi) {
  float ny = n.y;
  if (std::abs(ny) < 0.99999f) {
    float nx = n.x;
    float nz = n.z;
    const float cx1 = nz * v1.x - nx * v1.z;
    const float cx2 = nx * v2.z - nz * v2.x;
    const bool north = cx1 > 0.0f && cx2 > 0.0f;
    const bool south = cx1 < 0.0f && cx2 < 0.0f;
    if (!north && !south)
      return;
    const float pty = sqrtf(nx * nx + nz * nz);
    if (north)
      min_phi = __builtin_fminf(math::fast_acos(hs::clamp(pty, -1.0f, 1.0f)),
                                min_phi);
    if (south)
      max_phi = __builtin_fmaxf(math::fast_acos(hs::clamp(-pty, -1.0f, 1.0f)),
                                max_phi);
  }
}

/**
 * @brief Computes inward stroke coverage.
 * @param distance Signed distance from the stroke edge.
 * @param half_width Distance from the edge to the centerline.
 * @return Quintic alpha, zero at the edge and one at the centerline.
 */
__attribute__((always_inline)) inline float stroke_coverage(float distance,
                                                            float half_width) {
  return distance < 0.0f && half_width > 0.0f
             ? math::quintic_kernel(-distance / half_width)
             : 0.0f;
}

/**
 * @brief Prepares an edge's inverse squared length.
 * @param length_sq Squared length of the edge.
 * @return Its reciprocal, or zero for a degenerate edge.
 */
HS_HOT_INLINE inline float inverse_segment_length_sq(float length_sq) {
  return length_sq > 1e-12f ? 1.0f / length_sq : 0.0f;
}

/**
 * @brief Squared distance from a point to a clamped segment.
 * @param vx,vy Segment start.
 * @param ex,ey Displacement from the start to the end.
 * @param inv_length_sq Prepared reciprocal from inverse_segment_length_sq().
 * @param px,py Query point.
 * @return Squared distance to the nearest point on the segment.
 */
HS_HOT_INLINE inline float clamped_segment_dsq(float vx, float vy, float ex,
                                               float ey, float inv_length_sq,
                                               float px, float py) {
  const float wx = px - vx, wy = py - vy;
  const float t = hs::clamp((wx * ex + wy * ey) * inv_length_sq, 0.0f, 1.0f);
  const float bx = wx - ex * t, by = wy - ey * t;
  return bx * bx + by * by;
}

/**
 * @brief Folds an angle into the centered interval for one sector.
 * @param angle Angle in radians.
 * @param sector Sector width in radians.
 * @param reciprocal_sector 1 / @p sector.
 * @return @p angle folded into [-sector/2, sector/2).
 */
inline float centered_sector_angle(float angle, float sector,
                                   float reciprocal_sector) {
  float shifted = angle + sector * 0.5f;
  return shifted - floorf(shifted * reciprocal_sector) * sector - sector * 0.5f;
}

/**
 * @brief Azimuth from a point's projections onto a basis' u and w axes.
 * @param local_u Projection onto the u axis.
 * @param local_w Projection onto the w axis.
 * @param phase Azimuth phase offset in radians.
 * @return Azimuth in [0, 2*PI] before applying the phase offset.
 */
__attribute__((always_inline)) inline float
basis_azimuth(float local_u, float local_w, float phase) {
  float azimuth = math::fast_atan2(local_w, local_u);
  if (azimuth < 0.0f)
    azimuth += math::TWO_PI_F;
  return azimuth + phase;
}

/**
 * @brief Azimuth of a point in a basis' u-w plane, plus a phase offset.
 * @param p Point on sphere (normalized).
 * @param u Basis u axis.
 * @param w Basis w axis.
 * @param phase Azimuth phase offset (radians), added after the fold.
 * @return The azimuth folded into [0, 2*PI], then offset by phase.
 * A tiny negative angle may round to exactly 2*PI during the fold.
 */
__attribute__((always_inline)) inline float basis_azimuth(const math::Vector &p,
                                                          const math::Vector &u,
                                                          const math::Vector &w,
                                                          float phase) {
  return basis_azimuth(math::dot(p, u), math::dot(p, w), phase);
}

/** Twice-signed-area (shoelace sum) to circumradius-squared ratio below which a Face is culled as
 *  fully collapsed (no enclosed region). */
inline constexpr float COLLAPSED_AREA_RATIO = 1e-5f;

/** Squared relative-turn epsilon for the convexity test: a turn registers only
 *  when |sin| between successive edge directions exceeds 1e-6. */
inline constexpr float TURN_EPS_SQ = 1e-12f;

/**
 * @brief Records a significant signed turn between polygon edges.
 * @param turn Signed cross product of successive edges.
 * @param scale Product of their squared lengths.
 * @param pos Whether a positive turn has been observed.
 * @param neg Whether a negative turn has been observed.
 */
__attribute__((always_inline)) inline void
scan_polygon_turn(float turn, float scale, bool &pos, bool &neg) {
  if (turn * turn > TURN_EPS_SQ * scale) {
    if (turn > 0)
      pos = true;
    else
      neg = true;
  }
}

/** @brief Projected polygon vertex and its outgoing edge. */
struct ConvexEdge2D {
  float x;  ///< Projected vertex x.
  float y;  ///< Projected vertex y.
  float ex; ///< Outgoing edge vector x.
  float ey; ///< Outgoing edge vector y.
};

/** @brief Builds convex half-planes and returns the origin's interior radius.
 * @tparam EdgeAt Accessor returning a projected edge by index.
 * @tparam PlaneSink Receives each outward plane by index.
 * @param count Edge count.
 * @param area2 Twice the signed polygon area.
 * @param edge_at Edge accessor.
 * @param plane_sink Plane receiver.
 * @return Interior radius, or -1 when the polygon is not convex about the origin. */
template <typename EdgeAt, typename PlaneSink>
__attribute__((always_inline)) inline float
convex_half_planes(int count, float area2, EdgeAt &&edge_at,
                   PlaneSink &&plane_sink) {
  bool pos = false, neg = false;
  int flips = 0;
  float dir = 0.0f;
  auto previous = edge_at(count - 1);
  float previous_length2 =
      previous.ex * previous.ex + previous.ey * previous.ey;
  for (int k = 0; k < count; ++k) {
    const auto edge = edge_at(k);
    const float length2 = edge.ex * edge.ex + edge.ey * edge.ey;
    const float turn = previous.ex * edge.ey - previous.ey * edge.ex;
    scan_polygon_turn(turn, previous_length2 * length2, pos, neg);
    previous = edge;
    previous_length2 = length2;
    if (edge.ey != 0.0f) {
      flips += dir * edge.ey < 0.0f;
      dir = edge.ey;
    }
  }
  if ((pos && neg) || flips < 1 || flips > 2)
    return -1.0f;

  const float sign = area2 >= 0.0f ? 1.0f : -1.0f;
  float origin_side = -FLT_MAX;
  for (int k = 0; k < count; ++k) {
    const auto edge = edge_at(k);
    const float length2 = edge.ex * edge.ex + edge.ey * edge.ey;
    if (length2 < 1e-12f)
      return -1.0f;
    const float inv = sign / sqrtf(length2);
    const float nx = edge.ey * inv;
    const float ny = -edge.ex * inv;
    const float off = -(nx * edge.x + ny * edge.y);
    plane_sink(k, nx, ny, off);
    origin_side = __builtin_fmaxf(origin_side, off);
  }
  return origin_side < 0.0f ? -origin_side : -1.0f;
}

/** AA fringe pad in radians applied to a face's azimuth intervals: one pixel
 *  of falloff reach plus a quarter pixel of slack. Vertex thetas err by at most
 *  PreparedFace::AZIMUTH_ERROR.
 *  @param w Canvas width in columns.
 *  @return Half-width pad added to each end of an azimuth interval. */
constexpr float face_azimuth_pad(int w) {
  return 1.25f * (math::TWO_PI_F / static_cast<float>(w));
}

/**
 * @brief Converts an angular reach to azimuth at one latitude.
 * @param reach Angular reach (radians).
 * @param sin_phi Sine of the row's colatitude.
 * @return Azimuth half-width, or exactly `math::PI_F` when the reach spans the
 *         whole row.
 */
HS_HOT_INLINE inline float azimuth_half_width(float reach, float sin_phi) {
  return sin_phi <= reach ? math::PI_F : asinf(reach / sin_phi);
}

/**
 * @brief Converts the face AA reach to azimuth at one latitude.
 * @param w Canvas width in columns.
 * @param sin_phi Sine of the row's colatitude.
 * @return Azimuth half-width, or pi when the reach spans the whole row.
 */
inline float face_azimuth_pad(int w, float sin_phi) {
  return azimuth_half_width(face_azimuth_pad(w), sin_phi);
}

// get_horizontal_intervals: true emits the row spans; false requests a full-row
// scan and must emit nothing. Composite scratch and LUT guards run per row.

/** Per-row span bound for shapes without a `sdf_max_spans` specialization. */
inline constexpr size_t INTERVAL_SPAN_CAP = 32;

/** A scanline span [start, end) in fractional column units. An aggregate, so
 *  a span buffer's slots are left uninitialized when the buffer is constructed.
 */
struct Interval {
  float start; /**< Span start column. */
  float end;   /**< Span end column. */
};

/** Per-row child span buffer for `AngularRepeat`. */
using IntervalBuffer = StaticCircularBuffer<Interval, INTERVAL_SPAN_CAP>;

/** Spans AngularRepeat may emit in one row before it falls back to a full
 *  scan, independent of the child. */
inline constexpr size_t ANGULAR_REPEAT_SPAN_CAP = 8;

/** Azimuth slop, in radians, between the point AngularRepeat's fold hands the
 *  child and the exact sector-shifted one, covering fast_atan2 and the
 *  fast_sinf/fast_cosf reconstruction of the folded direction. */
inline constexpr float ANGULAR_REPEAT_FOLD_SLOP = 0.01f;

/** Largest squared off-axis magnitude (|axis x Y|^2 = x^2 + z^2) that still
 *  counts as a Y-axis fold for AngularRepeat's cull: a tilt of 1e-4 rad, whose
 *  induced azimuth displacement stays inside ANGULAR_REPEAT_FOLD_SLOP even on
 *  the near-pole rows where the 1 / sin(phi) amplification peaks. */
inline constexpr float ANGULAR_REPEAT_Y_AXIS_TOL_SQ = 1e-8f;

/** Per-row span buffer sized to a composition's span bound.
 *  @tparam N Capacity in spans. */
template <size_t N> using SpanBuffer = StaticCircularBuffer<Interval, N>;

/**
 * @brief Places a per-row CSG span buffer in a guarded scratch arena.
 * @tparam Buf Buffer type to construct.
 * @param scratch Open scope over the arena; its rewind reclaims the buffer.
 * @return Reference to the fresh buffer, dead once `scratch` exits.
 * @details Arena scopes are LIFO, so a nested combinator's buffers rewind
 * above its parent's.
 */
template <typename Buf> inline Buf &scratch_spans(ScratchScope &scratch) {
  Arena &arena = scratch.get_arena();
  return *arena.make<Buf>();
}

// Shape declarations for the span-count traits.
template <typename A, typename B> struct Union;
template <typename A, typename B> struct SmoothUnion;
template <typename A, typename B> struct Subtract;
template <typename A, typename B> struct Intersection;
struct Ring;
struct DistortedRing;
struct FlatDistortedRing;
struct Face;
struct PreparedFace;
struct PlanarPolygon;
struct SphericalPolygon;
struct Star;
struct Flower;
struct Line;
template <size_t MAX_LINES> struct Polyline;
template <size_t MAX_LINES> struct PolylineSweptProxy;
template <typename Shape> struct AngularRepeat;
template <template <typename, typename> class Node, typename PA, typename PB>
struct SweptPair;
template <typename PS> struct SweptRepeat;

/** Compile-time upper bound on the scanline spans a shape may emit to its
 * parent in one row. An unrecognized shape falls back to INTERVAL_SPAN_CAP.
 * A combinator's bound derives from its children's, and its per-row span
 * buffers are sized to them. */
template <typename T> struct sdf_max_spans {
  static constexpr size_t value = INTERVAL_SPAN_CAP; ///< Max spans per row.
};

// Annular bands emit two arcs, or one when touching a pole.
/// Ring emits up to two annular-band arcs per row.
template <> struct sdf_max_spans<Ring> {
  static constexpr size_t value = 2; ///< Max spans per row.
};
/// DistortedRing emits up to two annular-band arcs per row.
template <> struct sdf_max_spans<DistortedRing> {
  static constexpr size_t value = 2; ///< Max spans per row.
};
/// FlatDistortedRing emits up to two annular-band arcs per row.
template <> struct sdf_max_spans<FlatDistortedRing> {
  static constexpr size_t value = 2; ///< Max spans per row.
};
// emit_cap_interval: a single bounding-cap arc, or a full-scan request.
/// PlanarPolygon emits one bounding-cap arc per row.
template <> struct sdf_max_spans<PlanarPolygon> {
  static constexpr size_t value = 1; ///< Max spans per row.
};
/// Flower emits one bounding-cap arc per row.
template <> struct sdf_max_spans<Flower> {
  static constexpr size_t value = 1; ///< Max spans per row.
};
/// SphericalPolygon emits one bounding-cap arc per row.
template <> struct sdf_max_spans<SphericalPolygon> {
  static constexpr size_t value = 1; ///< Max spans per row.
};
/// Star emits one bounding-cap arc per row.
template <> struct sdf_max_spans<Star> {
  static constexpr size_t value = 1; ///< Max spans per row.
};
/// Line emits one bounding-cap arc per row.
template <> struct sdf_max_spans<Line> {
  static constexpr size_t value = 1; ///< Max spans per row.
};
/// Polyline merges up to one bounding-cap span per member per row.
template <size_t MAX_LINES> struct sdf_max_spans<Polyline<MAX_LINES>> {
  static constexpr size_t value = MAX_LINES; ///< Max spans per row.
};
/// PolylineSweptProxy merges up to one swept span per member per row.
template <size_t MAX_LINES>
struct sdf_max_spans<PolylineSweptProxy<MAX_LINES>> {
  static constexpr size_t value = MAX_LINES; ///< Max spans per row.
};
/// Face replays up to two azimuth-coverage spans per row.
template <> struct sdf_max_spans<Face> {
  static constexpr size_t value = 2; ///< Max spans per row.
};
/// Prepared face geometry emits the handle's bounded azimuth spans.
template <> struct sdf_max_spans<PreparedFace> : sdf_max_spans<Face> {};

// AngularRepeat replays the child's spans once per copy, capped independently
// of the child (past the cap it requests a full scan and emits nothing).
/// AngularRepeat is capped at ANGULAR_REPEAT_SPAN_CAP spans.
template <typename Shape> struct sdf_max_spans<AngularRepeat<Shape>> {
  /// Max spans per row.
  static constexpr size_t value = ANGULAR_REPEAT_SPAN_CAP;
};
/// Union merges both children: the sum of their bounds.
template <typename A, typename B> struct sdf_max_spans<Union<A, B>> {
  /// Max spans per row.
  static constexpr size_t value =
      sdf_max_spans<A>::value + sdf_max_spans<B>::value;
};
/// SmoothUnion merges both children: the sum of their bounds.
template <typename A, typename B> struct sdf_max_spans<SmoothUnion<A, B>> {
  /// Max spans per row.
  static constexpr size_t value =
      sdf_max_spans<A>::value + sdf_max_spans<B>::value;
};
// Intersection seam-splits each child into a [0, W) frame, then merge-sweeps
// the two start-sorted lists (one span per advance, |norm_a| + |norm_b| - 1
// advances). A child's spans carry no common wrap frame -- a Union can merge
// two that both cover θ=0 -- so every span may split: bound 2·|A| + 2·|B|.
/// Intersection may seam-split every child span.
template <typename A, typename B> struct sdf_max_spans<Intersection<A, B>> {
  /// Max spans per row.
  static constexpr size_t value =
      2 * sdf_max_spans<A>::value + 2 * sdf_max_spans<B>::value;
};
// Subtract forwards the minuend's coverage bounds.
/// Subtract forwards the minuend's span bound.
template <typename A, typename B> struct sdf_max_spans<Subtract<A, B>> {
  /// Max spans per row.
  static constexpr size_t value = sdf_max_spans<A>::value;
};

/** True when a shape's distance() reports a usable signed distance outside its
 * surface, which is what SmoothUnion's weld term needs. */
template <typename T>
inline constexpr bool blends_smoothly = [] {
  if constexpr (requires { T::BLENDS_SMOOTHLY; })
    return T::BLENDS_SMOOTHLY;
  else
    return false;
}();
/// PlanarPolygon reports a usable signed distance outside itself.
template <> inline constexpr bool blends_smoothly<PlanarPolygon> = true;
/// SphericalPolygon reports a usable signed distance outside itself.
template <> inline constexpr bool blends_smoothly<SphericalPolygon> = true;
/// Star reports a usable signed distance outside itself.
template <> inline constexpr bool blends_smoothly<Star> = true;
/// Flower reports a usable signed distance outside itself.
template <> inline constexpr bool blends_smoothly<Flower> = true;
/// Line reports a usable signed distance outside itself.
template <> inline constexpr bool blends_smoothly<Line> = true;
/// Ring may report FAR_SENTINEL outside, so it does not blend.
template <> inline constexpr bool blends_smoothly<Ring> = false;
/// DistortedRing may report FAR_SENTINEL outside, so it does not blend.
template <> inline constexpr bool blends_smoothly<DistortedRing> = false;
/// FlatDistortedRing may report FAR_SENTINEL outside, so it does not blend.
template <> inline constexpr bool blends_smoothly<FlatDistortedRing> = false;
/// Face may report FAR_SENTINEL outside, so it does not blend.
template <> inline constexpr bool blends_smoothly<Face> = false;
/// Prepared face geometry may report the far sentinel.
template <> inline constexpr bool blends_smoothly<PreparedFace> = false;
/// AngularRepeat blends when its child does.
template <typename Shape>
inline constexpr bool blends_smoothly<AngularRepeat<Shape>> =
    blends_smoothly<Shape>;
/// Union blends when both children do.
template <typename A, typename B>
inline constexpr bool blends_smoothly<Union<A, B>> =
    blends_smoothly<A> && blends_smoothly<B>;
/// SmoothUnion blends when both children do.
template <typename A, typename B>
inline constexpr bool blends_smoothly<SmoothUnion<A, B>> =
    blends_smoothly<A> && blends_smoothly<B>;
/// Intersection blends when both children do.
template <typename A, typename B>
inline constexpr bool blends_smoothly<Intersection<A, B>> =
    blends_smoothly<A> && blends_smoothly<B>;
/// Whether a shape reports usable distances on the interior side.
template <typename T>
inline constexpr bool reports_interior_distance =
    blends_smoothly<T> || std::is_same_v<T, Ring> ||
    std::is_same_v<T, DistortedRing> || std::is_same_v<T, FlatDistortedRing> ||
    std::is_same_v<T, Face> || std::is_same_v<T, PreparedFace>;
/// An angular repeat preserves its child's interior reports.
template <typename Shape>
inline constexpr bool reports_interior_distance<AngularRepeat<Shape>> =
    reports_interior_distance<Shape>;
/// A union's negative minimum comes from an interior child.
template <typename A, typename B>
inline constexpr bool reports_interior_distance<Union<A, B>> =
    reports_interior_distance<A> && reports_interior_distance<B>;
/// Inside an intersection both children are inside.
template <typename A, typename B>
inline constexpr bool reports_interior_distance<Intersection<A, B>> =
    reports_interior_distance<A> && reports_interior_distance<B>;
/// A smooth union uses both children on both sides of their boundaries.
template <typename A, typename B>
inline constexpr bool reports_interior_distance<SmoothUnion<A, B>> =
    blends_smoothly<SmoothUnion<A, B>> && reports_interior_distance<A> &&
    reports_interior_distance<B>;
/// Inside a subtraction A is inside and B is outside.
template <typename A, typename B>
inline constexpr bool reports_interior_distance<Subtract<A, B>> =
    reports_interior_distance<A> && blends_smoothly<B>;
/// The exterior maximum reads A's exterior or B's interior.
template <typename A, typename B>
inline constexpr bool blends_smoothly<Subtract<A, B>> =
    blends_smoothly<A> && reports_interior_distance<B>;

/** Whether swept bounds cover the positive distance band of the same width.
 * A shape without this guarantee uses the full smooth-union blend width.
 */
template <typename T> inline constexpr bool sweep_covers_distance = false;
/// The disc-clamped polygon report bounds distance beyond its cap.
template <> inline constexpr bool sweep_covers_distance<PlanarPolygon> = true;
/// The disc-clamped polygon report bounds distance beyond its cap.
template <>
inline constexpr bool sweep_covers_distance<SphericalPolygon> = true;
/// The disc-clamped star report bounds distance beyond its cap.
template <> inline constexpr bool sweep_covers_distance<Star> = true;
/// The petal tip bounds the flower's distance beyond its cap.
template <> inline constexpr bool sweep_covers_distance<Flower> = true;
/// The stroke reports angular distance to its arc.
template <> inline constexpr bool sweep_covers_distance<Line> = true;
/// The repeated distance band is covered by copies of the child's band.
template <typename T>
inline constexpr bool sweep_covers_distance<AngularRepeat<T>> =
    sweep_covers_distance<T>;
/// The lesser distance needs both child bands covered.
template <typename A, typename B>
inline constexpr bool sweep_covers_distance<Union<A, B>> =
    sweep_covers_distance<A> && sweep_covers_distance<B>;
/// The weld adds its own padding to the child bands.
template <typename A, typename B>
inline constexpr bool sweep_covers_distance<SmoothUnion<A, B>> =
    sweep_covers_distance<Union<A, B>>;
/// A point within the distance band lies within each child band.
template <typename A, typename B>
inline constexpr bool sweep_covers_distance<Intersection<A, B>> =
    sweep_covers_distance<Union<A, B>>;
/// The subtracted distance is bounded below by the minuend's distance.
template <typename A, typename B>
inline constexpr bool sweep_covers_distance<Subtract<A, B>> =
    sweep_covers_distance<A>;
/// A swept pair composes the node's distance bounds over its child proxies.
template <template <typename, typename> class Node, typename PA, typename PB>
inline constexpr bool sweep_covers_distance<SweptPair<Node, PA, PB>> =
    sweep_covers_distance<Node<PA, PB>>;
/// A swept repeat preserves the repeated proxy's bound.
template <typename T>
inline constexpr bool sweep_covers_distance<SweptRepeat<T>> =
    sweep_covers_distance<AngularRepeat<T>>;

/** Signed distance below which a shape's distance() always reports a true
 * value. At or above it the shape may substitute FAR_SENTINEL, an unbounded
 * jump that says nothing about a neighbouring probe, so a walk that vouches for
 * a run of columns from one probe may do so only while the clearance it tests
 * stays under this margin. Leaf specializations or a REJECT_MARGIN member
 * supply the bound.
 * FLT_MAX means no substitution. A combinator takes the
 * tightest of its children. */
template <typename T>
inline constexpr float reject_margin = [] {
  if constexpr (requires { T::REJECT_MARGIN; })
    return T::REJECT_MARGIN;
  else
    return 0.0f;
}();
/// PlanarPolygon never substitutes FAR_SENTINEL.
template <> inline constexpr float reject_margin<PlanarPolygon> = FLT_MAX;
/// SphericalPolygon never substitutes FAR_SENTINEL.
template <> inline constexpr float reject_margin<SphericalPolygon> = FLT_MAX;
/// Star never substitutes FAR_SENTINEL.
template <> inline constexpr float reject_margin<Star> = FLT_MAX;
/// Flower never substitutes FAR_SENTINEL.
template <> inline constexpr float reject_margin<Flower> = FLT_MAX;
/// Line never substitutes FAR_SENTINEL.
template <> inline constexpr float reject_margin<Line> = FLT_MAX;
/// Polyline never substitutes FAR_SENTINEL.
template <size_t MAX_LINES>
inline constexpr float reject_margin<Polyline<MAX_LINES>> = FLT_MAX;
// The bounding annulus is the stroke band itself, so every probe outside the
// stroke is a candidate for the sentinel.
/// Ring may substitute FAR_SENTINEL anywhere off its stroke.
template <> inline constexpr float reject_margin<Ring> = 0.0f;
/// DistortedRing may substitute FAR_SENTINEL anywhere off its stroke.
template <> inline constexpr float reject_margin<DistortedRing> = 0.0f;
/// FlatDistortedRing may substitute FAR_SENTINEL anywhere off its stroke.
template <> inline constexpr float reject_margin<FlatDistortedRing> = 0.0f;
/// Face cull-disk report band.
template <>
inline constexpr float reject_margin<Face> =
    BOUNDS_MARGIN_WIDE -
    BOUNDS_MARGIN_WIDE * BOUNDS_MARGIN_WIDE * BOUNDS_MARGIN_WIDE / 3.0f;
/// Prepared face geometry has the handle's exact-report reach.
template <>
inline constexpr float reject_margin<PreparedFace> = reject_margin<Face>;
/// AngularRepeat inherits its child's margin.
template <typename Shape>
inline constexpr float reject_margin<AngularRepeat<Shape>> =
    reject_margin<Shape>;
/// Union takes the tighter of its children's margins.
template <typename A, typename B>
inline constexpr float reject_margin<Union<A, B>> =
    std::min(reject_margin<A>, reject_margin<B>);
/// SmoothUnion takes the tighter of its children's margins.
template <typename A, typename B>
inline constexpr float reject_margin<SmoothUnion<A, B>> =
    std::min(reject_margin<A>, reject_margin<B>);
/// Intersection takes the tighter of its children's margins.
template <typename A, typename B>
inline constexpr float reject_margin<Intersection<A, B>> =
    std::min(reject_margin<A>, reject_margin<B>);
/// Subtract takes the tighter of its children's margins.
template <typename A, typename B>
inline constexpr float reject_margin<Subtract<A, B>> =
    std::min(reject_margin<A>, reject_margin<B>);

/** Stands for a distance() with no finite change-per-arc factor. */
inline constexpr float ARC_STRETCH_UNBOUNDED = FLT_MAX;

/** Conservative shared arc factor for plane and angular distance reporters. */
inline constexpr float ARC_STRETCH_PLANE = 1.25f;

/** Most a shape's distance() can change per unit of great-circle arc, over the
 * band within a pixel or two of its surface. A walk that vouches for a run of
 * columns from one probe scales the run's arc by this and report_stretch(shape).
 * Against ARC_STRETCH_UNBOUNDED the run must be walked per column. A combinator
 * takes the loosest child; an unstated shape is unbounded. */
template <typename T>
inline constexpr float arc_stretch = ARC_STRETCH_UNBOUNDED;
/// DistortedRing has no finite arc factor.
template <>
inline constexpr float arc_stretch<DistortedRing> = ARC_STRETCH_UNBOUNDED;
/// Face is bounded by the shared ARC_STRETCH_PLANE factor.
template <> inline constexpr float arc_stretch<Face> = ARC_STRETCH_PLANE;
/// Prepared face geometry has the handle's projection stretch.
template <>
inline constexpr float arc_stretch<PreparedFace> = arc_stretch<Face>;
/// SphericalPolygon is bounded by the shared ARC_STRETCH_PLANE factor.
template <>
inline constexpr float arc_stretch<SphericalPolygon> = ARC_STRETCH_PLANE;
/// Line is bounded by the shared ARC_STRETCH_PLANE factor.
template <> inline constexpr float arc_stretch<Line> = ARC_STRETCH_PLANE;
/// Polyline is bounded by the shared ARC_STRETCH_PLANE factor.
template <size_t MAX_LINES>
inline constexpr float arc_stretch<Polyline<MAX_LINES>> = ARC_STRETCH_PLANE;
// Sector fold in the azimuthal-equidistant chart: the azimuth term carries
// polar/sin(polar), which the band's circumscribed-disc clamp keeps under 2.
/// PlanarPolygon's sector fold keeps the factor under 2.
template <> inline constexpr float arc_stretch<PlanarPolygon> = 2.0f;
/// Star's sector fold keeps the factor under 2.
template <> inline constexpr float arc_stretch<Star> = 2.0f;
// Flower has no disc clamp, and its fold axis lies on the surface.
/// Flower has no finite arc factor.
template <> inline constexpr float arc_stretch<Flower> = ARC_STRETCH_UNBOUNDED;
// The signed sector fold makes the child's distance jump at every sector
// boundary unless it is mirror-symmetric about the bisector.
/// AngularRepeat's sector fold has no finite arc factor.
template <typename Shape>
inline constexpr float arc_stretch<AngularRepeat<Shape>> =
    ARC_STRETCH_UNBOUNDED;
/// Union takes the loosest of its children's factors.
template <typename A, typename B>
inline constexpr float arc_stretch<Union<A, B>> =
    std::max(arc_stretch<A>, arc_stretch<B>);
/// SmoothUnion takes the loosest of its children's factors.
template <typename A, typename B>
inline constexpr float arc_stretch<SmoothUnion<A, B>> =
    std::max(arc_stretch<A>, arc_stretch<B>);
/// Intersection takes the loosest of its children's factors.
template <typename A, typename B>
inline constexpr float arc_stretch<Intersection<A, B>> =
    std::max(arc_stretch<A>, arc_stretch<B>);
/// Subtract takes the loosest of its children's factors.
template <typename A, typename B>
inline constexpr float arc_stretch<Subtract<A, B>> =
    std::max(arc_stretch<A>, arc_stretch<B>);

/**
 * @brief Append a scanline interval, trapping on overflow.
 * @tparam N Buffer capacity (deduced).
 * @param buf Per-row interval buffer to append to.
 * @param start Interval start column (float).
 * @param end Interval end column (float).
 */
template <size_t N>
HS_HOT_INLINE inline void push_interval(StaticCircularBuffer<Interval, N> &buf,
                                        float start, float end) {
  HS_CHECK(buf.try_push_back({start, end}),
           "SDF scanline interval buffer overflow in one row");
}

/**
 * @brief Insertion-sort an interval buffer in place by start coordinate.
 * @param buf Per-row interval buffer to sort in place.
 * @details Requires a linear buffer (head == 0).
 */
template <size_t N>
inline void sort_intervals_by_start(StaticCircularBuffer<Interval, N> &buf) {
  const size_t n = buf.size();
  if (n < 2)
    return;
  HS_CHECK(buf.is_linear(),
           "sort_intervals_by_start: raw linear indexing requires head==0");
  auto *data = &buf[0];
  for (size_t i = 1; i < n; ++i) {
    auto key = data[i];
    size_t j = i;
    while (j > 0 && data[j - 1].start > key.start) {
      data[j] = data[j - 1];
      --j;
    }
    data[j] = key;
  }
}

/**
 * @brief Wrap each interval start into [0, W) and split any span that crosses
 * the x=0 seam, appending the result to @p dst.
 * @tparam W Canvas width in columns.
 * @param src Source intervals in unwrapped column space (may straddle θ=0).
 * @param dst Destination buffer; must hold up to 2x the source span count (one
 *        span splits into at most two at the seam).
 * @details A span of length >= W is emitted as a single full-row [0, W)
 * span; spans already in [0, W) copy through unchanged.
 */
template <int W, size_t N, size_t M>
inline void
normalize_intervals_to_range(const StaticCircularBuffer<Interval, N> &src,
                             StaticCircularBuffer<Interval, M> &dst) {
  constexpr float WF = static_cast<float>(W);
  for (size_t i = 0; i < src.size(); ++i) {
    float len = src[i].end - src[i].start;
    HS_CHECK(len >= 0.0f,
             "normalize_intervals_to_range: interval end precedes start");
    if (len >= WF) {
      push_interval(dst, 0.0f, WF);
      continue;
    }
    const float s = math::wrap(src[i].start, WF);
    const float e = s + len;
    if (e <= WF) {
      push_interval(dst, s, e);
    } else {
      push_interval(dst, s, WF);
      push_interval(dst, 0.0f, e - WF);
    }
  }
}

/**
 * @brief Sort an interval buffer by start, then emit the union of overlapping
 * intervals via out(start, end).
 * @tparam N Buffer capacity (deduced).
 * @tparam OutputIt Sink type invoked as out(float start, float end).
 * @param merged Per-row interval buffer; sorted in place, merged spans go to out.
 * @param out Sink receiving each merged interval.
 * @details Precondition: `merged` is non-empty.
 */
template <size_t N, typename OutputIt>
inline void merge_intervals(StaticCircularBuffer<Interval, N> &merged,
                            OutputIt out) {
  sort_intervals_by_start(merged);
  HS_CHECK(merged.is_linear(),
           "merge_intervals: raw linear indexing requires head==0");
  auto *data = &merged[0];
  size_t n = merged.size();
  float cur_start = data[0].start;
  float cur_end = data[0].end;
  for (size_t i = 1; i < n; ++i) {
    if (data[i].start <= cur_end) {
      cur_end = std::max(cur_end, data[i].end);
    } else {
      out(cur_start, cur_end);
      cur_start = data[i].start;
      cur_end = data[i].end;
    }
  }
  out(cur_start, cur_end);
}

/**
 * @brief Folds a finite angle into [0, PI_F] using the TWO_PI_F period.
 * @param x Angle in radians (any finite value).
 * @return Folded angle in [0, PI_F].
 * @details Fold the sign, reduce mod TWO_PI_F, then reflect the upper half-period.
 * With an exact 2π period this is acos(cos(x)); the rounded floating-point period
 * makes the result differ from acosf(cosf(x)), especially for large angles.
 */
inline float fold_phi(float x) {
  x = fabsf(x);
  x = fmodf(x, math::TWO_PI_F);
  if (x > math::PI_F)
    x = math::TWO_PI_F - x;
  return x;
}

/** @brief A colatitude band as inclusive [phi_min, phi_max] bounds in [0, π].
 */
struct PhiBand {
  float phi_min; ///< Lower colatitude bound (radians).
  float phi_max; ///< Upper colatitude bound (radians).
};

/**
 * @brief Folds the endpoint colatitudes of a circle into a band.
 * @param center_phi Axis colatitude in [0, π] (radians).
 * @param target_angle Angular radius of the circle (radians, any sign or
 * magnitude).
 * @return {phi_min, phi_max}: sorted folded endpoint colatitudes.
 * @details In exact arithmetic, on the circle cos φ = cos(center_phi)cos(target_angle) −
 * sin(center_phi)sin(target_angle)cos ψ, so cos φ sweeps exactly
 * [cos(center_phi + target_angle), cos(center_phi − target_angle)] and the two
 * folded endpoints are its extremes; min/max orders them for a target_angle
 * outside [0, π]. Floating-point reduction uses fold_phi's rounded period.
 */
inline PhiBand fold_phi_band(float center_phi, float target_angle) {
  float p1 = fold_phi(center_phi - target_angle);
  float p2 = fold_phi(center_phi + target_angle);
  return {std::min(p1, p2), std::max(p1, p2)};
}
/**
 * @brief Vertical scanline bounds (inclusive min/max row index).
 */
struct Bounds {
  int y_min; ///< First row of the inclusive vertical bounds.
  int y_max; ///< Last row of the inclusive vertical bounds.
};

/** Bounds naming no row: y_min > y_max, so every row test rejects. */
inline constexpr Bounds BOUNDS_CULLED{1, 0};

/**
 * @brief Distinguishes culled shapes from bands a sweep can bring into view.
 * @tparam H Canvas height in rows.
 * @param bounds Clipped row bounds.
 * @return True for inverted bounds with both endpoints on the display.
 *         Off-display bands retain an endpoint outside the display.
 */
template <int H> constexpr bool names_no_shape(const Bounds &bounds) {
  return bounds.y_min > bounds.y_max && bounds.y_max >= 0 && bounds.y_min < H;
}

/**
 * @brief Result of a signed distance query.
 *
 * `dist` and `size` have fixed meanings; `t`, `raw_dist` and `aux` are
 * per-shape registers. The scan rasterizer copies them into the Fragment
 * registers unchanged: t -> Fragment::v0, raw_dist -> Fragment::v1,
 * aux -> Fragment::v3, size -> Fragment::size.
 *
 * Per-producer register semantics (a leaf built with ComputeUVs = false
 * reports t = 0; an initial bounds/cull miss reports dist = raw_dist =
 * FAR_SENTINEL with t = 0. A shape's later reach rejection may instead flow
 * through its normal result epilogue; DistortedRing's knot path, for example,
 * preserves t and reports `dist = FAR_SENTINEL - thickness`):
 *
 * | Producer          | dist (negative inside)     | t                | raw_dist         | size |
 * |-------------------|----------------------------|------------------|------------------|------|
 * | Ring              | centerline dist - thickness | Render::Ring progress in [0,1), measured from the phase origin | unsigned centerline distance | thickness |
 * | DistortedRing / FlatDistortedRing | displaced-centerline dist - thickness | Render::Ring progress in [0,1), measured from the phase origin | unsigned distance to the displaced centerline | thickness |
 * | Line              | segment dist - thickness   | 0                | unsigned angular distance to the arc segment | thickness |
 * | Polyline          | winning member's clipped dist (or non-negative miss clearance) | 0 | winning member's raw segment dist (or miss clearance) | winning thickness (or 1 on miss) |
 * | Polyline with ComputeUVs and one positive-weight, unclipped member | segment dist - thickness | 0 | unsigned angular distance to the arc segment | member thickness |
 * | Face              | signed edge distance; gnomonic plane units on a small face, radians on a large one (see PreparedFace::distance) | 0 | = dist | max(inradius, 0.25 × circumradius), in dist's metric |
 * | PlanarPolygon     | sign * max(polar*cos(local) - apothem, polar - circumradius) | polar / circumradius | polar angle from center | apothem |
 * | SphericalPolygon  | sign * max(angular distance to the nearest great-circle edge, polar - circumradius) | polar / circumradius | polar angle from center | circumradius |
 * | Star              | sign * max(folded edge half-plane distance, scan_dist - circumradius) | corner-frame azimuth turns in [0,1) from the first tip | polar angle from center | circumradius |
 * | Flower            | sign * -(polar*cos(local) - apothem) | scan_dist / circumradius | scan distance from the antipode | circumradius |
 *
 * Combinators forward a child's registers: Union/Intersection keep the
 * nearer/farther child's result verbatim; SmoothUnion keeps the nearer
 * child's and blends only dist; Subtract keeps the winner's, negating dist
 * and holding size to the minuend's when B wins; AngularRepeat reports the
 * child at the folded point (t is sector-local).
 * For mixed solidity, distance_mixed() selects by coverage. Union and
 * SmoothUnion keep the more covered child, Intersection the less covered.
 * Distance breaks ties in favor of the nearer or farther child respectively.
 *
 * `Polyline` reports the winning member index in `aux`, or -1 on a miss.
 * Other leaves report 0.
 */
struct DistanceResult {
  float dist; /**< Signed distance (negative inside); always this meaning. */
  float t;    /**< Per-shape register; see the register table. */
  float raw_dist;    /**< Per-shape register; see the register table. */
  float aux;         /**< Shader-visible per-shape register. */
  float size = 1.0f; /**< Size metric for AA-falloff normalization. */

  /**
   * @brief Default-constructs a result with size = 1 and the other members
   * uninitialized.
   */
  DistanceResult() = default;
  /**
   * @brief Packs the five per-pixel SDF outputs into a result.
   * @param d Signed distance (negative inside).
   * @param t_val Per-shape register; see the register table.
   * @param rd Per-shape unsigned or supplementary distance.
   * @param ax Per-shape auxiliary value.
   * @param sz Size metric for AA-falloff normalization.
   */
  DistanceResult(float d, float t_val, float rd, float ax, float sz)
      : dist(d), t(t_val), raw_dist(rd), aux(ax), size(sz) {}
};

/** @param size Shape size for antialiasing.
 * @return Far distances and zero phase and auxiliary values. */
HS_HOT_INLINE inline DistanceResult far_miss(float size) {
  return {FAR_SENTINEL, 0.0f, FAR_SENTINEL, 0.0f, size};
}

/**
 * @brief Evaluates a shape's two-argument distance() into a fresh result.
 * @tparam S Shape type exposing distance<ComputeUVs>(const Vector&,
 *         DistanceResult&).
 * @param shape Shape to sample.
 * @param p Point on sphere (normalized).
 * @return The shape's DistanceResult at p, with UVs computed.
 */
template <typename S>
inline DistanceResult distance_of(const S &shape, const math::Vector &p) {
  DistanceResult res;
  shape.template distance<true>(p, res);
  return res;
}

/**
 * @brief Structural fingerprint of a CSG-composable SDF shape: a static
 * is_solid flag.
 * @tparam T Candidate shape type.
 * @details is_solid selects the rasterizer's AA path. distance() and the
 * scanline members vary by render path and are not part of this contract.
 */
template <typename T>
concept SDFShape = requires {
  { T::is_solid } -> std::convertible_to<bool>;
};

/**
 * @brief Whether a shape's winning leaf may be solid at one sample and a stroke
 *        at another.
 * @tparam T Shape type.
 * @details True for a `Union`, `SmoothUnion` or `Intersection` whose children
 * differ in solidity or include a mixed child. `Subtract` follows its minuend
 * and `AngularRepeat` its child. A mixed shape has `is_solid` false and the
 * rasterizer resolves the AA path per sample through `distance_solidity`.
 */
template <typename T>
inline constexpr bool mixed_solidity = [] {
  if constexpr (requires { T::MIXED_SOLIDITY; })
    return T::MIXED_SOLIDITY;
  else
    return false;
}();

/**
 * @brief Evaluates a shape and reports the solidity of the leaf that decided
 *        the sample.
 * @tparam ComputeUVs Forwarded to distance().
 * @tparam S Shape type.
 * @tparam Cover Callable (const DistanceResult &, bool solid) -> float giving
 *         the coverage the rasterizer draws for a report of that solidity.
 * @param shape Shape to evaluate.
 * @param p Unit query direction.
 * @param res Output distance result.
 * @param cover Coverage of a report; a mixed combinator picks its winner by it.
 * @return Whether @p res takes the solid AA path.
 */
template <bool ComputeUVs, typename S, typename Cover>
inline bool distance_solidity(const S &shape, const math::Vector &p,
                              DistanceResult &res, const Cover &cover) {
  if constexpr (mixed_solidity<S>) {
    return shape.template distance_mixed<ComputeUVs>(p, res, cover);
  } else {
    shape.template distance<ComputeUVs>(p, res);
    return S::is_solid;
  }
}

/**
 * @brief The scan rasterizer's leaf contract: SDFShape plus the three methods
 * Scan::rasterize drives — vertical bounds, per-row horizontal intervals and a
 * distance evaluator.
 * @tparam T Candidate shape type.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 */
template <typename T, int W, int H>
concept ScanShape =
    SDFShape<T> && requires(const T &s, const math::Vector &p,
                            DistanceResult &r, void (*out)(float, float)) {
      { s.template get_vertical_bounds<H>() } -> std::convertible_to<Bounds>;
      {
        s.template get_horizontal_intervals<W, H>(0, out)
      } -> std::convertible_to<bool>;
      s.template distance<true>(p, r);
    };

/**
 * @brief Whether a shape builds a bounds proxy covering it swept by an arc.
 * @tparam T Candidate shape type.
 * @details `swept(arc)` returns a proxy, of the shape's own type or another,
 * whose vertical bounds and horizontal intervals cover every point within
 * `arc` of the shape; a scan reads only those.
 */
template <typename T>
concept SweptBounded = requires(const T &shape) { shape.swept(0.0f); };

/** @brief The bounds proxy a SweptBounded shape's swept() returns.
 * @tparam T SweptBounded shape type. */
template <typename T>
using SweptProxy = decltype(std::declval<const T &>().swept(0.0f));

/**
 * @brief Axis components plus its scan-plane projection: XZ-projection length
 * r_val and azimuth alpha_angle.
 */
struct AxisProjection {
  float nx;          ///< Axis or normal x-component.
  float ny;          ///< Axis or normal y-component.
  float nz;          ///< Axis z-component.
  float r_val;       ///< Length of the axis' XZ projection.
  float alpha_angle; ///< Azimuth of the XZ projection (radians).
};

/**
 * @brief Decomposes an axis into components and its scan-plane projection.
 * @param axis The axis vector.
 * @return Components nx/ny/nz, XZ-projection length r_val, azimuth alpha_angle.
 */
inline AxisProjection project_axis(const math::Vector &axis) {
  return {axis.x, axis.y, axis.z, sqrtf(axis.x * axis.x + axis.z * axis.z),
          atan2f(axis.z, axis.x)};
}

/**
 * @brief Scan-plane projection of a cap axis plus the latitude band the cap
 * spans.
 */
struct CapBounds {
  float ny;          ///< Axis or normal y-component.
  float r_val;       ///< Length of the axis' XZ projection.
  float alpha_angle; ///< Azimuth of the XZ projection (radians).
  float phi_min;     ///< Lower colatitude bound (radians).
  float phi_max;     ///< Upper colatitude bound (radians).
  float radius;      ///< Cap radius (radians).
  float cos_radius;  ///< Cosine of the cap radius.
  float sin_radius;  ///< Sine of the cap radius.
};

/**
 * @brief Projects a cap axis and derives its margin-widened latitude band.
 * @param axis The cap axis (normalized).
 * @param radius Angular radius of the cap (radians).
 * @param invert When true the shape fills the complement, which touches every
 *        row, so the band opens to the whole sphere.
 * @return Axis projection, the bounding band widened by BOUNDS_MARGIN_WIDE, and
 *         the cap radius with its cosine and sine.
 */
inline CapBounds cap_bounds(const math::Vector &axis, float radius,
                            bool invert) {
  AxisProjection ap = project_axis(axis);
  float center_phi = acosf(hs::clamp(ap.ny, -1.0f, 1.0f));
  float margin = radius + BOUNDS_MARGIN_WIDE;
  return {ap.ny,
          ap.r_val,
          ap.alpha_angle,
          invert ? 0.0f : std::max(0.0f, center_phi - margin),
          invert ? math::PI_F : std::min(math::PI_F, center_phi + margin),
          radius,
          cosf(radius),
          sinf(radius)};
}

/**
 * @brief Widens a bounding cap to cover its shape swept by an arc.
 * @param cap Cap covering the shape.
 * @param arc Largest arc any point of the shape moves (radians).
 * @return The cap with its radius and row band grown by @p arc.
 */
inline CapBounds swept_cap(const CapBounds &cap, float arc) {
  CapBounds out = cap;
  out.radius = fminf(cap.radius + arc, math::PI_F);
  out.phi_min = std::max(0.0f, cap.phi_min - arc);
  out.phi_max = std::min(math::PI_F, cap.phi_max + arc);
  out.cos_radius = cosf(out.radius);
  out.sin_radius = sinf(out.radius);
  return out;
}

/// Angle a cap or band grows by when re-centred on another axis, covering
/// the colatitude error bounded by math::FAST_ACOS_MAX_ERROR.
inline constexpr float MOVED_AXIS_SLACK =
    static_cast<float>(math::FAST_ACOS_MAX_ERROR);

/// Angular padding for ring coverage and candidate bounds, in radians.
inline constexpr float RING_ACOS_PAD =
    static_cast<float>(10.0 * math::FAST_ACOS_MAX_ERROR);

/**
 * @brief Azimuth an axis turns through about the canvas pole.
 * @param from Starting axis.
 * @param to Turned axis.
 * @return Signed change of atan2(z, x) from @p from to @p to, in [-pi, pi].
 * @details A small turn takes atan's odd series through t^7, with truncation
 * error below 1e-9 rad.
 */
inline float turned_azimuth(const math::Vector &from, const math::Vector &to) {
  const float s = from.x * to.z - from.z * to.x;
  const float c = from.x * to.x + from.z * to.z;
  if (c > 0.0f && fabsf(s) < 0.125f * c) {
    const float t = s / c;
    const float t2 = t * t;
    return t * (1.0f - t2 * (1.0f / 3.0f - t2 * (0.2f - t2 * (1.0f / 7.0f))));
  }
  return atan2f(s, c);
}

/** @brief Re-centred azimuth, including a polar starting axis.
 * @param alpha Starting azimuth, radians.
 * @param from Starting axis.
 * @param to New axis.
 * @return Azimuth of the new axis, radians. */
inline float moved_azimuth(float alpha, const math::Vector &from,
                           const math::Vector &to) {
  return from.x == 0.0f && from.z == 0.0f ? atan2f(to.z, to.x)
                                          : alpha + turned_azimuth(from, to);
}

/**
 * @brief Re-centres a bounding cap on another axis and grows it by an arc.
 * @param cap Cap covering the shape about @p from, radius at most PI / 2.
 * @param from The cap's own axis (unit).
 * @param axis New cap axis (unit).
 * @param arc Growth (radians), including MOVED_AXIS_SLACK.
 * @return A cap about @p axis of radius `cap.radius + arc`, whose cosine and
 *         sine bound cos(radius + arc) from below and sin(radius + arc) from
 *         above, with the latitude band widened to match.
 * @details sin(a) <= a and cos(a) >= 1 - a * a / 2 give the bounds without a
 * transcendental call.
 */
HS_HOT_FLASH_MEMBER inline CapBounds moved_cap(const CapBounds &cap,
                                               const math::Vector &from,
                                               const math::Vector &axis,
                                               float arc) {
  CapBounds out;
  out.ny = axis.y;
  out.r_val = sqrtf(axis.x * axis.x + axis.z * axis.z);
  out.alpha_angle = moved_azimuth(cap.alpha_angle, from, axis);
  const float center_phi = math::fast_acos(hs::clamp(axis.y, -1.0f, 1.0f));
  const float margin = cap.radius + BOUNDS_MARGIN_WIDE + arc;
  out.phi_min = std::max(0.0f, center_phi - margin);
  out.phi_max = std::min(math::PI_F, center_phi + margin);
  out.radius = cap.radius + arc;
  out.cos_radius =
      cap.cos_radius * (1.0f - 0.5f * arc * arc) - cap.sin_radius * arc;
  out.sin_radius = cap.sin_radius + cap.cos_radius * arc;
  return out;
}

/**
 * @brief Emit the single horizontal interval where a row crosses a spherical
 * cap of angular radius `acos(cos_cap)` centred on an axis whose projection
 * onto the scan plane is (ny, r_val, alpha_angle).
 *
 * @tparam W Canvas width in columns.
 * @tparam OutputIt Sink type invoked as out(float start, float end).
 * @param cos_cap cos of the cap's angular radius (cosf(circumradius) etc.).
 * @param ny y-component of the cap axis.
 * @param r_val Horizontal projection length of the cap axis.
 * @param alpha_angle Azimuth of the cap axis (radians).
 * @param cos_phi Cosine of the row's polar angle.
 * @param sin_phi Sine of the row's polar angle.
 * @param out Sink accepting (float start, float end).
 * @return false to request a full-width fallback scan, true if the (possibly
 *         empty) interval was handled.
 */
template <int W, typename OutputIt>
inline bool emit_cap_interval(float cos_cap, float ny, float r_val,
                              float alpha_angle, float cos_phi, float sin_phi,
                              OutputIt out) {
  if (r_val < MIN_HORIZONTAL_PROJ)
    return false;

  float denom = r_val * sin_phi;
  if (std::abs(denom) < INTERVAL_DENOM_EPS)
    return false;

  float C_min = (cos_cap - ny * cos_phi) / denom;
  if (C_min > 1.0f)
    return true; // Completely outside the cap
  if (C_min < -1.0f)
    return false; // Full scan fallback

  float d_alpha = math::fast_acos(C_min) + ANNULAR_ANGLE_PAD;
  float scale = W / math::TWO_PI_F;
  float x1 = floorf((alpha_angle - d_alpha) * scale);
  float x2 = ceilf((alpha_angle + d_alpha) * scale);
  out(x1, x2);
  return true;
}

/**
 * @brief Emit one scanline row of a cap-bounded leaf with a one-pixel cap pad.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 * @tparam OutputIt Sink type invoked as out(float start, float end).
 * @param sign +1 fills the shape, -1 its complement.
 * @param cos_cap Cosine of the bounding cap's angular radius.
 * @param sin_cap Sine of the bounding cap's angular radius.
 * @param ny y-component of the cap axis.
 * @param r_val Horizontal projection length of the cap axis.
 * @param alpha_angle Azimuth of the cap axis (radians).
 * @param y The row index.
 * @param out Sink accepting (float start, float end).
 * @return False to request a full-width fallback scan, true if the (possibly
 *         empty) interval was handled.
 * @details The complement wraps every row, so sign < 0 always requests the full
 * scan.
 */
template <int W, int H, typename OutputIt>
inline bool emit_padded_cap_row(float sign, float cos_cap, float sin_cap,
                                float ny, float r_val, float alpha_angle, int y,
                                OutputIt out) {
  if (sign < 0.0f)
    return false;
  math::TrigLUT<W, H>::ensure();
  // Column 1 of the theta LUT is one pixel of azimuth.
  const float cos_pad = math::TrigLUT<W, H>::cos_theta(1);
  // A cap padded past pi covers the sphere; cos turns back up there, so the
  // addition would report a cap tighter than the shape.
  const float cos_padded =
      cos_cap <= -cos_pad
          ? -1.0f
          : cos_cap * cos_pad - sin_cap * math::TrigLUT<W, H>::sin_theta[1];
  return emit_cap_interval<W>(cos_padded, ny, r_val, alpha_angle,
                              math::TrigLUT<W, H>::cos_phi[y],
                              math::TrigLUT<W, H>::sin_phi[y], out);
}

/**
 * @brief Map an angular band [phi_min, phi_max] (radians, polar angle) to the
 * inclusive scanline row range it covers, clipped to the canvas.
 * @param phi_min Lower polar-angle edge of the band (radians).
 * @param phi_max Upper polar-angle edge of the band (radians).
 * @param geometry Display latitude mapping.
 * @param height Canvas height in rows.
 * @return Inclusive row bounds, with y_min > y_max for an empty intersection.
 * @details Bounds round outward before clipping to physical rows.
 */
inline Bounds phi_bounds_to_rows(float phi_min, float phi_max,
                                 const math::LatitudeGeometry &geometry,
                                 int height) {
  int y_min =
      std::max(0, static_cast<int>(floorf(geometry.phi_to_row(phi_min))));
  int y_max = std::min(height - 1,
                       static_cast<int>(ceilf(geometry.phi_to_row(phi_max))));
  return {y_min, y_max};
}

/**
 * @brief Builds latitude geometry for an explicit pole-to-pole virtual grid.
 * @param virtual_height Rows spanning pole to pole.
 * @param height Physical canvas rows.
 * @return Latitude mapping of the physical rows onto the virtual grid.
 */
inline math::LatitudeGeometry virtual_grid_geometry(int virtual_height,
                                                    int height) {
  return math::LatitudeGeometry(
      height, 0.0f,
      math::pole_to_pole_south_phi(height, virtual_height - height));
}

/**
 * @brief Maps bounds using an explicit pole-to-pole virtual grid.
 * @param phi_min Lower polar-angle edge of the band (radians).
 * @param phi_max Upper polar-angle edge of the band (radians).
 * @param virtual_height Rows spanning pole to pole.
 * @param height Canvas height in rows.
 * @return Inclusive row bounds, with y_min > y_max for an empty intersection.
 */
inline Bounds phi_bounds_to_rows(float phi_min, float phi_max,
                                 int virtual_height, int height) {
  return phi_bounds_to_rows(
      phi_min, phi_max, virtual_grid_geometry(virtual_height, height), height);
}

/**
 * @brief Compile-time-H wrapper over the runtime phi-to-row conversion.
 * @tparam H Canvas height in rows.
 * @param phi_min Lower polar-angle edge of the band (radians).
 * @param phi_max Upper polar-angle edge of the band (radians).
 * @return Inclusive row bounds, with y_min > y_max for an empty intersection.
 */
template <int H>
inline Bounds phi_bounds_to_rows(float phi_min, float phi_max) {
  return phi_bounds_to_rows(phi_min, phi_max, math::LatitudeGeometry(H), H);
}

/**
 * @brief Clamp an annular band's edge cosines to the visible scan range and
 * return its angular half-extents.
 * @param cos_outer Great-circle cosine of the band's far edge.
 * @param cos_inner Great-circle cosine of the band's near edge.
 * @param ny y-component of the band axis.
 * @param cos_phi Cosine of the row's polar angle.
 * @param denom Row scale factor R·sinφ.
 * @param angle_min Output: smaller angular half-extent (radians from azimuth).
 * @param angle_max Output: larger angular half-extent (radians from azimuth).
 * @return False if the band misses this row; true with angles written
 * otherwise.
 * @details cos decreases with angle, so the larger cosine (cos_inner) yields
 * the smaller angle.
 */
inline bool annular_band_angles(float cos_outer, float cos_inner, float ny,
                                float cos_phi, float denom, float &angle_min,
                                float &angle_max) {
  float C_min = (cos_outer - ny * cos_phi) / denom;
  float C_max = (cos_inner - ny * cos_phi) / denom;
  float min_cos = std::max(-1.0f, C_min);
  float max_cos = std::min(1.0f, C_max);
  if (min_cos > max_cos)
    return false; // Empty row
  angle_min = math::fast_acos(max_cos) - ANNULAR_ANGLE_PAD;
  angle_max = math::fast_acos(min_cos) + ANNULAR_ANGLE_PAD;
  return true;
}

/**
 * @brief The horizontal scanline span(s) where a row crosses an annular band,
 * handling the two pole-wraparound degeneracies.
 * @tparam W Canvas width in columns.
 * @param cos_outer Great-circle cosine of the band's far edge.
 * @param cos_inner Great-circle cosine of the band's near edge.
 * @param ny y-component of the band axis.
 * @param cos_phi Cosine of the row's polar angle.
 * @param denom Row scale factor R·sinφ.
 * @param alpha_angle Azimuth of the band axis (radians).
 * @param spans Receives the spans, in unwrapped column space.
 * @return Span count: 0 for a missed row, 1 when the band touches the near or
 * far pole and its two arcs collapse, else 2.
 */
template <int W>
HS_NOINLINE_NOCLONE int
annular_band_spans(float cos_outer, float cos_inner, float ny, float cos_phi,
                   float denom, float alpha_angle, Interval (&spans)[2]) {
  float angle_min, angle_max;
  if (!annular_band_angles(cos_outer, cos_inner, ny, cos_phi, denom, angle_min,
                           angle_max))
    return 0;

  float scale = W / math::TWO_PI_F;
  float safe_threshold = math::TWO_PI_F / W;

  if (angle_min <= safe_threshold) {
    spans[0] = {floorf((alpha_angle - angle_max) * scale),
                ceilf((alpha_angle + angle_max) * scale)};
    return 1;
  }
  if (angle_max >= math::PI_F - safe_threshold) {
    spans[0] = {floorf((alpha_angle + angle_min) * scale),
                ceilf((alpha_angle + math::TWO_PI_F - angle_min) * scale)};
    return 1;
  }
  spans[0] = {floorf((alpha_angle - angle_max) * scale),
              ceilf((alpha_angle - angle_min) * scale)};
  spans[1] = {floorf((alpha_angle + angle_min) * scale),
              ceilf((alpha_angle + angle_max) * scale)};
  return 2;
}

/**
 * @brief Emit the horizontal scanline interval(s) where a row crosses an
 * annular band.
 * @tparam W Canvas width in columns.
 * @tparam OutputIt Sink type invoked as out(float start, float end).
 * @param cos_outer Great-circle cosine of the band's far edge.
 * @param cos_inner Great-circle cosine of the band's near edge.
 * @param ny y-component of the band axis.
 * @param cos_phi Cosine of the row's polar angle.
 * @param denom Row scale factor R·sinφ.
 * @param alpha_angle Azimuth of the band axis (radians).
 * @param out Sink accepting (float start, float end).
 * @details Emits nothing for a missed row; the caller reports the row handled
 * either way.
 */
template <int W, typename OutputIt>
inline void emit_annular_band(float cos_outer, float cos_inner, float ny,
                              float cos_phi, float denom, float alpha_angle,
                              OutputIt out) {
  Interval spans[2];
  const int count = annular_band_spans<W>(cos_outer, cos_inner, ny, cos_phi,
                                          denom, alpha_angle, spans);
  for (int i = 0; i < count; ++i)
    out(spans[i].start, spans[i].end);
}

} // namespace SDF
