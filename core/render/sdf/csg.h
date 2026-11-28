/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include "core/math/geometry.h"
#include "core/platform/constants.h"
#include "core/memory.h"
#include "core/containers/static_circular_buffer.h"
#include "core/render/sdf/common.h"

/**
 * @file csg.h
 * @brief The CSG operators that combine shapes and the AngularRepeat domain
 * fold.
 */

namespace SDF {

template <template <typename, typename> class Node, typename PA, typename PB>
struct SweptPair;
template <typename PS> struct SweptRepeat;

/** @brief Evaluates a child through its ordinary distance interface. */
struct DirectDistance {
  /**
   * @brief Forwards a distance query to the child shape.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @param shape Child shape to evaluate.
   * @param p Unit query direction.
   * @param res Output distance and shader registers.
   */
  template <bool ComputeUVs, typename Shape>
  void distance(const Shape &shape, const math::Vector &p,
                DistanceResult &res) const {
    shape.template distance<ComputeUVs>(p, res);
  }
};

/**
 * @brief Row bounds covering either child's band, padded and clamped.
 * @param a First child's band; culled when y_min > y_max.
 * @param b Second child's band, same convention.
 * @param pad Rows added on each side of the union.
 * @param max_y Highest row the result may name (inclusive).
 * @return Inclusive bounds over the padded union, clamped to [0, max_y], or
 *         BOUNDS_CULLED when both children are culled.
 * @details A culled child contributes nothing rather than dragging the union to
 * its sentinel rows.
 */
inline Bounds union_vertical_bounds(Bounds a, Bounds b, int pad, int max_y) {
  const bool a_culled = a.y_min > a.y_max;
  const bool b_culled = b.y_min > b.y_max;
  if (a_culled && b_culled)
    return BOUNDS_CULLED;
  const int lo = a_culled   ? b.y_min
                 : b_culled ? a.y_min
                            : std::min(a.y_min, b.y_min);
  const int hi = a_culled   ? b.y_max
                 : b_culled ? a.y_max
                            : std::max(a.y_max, b.y_max);
  return {std::max(0, lo - pad), std::min(max_y, hi + pad)};
}

/**
 * @brief Tests whether a row lies inside a band widened by @p pad rows.
 * @param b Band to test against; a culled band (y_min > y_max) holds no row.
 * @param y Row index.
 * @param pad Rows of slack allowed on each side.
 * @return True when y is within pad rows of the band.
 */
inline bool row_within_padded_band(Bounds b, int y, int pad) {
  return b.y_min <= b.y_max && y >= b.y_min - pad && y <= b.y_max + pad;
}

/**
 * @brief Keeps the more covered of two reports, the nearer on a tie.
 * @tparam Cover See distance_solidity.
 * @param res First report; receives the winner.
 * @param solid_a Whether the first report is solid.
 * @param res_b Second report.
 * @param solid_b Whether the second report is solid.
 * @param cover Coverage of a report.
 * @return Whether the winner is solid.
 */
template <typename Cover>
inline bool keep_covered(DistanceResult &res, bool solid_a,
                         const DistanceResult &res_b, bool solid_b,
                         const Cover &cover) {
  const float cover_a = cover(res, solid_a);
  const float cover_b = cover(res_b, solid_b);
  if (cover_a > cover_b || (cover_a == cover_b && res.dist < res_b.dist))
    return solid_a;
  res = res_b;
  return solid_b;
}

/**
 * @brief CSG Union operation (A + B), taking the minimum distance of two
 * shapes.
 * @tparam A First child shape type.
 * @tparam B Second child shape type.
 */
template <typename A, typename B> struct Union {
  const A &a; /**< First child shape. */
  const B &b; /**< Second child shape. */
  /** Whether the children's solidity differs, so the AA path is resolved per
   * sample. */
  static constexpr bool MIXED_SOLIDITY =
      mixed_solidity<A> || mixed_solidity<B> || A::is_solid != B::is_solid;
  /** Both children's solidity; false when it is mixed. */
  static constexpr bool is_solid = A::is_solid && !MIXED_SOLIDITY;

  static_assert(SDFShape<A> && SDFShape<B>,
                "CSG Union children must be SDF shapes (is_solid)");
  static_assert(
      sdf_max_spans<A>::value + sdf_max_spans<B>::value <=
          2 * INTERVAL_SPAN_CAP,
      "nested CSG union exceeds MergedIntervalBuffer capacity; flatten "
      "the union or raise INTERVAL_SPAN_CAP");

  /**
   * @brief Builds a union of two child shapes.
   * @param shape_a First child shape.
   * @param shape_b Second child shape.
   */
  Union(const A &shape_a, const B &shape_b) : a(shape_a), b(shape_b) {}

  /**
   * @brief Deleted constructors from a temporary child.
   * @details Both children are retained by reference and read on every pixel,
   * so binding a temporary would dangle from the first distance() call.
   */
  Union(const A &&, const B &) = delete;
  Union(const A &, const B &&) = delete;
  Union(const A &&, const B &&) = delete;

  /**
   * @brief Row bounds spanning the union of the children's bands.
   * @tparam H Canvas height in rows.
   * @return Inclusive row bounds covering either child.
   */
  template <int H> Bounds get_vertical_bounds() const {
    auto b1 = a.template get_vertical_bounds<H>();
    auto b2 = b.template get_vertical_bounds<H>();
    return union_vertical_bounds(b1, b2, 0, H - 1);
  }

  /**
   * @brief Bounds proxy covering the union swept by an arc.
   * @param arc Largest arc any point of the union moves (radians).
   * @return The union of the children's swept proxies.
   */
  auto swept(float arc) const
    requires(SweptBounded<A> && SweptBounded<B>)
  {
    return SweptPair<Union, SweptProxy<A>, SweptProxy<B>>(a.swept(arc),
                                                          b.swept(arc));
  }

  /**
   * @brief Emits the merged union of both children's intervals for one row.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True if the row was handled; false requests a full scan (whenever
   *         either child falls back).
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    ScratchScope scratch(scratch_arena_b);
    MergedIntervalBuffer &merged = scratch_spans<MergedIntervalBuffer>(scratch);

    // One child fell back to full width: the whole row needs the full scan, so
    // the merged buffer is discarded and B need not be evaluated.
    bool has_a = a.template get_horizontal_intervals<W, H>(
        y, [&](float start, float end) { push_interval(merged, start, end); });
    if (!has_a)
      return false;

    bool has_b = b.template get_horizontal_intervals<W, H>(
        y, [&](float start, float end) { push_interval(merged, start, end); });
    if (!has_b)
      return false;

    if (merged.is_empty())
      return true;

    // Emitted spans may straddle θ=0; the union merge is frame-tolerant.
    merge_intervals(merged, out);
    return true;
  }

  /**
   * @brief Signed distance to the union, writing the nearer child into res.
   * @tparam ComputeUVs Forwarded to each child's distance().
   * @param p Point on sphere (normalized).
   * @param res Output result; the nearer child's full result is kept.
   */
  template <bool ComputeUVs = true>
  void distance(const math::Vector &p, DistanceResult &res) const {
    distance_with_probes<ComputeUVs>(p, res, DirectDistance{},
                                     DirectDistance{});
  }

  /**
   * @brief Evaluates the combination through supplied child probes.
   * @tparam ComputeUVs Forwarded to each child's evaluator.
   * @param p Unit query direction.
   * @param res Combined distance result.
   * @param probe_a First child's distance evaluator.
   * @param probe_b Second child's distance evaluator.
   */
  template <bool ComputeUVs, typename ProbeA, typename ProbeB>
  void distance_with_probes(const math::Vector &p, DistanceResult &res,
                            const ProbeA &probe_a,
                            const ProbeB &probe_b) const {
    probe_a.template distance<ComputeUVs>(a, p, res);
    DistanceResult res_b;
    probe_b.template distance<ComputeUVs>(b, p, res_b);
    if (res.dist < res_b.dist)
      return;
    res = res_b;
  }

  /**
   * @brief Evaluates the union, keeping the child the rasterizer covers more.
   * @tparam ComputeUVs Forwarded to each child.
   * @tparam Cover See distance_solidity.
   * @param p Unit query direction.
   * @param res Output result; the winning child's full result.
   * @param cover Coverage of a child's report.
   * @return Whether the winning child is solid.
   * @details Equal coverage, including none, keeps the nearer child.
   */
  template <bool ComputeUVs, typename Cover>
  bool distance_mixed(const math::Vector &p, DistanceResult &res,
                      const Cover &cover) const
    requires MIXED_SOLIDITY
  {
    const bool solid_a = distance_solidity<ComputeUVs>(a, p, res, cover);
    DistanceResult res_b;
    const bool solid_b = distance_solidity<ComputeUVs>(b, p, res_b, cover);
    return keep_covered(res, solid_a, res_b, solid_b, cover);
  }
};

/**
 * @brief Smooth CSG Union using a polynomial smooth minimum (Inigo Quilez
 * smin).
 * @tparam A First child shape type.
 * @tparam B Second child shape type.
 * @details Blends child distance reports whose difference is below k.
 */
template <typename A, typename B> struct SmoothUnion {
  const A &a; /**< First child shape. */
  const B &b; /**< Second child shape. */
  float k;    /**< Blend width in child distance-report units. */
  /** Whether the children's solidity differs, so the AA path is resolved per
   * sample. */
  static constexpr bool MIXED_SOLIDITY =
      mixed_solidity<A> || mixed_solidity<B> || A::is_solid != B::is_solid;
  /** Both children's solidity; false when it is mixed. */
  static constexpr bool is_solid = A::is_solid && !MIXED_SOLIDITY;

  static_assert(SDFShape<A> && SDFShape<B>,
                "CSG SmoothUnion children must be SDF shapes (is_solid)");
  static_assert(
      sdf_max_spans<A>::value + sdf_max_spans<B>::value <=
          2 * INTERVAL_SPAN_CAP,
      "nested CSG smooth-union exceeds MergedIntervalBuffer capacity; "
      "flatten the union or raise INTERVAL_SPAN_CAP");
  static_assert(blends_smoothly<A> && blends_smoothly<B>,
                "CSG SmoothUnion children must report a signed distance "
                "outside their surface; a far-sentinel clamper welds to "
                "nothing, making this identical to Union");

  /**
   * @brief Builds a smooth union of two child shapes.
   * @param shape_a First child shape.
   * @param shape_b Second child shape.
   * @param smoothness Blend width k in child distance-report units.
   */
  SmoothUnion(const A &shape_a, const B &shape_b, float smoothness)
      : a(shape_a), b(shape_b), k(smoothness) {
    HS_CHECK(k > 0.0f, "SDF CSG: smoothness must be positive");
  }

  /**
   * @brief Deleted constructors from a temporary child.
   * @details Both children are retained by reference and read on every pixel,
   * so binding a temporary would dangle from the first distance() call.
   */
  SmoothUnion(const A &&, const B &, float) = delete;
  SmoothUnion(const A &, const B &&, float) = delete;
  SmoothUnion(const A &&, const B &&, float) = delete;

  /**
   * @brief Row bounds spanning both children's bands, padded by k.
   * @tparam H Canvas height in rows.
   * @return Inclusive row bounds expanded by k (converted to rows).
   */
  template <int H> Bounds get_vertical_bounds() const {
    auto b1 = a.template get_vertical_bounds<H>();
    auto b2 = b.template get_vertical_bounds<H>();
    return union_vertical_bounds(b1, b2, pad_rows<H>(), H - 1);
  }

  /**
   * @brief Bounds proxy covering the smooth union swept by an arc.
   * @param arc Largest arc any point of the union moves (radians).
   * @return The smooth union, at the same smoothness, of the children's swept
   *         proxies.
   */
  auto swept(float arc) const
    requires(SweptBounded<A> && SweptBounded<B>)
  {
    return SweptPair<SmoothUnion, SweptProxy<A>, SweptProxy<B>>(
        a.swept(arc), b.swept(arc), k);
  }

  /**
   * @brief Blend padding as a row count.
   * @tparam H Canvas height in rows.
   * @return k converted with the angular row scale, at least 1.
   */
  template <int H> int pad_rows() const {
    return std::max(1, static_cast<int>(ceilf(k * math::ROWS_PER_RADIAN<H>)));
  }

  /**
   * @brief Conservative union of the children's intervals, padded by k.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True if the row was handled; false (full scan) if either child
   *         falls back to full width, if neither child covers a row still
   *         within the weld's reach, or if the row lies within the blend's row
   *         reach of either child's band edge.
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    if (!math::TrigLUT<W, H>::initialized)
      math::TrigLUT<W, H>::init();
    const int pad = pad_rows<H>();
    const auto a_band = a.template get_vertical_bounds<H>();
    const auto near_edge = [y, pad](Bounds band) {
      return band.y_min <= band.y_max && (std::abs(y - band.y_min) <= pad ||
                                          std::abs(y - band.y_max) <= pad);
    };
    if (near_edge(a_band))
      return false;
    const auto b_band = b.template get_vertical_bounds<H>();
    if (near_edge(b_band))
      return false;
    ScratchScope scratch(scratch_arena_b);
    MergedIntervalBuffer &merged = scratch_spans<MergedIntervalBuffer>(scratch);
    // Angular padding k spans k/sin(phi) columns of azimuth; the
    // equatorial conversion under-covers toward the poles. Clamp to full width
    // where the latitude factor diverges.
    float sin_phi = math::TrigLUT<W, H>::sin_phi[y];
    float pad_px =
        sin_phi > INTERVAL_DENOM_EPS
            ? std::min(k * W / math::TWO_PI_F / sin_phi, static_cast<float>(W))
            : static_cast<float>(W);

    // One child fell back to full width: the whole row needs the full scan, so
    // the merged buffer is discarded and B need not be evaluated.
    bool has_a = a.template get_horizontal_intervals<W, H>(
        y, [&](float start, float end) {
          push_interval(merged, start - pad_px, end + pad_px);
        });
    if (!has_a)
      return false;

    bool has_b = b.template get_horizontal_intervals<W, H>(
        y, [&](float start, float end) {
          push_interval(merged, start - pad_px, end + pad_px);
        });
    if (!has_b)
      return false;

    if (merged.is_empty()) {
      // Neither child covers this row, but the weld bulges outside both bands:
      // a row within the blend reach needs a full scan.
      return !row_within_padded_band(a_band, y, pad) &&
             !row_within_padded_band(b_band, y, pad);
    }

    // Emitted spans may straddle θ=0; the union merge is frame-tolerant.
    merge_intervals(merged, out);
    return true;
  }

  /**
   * @brief Signed distance to the smooth union, writing into res.
   * @tparam ComputeUVs Forwarded to each child's distance().
   * @param p Point on sphere (normalized).
   * @param res Output result; the nearer child's result with its dist reduced
   * by the cubic smin blend term.
   * @note Only `dist` is blended across the weld; the auxiliary registers
   *       (`t`/`raw_dist`/`size`/UVs) snap to the nearer child, so a shader
   * keying off them sees a hard edge through the weld.
   * @warning Child metrics need not bound spherical clearance, so this
   *          operation supplies no sphere-tracing clearance guarantee;
   *          use it with scanline rasterization.
   */
  template <bool ComputeUVs = true>
  void distance(const math::Vector &p, DistanceResult &res) const {
    a.template distance<ComputeUVs>(p, res);
    DistanceResult res_b;
    b.template distance<ComputeUVs>(p, res_b);

    const float m = weld(res.dist, res_b.dist);

    if (res.dist < res_b.dist) {
      res.dist -= m;
    } else {
      res_b.dist -= m;
      res = res_b;
    }
  }

  /**
   * @brief Evaluates the smooth union, keeping the welded child the rasterizer
   *        covers more.
   * @tparam ComputeUVs Forwarded to each child.
   * @tparam Cover See distance_solidity.
   * @param p Unit query direction.
   * @param res Output result; the winning child's result with the weld term
   *        subtracted from its dist.
   * @param cover Coverage of a child's report.
   * @return Whether the winning child is solid.
   * @details Both reports are welded before the comparison; equal coverage,
   * including none, keeps the nearer child.
   */
  template <bool ComputeUVs, typename Cover>
  bool distance_mixed(const math::Vector &p, DistanceResult &res,
                      const Cover &cover) const
    requires MIXED_SOLIDITY
  {
    const bool solid_a = distance_solidity<ComputeUVs>(a, p, res, cover);
    DistanceResult res_b;
    const bool solid_b = distance_solidity<ComputeUVs>(b, p, res_b, cover);
    const float m = weld(res.dist, res_b.dist);
    res.dist -= m;
    res_b.dist -= m;
    return keep_covered(res, solid_a, res_b, solid_b, cover);
  }

  /**
   * @brief Cubic smooth-minimum term.
   * @param d_a First child's distance report.
   * @param d_b Second child's distance report.
   * @return Amount subtracted from the nearer report; zero once the reports
   *         differ by k or more.
   */
  float weld(float d_a, float d_b) const {
    const float h = fmaxf(k - std::abs(d_a - d_b), 0.0f) / k;
    return h * h * h * k * (1.0f / 6.0f);
  }
};

/**
 * @brief CSG Subtraction operation (A - B), computing max(A, -B).
 * @tparam A Minuend shape type (the shape carved into).
 * @tparam B Subtrahend shape type (the shape removed).
 */
template <typename A, typename B> struct Subtract {
  const A &a; /**< Minuend shape. */
  const B &b; /**< Subtrahend shape (removed from A). */
  static constexpr bool is_solid =
      A::is_solid; /**< Tracks the minuend; carving B never changes A's
                      solidity. */
  /** Whether the minuend's solidity is resolved per sample. */
  static constexpr bool MIXED_SOLIDITY = mixed_solidity<A>;

  static_assert(SDFShape<A> && SDFShape<B>,
                "CSG Subtract children must be SDF shapes (is_solid)");

  /**
   * @brief Builds a subtraction (shape_a minus shape_b).
   * @param shape_a Minuend shape.
   * @param shape_b Subtrahend shape.
   */
  Subtract(const A &shape_a, const B &shape_b) : a(shape_a), b(shape_b) {}

  /**
   * @brief Deleted constructors from a temporary child.
   * @details Both children are retained by reference and read on every pixel,
   * so binding a temporary would dangle from the first distance() call.
   */
  Subtract(const A &&, const B &) = delete;
  Subtract(const A &, const B &&) = delete;
  Subtract(const A &&, const B &&) = delete;

  /**
   * @brief Row bounds of the minuend (subtraction never grows the band).
   * @tparam H Canvas height in rows.
   * @return The minuend's inclusive row bounds.
   */
  template <int H> Bounds get_vertical_bounds() const {
    return a.template get_vertical_bounds<H>();
  }

  /**
   * @brief Bounds proxy covering the difference swept by an arc.
   * @param arc Largest arc any point of the difference moves (radians).
   * @return The minuend's swept proxy, which bounds the difference.
   */
  auto swept(float arc) const
    requires SweptBounded<A>
  {
    return a.swept(arc);
  }

  /**
   * @brief Emits the minuend's intervals unchanged.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True if the row was handled; false requests a full scan when A
   *         falls back.
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    return a.template get_horizontal_intervals<W, H>(y, out);
  }

  /**
   * @brief Signed distance to the subtraction, writing into res.
   * @tparam ComputeUVs Forwarded to each child's distance().
   * @param p Point on sphere (normalized).
   * @param res Output result; max(A, -B) with B's distance negated when it
   * wins, keeping A's size metric.
   * @note Across the carve edge only `dist` is negated and `size` is held to
   *       A's; `t`/`raw_dist`/`aux` stay B's own parametrization, so a shader
   *       keying off them sees a hard edge there. `raw_dist` is a per-shape
   *       unsigned or supplementary quantity, not a signed metric, so it is
   *       not negated with `dist`.
   * @note The carve edge is anti-aliased on one side only when B clamps to
   *       FAR_SENTINEL past its reject band (blends_smoothly == false): the
   *       sentinel loses the max, so the composite jumps from B's ramp to A's
   *       own distance unless B's reject margin exceeds the AA reach.
   */
  template <bool ComputeUVs = true>
  void distance(const math::Vector &p, DistanceResult &res) const {
    distance_with_probes<ComputeUVs>(p, res, DirectDistance{},
                                     DirectDistance{});
  }

  /**
   * @brief Evaluates the combination through supplied child probes.
   * @tparam ComputeUVs Forwarded to each child's evaluator.
   * @param p Unit query direction.
   * @param res Combined distance result.
   * @param probe_a First child's distance evaluator.
   * @param probe_b Second child's distance evaluator.
   */
  template <bool ComputeUVs, typename ProbeA, typename ProbeB>
  void distance_with_probes(const math::Vector &p, DistanceResult &res,
                            const ProbeA &probe_a,
                            const ProbeB &probe_b) const {
    probe_a.template distance<ComputeUVs>(a, p, res);
    DistanceResult res_b;
    probe_b.template distance<ComputeUVs>(b, p, res_b);
    carve(res, res_b);
  }

  /**
   * @brief Evaluates the subtraction over a minuend of mixed solidity.
   * @tparam ComputeUVs Forwarded to each child.
   * @tparam Cover See distance_solidity.
   * @param p Unit query direction.
   * @param res Output result; max(A, -B) as distance() reports it.
   * @param cover Coverage of a report, read by the minuend.
   * @return Whether the minuend's winning leaf is solid.
   */
  template <bool ComputeUVs, typename Cover>
  bool distance_mixed(const math::Vector &p, DistanceResult &res,
                      const Cover &cover) const
    requires MIXED_SOLIDITY
  {
    const bool solid = distance_solidity<ComputeUVs>(a, p, res, cover);
    DistanceResult res_b;
    b.template distance<ComputeUVs>(p, res_b);
    carve(res, res_b);
    return solid;
  }

private:
  /**
   * @brief Replaces the minuend's report with the negated subtrahend's where
   *        that is farther out.
   * @param res Minuend's report; receives max(A, -B).
   * @param res_b Subtrahend's report; its dist is negated when it wins.
   */
  static void carve(DistanceResult &res, DistanceResult &res_b) {
    if (-res_b.dist > res.dist) {
      // The AA branch normalizes over A's metric; the carve edge must not
      // widen to B's.
      const float size_a = res.size;
      res_b.dist = -res_b.dist;
      res = res_b;
      res.size = size_a;
    }
  }
};

/**
 * @brief CSG Intersection operation (A & B), taking the maximum distance.
 * @tparam A First child shape type.
 * @tparam B Second child shape type.
 */
template <typename A, typename B> struct Intersection {
  const A &a; /**< First child shape. */
  const B &b; /**< Second child shape. */
  /** Whether the children's solidity differs, so the AA path is resolved per
   * sample. */
  static constexpr bool MIXED_SOLIDITY =
      mixed_solidity<A> || mixed_solidity<B> || A::is_solid != B::is_solid;
  /** Both children's solidity; false when it is mixed. */
  static constexpr bool is_solid = A::is_solid && !MIXED_SOLIDITY;

  static_assert(SDFShape<A> && SDFShape<B>,
                "CSG Intersection children must be SDF shapes (is_solid)");
  // Each child is collected into an IntervalBuffer (cap INTERVAL_SPAN_CAP)
  // before the merge-sweep.
  static_assert(
      sdf_max_spans<A>::value <= INTERVAL_SPAN_CAP &&
          sdf_max_spans<B>::value <= INTERVAL_SPAN_CAP,
      "nested CSG Intersection child exceeds IntervalBuffer capacity; "
      "flatten the nesting or raise INTERVAL_SPAN_CAP");

  /**
   * @brief Builds an intersection of two child shapes.
   * @param shape_a First child shape.
   * @param shape_b Second child shape.
   */
  Intersection(const A &shape_a, const B &shape_b) : a(shape_a), b(shape_b) {}

  /**
   * @brief Deleted constructors from a temporary child.
   * @details Both children are retained by reference and read on every pixel,
   * so binding a temporary would dangle from the first distance() call.
   */
  Intersection(const A &&, const B &) = delete;
  Intersection(const A &, const B &&) = delete;
  Intersection(const A &&, const B &&) = delete;

  /**
   * @brief Row bounds of the overlap of the children's bands.
   * @tparam H Canvas height in rows.
   * @return Inclusive row bounds covered by both children.
   */
  template <int H> Bounds get_vertical_bounds() const {
    auto b1 = a.template get_vertical_bounds<H>();
    auto b2 = b.template get_vertical_bounds<H>();
    return {std::max(b1.y_min, b2.y_min), std::min(b1.y_max, b2.y_max)};
  }

  /**
   * @brief Bounds proxy covering the intersection swept by an arc.
   * @param arc Largest arc any point of the intersection moves (radians).
   * @return The intersection of the children's swept proxies, which contains
   *         the swept intersection.
   */
  auto swept(float arc) const
    requires(SweptBounded<A> && SweptBounded<B>)
  {
    return SweptPair<Intersection, SweptProxy<A>, SweptProxy<B>>(a.swept(arc),
                                                                 b.swept(arc));
  }

  /**
   * @brief Emits the per-row intersection of both children's intervals.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True if the row was handled; false (full scan) only when both
   *         children fall back to full width.
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    ScratchScope scratch(scratch_arena_b);
    IntervalBuffer &intervals_a = scratch_spans<IntervalBuffer>(scratch);
    IntervalBuffer &intervals_b = scratch_spans<IntervalBuffer>(scratch);

    bool has_a = a.template get_horizontal_intervals<W, H>(
        y, [&](float start, float end) {
          push_interval(intervals_a, start, end);
        });

    bool has_b = b.template get_horizontal_intervals<W, H>(
        y, [&](float start, float end) {
          push_interval(intervals_b, start, end);
        });

    // Both children fell back: the row is a full scan, and the protocol forbids
    // emitting anything alongside it.
    if (!has_a && !has_b)
      return false;

    // A fallback child bounds nothing, so the other child's spans still bound
    // the intersection; replay the buffer.
    if (!has_a) {
      for (size_t i = 0; i < intervals_b.size(); ++i)
        out(intervals_b[i].start, intervals_b[i].end);
      return true;
    }
    if (!has_b) {
      for (size_t i = 0; i < intervals_a.size(); ++i)
        out(intervals_a[i].start, intervals_a[i].end);
      return true;
    }

    if (intervals_a.is_empty() || intervals_b.is_empty())
      return true;

    // Split both children into a common [0, W) seam frame before merging;
    // splitting at most doubles the span count.
    constexpr size_t SEAM_SPLIT_CAP = 2 * INTERVAL_SPAN_CAP;
    static_assert(2 * sdf_max_spans<A>::value <= SEAM_SPLIT_CAP &&
                      2 * sdf_max_spans<B>::value <= SEAM_SPLIT_CAP,
                  "post-seam-split span count exceeds norm buffer capacity");
    using NormBuffer = StaticCircularBuffer<Interval, SEAM_SPLIT_CAP>;
    NormBuffer &norm_a = scratch_spans<NormBuffer>(scratch);
    NormBuffer &norm_b = scratch_spans<NormBuffer>(scratch);
    normalize_intervals_to_range<W>(intervals_a, norm_a);
    normalize_intervals_to_range<W>(intervals_b, norm_b);

    // The merge sweep requires both lists start-sorted; the seam split can
    // reorder them.
    sort_intervals_by_start(norm_a);
    sort_intervals_by_start(norm_b);

    size_t idx_a = 0;
    size_t idx_b = 0;

    while (idx_a < norm_a.size() && idx_b < norm_b.size()) {
      auto iv_a = norm_a[idx_a];
      auto iv_b = norm_b[idx_b];

      float start = std::max(iv_a.start, iv_b.start);
      float end = std::min(iv_a.end, iv_b.end);

      const bool point = iv_a.start == iv_a.end || iv_b.start == iv_b.end;
      if (start < end || (point && start == end)) {
        out(start, end);
      }

      if (iv_a.end < iv_b.end) {
        idx_a++;
      } else {
        idx_b++;
      }
    }

    return true;
  }

  /**
   * @brief Signed distance to the intersection, writing the farther child.
   * @tparam ComputeUVs Forwarded to each child's distance().
   * @param p Point on sphere (normalized).
   * @param res Output result; the farther child's full result is kept.
   */
  template <bool ComputeUVs = true>
  void distance(const math::Vector &p, DistanceResult &res) const {
    distance_with_probes<ComputeUVs>(p, res, DirectDistance{},
                                     DirectDistance{});
  }

  /**
   * @brief Evaluates the combination through supplied child probes.
   * @tparam ComputeUVs Forwarded to each child's evaluator.
   * @param p Unit query direction.
   * @param res Combined distance result.
   * @param probe_a First child's distance evaluator.
   * @param probe_b Second child's distance evaluator.
   */
  template <bool ComputeUVs, typename ProbeA, typename ProbeB>
  void distance_with_probes(const math::Vector &p, DistanceResult &res,
                            const ProbeA &probe_a,
                            const ProbeB &probe_b) const {
    probe_a.template distance<ComputeUVs>(a, p, res);
    DistanceResult res_b;
    probe_b.template distance<ComputeUVs>(b, p, res_b);
    if (res.dist > res_b.dist)
      return;
    res = res_b;
  }

  /**
   * @brief Evaluates the intersection, keeping the child the rasterizer covers
   *        less.
   * @tparam ComputeUVs Forwarded to each child.
   * @tparam Cover See distance_solidity.
   * @param p Unit query direction.
   * @param res Output result; the winning child's full result.
   * @param cover Coverage of a child's report.
   * @return Whether the winning child is solid.
   * @details Equal coverage, including none, keeps the farther child.
   */
  template <bool ComputeUVs, typename Cover>
  bool distance_mixed(const math::Vector &p, DistanceResult &res,
                      const Cover &cover) const
    requires MIXED_SOLIDITY
  {
    const bool solid_a = distance_solidity<ComputeUVs>(a, p, res, cover);
    DistanceResult res_b;
    const bool solid_b = distance_solidity<ComputeUVs>(b, p, res_b, cover);
    const float cover_a = cover(res, solid_a);
    const float cover_b = cover(res_b, solid_b);
    if (cover_a < cover_b || (cover_a == cover_b && res.dist > res_b.dist))
      return solid_a;
    res = res_b;
    return solid_b;
  }
};

/**
 * @brief Angular domain repetition modifier.
 * @tparam Shape The child shape type being repeated.
 * @details Folds the azimuthal angle to create N copies of a shape around an
 * arbitrary axis for constant cost (a single distance evaluation).
 * Place the child within the canonical wedge centered on the derived u axis,
 * with azimuth in [-sector/2, sector/2]. Geometry outside that wedge is clipped.
 *
 * distance() evaluates the child at the folded point, so the child's
 * registers (t / Fragment::v0) keep the child's own meaning and every copy
 * reuses the child's full range.
 */
template <typename Shape> struct AngularRepeat {
  const Shape &shape; /**< Child shape being repeated. */
  math::Vector axis;  ///< Rotation axis (unit length).
  math::Vector u;     ///< Unit vector perpendicular to the axis.
  math::Vector w;     ///< cross(axis, u).
  int repetitions;    /**< Number of copies around the axis. */
  float sector;       /**< Angular width of one sector, 2*PI / repetitions. */
  float reciprocal_sector; /**< 1 / sector, for the per-pixel fold. */
  static constexpr bool is_solid =
      Shape::is_solid; /**< Matches the child's solidity. */
  /** Whether the child's solidity is resolved per sample. */
  static constexpr bool MIXED_SOLIDITY = mixed_solidity<Shape>;

  static_assert(SDFShape<Shape>,
                "AngularRepeat child must be an SDF shape (is_solid)");

  /**
   * @brief Repeats the shape around an arbitrary axis.
   * @param s Child shape to repeat.
   * @param reps Number of copies (must be > 0).
   * @param ax Rotation axis (unit length).
   */
  AngularRepeat(const Shape &s, int reps, const math::Vector &ax)
      : shape(s), axis(ax), repetitions(reps),
        sector(math::TWO_PI_F / static_cast<float>(reps)),
        reciprocal_sector(static_cast<float>(reps) / math::TWO_PI_F) {
    HS_CHECK(reps > 0, "SDF CSG: repetition count must be positive");
    HS_CHECK(fabsf(ax.length() - 1.0f) < 1e-3f,
             "SDF CSG: repetition axis must be unit length");
    // Perpendicular plane by Gram-Schmidt against the less parallel body axis.
    const math::Vector ref = (fabsf(ax.y) < 0.9f) ? math::Y_AXIS : math::X_AXIS;
    u = ref - ax * math::dot(ref, ax);
    u = u * (1.0f / u.length());
    w = math::cross(ax, u);
  }

  /**
   * @brief Repeats the shape around the Y-axis.
   * @param s Child shape to repeat.
   * @param reps Number of copies (must be > 0).
   */
  AngularRepeat(const Shape &s, int reps)
      : AngularRepeat(s, reps, math::Vector(0, 1, 0)) {}

  /**
   * @brief Deleted constructors from a temporary child.
   * @details The child is retained by reference and read on every pixel, so
   * binding a temporary would dangle from the first distance() call. The axis
   * is copied, so a temporary Vector stays legal.
   */
  AngularRepeat(const Shape &&, int, const math::Vector &) = delete;
  AngularRepeat(const Shape &&, int) = delete;

  /**
   * @brief Reports whether the fold axis is Y closely enough for the cull.
   * @return True when the axis' off-Y components are within the tolerated tilt.
   * @details Gates on the components perpendicular to Y, independent of the
   * axis' normalization.
   */
  bool folds_about_y() const {
    return axis.x * axis.x + axis.z * axis.z <= ANGULAR_REPEAT_Y_AXIS_TOL_SQ;
  }

  /**
   * @brief Row bounds for the repeated shape.
   * @tparam H Canvas height in rows.
   * @return The child's band for a Y-axis fold; the full canvas otherwise.
   */
  template <int H> Bounds get_vertical_bounds() const {
    // Only a Y-axis fold preserves latitude; any other axis sweeps latitudes
    // the child never occupies, so its band cannot bound the copies and every
    // row must be scanned.
    if (!folds_about_y())
      return {0, H - 1};
    return shape.template get_vertical_bounds<H>();
  }

  /**
   * @brief Bounds proxy covering the repetition swept by an arc.
   * @param arc Largest arc any point of the repetition moves (radians).
   * @return The child's swept proxy repeated alike; turning about the axis
   *         keeps distances, so its copies cover the swept copies.
   */
  auto swept(float arc) const
    requires SweptBounded<Shape>
  {
    return SweptRepeat<SweptProxy<Shape>>(shape.swept(arc), repetitions, axis);
  }

  /**
   * @brief Replays the child's spans once per copy for a Y-axis fold.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True when the emitted spans describe the row; false requests a
   *         full scan.
   * @details A Y-axis fold shifts azimuth by whole sectors and holds latitude,
   * so replaying every child span at every multiple of W / repetitions covers a
   * superset of the copies' columns. Any other axis falls back to a full scan.
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    if (!folds_about_y())
      return false;

    ScratchScope scratch(scratch_arena_b);
    IntervalBuffer &child = scratch_spans<IntervalBuffer>(scratch);
    bool overflow = false;
    bool handled = shape.template get_horizontal_intervals<W, H>(
        y, [&](float start, float end) {
          if (child.is_full())
            overflow = true;
          else
            child.push_back({start, end});
        });
    // Nothing is emitted before every fallback below: the protocol pairs a
    // false return with an empty emission.
    if (!handled || overflow)
      return false;
    if (child.is_empty())
      return true;
    if (child.size() * static_cast<size_t>(repetitions) >
        ANGULAR_REPEAT_SPAN_CAP)
      return false;

    const float step = static_cast<float>(W) / static_cast<float>(repetitions);
    const float PAD = 1.0f + ANGULAR_REPEAT_FOLD_SLOP * static_cast<float>(W) /
                                 math::TWO_PI_F;
    for (size_t i = 0; i < child.size(); ++i)
      // Copies of a span this wide abut, covering every column anyway.
      if (child[i].end - child[i].start + 2.0f * PAD >= step)
        return false;

    for (size_t i = 0; i < child.size(); ++i)
      for (int k = 0; k < repetitions; ++k) {
        const float shift = static_cast<float>(k) * step;
        out(child[i].start + shift - PAD, child[i].end + shift + PAD);
      }
    return true;
  }

  /**
   * @brief Folds p into one sector and evaluates the child, writing into res.
   * @tparam ComputeUVs Forwarded to the child's distance().
   * @param p Point on sphere (normalized).
   * @param res Output result of the child at the folded point; its UV
   *        registers are sector-local (t resets at each sector boundary).
   * @note The folded distance is exact only while the child stays inside one
   *       sector; a child crossing a boundary over-estimates near it.
   */
  template <bool ComputeUVs = true>
  void distance(const math::Vector &p, DistanceResult &res) const {
    shape.template distance<ComputeUVs>(fold(p), res);
  }

  /**
   * @brief Folds p into one sector and evaluates a child of mixed solidity.
   * @tparam ComputeUVs Forwarded to the child.
   * @tparam Cover See distance_solidity.
   * @param p Point on sphere (normalized).
   * @param res Output result of the child at the folded point.
   * @param cover Coverage of a report, read by the child.
   * @return Whether the child's winning leaf is solid.
   */
  template <bool ComputeUVs, typename Cover>
  bool distance_mixed(const math::Vector &p, DistanceResult &res,
                      const Cover &cover) const
    requires MIXED_SOLIDITY
  {
    return distance_solidity<ComputeUVs>(shape, fold(p), res, cover);
  }

  /**
   * @brief Rotates p about the axis into the canonical sector.
   * @param p Point on sphere (normalized).
   * @return The point at p's height along the axis whose azimuth about it is
   *         folded into [-sector/2, sector/2].
   */
  math::Vector fold(const math::Vector &p) const {
    float local_u = p.x * u.x + p.y * u.y + p.z * u.z;
    float local_v = p.x * axis.x + p.y * axis.y + p.z * axis.z;
    float local_w = p.x * w.x + p.y * w.y + p.z * w.z;

    const float theta = basis_azimuth(p, u, w, 0.0f);

    float folded_theta =
        centered_sector_angle(theta, sector, reciprocal_sector);

    float r = sqrtf(local_u * local_u + local_w * local_w);
    float fu = r * math::fast_cosf(folded_theta);
    float fw = r * math::fast_sinf(folded_theta);

    return math::Vector(fu * u.x + local_v * axis.x + fw * w.x,
                        fu * u.y + local_v * axis.y + fw * w.y,
                        fu * u.z + local_v * axis.z + fw * w.z);
  }
};

/**
 * @brief Bounds proxy of a two-child CSG node over its children's swept
 *        proxies.
 * @tparam Node The node's template.
 * @tparam PA First child's swept proxy type.
 * @tparam PB Second child's swept proxy type.
 * @details Owns the child proxies and applies the node's own bounds rule to
 * them; a copy rebinds its node to its own children. Only the bounds are read.
 */
template <template <typename, typename> class Node, typename PA, typename PB>
struct SweptPair {
  /** @brief The node's solidity. */
  static constexpr bool is_solid = Node<PA, PB>::is_solid;
  /** @brief Whether the node's solidity is resolved per sample. */
  static constexpr bool MIXED_SOLIDITY = mixed_solidity<Node<PA, PB>>;
  /** @brief Whether the node blends, for a smooth-union parent. */
  static constexpr bool BLENDS_SMOOTHLY = blends_smoothly<Node<PA, PB>>;

  PA a;              ///< First child's proxy.
  PB b;              ///< Second child's proxy.
  float k;           ///< The node's smoothness; read only by SmoothUnion.
  Node<PA, PB> node; ///< The node over the owned proxies.

  /**
   * @brief Builds the node over copies of the child proxies.
   * @param pa First child's proxy.
   * @param pb Second child's proxy.
   * @param smoothness The node's smoothness, for SmoothUnion.
   */
  SweptPair(const PA &pa, const PB &pb, float smoothness = 0.0f)
      : a(pa), b(pb), k(smoothness), node(build(a, b, k)) {}

  /**
   * @brief Copies the child proxies and rebuilds the node over the copies.
   * @param other Proxy to copy.
   */
  SweptPair(const SweptPair &other) : SweptPair(other.a, other.b, other.k) {}

  /** @brief Not assignable: the node is bound to this proxy's children. */
  SweptPair &operator=(const SweptPair &) = delete;

  /**
   * @brief The node's row bounds over the swept children.
   * @tparam H Canvas height in rows.
   * @return Inclusive row bounds.
   */
  template <int H> Bounds get_vertical_bounds() const {
    return node.template get_vertical_bounds<H>();
  }

  /**
   * @brief The node's intervals over the swept children for one row.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True if the row was handled; false requests a full scan.
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    return node.template get_horizontal_intervals<W, H>(y, out);
  }

private:
  /**
   * @brief The node over two children.
   * @param pa First child.
   * @param pb Second child.
   * @param smoothness Smoothness, passed to a node that takes one.
   * @return The node.
   */
  static Node<PA, PB> build(const PA &pa, const PB &pb, float smoothness) {
    if constexpr (std::is_constructible_v<Node<PA, PB>, const PA &, const PB &,
                                          float>)
      return Node<PA, PB>(pa, pb, smoothness);
    else
      return Node<PA, PB>(pa, pb);
  }
};

/**
 * @brief Bounds proxy of an AngularRepeat over its child's swept proxy.
 * @tparam PS The child's swept proxy type.
 * @details Owns the child proxy; a copy rebinds its repetition to its own
 * child. Only the bounds are read.
 */
template <typename PS> struct SweptRepeat {
  /** @brief The child's solidity. */
  static constexpr bool is_solid = PS::is_solid;
  /** @brief Whether the child's solidity is resolved per sample. */
  static constexpr bool MIXED_SOLIDITY = mixed_solidity<PS>;
  /** @brief Whether the repetition blends, for a smooth-union parent. */
  static constexpr bool BLENDS_SMOOTHLY = blends_smoothly<PS>;

  PS child;               ///< The child's proxy.
  AngularRepeat<PS> node; ///< The repetition over the owned proxy.

  /**
   * @brief Repeats a copy of the child proxy.
   * @param ps The child's proxy.
   * @param reps Number of copies.
   * @param axis Rotation axis (unit length).
   */
  SweptRepeat(const PS &ps, int reps, const math::Vector &axis)
      : child(ps), node(child, reps, axis) {}

  /**
   * @brief Copies the child proxy and repeats the copy.
   * @param other Proxy to copy.
   */
  SweptRepeat(const SweptRepeat &other)
      : SweptRepeat(other.child, other.node.repetitions, other.node.axis) {}

  /** @brief Not assignable: the repetition is bound to this proxy's child. */
  SweptRepeat &operator=(const SweptRepeat &) = delete;

  /**
   * @brief The repetition's row bounds over the swept child.
   * @tparam H Canvas height in rows.
   * @return Inclusive row bounds.
   */
  template <int H> Bounds get_vertical_bounds() const {
    return node.template get_vertical_bounds<H>();
  }

  /**
   * @brief The repetition's intervals over the swept child for one row.
   * @tparam W Canvas width in columns.
   * @tparam H Canvas height in rows.
   * @tparam OutputIt Sink type invoked as out(float start, float end).
   * @param y The row index.
   * @param out Sink accepting (float start, float end).
   * @return True if the row was handled; false requests a full scan.
   */
  template <int W, int H, typename OutputIt>
  bool get_horizontal_intervals(int y, OutputIt out) const {
    return node.template get_horizontal_intervals<W, H>(y, out);
  }
};

/// A swept CSG proxy emits what its node does.
template <template <typename, typename> class Node, typename PA, typename PB>
struct sdf_max_spans<SweptPair<Node, PA, PB>> {
  /// Max spans per row.
  static constexpr size_t value = sdf_max_spans<Node<PA, PB>>::value;
};
/// A swept repetition emits what a repetition does.
template <typename PS> struct sdf_max_spans<SweptRepeat<PS>> {
  /// Max spans per row.
  static constexpr size_t value = ANGULAR_REPEAT_SPAN_CAP;
};

} // namespace SDF
