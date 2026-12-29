/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file march.h
 * @brief Bounded verified surface searches. */

#include <cfloat>
#include <cmath>
#include "core/platform/attributes.h"
#include "core/render/ray/contract.h"

namespace Raycast {

/** @brief Fraction of a safe distance bound taken per step. */
inline constexpr float STEP_SAFETY = 0.9f;
/** @brief Sphere-trace step overrelaxation; 1 is the conservative march. */
inline constexpr float OVERRELAX_OMEGA = 1.3f;
/** @brief Fraction of the AA width accepted as a surface hit. */
inline constexpr float HIT_FRACTION = 0.02f;
/** @brief Minimum forward step in world units. */
inline constexpr float MIN_STEP = 1e-5f;

/**
 * @brief Shared bounded progress driver; false ends the current policy.
 * @tparam Step Callable `bool()`.
 * @param limit Maximum step calls.
 * @param step Advances one step; false stops early.
 */
template <typename Step>
HS_HOT_INLINE inline void march_steps(int limit, Step &&step) {
  for (int i = 0; i < limit; ++i)
    if (!step())
      break;
}

/**
 * @brief Steps a point along a direction.
 * @param p Start point.
 * @param direction Step direction.
 * @param step Step length along `direction`.
 * @return `p + direction * step`.
 */
HS_HOT_INLINE inline math::Vector
advance(const math::Vector &p, const math::Vector &direction, float step) {
  return math::Vector(p.x + direction.x * step, p.y + direction.y * step,
                      p.z + direction.z * step);
}

/** @brief True when two consecutive unbounding spheres leave a gap, so the
 * step between their centres crossed unbounded space.
 * @param radius Unbounding radius at the current sample.
 * @param prev_radius Unbounding radius at the previous sample.
 * @param step Distance between the two samples.
 * @return True when the spheres leave a gap. */
HS_HOT_INLINE inline bool spheres_disjoint(float radius, float prev_radius,
                                           float step) {
  return radius + prev_radius < step;
}

HS_O3_BEGIN
/** @brief Finds the closest sampled approach along a sphere-traced ray.
 * @details Steps are overrelaxed by `overrelaxation` until one overshoots;
 * the march then rewinds to the previous sample's bound and continues
 * unrelaxed. Stops on a hit within a small fraction of `aa_width`, or at the
 * first non-approaching sample once the closest approach is within
 * `aa_width`.
 * @tparam Shape Type exposing `float distance(const math::Vector&)`.
 * @param shape Signed distance field, in its local frame.
 * @param origin Ray origin, local frame.
 * @param direction Unit ray direction, local frame.
 * @param end_t Parameter past which the march stops.
 * @param max_steps Step budget.
 * @param aa_width Anti-aliasing width, in distance units.
 * @param closest_local Receives the local point of the closest approach, or
 * the origin when nothing was sampled.
 * @param overrelaxation Initial step overrelaxation factor.
 * @return Signed distance at the closest sampled approach, or `FLT_MAX` when
 * nothing was sampled.
 */
template <typename Shape>
HS_HOT_INLINE inline float
closest_approach(const Shape &shape, const math::Vector &origin,
                 const math::Vector &direction, float end_t, int max_steps,
                 float aa_width, math::Vector &closest_local,
                 float overrelaxation = OVERRELAX_OMEGA) {
  float t = 0.0f;
  math::Vector local_p = origin;
  closest_local = origin;
  float closest_d = FLT_MAX;
  float omega = overrelaxation;
  float prev_r = 0.0f;
  float step_len = 0.0f;
  march_steps(max_steps, [&]() HS_HOT_INLINE {
    if (t > end_t) {
      if (omega <= 1.0f)
        return false;
      const float conservative = fmaxf(prev_r * STEP_SAFETY, MIN_STEP);
      const float rewind = conservative - step_len;
      t += rewind;
      if (!(t <= end_t))
        return false;
      local_p = advance(local_p, direction, rewind);
      omega = 1.0f;
    }
    float d = shape.distance(local_p);
    float r = d < 0.0f ? -d : d;
    if (omega > 1.0f && spheres_disjoint(r, prev_r, step_len)) {
      const float rewind = prev_r - step_len;
      t += rewind;
      local_p = advance(local_p, direction, rewind);
      omega = 1.0f;
      prev_r = 0.0f;
      step_len = 0.0f;
      return true;
    }
    prev_r = r;
    if (d < closest_d) {
      closest_d = d;
      closest_local = local_p;
      const bool hit = closest_d <= aa_width * HIT_FRACTION;
      if (hit)
        return false;
    } else {
      const bool leaving_graze = closest_d < aa_width;
      if (leaving_graze)
        return false;
    }
    step_len = fmaxf(d * STEP_SAFETY * omega, MIN_STEP);
    t += step_len;
    local_p = advance(local_p, direction, step_len);
    return true;
  });
  return closest_d;
}
HS_O3_END

/**
 * @brief Whether a value is finite and nonnegative.
 * @param value Value to test.
 * @return True for finite value >= 0.
 */
HS_HOT_INLINE inline bool finite_nonnegative(float value) {
  return finite(value) && value >= 0.0f;
}

/**
 * @brief Whether a query sample has a finite field and usable clearance.
 * @param sample Sample to test.
 * @return True for a finite field and finite nonnegative clearance.
 */
inline bool valid_sample(const QuerySample &sample) {
  return finite(sample.field) && finite_nonnegative(sample.clearance);
}

/**
 * @brief Whether a footprint's angular span and radial start are finite and
 * nonnegative.
 * @param footprint Footprint to test.
 * @return True for a usable footprint.
 */
HS_HOT_INLINE inline bool valid_footprint(const Footprint &footprint) {
  return finite_nonnegative(footprint.angular_span) &&
         finite_nonnegative(footprint.radial_start);
}

/** @brief True when `limits` has a positive tolerance that `guarantees`
 * verifies boundaries within.
 * @param limits Trace limits carrying the tolerance.
 * @param guarantees Query error guarantees.
 * @return True when the tolerance is verifiable. */
HS_HOT_INLINE inline bool
tolerance_verifiable(const TraceLimits &limits,
                     const QueryCapabilities &guarantees) {
  return finite(limits.position_tolerance) &&
         limits.position_tolerance > 0.0f &&
         finite_nonnegative(guarantees.error) &&
         guarantees.error < limits.position_tolerance;
}

/** @brief True when `guarantees` can sphere-trace and verify from a start on
 * the given side of the boundary.
 * @param guarantees Query capability guarantees.
 * @param inside True for a start inside the boundary.
 * @return True when tracing from that side is supported. */
HS_HOT_INLINE inline bool can_start(const QueryCapabilities &guarantees,
                                    bool inside) {
  return (inside ? guarantees.interior_clearance
                 : guarantees.exterior_clearance) &&
         guarantees.surface_verification;
}

/** @brief Finds one verified boundary; proximity never creates coverage.
 * @details The footprint is validated and reserved for coverage-aware queries.
 * @tparam Query Distance query exposing capabilities() and sampling.
 * @param query Field to search.
 * @param ray Ray and parameter interval.
 * @param footprint Pixel cone footprint.
 * @param limits Step, refinement, and tolerance budgets.
 * @return Status, counters, and the verified surface when found.
 */
template <typename Query>
HS_HOT_FLASH_MEMBER TraceResult surface_search(const Query &query,
                                               const Ray &ray,
                                               const Footprint &footprint,
                                               const TraceLimits &limits = {}) {
  TraceResult result;
  if constexpr (requires { query.valid(); }) {
    if (!query.valid()) {
      result.status = TraceStatus::INVALID_QUERY;
      return result;
    }
  }
  const auto guarantees = query.capabilities();
  if (!ray.valid() || !valid_footprint(footprint) ||
      !tolerance_verifiable(limits, guarantees)) {
    result.status = TraceStatus::INVALID_QUERY;
    return result;
  }
  if constexpr (requires { query.check_trace_preconditions(); })
    query.check_trace_preconditions();
  result.status = TraceStatus::BUDGET_EXHAUSTED;
  if (limits.max_layers <= 0)
    return result;
  float t = ray.interval.near;
  QuerySample sample;
  bool sample_ready = false;
  bool first = true;
  bool inside = false;
  auto stop = [&](TraceStatus status) HS_HOT_INLINE {
    result.status = status;
    return false;
  };
  auto emit = [&](float position, const QuerySample &hit) HS_HOT_INLINE {
    result.has_surface = true;
    result.counters.layers = 1;
    result.contribution.t = position;
    result.contribution.material = hit.material;
    result.contribution.feature = hit.feature;
    result.contribution.verified = true;
    return stop(TraceStatus::SURFACE);
  };
  auto evaluate = [&](float position, QuerySample &out) HS_HOT_FLASH_MEMBER {
    if (result.counters.queries >= limits.max_queries)
      return stop(TraceStatus::BUDGET_EXHAUSTED);
    out = query.sample(ray.at(position));
    ++result.counters.queries;
    if (!valid_sample(out))
      return stop(TraceStatus::INVALID_QUERY);
    return true;
  };
  auto keeps_start_side = [&]() HS_HOT_INLINE {
    const bool sample_inside = sample.field < 0.0f;
    if (first) {
      first = false;
      inside = sample_inside;
      if (!can_start(guarantees, inside))
        return stop(TraceStatus::UNSUPPORTED_START);
      return true;
    }
    if (sample_inside != inside)
      return stop(TraceStatus::INVALID_QUERY);
    return true;
  };
  // Only this tolerance-sized interval may contain uncleared roots.
  auto refine = [&]() HS_HOT_INLINE {
    if (result.counters.refinements >= limits.max_refinements)
      return stop(TraceStatus::UNRESOLVED);
    const float probe_t =
        fminf(t + limits.position_tolerance, ray.interval.far);
    if (!(probe_t > t))
      return stop(TraceStatus::UNRESOLVED);
    QuerySample probe;
    ++result.counters.refinements;
    if (!evaluate(probe_t, probe))
      return false;
    if (probe.boundary)
      return emit(probe_t, probe);
    if ((probe.field < 0.0f) != inside)
      return emit(t + (probe_t - t) * 0.5f, probe);
    t = probe_t;
    sample = probe;
    sample_ready = true;
    return true;
  };
  auto sphere_step = [&](float clearance) HS_HOT_INLINE {
    const float next_t = t + clearance * STEP_SAFETY;
    if (!(next_t > t) || next_t > ray.interval.far)
      return stop(TraceStatus::UNRESOLVED);
    t = next_t;
    return true;
  };
  march_steps(limits.max_steps, [&]() HS_HOT_INLINE {
    if (!sample_ready && !evaluate(t, sample))
      return false;
    sample_ready = false;
    ++result.counters.steps;
    if (sample.boundary && guarantees.surface_verification)
      return emit(t, sample);
    if (!keeps_start_side())
      return false;
    const float clearance = fmaxf(sample.clearance - guarantees.error, 0.0f);
    const float remaining = ray.interval.far - t;
    if (clearance > remaining)
      return stop(TraceStatus::RANGE_COMPLETE);
    if (remaining <= 0.0f)
      return stop(sample.field == 0.0f ? TraceStatus::UNRESOLVED
                                       : TraceStatus::RANGE_COMPLETE);
    if (clearance <= limits.position_tolerance)
      return refine();
    return sphere_step(clearance);
  });
  return result;
}

} // namespace Raycast
