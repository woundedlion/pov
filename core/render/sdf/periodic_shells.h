/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file periodic_shells.h
 * @brief Periodic sphere shells and ray shading. */

#include "core/render/ray/camera.h"
#include "core/render/ray/shade.h"
#include "core/render/sdf/framework.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace SDF {

/** @brief Analytic intersections with disjoint periodic spherical sheets. */
struct PeriodicShells {
  float cell_size = 1;      ///< World edge length of one lattice cell; > 0.
  float shell_radius = .3f; ///< Sphere radius in cells; in (0, 0.48].

  /** @brief True when both parameters are finite and in range.
   *  @return Whether the shells can be traced. */
  bool valid() const {
    return Raycast::finite(cell_size) && cell_size > 0 &&
           Raycast::finite(shell_radius) && shell_radius > 0 &&
           shell_radius <= .480001f;
  }
  /** @brief Ordered ray parameters of a ray's two sphere roots. */
  struct Intersections {
    float near = 0;   ///< Smaller root.
    float far = 0;    ///< Larger root.
    bool hit = false; ///< Whether the ray meets the sphere.
  };
  /**
   * @brief Roots in world-distance units for a cell-centered ambient ray.
   * @param origin Ray origin relative to the cell center, world units.
   * @param direction Ray direction.
   * @param dimensions Coordinates used, 3 or 4.
   * @return Ordered roots and whether the ray meets the sphere.
   */
  Intersections intersect(const math::Vec4 &origin, const math::Vec4 &direction,
                          int dimensions) const {
    float a = 0, b = 0,
          c = -shell_radius * shell_radius * cell_size * cell_size;
    for (int k = 0; k < dimensions; ++k) {
      const float o = origin[k], d = direction[k];
      a += d * d;
      b += o * d;
      c += o * o;
    }
    const float discriminant = b * b - a * c;
    if (discriminant < 0 || a <= 0)
      return {};
    const float root = sqrtf(discriminant);
    const float q = -b - copysignf(root, b);
    const float first = q == 0 ? 0 : q / a;
    const float second = q == 0 ? 0 : c / q;
    return {std::min(first, second), std::max(first, second), true};
  }
};

/** Padding, in cells, that the wide layer enumeration and per-layer clearance
 *  bounds add to a shell's reach. */
inline constexpr float SHELL_REACH_MARGIN = 1e-4f;

/** @brief Validated frame constants; shade with the same camera used to prepare. */
struct PreparedPeriodicShells {
  PeriodicShells geometry;      ///< Shell lattice parameters.
  Raycast::Footprint footprint; ///< Ray filter footprint.
  float radius_squared = 0;     ///< Squared sphere radius in world units.
  float inverse_cell = 0;       ///< Reciprocal of the cell size.
  /**
   * @brief Whether trace_periodic_shells_3d() may serve this frame: a 3D
   *        camera whose widest filtered sphere stays inside one lattice layer's
   *        rounding cell for every ray direction.
   */
  bool single_owner = false;
  /**
   * @brief Whether the narrow trace_periodic_shells_march() and
   *        shade_periodic_shells_dimension() may serve this frame: its widest
   *        filtered sphere stays within half a cell.
   */
  bool march = false;
  bool valid = false; ///< Whether camera, geometry, and footprint are valid.
};

/**
 * @brief Validates the shell parameters and derives per-frame constants.
 * @param camera Camera the frame is shaded with.
 * @param cell_size World edge length of one lattice cell.
 * @param shell_radius Sphere radius in cells.
 * @param footprint Ray filter footprint.
 * @return Prepared constants; derived fields are meaningful only when `valid`.
 */
inline PreparedPeriodicShells
prepare_periodic_shells(const Raycast::PreparedCamera &camera, float cell_size,
                        float shell_radius, Raycast::Footprint footprint) {
  PreparedPeriodicShells prepared;
  prepared.geometry = {cell_size, shell_radius};
  prepared.footprint = footprint;
  prepared.valid =
      camera.valid() && prepared.geometry.valid() &&
      Raycast::finite(footprint.angular_span) && footprint.angular_span >= 0 &&
      Raycast::finite(footprint.radial_start) && footprint.radial_start >= 0;
  if (prepared.valid) {
    prepared.radius_squared =
        shell_radius * shell_radius * cell_size * cell_size;
    prepared.inverse_cell = 1 / cell_size;
    // A contributing sphere lies within shell_radius plus half the footprint
    // at the far distance of the ray. Seen from the ray's crossing of the
    // sphere's layer across the dominant axis, that clearance grows by at most
    // sqrt(3); below half a cell the crossing rounds to the sphere's center.
    const float widest = shell_radius + .5f *
                                            footprint.at(camera.interval.far) *
                                            prepared.inverse_cell;
    // In four dimensions the largest unit direction component is at
    // least 1/2. Allow for embedding tolerance and the tracers' reach margin.
    // Limit nominal reach to 16 cells per side (33 centers per axis).
    constexpr float MAX_SPREAD = 16.0f;
    constexpr float MAX_STEP = 2.01f;
    prepared.valid = MAX_STEP * (widest + SHELL_REACH_MARGIN) <= MAX_SPREAD &&
                     prepared.radius_squared > 0.0f &&
                     Raycast::finite(prepared.radius_squared) &&
                     Raycast::finite(prepared.inverse_cell) &&
                     Raycast::finite(widest);
    prepared.single_owner =
        prepared.valid &&
        camera.domain == Raycast::SamplingDomain::SPATIAL_3D &&
        math::SQRT_3 * widest < .499f;
    prepared.march = prepared.valid && widest < .499f;
  }
  return prepared;
}

/** @brief Premultiplied shell color and how its traversal ended. */
using ShellSample = Raycast::TraceSample;

/** @brief Layers trace_periodic_shells_march() sorts per ray; the caller owns it. */
struct ShellLayerStorage {
  static constexpr int CAPACITY = 16; ///< Maximum pending layers.
  /** @brief One shell layer awaiting compositing. */
  struct Layer {
    float t;                 ///< Ray distance of the layer.
    float coverage;          ///< Coverage of the layer.
    float brightness = 1.0f; ///< Surface color multiplier.
  };
  std::array<Layer, CAPACITY> pending; ///< One ray's layers to composite.

  /**
   * @brief Adds a layer nearer than @p cutoff; when full, drops the farthest
   *        of it and the held layers and lowers @p cutoff to that distance.
   * @param count Layers held; grows by one unless full.
   * @param cutoff Distance from which layers are dropped.
   * @param t Ray distance of the layer.
   * @param coverage Coverage of the layer.
   * @param brightness Surface color multiplier.
   */
  void retain(int &count, float &cutoff, float t, float coverage,
              float brightness = 1.0f) {
    if (t >= cutoff)
      return;
    if (count < CAPACITY) {
      pending[count++] = {t, coverage, brightness};
      return;
    }
    int last = 0;
    for (int slot = 1; slot < count; ++slot)
      if (pending[slot].t > pending[last].t)
        last = slot;
    cutoff = fmaxf(t, pending[last].t);
    if (t < pending[last].t)
      pending[last] = {t, coverage, brightness};
  }
};

/** @brief Composites one shell layer within the candidate and layer budgets.
 * @param t Ray distance.
 * @param coverage Shell coverage.
 * @param brightness Surface color multiplier.
 * @param limits Candidate and layer budgets.
 * @param appearance Layer appearance.
 * @param layers Composited layer count.
 * @param result Receives termination status.
 * @param composite Accumulated color.
 * @return Whether tracing may continue. */
__attribute__((always_inline)) inline bool
composite_shell_layer(float t, float coverage, float brightness,
                      const Raycast::TraceLimits &limits,
                      const Raycast::Appearance &appearance, int &layers,
                      ShellSample &result, LayerComposite &composite) {
  if (layers >= limits.max_candidates || layers >= limits.max_layers) {
    result.status = Raycast::TraceStatus::BUDGET_EXHAUSTED;
    return false;
  }
  ++layers;
  appearance.composite(composite, t, coverage, brightness);
  if (composite.saturated()) {
    result.status = Raycast::TraceStatus::SATURATED;
    return false;
  }
  return true;
}

/** @brief Brightness of a shell layer, including filtered tangencies.
 * @tparam SHADED Whether to shade by squared incidence.
 * @param incidence Sphere-chord incidence in [0, 1], zero at tangency.
 * @return Surface color multiplier. */
template <bool SHADED>
__attribute__((always_inline)) inline constexpr float
shell_brightness(float incidence) {
  constexpr float FLOOR = .1f;
  return SHADED ? FLOOR + (1.0f - FLOOR) * incidence * incidence : 1.0f;
}

/** @brief Combined coverage of coincident front and back sheets.
 * @param coverage Coverage of one sheet.
 * @return Coverage of both sheets before opacity is applied. */
__attribute__((always_inline)) inline constexpr float
shell_tangent_coverage(float coverage) {
  return coverage * (2.0f - coverage);
}

/** @brief Emits ordered roots or a filtered tangent for one shell.
 * @tparam SHADED Whether shell incidence shades the layer.
 * @tparam SINGLE_OWNER Whether the ray has a single shell owner.
 * @tparam Depth Root depth function.
 * @tparam Distance Tangent clearance function.
 * @tparam Emit Layer sink type.
 * @param prepared Prepared shell constants.
 * @param crossing Layer crossing in world units.
 * @param a Squared ray length.
 * @param inverse_a Reciprocal of a.
 * @param b Ray projection of the offset from the sphere center.
 * @param c Squared offset minus squared radius.
 * @param inverse_radius Reciprocal radius for incidence.
 * @param filtered Whether the footprint is filtered.
 * @param near Near ray bound.
 * @param far Far ray bound.
 * @param depth Computes the depth function once per pair of roots.
 * @param distance View clearance from ray offset and center distance.
 * @param emit Layer sink.
 * @return Whether tracing may continue.
 */
template <bool SHADED, bool SINGLE_OWNER, typename Depth, typename Distance,
          typename Emit>
__attribute__((always_inline)) inline bool emit_shell_intersections(
    const PreparedPeriodicShells &prepared, float crossing, float a,
    float inverse_a, float b, float c, float inverse_radius, bool filtered,
    float near, float far, Depth &&depth, Distance &&distance, Emit &&emit) {
  const float discriminant = b * b - a * c;
  if (discriminant >= 0) {
    const float root_value = sqrtf(discriminant);
    const float incidence = fminf(root_value * inverse_radius, 1.0f);
    const float shade = shell_brightness<SHADED>(incidence);
    const float times[2] = {crossing + (-b - root_value) * inverse_a,
                            crossing + (-b + root_value) * inverse_a};
    const auto root_depth = depth(discriminant);
    const bool tangent = times[0] == times[1];
    for (int root = 0; root < (tangent ? 1 : 2); ++root) {
      const float t = times[root];
      if (t < near || t > far)
        continue;
      const float width = prepared.footprint.at(t);
      const float coverage =
          width > 0 ? footprint_coverage<true>(width, root_depth(t - crossing))
                    : 1.0f;
      if (!emit(t, tangent ? shell_tangent_coverage(coverage) : coverage,
                shade)) {
        return false;
      }
    }
  } else if (filtered) {
    const float u = -b * inverse_a;
    // Keep the single-owner fused subtraction. The general march uses
    // the same rounded offset for the ray position and projection.
    const float t = SINGLE_OWNER ? crossing - b * inverse_a : crossing + u;
    const float squared = c + prepared.radius_squared - b * b * inverse_a;
    const float width = prepared.footprint.at(t);
    if (t >= near && t <= far && squared > 0 && width > 0) {
      const float coverage =
          footprint_coverage(width, distance(u, sqrtf(squared)));
      if (coverage > 0 && !emit(t, shell_tangent_coverage(coverage),
                                shell_brightness<SHADED>(0.0f))) {
        return false;
      }
    }
  }
  return true;
}

/** @brief Projects an ambient shell gradient into the view subspace.
 * @tparam DIMENSIONS Ambient dimension count.
 * @tparam Gradient Indexable ambient gradient.
 * @param camera Prepared embedding.
 * @param gradient Ambient gradient.
 * @return Squared projected length. */
template <int DIMENSIONS, typename Gradient>
__attribute__((always_inline)) inline float
shell_projected_length2(const Raycast::PreparedCamera &camera,
                        const Gradient &gradient) {
  float length2 = 0;
  for (int j = 0; j < 3; ++j) {
    float component = 0;
    for (int axis = 0; axis < DIMENSIONS; ++axis)
      component += camera.embedding.m[axis][j] * gradient[axis];
    length2 += component * component;
  }
  return length2;
}

/** @brief Rescales shell clearance by the projected gradient length.
 * @tparam DIMENSIONS Ambient dimension count.
 * @tparam Gradient Indexable ambient gradient.
 * @param camera Prepared embedding.
 * @param gradient Ambient gradient.
 * @param length Ambient gradient length.
 * @param distance Ambient clearance.
 * @return View-space clearance, or infinity for a zero projection. */
template <int DIMENSIONS, typename Gradient>
__attribute__((always_inline)) inline float
projected_shell_distance(const Raycast::PreparedCamera &camera,
                         const Gradient &gradient, float length,
                         float distance) {
  const float projected2 =
      shell_projected_length2<DIMENSIONS>(camera, gradient);
  return projected2 > 0 ? distance * length / sqrtf(projected2) : INFINITY;
}

/** @brief Enumerates lattice centers whose layer can reach the ray.
 * @param position Layer crossing coordinates.
 * @param offset Nearest-center residual.
 * @param spread Coordinate reach.
 * @param farthest Largest nearest-center residual.
 * @param candidate Candidate sink.
 * @tparam WIDE Whether to enumerate the full coordinate reach.
 * @tparam AXES Transverse axis count.
 * @tparam Candidate Candidate sink type.
 */
template <bool WIDE, size_t AXES, typename Candidate>
__attribute__((always_inline)) inline void
for_each_shell_neighbor(const float (&position)[AXES],
                        const std::array<float, AXES> &offset, float spread,
                        float farthest, Candidate &&candidate) {
  constexpr int OTHERS = static_cast<int>(AXES);
  if constexpr (WIDE) {
    // Every lattice point of the layer within spread on each coordinate.
    std::array<float, OTHERS> e, first;
    int span[OTHERS], index[OTHERS];
    bool empty = false;
    for (int n = 0; n < OTHERS; ++n) {
      const float upper = floorf(position[n] + spread);
      first[n] = e[n] = position[n] - upper;
      span[n] = static_cast<int>(upper - ceilf(position[n] - spread)) + 1;
      index[n] = 0;
      empty |= span[n] <= 0;
    }
    for (int n = 0; !empty && n < OTHERS;) {
      candidate(e);
      for (n = 0; n < OTHERS; ++n) {
        if (++index[n] < span[n]) {
          e[n] = first[n] + static_cast<float>(index[n]);
          break;
        }
        index[n] = 0;
        e[n] = first[n];
      }
    }
  } else {
    candidate(offset);
    if (farthest > 1 - spread) {
      // Neighbors one step across each coordinate the reach can cross.
      std::array<float, OTHERS> across;
      unsigned crossing = 0;
      for (int n = 0; n < OTHERS; ++n) {
        across[n] = offset[n] - copysignf(1.0f, offset[n]);
        crossing |= static_cast<unsigned>(fabsf(across[n]) < spread) << n;
      }
      for (unsigned mask = 1; mask < 1u << OTHERS; ++mask)
        if ((mask & crossing) == mask) {
          std::array<float, OTHERS> neighbor;
          for (int n = 0; n < OTHERS; ++n)
            neighbor[n] = mask & (1u << n) ? across[n] : offset[n];
          candidate(neighbor);
        }
    }
  }
}

/** @brief Sorts retained shell contributions by ray distance.
 * @param storage Retained shell layers.
 * @param count Number of retained layers. */
__attribute__((always_inline)) inline void
sort_shell_layers(ShellLayerStorage &storage, int count) {
  for (int layer = 1; layer < count; ++layer)
    for (int slot = layer;
         slot > 0 && storage.pending[slot - 1].t > storage.pending[slot].t;
         --slot)
      std::swap(storage.pending[slot - 1], storage.pending[slot]);
}

/** @brief Ray constants for one periodic-shell layer march.
 * @tparam DIMENSIONS Ambient dimension count.
 */
template <int DIMENSIONS> struct ShellMarchRay {
  const Raycast::PreparedCamera &camera;     ///< Prepared view embedding.
  const float (&ambient)[DIMENSIONS];        ///< Ambient ray direction.
  const int (&other)[DIMENSIONS - 1];        ///< Transverse axis indices.
  const float (&transverse)[DIMENSIONS - 1]; ///< Transverse ray direction.
  int k;                                     ///< Dominant axis.
  float cell;                                ///< World cell size.
  float a;                                   ///< Squared ray length.
  float inverse_a;                           ///< Reciprocal of a.
  float near;                                ///< Near ray bound.
  float far;                                 ///< Far ray bound.
  float inverse_radius; ///< Reciprocal sphere radius for incidence.
  float radius;         ///< Sphere radius in world units.
  bool filtered;        ///< Whether the footprint is filtered.
};

/** @brief Retains roots and filtered tangencies of one shell candidate.
 * @param prepared Prepared shell constants.
 * @param ray Layer-march ray constants.
 * @param e Candidate center residual.
 * @param tau Dominant-axis crossing.
 * @param reach2 Squared clearance bound.
 * @param storage Retained contributions.
 * @param count Number of retained contributions.
 * @param cutoff Overflow cutoff distance.
 * @tparam DIMENSIONS Ambient dimension count.
 * @tparam WIDE Whether candidates use overflow retention.
 * @tparam SHADED Whether shell incidence shades the layer.
 */
template <int DIMENSIONS, bool WIDE, bool SHADED>
__attribute__((always_inline)) inline void
retain_shell_candidate(const PreparedPeriodicShells &prepared,
                       const ShellMarchRay<DIMENSIONS> &ray,
                       const std::array<float, DIMENSIONS - 1> &e, float tau,
                       float reach2, ShellLayerStorage &storage, int &count,
                       float &cutoff) {
  constexpr int OTHERS = DIMENSIONS - 1;
  auto &pending = storage.pending;
  float offset2 = 0, along = 0;
  for (int n = 0; n < OTHERS; ++n) {
    offset2 += e[n] * e[n];
    along += e[n] * ray.transverse[n];
  }
  if (!(offset2 - along * along < reach2))
    return;
  const float crossing = tau * ray.cell;
  const float b = along * ray.cell;
  const float c = offset2 * ray.cell * ray.cell - prepared.radius_squared;
  float gradient[DIMENSIONS];
  gradient[ray.k] = 0;
  for (int n = 0; n < OTHERS; ++n)
    gradient[ray.other[n]] = e[n] * ray.cell;
  const auto at = [&](float u, float (&point)[DIMENSIONS])
                      __attribute__((always_inline)) {
                        for (int axis = 0; axis < DIMENSIONS; ++axis)
                          point[axis] = gradient[axis] + u * ray.ambient[axis];
                      };
  const auto depth = [&](float discriminant) HS_HOT_INLINE {
    return [&, discriminant](float u) HS_HOT_INLINE {
      float point[DIMENSIONS];
      at(u, point);
      const float length2 =
          shell_projected_length2<DIMENSIONS>(ray.camera, point);
      const float inverse_length =
          length2 > 1e-20f && Raycast::finite(length2) ? 1 / sqrtf(length2) : 0;
      return .5f * discriminant * ray.inverse_a * inverse_length;
    };
  };
  const auto distance = [&](float u, float length)
                            __attribute__((always_inline)) {
                              const float clearance = length - ray.radius;
                              if constexpr (DIMENSIONS == 4) {
                                float point[DIMENSIONS];
                                at(u, point);
                                return projected_shell_distance<DIMENSIONS>(
                                    ray.camera, point, length, clearance);
                              }
                              return clearance;
                            };
  const auto emit = [&](float t, float coverage, float shade)
                        __attribute__((always_inline)) {
                          if constexpr (WIDE)
                            storage.retain(count, cutoff, t, coverage, shade);
                          else
                            pending[count++] = {t, coverage, shade};
                          return true;
                        };
  emit_shell_intersections<SHADED, false>(
      prepared, crossing, ray.a, ray.inverse_a, b, c, ray.inverse_radius,
      ray.filtered, ray.near, ray.far, depth, distance, emit);
}

/** @brief Admits a filtered tangent when the cell has no exact roots.
 * @param prepared Prepared shell constants.
 * @param camera Prepared view embedding.
 * @param local Cell-relative ray origin.
 * @param ambient Ambient ray direction.
 * @param b Ray-origin dot direction.
 * @param inverse_a Reciprocal squared direction.
 * @param start Cell interval start.
 * @param end Cell interval end.
 * @param roots Receives an admitted tangent.
 * @return Filtered tangent coverage.
 * @tparam DIMENSIONS Ambient dimension count.
 */
template <int DIMENSIONS>
HS_O3_FN __attribute__((always_inline)) inline float
admit_shell_tangent(const PreparedPeriodicShells &prepared,
                    const Raycast::PreparedCamera &camera,
                    const math::Vec4 &local, const math::Vec4 &ambient, float b,
                    float inverse_a, float start, float end,
                    PeriodicShells::Intersections &roots) {
  float filtered_coverage = 0;
  if (!roots.hit && prepared.footprint.angular_span > 0) {
    const float t = -b * inverse_a;
    if (t >= start && t <= end) {
      float squared = 0;
      math::Vec4 gradient{};
      for (int k = 0; k < DIMENSIONS; ++k) {
        const float p = local[k] + t * ambient[k];
        squared += p * p;
        gradient[k] = p;
      }
      const float width = prepared.footprint.at(t);
      if (squared > 0 && width > 0) {
        const float length = sqrtf(squared);
        float distance = length - prepared.geometry.shell_radius *
                                      prepared.geometry.cell_size;
        if constexpr (DIMENSIONS == 4) {
          distance = projected_shell_distance<DIMENSIONS>(camera, gradient,
                                                          length, distance);
        }
        filtered_coverage = footprint_coverage(width, distance);
        if (filtered_coverage > 0)
          roots = {t, t, true};
      }
    }
  }
  return filtered_coverage;
}

/** @brief Composites ordered roots of one traversed shell cell.
 * @param prepared Prepared shell constants.
 * @param camera Prepared view embedding.
 * @param limits Candidate and layer budgets.
 * @param appearance Layer appearance.
 * @param roots Cell intersections.
 * @param verified Whether roots are exact.
 * @param filtered_coverage Tangent coverage.
 * @param local Cell-relative ray origin.
 * @param ambient Ambient ray direction.
 * @param a Squared direction length.
 * @param b Ray-origin dot direction.
 * @param start Cell interval start.
 * @param end Cell interval end.
 * @param result Receives trace details and termination.
 * @param composite Accumulated color.
 * @return Whether tracing may continue.
 * @tparam DIMENSIONS Ambient dimension count.
 */
template <int DIMENSIONS>
HS_O3_FN __attribute__((always_inline)) inline bool composite_shell_cell(
    const PreparedPeriodicShells &prepared,
    const Raycast::PreparedCamera &camera, const Raycast::TraceLimits &limits,
    const Raycast::Appearance &appearance,
    const PeriodicShells::Intersections &roots, bool verified,
    float filtered_coverage, const math::Vec4 &local, const math::Vec4 &ambient,
    float a, float b, float start, float end, Raycast::ShadedTrace &result,
    LayerComposite &composite) {

  const float times[2] = {roots.near, roots.far};
  for (int root = 0; root < 2; ++root) {
    const float t = times[root];
    if (t < start || t > end || (root == 1 && t == times[0]))
      continue;
    if (result.trace.counters.candidates >= limits.max_candidates ||
        result.trace.counters.layers >= limits.max_layers) {
      result.trace.status = Raycast::TraceStatus::BUDGET_EXHAUSTED;
      result.color = composite.finish();
      return false;
    }
    ++result.trace.counters.candidates;
    ++result.trace.counters.layers;
    Raycast::Contribution hit;
    hit.t = t;
    hit.verified = verified;
    math::Vec4 gradient{};
    for (int k = 0; k < DIMENSIONS; ++k)
      gradient[k] = local[k] + t * ambient[k];
    float inverse_length;
    hit.has_normal = camera.project_normal_dimension<DIMENSIONS>(
        gradient, hit.normal, inverse_length);
    const float width = prepared.footprint.at(t);
    if (!verified) {
      hit.coverage = filtered_coverage;
    } else if (width > 0) {
      const float incidence = b + t * a;
      const float depth =
          .25f * (roots.far - roots.near) * fabsf(incidence) * inverse_length;
      hit.coverage = footprint_coverage<true>(width, depth);
    }
    if (roots.near == roots.far)
      hit.coverage = shell_tangent_coverage(hit.coverage);
    result.trace.contribution = hit;
    appearance.composite(composite, t, hit.coverage);
    if (composite.saturated()) {
      result.trace.status = Raycast::TraceStatus::SATURATED;
      result.color = composite.finish();
      return false;
    }
  }

  return true;
}

/**
 * @brief 3D shell composite by a march over the lattice layers across the
 *        ray's dominant axis.
 * @details Both max_candidates and max_layers cap composited layers.
 * Requires PreparedPeriodicShells::single_owner. Each layer crossing
 * then has one candidate sphere, centered at the crossing's rounded lattice
 * point, and a sphere's roots and filtered closest approach both lie inside its
 * own cell, so a crossing whose ray-to-center clearance exceeds the widest
 * contribution is rejected before any root solve. With SHADED false, the march
 * matches shade_periodic_shells_dimension<3>, with the step budget counting
 * layers.
 * @tparam SHADED Scales brightness from the tangent floor by squared incidence.
 * @param prepared Frame shell constants.
 * @param camera Prepared camera embedding.
 * @param direction Unit view direction.
 * @param limits Step and layer budgets.
 * @param appearance Depth appearance applied to each layer.
 * @return The premultiplied composite.
 */
template <bool SHADED = false>
__attribute__((always_inline)) inline ShellSample trace_periodic_shells_3d(
    const PreparedPeriodicShells &prepared,
    const Raycast::PreparedCamera &camera, const math::Vector &direction,
    const Raycast::TraceLimits &limits, const Raycast::Appearance &appearance) {
  const auto &embedding = camera.embedding.m;
  const float ambient[3] = {
      embedding[0][0] * direction.x + embedding[0][1] * direction.y +
          embedding[0][2] * direction.z,
      embedding[1][0] * direction.x + embedding[1][1] * direction.y +
          embedding[1][2] * direction.z,
      embedding[2][0] * direction.x + embedding[2][1] * direction.y +
          embedding[2][2] * direction.z};
  const float cell = prepared.geometry.cell_size;
  const float inverse_cell = prepared.inverse_cell;
  const float radial_start = camera.radial_start;
  int k = fabsf(ambient[1]) > fabsf(ambient[0]) ? 1 : 0;
  if (fabsf(ambient[2]) > fabsf(ambient[k]))
    k = 2;
  const int i = k == 0 ? 1 : 0;
  const int j = k == 2 ? 1 : 2;
  const float a = ambient[0] * ambient[0] + ambient[1] * ambient[1] +
                  ambient[2] * ambient[2];
  // a is 1 to rounding, so one Newton step from 1 is its reciprocal.
  const float inverse_a = 2 - a;
  const float origin_k =
      (camera.center[k] + ambient[k] * radial_start) * inverse_cell;
  const float inverse_dk = 1 / ambient[k];
  const float step_value = fabsf(inverse_dk);
  const float near = camera.interval.near;
  const float far = camera.interval.far;
  const float last = far * inverse_cell + .5f * step_value;
  float tau = (rintf(origin_k + near * inverse_cell * ambient[k]) - origin_k) *
              inverse_dk;
  float y = (camera.center[i] + ambient[i] * radial_start) * inverse_cell +
            tau * ambient[i];
  float z = (camera.center[j] + ambient[j] * radial_start) * inverse_cell +
            tau * ambient[j];
  const float dy = ambient[i] * step_value;
  const float dz = ambient[j] * step_value;
  // Clearance bound in cells at the layer, padded by the farthest a closest
  // approach can sit from its layer crossing.
  const float half_rate = .5f * prepared.footprint.angular_span;
  float reach =
      prepared.geometry.shell_radius + SHELL_REACH_MARGIN +
      half_rate * (prepared.footprint.radial_start * inverse_cell + tau + .75f);
  const float reach_step = half_rate * step_value;
  const float radius = prepared.geometry.shell_radius * cell;
  const float half_inverse_radius = .5f / radius;
  const bool filtered = prepared.footprint.angular_span > 0;

  ShellSample result;
  LayerComposite composite;
  int layers = 0;
  const auto depth = [&](float discriminant) HS_HOT_INLINE {
    const float value = discriminant * half_inverse_radius;
    return [value](float) HS_HOT_INLINE { return value; };
  };
  const auto distance =
      [&](float, float length)
          __attribute__((always_inline)) { return length - radius; };
  const auto emit = [&](float t, float coverage,
                        float brightness) __attribute__((always_inline)) {
    return composite_shell_layer(t, coverage, brightness, limits, appearance,
                                 layers, result, composite);
  };
  // A layer within rounding of `last` holds nothing nearer than `far`.
  const float additional =
      tau <= last ? (last - tau) * fabsf(ambient[k]) : -1.0f;
  const bool truncated = additional >= static_cast<float>(limits.max_steps);
  const int layer_limit =
      truncated ? limits.max_steps : static_cast<int>(additional) + 1;
  for (int step = 0; step < layer_limit; ++step) {
    const float ey = y - rintf(y);
    const float ez = z - rintf(z);
    const float offset2 = ey * ey + ez * ez;
    const float along = ey * ambient[i] + ez * ambient[j];
    if (offset2 - along * along < reach * reach) {
      const float crossing = tau * cell;
      const float b = along * cell;
      const float c = offset2 * cell * cell - prepared.radius_squared;
      if (!emit_shell_intersections<SHADED, true>(
              prepared, crossing, a, inverse_a, b, c, 2 * half_inverse_radius,
              filtered, near, far, depth, distance, emit)) {
        result.color = composite.premultiplied();
        return result;
      }
    }
    y += dy;
    z += dz;
    tau += step_value;
    reach += reach_step;
  }
  if (truncated)
    result.status = Raycast::TraceStatus::BUDGET_EXHAUSTED;
  result.color = composite.premultiplied();
  return result;
}

/**
 * @brief Shell composite by a march over the lattice layers across the
 *        ambient ray's dominant axis.
 * @tparam DIMENSIONS 3 for a spatial camera, 4 for a slice.
 * @tparam WIDE Whether filtered spheres may reach past half a cell.
 * @tparam SHADED Scales brightness from the tangent floor by squared incidence.
 * @details Both max_candidates and max_layers cap composited layers.
 * Without WIDE, requires PreparedPeriodicShells::march: candidates
 * are the ray's layer crossing's rounded lattice point and its neighbors one
 * step to either side within reach, composited in distance order per layer.
 * With SHADED false, this matches shade_periodic_shells_dimension<DIMENSIONS>.
 * WIDE serves any footprint. Each layer considers lattice points whose filtered
 * spheres can reach the ray. The march extends past both interval ends by the
 * widest reach, and retained contributions composite in distance order once
 * no later layer can precede them. When more than ShellLayerStorage::CAPACITY
 * contributions await compositing, the farthest is dropped, the ray is cut
 * at its distance, and the status is BUDGET_EXHAUSTED. The step budget
 * counts layers.
 * @param prepared Frame shell constants.
 * @param camera Prepared camera embedding.
 * @param direction Unit view direction.
 * @param limits Step and layer budgets.
 * @param appearance Depth appearance applied to each layer.
 * @param storage Per-ray layer sort scratch.
 * @return The premultiplied composite.
 */
template <int DIMENSIONS, bool WIDE = false, bool SHADED = false>
__attribute__((always_inline)) inline ShellSample trace_periodic_shells_march(
    const PreparedPeriodicShells &prepared,
    const Raycast::PreparedCamera &camera, const math::Vector &direction,
    const Raycast::TraceLimits &limits, const Raycast::Appearance &appearance,
    ShellLayerStorage &storage) {
  static_assert(DIMENSIONS == 3 || DIMENSIONS == 4);
  constexpr int OTHERS = DIMENSIONS - 1;
  static_assert((2 << OTHERS) <= ShellLayerStorage::CAPACITY);
  const auto &embedding = camera.embedding.m;
  float ambient[DIMENSIONS];
  for (int axis = 0; axis < DIMENSIONS; ++axis)
    ambient[axis] = embedding[axis][0] * direction.x +
                    embedding[axis][1] * direction.y +
                    embedding[axis][2] * direction.z;
  const float cell = prepared.geometry.cell_size;
  const float inverse_cell = prepared.inverse_cell;
  const float radial_start = camera.radial_start;
  int k = 0;
  for (int axis = 1; axis < DIMENSIONS; ++axis)
    if (fabsf(ambient[axis]) > fabsf(ambient[k]))
      k = axis;
  int other[OTHERS];
  for (int axis = 0, n = 0; axis < DIMENSIONS; ++axis)
    if (axis != k)
      other[n++] = axis;
  float a = 0;
  for (int axis = 0; axis < DIMENSIONS; ++axis)
    a += ambient[axis] * ambient[axis];
  // a is 1 to rounding, so one Newton step from 1 is its reciprocal.
  const float inverse_a = 2 - a;
  const float inverse_dk = 1 / ambient[k];
  const float step_value = fabsf(inverse_dk);
  const float near = camera.interval.near;
  const float far = camera.interval.far;
  // Bound in cells on a contributing center's distance from the ray.
  const float widest =
      WIDE ? prepared.geometry.shell_radius + SHELL_REACH_MARGIN +
                 .5f * prepared.footprint.angular_span *
                     (prepared.footprint.radial_start + far) * inverse_cell
           : 0.0f;
  const float last =
      far * inverse_cell + (WIDE ? fmaxf(.5f, widest) : .5f) * step_value;
  const float origin_k =
      (camera.center[k] + ambient[k] * radial_start) * inverse_cell;
  float tau = (rintf(origin_k + near * inverse_cell * ambient[k]) - origin_k) *
              inverse_dk;
  if constexpr (WIDE)
    tau -= fmaxf(0.0f, ceilf(widest - .5f)) * step_value;
  float position[OTHERS], rate[OTHERS], transverse[OTHERS];
  for (int n = 0; n < OTHERS; ++n) {
    const int axis = other[n];
    transverse[n] = ambient[axis];
    rate[n] = ambient[axis] * step_value;
    position[n] =
        (camera.center[axis] + ambient[axis] * radial_start) * inverse_cell +
        tau * ambient[axis];
  }
  // Clearance bound in cells at the layer, padded by the farthest a closest
  // approach can sit from its layer crossing; over |D_k| it bounds the
  // in-layer offset of a contributing center.
  const float half_rate = .5f * prepared.footprint.angular_span;
  float reach = prepared.geometry.shell_radius + SHELL_REACH_MARGIN +
                half_rate * (prepared.footprint.radial_start * inverse_cell +
                             tau + (WIDE ? widest * step_value : .9f));
  const float reach_step = half_rate * step_value;
  const float radius = prepared.geometry.shell_radius * cell;
  const bool filtered = prepared.footprint.angular_span > 0;
  const float inverse_radius = SHADED ? 1 / radius : 0.0f;

  const ShellMarchRay<DIMENSIONS> ray{
      camera,    ambient, other, transverse,     k,      cell,    a,
      inverse_a, near,    far,   inverse_radius, radius, filtered};

  ShellSample result;
  LayerComposite composite;
  int layers = 0;
  auto &pending = storage.pending;
  int held = 0;
  float cutoff = INFINITY;
  // A layer within rounding of `last` holds nothing nearer than `far`.
  const float additional =
      tau <= last ? (last - tau) * fabsf(ambient[k]) : -1.0f;
  const bool truncated = additional >= static_cast<float>(limits.max_steps);
  const int layer_limit =
      truncated ? limits.max_steps : static_cast<int>(additional) + 1;
  for (int step = 0; step < layer_limit; ++step) {
    std::array<float, OTHERS> offset;
    float farthest = 0;
    for (int n = 0; n < OTHERS; ++n) {
      offset[n] = position[n] - rintf(position[n]);
      farthest = fmaxf(farthest, fabsf(offset[n]));
    }
    const float reach_value = WIDE ? fminf(reach, widest) : reach;
    const float reach2 = reach_value * reach_value;
    const float spread = reach_value * step_value;
    int count = held;
    const auto candidate =
        [&](const std::array<float, OTHERS> &e) __attribute__((always_inline)) {
          retain_shell_candidate<DIMENSIONS, WIDE, SHADED>(
              prepared, ray, e, tau, reach2, storage, count, cutoff);
        };
    for_each_shell_neighbor<WIDE>(position, offset, spread, farthest,
                                  candidate);
    sort_shell_layers(storage, count);
    // Later layers contribute no nearer than `horizon`.
    const float horizon = WIDE && (truncated || step + 1 < layer_limit)
                              ? (tau + (1 - widest) * step_value) * cell
                              : INFINITY;
    int ready = count;
    if constexpr (WIDE) {
      const float front = fminf(horizon, cutoff);
      for (ready = 0; ready < count && pending[ready].t < front;)
        ++ready;
    }
    for (int layer = 0; layer < ready; ++layer) {
      if (!composite_shell_layer(pending[layer].t, pending[layer].coverage,
                                 pending[layer].brightness, limits, appearance,
                                 layers, result, composite)) {
        result.color = composite.premultiplied();
        return result;
      }
    }
    if constexpr (WIDE) {
      held = count - ready;
      for (int slot = 0; slot < held; ++slot)
        pending[slot] = pending[ready + slot];
      if (cutoff <= horizon)
        break;
    }
    for (int n = 0; n < OTHERS; ++n)
      position[n] += rate[n];
    tau += step_value;
    reach += reach_step;
  }
  if (truncated || (WIDE && cutoff < INFINITY))
    result.status = Raycast::TraceStatus::BUDGET_EXHAUSTED;
  result.color = composite.premultiplied();
  return result;
}

/**
 * @brief Shades one ray by a cell walk through the 3D or 4D shell lattice.
 * @tparam DIMENSIONS Lattice dimension, 3 or 4.
 * @details Each traversed cell contributes only its own sphere, so the walk
 * requires PreparedPeriodicShells::march.
 * @param prepared Frame constants from prepare_periodic_shells().
 * @param camera Camera `prepared` was built with.
 * @param direction Unit view direction.
 * @param limits Step and layer budgets.
 * @param appearance Layer shading and compositing; needs a palette.
 * @return Shaded color and trace record; INVALID_QUERY on bad input or a
 *         frame without PreparedPeriodicShells::march.
 */
template <int DIMENSIONS>
HS_HOT_FLASH_MEMBER Raycast::ShadedTrace shade_periodic_shells_dimension(
    const PreparedPeriodicShells &prepared,
    const Raycast::PreparedCamera &camera, const math::Vector &direction,
    const Raycast::TraceLimits &limits, const Raycast::Appearance &appearance) {
  static_assert(DIMENSIONS == 3 || DIMENSIONS == 4);
  Raycast::ShadedTrace result{};
  const float cell_size = prepared.geometry.cell_size;
  if (!prepared.valid || !prepared.march || !Raycast::finite(direction) ||
      (camera.domain == Raycast::SamplingDomain::SLICE_4D) !=
          (DIMENSIONS == 4) ||
      fabsf(math::dot(direction, direction) - 1.0f) >= 1e-4f ||
      !appearance.palette) {
    result.trace.status = Raycast::TraceStatus::INVALID_QUERY;
    return result;
  }
  const auto origin = camera.point4(direction * camera.radial_start);
  math::Vec4 ambient{};
  float a = 0;
  for (int k = 0; k < DIMENSIONS; ++k) {
    const auto &row = camera.embedding.m[k];
    ambient[k] =
        row[0] * direction.x + row[1] * direction.y + row[2] * direction.z;
    a += ambient[k] * ambient[k];
  }
  const float inverse_a = 1 / a;
  math::Vec4 cell{}, boundary{}, step{};
  for (int k = 0; k < DIMENSIONS; ++k) {
    const float p = origin[k] + camera.interval.near * ambient[k];
    cell[k] = floorf(p / cell_size + .5f);
    if (ambient[k] < 0 && p == (cell[k] - .5f) * cell_size)
      --cell[k];
    boundary[k] =
        ambient[k] == 0
            ? INFINITY
            : ((cell[k] + copysignf(.5f, ambient[k])) * cell_size - origin[k]) /
                  ambient[k];
    step[k] = ambient[k] == 0 ? INFINITY : cell_size / fabsf(ambient[k]);
  }
  LayerComposite composite;
  float start = camera.interval.near;
  while (start < camera.interval.far) {
    if (result.trace.counters.steps >= limits.max_steps) {
      result.trace.status = Raycast::TraceStatus::BUDGET_EXHAUSTED;
      break;
    }
    ++result.trace.counters.steps;
    float end = camera.interval.far;
    math::Vec4 local{};
    for (int k = 0; k < DIMENSIONS; ++k) {
      end = fminf(end, boundary[k]);
      local[k] = origin[k] - cell[k] * cell_size;
    }
    float b = 0;
    for (int k = 0; k < DIMENSIONS; ++k)
      b += local[k] * ambient[k];
    PeriodicShells::Intersections roots =
        prepared.geometry.intersect(local, ambient, DIMENSIONS);
    const bool verified = roots.hit;
    const float filtered_coverage = admit_shell_tangent<DIMENSIONS>(
        prepared, camera, local, ambient, b, inverse_a, start, end, roots);
    if (roots.hit && !composite_shell_cell<DIMENSIONS>(
                         prepared, camera, limits, appearance, roots, verified,
                         filtered_coverage, local, ambient, a, b, start, end,
                         result, composite))
      return result;
    if (end >= camera.interval.far)
      break;
    if (!(end > start)) {
      result.trace.status = Raycast::TraceStatus::UNRESOLVED;
      break;
    }
    for (int k = 0; k < DIMENSIONS; ++k)
      if (boundary[k] <= end) {
        cell[k] += copysignf(1.0f, ambient[k]);
        boundary[k] += step[k];
      }
    start = end;
  }
  result.color = composite.finish();
  return result;
}

namespace detail::reference {

/**
 * @brief shade_periodic_shells_dimension() at the camera's domain dimension.
 * @param prepared Frame constants from prepare_periodic_shells().
 * @param camera Camera `prepared` was built with.
 * @param direction Unit view direction.
 * @param limits Step and layer budgets.
 * @param appearance Layer shading and compositing.
 * @return Shaded color and trace record.
 */
inline Raycast::ShadedTrace shade_periodic_shells(
    const PreparedPeriodicShells &prepared,
    const Raycast::PreparedCamera &camera, const math::Vector &direction,
    const Raycast::TraceLimits &limits, const Raycast::Appearance &appearance) {
  return camera.domain == Raycast::SamplingDomain::SLICE_4D
             ? shade_periodic_shells_dimension<4>(prepared, camera, direction,
                                                  limits, appearance)
             : shade_periodic_shells_dimension<3>(prepared, camera, direction,
                                                  limits, appearance);
}

/**
 * @brief Prepares and shades one ray in a single call.
 * @param camera Camera to shade with.
 * @param direction Unit view direction.
 * @param cell_size World edge length of one lattice cell.
 * @param shell_radius Sphere radius in cells.
 * @param footprint Ray filter footprint.
 * @param limits Step and layer budgets.
 * @param appearance Layer shading and compositing.
 * @return Shaded color and trace record.
 */
inline Raycast::ShadedTrace shade_periodic_shells(
    const Raycast::PreparedCamera &camera, const math::Vector &direction,
    float cell_size, float shell_radius, Raycast::Footprint footprint,
    const Raycast::TraceLimits &limits, const Raycast::Appearance &appearance) {
  return shade_periodic_shells(
      prepare_periodic_shells(camera, cell_size, shell_radius, footprint),
      camera, direction, limits, appearance);
}

} // namespace detail::reference

} // namespace SDF
