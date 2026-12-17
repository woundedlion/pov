/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file polar_rows.h
 * @brief Physical latitude maps for polar preset departures. */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include "core/math/pixel_mapping.h"
#include "core/math/scalar_noise.h"
#include "core/pattern/polar_noise.h"
#include "core/render/filter/splat.h"

namespace Scan {

/** @brief Per-draw polar displacement, independent of the shader's pose.
 * @tparam W Display width.
 * @tparam H Display height. */
template <int W, int H> struct PolarRows {
  /// Trigonometric samples at physical pixel centers.
  using Lut = math::TrigLUT<W, H>;
  /// Display latitude bounds and pole coverage.
  using Geometry = math::DisplayGeometry<H>;

  bool melt;       ///< True for the continuous sheet, false for grains.
  float time;      ///< Absolute descent progress.
  float amplitude; ///< Melt time power or Crumble noise strength.
  uint32_t seed;   ///< Preset edge hash.

  /** @brief Prepares one descent draw.
   * @param sheet Whether the departure is Melt.
   * @param t Descent progress in [0, 1].
   * @param control Viscosity for Melt, noise for Crumble.
   * @param edge_seed Preset edge hash. */
  PolarRows(bool sheet, float t, float control, uint32_t edge_seed)
      : melt(sheet), time(t),
        amplitude(sheet ? powf(t, 1.25f + control) : control), seed(edge_seed) {
  }

  /** @brief Inverse Melt map along one physical meridian. */
  struct MeltRows {
    float offset;        ///< Southward displacement in radians.
    float inverse_scale; ///< Source radians per destination radian.

    /** @param y Output row.
     * @return Source polar angle in radians. */
    float source_phi(int y) const {
      return (math::y_to_phi<H>(y) - offset) * inverse_scale;
    }

    /** @param y Output row.
     * @return Whether the sheet covers the row outside the polar sink. */
    bool contains(int y) const {
      const float phi = source_phi(y);
      return !(Geometry::HAS_SOUTH_POLE && y == H - 1) &&
             phi >= Geometry::NORTH_PHI && phi <= Geometry::SOUTH_PHI;
    }
  };

  /** @param x Display column.
   * @return Inverse latitude map for the column. */
  MeltRows melt_column(int x) const {
    const int column = (x + seed % W) % W;
    const float n = Pattern::sample_sphere_lut(
        Pattern::polar_noise(),
        math::Vector(Lut::cos_theta(column), 0.0f, Lut::sin_theta[column]));
    const float flow = std::clamp(0.5f + 0.5f * n, 0.0f, 1.0f);
    const float d = amplitude * (1.0f + 2.65f * flow * flow);
    return {math::PI_F * d, 1.0f / (1.0f + 1.5f * d)};
  }

  /** @param x Original column.
   * @param y Original row.
   * @return Fractional destination row, or H for a drained grain. */
  float landing(int x, int y) const {
    if (Geometry::HAS_SOUTH_POLE && y == H - 1)
      return H;
    const float u = math::y_to_phi<H>(y) / math::PI_F;
    const float bound =
        amplitude * std::min(0.10f, 0.35f * std::min(u, 1.0f - u));
    float release = 0.60f * u;
    if (bound > 0.0f) {
      constexpr float GUARD = 1e-6f;
      if (time < release - bound - GUARD)
        return static_cast<float>(y);
      if (time > release + bound + (1.0f - u) + GUARD)
        return H;
      const int column = (x + seed % W) % W;
      const float clump = Pattern::sample_sphere_lut(
          Pattern::polar_noise(), math::pixel_to_vector<W, H>(column, y));
      const float grain = 2.0f * math::hash01(y * W + x, seed) - 1.0f;
      release += bound * (0.5f * (clump + grain));
    }
    if (time <= release)
      return static_cast<float>(y);
    const float position = u + (time - release);
    return position >= 1.0f ? H : math::phi_to_y<H>(position * math::PI_F);
  }

  /** @brief Composites southern grains first, sampling only visible landings.
   * @tparam Sample Callable returning a displayed pixel for a source row.
   * @param canvas Destination with a cleared clip.
   * @param x Display column.
   * @param sample Prepared column shader. */
  template <typename Sample>
  void crumble_column(Canvas &canvas, int x, Sample &&sample) const {
    constexpr float CUTOFF = Filter::Screen::SPLAT_TAP_CUTOFF;
    Pipeline<W, H> terminal;
    for (int y = H - 1; y >= 0; --y) {
      const float dest = landing(x, y);
      if (dest >= H)
        continue;
      auto taps = Filter::Screen::splat_taps<W, H>(x, dest);
      if (Geometry::HAS_SOUTH_POLE) {
        taps.y0_physical &= taps.y0 != H - 1;
        taps.y1_physical &= taps.y1 != H - 1;
      }
      if ((taps.y0_physical && taps.v00 > CUTOFF &&
           canvas.clip_contains_y(taps.y0)) ||
          (taps.y1_physical && taps.v01 > CUTOFF &&
           canvas.clip_contains_y(taps.y1)))
        terminal.plot_taps(canvas, taps, sample(y), 1.0f, CUTOFF);
    }
  }
};

} // namespace Scan
