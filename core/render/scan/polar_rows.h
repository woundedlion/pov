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

/** @brief Inverse map of a viscous sheet in physical screen coordinates.
 * @tparam W Display width.
 * @tparam H Display height. */
template <int W, int H> struct MeltRows {
  using Lut = math::TrigLUT<W, H>; ///< Physical pixel directions.
  float time;                      ///< Eased clock of this fall.
  float travel;    ///< Mean position of the advancing front in display heights.
  float spread;    ///< Maximum deviation from mean travel in display heights.
  float viscosity; ///< Resistance and cohesion in [0, 1].
  uint32_t seed;   ///< Stable edge identity.
  bool incoming;   ///< Whether this is the arriving sheet.

  /** @param t Local time in [0, 1].
   * @param control Viscosity in [0, 1].
   * @param edge_seed Preset edge hash.
   * @param entering Whether the new image is arriving. */
  MeltRows(float t, float control, uint32_t edge_seed, bool entering = false)
      : time(t), viscosity(control), seed(edge_seed), incoming(entering) {
    const float q = t * t * (1.0f - 0.75f * control * (1.0f - t));
    // Bias travel toward the equator, where gravity is tangent to the
    // surface. Both the speed variation and stretching die at the ends.
    travel = q + 0.12f * q * (1.0f - q) * (2.0f * q - 1.0f);
    spread = (0.94f - 0.38f * control) * travel * (1.0f - travel);
  }

  /** @brief A periodic cubic B-spline of seeded control points.
   * @tparam N Number of knots around the equator.
   * @param u Longitude in turns.
   * @param key Seed for this scale.
   * @return Smooth variations without a seam at the first column. */
  template <int N> static float wave(float u, uint32_t key) {
    const float p = N * u;
    const int i = static_cast<int>(p);
    const float f = p - i;
    const auto point = [&](int k) {
      return 2.0f * math::hash01(k % N, key) - 1.0f;
    };
    const float a = point(i + N - 1), b = point(i), c = point(i + 1),
                d = point(i + 2);
    const float l = 0.5f * (c - a);
    const float m = 0.5f * (a - 2.0f * b + c);
    const float n = (d - a + 3.0f * (b - c)) / 6.0f;
    return (a + 4.0f * b + c) / 6.0f + f * (l + f * (m + f * n));
  }

  /** @brief Column coefficients shared by the clipped rows. */
  struct Column {
    float front;   ///< Fractional screen row of the edge.
    float offset;  ///< Source row offset at the edge.
    float lag;     ///< Change in offset toward the interior.
    bool incoming; ///< Whether occupied rows are above the front.

    /** @return First row covered by the sheet. */
    int first() const { return incoming ? 0 : static_cast<int>(ceilf(front)); }

    /** @return One past the last covered row, excluding the outgoing sink. */
    int end() const {
      return incoming ? static_cast<int>(front) + 1
                      : H - int(math::DisplayGeometry<H>::HAS_SOUTH_POLE);
    }

    /** @param y Destination row.
     * @return Whether this row belongs to the sheet. */
    bool contains(int y) const { return y >= first() && y < end(); }

    /** @param y Destination row covered by the sheet.
     * @return Source latitude in fractional rows. */
    float source_row(int y) const {
      const float rim =
          std::max(0.0f, 1.0f - fabsf(y - front) * (2.0f / (H - 1)));
      return y + offset + lag * (1.0f - rim * rim);
    }

    /** @brief Polar direction along the original meridian. */
    struct Latitude {
      float sine;   ///< Horizontal radius.
      float cosine; ///< Vertical coordinate.
    };

    /** @param y Destination row covered by the sheet.
     * @return Unit polar direction of the source material. */
    HS_HOT_INLINE Latitude latitude(int y) const {
      const float row = source_row(y);
      const int i = std::clamp(static_cast<int>(row), 0, H - 2);
      const float f = row - i;
      const float sp =
          Lut::sin_phi[i] + f * (Lut::sin_phi[i + 1] - Lut::sin_phi[i]);
      const float cp =
          Lut::cos_phi[i] + f * (Lut::cos_phi[i + 1] - Lut::cos_phi[i]);
      const float norm2 = sp * sp + cp * cp;
      const float inv = H >= 64 ? 1.5f - 0.5f * norm2 : 1.0f / sqrtf(norm2);
      return {sp * inv, cp * inv};
    }

    /** @param y Destination row covered by the sheet.
     * @param ct Cosine of destination longitude.
     * @param st Sine of destination longitude.
     * @return Unit direction in the original artwork. */
    math::Vector source(int y, float ct, float st) const {
      const auto p = latitude(y);
      return math::Vector(p.sine * ct, p.cosine, p.sine * st);
    }
  };

  /** @param x Global display column.
   * @return Inverse flow along this slice of the moving edge. */
  Column column(int x) const {
    const float u = static_cast<float>(x) / W;
    const float body = wave<9>(u, seed);
    const float detail = wave<19>(u, seed ^ 0xb5297a4du);
    const float mix = 0.30f - 0.22f * viscosity;
    const float h = body + mix * (detail - body);
    const float heat = wave<12>(u, seed ^ 0x68e31da4u);
    const float phase = 0.72f * travel * travel * (3.0f - 2.0f * travel);
    const auto round_tip = [](float v) {
      v = std::clamp(1.65f * v, -1.0f, 1.0f);
      return v * (1.5f - 0.5f * v * v);
    };
    const float early = round_tip(h);
    const float late = round_tip(heat + 0.22f * h);
    const float lag = spread * (early + phase * (late - early)) * (H - 1);
    const float front = travel * (H - 1) + lag;
    return {front, incoming ? H - 1 - front : -front, lag, incoming};
  }
};

/** @brief Per-draw polar displacement, independent of the shader's pose.
 * @tparam W Display width.
 * @tparam H Display height. */
template <int W, int H> struct CrumbleRows {
  /// Trigonometric samples at physical pixel centers.
  using Lut = math::TrigLUT<W, H>;
  /// Display latitude bounds and pole coverage.
  using Geometry = math::DisplayGeometry<H>;

  bool incoming;   ///< True while the new preset falls into place.
  float time;      ///< Descent clock.
  float amplitude; ///< Grain noise strength.
  uint32_t seed;   ///< Preset edge hash.
  float travel;    ///< Common entry displacement in display rows.
  float entry_lag; ///< Remaining entry stagger in display rows.

  /** @param t Descent progress in [0, 1].
   * @param control Noise strength.
   * @param edge_seed Preset edge hash.
   * @param entering Whether the target is falling into place. */
  CrumbleRows(float t, float control, uint32_t edge_seed, bool entering = false)
      : incoming(entering), time(t), amplitude(control), seed(edge_seed),
        travel(t * t * (H - 1)), entry_lag(control * ((H - 1) - travel)) {}

  /** @param x Original column.
   * @param y Original row.
   * @return Stable mix of neighboring clumps and individual grains. */
  float jitter(int x, int y) const {
    const int column = (x + seed % W) % W;
    const float clump = Pattern::sample_sphere_lut(
        Pattern::polar_noise(), math::pixel_to_vector<W, H>(column, y));
    const float grain = 2.0f * math::hash01(y * W + x, seed) - 1.0f;
    return 0.5f * (clump + grain);
  }

  /** @param x Original column.
   * @return Fall clock with a delayed start for clumps on exit. */
  float column_clock(int x) const {
    if (incoming || amplitude == 0.0f)
      return time;
    constexpr int CLUMPS = 13;
    const float u = CLUMPS * static_cast<float>(x) / W;
    const int i = static_cast<int>(u);
    const float f = u - i;
    const float blend = f * f * (3.0f - 2.0f * f);
    const uint32_t key = seed ^ 0x37e8a741u;
    const float a = math::hash01(i % CLUMPS, key);
    const float b = math::hash01((i + 1) % CLUMPS, key);
    const float grain = math::hash01(x % W, key);
    const float lag =
        amplitude * (0.72f * (a + blend * (b - a)) + 0.24f * grain);
    return time * (1.0f - lag * (1.0f - time));
  }

  /** @param x Original column.
   * @param y Original row.
   * @param clock Fall time for this column.
   * @return Fractional destination row, or H for a drained grain. */
  float landing(int x, int y, float clock) const {
    if (incoming) {
      const float depth = H - 1 - y;
      // Depth alone gives the bottom row identical starts at every longitude.
      const float spread = 0.45f * amplitude * depth + 0.24f * entry_lag;
      float position = travel - 0.55f * depth - 0.24f * entry_lag;
      if (position + spread < 0.0f)
        return H;
      if (position - spread >= y)
        return static_cast<float>(y);
      if (spread > 0.0f)
        position += spread * jitter(x, y);
      return position < 0.0f ? H : std::min(position, static_cast<float>(y));
    }
    if (Geometry::HAS_SOUTH_POLE && y == H - 1)
      return H;
    const float u = math::y_to_phi<H>(y) / math::PI_F;
    // Free fall needs sqrt(remaining distance) of the clock. Bound even
    // the latest noisy release so it can drain before the handoff.
    const float flight = sqrtf(std::max(0.0f, 1.0f - u));
    const float latest = 1.0f - flight;
    const float bound =
        amplitude * std::min(0.10f, 0.35f * std::min(latest, flight));
    float release = 0.60f * latest;
    if (bound > 0.0f) {
      constexpr float GUARD = 1e-6f;
      if (clock < release - bound - GUARD)
        return static_cast<float>(y);
      if (clock > release + bound + flight + GUARD)
        return H;
      release += bound * jitter(x, y);
    }
    if (clock <= release)
      return static_cast<float>(y);
    const float age = clock - release;
    const float position = u + age * age;
    return position >= 1.0f ? H : math::phi_to_y<H>(position * math::PI_F);
  }

  /** @param x Original column.
   * @param y Original row.
   * @return Fractional destination row, or H for a drained grain. */
  float landing(int x, int y) const { return landing(x, y, column_clock(x)); }

  /** @brief Composites southern grains first, sampling only visible landings.
   * @tparam Sample Callable returning a displayed pixel for a source row.
   * @param canvas Destination with a cleared clip.
   * @param x Display column.
   * @param sample Prepared column shader. */
  template <typename Sample>
  void crumble_column(Canvas &canvas, int x, Sample &&sample) const {
    constexpr float CUTOFF = Filter::Screen::SPLAT_TAP_CUTOFF;
    Pipeline<W, H> terminal;
    const float clock = column_clock(x);
    for (int y = H - 1; y >= 0; --y) {
      const float dest = landing(x, y, clock);
      if (dest >= H)
        continue;
      auto taps = Filter::Screen::splat_taps<W, H>(x, dest);
      if (!incoming && Geometry::HAS_SOUTH_POLE) {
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
