/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file polar_rows.h
 * @brief Physical latitude maps for polar preset departures. */

#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <functional>
#include "core/math/pixel_mapping.h"
#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/memory.h"
#include "core/pattern/polar_noise.h"
#include "core/platform/platform.h"
#include "core/render/canvas.h"
#include "core/render/filter/pipeline.h"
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
  HS_SIZE_FLASH_MEMBER MeltRows(float t, float control, uint32_t edge_seed,
                                bool entering = false)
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
  template <int N>
  HS_HOT_FLASH_MEMBER static float wave(float u, uint32_t key) {
    const float p = N * u;
    const int i = static_cast<int>(p);
    const float f = p - i;
    const auto point = [&](int k) HS_HOT_INLINE {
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
    const float phase = math::unit_smoothstep(travel, 0.72f);
    const auto round_tip = [](float v) HS_SIZE_FLASH_MEMBER {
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

/** @brief Frozen source pixels on one four-segment drawing buffer.
 * @details The strip and its validity bitmap occupy unused render rows.
 * Uncached rows are shaded on demand. The pointer expires with the Canvas. */
struct FrozenGrains {
  static constexpr int CANVAS_WIDTH = 288;  ///< Full display columns.
  static constexpr int CANVAS_HEIGHT = 144; ///< Full display rows.
  static constexpr int MARGIN = 1;          ///< Render overlap in pixels.
  static constexpr int ARM_WIDTH = CANVAS_WIDTH / 2; ///< Columns per arm.
  static constexpr int BAND = CANVAS_HEIGHT / 2;    ///< Rows per latitude band.
  static constexpr int RENDER_ROWS = BAND + MARGIN; ///< Live rows per buffer.
  static constexpr int SPARE_ROWS =
      CANVAS_HEIGHT - RENDER_ROWS;       ///< Strip capacity in rows.
  static constexpr int SKIPPED_ROWS = 7; ///< Source rows shaded on demand.
  static constexpr int COLUMNS = ARM_WIDTH + 2 * MARGIN;    ///< Cached columns.
  static constexpr int ROWS = CANVAS_HEIGHT - SKIPPED_ROWS; ///< Cached rows.
  static constexpr int COUNT = COLUMNS * ROWS;              ///< Pixel slots.
  static constexpr int BYTES = (COUNT + 7) / 8;             ///< Validity bytes.
  static_assert(COUNT * sizeof(Pixel) + BYTES <=
                SPARE_ROWS * CANVAS_WIDTH * sizeof(Pixel));
  Pixel *pixels = nullptr; ///< Null if this canvas cannot retain a strip.
  int x0 = 0;              ///< First render column, wrapped.
  int y0 = 0;              ///< First cached source row.

  /** @return Validity bits following the last pixel. */
  HS_HOT_INLINE unsigned char *bits() const {
    return reinterpret_cast<unsigned char *>(pixels + COUNT);
  }

  /** @param x Display column.
   * @return Slot of its first cached row. */
  HS_HOT_INLINE int column(int x) const {
    const int dx = x - x0;
    return (dx < 0 ? dx + CANVAS_WIDTH : dx) * ROWS;
  }

  /** @brief Seeds the strip with the ordinary unwarped departure draw.
   * @pre A nonempty strip must cover the clip's render rows.
   * @param canvas Drawing buffer before its opposite half is restored. */
  HS_FLASH_MEMBER void seed(Canvas &canvas) const {
    if (!pixels)
      return;
    const int begin = canvas.clip().render_y_start();
    HS_CHECK(begin >= y0, "FrozenGrains: seed rows precede the strip");
    const int end = canvas.clip().render_y_end();
    const auto *frame = canvas.data();
    for (int i = 0; i < COLUMNS; ++i) {
      const int x = (x0 + i) % CANVAS_WIDTH;
      for (int y = begin; y < end; ++y) {
        const int k = i * ROWS + y - y0;
        pixels[k] = frame[y * CANVAS_WIDTH + x];
        bits()[k / 8] |= 1u << (k % 8);
      }
    }
  }
};

/** @brief Identity of the two acquired back-buffer strips.
 * @details Each buffer's key tracks the transition, phase, arm and latitude
 * band. On a discontinuity, assign a default-constructed `FrozenGrainKeys`
 * to invalidate both strips. */
struct FrozenGrainKeys {
  uint32_t keys[2]{}; ///< Identifies the contents of each back buffer.

  /** @brief Claims storage entirely outside the current render rows.
   * @param canvas Acquired back buffer.
   * @param serial Transition identifier.
   * @param incoming Whether the incoming pose is frozen.
   * @return Empty unless this is an exact half-turn quadrant. */
  HS_FLASH_MEMBER FrozenGrains acquire(Canvas &canvas, uint16_t serial,
                                       bool incoming) {
    using Strip = FrozenGrains;
    auto &key = keys[canvas.frame_number() & 1];
    const auto &c = canvas.clip();
    if (!canvas.fixed_display_band() || !canvas.keeps_stale_pixels() ||
        c.w != Strip::CANVAS_WIDTH || c.h != Strip::CANVAS_HEIGHT ||
        c.margin != Strip::MARGIN ||
        (c.y_start != 0 && c.y_start != Strip::BAND) ||
        c.y_end != c.y_start + Strip::BAND ||
        (c.x_start != 0 && c.x_start != Strip::ARM_WIDTH) ||
        c.x_end != c.x_start + Strip::ARM_WIDTH) {
      key = 0;
      return {};
    }
    const bool south = c.y_start != 0;
    Strip strip{
        canvas.data() + (south ? 0 : Strip::RENDER_ROWS * Strip::CANVAS_WIDTH),
        c.render_x_start(), (south || incoming) ? Strip::SKIPPED_ROWS : 0};
    const uint32_t tag = (uint32_t{serial} << 4) | (incoming ? 8u : 0u) |
                         (south ? 4u : 0u) | (c.x_start ? 2u : 0u) | 1u;
    if (tag != key) {
      std::memset(strip.bits(), 0, Strip::BYTES);
      key = tag;
    }
    return strip;
  }
};

/** @brief Per-draw polar displacement, independent of the shader's pose.
 * @details Borrows one column from scratch arena B for its lifetime.
 * Knotwork preparation can fill arena A. Shade columns sequentially.
 * @tparam W Display width.
 * @tparam H Display height. */
template <int W, int H> struct CrumbleRows {
  /// Trigonometric samples at physical pixel centers.
  using Lut = math::TrigLUT<W, H>;
  /// Display latitude bounds and pole coverage.
  using Geometry = math::DisplayGeometry<H>;

  bool incoming;         ///< True while the new preset falls into place.
  float time;            ///< Descent clock.
  float amplitude;       ///< Grain noise strength.
  uint32_t seed;         ///< Preset edge hash.
  float travel;          ///< Common entry displacement in display rows.
  FrozenGrains frozen{}; ///< Optional frozen source strip.
  float entry_lag;       ///< Remaining entry stagger in display rows.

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
  HS_HOT_INLINE float jitter(int x, int y) const {
    const int column = (x + seed % W) % W;
    const auto direction = Pattern::SphereDirection::from_unit(
        math::pixel_to_vector<W, H>(column, y));
    const float clump =
        Pattern::sample_sphere_lut(Pattern::polar_noise(), direction);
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
    const float blend = math::unit_smoothstep(f);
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
   * @param end Exclusive end of the destination band.
   * @return Fractional destination row, or H for a drained or culled grain. */
  HS_HOT_INLINE float landing(int x, int y, float clock, int end = H) const {
    if (incoming) {
      const float depth = H - 1 - y;
      // Depth alone gives the bottom row identical starts at every longitude.
      const float spread = 0.45f * amplitude * depth + 0.24f * entry_lag;
      float position = travel - 0.55f * depth - 0.24f * entry_lag;
      if (position + spread < 0.0f)
        return H;
      if (position - spread >= y)
        return static_cast<float>(y);
      if (y >= end && position - spread >= end + 0.5f)
        return H;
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

private:
  ScratchScope scratch{scratch_arena_b};
  float *const landing_rows = scratch_arena_b.allocate_n<float>(H);

  /** @brief Resolves one column before the shader and its tables are hot.
   * @param x Display column.
   * @param first First source row.
   * @param last Last source row.
   * @param end Exclusive end of the destination band.
   * @return Landing positions indexed by source row. */
  HS_HOT_FLASH_MEMBER const float *landings(int x, int first, int last,
                                            int end) const {
    const float clock = column_clock(x);
    float *const positions = landing_rows;
    for (int y = last; y >= first; --y)
      positions[y] = landing(x, y, clock, end);
    return positions;
  }

public:
  /** @brief Composites southern grains first, sampling only visible landings.
   * @tparam Sample Callable returning a color for a source row.
   * @tparam Display Converts one source color to a screen pixel.
   * @param canvas Destination with a cleared clip.
   * @param x Display column.
   * @param sample Prepared column shader.
   * @param display Source to display conversion. */
  template <typename Sample, typename Display = std::identity>
  HS_HOT_FLASH_MEMBER void crumble_column(Canvas &canvas, int x,
                                          Sample &&sample,
                                          Display display = {}) const {
    constexpr float CUTOFF = Filter::Screen::SPLAT_TAP_CUTOFF;
    if (!canvas.clip_contains_x(x))
      return;
    Pipeline<W, H> terminal;
    const int start = canvas.clip().render_y_start();
    const int end = std::min(canvas.clip().render_y_end(),
                             H - int(!incoming && Geometry::HAS_SOUTH_POLE));
    // Outgoing grains only move south. Allow one row for roundoff in phi_to_y.
    const int last = incoming ? H - 1 : std::min(H - 1, end);
    const int first = incoming ? start : 0;
    const float *positions = landings(x, first, last, end);
    for (int y = last; y >= first; --y) {
      const float dest = positions[y];
      if (dest >= end || dest < start - 1)
        continue;
      const auto taps = Filter::Screen::splat_taps<W, H>(0.0f, dest);
      const bool top = taps.y0 >= start && taps.v00 > CUTOFF;
      const bool bottom = taps.y1 < end && taps.v01 > CUTOFF;
      if (!top && !bottom)
        continue;
      Pixel pixel;
      if (frozen.pixels && y >= frozen.y0 &&
          y < frozen.y0 + FrozenGrains::ROWS) {
        const int slot = frozen.column(x) + y - frozen.y0;
        auto &valid = frozen.bits()[slot / 8];
        const unsigned mask = 1u << (slot % 8);
        if (!(valid & mask)) {
          frozen.pixels[slot] = display(sample(y));
          valid |= mask;
        }
        pixel = frozen.pixels[slot];
      } else {
        pixel = display(sample(y));
      }
      if (top)
        terminal.plot_in_bounds(canvas, x, taps.y0, pixel, 0.0f, taps.v00);
      if (bottom)
        terminal.plot_in_bounds(canvas, x, taps.y1, pixel, 0.0f, taps.v01);
    }
  }
};

} // namespace Scan
