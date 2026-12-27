/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/render/filter/pipeline.h"
#include "core/color/color.h"
#include "core/render/canvas.h"
#include "core/engine/concepts.h"
#include "core/render/filter/trail_store.h"

/**
 * @file screen_trails.h
 * @brief Filter::Screen::Trails: an arena-backed set of fading screen-space
 * trail points, re-emitted and aged once per frame.
 */

namespace Filter {
namespace Screen {

/**
 * @brief Manages 2D screen-space trails.
 */
template <int MAX_PIXELS = 1024> class Trails : public Is2DWithHistory {
  static constexpr int MAX_LIFETIME =
      1 << 24; ///< Largest consecutive float integer.

public:
  static_assert(MAX_PIXELS > 0, "Screen::Trails capacity must be positive");
  /// Re-emits each point at its own coordinate; never samples the framebuffer.
  static constexpr bool reads_outside_band = false;

  /**
   * @brief Constructs a screen trail buffer with the given fade lifetime.
   * @param lifetime Per-frame fade divisor in frames, in [1, 16777216].
   */
  Trails(int lifetime) : lifetime(checked_lifetime(lifetime)) {}

  /**
   * @brief Retunes the trail length at runtime.
   * @param new_lifetime New fade divisor in frames, in [1, 16777216].
   * @details Shortening caps buffered points to the new remaining lifetime.
   */
  void set_lifetime(int new_lifetime) {
    checked_lifetime(new_lifetime);
    if (new_lifetime < lifetime && points) {
      points.check_storage_alive("Screen::Trails");
      for (DecayPixel &point : points.live())
        point.ttl = fminf(point.ttl, static_cast<float>(new_lifetime));
    }
    lifetime = new_lifetime;
  }

  /** @brief One screen trail point: position plus remaining lifetime. */
  struct DecayPixel {
    float x;   /**< Pixel column. */
    float y;   /**< Pixel row. */
    float ttl; /**< Remaining lifetime in frames. */
  };

  /** @brief Persistent bytes init_storage() reserves. */
  static constexpr size_t STORAGE_BYTES =
      Filter::detail::TrailStore<DecayPixel, MAX_PIXELS>::STORAGE_BYTES;

  /**
   * @brief Allocates the decay-pixel storage from the persistent arena.
   * @param arena Persistent arena supplying MAX_PIXELS DecayPixel slots.
   */
  void init_storage(Arena &arena) { points.init_storage(arena, "screen"); }

  /**
   * @brief Forwards the current sample and seeds a fading screen trail point.
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param color Source color, forwarded unchanged this frame.
   * @param age Incoming age (frames); ttl = lifetime - age, seeded only if positive.
   * Negative ages must keep ttl at or below 16777216 frames.
   * @param alpha Blend alpha in [0, 1]; samples at or below MIN_TRAIL_ALPHA
   * seed no trail point but are still forwarded downstream.
   * @tparam PassFnT Downstream callback type.
   * @param pass Downstream 2D callback.
   * @details At MAX_PIXELS the last occupied slot is replaced. Decay compacts
   * slots without preserving age order. A fresh sample is forwarded immediately
   * and emitted again by flush() in the same frame, so both contributions
   * composite at its position.
   */
  template <typename PassFnT>
  void plot(float x, float y, const ::Pixel &color, float age, float alpha,
            PassFnT &&pass) {
    pass(x, y, color, age, alpha);

    if (alpha <= MIN_TRAIL_ALPHA)
      return;

    float ttl = static_cast<float>(lifetime) - age;
    if (ttl > 0.0f) {
      HS_CHECK(points, "Screen::Trails::plot: storage missing");
      points.check_storage_alive("Screen::Trails");
      points.append({x, y, ttl});
    }
  }

  /**
   * @brief Re-emits each buffered trail point colored by @p trailFn.
   * @param trailFn Callback producing trail color/alpha from (x, y, t).
   * @param alpha Global blend alpha in [0, 1].
   * @tparam PassFnT Downstream callback type.
   * @param pass Downstream 2D callback.
   * @details The unused Canvas parameter satisfies the 2D flush signature; ages
   * all points one frame after emission.
   */
  template <typename PassFnT>
  void flush(Canvas &, const ScreenTrailRef &trailFn, float alpha,
             PassFnT &&pass) {
    HS_CHECK(points, "Screen::Trails::flush: storage missing");
    points.check_storage_alive("Screen::Trails");
    for (const DecayPixel &point : points.live()) {
      const float t = Filter::detail::trail_progress(point.ttl, lifetime);
      const Color4 color = trailFn(point.x, point.y, t);
      if (color.alpha > MIN_TRAIL_ALPHA) {
        const float age =
            Filter::detail::trail_age(point.ttl, static_cast<float>(lifetime));
        pass(point.x, point.y, color.color, age, alpha * color.alpha);
      }
    }
    points.age_and_compact();
  }

private:
  /** @brief Checks the trail fade divisor.
   * @param lifetime Requested duration in frames.
   * @return Validated lifetime. */
  static int checked_lifetime(int lifetime) {
    HS_CHECK(lifetime > 0, "Screen::Trails: lifetime %d must be positive",
             lifetime);
    HS_CHECK(lifetime <= MAX_LIFETIME, "Screen::Trails: lifetime %d exceeds %d",
             lifetime, MAX_LIFETIME);
    return lifetime;
  }

  /**
   * @brief Trail alpha at or below which a sample seeds nothing and a buffered point
   * emits nothing.
   */
  static constexpr float MIN_TRAIL_ALPHA = TRAIL_EMIT_ALPHA_FLOOR;

  int lifetime;
  Filter::detail::TrailStore<DecayPixel, MAX_PIXELS> points;
};

} // namespace Screen
} // namespace Filter
