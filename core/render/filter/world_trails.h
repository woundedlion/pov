/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/render/filter/pipeline.h"
#include "core/math/geometry.h"
#include "core/color/color.h"
#include "core/render/canvas.h"
#include "core/engine/concepts.h"
#include "core/render/filter/trail_store.h"

/**
 * @file world_trails.h
 * @brief Filter::World::Trails: an arena-backed array of quantized world-space
 * trail samples, re-emitted and aged once per frame.
 */

namespace Filter {
namespace World {

/**
 * @brief Manages 3D world-space trails.
 * @tparam Capacity Maximum number of live samples.
 */
template <int Capacity> class Trails : public Is3DWithHistory {
public:
  static_assert(Capacity > 0, "World::Trails capacity must be positive");
  /// Quantized samples are not exactly unit.
  static constexpr bool emits_nonunit_world = true;
  /// Never samples the framebuffer.
  static constexpr bool reads_outside_band = false;
  /// Plotted points pass through unmoved.
  static constexpr bool world_transform_is_identity = true;

  /** @brief One quantized trail sample: unit vector plus remaining lifetime. */
  struct Item {
    math::Snorm3 direction; /**< Quantized world-space direction. */
    uint8_t ttl;            /**< Remaining lifetime in frames. */
    uint8_t pad;            /**< Pads the item to 8 bytes. */
  };
  static_assert(sizeof(Item) == 8, "World::Trails::Item must be 8 bytes");

  /** @brief Persistent bytes init_storage() reserves. */
  static constexpr size_t STORAGE_BYTES =
      Filter::detail::TrailStore<Item, Capacity>::STORAGE_BYTES;

  /**
   * @brief Constructs a world trail buffer with the given fade lifetime.
   * @param lifetime Per-frame fade divisor in frames; must be in [1, 255].
   * @details Upper bound is structural: ttl is a uint8_t, so lifetime > 255
   * would wrap the trail length.
   */
  Trails(int lifetime) : lifetime(checked_lifetime(lifetime)) {}

  /**
   * @brief Retunes the trail length at runtime.
   * @param new_lifetime New fade divisor in frames; must be in [1, 255].
   * @details Shortening caps buffered points to the new remaining lifetime.
   */
  void set_lifetime(int new_lifetime) {
    checked_lifetime(new_lifetime);
    if (new_lifetime < lifetime && items) {
      items.check_storage_alive("World::Trails");
      for (Item &item : items.live())
        item.ttl = static_cast<uint8_t>(std::min<int>(item.ttl, new_lifetime));
    }
    lifetime = new_lifetime;
  }

  /**
   * @brief Allocates flat trail storage from the persistent arena.
   * @param arena Persistent arena supplying Capacity Item slots.
   * @details Must be called from effect init(), not the constructor (arenas
   * aren't ready yet).
   */
  void init_storage(Arena &arena) {
    items.init_storage(arena, "world");
    recorded_samples = 0;
  }

  /**
   * @brief Forwards the current sample and seeds a fading trail point.
   * @param v World-space point on the unit sphere.
   * @param color Source color, forwarded unchanged this frame.
   * @param age Incoming age (frames), non-negative; rounded to the nearest
   * frame before subtracting from lifetime, and seeded only if ttl is positive.
   * @param alpha Blend alpha in [0, 1], forwarded unchanged and NOT gated: a
   * transparent sample still consumes a buffer slot.
   * @tparam PassFnT Downstream callback type.
   * @param pass Downstream 3D callback.
   * @details A point seeded here is still live for this frame's flush(), which
   * re-emits it at the rounded incoming age divided by lifetime (t = 0 for
   * age below half a frame). Fresh samples therefore composite twice per frame:
   * once at the caller's color/alpha, once at the trailFn's.
   * At capacity, a new sample replaces the last occupied slot. Decay compacts
   * slots without preserving age order.
   */
  template <typename PassFnT>
  void plot(const math::Vector &v, const ::Pixel &color, float age, float alpha,
            PassFnT &&pass) {
    pass(v, color, age, alpha);

    record(v, age);
  }

  /** @brief Sets the current fan-out copy. Only copy zero seeds timed history.
   * @param copy Flattened spatial copy index. */
  void select_copy(int copy) { selected_copy = copy; }

  /** @brief Records a timed source sample only for copy zero.
   * @param v Source-space sample.
   * @param age Incoming sample age in frames. */
  void record_world_sample(const math::Vector &v, float age) {
    if (selected_copy == 0)
      record(v, age);
  }

  /** @brief Passes one selected copy and records its source once.
   * @param cv Frame context.
   * @param v Source point.
   * @param color,age,alpha Shading registers.
   * @param t Frame fraction.
   * @param pass Downstream continuation. */
  template <typename PassFnT>
  void plot_at(Canvas &cv, const math::Vector &v, const ::Pixel &color,
               float age, float alpha, float t, PassFnT &&pass) {
    (void)cv;
    (void)t;
    pass(v, color, age, alpha);
    record_world_sample(v, age);
  }

  /**
   * @brief Re-emits each buffered point colored by @p trailFn, then ages every
   * point one frame and culls the dead.
   * @param trailFn Callback producing trail color/alpha from (point, t).
   * @param alpha Global blend alpha in [0, 1].
   * @tparam PassFnT Downstream callback type.
   * @param pass Downstream 3D callback.
   * @details Emits before aging, so a point still renders on the frame its ttl
   * reaches 1 rather than being culled unseen.
   */
  template <typename PassFnT>
  void flush(const WorldTrailRef &trailFn, float alpha, PassFnT &&pass) {
    flush_per_copy(trailFn, alpha, 1,
                   [&](const math::Vector &v, const ::Pixel &color, float age,
                       float opacity, int) { pass(v, color, age, opacity); });
  }

  /** @brief Emits each buffered sample once per copy, then ages it once.
   * @param trailFn Source-space trail color callback.
   * @param alpha Global opacity.
   * @param copies Number of spatial copies.
   * @param pass Continuation taking source point, registers and copy index. */
  template <typename PassFnT>
  void flush_per_copy(const WorldTrailRef &trailFn, float alpha, int copies,
                      PassFnT &&pass) {
    flush_samples([&](const math::Vector &v, float t, float age) {
      const Color4 c = trailFn(v, t);
      if (c.alpha > MIN_TRAIL_ALPHA)
        for (int copy = 0; copy < copies; ++copy)
          pass(v, c.color, age, c.alpha * alpha, copy);
    });
  }

  /** @brief Visits each unshaded source sample, then ages the trail once.
   * @tparam PassFnT Sample callback type.
   * @param pass Receives source direction, fade progress and age in frames. */
  template <typename PassFnT> void flush_samples(PassFnT &&pass) {
    HS_CHECK(items, "World::Trails::flush: storage missing");
    items.check_storage_alive("World::Trails");
    for (const Item &item : items.live()) {
      const math::Vector v = decode(item);
      const float t = Filter::detail::trail_progress(item.ttl, lifetime);
      const int age =
          Filter::detail::trail_age(static_cast<int>(item.ttl), lifetime);
      pass(v, t, static_cast<float>(age));
    }

    items.age_and_compact();
  }

  /**
   * @brief Returns the number of live trail points currently buffered.
   * @return Count of buffered Item entries.
   */
  size_t size() const { return items.size(); }

  /** @brief Source samples submitted since storage initialization.
   * @return Monotonic count modulo the uint32 range, including expired
   * samples and replacements. */
  uint32_t records() const { return recorded_samples; }

private:
  /** @brief Checks the trail fade divisor.
   * @param lifetime Requested duration in frames.
   * @return Validated lifetime. */
  static int checked_lifetime(int lifetime) {
    HS_CHECK(lifetime > 0 && lifetime <= 255,
             "World::Trails: lifetime %d outside [1, 255]", lifetime);
    return lifetime;
  }

  /** @brief Seeds a source sample with rounded incoming age.
   * @param v Source point.
   * @param age Incoming age in frames. */
  void record(const math::Vector &v, float age) {
    HS_AUDIT_CHECK(
        age >= 0.0f,
        "World::Trails: a negative age narrows ttl past the uint8_t range");
    ++recorded_samples;
    const float rounded_age = age + 0.5f;
    if (rounded_age < lifetime) {
      const int ttl = lifetime - static_cast<int>(rounded_age);
      HS_CHECK(items, "World::Trails::plot: storage missing");
      items.check_storage_alive("World::Trails");
      items.append(encode(v, static_cast<uint8_t>(ttl)));
    }
  }

  /**
   * @brief Trail alpha at or below which flush() emits nothing for a buffered
   * point.
   * @details Gates emission only; plot() seeds every sample whatever its
   * alpha.
   */
  static constexpr float MIN_TRAIL_ALPHA = TRAIL_EMIT_ALPHA_FLOOR;

  Filter::detail::TrailStore<Item, Capacity> items;
  uint32_t recorded_samples =
      0; /**< Source submissions, including expired seeds and replacements. */
  int selected_copy = 0; /**< Fan-out index. Zero records timed samples. */
  int lifetime;          /**< Per-frame fade divisor in frames. */
  /**
   * @brief Encodes a unit vector and ttl into a quantized Item.
   * @param v World-space point; each component is clamped to [-1, 1] before scaling.
   * @param ttl Remaining lifetime in frames.
   * @return Packed Item with quantized coordinates.
   */
  static Item encode(const math::Vector &v, uint8_t ttl) {
    return {math::Snorm3::encode(v), ttl, 0};
  }
  /**
   * @brief Decodes a quantized Item back into a near-unit vector.
   * @param item Packed trail sample.
   * @return Reconstructed world-space point.
   * @note Only *near* unit length (int16 quantization); the pipeline
   * renormalizes it ahead of a unit-assuming World filter.
   */
  static math::Vector decode(const Item &item) {
    return item.direction.decode();
  }
};

} // namespace World
} // namespace Filter
