/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file RingSpin.h
 * @brief Spinning great-circle rings that wander the sphere behind motion-blur
 *        trails.
 */

#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include <array>
#include "core/engine/engine.h"
#include "core/render/filter/pipeline.h"

// Unit-test accessor for the ring pool's orientations and stroke geometry.
namespace hs_test {
namespace effects_tests {
struct RingSpinWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/**
 * @brief Spinning great-circle rings that wander the sphere.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Each ring's orientation follows a random-walk over the sphere and
 * leaves a motion-blur trail that fades in color and alpha along its length.
 */
template <int W, int H> class RingSpin : public Effect {
public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::RingSpin::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /** @brief Per-column driver blanking mode. */
  enum class Strobe { ENABLED, DISABLED };

  /**
   * @brief Constructs the effect at the W x H canvas resolution.
   * @param strobe Per-column driver blanking mode.
   */
  HS_FLASH_MEMBER explicit RingSpin(Strobe strobe = Strobe::ENABLED)
      : Effect(W, H,
               pipeline_config<decltype(filters)>(
                   {.strobe = strobe == Strobe::ENABLED})) {}

  /**
   * @brief Allocates rings, registers params, bakes palettes, and spawns rings.
   */
  HS_FLASH_MEMBER void init() override {
    register_described_params<&RingSpin::parameter_fields>(params);

    // Inset the source into the middle band, then fade alpha at the edges.
    // Wrap=false so the top edge resolves to the source's last stop
    // (wrap_t(1)==0 would fold it to black).
    InsetModifier inset;
    EdgeAlphaShade edge_fade;
    const ProceduralPalette SOURCES[NUM_PALETTES] = {
        Palettes::ICE_MELT, Palettes::UNDERSEA, Palettes::MANGO_PEEL,
        Palettes::RICH_SUNSET};
    for (int i = 0; i < NUM_PALETTES; ++i) {
      StaticPalette<ProceduralPalette, Coords<InsetModifier>,
                    Colors<EdgeAlphaShade>, /*Wrap=*/false>
          v;
      v.bind(&SOURCES[i], &inset, &edge_fade);
      baked_palettes[i].bake(persistent_arena, v);
    }

    rings = persistent_arena.make_n_indexed<Ring>(NUM_RINGS, [&](size_t i) {
      return Ring(&baked_palettes[i % NUM_PALETTES].view());
    });
    for (int i = 0; i < NUM_RINGS; ++i) {
      Ring &r = rings[i];
      timeline.add(0, Animation::RandomWalk<W>(
                          r.orientation, math::Y_AXIS, r.noise,
                          Animation::RandomWalk<W>::Options::Energetic()));
    }
  }

  /**
   * @brief Advances the timeline and draws each ring's trail.
   * @details Steps the timeline, then draws each ring's trail back-to-front,
   * fading color and alpha along the trail. Each column sees every trail
   * slot's axis at its sweep time, between the slot's position a frame ago
   * and now.
   */
  void draw_frame() override {
    Canvas canvas(*this);
    {
      HS_PROFILE(rs_timeline_step);
      timeline.step(canvas);
    }

    HS_PROFILE(rs_draw_rings);
    const bool temporal = !Spacetime::flat_surface();
    for (int i = 0; i < NUM_RINGS; ++i) {
      Ring &ring = rings[i];
      ring.trail.record(ring.orientation);
      // One fused scan per trail frame (see RingGroup for the blend-order and
      // AA-tail contract).
      deep_tween_frames(ring.trail, [&](size_t record, size_t first,
                                        const math::Quaternion *qs,
                                        const float *ts, int count) {
        TrailSlots trail_slots;
        int slots = 0;
        const float PIXEL_WIDTH = math::coarse_pixel_pitch<W, H>();
        for (int j = 0; j < count; ++j) {
          float t = ts[j];
          // Length-fade comes from the palette's alpha vignette, not a t term.
          Color4 c = ring.palette->get(1.0f - t);
          c.alpha = c.alpha * params.alpha;
          if (c.alpha <= Filter::TRAIL_EMIT_ALPHA_FLOOR)
            continue;

          // SDF::Ring takes a half-width; the band thickens at the trail
          // head and tail.
          const float th = trail_half_width(t, PIXEL_WIDTH);
          trail_slots.shapes[slots] = SDF::Ring(
              Render::Ring(math::make_basis(qs[j], math::Y_AXIS), 1.0f), th);
          trail_slots.colors[slots] = c;
          if (temporal)
            trail_slots.previous[slots] =
                previous_axis(ring.trail, record, first + j);
          ++slots;
        }
        if (slots == 0)
          return;

        HS_PROFILE(rs_ring_scan);
        Scan::RingGroup::draw<W, H>(
            filters, canvas, trail_slots.shapes, slots,
            [&](int s, const math::Vector &, Fragment &f) {
              f.color = trail_slots.colors[s];
            },
            params.debug_bb, temporal ? trail_slots.previous : nullptr);
      });
    }
  }

private:
  friend struct ::hs_test::effects_tests::RingSpinWhiteBox;

  /**
   * @brief Stroke half-width along the ring trail.
   * @param t Normalized position along the trail.
   * @param pixel_width Angular pixel pitch in radians.
   * @return Angular half-width in radians.
   */
  HS_HOT_INLINE float trail_half_width(float t, float pixel_width) const {
    return ((t < 0.01f || t > 0.95f) ? 2.0f * pixel_width
                                     : 1.0f * pixel_width) *
           params.thickness;
  }

  /**
   * @brief Ring axis a trail slot had at the previous frame endpoint.
   * @param trail Ring trail holding the slot.
   * @param record Trail record index.
   * @param sub Sub-position index within the record.
   * @return The axis at the same sub-position one record older, which held
   *         the slot's age a frame ago; the slot's own axis for the oldest
   *         record.
   */
  template <typename TrailT>
  HS_FLASH_MEMBER static math::Vector previous_axis(const TrailT &trail,
                                                    size_t record, size_t sub) {
    const auto &frame = trail.get(record);
    if (record > 0 && frame.length() > 1) {
      const float fraction = static_cast<float>(sub) / (frame.length() - 1);
      return math::make_basis(trail.get(record - 1).sample(fraction),
                              math::Y_AXIS)
          .v;
    }
    return math::make_basis(frame.get(static_cast<int>(sub)), math::Y_AXIS).v;
  }

  static constexpr int TRAIL_LENGTH = 19; // trail samples per ring
  static constexpr int NUM_RINGS = 4;
  static constexpr int NUM_PALETTES = 4;

  /**
   * @brief One ring: palette, orientation, trail, and random-walk noise.
   * @details The great circle is the Y_AXIS plane under each trail
   * orientation.
   */
  struct Ring {
    const BakedPalette *palette;
    math::Orientation<> orientation;
    Animation::OrientationTrail<math::Orientation<>, TRAIL_LENGTH> trail;
    FastNoiseLite noise;
    /**
     * @brief Constructs a ring drawing from palette @p p.
     * @param p Baked palette used to color the ring's trail.
     */
    Ring(const BakedPalette *p) : palette(p) {}
  };

  /// Trail sub-positions per fused ring scan.
  static constexpr int SUB_CAP = decltype(Ring::orientation)::CAPACITY;
  static_assert(SUB_CAP <= Scan::RingGroup::MAX_RINGS);

  /** @brief Stack-resident slots of one fused ring scan. */
  struct TrailSlots {
    Color4 colors[SUB_CAP];         /**< Colour per slot. */
    SDF::Ring shapes[SUB_CAP];      /**< Ring geometry per slot. */
    math::Vector previous[SUB_CAP]; /**< Axis per slot a frame ago. */
  };
  static_assert(sizeof(TrailSlots) <= 512,
                "RingSpin trail slots must stay a small stack struct");

  Timeline timeline;
  Pipeline<W, H> filters;
  Ring *rings = nullptr;

  std::array<BakedPaletteStorage, NUM_PALETTES> baked_palettes;

  /**
   * @brief Tunable rendering parameters for the effect.
   */
  struct Params {
    float alpha = 0.5f;     /**< Global trail opacity multiplier in [0, 1]. */
    float thickness = 0.8f; /**< Ring line thickness multiplier (unitless). */
    bool debug_bb = false;  /**< Whether to draw each ring's bounding box. */
  } params;

  /** @brief GUI parameter descriptions, in registration order.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, float>{.id = "alpha",
                                      .member = &Params::alpha,
                                      .name = "Alpha",
                                      .spec = {.min = 0.0f, .max = 1.0f}},
        Control::Field<Params, float>{.id = "thickness",
                                      .member = &Params::thickness,
                                      .name = "Thickness",
                                      .spec = {.min = 0.01f, .max = 10.0f}},
        Control::Field<Params, bool>{.id = "debug_bb",
                                     .member = &Params::debug_bb,
                                     .name = "Debug BB",
                                     .spec = {.min = 0, .max = 1}}};
  }

  // Persistent: the ring pool and one vignette palette LUT per palette.
  static constexpr size_t FOOTPRINT_BYTES =
      NUM_RINGS * sizeof(Ring) +
      NUM_PALETTES * BakedPalette::required_arena_bytes();
  static_assert(FOOTPRINT_BYTES <= DEVICE_PERSISTENT_BUDGET,
                "RingSpin persistent footprint exceeds the default partition; "
                "retune TRAIL_LENGTH/NUM_RINGS or carve arenas");
};
