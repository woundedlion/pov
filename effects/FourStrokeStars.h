/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/** @file FourStrokeStars.h
 * @brief Stationary Fibonacci stars sharing a four-stroke motion direction.
 */

#include "core/animation/orientation.h"
#include "core/engine/engine.h"
#include "core/math/pixel_mapping.h"
#include "core/platform/effect_identity.h"
#include "core/render/scan/four_stroke.h"

#include <optional>

namespace hs_test::effects_tests {
struct FourStrokeStarsWhiteBox;
} // namespace hs_test::effects_tests

/** @brief Scans five-point stars with a common wandering world-space light/dark edge cue.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels. */
template <int W, int H> class FourStrokeStars : public Effect {
public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::FourStrokeStars::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /** @brief Constructs the W by H star field. */
  HS_FLASH_MEMBER FourStrokeStars()
      : Effect(W, H, {.replaces_frame = true, .can_skip_frames = true}) {}

  /** @brief Places the stationary stars and starts the direction walk. */
  HS_FLASH_MEMBER void init() override {
    register_described_params<&FourStrokeStars::parameter_fields>(params);
    for (int i = 0; i < STAR_COUNT; ++i)
      bases[i] = math::make_basis(math::Quaternion(1, 0, 0, 0),
                                  math::fib_spiral(STAR_COUNT, 0.5f, i));
    contours = persistent_arena.make<Contours>();
    prepare_contours();
    timeline.add(0, Animation::RandomWalk<W>(
                        direction, math::Y_AXIS, noise,
                        Animation::RandomWalk<W>::Options::Languid()));
  }

  /** @brief Shades the fixed footprints using the current global direction. */
  HS_HOT_FLASH_MEMBER void draw_frame() override {
    Canvas canvas(*this);
    const uint32_t skipped = display_cursor.advance(canvas.scheduled_frame());
    for (uint32_t i = 0; i < skipped; ++i)
      timeline.step(canvas);
    timeline.step(canvas);
    static constexpr Pixel BASE_COLOR = FourStroke::linear_rgb(0xb5b5b5);
    const auto base = [](const math::Vector &, Fragment &fragment) {
      fragment.color = Color4(BASE_COLOR, 1);
    };
    const auto walk_arrow = direction.orient(math::Y_AXIS);
    const auto arrow = params.reverse ? -walk_arrow : walk_arrow;
    const float row_step = math::DisplayGeometry<H>::RADIANS_PER_ROW;
    const float pixel_angle = math::coarse_pixel_pitch<W, H>();
    const Pixel background =
        params.black_background ? Pixel(0, 0, 0) : FourStroke::GRAY;
    canvas.fill_display_clip(background);
    for (int i = 0; i < STAR_COUNT; ++i) {
      const auto shape = star(i);
      constexpr float REFERENCE_TILE_PIXELS = 64;
      const float angular_width =
          params.reference ? 2 * shape.circumradius / REFERENCE_TILE_PIXELS
                           : 0.25f * shape.plane_d;
      const float rim_scale = std::min(1.f, angular_width / pixel_angle);
      const Scan::FourStrokeMaterial material{
          .controls = {.width = params.width * rim_scale,
                       .strength = params.strength,
                       .mode = params.reference
                                   ? FourStroke::Mode::REFERENCE_POLARITY
                                   : FourStroke::Mode::DIRECTIONAL_CONTRAST},
          .base = base,
          .arrow = arrow,
          .strip_direction =
              params.reference
                  ? std::optional{screen_direction(bases[i].v, arrow, row_step)}
                  : std::nullopt,
          .constant_base = BASE_COLOR};
      Scan::Star::draw<W, H>(pipeline, canvas, shape, (*contours)[i], material);
    }
  }

private:
  friend struct ::hs_test::effects_tests::FourStrokeStarsWhiteBox;

  static constexpr int STAR_COUNT = 18; ///< Number of Fibonacci sites.
  /// Static output-pixel outlines for the star field.
  using Contours = std::array<Scan::ProjectedStar<W, H>, STAR_COUNT>;
  static constexpr size_t FOOTPRINT_BYTES =
      sizeof(Contours) + alignof(Contours);
  static_assert(
      FOOTPRINT_BYTES <= DEVICE_PERSISTENT_BUDGET,
      "FourStrokeStars persistent footprint exceeds the default partition");

  Contours *contours = nullptr;      ///< Prepared in arena storage.
  DisplayFrameCursor display_cursor; ///< Scheduled timeline position.

  static FourStroke::Direction
  screen_direction(math::Vector axis, math::Vector arrow, float row_step) {
    const float latitude_sine = std::hypot(axis.x, axis.z);
    if (latitude_sine == 0)
      return {};
    const math::Vector east{-axis.z / latitude_sine, 0, axis.x / latitude_sine};
    const float horizontal = math::dot(arrow, east);
    const float vertical = math::dot(arrow, math::cross(axis, east));
    const float x = horizontal / (latitude_sine * (math::TWO_PI_F / W));
    const float y = vertical / row_step;
    const float length = std::hypot(x, y);
    if (length == 0)
      return {};
    const float scale = std::hypot(horizontal, vertical) / length;
    return {x * scale, y * scale};
  }

  SDF::Star star(int i) const {
    constexpr float RADIUS = 0.20f;
    constexpr int TIPS = 5;
    return SDF::Star(Render::Star(bases[i], RADIUS, TIPS));
  }

  HS_FLASH_MEMBER void prepare_contours() {
    for (int i = 0; i < STAR_COUNT; ++i)
      (*contours)[i].prepare(star(i));
  }

  struct Params {
    float strength = 1;            ///< Linear RGB mix.
    int width = 1;                 ///< Inner width multiplier in pixels before
                                   ///< scaling by the mode's `rim_scale`.
    bool reference = true;         ///< Opposing strips of a translated
                                   ///< silhouette. False selects directional
                                   ///< contrast.
    bool reverse = false;          ///< Negate the common world-space direction.
    bool black_background = false; ///< Use a black backdrop.
  } params;                        ///< Live material controls.
  /** @brief Describes the exposed material controls.
   * @return Parameter field descriptors in display order. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, float>{.id = "strength",
                                      .member = &Params::strength,
                                      .name = "Strength",
                                      .spec = {.min = 0, .max = 1}},
        Control::Field<Params, int>{.id = "width",
                                    .member = &Params::width,
                                    .name = "Edge Width",
                                    .spec = {.min = 1, .max = 2}},
        Control::Field<Params, bool>{.id = "reference",
                                     .member = &Params::reference,
                                     .name = "Reference Polarity",
                                     .spec = {}},
        Control::Field<Params, bool>{.id = "reverse",
                                     .member = &Params::reverse,
                                     .name = "Reverse Direction",
                                     .spec = {}},
        Control::Field<Params, bool>{.id = "black_background",
                                     .member = &Params::black_background,
                                     .name = "Black Background",
                                     .spec = {}}};
  }
  std::array<math::Basis, STAR_COUNT>
      bases;                     ///< Fixed star frames in sphere coordinates.
  math::Orientation<> direction; ///< Pose rotating the shared cue direction.
  FastNoiseLite noise;           ///< Noise source for the direction walk.
  Timeline timeline;             ///< Advances the single direction walk.
  Pipeline<W, H> pipeline;       ///< Scan output pipeline.
};
