/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 */
#pragma once

/** @file
 * @brief Shared filter test fixtures. */
#include "tests/vec_test_util.h"

#include "core/animation/orientation.h"
#include "core/math/mobius.h"
#include "core/math/vector.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstddef>
#include <span>
#include <type_traits>

#include "core/render/filter.h"
#include "core/render/filter/feedback_warp_cache.h"
#include "core/render/filter/pixel_feedback.h"
#include "core/render/canvas.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/temporal_oracle.h"
#include <vector>

namespace hs_test::filter_tests {

static_assert(hs::H_OFFSET == 0,
              "tests/filter/ cases assume no virtual south rows; the "
              "offset-3 mapping is covered by tests/test_h_offset_renorm.h");

/**
 * @brief Publishes one solid history frame.
 * @param fx Effect holding the frame buffers.
 * @param color Pixel value for the whole canvas.
 */
inline void publish_solid(StubEffect &fx, const Pixel &color) {
  {
    Canvas canvas(fx);
    std::fill_n(canvas.data(), fx.width() * fx.height(), color);
  }
  fx.advance_display();
}

/**
 * @brief Unity-fade feedback with no noise warp.
 * @param downsample Coarse field downsample factor.
 * @return Feedback style.
 */
inline ::Feedback::Style unity_feedback_style(int downsample = 4) {
  ::Feedback::Style style{};
  style.noise = nullptr;
  style.fade = 1.0f;
  style.downsample = downsample;
  return style;
}

/** @brief Shifts longitude at fixed latitude.
 * @param point Spherical coordinates.
 * @param radians Longitude offset.
 * @return Shifted direction. */
inline math::Vector shift_longitude(const math::Spherical &point,
                                    float radians) {
  return math::Vector(math::Spherical(point.theta + radians, point.phi));
}

/** @brief Shifts longitude at fixed latitude.
 * @param v Sample direction.
 * @param radians Longitude offset.
 * @return Shifted direction. */
inline math::Vector shift_longitude(const math::Vector &v, float radians) {
  return shift_longitude(math::Spherical(v), radians);
}

/** @brief Accepts a direct plot at integer screen coordinates. */
template <typename P>
concept RawFramePlotter = requires(P &pipeline, Canvas &canvas) {
  pipeline.plot(canvas, 0, 0, Pixel{}, 0.0f, 1.0f);
};

/** @brief Exposes a plot entry point with explicit sample time. */
template <typename P>
concept RawTimedPlotter = requires(P &pipeline, Canvas &canvas) {
  pipeline.plot_at(canvas, math::X_AXIS, Pixel{}, 0.0f, 1.0f, 0.5f);
} || requires(P &pipeline, Canvas &canvas) {
  pipeline.plot_transformed_at(canvas, math::X_AXIS, Pixel{}, 0.0f, 1.0f, 0.5f);
} || requires(P &pipeline, Canvas &canvas) {
  pipeline.plot_projected_at(canvas, math::PixelCoords{}, Pixel{}, 0.0f, 1.0f,
                             0.5f);
} || requires(P &pipeline, Canvas &canvas) {
  pipeline.plot_column_at(canvas, math::PixelCoords{}, 0, Pixel{}, 0.0f, 1.0f,
                          0.5f);
} || requires(P &pipeline, Canvas &canvas) {
  pipeline.plot_screen_at(canvas, 0.0f, 0.0f, Pixel{}, 0.0f, 1.0f, 0.5f);
};

/** @brief Exposes a direct flush with canvas and alpha. */
template <typename P>
concept TerminalFlusher =
    requires(P &pipeline, Canvas &canvas) { pipeline.flush(canvas, 1.0f); };

/** @brief Can begin a replacement frame with canvas and alpha. */
template <typename P>
concept ReplacementFrameStarter = requires(P &pipeline, Canvas &canvas) {
  pipeline.begin_frame(canvas, 1.0f);
};
} // namespace hs_test::filter_tests
