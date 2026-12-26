/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Compile checks for column-time ring pipelines.
 */
#include "core/engine/engine.h"
#include "core/render/filter.h"
#include "core/render/plot/shapes.h"

#if defined(HS_RING_COLUMN_WORLD)
/// Ring pipeline with world-space trails.
using RingPipeline =
    Pipeline<8, 8, Filter::World::Trails<16>, Filter::Screen::AntiAlias<8, 8>>;
#elif defined(HS_RING_COLUMN_DIRECT)
/// Direct antialiasing sink.
using RingPipeline = Filter::Screen::DirectAntiAliasSink<8, 8>;
#else
/// Screen-space antialiasing pipeline.
using RingPipeline = Pipeline<8, 8, Filter::Screen::AntiAlias<8, 8>>;
#endif

/** @brief Draws a ring through a prepared feedback frame.
 * @tparam Stages Pipeline stages before feedback.
 * @param pipeline Feedback pipeline.
 * @param canvas Render target.
 * @param geometry Ring geometry at column time. */
template <typename... Stages>
void draw_prepared_ring(
    Pipeline<8, 8, Stages..., Filter::Pixel::Feedback<8, 8>> &pipeline,
    Canvas &canvas, const Plot::GeometryCallback &geometry) {
  auto &frame = pipeline.begin_frame(canvas, 1.0f);
  Plot::draw_ring_columns<8, 8>(frame, canvas, geometry,
                                [](const math::Vector &, Fragment &) {});
}

/// Prepared ring with orientation and antialiasing.
template void
draw_prepared_ring<Filter::World::Orient, Filter::Screen::AntiAlias<8, 8>>(
    Pipeline<8, 8, Filter::World::Orient, Filter::Screen::AntiAlias<8, 8>,
             Filter::Pixel::Feedback<8, 8>> &,
    Canvas &, const Plot::GeometryCallback &);
/// Prepared ring with hole masking and antialiasing.
template void
draw_prepared_ring<Filter::World::Hole, Filter::Screen::AntiAlias<8, 8>>(
    Pipeline<8, 8, Filter::World::Hole, Filter::Screen::AntiAlias<8, 8>,
             Filter::Pixel::Feedback<8, 8>> &,
    Canvas &, const Plot::GeometryCallback &);
// Doxygen cannot match the nested trail template to the variadic overload.
/// @cond
/// Prepared ring with trails and blur.
template void
draw_prepared_ring<Filter::World::Trails<16>, Filter::Screen::Blur<8, 8>>(
    Pipeline<8, 8, Filter::World::Trails<16>, Filter::Screen::Blur<8, 8>,
             Filter::Pixel::Feedback<8, 8>> &,
    Canvas &, const Plot::GeometryCallback &);
/// @endcond

/** @brief Draws a ring through the selected pipeline.
 * @param pipeline Ring pipeline.
 * @param canvas Render target.
 * @param geometry Ring geometry at column time. */
void draw_ring(RingPipeline &pipeline, Canvas &canvas,
               const Plot::GeometryCallback &geometry) {
  Plot::draw_ring_columns<8, 8>(pipeline, canvas, geometry,
                                [](const math::Vector &, Fragment &) {});
}
