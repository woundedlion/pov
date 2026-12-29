/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Shared scan test fixtures. */
#include <limits>
#include <functional>
#include <optional>
#include <array>
#include <cstdio>

#include "core/render/scan.h"
#include "core/render/scan/column_basis.h"
#include "core/render/scan/mesh_motion.h"
#include "core/render/sdf/volume.h"
#include "core/render/plot.h"
#include "core/render/filter.h"
#include "core/render/canvas.h"
#include "core/render/spacetime.h"
#include "core/math/geometry.h"
#include "tests/mesh_test_util.h"
#include "tests/pixel_test_util.h"
#include "tests/prepared_face_test_access.h"
#include "tests/volume_reference.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"

#include <cfloat>
#include <memory>
#include <utility>
#include <vector>

namespace hs_test::scan_tests {

/**
 * @brief Builds one held placement for every sweep fraction.
 * @tparam W Canvas width.
 * @param centre Volume center in world space.
 * @param q Volume orientation.
 * @return Column table with the same placement at every sweep time.
 */
template <int W>
inline std::unique_ptr<Scan::VolumeColumns<W>>
held_volume_columns(const math::Vector &centre, const math::Quaternion &q) {
  auto columns = std::make_unique<Scan::VolumeColumns<W>>();
  for (int c = 0; c < W / 2; ++c)
    columns->set(c, centre, q);
  return columns;
}

/**
 * @brief Builds a one-face mesh from vertex positions.
 * @param mesh Receives the face.
 * @param count Number of vertices.
 * @param position Callable (size_t i) giving vertex i.
 */
template <typename PositionFn>
inline void build_single_face(MeshState &mesh, size_t count,
                              PositionFn &&position) {
  std::vector<math::Vector> vertices(count);
  std::vector<uint16_t> indices(count);
  for (uint16_t i = 0; i < count; ++i) {
    vertices[i] = position(i);
    indices[i] = i;
  }
  const uint8_t COUNTS[] = {static_cast<uint8_t>(count)};
  build_meshstate(mesh, scratch_arena_a, vertices, COUNTS, indices);
}

/** @brief Captures the coordinates, color, age, and alpha emitted by scans. */
struct EpilogueCapture {
  /** @brief One plotted sample from the scan epilogue. */
  struct Point {
    int x;       ///< Pixel column.
    int y;       ///< Pixel row.
    Pixel color; ///< Emitted RGB color.
    float age;   ///< Fragment age.
    float alpha; ///< Coverage-adjusted opacity.
  };
  /// Samples in plot order.
  std::vector<Point> points;
  /**
   * @brief Records a plotted sample without writing to the canvas.
   * @param x Pixel column.
   * @param y Pixel row.
   * @param color Emitted RGB color.
   * @param age Fragment age.
   * @param alpha Coverage-adjusted opacity.
   */
  void plot(Canvas &, int x, int y, const Pixel &color, float age,
            float alpha) {
    points.push_back({x, y, color, age, alpha});
  }
};

/** @brief Captures coverage per pixel and counts repeated plots.
 * @tparam W Canvas width.
 * @tparam H Canvas height. */
template <int W, int H> struct CoverageCapture {
  std::vector<float> alpha = std::vector<float>(W * H, 0.0f); ///< Per pixel.
  int repeats = 0; ///< Plots landing on an already plotted pixel.

  /** @brief Records one plotted pixel's coverage.
   * @param x Column, wrapped into the canvas.
   * @param y Row.
   * @param a Coverage. */
  void plot(Canvas &, int x, int y, const Pixel &, float, float a) {
    HS_EXPECT_GE(y, 0);
    HS_EXPECT_LT(y, H);
    if (y < 0 || y >= H)
      return;
    const int wrapped_x = (x % W + W) % W;
    float &slot = alpha[static_cast<size_t>(y * W + wrapped_x)];
    if (slot > 0.0f)
      ++repeats;
    slot = a;
  }
};

/**
 * @brief Fills closed knot rows with distinct low-order waves.
 * @tparam N Number of rows.
 * @tparam LUT_N Samples per row, excluding the repeated closing knot.
 * @param knots Rows whose last knot repeats their first.
 */
template <int N, int LUT_N>
inline void build_ring_knots(float (&knots)[N][LUT_N + 1]) {
  for (int i = 0; i < N; ++i) {
    for (int k = 0; k < LUT_N; ++k) {
      const float t = 2.0f * math::PI_F * k / LUT_N;
      knots[i][k] = 0.06f * sinf((i + 2) * t) + 0.03f * cosf(3.0f * t + i);
    }
    knots[i][LUT_N] = knots[i][0];
  }
}

/**
 * @brief Pins Render::pole_lod_aggressiveness for a scope and restores it on exit.
 */
struct ScopedPoleLod {
  float saved; /**< Value in force at construction. */
  /**
   * @brief Pins the knob.
   * @param value Aggressiveness held for the scope.
   */
  explicit ScopedPoleLod(float value) : saved(Render::pole_lod_aggressiveness) {
    Render::pole_lod_aggressiveness = value;
  }
  /** @brief Restores the saved pole LOD aggressiveness. */
  ~ScopedPoleLod() { Render::pole_lod_aggressiveness = saved; }
  ScopedPoleLod(const ScopedPoleLod &) = delete;
  ScopedPoleLod &operator=(const ScopedPoleLod &) = delete;
};

/** @brief Contiguous ring storage that destroys every constructed element. */
template <size_t N> class DistortedRingArray {
public:
  DistortedRingArray() = default;
  DistortedRingArray(const DistortedRingArray &) = delete;
  DistortedRingArray &operator=(const DistortedRingArray &) = delete;
  /** @brief Destroys the constructed rings. */
  ~DistortedRingArray() {
    while (count)
      data()[--count].~DistortedRing();
  }
  /**
   * @brief Constructs the next ring in place.
   * @tparam Args Ring constructor argument types.
   * @param i Index immediately after the constructed rings.
   * @param args Ring constructor arguments.
   */
  template <typename... Args> void emplace(size_t i, Args &&...args) {
    HS_CHECK(i == count && count < N, "ring fixture construction order");
    new (storage + i * sizeof(SDF::DistortedRing))
        SDF::DistortedRing(std::forward<Args>(args)...);
    ++count;
  }
  /**
   * @brief Returns the ring storage.
   * @return Pointer to the first ring slot.
   */
  SDF::DistortedRing *data() {
    return reinterpret_cast<SDF::DistortedRing *>(storage);
  }

private:
  alignas(
      SDF::DistortedRing) unsigned char storage[N * sizeof(SDF::DistortedRing)];
  size_t count = 0;
};

/**
 * @brief Renders a draw through a pipeline into a fresh stub frame.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @tparam PipelineT Destination pipeline type.
 * @tparam DrawFn Draw callback type.
 * @tparam SetupFn Setup callback type.
 * @param pipeline Destination pipeline.
 * @param draw Callable (PipelineT &, Canvas &).
 * @param time Column-time state installed for the draw, or null.
 * @param setup Callable (StubEffect &) run before canvas creation.
 * @return Displayed frame.
 */
template <int W, int H, typename PipelineT, typename DrawFn,
          typename SetupFn = void (*)(StubEffect &)>
inline std::vector<Pixel> render_through(
    PipelineT &pipeline, DrawFn &&draw, const Scan::ColumnBasis *time = nullptr,
    SetupFn &&setup = [](StubEffect &) {}) {
  hs_test::StubEffect fx(W, H);
  setup(fx);
  {
    Canvas canvas(fx);
    std::optional<Scan::ColumnBasisScope> scope;
    if (time)
      scope.emplace(canvas, *time);
    draw(pipeline, canvas);
  }
  fx.advance_display();
  std::vector<Pixel> out;
  capture_frame<W, H>(fx, out);
  return out;
}

/**
 * @brief Renders a draw with a configured stub effect and a default pipeline.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @tparam SetupFn Setup callback type.
 * @tparam DrawFn Draw callback type.
 * @param setup Callable (StubEffect &) run before canvas creation.
 * @param draw Callable (Pipeline<W, H> &, Canvas &).
 * @param time Column-time state installed for the draw, or null.
 * @return Displayed frame.
 */
template <int W, int H, typename SetupFn, typename DrawFn>
inline std::vector<Pixel>
render_stub_frame(SetupFn &&setup, DrawFn &&draw,
                  const Scan::ColumnBasis *time = nullptr) {
  Pipeline<W, H> pipeline;
  return render_through<W, H>(pipeline, std::forward<DrawFn>(draw), time,
                              std::forward<SetupFn>(setup));
}

/** @brief Renders a draw with the default stub configuration.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param draw Callable `(Pipeline<W, H> &, Canvas &)`.
 * @return Displayed frame. */
template <int W, int H, typename DrawFn>
inline std::vector<Pixel> render_stub_frame(DrawFn &&draw) {
  return render_stub_frame<W, H>([](StubEffect &) {},
                                 std::forward<DrawFn>(draw));
}

/** @brief Full-height column band for a scan test.
 * @tparam W,H Canvas dimensions.
 * @param x0 Inclusive first column.
 * @param x1 Exclusive end column.
 * @param margin Render margin in pixels.
 * @return Clip region on the specified canvas. */
template <int W, int H>
constexpr ClipRegion column_clip(int x0, int x1, int margin) {
  return {
      .y_end = H, .x_start = x0, .x_end = x1, .margin = margin, .w = W, .h = H};
}

/**
 * @brief Applies the common partial scan clip without a margin.
 * @param effect Effect whose clip and margin are set.
 */
inline void apply_partial_clip(StubEffect &effect) {
  effect.set_clip(9, 53, 17, 81);
  effect.set_margin(0);
}
} // namespace hs_test::scan_tests
