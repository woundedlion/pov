/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Column walks through world stages that are not rotations, and into
 * world history.
 */

#include "tests/plot_scan/column_pipeline.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief The column splat view preserves world-stage rejection. */
inline void test_column_splat_sink_respects_world_hole() {
  constexpr int W = 96, H = 48;
  using Hole = Filter::World::Hole;
  using Pipe = Pipeline<W, H, Hole, Filter::Screen::Blur<W, H>>;
  const ScopedTemporalSampling sampling(false);
  StubEffect effect(W, H);
  Canvas canvas(effect);
  Pipe pipeline{Hole(math::X_AXIS, 1.0f), Filter::Screen::Blur<W, H>()};
  Plot::ColumnSplatSink<W, H, Pipe> sink(pipeline);
  const Pixel white(65535, 65535, 65535);
  const auto energy = [&] { return frame_energy(canvas_pixels<W, H>(canvas)); };
  HS_EXPECT_TRUE(
      std::isnan(sink.plot_at(canvas, math::X_AXIS, white, 0, 1, 1)));
  HS_EXPECT_EQ(energy(), uint64_t{0});
  HS_EXPECT_TRUE(
      std::isfinite(sink.plot_at(canvas, math::Z_AXIS, white, 0, 1, 1)));
  HS_EXPECT_GT(energy(), uint64_t{0});
}

/** @brief Ring and wireframe endpoints of ColumnPipelineScene, by edge. */
template <int W, int H> struct ForwardSceneEdges {
  const ColumnPipelineScene<W, H> &scene; ///< Source geometry.
  bool ring;                              ///< Ring walk, else wireframe.

  /** @brief Edge count.
   * @return Ring or wireframe edges. */
  size_t count() const {
    return ring ? W / ColumnPipelineScene<W, H>::STRIDE
                : ColumnPipelineScene<W, H>::N;
  }

  /** @brief Writes an edge's source endpoints at a frame fraction.
   * @param edge Edge index.
   * @param t Frame fraction.
   * @param a,b Endpoints. */
  void operator()(size_t edge, float t, math::Vector &a,
                  math::Vector &b) const {
    const size_t next = (edge + 1) % count();
    if (ring) {
      constexpr size_t STRIDE = ColumnPipelineScene<W, H>::STRIDE;
      a = scene.moved(Plot::ring_vertex<W>(scene.basis, 0.3f, edge * STRIDE),
                      t);
      b = scene.moved(Plot::ring_vertex<W>(scene.basis, 0.3f, next * STRIDE),
                      t);
    } else {
      a = scene.moved(scene.vertices[edge], t);
      b = scene.moved(scene.vertices[next], t);
    }
  }
};

/** @brief Each column of a frozen-geometry reference: the pipeline's timed
 *  point plot of every lattice sample at the column's time, kept in that
 *  column.
 * @param pipeline Pipeline whose world stages run in plot_at.
 * @param canvas Scratch frame.
 * @param edges Source edges.
 * @return Row-major pixels. */
template <int W, int H, typename PipelineT, typename Edges>
std::vector<Pixel> forward_reference(PipelineT &pipeline, Canvas &canvas,
                                     const Edges &edges) {
  Plot::ForwardEdges<W, H, PipelineT, Edges> forward(pipeline, canvas, edges,
                                                     nullptr);
  std::vector<std::vector<float>> fractions(edges.count());
  for (size_t e = 0; e < edges.count(); ++e)
    forward.lattice(e, edges.ring, [&](float s) { fractions[e].push_back(s); });
  Fragment shaded;
  ColumnPipelineScene<W, H>::shader()(math::Vector(), shaded, 0.0f);
  std::vector<Pixel> out(size_t(W) * H);
  for (int c = 0; c < W; ++c) {
    const float t = Spacetime::SamplingSurface<W>::time(c);
    for (int y = 0; y < H; ++y)
      canvas(c, y) = Pixel{};
    for (size_t e = 0; e < edges.count(); ++e)
      for (const float s : fractions[e])
        pipeline.plot_at(canvas, forward.source(e, s, t), shaded.color.color,
                         0.0f, shaded.color.alpha, t);
    for (int y = 0; y < H; ++y)
      out[size_t(y) * W + c] = canvas(c, y);
  }
  return out;
}

/** @brief Pixels of a draw into a cleared frame.
 * @param canvas Frame.
 * @param draw Callable `()`.
 * @return Row-major pixels. */
template <int W, int H, typename Draw>
std::vector<Pixel> forward_frame(Canvas &canvas, Draw &&draw) {
  canvas.clear_buffer();
  draw();
  return canvas_pixels<W, H>(canvas);
}

/** @brief Columns holding a lit pixel of a frame.
 * @param pixels Frame.
 * @return Per-column flags. */
template <int W, int H>
std::vector<bool> forward_lit_columns(const std::vector<Pixel> &pixels) {
  std::vector<bool> lit(W, false);
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const Pixel &p = pixels[size_t(y) * W + x];
      lit[x] = lit[x] || !is_black(p);
    }
  return lit;
}

/** @brief Orientation turning about an axis in three sub-steps over a frame.
 * @param axis Unit turning axis.
 * @param start Starting angle, radians.
 * @param turn Frame rotation, radians.
 * @return The orientation history. */
inline math::Orientation<> forward_turning(const math::Vector &axis,
                                           float start, float turn) {
  math::Orientation<> history(math::make_rotation(axis, start));
  for (int i = 1; i <= 3; ++i)
    history.push(math::make_rotation(axis, start + turn * i / 3.0f));
  return history;
}

/** @brief Runs a check in the second frame of an effect, after a first frame
 *  in which @p seed gives timed stages their previous parameters.
 * @param seed Callable `(Canvas &)` for the first frame.
 * @param advance Callable `()` run between the frames.
 * @param check Callable `(Canvas &)` for the second frame. */
template <int W, int H, typename Seed, typename Advance, typename Check>
void forward_second_frame(Seed &&seed, Advance &&advance, Check &&check) {
  StubEffect effect(W, H);
  {
    Canvas canvas(effect);
    seed(canvas);
  }
  effect.advance_display();
  advance();
  Canvas canvas(effect);
  ScratchScope a(scratch_arena_a), b(scratch_arena_b);
  check(canvas);
}

/** @brief Generator and endpoint durations for a Mobius test interval. */
struct ForwardMobiusMotion {
  math::MobiusGenerator flow; ///< Mobius generator.
  float from;                 ///< Starting flow duration.
  float to;                   ///< Ending flow duration.
};

/** @brief Mobius motion for forward walk parity checks. */
inline constexpr ForwardMobiusMotion SLOW_MOBIUS_MOTION{
    {{0.1f, 0.15f}, {0.05f, -0.04f}, {-0.05f, 0.08f}}, 0.1f, 0.4f};

/** @brief Mobius motion for lattice spacing and knot checks. */
inline constexpr ForwardMobiusMotion FAST_MOBIUS_MOTION{
    {{0.6f, 0.4f}, {0.3f, -0.2f}, {-0.3f, 0.35f}}, 0.3f, 0.9f};

/** @brief Runs a check with a prepared Mobius interval in the second frame.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @tparam Check Callback type.
 * @param motion Generator and flow durations.
 * @param check Callable taking the placement and second frame canvas. */
template <int W, int H, typename Check>
void forward_mobius_second_frame(const ForwardMobiusMotion &motion,
                                 Check &&check) {
  math::MobiusParams params = math::mobius_exp(motion.flow, motion.from);
  Render::MobiusPlacement placement(params);
  forward_second_frame<W, H>([&](Canvas &) { placement.advance(); },
                             [&] {
                               params =
                                   math::mobius_exp(motion.flow, motion.to);
                               placement.advance();
                             },
                             [&](Canvas &canvas) { check(placement, canvas); });
}

/** @brief Ring and mesh column walks through World::Mobius, World::Hole and
 *  World::OrientSlice show in each column the frozen geometry of that
 *  column's time mapped forward through the stage, sample by sample.
 * @details The reference plots every lattice sample through the pipeline's
 * timed point route at each column's time and keeps the column, in the walk's
 * sample order, so the channels agree to blend rounding: two LSBs of 65535. */
inline void test_column_walks_map_non_rigid_stages_forward() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  constexpr uint32_t TOLERANCE = 2u;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(plot_arena());
  const ColumnPipelineScene<W, H> scene;
  const auto expect_forward = [&](auto &pipeline, Canvas &canvas, bool ring,
                                  const std::vector<Pixel> &unmapped) {
    HS_CONTEXT("ring", ring);
    const auto walked = forward_frame<W, H>(canvas, [&] {
      if (ring)
        scene.draw_ring(pipeline, canvas);
      else
        scene.draw_mesh(pipeline, canvas);
    });
    const auto frozen = forward_reference<W, H>(
        pipeline, canvas, ForwardSceneEdges<W, H>{scene, ring});
    HS_EXPECT_GT(count_lit(walked), size_t{50});
    HS_EXPECT_LE(compare_buffers(walked, frozen).max_absolute_error, TOLERANCE);
    HS_EXPECT_GT(compare_buffers(walked, unmapped).max_absolute_error, 1000u);
    const auto lit = forward_lit_columns<W, H>(walked);
    for (const int seam : {0, W / 2 - 1, W / 2, W - 1})
      HS_EXPECT_FALSE(lit[seam]);
  };
  const auto unmapped = [&](Canvas &canvas, bool ring) {
    Pipeline<W, H, AA> plain;
    return forward_frame<W, H>(canvas, [&] {
      if (ring)
        scene.draw_ring(plain, canvas);
      else
        scene.draw_mesh(plain, canvas);
    });
  };

  {
    HS_CONTEXT("Mobius");
    using Mobius = Filter::World::Mobius;
    forward_mobius_second_frame<W, H>(
        SLOW_MOBIUS_MOTION,
        [&](const Render::MobiusPlacement &placement, Canvas &canvas) {
          Pipeline<W, H, Mobius, AA> mobius{Mobius(placement), AA()};
          for (const bool ring : {true, false})
            expect_forward(mobius, canvas, ring, unmapped(canvas, ring));
        });
  }
  {
    HS_CONTEXT("Hole");
    using Hole = Filter::World::Hole;
    Pipeline<W, H, Hole, AA> hole{
        Hole(math::rotate(scene.basis.v,
                          math::make_rotation(scene.basis.u, 0.3f)),
             0.25f),
        AA()};
    forward_second_frame<W, H>([](Canvas &) {}, [] {},
                               [&](Canvas &canvas) {
                                 for (const bool ring : {true, false})
                                   expect_forward(hole, canvas, ring,
                                                  unmapped(canvas, ring));
                               });
  }
  {
    HS_CONTEXT("OrientSlice");
    using Slice = Filter::World::OrientSlice;
    math::Orientation<> slices[2] = {
        forward_turning(math::Y_AXIS, -0.1f, -0.04f),
        forward_turning(math::Vector(0.3f, 1.0f, 0.2f).normalized(), 0.15f,
                        0.06f)};
    Pipeline<W, H, Slice, AA> sliced{
        Slice(std::span<const math::Orientation<>>(slices, 2), scene.basis.u),
        AA()};
    forward_second_frame<W, H>([](Canvas &) {}, [] {},
                               [&](Canvas &canvas) {
                                 for (const bool ring : {true, false})
                                   expect_forward(sliced, canvas, ring,
                                                  unmapped(canvas, ring));
                               });
  }
}

/** @brief Motion between identical captures can light a distant column. */
inline void test_forward_edges_between_captures() {
  constexpr int W = 288, H = 144;
  const ScopedTemporalSampling sampling(true);
  struct Moving {
    mutable int reads = 0;
    bool ring = false;
    size_t count() const { return 1; }
    void operator()(size_t, float t, math::Vector &a, math::Vector &b) const {
      ++reads;
      const float x = 33.25f + 3.0f * sinf(math::TWO_PI_F * t);
      a = math::pixel_to_vector<W, H>(x, 71.5f);
      b = math::pixel_to_vector<W, H>(x, 73.5f);
    }
  };
  const Moving edges;
  forward_second_frame<W, H>(
      [](Canvas &) {}, [] {},
      [&](Canvas &canvas) {
        Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> pipeline;
        const auto walked = forward_frame<W, H>(canvas, [&] {
          Plot::draw_forward_edges<W, H>(pipeline, canvas, edges.count(), edges,
                                         ColumnPipelineScene<W, H>::shader(),
                                         nullptr, false, false);
        });
        HS_EXPECT_LE(edges.reads, W / 2 + 4);
        struct Bounded : Moving {
          float max_displacement(size_t) const {
            return 3.01f * math::RADIANS_PER_COLUMN<W>;
          }
        };
        const Bounded bounded;
        const auto swept = forward_frame<W, H>(canvas, [&] {
          Plot::draw_forward_edges<W, H>(
              pipeline, canvas, bounded.count(), bounded,
              ColumnPipelineScene<W, H>::shader(), nullptr, false, false);
        });
        HS_EXPECT_LT(bounded.reads, edges.reads / 2);
        HS_EXPECT_EQ(compare_buffers(walked, swept).max_absolute_error, 0u);
        const auto uncached = forward_frame<W, H>(canvas, [&] {
          ScratchScope scope(scratch_arena_b);
          const auto free =
              scratch_arena_b.get_capacity() - scratch_arena_b.get_offset();
          scratch_arena_b.allocate_n<uint8_t>(free - 2048);
          Plot::draw_forward_edges<W, H>(pipeline, canvas, edges.count(), edges,
                                         ColumnPipelineScene<W, H>::shader(),
                                         nullptr, false, false);
        });
        HS_EXPECT_GT(edges.reads, W + 8);
        HS_EXPECT_EQ(compare_buffers(walked, uncached).max_absolute_error, 0u);
        const auto frozen = forward_reference<W, H>(pipeline, canvas, edges);
        HS_EXPECT_TRUE((forward_lit_columns<W, H>(walked)[36]));
        HS_EXPECT_LE(compare_buffers(walked, frozen).max_absolute_error, 2u);
      });
}

/// Growing-ring vertices on the forward route reach their column-time radii.
inline void test_growing_ring_forward_column_radii() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Hole = Filter::World::Hole;
  const ScopedTemporalSampling sampling(true);
  const ColumnPipelineScene<W, H> scene;
  Pipeline<W, H, Hole, AA> pipeline{Hole(scene.basis.v, 0.0f), AA()};
  const auto growth = [](float age) { return 0.2f + 0.25f * age * age; };
  const auto fade = [](float age) { return age; };
  size_t tested = 0;
  float max_error = 0.0f;
  forward_second_frame<W, H>(
      [](Canvas &) {}, [] {},
      [&](Canvas &canvas) {
        const auto shade = [&](const math::Vector &v, Fragment &f, float age) {
          if (age > 0.0f && age < 1.0f && f.v2 == floorf(f.v2)) {
            const float expected = cosf(growth(age) * (math::PI_F * 0.5f));
            max_error = fold_worst(
                max_error, fabsf(math::dot(v, scene.basis.v) - expected));
            ++tested;
          }
          f.color = Color4(Pixel(65535, 65535, 65535), 1.0f);
        };
        Plot::Ring::draw_growing<W, H>(
            pipeline, canvas, Render::Ring(scene.basis, growth(1.0f)), 1, 0, 3,
            true, fade(1.0f), growth, fade, shade,
            [](float, float) { return Spacetime::PathBound{}; });
      });
  HS_EXPECT_GT(tested, size_t{0});
  HS_EXPECT_LE(max_error, 1e-5f);
}

/** @brief Growing rings follow the supplied-basis progress rule, phase origin
 *  included, on flat and swept surfaces below, across and above radius 1. */
inline void test_growing_ring_progress_follows_supplied_basis() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Hole = Filter::World::Hole;
  constexpr float ORIGIN = 2.3f;
  const math::Basis basis = oblique_basis();
  struct Span {
    float start; ///< Frame-start radius.
    float end;   ///< Frame-end radius.
  };
  for (const bool swept : {false, true})
    for (const Span span : {Span{0.4f, 0.6f}, Span{0.8f, 1.0f},
                            Span{0.9f, 1.3f}, Span{1.4f, 1.7f}}) {
      HS_CONTEXT("swept / end radius (x100)", swept, int(span.end * 100));
      const ScopedTemporalSampling sampling(swept);
      const auto growth = [&](float age) {
        return span.start + (span.end - span.start) * age;
      };
      const auto fade = [](float age) { return age; };
      size_t vertices = 0, fragments = 0;
      double worst_vertex = 0.0, worst_fragment = 0.0;
      float worst_radius = 0.0f;
      bool exact_vertices = true;
      const auto shade = [&](const math::Vector &v, Fragment &f, float age) {
        const double gap = std::fabs(
            progress_gap(ring_reference_progress(basis, ORIGIN, v), f.v0));
        worst_fragment = fold_worst(worst_fragment, gap);
        ++fragments;
        if (f.v2 == floorf(f.v2)) {
          worst_vertex = fold_worst(worst_vertex, gap);
          if (exact_vertices) {
            const float expected = cosf(growth(age) * (math::PI_F * 0.5f));
            worst_radius = fold_worst(worst_radius,
                                      fabsf(math::dot(v, basis.v) - expected));
          }
          ++vertices;
        }
        f.color = Color4(Pixel(65535, 65535, 65535), 1.0f);
      };
      const auto bound = [&](float, float) {
        return Spacetime::PathBound::rotation(fabsf(span.end - span.start) *
                                              (math::PI_F * 0.5f));
      };
      const auto draw = [&](auto &pipeline) {
        forward_second_frame<W, H>(
            [](Canvas &) {}, [] {},
            [&](Canvas &canvas) {
              Plot::Ring::draw_growing<W, H>(
                  pipeline, canvas, Render::Ring(basis, span.end, ORIGIN), 1, 0,
                  3, true, fade(1.0f), growth, fade, shade, bound);
            });
      };
      Pipeline<W, H, Hole, AA> forward{Hole(basis.v, 0.0f), AA()};
      draw(forward);
      // Without a world stage, swept vertices follow worldlines between the
      // frame-end captures rather than the radius at their sample time.
      exact_vertices = !swept;
      Pipeline<W, H> plain;
      draw(plain);
      HS_EXPECT_GT(vertices, size_t{0});
      HS_EXPECT_GT(fragments, vertices);
      HS_EXPECT_LE(worst_vertex, 1e-4);
      HS_EXPECT_LE(worst_fragment, 2e-3);
      HS_EXPECT_LE(worst_radius, 1e-5f);
    }
}

/** @brief Lattice fractions replayed from cached knot intervals equal a
 *  second march's, while reading each edge about half as often. */
inline void test_forward_lattice_replays_cached_knots() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Mobius = Filter::World::Mobius;
  const ScopedTemporalSampling sampling(true);
  const ColumnPipelineScene<W, H> scene;
  forward_mobius_second_frame<W, H>(
      FAST_MOBIUS_MOTION,
      [&](const Render::MobiusPlacement &placement, Canvas &canvas) {
        Pipeline<W, H, Mobius, AA> mobius{Mobius(placement), AA()};
        for (const bool ring : {true, false}) {
          HS_CONTEXT("ring", ring);
          const ForwardSceneEdges<W, H> edges{scene, ring};
          int reads = 0;
          const auto counted = [&](size_t e, float t, math::Vector &a,
                                   math::Vector &b) {
            ++reads;
            edges(e, t, a, b);
          };
          using Forward =
              Plot::ForwardEdges<W, H, decltype(mobius), decltype(counted)>;
          Forward forward(mobius, canvas, counted, nullptr);
          const auto fractions = [&] {
            std::vector<float> out;
            for (size_t e = 0; e < edges.count(); ++e)
              forward.lattice(e, ring, [&](float s) { out.push_back(s); });
            return out;
          };
          const std::vector<float> marched = fractions();
          const int marched_reads = reads;
          ScratchScope scope(scratch_arena_b);
          forward.cache_knots(
              scratch_arena_b.allocate_n<Forward::Knot>(Forward::KNOT_CACHE));
          reads = 0;
          const std::vector<float> replayed = fractions();
          HS_EXPECT_GE(marched.size(), edges.count());
          HS_EXPECT_TRUE(replayed == marched);
          HS_EXPECT_LT(reads, marched_reads * 6 / 10);
        }
      });
}

/** @brief Identity placement that counts its forward maps. */
struct CountingAhead {
  int *maps; ///< Incremented per mapped point.

  /** @brief Returns a point unplaced, counting the call.
   * @param p Unit local point.
   * @return @p p. */
  math::Vector operator()(const math::Vector &p, float) const {
    ++*maps;
    return p;
  }
};

/** @brief Shared arc ends reuse their three measurements without changing pixels. */
inline void test_forward_edges_reuse_end_maps() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Mobius = Filter::World::Mobius;
  const ScopedTemporalSampling sampling(true);
  const ColumnPipelineScene<W, H> scene;
  using MobiusPipeline = Pipeline<W, H, Mobius, AA>;
  const auto check = [&](MobiusPipeline &mobius, Canvas &canvas,
                         const auto &edges, size_t count, bool chained) {
    using Edges = std::remove_cvref_t<decltype(edges)>;
    using Forward =
        Plot::ForwardEdges<W, H, MobiusPipeline, Edges, CountingAhead>;
    ScratchScope scope(scratch_arena_b);
    auto *knots =
        scratch_arena_b.allocate_n<typename Forward::Knot>(Forward::KNOT_CACHE);
    const auto draw = [&](bool reuse, int &maps) {
      return forward_frame<W, H>(canvas, [&] {
        Forward forward(mobius, canvas, edges, CountingAhead{&maps});
        forward.cache_knots(knots);
        forward.reuse_end_maps(reuse);
        forward.draw(count, ColumnPipelineScene<W, H>::shader(), false, chained,
                     0.0f);
      });
    };
    int mapped = 0, reused = 0;
    const auto every = draw(false, mapped);
    const auto shared = draw(true, reused);
    HS_EXPECT_GT(count_lit(every), size_t{50});
    HS_EXPECT_TRUE(shared == every);
    const int samples = Plot::STATIC_ENDPOINTS<Edges> ? (chained ? 1 : 2) : 0;
    const int ends = (1 + samples) * int(count) - 1;
    HS_EXPECT_EQ(mapped - reused, 3 * ends);
  };
  forward_mobius_second_frame<W, H>(
      SLOW_MOBIUS_MOTION,
      [&](const Render::MobiusPlacement &placement, Canvas &canvas) {
        MobiusPipeline mobius{Mobius(placement), AA()};
        for (const bool ring : {true, false}) {
          HS_CONTEXT("moving, ring", ring);
          const ForwardSceneEdges<W, H> edges{scene, ring};
          check(mobius, canvas, edges, edges.count(), ring);
        }
        constexpr size_t COUNT = W / ColumnPipelineScene<W, H>::STRIDE;
        std::vector<math::Vector> vertices;
        for (size_t i = 0; i < COUNT; ++i)
          vertices.push_back(Plot::ring_vertex<W>(
              scene.basis, 0.3f, i * ColumnPipelineScene<W, H>::STRIDE));
        const Plot::StaticPolyline polyline{vertices.data(), COUNT};
        for (const bool chained : {true, false}) {
          HS_CONTEXT("static, chained", chained);
          check(mobius, canvas, polyline, COUNT, chained);
        }
      });
}

/** @brief Column plots replayed grouped by column time leave every pixel as
 *  an ungrouped draw does, through full and small replay storage, while a
 *  time-dependent shader sees each time in fewer runs. */
inline void test_forward_edges_group_column_times() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Mobius = Filter::World::Mobius;
  using Trails = Filter::World::Trails<4096>;
  const ScopedTemporalSampling sampling(true);
  const ColumnPipelineScene<W, H> scene;
  using Edges = ForwardSceneEdges<W, H>;
  using MobiusPipeline = Pipeline<W, H, Mobius, AA>;
  using Forward = Plot::ForwardEdges<W, H, MobiusPipeline, Edges>;
  static_assert(Forward::TIME_GROUPS);
  using Blur = Filter::Screen::Blur<W, H>;
  using Blurred = Pipeline<W, H, Mobius, AA, Blur>;
  static_assert(!Plot::ForwardEdges<W, H, Blurred, Edges>::TIME_GROUPS);
  static_assert(!Plot::ForwardEdges<W, H, Pipeline<W, H, Mobius, Trails, AA>,
                                    Edges>::TIME_GROUPS);
  forward_mobius_second_frame<W, H>(
      SLOW_MOBIUS_MOTION,
      [&](const Render::MobiusPlacement &placement, Canvas &canvas) {
        MobiusPipeline mobius{Mobius(placement), AA()};
        for (const bool ring : {true, false}) {
          HS_CONTEXT("ring", ring);
          const Edges edges{scene, ring};
          Blurred blurred{Mobius(placement), AA(), Blur()};
          const auto blur_frame = [&]<bool Group>() {
            return forward_frame<W, H>(canvas, [&] {
              Plot::draw_edges_ahead<W, H, Group>(
                  blurred, canvas, edges.count(), edges,
                  ColumnPipelineScene<W, H>::shader(), Plot::PoseAhead(nullptr),
                  false, ring);
            });
          };
          const auto ordered = blur_frame.template operator()<false>();
          HS_EXPECT_GT(count_lit(ordered), size_t{50});
          HS_EXPECT_TRUE(ordered == blur_frame.template operator()<true>());
          const auto draw = [&](Arena *arena, int &runs, int &plots) {
            float last = -1.0f;
            const auto shader = [&](const math::Vector &p, Fragment &f,
                                    float t) {
              ++plots;
              runs += t != last;
              last = t;
              f.color = Color4(Pixel(uint16_t(4000 + 60000 * t),
                                     uint16_t(30000 + 20000 * p.y),
                                     uint16_t(1000 + 300 * f.v2)),
                               0.6f + 0.4f * f.v0);
            };
            return forward_frame<W, H>(canvas, [&] {
              Forward forward(mobius, canvas, edges, nullptr);
              if (arena)
                forward.group_by_time(*arena);
              forward.draw(edges.count(), shader, false, ring, 0.0f);
            });
          };
          int visit_runs = 0, visit_plots = 0;
          const auto visited = draw(nullptr, visit_runs, visit_plots);
          HS_EXPECT_GT(count_lit(visited), size_t{50});
          std::vector<uint8_t> full(64 * 1024), small(4 * 1024);
          for (auto *buffer : {&full, &small}) {
            HS_CONTEXT("storage", buffer->size());
            Arena arena(buffer->data(), buffer->size());
            int runs = 0, plots = 0;
            const auto grouped = draw(&arena, runs, plots);
            HS_EXPECT_GT(arena.get_offset(), size_t{0});
            HS_EXPECT_EQ(plots, visit_plots);
            HS_EXPECT_TRUE(grouped == visited);
            HS_EXPECT_LT(runs, visit_runs);
            if (buffer == &full)
              HS_EXPECT_LE(runs,
                           (W / 2) * ((plots + Forward::GROUP_CAPACITY - 1) /
                                      Forward::GROUP_CAPACITY));
          }
        }
      });
}

/** @brief Forward-mapped lattice samples lie at most one pixel apart at the
 *  frame's start, middle and end, so the drawn arc has no gaps. */
inline void test_forward_lattice_is_gap_free() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Mobius = Filter::World::Mobius;
  const ScopedTemporalSampling sampling(true);
  const ColumnPipelineScene<W, H> scene;
  forward_mobius_second_frame<W, H>(
      FAST_MOBIUS_MOTION,
      [&](const Render::MobiusPlacement &placement, Canvas &canvas) {
        Pipeline<W, H, Mobius, AA> mobius{Mobius(placement), AA()};
        for (const bool ring : {true, false}) {
          HS_CONTEXT("ring", ring);
          const ForwardSceneEdges<W, H> edges{scene, ring};
          Plot::ForwardEdges<W, H, decltype(mobius), ForwardSceneEdges<W, H>>
              forward(mobius, canvas, edges, nullptr);
          float widest = 0.0f;
          int samples = 0;
          for (size_t e = 0; e < edges.count(); ++e) {
            std::vector<float> fractions;
            forward.lattice(e, false, [&](float s) { fractions.push_back(s); });
            samples += int(fractions.size());
            HS_EXPECT_GE(fractions.size(), size_t{2});
            if (fractions.size() < 2)
              continue;
            HS_EXPECT_EQ(fractions.front(), 0.0f);
            HS_EXPECT_EQ(fractions.back(), 1.0f);
            for (const float t : {0.0f, 0.5f, 1.0f})
              for (size_t k = 1; k < fractions.size(); ++k) {
                HS_EXPECT_GE(fractions[k], fractions[k - 1]);
                const auto a = forward.map(e, fractions[k - 1], t).pixel;
                const auto b = forward.map(e, fractions[k], t).pixel;
                const float dx = math::centered_remainder(b.x - a.x, float(W));
                widest = fold_worst(widest,
                                    sqrtf(dx * dx + (b.y - a.y) * (b.y - a.y)));
              }
          }
          HS_EXPECT_GT(samples, 2 * int(edges.count()));
          HS_EXPECT_GT(widest, 0.5f);
          HS_EXPECT_LE(widest, 1.0f);
        }
      });
}

/** @brief Endpoints of short, medium and long edges turning with
 *  ColumnPipelineScene::moved(). */
template <int W, int H> struct ForwardLengthEdges {
  std::vector<std::array<math::Vector, 2>> ends; ///< Frame-end endpoints.

  /** @brief Writes an edge's source endpoints at a frame fraction.
   * @param edge Edge index.
   * @param t Frame fraction.
   * @param a,b Endpoints. */
  void operator()(size_t edge, float t, math::Vector &a,
                  math::Vector &b) const {
    a = ColumnPipelineScene<W, H>::moved(ends[edge][0], t);
    b = ColumnPipelineScene<W, H>::moved(ends[edge][1], t);
  }
};

/** @brief Forward knot intervals span at most the larger of one base step of
 *  local arc and an eighth of the edge, so edges within a base step march in
 *  one interval and edges beyond four keep eighths; every edge's lattice still
 *  leaves no point of its mapped arc more than half a pixel from a sample.
 * @details The edges run under World::Mobius at the frame's start, middle and
 * end. Each edge's mapped arc is probed at 64 fractions against the pixels of
 * its lattice samples. */
inline void test_forward_knots_follow_local_arc() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Mobius = Filter::World::Mobius;
  using Edges = ForwardLengthEdges<W, H>;
  constexpr float BASE = math::RADIANS_PER_COLUMN<W>;
  constexpr int PROBES = 64;
  const ScopedTemporalSampling sampling(true);
  const ColumnPipelineScene<W, H> scene;
  Edges edges;
  // Base-step multiples from a ring's sub-step chords to long arcs.
  for (const float multiple : {0.3f, 0.6f, 0.95f, 1.5f, 3.0f, 6.0f, 12.0f}) {
    const float angle = multiple * BASE;
    for (int k = 0; k < 6; ++k) {
      const math::Vector a = Plot::ring_vertex<6>(scene.basis, 0.5f, size_t(k));
      const math::Vector axis = math::cross(a, scene.basis.v).normalized();
      edges.ends.push_back(
          {a, math::rotate(a, math::make_rotation(axis, angle))});
    }
  }
  using MobiusPipeline = Pipeline<W, H, Mobius, AA>;
  using Forward = Plot::ForwardEdges<W, H, MobiusPipeline, Edges>;
  HS_EXPECT_EQ(Forward::knot_limit(0.5f * Forward::KNOT_ANGLE), 1.0f);
  HS_EXPECT_EQ(Forward::knot_limit(Forward::KNOT_ANGLE), 1.0f);
  HS_EXPECT_EQ(Forward::knot_limit(1.5f * Forward::KNOT_ANGLE), 0.5f);
  HS_EXPECT_EQ(Forward::knot_limit(3.0f * Forward::KNOT_ANGLE), 0.25f);
  HS_EXPECT_EQ(Forward::knot_limit(5.0f * Forward::KNOT_ANGLE),
               Forward::MAX_KNOT);
  HS_EXPECT_EQ(Forward::knot_limit(40.0f * Forward::KNOT_ANGLE),
               Forward::MAX_KNOT);
  forward_mobius_second_frame<W, H>(
      FAST_MOBIUS_MOTION,
      [&](const Render::MobiusPlacement &placement, Canvas &canvas) {
        MobiusPipeline mobius{Mobius(placement), AA()};
        Forward forward(mobius, canvas, edges, nullptr);
        ScratchScope scope(scratch_arena_b);
        auto *knots =
            scratch_arena_b.allocate_n<Forward::Knot>(Forward::KNOT_CACHE);
        forward.cache_knots(knots);
        int short_edges = 0, short_knots = 0, long_edges = 0;
        float nearest_worst = 0.0f;
        for (size_t e = 0; e < edges.ends.size(); ++e) {
          HS_CONTEXT("edge", int(e));
          float angle = 0.0f;
          for (const float t : {0.0f, 0.5f, 1.0f}) {
            math::Vector a, b;
            edges(e, t, a, b);
            angle = fmaxf(angle, acosf(fminf(1.0f, math::dot(a, b))));
          }
          std::fill_n(knots, Forward::KNOT_CACHE,
                      Forward::Knot{-1.0f, -1.0f, 0.0f});
          std::vector<float> fractions;
          forward.lattice(e, false, [&](float s) { fractions.push_back(s); });
          int count = 0;
          while (count < Forward::KNOT_CACHE && knots[count].from >= 0.0f)
            ++count;
          HS_EXPECT_LT(count, Forward::KNOT_CACHE);
          HS_EXPECT_GT(count, 0);
          if (count == 0)
            continue;
          float widest = 0.0f;
          for (int i = 0; i < count; ++i) {
            HS_EXPECT_EQ(knots[i].from, i ? knots[i - 1].to : 0.0f);
            widest = fmaxf(widest, knots[i].to - knots[i].from);
          }
          HS_EXPECT_EQ(knots[count - 1].to, 1.0f);
          if (angle <= Forward::KNOT_ANGLE) {
            ++short_edges;
            short_knots += count;
          } else if (angle > 4.0f * Forward::KNOT_ANGLE) {
            ++long_edges;
            HS_EXPECT_LE(widest, Forward::MAX_KNOT);
          } else {
            HS_EXPECT_LE(widest * angle, Forward::KNOT_ANGLE);
          }
          for (const float t : {0.0f, 0.5f, 1.0f}) {
            std::vector<math::PixelCoords> samples;
            for (const float s : fractions)
              samples.push_back(forward.map(e, s, t).pixel);
            for (int j = 0; j <= PROBES; ++j) {
              const auto probe = forward.map(e, float(j) / PROBES, t).pixel;
              float nearest = 1e9f;
              for (const auto &p : samples) {
                const float dx =
                    math::centered_remainder(p.x - probe.x, float(W));
                const float dy = p.y - probe.y;
                nearest = fminf(nearest, sqrtf(dx * dx + dy * dy));
              }
              nearest_worst = fold_worst(nearest_worst, nearest);
            }
          }
        }
        HS_EXPECT_EQ(short_edges, 18);
        HS_EXPECT_EQ(long_edges, 12);
        HS_EXPECT_LT(short_knots, 2 * short_edges);
        HS_EXPECT_GT(nearest_worst, 0.2f);
        HS_EXPECT_LE(nearest_worst, 0.5f);
      });
}

/** @brief A ring walk ahead of World::Trails under World::Mobius emits what
 *  the pipeline without Trails emits, records each sample in the column
 *  holding its left taps at that column's time, and the flush re-emits the
 *  recorded points; a mesh walk ahead of Trails and World::Orient records
 *  source points of its edges. */
inline void test_column_walks_record_into_world_trails() {
  constexpr int W = 288, H = 144;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using Mobius = Filter::World::Mobius;
  using Orient = Filter::World::Orient;
  using Trails = Filter::World::Trails<4096>;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(plot_arena());
  const ColumnPipelineScene<W, H> scene;
  // Snorm3 quantization error of a recorded unit point.
  constexpr float QUANTIZATION = 1e-4f;
  const auto flushed = [](auto &pipeline, Canvas &canvas) {
    std::vector<math::Vector> points;
    auto collect = [&](const math::Vector &v, float) {
      points.push_back(v);
      return Color4(Pixel(0, 0, 0), 0.0f);
    };
    pipeline.flush(canvas, WorldTrailRef(collect), 1.0f);
    return points;
  };
  {
    HS_CONTEXT("Mobius ring");
    forward_mobius_second_frame<W, H>(
        SLOW_MOBIUS_MOTION,
        [&](const Render::MobiusPlacement &placement, Canvas &canvas) {
          Pipeline<W, H, Mobius, Trails, AA> trailed{Mobius(placement),
                                                     Trails(8), AA()};
          trailed.init_storage(plot_arena());
          Pipeline<W, H, Mobius, AA> plain{Mobius(placement), AA()};
          const auto walked = forward_frame<W, H>(
              canvas, [&] { scene.draw_ring(trailed, canvas); });
          const auto without = forward_frame<W, H>(
              canvas, [&] { scene.draw_ring(plain, canvas); });
          HS_EXPECT_GT(count_lit(walked), size_t{50});
          HS_EXPECT_TRUE(walked == without);

          const ForwardSceneEdges<W, H> edges{scene, true};
          Plot::ForwardEdges<W, H, decltype(plain), ForwardSceneEdges<W, H>>
              forward(plain, canvas, edges, nullptr);
          std::vector<math::Vector> expected;
          for (size_t e = 0; e < edges.count(); ++e)
            forward.lattice(e, true, [&](float s) {
              for (int c = 0; c < W; ++c) {
                const float t = Spacetime::SamplingSurface<W>::time(c);
                const Plot::ForwardPoint p = forward.map(e, s, t);
                if (Filter::Screen::splat_taps<W, H>(p.pixel.x, p.pixel.y).x0 ==
                    c)
                  expected.push_back(p.world);
              }
            });
          const auto &trails = trailed.template get<Trails>();
          HS_EXPECT_EQ(trails.records(), uint32_t(expected.size()));
          const auto points = flushed(trailed, canvas);
          HS_EXPECT_EQ(points.size(), expected.size());
          const auto matches = [&](const std::vector<math::Vector> &recorded,
                                   const std::vector<math::Vector> &targets) {
            if (recorded.size() != targets.size())
              return false;
            const size_t count = targets.size();
            std::vector<size_t> owner(count, count), visited(count, count);
            for (size_t point = 0; point < count; ++point) {
              const auto assign = [&](auto &self, size_t i) -> bool {
                for (size_t j = 0; j < count; ++j) {
                  if (visited[j] == point ||
                      !((recorded[i] - targets[j]).magnitude() <= QUANTIZATION))
                    continue;
                  visited[j] = point;
                  if (owner[j] == count || self(self, owner[j])) {
                    owner[j] = i;
                    return true;
                  }
                }
                return false;
              };
              if (!assign(assign, point))
                return false;
            }
            return true;
          };
          HS_EXPECT_TRUE(matches(points, expected));
          HS_EXPECT_FALSE(matches({math::X_AXIS, math::X_AXIS},
                                  {math::X_AXIS, math::Y_AXIS}));
        });
  }
  {
    HS_CONTEXT("Orient mesh");
    math::Orientation<> orientation = forward_turning(
        math::Vector(0.3f, 1.0f, 0.2f).normalized(), 0.2f, 0.12f);
    Pipeline<W, H, Trails, Orient, AA> trailed{Trails(8), Orient(orientation),
                                               AA()};
    trailed.init_storage(plot_arena());
    Pipeline<W, H, Orient, AA> plain{Orient(orientation), AA()};
    plain.init_storage(plot_arena());
    forward_second_frame<W, H>(
        [](Canvas &) {}, [] {},
        [&](Canvas &canvas) {
          const auto edges = cycle_edges(scratch_arena_b, scene.N);
          const auto draw = [&](auto &pipeline) {
            Plot::Mesh::draw_columns<W, H>(pipeline, canvas, scene, edges,
                                           scene.shader(), {}, 0.0f);
          };
          const auto walked =
              forward_frame<W, H>(canvas, [&] { draw(trailed); });
          const auto without =
              forward_frame<W, H>(canvas, [&] { draw(plain); });
          HS_EXPECT_GT(count_lit(walked), size_t{50});
          // Composed and stage-kept tables differ by rounding only.
          HS_EXPECT_LE(compare_buffers(walked, without).max_absolute_error, 2u);
          const auto points = flushed(trailed, canvas);
          HS_EXPECT_GT(points.size(), size_t(50));
          float worst = 0.0f;
          for (const auto &v : points) {
            float nearest = 2.0f;
            for (int i = 0; i < scene.N; ++i) {
              const math::Vector &a = scene.vertices[i];
              const math::Vector &b = scene.vertices[(i + 1) % scene.N];
              const float span = math::dot(a, b) - QUANTIZATION;
              if (math::dot(v, a) < span || math::dot(v, b) < span)
                continue;
              nearest = fminf(
                  nearest, fabsf(math::dot(v, math::cross(a, b).normalized())));
            }
            worst = fmaxf(worst, nearest);
          }
          HS_EXPECT_LE(worst, QUANTIZATION);
        });
  }
}

/** @brief Polyline crossing a held Mobius map. */
struct ForwardPolylineScene {
  static constexpr int W = 144;               ///< Canvas width.
  static constexpr int H = 30;                ///< Canvas height.
  using AA = Filter::Screen::AntiAlias<W, H>; ///< Screen splat stage.
  /// Coefficients borrowed by the placement.
  const math::MobiusParams map =
      math::mobius_exp({{0.3f, 0.2f}, {0.1f, -0.1f}, {-0.1f, 0.2f}}, 0.1f);
  Render::MobiusPlacement placement{map}; ///< Held map interval.
  /// Column pipeline bound to the placement.
  Pipeline<W, H, Filter::World::Mobius, AA> timed{
      Filter::World::Mobius(placement), AA()};
  const Pixel color{62000, 32000, 16000}; ///< Endpoint color.

  /** @brief Seeds both ends of the placement interval. */
  ForwardPolylineScene() { placement.reset(); }
  ForwardPolylineScene(const ForwardPolylineScene &) = delete;
  ForwardPolylineScene &operator=(const ForwardPolylineScene &) = delete;

  /** @brief Source polyline for one arm.
   * @param arm Arm index.
   * @return Three vertices in draw order. */
  static std::array<math::Vector, 3> vertices(int arm) {
    const float x = 18.4f + static_cast<float>(arm * W / 2);
    return {math::pixel_to_vector<W, H>(x - 7.0f, 12.4f),
            math::pixel_to_vector<W, H>(x - 3.0f, 14.6f),
            math::pixel_to_vector<W, H>(x, 14.6f)};
  }
};

/** @brief Each endpoint dot contributes one anti-aliased splat on either arm. */
inline void test_forward_polyline_vertex_taps_cover_both_arms() {
  ForwardPolylineScene scene;
  constexpr int W = ForwardPolylineScene::W, H = ForwardPolylineScene::H;
  constexpr float ALPHA = 0.72f;
  auto shade = [&](size_t head, size_t tail, float, float) {
    return Color4(scene.color, head == tail ? ALPHA : 0.0f);
  };

  for (int arm = 0; arm < 2; ++arm) {
    const auto chain = scene.vertices(arm);

    std::vector<Pixel> pixels;
    {
      StubEffect ref_effect(W, H);
      Canvas ref(ref_effect);
      const math::Vector mapped =
          scene.placement.at(0.0f).to_display(chain.back());
      const math::PixelCoords coords = math::vector_to_pixel<W, H>(mapped);
      HS_EXPECT_EQ(static_cast<int>(coords.x) / (W / 2), arm);
      Pipeline<W, H, ForwardPolylineScene::AA> screen{
          ForwardPolylineScene::AA()};
      screen.plot(ref, mapped, scene.color, 0.0f, ALPHA);
      pixels = canvas_pixels<W, H>(ref);
    }
    HS_EXPECT_GT(frame_energy(pixels), uint64_t{0});

    for (size_t size : {size_t{1}, size_t{2}}) {
      StubEffect effect(W, H);
      Canvas canvas(effect);
      Plot::Polyline::draw_forward_polyline_piece<W, H>(
          scene.timed, canvas, std::span(chain).last(size), shade, false);
      for (int row = 0; row < H; ++row) {
        for (int col = 0; col < W; ++col)
          HS_EXPECT_TRUE(canvas(col, row) == pixels[size_t(row) * W + col]);
      }
    }
  }
}

/** @brief A forward polyline piece matches its indexed edges plus the end vertex. */
inline void test_forward_polyline_piece_matches_indexed_mesh() {
  ForwardPolylineScene scene;
  constexpr int W = ForwardPolylineScene::W, H = ForwardPolylineScene::H;

  for (int arm = 0; arm < 2; ++arm) {
    HS_CONTEXT("arm", arm);
    const auto chain = scene.vertices(arm);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    ScratchScope scope(scratch_arena_a);
    ArenaVector<Plot::Mesh::Edge> edges(scratch_arena_a, 2);
    edges.push_back({0, 1});
    edges.push_back({1, 2});
    const Plot::Mesh::VertexSpan mesh{chain};
    Plot::GeometryCallback geometry{};
    geometry.source_positions = false;
    geometry.chained = true;
    const auto paint = [&](size_t head, size_t tail, float s, float) {
      return Color4(head == tail
                        ? scene.color
                        : Pixel(12000, head == 0 ? 30000 : 50000, 7000),
                    0.3f + 0.6f * s);
    };
    auto indexed = [&](const math::Vector &, Fragment &f, float t) {
      const auto i = static_cast<size_t>(f.v2);
      f.color = paint(i, i + 1, f.v0, t);
    };
    auto last = [&](const math::Vector &, Fragment &f, float t) {
      f.color = paint(2, 2, 0.0f, t);
    };
    for (bool omit_end : {false, true}) {
      const auto expected = forward_frame<W, H>(canvas, [&] {
        Plot::Mesh::draw_forward_columns<W, H>(scene.timed, canvas, mesh, edges,
                                               indexed, geometry);
        if (!omit_end)
          Plot::draw_forward_vertex<W, H>(scene.timed, canvas, chain.back(),
                                          last);
      });
      const auto result = forward_frame<W, H>(canvas, [&] {
        Plot::Polyline::draw_forward_polyline_piece<W, H>(
            scene.timed, canvas, chain, paint, omit_end);
      });
      HS_EXPECT_GT(count_lit(expected), size_t{4});
      HS_EXPECT_TRUE(expected == result);
    }
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
