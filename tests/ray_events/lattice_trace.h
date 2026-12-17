/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Lattice trace test cases and fixtures. */

#include "core/math/spherical.h"
#include "tests/ray_events/context.h"

namespace hs_test::ray_event_tests {

// ============================================================================
// Lattice trace: cubic compositor and octet preparation parity
// ============================================================================

/** @brief Palette that ramps hue with depth so layer order shows in colour. */
struct DepthPalette {
  /**
   * @brief Samples the ramp.
   * @param t Palette position in [0, 1].
   * @return Opaque colour at @p t.
   */
  Color4 get(float t) const {
    return {Pixel(uint16_t(1000 + 50000 * t), uint16_t(60000 - 45000 * t),
                  uint16_t(12000 + 30000 * t)),
            1.0f};
  }
};

/** @brief Arena-backed DepthPalette bake. */
using DepthPaletteFixture = PaletteFixture<DepthPalette>;

/** @brief Lattice trace settings bound to a baked DepthPalette. */
struct TraceFixture : DepthPaletteFixture {
  /// Scratch for sorting octet ray crossings.
  SDF::LatticeTrace::CrossingStorage crossings;
  /// Trace configuration borrowing the palette and crossing storage.
  SDF::LatticeTrace::Settings settings;

  /// Binds the trace settings to the baked palette and crossing storage.
  TraceFixture() {
    settings.palette = &palette.view();
    settings.crossings = &crossings;
  }
};

/** @brief Axis and spiral view sample count. */
inline constexpr int DIRECTION_SAMPLES = 51;

/**
 * @brief Test view direction: the three axes, then a spiral over the sphere.
 * @param sample Sample index.
 * @return Unit view direction.
 */
inline math::Vector direction(int sample) {
  if (sample == 0)
    return math::X_AXIS;
  if (sample == 1)
    return math::Y_AXIS;
  if (sample == 2)
    return math::Z_AXIS;
  return math::fib_spiral(DIRECTION_SAMPLES - 3, 0.5f, sample - 3);
}

/**
 * @brief Checks one composite_crossings specialization against event shading.
 * @tparam SLICE 4D-slice specialization.
 * @tparam SHELLS Specialized shell count, 0 for the generic loop.
 * @param prepared Prepared lattice shading.
 * @param view View direction.
 * @param lit Incremented when the composite has coverage.
 */
template <bool SLICE, uint8_t SHELLS>
void check_cubic(const SDF::Lattice::PreparedShading &prepared,
                 const math::Vector &view, int &lit) {
  const auto composite =
      SDF::Lattice::composite_crossings<SLICE, SHELLS>(view, prepared);
  const auto actual = composite.finish();
  LayerComposite reference;
  SDF::Lattice::Events<SLICE, SHELLS> reference_events(view, prepared.lattice);
  Raycast::trace_events(reference_events, {0, prepared.lattice.far_distance},
                        {}, [&](const Raycast::Contribution &hit) {
                          prepared.appearance.composite(reference, hit.t,
                                                        hit.coverage);
                          return !reference.saturated();
                        });
  const Color4 reference_value = reference.finish();
  HS_EXPECT_NEAR(actual.alpha, reference_value.alpha, 3e-4f);
  // Independent reciprocal evaluation can cross one final pixel rounding boundary.
  const Pixel actual_pixel = composite.premultiplied();
  const Pixel reference_pixel = reference.premultiplied();
  HS_EXPECT_LE(max_channel_gap(actual_pixel, reference_pixel), 1);
  lit += actual.alpha > 0.0f;
}

/**
 * @brief Verifies the cubic crossing compositor matches Events tracing.
 * @details The generic path runs for every case; each specialization runs on
 * the domain/shell pairs where `HyperLattice` dispatches to the matching
 * `HyperLatticeDetail::Renderer` instantiation.
 */
inline void test_cubic_compositor_matches_event_shading() {
  DepthPaletteFixture fixture;
  SDF::Lattice::CrossingList crossings;
  int lit = 0;
  for (const auto domain :
       {SDF::Lattice::Domain::SPATIAL_3D, SDF::Lattice::Domain::SLICE_4D}) {
    for (const float cell : {.4f, 1.7f}) {
      SDF::Lattice::Settings settings;
      settings.mode = domain;
      settings.cell_size = cell;
      settings.wire_radius = .12f;
      auto embedding = math::Mat4::identity();
      math::rotate_plane(embedding, 0, 1, .31f);
      if (domain == SDF::Lattice::Domain::SLICE_4D)
        math::rotate_plane(embedding, 0, 3, .73f);
      for (const auto shells :
           {SDF::Lattice::ShellCount::ONE, SDF::Lattice::ShellCount::TWO,
            SDF::Lattice::ShellCount::THREE}) {
        settings.shells = shells;
        const SDF::Lattice::PreparedShading prepared{
            SDF::Lattice::prepare(settings, {{.231f, -.437f, .719f, .383f}},
                                  embedding, 7.0f, .018f),
            {1.0f / 7.0f, 0.0f, 2.0f, &fixture.palette.view(), .8f},
            &crossings};
        for (int i = 0; i < DIRECTION_SAMPLES; ++i) {
          const auto view = direction(i);
          check_cubic<false, 0>(prepared, view, lit);
          if (domain == SDF::Lattice::Domain::SLICE_4D &&
              shells == SDF::Lattice::ShellCount::TWO)
            check_cubic<true, 2>(prepared, view, lit);
          else if (domain == SDF::Lattice::Domain::SLICE_4D &&
                   shells == SDF::Lattice::ShellCount::THREE)
            check_cubic<true, 0>(prepared, view, lit);
          else if (shells == SDF::Lattice::ShellCount::TWO)
            check_cubic<false, 2>(prepared, view, lit);
        }
      }
    }
  }
  HS_EXPECT_GT(lit, 100);
}

/** @brief Shades an independent world-space octet ray.
 * @param prepared Prepared octet parameters and camera.
 * @param view Pixel direction.
 * @param slice Whether the camera projects a four-dimensional slice.
 * @return World-space events shaded against the prepared interval. */
inline Raycast::ShadedTrace
world_octet_shading(const SDF::LatticeTrace::Prepared &prepared,
                    const math::Vector &view, bool slice) {
  const auto &camera = prepared.camera;
  const auto ray = camera.ray(view);
  const auto ambient = camera.embedding.apply({{view.x, view.y, view.z, 0.0f}});
  if (slice) {
    SDF::OctetEvents4 events(prepared.octet4, camera.point4(ray.origin),
                             ambient, ray.interval, prepared.footprint);
    return Raycast::shade_events(events, ray.interval, prepared.limits,
                                 prepared.appearance);
  }
  const Raycast::Ray world{camera.point3(ray.origin),
                           {ambient[0], ambient[1], ambient[2]},
                           ray.interval};
  SDF::OctetEvents events(prepared.octet, world, prepared.footprint);
  return Raycast::shade_events(events, ray.interval, prepared.limits,
                               prepared.appearance);
}

/** @brief Verifies LatticeTrace octet shading matches world-space octet events. */
inline void test_octet_preparation_matches_world_events() {
  namespace Trace = SDF::LatticeTrace;
  TraceFixture fixture;
  Trace::Settings &settings = fixture.settings;
  settings.pixel_half_angle = .018f;
  for (const auto domain : {Raycast::SamplingDomain::SPATIAL_3D,
                            Raycast::SamplingDomain::SLICE_4D}) {
    int lit = 0;
    settings.domain = domain;
    const bool slice = domain == Raycast::SamplingDomain::SLICE_4D;
    HS_CONTEXT(slice ? "SLICE_4D" : "SPATIAL_3D");
    settings.center = {{.231f, -.437f, .719f, slice ? .383f : 0.0f}};
    settings.embedding = math::Mat4::identity();
    math::rotate_plane(settings.embedding, 0, 1, .31f);
    if (slice)
      math::rotate_plane(settings.embedding, 0, 3, .73f);
    for (float cell : {.4f, 1.7f}) {
      settings.cell_size = cell;
      settings.wire_radius = .055f * cell;
      for (float radial : {0.0f, .7f}) {
        settings.radial_start = radial;
        const auto prepared = Trace::prepare(settings);
        HS_EXPECT_TRUE(prepared.valid);
        for (int i = 0; i < DIRECTION_SAMPLES; ++i) {
          const auto view = direction(i);
          const auto expected = world_octet_shading(prepared, view, slice);
          const auto actual = slice ? Trace::shade<true>(view, prepared)
                                    : Trace::shade<false>(view, prepared);
          const Pixel premultiplied =
              expected.color.color * expected.color.alpha;
          HS_EXPECT_EQ(actual.status, expected.trace.status);
          HS_EXPECT_LE(max_channel_gap(actual.color, premultiplied), 2);
          lit += actual.color != Pixel{};
        }
      }
    }
    HS_EXPECT_GT(lit, 10);
  }
}

/** @brief Distant octet centres match a metric-aware periodic oracle. */
inline void test_octet_distant_center_periodicity() {
  namespace Trace = SDF::LatticeTrace;
  {
    struct LitPalette {
      Color4 get(float) const { return {Pixel(50000, 50000, 50000), 1.0f}; }
    };
    PaletteFixture<LitPalette> lit;
    Trace::CrossingStorage crossings;
    Trace::Settings spatial;
    spatial.palette = &lit.palette.view();
    spatial.crossings = &crossings;
    spatial.center[1] = .5f;
    spatial.far_distance = 1.0f;
    const auto near_frame = Trace::prepare(spatial);
    HS_EXPECT_TRUE(near_frame.valid);
    const auto expected_hit = Trace::shade<false>(math::X_AXIS, near_frame);
    HS_EXPECT_TRUE(expected_hit.color != Pixel{});
    spatial.center[2] = 0x1p25f * (2.0f * SDF::OctetFramework4::HALF_CUBE);
    const auto far_frame = Trace::prepare(spatial);
    HS_EXPECT_TRUE(far_frame.valid);
    const auto actual_hit = Trace::shade<false>(math::X_AXIS, far_frame);
    HS_EXPECT_EQ(actual_hit.status, expected_hit.status);
    HS_EXPECT_EQ(actual_hit.color, expected_hit.color);
  }
  TraceFixture fixture;
  Trace::Settings &settings = fixture.settings;
  settings.domain = Raycast::SamplingDomain::SLICE_4D;
  settings.cell_size = std::nextafter(1.0f / SDF::OctetFramework4::HALF_CUBE,
                                      std::numeric_limits<float>::infinity());
  settings.center = {{32768.25f, -65536.5f, 98304.75f, -131072.0f}};
  const auto distant = Trace::prepare(settings);
  HS_EXPECT_TRUE(distant.valid);
  float expected[4];
  for (int i = 0; i < 4; ++i) {
    const float normalized =
        settings.center[i] * distant.octet4_projection.inverse_scale;
    expected[i] = static_cast<float>(
        static_cast<double>(normalized) -
        2.0 * std::trunc(static_cast<double>(normalized) / 2.0));
    settings.center[i] = expected[i] / distant.octet4_projection.inverse_scale;
  }
  const auto local = Trace::prepare(settings);
  HS_EXPECT_TRUE(local.valid);
  for (int i = 0; i < 4; ++i) {
    HS_CONTEXT("axis", i);
    HS_EXPECT_NEAR(distant.octet4_projection.origin[i], expected[i], 1e-6f);
    HS_EXPECT_NEAR(distant.octet4_projection.origin[i],
                   local.octet4_projection.origin[i], 1e-6f);
    HS_EXPECT_TRUE(std::abs(distant.octet4_projection.origin[i]) < 2.0f);
  }
}

/** @brief Shell preparation rejects tiny cells and disables wide-footprint marching. */
inline void test_shell_prepare_rejects_tiny_cells_and_declines_wide_march() {
  namespace Trace = SDF::LatticeTrace;
  TraceFixture fixture;
  SDF::ShellLayerStorage layers;
  auto &shells = fixture.settings;
  shells.shell_layers = &layers;
  shells.geometry = Trace::Geometry::SHELLS;
  shells.radial_start = 1.0f;
  shells.far_distance = 1.0f;
  shells.pixel_half_angle = .1f;
  shells.cell_size = 1e-11f;
  HS_EXPECT_FALSE(Trace::prepare(shells).valid);
  shells.domain = Raycast::SamplingDomain::SLICE_4D;
  shells.cell_size = .25f;
  shells.shell_radius = .32f;
  shells.aa_strength = 2.0f;
  shells.far_distance = 16.0f;
  shells.pixel_half_angle = math::PI_F / 144.0f;
  const auto wide = Trace::prepare(shells);
  HS_EXPECT_TRUE(wide.valid);
  HS_EXPECT_FALSE(wide.periodic_shells.march);
}

/** @brief Non-positive and NaN wire radii invalidate octets but not shells. */
inline void test_lattice_prepare_validates_wire_radius_per_geometry() {
  namespace Trace = SDF::LatticeTrace;
  TraceFixture fixture;
  SDF::ShellLayerStorage layers;
  Trace::Settings &settings = fixture.settings;
  settings.shell_layers = &layers;
  for (const auto domain : {Raycast::SamplingDomain::SPATIAL_3D,
                            Raycast::SamplingDomain::SLICE_4D}) {
    settings.domain = domain;
    settings.geometry = Trace::Geometry::OCTET;
    settings.wire_radius = .05f;
    HS_EXPECT_TRUE(Trace::prepare(settings).valid);
    for (float radius :
         {0.0f, -1.0f, std::numeric_limits<float>::quiet_NaN()}) {
      settings.wire_radius = radius;
      settings.geometry = Trace::Geometry::OCTET;
      HS_EXPECT_TRUE(!Trace::prepare(settings).valid);
      settings.geometry = Trace::Geometry::SHELLS;
      HS_EXPECT_TRUE(Trace::prepare(settings).valid);
    }
  }
}

/** @brief Projected octet events match world-space events and prepared shading. */
inline void test_octet_prepared_projection() {
  using Domain = Raycast::SamplingDomain;
  reset_globals();
  namespace Trace = SDF::LatticeTrace;
  TraceFixture fixture;
  Trace::Settings &settings = fixture.settings;
  settings.pixel_half_angle = .5f * math::coarse_pixel_pitch<288, 144>();
  const auto expect_same = [](const Raycast::ShadedTrace &actual,
                              const Raycast::ShadedTrace &expected) {
    HS_EXPECT_EQ(actual.trace.status, expected.trace.status);
    HS_EXPECT_NEAR(actual.color.alpha, expected.color.alpha, 3e-4f);
    HS_EXPECT_NEAR((actual.color.color * actual.color.alpha).r,
                   (expected.color.color * expected.color.alpha).r, 2);
    HS_EXPECT_NEAR((actual.color.color * actual.color.alpha).g,
                   (expected.color.color * expected.color.alpha).g, 2);
    HS_EXPECT_NEAR((actual.color.color * actual.color.alpha).b,
                   (expected.color.color * expected.color.alpha).b, 2);
  };
  const auto expect_premultiplied = [](const SDF::OctetTrace::Sample &actual,
                                       const Raycast::ShadedTrace &expected) {
    HS_EXPECT_EQ(actual.status, expected.trace.status);
    const Pixel premultiplied = expected.color.color * expected.color.alpha;
    HS_EXPECT_NEAR(actual.color.r, premultiplied.r, 1);
    HS_EXPECT_NEAR(actual.color.g, premultiplied.g, 1);
    HS_EXPECT_NEAR(actual.color.b, premultiplied.b, 1);
  };
  size_t lit = 0, compared = 0;
  for (Domain domain : {Domain::SPATIAL_3D, Domain::SLICE_4D}) {
    settings.domain = domain;
    settings.center = {
        {.231f, -.437f, .719f, domain == Domain::SLICE_4D ? .383f : 0.0f}};
    for (float angle : {0.0f, .31f, 1.23f}) {
      settings.embedding = math::Mat4::identity();
      math::rotate_plane(settings.embedding, 0, 1, angle);
      math::rotate_plane(settings.embedding, 1, 2, angle * .73f);
      if (domain == Domain::SLICE_4D) {
        math::rotate_plane(settings.embedding, 0, 3, angle * .41f);
        math::rotate_plane(settings.embedding, 2, 3, angle * 1.9f);
      }
      for (float cell : {.4f, 1.7f}) {
        settings.cell_size = cell;
        settings.wire_radius = .055f * cell;
        for (float radial : {0.0f, .7f, 2.3f}) {
          settings.radial_start = radial;
          auto prepared = Trace::prepare(settings);
          HS_EXPECT_TRUE(prepared.valid);
          const auto &camera = prepared.camera;
          for (float near : {0.0f, .19f}) {
            prepared.camera.interval.near = near;
            for (int sample = 0; sample < 48; ++sample) {
              const math::Vector view = math::fib_spiral(48, 0.5f, sample);
              const auto ray = camera.ray(view);
              const auto world = world_octet_shading(
                  prepared, view, domain == Domain::SLICE_4D);
              Raycast::ShadedTrace projected;
              SDF::OctetTrace::Sample traced;
              if (domain == Domain::SLICE_4D) {
                const SDF::OctetEvents4 events(
                    prepared.octet4, prepared.octet4_projection, view,
                    camera.radial_start, near, prepared.footprint);
                auto copy = events;
                projected = Raycast::shade_events(
                    copy, ray.interval, prepared.limits, prepared.appearance);
                traced = SDF::OctetTrace::trace_events(
                    events, ray.interval, prepared.limits, prepared.appearance);
              } else {
                const SDF::OctetEvents events(prepared.octet_projection, view,
                                              camera.radial_start, near,
                                              prepared.footprint);
                auto copy = events;
                projected = Raycast::shade_events(
                    copy, ray.interval, prepared.limits, prepared.appearance);
                traced = SDF::OctetTrace::trace_events(
                    events, ray.interval, prepared.limits, prepared.appearance);
              }
              expect_same(projected, world);
              expect_premultiplied(traced, projected);
              const auto shaded = domain == Domain::SLICE_4D
                                      ? Trace::shade<true>(view, prepared)
                                      : Trace::shade<false>(view, prepared);
              HS_EXPECT_EQ(shaded.status, traced.status);
              // The canonical 4D sum can cross one pixel quantum.
              if (domain == Domain::SLICE_4D) {
                HS_EXPECT_NEAR(shaded.color.r, traced.color.r, 1);
                HS_EXPECT_NEAR(shaded.color.g, traced.color.g, 1);
                HS_EXPECT_NEAR(shaded.color.b, traced.color.b, 1);
              } else {
                HS_EXPECT_EQ(shaded.color, traced.color);
              }
              ++compared;
              lit += traced.color != Pixel{};
            }
          }
        }
      }
    }
  }
  HS_EXPECT_GT(lit, compared / 10);
}

/**
 * @brief The canonical-frame 4D octet trace against OctetEvents4 over random
 *        flights, including the line-distance bound that skips crossings
 *        before the class search.
 */
inline void test_octet_4d_canonical_trace() {
  reset_globals();
  namespace Trace = SDF::LatticeTrace;
  TraceFixture fixture;
  Trace::Settings &settings = fixture.settings;
  settings.pixel_half_angle = .5f * math::coarse_pixel_pitch<288, 144>();
  settings.domain = Raycast::SamplingDomain::SLICE_4D;
  hs::Pcg32 rng(0x0c7e74du);
  size_t compared = 0, lit = 0, differing = 0;
  for (int frame = 0; frame < 40; ++frame) {
    settings.cell_size = rand_uniform(rng, .6f, 3.0f);
    settings.wire_radius = rand_uniform(rng, .015f, .09f) * settings.cell_size;
    settings.far_distance = rand_uniform(rng, 3.0f, 9.0f);
    settings.aa_strength = rand_uniform(rng, 0.0f, 2.0f);
    settings.radial_start = frame % 3 ? 0.0f : rand_uniform(rng, 0.0f, 1.5f);
    settings.center = {
        {rand_uniform(rng, -3.0f, 3.0f), rand_uniform(rng, -3.0f, 3.0f),
         rand_uniform(rng, -3.0f, 3.0f), rand_uniform(rng, -3.0f, 3.0f)}};
    settings.embedding = math::Mat4::identity();
    for (int a = 0; a < 4; ++a)
      for (int b = a + 1; b < 4; ++b)
        math::rotate_plane(settings.embedding, a, b,
                           rand_uniform(rng, 0.0f, 6.3f));
    const auto prepared = Trace::prepare(settings);
    HS_EXPECT_TRUE(prepared.valid);
    const auto &camera = prepared.camera;
    for (int ray = 0; ray < 400; ++ray) {
      const math::Vector view = math::Vector{rand_uniform(rng, -1.0f, 1.0f),
                                             rand_uniform(rng, -1.0f, 1.0f),
                                             rand_uniform(rng, -1.0f, 1.0f)}
                                    .normalized();
      const SDF::OctetEvents4 events(
          prepared.octet4, prepared.octet4_projection, view,
          camera.radial_start, camera.interval.near, prepared.footprint);
      const auto expected = SDF::OctetTrace::trace_events(
          events, camera.interval, prepared.limits, prepared.appearance);
      const auto actual = SDF::OctetTrace::trace_4d(
          view, camera, prepared.octet4, prepared.octet4_projection,
          prepared.footprint, prepared.limits, prepared.appearance,
          *prepared.crossings);
      HS_EXPECT_EQ(actual.status, expected.status);
      const int delta = max_channel_gap(actual.color, expected.color);
      differing += delta > 1;
      HS_EXPECT_LE(delta, 16);
      ++compared;
      lit += expected.color != Pixel{};
    }
  }
  HS_EXPECT_GT(lit, compared / 10);
  // Counted crossings and the fixed-point bound move a far-boundary
  // crossing or a rounding tie in a few rays by a few codes.
  HS_EXPECT_LE(differing, compared / 4000);
}

/** @brief Canonical 4D octet traces match axis, diagonal and near-axis events. */
inline void test_octet_4d_canonical_boundary_directions() {
  reset_globals();
  namespace Trace = SDF::LatticeTrace;
  TraceFixture fixture;
  Trace::Settings &settings = fixture.settings;
  settings.pixel_half_angle = .5f * math::coarse_pixel_pitch<288, 144>();
  settings.domain = Raycast::SamplingDomain::SLICE_4D;
  settings.center = {{.255f, .465f, .645f, .375f}};
  const std::array<math::Vector, 10> directions{
      math::X_AXIS,
      -math::X_AXIS,
      math::Y_AXIS,
      -math::Y_AXIS,
      math::Z_AXIS,
      -math::Z_AXIS,
      math::Vector{1, 1e-5f, 0}.normalized(),
      math::Vector{1, 1, 0}.normalized(),
      math::Vector{-1, 1, 0}.normalized(),
      math::Vector{1, 1, 1}.normalized()};
  size_t lit = 0;
  for (int frame = 0; frame <= 8; ++frame) {
    settings.embedding = math::Mat4::identity();
    math::rotate_plane(settings.embedding, 0, 3, frame * math::PI_F / 16);
    settings.radial_start = frame % 2 ? .5f : 0.0f;
    const auto prepared = Trace::prepare(settings);
    HS_EXPECT_TRUE(prepared.valid);
    for (const auto &view : directions) {
      const auto &camera = prepared.camera;
      const SDF::OctetEvents4 events(
          prepared.octet4, prepared.octet4_projection, view,
          camera.radial_start, camera.interval.near, prepared.footprint);
      const auto expected = SDF::OctetTrace::trace_events(
          events, camera.interval, prepared.limits, prepared.appearance);
      const auto actual = SDF::OctetTrace::trace_4d(
          view, camera, prepared.octet4, prepared.octet4_projection,
          prepared.footprint, prepared.limits, prepared.appearance,
          *prepared.crossings);
      HS_EXPECT_EQ(actual.status, expected.status);
      HS_EXPECT_LE(max_channel_gap(actual.color, expected.color), 2);
      lit += expected.color != Pixel{};
    }
  }
  HS_EXPECT_GT(lit, directions.size() * 9 / 3);
  auto prepared = Trace::prepare(settings);
  auto camera = prepared.camera;
  camera.interval.far = 1e12f;
  auto limits = prepared.limits;
  limits.max_candidates = 2;
  const auto long_ray = SDF::OctetTrace::trace_4d(
      math::X_AXIS, camera, prepared.octet4, prepared.octet4_projection,
      prepared.footprint, limits, prepared.appearance, *prepared.crossings);
  HS_EXPECT_EQ(long_ray.status, Raycast::TraceStatus::BUDGET_EXHAUSTED);

  settings.embedding = math::Mat4::identity();
  settings.center = {};
  settings.radial_start = 0;
  settings.cell_size = 0x1p-34f;
  settings.wire_radius = .055f * settings.cell_size;
  settings.far_distance = 0x1p-28f;
  settings.pixel_half_angle = 0;
  const auto tiny = Trace::prepare(settings);
  HS_EXPECT_TRUE(tiny.valid);
  const SDF::OctetEvents4 events(tiny.octet4, tiny.octet4_projection,
                                 math::X_AXIS, 0, 0, tiny.footprint);
  const auto reference = SDF::OctetTrace::trace_events(
      events, tiny.camera.interval, tiny.limits, tiny.appearance);
  HS_EXPECT_EQ(reference.status, Raycast::TraceStatus::BUDGET_EXHAUSTED);
  HS_EXPECT_EQ(Trace::shade<true>(math::X_AXIS, tiny).status, reference.status);
}

/** @brief Octet shading matches event traversal under candidate and layer limits. */
inline void test_octet_trace_budgets_match_events() {
  using Domain = Raycast::SamplingDomain;
  reset_globals();
  namespace Trace = SDF::LatticeTrace;
  TraceFixture fixture;
  Trace::Settings &settings = fixture.settings;
  settings.pixel_half_angle = .5f * math::coarse_pixel_pitch<288, 144>();
  hs::Pcg32 rng(0x50f7ed5u);
  for (Domain domain : {Domain::SPATIAL_3D, Domain::SLICE_4D}) {
    const bool slice = domain == Domain::SLICE_4D;
    HS_CONTEXT(slice ? "4d" : "3d");
    settings.domain = domain;
    size_t compared = 0, lit = 0, differing = 0;
    size_t candidate_exhausted = 0, layer_exhausted = 0;
    for (int frame = 0; frame < 12; ++frame) {
      settings.cell_size = rand_uniform(rng, .6f, 3.0f);
      settings.wire_radius =
          rand_uniform(rng, .015f, .09f) * settings.cell_size;
      settings.far_distance = rand_uniform(rng, 3.0f, 9.0f);
      settings.radial_start = frame % 3 ? 0.0f : rand_uniform(rng, 0.0f, 1.5f);
      settings.center = {
          {rand_uniform(rng, -3.0f, 3.0f), rand_uniform(rng, -3.0f, 3.0f),
           rand_uniform(rng, -3.0f, 3.0f),
           domain == Domain::SLICE_4D ? rand_uniform(rng, -3.0f, 3.0f) : 0.0f}};
      settings.embedding = math::Mat4::identity();
      for (int a = 0; a < 4; ++a)
        for (int b = a + 1; b < 4; ++b)
          if (domain == Domain::SLICE_4D || b < 3)
            math::rotate_plane(settings.embedding, a, b,
                               rand_uniform(rng, 0.0f, 6.3f));
      auto prepared = Trace::prepare(settings);
      HS_EXPECT_TRUE(prepared.valid);
      const auto &camera = prepared.camera;
      Raycast::TraceLimits budgets[] = {prepared.limits, prepared.limits,
                                        prepared.limits};
      budgets[1].max_candidates = 6;
      budgets[2].max_layers = 2;
      for (int ray = 0; ray < 100; ++ray) {
        const math::Vector view = math::Vector{rand_uniform(rng, -1.0f, 1.0f),
                                               rand_uniform(rng, -1.0f, 1.0f),
                                               rand_uniform(rng, -1.0f, 1.0f)}
                                      .normalized();
        const auto compare = [&](const auto &events) {
          for (int budget = 0; budget < 3; ++budget) {
            prepared.limits = budgets[budget];
            const auto expected = SDF::OctetTrace::trace_events(
                events, camera.interval, prepared.limits, prepared.appearance);
            const auto actual = slice ? Trace::shade<true>(view, prepared)
                                      : Trace::shade<false>(view, prepared);
            HS_EXPECT_EQ(actual.status, expected.status);
            if (slice) {
              const int delta = max_channel_gap(actual.color, expected.color);
              differing += delta > 1;
              HS_EXPECT_LE(delta, 16);
            } else {
              HS_EXPECT_EQ(actual.color, expected.color);
            }
            ++compared;
            lit += expected.color != Pixel{};
            if (expected.status == Raycast::TraceStatus::BUDGET_EXHAUSTED) {
              candidate_exhausted += budget == 1;
              layer_exhausted += budget == 2;
            }
          }
        };
        if (slice)
          compare(SDF::OctetEvents4(prepared.octet4, prepared.octet4_projection,
                                    view, camera.radial_start,
                                    camera.interval.near, prepared.footprint));
        else
          compare(SDF::OctetEvents(prepared.octet_projection, view,
                                   camera.radial_start, camera.interval.near,
                                   prepared.footprint));
      }
    }
    HS_EXPECT_GT(lit, compared / 10);
    HS_EXPECT_LE(differing, compared / 4000);
    HS_EXPECT_GT(candidate_exhausted, size_t{0});
    HS_EXPECT_GT(layer_exhausted, size_t{0});
  }
}

} // namespace hs_test::ray_event_tests
