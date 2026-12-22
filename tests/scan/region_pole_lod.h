/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Face and region scans, seams, pole LOD and region clip arcs.
 */

#include "tests/scan/context.h"

namespace hs_test::scan_tests {

// ============================================================================
// Scan::rasterize_face vs scan_region, seams, pole LOD, region clip arc
// ============================================================================

/**
 * @brief Draws the same prepared face through either scan path.
 * @tparam W,H Canvas dimensions.
 * @tparam Inspect Optional face inspection callback type.
 * @param pipeline Scan pipeline.
 * @param canvas Target canvas.
 * @param vertices Face positions.
 * @param indices Face vertex indices.
 * @param color Constant fragment color.
 * @param fused Whether to use the prepared-face rasterizer.
 * @param inspect Checks run after preparation and before drawing.
 */
template <int W, int H, typename Inspect = void (*)(const SDF::PreparedFace &)>
inline void draw_prepared_face(
    Pipeline<W, H> &pipeline, Canvas &canvas,
    std::span<const math::Vector> vertices, std::span<const uint16_t> indices,
    const Color4 &color, bool fused,
    Inspect inspect = [](const SDF::PreparedFace &) {}) {
  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(vertices, indices, scratch, math::LatitudeGeometry(H),
                         H, &canvas.clip(), nullptr, SDF::BOUNDS_MARGIN);
  inspect(face);
  auto shader = [&](const math::Vector &, Fragment &f) { f.color = color; };
  if (fused)
    Scan::rasterize_face<W, H, Pipeline<W, H>>(pipeline, canvas, face, shader);
  else
    Scan::rasterize<W, H, false>(pipeline, canvas, face, shader);
}

/**
 * @brief Verifies rasterize_face walks the pixels scan_region walks.
 * @details The same SDF::PreparedFace drawn through Scan::rasterize and
 * Scan::rasterize_face lights the same pixels with the same coverage. Scoped to
 * Render::pole_lod_aggressiveness 0.
 */
inline void test_face_rasterize_matches_scan_region() {
  constexpr int W = 96, H = 64;
  const ScopedPoleLod lod(0.0f);

  // x0 == x1 leaves the frame unclipped; a margin that underflows x0 gives the
  // seam-wrapping band.
  auto run_case = [&](const math::Vector &axis, float rho, int sides,
                      float phase, int x0, int x1, int margin) {
    HS_CONTEXT("face", sides, x1);
    math::Basis basis = math::make_basis(math::Quaternion(), axis);
    math::Vector verts[8];
    uint16_t idx[8];
    build_regular_face(basis, sides, rho, 0.0f, verts, idx, phase);
    std::span<const math::Vector> vspan(verts, sides);
    std::span<const uint16_t> ispan(idx, sides);
    const Color4 color(Pixel(60000, 20000, 40000), 0.75f);

    auto setup = [&](StubEffect &fx) {
      if (x0 != x1) {
        fx.set_clip(4, H - 3, x0, x1);
        fx.set_margin(margin);
      }
    };
    auto render = [&](bool fused) {
      return render_stub_frame<W, H>(
          setup, [&](auto &pipeline, Canvas &canvas) {
            draw_prepared_face(pipeline, canvas, vspan, ispan, color, fused);
          });
    };
    const auto expected = render(false);
    const auto actual = render(true);
    HS_EXPECT_GT(expect_frames_within("face scan parity", actual, expected, 0),
                 40);
  };

  // Mid-latitude hexagon, whose azimuth wedge sits around column 80.
  const math::Vector mid = math::Vector(0.3f, 0.8f, -0.5f).normalized();
  run_case(mid, 0.45f, 6, 0.37f, 0, 0, 0);
  run_case(mid, 0.45f, 6, 0.37f, 62, 94, 0);
  // Centred on theta=0, so the wedge straddles the seam. The band [90, 96) u
  // [0, 46) that the margin wraps around the seam covers it.
  const math::Vector seam = math::Vector(1.0f, 0.15f, 0.0f).normalized();
  run_case(seam, 0.5f, 5, 0.0f, 0, 0, 0);
  run_case(seam, 0.5f, 5, 0.0f, 0, 40, 6);
  // Face over the pole: runs are rebuilt per row and the rows it cannot bound
  // fall back to a full-width scan.
  const math::Vector pole = math::Vector(0.02f, 1.0f, 0.0f).normalized();
  run_case(pole, 0.35f, 4, 0.11f, 0, 0, 0);
  run_case(pole, 0.35f, 4, 0.11f, 12, 62, 0);
  run_case(pole, 0.35f, 4, 0.11f, 0, 40, 6);
}

/** @brief Counts scan visits to each display column of one row.
 * @tparam W Display width.
 * @tparam H Display height.
 * @tparam Intervals Row interval emitter type.
 * @param y Display row.
 * @param intervals Row interval emitter.
 * @param counts Visit counts by display column.
 * @param clip Horizontal clip for the row. */
template <int W, int H, typename Intervals>
inline void count_region_visits(int y, Intervals &&intervals, int (&counts)[W],
                                ClipRegion::XClip clip = {}) {
  for (auto &count : counts)
    count = 0;
  Scan::scan_region<W, H>(
      y, y, std::forward<Intervals>(intervals),
      [&](int wx, int, const math::Vector &, int run) {
        for (int i = 0; i < run; ++i)
          if (wx + i >= 0 && wx + i < W)
            ++counts[wx + i];
        return run;
      },
      clip);
}

/** @brief A near-unit volume axis keeps the grazing ray at the seam. */
inline void test_bounding_sphere_grazing_ray() {
  constexpr int W = 96, H = 21, Y = H / 2;
  constexpr float ANGLE = 0.2f;
  const auto center = math::Vector(cosf(ANGLE), sinf(ANGLE), 0.0f) *
                      (1.0f - 0.4f * math::TOLERANCE);
  const float radius = sinf(ANGLE) + math::EPS_GEOMETRIC;
  const auto p = math::pixel_to_vector<W, H>(0, Y);
  const auto offset = p - center * math::dot(p, center);
  HS_EXPECT_LT(math::dot(offset, offset), radius * radius);

  const Scan::BoundingSphere<W, H> bounds(center, radius);
  HS_EXPECT_LE(bounds.y_min, Y);
  HS_EXPECT_GE(bounds.y_max, Y);
  int counts[W];
  count_region_visits<W, H>(
      Y, [&](int y, auto out) { return bounds.get_intervals(y, out); }, counts);
  HS_EXPECT_EQ(counts[0], 1);
}

/**
 * @brief Verifies the scan_region seam coalescer avoids double-plotting.
 * @details A sorted two-span row (a low span plus a seam-crosser) plots the
 * wrapped columns both spans share exactly once.
 */
inline void test_scan_region_seam_no_double_plot() {
  constexpr int W = 96, H = 20;
  int counts[W];
  const int Y = 10;

  count_region_visits<W, H>(
      Y,
      [](int, auto &&out) {
        out(1.0f, 5.0f);                     // low span      -> 1,2,3,4
        out((float)(W - 2), (float)(W + 2)); // seam-crosser  -> W-2,W-1,0,1
        return true;
      },
      counts);

  for (int x = 0; x < W; ++x)
    HS_EXPECT_EQ(counts[x], x <= 4 || x >= W - 2 ? 1 : 0);
}

/**
 * @brief Verifies the scan_region forward coalescer handles fractional bounds.
 * @details Two abutting spans whose shared boundary falls fractionally inside
 * one pixel column plot that column once.
 */
inline void test_scan_region_fractional_boundary_no_double_plot() {
  constexpr int W = 96, H = 20;
  int counts[W];
  const int Y = 10;

  count_region_visits<W, H>(
      Y,
      [](int, auto &&out) {
        out(2.0f, 5.4f); // -> 2,3,4,5
        out(5.6f, 8.0f); // floor(5.6)=5 would re-plot x=5 without the clamp
        return true;
      },
      counts);

  for (int x = 0; x < W; ++x)
    HS_EXPECT_EQ(counts[x], x >= 2 && x < 8 ? 1 : 0);
}

/**
 * @brief Verifies near-pole runs are anchored to canvas columns, not to the
 *        span or the clip arc.
 * @details A column is settled from its own block's anchor while the whole
 * block fits inside the walked run, and walked at its own column otherwise.
 * Records the column each shade was probed at.
 */
inline void test_pole_lod_runs_are_canvas_anchored() {
  constexpr int W = 288;
  constexpr int H = 144;
  const int Y = 2; // near the north pole, so sin(phi) is small and stride > 1

  math::TrigLUT<W, H>::init();

  const ScopedPoleLod lod(1.0f);
  const int lod_stride = Scan::pole_lod_run(math::TrigLUT<W, H>::sin_phi[Y]);
  HS_EXPECT_GT(lod_stride, 1);

  // probe[x] = the column whose shade settled x, -1 if unvisited.
  auto scan_probes = [&](ClipRegion::XClip xc, std::array<int, W> &probe) {
    probe.fill(-1);
    Scan::scan_region<W, H>(
        Y, Y,
        [](int, auto &&out) {
          out(0.0f, (float)W);
          return true;
        },
        [&](int wx, int, const math::Vector &, int run) {
          for (int i = 0; i < run; ++i) {
            const int x = wx + i;
            if (x >= 0 && x < W)
              probe[static_cast<size_t>(x)] = wx;
          }
          // Every offer lies inside one canvas-anchored block, and a
          // multi-column offer starts on its block boundary.
          HS_EXPECT_EQ(wx / lod_stride, (wx + run - 1) / lod_stride);
          if (run > 1)
            HS_EXPECT_EQ(wx % lod_stride, 0);
          return run;
        },
        xc);
  };

  auto expected_probe = [&](int x, int rs, int re) {
    if (x < rs || x >= re)
      return -1;
    const int anchor = x - x % lod_stride;
    return (anchor >= rs && anchor + lod_stride <= re) ? anchor : x;
  };

  auto check = [&](ClipRegion::XClip xc, int rs, int re,
                   std::array<int, W> &probe) {
    HS_CONTEXT("arc", rs, re);
    scan_probes(xc, probe);
    for (int x = 0; x < W; ++x) {
      HS_CONTEXT("col", x);
      HS_EXPECT_EQ(probe[static_cast<size_t>(x)], expected_probe(x, rs, re));
    }
  };

  std::array<int, W> full{};
  check(ClipRegion::XClip{}, 0, W, full);

  for (int q = 0; q < 4; ++q) {
    ClipRegion clip{};
    clip.w = W;
    clip.h = H;
    clip.y_end = H;
    clip.x_start = q * (W / 4);
    clip.x_end = clip.x_start + (W / 4);
    clip.margin = 0;
    std::array<int, W> part{};
    check(clip.x_clip(), clip.x_start, clip.x_end, part);
  }

  // Arc ends inside a block: the columns the truncated blocks keep are walked
  // per column, so their shade comes from a different source than unclipped.
  ClipRegion::XClip cut{};
  cut.active = true;
  cut.wrap = false;
  cut.rs = lod_stride / 2;
  cut.re = W / 2 + lod_stride / 2 + 1;
  std::array<int, W> part{};
  check(cut, cut.rs, cut.re, part);
  size_t moved = 0;
  for (int x = cut.rs; x < cut.re; ++x)
    if (part[static_cast<size_t>(x)] != full[static_cast<size_t>(x)])
      ++moved;
  HS_EXPECT_GT(moved, (size_t)0);

  // Aggressiveness 0 is exactly one column per run.
  Render::pole_lod_aggressiveness = 0.0f;
  HS_EXPECT_EQ(Scan::pole_lod_run(math::TrigLUT<W, H>::sin_phi[Y]), 1);
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f), 1);
}

/**
 * @brief Pins pole_lod_run on both sides of the Render::POLE_LOD_MAX_RUN clamp.
 * @details The run is aggressiveness over |sin(phi)|, truncated: 1 wherever
 * that quotient is under 2, the quotient itself below the clamp, and
 * Render::POLE_LOD_MAX_RUN past it and at the pole, where sin(phi) is zero. At
 * aggressiveness 0 every row is one column, the pole included.
 */
inline void test_pole_lod_run_clamps_to_max_run() {
  static_assert(16 < Render::POLE_LOD_MAX_RUN);
  const ScopedPoleLod lod(1.0f);
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f), 1);
  HS_EXPECT_EQ(Scan::pole_lod_run(0.75f), 1);
  HS_EXPECT_EQ(Scan::pole_lod_run(0.25f), 4);
  HS_EXPECT_EQ(Scan::pole_lod_run(-0.25f), 4);
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f / 16.0f), 16);
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f / Render::POLE_LOD_MAX_RUN),
               Render::POLE_LOD_MAX_RUN);
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f / (2 * Render::POLE_LOD_MAX_RUN)),
               Render::POLE_LOD_MAX_RUN);
  HS_EXPECT_EQ(Scan::pole_lod_run(0.0f), Render::POLE_LOD_MAX_RUN);
  Render::pole_lod_aggressiveness = 4.0f;
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f), 4);
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f / 16.0f), Render::POLE_LOD_MAX_RUN);
  Render::pole_lod_aggressiveness = 0.0f;
  HS_EXPECT_EQ(Scan::pole_lod_run(1.0f / (2 * Render::POLE_LOD_MAX_RUN)), 1);
  HS_EXPECT_EQ(Scan::pole_lod_run(0.0f), 1);
}

/**
 * @brief Verifies near-pole decimation shades the same pixels as an
 *        undecimated walk.
 * @details A constant-color draw lands the same framebuffer at
 * Render::pole_lod_aggressiveness 1.0 and 4.0 as at 0; ring and regular
 * triangle-face cases use 1.0 only.
 */
inline void test_pole_lod_shading_matches_undecimated() {
  constexpr int W = 96, H = 64;
  const ScopedPoleLod scoped_lod(0.0f);
  const Color4 color(Pixel(60000, 45000, 30000), 1.0f);

  const auto compare = [](const std::vector<Pixel> &plain,
                          const std::vector<Pixel> &decimated) {
    HS_EXPECT_GT(expect_frames_within("pole LOD parity", decimated, plain, 0),
                 40);
  };

  // Axis just off the canvas pole: the stroke crosses decimated rows.
  auto draw_ring = [&](float lod, const math::Vector &axis, float radius) {
    Render::pole_lod_aggressiveness = lod;
    return render_stub_frame<W, H>([&](auto &pipe, Canvas &c) {
      math::Basis basis = math::make_basis(math::Quaternion(), axis);
      Scan::Ring::draw<W, H, false>(
          pipe, c, Render::Ring(basis, radius), /*thickness=*/0.05f,
          [&](const math::Vector &, Fragment &f) { f.color = color; });
    });
  };

  auto draw_face = [&](float lod, float tilt, float rho, int sides, float phase,
                       bool fused) {
    Render::pole_lod_aggressiveness = lod;
    const math::Vector axis = math::Vector(tilt, 1.0f, 0.0f).normalized();
    math::Basis basis = math::make_basis(math::Quaternion(), axis);
    math::Vector verts[8];
    uint16_t idx[8];
    build_regular_face(basis, sides, rho, 0.0f, verts, idx, phase);
    return render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
      draw_prepared_face(pipe, canvas, std::span(verts, sides),
                         std::span(idx, sides), color, fused);
    });
  };

  auto draw_folded = [&](auto tag, float lod, const math::Vector &axis,
                         float radius, int sides, bool typed) {
    using ShapeT = typename decltype(tag)::type;
    using Definition = std::conditional_t<
        std::is_same_v<ShapeT, Scan::Star>, Render::Star,
        std::conditional_t<std::is_same_v<ShapeT, Scan::Flower>, Render::Flower,
                           Render::Polygon>>;
    Render::pole_lod_aggressiveness = lod;
    return render_stub_frame<W, H>([&](auto &pipe, Canvas &c) {
      const Definition shape(math::make_basis(math::Quaternion(), axis), radius,
                             sides);
      if (typed)
        ShapeT::template draw_solid<W, H>(pipe, c, shape, color);
      else
        ShapeT::template draw<W, H, false>(
            pipe, c, shape,
            [&](const math::Vector &, Fragment &f) { f.color = color; });
    });
  };

  // A ring carved out of a polygon; an ungated splat paints the carve shut.
  auto draw_carved = [&](float lod, bool typed) {
    Render::pole_lod_aggressiveness = lod;
    return render_stub_frame<W, H>([&](auto &pipe, Canvas &c) {
      const math::Basis poly_basis =
          math::make_basis(math::Quaternion(), math::Vector(0, 1, 0));
      const math::Vector ring_axis =
          math::Vector(0.12f, 1.0f, 0.0f).normalized();
      const math::Basis ring_basis =
          math::make_basis(math::Quaternion(), ring_axis);
      SDF::PlanarPolygon poly(Render::Polygon(
          poly_basis, /*radius=*/0.35f / (math::PI_F / 2.0f), /*sides=*/5));
      // Centerline through the canvas pole, inside the polygon's interior.
      SDF::Ring ring(
          Render::Ring(ring_basis, /*radius=*/0.12f / (math::PI_F / 2.0f)),
          /*thickness=*/0.05f);
      SDF::Subtract<SDF::PlanarPolygon, SDF::Ring> carved(poly, ring);
      if (typed)
        Scan::rasterize_solid<W, H>(pipe, c, carved, color);
      else
        Scan::rasterize<W, H, false>(
            pipe, c, carved,
            [&](const math::Vector &, Fragment &f) { f.color = color; });
    });
  };

  // A polygon repeated about the canvas pole, centred on a sector boundary;
  // boundaries converge at the pole, so decimated blocks span them.
  auto draw_repeat = [&](float lod, bool typed, int reps) {
    Render::pole_lod_aggressiveness = lod;
    return render_stub_frame<W, H>([&](auto &pipe, Canvas &c) {
      // Azimuth in the fold's own perpendicular frame, where the sector
      // boundaries sit at +/- PI / reps.
      const float RHO = 0.30f;
      const float theta = math::PI_F / static_cast<float>(reps);
      const math::Vector centre(sinf(RHO) * cosf(theta), cosf(RHO),
                                -sinf(RHO) * sinf(theta));
      const math::Basis child_basis =
          math::make_basis(math::Quaternion(), centre);
      SDF::PlanarPolygon child(
          Render::Polygon(child_basis, /*circumradius=*/0.15f, /*sides=*/5));
      SDF::AngularRepeat<SDF::PlanarPolygon> rep(child, reps,
                                                 math::Vector(0, 1, 0));
      if (typed)
        Scan::rasterize_solid<W, H>(pipe, c, rep, color);
      else
        Scan::rasterize<W, H, false>(
            pipe, c, rep,
            [&](const math::Vector &, Fragment &f) { f.color = color; });
    });
  };

  // A sliver on the plane-distance path, posed so its projection stretches
  // most on the decimated rows.
  auto draw_sliver_face = [&](float lod, bool fused, float tilt, float spin) {
    Render::pole_lod_aggressiveness = lod;
    const math::Vector axis = math::Vector(sinf(tilt), cosf(tilt), 0.0f);
    const math::Basis basis = math::make_basis(math::Quaternion(), axis);
    const float PX[3] = {0.7f, -0.35f, -0.35f};
    const float PY[3] = {0.0f, 0.06f, -0.06f};
    math::Vector verts[3];
    uint16_t idx[3];
    for (int i = 0; i < 3; ++i) {
      const float rx = PX[i] * cosf(spin) - PY[i] * sinf(spin);
      const float ry = PX[i] * sinf(spin) + PY[i] * cosf(spin);
      verts[i] = (basis.v + basis.u * rx + basis.w * ry).normalized();
      idx[i] = static_cast<uint16_t>(i);
    }
    return render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
      draw_prepared_face(pipe, canvas, std::span(verts, 3), std::span(idx, 3),
                         color, fused, [](const SDF::PreparedFace &face) {
                           HS_EXPECT_TRUE(
                               PreparedFaceTestAccess::linear_dist(face));
                           HS_EXPECT_GT(face.cull_radius_sq(), 0.25f);
                         });
    });
  };

  // The rows the draws reach must actually be decimated, or the comparison is
  // vacuous.
  Render::pole_lod_aggressiveness = 1.0f;
  math::TrigLUT<W, H>::init();
  HS_EXPECT_GT(Scan::pole_lod_run(math::TrigLUT<W, H>::sin_phi[2]), 1);

  // Poses whose decimated rows carry a per-arc report rate the shared
  // change-per-arc factor alone undercuts.
  struct SliverCase {
    float tilt;
    int spin_step;
  };
  for (SliverCase sc : {SliverCase{0.32f, 9}, SliverCase{0.36f, 8},
                        SliverCase{0.46f, 7}, SliverCase{0.56f, 7}})
    for (float lod : {1.0f, 4.0f})
      for (bool fused : {false, true}) {
        const float spin = (math::TWO_PI_F * sc.spin_step) / 48.0f;
        HS_CONTEXT("sliver", static_cast<int>(sc.tilt * 100.0f),
                   static_cast<int>(lod) * 2 + fused);
        compare(draw_sliver_face(0.0f, fused, sc.tilt, spin),
                draw_sliver_face(lod, fused, sc.tilt, spin));
      }

  for (float lod : {1.0f, 4.0f})
    for (bool typed : {false, true}) {
      HS_CONTEXT("carved", static_cast<int>(lod), typed);
      compare(draw_carved(0.0f, typed), draw_carved(lod, typed));
    }

  for (int reps : {4, 5, 6})
    for (float lod : {1.0f, 4.0f})
      for (bool typed : {false, true}) {
        HS_CONTEXT("repeat", reps, static_cast<int>(lod) * 2 + typed);
        compare(draw_repeat(0.0f, typed, reps), draw_repeat(lod, typed, reps));
      }

  for (float tilt : {0.12f, 0.3f}) {
    HS_CONTEXT("ring", static_cast<int>(tilt * 100.0f));
    const math::Vector axis = math::Vector(tilt, 1.0f, 0.0f).normalized();
    const float radius = tilt / (math::PI_F / 2.0f);
    compare(draw_ring(0.0f, axis, radius), draw_ring(1.0f, axis, radius));
  }

  // Triangles: the widest gap between inradius and circumradius.
  struct FaceCase {
    float tilt, rho, phase;
  };
  for (FaceCase fc :
       {FaceCase{0.10f, 0.20f, 0.0f}, FaceCase{0.05f, 0.12f, 0.40f}})
    for (bool fused : {false, true}) {
      HS_CONTEXT("face", static_cast<int>(fc.tilt * 100.0f), fused);
      compare(draw_face(0.0f, fc.tilt, fc.rho, 3, fc.phase, fused),
              draw_face(1.0f, fc.tilt, fc.rho, 3, fc.phase, fused));
    }

  // Near-hemispherical cap off the canvas pole, so its rim crosses the
  // decimated rows.
  const math::Vector rim_axis = math::Vector(1.0f, 0.5f, 0.0f).normalized();
  // Flower's petals meet at the antipode of basis.v, so that axis sits by the
  // canvas pole: across it the sign alternates over a vanishing arc, which no
  // finite slack bounds.
  const math::Vector fold_axis = math::Vector(0.10f, -1.0f, 0.0f).normalized();
  for (float lod : {1.0f, 4.0f})
    for (bool typed : {false, true}) {
      HS_CONTEXT("folded", static_cast<int>(lod), typed);
      {
        HS_CONTEXT("planar_polygon");
        compare(draw_folded(std::type_identity<Scan::PlanarPolygon>{}, 0.0f,
                            rim_axis, 0.99f, 3, typed),
                draw_folded(std::type_identity<Scan::PlanarPolygon>{}, lod,
                            rim_axis, 0.99f, 3, typed));
      }
      {
        HS_CONTEXT("star");
        compare(draw_folded(std::type_identity<Scan::Star>{}, 0.0f, rim_axis,
                            0.99f, 4, typed),
                draw_folded(std::type_identity<Scan::Star>{}, lod, rim_axis,
                            0.99f, 4, typed));
      }
      for (int petals : {3, 6}) {
        HS_CONTEXT("flower", petals);
        compare(draw_folded(std::type_identity<Scan::Flower>{}, 0.0f, fold_axis,
                            0.6f, petals, typed),
                draw_folded(std::type_identity<Scan::Flower>{}, lod, fold_axis,
                            0.6f, petals, typed));
      }
    }
}

/** @brief Concave near-pole faces retain their coverage under block settling. */
inline void test_pole_lod_concave_face_matches_undecimated() {
  constexpr int W = 288, H = 144;
  const ScopedPoleLod scoped_lod(0.0f);
  struct FaceCase {
    float tilt, rho, rho_inner, phase;
  };
  for (const FaceCase fc : {FaceCase{0.1f, 0.12f, 0.036f, math::PI_F / 3.0f},
                            FaceCase{0.45f, 0.65f, 0.30f, math::PI_F / 4.0f}}) {
    const math::Basis basis = math::make_basis(
        math::Quaternion(), math::Vector(fc.tilt, 1.0f, 0.0f).normalized());
    math::Vector vertices[8];
    uint16_t indices[8];
    build_regular_face(basis, 4, fc.rho, fc.rho_inner, vertices, indices,
                       fc.phase);
    HS_CONTEXT("concave face rho milliradians",
               static_cast<int>(fc.rho * 1000));
    auto draw = [&](float lod) {
      Render::pole_lod_aggressiveness = lod;
      return render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
        const Color4 color(Pixel(60000, 45000, 30000), 1.0f);
        draw_prepared_face(pipe, canvas, vertices, indices, color, true,
                           [&](const SDF::PreparedFace &face) {
                             HS_EXPECT_FALSE(face.is_convex());
                             HS_EXPECT_EQ(
                                 PreparedFaceTestAccess::linear_dist(face),
                                 fc.rho < 0.2f);
                           });
      });
    };
    const auto plain = draw(0.0f);
    for (float lod : {1.0f, 4.0f})
      HS_EXPECT_GT(expect_frames_within("concave face", draw(lod), plain, 0),
                   40);
  }
}

/**
 * @brief Verifies scan_region's clip arc matches per-column XClip::clipped.
 * @details Runs the interval path (spans straddling the seam and both wrap
 * pieces) and the full-row path under a plain arc, a seam-wrapping arc, and no
 * clip; each column's coverage must equal the unclipped coverage filtered by
 * XClip::clipped, with no column walked twice.
 */
inline void test_scan_region_clip_arc_matches_predicate() {
  constexpr int W = 96, H = 20;
  const int Y = 10;

  auto run = [&](ClipRegion::XClip xc, bool handled, int (&counts)[W]) {
    count_region_visits<W, H>(
        Y,
        [&](int, auto &&out) {
          if (!handled)
            return false;
          out(1.0f, 5.0f);
          out((float)(W - 4), (float)(W + 2)); // seam-crosser
          return true;
        },
        counts, xc);
  };

  const ClipRegion::XClip NO_CLIP{};
  const ClipRegion::XClip ARC{3, 8, true, false};
  const ClipRegion::XClip WRAP_ARC{W - 2, 2, true, true};

  for (bool handled : {true, false}) {
    int reference[W];
    run(NO_CLIP, handled, reference);
    for (int x = 0; x < W; ++x)
      HS_EXPECT_EQ(reference[x], !handled || x <= 4 || x >= W - 4 ? 1 : 0);
    for (const auto &xc : {ARC, WRAP_ARC}) {
      int counts[W];
      run(xc, handled, counts);
      int kept = 0;
      for (int x = 0; x < W; ++x) {
        HS_EXPECT_LE(counts[x], 1);
        HS_EXPECT_EQ(counts[x], xc.clipped(x) ? 0 : reference[x]);
        kept += counts[x];
      }
      HS_EXPECT_GT(kept, 0);
    }
  }
}

/** @brief Projects a scaled planar triangle onto the unit sphere.
 * @param basis Tangent frame at the triangle center.
 * @param radius Planar circumradius before scaling.
 * @param squish Scale along the frame's w axis.
 * @param phase_turns First vertex angle in turns.
 * @param vertices Receives the unit directions.
 */
inline void build_projected_triangle(const math::Basis &basis, float radius,
                                     float squish, float phase_turns,
                                     math::Vector (&vertices)[3]) {
  for (int i = 0; i < 3; ++i) {
    const float angle = math::TWO_PI_F * (i / 3.0f + phase_turns);
    const auto offset =
        basis.u * cosf(angle) + basis.w * (sinf(angle) * squish);
    vertices[i] = (basis.v + offset * radius).normalized();
  }
}

/** @brief Prepared Face reports preserve distances and certify uniform rows. */
inline void test_prepared_face_reports_match_unprepared() {
  constexpr int W = 96, H = 144;
  math::TrigLUT<W, H>::init();
  int certified_rows = 0, mixed_rows = 0;
  for (float tilt : {0.0f, .225f, .9f, 1.8f, 2.9f}) {
    const auto basis = math::make_basis(
        math::Quaternion(), math::Vector(sinf(tilt), cosf(tilt), 0.0f));
    for (float radius : {.08f, .6f}) {
      for (float squish : {1.0f, .15f}) {
        math::Vector vertices[3];
        const uint16_t INDICES[3] = {0, 1, 2};
        build_projected_triangle(basis, radius, squish, 5.0f / 24.0f, vertices);
        SDF::FaceScratchBuffer scratch;
        const SDF::PreparedFace face(vertices, INDICES, scratch,
                                     math::LatitudeGeometry(H), H, nullptr,
                                     nullptr, SDF::BOUNDS_MARGIN);
        Scan::PreparedDistance<SDF::PreparedFace> prepared(face);
        for (int y = 0; y < H; ++y) {
          prepared.prepare_row(face, .11f, math::TrigLUT<W, H>::sin_phi[y],
                               math::TrigLUT<W, H>::cos_phi[y]);
          bool all_finite = true, all_culled = true;
          for (int x = 0; x < W; ++x) {
            const auto point = math::pixel_to_vector<W, H>(x, y);
            SDF::DistanceResult ordinary, cached;
            face.distance<false>(point, ordinary);
            prepared.distance<false>(face, point, cached);
            HS_EXPECT_EQ(cached.dist, ordinary.dist);
            HS_EXPECT_EQ(cached.raw_dist, ordinary.raw_dist);
            HS_EXPECT_EQ(cached.size, ordinary.size);
            face.distance<true>(point, ordinary);
            prepared.distance<true>(face, point, cached);
            HS_EXPECT_EQ(cached.dist, ordinary.dist);
            HS_EXPECT_EQ(cached.raw_dist, ordinary.raw_dist);
            HS_EXPECT_EQ(cached.size, ordinary.size);
            HS_EXPECT_EQ(cached.t, ordinary.t);
            HS_EXPECT_EQ(cached.aux, ordinary.aux);
            all_finite &= ordinary.dist != SDF::FAR_SENTINEL;
            all_culled &= ordinary.dist == SDF::FAR_SENTINEL;
          }
          if (prepared.block_allowed) {
            HS_EXPECT_TRUE(all_finite || all_culled);
            ++certified_rows;
          }
          if (!all_finite && !all_culled)
            ++mixed_rows;
        }
      }
    }
  }
  HS_EXPECT_GT(certified_rows, 0);
  HS_EXPECT_GT(mixed_rows, 0);
}

/** @brief Convex vertex fringes survive pole-block settling through CSG. */
inline void test_convex_face_pole_fringe_matches_undecimated() {
  constexpr int W = 96, H = 144;
  const ScopedPoleLod scoped_lod(0.0f);
  const auto basis = math::make_basis(
      math::Quaternion(), math::Vector(sinf(.225f), cosf(.225f), 0.0f));
  math::Vector vertices[3], far_vertices[3];
  const uint16_t INDICES[3] = {0, 1, 2};
  build_projected_triangle(basis, .08f, 1.0f, 5.0f / 24.0f, vertices);
  for (int i = 0; i < 3; ++i)
    far_vertices[i] = -vertices[i];
  StubEffect effect(W, H);
  Canvas canvas(effect);
  SDF::FaceScratchBuffer scratch, far_scratch;
  const SDF::PreparedFace face(vertices, INDICES, scratch,
                               math::LatitudeGeometry(H), H, nullptr, nullptr,
                               math::TWO_PI_F / W);
  const SDF::PreparedFace far(far_vertices, INDICES, far_scratch,
                              math::LatitudeGeometry(H), H, nullptr, nullptr,
                              math::TWO_PI_F / W);
  HS_EXPECT_TRUE(face.is_convex());
  HS_EXPECT_TRUE(far.is_convex());
  const auto triangle_distance = [&](int x, int y) {
    const auto p = math::pixel_to_vector<W, H>(x, y);
    const double inv = 1.0 / math::dot(p, basis.v);
    const double px = math::dot(p, basis.u) * inv;
    const double py = math::dot(p, basis.w) * inv;
    std::array<OraclePoint2D, 3> polygon;
    for (int i = 0; i < 3; ++i) {
      const double d = math::dot(vertices[i], basis.v);
      polygon[i] = {math::dot(vertices[i], basis.u) / d,
                    math::dot(vertices[i], basis.w) / d};
    }
    return polygon_distance_oracle(polygon, {px, py});
  };
  constexpr float PIXEL_WIDTH = math::TWO_PI_F / W;
  const math::LatitudeGeometry geometry(H);
  constexpr int COL = 91;
  const int dark_row = static_cast<int>(
      roundf(geometry.phi_to_row(17.0f * math::PI_F / (H - 1))));
  const int fringe_row = static_cast<int>(
      roundf(geometry.phi_to_row(14.0f * math::PI_F / (H - 1))));
  HS_EXPECT_GT(triangle_distance(COL, dark_row), PIXEL_WIDTH);
  HS_EXPECT_GT(triangle_distance(COL, fringe_row), 0.0);
  HS_EXPECT_LT(triangle_distance(COL, fringe_row), PIXEL_WIDTH);
  const SDF::Union<SDF::PreparedFace, SDF::PreparedFace> combined{face, far};
  const SDF::Intersection<SDF::PreparedFace, SDF::PreparedFace> intersection{
      face, face};
  const SDF::Subtract<SDF::PreparedFace, SDF::PreparedFace> carved{face, far};
  const SDF::Union<decltype(intersection), SDF::PreparedFace> nested{
      intersection, far};
  const auto check = [&](const auto &shape) {
    const Color4 color(Pixel(60000, 45000, 30000), 1.0f);
    const auto draw = [&](CoverageCapture<W, H> &sink, bool solid) {
      if (solid)
        Scan::rasterize_solid<W, H>(sink, canvas, shape, color);
      else
        Scan::rasterize<W, H, false>(
            sink, canvas, shape, [&](const math::Vector &, Fragment &fragment) {
              fragment.color = color;
            });
    };
    for (bool solid : {false, true}) {
      CoverageCapture<W, H> plain;
      Render::pole_lod_aggressiveness = 0.0f;
      draw(plain, solid);
      HS_EXPECT_EQ(plain.alpha[dark_row * W + COL], 0.0f);
      HS_EXPECT_GT(plain.alpha[fringe_row * W + COL], .003f);
      for (float lod : {1.0f, 4.0f}) {
        CoverageCapture<W, H> decimated;
        Render::pole_lod_aggressiveness = lod;
        draw(decimated, solid);
        for (int i = 0; i < W * H; ++i)
          HS_EXPECT_NEAR(decimated.alpha[i], plain.alpha[i], 1e-6f);
      }
    }
  };
  check(face);
  check(combined);
  check(intersection);
  check(carved);
  check(nested);
}

/** @brief Culled face probes lie outside the static report margin. */
inline void test_face_cull_sentinel_respects_static_margin() {
  constexpr int H = 144;
  const auto basis = math::make_basis(
      math::Quaternion(), math::Vector(.3f, .8f, -.4f).normalized());
  for (const float radius : {.03f, .3f, 1.2f}) {
    for (const float squish : {.05f, 1.0f}) {
      math::Vector vertices[3];
      const uint16_t INDICES[3] = {0, 1, 2};
      build_projected_triangle(basis, radius, squish, 0.0f, vertices);
      SDF::FaceScratchBuffer scratch;
      const SDF::PreparedFace face(vertices, INDICES, scratch,
                                   math::LatitudeGeometry(H), H, nullptr,
                                   nullptr, SDF::BOUNDS_MARGIN);
      std::array<OraclePoint2D, 3> polygon;
      for (int i = 0; i < 3; ++i)
        polygon[i] = {PreparedFaceTestAccess::poly_2d(face)[i].x,
                      PreparedFaceTestAccess::poly_2d(face)[i].y};
      SDF::DistanceResult report;
      face.distance<false>(face.centroid(), report);
      HS_EXPECT_LT(report.dist, 0.0f);
      const float plane_radius = PreparedFaceTestAccess::max_dist(face) + 1e-4f;
      for (int i = 0; i < 32; ++i) {
        const float angle = math::TWO_PI_F * i / 32;
        const OraclePoint2D query{plane_radius * cosf(angle),
                                  plane_radius * sinf(angle)};
        const auto direction =
            (face.centroid() + face.tangent_u() * float(query.x) +
             face.tangent_w() * float(query.y))
                .normalized();
        face.distance<false>(direction, report);
        HS_EXPECT_EQ(report.dist, SDF::FAR_SENTINEL);
        const double exact = polygon_distance_oracle(polygon, query);
        HS_EXPECT_GE(exact, double(SDF::BOUNDS_MARGIN_WIDE));
        HS_EXPECT_GE(std::atan(exact),
                     double(SDF::reject_margin<SDF::PreparedFace>));
      }
    }
  }
}

} // namespace hs_test::scan_tests
