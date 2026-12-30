/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Knotwork sector grid, scan and fold tests. */

#include "tests/shader_chain/knotwork_geometry.h"
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <memory>

namespace hs_test::shader_chain_tests {

/** @return A six-port rope for sampling the grid and full scan. */
inline Pattern::SphereKnotwork::Params knotwork_rope_params() {
  using namespace Pattern;
  SphereKnotwork::Params probe;
  probe.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  probe.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  return probe;
}

/** @return A spiral with overlapping legs at a fold. */
inline Pattern::SphereKnotwork::Params knotwork_fold_params() {
  using namespace Pattern;
  SphereKnotwork::Params probe;
  probe.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_CUBOCTAHEDRON);
  probe.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  probe.curve = static_cast<uint8_t>(KnotworkCurve::SPIRAL);
  probe.motif = static_cast<uint8_t>(KnotworkMotif::TRISKELE);
  probe.weave = 0.0f;
  probe.line_thickness = 0.10944444f;
  probe.line_softness = 1.0f;
  return probe;
}

/** @brief Grid and full scan of one knotwork recipe. */
struct KnotworkGridProbe {
  /// Spherical knotwork sampler.
  using Model = Pattern::SphereKnotwork;
  /// Backing store for face weaves.
  Pattern::knotwork_detail::FaceWeaveCache weaves{};
  /// Backing store for solid geometry.
  Pattern::knotwork_detail::PolygonSolidCache solids{};
  /// Sector lookup tables for accelerated sampling.
  Pattern::knotwork_detail::SectorGridCache grids{};
  /// Loop metric storage shared by both views.
  Model::MetricSlots<1> cache;
  /// Prepared view with sector lookup.
  Model::Prepared grid;
  /// Equivalent view with exhaustive leg search.
  Model::Prepared scan;
  /// Distances along weave loops.
  const Model::Metrics &metrics;

  /** @brief Prepares matching accelerated and exhaustive views.
   * @param params Knotwork recipe. */
  explicit KnotworkGridProbe(const Model::Params &params)
      : grid(Model::prepare(params, weaves, solids, &grids)), scan(grid),
        metrics(cache.prepare(grid)) {
    HS_EXPECT_TRUE(grid.grids.front() && grid.grids.front()->grid_valid);
    scan.grids = {};
  }

  /** @brief Shades a sample by its loop phase.
   * @param t Phase along the loop.
   * @return Unmodified phase. */
  static float phase(float, float t, float, float, float) { return t; }
};

/** @brief Grid and scan agree under phase shading. */
inline void test_shader_chain_knotwork_grid_matches_scan() {
  using namespace Pattern;
  const auto probe =
      std::make_unique<KnotworkGridProbe>(knotwork_rope_params());
  for (int i = 0; i < 1024; ++i) {
    const auto dir = SphereDirection::admit(math::fib_spiral(1024, 0.37f, i));
    const auto a = SphereKnotwork::sample(dir, probe->grid, probe->metrics,
                                          KnotworkGridProbe::phase);
    const auto b = SphereKnotwork::sample(dir, probe->scan, probe->metrics,
                                          KnotworkGridProbe::phase);
    HS_EXPECT_NEAR(a.coverage, b.coverage, 1e-4f);
    if (a.coverage > 1e-4f)
      HS_EXPECT_LT(math::shortest_distance(a.value, b.value, 1.0f), 1e-4f);
  }
}

/** @brief Loop metrics leave unshaded scan samples unchanged. */
inline void test_shader_chain_knotwork_plain_scan_metrics() {
  using namespace Pattern;
  const auto slow = SphereKnotwork::prepare(knotwork_rope_params());
  auto cache = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  const auto &distances = cache->prepare(slow);
  for (int i = 0; i < 1024; ++i) {
    const auto dir = SphereDirection::admit(math::fib_spiral(1024, 0.37f, i));
    const auto plain = SphereKnotwork::sample(dir, slow);
    for (const auto sample :
         {SphereKnotwork::sample(dir, slow, distances, nullptr),
          SphereKnotwork::sample(dir, slow, &distances, nullptr)}) {
      HS_EXPECT_EQ(sample.value, plain.value);
      HS_EXPECT_EQ(sample.coverage, plain.coverage);
      HS_EXPECT_EQ(sample.under_value, plain.under_value);
      HS_EXPECT_EQ(sample.under_coverage, plain.under_coverage);
    }
  }
}

/** @brief The closest leg takes the top layer across a spiral fold. */
inline void test_shader_chain_knotwork_fold_layers() {
  using namespace Pattern;
  const auto probe =
      std::make_unique<KnotworkGridProbe>(knotwork_fold_params());
  std::array<float, 2> fold_phases{};
  for (float delta : {-0.00012f, 0.00012f}) {
    const auto ray =
        SphereDirection::from({0.190667f + delta, 0.946f + delta, 1.0f});
    for (const auto *view : {&probe->grid, &probe->scan}) {
      const auto hit = SphereKnotwork::sample(ray, *view, probe->metrics,
                                              KnotworkGridProbe::phase);
      HS_EXPECT_GT(hit.coverage, 0.98f);
      HS_EXPECT_GT(hit.under_coverage, 0.98f);
      HS_EXPECT_NEAR(hit.top_z_blend, 0.0f, 1e-5f);
      if (delta < 0.0f && view == &probe->grid)
        fold_phases = {hit.value, hit.under_value};
      HS_EXPECT_GT(fabsf(hit.value - hit.under_value), 0.05f);
      HS_EXPECT_NEAR(hit.value, fold_phases[delta > 0.0f], 0.002f);
      HS_EXPECT_NEAR(hit.under_value, fold_phases[delta < 0.0f], 0.002f);
      HS_EXPECT_EQ(SphereKnotwork::sample(ray, *view).under_coverage, 0.0f);
    }
  }
}

/** @brief The two legs of a fold cover their shared cap once. */
inline void test_shader_chain_knotwork_fold_cap() {
  using namespace Pattern;
  const auto probe =
      std::make_unique<KnotworkGridProbe>(knotwork_fold_params());
  const auto tip = SphereDirection::from({0.902f, 0.758f, 1.0f});
  for (const auto *view : {&probe->grid, &probe->scan}) {
    const auto plain = SphereKnotwork::sample(tip, *view);
    const auto shaded = SphereKnotwork::sample(tip, *view, probe->metrics,
                                               KnotworkGridProbe::phase);
    HS_EXPECT_GT(plain.coverage, 0.0f);
    HS_EXPECT_LT(plain.coverage, 1.0f);
    HS_EXPECT_NEAR(shaded.coverage +
                       (1.0f - shaded.coverage) * shaded.under_coverage,
                   plain.coverage, 0.01f);
  }
}

/** @brief A neighboring arc updates only its continuation leg at an exit. */
inline void test_shader_chain_knotwork_folded_exit_join() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = SphereKnotwork;
  Model::Params p;
  p.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_DODECAHEDRON);
  p.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  p.curve = static_cast<uint8_t>(KnotworkCurve::SPIRAL);
  p.motif = static_cast<uint8_t>(KnotworkMotif::TRISKELE);
  p.weave = 1.0f / 9.0f;
  p.line_thickness = 0.25f;
  p.line_softness = 1.0f;
  const auto prepared = Model::prepare(p);
  const auto &table = *prepared.table;
  auto cache = std::make_unique<Model::MetricCache>();
  const auto &metrics = cache->prepare(prepared);

  int checked = 0;
  for (uint8_t f = 0; f < table.face_count; ++f) {
    const auto &face = table.faces[f];
    if (face.sides != 10)
      continue;
    const auto &weave = *prepared.weaves[prepared.face_weave[f]];
    const auto &line = weave.canonical[0];
    const unsigned folds = weave.folds(0);
    HS_EXPECT_TRUE(std::has_single_bit(folds));
    HS_EXPECT_EQ(weave.shape.skip_for(0), 0);
    if (!std::has_single_bit(folds))
      continue;
    const int fold = std::countr_zero(folds);
    const auto twin = table.twins[table.face_he_offset[f]];
    const auto &other_face = table.faces[twin.face];
    const auto &other = *prepared.weaves[prepared.face_weave[twin.face]];
    const auto &poly = knotwork_polygon(table, face.sides);
    const auto &poly_other = knotwork_polygon(table, other_face.sides);
    FaceWeave::Lines other_lines{};
    other.fill_centerlines(poly_other, other_lines);
    const auto &neighbor_start = other_lines[twin.edge];
    const int neighbor_side = knotwork_entry_side(other.shape, twin.edge, 0);
    const auto &neighbor_end = other_lines[neighbor_side];

    for (int step = 30; step <= 70; ++step) {
      const float t = step * 0.01f;
      const auto a = poly.vertices[0];
      const auto b = poly.vertices[1];
      const auto ray =
          knotwork_face_ray(face, {(a.x + (b.x - a.x) * t) * 0.9999f,
                                   (a.y + (b.y - a.y) * t) * 0.9999f});
      const auto project = [&](const PolygonFaceFrame &frame) {
        const int k = frame.sides - MIN_POLYGON_SIDES;
        return math::Vector{
            math::dot(ray.value(), frame.ex) * table.side_edge_len[k],
            math::dot(ray.value(), frame.ey) * table.side_edge_len[k],
            math::dot(ray.value(), frame.selector) * table.side_height[k]};
      };
      const auto local = project(face);
      const auto other_local = project(other_face);
      const auto first = dist_polyline_sphere(
          local, line, weave.shape.depth, nullptr, &weave.bends[0], 0, fold);
      const auto last = dist_polyline_sphere(local, line, weave.shape.depth,
                                             nullptr, &weave.bends[0], fold);
      const auto joined_first = dist_polyline_sphere(
          other_local, neighbor_end, other.shape.depth, nullptr,
          &other.bends[0], neighbor_end.segments - 1);
      const auto joined_last =
          dist_polyline_sphere(other_local, neighbor_start, other.shape.depth,
                               nullptr, &other.bends[0], 0, 1);
      if (first.dist >= prepared.shadow_limit ||
          joined_last.dist + 1.0e-4f >= last.dist ||
          joined_last.dist >= prepared.shadow_limit || joined_last.t <= 0.0f)
        continue;
      const float expected_first = joined_first.t < 1.0f
                                       ? fminf(first.dist, joined_first.dist)
                                       : first.dist;
      Model::NearStrand near[Model::MAX_NEAR] = {
          {first.dist, first.t, weave.sample_z(0, first.t), 0, 0, 0, true},
          {last.dist, last.t, weave.sample_z(0, last.t), 0, 0, 0, true}};
      Model::Strand attributes[Model::MAX_NEAR]{};
      float min_dist = fminf(first.dist, last.dist);
      int count = 2;
      Model::sample_cross_edge_join(ray.value(), f, 0, weave, prepared, near,
                                    count, min_dist, attributes, &metrics);
      HS_EXPECT_EQ(count, 2);
      HS_EXPECT_NEAR(near[0].dist, expected_first, 2.0e-5f);
      HS_EXPECT_NEAR(near[1].dist, joined_last.dist, 2.0e-5f);
      ++checked;
    }
  }
  HS_EXPECT_GT(checked, 0);
}

} // namespace hs_test::shader_chain_tests
