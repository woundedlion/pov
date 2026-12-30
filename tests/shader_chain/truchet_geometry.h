/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file
 * @brief Spherical Truchet geometry tests.
 */

#include "core/pattern/polyhedron_quad_grid.h"
#include "tests/shader_chain/spherical_sources.h"
#include "tests/shader_chain_fixture.h"
#include <array>
#include <string_view>

namespace hs_test::shader_chain_tests {

/** @brief Inverts a quad homography to an outward unit ray.
 * @param quad Face homography.
 * @param u,v Unit square coordinates.
 * @return Unit direction on the sphere. */
inline math::Vector quad_face_ray(const Pattern::QuadFaceHomography &quad,
                                  float u, float v) {
  auto ray = math::cross(quad.hu - quad.hw * u, quad.hv - quad.hw * v);
  if (math::dot(ray, quad.hw) < 0.0f)
    ray = ray * -1.0f;
  return ray.normalized();
}

/** @brief Seeded Truchet ribbons for spherical sampling.
 * @return Ribbon parameters on a four-cell grid. */
inline In::Op::SampleSphericalTruchet::Params truchet_ribbon_params() {
  In::Op::SampleSphericalTruchet::Params params{};
  params.output = static_cast<uint8_t>(Pattern::SphereTruchetOutput::RIBBONS);
  params.density = 4.0f;
  params.weave = 0.5f;
  params.seed = 17.0f;
  params.line_thickness = 0.12f;
  params.line_softness = 0.04f;
  return params;
}

/** @brief Typed and runtime Truchet agree for each output and ignore gated fields. */
inline void test_shader_chain_spherical_truchet_policy() {
  using Model = In::Op::SampleSphericalTruchet;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  typename Fixture::Frame frame{};
  auto &params = frame.params.template get<"source">();
  params = truchet_ribbon_params();
  params.line_softness = 1.0f;
  constexpr auto OP = In::make_operator_descriptor<Model>();
  for (uint8_t output = 0; output < std::size(Model::Params::OUTPUT_IDS);
       ++output) {
    params.output = output;
    const auto prepared = Model::prepare({}, params, {});
    const auto typed = Fixture::Stage::template prepare<Binding>(frame);
    for (const auto &view : sweep_views()) {
      const PB::SphereSample input{view, 0.25f};
      const auto actual = Model::run(input, {}, params, prepared);
      const auto composed =
          Fixture::Stage::template run<Binding>(input, frame, typed);
      HS_EXPECT_TRUE(layered_field_identical(actual, composed));
      HS_EXPECT_TRUE(actual.value >= 0.0f && actual.value <= 1.0f);
      HS_EXPECT_TRUE(actual.coverage >= 0.0f && actual.coverage <= 1.0f);
      if (output == static_cast<uint8_t>(Pattern::SphereTruchetOutput::REGIONS))
        HS_EXPECT_EQ(actual.coverage, 1.0f);
      HS_EXPECT_EQ(actual.path_length, 0.25f);
    }
    for (uint16_t i = 0; i < OP.schema_count; ++i) {
      const auto &field = OP.schema[i];
      if (!field.gated_by || std::string_view(field.gated_by) != "output" ||
          (field.gate_values & (1U << output)))
        continue;
      HS_CONTEXT(field.id);
      auto changed = params;
      PB::store_field_value(field, OP.runtime.param_address(&changed, i),
                            field.topology ? field.enum_count - 1 : field.max);
      const auto variant = Model::prepare({}, changed, {});
      for (const auto &view : sweep_views()) {
        const PB::SphereSample input{view, 0.25f};
        HS_EXPECT_TRUE(
            layered_field_identical(Model::run(input, {}, params, prepared),
                                    Model::run(input, {}, changed, variant)));
      }
    }
  }
}

/** @brief Truchet ribbon coverage is continuous across cube edges. */
inline void test_shader_chain_spherical_truchet_edges() {
  using Model = In::Op::SampleSphericalTruchet;
  const auto params = truchet_ribbon_params();
  const auto prepared = Model::prepare({}, params, {});
  const float EPS = 5.0e-4f;
  std::array<float, 15> samples;
  for (int k = -7; k <= 7; ++k)
    samples[k + 7] = static_cast<float>(k) * 0.12f;
  for_each_cube_edge_straddle(EPS, samples, [&](const auto &a, const auto &b) {
    const auto ra = Model::run({a, 0.0f}, {}, params, prepared);
    const auto rb = Model::run({b, 0.0f}, {}, params, prepared);
    HS_EXPECT_NEAR(ra.coverage, rb.coverage, 0.06f);
  });
}

/** @brief A solid Truchet stroke softens inside the authored radius. */
inline void test_shader_chain_spherical_truchet_profile() {
  for (float radius : {0.0625f, 0.125f}) {
    auto stroke_params = truchet_ribbon_params();
    stroke_params.line_thickness = radius;
    stroke_params.profile =
        static_cast<uint8_t>(Pattern::KnotworkProfile::SOLID);
    const auto coverage = [&](float softness, float distance) {
      stroke_params.line_softness = softness;
      const Pattern::SphereTruchet::Prepared stroke(stroke_params);
      return Pattern::ribbon::coverage(stroke.inner, stroke.outer,
                                       distance * radius);
    };
    HS_EXPECT_EQ(coverage(0.0f, 0.99f), 1.0f);
    HS_EXPECT_EQ(coverage(0.0f, 1.0f), 0.0f);
    HS_EXPECT_EQ(coverage(0.5f, 0.50f), 1.0f);
    HS_EXPECT_EQ(coverage(0.5f, 0.75f), 0.5f);
    HS_EXPECT_EQ(coverage(1.0f, 0.0f), 1.0f);
    HS_EXPECT_EQ(coverage(1.0f, 0.75f), 0.103515625f);
    HS_EXPECT_EQ(coverage(1.0f, 1.0f), 0.0f);
  }
}

/** @brief A Truchet crossing covers the cell edge and leaves a gap at the corner. */
inline void test_shader_chain_spherical_truchet_crossing() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.weave = 1.0f;
  params.line_thickness = 0.14f;
  const auto weave_prepared = Model::prepare({}, params, {});
  const auto edge_mid =
      Model::run({math::Vector(1.0f, 0.199f, 0.0f).normalized(), 0.0f}, {},
                 params, weave_prepared);
  HS_EXPECT_GT(edge_mid.coverage, 0.9f);
  const auto corner_gap =
      Model::run({math::Vector(1.0f, 0.02f, 0.02f).normalized(), 0.0f}, {},
                 params, weave_prepared);
  HS_EXPECT_EQ(corner_gap.coverage, 0.0f);
  params.line_softness = 1.0f;
  const auto soft_prepared = Model::prepare({}, params, {});
  const auto soft_corner =
      Model::run({math::Vector(1.0f, 0.02f, 0.02f).normalized(), 0.0f}, {},
                 params, soft_prepared);
  HS_EXPECT_EQ(soft_corner.coverage, 0.0f);
}

/** @brief Truchet crossings preserve the underlay and trim the ribbon border. */
inline void test_shader_chain_spherical_truchet_border() {
  using Model = In::Op::SampleSphericalTruchet;
  using Fixture = SphericalSourceFrame<Model::Params>;
  using Binding = Fixture::Binding;
  typename Fixture::Frame frame{};
  auto &params = frame.params.template get<"source">();
  params = truchet_ribbon_params();
  params.weave = 1.0f;
  params.line_thickness = 0.14f;
  params.density = 1.0f;
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::RANDOM);
  params.line_softness = 0.04f / params.line_thickness;
  const float edge = tanf(0.125f * math::PI_F * 0.5f);
  const PB::SphereSample taps[] = {
      {math::Vector(1.0f, edge, 0.0f).normalized(), 0.0f},
      {math::Vector(1.0f, 0.0f, edge).normalized(), 0.0f}};
  const auto crossing = Model::prepare({}, params, {});
  const auto typed = Fixture::Stage::template prepare<Binding>(frame);
  bool overlap = false;
  for (const auto &tap : taps) {
    const auto hit = Model::run(tap, {}, params, crossing);
    HS_EXPECT_TRUE(layered_field_identical(
        hit, Fixture::Stage::template run<Binding>(tap, frame, typed)));
    if (hit.has_underlay()) {
      HS_EXPECT_GT(hit.coverage, 0.0f);
      HS_EXPECT_LE(hit.coverage, 1.0f);
      const auto strands = Pattern::SphereTruchet::sample(
          Pattern::SphereDirection::admit(tap.dir), crossing,
          [](float, const Pattern::SphereTruchet::Registers &registers) {
            return registers.v3;
          });
      HS_EXPECT_GT(strands.under_coverage, 0.0f);
      HS_EXPECT_NE(strands.value, strands.under_value);
      overlap |= hit.coverage < 1.0f;
    }
  }
  HS_EXPECT_TRUE(overlap);
  params.profile = static_cast<uint8_t>(Pattern::KnotworkProfile::CARVED);
  const float r = tanf(0.8f * params.line_thickness * math::PI_F * 0.5f);
  const PB::SphereSample flank{math::Vector(1.0f, r, r).normalized(), 0.0f};
  params.border = 0.0f;
  const auto plain =
      Model::run(flank, {}, params, Model::prepare({}, params, {}));
  HS_EXPECT_GT(plain.coverage, 0.0f);
  HS_EXPECT_LT(plain.value, 0.5f);
  params.border = 0.5f;
  const auto bordered = Model::prepare({}, params, {});
  const auto trimmed =
      Model::run({math::Vector(1.0f, 0.0f, 0.0f), 0.0f}, {}, params, bordered);
  HS_EXPECT_NEAR(trimmed.value, 1.0f, 1.0e-5f);
  const auto border = Model::run(flank, {}, params, bordered);
  HS_EXPECT_EQ(border.coverage, plain.coverage);
  HS_EXPECT_GT(border.value, 0.5f);
}

/** @brief Truchet samples stay bounded on each quadrilateral solid. */
inline void test_shader_chain_spherical_truchet_solids() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.density = 2.0f;
  for (uint8_t solid = 0; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("quad_solid", static_cast<int>(solid));
    params.solid = solid;
    const auto solid_prep = Model::prepare({}, params, {});
    expect_bounded_with_gaps<Model>(params, solid_prep, 256, 0.5f);
  }
}

/** @brief Ribbon registers scale arc length and strand number to the solid's grid. */
inline void test_shader_chain_truchet_ribbon_registers() {
  using Model = In::Op::SampleSphericalTruchet;
  constexpr int FACES[] = {6, 12, 12, 24, 30, 60};
  static_assert(std::size(FACES) == std::size(Pattern::QUAD_GRID_SOLID_IDS));
  auto params = truchet_ribbon_params();
  std::vector<Fragment> hits;
  for (uint8_t solid = 0; solid < std::size(FACES); ++solid) {
    HS_CONTEXT(Pattern::QUAD_GRID_SOLID_IDS[solid]);
    params.solid = solid;
    for (int n : {3, 4}) {
      HS_CONTEXT("density", n);
      params.density = static_cast<float>(n);
      const int cells = FACES[solid] * n * n;
      const float tile = sqrtf(4.0f * math::PI_F / static_cast<float>(cells));
      for (float weave : {0.0f, 1.0f}) {
        HS_CONTEXT("weave", static_cast<int>(weave));
        params.weave = weave;
        const auto prepared = Model::prepare({}, params, {});
        const float length = weave == 1.0f ? tile : tile * math::PI_F / 4.0f;
        hits.clear();
        for (int i = 0; i < 256; ++i)
          run_fragments<Model>({math::fib_spiral(256, 0.37f, i), 0.0f}, {},
                               params, prepared, true, hits);
        HS_EXPECT_GT(hits.size(), 0u);
        for (const auto &hit : hits) {
          HS_EXPECT_NEAR(hit.v1, hit.v0 * length, 1e-6f);
          HS_EXPECT_NEAR(hit.v3 * (2 * cells - 1), floorf(hit.v2), 2e-4f);
        }
      }
    }
  }
}

/** @brief Truchet crossings follow the style order and preserve face symmetries. */
inline void test_shader_chain_spherical_truchet_symmetry() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.solid = static_cast<uint8_t>(Pattern::QuadGridSolid::CUBE);
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::SYMMETRIC);
  constexpr int DENSITY = 4;
  constexpr float TOLERANCE = 1.0e-4f;
  params.density = DENSITY;
  params.line_softness = 1.0f;
  for (uint8_t style = 0; style < std::size(Model::Params::STYLE_IDS);
       ++style) {
    HS_CONTEXT("truchet_style", static_cast<int>(style));
    params.style = style;
    using Style = Pattern::SphereTruchetStyle;
    const auto pattern = static_cast<Style>(style);
    const auto leads = [pattern](int row, int column) {
      if (pattern == Style::DIAGONAL_BRAIDS)
        return row == column || row + column == DENSITY - 1;
      const bool border = row == 0 || row == DENSITY - 1 || column == 0 ||
                          column == DENSITY - 1;
      return pattern == Style::FRAMED_MEDALLIONS ? border : !border;
    };
    bool saw_arc = false, saw_crossing = false, saw_leading_set = false;
    for (int step = 1; step < 8; ++step) {
      HS_CONTEXT("weave eighths", step);
      params.weave = step / 8.0f;
      bool all_leading = true, any_trailing = false;
      const auto sym_prep = Model::prepare({}, params, {});
      const auto sample = [&](float x, float y, float z) {
        return Model::run({math::Vector(x, y, z).normalized(), 0.0f}, {},
                          params, sym_prep);
      };
      for (int row = 0; row < DENSITY; ++row) {
        for (int column = 0; column < DENSITY; ++column) {
          HS_CONTEXT("cell", column, row);
          for (const float v : {0.25f, 0.5f, 0.75f}) {
            for (const float u : {0.25f, 0.5f, 0.75f}) {
              const float y = cube_face_ratio((row + v) / DENSITY);
              const float z = cube_face_ratio((column + u) / DENSITY);
              const auto first = sample(1.0f, y, z);
              if (u == 0.5f && v == 0.5f) {
                saw_arc |= first.coverage == 0.0f;
                const bool crossing = first.coverage > 0.9f;
                saw_crossing |= crossing;
                if (pattern != Style::SEEDED) {
                  if (leads(row, column))
                    all_leading &= crossing;
                  else
                    any_trailing |= crossing;
                }
              }
              for (const auto &other :
                   {sample(1.0f, -z, y), sample(1.0f, -y, -z),
                    sample(1.0f, z, -y), sample(-1.0f, y, -z)}) {
                HS_EXPECT_NEAR(first.coverage, other.coverage, TOLERANCE);
                HS_EXPECT_NEAR(first.value, other.value, TOLERANCE);
                HS_EXPECT_NEAR(first.under_coverage(), other.under_coverage(),
                               TOLERANCE);
                HS_EXPECT_NEAR(first.under_value(), other.under_value(),
                               TOLERANCE);
              }
            }
          }
        }
      }
      if (pattern != Style::SEEDED) {
        HS_EXPECT_TRUE(all_leading || !any_trailing);
        saw_leading_set |= all_leading && !any_trailing;
      }
    }
    if (pattern != Style::SEEDED)
      HS_EXPECT_TRUE(saw_leading_set);
    HS_EXPECT_TRUE(saw_arc);
    HS_EXPECT_TRUE(saw_crossing);
  }
}

/** @brief Seeded Truchet preserves face symmetry across seeds. */
inline void test_shader_chain_spherical_truchet_seed_symmetry() {
  using Model = In::Op::SampleSphericalTruchet;
  auto params = truchet_ribbon_params();
  params.solid = static_cast<uint8_t>(Pattern::QuadGridSolid::CUBE);
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::SYMMETRIC);
  params.style = static_cast<uint8_t>(Pattern::SphereTruchetStyle::SEEDED);
  params.density = 3.0f;
  bool saw_arc = false, saw_crossing = false;
  for (const float weave : {0.0f, 0.5f}) {
    HS_CONTEXT("weave percent", static_cast<int>(100.0f * weave));
    params.weave = weave;
    for (int seed = 0; seed < 16; ++seed) {
      HS_CONTEXT("truchet_seed", seed);
      params.seed = static_cast<float>(seed);
      const auto sym_prep = Model::prepare({}, params, {});
      const auto coverage_at = [&](float y, float z) {
        return Model::run({math::Vector(1.0f, y, z).normalized(), 0.0f}, {},
                          params, sym_prep)
            .coverage;
      };
      const float first = coverage_at(0.05f, 0.6f);
      HS_EXPECT_NEAR(first, coverage_at(-0.6f, 0.05f), 1.0e-5f);
      HS_EXPECT_NEAR(first, coverage_at(-0.05f, -0.6f), 1.0e-5f);
      HS_EXPECT_NEAR(first, coverage_at(0.6f, -0.05f), 1.0e-5f);
      if (weave > 0.0f) {
        saw_arc |= first < 0.1f;
        saw_crossing |= first > 0.9f;
      }
    }
  }
  HS_EXPECT_TRUE(saw_arc);
  HS_EXPECT_TRUE(saw_crossing);
}

/** @brief Random Truchet crossings track weave independently of arc orientation. */
inline void test_truchet_random_weave() {
  using Pattern::SphereTruchet;
  constexpr int DENSITY = 16;
  constexpr int CELLS = 6 * DENSITY * DENSITY;
  SphereTruchet::Params params;
  params.density = DENSITY;
  params.line_thickness = 0.12f;
  params.symmetry =
      static_cast<uint8_t>(Pattern::SphereTruchetSymmetry::RANDOM);
  for (float weave : {0.25f, 0.5f, 0.75f}) {
    HS_CONTEXT("weave percent", static_cast<int>(100 * weave));
    params.weave = weave;
    const auto prepared = SphereTruchet::prepare(params);
    int crossings = 0, unflipped = 0;
    for (int face = 0; face < 6; ++face) {
      const auto lit = [&](float x, float y) {
        const auto ray = math::cube_face_point(
            face, cube_face_ratio(x / DENSITY), cube_face_ratio(y / DENSITY));
        return SphereTruchet::sample(Pattern::SphereDirection::from(ray),
                                     prepared)
                   .coverage > 0.5f;
      };
      for (int y = 0; y < DENSITY; ++y) {
        for (int x = 0; x < DENSITY; ++x) {
          if (lit(x + 0.5f, y + 0.5f))
            ++crossings;
          else if (weave == 0.5f && lit(x + 0.3536f, y + 0.3536f))
            ++unflipped;
        }
      }
    }
    HS_EXPECT_NEAR(float(crossings) / CELLS, weave, 0.05f);
    if (weave == 0.5f && crossings < CELLS)
      HS_EXPECT_NEAR(float(unflipped) / (CELLS - crossings), 0.5f, 0.1f);
  }
}

/** @brief A Truchet shadow retains the border value beyond a hard edge. */
inline void test_truchet_shadow_border() {
  using Pattern::SphereTruchet;
  SphereTruchet::Params params;
  params.density = 1.0f;
  params.weave = 1.0f;
  params.line_softness = 0.0f;
  params.border = 0.5f;
  const auto prepared = SphereTruchet::prepare(params);
  const auto tap = [&](float radius) {
    const float v = tanf(radius * params.line_thickness * math::PI_F * 0.5f);
    return Pattern::SphereDirection::from(math::cube_face_point(0, 0.0f, v));
  };
  const auto inside = SphereTruchet::sample(tap(0.99f), prepared);
  const auto outside = SphereTruchet::sample(tap(1.01f), prepared);
  HS_EXPECT_EQ(inside.coverage, 1.0f);
  HS_EXPECT_NEAR(inside.value, 0.04f, 1.0e-6f);
  HS_EXPECT_EQ(outside.coverage, 0.0f);
  HS_EXPECT_EQ(outside.under_coverage, 1.0f);
  HS_EXPECT_LT(outside.under_transmission, 1.0f);
  HS_EXPECT_NEAR(outside.value, inside.value, 1.0e-6f);
  const auto shaded = SphereTruchet::sample(
      tap(1.01f), prepared, [](float value, const SphereTruchet::Registers &) {
        return 1.0f - value;
      });
  HS_EXPECT_NEAR(shaded.value, 1.0f - inside.value, 1.0e-6f);
}

/** @brief Truchet regions match across cell and quad seams. */
inline void test_spherical_truchet_region_seams() {
  using Pattern::SphereTruchet;
  SphereTruchet::Params params;
  params.output = static_cast<uint8_t>(Pattern::SphereTruchetOutput::REGIONS);
  params.line_softness = 0.9f;

  for (uint8_t solid = 0; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    params.solid = solid;
    for (const int density : {3, 4}) {
      HS_CONTEXT("density", density);
      params.density = static_cast<float>(density);
      for (const float weave : {0.0f, 0.5f, 1.0f}) {
        HS_CONTEXT("weave percent", static_cast<int>(weave * 100.0f));
        params.weave = weave;
        const auto prepared = SphereTruchet::prepare(params);
        const auto point = [&](int face, float u, float v) {
          if (!prepared.table) {
            return math::cube_face_point(face, cube_face_ratio(u),
                                         cube_face_ratio(v))
                .normalized();
          }
          return quad_face_ray(prepared.table->quads[face], u, v);
        };
        const auto sample = [&](const math::Vector &ray) {
          return SphereTruchet::sample(Pattern::SphereDirection::from(ray),
                                       prepared)
              .value;
        };
        const int faces = prepared.table ? prepared.table->quad_count : 6;
        const float inv_density = 1.0f / params.density;
        constexpr float EPS = 0.0002f;
        for (int face = 0; face < faces; ++face) {
          for (int edge = 0; edge <= density; ++edge) {
            const float boundary = edge * inv_density;
            for (int cell = 0; cell < density; ++cell) {
              for (const float offset : {0.2f, 0.8f}) {
                const float along = (cell + offset) * inv_density;
                HS_EXPECT_NEAR(sample(point(face, boundary - EPS, along)),
                               sample(point(face, boundary + EPS, along)),
                               0.015f);
                HS_EXPECT_NEAR(sample(point(face, along, boundary - EPS)),
                               sample(point(face, along, boundary + EPS)),
                               0.015f);
              }
            }
          }
        }
      }
    }
  }

  params.solid = 0;
  params.weave = 1.0f;
  params.density = 4.0f;
  params.line_softness = 0.5f;
  const auto point = Pattern::SphereDirection::from(
      math::cube_face_point(0, cube_face_ratio(0.15f), cube_face_ratio(0.18f))
          .normalized());
  params.line_thickness = 0.01f;
  const float thin =
      SphereTruchet::sample(point, SphereTruchet::prepare(params)).value;
  params.line_thickness = 0.35f;
  const float thick =
      SphereTruchet::sample(point, SphereTruchet::prepare(params)).value;
  HS_EXPECT_TRUE(thin == 0.0f || thin == 1.0f);
  HS_EXPECT_GT(thick, 0.0f);
  HS_EXPECT_LT(thick, 1.0f);
}

/** @brief Checks that matching quad-edge strand centers share a sphere ray.
 * @param table Quad geometry and projective maps.
 * @param density Cells per quad edge. */
inline void
check_truchet_quad_edge_centers(const Pattern::QuadSolidTable &table,
                                int density) {
  const auto direction = [&](uint8_t face, int edge, float t) {
    const math::UnitSquarePoint uv[] = {
        {t, 0.0f}, {1.0f, t}, {1.0f - t, 1.0f}, {0.0f, 1.0f - t}};
    return quad_face_ray(table.quads[face], uv[edge].u, uv[edge].v);
  };

  int matching_edges = 0;
  for (uint8_t a = 0; a < table.quad_count; ++a) {
    for (int edge_a = 0; edge_a < 4; ++edge_a) {
      const auto start = direction(a, edge_a, 0.0f);
      const auto end = direction(a, edge_a, 1.0f);
      for (uint8_t b = a + 1u; b < table.quad_count; ++b) {
        for (int edge_b = 0; edge_b < 4; ++edge_b) {
          if ((start - direction(b, edge_b, 1.0f)).length() > 0.01f ||
              (end - direction(b, edge_b, 0.0f)).length() > 0.01f)
            continue;
          ++matching_edges;
          for (int cell = 0; cell < density; ++cell) {
            const float t =
                (static_cast<float>(cell) + 0.5f) / static_cast<float>(density);
            HS_EXPECT_LT(
                (direction(a, edge_a, t) - direction(b, edge_b, 1.0f - t))
                    .length(),
                1.0e-5f);
          }
        }
      }
    }
  }
  HS_EXPECT_EQ(matching_edges, 2 * table.quad_count);
}

/** @brief Strands align and alternate across shared quad edges at odd and even densities. */
inline void test_shader_chain_truchet_weave_across_quad_edges() {
  using Model = In::Op::SampleSphericalTruchet;
  Model::Params params{};
  params.weave = 1.0f;
  params.line_thickness = 0.14f;
  params.line_softness = 0.04f;
  const float SAMPLES[] = {0.36f};
  for (const float density : {3.0f, 4.0f}) {
    HS_CONTEXT("cube grid density", static_cast<int>(density));
    params.density = density;
    const auto prepared = Model::prepare({}, params, {});
    const auto under = [&](const math::Vector &direction) {
      const auto face = math::project_equiangular_cube_face(direction);
      const bool perpendicular_u = fabsf(face.u - 0.5f) > fabsf(face.v - 0.5f);
      const auto tap = [&](float coordinate, bool perpendicular) {
        const float offset =
            perpendicular ? (coordinate < 0.5f ? 0.45f : 0.55f) : 0.5f;
        const float cell = floorf(coordinate * density);
        return cube_face_ratio((cell + offset) / density);
      };
      const auto point =
          math::cube_face_point(face.face, tap(face.u, perpendicular_u),
                                tap(face.v, !perpendicular_u))
              .normalized();
      const auto sampled = Pattern::SphereTruchet::sample(
          Pattern::SphereDirection::admit(point), prepared,
          [](float, const Pattern::SphereTruchet::Registers &registers) {
            return registers.v0;
          });
      HS_EXPECT_GT(sampled.coverage, 0.99f);
      return fabsf(sampled.value - 0.5f) < 0.02f;
    };
    for_each_cube_edge_straddle(1.0e-4f, SAMPLES,
                                [&](const auto &a, const auto &b) {
                                  HS_EXPECT_NE(under(a), under(b));
                                });
  }
  for (uint8_t solid = 1; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("quad_weave_solid", static_cast<int>(solid));
    const auto *tbl =
        Pattern::quad_solid_table(static_cast<Pattern::QuadGridSolid>(solid));
    for (int density : {3, 4}) {
      HS_CONTEXT("quad_weave_density", density);
      check_truchet_quad_edge_centers(*tbl, density);
      int straddles = 0;
      for (int i = 0; i < 8192; ++i) {
        const math::Vector d = math::fib_spiral(8192, 0.41f, i);
        const math::Vector tangent =
            math::cross(d, fabsf(d.y) < 0.9f ? math::Vector(0.0f, 1.0f, 0.0f)
                                             : math::Vector(1.0f, 0.0f, 0.0f))
                .normalized();
        const math::Vector a = (d - tangent * 1.0e-3f).normalized();
        const math::Vector b = (d + tangent * 1.0e-3f).normalized();
        const auto ca = Pattern::project_quad_solid_grid(a, tbl, density);
        const auto cb = Pattern::project_quad_solid_grid(b, tbl, density);
        if (ca.face == cb.face)
          continue;
        // Skip near quad corners where both u and v are near 0 or 1.
        const auto fa = Pattern::project_quad_solid_face(a, tbl);
        const auto fb = Pattern::project_quad_solid_face(b, tbl);
        const bool a_on_u = fminf(fa.u, 1.0f - fa.u) < 0.02f;
        const bool a_on_v = fminf(fa.v, 1.0f - fa.v) < 0.02f;
        const bool b_on_u = fminf(fb.u, 1.0f - fb.u) < 0.02f;
        const bool b_on_v = fminf(fb.v, 1.0f - fb.v) < 0.02f;
        if (a_on_u == a_on_v || b_on_u == b_on_v)
          continue;
        // Skip oblique crossings that also straddle an interior cell boundary.
        const float a_run = a_on_u ? ca.fy : ca.fx;
        const float b_run = b_on_u ? cb.fy : cb.fx;
        if (fabsf(a_run - 0.5f) > 0.35f || fabsf(b_run - 0.5f) > 0.35f)
          continue;
        // Strand crossing the shared edge is horizontal on A iff a_on_u.
        const bool a_h_over = ((ca.cell_x + ca.cell_y + ca.parity) & 1u) == 0u;
        const bool b_h_over = ((cb.cell_x + cb.cell_y + cb.parity) & 1u) == 0u;
        const bool a_strand_over = a_on_u ? a_h_over : !a_h_over;
        const bool b_strand_over = b_on_u ? b_h_over : !b_h_over;
        HS_EXPECT_NE(a_strand_over, b_strand_over);
        ++straddles;
      }
      HS_EXPECT_GT(straddles, 5);
    }
  }
}

} // namespace hs_test::shader_chain_tests
