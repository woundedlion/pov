/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file
 * @brief Spherical Truchet geometry tests.
 */

#include "tests/shader_chain_fixture.h"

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
        const auto project = [](float cell) {
          return tanf((cell / DENSITY - 0.5f) * math::PI_F * 0.5f);
        };
        const auto ray = math::cube_face_point(face, project(x), project(y));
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
            return math::cube_face_point(face,
                                         tanf((u - 0.5f) * math::PI_F * 0.5f),
                                         tanf((v - 0.5f) * math::PI_F * 0.5f))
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
      math::cube_face_point(0, tanf((0.15f - 0.5f) * math::PI_F * 0.5f),
                            tanf((0.18f - 0.5f) * math::PI_F * 0.5f))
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
  const float samples[] = {0.36f};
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
        return tanf(((cell + offset) * (2.0f / density) - 1.0f) *
                    (math::PI_F / 4.0f));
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
    for_each_cube_edge_straddle(1.0e-4f, samples,
                                [&](const auto &a, const auto &b) {
                                  HS_EXPECT_NE(under(a), under(b));
                                });
  }
  // Verify crossing parity alternates across shared quad edges on every
  // non-cube quad solid at both odd (3) and even (4) densities.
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
