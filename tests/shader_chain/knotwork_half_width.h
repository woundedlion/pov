/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Geodesic half-width checks for spherical knotwork. */

#include "tests/shader_chain/knotwork_geometry.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>

namespace hs_test::shader_chain_tests {

/// Clear-flank probe distance in ribbon half-widths.
inline constexpr float FLANK_PROBE_REACH = 1.45f;

/** @brief Nominal ribbon half-width.
 * @param params Knotwork stroke parameters.
 * @param edge_arc Edge angle in radians.
 * @return Half-coverage angle in radians. */
inline float ribbon_half_width(const KnotworkCatalog &params, float edge_arc) {
  return params.line_thickness * (1.0f - 0.5f * params.line_softness) *
         edge_arc;
}

/** @brief Nominal ornament half-width after scaling to fit.
 * @param params Knotwork stroke parameters.
 * @param edge_arc Edge angle in radians.
 * @param max_scale Maximum stroke scale.
 * @param max_outer Sine of the outer angular limit.
 * @return Half-coverage angle in radians. */
inline float ornament_half_width(const KnotworkCatalog &params, float edge_arc,
                                 float max_scale, float max_outer) {
  const float outer_rad = params.line_thickness * edge_arc;
  const float inner_rad =
      params.line_thickness * (1.0f - params.line_softness) * edge_arc;
  const float scale = fminf(max_scale, max_outer / sinf(outer_rad));
  return asinf(0.5f * scale * (sinf(inner_rad) + sinf(outer_rad)));
}

/** @brief Checks the geodesic half-width of a ribbon.
 * @param measured Half-coverage distance in radians.
 * @param expected Nominal half-width in radians. */
inline void expect_half_width(float measured, float expected) {
  HS_EXPECT_NEAR(measured, expected, fmaxf(0.002f, expected * 0.03f));
}

/**
 * @brief Bisects the half-coverage crossing along a bracketed interval.
 * @tparam Coverage Callable returning coverage at a coordinate.
 * @param coverage Coverage sampler.
 * @param inside Coordinate at or above half coverage.
 * @param outside Coordinate below half coverage.
 * @return Coordinate at half coverage.
 */
template <typename Coverage>
inline float half_coverage_crossing(Coverage &&coverage, float inside,
                                    float outside) {
  for (int i = 0; i < 20; ++i) {
    const float mid = 0.5f * (inside + outside);
    if (coverage(mid) >= 0.5f)
      inside = mid;
    else
      outside = mid;
  }
  return 0.5f * (inside + outside);
}

/**
 * @brief Expects a center ring's geodesic half-width on the first spoke whose
 *        core is covered and whose flanks are clear.
 * @param prep Prepared knotwork.
 * @param params Knotwork parameters.
 * @param face Face holding the ring.
 * @param r_ring Ring radius in face coordinates.
 * @param h_e Face height over edge length.
 * @param expected_rad Expected half-width in radians.
 * @return Whether such a spoke was found.
 */
inline bool
expect_ring_half_width(const In::Op::SampleSphericalKnotwork::Prepared &prep,
                       const In::Op::SampleSphericalKnotwork::Params &params,
                       const Pattern::PolygonFaceFrame &face, float r_ring,
                       float h_e, float expected_rad) {
  using Model = In::Op::SampleSphericalKnotwork;
  const math::Vector center_dir = face.selector.normalized();
  const float theta_ring = atan2f(r_ring, h_e);
  for (int step = 0; step < 36; ++step) {
    const float ang =
        math::TWO_PI_F * static_cast<float>(step) * (1.0f / 36.0f);
    const Pattern::knotwork_detail::FacePoint2D pt{cosf(ang) * r_ring,
                                                   sinf(ang) * r_ring};
    const math::Vector ring_dir = knotwork_face_ray(face, pt).value();
    const math::Vector tangent =
        (ring_dir - center_dir * math::dot(ring_dir, center_dir)).normalized();
    const auto sample_theta = [&](float theta) {
      const math::Vector dir =
          (center_dir * cosf(theta) + tangent * sinf(theta)).normalized();
      return Model::run({dir, 0.0f}, {}, params, prep).coverage;
    };
    const float probe_out = expected_rad * FLANK_PROBE_REACH;
    if (sample_theta(theta_ring) < 0.99f ||
        sample_theta(theta_ring + probe_out) > 0.01f ||
        sample_theta(theta_ring - probe_out) > 0.01f)
      continue;
    const float measured = half_coverage_crossing(sample_theta, theta_ring,
                                                  theta_ring + probe_out) -
                           theta_ring;
    expect_half_width(measured, expected_rad);
    return true;
  }
  return false;
}

/** @brief Solid ribbon controls for half-width probes.
 * @param solid Source polyhedron.
 * @param thickness Ribbon half-width in edge lengths.
 * @return Knotwork controls with a narrow coverage ramp. */
inline In::Op::SampleSphericalKnotwork::Params
knotwork_half_width_params(Pattern::KnotworkSolid solid, float thickness) {
  using namespace Pattern;
  In::Op::SampleSphericalKnotwork::Params params{};
  params.solid = static_cast<uint8_t>(solid);
  params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
  params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
  params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
  params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
  params.weave = 1.0f;
  params.line_thickness = thickness;
  params.line_softness = 0.002f;
  return params;
}

/** @brief Strands have uniform geodesic half-width. */
inline void test_shader_chain_knotwork_strand_half_width() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;
  auto grid_state = std::make_unique<Model::State>();
  for (KnotworkSolid solid :
       {KnotworkSolid::TETRAHEDRON, KnotworkSolid::CUBE,
        KnotworkSolid::TRUNCATED_TETRAHEDRON,
        KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkSolid::ICOSAHEDRON}) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    float min_w = 1.0e9f;
    float max_w = 0.0f;
    int probed = 0;

    for (float weave : {1.0f, 0.0f}) {
      HS_CONTEXT("weave", static_cast<int>(weave * 10.0f));
      auto params = knotwork_half_width_params(solid, 0.08f);
      params.weave = weave;

      const auto prep = Model::prepare({}, params, *grid_state);
      const auto &tbl = *prep.table;
      const float expected_rad = ribbon_half_width(params, tbl.edge_arc);
      const float iso_limit = sinf(2.2f * expected_rad);

      for (uint8_t f : first_faces_by_size(tbl)) {
        const auto &face = tbl.faces[f];
        const auto &poly = (*tbl.polygons)[face.sides - MIN_POLYGON_SIDES];
        const float h_e = tbl.side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
        const auto &fw = *prep.weaves[prep.face_weave[f]];
        const int strand_count = face.sides * fw.shape.bands;
        FaceWeave::Lines strands{};
        fw.fill_centerlines(poly, strands);
        const auto &line = strands[0];
        for (int seg = 0; seg < line.segments; ++seg) {
          const FacePoint2D mid_2d{
              0.5f * (line.points[seg].x + line.points[seg + 1].x),
              0.5f * (line.points[seg].y + line.points[seg + 1].y)};
          const math::Vector mid_u =
              math::gnomonic_lift(mid_2d.x, mid_2d.y, h_e);
          if (knotwork_strand_near(mid_u, strands, strand_count, h_e, 0, 0,
                                   iso_limit, std::less<>{}))
            continue;

          const math::Vector a =
              knotwork_face_ray(face, line.points[seg]).value();
          const math::Vector b =
              knotwork_face_ray(face, line.points[seg + 1]).value();
          const math::Vector mid = (a + b).normalized();
          const math::Vector n = math::cross(a, b);
          if (n.length() < 1.0e-5f)
            continue;
          const math::Vector normal = n.normalized();
          const auto sample_at = [&](float delta) {
            const math::Vector dir =
                (mid * cosf(delta) + normal * sinf(delta)).normalized();
            return Model::run({dir, 0.0f}, {}, params, prep).coverage;
          };
          if (sample_at(0.0f) < 0.99f)
            continue;
          for (float sign : {1.0f, -1.0f}) {
            const float probe_out = expected_rad * FLANK_PROBE_REACH;
            const math::Vector dir_out =
                (mid * cosf(sign * probe_out) + normal * sinf(sign * probe_out))
                    .normalized();
            const auto nf = tbl.select_face(dir_out);
            if (nf.index != f)
              continue;
            if (sample_at(sign * probe_out) > 0.01f)
              continue;
            const float offset = half_coverage_crossing(
                [&](float distance) { return sample_at(sign * distance); },
                0.0f, probe_out);
            // A normal from the chord can run into the next bend of the same
            // strand. Measure from the boundary to the nearest point on the
            // rendered cubic, using an independent dense reference.
            const auto boundary =
                mid * cosf(offset) + normal * sinf(sign * offset);
            float nearest_sq = 4.0f;
            const auto &bends = fw.bends[0];
            for (int i = 0; i < line.segments; ++i) {
              const auto start =
                  knotwork_face_ray(face, line.points[i]).value();
              const auto end =
                  knotwork_face_ray(face, line.points[i + 1]).value();
              for (int j = 0; j <= 64; ++j) {
                const float t = static_cast<float>(j) / 64.0f;
                const auto point =
                    knotwork_bend_ray(start, end, bends, i, line.segments, t);
                const auto delta = boundary - point;
                nearest_sq = fminf(nearest_sq, math::dot(delta, delta));
              }
            }
            const float measured = 2.0f * asinf(0.5f * sqrtf(nearest_sq));
            expect_half_width(measured, expected_rad);
            min_w = fminf(min_w, measured);
            max_w = fmaxf(max_w, measured);
            ++probed;
          }
        }
      }
    }
    HS_EXPECT_GE(probed, 4);
    HS_EXPECT_LE(max_w / min_w, 1.05f);
  }
}

/** @brief Ringed stars preserve ring half-width across faces. */
inline void test_shader_chain_knotwork_ringed_star_half_width() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;
  auto grid_state = std::make_unique<Model::State>();
  for (KnotworkSolid solid :
       {KnotworkSolid::TETRAHEDRON, KnotworkSolid::TRUNCATED_ICOSAHEDRON}) {
    HS_CONTEXT("ring_solid", static_cast<int>(solid));
    auto params = knotwork_half_width_params(solid, 0.07f);
    params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
    params.center = static_cast<uint8_t>(KnotworkCenter::RING);

    const auto prep = Model::prepare({}, params, *grid_state);
    const auto &tbl = *prep.table;
    const float expected_rad = ribbon_half_width(params, tbl.edge_arc);

    int checked_rings = 0;
    for (uint8_t f : first_faces_by_size(tbl)) {
      const auto &face = tbl.faces[f];
      const float r_ring =
          prep.weaves[prep.face_weave[f]]->center_curve(0).radius;
      const float h_e = tbl.side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
      const bool found_spoke =
          expect_ring_half_width(prep, params, face, r_ring, h_e, expected_rad);
      if (found_spoke)
        ++checked_rings;
      HS_EXPECT_TRUE(found_spoke);
    }
    HS_EXPECT_GT(checked_rings, 0);
  }
}

/** @brief Concentric and star ornaments preserve half-width. */
inline void test_shader_chain_knotwork_center_half_width() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;
  auto grid_state = std::make_unique<Model::State>();
  for (KnotworkCenter center_kind :
       {KnotworkCenter::CONCENTRIC, KnotworkCenter::STAR}) {
    HS_CONTEXT("center_ornament", static_cast<int>(center_kind));
    auto params = knotwork_half_width_params(KnotworkSolid::TETRAHEDRON, 0.03f);
    params.center = static_cast<uint8_t>(center_kind);

    const auto prep = Model::prepare({}, params, *grid_state);
    const auto &tbl = *prep.table;
    const auto &face = tbl.faces[0];
    const size_t side_k = static_cast<size_t>(face.sides - MIN_POLYGON_SIDES);
    const auto &weave = *prep.weaves[prep.face_weave[0]];
    const float h_e = tbl.side_h_over_edge[side_k];
    const float expected_rad = ornament_half_width(
        params, tbl.edge_arc, SphereKnotwork::MAX_CENTER_SCALE,
        SphereKnotwork::CENTER_INRADIUS_SHARE * tbl.side_sin_inradius[side_k]);

    if (center_kind == KnotworkCenter::CONCENTRIC) {
      for (int c : {0, 1}) {
        const bool checked = expect_ring_half_width(
            prep, params, face, weave.center_curve(c).radius, h_e,
            expected_rad);
        HS_EXPECT_TRUE(checked);
      }
    } else {
      const auto star = weave.center_curve(0);
      const math::Vector sa = knotwork_face_ray(face, star.point(0)).value();
      const math::Vector sb = knotwork_face_ray(face, star.point(1)).value();
      const math::Vector mid = (sa + sb).normalized();
      const math::Vector normal = math::cross(sa, sb).normalized();
      const auto sample_at = [&](float delta) {
        const math::Vector dir =
            (mid * cosf(delta) + normal * sinf(delta)).normalized();
        return Model::run({dir, 0.0f}, {}, params, prep).coverage;
      };
      HS_EXPECT_GT(sample_at(0.0f), 0.99f);
      const float probe_out = expected_rad * FLANK_PROBE_REACH;
      bool checked_star = false;
      for (float sign : {1.0f, -1.0f}) {
        if (sample_at(sign * probe_out) > 0.01f)
          continue;
        const float measured = half_coverage_crossing(
            [&](float distance) { return sample_at(sign * distance); }, 0.0f,
            probe_out);
        expect_half_width(measured, expected_rad);
        checked_star = true;
      }
      HS_EXPECT_TRUE(checked_star);
    }
  }
}

/** @brief Visits radial transects around a vertex shared by triangles and hexagons.
 * @tparam Visit Transect visitor.
 * @param visit Receives the controls, prepared loop, angular radius and ray function. */
template <typename Visit> void for_each_knotwork_vertex_transect(Visit visit) {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;
  auto grid_state = std::make_unique<Model::State>();
  auto params =
      knotwork_half_width_params(KnotworkSolid::TRUNCATED_TETRAHEDRON, 0.04f);
  params.vertex = static_cast<uint8_t>(KnotworkVertex::LOOP);

  const auto prep = Model::prepare({}, params, *grid_state);
  const auto &tbl = *prep.table;
  const auto &loop = prep.vertex_weave->curves[0];
  const float psi_loop = atan2f(loop.radius, loop.depth);

  uint8_t tri_f = 0;
  while (tri_f < tbl.face_count && tbl.faces[tri_f].sides != 3)
    ++tri_f;
  HS_EXPECT_LT(tri_f, tbl.face_count);
  const auto &poly_tri = (*tbl.polygons)[3 - MIN_POLYGON_SIDES];
  const math::Vector v_axis =
      knotwork_face_ray(tbl.faces[tri_f], poly_tri.vertices[0]).value();
  const math::Vector pole =
      fabsf(v_axis.y) < 0.95f ? math::Vector{0, 1, 0} : math::Vector{1, 0, 0};
  const math::Vector t0 = math::cross(v_axis, pole).normalized();
  const math::Vector t1 = math::cross(v_axis, t0);

  for (int step = 0; step < 72; ++step) {
    const float ang =
        math::TWO_PI_F * static_cast<float>(step) * (1.0f / 72.0f);
    const math::Vector tangent = t0 * cosf(ang) + t1 * sinf(ang);
    visit(params, prep, psi_loop, [&](float psi) {
      return (v_axis * cosf(psi) + tangent * sinf(psi)).normalized();
    });
  }
}

/** @brief Vertex loops keep their half-width on triangles and hexagons. */
inline void test_shader_chain_knotwork_vertex_loop_half_width() {
  using Model = In::Op::SampleSphericalKnotwork;
  bool checked_tri = false;
  bool checked_hex = false;
  for_each_knotwork_vertex_transect([&](const auto &params, const auto &prep,
                                        float psi_loop, auto direction_at) {
    const auto &tbl = *prep.table;
    const auto dir_ring = direction_at(psi_loop);
    const auto nf = tbl.select_face(dir_ring);
    const uint8_t cur_sides = tbl.faces[nf.index].sides;
    const float expected_rad = ornament_half_width(
        params, tbl.edge_arc, Pattern::SphereKnotwork::MAX_VERTEX_SCALE,
        prep.vertex_max_outer);
    const auto sample_psi = [&](float psi) {
      return Model::run({direction_at(psi), 0.0f}, {}, params, prep).coverage;
    };
    const float outside = psi_loop - expected_rad * FLANK_PROBE_REACH;
    if (sample_psi(psi_loop) < 0.99f || sample_psi(outside) > 0.01f)
      return;
    const float measured =
        psi_loop - half_coverage_crossing(sample_psi, psi_loop, outside);
    expect_half_width(measured, expected_rad);
    if (cur_sides == 3)
      checked_tri = true;
    else if (cur_sides == 6)
      checked_hex = true;
  });
  HS_EXPECT_TRUE(checked_tri);
  HS_EXPECT_TRUE(checked_hex);
}

/** @brief Vertex loop coverage is continuous across a mixed-face seam. */
inline void test_shader_chain_knotwork_vertex_loop_seam() {
  using Model = In::Op::SampleSphericalKnotwork;
  bool checked_seam = false;
  uint8_t prev_face = 255;
  math::Vector prev_center{};
  for_each_knotwork_vertex_transect([&](const auto &params, const auto &prep,
                                        float psi_loop, auto direction_at) {
    const auto &tbl = *prep.table;
    const auto dir_ring = direction_at(psi_loop);
    const auto nf = tbl.select_face(dir_ring);
    const uint8_t cur_sides = tbl.faces[nf.index].sides;
    if (prev_face != 255 && cur_sides != tbl.faces[prev_face].sides &&
        !checked_seam) {
      auto a = prev_center, b = dir_ring;
      for (int i = 0; i < 8; ++i) {
        const auto mid = (a + b).normalized();
        if (tbl.select_face(mid).index == prev_face)
          a = mid;
        else
          b = mid;
      }
      HS_EXPECT_EQ(tbl.select_face(a).index, prev_face);
      HS_EXPECT_EQ(tbl.select_face(b).index, nf.index);
      const auto s_a = Model::run({a, 0.0f}, {}, params, prep);
      const auto s_b = Model::run({b, 0.0f}, {}, params, prep);
      HS_EXPECT_GT(s_a.coverage, 0.95f);
      HS_EXPECT_NEAR(s_a.coverage, s_b.coverage, 0.02f);
      checked_seam = true;
    }
    prev_face = nf.index;
    prev_center = dir_ring;
  });
  HS_EXPECT_TRUE(checked_seam);
}

} // namespace hs_test::shader_chain_tests
