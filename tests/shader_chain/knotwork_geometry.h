/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file
 * @brief Spherical knotwork geometry tests.
 */

#include "core/math/periodic.h"
#include "effects/Knotwork.h"
#include "tests/shader_chain_fixture.h"
#include <algorithm>
#include <array>
#include <bit>
#include <functional>
#include <utility>
#include <vector>

namespace hs_test::shader_chain_tests {

/** @brief Shorthand for the spherical knotwork parameter catalog. */
using KnotworkCatalog = PB::Source::SphericalKnotworkSourceParams;

/** @brief First face of each polygon size in table order.
 * @param table Polygonal solid.
 * @return Representative face indices. */
inline std::vector<uint8_t>
first_faces_by_size(const Pattern::PolygonSolidTable &table) {
  std::vector<uint8_t> faces;
  std::array<bool, Pattern::knotwork_detail::MAX_POLYGON_SIDES + 1> seen{};
  for (uint8_t f = 0; f < table.face_count; ++f) {
    const auto sides = table.faces[f].sides;
    if (!seen[sides]) {
      seen[sides] = true;
      faces.push_back(f);
    }
  }
  return faces;
}

/** @brief Solid face tables pair opposite selectors and knotwork fits the weave budget. */
inline void test_shader_chain_spherical_knotwork_tables() {
  const auto expected_pairs = [](size_t count, auto selector) -> size_t {
    for (size_t f = 0; f < count; ++f) {
      const auto face = selector(f);
      const float tolerance = 1e-2f * face.length();
      bool paired = false;
      for (size_t g = 0; g < count; ++g) {
        if ((face + selector(g)).length() < tolerance) {
          paired = true;
          break;
        }
      }
      if (!paired)
        return 0;
    }
    return count / 2;
  };
  using Model = In::Op::SampleSphericalKnotwork;
  for (uint8_t solid = 0; solid < std::size(Model::Params::SOLID_IDS);
       ++solid) {
    HS_CONTEXT("knotwork_solid", static_cast<int>(solid));
    const auto *tbl = Pattern::polygon_solid_table(
        static_cast<Pattern::KnotworkSolid>(solid));
    size_t all_orders = 0;
    for (uint8_t f : first_faces_by_size(*tbl))
      all_orders += tbl->faces[f].sides;
    HS_EXPECT_LE(all_orders, Pattern::knotwork_detail::MAX_WEAVES);
    HS_EXPECT_EQ(tbl->pair_count,
                 expected_pairs(tbl->face_count, [&](size_t f) {
                   return tbl->faces[f].selector;
                 }));
    for (uint8_t p = 0; p < tbl->pair_count; ++p) {
      const auto &fa = tbl->faces[tbl->antipodes[p][0]];
      const auto &fb = tbl->faces[tbl->antipodes[p][1]];
      HS_EXPECT_EQ(fa.sides, fb.sides);
      HS_EXPECT_LT((fa.selector + fb.selector).length(), 1.0e-3f);
    }
  }
  HS_EXPECT_EQ(Pattern::polygon_solid_table(
                   Pattern::KnotworkSolid::TRUNCATED_TETRAHEDRON)
                   ->pair_count,
               uint8_t{0});
  for (size_t solid = 1; solid < std::size(Pattern::QUAD_GRID_SOLID_IDS);
       ++solid) {
    HS_CONTEXT("quad_solid", static_cast<int>(solid));
    const auto *tbl =
        Pattern::quad_solid_table(static_cast<Pattern::QuadGridSolid>(solid));
    HS_EXPECT_EQ(tbl->pair_count,
                 expected_pairs(tbl->parent_count,
                                [&](size_t f) { return tbl->selectors[f]; }));
  }
}

/**
 * @brief Converts a knotwork face coordinate to a sphere ray.
 * @param face Polygon face frame.
 * @param pt Coordinate in the face frame.
 * @return Ray pointing out of the face.
 */
inline Pattern::SphereDirection
knotwork_face_ray(const Pattern::PolygonFaceFrame &face,
                  Pattern::knotwork_detail::FacePoint2D pt) {
  auto ray = math::cross(face.ex, face.ey) +
             math::cross(face.ey, face.selector) * pt.x +
             math::cross(face.selector, face.ex) * pt.y;
  if (math::dot(ray, face.selector) < 0.0f)
    ray = ray * -1.0f;
  return Pattern::SphereDirection::admit(ray.normalized());
}

/** @brief Scale that packs a strand table entry into a unit field value. */
inline constexpr float KNOTWORK_ENTRY_SCALE = 1.0f / 2048.0f;
static_assert(Pattern::SphereKnotwork::Metrics::MAX_ENTRIES < 2048);

/** @brief Topmost lit strand at one direction. */
struct KnotworkTop {
  int entry;      ///< Strand table entry, or -1 on a miss.
  float coverage; ///< Coverage of the top layer.
};

/**
 * @brief Finds the strand table entry drawn on top at a direction.
 * @param dir Sample direction.
 * @param prepared Prepared knotwork.
 * @param metrics Loop metrics of @p prepared.
 * @return Top entry and its coverage.
 */
inline KnotworkTop
knotwork_top_entry(Pattern::SphereDirection dir,
                   const Pattern::SphereKnotwork::Prepared &prepared,
                   const Pattern::SphereKnotwork::Metrics &metrics) {
  const auto sample = Pattern::SphereKnotwork::sample(
      dir, prepared, &metrics, [](float, float, float, float piece, float) {
        return floorf(piece) * KNOTWORK_ENTRY_SCALE;
      });
  return {sample.coverage > 0.0f
              ? static_cast<int>(lroundf(sample.value / KNOTWORK_ENTRY_SCALE))
              : -1,
          sample.coverage};
}

/**
 * @brief Samples knotwork with each lit hit shaded by its identity register.
 * @param dir Sample direction.
 * @param prepared Prepared knotwork.
 * @param metrics Loop metrics of @p prepared.
 * @return Layered identities and coverage.
 */
inline Pattern::SphereKnotwork::Sample
knotwork_identity(Pattern::SphereDirection dir,
                  const Pattern::SphereKnotwork::Prepared &prepared,
                  const Pattern::SphereKnotwork::Metrics &metrics) {
  return Pattern::SphereKnotwork::sample(
      dir, prepared, &metrics,
      [](float, float, float, float, float identity) { return identity; });
}

/**
 * @brief Counts the distinct loop identities of a prepared knotwork.
 * @param metrics Loop metrics.
 * @return Number of distinct identity values.
 */
inline size_t
knotwork_identity_count(const Pattern::SphereKnotwork::Metrics &metrics) {
  std::vector<uint16_t> values(metrics.identity.begin(),
                               metrics.identity.begin() + metrics.count);
  std::sort(values.begin(), values.end());
  return static_cast<size_t>(std::unique(values.begin(), values.end()) -
                             values.begin());
}

/** @param q Query point in face coordinates.
 * @param line Active centerline.
 * @return Nearest planar hit. */
inline Pattern::knotwork_detail::PolylineHit
knotwork_nearest(Pattern::knotwork_detail::FacePoint2D q,
                 const Pattern::knotwork_detail::RibbonPolyline &line) {
  return nearest_on_polyline(q, line, 1.0f / line.segments);
}

/** @param shape Ribbon geometry of the incoming face.
 * @param edge Exit edge on that face.
 * @param band Local band.
 * @return Entry edge of the strand ending at the exit edge. */
inline int
knotwork_entry_side(const Pattern::knotwork_detail::RibbonShape &shape,
                    int edge, int band) {
  return (edge + shape.sides - shape.skip_for(band)) % shape.sides;
}

/** @brief Follows a ribbon to the next face.
 * @param table Polygonal solid.
 * @param shape Ribbon geometry of the current face.
 * @param face Current face index.
 * @param side Entry edge on the current face.
 * @param band Entry band on the current face.
 * @return Twin of the exit edge and the next band. */
inline std::pair<Pattern::PolygonEdgeTwin, int>
knotwork_exit(const Pattern::PolygonSolidTable &table,
              const Pattern::knotwork_detail::RibbonShape &shape, int face,
              int side, int band) {
  const int edge = (side + shape.skip_for(band)) % shape.sides;
  return {table.twins[table.face_he_offset[face] + edge],
          shape.mate_band(band)};
}

/**
 * @brief Checks spherical proximity to strands outside a selected pair.
 * @tparam Compare Distance comparison.
 * @param dir Unit sample direction.
 * @param strands Face centerlines.
 * @param count Active centerline count.
 * @param h_over_edge Face height in edge lengths.
 * @param skip_a First excluded strand.
 * @param skip_b Second excluded strand, or the same strand again.
 * @param limit Distance threshold.
 * @param compare Inclusive by default.
 * @return Whether any remaining strand meets the threshold.
 */
template <typename Compare = std::less_equal<>>
inline bool
knotwork_strand_near(const math::Vector &dir,
                     const Pattern::knotwork_detail::FaceWeave::Lines &strands,
                     int count, float h_over_edge, int skip_a, int skip_b,
                     float limit, Compare compare = {}) {
  for (int k = 0; k < count; ++k) {
    if (k != skip_a && k != skip_b &&
        compare(dist_polyline_sphere(dir, strands[k], h_over_edge).dist, limit))
      return true;
  }
  return false;
}

/** @param polygon Face geometry.
 * @param sides Number of polygon sides.
 * @param point Face-local probe.
 * @param margin Minimum distance from each edge.
 * @return Whether the probe lies strictly inside the inset face. */
inline bool
knotwork_inside_face(const Pattern::knotwork_detail::PolygonGeometry &polygon,
                     int sides, Pattern::knotwork_detail::FacePoint2D point,
                     float margin) {
  for (int edge = 0; edge < sides; ++edge) {
    const auto v = polygon.vertices[edge];
    const auto n = polygon.normals[edge];
    if (!((point.x - v.x) * n.x + (point.y - v.y) * n.y > margin))
      return false;
  }
  return true;
}

/** @brief Visits the segment crossings of two strand centerlines.
 * @tparam Visitor Crossing callback type.
 * @param first Strand supplying the segment index and local parameter.
 * @param second Intersecting strand.
 * @param visit Receives the index, parameter and face-local crossing point. */
template <typename Visitor>
inline void
visit_knotwork_crossings(const Pattern::knotwork_detail::RibbonPolyline &first,
                         const Pattern::knotwork_detail::RibbonPolyline &second,
                         Visitor visit) {
  for (int m = 0; m < first.segments; ++m) {
    const auto a = first.points[m];
    const auto b = first.points[m + 1];
    for (int n = 0; n < second.segments; ++n) {
      const float local_t =
          crossing_parameter(a, b, second.points[n], second.points[n + 1]);
      if (local_t < 0.0f)
        continue;
      const Pattern::knotwork_detail::FacePoint2D point{
          a.x + (b.x - a.x) * local_t, a.y + (b.y - a.y) * local_t};
      visit(m, local_t, point);
    }
  }
}

/** @brief Ribbon widths stay within the knotwork search radius multiplier. */
inline void test_ribbon_profile_scale_bound() {
  for (uint8_t i = 0; i < std::size(KnotworkCatalog::PROFILE_IDS); ++i) {
    HS_CONTEXT("profile", static_cast<int>(i));
    const auto style = static_cast<Pattern::KnotworkProfile>(i);
    for (int step = 0; step <= 256; ++step) {
      HS_CONTEXT("step", step);
      const auto stroke = Pattern::ribbon::profile(style, step / 256.0f);
      HS_EXPECT_LE(stroke.scale, Pattern::ribbon::MAX_PROFILE_SCALE);
    }
  }
}

/** @brief Consecutive isolated knotwork crossings alternate their top strand. */
inline void test_shader_chain_spherical_knotwork_crossings_alternate() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  SphereKnotwork::Params params;
  params.line_thickness = SPHERE_KNOTWORK_LINE_THICKNESS.min;
  params.line_softness = 0.005f;
  for (uint8_t ports = 0; ports < std::size(KnotworkCatalog::PORTS_IDS);
       ++ports) {
    HS_CONTEXT("knotwork_ports", static_cast<int>(ports));
    params.ports = ports;
    int consecutive = 0;
    for (auto solid : {KnotworkSolid::TETRAHEDRON, KnotworkSolid::CUBE,
                       KnotworkSolid::DODECAHEDRON}) {
      params.solid = static_cast<uint8_t>(solid);
      HS_CONTEXT("knotwork_solid", static_cast<int>(solid));
      for (auto curve : {KnotworkCurve::CELTIC, KnotworkCurve::ISLAMIC,
                         KnotworkCurve::BAROQUE}) {
        HS_CONTEXT("knotwork_curve", static_cast<int>(curve));
        params.curve = static_cast<uint8_t>(curve);
        for (auto motif :
             {KnotworkMotif::PARALLEL, KnotworkMotif::FRAMED_ROSETTE,
              KnotworkMotif::SCALLOPED_STAR, KnotworkMotif::TWISTED_ROPE}) {
          HS_CONTEXT("knotwork_motif", static_cast<int>(motif));
          params.motif = static_cast<uint8_t>(motif);
          for (int thirds = 0; thirds <= 3; ++thirds) {
            HS_CONTEXT("weave_thirds", thirds);
            params.weave = thirds / 3.0f;
            const auto prepared = SphereKnotwork::prepare(params);
            const auto &distances = metrics->prepare(prepared);
            const auto &face = prepared.table->faces[0];
            const auto &polygon =
                (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
            const auto &face_weave = *prepared.weaves[prepared.face_weave[0]];
            const auto &shape = face_weave.shape;
            const int first_entry =
                prepared.table->face_he_offset[0] * shape.bands;
            const int strand_count = shape.sides * shape.bands;
            FaceWeave::Lines strands{};
            face_weave.fill_centerlines(polygon, strands);

            for (int i = 0; i < strand_count; ++i) {
              struct Visit {
                float t;
                int other;
                int winner;
              };
              std::vector<Visit> visits;
              for (int j = 0; j < strand_count; ++j) {
                if (j == i || shape.nested_returns(i, j))
                  continue;
                visit_knotwork_crossings(
                    strands[i], strands[j],
                    [&](int m, float local_t, FacePoint2D point) {
                      const float t = (static_cast<float>(m) + local_t) /
                                      static_cast<float>(strands[i].segments);
                      if (t <= 1.0e-5f || t >= 1.0f - 1.0e-5f)
                        return;
                      const float other_t =
                          knotwork_nearest(point, strands[j]).t;
                      if (other_t <= 1.0e-5f || other_t >= 1.0f - 1.0e-5f)
                        return;
                      bool isolated = fabsf(t - other_t) > 1.0e-3f &&
                                      knotwork_inside_face(polygon, shape.sides,
                                                           point, 1.0e-5f);
                      for (int k = 0; k < strand_count; ++k) {
                        if (k != i && k != j)
                          isolated &=
                              sqrtf(
                                  knotwork_nearest(point, strands[k]).squared) >
                              face_weave.relax_radius * 1.5f + 0.01f;
                      }
                      int winner = -1;
                      if (isolated) {
                        const auto top =
                            knotwork_top_entry(knotwork_face_ray(face, point),
                                               prepared, distances);
                        HS_EXPECT_GT(top.coverage, 0.95f);
                        winner = top.entry - first_entry;
                        HS_EXPECT_TRUE(winner == i || winner == j);
                      }
                      visits.push_back({t, j, winner});
                    });
              }
              std::sort(visits.begin(), visits.end(), [](Visit a, Visit b) {
                return a.other < b.other || (a.other == b.other && a.t < b.t);
              });
              std::vector<Visit> unique;
              for (const Visit &v : visits) {
                if (!unique.empty() && unique.back().other == v.other &&
                    fabsf(unique.back().t - v.t) < 1.0e-4f)
                  continue;
                unique.push_back(v);
              }
              std::sort(unique.begin(), unique.end(),
                        [](Visit a, Visit b) { return a.t < b.t; });
              for (size_t k = 1; k < unique.size(); ++k) {
                if (unique[k - 1].winner < 0 || unique[k].winner < 0)
                  continue;
                HS_EXPECT_TRUE((unique[k - 1].winner == i) !=
                               (unique[k].winner == i));
                ++consecutive;
              }
            }
          }
        }
      }
    }
    HS_EXPECT_GT(consecutive, 10);
  }
}

/** @return Symmetric knotwork controls for identity probes. */
inline Pattern::SphereKnotwork::Params knotwork_identity_params() {
  Pattern::SphereKnotwork::Params params;
  params.weave = 1.0f;
  params.seed = 7.0f;
  params.symmetry = static_cast<uint8_t>(Pattern::KnotworkSymmetry::SYMMETRIC);
  return params;
}

/** @brief Checks identity continuity at every routed exit.
 * @param metrics Storage for loop metrics.
 * @param params Routing and identity controls.
 * @return Number of distinct loop identities. */
inline size_t checked_knotwork_identity_count(
    Pattern::SphereKnotwork::MetricSlots<1> &metrics,
    const Pattern::SphereKnotwork::Params &params) {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  const auto prepared = SphereKnotwork::prepare(params);
  const auto &data = metrics.prepare(prepared);
  const auto &table = *prepared.table;
  const int bands = static_cast<int>(params.ports) + 1;
  for (uint8_t f = 0; f < table.face_count; ++f) {
    const auto &shape = prepared.weaves[prepared.face_weave[f]]->shape;
    for (int s = 0; s < shape.sides; ++s) {
      for (int b = 0; b < bands; ++b) {
        const auto [twin, next_b] = knotwork_exit(table, shape, f, s, b);
        const int n =
            prepared.weaves[prepared.face_weave[f]]->canonical[b].segments;
        HS_EXPECT_EQ(
            data.ribbon(prepared, f, s, b, {n, 0.0f}).identity,
            data.ribbon(prepared, twin.face, twin.edge, next_b, {0, 0.0f})
                .identity);
      }
    }
  }
  return knotwork_identity_count(data);
}

/** @brief Each routed exit keeps its strand or topology identity. */
inline void test_shader_chain_knotwork_routed_ids() {
  using namespace Pattern;
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  auto params = knotwork_identity_params();
  for (auto identity : {KnotworkIdentity::STRAND, KnotworkIdentity::TOPOLOGY}) {
    HS_CONTEXT("identity", static_cast<int>(identity));
    params.identity = static_cast<uint8_t>(identity);
    for (uint8_t solid = 0; solid < std::size(KnotworkCatalog::SOLID_IDS);
         ++solid) {
      HS_CONTEXT("solid", solid);
      params.solid = solid;
      params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
      params.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
      params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
      HS_EXPECT_GT(checked_knotwork_identity_count(*metrics, params),
                   size_t{0});
    }
    params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSAHEDRON);
    for (uint8_t ports = 0; ports < std::size(KnotworkCatalog::PORTS_IDS);
         ++ports) {
      HS_CONTEXT("ports", ports);
      params.ports = ports;
      for (uint8_t motif = 0; motif < std::size(KnotworkCatalog::MOTIF_IDS);
           ++motif) {
        HS_CONTEXT("motif", motif);
        params.motif = motif;
        for (uint8_t sym = 0; sym < std::size(KnotworkCatalog::SYMMETRY_IDS);
             ++sym) {
          HS_CONTEXT("symmetry", sym);
          params.symmetry = sym;
          HS_EXPECT_GT(checked_knotwork_identity_count(*metrics, params),
                       size_t{0});
        }
      }
    }
  }
}

/** @brief Topology numbering groups symmetric loops into classes. */
inline void test_shader_chain_knotwork_identity_counts() {
  using namespace Pattern;
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  auto params = knotwork_identity_params();
  // The cube has six four-face belts, two per axis. Both solids collapse
  // to one class under topology numbering.
  params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
  for (auto [solid, expected_loops] :
       std::array{std::pair{KnotworkSolid::CUBE, size_t{6}},
                  std::pair{KnotworkSolid::DODECAHEDRON, size_t{12}}}) {
    params.solid = static_cast<uint8_t>(solid);
    params.identity = static_cast<uint8_t>(KnotworkIdentity::STRAND);
    HS_EXPECT_EQ(checked_knotwork_identity_count(*metrics, params),
                 expected_loops);
    params.identity = static_cast<uint8_t>(KnotworkIdentity::TOPOLOGY);
    HS_EXPECT_EQ(checked_knotwork_identity_count(*metrics, params), size_t{1});
    const auto prep = SphereKnotwork::prepare(params);
    const auto &data = metrics->prepare(prep);
    for (int i = 0; i < 64; ++i) {
      const auto s = knotwork_identity(
          SphereDirection::admit(math::fib_spiral(64, 0.37f, i)), prep, data);
      if (s.coverage > 0.0f)
        HS_EXPECT_EQ(s.value, 0.0f);
    }
  }

  // Dodecahedron 4-port FRAMED_ROSETTE: 20 vertex loops + 12 star loops (2 classes).
  params.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  params.motif = static_cast<uint8_t>(KnotworkMotif::FRAMED_ROSETTE);
  params.identity = static_cast<uint8_t>(KnotworkIdentity::STRAND);
  HS_EXPECT_EQ(checked_knotwork_identity_count(*metrics, params), size_t{32});
  params.identity = static_cast<uint8_t>(KnotworkIdentity::TOPOLOGY);
  HS_EXPECT_EQ(checked_knotwork_identity_count(*metrics, params), size_t{2});

  // Dodecahedron 6-port TWISTED_ROPE: center band vs outer braided pair (2 classes).
  params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  params.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  HS_EXPECT_EQ(checked_knotwork_identity_count(*metrics, params), size_t{2});
}

/** @brief Pentagon and hexagon rings form distinct topology classes. */
inline void test_shader_chain_knotwork_ring_classes() {
  using namespace Pattern;
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  auto params = knotwork_identity_params();
  params.identity = static_cast<uint8_t>(KnotworkIdentity::TOPOLOGY);
  params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
  params.center = static_cast<uint8_t>(KnotworkCenter::RING);
  HS_EXPECT_GE(checked_knotwork_identity_count(*metrics, params), size_t{3});
  const auto prep = SphereKnotwork::prepare(params);
  const auto &data = metrics->prepare(prep);
  const auto &table = *prep.table;
  constexpr uint16_t UNSET = 0xFFFFu;
  uint16_t pent_ring = UNSET;
  uint16_t hex_ring = UNSET;
  for (uint8_t f = 0; f < table.face_count; ++f) {
    const uint16_t ring = data.identity[data.centers[f]];
    if (table.faces[f].sides == 5) {
      if (pent_ring == UNSET)
        pent_ring = ring;
      HS_EXPECT_EQ(ring, pent_ring);
    } else if (table.faces[f].sides == 6) {
      if (hex_ring == UNSET)
        hex_ring = ring;
      HS_EXPECT_EQ(ring, hex_ring);
    }
  }
  HS_EXPECT_NE(pent_ring, hex_ring);
}

/** @brief Strand samples match across twisted rope ports. */
inline void test_shader_chain_knotwork_strand_id_seam() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  auto params = knotwork_identity_params();
  params.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  params.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  params.identity = static_cast<uint8_t>(KnotworkIdentity::STRAND);
  params.line_thickness = 0.08f;
  params.line_softness = 0.01f;
  const auto prep = SphereKnotwork::prepare(params);
  const auto &data = metrics->prepare(prep);
  const auto &table = *prep.table;
  const auto &poly = (*table.polygons)[5 - MIN_POLYGON_SIDES];
  const PolygonEdgeTwin twin = table.twins[table.face_he_offset[0] + 0];
  for (int slot = 0; slot < 4; ++slot) {
    const FacePoint2D p_a = polygon_port(poly, 0, slot, 4);
    const auto &n_a = poly.normals[0];
    const FacePoint2D q_a{p_a.x + n_a.x * 0.01f, p_a.y + n_a.y * 0.01f};
    const FacePoint2D p_b = polygon_port(poly, twin.edge, 3 - slot, 4);
    const auto &n_b = poly.normals[twin.edge];
    const FacePoint2D q_b{p_b.x + n_b.x * 0.01f, p_b.y + n_b.y * 0.01f};
    const auto s_a =
        knotwork_identity(knotwork_face_ray(table.faces[0], q_a), prep, data);
    const auto s_b = knotwork_identity(
        knotwork_face_ray(table.faces[twin.face], q_b), prep, data);
    HS_EXPECT_GT(s_a.coverage, 0.9f);
    HS_EXPECT_GT(s_b.coverage, 0.9f);
    HS_EXPECT_EQ(s_a.value, s_b.value);
  }
}

/** @brief Equal-height ring layers keep both identities at full coverage. */
inline void test_shader_chain_knotwork_equal_height_ring_layers() {
  using namespace Pattern;
  SphereKnotwork::Params cube;
  cube.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
  cube.curve = static_cast<uint8_t>(KnotworkCurve::ISLAMIC);
  cube.center = static_cast<uint8_t>(KnotworkCenter::RING);
  cube.weave = 1.0f / 3.0f;
  cube.line_thickness = 0.125f;
  cube.line_softness = 0.01f;
  const auto view = SphereKnotwork::prepare(cube);
  auto cube_metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  const auto &cube_distances = cube_metrics->prepare(view);
  const auto normal =
      (*view.table->polygons)[4 - knotwork_detail::MIN_POLYGON_SIDES]
          .normals[0];
  const auto &weave = *view.weaves[view.face_weave[0]];
  const float depth = weave.shape.depth;
  const float ring_ratio = weave.center_curve(0).radius / depth;
  constexpr float STRAND_CENTERLINE_OVER_DEPTH = 0.8725f;
  const float midpoint =
      0.5f * (atanf(ring_ratio) + atanf(STRAND_CENTERLINE_OVER_DEPTH));
  for (float delta : {-0.005f, 0.005f}) {
    const float r = depth * tanf(midpoint + delta);
    const auto hit = knotwork_identity(
        knotwork_face_ray(view.table->faces[0], {normal.x * r, normal.y * r}),
        view, cube_distances);
    HS_EXPECT_NE(hit.value, hit.under_value);
    HS_EXPECT_NEAR(hit.coverage, 1.0f, 1e-5f);
    HS_EXPECT_NEAR(hit.under_coverage, 1.0f, 1e-5f);
    HS_EXPECT_NEAR(hit.top_z_blend, 0.0f, 1e-5f);
  }
}

/** @brief Overlapping red and blue strands blend without introducing green. */
inline void test_shader_chain_knotwork_overlapping_strands_blend_rgb() {
  using Model = In::Op::SampleSphericalKnotwork;
  Model::Params params{};
  params.solid = static_cast<uint8_t>(Pattern::KnotworkSolid::DODECAHEDRON);
  params.ports = static_cast<uint8_t>(Pattern::KnotworkPorts::SIX);
  params.motif = static_cast<uint8_t>(Pattern::KnotworkMotif::TWISTED_ROPE);
  params.weave = 1.0f;
  params.line_thickness = 0.08f;
  params.line_softness = 0.08f;
  params.identity = static_cast<uint8_t>(Pattern::KnotworkIdentity::TOPOLOGY);
  auto model_state = std::make_unique<Model::State>();
  const auto prepared = Model::prepare({}, params, *model_state);
  auto metrics = std::make_unique<Pattern::SphereKnotwork::MetricSlots<1>>();
  const auto &distances = metrics->prepare(prepared);

  // Find a sphere ray on a soft crossing fringe between band 0 and band 1.
  PB::LayeredFieldSample overlap{};
  bool found = false;
  for (int i = 0; i < 4096 && !found; ++i) {
    const auto dir = math::fib_spiral(4096, 0.41f, i);
    const auto s = PB::Source::sample_strands(
        {dir, 0.0f}, prepared, &distances,
        [](float, const Fragment &fragment) { return fragment.v3; });
    if (!s.has_underlay2() &&
        s.under_coverage() * s.under_transmission() > 0.05f &&
        s.coverage > 0.05f && s.coverage < 0.95f &&
        ((s.value < 0.2f && s.under_value() > 0.8f) ||
         (s.value > 0.8f && s.under_value() < 0.2f))) {
      overlap = s;
      found = true;
    }
  }
  HS_EXPECT_TRUE(found);

  // Palette: 0.0 = pure red, 0.5 = pure green, 1.0 = pure blue.
  // True RGB over-blending of red and blue must keep green == 0.
  struct ThreeBandPalette {
    Color4 get(float t) const {
      if (t < 0.25f)
        return Color4(Pixel(65535, 0, 0), 1.0f);
      if (t < 0.75f)
        return Color4(Pixel(0, 65535, 0), 1.0f);
      return Color4(Pixel(0, 0, 65535), 1.0f);
    }
  };
  alignas(std::max_align_t)
      uint8_t storage[BakedPalette::required_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  BakedPaletteStorage baked;
  baked.bake(arena, ThreeBandPalette{});
  const BakedPalette view = baked;
  PB::Color::GeneratedPaletteState state{};
  state.mapping.exact = static_cast<uint8_t>(PB::Color::PaletteMapping::LINEAR);
  state.palette = &view;
  state.mapping_frequency = 1.0f;
  state.opacity_low = 1.0f;
  state.opacity_high = 1.0f;
  state.brightness_bottom = 1.0f;
  state.brightness_top = 1.0f;

  const auto color_sample = PB::Color::apply_generated_palette(overlap, state);
  const Color4 finished = PB::Color::finish(color_sample);
  const float expected_alpha =
      overlap.coverage + overlap.under_coverage() *
                             overlap.under_transmission() *
                             (1.0f - overlap.coverage);
  HS_EXPECT_NEAR(finished.alpha, expected_alpha, 1.0e-5f);
  HS_EXPECT_EQ(finished.color.g, uint16_t{0});
  HS_EXPECT_GT(finished.color.r, uint16_t{0});
  HS_EXPECT_GT(finished.color.b, uint16_t{0});
}

/** @brief Knotwork recipe whose strand crossings are checked. */
struct KnotworkCrossingCase {
  Pattern::KnotworkSolid solid; ///< Source solid.
  Pattern::KnotworkPorts ports; ///< Port arrangement on each edge.
  Pattern::KnotworkCurve curve; ///< Strand curve family.
  Pattern::KnotworkMotif motif; ///< Interlacing motif.
  float weave;                  ///< Star weave order in [0, 1].
  float thickness;              ///< `Params::line_thickness` value.
  float softness;               ///< `Params::line_softness` value.

  /** @brief Converts the case to source controls.
   * @return Default controls with the case's fields applied. */
  Pattern::SphereKnotwork::Params params() const {
    Pattern::SphereKnotwork::Params result{};
    result.solid = static_cast<uint8_t>(solid);
    result.ports = static_cast<uint8_t>(ports);
    result.curve = static_cast<uint8_t>(curve);
    result.motif = static_cast<uint8_t>(motif);
    result.weave = weave;
    result.line_thickness = thickness;
    result.line_softness = softness;
    return result;
  }
};

/** @brief Crossing diamonds keep a consistent top strand across their core. */
inline void test_shader_chain_knotwork_crossing_core_order() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;

  const KnotworkCrossingCase CASES[] = {
      {KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkPorts::FOUR,
       KnotworkCurve::ISLAMIC, KnotworkMotif::COUNTER_WEAVE, 1.0f, 0.08657895f,
       0.25f},
      {KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkPorts::FOUR,
       KnotworkCurve::GOTHIC, KnotworkMotif::COUNTER_WEAVE, 0.8976608f,
       0.08657895f, 0.25f},
      {KnotworkSolid::ICOSAHEDRON, KnotworkPorts::FOUR, KnotworkCurve::ISLAMIC,
       KnotworkMotif::HELIX_BRAID, 0.862573f, 0.071783f, 0.25f},
  };

  int checked_diamonds = 0;
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  for (size_t index = 0; index < std::size(CASES); ++index) {
    HS_CONTEXT("case", index);
    const auto prepared = SphereKnotwork::prepare(CASES[index].params());
    const auto &distances = metrics->prepare(prepared);

    for (uint8_t f : first_faces_by_size(*prepared.table)) {
      HS_CONTEXT("face", f);
      const auto &face = prepared.table->faces[f];

      const auto &polygon =
          (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
      const auto &face_weave = *prepared.weaves[prepared.face_weave[f]];
      const int strand_count = face.sides * face_weave.shape.bands;
      const int first_entry =
          prepared.table->face_he_offset[f] * face_weave.shape.bands;
      FaceWeave::Lines strands{};
      face_weave.fill_centerlines(polygon, strands);

      for (int i = 0; i < strand_count; ++i) {
        for (int j = i + 1; j < strand_count; ++j) {
          if (face_weave.shape.nested_returns(i, j))
            continue;
          visit_knotwork_crossings(
              strands[i], strands[j], [&](int, float, FacePoint2D center) {
                if (!knotwork_inside_face(polygon, face.sides, center, 1.0e-4f))
                  return;
                const float h_over_edge =
                    prepared.table
                        ->side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
                const math::Vector center_u =
                    math::gnomonic_lift(center.x, center.y, h_over_edge);
                if (knotwork_strand_near(center_u, strands, strand_count,
                                         h_over_edge, i, j,
                                         prepared.shadow_limit + 0.025f))
                  return;

                const int winner =
                    knotwork_top_entry(knotwork_face_ray(face, center),
                                       prepared, distances)
                        .entry -
                    first_entry;
                HS_EXPECT_TRUE(winner == i || winner == j);

                const float step = face_weave.relax_radius * 0.28f;
                for (int ox = -1; ox <= 1; ++ox) {
                  for (int oy = -1; oy <= 1; ++oy) {
                    const FacePoint2D pt{
                        center.x + static_cast<float>(ox) * step,
                        center.y + static_cast<float>(oy) * step};
                    if (!knotwork_inside_face(polygon, face.sides, pt, 1.0e-4f))
                      continue;
                    const math::Vector pt_u =
                        math::gnomonic_lift(pt.x, pt.y, h_over_edge);
                    if (dist_polyline_sphere(pt_u, strands[i], h_over_edge)
                                .dist >= prepared.outer * 0.7f ||
                        dist_polyline_sphere(pt_u, strands[j], h_over_edge)
                                .dist >= prepared.outer * 0.7f)
                      continue;
                    if (knotwork_strand_near(pt_u, strands, strand_count,
                                             h_over_edge, i, j,
                                             prepared.shadow_limit))
                      continue;
                    HS_EXPECT_EQ(knotwork_top_entry(knotwork_face_ray(face, pt),
                                                    prepared, distances)
                                         .entry -
                                     first_entry,
                                 winner);
                    ++checked_diamonds;
                  }
                }
              });
        }
      }
    }
  }
  HS_EXPECT_GT(checked_diamonds, 20);
}

/** @param layers Knotwork layers under an opaque palette.
 * @return Total opacity after crossing shadows. */
inline float knotwork_opacity(const Pattern::SphereKnotwork::Sample &layers) {
  return 1.0f - (1.0f - layers.coverage) *
                    (1.0f - layers.under_coverage * layers.under_transmission) *
                    (1.0f - layers.under2_coverage * layers.under2_trans0 *
                                layers.under2_trans1);
}

/** @brief Adjacent non-crossing strands cast no underpass shadow on each
 *         other. */
inline void test_shader_chain_knotwork_parallel_strands_cast_no_shadow() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  SphereKnotwork::Params parallel_params{};
  parallel_params.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  parallel_params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  parallel_params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
  parallel_params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
  parallel_params.weave = 0.5f;
  parallel_params.line_thickness = 0.25f;
  parallel_params.line_softness = 0.12f;
  const auto prepared = SphereKnotwork::prepare(parallel_params);
  const auto &face = prepared.table->faces[0];
  const auto &polygon =
      (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
  const auto &face_weave = *prepared.weaves[prepared.face_weave[0]];
  FaceWeave::Lines strands{};
  face_weave.fill_centerlines(polygon, strands);
  const int strand_count = face.sides * face_weave.shape.bands;

  const float parallel_h =
      prepared.table->side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
  const float parallel_radius = 1.5f * prepared.outer;
  const auto check_opacity = [&](FacePoint2D pt) {
    const auto s =
        SphereKnotwork::sample(knotwork_face_ray(face, pt), prepared);
    HS_EXPECT_GT(knotwork_opacity(s), 0.99f);
  };
  check_opacity({-0.434f, 0.368f});
  int checked_parallel = 0;
  for (int i = 1; i < strand_count; ++i) {
    if ((face_weave.crosses[0] & (uint32_t{1} << i)) != 0u)
      continue;
    for (int sample_k = 1; sample_k < 20; ++sample_k) {
      const float frac = static_cast<float>(sample_k) * 0.05f;
      const int seg = static_cast<int>(frac * strands[0].segments);
      const float seg_u = frac * static_cast<float>(strands[0].segments) - seg;
      const auto p0 = strands[0].points[seg];
      const auto p1 = strands[0].points[seg + 1];
      const FacePoint2D pt{p0.x + (p1.x - p0.x) * seg_u,
                           p0.y + (p1.y - p0.y) * seg_u};
      const math::Vector pt_u = math::gnomonic_lift(pt.x, pt.y, parallel_h);
      if (dist_polyline_sphere(pt_u, strands[i], parallel_h).dist >=
          parallel_radius)
        continue;
      if (knotwork_strand_near(pt_u, strands, strand_count, parallel_h, 0, i,
                               parallel_radius))
        continue;
      check_opacity(pt);
      ++checked_parallel;
    }
  }
  HS_EXPECT_GT(checked_parallel, 0);
}

/** @brief Crossings at polyline vertices alternate without drops or
 *         duplicates. */
inline void test_shader_chain_knotwork_polyline_vertex_crossings_alternate() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  const KnotworkCrossingCase CASES[] = {
      {KnotworkSolid::CUBE, KnotworkPorts::FOUR, KnotworkCurve::ISLAMIC,
       KnotworkMotif::PARALLEL, 1.0f, 0.08657895f, 0.25f},
      {KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkPorts::FOUR,
       KnotworkCurve::ISLAMIC, KnotworkMotif::COUNTER_WEAVE, 1.0f, 0.08657895f,
       0.25f},
  };
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  for (size_t index = 0; index < std::size(CASES); ++index) {
    HS_CONTEXT("case", index);
    const KnotworkCrossingCase &c = CASES[index];
    int visited = 0;
    const auto vprep = SphereKnotwork::prepare(c.params());
    const auto &vdistances = metrics->prepare(vprep);
    for (uint8_t f : first_faces_by_size(*vprep.table)) {
      HS_CONTEXT("face", f);
      const auto &face = vprep.table->faces[f];
      const auto &poly =
          (*vprep.table->polygons)[face.sides - MIN_POLYGON_SIDES];
      const auto &fw = *vprep.weaves[vprep.face_weave[f]];
      const int bands = fw.shape.bands;
      FaceWeave::Lines fstrands{};
      fw.fill_centerlines(poly, fstrands);
      for (int band = 0; band < bands; ++band) {
        const RibbonPolyline orig = fw.shape.polyline(poly, band);
        HS_EXPECT_EQ(fw.canonical[band].segments, MAX_STRAND_SEGMENTS);
        HS_EXPECT_NEAR(fw.canonical[band].points[0].x, orig.points[0].x,
                       1.0e-5f);
        HS_EXPECT_NEAR(fw.canonical[band].points[0].y, orig.points[0].y,
                       1.0e-5f);
        HS_EXPECT_NEAR(fw.canonical[band].points[MAX_STRAND_SEGMENTS].x,
                       orig.points[MAX_STRAND_SEGMENTS].x, 1.0e-5f);
        HS_EXPECT_NEAR(fw.canonical[band].points[MAX_STRAND_SEGMENTS].y,
                       orig.points[MAX_STRAND_SEGMENTS].y, 1.0e-5f);
        for (int i = 1; i < MAX_STRAND_SEGMENTS; ++i) {
          const FacePoint2D p = fw.canonical[band].points[i];
          for (int e = 0; e < face.sides; ++e) {
            const float d = p.x * poly.normals[e].x + p.y * poly.normals[e].y;
            HS_EXPECT_GT(d, -poly.inradius - 1.0e-5f);
          }
        }

        uint32_t seen_mask = 0u;
        bool expected_over = (band & 1) == 0;
        fw.visit_crossings(
            fstrands, band,
            [&](float t, float cx, float cy, int other, bool is_over) {
              ++visited;
              HS_EXPECT_EQ(is_over, expected_over);
              expected_over = !expected_over;
              seen_mask |= (uint32_t{1} << other);
              HS_EXPECT_NE(fw.crosses[band] & (uint32_t{1} << other), 0u);

              const FacePoint2D pt{cx, cy};
              const float z_self = fw.sample_z(band, t);
              if (is_over)
                HS_EXPECT_GT(z_self, 0.35f);
              else
                HS_EXPECT_LT(z_self, -0.35f);

              const int ob = other % bands;
              const float t_other = knotwork_nearest(pt, fstrands[other]).t;
              const float z_other = fw.sample_z(ob, t_other);
              if (is_over)
                HS_EXPECT_GT(z_self, z_other + 0.5f);
              else
                HS_EXPECT_GT(z_other, z_self + 0.5f);

              if (c.solid == KnotworkSolid::TRUNCATED_OCTAHEDRON &&
                  face.sides == 6) {
                const float h_e =
                    vprep.table
                        ->side_h_over_edge[face.sides - MIN_POLYGON_SIDES];
                const math::Vector pt_u = math::gnomonic_lift(pt.x, pt.y, h_e);
                const auto top = knotwork_top_entry(knotwork_face_ray(face, pt),
                                                    vprep, vdistances);
                HS_EXPECT_GT(top.coverage, 0.5f);
                if (!knotwork_strand_near(pt_u, fstrands, face.sides * bands,
                                          h_e, band, other, vprep.outer,
                                          std::less<>{})) {
                  HS_EXPECT_EQ(top.entry -
                                   vprep.table->face_he_offset[f] * bands,
                               is_over ? band : other);
                }
              }
            });
        HS_EXPECT_EQ(fw.crosses[band], seen_mask);
      }
    }
    HS_EXPECT_GT(visited, 0);
  }
}

/** @brief Loop identities distinguish distinct solids in a reused metric slot. */
inline void test_shader_chain_knotwork_id_cache_solid_key() {
  using namespace Pattern;
  auto cached = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  auto fresh = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  SphereKnotwork::Params params;
  params.weave = 0.27f;
  params.solid = static_cast<uint8_t>(KnotworkSolid::OCTAHEDRON);
  cached->prepare(SphereKnotwork::prepare(params));
  params.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
  cached->prepare(SphereKnotwork::prepare(params));
  params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_TETRAHEDRON);
  const auto prepared = SphereKnotwork::prepare(params);
  const auto &actual = cached->prepare(prepared);
  const auto &expected = fresh->prepare(prepared);
  HS_EXPECT_EQ(actual.count, expected.count);
  HS_EXPECT_TRUE(std::equal(actual.identity.begin(),
                            actual.identity.begin() + actual.count,
                            expected.identity.begin()));
}

/** @brief Routed ports share a tangent and width across face edges. */
inline void test_shader_chain_knotwork_port_coverage() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto state = std::make_unique<Model::State>();
  Model::Params p;
  p.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  for (const auto ports : {KnotworkPorts::TWO, KnotworkPorts::SIX}) {
    const bool basket = ports == KnotworkPorts::SIX;
    HS_CONTEXT(basket ? "basketry" : "triskele");
    p.ports = static_cast<uint8_t>(ports);
    p.motif = static_cast<uint8_t>(basket ? KnotworkMotif::BASKETRY
                                          : KnotworkMotif::TRISKELE);
    p.curve = static_cast<uint8_t>(KnotworkCurve::SPIRAL);
    p.weave = 0.687134f;
    p.line_thickness = 0.07178f;
    // Keep probes on the shoulder of the fade as they cross the seam.
    p.line_softness = 0.5f;
    const auto view = Model::prepare({}, p, *state);
    const auto &table = *view.table;
    const auto &face = table.faces[0];
    const auto &polygon = (*table.polygons)[face.sides - MIN_POLYGON_SIDES];
    const auto &weave = *view.weaves[view.face_weave[0]];

    const auto chord = [&](const auto &line, int i, int step, int edge) {
      const auto a = line.points[i], b = line.points[i + step];
      const auto n = polygon.normals[edge];
      return FacePoint2D{(b.x - a.x) * n.x + (b.y - a.y) * n.y,
                         (b.x - a.x) * n.y - (b.y - a.y) * n.x};
    };
    const auto start = chord(weave.canonical[0], 0, 1, 0);
    const int incoming = weave.shape.bands - 1;
    const auto &line = weave.canonical[incoming];
    const auto end =
        chord(line, line.segments, -1, weave.shape.skip_for(incoming));
    HS_EXPECT_NEAR(start.x, end.x, 1.0e-6f);
    const float r = polygon.inradius;
    const float offset = 0.5f - 1.0f / (2 * weave.shape.bands + 1);
    const float shear =
        r * offset / (r * r + weave.shape.depth * weave.shape.depth);
    HS_EXPECT_NEAR(start.y - shear * start.x, end.y + shear * end.x, 1.0e-6f);
    HS_EXPECT_GT(fabsf(start.y), 0.05f);

    const auto *grid = view.grids[view.face_weave[0]];
    HS_EXPECT_TRUE(grid && grid->grid_valid);
    auto scan = view;
    scan.grids = {};
    for (int edge = 0; edge < face.sides; ++edge) {
      const auto a = polygon.vertices[edge], b = polygon.vertices[edge + 1];
      const auto n = polygon.normals[edge];
      const auto coverage = [&](const auto &prepared, float u, float h) {
        const FacePoint2D q{a.x + u * (b.x - a.x) + h * n.x,
                            a.y + u * (b.y - a.y) + h * n.y};
        return SphereKnotwork::sample(knotwork_face_ray(face, q), prepared)
            .coverage;
      };
      constexpr float EPS = 1.0e-5f;
      if (!basket)
        HS_EXPECT_GT(coverage(view, 0.395f, -EPS), 0.2f);
      for (int i = 20; i <= 180; ++i) {
        const float u = static_cast<float>(i) / 200.0f;
        const float inside = coverage(view, u, EPS);
        HS_EXPECT_NEAR(inside, coverage(view, u, -EPS), 0.002f);
        HS_EXPECT_NEAR(inside, coverage(scan, u, EPS), 0.0001f);
        HS_EXPECT_NEAR(inside, coverage(scan, u, -EPS), 0.002f);
      }
    }
  }
}

/** @brief Unsigned turn between directed great-circle tangents.
 * @param a Incoming arc's start.
 * @param b Joined vertex.
 * @param c Outgoing arc's end.
 * @return Turn angle in degrees. */
inline float knotwork_sphere_turn_deg(const math::Vector &a,
                                      const math::Vector &b,
                                      const math::Vector &c) {
  const math::Vector tin = (b * math::dot(a, b) - a).normalized();
  const math::Vector tout = (c - b * math::dot(c, b)).normalized();
  const float cs = hs::clamp(math::dot(tin, tout), -1.0f, 1.0f);
  const float sn = math::dot(b, math::cross(tin, tout));
  return fabsf(atan2f(sn, cs)) * (180.0f / math::PI_F);
}

/** @brief Spherical turn at an interior ribbon vertex.
 * @param face Face frame containing the ribbon.
 * @param line Ribbon centerline in face coordinates.
 * @param i Interior vertex index.
 * @return Turn angle in degrees. */
inline float
knotwork_turn_at(const Pattern::PolygonFaceFrame &face,
                 const Pattern::knotwork_detail::RibbonPolyline &line, int i) {
  return knotwork_sphere_turn_deg(
      knotwork_face_ray(face, line.points[i - 1]).value(),
      knotwork_face_ray(face, line.points[i]).value(),
      knotwork_face_ray(face, line.points[i + 1]).value());
}

/** @brief Smooth curves and protected corners respect their turn limits. */
inline void test_shader_chain_knotwork_curve_turns() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto state = std::make_unique<Model::State>();
  struct SmoothCase {
    KnotworkCurve curve;
    KnotworkMotif motif;
    float max_port_turn;
    float max_shoulder_turn;
    float max_interior_turn;
  };
  const SmoothCase SMOOTH_CASES[] = {
      {KnotworkCurve::SPIRAL, KnotworkMotif::COUNTER_WEAVE, 18.0f, 30.0f,
       44.0f},
      {KnotworkCurve::SERPENTINE, KnotworkMotif::COUNTER_WEAVE, 18.0f, 30.0f,
       30.0f},
      {KnotworkCurve::S_CURVE, KnotworkMotif::COUNTER_WEAVE, 18.0f, 30.0f,
       32.0f},
      {KnotworkCurve::OGEE, KnotworkMotif::COUNTER_WEAVE, 18.0f, 20.0f, 20.0f},
      {KnotworkCurve::OGEE, KnotworkMotif::TWISTED_ROPE, 18.0f, 30.0f, 30.0f},
  };
  Model::Params sp{};
  sp.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  sp.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  sp.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  sp.weave = 0.973684f;
  sp.line_thickness = 0.11f;
  sp.line_softness = 0.25f;
  for (const SmoothCase &sc : SMOOTH_CASES) {
    HS_CONTEXT("smooth_curve", static_cast<int>(sc.curve));
    sp.curve = static_cast<uint8_t>(sc.curve);
    sp.motif = static_cast<uint8_t>(sc.motif);
    const auto view = Model::prepare({}, sp, *state);
    const auto &table = *view.table;
    const auto &face_a = table.faces[0];
    const auto &weave = *view.weaves[view.face_weave[0]];
    const auto twin = table.twins[table.face_he_offset[0] + 0];
    const auto &face_b = table.faces[twin.face];
    const auto &incoming = *view.weaves[view.face_weave[twin.face]];
    FaceWeave::Lines lines{};
    incoming.fill_centerlines(
        (*table.polygons)[face_b.sides - MIN_POLYGON_SIDES], lines);
    for (int b = 0; b < weave.shape.bands; ++b) {
      const auto &la = weave.canonical[b];
      const int inc_b = weave.shape.mate_band(b);
      const int s_b = knotwork_entry_side(incoming.shape, twin.edge, inc_b);
      const auto &lb = lines[s_b * incoming.shape.bands + inc_b];
      const float port_turn = knotwork_sphere_turn_deg(
          knotwork_face_ray(face_b, lb.points[lb.segments - 1]).value(),
          knotwork_face_ray(face_a, la.points[0]).value(),
          knotwork_face_ray(face_a, la.points[1]).value());
      HS_EXPECT_LT(port_turn, sc.max_port_turn);
      for (int i = 1; i < la.segments; ++i) {
        const float turn = knotwork_turn_at(face_a, la, i);
        if (i <= 2 || i >= la.segments - 2)
          HS_EXPECT_LT(turn, sc.max_shoulder_turn);
        HS_EXPECT_LT(turn, sc.max_interior_turn);
      }
    }
  }

  for (auto curve :
       {KnotworkCurve::GOTHIC, KnotworkCurve::GIRIH, KnotworkCurve::BAROQUE}) {
    HS_CONTEXT("corner_curve", static_cast<int>(curve));
    const bool steps = curve == KnotworkCurve::BAROQUE;
    sp.curve = static_cast<uint8_t>(curve);
    sp.motif = static_cast<uint8_t>(steps ? KnotworkMotif::MEANDER
                                          : KnotworkMotif::COUNTER_WEAVE);
    const auto view = Model::prepare({}, sp, *state);
    const auto &face = view.table->faces[0];
    const auto &weave = *view.weaves[view.face_weave[0]];
    const int corner = steps ? 3 : curve == KnotworkCurve::GIRIH ? 4 : 6;
    float max_corner = 0.0f;
    for (int b = 0; b < weave.shape.bands; ++b) {
      const auto &line = weave.canonical[b];
      for (int i : {corner, line.segments - corner})
        max_corner = fmaxf(max_corner, knotwork_turn_at(face, line, i));
      if (!steps)
        for (int i : {1, 2, line.segments - 2, line.segments - 1})
          HS_EXPECT_LT(knotwork_turn_at(face, line, i), 20.0f);
    }
    HS_EXPECT_GT(max_corner, steps                           ? 90.0f
                             : curve == KnotworkCurve::GIRIH ? 15.0f
                                                             : 70.0f);
  }
}

/** @brief Samples a bowed strand span independently of the hit test.
 * @param start,end Unit endpoint rays.
 * @param bends Quantized strand slopes.
 * @param i Span index.
 * @param segments Strand span count.
 * @param t Fraction along the span.
 * @return Unit ray on the bowed span. */
inline math::Vector
knotwork_bend_ray(math::Vector start, math::Vector end,
                  const Pattern::knotwork_detail::RibbonBends &bends, int i,
                  int segments, float t) {
  const float u = 1.0f - t;
  const float taper = i == 0 ? t : i == segments - 1 ? u : 1.0f;
  const float bow = u * t * (u * bends.slope(i) + t * bends.slope(i + 1)) /
                    Pattern::knotwork_detail::RibbonBends::SLOPE_SCALE * taper;
  return (start * u + end * t - math::cross(start, end) * bow).normalized();
}

/** @brief The cube leaf weave joins smoothly and projects its bows. */
inline void test_shader_chain_knotwork_cube_leaf_seam() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto state = std::make_unique<Model::State>();
  Model::Params sp{};
  sp.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  sp.line_softness = 0.25f;
  sp.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
  sp.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  sp.curve = static_cast<uint8_t>(KnotworkCurve::SPIRAL);
  sp.motif = static_cast<uint8_t>(KnotworkMotif::TREE_OF_LIFE);
  sp.weave = 0.535087f;
  sp.line_thickness = 0.051608f;
  const auto cube = Model::prepare({}, sp, *state);
  const auto &table = *cube.table;
  const auto &face = table.faces[0];
  const auto &weave = *cube.weaves[cube.face_weave[0]];
  const auto twin = table.twins[table.face_he_offset[0]];
  const auto &neighbor = table.faces[twin.face];
  const auto &incoming = *cube.weaves[cube.face_weave[twin.face]];
  FaceWeave::Lines lines{};
  incoming.fill_centerlines(
      (*table.polygons)[neighbor.sides - MIN_POLYGON_SIDES], lines);
  for (int b = 0; b < weave.shape.bands; ++b) {
    HS_CONTEXT("cube_band", b);
    const auto &line = weave.canonical[b];
    const int side = knotwork_entry_side(incoming.shape, twin.edge, b);
    const auto &other = lines[side * incoming.shape.bands + b];
    const float seam = knotwork_sphere_turn_deg(
        knotwork_face_ray(neighbor, other.points[other.segments - 1]).value(),
        knotwork_face_ray(face, line.points[0]).value(),
        knotwork_face_ray(face, line.points[1]).value());
    HS_EXPECT_LT(seam, 0.1f);
    for (int i = 1; i < line.segments; ++i) {
      if (b == 0 && i == 5) {
        HS_EXPECT_GT(knotwork_turn_at(face, line, i), 150.0f);
        HS_EXPECT_TRUE(weave.bends[b].slope(i) == 0);
      } else {
        HS_EXPECT_LT(knotwork_turn_at(face, line, i), 32.0f);
      }
    }
    const auto &bends = weave.bends[b];
    bool curved = false;
    for (int i = 0; i < line.segments; ++i) {
      const auto lift = [&](int j) {
        return math::gnomonic_lift(line.points[j].x, line.points[j].y,
                                   weave.shape.depth);
      };
      const auto a = lift(i), z = lift(i + 1);
      const auto arc = math::make_spherical_arc(a, z);
      const auto point = knotwork_bend_ray(a, z, bends, i, line.segments, 0.5f);
      curved |= fabsf(math::dot(point, arc.normal)) > 0.0005f;
      float t = 0.0f;
      HS_EXPECT_LT(bends.project(point, arc, i, t), 1.0e-10f);
      HS_EXPECT_NEAR(t, 0.5f, 1.0e-4f);
    }
    HS_EXPECT_TRUE(curved);
  }
}

/** @brief The lobed weave has protected lobe turns and smooth port shoulders. */
inline void test_shader_chain_knotwork_lobed_turns() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto state = std::make_unique<Model::State>();
  Model::Params sp{};
  sp.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  sp.line_softness = 0.25f;
  sp.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  sp.solid = static_cast<uint8_t>(KnotworkSolid::ICOSAHEDRON);
  sp.curve = static_cast<uint8_t>(KnotworkCurve::LOBED);
  sp.motif = static_cast<uint8_t>(KnotworkMotif::COUNTER_WEAVE);
  sp.weave = 0.9736842f;
  sp.line_thickness = 0.07447369f;
  const auto lobed = Model::prepare({}, sp, *state);
  const auto &face = lobed.table->faces[0];
  const auto &line = lobed.weaves[lobed.face_weave[0]]->canonical[0];
  for (int i : {3, line.segments - 3}) {
    HS_EXPECT_GT(knotwork_turn_at(face, line, i), 55.0f);
    HS_EXPECT_TRUE(lobed.weaves[lobed.face_weave[0]]->bends[0].slope(i) == 0);
    HS_EXPECT_LT(knotwork_turn_at(face, line, i), 85.0f);
  }
  for (int i : {1, line.segments - 1})
    HS_EXPECT_LT(knotwork_turn_at(face, line, i), 50.0f);
}

/** @brief Lotus weaves place their sharpest turns at the midpoint. */
inline void test_shader_chain_knotwork_lotus_midpoints() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto state = std::make_unique<Model::State>();
  Model::Params sp{};
  sp.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  sp.line_softness = 0.25f;
  sp.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  sp.solid = static_cast<uint8_t>(KnotworkSolid::ICOSIDODECAHEDRON);
  sp.curve = static_cast<uint8_t>(KnotworkCurve::CLOVER);
  sp.motif = static_cast<uint8_t>(KnotworkMotif::LOTUS);
  sp.weave = 0.535087f;
  sp.line_thickness = 0.070438f;
  const auto lotus = Model::prepare({}, sp, *state);
  for (int sides : {3, 5}) {
    HS_CONTEXT("lotus_sides", sides);
    int f = 0;
    while (f < lotus.table->face_count && lotus.table->faces[f].sides != sides)
      ++f;
    HS_EXPECT_LT(f, lotus.table->face_count);
    if (f == lotus.table->face_count)
      continue;
    const auto &face = lotus.table->faces[f];
    const auto &weave = *lotus.weaves[lotus.face_weave[f]];
    for (int b = 0; b < weave.shape.bands; ++b) {
      const auto &line = weave.canonical[b];
      const int mid = line.segments / 2;
      for (int i = 1; i < line.segments; ++i) {
        if (i != mid)
          HS_EXPECT_LT(knotwork_turn_at(face, line, i), 28.0f);
      }
      if (sides == 5 || b == 1)
        HS_EXPECT_GT(knotwork_turn_at(face, line, mid), 38.0f);
    }
  }
}

/**
 * @brief Mixed-polygon knotwork recipe with per-size motifs and curves.
 * @return Truncated cuboctahedron parameters.
 */
inline Pattern::SphereKnotwork::Params knotwork_mixed_route_params() {
  using namespace Pattern;
  SphereKnotwork::Params p;
  p.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_CUBOCTAHEDRON);
  p.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  p.motif = static_cast<uint8_t>(KnotworkMotif::LOTUS);
  p.small_motif = 1 + static_cast<uint8_t>(KnotworkMotif::BASKETRY);
  p.middle_motif = 1 + static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
  p.middle_curve = 1 + static_cast<uint8_t>(KnotworkCurve::SPIRAL);
  p.small_curve = 1 + static_cast<uint8_t>(KnotworkCurve::SERPENTINE);
  return p;
}

/** @brief Mixed polygon routes share endpoint phases across band reversals. */
inline void test_shader_chain_knotwork_route_endpoint_phases() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  const auto view = SphereKnotwork::prepare(knotwork_mixed_route_params());
  const auto &table = *view.table;
  const auto &metrics = cache->prepare(view);
  for (int f = 0; f < table.face_count; ++f) {
    const auto &shape = view.weaves[view.face_weave[f]]->shape;
    HS_EXPECT_TRUE(shape.motif == (shape.sides == 4 ? KnotworkMotif::BASKETRY
                                   : shape.sides == 6
                                       ? KnotworkMotif::RINGED_STAR
                                       : KnotworkMotif::LOTUS));
    HS_EXPECT_TRUE(shape.curve == (shape.sides == 4 ? KnotworkCurve::SERPENTINE
                                   : shape.sides == 6 ? KnotworkCurve::SPIRAL
                                                      : KnotworkCurve::CELTIC));
    for (int s = 0; s < shape.sides; ++s) {
      for (int b = 0; b < shape.bands; ++b) {
        const auto [twin, band] = knotwork_exit(table, shape, f, s, b);
        const int n = view.weaves[view.face_weave[f]]->canonical[b].segments;
        const auto end = metrics.ribbon(view, f, s, b, {n, 0.0f});
        const auto start =
            metrics.ribbon(view, twin.face, twin.edge, band, {0, 0.0f});
        HS_EXPECT_EQ(end.identity, start.identity);
        HS_EXPECT_EQ(end.progress, start.progress);
        HS_EXPECT_EQ(end.distance, start.distance);
        HS_EXPECT_GT(metrics.ribbon(view, f, s, b, {n / 2, 0.0f}).progress,
                     metrics.ribbon(view, f, s, b, {0, 0.0f}).progress);
      }
    }
  }
}

/** @return A recipe that fills the knotwork metric table. */
inline Pattern::SphereKnotwork::Params knotwork_maximal_params() {
  using namespace Pattern;
  SphereKnotwork::Params maximal;
  maximal.solid =
      static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON);
  maximal.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  maximal.center = static_cast<uint8_t>(KnotworkCenter::CONCENTRIC);
  maximal.vertex = static_cast<uint8_t>(KnotworkVertex::MEDALLION);
  maximal.weave = 0.17f;
  return maximal;
}

/** @brief Ribbon arc lengths match geodesic loop lengths. */
inline void test_shader_chain_knotwork_arc_metrics() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  const auto verify_arcs = [&](const SphereKnotwork::Prepared &prepared) {
    const auto &data = cache->prepare(prepared);
    const auto &solid = *prepared.table;
    std::vector<double> lengths(data.ribbon_loops);
    std::vector<bool> seen(data.ribbons);
    double longest_arc = 0.0;
    int loop = 0;
    for (int f = 0; f < solid.face_count; ++f) {
      const auto &shape = prepared.weaves[prepared.face_weave[f]]->shape;
      for (int s = 0; s < shape.sides; ++s) {
        for (int b = 0; b < shape.bands; ++b) {
          int face = f, side = s, band = b;
          const int first = (solid.face_he_offset[f] + s) * shape.bands + b;
          if (seen[first])
            continue;
          do {
            const auto &weave = *prepared.weaves[prepared.face_weave[face]];
            const auto &frame = solid.faces[face];
            const auto &line = weave.canonical[band];
            const auto &rot = (*solid.polygons)[frame.sides - MIN_POLYGON_SIDES]
                                  .rotations[side];
            const auto point = [&](int i) {
              const auto p = line.points[i];
              return knotwork_face_ray(frame, {p.x * rot.x - p.y * rot.y,
                                               p.x * rot.y + p.y * rot.x})
                  .value();
            };
            const int index =
                (solid.face_he_offset[face] + side) * shape.bands + band;
            HS_EXPECT_FALSE(seen[index]);
            seen[index] = true;
            const auto arc_between = [](math::Vector start, math::Vector end) {
              const double dx = static_cast<double>(end.x) - start.x;
              const double dy = static_cast<double>(end.y) - start.y;
              const double dz = static_cast<double>(end.z) - start.z;
              return 2.0 *
                     std::asin(0.5 * std::sqrt(dx * dx + dy * dy + dz * dz));
            };
            double piece_length = 0;
            for (int i = 0; i < line.segments; ++i)
              piece_length += arc_between(point(i), point(i + 1));
            const double piece_start = lengths[loop];
            for (int i = 0; i < line.segments; ++i) {
              const auto hit =
                  data.ribbon(prepared, face, side, band, {i, 0.0f});
              HS_EXPECT_EQ(hit.identity,
                           data.identity[loop] *
                               SphereKnotwork::Metrics::IDENTITY_SCALE);
              HS_EXPECT_EQ(floorf(hit.piece), static_cast<float>(index));
              HS_EXPECT_NEAR(hit.piece - index,
                             (lengths[loop] - piece_start) / piece_length,
                             1e-4);
              HS_EXPECT_NEAR(hit.distance, lengths[loop],
                             1e-4 * data.loops[loop].length);
              HS_EXPECT_NEAR(hit.progress,
                             lengths[loop] / data.loops[loop].length, 1e-4);
              const auto start = point(i), end = point(i + 1);
              const auto arc_frame = math::make_spherical_arc(start, end);
              for (float w : {0.25f, 0.5f, 0.75f}) {
                const auto q = (start * (1.0f - w) + end * w).normalized();
                // Moving off the great circle preserves the projected angle.
                const auto ray = (q + arc_frame.normal * 0.04f).normalized();
                const auto partial =
                    data.ribbon(prepared, face, side, band,
                                ArcHit::project(i, ray, arc_frame));
                const float arc =
                    atan2f(math::cross(start, q).length(), math::dot(start, q));
                HS_EXPECT_NEAR(partial.distance, lengths[loop] + arc,
                               1e-4 * data.loops[loop].length);
                const float chord = math::spherical_arc_chord_param(
                    math::dot(q, arc_frame.caps.start),
                    math::dot(q, arc_frame.caps.end));
                const auto sampled = data.ribbon(
                    prepared, face, side, band,
                    data.segments[prepared.face_weave[face]][band].at(
                        (static_cast<float>(i) + chord) / line.segments,
                        line.segments));
                HS_EXPECT_NEAR(sampled.distance, lengths[loop] + arc,
                               1e-4 * data.loops[loop].length);
              }
              const double segment_arc = arc_between(start, end);
              lengths[loop] += segment_arc;
              longest_arc = std::max(longest_arc, segment_arc);
            }
            const auto [twin, next_band] =
                knotwork_exit(solid, weave.shape, face, side, band);
            face = twin.face;
            side = twin.edge;
            band = next_band;
          } while (face != f || side != s || band != b);
          HS_EXPECT_NEAR(lengths[loop], data.loops[loop].length,
                         1e-4 * lengths[loop]);
          ++loop;
        }
      }
    }
    HS_EXPECT_EQ(loop, data.ribbon_loops);
    return longest_arc;
  };
  verify_arcs(SphereKnotwork::prepare(knotwork_mixed_route_params()));
  verify_arcs(SphereKnotwork::prepare(knotwork_maximal_params()));

  // Chord and angular progress diverge on the long arc.
  SphereKnotwork::Params long_arc;
  long_arc.solid = static_cast<uint8_t>(KnotworkSolid::TETRAHEDRON);
  long_arc.curve = static_cast<uint8_t>(KnotworkCurve::OGEE);
  long_arc.motif = static_cast<uint8_t>(KnotworkMotif::CHAINMAIL);
  long_arc.center = static_cast<uint8_t>(KnotworkCenter::NONE);
  long_arc.weave = 0.0f;
  long_arc.line_thickness = 0.25f;
  HS_EXPECT_GT(verify_arcs(SphereKnotwork::prepare(long_arc)), 0.6);
}

/** @brief The metric cache rebuilds only for changed recipes. */
inline void test_shader_chain_knotwork_metric_cache_reuse() {
  using namespace Pattern;
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  cache->prepare(SphereKnotwork::prepare(knotwork_mixed_route_params()));
  auto maximal = knotwork_maximal_params();
  const auto largest = SphereKnotwork::prepare(maximal);
  const auto &counts = cache->prepare(largest);
  HS_EXPECT_EQ(
      static_cast<size_t>(counts.ribbons + counts.count - counts.ribbon_loops),
      SphereKnotwork::Metrics::MAX_ENTRIES);
  cache->prepare(largest);
  HS_EXPECT_EQ(cache->builds, 2u);
  HS_EXPECT_EQ(knotwork_identity_count(counts), size_t{counts.count});
  maximal.curve = static_cast<uint8_t>(KnotworkCurve::OGEE);
  const auto &other = cache->prepare(SphereKnotwork::prepare(maximal), &counts);
  HS_EXPECT_NE(&other, &counts);
  maximal.line_thickness *= 0.75f;
  cache->prepare(SphereKnotwork::prepare(maximal), &counts);
  HS_EXPECT_EQ(cache->builds, 4u);
  HS_EXPECT_EQ(
      static_cast<size_t>(counts.ribbons + counts.count - counts.ribbon_loops),
      SphereKnotwork::Metrics::MAX_ENTRIES);
}

/** @brief Center and vertex ornament hits report their strand identities. */
inline void test_shader_chain_knotwork_ornament_ids() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  SphereKnotwork::Params loops;
  loops.center = static_cast<uint8_t>(KnotworkCenter::CONCENTRIC);
  loops.vertex = static_cast<uint8_t>(KnotworkVertex::MEDALLION);
  loops.line_thickness = 0.02f;
  loops.line_softness = 0.001f;
  const auto ornaments = SphereKnotwork::prepare(loops);
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  const auto &data = metrics->prepare(ornaments);
  const auto &solid = *ornaments.table;
  const auto &weave = *ornaments.weaves[ornaments.face_weave[0]];
  const VertexFrame frame(solid, 0);
  const int ids = static_cast<int>(knotwork_identity_count(data));
  HS_EXPECT_EQ(ids, static_cast<int>(data.count));
  const float scale = 1.0f / static_cast<float>(ids - 1);
  const int vertices = ids - 2 * solid.vertex_count;
  for (int c = 0; c < 2; ++c) {
    const float r = weave.center_curve(c).radius;
    const float v = ornaments.vertex_weave->curves[c].radius;
    const float face_id = c ? (vertices - solid.face_count) * scale
                            : data.identity[data.centers[0]] *
                                  SphereKnotwork::Metrics::IDENTITY_SCALE;
    const float vertex_id = (vertices + c) * scale;
    bool center_hit = false, vertex_hit = false;
    for (int i = 0; i < 32; ++i) {
      const float phi = math::TWO_PI_F * i / 32;
      const float x = cosf(phi), y = sinf(phi);
      const auto center = knotwork_identity(
          knotwork_face_ray(solid.faces[0], {x * r, y * r}), ornaments, data);
      const auto ray =
          frame.axis * frame.depth + frame.x * (x * v) + frame.y * (y * v);
      const auto vertex = knotwork_identity(
          SphereDirection::admit(ray.normalized()), ornaments, data);
      center_hit |= center.coverage > 0.99f && center.under_coverage == 0.0f &&
                    fabsf(center.value - face_id) < 1e-4f;
      vertex_hit |= vertex.coverage > 0.99f && vertex.under_coverage == 0.0f &&
                    fabsf(vertex.value - vertex_id) < 1e-4f;
    }
    HS_EXPECT_TRUE(center_hit);
    HS_EXPECT_TRUE(vertex_hit);
  }
}

/** @brief Every point well within a trefoil's inner radius is inside it. */
inline void test_shader_chain_knotwork_trefoil_containment() {
  using namespace Pattern::knotwork_detail;
  constexpr Ornament TREFOIL{0.18f, 1.0f, 3, 0.061f, Ornament::MAX_STEPS};
  constexpr float INNER = TREFOIL.radius - TREFOIL.amplitude;
  HS_EXPECT_TRUE(TREFOIL.nearest({-0.5f * INNER, 0.0f}).inside);
  for (int axis = 0; axis < 2 * TREFOIL.lobes; ++axis) {
    HS_CONTEXT("axis", axis);
    const float angle = math::PI_F * axis / TREFOIL.lobes;
    const float x = cosf(angle), y = sinf(angle);
    for (int step = 1; step <= 64; ++step) {
      const float r = INNER * step / 80.0f;
      HS_EXPECT_TRUE(TREFOIL.nearest({r * x, r * y}).inside);
    }
    const float beyond = 1.5f * (TREFOIL.radius + TREFOIL.amplitude);
    HS_EXPECT_FALSE(TREFOIL.nearest({beyond * x, beyond * y}).inside);
  }
}

/** @brief Reset clears the solid identity and vertex topology. */
inline void test_shader_chain_knotwork_solid_reset() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto table = std::make_unique<PolygonSolidTable>();
  build_polygon_solid_table(KnotworkSolid::CUBE, *table, polygon_geometries());
  HS_EXPECT_TRUE(table->ready);
  HS_EXPECT_GT(table->vertex_count, 0);

  table->reset();
  HS_EXPECT_TRUE(!table->ready);
  HS_EXPECT_TRUE(table->solid == KnotworkSolid{});
  HS_EXPECT_EQ(table->vertex_count, 0);
  for (const auto vertex : table->corner)
    HS_EXPECT_EQ(vertex, 0);
  for (const auto &incident : table->incident) {
    HS_EXPECT_EQ(incident.face, 0);
    HS_EXPECT_EQ(incident.edge, 0);
  }
}

/** @brief The cube lookup preserves the winning selector on cell boundaries. */
inline void test_shader_chain_knotwork_face_cells() {
  using namespace Pattern;
  auto cache = std::make_unique<knotwork_detail::PolygonSolidCache>();
  for (size_t i = 0; i < Solids::BASE_MESH_COUNT; ++i) {
    const auto &table = *cache->get(static_cast<KnotworkSolid>(i));
    if (!table.uses_face_cells())
      continue;
    HS_CONTEXT("solid", static_cast<int>(i));
    unsigned indexed = 0;
    for (const auto &face : table.cells)
      for (const auto &row : face)
        for (const auto &cell : row)
          indexed += cell.count > 0;
    HS_EXPECT_GT(indexed, 0u);
    const auto check = [&](math::Vector dir) {
      const auto expected = solid_face_detail::nearest_face(
          dir, [&](uint8_t f) { return table.faces[f].selector; },
          table.antipodes, table.pair_count, table.face_count);
      const auto hit = table.select_face(dir);
      HS_EXPECT_EQ(hit.index, expected.index);
      HS_EXPECT_EQ(hit.projection, expected.projection);
    };
    constexpr int SIDE = PolygonSolidTable::FaceCell::SIDE;
    for (int face = 0; face < 6; ++face)
      for (int y = -SIDE; y <= SIDE; ++y)
        for (int x = -SIDE; x <= SIDE; ++x)
          check(math::cube_face_point(face, float(x) / SIDE, float(y) / SIDE)
                    .normalized());
    for (int j = 0; j < 2048; ++j)
      check(math::fib_spiral(2048, 0.37f, j));
  }
}

/** @brief Cell glow has one angular scale inside and across mixed faces. */
inline void test_shader_chain_knotwork_cell_glow_scale() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  SphereKnotwork::Params params;
  params.solid = static_cast<uint8_t>(KnotworkSolid::CUBOCTAHEDRON);
  params.output = static_cast<uint8_t>(KnotworkOutput::CELL_GLOW);
  const auto prepared = SphereKnotwork::prepare(params);
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  const auto &metrics = cache->prepare(prepared);
  const auto &table = *prepared.table;
  const auto scale = [&](int face, int edge, float inset) {
    const auto &frame = table.faces[face];
    const auto &poly = (*table.polygons)[frame.sides - MIN_POLYGON_SIDES];
    const auto mid = polygon_port(poly, edge, 0, 1);
    const auto n = poly.normals[edge];
    const auto ray =
        knotwork_face_ray(frame, {mid.x + n.x * inset, mid.y + n.y * inset});
    float span = 0;
    SphereKnotwork::sample(
        ray, prepared, metrics,
        [&](float value, float cell, float distance, float id, float) {
          HS_EXPECT_EQ(id, static_cast<float>(face));
          HS_EXPECT_TRUE(cell > 0 && cell < 1);
          if (cell > 0)
            span = distance / cell;
          return value;
        });
    HS_EXPECT_GT(span, 0.0f);
    return span;
  };
  const auto twin = table.twins[table.face_he_offset[0]];
  HS_EXPECT_NE(table.faces[0].sides, table.faces[twin.face].sides);
  const float span = scale(0, 0, 1e-5f);
  HS_EXPECT_NEAR(span, scale(twin.face, twin.edge, 1e-5f), 1e-6f);
  HS_EXPECT_NEAR(span, scale(0, 0, 0.08f), 1e-6f);
  HS_EXPECT_NEAR(span, scale(twin.face, twin.edge, 0.08f), 1e-6f);
  HS_EXPECT_NEAR(sinf(span + asinf(prepared.outer)) - prepared.outer,
                 prepared.cell_denom, 1e-6f);
}

/** @brief Compares adjacent faces along every shared edge.
 * @param params Knotwork recipe. */
inline void
check_knotwork_edge_seams(const Pattern::SphereKnotwork::Params &params) {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  HS_CONTEXT("solid", static_cast<int>(params.solid));
  auto crossings = std::make_unique<FaceWeaveCache>();
  auto solids = std::make_unique<PolygonSolidCache>();
  auto grids = std::make_unique<SectorGridCache>();
  const auto prepared =
      SphereKnotwork::prepare(params, *crossings, *solids, grids.get());
  auto uncached = prepared;
  uncached.grids = {};
  uncached.join_limit = prepared.shadow_limit;
  const bool glow = prepared.output == KnotworkOutput::CELL_GLOW;
  const auto &table = *prepared.table;
  for (int f = 0; f < table.face_count; ++f) {
    for (int edge = 0; edge < table.faces[f].sides; ++edge) {
      const int he = table.face_he_offset[f] + edge;
      const auto twin = table.twins[he];
      if (twin.face < f)
        continue;
      const auto a = VertexFrame(table, table.corner[he]).axis;
      const auto b =
          VertexFrame(table,
                      table.corner[table.face_he_offset[twin.face] + twin.edge])
              .axis;
      for (int step = 1; step < 100; ++step) {
        const float t = step * 0.01f;
        const auto point = a * (1.0f - t) + b * t;
        const auto sample = [&](int face) {
          const auto dir =
              (point + table.faces[face].selector * 1e-6f).normalized();
          HS_EXPECT_EQ(table.select_face(dir).index, face);
          const auto ray = SphereDirection::admit(dir);
          const auto hit = SphereKnotwork::sample(ray, prepared);
          const auto ref = SphereKnotwork::sample(ray, uncached);
          if (glow) {
            HS_EXPECT_NEAR(hit.value, ref.value, 1e-6f);
            return hit.value;
          }
          HS_EXPECT_NEAR(hit.coverage, ref.coverage, 1e-4f);
          if (prepared.vertex_weave) {
            HS_EXPECT_NEAR(knotwork_opacity(hit), knotwork_opacity(ref), 1e-4f);
            return knotwork_opacity(hit);
          }
          return hit.coverage;
        };
        HS_EXPECT_NEAR(sample(f), sample(twin.face), glow ? 1e-4f : 1e-3f);
      }
    }
  }
}

/** @brief Same-edge returns extend across faces with different weaves. */
inline void test_shader_chain_knotwork_return_seams() {
  using namespace Pattern;
  SphereKnotwork::Params params;
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::RANDOM);
  for (auto solid :
       {KnotworkSolid::DODECAHEDRON, KnotworkSolid::TRIAKIS_TETRAHEDRON}) {
    params.solid = static_cast<uint8_t>(solid);
    check_knotwork_edge_seams(params);
  }
  params.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::DUAL_FACE);
  params.weave = 1.0f / 3.0f;
  check_knotwork_edge_seams(params);
}

/** @brief Vertex-loop shadows stay continuous across cube edges. */
inline void test_shader_chain_knotwork_vertex_shadow_seams() {
  using namespace Pattern;
  SphereKnotwork::Params params;
  params.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::DUAL_FACE);
  params.vertex = static_cast<uint8_t>(KnotworkVertex::LOOP);
  for (auto ports :
       {KnotworkPorts::TWO, KnotworkPorts::FOUR, KnotworkPorts::SIX}) {
    HS_CONTEXT("ports", static_cast<int>(ports));
    params.ports = static_cast<uint8_t>(ports);
    check_knotwork_edge_seams(params);
  }
}

/** @brief Cell glow stays continuous across asymmetric ribbon layouts. */
inline void test_shader_chain_knotwork_cell_glow_corner() {
  using namespace Pattern;
  SphereKnotwork::Params params;
  params.solid = static_cast<uint8_t>(KnotworkSolid::CUBOCTAHEDRON);
  params.output = static_cast<uint8_t>(KnotworkOutput::CELL_GLOW);
  params.weave = 0.0f;
  params.line_thickness = 0.02f;
  check_knotwork_edge_seams(params);

  auto ornament = params;
  for (uint8_t solid = std::size(Solids::simple_registry);
       solid < Solids::BASE_MESH_COUNT; ++solid) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    ornament.solid = solid;
    for (auto vertex : {KnotworkVertex::LOOP, KnotworkVertex::TREFOIL,
                        KnotworkVertex::MEDALLION}) {
      HS_CONTEXT("vertex", static_cast<int>(vertex));
      ornament.vertex = static_cast<uint8_t>(vertex);
      const auto prepared = SphereKnotwork::prepare(ornament);
      HS_EXPECT_TRUE(prepared.vertex_weave != nullptr);
      const auto &table = *prepared.table;
      for (int edge = 0; edge < table.faces[0].sides; ++edge) {
        const knotwork_detail::FaceSector sector(table, 0, edge);
        const auto midpoint = (sector.a + sector.b) * 0.5f;
        const auto offset = (sector.b - sector.a) * 1e-4f;
        for (int step = 1; step < 20; ++step) {
          const auto point =
              sector.center + (midpoint - sector.center) * (step * 0.05f);
          const auto glow = [&](float side) {
            const auto dir =
                SphereDirection::admit((point + offset * side).normalized());
            return SphereKnotwork::sample(dir, prepared).value;
          };
          const float left = glow(-1), right = glow(1);
          const float adjacent =
              fmaxf(fabsf(left - glow(-3)), fabsf(right - glow(3)));
          HS_EXPECT_NEAR(left, right, 2 * adjacent + 1e-5f);
        }
      }
    }
  }

  params.solid = static_cast<uint8_t>(KnotworkSolid::CUBE);
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::DUAL_FACE);
  params.weave = 1.0f / 3.0f;
  check_knotwork_edge_seams(params);

  for (auto solid : {KnotworkSolid::TRIAKIS_TETRAHEDRON,
                     KnotworkSolid::RHOMBIC_DODECAHEDRON}) {
    params.solid = static_cast<uint8_t>(solid);
    for (auto symmetry :
         {KnotworkSymmetry::RANDOM, KnotworkSymmetry::DUAL_FACE}) {
      HS_CONTEXT("symmetry", static_cast<int>(symmetry));
      params.symmetry = static_cast<uint8_t>(symmetry);
      check_knotwork_edge_seams(params);
    }
  }

  params.solid = static_cast<uint8_t>(KnotworkSolid::DODECAHEDRON);
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  params.curve = static_cast<uint8_t>(KnotworkCurve::SPIRAL);
  params.weave = 0.0f;
  check_knotwork_edge_seams(params);
}

/** @brief Face weave cache rebuilds each face's shape after its clock wraps. */
inline void test_shader_chain_knotwork_weave_cache_clock_wrap() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto weaves = std::make_unique<FaceWeaveCache>();
  auto solids = std::make_unique<PolygonSolidCache>();
  SphereKnotwork::Params mixed;
  mixed.solid = static_cast<uint8_t>(KnotworkSolid::CUBOCTAHEDRON);
  const auto fresh = SphereKnotwork::prepare(mixed);
  for (size_t i = 0; i < weaves->ticks.size(); ++i) {
    weaves->ticks[i] = static_cast<uint32_t>(i + 1);
    weaves->weaves[i].shape.sides = 5;
  }
  weaves->clock = UINT32_MAX;
  const auto wrapped = SphereKnotwork::prepare(mixed, *weaves, *solids);
  for (uint8_t f = 0; f < wrapped.table->face_count; ++f) {
    const auto &shape = wrapped.weaves[wrapped.face_weave[f]]->shape;
    HS_EXPECT_EQ(shape.sides, wrapped.table->faces[f].sides);
    HS_EXPECT_TRUE(shape == fresh.weaves[fresh.face_weave[f]]->shape);
  }
}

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
    const auto &poly = (*table.polygons)[face.sides - MIN_POLYGON_SIDES];
    const auto &poly_other =
        (*table.polygons)[other_face.sides - MIN_POLYGON_SIDES];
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

/** @brief Strands crossing center rings take the over/under z order they report,
 *         for every center kind and motif. */
inline void test_shader_chain_knotwork_ring_crossings() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto weaves = std::make_unique<FaceWeaveCache>();
  auto solids = std::make_unique<PolygonSolidCache>();
  SphereKnotwork::Params maximal;
  maximal.solid =
      static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON);
  maximal.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  auto lines = std::make_unique<FaceWeave::Lines>();
  for (uint8_t center = static_cast<uint8_t>(KnotworkCenter::RING);
       center < std::size(KnotworkCatalog::CENTER_IDS); ++center) {
    HS_CONTEXT("center", center);
    int ring_visits = 0;
    maximal.center = center;
    maximal.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
    maximal.vertex = 0;
    maximal.weave = 1.0f;
    maximal.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
    for (uint8_t motif = 0; motif < std::size(KnotworkCatalog::MOTIF_IDS);
         ++motif) {
      HS_CONTEXT("motif", motif);
      maximal.motif = motif;
      const auto prepared = SphereKnotwork::prepare(maximal, *weaves, *solids);
      for (const auto *weave : prepared.weaves) {
        if (!weave)
          break;
        const auto &polygon =
            (*prepared.table->polygons)[weave->shape.sides - MIN_POLYGON_SIDES];
        weave->fill_centerlines(polygon, *lines);
        for (int b = 0; b < weave->shape.bands; ++b) {
          const bool transverse = weave->visit_crossings(
              *lines, b, [&](float t, float x, float y, int other, bool over) {
                if (other < RING_OTHER)
                  return;
                ++ring_visits;
                const int index = other - RING_OTHER;
                const float dz =
                    weave->sample_z(b, t) - weave->sample_ring_z({x, y}, index);
                HS_EXPECT_TRUE(over ? dz > 0 : dz < 0);
                HS_EXPECT_LT(weave->center_curve(index).nearest({x, y}).dist,
                             1e-5f);
              });
          HS_EXPECT_TRUE(transverse);
        }
      }
    }
    HS_EXPECT_GT(ring_visits, 0);
  }
}

/** @brief Tetrahedral medallions account for every incident ribbon crossing. */
inline void test_shader_chain_knotwork_medallion_cull() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  SphereKnotwork::Params params;
  params.solid = static_cast<uint8_t>(KnotworkSolid::TETRAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  params.curve = static_cast<uint8_t>(KnotworkCurve::ISLAMIC);
  params.motif = static_cast<uint8_t>(KnotworkMotif::BASKETRY);
  params.vertex = static_cast<uint8_t>(KnotworkVertex::MEDALLION);
  params.weave = 0.0f;
  params.line_thickness = 0.11f;
  const auto prepared = SphereKnotwork::prepare(params);
  const auto &table = *prepared.table;
  const auto &ornament = *prepared.vertex_weave;
  FaceWeave::Lines lines{};
  int total_found = 0;
  for (int f = 0; f < table.face_count; ++f) {
    const auto &face = table.faces[f];
    const auto &weave = *prepared.weaves[prepared.face_weave[f]];
    const int bands = weave.shape.bands;
    const int offset = table.face_he_offset[f];
    weave.fill_centerlines((*table.polygons)[face.sides - MIN_POLYGON_SIDES],
                           lines);
    for (int c = 0; c < face.sides; ++c) {
      const int vertex = table.corner[offset + c];
      const VertexFrame frame(table, vertex);
      const auto hits = ornament.crossings(vertex);
      for (int s = 0; s < face.sides * bands; ++s) {
        const auto &line = lines[s];
        const auto project = [&](int i) {
          return frame.project(knotwork_face_ray(face, line.points[i]).value());
        };
        int found = 0;
        for (int i = 0; i < line.segments; ++i)
          ornament.curves[0].intersect(project(i), project(i + 1),
                                       [&](float) { ++found; });
        int recorded = 0;
        for (const auto &hit : hits)
          recorded += (hit.ribbon & 0x7fff) == offset * bands + s;
        HS_EXPECT_EQ(found, recorded);
        total_found += found;
      }
    }
  }
  HS_EXPECT_GT(total_found, 0);
}

/** @brief Four-port icosahedron loops alternate at every incident strand. */
inline void test_shader_chain_knotwork_icosahedron_loop() {
  using namespace Pattern;
  SphereKnotwork::Params params;
  params.solid = static_cast<uint8_t>(KnotworkSolid::ICOSAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
  params.curve = static_cast<uint8_t>(KnotworkCurve::GOTHIC);
  params.motif = static_cast<uint8_t>(KnotworkMotif::COUNTER_WEAVE);
  params.vertex = static_cast<uint8_t>(KnotworkVertex::LOOP);
  params.weave = 0.50584793f;
  const auto prepared = SphereKnotwork::prepare(params);
  const auto &ornament = *prepared.vertex_weave;
  for (int vertex = 0; vertex < prepared.table->vertex_count; ++vertex) {
    const auto knots = ornament.crossings(vertex);
    HS_EXPECT_EQ(knots.size(), 10u);
    for (size_t i = 0; i < knots.size(); ++i) {
      const auto &next = knots[(i + 1) % knots.size()];
      HS_EXPECT_TRUE(((knots[i].ribbon ^ next.ribbon) & 0x8000) != 0);
    }
  }
}

/** @brief Vertex ornament crossings alternate over and under, and their
 *         progress is continuous across adjacent faces. */
inline void test_shader_chain_knotwork_vertex_crossings() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  auto weaves = std::make_unique<FaceWeaveCache>();
  auto solids = std::make_unique<PolygonSolidCache>();
  SphereKnotwork::Params probe;
  probe.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  probe.motif = static_cast<uint8_t>(KnotworkMotif::TWISTED_ROPE);
  int crossing_count = 0;
  for (int v = 1; v <= 3; ++v) {
    probe.vertex = static_cast<uint8_t>(v);
    const auto prepared = SphereKnotwork::prepare(probe, *weaves, *solids);
    const auto &data = cache->prepare(prepared);
    const auto &solid = *prepared.table;
    const auto &ornament = *prepared.vertex_weave;
    for (int vertex = 0; vertex < solid.vertex_count; ++vertex) {
      const auto knots = ornament.crossings(vertex);
      HS_EXPECT_EQ(knots.size() % 2, 0u);
      crossing_count += static_cast<int>(knots.size());
      for (size_t i = 0; i < knots.size(); ++i) {
        int current = -1, next = -1;
        const float z = ornament.sample(vertex, knots[i].t / 65536.0f, current);
        const float after = ornament.sample(
            vertex, knots[(i + 1) % knots.size()].t / 65536.0f, next);
        HS_EXPECT_EQ(z * after, -1.0f);
        HS_EXPECT_TRUE(current >= 0 && current < data.ribbons);
      }
      const VertexFrame frame(solid, vertex);
      auto corner = solid.incident[vertex];
      do {
        const int he = solid.face_he_offset[corner.face] + corner.edge;
        const auto twin = solid.twins[he];
        const VertexFrame neighbor(
            solid, solid.corner[solid.face_he_offset[twin.face] + twin.edge]);
        const auto target = frame.project(neighbor.axis);
        for (int c = 0; c < prepared.vertex_curves(); ++c) {
          float h = 0;
          ornament.curves[c].intersect({}, target,
                                       [&](float fraction) { h = fraction; });
          HS_EXPECT_GT(h, 0);
          const auto hit = frame.axis * frame.depth + frame.x * (target.x * h) +
                           frame.y * (target.y * h);
          float previous = -1;
          for (int face : {corner.face, twin.face}) {
            const auto dir = SphereDirection::admit(
                (hit + solid.faces[face].selector * 1e-6f).normalized());
            float progress = -1;
            const int id =
                data.vertices + vertex * prepared.vertex_curves() + c;
            SphereKnotwork::sample(
                dir, prepared, data,
                [&](float value, float t, float s, float piece,
                    float identity) {
                  if (static_cast<int>(piece) ==
                      data.ribbons + id - data.ribbon_loops) {
                    HS_EXPECT_EQ(identity,
                                 data.identity[id] *
                                     SphereKnotwork::Metrics::IDENTITY_SCALE);
                    HS_EXPECT_NEAR(s, t * data.vertex_lengths[c].length, 1e-6f);
                    progress = t;
                  }
                  return value;
                });
            HS_EXPECT_GE(progress, 0);
            if (previous >= 0)
              HS_EXPECT_LT(math::shortest_distance(progress, previous, 1.0f),
                           1e-4f);
            previous = progress;
          }
        }
        corner = {twin.face,
                  static_cast<uint8_t>((twin.edge + 1) %
                                       solid.faces[twin.face].sides)};
      } while (corner.face != solid.incident[vertex].face);
    }
  }
  HS_EXPECT_GT(crossing_count, 0);
}

/** @brief Catalog motifs keep piece, identity and progress registers in range
 *         and match scalar sampling. */
inline void test_shader_chain_knotwork_catalog_motif_sweep() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  auto cache = std::make_unique<SphereKnotwork::MetricCache>();
  auto p = knotwork_mixed_route_params();
  p.border = 0.45f;
  constexpr auto FIRST_MOTIF = static_cast<uint8_t>(KnotworkMotif::GUILLOCHE);
  constexpr auto FIRST_CURVE = static_cast<uint8_t>(KnotworkCurve::S_CURVE);
  constexpr auto CURVES = std::size(KnotworkCatalog::CURVE_IDS) - FIRST_CURVE;
  for (uint8_t i = 0; i < std::size(KnotworkCatalog::MOTIF_IDS) - FIRST_MOTIF;
       ++i) {
    p.motif = FIRST_MOTIF + i;
    HS_CONTEXT("motif", p.motif);
    p.curve = FIRST_CURVE + i % CURVES;
    p.center = i % std::size(KnotworkCatalog::CENTER_IDS);
    p.vertex = i % std::size(KnotworkCatalog::VERTEX_IDS);
    const auto prepared = SphereKnotwork::prepare(p);
    auto plain = prepared;
    plain.border = 0.0f;
    bool trim_seen = false;
    const auto &data = cache->prepare(prepared);
    bool center_seen = false;
    bool vertex_seen = false;
    float lit = 0.0f;
    for (int j = 0; j < 1024; ++j) {
      const auto direction =
          SphereDirection::admit(math::fib_spiral(1024, 0.37f, j));
      const auto sample = SphereKnotwork::sample(
          direction, prepared, data,
          [&](float value, float t, float s, float piece, float identity) {
            HS_EXPECT_TRUE(piece >= 0 && piece < data.ribbons + data.count -
                                                     data.ribbon_loops);
            HS_EXPECT_TRUE(identity >= 0 && identity <= 1);
            HS_EXPECT_TRUE(t >= 0 && t < 1);
            const int entry = static_cast<int>(piece);
            const int loop = entry < data.ribbons
                                 ? data.intervals[entry].loop
                                 : entry - data.ribbons + data.ribbon_loops;
            HS_EXPECT_EQ(identity, data.identity[loop] *
                                       SphereKnotwork::Metrics::IDENTITY_SCALE);
            if (entry < data.ribbons)
              HS_EXPECT_NEAR(t * data.loops[loop].length, s, 1e-4f);
            center_seen |= loop >= data.ribbon_loops && loop < data.vertices;
            vertex_seen |= loop >= data.vertices;
            return value;
          });
      const auto scalar = SphereKnotwork::sample(direction, prepared);
      HS_EXPECT_EQ(sample.value, scalar.value);
      HS_EXPECT_EQ(sample.coverage, scalar.coverage);
      const auto untrimmed = SphereKnotwork::sample(direction, plain);
      // Equal-valued crossings can merge into a single layer.
      if (sample.under_coverage == 0 && sample.under2_coverage == 0 &&
          untrimmed.under_coverage == 0 && untrimmed.under2_coverage == 0) {
        HS_EXPECT_EQ(sample.coverage, untrimmed.coverage);
        trim_seen |= sample.coverage > 0 && sample.value != untrimmed.value;
      }
      for (float v : {sample.coverage, sample.value, sample.under_coverage,
                      sample.under_value})
        HS_EXPECT_TRUE(v >= 0.0f && v <= 1.0f);
      lit += sample.coverage;
    }
    HS_EXPECT_TRUE(trim_seen);
    HS_EXPECT_EQ(center_seen, data.vertices > data.ribbon_loops);
    HS_EXPECT_EQ(vertex_seen, data.count > data.vertices);
    HS_EXPECT_GT(lit, 0.0f);
  }
}

/** @brief Requires two prepared knotwork states to sample identically.
 * @param params Controls shared by both states.
 * @param actual Prepared state under test.
 * @param expected Reference prepared state. */
inline void expect_knotwork_samples_match(
    const In::Op::SampleSphericalKnotwork::Params &params,
    const In::Op::SampleSphericalKnotwork::Prepared &actual,
    const In::Op::SampleSphericalKnotwork::Prepared &expected) {
  using Model = In::Op::SampleSphericalKnotwork;
  for (int i = 0; i < 1024; ++i) {
    const PB::SphereSample input{math::fib_spiral(1024, 0.37f, i), 0.25f};
    HS_EXPECT_TRUE(
        layered_field_identical(Model::run(input, {}, params, actual),
                                Model::run(input, {}, params, expected)));
  }
}

/** @brief The clipped join search samples the same as a full shadow-limit search. */
inline void test_shader_chain_knotwork_join_limit_matches_full_reach() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  auto fresh = std::make_unique<Model::State>();
  for (const auto solid : {KnotworkSolid::TRUNCATED_CUBOCTAHEDRON,
                           KnotworkSolid::SNUB_DODECAHEDRON}) {
    Model::Params mixed;
    mixed.solid = static_cast<uint8_t>(solid);
    mixed.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
    mixed.curve = static_cast<uint8_t>(KnotworkCurve::LOBED);
    mixed.motif = static_cast<uint8_t>(KnotworkMotif::COUNTER_WEAVE);
    mixed.center = static_cast<uint8_t>(KnotworkCenter::NONE);
    mixed.line_thickness = 0.104f;
    mixed.line_softness = 0.25f;
    const auto clipped = Model::prepare({}, mixed, *fresh);
    HS_EXPECT_LT(clipped.join_limit, clipped.shadow_limit);
    auto reference = clipped;
    reference.join_limit = reference.shadow_limit;
    expect_knotwork_samples_match(mixed, clipped, reference);
  }
}

/** @brief Retained knotwork recipes keep their backing tables across misses. */
inline void test_shader_chain_knotwork_store_retains_live_tables() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  auto store = std::make_unique<PB::Source::SphereKnotworkStore>();
  auto fresh = std::make_unique<Model::State>();
  Model::Params outgoing;
  outgoing.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_CUBOCTAHEDRON);
  auto incoming = outgoing;
  incoming.solid = static_cast<uint8_t>(KnotworkSolid::RHOMBICOSIDODECAHEDRON);
  incoming.curve = static_cast<uint8_t>(KnotworkCurve::GOTHIC);
  auto third = incoming;
  third.seed += 1.0f;
  HS_EXPECT_TRUE(store->refresh(outgoing));
  HS_EXPECT_TRUE(store->refresh(incoming));
  HS_EXPECT_FALSE(store->refresh(outgoing));
  HS_EXPECT_TRUE(store->refresh(third));
  HS_EXPECT_FALSE(store->refresh(outgoing));
  const auto &a = store->prepare(outgoing);
  const auto &b = store->prepare(incoming);

  auto expected_b = Model::prepare({}, incoming, *fresh);
  for (const auto *recipe : {&a, &b}) {
    for (int w = 0; w < 3; ++w)
      HS_EXPECT_TRUE(recipe->grids[w] && recipe->grids[w]->grid_valid);
  }
  expect_knotwork_samples_match(incoming, b, expected_b);
  const auto expected_a = Model::prepare({}, outgoing, *fresh);
  expect_knotwork_samples_match(outgoing, a, expected_a);
  HS_EXPECT_EQ(&store->prepare(outgoing), &a);
  expect_knotwork_samples_match(outgoing, a, expected_a);

  for (auto solid : {KnotworkSolid::CUBE, KnotworkSolid::DODECAHEDRON,
                     KnotworkSolid::ICOSAHEDRON, KnotworkSolid::TETRAHEDRON}) {
    incoming.solid = static_cast<uint8_t>(solid);
    store->prepare(incoming);
    expect_knotwork_samples_match(outgoing, a, expected_a);
    HS_EXPECT_EQ(&store->prepare(outgoing), &a);
  }
}

/** @brief Workbench sector grids cover both admitted stroke width bounds. */
inline void test_shader_chain_knotwork_grid_capacity() {
  using Model = In::Op::SampleSphericalKnotwork;
  using namespace Pattern;
  auto state = std::make_unique<Model::State>();
  Model::Params params;
  params.profile = static_cast<uint8_t>(KnotworkProfile::BEADED);
  for (float thickness : {SPHERE_KNOTWORK_LINE_THICKNESS.min,
                          SPHERE_KNOTWORK_LINE_THICKNESS.max}) {
    HS_CONTEXT(thickness == SPHERE_KNOTWORK_LINE_THICKNESS.min
                   ? "minimum line thickness"
                   : "maximum line thickness");
    params.line_thickness = thickness;
    for (uint8_t ports = 0; ports < std::size(Model::Params::PORTS_IDS);
         ++ports) {
      HS_CONTEXT("ports", ports);
      params.ports = ports;
      for (uint8_t curve = 0; curve < std::size(Model::Params::CURVE_IDS);
           ++curve) {
        HS_CONTEXT("curve", curve);
        params.curve = curve;
        for (uint8_t motif = 0; motif < std::size(Model::Params::MOTIF_IDS);
             ++motif) {
          HS_CONTEXT("motif", motif);
          params.motif = motif;
          for (uint8_t solid = 0; solid < std::size(Model::Params::SOLID_IDS);
               ++solid) {
            HS_CONTEXT("solid", solid);
            params.solid = solid;
            const auto prepared = Model::prepare({}, params, *state);
            for (size_t w = 0; w < prepared.weaves.size() && prepared.weaves[w];
                 ++w) {
              HS_EXPECT_TRUE(prepared.grids[w] &&
                             prepared.grids[w]->grid_valid);
            }
          }
        }
      }
    }
  }
}

/** @brief Nested return bands stay separated across curve families. */
inline void test_shader_chain_knotwork_nested_return_separation() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;

  for (KnotworkSolid solid : {KnotworkSolid::OCTAHEDRON, KnotworkSolid::CUBE}) {
    HS_CONTEXT("solid", static_cast<int>(solid));
    const float weave = solid == KnotworkSolid::OCTAHEDRON ? 0.30701f : 0.34f;
    for (uint8_t c = 0; c < std::size(KnotworkCatalog::CURVE_IDS); ++c) {
      HS_CONTEXT("curve", c);
      SphereKnotwork::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
      params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
      params.curve = c;
      params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
      params.center = static_cast<uint8_t>(KnotworkCenter::RING);
      params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
      params.weave = weave;
      params.line_thickness = 0.067748f;
      params.line_softness = 0.25f;

      const auto prepared = SphereKnotwork::prepare(params);
      const auto &face = prepared.table->faces[0];
      const auto &poly =
          (*prepared.table->polygons)[face.sides - MIN_POLYGON_SIDES];
      const auto &fw = *prepared.weaves[prepared.face_weave[0]];
      HS_EXPECT_EQ(fw.shape.base_skip, uint8_t{0});

      FaceWeave::Lines strands{};
      fw.fill_centerlines(poly, strands);
      for (int a = 0; a < fw.shape.bands; ++a) {
        for (int b = a + 1; b < fw.shape.bands; ++b) {
          float min_d = 1.0e9f;
          for (int k = 1; k < MAX_STRAND_SEGMENTS; ++k) {
            const float d = sqrtf(
                knotwork_nearest(strands[a].points[k], strands[b]).squared);
            if (d < min_d)
              min_d = d;
          }
          HS_EXPECT_GE(min_d, fw.relax_radius * 0.75f);
        }
      }
    }
  }
}

/** @brief Ring coverage stays continuous through multi-strand overlaps. */
inline void test_shader_chain_knotwork_multistrand_overlap() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;

  SphereKnotwork::Params params{};
  params.solid = static_cast<uint8_t>(KnotworkSolid::OCTAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::SYMMETRIC);
  params.curve = static_cast<uint8_t>(KnotworkCurve::CLOVER);
  params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
  params.center = static_cast<uint8_t>(KnotworkCenter::RING);
  params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
  params.identity = static_cast<uint8_t>(KnotworkIdentity::TOPOLOGY);
  params.weave = 0.30701f;
  params.line_thickness = 0.067748f;
  params.line_softness = 0.25f;

  const auto prepared = SphereKnotwork::prepare(params);
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  const auto &data = metrics->prepare(prepared);
  const auto &face = prepared.table->faces[0];
  const auto &fw = *prepared.weaves[prepared.face_weave[0]];
  const float ring_r = fw.center_curve(0).radius;

  HS_EXPECT_NE(fw.crosses[0] & (uint32_t{1} << RING_OTHER), 0u);
  HS_EXPECT_EQ(fw.crosses[1], 0u);
  HS_EXPECT_EQ(fw.crosses[2], 0u);
  for (int b : {1, 2}) {
    for (int i = 1; i < fw.canonical[b].segments; ++i) {
      const FacePoint2D pt = fw.canonical[b].points[i];
      const float r = sqrtf(pt.x * pt.x + pt.y * pt.y);
      HS_EXPECT_GT(r, ring_r + fw.relax_radius);
    }
  }

  for (int i = -15; i <= -4; ++i) {
    const FacePoint2D pt{ring_r + 0.010f, static_cast<float>(i) * 0.001f};
    const auto s =
        SphereKnotwork::sample(knotwork_face_ray(face, pt), prepared);
    HS_EXPECT_GT(knotwork_opacity(s), 0.45f);
  }

  const auto weight_for = [](const SphereKnotwork::Sample &s, float target) {
    const float raw_a0 = s.coverage;
    const float raw_a1 = s.under_coverage * s.under_transmission;
    const float zb = s.top_z_blend;
    const float a0 = raw_a0 * (1.0f - 0.5f * (1.0f - zb) * raw_a1);
    const float a1 = raw_a1 * (1.0f - 0.5f * (1.0f + zb) * raw_a0);
    const float a2 = s.under2_coverage * s.under2_trans0 * s.under2_trans1 *
                     (1.0f - a0 - a1);
    if (a0 > 0.0f && fabsf(s.value - target) < 0.05f)
      return a0;
    if (a1 > 0.0f && fabsf(s.under_value - target) < 0.05f)
      return a1;
    if (a2 > 0.0f && fabsf(s.under2_value - target) < 0.05f)
      return a2;
    return 0.0f;
  };
  const float flank = -(ring_r + 0.0142f);
  const auto s_neg = knotwork_identity(
      knotwork_face_ray(face, {flank, -0.001f}), prepared, data);
  const auto s_pos = knotwork_identity(knotwork_face_ray(face, {flank, 0.001f}),
                                       prepared, data);
  const float ring_val =
      data.identity[data.centers[0]] * SphereKnotwork::Metrics::IDENTITY_SCALE;
  const auto ring_present = [ring_val](const SphereKnotwork::Sample &s) {
    return (s.coverage > 0.0f && fabsf(s.value - ring_val) < 0.05f) ||
           (s.under_coverage > 0.0f &&
            fabsf(s.under_value - ring_val) < 0.05f) ||
           (s.under2_coverage > 0.0f &&
            fabsf(s.under2_value - ring_val) < 0.05f);
  };
  HS_EXPECT_TRUE(ring_present(s_neg));
  HS_EXPECT_TRUE(ring_present(s_pos));
  const float weight_neg = weight_for(s_neg, ring_val);
  const float weight_pos = weight_for(s_pos, ring_val);
  HS_EXPECT_GT(weight_neg, 0.0f);
  HS_EXPECT_GT(weight_pos, 0.0f);
  HS_EXPECT_NEAR(weight_neg, weight_pos, 0.05f);
}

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

/** @brief Every Catalan edge joins the same ribbon from both faces. */
inline void test_shader_chain_knotwork_catalan_ports() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;
  auto state = std::make_unique<Model::State>();
  auto metrics = std::make_unique<SphereKnotwork::Metrics>();
  Model::Params params;
  params.solid = Solids::BASE_MESH_COUNT;
  HS_EXPECT_TRUE(!SphereKnotwork::valid(params));
  params.line_thickness = 0.04f;
  params.symmetry = static_cast<uint8_t>(KnotworkSymmetry::RANDOM);
  for (uint8_t solid = std::size(Solids::simple_registry);
       solid < Solids::BASE_MESH_COUNT; ++solid) {
    HS_CONTEXT("catalan", static_cast<int>(solid));
    params.solid = solid;
    for (uint8_t ports = 0; ports < std::size(KnotworkCatalog::PORTS_IDS);
         ++ports) {
      params.ports = ports;
      const auto view = Model::prepare({}, params, *state);
      const auto &table = *view.table;
      HS_EXPECT_TRUE(table.catalan());
      HS_EXPECT_EQ(table.face_count + table.vertex_count,
                   table.half_edge_count / 2 + 2);
      metrics->build(view);
      const int count = 2 * (ports + 1);
      for (uint8_t f = 0; f < table.face_count; ++f) {
        const auto &face = table.faces[f];
        const auto &polygon = (*table.polygons)[face.sides - MIN_POLYGON_SIDES];
        for (int e = 0; e < face.sides; ++e) {
          const int base = table.face_he_offset[f];
          const auto twin = table.twins[base + e];
          if (twin.face < f)
            continue;
          const auto a = table.vertices[table.corner[base + e]];
          const auto b =
              table.vertices[table.corner[base + (e + 1) % face.sides]];
          for (int slot = 0; slot < count; ++slot) {
            const float t = static_cast<float>(slot + 1) / (count + 1);
            const auto port = a + (b - a) * t;
            const auto point = polygon_port(polygon, e, slot, count);
            HS_EXPECT_LT((FaceSector(table, f, e).lift(point) - port).length(),
                         1e-5f);
            const auto probe = [&](uint8_t side) {
              const auto dir = SphereDirection::admit(
                  (port + table.faces[side].selector * 0.0001f).normalized());
              const auto hit = knotwork_identity(dir, view, *metrics);
              HS_EXPECT_GT(hit.coverage, 0.99f);
              return hit.value;
            };
            HS_EXPECT_NEAR(probe(f), probe(twin.face), 1e-5f);
          }
        }
      }
    }
  }
  params.solid = static_cast<uint8_t>(KnotworkSolid::DISDYAKIS_TRIACONTAHEDRON);
  params.center = static_cast<uint8_t>(KnotworkCenter::CONCENTRIC);
  params.vertex = static_cast<uint8_t>(KnotworkVertex::MEDALLION);
  const auto largest = Model::prepare({}, params, *state);
  metrics->build(largest);
  HS_EXPECT_EQ(static_cast<size_t>(largest.table->face_count),
               PolygonSolidTable::MAX_FACES);
  HS_EXPECT_EQ(static_cast<size_t>(metrics->ribbons + metrics->count -
                                   metrics->ribbon_loops),
               SphereKnotwork::Metrics::MAX_ENTRIES);
}

/** @brief Face scales preserve unit rays. */
inline void test_shader_chain_knotwork_solid_scale() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  for (uint8_t s = 0;
       s <= static_cast<uint8_t>(KnotworkSolid::SNUB_DODECAHEDRON); ++s) {
    HS_CONTEXT("solid_uniformity", static_cast<int>(s));
    SphereKnotwork::Params p{};
    p.solid = s;
    const auto prep = SphereKnotwork::prepare(p);
    const auto &tbl = *prep.table;
    for (uint8_t f = 0; f < tbl.face_count; ++f) {
      const auto &face = tbl.faces[f];
      const size_t side_k = static_cast<size_t>(face.sides - MIN_POLYGON_SIDES);
      const float expected_h_e = tbl.side_h_over_edge[side_k];
      HS_EXPECT_NEAR(tbl.side_height[side_k] / tbl.side_edge_len[side_k],
                     expected_h_e, expected_h_e * 1.0e-5f);
      const auto &poly = (*tbl.polygons)[side_k];
      const FacePoint2D probes[] = {
          {0.0f, 0.0f},
          {0.5f * poly.vertices[0].x, 0.5f * poly.vertices[0].y},
          polygon_port(poly, 0, 0, 2)};
      for (const FacePoint2D &pt : probes) {
        const math::Vector dir = knotwork_face_ray(face, pt).value();
        const float dx_dot = math::dot(dir, face.ex);
        const float dy_dot = math::dot(dir, face.ey);
        const float proj = math::dot(dir, face.selector);
        const float ux = dx_dot * tbl.side_edge_len[side_k];
        const float uy = dy_dot * tbl.side_edge_len[side_k];
        const float uz = proj * tbl.side_height[side_k];
        HS_EXPECT_NEAR(sqrtf(ux * ux + uy * uy + uz * uz), 1.0f, 1.0e-3f);
      }
    }
  }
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
      Model::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
      params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
      params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
      params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
      params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
      params.weave = weave;
      params.line_thickness = 0.08f;
      params.line_softness = 0.002f;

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
    Model::Params params{};
    params.solid = static_cast<uint8_t>(solid);
    params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
    params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
    params.motif = static_cast<uint8_t>(KnotworkMotif::RINGED_STAR);
    params.center = static_cast<uint8_t>(KnotworkCenter::RING);
    params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
    params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
    params.weave = 1.0f;
    params.line_thickness = 0.07f;
    params.line_softness = 0.002f;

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
    Model::Params params{};
    params.solid = static_cast<uint8_t>(KnotworkSolid::TETRAHEDRON);
    params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
    params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
    params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
    params.center = static_cast<uint8_t>(center_kind);
    params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
    params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
    params.weave = 1.0f;
    params.line_thickness = 0.03f;
    params.line_softness = 0.002f;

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
  Model::Params params{};
  params.solid = static_cast<uint8_t>(KnotworkSolid::TRUNCATED_TETRAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::TWO);
  params.curve = static_cast<uint8_t>(KnotworkCurve::CELTIC);
  params.motif = static_cast<uint8_t>(KnotworkMotif::PARALLEL);
  params.vertex = static_cast<uint8_t>(KnotworkVertex::LOOP);
  params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
  params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
  params.weave = 1.0f;
  params.line_thickness = 0.04f;
  params.line_softness = 0.002f;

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

/** @brief The sector grid matches a full scan. */
inline void test_shader_chain_knotwork_grid_parity() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;
  auto grid_state = std::make_unique<Model::State>();
  for (KnotworkSolid solid :
       {KnotworkSolid::TETRAHEDRON, KnotworkSolid::TRUNCATED_TETRAHEDRON,
        KnotworkSolid::TRUNCATED_OCTAHEDRON, KnotworkSolid::ICOSAHEDRON,
        KnotworkSolid::DODECAHEDRON}) {
    HS_CONTEXT("parity_solid", static_cast<int>(solid));
    for (KnotworkMotif motif :
         {KnotworkMotif::COUNTER_WEAVE, KnotworkMotif::RINGED_STAR,
          KnotworkMotif::TRISKELE}) {
      HS_CONTEXT("parity_motif", static_cast<int>(motif));
      Model::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
      params.curve = static_cast<uint8_t>(motif == KnotworkMotif::TRISKELE
                                              ? KnotworkCurve::SPIRAL
                                              : KnotworkCurve::GOTHIC);
      params.motif = static_cast<uint8_t>(motif);
      params.profile = static_cast<uint8_t>(KnotworkProfile::SOLID);
      params.output = static_cast<uint8_t>(KnotworkOutput::RIBBONS);
      params.weave = 0.7f;
      params.line_thickness = 0.10f;
      params.line_softness = 0.5f;

      const auto grid_prep = Model::prepare({}, params, *grid_state);
      const auto scan_prep = SphereKnotwork::prepare(params);
      for (int i = 0; i < 1024; ++i) {
        const auto dir =
            SphereDirection::admit(math::fib_spiral(1024, 0.37f, i));
        const auto a = SphereKnotwork::sample(dir, grid_prep);
        const auto b = SphereKnotwork::sample(dir, scan_prep);
        HS_EXPECT_NEAR(a.value, b.value, 1.0e-4f);
        HS_EXPECT_NEAR(a.coverage, b.coverage, 1.0e-4f);
        HS_EXPECT_NEAR(a.under_value, b.under_value, 1.0e-4f);
        HS_EXPECT_NEAR(a.under_coverage, b.under_coverage, 1.0e-4f);
      }
    }
  }

  // The decagon and its neighbor use slightly different edge frames. The
  // neighbor still covers this ray beyond the regular-solid cap bound.
  Model::Params params{};
  params.solid =
      static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON);
  params.ports = static_cast<uint8_t>(KnotworkPorts::SIX);
  params.curve = static_cast<uint8_t>(KnotworkCurve::ISLAMIC);
  params.motif = static_cast<uint8_t>(KnotworkMotif::COUNTER_WEAVE);
  params.center = static_cast<uint8_t>(KnotworkCenter::STAR);
  params.weave = 0.1f;
  params.line_thickness = 0.07f;
  params.line_softness = 0.125f;
  const auto grid = Model::prepare({}, params, *grid_state);
  const auto &face = grid.table->faces[0];
  const auto &poly = (*grid.table->polygons)[face.sides - MIN_POLYGON_SIDES];
  const auto a = knotwork_face_ray(face, poly.vertices[0]).value();
  const auto b = knotwork_face_ray(face, poly.vertices[1]).value();
  auto across = math::cross(a, b).normalized();
  if (math::dot(across, face.selector) < 0.0f)
    across = -across;
  const auto edge = (a * 11.0f + b * 5.0f).normalized();
  const auto ray =
      SphereDirection::admit((edge + across * 0.0004f).normalized());
  const auto scan = SphereKnotwork::prepare(params);
  HS_EXPECT_NEAR(SphereKnotwork::sample(ray, grid).coverage,
                 SphereKnotwork::sample(ray, scan).coverage, 1.0e-4f);
}

/** @brief Coverage is continuous across mixed-face edges. */
inline void test_shader_chain_knotwork_mixed_face_seams() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Model = In::Op::SampleSphericalKnotwork;
  auto grid_state = std::make_unique<Model::State>();
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  for (KnotworkSolid solid : {KnotworkSolid::TRUNCATED_TETRAHEDRON,
                              KnotworkSolid::TRUNCATED_OCTAHEDRON}) {
    HS_CONTEXT("seam_solid", static_cast<int>(solid));
    for (KnotworkCurve curve : {KnotworkCurve::GIRIH, KnotworkCurve::SPIRAL}) {
      HS_CONTEXT("seam_curve", static_cast<int>(curve));
      Model::Params params{};
      params.solid = static_cast<uint8_t>(solid);
      params.ports = static_cast<uint8_t>(KnotworkPorts::FOUR);
      params.curve = static_cast<uint8_t>(curve);
      params.motif = static_cast<uint8_t>(curve == KnotworkCurve::SPIRAL
                                              ? KnotworkMotif::TRISKELE
                                              : KnotworkMotif::PARALLEL);
      params.weave = 1.0f;
      params.line_thickness = 0.08f;
      params.line_softness = 0.5f;

      const auto prep = Model::prepare({}, params, *grid_state);
      const auto &data = metrics->prepare(prep);
      const auto identity = [&](math::Vector dir) {
        return PB::Source::sample_strands(
            {dir, 0.0f}, prep, &data,
            [](float, const Fragment &fragment) { return fragment.v3; });
      };
      const auto &tbl = *prep.table;
      constexpr float EPS = 1.0e-5f;
      const int step_lo = curve == KnotworkCurve::SPIRAL ? 15 : 35;
      const int step_hi = curve == KnotworkCurve::SPIRAL ? 85 : 65;
      const float cov_tol = curve == KnotworkCurve::SPIRAL ? 0.005f : 0.03f;
      int mixed_samples_checked = 0;
      const auto on_fringe = [](float coverage) {
        return coverage > 0.20f && coverage < 0.98f;
      };
      for (uint8_t f = 0; f < tbl.face_count; ++f) {
        const uint16_t base = tbl.face_he_offset[f];
        const uint8_t sides = tbl.faces[f].sides;
        const auto &poly_a = (*tbl.polygons)[sides - MIN_POLYGON_SIDES];
        for (uint8_t e = 0; e < sides; ++e) {
          const PolygonEdgeTwin twin = tbl.twins[base + e];
          if (tbl.faces[twin.face].sides == sides)
            continue;
          const FacePoint2D v0 = poly_a.vertices[e];
          const FacePoint2D v1 = poly_a.vertices[e + 1];
          const math::Vector p0 = knotwork_face_ray(tbl.faces[f], v0).value();
          const math::Vector p1 = knotwork_face_ray(tbl.faces[f], v1).value();
          const math::Vector edge_tan = (p1 - p0).normalized();
          for (int step = step_lo; step <= step_hi; ++step) {
            const float u = static_cast<float>(step) * 0.01f;
            const math::Vector on_edge =
                (p0 * (1.0f - u) + p1 * u).normalized();
            const math::Vector across =
                math::cross(on_edge, edge_tan).normalized();
            const auto s_a = identity((on_edge + across * EPS).normalized());
            const auto s_b = identity((on_edge - across * EPS).normalized());
            if (!on_fringe(s_a.coverage) && !on_fringe(s_b.coverage))
              continue;
            HS_EXPECT_NEAR(s_a.coverage, s_b.coverage, cov_tol);
            HS_EXPECT_NEAR(s_a.value, s_b.value, 1.0e-4f);
            ++mixed_samples_checked;
          }
        }
      }
      HS_EXPECT_GT(mixed_samples_checked, 0);
    }
  }
}

/**
 * @brief Finds the largest discontinuity over a coordinate in [0, 1].
 * @tparam Sample Callable returning a value for a coordinate.
 * @param sample Value sampler.
 * @param steps Sample count over the range.
 * @return Largest step left after bisecting to the coordinate resolution.
 */
template <typename Sample>
inline float greatest_arc_jump(Sample &&sample, int steps) {
  constexpr float MIN_JUMP = 0.05f;
  constexpr float RESOLUTION = 2.0e-6f;
  float greatest = 0.0f;
  float previous = sample(0.0f);
  for (int i = 1; i <= steps; ++i) {
    float lo = static_cast<float>(i - 1) / steps;
    float hi = static_cast<float>(i) / steps;
    float below = previous, above = sample(hi);
    previous = above;
    while (hi - lo > RESOLUTION && fabsf(above - below) > MIN_JUMP) {
      const float mid = 0.5f * (lo + hi);
      const float value = sample(mid);
      if (fabsf(value - below) > fabsf(above - value)) {
        hi = mid;
        above = value;
      } else {
        lo = mid;
        below = value;
      }
    }
    if (hi - lo <= RESOLUTION)
      greatest = fmaxf(greatest, fabsf(above - below));
  }
  return greatest;
}

/** @brief Preset ribbon grids fit the shipping cell budget. Preset opacity
 * matches a full scan and is continuous along great-circle arcs, including
 * across face edges. */
inline void test_shader_chain_knotwork_preset_interiors() {
  using namespace Pattern;
  using Effect = ::Knotwork<96, 20>;
  using Model = In::Op::SampleSphericalKnotwork;
  constexpr int ARCS = 32;
  constexpr int STEPS = 800;
  auto state = std::make_unique<Model::State>();
  for (size_t preset = 0; preset < Effect::PRESET_IDS.size(); ++preset) {
    HS_CONTEXT("preset", preset);
    const auto params = Effect::preset(preset).params.template get<"source">();
    const auto grid = Model::prepare({}, params, *state);
    if (grid.output == KnotworkOutput::RIBBONS) {
      for (size_t w = 0; w < grid.weaves.size() && grid.weaves[w]; ++w) {
        HS_CONTEXT("weave", w);
        const auto *sector = grid.grids[w];
        HS_EXPECT_TRUE(sector && sector->grid_valid);
        if (sector)
          HS_EXPECT_LE(sector->coarse_refs,
                       knotwork_detail::SHIPPING_CELL_REFS);
      }
    }
    const auto scan = SphereKnotwork::prepare(params);
    float greatest = 0.0f;
    float greatest_gap = 0.0f;
    for (int arc = 0; arc < ARCS; ++arc) {
      const math::Vector start = math::fib_spiral(ARCS, 0.5f, arc);
      const math::Vector pole{cosf(1.7f * arc), sinf(1.7f * arc), 0.3f};
      const auto tangent = math::cross(pole, start).normalized();
      const auto ray = [&](float angle) {
        return SphereDirection::admit(
            (start * cosf(angle) + tangent * sinf(angle)).normalized());
      };
      greatest =
          fmaxf(greatest, greatest_arc_jump(
                              [&](float angle) {
                                return knotwork_opacity(
                                    SphereKnotwork::sample(ray(angle), grid));
                              },
                              STEPS));
      for (int i = 0; i < 40; ++i) {
        const auto at = ray(i * 0.025f);
        greatest_gap =
            fmaxf(greatest_gap,
                  fabsf(knotwork_opacity(SphereKnotwork::sample(at, grid)) -
                        knotwork_opacity(SphereKnotwork::sample(at, scan))));
      }
    }
    HS_EXPECT_LT(greatest, 0.06f);
    HS_EXPECT_LT(greatest_gap, 1.0e-3f);
  }
}

/** @brief Three layers keep all but the faintest strands' coverage. */
inline void test_shader_chain_knotwork_layer_overflow() {
  using namespace Pattern;
  using Effect = ::Knotwork<96, 20>;
  using Model = In::Op::SampleSphericalKnotwork;
  constexpr int SAMPLES = 20000;
  constexpr float GOLDEN_RATIO = 0.6180340f;
  auto state = std::make_unique<Model::State>();
  int overflows = 0;
  for (size_t preset = 0; preset < Effect::PRESET_IDS.size(); ++preset) {
    HS_CONTEXT("preset", preset);
    const auto params = Effect::preset(preset).params.template get<"source">();
    const auto prepared = Model::prepare({}, params, *state);
    auto slots = std::make_unique<SphereKnotwork::MetricSlots<1>>();
    const auto &metrics = slots->prepare(prepared);
    float excess = 0.0f, shortfall = 0.0f;
    for (int i = 0; i < SAMPLES; ++i) {
      const auto ray =
          SphereDirection::admit(math::fib_spiral(SAMPLES, 0.5f, i));
      int lit = 0;
      const auto kept = SphereKnotwork::sample(
          ray, prepared, metrics, [&](float, float, float, float piece, float) {
            ++lit;
            const float value = floorf(piece) * GOLDEN_RATIO;
            return value - floorf(value);
          });
      // Equal values share one layer, which composites every strand.
      const float full = knotwork_opacity(SphereKnotwork::sample(
          ray, prepared, metrics,
          [](float, float, float, float, float) { return 0.5f; }));
      for (float count : {2.0f, 3.0f}) {
        const auto merged = SphereKnotwork::sample(
            ray, prepared, metrics,
            [count](float, float, float, float piece, float) {
              return fmodf(floorf(piece), count) / (count - 1.0f);
            });
        HS_EXPECT_NEAR(knotwork_opacity(merged), full, 1.0e-5f);
      }
      const float first = kept.coverage;
      const float second = kept.under_coverage * kept.under_transmission;
      const float third =
          kept.under2_coverage * kept.under2_trans0 * kept.under2_trans1;
      const float faintest =
          fminf(first, (1.0f - first) * fminf(second, (1.0f - second) * third));
      const int dropped = std::max(0, lit - 3);
      const float lost = full - knotwork_opacity(kept);
      excess = fmaxf(excess, -lost);
      shortfall = fmaxf(shortfall, lost - dropped * faintest);
      overflows += lost > 0.01f;
    }
    HS_EXPECT_LT(excess, 1.0e-5f);
    HS_EXPECT_LT(shortfall, 1.0e-5f);
  }
  HS_EXPECT_GT(overflows, 0);
}

/** @brief Strands shade those below past their own narrowed edges, so opacity
 * is continuous where the lit count changes. */
inline void test_shader_chain_knotwork_unlit_caster_shadow() {
  using namespace Pattern;
  struct Arc {
    KnotworkSolid solid;
    KnotworkPorts ports;
    math::Vector start, end;
  };
  const Arc ARCS[] = {
      {KnotworkSolid::TRUNCATED_ICOSAHEDRON,
       KnotworkPorts::SIX,
       {0.8626f, -0.5035f, -0.0487f},
       {0.9059f, -0.4225f, 0.0288f}},
      {KnotworkSolid::ICOSIDODECAHEDRON,
       KnotworkPorts::SIX,
       {-0.9044f, 0.4160f, -0.0951f},
       {-0.8781f, 0.4488f, -0.1658f}},
      {KnotworkSolid::TRIAKIS_ICOSAHEDRON,
       KnotworkPorts::SIX,
       {0.7908f, -0.2298f, -0.5673f},
       {0.8387f, -0.1571f, -0.5214f}},
      {KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON,
       KnotworkPorts::TWO,
       {-0.1180f, -0.8733f, -0.4726f},
       {-0.1969f, -0.7953f, -0.5733f}},
  };
  for (const auto &arc : ARCS) {
    HS_CONTEXT("arc", static_cast<int>(&arc - ARCS));
    SphereKnotwork::Params params{};
    params.solid = static_cast<uint8_t>(arc.solid);
    params.ports = static_cast<uint8_t>(arc.ports);
    params.profile = static_cast<uint8_t>(KnotworkProfile::BEADED);
    params.weave = 1.0f;
    params.line_thickness = 0.25f;
    params.line_softness = 0.05f;
    const auto prepared = SphereKnotwork::prepare(params);
    const auto opacity = [&](float t) {
      return knotwork_opacity(SphereKnotwork::sample(
          SphereDirection::admit(
              (arc.start * (1.0f - t) + arc.end * t).normalized()),
          prepared));
    };
    HS_EXPECT_LT(greatest_arc_jump(opacity, 100), 0.06f);
  }
}

/** @brief Preset opacity is continuous across shared face edges, on the
 *         authored solid and on mixed-face solids. */
inline void test_shader_chain_knotwork_preset_seams() {
  using namespace Pattern;
  using namespace Pattern::knotwork_detail;
  using Effect = ::Knotwork<96, 20>;
  using Model = In::Op::SampleSphericalKnotwork;
  auto state = std::make_unique<Model::State>();
  auto metrics = std::make_unique<SphereKnotwork::MetricSlots<1>>();
  constexpr float EPS = 1.0e-5f;
  for (size_t preset = 0; preset < Effect::PRESET_IDS.size(); ++preset) {
    HS_CONTEXT("preset", preset);
    const auto params = Effect::preset(preset).params.template get<"source">();
    for (uint8_t solid :
         {params.solid,
          static_cast<uint8_t>(KnotworkSolid::TRUNCATED_TETRAHEDRON),
          static_cast<uint8_t>(KnotworkSolid::TRUNCATED_ICOSIDODECAHEDRON)}) {
      HS_CONTEXT("solid", solid);
      auto controls = params;
      controls.solid = solid;
      const auto prep = Model::prepare({}, controls, *state);
      const auto &data = metrics->prepare(prep);
      const auto opacity = [&](const math::Vector &dir) {
        const auto ray = SphereDirection::admit(dir);
        return knotwork_opacity(knotwork_identity(ray, prep, data));
      };
      const auto &table = *prep.table;
      float greatest_step = 0.0f;
      for (uint8_t f = 0; f < table.face_count; ++f) {
        const auto &face = table.faces[f];
        const auto &polygon = (*table.polygons)[face.sides - MIN_POLYGON_SIDES];
        for (uint8_t edge = 0; edge < face.sides; ++edge) {
          const auto twin = table.twins[table.face_he_offset[f] + edge];
          if (twin.face <= f)
            continue;
          const auto a =
              knotwork_face_ray(face, polygon.vertices[edge]).value();
          const auto b =
              knotwork_face_ray(face, polygon.vertices[edge + 1]).value();
          const auto across = math::cross(a, b).normalized();
          for (int step = 10; step <= 90; ++step) {
            const float t = step * 0.01f;
            const auto edge_ray = (a * (1.0f - t) + b * t).normalized();
            const float lhs = opacity((edge_ray + across * EPS).normalized());
            const float rhs = opacity((edge_ray - across * EPS).normalized());
            greatest_step = fmaxf(greatest_step, fabsf(lhs - rhs));
          }
        }
      }
      const float tolerance = solid == params.solid ? 0.025f : 0.015f;
      HS_EXPECT_LT(greatest_step, tolerance);
    }
  }
}

} // namespace hs_test::shader_chain_tests
