/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Compares face rasterization and distance with independent oracles. */

#include "tests/sdf/common.h"

namespace hs_test::sdf_tests {

// ============================================================================
// Face distance vs an independent exact oracle
// ============================================================================

/**
 * @brief Exact signed point-to-polygon distance in a face's tangent plane.
 * @param verts Face vertices on the unit sphere, in ring order.
 * @param p Probe on the unit sphere.
 * @param linear_dist Whether the face reports plane units rather than radians.
 * @return The value Face::distance must reproduce: negative inside, mapped
 *         through fast_atan2 unless the face carries linear distance.
 * @details Rebuilds the gnomonic frame from the vertices alone (normalized
 *          centroid as the projection axis), independent of the face's own
 *          projection, edge packing and basis.
 */
inline float exact_plane_distance(std::span<const math::Vector> verts,
                                  const math::Vector &p, bool linear_dist) {
  math::Vector center(0, 0, 0);
  for (const math::Vector &v : verts)
    center = center + v;
  center.normalize();
  const math::Vector u =
      (verts[0] - center * math::dot(verts[0], center)).normalized();
  const math::Vector w = math::cross(center, u).normalized();
  const auto project = [&](const math::Vector &v) {
    const double d = math::dot(v, center);
    return OraclePoint2D{math::dot(v, u) / d, math::dot(v, w) / d};
  };
  std::array<OraclePoint2D, SDF::FaceScratchBuffer::MAX_VERTS> polygon;
  for (size_t i = 0; i < verts.size(); ++i)
    polygon[i] = project(verts[i]);
  const float plane_exact = static_cast<float>(polygon_distance_oracle(
      std::span(polygon).first(verts.size()), project(p)));
  return linear_dist ? plane_exact : math::fast_atan2(plane_exact, 1.0f);
}

/**
 * @brief Builds one tilted N-gon face and scans its gnomonic box against an exact oracle.
 * @param sample_total Accumulates the number of non-culled samples evaluated.
 * @param sides Number of polygon points (must be <= 8).
 * @param rho Angular circumradius of the face, in radians.
 * @param axis Pole direction the face's basis is built around.
 * @param rho_inner Inner-vertex radius; > 0 interleaves star points (concave).
 * @param stride Ring step between consecutive face vertices; a stride > 1
 * coprime to sides joins the points into a self-intersecting star.
 * @details Convex and concave faces match the oracle throughout the cull disk.
 */
inline void check_face_distance_oracle(int &sample_total, int sides, float rho,
                                       const math::Vector &axis,
                                       float rho_inner = 0.0f, int stride = 1) {
  constexpr int H = 144;
  const math::LatitudeGeometry GEOMETRY(H);
  math::Basis basis = math::make_basis(math::Quaternion(), axis);
  math::Vector verts3d[16];
  uint16_t idx[16];
  const int n_verts =
      build_regular_face(basis, sides, rho, rho_inner, verts3d, idx);
  if (n_verts == 0)
    return;
  if (stride != 1) {
    math::Vector ring[16];
    std::copy(verts3d, verts3d + n_verts, ring);
    for (int i = 0; i < n_verts; ++i)
      verts3d[i] = ring[(i * stride) % n_verts];
  }

  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(std::span<const math::Vector>(verts3d, n_verts),
                         std::span<const uint16_t>(idx, n_verts), scratch,
                         GEOMETRY, H, nullptr, nullptr, SDF::BOUNDS_MARGIN);
  HS_EXPECT_EQ(face.is_convex(), rho_inner <= 0.0f && stride == 1);
  const uint32_t probe_flags = face.probe_flags();

  int samples = 0;
  // Gnomonic point normalize(center + u*px + w*py): distance() recovers (px,py)
  // exactly after dividing by dot(p,center).
  const float reach = PreparedFaceTestAccess::max_dist(face) * 0.98f;
  constexpr int G = 64;
  for (int gi = 0; gi <= G; ++gi) {
    for (int gj = 0; gj <= G; ++gj) {
      float px = -reach + (2.0f * reach) * gi / G;
      float py = -reach + (2.0f * reach) * gj / G;
      math::Vector p =
          (face.centroid() + face.tangent_u() * px + face.tangent_w() * py)
              .normalized();

      hs::g_scan_metrics.exact_hits = 0;
      SDF::DistanceResult res = SDF::distance_of(face, p);
      SDF::DistanceResult cached_res;
      face.distance_with_flags(p, cached_res, FLT_MAX, probe_flags);
      HS_EXPECT_EQ(std::memcmp(&res, &cached_res, sizeof(res)), 0);
      if (hs::g_scan_metrics.exact_hits == 0) {
        HS_EXPECT_GT(px * px + py * py, face.cull_radius_sq() * (1.0f - 1e-4f));
        continue;
      }

      const float expected =
          exact_plane_distance(std::span<const math::Vector>(verts3d, n_verts),
                               p, PreparedFaceTestAccess::linear_dist(face));

      HS_EXPECT_NEAR(res.raw_dist, expected, 1e-4f);
      ++samples;
    }
  }
  sample_total += samples;
  HS_EXPECT_GT(samples, 100);
}

/** @brief Checks backtracking rejection and inside/outside sector signs. */
inline void test_face_sector_backtrack_sign() {
  int admitted = 0;
  for (float bend : {-0.08f, -0.04f, 0.0f, 0.04f, 0.08f}) {
    math::Vector vertices[12];
    uint16_t indices[12];
    for (int i = 0; i < 12; ++i) {
      const float angle = (i == 1 ? bend : i * math::TWO_PI_F / 12.0f);
      const float radius = (i & 1) ? 0.24f : 0.5f;
      vertices[i] =
          math::Vector(radius * cosf(angle), radius * sinf(angle), 1.0f)
              .normalized();
      indices[i] = static_cast<uint16_t>(i);
    }
    SDF::FaceScratchBuffer scratch;
    SDF::PreparedFace face(std::span<const math::Vector>(vertices, 12),
                           std::span<const uint16_t>(indices, 12), scratch,
                           math::LatitudeGeometry(144), 144, nullptr, nullptr,
                           SDF::BOUNDS_MARGIN);
    HS_EXPECT_EQ(PreparedFaceTestAccess::sector_ok(face), bend >= 0.0f);
    if (!PreparedFaceTestAccess::sector_ok(face)) {
      HS_EXPECT_EQ(face.probe_flags() & SDF::PreparedFace::PROBE_SECTOR, 0u);
      continue;
    }
    for (int x = -100; x <= 100; ++x)
      for (int y = -100; y <= 100; ++y) {
        const float px = x * 0.005f;
        const float py = y * 0.005f;
        bool sector_inside;
        const float sector = face.plane_dsq_sector(px, py, sector_inside);
        const math::Vector p =
            (face.centroid() + face.tangent_u() * px + face.tangent_w() * py)
                .normalized();
        const float expected = exact_plane_distance(vertices, p, true);
        HS_EXPECT_NEAR(sqrtf(sector), fabsf(expected), 1e-5f);
        if (fabsf(expected) > 1e-5f)
          HS_EXPECT_EQ(sector_inside, expected < 0.0f);
      }
    ++admitted;
  }
  HS_EXPECT_EQ(admitted, 3);
}

/**
 * @brief Computes polygon distance and ray parity in double precision.
 * @param face Face supplying the planar polygon.
 * @param px Probe x in the face plane.
 * @param py Probe y in the face plane.
 * @return Signed point-to-polygon distance, negative inside.
 */
inline double double_polygon_distance(const SDF::PreparedFace &face, float px,
                                      float py) {
  std::array<OraclePoint2D, SDF::FaceScratchBuffer::MAX_VERTS> polygon;
  for (int i = 0; i < face.vertex_count(); ++i)
    polygon[i] = {PreparedFaceTestAccess::poly_2d(face)[i].x,
                  PreparedFaceTestAccess::poly_2d(face)[i].y};
  return polygon_distance_oracle(std::span(polygon).first(face.vertex_count()),
                                 {px, py});
}

/** @brief Running error tally of probes against `double_polygon_distance`. */
struct OracleStats {
  size_t probes = 0;      ///< Probes recorded.
  size_t sign_errors = 0; ///< Probes whose sign disagrees with the oracle.
  double max_error = 0.0; ///< Largest absolute distance error.
};

/**
 * @brief Records one squared plane distance against the double oracle.
 * @param face Face the distance was taken on.
 * @param squared Squared plane distance under test.
 * @param inside Inside flag reported with @p squared.
 * @param px Probe x in the face plane.
 * @param py Probe y in the face plane.
 * @param stats Tally receiving the probe.
 * @details Sign disagreements count only where the oracle is beyond 1e-7.
 */
inline void probe_against_oracle(const SDF::PreparedFace &face, float squared,
                                 bool inside, float px, float py,
                                 OracleStats &stats) {
  const double expected = double_polygon_distance(face, px, py);
  const double actual = (inside ? -1.0 : 1.0) * std::sqrt(squared);
  stats.max_error =
      hs_test::fold_worst(stats.max_error, std::abs(actual - expected));
  if (std::abs(expected) > 1e-7)
    stats.sign_errors += (actual < 0.0) != (expected < 0.0);
  ++stats.probes;
}

/**
 * @brief Distance error of one shipping-recipe probe against the oracle.
 * @param actual Distance under test.
 * @param expected Oracle distance.
 * @return Absolute error, or NaN for a NaN input.
 */
inline double recipe_distance_error(float actual, double expected) {
  return std::abs(actual - expected);
}

/** @brief Invalid exterior distances poison the oracle reductions. */
inline void test_face_oracle_rejects_invalid_distances() {
  const math::Vector vertices[4] = {
      math::Vector(0.3f, 0.0f, 1.0f).normalized(),
      math::Vector(0.0f, 0.3f, 1.0f).normalized(),
      math::Vector(-0.3f, 0.0f, 1.0f).normalized(),
      math::Vector(0.0f, -0.3f, 1.0f).normalized()};
  const uint16_t INDICES[4] = {0, 1, 2, 3};
  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(vertices, INDICES, scratch,
                         math::LatitudeGeometry(144), 144, nullptr, nullptr,
                         SDF::BOUNDS_MARGIN);
  HS_EXPECT_EQ(face.vertex_count(), 4);
  bool inside;
  const float squared = face.plane_dsq_exact(0.9f, 0.9f, inside);
  HS_EXPECT_FALSE(inside);
  OracleStats valid;
  probe_against_oracle(face, squared, inside, 0.9f, 0.9f, valid);
  HS_EXPECT_LT(valid.max_error, 1e-5);
  for (float invalid : {std::numeric_limits<float>::quiet_NaN(), -squared}) {
    OracleStats stats;
    probe_against_oracle(face, squared, inside, 0.9f, 0.9f, stats);
    probe_against_oracle(face, invalid, false, 0.9f, 0.9f, stats);
    HS_EXPECT_TRUE(std::isnan(stats.max_error));
  }
  const double expected = double_polygon_distance(face, 0.9f, 0.9f);
  HS_EXPECT_GT(expected, 0.0);
  HS_EXPECT_TRUE(std::isnan(recipe_distance_error(
      std::numeric_limits<float>::quiet_NaN(), expected)));
}

/** @brief Asymmetric monotonic stars certify omitted-edge distance and sign. */
inline void test_face_asymmetric_sector_matches_oracle() {
  constexpr int COUNT = 12;
  constexpr float RADII[6] = {0.5f, 0.02f, 0.4f, 0.2f, 0.5f, 0.02f};
  for (bool reverse : {false, true})
    for (int shift : {0, 5}) {
      math::Vector vertices[COUNT];
      uint16_t indices[COUNT];
      for (int i = 0; i < COUNT; ++i) {
        const float angle = i * math::TWO_PI_F / COUNT;
        vertices[i] = math::Vector(RADII[i % 6] * cosf(angle),
                                   RADII[i % 6] * sinf(angle), 1.0f)
                          .normalized();
        indices[i] =
            static_cast<uint16_t>((shift + (reverse ? COUNT - i : i)) % COUNT);
      }
      SDF::FaceScratchBuffer scratch;
      SDF::PreparedFace face(vertices, indices, scratch,
                             math::LatitudeGeometry(144), 144, nullptr, nullptr,
                             SDF::BOUNDS_MARGIN);
      HS_EXPECT_TRUE(PreparedFaceTestAccess::sector_ok(face));
      if (!PreparedFaceTestAccess::sector_ok(face))
        continue;
      for (bool zero_radius : {false, true}) {
        if (zero_radius) {
          PreparedFaceTestAccess::sector_min_radius_sq(face) = 0.0f;
          for (int i = 0; i < COUNT; ++i)
            scratch.planes[i].z = 0.0f;
        }
        const auto rays = PreparedFaceTestAccess::poly_2d(face);
        for (int i = 0; i < COUNT; ++i) {
          const float px = rays[i].x * 0.375f;
          const float py = rays[i].y * 0.375f;
          bool exact_inside;
          const float exact = face.plane_dsq_exact(px, py, exact_inside);
          for (int sector : {i, (i + COUNT - 1) % COUNT}) {
            bool inside;
            const float squared =
                face.plane_dsq_sector(px, py, inside, FLT_MAX, &sector);
            HS_EXPECT_NEAR(squared, exact, 1e-8f);
            HS_EXPECT_EQ(inside, exact_inside);
          }
        }
        for (int x = -50; x <= 50; ++x) {
          int sector = -1;
          for (int y = -50; y <= 50; ++y) {
            const float px = x * 0.01f, py = y * 0.01f;
            bool inside;
            const float squared = face.plane_dsq_sector(px, py, inside);
            const double expected = double_polygon_distance(face, px, py);
            const double actual = (inside ? -1.0 : 1.0) * std::sqrt(squared);
            HS_EXPECT_NEAR(actual, expected, 1e-5);
            bool carried_inside;
            const float carried =
                face.plane_dsq_sector(px, py, carried_inside, FLT_MAX, &sector);
            const double carried_actual =
                (carried_inside ? -1.0 : 1.0) * std::sqrt(carried);
            HS_EXPECT_NEAR(carried_actual, expected, 1e-5);
            const auto &ray_a = PreparedFaceTestAccess::poly_2d(face)[sector];
            const auto &ray_b =
                PreparedFaceTestAccess::poly_2d(face)[sector + 1];
            HS_EXPECT_GE((ray_a.x * py - ray_a.y * px) *
                             PreparedFaceTestAccess::sector_sgn(face),
                         -1e-6f);
            HS_EXPECT_GE((px * ray_b.y - py * ray_b.x) *
                             PreparedFaceTestAccess::sector_sgn(face),
                         -1e-6f);
            for (float limit : {0.0f, 0.0001f, 0.01f}) {
              bool capped_inside;
              const float capped =
                  face.plane_dsq_sector(px, py, capped_inside, limit);
              HS_EXPECT_EQ(capped_inside, inside);
              if (inside || squared < limit)
                HS_EXPECT_NEAR(capped, squared, 1e-8f);
              else
                HS_EXPECT_GE(capped, limit);
            }
          }
        }
      }
    }
}

/** @brief Face randomized sector matches oracle. */
inline void test_face_randomized_sector_matches_oracle() {
  hs::Pcg32 state(0x4a39b70du);
  auto random = [&]() { return rand_uniform(state, 0.0f, 1.0f); };
  OracleStats stats;
  size_t admitted = 0;
  for (int count = 10; count <= SDF::FaceScratchBuffer::MAX_VERTS; ++count) {
    size_t admitted_count = 0;
    for (int variant = 0; variant < 16; ++variant) {
      math::Vector vertices[SDF::FaceScratchBuffer::MAX_VERTS];
      uint16_t indices[SDF::FaceScratchBuffer::MAX_VERTS];
      const float rotation = random() * math::TWO_PI_F;
      const int shift = int(random() * count);
      for (int i = 0; i < count; ++i) {
        const float angle =
            rotation + (i + 0.4f * (random() - 0.5f)) * math::TWO_PI_F / count;
        const float radial_a = random();
        const float radial_b = random();
        const float radius = 0.12f + 0.68f * radial_a * radial_b;
        vertices[i] =
            math::Vector(radius * cosf(angle), radius * sinf(angle), 1.0f)
                .normalized();
        indices[i] = static_cast<uint16_t>(
            (shift + ((variant & 1) ? count - i : i)) % count);
      }
      SDF::FaceScratchBuffer scratch;
      SDF::PreparedFace face(std::span(vertices, count),
                             std::span(indices, count), scratch,
                             math::LatitudeGeometry(144), 144, nullptr, nullptr,
                             SDF::BOUNDS_MARGIN);
      if (!PreparedFaceTestAccess::sector_ok(face))
        continue;
      ++admitted;
      ++admitted_count;
      int carried_sector = -1;
      auto probe = [&](float px, float py) {
        bool inside;
        const float squared = face.plane_dsq_sector(px, py, inside);
        probe_against_oracle(face, squared, inside, px, py, stats);
        bool carried_inside;
        const float carried = face.plane_dsq_sector(px, py, carried_inside,
                                                    FLT_MAX, &carried_sector);
        probe_against_oracle(face, carried, carried_inside, px, py, stats);
      };
      probe(0.0f, 0.0f);
      for (int i = 0; i < count; ++i)
        for (float scale :
             {0.01f, 0.5f, 0.99f, 0.999999f, 1.0f, 1.000001f, 1.01f, 2.0f})
          probe(PreparedFaceTestAccess::poly_2d(face)[i].x * scale,
                PreparedFaceTestAccess::poly_2d(face)[i].y * scale);
      const float min_radius =
          std::sqrt(PreparedFaceTestAccess::sector_min_radius_sq(face));
      for (int i = 0; i < count; ++i) {
        const float angle = math::TWO_PI_F * i / count;
        for (float scale : {0.999999f, 1.0f, 1.000001f})
          probe(min_radius * scale * cosf(angle),
                min_radius * scale * sinf(angle));
      }
      for (int i = 0; i < 1000; ++i) {
        const float px = (random() - 0.5f) * 2.0f;
        const float py = (random() - 0.5f) * 2.0f;
        probe(px, py);
      }
    }
    HS_EXPECT_GT(admitted_count, 0u);
  }
  std::printf("random sector oracle: %zu admitted, %zu probes, "
              "%zu sign errors, max distance error %.9g\n",
              admitted, stats.probes, stats.sign_errors, stats.max_error);
  HS_EXPECT_GT(admitted, 700u);
  HS_EXPECT_GT(stats.probes, 900000u);
  HS_EXPECT_EQ(stats.sign_errors, 0u);
  HS_EXPECT_LT(stats.max_error, 1e-5);
}

/** @brief Face randomized backtracking matches oracle. */
inline void test_face_randomized_backtracking_matches_oracle() {
  hs::Pcg32 state(0x39be4207u);
  auto random = [&]() { return rand_uniform(state, 0.0f, 1.0f); };
  OracleStats stats;
  for (int count = 4; count <= SDF::FaceScratchBuffer::MAX_VERTS; ++count)
    for (int variant = 0; variant < 8; ++variant) {
      math::Vector vertices[SDF::FaceScratchBuffer::MAX_VERTS];
      uint16_t indices[SDF::FaceScratchBuffer::MAX_VERTS];
      const float rotation = random() * math::TWO_PI_F;
      for (int i = 0; i < count; ++i) {
        const float angle = rotation + i * math::TWO_PI_F / count;
        const float radius = 0.08f + 0.62f * random();
        vertices[i] =
            math::Vector(radius * cosf(angle), radius * sinf(angle), 1.0f)
                .normalized();
        indices[i] = static_cast<uint16_t>((variant & 1) ? count - 1 - i : i);
      }
      const int swap = int(random() * (count - 1));
      std::swap(indices[swap], indices[swap + 1]);
      if (variant & 2)
        vertices[indices[(swap + 1) % count]] = vertices[indices[swap]];
      SDF::FaceScratchBuffer scratch;
      SDF::PreparedFace face(std::span(vertices, count),
                             std::span(indices, count), scratch,
                             math::LatitudeGeometry(144), 144, nullptr, nullptr,
                             SDF::BOUNDS_MARGIN);
      HS_EXPECT_EQ(face.vertex_count(), count);
      auto probe = [&](float px, float py) {
        bool inside;
        const float squared = face.plane_dsq_exact(px, py, inside);
        probe_against_oracle(face, squared, inside, px, py, stats);
      };
      probe(0.0f, 0.0f);
      for (int i = 0; i < count; ++i) {
        const float y = PreparedFaceTestAccess::poly_2d(face)[i].y;
        const float x = (random() - 0.5f) * 2.0f;
        probe(x, y);
        probe(x, std::nextafter(y, -INFINITY));
        probe(x, std::nextafter(y, INFINITY));
      }
      for (int i = 0; i < 1000; ++i) {
        const float px = (random() - 0.5f) * 2.0f;
        const float py = (random() - 0.5f) * 2.0f;
        probe(px, py);
      }
    }
  std::printf("backtracking oracle: %zu probes, %zu sign errors, "
              "max distance error %.9g\n",
              stats.probes, stats.sign_errors, stats.max_error);
  HS_EXPECT_GT(stats.probes, 480000u);
  HS_EXPECT_EQ(stats.sign_errors, 0u);
  HS_EXPECT_LT(stats.max_error, 1e-5);
}

/** @brief Face tied rows match oracle. */
inline void test_face_tied_rows_match_oracle() {
  constexpr int COUNT = 12;
  const float z = sqrtf(0.75f);
  const math::Vector corners[4] = {
      {0.5f, 0.0f, z}, {0.0f, 0.5f, z}, {-0.5f, -0.0f, z}, {-0.0f, -0.5f, z}};
  OracleStats stats;
  for (bool reverse : {false, true}) {
    math::Vector vertices[COUNT];
    uint16_t indices[COUNT];
    for (int i = 0; i < COUNT; ++i) {
      vertices[i] = corners[i / 3];
      indices[i] = static_cast<uint16_t>(reverse ? COUNT - 1 - i : i);
    }
    std::swap(indices[2], indices[3]);
    SDF::FaceScratchBuffer scratch;
    SDF::PreparedFace face(vertices, indices, scratch,
                           math::LatitudeGeometry(144), 144, nullptr, nullptr,
                           SDF::BOUNDS_MARGIN);
    HS_EXPECT_EQ(face.vertex_count(), COUNT);
    HS_EXPECT_FALSE(face.is_convex());
    HS_EXPECT_FALSE(PreparedFaceTestAccess::sector_ok(face));
    auto probe = [&](float x, float y) {
      bool inside;
      const float squared = face.plane_dsq_exact(x, y, inside);
      probe_against_oracle(face, squared, inside, x, y, stats);
    };
    for (int x = -40; x <= 40; ++x) {
      for (int y = -40; y <= 40; ++y)
        probe(x * 0.02f, y * 0.02f);
      for (const auto &vertex : PreparedFaceTestAccess::poly_2d(face)) {
        probe(x * 0.02f, vertex.y);
        probe(x * 0.02f, std::nextafter(vertex.y, -INFINITY));
        probe(x * 0.02f, std::nextafter(vertex.y, INFINITY));
      }
    }
  }
  HS_EXPECT_EQ(stats.sign_errors, 0u);
  HS_EXPECT_LT(stats.max_error, 1e-5);
}

/**
 * @brief Records covered face pixels and checks each offered coordinate.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H> struct FaceOraclePipeline {
  /// Covered pixels in row-major order.
  std::vector<bool> covered = std::vector<bool>(W * H);
  /** @brief Validates and records a pixel coordinate.
   * @param x Column index.
   * @param y Row index. */
  void plot_in_bounds(Canvas &, int x, int y, const Pixel &, uint16_t, float) {
    HS_EXPECT_GE(x, 0);
    HS_EXPECT_LT(x, W);
    HS_EXPECT_GE(y, 0);
    HS_EXPECT_LT(y, H);
    if (x < 0 || x >= W || y < 0 || y >= H)
      return;
    covered[y * W + x] = true;
  }
};

/**
 * @brief Counts interior pixels of a face that preparation culled.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param mesh Mesh containing the face.
 * @param indices Face vertices in ring order.
 * @return Pixels more than the plane-distance tolerance inside the face.
 */
template <int W, int H>
inline size_t count_culled_face_interior(const PolyMesh &mesh,
                                         std::span<const uint16_t> indices) {
  using Point = std::array<double, 3>;
  const auto dot = [](const Point &a, const Point &b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  };
  const auto cross = [](const Point &a, const Point &b) {
    return Point{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                 a[0] * b[1] - a[1] * b[0]};
  };
  const auto point = [](const math::Vector &v) { return Point{v.x, v.y, v.z}; };
  const auto normalized = [&](Point p) {
    const double length = std::sqrt(dot(p, p));
    for (double &component : p)
      component /= length;
    return p;
  };

  Point center{};
  for (const uint16_t index : indices) {
    const Point v = point(mesh.vertices[index]);
    for (size_t axis = 0; axis < center.size(); ++axis)
      center[axis] += v[axis];
  }
  const double center_length_sq = dot(center, center);
  HS_EXPECT_GT(center_length_sq, 0.0);
  if (center_length_sq <= 0.0)
    return 0;
  center = normalized(center);
  const Point reference =
      std::abs(center[0]) < 0.5 ? Point{1.0, 0.0, 0.0} : Point{0.0, 1.0, 0.0};
  const Point u = normalized(cross(center, reference));
  const Point w = cross(center, u);
  const auto project = [&](const Point &p, double cosine) {
    return OraclePoint2D{dot(p, u) / cosine, dot(p, w) / cosine};
  };

  std::vector<OraclePoint2D> polygon;
  polygon.reserve(indices.size());
  double radius_sq = 0.0;
  for (const uint16_t index : indices) {
    const Point v = point(mesh.vertices[index]);
    const double cosine = dot(v, center);
    HS_EXPECT_GT(cosine, 0.0);
    if (cosine <= 0.0)
      return 0;
    const auto p = project(v, cosine);
    polygon.push_back(p);
    radius_sq = std::max(radius_sq, p.x * p.x + p.y * p.y);
  }
  const double min_cosine = 1.0 / std::sqrt(1.0 + radius_sq);
  size_t missing = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const Point p = point(math::pixel_to_vector<W, H>(x, y));
      const double cosine = dot(p, center);
      if (cosine >= min_cosine)
        missing += polygon_distance_oracle(polygon, project(p, cosine)) < -1e-4;
    }
  return missing;
}

/**
 * @brief Checks distance, sign and palette depth for a shipping recipe mesh.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param mesh Baked recipe mesh under test.
 */
template <int W, int H>
inline void check_face_shipping_recipes_match_oracle(const PolyMesh &mesh) {
  HS_CONTEXT("grid", W, H);
  size_t interior = 0, exterior = 0;
  double max_distance_error = 0.0, max_depth_error = 0.0;
  size_t sign_errors = 0, admission_errors = 0, missing_interior = 0;
  hs_test::StubEffect effect(W, H);
  Canvas canvas(effect);
  FaceOraclePipeline<W, H> pipeline;
  size_t offset = 0;
  for (const auto count : mesh.face_counts) {
    const std::span<const uint16_t> indices(mesh.faces.data() + offset, count);
    offset += count;
    SDF::FaceScratchBuffer scratch;
    SDF::PreparedFace face(mesh.vertices, indices, scratch,
                           math::LatitudeGeometry(H), H, nullptr, nullptr,
                           SDF::BOUNDS_MARGIN);
    if (face.vertex_count() == 0) {
      missing_interior += count_culled_face_interior<W, H>(mesh, indices);
      continue;
    }
    const uint32_t flags = face.probe_flags();
    if (PreparedFaceTestAccess::sector_ok(face))
      for (int i = 0; i < face.vertex_count(); ++i)
        admission_errors += PreparedFaceTestAccess::sector_keys(face)[i] >=
                            PreparedFaceTestAccess::sector_keys(face)[i + 1];
    std::fill(pipeline.covered.begin(), pipeline.covered.end(), false);
    auto shader = [&](const math::Vector &, Fragment &fragment) {
      fragment.color = Color4(Pixel(60000, 60000, 60000), 1.0f);
    };
    Scan::rasterize_face<W, H>(pipeline, canvas, face, shader);
    const float min_cos = 1.0f / sqrtf(1.0f + face.cull_radius_sq());
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const math::Vector p = math::pixel_to_vector<W, H>(x, y);
        const float cosine = math::dot(p, face.centroid());
        if (cosine < min_cos)
          continue;
        const float px = math::dot(p, face.tangent_u()) / cosine;
        const float py = math::dot(p, face.tangent_w()) / cosine;
        const double plane_expected = double_polygon_distance(face, px, py);
        const double expected =
            PreparedFaceTestAccess::linear_dist(face)
                ? plane_expected
                : math::fast_atan2(static_cast<float>(plane_expected), 1.0f);
        SDF::DistanceResult actual;
        face.distance_with_flags(p, actual, FLT_MAX, flags, min_cos);
        max_distance_error = hs_test::fold_worst(
            max_distance_error,
            recipe_distance_error(actual.raw_dist, expected));
        if (std::abs(expected) > 1e-6)
          sign_errors += (actual.raw_dist < 0.0f) != (expected < 0.0);
        const double expected_depth =
            std::clamp(-expected / face.inradius(), 0.0, 1.0);
        const double actual_depth =
            std::clamp(-double(actual.raw_dist) / face.inradius(), 0.0, 1.0);
        max_depth_error = hs_test::fold_worst(
            max_depth_error, std::abs(actual_depth - expected_depth));
        if (expected < -1e-4)
          missing_interior += !pipeline.covered[y * W + x];
        interior += expected < 0.0;
        exterior += expected > 0.0;
      }
  }
  HS_EXPECT_EQ(missing_interior, 0u);
  HS_EXPECT_EQ(admission_errors, 0u);
  HS_EXPECT_EQ(sign_errors, 0u);
  HS_EXPECT_LT(max_distance_error, 1e-5);
  HS_EXPECT_LT(max_depth_error, 1e-4);
  HS_EXPECT_GT(interior, 0u);
  HS_EXPECT_GT(exterior, 0u);
}

/** @brief Face shipping recipes match oracle. */
inline void test_face_shipping_recipes_match_oracle() {
  static uint8_t recipe_a[2 * 1024 * 1024];
  static uint8_t recipe_b[2 * 1024 * 1024];
  for (const auto &entry : Solids::islamic_registry) {
    HS_CONTEXT(entry.name);
    Arena a(recipe_a, sizeof(recipe_a)), b(recipe_b, sizeof(recipe_b));
    const PolyMesh mesh = entry.generate(a, b);
    check_face_shipping_recipes_match_oracle<288, 144>(mesh);
    check_face_shipping_recipes_match_oracle<96, 48>(mesh);
  }
}

/**
 * @brief Verifies Face::distance agrees with the polygon oracle throughout its cull disk.
 */
inline void test_face_distance_matches_exact_oracle() {
  int samples = 0;
  check_face_distance_oracle(samples, /*sides=*/3, 0.45f,
                             math::Vector(0.4f, 0.3f, 1.0f));
  check_face_distance_oracle(samples, /*sides=*/5, 0.50f,
                             math::Vector(0.4f, 0.3f, 1.0f));
  check_face_distance_oracle(samples, /*sides=*/6, 0.40f,
                             math::Vector(-0.6f, 0.5f, 0.7f));
  check_face_distance_oracle(samples, /*sides=*/3, 0.12f,
                             math::Vector(0.4f, 0.3f, 1.0f));
  check_face_distance_oracle(samples, /*sides=*/4, 0.50f,
                             math::Vector(0.4f, 0.3f, 1.0f),
                             /*rho_inner=*/0.25f);
  // Concave star: convexity detection must reject it and the exact walk must
  // reproduce the oracle everywhere.
  check_face_distance_oracle(samples, /*sides=*/6, 0.50f,
                             math::Vector(0.4f, 0.3f, 1.0f),
                             /*rho_inner=*/0.25f);
  // Pentagram {5/2}: every turn shares one sign but the edges wind twice, so
  // the parity walk must serve it.
  check_face_distance_oracle(samples, /*sides=*/5, 0.50f,
                             math::Vector(0.4f, 0.3f, 1.0f),
                             /*rho_inner=*/0.0f, /*stride=*/2);
  HS_EXPECT_GT(samples, 1000);
}

/** @brief Thin-face rectangle rejection preserves signed distances within reach. */
inline void test_face_plane_box_rejection() {
  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0.4f, 0.3f, 1.0f));
  constexpr float POLYGON[6][2] = {{-0.14f, -0.02f}, {0.14f, -0.02f},
                                   {0.14f, 0.0f},    {0.0f, 0.0f},
                                   {0.0f, 0.02f},    {-0.14f, 0.02f}};
  math::Vector vertices[6];
  uint16_t indices[6];
  for (int i = 0; i < 6; ++i) {
    indices[i] = i;
    vertices[i] = (basis.v + basis.u * POLYGON[i][0] + basis.w * POLYGON[i][1])
                      .normalized();
  }
  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(vertices, indices, scratch,
                         math::LatitudeGeometry(144), 144, nullptr, nullptr,
                         SDF::BOUNDS_MARGIN);
  HS_EXPECT_FALSE(face.is_convex());
  const uint32_t flags = face.probe_flags();
  HS_EXPECT_NE(flags & SDF::PreparedFace::PROBE_PLANE_BOX, 0u);
  constexpr float REACH = 0.01f;
  size_t retained = 0, rejected = 0;
  for (int x = -20; x <= 20; ++x)
    for (int y = -20; y <= 20; ++y) {
      const float px = x * 0.01f, py = y * 0.01f;
      bool inside;
      const float squared = face.plane_dsq_exact(px, py, inside);
      const float expected = (inside ? -1.0f : 1.0f) * sqrtf(squared);
      SDF::DistanceResult actual;
      face.distance_projected(1.0f, px, py, actual, FLT_MAX, flags, 0.0f,
                              REACH);
      if (expected < REACH * (1.0f - 1e-5f)) {
        HS_EXPECT_NEAR(actual.dist, expected, 1e-6f);
        ++retained;
      } else {
        HS_EXPECT_GE(actual.dist, REACH * (1.0f - 1e-5f));
        rejected += actual.dist == SDF::FAR_SENTINEL;
      }
    }
  HS_EXPECT_GT(retained, 0u);
  HS_EXPECT_GT(rejected, 0u);
}

/** @brief Convex rejection preserves every distance below its cutoff. */
inline void test_face_convex_rejection_cutoff() {
  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0.4f, 0.3f, 1.0f));
  math::Vector vertices[16];
  uint16_t indices[16];
  const int count =
      build_regular_face(basis, 6, 0.12f, 0.0f, vertices, indices);
  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(std::span(vertices, count), std::span(indices, count),
                         scratch, math::LatitudeGeometry(144), 144, nullptr,
                         nullptr, SDF::BOUNDS_MARGIN);
  HS_EXPECT_TRUE(face.is_convex());
  int rejected = 0, retained = 0;
  for (const float cutoff : {0.0f, 0.01f, 0.04f})
    for (int x = -24; x <= 24; ++x)
      for (int y = -24; y <= 24; ++y) {
        const float px = x * 0.01f, py = y * 0.01f;
        const float exact = face.plane_dist_convex(px, py);
        const float bounded = face.plane_dist_convex(px, py, cutoff);
        if (exact < cutoff) {
          HS_EXPECT_EQ(bounded, exact);
          ++retained;
        } else {
          HS_EXPECT_GE(bounded, cutoff);
          ++rejected;
        }
      }
  HS_EXPECT_GT(retained, 100);
  HS_EXPECT_GT(rejected, 100);
  for (int i = 0; i < count; ++i) {
    const auto &edge = PreparedFaceTestAccess::packed_edges(face)[i];
    const auto &plane = PreparedFaceTestAccess::half_planes(face)[i];
    for (const float fraction : {-0.001f, 0.0f, 0.5f, 1.0f, 1.001f})
      for (const float offset : {-0.02f, -0.0001f, 0.0001f, 0.02f, 0.1f}) {
        const float px = edge.vx + fraction * edge.ex + offset * plane.nx;
        const float py = edge.vy + fraction * edge.ey + offset * plane.ny;
        HS_EXPECT_NEAR(face.plane_dist_convex(px, py),
                       double_polygon_distance(face, px, py), 1e-5f);
      }
  }
}

// ============================================================================
// Face congruence-class LUT vs the exact oracle
//
// Face::distance with a bound ClassLut serves sign-pure probes >= one cell
// diagonal from the boundary via a bilinear lookup in the canonical class
// frame; everything else falls back to the exact walk on the true edges.
// ============================================================================

/**
 * @brief Bakes a canonical LUT from one concave star face and sweeps a
 *        transformed congruent copy against the exact oracle.
 * @param lut_total Accumulates the number of samples served by the LUT path.
 * @param cyc Cyclic shift applied to the copy's vertex order.
 * @param reflected Mirror the copy (and reverse its order, preserving winding).
 * @param rot_angle 3D rotation applied to the copy's vertices.
 */
inline void check_face_class_lut(int &lut_total, int cyc, bool reflected,
                                 float rot_angle) {
  constexpr int H = 144;
  const math::LatitudeGeometry GEOMETRY(H);
  constexpr int SIDES = 6, N_VERTS = 2 * SIDES;
  constexpr float RHO = 0.40f, RHO_INNER = 0.20f;
  const math::Vector AXIS(0.4f, 0.3f, 1.0f);

  math::Basis basis = math::make_basis(math::Quaternion(), AXIS);
  math::Vector orig[N_VERTS];
  uint16_t canon_idx[N_VERTS];
  HS_EXPECT_EQ(
      build_regular_face(basis, SIDES, RHO, RHO_INNER, orig, canon_idx),
      N_VERTS);
  orig[1] = (orig[1] + basis.v * .16f).normalized();
  orig[3] = (orig[3] - basis.v * .20f + basis.u * .06f).normalized();
  orig[9] = (orig[9] + basis.w * .10f).normalized();

  // Canonical polygon: the untransformed face's own centered 2D projection.
  SDF::FaceScratchBuffer canon_scratch;
  SDF::PreparedFace canon_face(std::span<const math::Vector>(orig, N_VERTS),
                               std::span<const uint16_t>(canon_idx, N_VERTS),
                               canon_scratch, GEOMETRY, H, nullptr, nullptr,
                               SDF::BOUNDS_MARGIN);
  HS_EXPECT_TRUE(!canon_face.is_convex());
  float canon[2 * N_VERTS];
  float mx = 0.0f, my = 0.0f;
  for (int i = 0; i < N_VERTS; ++i) {
    mx += PreparedFaceTestAccess::poly_2d(canon_face)[i].x;
    my += PreparedFaceTestAccess::poly_2d(canon_face)[i].y;
  }
  mx /= N_VERTS;
  my /= N_VERTS;
  for (int i = 0; i < N_VERTS; ++i) {
    canon[2 * i] = PreparedFaceTestAccess::poly_2d(canon_face)[i].x - mx;
    canon[2 * i + 1] = PreparedFaceTestAccess::poly_2d(canon_face)[i].y - my;
  }

  static int16_t lut_data[64 * 64];
  SDF::ClassLut lut;
  SDF::build_canonical_distance_lut(canon, N_VERTS, 64, lut_data, lut);
  HS_EXPECT_GT(lut.safe_dist, 0.0f);
  HS_EXPECT_LT(lut.safe_dist, 0.03f);

  // Reflection reverses the vertex order to preserve winding.
  math::Vector verts[N_VERTS];
  const math::Vector rot_axis = math::Vector(0.3f, -0.8f, 0.52f).normalized();
  for (int j = 0; j < N_VERTS; ++j) {
    int src = reflected ? (N_VERTS + cyc - j) % N_VERTS : (j + cyc) % N_VERTS;
    math::Vector v =
        math::rotate(orig[src], math::make_rotation(rot_axis, rot_angle));
    if (reflected)
      v.x = -v.x;
    verts[j] = v;
  }
  int off = reflected ? cyc % N_VERTS : (N_VERTS - cyc) % N_VERTS;

  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(std::span<const math::Vector>(verts, N_VERTS),
                         std::span<const uint16_t>(canon_idx, N_VERTS), scratch,
                         GEOMETRY, H, nullptr, nullptr, SDF::BOUNDS_MARGIN);
  HS_EXPECT_TRUE(PreparedFaceTestAccess::bind_class_lut(face, &lut, canon, off,
                                                        reflected));
  const uint32_t probe_flags = face.probe_flags();
  // The clamp keeps the bilinear fetch in bounds and spans the last cell.
  const float lut_clamp = PreparedFaceTestAccess::lut_clamp(face);
  HS_EXPECT_EQ(static_cast<int>(lut_clamp), lut.n - 2);
  HS_EXPECT_GT(lut_clamp, static_cast<float>(lut.n - 2) + 0.999f);
  const float grid_max = static_cast<float>(lut.n - 1);

  // A degenerate canonical shape must be rejected by the correlation guard.
  {
    SDF::FaceScratchBuffer reject_scratch;
    static const float zeros[2 * N_VERTS] = {};
    SDF::PreparedFace reject_face(std::span<const math::Vector>(verts, N_VERTS),
                                  std::span<const uint16_t>(canon_idx, N_VERTS),
                                  reject_scratch, GEOMETRY, H, nullptr, nullptr,
                                  SDF::BOUNDS_MARGIN);
    const float reach = PreparedFaceTestAccess::report_reach_sq(reject_face);
    const uint32_t flags = reject_face.probe_flags();
    HS_EXPECT_TRUE(PreparedFaceTestAccess::bind_class_lut(
        reject_face, &lut, canon, off, reflected));
    HS_EXPECT_TRUE(!PreparedFaceTestAccess::bind_class_lut(reject_face, &lut,
                                                           zeros, 0, false));
    if (reflected)
      HS_EXPECT_FALSE(PreparedFaceTestAccess::bind_class_lut(
          reject_face, &lut, canon, off, false));
    HS_EXPECT_EQ(PreparedFaceTestAccess::report_reach_sq(reject_face), reach);
    HS_EXPECT_EQ(reject_face.probe_flags(), flags);
  }

  int lut_samples = 0, sign_mismatches = 0;
  int interior_samples = 0;
  double interior_error = 0;
  float min_lut_mag = FLT_MAX;
  const float reach = PreparedFaceTestAccess::max_dist(face) * 0.98f;
  constexpr int G = 96;
  for (int gi = 0; gi <= G; ++gi) {
    for (int gj = 0; gj <= G; ++gj) {
      float px = -reach + (2.0f * reach) * gi / G;
      float py = -reach + (2.0f * reach) * gj / G;
      math::Vector p =
          (face.centroid() + face.tangent_u() * px + face.tangent_w() * py)
              .normalized();

      hs::g_scan_metrics.lut_hits = 0;
      hs::g_scan_metrics.exact_hits = 0;
      SDF::DistanceResult res = SDF::distance_of(face, p);
      SDF::DistanceResult cached_res;
      face.distance_with_flags(p, cached_res, FLT_MAX, probe_flags);
      HS_EXPECT_EQ(std::memcmp(&res, &cached_res, sizeof(res)), 0);
      bool took_lut = hs::g_scan_metrics.lut_hits > 0;
      if (!took_lut && hs::g_scan_metrics.exact_hits == 0) {
        HS_EXPECT_GT(px * px + py * py, face.cull_radius_sq() * (1.0f - 1e-4f));
        continue;
      }

      const float expected =
          exact_plane_distance(std::span<const math::Vector>(verts, N_VERTS), p,
                               PreparedFaceTestAccess::linear_dist(face));

      if (took_lut) {
        ++lut_samples;
        if ((res.raw_dist < 0.0f) != (expected < 0.0f))
          ++sign_mismatches;
        float mag = std::abs(res.raw_dist);
        if (mag < min_lut_mag)
          min_lut_mag = mag;
        const float gx = PreparedFaceTestAccess::lut_ax(face) * px +
                         PreparedFaceTestAccess::lut_bx(face) * py +
                         PreparedFaceTestAccess::lut_cx(face);
        const float gy = PreparedFaceTestAccess::lut_ay(face) * px +
                         PreparedFaceTestAccess::lut_by(face) * py +
                         PreparedFaceTestAccess::lut_cy(face);
        if (gx >= 0 && gx <= grid_max && gy >= 0 && gy <= grid_max) {
          ++interior_samples;
          interior_error += std::abs(res.raw_dist - expected);
        }
        // Clamped probes may lie outside the canonical LUT box.
        HS_EXPECT_NEAR(res.raw_dist, expected, 3.0f * lut.safe_dist);
      } else {
        HS_EXPECT_NEAR(res.raw_dist, expected, 1e-4f);
      }
    }
  }
  HS_EXPECT_GT(lut_samples, 100);
  HS_EXPECT_GT(interior_samples, 100);
  if (interior_samples > 0)
    HS_EXPECT_LT(interior_error / interior_samples, 0.1f * lut.safe_dist);
  HS_EXPECT_EQ(sign_mismatches, 0);
  // The sign-purity guard keeps served magnitudes a cell diagonal from zero.
  if (lut_samples > 0) {
    const float plane_floor =
        std::max(lut.safe_dist,
                 static_cast<float>(PreparedFaceTestAccess::lut_q_safe(face)) *
                     PreparedFaceTestAccess::lut_dequant(face));
    const float floor_mag = PreparedFaceTestAccess::linear_dist(face)
                                ? plane_floor
                                : math::fast_atan2(plane_floor, 1.0f);
    HS_EXPECT_GE(min_lut_mag, floor_mag - 1e-5f);
  }
  lut_total += lut_samples;
}

/**
 * @brief Verifies the class-LUT path across identity, cyclic-offset + 3D
 *        rotation, and mirror-family bindings.
 */
inline void test_face_class_lut_matches_oracle() {
  int lut_samples = 0;
  check_face_class_lut(lut_samples, /*cyc=*/0, /*reflected=*/false, 0.0f);
  check_face_class_lut(lut_samples, /*cyc=*/5, /*reflected=*/false, 1.1f);
  check_face_class_lut(lut_samples, /*cyc=*/5, /*reflected=*/true, 0.7f);
  HS_EXPECT_GT(lut_samples, 300);
}

/** @brief Face handles reuse arena geometry while retaining exact leaf behavior. */
inline void test_face_handle_reuses_arena_storage() {
  constexpr int W = 288, H = 144;
  const math::Vector verts[] = {math::pixel_to_vector<W, H>(70.0f, 65.0f),
                                math::pixel_to_vector<W, H>(80.0f, 75.0f),
                                math::pixel_to_vector<W, H>(65.0f, 77.0f)};
  const uint16_t INDICES[] = {0, 1, 2};
  ScratchScope scope(scratch_arena_a);
  auto &storage = *scratch_arena_a.make_default_initialized<SDF::FaceStorage>();
  const size_t allocated = scratch_arena_a.get_offset();
  const SDF::PreparedFace *address = nullptr;
  static_assert(
      std::is_same_v<decltype(std::declval<const SDF::Face &>().prepared()),
                     const SDF::PreparedFace &>);
  for (int build = 0; build < 8; ++build) {
    SDF::Face face(verts, INDICES, storage, math::LatitudeGeometry(H), H,
                   nullptr, nullptr, SDF::BOUNDS_MARGIN);
    const SDF::Face copy = face;
    const auto &prepared = copy.prepared();
    if (address)
      HS_EXPECT_TRUE(address == &prepared);
    address = &prepared;
    HS_EXPECT_EQ(scratch_arena_a.get_offset(), allocated);
    HS_EXPECT_EQ(storage.generation, static_cast<uint32_t>(build + 1));
    const auto bounds = copy.get_vertical_bounds<H>();
    HS_EXPECT_EQ(bounds.y_min, PreparedFaceTestAccess::y_min(prepared));
    HS_EXPECT_EQ(bounds.y_max, PreparedFaceTestAccess::y_max(prepared));
    for (int y = 65; y <= 77; ++y) {
      const math::Vector point = math::pixel_to_vector<W, H>(72.0f, float(y));
      const auto got = SDF::distance_of(copy, point);
      const float expected = exact_plane_distance(
          verts, point, PreparedFaceTestAccess::linear_dist(prepared));
      HS_EXPECT_NEAR(got.dist, expected, 2e-5f);
      Scan::PreparedDistance<SDF::Face> probe(copy);
      SDF::DistanceResult cached;
      probe.template distance<true>(copy, point, cached);
      HS_EXPECT_EQ(cached.dist, got.dist);
    }
  }
}

} // namespace hs_test::sdf_tests
