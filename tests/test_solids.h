/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Unit tests for the Solids registry, generators and recipe tables.
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <numbers>
#include <vector>
#include "core/mesh/mesh.h"
#include "core/mesh/recipe.h"
#include "core/mesh/solids.h"
#include "tests/mesh_test_util.h"
#include "tests/test_fixture.h"
#include "tests/vec_test_util.h"
#include "tests/test_harness.h"

namespace solid_table_fixtures {
/** @brief Fixture with same-direction uses of shared edges. */
struct FlippedWinding : Solids::Tetrahedron {
  static constexpr auto faces = [] {
    auto result = Solids::Tetrahedron::faces;
    const int first = result[0];
    result[0] = result[1];
    result[1] = first;
    return result;
  }();
};
/** @brief Fixture with edges lacking a second incident face. */
struct OpenEdges : Solids::Tetrahedron {
  static constexpr auto vertices = [] {
    std::array<math::Vector, 5> result{};
    for (size_t i = 0; i < Solids::Tetrahedron::vertices.size(); ++i)
      result[i] = Solids::Tetrahedron::vertices[i];
    result[4] = result[0];
    return result;
  }();
  static constexpr std::array<uint8_t, 3> face_counts{4, 4, 4};
  static constexpr std::array<int, 12> faces{0, 1, 2, 3, 0, 2,
                                             4, 1, 0, 3, 4, 2};
};
/** @brief Fixture with an unused vertex that violates Euler characteristic. */
struct EulerViolation : Solids::Tetrahedron {
  static constexpr auto vertices = [] {
    std::array<math::Vector, 5> result{};
    for (size_t i = 0; i < Solids::Tetrahedron::vertices.size(); ++i)
      result[i] = Solids::Tetrahedron::vertices[i];
    result[4] = result[0];
    return result;
  }();
};
/** @brief Fixture with a vertex outside the unit sphere surface. */
struct OffSphere : Solids::Tetrahedron {
  static constexpr auto vertices = [] {
    auto result = Solids::Tetrahedron::vertices;
    result[0] = math::Vector(0.0f, 0.0f, 0.0f);
    return result;
  }();
};
/** @brief Fixture with a face index past the vertex table. */
struct OutOfRange : Solids::Tetrahedron {
  static constexpr auto faces = [] {
    auto result = Solids::Tetrahedron::faces;
    result[0] = static_cast<int>(Solids::Tetrahedron::vertices.size());
    return result;
  }();
};
static_assert(!Solids::solid_tables_consistent<FlippedWinding>());
static_assert(!Solids::solid_tables_consistent<OpenEdges>());
static_assert(!Solids::solid_tables_consistent<EulerViolation>());
static_assert(!Solids::solid_tables_consistent<OffSphere>());
static_assert(!Solids::solid_tables_consistent<OutOfRange>());
} // namespace solid_table_fixtures

namespace hs_test {
namespace solids_tests {
/** @brief First Islamic registry offset after the simple and Catalan entries. */
inline size_t islamic_base() {
  return Solids::Collections::get_simple_solids().size() +
         Solids::Collections::get_catalan_solids().size();
}

// Two scratch arenas (reset per solid) plus two geometry arenas.
inline uint8_t solids_geom_a[4 * 1024 * 1024];
inline uint8_t solids_geom_b[4 * 1024 * 1024];
inline uint8_t solids_scratch_a[4 * 1024 * 1024];
inline uint8_t solids_scratch_b[4 * 1024 * 1024];

// ---------------------------------------------------------------------------
// Structural invariants.
// ---------------------------------------------------------------------------

/**
 * @brief Structural validity bundle applied to every registered solid.
 * @param m Mesh to validate.
 * @details Asserts non-empty, consistent face_counts/faces, in-range face
 *          indices, and finite unit-sphere vertices within 1e-3.
 */
inline void check_basic(const PolyMesh &m) {
  check_nonempty(m);
  check_face_counts_consistent(m);
  check_indices_in_range(m);
  check_all_unit_vertices(m, 1e-3f);
}

/**
 * @brief Builds a registry entry by index, finalizing into the supplied
 *        geometry arena.
 * @param index Registry entry index to build.
 * @param geom Geometry arena that holds the finalized mesh.
 * @return The finalized PolyMesh for the entry.
 * @details Resets the scratch arenas on each call.
 */
inline PolyMesh build_index(size_t index, Arena &geom) {
  Arena a(solids_scratch_a, sizeof(solids_scratch_a));
  Arena b(solids_scratch_b, sizeof(solids_scratch_b));
  return Solids::finalize_solid(Solids::get_entry(index).generate(a, b), geom);
}

// ---------------------------------------------------------------------------
// Registry integrity: spherical families (Platonic, Archimedean, Catalan).
// ---------------------------------------------------------------------------

/**
 * @brief Verifies every simple (Platonic/Archimedean) entry builds to a valid
 *        mesh whose vertices sit on the unit sphere within 1e-3.
 */
inline void test_simple_registry_solids_are_spherical_and_valid() {
  for (size_t i = 0; i < Solids::Collections::get_simple_solids().size(); ++i) {
    Arena geom(solids_geom_a, sizeof(solids_geom_a));
    PolyMesh m = build_index(i, geom);
    check_basic(m);
  }
}

/**
 * @brief Verifies every Catalan entry builds to a valid mesh whose vertices sit
 *        on the unit sphere within 1e-3.
 * @details Catalan indices follow the simple-solid block in the registry.
 */
inline void test_catalan_registry_solids_are_spherical_and_valid() {
  const size_t base = Solids::Collections::get_simple_solids().size();
  for (size_t k = 0; k < Solids::Collections::get_catalan_solids().size();
       ++k) {
    Arena geom(solids_geom_a, sizeof(solids_geom_a));
    PolyMesh m = build_index(base + k, geom);
    check_basic(m);
  }
}

// ---------------------------------------------------------------------------
// Registry integrity: Islamic patterns, structural checks.
// ---------------------------------------------------------------------------

/**
 * @brief Verifies every Islamic-pattern entry builds a structurally valid mesh
 *        with unit-sphere vertices.
 * @details Islamic indices follow the simple + Catalan blocks in the registry.
 */
inline void test_islamic_registry_solids_are_valid() {
  const size_t base = islamic_base();
  for (size_t k = 0; k < Solids::Collections::get_islamic_solids().size();
       ++k) {
    Arena geom(solids_geom_a, sizeof(solids_geom_a));
    PolyMesh m = build_index(base + k, geom);
    check_basic(m);
  }
}

/**
 * @brief Verifies Islamic-pattern solids satisfy the longest-to-median
 *        geodesic edge bound (check_no_sliver_edges).
 * @details A hankin contact angle near a resonance slings star points far
 *          from their corners, producing sliver faces.
 */
inline void test_islamic_solids_have_no_sliver_edges() {
  const size_t base = islamic_base();
  for (size_t k = 0; k < Solids::Collections::get_islamic_solids().size();
       ++k) {
    Arena geom(solids_geom_a, sizeof(solids_geom_a));
    PolyMesh m = build_index(base + k, geom);
    check_no_sliver_edges(m);
  }
}

// ---------------------------------------------------------------------------
// Topology-hash rounding margin. hash_face_geometry quantises interior angles
// to whole degrees under -ffast-math on device, so an angle near X.5 can round
// differently on host and device.
// ---------------------------------------------------------------------------

// Degrees from an X.5 boundary: above the float classifier's error, which the
// sweep pins below it, with headroom for device and WASM libm drift.
inline constexpr float TOPOLOGY_ANGLE_MARGIN_DEG = 5e-4f;

/**
 * @brief classifier_angle_deg evaluated in double from the same float vertices.
 * @param m Mesh owning the vertices.
 * @param idx Start of the face's index run.
 * @param count Sides in the face.
 * @param k Corner to measure.
 * @return The same expression in double.
 * @details Rounding-uncertainty oracle for the margin floor.
 */
inline double classifier_angle_deg_ref(const PolyMesh &m, const uint16_t *idx,
                                       int count, int k) {
  const int prev_k = k == 0 ? count - 1 : k - 1;
  const int next_k = k + 1 == count ? 0 : k + 1;
  const math::Vector &prev = m.vertices[idx[prev_k]];
  const math::Vector &curr = m.vertices[idx[k]];
  const math::Vector &next = m.vertices[idx[next_k]];
  const double e1x = (double)prev.x - curr.x;
  const double e1y = (double)prev.y - curr.y;
  const double e1z = (double)prev.z - curr.z;
  const double e2x = (double)next.x - curr.x;
  const double e2y = (double)next.y - curr.y;
  const double e2z = (double)next.z - curr.z;
  const double m1 = e1x * e1x + e1y * e1y + e1z * e1z;
  const double m2 = e2x * e2x + e2y * e2y + e2z * e2z;
  if (!(m1 > math::EPS_LEN_SQ && m2 > math::EPS_LEN_SQ))
    return 0.0;
  double d = (e1x * e2x + e1y * e2y + e1z * e2z) / std::sqrt(m1 * m2);
  d = d < -1.0 ? -1.0 : (d > 1.0 ? 1.0 : d);
  return std::acos(d) * 180.0 / std::numbers::pi;
}

/** @brief Corner count and worst classifier rounding error over a sweep. */
struct AngleMarginSweep {
  size_t measured = 0;            /**< Corners measured. */
  double worst_uncertainty = 0.0; /**< Largest float-vs-double gap, degrees. */
};

/**
 * @brief Expects every corner of a mesh to sit TOPOLOGY_ANGLE_MARGIN_DEG or
 *        more from an X.5 rounding boundary.
 * @param m Mesh whose faces are measured.
 * @param mesh Mesh label printed on failure.
 * @param sweep Accumulates the corner count and worst rounding error.
 */
inline void expect_angle_margins(const PolyMesh &m, const char *mesh,
                                 AngleMarginSweep &sweep) {
  const uint8_t *fc = m.get_face_counts_data();
  const uint16_t *faces = m.get_faces_data();
  const size_t f_value = m.get_face_counts_size();
  size_t off = 0;
  for (size_t f = 0; f < f_value; ++f) {
    const int count = fc[f];
    if (count < 3) {
      off += count;
      continue;
    }
    for (int k = 0; k < count; ++k) {
      const float deg = classifier_angle_deg(m, faces + off, count, k);
      const float margin = std::fabs(deg - std::floor(deg) - 0.5f);
      if (margin < TOPOLOGY_ANGLE_MARGIN_DEG)
        std::printf("  [angle margin] %s: face %zu corner %d angle %.6f deg "
                    "sits %.6f deg from an X.5 rounding boundary\n",
                    mesh, f, k, static_cast<double>(deg),
                    static_cast<double>(margin));
      HS_EXPECT_TRUE(margin >= TOPOLOGY_ANGLE_MARGIN_DEG);
      const double uncertainty =
          std::fabs(static_cast<double>(deg) -
                    classifier_angle_deg_ref(m, faces + off, count, k));
      if (uncertainty > sweep.worst_uncertainty)
        sweep.worst_uncertainty = uncertainty;
      ++sweep.measured;
    }
    off += count;
  }
}

/**
 * @brief Verifies no registered solid or authored or lowered recipe prefix has
 *        an interior angle within TOPOLOGY_ANGLE_MARGIN_DEG of a whole-degree
 *        rounding boundary, and that the floor still exceeds the expression's
 *        rounding uncertainty.
 */
inline void test_registry_angles_clear_rounding_boundary() {
  AngleMarginSweep sweep;
  size_t prefixes = 0;
  char label[160];
  for (size_t i = 0; i < Solids::NUM_ENTRIES; ++i) {
    const Solids::Entry &entry = Solids::get_entry(i);
    {
      Arena geom(solids_geom_a, sizeof(solids_geom_a));
      expect_angle_margins(build_index(i, geom), entry.name, sweep);
    }
    if (entry.recipe == nullptr)
      continue;
    const Solids::Recipe &recipe = *entry.recipe;
    for (size_t k = 1; k < recipe.count; ++k) {
      Arena a(solids_scratch_a, sizeof(solids_scratch_a));
      Arena b(solids_scratch_b, sizeof(solids_scratch_b));
      const PolyMesh prefix = Solids::replay_steps(
          recipe.seed, recipe.steps, k, Solids::StepSet::ALLOW_COMPOSITE, a, b);
      std::snprintf(label, sizeof(label), "%s/authored-prefix-%zu", entry.name,
                    k);
      expect_angle_margins(prefix, label, sweep);
      ++prefixes;
    }
    std::vector<Solids::OpStep> lowered(Solids::lowered_step_count(recipe));
    const size_t n =
        Solids::expand_to_primitives(recipe, lowered.data(), lowered.size());
    for (size_t k = 1; k < n; ++k) {
      Arena a(solids_scratch_a, sizeof(solids_scratch_a));
      Arena b(solids_scratch_b, sizeof(solids_scratch_b));
      const PolyMesh prefix =
          Solids::build_steps(recipe.seed, lowered.data(), k, a, b);
      std::snprintf(label, sizeof(label), "%s/lowered-prefix-%zu", entry.name,
                    k);
      expect_angle_margins(prefix, label, sweep);
      ++prefixes;
    }
  }
  if (sweep.worst_uncertainty >= TOPOLOGY_ANGLE_MARGIN_DEG)
    std::printf("  [angle margin] rounding uncertainty %.6g deg has reached "
                "the %.6g deg margin floor; the sweep no longer proves "
                "anything\n",
                sweep.worst_uncertainty,
                static_cast<double>(TOPOLOGY_ANGLE_MARGIN_DEG));
  HS_EXPECT_TRUE(sweep.worst_uncertainty < TOPOLOGY_ANGLE_MARGIN_DEG);
  // Guards against a vacuous pass on an empty or all-degenerate sweep.
  HS_EXPECT_TRUE(sweep.measured > 0);
  HS_EXPECT_GT(prefixes, (size_t)0);
}

/**
 * @brief Verifies get_entry() lays out the simple, then Catalan, then Islamic
 *        registries in global-index order.
 */
inline void test_registry_global_index_layout() {
  const std::span<const Solids::Entry> blocks[] = {
      Solids::Collections::get_simple_solids(),
      Solids::Collections::get_catalan_solids(),
      Solids::Collections::get_islamic_solids()};
  size_t base = 0;
  for (std::span<const Solids::Entry> block : blocks) {
    for (size_t k = 0; k < block.size(); ++k)
      HS_EXPECT_TRUE(&Solids::get_entry(base + k) == &block[k]);
    base += block.size();
  }
}

// ---------------------------------------------------------------------------
// Euler characteristic V - E + F == 2 across the closed solid registries.
// ---------------------------------------------------------------------------

/**
 * @brief Builds the registry entry at `index`, derives its half-edge mesh, and
 *        asserts the Euler characteristic V - E + F == 2.
 * @param index Registry entry index to check.
 * @param expected_V,expected_E,expected_F Optional exact counts; -1 (the
 *        default) skips a given check.
 * @details Edges are counted as half_edges/2. Outward winding is asserted too.
 */
inline void check_euler_for_index(size_t index, int expected_V = -1,
                                  int expected_E = -1, int expected_F = -1) {
  Arena geom(solids_geom_a, sizeof(solids_geom_a));
  PolyMesh m = build_index(index, geom);
  conway_tests::check_consistent_winding(m);

  Arena he_arena(solids_geom_b, sizeof(solids_geom_b));
  HalfEdgeMesh he(he_arena, m);
  size_t unpaired = 0;
  for (const HalfEdge &edge : he.half_edges)
    unpaired += edge.pair == HE_NONE;
  HS_EXPECT_EQ(unpaired, size_t(0));

  int v = static_cast<int>(m.vertices.size());
  int e = static_cast<int>(he.half_edges.size()) / 2;
  int f = static_cast<int>(he.faces.size());
  HS_EXPECT_EQ(v - e + f, 2);

  if (expected_V >= 0)
    HS_EXPECT_EQ(v, expected_V);
  if (expected_E >= 0)
    HS_EXPECT_EQ(e, expected_E);
  if (expected_F >= 0)
    HS_EXPECT_EQ(f, expected_F);
}

/**
 * @brief Verifies the Euler characteristic and the exact (V, E, F) counts for
 *        each Platonic solid (closed manifolds).
 */
inline void test_euler_platonic_solids() {
  // simple_registry indices 0-4 are the Platonic solids, in this fixed order.
  struct Counts {
    int v, e, f;
  };
  static constexpr Counts PLATONIC[] = {
      {4, 6, 4},    // tetrahedron
      {8, 12, 6},   // cube
      {6, 12, 8},   // octahedron
      {20, 30, 12}, // dodecahedron
      {12, 30, 20}, // icosahedron
  };
  const auto platonic = Solids::Collections::get_platonic_solids();
  HS_EXPECT_SIZE_OR_RETURN(platonic, std::size(PLATONIC));
  for (size_t i = 0; i < platonic.size(); ++i)
    check_euler_for_index(i, PLATONIC[i].v, PLATONIC[i].e, PLATONIC[i].f);
}

/**
 * @brief Verifies Archimedean and Catalan entries have paired edges and V-E+F==2.
 */
inline void test_euler_archimedean_catalan_solids() {
  const size_t archimedean_base =
      Solids::Collections::get_platonic_solids().size();
  for (size_t k = 0; k < Solids::Collections::get_archimedean_solids().size();
       ++k)
    check_euler_for_index(archimedean_base + k);

  const size_t catalan_base = Solids::Collections::get_simple_solids().size();
  for (size_t k = 0; k < Solids::Collections::get_catalan_solids().size(); ++k)
    check_euler_for_index(catalan_base + k);
}

/**
 * @brief Verifies every Islamic-pattern entry has paired edges and V-E+F==2.
 */
inline void test_islamic_registry_solids_are_closed() {
  const size_t base = islamic_base();
  for (size_t k = 0; k < Solids::Collections::get_islamic_solids().size(); ++k)
    check_euler_for_index(base + k);
}

// ---------------------------------------------------------------------------
// Name and index lookups.
// ---------------------------------------------------------------------------

/**
 * @brief Verifies get_by_name("octahedron") returns that specific solid.
 */
inline void test_get_by_name_known_returns_that_solid() {
  Arena geom(solids_geom_a, sizeof(solids_geom_a));
  Arena a(solids_scratch_a, sizeof(solids_scratch_a));
  Arena b(solids_scratch_b, sizeof(solids_scratch_b));
  PolyMesh m = Solids::get_by_name(geom, a, b, "octahedron");
  check_basic(m);
  HS_EXPECT_EQ(m.vertices.size(), (size_t)6);
  HS_EXPECT_EQ(m.face_counts.size(), (size_t)8);
}

/**
 * @brief Verifies registry names are globally unique and index/name lookups
 *        agree.
 * @details find_entry(get_entry(i).name) must resolve back to entry i.
 */
inline void test_registry_names_unique_and_roundtrip() {
  for (int i = 0; i < Solids::NUM_ENTRIES; ++i) {
    const Solids::Entry &ei = Solids::get_entry(i);
    HS_EXPECT_TRUE(ei.name != nullptr);
    HS_EXPECT_TRUE(Solids::find_entry(ei.name) == &ei);
    for (int j = i + 1; j < Solids::NUM_ENTRIES; ++j) {
      HS_EXPECT_TRUE(std::string_view(ei.name) !=
                     std::string_view(Solids::get_entry(j).name));
    }
  }
}

// ---------------------------------------------------------------------------
// Determinism: building the same entry twice yields identical geometry.
// ---------------------------------------------------------------------------

/**
 * @brief Builds the entry at `index` twice into separate arenas and asserts the
 *        two meshes are bitwise identical.
 * @param index Registry entry index to build twice.
 */
inline void check_determinism_for_index(size_t index) {
  Arena geom1(solids_geom_a, sizeof(solids_geom_a));
  PolyMesh m1 = build_index(index, geom1);

  Arena geom2(solids_geom_b, sizeof(solids_geom_b));
  PolyMesh m2 = build_index(index, geom2);

  check_bitwise_equal_meshes(m1, m2);
}

/**
 * @brief Verifies determinism on a hardcoded solid (the cube).
 */
inline void test_determinism_hardcoded_platonic() {
  const auto *entry = Solids::find_entry("cube");
  HS_EXPECT_TRUE(entry != nullptr);
  if (!entry)
    return;
  check_determinism_for_index(
      static_cast<size_t>(entry - Solids::simple_registry));
}

/**
 * @brief Verifies determinism through a Conway op pipeline (cube -> ambo).
 */
inline void test_determinism_archimedean_with_conway_ops() {
  const auto *entry = Solids::find_entry("cuboctahedron");
  HS_EXPECT_TRUE(entry != nullptr);
  if (!entry)
    return;
  check_determinism_for_index(
      static_cast<size_t>(entry - Solids::simple_registry));
}

/**
 * @brief Verifies determinism across the whole Islamic-pattern family.
 */
inline void test_determinism_complex_islamic() {
  const size_t base = islamic_base();
  for (size_t k = 0; k < Solids::Collections::get_islamic_solids().size(); ++k)
    check_determinism_for_index(base + k);
}

/**
 * @brief Verifies a chain leaves only its seed and its result resident.
 * @details An even-length chain lands its result in `b`, so `a` ends back at
 *          the offset it held when the chain started.
 */
inline void test_solid_builder_reclaims_intermediates() {
  Arena a(solids_scratch_a, sizeof(solids_scratch_a));
  Arena b(solids_scratch_b, sizeof(solids_scratch_b));
  PolyMesh seed = Solids::Platonic::tetrahedron(a, b);
  const size_t a_mark = a.get_offset();
  const size_t b_mark = b.get_offset();

  PolyMesh out = Solids::SolidBuilder(std::move(seed), a, b)
                     .truncate(0.25f)
                     .ambo()
                     .kis()
                     .dual()
                     .ambo()
                     .kis()
                     .build();

  check_nonempty(out);
  check_face_counts_consistent(out);
  check_indices_in_range(out);
  check_all_unit_vertices(out, 1e-4f);

  HS_EXPECT_EQ(a.get_offset(), a_mark);
  HS_EXPECT_GT(b.get_offset(), b_mark);
}

// ---------------------------------------------------------------------------
// Recipe tables and lowered replay.
// ---------------------------------------------------------------------------

/** Single-step META recipe step. */
constexpr Solids::OpStep META_STEP = {Solids::Op::META};

/** Lowered-step buffer capacity: longest registry or one-composite chain. */
constexpr size_t MAX_LOWERED_STEPS =
    std::max(Solids::max_lowered_step_count(Solids::islamic_registry),
             Solids::lowered_step_count(Solids::Recipe{0, &META_STEP, 1}));

inline void check_lowered_replay(const Solids::Recipe &recipe);

/**
 * @brief Verifies lowered replay (expand_to_primitives + build_steps) matches
 *        authored replay (build_recipe) bitwise for every non-null recipe.
 */
inline void test_recipe_lowered_replay_matches_authored() {
  for (std::span<const Solids::Entry> reg : Solids::all_registries()) {
    for (const Solids::Entry &e : reg) {
      if (!e.recipe)
        continue;
      check_lowered_replay(*e.recipe);
    }
  }
}

/**
 * @brief Verifies expand_to_primitives is a pass-through on two hankin/ambo
 *        registry recipes, whose chains contain no composites.
 */
inline void test_shipping_recipe_lowering_is_identity() {
  const Solids::Entry *entries[] = {
      Solids::find_entry("dodecahedron_hk62_ambo_hk62"),
      Solids::find_entry("octahedron_hk17_ambo_hk73")};
  for (const Solids::Entry *e : entries) {
    HS_EXPECT_TRUE(e != nullptr && e->recipe != nullptr);
    if (!e || !e->recipe)
      continue;
    Solids::OpStep lowered[MAX_LOWERED_STEPS];
    size_t n =
        Solids::expand_to_primitives(*e->recipe, lowered, MAX_LOWERED_STEPS);
    HS_EXPECT_EQ(n, (size_t)e->recipe->count);
    if (n != e->recipe->count)
      continue;
    for (size_t i = 0; i < n; ++i) {
      HS_EXPECT_EQ(lowered[i].op, e->recipe->steps[i].op);
      HS_EXPECT_EQ(lowered[i].param, e->recipe->steps[i].param);
      HS_EXPECT_EQ(lowered[i].twist, e->recipe->steps[i].twist);
    }
  }
}

/**
 * @brief Asserts lowered replay equals authored recipe replay bitwise.
 * @param recipe Recipe to replay.
 */
inline void check_lowered_replay(const Solids::Recipe &recipe) {
  Solids::OpStep lowered[MAX_LOWERED_STEPS];
  size_t n = Solids::expand_to_primitives(recipe, lowered, MAX_LOWERED_STEPS);
  HS_EXPECT_EQ(n, Solids::lowered_step_count(recipe));
  Arena geom1(solids_geom_a, sizeof(solids_geom_a));
  PolyMesh authored;
  {
    Arena a(solids_scratch_a, sizeof(solids_scratch_a));
    Arena b(solids_scratch_b, sizeof(solids_scratch_b));
    authored =
        Solids::finalize_solid(Solids::build_recipe(recipe, a, b), geom1);
  }
  Arena geom2(solids_geom_b, sizeof(solids_geom_b));
  PolyMesh low;
  {
    Arena a(solids_scratch_a, sizeof(solids_scratch_a));
    Arena b(solids_scratch_b, sizeof(solids_scratch_b));
    low = Solids::finalize_solid(
        Solids::build_steps(recipe.seed, lowered, n, a, b), geom2);
  }
  check_bitwise_equal_meshes(authored, low);
}

/** @brief Checks an authored composite operation against its lowered replay. */
inline void check_composite_lowering(const Solids::OpStep &step) {
  const Solids::Recipe recipe = {0, &step, 1};
  check_lowered_replay(recipe);
}

/**
 * @brief Pins every composite decomposition (gyro/meta/needle/zip/bevel),
 *        including bevel(0.5) lowering its truncate half to ambo.
 */
inline void test_composite_lowering_matches_composites() {
  check_composite_lowering({Solids::Op::GYRO});
  check_composite_lowering({Solids::Op::META});
  check_composite_lowering({Solids::Op::NEEDLE});
  check_composite_lowering({Solids::Op::ZIP});
  check_composite_lowering({Solids::Op::BEVEL, 0.2f});
  check_composite_lowering({Solids::Op::BEVEL, 0.5f});

  // bevel(0.5)'s lowered form is exactly ambo, ambo (truncate's ambo
  // short-circuit is not a legal leg target).
  const Solids::OpStep BEVEL_HALF = {Solids::Op::BEVEL, 0.5f};
  const Solids::Recipe recipe = {0, &BEVEL_HALF, 1};
  Solids::OpStep lowered[MAX_LOWERED_STEPS];
  size_t n = Solids::expand_to_primitives(recipe, lowered, MAX_LOWERED_STEPS);
  HS_EXPECT_EQ(n, (size_t)2);
  if (n == 2) {
    HS_EXPECT_EQ(lowered[0].op, Solids::Op::AMBO);
    HS_EXPECT_EQ(lowered[1].op, Solids::Op::AMBO);
  }
}

// ---------------------------------------------------------------------------
// Morph feasibility.
// ---------------------------------------------------------------------------

/**
 * @brief Verifies every islamic_registry entry is morph-feasible: it carries a
 *        non-null recipe whose every lowered primitive step satisfies
 *        is_morphable_step.
 */
inline void test_islamic_recipes_are_morph_feasible() {
  size_t checked = 0;
  for (const Solids::Entry &e : Solids::islamic_registry) {
    if (e.recipe == nullptr) {
      std::printf("  [morph feasibility] %s: no recipe\n", e.name);
      HS_EXPECT_TRUE(e.recipe != nullptr);
      continue;
    }
    Solids::OpStep lowered[MAX_LOWERED_STEPS];
    size_t n =
        Solids::expand_to_primitives(*e.recipe, lowered, MAX_LOWERED_STEPS);
    HS_EXPECT_EQ(n, Solids::lowered_step_count(*e.recipe));
    for (size_t i = 0; i < n; ++i) {
      if (!Solids::is_morphable_step(lowered[i]))
        std::printf("  [morph feasibility] %s: lowered step %zu "
                    "(op=%d param=%g) is not morphable\n",
                    e.name, i, static_cast<int>(lowered[i].op),
                    static_cast<double>(lowered[i].param));
      HS_EXPECT_TRUE(Solids::is_morphable_step(lowered[i]));
    }
    ++checked;
  }
  // Guards against a vacuous pass: every Islamic entry must have been checked.
  HS_EXPECT_EQ(checked, Solids::Collections::get_islamic_solids().size());
}

/** @brief Checks vertex directions, rotations and spacing for an octahedron. */
inline void test_build_vertex_directions() {
  Arena geom(solids_geom_a, sizeof(solids_geom_a));
  Arena scratch(solids_scratch_a, sizeof(solids_scratch_a));
  math::Vector points[6];
  math::Quaternion rotations[6];
  float spacing[6];
  const auto *entry = Solids::find_entry("octahedron");
  HS_EXPECT_TRUE(entry != nullptr);
  if (!entry)
    return;
  const int count = Solids::build_vertex_directions(geom, scratch, *entry, 6,
                                                    points, rotations, spacing);
  HS_EXPECT_EQ(count, 6);
  for (int i = 0; i < count; ++i) {
    HS_EXPECT_NEAR(points[i].length(), 1.0f, 1e-6f);
    HS_EXPECT_VEC(math::rotate(math::Y_AXIS, rotations[i]), points[i], 1e-5f);
    HS_EXPECT_NEAR(spacing[i], math::PI_F * 0.5f, 1e-6f);
  }
}

/**
 * @brief Runs all solids tests.
 * @return The module's failure count.
 */
inline int run_solids_tests() {
  hs_test::ModuleFixture fixture("solids");

  HS_RUN(test_build_vertex_directions);
  HS_RUN(test_registry_global_index_layout);

  HS_RUN(test_simple_registry_solids_are_spherical_and_valid);
  HS_RUN(test_catalan_registry_solids_are_spherical_and_valid);
  HS_RUN(test_islamic_registry_solids_are_valid);
  HS_RUN(test_islamic_solids_have_no_sliver_edges);
  HS_RUN(test_registry_angles_clear_rounding_boundary);

  HS_RUN(test_euler_platonic_solids);
  HS_RUN(test_euler_archimedean_catalan_solids);
  HS_RUN(test_islamic_registry_solids_are_closed);

  HS_RUN(test_get_by_name_known_returns_that_solid);
  HS_RUN(test_registry_names_unique_and_roundtrip);

  HS_RUN(test_determinism_hardcoded_platonic);
  HS_RUN(test_determinism_archimedean_with_conway_ops);
  HS_RUN(test_determinism_complex_islamic);

  HS_RUN(test_recipe_lowered_replay_matches_authored);
  HS_RUN(test_shipping_recipe_lowering_is_identity);
  HS_RUN(test_composite_lowering_matches_composites);
  HS_RUN(test_islamic_recipes_are_morph_feasible);

  HS_RUN(test_solid_builder_reclaims_intermediates);

  return fixture.result();
}

} // namespace solids_tests
} // namespace hs_test
