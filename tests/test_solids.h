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

namespace hs_test {
namespace solids_tests {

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

/** @brief First Islamic registry offset after the simple and Catalan entries. */
inline size_t islamic_base() {
  return Solids::Collections::get_simple_solids().size() +
         Solids::Collections::get_catalan_solids().size();
}

/// First geometry arena.
inline uint8_t solids_geom_a[4 * 1024 * 1024];
/// Second geometry arena for independent mesh comparisons.
inline uint8_t solids_geom_b[4 * 1024 * 1024];
/// First scratch arena, reset per solid.
inline uint8_t solids_scratch_a[4 * 1024 * 1024];
/// Second scratch arena, reset per solid.
inline uint8_t solids_scratch_b[4 * 1024 * 1024];

// ---------------------------------------------------------------------------
// Structural invariants.
// ---------------------------------------------------------------------------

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

/**
 * @brief Computes the corner angle by arccosine in double precision from the
 *        mesh's float vertices.
 * @param m Mesh owning the vertices.
 * @param idx Start of the face's index run.
 * @param count Sides in the face.
 * @param k Corner to measure.
 * @return Unsigned corner angle in degrees, or zero for a degenerate edge.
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

/**
 * @brief Checks corner angle accuracy against a double-precision reference.
 * @param m Mesh whose faces are measured.
 * @param mesh Mesh label printed on failure.
 * @param measured Running count of corners measured.
 */
inline void expect_accurate_angles(const PolyMesh &m, const char *mesh,
                                   size_t &measured) {
  const uint8_t *fc = m.get_face_counts_data();
  const uint16_t *faces = m.get_faces_data();
  const size_t num_faces = m.get_face_counts_size();
  size_t off = 0;
  for (size_t f = 0; f < num_faces; ++f) {
    const int count = fc[f];
    if (count < 3) {
      off += count;
      continue;
    }
    for (int k = 0; k < count; ++k) {
      const double deg = classifier_angle_deg(m, faces + off, count, k);
      const double ref_deg = classifier_angle_deg_ref(m, faces + off, count, k);
      constexpr double MAX_ERROR_DEG = 0.001;
      const bool agrees = std::fabs(deg - ref_deg) <= MAX_ERROR_DEG;
      if (!agrees)
        std::printf("  [corner angle] %s: face %zu corner %d angles %.9f and "
                    "%.9f deg exceed the accuracy tolerance\n",
                    mesh, f, k, deg, ref_deg);
      HS_EXPECT_TRUE(agrees);
      ++measured;
    }
    off += count;
  }
}

/**
 * @brief Checks corner angle accuracy for registered solids and recipe prefixes.
 */
inline void test_registry_corner_angles_match_reference() {
  size_t measured = 0;
  size_t prefixes = 0;
  char label[160];
  for (size_t i = 0; i < Solids::NUM_ENTRIES; ++i) {
    const Solids::Entry &entry = Solids::get_entry(i);
    {
      Arena geom(solids_geom_a, sizeof(solids_geom_a));
      expect_accurate_angles(build_index(i, geom), entry.name, measured);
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
      expect_accurate_angles(prefix, label, measured);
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
      expect_accurate_angles(prefix, label, measured);
      ++prefixes;
    }
  }
  HS_EXPECT_TRUE(measured > 0);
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
 * @brief Checks paired half-edges and the Euler characteristic.
 * @param m Registry mesh.
 * @param expected_V,expected_E,expected_F Optional exact vertex, edge and face counts.
 */
inline void check_euler(const PolyMesh &m, int expected_V = -1,
                        int expected_E = -1, int expected_F = -1) {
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
  for (size_t i = 0; i < platonic.size(); ++i) {
    HS_CONTEXT(platonic[i].name);
    Arena geom(solids_geom_a, sizeof(solids_geom_a));
    check_euler(build_index(i, geom), PLATONIC[i].v, PLATONIC[i].e,
                PLATONIC[i].f);
  }
}

/** @brief Catalan faces and vertices are dual to their Archimedean counterparts. */
inline void test_catalan_duality() {
  const auto catalan = Solids::Collections::get_catalan_solids();
  const auto archimedean = Solids::Collections::get_archimedean_solids();
  HS_EXPECT_SIZE_OR_RETURN(catalan, archimedean.size());
  for (size_t i = 0; i < catalan.size(); ++i) {
    HS_CONTEXT(catalan[i].name);
    Arena a(solids_geom_a, sizeof(solids_geom_a));
    Arena b(solids_geom_b, sizeof(solids_geom_b));
    Arena scratch_a(solids_scratch_a, sizeof(solids_scratch_a));
    Arena scratch_b(solids_scratch_b, sizeof(solids_scratch_b));
    const PolyMesh dual = catalan[i].generate(a, scratch_a);
    const PolyMesh primal = archimedean[i].generate(b, scratch_b);
    HS_EXPECT_EQ(conway_tests::face_type_histogram(dual),
                 conway_tests::vertex_degree_histogram(primal));
    HS_EXPECT_EQ(conway_tests::vertex_degree_histogram(dual),
                 conway_tests::face_type_histogram(primal));
  }
}

/** @brief Registry meshes are closed and spherical, with bounded Islamic edge ratios. */
inline void test_registry_mesh_invariants() {
  const size_t first_islamic = islamic_base();
  for (size_t i = 0; i < Solids::NUM_ENTRIES; ++i) {
    HS_CONTEXT(Solids::get_entry(i).name);
    Arena geom(solids_geom_a, sizeof(solids_geom_a));
    const PolyMesh m = build_index(i, geom);
    conway_tests::check_basic_invariants(m);
    check_euler(m);
    if (i >= first_islamic)
      check_no_sliver_edges(m);
  }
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
  conway_tests::check_basic_invariants(m);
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
 * @brief Checks that the entry's mesh is bitwise identical with different
 *        scratch contents.
 * @param index Registry entry index to build twice.
 */
inline void check_determinism_for_index(size_t index) {
  std::memset(solids_scratch_a, 0xa5, sizeof(solids_scratch_a));
  std::memset(solids_scratch_b, 0xa5, sizeof(solids_scratch_b));
  Arena geom1(solids_geom_a, sizeof(solids_geom_a));
  PolyMesh m1 = build_index(index, geom1);

  std::memset(solids_scratch_a, 0x5a, sizeof(solids_scratch_a));
  std::memset(solids_scratch_b, 0x5a, sizeof(solids_scratch_b));
  Arena geom2(solids_geom_b, sizeof(solids_geom_b));
  PolyMesh m2 = build_index(index, geom2);

  check_bitwise_equal_meshes(m1, m2);
}

/** @brief Verifies determinism across every registry entry. */
inline void test_determinism_registry() {
  for (int i = 0; i < Solids::NUM_ENTRIES; ++i) {
    HS_CONTEXT(Solids::get_entry(i).name);
    check_determinism_for_index(i);
  }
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

/** Lowered-step buffer capacity: longest registered recipe or one-composite chain. */
constexpr size_t MAX_LOWERED_STEPS = [] {
  size_t longest = Solids::lowered_step_count(Solids::Recipe{0, &META_STEP, 1});
  for (auto registry : Solids::all_registries())
    for (const auto &entry : registry)
      if (entry.recipe)
        longest = std::max(longest, Solids::lowered_step_count(*entry.recipe));
  return longest;
}();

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

/**
 * @brief Verifies lowered replay (expand_to_primitives + build_steps) matches
 *        authored replay (build_recipe) bitwise for every non-null recipe.
 */
inline void test_recipe_lowered_replay_matches_authored() {
  for (std::span<const Solids::Entry> reg : Solids::all_registries()) {
    for (const Solids::Entry &e : reg) {
      if (!e.recipe)
        continue;
      HS_CONTEXT(e.name);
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

/** @brief Each Islamic recipe lowers to morphable primitive steps. */
inline void test_islamic_recipes_are_morph_feasible() {
  for (const Solids::Entry &e : Solids::islamic_registry) {
    Solids::OpStep lowered[MAX_LOWERED_STEPS];
    size_t n =
        Solids::expand_to_primitives(*e.recipe, lowered, MAX_LOWERED_STEPS);
    HS_EXPECT_EQ(n, Solids::lowered_step_count(*e.recipe));
    HS_EXPECT_GT(n, 0u);
    for (size_t i = 0; i < n; ++i) {
      if (!Solids::is_morphable_step(lowered[i]))
        std::printf("  [morph feasibility] %s: lowered step %zu "
                    "(op=%s param=%g) is not morphable\n",
                    e.name, i, Solids::op_name(lowered[i].op),
                    static_cast<double>(lowered[i].param));
      HS_EXPECT_TRUE(Solids::is_morphable_step(lowered[i]));
    }
  }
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

/** @brief Checks per-vertex spacing against an angular nearest-neighbor scan.
 * @param entry Solid with nonuniform vertex spacing. */
inline void check_nonuniform_spacing(const Solids::Entry &entry) {
  Arena geom(solids_geom_a, sizeof(solids_geom_a));
  Arena scratch(solids_scratch_a, sizeof(solids_scratch_a));
  constexpr int CAPACITY = 32;
  math::Vector points[CAPACITY];
  math::Quaternion rotations[CAPACITY];
  float spacing[CAPACITY];
  const int count = Solids::build_vertex_directions(
      geom, scratch, entry, CAPACITY, points, rotations, spacing);
  HS_EXPECT_EQ(count, 26);
  float smallest = math::PI_F, largest = 0.0f;
  for (int i = 0; i < count; ++i) {
    float nearest = math::PI_F;
    for (int j = 0; j < count; ++j) {
      if (j == i)
        continue;
      const float angle = std::atan2(math::cross(points[i], points[j]).length(),
                                     math::dot(points[i], points[j]));
      nearest = std::min(nearest, angle);
    }
    HS_EXPECT_NEAR(spacing[i], nearest, 1e-6f);
    smallest = std::min(smallest, spacing[i]);
    largest = std::max(largest, spacing[i]);
  }
  HS_EXPECT_GT(largest - smallest, 1e-6f);
}

/** @brief Local gaps on a disdyakis dodecahedron hold in both vertex orders. */
inline void test_vertex_directions_nonuniform_spacing() {
  constexpr size_t INDEX =
      static_cast<size_t>(Solids::BaseMesh::DISDYAKIS_DODECAHEDRON);
  const auto &entry = Solids::get_entry(INDEX);
  check_nonuniform_spacing(entry);

  // Registry order has nonincreasing gaps.
  auto reversed = entry;
  reversed.generate = [](Arena &a, Arena &b) {
    PolyMesh mesh = Solids::get_entry(INDEX).generate(a, b);
    std::reverse(mesh.vertices.begin(), mesh.vertices.end());
    for (auto &index : mesh.faces)
      index = static_cast<uint16_t>(mesh.vertices.size() - 1 - index);
    return mesh;
  };
  check_nonuniform_spacing(reversed);
}

/**
 * @brief Runs all solids tests.
 * @return The module's failure count.
 */
inline int run_solids_tests() {
  hs_test::ModuleFixture fixture("solids");

  HS_RUN(test_build_vertex_directions);
  HS_RUN(test_vertex_directions_nonuniform_spacing);
  HS_RUN(test_registry_global_index_layout);

  HS_RUN(test_catalan_duality);
  HS_RUN(test_registry_mesh_invariants);
  HS_RUN(test_registry_corner_angles_match_reference);

  HS_RUN(test_euler_platonic_solids);

  HS_RUN(test_get_by_name_known_returns_that_solid);
  HS_RUN(test_registry_names_unique_and_roundtrip);

  HS_RUN(test_determinism_registry);

  HS_RUN(test_recipe_lowered_replay_matches_authored);
  HS_RUN(test_shipping_recipe_lowering_is_identity);
  HS_RUN(test_composite_lowering_matches_composites);
  HS_RUN(test_islamic_recipes_are_morph_feasible);

  HS_RUN(test_solid_builder_reclaims_intermediates);

  return fixture.result();
}

} // namespace solids_tests
} // namespace hs_test
