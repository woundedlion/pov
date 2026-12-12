/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Host unit tests for the WASM boundary predicates and mesh-operator
 * growth factors.
 */
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <cstring>
#include <vector>
#include <iterator>
#include "core/mesh/solids.h" // pulls in the MeshOps operators the probes call
#include "targets/wasm/mesh_op_bounds.h"
#include "targets/wasm/wasm_predicates.h"
#include "tests/mesh_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace wasm_predicates_tests {

/** @brief Checks exact conversion at unsigned and signed integer bounds. */
inline void test_exact_integer() {
  uint8_t small = 0;
  HS_EXPECT_TRUE(hs_wasm::exact_integer(255.0, small));
  HS_EXPECT_EQ(small, 255u);
  for (const double rejected :
       {-1.0, 256.0, 2.5, double(NAN), double(INFINITY)}) {
    HS_EXPECT_TRUE(!hs_wasm::exact_integer(rejected, small));
    HS_EXPECT_EQ(small, 255u);
  }

  int64_t wide = 0;
  HS_EXPECT_TRUE(hs_wasm::exact_integer(-0x1p63, wide));
  HS_EXPECT_EQ(wide, std::numeric_limits<int64_t>::min());
  HS_EXPECT_TRUE(!hs_wasm::exact_integer(0x1p63, wide));
  HS_EXPECT_TRUE(
      !hs_wasm::exact_integer(std::nextafter(-0x1p63, -INFINITY), wide));

  uint64_t unsigned_wide = 0;
  HS_EXPECT_TRUE(hs_wasm::exact_integer(0x1p63, unsigned_wide));
  HS_EXPECT_EQ(unsigned_wide, uint64_t{1} << 63);
  HS_EXPECT_TRUE(!hs_wasm::exact_integer(0x1p64, unsigned_wide));
}

/**
 * @brief Exercises the near-pole LOD aggressiveness clamp, NaN included.
 */
inline void test_pole_lod_clamp() {
  HS_EXPECT_EQ(hs_wasm::clamp_pole_lod_aggressiveness(-1.0f), 0.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_pole_lod_aggressiveness(1.5f), 1.5f);
  HS_EXPECT_EQ(hs_wasm::clamp_pole_lod_aggressiveness(1e9f),
               hs_wasm::MAX_POLE_LOD_AGGRESSIVENESS);
  HS_EXPECT_EQ(hs_wasm::clamp_pole_lod_aggressiveness(NAN), 0.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_pole_lod_aggressiveness(INFINITY),
               hs_wasm::MAX_POLE_LOD_AGGRESSIVENESS);
  HS_EXPECT_EQ(hs_wasm::clamp_pole_lod_aggressiveness(-INFINITY), 0.0f);
}

/**
 * @brief Exercises clip_bounds_valid across in-range, edge, and malformed bands.
 */
inline void test_clip_bounds() {
  constexpr int W = 96, H = 20;

  HS_EXPECT_TRUE(hs_wasm::clip_bounds_valid(0, 48, 0, 10, W, H));
  HS_EXPECT_TRUE(hs_wasm::clip_bounds_valid(0, W, 0, H, W, H));
  HS_EXPECT_TRUE(hs_wasm::clip_bounds_valid(5, 5, 3, 3, W, H));

  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(-1, 10, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 10, -1, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(10, 5, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 10, 10, 5, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, W + 1, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 10, 0, H + 1, W, H));
  // A transposed (y-first) call that swaps the extents must fail the check
  // rather than clip the wrong axis.
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, H, 0, W, W, H));

  // NaN is rejected on every position: an i32 parameter would coerce it to 0,
  // which can turn invalid input into valid bounds.
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(NAN, 48, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, NAN, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 48, NAN, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 48, 0, NAN, W, H));
  // Infinities are rejected rather than saturating to the canvas extent.
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, INFINITY, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(-INFINITY, 48, 0, 10, W, H));
  // Fractional bounds are rejected; truncating them would move the band edge.
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0.5, 48, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 47.5, 0, 10, W, H));
  // A JS number past the i32 range is rejected, not wrapped into the canvas.
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 4294967296.0, 0, 10, W, H));
  HS_EXPECT_TRUE(!hs_wasm::clip_bounds_valid(0, 48, 0, 2147483648.0, W, H));
}

/**
 * @brief Exercises preset_index_valid across in-range and malformed indices.
 */
inline void test_preset_index_valid() {
  constexpr size_t COUNT = 8;

  HS_EXPECT_TRUE(hs_wasm::preset_index_valid(0, COUNT));
  HS_EXPECT_TRUE(hs_wasm::preset_index_valid(COUNT - 1, COUNT));

  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(COUNT, COUNT));
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(-1, COUNT));
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(0, 0));

  // Fractional indices are rejected rather than truncated onto a neighbour.
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(1.5, COUNT));
  // NaN and infinities are rejected; a uint32_t parameter would coerce them to
  // 0 and select preset 0 under a true result.
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(NAN, COUNT));
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(INFINITY, COUNT));
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(-INFINITY, COUNT));
  // Indices past the 32-bit range are rejected, not wrapped into the roster.
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(4294967296.0, COUNT));
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(4294967299.0, COUNT));
  HS_EXPECT_TRUE(!hs_wasm::preset_index_valid(1e300, COUNT));
}

/**
 * @brief Exercises clamp_relax_iterations across negative, in-range, and over.
 */
inline void test_relax_clamp() {
  constexpr int MAX = 1000;

  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(0, MAX), 0);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(1, MAX), 1);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(MAX, MAX), MAX);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(-1, MAX), 0);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(-1000000, MAX), 0);
  // Over-large counts clamp to the cap (relax(1e9) would freeze the thread).
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(MAX + 1, MAX), MAX);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(1000000000, MAX), MAX);
  // Counts past the 32-bit range saturate at the cap rather than wrapping
  // to an unrelated signed value, which an i32 parameter would do.
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(2147483648.0, MAX), MAX);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(4294967296.0, MAX), MAX);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(1e300, MAX), MAX);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(INFINITY, MAX), MAX);

  // Fractional counts truncate toward zero; NaN floors at 0.
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(2.7, MAX), 2);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(0.5, MAX), 0);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(NAN, MAX), 0);
  HS_EXPECT_EQ(hs_wasm::clamp_relax_iterations(-INFINITY, MAX), 0);
}

/**
 * @brief Exercises the [0,1] operator-fraction range check and clamp.
 */
inline void test_unit_fraction_clamp() {
  const float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  HS_EXPECT_FALSE(hs_wasm::unit_fraction_out_of_range(NAN_VALUE));
  HS_EXPECT_TRUE(std::isnan(hs_wasm::clamp_unit_fraction(NAN_VALUE)));
  HS_EXPECT_TRUE(!hs_wasm::unit_fraction_out_of_range(0.0f));
  HS_EXPECT_TRUE(!hs_wasm::unit_fraction_out_of_range(0.5f));
  HS_EXPECT_TRUE(!hs_wasm::unit_fraction_out_of_range(1.0f));
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(0.0f), 0.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(0.5f), 0.5f);
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(1.0f), 1.0f);

  // Out-of-range fractions are flagged and saturate, so truncate/bevel cannot
  // trip their always-on HS_CHECK and abort the module.
  HS_EXPECT_TRUE(hs_wasm::unit_fraction_out_of_range(-0.001f));
  HS_EXPECT_TRUE(hs_wasm::unit_fraction_out_of_range(1.001f));
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(-0.001f), 0.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(1.001f), 1.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(-1e30f), 0.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(1e30f), 1.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(1e300), 1.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_unit_fraction(-1e300), 0.0f);
}

/**
 * @brief Exercises the [0,1) operator-fraction range check and clamp.
 */
inline void test_half_open_fraction_clamp() {
  const float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  HS_EXPECT_FALSE(hs_wasm::half_open_fraction_out_of_range(NAN_VALUE));
  HS_EXPECT_TRUE(std::isnan(hs_wasm::clamp_half_open_fraction(NAN_VALUE)));
  // 1 is outside a half-open domain, unlike the inclusive clamp's.
  HS_EXPECT_TRUE(!hs_wasm::half_open_fraction_out_of_range(0.0f));
  HS_EXPECT_TRUE(!hs_wasm::half_open_fraction_out_of_range(0.5f));
  HS_EXPECT_TRUE(hs_wasm::half_open_fraction_out_of_range(1.0f));
  HS_EXPECT_TRUE(hs_wasm::half_open_fraction_out_of_range(-0.001f));
  HS_EXPECT_TRUE(hs_wasm::half_open_fraction_out_of_range(1e30f));

  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(0.0f), 0.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(0.5f), 0.5f);
  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(-0.001f), 0.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(-1e30f), 0.0f);

  // The saturated value is what chamfer/snub/expand assert against: strictly
  // below 1, and the largest float that is, so the clamp loses no usable range.
  HS_EXPECT_TRUE(hs_wasm::clamp_half_open_fraction(1.0f) < 1.0f);
  HS_EXPECT_TRUE(hs_wasm::clamp_half_open_fraction(1e30f) < 1.0f);
  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(1.0f),
               hs_wasm::LARGEST_FRACTION_BELOW_ONE);
  HS_EXPECT_TRUE(hs_wasm::LARGEST_FRACTION_BELOW_ONE > 0.999999f);
  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(1e300),
               hs_wasm::LARGEST_FRACTION_BELOW_ONE);
  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(std::nextafter(1.0, 0.0)),
               hs_wasm::LARGEST_FRACTION_BELOW_ONE);
  HS_EXPECT_TRUE(
      hs_wasm::half_open_fraction_out_of_range(std::nextafter(1.0, 0.0)));
  HS_EXPECT_EQ(hs_wasm::clamp_half_open_fraction(-1e300), 0.0f);
  HS_EXPECT_EQ(
      hs_wasm::clamp_half_open_fraction(hs_wasm::LARGEST_FRACTION_BELOW_ONE),
      hs_wasm::LARGEST_FRACTION_BELOW_ONE);
}

/**
 * @brief Exercises the per-operator expansion ceiling.
 */
inline void test_mesh_op_expansion_ceiling() {
  constexpr size_t MAX = 65535; // the engine's 16-bit connectivity range

  HS_EXPECT_EQ(hs_wasm::mesh_largest_element_count(8, 6, 24), 24u);
  HS_EXPECT_EQ(hs_wasm::mesh_largest_element_count(70000, 6, 24), 70000u);
  HS_EXPECT_EQ(hs_wasm::mesh_largest_element_count(8, 70000, 24), 70000u);

  for (size_t e :
       {size_t(1), size_t(2), size_t(3), size_t(4), size_t(5), size_t(6)}) {
    HS_EXPECT_TRUE(!hs_wasm::mesh_op_expansion_over_ceiling(8, 6, 24, e, MAX));
  }

  // A non-expanding operator (dual, relax) admits a mesh right at the ceiling.
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_expansion_over_ceiling(1, 1, MAX, 1, MAX));
  HS_EXPECT_TRUE(
      hs_wasm::mesh_op_expansion_over_ceiling(1, 1, MAX + 1, 1, MAX));

  // The admissible input scales down by the expansion: the same mesh passes at
  // 3x (kis) and fails at 6x (meta, bevel).
  HS_EXPECT_TRUE(
      !hs_wasm::mesh_op_expansion_over_ceiling(1, 1, MAX / 3, 3, MAX));
  HS_EXPECT_TRUE(
      hs_wasm::mesh_op_expansion_over_ceiling(1, 1, MAX / 3, 6, MAX));
  HS_EXPECT_TRUE(
      !hs_wasm::mesh_op_expansion_over_ceiling(1, 1, MAX / 6, 6, MAX));

  // The bound is per-stage, so it bites one element past MAX / expansion.
  HS_EXPECT_TRUE(
      !hs_wasm::mesh_op_expansion_over_ceiling(1, 1, MAX / 5, 5, MAX));
  HS_EXPECT_TRUE(
      hs_wasm::mesh_op_expansion_over_ceiling(1, 1, MAX / 5 + 1, 5, MAX));

  // Any of the three counts can be the binding one.
  HS_EXPECT_TRUE(hs_wasm::mesh_op_expansion_over_ceiling(30000, 6, 24, 4, MAX));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_expansion_over_ceiling(8, 30000, 24, 4, MAX));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_expansion_over_ceiling(8, 6, 30000, 4, MAX));

  HS_EXPECT_TRUE(hs_wasm::mesh_op_expansion_over_ceiling(8, 6, 24, 0, MAX));
}

/**
 * @brief Exercises the tooling-arena room check for an operator's output.
 */
inline void test_mesh_op_arena_room() {
  constexpr size_t CAP = 8 * 1024 * 1024;
  constexpr size_t PER = 16;

  HS_EXPECT_TRUE(!hs_wasm::mesh_op_output_over_arena(8, 6, 24, 6, PER, 0, CAP));
  // Priced at expansion * bytes_per_element, a whole-arena mesh still fits.
  HS_EXPECT_TRUE(
      !hs_wasm::mesh_op_output_over_arena(1, 1, CAP / PER, 1, PER, 0, CAP));
  HS_EXPECT_TRUE(
      hs_wasm::mesh_op_output_over_arena(1, 1, CAP / PER + 1, 1, PER, 0, CAP));
  // The same mesh no longer fits once the arena is mostly spent.
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_output_over_arena(1, 1, 1024, 1, PER,
                                                     CAP - 1024 * PER, CAP));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_output_over_arena(1, 1, 1024, 1, PER,
                                                    CAP - 1024 * PER + 1, CAP));
  // Expansion scales the price, so a 6x operator is rejected where 1x fits.
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_output_over_arena(1, 1, 1024, 1, PER,
                                                     CAP - 2048 * PER, CAP));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_output_over_arena(1, 1, 1024, 6, PER,
                                                    CAP - 2048 * PER, CAP));

  HS_EXPECT_TRUE(hs_wasm::mesh_op_output_over_arena(8, 6, 24, 0, PER, 0, CAP));
  // A full or unbound (capacity 0) arena rejects everything.
  HS_EXPECT_TRUE(
      hs_wasm::mesh_op_output_over_arena(8, 6, 24, 1, PER, CAP, CAP));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_output_over_arena(8, 6, 24, 1, PER, 0, 0));
}

/**
 * @brief Exercises the mesh measurements the face-degree guard reads.
 */
inline void test_mesh_degree_measurements() {
  // A cube: six quads, eight vertices of valence 3.
  const uint8_t CUBE_COUNTS[6] = {4, 4, 4, 4, 4, 4};
  const uint16_t CUBE_FACES[24] = {0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 5, 4,
                                   2, 3, 7, 6, 0, 3, 7, 4, 1, 2, 6, 5};
  uint32_t incidence[8] = {};

  HS_EXPECT_EQ(hs_wasm::mesh_max_face_degree(CUBE_COUNTS, 6), 4u);
  HS_EXPECT_EQ(hs_wasm::mesh_max_vertex_valence(CUBE_FACES, 24, incidence, 8),
               3u);

  HS_EXPECT_EQ(hs_wasm::mesh_max_face_degree(CUBE_COUNTS, 0), 0u);
  HS_EXPECT_EQ(hs_wasm::mesh_max_vertex_valence(CUBE_FACES, 0, incidence, 8),
               0u);

  const uint8_t MIXED[4] = {3, 200, 6, 3};
  HS_EXPECT_EQ(hs_wasm::mesh_max_face_degree(MIXED, 4), 200u);

  // The scan reports the single hottest vertex, not an average, and re-clears
  // its counters so a reused buffer cannot inflate the next measurement.
  const uint16_t FAN[7] = {0, 0, 0, 0, 0, 1, 2};
  HS_EXPECT_EQ(hs_wasm::mesh_max_vertex_valence(FAN, 7, incidence, 3), 5u);
  HS_EXPECT_EQ(hs_wasm::mesh_max_vertex_valence(FAN, 7, incidence, 3), 5u);

  // An index past the vertex count is skipped rather than read out of bounds.
  const uint16_t STRAY[3] = {0, 1, 9};
  HS_EXPECT_EQ(hs_wasm::mesh_max_vertex_valence(STRAY, 3, incidence, 2), 1u);
}

/**
 * @brief Exercises the per-operator face-degree overflow check.
 */
inline void test_mesh_op_face_degree() {
  constexpr size_t MAX = 255; // PolyMesh's uint8_t per-face side count

  HS_EXPECT_TRUE(!hs_wasm::mesh_op_face_degree_overflows(4, 3, 2, 2, MAX));
  // kis measures nothing and can never overflow: it emits only triangles.
  HS_EXPECT_TRUE(
      !hs_wasm::mesh_op_face_degree_overflows(255, 100000, 0, 0, MAX));

  // A vertex-orbit operator (dual, needle) turns valence into a side count.
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_face_degree_overflows(0, MAX, 0, 1, MAX));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_face_degree_overflows(0, MAX + 1, 0, 1, MAX));
  // The kis x7 cube that trips narrow_face_count: valence 384 through dual.
  HS_EXPECT_TRUE(hs_wasm::mesh_op_face_degree_overflows(3, 384, 0, 1, MAX));

  // A doubling operator (zip's valence, truncate's face degree) halves the room.
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_face_degree_overflows(0, 127, 0, 2, MAX));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_face_degree_overflows(0, 128, 0, 2, MAX));
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_face_degree_overflows(127, 3, 2, 1, MAX));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_face_degree_overflows(128, 3, 2, 1, MAX));

  // The two axes are independent: a wide face passes an operator that only
  // widens valence, and vice versa.
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_face_degree_overflows(200, 3, 0, 2, MAX));
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_face_degree_overflows(3, 200, 1, 0, MAX));
  // Hankin doubles both, so either axis alone can reject it.
  HS_EXPECT_TRUE(hs_wasm::mesh_op_face_degree_overflows(200, 3, 2, 2, MAX));
  HS_EXPECT_TRUE(hs_wasm::mesh_op_face_degree_overflows(3, 200, 2, 2, MAX));

  // A factor of 1 on the face degree cannot fire: PolyMesh stores side counts
  // in a uint8_t, so the input's widest face is already within the ceiling.
  HS_EXPECT_TRUE(!hs_wasm::mesh_op_face_degree_overflows(MAX, 3, 1, 1, MAX));
}

// ---------------------------------------------------------------------------
// The declared growth factors against the real operators
// ---------------------------------------------------------------------------

/** @brief Arena backing a probe's input solid; outlives the operator run. */
inline uint8_t mesh_op_input_buf[64 * 1024];
/** @brief Arena receiving a probed operator's output mesh. */
inline uint8_t mesh_op_target_buf[256 * 1024];
/** @brief Arena holding a probed operator's intermediate stages. */
inline uint8_t mesh_op_temp_buf[256 * 1024];
/** @brief Arena standing in for the bridge's tooling arena: the finalized copy
 *         of a probed operator's output plus its topology block. */
inline uint8_t mesh_op_finalized_buf[256 * 1024];

/** @brief One roster operator bound to a concrete call. */
struct MeshOpProbe {
  const char *name; /**< Roster name, matched against MESHOP_BOUNDS. */
  PolyMesh (*run)(const PolyMesh &, Arena &, Arena &); /**< Operator call. */
};

/**
 * @brief Mesh operation probes with nondegenerate fractional arguments.
 * @details Truncate at 0.5 aliases to ambo. Operators on [0, 1) trap at 1.
 */
inline const MeshOpProbe MESH_OP_PROBES[] = {
    {"kis", [](const PolyMesh &m, Arena &a,
               Arena &b) { return MeshOps::kis(m, a, b); }},
    {"ambo", [](const PolyMesh &m, Arena &a,
                Arena &b) { return MeshOps::ambo(m, a, b); }},
    {"gyro", [](const PolyMesh &m, Arena &a,
                Arena &b) { return MeshOps::gyro(m, a, b); }},
    {"dual", [](const PolyMesh &m, Arena &a,
                Arena &b) { return MeshOps::dual(m, a, b); }},
    {"meta", [](const PolyMesh &m, Arena &a,
                Arena &b) { return MeshOps::meta(m, a, b); }},
    {"needle", [](const PolyMesh &m, Arena &a,
                  Arena &b) { return MeshOps::needle(m, a, b); }},
    {"zip", [](const PolyMesh &m, Arena &a,
               Arena &b) { return MeshOps::zip(m, a, b); }},
    {"truncate", [](const PolyMesh &m, Arena &a,
                    Arena &b) { return MeshOps::truncate(m, a, b, 0.25f); }},
    {"bevel", [](const PolyMesh &m, Arena &a,
                 Arena &b) { return MeshOps::bevel(m, a, b, 0.25f); }},
    {"chamfer", [](const PolyMesh &m, Arena &a,
                   Arena &b) { return MeshOps::chamfer(m, a, b, 0.5f); }},
    {"expand", [](const PolyMesh &m, Arena &a,
                  Arena &b) { return MeshOps::expand(m, a, b, 0.5f); }},
    {"relax", [](const PolyMesh &m, Arena &a,
                 Arena &b) { return MeshOps::relax(m, a, b, 2); }},
    {"hankin", [](const PolyMesh &m, Arena &a,
                  Arena &b) { return MeshOps::hankin(m, a, b, 0.5f); }},
    {"snub", [](const PolyMesh &m, Arena &a, Arena &b) {
       return MeshOps::snub(m, a, b, 0.5f, 0.0f);
     }}};

/**
 * @brief Widest face whose side count is fixed by the operator construction.
 * @param name Mesh operator roster name.
 * @return Fixed degree, or zero when no fixed-degree output is registered.
 */
inline size_t fixed_emitter_degree(const char *name) {
  if (std::strcmp(name, "chamfer") == 0)
    return 6;
  if (std::strcmp(name, "expand") == 0)
    return 4;
  if (std::strcmp(name, "gyro") == 0)
    return 5;
  if (std::strcmp(name, "kis") == 0 || std::strcmp(name, "needle") == 0 ||
      std::strcmp(name, "meta") == 0)
    return 3;
  return 0;
}

/** @brief Peak measured element growth per MESHOP_BOUNDS row. */
inline std::array<double, hs_wasm::MESHOP_BOUNDS_COUNT> mesh_op_peak_growth{};

/**
 * @brief Runs one operator and checks its real growth against its declared
 *        factors.
 * @param probe Operator to run.
 * @param in Input mesh, allocated from an arena neither @p target nor @p temp.
 * @param target Arena receiving the output mesh; reset here.
 * @param temp Arena for the operator's intermediates; reset here.
 * @param finalized Arena standing in for the bridge's tooling arena; reset here.
 * @details Fails when a declared element factor or byte-per-element budget is
 *          below the measured value, or when the final output's widest face
 *          exceeds what the declared degree and valence factors allow.
 *          Intermediate stages are not measured.
 */
inline void check_mesh_op_growth(const MeshOpProbe &probe, const PolyMesh &in,
                                 Arena &target, Arena &temp, Arena &finalized) {
  HS_CONTEXT(probe.name);
  const hs_wasm::MeshOpBoundsEntry *row =
      hs_wasm::find_mesh_op_bounds(probe.name);
  HS_EXPECT_TRUE(row != nullptr);
  if (row == nullptr)
    return;

  std::vector<uint32_t> incidence(in.vertices.size());
  const size_t in_elements = hs_wasm::mesh_largest_element_count(
      in.vertices.size(), in.get_face_counts_size(), in.get_faces_size());
  const size_t in_degree = hs_wasm::mesh_max_face_degree(
      in.get_face_counts_data(), in.get_face_counts_size());
  const size_t in_valence =
      hs_wasm::mesh_max_vertex_valence(in.get_faces_data(), in.get_faces_size(),
                                       incidence.data(), in.vertices.size());

  target.reset();
  temp.reset();
  target.reset_high_water_mark();
  temp.reset_high_water_mark();
  const PolyMesh out = probe.run(in, target, temp);

  const size_t out_elements = hs_wasm::mesh_largest_element_count(
      out.vertices.size(), out.get_face_counts_size(), out.get_faces_size());
  const size_t out_degree = hs_wasm::mesh_max_face_degree(
      out.get_face_counts_data(), out.get_face_counts_size());

  HS_EXPECT_GT(out_elements, 0u);
  HS_EXPECT_LE(out_elements, row->bounds.elements * in_elements);
  double &peak = mesh_op_peak_growth[size_t(row - hs_wasm::MESHOP_BOUNDS)];
  peak = std::max(peak, double(out_elements) / double(in_elements));
  HS_EXPECT_LE(out_degree, std::max({fixed_emitter_degree(probe.name),
                                     row->bounds.face_degree * in_degree,
                                     row->bounds.valence * in_valence}));

  // The real scratch high-water must fit the guard's per-element price.
  HS_EXPECT_LE(
      std::max(target.get_high_water_mark(), temp.get_high_water_mark()),
      hs_wasm::TOOLING_SCRATCH_BYTES_PER_MESH_ELEMENT * row->bounds.elements *
          in_elements);

  // What the tooling arena retains per live wrapper: the finalized copy plus the
  // topology block classifyFaces() binds into the same arena.
  finalized.reset();
  PolyMesh kept = Solids::finalize_solid(out, finalized);
  MeshOps::classify_faces_by_topology(kept, target, temp, finalized);
  HS_EXPECT_LE(finalized.get_offset(),
               hs_wasm::TOOLING_RETAINED_BYTES_PER_MESH_ELEMENT * out_elements);
}

/**
 * @brief Builds a bipyramid: two poles of valence @p n over an @p n-gon equator.
 * @param arena Arena the mesh is bound in.
 * @param n Equator vertex count.
 * @return The bipyramid, all triangles.
 */
inline PolyMesh build_bipyramid(Arena &arena, uint16_t n) {
  PolyMesh bipyramid;
  bipyramid.vertices.bind(arena, n + 2);
  bipyramid.face_counts.bind(arena, 2 * n);
  bipyramid.faces.bind(arena, 6 * n);
  bipyramid.vertices.push_back(math::Vector(0, 1, 0));
  bipyramid.vertices.push_back(math::Vector(0, -1, 0));
  for (uint16_t i = 0; i < n; ++i) {
    const float angle = math::TWO_PI_F * i / n;
    bipyramid.vertices.push_back(math::Vector(cosf(angle), 0, sinf(angle)));
  }
  for (uint16_t i = 0; i < n; ++i) {
    const uint16_t here = i + 2, next = (i + 1) % n + 2;
    for (uint16_t vertex : {uint16_t{0}, next, here, uint16_t{1}, here, next})
      bipyramid.faces.push_back(vertex);
    bipyramid.face_counts.push_back(3);
    bipyramid.face_counts.push_back(3);
  }
  return bipyramid;
}

/**
 * @brief Runs every roster operator against one solid.
 * @tparam Solid Solids::* descriptor to build the input from.
 * @param input Arena the input solid is rebuilt in.
 * @param target Arena receiving each operator's output.
 * @param temp Arena for each operator's intermediates.
 * @param finalized Arena receiving each operator's finalized output.
 */
template <typename Solid>
inline void probe_solid_growth(Arena &input, Arena &target, Arena &temp,
                               Arena &finalized) {
  input.reset();
  PolyMesh in;
  build_solid<Solid>(in, input);
  for (const MeshOpProbe &probe : MESH_OP_PROBES)
    check_mesh_op_growth(probe, in, target, temp, finalized);
}

/** @brief Every registered mesh operator has one growth probe. */
inline void test_mesh_op_probes_match_roster() {
  // Every roster operator has exactly one probe.
  HS_EXPECT_EQ(std::size(MESH_OP_PROBES), hs_wasm::MESHOP_BOUNDS_COUNT);
  for (const auto &entry : hs_wasm::MESHOP_BOUNDS) {
    size_t matches = 0;
    for (const MeshOpProbe &probe : MESH_OP_PROBES)
      matches += std::strcmp(entry.name, probe.name) == 0;
    HS_EXPECT_EQ(matches, size_t{1});
  }
}

/** @brief Measured element growth reaches each operator's declared factor and
 *  stays within its degree and byte budgets. */
inline void test_mesh_op_growth_factors() {
  mesh_op_peak_growth = {};
  Arena input(mesh_op_input_buf, sizeof(mesh_op_input_buf));
  Arena target(mesh_op_target_buf, sizeof(mesh_op_target_buf));
  Arena temp(mesh_op_temp_buf, sizeof(mesh_op_temp_buf));
  Arena finalized(mesh_op_finalized_buf, sizeof(mesh_op_finalized_buf));

  // Face degree and vertex valence differ across these solids, so a factor
  // keyed to the wrong measurement cannot pass on all.
  probe_solid_growth<Solids::Tetrahedron>(input, target, temp, finalized);
  probe_solid_growth<Solids::Cube>(input, target, temp, finalized);
  probe_solid_growth<Solids::Octahedron>(input, target, temp, finalized);
  probe_solid_growth<Solids::Icosahedron>(input, target, temp, finalized);
  probe_solid_growth<Solids::Dodecahedron>(input, target, temp, finalized);

  input.reset();
  const PolyMesh bipyramid = build_bipyramid(input, 16);
  for (const MeshOpProbe &probe : MESH_OP_PROBES)
    check_mesh_op_growth(probe, bipyramid, target, temp, finalized);
  target.reset();
  temp.reset();
  PolyMesh prism = MeshOps::dual(bipyramid, target, temp);
  input.reset();
  PolyMesh wide_faces = Solids::finalize_solid(prism, input);
  for (const MeshOpProbe &probe : MESH_OP_PROBES)
    check_mesh_op_growth(probe, wide_faces, target, temp, finalized);

  // Each declared element factor is the least integer covering measured growth.
  for (size_t index = 0; index < hs_wasm::MESHOP_BOUNDS_COUNT; ++index) {
    HS_CONTEXT(hs_wasm::MESHOP_BOUNDS[index].name);
    std::printf("  %s peak growth %.3f\n", hs_wasm::MESHOP_BOUNDS[index].name,
                mesh_op_peak_growth[index]);
    HS_EXPECT_EQ(size_t(std::ceil(mesh_op_peak_growth[index])),
                 hs_wasm::MESHOP_BOUNDS[index].bounds.elements);
  }
}

/** @brief Each nonzero degree or valence factor overflows the guard exactly
 *  past its integer limit. */
inline void test_mesh_op_declared_factor_boundaries() {
  for (const auto &row : hs_wasm::MESHOP_BOUNDS) {
    HS_CONTEXT(row.name);
    for (bool degree : {true, false}) {
      const size_t factor =
          degree ? row.bounds.face_degree : row.bounds.valence;
      if (!factor)
        continue;
      const size_t limit = 255 / factor;
      HS_EXPECT_FALSE(hs_wasm::mesh_op_face_degree_overflows(
          degree ? limit : 0, degree ? 0 : limit, row.bounds.face_degree,
          row.bounds.valence, 255));
      HS_EXPECT_TRUE(hs_wasm::mesh_op_face_degree_overflows(
          degree ? limit + 1 : 0, degree ? 0 : limit + 1,
          row.bounds.face_degree, row.bounds.valence, 255));
    }
  }
}

/** @brief Every operator the face-degree guard admits at the 255-side limit runs
 *  without any stage, intermediate or final, tripping narrow_face_count. */
inline void test_mesh_op_face_degree_guard_boundary() {
  constexpr size_t MAX = 255;
  constexpr uint16_t OVER = MAX + 1;
  size_t max_growth = 0;
  for (const auto &row : hs_wasm::MESHOP_BOUNDS)
    max_growth = std::max(max_growth, row.bounds.elements);
  const size_t bytes =
      hs_wasm::TOOLING_SCRATCH_BYTES_PER_MESH_ELEMENT * max_growth * 6 * OVER;
  std::vector<uint8_t> input_bytes(bytes), target_bytes(bytes),
      temp_bytes(bytes);
  Arena input(input_bytes.data(), input_bytes.size());
  Arena target(target_bytes.data(), target_bytes.size());
  Arena temp(temp_bytes.data(), temp_bytes.size());

  const auto probe_at_guard = [&](const char *label, const PolyMesh &in) {
    HS_CONTEXT(label);
    std::vector<uint32_t> incidence(in.vertices.size());
    const size_t in_degree = hs_wasm::mesh_max_face_degree(
        in.get_face_counts_data(), in.get_face_counts_size());
    const size_t in_valence = hs_wasm::mesh_max_vertex_valence(
        in.get_faces_data(), in.get_faces_size(), incidence.data(),
        in.vertices.size());
    HS_EXPECT_GE(std::max(in_degree, in_valence), MAX);
    size_t admitted = 0, rejected = 0;
    for (const MeshOpProbe &probe : MESH_OP_PROBES) {
      HS_CONTEXT(probe.name);
      const hs_wasm::MeshOpBoundsEntry *row =
          hs_wasm::find_mesh_op_bounds(probe.name);
      HS_EXPECT_TRUE(row != nullptr);
      if (row == nullptr)
        continue;
      if (hs_wasm::mesh_op_face_degree_overflows(in_degree, in_valence,
                                                 row->bounds.face_degree,
                                                 row->bounds.valence, MAX)) {
        ++rejected;
        continue;
      }
      ++admitted;
      target.reset();
      temp.reset();
      const PolyMesh out = probe.run(in, target, temp);
      HS_EXPECT_GT(out.get_faces_size(), 0u);
    }
    HS_EXPECT_GT(admitted, 0u);
    HS_EXPECT_GT(rejected, 0u);
  };

  input.reset();
  probe_at_guard("valence 256", build_bipyramid(input, OVER));
  input.reset();
  const PolyMesh bipyramid = build_bipyramid(input, MAX);
  probe_at_guard("valence 255", bipyramid);
  target.reset();
  temp.reset();
  const PolyMesh prism = MeshOps::dual(bipyramid, target, temp);
  input.reset();
  probe_at_guard("face degree 255", Solids::finalize_solid(prism, input));
}

/** @brief Checks actual mesh growth near the uint16_t element ceiling. */
inline void test_mesh_op_growth_near_capacity() {
  constexpr size_t MAX_ELEMENTS = 65532; // Ceiling minus one triangle.
  constexpr size_t MIN_ELEMENTS = 65000; // Whole-seed rounding floor.
  constexpr size_t SCRATCH_BYTES =
      hs_wasm::TOOLING_SCRATCH_BYTES_PER_MESH_ELEMENT * MAX_ELEMENTS;
  std::vector<uint8_t> input_bytes(SCRATCH_BYTES), target_bytes(SCRATCH_BYTES),
      temp_bytes(SCRATCH_BYTES), finalized_bytes(SCRATCH_BYTES);
  Arena input(input_bytes.data(), input_bytes.size());
  Arena target(target_bytes.data(), target_bytes.size());
  Arena temp(temp_bytes.data(), temp_bytes.size());
  Arena finalized(finalized_bytes.data(), finalized_bytes.size());
  using Seed = Solids::Icosahedron;
  for (const MeshOpProbe &probe : MESH_OP_PROBES) {
    HS_CONTEXT(probe.name);
    const auto *bounds = hs_wasm::find_mesh_op_bounds(probe.name);
    HS_EXPECT_TRUE(bounds != nullptr);
    if (!bounds)
      continue;
    const size_t copies =
        MAX_ELEMENTS / (Seed::faces.size() * bounds->bounds.elements);
    input.reset();
    PolyMesh mesh;
    mesh.vertices.bind(input, copies * Seed::NUM_VERTS);
    mesh.face_counts.bind(input, copies * Seed::NUM_FACES);
    mesh.faces.bind(input, copies * Seed::faces.size());
    for (size_t copy = 0; copy < copies; ++copy) {
      for (const auto &vertex : Seed::vertices)
        mesh.vertices.push_back(vertex);
      for (auto count : Seed::face_counts)
        mesh.face_counts.push_back(count);
      for (auto index : Seed::faces)
        mesh.faces.push_back(
            static_cast<uint16_t>(copy * Seed::NUM_VERTS + index));
    }
    HS_EXPECT_GT(mesh.get_faces_size() * bounds->bounds.elements, MIN_ELEMENTS);
    check_mesh_op_growth(probe, mesh, target, temp, finalized);
  }
}

/**
 * @brief Exercises the Hankin contact-angle domain check.
 */
inline void test_hankin_angle_domain() {
  const float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  HS_EXPECT_FALSE(hs_wasm::hankin_angle_out_of_range(NAN_VALUE, 1.5707963f));
  constexpr float MAX = 1.5707963f; // pi/2
  constexpr float FIFTY_FOUR_DEG = 0.9424778f;

  // In-domain angles, including both endpoints, are accepted.
  HS_EXPECT_TRUE(!hs_wasm::hankin_angle_out_of_range(0.0f, MAX));
  HS_EXPECT_TRUE(!hs_wasm::hankin_angle_out_of_range(FIFTY_FOUR_DEG, MAX));
  HS_EXPECT_TRUE(!hs_wasm::hankin_angle_out_of_range(MAX, MAX));

  // Negative and past-pi/2 angles are rejected rather than mirroring an
  // in-domain pattern.
  HS_EXPECT_TRUE(hs_wasm::hankin_angle_out_of_range(-0.001f, MAX));
  HS_EXPECT_TRUE(hs_wasm::hankin_angle_out_of_range(MAX + 0.01f, MAX));
  HS_EXPECT_TRUE(hs_wasm::hankin_angle_out_of_range(12.0f, MAX));
  HS_EXPECT_TRUE(hs_wasm::hankin_angle_out_of_range(1e300, MAX));
  HS_EXPECT_TRUE(hs_wasm::hankin_angle_out_of_range(-1e300, MAX));
}

/** @brief Finite doubles outside the float range are flagged and saturate. */
inline void test_finite_float_clamp() {
  const double max = std::numeric_limits<float>::max();
  HS_EXPECT_FALSE(hs_wasm::finite_float_out_of_range(0.5));
  HS_EXPECT_FALSE(hs_wasm::finite_float_out_of_range(max));
  HS_EXPECT_FALSE(hs_wasm::finite_float_out_of_range(-max));
  HS_EXPECT_FALSE(hs_wasm::finite_float_out_of_range(0.1));
  HS_EXPECT_TRUE(
      hs_wasm::finite_float_out_of_range(std::nextafter(max, 1e300)));
  HS_EXPECT_TRUE(
      hs_wasm::finite_float_out_of_range(std::nextafter(-max, -1e300)));
  HS_EXPECT_FALSE(hs_wasm::finite_float_out_of_range(
      std::numeric_limits<double>::quiet_NaN()));
  HS_EXPECT_EQ(hs_wasm::clamp_finite_float(1e300),
               std::numeric_limits<float>::max());
  HS_EXPECT_EQ(hs_wasm::clamp_finite_float(-1e300),
               -std::numeric_limits<float>::max());
  HS_EXPECT_EQ(hs_wasm::clamp_finite_float(0.5), 0.5f);
}

/**
 * @brief Module entry point: runs the boundary-predicate checks.
 * @return The module's failure count.
 */
inline int run_wasm_predicates_tests() {
  hs_test::ModuleFixture fixture("wasm_predicates");
  HS_RUN(test_exact_integer);
  HS_RUN(test_pole_lod_clamp);
  HS_RUN(test_clip_bounds);
  HS_RUN(test_preset_index_valid);
  HS_RUN(test_relax_clamp);
  HS_RUN(test_unit_fraction_clamp);
  HS_RUN(test_half_open_fraction_clamp);
  HS_RUN(test_mesh_op_expansion_ceiling);
  HS_RUN(test_mesh_op_arena_room);
  HS_RUN(test_mesh_degree_measurements);
  HS_RUN(test_mesh_op_face_degree);
  HS_RUN(test_mesh_op_probes_match_roster);
  HS_RUN(test_mesh_op_growth_factors);
  HS_RUN(test_mesh_op_declared_factor_boundaries);
  HS_RUN(test_mesh_op_face_degree_guard_boundary);
  HS_RUN(test_mesh_op_growth_near_capacity);
  HS_RUN(test_hankin_angle_domain);
  HS_RUN(test_finite_float_clamp);
  return fixture.result();
}

} // namespace wasm_predicates_tests
} // namespace hs_test
