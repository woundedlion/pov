/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for math and spatial guards. */

#include "core/math/tangent_field.h"
#include "core/spatial/excitable_field.h"
#include "tests/death/context.h"

namespace hs_test::death_tests {

/** @brief Diffusion cannot mix more than the entire neighborhood mean. */
inline void case_diffusion_excess_fraction() {
  (void)ReactionGraph::Diffusion(1.f, 0.f);
  death_admitted();
  (void)ReactionGraph::Diffusion(opaque(1.01f), 0.f);
}

/** @brief Recovery must fit beneath the pulse states in one byte. */
inline void case_excitation_recovery_overlaps_pulse() {
  (void)ReactionGraph::Excitation(6, 245);
  death_admitted();
  (void)ReactionGraph::Excitation(6, opaque(246));
}

/** @brief Harmonic derivatives reject unsupported degrees. */
inline void case_harmonic_derivative_invalid_degree() {
  (void)SHMath::reduced_legendre_derivative(opaque(9), 0, 0.0f);
}

/** @brief Harmonic gradients reject unsupported degrees. */
inline void case_harmonic_gradient_invalid_degree() {
  (void)SHMath::spherical_harmonic_gradient(opaque(9), 0, math::Y_AXIS, 1.0f);
}

/** @brief Reading a prepared term rejects an out-of-range index. */
inline void case_tangent_field_term_read_index() {
  const math::tangent_field::PotentialField field{};
  (void)field.term(opaque<size_t>(4));
}

/** @brief Replacing a prepared term rejects an out-of-range index. */
inline void case_tangent_field_term_replace_index() {
  math::tangent_field::PotentialField field{};
  field.set_term(opaque<size_t>(4), {});
}

/** @brief Tangent-field preparation rejects unsupported term topology. */
inline void case_tangent_field_invalid_topology() {
  math::tangent_field::PotentialTerm term{};
  term.type = static_cast<math::tangent_field::TermType>(opaque<uint8_t>(255));
  (void)math::tangent_field::prepare_term(term);
}

/** @brief Tangent-field preparation rejects unsupported modes. */
inline void case_tangent_field_invalid_mode() {
  const math::tangent_field::PotentialTerm term{
      math::tangent_field::TermType::MODE,
      math::tangent_field::Kind::TOROIDAL,
      opaque<uint8_t>(9),
      0,
      0.0f,
      0.0f};
  (void)math::tangent_field::prepare_term(term);
}

/**
 * @brief Death case: normalizing a degenerate (zero-length) vector must trap.
 * @details Math-core surface — length below epsilon fires the normalize guard.
 */
inline void case_normalize_zero() {
  math::Vector z{opaque(0.0f), opaque(0.0f), opaque(0.0f)};
  math::Vector n = z.normalized(); // length < eps -> HS_CHECK
  (void)n;
}

/** @brief In-place normalization rejects a zero-length vector. */
inline void case_vector_normalize_in_place_zero() {
  math::Vector v{opaque(0.0f), opaque(0.0f), opaque(0.0f)};
  v.normalize();
  (void)v;
}

/** @brief Death case: rotating in a degenerate coordinate plane must trap. */
inline void case_rotate_plane_degenerate() {
  math::Mat4 m = math::Mat4::identity();
  math::rotate_plane(m, opaque(1), opaque(1), 0.5f); // a == b -> HS_CHECK
  (void)m.m[0][0];
}

/** @brief Death case: measuring an angle from a degenerate vector must trap. */
inline void case_angle_between_zero() {
  math::Vector zero{opaque(0.0f), opaque(0.0f), opaque(0.0f)};
  math::Vector x{opaque(1.0f), opaque(0.0f), opaque(0.0f)};
  float angle = math::angle_between(zero, x);
  (void)angle;
}

/**
 * @brief Death case: normalizing a NaN vector must trap.
 * @details Math-core surface — a NaN coordinate poisons the length to NaN, and
 *          `NaN >= epsilon` is false, so the normalize guard fires.
 */
inline void case_normalize_nan() {
  const float nan = opaque(std::numeric_limits<float>::quiet_NaN());
  math::Vector bad{nan, opaque(0.0f), opaque(0.0f)};
  math::Vector n = bad.normalized(); // length is NaN -> HS_CHECK fails
  (void)n;
}

/**
 * @brief Death case: requesting more KDTree neighbors than MAX_K must trap.
 * @details A request beyond the MAX_K-slot result buffer makes nearest() trap.
 */
inline void case_spatial_knn_over_max() {
  static uint8_t buf[512];
  Arena a(buf, sizeof(buf));
  math::Vector pts[2] = {math::Vector(1.0f, 0.0f, 0.0f),
                         math::Vector(0.0f, 1.0f, 0.0f)};
  KDTree tree(a, std::span<const math::Vector>(pts, 2));
  // Tree is non-empty and k > 0, so the k <= MAX_K guard is reached.
  auto r =
      tree.nearest(math::Vector(1.0f, 0.0f, 0.0f),
                   opaque<size_t>(KDTree::MAX_K + 1)); // k > MAX_K -> HS_CHECK
  (void)r.size();
}

/** @brief A non-finite source coordinate must trap before tree construction. */
inline void case_spatial_kdtree_nonfinite_point() {
  static uint8_t storage[512];
  Arena arena(storage, sizeof(storage));
  const math::Vector points[] = {
      {0.0f, 0.0f, opaque(std::numeric_limits<float>::quiet_NaN())}};
  KDTree tree(arena, std::span(points));
  (void)tree;
}

/** @brief A source span past the child-index limit must trap. */
inline void case_spatial_kdtree_too_many_points() {
  static uint8_t storage[512];
  static math::Vector points[KDTree::MAX_POINTS + 1];
  Arena arena(storage, sizeof(storage));
  KDTree tree(arena, std::span(points));
  (void)tree;
}

/**
 * @brief Death case: a lattice index outside [0, RD_N) must trap.
 * @details Spatial surface — node()'s index maps affinely onto the sphere, so an
 *          out-of-range one would silently return a direction off the lattice
 *          instead of naming the caller's mistake.
 */
inline void case_reaction_graph_node_index_out_of_range() {
  math::Vector v = ReactionGraph::node(opaque(ReactionGraph::RD_N));
  (void)v;
}

/** @brief Mutable copy of the generated compact graph for guard cases. */
struct NeighborRunsFixture {
  /// Mutable neighbor run table.
  ReactionGraph::NeighborRun runs[256];
  /// Per-node run indices.
  uint8_t index[ReactionGraph::RD_N];
  /** @brief Copies the generated run table and indices. */
  NeighborRunsFixture() {
    std::copy_n(ReactionGraph::neighbor_runs, ReactionGraph::NEIGHBOR_RUN_COUNT,
                runs);
    std::copy_n(ReactionGraph::neighbor_run_index, ReactionGraph::RD_N, index);
  }
  /** @brief Validates the mutable run table.
   * @param count Number of runs to admit. */
  void validate(unsigned count = ReactionGraph::NEIGHBOR_RUN_COUNT) const {
    ReactionGraph::validate_neighbor_runs(runs, count, index);
  }
};

/** @brief Death case: a decoded neighbor below the lattice must trap. */
inline void case_reaction_graph_slot_out_of_range() {
  NeighborRunsFixture fixture;
  fixture.runs[0].delta[0] = opaque<int16_t>(-1);
  fixture.validate();
}

/** @brief Death case: a decoded neighbor past the lattice must trap. */
inline void case_reaction_graph_slot_above_range() {
  NeighborRunsFixture fixture;
  fixture.runs[0].delta[0] = opaque<int16_t>(ReactionGraph::RD_N);
  fixture.validate();
}

/** @brief Death case: an empty compact graph must trap. */
inline void case_reaction_graph_empty_runs() {
  NeighborRunsFixture fixture;
  fixture.validate(opaque(0u));
}

/** @brief Death case: a run count beyond the index capacity must trap. */
inline void case_reaction_graph_excess_runs() {
  NeighborRunsFixture fixture;
  fixture.validate(opaque(257u));
}

/** @brief Death case: a nonincreasing run endpoint must trap. */
inline void case_reaction_graph_unordered_runs() {
  NeighborRunsFixture fixture;
  fixture.runs[1].end = opaque(fixture.runs[0].end);
  fixture.validate();
}

/** @brief Death case: run coverage past the lattice must trap. */
inline void case_reaction_graph_endpoint_above_range() {
  NeighborRunsFixture fixture;
  fixture.runs[0].end = opaque<uint16_t>(ReactionGraph::RD_N + 1);
  fixture.validate();
}

/** @brief Death case: incomplete lattice coverage must trap. */
inline void case_reaction_graph_incomplete_runs() {
  NeighborRunsFixture fixture;
  fixture.validate(opaque(ReactionGraph::NEIGHBOR_RUN_COUNT - 1));
}

/** @brief Death case: an incorrect node-to-run index must trap. */
inline void case_reaction_graph_bad_run_index() {
  NeighborRunsFixture fixture;
  fixture.index[0] = opaque<uint8_t>(1);
  fixture.validate();
}

/**
 * @brief Death case: a Flywheel period of zero must trap at construction.
 * @details POV-sync surface — position() divides the int32 elapsed window by the
 *          period, so a zero divides by zero and an over-large one voids the
 *          signed-safe coast window.
 */
inline void case_flywheel_period_zero() {
  pov::sync::Config cfg;
  cfg.cycles_per_half_rev = opaque<uint32_t>(0);
  pov::sync::Flywheel fw(cfg); // period 0 -> HS_CHECK
  (void)fw;
}

/**
 * @brief Death case: a virtual height of one row must trap in the phi mapping.
 * @details Geometry surface — the row-to-angle scale divides by (h_virt - 1),
 *          so a single-row canvas would map every row to a non-finite phi.
 */
inline void case_y_to_phi_degenerate_height() {
  float phi =
      math::y_to_phi_virtual(opaque(0.0f), opaque(1)); // divisor 0 -> trap
  (void)phi;
}

/**
 * @brief Death case: make_basis with a non-unit quaternion must trap.
 * @details Geometry surface — the rotation assumes a unit quaternion, so a
 *          finite but over-long one would scale and shear the frame rather than
 *          rotate it; the guard fires before the axes are built.
 */
inline void case_make_basis_nonunit_quaternion() {
  math::Quaternion q(opaque(2.0f), opaque(0.0f), opaque(0.0f), opaque(0.0f));
  math::Vector normal{opaque(0.0f), opaque(1.0f), opaque(0.0f)};
  math::Basis b = math::make_basis(q, normal); // |q| = 2 -> HS_CHECK
  (void)b;
}

/**
 * @brief Death case: parallel transport between antipodal endpoints must trap.
 * @details Geometry surface — the great circle through antipodes is
 *          ill-determined and the transport divides by 1 + dot, so the guard
 *          fires before the tangent is amplified.
 */
inline void case_parallel_transport_antipodal() {
  math::Vector from{opaque(1.0f), opaque(0.0f), opaque(0.0f)};
  math::Vector to{opaque(-1.0f), opaque(0.0f), opaque(0.0f)};
  math::Vector tangent{opaque(0.0f), opaque(1.0f), opaque(0.0f)};
  math::Vector t =
      math::parallel_transport(from, to, tangent); // dot = -1 -> HS_CHECK
  (void)t;
}

/** @brief A dodecahedral fold rejects a NaN direction. */
inline void case_dodecahedral_kaleidoscope_nan() {
  const float nan = std::bit_cast<float>(opaque<uint32_t>(0x7fc00000u));
  (void)lenses::dodecahedral_kaleidoscope_lens(math::Vector(nan, 0.0f, 0.0f));
}

/**
 * @brief Death case: a polyhedral fold that never converges must trap.
 * @details Two opposed mirrors are not a chamber.
 */
inline void case_polyhedral_kaleidoscope_no_converge() {
  const std::array<math::Vector, 3> mirrors = {
      math::Vector(opaque(1.0f), 0.0f, 0.0f),
      math::Vector(opaque(-1.0f), 0.0f, 0.0f),
      math::Vector(0.0f, opaque(1.0f), 0.0f)};
  math::Vector v = lenses::polyhedral_kaleidoscope_lens(
      math::Vector(opaque(0.5f), opaque(0.5f), 0.0f), mirrors);
  (void)v;
}

/**
 * @brief Death case: a negative equator sample count must trap.
 * @details Spherical-field surface — the count sizes every ring's longitude
 *          walk, so a negative one underflows the per-ring sample allocation.
 */
inline void case_spherical_field_negative_equator_samples() {
  hs::SphericalFieldLayout<32, 16, 0> layout(4, 0, 0, opaque(-1));
  (void)layout.sample_count();
}

/**
 * @brief Death case: a NaN endpoint fed to slerp must trap.
 * @details The dot-product clamp maps NaN to 1. The near-parallel lerp
 * carries the NaN into normalized(), which traps.
 */
inline void case_slerp_nan() {
  const float nan = opaque(std::numeric_limits<float>::quiet_NaN());
  math::Vector bad{nan, opaque(0.0f), opaque(0.0f)};
  math::Vector dst{opaque(0.0f), opaque(0.0f), opaque(1.0f)};
  math::Vector v =
      math::slerp(bad, dst, opaque(0.5f)); // NaN -> normalized() -> HS_CHECK
  (void)v;
}

/**
 * @brief Death case: make_rotation(from, to) with a NaN source must trap.
 * @details A NaN component fails the unit-vector precondition before rotation
 *          arithmetic.
 */
inline void case_make_rotation_vectors_nan() {
  const float nan = opaque(std::numeric_limits<float>::quiet_NaN());
  math::Vector from{nan, opaque(0.0f), opaque(0.0f)};
  math::Vector to{opaque(0.0f), opaque(0.0f), opaque(1.0f)};
  math::Quaternion q = math::make_rotation(from, to);
  (void)q;
}

/**
 * @brief Death case: make_rotation(axis, theta) with a NaN angle must trap.
 * @details Math-core surface — cos/sin of a NaN poison the quaternion, and its
 *          normalized() traps on the NaN magnitude.
 */
inline void case_make_rotation_angle_nan() {
  const float nan = opaque(std::numeric_limits<float>::quiet_NaN());
  math::Vector axis{opaque(0.0f), opaque(1.0f), opaque(0.0f)};
  math::Quaternion q =
      math::make_rotation(axis, nan); // NaN quat -> normalized() -> HS_CHECK
  (void)q;
}

/**
 * @brief Death case: make_basis with a NaN normal must trap.
 * @details Geometry surface — rotate(normal,.).normalized() is the first strict
 *          normalize in the basis construction and traps on the NaN-poisoned
 *          vector rather than returning a garbage frame.
 */
inline void case_make_basis_nan() {
  const float nan = opaque(std::numeric_limits<float>::quiet_NaN());
  math::Vector normal{nan, opaque(0.0f), opaque(0.0f)};
  math::Basis b = math::make_basis(math::Quaternion(),
                                   normal); // NaN -> normalized() -> HS_CHECK
  (void)b;
}

/**
 * @brief Death case: an active noise_transform fed a non-finite direction must
 *        trap, not propagate NaN/Inf into the rendered geometry.
 * @details The structural audit rejects non-finite directions before noise sampling.
 */
inline void case_noise_transform_nan() {
  const float nan = opaque(std::numeric_limits<float>::quiet_NaN());
  Animation::NoiseParams p;
  p.amplitude = opaque(0.5f); // active path (skips the zero-amplitude no-op)
  p.scale = opaque(4.0f);
  p.time = opaque(1.0f);
  math::Vector v{nan, opaque(0.0f), opaque(0.0f)};
  math::Vector r = noise_transform(v, p);
  (void)r;
}

/**
 * @brief Death case: make_rotation(from, to) with a non-unit source must trap.
 * @details Math-core surface — the d-based parallel/antiparallel branches assume
 *          |from| = |to| = 1, so a finite but non-unit input must trap at the
 *          unit-vector guard rather than silently skewing the rotation angle.
 */
inline void case_make_rotation_nonunit() {
  math::Vector from{opaque(2.0f), opaque(0.0f), opaque(0.0f)}; // |from| = 2
  math::Vector to{opaque(0.0f), opaque(1.0f), opaque(0.0f)};
  math::Quaternion q = math::make_rotation(from, to); // |from| != 1 -> HS_CHECK
  (void)q;
}

/** @brief Spherical field layouts reject zero spacing. */
inline void case_spherical_field_zero_spacing() {
  hs::SphericalFieldLayout<32, 16, 0> layout(opaque(0));
  (void)layout.ring_count();
}

/** @brief Spherical field layouts reject negative ring indices. */
inline void case_spherical_field_negative_ring_index() {
  hs::SphericalFieldLayout<32, 16, 0> layout(4);
  (void)layout.ring(opaque(-1));
}

/**
 * @brief Death case: a ring index past the last ring must trap.
 * @details SphericalFieldLayout surface — the chain walk saturates at row H-1
 *          while the offset keeps accumulating, so an out-of-range index would
 *          otherwise hand back a Ring pointing past the sample array.
 */
inline void case_spherical_field_ring_index_oob() {
  hs::SphericalFieldLayout<32, 16, 0> layout(4);
  const auto ring = layout.ring(opaque(layout.ring_count()));
  (void)ring;
}

/**
 * @brief Death case: populating past the last ring must trap.
 * @details next_ring() saturates at the last ring, so an overrunning band would
 *          re-populate it and leave the caller believing it wrote fresh rings.
 */
inline void case_spherical_field_populate_ring_end_oob() {
  constexpr hs::SphericalFieldLayout<32, 16, 0> LAYOUT(4);
  static float values[LAYOUT.sample_count()];
  hs::SphericalField<float, 32, 16, 0> field(values, LAYOUT);
  field.populate(0, opaque(LAYOUT.ring_count()),
                 [](const math::Vector &v, const auto &) { return v.y; });
  (void)values[0];
}

/** @brief Death case: normalization rejects orders above the degree. */
inline void case_spherical_harmonic_order_past_degree() {
  (void)SHMath::normalization(opaque(2), opaque(3));
}

/** @brief Death case: normalization rejects INT_MIN before taking its absolute value. */
inline void case_spherical_harmonic_order_int_min() {
  const float n =
      SHMath::normalization(opaque(2), std::numeric_limits<int>::min());
  (void)n;
}

/**
 * @brief Death case: a negative flat harmonic index must trap.
 * @details sqrtf of a negative index is NaN, and its int cast is UB.
 */
inline void case_spherical_harmonic_decode_negative_index() {
  auto [l, m] = SHMath::decode_lm(opaque(-1));
  (void)l;
  (void)m;
}

/**
 * @brief Death case: an infill band past the rendered domain must trap.
 * @details The inflated sample_count() would overflow the arena elsewhere.
 */
inline void case_spherical_field_infill_over_domain() {
  hs::SphericalFieldLayout<32, 16, 0> layout(
      4, opaque(std::numeric_limits<int>::max()), 1);
  (void)layout.sample_count();
}

/** @brief LatitudeGeometry requires at least two rows. */
inline void case_latitude_geometry_degenerate_height() {
  math::LatitudeGeometry geometry(opaque(1), 0.1f, 3.0f);
  (void)geometry.row_to_phi(0);
}

/** @brief LatitudeGeometry rejects a polar maximum below the minimum. */
inline void case_latitude_geometry_reversed_span() {
  math::LatitudeGeometry geometry(16, opaque(2.0f), 1.0f);
  (void)geometry.row_to_phi(0);
}

/** @brief The Peirce projection rejects an unknown layout ID. */
inline void case_peirce_invalid_layout() {
  (void)projections::peirce_projection(
      math::Vector(0, 1, 0), 0,
      static_cast<projections::PeirceLayout>(opaque<uint8_t>(255)), 0);
}

/** @brief Rejects a square-wave duty cycle outside its unit interval. */
inline void case_square_wave_invalid_duty() {
  (void)math::square_wave(0.f, 1.f, 1.f, opaque(-.1f), 0.f);
}

/** @brief Rejects a Fibonacci spiral with no points. */
inline void case_fib_spiral_zero_points() {
  (void)math::fib_spiral(opaque(0), .5f, 0);
}

} // namespace hs_test::death_tests
