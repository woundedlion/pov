/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for Solids recipe replay guards. */

#include <cmath>

#include "tests/death/context.h"

namespace hs_test::death_tests {

/** @brief Builds one invalid recipe step.
 * @param step Invalid operation to build. */
inline void run_invalid_recipe_step(const Solids::OpStep &step) {
  static uint8_t a_buf[64 * 1024];
  static uint8_t b_buf[64 * 1024];
  Arena a(a_buf, sizeof(a_buf));
  Arena b(b_buf, sizeof(b_buf));
  (void)Solids::build_steps(opaque<uint8_t>(1), &step, 1, a, b);
}

/** @brief Death case: an out-of-range solids index must trap. */
inline void case_solids_index_oob() {
  const auto &e = Solids::get_entry(opaque<size_t>(Solids::NUM_ENTRIES));
  (void)e;
}

/** @brief Death case: looking up an unknown solid name must trap. */
inline void case_solids_unknown_name() {
  PolyMesh m = Solids::get_by_name(persistent_arena, scratch_arena_a,
                                   scratch_arena_b, "definitely_not_a_solid");
  (void)m.vertices.size();
}

/** @brief The vertex directions must fit the caller's capacity. */
inline void case_vertex_directions_over_capacity() {
  math::Vector points[8];
  math::Quaternion rotations[8];
  float spacing[8];
  (void)Solids::build_vertex_directions(scratch_arena_a, scratch_arena_b,
                                        *Solids::find_entry("cube"), opaque(7),
                                        points, rotations, spacing);
}

/** @brief A solid builder requires distinct output and scratch arenas. */
inline void case_solid_builder_aliased_arenas() {
  Arena &a = scratch_arena_a;
  (void)Solids::SolidBuilder(Solids::Platonic::tetrahedron(a, a), a, a);
}

/** @brief A replay seed outside the simple registry must trap. */
inline void case_recipe_seed_oob() {
  const auto seed = opaque<uint8_t>(std::size(Solids::simple_registry));
  (void)Solids::build_steps(seed, nullptr, 0, scratch_arena_a, scratch_arena_b);
}

/** @brief A relax bake cannot be attached to an ambo step. */
inline void case_recipe_bake_wrong_op() {
  const MeshOps::RelaxBake BAKE{};
  run_invalid_recipe_step({Solids::Op::AMBO, 0.0f, 0.0f, &BAKE});
}

/** @brief An ambo step cannot carry a sweep twist. */
inline void case_recipe_twist_wrong_op() {
  run_invalid_recipe_step({Solids::Op::AMBO, 0.0f, opaque(0.1f)});
}

/** @brief An ambo step cannot carry a parameter. */
inline void case_recipe_param_wrong_op() {
  run_invalid_recipe_step({Solids::Op::AMBO, opaque(0.4f)});
}

/** @brief Composite steps trap in primitive-only replay. */
inline void case_recipe_composite_in_primitive_steps() {
  run_invalid_recipe_step({Solids::Op::GYRO});
}

/** @brief A relax step cannot specify both a bake and live iterations. */
inline void case_recipe_bake_live_iterations() {
  const MeshOps::RelaxBake BAKE{};
  run_invalid_recipe_step({Solids::Op::RELAX, opaque(1.0f), 0.0f, &BAKE});
}

/** @brief A TRUNCATE step requires a positive depth. */
inline void case_apply_step_truncate_no_depth() {
  run_invalid_recipe_step({Solids::Op::TRUNCATE, opaque(0.0f)});
}

/** @brief An EXPAND step requires a positive amount. */
inline void case_apply_step_expand_no_amount() {
  run_invalid_recipe_step({Solids::Op::EXPAND, opaque(0.0f)});
}

/** @brief A SNUB step requires a positive inset. */
inline void case_apply_step_snub_no_inset() {
  run_invalid_recipe_step({Solids::Op::SNUB, opaque(0.0f)});
}

/** @brief A CHAMFER step requires a positive thickness. */
inline void case_apply_step_chamfer_no_thickness() {
  run_invalid_recipe_step({Solids::Op::CHAMFER, opaque(0.0f)});
}

/** @brief A bake-less RELAX step requires at least one iteration. */
inline void case_apply_step_relax_no_iterations() {
  run_invalid_recipe_step({Solids::Op::RELAX, opaque(0.0f)});
}

/** @brief A live RELAX count must fit in a signed int. */
inline void case_apply_step_relax_iterations_oob() {
  run_invalid_recipe_step({Solids::Op::RELAX, opaque(0x1p31f)});
}

/**
 * @brief Death case: a HANKIN step with no contact angle must trap.
 * @details A zero angle collapses every star point onto its corner.
 */
inline void case_apply_step_hankin_no_angle() {
  run_invalid_recipe_step({Solids::Op::HANKIN, opaque(0.0f)});
}

/** @brief A HANKIN contact angle above pi/2 must trap. */
inline void case_apply_step_hankin_angle_oob() {
  const float angle = std::nextafter(math::PI_F * 0.5f, math::PI_F);
  run_invalid_recipe_step({Solids::Op::HANKIN, opaque(angle)});
}

/**
 * @brief Death case: a BEVEL step with no depth must trap.
 * @details The composite lowers to ambo, truncate(t); a zero depth is a
 *          depthless truncate.
 */
inline void case_apply_step_bevel_no_depth() {
  static uint8_t a_buf[64 * 1024];
  static uint8_t b_buf[64 * 1024];
  Arena a(a_buf, sizeof(a_buf));
  Arena b(b_buf, sizeof(b_buf));
  const Solids::OpStep steps[] = {{Solids::Op::BEVEL, opaque(0.0f)}};
  const Solids::Recipe recipe = {opaque<uint8_t>(1), steps, 1};
  PolyMesh mesh = Solids::build_recipe(recipe, a, b);
  (void)mesh.vertices.size();
}

} // namespace hs_test::death_tests
