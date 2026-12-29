/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Shared basis, mesh and effect fixtures for death cases. */

#include "tests/death/context.h"

namespace hs_test::death_tests {

/** @brief Occupies the remaining event slots.
 * @param timeline Timeline to fill. */
inline void death_fill_timeline(Timeline &timeline) {
  static float sink = 0.0f;
  while (Timeline::remaining() > 0)
    timeline.add(0, Animation::Transition(sink, 1.0f, 10, math::ease_linear));
}

/** @brief Identity basis for fail-fast fixtures. */
inline constexpr math::Basis DEATH_IDENTITY_BASIS{math::X_AXIS, math::Y_AXIS,
                                                  math::Z_AXIS};

/** @brief Unit-axis triangle vertices. */
inline constexpr math::Vector DEATH_TRIANGLE_VERTICES[] = {
    math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
/** @brief Unit-axis triangle winding. */
inline constexpr uint16_t DEATH_TRIANGLE_INDICES[] = {0, 1, 2};

/**
 * @brief Fills an evenly spaced vertex ring at colatitude 0.6 rad about +Y.
 * @param verts Receives @p n unit vertices.
 * @param n Ring vertex count.
 */
inline void death_cap_ring(math::Vector *verts, int n) {
  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 1, 0));
  for (int i = 0; i < n; ++i) {
    const float a = (2.0f * math::PI_F * i) / n;
    verts[i] = (basis.v * cosf(0.6f) +
                (basis.u * cosf(a) + basis.w * sinf(a)) * sinf(0.6f))
                   .normalized();
  }
}

/** @brief Binds a single axis triangle in the supplied arena.
 * @param mesh Receives the triangle.
 * @param arena Owns its vertex and face storage. */
inline void build_death_triangle(MeshState &mesh, Arena &arena) {
  mesh.vertices.bind(arena, 3);
  for (const auto &vertex : DEATH_TRIANGLE_VERTICES)
    mesh.vertices.push_back(vertex);
  mesh.face_counts.bind(arena, 1);
  mesh.face_counts.push_back(3);
  mesh.face_offsets.bind(arena, 1);
  mesh.face_offsets.push_back(0);
  mesh.faces.bind(arena, 3);
  for (uint16_t index : DEATH_TRIANGLE_INDICES)
    mesh.faces.push_back(index);
}

/**
 * @brief Concrete Effect for the canvas death cases.
 * @details Defaults to 32x16 and exposes register_param directly.
 *          reg registers a float over [0, 1].
 */
struct DeathEffect : public hs_test::StubEffect {
  using Effect::register_param;
  /**
   * @brief Constructs the effect at the requested resolution.
   * @param width Canvas width in pixels.
   * @param height Canvas height in pixels.
   */
  DeathEffect(int width = 32, int height = 16) : StubEffect(width, height) {}
  /**
   * @brief Constructs the effect with construction-time flags.
   * @param width Canvas width in pixels.
   * @param height Canvas height in pixels.
   * @param cfg Effect flags, as a pipeline's pipeline_config() folds them.
   */
  DeathEffect(int width, int height, EffectConfig cfg)
      : StubEffect(width, height, cfg) {}
  /**
   * @brief Registers a float over the unit range.
   * @param n Parameter name.
   * @param p Pointer to the backing float storage.
   */
  void reg(const char *n, float *p) { register_param(n, p, 0.0f, 1.0f); }
  /** @brief Registers floating options for admission checks.
   * @param p Backing storage.
   * @param options Option labels.
   * @param count Number of options. */
  void reg_float_options(float *p, const char *const *options, int count) {
    register_param("options", p,
                   ParamSpec<float>{.options = options, .option_count = count});
  }
  /** @brief Registers a typed enum with the requested option count.
   * @tparam Enum Enum storage type.
   * @param p Backing storage.
   * @param count Number of options. */
  template <typename Enum> void reg_enum(Enum *p, int count) {
    static constexpr const char *OPTIONS[] = {"zero"};
    register_param("enum", p, OPTIONS, nullptr, count);
  }
  /**
   * @brief Registers an integer parameter, exposing register_int_param.
   * @tparam Integer Integer storage type.
   * @param n Parameter name.
   * @param p Pointer to the backing integer storage.
   * @param min Minimum value, inclusive.
   * @param max Maximum value, inclusive.
   */
  template <typename Integer>
  void reg_int(const char *n, Integer *p, int min, int max) {
    register_int_param(n, p, min, max);
  }
};

} // namespace hs_test::death_tests
