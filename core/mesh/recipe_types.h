/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file recipe_types.h
 * @brief The recipe model: the authored Conway operator set, one authored step,
 *        and the chain of steps that generates a registry solid.
 */

#include <cstddef>
#include <cstdint>

#include "core/mesh/base_mesh.h"

namespace MeshOps {
struct RelaxBake;
}

namespace Solids {

/**
 * @brief Authored Conway operator, including the composite ops.
 * @details Authored recipes keep the composite; expand_to_primitives() lowers
 * it.
 */
enum class Op : uint8_t {
  TRUNCATE, ///< Cuts off vertices to form faces.
  EXPAND,   ///< Separates faces and bridges the gaps.
  SNUB,     ///< Rotates separated faces and triangulates the gaps.
  CHAMFER,  ///< Bevels edges to form faces.
  HANKIN,   ///< Divides faces into Hankin star and filler polygons.
  RELAX,    ///< Smooths vertex positions while preserving connectivity.
  KIS,      ///< Raises a pyramid over each face.
  DUAL,     ///< Exchanges faces and vertices.
  AMBO,     ///< Rectifies to the edge midpoints.
  BEVEL,    ///< Rectifies, then truncates or rectifies again at the midpoint.
  GYRO,     ///< Dual of a snub.
  META,     ///< Rectifies, dualizes, then raises face pyramids.
  NEEDLE,   ///< Raises face pyramids on the dual.
  ZIP       ///< Dual of the face-pyramid mesh.
};

/**
 * @brief Lowercase name of an authored Conway operator.
 * @param op Authored operator.
 * @return Static operator name, or "?" for an invalid value.
 */
constexpr const char *op_name(Op op) {
  switch (op) {
  case Op::TRUNCATE:
    return "truncate";
  case Op::EXPAND:
    return "expand";
  case Op::SNUB:
    return "snub";
  case Op::CHAMFER:
    return "chamfer";
  case Op::HANKIN:
    return "hankin";
  case Op::RELAX:
    return "relax";
  case Op::KIS:
    return "kis";
  case Op::DUAL:
    return "dual";
  case Op::AMBO:
    return "ambo";
  case Op::BEVEL:
    return "bevel";
  case Op::GYRO:
    return "gyro";
  case Op::META:
    return "meta";
  case Op::NEEDLE:
    return "needle";
  case Op::ZIP:
    return "zip";
  }
  return "?";
}

/** Number of Op enumerators; ZIP is the last. */
inline constexpr size_t OP_COUNT = static_cast<size_t>(Op::ZIP) + 1;

/**
 * @brief One authored step in a recipe's op chain.
 */
struct OpStep {
  Op op; /**< Operator applied at this step. */
  /**
   * @brief t / contact angle (radians) / RELAX iterations.
   * @details Must be zero on a RELAX step carrying a `bake`. A bake-less
   * RELAX step must name at least one iteration.
   */
  float param = 0.0f;
  float twist = 0.0f; /**< SNUB face rotation, radians. */
  /**
   * @brief RELAX bake used by this step; null replays `param` live iterations.
   * @details When set, every replay of the step resolves through the baked
   * mesh. Left null for a relax on a mesh with no bake.
   */
  const MeshOps::RelaxBake *bake = nullptr;
};

/**
 * @brief Declarative op chain for generating a solid.
 * @details Authored recipes are the source of truth for Islamic star-pattern geometry.
 */
struct Recipe {
  uint8_t seed;        /**< simple_registry index of the base solid. */
  const OpStep *steps; /**< Authored op chain, applied left to right. */
  uint8_t count;       /**< Number of steps. */
};

/**
 * @brief Builds a recipe whose count is deduced from its step array.
 * @tparam N Step count; at most UINT8_MAX.
 * @param seed simple_registry index of the base solid.
 * @param steps Op chain; must outlive the recipe.
 * @return Recipe over @p steps.
 */
template <size_t N>
constexpr Recipe make_recipe(uint8_t seed, const OpStep (&steps)[N]) {
  static_assert(N <= UINT8_MAX);
  return {seed, steps, static_cast<uint8_t>(N)};
}

/**
 * @brief Builds a recipe on a named base mesh.
 * @tparam N Step count; at most UINT8_MAX.
 * @param seed Base solid; must be a simple_registry entry.
 * @param steps Op chain; must outlive the recipe.
 * @return Recipe over @p steps.
 */
template <size_t N>
constexpr Recipe make_recipe(BaseMesh seed, const OpStep (&steps)[N]) {
  return make_recipe(static_cast<uint8_t>(seed), steps);
}

} // namespace Solids
