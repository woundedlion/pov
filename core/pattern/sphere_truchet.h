/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_truchet.h
 * @brief Seam-free spherical Truchet arc and over/under weave patterns. */

#include <cmath>
#include <cstdint>

#include "core/math/cube_projection.h"
#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/pattern/field.h"

namespace Pattern {

/** @brief Scalar output of a spherical Truchet weave. */
enum class SphereTruchetOutput : uint8_t { RIBBONS, REGIONS, PHASE };

/** @brief Passive spherical Truchet controls. */
struct SphereTruchetParams {
  constexpr bool operator==(const SphereTruchetParams &) const = default;

  float density = 4.0f; ///< Rounded cell count along each cube face edge.
  float weave = 0.5f;   ///< Fraction of tiles using over/under crossings.
  float seed = 0.0f;    ///< Rounded seed for deterministic tile orientation.
  float line_thickness = 0.10f; ///< Ribbon half-width in cell units.
  float line_softness = 0.03f;  ///< Ribbon fade width in cell units.
  uint8_t output =
      static_cast<uint8_t>(SphereTruchetOutput::RIBBONS); ///< Scalar output.
};

/** @brief Analytic spherical Truchet arcs and weaves on an equiangular cube. */
struct SphereTruchet {
  using Coordinate = SphereDirection; ///< Admitted unit direction.
  using Params = SphereTruchetParams; ///< Grid, weave and stroke controls.

  /** @brief Immutable prepared spherical Truchet controls. */
  struct Prepared {
    int cells_per_face = 4;      ///< Integer subdivisions per cube face edge.
    float weave = 0.5f;          ///< Crossing-tile probability in [0, 1].
    uint32_t seed = 0;           ///< Orientation hash stream.
    float line_thickness = 0.1f; ///< Ribbon half-width in cell units.
    float line_softness = 0.03f; ///< Ribbon fade width in cell units.
    SphereTruchetOutput output =
        SphereTruchetOutput::RIBBONS; ///< Scalar output.

    /** @brief Constructs default prepared controls. */
    Prepared() = default;
    /** @brief Validates and prepares Truchet controls.
     * @param params Passive Truchet controls. */
    explicit Prepared(const Params &params) {
      HS_CHECK(valid(params), "sphere truchet: invalid parameters");
      cells_per_face = static_cast<int>(lroundf(params.density));
      weave = params.weave;
      seed = static_cast<uint32_t>(lroundf(params.seed));
      line_thickness = params.line_thickness;
      line_softness = params.line_softness;
      output = static_cast<SphereTruchetOutput>(params.output);
    }
  };

  /** @brief Checks the finite bounded Truchet recipe.
   * @param params Truchet controls.
   * @return Whether preparation admits the recipe. */
  static bool valid(const Params &params) {
    return parameter_in_range(params.density, SPHERE_TRUCHET_DENSITY) &&
           parameter_in_range(params.weave, SPHERE_TRUCHET_WEAVE) &&
           parameter_in_range(params.seed, SPHERE_CELL_SEED) &&
           parameter_in_range(params.line_thickness,
                              SPHERE_TRUCHET_LINE_THICKNESS) &&
           parameter_in_range(params.line_softness,
                              SPHERE_TRUCHET_LINE_SOFTNESS) &&
           params.output <= static_cast<uint8_t>(SphereTruchetOutput::PHASE);
  }

  /** @brief Resolves immutable Truchet controls.
   * @param params Truchet controls.
   * @return Prepared Truchet pattern. */
  static Prepared prepare(const Params &params) { return Prepared(params); }

  /** @brief Samples ribbons, regions or strand phase on the unit sphere.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable Truchet controls.
   * @return Scalar in [-1, 1]. */
  HS_HOT_INLINE static float sample(const Coordinate &coordinate,
                                    const Prepared &prepared) {
    const math::CubeGridSample cell = math::project_equiangular_cube_grid(
        coordinate.value(), prepared.cells_per_face);
    const uint32_t cell_key = (static_cast<uint32_t>(cell.face) << 16u) |
                              (static_cast<uint32_t>(cell.cell_y) << 8u) |
                              static_cast<uint32_t>(cell.cell_x);
    const float orient_hash = math::hash01(cell_key, prepared.seed);
    const float weave_hash =
        math::hash01(cell_key ^ 0x9e3779b9u, prepared.seed ^ 0x517cc1b7u);
    const bool crossing = weave_hash < prepared.weave;

    float fx = orient_hash > 0.5f ? 1.0f - cell.fx : cell.fx;
    const float fy = cell.fy;
    const float edge0 = prepared.line_thickness;
    const float edge1 = prepared.line_thickness + prepared.line_softness;

    if (crossing) {
      // Face parity offsets make H/V over-under alternate across all 12 cube
      // edges for even densities, accounting for u/v swaps on +-Y boundaries.
      static constexpr uint8_t FACE_PARITY[6] = {0, 0, 0, 0, 1, 1};
      const bool horizontal_over =
          ((cell.cell_x + cell.cell_y + FACE_PARITY[cell.face]) & 1u) == 0u;
      const float d_over = fabsf((horizontal_over ? fy : fx) - 0.5f);
      const float d_under = fabsf((horizontal_over ? fx : fy) - 0.5f);
      if (prepared.output == SphereTruchetOutput::REGIONS) {
        const float signed_dist = fminf(d_over, d_under) * 2.0f - 0.5f;
        return bounded_scalar(signed_dist * 2.0f);
      }
      const float over_mask = 1.0f - math::smooth_ramp(edge0, edge1, d_over);
      const float clear_span = fmaxf(0.05f, 0.5f - edge1);
      const float under_progress =
          1.0f - fmaxf(0.0f, d_over - edge1) / clear_span;
      const float under_mask =
          (1.0f - math::smooth_ramp(edge0, edge1, d_under)) *
          math::underpass_alpha(under_progress, 0.35f);
      const float ribbon = fmaxf(over_mask, under_mask);
      if (prepared.output == SphereTruchetOutput::PHASE) {
        const float strand_t = horizontal_over ? fx : fy;
        const float under_t = horizontal_over ? fy : fx;
        const float phase = over_mask >= under_mask ? strand_t : under_t;
        return bounded_scalar((2.0f * phase - 1.0f) * ribbon);
      }
      return bounded_scalar(2.0f * ribbon - 1.0f);
    }

    const float r0 = sqrtf(fx * fx + fy * fy);
    const float dx1 = 1.0f - fx;
    const float dy1 = 1.0f - fy;
    const float r1 = sqrtf(dx1 * dx1 + dy1 * dy1);
    const float d0 = fabsf(r0 - 0.5f);
    const float d1 = fabsf(r1 - 0.5f);
    const float d = fminf(d0, d1);

    if (prepared.output == SphereTruchetOutput::REGIONS) {
      const bool inside = r0 < 0.5f || r1 < 0.5f;
      const float sign = inside ? 1.0f : -1.0f;
      const float fade = math::smooth_ramp(0.0f, edge1, d);
      return bounded_scalar(sign * fade);
    }

    const float ribbon = 1.0f - math::smooth_ramp(edge0, edge1, d);
    if (prepared.output == SphereTruchetOutput::PHASE) {
      const float angle = d0 <= d1 ? atan2f(fy, fx) : atan2f(dy1, dx1);
      const float phase = angle * (2.0f / math::PI_F);
      return bounded_scalar((2.0f * phase - 1.0f) * ribbon);
    }
    return bounded_scalar(2.0f * ribbon - 1.0f);
  }
};

} // namespace Pattern
