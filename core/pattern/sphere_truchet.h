/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file sphere_truchet.h
 * @brief Seam-free spherical Truchet arc and over/under weave patterns. */

#include <cmath>
#include <cstdint>

#include "core/math/scalar_kernels.h"
#include "core/math/scalar_noise.h"
#include "core/pattern/field.h"
#include "core/pattern/polyhedron_quad_grid.h"

namespace Pattern {

/** @brief Scalar output of a spherical Truchet weave. */
enum class SphereTruchetOutput : uint8_t { RIBBONS, REGIONS, PHASE };

/** @brief Per-face symmetry mode of a spherical Truchet weave. */
enum class SphereTruchetSymmetry : uint8_t { SYMMETRIC, RANDOM };

/** @brief Passive spherical Truchet controls. */
struct SphereTruchetParams {
  constexpr bool operator==(const SphereTruchetParams &) const = default;

  float density = 4.0f; ///< Rounded cell count along each quad face edge.
  float weave = 0.5f;   ///< Fraction of tiles using over/under crossings.
  float seed = 0.0f;    ///< Rounded seed for deterministic tile orientation.
  float line_thickness = 0.10f; ///< Ribbon half-width in cell units.
  float line_softness = 0.03f;  ///< Ribbon and region fade width in cell units.
  uint8_t solid =
      static_cast<uint8_t>(QuadGridSolid::CUBE); ///< Base polyhedron solid.
  uint8_t symmetry = static_cast<uint8_t>(
      SphereTruchetSymmetry::SYMMETRIC); ///< Face symmetry mode.
  uint8_t output =
      static_cast<uint8_t>(SphereTruchetOutput::RIBBONS); ///< Scalar output.
};

/** @brief Analytic spherical Truchet arcs and weaves on a quad grid. */
struct SphereTruchet {
  using Coordinate = SphereDirection; ///< Admitted unit direction.
  using Params = SphereTruchetParams; ///< Grid, weave and stroke controls.

  /** @brief Field value and alpha coverage sampled from a Truchet cell. */
  struct Sample {
    float value;    ///< Field value in [0, 1].
    float coverage; ///< Alpha coverage in [0, 1].
  };

  /** @brief Immutable prepared spherical Truchet controls. */
  struct Prepared {
    const QuadSolidTable *table = nullptr; ///< Cached solid table, null = cube.
    int cells_per_face = 4; ///< Integer subdivisions per quad face edge.
    float weave = 0.5f;     ///< Crossing-tile probability in [0, 1].
    uint32_t seed = 0;      ///< Orientation hash stream.
    float inner = 0.07f;    ///< Distance where inward fade starts.
    float outer = 0.10f;    ///< Ribbon half-width where coverage hits zero.
    float softness = 0.03f; ///< Region fade width in cell units.
    SphereTruchetSymmetry symmetry =
        SphereTruchetSymmetry::SYMMETRIC; ///< Face symmetry mode.
    SphereTruchetOutput output =
        SphereTruchetOutput::RIBBONS; ///< Scalar output.

    /** @brief Constructs default prepared controls. */
    Prepared() = default;
    /** @brief Validates and prepares Truchet controls.
     * @param params Passive Truchet controls. */
    explicit Prepared(const Params &params) {
      HS_CHECK(valid(params), "sphere truchet: invalid parameters");
      table = quad_solid_table(static_cast<QuadGridSolid>(params.solid));
      cells_per_face = static_cast<int>(lroundf(params.density));
      weave = params.weave;
      seed = static_cast<uint32_t>(lroundf(params.seed));
      outer = params.line_thickness;
      softness = params.line_softness;
      inner = fmaxf(0.0f, outer - softness);
      symmetry = static_cast<SphereTruchetSymmetry>(params.symmetry);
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
           params.solid <=
               static_cast<uint8_t>(QuadGridSolid::DELTOIDAL_HEXECONTAHEDRON) &&
           params.symmetry <=
               static_cast<uint8_t>(SphereTruchetSymmetry::RANDOM) &&
           params.output <= static_cast<uint8_t>(SphereTruchetOutput::PHASE);
  }

  /** @brief Resolves immutable Truchet controls.
   * @param params Truchet controls.
   * @return Prepared Truchet pattern. */
  static Prepared prepare(const Params &params) { return Prepared(params); }

  /** @brief Samples ribbons, regions or strand phase and coverage on the sphere.
   * @param coordinate Admitted unit direction.
   * @param prepared Immutable Truchet controls.
   * @return Field value and alpha coverage, each in [0, 1]. */
  HS_HOT_INLINE static Sample sample(const Coordinate &coordinate,
                                     const Prepared &prepared) {
    const QuadGridSample cell = project_quad_solid_grid(
        coordinate.value(), prepared.table, prepared.cells_per_face);
    uint32_t cell_key;
    bool mirror_flip = false;
    if (prepared.symmetry == SphereTruchetSymmetry::SYMMETRIC) {
      const int n = prepared.cells_per_face;
      const int ix = static_cast<int>(cell.cell_x);
      const int iy = static_cast<int>(cell.cell_y);
      const int rx = n - 1 - ix;
      const int ry = n - 1 - iy;
      const int sx = ix < rx ? ix : rx;
      const int sy = iy < ry ? iy : ry;
      const int a = sx < sy ? sx : sy;
      const int b = sx < sy ? sy : sx;
      cell_key = (static_cast<uint32_t>(b) << 8u) | static_cast<uint32_t>(a);
      mirror_flip = (ix > rx) != (iy > ry);
    } else {
      cell_key = (static_cast<uint32_t>(cell.face) << 16u) |
                 (static_cast<uint32_t>(cell.cell_y) << 8u) |
                 static_cast<uint32_t>(cell.cell_x);
    }
    const float orient_hash = math::hash01(cell_key, prepared.seed);
    const float weave_hash =
        math::hash01(cell_key ^ 0x9e3779b9u, prepared.seed ^ 0x517cc1b7u);
    const bool crossing = weave_hash < prepared.weave;

    const bool flip = (orient_hash > 0.5f) != mirror_flip;
    const float fx = flip ? 1.0f - cell.fx : cell.fx;
    const float fy = cell.fy;
    const float inner = prepared.inner;
    const float outer = prepared.outer;
    const float inv_outer = outer > 1.0e-4f ? 1.0f / outer : 0.0f;

    const auto region = [&](bool inside, float distance) {
      const int face_offset = cell.region_parity & prepared.cells_per_face;
      const bool odd = ((cell.cell_x + cell.cell_y + face_offset) & 1u) != 0u;
      const float fade = math::smooth_ramp(0.0f, prepared.softness, distance);
      return Sample{inside != odd ? 0.5f + 0.5f * fade : 0.5f - 0.5f * fade,
                    1.0f};
    };

    if (crossing) {
      const bool horizontal_over =
          ((cell.cell_x + cell.cell_y + cell.parity) & 1u) == 0u;
      const float d_over = fabsf((horizontal_over ? fy : fx) - 0.5f);
      const float d_under = fabsf((horizontal_over ? fx : fy) - 0.5f);
      if (prepared.output == SphereTruchetOutput::REGIONS) {
        const bool inside = (cell.fx > 0.5f) == (cell.fy > 0.5f);
        return region(inside, fminf(d_over, d_under));
      }
      const float over_alpha = 1.0f - math::smooth_ramp(inner, outer, d_over);
      const float rim = fminf(outer, 0.45f);
      const float clear_span = fmaxf(0.05f, 0.5f - rim);
      const float under_progress =
          1.0f - fmaxf(0.0f, d_over - rim) / clear_span;
      const float under_alpha =
          (1.0f - math::smooth_ramp(inner, outer, d_under)) *
          math::underpass_alpha(under_progress, 0.35f);
      const float coverage = fmaxf(over_alpha, under_alpha);
      if (prepared.output == SphereTruchetOutput::PHASE) {
        const float strand_t = horizontal_over ? fx : fy;
        const float under_t = horizontal_over ? fy : fx;
        const float phase = over_alpha >= under_alpha ? strand_t : under_t;
        return {hs::clamp(phase, 0.0f, 1.0f), coverage};
      }
      const float d_active = over_alpha >= under_alpha ? d_over : d_under;
      const float core =
          1.0f - 0.25f * hs::clamp(d_active * inv_outer, 0.0f, 1.0f);
      return {core, coverage};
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
      return region(inside != flip, d);
    }

    const float coverage = 1.0f - math::smooth_ramp(inner, outer, d);
    if (prepared.output == SphereTruchetOutput::PHASE) {
      const float angle = d0 <= d1 ? atan2f(fy, fx) : atan2f(dy1, dx1);
      const float phase = angle * (2.0f / math::PI_F);
      return {hs::clamp(phase, 0.0f, 1.0f), coverage};
    }
    const float core = 1.0f - 0.25f * hs::clamp(d * inv_outer, 0.0f, 1.0f);
    return {core, coverage};
  }
};

} // namespace Pattern
