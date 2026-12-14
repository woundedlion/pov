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
#include "core/pattern/ribbon.h"
#include "core/pattern/polyhedron_quad_grid.h"

namespace Pattern {

/** @brief Scalar output of a spherical Truchet weave. */
enum class SphereTruchetOutput : uint8_t { RIBBONS, REGIONS, PHASE };

/** @brief Per-face symmetry mode of a spherical Truchet weave. */
enum class SphereTruchetSymmetry : uint8_t { SYMMETRIC, RANDOM };

/** @brief Structural breakwall ordering for symmetric spherical Truchet. */
enum class SphereTruchetStyle : uint8_t {
  FRAMED_MEDALLIONS,
  WOVEN_CORE,
  DIAGONAL_BRAIDS,
  SEEDED
};

/** @brief Passive spherical Truchet controls. */
struct SphereTruchetParams {
  constexpr bool operator==(const SphereTruchetParams &) const = default;

  float density = 4.0f; ///< Rounded cell count along each quad face edge.
  float weave = 0.5f;   ///< Fraction of tiles using over/under crossings.
  float seed = 0.0f;    ///< Rounded seed for deterministic tile orientation.
  float line_thickness = 0.10f; ///< Ribbon half-width in cell units.
  float line_softness = 0.03f;  ///< Ribbon and region fade width in cell units.
  float border = 0.0f;          ///< Trim width in ribbon radii.
  uint8_t profile =
      static_cast<uint8_t>(KnotworkProfile::SOLID); ///< Stroke profile.
  uint8_t material =
      static_cast<uint8_t>(KnotworkMaterial::PLAIN); ///< Palette finish.
  uint8_t solid =
      static_cast<uint8_t>(QuadGridSolid::CUBE); ///< Base polyhedron solid.
  uint8_t symmetry = static_cast<uint8_t>(
      SphereTruchetSymmetry::SYMMETRIC); ///< Face symmetry mode.
  uint8_t style = static_cast<uint8_t>(
      SphereTruchetStyle::FRAMED_MEDALLIONS); ///< Symmetric breakwall style.
  uint8_t output =
      static_cast<uint8_t>(SphereTruchetOutput::RIBBONS); ///< Scalar output.
};

/** @brief Analytic spherical Truchet arcs and weaves on a quad grid. */
struct SphereTruchet {
  using Coordinate = SphereDirection; ///< Admitted unit direction.
  using Params = SphereTruchetParams; ///< Grid, weave and stroke controls.

  using Sample = ribbon::Sample; ///< Visible ribbon layers.

  /** @brief Immutable prepared spherical Truchet controls. */
  struct Prepared {
    const QuadSolidTable *table = nullptr; ///< Cached solid table, null = cube.
    int cells_per_face = 4; ///< Integer subdivisions per quad face edge.
    float weave = 0.5f;     ///< Crossing-tile probability in [0, 1].
    uint32_t seed = 0;      ///< Orientation hash stream.
    float inner = 0.07f;    ///< Distance where inward fade starts.
    float outer = 0.10f;    ///< Ribbon half-width where coverage hits zero.
    float softness = 0.03f; ///< Region fade width in cell units.
    float border = 0.0f;    ///< Trim width in ribbon radii.
    KnotworkProfile profile = KnotworkProfile::SOLID;    ///< Stroke profile.
    KnotworkMaterial material = KnotworkMaterial::PLAIN; ///< Palette finish.
    SphereTruchetSymmetry symmetry =
        SphereTruchetSymmetry::SYMMETRIC; ///< Face symmetry mode.
    SphereTruchetStyle style =
        SphereTruchetStyle::FRAMED_MEDALLIONS; ///< Symmetric breakwall style.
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
      profile = static_cast<KnotworkProfile>(params.profile);
      material = static_cast<KnotworkMaterial>(params.material);
      border = params.border;
      softness = params.line_softness;
      inner = fmaxf(0.0f, outer - softness);
      symmetry = static_cast<SphereTruchetSymmetry>(params.symmetry);
      style = static_cast<SphereTruchetStyle>(params.style);
      output = static_cast<SphereTruchetOutput>(params.output);
    }
  };

  /** @brief Checks the finite bounded Truchet recipe.
   * @param params Truchet controls.
   * @return Whether preparation admits the recipe. */
  static bool valid(const Params &params) {
    return parameter_in_range(params.density, SPHERE_TRUCHET_DENSITY) &&
           parameter_in_range(params.weave, SPHERE_TRUCHET_WEAVE) &&
           parameter_in_range(params.seed, PATTERN_SEED) &&
           parameter_in_range(params.line_thickness,
                              SPHERE_TRUCHET_LINE_THICKNESS) &&
           parameter_in_range(params.line_softness,
                              SPHERE_TRUCHET_LINE_SOFTNESS) &&
           parameter_in_range(params.border, RIBBON_BORDER) &&
           params.profile <= static_cast<uint8_t>(KnotworkProfile::BEADED) &&
           params.material <=
               static_cast<uint8_t>(KnotworkMaterial::STITCHED) &&
           params.solid <=
               static_cast<uint8_t>(QuadGridSolid::DELTOIDAL_HEXECONTAHEDRON) &&
           params.symmetry <=
               static_cast<uint8_t>(SphereTruchetSymmetry::RANDOM) &&
           params.style <= static_cast<uint8_t>(SphereTruchetStyle::SEEDED) &&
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
    bool crossing = false;
    bool flip = false;
    if (prepared.symmetry == SphereTruchetSymmetry::SYMMETRIC) {
      // Fold cell orbits under quarter turns about the face center.
      const int n = prepared.cells_per_face;
      int qx = static_cast<int>(cell.cell_x);
      int qy = static_cast<int>(cell.cell_y);
      int rot = 0;
      if (n > 1) {
        const float cx =
            static_cast<float>(qx) - 0.5f * static_cast<float>(n - 1);
        const float cy =
            static_cast<float>(qy) - 0.5f * static_cast<float>(n - 1);
        if (cx >= 0.0f && cy < 0.0f) {
          rot = 1;
          const int tx = qx;
          qx = qy;
          qy = n - 1 - tx;
        } else if (cx > 0.0f && cy >= 0.0f) {
          rot = 2;
          qx = n - 1 - qx;
          qy = n - 1 - qy;
        } else if (cx <= 0.0f && cy > 0.0f) {
          rot = 3;
          const int tx = qx;
          qx = n - 1 - qy;
          qy = tx;
        }
      }
      const int rx = n - 1 - static_cast<int>(cell.cell_x);
      const int ry = n - 1 - static_cast<int>(cell.cell_y);
      const int sx = static_cast<int>(cell.cell_x) < rx
                         ? static_cast<int>(cell.cell_x)
                         : rx;
      const int sy = static_cast<int>(cell.cell_y) < ry
                         ? static_cast<int>(cell.cell_y)
                         : ry;
      const float max_ring = fmaxf(1.0f, 0.5f * static_cast<float>(n - 1));
      const float border_dist = static_cast<float>(sx < sy ? sx : sy);
      const float diag_dist = static_cast<float>(sx > sy ? sx - sy : sy - sx);

      const uint32_t cell_key =
          (static_cast<uint32_t>(qy) << 8u) | static_cast<uint32_t>(qx);
      const float orient_hash = math::hash01(cell_key, prepared.seed);
      flip = (orient_hash > 0.5f) != ((rot & 1) != 0);

      if (prepared.weave >= 1.0f) {
        crossing = true;
      } else if (prepared.weave > 0.0f) {
        const float inv_span = 1.0f / (max_ring + 1.0f);
        const float orbit_tie =
            (qx > qy ? 0.35f : (qx < qy ? 0.15f : 0.0f)) +
            0.08f * math::hash01(cell_key ^ 0x27d4eb2du, prepared.seed);
        float wall_rank = 0.0f;
        if (prepared.style == SphereTruchetStyle::FRAMED_MEDALLIONS) {
          const float score =
              border_dist + 0.45f * diag_dist * inv_span + orbit_tie;
          wall_rank = (score + 0.15f) / (max_ring + 0.85f);
        } else if (prepared.style == SphereTruchetStyle::WOVEN_CORE) {
          const float score = (max_ring - border_dist) +
                              0.45f * diag_dist * inv_span + orbit_tie;
          wall_rank = (score + 0.15f) / (max_ring + 0.85f);
        } else if (prepared.style == SphereTruchetStyle::DIAGONAL_BRAIDS) {
          const float score =
              diag_dist + 0.45f * border_dist * inv_span + orbit_tie;
          wall_rank = (score + 0.15f) / (max_ring + 0.85f);
        } else {
          wall_rank =
              math::hash01(cell_key ^ 0x9e3779b9u, prepared.seed ^ 0x517cc1b7u);
        }
        crossing = wall_rank <= prepared.weave;
      }
    } else {
      const uint32_t cell_key = (static_cast<uint32_t>(cell.face) << 16u) |
                                (static_cast<uint32_t>(cell.cell_y) << 8u) |
                                static_cast<uint32_t>(cell.cell_x);
      const float orient_hash = math::hash01(cell_key, prepared.seed);
      const float weave_hash =
          math::hash01(cell_key ^ 0x9e3779b9u, prepared.seed ^ 0x517cc1b7u);
      crossing = weave_hash < prepared.weave;
      flip = orient_hash > 0.5f;
    }

    const float fx = flip ? 1.0f - cell.fx : cell.fx;
    const float fy = cell.fy;
    const float inner = prepared.inner;
    const float outer = prepared.outer;
    const auto shade = [&](float distance, float t, float z,
                           ribbon::StrandProfile stroke) -> Sample {
      const float radius = outer * stroke.scale;
      float hole = 1.0f;
      float alpha = ribbon::coverage(prepared.profile, inner * stroke.scale,
                                     radius, distance, hole);
      const float d = hs::clamp(distance / radius, 0.0f, 1.0f);
      float value = prepared.output == SphereTruchetOutput::PHASE
                        ? t
                        : ribbon::value(prepared.profile, stroke, d, hole);
      if (alpha > 0.0f && (prepared.material != KnotworkMaterial::PLAIN ||
                           prepared.border > 0.0f))
        ribbon::finish(prepared.material, prepared.border, d, t, z, alpha,
                       value);
      return {value, alpha};
    };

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
      const float top_t = horizontal_over ? fx : fy;
      const float bottom_t = horizontal_over ? fy : fx;
      const float top_z = 1.0f - math::smooth_ramp(0.0f, 0.5f, d_under);
      const float bottom_z = math::smooth_ramp(0.0f, 0.5f, d_over) - 1.0f;
      const float dz = top_z - bottom_z;
      const auto stroke = ribbon::profile(prepared.profile, top_t);
      const auto top = shade(d_over, top_t, top_z, stroke);
      const auto bottom = shade(d_under, bottom_t, bottom_z,
                                ribbon::profile(prepared.profile, bottom_t));
      if (bottom.coverage <= 0.0f)
        return top;
      const float span = fmaxf(0.01f, outer * 0.65f);
      const float trans = ribbon::transmission(
          dz, d_over, inner * stroke.scale, outer * stroke.scale, 1.0f / span);
      return ribbon::compose(top.value, top.coverage, bottom.value,
                             bottom.coverage, dz, trans);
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

    float t = 0.0f;
    if (prepared.output == SphereTruchetOutput::PHASE ||
        prepared.material != KnotworkMaterial::PLAIN ||
        prepared.profile == KnotworkProfile::CALLIGRAPHIC ||
        prepared.profile == KnotworkProfile::BEADED) {
      const float angle = d0 <= d1 ? atan2f(fy, fx) : atan2f(dy1, dx1);
      t = hs::clamp(angle * (2.0f / math::PI_F), 0.0f, 1.0f);
    }
    return shade(d, t, 0.0f, ribbon::profile(prepared.profile, t));
  }
};

} // namespace Pattern
