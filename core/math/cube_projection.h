/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file cube_projection.h
 * @brief Raw and equiangular cube-face coordinates, cell grids, and D4 folding. */

#include <cstdint>

#include "core/math/vector.h"

namespace math {
/** @brief Cube face and unnormalized local coordinates. */
struct CubeFaceProjection {
  int face;    ///< Face index in +X, -X, +Y, -Y, +Z, -Z order.
  float u;     ///< Horizontal numerator; divide by major for [-1, 1].
  float v;     ///< Vertical numerator; divide by major for [-1, 1].
  float major; ///< Dominant component magnitude.
};

/** @brief Projects a direction onto its dominant cube face.
 * @param direction Finite direction; zero returns a zero major magnitude.
 * @return Raw face coordinates, with X then Y winning equal-magnitude ties. */
HS_HOT_INLINE inline CubeFaceProjection
project_cube_face(const Vector &direction) {
  const float ax = fabsf(direction.x);
  const float ay = fabsf(direction.y);
  const float az = fabsf(direction.z);
  if (ax >= ay && ax >= az)
    return {direction.x >= 0.0f ? 0 : 1,
            direction.x >= 0.0f ? direction.z : -direction.z, direction.y, ax};
  if (ay >= az)
    return {direction.y >= 0.0f ? 2 : 3, direction.x,
            direction.y >= 0.0f ? direction.z : -direction.z, ay};
  return {direction.z >= 0.0f ? 4 : 5,
          direction.z >= 0.0f ? direction.x : -direction.x, direction.y, az};
}

/** @brief Unnormalized inverse of project_cube_face().
 * @param face Cube face in +X, -X, +Y, -Y, +Z, -Z order.
 * @param u Horizontal face coordinate in [-1, 1].
 * @param v Vertical face coordinate in [-1, 1].
 * @return Cube surface point on the selected face. */
HS_HOT_INLINE constexpr Vector cube_face_point(int face, float u, float v) {
  switch (face) {
  case 0:
    return {1.0f, v, u};
  case 1:
    return {-1.0f, v, -u};
  case 2:
    return {u, 1.0f, v};
  case 3:
    return {u, -1.0f, -v};
  case 4:
    return {u, v, 1.0f};
  default:
    return {-u, v, -1.0f};
  }
}

/** @brief Point on the unit square [0, 1]^2. */
struct UnitSquarePoint {
  float u; ///< Horizontal coordinate in [0, 1].
  float v; ///< Vertical coordinate in [0, 1].
};

/** @brief Cube face with equiangular coordinates in [0, 1]^2. */
struct EquiangularCubeFace {
  uint8_t face; ///< Face index in +X, -X, +Y, -Y, +Z, -Z order.
  float u;      ///< Horizontal equiangular coordinate in [0, 1].
  float v;      ///< Vertical equiangular coordinate in [0, 1].
  float major;  ///< Dominant component magnitude.
};

/** @brief Integer cell and local coordinates on an equiangular cubed sphere. */
struct CubeGridSample {
  uint8_t face;    ///< Face index in [0, 6).
  uint16_t cell_x; ///< Cell column in [0, cells_per_face).
  uint16_t cell_y; ///< Cell row in [0, cells_per_face).
  float fx;        ///< Local horizontal cell coordinate in [0, 1].
  float fy;        ///< Local vertical cell coordinate in [0, 1].
  float major;     ///< Dominant component magnitude.
};

/** @brief Maps a gnomonic face ratio in [-1, 1] to an equiangular coordinate.
 * @details Odd polynomial approximation of `(4 / pi) * atan(t)` that is exact
 *          at -1, 0 and 1, preserving cube-edge alignment without `atanf`.
 * @param ratio Gnomonic ratio `coord / major`.
 * @return Equiangular coordinate in [-1, 1]. */
HS_HOT_INLINE constexpr float equiangular_cube_coord(float ratio) {
  const float t = ratio < -1.0f ? -1.0f : (ratio > 1.0f ? 1.0f : ratio);
  const float t2 = t * t;
  return t * (1.2732395f + t2 * (-0.3982f + 0.1249605f * t2));
}

/** @brief Projects a direction onto its dominant cube face in equiangular [0, 1]^2.
 * @param direction Finite direction; zero returns the face-0 center.
 * @return Face index, equiangular unit-square coordinates and major magnitude. */
HS_HOT_INLINE inline EquiangularCubeFace
project_equiangular_cube_face(const Vector &direction) {
  const CubeFaceProjection proj = project_cube_face(direction);
  if (proj.major < 0x1p-126f) [[unlikely]] {
    if (proj.major == 0.0f)
      return {0, 0.5f, 0.5f, 0.0f};
    const float eu = equiangular_cube_coord(proj.u / proj.major);
    const float ev = equiangular_cube_coord(proj.v / proj.major);
    return {static_cast<uint8_t>(proj.face), 0.5f * (eu + 1.0f),
            0.5f * (ev + 1.0f), proj.major};
  }
  const float inv_major = 1.0f / proj.major;
  const float eu = equiangular_cube_coord(proj.u * inv_major);
  const float ev = equiangular_cube_coord(proj.v * inv_major);
  return {static_cast<uint8_t>(proj.face), 0.5f * (eu + 1.0f),
          0.5f * (ev + 1.0f), proj.major};
}

/** @brief Folds a unit-square point into the fundamental D4 eighth-triangle.
 * @details Maps every cube edge to `(min(s, 1 - s), 0)`, making edge values
 *          invariant under edge reversal and quarter-turn axis swaps.
 * @param u Horizontal unit-square coordinate in [0, 1].
 * @param v Vertical unit-square coordinate in [0, 1].
 * @return Folded point with `0 <= v <= u <= 0.5`. */
HS_HOT_INLINE constexpr UnitSquarePoint fold_unit_square_d4(float u, float v) {
  float fu = u < 1.0f - u ? u : 1.0f - u;
  float fv = v < 1.0f - v ? v : 1.0f - v;
  if (fu < fv)
    return {fv, fu};
  return {fu, fv};
}

/** @brief Integer cell and local coordinates on a subdivided unit square. */
struct UnitSquareCell {
  uint16_t cell_x; ///< Cell column.
  uint16_t cell_y; ///< Cell row.
  float fx;        ///< Local horizontal coordinate in [0, 1].
  float fy;        ///< Local vertical coordinate in [0, 1].
};

/** @brief Subdivides a unit square into a regular grid.
 * @param u Horizontal face coordinate in [0, 1].
 * @param v Vertical face coordinate in [0, 1].
 * @param cells_per_face Cell count along each face edge in [1, 65536].
 * @return Cell and local coordinates, with the upper edge in the last cell. */
HS_HOT_INLINE inline UnitSquareCell unit_square_cell(float u, float v,
                                                     int cells_per_face) {
  HS_AUDIT_CHECK(cells_per_face >= 1 && cells_per_face <= 65536);
  const float n = static_cast<float>(cells_per_face);
  const float gx = u * n;
  const float gy = v * n;
  int ix = static_cast<int>(gx);
  int iy = static_cast<int>(gy);
  if (ix >= cells_per_face)
    ix = cells_per_face - 1;
  if (ix < 0)
    ix = 0;
  if (iy >= cells_per_face)
    iy = cells_per_face - 1;
  if (iy < 0)
    iy = 0;
  return {static_cast<uint16_t>(ix), static_cast<uint16_t>(iy),
          gx - static_cast<float>(ix), gy - static_cast<float>(iy)};
}

/** @brief Samples an integer-subdivided equiangular cubed-sphere grid.
 * @param direction Finite direction.
 * @param cells_per_face Cell count along each face edge in [1, 65536].
 * @return Face index, integer cell indices, local cell coordinates and major. */
HS_HOT_INLINE inline CubeGridSample
project_equiangular_cube_grid(const Vector &direction, int cells_per_face) {
  const EquiangularCubeFace face = project_equiangular_cube_face(direction);
  const auto cell = unit_square_cell(face.u, face.v, cells_per_face);
  return {face.face, cell.cell_x, cell.cell_y, cell.fx, cell.fy, face.major};
}
} // namespace math
