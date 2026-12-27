/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Includes and basis helpers shared by the SDF test sections.
 */

#include <algorithm>
#include <array>
#include <cstdio>

#include "core/render/sdf.h"
#include "core/render/sdf/ring_knots.h"
#include "core/mesh/solids.h"
#include "core/render/sdf/volume.h"
#include "core/render/sdf/face_class_bake.h"
#include "core/render/scan.h"
#include "core/math/geometry.h"
#include "tests/prepared_face_test_access.h"
#include "tests/vec_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

#include <cfloat>
#include <cmath>
#include <cstring>
#include <iterator>
#include <limits>
#include <numbers>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace hs_test::sdf_tests {

/**
 * @brief Builds the canonical equator-facing basis: v = +Y, u = +X, w = +Z.
 * @return A Basis oriented so its pole points along +Y.
 */
inline math::Basis equator_basis() {
  return math::Basis{math::Vector(1, 0, 0), math::Vector(0, 1, 0),
                     math::Vector(0, 0, 1)};
}

/** @brief Unit-sphere point at basis-relative spherical angles.
 * @param basis Frame with pole v and zero-azimuth axis u.
 * @param polar Angle from v in radians.
 * @param azimuth Angle from u toward w in radians.
 * @return Cartesian unit-sphere point. */
inline math::Vector basis_point(const math::Basis &basis, float polar,
                                float azimuth) {
  return basis.v * cosf(polar) +
         (basis.u * cosf(azimuth) + basis.w * sinf(azimuth)) * sinf(polar);
}

} // namespace hs_test::sdf_tests
