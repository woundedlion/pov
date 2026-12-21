/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
// FastNoiseLite configuration for Holosphere. First-party: the only file in
// core/vendor/ that is not upstream.
//
// PATCH RECORD — FastNoiseLite.h is upstream 1.1.1 plus seven in-tree edits, and
// this file carries an eighth. Dropping the config include, guards, HS_O3_FN
// placement, or platform include can fail silently; dropping the raw-path
// additions fails to compile at their callers. All eight are pinned by
// tests/check_vendor_patches.cmake (CTest: unit_vendor_patches):
//   - the `#include "FastNoiseLite_config.h"` that pulls in this file
//   - four FASTNOISELITE_ONLY_OPENSIMPLEX2 guards (both
//     GenNoiseSingle overloads, vector-noise dispatch, single-octave equality)
//   - selective-O3 code placement and mutable 3D gradient lookup storage
//   - raw-octave paths used by first-party basis and derivative policies
//   - semantic equality for 3D single-octave sampler inputs
//   - an ITCM raw vector-noise path with a two-pass unroll pragma
//     and GradientResidualSign shared with scalar OpenSimplex2 noise
//   - analytic raw OpenSimplex2 gradients, with value and reference APIs
//     and selective inlining of qualified unit-default samples
//     with a caller-selected unrolled unit-gradient kernel
//   - the `#include "core/platform/platform.h"` that supplies HS_O3_FN
//
// HS_O3_FN comes from core/platform/platform.h. Version bumps must preserve
// the configured patches.
#pragma once

/**
 * @file FastNoiseLite_config.h
 * @brief Build configuration included at the top of FastNoiseLite.h.
 */

/// This macro hard-routes GenNoiseSingle straight to OpenSimplex2 (bypassing
/// the per-noise-type switch). It does not itself remove the
/// Cellular/Perlin/Value/OpenSimplex2S, fractal, or domain-warp code — those
/// definitions stay in the header and are dropped by the compiler as dead code
/// once nothing references them, which is what yields the lean binary. Remove
/// this define to re-enable the full FastNoiseLite feature set.
#define FASTNOISELITE_ONLY_OPENSIMPLEX2

#include "core/platform/platform.h"
