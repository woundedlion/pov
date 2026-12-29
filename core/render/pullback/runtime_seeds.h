/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cstdint>
#include "core/platform/hash_constants.h"
#include "core/vendor/FastNoiseLite.h"

/**
 * @file runtime_seeds.h
 * @brief Deterministic noise and random-walk seeds shared by pullback runtimes.
 */

namespace Pullback {

using hs::fnv1a;
using hs::instance_hash;

/// Default seed for effect noise fields.
inline constexpr int32_t EFFECT_NOISE_SEED = 1337;
/// Seed for the camera orientation random walk.
inline constexpr int32_t CAMERA_WALK_SEED = 1337;
/// Seed for the projection orientation random walk.
inline constexpr int32_t PROJECTION_WALK_SEED = 7331;
/// Seed for hue-modulation noise.
inline constexpr int32_t HUE_NOISE_SEED = 6047;

/** @brief Configures @p noise as unit-frequency OpenSimplex2 with @p seed.
 * @param noise Generator to configure in place.
 * @param seed Noise seed. */
inline void init_effect_noise(FastNoiseLite &noise, int32_t seed) {
  noise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
  noise.SetSeed(seed);
  noise.SetFrequency(1.0f);
}

} // namespace Pullback
