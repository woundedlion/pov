/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cstdint>
#include <string_view>
#include "core/platform/hash_constants.h"
#include "core/vendor/FastNoiseLite.h"

/**
 * @file runtime_seeds.h
 * @brief Deterministic noise and random-walk seeds shared by pullback runtimes.
 */

namespace Pullback {

/** @brief FNV-1a over bytes, optionally continuing an existing hash.
 *  @param text Bytes to hash.
 *  @param hash Running hash; defaults to the FNV-1a offset basis.
 *  @return The updated hash. */
constexpr uint32_t fnv1a(std::string_view text,
                         uint32_t hash = hs::FNV1A_32_BASIS) {
  for (char c : text)
    hash = (hash ^ static_cast<uint8_t>(c)) * hs::FNV1A_32_PRIME;
  return hash;
}

/** @brief Stable hash of a node label and its versioned operator identity.
 * @param instance Exact authored node label.
 * @param operator_id Versioned operator identity.
 * @return FNV-1a over the label, NUL separator and operator identity. */
constexpr uint32_t instance_hash(std::string_view instance,
                                 std::string_view operator_id) {
  return fnv1a(operator_id, fnv1a(std::string_view("\0", 1), fnv1a(instance)));
}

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
