/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file hash_constants.h
 * @brief FNV-1a constants and string hashes. */
#include <cstdint>
#include <string_view>

namespace hs {
/// Offset basis of 32-bit FNV-1a.
inline constexpr uint32_t FNV1A_32_BASIS = 2166136261u;
/// Prime multiplier of 32-bit FNV-1a.
inline constexpr uint32_t FNV1A_32_PRIME = 16777619u;
/// Project seed for 64-bit folds, the FNV-1a basis without its last digit.
inline constexpr uint64_t FNV1A_64_PROJECT_SEED = 1469598103934665603ull;
/// Prime multiplier of 64-bit FNV-1a.
inline constexpr uint64_t FNV1A_64_PRIME = 1099511628211ull;

/** @brief FNV-1a over bytes, optionally continuing an existing hash.
 *  @param text Bytes to hash.
 *  @param hash Running hash; defaults to the FNV-1a offset basis.
 *  @return The updated hash. */
constexpr uint32_t fnv1a(std::string_view text,
                         uint32_t hash = FNV1A_32_BASIS) {
  for (char c : text)
    hash = (hash ^ static_cast<uint8_t>(c)) * FNV1A_32_PRIME;
  return hash;
}

/** @brief Stable hash of two identifiers.
 * @param first First identifier.
 * @param second Second identifier.
 * @return FNV-1a over the identifiers separated by a NUL byte. */
constexpr uint32_t instance_hash(std::string_view first,
                                 std::string_view second) {
  return fnv1a(second, fnv1a(std::string_view("\0", 1), fnv1a(first)));
}
} // namespace hs
