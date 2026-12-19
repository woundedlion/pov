/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file pov_render_hash_probe.h
 * @brief Diagnostic-only Teensy framebuffer SHA-256 probe for layout trace validation.
 */
#pragma once

#include <Arduino.h>
#include <cstdint>
#include <cstdlib>
#include <cstring>

#include "hardware/pov_segment_frame.h"

namespace pov::probe {

/** @brief Minimal FIPS 180-4 SHA-256 hasher for framebuffer verification. */
class Sha256 {
public:
  /** @brief Resets digest state to the SHA-256 initial vector. */
  HS_FLASH_MEMBER void reset() {
    state[0] = 0x6a09e667u;
    state[1] = 0xbb67ae85u;
    state[2] = 0x3c6ef372u;
    state[3] = 0xa54ff53au;
    state[4] = 0x510e527fu;
    state[5] = 0x9b05688cu;
    state[6] = 0x1f83d9abu;
    state[7] = 0x5be0cd19u;
    total_bits = 0;
    buffered = 0;
  }

  /**
   * @brief Absorbs @p len bytes from @p data into the digest.
   * @param data Bytes to hash.
   * @param len Number of bytes in @p data.
   */
  HS_FLASH_MEMBER void update(const uint8_t *data, size_t len) {
    total_bits += static_cast<uint64_t>(len) * 8u;
    size_t pos = 0;
    if (buffered > 0) {
      const size_t take = (64u - buffered) < len ? (64u - buffered) : len;
      std::memcpy(block + buffered, data, take);
      buffered += take;
      pos += take;
      if (buffered == 64u) {
        compress(block);
        buffered = 0;
      }
    }
    while (pos + 64u <= len) {
      compress(data + pos);
      pos += 64u;
    }
    if (pos < len) {
      buffered = len - pos;
      std::memcpy(block, data + pos, buffered);
    }
  }

  /**
   * @brief Finalizes the digest into a 32-byte big-endian buffer @p out.
   * @param out Receives the 32-byte digest.
   */
  HS_FLASH_MEMBER void finish(uint8_t out[32]) {
    block[buffered++] = 0x80u;
    if (buffered > 56u) {
      std::memset(block + buffered, 0, 64u - buffered);
      compress(block);
      buffered = 0;
    }
    std::memset(block + buffered, 0, 56u - buffered);
    for (int i = 0; i < 8; ++i)
      block[56 + i] = static_cast<uint8_t>(total_bits >> (56 - 8 * i));
    compress(block);
    for (int i = 0; i < 8; ++i) {
      out[4 * i + 0] = static_cast<uint8_t>(state[i] >> 24);
      out[4 * i + 1] = static_cast<uint8_t>(state[i] >> 16);
      out[4 * i + 2] = static_cast<uint8_t>(state[i] >> 8);
      out[4 * i + 3] = static_cast<uint8_t>(state[i]);
    }
  }

private:
  static constexpr uint32_t K[64] = {
      0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu,
      0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u, 0xd807aa98u, 0x12835b01u,
      0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u,
      0xc19bf174u, 0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
      0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau, 0x983e5152u,
      0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u,
      0x06ca6351u, 0x14292967u, 0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu,
      0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
      0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u,
      0xd6990624u, 0xf40e3585u, 0x106aa070u, 0x19a4c116u, 0x1e376c08u,
      0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu,
      0x682e6ff3u, 0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
      0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u,
  };

  static constexpr uint32_t rotr(uint32_t v, uint32_t n) {
    return (v >> n) | (v << (32u - n));
  }

  HS_FLASH_MEMBER void compress(const uint8_t chunk[64]) {
    uint32_t w[64];
    for (int i = 0; i < 16; ++i) {
      w[i] = (static_cast<uint32_t>(chunk[4 * i]) << 24) |
             (static_cast<uint32_t>(chunk[4 * i + 1]) << 16) |
             (static_cast<uint32_t>(chunk[4 * i + 2]) << 8) |
             static_cast<uint32_t>(chunk[4 * i + 3]);
    }
    for (int i = 16; i < 64; ++i) {
      const uint32_t s0 =
          rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
      const uint32_t s1 =
          rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
      w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = state[0], b = state[1], c = state[2], d = state[3];
    uint32_t e = state[4], f = state[5], g = state[6], h = state[7];
    for (int i = 0; i < 64; ++i) {
      const uint32_t s1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
      const uint32_t ch = (e & f) ^ ((~e) & g);
      const uint32_t t1 = h + s1 + ch + K[i] + w[i];
      const uint32_t s0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
      const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
      const uint32_t t2 = s0 + maj;
      h = g;
      g = f;
      f = e;
      e = d + t1;
      d = c;
      c = b;
      b = a;
      a = t1 + t2;
    }
    state[0] += a;
    state[1] += b;
    state[2] += c;
    state[3] += d;
    state[4] += e;
    state[5] += f;
    state[6] += g;
    state[7] += h;
  }

  uint32_t state[8]{};
  uint64_t total_bits = 0;
  uint8_t block[64]{};
  size_t buffered = 0;
};

/**
 * @brief Prints one `RHASH <slot> <frame> <64-hex>` line for @p bytes.
 * @param slot Playlist slot index printed in the line.
 * @param frame Frame number printed in the line.
 * @param bytes Framebuffer bytes to hash.
 * @param len Number of bytes in @p bytes.
 */
HS_FLASH_MEMBER inline void print_frame_hash(int slot, uint32_t frame,
                                             const uint8_t *bytes, size_t len) {
  Sha256 sha;
  sha.reset();
  sha.update(bytes, len);
  uint8_t digest[32];
  sha.finish(digest);
  static constexpr char HEX_DIGITS[] = "0123456789abcdef";
  char hex[65];
  for (int i = 0; i < 32; ++i) {
    hex[2 * i] = HEX_DIGITS[digest[i] >> 4];
    hex[2 * i + 1] = HEX_DIGITS[digest[i] & 0xFu];
  }
  hex[64] = '\0';
  Serial.print("RHASH ");
  Serial.print(slot);
  Serial.print(' ');
  Serial.print(frame);
  Serial.print(' ');
  Serial.println(hex);
}

} // namespace pov::probe
