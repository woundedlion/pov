/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/** @file payload_decode_guard.h @brief Latches caller payload decoding. */
#pragma once

#include "core/platform/platform.h"

/// True while an engine, shader-chain or branch-growth payload is being decoded.
inline bool payload_decode_active = false;

/// RAII latch on `payload_decode_active`; traps on a re-entrant decode.
struct PayloadDecodeGuard {
  bool *decoding; ///< Per-handle flag mirrored for the guard's life.

  /**
   * @brief Enters a decode; traps if one is already active.
   * @param decoding Per-handle flag set for the guard's life, or null.
   */
  explicit PayloadDecodeGuard(bool *decoding = nullptr) : decoding(decoding) {
    HS_CHECK(!payload_decode_active,
             "re-entrant engine decode from a caller accessor");
    payload_decode_active = true;
    if (decoding)
      *decoding = true;
  }
  ~PayloadDecodeGuard() {
    if (decoding)
      *decoding = false;
    payload_decode_active = false;
  }
};
