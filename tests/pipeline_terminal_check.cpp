/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Compile-time check that a stage declares its terminal traits together.
 */
#include "core/engine/engine.h"
#include "core/render/filter.h"

/// Screen stage whose terminal traits the build flags select.
struct TerminalTraitStage : Filter::Is2D {
#ifdef HS_TERMINAL_STAGE
  /// Ends the chain.
  static constexpr bool is_terminal = true;
#endif
#ifdef HS_TERMINAL_REPLACES
  /// Replaces the frame.
  static constexpr bool terminal_replaces = true;
#endif
  /** @brief Starts the frame. */
  void flush(Canvas &, float) {}
};

static_assert(sizeof(Pipeline<8, 8, TerminalTraitStage>) > 0);
