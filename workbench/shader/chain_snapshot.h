/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file chain_snapshot.h
 * @brief Serializable ShaderChain snapshot and its restore result codes.
 */

#include <cstdint>
#include <optional>
#include <string>
#include <vector>
#include "core/color/palette_cycler.h"
#include "core/color/modulation_types.h"
#include "core/render/pullback/runtime_snapshot.h"

/** @brief Outcome of decoding or restoring a ShaderChain snapshot. */
enum class ChainSnapshotRestoreResult {
  APPLIED,             ///< Decoded or restored successfully.
  NOT_SHADER_CHAIN,    ///< Stale handle, or the effect is not a ShaderChain.
  UNSUPPORTED_VERSION, ///< Version rejected by ChainSnapshot::supports().
  INVALID_LENGTH,      ///< Empty chain, array over capacity, or
                       ///< `hues` or `cycles` length other than three.
  INVALID_VALUE,       ///< A missing, mistyped or out-of-range value.
  INVALID_CHAIN        ///< The program shape fails to compile.
};

/** @brief Serializable ShaderChain state: program, values and runtime. */
struct ChainSnapshot {
  /** @brief One program entry. */
  struct Entry {
    std::string instance;    ///< Instance name, unique within the chain.
    std::string operator_id; ///< Operator-table ID.
  };
  /** @brief One parameter value. */
  struct Parameter {
    std::string name; ///< "{instance}.{field-id}" parameter name.
    float value;      ///< Value; enum fields store the option index.
  };
  /** @brief Captured per-instance runtime state. */
  struct Runtime {
    std::string instance;                    ///< Owning instance name.
    Pullback::Interp::RuntimeSnapshot state; ///< Operator runtime state.
  };
  /** @brief Canonical modulation recipe of one modulation instance. */
  struct ModulationRecipe {
    std::string instance;           ///< Owning instance name.
    ColorModulation::Config recipe; ///< Serializable configuration.
  };
  static constexpr uint32_t SCHEMA_VERSION = 6; ///< Current snapshot schema.
  /** @brief Checks the supported snapshot versions.
   * @param version Authored snapshot version.
   * @return True for the current format or its legacy subset. */
  static constexpr bool supports(uint32_t version) {
    return version == SCHEMA_VERSION || version == 5;
  }
  uint32_t schema_version = SCHEMA_VERSION; ///< Schema this snapshot uses.
  std::vector<Entry> chain;          ///< Program entries, in chain order.
  std::vector<Parameter> parameters; ///< Values to restore, unique names.
  std::vector<ModulationRecipe> modulation; ///< Modulation recipes.
  /// Runtime state for stateful instances; absent starts them fresh.
  std::optional<std::vector<Runtime>> runtime;
  /// Generated-palette bank state; absent resets the bank to its defaults.
  std::optional<GeneratedPaletteBank::Snapshot> palette_bank;
  bool animations_paused = false; ///< Effect animations-paused flag.
};
