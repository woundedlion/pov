/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file param_marshal.h
 * @brief Pure (no-Emscripten) parameter-marshaling layer for the WASM bridge.
 *
 * The parameter *definitions* (getParameterDefinitions) and per-frame *values*
 * (getParamValues) streams MUST agree on order: values[i] describes
 * definitions[i].
 */
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "core/render/canvas.h" // Effect, Effect::ParamDef

static_assert(HS_ENABLE_PARAM_GUI_BRIDGE);

namespace hs_wasm {

/** @brief Joins engine replacement and effect-local schema changes into one token. */
class ParamGenerationTracker {
public:
  /**
   * @brief Records an engine/effect replacement; always advances the token.
   * @param schema_generation Replacement effect's schema generation, 0 if none.
   */
  void replace(uint32_t schema_generation) {
    observed_schema_generation = schema_generation;
    ++generation_value;
  }

  /**
   * @brief Advances the token if the effect's schema generation changed.
   * @param schema_generation The effect's current schema generation.
   */
  void observe(uint32_t schema_generation) {
    if (schema_generation == observed_schema_generation)
      return;
    observed_schema_generation = schema_generation;
    ++generation_value;
  }

  /**
   * @brief Current combined schema token.
   * @return Count of replacements and observed schema changes.
   */
  uint32_t generation() const { return generation_value; }

private:
  uint32_t observed_schema_generation = 0;
  uint32_t generation_value = 0;
};

/**
 * @brief One parameter as the JS boundary sees it, in definition order.
 * @details Mirrors what getParameterDefinitions() emits per entry. `is_bool`
 *          toggles carry no meaningful range.
 */
struct ParamView {
  const char *name; /**< Parameter name, as exposed to the JS boundary. */
  const ParameterGroup *group; ///< Optional parameter family metadata.
  float value;           /**< Rendered value in the parameter's native units. */
  float requested_value; /**< Writable target used to seed another renderer. */
  float accepted_value;  /**< Last value admitted for rendering. */
  float min;             /**< Inclusive lower bound; ignored when is_bool. */
  float max;             /**< Inclusive upper bound; ignored when is_bool. */
  bool is_bool;          /**< True if the parameter is a boolean toggle. */
  bool is_integer; /**< True if the target stores whole numbers; set for enums
                       and plain integers alike. */
  bool animated;   /**< True if registered as an animated parameter. */
  bool readonly;   /**< True if the parameter is read-only (not editable). */
  bool preset;     /**< True if preset exports include the parameter. */
  const char *const *options; /**< Enum option labels, or null for a plain
                                 param. */
  int option_count; /**< Number of option labels; > 0 marks an enum. */
  const char *const *export_options; /**< C++ enum literals, or null. */
  const int64_t
      *option_values; /**< IDs aligned with labels, or null for indices. */
};

/** @brief Reserved backing stores for the engine parameter streams. */
struct ParamStreams {
  static constexpr size_t CAPACITY = 384; ///< Reserved entries per stream.
  std::vector<float> values;              ///< Per-frame values stream.
  std::vector<ParamView> views;           ///< Definitions stream.

  /// Reserves storage for both parameter streams.
  ParamStreams() {
    values.reserve(CAPACITY);
    views.reserve(CAPACITY);
  }
};

/**
 * @brief Traps when an effect exposes more params than ParamStreams reserves.
 * @param effect Initialized effect whose live parameter count is checked.
 * @details use_parameter_storage() lets an effect exceed ParamList's default
 *          inline array, so the initialized effect's live count is the bound.
 */
inline void check_param_capacity(const Effect &effect) {
  const size_t count = effect.getParameters().size();
  HS_CHECK(count <= ParamStreams::CAPACITY,
           "effect exposes %zu params, past the %zu reserved", count,
           ParamStreams::CAPACITY);
}

/**
 * @brief Snapshot an effect's parameters into `out`, in definition order.
 * @param effect Effect whose getParameters() sequence defines the order.
 * @param out Destination vector, cleared then filled in definition order;
 *            caller-owned so a reused vector amortizes its allocation.
 * @details Captures the order supplied by Effect's registered ParamList. Pair
 *          the snapshot with the effect's schema-generation token.
 */
inline void collect_param_views(const Effect &effect,
                                std::vector<ParamView> &out) {
  out.clear();
  for (const auto &def : effect.getParameters()) {
    out.push_back(
        ParamView{def.name, def.group, def.get(), def.get_requested(),
                  effect.accepted_parameter_value(def), def.min, def.max,
                  def.is_bool(), def.is_integer() || def.is_enum(),
                  def.animated, def.readonly, def.preset, def.options,
                  def.option_count, def.export_options, def.option_values});
  }
}

/**
 * @brief Fill `out` with current parameter values, in the SAME order as
 *        collect_param_views() — this is the getParamValues() stream.
 * @param effect Effect whose getParameters() values are read, in order.
 * @param out Destination vector, cleared (retaining capacity) then filled so
 *            that out[i] corresponds to collect_param_views()'s view[i].
 * @details Carries raw floats even for is_bool params (0.0/1.0, not a JS
 *          boolean). `out.clear()` retains capacity, so a pre-reserved vector
 *          never reallocates.
 */
inline void fill_param_values(const Effect &effect, std::vector<float> &out) {
  out.clear();
  for (const auto &def : effect.getParameters()) {
    out.push_back(def.get());
  }
}

} // namespace hs_wasm
