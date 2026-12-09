/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file params.h
 * @brief Runtime parameter descriptors (ParamDef), the fixed-capacity list
 *        that holds them (ParamList), and apply_if_changed().
 */

#include "core/platform/build_features.h"
#include "core/platform/platform.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <utility>

class ParamHost;

/** @brief Outcome of a named parameter write. */
enum class ParamSetResult {
  APPLIED, /**< Value written after numeric clamping and integer/enum rounding. */
  NO_EFFECT,     /**< No effect is installed to receive the write. */
  UNKNOWN_PARAM, /**< No registered parameter has this name. */
  READONLY,      /**< Parameter is engine-written telemetry. */
  NON_FINITE,    /**< Value is NaN or infinite. */
  /**
   * Value outside an admitted domain, unsupported write, or cross-parameter
   * conflict. Domains include option IDs, document field ranges, and blend
   * and morph bounds.
   */
  INADMISSIBLE,
  MALFORMED_PAYLOAD, /**< Uncloneable payload, or a batch that is not an array
                        of named numeric writes. */
  TOO_LONG,          /**< Batch exceeds the chain parameter capacity. */
};

/** @brief Presentation metadata for a registered parameter family. */
struct ParameterGroup {
  const char *name;  ///< Stable pipeline group name.
  const char *title; ///< Displayed folder title.
  uint8_t order;     ///< Folder position in the pipeline.
};

/**
 * @brief Defines a runtime-adjustable parameter.
 */
struct ParamDef {
  /** @brief Runtime representation of the parameter target. */
  enum class TargetType : uint8_t {
    FLOAT,
    BOOL,
    INT_I8,
    INT_U8,
    INT_I16,
    INT_U16,
    INT_I32,
    INT_U32,
  };

  const char *name = nullptr; /**< Parameter name. */
  void *target = nullptr;     /**< Writable parameter target. */
#if HS_ENABLE_PARAM_GUI_BRIDGE
  const void *display_target = nullptr; /**< Optional live-value source. */
  const ParameterGroup *group =
      nullptr; ///< Optional parameter family metadata.
#endif
  const char *const *options = nullptr; /**< Option labels for an enumerated
                             param (GUI dropdown), or null for a plain param.
                             Must outlive the effect (string literals). */
#if HS_ENABLE_PARAM_GUI_BRIDGE
  const char *const *export_options =
      nullptr; /**< C++ enum literals indexed like options, or null. */
#endif
  const int64_t *option_values = nullptr; /**< IDs aligned with options; null
                                             selects dense indices. */
  float min =
      0; /**< Lower bound for every non-bool target (integer bounds are exact in float). */
  float max =
      1; /**< Upper bound for every non-bool target (integer bounds are exact in float). */
  int option_count = 0; /**< Number of labels; > 0 marks an enum target. */
  TargetType target_type = TargetType::FLOAT; /**< Target storage format. */
  bool animated = false; /**< True if an animation drives this member. */
  bool readonly = false; /**< True if this is engine-written telemetry. */
  bool preset = true;    /**< Whether preset exports include this parameter. */

  /**
   * @brief Reads an integer target as a float.
   * @tparam Integer Stored integer type.
   * @param source Pointer to the stored value; need not be aligned.
   * @return The value converted to float.
   */
  template <typename Integer> static float get_integer(const void *source) {
    Integer value;
    std::memcpy(&value, source, sizeof(value));
    return static_cast<float>(value);
  }

private:
  friend class ParamHost;

  template <typename Integer> void set_integer(float value) {
    const Integer stored = static_cast<Integer>(value);
    std::memcpy(target, &stored, sizeof(stored));
  }

public:
  /**
   * @brief Reads one value source as a float (bool maps to 0/1).
   * @param source Pointer to a value stored as `target_type`.
   * @return The value as a float.
   */
  float get_from(const void *source) const {
    switch (target_type) {
    case TargetType::FLOAT:
      return *static_cast<const float *>(source);
    case TargetType::BOOL:
      return *static_cast<const bool *>(source) ? 1.0f : 0.0f;
    case TargetType::INT_I8:
      return get_integer<int8_t>(source);
    case TargetType::INT_U8:
      return get_integer<uint8_t>(source);
    case TargetType::INT_I16:
      return get_integer<int16_t>(source);
    case TargetType::INT_U16:
      return get_integer<uint16_t>(source);
    case TargetType::INT_I32:
      return get_integer<int32_t>(source);
    case TargetType::INT_U32:
      return get_integer<uint32_t>(source);
    }
    HS_CHECK(false, "ParamDef::get_from: unknown target type %u",
             static_cast<unsigned>(target_type));
  }

  /**
   * @brief Reads the displayed value as float (bool maps to 0/1).
   * @return The display source's value; a bool yields 1.0 or 0.0.
   */
  float get() const {
#if HS_ENABLE_PARAM_GUI_BRIDGE
    return get_from(display_target != nullptr ? display_target : target);
#else
    return get_from(target);
#endif
  }

  /**
   * @brief Reads the writable target value as float (bool maps to 0/1).
   * @return The target's value, ignoring any display mirror.
   */
  float get_requested() const { return get_from(target); }

private:
  /** @brief Stores an already-validated value in the target representation. */
  void write_unchecked(float v) {
    switch (target_type) {
    case TargetType::FLOAT:
      *static_cast<float *>(target) = v;
      return;
    case TargetType::BOOL:
      *static_cast<bool *>(target) = v > 0.5f;
      return;
    case TargetType::INT_I8:
      return set_integer<int8_t>(v);
    case TargetType::INT_U8:
      return set_integer<uint8_t>(v);
    case TargetType::INT_I16:
      return set_integer<int16_t>(v);
    case TargetType::INT_U16:
      return set_integer<uint16_t>(v);
    case TargetType::INT_I32:
      return set_integer<int32_t>(v);
    case TargetType::INT_U32:
      return set_integer<uint32_t>(v);
    }
    HS_CHECK(false, "ParamDef::write_unchecked: unknown target type %u",
             static_cast<unsigned>(target_type));
  }

public:
  /**
   * @brief Check if this parameter targets a bool.
   * @return True for a bool target; false for float and integer targets.
   */
  bool is_bool() const { return target_type == TargetType::BOOL; }

  /**
   * @brief Whether the target's storage is whole-numbered.
   * @details False for a float-backed enum.
   * @return True for integer targets.
   */
  bool is_integer() const {
    return target_type != TargetType::FLOAT && target_type != TargetType::BOOL;
  }

  /**
   * @brief Check if this parameter is enumerated (renders as a dropdown).
   * @return True if option labels are attached.
   */
  bool is_enum() const { return option_count > 0; }

  /**
   * @brief Validates and normalizes a proposed write without storing it.
   * @param value Proposed value; rewritten to the value that would be stored.
   * @return APPLIED when the write is admissible, else the rejection reason.
   */
  ParamSetResult normalize(float &value) const {
    if (readonly)
      return ParamSetResult::READONLY;
    if (!std::isfinite(value))
      return ParamSetResult::NON_FINITE;
    if (is_bool()) {
      value = value > 0.5f ? 1.0f : 0.0f;
    } else {
      if (is_enum() || is_integer())
        value = roundf(value);
      value = std::clamp(value, min, max);
    }
    if (option_values != nullptr) {
      for (int i = 0; i < option_count; ++i)
        if (value == static_cast<float>(option_values[i]))
          return ParamSetResult::APPLIED;
      return ParamSetResult::INADMISSIBLE;
    }
    return ParamSetResult::APPLIED;
  }
};

/// Size in bytes of a ParamDef without GUI metadata on the device.
inline constexpr size_t DEVICE_PARAM_DEF_BYTES = 32;
/// Alignment in bytes of a ParamDef on the device.
inline constexpr size_t DEVICE_PARAM_DEF_ALIGN = 4;

static_assert(sizeof(void *) != 4 ||
                  sizeof(ParamDef) == (HS_ENABLE_PARAM_GUI_BRIDGE
                                           ? 44
                                           : DEVICE_PARAM_DEF_BYTES),
              "ParamDef must keep its 32-bit device footprint");
static_assert(sizeof(void *) != 4 ||
                  alignof(ParamDef) == DEVICE_PARAM_DEF_ALIGN,
              "ParamDef must keep its 32-bit device alignment");

/**
 * @brief Fixed-capacity registry of an effect's runtime parameters.
 * @details Descriptor storage has fixed capacity. With
 * @c HS_PARAMS_USE_ARENA_STORAGE, @c external_elements and @c external_capacity
 * describe the optional arena-backed array.
 */
struct ParamList {
  // Only ParamHost may mutate; non-const handles select private overloads.
  friend class ParamHost;

  /** @brief Slot count of the default inline storage. */
  static constexpr size_t FIXED_CAPACITY = HS_INLINE_PARAM_CAPACITY;

  /** @return The active descriptor array, inline or external. */
  const ParamDef *data() const {
#if HS_PARAMS_USE_ARENA_STORAGE
    return external_elements != nullptr ? external_elements : elements.data();
#else
    return elements.data();
#endif
  }
  /** @return Slot count of the active descriptor array. */
  size_t capacity() const {
#if HS_PARAMS_USE_ARENA_STORAGE
    return external_elements != nullptr ? external_capacity : elements.size();
#else
    return elements.size();
#endif
  }

  /**
   * @brief Const iterator to the first registered parameter.
   * @return Pointer to the first element.
   */
  const ParamDef *begin() const { return data(); }
  /**
   * @brief Const one-past-the-end iterator over registered parameters.
   * @return Pointer just past the last registered element.
   */
  const ParamDef *end() const { return data() + count; }
  /**
   * @brief Looks up a registered parameter by name.
   * @param name Parameter name to match (exact string compare).
   * @return Const pointer to the matching parameter, or nullptr if not found.
   */
  const ParamDef *find(const char *name) const {
    if (name == nullptr)
      return nullptr;
    for (size_t i = 0; i < count; ++i) {
      if (std::strcmp(data()[i].name, name) == 0)
        return &data()[i];
    }
    return nullptr;
  }
  /**
   * @brief Number of registered parameters.
   * @return The count of registered parameters.
   */
  size_t size() const { return count; }
  /**
   * @brief Descriptor schema-change token; 0 without the GUI bridge.
   * @return The schema generation.
   */
  uint32_t schema_generation() const {
#if HS_ENABLE_PARAM_GUI_BRIDGE
    return schema_gen;
#else
    return 0;
#endif
  }

private:
  std::array<ParamDef, FIXED_CAPACITY>
      elements; /**< Default fixed-capacity storage. */
#if HS_PARAMS_USE_ARENA_STORAGE
  ParamDef *external_elements = nullptr; ///< Arena-backed descriptor storage.
  size_t external_capacity = 0;          ///< Capacity of the external storage.
#endif
  size_t count = 0; /**< Number of registered parameters. */

  ParamDef *data() {
#if HS_PARAMS_USE_ARENA_STORAGE
    return external_elements != nullptr ? external_elements : elements.data();
#else
    return elements.data();
#endif
  }
  ParamDef *begin() { return data(); }
  ParamDef *end() { return data() + count; }
  ParamDef *find(const char *name) {
    return const_cast<ParamDef *>(std::as_const(*this).find(name));
  }
  void bump_schema_generation() {
#if HS_ENABLE_PARAM_GUI_BRIDGE
    ++schema_gen;
#endif
  }
#if HS_ENABLE_PARAM_GUI_BRIDGE
  uint32_t schema_gen = 0;
#endif
};

/**
 * @brief When `current` differs from `last`, latches `last = current`
 * before invoking `apply(current)`.
 * @note Floating-point callers must reject non-finite values upstream. A NaN
 *   never compares equal to the latched NaN, so it invokes `apply` on every call.
 * @param current The latest parameter value to test against the cached one.
 * @param last The cached value; updated to `current` when they differ.
 * @param apply Callable receiving the new value; run only on change.
 */
template <typename T, typename F>
inline void apply_if_changed(const T &current, T &last, F &&apply) {
  // A tolerance comparator (e.g. Vector's operator!=) is non-transitive.
  static_assert(std::is_arithmetic_v<T>,
                "apply_if_changed requires an exact-equality T (scalar/int)");
  if (current != last) {
    last = current;
    apply(current);
  }
}
