/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include <charconv>
#include <span>
#include <string>
#include <string_view>

#include "core/render/pullback/interpreter.h"
#include "core/render/pullback/planar_source.h"

/**
 * @file catalog_export.h
 * @brief Embind-free string builder for the operator catalog JSON.
 */

namespace Pullback {

namespace Interp {

namespace Detail {

/** @brief Appends @p text as a JSON string literal, escaping `"` and `\`.
 * @param out Destination buffer.
 * @param text NUL-terminated text; control characters are not escaped. */
inline void append_json_string(std::string &out, const char *text) {
  out += '"';
  for (const char *cursor = text; *cursor != '\0'; ++cursor) {
    if (*cursor == '"' || *cursor == '\\')
      out += '\\';
    out += *cursor;
  }
  out += '"';
}

/** @brief Appends @p value in shortest round-trip decimal form.
 * @param out Destination buffer.
 * @param value Finite value to write. */
inline void append_json_number(std::string &out, float value) {
  char buffer[32];
  const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value);
  out.append(buffer, result.ptr);
}

/** @brief Appends @p value as a decimal integer.
 * @param out Destination buffer.
 * @param value Value to write. */
inline void append_json_number(std::string &out, size_t value) {
  char buffer[32];
  const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value);
  out.append(buffer, result.ptr);
}

/** @brief Catalog spelling of a field curve.
 * @param curve Registered curve. MIDPOINT, RAW_LINEAR and unknown values trap.
 * @return Static kebab-case name. */
inline const char *curve_name(FieldCurve curve) {
  switch (curve) {
  case FieldCurve::LERP:
    return "lerp";
  case FieldCurve::LOG_POSITIVE:
    return "log-positive";
  case FieldCurve::SHORTEST_PERIODIC:
    return "shortest-periodic";
  case FieldCurve::SHORTEST_TURN:
    return "shortest-turn";
  case FieldCurve::SNAP:
    return "snap";
  case FieldCurve::MIDPOINT:
  case FieldCurve::RAW_LINEAR:
    break;
  }
  HS_CHECK(false, "unsupported registered field curve");
  return nullptr;
}

/** @brief Appends `"name":{"size":N,"align":N}` for one runtime block.
 * @param out Destination buffer.
 * @param name Block key.
 * @param block Block layout to write. */
inline void append_block_json(std::string &out, const char *name,
                              const BlockLayout &block) {
  append_json_string(out, name);
  out += ":{\"size\":";
  append_json_number(out, static_cast<size_t>(block.size));
  out += ",\"align\":";
  append_json_number(out, static_cast<size_t>(block.align));
  out += '}';
}

/** @brief Appends a gated field's activation relation: the topology field it
    reads and the value ids that keep it live.
    @param out Destination buffer.
    @param field Gated field.
    @param schema Operator schema holding the topology field. */
inline void append_gate_json(std::string &out, const ParamFieldInfo &field,
                             std::span<const ParamFieldInfo> schema) {
  out += ",\"gated_by\":{\"field\":";
  append_json_string(out, field.gated_by);
  out += ",\"values\":[";
  for (const ParamFieldInfo &gate : schema) {
    if (!gate.topology || std::string_view(gate.id) != field.gated_by)
      continue;
    bool first = true;
    for (uint8_t value = 0; value < gate.enum_count; ++value) {
      if ((field.gate_values & (uint16_t{1} << value)) == 0)
        continue;
      if (!first)
        out += ',';
      first = false;
      append_json_string(out, gate.enum_ids[value]);
    }
  }
  out += "]}";
}

/** @brief Appends one parameter-schema entry as a JSON object.
 * @param out Destination buffer.
 * @param field Field to write; topology fields emit their enum ids.
 * @param schema The operator's full schema, for resolving gates. */
inline void append_param_json(std::string &out, const ParamFieldInfo &field,
                              std::span<const ParamFieldInfo> schema) {
  out += "{\"id\":";
  append_json_string(out, field.id);
  if (field.topology) {
    out += ",\"topology\":true,\"values\":[";
    for (uint8_t value = 0; value < field.enum_count; ++value) {
      if (value > 0)
        out += ',';
      append_json_string(out, field.enum_ids[value]);
    }
    out += "],\"default\":";
    append_json_string(out, field.enum_ids[field.enum_def]);
  } else {
    out += ",\"name\":";
    if (field.display_name != nullptr)
      append_json_string(out, field.display_name);
    else
      out += "null";
    out += ",\"min\":";
    append_json_number(out, field.min);
    out += ",\"max\":";
    append_json_number(out, field.max);
    out += ",\"default\":";
    append_json_number(out, field.def);
    out += ",\"curve\":";
    append_json_string(out, curve_name(field.curve));
  }
  if (field.gated_by != nullptr)
    append_gate_json(out, field, schema);
  if (field.blend)
    out += ",\"blend\":true";
  if (field.sources != 0) {
    out += ",\"sources\":[";
    bool first = true;
    for (size_t index = 0; index < Source::PLANAR_KIND_COUNT; ++index) {
      if ((field.sources & (uint16_t{1} << index)) == 0)
        continue;
      if (!first)
        out += ',';
      first = false;
      append_json_string(out, Source::PLANAR_KIND_IDS[index]);
    }
    out += ']';
  }
  out += '}';
}

} // namespace Detail

/**
 * @brief Appends the catalog JSON — budgets, carriers, and every
 *        operator-table entry — to @p out.
 * @details Block sizes are the building ABI's: a pointer-bearing `prepared`
 * block is 8-byte-aligned and wider under LP64 than under wasm32.
 * @param out Destination buffer.
 */
inline void append_catalog_json(std::string &out) {
  out += "{\"catalog_version\":2,\"budgets\":{\"max_chain_ops\":";
  Detail::append_json_number(out, MAX_CHAIN_OPS);
  out += ",\"arena_bytes\":";
  Detail::append_json_number(out, CHAIN_ARENA_BYTES);
  out += ",\"max_params\":";
  Detail::append_json_number(out, MAX_CHAIN_PARAMS);
  out += ",\"max_instance_id_length\":";
  Detail::append_json_number(out, MAX_INSTANCE_ID);
  out += ",\"per_op_overhead_bytes\":";
  Detail::append_json_number(out, PER_OP_OVERHEAD_BYTES);
  out += ",\"per_param_name_bytes\":";
  Detail::append_json_number(out, PER_PARAM_NAME_BYTES);
  out += "},\"carriers\":[";
  for (size_t index = 0; index < CARRIER_NAMES.size(); ++index) {
    if (index > 0)
      out += ',';
    Detail::append_json_string(out, CARRIER_NAMES[index]);
  }
  out += "],\"operators\":[";
  for (size_t index = 0; index < OPERATOR_TABLE.size(); ++index) {
    const OperatorDescriptor &op = OPERATOR_TABLE[index];
    if (index > 0)
      out += ',';
    out += "{\"id\":";
    Detail::append_json_string(out, op.operator_id);
    out += ",\"name\":";
    Detail::append_json_string(out, op.display_name);
    out += ",\"input\":";
    Detail::append_json_string(out,
                               CARRIER_NAMES[static_cast<size_t>(op.input)]);
    out += ",\"output\":";
    Detail::append_json_string(out,
                               CARRIER_NAMES[static_cast<size_t>(op.output)]);
    out += ",\"blocks\":{";
    Detail::append_block_json(out, "param", op.runtime.param);
    out += ',';
    Detail::append_block_json(out, "prepared", op.runtime.prepared);
    out += ',';
    Detail::append_block_json(out, "state", op.runtime.state);
    out += ',';
    Detail::append_block_json(out, "interval", op.runtime.interval);
    if (op.fragment_input != FragmentConvention::NONE) {
      out += ',';
      Detail::append_block_json(
          out, "fragment_binding",
          {sizeof(FragmentBinding), alignof(FragmentBinding)});
    }
    out += "},\"params\":[";
    for (uint16_t field = 0; field < op.schema_count; ++field) {
      if (field > 0)
        out += ',';
      Detail::append_param_json(out, op.schema[field], op.schema_span());
    }
    out += "],\"approximate\":";
    out += op.approximate ? "true" : "false";
    out += ",\"edge_distance_available\":";
    out += op.edge_distance_available ? "true" : "false";
    if (op.fragment_input != FragmentConvention::NONE) {
      out += ",\"fragment_input\":\"";
      out += fragment_convention_name(op.fragment_input);
      out += '"';
    }
    if (op.fragment_output != FragmentConvention::NONE) {
      out += ",\"fragment_output\":\"";
      out += fragment_convention_name(op.fragment_output);
      out += '"';
    }
    out += '}';
  }
  out += "]}";
}

} // namespace Interp

} // namespace Pullback

#endif // HS_ENABLE_CHAIN_INTERPRETER
