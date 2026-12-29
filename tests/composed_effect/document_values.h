/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Document values test cases and fixtures. */

#include "core/math/easing.h"
#include "core/render/pullback/catalog_export.h"
#include "core/render/pullback/operators/sample.h"
#include "targets/wasm/document_parameters.h"
#include "tests/composed_effect/context.h"
#include "tests/composed_effect/derivation_reach.h"
#include "tests/json_test_util.h"

namespace hs_test::composed_effect_tests {

// ============================================================================
// Promoted shader documents: document-value parity
// ============================================================================

/** @brief Reads and parses the promoted document for an effect identity.
 * @tparam FX Composed-effect specialization.
 * @return Parsed document, or no value when reading or parsing fails.
 */
template <typename FX>
inline std::optional<JsonValue> load_promoted_document() {
  std::string name(FX::EFFECT_ID);
  std::replace(name.begin(), name.end(), '-', '_');
  const std::string text = read_text_file(
      std::string(HS_PROMOTED_PATTERNS_DIR "/") + name + ".shader.json");
  HS_EXPECT(!text.empty(), "promoted shader document is readable");
  if (text.empty())
    return std::nullopt;
  JsonParser parser{text};
  JsonValue document = parser.parse_value();
  const bool complete = parser.complete();
  HS_EXPECT_TRUE(complete);
  if (!complete)
    return std::nullopt;
  return document;
}

/** @brief Returns a promoted document's `descriptor.chain`, or null.
 * @param document Parsed promoted shader document.
 * @return Chain array, or null when absent.
 */
inline const JsonValue *document_chain(const JsonValue &document) {
  const JsonValue *descriptor = document.find("descriptor");
  return descriptor != nullptr ? descriptor->find("chain") : nullptr;
}

/** @brief Returns a promoted document's `preset_bank.presets`, or null.
 * @param document Parsed promoted shader document.
 * @return Preset array, or null when absent.
 */
inline const JsonValue *document_presets(const JsonValue &document) {
  const JsonValue *bank = document.find("preset_bank");
  return bank != nullptr ? bank->find("presets") : nullptr;
}

/**
 * @brief Finds the values object of the last preset entry named @p preset_id.
 * @param presets The `preset_bank.presets` array.
 * @param preset_id Preset to look up.
 * @return The entry's `values` member, or null when absent.
 */
inline const JsonValue *preset_values(const JsonValue &presets,
                                      std::string_view preset_id) {
  const JsonValue *preset = nullptr;
  for (const JsonValue &candidate : presets.items) {
    const JsonValue *id = candidate.find("preset_id");
    if (id != nullptr && id->text == preset_id)
      preset = &candidate;
  }
  return preset != nullptr ? preset->find("values") : nullptr;
}

/** @brief Appended modulation schema defaults match canonical controls. */
inline void test_modulation_schema_defaults_match_controls() {
  using Controls = Pullback::Modulation::Controls;
  Controls controls;
  for (size_t index = 0; index < Controls::EXTRA_SCHEMA.size(); ++index) {
    const auto &field = Controls::EXTRA_SCHEMA[index];
    HS_CONTEXT(field.id);
    const void *address = Controls::address(controls.modulation, index);
    HS_EXPECT_TRUE(address != nullptr);
    if (address == nullptr)
      continue;
    if (field.topology)
      HS_EXPECT_EQ(*static_cast<const uint8_t *>(address), field.enum_def);
    else
      HS_EXPECT_NEAR(*static_cast<const float *>(address), field.def, 0.0f);
  }
}

/** @brief JSON numbers reject C numeric extensions and accept decimal grammar. */
inline void test_json_number_grammar() {
  for (const char *text :
       {"0", "-0", "123", "-123", "0.5", "1e-05", "1e+30", "-12.34E+5"}) {
    JsonParser parser{text};
    const auto value = parser.parse_value();
    HS_EXPECT_TRUE(parser.complete());
    HS_EXPECT_EQ(value.kind, JsonValue::Kind::NUMBER);
  }
  for (const char *text :
       {"inf", "infinity", "nan", "-nan", "0x1p3", "+1", ".5", "5.", "01",
        "-01", "1e", "1e+", "-", "1e-", "1e500", "-1e500"}) {
    JsonParser parser{text};
    parser.parse_value();
    HS_EXPECT_FALSE(parser.complete());
  }
}

/** @brief JSON strings accept standard escapes and reject raw controls. */
inline void test_json_string_grammar() {
  for (const char *text :
       {R"("")", R"("plain")", R"("\"\\\/\b\f\n\r\t\u0041")"}) {
    JsonParser parser{text};
    const auto value = parser.parse_value();
    HS_EXPECT_TRUE(parser.complete());
    HS_EXPECT_EQ(value.kind, JsonValue::Kind::STRING);
  }
  for (const char *text :
       {"\"raw\tcontrol\"", "\"raw\ncontrol\"", R"("\x")", R"("\'")", R"("\a")",
        R"("\u000g")", R"("\uD800")", R"("\uDC00")", R"("\uD800\u0041")"}) {
    JsonParser parser{text};
    parser.parse_value();
    HS_EXPECT_FALSE(parser.complete());
  }
}

/** @brief Escaped supplementary scalars decode to their literal UTF-8 bytes. */
inline void test_json_surrogate_pair() {
  JsonParser escaped{R"("\uD83D\uDE00")"};
  JsonParser literal{"\"\xF0\x9F\x98\x80\""};
  const auto expected = literal.parse_value();
  const auto actual = escaped.parse_value();
  HS_EXPECT_TRUE(escaped.complete() && literal.complete());
  HS_EXPECT_TRUE(expected.text == actual.text);
}

/** @brief Duplicate object keys invalidate document parity checks. */
inline void test_json_duplicate_key() {
  JsonParser parser{R"({"id":"correct","\u0069d":"wrong"})"};
  parser.parse_value();
  HS_EXPECT_FALSE(parser.complete());
}

/** @brief
 * Exported catalog JSON agrees with the engine operator table and schemas.
 */
inline void test_catalog_semantic_export() {
  namespace Catalog = Pullback::Interp;
  std::string text;
  Catalog::append_catalog_json(text);
  JsonParser parser{text};
  const JsonValue root = parser.parse_value();
  HS_EXPECT_TRUE(parser.complete());
  const auto member = [](const JsonValue &object,
                         const char *name) -> const JsonValue & {
    const JsonValue *value = object.find(name);
    HS_EXPECT(value != nullptr, "catalog member is present");
    static const JsonValue empty;
    return value != nullptr ? *value : empty;
  };
  const auto &operators = member(root, "operators").items;
  HS_EXPECT_EQ(operators.size(), Catalog::OPERATOR_TABLE.size());
  if (operators.size() != Catalog::OPERATOR_TABLE.size())
    return;
  for (size_t index = 0; index < operators.size(); ++index) {
    const auto &expected = Catalog::OPERATOR_TABLE[index];
    const auto &actual = operators[index];
    HS_CONTEXT(expected.operator_id);
    HS_EXPECT_TRUE(member(actual, "id").text == expected.operator_id);
    HS_EXPECT_TRUE(member(actual, "input").text ==
                   Catalog::CARRIER_NAMES[static_cast<size_t>(expected.input)]);
    HS_EXPECT_TRUE(
        member(actual, "output").text ==
        Catalog::CARRIER_NAMES[static_cast<size_t>(expected.output)]);
    const auto &params = member(actual, "params").items;
    HS_EXPECT_EQ(params.size(), expected.schema_count);
    if (params.size() != expected.schema_count)
      continue;
    for (size_t field = 0; field < params.size(); ++field) {
      const auto &schema = expected.schema[field];
      const auto &param = params[field];
      HS_CONTEXT(schema.id);
      HS_EXPECT_TRUE(member(param, "id").text == schema.id);
      if (schema.topology) {
        HS_EXPECT_TRUE(member(param, "topology").boolean);
        const auto &values = member(param, "values").items;
        HS_EXPECT_EQ(values.size(), schema.enum_count);
        for (size_t value = 0;
             value < values.size() && value < schema.enum_count; ++value)
          HS_EXPECT_TRUE(values[value].text == schema.enum_ids[value]);
        HS_EXPECT_TRUE(member(param, "default").text ==
                       schema.enum_ids[schema.enum_def]);
      } else {
        HS_EXPECT_EQ(static_cast<float>(member(param, "min").number),
                     schema.min);
        HS_EXPECT_EQ(static_cast<float>(member(param, "max").number),
                     schema.max);
        HS_EXPECT_EQ(static_cast<float>(member(param, "default").number),
                     schema.def);
      }
    }
  }
}

/** @brief The parameter family a document chain instance addresses. */
enum class SlotRole : uint8_t {
  CAMERA,
  LENS,
  SURFACE,
  PROJECT,
  WARP,
  SAMPLE,
  FIELD,
  COLORIZE,
  MODULATION,
  UNKNOWN
};

/** @brief Resource families for warp operators. */
enum class WarpFamily { OUTER, INNER, AFFINE };

/** @brief One document chain entry, classified by its operator id. */
struct DocumentSlot {
  /** @brief Authored display label of the chain entry. */
  std::string label;
  /** @brief Native resource key named by the chain entry. */
  std::string resource_key;
  /** @brief Catalog operator identifier of the chain entry. */
  std::string operator_id;
  /** @brief Parameter-family role of the chain entry. */
  SlotRole role = SlotRole::UNKNOWN;
  WarpFamily warp_family =
      WarpFamily::OUTER; /**< Native warp resource family. */
  /** @brief Compiled kaleidoscope symmetry, if any. */
  std::string_view expected_symmetry{};
};

/** @brief Native resource addressed by a document chain entry.
 * @param slot Chain entry identifying the native resource.
 * @return Resource key used by the native parameter set.
 */
inline std::string_view document_resource_key(const DocumentSlot &slot) {
  if (!slot.resource_key.empty())
    return slot.resource_key;
  switch (slot.role) {
  case SlotRole::CAMERA:
  case SlotRole::PROJECT:
    return "projection";
  case SlotRole::WARP:
    switch (slot.warp_family) {
    case WarpFamily::OUTER:
      return "outer_warp";
    case WarpFamily::INNER:
      return "inner_warp";
    case WarpFamily::AFFINE:
      return "affine";
    }
    return {};
  case SlotRole::SAMPLE:
    return "source";
  case SlotRole::FIELD:
    if (slot.label == "transfer" || slot.label == "cutout")
      return "value";
    return slot.label;
  case SlotRole::COLORIZE:
    return "color";
  default:
    return slot.label;
  }
}

/** @brief Maps a catalog operator ID prefix to its slot role.
 * @param operator_id Catalog operator identifier.
 * @return Role selected by the operator identity prefix.
 */
inline SlotRole classify_operator(std::string_view operator_id) {
  if (operator_id.starts_with("sphere.rotate."))
    return SlotRole::CAMERA;
  if (operator_id.starts_with("sphere.lens."))
    return SlotRole::LENS;
  if (operator_id.starts_with("sphere.displace."))
    return SlotRole::SURFACE;
  if (operator_id.starts_with("project."))
    return SlotRole::PROJECT;
  if (operator_id.starts_with("warp."))
    return SlotRole::WARP;
  if (operator_id.starts_with("sample."))
    return SlotRole::SAMPLE;
  if (operator_id.starts_with("field."))
    return SlotRole::FIELD;
  if (operator_id == "color.modulate.v1")
    return SlotRole::MODULATION;
  if (operator_id.starts_with("colorize."))
    return SlotRole::COLORIZE;
  return SlotRole::UNKNOWN;
}

/** @brief Writes @p value into the family field tabled under @p id, if any.
 * @tparam Family Authored parameter family.
 * @param family Parameter family receiving the assigned value.
 * @param id Identifier of the parameter field.
 * @param value Value to assign.
 * @return Whether the family contains the named field.
 */
template <typename Family>
inline bool assign_field(Family &family, std::string_view id, float value) {
  if constexpr (Pullback::HasFields<Family>) {
    for (const auto &field : Family::FIELDS)
      if (std::string_view(field.id) == id) {
        family.*(field.member) = value;
        return true;
      }
  }
  if constexpr (requires { family.extra_address(size_t{}); })
    for (size_t index = 0; index < Family::EXTRA_SCHEMA.size(); ++index)
      if (id == Family::EXTRA_SCHEMA[index].id &&
          !Family::EXTRA_SCHEMA[index].topology) {
        *static_cast<float *>(family.extra_address(index)) = value;
        return true;
      }
  if constexpr (requires { family.modulation; }) {
    Pullback::Interp::Op::ModulationParams bridge;
    bridge.modulation = family.modulation;
    for (size_t index = 0; index < bridge.EXTRA_SCHEMA.size(); ++index)
      if (id == bridge.EXTRA_SCHEMA[index].id &&
          !bridge.EXTRA_SCHEMA[index].topology) {
        *static_cast<float *>(bridge.extra_address(index)) = value;
        family.modulation = bridge.modulation;
        return true;
      }
  }
  return false;
}

namespace ChainOp = Pullback::Interp::Op;

/** @brief Maps a planar document value onto the compiled source families.
 * @tparam Params Composed parameter set.
 * @param built Receives the compiled value.
 * @param id Catalog field id.
 * @param value Authored preset value.
 * @return Whether the field and its kind are admitted. */
template <typename Params>
bool apply_planar_document_value(Params &built, std::string_view id,
                                 const JsonValue &value) {
  namespace Source = Pullback::Source;
  using Selector = typename Params::template Family<"source">;
  if (id == "source") {
    if (value.kind != JsonValue::Kind::STRING)
      return false;
    for (const auto kind : Selector::COMPILED_KINDS)
      if (value.text == Source::PLANAR_KIND_IDS[static_cast<size_t>(kind)]) {
        built.template get<"source">().source = kind;
        return true;
      }
    return false;
  }
  const uint16_t mask = Source::planar_field_sources(id);
  const auto *op = Pullback::Interp::find_operator("sample.planar.v1");
  if (op == nullptr)
    return false;
  const auto fields = std::span(op->schema, op->schema_count);
  const auto field =
      std::find_if(fields.begin(), fields.end(),
                   [&](const auto &field) { return id == field.id; });
  if (field == fields.end())
    return false;
  uint8_t enum_value = 0;
  if (field->enum_count) {
    while (enum_value < field->enum_count &&
           value.text != field->enum_ids[enum_value])
      ++enum_value;
    if (value.kind != JsonValue::Kind::STRING ||
        enum_value == field->enum_count)
      return false;
  } else if (value.kind != JsonValue::Kind::NUMBER)
    return false;
  if ((mask & Selector::KIND_MASK) == 0)
    return true;

  for (size_t family = 0; family < std::size(Source::PLANAR_FAMILY_IDS);
       ++family)
    if (Source::PLANAR_FAMILY_MASKS[family] == mask) {
      id.remove_prefix(Source::PLANAR_FAMILY_IDS[family].size() + 1);
      break;
    }

  bool assigned = false;
  built.visit([&]<typename Resource>(auto &family) {
    using Family = typename Resource::Family;
    constexpr uint16_t MASK = Source::PlanarDetail::family_mask<Resource>();
    if constexpr (MASK != 0) {
      if (mask != MASK)
        return;
      if (value.kind == JsonValue::Kind::NUMBER)
        assigned = assign_field(family, id, static_cast<float>(value.number));
      else if constexpr (requires { Family::TOPOLOGY; })
        for (const auto &topology : Family::TOPOLOGY)
          if (id == topology.id) {
            family.*topology.member = enum_value;
            assigned = true;
          }
    }
  });
  return assigned;
}

/** @brief Affine parts one preset's values move away from identity.
 * @param values The preset's `values` object.
 * @param label Label of the affine chain instance.
 * @return ROTATES for a nonzero rotation rate, TRANSLATES for a nonzero
 * rounded winding, SCALES_SHEARS for a non-unit scale or nonzero shear. */
inline Pullback::AffineForm document_affine_form(const JsonValue &values,
                                                 const std::string &label) {
  const auto number = [&](const char *id, float identity) {
    const JsonValue *value = values.find(label + "." + id);
    if (value == nullptr)
      return identity;
    HS_EXPECT(value->kind == JsonValue::Kind::NUMBER,
              "affine value is a number");
    return static_cast<float>(value->number);
  };
  using Form = Pullback::AffineForm;
  Form form = Form::IDENTITY;
  if (number("rotation-rate", 0.0f) != 0.0f)
    form = form | Form::ROTATES;
  if (std::round(number("translation-x", 0.0f)) != 0.0f ||
      std::round(number("translation-y", 0.0f)) != 0.0f)
    form = form | Form::TRANSLATES;
  if (number("scale-x", 1.0f) != 1.0f || number("scale-y", 1.0f) != 1.0f ||
      number("shear", 0.0f) != 0.0f)
    form = form | Form::SCALES_SHEARS;
  return form;
}

/** @brief PALETTE_MODE_IDS entry for @p harmony, or null.
 * @param harmony Palette harmony selector.
 * @return Authored palette mode identifier, or null.
 */
constexpr const char *palette_mode_id(PaletteHarmony harmony) {
  switch (harmony) {
  case PaletteHarmony::TRIADIC:
    return ChainOp::PALETTE_MODE_IDS[static_cast<uint8_t>(
        ChainOp::PaletteMode::TRIADIC)];
  case PaletteHarmony::COMPLEMENTARY:
    return ChainOp::PALETTE_MODE_IDS[static_cast<uint8_t>(
        ChainOp::PaletteMode::COMPLEMENTARY)];
  case PaletteHarmony::ANALOGOUS:
    return ChainOp::PALETTE_MODE_IDS[static_cast<uint8_t>(
        ChainOp::PaletteMode::ANALOGOUS)];
  default:
    return nullptr;
  }
}

/** @brief Maps a typed lens policy to its authored symmetry ID.
 * @tparam Lens Typed lens policy.
 * @return Authored symmetry identifier of the lens policy.
 */
template <typename Lens> constexpr std::string_view lens_symmetry_id() {
  if constexpr (std::is_same_v<Lens, Pullback::Lens::Kaleidoscope>)
    return "azimuthal";
  if constexpr (std::is_base_of_v<Pullback::Lens::TetrahedralKaleidoscope,
                                  Lens>)
    return "tetrahedral";
  if constexpr (std::is_same_v<Lens, Pullback::Lens::OctahedralKaleidoscope>)
    return "octahedral";
  if constexpr (std::is_base_of_v<Pullback::Lens::DodecahedralKaleidoscope,
                                  Lens>)
    return "dodecahedral";
  if constexpr (std::is_same_v<Lens,
                               Pullback::Lens::TriangularPrismKaleidoscope>)
    return "triangular-prism";
  if constexpr (std::is_same_v<Lens, Pullback::Lens::SquarePrismKaleidoscope>)
    return "square-prism";
  if constexpr (std::is_same_v<Lens,
                               Pullback::Lens::PentagonalPrismKaleidoscope>)
    return "pentagonal-prism";
  if constexpr (std::is_same_v<Lens,
                               Pullback::Lens::HexagonalPrismKaleidoscope>)
    return "hexagonal-prism";
  if constexpr (std::is_same_v<Lens,
                               Pullback::Lens::OctagonalPrismKaleidoscope>)
    return "octagonal-prism";
  return {};
}

/**
 * @brief Applies one numeric document entry onto @p built.
 * @return False when the key addresses nothing this effect owns.
 * @details Writes through the owning family's field table, so a document key
 * the engine does not table fails loudly.
 * @tparam FX Composed-effect specialization.
 * @param built Destination composed parameter block.
 * @param slot Chain entry identifying the native resource.
 * @param field_id Document field identifier.
 * @param number Numeric document value to assign.
 */
template <typename FX>
inline bool apply_document_number(typename FX::Params &built,
                                  const DocumentSlot &slot,
                                  std::string_view field_id, float number) {
  bool assigned = false;
  built.visit([&]<typename Resource>(auto &family) {
    if (Resource::KEY.view() == document_resource_key(slot))
      assigned = assign_field(family,
                              slot.role == SlotRole::CAMERA &&
                                      Resource::KIND ==
                                          Pullback::ResourceKind::PROJECTION &&
                                      field_id == "wander"
                                  ? "camera-wander"
                                  : field_id,
                              number) ||
                 assigned;
  });
  if (assigned)
    return true;
  switch (slot.role) {
  case SlotRole::CAMERA:
    if (field_id == "spin-speed") {
      if constexpr (requires { FX::CAMERA_SPIN_RATE; }) {
        HS_EXPECT_EQ(bits(number), bits(FX::CAMERA_SPIN_RATE));
        return true;
      }
      return false;
    }
    return false;
  case SlotRole::SAMPLE:
    if constexpr (FX::Params::template HAS<"value">)
      if (assign_field(built.template get<"value">(), field_id, number))
        return true;
    // The sample operators always carry an edge-width; without edge-fade
    // coverage it is inert in the chain and has no composed-effect field.
    return field_id == "edge-width" &&
           !ChainOp::sample_requires_edge_distance(
               static_cast<uint8_t>(FX::Metadata::COVERAGE));
  default:
    return false;
  }
}

/**
 * @brief Writes a topology entry through the slot resource's TOPOLOGY or
 *        extra-schema enum tables.
 * @return Whether any table took @p text.
 * @tparam FX Composed-effect specialization.
 * @param built Destination composed parameter block.
 * @param slot Chain entry identifying the native resource.
 * @param field_id Document field identifier.
 * @param text Authored string value.
 */
template <typename FX>
inline bool
assign_document_topology(typename FX::Params &built, const DocumentSlot &slot,
                         std::string_view field_id, std::string_view text) {
  bool assigned = false;
  built.visit([&]<typename Resource>(auto &family) {
    using Family = typename Resource::Family;
    if constexpr (requires { Family::TOPOLOGY; }) {
      const bool matches = Resource::KEY.view() == document_resource_key(slot);
      if (!matches)
        return;
      for (const auto &field : Family::TOPOLOGY)
        if (field_id == field.id)
          for (const auto &schema :
               In::find_operator(slot.operator_id.c_str())->schema_span())
            if (field_id == schema.id && schema.topology)
              for (uint8_t index = 0; index < schema.enum_count; ++index)
                if (text == schema.enum_ids[index]) {
                  family.*field.member = index;
                  assigned = true;
                }
    }
    if constexpr (requires { family.extra_address(size_t{}); }) {
      if (Resource::KEY.view() != document_resource_key(slot))
        return;
      for (size_t index = 0; index < Family::EXTRA_SCHEMA.size(); ++index) {
        const auto &field = Family::EXTRA_SCHEMA[index];
        if (field_id != field.id || !field.topology)
          continue;
        for (uint8_t option = 0; option < field.enum_count; ++option)
          if (text == field.enum_ids[option]) {
            *static_cast<uint8_t *>(family.extra_address(index)) = option;
            assigned = true;
          }
      }
    }
  });
  return assigned;
}

/**
 * @brief Writes a modulation enum entry into the resource named by the
 *        slot's resource key.
 * @return Whether the modulation schema took @p text.
 * @tparam FX Composed-effect specialization.
 * @param built Destination composed parameter block.
 * @param slot Chain entry identifying the native resource.
 * @param field_id Document field identifier.
 * @param text Authored string value.
 */
template <typename FX>
inline bool
assign_modulation_topology(typename FX::Params &built, const DocumentSlot &slot,
                           std::string_view field_id, std::string_view text) {
  bool assigned = false;
  built.visit([&]<typename Resource>(auto &family) {
    if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION) {
      if (Resource::KEY.view() != document_resource_key(slot))
        return;
      ChainOp::ModulationParams bridge;
      bridge.modulation = family.modulation;
      for (size_t index = 0; index < bridge.EXTRA_SCHEMA.size(); ++index) {
        const auto &field = bridge.EXTRA_SCHEMA[index];
        if (field_id != field.id || !field.topology)
          continue;
        for (uint8_t option = 0; option < field.enum_count; ++option)
          if (text == field.enum_ids[option]) {
            *static_cast<uint8_t *>(bridge.extra_address(index)) = option;
            family.modulation = bridge.modulation;
            assigned = true;
          }
      }
    }
  });
  return assigned;
}

/**
 * @brief Applies a colorize string entry: authored palette selections are
 *        written, fixed palette topology is checked against the traits.
 * @return False when the key addresses nothing this effect owns.
 * @tparam FX Composed-effect specialization.
 * @param built Destination composed parameter block.
 * @param field_id Document field identifier.
 * @param text Authored string value.
 */
template <typename FX>
inline bool apply_colorize_text(typename FX::Params &built,
                                std::string_view field_id,
                                std::string_view text) {
  using Traits = TraitsOf<FX>;
  auto &color = built.template get<"color">();
  const auto assign = [&](uint8_t &member, const auto &ids) {
    for (uint8_t index = 0; index < std::size(ids); ++index)
      if (text == ids[index]) {
        member = index;
        return true;
      }
    return false;
  };
  if (field_id == "mapping-gap-mode")
    return assign(color.mapping_gap_mode, Pullback::Color::GAP_MODE_IDS);
  if (field_id == "mapping-gap-profile")
    return assign(color.mapping_gap_profile, Pullback::Color::GAP_PROFILE_IDS);
  if constexpr (FX::AUTHORED_PALETTE) {
    if (field_id == "phase-motion")
      return assign(color.phase_motion, Pullback::Color::PHASE_MOTION_IDS);
    if (field_id == "palette-mode")
      return assign(color.palette_mode, ChainOp::PALETTE_MODE_IDS);
    if (field_id == "palette-type")
      return assign(color.palette_type, AUTHORED_PALETTE_TYPE_IDS);
    if (field_id == "palette-harmony")
      return assign(color.palette_harmony, AUTHORED_PALETTE_HARMONY_IDS);
    if (field_id == "palette-lightness-curve")
      return assign(color.palette_lightness_curve,
                    AUTHORED_PALETTE_LIGHTNESS_CURVE_IDS);
    if (field_id == "palette-name")
      return assign(color.palette_name, AUTHORED_PALETTE_NAME_IDS);
    if (field_id == "palette-name-b")
      return assign(color.palette_name_b, AUTHORED_PALETTE_NAME_IDS);
    if (field_id == "brightness-envelope") {
      uint8_t index = 0;
      if (!assign(index, ChainOp::BRIGHTNESS_ENVELOPE_IDS))
        return false;
      color.brightness_envelope =
          static_cast<Pullback::Color::BrightnessEnvelope>(index);
      return true;
    }
  }
  if (field_id == "palette-type") {
    HS_EXPECT_TRUE(text == "cycling-generated");
    return true;
  }
  if (field_id == "palette-mapping") {
    uint8_t index = 0;
    if (!assign(index, ChainOp::PALETTE_MAPPING_IDS))
      return false;
    color.palette_mapping = static_cast<Pullback::Color::PaletteMapping>(index);
    return true;
  }
  if (field_id == "palette-mode") {
    const char *expected = palette_mode_id(Traits::HARMONY);
    HS_EXPECT_TRUE(expected != nullptr && text == expected);
    return true;
  }
  if (field_id == "brightness-envelope") {
    HS_EXPECT_TRUE(text ==
                   ChainOp::BRIGHTNESS_ENVELOPE_IDS[static_cast<uint8_t>(
                       Traits::BRIGHTNESS)]);
    return true;
  }
  return false;
}

/**
 * @brief Checks a sample string entry against the effect's coverage and
 *        tessellation constants.
 * @return False when the key addresses nothing this effect owns.
 * @tparam FX Composed-effect specialization.
 * @param field_id Document field identifier.
 * @param text Authored string value.
 */
template <typename FX>
inline bool check_sample_text(std::string_view field_id,
                              std::string_view text) {
  if (field_id == "coverage-mode") {
    if constexpr (static_cast<size_t>(FX::Metadata::COVERAGE) <
                  std::size(ChainOp::COVERAGE_MODE_IDS))
      HS_EXPECT_TRUE(text == ChainOp::COVERAGE_MODE_IDS[static_cast<uint8_t>(
                                 FX::Metadata::COVERAGE)]);
    else
      return false;
    return true;
  }
  if (field_id == "weight-mode") {
    HS_EXPECT_TRUE(text == "projection");
    return true;
  }
  if (field_id == "kind" || field_id == "fill") {
    using Source = typename FX::Params::template Family<"source">;
    if constexpr (requires {
                    Source::KIND;
                    Source::FILL;
                  }) {
      HS_EXPECT_TRUE(text ==
                     (field_id == "kind"
                          ? ChainOp::TESSELLATION_KIND_IDS[static_cast<uint8_t>(
                                Source::KIND)]
                          : ChainOp::TESSELLATION_FILL_IDS[static_cast<uint8_t>(
                                Source::FILL)]));
      return true;
    }
    return false;
  }
  return false;
}

/**
 * @brief Checks a projection string entry against the effect's projection
 *        frame and hemisphere.
 * @return False when the key addresses nothing this effect owns.
 * @tparam FX Composed-effect specialization.
 * @param field_id Document field identifier.
 * @param text Authored string value.
 */
template <typename FX>
inline bool check_project_text(std::string_view field_id,
                               std::string_view text) {
  if (field_id == "frame") {
    HS_EXPECT_TRUE(text == (!FX::ANIMATED_PROJECTION      ? "identity"
                            : FX::TILTED_PROJECTION_FRAME ? "spin-wander-tilted"
                                                          : "spin-wander"));
    return true;
  }
  if (field_id == "hemisphere") {
    HS_EXPECT_TRUE(FX::Metadata::PROJECTION ==
                       Pullback::ProjectionKind::GNOMONIC_FOLDED &&
                   text == "folded");
    return true;
  }
  return false;
}

/** @brief Whether a lens reads its symmetry from the parameter block.
 * @tparam Lens Typed lens policy. */
template <class Lens> inline constexpr bool CONFIGURED_KALEIDOSCOPE = false;
/// Runtime kaleidoscope symmetry.
template <class State>
inline constexpr bool
    CONFIGURED_KALEIDOSCOPE<Pullback::Lens::ConfiguredKaleidoscope<State>> =
        true;

/** @brief Collects the compiled kaleidoscope symmetries in pipeline order.
 * @tparam FX Composed-effect specialization.
 * @return Symmetry IDs for the document's kaleidoscope slots. */
template <typename FX>
inline std::vector<std::string_view> compiled_lens_symmetries() {
  using Leaves = DiscoveryLeaves<FX>;
  std::vector<std::string_view> ids;
  const auto collect = [&]<typename Stage>() {
    if constexpr (Pullback::ComposedDetail::IsLensStage<Stage>::value) {
      constexpr auto ID = lens_symmetry_id<typename Stage::LensPolicy>();
      if constexpr (!ID.empty() ||
                    CONFIGURED_KALEIDOSCOPE<typename Stage::LensPolicy>)
        ids.push_back(ID);
    }
  };
  [&]<size_t... I>(std::index_sequence<I...>) {
    (collect.template operator()<typename Leaves::template StageAt<I>>(), ...);
  }(std::make_index_sequence<Leaves::STAGE_COUNT>{});
  return ids;
}

/**
 * @brief Checks a warp or surface string entry against the compiled affine
 *        path tracking and the operator's fixed topology defaults.
 * @return False when the key addresses nothing this effect owns.
 * @tparam FX Composed-effect specialization.
 * @param slot Chain entry identifying the native resource.
 * @param field_id Document field identifier.
 * @param text Authored string value.
 */
template <typename FX>
inline bool check_warp_text(const DocumentSlot &slot, std::string_view field_id,
                            std::string_view text) {
  if (field_id == "path-length") {
    const std::string_view key = document_resource_key(slot);
    int tracked = -1;
    for_each_affine_stage<FX>([&]<typename Tracking>() {
      if (Tracking::KEY == key)
        tracked = Tracking::TRACK ? 1 : 0;
    });
    HS_EXPECT(tracked >= 0, "path-length names a compiled affine stage");
    HS_EXPECT(text == (tracked == 1 ? "on" : "off"),
              "path-length matches the compiled affine TrackPath");
    return tracked >= 0;
  }
  if (field_id == "basis" || field_id == "integrator" || field_id == "limit" ||
      field_id == "mode" || field_id == "envelope" || field_id == "harmonic" ||
      field_id == "burst-size" || field_id == "random-center") {
    const auto *op = In::find_operator(slot.operator_id.c_str());
    if (op)
      for (const auto &schema : op->schema_span())
        if (schema.id == field_id && schema.topology) {
          HS_EXPECT(text == schema.enum_ids[schema.enum_def],
                    "fixed topology matches the compiled default");
          return true;
        }
    return false;
  }
  return false;
}

/**
 * @brief Applies one document preset entry onto @p built, or verifies it
 *        against the effect's compile-time constants.
 * @return False when the key addresses nothing this effect owns.
 * @details String entries define chain topology. Runtime selectors are written
 * to @p built and fixed topology is checked against the compiled effect.
 * @tparam FX Composed-effect specialization.
 * @param built Destination composed parameter block.
 * @param slot Chain entry identifying the native resource.
 * @param field_id Document field identifier.
 * @param value Parsed document value to assign or validate.
 */
template <typename FX>
inline bool
apply_document_value(typename FX::Params &built, const DocumentSlot &slot,
                     std::string_view field_id, const JsonValue &value) {
  using SourceSelector = typename FX::Params::template Family<"source">;
  if constexpr (requires { typename SourceSelector::PlanarWeights; })
    if (slot.operator_id == "sample.planar.v1" &&
        (field_id == "source" ||
         Pullback::Source::planar_field_sources(field_id)))
      return apply_planar_document_value(built, field_id, value);
  if (value.kind == JsonValue::Kind::NUMBER)
    return apply_document_number<FX>(built, slot, field_id,
                                     static_cast<float>(value.number));
  if (value.kind != JsonValue::Kind::STRING)
    return false;
  const std::string_view text = value.text;
  if (slot.role != SlotRole::COLORIZE &&
      assign_document_topology<FX>(built, slot, field_id, text))
    return true;
  switch (slot.role) {
  case SlotRole::MODULATION:
    return assign_modulation_topology<FX>(built, slot, field_id, text);
  case SlotRole::COLORIZE:
    return apply_colorize_text<FX>(built, field_id, text);
  case SlotRole::SAMPLE:
    return check_sample_text<FX>(field_id, text);
  case SlotRole::PROJECT:
    return check_project_text<FX>(field_id, text);
  case SlotRole::LENS:
    return field_id == "symmetry" && !slot.expected_symmetry.empty() &&
           text == slot.expected_symmetry;
  case SlotRole::SURFACE:
    [[fallthrough]];
  case SlotRole::WARP:
    return check_warp_text<FX>(slot, field_id, text);
  default:
    return false;
  }
}

/** @brief Numeric document values stay within their selected resource. */
inline void test_document_numeric_resource_selection() {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  FX::Params built;
  DocumentSlot slot{"warp2", "projection", "warp.mirror-tile.v2",
                    SlotRole::WARP, WarpFamily::INNER};
  JsonValue value;
  value.kind = JsonValue::Kind::NUMBER;
  value.number = 4.0;
  const float initial = built.template get<"inner_warp">().cell_x;
  HS_EXPECT_FALSE(apply_document_value<FX>(built, slot, "cell-x", value));
  HS_EXPECT_EQ(built.template get<"inner_warp">().cell_x, initial);
  slot.resource_key = "missing";
  HS_EXPECT_FALSE(apply_document_value<FX>(built, slot, "cell-x", value));
  HS_EXPECT_EQ(built.template get<"inner_warp">().cell_x, initial);
  slot.resource_key = "inner_warp";
  HS_EXPECT_TRUE(apply_document_value<FX>(built, slot, "cell-x", value));
  HS_EXPECT_EQ(built.template get<"inner_warp">().cell_x, 4.0f);
  slot.resource_key.clear();
  value.number = 2.0;
  HS_EXPECT_TRUE(apply_document_value<FX>(built, slot, "cell-x", value));
  HS_EXPECT_EQ(built.template get<"inner_warp">().cell_x, 2.0f);

  DocumentSlot lens{"lens", "missing", "sphere.lens.mobius.v3", SlotRole::LENS};
  const float push = built.template get<"lens">().push_x;
  HS_EXPECT_FALSE(apply_document_value<FX>(built, lens, "push-x", value));
  HS_EXPECT_EQ(built.template get<"lens">().push_x, push);
  lens.resource_key.clear();
  HS_EXPECT_TRUE(apply_document_value<FX>(built, lens, "push-x", value));
  HS_EXPECT_EQ(built.template get<"lens">().push_x, 2.0f);
}

/** @brief Checks and classifies the document chain's stages.
 * @tparam FX Composed-effect specialization.
 * @param chain Document chain array.
 * @return Classified slots, or an empty vector for a malformed entry. */
template <class FX>
inline std::vector<DocumentSlot> document_slots(const JsonValue &chain) {
  std::vector<DocumentSlot> slots;
  const auto symmetries = compiled_lens_symmetries<FX>();
  size_t kaleidoscopes = 0;
  int warps_seen = 0;
  int surface_at = -1, lens_at = -1;
  for (const JsonValue &entry : chain.items) {
    const JsonValue *label = entry.find("label");
    const JsonValue *operator_id = entry.find("operator");
    HS_EXPECT_TRUE(label != nullptr && operator_id != nullptr);
    if (label == nullptr || operator_id == nullptr)
      return {};
    DocumentSlot slot;
    slot.label = label->text;
    if (const auto *resource = entry.find("resource_key"))
      slot.resource_key = resource->text;
    slot.operator_id = operator_id->text;
    slot.role = classify_operator(operator_id->text);
    const auto *op = In::find_operator(operator_id->text.c_str());
    HS_EXPECT(op != nullptr, "chain operator is in the catalog");
    if (op == nullptr)
      return {};
    if constexpr (FX::AUTHORED_TOPOLOGY)
      if (slot.role == SlotRole::CAMERA && slot.resource_key.empty())
        slot.resource_key = slot.label;
    HS_EXPECT(slot.role != SlotRole::UNKNOWN, "chain operator classified");
    if (slot.role == SlotRole::PROJECT) {
      constexpr auto EXPECTED =
          Pullback::projection_operator_id(FX::Metadata::PROJECTION);
      HS_EXPECT_TRUE(!EXPECTED.empty() && operator_id->text == EXPECTED);
    }
    if (slot.role == SlotRole::WARP) {
      // Labels warp1 and warp2 retain their slot when the other slot is absent.
      if (slot.label == "warp1")
        slot.warp_family = WarpFamily::OUTER;
      else if (slot.label == "warp2")
        slot.warp_family = WarpFamily::INNER;
      else if (slot.label == "affine")
        slot.warp_family = WarpFamily::AFFINE;
      else if (slot.resource_key.empty()) {
        HS_EXPECT(warps_seen < 2,
                  "unlabeled warp must identify its resource family");
        if (warps_seen >= 2)
          return {};
        slot.warp_family =
            warps_seen == 0 ? WarpFamily::OUTER : WarpFamily::INNER;
      }
      ++warps_seen;
    }
    if (slot.role == SlotRole::SURFACE)
      surface_at = static_cast<int>(slots.size());
    if (slot.operator_id.starts_with("sphere.lens.kaleidoscope.")) {
      if (kaleidoscopes < symmetries.size())
        slot.expected_symmetry = symmetries[kaleidoscopes];
      ++kaleidoscopes;
    }
    if (slot.role == SlotRole::LENS && lens_at < 0)
      lens_at = static_cast<int>(slots.size());
    slots.push_back(std::move(slot));
  }

  HS_EXPECT_EQ(kaleidoscopes, symmetries.size());
  if (surface_at >= 0 && lens_at >= 0) {
    HS_EXPECT_EQ(surface_at > lens_at,
                 TraitsOf<FX>::SURFACE_PLACEMENT ==
                     Pullback::SurfacePlacement::AFTER_LENS);
  }

  return slots;
}

/** @brief Checks preset order, dwell and departures.
 * @tparam FX Composed-effect specialization.
 * @param document Authored shader document.
 * @param presets Preset array. */
template <class FX>
inline void check_preset_bank(const JsonValue &document,
                              const JsonValue &presets) {
  const JsonValue *bank = document.find("preset_bank");
  HS_EXPECT_EQ(presets.items.size(), FX::PRESET_IDS.size());

  const JsonValue *choreography = bank->find("choreography");
  const JsonValue *order =
      choreography != nullptr ? choreography->find("generated_order") : nullptr;
  const JsonValue *dwell =
      choreography != nullptr ? choreography->find("dwell") : nullptr;
  HS_EXPECT_TRUE(order != nullptr && dwell != nullptr);
  if (order != nullptr) {
    HS_EXPECT_EQ(order->items.size(), FX::PRESET_IDS.size());
    if (order->items.size() == FX::PRESET_IDS.size())
      for (size_t index = 0; index < FX::PRESET_IDS.size(); ++index)
        HS_EXPECT_TRUE(order->items[index].text == FX::PRESET_IDS[index]);
  }
  if (dwell != nullptr) {
    HS_EXPECT_EQ(dwell->member_keys.size(), FX::PRESET_IDS.size());
    for (size_t member = 0; member < dwell->member_keys.size(); ++member) {
      HS_CONTEXT(dwell->member_keys[member].c_str());
      size_t preset = 0;
      while (preset < FX::PRESET_IDS.size() &&
             FX::PRESET_IDS[preset] != dwell->member_keys[member])
        ++preset;
      HS_EXPECT_LT(preset, FX::PRESET_IDS.size());
      if (preset < FX::PRESET_IDS.size())
        HS_EXPECT_EQ(dwell->member_values[member].number,
                     static_cast<double>(FX::preset_dwell(preset)));
    }
  }
  const JsonValue *edges = bank->find("edges");
  std::array<bool, FX::PRESET_IDS.size()> departures{};
  if (edges != nullptr)
    for (const JsonValue &edge : edges->items) {
      const JsonValue *from = edge.find("from");
      const JsonValue *to = edge.find("to");
      const JsonValue *duration = edge.find("duration");
      HS_EXPECT_TRUE(from != nullptr && duration != nullptr);
      if (from == nullptr || duration == nullptr)
        continue;
      size_t departing = 0;
      while (departing < FX::PRESET_IDS.size() &&
             FX::PRESET_IDS[departing] != from->text)
        ++departing;
      HS_EXPECT_TRUE(departing < FX::PRESET_IDS.size());
      if (departing < FX::PRESET_IDS.size()) {
        HS_EXPECT_FALSE(departures[departing]);
        departures[departing] = true;
        HS_EXPECT_TRUE(
            to != nullptr &&
            to->text ==
                FX::PRESET_IDS[(departing + 1) % FX::PRESET_IDS.size()]);
        const auto departure = FX::preset_departure(departing);
        const auto *segue = edge.find("segue");
        if (duration->number == 0) {
          HS_EXPECT_TRUE(
              std::holds_alternative<Segue::Preset::Snap>(departure));
        } else {
          bool fades = false;
          if (const JsonValue *chain = document_chain(document))
            for (const JsonValue &slot : chain->items) {
              const JsonValue *op = slot.find("operator");
              fades =
                  fades ||
                  (op != nullptr &&
                   (op->text == Pullback::Source::SphericalTilingSourceParams::
                                    OPERATOR_ID ||
                    op->text ==
                        Pullback::Source::SphericalKnotworkSourceParams::
                            OPERATOR_ID));
            }
          const std::string_view kind = segue   ? std::string_view(segue->text)
                                        : fades ? "FADE"
                                                : "LERP";
          HS_EXPECT_TRUE(
              (kind == "SNAP" &&
               std::holds_alternative<Segue::Preset::Snap>(departure)) ||
              (kind == "LERP" &&
               std::holds_alternative<Segue::Preset::Lerp>(departure)) ||
              (kind == "FADE" &&
               std::holds_alternative<Segue::Preset::Fade>(departure)) ||
              (kind == "COLLAPSE" &&
               std::holds_alternative<Segue::Preset::Collapse>(departure)) ||
              (kind == "CRUMBLE" &&
               std::holds_alternative<Segue::Preset::Crumble>(departure)) ||
              (kind == "MELT" &&
               std::holds_alternative<Segue::Preset::Melt>(departure)) ||
              (kind == "CIRCLE" &&
               std::holds_alternative<Segue::Preset::Circle>(departure)));
        }
        HS_EXPECT_EQ(segue && segue->text == "SNAP" ? 0.0 : duration->number,
                     static_cast<double>(Segue::Preset::frames(departure)));
        if (Segue::Preset::polar(departure)) {
          const bool crumble =
              std::holds_alternative<Segue::Preset::Crumble>(departure);
          const auto *control = edge.find(crumble ? "noise" : "viscosity");
          const float expected_control =
              control ? static_cast<float>(control->number)
                      : (crumble ? Segue::Preset::Crumble{}.noise
                                 : Segue::Preset::Melt{}.viscosity);
          HS_EXPECT_EQ(Segue::Preset::polar_control(departure),
                       expected_control);
          const auto *freeze = edge.find("freeze_outgoing");
          HS_EXPECT_EQ(Segue::Preset::freezes_outgoing(departure),
                       !freeze || freeze->boolean);
        }
        if (const auto *circle =
                std::get_if<Segue::Preset::Circle>(&departure)) {
          const auto *antialias = edge.find("antialias");
          const auto *freeze = edge.find("freeze_outgoing");
          HS_EXPECT_EQ(circle->antialias,
                       antialias ? static_cast<float>(antialias->number)
                                 : 0.0f);
          HS_EXPECT_EQ(circle->freeze_outgoing, freeze && freeze->boolean);
        }
        if (!std::holds_alternative<Segue::Preset::Snap>(departure)) {
          const auto *easing = edge.find("easing");
#define HS_TEST_EASING(Name, Fn) {#Name, math::Fn},
          static constexpr std::pair<std::string_view, EasingFn> EASINGS[] = {
              HS_EASING_LIST(HS_TEST_EASING)};
#undef HS_TEST_EASING
          EasingFn expected = nullptr;
          for (const auto &[id, fn] : EASINGS)
            if (easing && easing->text == id)
              expected = fn;
          const auto actual = Segue::Preset::easing(departure);
          HS_EXPECT_TRUE(expected && actual);
          if (expected && actual)
            for (float t : {0.25f, 0.75f})
              HS_EXPECT_EQ(actual(t), expected(t));
        }
      }
    }

  for (size_t index = 0; index < departures.size(); ++index)
    if (!departures[index])
      HS_EXPECT_TRUE(std::holds_alternative<Segue::Preset::Snap>(
          FX::preset_departure(index)));
}

/**
 * @brief Pins one effect's authored parameter values to its shader document.
 * @tparam E Composed effect class template.
 * @param name Effect name, for the failure context.
 * @details Every preset in the effect's shader document is rebuilt into a
 * Params through the engine's field tables, starting from NaN in the addressed
 * fields, and compared with the compiled preset.
 */
template <template <int, int> class E>
inline void check_document_values(const char *name) {
  using FX = E<SMALL_W, SMALL_H>;
  using Params = typename FX::Params;
  constexpr bool AUTHORED = FX::AUTHORED_TOPOLOGY;
  HS_CONTEXT(name);

  const auto loaded = load_promoted_document<FX>();
  if (!loaded)
    return;
  const JsonValue &document = *loaded;

  const JsonValue *effect_id = document.find("effect_id");
  HS_EXPECT_TRUE(effect_id != nullptr && effect_id->text == FX::EFFECT_ID);

  const JsonValue *chain = document_chain(document);
  HS_EXPECT_TRUE(chain != nullptr);
  if (chain == nullptr)
    return;
  const auto slots = document_slots<FX>(*chain);
  if (slots.size() != chain->items.size())
    return;

  const JsonValue *presets = document_presets(document);
  HS_EXPECT_TRUE(presets != nullptr);
  if (presets == nullptr)
    return;
  check_preset_bank<FX>(document, *presets);

  std::vector<std::pair<std::string, Pullback::AffineForm>> affine_forms;
  for (const DocumentSlot &slot : slots)
    if (slot.operator_id.starts_with("warp.affine."))
      affine_forms.emplace_back(std::string(document_resource_key(slot)),
                                Pullback::AffineForm::IDENTITY);

  for (size_t index = 0; index < FX::PRESET_IDS.size(); ++index) {
    HS_CONTEXT("preset", static_cast<int>(index));
    const JsonValue *values = preset_values(*presets, FX::PRESET_IDS[index]);
    HS_EXPECT_TRUE(values != nullptr);
    if (values == nullptr)
      continue;
    for (auto &[key, form] : affine_forms)
      for (const DocumentSlot &slot : slots)
        if (slot.operator_id.starts_with("warp.affine.") &&
            document_resource_key(slot) == key)
          form = form | document_affine_form(*values, slot.label);

    if constexpr (!FX::ANIMATED_PROJECTION)
      for (const DocumentSlot &slot : slots)
        if (slot.role == SlotRole::PROJECT) {
          const JsonValue *frame = values->find(slot.label + ".frame");
          HS_EXPECT_TRUE(frame != nullptr && frame->text == "identity");
        }

    Params built{};
    const float missing = std::bit_cast<float>(uint32_t{0x7fc00001});
    const auto poison = [missing, values, &slots]<typename Resource>(
                            typename Resource::Family &family) {
      using Family = typename Resource::Family;
      if constexpr (Pullback::HasFields<Family>)
        for (const auto &field : Family::FIELDS) {
          if (!gate_open<FX>(field.gate))
            continue;
          if (AUTHORED || field.topology_gate.field != nullptr ||
              std::string_view(field.id) == "palette-cycle-speed" ||
              std::string_view(field.id) == "palette-diversity" ||
              std::string_view(field.id) == "palette-contrast" ||
              std::string_view(field.id) == "mapping-gap") {
            bool addressed = false;
            for (const auto &slot : slots)
              if (document_resource_key(slot) == Resource::KEY.view()) {
                const auto id =
                    slot.role == SlotRole::CAMERA &&
                            std::string_view(field.id) == "camera-wander"
                        ? "wander"
                        : field.id;
                addressed =
                    values->find(slot.label + "." + id) != nullptr || addressed;
              }
            if (!addressed)
              continue;
          }
          if (std::string_view(field.id) == "edge-width" &&
              !requires { family.coverage_mode; } &&
              !ChainOp::sample_requires_edge_distance(
                  static_cast<uint8_t>(FX::Metadata::COVERAGE)))
            continue;
          if constexpr (std::is_same_v<Family, Pullback::ColorParams>) {
            if ((field.member == &Family::brightness_bottom ||
                 field.member == &Family::brightness_top) &&
                TraitsOf<FX>::BRIGHTNESS ==
                    Pullback::Color::BrightnessEnvelope::NONE)
              continue;
          }
          family.*(field.member) = missing;
        }
    };
    built.visit(poison);
    built.visit([&]<typename Resource>(auto &family) {
      if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION) {
        family.modulation.mechanic.amount = missing;
        if (family.modulation.source == Pattern::SourceKind::NOISE) {
          family.modulation.noise.scale = missing;
          family.modulation.noise.speed = missing;
        }
      }
    });
    built.template get<"color">().palette_mapping =
        static_cast<Pullback::Color::PaletteMapping>(255);
    for (size_t member = 0; member < values->member_keys.size(); ++member) {
      const std::string &key = values->member_keys[member];
      const JsonValue &value = values->member_values[member];
      HS_CONTEXT(key.c_str());
      const size_t dot = key.find('.');
      HS_EXPECT_TRUE(dot != std::string::npos);
      if (dot == std::string::npos)
        continue;
      const std::string_view label = std::string_view(key).substr(0, dot);
      const std::string_view field_id = std::string_view(key).substr(dot + 1);
      const DocumentSlot *slot = nullptr;
      for (const DocumentSlot &candidate : slots)
        if (candidate.label == label)
          slot = &candidate;
      HS_EXPECT(slot != nullptr, "value key names a chain instance");
      if (slot == nullptr)
        continue;
      HS_EXPECT(apply_document_value<FX>(built, *slot, field_id, value),
                "document value maps onto the effect");
    }
    if constexpr (requires { FX::CAMERA_SPIN_RATE; }) {
      bool camera_spin_present = false;
      for (const DocumentSlot &slot : slots)
        if (slot.role == SlotRole::CAMERA)
          camera_spin_present =
              values->find(slot.label + ".spin-speed") != nullptr;
      HS_EXPECT_TRUE(camera_spin_present);
    }
    const Params expected = FX::test_preset_params(index);
    verify_params_equal(built, expected);
  }

  size_t compiled_affine = 0;
  for_each_affine_stage<FX>([&]<typename Tracking>() {
    ++compiled_affine;
    HS_CONTEXT(Tracking::KEY.data());
    const auto document = std::find_if(
        affine_forms.begin(), affine_forms.end(),
        [](const auto &entry) { return entry.first == Tracking::KEY; });
    HS_EXPECT(document != affine_forms.end(),
              "compiled affine stage has a document instance");
    if (document != affine_forms.end())
      HS_EXPECT(document->second == Tracking::FORM,
                "compiled affine form is the document's minimal form");
  });
  HS_EXPECT_EQ(compiled_affine, affine_forms.size());
}

/** @brief Composed fixture with a fixed smooth-grid modulation and a noise
 * modulation. */
struct DocumentModulationSpec : Pullback::Spec {
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "field", Pattern::SourceKind::SPHERE_SMOOTH_GRID,
              Pattern::Evaluation::DIRECT>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::DIRECT>>>>;
};

/** @brief Document modulation edit fixture over fixed-topology resources. */
struct DocumentModulationProbe
    : Pullback::ComposedEffect<SMALL_W, SMALL_H, DocumentModulationProbe,
                               DocumentModulationSpec,
                               Control::HookOwnership::INHERITED> {
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Authored parameter blocks and transitions of the probe presets. */
  static constexpr std::array<PresetEntry<Params>, 1> PRESETS{};
};

/** @brief An explicit modulation key takes precedence over another resource's label. */
inline void test_document_modulation_resource_selection() {
  DocumentModulationProbe::Params built;
  const DocumentSlot slot{"modulate", "field", "color.modulate.v1",
                          SlotRole::MODULATION};
  using ColorModulation::Mechanic;
  auto &field = built.get<"field">().modulation.mechanic.kind;
  auto &other = built.get<"modulate">().modulation.mechanic.kind;
  field = other = Mechanic::HUE_ROTATION;
  HS_EXPECT_TRUE(assign_modulation_topology<DocumentModulationProbe>(
      built, slot, "modulation-mechanic", "opacity"));
  HS_EXPECT_EQ(field, Mechanic::OPACITY);
  HS_EXPECT_EQ(other, Mechanic::HUE_ROTATION);
}

/** @brief Document modulation edits preserve admission and field ownership. */
inline void test_composed_document_modulation_members() {
  namespace Document = hs_wasm::document_parameters;
  reset_globals();
  DocumentModulationProbe effect;
  effect.init();
  const auto read = [&] {
    ColorModulation::Config config;
    size_t matches = 0;
    effect.visit_document_modulations(
        [&](std::string_view resource, const auto &current) {
          if (resource == "field") {
            config = current;
            ++matches;
          }
        });
    HS_EXPECT_EQ(matches, size_t{1});
    return config;
  };
  const auto initial = read();
  const auto write = [&](std::string_view resource, std::string_view id,
                         float value) {
    return effect.edit_document_modulation(resource, [&](auto &candidate) {
      return Document::write(candidate, id, value);
    });
  };
  HS_EXPECT_EQ(write("field", "grid-speed", 0.03f), ParamSetResult::APPLIED);
  HS_EXPECT_EQ(read().grid.speed, 0.03f);
  HS_EXPECT_EQ(read().noise.speed, initial.noise.speed);
  HS_EXPECT_TRUE(effect.animations_paused());
  HS_EXPECT_EQ(write("field", "pattern-speed", 0.04f),
               ParamSetResult::READONLY);
  HS_EXPECT_EQ(write("field", "modulation-source", 0.0f),
               ParamSetResult::READONLY);
  HS_EXPECT_EQ(write("modulate", "grid-speed", 0.04f),
               ParamSetResult::READONLY);
  HS_EXPECT_EQ(write("missing", "grid-speed", 0.04f),
               ParamSetResult::UNKNOWN_PARAM);
  HS_EXPECT_EQ(write("field", "missing", 0.04f), ParamSetResult::UNKNOWN_PARAM);
  const auto before = read();
  HS_EXPECT_EQ(
      write("field", "grid-speed", std::numeric_limits<float>::quiet_NaN()),
      ParamSetResult::NON_FINITE);
  HS_EXPECT_EQ(write("field", "grid-frequency", -1.0f),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_TRUE(read() == before);
  HS_EXPECT_EQ(effect.edit_document_modulation("field",
                                               [](auto &candidate) {
                                                 candidate.source =
                                                     Pattern::SourceKind::NOISE;
                                                 return ParamSetResult::APPLIED;
                                               }),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_TRUE(read() == before);

  const auto reason_for = [](const auto &config, std::string_view id) {
    for (size_t i = 0; i < Document::Params::EXTRA_SCHEMA.size(); ++i)
      if (id == Document::Params::EXTRA_SCHEMA[i].id)
        return std::string_view(Document::reason(config, i));
    return std::string_view{};
  };
  ColorModulation::Config noise_config;
  noise_config.source = Pattern::SourceKind::NOISE;
  HS_EXPECT_TRUE(reason_for(noise_config, "pattern-contrast") ==
                 "inactive-variant");
  HS_EXPECT_TRUE(reason_for(noise_config, "pattern-speed") == "active-source");
  HS_EXPECT_TRUE(reason_for(noise_config, "grid-speed") == "inactive-source");
  HS_EXPECT_TRUE(reason_for(noise_config, "modulation-source") ==
                 "fixed-topology");
  HS_EXPECT_EQ(Document::write(noise_config, "pattern-contrast", 1.0f),
               ParamSetResult::READONLY);
  noise_config.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
  HS_EXPECT_TRUE(reason_for(noise_config, "pattern-contrast") ==
                 "active-source");
  HS_EXPECT_EQ(Document::write(noise_config, "pattern-contrast", 1.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(noise_config.noise.contrast, 1.0f);

  auto config = initial;
  config.grid.axis = math::Vector(1, 0, 0);
  const auto valid = config;
  HS_EXPECT_EQ(Document::write(config, "grid-axis-x", 0.0f),
               ParamSetResult::INADMISSIBLE);
  HS_EXPECT_TRUE(config == valid);
  for (const auto source :
       {Pattern::SourceKind::NOISE, Pattern::SourceKind::DIRECTIONAL_SINE,
        Pattern::SourceKind::SPHERE_INTERFERENCE}) {
    config = ColorModulation::Config{};
    config.source = source;
    config.evaluation = Pattern::Evaluation::DIRECT;
    const char *id = source == Pattern::SourceKind::NOISE ? "pattern-speed"
                     : source == Pattern::SourceKind::DIRECTIONAL_SINE
                         ? "sine-speed"
                         : "interference-speed";
    HS_EXPECT_EQ(Document::write(config, id, 0.0005f), ParamSetResult::APPLIED);
    if (source == Pattern::SourceKind::NOISE)
      HS_EXPECT_EQ(Document::write(config, id, 0.01f),
                   ParamSetResult::INADMISSIBLE);
    HS_EXPECT_EQ(Document::write(config, "grid-speed", 0.01f),
                 ParamSetResult::READONLY);
  }
}

} // namespace hs_test::composed_effect_tests
