/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/effect_identity.h"
#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <utility>
#include <vector>

/**
 * @file chain_host.h
 * @brief ShaderChain: the chain-interpreter preview effect. Renders an
 *        arbitrary compiled operator chain and exposes every chain parameter
 *        as "{instance}.{field-id}".
 */

#include "core/animation/preset_departure.h"
#include "core/color/palette_cycler.h"
#include "core/engine/engine.h"
#include "core/render/pullback/interpreter.h"
#include "core/render/spacetime/field.h"
#include "core/render/spacetime.h"
#include "workbench/shader/chain_snapshot.h"
#include "core/color/authored_palette.h"

namespace hs_test {
namespace shader_chain_tests {
struct ShaderChainWhiteBox;
} // namespace shader_chain_tests
} // namespace hs_test

/** @brief Initial program for the ShaderChain preview effect. */
inline constexpr Pullback::Interp::ChainEntryRequest
    SHADER_CHAIN_DEFAULT_CHAIN[] = {
        {"camera", "sphere.rotate.v2"},
        {"project", "project.stereographic.v2"},
        {"sample", "sample.grid.v4"},
        {"colorize", "colorize.generated-palette.v4"},
};

/** @brief One named value in an atomic chain parameter update. */
struct ShaderChainParameterWrite {
  const char *name;   ///< Registered "{instance}.{field-id}" parameter name.
  float value = 0.0f; ///< Requested value; enum fields take the option index.
  /// Explicit transition blend for a blended enum.
  std::optional<Pullback::Interp::EnumBlend> blend{};
};

/** @brief Endpoint parameters and timing for a source preview. */
struct ShaderChainSourceMorphWrite {
  std::string_view instance;                       ///< The source instance.
  std::span<const ShaderChainParameterWrite> from; ///< Outgoing source values.
  std::span<const ShaderChainParameterWrite> to;   ///< Incoming source values.
  Pullback::Interp::SourceMorphTime time; ///< Edge timing and evaluation.
};

/** @brief Endpoint parameters and mix for a modulation or palette blend. */
struct ShaderChainColorMorphWrite {
  std::string_view instance; ///< Modulation or colorize instance.
  std::span<const ShaderChainParameterWrite> from; ///< Outgoing controls.
  std::span<const ShaderChainParameterWrite> to;   ///< Incoming controls.
  float mix;                                       ///< Incoming weight.
  bool snap; ///< Discard the previous temporal interval on a preview seek.
};

/** @brief A sampled timed departure in the editable preset transport. */
struct ShaderChainDeparture {
  /// Visual transform selected on the outgoing edge.
  enum class Kind { LERP, FADE, COLLAPSE, CRUMBLE, MELT, CIRCLE };
  static constexpr float MAX_ANTIALIAS_WIDTH =
      Segue::Preset::Circle::MAX_ANTIALIAS_WIDTH; ///< In canvas pixels.
  Kind kind = Kind::LERP;                         ///< Sampled policy.
  uint32_t seed = 0;       ///< Stable hash of the edge endpoints.
  float control = 0.0f;    ///< Crumble noise or Melt viscosity.
  float antialias = 0.0f;  ///< Circle edge blend width in canvas pixels.
  uint16_t duration = 0;   ///< Timed edge length, or zero outside a preview.
  uint16_t evaluation = 0; ///< Zero primes the source.
  bool freeze_outgoing =
      false;            ///< Suspend clocks on exit and on Crumble entry.
  bool adopted = false; ///< The target has replaced the outgoing preset.
  bool hold = false;    ///< Keep the final evaluation still during a seek.

  EasingFn easing = math::ease_linear; ///< Curve for the departure geometry.

  /// @return Whether this edge drains toward the south pole.
  bool polar() const { return kind == Kind::CRUMBLE || kind == Kind::MELT; }

  /// @return Whether this is the black handoff before target advancement.
  bool clear() const {
    return polar() && evaluation == Segue::Preset::clear_step(duration);
  }

  /// @return Local clock for either polar fall.
  float descent() const {
    if (!polar())
      return 0.0f;
    return Segue::Preset::polar_progress(evaluation, duration, easing);
  }
};

/** @brief Transient state of a sampled preview write. */
struct ShaderChainPreview {
  /// Source endpoint values and edge evaluation, or null.
  const ShaderChainSourceMorphWrite *morph = nullptr;
  /// Authored spatial/displacement modulation endpoints.
  std::span<const ShaderChainColorMorphWrite> modulations{};
  /// Authored palette endpoints and their sample weight, or null.
  const ShaderChainColorMorphWrite *palette = nullptr;
  float opacity = 1.0f;        ///< Brightness in [0, 1].
  float height_scale = 1.0f;   ///< Latitude scale in [0, 1].
  ShaderChainDeparture edge{}; ///< Timed sample and outgoing motion policy.
};

/** @brief One independently animated preset in the Shader Workbench. */
class ShaderChainEndpoint {
  template <int, int> friend class ShaderChain;
  friend struct ::hs_test::shader_chain_tests::ShaderChainWhiteBox;

  using ModulationParams = Pullback::Interp::Op::ModulationParams;
  using PaletteParams = Pullback::Interp::Op::GeneratedPaletteParams;
  using PaletteMode = Pullback::Interp::Op::PaletteMode;
  using PaletteType = Pullback::Interp::Op::PaletteType;

  static bool is_modulation(const Pullback::Interp::ChainProgram::ChainOp &op) {
    return op.op->runtime.modulation_key != nullptr;
  }

  static ModulationParams &modulation_params(void *block) {
    return *static_cast<ModulationParams *>(block);
  }

  const ModulationParams &modulation_params(size_t index) const {
    return *reinterpret_cast<const ModulationParams *>(
        program.param_block(index));
  }

  static constexpr size_t MAX_MODULATION_LAYERS =
      Pullback::Interp::MAX_CHAIN_PARAMS /
      Pullback::Interp::Op::ModulationParams::EXTRA_SCHEMA.size();

  struct LayerMorph {
    ModulationParams spatial;
    Pullback::Interp::ModulationMorph blend;
  };

  struct PaletteMorph {
    PaletteParams from, to;
    float mix;
  };

  struct LayerResources {
    std::optional<LayerMorph> morph;
    std::array<char, Pullback::Interp::MAX_INSTANCE_ID + 1> name{};
    std::string_view key;
    bool used = false;
    Pullback::Modulation::BakedResources<> modulation;
    Pullback::Modulation::Prepared previous;
    std::array<int8_t, Pattern::SphereLutView::SIZE> previous_pattern{};
  };

  /** @brief Engine-owned shared resources the FrameContext borrows. */
  struct Resources {
    std::array<Pixel, HueRotationLutView::SIZE> hue_rotation_lut{};
    HueRotationGamutMask hue_rotation_gamut;
    std::array<LayerResources, MAX_MODULATION_LAYERS> layers;
    std::array<Pullback::Interp::ModulationMorph, MAX_MODULATION_LAYERS> morphs,
        previous_morphs;
    std::array<Pullback::Modulation::Endpoint, MAX_MODULATION_LAYERS> endpoints;
    std::array<Pullback::Modulation::Endpoint, MAX_MODULATION_LAYERS>
        previous_endpoints;
    Spacetime::FrameHistory<Pullback::Interp::FrameContext> context;
    BakedPaletteStorage previous_palette;
    AuthoredPaletteResources palette_selection;
    std::optional<PaletteMorph> palette_morph;
    AuthoredPaletteResources palette_to;
    BakedPaletteStorage palette_blend;
    bool palette_blend_baked = false;
    std::array<Pixel, HueRotationLutView::SIZE> previous_hue_rotation{};
    HueRotationGamutMask previous_hue_rotation_gamut;
  };

  /** @brief The committed program's colorize entry. */
  struct ColorizeTap {
    int index = -1;
    const Pullback::Interp::Op::GeneratedPaletteParams *params = nullptr;
  };

  LayerResources &modulation_resources(std::string_view key) {
    for (auto &layer : resources->layers)
      if (layer.used && layer.key == key)
        return layer;
    for (auto &layer : resources->layers)
      if (!layer.used) {
        layer.used = true;
        std::copy(key.begin(), key.end(), layer.name.begin());
        layer.name[key.size()] = '\0';
        layer.key = std::string_view(layer.name.data(), key.size());
        layer.modulation.reset();
        return layer;
      }
    HS_CHECK(false, "ShaderChain: modulation resource capacity exceeded");
    return resources->layers[0];
  }

  Pullback::Interp::ChainProgram program;
  /** Refreshed on every commit; the param block it points at stays put until
      the next compile. */
  ColorizeTap colorize;
  Resources *resources = nullptr;
  GeneratedPaletteBank generated_palettes;

  static constexpr float DEFAULT_CHROMA =
      Pullback::Color::ColorParams{}.palette_chroma;

  Arena &arena;
  float sample_radius;

  ShaderChainEndpoint(Arena &storage, float radius)
      : arena(storage), sample_radius(radius) {}

  void init_endpoint() {
    resources = arena.make<Resources>();
    static_assert(
        Pullback::Interp::CHAIN_ARENA_BYTES % sizeof(std::max_align_t) == 0);
    uint8_t *block_a = allocate_chain_block();
    uint8_t *block_b = allocate_chain_block();
    program.bind_storage(block_a, block_b);
    program.bind_temporal_storage(
        {allocate_chain_block(), Pullback::Interp::CHAIN_ARENA_BYTES},
        {allocate_chain_block(), Pullback::Interp::CHAIN_ARENA_BYTES});
    generated_palettes.init(arena, DEFAULT_CHROMA, math::ease_in_out_sin);
  }

  uint8_t *allocate_chain_block() {
    return reinterpret_cast<uint8_t *>(arena.allocate_n<std::max_align_t>(
        Pullback::Interp::CHAIN_ARENA_BYTES / sizeof(std::max_align_t)));
  }

  ColorizeTap find_colorize_tap() {
    const auto ops = program.ops();
    for (size_t index = ops.size(); index-- > 0;)
      if (std::string_view(ops[index].op->operator_id) ==
          Pullback::Interp::Op::ColorizeGeneratedPaletteV4::ID)
        return {static_cast<int>(index),
                reinterpret_cast<const Pullback::Interp::Op::
                                     ColorizeGeneratedPaletteV4::Params *>(
                    program.param_block(index))};
    HS_CHECK(false, "ShaderChain: compiled program has no colorize entry");
    return {};
  }

  void advance_clocks() {
    program.advance([&](size_t index, const void *params) -> const void * {
      const auto &op = program.ops()[index];
      if (is_modulation(op)) {
        const auto &layer = modulation_resources(op.instance);
        if (layer.morph)
          return &layer.morph->spatial;
      }
      return params;
    });
    update_palette(true);
  }

  void update_palette(bool advance) {
    float chroma = colorize.params->palette_chroma;
    float cycle_speed = colorize.params->palette_cycle_speed;
    const auto *journey = colorize.params;
    auto mode = static_cast<PaletteMode>(colorize.params->palette_mode);
    std::optional<PaletteMode> second_mode;
    if (const auto &morph = resources->palette_morph) {
      const bool from_cycling = morph->mix < 1.0f && uses_cycle(morph->from);
      const bool to_cycling = morph->mix > 0.0f && uses_cycle(morph->to);
      if (from_cycling)
        mode = static_cast<PaletteMode>(morph->from.palette_mode);
      if (from_cycling && mode == PaletteMode::JOURNEY)
        journey = &morph->from;
      else if (to_cycling && static_cast<PaletteMode>(morph->to.palette_mode) ==
                                 PaletteMode::JOURNEY)
        journey = &morph->to;
      if (from_cycling != to_cycling) {
        chroma = from_cycling ? morph->from.palette_chroma
                              : morph->to.palette_chroma;
        cycle_speed = from_cycling ? morph->from.palette_cycle_speed
                                   : morph->to.palette_cycle_speed;
      }
      if (to_cycling) {
        const auto to_mode = static_cast<PaletteMode>(morph->to.palette_mode);
        if (from_cycling)
          second_mode = to_mode;
        else
          mode = to_mode;
      }
    }
    generated_palettes.set_chroma(chroma, journey->palette_diversity,
                                  journey->palette_contrast);
    generated_palettes.step(mode, second_mode, advance ? cycle_speed : 0.0f);
  }

  static bool uses_cycle(const PaletteParams &params) {
    return params.palette_type ==
           static_cast<uint8_t>(PaletteType::CYCLING_GENERATED);
  }

  const BakedPalette &selected_palette(const PaletteParams &params,
                                       AuthoredPaletteResources &storage) {
    if (uses_cycle(params))
      return generated_palettes.palette(
          static_cast<PaletteMode>(params.palette_mode));
    return storage.prepare(arena, params, params.palette_chroma);
  }

  const BakedPalette &blended_palette(const PaletteMorph &morph) {
    if (morph.mix == 0.0f)
      return selected_palette(morph.from, resources->palette_selection);
    if (morph.mix == 1.0f)
      return selected_palette(morph.to, resources->palette_selection);
    const auto &from =
        selected_palette(morph.from, resources->palette_selection);
    const auto &to = selected_palette(morph.to, resources->palette_to);
    if (!resources->palette_blend_baked) {
      resources->palette_blend.bake_blend(arena, from, to, morph.mix);
      resources->palette_blend_baked = true;
    } else
      resources->palette_blend.rebake_crossfade(from, to, morph.mix);
    return resources->palette_blend.view();
  }

  /** @brief Builds the per-frame snapshot, baking hue LUTs when active. */
  Pullback::Interp::FrameContext make_frame_context(const ColorizeTap &tap) {
    Pullback::Interp::FrameContext ctx;
    ctx.angular_sample_radius = sample_radius;
    ctx.palettes = {&generated_palettes.palette(PaletteMode::TRIADIC),
                    &generated_palettes.palette(PaletteMode::COMPLEMENTARY),
                    &generated_palettes.palette(PaletteMode::ANALOGOUS),
                    &generated_palettes.palette(PaletteMode::JOURNEY)};
    if (const auto &morph = resources->palette_morph)
      ctx.palettes.fill(&blended_palette(*morph));
    else if (!uses_cycle(*tap.params))
      ctx.palettes[tap.params->palette_mode] =
          &selected_palette(*tap.params, resources->palette_selection);
    size_t count = 0;
    size_t morph_count = 0;
    bool hue_active = false;
    const auto ops = program.ops();
    for (size_t index = 0; index < ops.size(); ++index) {
      const auto key = ops[index].op->runtime.modulation_key;
      if (!is_modulation(ops[index]))
        continue;
      const auto &params = modulation_params(index);
      auto &clock = *static_cast<Pullback::Interp::Op::ModulationClockState *>(
          program.state_block(index));
      auto &layer = modulation_resources(key(&clock));
      const auto &recipe =
          layer.morph ? layer.morph->spatial.modulation : params.modulation;
      Pullback::Modulation::synchronize(clock.modulation, recipe);
      HS_CHECK(count < MAX_MODULATION_LAYERS,
               "ShaderChain: modulation endpoint capacity exceeded");
      const Pullback::Modulation::Prepared *prepared = nullptr;
      if (recipe.source != Pattern::SourceKind::DISPLACEMENT)
        prepared = &layer.modulation.prepare(recipe, clock.modulation);
      resources->endpoints[count++] = {layer.key, prepared};
      if (layer.morph) {
        const auto &blend = layer.morph->blend;
        resources->morphs[morph_count++] = blend;
        hue_active |=
            blend.from.kind == ColorModulation::Mechanic::HUE_ROTATION &&
            (blend.from.amount != 0.0f || blend.to.amount != 0.0f);
      }
      hue_active |= params.modulation.enabled &&
                    params.modulation.mechanic.kind ==
                        ColorModulation::Mechanic::HUE_ROTATION &&
                    params.modulation.mechanic.amount != 0.0f;
    }
    ctx.modulations = std::span(resources->endpoints).first(count);
    ctx.modulation_morphs = std::span(resources->morphs).first(morph_count);
    if (hue_active) {
      const size_t palette_index = tap.params->palette_mode;
      prepare_hue_rotation_lut(std::span<Pixel, HueRotationLutView::SIZE>(
                                   resources->hue_rotation_lut),
                               *ctx.palettes[palette_index],
                               &resources->hue_rotation_gamut);
      ctx.hue_rotation_lut = resources->hue_rotation_lut.data();
      ctx.hue_rotation_gamut = &resources->hue_rotation_gamut;
    }
    return ctx;
  }

  /**
   * @brief Retains this frame's params, operator state, palette and hue
   *        tables as the previous endpoint.
   * @param ctx Frame context the frame was drawn with.
   */
  void capture_history(const Pullback::Interp::FrameContext &ctx) {
    program.capture_history();
    Pullback::Interp::FrameContext previous = ctx;
    // The retained colorize stage reads a single baked endpoint, including during morphs.
    const auto &selected = *ctx.palettes[colorize.params->palette_mode];
    auto &copy = resources->previous_palette;
    if (resources->context.initialized)
      copy.rebake_copy(selected);
    else
      copy.clone_from(selected, arena);
    previous.palettes.fill(&copy.view());
    if (ctx.hue_rotation_lut != nullptr) {
      std::copy_n(ctx.hue_rotation_lut, resources->previous_hue_rotation.size(),
                  resources->previous_hue_rotation.data());
      previous.hue_rotation_lut = resources->previous_hue_rotation.data();
      if (ctx.hue_rotation_gamut) {
        resources->previous_hue_rotation_gamut = *ctx.hue_rotation_gamut;
        previous.hue_rotation_gamut = &resources->previous_hue_rotation_gamut;
      }
    }
    for (size_t index = 0; index < ctx.modulations.size(); ++index) {
      const auto &endpoint = ctx.modulations[index];
      auto &layer = modulation_resources(endpoint.key);
      resources->previous_endpoints[index] = {
          endpoint.key,
          Pullback::Modulation::retain(endpoint.prepared, layer.previous,
                                       layer.previous_pattern)};
    }
    previous.modulations =
        std::span(resources->previous_endpoints).first(ctx.modulations.size());
    std::copy(ctx.modulation_morphs.begin(), ctx.modulation_morphs.end(),
              resources->previous_morphs.begin());
    previous.modulation_morphs = std::span(resources->previous_morphs)
                                     .first(ctx.modulation_morphs.size());
    resources->context.capture(previous);
  }

  ChainSnapshotRestoreResult restore_endpoint(const ChainSnapshot &snapshot) {
    using Result = ChainSnapshotRestoreResult;
    using namespace Pullback::Interp;
    if (!ChainSnapshot::supports(snapshot.schema_version))
      return Result::UNSUPPORTED_VERSION;
    if (snapshot.chain.empty() || snapshot.chain.size() > MAX_CHAIN_OPS ||
        snapshot.parameters.size() > MAX_CHAIN_PARAMS ||
        snapshot.modulation.size() > MAX_CHAIN_OPS ||
        (snapshot.runtime && snapshot.runtime->size() > MAX_CHAIN_OPS))
      return Result::INVALID_LENGTH;
    if (snapshot.palette_bank &&
        !GeneratedPaletteBank::valid_snapshot(*snapshot.palette_bank))
      return Result::INVALID_VALUE;
    ChainEntryRequest requests[MAX_CHAIN_OPS];
    for (size_t index = 0; index < snapshot.chain.size(); ++index)
      requests[index] = {snapshot.chain[index].instance,
                         snapshot.chain[index].operator_id};
    const auto refusal = program.compile(
        std::span<const ChainEntryRequest>(requests, snapshot.chain.size()),
        [&](std::span<const ChainProgram::ChainOp> ops, uint8_t *base) {
          if (!apply_snapshot_parameters(ops, base, snapshot))
            return false;
          if (plane_bound_overflow(ops, [&](size_t index) {
                return static_cast<const void *>(base +
                                                 ops[index].param_offset);
              }) >= 0)
            return false;
          size_t runtime_count = 0;
          size_t modulation_count = 0;
          for (size_t index = 0; index < ops.size(); ++index)
            if (!apply_snapshot_instance(ops, index, base, snapshot,
                                         runtime_count, modulation_count))
              return false;
          return modulation_count == snapshot.modulation.size() &&
                 (!snapshot.runtime ||
                  runtime_count == snapshot.runtime->size());
        },
        false);
    if (refusal.code != ChainStatus::OK)
      return refusal.code == ChainStatus::MALFORMED_PAYLOAD
                 ? Result::INVALID_VALUE
                 : Result::INVALID_CHAIN;
    colorize = find_colorize_tap();
    GeneratedPaletteBank::Snapshot palette;
    palette.chroma = colorize.params->palette_chroma;
    palette.hues.fill(GeneratedPaletteBank::HUE_STEP);
    generated_palettes.restore_snapshot(snapshot.palette_bank.value_or(palette),
                                        colorize.params->palette_diversity,
                                        colorize.params->palette_contrast);
    for (auto &layer : resources->layers) {
      layer.used = false;
      layer.modulation.reset();
    }
    return Result::APPLIED;
  }

  template <typename Entry>
  static const Entry *unique_for_instance(const std::vector<Entry> &entries,
                                          std::string_view instance) {
    const Entry *selected = nullptr;
    for (const auto &entry : entries)
      if (entry.instance == instance) {
        if (selected != nullptr)
          return nullptr;
        selected = &entry;
      }
    return selected;
  }

  /** @brief Whether a saved name is a spherical ribbon source's retired
   * Material parameter, which carries no current field.
   * @param ops Compiled chain.
   * @param name Saved parameter name. */
  static bool
  retired_material(std::span<const Pullback::Interp::ChainProgram::ChainOp> ops,
                   std::string_view name) {
    using namespace Pullback::Interp;
    constexpr std::string_view SUFFIX = ".material";
    if (!name.ends_with(SUFFIX))
      return false;
    name.remove_suffix(SUFFIX.size());
    return std::any_of(ops.begin(), ops.end(), [&](const auto &op) {
      const std::string_view id = op.op->operator_id;
      return name == op.instance && (id == Op::SampleSphericalKnotwork::ID ||
                                     id == Op::SampleSphericalTruchet::ID);
    });
  }

  static bool apply_snapshot_parameters(
      std::span<const Pullback::Interp::ChainProgram::ChainOp> ops,
      uint8_t *base, const ChainSnapshot &snapshot) {
    using namespace Pullback::Interp;
    for (size_t write_index = 0; write_index < snapshot.parameters.size();
         ++write_index) {
      const auto &write = snapshot.parameters[write_index];
      if (!std::isfinite(write.value))
        return false;
      for (size_t earlier = 0; earlier < write_index; ++earlier)
        if (snapshot.parameters[earlier].name == write.name)
          return false;
      bool found = false;
      for (const auto &op : ops)
        for (uint16_t field = 0; field < op.op->schema_count; ++field) {
          const auto &info = op.op->schema[field];
          if (write.name !=
              reinterpret_cast<const char *>(base + op.name_offset +
                                             field * PER_PARAM_NAME_BYTES))
            continue;
          if (is_modulation(op))
            return false;
          float value = write.value;
          if (value ==
                  static_cast<float>(Pullback::Source::RETIRED_TILING_OUTPUT) &&
              std::string_view(info.id) == "output" &&
              std::string_view(op.op->operator_id) ==
                  Op::SampleSphericalTiling::ID)
            value = static_cast<uint8_t>(Pullback::Source::TilingOutput::FACES);
          if (!Pullback::field_value_admitted(info, value))
            return false;
          write_field_value(*op.op, base + op.param_offset, field, value);
          found = true;
        }
      if (!found && !retired_material(ops, write.name))
        return false;
    }
    return true;
  }

  static bool apply_snapshot_instance(
      std::span<const Pullback::Interp::ChainProgram::ChainOp> ops,
      size_t index, uint8_t *base, const ChainSnapshot &snapshot,
      size_t &runtime_count, size_t &modulation_count) {
    using namespace Pullback::Interp;
    const auto &op = ops[index];
    void *params = base + op.param_offset;
    if (is_modulation(op)) {
      const auto *selected =
          unique_for_instance(snapshot.modulation, op.instance);
      if (selected == nullptr || !Pullback::Modulation::valid(selected->recipe))
        return false;
      modulation_params(params).modulation = selected->recipe;
      ++modulation_count;
    }
    if (admission_refusal(ops, index, params, [&](size_t upstream) {
          return base + ops[upstream].param_offset;
        }))
      return false;
    if (!snapshot.runtime)
      return true;
    void *state = base + op.state_offset;
    const auto initial = op.op->runtime.capture_state(state);
    if (std::holds_alternative<std::monostate>(initial))
      return true;
    const auto *selected = unique_for_instance(*snapshot.runtime, op.instance);
    if (selected == nullptr ||
        !op.op->runtime.restore_state(state, selected->state))
      return false;
    if (is_modulation(op)) {
      const auto &config = modulation_params(params).modulation;
      const auto &clock =
          static_cast<const Op::ModulationClockState *>(state)->modulation;
      if (clock.source != config.source || clock.version != config.version)
        return false;
    }
    ++runtime_count;
    return true;
  }

  static float read_field_value(const Pullback::Interp::OperatorDescriptor &op,
                                const void *params, uint16_t field) {
    const void *address =
        op.runtime.param_address(const_cast<void *>(params), field);
    return op.schema[field].enum_count > 0
               ? static_cast<float>(*static_cast<const uint8_t *>(address))
               : *static_cast<const float *>(address);
  }

  static void write_field_value(const Pullback::Interp::OperatorDescriptor &op,
                                void *params, uint16_t field, float value) {
    Pullback::store_field_value(op.schema[field],
                                op.runtime.param_address(params, field), value);
  }

  template <typename ParamsAt>
  static const char *admission_refusal(
      std::span<const Pullback::Interp::ChainProgram::ChainOp> ops,
      size_t index, void *params, ParamsAt params_at) {
    const auto &op = *ops[index].op;
    for (uint16_t field = 0; field < op.schema_count; ++field) {
      const auto &info = op.schema[field];
      const float value = read_field_value(op, params, field);
      if (!Pullback::field_value_admitted(info, value))
        return "Parameter is outside its schema range";
    }
    if (const char *warning = op.runtime.validate(params))
      return warning;
    if (op.runtime.requires_edge_distance &&
        op.runtime.requires_edge_distance(params)) {
      bool edge_distance_available = false;
      for (size_t upstream = 0; upstream < index; ++upstream)
        if (ops[upstream].op->input == Pullback::Interp::CarrierId::SPHERE &&
            ops[upstream].op->output == Pullback::Interp::CarrierId::PLANE) {
          const auto &projection = *ops[upstream].op;
          const auto available = projection.runtime.edge_distance_available;
          edge_distance_available = available
                                        ? available(params_at(upstream))
                                        : projection.edge_distance_available;
        }
      if (!edge_distance_available)
        return "Edge-fade requires a projection with edge distance";
    }
    return nullptr;
  }
};

/**
 * @brief Stage-program interpreter effect over the pullback operator table.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Owns the chain arenas, the shared color resources the FrameContext
 * borrows, and the dynamic parameter schema. Presets belong to the document
 * layer.
 */
template <int W, int H>
class ShaderChain : public Effect, private ShaderChainEndpoint {
public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::ShaderChain::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /// One {instance, operator} program entry.
  using ChainEntryRequest = Pullback::Interp::ChainEntryRequest;
  /// Compile outcome: status code and offending entry index.
  using ChainRefusal = Pullback::Interp::ChainRefusal;
  /// Compile status code.
  using ChainStatus = Pullback::Interp::ChainStatus;

  /// Enables POV column strobing.
  ShaderChain()
      : Effect(W, H, {.strobe = true}),
        ShaderChainEndpoint(persistent_arena,
                            0.125f * std::min(math::RADIANS_PER_COLUMN<W>,
                                              math::RADIANS_PER_ROW<H>)) {}

  /** @brief Allocates chain storage and color resources, compiles the default
      chain, and registers its parameters. */
  void init() override {
    use_parameter_storage(persistent_arena,
                          persistent_arena.allocate_n<ParamDef>(PARAM_CAPACITY),
                          PARAM_CAPACITY);
    init_endpoint();
#if HS_ENABLE_PARAM_GUI_BRIDGE
    candidates = persistent_arena.allocate_n<ParameterCandidates>(1)->blocks;
#endif

    const ChainRefusal refusal = set_chain(
        std::span<const ChainEntryRequest>(SHADER_CHAIN_DEFAULT_CHAIN));
    HS_CHECK(refusal.code == ChainStatus::OK,
             "ShaderChain: the default chain must compile");
  }

  /**
   * @brief Compiles a program shape transactionally.
   * @param request Ordered program entries.
   * @return The compile refusal; {OK, -1} on commit.
   * @details On commit the parameter definitions are rebuilt and the schema
   * generation bumped BEFORE returning, so preset values never apply against a
   * stale definition snapshot. A refusal leaves the previous program, its
   * registered definitions, and all live instance state untouched.
   */
  ChainRefusal set_chain(std::span<const ChainEntryRequest> request) {
    const ChainRefusal refusal = program.compile(request);
    if (refusal.code == ChainStatus::OK) {
      program_committed();
      reconcile_modulation_resources();
    }
    return refusal;
  }

  /**
   * @brief Borrows the compiled entries until the next program replacement.
   * @return Compiled entries in program order.
   */
  std::span<const Pullback::Interp::ChainProgram::ChainOp> chain_ops() const {
    return program.ops();
  }

  /**
   * @brief Captures program shape, parameter values, runtime state, palette
   *        bank and pause flag.
   * @return Snapshot that restore_snapshot() accepts.
   */
  ChainSnapshot snapshot() const {
    ChainSnapshot out;
    out.animations_paused = animations_paused();
    out.palette_bank = generated_palettes.snapshot();
    out.runtime.emplace();
    const auto ops = program.ops();
    for (size_t index = 0; index < ops.size(); ++index) {
      const auto &op = ops[index];
      out.chain.push_back({op.instance, op.op->operator_id});
      const bool modulated = is_modulation(op);
      if (modulated) {
        const auto &params = modulation_params(index);
        out.modulation.push_back({op.instance, params.modulation});
      }
      if (!modulated) {
        for (uint16_t field = 0; field < op.op->schema_count; ++field) {
          const float value =
              read_field_value(*op.op, program.param_block(index), field);
          out.parameters.push_back({program.param_name(index, field), value});
        }
      }
      auto state = op.op->runtime.capture_state(program.state_block(index));
      if (modulated) {
        auto &clock =
            std::get<Pullback::Interp::ModulationClockSnapshot>(state);
        const auto &params = modulation_params(index);
        Pullback::Modulation::synchronize(clock.modulation, params.modulation);
      }
      if (!std::holds_alternative<std::monostate>(state))
        out.runtime->push_back({op.instance, std::move(state)});
    }
    return out;
  }

  /**
   * @brief Recompiles and restores a snapshot transactionally.
   * @param snapshot State from snapshot().
   * @return APPLIED on commit; otherwise the refusal, with prior state kept.
   */
  ChainSnapshotRestoreResult restore_snapshot(const ChainSnapshot &snapshot) {
    const auto result = ShaderChainEndpoint::restore_endpoint(snapshot);
    if (result != ChainSnapshotRestoreResult::APPLIED)
      return result;
    program_committed();
    setAnimationsPaused(snapshot.animations_paused);
    return ChainSnapshotRestoreResult::APPLIED;
  }

  /**
   * @brief Advances clocks and palettes, prepares the program, and renders
   *        one frame.
   * @details With temporal sampling, each column samples params, operator
   * state and colour resources between the retained and current endpoints;
   * entries whose topology or snapping fields change are evaluated at both
   * endpoints and blended. The first frame, a recompile, and an interval
   * `ChainProgram::history_continuous` rejects draw the current endpoint in
   * every column.
   */
  void draw_frame() override {
    Canvas canvas(*this);
    if (departure.clear()) {
      canvas.fill_display_clip(Pixel{});
      return;
    }
    begin_evaluation();
    const Pullback::Interp::FrameContext ctx = make_frame_context(colorize);
    program.prepare(ctx);
    program.check_ready();
    const bool temporal = !Spacetime::flat_surface() &&
                          resources->context.initialized &&
                          program.history_continuous();
    const auto mapped = [&](const auto &rows) {
      if (temporal) {
        draw_columns(canvas, ctx, rows);
      } else {
        Scan::Shader::draw_columns<W, H>(
            canvas, [&](int) { return ChainShader{&program, &ctx}; }, rows);
      }
    };
    if (outgoing) {
      draw_circle(canvas, ctx, temporal);
    } else if (const float t = departure.descent();
               departure.polar() && (departure.adopted ? t < 1.0f : t > 0.0f)) {
      canvas.fill_display_clip(Pixel{});
      if (departure.kind == ShaderChainDeparture::Kind::MELT)
        mapped(Scan::MeltRows<W, H>(t, departure.control, departure.seed,
                                    departure.adopted));
      else
        mapped(Scan::CrumbleRows<W, H>(t, departure.control, departure.seed,
                                       departure.adopted));
    } else if (departure.kind == ShaderChainDeparture::Kind::COLLAPSE &&
               departure.duration) {
      mapped(Scan::CollapseRows<W, H>(preview_height, departure.evaluation,
                                      departure.duration, departure.easing,
                                      departure.adopted));
    } else if (preview_height < 1.0f) {
      mapped(Scan::CollapseRows<W, H>(preview_height));
    } else if (temporal) {
      draw_columns(canvas, ctx);
    } else {
      const ChainShader shader{&program, &ctx};
      Scan::Shader::draw<W, H, 1>(canvas, shader);
    }
    if (temporal)
      program.prepare(ctx);
    if (preview_opacity < 1.0f)
      canvas.scale_display_clip(preview_opacity);
    if (departure.evaluation == departure.duration && !departure.hold) {
      capture_history(ctx);
      departure = {};
    }
  }

#if HS_ENABLE_PARAM_GUI_BRIDGE
  /** @brief Discards the retained endpoint of the live and outgoing programs. */
  void clear_history() {
    program.clear_history();
    if (outgoing)
      outgoing->endpoint.program.clear_history();
  }

  /**
   * @brief Validates the final parameter state, then commits every write.
   * @param writes Named parameter writes.
   * @param preview Transient state to install; allows enum blends and keeps
   *        animation running. Empty makes a committed write.
   * @return APPLIED, or the first refusal with nothing committed.
   */
  ParamSetResult update_parameters(
      std::span<const ShaderChainParameterWrite> writes,
      const std::optional<ShaderChainPreview> &preview = std::nullopt) {
    const auto [morph, modulations, palette, opacity, height_scale, edge] =
        preview.value_or(ShaderChainPreview{});
    if (!(opacity >= 0.0f && opacity <= 1.0f && height_scale >= 0.0f &&
          height_scale <= 1.0f))
      return ParamSetResult::INADMISSIBLE;
    if (writes.size() > Pullback::Interp::MAX_CHAIN_PARAMS)
      return ParamSetResult::TOO_LONG;
    if (modulations.size() > MAX_MODULATION_LAYERS)
      return ParamSetResult::TOO_LONG;
    std::array<LayerMorph, MAX_MODULATION_LAYERS> staged_modulations{};
    std::optional<PaletteMorph> staged_palette;
    const auto ops = program.ops();
    alignas(std::max_align_t) uint8_t source_from[PARAM_BYTES];
    alignas(std::max_align_t) uint8_t source_to[PARAM_BYTES];
    size_t source_index = 0;
    if (morph != nullptr) {
      if (!morph->time.easing || morph->time.duration == 0 ||
          morph->time.evaluation > morph->time.duration)
        return ParamSetResult::INADMISSIBLE;
      const auto found = find_instance(morph->instance);
      if (!found)
        return ParamSetResult::UNKNOWN_PARAM;
      source_index = *found;
      if (!Pullback::Interp::supports_source_morph(*ops[source_index].op) ||
          ops[source_index].stride == 2)
        return ParamSetResult::INADMISSIBLE;
    }
    bool animated = false;
    bool interrupted = false;
    const auto refusal = stage_candidates(0, ops.size(), [&] {
      if (!preview)
        for (size_t index = 0; index < ops.size(); ++index)
          if (const auto set = ops[index].op->runtime.set_enum_blend)
            interrupted |= set(candidates[index], std::nullopt);
      for (const auto &write : writes) {
        if (write.name == nullptr)
          return ParamSetResult::MALFORMED_PAYLOAD;
        const ParamDef *parameter = getParameters().find(write.name);
        if (parameter == nullptr)
          return ParamSetResult::UNKNOWN_PARAM;
        float value = write.value;
        const ParamSetResult result = parameter->normalize(value);
        if (result != ParamSetResult::APPLIED)
          return result;
        const auto field = find_named_field(write.name);
        if (field) {
          const auto &op = *ops[field->index].op;
          if (write.blend) {
            if (!preview || !op.schema[field->field].blend ||
                op.runtime.set_enum_blend == nullptr)
              return ParamSetResult::INADMISSIBLE;
            const auto &blend = *write.blend;
            const auto mix_status = blend_mix_status(blend.mix);
            if (mix_status != ParamSetResult::APPLIED)
              return mix_status;
            if (blend.from >= op.schema[field->field].enum_count ||
                blend.to >= op.schema[field->field].enum_count)
              return ParamSetResult::INADMISSIBLE;
            value = blend.mix < 1.0f ? blend.from : blend.to;
          }
          if (op.schema[field->field].blend && op.runtime.set_enum_blend)
            op.runtime.set_enum_blend(candidates[field->index], write.blend);
          write_candidate(*parameter, field->index, field->field, value);
        } else if (write.blend) {
          return ParamSetResult::INADMISSIBLE;
        }
        animated |= parameter->animated;
      }
      if (!modulations.empty()) {
        const auto result =
            stage_modulation_morphs(modulations, staged_modulations);
        if (result != ParamSetResult::APPLIED)
          return result;
      }
      if (palette) {
        const auto result =
            stage_palette_morph(*palette, staged_palette.emplace());
        if (result != ParamSetResult::APPLIED)
          return result;
      }
      if (morph != nullptr) {
        const auto from_result =
            stage_morph_endpoint(source_index, source_from, morph->from);
        if (from_result != ParamSetResult::APPLIED)
          return from_result;
        return stage_morph_endpoint(source_index, source_to, morph->to);
      }
      return ParamSetResult::APPLIED;
    });
    if (refusal.result != ParamSetResult::APPLIED) {
      if (refusal.warning != nullptr) {
        refused_name = written_name(writes, refusal.first, refusal.last);
        if (!refused_name &&
            ops[refusal.first].op->runtime.requires_edge_distance)
          for (size_t i = 0; i < refusal.first; ++i)
            if (ops[i].op->runtime.edge_distance_available)
              refused_name = written_name(writes, i, i);
        refusal_warning = refusal.warning;
      }
      return refusal.result;
    }
    if (morph != nullptr &&
        ops[source_index].op->runtime.translation_lattice != nullptr) {
      const auto overflows = [&](const void *endpoint) {
        return Pullback::Interp::plane_bound_overflow(ops, [&](size_t index) {
                 return index == source_index
                            ? endpoint
                            : static_cast<const void *>(candidates[index]);
               }) >= 0;
      };
      const auto refuse_endpoint = [&](const auto &endpoint_writes) {
        refused_name = written_name(writes, 0, source_index);
        if (refused_name == nullptr)
          refused_name =
              written_name(endpoint_writes, source_index, source_index);
        refusal_warning = Pullback::Interp::PLANE_GROWTH_WARNING;
        return ParamSetResult::INADMISSIBLE;
      };
      if (overflows(source_from))
        return refuse_endpoint(morph->from);
      if (overflows(source_to))
        return refuse_endpoint(morph->to);
    }
    if (!select_evaluation(edge))
      return ParamSetResult::INADMISSIBLE;
    for (size_t index = 0; index < ops.size(); ++index)
      std::memcpy(program.param_block(index), candidates[index],
                  ops[index].op->runtime.param.size);
    interrupted |= install_modulation_morphs(
        std::span(staged_modulations).first(modulations.size()),
        preview.has_value());
    interrupted |= (!preview && resources->palette_morph.has_value()) ||
                   (palette && palette->snap);
    resources->palette_morph = staged_palette;
    for (const auto &layer : modulations)
      interrupted |= layer.snap;
    if (morph != nullptr)
      program.set_source_morph(source_index, source_from, source_to,
                               morph->time);
    else
      interrupted |= program.clear_source_morph() && !preview;
    refused_name = nullptr;
    refusal_warning = nullptr;
    if (interrupted)
      program.clear_history();
    preview_opacity = opacity;
    preview_height = height_scale;
    if (animated && !preview)
      setAnimationsPaused(true);
    return ParamSetResult::APPLIED;
  }

  /** @brief Ends an active preview after a manual parameter write. */
  void parameter_written() override {
    preview_height = preview_opacity = 1.0f;
    select_evaluation({});
    bool interrupted = clear_modulation_morphs();
    interrupted |= resources->palette_morph.has_value();
    resources->palette_morph.reset();
    interrupted |= program.clear_source_morph();
    const auto ops = program.ops();
    for (size_t index = 0; index < ops.size(); ++index)
      if (const auto set = ops[index].op->runtime.set_enum_blend)
        interrupted |= set(program.param_block(index), std::nullopt);
    if (interrupted)
      program.clear_history();
  }

  /** @brief Reads admitted scalar and topology index bounds with other parameters fixed.
   * @tparam Visitor Callable receiving name, minimum and maximum.
   * @param visit Receives scalar intervals and potential-field topology indices. */
  template <typename Visitor> void parameter_ranges(Visitor &&visit) {
    const auto ops = program.ops();
    for (size_t index = 0; index < ops.size(); ++index)
      for (uint16_t field = 0; field < ops[index].op->schema_count; ++field) {
        const ParamDef *parameter =
            getParameters().find(program.param_name(index, field));
        if (parameter == nullptr || parameter->readonly)
          continue;
        const bool topology = parameter->is_enum();
        if (topology ? std::string_view(ops[index].op->operator_id) !=
                           Pullback::Interp::Op::DisplacePotential::ID
                     : parameter->target_type != ParamDef::TargetType::FLOAT)
          continue;
        const auto admitted = [&](float value) {
          return stage_candidates(index, index + 1, [&] {
                   write_candidate(*parameter, index, field, value);
                   return ParamSetResult::APPLIED;
                 }).result == ParamSetResult::APPLIED;
        };
        const float current = parameter->get_requested();
        if (topology) {
          float minimum = INFINITY;
          float maximum = -INFINITY;
          for (int value = 0; value < parameter->option_count; ++value)
            if (admitted(static_cast<float>(value))) {
              minimum = std::min(minimum, static_cast<float>(value));
              maximum = std::max(maximum, static_cast<float>(value));
            }
          if (minimum <= maximum)
            visit(parameter->name, minimum, maximum);
          continue;
        }
        const auto boundary = [&](float endpoint) {
          if (((current > 0.0f && endpoint < 0.0f) ||
               (current < 0.0f && endpoint > 0.0f)) &&
              !admitted(0.0f))
            endpoint = 0.0f;
          if (admitted(endpoint))
            return endpoint;
          uint32_t accepted = ordered_float(current);
          uint32_t refused = ordered_float(endpoint);
          while (accepted > refused ? accepted - refused > 1
                                    : refused - accepted > 1) {
            const uint32_t middle =
                std::min(accepted, refused) +
                (std::max(accepted, refused) - std::min(accepted, refused)) / 2;
            if (admitted(float_from_ordered(middle)))
              accepted = middle;
            else
              refused = middle;
          }
          return float_from_ordered(accepted);
        };
        const float minimum = boundary(parameter->min);
        const float maximum = boundary(parameter->max);
        visit(parameter->name, minimum, maximum);
      }
  }

  /** @brief Reads the current field strength advisory.
   * @param name Registered parameter name.
   * @param strength Output conservative threshold.
   * @return Whether the parameter has a finite advisory. */
  bool parameter_fold_strength(const char *name,
                               float &strength) const override {
    const auto field = find_named_field(name);
    if (!field)
      return false;
    const auto &op = *program.ops()[field->index].op;
    if (std::strcmp(op.schema[field->field].id, "strength") != 0 ||
        op.runtime.fold_strength == nullptr)
      return false;
    strength = op.runtime.fold_strength(program.param_block(field->index));
    return std::isfinite(strength);
  }

  /**
   * @brief Warning for the parameter whose last write was refused.
   * @param name Registered parameter name.
   * @return Borrowed warning text, or null for any other parameter.
   */
  const char *parameter_warning(const char *name) const override {
    return refused_name != nullptr && std::strcmp(name, refused_name) == 0
               ? refusal_warning
               : nullptr;
  }
#endif

private:
  static constexpr size_t ENDPOINT_BYTES =
      sizeof(Resources) + alignof(Resources) +
      4 * (Pullback::Interp::CHAIN_ARENA_BYTES + alignof(std::max_align_t)) +
      4 * BakedPalette::required_arena_bytes() +
      GeneratedPaletteBank::required_arena_bytes();

  struct Outgoing {
    alignas(std::max_align_t) uint8_t bytes[ENDPOINT_BYTES];
    Arena storage{bytes, sizeof(bytes)};
    ShaderChainEndpoint endpoint;

    explicit Outgoing(float radius) : endpoint(storage, radius) {
      endpoint.init_endpoint();
    }
  };
  std::unique_ptr<Outgoing> outgoing;

  /**
   * @brief Shades each column at its sweep time between the retained and
   *        current endpoints.
   * @tparam Rows Row-to-latitude mapping.
   * @param canvas Destination canvas.
   * @param ctx Current frame context.
   * @param rows Canvas row latitudes remapped by collapse, melt and crumble
   *        departures.
   */
  template <typename Rows = math::TrigLUT<W, H>>
  void draw_columns(Canvas &canvas, const Pullback::Interp::FrameContext &ctx,
                    const Rows &rows = {}) {
    const Pullback::Interp::FrameContext &previous =
        resources->context.previous;
    Scan::Shader::draw_column_times<W, H>(
        canvas,
        [&](int c) {
          const float fraction = Spacetime::SamplingSurface<W>::time(c);
          program.prepare_column(ctx, previous, fraction);
          return fraction;
        },
        [&](float fraction, int) {
          return [this, &ctx, &previous, fraction](const math::Vector &view) {
            return program.evaluate_column(view, ctx, previous, fraction);
          };
        },
        rows);
  }

  void draw_circle(Canvas &canvas, const Pullback::Interp::FrameContext &ctx,
                   bool temporal) {
    auto &source = outgoing->endpoint;
    const auto from = source.make_frame_context(source.colorize);
    source.program.prepare(from);
    source.program.check_ready();
    const bool moving = !Spacetime::flat_surface() &&
                        !departure.freeze_outgoing &&
                        source.program.history_continuous();
    const float phase = departure.easing(
        static_cast<float>(departure.evaluation) / departure.duration);
    const Segue::Preset::CircleRim rim(phase, departure.antialias, H);
    const auto &old = source.resources->context.previous;
    const auto &previous = resources->context.previous;
    Scan::Shader::draw_column_times<W, H>(
        canvas,
        [&](int c) {
          const float fraction = Spacetime::SamplingSurface<W>::time(c);
          if (temporal)
            program.prepare_column(ctx, previous, fraction);
          if (moving)
            source.program.prepare_column(from, old, fraction);
          return fraction;
        },
        [&](float fraction, int) {
          return [&, fraction](const math::Vector &view) -> Pixel {
            const auto incoming_color = [&] {
              const auto color =
                  temporal
                      ? program.evaluate_column(view, ctx, previous, fraction)
                      : program.evaluate(view, ctx);
              return color.color * color.alpha;
            };
            const auto outgoing_color = [&] {
              const auto color = moving ? source.program.evaluate_column(
                                              view, from, old, fraction)
                                        : source.program.evaluate(view, from);
              return color.color * color.alpha;
            };
            const float weight = rim.weight(view.z);
            if (weight >= 1.0f)
              return incoming_color();
            if (weight <= 0.0f)
              return outgoing_color();

            return outgoing_color().lerp16(incoming_color(),
                                           frac_to_q16(weight));
          };
        },
        math::TrigLUT<W, H>{});
  }

  void begin_evaluation() {
    if (departure.duration == 0) {
      advance_clocks();
      return;
    }
    if (evaluation_started || departure.clear())
      return;
    evaluation_started = true;
    if (outgoing && !departure.freeze_outgoing)
      outgoing->endpoint.advance_clocks();
    if (freeze_clocks)
      update_palette(false);
    else
      advance_clocks();
  }

  bool select_evaluation(const ShaderChainDeparture &next) {
    using Kind = ShaderChainDeparture::Kind;
    const bool continuing =
        departure.duration && next.duration == departure.duration &&
        next.kind == departure.kind && next.seed == departure.seed &&
        next.evaluation > departure.evaluation;
    if (next.kind == Kind::CIRCLE) {
      if (!next.duration || !next.easing || next.evaluation > next.duration ||
          !(next.antialias >= 0.0f &&
            next.antialias <= ShaderChainDeparture::MAX_ANTIALIAS_WIDTH))
        return false;
      if (continuing)
        begin_evaluation();
      if (next.evaluation == 0 || next.evaluation == next.duration)
        outgoing.reset();
      else if (!continuing || !outgoing) {
        auto source = std::make_unique<Outgoing>(sample_radius);
        if (source->endpoint.restore_endpoint(snapshot()) !=
            ChainSnapshotRestoreResult::APPLIED)
          return false;
        outgoing = std::move(source);
      }
      if (!continuing || departure.evaluation == 0)
        program.clear_history();
      else
        capture_history(make_frame_context(colorize));
      if (outgoing && !next.freeze_outgoing) {
        auto &source = outgoing->endpoint;
        source.capture_history(source.make_frame_context(source.colorize));
      }
      departure = next;
      freeze_clocks = false;
      evaluation_started = false;
      return true;
    }
    outgoing.reset();
    const bool swapping = next.kind != Kind::LERP && next.adopted &&
                          !(continuing && departure.adopted);
    const bool freeze = next.freeze_outgoing && next.evaluation > 0 &&
                        (!next.adopted || swapping || next.kind == Kind::LERP ||
                         next.kind == Kind::CRUMBLE);
    if (continuing) {
      // A seek can submit successive samples without an intervening draw.
      begin_evaluation();
      const bool held = freeze && next.kind != Kind::LERP;
      if (!departure.clear() && !held && !next.clear())
        capture_history(make_frame_context(colorize));
    }
    if ((!continuing && departure.duration) || next.clear() ||
        (swapping && next.freeze_outgoing))
      program.clear_history();
    departure = next;
    freeze_clocks = freeze;
    evaluation_started = false;
    return true;
  }

  friend struct ::hs_test::shader_chain_tests::ShaderChainWhiteBox;

  /** @brief Per-sample functor over the compiled program. */
  struct ChainShader {
    const Pullback::Interp::ChainProgram *program;
    const Pullback::Interp::FrameContext *ctx;

    Color4 operator()(const math::Vector &view) const {
      return program->evaluate(view, *ctx);
    }
  };

  void reconcile_modulation_resources() {
    for (auto &layer : resources->layers) {
      bool present = false;
      for (size_t index = 0; index < program.ops().size(); ++index)
        if (is_modulation(program.ops()[index]) &&
            static_cast<const Pullback::Interp::Op::ModulationClockState *>(
                program.state_block(index))
                    ->key == layer.key)
          present = true;
      if (!present)
        layer.used = false;
    }
  }

  /** @brief Clears all layer preview morphs.
   * @return Whether a morph was active. */
  bool clear_modulation_morphs() {
    bool cleared = false;
    for (auto &layer : resources->layers) {
      cleared |= layer.morph.has_value();
      layer.morph.reset();
    }
    return cleared;
  }

  void program_committed() {
    outgoing.reset();
    preview_height = preview_opacity = 1.0f;
    departure = {};
    clear_modulation_morphs();
    resources->palette_morph.reset();
    colorize = find_colorize_tap();
    rebind_chain_parameters();
#if HS_ENABLE_PARAM_GUI_BRIDGE
    refused_name = nullptr;
    refusal_warning = nullptr;
#endif
  }

  /** @brief Registers the committed program's parameter definitions.
   * @details Run after each successful compile. The previous definitions'
   * names stay in the retired program arena, which the next compile or
   * temporal draw may overwrite. */
  void rebind_chain_parameters() {
    reset_parameters();
    const auto ops = program.ops();
    for (size_t index = 0; index < ops.size(); ++index) {
      const Pullback::Interp::OperatorDescriptor &op = *ops[index].op;
      uint8_t *block = program.param_block(index);
      for (uint16_t field = 0; field < op.schema_count; ++field) {
        const Pullback::Interp::ParamFieldInfo &info = op.schema[field];
        const char *name = program.param_name(index, field);
        void *address = op.runtime.param_address(block, field);
        if (info.enum_count > 0)
          register_animated_enum8_param(name, static_cast<uint8_t *>(address),
                                        info.enum_ids, info.enum_count);
        else
          register_animated_param(name, static_cast<float *>(address), info.min,
                                  info.max);
      }
    }
  }

  struct CandidateRefusal {
    ParamSetResult result = ParamSetResult::APPLIED;
    const char *warning = nullptr;
    size_t first = 0;
    size_t last = 0;
  };

  /** @brief Refuses a write that breaks a working source and reader pairing.
   * @param ops Compiled entries.
   * @param index Written entry.
   * @param params_at Candidate parameter block of an entry.
   * @return Refusal spanning both entries when a valid pair breaks. */
  template <typename ParamsAt>
  CandidateRefusal
  pairing_break(std::span<const Pullback::Interp::ChainProgram::ChainOp> ops,
                size_t index, ParamsAt params_at) const {
    size_t source = index;
    if (ops[index].stride != 2) {
      if (index == 0 || ops[index - 1].stride != 2)
        return {};
      source = index - 1;
    }
    const auto &producer = *ops[source].op;
    const auto &reader = *ops[source + 1].op;
    const char *warning = Pullback::Interp::pairing_refusal(
        producer, params_at(source), reader, params_at(source + 1));
    if (warning == nullptr || Pullback::Interp::pairing_refusal(
                                  producer, program.param_block(source), reader,
                                  program.param_block(source + 1)) != nullptr)
      return {};
    return {ParamSetResult::INADMISSIBLE, warning, source, source + 1};
  }

#if HS_ENABLE_PARAM_GUI_BRIDGE
  struct NamedField {
    size_t index;
    uint16_t field;
  };

  std::optional<size_t> find_instance(std::string_view instance) const {
    const auto ops = program.ops();
    for (size_t index = 0; index < ops.size(); ++index)
      if (instance == ops[index].instance)
        return index;
    return std::nullopt;
  }

  std::optional<NamedField> find_named_field(const char *name) const {
    const auto ops = program.ops();
    for (size_t index = 0; index < ops.size(); ++index)
      for (uint16_t field = 0; field < ops[index].op->schema_count; ++field)
        if (std::strcmp(name, program.param_name(index, field)) == 0)
          return NamedField{index, field};
    return std::nullopt;
  }

  void write_candidate(const ParamDef &parameter, size_t index, uint16_t field,
                       float value) {
    ParamDef proposed = parameter;
    proposed.target = program.ops()[index].op->runtime.param_address(
        candidates[index], field);
    write_parameter_unchecked(proposed, value);
  }

  static uint32_t ordered_float(float value) {
    const uint32_t bits = std::bit_cast<uint32_t>(value);
    return bits & 0x80000000u ? ~bits : bits ^ 0x80000000u;
  }

  static float float_from_ordered(uint32_t value) {
    return std::bit_cast<float>(value & 0x80000000u ? value ^ 0x80000000u
                                                    : ~value);
  }

  /** @brief The registered name of the first write that targets an entry in
      [@p first, @p last], or null. */
  const char *written_name(std::span<const ShaderChainParameterWrite> writes,
                           size_t first, size_t last) const {
    for (const auto &write : writes)
      if (const auto field = find_named_field(write.name);
          field && field->index >= first && field->index <= last)
        return program.param_name(field->index, field->field);
    return nullptr;
  }

  static constexpr size_t PARAM_BYTES = [] {
    size_t largest = 0;
    for (const auto &op : Pullback::Interp::OPERATOR_TABLE)
      largest = std::max(largest, static_cast<size_t>(op.runtime.param.size));
    return (largest + alignof(std::max_align_t) - 1) /
           alignof(std::max_align_t) * alignof(std::max_align_t);
  }();

  struct alignas(std::max_align_t) ParameterCandidates {
    uint8_t blocks[Pullback::Interp::MAX_CHAIN_OPS][PARAM_BYTES];
  };
  uint8_t (*candidates)[PARAM_BYTES] = nullptr;

  ParamSetResult
  stage_morph_endpoint(size_t index, void *endpoint,
                       std::span<const ShaderChainParameterWrite> writes) {
    const auto ops = program.ops();
    const auto &runtime = ops[index].op->runtime;
    runtime.construct_params(endpoint);
    std::memcpy(endpoint, candidates[index], runtime.param.size);
    if (runtime.set_enum_blend)
      runtime.set_enum_blend(endpoint, std::nullopt);
    for (const auto &write : writes) {
      if (write.name == nullptr || write.blend)
        return ParamSetResult::MALFORMED_PAYLOAD;
      const auto named = find_named_field(write.name);
      if (!named || named->index != index)
        return ParamSetResult::UNKNOWN_PARAM;
      const auto &op = *ops[index].op;
      const float value = write.value;
      if (!std::isfinite(value))
        return ParamSetResult::NON_FINITE;
      if (!Pullback::field_value_admitted(op.schema[named->field], value))
        return ParamSetResult::INADMISSIBLE;
      write_field_value(op, endpoint, named->field, value);
    }
    return admission_refusal(
               ops, index, endpoint,
               [&](size_t upstream) { return candidates[upstream]; }) == nullptr
               ? ParamSetResult::APPLIED
               : ParamSetResult::INADMISSIBLE;
  }

  static ParamSetResult blend_mix_status(float mix) {
    if (!std::isfinite(mix))
      return ParamSetResult::NON_FINITE;
    if (mix < 0.0f || mix > 1.0f)
      return ParamSetResult::INADMISSIBLE;
    return ParamSetResult::APPLIED;
  }

  ParamSetResult stage_modulation_morphs(
      std::span<const ShaderChainColorMorphWrite> modulations,
      std::span<LayerMorph> staged_modulations) {
    const auto ops = program.ops();
    alignas(std::max_align_t) uint8_t from_params[PARAM_BYTES],
        to_params[PARAM_BYTES];
    for (size_t n = 0; n < modulations.size(); ++n) {
      const auto &write = modulations[n];
      const auto found = find_instance(write.instance);
      if (!found)
        return ParamSetResult::UNKNOWN_PARAM;
      const size_t index = *found;
      const auto mix_status = blend_mix_status(write.mix);
      if (mix_status != ParamSetResult::APPLIED)
        return mix_status;
      if (!is_modulation(ops[index]))
        return ParamSetResult::INADMISSIBLE;
      for (size_t prior = 0; prior < n; ++prior)
        if (modulations[prior].instance == write.instance)
          return ParamSetResult::INADMISSIBLE;
      for (const bool incoming : {false, true}) {
        const auto result =
            stage_morph_endpoint(index, incoming ? to_params : from_params,
                                 incoming ? write.to : write.from);
        if (result != ParamSetResult::APPLIED)
          return result;
      }
      const auto &from = modulation_params(from_params).modulation;
      const auto &to = modulation_params(to_params).modulation;
      const bool from_spatial =
          from.source != Pattern::SourceKind::DISPLACEMENT;
      const bool to_spatial = to.source != Pattern::SourceKind::DISPLACEMENT;
      if (from_spatial == to_spatial ||
          from.evaluation != Pattern::Evaluation::DIRECT ||
          to.evaluation != Pattern::Evaluation::DIRECT ||
          from.mechanic.kind != to.mechanic.kind)
        return ParamSetResult::INADMISSIBLE;
      auto &entry = staged_modulations[n];
      entry.spatial.modulation = from_spatial ? from : to;
      entry.blend = {ops[index].instance, from.mechanic, to.mechanic, write.mix,
                     from_spatial};
      if (!from.enabled)
        entry.blend.from.amount = 0.0f;
      if (!to.enabled)
        entry.blend.to.amount = 0.0f;
    }
    return ParamSetResult::APPLIED;
  }

  ParamSetResult stage_palette_morph(const ShaderChainColorMorphWrite &write,
                                     PaletteMorph &staged) {
    const auto index = static_cast<size_t>(colorize.index);
    if (program.ops()[index].instance != write.instance)
      return ParamSetResult::UNKNOWN_PARAM;
    const auto mix_status = blend_mix_status(write.mix);
    if (mix_status != ParamSetResult::APPLIED)
      return mix_status;
    const auto from = stage_morph_endpoint(index, &staged.from, write.from);
    if (from != ParamSetResult::APPLIED)
      return from;
    staged.mix = write.mix;
    return stage_morph_endpoint(index, &staged.to, write.to);
  }

  bool install_modulation_morphs(std::span<const LayerMorph> staged_modulations,
                                 bool preview) {
    const auto ops = program.ops();
    bool interrupted = false;
    for (size_t index = 0; index < ops.size(); ++index) {
      if (!is_modulation(ops[index]))
        continue;
      auto &layer = modulation_resources(ops[index].instance);
      interrupted |= !preview && layer.morph.has_value();
      layer.morph.reset();
      for (const auto &staged : staged_modulations)
        if (staged.blend.key == layer.key) {
          layer.morph = staged;
          layer.morph->blend.key = layer.key;
          break;
        }
    }
    return interrupted;
  }

  /**
   * @brief Stages and validates writes to operator blocks in [first, end).
   * @param first First staged operator.
   * @param end One past the last staged operator.
   * @param write Applies writes to candidates; returns any normalization refusal.
   * @return Status, warning, and operator interval identifying refused writes.
   */
  template <typename Write>
  CandidateRefusal stage_candidates(size_t first, size_t end, Write &&write) {
    const auto ops = program.ops();
    for (size_t index = first; index < end; ++index) {
      const auto &runtime = ops[index].op->runtime;
      runtime.construct_params(candidates[index]);
      std::memcpy(candidates[index], program.param_block(index),
                  runtime.param.size);
    }
    const auto result = write();
    if (result != ParamSetResult::APPLIED)
      return {result};
    const auto params_at = [&](size_t index) {
      return index >= first && index < end ? candidates[index]
                                           : program.param_block(index);
    };
    bool check_downstream = false;
    for (size_t index = first; index < ops.size(); ++index) {
      const auto &runtime = ops[index].op->runtime;
      if (index >= end && !check_downstream)
        break;
      if (index >= end && !runtime.requires_edge_distance)
        continue;
      if (const char *warning =
              admission_refusal(ops, index, params_at(index), params_at))
        return {ParamSetResult::INADMISSIBLE, warning, index, index};
      if (index < end)
        if (const auto refusal = pairing_break(ops, index, params_at);
            refusal.result != ParamSetResult::APPLIED)
          return refusal;
      check_downstream |= runtime.edge_distance_available != nullptr;
    }
    const int overflow = Pullback::Interp::plane_bound_overflow(ops, params_at);
    if (overflow >= 0) {
      const auto index = static_cast<size_t>(overflow);
      const size_t source =
          Pullback::Interp::ChainProgram::lattice_source(ops, index);
      const size_t last =
          source < ops.size() && ops[source].op->runtime.translation_lattice
              ? source
              : index;
      return {ParamSetResult::INADMISSIBLE,
              Pullback::Interp::PLANE_GROWTH_WARNING, 0, last};
    }
    return {};
  }

  /**
   * @brief Validates a chain parameter write on a candidate copy of its
   *        operator's parameter block before admitting it.
   * @param parameter Parameter being written.
   * @param value Proposed value.
   * @return False when the candidate fails validation or overflows the plane
   *         bound; `refusal_warning` then says why.
   */
  bool parameter_write_admitted(const ParamDef &parameter,
                                float value) override {
    const auto field = find_named_field(parameter.name);
    if (!field)
      return true;
    const auto refusal = stage_candidates(field->index, field->index + 1, [&] {
      write_candidate(parameter, field->index, field->field, value);
      return ParamSetResult::APPLIED;
    });
    refusal_warning = refusal.warning;
    refused_name = refusal_warning != nullptr ? parameter.name : nullptr;
    return refusal_warning == nullptr;
  }

  const char *refused_name = nullptr;
  const char *refusal_warning = nullptr;
#endif

  /** Chain schema capacity; the effect registers no globals of its own. */
  static constexpr size_t PARAM_CAPACITY = Pullback::Interp::MAX_CHAIN_PARAMS;

  float preview_height = 1.0f;  ///< Preview latitude scale.
  float preview_opacity = 1.0f; ///< Preview brightness.
  ShaderChainDeparture departure;
  bool evaluation_started = false;
  bool freeze_clocks = false;
  // Against the browser module's arena, not the build's: this effect never
  // reaches the device.
  static constexpr size_t FOOTPRINT_BYTES = PARAM_CAPACITY * sizeof(ParamDef) +
#if HS_ENABLE_PARAM_GUI_BRIDGE
                                            sizeof(ParameterCandidates) +
                                            alignof(ParameterCandidates) +
#endif
                                            ENDPOINT_BYTES;
  static_assert(FOOTPRINT_BYTES <= WASM_PERSISTENT_BUDGET,
                "ShaderChain persistent footprint exceeds the browser "
                "module's default partition");
};

#endif // HS_ENABLE_CHAIN_INTERPRETER
