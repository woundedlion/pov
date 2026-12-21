/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/** @file workbench_bindings.h
 * @brief Typed WASM authoring adapters bound to an effect incarnation.
 */
#pragma once

#include "targets/wasm/ts_types.h"
#include <emscripten/bind.h>
#include "targets/wasm/effect_factory.h"
#include "targets/wasm/payload_clone.h"
#include "targets/wasm/payload_decode_guard.h"
#include "targets/wasm/param_marshal.h"
#include "targets/wasm/wasm_predicates.h"
static_assert(HS_ENABLE_CHAIN_INTERPRETER);
#include "core/render/pullback/catalog_export.h"
#include "core/render/pullback/runtime_seeds.h"
#include "targets/wasm/chain_snapshot_codec.h"
#include <functional>
#include <memory>
#include <span>
#include <vector>

/** @brief False once the module aborted or was marked dead. */
// clang-format off
EM_JS(bool, workbench_module_alive, (), {
  return !ABORT && !Module['HS_MODULE_DEAD'];
});
// clang-format on

/** @brief WASM-only effect incarnation shared by engine and capability handles. */
struct WorkbenchBindingState {
  Effect *effect = nullptr; ///< Live effect, or null between effects.
  const FactoryEntry *entry = nullptr; ///< Factory entry `effect` came from.
  uint64_t generation = 0;             ///< Bumped on every effect teardown.
  int width = 0;                       ///< Active resolution width, in pixels.
  int height = 0;                      ///< Active resolution height, in pixels.
  bool alive = true;   ///< False once the owning engine is deleted.
  bool paused = false; ///< Engine-owned animation pause; seeds each new effect.
};

/** @brief Base for capability handles pinned to one effect incarnation. */
class WorkbenchBindings {
public:
  /// Reapplies captured state to a rebuilt effect; true on success.
  using RebuildRestore =
      std::function<bool(const std::shared_ptr<WorkbenchBindingState> &)>;
  /**
   * @brief Pins the handle to the state's current generation.
   * @param state Shared incarnation state owned by the engine.
   */
  explicit WorkbenchBindings(std::shared_ptr<WorkbenchBindingState> state)
      : state(std::move(state)), generation(this->state->generation) {}
  /**
   * @brief Whether the originating engine and effect incarnation remain live.
   * @return True while the handle may be used.
   */
  bool isValid() const {
    return workbench_module_alive() && state->alive && state->effect &&
           state->entry && state->generation == generation;
  }

protected:
  std::shared_ptr<WorkbenchBindingState> state; ///< Engine-shared incarnation.
  /**
   * @brief Runs a callback when the live effect has the requested factory
   *        type.
   * @tparam EffectT Effect class template to match.
   * @tparam Callback Callable taking `EffectT<W, H> &`.
   * @param callback Invoked with the live effect on a type match.
   * @return True when the callback ran.
   */
  template <template <int, int> class EffectT, typename Callback>
  bool with_effect(Callback &&callback) {
    if (!isValid())
      return false;
    bool invoked = false;
    hs_wasm::dispatch_resolution(
        state->width, state->height, [&]<int W, int H>() {
          if (state->entry->type_key == effect_type_key<EffectT<W, H>>()) {
            callback(static_cast<EffectT<W, H> &>(*state->effect));
            invoked = true;
          }
        });
    return invoked;
  }

private:
  const uint64_t generation;
};
/** @brief JS handle for program and snapshot access on a ShaderChain effect. */
class ShaderChainBindings : public WorkbenchBindings {
public:
  /// Inherits the incarnation-pinning constructor.
  /// @param state Shared incarnation state owned by the engine.
  using WorkbenchBindings::WorkbenchBindings;
  ~ShaderChainBindings() {
    HS_CHECK(!decoding,
             "delete() of a chain handle from a caller accessor during decode");
  }
  /**
   * @brief Whether the originating engine and effect incarnation remain live.
   * @return True while the handle may be used.
   */
  bool isValid() const { return WorkbenchBindings::isValid(); }
  /**
   * @brief Encodes the loaded chain's full state.
   * @return Snapshot JS object, or null if the handle is stale or not a chain.
   */
  SnapshotValue getSnapshot() {
    auto result = emscripten::val::null();
    with_effect<ShaderChain>([&](auto &chain) {
      result = hs_wasm::ChainSnapshotCodec::encode(chain.snapshot());
    });
    return result;
  }

  /**
   * @brief Decodes and applies a snapshot from getSnapshot().
   * @param caller_input Snapshot JS object; cloned before decoding.
   * @return APPLIED, NOT_SHADER_CHAIN if the handle is stale or the effect
   *         changed during decode, or the decode/restore refusal.
   */
  ChainSnapshotRestoreResult
  restoreSnapshot(const SnapshotInputValue &caller_input) {
    using Result = ChainSnapshotRestoreResult;
    const PayloadDecodeGuard guard(&decoding);
    if (!isValid())
      return Result::NOT_SHADER_CHAIN;
    const emscripten::val input = clone_payload(caller_input);
    if (!isValid())
      return Result::NOT_SHADER_CHAIN;
    ChainSnapshot snapshot;
    const auto result = hs_wasm::ChainSnapshotCodec::decode(input, snapshot);
    if (result != Result::APPLIED)
      return result;
    Result restored = Result::NOT_SHADER_CHAIN;
    with_effect<ShaderChain>(
        [&](auto &chain) { restored = chain.restore_snapshot(snapshot); });
    if (restored == Result::APPLIED) {
      hs_wasm::check_param_capacity(*state->effect);
      state->paused = state->effect->animations_paused();
    }
    return restored;
  }
  /**
   * @brief Captures the chain's snapshot for reapplication after a rebuild.
   * @return Restorer for the rebuilt effect, or empty if no chain is loaded.
   */
  RebuildRestore capture_rebuild_state() {
    RebuildRestore restore;
    with_effect<ShaderChain>([&](auto &chain) {
      restore = [snapshot = chain.snapshot()](const auto &state) {
        ShaderChainBindings bindings(state);
        bool restored = false;
        bindings.with_effect<ShaderChain>([&](auto &target) {
          restored = target.restore_snapshot(snapshot) ==
                     ChainSnapshotRestoreResult::APPLIED;
        });
        return restored;
      };
    });
    return restore;
  }

  /**
   * @brief Compiles a chain program shape on the loaded ShaderChain effect.
   * @param caller_entries JS array of {instance, operator} string pairs: the
   *        ordered program shape only.
   * @return JS object {code, status, entryIndex}: code is "APPLIED" on commit,
   *         otherwise the refusal name; status is the ChainStatus enum.
   *         entryIndex names the offending entry, -1 for a whole-chain refusal.
   * @details On APPLIED the parameter definitions are rebuilt before this
   * returns, so values can be set by "{instance}.{field-id}" immediately.
   * NOT_CHAIN_EFFECT also covers accessors that swap the loaded effect out
   * mid-decode. A refusal commits nothing, but side effects of caller
   * accessors are not rolled back.
   */
  ChainResultValue setShaderChain(const ChainEntriesValue &caller_entries) {
    const PayloadDecodeGuard decode_guard(&decoding);
    using Pullback::Interp::ChainStatus;
    if (!isValid())
      return chain_result(ChainStatus::NOT_CHAIN_EFFECT, -1);
    // Payload cloning can invoke getters that replace the addressed chain.
    const emscripten::val entries = clone_payload(caller_entries);
    if (!isValid())
      return chain_result(ChainStatus::NOT_CHAIN_EFFECT, -1);
    if (!hs_wasm::is_js_array(entries))
      return chain_result(ChainStatus::MALFORMED_PAYLOAD, -1);
    const size_t count = entries["length"].as<size_t>();
    // The length cap precedes per-entry decode, so an oversized payload is
    // TOO_LONG.
    if (count > Pullback::Interp::MAX_CHAIN_OPS)
      return chain_result(ChainStatus::TOO_LONG, -1);
    std::vector<std::string> instances(count);
    std::vector<std::string> operators(count);
    for (size_t index = 0; index < count; ++index) {
      const emscripten::val entry = entries[index];
      if (entry.isNull() || entry.isUndefined())
        return chain_result(ChainStatus::MALFORMED_PAYLOAD,
                            static_cast<int>(index));
      const emscripten::val instance = entry["instance"];
      const emscripten::val operator_id = entry["operator"];
      if (!instance.isString() || !operator_id.isString())
        return chain_result(ChainStatus::MALFORMED_PAYLOAD,
                            static_cast<int>(index));
      instances[index] = instance.as<std::string>();
      operators[index] = operator_id.as<std::string>();
    }
    std::vector<Pullback::Interp::ChainEntryRequest> request(count);
    for (size_t index = 0; index < count; ++index)
      request[index] = {instances[index], operators[index]};
    Pullback::Interp::ChainRefusal refusal{ChainStatus::NOT_CHAIN_EFFECT, -1};
    with_effect<ShaderChain>([&]<typename SC>(SC &chain) {
      refusal = chain.set_chain(
          std::span<const Pullback::Interp::ChainEntryRequest>(request));
    });
    if (refusal.code == ChainStatus::OK)
      hs_wasm::check_param_capacity(*state->effect);
    return chain_result(refusal.code, refusal.entry_index);
  }

  /**
   * @brief Atomically applies named writes after validating the final state.
   * @return APPLIED, or MALFORMED_PAYLOAD for invalid entry shapes, TOO_LONG
   * for capacity overflow, NO_EFFECT for a missing or replaced chain,
   * UNKNOWN_PARAM for an unknown name, READONLY for a protected parameter,
   * NON_FINITE for NaN or infinity, or INADMISSIBLE for values outside their
   * admitted domain, unsupported writes, or cross-field conflicts.
   * @param caller_entries JS array of `{name, value}` writes; cloned before
   *        decoding.
   */
  ParamSetResult
  setShaderChainParameters(const ParameterWritesValue &caller_entries) {
    return set_parameters(caller_entries, false);
  }

  /** @brief Discards the live chain's temporal interval on a preview seek. */
  void clearShaderChainHistory() {
    with_effect<ShaderChain>([](auto &chain) { chain.clear_history(); });
  }

  /** @brief Applies a midpoint segue and its endpoint values atomically.
   * @param caller_entries Named preview writes.
   * @param opacity Preview brightness in [0, 1].
   * @param height_scale Preview latitude scale in [0, 1].
   * @return Parameter write result. */
  ParamSetResult setShaderChainSegueParameters(
      const TransitionParameterWritesValue &caller_entries, float opacity,
      float height_scale) {
    return set_parameters(caller_entries, true, nullptr, nullptr, nullptr,
                          opacity, height_scale);
  }

  /** @brief Commits one timed edge evaluation and its sampled values.
   * @param caller_entries Named preview writes.
   * @param caller_edge Edge identity, motion, progress and envelope.
   * @param caller_morph Optional planar source transition.
   * @param caller_modulations Modulation transitions by instance.
   * @param caller_palette Optional palette crossfade.
   * @return APPLIED or the first refusal, with no partial writes. */
  ParamSetResult setShaderChainDepartureParameters(
      const TransitionParameterWritesValue &caller_entries,
      const DeparturePreviewValue &caller_edge,
      const NullableSourceMorphPreviewValue &caller_morph,
      const ModulationMorphsPreviewValue &caller_modulations,
      const NullablePaletteMorphPreviewValue &caller_palette) {
    return set_parameters(caller_entries, true, &caller_morph,
                          &caller_modulations,
                          caller_palette.isNull() ? nullptr : &caller_palette,
                          1.0f, 1.0f, &caller_edge);
  }

  /** @brief Applies a frame of preview values with animation still running.
   * @param caller_entries Named writes with numeric values or explicit blends.
   * @return APPLIED or the first refusal, with no partial writes. */
  ParamSetResult setShaderChainTransitionParameters(
      const TransitionParameterWritesValue &caller_entries) {
    return set_parameters(caller_entries, true);
  }

  /** @brief Applies an authored planar morph frame without pausing animation.
   * @param caller_entries Named preview parameter writes.
   * @param caller_morph Source endpoint values and the authored edge frame.
   * @return APPLIED or the first refusal, with no partial writes. */
  ParamSetResult setShaderChainSourceMorphParameters(
      const TransitionParameterWritesValue &caller_entries,
      const SourceMorphPreviewValue &caller_morph) {
    return set_parameters(caller_entries, true, &caller_morph);
  }

  /** @brief Applies planar and ordered modulation source transitions atomically.
   * @param caller_entries Named preview writes.
   * @param caller_morph Optional planar source transition.
   * @param caller_modulations Modulation transitions by instance.
   * @return Parameter admission status. */
  ParamSetResult setShaderChainMorphParameters(
      const TransitionParameterWritesValue &caller_entries,
      const NullableSourceMorphPreviewValue &caller_morph,
      const ModulationMorphsPreviewValue &caller_modulations) {
    return set_parameters(caller_entries, true, &caller_morph,
                          &caller_modulations);
  }

  /** @brief Applies a preview frame with a palette crossfade.
   * @param caller_entries Named preview writes.
   * @param caller_morph Optional planar source transition.
   * @param caller_modulations Modulation transitions by instance.
   * @param caller_palette Palette transition endpoints and weight.
   * @return Parameter admission status. */
  ParamSetResult setShaderChainPaletteMorphParameters(
      const TransitionParameterWritesValue &caller_entries,
      const NullableSourceMorphPreviewValue &caller_morph,
      const ModulationMorphsPreviewValue &caller_modulations,
      const PaletteMorphPreviewValue &caller_palette) {
    return set_parameters(caller_entries, true, &caller_morph,
                          &caller_modulations, &caller_palette);
  }

  /**
   * @brief Exports the chain-interpreter operator catalog.
   * @return The catalog JSON — budgets, carriers, and every operator-table
   *         entry. Block sizes are wasm32 ABI figures: a pointer-bearing
   *         operator's `prepared` block is narrower than on LP64.
   */
  static std::string getShaderChainCatalog() {
    std::string catalog;
    Pullback::Interp::append_catalog_json(catalog);
    return catalog;
  }

  /**
   * @brief Lists the loaded program shape.
   * @return JS array of {instance, operator} in chain order, or null if the
   *         handle is stale or not a chain.
   */
  ProgramValue getProgram() {
    emscripten::val result = emscripten::val::null();
    with_effect<ShaderChain>([&]<typename SC>(SC &chain) {
      result = emscripten::val::array();
      size_t index = 0;
      for (const auto &entry : chain.chain_ops()) {
        emscripten::val operation = emscripten::val::object();
        operation.set("instance", std::string(entry.instance));
        operation.set("operator", std::string(entry.op->operator_id));
        result.set(index++, operation);
      }
    });
    return result;
  }

  /** @brief Admitted scalar intervals and potential-field topology index bounds.
   * @return Parameter names and inclusive ranges, empty for a stale handle. */
  ParameterRangesValue getShaderChainParameterRanges() {
    emscripten::val result = emscripten::val::array();
    with_effect<ShaderChain>([&]<typename SC>(SC &chain) {
      size_t index = 0;
      chain.parameter_ranges(
          [&](const char *name, float minimum, float maximum) {
            emscripten::val range = emscripten::val::object();
            range.set("name", std::string(name));
            range.set("min", minimum);
            range.set("max", maximum);
            result.set(index++, range);
          });
    });
    return result;
  }

private:
  struct SourceMorphEndpoint {
    std::vector<std::string> names;
    std::vector<ShaderChainParameterWrite> writes;
  };

  static ParamSetResult decode_source_endpoint(const emscripten::val &value,
                                               SourceMorphEndpoint &endpoint) {
    if (!hs_wasm::is_js_object(value) || hs_wasm::is_js_array(value))
      return ParamSetResult::MALFORMED_PAYLOAD;
    const auto keys =
        emscripten::val::global("Object").call<emscripten::val>("keys", value);
    const size_t count = keys["length"].as<size_t>();
    if (count > Pullback::Interp::MAX_CHAIN_PARAMS)
      return ParamSetResult::TOO_LONG;
    endpoint.names.resize(count);
    endpoint.writes.resize(count);
    for (size_t index = 0; index < count; ++index) {
      auto &name = endpoint.names[index];
      name = keys[index].as<std::string>();
      if (name.find('\0') != std::string::npos)
        return ParamSetResult::UNKNOWN_PARAM;
      const auto scalar = value[name];
      if (!scalar.isNumber())
        return ParamSetResult::MALFORMED_PAYLOAD;
      endpoint.writes[index] = {name.c_str(), scalar.as<float>()};
    }
    return ParamSetResult::APPLIED;
  }

  struct DecodedMorphEndpoints {
    std::string instance;
    SourceMorphEndpoint from, to;
  };

  static bool decode_snap(const emscripten::val &entry, bool &enabled) {
    const auto snap = entry["snap"];
    if (!snap.isUndefined() && !hs_wasm::is_js_boolean(snap))
      return false;
    enabled = !snap.isUndefined() && snap.as<bool>();
    return true;
  }

  static EasingFn decode_easing(std::string_view name) {
    if (name == "LINEAR")
      return math::ease_linear;
    if (name == "EASE_IN_SIN")
      return math::ease_in_sin;
    if (name == "EASE_OUT_SIN")
      return math::ease_out_sin;
    if (name == "EASE_IN_OUT_SIN")
      return math::ease_in_out_sin;
    if (name == "EASE_IN_CUBIC")
      return math::ease_in_cubic;
    if (name == "EASE_OUT_CUBIC")
      return math::ease_out_cubic;
    if (name == "EASE_IN_OUT_CUBIC")
      return math::ease_in_out_cubic;
    if (name == "EASE_IN_CIRC")
      return math::ease_in_circ;
    if (name == "EASE_OUT_CIRC")
      return math::ease_out_circ;
    if (name == "EASE_OUT_EXPO")
      return math::ease_out_expo;
    if (name == "EASE_OUT_ELASTIC")
      return math::ease_out_elastic;
    return nullptr;
  }

  static ParamSetResult decode_departure(const emscripten::val &value,
                                         ShaderChainDeparture &edge,
                                         float &opacity, float &height) {
    using Kind = ShaderChainDeparture::Kind;
    if (!hs_wasm::is_js_object(value) || !value["segue"].isString() ||
        !value["from"].isString() || !value["to"].isString() ||
        !value["duration"].isNumber() || !value["evaluation"].isNumber() ||
        !value["opacity"].isNumber() || !value["height_scale"].isNumber() ||
        !hs_wasm::is_js_boolean(value["freeze_outgoing"]) ||
        !hs_wasm::is_js_boolean(value["adopted"]) ||
        (!value["hold"].isUndefined() &&
         !hs_wasm::is_js_boolean(value["hold"])))
      return ParamSetResult::MALFORMED_PAYLOAD;
    if (!hs_wasm::exact_integer(value["duration"].as<double>(),
                                edge.duration) ||
        !hs_wasm::exact_integer(value["evaluation"].as<double>(),
                                edge.evaluation) ||
        edge.duration == 0 || edge.evaluation > edge.duration)
      return ParamSetResult::INADMISSIBLE;
    const auto kind = value["segue"].as<std::string>();
    if (kind == "CRUMBLE")
      edge.kind = Kind::CRUMBLE;
    else if (kind == "MELT")
      edge.kind = Kind::MELT;
    else if (kind == "CIRCLE")
      edge.kind = Kind::CIRCLE;
    else if (kind == "FADE")
      edge.kind = Kind::FADE;
    else if (kind == "COLLAPSE")
      edge.kind = Kind::COLLAPSE;
    else if (kind != "LERP")
      return ParamSetResult::INADMISSIBLE;
    edge.seed = Pullback::instance_hash(value["from"].as<std::string>(),
                                        value["to"].as<std::string>());
    edge.freeze_outgoing = value["freeze_outgoing"].as<bool>();
    edge.adopted = value["adopted"].as<bool>();
    edge.hold = !value["hold"].isUndefined() && value["hold"].as<bool>();
    opacity = value["opacity"].as<float>();
    height = value["height_scale"].as<float>();
    const bool circle = edge.kind == Kind::CIRCLE;
    if (circle && (edge.adopted != (edge.evaluation == edge.duration) ||
                   opacity != 1.0f || height != 1.0f))
      return ParamSetResult::INADMISSIBLE;
    if ((edge.polar() || circle) && !value["easing"].isUndefined()) {
      if (!value["easing"].isString())
        return ParamSetResult::MALFORMED_PAYLOAD;
      edge.easing = decode_easing(value["easing"].as<std::string>());
      if (!edge.easing)
        return ParamSetResult::INADMISSIBLE;
    }
    if (circle) {
      const auto width = value["antialias"];
      if (!width.isUndefined()) {
        if (!width.isNumber())
          return ParamSetResult::MALFORMED_PAYLOAD;
        const double pixels = width.as<double>();
        if (!std::isfinite(pixels))
          return ParamSetResult::NON_FINITE;
        if (pixels < 0.0 || pixels > ShaderChainDeparture::MAX_ANTIALIAS_WIDTH)
          return ParamSetResult::INADMISSIBLE;
        edge.antialias = static_cast<float>(pixels);
      }
    }
    if (edge.polar() || circle) {
      const auto control = value[circle                    ? "dither"
                                 : edge.kind == Kind::MELT ? "viscosity"
                                                           : "noise"];
      if (circle && control.isUndefined())
        return ParamSetResult::APPLIED;
      if (!control.isNumber())
        return ParamSetResult::MALFORMED_PAYLOAD;
      const double amount = control.as<double>();
      if (!std::isfinite(amount))
        return ParamSetResult::NON_FINITE;
      if (amount < 0.0 || amount > 1.0 ||
          (edge.polar() &&
           (edge.duration < 5 ||
            edge.adopted !=
                (edge.evaluation >= Segue::Preset::clear_step(edge.duration)))))
        return ParamSetResult::INADMISSIBLE;
      edge.control = static_cast<float>(amount);
    }
    return ParamSetResult::APPLIED;
  }

  static ParamSetResult
  decode_instance_and_endpoints(const emscripten::val &entry,
                                DecodedMorphEndpoints &decoded) {
    decoded.instance = entry["instance"].as<std::string>();
    if (!Pullback::Interp::instance_id_wellformed(decoded.instance))
      return ParamSetResult::UNKNOWN_PARAM;
    const auto from = decode_source_endpoint(entry["from"], decoded.from);
    if (from != ParamSetResult::APPLIED)
      return from;
    return decode_source_endpoint(entry["to"], decoded.to);
  }

  static ParamSetResult decode_color_morph(const emscripten::val &entry,
                                           DecodedMorphEndpoints &decoded,
                                           ShaderChainColorMorphWrite &write) {
    if (!hs_wasm::is_js_object(entry) || !entry["instance"].isString() ||
        !entry["mix"].isNumber())
      return ParamSetResult::MALFORMED_PAYLOAD;
    bool snap;
    if (!decode_snap(entry, snap))
      return ParamSetResult::MALFORMED_PAYLOAD;
    const auto endpoints = decode_instance_and_endpoints(entry, decoded);
    if (endpoints != ParamSetResult::APPLIED)
      return endpoints;
    const double mix = entry["mix"].as<double>();
    if (!std::isfinite(mix))
      return ParamSetResult::NON_FINITE;
    if (mix < 0.0 || mix > 1.0)
      return ParamSetResult::INADMISSIBLE;
    write = {decoded.instance, decoded.from.writes, decoded.to.writes,
             static_cast<float>(mix), snap};
    return ParamSetResult::APPLIED;
  }

  static ParamSetResult
  decode_source_morph(const emscripten::val &entry,
                      DecodedMorphEndpoints &decoded,
                      ShaderChainSourceMorphWrite &write) {
    if (!hs_wasm::is_js_object(entry) || !entry["instance"].isString() ||
        !entry["evaluation"].isNumber() || !entry["duration"].isNumber() ||
        !entry["easing"].isString())
      return ParamSetResult::MALFORMED_PAYLOAD;
    bool snap;
    if (!decode_snap(entry, snap))
      return ParamSetResult::MALFORMED_PAYLOAD;
    const double evaluation = entry["evaluation"].as<double>();
    const double duration = entry["duration"].as<double>();
    if (!std::isfinite(evaluation) || !std::isfinite(duration))
      return ParamSetResult::NON_FINITE;
    const auto easing = decode_easing(entry["easing"].as<std::string>());
    if (duration < 1.0 || duration > UINT32_MAX || evaluation < 0.0 ||
        evaluation > duration || evaluation != std::floor(evaluation) ||
        duration != std::floor(duration) || !easing)
      return ParamSetResult::INADMISSIBLE;
    const auto endpoints = decode_instance_and_endpoints(entry, decoded);
    if (endpoints != ParamSetResult::APPLIED)
      return endpoints;
    write = {decoded.instance,
             decoded.from.writes,
             decoded.to.writes,
             {static_cast<uint32_t>(evaluation),
              static_cast<uint32_t>(duration), easing, snap}};
    return ParamSetResult::APPLIED;
  }

  static ParamSetResult
  decode_parameter_writes(const emscripten::val &entries, bool preview,
                          std::vector<std::string> &names,
                          std::vector<ShaderChainParameterWrite> &writes) {
    if (!hs_wasm::is_js_array(entries))
      return ParamSetResult::MALFORMED_PAYLOAD;
    const size_t count = entries["length"].as<size_t>();
    if (count > Pullback::Interp::MAX_CHAIN_PARAMS)
      return ParamSetResult::TOO_LONG;
    names.resize(count);
    writes.resize(count);
    for (size_t index = 0; index < count; ++index) {
      const emscripten::val entry = entries[index];
      if (entry.isNull() || entry.isUndefined())
        return ParamSetResult::MALFORMED_PAYLOAD;
      const emscripten::val name = entry["name"];
      const emscripten::val value = entry["value"];
      if (!name.isString())
        return ParamSetResult::MALFORMED_PAYLOAD;
      names[index] = name.as<std::string>();
      if (names[index].find('\0') != std::string::npos)
        return ParamSetResult::UNKNOWN_PARAM;
      auto &write = writes[index];
      write.name = names[index].c_str();
      if (value.isNumber()) {
        write.value = value.as<float>();
      } else {
        if (!preview || !hs_wasm::is_js_object(value) ||
            !value["from"].isNumber() || !value["to"].isNumber() ||
            !value["mix"].isNumber())
          return ParamSetResult::MALFORMED_PAYLOAD;
        const double from = value["from"].as<double>();
        const double to = value["to"].as<double>();
        const double mix = value["mix"].as<double>();
        if (!std::isfinite(from) || !std::isfinite(to) || !std::isfinite(mix))
          return ParamSetResult::NON_FINITE;
        uint8_t from_index, to_index;
        if (!hs_wasm::exact_integer(from, from_index) ||
            !hs_wasm::exact_integer(to, to_index) || mix < 0.0 || mix > 1.0)
          return ParamSetResult::INADMISSIBLE;
        write.blend = Pullback::Interp::EnumBlend{from_index, to_index,
                                                  static_cast<float>(mix)};
      }
    }
    return ParamSetResult::APPLIED;
  }

  ParamSetResult
  set_parameters(const emscripten::val &caller_entries, bool preview,
                 const emscripten::val *caller_morph = nullptr,
                 const emscripten::val *caller_modulations = nullptr,
                 const emscripten::val *caller_palette = nullptr,
                 float opacity = 1.0f, float height_scale = 1.0f,
                 const emscripten::val *caller_edge = nullptr) {
    const PayloadDecodeGuard decode_guard(&decoding);
    if (!isValid())
      return ParamSetResult::NO_EFFECT;
    const bool has_morph = caller_morph != nullptr &&
                           !(caller_modulations && caller_morph->isNull());
    const emscripten::val entries = clone_payload(caller_entries);
    const auto morph =
        has_morph ? clone_payload(*caller_morph) : emscripten::val::undefined();
    const auto modulations = caller_modulations == nullptr
                                 ? emscripten::val::undefined()
                                 : clone_payload(*caller_modulations);
    const auto palette = caller_palette == nullptr
                             ? emscripten::val::undefined()
                             : clone_payload(*caller_palette);
    const auto edge = caller_edge == nullptr ? emscripten::val::undefined()
                                             : clone_payload(*caller_edge);
    if (!isValid())
      return ParamSetResult::NO_EFFECT;
    ShaderChainDeparture departure;
    if (caller_edge != nullptr) {
      const auto result =
          decode_departure(edge, departure, opacity, height_scale);
      if (result != ParamSetResult::APPLIED)
        return result;
    }
    std::vector<std::string> names;
    std::vector<ShaderChainParameterWrite> writes;
    const auto writes_result =
        decode_parameter_writes(entries, preview, names, writes);
    if (writes_result != ParamSetResult::APPLIED)
      return writes_result;
    DecodedMorphEndpoints source_endpoints;
    ShaderChainSourceMorphWrite source{};
    if (has_morph) {
      const auto result = decode_source_morph(morph, source_endpoints, source);
      if (result != ParamSetResult::APPLIED)
        return result;
    }
    std::vector<DecodedMorphEndpoints> layers;
    std::vector<ShaderChainColorMorphWrite> layer_writes;
    if (caller_modulations != nullptr) {
      if (!hs_wasm::is_js_array(modulations))
        return ParamSetResult::MALFORMED_PAYLOAD;
      const size_t length = modulations["length"].as<size_t>();
      if (length > Pullback::Interp::MAX_CHAIN_OPS)
        return ParamSetResult::TOO_LONG;
      layers.resize(length);
      layer_writes.resize(length);
      for (size_t i = 0; i < length; ++i) {
        const auto result =
            decode_color_morph(modulations[i], layers[i], layer_writes[i]);
        if (result != ParamSetResult::APPLIED)
          return result;
      }
    }
    DecodedMorphEndpoints palette_endpoints;
    ShaderChainColorMorphWrite palette_write{};
    if (caller_palette != nullptr) {
      const auto result =
          decode_color_morph(palette, palette_endpoints, palette_write);
      if (result != ParamSetResult::APPLIED)
        return result;
    }
    ParamSetResult result = ParamSetResult::NO_EFFECT;
    with_effect<ShaderChain>([&]<typename SC>(SC &chain) {
      result = chain.update_parameters(
          writes, preview, has_morph ? &source : nullptr, layer_writes,
          caller_palette ? &palette_write : nullptr, opacity, height_scale,
          departure);
    });
    if (result == ParamSetResult::APPLIED)
      state->paused = state->effect->animations_paused();
    return result;
  }

  bool decoding = false;
  /** @brief Builds the JavaScript result for a chain operation.
   * @param code Engine operation status.
   * @param entry_index Entry index to report.
   * @return Object with code, status and entryIndex fields.
   */
  static emscripten::val chain_result(Pullback::Interp::ChainStatus code,
                                      int entry_index) {
    emscripten::val result = emscripten::val::object();
    result.set("code", emscripten::val(std::string(
                           code == Pullback::Interp::ChainStatus::OK
                               ? "APPLIED"
                               : Pullback::Interp::chain_status_name(code))));
    result.set("status", emscripten::val(code));
    result.set("entryIndex", entry_index);
    return result;
  }
};

/**
 * @brief ShaderChain handle for the live effect.
 * @param state Engine-shared incarnation state.
 * @return New handle, or null if the module or engine is dead or the live
 *         effect is not a ShaderChain.
 */
inline std::shared_ptr<ShaderChainBindings> acquire_shader_chain_bindings(
    const std::shared_ptr<WorkbenchBindingState> &state) {
  if (!workbench_module_alive() || !state->alive || !state->effect ||
      !state->entry)
    return nullptr;
  std::shared_ptr<ShaderChainBindings> result;
  hs_wasm::dispatch_resolution(
      state->width, state->height, [&]<int W, int H>() {
        if (state->entry->type_key == effect_type_key<ShaderChain<W, H>>())
          result = std::make_shared<ShaderChainBindings>(state);
      });
  return result;
}

/** @brief Registers the workbench adapter enums and classes with embind. */
static void bind_workbench_adapters() {
  emscripten::enum_<ChainSnapshotRestoreResult>("ChainSnapshotRestoreResult")
      .value("APPLIED", ChainSnapshotRestoreResult::APPLIED)
      .value("NOT_SHADER_CHAIN", ChainSnapshotRestoreResult::NOT_SHADER_CHAIN)
      .value("UNSUPPORTED_VERSION",
             ChainSnapshotRestoreResult::UNSUPPORTED_VERSION)
      .value("INVALID_LENGTH", ChainSnapshotRestoreResult::INVALID_LENGTH)
      .value("INVALID_VALUE", ChainSnapshotRestoreResult::INVALID_VALUE)
      .value("INVALID_CHAIN", ChainSnapshotRestoreResult::INVALID_CHAIN);
  emscripten::class_<ShaderChainBindings>("ShaderChainBindings")
      .smart_ptr<std::shared_ptr<ShaderChainBindings>>(
          "ShaderChainBindingsHandle")
      .function("isValid", &ShaderChainBindings::isValid)
      .function("getSnapshot", &ShaderChainBindings::getSnapshot)
      .function("restoreSnapshot", &ShaderChainBindings::restoreSnapshot)
      .function("setShaderChain", &ShaderChainBindings::setShaderChain)
      .function("setShaderChainParameters",
                &ShaderChainBindings::setShaderChainParameters)
      .function("clearShaderChainHistory",
                &ShaderChainBindings::clearShaderChainHistory)
      .function("setShaderChainSegueParameters",
                &ShaderChainBindings::setShaderChainSegueParameters)
      .function("setShaderChainDepartureParameters",
                &ShaderChainBindings::setShaderChainDepartureParameters)
      .function("setShaderChainTransitionParameters",
                &ShaderChainBindings::setShaderChainTransitionParameters)
      .function("setShaderChainSourceMorphParameters",
                &ShaderChainBindings::setShaderChainSourceMorphParameters)
      .function("setShaderChainMorphParameters",
                &ShaderChainBindings::setShaderChainMorphParameters)
      .function("setShaderChainPaletteMorphParameters",
                &ShaderChainBindings::setShaderChainPaletteMorphParameters)
      .function("getShaderChainParameterRanges",
                &ShaderChainBindings::getShaderChainParameterRanges)
      .function("getProgram", &ShaderChainBindings::getProgram)
      .class_function("getShaderChainCatalog",
                      &ShaderChainBindings::getShaderChainCatalog);
}
