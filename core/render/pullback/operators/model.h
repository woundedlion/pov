/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include <array>
#include <cstdint>
#include <new>
#include <optional>
#include <span>
#include <string_view>
#include <type_traits>

#include "core/render/pullback/color.h"
#include "core/render/pullback/contract.h"
#include "core/render/pullback/fields.h"
#include "core/render/pullback/material.h"
#include "core/render/pullback/runtime_snapshot.h"
#include "core/render/pullback/runtime_seeds.h"
#include "core/render/pullback/translation_lattice.h"
#include "core/render/pullback/warp.h"

/**
 * @file model.h
 * @brief The chain-interpreter operator model: the erased runtime ABI, the
 *        catalog-facing parameter schema, and the factory that derives one
 *        OperatorDescriptor from a typed operator model.
 */

namespace Pullback {

namespace Interp {

/** @brief Whether a derived parameter block appends the expected member bytes.
 *  @tparam Derived Derived parameter block.
 *  @tparam Base Base parameter block.
 *  @tparam Bytes Bytes of the members @p Derived adds.
 *  @return True when sizeof(Derived) is Base plus @p Bytes, padded to
 *          alignof(Derived). */
template <typename Derived, typename Base, size_t Bytes>
consteval bool appended_block_size_matches() {
  return sizeof(Derived) ==
         ((sizeof(Base) + Bytes + alignof(Derived) - 1) / alignof(Derived)) *
             alignof(Derived);
}

/** @brief Carrier identity of a chain endpoint; the CarrierList rank. */
enum class CarrierId : uint8_t {
  SPHERE = static_cast<uint8_t>(
      ::Pullback::Detail::FamilyRank<SphereSample, CarrierList>::VALUE),
  PLANE = static_cast<uint8_t>(
      ::Pullback::Detail::FamilyRank<PlaneSample, CarrierList>::VALUE),
  FIELD = static_cast<uint8_t>(
      ::Pullback::Detail::FamilyRank<FieldSample, CarrierList>::VALUE),
  COLOR = static_cast<uint8_t>(
      ::Pullback::Detail::FamilyRank<ColorSample, CarrierList>::VALUE)
};

/** @brief Result of a fallible lifecycle callback. */
enum class Status : uint8_t { OK, FAILED };

/** @brief CarrierId of a canonical carrier type.
 *  @tparam T Canonical carrier.
 *  @return The carrier's identity. */
template <CanonicalCarrier T> consteval CarrierId carrier_id_of() {
  return static_cast<CarrierId>(
      ::Pullback::Detail::FamilyRank<T, CarrierList>::VALUE);
}

/** @brief Catalog spelling of each carrier, indexed by CarrierId. */
inline constexpr auto CARRIER_NAMES =
    std::to_array<const char *>({"sphere", "plane", "field", "color"});
static_assert(CARRIER_NAMES.size() == CarrierList::SIZE);

/** @brief Whether the catalog spells carrier @p T as @p name.
 *  @tparam T Canonical carrier.
 *  @param name Candidate catalog spelling.
 *  @return True on a match. */
template <CanonicalCarrier T>
consteval bool carrier_named(std::string_view name) {
  return CARRIER_NAMES[static_cast<size_t>(carrier_id_of<T>())] == name;
}
static_assert(carrier_named<SphereSample>("sphere") &&
              carrier_named<PlaneSample>("plane") &&
              carrier_named<FieldSample>("field") &&
              carrier_named<ColorSample>("color"));

/**
 * @brief The (instance_id, operator_id) pair identity of one chain entry.
 * @details `stable_hash` seeds instance-owned resources, so a fresh init of
 * the same pair reconstructs the same resources deterministically.
 */
struct InstanceId {
  const char *instance;    ///< Instance label of the chain entry.
  const char *operator_id; ///< Operator id of the chain entry.
  uint32_t stable_hash;    ///< instance_hash() of the pair.
};

/** @brief FNV-1a over the instance label, a separator, and the operator id.
 *  @param instance Instance label.
 *  @param operator_id Operator id.
 *  @return The pair's stable hash. */
using Pullback::instance_hash;

/** @brief One ordered layer's authored spatial/displacement transition. */
struct ModulationMorph {
  std::string_view key;         ///< Modulation instance.
  ColorModulation::Params from; ///< Outgoing endpoint's mechanic strengths.
  ColorModulation::Params to;   ///< Incoming endpoint's mechanic strengths.
  float mix = 0.0f;             ///< Incoming endpoint weight.
  bool from_spatial = false;    ///< Outgoing endpoint uses the prepared source.
};

/**
 * @brief The interpreter's per-frame snapshot: shared engine-owned resources
 *        and transforms the operators read.
 * @details Pointers alias engine-owned storage and are valid only within the
 * draw_frame() that built the context.
 */
struct FrameContext {
  /** Generated palette bakes, indexed by the colorize palette-mode value. */
  std::array<const BakedPalette *, std::size(Color::PALETTE_MODE_IDS)>
      palettes{};
  const Pixel *hue_rotation_lut = nullptr; ///< Hue-rotation lookup table.
  const HueRotationGamutMask *hue_rotation_gamut =
      nullptr; ///< Hue table cell flags.
  std::span<const Modulation::Endpoint>
      modulations; ///< Keyed immutable sources.
  std::span<const ModulationMorph> modulation_morphs{}; ///< Authored blends.
  float angular_sample_radius = 0.0f; ///< Sample filter radius, in radians.

  /** @brief Finds the authored modulation blend.
   * @param key Layer instance.
   * @return The matching blend, or null outside a source transition. */
  const ModulationMorph *modulation_morph(std::string_view key) const {
    for (const auto &morph : modulation_morphs)
      if (morph.key == key)
        return &morph;
    return nullptr;
  }
};

using Pullback::TopologyField;

using Pullback::ParamFieldInfo;

/** @brief Requested blend between two enum options. */
struct EnumBlend {
  uint8_t from; ///< Outgoing option.
  uint8_t to;   ///< Incoming option.
  float mix;    ///< Incoming weight in [0, 1].
};

/** @brief Transient preview weights with an authored selector fallback.
 * @tparam N Number of selector options. */
template <size_t N> struct PreviewEnumWeights {
  using Weights = Color::EnumWeights<N>; ///< Evaluated option weights.

  Weights weights{};   ///< Authored preview or sampled column weights.
  bool active = false; ///< The weights override the authored enum byte.

  /** @brief Resolves the current weights.
   * @param value Authored option index.
   * @return Preview weights when present; otherwise unit weights on value. */
  Weights get(uint8_t value) const {
    return active ? weights : Weights::single(value);
  }

  /** @brief Sets or clears the preview override.
   * @param blend Requested option blend, or empty for the authored option.
   * @return Whether a preview override was present. */
  bool set(const std::optional<EnumBlend> &blend) {
    const bool was_active = active;
    active = blend.has_value();
    if (blend)
      weights = Weights::lerp_components(
          Weights::single(blend->from), Weights::single(blend->to), blend->mix);
    return was_active;
  }

  /** @brief Samples option weights between consecutive frame endpoints.
   * @param from Outgoing weights.
   * @param to Incoming weights.
   * @param fraction Column frame fraction. */
  void sample(const Weights &from, const Weights &to, float fraction) {
    active = true;
    weights = Weights::lerp_components(from, to, fraction);
  }
};

/** @brief Size and alignment of one arena-allocated block. */
struct BlockLayout {
  uint32_t size;  ///< Bytes.
  uint32_t align; ///< Alignment in bytes.
};

/** @brief Per-column material binding immediately before a paired source's prepared block. */
struct alignas(std::max_align_t) FragmentBinding {
  using Apply = float (*)(float, const Fragment &,
                          const uint8_t *); ///< Per-hit transfer.
  Apply apply;                              ///< Material kernel.
  const uint8_t *controls;                  ///< Prepared transfer state.
  const void *metrics;                      ///< Borrowed geometry attributes.
  const Color::GeneratedPaletteState *palette = nullptr; ///< Adjacent palette.

  /** @brief Applies the bound transfer to one visible source hit.
   * @param value Original field.
   * @param fragment Geometry registers.
   * @return Transferred field. */
  float operator()(float value, const Fragment &fragment) const {
    return apply(value, fragment, controls);
  }
};

/** @brief Recovers the binding of a paired source.
 * @param prepared Start of the source's prepared block.
 * @return Material binding for the current column. */
inline const FragmentBinding &fragment_binding(const uint8_t *prepared) {
  return *std::launder(reinterpret_cast<const FragmentBinding *>(
      prepared - sizeof(FragmentBinding)));
}

/** @brief Source callbacks compiled only for an adjacent material. */
struct FragmentSource {
  BlockLayout fixed_cache; ///< One endpoint without a column arena.
  void (*init)(void *cache, bool temporal); ///< Constructs cache storage.
  /// Convention the selected output supplies, or NONE.
  FragmentConvention (*supplied)(const void *params);
  const void *(*metrics)(void *cache, bool temporal,
                         const uint8_t *prepared); ///< Resolves the loop table.
  void (*run)(const void *, void *, const FrameContext &, const void *,
              const uint8_t *); ///< Paired evaluation.
};

/** @brief Builds callbacks for a source whose metrics are its prepared block.
 * @param supplied Selects the output convention.
 * @param run Evaluates the paired source.
 * @return Source callbacks without a geometry cache. */
inline constexpr FragmentSource
cacheless_fragment_source(decltype(FragmentSource::supplied) supplied,
                          decltype(FragmentSource::run) run) {
  return {{1, 1},
          [](void *, bool) {},
          supplied,
          [](void *, bool, const uint8_t *prepared) -> const void * {
            return prepared;
          },
          run};
}

/**
 * @brief The erased runtime ABI of one operator-table entry.
 * @details Blocks are arena-allocated by chain compilation from the declared
 * layouts. Param blocks must be trivially copyable: the value channel copies
 * them bytewise. `init` is infallible and initializes instance state.
 * `migrate` clones `src` into unconstructed `dst` storage. On failure, `dst`
 * remains unconstructed and `src` is untouched. `advance` steps per-frame clocks.
 * `prepare` derives the prepared block from context, params, state and the
 * TranslationLattice of its lattice source. State may cache parameter-derived resources in
 * `prepare`. `run` placement-constructs the output carrier after validation
 * of adjacency.
 */
struct OperatorRuntime {
  BlockLayout param;    ///< Parameter block layout.
  BlockLayout prepared; ///< Per-frame prepared block layout.
  BlockLayout state;    ///< Instance state block layout.
  /** Default-constructs a param block in place. */
  void (*construct_params)(void *params);
  /** Constructs and seeds a state block in place. */
  void (*init)(void *state, InstanceId id);
  /** Clones `src` state into unconstructed `dst` storage. */
  Status (*migrate)(void *dst, const void *src, InstanceId id);
  /** Destroys a constructed state block. */
  void (*destroy)(void *state);
  /** Steps the instance's per-frame clocks. */
  void (*advance)(void *state, const void *params);
  /** Constructs the frame's prepared block given its source's lattice. */
  void (*prepare)(const FrameContext &ctx, const void *params,
                  const void *state, uint8_t *prepared,
                  const TranslationLattice &downstream);
  /** Constructs the output carrier at `out` from the input at `in`. */
  void (*run)(const void *in, void *out, const FrameContext &ctx,
              const void *params, const uint8_t *prepared);
  /** Address of one schema field inside a param block, by schema index. */
  void *(*param_address)(void *params, uint16_t schema_index);
  /** Admission warning for a param block, or null when admissible. */
  const char *(*validate)(const void *params);
  /** Serialises the instance state. */
  RuntimeSnapshot (*capture_state)(const void *state) = nullptr;
  /** Restores instance state from a snapshot; false when not applied. */
  bool (*restore_state)(void *state, const RuntimeSnapshot &snapshot) = nullptr;
  /** Bound on the output plane magnitude over every phase, given a bound on
      the input's and its source's lattice; null unless the output carrier
      is PLANE. */
  float (*plane_bound)(const void *params, float input_bound,
                       const TranslationLattice &downstream) = nullptr;
  /** Writes the param block at a frame fraction between two endpoints. */
  void (*sample_params)(uint8_t *out, const void *from, const void *to,
                        float fraction) = nullptr;
  /** Constructs `out` as the state at a frame fraction between two endpoints,
      given the column's param block; null for a state without clocks, which
      the column reads at its current endpoint. */
  void (*sample_state)(void *out, const void *to, const void *params,
                       float fraction, const void *interval) = nullptr;
  /** Constructs a clock interval in history prepared storage. */
  void (*prepare_interval)(void *out, const void *from,
                           const void *to) = nullptr;
  BlockLayout interval{1, 1}; ///< Retained column clock interval layout.
  /** Exact modulation instance label, or null for other operator kinds. */
  std::string_view (*modulation_key)(const void *state) = nullptr;
  /** Whether a changed schema field keeps one evaluation at the column-sampled
      params instead of one per endpoint. */
  bool (*temporal_hold_field)(uint16_t field, const void *from,
                              const void *to) = nullptr;
  /** Whether the endpoints are compatible for column-time sampling. */
  bool (*history_continuous)(const void *from, const void *to) = nullptr;
  /** Sets the preview blend or clears it when empty. Returns whether an
   * override was present before the call. */
  bool (*set_enum_blend)(void *params,
                         const std::optional<EnumBlend> &blend) = nullptr;
  /** Conservative fold advisory for a field operator, or infinity. */
  float (*fold_strength)(const void *params) = nullptr;
  /** Translation symmetry the output reports to the entries whose source it
      is; null for none. */
  TranslationLattice (*translation_lattice)(const void *params) = nullptr;
  /** Whether the selected parameters need projection edge distance. */
  bool (*requires_edge_distance)(const void *params) = nullptr;
  /** Overrides projection edge-distance availability for the selected layout. */
  bool (*edge_distance_available)(const void *params) = nullptr;
  /** Samples an unweighted planar source, or is null for other operators. */
  float (*sample_source)(const PlaneSample &input, const void *params,
                         const uint8_t *prepared) = nullptr;
  /** Applies the current crossing's weighting and coverage to a raw field. */
  FieldSample (*finish_source)(const PlaneSample &input, float raw,
                               const void *params,
                               const FrameContext &ctx) = nullptr;
  /** Blends evaluated field endpoints, or is null without field morphing. */
  FieldSample (*blend_source_fields)(const FieldSample &from,
                                     const FieldSample &to, float t) = nullptr;
  /** Whether `prepare` reads its source's lattice. */
  bool prepare_reads_lattice = false;
  const FragmentSource *fragments = nullptr; ///< Optional producer callbacks.
  FragmentBinding::Apply material = nullptr; ///< Optional per-hit transfer.
  /** Convention a material's selected controls need; null when it is the
      declared input. */
  FragmentConvention (*fragment_requirement)(const void *params) = nullptr;
};

/**
 * @brief One operator's record.
 */
struct OperatorDescriptor {
  const char *operator_id;      ///< Stable versioned operator id.
  const char *display_name;     ///< Catalog display name.
  CarrierId input;              ///< Input carrier.
  CarrierId output;             ///< Output carrier.
  const ParamFieldInfo *schema; ///< Registered parameter schema.
  uint16_t schema_count;        ///< Entries in `schema`.
  OperatorRuntime runtime;      ///< Erased lifecycle callbacks and layouts.
  bool approximate;             ///< Whether the operator is approximate.
  ApproximationOracleId oracle; ///< Reference kernel of an approximation.
  const ApproximationMetric *metrics; ///< Approximation metrics; may be null.
  uint8_t metric_count;               ///< Entries in `metrics`.
  /** Whether a projection's plane output carries edge distance. */
  bool edge_distance_available;
  FragmentConvention fragment_input =
      FragmentConvention::NONE; ///< Required registers.
  FragmentConvention fragment_output =
      FragmentConvention::NONE; ///< Offered registers.

  /** @brief The schema as a span. @return `schema` over `schema_count`. */
  std::span<const ParamFieldInfo> schema_span() const {
    return {schema, schema_count};
  }
};

namespace Detail {

/** @brief The family's TOPOLOGY table, or an empty one when it declares none.
 *  @tparam Params Parameter family.
 *  @return The topology table. */
template <typename Params> consteval auto topology_of() {
  if constexpr (requires { Params::TOPOLOGY; })
    return Params::TOPOLOGY;
  else
    return std::array<TopologyField<Params>, 0>{};
}

} // namespace Detail

/** @brief Whether topology catalog defaults match the parameter defaults.
 *  @tparam Params Parameter family.
 *  @return True when every topology default matches. */
template <typename Params> consteval bool topology_defaults_match() {
  constexpr auto TOPOLOGY = Detail::topology_of<Params>();
  constexpr Params DEFAULTS{};
  for (const auto &field : TOPOLOGY)
    if (DEFAULTS.*(field.member) != field.def)
      return false;
  return true;
}

namespace Detail {

/**
 * @brief Builds the registered schema of @p Model.
 * @tparam Model The operator model.
 * @return Family FIELDS entries, then TOPOLOGY entries, then EXTRA_SCHEMA entries.
 */
template <typename Model> consteval auto make_schema() {
  using Params = typename Model::Params;
  static_assert(field_curves_supported<Params>(),
                "operator schema: unsupported registered field curve");
  static_assert(topology_defaults_match<Params>());
  constexpr auto TOPOLOGY = topology_of<Params>();
  constexpr size_t FIELD_COUNT = Params::FIELDS.size();
  constexpr size_t EXTRA_COUNT = [] {
    if constexpr (requires { Params::EXTRA_SCHEMA; })
      return Params::EXTRA_SCHEMA.size();
    else
      return size_t{0};
  }();
  std::array<ParamFieldInfo, FIELD_COUNT + TOPOLOGY.size() + EXTRA_COUNT> out{};
  constexpr Params DEFAULTS{};
  for (size_t index = 0; index < FIELD_COUNT; ++index)
    out[index] = numeric_field_info(Params::FIELDS[index], DEFAULTS);
  for (size_t index = 0; index < TOPOLOGY.size(); ++index) {
    const auto &topo = TOPOLOGY[index];
    out[FIELD_COUNT + index] =
        enum_field_info(topo.id, nullptr, {topo.value_ids, topo.value_count},
                        topo.def, topo.topology_gate, topo.blend);
  }
  if constexpr (EXTRA_COUNT > 0)
    for (size_t index = 0; index < EXTRA_COUNT; ++index)
      out[FIELD_COUNT + TOPOLOGY.size() + index] = Params::EXTRA_SCHEMA[index];
  if constexpr (requires { Params::field_sources(std::string_view{}); })
    for (auto &field : out)
      field.sources = Params::field_sources(field.id);
  return out;
}

} // namespace Detail

/** @brief Whether every schema id is non-null and unique across the schema.
 *  @tparam N Schema size.
 *  @param schema Registered schema.
 *  @return True when the ids are valid. */
template <size_t N>
consteval bool schema_ids_unique(const std::array<ParamFieldInfo, N> &schema) {
  for (size_t i = 0; i < N; ++i) {
    if (schema[i].id == nullptr)
      return false;
    for (size_t j = 0; j < i; ++j)
      if (std::string_view(schema[i].id) == schema[j].id)
        return false;
  }
  return true;
}

/** @brief Every topology enum8 is a genuine switch with well-formed values.
 *  @tparam N Schema size.
 *  @param schema Registered schema.
 *  @return True when each has at least two uniquely named values and an
 *          in-range default. */
template <size_t N>
consteval bool
topology_wellformed(const std::array<ParamFieldInfo, N> &schema) {
  for (const ParamFieldInfo &field : schema) {
    if (!field.topology)
      continue;
    if (field.enum_count < 2 || field.enum_ids == nullptr ||
        field.enum_def >= field.enum_count)
      return false;
    for (uint8_t value = 0; value < field.enum_count; ++value) {
      if (field.enum_ids[value] == nullptr)
        return false;
      for (uint8_t previous = 0; previous < value; ++previous)
        if (std::string_view(field.enum_ids[value]) == field.enum_ids[previous])
          return false;
    }
  }
  return true;
}

/**
 * @brief Every gated field names a topology enum8 of the same schema whose
 *        live-value mask both admits and rejects at least one value.
 *        Gate selectors must be ungated.
 * @tparam N Schema size.
 * @param schema Registered schema.
 * @return True when every gate is well-formed.
 */
template <size_t N>
consteval bool gates_wellformed(const std::array<ParamFieldInfo, N> &schema) {
  for (const ParamFieldInfo &field : schema) {
    if (field.gated_by == nullptr)
      continue;
    const ParamFieldInfo *gate = nullptr;
    for (const ParamFieldInfo &candidate : schema)
      if (candidate.topology &&
          std::string_view(candidate.id) == field.gated_by)
        gate = &candidate;
    if (gate == nullptr || gate->gated_by != nullptr || gate->enum_count > 16)
      return false;
    const uint32_t all = (uint32_t{1} << gate->enum_count) - 1u;
    const uint32_t live = field.gate_values;
    if ((live & all) == 0 || (live & all) == all || (live & ~all) != 0)
      return false;
  }
  return true;
}

/** @brief Whether every float default lies within its declared range.
 *  @tparam N Schema size.
 *  @param schema Registered schema.
 *  @return True when every default is in range. */
template <size_t N>
consteval bool defaults_in_range(const std::array<ParamFieldInfo, N> &schema) {
  for (const ParamFieldInfo &field : schema)
    if (!field.topology && !(field.def >= field.min && field.def <= field.max))
      return false;
  return true;
}

/** @brief The registered schema of @p Model: family fields, topology, then extra fields. */
template <typename Model>
inline constexpr auto SCHEMA = Detail::make_schema<Model>();

/** @brief Constrained families snap their fields or state a convexity contract.
 *  @tparam Model The operator model.
 *  @return True when the model satisfies the contract or is unconstrained. */
template <typename Model> consteval bool admissibility_curves_valid() {
  if constexpr (requires(const typename Model::Params &params) {
                  Model::validate(params);
                }) {
    if constexpr (requires { Model::ADMISSIBILITY_CONVEXITY; })
      return std::string_view(Model::ADMISSIBILITY_CONVEXITY).size() > 0;
    for (const ParamFieldInfo &field : SCHEMA<Model>)
      if (field.curve != FieldCurve::SNAP)
        return false;
  }
  return true;
}

namespace Detail {

/** @brief Whether a state type declares a `temporal_sample` overload.
 * @tparam State Operator instance state.
 * @tparam Params Operator param block. */
template <typename State, typename Params>
concept TemporalState =
    requires(State &out, const State &state, const Params &params) {
      temporal_sample(out, temporal_interval(state, state), params, 0.0f);
    };

/** Typed-to-erased trampolines over one operator model. */
template <typename Model> struct ErasedAdapter {
  using Params = typename Model::Params;     ///< The model's param block.
  using State = typename Model::State;       ///< The model's instance state.
  using Prepared = typename Model::Prepared; ///< The model's prepared block.
  using Input = typename Model::Input;       ///< The model's input carrier.
  using Output = typename Model::Output;     ///< The model's output carrier.

  /** @brief Default-constructs a param block. @param params Raw storage. */
  static void construct_params(void *params) { ::new (params) Params{}; }

  /**
   * @brief Runs `Model::validate` when declared.
   * @param params Param block.
   * @return Admission warning, or null when admissible or undeclared.
   */
  static const char *validate(const void *params) {
    if constexpr (requires(const Params &p) { Model::validate(p); })
      return Model::validate(
          *std::launder(static_cast<const Params *>(params)));
    return nullptr;
  }

  /** @brief Reads the model's fixed-step fold advisory.
   * @param params Parameter block.
   * @return Advisory strength, or infinity for another operator. */
  static float fold_strength(const void *params) {
    if constexpr (requires(const Params &p) { Model::fold_strength(p); })
      return Model::fold_strength(
          *std::launder(static_cast<const Params *>(params)));
    return INFINITY;
  }

  /**
   * @brief Constructs a State and runs `Model::init` on it.
   * @param state Raw state storage.
   * @param id Chain-entry identity.
   */
  static void init(void *state, InstanceId id) {
    Model::init(*::new (state) State{}, id);
  }

  /**
   * @brief Constructs a State at @p dst and migrates @p src into it.
   * @param dst Raw state storage; left unconstructed on failure.
   * @param src Constructed source state.
   * @param id Chain-entry identity.
   * @return The model's migrate status.
   */
  static Status migrate(void *dst, const void *src, InstanceId id) {
    State &clone = *::new (dst) State{};
    const Status status = Model::migrate(
        clone, *std::launder(static_cast<const State *>(src)), id);
    if (status != Status::OK)
      clone.~State();
    return status;
  }

  /** @brief Destroys a State. @param state Constructed state. */
  static void destroy(void *state) {
    std::launder(static_cast<State *>(state))->~State();
  }

  /**
   * @brief Captures a State through its RuntimeStateCodec.
   * @param state Constructed state.
   * @return The snapshot.
   */
  static RuntimeSnapshot capture_state(const void *state) {
    return RuntimeStateCodec<State>::capture(
        *std::launder(static_cast<const State *>(state)));
  }

  /**
   * @brief Restores a State through its RuntimeStateCodec.
   * @param state Constructed state.
   * @param snapshot Captured snapshot.
   * @return Whether the snapshot was applied.
   */
  static bool restore_state(void *state, const RuntimeSnapshot &snapshot) {
    return RuntimeStateCodec<State>::restore(
        *std::launder(static_cast<State *>(state)), snapshot);
  }

  /**
   * @brief Forwards to `Model::advance`.
   * @param state Constructed state.
   * @param params Param block bytes.
   */
  static void advance(void *state, const void *params) {
    Model::advance(*std::launder(static_cast<State *>(state)),
                   *std::launder(static_cast<const Params *>(params)));
  }

  /**
   * @brief Constructs the prepared block from `Model::prepare`, passing
   *        @p downstream when the model declares the lattice overload.
   * @param ctx Frame context.
   * @param params Param block bytes.
   * @param state Constructed state.
   * @param prepared Raw prepared storage.
   * @param downstream The source's lattice.
   */
  static void prepare(const FrameContext &ctx, const void *params,
                      const void *state, uint8_t *prepared,
                      const TranslationLattice &downstream) {
    const Params &block = *std::launder(static_cast<const Params *>(params));
    const State &current = *std::launder(static_cast<const State *>(state));
    if constexpr (requires { Model::prepare(ctx, block, current, downstream); })
      ::new (static_cast<void *>(prepared))
          Prepared{Model::prepare(ctx, block, current, downstream)};
    else
      ::new (static_cast<void *>(prepared))
          Prepared{Model::prepare(ctx, block, current)};
  }

  /**
   * @brief Constructs the output carrier from `Model::run`.
   * @param in Input carrier.
   * @param out Raw output carrier storage.
   * @param ctx Frame context.
   * @param params Param block bytes.
   * @param prepared Prepared block bytes.
   */
  static void run(const void *in, void *out, const FrameContext &ctx,
                  const void *params, const uint8_t *prepared) {
    if constexpr (::Pullback::Detail::fragment_input<Model>() !=
                  FragmentConvention::NONE) {
      ::new (out) Output(*static_cast<const Input *>(in));
    } else if constexpr (std::is_same_v<Output, FieldSample>) {
      ::new (out) LayeredFieldSample{Model::run(
          *std::launder(static_cast<const Input *>(in)), ctx,
          *std::launder(static_cast<const Params *>(params)),
          *std::launder(reinterpret_cast<const Prepared *>(prepared)))};
    } else {
      ::new (out) Output{Model::run(
          *std::launder(static_cast<const Input *>(in)), ctx,
          *std::launder(static_cast<const Params *>(params)),
          *std::launder(reinterpret_cast<const Prepared *>(prepared)))};
    }
  }

  /** @brief Dispatches the model's raw planar sampling hook.
   * @param input Projected sample.
   * @param params Erased live parameter block.
   * @param prepared Erased prepared frame state.
   * @return Raw source field. */
  static float sample_source(const PlaneSample &input, const void *params,
                             const uint8_t *prepared) {
    return Model::sample(
        input, *std::launder(static_cast<const Params *>(params)),
        *std::launder(reinterpret_cast<const Prepared *>(prepared)));
  }

  /** @brief Dispatches weighting and coverage for an already sampled source.
   * @param input Projected sample.
   * @param raw Raw source field.
   * @param params Erased live parameter block.
   * @param ctx Frame context.
   * @return Weighted field sample with provenance. */
  static FieldSample finish_source(const PlaneSample &input, float raw,
                                   const void *params,
                                   const FrameContext &ctx) {
    return Model::finish_source(
        input, raw, *std::launder(static_cast<const Params *>(params)), ctx);
  }

  /**
   * @brief Writes the param block between two endpoints along each field's
   *        transition curve.
   * @param out Raw param storage.
   * @param from Param block at fraction 0.
   * @param to Param block at fraction 1.
   * @param fraction Frame fraction in [0, 1].
   */
  static void sample_params(uint8_t *out, const void *from, const void *to,
                            float fraction) {
    const Params &a = *std::launder(static_cast<const Params *>(from));
    const Params &b = *std::launder(static_cast<const Params *>(to));
    Params value = Pullback::Fields::interpolate(a, b, fraction);
    if constexpr (requires { Params::sample_extra(value, a, b, fraction); })
      Params::sample_extra(value, a, b, fraction);
    ::new (static_cast<void *>(out)) Params{value};
  }

  /**
   * @brief Constructs a copy of @p to whose clocks are sampled between the
   *        endpoints by the state's `temporal_sample` overload.
   * @param out Raw state storage.
   * @param to Constructed state at fraction 1.
   * @param params The column's param block.
   * @param fraction Frame fraction in [0, 1].
   * @param interval Prepared frame clocks.
   */
  static void sample_state(void *out, const void *to, const void *params,
                           float fraction, const void *interval) {
    using Interval = decltype(temporal_interval(std::declval<const State &>(),
                                                std::declval<const State &>()));
    const State &end = *std::launder(static_cast<const State *>(to));
    State &column = *::new (out) State(end);
    temporal_sample(
        column, *std::launder(static_cast<const Interval *>(interval)),
        *std::launder(static_cast<const Params *>(params)), fraction);
  }

  /** @brief Constructs a prepared clock interval.
   * @param out Raw interval storage.
   * @param from Previous state.
   * @param to Current state. */
  static void prepare_interval(void *out, const void *from, const void *to) {
    const State &a = *std::launder(static_cast<const State *>(from));
    const State &b = *std::launder(static_cast<const State *>(to));
    using Interval = decltype(temporal_interval(a, b));
    static_assert(std::is_trivially_destructible_v<Interval>);
    ::new (out) Interval(temporal_interval(a, b));
  }

  /**
   * @brief Forwards to `Model::plane_bound`, passing @p downstream when the
   *        model declares the lattice overload.
   * @param params Param block.
   * @param input_bound Bound on the input plane magnitude.
   * @param downstream The source's lattice.
   * @return Bound on the output plane magnitude.
   */
  static float plane_bound(const void *params, float input_bound,
                           const TranslationLattice &downstream) {
    const Params &block = *std::launder(static_cast<const Params *>(params));
    if constexpr (requires {
                    Model::plane_bound(block, input_bound, downstream);
                  })
      return Model::plane_bound(block, input_bound, downstream);
    else
      return Model::plane_bound(block, input_bound);
  }

  /**
   * @brief Address of one schema field inside a param block.
   * @param params Param block.
   * @param schema_index Index into the model's SCHEMA.
   * @return The field's address.
   */
  static void *param_address(void *params, uint16_t schema_index) {
    Params &block = *std::launder(static_cast<Params *>(params));
    constexpr size_t FIELD_COUNT = Params::FIELDS.size();
    if (schema_index < FIELD_COUNT)
      return &(block.*(Params::FIELDS[schema_index].member));
    constexpr auto TOPOLOGY = topology_of<Params>();
    const size_t topo_index = schema_index - FIELD_COUNT;
    if (topo_index < TOPOLOGY.size())
      return &(block.*(TOPOLOGY[topo_index].member));
    if constexpr (requires { block.extra_address(size_t{}); }) {
      const size_t extra_index = topo_index - TOPOLOGY.size();
      if (extra_index < Params::EXTRA_SCHEMA.size())
        return block.extra_address(extra_index);
    }
    HS_CHECK(false, "operator param_address: schema index out of range");
    return nullptr;
  }
};

/**
 * @brief The erased plane_bound of @p Model, or null unless it outputs PLANE.
 * @tparam Model The operator model.
 * @return The callback pointer.
 */
template <typename Model> constexpr auto model_plane_bound() {
  using PlaneBound = float (*)(const void *, float, const TranslationLattice &);
  if constexpr (std::is_same_v<typename Model::Output, PlaneSample>)
    return static_cast<PlaneBound>(&ErasedAdapter<Model>::plane_bound);
  else
    return static_cast<PlaneBound>(nullptr);
}

/**
 * @brief The erased sample_state of @p Model, or null when its state declares
 *        no `temporal_sample` overload.
 * @tparam Model The operator model.
 * @return The callback pointer.
 */
template <typename Model> constexpr auto model_sample_state() {
  using SampleState =
      void (*)(void *, const void *, const void *, float, const void *);
  using State = typename Model::State;
  if constexpr (TemporalState<State, typename Model::Params>) {
    static_assert(std::is_copy_constructible_v<State>,
                  "operator model: a sampled state must be copyable");
    return static_cast<SampleState>(&ErasedAdapter<Model>::sample_state);
  } else {
    return static_cast<SampleState>(nullptr);
  }
}

/** @brief Interval preparation callback for a temporal operator.
 * @tparam Model Operator model.
 * @return Callback, or null for a state without clocks. */
template <typename Model> constexpr auto model_prepare_interval() {
  using Prepare = void (*)(void *, const void *, const void *);
  if constexpr (TemporalState<typename Model::State, typename Model::Params>)
    return static_cast<Prepare>(&ErasedAdapter<Model>::prepare_interval);
  else
    return static_cast<Prepare>(nullptr);
}

/** @brief Storage for column clock intervals.
 * @tparam Model Operator model.
 * @return Interval layout, or an empty byte. */
template <typename Model> constexpr BlockLayout model_interval_layout() {
  using State = typename Model::State;
  if constexpr (TemporalState<State, typename Model::Params>) {
    using Interval = decltype(temporal_interval(std::declval<const State &>(),
                                                std::declval<const State &>()));
    return {sizeof(Interval), alignof(Interval)};
  } else {
    return {1, 1};
  }
}

/** @brief Optional modulation instance key accessor.
 * @tparam Model Operator model.
 * @return Erased accessor or null. */
template <typename Model> constexpr auto model_modulation_key() {
  using Key = std::string_view (*)(const void *);
  if constexpr (requires(const typename Model::State &state) {
                  Model::modulation_key(state);
                })
    return static_cast<Key>(+[](const void *state) {
      return Model::modulation_key(
          *std::launder(static_cast<const typename Model::State *>(state)));
    });
  else
    return static_cast<Key>(nullptr);
}

/** @brief Whether the model declares the lattice overload of `prepare`.
 * @tparam Model Operator model.
 * @return True when `Model::prepare` takes the downstream lattice. */
template <typename Model> constexpr bool model_prepare_reads_lattice() {
  return requires(const FrameContext &ctx, const typename Model::Params &params,
                  const typename Model::State &state,
                  const TranslationLattice &lattice) {
    Model::prepare(ctx, params, state, lattice);
  };
}

/** @brief Optional reported translation lattice.
 * @tparam Model Operator model.
 * @return Erased accessor or null. */
template <typename Model> constexpr auto model_translation_lattice() {
  using Lattice = TranslationLattice (*)(const void *);
  if constexpr (requires(const typename Model::Params &params) {
                  {
                    Model::translation_lattice(params)
                  } -> std::same_as<TranslationLattice>;
                })
    return static_cast<Lattice>(+[](const void *params) {
      return Model::translation_lattice(
          *std::launder(static_cast<const typename Model::Params *>(params)));
    });
  else
    return static_cast<Lattice>(nullptr);
}

/** @brief Erases the edge-distance requirement of the model's topology.
 * @tparam Model Operator model.
 * @return Parameter predicate or null when edge distance is unused. */
template <typename Model> constexpr auto model_requires_edge_distance() {
  using Params = typename Model::Params;
  using Predicate = bool (*)(const void *);
  if constexpr (requires(const Params &params) {
                  {
                    Model::requires_edge_distance(params)
                  } -> std::same_as<bool>;
                })
    return static_cast<Predicate>(+[](const void *block) {
      return Model::requires_edge_distance(
          *std::launder(static_cast<const Params *>(block)));
    });
  else
    return static_cast<Predicate>(nullptr);
}

/** @brief Optional edge-distance availability for the selected layout.
 * @tparam Model Operator model.
 * @return Parameter predicate or null. */
template <typename Model>
constexpr auto model_edge_distance_available()
    -> decltype(OperatorRuntime::edge_distance_available) {
  using Params = typename Model::Params;
  if constexpr (requires(const Params &params) {
                  Model::edge_distance_available(params);
                })
    return [](const void *block) {
      return Model::edge_distance_available(
          *std::launder(static_cast<const Params *>(block)));
    };
  return nullptr;
}

/** @brief Whether the model separates planar sampling from field weighting.
 * @tparam Model Operator model. */
template <typename Model>
concept SourceSampling =
    requires(const PlaneSample &input, const typename Model::Params &params,
             const typename Model::Prepared &prepared,
             const FrameContext &ctx) {
      Model::sample(input, params, prepared);
      Model::finish_source(input, 0.0f, params, ctx);
    };

/** @brief Optional unweighted planar sampler.
 * @tparam Model Operator model.
 * @return Erased sampler or null. */
template <typename Model> constexpr auto model_sample_source() {
  if constexpr (SourceSampling<Model>)
    return &ErasedAdapter<Model>::sample_source;
  else
    return nullptr;
}

/** @brief Optional weighting and coverage of a planar sample.
 * @tparam Model Operator model.
 * @return Erased finishing callback or null. */
template <typename Model> constexpr auto model_finish_source() {
  if constexpr (SourceSampling<Model>)
    return &ErasedAdapter<Model>::finish_source;
  else
    return nullptr;
}

/** @brief Optional source morph between evaluated fields.
 * @tparam Model Operator model.
 * @return Field blend function or null. */
template <typename Model> constexpr auto model_blend_source_fields() {
  if constexpr (requires { Model::blend_source_fields; }) {
    static_assert(std::is_same_v<typename Model::Output, FieldSample>);
    return &Model::blend_source_fields;
  } else {
    return nullptr;
  }
}

/** @brief Optional fragment producer.
 * @tparam Model Operator model.
 * @return Fragment source callbacks or null. */
template <typename Model> constexpr const FragmentSource *model_fragments() {
  if constexpr (requires { Model::FRAGMENTS; })
    return &Model::FRAGMENTS;
  return nullptr;
}

/** @brief Optional fragment material.
 * @tparam Model Operator model.
 * @return Per-hit transfer or null. */
template <typename Model> constexpr FragmentBinding::Apply model_material() {
  using Prepared = typename Model::Prepared;
  if constexpr (::Pullback::Detail::fragment_input<Model>() !=
                FragmentConvention::NONE)
    return [](float value, const Fragment &fragment, const uint8_t *prepared) {
      return Model::apply(
          value, fragment,
          *std::launder(reinterpret_cast<const Prepared *>(prepared)));
    };
  return nullptr;
}

/** @brief Optional parameter-dependent fragment convention.
 * @tparam Model Operator model.
 * @return Erased selector or null. */
template <typename Model>
constexpr auto model_fragment_requirement()
    -> decltype(OperatorRuntime::fragment_requirement) {
  using Params = typename Model::Params;
  if constexpr (requires(const Params &params) {
                  Model::fragment_requirement(params);
                })
    return [](const void *block) {
      return Model::fragment_requirement(
          *std::launder(static_cast<const Params *>(block)));
    };
  return nullptr;
}

/** @brief Optional policy for field changes that keep one evaluation at
 *        the column-sampled parameters.
 * @tparam Model Operator model.
 * @return Field policy or null. */
template <typename Model> constexpr auto model_temporal_hold_field() {
  using Params = typename Model::Params;
  using Policy = bool (*)(uint16_t, const void *, const void *);
  if constexpr (requires(uint16_t field, const Params &p) {
                  Model::temporal_hold_field(field, p, p);
                })
    return static_cast<Policy>(
        +[](uint16_t field, const void *from, const void *to) {
          return Model::temporal_hold_field(
              field, *std::launder(static_cast<const Params *>(from)),
              *std::launder(static_cast<const Params *>(to)));
        });
  else if constexpr (requires(uint16_t field) {
                       Model::temporal_hold_field(field);
                     })
    return static_cast<Policy>(+[](uint16_t field, const void *, const void *) {
      return Model::temporal_hold_field(field);
    });
  else
    return static_cast<Policy>(nullptr);
}

/** @brief Optional continuity check across an operator's parameter endpoints.
 * @tparam Model Operator model.
 * @return Erased continuity callback or null. */
template <typename Model> constexpr auto model_history_continuous() {
  using Params = typename Model::Params;
  using History = bool (*)(const void *, const void *);
  if constexpr (requires(const Params &params) {
                  Model::history_continuous(params, params);
                })
    return static_cast<History>(+[](const void *from, const void *to) {
      return Model::history_continuous(
          *std::launder(static_cast<const Params *>(from)),
          *std::launder(static_cast<const Params *>(to)));
    });
  else
    return static_cast<History>(nullptr);
}

/** @brief Optional setter for an operator's blended preview selector.
 * @tparam Model Operator model.
 * @return Erased setter or null. */
template <typename Model> constexpr auto model_set_enum_blend() {
  using Params = typename Model::Params;
  using Setter = bool (*)(void *, const std::optional<EnumBlend> &);
  if constexpr (requires(Params &params,
                         const std::optional<EnumBlend> &blend) {
                  params.set_enum_blend(blend);
                })
    return static_cast<Setter>(+[](void *params,
                                   const std::optional<EnumBlend> &blend) {
      return std::launder(static_cast<Params *>(params))->set_enum_blend(blend);
    });
  else
    return static_cast<Setter>(nullptr);
}

/**
 * @brief `Model::APPROXIMATE`, defaulting to false.
 * @tparam Model The operator model.
 * @return Whether the model is approximate.
 */
template <typename Model> consteval bool model_approximate() {
  if constexpr (requires { Model::APPROXIMATE; })
    return Model::APPROXIMATE;
  else
    return false;
}

/**
 * @brief `Model::ORACLE`, defaulting to ApproximationOracleId::NONE.
 * @tparam Model The operator model.
 * @return The oracle id.
 */
template <typename Model> consteval ApproximationOracleId model_oracle() {
  if constexpr (requires { Model::ORACLE; })
    return Model::ORACLE;
  else
    return ApproximationOracleId::NONE;
}

/**
 * @brief `Model::METRICS` data, or null when undeclared.
 * @tparam Model The operator model.
 * @return Pointer to the first metric.
 */
template <typename Model> constexpr const ApproximationMetric *model_metrics() {
  if constexpr (requires { Model::METRICS; })
    return Model::METRICS.data();
  else
    return nullptr;
}

/**
 * @brief Number of `Model::METRICS`, or 0 when undeclared.
 * @tparam Model The operator model.
 * @return The metric count.
 */
template <typename Model> consteval uint8_t model_metric_count() {
  if constexpr (requires { Model::METRICS; })
    return static_cast<uint8_t>(Model::METRICS.size());
  else
    return 0;
}

/**
 * @brief `Model::NON_FLOATING_FIELDS_EXACT`, defaulting to true.
 * @tparam Model The operator model.
 * @return Whether non-floating fields are exact.
 */
template <typename Model> consteval bool model_non_floating_fields_exact() {
  if constexpr (requires { Model::NON_FLOATING_FIELDS_EXACT; })
    return Model::NON_FLOATING_FIELDS_EXACT;
  else
    return true;
}

/**
 * @brief Whether `Model::METRICS` includes a final framebuffer metric.
 * @tparam Model The operator model.
 * @return False when METRICS is undeclared.
 */
template <typename Model> consteval bool model_final_framebuffer_metric() {
  if constexpr (requires { Model::METRICS; })
    return has_final_framebuffer_metric<Model>();
  else
    return false;
}

} // namespace Detail

/** @brief Instance state of a model that owns nothing. */
struct EmptyState {};

/**
 * @brief State and defaulted lifecycle for a model whose instance state is a
 *        plain value.
 * @details `init` leaves the default-constructed state; `migrate` clones by
 * assignment, so `dst` is fully constructed and `src` untouched. A model that
 * seeds instance-owned resources declares its own `init`.
 * @tparam S The model's State type.
 */
template <typename S> struct ValueStateModel {
  using State = S; ///< The model's instance state.
  /** @brief Leaves the default-constructed state. */
  static void init(State &, InstanceId) {}
  /**
   * @brief Clones @p src into @p dst by assignment.
   * @param dst Destination state.
   * @param src Source state.
   * @return Status::OK.
   */
  static Status migrate(State &dst, const State &src, InstanceId) {
    dst = src;
    return Status::OK;
  }
};

/** @brief State and defaulted lifecycle for a model with no instance state. */
struct StatelessModel : ValueStateModel<EmptyState> {
  /** @brief No clocks to step. @tparam Params The model's param block. */
  template <typename Params> static void advance(State &, const Params &) {}
};

/**
 * @brief Derives one OperatorDescriptor from a typed operator model.
 * @details Every derivable field comes from the member that owns it: carriers
 * from Input/Output, block layouts from sizeof/alignof, the schema from the
 * family FIELDS, TOPOLOGY and EXTRA_SCHEMA tables, the callbacks as typed-to-erased
 * trampolines, and approximation metadata from the model's declarations.
 * @tparam Model The operator model.
 * @return The model's descriptor.
 */
template <typename Model>
constexpr OperatorDescriptor make_operator_descriptor() {
  using Params = typename Model::Params;
  using State = typename Model::State;
  using Prepared = typename Model::Prepared;
  static_assert(admissibility_curves_valid<Model>(),
                "validated operator fields must SNAP or declare "
                "ADMISSIBILITY_CONVEXITY");
  static_assert(CanonicalCarrier<typename Model::Input> &&
                    CanonicalCarrier<typename Model::Output>,
                "operator model: carriers must be canonical");
  static_assert(::Pullback::Detail::FamilyRank<typename Model::Input,
                                               CarrierList>::VALUE <=
                    ::Pullback::Detail::FamilyRank<typename Model::Output,
                                                   CarrierList>::VALUE,
                "operator model: family rank may not decrease");
  static_assert(
      !std::is_same_v<typename Model::Output, PlaneSample> ||
          requires(const Params &params) {
            { Model::plane_bound(params, 0.0f) } -> std::same_as<float>;
          } ||
          requires(const Params &params) {
            {
              Model::plane_bound(params, 0.0f, TranslationLattice{})
            } -> std::same_as<float>;
          },
      "operator model: a PLANE-output model must declare "
      "plane_bound(params, input_bound[, lattice])");
  static_assert(std::is_trivially_copyable_v<Params>,
                "param blocks are byte-copied by the value channel");
  static_assert(std::is_trivially_destructible_v<Params> &&
                    std::is_trivially_destructible_v<Prepared>,
                "operator model: param and prepared blocks must be trivially "
                "destructible");
  static_assert(std::is_default_constructible_v<State>,
                "operator model: state must be default-constructible");
  static_assert(alignof(Params) <= alignof(std::max_align_t) &&
                    alignof(Prepared) <= alignof(std::max_align_t) &&
                    alignof(State) <= alignof(std::max_align_t),
                "operator model: block alignment exceeds the arena guarantee");
  static_assert(schema_ids_unique(SCHEMA<Model>));
  static_assert(topology_wellformed(SCHEMA<Model>));
  static_assert(defaults_in_range(SCHEMA<Model>),
                "operator model: parameter default outside declared range");
  static_assert(gates_wellformed(SCHEMA<Model>),
                "operator model: a field's topology gate names no enum8 of "
                "this schema, or selects every value or none");
  static_assert(
      Pullback::Detail::approximation_metadata_wellformed(
          Detail::model_approximate<Model>(), Detail::model_oracle<Model>(),
          Detail::model_metric_count<Model>(),
          Detail::model_non_floating_fields_exact<Model>(),
          Detail::model_final_framebuffer_metric<Model>()),
      "operator model: malformed approximation metadata — an approximate "
      "operator declares an oracle, exact non-floating fields, and metrics "
      "including a final framebuffer bound; an exact one declares none");
  using Adapter = Detail::ErasedAdapter<Model>;
  if constexpr (requires { Model::FRAGMENTS; }) {
    static_assert(!Detail::TemporalState<State, Params>,
                  "a fragment cache requires a clockless source state");
    static_assert(std::derived_from<typename Model::Output, FieldSample>);
  }
  return OperatorDescriptor{
      .operator_id = Model::ID,
      .display_name = Model::NAME,
      .input = carrier_id_of<typename Model::Input>(),
      .output = carrier_id_of<typename Model::Output>(),
      .schema = SCHEMA<Model>.data(),
      .schema_count = static_cast<uint16_t>(SCHEMA<Model>.size()),
      .runtime =
          OperatorRuntime{
              .param = {sizeof(Params), alignof(Params)},
              .prepared = {sizeof(Prepared), alignof(Prepared)},
              .state = {sizeof(State), alignof(State)},
              .construct_params = &Adapter::construct_params,
              .init = &Adapter::init,
              .migrate = &Adapter::migrate,
              .destroy = &Adapter::destroy,
              .advance = &Adapter::advance,
              .prepare = &Adapter::prepare,
              .run = &Adapter::run,
              .param_address = &Adapter::param_address,
              .validate = &Adapter::validate,
              .capture_state = &Adapter::capture_state,
              .restore_state = &Adapter::restore_state,
              .plane_bound = Detail::model_plane_bound<Model>(),
              .sample_params = &Adapter::sample_params,
              .sample_state = Detail::model_sample_state<Model>(),
              .prepare_interval = Detail::model_prepare_interval<Model>(),
              .interval = Detail::model_interval_layout<Model>(),
              .modulation_key = Detail::model_modulation_key<Model>(),
              .temporal_hold_field = Detail::model_temporal_hold_field<Model>(),
              .history_continuous = Detail::model_history_continuous<Model>(),
              .set_enum_blend = Detail::model_set_enum_blend<Model>(),
              .fold_strength = &Adapter::fold_strength,
              .translation_lattice = Detail::model_translation_lattice<Model>(),
              .requires_edge_distance =
                  Detail::model_requires_edge_distance<Model>(),
              .edge_distance_available =
                  Detail::model_edge_distance_available<Model>(),
              .sample_source = Detail::model_sample_source<Model>(),
              .finish_source = Detail::model_finish_source<Model>(),
              .blend_source_fields = Detail::model_blend_source_fields<Model>(),
              .prepare_reads_lattice =
                  Detail::model_prepare_reads_lattice<Model>(),
              .fragments = Detail::model_fragments<Model>(),
              .material = Detail::model_material<Model>(),
              .fragment_requirement =
                  Detail::model_fragment_requirement<Model>(),
          },
      .approximate = Detail::model_approximate<Model>(),
      .oracle = Detail::model_oracle<Model>(),
      .metrics = Detail::model_metrics<Model>(),
      .metric_count = Detail::model_metric_count<Model>(),
      .edge_distance_available =
          [] {
            if constexpr (requires { Model::EDGE_DISTANCE_AVAILABLE; })
              return Model::EDGE_DISTANCE_AVAILABLE;
            else
              return false;
          }(),
      .fragment_input = ::Pullback::Detail::fragment_input<Model>(),
      .fragment_output = ::Pullback::Detail::fragment_output<Model>(),
  };
}

} // namespace Interp

} // namespace Pullback

#endif // HS_ENABLE_CHAIN_INTERPRETER
