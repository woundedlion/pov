/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file lifecycle.h
 * @brief Shader chain lifetime probes and operator tables. */

#include "tests/shader_chain_fixture.h"

namespace hs_test::shader_chain_tests {

/// Lifecycle counts and migration fault injection.
struct CountLifecycle {
  /// Fresh initializations.
  static inline int inits = 0;
  /// Attempted migrations, including refusals.
  static inline int migrates = 0;
  /// Destructions of initialized or migrated states.
  static inline int destroys = 0;
  /// Destructions before a state became live.
  static inline int uncommitted_destroys = 0;
  /// Whether to refuse migrations.
  static inline bool fail_migrate = false;
  /// Clears the counters and disables failures.
  static void reset() {
    inits = 0;
    migrates = 0;
    destroys = 0;
    uncommitted_destroys = 0;
    fail_migrate = false;
  }
};

/// Parameter block for lifecycle probes.
struct CountParams {
  /// Unit-range test parameter.
  float gain = 0.5f;
  /// Schema for the probe gain.
  static constexpr auto FIELDS = std::array{
      PB::Field<CountParams>{"gain", &CountParams::gain, "Gain", 0.0f, 1.0f,
                             PB::FieldCurve::LERP},
  };
};

/// Noncopyable state that tracks initialization and migration.
struct CountingState {
  /// Advances since initialization, retained on migration.
  float accumulator = 0.0f;
  /// Whether initialization or migration succeeded.
  bool live = false;
  CountingState() = default;
  CountingState(const CountingState &) = delete;
  CountingState &operator=(const CountingState &) = delete;
  /// Counts the destruction according to the state's lifetime.
  ~CountingState() {
    if (live)
      ++CountLifecycle::destroys;
    else
      ++CountLifecycle::uncommitted_destroys;
  }
};

/// @brief Pass-through operator with observable state transitions.
/// @tparam Tag Selects the operator identity.
template <int Tag> struct CountModel {
  /// Identity used for migration matching.
  static constexpr const char *ID =
      Tag == 0 ? "test.count-a.v2" : "test.count-b.v2";
  /// Operator display name.
  static constexpr const char *NAME = "Count";
  /// Incoming sphere sample.
  using Input = PB::SphereSample;
  /// Unmodified sphere sample.
  using Output = PB::SphereSample;
  /// Gain parameter block.
  using Params = CountParams;
  /// Persistent advance counter.
  using State = CountingState;
  /// Empty per-frame data.
  struct Prepared {};

  /// @param state Fresh state to mark live and count.
  static void init(State &state, In::InstanceId) {
    state.live = true;
    ++CountLifecycle::inits;
  }
  /// @param dst Candidate state.
  /// @param src Live state supplying the advance count.
  /// @return Failure when injected, otherwise success.
  static In::Status migrate(State &dst, const State &src, In::InstanceId) {
    ++CountLifecycle::migrates;
    if (CountLifecycle::fail_migrate)
      return In::Status::FAILED;
    dst.accumulator = src.accumulator;
    dst.live = true;
    return In::Status::OK;
  }
  /// @param state State whose advance count increases by one.
  static void advance(State &state, const Params &) {
    state.accumulator += 1.0f;
  }
  /// @return Empty per-frame data.
  static Prepared prepare(const In::FrameContext &, const Params &,
                          const State &) {
    return {};
  }
  /// @param input Incoming sphere sample.
  /// @return Unchanged input.
  static PB::SphereSample run(const PB::SphereSample &input,
                              const In::FrameContext &, const Params &,
                              const Prepared &) {
    return input;
  }
};

/** @brief Addresses of every constructed LifetimeState, and the runs that
    read a state no longer in the set. */
struct LifetimeRegistry {
  /// Addresses of constructed states awaiting destruction.
  static inline std::vector<const void *> live;
  /// Runs with an expired state address.
  static inline int dead_reads = 0;
  /// Clears tracked addresses and expired reads.
  static void reset() {
    live.clear();
    dead_reads = 0;
  }
  /// @param state Borrowed address.
  /// @return Whether the address is currently registered.
  static bool alive(const void *state) {
    for (const void *entry : live)
      if (entry == state)
        return true;
    return false;
  }
  /// @param state Address leaving the live set.
  static void remove(const void *state) {
    for (size_t index = 0; index < live.size(); ++index)
      if (live[index] == state) {
        live.erase(live.begin() + static_cast<std::ptrdiff_t>(index));
        return;
      }
  }
};

/** @brief Temporal state that registers its own lifetime. */
struct LifetimeState {
  /// Clock value interpolated between frames.
  float phase = 0.0f;
  /// Registers a new clock.
  LifetimeState() { LifetimeRegistry::live.push_back(this); }
  /// @param other Clock to copy into a separately registered state.
  LifetimeState(const LifetimeState &other) : phase(other.phase) {
    LifetimeRegistry::live.push_back(this);
  }
  LifetimeState &operator=(const LifetimeState &) = default;
  /// Unregisters this clock.
  ~LifetimeState() { LifetimeRegistry::remove(this); }
};

/** @brief LifetimeState's clock between two endpoints. */
struct LifetimeInterval {
  /// Initial phase.
  float from;
  /// Final phase.
  float to;
};

/// @param from Initial clock.
/// @param to Final clock.
/// @return Phase endpoints for interpolation.
inline LifetimeInterval temporal_interval(const LifetimeState &from,
                                          const LifetimeState &to) {
  return {from.phase, to.phase};
}

/// @tparam Params Operator parameter type.
/// @param out Clock receiving the interpolated phase.
/// @param interval Phase endpoints.
/// @param fraction Position between endpoints.
template <typename Params>
void temporal_sample(LifetimeState &out, const LifetimeInterval &interval,
                     const Params &, float fraction) {
  out.phase = interval.from + (interval.to - interval.from) * fraction;
}

/** @brief Pass-through operator whose prepared block borrows its state and
    whose run counts reads of a destroyed state. */
struct LifetimeModel {
  /// Operator identity for the lifetime probe.
  static constexpr const char *ID = "test.lifetime.v2";
  /// Operator display name.
  static constexpr const char *NAME = "Lifetime";
  /// Incoming sphere sample.
  using Input = PB::SphereSample;
  /// Unmodified sphere sample.
  using Output = PB::SphereSample;
  /// Gain parameter block.
  using Params = CountParams;
  /// Registered clock state.
  using State = LifetimeState;
  /// Borrowed clock for evaluation.
  struct Prepared {
    /// Address checked at evaluation time.
    const LifetimeState *state;
  };

  /// Keeps the initial clock phase.
  static void init(State &, In::InstanceId) {}
  /// @param dst Registered destination clock.
  /// @param src Clock supplying the phase.
  /// @return Successful migration.
  static In::Status migrate(State &dst, const State &src, In::InstanceId) {
    dst.phase = src.phase;
    return In::Status::OK;
  }
  /// @param state Clock to advance by one quarter.
  static void advance(State &state, const Params &) { state.phase += 0.25f; }
  /// @param state Clock that must outlive evaluation.
  /// @return A borrow of the registered clock.
  static Prepared prepare(const In::FrameContext &, const Params &,
                          const State &state) {
    return {&state};
  }
  /// @brief Counts reads through expired clock addresses.
  /// @param input Incoming sphere sample.
  /// @param prepared Borrowed clock.
  /// @return Unchanged input.
  static PB::SphereSample run(const PB::SphereSample &input,
                              const In::FrameContext &, const Params &,
                              const Prepared &prepared) {
    if (!LifetimeRegistry::alive(prepared.state))
      ++LifetimeRegistry::dead_reads;
    return input;
  }
};

/// Negative fixture with a gain default above the schema maximum.
inline constexpr auto OUT_OF_RANGE_DEFAULT_SCHEMA = [] {
  auto schema = In::SCHEMA<CountModel<0>>;
  schema[0].def = 1.5f;
  return schema;
}();
static_assert(In::defaults_in_range(In::SCHEMA<CountModel<0>>));
static_assert(!In::defaults_in_range(OUT_OF_RANGE_DEFAULT_SCHEMA));

/// @param operator_id Registered operator identifier.
/// @return Matching built-in descriptor.
consteval In::OperatorDescriptor table_entry(std::string_view operator_id) {
  for (const In::OperatorDescriptor &op : In::OPERATOR_TABLE)
    if (operator_id == op.operator_id)
      return op;
  throw "unknown operator id";
}

/// @tparam N Number of synthetic fields.
/// @return Repeated fields for parameter budget tests.
template <size_t N>
constexpr std::array<In::ParamFieldInfo, N> filler_schema() {
  std::array<In::ParamFieldInfo, N> out{};
  for (auto &field : out)
    field = In::ParamFieldInfo{
        "fat", nullptr, 0.0f, 1.0f,    0.0f,    PB::FieldCurve::LERP,
        false, 0,       0,    nullptr, nullptr, 0};
  return out;
}

/// Schema exceeding the entire chain's field budget.
inline constexpr auto FAT_SCHEMA = filler_schema<In::MAX_CHAIN_PARAMS + 1>();
/** With the default chain's project/sample/colorize tail, exactly
    MAX_CHAIN_PARAMS fields. */
inline constexpr auto EXACT_FIT_SCHEMA =
    filler_schema<In::MAX_CHAIN_PARAMS -
                  table_entry("project.stereographic.v2").schema_count -
                  table_entry("sample.grid.v4").schema_count -
                  table_entry("colorize.generated-palette.v4").schema_count>();

/// @param operator_id Synthetic operator identifier.
/// @param schema Fields to count toward the parameter limit.
/// @return Descriptor for compilation only.
inline constexpr In::OperatorDescriptor
make_filler_descriptor(const char *operator_id,
                       std::span<const In::ParamFieldInfo> schema) {
  In::OperatorDescriptor descriptor =
      In::make_operator_descriptor<CountModel<0>>();
  descriptor.operator_id = operator_id;
  descriptor.schema = schema.data();
  descriptor.schema_count = static_cast<uint16_t>(schema.size());
  return descriptor;
}

/// @return Color chain operators and the lifetime probe.
inline std::span<const In::OperatorDescriptor> lifetime_table() {
  static constexpr std::array<In::OperatorDescriptor, 4> TABLE{
      table_entry("project.stereographic.v2"),
      table_entry("sample.grid.v4"),
      table_entry("colorize.generated-palette.v4"),
      In::make_operator_descriptor<LifetimeModel>(),
  };
  return TABLE;
}

/// @return Default operators plus migration and parameter budget probes.
inline std::span<const In::OperatorDescriptor> extended_table() {
  static constexpr std::array<In::OperatorDescriptor, 8> TABLE{
      table_entry("sphere.rotate.v2"),
      table_entry("project.stereographic.v2"),
      table_entry("sample.grid.v4"),
      table_entry("colorize.generated-palette.v4"),
      In::make_operator_descriptor<CountModel<0>>(),
      In::make_operator_descriptor<CountModel<1>>(),
      make_filler_descriptor("test.fat.v2", FAT_SCHEMA),
      make_filler_descriptor("test.exact-fit.v2", EXACT_FIT_SCHEMA),
  };
  return TABLE;
}

} // namespace hs_test::shader_chain_tests
