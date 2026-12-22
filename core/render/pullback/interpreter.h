/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/build_features.h"

#if HS_ENABLE_CHAIN_INTERPRETER

#include <bit>
#include <limits>

#include <cstring>
#include <new>

#include "core/engine/concepts.h"
#include "core/math/easing.h"
#include "core/render/pullback/operators/table.h"

/**
 * @file interpreter.h
 * @brief ChainProgram: the transactional two-arena stage-program interpreter.
 */

namespace Pullback {

namespace Interp {

/** Most entries one chain may hold; longer requests refuse `TOO_LONG`. */
inline constexpr size_t MAX_CHAIN_OPS = 32;
/** Longest instance id, in bytes, excluding the NUL. */
inline constexpr size_t MAX_INSTANCE_ID = 48;
/** Exported capacity of each interpreter arena. */
inline constexpr size_t CHAIN_ARENA_BYTES = 96 * 1024;
/** Most schema fields across a whole chain; more refuse `PARAM_OVERFLOW`. */
inline constexpr size_t MAX_CHAIN_PARAMS = 224;
/** Fixed per-entry arena cost beyond the cataloged blocks: the instance-id
    copy reservation. */
inline constexpr size_t PER_OP_OVERHEAD_BYTES = MAX_INSTANCE_ID + 1;
/** Longest schema field id, in bytes, excluding the NUL. */
inline constexpr size_t MAX_FIELD_ID = 31;
/** Fixed arena reservation per schema field for its registered
    "{instance}.{field-id}" parameter name: worst-case instance id, the dot,
    worst-case field id, and the NUL. */
inline constexpr size_t PER_PARAM_NAME_BYTES =
    MAX_INSTANCE_ID + 1 + MAX_FIELD_ID + 1;

/** @brief Checks whether a chain operator can blend source endpoints.
 * @param op Registered operator descriptor.
 * @return True when the operator can sample or blend its endpoints. */
inline constexpr bool supports_source_morph(const OperatorDescriptor &op) {
  return op.runtime.sample_source || op.runtime.blend_source_fields;
}

/** @brief Refusal of a source and the material that reads its fragments.
 * @param source Producer descriptor.
 * @param source_params Producer parameter block.
 * @param material Reader descriptor.
 * @param material_params Reader parameter block.
 * @return Warning, or null when the producer supplies the read. */
inline const char *pairing_refusal(const OperatorDescriptor &source,
                                   const void *source_params,
                                   const OperatorDescriptor &material,
                                   const void *material_params) {
  const auto required =
      material.runtime.fragment_requirement
          ? material.runtime.fragment_requirement(material_params)
          : material.fragment_input;
  return fragment_refusal(source.runtime.fragments->supplied(source_params),
                          required);
}

namespace Detail {

/** @brief Size and alignment of a slot that holds any carrier of @p List.
    @tparam List `Pullback::Detail::TypeList` of carrier types. */
template <typename List> struct SlotTraits;
/** @brief Slot traits over a carrier pack.
    @tparam Carriers Carrier types; each must be trivially destructible. */
template <typename... Carriers>
struct SlotTraits<Pullback::Detail::TypeList<Carriers...>> {
  static_assert((std::is_trivially_destructible_v<Carriers> && ...),
                "chain interpreter: every canonical carrier must be trivially "
                "destructible");
  static constexpr size_t SIZE =
      std::max({sizeof(Carriers)...}); ///< Largest carrier size, in bytes.
  static constexpr size_t ALIGN =
      std::max({alignof(Carriers)...}); ///< Strictest carrier alignment.
};

} // namespace Detail

/** @brief Ping-pong slot ABI, derived from the closed carrier set. */
inline constexpr size_t SLOT_SIZE = Detail::SlotTraits<CarrierList>::SIZE;
/** @brief Ping-pong slot alignment, the strictest carrier alignment. */
inline constexpr size_t SLOT_ALIGN = Detail::SlotTraits<CarrierList>::ALIGN;

/** @brief Outcome of a chain compile; every value but `OK` is a refusal. */
enum class ChainStatus : uint8_t {
  OK,                 ///< Compiled and committed.
  NOT_CHAIN_EFFECT,   ///< The loaded effect has no chain program.
  MALFORMED_PAYLOAD,  ///< The wire payload or its parameter values are invalid.
  EMPTY,              ///< The chain has no entries.
  TOO_LONG,           ///< More than `MAX_CHAIN_OPS` entries.
  UNKNOWN_OPERATOR,   ///< An operator id is not in the operator table.
  DUPLICATE_INSTANCE, ///< An instance id repeats.
  MALFORMED_INSTANCE, ///< An instance id fails `instance_id_wellformed`.
  ENTRY_FAMILY,       ///< The first entry does not take the sphere carrier.
  EXIT_FAMILY,        ///< The last entry does not produce the colour carrier.
  CARRIER_MISMATCH,   ///< An input differs from the previous output.
  FRAGMENT_MISMATCH,  ///< The previous entry cannot supply the required hit.
  ARENA_OVERFLOW,     ///< The program does not fit one arena.
  PARAM_OVERFLOW,     ///< More than `MAX_CHAIN_PARAMS` schema fields.
  MIGRATE_FAILED      ///< A surviving instance's state failed to migrate.
};

/** @brief Wire spelling of @p status.
 *  @param status Chain status.
 *  @return The enumerator name. */
inline const char *chain_status_name(ChainStatus status) {
  switch (status) {
  case ChainStatus::OK:
    return "OK";
  case ChainStatus::NOT_CHAIN_EFFECT:
    return "NOT_CHAIN_EFFECT";
  case ChainStatus::MALFORMED_PAYLOAD:
    return "MALFORMED_PAYLOAD";
  case ChainStatus::EMPTY:
    return "EMPTY";
  case ChainStatus::TOO_LONG:
    return "TOO_LONG";
  case ChainStatus::UNKNOWN_OPERATOR:
    return "UNKNOWN_OPERATOR";
  case ChainStatus::DUPLICATE_INSTANCE:
    return "DUPLICATE_INSTANCE";
  case ChainStatus::MALFORMED_INSTANCE:
    return "MALFORMED_INSTANCE";
  case ChainStatus::ENTRY_FAMILY:
    return "ENTRY_FAMILY";
  case ChainStatus::EXIT_FAMILY:
    return "EXIT_FAMILY";
  case ChainStatus::CARRIER_MISMATCH:
    return "CARRIER_MISMATCH";
  case ChainStatus::FRAGMENT_MISMATCH:
    return "FRAGMENT_MISMATCH";
  case ChainStatus::ARENA_OVERFLOW:
    return "ARENA_OVERFLOW";
  case ChainStatus::PARAM_OVERFLOW:
    return "PARAM_OVERFLOW";
  case ChainStatus::MIGRATE_FAILED:
    return "MIGRATE_FAILED";
  }
  return "UNKNOWN";
}

/** @brief Structured refusal: the code plus the offending entry index
    (-1 refuses the chain as a whole). */
struct ChainRefusal {
  ChainStatus code;    ///< Refusal reason, or `OK`.
  int16_t entry_index; ///< Offending entry, or -1 for the whole chain.
};

/** Every shipped schema field id must fit the fixed name reservation.
 *  @return True when no id exceeds `MAX_FIELD_ID`. */
consteval bool operator_schema_ids_fit_names() {
  for (const OperatorDescriptor &op : OPERATOR_TABLE)
    for (uint16_t index = 0; index < op.schema_count; ++index)
      if (std::string_view(op.schema[index].id).size() > MAX_FIELD_ID)
        return false;
  return true;
}
static_assert(operator_schema_ids_fit_names(),
              "chain operator table: a schema field id exceeds MAX_FIELD_ID");

/** @brief One wire chain entry; the views are caller-owned and only read
    during compile(). */
struct ChainEntryRequest {
  std::string_view instance_id; ///< Kebab-case id, unique within the chain.
  std::string_view operator_id; ///< Operator table id to resolve.
};

/** @brief Preview position in an authored source morph. */
struct SourceMorphTime {
  uint32_t evaluation;                 ///< Frame index within the edge.
  uint32_t duration;                   ///< Frames in the edge.
  EasingFn easing = math::ease_linear; ///< Curve sampled at each column time.
  bool snap; ///< Samples the requested frame without an interval.
};

/** @brief Whether @p id matches [a-z][a-z0-9]*(-[a-z0-9]+)* within the length
    cap: one kebab segment, no dots.
    @param id Candidate instance id.
    @return True when well-formed. */
inline bool instance_id_wellformed(std::string_view id) {
  if (id.empty() || id.size() > MAX_INSTANCE_ID)
    return false;
  if (id.front() < 'a' || id.front() > 'z')
    return false;
  bool previous_dash = false;
  for (size_t index = 1; index < id.size(); ++index) {
    const char c = id[index];
    if (c == '-') {
      if (previous_dash)
        return false;
      previous_dash = true;
      continue;
    }
    if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')))
      return false;
    previous_dash = false;
  }
  return !previous_dash;
}

/**
 * @brief An arena-backed chain program: transactional compile into the
 *        inactive arena, per-frame advance/prepare, ping-pong evaluate.
 * @details Storage is two caller-owned program blocks, plus two temporal blocks
 * when column-time sampling is bound; all are bound once. Steady-state
 * recompiles never allocate. Compilation is transactional: any refusal leaves
 * the previous program and all live instance state untouched, tearing down
 * only the candidate.
 */
class ChainProgram {
public:
  ChainProgram() = default;
  ~ChainProgram() { clear(); }
  ChainProgram(const ChainProgram &) = delete;
  ChainProgram &operator=(const ChainProgram &) = delete;

  /** @brief One compiled entry; offsets index the owning side's block. */
  struct ChainOp {
    const OperatorDescriptor *op; ///< Resolved operator table entry.
    const char *instance;         /**< Copy in the owning arena. */
    /** `instance_hash` of the instance and operator ids; seeds instance
        resources. */
    uint32_t stable_hash;
    uint32_t param_offset;    ///< Byte offset of the param block.
    uint32_t prepared_offset; ///< Byte offset of the prepared block.
    uint32_t state_offset;    ///< Byte offset of the instance state.
    uint32_t
        name_offset;    /**< "{instance}.{field-id}" slots, PER_PARAM_NAME_BYTES
                               apart, one per schema field. */
    uint8_t stride = 1; ///< Entries consumed in one evaluation.
    decltype(OperatorRuntime::run) evaluate =
        nullptr; ///< Bound scalar or paired kernel.
  };

  /** @brief Whether @p op maps a plane carrier to a plane carrier.
   *  @param op Chain entry.
   *  @return True for a planar warp. */
  static bool plane_endomorphism(const ChainOp &op) {
    return op.op->input == CarrierId::PLANE &&
           op.op->output == CarrierId::PLANE;
  }

  /**
   * @brief The entry whose lattice entry @p index reads: the first entry after
   *        it that is not a plane endomorphism.
   * @param ops Entries in chain order.
   * @param index Reading entry.
   * @return That entry's index, or `ops.size()` when the chain ends first.
   */
  static size_t lattice_source(std::span<const ChainOp> ops, size_t index) {
    size_t source = index + 1;
    while (source < ops.size() && plane_endomorphism(ops[source]))
      ++source;
    return source;
  }

  /**
   * @brief The first entry that prepares from entry @p source's lattice.
   * @param ops Entries in chain order.
   * @param source Entry whose lattice is read.
   * @return That entry's index, or @p source when no entry reads a lattice it
   *         reports.
   */
  static size_t first_lattice_reader(std::span<const ChainOp> ops,
                                     size_t source) {
    if (source >= ops.size() ||
        ops[source].op->runtime.translation_lattice == nullptr)
      return source;
    size_t first = source;
    for (size_t index = source; index > 0; --index) {
      if (ops[index - 1].op->runtime.prepare_reads_lattice)
        first = index - 1;
      if (!plane_endomorphism(ops[index - 1]))
        break;
    }
    return first;
  }

  /**
   * @brief The TranslationLattice entry @p index reads from its
   *        `lattice_source`.
   * @param ops Entries in chain order.
   * @param index Reading entry.
   * @param params_of Maps an entry index to the param block to read.
   * @return That lattice, or the zero basis when the source reports none.
   */
  template <typename ParamsOf>
  static TranslationLattice downstream_lattice(std::span<const ChainOp> ops,
                                               size_t index,
                                               ParamsOf &&params_of) {
    const size_t source = lattice_source(ops, index);
    if (source >= ops.size())
      return {};
    const auto lattice = ops[source].op->runtime.translation_lattice;
    if (lattice == nullptr)
      return {};
    return lattice(static_cast<const uint8_t *>(params_of(source)));
  }

  /**
   * @brief Binds the two program arenas and the operator table.
   * @param block_a First arena block, at least @p block_capacity bytes.
   * @param block_b Second arena block, same size.
   * @param block_capacity One arena's capacity; the budget compile() checks.
   * @param operator_table Resolution table; defaults to OPERATOR_TABLE.
   * @details Blocks must be disjoint, max_align-aligned and outlive the program. Bind
   * once, before the first compile(). No table entry may decrease carrier
   * family rank.
   */
  void bind_storage(uint8_t *block_a, uint8_t *block_b,
                    size_t block_capacity = CHAIN_ARENA_BYTES,
                    std::span<const OperatorDescriptor> operator_table =
                        std::span<const OperatorDescriptor>(OPERATOR_TABLE)) {
    HS_CHECK(block_a != nullptr && block_b != nullptr,
             "ChainProgram::bind_storage: null block");
    HS_CHECK(reinterpret_cast<uintptr_t>(block_a) % alignof(std::max_align_t) ==
                 0,
             "ChainProgram::bind_storage: block_a misaligned");
    HS_CHECK(reinterpret_cast<uintptr_t>(block_b) % alignof(std::max_align_t) ==
                 0,
             "ChainProgram::bind_storage: block_b misaligned");
    HS_CHECK(blocks[0] == nullptr, "ChainProgram::bind_storage: rebinding");
    HS_CHECK(block_capacity < std::numeric_limits<uint32_t>::max(),
             "ChainProgram::bind_storage: capacity exceeds offset range");
    const uintptr_t a = reinterpret_cast<uintptr_t>(block_a);
    const uintptr_t b = reinterpret_cast<uintptr_t>(block_b);
    HS_CHECK(a < b ? b - a >= block_capacity : a - b >= block_capacity,
             "ChainProgram::bind_storage: overlapping blocks");
    for (const OperatorDescriptor &entry : operator_table) {
      HS_CHECK(entry.input <= entry.output,
               "ChainProgram::bind_storage: operator family rank decreases");
      for (BlockLayout layout : {entry.runtime.param, entry.runtime.prepared,
                                 entry.runtime.state, entry.runtime.interval}) {
        HS_CHECK(layout.align != 0 &&
                     (layout.align & (layout.align - 1)) == 0 &&
                     layout.align <= alignof(std::max_align_t),
                 "ChainProgram::bind_storage: invalid block alignment");
        HS_CHECK(layout.size > 0 && layout.size % layout.align == 0,
                 "ChainProgram::bind_storage: invalid block size");
      }
      if (supports_source_morph(entry))
        HS_CHECK(
            entry.runtime.param.size <= SOURCE_PARAM_BYTES &&
                entry.runtime.prepared.size <= SOURCE_PREPARED_BYTES,
            "ChainProgram::bind_storage: source morph blocks exceed storage");
      if (entry.runtime.prepare_reads_lattice)
        HS_CHECK(entry.runtime.prepared.size <= LATTICE_PREPARED_BYTES,
                 "ChainProgram::bind_storage: lattice reader prepared block "
                 "exceeds storage");
      for (uint16_t field = 0; field < entry.schema_count; ++field)
        HS_CHECK(std::string_view(entry.schema[field].id).size() <=
                     MAX_FIELD_ID,
                 "ChainProgram::bind_storage: schema field id exceeds "
                 "MAX_FIELD_ID");
    }
    blocks[0] = block_a;
    blocks[1] = block_b;
    capacity = block_capacity;
    table = operator_table;
  }

  /**
   * @brief Binds the two blocks column-time sampling uses.
   * @param history_block Previous endpoint's param and state blocks, at the
   *        committed program's offsets; clock intervals occupy
   *        history + prepared_offset.
   * @param column_block One column's param and state blocks, the retained
   *        endpoint's prepared blocks and any paired source's fragment
   *        cache, at the same offsets.
   * @details Both blocks are max_align-aligned, disjoint from one another and
   * the program blocks, and at least one arena's capacity. Bind once after
   * bind_storage(), before or after compile().
   */
  void bind_temporal_storage(std::span<uint8_t> history_block,
                             std::span<uint8_t> column_block) {
    HS_CHECK(blocks[0] != nullptr,
             "ChainProgram::bind_temporal_storage before bind_storage");
    HS_CHECK(history_block.data() != nullptr && column_block.data() != nullptr,
             "ChainProgram::bind_temporal_storage: null block");
    HS_CHECK(reinterpret_cast<uintptr_t>(history_block.data()) %
                         alignof(std::max_align_t) ==
                     0 &&
                 reinterpret_cast<uintptr_t>(column_block.data()) %
                         alignof(std::max_align_t) ==
                     0,
             "ChainProgram::bind_temporal_storage: misaligned block");
    HS_CHECK(history == nullptr,
             "ChainProgram::bind_temporal_storage: rebinding");
    HS_CHECK(history_block.size() >= capacity &&
                 column_block.size() >= capacity,
             "ChainProgram::bind_temporal_storage: short block");
    const auto disjoint = [](std::span<uint8_t> a, std::span<uint8_t> b) {
      if (a.empty() || b.empty())
        return true;
      const auto a_value = reinterpret_cast<uintptr_t>(a.data());
      const auto b_value = reinterpret_cast<uintptr_t>(b.data());
      return a_value < b_value ? b_value - a_value >= a.size()
                               : a_value - b_value >= b.size();
    };
    HS_CHECK(
        disjoint(history_block, column_block),
        "ChainProgram::bind_temporal_storage: overlapping temporal blocks");
    for (uint8_t *block : blocks) {
      const std::span<uint8_t> active_block(block, capacity);
      HS_CHECK(
          disjoint(history_block, active_block) &&
              disjoint(column_block, active_block),
          "ChainProgram::bind_temporal_storage: overlapping program block");
    }
    history = history_block.data();
    column = column_block.data();
    if (!has_program)
      return;
    Side &side = sides[active];
    for (size_t index = 0; index < side.count; ++index) {
      const ChainOp &op = side.ops[index];
      if (op.stride == 2) {
        side.fragment_cache = column + op.state_offset;
        side.column_cache = true;
        op.op->runtime.fragments->init(side.fragment_cache, true);
      }
    }
  }

  /**
   * @brief Retains the committed program's params and state as the previous
   *        endpoint; once per frame, after rendering.
   */
  void capture_history() {
    HS_CHECK(history != nullptr,
             "ChainProgram::capture_history without temporal storage");
    HS_CHECK(has_program, "ChainProgram::capture_history without a program");
    clear_history();
    const Side &side = sides[active];
    for (size_t index = 0; index < side.count; ++index) {
      const ChainOp &op = side.ops[index];
      std::memcpy(history + op.param_offset,
                  const_block_ptr(active, op.param_offset),
                  op.op->runtime.param.size);
      const Status migrated = op.op->runtime.migrate(
          history + op.state_offset, const_block_ptr(active, op.state_offset),
          InstanceId{op.instance, op.op->operator_id, op.stable_hash});
      HS_CHECK(migrated == Status::OK,
               "ChainProgram::capture_history: state clone failed");
    }
    history_live = true;
    previous_source_morph.index = source_morph.index;
    if (source_morph.index != MAX_CHAIN_OPS) {
      const size_t size = side.ops[source_morph.index].op->runtime.param.size;
      previous_source_morph.time = source_morph.time;
      std::memcpy(previous_source_morph.from.data(), source_morph.from.data(),
                  size);
      std::memcpy(previous_source_morph.to.data(), source_morph.to.data(),
                  size);
    }
  }

  /**
   * @brief Whether every column can sample between the retained endpoint and
   *        the committed program.
   * @return False without a retained endpoint, across a source-morph snap or
   *         seek, or when an operator's `history_continuous` hook rejects the
   *         endpoints.
   */
  bool history_continuous() const {
    if (!history_live || !source_morph_continuous())
      return false;
    const Side &side = sides[active];
    for (size_t index = 0; index < side.count; ++index) {
      const ChainOp &op = side.ops[index];
      const auto &runtime = op.op->runtime;
      if (runtime.history_continuous != nullptr &&
          !runtime.history_continuous(history + op.param_offset,
                                      const_block_ptr(active, op.param_offset)))
        return false;
    }
    return true;
  }

  /**
   * @brief Prepares one column from params and state sampled between the
   *        retained and current endpoints.
   * @param ctx Current frame context.
   * @param previous_ctx Retained frame context; prepares the color suffix's
   *        second endpoint.
   * @param fraction Column's frame fraction in [0, 1].
   * @details Requires history_continuous(). The suffix from the color
   * carrier, or from the first entry whose enum or snapping field differs
   * outside `temporal_hold_field`, is prepared once per endpoint; the current
   * endpoint's params for differing entries occupy the inactive program arena
   * until the next compile(). Differing fields are read on the first column
   * after advance(), prepare() or capture_history(). Both endpoints share the
   * sampled states. A paired source takes retained params at fraction 0
   * and current params otherwise.
   * Overwrites the prepared blocks; prepare() restores the current endpoint.
   * Sampled states stay live until the next prepare_column() or
   * clear_history().
   */
  void prepare_column(const FrameContext &ctx, const FrameContext &previous_ctx,
                      float fraction) {
    HS_CHECK(intervals_prepared || history_continuous(),
             "ChainProgram::prepare_column without continuous history");
    set_prepared_source_progress(fraction);
    const Side &side = sides[active];
    for (size_t index = 0; index < side.count; ++index) {
      const ChainOp &op = side.ops[index];
      const auto *current = const_block_ptr(active, op.param_offset);
      if (op.stride == 2)
        std::memcpy(column + op.param_offset,
                    fraction <= 0 ? history + op.param_offset : current,
                    op.op->runtime.param.size);
      else
        op.op->runtime.sample_params(column + op.param_offset,
                                     history + op.param_offset, current,
                                     fraction);
    }
    if (!intervals_prepared)
      plan_endpoint_suffix();
    write_current_column_params();
    const std::span<const ChainOp> ops(side.ops, side.count);
    const auto previous_params = [&](size_t index) {
      return column + side.ops[index].param_offset;
    };
    const auto current_params = [&](size_t index) {
      return column_current_params(index);
    };
    for (size_t index = 0; index < side.count; ++index) {
      const ChainOp &op = side.ops[index];
      const OperatorRuntime &runtime = op.op->runtime;
      uint8_t *params = column + op.param_offset;
      const void *state = const_block_ptr(active, op.state_offset);
      if (runtime.sample_state != nullptr) {
        if (!intervals_prepared)
          runtime.prepare_interval(history + op.prepared_offset,
                                   history + op.state_offset, state);
        if (column_states_live)
          runtime.destroy(column + op.state_offset);
        runtime.sample_state(column + op.state_offset, state, params, fraction,
                             history + op.prepared_offset);
        state = column + op.state_offset;
      }
      prepare_op(index, ctx, current_params(index), state,
                 static_cast<uint8_t *>(block_ptr(active, op.prepared_offset)),
                 downstream_lattice(ops, index, current_params));
      if (index < column_begin)
        continue;
      const TranslationLattice downstream =
          downstream_lattice(ops, index, previous_params);
      if (op.op->output != CarrierId::COLOR) {
        prepare_op(index, ctx, params, state, column + op.prepared_offset,
                   downstream, PREVIOUS_SUFFIX);
        continue;
      }
      FrameContext previous_color_ctx = previous_ctx;
      Modulation::Endpoint selected{};
      if (runtime.modulation_key != nullptr) {
        const auto key = runtime.modulation_key(state);
        const auto *current = Modulation::find_endpoint(ctx.modulations, key);
        const auto *previous =
            Modulation::find_endpoint(previous_ctx.modulations, key);
        if (!previous_ctx.modulation_morph(key) &&
            (current == nullptr || previous == nullptr ||
             !Modulation::same_topology(current->config, previous->config) ||
             Modulation::same_field(*current, *previous)))
          previous = current;
        selected = {key, previous};
        previous_color_ctx.modulations = std::span(&selected, 1);
      }
      runtime.prepare(previous_color_ctx, params, state,
                      column + op.prepared_offset, downstream);
    }
    column_states_live = true;
    intervals_prepared = true;
    needs_prepare = true;
  }

  /**
   * @brief Runs the chain over @p view with the column prepared by
   *        prepare_column().
   * @param view Unit view direction.
   * @param ctx Current frame context.
   * @param previous_ctx Retained frame context.
   * @param fraction Column's frame fraction in [0, 1].
   * @return The endpoint suffixes' deferred colors blended by @p fraction
   *         before one finalization.
   */
  Color4 evaluate_column(const math::Vector &view, const FrameContext &ctx,
                         const FrameContext &previous_ctx,
                         float fraction) const {
    alignas(SLOT_ALIGN) uint8_t slot_a[SLOT_SIZE];
    alignas(SLOT_ALIGN) uint8_t slot_b[SLOT_SIZE];
    alignas(SLOT_ALIGN) uint8_t prefix[SLOT_SIZE];
    void *in = slot_a;
    void *out = slot_b;
    ::new (in) SphereSample{view, 0.0f};
    const Side &side = sides[active];
    run_entries(0, column_begin, in, out, CURRENT_SUFFIX, [&](size_t index) {
      const ChainOp &op = side.ops[index];
      return EntryInputs{&ctx, column + op.param_offset,
                         const_block_ptr(active, op.prepared_offset)};
    });
    std::memcpy(prefix, in, SLOT_SIZE);
    const auto endpoint = [&](bool previous) {
      in = slot_a;
      out = slot_b;
      std::memcpy(in, prefix, SLOT_SIZE);
      if (previous)
        run_entries(column_begin, side.count, in, out, PREVIOUS_SUFFIX,
                    [&](size_t index) {
                      const ChainOp &op = side.ops[index];
                      return EntryInputs{op.op->output == CarrierId::COLOR
                                             ? &previous_ctx
                                             : &ctx,
                                         column + op.param_offset,
                                         column + op.prepared_offset};
                    });
      else
        run_entries(column_begin, side.count, in, out, CURRENT_SUFFIX,
                    [&](size_t index) {
                      const ChainOp &op = side.ops[index];
                      return EntryInputs{
                          &ctx, column_current_params(index),
                          const_block_ptr(active, op.prepared_offset)};
                    });
      return *std::launder(reinterpret_cast<const ColorSample *>(in));
    };
    if (fraction >= 1.0f)
      return finish_color_sample(endpoint(false));
    const ColorSample previous = endpoint(true);
    if (fraction <= 0.0f)
      return finish_color_sample(previous);
    return finish_color_sample(
        blend_color_samples(previous, endpoint(false), fraction));
  }

  /** @brief Drops the retained endpoint and the sampled column states; the
      next capture_history() primes it. */
  void clear_history() {
    intervals_prepared = false;
    if (history_live) {
      const Side &side = sides[active];
      for (size_t index = 0; index < side.count; ++index) {
        const ChainOp &op = side.ops[index];
        if (column_states_live && op.op->runtime.sample_state != nullptr)
          op.op->runtime.destroy(column + op.state_offset);
        op.op->runtime.destroy(history + op.state_offset);
      }
    }
    column_states_live = false;
    history_live = false;
    previous_source_morph.index = MAX_CHAIN_OPS;
  }

  /**
   * @brief Compiles a program shape transactionally.
   * @param request Ordered {instance_id, operator_id} entries.
   * @return {OK, -1} on commit; otherwise the refusal, with the previous
   *         program, its parameter blocks and all live instance state intact.
   * @details Checks, budgets, layout into the inactive arena and state
   * migration all precede the active-index flip; a failing migrate tears the
   * candidate down as a unit. Parameter blocks are
   * default-constructed; values re-apply through the value channel after
   * commit.
   */
  ChainRefusal compile(std::span<const ChainEntryRequest> request) {
    return compile(request, [](auto, auto *) { return true; });
  }

  /** @brief Validates and fills the inactive program before its atomic commit.
   *  @param request Ordered {instance_id, operator_id} entries.
   *  @param initialize Candidate entries and their arena base; false refuses.
   *  @param migrate_existing Preserve matching live states before initialization.
   *  @tparam Initializer Callable taking the candidate entries and arena base.
   *  @return {OK, -1} on commit, else the refusal.
   */
  template <typename Initializer>
  ChainRefusal compile(std::span<const ChainEntryRequest> request,
                       Initializer &&initialize, bool migrate_existing = true) {
    HS_CHECK(blocks[0] != nullptr, "ChainProgram::compile before bind_storage");
    if (request.empty())
      return {ChainStatus::EMPTY, -1};
    if (request.size() > MAX_CHAIN_OPS)
      return {ChainStatus::TOO_LONG, -1};
    const OperatorDescriptor *resolved[MAX_CHAIN_OPS];
    for (size_t index = 0; index < request.size(); ++index) {
      if (!instance_id_wellformed(request[index].instance_id))
        return {ChainStatus::MALFORMED_INSTANCE, static_cast<int16_t>(index)};
      for (size_t previous = 0; previous < index; ++previous)
        if (request[previous].instance_id == request[index].instance_id)
          return {ChainStatus::DUPLICATE_INSTANCE, static_cast<int16_t>(index)};
      resolved[index] = nullptr;
      for (const OperatorDescriptor &candidate : table)
        if (request[index].operator_id == candidate.operator_id) {
          resolved[index] = &candidate;
          break;
        }
      if (resolved[index] == nullptr)
        return {ChainStatus::UNKNOWN_OPERATOR, static_cast<int16_t>(index)};
    }
    for (size_t index = 0; index < request.size(); ++index) {
      const auto required = resolved[index]->fragment_input;
      if (required != FragmentConvention::NONE &&
          (index == 0 ||
           !supplies(resolved[index - 1]->fragment_output, required) ||
           !resolved[index - 1]->runtime.fragments ||
           !resolved[index]->runtime.material))
        return {ChainStatus::FRAGMENT_MISMATCH, static_cast<int16_t>(index)};
    }
    if (resolved[0]->input != CarrierId::SPHERE)
      return {ChainStatus::ENTRY_FAMILY, 0};
    if (resolved[request.size() - 1]->output != CarrierId::COLOR)
      return {ChainStatus::EXIT_FAMILY,
              static_cast<int16_t>(request.size() - 1)};
    for (size_t index = 1; index < request.size(); ++index)
      if (resolved[index]->input != resolved[index - 1]->output)
        return {ChainStatus::CARRIER_MISMATCH, static_cast<int16_t>(index)};

    size_t field_total = 0;
    for (size_t index = 0; index < request.size(); ++index)
      field_total += resolved[index]->schema_count;
    if (field_total > MAX_CHAIN_PARAMS)
      return {ChainStatus::PARAM_OVERFLOW, -1};
    if (plan_layout(resolved, request, nullptr) > capacity)
      return {ChainStatus::ARENA_OVERFLOW, -1};

    Side &candidate = sides[active ^ 1];
    candidate.count = 0;
    candidate.used_bytes = plan_layout(resolved, request, &candidate);

    const Side &current = sides[active];
    for (size_t index = 0; index < candidate.count; ++index) {
      ChainOp &op = candidate.ops[index];
      const InstanceId id{op.instance, op.op->operator_id, op.stable_hash};
      const ChainOp *survivor = nullptr;
      const ChainOp *replaced = nullptr;
      if (has_program && migrate_existing)
        for (size_t existing = 0; existing < current.count; ++existing) {
          const ChainOp &live = current.ops[existing];
          if (std::string_view(live.instance) != op.instance)
            continue;
          if (std::string_view(live.op->operator_id) == op.op->operator_id)
            survivor = &live;
          else
            replaced = &live;
          break;
        }
      if (survivor != nullptr) {
        const Status migrated = op.op->runtime.migrate(
            block_ptr(active ^ 1, op.state_offset),
            block_ptr(active, survivor->state_offset), id);
        if (migrated != Status::OK) {
          destroy_states(active ^ 1, index);
          candidate.count = 0;
          candidate.used_bytes = 0;
          return {ChainStatus::MIGRATE_FAILED, static_cast<int16_t>(index)};
        }
      } else {
        void *state = block_ptr(active ^ 1, op.state_offset);
        op.op->runtime.init(state, id);
        if (replaced != nullptr)
          migrate_planar_clock(op.op->operator_id, state,
                               replaced->op->operator_id,
                               const_block_ptr(active, replaced->state_offset));
      }
    }

    if (!initialize(std::span<const ChainOp>(candidate.ops, candidate.count),
                    blocks[active ^ 1])) {
      destroy_states(active ^ 1, candidate.count);
      candidate.count = 0;
      candidate.used_bytes = 0;
      return {ChainStatus::MALFORMED_PAYLOAD, -1};
    }

    for (size_t index = 0; index < candidate.count; ++index) {
      const auto &entry = candidate.ops[index];
      const auto *params = const_block_ptr(active ^ 1, entry.param_offset);
      if (entry.op->fragment_input != FragmentConvention::NONE &&
          entry.op->runtime.validate(params)) {
        destroy_states(active ^ 1, candidate.count);
        candidate.count = 0;
        candidate.used_bytes = 0;
        return {ChainStatus::MALFORMED_PAYLOAD, static_cast<int16_t>(index)};
      }
    }

    clear_history();
    Side &loser = sides[active];
    if (has_program)
      destroy_states(active, loser.count);
    loser.count = 0;
    loser.used_bytes = 0;
    active ^= 1;
    for (size_t index = 0; index < candidate.count; ++index) {
      const auto &entry = candidate.ops[index];
      if (entry.stride == 2)
        entry.op->runtime.fragments->init(candidate.fragment_cache,
                                          candidate.column_cache);
    }
    has_program = true;
    clear_source_morph();
    needs_prepare = true;
    return {ChainStatus::OK, -1};
  }

  /** @brief Steps every op's per-frame clocks; once per frame. */
  void advance() {
    advance([](size_t, const void *params) { return params; });
  }

  /** @brief Advances each clock using its active authored recipe.
   * @tparam Select Parameter selector callable.
   * @param select Selects parameters for the operator at each index. */
  template <typename Select> void advance(Select select) {
    needs_prepare = true;
    intervals_prepared = false;
    Side &side = sides[active];
    for (size_t index = 0; index < side.count; ++index) {
      ChainOp &op = side.ops[index];
      op.op->runtime.advance(
          block_ptr(active, op.state_offset),
          select(index, const_block_ptr(active, op.param_offset)));
    }
  }

  /** @brief Resolves every op's prepared block from @p ctx.
   *  @param ctx Frame context. */
  void prepare(const FrameContext &ctx) {
    intervals_prepared = false;
    column_endpoint_mask = 0;
    column_begin = 0;
    set_prepared_source_progress(1.0f);
    Side &side = sides[active];
    const std::span<const ChainOp> ops(side.ops, side.count);
    const auto current_params = [&](size_t index) {
      return const_block_ptr(active, side.ops[index].param_offset);
    };
    for (size_t index = 0; index < side.count; ++index) {
      ChainOp &op = side.ops[index];
      prepare_op(index, ctx, const_block_ptr(active, op.param_offset),
                 block_ptr(active, op.state_offset),
                 static_cast<uint8_t *>(block_ptr(active, op.prepared_offset)),
                 downstream_lattice(ops, index, current_params));
    }
    needs_prepare = false;
  }

  /**
   * @brief Traps an evaluate() that would run an uncommitted or unprepared
   *        program.
   */
  void check_ready() const {
    HS_CHECK(has_program, "ChainProgram::evaluate without a program");
    HS_CHECK(!needs_prepare, "ChainProgram::evaluate before prepare()");
  }

  /** @brief Seeds the entry carrier and runs the chain over @p view.
   *  @param view Unit view direction.
   *  @param ctx Frame context the program was prepared from.
   *  @return The shaded colour. */
  Color4 evaluate(const math::Vector &view, const FrameContext &ctx) const {
    alignas(SLOT_ALIGN) uint8_t slot_a[SLOT_SIZE];
    alignas(SLOT_ALIGN) uint8_t slot_b[SLOT_SIZE];
    void *in = slot_a;
    void *out = slot_b;
    ::new (in) SphereSample{view, 0.0f};
    const Side &side = sides[active];
    run_entries(0, side.count, in, out, CURRENT_SUFFIX, [&](size_t index) {
      const ChainOp &op = side.ops[index];
      return EntryInputs{&ctx, const_block_ptr(active, op.param_offset),
                         const_block_ptr(active, op.prepared_offset)};
    });
    return finish_color_sample(
        *std::launder(reinterpret_cast<const ColorSample *>(in)));
  }

  /** @brief Stores a source preview's endpoint parameters.
   * @param index Index of a morph-capable sample operator.
   * @param from Authored outgoing parameter block.
   * @param to Authored incoming parameter block.
   * @param time Evaluation frame and edge timing.
   * @details Duration must be positive and evaluation must lie within it. */
  void set_source_morph(size_t index, const void *from, const void *to,
                        SourceMorphTime time) {
    HS_CHECK(index < sides[active].count &&
                 supports_source_morph(*sides[active].ops[index].op) &&
                 sides[active].ops[index].stride == 1 && time.duration > 0 &&
                 time.evaluation <= time.duration && time.easing,
             "ChainProgram::set_source_morph: invalid source morph");
    intervals_prepared = false;
    needs_prepare = true;
    source_morph.index = index;
    source_morph.time = time;
    const auto &op = sides[active].ops[index];
    std::memcpy(source_morph.from.data(), from, op.op->runtime.param.size);
    std::memcpy(source_morph.to.data(), to, op.op->runtime.param.size);
    source_morph.distinct = !same_source_fields(op, from, to);
    const auto lattice = op.op->runtime.translation_lattice;
    const size_t first = first_lattice_reader(ops(), index);
    reader_begin = first < index ? first : MAX_CHAIN_OPS;
    const bool reader = reader_begin != MAX_CHAIN_OPS;
    const TranslationLattice from_lattice =
        reader ? lattice(from) : TranslationLattice{};
    const TranslationLattice to_lattice =
        reader ? lattice(to) : TranslationLattice{};
    lattice_morph =
        source_morph.distinct && op.op->runtime.sample_source &&
        (from_lattice.a != to_lattice.a || from_lattice.b != to_lattice.b);
  }

  /** @brief Clears the transient source preview.
   * @return Whether a source morph was active. */
  bool clear_source_morph() {
    source_prepared = false;
    reader_begin = MAX_CHAIN_OPS;
    lattice_morph = false;
    const bool was_active =
        std::exchange(source_morph.index, MAX_CHAIN_OPS) != MAX_CHAIN_OPS;
    if (was_active) {
      intervals_prepared = false;
      needs_prepare = has_program;
    }
    return was_active;
  }

  /** @brief The committed program's entries, in chain order.
   *  @return View of the active side's ops. */
  std::span<const ChainOp> ops() const {
    return {sides[active].ops, sides[active].count};
  }

  /** @brief Whether a program has been committed.
      @return False before the first successful compile and after clear(). */
  bool compiled() const { return has_program; }

  /** @brief Bytes the committed program occupies in its arena.
   *  @return The byte count. */
  size_t used_bytes() const { return sides[active].used_bytes; }

  /** @brief Mutable param block of entry @p index; the value channel's
      storage and the registration target.
      @param index Entry index in the committed program.
      @return The block in the active arena. */
  uint8_t *param_block(size_t index) {
    HS_CHECK(index < sides[active].count, "ChainProgram::param_block range");
    return static_cast<uint8_t *>(
        block_ptr(active, sides[active].ops[index].param_offset));
  }

  /** @brief Read-only param block of entry @p index.
      @param index Entry index in the committed program.
      @return The block in the active arena. */
  const uint8_t *param_block(size_t index) const {
    return const_cast<ChainProgram *>(this)->param_block(index);
  }

  /** @brief Registered parameter name "{instance}.{field-id}" of schema entry
      @p schema_index of entry @p index.
      @details Storage lives in the winning arena; the pointer dies at the next
      successful compile, so re-register after every commit.
      @param index Entry index in the committed program.
      @param schema_index Field index in the entry's operator schema.
      @return The NUL-terminated name. */
  const char *param_name(size_t index, uint16_t schema_index) const {
    HS_CHECK(index < sides[active].count, "ChainProgram::param_name range");
    const ChainOp &op = sides[active].ops[index];
    HS_CHECK(schema_index < op.op->schema_count,
             "ChainProgram::param_name schema range");
    return reinterpret_cast<const char *>(const_block_ptr(
        active, op.name_offset + schema_index * PER_PARAM_NAME_BYTES));
  }

  /** @brief Instance state of entry @p index (LUT bake inputs, inspection).
   *  @param index Entry index in the committed program.
   *  @return The state block in the active arena. */
  const void *state_block(size_t index) const {
    HS_CHECK(index < sides[active].count, "ChainProgram::state_block range");
    return const_block_ptr(active, sides[active].ops[index].state_offset);
  }

  /** @brief Mutable state of a committed entry.
   * @param index Entry index.
   * @return The state block in the active arena. */
  void *state_block(size_t index) {
    return const_cast<void *>(std::as_const(*this).state_block(index));
  }

  /** @brief Prepared block of entry @p index; valid after prepare().
   *  @param index Entry index in the committed program.
   *  @return The prepared block in the active arena. */
  const uint8_t *prepared_block(size_t index) const {
    HS_CHECK(index < sides[active].count, "ChainProgram::prepared_block range");
    return const_block_ptr(active, sides[active].ops[index].prepared_offset);
  }

  /** @brief Destroys the committed program's instance state and empties the
      program; storage stays bound. */
  void clear() {
    clear_history();
    if (!has_program)
      return;
    Side &side = sides[active];
    destroy_states(active, side.count);
    side.count = 0;
    side.used_bytes = 0;
    has_program = false;
    clear_source_morph();
    needs_prepare = false;
  }

private:
  struct Side {
    ChainOp ops[MAX_CHAIN_OPS];
    void *fragment_cache = nullptr; ///< Geometry storage for the paired source.
    bool column_cache =
        false; ///< Uses the column arena for two live endpoints.
    size_t count = 0;
    size_t used_bytes = 0;
  };

  static constexpr size_t SOURCE_PARAM_BYTES = [] {
    size_t largest = 0;
    for (const auto &op : OPERATOR_TABLE)
      if (supports_source_morph(op))
        largest = std::max(largest, static_cast<size_t>(op.runtime.param.size));
    return largest;
  }();

  static constexpr size_t SOURCE_PREPARED_BYTES = [] {
    size_t largest = 0;
    for (const auto &op : OPERATOR_TABLE)
      if (supports_source_morph(op))
        largest =
            std::max(largest, static_cast<size_t>(op.runtime.prepared.size));
    return largest;
  }();

  static constexpr size_t LATTICE_PREPARED_BYTES = [] {
    size_t largest = 1;
    for (const auto &op : OPERATOR_TABLE)
      if (op.runtime.prepare_reads_lattice)
        largest =
            std::max(largest, static_cast<size_t>(op.runtime.prepared.size));
    return largest;
  }();

  /** @brief Prepared storage of one lattice reader. */
  struct alignas(std::max_align_t) LatticePrepared {
    uint8_t bytes[LATTICE_PREPARED_BYTES]; ///< Raw prepared block.
  };

  struct SourceMorph {
    alignas(std::max_align_t) std::array<uint8_t, SOURCE_PARAM_BYTES> from{};
    alignas(std::max_align_t) std::array<uint8_t, SOURCE_PARAM_BYTES> to{};
    SourceMorphTime time{};
    size_t index = MAX_CHAIN_OPS;
    bool distinct = false;
  };

  static bool crossing_field(std::string_view id) {
    return id == "weight-mode" || id == "coverage-mode" || id == "edge-width";
  }

  static bool same_source_fields(const ChainOp &op, const void *from,
                                 const void *to) {
    const auto &runtime = op.op->runtime;
    const auto param = [&](const void *block, uint16_t field) {
      return static_cast<const uint8_t *>(
          runtime.param_address(const_cast<void *>(block), field));
    };
    const auto choice = [&](const void *block, std::string_view id) {
      for (uint16_t index = 0; index < op.op->schema_count; ++index)
        if (op.op->schema[index].id == id)
          return *param(block, index);
      return uint8_t{0};
    };
    const auto live = [&](const ParamFieldInfo &info, const void *block) {
      const uint16_t family = Source::planar_field_sources(info.id);
      if (family != 0 && (family & (1U << choice(block, "source"))) == 0)
        return false;
      return info.gated_by == nullptr ||
             (info.gate_values & (1U << choice(block, info.gated_by))) != 0;
    };
    for (uint16_t field = 0; field < op.op->schema_count; ++field) {
      const auto &info = op.op->schema[field];
      if (crossing_field(info.id) || (!live(info, from) && !live(info, to)))
        continue;
      const auto *a = param(from, field);
      const auto *b = param(to, field);
      if (info.enum_count != 0 ? *a != *b
                               : *reinterpret_cast<const float *>(a) !=
                                     *reinterpret_cast<const float *>(b))
        return false;
    }
    return true;
  }

  static constexpr uint8_t CURRENT_SUFFIX =
      0; ///< Suffix at the current endpoint.
  static constexpr uint8_t PREVIOUS_SUFFIX =
      1; ///< Suffix at the retained endpoint.
  static_assert(MAX_CHAIN_OPS <= 32, "column endpoint mask is 32 bits");

  /** @brief Whether a discrete field changes between the retained and current
      endpoints, excluding paired sources and fields covered by the source morph
      or `temporal_hold_field`.
      @param index Entry index.
      @param field Schema field index.
      @return True when the column evaluates the entry once per endpoint. */
  bool endpoint_field(size_t index, uint16_t field) const {
    const ChainOp &op = sides[active].ops[index];
    const ParamFieldInfo &info = op.op->schema[field];
    if (op.stride == 2 ||
        (info.enum_count == 0 && info.curve != FieldCurve::SNAP) ||
        (source_morph.index == index && !crossing_field(info.id)))
      return false;
    const auto &runtime = op.op->runtime;
    uint8_t *const current =
        const_cast<uint8_t *>(const_block_ptr(active, op.param_offset));
    uint8_t *const previous = history + op.param_offset;
    return std::memcmp(runtime.param_address(current, field),
                       runtime.param_address(previous, field),
                       info.enum_count > 0 ? 1 : sizeof(float)) != 0 &&
           (runtime.temporal_hold_field == nullptr ||
            !runtime.temporal_hold_field(field, previous, current));
  }

  /** @brief Marks the entries whose discrete fields change and the first
      entry evaluated once per endpoint. */
  void plan_endpoint_suffix() {
    const Side &side = sides[active];
    column_endpoint_mask = 0;
    column_begin = side.count;
    for (size_t index = 0; index < side.count; ++index) {
      if (column_begin == side.count &&
          side.ops[index].op->output == CarrierId::COLOR)
        column_begin = index;
      for (uint16_t field = 0; field < side.ops[index].op->schema_count;
           ++field)
        if (endpoint_field(index, field)) {
          column_endpoint_mask |= 1U << index;
          break;
        }
    }
    if (column_endpoint_mask == 0)
      return;
    size_t split = std::countr_zero(column_endpoint_mask);
    if (split && side.ops[split - 1].stride == 2)
      --split;
    // Readers of a lattice the suffix evaluates prepare once per endpoint.
    if (split > 0) {
      const std::span<const ChainOp> ops(side.ops, side.count);
      split = std::min(
          split, first_lattice_reader(ops, lattice_source(ops, split - 1)));
    }
    column_begin = std::min(column_begin, split);
  }

  /** @brief Writes each differing entry's current-endpoint column params into
      the inactive arena: its column params with the differing discrete fields
      taken from the current endpoint. */
  void write_current_column_params() {
    const Side &side = sides[active];
    for (uint32_t mask = column_endpoint_mask; mask != 0; mask &= mask - 1) {
      const size_t index = std::countr_zero(mask);
      const ChainOp &op = side.ops[index];
      const auto &runtime = op.op->runtime;
      uint8_t *alternate = blocks[active ^ 1] + op.param_offset;
      uint8_t *current =
          const_cast<uint8_t *>(const_block_ptr(active, op.param_offset));
      std::memcpy(alternate, column + op.param_offset, runtime.param.size);
      for (uint16_t field = 0; field < op.op->schema_count; ++field)
        if (endpoint_field(index, field))
          std::memcpy(runtime.param_address(alternate, field),
                      runtime.param_address(current, field),
                      op.op->schema[field].enum_count > 0 ? 1 : sizeof(float));
    }
  }

  /** @brief Entry @p index's column params at the current endpoint.
      @param index Entry index.
      @return The inactive-arena copy for a differing entry, else the shared
              column params. */
  const uint8_t *column_current_params(size_t index) const {
    const uint32_t offset = sides[active].ops[index].param_offset;
    return (column_endpoint_mask & (1U << index)) != 0
               ? blocks[active ^ 1] + offset
               : column + offset;
  }

  bool source_morph_continuous() const {
    if (source_morph.index == MAX_CHAIN_OPS)
      return previous_source_morph.index == MAX_CHAIN_OPS ||
             previous_source_morph.time.evaluation ==
                 previous_source_morph.time.duration;
    if (source_morph.time.snap)
      return false;
    const auto &op = sides[active].ops[source_morph.index];
    if (previous_source_morph.index == MAX_CHAIN_OPS)
      return source_morph.time.evaluation <= 1 &&
             same_source_fields(op, history + op.param_offset,
                                source_morph.from.data());
    return source_morph.index == previous_source_morph.index &&
           source_morph.time.duration == previous_source_morph.time.duration &&
           source_morph.time.easing == previous_source_morph.time.easing &&
           source_morph.time.evaluation >=
               previous_source_morph.time.evaluation &&
           source_morph.time.evaluation -
                   previous_source_morph.time.evaluation <=
               1 &&
           same_source_fields(op, source_morph.from.data(),
                              previous_source_morph.from.data()) &&
           same_source_fields(op, source_morph.to.data(),
                              previous_source_morph.to.data());
  }

  void set_prepared_source_progress(float fraction) {
    source_prepared = source_morph.index != MAX_CHAIN_OPS;
    if (!source_prepared)
      return;
    const auto &time = source_morph.time;
    const float previous =
        previous_source_morph.index == MAX_CHAIN_OPS
            ? 0.0f
            : static_cast<float>(previous_source_morph.time.evaluation);
    const float progress =
        hs::lerp(previous, static_cast<float>(time.evaluation), fraction) /
        static_cast<float>(time.duration);
    source_progress = progress > 0.0f && progress < 1.0f
                          ? hs::clamp(time.easing(progress), 0.0f, 1.0f)
                          : progress;
  }

  const void *source_primary_params() const {
    return source_progress >= 1.0f ? source_morph.to.data()
                                   : source_morph.from.data();
  }

  bool sample_both_sources() const {
    return source_morph.distinct && source_progress > 0.0f &&
           source_progress < 1.0f;
  }

  void prepare_op(size_t index, const FrameContext &ctx, const void *params,
                  const void *state, uint8_t *prepared,
                  const TranslationLattice &downstream,
                  uint8_t suffix = CURRENT_SUFFIX) {
    const auto &runtime = sides[active].ops[index].op->runtime;
    if (source_prepared && index == source_morph.index) {
      runtime.prepare(ctx, source_primary_params(), state, prepared,
                      downstream);
      if (sample_both_sources())
        runtime.prepare(ctx, source_morph.to.data(), state,
                        source_prepared_to.data(), downstream);
      return;
    }
    if (!source_prepared || index < reader_begin ||
        index >= source_morph.index || !runtime.prepare_reads_lattice) {
      runtime.prepare(ctx, params, state, prepared, downstream);
      const Side &side = sides[active];
      if (side.ops[index].stride == 2) {
        const ChainOp &material = side.ops[index + 1];
        const uint8_t *base =
            suffix == PREVIOUS_SUFFIX ? column : blocks[active];
        const size_t next = index + 2;
        const Color::GeneratedPaletteState *palette = nullptr;
        if (next < side.count &&
            std::string_view(side.ops[next].op->operator_id) ==
                Op::ColorizeGeneratedPaletteV4::ID &&
            (index >= column_begin || !(column_endpoint_mask & (1u << next))))
          palette = reinterpret_cast<const Color::GeneratedPaletteState *>(
              base + side.ops[next].prepared_offset);
        ::new (prepared - sizeof(FragmentBinding)) FragmentBinding{
            material.op->runtime.material, base + material.prepared_offset,
            runtime.fragments->metrics(side.fragment_cache, side.column_cache,
                                       prepared),
            palette};
      }
      return;
    }
    const auto lattice =
        sides[active].ops[source_morph.index].op->runtime.translation_lattice;
    runtime.prepare(ctx, params, state, prepared,
                    lattice(source_primary_params()));
    if (lattice_endpoints())
      runtime.prepare(ctx, params, state,
                      reader_prepared_to[suffix][index].bytes,
                      lattice(source_morph.to.data()));
  }

  /** @brief Whether this column runs the entries from `reader_begin` through
      the source once per source endpoint. */
  bool lattice_endpoints() const {
    return lattice_morph && sample_both_sources();
  }

  /** @brief One entry's evaluation inputs. */
  struct EntryInputs {
    const FrameContext *ctx; ///< Frame context.
    const void *params;      ///< Param block.
    const uint8_t *prepared; ///< Prepared block.
  };

  /**
   * @brief Runs entries [@p begin, @p end) over the carrier at @p in; while
   *        the source endpoints' lattices differ, runs the entries from
   *        `reader_begin` up to the source once per endpoint, each lattice
   *        reader on its endpoint's lattice, and samples each endpoint at its
   *        own plane carrier.
   * @param begin First entry.
   * @param end One past the last entry; never splits `reader_begin` from the
   *        source.
   * @param in Input carrier slot; holds the last output on return.
   * @param out Scratch slot.
   * @param suffix Suffix whose incoming-endpoint reader blocks apply.
   * @param inputs Maps an entry index to its `EntryInputs`.
   */
  template <typename Inputs>
  void run_entries(size_t begin, size_t end, void *&in, void *&out,
                   uint8_t suffix, Inputs &&inputs) const {
    for (size_t index = begin; index < end;
         index += sides[active].ops[index].stride) {
      if (index == reader_begin && lattice_endpoints()) {
        alignas(SLOT_ALIGN) uint8_t from[SLOT_SIZE];
        alignas(SLOT_ALIGN) uint8_t to[SLOT_SIZE];
        run_endpoint_path(index, in, from, suffix, inputs, false);
        run_endpoint_path(index, in, to, suffix, inputs, true);
        index = source_morph.index;
        const EntryInputs source = inputs(index);
        sample_source_endpoints(
            *std::launder(reinterpret_cast<const PlaneSample *>(from)),
            *std::launder(reinterpret_cast<const PlaneSample *>(to)), out,
            *source.ctx, source.params, source.prepared);
      } else {
        const EntryInputs entry = inputs(index);
        run_op(index, in, out, *entry.ctx, entry.params, entry.prepared);
      }
      std::swap(in, out);
    }
  }

  /**
   * @brief Runs entries [@p begin, source) for one source morph endpoint.
   * @param begin First entry.
   * @param in Input plane carrier.
   * @param result Receives the plane carrier the source samples.
   * @param suffix Suffix whose incoming-endpoint reader blocks apply.
   * @param inputs Maps an entry index to its `EntryInputs`.
   * @param incoming Runs the lattice readers on the incoming endpoint's
   *        prepared blocks.
   */
  template <typename Inputs>
  void run_endpoint_path(size_t begin, const void *in, void *result,
                         uint8_t suffix, const Inputs &inputs,
                         bool incoming) const {
    alignas(SLOT_ALIGN) uint8_t scratch[2][SLOT_SIZE];
    const void *input = in;
    for (size_t index = begin; index < source_morph.index; ++index) {
      const EntryInputs entry = inputs(index);
      const auto &runtime = sides[active].ops[index].op->runtime;
      void *output =
          index + 1 == source_morph.index ? result : scratch[index & 1];
      runtime.run(input, output, *entry.ctx, entry.params,
                  incoming && runtime.prepare_reads_lattice
                      ? reader_prepared_to[suffix][index].bytes
                      : entry.prepared);
      input = output;
    }
  }

  /** @brief Samples the source's morph endpoints at their plane carriers and
      blends the raw fields and path lengths at the morph position.
      @param from Outgoing endpoint's plane carrier.
      @param to Incoming endpoint's plane carrier.
      @param out Receives the field carrier.
      @param ctx Frame context.
      @param params Live source params.
      @param prepared Primary endpoint's prepared block. */
  void sample_source_endpoints(const PlaneSample &from, const PlaneSample &to,
                               void *out, const FrameContext &ctx,
                               const void *params,
                               const uint8_t *prepared) const {
    const auto &runtime = sides[active].ops[source_morph.index].op->runtime;
    float raw = runtime.sample_source(from, source_primary_params(), prepared);
    PlaneSample input = from;
    if (sample_both_sources()) {
      raw = hs::lerp(raw,
                     runtime.sample_source(to, source_morph.to.data(),
                                           source_prepared_to.data()),
                     source_progress);
      input.path_length =
          hs::lerp(from.path_length, to.path_length, source_progress);
    }
    ::new (out)
        LayeredFieldSample{runtime.finish_source(input, raw, params, ctx)};
  }

  void run_op(size_t index, const void *in, void *out, const FrameContext &ctx,
              const void *params, const uint8_t *prepared) const {
    const auto &runtime = sides[active].ops[index].op->runtime;
    if (!source_prepared || index != source_morph.index) {
      sides[active].ops[index].evaluate(in, out, ctx, params, prepared);
      return;
    }
    if (!runtime.sample_source) {
      if (!sample_both_sources()) {
        runtime.run(in, out, ctx, source_primary_params(), prepared);
        return;
      }
      LayeredFieldSample from;
      LayeredFieldSample to;
      runtime.run(in, &from, ctx, source_morph.from.data(), prepared);
      runtime.run(in, &to, ctx, source_morph.to.data(),
                  source_prepared_to.data());
      ::new (out) LayeredFieldSample{
          runtime.blend_source_fields(from, to, source_progress)};
      return;
    }
    const auto &input = *std::launder(static_cast<const PlaneSample *>(in));
    sample_source_endpoints(input, input, out, ctx, params, prepared);
  }

  static void migrate_planar_clock(std::string_view to_id, void *to,
                                   std::string_view from_id, const void *from) {
    using namespace Op;
    if (to_id == SamplePlanar::ID) {
      auto &state = *static_cast<PlanarSourceState *>(to);
      if (from_id == SampleGridV4::ID)
        state.grid = *static_cast<const SourceClockState *>(from);
      else if (from_id == SampleTwinWaveV3::ID)
        state.twin_wave = *static_cast<const SourceClockState *>(from);
      else if (from_id == SampleProjectedNoise::ID)
        state.noise = *static_cast<const NoisePhaseState *>(from);
    } else if (from_id == SamplePlanar::ID) {
      const auto &state = *static_cast<const PlanarSourceState *>(from);
      if (to_id == SampleGridV4::ID)
        *static_cast<SourceClockState *>(to) = state.grid;
      else if (to_id == SampleTwinWaveV3::ID)
        *static_cast<SourceClockState *>(to) = state.twin_wave;
      else if (to_id == SampleProjectedNoise::ID)
        *static_cast<NoisePhaseState *>(to) = state.noise;
    }
  }

  /** @brief Destroys a side's constructed instance states.
   * @param side Arena side.
   * @param count Number of constructed states. */
  void destroy_states(uint8_t side, size_t count) {
    for (size_t index = 0; index < count; ++index)
      sides[side].ops[index].op->runtime.destroy(
          block_ptr(side, sides[side].ops[index].state_offset));
  }

  void *block_ptr(uint8_t side, uint32_t offset) {
    return blocks[side] + offset;
  }
  const uint8_t *const_block_ptr(uint8_t side, uint32_t offset) const {
    return blocks[side] + offset;
  }

  /**
   * @brief Computes the exact arena layout of a resolved chain.
   * @param resolved Operator descriptor for each request entry, in order.
   * @param request Chain entries to lay out.
   * @param out Side to fill with offsets, instance-id copies, and parameter
   *        name slots, or null for the budget dry run.
   * @return Layout byte count, or capacity + 1 if it exceeds the arena budget.
   */
  size_t plan_layout(const OperatorDescriptor *const *resolved,
                     std::span<const ChainEntryRequest> request, Side *out) {
    size_t cursor = 0;
    uint8_t *base = out != nullptr ? blocks[active ^ 1] : nullptr;
    for (size_t index = 0; index < request.size(); ++index) {
      const OperatorRuntime &runtime = resolved[index]->runtime;
      const auto reserve = [&](size_t size, size_t alignment, size_t &offset) {
        const size_t padding = (alignment - cursor % alignment) % alignment;
        if (padding > capacity - cursor)
          return false;
        offset = cursor + padding;
        if (size > capacity - offset)
          return false;
        cursor = offset + size;
        return true;
      };
      size_t param_offset, prepared_offset, state_offset, id_offset,
          name_offset;
      const bool paired =
          index + 1 < request.size() &&
          resolved[index + 1]->fragment_input != FragmentConvention::NONE;
      size_t cache_offset = 0, binding_offset = 0;
      if (paired && !column) {
        const auto layout = runtime.fragments->fixed_cache;
        if (!reserve(layout.size, layout.align, cache_offset))
          return capacity + 1;
      }
      if (!reserve(runtime.param.size, runtime.param.align, param_offset) ||
          (paired && !reserve(sizeof(FragmentBinding), alignof(FragmentBinding),
                              binding_offset)) ||
          !reserve(std::max(runtime.prepared.size, runtime.interval.size),
                   std::max(runtime.prepared.align, runtime.interval.align),
                   prepared_offset) ||
          !reserve(runtime.state.size, runtime.state.align, state_offset) ||
          !reserve(PER_OP_OVERHEAD_BYTES, 1, id_offset) ||
          !reserve(static_cast<size_t>(resolved[index]->schema_count) *
                       PER_PARAM_NAME_BYTES,
                   1, name_offset))
        return capacity + 1;
      if (out != nullptr) {
        char *id_copy = reinterpret_cast<char *>(base + id_offset);
        const std::string_view instance = request[index].instance_id;
        std::memcpy(id_copy, instance.data(), instance.size());
        id_copy[instance.size()] = '\0';
        char *names = reinterpret_cast<char *>(base + name_offset);
        for (uint16_t field = 0; field < resolved[index]->schema_count;
             ++field) {
          const std::string_view field_id{resolved[index]->schema[field].id};
          char *slot = names + field * PER_PARAM_NAME_BYTES;
          std::memcpy(slot, instance.data(), instance.size());
          slot[instance.size()] = '.';
          std::memcpy(slot + instance.size() + 1, field_id.data(),
                      field_id.size());
          slot[instance.size() + 1 + field_id.size()] = '\0';
        }
        runtime.construct_params(base + param_offset);
        out->ops[index] = ChainOp{
            resolved[index],
            id_copy,
            instance_hash(instance, resolved[index]->operator_id),
            static_cast<uint32_t>(param_offset),
            static_cast<uint32_t>(prepared_offset),
            static_cast<uint32_t>(state_offset),
            static_cast<uint32_t>(name_offset),
            static_cast<uint8_t>(paired ? 2 : 1),
            paired ? runtime.fragments->run : runtime.run,
        };
        if (paired) {
          HS_AUDIT_CHECK(prepared_offset ==
                             binding_offset + sizeof(FragmentBinding),
                         "unaligned prepared material binding");
          out->column_cache = column != nullptr;
          out->fragment_cache =
              column ? column + state_offset : base + cache_offset;
        }
        out->count = index + 1;
      }
    }
    return cursor;
  }

  SourceMorph source_morph{};
  SourceMorph previous_source_morph{};
  alignas(std::max_align_t)
      std::array<uint8_t, SOURCE_PREPARED_BYTES> source_prepared_to{};
  /// Each lattice reader's prepared block on the incoming source endpoint's
  /// lattice, by suffix and entry.
  std::array<std::array<LatticePrepared, MAX_CHAIN_OPS>, 2>
      reader_prepared_to{};
  /// First entry that prepares from the morph source's lattice, or
  /// MAX_CHAIN_OPS.
  size_t reader_begin = MAX_CHAIN_OPS;
  /// The morph source's endpoint lattices differ under a lattice reader.
  bool lattice_morph = false;
  float source_progress = 0.0f;
  bool source_prepared = false;
  Side sides[2];
  uint8_t *blocks[2] = {nullptr, nullptr};
  uint8_t *history = nullptr;
  uint8_t *column = nullptr;
  size_t capacity = 0;
  std::span<const OperatorDescriptor> table;
  uint8_t active = 0;
  bool has_program = false;
  bool needs_prepare = false;
  bool intervals_prepared = false; ///< Column clock intervals match this frame.
  bool history_live = false;
  uint32_t column_endpoint_mask =
      0;                   ///< Entries with column params per endpoint.
  size_t column_begin = 0; ///< First entry the column evaluates per endpoint.
  /// Sampled states in `column` are constructed at the active program offsets.
  bool column_states_live = false;
};

/** Largest admitted plane-carrier magnitude bound: its square, scaled by any
    sampler frequency, stays finite. */
inline constexpr float MAX_PLANE_BOUND = 0x1p48f;

/** User-facing message for a chain `plane_bound_overflow` rejects; one
    object, so its address identifies the refusal in every translation unit. */
inline constexpr char PLANE_GROWTH_WARNING[] =
    "Combined plane warps can overflow: move affine scales toward 1, or lower "
    "affine shear or polar radial scale";

/**
 * @brief Finds the first entry whose worst-case plane magnitude exceeds
 *        MAX_PLANE_BOUND.
 * @param ops Compiled entries.
 * @param params_of Maps an entry index to the param block to judge.
 * @return That entry's index, or -1 when every entry stays within the bound.
 */
template <typename ParamsOf>
int plane_bound_overflow(std::span<const ChainProgram::ChainOp> ops,
                         ParamsOf &&params_of) {
  float bound = 0.0f;
  for (size_t index = 0; index < ops.size(); ++index) {
    const auto plane_bound = ops[index].op->runtime.plane_bound;
    if (plane_bound == nullptr)
      continue;
    bound =
        plane_bound(params_of(index), bound,
                    ChainProgram::downstream_lattice(ops, index, params_of));
    if (!(bound <= MAX_PLANE_BOUND))
      return static_cast<int>(index);
  }
  return -1;
}

} // namespace Interp

} // namespace Pullback

#endif // HS_ENABLE_CHAIN_INTERPRETER
