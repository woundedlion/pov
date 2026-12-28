/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for arena and container guards. */

#include "tests/death/context.h"

namespace hs_test::death_tests {

/**
 * @brief Recursive generator body: each level calls generate() once more.
 * @param target Arena forwarded to the next generate().
 * @param remaining Levels of nesting still to open; stops at 0.
 * @return Always 0.
 */
inline int nested_generate(Arena &target, Arena &, Arena &, int remaining) {
  if (remaining <= 0)
    return 0;
  return hs::generate(target, nested_generate, remaining - 1);
}

/**
 * @brief Trivial Cloneable whose clone() allocates from the destination arena,
 *        so a Persist restore measurably grows the persistent arena.
 */
struct PersistProbe {
  uint8_t *storage = nullptr; /**< Stand-in for arena-backed object state. */
  /**
   * @brief Clones by allocating fresh storage from @p arena.
   * @param src Source probe (unused beyond the Cloneable interface).
   * @param dst Destination probe receiving freshly allocated storage.
   * @param arena Arena the clone allocates from.
   */
  static void clone(const PersistProbe &src, PersistProbe &dst, Arena &arena) {
    (void)src;
    dst.storage = static_cast<uint8_t *>(arena.allocate(opaque<size_t>(8)));
  }
};

/**
 * @brief Cloneable payload that allocates nothing, so only the distinct-arena
 *        guard can trap a same-arena Persist.
 */
struct FlatProbe {
  int value = 0; /**< Whole payload; clone() copies it without an arena. */
  /**
   * @brief Clones by plain copy, leaving the arena offset untouched.
   * @param src Source probe.
   * @param dst Destination probe.
   * @param arena Unused; the payload needs no storage.
   */
  static void clone(const FlatProbe &src, FlatProbe &dst, Arena &arena) {
    (void)arena;
    dst.value = src.value;
  }
};

/** @brief Death case: arena over-allocation must trap. */
inline void case_arena_oom() {
  static uint8_t buf[64];
  Arena a(buf, sizeof(buf));
  void *p = a.allocate(opaque<size_t>(1024)); // > capacity
  (void)p;                                    // keep the call live
}

/** @brief Death case: make() must preserve Arena's OOM trap contract. */
inline void case_arena_make_oom() {
  static uint8_t buf[sizeof(uint32_t) - 1];
  Arena a(buf, sizeof(buf));
  auto *p = a.make<uint32_t>(opaque<uint32_t>(7));
  (void)p;
}

/**
 * @brief Death case: a zero-size arena allocation must trap.
 * @details A zero-size request would alias the next allocation's address.
 */
inline void case_arena_zero_size_alloc() {
  static uint8_t buf[64];
  Arena a(buf, sizeof(buf));
  void *p = a.allocate(opaque<size_t>(0)); // size == 0
  (void)p;
}

/** @brief Death case: an overflowing typed allocation must trap. */
inline void case_arena_allocate_n_overflow() {
  static uint8_t buf[64];
  Arena a(buf, sizeof(buf));
  auto *p = a.allocate_n<uint64_t>(opaque<size_t>(SIZE_MAX / 8 + 1));
  (void)p;
}

/**
 * @brief Death case: a non-power-of-two allocation alignment must trap.
 * @details allocate()'s padding math assumes a power-of-two alignment.
 */
inline void case_arena_bad_alignment() {
  static uint8_t buf[64];
  Arena a(buf, sizeof(buf));
  void *p = a.allocate(opaque<size_t>(8), opaque<size_t>(3));
  (void)p;
}

/**
 * @brief Death case: a mid-run resplit with live scratch content must trap.
 * @details resplit_arenas rebases both scratch arenas, which would silently
 *          move live scratch content.
 */
inline void case_resplit_scratch_not_empty() {
  configure_arenas_default();
  scratch_arena_a.allocate(opaque<size_t>(16));
  resplit_arenas(opaque(DEFAULT_PERSISTENT_SIZE),
                 opaque(DEFAULT_SCRATCH_A_SIZE),
                 opaque(DEFAULT_SCRATCH_B_SIZE)); // scratch live
}

/** @brief Resplitting with live scratch B content traps. */
inline void case_resplit_scratch_b_not_empty() {
  configure_arenas_default();
  scratch_arena_b.allocate(opaque<size_t>(16));
  resplit_arenas(opaque(DEFAULT_PERSISTENT_SIZE),
                 opaque(DEFAULT_SCRATCH_A_SIZE),
                 opaque(DEFAULT_SCRATCH_B_SIZE));
}

/**
 * @brief Death case: a resplit below the persistent arena's live offset must
 *        trap.
 * @details resplit_arenas keeps the persistent arena's base, offset and content
 *          and only moves its capacity.
 */
inline void case_resplit_persistent_strands() {
  configure_arenas_default();
  persistent_arena.allocate(opaque<size_t>(4096));
  resplit_arenas(opaque<size_t>(1024), opaque(DEFAULT_SCRATCH_A_SIZE),
                 opaque(DEFAULT_SCRATCH_B_SIZE)); // offset > budget
}

/**
 * @brief Death case: moving the arena offset forward must trap.
 * @details set_offset only rewinds; a forward move inside capacity would hand
 *          back reclaimed bytes.
 */
inline void case_arena_set_offset_forward() {
  static uint8_t buf[64];
  Arena a(buf, sizeof(buf));
  a.allocate(opaque<size_t>(8), opaque<size_t>(1));
  a.set_offset(opaque<size_t>(0));
  a.set_offset(opaque<size_t>(4)); // forward, still under capacity
}

/** @brief Death case: a rewind below the reset floor must trap. */
inline void case_arena_rewind_below_reset_floor() {
  static uint8_t buf[256];
  Arena a(buf, sizeof(buf));
  a.allocate(opaque<size_t>(64), opaque<size_t>(1));
  a.set_reset_floor();
  a.allocate(opaque<size_t>(32), opaque<size_t>(1));
  a.set_offset(opaque<size_t>(64));
  death_admitted();
  a.set_offset(opaque<size_t>(32));
}

/** @brief Rebind admits a new reset floor; reset alone does not. */
inline void case_arena_reset_floor_repeated() {
  static uint8_t buf[256];
  Arena a(buf, sizeof(buf));
  a.set_reset_floor();
  a.set_reset_floor();
  a.allocate(opaque<size_t>(32), opaque<size_t>(1));
  a.set_reset_floor();
  a.rebind(buf, sizeof(buf));
  a.allocate(opaque<size_t>(64), opaque<size_t>(1));
  a.set_reset_floor();
  a.reset();
  a.allocate(opaque<size_t>(64), opaque<size_t>(1));
  death_admitted();
  a.set_reset_floor();
}

/**
 * @brief Death case: non-LIFO ScratchScope teardown must trap.
 * @details Destroying the outer scope first rewinds the offset below the inner
 *          scope's saved mark; ~ScratchScope checks offset >= saved_offset.
 */
inline void case_scratch_scope_non_lifo() {
  static uint8_t buf[64];
  Arena a(buf, sizeof(buf));
  std::optional<ScratchScope> outer;
  outer.emplace(a);              // saves offset 0
  a.allocate(opaque<size_t>(8)); // offset -> 8
  std::optional<ScratchScope> inner;
  inner.emplace(a); // saves offset 8
  outer.reset();    // non-LIFO: rewinds offset to 0
  inner.reset();    // offset 0 < saved 8
}

/** @brief An arena reset invalidates its active ScratchScope. */
inline void case_scratch_scope_reset() {
  static uint8_t storage[64];
  Arena arena(storage, sizeof(storage));
  ScratchScope scope(arena);
  arena.reset();
}

/** @brief Death case: exhausted arena rewind history must trap. */
inline void case_arena_rewind_history_overflow() {
#ifndef NDEBUG
  static uint8_t storage[Arena::rewind_history_capacity() + 2];
  Arena arena(storage, sizeof(storage));
  for (size_t i = 0; i <= Arena::rewind_history_capacity(); ++i) {
    arena.allocate(2, 1);
    arena.set_offset(i);
  }
#endif
}

/** @brief Death case: ArenaVector fixed-capacity push_back overflow must trap. */
inline void case_arena_vector_overflow() {
  static uint8_t buf[256];
  Arena a(buf, sizeof(buf));
  ArenaVector<int> v(a, 2);
  v.push_back(1);
  v.push_back(2);
  v.push_back(opaque(3)); // exceeds capacity
}

/**
 * @brief Death case: ArenaVector fixed-capacity emplace_back overflow must trap.
 * @details emplace_back carries its own capacity guard.
 */
inline void case_arena_vector_emplace_overflow() {
  static uint8_t buf[256];
  Arena a(buf, sizeof(buf));
  ArenaVector<int> v(a, 2);
  v.emplace_back(1);
  v.emplace_back(2);
  v.emplace_back(opaque(3)); // exceeds capacity
}

/**
 * @brief Death case: generate() with a scratch arena as its target must trap.
 * @details The depth-0 reset and the ScratchScope rewind would destroy output
 *          written into either engine scratch arena.
 */
inline void case_generate_target_is_scratch() {
  configure_arenas_default();
  int r = hs::generate(scratch_arena_a, [](Arena &, Arena &, Arena &) {
    return 0;
  }); // target aliases scratch_arena_a
  (void)r;
}

/** @brief Generating into scratch B traps. */
inline void case_generate_target_is_scratch_b() {
  configure_arenas_default();
  (void)hs::generate(scratch_arena_b,
                     [](Arena &, Arena &, Arena &) { return 0; });
}

/**
 * @brief Death case: nesting generate() past MAX_GENERATE_DEPTH must trap.
 * @details The outermost call opens depth 1, so MAX_GENERATE_DEPTH further
 *          levels reach depth MAX_GENERATE_DEPTH + 1.
 */
inline void case_generate_recursion_too_deep() {
  configure_arenas_default();
  int r = hs::generate(persistent_arena, nested_generate,
                       opaque(hs::MAX_GENERATE_DEPTH));
  (void)r;
}

/** @brief Death case: a StaticCircularBuffer index past the live count must trap. */
inline void case_circular_buffer_oob() {
  StaticCircularBuffer<int, 4> cb;
  cb.push_back(10);
  cb.push_back(20);
  int v = cb[opaque<size_t>(5)]; // index >= count
  (void)v;
}

/** @brief Const indexing rejects the slot one past the live count. */
inline void case_circular_buffer_const_oob() {
  StaticCircularBuffer<int, 4> cb;
  cb.push_back(10);
  cb.push_back(20);
  const auto &view = cb;
  (void)view[opaque<size_t>(2)];
}

/**
 * @brief Death case: front() on an empty StaticCircularBuffer must trap.
 * @details The never-taken opaque(false) push keeps the optimizer from folding
 *          the trap at compile time.
 */
inline void case_circular_buffer_front_empty() {
  StaticCircularBuffer<int, 4> cb;
  if (opaque(false))
    cb.push_back(1);
  int v = cb.front();
  (void)v;
}

/** @brief Const front() rejects an empty circular buffer. */
inline void case_circular_buffer_const_front_empty() {
  StaticCircularBuffer<int, 4> cb;
  if (opaque(false))
    cb.push_back(1);
  const auto &view = cb;
  (void)view.front();
}

/** @brief Mutable back() rejects an empty circular buffer. */
inline void case_circular_buffer_back_empty() {
  StaticCircularBuffer<int, 4> cb;
  if (opaque(false))
    cb.push_back(1);
  (void)cb.back();
}

/** @brief Const back() rejects an empty circular buffer. */
inline void case_circular_buffer_const_back_empty() {
  StaticCircularBuffer<int, 4> cb;
  if (opaque(false))
    cb.push_back(1);
  const auto &view = cb;
  (void)view.back();
}

/**
 * @brief Death case: ArenaVector::append_bulk past its fixed capacity must trap.
 * @details The bulk memcpy path has its own remaining-capacity guard.
 */
inline void case_arena_vector_append_bulk_overflow() {
  static uint8_t buf[256];
  Arena a(buf, sizeof(buf));
  ArenaVector<int> v(a, 2); // exact capacity 2
  int src[4] = {1, 2, 3, 4};
  v.append_bulk(src, opaque<size_t>(4)); // 0 + 4 > 2
  (void)v.size();
}

/**
 * @brief Death case: an over-subscribed arena partition must trap.
 * @details Each request alone fits but the sum exceeds
 *          GLOBAL_ARENA_SIZE, so configure_arenas fires HS_CHECK.
 */
inline void case_arena_oversubscribed() {
  configure_arenas(opaque(GLOBAL_ARENA_SIZE), opaque<size_t>(1024),
                   opaque<size_t>(1024));
}

/** @brief Death case: the ArenaSplit scratch pair exceeds the block total. */
inline void case_arena_split_scratch_too_large() {
  const ArenaSplit split{opaque<size_t>(GLOBAL_ARENA_SIZE), opaque<size_t>(1)};
  (void)split.persistent(opaque<size_t>(GLOBAL_ARENA_SIZE));
}

/** @brief Death case: an ArenaSplit scratch size off max_align_t traps. */
inline void case_arena_split_unaligned_scratch() {
  const ArenaSplit split{opaque<size_t>(alignof(std::max_align_t) / 2),
                         opaque<size_t>(0)};
  (void)split.persistent(opaque<size_t>(GLOBAL_ARENA_SIZE));
}

/**
 * @brief Death case: a single partition larger than the whole block must trap.
 * @details The per-request bound is checked before the sum, so
 *          an oversized persistent request fires split_bases' own HS_CHECK.
 */
inline void case_arena_partition_too_large() {
  configure_arenas(opaque(GLOBAL_ARENA_SIZE + 1), opaque<size_t>(0),
                   opaque<size_t>(0));
}

/**
 * @brief Death case: a Persist scope that forgets persistent_arena.reset() must trap.
 * @details Without the rewind, ~Persist's restore appends past the
 *          construction watermark.
 */
inline void case_persist_forgot_reset() {
  static uint8_t pbuf[256];
  static uint8_t sbuf[256];
  Arena persistent(pbuf, sizeof(pbuf));
  Arena scratch(sbuf, sizeof(sbuf));
  PersistProbe target;
  PersistProbe::clone(target, target,
                      persistent); // the live object in persistent
  {
    Persist<PersistProbe> p(target, scratch, persistent);
    // A correct scope calls persistent.reset() here.
  } // ~Persist restore -> offset past watermark
  (void)target;
}

/**
 * @brief Death case: a Persist naming one arena for both roles must trap.
 * @details The payload allocates nothing, so the distinct-arena guard is the
 *          only reachable trap.
 */
inline void case_persist_same_arena() {
  static uint8_t pbuf[256];
  Arena persistent(pbuf, sizeof(pbuf));
  FlatProbe target;
  target.value = opaque(7);
  Persist<FlatProbe> p(target, persistent, persistent);
  (void)target;
}

/**
 * @brief Death case: a swapped (unordered) TriangularBitset pair must trap.
 * @details index() requires small < large < MAX_V.
 */
inline void case_triangular_bitset_unordered_pair() {
  TriangularBitset<128> bits;
  bool hit = bits.test(opaque(5), opaque(3)); // small > large
  (void)hit;
}

/** @brief The larger vertex index must be below the bitset capacity. */
inline void case_triangular_bitset_large_out_of_range() {
  TriangularBitset<128> bits;
  (void)bits.test(opaque(127), opaque(128));
}

/** @brief Reading a vector after its arena was reset traps. */
inline void case_arena_vector_reset() {
  alignas(int) uint8_t storage[64]{};
  Arena arena(storage, sizeof(storage));
  ArenaVector<int> vector(arena, 2);
  vector.push_back(7);
  arena.reset();
  (void)vector.data();
}

/** @brief Reading a vector after its arena was rewound traps. */
inline void case_arena_vector_rewound() {
  alignas(int) uint8_t storage[64]{};
  Arena arena(storage, sizeof(storage));
  ArenaVector<int> vector(arena, 2);
  vector.push_back(7);
  arena.set_offset(0);
  (void)vector.data();
}

/** @brief Rebinding a live vector to another arena traps. */
inline void case_arena_vector_foreign_bind() {
  alignas(int) uint8_t first[64]{}, second[64]{};
  Arena a(first, sizeof(first));
  Arena b(second, sizeof(second));
  ArenaVector<int> vector(a, 4);
  vector.bind(a, 2);
  death_admitted();
  vector.bind(b, 2);
}

/** @brief Reading a vector after its storage was reissued traps. */
inline void case_arena_vector_reissued() {
  alignas(int) uint8_t storage[64]{};
  Arena arena(storage, sizeof(storage));
  ArenaVector<int> vector(arena, 2);
  vector.push_back(7);
  arena.set_offset(0);
  arena.allocate_n<int>(2);
  (void)vector.data();
}

/** @brief Reading a span after its arena was reset traps. */
inline void case_arena_span_reset() {
  alignas(int) uint8_t storage[64]{};
  Arena arena(storage, sizeof(storage));
  ArenaVector<int> vector(arena, 2);
  vector.push_back(7);
  ArenaSpan<int> view(vector);
  arena.reset();
  (void)view.size();
}

/** @brief Reading a span after its source vector was cleared traps. */
inline void case_arena_span_cleared() {
  alignas(int) uint8_t storage[64]{};
  Arena arena(storage, sizeof(storage));
  ArenaVector<int> vector(arena, 2);
  vector.push_back(7);
  ArenaSpan<int> view(vector);
  vector.clear();
  (void)view.size();
}

/** @brief Reading a span after its arena was rewound traps. */
inline void case_arena_span_rewound() {
  alignas(int) uint8_t storage[64]{};
  Arena arena(storage, sizeof(storage));
  ArenaVector<int> vector(arena, 2);
  vector.push_back(7);
  ArenaSpan<int> view(vector);
  arena.set_offset(0);
  (void)view.size();
}

/** @brief Reading a span after its storage was reissued traps. */
inline void case_arena_span_reissued() {
  alignas(int) uint8_t storage[64]{};
  Arena arena(storage, sizeof(storage));
  ArenaVector<int> vector(arena, 2);
  vector.push_back(7);
  ArenaSpan<int> view(vector);
  arena.set_offset(0);
  arena.allocate_n<int>(2);
  (void)view.size();
}

} // namespace hs_test::death_tests
