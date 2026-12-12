/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Unit tests for core/memory.h.
 */
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <optional>
#include <utility>
#include "core/memory.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace memory_tests {

/**
 * @brief Backing storage for arenas used in these tests.
 * @details Shared by every test; do not retain an ArenaVector into a buffer
 *   past its own test.
 */
alignas(std::max_align_t) inline uint8_t test_buf_a[64 * 1024];
alignas(std::max_align_t) inline uint8_t test_buf_b[16 * 1024];

struct MoveOnlyValue {
  int value;

  explicit MoveOnlyValue(int value) : value(value) {}
  MoveOnlyValue(const MoveOnlyValue &) = delete;
  MoveOnlyValue &operator=(const MoveOnlyValue &) = delete;
  MoveOnlyValue(MoveOnlyValue &&other) : value(other.value) {
    other.value = -1;
  }
};

struct alignas(64) MadeProbe {
  int *reference;
  MoveOnlyValue moved;

  MadeProbe(int &reference, MoveOnlyValue &&moved)
      : reference(&reference), moved(std::move(moved)) {}
};

struct LifetimeProbe {
  bool *destroyed;

  explicit LifetimeProbe(bool &destroyed) : destroyed(&destroyed) {}
  ~LifetimeProbe() { *destroyed = true; }
};

// ============================================================================
// Arena — construction, allocation, alignment
// ============================================================================

/**
 * @brief Verifies a fresh arena reports full capacity and zero offset /
 *        high-water mark.
 */
inline void test_arena_construction() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  HS_EXPECT_EQ(a.get_capacity(), sizeof(test_buf_a));
  HS_EXPECT_EQ(a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(a.get_high_water_mark(), (size_t)0);
}

/**
 * @brief Verifies sequential allocations hand back distinct, monotonically
 *        increasing pointers and track the offset / high-water mark.
 */
inline void test_arena_basic_allocation() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  void *p = a.allocate(64);
  HS_EXPECT_TRUE(p != nullptr);
  HS_EXPECT_TRUE(a.get_offset() >= 64);
  HS_EXPECT_TRUE(a.get_high_water_mark() == a.get_offset());

  void *q = a.allocate(128);
  HS_EXPECT_TRUE(q != nullptr);
  HS_EXPECT_TRUE(q != p);
  HS_EXPECT_TRUE(reinterpret_cast<uintptr_t>(q) >
                 reinterpret_cast<uintptr_t>(p));
}

/**
 * @brief Verifies allocate() honors the requested alignment for the returned
 *        pointer.
 */
inline void test_arena_alignment() {
  for (size_t alignment = 1; alignment <= sizeof(test_buf_a) / 2;
       alignment *= 2) {
    HS_CONTEXT("alignment", alignment);
    for (size_t offset : {size_t{0}, size_t{1}, alignment - 1}) {
      Arena a(test_buf_a, sizeof(test_buf_a));
      if (offset)
        a.allocate(offset, 1);
      const uintptr_t current =
          reinterpret_cast<uintptr_t>(test_buf_a) + offset;
      void *p = a.allocate(1, alignment);
      const uintptr_t address = reinterpret_cast<uintptr_t>(p);
      HS_EXPECT_EQ(address % alignment, uintptr_t{0});
      HS_EXPECT_GE(address, current);
      HS_EXPECT_LT(address - current, alignment);
      HS_EXPECT_EQ(a.get_offset(),
                   address - reinterpret_cast<uintptr_t>(test_buf_a) + 1);
    }
  }
}

/** @brief Footprint offsets match sequential arena allocations. */
inline void test_arena_footprint_alignment() {
  constexpr ArenaFootprint EXPECTED = [] {
    ArenaFootprint footprint;
    footprint.add<uint8_t>(3);
    footprint.add<double>(2);
    footprint.add<uint16_t>(5);
    return footprint;
  }();
  Arena arena(test_buf_a, sizeof(test_buf_a));
  arena.allocate_n<uint8_t>(3);
  arena.allocate_n<double>(2);
  arena.allocate_n<uint16_t>(5);
  HS_EXPECT_EQ(EXPECTED.bytes, arena.get_offset());
}

/** @brief Verifies make() aligns storage and perfectly forwards arguments. */
inline void test_arena_make_constructs() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(1, 1);
  int referenced = 17;
  MoveOnlyValue argument(29);

  MadeProbe *made = a.make<MadeProbe>(referenced, std::move(argument));

  HS_EXPECT_EQ(reinterpret_cast<uintptr_t>(made) % alignof(MadeProbe),
               (uintptr_t)0);
  HS_EXPECT_TRUE(made->reference == &referenced);
  HS_EXPECT_EQ(made->moved.value, 29);
  HS_EXPECT_EQ(argument.value, -1);
  HS_EXPECT_TRUE(a.get_offset() >= sizeof(MadeProbe) + 1);
  HS_EXPECT_EQ(a.get_high_water_mark(), a.get_offset());
}

/** @brief Verifies arena rewind does not implicitly run object destructors. */
inline void test_arena_make_lifetime() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  bool destroyed = false;
  LifetimeProbe *made = a.make<LifetimeProbe>(destroyed);

  a.reset();
  HS_EXPECT_FALSE(destroyed);
  made->~LifetimeProbe();
  HS_EXPECT_TRUE(destroyed);
}

/** @brief Verifies indexed array construction preserves value order. */
inline void test_arena_make_n_indexed() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  MoveOnlyValue *values = a.make_n_indexed<MoveOnlyValue>(4, [](size_t index) {
    return MoveOnlyValue(10 + static_cast<int>(index));
  });

  for (size_t index = 0; index < 4; ++index) {
    HS_EXPECT_EQ(values[index].value, 10 + static_cast<int>(index));
  }
  HS_EXPECT_TRUE(a.get_offset() >= 4 * sizeof(MoveOnlyValue));
}

/** @brief Verifies make_n() zero-initializes every scalar element. */
inline void test_arena_make_n_value_initializes() {
  std::memset(test_buf_a, 0xA5, sizeof(test_buf_a));
  Arena a(test_buf_a, sizeof(test_buf_a));
  int *values = a.make_n<int>(4);

  for (size_t index = 0; index < 4; ++index) {
    HS_EXPECT_EQ(values[index], 0);
  }
}

/**
 * @brief Verifies the high-water mark tracks the peak offset: it only ever
 *        rises, never falls on rewind or smaller re-allocation.
 */
inline void test_arena_high_water_mark() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(100);
  size_t hwm1 = a.get_high_water_mark();
  HS_EXPECT_TRUE(hwm1 >= 100);

  a.set_offset(0);
  HS_EXPECT_EQ(a.get_high_water_mark(), hwm1);

  a.allocate(50);
  HS_EXPECT_EQ(a.get_high_water_mark(), hwm1);

  a.set_offset(0);
  a.allocate(200);
  HS_EXPECT_TRUE(a.get_high_water_mark() >= 200);
}

/**
 * @brief Verifies the lifetime peak outlives the calls that discard the
 *        windowed one, and that only reset_peak_tracking() clears it.
 */
inline void test_arena_lifetime_high_water_mark() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(300);
  const size_t peak = a.get_high_water_mark();
  HS_EXPECT_TRUE(peak >= 300);

  // A window closed below the peak keeps reporting it as the lifetime figure.
  a.set_offset(0);
  a.reset_high_water_mark();
  HS_EXPECT_EQ(a.get_high_water_mark(), (size_t)0);
  HS_EXPECT_EQ(a.get_lifetime_high_water_mark(), peak);

  // A shallower window does not lower it; a deeper one raises it.
  a.allocate(100);
  HS_EXPECT_EQ(a.get_lifetime_high_water_mark(), peak);
  a.set_offset(0);
  a.allocate(500);
  const size_t deeper = a.get_high_water_mark();
  HS_EXPECT_TRUE(deeper >= 500);
  HS_EXPECT_EQ(a.get_lifetime_high_water_mark(), deeper);

  // rebind() zeroes the window but folds it in first.
  a.rebind(test_buf_a, sizeof(test_buf_a));
  HS_EXPECT_EQ(a.get_high_water_mark(), (size_t)0);
  HS_EXPECT_EQ(a.get_lifetime_high_water_mark(), deeper);

  a.reset_peak_tracking();
  HS_EXPECT_EQ(a.get_lifetime_high_water_mark(), (size_t)0);
}

/**
 * @brief Verifies reset() zeroes the offset but preserves the high-water mark.
 * @details Peak usage stays observable across resets.
 */
inline void test_arena_reset() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(100);
  size_t hwm = a.get_high_water_mark();
  a.reset();
  HS_EXPECT_EQ(a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(a.get_high_water_mark(), hwm);
}

/** @brief reset() rewinds to the reset floor; rebind() clears the floor. */
inline void test_arena_reset_floor() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(100);
  a.set_reset_floor();
  const size_t floor = a.get_offset();
  HS_EXPECT_EQ(a.get_reset_floor(), floor);
  a.allocate(50);
  a.reset();
  HS_EXPECT_EQ(a.get_offset(), floor);
  a.rebind(test_buf_a, sizeof(test_buf_a));
  HS_EXPECT_EQ(a.get_reset_floor(), (size_t)0);
  a.allocate(10);
  a.reset();
  HS_EXPECT_EQ(a.get_offset(), (size_t)0);
}

/**
 * @brief Verifies set_offset() rewinds the arena to a previously saved offset
 *        (manual scratch).
 */
inline void test_arena_set_offset() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(256);
  size_t saved = a.get_offset();
  a.allocate(128);
  HS_EXPECT_TRUE(a.get_offset() > saved);
  a.set_offset(saved);
  HS_EXPECT_EQ(a.get_offset(), saved);
}

/**
 * @brief Verifies the legal boundary: an allocation that fills the arena
 *        exactly to capacity succeeds with in-range pointers.
 * @details Over-allocation HS_CHECK-traps inside allocate().
 */
inline void test_arena_fills_to_capacity() {
  uint8_t tiny[64];
  Arena a(tiny, sizeof(tiny));
  void *p = a.allocate(32, 1);
  HS_EXPECT_TRUE(p != nullptr);
  void *q = a.allocate(32, 1); // fills exactly to capacity
  HS_EXPECT_TRUE(q != nullptr);
  HS_EXPECT_EQ(a.get_offset(), sizeof(tiny));

  uintptr_t pa = reinterpret_cast<uintptr_t>(p);
  uintptr_t qa = reinterpret_cast<uintptr_t>(q);
  uintptr_t base = reinterpret_cast<uintptr_t>(tiny);
  HS_EXPECT_TRUE(pa >= base && pa < base + sizeof(tiny));
  HS_EXPECT_TRUE(qa >= base && qa < base + sizeof(tiny));
  HS_EXPECT_EQ(qa, pa + 32);
}

/**
 * @brief Verifies rebind() re-points the arena at fresh backing storage,
 *        resetting offset and high-water mark.
 * @details Subsequent allocations land in the new buffer.
 */
inline void test_arena_rebind() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(100);
  a.rebind(test_buf_b, sizeof(test_buf_b));
  HS_EXPECT_EQ(a.get_capacity(), sizeof(test_buf_b));
  HS_EXPECT_EQ(a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(a.get_high_water_mark(), (size_t)0);

  void *p = a.allocate(64);
  HS_EXPECT_TRUE(p != nullptr);
  uintptr_t addr = reinterpret_cast<uintptr_t>(p);
  uintptr_t base = reinterpret_cast<uintptr_t>(test_buf_b);
  HS_EXPECT_TRUE(addr >= base && addr < base + sizeof(test_buf_b));
}

/**
 * @brief Verifies reset_high_water_mark() drops the HWM to the current offset
 *        (re-baselining peak-usage measurement mid-run).
 */
inline void test_arena_reset_high_water_mark() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(500);
  a.set_offset(100);
  a.reset_high_water_mark();
  HS_EXPECT_EQ(a.get_high_water_mark(), (size_t)100);
}

/**
 * @brief Verifies reset() and rebind() each bump the debug-only generation
 *        counter that backs ArenaVector's stale-binding detection.
 * @details Generation tracking is available only without NDEBUG.
 */
#ifndef NDEBUG
inline void test_arena_generation_bumps() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  uint32_t g0 = a.get_generation();
  a.reset();
  uint32_t g1 = a.get_generation();
  HS_EXPECT_TRUE(g1 > g0);

  a.rebind(test_buf_b, sizeof(test_buf_b));
  uint32_t g2 = a.get_generation();
  HS_EXPECT_TRUE(g2 > g1);
}
#endif

/**
 * @brief Verifies covers() reports a byte region live until the arena is
 *        rewound below it, backing ArenaSpan's rewind-staleness detection.
 * @details Debug builds only: covers() is `#ifndef NDEBUG`. A set_offset()
 *          rewind reclaims bytes without bumping the generation.
 */
#ifndef NDEBUG
inline void test_arena_covers() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(32); // live storage below the mark
  size_t mark = a.get_offset();
  void *p = a.allocate(64); // borrowed region lives above the mark
  HS_EXPECT_TRUE(a.covers(p, 64));

  a.allocate(64); // further allocations above p leave it covered
  HS_EXPECT_TRUE(a.covers(p, 64));

  a.set_offset(mark); // rewind below p reclaims its bytes
  HS_EXPECT_FALSE(a.covers(p, 64));
}
#endif

/**
 * @brief Verifies reclaimed_since() keeps reporting a rewind after fresh
 *        allocations re-cover the reclaimed bytes, where covers() goes blind.
 * @details Debug builds only, like the stamps it reads. A rewind that stops
 *          above a block must stay silent, and a later shallower rewind must
 *          not mask an earlier deeper rewind that freed the block.
 */
#ifndef NDEBUG
inline void test_arena_reclaimed_since() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(32);
  HS_EXPECT_EQ(a.get_rewind_floor(), SIZE_MAX);
  const auto initial_seq = a.get_rewind_seq();
  a.set_offset(a.get_offset());
  {
    ScratchScope empty(a);
  }
  HS_EXPECT_EQ(a.get_rewind_floor(), SIZE_MAX);
  HS_EXPECT_EQ(a.get_rewind_seq(), initial_seq);
  size_t mark = a.get_offset();
  uint64_t seq_at_birth = a.get_rewind_seq();
  void *p = a.allocate(64);
  HS_EXPECT_FALSE(a.reclaimed_since(p, 64, seq_at_birth));

  a.set_offset(mark);
  HS_EXPECT_EQ(a.get_rewind_floor(), mark);
  HS_EXPECT_EQ(a.get_rewind_seq(), initial_seq + 1);
  HS_EXPECT_TRUE(a.reclaimed_since(p, 64, seq_at_birth));

  // A new owner takes the same bytes: covers() calls the region live again.
  a.allocate(128);
  HS_EXPECT_TRUE(a.covers(p, 64));
  HS_EXPECT_TRUE(a.reclaimed_since(p, 64, seq_at_birth));

  // A block handed out after that rewind, then a rewind that stops above it.
  uint64_t seq_after = a.get_rewind_seq();
  void *q = a.allocate(64);
  size_t above_q = a.get_offset();
  a.allocate(64);
  a.set_offset(above_q);
  HS_EXPECT_FALSE(a.reclaimed_since(q, 64, seq_after));

  // A rewind that frees a block without dropping below the floor an earlier,
  // deeper rewind already set: the floor alone cannot see it.
  size_t floor_deep = a.get_rewind_floor();
  uint64_t seq_deep = a.get_rewind_seq();
  void *r = a.allocate(64);
  size_t below_r_end = a.get_offset() - 16;
  a.allocate(64);
  a.set_offset(below_r_end);
  HS_EXPECT_EQ(a.get_rewind_floor(), floor_deep);
  HS_EXPECT_TRUE(a.reclaimed_since(r, 64, seq_deep));

  a.set_offset(0);
  const uint64_t birth = a.get_rewind_seq();
  void *b = a.allocate(32);
  a.set_offset(0);
  a.allocate(80);
  a.set_offset(60);
  HS_EXPECT_TRUE(a.reclaimed_since(b, 32, birth));

  a.reset();
  HS_EXPECT_EQ(a.get_rewind_floor(), SIZE_MAX);
}

/** @brief Reset preserves rewind records for retained bytes. */
inline void test_arena_retains_floor_rewind_history() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  const uint64_t old_birth = a.get_rewind_seq();
  const void *old = a.allocate(100, 1);
  a.set_offset(0);
  const uint64_t retained_birth = a.get_rewind_seq();
  const void *retained = a.allocate(100, 1);
  HS_EXPECT_EQ(retained, old);
  a.set_reset_floor();

  const void *temporary = a.allocate(32, 1);
  a.set_offset(a.get_reset_floor());
  a.reset();

  HS_EXPECT_TRUE(a.reclaimed_since(old, 100, old_birth));
  HS_EXPECT_FALSE(a.reclaimed_since(retained, 100, retained_birth));
  HS_EXPECT_FALSE(a.reclaimed_since(temporary, 32, retained_birth));
}

/**
 * @brief Verifies repeated rewinds to one mark replace its history entry
 *        rather than accumulating past the history capacity.
 */
inline void test_arena_repeated_rewind_to_same_mark() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(32);
  const size_t mark = a.get_offset();
  for (size_t i = 0; i <= Arena::rewind_history_capacity(); ++i) {
    a.allocate(16);
    a.set_offset(mark);
  }
  HS_EXPECT_EQ(a.get_offset(), mark);
  HS_EXPECT_EQ(a.get_rewind_floor(), mark);
}
#endif

/**
 * @brief Verifies configure_arenas() repartitions the global block into three
 *        arenas of exactly the requested sizes, packed contiguously and
 *        non-overlapping within the block.
 * @details Restores the default split on exit.
 */
inline void test_configure_arenas_repartition() {
  static_assert(ArenaSplit{320, 192}.persistent(1024) == 512);
  static_assert(ArenaSplit{0, 0}.persistent(1024) == 1024);

  constexpr size_t P = 60 * 1024;
  constexpr size_t A = 8 * 1024;
  constexpr size_t B = 4 * 1024;
  static_assert(
      P % alignof(std::max_align_t) == 0 &&
          A % alignof(std::max_align_t) == 0 &&
          B % alignof(std::max_align_t) == 0,
      "test sizes must be max_align multiples for the contiguity check");
  static_assert(P + A + B <= GLOBAL_ARENA_SIZE,
                "test split must fit the block");

  configure_arenas(P, A, B);

  HS_EXPECT_EQ(persistent_arena.get_capacity(), P);
  HS_EXPECT_EQ(scratch_arena_a.get_capacity(), A);
  HS_EXPECT_EQ(scratch_arena_b.get_capacity(), B);
  HS_EXPECT_EQ(persistent_arena.get_offset(), (size_t)0);
  HS_EXPECT_EQ(scratch_arena_a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(scratch_arena_b.get_offset(), (size_t)0);

  // 1-byte align-1 allocation returns the arena base (zero padding -> buffer+0).
  auto *pbase = static_cast<uint8_t *>(persistent_arena.allocate(1, 1));
  auto *abase = static_cast<uint8_t *>(scratch_arena_a.allocate(1, 1));
  auto *bbase = static_cast<uint8_t *>(scratch_arena_b.allocate(1, 1));

  HS_EXPECT_EQ(abase, pbase + P);
  HS_EXPECT_EQ(bbase, abase + A);
  HS_EXPECT_TRUE(bbase + B <= pbase + GLOBAL_ARENA_SIZE);

  configure_arenas_default();
  HS_EXPECT_EQ(persistent_arena.get_capacity(), DEFAULT_PERSISTENT_SIZE);
  HS_EXPECT_EQ(scratch_arena_a.get_capacity(), DEFAULT_SCRATCH_A_SIZE);
  HS_EXPECT_EQ(scratch_arena_b.get_capacity(), DEFAULT_SCRATCH_B_SIZE);
}

/** @brief Unaligned partitions preserve capacities and align each arena base. */
inline void test_configure_arenas_unaligned_sizes() {
  constexpr size_t P = 60 * 1024 + 1;
  constexpr size_t A = 8 * 1024 + 1;
  constexpr size_t B = 4 * 1024;
  constexpr size_t ALIGN = alignof(std::max_align_t);
  configure_arenas(P, A, B);
  HS_EXPECT_EQ(persistent_arena.get_capacity(), P);
  HS_EXPECT_EQ(scratch_arena_a.get_capacity(), A);
  HS_EXPECT_EQ(scratch_arena_b.get_capacity(), B);
  auto *pbase = static_cast<uint8_t *>(persistent_arena.allocate(1, 1));
  auto *abase = static_cast<uint8_t *>(scratch_arena_a.allocate(1, 1));
  auto *bbase = static_cast<uint8_t *>(scratch_arena_b.allocate(1, 1));
  HS_EXPECT_EQ(abase, pbase + ((P + ALIGN - 1) & ~(ALIGN - 1)));
  HS_EXPECT_EQ(bbase, abase + ((A + ALIGN - 1) & ~(ALIGN - 1)));
  HS_EXPECT_EQ(reinterpret_cast<uintptr_t>(abase) % ALIGN, size_t(0));
  HS_EXPECT_EQ(reinterpret_cast<uintptr_t>(bbase) % ALIGN, size_t(0));
  configure_arenas_default();
}

/**
 * @brief Verifies resplit_arenas() rebases the scratch arenas while the
 *        persistent arena keeps its base, offset, and live content.
 * @details The windowed high-water rebases to the live offset and the
 *          discarded window folds into the lifetime peak. Restores the default
 *          split on exit.
 */
inline void test_resplit_arenas_preserves_persistent() {
  constexpr size_t P0 = 48 * 1024, A0 = 8 * 1024, B0 = 8 * 1024;
  constexpr size_t P1 = 32 * 1024, A1 = 16 * 1024, B1 = 12 * 1024;
  static_assert(P1 % alignof(std::max_align_t) == 0 &&
                    A1 % alignof(std::max_align_t) == 0 &&
                    B1 % alignof(std::max_align_t) == 0,
                "resplit sizes must be max_align multiples for the base check");
  static_assert(P0 + A0 + B0 <= GLOBAL_ARENA_SIZE &&
                    P1 + A1 + B1 <= GLOBAL_ARENA_SIZE,
                "both splits must fit the block");

  configure_arenas(P0, A0, B0);
  auto *live = static_cast<uint8_t *>(persistent_arena.allocate(1024, 1));
  memset(live, 0x3C, 1024);
  persistent_arena.allocate(1024, 1);
  persistent_arena.set_offset(1024); // high-water 2048 above the live offset
  HS_EXPECT_EQ(persistent_arena.get_high_water_mark(), (size_t)2048);

  struct SplitObservation {
    size_t capacity = 0;
    size_t peak = 0;
  } observed;
  observe_arena_splits(
      [](void *context) {
        *static_cast<SplitObservation *>(context) = {
            persistent_arena.get_capacity(),
            persistent_arena.get_high_water_mark()};
      },
      &observed);
  resplit_arenas(P1, A1, B1);

  HS_EXPECT_EQ(observed.capacity, P0);
  HS_EXPECT_EQ(observed.peak, (size_t)2048);
  HS_EXPECT_EQ(persistent_arena.get_capacity(), P1);
  HS_EXPECT_EQ(persistent_arena.get_offset(), (size_t)1024);
  HS_EXPECT_EQ(persistent_arena.get_high_water_mark(), (size_t)1024);
  HS_EXPECT_EQ(persistent_arena.get_lifetime_high_water_mark(), (size_t)2048);
  HS_EXPECT_EQ((int)live[0], 0x3C);
  HS_EXPECT_EQ((int)live[1023], 0x3C);
  HS_EXPECT_EQ(scratch_arena_a.get_capacity(), A1);
  HS_EXPECT_EQ(scratch_arena_b.get_capacity(), B1);
  HS_EXPECT_EQ(scratch_arena_a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(scratch_arena_b.get_offset(), (size_t)0);

  // 1-byte align-1 allocations return base+offset (zero padding).
  auto *next = static_cast<uint8_t *>(persistent_arena.allocate(1, 1));
  auto *abase = static_cast<uint8_t *>(scratch_arena_a.allocate(1, 1));
  auto *bbase = static_cast<uint8_t *>(scratch_arena_b.allocate(1, 1));
  HS_EXPECT_EQ(next, live + 1024);
  HS_EXPECT_EQ(abase, live + P1);
  HS_EXPECT_EQ(bbase, abase + A1);

  configure_arenas_default();
  observe_arena_splits(nullptr, nullptr);
  HS_EXPECT_EQ(observed.capacity, P1);
  HS_EXPECT_EQ(observed.peak, (size_t)1025);
  HS_EXPECT_EQ(persistent_arena.get_capacity(), DEFAULT_PERSISTENT_SIZE);
  HS_EXPECT_EQ(scratch_arena_a.get_capacity(), DEFAULT_SCRATCH_A_SIZE);
  HS_EXPECT_EQ(scratch_arena_b.get_capacity(), DEFAULT_SCRATCH_B_SIZE);
}

/** Counters the ArenaResetHook probes bump. */
namespace reset_hook_probe {
inline int outer_calls = 0;
inline int inner_calls = 0;
inline void bump_outer() { ++outer_calls; }
inline void bump_inner() { ++inner_calls; }
inline size_t observed_capacity = 0;
inline size_t observed_offset = 0;
inline void record_state() {
  ++outer_calls;
  observed_capacity = persistent_arena.get_capacity();
  observed_offset = persistent_arena.get_offset();
}
} // namespace reset_hook_probe

/**
 * @brief Verifies ArenaResetHook registers on construction, dispatches every
 *        registered handler, and unlinks itself on destruction.
 * @details The registry is intrusive and its head is private, so registration
 *          is observable only through run_all().
 */
inline void test_arena_reset_hook_dispatch_and_unlink() {
  using namespace reset_hook_probe;
  outer_calls = 0;
  inner_calls = 0;
  {
    ArenaResetHook outer(bump_outer);
    ArenaResetHook::run_all();
    HS_EXPECT_EQ(outer_calls, 1);
    HS_EXPECT_EQ(inner_calls, 0);
    {
      ArenaResetHook inner(bump_inner);
      ArenaResetHook::run_all();
      HS_EXPECT_EQ(outer_calls, 2);
      HS_EXPECT_EQ(inner_calls, 1);
    }
    ArenaResetHook::run_all();
    HS_EXPECT_EQ(outer_calls, 3);
    HS_EXPECT_EQ(inner_calls, 1);
  }
  ArenaResetHook::run_all();
  HS_EXPECT_EQ(outer_calls, 3);
  HS_EXPECT_EQ(inner_calls, 1);

  static std::optional<ArenaResetHook> self;
  static std::optional<ArenaResetHook> pending;
  ArenaResetHook survivor(bump_outer);
  pending.emplace(bump_inner);
  self.emplace([] {
    self.reset();
    pending.reset();
  });
  ArenaResetHook::run_all();
  HS_EXPECT_TRUE(!self && !pending);
  HS_EXPECT_EQ(outer_calls, 4);
  HS_EXPECT_EQ(inner_calls, 1);
}

/**
 * @brief Verifies configure_arenas() runs the hook list before it rebinds.
 * @details Restores the default split.
 */
inline void test_arena_reset_hook_runs_on_configure() {
  using namespace reset_hook_probe;
  outer_calls = 0;
  {
    const size_t previous_capacity = persistent_arena.get_capacity();
    ArenaResetHook hook(record_state);
    configure_arenas(48 * 1024, 8 * 1024, 8 * 1024);
    HS_EXPECT_EQ(outer_calls, 1);
    HS_EXPECT_EQ(observed_capacity, previous_capacity);
    configure_arenas_default();
    HS_EXPECT_EQ(outer_calls, 2);
    HS_EXPECT_EQ(observed_capacity, size_t{48 * 1024});
  }
  HS_EXPECT_EQ(persistent_arena.get_capacity(), DEFAULT_PERSISTENT_SIZE);
}

/**
 * @brief Verifies reset_persistent_arena() runs the hook list before rewinding.
 * @details A bare Arena::reset() does not run the registry.
 */
inline void test_reset_persistent_arena_runs_hooks() {
  using namespace reset_hook_probe;
  outer_calls = 0;
  {
    ArenaResetHook hook(record_state);
    persistent_arena.allocate_n<uint32_t>(16);
    const size_t previous_offset = persistent_arena.get_offset();
    reset_persistent_arena();
    HS_EXPECT_EQ(outer_calls, 1);
    HS_EXPECT_EQ(observed_offset, previous_offset);
    HS_EXPECT_EQ(persistent_arena.get_offset(), (size_t)0);
  }
}

// ============================================================================
// ArenaVector
// ============================================================================

/**
 * @brief Verifies a default-constructed vector is unbound: no arena, zero size
 *        and capacity.
 */
inline void test_arenavec_default_unbound() {
  ArenaVector<int> v;
  HS_EXPECT_FALSE(v.is_bound());
  HS_EXPECT_EQ(v.size(), (size_t)0);
  HS_EXPECT_EQ(v.capacity(), (size_t)0);
  HS_EXPECT_TRUE(v.is_empty());
  HS_EXPECT_EQ(v.empty(), v.is_empty());
}

/**
 * @brief Verifies bind() reserves fixed capacity from an arena and marks the
 *        vector bound.
 */
inline void test_arenavec_bind() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v;
  v.bind(a, 32);
  HS_EXPECT_TRUE(v.is_bound());
  HS_EXPECT_EQ(v.capacity(), (size_t)32);
  HS_EXPECT_EQ(v.size(), (size_t)0);
}

/**
 * @brief Verifies the (arena, capacity) constructor binds in one step.
 */
inline void test_arenavec_constructor_with_arena() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 16);
  HS_EXPECT_TRUE(v.is_bound());
  HS_EXPECT_EQ(v.capacity(), (size_t)16);
}

/**
 * @brief Verifies push_back() appends in order and operator[] reads elements
 *        back by index.
 */
inline void test_arenavec_push_back_indexing() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 8);
  for (int i = 0; i < 8; ++i)
    v.push_back(i * 10);
  HS_EXPECT_EQ(v.size(), (size_t)8);
  for (int i = 0; i < 8; ++i)
    HS_EXPECT_EQ(v[i], i * 10);
}

/**
 * @brief Verifies back() returns the most recently pushed element.
 */
inline void test_arenavec_back() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 4);
  v.push_back(1);
  HS_EXPECT_EQ(v.back(), 1);
  v.push_back(2);
  HS_EXPECT_EQ(v.back(), 2);
  v.push_back(3);
  HS_EXPECT_EQ(v.back(), 3);
}

/**
 * @brief Verifies emplace_back() constructs in place and returns a reference to
 *        the new element.
 */
inline void test_arenavec_emplace_back() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  struct Pair {
    int x;
    int y;
    Pair(int xx, int yy) : x(xx), y(yy) {}
  };
  ArenaVector<Pair> v(a, 4);
  Pair &ref = v.emplace_back(3, 4);
  HS_EXPECT_EQ(ref.x, 3);
  HS_EXPECT_EQ(ref.y, 4);
  HS_EXPECT_EQ(&ref, &v[0]);
  HS_EXPECT_EQ(v.size(), (size_t)1);
}

/** @brief Arena construction bypasses element allocation and address operators. */
inline void test_arena_element_placement() {
  struct Value {
    int value;
    explicit Value(int n = 0) : value(n) {}
    Value *operator&() = delete;
    static void *operator new(size_t) = delete;
  };
  Arena arena(test_buf_a, sizeof(test_buf_a));
  Value *zeros = arena.make_n<Value>(2);
  Value *indexed = arena.make_n_indexed<Value>(
      2, [](size_t i) { return Value(static_cast<int>(i)); });
  ArenaVector<Value> values(arena, 2);
  values.push_back(indexed[1]);
  values.emplace_back(7);
  HS_EXPECT_EQ(zeros[1].value, 0);
  HS_EXPECT_EQ(values[0].value, 1);
  HS_EXPECT_EQ(values[1].value, 7);
}

/**
 * @brief Verifies append_bulk() copies a contiguous run of elements and appends
 *        across calls.
 */
inline void test_arenavec_append_bulk() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 16);
  int src[5] = {10, 20, 30, 40, 50};
  v.append_bulk(src, 5);
  HS_EXPECT_EQ(v.size(), (size_t)5);
  for (int i = 0; i < 5; ++i)
    HS_EXPECT_EQ(v[i], src[i]);

  int more[3] = {60, 70, 80};
  v.append_bulk(more, 3);
  HS_EXPECT_EQ(v.size(), (size_t)8);
  HS_EXPECT_EQ(v[7], 80);
}

/**
 * @brief Verifies clear() resets size to zero while keeping the binding and
 *        capacity, so the vector can be refilled without re-allocating.
 */
inline void test_arenavec_clear() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 4);
  v.push_back(1);
  v.push_back(2);
  size_t cap = v.capacity();
  v.clear();
  HS_EXPECT_EQ(v.size(), (size_t)0);
  HS_EXPECT_EQ(v.capacity(), cap);
  HS_EXPECT_TRUE(v.is_bound());
  HS_EXPECT_TRUE(v.is_empty());

  v.push_back(99);
  HS_EXPECT_EQ(v[0], 99);
}

/**
 * @brief Verifies begin()/end() iterators and range-based for both visit every
 *        element.
 */
inline void test_arenavec_iteration() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 8);
  for (int i = 0; i < 5; ++i)
    v.push_back(i);

  int sum = 0;
  for (auto it = v.begin(); it != v.end(); ++it)
    sum += *it;
  HS_EXPECT_EQ(sum, 0 + 1 + 2 + 3 + 4);

  int count = 0;
  for (int x : v) {
    (void)x;
    ++count;
  }
  HS_EXPECT_EQ(count, 5);
}

/**
 * @brief Verifies move-construction transfers the data pointer (no copy) and
 *        leaves the source unbound and empty.
 */
inline void test_arenavec_move_construct() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> src(a, 4);
  src.push_back(7);
  src.push_back(8);
  int *src_data = src.data();

  ArenaVector<int> dst(std::move(src));
  HS_EXPECT_FALSE(src.is_bound());
  HS_EXPECT_EQ(src.size(), (size_t)0);
  HS_EXPECT_EQ(src.capacity(), (size_t)0);
  HS_EXPECT_TRUE(dst.is_bound());
  HS_EXPECT_EQ(dst.size(), (size_t)2);
  HS_EXPECT_EQ(dst.data(), src_data);
  HS_EXPECT_EQ(dst[0], 7);
  HS_EXPECT_EQ(dst[1], 8);
}

/**
 * @brief Verifies move-assignment likewise steals the source's storage and
 *        leaves it unbound.
 */
inline void test_arenavec_move_assign() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> src(a, 4);
  src.push_back(1);
  src.push_back(2);
  src.push_back(3);
  int *src_data = src.data();

  ArenaVector<int> dst;
  dst = std::move(src);
  HS_EXPECT_FALSE(src.is_bound());
  HS_EXPECT_TRUE(dst.is_bound());
  HS_EXPECT_EQ(dst.size(), (size_t)3);
  HS_EXPECT_EQ(dst.data(), src_data);
}

/**
 * @brief Verifies move-assignment onto a bound vector accounts the destination
 *        block it abandons, and that an unbound destination accounts nothing.
 */
inline void test_arenavec_move_assign_abandon_breadcrumb() {
  Arena a(test_buf_a, sizeof(test_buf_a));

  const size_t bytes_before = arena_vector_abandoned_bytes();
  const size_t count_before = arena_vector_abandon_count();

  ArenaVector<int> fresh(a, 4);
  ArenaVector<int> dst;
  dst = std::move(fresh);
  HS_EXPECT_EQ(arena_vector_abandoned_bytes(), bytes_before);
  HS_EXPECT_EQ(arena_vector_abandon_count(), count_before);

  ArenaVector<int> replacement(a, 2);
  dst = std::move(replacement);
  HS_EXPECT_EQ(arena_vector_abandoned_bytes(), bytes_before + 4 * sizeof(int));
  HS_EXPECT_EQ(arena_vector_abandon_count(), count_before + 1);

  // Self-move keeps the block, so it is not an abandonment.
  ArenaVector<int> *alias = &dst;
  dst = std::move(*alias);
  HS_EXPECT_EQ(arena_vector_abandon_count(), count_before + 1);
  HS_EXPECT_TRUE(dst.is_bound());
}

/**
 * @brief Verifies re-binding to a smaller-or-equal capacity reuses the existing
 *        block (same data pointer, original capacity retained) and only resets
 *        the size.
 */
inline void test_arenavec_rebind_reuses() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 16);
  v.push_back(42);
  int *data_before = v.data();

  v.bind(a, 8);
  HS_EXPECT_EQ(v.size(), (size_t)0);
  HS_EXPECT_EQ(v.capacity(), (size_t)16);
  HS_EXPECT_EQ(v.data(), data_before);
}

/**
 * @brief Verifies re-binding to a LARGER capacity is a supported grow.
 * @details It allocates a fresh block, abandoning the old one until the next
 *          arena reset.
 */
inline void test_arenavec_rebind_grows() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 8);
  v.push_back(7);
  int *data_before = v.data();
  const size_t bytes_before = arena_vector_abandoned_bytes();
  const size_t count_before = arena_vector_abandon_count();

  v.bind(a, 32);
  HS_EXPECT_EQ(v.size(), (size_t)0);
  HS_EXPECT_EQ(v.capacity(), (size_t)32);
  HS_EXPECT_NE(v.data(), data_before);
  HS_EXPECT_EQ(arena_vector_abandoned_bytes(), bytes_before + 8 * sizeof(int));
  HS_EXPECT_EQ(arena_vector_abandon_count(), count_before + 1);
}

/** @brief Pins the block stamp's reset and rewind lifetime checks. */
#ifndef NDEBUG
inline void test_arena_block_stamp_reset_and_rewind() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaBlockStamp stamp;
  stamp.record(a);
  HS_EXPECT_FALSE(stamp.arena_reset());
  a.reset();
  HS_EXPECT_TRUE(stamp.arena_reset());
  a.allocate(16);
  a.set_offset(0);
  stamp.record(a);
  HS_EXPECT_FALSE(stamp.arena_reset());
  void *block = a.allocate(64);
  HS_EXPECT_FALSE(stamp.block_reissued(block, 64));
  HS_EXPECT_TRUE(stamp.block_alive(block, 64));
  HS_EXPECT_FALSE(stamp.block_uncovered(block, 64));
  a.set_offset(0);
  HS_EXPECT_TRUE(stamp.block_uncovered(block, 64));
  a.allocate(128);
  HS_EXPECT_FALSE(stamp.block_uncovered(block, 64));
  HS_EXPECT_TRUE(stamp.block_reissued(block, 64));
  HS_EXPECT_FALSE(stamp.block_alive(block, 64));
  HS_EXPECT_FALSE(stamp.block_reissued(static_cast<uint8_t *>(block) + 32, 0));

  // A reset clears the rewind history, so only the generation sees the reuse.
  a.reset();
  stamp.record(a);
  void *fresh = a.allocate(64);
  a.reset();
  a.allocate(128);
  HS_EXPECT_FALSE(stamp.block_uncovered(fresh, 64));
  HS_EXPECT_FALSE(stamp.block_reissued(fresh, 64));
  HS_EXPECT_FALSE(stamp.block_alive(fresh, 64));
}

/** @brief Blocks below the reset floor outlive reset(); blocks above do not. */
inline void test_arena_block_stamp_reset_floor() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaBlockStamp stamp;
  stamp.record(a);
  void *kept = a.allocate(64);
  a.set_reset_floor();
  void *dropped = a.allocate(64);
  a.reset();
  a.allocate(64);
  HS_EXPECT_TRUE(stamp.block_alive(kept, 64));
  HS_EXPECT_FALSE(stamp.block_alive(dropped, 64));
  HS_EXPECT_FALSE(stamp.reset_past(kept, 0));
  HS_EXPECT_TRUE(stamp.reset_past(dropped, 0));

  a.rebind(test_buf_a, sizeof(test_buf_a));
  a.allocate(128);
  a.set_reset_floor();
  HS_EXPECT_FALSE(stamp.block_alive(kept, 64));
}

/** @brief Vectors and spans below the reset floor survive arena resets. */
inline void test_arenavec_reset_floor() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 4);
  v.push_back(42);
  ArenaSpan<int> before(v);
  ArenaVector<int> empty(a, 4);
  ArenaSpan<int> empty_before(empty);
  a.set_reset_floor();
  a.reset();
  HS_EXPECT_EQ(v[0], 42);
  HS_EXPECT_EQ(before[0], 42);
  HS_EXPECT_EQ(ArenaSpan<int>(v).size(), size_t(1));
  HS_EXPECT_TRUE(empty_before.empty());
  HS_EXPECT_TRUE(ArenaSpan<int>(empty).empty());
  v.bind(a, 4);
  v.push_back(7);
  HS_EXPECT_EQ(v[0], 7);
}
#endif

/**
 * @brief Verifies a zero-capacity binding owns no arena storage.
 */
inline void test_arenavec_zero_capacity() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 0);
  HS_EXPECT_TRUE(v.is_bound());
  HS_EXPECT_EQ(v.capacity(), (size_t)0);
  HS_EXPECT_TRUE(v.is_empty());

  a.reset();
  v.clear();
  HS_EXPECT_TRUE(v.data() == nullptr);

  const size_t bytes_before = arena_vector_abandoned_bytes();
  const size_t count_before = arena_vector_abandon_count();
  v.bind(a, 12);
  HS_EXPECT_EQ(arena_vector_abandoned_bytes(), bytes_before);
  HS_EXPECT_EQ(arena_vector_abandon_count(), count_before);
  v.push_back(42);
  HS_EXPECT_EQ(v[0], 42);
}

// ============================================================================
// ArenaSpan
// ============================================================================

/**
 * @brief Verifies a default span is empty: null data, zero size,
 *        begin() == end().
 */
inline void test_arenaspan_default() {
  ArenaSpan<int> sp;
  HS_EXPECT_EQ(sp.size(), (size_t)0);
  HS_EXPECT_TRUE(sp.is_empty());
  HS_EXPECT_EQ(sp.empty(), sp.is_empty());
  HS_EXPECT_TRUE(sp.data() == nullptr);
  HS_EXPECT_EQ(sp.begin(), sp.end());
}

/**
 * @brief Verifies a span built from a vector aliases its storage (same data
 *        pointer and size) and supports indexing and iteration.
 */
inline void test_arenaspan_from_vector() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> v(a, 4);
  v.push_back(11);
  v.push_back(22);
  v.push_back(33);

  ArenaSpan<int> sp(v);
  HS_EXPECT_EQ(sp.size(), (size_t)3);
  HS_EXPECT_FALSE(sp.is_empty());
  HS_EXPECT_EQ(sp.empty(), sp.is_empty());
  HS_EXPECT_EQ(sp.data(), v.data());
  HS_EXPECT_EQ(sp[0], 11);
  HS_EXPECT_EQ(sp[1], 22);
  HS_EXPECT_EQ(sp[2], 33);

  int sum = 0;
  for (int x : sp)
    sum += x;
  HS_EXPECT_EQ(sum, 66);
}

#ifndef NDEBUG
/** @brief Growth, reuse and clear invalidate spans. Clearing unbound storage is safe. */
inline void test_arenaspan_source_rebind_generation() {
  Arena arena(test_buf_a, sizeof(test_buf_a));
  ArenaVector<int> source(arena, 4);
  source.push_back(17);
  ArenaSpan<int> before_reuse(source);
  HS_EXPECT_EQ(before_reuse.debug_binding_generation(),
               source.debug_binding_generation());
  source.bind(arena, 4);
  source.push_back(23);
  HS_EXPECT_NE(before_reuse.debug_binding_generation(),
               source.debug_binding_generation());
  ArenaSpan<int> before_growth(source);
  HS_EXPECT_EQ(before_growth.debug_binding_generation(),
               source.debug_binding_generation());
  source.bind(arena, 8);
  source.push_back(31);
  HS_EXPECT_NE(before_growth.debug_binding_generation(),
               source.debug_binding_generation());
  ArenaSpan<int> current(source);
  HS_EXPECT_EQ(current.debug_binding_generation(),
               source.debug_binding_generation());
  HS_EXPECT_EQ(current[0], 31);
  source.clear();
  source.push_back(47);
  HS_EXPECT_NE(current.debug_binding_generation(),
               source.debug_binding_generation());
  ArenaSpan<int> after_clear(source);
  HS_EXPECT_EQ(after_clear.debug_binding_generation(),
               source.debug_binding_generation());
  HS_EXPECT_EQ(after_clear[0], 47);
  ArenaSpan<int> before_move(source);
  const auto source_generation = source.debug_binding_generation();
  ArenaVector<int> moved;
  moved = std::move(source);
  HS_EXPECT_EQ(before_move.debug_binding_generation(), source_generation);
  HS_EXPECT_EQ(before_move.debug_binding_generation(),
               source.debug_binding_generation());
  HS_EXPECT_EQ(before_move[0], 47);
  source.bind(arena, 2);
  HS_EXPECT_NE(before_move.debug_binding_generation(),
               source.debug_binding_generation());
  HS_EXPECT_EQ(moved[0], 47);
  Arena other_arena(test_buf_b, sizeof(test_buf_b));
  ArenaVector<int> replaced(arena, 4);
  replaced.push_back(53);
  ArenaSpan<int> before_replace(replaced);
  replaced = ArenaVector<int>{};
  HS_EXPECT_NE(before_replace.debug_binding_generation(),
               replaced.debug_binding_generation());
  replaced.bind(other_arena, 4);
  HS_EXPECT_NE(before_replace.debug_binding_generation(),
               replaced.debug_binding_generation());

  ArenaVector<int> unbound;
  unbound.clear();
  HS_EXPECT_TRUE(unbound.empty());
}
#endif

// ============================================================================
// ScratchScope
// ============================================================================

/**
 * @brief Verifies a ScratchScope rolls the arena offset back to its entry value
 *        on destruction.
 */
inline void test_scratch_basic_restore() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  a.allocate(256);
  size_t before = a.get_offset();
  {
    ScratchScope s(a);
    s.get_arena().allocate(1024);
    HS_EXPECT_TRUE(a.get_offset() > before);
  }
  HS_EXPECT_EQ(a.get_offset(), before);
}

/**
 * @brief Verifies nested scopes unwind in LIFO order, each restoring its own
 *        entry offset.
 */
inline void test_scratch_nested() {
  Arena a(test_buf_a, sizeof(test_buf_a));
  size_t l0 = a.get_offset();
  {
    ScratchScope s1(a);
    a.allocate(512);
    size_t l1 = a.get_offset();
    {
      ScratchScope s2(a);
      a.allocate(1024);
      HS_EXPECT_TRUE(a.get_offset() > l1);
    }
    HS_EXPECT_EQ(a.get_offset(), l1);
  }
  HS_EXPECT_EQ(a.get_offset(), l0);
}

// ============================================================================
// Persist<T> — Cloneable evacuator
// ============================================================================

/**
 * @brief Minimal Cloneable payload for the Persist<T> tests: an arena-backed
 *        vector plus a scalar.
 * @details clone() is the evacuator hook Persist calls to deep-copy the payload
 *          into another arena.
 */
struct TestPayload {
  ArenaVector<int> data; /**< Arena-backed element storage. */
  int summary = 0;       /**< Scalar field copied verbatim by clone(). */

  /**
   * @brief Default-constructs an empty payload (unbound vector, zero summary).
   */
  TestPayload() = default;
  /**
   * @brief Move-constructs from another payload, stealing its storage.
   * @param other Source payload, left in a valid moved-from state.
   */
  TestPayload(TestPayload &&other) noexcept = default;
  /**
   * @brief Move-assigns from another payload, stealing its storage.
   * @param other Source payload, left in a valid moved-from state.
   * @return Reference to this payload.
   */
  TestPayload &operator=(TestPayload &&other) noexcept = default;

  /**
   * @brief Deep-copies src into dst, allocating dst's storage from arena.
   * @param src Source payload to copy from.
   * @param dst Destination payload to populate.
   * @param arena Arena that backs dst's freshly bound storage.
   */
  static void clone(const TestPayload &src, TestPayload &dst, Arena &arena) {
    dst.data.bind(arena, src.data.size());
    for (size_t i = 0; i < src.data.size(); ++i)
      dst.data.push_back(src.data[i]);
    dst.summary = src.summary;
  }
};

/**
 * @brief Verifies Persist evacuates the live payload to a scratch arena,
 *        survives a destructive reset of the persistent arena, and rebuilds the
 *        payload from the backup on scope exit.
 */
inline void test_persist_restores_target() {
  Arena persistent(test_buf_a, sizeof(test_buf_a));
  Arena scratch(test_buf_b, sizeof(test_buf_b));

  TestPayload live;
  live.data.bind(persistent, 4);
  live.data.push_back(7);
  live.data.push_back(11);
  live.data.push_back(13);
  live.summary = 99;

  {
    Persist<TestPayload> p(live, scratch, persistent);
    // Simulate a destructive operation on persistent.
    persistent.reset();
    live = TestPayload();
    HS_EXPECT_EQ(live.data.size(), (size_t)0);
    HS_EXPECT_EQ(live.summary, 0);
  }

  HS_EXPECT_EQ(live.data.size(), (size_t)3);
  HS_EXPECT_EQ(live.data[0], 7);
  HS_EXPECT_EQ(live.data[1], 11);
  HS_EXPECT_EQ(live.data[2], 13);
  HS_EXPECT_EQ(live.summary, 99);
}

/**
 * @brief Verifies Persist's embedded ScratchScope rolls the scratch arena's
 *        offset back to its pre-evacuation value, so the backup leaves no
 *        permanent footprint.
 */
inline void test_persist_scratch_offset_restored() {
  Arena persistent(test_buf_a, sizeof(test_buf_a));
  Arena scratch(test_buf_b, sizeof(test_buf_b));

  TestPayload live;
  live.data.bind(persistent, 2);
  live.data.push_back(1);
  live.summary = 5;

  size_t scratch_before = scratch.get_offset();
  {
    Persist<TestPayload> p(live, scratch, persistent);
    HS_EXPECT_TRUE(scratch.get_offset() > scratch_before);
    persistent.reset();
    live = TestPayload();
  }
  // The Persist<>'s embedded ScratchScope must roll scratch back.
  HS_EXPECT_EQ(scratch.get_offset(), scratch_before);
}

/**
 * @brief Verifies compaction restores a survivor intact at a relocated
 *        address after the compacted data, without clobbering it.
 */
inline void test_persist_compaction_relocates_survivor() {
  Arena persistent(test_buf_a, sizeof(test_buf_a));
  Arena scratch(test_buf_b, sizeof(test_buf_b));

  // A large junk block first pushes the survivor to a high base address.
  ArenaVector<int> junk;
  junk.bind(persistent, 256);
  for (int i = 0; i < 256; ++i)
    junk.push_back(i);

  TestPayload live;
  live.data.bind(persistent, 3);
  live.data.push_back(100);
  live.data.push_back(200);
  live.data.push_back(300);
  live.summary = 42;
  const int *base_before = &live.data[0];

  ArenaVector<int> compacted_other;
  {
    Persist<TestPayload> p(live, scratch, persistent);
    persistent.reset(); // free junk + survivor
    live = TestPayload();
    compacted_other.bind(persistent, 2);
    compacted_other.push_back(7);
    compacted_other.push_back(8);
  } // ~Persist clones the backup into persistent AFTER compacted_other

  HS_EXPECT_EQ(live.data.size(), (size_t)3);
  HS_EXPECT_EQ(live.data[0], 100);
  HS_EXPECT_EQ(live.data[1], 200);
  HS_EXPECT_EQ(live.data[2], 300);
  HS_EXPECT_EQ(live.summary, 42);
  HS_EXPECT_TRUE(&live.data[0] != base_before);
  HS_EXPECT_TRUE(live.data.data() >=
                 compacted_other.data() + compacted_other.size());
  const auto *survivor_begin =
      reinterpret_cast<const uint8_t *>(live.data.data());
  const auto *survivor_end =
      reinterpret_cast<const uint8_t *>(live.data.data() + live.data.size());
  HS_EXPECT_TRUE(survivor_begin >= test_buf_a);
  HS_EXPECT_TRUE(survivor_end <= test_buf_a + sizeof(test_buf_a));
  HS_EXPECT_EQ(compacted_other.size(), (size_t)2);
  HS_EXPECT_EQ(compacted_other[0], 7);
  HS_EXPECT_EQ(compacted_other[1], 8);
}

alignas(std::max_align_t) inline uint8_t gen_target_buf[8 * 1024];

/**
 * @brief Forwards arenas, arguments and results, begins with empty scratch,
 * restores scratch offsets and retains target allocations.
 */
inline void test_generate_lifecycle_and_forwarding() {
  Arena target(gen_target_buf, sizeof(gen_target_buf));

  scratch_arena_a.reset();
  scratch_arena_a.allocate(123);
  scratch_arena_b.reset();
  scratch_arena_b.allocate(456);
  HS_EXPECT_GT(scratch_arena_a.get_offset(), (size_t)0);
  HS_EXPECT_GT(scratch_arena_b.get_offset(), (size_t)0);

  Arena *seen_target = nullptr, *seen_a = nullptr, *seen_b = nullptr;
  size_t a_offset_in_fn = 999, b_offset_in_fn = 999;
  int captured_arg = 0;

  int result = hs::generate(
      target,
      [&](Arena &t, Arena &a, Arena &b, int arg) {
        seen_target = &t;
        seen_a = &a;
        seen_b = &b;
        a_offset_in_fn = a.get_offset();
        b_offset_in_fn = b.get_offset();
        captured_arg = arg;
        a.allocate(64);
        t.allocate(32);
        return 7;
      },
      42);

  HS_EXPECT_TRUE(seen_a == &scratch_arena_a);
  HS_EXPECT_TRUE(seen_b == &scratch_arena_b);
  HS_EXPECT_TRUE(seen_target == &target);

  HS_EXPECT_EQ(a_offset_in_fn, (size_t)0);
  HS_EXPECT_EQ(b_offset_in_fn, (size_t)0);

  HS_EXPECT_EQ(captured_arg, 42);
  HS_EXPECT_EQ(result, 7);

  HS_EXPECT_EQ(scratch_arena_a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(scratch_arena_b.get_offset(), (size_t)0);

  HS_EXPECT_EQ(target.get_offset(), (size_t)32);
}

/**
 * @brief Confirms sequential generate() calls accumulate target allocations
 *        while scratch is rolled back.
 */
inline void test_generate_sequential_target_accumulates() {
  Arena target(gen_target_buf, sizeof(gen_target_buf));

  (void)hs::generate(
      target,
      [](Arena &t, Arena &a, Arena &, int n) {
        a.allocate(100);
        for (int i = 0; i < n; ++i)
          t.allocate(16);
        return 0;
      },
      3);
  HS_EXPECT_EQ(target.get_offset(), (size_t)48);

  (void)hs::generate(
      target,
      [](Arena &t, Arena &, Arena &b, int n) {
        b.allocate(200);
        for (int i = 0; i < n; ++i)
          t.allocate(16);
        return 0;
      },
      2);
  HS_EXPECT_EQ(target.get_offset(), (size_t)80);

  HS_EXPECT_EQ(scratch_arena_a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(scratch_arena_b.get_offset(), (size_t)0);
}

/**
 * @brief Verifies reentrant generate() does not clobber the outer frame.
 * @details The inner call must stack its scratch above the outer frame's live
 * allocations.
 */
inline void test_generate_reentrant_nesting_does_not_clobber() {
  Arena target(gen_target_buf, sizeof(gen_target_buf));

  size_t outer_offset_after_inner = 999;
  size_t inner_start_offset = 999;
  uint8_t outer_value_after_inner = 0;

  (void)hs::generate(
      target,
      [&](Arena &t, Arena &a, Arena &, int) {
        uint8_t *outer = static_cast<uint8_t *>(a.allocate(64));
        outer[0] = 0xAB;
        const size_t outer_offset_before_inner = a.get_offset();

        (void)hs::generate(
            t,
            [&](Arena &, Arena &ia, Arena &, int) {
              inner_start_offset = ia.get_offset();
              uint8_t *inner = static_cast<uint8_t *>(ia.allocate(32));
              inner[0] =
                  0xCD; // would corrupt outer[0] if the arena had been reset
              return 0;
            },
            0);

        outer_value_after_inner = outer[0];
        outer_offset_after_inner = a.get_offset();
        HS_EXPECT_EQ(a.get_offset(), outer_offset_before_inner);
        return 0;
      },
      0);

  HS_EXPECT_EQ(inner_start_offset, (size_t)64);
  HS_EXPECT_EQ((int)outer_value_after_inner, 0xAB);
  HS_EXPECT_EQ(outer_offset_after_inner, (size_t)64);

  HS_EXPECT_EQ(scratch_arena_a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(scratch_arena_b.get_offset(), (size_t)0);
}

// --- Deep (multi-level) reentrant nesting -----------------------------------

inline constexpr int DEEP_LEVELS = 5;
inline size_t g_deep_a_entry[DEEP_LEVELS];

/**
 * @brief Recursive generate() body for the deep-nesting stress.
 * @details Each level stamps sentinels into level-sized scratch in both
 * arenas, recurses, then asserts its offsets and sentinels are unchanged.
 */
inline int gen_deep_level(Arena &t, Arena &a, Arena &b, int level,
                          int max_level) {
  const size_t a_sz = 16 * static_cast<size_t>(level + 1);
  const size_t b_sz = 8 * static_cast<size_t>(level + 1);
  g_deep_a_entry[level] = a.get_offset();

  uint8_t *am = static_cast<uint8_t *>(a.allocate(a_sz));
  uint8_t *bm = static_cast<uint8_t *>(b.allocate(b_sz));
  const uint8_t sentinel = static_cast<uint8_t>(0xA0 + level);
  am[0] = am[a_sz - 1] = sentinel;
  bm[0] = bm[b_sz - 1] = sentinel;
  const size_t a_after = a.get_offset();
  const size_t b_after = b.get_offset();

  if (level + 1 < max_level)
    (void)hs::generate(t, gen_deep_level, level + 1, max_level);

  HS_EXPECT_EQ(a.get_offset(), a_after);
  HS_EXPECT_EQ(b.get_offset(), b_after);
  HS_EXPECT_EQ((int)am[0], (int)sentinel);
  HS_EXPECT_EQ((int)am[a_sz - 1], (int)sentinel);
  HS_EXPECT_EQ((int)bm[0], (int)sentinel);
  HS_EXPECT_EQ((int)bm[b_sz - 1], (int)sentinel);
  return level;
}

/**
 * @brief Stress-tests the reentrant scratch protocol across many nested levels.
 * @details Each level stacks strictly above the previous level's live
 * high-water, and the outermost scope rolls both arenas back to empty.
 */
inline void test_generate_deep_nesting_stacks_and_unwinds() {
  Arena target(gen_target_buf, sizeof(gen_target_buf));
  for (int i = 0; i < DEEP_LEVELS; ++i)
    g_deep_a_entry[i] = 999;

  (void)hs::generate(target, gen_deep_level, 0, DEEP_LEVELS);

  HS_EXPECT_EQ(g_deep_a_entry[0], (size_t)0);
  for (int level = 1; level < DEEP_LEVELS; ++level)
    HS_EXPECT_GT(g_deep_a_entry[level], g_deep_a_entry[level - 1]);

  HS_EXPECT_EQ(scratch_arena_a.get_offset(), (size_t)0);
  HS_EXPECT_EQ(scratch_arena_b.get_offset(), (size_t)0);
}

// ============================================================================
// Runner
// ============================================================================

/**
 * @brief Runs every memory test case in this module.
 * @return The module failure count.
 */
inline int run_memory_tests() {
  hs_test::ModuleFixture fixture("memory");

  HS_RUN(test_arena_footprint_alignment);
  HS_RUN(test_arena_construction);
  HS_RUN(test_arena_basic_allocation);
  HS_RUN(test_arena_alignment);
  HS_RUN(test_arena_make_constructs);
  HS_RUN(test_arena_make_lifetime);
  HS_RUN(test_arena_make_n_indexed);
  HS_RUN(test_arena_make_n_value_initializes);
  HS_RUN(test_arena_high_water_mark);
  HS_RUN(test_arena_lifetime_high_water_mark);
  HS_RUN(test_arena_reset);
  HS_RUN(test_arena_reset_floor);
  HS_RUN(test_arena_set_offset);
  HS_RUN(test_arena_fills_to_capacity);
  HS_RUN(test_arena_rebind);
  HS_RUN(test_arena_reset_high_water_mark);
#ifndef NDEBUG
  HS_RUN(test_arena_generation_bumps);
  HS_RUN(test_arena_covers);
  HS_RUN(test_arena_reclaimed_since);
  HS_RUN(test_arena_retains_floor_rewind_history);
  HS_RUN(test_arena_repeated_rewind_to_same_mark);
#else
  skip_case("test_arena_generation_bumps", "requires debug arena tracking");
  skip_case("test_arena_covers", "requires debug arena tracking");
  skip_case("test_arena_reclaimed_since", "requires debug arena tracking");
  skip_case("test_arena_retains_floor_rewind_history",
            "requires debug arena tracking");
  skip_case("test_arena_repeated_rewind_to_same_mark",
            "requires debug arena tracking");
#endif
  HS_RUN(test_configure_arenas_repartition);
  HS_RUN(test_configure_arenas_unaligned_sizes);
  HS_RUN(test_resplit_arenas_preserves_persistent);
  HS_RUN(test_arena_reset_hook_dispatch_and_unlink);
  HS_RUN(test_arena_reset_hook_runs_on_configure);
  HS_RUN(test_reset_persistent_arena_runs_hooks);

  HS_RUN(test_arenavec_default_unbound);
  HS_RUN(test_arenavec_bind);
  HS_RUN(test_arenavec_constructor_with_arena);
  HS_RUN(test_arenavec_push_back_indexing);
  HS_RUN(test_arenavec_back);
  HS_RUN(test_arenavec_emplace_back);
  HS_RUN(test_arena_element_placement);
  HS_RUN(test_arenavec_append_bulk);
  HS_RUN(test_arenavec_clear);
  HS_RUN(test_arenavec_iteration);
  HS_RUN(test_arenavec_move_construct);
  HS_RUN(test_arenavec_move_assign);
  HS_RUN(test_arenavec_move_assign_abandon_breadcrumb);
  HS_RUN(test_arenavec_rebind_reuses);
  HS_RUN(test_arenavec_rebind_grows);
#ifndef NDEBUG
  HS_RUN(test_arena_block_stamp_reset_and_rewind);
  HS_RUN(test_arena_block_stamp_reset_floor);
  HS_RUN(test_arenavec_reset_floor);
#else
  skip_case("test_arena_block_stamp_reset_and_rewind",
            "requires debug arena tracking");
  skip_case("test_arena_block_stamp_reset_floor",
            "requires debug arena tracking");
  skip_case("test_arenavec_reset_floor", "requires debug arena tracking");
#endif
  HS_RUN(test_arenavec_zero_capacity);

  HS_RUN(test_arenaspan_default);
  HS_RUN(test_arenaspan_from_vector);
#ifndef NDEBUG
  HS_RUN(test_arenaspan_source_rebind_generation);
#else
  skip_case("test_arenaspan_source_rebind_generation",
            "requires debug arena tracking");
#endif

  HS_RUN(test_scratch_basic_restore);
  HS_RUN(test_scratch_nested);

  HS_RUN(test_persist_restores_target);
  HS_RUN(test_persist_scratch_offset_restored);
  HS_RUN(test_persist_compaction_relocates_survivor);

  HS_RUN(test_generate_lifecycle_and_forwarding);
  HS_RUN(test_generate_sequential_target_accumulates);
  HS_RUN(test_generate_reentrant_nesting_does_not_clobber);
  HS_RUN(test_generate_deep_nesting_stacks_and_unwinds);

  return fixture.result();
}

} // namespace memory_tests
} // namespace hs_test
