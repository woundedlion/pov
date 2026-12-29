/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

// Included by core/memory.h.

/**
 * @file arena.h
 * @brief Arena bump allocator and arena-vector abandon accounting.
 */

// ============================================================================
// Core Arena Allocator
// ============================================================================

/**
 * @brief Aligned byte extent of a sequence of arena allocations.
 * @details Seed bytes with the starting offset modulo alignof(std::max_align_t)
 * for an offset that is not max-aligned.
 */
struct ArenaFootprint {
  size_t bytes = 0; ///< Sequential aligned allocation extent.
  /** @brief Appends a typed allocation to the footprint.
   * @tparam T Tenant type.
   * @param count Number of elements. */
  template <typename T> constexpr void add(size_t count) {
    static_assert(alignof(T) <= alignof(std::max_align_t),
                  "arena footprint tenant exceeds arena-base alignment");
    bytes =
        (bytes + alignof(T) - 1) / alignof(T) * alignof(T) + count * sizeof(T);
  }
};

/**
 * @brief Records an ArenaVector block abandoned by a move-assignment or a grow.
 * @param bytes Size of the abandoned block.
 * @details Accumulates without logging.
 * @note Cumulative across every arena modulo the size_t range, with reclaims
 * not subtracted, so it is not a live-leak figure.
 */
HS_COLD void note_arena_vector_abandon(size_t bytes);

/**
 * @brief ArenaVector abandoned-byte count modulo the size_t range.
 * @return Abandoned bytes.
 */
FLASHMEM size_t arena_vector_abandoned_bytes();

/**
 * @brief ArenaVector abandon-event count modulo the size_t range.
 * @return Abandon events.
 */
FLASHMEM size_t arena_vector_abandon_count();

/**
 * @brief Logs an arena over-allocation then traps.
 * @param buffer Base of the arena's backing buffer.
 * @param size Bytes requested.
 * @param offset Live offset before the request.
 * @param padding Alignment padding the request needed.
 * @param capacity Arena capacity.
 * @details Also logs the ArenaVector abandon totals. Never returns.
 */
[[noreturn]] HS_COLD void arena_oom_trap(const void *buffer, size_t size,
                                         size_t offset, size_t padding,
                                         size_t capacity);

/**
 * @brief Bump allocator over a fixed caller-owned buffer.
 * @details Allocation advances the offset. reset() rewinds to the reset floor,
 * which defaults to zero. set_offset() rewinds to a saved mark. Over-allocation
 * traps.
 */
class Arena {
  uint8_t *buffer;
  size_t capacity;
  size_t offset;
  size_t high_water_mark;
  size_t lifetime_high_water_mark;
  size_t reset_floor = 0;
#ifndef NDEBUG
  uint32_t generation = 0;
  uint32_t floor_generation = 0;
  size_t rewind_floor = SIZE_MAX;
  uint64_t rewind_seq = 0;
  struct Rewind {
    uint64_t seq;
    size_t target;
  };
  static constexpr size_t REWIND_HISTORY_CAPACITY = 256;
  Rewind rewind_history[REWIND_HISTORY_CAPACITY]{};
  size_t rewind_history_size = 0;
#endif

public:
#ifndef NDEBUG
  /** @return Maximum retained arena rewind history entries. */
  static constexpr size_t rewind_history_capacity() {
    return REWIND_HISTORY_CAPACITY;
  }
#endif
  /**
   * @brief Constructs an arena whose capacity is the whole backing buffer.
   * @param buf Pointer to the backing buffer.
   * @param size Capacity of the buffer in bytes.
   */
  constexpr Arena(uint8_t *buf, size_t size)
      : buffer(buf), capacity(size), offset(0), high_water_mark(0),
        lifetime_high_water_mark(0) {}

  /**
   * @brief Non-copyable: a copy would alias one buffer under two independent
   * offsets, handing out overlapping allocations with no trap.
   */
  Arena(const Arena &) = delete;
  Arena &operator=(const Arena &) = delete;

  /**
   * @brief Bump-allocate `size` bytes aligned to `align`, advancing the offset.
   * @param size Number of bytes to allocate.
   * @param align Required alignment in bytes; defaults to max_align_t.
   * @return Pointer into the buffer for the allocated block.
   * @details Traps via arena_oom_trap() on over-allocation. Updates the
   * high-water mark. `size` must be > 0: a zero-size block would alias the next
   * allocation.
   */
  void *allocate(size_t size, size_t align = alignof(std::max_align_t)) {
    HS_CHECK(size > 0, "Arena::allocate: zero-size request");
    HS_CHECK(align != 0 && (align & (align - 1)) == 0,
             "Arena::allocate: alignment %lu is not a power of two",
             static_cast<unsigned long>(align));
    uintptr_t current = reinterpret_cast<uintptr_t>(buffer + offset);
    size_t padding = (align - (current % align)) % align;
    // Subtractive form: cannot wrap for a colossal `size`.
    if (padding > capacity - offset || size > capacity - offset - padding)
      arena_oom_trap(buffer, size, offset, padding, capacity);
    offset += padding;
    void *ptr = buffer + offset;
    offset += size;
    if (offset > high_water_mark)
      high_water_mark = offset;
    return ptr;
  }

  /**
   * @brief Bump-allocate storage for `n` elements of `T`, typed.
   * @tparam T Element type; sizes and aligns the block from the type.
   * @param n Element count (must be > 0, per allocate()).
   * @return Pointer to the block, cast to `T*`.
   * @details Does not construct the elements.
   */
  template <typename T> T *allocate_n(size_t n) {
    HS_CHECK(
        n <= SIZE_MAX / sizeof(T),
        "Arena::allocate_n element count overflows size_t: n=%lu sizeof(T)=%lu",
        static_cast<unsigned long>(n), static_cast<unsigned long>(sizeof(T)));
    return static_cast<T *>(allocate(n * sizeof(T), alignof(T)));
  }

  /**
   * @brief Allocates and constructs one object in arena storage.
   * @tparam T Object type.
   * @tparam Args Constructor argument types.
   * @param args Arguments forwarded to `T`'s constructor.
   * @return Pointer to the constructed object.
   * @details Arena reset and rewind do not run destructors. Callers that place
   * non-trivially destructible objects in an arena must end those lifetimes
   * explicitly before reclaiming their storage.
   */
  template <typename T, typename... Args> T *make(Args &&...args) {
    return ::new (static_cast<void *>(allocate_n<T>(1)))
        T(std::forward<Args>(args)...);
  }

  /**
   * @brief Allocates and default-initializes one object in arena storage.
   * @tparam T Object type.
   * @return Pointer to the constructed object.
   * @details Unlike `make<T>()`, this does not zero-initialize scalar members
   * of an aggregate before its default initialization.
   */
  template <typename T> T *make_default_initialized() {
    return ::new (static_cast<void *>(allocate_n<T>(1))) T;
  }

  /**
   * @brief Allocates and value-initializes a contiguous array.
   * @tparam T Element type.
   * @param n Element count (must be > 0, per allocate()).
   * @return Pointer to the first constructed element.
   * @details Scalar elements are zero-initialized; class members follow their
   * type's initialization rules.
   */
  template <typename T> T *make_n(size_t n) {
    T *elements = allocate_n<T>(n);
    for (size_t i = 0; i < n; ++i)
      ::new (static_cast<void *>(elements + i)) T();
    return elements;
  }

  /**
   * @brief Allocates an array and constructs each element from an index.
   * @tparam T Element type.
   * @tparam Factory Callable returning the value for an element.
   * @param n Element count (must be > 0, per allocate()).
   * @param factory Callable receiving the zero-based element index.
   * @return Pointer to the first constructed element.
   */
  template <typename T, typename Factory>
  T *make_n_indexed(size_t n, Factory &&factory) {
    T *elements = allocate_n<T>(n);
    for (size_t i = 0; i < n; ++i)
      ::new (static_cast<void *>(elements + i)) T(factory(i));
    return elements;
  }

  /**
   * @brief Returns the current allocation offset.
   * @return Bytes consumed from the buffer so far.
   */
  size_t get_offset() const { return offset; }
  /** @return Address of the current bump position before alignment. */
  const uint8_t *current_address() const { return buffer + offset; }
  /**
   * @brief Returns the arena's total capacity.
   * @return Capacity of the backing buffer in bytes.
   */
  size_t get_capacity() const { return capacity; }
  /**
   * @brief Returns the peak allocation offset observed since the last
   *        reset_high_water_mark(), reset_peak_tracking() or rebind().
   * @return High-water mark in bytes.
   */
  size_t get_high_water_mark() const { return high_water_mark; }

  /**
   * @brief Returns the peak allocation offset over the arena's whole lifetime.
   * @return Largest offset any allocation has reached, in bytes.
   * @details Survives reset_high_water_mark() and rebind(); only
   * reset_peak_tracking() clears it.
   */
  size_t get_lifetime_high_water_mark() const {
    return high_water_mark > lifetime_high_water_mark
               ? high_water_mark
               : lifetime_high_water_mark;
  }

  /**
   * @brief Rewinds the offset to a previously saved mark.
   * @param new_offset Offset to rewind to; must be <= the current offset.
   * @details A forward jump traps: it would hand out bytes no allocate()
   * reserved. Alignment is not re-checked; allocate() pads from the true address.
   */
  void set_offset(size_t new_offset) {
    HS_AUDIT_CHECK(new_offset >= reset_floor,
                   "Arena::set_offset below the reset floor");
    HS_CHECK(new_offset <= offset,
             "Arena::set_offset: %lu is not a rewind from %lu",
             static_cast<unsigned long>(new_offset),
             static_cast<unsigned long>(offset));
#ifndef NDEBUG
    if (new_offset < offset) {
      rewind_seq++;
      discard_rewinds_at_or_above(new_offset);
      HS_CHECK(rewind_history_size < REWIND_HISTORY_CAPACITY,
               "Arena: debug rewind history capacity exceeded");
      rewind_history[rewind_history_size++] = {rewind_seq, new_offset};
      if (new_offset < rewind_floor)
        rewind_floor = new_offset;
    }
#endif
    offset = new_offset;
  }

  /**
   * @brief Rewind to the reset floor, reclaiming every allocation above it.
   * @details Reset advances the debug generation. Borrows of blocks entirely
   * below the floor remain valid. The floor defaults to zero.
   */
  void reset() {
    offset = reset_floor;
#ifndef NDEBUG
    generation++;
    rewind_floor = SIZE_MAX;
    discard_rewinds_at_or_above(reset_floor);
#endif
  }

  /**
   * @brief Keeps the current allocations across reset().
   * @details reset() rewinds to this offset from then on; a rewind below it
   * traps in audit builds, and rebind() clears it. A nonempty floor may be
   * established only once per rebind; an empty floor may be set again.
   */
  void set_reset_floor() {
    HS_CHECK(reset_floor == 0,
             "Arena::set_reset_floor: reset floor already set");
    reset_floor = offset;
#ifndef NDEBUG
    floor_generation = generation;
#endif
  }

  /** @return Offset reset() rewinds to. */
  size_t get_reset_floor() const { return reset_floor; }

  /**
   * @brief Point the arena at a different buffer/capacity and reset to empty.
   * @param buf Pointer to the new backing buffer.
   * @param new_capacity Capacity of the new buffer in bytes.
   */
  void rebind(uint8_t *buf, size_t new_capacity) {
    buffer = buf;
    capacity = new_capacity;
    offset = 0;
    reset_floor = 0;
    fold_lifetime_peak();
    high_water_mark = 0;
#ifndef NDEBUG
    generation++;
    rewind_floor = SIZE_MAX;
    rewind_history_size = 0;
#endif
  }

  /**
   * @brief Reset windowed peak-usage tracking to the current offset.
   * @details The closed window is folded into the lifetime peak.
   */
  void reset_high_water_mark() {
    fold_lifetime_peak();
    high_water_mark = offset;
  }

  /**
   * @brief Reset both the windowed and the lifetime peak to the current offset.
   * @details Starts a measurement whose lifetime peak owes nothing to earlier
   * tenants of the arena.
   */
  void reset_peak_tracking() {
    high_water_mark = offset;
    lifetime_high_water_mark = offset;
  }

#ifndef NDEBUG
  /**
   * @brief Returns the current debug generation stamp.
   * @return Generation counter, bumped on each reset/rebind.
   */
  uint32_t get_generation() const { return generation; }

  /**
   * @brief Tests whether a byte region still lies within the live extent.
   * @param p First byte of the region.
   * @param bytes Region length in bytes.
   * @return True iff [p, p+bytes) falls within [buffer, buffer+offset).
   * @details A set_offset() rewind reclaims bytes without bumping the
   * generation.
   */
  bool covers(const void *p, size_t bytes) const {
    uintptr_t base = reinterpret_cast<uintptr_t>(buffer);
    uintptr_t q = reinterpret_cast<uintptr_t>(p);
    return q >= base && (q - base) <= offset && bytes <= offset - (q - base);
  }

  /**
   * @brief Returns the lowest offset any rewind has dropped to this generation.
   * @return Rewind floor in bytes, or SIZE_MAX if no rewind has happened since
   *         the last reset/rebind.
   */
  size_t get_rewind_floor() const { return rewind_floor; }

  /**
   * @brief Tests whether the reset floor preserves a block across reset().
   * @param p First byte of the block.
   * @param bytes Block length in bytes.
   * @param birth Generation the block was allocated in.
   * @return True iff the block was allocated in the generation that set the
   *         floor and lies entirely below it.
   */
  bool below_reset_floor(const void *p, size_t bytes, uint32_t birth) const {
    uintptr_t base = reinterpret_cast<uintptr_t>(buffer);
    uintptr_t q = reinterpret_cast<uintptr_t>(p);
    return birth == floor_generation && q >= base && (q - base) < reset_floor &&
           bytes <= reset_floor - (q - base);
  }

  /**
   * @brief Returns the count of rewinds this arena has performed.
   * @return Monotone counter, bumped by every set_offset() that lowers the
   *         offset. Never reset, so a stamp taken before a reset/rebind stays
   *         distinguishable.
   */
  uint64_t get_rewind_seq() const { return rewind_seq; }

  /**
   * @brief Tests whether a rewind reclaimed a byte region after it was handed
   *        out.
   * @param p First byte of the region.
   * @param bytes Region length in bytes.
   * @param birth_seq get_rewind_seq() sampled when the region was handed out.
   * @return True iff a retained rewind recorded after @p birth_seq was sampled
   *         dropped the offset below the region's end.
   * @details reset() drops the rewind records at or above the reset floor and
   * rebind() drops all of them, so callers must also check for a reset past
   * the region. The debug history retains suffix-minimum rewind targets. It
   * traps on more than REWIND_HISTORY_CAPACITY increasing targets without an
   * intervening deeper rewind.
   */
  bool reclaimed_since(const void *p, size_t bytes, uint64_t birth_seq) const {
    uintptr_t base = reinterpret_cast<uintptr_t>(buffer);
    uintptr_t q = reinterpret_cast<uintptr_t>(p);
    if (q < base)
      return false;
    size_t start = static_cast<size_t>(q - base);
    for (size_t i = 0; i < rewind_history_size; ++i)
      if (rewind_history[i].seq > birth_seq)
        return cuts_region(rewind_history[i].target, start, bytes);
    return false;
  }
#endif

private:
  friend void resplit_arenas(size_t persistent, size_t scratch_a,
                             size_t scratch_b);

#ifndef NDEBUG
  /** @brief Drops rewind records at or above @p target. */
  void discard_rewinds_at_or_above(size_t target) {
    while (rewind_history_size &&
           rewind_history[rewind_history_size - 1].target >= target)
      --rewind_history_size;
  }

  /** @brief Whether an offset of @p floor leaves [start, start+bytes) above
   *         it. */
  static bool cuts_region(size_t floor, size_t start, size_t bytes) {
    // Subtractive form: `start + bytes` could wrap for a colossal `bytes`.
    return floor < start || floor - start < bytes;
  }
#endif

  /** @brief Carries the window about to be discarded into the lifetime peak. */
  void fold_lifetime_peak() {
    if (high_water_mark > lifetime_high_water_mark)
      lifetime_high_water_mark = high_water_mark;
  }

  /**
   * @brief Moves the capacity boundary while preserving
   * base, offset, content, and generation.
   * @param new_capacity New capacity in bytes; must be >= the live
   *        offset.
   * @details The caller must have vacated whatever else held those bytes.
   */
  void rebind_capacity(size_t new_capacity) {
    HS_CHECK(offset <= new_capacity,
             "Arena::rebind_capacity below the live offset would strand "
             "content");
    capacity = new_capacity;
  }
};

#ifndef NDEBUG
/**
 * @brief Debug-only snapshot of an arena's state when it handed out a block.
 * @details Compiled out under NDEBUG.
 */
struct ArenaBlockStamp {
  Arena *source_arena = nullptr; /**< Arena the block was allocated from. */
  uint32_t birth_generation = 0; /**< Arena generation when stamped. */
  uint64_t birth_rewind_seq = 0; /**< Arena rewind counter when stamped. */

  /**
   * @brief Stamps against @p arena's current generation and rewind counter.
   * @param arena Arena the block was just allocated from.
   */
  void record(Arena &arena) {
    source_arena = &arena;
    birth_generation = arena.get_generation();
    birth_rewind_seq = arena.get_rewind_seq();
  }

  /**
   * @brief Drops the stamp, leaving the owner untracked.
   */
  void clear() {
    source_arena = nullptr;
    birth_generation = 0;
    birth_rewind_seq = 0;
  }

  /**
   * @brief Whether the source arena was reset or rebound since the stamp.
   * @return True if the source arena's generation changed since the stamp.
   */
  bool arena_reset() const {
    return source_arena && source_arena->get_generation() != birth_generation;
  }

  /** @brief Whether a reset reclaimed the stamped block.
   * @param p First byte of the block.
   * @param bytes Block length in bytes.
   * @return True when a reset passed the block's retained extent. */
  bool reset_past(const void *p, size_t bytes) const {
    return arena_reset() &&
           !source_arena->below_reset_floor(p, bytes, birth_generation);
  }

  /**
   * @brief Whether a rewind dropped the arena's live extent below the block.
   * @param p First byte of the block.
   * @param bytes Block length in bytes; 0 owns no storage and never faults.
   * @return True iff the region no longer lies within the live extent.
   */
  bool block_uncovered(const void *p, size_t bytes) const {
    return source_arena && bytes > 0 && !source_arena->covers(p, bytes);
  }

  /**
   * @brief Whether a rewind reclaimed the block and later allocations re-covered
   *        it.
   * @param p First byte of the block.
   * @param bytes Block length in bytes; 0 owns no storage and never faults.
   * @return True iff a retained rewind since the stamp freed the region.
   * @details A reset or rebind drops rewind records, so callers must also check
   * reset_past(). Catches the window block_uncovered() goes blind in — the
   * point at which a second owner starts writing the same bytes.
   */
  bool block_reissued(const void *p, size_t bytes) const {
    return source_arena && bytes > 0 &&
           source_arena->reclaimed_since(p, bytes, birth_rewind_seq);
  }

  /**
   * @brief Whether the stamped block remains owned and live.
   * @param p First byte of the block.
   * @param bytes Block length in bytes.
   * @return True unless the arena was reset past the block, or the block was
   *         uncovered or reissued.
   */
  bool block_alive(const void *p, size_t bytes) const {
    return !reset_past(p, bytes) && !block_uncovered(p, bytes) &&
           !block_reissued(p, bytes);
  }
};

/**
 * @brief Faults when an arena-owned block has been reset, rewound below or
 *        reissued since it was stamped.
 * @param stamp ArenaBlockStamp recorded when the block was allocated.
 * @param ptr First byte of the block.
 * @param bytes Block length in bytes.
 * @param owner String literal naming the owner in the failure message.
 * @details Expands to nothing under NDEBUG or without HS_ENABLE_STRUCTURAL_AUDITS.
 */
#define HS_ASSERT_BLOCK_ALIVE(stamp, ptr, bytes, owner)                        \
  HS_AUDIT_CHECK((stamp).block_alive(ptr, bytes), owner " use-after-free!")
#else
#define HS_ASSERT_BLOCK_ALIVE(stamp, ptr, bytes, owner) ((void)0)
#endif

/** @brief First scratch arena: transient per-frame/per-effect storage. */
extern Arena scratch_arena_a;
/** @brief Second scratch arena: transient per-frame/per-effect storage. */
extern Arena scratch_arena_b;

/**
 * @brief Persistent arena: storage retained across frames until reclamation.
 */
extern Arena persistent_arena;

/**
 * @brief Self-registering callback run before persistent arena storage is
 *        handed out again.
 * @details A global that caches a pointer into the persistent arena declares one
 * static instance and drops the pointer from the callback. The registry head is
 * constant-initialized, so registration during static init is order-independent.
 * @note Persistent arena only; no global may cache a pointer into scratch
 * storage.
 */
struct ArenaResetHook {
  using Handler = void (*)(); /**< Callback signature. */

  Handler handler;      /**< Callback invoked by run_all(). */
  ArenaResetHook *next; /**< Next link in the intrusive registry list. */

  /**
   * @brief Registers @p h with the global hook list.
   * @param h Callback that drops the owner's pointer into arena storage.
   */
  explicit ArenaResetHook(Handler h) : handler(h), next(head) { head = this; }

  /** @brief Unlinks this hook so run_all() never calls through a dead node. */
  ~ArenaResetHook() {
    for (ArenaResetHook **p = &head; *p; p = &(*p)->next) {
      if (*p == this) {
        *p = next;
        for (Cursor *cursor = dispatch; cursor; cursor = cursor->outer)
          if (cursor->pending == this)
            cursor->pending = next;
        return;
      }
    }
    HS_CHECK(false, "ArenaResetHook: destroyed hook not in registry");
  }

  /** @brief Deleted copy constructor: a copy would double-link the registry. */
  ArenaResetHook(const ArenaResetHook &) = delete;
  /**
   * @brief Deleted copy assignment (non-copyable).
   * @return Reference to this (never invoked).
   */
  ArenaResetHook &operator=(const ArenaResetHook &) = delete;

  /** @brief Runs every registered hook. */
  HS_FLASH_MEMBER static void run_all() {
    Cursor cursor;
    while (cursor.pending) {
      Handler handler = cursor.pending->handler;
      cursor.pending = cursor.pending->next;
      handler();
    }
  }

private:
  struct Cursor {
    ArenaResetHook *pending = head;
    Cursor *outer = dispatch;
    Cursor() { dispatch = this; }
    ~Cursor() { dispatch = outer; }
  };
  static inline Cursor *dispatch = nullptr;

  static inline ArenaResetHook *head =
      nullptr; /**< Head of the intrusive registry list. */
};

/**
 * @brief Drops registered cached pointers and rewinds the persistent arena
 *        to its reset floor.
 * @details A bare `persistent_arena.reset()` leaves each registered global
 * pointing at bytes the next allocation re-issues.
 */
HS_FLASH_INLINE inline void reset_persistent_arena() {
  ArenaResetHook::run_all();
  persistent_arena.reset();
}

/**
 * @brief Repartitions the global arena budget across the three arenas.
 * @param persistent Bytes to assign to the persistent arena.
 * @param scratch_a Bytes to assign to scratch arena A.
 * @param scratch_b Bytes to assign to scratch arena B.
 * @details Runs the ArenaResetHook list before discarding all three arenas.
 * Traps if the aligned split exceeds GLOBAL_ARENA_SIZE.
 */
FLASHMEM void configure_arenas(size_t persistent, size_t scratch_a,
                               size_t scratch_b);
/** @brief Scratch capacities and the remaining persistent arena budget. */
struct ArenaSplit {
  size_t scratch_a; ///< Scratch arena A capacity, bytes.
  size_t scratch_b; ///< Scratch arena B capacity, bytes.

  /**
   * @brief Persistent capacity left after both scratch arenas.
   * @param total Global arena budget, bytes; HS_CHECK-traps if the scratch
   *        capacities exceed it, or if `total` or either scratch capacity is
   *        not a multiple of `alignof(std::max_align_t)`.
   * @return `total` minus both scratch capacities, bytes.
   */
  constexpr size_t persistent(size_t total) const {
    HS_CHECK(scratch_a <= total && scratch_b <= total - scratch_a,
             "ArenaSplit: scratch %lu+%lu exceeds %lu B",
             static_cast<unsigned long>(scratch_a),
             static_cast<unsigned long>(scratch_b),
             static_cast<unsigned long>(total));
    constexpr size_t ALIGN = alignof(std::max_align_t);
    HS_CHECK(
        scratch_a % ALIGN == 0 && scratch_b % ALIGN == 0 && total % ALIGN == 0,
        "ArenaSplit: sizes %lu/%lu/%lu B (A/B/total) not %lu-aligned",
        static_cast<unsigned long>(scratch_a),
        static_cast<unsigned long>(scratch_b),
        static_cast<unsigned long>(total), static_cast<unsigned long>(ALIGN));
    return total - scratch_a - scratch_b;
  }

  /**
   * @brief Persistent capacity under the device arena budget.
   * @return Bytes left of `DEVICE_GLOBAL_ARENA_SIZE` after both scratches.
   */
  constexpr size_t device_persistent() const {
    return persistent(DEVICE_GLOBAL_ARENA_SIZE);
  }

  /** @brief Applies this split to the global arena via `configure_arenas`. */
  HS_FLASH_MEMBER void configure() const {
    configure_arenas(persistent(GLOBAL_ARENA_SIZE), scratch_a, scratch_b);
  }
};

/**
 * @brief Restores the default arena partition from the DEFAULT_* sizes.
 */
FLASHMEM void configure_arenas_default();

/**
 * @brief Repartitions the arenas mid-run while preserving persistent content.
 * @param persistent New persistent capacity, at least the current live offset.
 * @param scratch_a New scratch-A capacity.
 * @param scratch_b New scratch-B capacity.
 * @details The persistent arena keeps its base, offset, content and generation.
 * Its windowed high-water restarts at the live offset. Both scratch arenas
 * must be empty before rebinding. Traps if the aligned split exceeds
 * GLOBAL_ARENA_SIZE.
 */
FLASHMEM void resplit_arenas(size_t persistent, size_t scratch_a,
                             size_t scratch_b);

#if !defined(ARDUINO) && !defined(__EMSCRIPTEN__)
/**
 * @brief Observes the active arena split before repartitioning.
 * @param observer Callback, or nullptr to clear it.
 * @param context Opaque callback argument.
 */
void observe_arena_splits(void (*observer)(void *), void *context);
#endif
