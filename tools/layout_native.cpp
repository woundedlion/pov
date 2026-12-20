/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/// @file
/// Host-only compact instruction-cache replay and optimal replacement.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <memory>
#include <set>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if defined(_WIN32)
/// Python host library export.
#define LAYOUT_API extern "C" __declspec(dllexport)
#else
/// Python host library export.
#define LAYOUT_API extern "C"
#endif

namespace {
constexpr size_t SETS = 512;            ///< Physical instruction cache sets.
constexpr uint64_t EMPTY = UINT64_MAX;  ///< Unoccupied way.
constexpr uint64_t FOREIGN = EMPTY - 1; ///< Unreachable adversarial tag.
constexpr uint32_t SKIP = UINT32_MAX;   ///< Non-flash selector.
constexpr unsigned PROMOTE = 1;         ///< Refresh victim order on hits.
constexpr unsigned ADVERSE = 2;         ///< Seed adversarial tags.
constexpr unsigned LOCALITY = 4;        ///< Measure span crossings and jumps.
constexpr unsigned COMPARE = 8;         ///< Also count adversarial misses.
constexpr unsigned COUNTS_ONLY = 16;    ///< Collect refill counts only.

/// Two tags in eviction order, with reserved tags outside the physical line range.
struct Bucket {
  uint64_t older = EMPTY; ///< Next victim.
  uint64_t newer = EMPTY; ///< Retained tag.

  /// Update the two-way replacement state.
  /// @param line Physical cache line.
  /// @param flags Hit and seeding policy bits.
  /// @return Whether the access requires a refill.
  bool miss(uint64_t line, unsigned flags) {
    if (newer == line)
      return false;
    if (older == line) {
      if (flags & PROMOTE)
        std::swap(older, newer);
      return false;
    }
    if ((flags & ADVERSE) && newer == EMPTY) {
      older = line;
      newer = FOREIGN;
      if (flags & PROMOTE)
        std::swap(older, newer);
      return false;
    }
    older = newer;
    newer = line;
    return true;
  }
};

/// Aggregate counts and the first-touch histogram, mirrored by the Python binding.
struct Counts {
  uint64_t accesses = 0;       ///< Measured flash line visits.
  uint64_t crossings = 0;      ///< Within-run line boundaries.
  uint64_t distance = 0;       ///< Absolute line distance between runs.
  uint64_t misses = 0;         ///< Measured refills.
  uint64_t sequential = 0;     ///< Adjacent forward refills.
  uint64_t alt_misses = 0;     ///< Adversarial refills.
  uint64_t alt_sequential = 0; ///< Adversarial adjacent forward refills.
  uint64_t touches[SETS]{};    ///< Distinct measured lines per set.
};

/// Ordered (step, line) pairs for one batch, released by layout_release.
using Output = std::vector<uint64_t>;

/// Simulate one packed placement over a compact byte stream.
/// @tparam Record Collect first touches, locality and ordered refills.
/// @param runs Selector, offset, length and repeat tuples.
/// @param count Number of tuples.
/// @param bases Selector addresses.
/// @param selectors Number of addresses.
/// @param flags Policy and diagnostic bits.
/// @param warm Incoming physical cache lines.
/// @param n_warm Warmup length.
/// @param[out] stats Placement counters.
/// @param[in,out] output Batch refill log, null in counts-only mode.
/// @return False for invalid runs or an unrepresentable access key.
template <bool Record>
bool replay(const uint32_t *runs, size_t count, const uint32_t *bases,
            size_t selectors, unsigned flags, const uint32_t *warm,
            size_t n_warm, Counts &stats, Output *output) {
  std::array<Bucket, SETS> cache, alternate;
  for (size_t i = 0; i < n_warm; ++i)
    cache[warm[i] % SETS].miss(warm[i], flags);
  std::conditional_t<Record, std::unordered_set<uint64_t>, std::nullptr_t>
      seen{};
  uint64_t step = 0;
  uint64_t previous = EMPTY;
  uint64_t next_line = EMPTY;
  uint64_t alt_next = EMPTY;
  for (size_t i = 0; i < count; ++i) {
    const uint32_t *run = runs + i * 4;
    uint64_t repeat = run[3];
    if (run[0] >= selectors || !run[2] || !repeat ||
        step + repeat > (UINT64_C(1) << 48))
      return false;
    uint64_t base = bases[run[0]];
    if (base != SKIP) {
      uint64_t first = (base + run[1]) >> 5;
      uint64_t last = (base + run[1] + run[2] - 1) >> 5;
      uint64_t span = last - first;
      if (span >= 65536)
        return false;
      if constexpr (Record)
        stats.accesses += (span + 1) * repeat;
      if (Record && (flags & LOCALITY)) {
        stats.crossings += span * repeat;
        stats.distance += span * (repeat - 1);
        if (previous != EMPTY)
          stats.distance +=
              std::max(first, previous) - std::min(first, previous);
        previous = last;
      }
      // A run with at most one line per set remains resident across repeats.
      uint64_t passes = span < SETS ? 1 : repeat;
      for (uint64_t r = 0; r < passes; ++r) {
        for (uint64_t line = first; line <= last; ++line) {
          size_t s = line % SETS;
          if constexpr (Record) {
            if (r == 0 && seen.insert(line).second)
              ++stats.touches[s];
          }
          if (cache[s].miss(line, flags)) {
            ++stats.misses;
            stats.sequential += line == next_line;
            next_line = line + 1;
            if constexpr (Record) {
              output->push_back(((step + r) << 16) + (line - first));
              output->push_back(line);
            }
          }
          if ((flags & COMPARE) && alternate[s].miss(line, flags | ADVERSE)) {
            ++stats.alt_misses;
            stats.alt_sequential += line == alt_next;
            alt_next = line + 1;
          }
        }
      }
    }
    step += repeat;
  }
  return true;
}
} // namespace

/// Binding version for the layout_native shared library.
/// @return ABI revision.
LAYOUT_API unsigned layout_abi() { return 1; }

/// Replay a batch, returning an opaque owner for the ordered event buffer.
/// @param runs Compact byte tuples.
/// @param count Number of tuples.
/// @param bases Row-major selector addresses by placement.
/// @param selectors Number of addresses per placement.
/// @param batch Number of placements.
/// @param flags Policy and diagnostic bits.
/// @param warm Incoming physical cache lines.
/// @param n_warm Warmup length.
/// @param[out] stats Zero-initialized counters per placement.
/// @param[out] events Alternating access keys and lines, null for counts only.
/// @param[out] owner Allocation handle, null for counts only.
/// @return Zero on success, positive for invalid input or negative on allocation failure.
LAYOUT_API int layout_batch(const uint32_t *runs, size_t count,
                            const uint32_t *bases, size_t selectors,
                            size_t batch, unsigned flags, const uint32_t *warm,
                            size_t n_warm, Counts *stats,
                            const uint64_t **events, void **owner) noexcept {
  try {
    auto output = flags & COUNTS_ONLY ? nullptr : std::make_unique<Output>();
    auto simulate = output ? replay<true> : replay<false>;
    for (size_t b = 0; b < batch; ++b)
      if (!simulate(runs, count, bases + b * selectors, selectors, flags, warm,
                    n_warm, stats[b], output.get()))
        return 1;
    *events = output ? output->data() : nullptr;
    *owner = output.release();
    return 0;
  } catch (...) {
    return -1;
  }
}

/// Release a successful layout_batch result.
/// @param owner Allocation handle.
LAYOUT_API void layout_release(void *owner) noexcept {
  delete static_cast<Output *>(owner);
}

/// Filter one set's events in place and return its first touches and misses.
/// @param[in,out] events Alternating access keys and lines.
/// @param count Number of events.
/// @param flags Policy bits.
/// @param warm Incoming lines in this set.
/// @param n_warm Warmup length.
/// @param[out] counts Distinct lines and refills.
/// @return Zero on success or negative on allocation failure.
LAYOUT_API int layout_set(uint64_t *events, size_t count, unsigned flags,
                          const uint32_t *warm, size_t n_warm,
                          uint64_t *counts) noexcept {
  try {
    Bucket cache;
    for (size_t i = 0; i < n_warm; ++i)
      cache.miss(warm[i], flags);
    std::unordered_set<uint64_t> seen;
    size_t misses = 0;
    for (size_t i = 0; i < count; ++i) {
      uint64_t line = events[i * 2 + 1];
      seen.insert(line);
      if (cache.miss(line, flags)) {
        events[misses * 2] = events[i * 2];
        events[misses * 2 + 1] = line;
        ++misses;
      }
    }
    counts[0] = seen.size();
    counts[1] = misses;
    return 0;
  } catch (...) {
    return -1;
  }
}

/// Mark measured Belady hits after a warm prefix of the same physical stream.
/// @param lines Incoming and measured lines.
/// @param count Total number of lines.
/// @param prefix Warmup length.
/// @param capacity Fully associative cache capacity in lines.
/// @param[out] hits Hit bit per measured byte-stream access.
/// @return Zero on success or negative on allocation failure.
LAYOUT_API int layout_belady(const uint32_t *lines, size_t count, size_t prefix,
                             size_t capacity, uint8_t *hits) noexcept {
  try {
    std::vector<size_t> next(count);
    std::unordered_map<uint32_t, size_t> future;
    for (size_t i = count; i-- > 0;) {
      auto found = future.emplace(lines[i], i);
      next[i] = found.second ? count + i : found.first->second;
      found.first->second = i;
    }
    // Each resident has a distinct next access or a unique terminal position.
    std::set<size_t> residents;
    for (size_t i = 0; i < count; ++i) {
      bool hit = residents.erase(i) != 0;
      if (i >= prefix)
        hits[i - prefix] = hit;
      if (!capacity)
        continue;
      if (residents.size() == capacity)
        residents.erase(std::prev(residents.end()));
      residents.insert(next[i]);
    }
    return 0;
  } catch (...) {
    return -1;
  }
}

/// @brief Replay a cold tagged predictor with two-bit direction counters.
/// @param events Triples of source PC, destination (zero for fall-through), and kind.
/// @param count Number of dynamic branches.
/// @param sets Power-of-two set count.
/// @param ways Entries per set, in most-recent-first order.
/// @param shift Low source bits omitted from the index.
/// @param fold Optional high PC shift for XOR indexing, zero disables folding.
/// @param kinds Bit mask of branch classes to include.
/// @param reach Exclusive distance limit between fetch groups in bytes, or zero for unlimited.
/// @param[out] out Branches, taken, cold/conflict misses, evictions, direction errors, target errors, long taken.
/// @return Zero on success, positive for invalid parameters, negative on allocation failure.
LAYOUT_API int layout_predict_v1(const uint32_t *events, size_t count,
                                 unsigned sets, unsigned ways, unsigned shift,
                                 unsigned fold, unsigned kinds, unsigned reach,
                                 uint64_t *out) noexcept {
  if (!sets || sets > 65536 || (sets & (sets - 1)) || !ways || ways > 16 ||
      shift >= 32 || fold >= 32 || !kinds || kinds > 15)
    return 1;
  struct Entry {
    uint32_t pc = 0;
    uint32_t target = 0;
    unsigned counter = 0;
  };
  try {
    std::vector<Entry> table(sets * ways);
    std::fill_n(out, 7, 0);
    for (size_t i = 0; i < count; ++i, events += 3) {
      const auto pc = events[0], target = events[1], kind = events[2];
      if (!pc || kind > 3)
        return 1;
      if (!(kinds & (1u << kind)))
        continue;
      ++out[0];
      out[1] += target != 0;
      const auto from = pc & ~7u;
      const auto to = target & ~7u;
      if (target && reach && (from > to ? from - to : to - from) >= reach) {
        ++out[6];
        continue;
      }
      const auto index = ((pc >> shift) ^ (fold ? pc >> fold : 0)) & (sets - 1);
      auto *set = table.data() + index * ways;
      unsigned slot = 0;
      while (slot < ways && set[slot].pc != pc)
        ++slot;
      Entry entry;
      if (slot == ways) {
        if (!target)
          continue;
        ++out[2];
        slot = ways - 1;
        out[3] += set[slot].pc != 0;
        entry = {pc, target, 2};
      } else {
        entry = set[slot];
        const bool predict = entry.counter >= 2;
        out[4] += predict != (target != 0);
        out[5] += predict && target && target != entry.target;
        if (target) {
          entry.target = target;
          if (entry.counter < 3)
            ++entry.counter;
        } else if (entry.counter) {
          --entry.counter;
        }
      }
      for (; slot; --slot)
        set[slot] = set[slot - 1];
      set[0] = entry;
    }
    return 0;
  } catch (...) {
    return -1;
  }
}
