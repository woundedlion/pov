/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/// @file
/// Host-only compact instruction-cache replay, optimal replacement, branch predictor and flash fetch models.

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
#include <utility>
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
constexpr uint32_t LINE_BYTES = 32;     ///< Instruction cache line size.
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
      uint64_t first = (base + run[1]) / LINE_BYTES;
      uint64_t last = (base + run[1] + run[2] - 1) / LINE_BYTES;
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

namespace {
/// Tagged LRU predictor with saturating two-bit direction counters.
struct Predictor {
  /// Tagged destination and direction history for one branch.
  struct Entry {
    uint32_t pc = 0;      ///< Source tag.
    uint32_t target = 0;  ///< Last taken destination, zero for an empty slot.
    unsigned counter = 0; ///< Direction state.
  };
  unsigned sets, ways, shift, fold, kinds,
      reach;                ///< Predictor geometry and eligibility.
  uint32_t mask;            ///< Retained PC bits.
  std::vector<Entry> table; ///< Most recent entry first within each set.
  uint64_t counts[7]{};     ///< Branch statistics in layout_predict_v1 order.

  /// Check the predictor geometry and branch mask.
  /// @param config Set count, associativity, shift, fold, branch mask and reach.
  /// @return Whether the table and index can be constructed safely.
  static bool valid(const uint32_t *config) {
    return config[0] && config[0] <= 65536 && !(config[0] & (config[0] - 1)) &&
           config[1] && config[1] <= 16 && config[2] < 32 && config[3] < 32 &&
           config[4] && config[4] <= 15;
  }

  /// Create an empty predictor table.
  /// @param config Valid predictor parameters.
  /// @param bits Width of the source tag.
  explicit Predictor(const uint32_t *config, unsigned bits = 32)
      : sets(config[0]), ways(config[1]), shift(config[2]), fold(config[3]),
        kinds(config[4]), reach(config[5]), mask(UINT32_MAX >> (32 - bits)),
        table(sets * ways) {}

  /// Predict the destination and update the branch history.
  /// @param pc Branch source.
  /// @param target Observed destination or zero for fall-through.
  /// @param kind Branch class.
  /// @param fallback Static destination on miss.
  /// @return Predicted destination or zero for fall-through.
  uint32_t predict(uint32_t pc, uint32_t target, unsigned kind,
                   uint32_t fallback) {
    if (!(kinds & (1u << kind)))
      return fallback;
    ++counts[0];
    counts[1] += target != 0;
    const auto from = pc & ~7u;
    const auto to = target & ~7u;
    const auto index = ((pc >> shift) ^ (fold ? pc >> fold : 0)) & (sets - 1);
    auto *set = table.data() + index * ways;
    unsigned slot = 0;
    while (slot < ways && (!set[slot].target || set[slot].pc != (pc & mask)))
      ++slot;
    const auto prediction =
        slot == ways ? fallback
                     : (set[slot].counter >= 2 ? set[slot].target : 0);
    if (target && reach && (from > to ? from - to : to - from) >= reach) {
      ++counts[6];
      return prediction;
    }
    Entry entry;
    if (slot == ways) {
      if (!target)
        return fallback;
      ++counts[2];
      slot = ways - 1;
      counts[3] += set[slot].target != 0;
      entry = {pc & mask, target, 2};
    } else {
      entry = set[slot];
      const bool predict_taken = entry.counter >= 2;
      counts[4] += predict_taken != (target != 0);
      counts[5] += predict_taken && target && target != entry.target;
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
    return prediction;
  }
};
} // namespace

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
  const uint32_t config[] = {sets, ways, shift, fold, kinds, reach};
  if (!Predictor::valid(config))
    return 1;
  try {
    Predictor predictor(config);
    for (size_t i = 0; i < count; ++i, events += 3) {
      if (!events[0] || events[2] > 3)
        return 1;
      predictor.predict(events[0], events[1], events[2], 0);
    }
    std::copy_n(predictor.counts, 7, out);
    return 0;
  } catch (...) {
    return -1;
  }
}

namespace {
/// Single forward receive buffer and a blocking two-way round-robin L1.
struct Fetch {
  std::array<Bucket, SETS> cache; ///< Instruction lines in victim order.
  Predictor predictor;            ///< Dynamic branch history.
  uint64_t lines;                 ///< Maximum lines per forward transaction.
  bool dynamic;                   ///< Consult the tagged predictor.
  uint64_t startup, transfer, abort, recovery, issue; ///< Cost assumptions.
  uint64_t first = EMPTY, ready = 0,
           end = 0; ///< Buffered start line, first and final completion cycles.
  uint64_t pending = EMPTY, completion = 0; ///< Outstanding speculative fill.
  uint64_t stalls = 0;                      ///< Line waits and branch recovery.
  uint64_t busy =
      0; ///< Scheduled flash occupation through the end of the transaction.
  uint64_t demand = 0, speculative = 0; ///< Fills by initiating access.
  uint64_t hits = 0, aborts = 0; ///< Forward reuse and prefetch cancellations.
  uint64_t branches = 0, wrong = 0; ///< Known outcomes and prediction errors.
  uint64_t now = 0;                 ///< Core cycle at the next instruction.

  /// Start a cold instruction fetch simulation.
  /// @param cfg Validated predictor and timing parameters.
  explicit Fetch(const uint32_t *cfg)
      : predictor(cfg, cfg[13]), lines(std::max(1u, cfg[6] / LINE_BYTES)),
        dynamic(cfg[7] != 0), startup(cfg[8]), transfer(cfg[9]), abort(cfg[10]),
        recovery(cfg[11]), issue(cfg[12]) {}

  /// Advance the clock to `until` and count the stall.
  /// @param until Cycle where execution may resume.
  void wait(uint64_t until) {
    if (until > now) {
      stalls += until - now;
      now = until;
    }
  }

  /// Schedule a cache fill on a miss and wait for demand fetches.
  /// @param line Instruction line to fill.
  /// @param early Whether this request is speculative.
  void request(uint64_t line, bool early) {
    // Keep a single outstanding fill before issuing another speculation.
    if (early && completion > now)
      return;
    if (!cache[line % SETS].miss(line, 0)) {
      if (!early && line == pending)
        wait(completion);
      return;
    }
    ++(early ? speculative : demand);
    uint64_t done;
    if (line >= first && line - first < lines) {
      ++hits;
      done = ready + (line - first) * transfer;
    } else {
      wait(completion);
      uint64_t start = now;
      if (now < end) {
        ++aborts;
        busy -= end - now;
        start += abort;
      }
      first = line;
      ready = start + startup + transfer;
      end = ready + (lines - 1) * transfer;
      busy += end - now;
      done = ready;
    }
    if (early) {
      pending = line;
      completion = done;
    } else {
      wait(done);
    }
  }

  /// Fetch and issue an instruction span.
  /// @param pc First executed byte.
  /// @param limit Exclusive end of the executed span.
  /// @param dispatch Reserve the final issue cycle for branch prediction.
  void execute(uint32_t pc, uint32_t limit, bool dispatch = false) {
    while (pc < limit) {
      request(pc / LINE_BYTES, false);
      const auto bytes = std::min(limit - pc, LINE_BYTES - pc % LINE_BYTES);
      pc += bytes;
      now += (bytes + issue - 1) / issue - (dispatch && pc == limit);
    }
  }

  /// Prefetch the predicted path and charge for mispredictions.
  /// @param site Relative branch record with relocated direct target.
  /// @param fallthrough PC immediately following the instruction.
  /// @param next Next executed flash PC, zero for unknown.
  void branch(const uint32_t *site, uint32_t fallthrough, uint32_t next) {
    const uint32_t pc = fallthrough - site[2], kind = site[3], target = site[4];
    const bool taken = next != fallthrough;
    if (!next || (!taken && kind != 0) ||
        (taken && kind != 3 && target != next)) {
      ++now;
      return;
    }
    ++branches;
    uint32_t predicted = kind == 3 || (!kind && target > pc) ? 0 : target;
    if (dynamic)
      predicted = predictor.predict(pc, taken ? next : 0, kind, predicted);
    if (!predicted)
      predicted = fallthrough;
    request(predicted / LINE_BYTES, true);
    ++now;
    if (predicted != next) {
      ++wrong;
      wait(now + recovery);
    }
  }
};
} // namespace

/// @brief Replay a cold branch, instruction cache and serial flash model.
/// @param runs Ordered selector, offset, length and repeat rows.
/// @param count Number of compact rows.
/// @param bases Relocated selector addresses.
/// @param selectors Address count.
/// @param sites Sorted selector, offset, width, kind and direct target rows.
/// @param n_sites Number of static branches.
/// @param cfg Predictor geometry, buffer length, prediction switch, timings, issue bytes and tag bits.
/// @param[out] out Timing and event totals in FetchStats field order.
/// @return Zero on success, positive for invalid input or negative for allocation failure.
LAYOUT_API int layout_fetch_v1(const uint32_t *runs, size_t count,
                               const uint32_t *bases, size_t selectors,
                               const uint32_t *sites, size_t n_sites,
                               const uint32_t *cfg, uint64_t *out) noexcept {
  if (!Predictor::valid(cfg) || cfg[6] > 4096 || cfg[6] % LINE_BYTES ||
      cfg[7] > 1 || !cfg[9] || !cfg[12] || cfg[12] > 32 || !cfg[13] ||
      cfg[13] > 32)
    return 1;
  for (size_t i = 8; i < 12; ++i)
    if (cfg[i] > 1000000)
      return 1;
  try {
    std::vector<size_t> first(selectors + 1);
    size_t idx = 0;
    for (size_t s = 0; s < selectors; ++s) {
      if (!bases[s] || bases[s] & 1)
        return 1;
      first[s] = idx;
      while (idx < n_sites && sites[5 * idx] == s) {
        const auto *site = sites + 5 * idx;
        if ((site[1] | site[4]) & 1 || (site[2] != 2 && site[2] != 4) ||
            site[3] > 3 ||
            uint64_t(bases[s]) + site[1] + site[2] > UINT32_MAX ||
            (idx > first[s] && site[1] < site[-4] + site[-3]))
          return 1;
        ++idx;
      }
    }
    first[selectors] = idx;
    if (idx != n_sites)
      return 1;
    uint64_t work = 0;
    for (size_t i = 0; i < count; ++i) {
      const auto *run = runs + 4 * i;
      if (run[0] >= selectors || !run[2] || !run[3] || (run[1] | run[2]) & 1 ||
          uint64_t(bases[run[0]]) + run[1] + run[2] > UINT32_MAX)
        return 1;
      work += uint64_t(run[2]) * run[3];
      if (work > (UINT64_C(1) << 31))
        return 1;
    }
    Fetch f(cfg);
    for (size_t i = 0; i < count; ++i) {
      const auto *run = runs + 4 * i;
      const auto s = run[0], start = bases[s] + run[1], end = start + run[2];
      size_t lo = first[s], hi = first[s + 1];
      while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (sites[5 * mid + 1] < run[1])
          lo = mid + 1;
        else
          hi = mid;
      }
      if (lo > first[s] && sites[5 * lo - 4] + sites[5 * lo - 3] > run[1])
        return 1;
      const auto successor = i + 1 < count ? bases[run[4]] + run[5] : 0;
      for (uint32_t r = 0; r < run[3]; ++r) {
        uint32_t pc = start;
        for (size_t j = lo; j < first[s + 1]; ++j) {
          const auto *site = sites + 5 * j;
          const auto addr = bases[s] + site[1];
          if (addr >= end)
            break;
          if (addr + site[2] > end)
            return 1;
          const auto fallthrough = addr + site[2];
          f.execute(pc, fallthrough, true);
          const auto next = fallthrough < end
                                ? fallthrough
                                : (r + 1 < run[3] ? start : successor);
          f.branch(site, fallthrough, next);
          pc = fallthrough;
        }
        f.execute(pc, end);
      }
    }
    const auto tail = f.end > f.now ? f.end - f.now : 0;
    const uint64_t stats[] = {f.stalls,      f.busy - tail, f.demand,
                              f.speculative, f.hits,        f.aborts,
                              f.branches,    f.wrong,       f.now};
    std::copy_n(stats, 9, out);
    return 0;
  } catch (...) {
    return -1;
  }
}
