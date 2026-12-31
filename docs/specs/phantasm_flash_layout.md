# Global flash layout for Phantasm

**Status at `9b38b303f`.** Schema 2 is the default offline search. Schema 1
remains available through `--solver local`. Run the seven runtime stages
with `just optimize-layout`. Stage 1 establishes the model and Stage 2
builds and audits the incumbent. Sections 1–7 define the
contracts that every implementation must preserve. [Section 8](#8-delivery-performance-targets-and-falsification)
specifies the next five development phases. The phase gates are proposed
engineering targets. The benchmark measurements apply only to the named
historical corpus. No experimental layout has earned promotion from those
measurements.

### Implementation map

| Component | Current implementation | Next work |
|---|---|---|
| Pipeline and records | [layout_pipeline.py](../../tools/layout_pipeline.py), [flash_layout.py](../../tools/flash_layout.py), [layout_records.py](../../tools/layout_records.py), [layout_cache.py](../../tools/layout_cache.py) implement checkpointed search and content-addressed caches | Record attribution, coverage revisions and resumable experiments |
| Link and pack | [hot_layout.py](../../tools/hot_layout.py), [teensy_hot_layout.py](../../tools/teensy_hot_layout.py), [phantasm.ld](../../tools/phantasm.ld), [layout_pack.py](../../tools/layout_pack.py) implement both recipe schemas and phase-locked packing | Preserve the real probe, intermediate block, 47 gates, exact addresses and stdlib-only build path |
| Trace and certify | [armv7m_trace.py](../../tools/armv7m_trace.py), [teensy_render_hash.py](../../tools/teensy_render_hash.py), [pov_render_hash_probe.h](../../hardware/pov_render_hash_probe.h) provide ordered execution and device comparisons | Expand peak coverage and capture actual predecessor history |
| Replay and rank | [layout_model.py](../../tools/layout_model.py), [layout_replay.py](../../tools/layout_replay.py), [layout_search.py](../../tools/layout_search.py), [layout_relink.py](../../tools/layout_relink.py) implement compact replay, floors, controls and exact finalist checks | Add indexed incremental replay, optional native acceleration and robustness experiments |
| Propose layouts | [layout_trg.py](../../tools/layout_trg.py), [layout_cpsat.py](../../tools/layout_cpsat.py), [layout_polish.py](../../tools/layout_polish.py) implement reuse graphs, CP-SAT, large neighborhoods and late acceptance | Measure component value, diversify starts, adapt neighborhoods and correct ranking errors |
| Device selection and qualification | [layout_qualify.py](../../tools/layout_qualify.py), [qualify_phantasm.py](../../tools/qualify_phantasm.py) implement matched sweeps and fresh acceptance | Validate timing on held-out layouts and retain independent qualification |

## 1. Decision and scope

Optimize one physical image against every live workload. Keep the last
qualified firmware available while a challenger is evaluated. Ordinary
builds replay a checked-in recipe ([phantasm_layout.json](../../tools/phantasm_layout.json))
deterministically. A separate checkpointed workflow (`just optimize-layout`)
searches for a better recipe, relinks and verifies finalists, measures them on
hardware and writes `recommendation.json`. It saves the acceptance comparison
in `regression_report.json` and any recommended recipe in `winner_recipe.json`. The job
must never silently overwrite `tools/phantasm_layout.json` or replace the
shipping baseline without explicit promotion.

Two whole-image ranking objectives are supported below the 60,000 µs live
qualification limit, subject to every workload staying within its Section 5
regression allowance:

1. **Concave log-headroom value (`headroom_value`, default).** Maximize
   $\sum_i v(h_i)$ across protected workloads where $h_i = 60{,}000\text{ }\mu\text{s} - U_i$
   and $v(h) = \ln(h)$ for $h \ge 1\text{ }\mu\text{s}$ ($h - 1$ below),
   tie-broken by smallest headroom. Because $\partial v / \partial h_i = 1 / h_i$,
   headroom on a tight 59 ms workload ($h = 1{,}000\text{ }\mu\text{s}$) carries
   35× the marginal weight of headroom on a 25 ms workload
   ($h = 35{,}000\text{ }\mu\text{s}$), permitting benign cache-set trades
   below the 55,000 µs safe ceiling when they buy scarce margin near 60,000 µs.
2. **Strict minimax (`max_min`).** Maximize the smallest headroom
   $\min_i h_i$, then the mean of the smallest three.

For each fixed layout, the Belady floor bounds the refill count opportunity.
Stage 3 uses the incumbent gap to filter gain targets. Every workload remains
protected. Section 8 separates that gap from peak time still in reach. Freeze
source, compiler inputs, toolchain, playlist and build flags within a layout
trial. Changing arithmetic, inlining, ITCM allocation or rendering behavior
starts another experiment. The search makes no worst-case execution time
guarantee.

## 2. Why occupancy alone fails

The [December full-image sweep](../profiles/phantasm-full-image-2026-12-18.md)
compares two layouts on the same boards. These historical counts come from
the corresponding final ELF and map, using distinct flash lines in the union
of each effect's ranked hot and warm sections. They exclude additional stubs
outside that union. The old maps lack archived hashes. Use this comparison
as motivation, never as a qualification certificate.

| Metric | 683c0bf34 | a08fad680 |
|---|---:|---:|
| Effects failing the hot gate | 0 / 46 | 0 / 46 |
| Effects over two lines somewhere in the wider union | 43 / 46 | 43 / 46 |
| ForkFest sets over two | 512 | 512 |
| ForkFest live peak | 61.540 ms | 54.596 ms |
| AshCloud sets over two | 232 | 250 |
| AshCloud live peak | 61.317 ms | 58.636 ms |

For $N$ distinct lines and set counts $n$, total excess
$\sum \max(0, n - 2)$ is at least $\max(0, N - 1{,}024)$. When every set has at
least two lines, the score stays at that floor for a fixed $N$. ForkFest
had 3,973 lines and 2,949 excess in both images. A move can shift pressure
from a repeated loop to setup without changing the score. Counting overloaded
sets alone would actually prefer the slower AshCloud image.

The [planner](../../tools/hot_layout.py) derives reachability from the probe,
ranks hot sections by depth and call order, gates up to 20 KiB per effect
(`<= 2` distinct physical lines per cache set across each of the 47 gates in
`hot_sets`, namely the 46 effects plus `Knotwork.columns`) and separately
guards the Knotwork column path. Keep all 47 final-link gate checks. However,
freezing gated sections at their probe-chosen indices prevents resolving
temporal conflicts between gated inner-loop functions and ungated warm/shared
partners. Recipes may therefore relocate gated sections (`"allow_gated": true`
in Schema 1, and natively in Schema 2) provided both the offline recipe
resolver and final-link `hot_layout.py check` enforce `<= 2` distinct physical
lines per cache set for every gate in `hot_sets`.

## 3. Inputs and identity

| Record | Required information |
|---|---|
| Image | Source tree and revision, toolchain and flags, pre-link `.o` object digests, ordered playlist, recipe and application result, final ELF, map, HEX and [manifest](../../tools/layout_audit.py) hashes |
| Workload | Effect and slot, predecessor or boot selection, preset, hold or departure, segment, speed, input seed, frame interval and phase when observable |
| Trace | Source and evidence level, diagnostic image identity, workload, sampling method and rate, lost events, symbols, input-relative byte ranges and persisted device validation certification |
| Model | `ModelRecord` (`replacement_policy` in `{"lru", "round_robin", "plru"}`, sequential and non-sequential refill costs, `policy_measured`, `refill_cost_measured`, `calibration_report`) |
| Trial | Search policy and solver version, model record, seeds and budgets, parent layout, proposed recipe summary, static checks, per-workload scores, floors and unknowns, timings and evidence references |

Store versioned immutable records. Use the actual playlist from the build.
Identify repeated occurrences separately. Record additions, removals and
changed predecessors explicitly. No unmatched workload disappears from a
comparison. A slot covers every live frame, including frames outside known
hot windows. Protect every playlist slot plus each declared subgroup (preset,
transition, segment or repeatable frame range). Before search, freeze this
coverage list and its mapping from schedule to frames. Keep unmatched subgroups
pending until validated, even when the whole slot passes. The first slot of
each sweep half starts at boot. Add a run with the real predecessor when a warm
transition is protected. A failing frame becomes a regression case with its
surrounding frames. Setup includes construction and first draw and is reported
separately.

An input selector in a recipe hashes its normalized `input_name(key)`
(`path|member|section`). Equal selectors and sizes do not imply equal
instructions:

- **Pre-link `.o` digests only.** `ImageRecord.object_digests` hashes compiled
  `.o` files before linking and excludes `.a` archive headers (which embed `ar`
  timestamps) and post-link relocated ELF section bytes (whose Thumb-2 `BL` /
  `B.W` / `LDR` displacements legitimately change when targets move). Finalist
  relink checks verify bit-identical `.o` digests and unchanged post-link
  section byte sizes across all flash sections.
- **HEX-keyed trace cache with persisted certification.** Key cached ordered
  traces in `build/layout_opt/cache/traces` by `(hex_sha256, manifest_sha256)`
  rather than `elf_sha256` (which changes with DWARF/build-path metadata when
  flash payload bytes are identical). Once a trace passes device control-flow
  and framebuffer render-hash validation, persist the certified flags back into
  the cache entry so resumed or warm-cache searches skip re-decompressing raw
  `.json.gz` traces.

Transfer a trace only through a unique mapping of instruction ranges,
relocation targets and relevant call paths, including indirect calls. Reject
changed, missing or ambiguous mappings. Record diagnostic and shipping
addresses separately. Missing samples, absent owners and unresolved calls are
unknowns. Inspect old and new owners independently. The audit reports their
union, so a known owner on one side can hide an empty set on the other. Widen
coverage to the roster when ownership is uncertain. Revalidate same-set
neighbors and physical lines shared with unmoved code, including boundary
fragments outside the changed intervals.

## 4. Temporal contention model

The [Teensy 4.0](https://www.pjrc.com/store/teensy40.html) has a 32 KiB
instruction cache. The [Cortex-M7](https://support.arm.com/documentation/ddi0489/f/memory-system/l1-caches?lang=en)
uses two ways and 32-byte lines. For a byte address $a$, the line is
$\lfloor a / 32 \rfloor$ and the set is the line modulo 512. The same index
recurs every 16 KiB (`16,384` bytes). Use the actual byte range of each
executed Thumb instruction. Count both lines of a straddling instruction and
merge shared physical lines. Exclude ITCM bodies (`0x00000000..0x0007FFFF`)
but include executed flash veneers, libraries (`libm.a`, `libc_nano.a`,
`libgcc.a`, `libstdc++_nano.a`) and interrupt paths. Separate data accesses and
DMA interference from instruction demand.

### Evidence levels

1. **Static.** Treat reachable code and possible veneers as a conservative
   inventory. Give locality a separate score for frequently traversed block
   boundaries and jumps. Setup and mutually exclusive paths must not be
   charged as though resident together throughout a slot.
2. **Sampled.** Use repeated staggered PC samples and phase markers to choose
   the workloads and frame windows to trace and to check the replay. At
   2 kHz, a 60 ms draw yields about 120 samples. Do not infer successive
   fetches, edge counts or cache misses from adjacent samples. Label
   unsampled regions explicitly. Split windows at deferred or lost ticks.
   A truncated capture can suggest a target but cannot establish that its
   missing tail was cold. Sampled occupancy never ranks a candidate. A
   function whose samples rise at unchanged work indicates refills to
   compare with the replayed misses.
3. **Ordered.** Record the executed instruction stream of each protected
   frame window under deterministic inputs. Check control-flow counts and
   render outputs against device observations. Discard divergent windows.
   Preserve loop iterations and cache state between phases. Model
   predecessor and interrupt uncertainty separately. If a device
   observation is unavailable, keep the path hypothetical. Never count
   simulator agreement with its own input as device validation.

### Trace source and compact binary format

[armv7m_trace.py](../../tools/armv7m_trace.py) executes the exact Thumb-2
instruction bytes of the shipping ELF inside a Unicorn Cortex-M7 harness and
validates every workload against physical Teensy 4.0 hardware via the 248,832 B
framebuffer SHA-256 probe ([pov_render_hash_probe.h](../../hardware/pov_render_hash_probe.h),
[teensy_render_hash.py](../../tools/teensy_render_hash.py)). A host or
instrumented build runs different instructions, counts as sampled evidence and
ranks nothing.

Each traced frame window is recorded as contiguous executed byte runs
`(selector, offset, length, repeat)` in execution order and converted once into
an on-disk compact binary stream under `build/layout_opt/cache/compact_traces/`:

- `<stem>.runs.bin`: little-endian `uint32[4]` tuples
  `(selector_id, byte_offset, byte_length, repeat)` (`16 B/run`), streamed
  per window via `file.seek(win.byte_offset)` so multi-worker Stage 4/5 runs
  stay under 5 GB RAM instead of materializing Python span objects.
- `<stem>.meta.json`: interned `selectors` table, per-window
  `(frame, anchor_us, byte_offset, n_runs)` index, directed section transition
  counts `edges`, and certification metadata.

Derive physical cache lines per candidate placement because changing a
section's residue modulo 32 splits or merges lines. Executed linker veneers
(`veneer:...`) take their positions from the reference manifest during Stage 4
and are updated from each relinked finalist's actual manifest in Stage 5.
If a relink removes an executed stub, the reference table can identify
the old path for diagnostics. Require a newly certified path before using
that window as qualification evidence.

### Exact replay and hardware replacement policy

The Python reference in [layout_model.py](../../tools/layout_model.py) defines replay ground
truth for every candidate across supported per-set policies
`("lru", "round_robin", "plru")`. Map runs to physical lines at the candidate's
addresses and replay a 512-set, two-way cache:

- **Hardware-measured policy (`round_robin` / 2-way FIFO):** On physical Teensy
  4.0 Cortex-M7 silicon ([phantasm_icache_model.json](../../tools/phantasm_icache_model.json)),
  the $A\text{–}B\text{–}A\text{–}C$ microbenchmark measures `2.9316`
  refills/period, confirming **2-way `round_robin` (FIFO, no age update on
  hit)** rather than 2-way LRU (`2.0` refills/period), with two distinct flash
  refill costs: `sequential_refill_cost_us = 0.4884 µs` (`line == prev_line + 1`
  in the merged time-ordered refill stream) and
  `nonsequential_refill_cost_us = 0.8952 µs`.
- **Shared zero-conflict boundary ($m \le 2$) vs $m \ge 3$ divergence:** Under
  **both** 2-way `round_robin` and 2-way `lru`, any loop working set with at
  most two distinct physical lines in a cache set ($m \le 2$, e.g.
  $A\text{–}B\text{–}A\text{–}B$) suffers **zero** steady-state conflict
  refills after the two compulsory first touches. When $m \ge 3$ lines share a
  set, `round_robin` refills even more aggressively than `lru` (e.g.
  $A\text{–}B\text{–}A\text{–}C$ refills `3` times/period under `round_robin`
  vs `2` under `lru`, adding `+1,485` refills on `ForkFest:s0` and `+424` on
  `AshCloud:s0`).

The 512 replacement states are independent. Sequential refill classification
depends on the merged chronological stream across sets. The current compact
incremental path rescans the window to bucket dirty sets. Phase 2 in Section 8
adds a persistent index and preserves exact full-replay semantics.

### Recurrent flash address aliases

On December 22, 2026 the paired sweep of `ce8b6862a` measured a 75.331 ms
AlienOcean peak. All 423 draws spilled. In frame 111 the shader at
`0x600d5374` and the pipeline at `0x600cd378` began four bytes apart modulo
32 KiB. Their flash lines alternated 86,697 times after first touches.
Moving only the 312-byte shader to `0x600eacf0` brought the full standalone
peak to 43.609 ms. Exchanging a second 128-byte section at `0x600ddd38`
with filler at `0x600967a4` brought it to 32.710 ms. Both placements had
zero spills over 478 draws. Two-way demand replay priced the first change
at about 1.04 ms in frame 111 and the second at less than 1 us.

To isolate the effect of branch prediction, we ran each placement through
frame 125 on the same board at segment 0 and 480 RPM. Each pair used the
same startup read, OR, write and barriers. We compared all allocated ELF
PROGBITS sections and verified a single changed byte at `0x60107db2`.
The control ORs the already-set ACTLR bit 12. The intervention ORs bit 13
to disable branch target address cache reads.

| Diagnostic placement | Normal prediction, peak of 124 draws | BTAC reads disabled |
| --- | ---: | ---: |
| Original | 74.755 ms | 34.433 ms |
| Both exchanges | 32.368 ms | 32.301 ms |

The placement gap shrank from 42.387 ms to 2.132 ms. This implicates
branch-target speculation in most of the regression. The experiment does
not identify a hardware index function. Shipping builds keep the normal
processor settings.

`layout_model.alias_switches` tracks the last physical flash line and its
section in each 32-byte slot modulo 32 KiB. Count a switch when the incoming
line has appeared before, its tag differs and execution crosses sections.
Skip ITCM. The extra address bit distinguishes offsets that the two-way
demand model maps to the same set. The score measures repeated interference
opportunities.

On December 30, 2026 a single Teensy 4.0 (6362390, segment 0, 480 RPM)
ran the 46-effect playlist at `6482f799e`, then the exchange, then a fresh
control. The exchange swapped the 344-byte RiverStones column shader at
`0x600e2154` with `ContourLayout::prepare` at `0x600fcb7c`. All other
section addresses stayed fixed. RAM1 and flash usage stayed constant.

| RiverStones | Original | Exchange | Fresh control |
| --- | ---: | ---: | ---: |
| Peak (ms) | 73.930 | 58.281 | 73.680 |
| Playlist spills | 1,531 | 0 | 1,532 |

The winning image peaked at 58.760 ms over 76,012 live draws. The developer
selected this layout for `d9267369b`. The draw ranges differed and neither
Knotwork nor AshCloud gained the required 250 µs against the fresh control.
This run passed the absolute timing limits without earning automatic promotion
or a two-board certificate.

In frame 1164 the refill gap to optimal eviction was 1.021 ms. The exchange
cut switches from 33,342 to 2,569 and the measured frame from 73.680 to
56.547 ms against the fresh control. For screening, use 0.5 µs per net
switch removed, a rounded scale from the AlienOcean and RiverStones trials
(roughly 0.46 and 0.56 µs). This gives 15.387 ms for the exchange. Both
cases informed the estimate. It has no independent calibration. The
`alias_screened_frame_us` estimate applies only to the original target
frame and can miss a shift in the peak to a different frame. Keep it
separate from the demand prediction and all qualification limits.

With local fallback enabled, the default solver tries `layout_alias` before
the global pass when a workload at or above 60 ms has recurrent conflicts.
Otherwise it uses remaining budget after the global pass. Examine measured
peak windows at or above 55 ms for up to two successive moves per window.
Require at least 4,096 switches in a pair. If both inputs are protected
and the measured peak reaches 60 ms, try the busiest movable contributor.
An ungated private hot input can trade places with an equally sized block
of untraced inputs. Prefer single hot or warm donors and screen by traffic
and demand refills. Compare up to four destinations from the same parent,
breaking demand ties by the worst refill increase in the other windows.

When gated moves are enabled and a pair still alternates at least 4,096
times in an effect at or above 60 ms, the search can reorder a run of up to
ten inputs owned only by that effect. Choose which inputs precede the
conflicting section and keep their relative order on each side. This gives
at most 512 orders. Screen the most promising orders for demand refills
and for trailing fetches of 32 and 64 bytes. Reject an increase in any of
the three counts. Check every gate and every address outside the run before
scoring the two orders with the fewest switches.

The candidate must reduce total switches in that window and pass the usual
replay controls before the next exchange can build on it. The journal records
both counts and the screening gain. Shortlist demand wins first. On an
exact tie in every modeled workload peak with the better baseline, allow
a selectable exchange from the incumbent to reach measurement if its
screening gain meets `min_gain_us`. Preserve all holds and timing limits.

When every ordered input matches the linked incumbent, Schema 2 candidates
with the same partition boundaries, stub order and group size reuse measured
fixed addresses. Reconstructing split linker islands from the probe shifted
586 entries by 3,264 bytes on the AlienOcean image. That error alone predicted a 406 us
AlienBrain regression for an AlienOcean-only exchange.


### Placement-independent virtual-line conflict hypergraph (TRG)

Full 46-workload compact trace replay takes tens of seconds per candidate,
which bottlenecks global search. Placing every actively traced movable section
$f \in \mathcal{F}_{\text{active}}$ at a **32-byte-aligned** address
($\text{addr}_f \equiv 0 \pmod{32}$) and phase-locking zone ends modulo
`16,384` bytes yields a placement-independent virtual-line representation:

1. **Movable active sections ($f \in \mathcal{F}_{\text{active}}$):** Because
   $\text{addr}_f \equiv 0 \pmod{32}$, every executed byte run
   `(f, offset, length)` decomposes deterministically into **virtual lines**
   $v = (f, k)$ for
   $k \in \{\lfloor \text{offset}/32 \rfloor \dots \lfloor (\text{offset}+\text{length}-1)/32 \rfloor\}$.
   Two distinct 32-byte-aligned active sections never share a physical 32 B
   cache line, and if $f$ starts at circular set color
   $c_f = \lfloor \text{addr}_f / 32 \rfloor \bmod 512 \in \{0, \dots, 511\}$,
   virtual line $(f, k)$ maps to cache set $(c_f + k) \bmod 512$.
2. **Fixed flash blocks ($g \in \mathcal{F}_{\text{fixed}}$, flash-only):**
   Exclude all non-flash selectors (`sel.startswith("itcm:")` or
   `region_for_address(addr) != "FLASH"`). Fixed flash sections and veneers
   (`prefix` before `hs_hot_layout_start`, `inter` between `warm_end` and
   `cold_start`, and `post_cold` after `cold_end`, including `.fini.__stub`
   veneers) are **not** 32-byte-aligned (`% 32` can be `4, 8, 16, 20, 24`) and
   multiple 8-byte veneers or small library helpers frequently share a single
   physical 32 B cache line. However, because each fixed block `b ∈ {0, 1, 2}`
   shifts as a rigid body by an exact integer multiple of `16,384` bytes under
   Section 6.2's phase locks, intra-block 32 B line sharing is 100% invariant!
   Decompose each fixed flash run `(g, offset, length)` at reference address
   $a = \text{ref\_addr}_g + \text{offset}$ into **block-physical virtual
   lines** $v = (\text{block\_id}(g), \ell)$ for
   $\ell \in \{\lfloor a / 32 \rfloor \dots \lfloor (a + \text{length} - 1) / 32 \rfloor\}$.
   Adjacent veneers sharing line $\ell$ share **one** virtual-line ID with
   constant cache set $\ell \bmod 512$. Requiring `warm_end` and `cold_end` to
   advance past `hot_layout.align_up(last_active_end, 32)` ensures no active section ever
   shares its trailing 32 B line with the next fixed block.

Under any non-overlapping 32-byte-aligned placement with zone-boundary line
separation, distinct virtual lines map 1-to-1 to distinct physical flash lines.
Under 2-way LRU from a cold window start, total window refills equal compulsory
first touches plus recurrent conflict misses:

$$\text{lru\_cold\_refills}(w) = V_w + \sum_{(u, D) \in \mathcal{E}_w} \text{count}(u, D) \cdot \mathbf{1}\!\left[\bigl|\{v \in D : \text{set}(v) = \text{set}(u)\}\bigr| \ge 2\right]$$

where $V_w$ is the number of distinct virtual lines executed in window $w$ and
$D$ is the set of distinct virtual lines accessed strictly between consecutive
touches of $u$. Because $m \le 2$ gives zero steady-state conflict misses under
**both** 2-way `lru` and 2-way `round_robin`, the graph helps identify safe
placements. The identity above assumes unpruned episodes. A zero estimate
after truncation cannot certify a conflict-free layout. Layer 4 evaluates
packed finalists with exact round-robin replay and both refill costs.
Naive pairwise conflict graphs (penalizing $\text{set}(u) = \text{set}(v)$) are
invalid because $m = 2$ has zero conflict cost.

The cold extraction target is under 15 s across eight workers for the
Section 8 benchmark. Use these three speed and memory rules.

1. **Window-local dense bit indices (`0 .. V_w - 1`):** Number only the
   distinct virtual lines executed within window $w$ (`V_w <= 1,600`, keeping
   each Python `int` bitmask under `<= 200 B`, rather than global `15,000`-bit
   masks across the binary).
2. **`O(1)` multi-line `repeat > 1` collapsing:** Any single-section run
   `(f, offset, length, repeat)` spanning $L \le 512$ contiguous lines with
   `repeat > 1` maps its $L$ lines to $L$ **distinct** cache sets under every
   color $c_f$. Iterations `2 .. repeat` only see the other $L - 1$ lines of
   that same run (zero same-set competitors!) and therefore contribute **zero**
   conflict refills under every placement. Collapse iterations `2 .. repeat` in
   `O(1)` during episode extraction.
3. **Full-window counting before top-$M$ truncation:** Accumulate `(u_id, D_bitset) -> count`
   across the **entire** window first (using per-active-line intervening masks
   rather than `O(V_w)` list slicing), then if unique episodes exceed
   `max_episodes_per_window` (default `50,000`), retain the top
   `max_episodes_per_window` episodes sorted by `(-count, u_id)` (never
   truncating by timestamp order, which would drop the second half of long
   frames like `Knotwork:s0`'s `392,772` unique episodes) and record
   `unmodeled_reuses` explicitly.

Register `"trg"` in `layout_cache.CACHED_STAGES` and cache extracted TRG data
under `build/layout_opt/cache/trg/` keyed by
`(hex_sha256, manifest_sha256, parent_layout_sha256, compact_traces_digest, max_episodes_per_window, TRG_SCHEMA_VERSION)`,
storing:

1. **Dirty-set-indexed bitmask reuse-episode tables (for `< 1 ms` incremental
   polishing in Layer 2b):** Store episodes bucketed by `u_id` alongside
   persistent per-window `set_mask[w][0..511]`. Because a full 92-window scan
   of `50,000`-episode tables takes `~100–150 ms` in CPython (`~40 ms` on
   `Knotwork:s0` alone), Layer 2b MUST maintain per-window conflict counts
   incrementally: when section $f$ moves from $c_{\text{old}}$ to
   $c_{\text{new}}$, XOR its virtual-line bits out of `set_mask` on old sets
   $S_{\text{old}} = \{(c_{\text{old}} + k) \bmod 512\}$ and into new sets
   $S_{\text{new}} = \{(c_{\text{new}} + k) \bmod 512\}$, and re-evaluate
   `(D_bitset & set_mask[s]).bit_count() >= 2` **only** for episodes whose
   reused line $u$ currently maps to $s \in S_{\text{old}} \cup S_{\text{new}}$
   (`~2–8` of `512` sets $\implies \sim 0.3\text{–}0.8\text{ ms}$ per move!).
2. **Cycle-normalized loop-cluster hyperedges (for Layer 2 CP-SAT):** Group
   recurring episodes by undirected co-active working set $C_q = \{u\} \cup D$
   ($3 \le |C_q| \le C_{\max}$, default $C_{\max} = 16$). Because $N$
   iterations of a $k$-line loop emit $k$ distinct episodes each with
   `count = N`, define the **cycle-normalized pass frequency**:
   $$\text{freq}_{i, w, q} = \frac{1}{|C_q|} \sum_{\substack{(u, D) \in \mathcal{E}_{i, w} \\ \{u\} \cup D = C_q}} \text{count}(u, D)$$
   Never sum raw episode counts without dividing by $|C_q|$: CP-SAT's cluster
   refill term $\text{freq}_{i, w, q} \cdot (2 z_{q, s} + e_{q, s})$ already
   multiplies by the number of colliding lines $m$ per cycle, so omitting
   $1 / |C_q|$ overcounts misses by $3\times\text{–}16\times$ and makes CP-SAT
   infeasible.

### Model parameters, calibration flag and floor

Two device experiments fix `ModelRecord` ([phantasm_icache_model.json](../../tools/phantasm_icache_model.json)).
Note that `phantasm_icache_model.json` currently carries
`"microbenchmark_only": true` (`policy_measured: true`,
`refill_cost_measured: true`, `replacement_policy: "round_robin"`):

- **Calibration status.** Stages 4 and 5 use the same `ModelRecord.calibrated`
  decision. The current costs are provisional. Require measured costs and a
  passing held-out report under Phase 5 before removing the provisional
  multipliers (1.25× on added refills and 0.75× on removed refills).
- **Objective-aware assumption checks.** Apply
  `check_assumption_predictions` to all traced windows and controls
  under cold, warmup and adversarial starts. Check LRU, round-robin and
  PLRU until the policy is measured, then use the measured policy. For
  `headroom_value` require candidate value at least equal to the reference
  under each assumption. For `max_min` require at least the reference
  minimum headroom. Empty warmup duplicates cold for scoring only.

Before search, Stage 3 replays each workload at 1,024-line fully associative
capacity under both LRU and Belady optimal eviction (`compute_workload_floor`).
Sum the counters of independent windows, including `CacheReplayComparison`
fields. Use the incumbent refill gap times the model's upper cost for
`recoverable_us`. For each window sum the switches of pairs reaching
4,096 and take the maximum across windows as `peak_alias_switches`.
For each window multiply its count by 0.5 µs and cap the credit at the
measured time above 55 ms. Keep the largest credit as `alias_opportunity_us`.
An unmeasured or already safe frame earns no credit. Use the larger of
the two screens for eligibility. Exclude workloads below `min_gain_us` from active gain
targeting and `QualificationPolicy.target_min_gains_us`. Keep them under
every control. This protects a floor workload such as HyperLattice without
creating an impossible gain requirement in Stages 6–7. Recompute floors
on relinked finalists in Stage 5 for **both** raw and compact traces.
Changing from 4 B to 32 B alignment can change physical line spans.

## 5. Whole-image objective

### Controls, regression protection and the 55 ms safe ceiling

Use three controls on every comparable protected workload:

| Control | Purpose |
|---|---|
| `reference` (same-source baseline anchor before challenger changes) | Isolate the change due to placement |
| `last_qualified` | Expose regressions since the previous promotion |
| `fixed_baseline` (persisted via `layout_qualify.BaselineLedger`) | Prevent successive small losses accumulating across promotions |

Persist `BaselineLedger` in `baseline_ledger.json` in an explicit state
directory or beside the default per-tree directories. Reuse the same
ledger across promotions (initialize it from the first approved baseline
when absent, with no automatic reset). For each paired comparison use the
difference of maxima over the full matched interval, even when peak frames
differ. Missing policy, incomplete pairs, changed context or an exceeded
allowance blocks automatic recommendation.

Unless overridden by an explicit per-workload policy table, default regression
allowances scale with a workload's distance from the `60,000 µs` qualification
limit using `SAFE_CEILING_US = 55,000 µs` and
`DEFAULT_TIGHT_ALLOWANCE_US = 150 µs`:

- **Tight workloads ($\text{control\_peak} \ge 55{,}000\text{ }\mu\text{s}$):**
  Allowance is `150 µs` under both objectives.
- **Headroom-rich workloads ($\text{control\_peak} < 55{,}000\text{ }\mu\text{s}$):**
  - Under `objective == "headroom_value"` (default): allowance is
    $\max(150\text{ }\mu\text{s},\, 55{,}000\text{ }\mu\text{s} - \text{control\_peak})$,
    enforcing the `55,000 µs` safe ceiling while letting `ln(h)` govern slack
    trades below `55 ms`.
  - Under `objective == "max_min"`: allowance is
    $\max(150\text{ }\mu\text{s},\, \min(5{,}000\text{ }\mu\text{s},\, \operatorname{round}(0.25 \cdot (55{,}000\text{ }\mu\text{s} - \text{control\_peak}))))$.

### Baseline anchor consistency when an incumbent recipe is active

Stage 2 builds the shipping image with `tools/phantasm_layout.json` applied
(e.g., `"applied with separate departure placement"`), and `--profile` baseline
timings (`anchor_peak_us`, window `anchor_us`) are measured on **that shipping
incumbent image**, NOT on the un-reciped probe `ref_state`! Anchoring
un-reciped `ref_state` refills to incumbent-measured `anchor_us` causes massive
prediction errors whenever a challenger omits the incumbent's `"departure"`
placement (e.g., hiding a `+6.92 ms` `Knotwork:s0` regression until Stage 5
relinks!).

Stage 4 MUST therefore compute each window's **incumbent baseline refills**
$R^{\text{inc}}_{i, w}$ by replaying the compact trace on Stage 2's actual
`build_audit.manifest` placement (`incumbent_placement`), and predict every
candidate (including un-reciped `ref_state`!) relative to that measured anchor:

$$u_{i, w}(\text{cand}) = \text{anchor}^{\text{inc}}_{i, w} + \sum_{c} \text{cost}_c \cdot \bigl(R_{i, w, c}(\text{cand}) - R^{\text{inc}}_{i, w, c}\bigr)$$

Include `"incumbent"` (when compatible) and un-reciped `"reference"` in the
scored candidate pool using the same formula so every predicted µs figure
shares one physical timing anchor.

### Predicted headroom and ranking order

Workload $i$'s predicted peak is the **maximum across its traced windows** (and
any untraced anchor peak):

$$U_i = \max\!\left(\text{untraced\_anchor}_i,\, \max_{w \in \text{windows}(i)} u_{i, w}\right), \qquad h_i = 60{,}000\text{ }\mu\text{s} - U_i$$

Never sum deltas across windows of the same workload: improving a 42 ms window
cannot mask a regression on that workload's 58 ms peak window.

A candidate is **admissible** when $U_i < 60{,}000\text{ }\mu\text{s}$ (whenever
that workload's anchor peak is $< 60{,}000\text{ }\mu\text{s}$), every modeled
workload stays within its allowance against all active controls, and
`holds_under_alternatives` is true. Comparable admissible candidates not held
for unknown-workload direct measurement rank by (`rank_candidates` in
[layout_model.py](../../tools/layout_model.py)):

1. **Primary objective:**
   - If `objective == "headroom_value"` (default): largest
     $V(h) = \sum_{i} v(h_i)$ where $v(h) = \ln(h)$ for $h \ge 1\text{ }\mu\text{s}$
     and $h - 1$ for $h < 1\text{ }\mu\text{s}$, then largest $\min_i h_i$.
   - If `objective == "max_min"`: largest $\min_i h_i$, then largest mean of
     the smallest three headrooms.
2. **Tie-breakers (ascending):** `moved_bytes`, `padding_bytes`,
   `locality_cost`, schema-prefixed `canonical_recipe_key` (`(1, ...)` for
   Schema 1, `(2, ...)` for Schema 2, `()` for `"reference"` so cross-schema
   tuple comparison never mixes `int` and `str`), `candidate_id != "reference"`,
   `candidate_id`.

Phase 4 in Section 8 adds a residual-conflict tie-break between items 1
and 2 and an optional minimum-margin filter before ranking.

## 6. Global search

### 6.1 Implemented Schema 1 baseline and observed limitations

[layout_search.py](../../tools/layout_search.py) currently implements Schema 1
interval permutations (`"schema": 1`, with `"allow_gated": true`, conflict-set
target coloring into single-effect `free_sets`, 8-worker target-first
pre-screening at `>= 28` refills, and per-candidate atomic checkpoints in
`search_checkpoint.json`). Live 46-effect runs exposed four structural limits
of Schema 1 greedy local search:

1. **Evaluation latency (`~30–160 s` per 46-effect candidate):** Streaming 46
   binary traces per candidate limits a 1-hour run to ~30–100 full evaluations.
2. **Single-move plateaus on $m \ge 3$ collisions:** Moving one section out of
   a 3- or 4-way set collision (`Knotwork`, `Filigree`, `Iridescence`,
   `AshCloud`) often leaves 3 lines colliding (`0` immediate refill gain,
   `stagnant=2/2`), trapping greedy hill-climbing.
3. **Domino address shifts (`touched=33/46` workloads):** Reordering sections
   in a contiguous list without `mod 16 KiB` anchors shifts `(addr // 32) % 512`
   for hundreds of downstream sections.
4. **Dropped `"departure"` placement & probe `cold_offset = 0` drift:** Schema 1
   candidates dropped `tools/phantasm_layout.json`'s `"departure"` block
   (`+6.92 ms` on `Knotwork:s0` caught in Stage 5) and computed `cold_offset = 0`
   from `probe.map` instead of `7,594 B` (`+0x1DA0` drift caught in Stage 5).

### 6.2 Schema 2 global modulo-16 KiB solver

The default `--solver cpsat` path combines four layers. Without OR-Tools it
logs a warning and starts the standard-library polisher at the aligned seed.
Keep `--solver local` available for Schema 1. The budgets below define the Section 8 baseline.
The current solver takes the first configured global seed, polishes each
returned coloring for 8,000 proposals and can run one 12,000-proposal
repair after the first exact result. Phase 3 replaces that search policy.

#### Mandatory linker, stub-island & probe invariants

1. **[hot_layout.py](../../tools/hot_layout.py) stays Python stdlib-only.**
   Routine `pio run` firmware builds invoke `hot_layout.py` and must never
   import `ortools`, `unicorn` or `numpy`. Because `requirements/dev.txt` uses
   `--require-hashes` for CI, do not add `ortools` to `requirements/dev.txt`;
   lazy-import `ortools.sat.python.cp_model` inside `layout_cpsat.py`.
2. **Keep `--stub-group-size=-2031616` in [teensy_hot_layout.py](../../tools/teensy_hot_layout.py).**
   The earlier group size of 1,164,008 B left only 10,720 B of pre-stub
   slack in the historical image. A 16 KiB phase shift could split the
   island, inject stubs inside a fragment and change veneer identities.
   Check the map for a single trailing `.fini.__stub` island, enforce all
   linker assertions and recertify traces when the mapping changes.
3. **Always load `ReferenceState` from real `probe.elf` + `probe.map` (never
   fall back to `firmware.map`) and simulate the intermediate linker block
   exactly.**
   - In post-link `firmware.map`, `hs_hot_layout_column_start == hs_hot_layout_column_end`
     (empty, because `phantasm_warm_layout.ld` already consumed those 34 column
     sections), silently dropping 34 sections from `warm`! If `probe.elf` /
     `probe.map` are missing on a warm `fw-cache` hit, run the probe link via
     `teensy_hot_layout.py` to materialize them.
   - In [phantasm.ld](../../tools/phantasm.ld), the **fixed intermediate linker
     block** between `phantasm_warm_layout.ld` (`warm_end`) and
     `phantasm_cold_layout.ld` (`cold_start`) consists of sections from
     `{"libm.a", "libc_nano.a", "libstdc++_nano.a", "libg_nano.a", "libgcc.a"}`,
     `*(.text.*construct_effect*)`, and `*(.text._ZN*4initEv)` **that were NOT
     already consumed by `hot` or `warm`** (`7,594 B` in the real link vs
     `25,752 B` in `probe.map`, with alignments up to `16 B` in
     `libc_a-memchr.o` and `8 B` in `libm.a`/`libgcc.a`; `probe.map` places
     `.text.unlikely*` before `.text.hot*`, which previously caused
     `layout_pipeline.py` to clamp `cold_start - warm_end` to `0`!).
   - Both `hot_layout.py` and `layout_search.py` MUST load ELF alignments for
     **all** non-stub `FLASH_OUTPUT` sections and compute exact `cold_start` by
     walking the probe-ordered intermediate-block candidates not in
     `used_hot_warm`:
     ```python
     cold_start = planned_end(program, [k for k in probe_inter if k not in used_hot_warm], alignments, warm_end)
     ```
     Enforce `used_hot_warm ∩ set(probe_inter) == ref_used_hot_warm ∩ set(probe_inter)`
     and `warm_end % 16384 == ref_warm_end % 16384` (which automatically
     preserves `warm_end % 16`), making `cold_start - warm_end` (`7,594 B`) and
     every intermediate-block function's cache set 100% invariant!
   - Likewise, lock `cold_end % 16384 == ref_cold_end % 16384` (anchored to the
     un-reciped reference layout's `ref_warm_end` and `ref_cold_end`, adjusting
     Stage 2 `extra_placement` addresses by `(ref_block_start - inc_block_start)`
     when Stage 2 was built with an incumbent recipe) and shift `extra_placement`
     addresses in `compute_zones_placement` by exact multiples of `16,384 B`.
4. **Preserve all 47 per-gate sets in `ReferenceState.gated_by_effect`.**
   Store `gated_by_effect: dict[str, frozenset[SectionKey]]` directly from
   `{name: frozenset(hs.gated) for name, hs in program.hot_sets(effects).items()}`
   (`46` effects + `"Knotwork.columns"`). Never approximate `Gated(e)` by
   intersecting global `ref_state.gated` with `ref_state.owners` (which charges
   ungated warm/overflow shared functions to `ForkFest`, inflating its gate to
   `1,808 > 1,024` lines and making every 32B-aligned coloring infeasible!).

#### Schema 2 recipe specification (`"schema": 2`)

Extend `hot_layout.py` (`apply_recipe`, `measured_order`, `write_plan`) and
`layout_reference.py` (`resolve_recipe_against_reference`) to support `"schema": 2`
alongside `"schema": 1`:

```json
{
  "schema": 2,
  "solver_version": "trg-cpsat-2.0",
  "inputs": {
    "<label>": ["<sha256(input_name)>", 1128, 4, ["ForkFest"]]
  },
  "zones": {
    "hot": [16, "<label_a>", "<label_b>"],
    "warm": ["<label_c>", 32, "<label_d>"],
    "cold": ["<label_e>", 12]
  },
  "phase_locks": {
    "hot_start_mod_16k": 0,
    "warm_end_mod_16k": 11246,
    "cold_end_mod_16k": 14488
  }
}
```

Exact exception boundary and validation rules in `hot_layout.py` (stdlib-only,
so routine `pio run` builds fall back cleanly on C++ source edits instead of
aborting):

- **Raise `LayoutError` (malformed recipe JSON, independent of `program`):**
  unknown `"schema"`, missing required top-level keys (`"inputs"`, `"zones"`,
  `"phase_locks"`), `"departure"` key present on Schema 2 (Schema 2 folds all
  steady/departure sections directly into `zones`), pad entry failing
  `type(entry) is int and entry > 0` (rejecting `bool`, `0`, and negative ints),
  duplicate label across `zones["hot"] + zones["warm"] + zones["cold"]`, or
  label set in `zones` not equal to `set(inputs.keys())`.
- **Raise `RecipeDrift` (any mismatch between a well-formed recipe and the
  current probe `program`, caught by `apply_recipe` to fall back to reference):**
  1. **Cross-zone partition & cold-filler freedom:** The resolved section keys
     across `zones["hot"] ∪ zones["warm"] ∪ zones["cold"]` must equal the exact
     set `ref_hot ∪ ref_warm ∪ ref_cold` (`100%` of reference `hot`, `warm`, and
     `cold` sections placed exactly once, leaving zero unplaced `ref_cold`
     sections for post-cold `*(.text.unlikely*)`). Every gated section
     ($\bigcup_{g} \text{gated\_by\_effect}[g]$) must reside in `zones["hot"]`
     (keeping linker-patch checks and map layout clean); non-`.text.unlikely*`
     sections from `ref_hot ∪ ref_warm` must reside in
     `zones["hot"] ∪ zones["warm"]`; **untraced `.text.unlikely*` filler
     sections from `ref_cold` MAY be placed in `zones["hot"]`, `zones["warm"]`,
     or `zones["cold"]`** to fill inter-color alignment gaps without wasting
     flash bytes (because `ref_cold` already excludes `COLD_EXCLUDED_LIBRARIES`
     and `construct_effect`, moving `.text.unlikely*` fillers into `hot`/`warm`
     leaves both the intermediate block and post-cold `*(.text.unlikely*)`
     100% invariant!).
  2. **Input fingerprint match:** Every `inputs[label]` matches
     `(sha256(input_name(key)), size, alignment, sorted(owners))` and
     `used_hot_warm ∩ set(probe_inter) == ref_used_hot_warm ∩ set(probe_inter)`.
  3. **Phase-lock match:** `(hs_hot_layout_start % 16384) == phase_locks["hot_start_mod_16k"]`,
     `(warm_end % 16384) == phase_locks["warm_end_mod_16k"]`, and
     `(cold_end % 16384) == phase_locks["cold_end_mod_16k"]` (computed via the
     exact intermediate-block simulator).
  4. **47-gate static hot check:** Across all 47 gates in `hot_sets`, distinct
     physical cache lines in each set satisfy `<= MAX_LINES_PER_SET` (`2`).
- When applied, `write_plan` emits `ASSERT(ABSOLUTE(.) == ...)` at the end of
  all three fragments (`hot`, `warm`, and `cold`).

#### Layer 1: Virtual-line TRG & feasible 32 B seed generator (`layout_trg.py`)

Given `ReferenceState` (`3,502` movable sections on current Phantasm) and the
46 `CompactTraceMeta` / `*.runs.bin` files:

1. **Partition movable & fixed flash sections:**
   - $\mathcal{F}_{\text{active}}$ (`~1,354` sections on current Phantasm:
     `587` hot, `332` warm, `435` cold): movable sections in
     `ref_hot ∪ ref_warm ∪ ref_cold` that execute `>= 1` run in any ordered
     trace OR belong to any gate in `gated_by_effect`. Further split into:
     - $\mathcal{F}_{\text{contested}}$ (`~250–350` sections): active sections
       appearing in conflict clusters of workloads with
       `max(recoverable_us, alias_opportunity_us) >= min_gain_us` (or sharing
       one of the 47 gates with a contested section). Solved jointly by
       CP-SAT in Layer 2.
     - $\mathcal{F}_{\text{uncontested}}$ (`~1,000` sections): active sections
       touched only once at setup/transition or owned solely by Belady-floor
       workloads. Initialized to feasible 32B-aligned `c_seed[f]`, held fixed
       during the initial global CP-SAT pass to keep Boolean count `< 200,000`,
       and eligible to move during LNS and Layer 2b polishing.
   - $\mathcal{F}_{\text{fixed}}$: flash-only selectors in `extra_placement`
     (`not sel.startswith("itcm:") and region_for_address(addr) == "FLASH"`),
     decomposed into block-physical virtual lines `(block_id, ref_phys_line)`
     as specified in Section 4.
   - $\mathcal{F}_{\text{filler}}$ (`~2,148` sections, including `1,813` small
     `.text.unlikely*` sections averaging `85 B`): untraced, non-gated movable
     sections reserved as zero-cost gap fillers across `hot`, `warm`, and `cold`
     in Layer 3.
2. **Generate a 0-violation 32-byte-aligned seed coloring `c_seed` (stdlib):**
   Never seed 32B-aligned solvers from 4-byte-aligned reference addresses
   `(ref_addr >> 5) & 511` (expanding small adjacent gated sections to disjoint
   32 B lines violates all 47 gates!). Instead, run `hot_layout.plan_layout`
   once with `align_32 = {k: max(32, a) if k in F_active else a for k, a in alignments.items()}`
   to obtain a guaranteed **0-violation** 32B-aligned initial placement and set
   `c_seed[f] = (seed_addr[f] >> 5) & 511` (`< 0.2 s` in stdlib Python).
3. **Extract & verify TRG:** Run 8-worker window extraction (Section 4) and
   self-check on at least one multi-section window that unpruned
   `V_w + sum(episode_misses)` at `c_seed` equals
   `full_replay_two_way(lines, policy="lru", initial_state="cold").refills`
   with **zero** discrepancy.

#### Layer 2: Joint OR-Tools CP-SAT ring coloring (`layout_cpsat.py`)

Solve for `color[f] = c_f ∈ {0, ..., 511}` over $f \in \mathcal{F}_{\text{contested}}$
(with $f \in \mathcal{F}_{\text{uncontested}}$ fixed at `c_seed[f]` during the
coarse global pass and unfrozen per-neighborhood in LNS):

1. **One-hot ring variables & safe alignment lookup:**
   For each $f \in \mathcal{F}_{\text{contested}}$ and legal color
   $c \in \{0, \dots, 511\}$ satisfying `(zone_base_align + 32 * c) % align_f == 0`
   (aligning `warm` and `cold` starts to $\max_{g \in z} \text{align}_g$ if any
   section has $\text{align}_g > 32$), create Boolean `x[f, c]` with
   `sum_c x[f, c] == 1` and hint `model.AddHint(x[f, c_seed[f]], 1)`.
   For a single virtual line $v = (f, k)$ ($0 \le k < L_f$),
   $\text{occ}((f, k), s) = x.\text{get}((f, (s - k) \bmod 512),\, 0)$ (using
   `.get(..., 0)` so illegal odd colors when $\text{align}_f > 32$ return `0`
   instead of `KeyError`). Section $f$'s total line multiplicity on set $s$ is
   $\sum_{k=0}^{L_f - 1} \text{occ}((f, k), s)$, which automatically sums
   wrapped lines $(f, k)$ and $(f, k + 512)$ when $L_f > 512$ ($\text{size}_f > 16\text{ KiB}$).
2. **Hard constraints:**
   - **47-gate static hot check (`<= 2 lines/set`):** For every gate
     $g \in \text{gated\_by\_effect}$ (`46` effects + `"Knotwork.columns"`) and
     every set $s \in \{0, \dots, 511\}$:
     $$\sum_{f \in \text{gated\_by\_effect}[g]} \sum_{k=0}^{L_f - 1} \text{occ}((f, k), s) \le 2$$
   - **Tight active-byte page-depth cap (prevents Layer 3 padding blowup):**
     For each zone $z \in \{\text{hot}, \text{warm}, \text{cold}\}$ and set $s$,
     bound active line depth by **active 32B-aligned bytes** (never total zone
     bytes including fillers!):
     $$\sum_{f \in \mathcal{F}_{\text{active}} \cap z} \sum_{k=0}^{L_f - 1} \text{occ}((f, k), s) \le P_{z, \max}, \qquad P_{z, \max} = \left\lceil \frac{\sum_{f \in \mathcal{F}_{\text{active}} \cap z} 32 L_f}{16{,}384} \right\rceil + 1$$
3. **Channeled cliff-exact 2-way conflict variables (`0, 0, 0, 3, 4, ...`):**
   For each workload $i$, window $w$, cycle-normalized cluster
   $(C_q, \text{freq}_{i, w, q})$ and set $s$ reachable by $\ge 3$ lines of $C_q$,
   let $m = \sum_{v \in C_q} \text{occ}(v, s)$. Introduce binary
   $z_{q, s} \in \{0, 1\}$ and integer $e_{q, s} \in \{0, \dots, |C_q| - 2\}$
   with **both** lower and upper channeling bounds (eliminating branch-and-bound
   slack symmetry on non-peak windows):
   $$m - 2 \le (|C_q| - 2)\, z_{q, s}, \qquad 3\, z_{q, s} \le m, \qquad e_{q, s} \ge m - 2, \qquad e_{q, s} \le (|C_q| - 2)\, z_{q, s}$$
   Cluster refills on set $s$ are $\operatorname{round}(\text{freq}_{i, w, q} \cdot (2 z_{q, s} + e_{q, s}))$.
   Sum across clusters and sets to form $\hat{R}_{i, w}(x)$.
4. **Seed-anchored decimicrosecond (`0.1 µs`) window epigraph & asymmetric
   provisional costs:**
   Let $\text{anchor\_seed}_{i, w}$ be the exact `round_robin` predicted window
   time (in µs) of the seed layout $x_{\text{seed}}$ (anchored to Stage 2's
   incumbent manifest per Section 5), and let $c_{i, w}$ be the window's
   effective conflict refill cost (`model.nonsequential_refill_cost_us`,
   `0.8952 µs`). Define $\Delta \hat{R}_{i, w}(x) = \hat{R}_{i, w}(x) - \hat{R}_{i, w}(x_{\text{seed}})$
   (identically `0` at $x = x_{\text{seed}}$!). In integer **`0.1 µs`
   (`decimicroseconds`, where `60,000.0 µs == 600,000`)**:
   - If `calibrated`:
     $\hat{u}_{i, w} \ge \operatorname{round}(10 \cdot \text{anchor\_seed}_{i, w}) + \operatorname{round}(10 \cdot c_{i, w}) \cdot \Delta \hat{R}_{i, w}(x)$.
   - If `not calibrated` (`c_high = 1.25 * c_{i,w}`, `c_low = 0.75 * c_{i,w}`):
     enforce **both** linear epigraph inequalities (convex max with zero
     binaries since $c_{\text{high}} \ge c_{\text{low}} > 0$):
     $$\hat{u}_{i, w} \ge \operatorname{round}(10 \cdot \text{anchor\_seed}_{i, w}) + \operatorname{round}(10 \cdot c_{\text{high}}) \cdot \Delta \hat{R}_{i, w}(x)$$
     $$\hat{u}_{i, w} \ge \operatorname{round}(10 \cdot \text{anchor\_seed}_{i, w}) + \operatorname{round}(10 \cdot c_{\text{low}}) \cdot \Delta \hat{R}_{i, w}(x)$$
   Per-workload peak $\hat{U}_i \ge \hat{u}_{i, w}$ ($\forall w$) and
   $\hat{U}_i \ge \operatorname{round}(10 \cdot \text{untraced\_anchor}_i)$. Let
   $U^{\max}_i = \operatorname{round}(10 \cdot \min_{\text{ctrl}}(\text{ctrl\_peak}_{i, \text{ctrl}} + \text{allowance}_{i, \text{ctrl}}))$
   (capped at `599,999` whenever $\text{ref\_peak}_i < 60{,}000.0\text{ }\mu\text{s}$).
   Introduce non-negative repair slack $\sigma_i \ge 0$ with
   $\hat{U}_i - \sigma_i \le U^{\max}_i$ and penalize $-10^7 \sum_i \sigma_i$ in
   the objective so CP-SAT remains feasible even if `x_seed`'s 32 B expansion
   initially nudges a tight workload slightly over $U^{\max}_i$, driving
   $\sigma_i \to 0$ first! Define decimicrosecond headroom
   $\hat{h}_i = \max(10,\, 600{,}000 - \hat{U}_i)$.
5. **Unit-matched concave `headroom_value` secant upper envelope (`0.1 µs` knots):**
   Scale knot vector to decimicroseconds
   $K_{0.1} = (10, 250, 500, 1000, 2000, 4000, 7500, 12500, 20000, 35000, 50000, 80000, 130000, 200000, 320000, 450000, 600000)$
   (`1.0 µs .. 60,000.0 µs`). Constrain integer log-utility $y_i$ (scaled by
   $10^4$) for each adjacent pair $(k_a, k_b)$ in $K_{0.1}$ using `math.floor`
   for a sound upper envelope on $\ln(\hat{h}_i / 10)$:
   $$y_i \le \left\lfloor 10^4 \ln(k_a / 10) + 10^4 \frac{\ln(k_b / k_a)}{k_b - k_a} (\hat{h}_i - k_a) \right\rfloor$$
   Maximize $\sum_i y_i - 10^7 \sum_i \sigma_i$ (or $h_{\min} - 10^7 \sum_i \sigma_i$
   for `--objective max_min`).
6. **Global solve + LNS (`--cpsat-time-limit-s`, default `120.0` s):**
   When the search has a wall-clock limit, cap the combined solver budget at
   half the remaining time to leave room for packing and replay.
   Run global CP-SAT over $\mathcal{F}_{\text{contested}}$ (`60–80%` of budget,
   `num_search_workers = workers`), retaining up to `8` diverse solutions from
   `CpSolverSolutionCallback` with active-color Hamming distance `>= 16`. Use
   the remaining `20–40%` budget for **Large Neighborhood Search (LNS)**: score
   the incumbent on Layer 1's dirty-set bitmask evaluator, pick the `16` sets
   with highest marginal headroom loss $\sum_i \Delta u_{i, s} / h_i$, unfreeze
   all $\mathcal{F}_{\text{active}}$ sections (both contested and uncontested!)
   touching those sets, and re-solve in `1–3 s` per LNS step.

#### Layer 2b: Incremental dirty-set bitmask polisher & stdlib fallback

Starting from each retained CP-SAT coloring (or directly from `c_seed` when
`ortools` is absent or the CP-SAT budget is zero):

1. Maintain persistent `set_mask[w][0..511]` and incrementally update only dirty
   sets $S_{\text{old}} \cup S_{\text{new}}$ per move (`~0.3–0.8 ms` per 46-effect
   move evaluation).
2. Run Late-Acceptance Hill Climbing (`L = 50`) / Simulated Annealing for
   `5,000–15,000` moves (`~3–10 s` per seed) proposing 1-section recolors,
   2-section swaps, and 3-way conflict cascades while preserving all 47 gates in
   `gated_by_effect` and per-zone $P_{z, \max}$ caps. Retain up to `16` diverse
   colorings (pairwise active-color Hamming distance `>= 16`).

#### Layer 3: Cross-zone filler-assisted 16 KiB ring packer (`pack_colored_zones`)

Convert each retained coloring `c[f] ∈ {0, ..., 511}` into a Schema 2 recipe
within `--max-added-padding-bytes` (default `65,536` B; `< 16 KiB` typical):

1. **Unified cross-zone filler pool:** Keep `gated` active sections in `hot`,
   remaining `ref_hot` active sections in `hot`, `ref_warm` active sections in
   `warm`, and `ref_cold` active sections in `cold`. Combine **all** untraced,
   non-gated fillers from `ref_hot ∪ ref_warm` (eligible in `hot` or `warm`)
   with **all `1,813` small `.text.unlikely*` fillers from `ref_cold`**
   (eligible in `hot`, `warm`, **or** `cold` per Schema 2 Rule 1!).
2. **Depth-first greedy ring sweep (`hot` from `hs_hot_layout_start`, `warm`
   from `hot_end`, `cold` from simulated `cold_start`):**
   - At cursor `at`, let `next_32 = hot_layout.align_up(at, 32)` and
     `s_cur = (next_32 >> 5) & 511`.
   - If `bucket[s_cur]` has legal-alignment active sections, pop one —
     **prioritizing buckets with highest remaining page depth** (preventing a
     straggler chain of same-color sections from forcing empty tail `16 KiB`
     revolutions!), tie-broken by call-graph adjacency and largest size — emit
     pad `next_32 - at` if nonzero, emit $f$, and set `at = next_32 + size_f`.
   - Otherwise choose the nearest occupied color `(s_cur + Δs) & 511`
     (`target_addr = next_32 + 32 * Δs`), greedily pack best-fit unplaced
     eligible fillers (including small `.text.unlikely*` fillers from `ref_cold`
     when filling `hot` or `warm` gaps!) into `[at, target_addr)`, and emit
     `target_addr - at` only for the residual sub-filler byte gap.
   - At zone end:
     - `hot`: pack any remaining non-`.text.unlikely*` `ref_hot` fillers.
     - `warm`: first advance `at` to `hot_layout.align_up(last_active_warm_end, 32)` (via
       filler or pad so no active `warm` section shares a 32 B line with the
       intermediate block), pack remaining non-`.text.unlikely*` `ref_warm`
       fillers, then fill/pad `at` to `at % 16384 == ref_warm_end % 16384`.
       Compute exact `cold_start` via the intermediate-block simulator.
     - `cold`: after all active `cold` sections are placed, advance `at` past
       `hot_layout.align_up(last_active_cold_end, 32)`, pack **all** remaining unplaced
       `ref_cold` `.text.unlikely*` fillers (guaranteeing `100%` `ref_cold`
       coverage across `hot ∪ warm ∪ cold`), and pad `at` to
       `at % 16384 == ref_cold_end % 16384`.
3. **Post-pack hard assertions:** Resolve through `resolve_recipe_against_reference`
   (`hot_layout.py` Schema 2 validator); assert `addr_f % 32 == 0` and
   `((addr_f >> 5) & 511) == c[f]` for all $f \in \mathcal{F}_{\text{active}}$;
   assert `warm_end` and `cold_end` phase locks; assert
   `added_padding_bytes <= max_added_padding_bytes` and total flash
   `< 1,998,848 B` ([teensy_budgets.json](../../tools/teensy_budgets.json)).

#### Layer 4: Exact hardware-policy (`round_robin`) 46-trace replay & Stage 5 handoff

1. Score `"reference"`, compatible `"incumbent"`, and the top `16–32` packed
   Schema 2 candidates in parallel (`ProcessPoolExecutor(max_workers=workers)`)
   through the **exact** `compact_traces/*.runs.bin` 2-way simulator under
   `model.replacement_policy` (`"round_robin"`), classifying sequential
   (`0.4884 µs`) vs non-sequential (`0.8952 µs`) refills and checking
   objective-aware `check_assumption_predictions`, checkpointing each
   candidate atomically to `search_checkpoint.json`.
2. Update Schema 2 integration points in `layout_search.py`,
   `layout_pipeline.py`, and `layout_cache.py`:
   - `TrialRecord.proposed_intervals`: record `len(recipe["intervals"])` for
     Schema 1 and `sum(len(v) for v in recipe["zones"].values())` for Schema 2.
   - Shortlist diversity (`_is_diverse`): measure active-section color Hamming
     distance (`>= 16` changed active colors) on Schema 2 recipes instead of
     reading `recipe.get("intervals", ())`. For exchanges of the same
     selector from one parent and workload, require distinct target
     addresses modulo 32 KiB instead. The first RiverStones placement
     peaked at 60.055 ms despite a similar switch reduction.
   - `solver_identity` in `layout_search.py` and `search_material` in
     `layout_pipeline.py` include
     `"hot_layout.py"`, `"layout_trg.py"`, `"layout_cpsat.py"`, `config.solver`,
     `config.max_added_padding_bytes`, `config.cpsat_time_limit_s`, and
     `config.max_episodes_per_window` so Stage 4 cache keys never collide across
     solvers or budgets.
3. In **Stage 5 (`verify_relinked_finalist`)** for Schema 2 finalists:
   - Pass `cold_selectors = ()` for `hot`, `warm`, and `cold` so Stage 5
     verifies **exact byte-for-byte predicted vs relinked addresses** across all
     three zones (including all 435 active `cold` sections!), and assert
     `(fin_addr - ref_addr) % 16384 == 0` on every flash selector in
     `extra_placement`. Anchor the fixed blocks to the applied Schema 2
     image when the recipe reproduces every ordered input, the exchange
     preserves zone boundaries and stub policy, and the complete predicted
     fixed flash partition matches that image. Otherwise use the probe.
   - Recompute `recomputed_floors` on `compact_traces` as well as raw traces.

## 7. Qualification and operation (Stages 6 & 7)

Run highest-risk slots, displaced consumers and stable controls first.
Alternate candidates with controls on the same board under matched schedules
(board serial, segment, predecessor, scheduled frames, seed and mode),
alternating which image runs first across repeats:

- **Stage 6 (`device_select`):** Measure each verified finalist on its affected
  workloads only, least headroom first, dropping a finalist at its first
  exceeded Section 5 allowance. Rank surviving finalists in
  `evaluate_device_shortlist` ([layout_qualify.py](../../tools/layout_qualify.py))
  by the active `config.objective` (`headroom_value` when
  `--objective headroom_value`, `max_min` when `--objective max_min`). Selection
  runs never serve as acceptance evidence.
- **Stage 7 (`qualify_and_recommend`):** Rebuild the winning finalist cleanly,
  verify identical `hex_sha256`, and require independent full-playlist
  qualification across two distinct boards at 480 RPM, standalone segment 0
  ([qualify_phantasm.py](../../tools/qualify_phantasm.py)). Every observed live
  peak must be strictly below `60,000 µs` with zero spills (`> 62,500 µs`),
  zero DMA overruns, contiguous live frames, positive setup margins, fresh
  capture digests/receipts distinct from selection runs, all three Section 5
  controls passing (against `BaselineLedger` for `fixed_baseline`), and every
  eligible predeclared target
  (`max(recoverable_us, alias_opportunity_us) >= min_gain_us`) improving by
  at least `min_gain_us`. Save the three-control comparison in
  `regression_report.json` even when acceptance fails.
- Write `recommendation.json` and, for a recommended winner, `winner_recipe.json`.
  Leave `tools/phantasm_layout.json` unchanged and restore approved baseline
  firmware through the shared device lock (`tools/device_lock.sh`) after trials.

## 8. Delivery, performance targets and falsification

### CLI & `PipelineConfig` flags

Keep the following options consistent on both `tools/layout_pipeline.py`
(`just optimize-layout`) and `tools/flash_layout.py search`:

- `--solver {cpsat,local}` (default `"cpsat"`, falling back with a logged
  notice to stdlib Layer 2b when `ortools` is not installed).
- `--max-added-padding-bytes INT` (default `65536`).
- `--cpsat-time-limit-s FLOAT` (default `120.0`).
- `--max-episodes-per-window INT` (default `50000`).

### Delivery sequence

| Phase | Primary deliverable | Decision |
|---|---|---|
| [1. Measurement](#phase-1-measurement-and-attribution) | Paired solver comparisons and a locked replay audit | Which components earn their runtime? |
| [2. Fidelity](#phase-2-exact-scoring-and-adaptive-trace-coverage) | Exact indexed scoring, optional native backend and adaptive peak traces | Can we trust timing order and coverage? |
| [3. Exploration](#phase-3-search-diversity-and-replay-feedback) | Independent starts, adaptive neighborhoods and iterative corrections | Can search find the pilot's quality unaided? |
| [4. Objective](#phase-4-residual-conflicts-and-robustness) | Conflict tie-break and worst-margin frontier | Which trade-offs remain admissible? |
| [5. Qualification](#phase-5-hardware-calibration-and-independent-qualification) | Held-out hardware validation and a fresh device decision | Does the winner qualify for explicit promotion? |

### Evidence and benchmark protocol

The reference experiment at `9b38b303f` used 46 workloads, 92 cold windows,
53,806,485 compact runs, 1,435 active sections, seed 1 and the same incumbent
anchor throughout. The incumbent HEX SHA-256 was
`3efe7ff287759e71c5c94fd995d74e86868a1b39e662f4a9b385d274130156d4`.
The LG Gram run used Python 3.12, OR-Tools 9.15.6755, eight workers, 120 s for
CP-SAT and 17 scored proposals including the incumbent. It took 461.72 s
with cached graphs and 3.93 GB peak sampled aggregate working set. A separate
graph extraction took 66.44 s under contention. The local comparison stopped
after five steps. Use the paired trials below for solver comparisons.

| Historical layout | Sum of log headroom | Refills above its own Belady floor | Worst predicted live peak |
|---|---:|---:|---:|
| Incumbent | 414.2609 | 65,610 | 59,958.00 µs |
| Selected, `cand_s1_017` | 416.2413 | 62,623 | 59,947.07 µs |
| Alternate pilot, `test0` | 417.4212 | 20,295 | 59,948.05 µs |

Use the pilot recipe file SHA-256
`774a71a76719abd1847ccc1789d66e2cc4109e7ce54d91a81f814f9ed969a5b9`
to identify the comparison layout. Record the raw file digest separately
from the canonical recipe key. The pilot passed the modeled controls and
static relink checks. The single-island link removed 289 historical veneer
labels. **Keep the historical replay and current-image qualification separate.**
Regenerate and certify traces on the current image before using them for a
live decision. If the frozen data are unavailable, report the historical
gate as unverified and establish a separately identified paired baseline.
Never substitute a changed trace set into the table above.

Three observations motivate the work.

- The refinement surrogate ranked the exact winner 15th of 15 admissible
  proposals. Spearman correlation was −0.146 and top-four overlap was 0/4.
  For the winner, it predicted 60,127 µs on Knotwork versus 59,202 µs on
  ordered replay. This retrospective sample does not isolate the cause.
- The log shows one start entering polishing and 2,629,468 discarded reuses.
  Only 381 of 1,435 active colors varied across the 15 proposals. Their median
  pairwise Hamming distance was 143. The pilot's median distance to them
  was 899. The log cannot distinguish a CP-SAT solution from seed fallback.
- Untraced frames set the pilot peak on 13 workloads, including ForkFest,
  Knotwork, Involution, AshCloud, MobiusGrid and Iridescence. The historical
  warmup streams were empty. HyperLattice set the worst peak and already
  reached Belady in both incumbent windows. Track its compute optimization
  separately from placement.

### Common gates for the five phases

1. Freeze each benchmark manifest before collecting outcomes. Include the
   Section 3 identities, frame list and warmup digests, model, controls,
   objective, solver and backend versions, machine, worker count, seeds,
   cache state and budgets. Keep replay fixtures immutable. Split development,
   held-out evaluation and device acceptance by image and capture identity.
   An expanded trace set starts a new comparison. Rescore both sides on it.
2. For the 46-workload benchmark, use eight workers, a 600 s end-to-end
   Stage 4 budget per run, 120 s maximum total CP-SAT time, identical padding
   and episode limits and a four-layout shortlist. Start the clock before
   baseline replay and stop after recording the exact shortlist. Count model
   construction, graph loading, packing, scoring, refinement and checkpoint I/O.
   Disable reuse of search results and candidate checkpoints for fresh trials.
   Report separate timings with cold and warm graph caches. Sample the sum of
   resident memory of the whole job at least once per second. Require **<600 s
   and <6 GB** per warm-graph run. Report cold extraction against the **<15 s**
   target separately. Log timeouts, empty shortlists and fallbacks in every
   comparison. Include trace acquisition and hardware time as separate costs.
3. Use at least five paired seed runs (1–5) per configuration under comparison.
   Alternate configuration order. Report every run, median, worst case and
   paired wins, ties and losses. Compare exact admissible outcomes at the same
   elapsed budget. Count failure to return a checked layout as a failure.
   Fix the configuration and seeds before opening the held-out set.
4. Preserve both CLI paths, optional dependencies, the Section 5 controls and
   the Section 7 promotion boundary. Keep regression tests in
   [hot_layout_tests](../../tools/hot_layout_tests) and
   [test_qualify_phantasm.py](../../tools/profile_tests/test_qualify_phantasm.py).
   Exercise fallback without OR-Tools or native code. Skip only backend-specific
   tests when absent and run them with those backends present. Document new
   symbols, run `python tools/doc_coverage.py` without expanding the allowlist,
   and refresh the tools inventory with `python tools/docs_check.py --sync`.
5. Each phase emits a versioned report with configuration digest, raw evidence
   references, thresholds, observed values and pass, fail or unverified for
   each gate. Keep the previous verified path available when a target is missed.
   Never convert missing evidence into a pass.

### Phase 1. Measurement and attribution

**Implementation.** Extend `TrialRecord` with a reference to an append-only
candidate log. Give each proposal a stable ID, parent ID, seed, originating
operator, coverage revision and canonical packed recipe key. Record rejection
reasons and timings even for infeasible, duplicate and unpackable proposals.
Keep estimated values and subsequent exact values in separate fields.

- In `layout_cpsat.solve`, time construction and solving separately. Record
  model sizes, CP-SAT status, objective and best bound in solver units,
  solution count, accepted distinct colorings, first feasible time and why
  the seed was returned. Distinguish an absent library, zero budget, timeout
  during construction, no feasible result and a solution equal to the seed.
- In `global_search`, snapshot seed, global solve, each neighborhood pass,
  polish, repair, packing and exact replay. Record wall time, proposals/s,
  legal moves/s, exact layouts/s, memory, color distance, constraint slack,
  per-window residuals, dropped reuses and exact improvement per second.
  Attribute gains against the same parent's exact packed result.
- Compare aligned seed alone, seed plus LAHC, global CP-SAT alone, CP-SAT
  plus LAHC, CP-SAT plus LNS plus LAHC, and the full refinement path. Include
  Schema 1 as the legacy baseline. Compare the same polishing budget with and
  without CP-SAT starts. Record first-pass and final scores separately.

**Acceptance.**

- Replaying the frozen records reproduces all 46 incumbent floors and all
  17 × 46 saved proposal refill totals exactly. Peak estimates agree within
  0.01 µs and aggregate scores within 0.0001. Each scored layout has exactly
  one complete result after interruption and resume.
- Reconstruct the historical 15-layout audit within 0.01 Spearman correlation
  and reproduce 0/4 overlap. For forward tests, lock at least 100 distinct
  packable proposals across five independent starts, including near-limit,
  rejected and randomly drawn legal layouts. Save predictions before exact
  scoring. Report rank correlation with average ranks for ties, exact top-four
  recall, peak error percentiles and false acceptance and rejection counts.
  Evaluate objective ranks over the exact-admissible subset. Measure control
  errors over the entire sample. Report undefined metrics explicitly.
- Publish all paired ablations. Retain a costly component in the default
  path only if it improves the exact objective at equal time in a strict
  majority of pairs, or reduces median time to the same predeclared score
  by at least 10% without lowering the median final score. Keep a disabled
  comparison mode for inconclusive components.

### Phase 2. Exact scoring and adaptive trace coverage

**Implementation A. Indexed replay.** The compact incremental path already
replays dirty sets, but `bucket_compact_runs` still visits the window.
Build a persistent index once per certified window. Map each selector to
its ordered byte runs and each set to the ordered physical accesses that
touch it. Keep immutable runs shared across workers. Give each trajectory
its own mutable state.

1. Key accesses by execution order, including repeat and within-run line
   positions. Preserve repeated accesses and distinct references to the same
   physical line. Keep ITCM out of the flash cache. Materialize the candidate's
   physical addresses after packing. An unpacked coloring may only produce a
   provisional estimate.
2. Apply all changed selectors as one transaction. Include old **and** new
   sets, moved fixed blocks, shared lines, changed boundary fragments and
   modified warmup streams. A whole-page move can preserve the color while
   changing the physical tag or its sequential neighbor. Recompute affected
   events even in that case. Restart each dirty set from its correct initial
   state or a verified unchanged prefix. In round-robin, hits leave the
   eviction order unchanged.
3. Splice each dirty set's miss events into a globally time-ordered stream.
   Reclassify inserted events and the first surviving successor of each
   insertion or deletion against its new predecessor, including across sets.
   Update both refill classes, per-window deltas, the workload maximum with
   its untraced anchor, control slack and objective. Undo must restore all
   of these exactly. Use full replay when the index is stale or when a
   measured dirty-set crossover makes a full pass cheaper.
4. Expose an optional native C++ backend through the offline replay interface
   for compact input, set updates, full replay, Belady, and batched scoring.
   Keep the Python reference executable independently. Share one worker
   budget across native threads and Python processes. Include backend build
   digest, policy, initial state, physical placement, trace and index versions
   in cache identity. Log explicit fallback. Never load it from a firmware
   build. Fully replay every shortlisted packed layout independently.

**Acceptance A.**

- Require zero differences in ordered miss events, per-set counts, sequential
  and nonsequential totals, floors, peak frame and control decisions against
  independent Python replay. Allow 0.01 µs only for floating-point peak time.
  Cover all supported policies and initial states, all 92 benchmark windows
  for baseline and finalists, and at least 10,000 randomized small-trace
  move/undo trials. Include same-color tag changes, a shared veneer line,
  a crossing Thumb instruction, a wrapped section, a multi-section swap,
  changed warmup, and a clean-set successor whose refill class changes.
- Benchmark at least 10,000 legal local updates on the full corpus, split
  across one-section moves, swaps and cascades. Report p50/p95 by dirty-set
  count, crossover, fallback fraction and packing time separately. Target
  **p50 <1 ms** for exact updates touching at most eight sets, including
  event merging, peak updates and commit or undo. Require at least **2×**
  median full-layout throughput for native acceleration versus Python on
  identical packed layouts before enabling it by default. Measure the
  surrogate separately. Report every miss of the latency target.
- When full-corpus indexed scoring fails the timing gate, retain exact
  validation and use the indexed path only where measured faster. A speedup
  never excuses a counter mismatch.

**Implementation B. Adaptive peak tracing.** Keep the protected workload
roster and controls frozen. Expand only the evidence for those workloads.
In Stage 3 retain frame IDs, measured times and context for the untraced
contenders alongside `untraced_anchor_peak_us`. Persist a
coverage revision and record why each frame was requested.

1. After exact scoring, find every workload for which an untraced frame
   sets or ties the peak, or lies within the larger of the control allowance
   and the measured prediction error band. Until calibrated, use the allowance.
   Include the incumbent and all shortlist contenders. Prioritize small
   headroom, control risk and disagreement with observed trial peaks.
2. Request the highest such frame, its immediate live neighbors within the
   slot and any tied maxima. Deduplicate by image, workload, predecessor and
   frame. For protected warm transitions capture the actual predecessor
   and rebuild the incoming cache state at the candidate placement. Record
   setup separately. Empty warmup has cold semantics and supplies no evidence
   for a protected warm transition.
3. Certify control flow and render hashes before removing a frame from the
   untraced maximum. Recompute the remaining maximum, floor, active sections,
   gates and graph dependencies. An executed former filler becomes active.
   Recheck recipes, update target eligibility against the new incumbent
   floors and rescore surviving layouts on the new coverage revision.
   Reuse only unchanged certified windows. Invalidate dependent scores,
   pending proposals and shortlist decisions. Preserve the baseline ledger.
4. Repeat until no unresolved contender can set the peak. Then run an
   independent full replay on the settled trace set and plan again from its
   peaks. Coverage converges when that plan requests no frames.
   Default to at most four expansion rounds and eight new frames per workload
   per round. On exhaustion, record unresolved frames and require direct
   measurement for affected decisions. Never mark a capped run converged.

**Acceptance B.**

- On the pilot fixture identify all 13 binding workloads, including the six
  named above. For the historical ForkFest example preserve the 55,174 µs
  untraced peak until its frame is certified. A failed certification leaves
  that bound intact. On synthetic successive peaks, expose the next-highest
  untraced frame after each expansion and reach the same result as exhaustive
  coverage, including ties and changed peak identities.
- On a live benchmark, account for 100% of requested frames as certified,
  pending or rejected. Require zero unresolved peak-setting frames and
  verified predecessor coverage for a convergence claim. A forced budget
  stop must report incomplete coverage. Resume mid-expansion with zero
  duplicate certified captures and identical results to an uninterrupted run.

### Phase 3. Search diversity and replay feedback

**Implementation.** Replace the single start and one repair pass in
`global_search` with a bounded population. Keep color-first placement,
`pack_colored_zones`, phase locks, per-zone depth limits, all gates and
the padding cap. CP-SAT remains an optional neighborhood solver. Enable
its global pass by default only if the Phase 1 comparison supports it.

- Start independent trajectories from the feasible aligned seed, repaired
  compatible incumbent colors, randomized legal perturbations, CP-SAT
  solutions and previously validated elites when available. Give each its
  own random stream and late-acceptance history. Rebuild illegal starts
  through the current probe and capacity checks. Deduplicate packed recipes.
  Maintain an archive of exact admissible layouts separately from exploratory
  states. Keep at least one slot per distinct surviving start until each has
  had an exact evaluation. Never discard the exact incumbent on surrogate
  ranking alone.
- In `layout_polish` and `layout_cpsat`, choose neighborhoods by conflicted
  sets, shared primitives, one workload, correlated workloads, random removal
  and elite recombination. Copy only compatible active colors, repair
  capacities and repack before scoring. Vary the number of sets around the
  existing 16-set baseline. Reward operators by positive exact objective
  change per wall second, including repair and failed packing. Use a moving
  average and reserve 10% of proposals for uniform exploration. Log operator
  selection, reward and acceptance counts.
- At each batch boundary exact-score leaders, diverse alternatives, predicted
  near-limit failures and a random audit sample. With a 16-layout budget
  reserve at least four slots for exploration, including one predicted
  rejection when available. Treat surrogate slack as a proposal signal.
  Only full checks may certify a result. Compare predicted and exact
  per-window misses, refill classes and peak identities. Re-anchor affected
  windows, increase local episode limits or sample the discarded tail for
  high residuals. Keep competing estimates until the next independent batch
  measures the change. Stop on budget or two batches without exact improvement,
  preserving time for final full replay.
- Checkpoint trajectory ancestry, random state, operator weights, archive,
  pending batch, surrogate revision and remaining budgets atomically. Do
  not train on the held-out audit set. Report accuracy separately for the
  raw surrogate, the corrected estimate and the actual promotion decision.

**Acceptance.**

- Exercise at least four independent starts on the historical fixture.
  Exact-score at least 16 distinct legal proposals including at least one
  descendant of each start. Target median pairwise distance of at least
  25% of active colors across these proposals, using one fixed active set.
  Keep the Section 6.2 shortlist diversity threshold. Demonstrate that
  refinement preserves an exact elite even when every new estimate rejects it.
- In a forced two-round regression, a false rejection must trigger an audit,
  a residual update and an independent recheck. On the locked Phase 1 sample,
  target Spearman correlation ≥0.70 and top-four recall ≥3/4 for corrected
  estimates. Require zero unchecked promotions and zero lost exact winners
  in the historical 15-layout regression. If estimates miss the ranking
  targets, use exact scoring for elimination and report the shortfall.
- In at least three of five paired runs on the frozen corpus, rediscover or
  exceed the pilot's exact score (417.421175 within 0.0001) without supplying
  the pilot, its colors, its descendants or cached scores. Separately report
  the result when the pilot is a permitted warm start. Report excess refills
  against 20,295 and the named effects' peaks alongside the score. A supplied
  pilot cannot count as rediscovery. Compare against Schema 1 and the current
  Schema 2 solver under the common budgets. On a new image repeat the paired
  comparison with newly validated controls and a freshly scored reference.

### Phase 4. Residual conflicts and robustness

**Implementation.** Keep the Section 5 admission rules and the complete
selected objective, including its secondary headroom statistic. Add a
conflict tie-break **before** moved bytes and padding. Use a deterministic
comparison of both headroom statistics at full precision. Round only for
display.

For a candidate placement, compute `gap[i,w] = max(0, replay_refills[i,w] − OPT[i,w])`
on the same physical stream, initial history and 1,024-line
capacity. Minimize the sum over workloads of the mean window gap multiplied
by a frozen workload weight. Start with
`weight[i] = 1 / max(1 µs, incumbent_headroom[i])`. Keep the weights constant within a coverage revision. Normalizing
by window count prevents extra captures from increasing a workload's weight.
Use cheap estimates for proposals and recompute exact floors for any tied
packed candidates before resolving their order. Use residual conflicts to
guide exploration on plateaus without overriding the primary objective.

Report two distinct opportunities per effect.

- **Aggregate gap** sums excess refills across windows. The historical nominal
  conversion used 0.8952 µs per refill. The provisional screening bound is
  1.119 µs here. Read the rate from `ModelRecord.upper_refill_cost_us()`.
- **Additional peak opportunity** for a fixed mapping is
  `max(0, U[i] − max(untraced[i], max_w(u[i,w] − rate × gap[i,w])))`.
  Omit the untraced term when coverage is complete. Label this an optimistic
  refill-count estimate. Changes in line sharing or sequentiality can change
  the estimate. Fully associative OPT does not guarantee a realizable packing.

For robustness, calculate `H = min(60000 − U[i,a])` over every protected
modeled workload and required policy/state assumption `a`. Preserve holds
for unknowns. Evaluate the unconstrained case and experimental minimum
margins of 25, 50, 100 and 150 µs on the same pool. Produce the nondominated
pairs of exact objective and worst margin. Mark an empty feasible set for
a tested pool explicitly. Never infer global infeasibility from a timeout.
Select a release margin from Phase 5 error and repeatability evidence before
opening the acceptance captures. If no candidate clears it, retain the
baseline and report the limiting workload.

**Acceptance.**

- On identical primary and secondary headroom statistics, the smaller
  weighted residual wins. A better objective or a violated control cannot
  be reversed by residual refills. Test both objectives, both recipe schemas,
  reordered candidates, window duplication and changed line sharing.
- Reproduce the historical ForkFest 29,223 excess refills (about 26.16 ms
  nominal across two windows) and the selected layout's additional peak
  opportunity of about 1,030 µs, within 1 µs. The pilot has 2,682 excess
  refills but zero additional credited peak opportunity on those windows.
  HyperLattice's incumbent gap is zero in both windows. Neither case
  removes regression protection.
- Reproduce the pilot's 51.95 µs cold and 30.79 µs adversarial minimum
  headroom within 0.01 µs. It passes the 25 µs margin and fails 50 µs.
  As the threshold rises, the feasible set can only shrink. Require zero
  dominated points in the reported frontier and no silent relaxation of a
  requested margin, including when the entire shortlist fails.

### Phase 5. Hardware calibration and independent qualification

**Implementation.** Build a calibration manifest before collecting timings.
Separate training, held-out evaluation, finalist selection and fresh acceptance
by receipt and capture digest. For calibration, hold out entire layouts,
including their frames, on both boards. Include layouts that change the mix
of sequential and nonsequential refills in opposite directions. Use paired
AB/BA measurements on the same board and context. Record clock, segment,
board serial, firmware identity, predecessor, slot, frame, setup and live
timings, spills, DMA counters, control flow and output hashes.

Fit nonnegative sequential and nonsequential costs to paired timing deltas.
Check the fit against the provisional model on untouched layouts. Report
per-effect and per-board signed errors, absolute p50/p95/max error, gain
sign errors, false-safe decisions and same-image timing variation. Compare
replacement-policy predictions on discriminatory traces against the hardware
microbenchmark. On conflicting evidence keep alternate policy checks active.
Version the fit, training split, coefficients, error estimates and validation
decision in the model report. Stages 4 and 5 must agree on calibration.
A microbenchmark or the presence of a workload list alone cannot establish
held-out validation.

Set the proposed margin at least as high as the larger of the held-out p95
positive peak underprediction (use zero for overpredictions) and the p95
absolute repeated-control difference. Freeze it before selection and report
the effect on the Phase 4 frontier. Validate it on fresh measurements.
Keep the Section 7 absolute device limits and target requirements in force.

**Acceptance.**

- Use at least three distinct training layouts and two unseen layouts, both
  boards and at least three matched pairs per layout and board. Require a
  full-rank cost fit, no overlapping capture identities, zero divergent
  certified windows and a predecessor-specific warm capture for every
  protected transition. Report sample counts and any excluded evidence.
- Enable calibrated ranking only if held-out p95 absolute peak error improves
  over the provisional model on each board and there are zero false-safe
  control or live-limit decisions under the proposed margin on held-out
  data. A predicted gain with a measured regression outside repeatability
  bounds triggers the falsification rule below. On failure keep provisional
  costs, quarantine affected predictions and require direct measurements.
- On the current image, relink **4/4** benchmark finalists from identical
  objects. Require all 47 gates, zero address or size mismatches across hot,
  warm and cold, zero unexpected fixed-block phase changes, valid veneer
  mappings, and complete Stage 5 replay and floor recomputation on certified
  traces. Static verification with zero workloads does not satisfy this gate.
- Rebuild the selected finalist cleanly and require a matching HEX. Apply
  every Section 7 check on two distinct boards with fresh full-playlist
  captures. Require zero missing slots or protected subgroups, zero spills
  and DMA overruns, positive setup margins, all live peaks strictly below
  60,000 µs, all three controls and all eligible predeclared gains passing.
  Reject reused evidence even under a new filename. Record a negative or
  unresolved result when appropriate, restore the approved firmware and
  leave the shipping recipe unchanged.

### Adversarial acceptance cases

These cases are required in `tools/hot_layout_tests/` alongside existing
[recipe tests](../../tools/hot_layout_tests/test_layout_recipe.py) and
[qualification tests](../../tools/profile_tests/test_qualify_phantasm.py).

| Challenge | Required outcome |
|---|---|
| Two moves each fit with A (`m = 2`) but together put B and C in A's set (`m = 3`) | TRG / CP-SAT assigns `0` conflict penalty at `m = 2` and full 3-way cliff penalty at `m = 3`; joint replay detects the third line for every consumer |
| Unpruned `V_w + sum(episode_misses)` vs `full_replay_two_way(lines, policy="lru", initial_state="cold").refills` on a 32-byte-aligned layout with 8 B shared-line veneers and `itcm:` spans | Exact `0`-refill discrepancy across every workload and window (`itcm:` excluded; same-line veneers merged into one block-physical virtual line) |
| A $k$-line inner loop executes $N$ iterations on one cache set ($m = k \ge 3$) | Cycle-normalized cluster frequency $\text{freq} = N$ predicts $N \cdot k$ misses (not $N \cdot k^2$) |
| Schema 2 adds `+24 KiB` of padding/shifts across `hot + warm + cold` | `--stub-group-size=-2031616` emits a single trailing `.fini.__stub` island (zero mid-fragment `.__stub` injection, `ASSERT(ABSOLUTE(.))` passes on `hot`, `warm`, `cold`) |
| Schema 2 changes `hot + warm` payload length while pulling `.text.unlikely*` fillers from `ref_cold` into `hot`/`warm` gaps | Intermediate-block simulator predicts `cold_start` (`7,594 B` gap) to the exact byte; `warm_end` and `cold_end` preserve `mod 16 KiB` phase; Stage 5 verifies `0 B` drift across `hot`, `warm`, `cold` and `(fin_addr - ref_addr) % 16384 == 0` on all `extra_placement` flash sections |
| `47` per-effect gates (`46` effects + `Knotwork.columns`) under 32 B active alignment | `gated_by_effect` preserves `Knotwork.columns` without cross-charging `ForkFest` warm overflow; stdlib 32 B `c_seed` starts with `0` violations across all 47 gates |
| Baseline image built with Schema 1 `"departure"` recipe (`Knotwork` `phase_order`) | Stage 4 anchors window predictions to Stage 2's incumbent `manifest.json` refills (`R_inc`), immediately charging any candidate that drops `"departure"` its full `+6.92 ms` `Knotwork` cost in Stage 4 |
| Malformed Schema 2 JSON (`pad = 0`, `pad = True`, duplicate label) vs C++ edit changing a function's size or adding a section | Malformed JSON raises `LayoutError`; C++ source edit raises `RecipeDrift` and `hot_layout.py` falls back cleanly to reference without breaking `pio run` |
| A candidate improves a workload's 42 ms window by 3 ms while worsening its 58 ms peak window by 200 µs | Per-workload peak epigraph $U_i = \max_w u_{i, w}$ reports `+200 µs` (never masks via window sum) and rejects if allowance is `150 µs` |
| Active section > `16,384 B` ($L_f > 512$) or with alignment `64 B` | Wrapped lines $(f, k)$ and $(f, k + 512)$ sum to multiplicity $\ge 2$ in both static gates and CP-SAT; `x.get((f, c), 0)` restricts legal colors to `addr_f % 64 == 0` without `KeyError` |
| Prefix before `hs_hot_layout_start` grows by `64 B` on a new source edit | Schema 2 `phase_locks["hot_start_mod_16k"]` detects the `2`-set phase shift and falls back cleanly via `RecipeDrift` |
| Two sections share a physical line, or a Thumb instruction starts at byte 30 and spans four bytes | Count the shared line once and the crossing instruction in both lines |
| Equal lengths with different alignment, changed call target, displaced veneer or inactive recipe | Detect the change before measurement and reject the stale plan or trace |
| A changed input goes from a known owner to an empty owner list | Widen coverage even if the union still names the old owner |
| A 59 ms peak masks a second protected subgroup moving from 50 to 57 ms | Subgroup tracking reports the 7 ms regression (crossing the 55 ms safe ceiling) and rejects |
| Ten successive 150 µs losses on a tight workload, or repeated losses pushing a 48 ms workload past 55,000 µs | Persisted `BaselineLedger` (`fixed_baseline`) blocks cumulative drift past `150 µs` on tight workloads and past `55,000 µs` on fast workloads |
| Top-3 slowest effect is at `0.0 µs` Belady floor (`HyperLattice:s0` at `59,958 µs`) while #2 (`ForkFest:s0`) gains `4 ms` | Post-Stage-3 policy filtering excludes Belady-floor workloads from `target_min_gains_us` while enforcing `HyperLattice`'s `150 µs` allowance, allowing the `ForkFest` win to qualify |
| A sweep half begins at boot instead of the required predecessor | Leave that transition unverified and schedule the missing context |
| A 60 ms peak with zero spills, a positive DMA count or an incomplete slot | Refuse qualification in each case |
| A tuning log is copied under a new name for acceptance | Reject reuse despite identical HEX and passing absolute limits |
| A search exhausts its budget without a checked candidate, evidence is missing or a newer source supersedes the winner | Preserve the baseline and report the unresolved comparison |
| A move is rescored incrementally and by full replay | Identical refill counts for every workload and set |
| A 2-byte shift makes one executed run cross into another line | Derive the lines again from the byte runs and count the new line |
| A placement beats the fully associative LRU count for a workload | Report it; the Belady optimal-policy floor still holds |
| A host or instrumented build's trace is offered as ordered evidence | Classify it as sampled and rank nothing with it |
| A candidate moves an input owned by a workload without a validated trace | Hold the candidate until that workload is measured directly |
| Replay predicts a gain on a development pair that measured slower | Mark the workload unknown and stop ranking it by prediction |
| Objective trade-off check (`max_min` vs `headroom_value`, including `check_assumption_predictions` and `evaluate_device_shortlist`) | Under `max_min`, `+100 µs` on the tightest workload ranks below reference despite `-2 ms` on a 12 ms workload. Under `headroom_value`, `+10 ms` on a 25 ms workload (`-> 35 ms`, below `55 ms` ceiling) for `-1 ms` on a 59 ms workload (`-> 58 ms`) passes `check_assumption_predictions`, is admissible, and ranks above reference ($\Delta V \approx +0.357 > 0$), whereas pushing the 25 ms workload to `55.2 ms` or regressing a `59 ms` workload by `+200 µs` is rejected |
