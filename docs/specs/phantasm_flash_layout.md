# Global flash layout for Phantasm

**Status — PROPOSED.** This specifies an offline tuner for the full shipping
image. The existing linker, layout audit and timing verifier remain in force.
The search, trace replay and regression checks below are proposed work.

## 1. Decision and scope

Optimize one physical image against every live workload. Keep the last
qualified firmware available while a challenger is evaluated. Ordinary
builds replay a checked-in recipe deterministically. A separate job searches
for a better recipe, measures finalists and submits a recommendation.
The job must never silently replace the shipping baseline.

The first version may reorder eligible flash inputs only. Freeze source,
compiler inputs, toolchain, playlist and build flags within a layout trial.
Changing arithmetic such as ForkFest's powers, inlining, ITCM allocation
or rendering behavior starts another experiment. The search makes no
worst-case execution time guarantee.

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

For N distinct lines and set counts n, total excess
Σ max(0, n − 2) is at least max(0, N − 1,024). When every set has at
least two lines, the score stays at that floor for a fixed N. ForkFest
had 3,973 lines and 2,949 excess in both images. A move can shift pressure
from a repeated loop to setup without changing the score. Counting overloaded
sets alone would actually prefer the slower AshCloud image.

The [planner](../../tools/hot_layout.py) derives reachability from the probe,
ranks hot sections by depth and call order, gates up to 20 KiB per effect
and separately guards the Knotwork column path. Keep all those final-link
checks. Increasing the static gate to cover the entire union cannot solve
temporal interference when the union exceeds cache capacity.

## 3. Inputs and identity

| Record | Required information |
|---|---|
| Image | Source tree and revision, toolchain and flags, object and archive digests, ordered playlist, recipe and application result, final ELF, map, HEX and [manifest](../../tools/layout_audit.py) hashes |
| Workload | Effect and slot, predecessor or boot selection, preset, hold or departure, segment, speed, input seed, frame interval and phase when observable |
| Trace | Diagnostic image identity, workload, sampling method and rate, lost events, symbols, input-relative byte offsets and validation results |
| Trial | Search policy version, seeds and budgets, parent layout, proposed intervals, static checks, per-workload scores and unknowns, timings and evidence references |

Store versioned immutable records. Use the actual playlist from the build.
Identify repeated occurrences separately. Record additions, removals and
changed predecessors explicitly. No unmatched workload disappears from a
comparison. A slot covers every live frame, including frames outside known
hot windows. Protect every playlist slot plus each declared subgroup (preset, transition,
segment or repeatable frame range). Before search, freeze this coverage list
and its mapping from schedule to frames. Keep unmatched subgroups pending
until validated, even when the whole slot passes. The first slot of each
sweep half starts at boot. Add a run with the real predecessor when a warm
transition is protected. A failing frame becomes a regression case with its surrounding
frames. Setup includes construction and first draw and is reported separately.

An input selector in the [current recipe](../../tools/phantasm_layout.json)
hashes its normalized name. Equal selectors and sizes do not imply equal
instructions. Transfer a trace only through a unique mapping of instruction
ranges, relocation targets and relevant call paths, including indirect calls.
Reject changed, missing or ambiguous mappings. Record diagnostic and shipping
addresses separately. Missing samples, absent owners and unresolved calls
are unknowns. Inspect old and new owners independently. The audit reports
their union, so a known owner on one side can hide an empty set on the other.
Widen coverage to the roster when ownership is uncertain. Revalidate same-set
neighbors and physical lines shared with unmoved code, including boundary
fragments outside the changed intervals.

## 4. Temporal contention model

The [Teensy 4.0](https://www.pjrc.com/store/teensy40.html) has a 32 KiB
instruction cache. The [Cortex-M7](https://support.arm.com/documentation/ddi0489/f/memory-system/l1-caches?lang=en)
uses two ways and 32-byte lines. For a byte address a, the line is
floor(a / 32) and the set is the line modulo 512. The same index recurs
every 16 KiB. Use the actual byte range of each executed Thumb instruction.
Count both lines of a straddling instruction and merge shared physical lines.
Exclude ITCM bodies but include executed flash veneers, libraries and interrupt
paths. Separate data accesses and DMA interference from instruction demand.

### Evidence levels

1. **Static.** Treat reachable code and possible veneers as a conservative
   inventory. Give locality a separate score for frequently traversed block
   boundaries and jumps. Setup and mutually exclusive paths must not be
   charged as though resident together throughout a slot.
2. **Sampled.** Use repeated staggered PC samples and phase markers to prioritize
   functions and likely paths. At 2 kHz, a 60 ms draw yields about 120 samples.
   Do not infer successive fetches, edge counts or cache misses from adjacent
   samples. Label unsampled regions explicitly. Split windows at deferred or
   lost ticks. A truncated capture can suggest a target but cannot establish
   that its missing tail was cold.
3. **Ordered.** For important loops, replay deterministic inputs in an ARM
   harness and record the actual block order, branch destinations and offsets.
   Check control-flow counts and render outputs against device observations.
   Discard divergent windows. Preserve loop iterations and cache state between
   phases. Model predecessor and interrupt uncertainty separately. If a
   device observation is unavailable, keep the path hypothetical. Never
   count simulator agreement with its own input as device validation.

For an ordered stream, group each repeated line A with the distinct lines
between its consecutive uses. This group forms a hyperedge. Count one
conflict risk for that reuse if at least two distinct other lines map to
A's set. A–B–A fits, while A–B–C–A risks eviction if all three share a set.
Count each reuse once even when many triples collide. Consider A, B and C
at offsets 0, 16,384 and 32,768 bytes from a line-aligned base. Moving B or
C by one line breaks the triple. Moving both back together restores the
conflict even though moving either alone into the occupied set would fit.
Preserve dynamic multiplicity. Give first touches a separate count. Recompute groups after
placement because an alignment change can split or merge lines.

Replay finalists with two-way LRU and alternative replacement and initial
state assumptions. Compare individual misses with an equal-capacity fully
associative model under the same policy and warm-up. Report per-access
disagreements in both directions. Do not clamp a net difference and call
it the number of conflict misses. Simulated
misses and fetch costs are ranking signals. They cannot establish measured
time. This extends [temporal ordering for code placement](https://www.cs.cmu.edu/afs/cs.cmu.edu/academic/class/15745-s05/www/papers/p977-gloy.pdf).

## 5. Whole-image objective

### Controls and regression protection

Use three controls. Each answers a different question.

| Control | Purpose |
|---|---|
| Same objects in reference order, before recipe application | Isolate the change due to placement |
| Last qualified image | Expose regressions since the previous promotion |
| Fixed, approved per-workload baseline | Prevent successive small losses accumulating across promotions |

Retain all three comparisons in the report. No automatic baseline reset.
A deliberate change in workload semantics requires an explicit new baseline
for that workload. Preserve the previous record. A newly added effect needs
initial acceptance and cannot inherit another slot's results.

Before looking at any candidate, record workload keys, matching rules,
controls, allowed deltas in microseconds and repeat counts. Include the
fixed baseline and last qualified image for every comparable protected
workload. Include the same-source reference for placement claims. Reuse a
control run only when it satisfies every identity and pairing requirement.

For each pair use the difference of the two maxima over the full matched
interval, even when their peak frames differ. Report the individual deltas
and maximum delta across the planned repeats. Compare the maximum to the
approved allowance for that workload and control. This conservative rule
describes observations only. It supplies no statistical confidence guarantee.
Use repeated same-image trials to expose timing noise before setting policy.
Noise does not authorize a larger allowance. Missing policy, incomplete pairs,
changed context or an exceeded allowance blocks an automatic recommendation.
Never offset one workload's loss with another's gain.

### Candidate ranking

Before calibration, order modeled candidates separately within each workload
by predicted recurrent conflict count, then line crossings and jump distance.
Use ordered evidence only for workloads with comparable validated streams.
For sampled workloads use weighted overlap of distinct lines beyond two per
set in each inferred path, reporting the path weights and their provenance.
Freeze the candidate pool for each ranking round. Convert each workload's
ordering to fractional ranks (zero best, equal scores tied). Minimize the
worst rank, then the mean of the worst three or all if fewer. Record static-only
workloads as unknown and schedule affected unknowns for direct measurement.
Never reward missing data. Use the same coverage and evidence tier for all
layouts in a comparison. Route a loss of coverage to a separate exploratory
queue. With no modeled workloads, report insufficient evidence.

Only switch to time estimates when a held-out calibration report supports
every workload being ranked. Define U in microseconds as the reference peak
plus predicted peak change plus a one-sided residual allowance. Minimize
the largest U, then the mean of the largest three. Never mix ranks and
microseconds. For ties prefer fewer moved bytes, less padding, lower
locality cost and finally canonical recipe order. Keep the unchanged
reference in every round. Prediction has no authority over qualification.

## 6. Bounded global search

1. Compute the reference after the existing callback and shader grouping.
   Consider the whole incumbent recipe only if compatible. Derive new
   proposals against the reference, never stack patches on a partial replay.
   With edge profiles, also seed from [LLVM cache-directed sorting](https://github.com/llvm/llvm-project/blob/main/llvm/lib/Transforms/Utils/CodeLayout.cpp).
2. Build dependencies from sections to workloads, shared boundary lines,
   veneers and physical intervals. Select a high-risk workload and free
   its competing sections, shared dependencies and possible exchange partners.
   Freeze other placements. Mutually exclusive effects may reuse the same
   indices. Overlapping transition paths must share a scenario.
3. Enumerate rotations, swaps and exchanges between distant intervals.
   Use alignment-aware subset sums to fill holes with several inputs.
   Respect legal zones, alignments and anchors. Schema 1 excludes gated
   inputs and requires each interval to preserve its end. Cold exchanges
   must preserve the end for all possible incoming alignment residues.
   Use the actual recipe resolver as the feasibility oracle. For example,
   given a cursor at 4, an 8-byte input aligned to 8 starts at 8 and ends at 16.
   Two 4-byte inputs aligned to 4 end at 12 unless the anchor retains the
   original 4-byte gap. Equal payload lengths alone are insufficient.
4. Use [CP-SAT](https://developers.google.com/optimization/cp) to choose
   compatible alternatives. Require exact input coverage, no overlapping
   intervals and one physical placement per shared section. Include the
   unchanged choice. For each alternative cover its original interval
   and assign its replacement inputs. Partition the reference into
   nonoverlapping elementary spans at every alternative endpoint. Require
   exactly one cover per span and per input, including frozen positions. Shortlist solutions using
   integer costs from isolated moves and known interactions. Retain diverse
   combinations even if no individual move wins. Jointly rescore each
   assembled layout across the full workload vector. Two individually
   profitable exchanges can create a third competing line when combined.
   Exclude rejected combinations and
   repeat within budget.
5. Rotate among workloads, adapt neighborhood sizes and occasionally
   reopen shared clusters. Limit search by candidate, relink and board-time
   budgets. Periodic wider searches may start from different seeds. Emit
   only candidates representable by the current linker. An optimal solution
   to one local solver problem establishes no global optimum. On timeout
   retain only fully evaluated alternatives for further testing. A solver
   timeout alone cannot justify promotion. Record the
   realized search order and solver version. Builds consume only the recipe.
6. Relink finalists from identical objects. Compare final manifests, actual
   interval boundaries, gate membership, changed owners and veneers against
   predictions. Recompute every affected score. Reject unexpected drift or
   rebuild the model before another trial. The existing size, memory,
   numerical and layout gates must all pass. Preserve gated memberships
   against the same-source reference. Reject missing inputs, stale selectors,
   malformed policies or unexpected fallback. On a clean rebuild require
   the recipe to have applied and recheck the actual manifest and HEX.
   Cold prefix selection and linker stubs make predicted offsets provisional.

Once independent data exist, fit a small regularized model for residual
timing errors. Use [constrained Bayesian autotuning](https://arxiv.org/abs/2212.11142)
over the feasible shortlist to choose useful measurements per device minute.
Keep this optional. Compare with simple ranking under the same budget.

## 7. Qualification and operation

Run the highest-risk slots, displaced consumers and stable controls first.
Alternate candidates with controls on the same board under matched schedules.
Match board serial, segment, predecessor, scheduled frames, seed and mode.
Alternate which image goes first across repeats. Keep setup, live peak frame,
spills and DMA counts. Compute protected interval peaks from raw frame logs.
Report p99 and matched frame deltas as diagnostics. Reject an observed
limit violation even if another run later passes.

After selection, rebuild the winner cleanly and verify the HEX. Require
independent full-image evidence through the existing
[qualification tool](../../tools/qualify_phantasm.py) and the
[shipping workflow](../../README.md#84-firmware-teensy-4x).
The two distinct boards must cover the playlist exactly once at 480 RPM,
standalone segment 0. Every observed live peak must be strictly below
60,000 µs. Require zero spills, zero reported DMA overruns, contiguous
live frames and positive setup margins. A live draw over 62,500 µs spills.
A 60,000 µs draw already fails qualification. Test additional segments separately
when paths depend on segment. Segment 0 supplies no evidence for those cases.

The existing verifier establishes absolute slot limits. A separate proposed
comparison step must also enforce section 5. Freeze one winner and the
evaluation plan before collecting acceptance data. Require fresh evidence
for that challenge, distinct from all selection runs by capture identity,
raw payload digest and upload receipt. Verification of historical evidence
for an identical HEX remains valid for that historical result. It cannot
supply a new independent test. If an acceptance run informs a later search,
reserve new acceptance captures for the next winner.

A changed HEX invalidates timing reuse. Record qualification, build and
capture sources separately. Preserve receipts, raw logs, manifests, recipe,
model version and decision with the exact image. A recommendation requires
all gates, every planned comparison and an observed improvement in the
predeclared target versus its control. Require every paired target delta
to meet the predeclared minimum gain above zero, set before selection using
same-image repeatability. Otherwise retain the incumbent.
Restore approved firmware through the shared device workflow after trials.

Trigger repair on input, ownership, playlist or recipe drift and new measured
regressions. Run broader searches periodically under their own budget. On
recipe incompatibility keep the current all-or-nothing reference fallback
for development, mark the result unqualified and report the cause.

Separate search and measurement budgets. Routine builds never reserve
devices. Queue an incremental search on the triggers above. Coalesce
superseded revisions before device use and recheck source and baseline
identity before publishing results. An interrupted job stays pending until
its exact artifacts and outcome can be reconciled. A stale result cannot
advance the baseline. Promotion requires explicit review of the recipe
and its evidence. Rollback selects the prior verified firmware and record
together, since its recipe may no longer apply to the new source.

## 8. Delivery and falsification

First build a read-only replay and ranking tool. Try to recover the historical
ForkFest writer exchange, AshCloud dispatcher and sampler placement, and
Knotwork callback ordering. Treat these as development cases. Hold out
entire layout families, then test on a fresh source revision. Compare with
the current planner, locality alone and static occupancy at equal shortlist
size and device budget, on the same pool of layouts. Report how many
safe gains reach the shortlist, harmful recommendations, worst headroom,
unknown cases and device minutes.

Next add bounded interval search and relinking, then limited hardware
selection and finally scheduled challenges. Advance to scheduled search only if a held-out comparison finds at least
one independently qualified improvement, beats the best baseline on safe
gains per device minute and does not increase harmful recommendations.
Count missing measurements separately and report inconclusive results when
coverage differs. If rankings fail, improve evidence before expanding search.

### Adversarial acceptance cases

These cases are required for the tuner. They exercise proposed safeguards
beyond the existing [recipe tests](../../tools/hot_layout_tests/test_layout_recipe.py)
and [qualification tests](../../tools/profile_tests/test_qualify_phantasm.py).

| Challenge | Required outcome |
|---|---|
| Two moves each fit with A but together put B and C in A's set | Joint replay detects the third line and updates the score for every consumer |
| Two sections share a physical line, or a Thumb instruction starts at byte 30 and spans four bytes | Count the shared line once and the crossing instruction in both lines |
| Equal lengths with different alignment, changed call target, displaced veneer or inactive recipe | Detect the change before measurement and reject the stale plan or trace |
| A changed input goes from a known owner to an empty owner list | Widen coverage even if the union still names the old owner |
| A 59 ms peak masks a second interval moving from 50 to 57 ms | Absolute slot qualification can pass. Report the 7 ms regression and enforce its own allowance |
| Ten successive 150 µs losses with a 200 µs fixed allowance | Block the second loss against the fixed baseline, even if each adjacent comparison passes |
| A sweep half begins at boot instead of the required predecessor | Leave that transition unverified and schedule the missing context |
| A 60 ms peak with zero spills, a positive DMA count or an incomplete slot | Refuse qualification in each case |
| A tuning log is copied under a new name for acceptance | Reject reuse despite identical HEX and passing absolute limits |
| A solver times out without a checked candidate, evidence is missing or a newer source supersedes the winner | Preserve the baseline and report the unresolved comparison |
