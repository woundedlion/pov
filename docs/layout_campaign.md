# Phantasm layout learning campaigns

Use `tools/layout_campaign.py` from a checkout whose linker inputs and playlist match the measured full-image control. All search commands below are offline. The hardware stage uses the locked shipping profiler. Each search writes to a fresh output directory.

## Freeze the control and trace library

Set `$INPUT` to the shipping search input with its measured HEX, manifest, recipe, model and frozen toolchain paths. Set `$DB` to the verified experiment database, `$LIB` to a published trace library and `$CACHE` to a writable feature cache. The control must include a healthy full sweep for every effect. Supply `--control-dir` when several full sweeps share the same HEX. With `--refine`, repeat the option to select separate sweep directories for the seed and refined images. An image with no full sweep in those directories uses its archived sweeps. A directory without an archived full sweep of any of these images is an error.

The baseline command uses branch prediction. Set `HS_LAYOUT_NATIVE` to a compatible library built from this checkout (use a DLL on Windows).

```bash
python tools/layout_native.py --build "$RUN/fetch.so"
export HS_LAYOUT_NATIVE="$RUN/fetch.so"
campaign=(python tools/layout_campaign.py --input "$INPUT" --db "$DB"
  --traces "$LIB/traces_index.json" --trace-cache "$LIB/compact"
  --trace-elf "$LIB/inputs/firmware.elf" --trace-manifest "$LIB/inputs/manifest.json"
  --cache "$CACHE" --workers 3)
"${campaign[@]}" --output-dir "$RUN/baseline"
```

Check `validation.json` for missing control targets. Use `trace_queue.json` with `layout_trace_expand.py` to add missing observed peaks. The search skips untraced targets and rejects proposals whose affected effects lack target coverage. Keep the library fixed when comparing predictions within a round.

## Learning from full and focused hardware runs

Use `just layout-campaign` with the same probe, shipping manifest, measured
HEX, model and incumbent recipe as isolated search. An input or model that lists
quarantined workloads is rejected. Remove the search settings `objective`,
`seeds`, `budgets`, `min_gain_us`, `shortlist_size`, `policy_version` and
`coverage_revision` from the input: a campaign takes its settings from the
command line and refuses them.
`minimum_margin_us` applies as in isolated search, raised to the model's margin
when the model is calibrated. Every traced frame of a proposal must clear the
deadline by that margin. Workloads may keep `allowances_us` and
`control_peaks_us`, which a campaign does not use. Use the Python environment
with NumPy and the native replay library. Keep the experiment database and
feature cache between runs. Give each campaign a separate output directory.

```sh
just layout-campaign --input problem.json --db experiments.sqlite \
  --scan captures --records image-records.json --output-dir pass1 \
  --traces library/traces_index.json --trace-cache library/compact \
  --trace-elf library/inputs/firmware.elf --trace-manifest library/inputs/manifest.json \
  --cache features.sqlite --limit 24 --budget 12 --finalists 6
```

The scanner verifies the uploaded HEX against the archived ELF, rebuilds the
layout from the link map, and checks receipts and full sweep completeness.
A trusted build record binds each HEX to its playlist and input object hashes.
Use `--scan` and `--records` repeatedly to import more archives. Unknown
images stay isolated. The scan names each record whose image has no stored capture. A rerun reuses unchanged logs. It rebuilds a stored layout
when the scripts that compute it have changed. Keep the SQLite files in
a trusted location. Use `--control-dir` to disambiguate repeated controls.

By default, a run without `--limit` writes `validation.json`, `trace_queue.json`
and `peak_risk.json`. The last file contains per-effect peak forecasts and the
leave-one-image-out error summary that `validation.json` repeats as
`stationary_peaks`. Missing measured maxima block the affected proposals.
Pass `trace_queue.json` to `tools/layout_trace_expand.py plan` with `--library`,
`--out` and `--queue`. Alternatively supply one or more `--sweep` directories
to restrict expansion to recent full sweeps. `--band-us`, which needs `--sweep`,
also selects near peaks. Use the same arguments with `generate`, then `publish --observations hashes.json` after collecting device
hashes for the requested frames. Both steps refuse frames generated with
another Unicorn version, tracer source or manifest. Use `verify --library` on
the new library.
Repeat the campaign using its index. `--within-us` also queues near peaks.

`validation.json` compares demand replay with the learned residual on held-out
images and effects. Equal placements share weight across frames and repeats.
The selector compares expected improvement, replay and the expected best
random choice at the same `--batch` size. Corrections require at least 30%
lower error in both splits and a win over both selectors. Inspect private
moves separately. A new global placement can dominate the aggregate error.

`--limit` controls proposals per effect. The default benchmark replays the
pool, simulates fixed and adaptive allocations at equal `--budget`, and uses
all passing proposals for refinement. The benchmark reports the first seed
and the average of `--repeats` paired schedules (32 by default).
`--allocation adaptive` and
`--allocation fixed` actually restrict target replay to the budget. Adaptive
allocation rewards gain per affected effect, explores previously unseen move
types and can use measured outcomes from earlier `--history portfolio.json`
files, which `--allocation fixed` refuses. Keep the same control when loading history. `--refine` points to a
linked recipe and manifest whose complete, compatible sweep beat the seed.
The proposal options (`--effect`, `--budget`, `--max-effects`, `--finalists`,
`--allocation`, `--history` and `--repeats`) require `--limit`.
Use `--audit-hex` with an imported trial to repeat replay on expanded evidence.
`audits.json` lists affected effects without matching measurements. Signed
hardware deltas are trial minus control. Positive model gains mean faster.

To reproduce a joint trial, repeat `--combine DIRECTORY` for two or more
measured layouts from the same parent. Each directory must have the tested
`firmware.hex`, `recipe.json` and `manifest.json`. Each image must have an
imported improvement on at least one affected target. Inspect
`composition.json` for prior failures, coverage and replay across all users.
Even a layout with a regression elsewhere can contribute an experimental
move. Only compatible exchanges with a positive replay score and passing
stress checks produce `combined.json`. The resulting image needs a fresh
paired sweep.

Every shortlisted recipe needs a real relink and measurement. Inspect
`portfolio.json` for the matched peak gains, collateral effects, stressed
maxima and joint proposals. Use full continuous sweeps for qualification.
For a screening trial only, `profile_one.sh --screen-through N` ends after
frame N. Check feasibility first with `tools/layout_screen.py --plan
--continuous control.log --frames N`. Replace `--plan` with `--screen
control-prefix.log` to calibrate on that board. Supply a trial prefix with
`--candidate` only after calibration. Prefix logs cannot qualify a layout.

## Experimental prediction and flash replay

Use the native library and trace inputs from the baseline command. The following command ranks proposals for a hypothetical 128-byte forward read. It has no effect on controller registers or shipping firmware.

```bash
"${campaign[@]}" --fetch-stalls --prefetch-bytes 128 --effect Involution \
  --scout 32 --limit 8 --active 1 --output-dir "$RUN/fetch128"
```

The prefetch choices are 1024 (default with `--fetch-stalls`), 256, 128 and 0 (disabled). Use separate output directories. The feature cache key includes the configuration, native binary, memory map and cache geometry. Keep the same measured control for offline comparisons. Labels measured at one prefetch setting cannot validate the effect of changing the hardware setting.

The native model walks compact flash runs in order, including repeats and conditional transfers inside merged spans. It relocates branch PCs and direct destinations in the window's selector map. Direct taken transfers to unknown destinations and the final unknown successor are excluded from prediction. Indirect destinations use the next recorded flash PC and can omit ITCM detours. Static prediction uses a backward-taken approximation. Dynamic prediction adds a tagged table with two-bit direction counters. These are experimental assumptions.

Demand and predicted instruction lines share a cold two-way round-robin cache. The simulator permits one outstanding speculative fill and a single forward receive buffer. A required line can be resident, still in flight, or require aborting the tail of an unrelated transfer. It charges exposed waits and branch recovery, and records flash activity separately. The [RT1060 manual, Figure 27-17](https://www.pjrc.com/teensy/IMXRT1060RM_rev3_annotations.pdf#page=1635) describes the hardware read path. The timing model omits data traffic, bus arbitration and instruction-specific latency. The branch table geometry and timing parameters in `layout_native.FetchConfig` are hypotheses. Use predictions for comparisons. Absolute times have not been calibrated.

The flash policy uses the smallest predicted stall saving across tied target frames. Positive savings favor a candidate. Sampled scouting uses the same configuration as full-window replay. The first active experiment slot prioritizes this policy. The existing screening, relink and hardware checks still apply. Compare `flash` with `demand` and `mixed` in `ranking.json`. Check missed gain, failure rate and pair accuracy on unseen hardware outcomes before promoting any policy. The learned policy's gate does not certify the flash policy.

### Generate forward reuse proposals

Add `--prefetch-moves` to a search with `--fetch-stalls`, a positive `--limit` and enabled prefetch. This reserves up to half the initial candidate budget (one slot for a single-candidate search) for directed moves. The generator uses ordered round-robin demand misses on the measured target frames. It identifies the instruction that started each forward read and the later misses that can consume it. It ranks exchanges by estimated wait saved, accounting for work between misses and reuse lost in other transitions. It also tries exchanging a successor's block with a compatible block after the source.

This priority assumes the incumbent's demand misses persist. It proposes layouts for replay. It cannot certify their gain. The ordered replay recomputes cache misses, predictions and outstanding transfers after placement. The `coverage` table in `portfolio.json` counts prefetch proposals. A paired candidate can contain a mix of operators. Compare the same seed, replay limit, scout budget and configuration with and without `--prefetch-moves`.

## Search and select challengers

```bash
"${campaign[@]}" --output-dir "$RUN/round1" --seed 379 --max-effects 1 \
  --scout 192 --adaptive-scout --limit 24 --active 6 --finalists 9 --population 24
```

- Repeat `--effect NAME` to restrict the target set. With `--max-effects 1`, each initial move affects one traced effect. Joint search can still combine these moves.
- `--scout-parts 2` uses two long samples. It cannot be combined with `--adaptive-scout`, which splits the same run budget between an initial pass and a central sample for promising or disputed candidates. Small pools and short windows use fixed sampling. The limit counts exact target replays per effect.
- `--active N` exports up to N distinct placements per effect after all-window checks. By default, the first five choices use demand, mixed fetch, corrected gain, prediction disagreement and random exploration. The sixth uses the pairwise model. With `--fetch-stalls`, the flash policy takes the first slot and shifts the others back by one. Use `--active 7` to include the pairwise model in that case. Each policy picks from the remaining candidates. Experiment recipes may have nonpositive predicted gains. Keep them separate from the positive-gain shortlist.
- `--population N` budgets additional distinct joint trials across generations. The solver recombines parents, mutates groups, keeps feasible intermediate steps and reserves every fifth proposal for a random restart when available. Every child receives ordered replay before selection. Inspect the `joint` entries in `portfolio.json` for rejections and source images.

Freeze `hardware.json`, the portfolio, inputs and recipes before linking. The hardware schedule records predictions, physical projections, target frames and board assignments. A measured peak and its target may move in opposite directions. Credit the full gain on the original target, use the worst gain among ties and evaluate the effect's new peak independently.

## Measure and update

Relink each experiment recipe against the same object set. Check the manifest against the recipe placement digest and run the static layout gates. Keep a trusted record of the HEX, playlist and pre-link object digests for each image. Archive its ELF, map, recipe and manifest. Pin the resulting image and expected artifact hashes through the shipping profiler. Use one checkout per board at the same revision. Follow each serial's job order, matching its physical port at capture time. For example, with the pinned profile environment set for one job, run

```bash
HS_PROFILE_TREE="$TREE" HS_TEENSY_PORT="$PORT" HS_PROFILE_OUT="$TRIAL/$EFFECT.log" \
  bash tools/profile_one.sh --segment 0 "$EFFECT" 430 > "$TRIAL/$EFFECT.run.log" 2>&1
```

Check both the board serial and the captured HEX. Keep every complete result including regressions. Import the focused logs with their original filenames and receipts. Repeat the scan, records and audit options for all members of one frozen batch.

```bash
"${campaign[@]}" --output-dir "$RUN/audit1" --scan "$A/$EA.log" --records "$A/record.json" \
  --scan "$B/$EB.log" --records "$B/record.json" --audit-hex "$HA" --audit-hex "$HB"
"${campaign[@]}" --output-dir "$RUN/round2" --seed 409 --scout 192 --adaptive-scout \
  --limit 24 --active 6 --population 24 --parent "$A" --parent "$B"
```

The next search refits from the verified database and excludes previously measured target placements. Each parent directory must contain the measured sibling's `recipe.json`, `firmware.hex` and `manifest.json`. Evolution can reuse independent edits only when the measured peak and target improved safely on every matched observation. Combined images require fresh hardware evaluation.

## Read the evidence

`ranking.json` counts unique local target placements by effect. The campaign goal is 200 across at least 20 effects. Local means at most 5% of section spans changed. The preference model compares the same effect and frame on the same board with matching mode and predecessor. Repeats share a placement and each effect has equal weight. Scores are ordinal. The ranking test holds out the audited images together and excludes aliases of their physical placements. With no explicit holdout the comparison is diagnostic.

Set `--batch` to the number of placements a selector can buy per comparison group. Regret is the best eligible target gain available minus the best eligible gain selected, with zero credit for failures. Compare selectors on the same slots and record elapsed board time separately. The gate assumes equal slot cost. It requires 20 winning groups across 10 effects, 20% lower mean regret than the best simple selector, a positive lower bootstrap bound across effects and no increase in allowance failures. This gate does not enable automatic timing correction.

`repeats.json` lists borderline trials and alternating control and candidate capture orders. Preserve the exact board, lead-in, capture type, segment and frame set. Group jobs for the same full sweep together. Re-import fresh matched logs and pass `--repeat-pairs pairs.json` during audit. The JSON object maps each candidate HEX to a list of `[control_log_sha256, trial_log_sha256]` pairs, even when the trial ran first. The default is three pairs. Median intervals need at least six independent pairs. Original violations remain visible and require review. Focused results cannot qualify a layout. Use the complete paired shipping sweep for acceptance.


## Test placement hypotheses

Add `--spacing-study study.json` to an offline campaign to write `spacing.json`. The input is an object with two arrays of measured HEX digests, `discovery` and `followup`, and no other keys. Freeze the first list before examining later captures. Use direct-start, same-board focused trials against the campaign control. Unmatched targets are listed separately. Keep repeats and all aliases of one projected placement in the same cohort.

The diagnostic reconstructs the full target window. Section communities come from weighted modularity on inter-section transfers. Each anchor is the mean run-entry address of the most visited section in that community. The embedding factors positive pointwise mutual information over one to four steps of the same graph. Its 16 coordinates stay fixed when an image moves. Only similarity weights enter the distance model, so unrelated effects need no shared symbol names or coordinate basis.

| Model | Inputs relative to the control |
|---|---|
| `anchor` | Transfer-weighted physical and shortest 16 KB ring distances between anchors and share within 1 KB on the ring |
| `transfer` | Physical and ring distances for transfers within and between communities |
| `pressure` | Run-entry mass sharing sets, mass outside the two busiest communities per set, set overlap between neighbors and count of sets shared by at least three communities |
| `cluster` | Combined `anchor`, `transfer` and `pressure` inputs |
| `plain`, `embedding` | Pairwise distances and set overlap weighted by visit frequency, with the latter separating similar, indirectly connected and dissimilar sections |
| `interactions` | The `cluster` and `embedding` inputs, their products with the mixed-fetch score, similar-section overlap times ring distance and third-community mass times anchor ring distance |
| `mod8` through `mod128` | Aligned entries, crossed boundaries per run, circular offset difference from the last byte of a run to the next section's entry, and aligned transfer targets |
| `phases` | Combined `mod8` through `mod128` inputs |
| `sets` | Same-set transfers, shortest set distance, third-community mass and adjacent community overlap |
| `fetch`, `coupled` | Combined 8 and 32 byte inputs and their interactions with each other and set pressure |
| `splits` | Gains and losses in aligned entries and boundary crossings per transfer community at 8 and 32 bytes |
| `occupancy` | Contact weight beyond the two busiest physical lines per set, measured within communities and across pairs that exchange control |
| `alignment` | Joint preference using the eight directional split features and two occupancy features |
| `recurrent` | Indirect overlap, total excess, indirect excess and three-group excess on sampled windows, with and without one line of lookahead |

For `splits`, weight each run by its execution count divided by the total count for the frame. First compute the change within each community, then sum positive and negative changes separately. This preserves a loss in one community even when another improves equally. The 8-byte boundary is an experimental predictor. The cache line is 32 bytes.

For `occupancy`, count each line touched by a run, including interior lines, once per repetition. Merge references to the same physical line before sorting by weight within each set. The internal fraction divides excess weight summed across communities by all contacts. For the joint fraction, merge each neighboring pair's footprints and average its excess fraction in proportion to transfers in either direction. An effect with no inter-community transfers has zero joint fraction. These fractions describe concentration over a window. Actual residency depends on access order. Neither statistic measures speculative fetches.

For `recurrent`, sample up to 64 evenly spaced windows of 1,024 dynamic runs, expanding repetitions only at sampled positions. Short frames use one window. Within each window, keep communities that execute in both halves. A set has indirect overlap when two communities that never transfer directly in the frame each have a separate, exclusively owned line there. The triple condition requires exclusive lines for at least three communities. Shared lines contribute once to occupancy and cannot establish separate owners. Divide the contact weight in indirect sets and the excess weight in each category by total retained contact weight. The categories can overlap. Repeat with the next 32 bytes after each run as a sensitivity test. Use ordered replay to estimate misses.

Use `cross_validation` for exploratory leave-one-effect-out comparisons. `followup` scores subsequent rivals and `unseen` restricts those to previously unseen effects. Each group needs at least three distinct placements with varying outcomes. Feature magnitudes are normalized within the offered set without using timings. A regularized linear preference model fits within-effect differences, excluding the tested effect from training. Models prefixed with `mixed+` add that preference to the normalized mixed-fetch score. All comparisons use one pick per effect. Ties split credit. The bootstrap interval resamples effects and measures regret saved relative to mixed fetch. It describes an individual comparison without a correction for trying several models. These reports do not change candidate scores or acceptance.

To freeze a comparison prospectively, combine `--spacing-study study.json` with `--active N` in a search. The campaign writes `spacing_forecasts.json` with the schedule digest, candidate recipes, placement digests, input features and model scores. Only discovery records train the predictors. Preserve that file and the linked image hashes before measuring any candidates. For a later audit, put the measured image hashes in `followup`. Check for missing labels or changed candidates before comparing the predictions. Report gains on the original target and separately report the observed peak, including any change of peak frame.

Each candidate's `alignment_terms` sum to its `mixed+alignment` preference. Subtract the runner-up's terms to identify which inputs changed the ranking. Compare only within the same offered set because normalization depends on the other candidates. The contributions explain the prediction in score units. They do not measure a hardware timing cost.
