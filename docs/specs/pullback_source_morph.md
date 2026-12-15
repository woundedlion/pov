# Workbench presets and per-preset sources

**Status.** Preset authoring and planar endpoint morphing are implemented.
RiverStones integrates through the fixed tessellation opt-in.

- **Baseline.** Code citations are against Holosphere `93f7702d1` and
  daydream `6d859976`.
- **ITCM figures** come from the phantasm firmware ELF built 2026-11-17
  23:32 from `e42e6c190`. The two later commits change only preset data.
- **RiverStones qualification** is tracked with its preset integration.

## Problem and scope

Shader documents already describe presets fully:

- `preset_bank.presets` holds per-preset values; every parameter is
  classified `preset`.
- `preset_bank.edges` holds transitions, each with a duration, an easing and
  a path policy.
- `choreography` holds dwell and `generated_order`.
- `absent_edge_fallback` decides what happens at each origin when no edge
  exists.
- `scripts/shader_workbench.mjs` `evaluateTransition` is the reference
  evaluation. It returns `{from, to, mix}` for every enum8 parameter in
  mid-transition: every enum8 is `MIXED_ENUM` ([shader_workbench.mjs (lines 549-551)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/scripts/shader_workbench.mjs),
  `1253-1254`).

Two gaps remain:

1. **The workbench cannot author presets.** It applies a preset's values from
   a dropdown. The store has no preset-bank edits at all
   ([chain_document_store.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/chain_document_store.js#L385-L388)); `setPresetValues(presetId, …)` writes
   values into one preset.
2. **The source is fixed for the whole document.** It is a chain operator
   (`sample.grid.v4`, `sample.spiral.v3`, …), and the chain is shared by every
   preset. A preset cannot choose a different source, so nothing can morph
   from Grid to Spiral.

This spec closes both gaps:

- **Part A:** preset authoring in the shader workbench, with transition
  preview and sliders that animate.
- **Part B:** the planar source kind becomes a per-preset parameter. A
  transition blends sampled endpoint fields when the source kind or its live
  controls differ. The other stages interpolate their own per-preset values.

Out of scope:

- Spherical sources (`sample.spherical-noise.v1`,
  `sample.spherical-cells.v1`). They skip the projection band and remain
  chain operators.
- Varying the chain's structure per preset.
- Authored-topology composed effects (`AuthoredSampleParams`,
  [composed_policies.h (lines 186-190)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/composed_policies.h)).
- Interrupting a transition by another transition. An automatic change is
  refused while a transition runs; manual and synchronized changes, and
  slider writes, end it ([core/control/choreography.h (lines 372-430)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/control/choreography.h)).

## Engine contracts this spec relies on

- **Enums hold.** Mid-transition, an enum keeps its outgoing value until
  progress reaches 1. `Fields::interpolate` initializes its output with
  `t < 1 ? a : b` ([core/render/pullback/fields.h (lines 280)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/fields.h)). The interpreter's
  `sample_params` uses the same code.
- **One blended enum today.** `palette-mapping` is the only enum that blends.
  It does so through `PaletteMappingWeights`: a weight per curve with an
  `exact` fast path ([color_controls.h (lines 265-303)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/color_controls.h)). `ComposedPalette`'s
  `adopt`, `arm`, `blend` and `parameter_written` maintain it, and
  `FrameInterval::at_into` lerps it per column ([composed_interval.h (lines 245)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/composed_interval.h)).
- **Column time.** `FrameInterval::at_into` interpolates every family that is
  not constant at each column's time. The interpreter's `prepare_column` does
  the same, but only when `history_continuous()` holds. That requires every
  enum byte and every `SNAP` float to match between the two frames, except
  fields admitted by `temporal_hold_field` ([interpreter.h (lines 362-384)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/interpreter.h)).
  Otherwise ShaderChain shades every column at the frame's end
  ([chain_host.h (lines 248-255)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/workbench/shader/chain_host.h)).
- **Translation.** Affine translation is recomputed every frame as
  `wrap_t(phase) · turn(basis)` ([warp.h (lines 484-498)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/warp.h), `569-574`). The basis is
  the downstream source's lattice, or `square_lattice(lattice_period)` when
  it reports none ([warp.h (lines 482-484)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/warp.h)). The same lattice reduces the path
  length fed to `SourceKind::DISPLACEMENT` modulation when the affine tracks
  path length ([composed_descriptors.h (lines 705)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/composed_descriptors.h); [warp.h (lines 576)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/warp.h), `793`, `817`).
- **Promotion** (`scripts/generate_composed_presets.mjs`):
  - Dwell must be uniform.
  - Camera spin must be uniform, unless the effect has authored topology
    (line 210).
  - Non-live enum8 fields must be uniform across presets (lines 211-221).
  - Easing must be `LINEAR` or `EASE_IN_OUT_SIN` (lines 175, 193-194).
  - Only `PARALLEL` path policies map.
  - Each preset departs by at most one edge, to its successor in
    `generated_order`.
  - A preset with no departing edge requires `automatic: SNAP`. All 24
    documents have `automatic: REJECT`, every adjacent edge, and uniform
    dwell 600.
  - The C++ choreography `static_assert`s that each departure is shorter than
    the dwell ([choreography.h (lines 381)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/control/choreography.h), `601-611`).
  - Manual and synchronized changes always snap.

## Part A — Presets in the workbench

### Preset rail

A rail above the strip shows the presets in `generated_order`:

```
 [◀] [▶ Next] [⟳ Show]  ━━━━━━━●━━━━━━━ 62%      dwell 10 s 🔒   ⚠ promotable
 ┌ Coupled grid ┐ ─ 8.0 s · ease-in-out sine ─▶ ┌ Spiral bloom ┐ ─▶ ┌ Bands ┐ ─▶ [+]
 │ Grid         │                               │ Spiral       │    │ Bands │
 └──────────────┘                               └──────────────┘    └───────┘
```

**Preset tiles** show the display name and the source kind (from Part B).

- **Select:** selecting a tile makes it the *active preset*. Row edits write
  that preset, and the preview snaps to it, as the engine does for manual
  changes.
- **Tile actions:** rename (changes `display_name` only; `preset_id` stays
  stable), duplicate, and delete (refused for the last preset).
- **Add:** `+` duplicates the active preset after itself, with a fresh
  `preset_id`.
- **Reorder:** dragging a tile, using the chip-drag pattern, rewrites
  `generated_order`.

**Edges** appear as a pill between each pair of neighbours, including the
wrap from the last tile to the first.

- **Always present.** The rail keeps one edge on every neighbour pair. Adding,
  duplicating, deleting and reordering re-key the edges to the new
  neighbours. A pair that already had an edge keeps its settings; a new pair
  gets a default edge (480 frames, `EASE_IN_OUT_SIN`, `parallel`).
- **Store change.** `dropDegenerateEdges` must stop removing neighbour edges
  whose endpoint presets have become identical
  ([chain_document_edits.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/chain_document_edits.js#L110-L121), [chain_document_store.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/chain_document_store.js#L346)). A
  transition between identical presets is harmless, and promotion needs the
  edge.
- **Pill fields:** duration, and easing limited to the two promotable
  easings. Path policy appears under "More".
- **Edges the rail does not draw.** On load, any existing edge between
  non-neighbours is left untouched but flagged. No current document has one.

**Dwell** is one value for the show, with the same derived lock as parameter
rows (below). A document loaded with non-uniform dwell shows the lock
inactive; one click makes the dwell uniform.

**Promotability indicator.** It lists each promotion rule the document breaks,
each with a jump-to:

- non-uniform dwell;
- non-uniform camera spin, for effects without authored topology;
- a non-live enum that differs between presets, other than `sample.source`;
- a non-`PARALLEL` path policy, or an easing other than the two promotable
  ones;
- a departure at least as long as the dwell;
- a cross-kind edge refused by the lattice rule (Part B).

The workbench still renders such documents; they just cannot be promoted.

**Transport:**

- **Next:** plays the edge from the active preset to the next one.
- **Show:** loops dwell and edges in `generated_order`.
- **Scrubber:** sets the evaluation frame within the selected edge. Dragging
  it pauses playback.

**New store edits:** add, duplicate, delete, rename, reorder, edge edit,
dwell edit, and `setValuesInAllPresets(values)`.

- **Undo:** each edit is one undo entry, and passes `validateShaderDocument`.
- **Coalescing:** `setValuesInAllPresets` coalesces by parameter, as
  `setPresetValues` coalesces by preset.

### Per-preset editing affordances

Every parameter is per preset, so the rows show how presets differ:

- **Change marker.** A dot on a row whose value in the active preset differs
  from the previous preset's.
- **Row menu.** *Apply to all presets*, and *Copy from previous*.
- **Same in all presets lock.** The lock is derived from the document and
  never stored:
  - It shows active when every preset holds the same value, and inactive
    otherwise.
  - Clicking an inactive lock writes the active preset's value to every
    preset as one undo entry, which makes it active.
  - While it is active, edits write every preset.
  - Clicking an active lock unlocks the row until its next edit. That edit
    writes only the active preset, and the lock then reads inactive from the
    document again.

  The unlock is transient UI state, like the scrub position, and is never
  saved.
- **Structural edits** (adding, removing or reordering stages) stay
  chain-wide. A new stage's values are seeded into every preset.

### Preview and live sliders

**Evaluation.** Playback evaluates
`evaluateTransition(descriptor, bank, from, to, frame, catalog)` once per
frame. The catalog argument is new; Part B needs it.

**Writes.** Values reach the ShaderChain effect through a new **non-pausing**
write path. Every chain parameter is registered animated
([chain_host.h (lines 714-718)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/workbench/shader/chain_host.h)), and an animated write pauses animations
([chain_host.h (lines 300-301)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/workbench/shader/chain_host.h)). `applyPreset` currently works around this with
`restoreAnimationsPaused` ([shader_documents.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/shader_documents.js#L237-L269)). ShaderChain keeps
the previous frame's values across writes, so values written once per frame
are interpolated at each column's time, subject to `history_continuous()`.

What reaches the engine:

- **Numeric parameters** are written as values.
- **Held enums** (the default) are written as `from` until mix = 1, then as
  `to`. That is the engine contract.
- **Blended enums** (`palette-mapping`, `sample.source`) carry
  `{from, to, mix}`. Which enums blend is a catalog field attribute exported
  from C++ (`blend: true`), not a descriptor key: `exactKeys` would reject a
  new key ([shader_workbench.mjs (lines 544)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/scripts/shader_workbench.mjs)), and it would change digests.
- **Source endpoint payload.** The transition write carries the source instance,
  each preset's source controls, the evaluation frame, edge duration and
  easing. A scrub marks the batch as a seek.

**What the sliders show:**

- **Chain parameter rows** display the live evaluated values during playback.
  Today they display only stored values: the rows read `getValues()` from the
  document.
- **Playback and edits.** The rows are read-only while playing; the first
  edit pauses playback and snaps to the active preset.
- **Enum rows** show `from → to`. A blended enum shows a progress fill; a held
  enum shows it switching at the end.
- **Effect panel.** Its numeric sliders already re-read live values every
  frame ([ui/effect_param_values.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/ui/effect_param_values.js#L86-L97)), so they animate with no change.

**Parity.** Frame-by-frame parity between the compiled effect and the
interpreter is checked only when both the descriptor digest and the preset
bank digest match the compiled effect. Today parity is armed on the
descriptor digest alone ([shader_documents.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/shader_documents.js#L162-L172)).

- **Bank digest export.** `PRESET_BANK_DIGEST` must be exported to wasm and
  added to the official-document record ([shader_document_state.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/shader_document_state.js#L12)).
- **Stepping.** A wasm binding starts edge *i* → *j* on the compiled effect
  and steps it one frame at a time, without the slider writes that cancel
  transitions.
- **Tolerance.** It reuses `DOCUMENT_CHANNEL_TOLERANCE`
  (`tests/composed_effect/base_cases.h`).

## Part B — Per-preset planar source

### Source kinds and families

`sample.planar.v1` has one selector, `sample.source`, a blended enum8. Each
value names one compiled kind:

| Value | Family |
|---|---|
| `grid` | grid |
| `twin-wave` | twin-wave |
| `bands` | bands |
| `spiral` | spiral |
| `tessellation-triangular-cells`, `-edges` | tessellation |
| `tessellation-square-cells`, `-edges` | tessellation |
| `tessellation-hexagonal-cells`, `-edges` | tessellation |
| `projected-noise-simplex`, `-fbm3`, `-ridged3` | projected-noise |

There are 13 values, which fit the 16-bit gate mask ([fields.h (lines 113)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/fields.h)).
Tessellation's shape and fill, and the noise basis, fold into the kind,
because composed effects compile them as template parameters
(`Tessellation<Kind, Fill>`, `ProjectedNoise<Basis>`).

**Field ids.** Fields are namespaced by family, as
`sample.<family>-<field>`: `sample.grid-pattern-freq`,
`sample.tessellation-cell-scale`, `sample.spiral-coordinate-system`.

- **Why namespace.** Families declare the same field id with different
  domains. For example, `pattern-freq` spans 0.01–64 for Grid and 0.1–20 for
  Spiral.
- **Why by family.** Kinds within one family share fields.
- **Parsing.** Ids parse by longest prefix. No family id, and no
  operator-level field id (`source`, `edge-width`, `weight-mode`,
  `coverage-mode`), may be a prefix of another; the catalog asserts it.
- **Operator-level fields.** Weight and coverage stay at the operator level,
  applied once after the source.

**Hard-coded field names** that must learn the namespaced ids:

- unit derivation ([shader_workbench.mjs (lines 67)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/scripts/shader_workbench.mjs));
- `engineControlNames` ([shader_workbench.mjs (lines 1415)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/scripts/shader_workbench.mjs));
- `scalarMember` renames ([generate_composed_presets.mjs (lines 77-79)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/scripts/generate_composed_presets.mjs));
- `liveTopology`, which names `sample.spiral.v3` and `coordinate-system`
  (line 34);
- `authoredLiveTopology` (line 42);
- Spiral's `CENTER_GATE` field name ([source.h (lines 132-134)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/source.h)).

**Field liveness.** A field is *live* in a preset when:

- its family contains the preset's kind; and
- its gate passes, if it has one.

Tessellation's fill gate becomes a gate on `sample.source`, with a mask of
the `*-cells` or `*-edges` values: the `line-*` fields are dead in a cells
kind, and the `cell-*` fields in an edges kind ([source.h (lines 270-274)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/source.h),
`318-321`). Spiral's coordinate-system gate and `edge-width`'s gate on
`coverage-mode` stay as they are.

**Row visibility.** The workbench shows live rows only. `TopologyGate` is
same-family, and composed only evaluates colour gates
([composed_registration.h (lines 429)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/composed_registration.h)). Composed effects therefore register every
compiled family's sliders, including all tessellation fill fields.

### Store upgrade and downgrade

The single-kind operators stay, so existing documents and their digests are
unaffected.

- **Upgrade.** Choosing a planar kind other than the chain's current kind, in
  any preset, replaces `sample.<kind>.vN` with `sample.planar.v1` under one
  undo entry. This needs a new store edit, because `replaceSpan` drops values
  when a label changes operator ([chain_document_edits.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/chain_document_edits.js#L186-L190)). The edit:
  - carries every value into the namespaced ids;
  - rewrites `serialization.fields`, interpolation groups and
    `path_policies[].groups`, as `relabel` does (`:246-249`);
  - migrates the operator's clock state;
  - rebuilds `declarationTemplates`, which is built once per store by
    operator ([chain_document_store.js](https://github.com/woundedlion/daydream/blob/6d8599768cdff04f208e67180c54e4d697ffbd9e/src/workbench/shader/chain_document_store.js#L190-L200)).
- **Downgrade.** It happens only on an explicit "Simplify source" action or
  at export, when every preset uses one kind and each authored transition
  has the same live source settings at both endpoints. Export keeps the
  planar source when reducing it could change endpoint sampling. A
  single-preset document keeps each family's values while the author edits.
- **Seeding.** When a preset switches to a family it has not used, the store
  seeds that family's fields from the nearest preset using the family,
  searching backward and then forward, else from the catalog defaults.
- **Noise identity.** Planar projected noise seeds with the legacy operator
  id and resource key. Otherwise `instance_hash(instance, operator_id)` and
  the composed qualified-key hash would draw a different field after the
  upgrade ([operators/common.h (lines 151-153)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/operators/common.h), [operators/model.h (lines 96-102)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/operators/model.h),
  [composed_clocks.h (lines 107-110)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/composed_clocks.h)).
- **Version bumps:** the chain snapshot schema
  (`CHAIN_SNAPSHOT_SCHEMA_VERSION`, now 5) and deeplinks for the new
  operator, and the composed `PARAMETER_SCHEMA_VERSION` of any effect
  adopting it.

### Endpoint fields

A rendered morph retains two authored source endpoints. Each endpoint carries
the selected kind and the controls read by that kind. The sampler evaluates
both endpoints at the same working plane coordinate and blends their signed
scalar values as `lerp(field(P), field(Q), t)`. The rule covers both same-kind
and cross-kind edges. Tessellation scale and softness are examples of
controls that can change the field even when the kind stays fixed.

At each column, interpolate the previous and current normalized elapsed edge
times, then apply the edge easing and clamp its result to [0, 1].
The first interval starts at edge time 0 and the last ends at edge time 1.
A dwell, an exact endpoint, or two identical live source fields can use one
sample. Selecting a preset, changing a slider, or seeking can discard the
retained morph. A snap renders the destination state for the whole frame.

Numeric row values still follow `evaluateTransition`. During playback the
interpreter also receives both source endpoints and the raw edge timing in
the same parameter batch. The source kernel reads the retained endpoint
controls during the blend. Controls that are live in just one preset keep
that preset's value in the evaluated rows as well.

Each source family advances its clocks on every frame. Both endpoint
samples use the clock state at the column time. The other stages sample
their interpolated controls once per column. Weight and coverage apply
once to the blended source value. Both samples receive the affine stage's
working coordinate, and displacement modulation uses the stage's path
length.

`sample.planar.v1` uses endpoint sampling automatically. A composed effect
using a fixed tessellation policy can set `Spec::SOURCE_MORPH` to use the
same rule without changing its parameter schema. The interpreter supports
endpoint sampling on fixed tessellation preview edges as well.

The RiverStones acceptance case (`50884fa8d`) checks three plane points
at quarter, half and three-quarter progress during both automatic edges.
With endpoint sampling enabled, all 18 intermediate values match the
scalar blend within `1e-5`.

### Translation lattice

The source's lattice matters to an upstream affine stage that **translates**
or that **tracks path length** over the lattice.

**Admission rule.** A cross-kind edge from P to Q is legal when either holds:

- no upstream affine stage translates or tracks path length;
- the *effective* basis of kind A at P's values equals the effective basis of
  kind B at Q's values.

**Comparison:**

- **Which values.** The comparison uses A at P's values against B at Q's
  using the fields each endpoint samples.
- **Effective basis.** The source lattice, or
  `square_lattice(lattice_period)` when the kind reports none.
- **Equality** is float32 `==` on the four components, so `-0.0 == +0.0`.
  For example, Bands at angle 0 produces `b.re = -0.0f`
  ([source.h (lines 113-117)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/source.h)).
- **One implementation.** The rule is evaluated only by the C++
  `translation_lattice` functions:
  - the workbench gets it through a wasm workbench binding;
  - the promoted-document check gets it through a native test over each
    promoted document's edges.

  `shader_workbench.mjs` has no lattice code, and none is added.

**In practice**, an effect whose affine translates or tracks path length can
only morph between kinds with equal bases. That means Grid ↔ Bands at angle 0
and equal period (Grid's period is `2π / pattern_freq`, [source.h (lines 70)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/source.h)), or
tessellation pairs of one shape at equal `cell_scale`. A commensurability
test on the turn vector would admit more pairs, and is a possible later
extension.

**Reported lattice during a morph:** the `from` kind's until the weights are
exactly the `to` kind, then the `to` kind's. On admitted edges the two are
equal or unused.

**Compile-time answers for `Planar<Kinds...>`:**

- **Repeat reduction:** `RECTANGULAR` only when every kind declares
  `RECTANGULAR_TRANSLATION_LATTICE`; otherwise `GENERAL`, or `UNWRAPPED` if
  no kind reports a lattice.
- **Fallback Lattice Period slider:** registered when any kind lacks a
  lattice (`AffineReads.fallback_lattice`).
- **Runtime lattice:** `WarpProvider::downstream_lattice` specializes on the
  planar selector family, and reports the lattice above.

### Composed effects

`Source::Planar<Kinds...>` is the composed policy:

- **`Kinds...`** is the set of compiled kinds, for example
  `Tessellation<SQUARE, CELLS>`. The promoted-document check requires it to
  be exactly the kinds some preset selects, as `Warp::AffineForm` does for
  affine parts.
- **Families.** One family at key `"source"` holds the selector. Each family
  in use gets its own dot-free key, such as `"source_grid"`. The generator
  splits members on the first dot ([generate_composed_presets.mjs (lines 264)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/scripts/generate_composed_presets.mjs)), so a
  key like `"source.grid"` would break it.
- **Generator changes:**
  - Exempt `sample.source` from the uniform-enum rule.
  - Emit per-preset `sample.source` values. Today a non-number,
    non-`palette-mapping` value throws "Unmapped composed value" (lines
    164-169).
  - Map `sample.<family>-*` ids to per-family keys in `groupFor`,
    `scalarMember` and `promotedControlNames`.
- **Controls.** No control is registered for `sample.source`; only presets
  select the kind. The promoted-document check enforces that it is never the
  live topology field. Every compiled family's numeric fields register under
  key-qualified names ([composed_registration.h (lines 116-131)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/composed_registration.h)).
- **`prepare`**, once per column: prepare the active source endpoints.
- **`sample`**: evaluate the prepared endpoint kernels, which can have the
  same kind, then blend their scalar values.
- **Approximation metadata** is `CombinedApproximation<Kinds...>`, which
  enforces at most one approximate kind ([contract.h (lines 551-570)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/contract.h)).

### Interpreter

`sample.planar.v1` holds every planar family's fields in its fixed parameter
block, plus the selector. It runs the same fold.

**Budget:** 28 schema fields (24 family + 4 operator-level) replace
`sample.grid.v4`'s 7. That takes GridWarp's document from 128 parameters to
about 149, under `MAX_CHAIN_PARAMS` (224, [interpreter.h (lines 34)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/interpreter.h)).

The interpreter is compiled out of device builds
(`HS_ENABLE_CHAIN_INTERPRETER` is 0 under `ARDUINO`).

### Workbench source UX

- **Selector.** The Source socket's selector, under "Planar sources", writes
  the active preset's kind.
- **Spherical sources.** Choosing one is a structural, chain-wide edit, and
  the selector says so: "Spherical sources apply to all presets".
- **Socket chip.** It shows a kind strip with one mark per preset.
- **Edge pills.** An edge between two kinds reads "morph Grid → Spiral". It
  shows the lattice refusal when the admission rule fails.

## Cost

### Time

| State | Per sample | Per column |
|---|---|---|
| Dwell, exact endpoint, or identical fields | one source sample | one `prepare` |
| Same-kind or cross-kind morph with different fields | two source samples and a lerp | up to two preparations and one eased mix |

**Per-kind cost varies widely**, so the second sample is not a fixed price.
For example, Spiral in equirectangular mode calls `cos` ×2, `sin` ×2, `acos`
and `fast_atan2` per sample ([sources.h (lines 717-730)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/pattern/sources.h)).

- **Headroom.** The ledger has GridWarp at about 44 ms of a 62.5 ms frame
  (16 fps). That leaves roughly 18 ms for the second source.
- **Measurement.** Per-kind sample costs are measured on the bench image
  before choosing pilot pairs.

**Caching.** The retained source endpoint controls stay fixed for the edge.
`FrameInterval` samples column clocks and edge time, and unchanged families
continue to use its constant-family shortcut.

**Budget rule.** The binding constraint is the costliest morph edge on
the effect's worst frame. "No new spills within the first preset cycle"
covers every edge.

### ITCM

Placement today, from `arm-none-eabi-nm` on `.pio/build/phantasm/firmware.elf`
(`.text.itcm` ends at `_etext` = 0x2af40: 175,936 B of the 196,608 B cap, so
20,672 B free):

| Code | Placement | Size |
|---|---|---|
| GridWarp shade pipeline (`Pullback::Pipeline<...>`) | flash (`.text.hot`) | 2,938 B |
| GridWarp `Scan::Shader::draw_column_times` (two names, one body) | flash | 1,172 B |
| `Pattern::grid<GridSourceParams, PreparedSource>` | ITCM (`HS_HOT_ITCM_MEMBER`) | 800 B, shared |
| `Pattern::square_cells<TessellationCellParams>` | ITCM (`HS_HOT_ITCM_MEMBER`) | 460 B, shared |
| `noise_contour` | ITCM, out of line | 340 B, shared |
| `Pattern::twin_wave`, `Pattern::spiral` | flash (`HS_HOT_FLASH_MEMBER`) | 232 B, 272 B |
| `PlaneBands::sample` | flash member; not instantiated, since no device effect uses Bands | — |
| `PlaneSpiral::sample` / `prepare` | inlined today, **no placement attribute** | — |
| `PaletteMappingWeights::lerp` (no placement attribute) | ITCM by the catch-all | 140 B |

Composed shade pipelines are `.text.hot`, which `tools/phantasm.ld` routes to
flash. ITCM holds the shared `HS_HOT_ITCM_MEMBER` kernels plus out-of-line
code without a placement attribute, which falls into the `*(.text*)`
catch-all ([phantasm.ld (lines 246-250)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/tools/phantasm.ld)). Estimate:

| Item | ITCM |
|---|---|
| Kind fold and blend (inlined into the flash shade) | 0 B |
| `grid`, `square_cells`, `noise_contour` at existing instantiations | 0 B |
| TwinWave, Spiral and Bands kernels (flash members) | 0 B |
| Column `prepare`, the four weight hooks (`HS_FLASH_INLINE` / `HS_FLASH_MEMBER`) | 0 B |
| `EnumWeights<4>::lerp` for the palette: same body and placement as today | 0 B |
| `EnumWeights<|Kinds|>::lerp` for the source, placed with `HS_FLASH_INLINE` | 0 B |
| Interpreter operator (not in device builds) | 0 B |
| **Expected total** | **0 B** |

The palette's lerp keeps its ITCM placement. Moving it to flash would demote
a function every composed effect calls, which is outside this feature and an
owner decision under the standing ITCM rule.

Ways it could go wrong, with the rule that prevents each:

- **Spiral outlined.** In a larger fold, GCC may stop inlining
  `PlaneSpiral::sample`/`prepare` ([sources.h (lines 701)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/pattern/sources.h), `716`). Without an
  attribute they would land in ITCM. *Rule:* give them `HS_HOT_FLASH_MEMBER`,
  as `Pattern::spiral` already has.
- **New `grid` instantiation.** `Pattern::grid` is templated on both
  `Params` and `Prepared` ([sources.h (lines 231-232)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/pattern/sources.h)). A new family type or
  prepared wrapper adds 800 B; `square_cells` likewise adds 460 B. *Rule:*
  hand the kernels the existing types. `source_kernel_params<Base>` slices to
  the base, and `TessellationSourceParams` derives from
  `TessellationCellParams` ([core/pattern/types.h (lines 251)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/pattern/types.h)).
- **Source weights lerp left unattributed.** It is a separate template
  instantiation and would land in ITCM at about 150 B. *Rule:* the placement
  attribute is on the source's instantiation.
- **Other unattributed helpers:** about 100–300 B each. *Rule:* every new
  out-of-line function carries a placement attribute.

The landing check is a `.text.itcm` delta of exactly 0 B against the parent.

**Optional pin**, only if a cross-kind morph spills and measurement shows ITCM
fixes it: moving one effect's shade into ITCM costs the shade itself (2,938 B
for GridWarp) plus the inlined kinds. That is roughly 3.5–5 KB per effect,
comparable to the ITCM-resident `AshCloud::shade_shared` (5,868 B) and
`Millefiori::shade` (3,528 B). This is an owner decision with a bytes-versus-ms
table, not part of this spec.

### Flash and memory

- **Flash:** estimated +0.5–2 KB per effect for the added kinds and families.
  Hot-layout order is sensitive, so the landing needs a device A/B on the
  pilot and one unrelated effect.
- **Memory:** one family per compiled family in both frame-interval
  endpoints, the weight vectors, and two prepared kinds in scratch.
  Everything stays in the arena-backed `State`.

## Qualification

These are property tests, not goldens.

**Part A, workbench:**

1. Preset edits round-trip under undo and redo, and exported documents pass
   `validateShaderDocument`. This covers add, duplicate, delete, rename,
   reorder and dwell. Rename never changes `preset_id`.
2. Edges are exactly the neighbour pairs, including the wrap, after every bank
   edit and every structural edit. Pairs that survive keep their settings.
3. Lock state equals "every preset holds the same value" after every edit.
   Clicking an inactive lock makes every preset equal the active preset's
   value.
4. The promotability indicator flags each listed rule exactly when the
   generator throws on it or the choreography `static_assert` would fail.
5. During playback:
   - row values equal `evaluateTransition` at the playback frame;
   - held enums switch at mix = 1;
   - playback never pauses animations;
   - the first edit pauses playback and snaps.
6. Where both digests match, interpreter and compiled playback agree frame by
   frame within `DOCUMENT_CHANNEL_TOLERANCE`. This also settles whether
   engine step *k* equals `evaluateTransition` at evaluation *k*;
   `run_transition` forces 1.0 on the last step ([choreography.h (lines 480)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/control/choreography.h)).

**Part B, engine:**

7. **Endpoint equivalence.** At every dwell, `sample.planar.v1` matches the
   preset's single-kind operator, by `render_diff`. That includes projected
   noise, under the legacy seed. The match is bit-identical for out-of-line
   kernels, and within a tolerance where inlining under fast-math can differ.
   Upgrade, then "Simplify source", leaves the document unchanged.
8. **Continuity.**
   - The field is continuous in the weights.
   - Through a cross-kind transition, adjacent columns differ by a bounded
     amount, with no seam at frame boundaries, including the first and last
     frames. This holds in composed and in the interpreter.
   - `history_continuous()` holds on every frame of a cross-kind edge,
     including Spiral → Tessellation, where `arms` is a `SNAP` field.
9. **Endpoint controls.** Check a same-kind tessellation edge with different
   scale and softness against two independently sampled fields. Check at
   multiple columns that the weight is the easing of interpolated elapsed
   time. Cross-kind and cross-fill edges read each endpoint's live controls.
10. **Evaluation count.** Dwells and identical fields use one sample, and
    a morph between different fields uses at most two. A snap mid-morph
    draws its frame at the selected endpoint.
11. **Lattice admission.** A cross-kind edge is refused exactly when the rule
    fails, for translating and path-tracking affines alike. The workbench
    binding and native checks agree. Test phase-wrap behavior separately for
    the sampled source field and for the affine displacement signal.
12. **Admission and death cases.**
    - A kind outside `Kinds...`.
    - A preset selecting an uncompiled kind, caught by the promoted-document
      check.
    - Prefix-ambiguous field ids, caught by the catalog assertion.
13. **Device.** Profile the costliest morph edge on the pilot. The pass
    bar is no new spills in the first preset cycle, plus a `.text.itcm` delta
    of exactly 0 B.

Wire the new test modules into CI.

## Rollout

1. **Part A** — rail, edges, dwell lock, promotability, transport, live rows,
   new store edits, the non-pausing write path, blended-enum writes,
   interpreter `palette-mapping` blending, and the parity binding with the
   bank digest export. This is useful alone for every existing multi-preset
   document.
2. **Reference evaluation** — the `blend` catalog attribute, field liveness
   and the held rule in `evaluateTransition`, `sample.planar.v1` in the
   catalog, and the lattice binding.
3. **Interpreter and store**:
   - the planar operator and the endpoint source payload;
   - per-column easing and fixed tessellation endpoint sampling;
   - the continuity check for uninterrupted source edges;
   - the upgrade edit and "Simplify source", with clock migration and the
     noise seed;
   - the snapshot and deeplink version bumps;
   - the workbench source UX.
4. **Composed**:
   - `EnumWeights<N>`, with the palette moved onto it;
   - `Source::Planar<Kinds...>` and fixed tessellation opt-in;
   - the generator and control-name mappings;
   - the native lattice test and the `Kinds...` check;
   - the Spiral placement attributes.
5. **Pilot** — GridWarp, which has no affine stage, so every cross-kind edge
   is admitted.
   - Three presets: Grid → Spiral → Bands, with per-preset camera wander and
     colour changes. Spin stays uniform: it is the compile-time
     `CAMERA_SPIN_RATE`.
   - GridWarp's 30-second show uses 84-frame dwells and 52-frame edges.
     RiverStones is the same-kind tessellation case.
   - Framebuffer-dump review, then device test 13.

## Not yet verified

- When `plane_bound_overflow` reads the next op's lattice relative to a kind
  switch ([interpreter.h (lines 913-922)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/interpreter.h)).
- Whether composed affines, which read the `"source"` key regardless of
  adjacency ([composed_policies.h (lines 249)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/composed_policies.h)), and the interpreter, which reads only
  the next op ([interpreter.h (lines 217-225)](https://github.com/woundedlion/pov/blob/93f7702d1a695b683d0fc35ce3eef46dd7faf282/core/render/pullback/interpreter.h)), resolve the same lattice for the
  planar source.
- `Animation::Progress`'s value on the first step of an edge.
- GridWarp's 44 ms and the 960-frame slot come from the project ledger; they
  were not re-measured for this spec.
