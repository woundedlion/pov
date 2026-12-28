# Shader documents

Shader studies use `*.shader.json` as their editable source. The authoring
backend validates the version 2 chain document against the operator catalog
(`scripts/engine_catalog.json`), derives a canonical effect semantic
descriptor, and computes its SHA-256 digest without including preset values or
display metadata.

A preset uses `preset_id` for identity. Its other fields are `values` and an
optional `description`. Import drops legacy preset `display_name` strings.
Stage labels identify parameter paths and must stay unique within a chain.

Validate a document:

```text
node scripts/shader_workbench_cli.mjs check patterns/example.shader.json
```

Print the canonical descriptor with every parameter's `unit` removed and
keys sorted. To reproduce the `descriptor_digest` that `check` reports,
compute the SHA-256 of the output without its trailing newline. Committed
documents carry `unit` on every parameter, so this output is not a diff
base for a document's `descriptor` section.

```text
node scripts/shader_workbench_cli.mjs descriptor patterns/example.shader.json
```

Version 2 documents encode the descriptor as an ordered chain of
`{label, operator}` entries validated against the operator catalog. Labels and
chain order are canonical and digest-bearing, structural variation is an
operator id or a topology enum8 parameter, and every parameter id binds
`<label>.<field>` against the catalog's operator schema. The compiler accepts
the current document schema and operator identities. It migrates these
legacy declarations before validation:

- Three-value `*.palette-mode` domains. Journey follows the original harmonies.
- Four-value `*.coverage-mode` domains.
- Two-value `*.frame` domains.
- Three-value gnomonic `*.hemisphere` domains.
- LINEAR twist-lens `axis-lambda` interpolation.
- Three-value Tiling `*.output` domains. The compiler remaps `borders` to `edges`
  and both `face-type` and `tile-value` to `faces` in defaults and preset selections.
- Knotwork `*.solid`, `*.curve` and `*.motif` domains matching the first 18, 7 and
  9 values of their current domains, respectively.
- Generated-palette `*.mapping-frequency` domains declared as 1–32. The
  compiler lowers the minimum to the catalog's 0.125.
- Knotwork and Truchet `*.material` parameters. The compiler removes them.
- Knotwork and Truchet LOG_POSITIVE `*.line-softness` domains of 1/1024–0.25 or 1/1024–1.
  The compiler uses the catalog's linear domain with a minimum of 0, divides
  each value by its matching line thickness, and caps the result at 1.
- `CIRCLE` edge `dither` controls. The compiler removes them.

The optional boolean `source_morph` is honoured on `sample.tessellation.v3`
and `sample.spherical-tiling.v1` entries, where it contributes to the
descriptor digest and lets preset edges blend the endpoint source fields. A
Tiling entry followed by a Fragment Coordinate stage cannot set it.
Canonical export drops it from other operators. `sample.planar.v1` always
blends its endpoint sources. RiverStones enables it on its tessellation entry.

The descriptor is a semantic identity over the chain, not a complete
reproduction of the effect. It describes `chain`, `parameters`,
`path_policies` and `serialization`; noise seeds,
runtime clocks, prepared frames and approximation oracles live only in the C++
effect.

Scalar parameters use binary32 storage. The catalog assigns each scalar a
`LINEAR`, `LOG_POSITIVE`, `SHORTEST_PERIODIC` or `SNAP` curve. `SNAP` scalars
hold the departing value until their path group completes.

Discrete choices — color mappings and topology fields — use enum8 storage
with `MIXED_ENUM` interpolation. During a Lerp, `palette-mapping` and the
planar `source` selector carry both endpoints and a blend weight.
Other selectors hold the departing value until their path
group completes. A planar selector live at only one endpoint uses that
endpoint's value between the start and end ticks. While modulation sources
morph, affine `path-length` takes the departing value if the last morphing
layer departs from `displacement` and the destination value otherwise.
Palette, modulation and source morphs can blend their layers separately.

Preset records provide one value for every parameter. Transition edges name a
descriptor-owned path policy and a bank-owned easing. Duration is a nonnegative
tick count. Zero ticks snap to the destination.
An edge may set `segue` to `SNAP`, `LERP`, `FADE`, `COLLAPSE`, `CRUMBLE`, `MELT` or
`CIRCLE`.
The default is `FADE` for chains with Tiling or Knotwork sources and `LERP` otherwise.
All timed segues use the edge's easing. `CRUMBLE` and `MELT` apply it separately
to the outgoing and incoming falls. `FADE` and `COLLAPSE`
apply the envelope `|1 - 2p|` to the eased progress `p`. Only `LERP` uses the
path policy. `SNAP` switches immediately regardless of duration.

Timed `CRUMBLE` and `MELT` edges need at least five ticks. `CRUMBLE` accepts
`noise`, which controls grain release jitter. `MELT` accepts `viscosity`,
which controls the initial resistance to motion. Both controls are optional
and range from 0 to 1. Timed segues other than `SNAP` can set the boolean
`freeze_outgoing`. It defaults to true for `CRUMBLE` and `MELT` and false
for other segues.

`CIRCLE` reveals the incoming preset inside a spherical cap that expands
with eased progress. Its optional `antialias` control blends across the rim
with a width from 0 to 16 canvas pixels. A composed pipeline opts in with
`CIRCLE_DEPARTURES` to retain the outgoing clocks and color resources during
the reveal.

`choreography.generated_order` lists every preset once in show order.
`choreography.dwell` gives each preset's hold in ticks (1–65535), lists every
preset when present and is required for promotion. In a promoted multi-preset
bank, a preset departs by at most one edge, to its successor in that order, and
a timed departure is shorter than its dwell.

Each entry in `absent_edge_fallback` must be `SNAP` or `REJECT`. The workbench
uses `manual` for preset stepping and `automatic` for Show playback. Promotion
of a multi-preset bank requires `automatic: SNAP` when a preset has no edge.
The schema also requires and validates `synchronized`, `restore` and `authoring`,
which have no effect on playback or promotion.

## Generated and hand-authored sources

`node scripts/generate_promoted_shader_documents.mjs` rewrites the documents
named by the effect specs in the script. Edit the specs for generated
documents and edit the remaining `*.shader.json` documents here.

After editing a hand-authored document, open it in the daydream shader
workbench. Use **Export** to copy canonical JSON to the clipboard and update
the existing file. Use **Save As** to write a separate copy with a new
document ID. Canonical serialization
uses sorted object keys, two-space indentation and LF endings. It rounds
scalar preset values to binary32 and sorts parameters by ID, presets by
`preset_id` and edges by their combined `from>to` key.
Run `node scripts/generate_composed_presets.mjs` to refresh the effect header.
`node scripts/generate_promoted_shader_documents.mjs --check` verifies canonical
serialization and generated-document freshness.

The engine installs the promoted documents, the Fishbowl study and
`catalog.json` into
`daydream/generated/shader/patterns/`. The catalog is a manifest:
`source_documents` maps each composed effect's identity to its authoring document,
and `product_group` supplies the effect names in the shader workbench's
Source picker.
`scripts/shader_workbench.test.mjs` gates membership:
every document backing an effect appears in `source_documents`.

For control resolution, generated documents use the chain labels `camera`,
`lens`, `project`, `affine`, `warp1`/`warp2`, `sample`, `transfer`,
`colorize`, and `modulation` or `displacement` for the color-modulation stage.
For hand-authored documents, the workbench uses the operator to resolve
source (`sample.*`), projection (`project.*`) and palette (`colorize.*`) stages.
For warp stages, `warp` and `warp1` select `outer_warp`, and `warp2` selects
`inner_warp`. Other labels serve as resource keys. Match them to the composed
effect's C++ spec, as with `surface` in AshCloud. The preset generator also
maps `transfer` and `cutout` to `value`.

A promoted document applies most writable parameters to registered controls by
name. `color.modulate.v1` fields bind by typed document resource and member ID.
`scripts/wasm_smoke.mjs` writes and reads back writable typed members. Read-only
compiled members must match the preset value.

Fixed topology fields, planar fields from source families unused by every
preset, and `camera.spin-speed` (held by the compile-time constant
`CAMERA_SPIN_RATE`) are exempt from control-name resolution.
Fields left dormant by the document's modulation source or coverage mode, such
as `edge-width` under `weight` coverage, are exempt when their values are finite
unless the compiled effect registers a control that keeps them live.
Affine parts a composed stage compiles out register no control and must stay
inert: rotation rate and shear at zero, translations strictly between -0.5 and
0.5, scales at identity, and speed, repeat cells and lattice period finite.

Examples of promoted source documents include `kaleidoscope_melt.shader.json`,
`chromatic_lichen.shader.json`, `curl_flow.shader.json`, `mermaid_skin.shader.json`,
`grid_worms.shader.json`, `ash_cloud.shader.json`, and
`kaleidoscope_smooth.shader.json`. Open a document in the Shader Workbench to
inspect its graph and current preset settings.

`fishbowl.shader.json` is a standalone study. Load it with **Open…** in the
Shader Workbench to edit the full spherical Lissajous curve. The Source
picker lists only promoted documents. **Weave** controls
crossing shadows, while **Repeats** and **Black gap** control the palette
bands along the curve. The separate Fishbowl effect traces the curve with a
growing, fading trail.

`example.shader.json` stays local as the CLI sample. Both studies have a
null `effect_id` and stay outside the promoted catalog.

For each promoted document, `core/platform/effect_identity.h` maps the
`effect_id` to a class in `effects/<ClassName>.h`. For example,
`elemental-circle` maps to `Elemental` in `effects/Elemental.h`.
