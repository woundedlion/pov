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

The optional boolean `source_morph` is honoured on `sample.tessellation.v3`
and `sample.spherical-tiling.v1` entries, where it contributes to the
descriptor digest and lets preset edges blend the endpoint source fields.
Canonical export drops it from other operators. `sample.planar.v1` always
blends its endpoint sources. RiverStones enables it on its tessellation entry.

The descriptor is a semantic identity over the chain, not a complete
reproduction of the effect. It describes `chain`, `parameters`,
`path_policies` and `serialization`; noise seeds,
runtime clocks, prepared frames and approximation oracles live only in the C++
effect.

Scalar parameters use binary32 storage. Discrete choices — color mappings and
topology fields — use enum8 storage with `MIXED_ENUM` interpolation. During a
Lerp, `palette-mapping` and the planar `source` selector carry both endpoints
and a blend weight. Other selectors hold the departing value until the edge
ends. Palette, modulation and source morphs can blend their layers separately.

Preset records provide one value for every parameter. Transition edges name a
descriptor-owned path policy and a bank-owned easing. Duration is a nonnegative
tick count. Zero ticks snap to the destination.
An edge may set `segue` to `SNAP`, `LERP`, `FADE`, `COLLAPSE`, `CRUMBLE` or `MELT`.
The default is `FADE` for chains with Tiling or Knotwork sources and `LERP` otherwise.
`LERP`, `FADE` and `COLLAPSE` use the edge's easing. `FADE` and `COLLAPSE`
apply the envelope `|1 - 2p|` to the eased progress `p`. Only `LERP` uses the
path policy. `SNAP` switches immediately regardless of duration.

Timed `CRUMBLE` and `MELT` edges need at least five ticks. The optional polar
controls range from 0 to 1. `CRUMBLE` accepts `noise` and defaults to 0.65.
`MELT` accepts `viscosity` and defaults to 0.55. Timed segues other than
`SNAP` can set the boolean `freeze_outgoing`. It defaults to true for
`CRUMBLE` and `MELT` and false for other segues.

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
`source_documents` maps each current effect identity to its authoring document,
and `product_group` supplies the effect names in the shader workbench's
Source picker.
`scripts/shader_workbench.test.mjs` gates membership:
every document backing an effect appears in `source_documents`.

For control resolution, generated documents use the chain labels `camera`,
`lens`, `project`, `affine`, `warp1`/`warp2`, `sample`, `transfer`,
`colorize`, and `modulation` or `displacement` for the color-modulation stage.
The workbench resolves hand-authored labels by operator. Hand-authored documents
choose their own labels, such as `surface`, `cutout`, `displace`, and
`modulate1`.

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

`kaleidoscope_melt.shader.json` is the editable source for the `KaleidoscopeMelt`
effect. Its single preset combines a dodecahedral kaleidoscope lens, sphere-space
curl displacement, equirectangular square cells, and an analogous
generated palette.

`chromatic_lichen.shader.json` is the editable source for the
`ChromaticLichen` effect. It combines a glitch lens, post-lens curl
displacement, and a low-frequency gnomonic grid.

`curl_flow.shader.json` defines `CurlFlow`. Curl noise displaces the sphere
before a folded gnomonic projection. Two noise layers rotate the grid’s
hue and lift its lightness independently.

`mermaid_skin.shader.json` is the editable source for the `MermaidSkin`
effect. It combines a folded grid, maximum palette chroma, and sphere-space
curl displacement.

`grid_worms.shader.json` is the hand-authored source for `GridWorms`. It
combines an animated twist before camera rotation, a folded gnomonic lattice,
an analogous cup palette and a direct directional-sine hue shift.

`ash_cloud.shader.json` is the editable source for the `AshCloud` effect. Its
value cutout follows square cells displaced by sphere-space curl noise
and folded through a dodecahedral kaleidoscope, with random ripple bursts
whose displacement drives hue rotation.

`kaleidoscope_smooth.shader.json` describes the fixed stereographic dodecahedral-grid
pipeline used by `KaleidoscopeSmooth`. Its four presets differ only in source,
projection, warp, and color parameters.

`fishbowl.shader.json` is a standalone study. Import it into the shader
workbench to edit Fishbowl's 12:5 spherical Lissajous figure. Direct Lens
warps the wandering curve. **Weave** controls the shadows at alternating
over-and-under crossings. Fragment Coordinate repeats its arc-length
coordinate twice. The palette's **Repeats** control sets the number of
fire runs per half loop and **Black gap** sets the space between them.
Continuous phase motion moves the pattern along the full loop. The separate
Fishbowl effect retains its growing trail and age fade.

`example.shader.json` stays local as the CLI sample. Both studies have a
null `effect_id` and stay outside the promoted catalog.

Each promoted document maps its `effect_id` to the effect's `EFFECT_ID`.
The corresponding `effects/<ClassName>.h` uses the document name in PascalCase.
