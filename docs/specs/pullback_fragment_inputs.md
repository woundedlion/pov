# Fragment inputs for Pullback materials

**Status.** PROPOSED. Knotwork is the first implementation and acceptance case. Both its geometry and its material run in Pullback. PlacedRingField is the forward rendering compatibility case.

## Decision

Let a material in a Pullback pipeline read the attributes of the fragment it is shading. Give the material the same meaning for distance, progress, length and identity whether a procedural sample or a forward rasterizer supplied them. Keep the existing draw paths, fragment registers, field transfers, palette machinery and color compositor.

The first visible result is a color band traveling around a closed Knotwork strand. It crosses face boundaries, passes under another strand and emerges at the correct distance. The author can lock every loop to the same lap time or move every band at the same angular speed along the source geometry. The material makes that choice. The sampler knows nothing about colors, animation speed or band count.

| Producer | Where the material runs | First proof |
|---|---|---|
| Pullback → Pullback | A procedural source supplies one set of attributes per visible layer to the following material. | Knotwork on the existing spherical sampling path. |
| Forward → Pullback | A Plot or Scan shader supplies geometry attributes alongside the position passed to a Pullback material. | A forward edge fixture based on PlacedRingField using the same material. |

### Existing behavior

[Knotwork](../../effects/Knotwork.h) rotates a direction, samples the spherical weave and colorizes the result. [SphereKnotwork](../../core/pattern/sphere_knotwork.h) already finds the closest segment, local fraction, band, distance and crossing order. Its `PHASE` output starts over on each face-local ribbon. Its ID output identifies a loop but loses position. `strand_alpha_val` reduces each hit to a scalar before the [source](../../core/render/pullback/source.h) returns a `LayeredFieldSample`. A downstream scalar transfer cannot recover an independent length or ID from that value.

[PlacedRingField](../../effects/PlacedRingField.h) already uses `draw_composed` and `Plot::draw_edges_ahead` to shade forward geometry. Its callback calls `GridPipeline::shade(display, *frame)`, then applies `shade_weave` using the fragment. The hexagonal material stays fixed in display space while the weave moves. Today the callback can read the registers, while the stages of `GridPipeline` see only the position and prepared state. Preserve this behavior for its shipping preset.

## Material boundary

```text
Knotwork
  sphere → rotation → weave hits and visibility → strand material → layered field → palette

Forward fixture
  Plot edge → fragment and display direction → Pullback material with strand inputs
                                                 ↓
                                   field → palette → fragment color
```

Use the existing [Fragment contract](../../core/render/shading.h) at the forward boundary and the same attribute semantics inside Pullback. The common operation is a read-only material evaluation per hit. It takes the original field value, the requested geometry attributes and prepared controls at the sample time. It returns a unit field value for the existing color stages. Geometry owns visibility. The material may leave the field unchanged or replace it with a coordinate derived from the attributes.

Expose the operation as an optional input to the [transfer stage](../../core/render/pullback/stage.h). For the first release, place the attribute-consuming transfer immediately after its source. It is a distinct, author-selectable material operation even when the compiler evaluates both stages together. The same operation must work with either producer. A source that emits a baked traveling phase would fail this requirement.

### Register meanings and ownership

Follow the curve conventions in [the rasterizer documentation](../subsystems.md). Register meanings belong to each producer. Bind the following named inputs explicitly so a material cannot mistake a mesh face index or a stroke coverage for a strand ID.

| Material input | Meaning | Knotwork | Forward edge |
|---|---|---|---|
| Progress `t` | Fraction of a complete oriented loop, in `[0, 1)` | Whole-loop progress, equivalent to curve `v0` | Derive from oriented cumulative distance. Raw `v0` is edge-local. |
| Distance `s` | Source arc length from the loop origin in radians | Cumulative distance, equivalent to curve `v1` | Add the edge prefix to oriented `v1`. |
| Loop ID | Integer key stable while connectivity is unchanged | Closed-loop index from the strand walk | Resolve the edge index in `v2` through prepared connectivity. |
| Length `L` | Positive total source length of this loop in radians | Prepared lookup by loop ID | Same lookup on the forward geometry. |
| Coverage | Visibility weight of this layer | Existing coverage and underlay rules | Existing edge ownership, fades and Plot coverage. |

For a procedural hit expose the integer loop key as the auxiliary `v3` when materializing a `Fragment`. Use the same meaning on a private forward view after resolving the edge. Keep the raw `v2` index available to the forward callback. No consumer can assume that `v3` is initialized on an arbitrary Plot or Scan fragment.

The source identifies the loop separately from a topology class, a normalized palette ID and a particular visit to a crossing. A material may use the ID for a deterministic phase offset. It must also be able to read `t` and `L` independently. Never derive length by dividing distance by progress at the seam.

Leave [forward edge registers](../../core/render/plot/column_forward.h) intact for existing callbacks. Use a read-only view over the registers and prepared geometry, or equivalent local values for a procedural hit. A material reads only declared inputs. Keep `age` available to its producer and `path_length` for Pullback's accumulated coordinate path. Neither carries strand length. The forward callback remains responsible for writing `f.color`.

### Binding and evaluation

1. A source declares which attributes it can supply. An operation declares which it reads. Check compatibility at typed pipeline binding and at [interpreter](../../core/render/pullback/interpreter.h) compilation. Fail with the missing input and operator before drawing. A direction alone cannot satisfy a request for strand distance.
2. Bind the geometry lookup to the prepared source for the current frame or column. Borrow it for the duration of evaluation. Keep per-hit data local. A forward draw can pass the fragment and its prepared lookup alongside the ordinary direction and frame. Keep the position-only call valid. No renderer-wide mutable current fragment or extra raster pass is needed.
3. For the first operation, bind the adjacent source and material together. Evaluate the material while the hit still has its attributes, before the sampler merges hits with equal scalar values or packs the underlay. The typed and interpreted implementations must call the same material math. In the interpreter, bind the pair when compiling the chain and preserve the two authored stage identities, parameters and state. Use local evaluation so the existing field slot only carries the output.
4. Return the usual [layered field](../../core/render/pullback/contract.h). Preserve sphere direction, path length and visibility. Ordinary transfers keep their scalar contract. [Generated Palette](../../core/render/pullback/color_state.h) applies palette, brightness and opacity to each layer, then composites colors. Later color operations retain their existing ordering. Attribute access ends at the consuming transfer in this version.

Keep the existing scalar path for chains with no attribute consumer. Do not enlarge every `FieldSample`, copy full fragments into both layers, or change the interpreter's closed carrier list. Arbitrary attribute access after color compositing and user-defined register allocation are outside the first implementation.

## First case — Knotwork through Pullback

### Prepare closed strands

Extend the traversal in `build_strand_id_table`. Keep the existing face, outgoing edge, twin and band transitions, including twisted band swaps. Start each unvisited loop at its lowest global ribbon index and follow the existing directed walk. Record the loop index and cumulative distance at the entry of each ribbon. Preserve current strand and topology ID outputs.

Measure the final relaxed centerlines on the unit sphere. The walk's current `length` counts ribbons. The local curve parameter is a segment index plus a fraction, divided by segment count. Neither measures angular distance.

- Lift each tessellated vertex through its face frame and normalize it. Sum the shorter great-circle angles between consecutive unit vectors. Record cumulative segment lengths. Share tables across rotationally equivalent ribbons when their spherical geometry agrees.
- Use a common endpoint for both sides of a face join. Each join contributes once. Include the closing segment. A center ring is a closed loop of its own with the existing angular origin and orientation. Use the circumference of its projected small circle on the unit sphere.
- Store total length and its reciprocal per loop. A zero-length segment contributes zero. Reject a nonfinite or zero total before preparing a reciprocal. Keep the existing standalone rendering path available for geometry that does not request these attributes.
- Separate connectivity validity from metric validity. [StrandIdKey](../../core/pattern/sphere_knotwork.h) captures routing. A curve change or a change in the relaxation radius can change lengths without changing routing. Rebuild affected distances when the final centerlines or their mapping change. Palette, phase, speed and rigid rotation leave the metrics valid. Retain both live endpoint tables across cache misses.

### Evaluate a hit

Use `RIBBONS` as the source output in the reference chain. The strand transfer replaces its scalar while retaining coverage. Accept other strand outputs that identify a hit. Reject `CELL_GLOW` with this transfer because a lit cell interior has no unique strand. A miss with zero coverage skips the material. No synthetic ID is needed.

In both the sector grid and full scan, retain the winning segment and closest point. Use its position along the spherical segment to obtain distance from the segment start. A linear fraction in the projected face plane is only an approximation. Validate any cheaper conversion against the spherical reference.

```text
s = ribbon_prefix + segment_prefix + distance_on_segment
t = wrap(s / L)
```

Use one consistent orientation along the walk. A reversed piece contributes its length minus its local distance. At the closing point canonicalize `s = L` to zero. Keep local curve progress for the existing profile, bead, elevation and shadow calculations.

Determine crossing order and visibility with the existing weave rules. Run the material independently on each contributing hit before value-based merging. At a self-crossing the same ID and length can have two different distances. Keep those visits distinct. Retain the existing two-layer selection policy for many-way overlaps, including its visibility weights. Quantize the underlay value only after material evaluation. Never average wrapped progress across the seam or shade an averaged strand ID.

## First material — traveling palette coordinate

The proposed transfer is `field.transfer.strand-phase.v1`. It can drive an existing cyclic palette directly, or feed [Smooth Bands](../../core/render/pullback/material.h) to make a continuous highlight with a noncyclic palette. The reference chain uses the existing bell palette mapping.

```text
sphere.rotate.v2
→ sample.spherical-knotwork.v1
→ field.transfer.strand-phase.v1
→ colorize.generated-palette.v4
```

Set mapping frequency to one and disable phase oscillation in the reference example. For an optional Smooth Bands stage, start with one cycle. Extra repetitions multiply the visible band count. An integer number of cycles and matching colors at the wrap make the seam invisible.

| Control | Proposed meaning |
|---|---|
| Motion | Equal lap time or equal source speed. |
| Speed | Signed laps per second or signed source radians per second, selected by motion mode. Positive follows the walk. |
| Repeats | Positive integer cycles per loop, initially one. |
| Offset | Static phase in turns. An optional stable offset derived from loop ID can stagger strands. |

For each loop let `a` be accumulated travel in laps and `n` the repeat count. The following equations assume constant speed over `dt` seconds of simulation time.

```text
equal lap time       delta = speed * dt
equal source speed   delta = speed * dt / L
sampled travel       a = wrap(previous_travel + column_fraction * delta)
field value          u = wrap(n * (t - a) + offset)
```

Here `wrap(x) = x - floor(x)`. Advance motion once per simulation step. Sample the signed increment at the engine's sweep time, including across wrap and reverse motion. Keep [Knotwork geometry held across columns](../../core/render/pullback/composed_interval.h) while sampling the material phase at column time. The fixed draw uses the frame endpoint. Keep a bounded phase per loop when rates differ. Reuse the engine's temporal sampling and state ownership. A shared distance wrapped at one arbitrary loop length creates jumps on other loops.

Zero speed holds the last phase. Editing speed preserves accumulated phase. For unchanged routing preserve normalized travel when geometry changes and use the new lengths for subsequent increments. Initialize new loops deterministically on a topology change and follow the existing history and preset fade rules. Keep phase state instance-local and independent of cache eviction, draw count and clipping. A change of units starts a new motion mode at the current phase.

For example, loops of length 2 and 4 radians both advance a quarter lap in one second at 0.25 laps per second. At 0.5 radians per second they advance a quarter and an eighth of a lap. Doubling repeats adds another band while preserving the speed of each crest.

## Forward compatibility case

After Knotwork passes, exercise the same transfer on a small forward weave using PlacedRingField's draw path. Keep display direction for the stationary pattern and use source-space lengths for travel. Changing the placement must move the geometry through the pattern while a frozen band stays attached to its original point on the strand.

For each edge prepare a loop ID, direction, source length and prefix along the oriented loop. The forward walk supplies `v1 = v0 * edge_length`. Use `v1` on a forward edge and `edge_length - v1` on a reversed edge. The existing `weave_arc_lengths` measure individual edges. Trace continuation through crossings to form loops before summing them. Check that a reordering of edges changes no physical continuation.

The forward binding carries the borrowed attributes past projection and the display-space sample to the adjacent transfer. The sample supplies its normal field value. For a test that uses both inputs, evaluate `wrap(original_value + u)` before palette lookup. Holding the display direction fixed and varying the edge distance must change this coordinate. Holding the distance fixed and varying the display direction must retain the pattern contribution. Keep the existing fragment callback's start ownership and underpass alpha exactly once. The fixture must call the same prepared transfer as Knotwork. Computing a second chase in `shade_weave` would only test postprocessing.

## Delivery and verification

1. **Pin the boundary.** Add a test material that can select the incoming field, progress, normalized distance or an ID-derived offset. Exercise binding success and rejection in both execution paths. Preserve current [Knotwork](../../patterns/knotwork.shader.json) presets and output enum meanings. Existing documents must load without adding the transfer.
2. **Ship the first proof in Pullback.** Implement the geometry metrics and traveling transfer for Knotwork. Register the operator and its parameter units, defaults, ranges and transition rules in the catalog. Exercise a separate authored example through the compiled pipeline and [ShaderChain](../../workbench/shader/chain_host.h). Round-trip the document, clone, snapshot, restore and seek. Keep the existing fade behavior when presets switch topology.
3. **Prove reuse on forward geometry.** Run the forward fixture with the same operation and controls, then run the unchanged [PlacedRingField tests](../../tests/effects/placed_ring_field.h). Preserve the fixed hexagonal field, zero-opacity behavior, longitude wrap and coverage.
4. **Qualify the cost.** Measure the old chain, the attribute-capable build with the transfer absent, and the active chase. Report setup separately from live frame peaks and steady spills by affected preset. Include cache rebuild counts, stack and arena high-water marks, RAM1 code and variables, and FLASH code and data. Run the current native, WASM and firmware layout and budget checks. No per-pixel allocation, loop traversal or new dispatch cost on unrelated scalar chains. Report measured deltas before enabling a shipping preset.

### Acceptance tests

Extend the [spherical source fixtures](../../tests/shader_chain/spherical_sources.h) and [field operator tests](../../tests/shader_chain/field_ops.h). Use independently traced centerlines and fixed clocks so failures are reproducible.

| Case | Required observation |
|---|---|
| Loop continuity | Probe both sides of every face join, including the final seam. IDs and lengths agree. Progress agrees modulo one. Include mixed face sizes, twist swaps, nested returns and a center ring. |
| Distance accuracy | Compare total length and sampled distances with a double-precision spherical polyline reference. Target at most `1e-4` turns of circular progress error before packing. Compare fast grid and full scan on the same probes. |
| Crossing identity | Use two unequal loops and a self-crossing. Give both visits the same original scalar but different phases. Compare with independent palette lookups and the existing RGB-over result, including partial opacity. Allow the existing Q16 underlay rounding. |
| Motion | Check the two numerical examples, multiple bands, reverse direction, phase wrap, pause and live speed changes. Verify opposing arms sample the same time and a frame boundary introduces no jump. |
| Cache ownership | Change curve or thickness without rerouting. Distances follow the new geometry. Color-only edits reuse metrics. Alternating instances, retained endpoints and restored snapshots never borrow each other's lengths or phases. |
| Reuse | Feed equivalent oriented distances through the procedural and forward producers. The shared transfer gives the same coordinate before coverage. Reverse a stored edge and its binding together and repeat. |
| Compatibility | Compare compiled, interpreted and optimized paths at the same column times. Require bit-identical legacy output with the operation absent. Reject missing attributes during binding and preserve the last valid workbench program. |
