# Crumble and Melt preset departures

**Status — PROPOSED.** Two automatic preset departures for composed column
shaders and replayable forward plots. The timing and storage below are
design targets. Firmware costs and frozen redraws still need qualification.

## What the viewer sees

Hold the last complete outgoing draw. Keep gravity fixed to the physical sphere
even when the preset has a tilted camera, spinning projection or moving palette.

- **Crumble.** A break travels from north to south. Each pixel waits in place,
  then falls along its meridian at the same constant angular speed as every
  other pixel. At zero noise the break is a clean latitude line. Increasing
  noise breaks it into individual grains. Noise changes only the release time.
- **Melt.** The image sags as a continuous sheet. Adjacent meridians form
  viscous streams. Features stretch along each stream and drain through the
  south cap. Higher viscosity delays the initial sag.

Keep the outgoing colors at full strength wherever they cover the display.
Leave black behind the falling material. Adopt the next preset on the clear
frame and fade it up. This sequence gives the last material a visible exit
and requires only one live preset.

## Authored controls and timing

Proposed entries in [the preset policy library](../../core/animation/preset_departure.h):

```cpp
Segue::Preset::Crumble{.frames = 42, .noise = 0.65f}
Segue::Preset::Melt{.frames = 42, .viscosity = 0.55f}
```

Both controls are finite and in [0, 1]. The examples give the proposed defaults.
The departing preset owns the policy. Keep the normal dwell bound and
zero-duration snap. Require at least five steps for a timed departure.
With four, D would be one and the only descent draw would be black.
Use linear progress and count integer steps. An arbitrary easing of
Crumble would change the speed of grains already in flight.

For duration F, reserve two hold steps and I = floor((F + 2) / 5)
incoming steps. The descent occupies D = F − 2 − I steps. At Phantasm's
nominal 16 frames per second the default takes 2.625 seconds. Use widened
integer arithmetic for the counts and floating-point division for progress
and gain. Reject invalid durations and nonfinite controls in both authoring
and compiled preset validation.

| One-based step | Default | Output |
|---|---|---|
| 1, 2 | 2 frames | The same frozen image, including both arm halves |
| 3 through 2 + D | 32 frames | Descent at t = (step − 2) / D, ending at exact black |
| 3 + D through F | 8 frames | Live target at gain (step − 2 − D) / I, ending at full gain |

## Timeline owns the first step

Install an exclusive segue **first** in [Timeline](../../core/animation/timeline.h).
First means first to run. Store it in one existing unpinned event slot.
Inserting at index zero would move pinned events. Keep all other events in
order. Use the elapsed count and serial in
[choreography](../../core/control/choreography.h). Replace the usual
`Animation::Progress` for this departure only. Snap, Lerp, Fade and Collapse
keep their normal paths.

### Arm and hold

1. Validate the policy, renderer, endpoints, dwell and available event slot
   before accepting the change. Use the existing unpinned `add_get` failure
   path on saturation. Restore the dwell and leave the source running.
   [PresetHost](../../core/control/preset_host.h) commits the target index
   when a request succeeds. Retain `from_index` and the source edge identity
   at admission. Keep rendering the outgoing state until adoption. A
   `preset_changed` hook must not replace that state at arm time.
2. **Pending.** Finish exactly one normal outgoing draw. If a callback
   requests the segue during a step, finish that pass, including compaction.
   Preserve its draw inputs before the renderer closes its interval.
   Skip the pending event in ordinary dispatch. Arm only when
   the renderer can leave a replayable frame at this boundary.
3. **Held.** After that draw the exclusive event owns the next call. Its
   first two steps redraw the frozen source. The arming draw belongs to
   the outgoing dwell. A preview armed before any draw must initialize the
   same source first, outside the F counted steps. A pause before step 1
   displays the held source at step 0 without consuming step 1.

### Dispatch and release

Use a distinct step result so the caller can perform cleanup **after**
leaving the non-reentrant step scope. The following is pseudocode.

```text
Timeline.step(canvas)
    enter the usual step scope
    if the exclusive event is ready and still owns this serial
        if not paused
            increment elapsed
        if elapsed == 2 + D
            clear the display clip to black
            return CLEAR_RENDERED
        draw the held source at max(0, elapsed − 2) / D
        return FRAME_RENDERED
    increment timeline time and run ordinary events
    return NORMAL

effect.draw_frame()
    open Canvas
    result = timeline.step(canvas)
    if result == CLEAR_RENDERED
        detach the event, release the source and adopt the target once
    if result != NORMAL
        return                       // Canvas still publishes
    perform normal effect work
    apply incoming gain if fading in
```

Dispatch before incrementing `global_timeline_t`, sampling ordinary pause
flags, collapsing orientation histories or decrementing delays. During the
hold and descent no ordinary event advances, retires, repeats, compacts or
fires a completion. Effects with pre-step work must bypass it while held.
Keep presentation and buffer exchange running. Do not replay missed
ordinary steps on release. During a user pause redraw the last **rendered**
step for the requested clip. Storing the next step would advance the image
once on pause. Advance by logical draw, never by arm parity or a jump in
the hardware frame counter.

**Clear and fade-in.** After rendering black, leave the transition active
with `adopted` set. Detach the event at idle before invoking target hooks.
Invalidate the outgoing interval and seed history from the first prepared
target endpoint as described below. The first unpaused target draw advances
elapsed to 3 + D.
Before shading, set gain from the table above. Apply it once to the finished
clip. Include these policies in the composed renderer's currently Fade-only
opacity path. At zero gain explicitly clear even if a terminal normally
keeps stale pixels. A user pause during fade-in holds the gain and count,
with ordinary target rendering and pause behavior. Suppress automatic
advancement through step F. Finish at gain one and count that draw as
the first target dwell frame, matching `cycle_frames()` accounting.

### Break temporal continuity without allocating again

For a composed renderer with temporal sampling, release the interval's
borrowed views before changing the source. Treat the next endpoint as
discontinuous on both adoption and cancellation. Suppress reads of the
outgoing endpoint during clock advancement, source morph selection and
view preparation. Seed both ends of the first target interval from that
same prepared target frame. Subsequent frames resume normal capture.

Keep storage initialization distinct from endpoint validity.
[`FrameHistory::capture`](../../core/render/pullback/composed_interval.h)
uses `initialized` to choose between allocating a palette with
[`clone_from`](../../core/color/baked_palette.h) and refilling the existing
table with `rebake_copy`. Leave that flag set once storage exists. Use a
one-draw discontinuity flag or equivalent control flow to ignore stale
history and refill it in place. Do not perform a fresh allocation on
every transition. A flat renderer needs only the held endpoint.

### Ownership and cancellation

- Keep a priority index valid across `move_into`, ordinary compaction and
  `discard_unpinned`. Revalidate the owner and serial before dispatch. Never
  keep the pointer returned by an unpinned add. A cancelled or stale event
  must neither draw nor consume a step of its replacement.
- On manual or synchronized selection, parameter write, restore or teardown,
  invalidate the old serial and held references before their storage changes.
  Remove the event at idle using its owner token. Respect pin checks.
  If invalidated in a callback, defer physical removal until safe. During
  `Timeline::clear`, clear the priority marker and references only. Clear
  hooks must leave the event count unchanged for the timeline's own destroy
  pass. Preserve the existing prohibition on clearing from inside a step.
- Before adoption, cancellation restores the outgoing preset identity unless
  an explicit selection supersedes it. After adoption keep the target.
  Restore full gain, reset temporal history and restart the appropriate
  dwell. Avoid routing either policy through the existing non-Lerp midpoint
  branch. No overlapping departure is admitted during hold or fade-in.

### Storage budget

Use one of the existing 64 slots only while needed. The event holds a
borrowed owner, serial and draw operation. Use `add_get` size and alignment
checks against `TimelineEvent::MAX_ANIM_SIZE` on each target. Account for
the priority index and any replay metadata. Keep event size and capacity
unchanged. Budget **zero extra persistent arena bytes for images or
simulation data**. Fit redraw scratch inside existing partitions. Prefer
inline control state. Report any necessary control allocation, lifetime and
per-effect headroom before enabling it. Do not reserve a frame or column
of pixels.

## Render the departure as a surface deformation

**Freeze the outgoing shader, then render it through the departure field.**
The field uses global coordinates. Each board owns only its output rectangle.
Segmentation restricts writes and determines which samples need shading.
It never restricts where a direction in the frozen shader may point.

```text
held outgoing shader + global departure step
            ↓
physical latitude mapping, independent of board ID
            ↓
select contributors to this board's display clip
            ↓
shade at original coordinates → blend at destination on the same Canvas
```

Use the same sphere-space model as the shader tool's
[surface displacement](../../core/render/pullback/surface.h) and
[authored lenses](../../core/render/pullback/authored_lens.h).
The departure surrounds the existing authored chain. In a destination-to-source
lookup it comes before the outgoing camera, surface, lenses and projection.
In a forward plot it moves a sample from its original **display** coordinates
to its destination. A lens inside the rotating preset would rotate gravity
with the artwork. Preserve all authored slots, their ordering and their
parameters. The temporary field belongs to the preset edge.

### Freeze the shader inputs

1. When arming, finish the outgoing draw normally. Preserve its complete
   [composed interval](../../core/render/pullback/composed_interval.h)
   before `ComposedIntervalCache::capture` closes it. Retain both endpoints
   and the clocks, poses, source resources and palette tables it references.
   The sampler borrows `previous` and `current`. Defer the usual capture
   that resets the interval and replaces the previous endpoint. On a flat
   surface hold the prepared endpoint. Reconstruct transient column objects
   per draw. Never retain pointers to stack frames or resettable scratch.
2. For every requested x, use its **original** column time in the held
   interval. Rebind [the composed column shader](../../core/render/pullback/composed_runtime.h)
   using `bind_column_shaders`. Both policies preserve longitude. A board
   can therefore shade a grain originating in the other hemisphere without
   touching a neighbor's memory. The two initial steps hold the image for
   one full revolution at nominal cadence. Preserve the original sampling
   surface, seeds, pose history and time inputs. Do not read a fresh
   `canvas.frame_number()` or advance a random stream for shading.
3. Extend the [column scan](../../core/render/scan/shader.h) at the existing
   `shade_column_time` / `shade_column` boundary. Reuse time preparation,
   arm selection, source trig tables, `sample_column` and conversion to
   linear pixels. Keep existing identity and `CollapseRows` paths unchanged.
   Melt supplies a source direction per output. Crumble supplies a destination
   and coverage per grain. One ordinary lens lookup returns one direction,
   so a noisy many-to-one field needs the forward form to keep every grain.
4. Clear only the usual display clip. Leave [Canvas](../../core/render/canvas.h)
   swapping, inactive-half preservation, temporal scheduling and segment
   flags unchanged. Never read from previous output. Use the same renderer
   for segmented, full-canvas and Workbench views. Absolute evaluation
   covers the hold and descent only. A seek into the live fade-in must also
   restore or advance the target to the requested logical frame.

This requires no extra image, column of source colors, particle list or coverage
plane. It avoids a third 243 KiB image at 288 × 144 and leaves both rotating
buffers entirely under normal Canvas ownership. The cost to qualify is
repeated shader evaluation, especially where many grains converge.

## Forward plots during the hold

Stopping the timeline freezes motion. A new Canvas still needs drawing.
The exclusive event invokes an effect's **draw-only** path with the
departure field installed. It never calls `Timeline::step` recursively.

| Existing source | How to redraw |
|---|---|
| Composed column shader | Evaluate the held interval at the original direction and column time. |
| Timeline sprite with a pure draw callback | Replay its last displayed envelope via [Sprite::step_paused](../../core/animation/sprites.h). |
| Retained mesh, points or geometric trail | Redraw from retained geometry, poses and material state. Skip simulation, emission, aging, palette updates and trail writes. |
| Accumulated framebuffer history | Require a demonstrated way to reconstruct the visible frame before admitting this policy. A paused generator alone cannot reproduce old pixels. |

[DreamBalls](../../effects/DreamBalls.h) illustrates why simply skipping the
normal event loop can blank an image. Sprites perform the draw inside that
loop. The proposed held traversal visits only replayable events that actually
drew the retained frame, in original order, excluding the segue itself.
Do not invoke delayed, newly scheduled or retired sprites. A never-started
Sprite's paused operation would draw frame one. The default
[IAnimation::step_paused](../../core/animation/animation.h) does nothing.
If the last visible contribution has already retired or a draw callback
mutates simulation state, the effect must provide a stable redraw boundary
or decline the departure. The live event array alone is insufficient.
A repeating sprite may have rewound to zero, and event compaction can
replace a slot with a newly scheduled sprite. Require a verified draw-only
hook or bounded control metadata that identifies the contributing draws
and their actual envelopes across compaction. If neither is available,
reject the edge before arming. Never infer replayability from the type.

[Comets](../../effects/Comets.h) separately records its trail and draws it.
Keep the drawn trail and palette interval stable and replay only the draw.
By contrast, [MeshFeedback](../../effects/MeshFeedback.h) accumulates older
plots in the image itself. Replaying the current mesh would lose that history.

### Apply the field to fragments before destination clipping

Keep geometry and material sampling at the frozen pose. For Crumble, key
release by the original integer display pixel after rasterization. Multiple
contributions to the same original pixel must travel together. Moving only
vertices would leave lines and faces connected. For Melt use the continuous
map and preserve coverage as it stretches. Retain original plot order for
source overlaps and deterministic ordering where displaced samples meet.

A source outside the board may flow into it. Widen source culling before
rasterization using the existing [source clip](../../core/render/scan/raster_support.h)
pattern for moving geometry, initially allowing the complete source domain.
Test the **destination** band after displacement. A final sink cannot restore
geometry culled upstream. Keep the physical output clip and board ownership
unchanged.

A forward scan that already emits a resolved pixel can use the same field
and blends as a column shader. For independent partially transparent taps,
blending and resampling can give different answers in opposite orders.
Compare with a reference that deforms the completed image. Admit the forward
path only when it reproduces the intended overlap and coverage, including
stretched fills and cross-band movement. No universal replay claim is made
for history filters or arbitrary drawing callbacks.

## Why Feedback handles cross-band reads differently

### Feedback today

[MeshFeedback](../../effects/MeshFeedback.h) builds its configuration through
`pipeline_config`. [Pixel Feedback](../../core/render/filter/pixel_feedback.h)
inherits `Is2DWithHistory`. In [the pipeline traits](../../core/render/filter/pipeline.h)
that sets both `crosses_segments` and `reads_outside_band`. The former
requests a full frame. The latter concerns stale clearing. Feedback also
declares `terminal_replaces`, which keeps stale pixels available for its own
ordered pass.

[Segment preparation](../../hardware/pov_segment_frame.h) skips clipping for
a full-frame effect. **Every board computes all latitudes and both longitude
halves locally.** No neighboring board supplies pixels. The split flush can
read the previous image, the older contents of the drawing buffer and, after
plots, current pixels across the temporal cut. Its held coverage preserves
the contribution beneath those plots. The warp cache stores displacements.
Neither that cache nor the previous-buffer pointer pins the original image
through multiple swaps.

The ordinary clipped path preserves the opposite longitude half **only inside
the board's latitude band**. A southern board cannot retrieve a northern
source row by reading its previous clip. Increasing a margin leaves the same
problem once a pixel falls farther than that margin.

### Can we evolve the canvas itself?

Melt can evolve the canvas with progressive softening. Freeze by stopping
new plots after one final, complete outgoing draw. Read the displayed
buffer through `Canvas::prev_data()`, write the next state into
`Canvas::data()`, publish and swap. Leave the buffer under scanout read-only.
An ordinary persistence copy followed by an in-place, south-to-north sweep
can also work for a strictly southbound field. It adds a full copy that
the two-buffer pull already avoids. Both approaches use the existing
framebuffers without a third image.

The seed and every later state must include both halves and all latitudes.
This alternative needs the same full-frame configuration as Feedback.
Ordinary clipped history is insufficient even for a one-row step. The first
row of the southern board needs the northern board's last row. A dynamic
switch would have to take effect before clip selection and clearing, with
the opposite-half preservation hook disabled during full-width writes.
Changing flags halfway through a draw cannot repair an incomplete seed.
Account for the cost of full-frame dwell rendering if the configuration is
static. Hold the seed for both initial steps. Pause repeats the current
image without resampling. Advance once per logical step, including catch-up.

**Melt can transport the evolving pixels.** Write the absolute map below as
F(t, u) = d(t) + s(t) × u, with s = 1 + 1.5d for this longitude. For each
destination v read the previous image at

```text
u_prev = d_prev + (v − d_now) × s_prev / s_now
```

Use the same flow field on every step. Use black outside the source, unit
gain and no hue shift. Applying the full displacement to the previous image
each step would count earlier motion again. This incremental map composes
exactly in continuous space. Repeated row interpolation diffuses fine detail.

A scalar check illustrates the tradeoff. Start with row 32 at unit intensity
and all other rows black, 144 rows spanning [0.02, 0.98], zero flow,
viscosity 0.55 and 32 steps. At step 16, direct linear sampling peaks at
0.891 across three rows above 0.01. Repeated linear sampling peaks at
0.274 with eleven rows above 0.01. Both peaks are at row 90. These are
floating-point model values before Pixel quantization. The softer result
could suit liquid motion but loses the sharp frozen details in this design.

**Crumble loses information at collisions.** Consider a red grain starting
at u = 0.40 with release 0.15 and a blue grain at 0.50 with release 0.35.
At t = 0.25 they share one destination. At t = 0.30 red has moved to 0.55
and blue is still at 0.50. A single composited pixel cannot preserve
both colors. Moving the mixture, leaving it behind or duplicating it all
change the requested motion. Traversal order prevents overwriting unread
inputs within a step but cannot undo a previous step's blend. Retaining
only output pixels would require a different collision rule or a separate
record of the hidden material.

### Recommendation

Share Feedback's rule that every board must locally produce every source
sample it may read. Keep Feedback's full-frame route for evolving history.
A bounded halo around a band cannot cover arbitrary repeated warps. Even
small displacements can propagate across the sphere over many frames.
Feedback also needs the drawing buffer's older pixels for column timing.
Borrowing that space would invalidate existing reads.

Both segues can regenerate the original color from the frozen shader at
any latitude. Keep the standard segmented path for both and leave Feedback
unchanged. This also avoids reserving unused framebuffer rows, which are
unavailable on a full-canvas target.

## Motion and compositing

Use [display geometry](../../core/math/display_geometry.h) for u = φ / π,
with north at 0 and south at 1. The nominal physical rows span 0.02 to 0.98.
Use the actual geometry for every build and runtime profile. Map back
without clamping. For Crumble discard a moving grain at position ≥ 1
**before** computing splat taps. Otherwise filter individual taps against
physical rows and the clip. A tap may still partially illuminate the last
LED even after its center has moved past that row. Never fold escaped
material onto a pole. For Melt return black for an inverse lookup outside
the source interval.

At t = 0 reproduce all original pixels, including ideal poles. For t > 0
the exact south pole is an absorbing sink for both effects. Keep its
output black and discard its original grain. Release all north pole
samples together at t = 0 along their original meridians. Preserve each
column's original time sample even when several columns share a direction.
The final descent step writes black explicitly.

### Baked noise and storage

Use the engine's [sphere noise](../../core/pattern/noise.h) and
[signed scalar cube](../../core/pattern/sphere_lut.h) for coherent motion.
The field supplies a fixed spatial pattern. Only the displacement changes
with time. Use the same recipe, layout version and bytes on every board and
in the simulator. Vary the pattern between preset edges by a seed-derived
longitude rotation, fixed throughout the departure.

`Pattern::SphereLutView` borrows its data. Its signed-byte layout contains
6 × 24 × 24 = 3,456 bytes. `SphereBakeCache` tracks the identity of a
caller-owned bake. [Modulation](../../core/render/pullback/modulation.h)
allocates such tables only for eligible resources. An arbitrary preset
cannot assume it owns a spare table.

Derive the edge seed with the engine's [32-bit FNV-1a](../../core/render/pullback/runtime_seeds.h)
over the stable outgoing and incoming preset IDs in that order, as UTF-8
with one NUL separator. Use unsigned seed modulo W for the column offset.
Use the same IDs for generated banks and previews. Do not seed from
runtime order, frame, board ID, memory addresses or the global RNG.

Reuse an immutable matching bake if available. Otherwise the proposed
Melt implementation generates one shared, read-only cube in flash with
`prepare_sphere_lut<Pattern::SphereNoise>` at build time. Start with a
fixed seed of 1337, scale 6, simplex basis, zero contrast, phase and speed.
Use the existing seam handling and quantization. Never overwrite a live
palette or modulation table, allocate a cube per effect, or rebake during
the departure. Keep only the rotation offset in control state. Verify
flash placement and absence of a RAM copy on device.

### Crumble

Use [scalar noise](../../core/math/scalar_noise.h)'s stateless `hash01`
with a stable preset-edge seed and global source index y × W + x.
Compute each position from absolute progress. The following constants
define the initial look and can be tuned against the preview.

```text
η        = 2 × hash01(y × W + x, seed) − 1
bound    = min(0.10, 0.35 × u, 0.35 × (1 − u))
release  = 0.60 × u + noise × bound × η
position = u + max(0, t − release)
```

Because |η| ≤ 1 and bound ≤ 0.35u, release lies in [0.25u, 0.95u].
The north pole starts first. Arrival at the sink is release + 1 − u,
at most 1 − 0.05u. Thus even the latest grain drains by t = 1 without
relying on the explicit clear. Noise may reorder nearby releases.
At zero noise the release front reaches the equator at t = 0.30, while
a grain from the ideal north pole has reached u = 0.30. The front outruns
the grains, so they remain visible. Once released, each travels π radians per descent
duration, 90 degrees per second at the default cadence. Keep the seed
constant across frames, segments, pause and preview seeks.

Skip noise entirely when its amplitude is zero. With b = noise × bound,
a grain is still stationary when t ≤ 0.60u − b. It has certainly drained
when t ≥ 0.60u + b + 1 − u. Both decisions can precede the hash.
A moving grain still needs its own release time even when every grain
in the row has started. Near a floating-point decision boundary, fall
back to the full formula.

The cube's four-tap interpolation correlates adjacent pixels. For a
clumpier breakup, compare a bounded mixture of the cube sampled at the
original physical direction and the independent grain hash. Use equal
weights for the first visual trial. Keep the pure hash as the independent
grain reference. Neither route changes the release bounds or speed.
There is no new authored control for the comparison.

### Restrict work to the destination band

The reference implementation tests all global source rows per
owned x. Compute the landing row and its two possible taps **before**
invoking the shader. Shade the grain once if either tap is visible on this
board. Discard out-of-band taps independently. At a boundary two boards may
evaluate the same grain, each writing only its own tap. Both use the same
global x, y, seed and time.

If the row tests matter in profiles, cull whole ranges before hashing.
For fixed t the clean landing map and its inverse are

```text
P(u) = max(u, 0.40 × u + t)
G(v) = min(v, (v − t) / 0.40)
```

Noise moves a landing by at most E = 0.10 × noise because max is
non-expansive. For destination rows [a, b), let L and R be the **unclamped**
normalized latitudes of rows a − 1 and b to cover the two-tap footprint.
Only source coordinates in [G(L − E), G(R + E)] can contribute. Intersect
with the source display interval, round outwards with one guard row for
floating-point error and still test actual taps. Compare with an unculled
walk before enabling this optimization.

Output ownership bounds the writes. It does not bound the number of source
evaluations by the output area. For example, halfway through a clean
descent all 144 source rows can land in the southern board's 72 rows.
At 144 columns that is 20,736 grain evaluations against 10,368 ordinary
pixels. Measure this phase separately. A board that consistently misses
the display window can diverge in phase from its neighbors. Reject edges
that break the existing segmented timing budget. Do not independently
drop descent steps or change quality on an overloaded board.

### Blend directly where grains land

Clear the active clip to black as usual. Walk original rows from south to
north. Render each grain once at its displaced coordinate, including
stationary grains at their original positions. A falling grain that overtakes
a stationary grain started farther north, so it draws on top. This single
ordering also resolves two moving grains deterministically.

Use [screen splat taps](../../core/render/filter/splat.h) at integral x and
fractional y. Only two vertical weights can be nonzero. Keep the engine's
quintic coverage rule, the physical sink test and the existing tap cutoff.
For stationary grains use exact integer y to retain the original color.
Apply [the plot pipeline](../../core/render/filter/pipeline.h)'s
`plot_in_bounds` blend after clip tests. The ordinary shader column writer
assigns a pixel, so simply calling it twice would discard partial coverage.

```text
for each owned x at its held column time
    for each candidate source y, south to north
        compute landing and visible taps
        skip if no tap contributes
        pixel = original displayed color from held shader at (x, y)
        for each visible tap
            destination = blend_alpha(tap.weight)(destination, pixel)
```

Use the shader's normal conversion to a displayed linear Pixel once,
including any authored alpha. Tap coverage then determines how much of
that pixel replaces the destination. A half-covered red grain over opaque
blue yields purple. A fully covering red grain occludes blue. On the next
step both colors can separate because the shader regenerates them.
Black is a valid source color. No color key, collision buffer or separate
stationary layer is required.

After the last grain exits, release the held interval, adopt the target on
black and use the normal `PRESET_OPACITY` gain for its incoming frames.
No simultaneous outgoing and incoming preset state is needed.

### Melt

Reuse the northward lookup direction of
[Feedback's melt warp](../../core/render/filter/feedback_style.h).
Evaluate the warp against the frozen source at absolute progress. Recursive
sampling would blur details and carry color past the intended endpoint.

Sample one equatorial ring of the baked cube. For global column x, take
θ′ from the engine trig table at (x + seed offset) modulo W. This gives
continuous variation around the longitude seam. Sample once per owned
column per draw, then reuse the same flow for every row of that meridian.
The offset moves only the flow pattern. Shade the image at its original θ.
The swing in drainage speed can leave the display empty before the clear
step. Check tail duration using the actual baked ring. If necessary tune
the flow range to avoid a prolonged black interval.

```text
n       = sample_sphere_lut(cube, (cos θ′, 0, sin θ′))
flow    = clamp(0.5 + 0.5 × n, 0, 1)²
d       = t ^ (1.25 + viscosity) × (1 + 2.65 × flow)
u_out   = d + (1 + 1.5 × d) × u_source
u_read  = (u_out − d) / (1 + 1.5 × d)
```

Compute the time power once per frame. Compute the inverse scale and offset
once per column. The displacement increases with depth while adjacent columns
drain at correlated rates. At t = 0 the mapping is identity. At t = 1
even the slowest stream has reached the sink. At each owned output row
evaluate the held shader directly at (θ, π × u_read). Pass the continuous
source latitude to the shader. The existing integer-row `sample_column`
lookup alone would quantize the stretch. Reuse the normal column callable
with the displaced sine and cosine or the equivalent unit direction.
This costs at most one shader sample per destination. At t = 0 use the
normal unwarped draw for exact parity.

## Integration and lifecycle

- Require a held shader or a verified draw-only forward path, plus
  incoming opacity support. Reject unsupported banks during generation
  or admission. Existing mesh carousel policies keep their own schedule.
  Compile out the path for banks that never select either departure.
- Keep `advance_runtime`, `update_spatial_frames`, `palette.step`,
  `advance_composed` and trail recording out of the held draw. Assert that
  referenced resources remain stable. Reject a source that advances or
  rebuilds shared resources as a side effect of drawing.
- Extend the [Workbench schema](../../scripts/shader_workbench.mjs),
  [preset generator](../../scripts/generate_composed_presets.mjs), WASM
  preview and Daydream edge editor together. Preserve existing defaults and
  digests for unchanged banks. A seek must reconstruct the same source,
  seed and integer phase. Leave generic easing disabled for these policies.

## Qualification before shipping

1. Render a moving diagnostic source encoding global x, y and column time.
   Compare both held halves bit-for-bit with a full reference frame, including
   the arm cut, seam and equator. Poison non-owned pixels before drawing.
   Stitch four- and eight-board outputs and compare every step against the
   same renderer without segmentation. Exercise either starting half,
   repeated halves, swaps, pauses, forced clears and cancellation before
   and after adoption.
2. Test constant speed, north-first release, both noise extremes, deterministic
   seeds, equal-color and mixed-color collisions, black coverage, fractional
   taps across a band edge and the final clear. Force η = ±1 at u = 0.10
   with maximum noise. Expect releases 0.025 and 0.095 and arrivals 0.925
   and 0.995. Check arrival before the forced clear. Test the sink on an
   exact pole row and partial coverage at a cropped last row. Verify Melt
   continuity at longitude wrap and on cube seams, monotone southward
   transport and a clean drain on ideal and cropped profiles.
3. Check exact event and dwell counts, single adoption, target opacity,
   restore and manual snap. Compare generated presets with native and WASM
   preview on sequential playback and seeks. Keep existing Feedback temporal
   and segmented tests unchanged as regression checks. Cover F = 0 (snap),
   F = 1 through 4 (reject), F = 5 (one visible descent step, one clear,
   one target step after the holds) and F = 42 (clear at 34, first gain
   1/8 at 35, full at 42). Pause before 1 and after 2, 33, 34 and 35.
   Compare sequential and sought frames in both descent and live fade-in.
4. Compare Crumble with and without range culling. Use an independent
   full-source projection as the reference. Include the crossing example,
   draw-order tests, near-zero tap weights and grains from the opposite band.
   Check Melt against direct shader samples at the inverse coordinates.
5. Verify priority dispatch with pinned animations, pending timers, active
   sprites, repeated events and orientation histories. Check that delays,
   ordinary frame counts and poses stay unchanged, that a paused segue still
   redraws and that release resumes without a double step. Test saturation,
   admission inside callbacks, clear, cancellation and immediate re-arm.
   Test a trail with no new records, a rewound sprite, a retired final draw
   and a reused event slot. Verify rejection where replay is unavailable.
   During clear assert unchanged event count inside the hook and no
   remaining priority entry after the timeline destroys its events.
6. Verify a stable seed across pause, seek and board boundaries. Check the
   cube seams, the zero-noise bypass and the two early decisions against
   the full release formula. Compare Melt's baked ring with procedural
   `value_noise_2d` on a circle. Compare Crumble with noise off, hash only
   and the mixed field. Record noise cost separately from coordinate tests,
   frozen shader evaluation and blending. A cube projection and four byte
   reads may cost more than a single integer hash. Use measured peak frame
   time and visual quality to select the shipping path.
7. Measure hold setup, peak live descent per segment, target adoption,
   fade-in and steady spills per affected preset on hardware. Count grain
   tests, shaded contributors and blended taps separately. Compare with
   ordinary clipped rendering at the same cadence. Record RAM1 code and
   variables, flash code and data, arena high-water marks and stack use.
   Confirm one slot, no increase in event size or count limits, and no image
   allocation. Test an effect with no unused persistent arena space.
   After normal history initialization, verify a constant persistent arena
   offset across repeated departures, cancellation on both sides of adoption
   and preview re-arming. Assert that the first target sweep contains no
   outgoing palette, geometry or modulation samples.
   Require existing timing and memory gates before enabling a bank.
