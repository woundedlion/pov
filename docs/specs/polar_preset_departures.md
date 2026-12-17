# Crumble and Melt preset departures

**Status — PROPOSED.** Two automatic preset departures for composed column
shaders. The motion, timing and storage below are design targets. Firmware
costs and frozen shader evaluation still need qualification.

## What the viewer sees

Hold the outgoing shader at one complete frame. Keep gravity fixed to the physical sphere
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
zero-duration snap. Require at least four steps for a timed departure.
Use linear timeline progress and count integer steps. An arbitrary easing
of Crumble would change the speed of grains already in flight.

For duration F, reserve two hold steps and I = max(1, round(F / 5))
incoming steps. The descent occupies D = F − 2 − I steps. At Phantasm's
nominal 16 frames per second the default takes 2.625 seconds.

| One-based step | Default | Output |
|---|---|---|
| 1, 2 | 2 frames | The same frozen image, including both arm halves |
| 3 through 2 + D | 32 frames | Descent at t = (step − 2) / D, ending at exact black |
| 3 + D through F | 8 frames | Live target at gain (step − 2 − D) / I, ending at full gain |

Arming schedules the event. The first counted step defines the outgoing
frame to freeze. Use [choreography](../../core/control/choreography.h)'s
existing admission, serial, pause gate and completion accounting. Give these
policies an explicit phase branch. The existing non-Lerp midpoint swap would
adopt the target while the source is still draining.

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

1. On step one, prepare the outgoing frame normally. Preserve the complete
   [composed interval](../../core/render/pullback/composed_interval.h)
   before `ComposedIntervalCache::capture` closes it. Retain both endpoints
   and the clocks, poses, source resources and palette tables it references.
   On a flat surface hold the prepared endpoint. A parameter copy alone
   cannot reproduce an animated, column-sampled frame.
2. For every requested x, use its **original** column time in the held
   interval. Rebind [the composed column shader](../../core/render/pullback/composed_runtime.h)
   using `bind_column_shaders`. Both policies preserve longitude. A board
   can therefore shade a grain originating in the other hemisphere without
   touching a neighbor's memory. The two initial steps hold the image for one full revolution.
   No half-frame capture or buffer ownership changes are involved.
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
   for segmented, full-canvas and Workbench views. A seek directly evaluates
   the requested step from the held state.

This requires no extra image, column of source colors, particle list or coverage
plane. It avoids a third 243 KiB image at 288 × 144 and leaves both rotating
buffers entirely under normal Canvas ownership. The cost to qualify is
repeated shader evaluation, especially where many grains converge.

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
Map the displaced angle back with the same geometry. Rows outside the
illuminated interval contribute black. Absorb material at the physical
south pole without reflection, wrap or accumulation on the last LED.
In the ideal mapping treat a pole as one location, with a shared release
at the north pole. Force the final descent step to exact black.

### Crumble

Use [scalar noise](../../core/math/scalar_noise.h)'s stateless `hash01`
with a stable preset-edge seed and global source index y × W + x.
Compute each position from absolute progress. The following constants
define the initial look and can be tuned against the preview.

```text
η        = 2 × hash01(y × W + x, seed) − 1
bound    = min(0.10, 0.55 × u, 0.35 × (1 − u))
release  = 0.60 × u + noise × bound × η
position = u + max(0, t − release)
```

The release time is bounded between 0.05u and 0.60u + 0.35(1 − u) ≤ u.
The north pole starts first and every grain reaches the sink by t = 1.
At zero noise the release front reaches the equator at t = 0.30, while
the northernmost grain has reached u = 0.30. The front outruns the grains,
so they remain visible. Once released, each travels π radians per descent
duration, 90 degrees per second at the default cadence. Keep the seed
constant across frames, segments, pause and preview seeks.

### Restrict work to the destination band

The first implementation can cheaply test all global source rows per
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
pixels. Measure this phase separately.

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

Build a smooth periodic flow field from `value_noise_2d` sampled around a
circle at longitude θ. Use the engine trig table. For a starting profile,
blend two scales with the same fixed edge seed and a separate stream for
the second octave. The formula below specifies a family of vertical affine
maps, one per longitude. The inverse has a positive denominator everywhere.

```text
n(r, s) = value_noise_2d(r × cos θ, r × sin θ, s)
flow    = (0.75 × n(4, seed) + 0.25 × n(11, seed + 1))²
d       = t ^ (1.25 + viscosity) × (1 + 2.65 × flow)
u_out   = d + (1 + 1.5 × d) × u_source
u_read  = (u_out − d) / (1 + 1.5 × d)
```

Compute the time power once per frame. Compute the inverse scale and offset
once per column. The displacement increases with depth while adjacent columns
drain at correlated rates. At t = 0 the mapping is identity. At t = 1
even the slowest stream has reached the sink. At each owned output row, evaluate the
held shader directly at the direction (θ, π × u_read). Skip to black
outside the visible source interval. This is a continuous lens lookup.
It costs at most one shader sample per destination and requires no
intermediate image. At t = 0 use the normal unwarped draw for exact parity.

## Integration and lifecycle

- Start with composed effects that use the shared column shader. Require a
  declared frozen-column capability and an incoming opacity hook. Keep
  custom draws, history-driven effects and mesh carousel policies unchanged.
  Compile out the path for banks that never select either departure.
- Keep the timeline running for departure steps. Hold all mutable inputs
  reachable from the frozen sampler until its final use. Do not allow an
  intervening clock, palette update, scratch reset or source-store rebuild
  to change a retained reference. Reinitialize temporal history on adoption
  so the first target interval cannot interpolate from the outgoing pose.
- Pausing holds the exact phase and source. Continue serving whichever
  display half is requested. Use the held interval without advancing the descent.
  Manual and synchronized changes still snap. Parameter
  writes, restore, timeline clear and teardown invalidate the hold and
  pending serial. Before adoption restore the outgoing identity on cancel,
  unless an explicit new selection supersedes it. Restore full opacity.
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
   taps across a band edge and the final clear. Verify melt continuity at
   longitude wrap, monotone southward transport and a clean drain on ideal
   and cropped profiles. No hue drift or retained south ring.
3. Check exact event and dwell counts, single adoption, target opacity,
   restore and manual snap. Compare generated presets with native and WASM
   preview on sequential playback and seeks. Keep existing Feedback temporal
   and segmented tests unchanged as regression checks.
4. Compare Crumble with and without range culling. Use an independent
   full-source projection as the reference. Include the crossing example,
   draw-order tests, near-zero tap weights and grains from the opposite band.
   Check Melt against direct shader samples at the inverse coordinates.
5. Measure hold setup, peak live descent per segment, target adoption,
   fade-in and steady spills per affected preset on hardware. Count grain
   tests, shaded contributors and blended taps separately. Compare with
   ordinary clipped rendering at the same cadence. Record RAM1 code and
   variables, flash code and data, arena high-water marks and stack use.
   Require existing timing and memory gates before enabling a bank.
