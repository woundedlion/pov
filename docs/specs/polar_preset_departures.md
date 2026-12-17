# Crumble and Melt preset departures

**Status — PROPOSED.** Two automatic preset departures for composed column
shaders. The motion, timing and storage below are design targets. Firmware
costs and the capture path still need qualification.

## What the viewer sees

Freeze one complete outgoing image. Keep gravity fixed to the physical sphere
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

For duration F, reserve two capture steps and I = max(1, round(F / 5))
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

## Where cross-band pixels come from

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

Yes for Melt, with a measurable change in appearance. Freeze by stopping
new plots after one final, complete outgoing draw. Read the displayed
buffer through `Canvas::prev_data()`, write the next state into
`Canvas::data()`, publish and swap. Leave the buffer under scanout read-only.
An ordinary persistence copy followed by an in-place, south-to-north sweep
can also work for a strictly southbound field. It adds a full copy that
the two-buffer pull already avoids. Both approaches use the existing
framebuffers without a third image.

The seed and every later state must include both halves and all latitudes.
Use the same full-frame configuration as Feedback for a first prototype.
Ordinary clipped history is insufficient even for a one-row step. The first
row of the southern board needs the northern board's last row. A dynamic
switch would have to take effect before clip selection and clearing, with
the opposite-half preservation hook disabled during full-width writes.
Changing flags halfway through a draw cannot repair an incomplete seed.
Account for the cost of full-frame dwell rendering if the configuration is
static. Hold the seed for both capture steps. Pause repeats the current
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
could suit liquid motion. Compare it visually before selecting it for Melt.

**Crumble loses information at collisions.** Consider a red grain starting
at u = 0.40 with release 0.15 and a blue grain at 0.50 with release 0.35.
At t = 0.25 they share one destination. At t = 0.30 red has moved to 0.55
and blue is still at 0.50. A single blended purple pixel cannot recover
either color. Moving the mixture, leaving it behind or duplicating it all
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

Use held-column replay first for both departures. This preserves the source
without storing its pixels across frames. Longitude never changes, so each
output column can be resolved independently. If replay is too expensive,
generate the source once per board in the existing buffers as described
below. For Melt also compare the incremental route if progressive softening
is desirable. Keep exact Crumble as the deciding constraint for a shared path.
No change to Feedback or its terminal ordering is required.

## Optional cache in the two rotating buffers

At 288 × 144 a [linear RGB Pixel](../../core/color/pixel.h) occupies six bytes.
A frame is 248,832 bytes (243 KiB). The two existing
[framebuffers](../../core/engine/static_storage.cpp) total 486 KiB.
On the [default four-board target](../../targets/Phantasm/phantasm_target.h)
each board displays a fixed 72-row band and alternates 144-column halves.

| Physical storage on one board | All 288 columns of its 72 display rows | Other 72 rows |
|---|---|---|
| First buffer written during capture | Ordinary display and opposite-half retention | First 144 × 144 source half |
| Second buffer written during capture | Ordinary display and opposite-half retention | Complementary 144 × 144 source half |

Each half requires 20,736 pixels, exactly the space outside the band in
one buffer. There is **zero spare capacity** there for coverage or metadata.
Eight boards leave 108 rows per buffer outside each 36-row band. Skip the
owned band when packing, including when the free rows are discontiguous.

### Capture and publication

1. On the first capture step, prepare the outgoing frame normally. Hold its
   complete column-time interval before `ComposedIntervalCache::capture`
   closes it. Retain both endpoints, clocks, pose, source resources and
   palette tables that the interval references. On a flat surface hold the
   prepared endpoint. Advancing either endpoint between halves produces a
   seam. A shallow copy of parameters alone cannot preserve these resources.
2. Use the existing [column traversal](../../core/render/scan/shader.h) and
   [composed sampler](../../core/render/pullback/composed_runtime.h) with a
   destination for a full-height source column. Shade the half requested by
   the first display clip into the writable buffer's unused rows. Copy its
   visible band to the display clip. Keep the ordinary opposite-half
   preservation hook. Never change the live display clip to capture more rows.
3. After normal publication and buffer acquisition, compute the complementary
   half from the **same interval**, with the original column times, into
   the other writable buffer. Display whichever half the driver requests,
   even if scheduling repeats the first half. Track half ownership by
   physical buffer identity, independently of current/previous roles and
   arm parity. No write may target the buffer being scanned.
4. Once both halves are valid, close the held interval and retain the two
   source locations. On every draw resolve fresh views through the active
   [Canvas](../../core/render/canvas.h). Its raw pointers expire at destruction.
   The full band remains available for scanout, clip clearing and preservation.
   During descent read only the immutable source and write the active clip.
   Never feed deformed output back into either source half.

For a local half-column c and source row y, store the column contiguously at
logical pixel k = c × H + y. For an owned band [a, b), map k to physical
index k when k < a × W and k + (b − a) × W otherwise. Require even W and
W × (H − b + a) ≥ W × H / 2 in **each** buffer. Check actual dimensions
and band ownership. The mapping is independent of which half is lit.

Admit this layout only for a stable hardware band, clip-only clears,
no framebuffer persistence and no other writes outside that band. Keep
the existing full-width priming and display fences. A simulator clip alone
does not guarantee exclusive ownership. Store validity, band bounds and
buffer identities separately. If ownership changes, invalidate the mapping
before the next clear. Never sample a partially populated half.

### Reference and full-canvas route

For full-canvas, variable-clip, single-board or forced-clear operation, hold
the same interval for the descent and replay each requested source column
into a reusable H-pixel strip. Feed the identical resolver below. At H = 144
the strip costs 864 bytes. Require deterministic column shading and stable
referents for the entire hold. Replaying the original column time prevents a
moving source from leaking through. This is also the correctness reference
for the packed path. Reject unsupported effect configurations at admission.

Replay trades repeated shading for simpler storage. Measure it first. If
it meets the shipping peak budget on the segmented rig, prefer it there
too and omit the packing optimization. Otherwise compare the two capture
peaks with steady replay before enabling packed storage. A 144 × 144
capture shades twice the usual four-board clip and four times the eight-board
clip on each of two steps.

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

### Compositing without retaining two layers

There are two separate questions. One is how several source pixels share
a destination. The other is what appears through a hole.

**Resolve one column at a time.** Clear a scratch array for the destination
rows in the clip. Visit every source row for that longitude, including rows
owned by other boards. An unreleased pixel deposits its weight at its original
row. Split a moving pixel across its two adjacent destination rows using
linear weights 1 − f and f. Discard each out-of-clip tap independently.
A neighboring board computes its own share of a boundary crossing.

For each destination row accumulate weighted linear RGB S and total weight
w. Let B be the underlying color, black for this proposal. With weights
expressed in units of one pixel, write once per destination:

```text
coverage = min(1, w)
color    = w > 0 ? S / w : black
output   = (1 − coverage) × B + coverage × color
```

Two half-weight grains give their mean at full coverage. One half-weight
grain shows half its color over black. Two fully overlapping grains also
give their mean. This avoids both additive clipping and draw-order bias.
Stationary and falling pixels use the same sums. Black source pixels still
carry coverage. Never use an RGB value as a transparency key.

Use four 32-bit unsigned sums per row with integer weights q = round(256 × f)
and 256 − q. At H = 144 the worst channel sum is
144 × 256 × 65,535 = 2,415,882,240. Bound the rounded numerator at compile
time for other heights. Over black, round each sum divided by max(256, sum
of weights). A full column costs 2,304 bytes, or 1,152 bytes for 72 destination
rows. Replay plus a full column costs 3,168 bytes before alignment and other
live shader scratch. Reuse scoped arena scratch. No full-frame alpha, particle,
stationary-image or falling-image allocation is needed.

**Incoming preset.** In the specified sequence, the clear frame ends all
source reads. Release storage before adopting the target. Render the new
preset directly to the normal drawing buffer and apply its incoming
`PRESET_OPACITY` envelope once. No second image is retained.

If a later design reveals a live target through gaps, render it first into
the writable clip and take B directly from that pixel before replacing it.
Use `Pixel::lerp16` with resolved coverage. This requires the packed or
otherwise independent source to survive target adoption. Replay may still
depend on outgoing resources that adoption overwrites. Overlap therefore
requires separate admission and peak measurements. It is outside the
default timing contract.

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
even the slowest stream has reached the sink. Read the two bracketing frozen rows
using [linear Pixel interpolation](../../core/color/pixel.h) and treat missing
taps as black. Write directly to the clip. Melt needs no collision sums.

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
  display half is requested. A pause during capture must supply the missing
  half from the held interval without advancing the descent or overwriting
  a valid half. Manual and synchronized changes still snap. Parameter
  writes, restore, timeline clear and teardown invalidate the capture and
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
   the arm cut, seam and equator. Poison non-owned rows before capture.
   Stitch four- and eight-board outputs and compare every step against replay.
   Exercise either starting half, repeated halves, buffer swaps, a pause
   between captures, forced clears and cancellation before and after adoption.
2. Test constant speed, north-first release, both noise extremes, deterministic
   seeds, equal-color and mixed-color collisions, black coverage, fractional
   taps across a band edge and the final clear. Verify melt continuity at
   longitude wrap, monotone southward transport and a clean drain on ideal
   and cropped profiles. No hue drift or retained south ring.
3. Check exact event and dwell counts, single adoption, target opacity,
   restore and manual snap. Compare generated presets with native and WASM
   preview on sequential playback and seeks. Keep existing Feedback temporal
   and segmented tests unchanged as regression checks.
4. Compare incremental Melt with the impulse check above and a high-detail
   preset. Check the first cross-band read, pause without diffusion, and
   sequential replay from the seed on seek. Measure full-frame dwell and
   update costs if using Feedback's static configuration.
5. Measure each capture step separately, then peak live descent, target
   adoption, fade-in and steady spills per affected preset on hardware.
   Compare replay and packing with ordinary clipped rendering at the same
   cadence. Record RAM1 code and variables, flash code and data, arena
   high-water marks and stack use. Include the simultaneous shader scratch
   in replay. Require existing timing and memory gates before enabling a bank.
