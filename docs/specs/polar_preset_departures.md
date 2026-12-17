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

## What changes in the engine

| Facility to reuse | Proposed change |
|---|---|
| Choreography and its single Progress event | Add two departure policies and calculate phase from the existing elapsed count. |
| Timeline | Allow only that event to step while the outgoing draw is frozen. |
| Composed interval and draw hooks | Delay capture through descent and invalidate history on release. |
| Shader column scans and plot pipeline | Add Crumble's landing calculation and Melt's fractional source latitude. |
| Sphere bake and seed utilities | Bind one immutable field and derive a stable rotation per preset edge. |
| Workbench and compiled preview | Carry the new policy through the existing preset and envelope paths. |

Keep Feedback, Canvas buffer ownership and board segmentation unchanged.

## Choose outgoing motion per departure

The visual policy determines how the image changes and when to adopt the
target. A separate choice determines whether the **outgoing scene** keeps
animating. Progress runs in both modes unless the user pauses playback.
The incoming scene always uses live rendering.

| Departure | Outgoing motion | Handoff |
|---|---|---|
| Snap or zero duration | No hold | Immediate |
| Lerp | Live | Existing parameter interpolation |
| Fade | Live | Existing eased midpoint |
| Collapse | Live by default, optionally frozen | Existing eased midpoint in either mode |
| Crumble and Melt | Frozen | Clear step after descent |

Add a trailing `bool freeze_outgoing = false` to `Segue::Preset::Collapse`
after `easing`. Existing two-argument initializers keep their meaning.
The following examples have identical duration, easing and height curves.

```cpp
Segue::Preset::Collapse{.frames = 32}
Segue::Preset::Collapse{.frames = 32, .freeze_outgoing = true}
```

With live Collapse, a spinning pattern keeps turning as it compresses.
With frozen Collapse, the pattern holds its angle while the height shrinks.
Both expand the moving target with no extra frames.

Resolve one `freezes_outgoing(departure)` query alongside `frames` and
`easing`. It returns true for timed Crumble, Melt and opted-in Collapse.
Use that answer for admission, retaining the arming draw and dispatch.
Resolve it per accepted edge, even when a bank mixes both Collapse modes.
Keep it independent of `swaps_at_midpoint`, `collapses` and the user's
`anims_paused` flag. Only Collapse needs an authored switch.

## Crumble and Melt controls and timing

Add both entries to [the preset policy library](../../core/animation/preset_departure.h).

```cpp
Segue::Preset::Crumble{.frames = 42, .noise = 0.65f}
Segue::Preset::Melt{.frames = 42, .viscosity = 0.55f}
```

Both controls are finite and in [0, 1]. The examples give the proposed defaults.
The departing preset owns the policy. Keep the normal dwell bound and
zero-duration snap. Require at least five steps for timed Crumble or Melt.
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

## Timeline dispatch follows outgoing motion

Keep [choreography](../../core/control/choreography.h) as the sole owner
of the transition. Add Crumble and Melt to `Segue::Preset::Departure`,
`frames`, `easing` and the existing compile-time departure checks. Both
use `math::ease_linear`. Share one calculation of hold, descent, clear
and incoming gain from policy duration and `transition.elapsed_frames`.

Reuse the existing [`Animation::Progress`](../../core/animation/params.h)
for **all F steps**, including fade-in. Keep the existing `add_get` call,
unpinned storage, `&anims_paused` event gate, `&transition.serial` owner
token and captured serial check. Extend `run_transition` at its existing
elapsed-count increment. Branch on Crumble and Melt before the current
non-Lerp midpoint logic. No new animation class, priority queue, stored
event index or second clock is needed.

**Live path.** Run the ordinary `timeline.step(canvas)`, effect updates,
drawing and history capture. A live edge never requests exclusive dispatch,
primes a held draw or requires replay support, even in a bank containing
frozen edges. Keep Snap, Lerp, Fade and default Collapse unchanged.

**Frozen path.** Only a ready, active, unadopted transition whose policy
freezes the source takes the exclusive path below. Stop selecting it
at adoption or cancellation. The timeline only needs the event owner
and knows nothing about the visual policy.

### Arm a frozen source

1. Use `apply_preset`, `departures_are_supported`, the existing
   `transition_admitted` hook where bound and the usual slot checks.
   Refusal leaves the source intact. On saturation restart dwell.
   [PresetHost](../../core/control/preset_host.h) commits the target index
   on acceptance. Take the policy from the departure already resolved
   for `change.from`. Retain only its kind and scalar control alongside
   the existing transition fields. Defer logging until adoption and keep
   `preset_changed` from replacing the outgoing resources at arm time.
2. Finish the normal arming draw and retain its inputs before closing the
   interval. This draw belongs to the outgoing dwell. In the composed
   renderer `step_choreography` follows `timeline.step`. The timeline's
   active-count snapshot defers events added from a callback. Preserve
   both orderings. Never interrupt ordinary event compaction.
3. When a request precedes the first ordinary step, keep Progress gated
   through the priming draw. Pass a stable pending flag via
   `Progress::Options::paused` for this step-only gate and clear it once
   the source is ready. Leave the existing user pause input alone.
   A preview primes the source at evaluation zero, outside the F steps.
   A pause before step 1 redraws that source without consuming step 1.

### Step a frozen source

The one scheduling extension is an **owner-only step** in
[Timeline](../../core/animation/timeline.h). Give the selected Progress
event first and exclusive dispatch during hold and descent. Leave it
in normal insertion order. Enter the existing non-reentrant step scope,
resolve the current owner and service its event through the existing
pause and step logic. Return before incrementing `global_timeline_t`,
collapsing orientation histories, decrementing other delays or walking
ordinary events. The existing per-event pause alone still runs that
bookkeeping and cannot freeze the displayed poses.

```text
on a draw with a ready, frozen outgoing scene
    open Canvas as usual
    step only the current Progress event, respecting its pause gate
    if dispatch fails, cancel safely and leave the held path
    if Collapse
        apply its existing height and midpoint rules as described below
    else if elapsed_frames == 2 + D
        clear the display clip and release borrowed source views
        finish_target(to) once, mark adopted, log and set gain zero
    otherwise
        draw the held source at max(0, elapsed_frames − 2) / D
    return from draw_frame so Canvas publishes exactly once
```

Keep progress accounting inside the existing callback. During exclusive
steps retain the elapsed count and, for Collapse, the eased progress
already computed by Progress. Draw **after** the step scope, including
when paused. A paused Progress has no redraw callback.
This also keeps adoption and any effect hooks outside timeline dispatch.
The caller already knows whether it requested the exclusive path, so the
ordinary `step(canvas)` API and its callers can remain unchanged.

Before the step, bypass any normal effect work that mutates the held
source. On pause redraw the same logical step for whichever clip is due.
Keep hardware presentation and buffer exchange running. Never advance
from arm parity or catch up suspended ordinary events on release.

### Frozen Collapse handoff

Use the same clamped eased progress p and final-step override as
`run_transition`. Share its midpoint test and `set_envelope` calculation.
On each unpaused draw apply height |1 − 2p| through `PRESET_HEIGHT` and
reuse `screen_rows()` and [`Scan::CollapseRows`](../../core/render/scan/shader.h)
over the held shader. Keep the existing column-shading restriction.
No polar mapping, noise, opacity hook or two-step hold is involved.

At the **first** p ≥ 0.5, release the borrowed views and adopt once
after dispatch. Rejoin the existing target preparation and draw path
after the timeline step. Render that same draw at the computed height.
Show black only at zero height. A five-step linear Collapse crosses
from p = 0.4 to p = 0.6 and shows the target at height 0.2 on step 3.
An extra black frame would change the authored curve.
Resume ordinary timeline dispatch on the following draw. Never step
Progress twice or refreeze if the easing curve recrosses the midpoint.

If the first crossing is also the last step, finish and retire Progress
on this draw using the timeline's existing completion and cleanup rules.
Restart dwell as usual. Keep Collapse's existing user-pause behavior in
both modes. While paused, display the current endpoint at full height,
preserving its progress and any held inputs. Resume at the next step.

### Crumble and Melt handoff

At the clear step the same Progress event still has I steps left.
Resume ordinary timeline dispatch on the next draw. Use
`run_transition` to apply the existing `set_envelope` and `PRESET_OPACITY`
path at the incoming gain. The first unpaused target step is 3 + D.
Extend the composed renderer's Fade guard to include these policies,
including the zero-gain case. Apply `Canvas::scale_display_clip` once,
after shading. A paused fade-in keeps the current gain and count.
Explicitly clear a stale-retaining terminal at zero gain.

Reuse the normal completion, event retirement and dwell restart at F,
without a second `finish_target`. The full-gain draw counts as the
first target dwell frame per `cycle_frames()`.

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

- Resolve the existing owner token in the live event prefix on each
  exclusive step. This costs at most 64 checks and survives `move_into`
  and compaction. Require one live, unpinned, zero-delay Progress event
  for that owner. Never retain the pointer returned by `add_get`.
- The owner address is reused across serials. Before re-arming, remove any
  stale owned event at idle with `discard_unpinned(&transition.serial)`,
  as in `start_document_transition`. Respect pin checks. Defer or refuse
  re-arming if removal is unsafe during a callback. A fresh addition
  during a step still uses normal deferred dispatch. Keep the callback's
  serial guard. On a missing, cancelled or ambiguous event, cancel the
  departure without stepping the rest of the timeline on that draw.
- Extend `end_transition` and the existing `begin_choreography` clear hook.
  Invalidate the held references and deactivate the transition before a
  manual selection, parameter edit, restore or teardown changes storage.
  Leave the event count untouched inside the clear hook. The timeline
  destroys its events afterwards. Never clear from inside a step.
- Share Fade's pre-adoption identity rule, including `displayed_preset_index()`.
  Before adoption restore `from_index` unless an explicit selection
  supersedes it. After adoption keep the target. Restore full opacity
  or height, break temporal continuity for a held source and restart
  dwell. Reject overlaps until the transition ends.

### Storage budget

Keep the existing Progress closure, one unpinned event and the current
`add_get` size and alignment checks. Derive the phase from the existing
transition record. Budget only inline control such as the pending flag,
history validity and edge seed. Keep event capacity and size unchanged.
Check `sizeof(Departure)` and preset table size on each target. A trailing
flag can increase aggregate padding even in a bank with no frozen edges.
Budget **zero extra persistent arena bytes for images or simulation data**.
Fit redraw scratch inside existing partitions. Account for any necessary
control allocation, lifetime and per-effect headroom before enabling it.
No frame, column of pixels or displacement table is reserved.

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

1. Preserve the arming draw's existing
   [composed interval](../../core/render/pullback/composed_interval.h).
   On timed surfaces call `ComposedIntervalCache::begin` and `bake`
   as usual and retain `state->interval`. Defer `capture`, which closes
   that interval and replaces the previous endpoint. Keep both borrowed
   endpoints, clocks, poses, source resources and palette tables stable.
   On flat surfaces reuse `draw_current_columns` with the prepared current
   endpoint and its existing `HeldFrameInterval` adapter for custom draws.
   A single endpoint would erase the timed sweep.
2. Reuse [the composed renderer](../../core/render/pullback/composed_runtime.h)'s
   `bind_column_shaders`, original `SamplingSurface<W>::time(c)` and
   prepared-frame lifetime. Reconstruct transient columns per draw. Keep
   the same sampling surface, seeds, pose history and time inputs. Do not
   retain pointers into stack or resettable scratch, read a fresh frame
   number for shading or advance a random stream. Both policies preserve
   longitude. A board can shade a grain from the opposite hemisphere
   without reading another board's memory.
3. Keep the normal unwarped draw at t = 0, including `draw_cached` where
   applicable. Reuse [column scan](../../core/render/scan/shader.h)'s
   `draw_columns` and `draw_column_times` for the descent. Keep the existing
   [clip walkers](../../core/render/scan/raster.h), arm selection and
   per-time preparation. Specialize only the prepared column's row work
   at `shade_column` using compile-time dispatch. Melt changes the sampled
   latitude. Crumble changes the destination and coverage. A single lens
   lookup cannot return several grains at the same destination.
4. Use normal [Canvas](../../core/render/canvas.h) clearing. Where stale
   pixels are retained, use `fill_display_clip(Pixel{})` before splatting
   or emitting black. Preserve swaps, inactive-half copying and segment
   flags. Never read previous output. Use the same row code in segmented,
   full-canvas and Workbench views. Absolute evaluation covers the hold
   and descent. Seeking into live fade-in also requires restoring or
   advancing the target to the requested frame.

This requires no extra image, column of source colors, particle list or coverage
plane. It avoids a third 243 KiB image at 288 × 144 and leaves both rotating
buffers entirely under normal Canvas ownership. The cost to qualify is
repeated shader evaluation, especially where many grains converge.

## Forward plots during the hold

Stopping the timeline freezes motion. A new Canvas still needs drawing.
After the exclusive step, reuse the composed renderer's `owns_draws()`
branch and `draw_composed(canvas, interval)` hook where available. See
[PlacedRingField](../../effects/PlacedRingField.h) for that interface.
The effect must be able to redraw without simulation, emission, aging,
palette updates or history writes. Leave event dispatch to the timeline.

- [Comets](../../effects/Comets.h) separates trail recording from drawing.
  Retain the drawn trail and palette interval and reuse its draw path.
- [DreamBalls](../../effects/DreamBalls.h) draws from timeline sprites.
  An effect that knows the exact live contributors and their draw order
  can reuse [Sprite::step_paused](../../core/animation/sprites.h) for
  pure callbacks with unchanged displayed envelopes. The default
  [IAnimation::step_paused](../../core/animation/animation.h) draws nothing.
  A delayed sprite can draw prematurely, a repeat can rewind, and a final
  visible sprite can retire before compaction. Iterating today's live
  events cannot reconstruct that image.
- [MeshFeedback](../../effects/MeshFeedback.h) needs accumulated history.
  Its current geometry alone cannot reproduce all visible pixels.

Require a demonstrated draw-only path at admission. Reuse existing retained
state and decline unsupported edges. No new timeline replay pass, recorded
plot stream or per-sprite history is part of this proposal.

### Apply the field to fragments before destination clipping

Keep geometry and material sampling at the frozen pose. For Crumble, key
release by the original integer display pixel after rasterization. Multiple
contributions to the same original pixel must travel together. Moving only
vertices would leave lines and faces connected. For Melt use the continuous
map and preserve coverage as it stretches. Retain original plot order for
source overlaps and deterministic ordering where displaced samples meet.

A source outside the board may flow into it. Reuse
[`Scan::source_clip`](../../core/render/scan/raster_support.h) where the
rasterizer supports it. Advertise a nonidentity transform through its
`world_transform_is_identity` check so it admits the full source domain.
Then apply displacement and test the **destination** band. Verify every
earlier cull on the chosen path. A final sink cannot recover discarded
geometry. Keep Canvas clipping and physical board ownership unchanged.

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
with north at 0 and south at 1. The nominal rows span 0.02 to 0.98. Use
[the existing mapping](../../core/math/pixel_mapping.h) for each profile.
Call `math::y_to_phi<H>(y)` for integer source rows and its float overload
for extrapolated guard rows. Use `math::phi_to_y<H>` for fractional
landings without clamping. For Crumble discard a moving grain at position
≥ 1 **before** computing taps. A cropped last LED may still receive part
of a grain whose center has passed that row. For Melt return black for
inverse lookups outside the source display interval.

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

At admission call [the existing seed helper](../../core/render/pullback/runtime_seeds.h)
`Pullback::instance_hash(fromId, toId)` with the stable UTF-8 preset IDs.
It implements 32-bit FNV-1a with a NUL separator. Use unsigned seed
modulo W for the column offset. Index the generated `PRESET_IDS` with
`change.from` and `change.to`. Pass the same IDs from editable previews.
Keep the result independent of runtime order, frame, board, memory
addresses and the global RNG.

First reuse a matching immutable bake. Otherwise generate one shared
read-only flash asset for banks that need it. Use `Pullback::init_effect_noise`
with `Pullback::EFFECT_NOISE_SEED` (1337), `Pattern::SphereNoise::prepare` and
`Pattern::BakedSphereField<Pattern::SphereNoise>::prepare` in the build
tool. The latter calls `prepare_sphere_lut`. Start with scale 6, simplex
basis and zero contrast, phase and speed. Use the existing quantization,
seam handling and `sample_sphere_lut` in all targets. This is at most one
new 3,456-byte data asset. Verify flash placement and absence of a RAM
copy. Never overwrite a live modulation table or rebake during playback.

### Crumble

Use [scalar noise](../../core/math/scalar_noise.h)'s stateless `math::hash01`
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

Compute [`Filter::Screen::splat_taps<W,H>`](../../core/render/filter/splat.h)
once per candidate at integer x and fractional y. Stationary grains use
exact integer y. Only two vertical weights can be nonzero. For t > 0
mask any tap landing on an actual south pole row, including folded
coverage. Keep ordinary cropped-edge coverage. Use physical flags, row
clip and `Filter::Screen::SPLAT_TAP_CUTOFF` to skip invisible grains
before shading. Pass the same taps to the existing empty
[`Pipeline<W,H>` terminal](../../core/render/filter/pipeline.h).

```text
for each owned x at its held column time
    for each candidate source y, south to north
        resolve landing, sink and splat taps
        skip if neither vertical tap can contribute here
        pixel = displayed Pixel from sample_column at original (x, y)
        terminal.plot_taps(canvas, taps, pixel, 1.0f, SPLAT_TAP_CUTOFF)
```

`plot_taps` performs final clip and cutoff checks and calls
`plot_in_bounds` with the weighted alpha. This is the same quintic splat
and `blend_alpha` path used by screen anti-aliasing. Applying a second
anti-alias stage would filter the grain twice. The normal shader row
writer assigns a pixel and would lose partial coverage.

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
evaluate the held shader directly at (θ, π × u_read). Reuse the
`shade_column` row loop and its `rows.contains(y)` black-fill path.
Supply a column-local row mapping using the existing `Rows` template.
`CollapseRows` assumes a common map for every longitude. Keep it intact.
For fractional latitude, compute one sine/cosine pair and share the
callable dispatch in `sample_column` by factoring out its final invocation
if necessary. Keep support for both paired trig inputs and unit vectors,
plus the normal Pixel or Color4 conversion. Avoid rounding to an integer
row or building a fresh height-sized trig table for every column.
This costs at most one shader sample per destination.

## Integration and lifecycle

- Require a replayable source only for edges that freeze. Crumble and
  Melt also require incoming opacity support. Frozen Collapse uses the
  same height hook as live Collapse. Reject unsupported combinations at
  generation or admission. Keep existing mesh carousel schedules.
- Use the existing compile-time departure scan with `freezes_outgoing`
  to omit held rendering for all-live banks. Gate polar row calculations
  separately with `has_departure` so frozen Collapse alone includes neither
  polar effect nor its noise data.
- Keep `advance_runtime`, `update_spatial_frames`, `palette.step`,
  `advance_composed` and trail recording out of the held draw. Assert that
  referenced resources remain stable. Reject a source that advances or
  rebuilds shared resources as a side effect of drawing.

### Authoring and preview

Extend [Workbench](../../scripts/shader_workbench.mjs)'s `SEGUE_KINDS`,
`presetSegue`, edge validation and `promotionDepartureDiagnostics`.
Teach [`departureLiteral`](../../scripts/generate_composed_presets.mjs)
to emit the typed control with duration. Expose that control in the
Daydream edge editor. Disable generic easing only for Crumble and Melt.

Show **Freeze outgoing** only on Collapse edges. Accept an optional
boolean `freeze_outgoing` there, defaulting to false. Emit the third
Collapse argument only when true. Keep existing easing, generated
literals and digests unchanged for legacy banks.

- **Compiled preview.** Keep [`startPresetTransition`](../../targets/wasm/engine_bindings.h)
  and `start_document_transition` on the firmware choreography path.
- **Editable chain.** Handle Crumble and Melt in `evaluateTransition`
  before generic easing and midpoint logic. Both Collapse modes keep
  the existing eased height calculation and `preview_height`. Pass the
  outgoing motion choice, edge IDs, policy, control and evaluation
  via Daydream's existing `createPresetTransport` and `writeChainParameters`
  [envelope binding](../../targets/wasm/workbench_bindings.h). In the
  [chain host](../../workbench/shader/chain_host.h), reuse `ChainShader`,
  `prepare_column` and the same C++ row code. Rebuild transient context
  from frozen inputs. Suppress `advance_clocks` and `capture_history`
  only while drawing a frozen source. Use the existing history reset
  on release. Keep the current `preview_opacity` path for fade-in.
- Use the existing transport for seeks. Restore or replay to the same
  arming draw before evaluating the requested step. Keep pixel mapping,
  baking and edge hashing in C++. No new preview scheduler is required.

## Qualification before shipping

Extend [preset tests](../../tests/test_presets.h), timeline tests,
[temporal sampling tests](../../tests/composed_effect/temporal_sampling.h),
the existing generator and Workbench tests and
[WASM transition parity](../../scripts/wasm_transition_parity.mjs).

First extend the [Knotwork Collapse test](../../tests/composed_effect/knotwork.h)
with a moving source. In a mixed bank compare live and frozen Collapse
at identical eased steps. Require matching height, adoption and duration,
with ordinary clocks advancing only in live mode before handoff. Include
an exact midpoint, a skipped midpoint, a one-step transition, pause,
cancellation and a live Fade immediately after a frozen edge. Verify that
legacy banks produce unchanged output and that all modes agree on seeks.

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
5. Verify exclusive dispatch with pinned animations, pending timers, active
   sprites, repeated events and orientation histories. Check that delays,
   ordinary frame counts and poses stay unchanged, that a paused segue still
   redraws and that release resumes without a double step. Test saturation,
   admission inside callbacks, clear, cancellation and immediate re-arm.
   Test a trail with no new records, a rewound sprite, a retired final draw
   and a reused event slot. Verify rejection where replay is unavailable.
   Force compaction and stale events with the same owner address. Check
   that a single Progress survives the clear frame, retires normally at F
   and never advances a replacement. During timeline clear assert unchanged
   event count in the hook and no owned event after destruction.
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
