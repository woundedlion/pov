# Crumble and Melt preset departures

**Status — IMPLEMENTED FOR COLUMN SHADERS.** The composed renderer and
editable Shader Workbench share the polar row mapping. Crumble uses the
full source walk with equal parts grain hash and sphere noise. Melt uses a seeded,
continuous edge with a two-dimensional deformation.

Forward plot displacement and hardware qualification remain open. The
renderer rejects polar policies on custom draw paths and requires an
explicit redraw capability for frozen custom draws. Existing show banks
retain their authored policies.

## What the viewer sees

By default, both polar departures hold the last complete outgoing draw.
Turn off **Freeze** to keep the artwork moving as it falls or
melts. Gravity stays fixed to the physical sphere even with a tilted
camera, spinning projection or moving palette.

- **Crumble.** A break travels from north to south. Each pixel waits in place,
  then accelerates along its meridian. Noise scatters the release times.
  The next image falls in from above as grains that settle individually.
- **Melt.** The image flows in broad lobes. The material spreads at
  the tips and pulls inward at the necks. Higher viscosity delays the
  initial sag, suppresses small ripples and keeps more of the sheet together.

Keep the outgoing colors at full strength wherever they cover the display.
Leave black behind the falling material. Adopt the next preset on the clear
frame. Its colors enter at full strength in the same motif, as grains or
stretched streams. Both falls accelerate from rest on the linear clock.

## What changes in the engine

| Facility to reuse | Proposed change |
|---|---|
| Choreography and its single Progress event | Add two departure policies and calculate phase from the existing elapsed count. |
| Timeline | Step only Progress when the outgoing scene is frozen. |
| Composed interval and draw hooks | Reuse the current or held interval according to the policy. |
| Shader column scans and plot pipeline | Add Crumble's landing calculation and Melt's source direction. |
| Sphere bake and seed utilities | Bind one immutable field and derive a stable rotation per preset edge. |
| Workbench and compiled preview | Carry the new policy through the existing preset and envelope paths. |

Keep Feedback, Canvas buffer ownership and board segmentation unchanged.

## Choose outgoing motion per departure

Every timed departure accepts the same optional boolean,
`freeze_outgoing`. It controls ordinary animation clocks and simulation.
The segue still advances unless the user pauses playback. Switching the
flag preserves the visual transformation, duration, easing and handoff.
The target runs live after adoption.

| Timed policy | Default `freeze_outgoing` | What continues when frozen | Handoff |
|---|---|---|---|
| Lerp | `false` | Parameter interpolation, including authored morphs | Final step |
| Fade | `false` | Brightness envelope | First eased progress ≥ 0.5 |
| Collapse | `false` | Height envelope | First eased progress ≥ 0.5 |
| Crumble | `true` | Grain release and fall | Clear step |
| Melt | `true` | Flow and stretching | Clear step |

Append `bool freeze_outgoing` with the indicated default to each timed
[policy](../../core/animation/preset_departure.h), after its existing
fields. Keep two-argument initializers valid. Snap has no such field.
Zero duration always snaps, regardless of the flag.

```cpp
Segue::Preset::Lerp{.frames = 32, .freeze_outgoing = true}
Segue::Preset::Fade{.frames = 32, .freeze_outgoing = true}
Segue::Preset::Collapse{.frames = 32, .freeze_outgoing = true}
Segue::Preset::Crumble{.frames = 42, .noise = 0.65f, .freeze_outgoing = false}
Segue::Preset::Melt{.frames = 42, .viscosity = 0.55f, .freeze_outgoing = false}
```

Resolve `freezes_outgoing(departure)` alongside `frames` and `easing`.
Return false for Snap or zero duration. Otherwise read the policy's
resolved field, honoring explicit false as well as true. Resolve once
per accepted edge and keep the bit in the existing transition record.
Keep it independent of midpoint timing, the visual effect and the
user's `anims_paused` flag.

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
Count integer steps and default to linear easing. Apply the selected curve
separately to exit and entry. Ease in-out sine changes grain
speed during flight while keeping the clear frame and both holds fixed.

For duration F, reserve two unwarped steps and I = floor((F - 2) / 2)
incoming steps. The descent occupies D = F − 2 − I steps. At Phantasm's
nominal 16 frames per second the default takes 2.625 seconds. Use widened
integer arithmetic for the counts and floating-point division for both
clocks. Reject invalid durations and nonfinite controls in both authoring
and compiled preset validation.

| One-based step | Default | Output |
|---|---|---|
| 1, 2 | 2 frames | Undisplaced source, frozen or advancing according to the flag |
| 3 through 2 + D | 20 frames | Descent at t = ease((step − 2) / D), ending at exact black |
| 3 + D through F | 20 frames | Target falling at t = ease((step − 2 − D) / I), ending in place |

## Timeline dispatch follows outgoing motion

Keep [choreography](../../core/control/choreography.h) as the sole owner
of the transition. Add Crumble and Melt to `Segue::Preset::Departure`,
`frames`, `easing` and the existing compile-time departure checks. Both
default to `math::ease_linear`. Derive the initial steps, descent, clear and
incoming motion from policy duration and `transition.elapsed_frames`.

Reuse the existing [`Animation::Progress`](../../core/animation/params.h)
for **all F steps**, including entry. Keep the existing `add_get` call,
unpinned storage, `&anims_paused` event gate, `&transition.serial` owner
token and captured serial check. Extend `run_transition` at its existing
elapsed-count increment. Branch on Crumble and Melt before the current
non-Lerp midpoint logic. No new animation class, priority queue, stored
event index or second clock is needed.

**Live path.** Run ordinary `timeline.step(canvas)` and effect updates.
Use the current draw's inputs and normal history capture. A live edge
requires no exclusive dispatch or frozen redraw support, even in a mixed
bank. Keep Snap and the default Lerp, Fade and Collapse unchanged.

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
   for `change.from`. Keep the resolved flag and required visual control.
   Preserve Lerp's normal arming hooks and logging. For a later preset
   swap defer logging until adoption. Keep `preset_changed` from replacing
   outgoing resources at arm time.
2. Finish the normal arming draw and keep its interval open. A frozen
   Lerp needs it until the first blend step. Other frozen policies need
   it until handoff. This draw belongs to the outgoing dwell. In the
   composed renderer `step_choreography` follows `timeline.step`. The timeline's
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
event first and exclusive dispatch until handoff. Leave it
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
    if Lerp
        draw interpolated parameters at fixed simulation time
    else if Fade or Collapse
        apply the existing envelope and midpoint rules below
    else if elapsed_frames == 2 + D
        clear the display clip and release borrowed source views
        finish_target(to) once, mark adopted, log and set gain zero
    otherwise
        draw the held source at max(0, elapsed_frames − 2) / D
    return from draw_frame so Canvas publishes exactly once
```

Keep progress accounting inside the existing callback. During exclusive
steps retain the elapsed count and the eased value from Progress. Apply
the policy and draw **after** the step scope. On pause redraw without
reapplying a blend or crossing a handoff. A paused Progress has no redraw
callback. Keep adoption and effect hooks outside exclusive dispatch.
The caller already knows whether it requested the exclusive path, so the
ordinary `step(canvas)` API and its callers can remain unchanged.

Before the step, bypass any normal effect work that mutates the held
source. On pause redraw the same logical step for whichever clip is due.
Keep hardware presentation and buffer exchange running. Never advance
from arm parity or catch up suspended ordinary events on release.

### Frozen Lerp

Freeze ordinary motion through step F. A rotating shape holds its angle
while its authored size, color or shape can still interpolate. Keep
`TRANSITION_ARMED` and run the existing `BLEND_PARAMS` or `blend_params`
path once per unpaused step. Keep eased and linear progress available
for [source morphs](../../core/render/pullback/composed_runtime.h).
Allow [palette blending](../../core/render/pullback/composed_palette.h)
and parameter-dependent preparation while suppressing autonomous palette
cycling, simulation, camera walks and other clock advances.

Prepare a new frame at the fixed clock values for each blend step.
On timed surfaces, retain each draw's interval until the next unpaused
step. Capture it before mutating parameters so the previous and current
blend endpoints remain available for column timing. A paused redraw
reuses the open interval. On step F apply the final blend, call
`finish_target` once, draw the target at full progress and finish normal
capture. Resume ordinary dispatch on the next draw. Preserve Lerp's
existing preset identity and cancellation rules throughout.

### Frozen Fade and Collapse

Share `run_transition`'s clamped eased progress p, final-step override,
midpoint test and `set_envelope` calculation. Apply |1 − 2p| to the
held draw using Fade's `PRESET_OPACITY` or Collapse's `PRESET_HEIGHT`.
For Fade scale the freshly redrawn clip once. For Collapse keep the
column-shading restriction and reuse `screen_rows()` and
[`Scan::CollapseRows`](../../core/render/scan/shader.h).

At the first p ≥ 0.5 release the borrowed views, adopt once after
dispatch and draw the live target at the computed envelope. Show black
only at zero. A five-step linear Fade or Collapse shows the target at
20% opacity or height on step 3. Resume ordinary dispatch on the next
draw. Never refreeze if the easing curve recrosses the midpoint. Preserve
both policies' existing user-pause behavior in either mode. Display the
current endpoint at full opacity or height without advancing progress.

For any frozen policy that reaches F during exclusive dispatch, finish
and retire Progress using the existing completion and cleanup rules on
that draw. This covers Lerp and a late midpoint crossing. Restart dwell
as usual.

### Crumble and Melt handoff

Both modes use the same two unwarped steps, release times, displacement
and clear step. With live motion, evaluate the current source at the
original coordinates each draw. A grain can change color in flight
while its trajectory remains fixed. Melt stretches the moving image.
Keep the edge seed and flow fixed. No grain stores its release color.

On step 2 + D, finish the selected timeline dispatch once, clear the
display clip, release outgoing views and adopt once at zero gain.
For live motion, perform this after the normal step and skip target
advancement on the clear draw. For frozen motion, use the exclusive
path above.

At the clear step the same Progress event still has I steps left.
Resume ordinary timeline dispatch on the next draw. At step 3 + D
restore full gain and use the same mapper with the incoming flag and
the target's live column times. A pause holds both clocks. At F use the
ordinary unwarped shader to guarantee an exact endpoint.

Reuse the normal completion, event retirement and dwell restart at F,
without a second `finish_target`. The final draw counts as the
first target dwell frame per `cycle_frames()`.

### Break temporal continuity without allocating again

For a held image or a polar clear, release borrowed views before
changing the source. Treat the next endpoint as discontinuous on
adoption or cancellation. Preserve normal continuous Lerp history
and the existing live Fade and Collapse paths.

On a discontinuity suppress reads of the outgoing endpoint during clock
advancement, source morph selection and view preparation. Seed both ends
of the first target interval from the same prepared target frame. Resume
normal capture on subsequent frames.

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
- For midpoint and polar swaps share Fade's pre-adoption identity rule,
  including `displayed_preset_index()`.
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

**Render the held or live outgoing shader through the same departure field.**
The field uses global coordinates. Each board owns only its output rectangle.
Segmentation restricts writes and determines which samples need shading.
It never restricts where a direction in the shader may point.

```text
held or current outgoing shader + global departure step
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

### Select the shader inputs

For live Crumble and Melt, prepare and capture each outgoing interval
normally. For frozen Crumble, Melt, Fade and Collapse, reuse the arming
interval as described in steps 1 and 2. Both polar modes share the
column operations in steps 3 and 4.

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
   number for shading or advance a random stream. Crumble preserves
   longitude. Melt uses the destination time even for a bent ray. A board can shade a grain from the opposite hemisphere
   without reading another board's memory.
3. Keep the normal unwarped draw at t = 0, including `draw_cached` where
   applicable. Reuse [column scan](../../core/render/scan/shader.h)'s
   `draw_columns` and `draw_column_times` for the descent. Keep the existing
   [clip walkers](../../core/render/scan/raster.h), arm selection and
   per-time preparation. Specialize only the prepared column's row work
   at `shade_column` using compile-time dispatch. Melt changes both angles
   of the sampled direction. Crumble changes the destination and coverage. A single lens
   lookup cannot return several grains at the same destination.
4. Use normal [Canvas](../../core/render/canvas.h) clearing. Where stale
   pixels are retained, use `fill_display_clip(Pixel{})` before splatting
   or emitting black. Preserve swaps, inactive-half copying and segment
   flags. Never read previous output. Use the same row code in segmented,
   full-canvas and Workbench views. The field uses absolute progress.
   Seeking a live source or target also requires restoring or advancing
   its state to the requested frame.

This requires no extra image, column of source colors, particle list or coverage
plane. It avoids a third 243 KiB image at 288 × 144 and leaves both rotating
buffers entirely under normal Canvas ownership. The cost to qualify is
repeated shader evaluation, especially where many grains converge.

## Forward plots

Live polar departures use the ordinary plot stream with displacement
before destination clipping. Frozen Fade, Collapse and polar departures
require a stable redraw of the outgoing scene. Frozen Lerp requires a
draw that reflects changing parameters while simulation stays fixed.
Preserve each policy's existing renderer restrictions.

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

Require a demonstrated draw-only path for frozen forward rendering.
Reuse existing retained state and decline unsupported edges. No new
timeline replay pass, recorded plot stream or per-sprite history is
part of this proposal.

### Apply the field to fragments before destination clipping

Sample geometry and materials at the selected pose. For Crumble, key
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

**Melt would need a two-dimensional inverse.** Applying the absolute
displacement repeatedly would count earlier motion again. Even an
incremental warp would diffuse fine detail through repeated interpolation.
Sample the prepared artwork directly at the warped direction each frame.

**Crumble loses information at collisions.** Consider a red grain starting
at u = 0.36 with release 0.05 and a blue grain at 0.40 with release 0.21.
At t = 0.255 they share one destination. At t = 0.305 red has moved to
0.425025 and blue to 0.409025. A single composited pixel cannot preserve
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

Both segues can regenerate the source color at any latitude from the
selected shader interval. Keep the standard segmented path for both
and leave Feedback unchanged. This also avoids reserving unused
framebuffer rows, which are unavailable on a full-canvas target.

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

On exit at t = 0 reproduce the selected source, including ideal poles. For t > 0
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
Compute positions from absolute progress. Mix the seeded hash and
sphere noise equally to obtain η in [-1, 1]. On exit, distances are in
units of the full pole-to-pole angle.

```text
flight   = sqrt(1 − u)
latest   = 1 − flight
bound    = min(0.10, 0.35 × latest, 0.35 × flight)
release  = 0.60 × latest + noise × bound × η
position = u + max(0, t − release)²
```

A grain falls with constant acceleration after release. Even the last
release is at most 0.95 × latest, leaving enough time for the flight.
Skip the noise lookup for a stationary or drained grain when the entire
release interval gives that result.

On entry use the visible height to include cropped displays. A grain at
target row y starts at or above the first row. Vary the starting heights
with the same seed. Omit negative positions and stop each grain at y.

```text
depth    = H − 1 − y
position = min(y, (H − 1) × t² − depth × (0.55 − 0.45 × noise × η))
```

### Restrict work to the destination band

The reference implementation tests all global source rows per
owned x. Compute the landing row and its two possible taps **before**
invoking the shader. Shade the grain once if either tap is visible on this
board. Discard out-of-band taps independently. At a boundary two boards may
evaluate the same grain, each writing only its own tap. Both use the same
global x, y, seed and time.

Test the full source range. Output ownership bounds writes, but grains
from several bands can fall into one band, increasing the number of shaded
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
exact integer y. Only two vertical weights can be nonzero. On exit for t > 0
mask any tap landing on an actual south pole row, including folded
coverage. Keep ordinary cropped-edge coverage. Use physical flags, row
clip and `Filter::Screen::SPLAT_TAP_CUTOFF` to skip invisible grains
before shading. Pass the same taps to the existing empty
[`Pipeline<W,H>` terminal](../../core/render/filter/pipeline.h).

```text
for each owned x at its selected column time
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

After the last grain exits, release the source interval, adopt the target on
black and allow the incoming grains to settle even at the south pole.
No simultaneous outgoing and incoming preset state is needed.

### Melt

Use an inverse lookup for each directly shaded pixel. Keep the edge independent of
camera pose, render order, frame history and segment ownership. Evaluate
three periodic cubic B-splines at longitude x / W. The 9-point curve shapes
broad lobes. A 19-point curve breaks up their spacing and contributes less
as viscosity rises. A separately seeded 12-point curve models local warmth.
It determines where wax starts to run and which lobes accelerate later.

For viscosity c and local clock t, use the following normalized travel.

```text
q      = t² × (1 − 0.75c × (1 − t))
travel = q + 0.12q × (1 − q) × (2q − 1)
spread = (0.94 − 0.38c) × travel × (1 − travel)
round(h) = h × (1.5 − 0.5h²)
phase  = travel² × (3 − 2 × travel)
lag    = spread × ((1 − phase) × round(h) + phase × round(heat))
front  = travel + lag
```

Here h blends the coarse and fine shapes. Both h and heat lie in [−1, 1].
Shifting their weights lets lobes exchange the lead. The travel curve
approximates the stronger tangential pull near the equator. Spread vanishes
at both endpoints. The maximum spread coefficient is below one, keeping
every column moving south. On exit, cover the rows south of the front.
On entry, cover the rows north of it.

In visible display heights let r = max(0, 1 − 2 × |y − front|). Sample
at y − front + lag × (1 − r²), adding one on entry. The derivative of
the correction has magnitude at most 0.94, so rows stay in order. The
angular offset follows the blended slopes and r × (2.6r − 1.6). It changes
sign between the tip and neck and vanishes inside the sheet.

Where wax softens, a second layer slides over the first. Its lip lies
below the trailing edge on exit and above the leading edge on entry.
Delay its release according to local warmth and viscosity. Grow the
overlap smoothly and bound its length by front × (1 − front) so the
layers meet at the endpoints. Above the lip, stretch a strip of the
artwork down over the sheet. At the lip the source lookup skips the
occluded rows. Below it the underlying image stays intact. Resolve the
visible layer before invoking the shader.

On displays at least 128 rows high, alternate direct samples with
candidates for interpolation while the wax moves. Always shade the first
and last covered rows and the two rows across the lip. If the neighboring
linear RGB samples differ by at most 16384 in every 16-bit channel, use
their midpoint. Otherwise evaluate the middle pixel directly. A fine
feature isolated between similar neighbors can soften or disappear for
that draw. Both endpoints and smaller displays keep full sampling.

Anchor the alternating pattern to global x and y. Where a clip divides a
pair, evaluate the outside anchor at the same column time and write only
the owned rows. This makes the result independent of the segment count.

Compute spline coefficients once per column. Interpolate and normalize the
existing latitude table and rotate through a small angle without per-pixel
trigonometric calls. The composed path uses the prepared frame's direction
shader because longitude varies with row. This is a kinematic approximation
of viscosity and surface tension. It has no fluid grid or history buffer.

## Integration and lifecycle

- Check the requested mode per edge. A frozen image requires a stable
  redraw. Frozen Lerp requires parameter updates independent of simulation.
  Live modes require neither capability. Both polar modes still require
  displacement and incoming opacity support. Reject unsupported combinations
  during generation or admission. Never silently change the flag.
- Use the existing compile-time departure scan with `freezes_outgoing`
  to omit exclusive dispatch for all-live banks. Gate polar row calculations
  separately with `has_departure` so frozen nonpolar policies need no
  polar code or noise data. Keep existing mesh carousel schedules.
- During a freeze, suppress time advancement in `advance_runtime`,
  `update_spatial_frames`, `palette.step`, `advance_composed` and trail
  recording. Keep the parameter refreshes needed by Lerp. Reject a frozen
  path that mutates simulation or invalidates borrowed resources on draw.

### Authoring and preview

Extend [Workbench](../../scripts/shader_workbench.mjs)'s `SEGUE_KINDS`,
`presetSegue`, edge validation and `promotionDepartureDiagnostics`.
Teach [`departureLiteral`](../../scripts/generate_composed_presets.mjs)
to emit the typed control with duration. Expose that control in the
Daydream edge editor. Offer all engine easing curves for timed segues and clamp eased progress to [0, 1].

Show **Freeze** for every timed policy. Validate an optional
boolean `freeze_outgoing` on the departing edge. Resolve absence from
the selected policy's default and preserve explicit false, especially
for Crumble and Melt. Hide the control for Snap and omit the field.
Emit the trailing C++ argument only for a nondefault value. Preserve
existing literals, defaults and digests for unchanged banks.

- **Compiled preview.** Keep [`startPresetTransition`](../../targets/wasm/engine_bindings.h)
  and `start_document_transition` on the firmware choreography path.
- **Editable chain.** Handle Crumble and Melt in `evaluateTransition`
  before generic easing and midpoint logic. Keep Lerp interpolation,
  Fade opacity and Collapse height on their existing paths. Pass the
  resolved flag, edge IDs, policy, control and evaluation
  via Daydream's existing `createPresetTransport` and `writeChainParameters`
  [envelope binding](../../targets/wasm/workbench_bindings.h). In the
  [chain host](../../workbench/shader/chain_host.h), reuse `ChainShader`,
  `prepare_column` and the same C++ row code. Suppress `advance_clocks`
  during any freeze. Defer `capture_history` for held images while
  preserving successive blend endpoints for frozen Lerp. Use the existing
  history reset on discontinuities and the shared row maps on entry.
- Use the existing transport for seeks. Restore or replay to the same
  arming draw before evaluating the requested step. Keep pixel mapping,
  baking and edge hashing in C++. No new preview scheduler is required.

## Qualification before shipping

Extend [preset tests](../../tests/test_presets.h), timeline tests,
[temporal sampling tests](../../tests/composed_effect/temporal_sampling.h),
the existing generator and Workbench tests and
[WASM transition parity](../../scripts/wasm_transition_parity.mjs).

Exercise all five timed policies with the field absent, true and false.
Check defaults, explicit overrides, round trips, generated literals,
invalid types, zero duration and Snap. Compare native and both preview
paths, including seeks. Verify legacy banks retain their output. Alternate
live and frozen edges in one bank and check that ordinary clocks stop
only for frozen outgoing draws. Test user pause and cancellation in both
modes, including a live edge immediately after a frozen one.

- For Lerp verify fixed simulation time with changing parameters, palette
  and morph progress, a stable paused draw and one final adoption.
- Extend the [Knotwork Collapse test](../../tests/composed_effect/knotwork.h)
  and Fade coverage with a moving source. Compare envelopes and adoption
  for both modes, including exact, skipped and final-step midpoints.
- For Crumble and Melt compare identical displacement, timing and seed in
  both modes against a moving diagnostic source. Color follows the current
  source only in live mode. Apply the following polar checks to both modes
  where applicable.

1. Render a moving diagnostic source encoding global x, y and column time.
   Compare both arm halves bit-for-bit with the appropriate frozen or
   live reference, including the arm cut, seam and equator. Poison
   non-owned pixels before drawing.
   Stitch four- and eight-board outputs and compare every step against the
   same renderer without segmentation. Exercise either starting half,
   repeated halves, swaps, pauses, forced clears and cancellation before
   and after adoption.
2. Test acceleration from rest, north-first release, both noise extremes, deterministic
   seeds, equal-color and mixed-color collisions, black coverage, fractional
   taps across a band edge and the final clear. Check arrival before the forced clear. Test the sink on an
   exact pole row and partial coverage at a cropped last row. Verify Melt
   continuity at longitude wrap and on cube seams, monotone southward
   transport and a clean drain on ideal and cropped profiles.
3. Check exact event and dwell counts, single adoption, target opacity,
   restore and manual snap. Compare generated presets with native and WASM
   preview on sequential playback and seeks. Keep existing Feedback temporal
   and segmented tests unchanged as regression checks. Cover F = 0 (snap),
   F = 1 through 4 (reject), F = 5 (one visible descent step, one clear,
   one target step after the unwarped draws) and F = 42 (clear at 22, first
   arrival at 23, full at 42). Pause before 1 and after 2, 21, 22 and 23.
   Compare sequential and sought frames in both descent and live entry.
4. Compare Crumble with and without range culling. Use an independent
   full-source projection as the reference. Include the crossing example,
   draw-order tests, near-zero tap weights and grains from the opposite band.
   Check Melt against direct shader samples at the inverse coordinates.
5. Verify exclusive dispatch for frozen edges with pinned animations, timers,
   active sprites, repeated events and orientation histories. Verify that
   delays, frame counts and poses stay fixed, that a paused segue still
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
   the full release formula. Check Melt's seam, bounded lateral
   bend, front travel and unit rays at both viscosity extremes. Compare Crumble with noise off, hash only
   and the mixed field. Record noise cost separately from coordinate tests,
   shader evaluation and blending. A cube projection and four byte
   reads may cost more than a single integer hash. Use measured peak frame
   time and visual quality to select the shipping path.
7. Measure hold setup, peak live descent per segment, target adoption,
   entry and steady spills per affected preset on hardware. Count grain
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
