# Branching growth: simulation and stroke

**Status.** PROPOSED. Nothing in this spec is implemented.

- **Baseline.** Code citations are against Holosphere `c196ce16c` and
  daydream `aea68f26`.
- **Measured figures.** Section 4.4 has occupancy counts taken from the
  workbench simulator. Nothing has been measured on the engine or on the
  device: no stage has a time or a flash size yet. Section 10 lists the
  measurements each stage produces.
- **Behaviour.** The engine simulation is not a line-for-line port of the
  workbench simulator. Section 4.9 lists the deliberate differences.

## 1. Problem and scope

The daydream workbench page [tools/branching.html](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/tools/branching.html) simulates seeded fractal
and lightning branching on the sphere. Its geometry runs in JavaScript
(`src/workbench/branching/branching_sim.js`) and has no engine counterpart:
the page exports a `BranchingParams{...}` record
([branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L1161-L1188)) that no C++ type accepts.

This spec adds branching to the render engine:

- **Part A.** `Animation::BranchGrowth`, a fixed-capacity growth simulation
  in `core/animation/`.
- **Part B.** `Plot::Polyline`, the shared polyline stroke in
  `core/render/plot/`, with a frame-time half and a column-time half, and
  `Plot::BranchForest` over it.
- **Part C.** `SDF::Polyline`, a union of arcs drawn by the existing Scan
  rasterizer: the second stroke, with width and glow.
- **Part D.** An effect in `effects/` and the workbench parity path.

Out of scope:

- The `instant` growth mode. It is removed from the workbench as well, with
  its five presets (section 8). Every mode grows in time.
- Trees that do not fade. The `fade_enabled` switch is removed from the
  workbench as well (section 4.10). Every branch fades.
- Volume space. Branching is surface-only; the `space` option is removed
  from the workbench as well (section 8).
- White, value and cellular noise. They are removed from the workbench as
  well (section 4.6).
- The workbench comparison pane (`compare_noise`), wireframe and auto-rotate
  switches. They are view settings of the page, not engine parameters.
- The workbench's cube-map lattice sampling
  (`branching_phantasm.js`). The engine strokes the lattice directly.

## 2. Decision summary

| Question | Decision |
|---|---|
| Plot or Scan for branch strokes | Both are supported, one at a time. `BranchingParams::stroke` selects Plot or Scan per preset, and every chain of the tree is drawn by it. No tree mixes the two. |
| Model | `Animation::ParticleSystem` + `Plot::ParticleSystem`: a simulation that owns a pool, and a stroke that walks it. |
| Storage | One byte pool of blocks, kept for the life of the effect. A block is one build: a 32-byte header, an 8-byte header per run, and 6-byte nodes. Each frame appends new blocks and retires faded runs; nothing is rebuilt. |
| Plan building | In one call at its trigger, as the workbench does. Never spread over frames. |
| Growth motion | Geometry is static once written. Growth and fade are functions of time, applied as alpha at each column's time. |
| Parameters | One C++ `BranchingParams` whose fields match the workbench export. |
| Capacity | A pool of at least 147,456 B, raised as far as the effect's own storage allows once that is known. On Plot, every preset at 16 seeds, measured on the workbench simulator, peaks at or below 106,168 B. On Scan, every preset at its authored seed count is estimated at or below 75,144 B, and the heaviest at 16 seeds at 195,632 B (section 4.4). |
| Noise | The OpenSimplex2 family FastNoiseLite provides in this tree, animated on the engine's noise time loop. |
| Workbench | Moves onto the engine's WASM build; the JavaScript simulator is deleted. |
| ITCM | No pins. Any pin is an owner decision after a device profile. |

Why one stroke per tree:

- A stroke is a look. A glow on the trunks that stops at the first fork
  reads as two drawings; a tree drawn with glow has it on every branch.
- Mixing needs rules that one stroke does not: a generation threshold, a
  brightness match where a Scan band meets a Plot dot, and fork nodes drawn
  by one stroke for a chain on the other.

What each stroke suits:

- **Plot.** The simulator emits great-circle segments with per-segment
  attributes ([branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L1351-L1356)). Grouped by tip they are
  polylines, the input shape of `Plot::ParticleSystem`
  ([core/render/plot/particles.h (lines 52-59)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/particles.h)). A Plot stroke is one antialiased
  dot wide, and its cost and storage are the lowest. It suits dense trees
  of fine branches.
- **Scan.** Width, taper and glow, on every generation. It stores 6 B more
  per node, and 12 B more per run plus 2 B per joined child (section
  7.2a), and its band is at least
  1 px (section 7.3), so it suits presets with fewer, longer spans.

## 3. Engine facilities this spec relies on

| Facility | Location | Role here |
|---|---|---|
| `Animation::ParticleSystem` | [core/animation/sprites.h (lines 418)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/animation/sprites.h) | Model for an arena-bound pool and per-frame `step`. |
| `Plot::ParticleSystem::draw_impl` | [core/render/plot/particles.h (lines 257-370)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/particles.h) | Source of the shared polyline stroke. |
| `prepare_trail_visibility` | [particles.h (lines 123-217)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/particles.h) | Per-edge clip verdicts and shared point projections for a polyline. |
| `Plot::rasterize` | [core/render/plot/raster.h (lines 493)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/raster.h) | Strokes a polyline. Plots each segment's start and can omit only ends (`:663-670`, `:866-871`). `omit_end` is compiled out under `open_geodesic` ([raster_config.h (lines 122-126)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/raster_config.h), [raster.h (lines 506-510)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/raster.h)). |
| `Plot::ColumnChainDraw` | `core/render/plot/column_chain.h` | Chained edges drawn at their columns' times. One `reach` per draw. |
| Column chunk | [core/render/plot/mesh.h (lines 783)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/mesh.h), `:833-839`, `:909-927` | Per-vertex attributes; `begin_chain`; shade callbacks receiving `(s, time)` on the point route and `(head, tail, s, time)` on the chunk. `time` is the frame fraction in [0, 1] ([point_route.h (lines 131-136)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/point_route.h), [mesh.h (lines 751-754)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/mesh.h)). |
| `plot_steady_edge` | [mesh.h (lines 575-625)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/mesh.h) | Static source edge under a rigid pose: one sample per lattice point, end vertex omitted. |
| `Mesh::draw_columns` | [mesh.h (lines 936)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/mesh.h), `:987` | Falls back to `draw_forward_columns`, which evaluates geometry and shading at column times for any world stages. |
| Splat sharing | [point_route.h (lines 260)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/point_route.h), [column_edge_walk.h (lines 296)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/column_edge_walk.h) | A stationary sample is shaded once at its fractional column and splatted into the neighbouring columns. |
| `capture_vertices` | [mesh.h (lines 467-512)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/mesh.h) | Holds vertices still when no geometry callback is given. A callback is sampled at two or three times per frame, not per column. |
| `HopfFibration::render_timed_trails` | [effects/HopfFibration.h (lines 436-510)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/effects/HopfFibration.h) | Reference caller: static sources, `end_to_start`, timed shade. |
| `SDF::Line` | [core/render/sdf/shapes.h (lines 455-605)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/shapes.h) | Great-circle arc distance with end half-planes and a bounding cap. |
| `Scan::Line::draw` with fragments | [core/render/scan/shapes.h (lines 338-366)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/shapes.h) | Recovers a pixel's arc parameter from `edge_a`. |
| `SDF::Union` | [core/render/sdf/csg.h (lines 98-225)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/csg.h) | Binary minimum-distance union; keeps the smaller distance unconditionally. |
| `Scan::rasterize` with `TimedShaderRef` | [core/render/scan/raster.h (lines 1951-1975)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/raster.h) | Scans any SDF shape; under column-time state it evaluates the shape at each column's rotated basis and hands the shader that column's sweep fraction. |
| Stroke coverage | [scan/raster.h (lines 555-557)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/raster.h), `:592`; [sdf/common.h (lines 64-69)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/common.h) | A stroke pixel is shaded only where the signed distance is negative, with a quintic falloff to the band edge. |
| Scan shape limits | [sdf/common.h (lines 248)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/common.h), `:315-317`; [scan/raster.h (lines 1362)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/raster.h); [scan/column_basis.h (lines 293-298)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/column_basis.h) | 32 row spans for an unspecialized shape; the swept proxy is held by value; the column basis takes 3,456 B of scratch A at W = 288. |
| FastNoiseLite | [core/vendor/FastNoiseLite.h (lines 317-331)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/vendor/FastNoiseLite.h), `:2310-2312`; [FastNoiseLite_config.h (lines 40)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/vendor/FastNoiseLite_config.h) | 2D and 3D only; every sample routes to OpenSimplex2. Ridged fractal and domain warp compile under the switch. |
| Noise time loop | [core/math/noise_field.h (lines 139-155)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/math/noise_field.h) | `noise_sphere_loop_offset(phase)`: a circle of radius 32 lattice units. |
| Field curves | [core/control/fields.h (lines 58-59)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/control/fields.h), `:71-84`; [core/control/choreography.h (lines 493-510)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/control/choreography.h) | Non-float fields support `MIDPOINT` and `SNAP` only. `SNAP` switches at the end of the lerp. Float fields are blended every transition frame. |
| Preset hooks | [core/control/preset_host.h (lines 131-136)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/control/preset_host.h), [effects/MindSplatter.h (lines 243-244)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/effects/MindSplatter.h) | `apply_preset`, `preset_changed`; MindSplatter reconfigures when an enum parameter differs from the active value. |
| Show frame rate | [targets/effects.h (lines 118)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/targets/effects.h) | 16 frames per second. |
| Device arena | [core/platform/build_features.h (lines 32)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/platform/build_features.h), [core/memory.h (lines 26-28)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/memory.h) | 305,152 B in total; 32,768 B is scratch on the default split. Effects may set their own split ([effects/MindSplatter.h (lines 102)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/effects/MindSplatter.h)). |

## 4. Part A: `Animation::BranchGrowth`

### 4.1 Shape

```cpp
template <int W, int POOL_BYTES, int BLOCK_CAP, int TIP_CAP, int EVENT_CAP>
class BranchGrowth : public AnimationBase<BranchGrowth<...>> {
public:
  void init(Arena &arena, float frames_per_second);  // binds storage, once
  void regrow(const BranchingParams &params);        // clears and reseeds
  void set_params(const BranchingParams &params);
  void advance(float frames);                        // the simulation step
  void step(Canvas &canvas) override;                // calls advance(1)
  // Read access for strokes: blocks in storage order, their runs and node
  // spans, parent references, frame_start(), fade_alpha().
};
```

- All storage binds from the arena in `init`, once. No heap, no stack tables.
- The frame rate is passed in; the constant lives in `targets/`, not core.
- `advance` needs no canvas, so the workbench bridge can drive it.
- `set_params` takes effect for every hop and every plan written
  afterwards. Blocks already written keep their geometry, life and fade
  curve.
- `regrow` clears the pool and reseeds the roots. It is for a reseed on
  request and for structural edits on the workbench, not for preset changes.
- `fade_alpha` is the one evaluation of the growth gate and the fade for a
  run, a birth and a time. Both strokes, the Scan weights and retirement
  call it.

Preset changes:

- Structural, integer and boolean fields are declared `SNAP`, so they take
  the destination preset's value at the end of the transition. Float fields
  are blended on every frame of the transition.
- The effect compares the structural fields (growth mode, root layout,
  midpoint motif, seed, stroke) with the active values each frame, as MindSplatter
  compares `base_mesh`. A difference is a **structural commit**.
- At a structural commit the tips of the old values stop. A growing chain
  keeps the hop it is on and ends at that node; its later nodes and the
  chains that have not started are marked dead. New roots start under the
  new values. What has already grown stays and fades under its own life.
- **Stroke.** A block's stroke is stored in its header when it is written,
  as its life and fade curve are. After a commit that changes the stroke,
  the old tree fades on the old stroke while the new one grows on the new.
  That overlap between two presets is the only time both strokes draw.

A write that does not fit drops its spawn and counts it, as
`ParticleSystem::spawn` does ([sprites.h (lines 573)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/animation/sprites.h)). Section 4.10 gives the
order.

### 4.2 Randomness

The workbench simulator keeps no random stream. Every draw is a hash of a
node seed and a salt (`mixSeed`, `seededUnit`, [branching_noise.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_noise.js#L74-L89)).
The engine ports that hash with the same constants.

- Two workbench seeds are not order-free. A relay graft is seeded from a
  global spawn counter ([branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L1912-L1914)); the engine derives it
  from the grafted leaf's seed and `relay_gen`. A root is seeded from a
  spawn serial (`:1501`, `:1641`); the engine assigns serials in event order
  (section 4.3), which does not depend on tip iteration order.
- A chain's node seed is needed only while it can still create children, so
  it is held by its tip, not in the pool.
- The engine's global stream is not used.

### 4.3 Time and events

- Time is in frames, as 32-bit fixed point in units of 1/256 frame. When
  the clock passes half its range, every stored time is rebased by the same
  amount. Parameters stay in seconds and convert with the frame rate.
- Growth advances in hops. A steered hop is at most 0.024 rad
  (`MAX_ARC_STEP`, [branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L26)). A planned hop is at most 0.1 rad:
  a longer leaf span is cut into equal arcs when written, as the workbench
  does (`:2830-2841`). A hop from `prev` to `next` has
  `birth_next = birth_prev + hop_arc / speed`.
- **Speed floor.** A hop takes at most 16 s. The workbench has no floor:
  speed scale compounds per split and per side shoot, and a hop can take
  hours at the slider limits.

A **chain** is one tip's path, from its creation to its split or
termination. Chain states:

| State | Meaning |
|---|---|
| Scheduled | Written, with a start time still ahead: a fork of a plan whose fork node is not yet born. Its nodes are unborn, so nothing of it is drawn. |
| Growing | `start <= t < end`, where `end` is its last birth. |
| Finished | `t >= end`. |

A chain is **live** while it is scheduled or growing.

Structural events:

- Every chain has a **start event** at its first birth and an **end event**
  at its last. The count of growing chains changes only at these.
- Spawns (`spawn_rate`, the spawn when nothing is live) and the burst
  respawn are events of the simulation itself. "Nothing is active" in
  `continuous`, `relay` and `burst` means no chain is live.
- Events are processed in order of (time, kind, serial, ordinal). At equal
  times an end precedes a start, as the workbench excludes a finished tip
  from the count before it admits that tip's children (`:2384`).
- **Serial.** Every block has a 32-bit serial, assigned when the event that
  creates it is processed, in child order. Events are processed in a total
  order, so serials depend on neither the order in which tips are visited
  nor the frame rate. A fork's events carry its block's serial, with the
  fork's run index as the ordinal. A side shoot's start carries its
  parent's serial, with the hop it leaves from as the ordinal.

How `advance` finds them:

- Before any event is processed, every tip writes hops until its next
  structural event (a side shoot, its own end, or the frame end) and posts
  it.
- The earliest posted event is processed. Every tip it creates or resumes
  writes on and posts its next event before another event is processed.
- So no event is processed before every earlier event has been posted.
  Hops between events do not depend on other tips.
- A side shoot's tip record is created when its parent passes that hop,
  holding the parent's heading, smoothing state and path time at that hop
  (`:2655-2676`). Its start event is at the same time and admits or refuses
  it.
- Each steered tip ends the frame with one node born after the frame end,
  so the edge being grown has both endpoints (section 6.2).
- The event queue is a binary heap of `EVENT_CAP` entries in the persistent
  arena. It holds one event per tip, one per block that has forks still to
  start or end, and the simulation's own events.
- A block's fork starts and ends are all fixed when it is written. The
  block posts only the earliest one still ahead. When that is processed,
  the next is found by a pass over the block's run headers; a fork's end is
  its start plus the sum of its hop times, a walk of at most 64 nodes.
  Relay Cascade at 16 seeds has up to 435 forks scheduled at once, and they
  cost no queue entries beyond one per block.

Admission against `max_active_tips`, by path, counting growing chains. Each
matches when the workbench tests it:

| Path | When it is tested | Workbench |
|---|---|---|
| Continuous and immediate root spawn | At the spawn event, before the root is built. | `:1496-1505` |
| Wave roots | Each root at the wave's start, after the wave is built. | `:1624-1630` |
| Apical children | At the parent's end event. The number of children is `min(room, child_count)`, and it sets their angles, lengths and energy. Then they are built. | `:2384-2387`, `:2692-2757` |
| Relay graft | At the leader's end event, before the graft is built. | `:2383-2391` |
| Midpoint fork | At the fork's start event. A refused fork is marked dead with the forks that descend from it. | `:2432-2436` |
| Side shoot | At its start event. | `:2462-2476` |
| Continuation run | Not tested. | |

`max_active_tips` is clamped to `TIP_CAP`.

### 4.4 Storage

Two loads shape the storage, both measured on the workbench simulator:

- **Lightning is mostly forks.** In Relay Cascade (`relay`) with 16 seeds,
  96.6% of chains are midpoint forks, and a build (one root or graft with
  its forks) is 29 chains on average. A header per chain costs more than a
  short fork's nodes.
- **Trees are mostly short chains.** `romanesco` at 16 seeds holds 1,561
  steered chains of 4.7 nodes each, where Relay Cascade holds 123 builds of
  about 100 nodes. Fixed tables per record type would each have to be sized
  for a different preset.

So there is one byte pool, and three levels of record inside it:

| Level | What it is | Size |
|---|---|---|
| Block | One build: a main run and all its forks, written in one call. Or one steered chain. Holds what the whole build shares. | 32 B header |
| Run | Up to 64 consecutive nodes of one chain. A short fork is one run. A longer chain is several. | 8 B header |
| Node | One point of a run. | 6 B |

A block is contiguous in the pool: its header, then its run headers, then
its nodes. Blocks sit in the pool in the order they were created. A handle
table maps a block's slot to its place in the pool, so that blocks can move
when the pool is compacted.

Records:

| Record | Fields |
|---|---|
| Node (6 B) | position, octahedral, two 16-bit components (4 B); hop time as an 8-bit count of the run's time unit (1 B); noise value (7 bits) and the Scan member-end flag (1 bit). A node of a Scan block is 12 B: these, then its member values (section 7.2a) |
| Run (8 B) | node count (8-bit); parent run in the block and parent node in that run (8-bit each); start time as an offset from the block's base (16-bit, 1/256 frame); time unit code (8-bit, a power of two); energy (8-bit); generation (4 bits); flags (4 bits): owns its first node, continuation, dead |
| Block (32 B) | slot (16-bit); size (16-bit, in 4 B units); run count, retired count and dropped count (8-bit each); flags (8-bit): fade curve, steered, Scan; serial (32-bit); base time and end time (32-bit each); life of generation 0 (16-bit, in 1/16 frame, up to 256 s); `fork_ttl`, root hue and depth-norm scale (8-bit each); parent block slot (16-bit) with its generation, run and node (8-bit each) |
| Handle (4 B) | pool offset (16-bit, in 4 B units); slot generation (8-bit); state (8-bit). Free slots are chained through the offset. |
| Tip (80 B) | block slot, run and generation; position; heading; `ang_vel` smoothing state; `fork_order`; hop count; nodes left in the reservation; energy; arc since split, target split arc, base split arc; speed scale; root hue; node seed; path time; `relay_gen`; flags: `can_apical_split`, `is_relay_leader` |
| Event (12 B) | time (32-bit); serial (32-bit); block slot (16-bit); kind and ordinal (8-bit each) |

What each choice saves:

- **Position in 4 B.** A point on the sphere has two degrees of freedom.
  The octahedral map stores it in two 16-bit numbers with an error of about
  0.0014 px, where three components took 6 B.
- **Birth in 1 B.** A node's birth is its run's start plus the hop times
  before it. Each hop time is stored as a count of the run's unit, chosen
  when the run is written so that its longest hop fits in 8 bits. The
  counts are rounded on the running total, not hop by hop: each stored
  count is the rounded total so far less the counts already stored. A
  decoded birth is therefore within half a unit of the true one anywhere in
  the run, and the growth front is within 1/255 of the run's longest hop of
  its true place, under 0.02 px.
- **Starts follow decoded births.** A fork's start is computed from its
  parent node's decoded birth, not the unrounded one, so a fork never
  starts before its parent reaches it.
- **Shared attributes.** Hue, fade curve, the life of generation 0 and the
  parent of the build are stored once per block. A run's life is
  `max(0.05 s, life0 · fork_ttl^generation)`.
- **No per-fork events or links.** A fork's start, parent and place in the
  tree are in its 8 B run header.
- **Shared fork node, where it is safe.** A fork's first edge starts at a
  node of its parent run. The fork refers to that node and stores no copy
  when the parent run dies no earlier than the fork's first edge does; both
  deaths are known when the build is written. Otherwise the run owns a copy
  as its first node. A block's main run, a continuation run and a steered
  chain always own their first node.

Order inside a block:

- A build is assembled in scratch, where every run's death time is known,
  then written to the pool **in order of death**, earliest first. On the
  workbench simulator the main run died last in every build of the seven
  presets checked.
- As runs die, the block's retired count moves forward. Its retired runs
  are always a prefix, so reclaiming them needs no search and no moving of
  the live ones.
- A run marked dead (a refused fork, or one cancelled by a structural
  commit) draws nothing from that moment. Its storage is reclaimed when the
  retired prefix reaches it.
- A run is retired whole. Nodes are not trimmed inside a run; with at most
  64 nodes a run, little is held past its time.

Steered chains:

- A steered chain's length is fixed when its tip is created: its target arc
  at 0.024 rad a hop. Its block is **reserved in full** at admission, with
  its header, its run headers and every node, and the tip fills it hop by
  hop. Other blocks can then be appended behind it while it grows.
- Its runs are in death order by construction.
- If a structural commit stops the chain early, the unused part of the
  reservation is reclaimed by the next compaction.

References:

- A node is named by (block slot, run index, node index). None of the three
  changes while the node exists. Run indices count from the block's first
  run ever written; the dropped count says how many headers compaction has
  removed, so index `i` is at position `i − dropped`.
- A block refers to its parent by slot and slot generation, and names the
  parent's run and node. The reference resolves only while the generation
  matches and that run is not retired. Nothing is updated when a parent is
  retired: its children's references stop resolving.
- A run's node offset inside its block is the sum of the node bytes of the
  runs stored before it. A stroke makes one pass over a block's run headers
  to get every offset.
- Within a block, a run's children are found by a pass over the run headers.

Limits:

- A run holds at most 64 nodes; a longer chain continues in a run flagged
  as a continuation, which owns a copy of the previous run's last node. A
  five-level `lightning` main run is 33 nodes and stays one run.
- A block holds at most 255 runs. A build that would exceed that drops
  forks from the deepest level up and counts them. The largest build
  measured has 55 runs.
- A run's start is a 16-bit offset, so a block spans at most 16 s from its
  base to its last run's start. A steered chain that takes longer is
  reserved as consecutive blocks, each a child of the one before. The speed
  floor keeps every hop inside that window.

**Cost of each update.**

| Update | Cost |
|---|---|
| Append a steered hop | One 6 B write and a count. |
| Write a build | Assemble in scratch, sort its runs by death time, copy to the end of the pool. |
| Admit a steered chain | Take a slot; mark a span at the end of the pool. |
| A run dies | The block's retired count moves forward. |
| A block ends | Its slot is freed and its generation advances. |
| Post or take an event | A heap insert or removal, about 10 steps. |
| Find a block's next fork event | One pass over its run headers. |
| Compaction | One pass that slides blocks toward the front, dropping retired runs. It runs only when a write does not fit at the end of the pool. |

**Measured load.** From the workbench simulator, with each chain's nodes
counted as the engine will store them: one node per plan hop of at most
0.1 rad, one per 0.024 rad of a steered chain, whole plans held from the
moment they are built, and runs held until their last node dies. Each run
is 120 s at 16 steps per second, from an empty tree, and the figures are
peaks over the whole run. The engine's rules differ in places (section
4.9), so these are sizing figures, not exact ones.

| Preset | Seeds | Blocks | Runs | Nodes | Pool on Plot, B | Pool on Scan, B (estimate) | Tips | Events | Largest build |
|---|---|---|---|---|---|---|---|---|---|
| `storm` | 4 | 12 | 114 | 804 | 6,120 | 12,540 | 6 | 13 | 202 nodes, 39 runs |
| `storm` | 16 | 24 | 289 | 1,749 | 13,574 | 28,114 | 17 | 36 | 210 nodes, 35 runs |
| `relay` (Relay Cascade) | 2 | 16 | 266 | 1,761 | 13,174 | 27,464 | 2 | 8 | 262 nodes, 52 runs |
| `relay` (Relay Cascade) | 16 | 123 | 1,839 | 12,226 | 91,836 | 190,938 | 16 | 41 | 283 nodes, 55 runs |
| `tendrils` | 3 | 94 | 94 | 2,293 | 17,462 | 32,536 | 22 | 24 | steered |
| `tendrils` | 16 | 450 | 450 | 11,116 | 84,672 | 157,668 | 86 | 88 | steered |
| `cesaro` | 4 | 8 | 40 | 1,416 | 8,976 | 18,032 | 4 | 10 | 376 nodes, 23 runs |
| `cesaro` | 16 | 32 | 144 | 5,799 | 36,858 | 73,668 | 16 | 34 | 389 nodes, 25 runs |
| `meander` | 12 (`cage`) | 45 | 182 | 5,811 | 37,730 | 75,144 | 32 | 53 | 260 nodes, 20 runs |
| `vicsek` | 6 | 240 | 418 | 4,716 | 39,288 | 73,436 | 123 | 159 | 29 nodes, 7 runs |
| `vicsek` | 16 | 640 | 1,116 | 12,550 | 104,708 | 195,632 | 332 | 413 | 29 nodes, 7 runs |
| `romanesco` | 5 | 673 | 673 | 3,052 | 45,208 | 72,942 | 154 | 156 | steered |
| `romanesco` | 16 | 1,561 | 1,561 | 7,288 | 106,168 | 171,750 | 320 | 322 | steered |
| `lichtenberg` | 3 | 61 | 192 | 1,608 | 13,136 | 25,472 | 19 | 36 | 84 nodes, 14 runs |
| `lichtenberg` | 16 | 234 | 849 | 7,080 | 56,760 | 111,126 | 92 | 164 | 83 nodes, 14 runs |
| `mycelium` | 4 | 388 | 388 | 2,057 | 27,862 | 45,636 | 85 | 87 | steered |
| `mycelium` | 16 | 931 | 931 | 5,034 | 67,444 | 110,678 | 256 | 258 | steered |

- Each preset is listed with its authored seed count and with 16, the
  slider's limit. The `cage` layout always has 12 roots.
- "Pool on Plot" is the measured pool bytes with the tree on the Plot
  stroke. It takes the peak of blocks with the peak of the rest, so it is
  an upper bound.
- "Pool on Scan" is not measured. It is the Plot figure plus the Scan data
  of section 7.2a for every chain, from the peaks in this table: 6 B per
  node and 14 B per run. The 14 B is a 12 B group record and one joined
  entry, which assumes one joined child per run on average; a chain is the
  child of at most one run, but a steered run reserves its entries before
  its children exist and can reserve more. The figure also leaves out the
  extra run headers of cutting chains at `SCAN_RUN` instead of at 64
  nodes. Unknown 9 replaces it with a count.
- "Tips" counts the chains that need a tip record: steered chains and the
  main runs of builds. Forks grow from the clock and need none.
- "Events" is tips, plus blocks with fork events pending, plus two.
- Relay Cascade at 16 seeds stepped at 32 steps per second gives 12,631
  nodes, 3% from the 16-step figure.
- A header per chain with 10 B nodes would take about 181,000 B for Relay
  Cascade at 16 seeds, against 91,836 B here.

**Capacity.** The persistent arena is 272,384 B on the default split.

| Table | Count | Each | Bytes |
|---|---|---|---|
| Pool, at its floor | | | 147,456 |
| Handles | 2,048 | 4 | 8,192 |
| Tips | 512 | 80 | 40,960 |
| Events | 768 | 12 | 9,216 |
| Total | | | 205,824 |

- **Pool size.** `POOL_BYTES` is not fixed yet. The other three tables
  take 58,368 B, which leaves 214,016 B for the pool and the effect's own
  storage together: its pipeline, filters and palettes. That storage is
  not yet known (unknown 11). The pool is 147,456 B at least, which leaves
  the effect 66,560 B, and is raised to whatever the effect does not use.
  The record formats allow a pool of up to 262,144 B.
- **On Plot** the floor covers every row of the table. The two heaviest,
  `romanesco` and `vicsek` at 16 seeds, reach 72% and 71% of it. Every
  preset at its authored seed count stays below 31%.
- **On Scan** the floor covers every preset at its authored seed count;
  the heaviest, `meander`, is estimated at 51%. At 16 seeds four presets
  are estimated above the floor: `vicsek` (195,632 B), Relay Cascade
  (190,938 B), `romanesco` (171,750 B) and `tendrils` (157,668 B). All
  four are below 214,016 B. Covering `vicsek` takes a pool of about
  196,000 B, which leaves the effect about 18,000 B.
- If the effect needs more than that, the pool stays smaller, and a Scan
  preset that outgrows it drops spawns under the rule of section 4.10.
  Whether Scan presets then take a lower seed limit is unknown 9.
- 2,048 handles cover the 1,561 blocks of `romanesco` at 16 seeds. 512 tips
  is the largest `max_active_tips` any preset sets, and above the 332
  measured.
- The host count on the engine's own simulation (section 9) replaces these.

### 4.5 Span plans

A subdivided tip in the workbench carries a whole precomputed path
(`plan: SpanWaypoint[]`, [branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L1316-L1341)), built at tip creation
by the recursive `#buildMidpointSpanPlan` (`:2085-2365`). Six of the nine
presets use subdivision.

- Main runs reach `motifBase^levels` leaves: 1,024 for `koch`, 729 for
  `flowsnake` (`:1299-1307`). The actual length is not known up front; the
  recursion exits early on short spans (`:2106-2109`).
- A total edge budget covers a main run and its forks: 2,048 edges per
  root, 768 per apical child and 1,024 per graft (`:1884`, `:2774`,
  `:1969`). The forks get `max(0, total − main run upper bound)`
  (`:1687-1691`).
- A wave builds every root at once, up to 16, or 12 for `cage`
  (`:1624-1632`).
- Every apical child gets a full plan whatever its span length
  (`:2776-2790`).
- A tip has a plan when `subdivisions > 0`, or when it is a root with a
  fixed endpoint (`loop`, `cage`) (`:1882`, `:2771`, `:1963`).

The engine has no separate plan storage. A plan is written straight into the
pool, with its future birth times, **in one call at its trigger**: the
spawn, the wave, the parent's end or the leader's end. The workbench does
the same. A build is never spread over frames and nothing is built ahead of
its trigger.

Writing a plan:

1. Build the main run and its forks in scratch, breadth-first: the main
   run, then each fork in site order. The fork budget is consumed in that
   order. Every node's birth is known as it is built.
2. Cut any chain longer than 64 nodes into runs, decide for each fork
   whether it owns its first node, and sort the runs by death time.
3. Copy the header, the run headers and the nodes to the end of the pool in
   that order. The size is exact.

- **Scratch.** A build uses one 16 KB scratch arena: its nodes, its run
  headers, and a death time and sort index per run. The largest build
  measured is 389 nodes in 25 runs, about 2,700 B. A build that reaches the
  end of scratch drops forks from the deepest level up and counts them; the
  sizes are checked by a `static_assert`.
- The parameters and the noise phase are read once, at the trigger, and
  hold for the whole call.
- A fork site holds what `maybeAttachMidpointForks` reads (`:2211-2318`).
  The site list lives in scratch for the call; a four-level `koch` root has
  at most 85 sites.
- If the build does not fit the pool after compaction, its forks are
  dropped from the deepest level up until it does, and counted. A main run
  that does not fit drops its spawn.
- The motif function is deterministic in the span, the node seed, the
  level, the chirality, the fork budget, the parameters and the noise field
  at the trigger.
- The pool therefore holds unborn geometry: the rest of each plan that is
  still growing. The figures of section 4.4 include it.
- **Cost.** One frame carries a whole build, or a whole wave of them. The
  noise evaluations are estimated from the workbench code, not measured:
  about 12,500 for a `relay` wave of 16 roots, 14,400 for a `cesaro` wave
  of 16, and 17,000 for the 12 `cage` roots of `meander`. Whether that fits
  the frame beside the drawing is measured in Part A (section 9, unknown
  2). There is no fallback that spreads it; a preset whose build does not
  fit is re-authored with fewer levels or roots.

### 4.6 Noise

| Workbench type | Engine |
|---|---|
| `none` | No steering. |
| `simplex` | OpenSimplex2 FBm, 3D. |
| `ridged` | `FractalType_Ridged` over OpenSimplex2. |
| `warped` | Domain warp, then OpenSimplex2 FBm. |
| `curl` | The simplex scalar, with the tangent driver changed to the curl of the gradient. |
| `white`, `value`, `cellular` | Removed from the engine and the workbench. |

- **Octaves.** `octaves`, `lacunarity` and `gain` map to FastNoiseLite's
  fractal settings. Every preset sets 2 to 4 octaves with its own lacunarity
  and gain, which the engine's fixed three-octave `NoiseBasis` cannot
  express. No first-party code calls `SetFractalType` or `DomainWarp` today,
  so this adds flash, reported in KB with Part A.
- **Generators.** The scalar generator is set to frequency 1; the default
  is 0.01 ([FastNoiseLite.h (lines 111)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/vendor/FastNoiseLite.h)), and coordinates arrive in lattice units.
- **Warp.** `DomainWarp` reads amplitude, frequency and seed from its own
  object, and scales the amplitude by that object's fractal bounding
  ([FastNoiseLite.h (lines 2346-2357)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/vendor/FastNoiseLite.h)). That bounding is `1/1.75` on a new object
  and is recomputed only by `SetFractalOctaves` or `SetFractalGain`
  (`:123`, `:189-192`). The warp uses a second `FastNoiseLite` object with
  octaves set to 1, which makes the bounding 1, at the workbench's 1.15
  amplitude and 0.8 frequency with its own seed.
- **Vendor switch.** `FASTNOISELITE_ONLY_OPENSIMPLEX2` is unchanged, and
  the vendor header is not patched.
- **What steering reads.** `deflect` and `modulated` on `simplex`, `ridged`
  and `warped` read the scalar only ([branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L2537-L2541)). A
  gradient is computed only for `align` and for the `curl` type.
- **Gradient.** `tetrahedral_gradient` ([noise_field.h (lines 399-410)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/math/noise_field.h)) over the
  configured fractal sample: four fractal samples on a fixed 1/64 arm.
  `get_noise_gradient_single` is not used; it is one octave and ignores the
  fractal settings ([FastNoiseLite.h (lines 403-409)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/vendor/FastNoiseLite.h)). The result is per lattice
  unit, so it is multiplied by the sample scale to give the gradient per
  unit of sphere distance that the steering constants expect, then projected
  onto the tip's (heading, lateral) basis. `curl_from_gradient` clamps
  ([noise_field.h (lines 419-428)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/math/noise_field.h)) and is not used.
- **Plan scale.** A plan's displacement samples use
  `noise_scale · lacunarity^(0.32 · level)` ([branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L2112)). Its
  leaf noise values use the base scale (`:2093`).
- **Difference from the workbench.** The workbench takes five samples on an
  arm of `clamp(0.22 / noise_scale, 0.015, 0.12)` for every steered hop
  ([branching_noise.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_noise.js#L500-L510)). The engine's finer arm weights fine detail
  more and resolves the sign flip at each ridge, so presets that use `align`
  or `curl` are re-tuned on the workbench once it runs the engine code.
- **Steering modes.** `deflect`, `align` and `modulated` port from
  `sampleSphereTangentField` ([branching_noise.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_noise.js#L488)).
- **Smoothing.** The heading filter is applied per unit of arc.
- **Animation.** FastNoiseLite has no 4D sample. The sample point is
  `p · noise_scale + noise_sphere_loop_offset(phase)`. `phase` advances so
  that the offset moves at `noise_speed · (1 + noise_drift)` lattice units
  per second; one turn takes `2π · 32` lattice units, 134 s to 632 s for the
  presets as authored. `phase` is accumulated as a wrapped fraction of a
  turn, and the offset stays within 32 lattice units, so precision holds for
  any show length.
- The motion is a translation of the field through the sphere, a wind whose
  direction turns once per loop. It is not evolution in place.
- A steered node samples the field at the phase of its own birth time. The
  phase is linear in time within a frame, and continues at the same rate for
  the one node written past the frame end. A plan samples at the phase of
  its trigger.

### 4.7 Growth modes

| Mode | Behaviour | Workbench reference |
|---|---|---|
| `continuous` | Roots spawn at `spawn_rate`, capped by `max_active_tips`. A root spawns at once whenever no chain is live. | [branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L1496-L1506) |
| `relay` | A relay leader that finishes is grafted onto in place. When no chain is live, a fresh root wave spawns. | `:2391-2393`, `:1910-2008`, `:1507-1510` |
| `burst` | A wave spawns once no chain has been live for `0.92 · fade_seconds`. | `:1512-1518` |

Root layouts (`scatter`, `single`, `bipolar`, `equator`, `symmetric`, `loop`,
`cage`) and midpoint motifs (`lightning`, `dragon`, `levy`, `koch`,
`flowsnake`) port as enums.

### 4.8 What changes each frame

The pool, the handle table, the tip table and the event queue are bound
once, in `init`, and live for the life of the effect. No frame rebuilds
them. `advance` mutates them:

| Change | What is touched |
|---|---|
| A steered tip grows | A few 6 B nodes written into that tip's reserved block. |
| A steered chain is admitted | One block reserved at the end of the pool. |
| A plan is triggered | One block appended at the end of the pool, in one call. |
| A planned chain grows | Nothing. Its nodes were written with future births; growth is the clock passing them. |
| A chain fades | Nothing. Fade is a function of birth and time, evaluated when drawn. |
| A run dies | Its block's retired count moves forward. |
| A block ends | Its slot is freed. Its storage is reclaimed by the next compaction. |
| Compaction | Blocks slide toward the front. It runs only when a write does not fit at the end of the pool. |

- The strokes read the pool in place. The Plot stroke unpacks the nodes it
  draws into scratch each frame.
- What the Scan stroke needs beyond positions is written with the nodes and
  never recomputed (section 7.2a).
- So the simulation's work in a frame is proportional to what grew and what
  ended in that frame, and the strokes' work to what is visible, not to the
  size of the tree.

### 4.9 Differences from the workbench

| Topic | Workbench | Engine |
|---|---|---|
| Stepping | Up to 64 segments per tip per frame, the last of length `speed · dt` remaining (`:2459-2474`); a plan hop that straddles a step is emitted in parts (`:2442-2457`). | Fixed hops with analytic births; structural events in time order. |
| Heading filter | Per step (`:2548-2550`). | Per arc. |
| Side shoots | Keyed on `stepCount % 4` (`:2638`). | Keyed on hop count. |
| Fork budget order | Depth-first, nested in the main run's recursion (`:2292-2306`). | Breadth-first, main run first. |
| Build size | The edge budget only. | The edge budget, 255 runs, and one scratch arena. |
| Graft seed | From a global spawn counter. | From the leaf's seed and `relay_gen`. |
| Root serial | Spawn order within a frame. | Event order. |
| Active-tip count | Tips. | Growing chains. |
| "Nothing is active" | No tip. | No chain is scheduled or growing. |
| Speed | No floor. | A hop takes at most 16 s. |
| `instant` mode | Rebuilds the whole tree every frame. | Removed. |
| Fade switch | `fadeEnabled`; with it off, the oldest segments are overwritten when the buffer fills (`:2888`). | Removed. Every branch fades. |
| Life and fade curve | Global, read every frame. | Stored per block when written. |
| Noise time | 4D axis plus linear drift. | The engine's noise time loop. |
| Steering gradient | Five samples on a wide arm, for every hop. | Four samples on a 1/64 arm, only for `align` and `curl`. |
| Stroke width | World units, a half-width of `line_width · 0.0042` rad ([branching_scene.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_scene.js#L338)). | A half-width in pixels (section 7.3). |

### 4.10 Death and reclamation

Fade life depends on generation: `life = max(0.05, fade_seconds ·
fork_ttl^generation)` (`branching_sim.js:1601-1607`). Chains do not die in
birth order.

- **Every branch fades.** A node dies at its birth plus its run's life.
  There is no switch that turns fade off, and so no rule for releasing a
  tree that would otherwise never end. All five workbench presets that
  turned fade off were `instant` presets. A long hold is a long
  `fade_seconds`.
- **Retiring runs.** A run is retired when its last node is dead. Nodes are
  not trimmed inside a run, so an edge or a Scan member that is still
  partly visible always has both its ends.
- **Dead runs.** A fork refused at its start, or a chain cancelled by a
  structural commit before it starts, is marked dead at once. Nothing of it
  was visible.
- **Ending a block.** A block ends when its last run is retired. Its end
  time is in its header, so no run is examined to find it.
- **When.** `advance` retires runs whose end has passed before the frame
  start. Strokes draw the frame from its start, so nothing visible in the
  frame is retired.
- **Compaction.** The pool is walked from the front; each block's size is
  in its header. A live block slides toward the front with its retired run
  headers and their nodes dropped, and its handle is updated from the slot
  in its header. An ended block is skipped. Tips, events and parent
  references refer to block slots and to run and node indices within a
  block, so nothing else is remapped and no transient table is needed.
  Compaction runs when a write does not fit at the end of the pool.
- **A write that does not fit.** One order covers every table:
  1. If the pool is short, compact it.
  2. If the build still does not fit, drop its forks from the deepest level
     up.
  3. If its main run, or a steered chain's reservation, still does not fit,
     or there is no free handle, tip or event entry, drop the spawn.

  Each drop is counted. Nothing visible is removed to make room: branches
  end on their own, and a later spawn takes the room. `continuous` spawns
  again at `spawn_rate`, and `relay` and `burst` start a fresh wave when no
  chain is live.

### 4.11 Not adopted

- **A header per chain.** About 181,000 B for Relay Cascade at 16 seeds,
  against 91,836 B (section 4.4).
- **A fixed table per record type.** Blocks, runs and nodes peak on
  different presets, so each table would be sized for a load the others
  never see.
- **A pointer tree or trie of nodes.** The tree is already in the parent
  references. Child pointers would add to every node what only fork nodes
  use.
- **Geometry regenerated from the seed each frame.** It repeats the noise
  evaluations of every build every frame.
- **Builds spread over frames.** Ruled out by the owner.
- **Fade turned off, with a release rule for old trees.** No remaining
  preset turns fade off.

## 5. Part B: `Plot::Polyline`, frame-time half

### 5.1 Extraction

The skeleton of `Plot::ParticleSystem::draw_impl` (materialize, vertex
shader, visibility gate, deferred shader, `rasterize`) becomes one polyline
draw. `Plot::ParticleSystem` and `Plot::BranchForest` are iterators over it.

- `prepare_trail_visibility` moves unchanged.
- The deferred-shader plumbing is inline in a hot loop today
  ([particles.h (lines 274-282)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/particles.h), `:351-358`); this is an extraction.
- Qualification: MindSplatter output bit-identical, which is the check for a
  pure refactor, and a MindSplatter device A/B in ms.

### 5.2 `Plot::BranchForest`

The frame-time half draws on a flat surface. It walks the blocks in storage
order. Per chain:

1. Take the nodes of the chain's live runs through the last born node at
   the frame time, summing hop times into births as they are unpacked. On a
   growing edge, add a tip fragment interpolated to the frame time. Dead
   nodes at the old end have alpha 0, so the fading end needs no extra
   fragment.
2. Bind the chain's constants (generation, energy, root hue, depth norm,
   life) through a per-chain mapper. It runs once, before the chain's
   fragments are emitted, under the contract of `particle_v2`
   ([particles.h (lines 249-255)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/particles.h)).
3. Draw the nodes from tip to root, in pieces.

Registers:

| Register | `Plot::ParticleSystem` | `Plot::BranchForest` |
|---|---|---|
| v0 | Trail progress | Chain progress |
| v1 | Reserved | Node age at the frame start, in frames |
| v2 | Particle id | Block slot and run |
| v3 | Normalized remaining life | Node noise value |

- v1 is an age, not an absolute time, so it keeps sub-frame resolution for
  any show length.
- Fade alpha is computed in the fragment shader from v1 and the chain's
  life. The fade curves and color modes are fragment-shader choices; they
  add no stroke variants.

Pieces and shared nodes:

- One piece's fragments, gate data and raster cache must fit scratch. The
  piece length is a constant of the effect, checked by a `static_assert` on
  `Plot::rasterize_scratch_a_bytes`, as MindSplatter checks its trail
  ([effects/MindSplatter.h (lines 118-122)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/effects/MindSplatter.h)).
- `rasterize` plots each segment's start and can omit only an end. Drawing
  tip to root makes every shared node an end: the node a piece shares with
  the next, and the first node a child shares with its parent.
- The end is kept, not omitted, whenever nothing else draws that node in
  this frame: a root chain; a chain whose parent reference does not
  resolve; and a run that owns its first node because the run before it in
  the chain has been retired.
- `rasterize` returns for fewer than two points
  ([core/render/plot/raster.h (lines 555-565)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/raster.h)). A chain with one visible node is
  drawn as a single point.
- The frame-time half is used only on a flat sampling surface.
- Omitting an end under `open_geodesic` is compiled out today. Part B adds
  it as a new `RasterConfig` value, so MindSplatter's instantiation is
  unchanged.

## 6. Part B: `Plot::Polyline`, column-time half

On the spinning display each column is lit at its own time. Three effects
hand-roll a loop over `Plot::ColumnChainDraw` today. Two of them, MindSplatter
and Fishbowl, move their sources and use geometry callbacks. The third,
`HopfFibration::render_timed_trails`, draws static sources with a timed
shade, which is this case.

- The column-time half of `Plot::Polyline` is the static-source loop, in
  core. HopfFibration moves onto it, qualified by a device A/B in ms.
  MindSplatter and Fishbowl keep their loops.
- To keep HopfFibration bit-identical the shared loop keeps what its loop
  does today: a reach of `spin + 2π/W` ([effects/HopfFibration.h (lines 448-449)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/effects/HopfFibration.h)),
  `begin_chain(points, flush)` for a chain that fits one chunk (`:491`), and
  the coordinate form of the shade callback, `(head, coordinate, time)`
  (`:460-463`), beside the endpoint form. Its fade, retired tail and staging
  stay callbacks of the effect. Its loop never plots the tail node
  (`:498`), so the root-point rule of section 6.1 is an option the caller
  turns on.
- It requires of the pipeline what the HopfFibration loop does
  ([effects/HopfFibration.h (lines 207-217)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/effects/HopfFibration.h), `:504`): a timed pipeline with
  `sweep_arc()` and `pose_table(canvas)`, a screen sink for the point route,
  and `SweptEdgeCull`.

### 6.1 Geometry

Every written node is static in source space, including the nodes of an
edge being grown. Frame-start and frame-end world positions differ only by
the pose, so:

- `end_to_start` is the known rotation between the two poses. It is valid
  for any rotation pose table.
- Short edges take the point route (`plot_steady_edge`); the rest batch into
  column-walk chunks. Steered hops are about one pixel and take the point
  route. Planned hops are leaf spans and are often longer.
- `reach` is the pose sweep plus one column, `spin + 2π/W`.
- No geometry callback is used.
- **Pieces.** A chain is staged in pieces, as in section 5.2. The source,
  start and world positions of one piece must fit scratch; HopfFibration
  stages a whole chain and asserts it fits one chunk (`:452-455`), which a
  1,024-node chain does not. A piece after the first continues with
  `begin_chain(0, …)`.
- **Shared nodes.** Chains are submitted tip to root. Both routes omit an
  edge's end vertex ([mesh.h (lines 592)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/mesh.h)), so a node shared with the next piece or
  with a parent is plotted once.
- **Root nodes.** A chain's last node is dropped by the end omission. Where
  nothing else draws it this frame (the cases of section 5.2), it is
  submitted as a single point through `PointRoute::plot`
  ([point_route.h (lines 139-145)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/point_route.h)). `ColumnChainDraw` keeps its route private
  today ([column_chain.h (lines 130-133)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/column_chain.h)); it gains an accessor.
- **Other world stages.** The rigid route above is the fast path.
  `ColumnChainDraw` traps on world stages that are not pose tables
  ([column_chain.h (lines 60-62)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/column_chain.h)). For those the stroke stages its own vertex span
  and edge list and calls `draw_forward_columns`
  ([core/render/plot/column_forward.h (lines 327-328)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/column_forward.h), `:622-683`), which takes
  static vertices, a chained flag and a timed shader, and evaluates geometry
  and shading at column times.

### 6.2 Which edges are submitted

For a frame from `t0` to `t0 + 1`, an edge is submitted when its earlier
birth is before `t0 + 1` and its later death is after `t0`. It carries the
growth gate when its later birth is after `t0`.

- This covers edges born wholly inside the frame, edges that die inside it,
  and edges with one dead node.
- Neither route skips zero-alpha samples, and the sink has no alpha-zero
  exit ([core/render/filter/pipeline.h (lines 643-652)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/filter/pipeline.h)). Gated edges are only those
  that straddle the frame: a few hops per tip.

### 6.3 Growth gate

The shade callback receives `time`, the frame fraction in [0, 1], and the
interpolation `s` between the edge's two submitted vertices. Edges are
submitted tip to root, so `s` runs from the later node to the earlier one:

```
t        = t0 + time
birth(s) = lerp(birth_later, birth_earlier, s)
alpha    = 0                      where t < birth(s)
```

- The visible end of a growing edge moves continuously with column time.
- The point route plots one sample per lattice point, so on a one-pixel hop
  the gate turns whole samples on in birth order.
- Births are read from the chunk's per-vertex attributes.
- **Precision.** Both routes shade a sample once and splat that color into
  the neighbouring columns; at the arm seam they shade the taps separately
  ([point_route.h (lines 262-280)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/point_route.h), [column_taps.h (lines 141-170)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/column_taps.h)). A gated sample can
  therefore light a column before its birth by up to `1 / (W/2 − dx)` of a
  frame, where `dx` is the sample's projected motion in columns per frame
  ([point_route.h (lines 641-718)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/point_route.h)). That is 0.43 ms for a stationary sample and
  0.48 ms at 14 columns per frame, about 0.05 px of growth at the fastest
  preset. The guarantee is stated to that bound; no per-tap path is added.
- The point route also approximates projected motion to a geometric
  tolerance ([point_route.h (lines 35-50)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/plot/point_route.h)), so a match with a per-column frozen
  reference holds to that tolerance, not exactly.

### 6.4 Fade

Alpha is the block's fade curve of `(t − birth(s)) / life`, evaluated in
the same callback, with the run's life.

## 7. Part C: `SDF::Polyline`

Scan adds what a one-dot stroke cannot: stroke width and taper, and a glow
falloff from the distance value.

No new rasterizer is needed. `Scan::rasterize` scans any SDF shape at column
time. What is missing is a minimum-distance union over a run of arcs;
`SDF::Polyline` in `core/render/sdf/shapes.h` is that shape.

`Scan::RingGroup` is not the model. Its row intervals come from one covering
ring, which works for near-coplanar rings ([scan/shapes.h (lines 936-958)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/shapes.h)), and it
plots each slot separately (`:1047-1050`).

### 7.1 The shape

`SDF::Polyline` holds up to `MAX_LINES` members. Each is an `SDF::Line` with
a weight in [0, 1] and up to two clip planes, about 144 B. Scratch less the
column basis bounds `MAX_LINES` at about 89; the row span buffers live in
scratch B and cost `3 · MAX_LINES · 8` B ([scan/raster.h (lines 1005-1012)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/raster.h)).

| Contract member | `SDF::Polyline` |
|---|---|
| `get_vertical_bounds` | Rows spanning every member's cap band. |
| `get_horizontal_intervals` | The merged cap intervals of the members that reach the row. |
| `bounding_cap`, `moved` | One cap enclosing the group. These are opt-in contracts ([scan/raster.h (lines 1299-1311)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/raster.h)); `moved` returns the same proxy type as `swept`. |
| `swept(arc)` | A proxy that refers to the members' caps, swept by the arc. |
| `distance` | The result of the member with the largest contribution, or a miss. |
| `REJECT_MARGIN`, `arc_stretch`, `report_stretch` | Those of `SDF::Line` (`sdf/common.h`), so the scan can certify clear blocks near the poles. |

- **Member distance.** A member's distance is its line distance, or, for a
  clipped member, the larger of its line distance and its distance to each
  clip plane. A probe beyond a clip plane is therefore outside the member,
  and the value is still a lower bound on the distance to what the member
  draws.
- **Contribution.** A member's contribution at a pixel is its stroke
  coverage, `quintic(−dist / size)`, times its weight. The winner's full
  result is kept, so the scan computes the winner's coverage as usual.
  `SDF::Union::distance_mixed` already selects by coverage
  ([sdf/csg.h (lines 213-225)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/csg.h)).
- **Miss.** Where no member has a positive contribution, the result is the
  smallest member distance over the members of positive weight, clamped to
  be non-negative. It is a valid clearance for the scan's block test
  ([scan/raster_support.h (lines 348-391)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/raster_support.h)).
- Minimum signed distance is not the rule for covered pixels. `SDF::Line`
  returns the segment distance less the thickness ([sdf/shapes.h (lines 567)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/shapes.h)), so
  with unequal thickness a wide member's dim edge would beat a narrow
  member's core.
- With equal thickness, equal weight and no clip planes, the largest
  contribution is the smallest distance, and the shape agrees with
  `SDF::Union` wherever a member covers the probe.
- **Fast paths.** The scan reads only `dist` and `size` for coverage
  ([scan/raster.h (lines 549-552)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/raster.h), `:591-592`). No stroke fast path assumes a true
  signed distance.
- **Bounds cost.** On the lit-cap path the scanned area is the whole group
  cap, and each pixel tests every member's cap. A group is a short run of a
  chain so that this cap is tight.
- A member whose cap axis is near vertical yields no horizontal cull and
  forces full-width rows ([sdf/shapes.h (lines 603-605)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/shapes.h)). The `single` and
  `bipolar` layouts root at the poles.
- The result's registers carry the winner's index. The shader recovers the
  arc parameter along it as `Scan::Line::draw` does
  ([scan/shapes.h (lines 345-352)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/scan/shapes.h)), one `atan2` per pixel. The register table in
  `core/render/sdf/common.h` gains a row for the shape.
- `sdf_max_spans` is specialized to `MAX_LINES`; the default is 32.
- The scan holds a shape's swept proxy by value. The polyline's proxy is a
  reference to caps kept in scratch, so no table lands on the stack. Scratch
  sizing counts the members, the proxy and the column basis, and is checked
  by a `static_assert`.

### 7.2 Members and time

`distance` has no time argument, so a member's weight is fixed for the
frame.

- A member's weight is the largest alpha `fade_alpha` gives it anywhere
  along it at any time in the frame. Every fade curve is monotone, so this
  is one evaluation per member, at its youngest point at the frame start. It
  is 0 only when no part of the member is visible in the frame.
- The weight decides which member a pixel belongs to. It approximates
  brightness; it is not the pixel's alpha.
- The shader evaluates the growth gate and the fade at each pixel's column
  time and position, as in sections 6.3 and 6.4.
- A member is **growing** in a frame when its later node is not born by the
  frame start. It is its own one-member draw in that frame, with the growth
  gate in its shader. It is drawn with its group from the first frame that
  starts after that birth.

### 7.2a Scan data in the pool

Nothing about a Scan stroke is kept in a table of its own, and nothing
about a written member is worked out again. What the stroke needs is
written into the pool with the nodes, once.

**Which blocks.** A block is drawn by Scan when `BranchingParams::stroke`
is Scan at the moment it is written. That is stored in the block's Scan
flag, so every run of a build, of every generation, is on one stroke for
its whole life. A Scan chain is cut into runs of at most `SCAN_RUN`
members, evenly, where a Plot chain is cut at 64 nodes. A Scan run is one
**group**.

**What a Scan run stores**, beyond a Plot run:

| Data | Size | Contents |
|---|---|---|
| Member values | 6 B per node | The node's own latitude (16-bit). For the member that ends at the node: the azimuth of its bounding cap's axis (16-bit); its arc length, as an 8-bit count of the run's arc unit; and a flag set when its latitude turns inside it. |
| Group record | 12 B per run, ahead of its nodes | The latitude band and bounding cap of the whole run (10 B); the arc unit code (8-bit, a power of two); the number of joined entries reserved (8-bit). |
| Joined entries | 2 B per entry, after the group record | One per child the run can join. The run reserves only as many as it can use. |

- **Why these values.** Building an `SDF::Line` from two points takes
  inverse-trigonometric calls for the arc length, the two endpoint
  latitudes, the arc's peak latitude and the cap axis's azimuth
  ([sdf/shapes.h (lines 484-546)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/shapes.h)). The stored values stand in for those results.
  The rest of the line is cross products of the two positions.
- **One latitude per node.** A member's two endpoint latitudes are its two
  nodes' latitudes, and each node is shared by the members on either side
  of it. A fork that does not own its first node reads that node's
  latitude from its parent run, which is on Scan too.
- **Latitude that turns inside a member.** An arc can bulge toward a pole
  past both its endpoints ([sdf/shapes.h (lines 511-528)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/shapes.h)). The flag marks such a
  member, and its band is widened on that side by half its arc length.
  That bounds the bulge: the endpoint nearer the turning point is within
  half the arc of it, and latitude changes no faster than arc length. No
  peak latitude is stored or computed. The bound is loose away from the
  poles and reaches 2.3 px for a 0.1 rad member that crosses a pole.
- **Arc length in 1 B.** The arc length sets the member's cap radius and
  the scale of the shader's arc parameter; `distance` reads it only to
  detect a degenerate arc ([sdf/shapes.h (lines 570)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/core/render/sdf/shapes.h), `:577`). It is stored as a
  count of the run's arc unit, chosen when the run is written so that its
  longest member fits in 8 bits, and is within 1/255 of that longest
  member of the true length.
- **Thickness is not stored.** `line_width` is blended on every frame of a
  transition, so nothing cached may contain it. The band margin is an
  addition. The cap's cosine and sine come from the half-angle of the
  endpoints' dot product and the sine and cosine of the thickness, which
  are computed once per generation per frame.
- **Rounding.** A node's latitude rounds to nearest, and a member's band
  is widened by one latitude quantum on each side, 0.002 px. The arc
  length rounds up. So a member's bounds built from the stored values
  contain the bounds built from its nodes.
- **How many joined entries.** In a plan build every fork is known before
  the block is written, so a run reserves one entry per fork of the build
  that starts on it. The last run of a chain that can split adds its
  apical child count, and a relay leader's adds one for the graft. A fork
  with no children reserves none. A steered chain is reserved before its
  children exist: its last run reserves the apical child count when the
  tip can split, and each of its runs reserves a fixed number for side
  shoots, one to start. Every count is cut to the join limit of section
  7.4.
- **When they are written.** For a plan, in the build, with the nodes. For
  a steered chain, as each hop is written; its group record widens with
  each hop.
- **Joined children.** When a Scan run is written as the child of another
  run, an entry naming it is written into the parent group's list, if a
  reserved entry is free: a run index for a fork in the same block, a block slot for
  a child block. The entry is checked when used: it counts only while the
  child resolves and its parent reference names this run and node. Stale
  entries are skipped, not removed.
- A full 116 B line per member is not stored. The 1,761 nodes of Relay
  Cascade at its authored 2 seeds would take 204,000 B.

What a frame does for the Scan stroke:

1. Walk the blocks. For each Scan run, test its group's latitude band,
   widened by the thickness, against the board's clip band. A board draws
   its own band of rows, so most groups are skipped here with two
   comparisons.
2. For a group that is visible, expand its born members into scratch:
   positions from the nodes, the stored values, and cross products for the
   plane and end normals. No trigonometry.
3. Add the first member of each joined child that is born and no longer
   growing.
4. Evaluate weights only if the group has joined members. Without them all
   members belong to one chain, and coverage alone decides ownership.
5. Scan the group.

- Which members are born, growing or dead is read from the births as the
  run is walked. No state records it, and no event marks it.
- A growing member is built in scratch for the frames it grows and drawn on
  its own.
- The group's stored cap covers the whole run, so while a run is still
  growing the cap is larger than what is drawn.
- The per-frame cost is two comparisons per group, plus an expansion per
  visible member that is arithmetic only. The scan's per-pixel distance,
  with its `asinf`, is the larger cost by far.

### 7.3 Width and glow

A Scan stroke pixel is shaded only where the signed distance is negative,
with a quintic falloff to the band edge. Nothing is plotted outside the
member's thickness.

- A member's thickness is the glow radius, not the line width. It is
  constant along a chain: `width_taper` sets it by generation.
- The radius is at least 1 px of row pitch. At that floor the shader's
  profile is flat across the band, and a narrower authored width lowers
  brightness, not the profile's width. A core narrower than the band is
  drawn only when the radius is above the floor.
- The quintic satisfies `q(u) + q(1 − u) = 1`. So for a flat profile on a
  stroke parallel to the rows, the coverage summed across a 1 px band is
  constant wherever the line falls between rows. At 0.75 px it swings
  between about 0.42 and 1.0.
- `line_width` is the half-width in pixels; 1 px is `π/144` rad. The
  presets and the slider keep their numbers: the default 2.4 is 2.4 px.
  The workbench's half-width is `line_width · 0.0042` rad today, so its
  ribbons become 5.2 times wider when the page converts at `π/144`.
- The workbench's shrink of width with age ([branching_scene.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_scene.js#L131-L133))
  applies in the shader, above the floor.

### 7.4 Grouping

- A group is the members of one Scan run that are born and not growing,
  plus the first members of its joined children. `MAX_LINES` is `SCAN_RUN`
  plus the join limit.
- **Adjacent draws.** Two consecutive draws of a chain, whether groups or
  one-member draws, share a node. The plane that bisects the chain's turn
  there clips every member of either draw whose cap reaches the plane, not
  only the two that meet. Members of one chain have the same radius, so
  each side of the plane is nearer its own draw and the clip leaves no gap.
  A point on the plane belongs to the earlier draw. The plane is a cross
  product of the three nodes around the turn, computed when the group is
  expanded.
- **Fork joins.** A child's first member is drawn in a group of its parent
  once it is no longer growing, provided the child is in the parent
  group's joined list. It joins the group
  holding the parent member that ends at the fork node. For apical children
  that is the parent's last member.
- The joined member leaves the child's own first draw. The bisector plane
  at the child's second node clips the child's members on either side of
  it. The contribution rule shares the fork's pixels between parent and
  child.
- **One level.** Only a chain's direct children join its groups. A joined
  member does not bring its own children; they join the child's group.
- **Overflow.** A group joins at most the join limit of children, and a
  steered run at most the side shoots it reserved for. The rest are not
  joined and overlap. The limit and the side-shoot reservation are set in
  Part C, from a device capture of junctions. The limit bounds
  `MAX_LINES`; it costs no storage in runs with fewer children.
- **Guarantee.** Within a group no pixel is shaded twice. Elsewhere strokes
  overlap and blend source-over: between groups that are not adjacent; at a
  fork whose child is growing or is not joined; between chains that meet
  without being parent and child, such as roots that share a pole or a
  `cage` vertex; between self-touching parts of `dragon` and `levy`; and,
  for the length of a preset transition that changes the stroke, between
  the old tree and the new.
- **Simplification.** A member may span several hops where both hold: the
  chain stays within a stated fraction of a pixel of the member's arc, and
  the hops' births stay within one column time of a linear interpolation
  between the member's ends. The choice is stored in the node's member-end
  flag and never changes once set. For a plan it is made in the build. For
  a steered chain the member being grown stays open; when the next hop
  would break a tolerance, the node before it becomes a member end. Fork
  nodes are always member ends. Until Part C sets the tolerances, every
  node is a member end.
- **Selection.** The preset's `stroke` field sends the whole tree to
  `SDF::Polyline` or to the Plot stroke. There is no generation threshold.
  A motif whose leaf spans are shorter than the band radius, such as `koch`
  at four levels (0.9 px spans), is not resolved by the Scan stroke; such a
  preset is authored on Plot. During a transition that changes the stroke,
  Scan blocks are drawn first and Plot blocks over them.

### 7.5 Not adopted

- A new fused rasterizer. `Scan::rasterize` already does the scan.
- Nested binary `SDF::Union`. Its arity is fixed at compile time.
- `Scan::Line` per segment. Each draw runs its own bounds pass and scan, and
  adjacent segments double-plot at their shared cap.
- A separate group table and member cache. They need their own capacity,
  their own reclamation, and an event each time a member stops growing.
- A fixed 20 B group record and 8 B of member values per node. `vicsek`
  and Relay Cascade at 16 seeds would need about 227,000 B on Scan, more than
  the arena can give the pool.
- Short runs without a stored band and cap. It saves 10 B a run, and
  works the cap out again in every frame the group is visible.
- A mixed tree: low generations on Scan, the rest on Plot. Ruled out by
  the owner. A tree has one look; a glow belongs on every branch or none.
- Merging forks only when parent and child are close in alpha. Their lives
  differ by `fork_ttl`, so a merged fork would later unmerge, and each
  change moves the overlap's brightness from the source-over sum to the
  union's single value.
- A weight sampled at the member's midpoint. A member can be dead there and
  visible near its later end.
- Per-column bucketing of all segments each frame.
- A noise backdrop layer. `show_noise_field` stays a workbench view setting.

Part C starts after the Plot stroke has a device capture (section 11).

## 8. Part D: effect and workbench parity

- **Effect.** One file in `effects/`, holding a `BranchGrowth`, a preset
  table of `BranchingParams`, its arena split, and the stroke halves
  selected as MindSplatter selects its own
  ([effects/MindSplatter.h (lines 632-638)](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/effects/MindSplatter.h)). A thin version with one preset lands
  with Part B.
- **Stroke.** `BranchingParams::stroke` is an enum, `plot` or `scan`, set
  per preset. Until Part C lands the effect draws every block on Plot. The
  workbench gains the field as a control and exports it; its ribbon
  renderer draws both the same way.
- **Export.** The workbench export emits enum tokens in place of strings
  (`.growth_mode = "continuous"` today, [branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L1165)) and a
  palette identifier the engine maps, so that a pasted record compiles
  unchanged. `BranchingParams` field names equal the export's, and the
  export writes fields in the type's declaration order, which follows the
  project's public-first layout. The five view-only fields
  (`compare_noise`, `show_wireframe`, `auto_rotate`, `show_noise_field`,
  `show_tips`), `space` and `fade_enabled` leave the export. The export
  changes with the bridge, when the C++ type exists.
- **Preset owner.** The workbench's preset table is the source. The
  effect's C++ table is the export of it.
- **Presets.** Of the 14 workbench presets (`BRANCHING_PRESETS`,
  [branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L315)), the five instant presets are removed: `tesla`,
  `dragon`, `koch`, `levy` and `seafan`. Nine remain: `storm`, `relay`,
  `tendrils`, `cesaro`, `meander`, `vicsek`, `romanesco`, `lichtenberg` and
  `mycelium`. Two of them lose a removed option: `cesaro` and `vicsek`
  (cellular noise). `line_width` is in pixels for all.
- The `dragon` and `levy` motifs stay as options; no remaining preset uses
  them. `koch` is used by `cesaro` and `vicsek`.
- **Workbench removals.** These leave the page, the parameter tables and
  the sanitizer:
  - The `instant` growth mode ([tools/branching.html](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/tools/branching.html#L144)), its five
    presets, and the controller's branches on it
    ([branching_controller.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_controller.js#L309), `:380-382`, `:453`, `:570`, `:648`,
    `:689`, `:738`).
  - The `fade_enabled` switch. The nine remaining presets all have it on.
  - The `space` option.
  - The `white`, `value` and `cellular` noise types. `cesaro` and `vicsek`
    move to a remaining noise type in the same change, as a placeholder;
    their tuning happens on the engine code.
  - The `max_active_tips` slider's upper limit comes down from 1,024 to
    512.
  - The tests that cover what is removed change in the same change:
    [tests/branching_sim.test.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/tests/branching_sim.test.js), [tests/branching_noise.test.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/tests/branching_noise.test.js) and
    [tests/branching_scene_controller.test.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/tests/branching_scene_controller.test.js).
- **Workbench on WASM.** After Part A the page drives `BranchGrowth`
  through a dedicated bridge class with its own tooling arena, separate from
  the engine arena, as `solids.html` does ([README.md](https://github.com/woundedlion/pov/blob/c196ce16c18ced26e14d8cd3d3b69443f20ee09e/README.md)).
  - The page keeps its three.js ribbon renderer, which draws from segment
    arrays ([branching_scene.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_scene.js#L314-L327)).
  - **Export.** The bridge exports one segment per visible edge: an edge
    whose earlier node is born and whose later node is not dead. The growing
    edge is cut at the current time, with its attributes interpolated to
    the cut. A segment carries its two positions; the birth at each end;
    its run's life and fade curve; and the generation, energy, noise value,
    depth norm and root hue. The bridge also exports the simulation time,
    the head of every growing chain as a tip marker, the segment and tip
    counts, and a geometry revision.
  - **Ribbon shader.** It computes life from uniforms and uses one birth
    per segment today ([branching_scene.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_scene.js#L115-L119)), and shows a segment
    of negative age at full brightness. It changes to read the exported
    births, life and fade curve.
  - **Phantasm mode.** It samples the three.js scene and takes nothing from
    the simulator ([branching_phantasm.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_phantasm.js#L24-L71)). Its capture is refreshed
    on every step in which a segment is visible; today that refresh tests
    the global `fadeEnabled` ([branching_scene.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_scene.js#L429-L440)).
  - **Backdrop.** The noise backdrop shader previews the JavaScript noise
    ([branching_noise.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_noise.js#L525-L641)). It is fed from the engine's field
    through a bridge call that fills a small texture, so that it shows the
    field the branches are steered by.
  - **Controller.** The bridge provides what `branching_controller.js`
    uses: noise phase get and set, `regrow`, `set_params` and the stats. A
    structural edit calls `regrow`; other edits call `set_params`, as only
    structural edits regrow today
    ([branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L1396-L1409)).
  - The comparison pane needs two simulator instances in the tooling arena.
  - **What is deleted.** The simulator class and the growth half of
    `branching_noise.js`, with their tests. The parameter tables, presets,
    sanitizing and the export ([branching_sim.js](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/src/workbench/branching/branching_sim.js#L145-L240), `:315`,
    `:1056-1187`) move to a kept module that the scene and the controller
    import. The entry for the page in [tests/unloaded-modules.json](https://github.com/woundedlion/daydream/blob/aea68f26d2665e744b0cf016df7e8b393291cfd2/tests/unloaded-modules.json), which
    names the three test files, is updated. So is the README's statement
    that `branching.html` implements its geometry in JavaScript.
- **Tuning.** Growth and steering are tuned on the workbench ribbons once
  the bridge exists. Width, glow and fade are tuned on the device, after the
  strokes that draw them.

## 9. Decisions and unknowns

Settled by the owner, 2026-12-07 and 2026-12-08:

| Topic | Decision |
|---|---|
| Sizing load | Relay Cascade with 16 seeds. |
| Storage | Compact and stateful: mutated each frame, never rebuilt, sized to fit the persistent arena. |
| Plan building | In one call at its trigger. Never spread over frames. |
| `instant` mode | Removed from the engine and the workbench, with its five presets. |
| Scan stroke state | Nothing about a Scan group is assembled again each frame. |
| Volume space | Removed from the engine scope and from the workbench. |
| Noise types | The OpenSimplex2 family only; the vendor switch stays. |
| Noise animation | Drift along the engine's 32-unit noise loop, at `noise_speed · (1 + noise_drift)`. |
| Steering gradient | The engine's gradient; presets re-tuned on the workbench. |
| Scan stroke | Part of this work, as `SDF::Polyline` through `Scan::rasterize`. |
| Stroke choice | Plot or Scan for the whole tree, selected per preset. No mixed mode: a tree has the same look on every branch. |
| Line width | `line_width` is the half-width in pixels, with the presets' numbers unchanged; the Scan band is the glow radius, at least 1 px. |
| Fork joins | Merged from the frame after the child's first segment is born; pixels shared by brightness. Direct children only; the number per group is decided after the Part C capture. |
| Preset changes | Never clear the display. Structural fields snap at the end of the transition. |
| Life and fade curve | Stored when written; a preset change does not alter what has grown. |
| Plan hops | Cut to 0.1 rad when written. |
| Fork admission | At the fork's start time. |
| HopfFibration | Moves onto the shared column-time stroke. |
| View-only fields | All five dropped from the engine type and the export. |
| Workbench | Switches to the WASM build, before the preset work. |
| Fade | Every branch fades. `fade_enabled`, release and `release_seconds` are removed from the engine and the workbench. |
| Structural commit | Old tips stop at the hop they are on; chains that have not started are marked dead. |
| Build size | At most 255 runs and one scratch arena; forks beyond that are dropped and counted. |
| Scan data | Stored in the pool with the nodes: 6 B per node, and 12 B per run plus 2 B per joined child it can use, in Scan blocks. No group table, no member cache. |
| Pool size | At least 147,456 B; raised to what the effect's own storage leaves, so that Scan presets fit at 16 seeds where they can. |
| Tip capacity | 512; `max_active_tips` and its slider are limited to it. |
| Speed | A hop takes at most 16 s. |
| ITCM | No pins; decided after a device profile. |

Engineering choices that follow from those, taken unless the owner objects:

| Topic | Choice | Reason |
|---|---|---|
| Pool | One byte pool of blocks with a handle table, in place of a table per record type. | Blocks, runs and nodes peak on different presets (section 4.4). |
| Stroke at a preset change | Stored per block when written. The old tree fades on its own stroke while the new one grows. | Life and fade curve are kept the same way, and a Plot block has no Scan data to be redrawn from. |
| Steered chains | Reserved in full at admission. | Blocks are appended behind them while they grow. |
| Run length | 64 nodes for Plot runs. | A five-level `lightning` main run is 33 nodes. |
| Birth resolution | Run starts at 1/256 frame within a 16 s block window; hop times as 8-bit counts rounded on the running total. | The growth front stays within 0.02 px of its true place. |
| Pool full | Compact, then drop forks, then drop the spawn. Nothing visible is removed for room. | Branches end on their own. |
| Growth gate precision | `1 / (W/2 − dx)` of a frame: 0.43 to 0.48 ms. | A moving sample's splat is wider than one column. |
| Noise backdrop | Workbench only, fed from the engine's field. | It would otherwise preview a field the branches no longer use. |

Still unknown, each resolved by the stage named:

| # | Unknown | Resolved in |
|---|---|---|
| 1 | Pool bytes, blocks, tips and events per preset on the engine's own simulation, and so the capacities and the arena split. Section 4.4 has figures from the workbench simulator; the engine's rules differ. Counted again after the presets are re-tuned and after Part C fixes `SCAN_RUN`. | Parts A, D and C, host count |
| 2 | Whether the largest build or wave fits one frame. Noise evaluations per build per preset from the host, times the device time of one OpenSimplex2 sample, probed on the bench image, plus the slerps and writes. A preset that does not fit is re-authored. | Part A, host count and device probe |
| 3 | Frame time for about 10,000 edges through the column walk. MindSplatter draws 13,376 edges on this path, in chains of at most 9 points. | Part B, device capture |
| 4 | Compaction cost when it runs, and the worst frame of a build and a compaction together. | Part A, device capture |
| 5 | Flash added by FastNoiseLite's fractal and domain-warp code, measured on the bench image. | Part A |
| 6 | Flash and ITCM size of the new `rasterize`, column-chunk and walker instantiations. | Part B |
| 7 | `SCAN_RUN`, the join limit per group and the side-shoot reservation of a steered run, and so `MAX_LINES`, below its bound of about 89; the device time to expand a visible member; the simplification tolerances; and the cost of full-width rows for members near the poles. | Part C, device capture |
| 8 | Which presets are authored on Scan. Scan draws every generation: 256 members for a `koch` root of `cesaro`, whose short spans the band may not resolve, and 2,293 one-pixel members for `tendrils` at its authored 3 seeds before simplification. | Part C, device capture |
| 9 | Pool bytes on Scan, counted on the host in place of the estimates of section 4.4, including the joined entries actually reserved. If the pool that unknown 11 allows does not cover a Scan preset at 16 seeds, whether Scan presets take a lower seed limit. | Part C, host count |
| 10 | Whether a member born inside a frame, which cuts the previous member's cap flat at the growth front, shows on the device. | Part C, device capture |
| 11 | The effect's own persistent storage, and so `POOL_BYTES`: the pool takes what is left of 214,016 B, and no less than 147,456 B. Covering every Scan preset at 16 seeds needs the effect to stay within about 18,000 B. | Part B, thin effect |

## 10. Verification

Tests assert properties, not pinned output. Bit-identity checks verify pure
refactors only. `fade_alpha` is in core, so the Part A rows that read alpha
need no stroke.

| Stage | Checks |
|---|---|
| Part A, order | Same seed and parameters give the same tree whatever the order tips are visited in, including with equal event times. Events are processed in non-decreasing time, an end before a start at equal times. No event is processed while an earlier one is unposted. Block serials do not depend on the frame rate. |
| Part A, storage | A node's unpacked position is within the quantization bound of the position it was built from. A node's decoded birth is within half its run's time unit of the birth it was built with, at any place in the run. No fork starts before its parent node's decoded birth. No table exceeds its capacity. Births along a chain do not decrease. A node's block slot, run index and node index do not change while it exists. A block's retired runs are always a prefix of its runs. A steered chain never writes outside its reservation. Compaction preserves every live node and every reference. A parent reference to an ended block or a retired run does not resolve. A frame in which nothing grows, dies or ends leaves the pool and the handle table unchanged. |
| Part A, growth | A motif's main run starts and ends on the span's endpoints. An apical split with room for `n` children gives the geometry of an `n`-child split. A plan is complete when the call that triggers it returns. With `animate_noise` on or off and no table full, doubling the frame rate in a steered mode leaves node positions unchanged and birth times in seconds equal within the time unit. No hop takes longer than the block window. The noise offset stays within the loop radius. |
| Part A, lifecycle | No run is retired while any part of it is visible in the current frame. A growing chain is never retired, and a scheduled chain is marked dead only when refused or cancelled. A dead run draws nothing. Every block ends within its longest life of its last birth. A full pool drops spawns and counts them, and growth resumes when room appears. After a structural commit no tip of the old values writes a node past the hop it was on. |
| Part B, frame-time | MindSplatter output bit-identical across the extraction. Clip-banded draws equal the unclipped draw restricted to the band. A chain drawn in pieces equals the same chain drawn in one piece. Every visible node is plotted exactly once, including root nodes, one-node chains, and fork nodes whose parent does not draw them. The visible length of a growing edge increases with the frame time. |
| Part B, column-time | HopfFibration output bit-identical across its move. At zero spin, a tree with no growing chain differs from the frame-time stroke by at most one antialiasing step per pixel, a bound fixed in the test before it is run. Under spin, a settled branch matches the per-column frozen reference to the point route's geometric tolerance. No sample is lit before its birth by more than the bound of section 6.3. The visible length of a growing edge is continuous across a frame boundary. A pipeline with a non-rotation world stage is drawn at column times. |
| Part C | A one-member `SDF::Polyline` of positive weight with no clip plane equals `SDF::Line` in bounds and in distance. With equal thickness and weight and no clip planes, a two-member polyline agrees with `SDF::Union` of the same lines at every probe a member covers. A polyline's bounds contain every member's. A member of weight 0 wins no pixel. A probe beyond a member's clip plane is not covered by that member. A probe that no member covers is a miss, and the miss distance never exceeds the true distance to the nearest covered point. Within one group no pixel is shaded twice. No pixel is lit before its birth by more than the bound of section 6.3. No group contains a growing member or more than `MAX_LINES` members. A member expanded from its stored values has the distance of the member built fresh from its nodes, and bounds that contain the fresh member's. They exceed them by at most two latitude quanta and one arc unit, or, on the side where the member's latitude turns inside it, by at most half its arc length. A run never holds more joined entries than it reserved, and reserves no more than the join limit. Stored values do not change when `line_width` changes. A group record's band and cap contain every member of its run. A stale joined entry adds no member. A frame in which no hop is written changes no Scan data. A group outside the clip band expands no member. A member end, once set, stays set. For a flat profile on a stroke parallel to the rows, coverage summed across a 1 px band is constant as the line moves between rows. |
| Device | One pinned capture per stage from the column-time half on, on the effect's heaviest preset, reported in ms and KB. A/B for MindSplatter and for HopfFibration. After Part C, a capture of the whole preset cycle: no new spills within the first cycle. |

New tests are wired into CI with the stage that adds them.

## 11. Order of work

1. Workbench: the removals of section 8 with their tests; `cesaro` and
   `vicsek` moved to a remaining noise type; `line_width` read as a half-width in pixels, with the
   ribbon renderer converting at `π/144` rad per pixel.
2. Part A with its property tests and `fade_alpha`; a first host count for
   unknowns 1 and 2; the noise probe and flash figure on the bench image;
   the verdict on whether each preset's largest build fits one frame.
   Blocks carry the Scan flag, and Scan blocks their layout, with every
   node a member end; no stroke reads them yet.
3. Workbench bridge: the parameter module split out; the page drives the
   engine simulation and draws its exported segments; the ribbon shader,
   Phantasm refresh, backdrop and controller change with it; the export
   emits the C++ record; the JavaScript simulator and its tests are
   deleted; growth and steering re-tuned.
4. Part B: the extraction, both halves, HopfFibration moved, and the thin
   effect; device capture.
5. Part D presets; host count repeated on the tuned presets; capacities
   set; fade tuned on the device.
6. Part C, with `SCAN_RUN` set against the frame time the captures leave;
   simplification tolerances set; width and glow tuned on the device.
7. Final qualification: capacities and scratch rechecked, and a device
   capture of the whole preset cycle.
