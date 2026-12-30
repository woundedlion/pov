# Branching on the sphere

Use the [branching workbench](https://woundedlion.github.io/daydream/tools/branching.html)
to design a [ForkFest](effects.md#forkfest) preset. A **root** starts a tree.
Its growing **tip** follows a path called a **span**. A tip can split when
it reaches the end of a span, and side branches can sprout along the way.

Start with **Stepped Lightning** for a fine, jagged line, **Flow Tendrils**
for smooth growth or **Bioluminescent Hyphae** for a broad, tapering stroke.
Keep **Seed** fixed while adjusting a control. Use **Regrow** to see the
new settings from the start of growth.

| To change… | Adjust… | What to watch |
|---|---|---|
| The number of generations of endpoint splits | **Depth** | At 1 the trunk never splits at its end. It can still grow side branches. |
| The shape of an individual span | **Mid Lvls** | At 0 a free tip follows the field in small steps. Higher values build a fractal path between the endpoints. |
| How often branches sprout along a span | **Mid Fork** | At 0 there are no side branches. Endpoint splits still work. |
| Whether side branches grow side branches of their own | **Fork Depth** | At 1 a side branch cannot fork again. |
| The thickness of each generation | **Engine Stroke**, **Width**, **Taper** | Choose **Scan** for variable width. |

The tables use workbench labels and show the corresponding fields in the
exported [`Animation::BranchingParams`](../core/animation/branch_growth/layout.h)
record. The ranges are the limits of the workbench controls.

## Stroke and color

**Engine Stroke** (`stroke`) chooses how the WebAssembly engine draws each
branch. A geodesic is a great-circle arc on the sphere. A winding branch
consists of many short arcs.

| Stroke | What the engine draws | Width and Taper | Glow |
|---|---|---|---|
| [Plot](../core/render/plot/branch_forest.h) | An antialiased, one-pixel centerline. A sample between pixels shares its light with neighboring pixels. | Ignored, even if the exported record contains values. | Changes opacity along the line. |
| [Scan](../core/render/scan/branch_forest.h) | A band shaded by each pixel's distance from the arcs. | Set the trunk's half-width and how quickly the branches narrow. | Changes brightness and extends the illuminated band. |

One pixel here is a step on the engine's display grid. At 288 × 144, one
vertical step is about 1.26°. Zooming the camera enlarges those pixels on screen.

| Control | Field | Range | Effect |
|---|---|---|---|
| **Width** | `line_width` | 0.5–5 px | Scan half-width of a fresh trunk. Width 2.4 gives a nominal core 4.8 pixels across before glow and edge falloff. |
| **Taper** | `width_taper` | 0–1 | Scan multiplies the half-width by `1 − 0.45 × Taper` per generation. Zero keeps all generations equally wide. |
| **Glow** | `glow_intensity` | 0–1.5 | Boosts opacity up to full brightness. Scan also widens the band and brightens the core. At zero the branch remains visible. |

For example, **Width** 2.4 and **Taper** 0.78 give nominal full widths of
4.8, 3.12, 2.02 and 1.31 pixels from trunk to third generation. Scan keeps
a minimum sampling radius of one pixel. At that minimum it reduces the
opacity of thin strokes to represent narrower branches.

**Palette** (`palette`) picks a four-color ramp. The choices are
Bioluminescent, Arc Plasma, Solar Ember, Reef Coral, Glacier Frost and
Golden Lichen. **Color Mapping** (`color_mode`) chooses a position on that ramp.

| Mapping | Color follows… |
|---|---|
| **Age / Heat** | The fraction of each point's lifetime that has elapsed. |
| **Hierarchy Depth** | The generation's position in the tree, including side forks. |
| **Local Noise** | The field sampled as the branch grew. |
| **Seed Lineage** | The root's starting color, advancing along the ramp per generation and wrapping around. |

## Growth and fade

**Growth Mode** (`growth_mode`) determines when new growth starts.

| Mode | Behavior |
|---|---|
| **Continuous Roots** | Adds a root at each spawn interval and starts one immediately if growth runs out. Cycles through the root layout. |
| **Relay Graft (Tip-to-Root)** | Staggers the initial roots. A designated leader starts a new growth cycle from its final tip while the old path fades. |
| **Wave Burst** | Starts a wave of roots together. Once growth ends, the next wave starts just before the last remaining branch fades out, or immediately if all branches have faded. |

| Control | Field | Range | Effect |
|---|---|---|---|
| **Speed** | `growth_speed` | 0.1–4 rad/s | How quickly a tip travels along its path. A straight quarter-circle takes about 1.57 seconds at speed 1. |
| **Spawn/s** | `spawn_rate` | 0.2–16 | New roots per second in Continuous Roots. |
| **Max Tips** | `max_active_tips` | 16–512 | Caps simultaneous growth. When all slots are busy, the engine can skip new roots or forks. Fading trails can remain visible. |
| **Fade (s)** | `fade_seconds` | 0.4–16 s | How long each point of the trunk remains visible after the tip reaches it. The start can disappear before the tip finishes. |
| **Fork TTL** | `fork_ttl` | 0.25–1 | Multiplies the lifetime at each new generation, including side branches. At 1 all generations have equal lifetimes. |

With **Fade (s)** 4 and **Fork TTL** 0.5, the trunk lasts about 4 seconds,
its children 2 seconds and their children 1 second. Lifetime has a floor
of 0.05 seconds. To lengthen the visible trail without changing the tip's
motion, increase **Fade (s)**.

**Fade Curve** (`fade_curve`) controls brightness over that lifetime.

| Curve | Behavior |
|---|---|
| **Afterglow** | Drops quickly and leaves a dim tail. |
| **Smooth** | Fades slowly at first, fastest in the middle, then eases to black. |
| **Linear** | Loses brightness at a constant rate. |
| **Crisp Tail** | Holds full brightness before fading smoothly. |

## Roots and endpoint splits

**Seed** (`seed`, 0–4,294,967,295) determines the random choices and noise
field. **Seeds** (`seeds`, 1–16) determines the number of roots per wave
or slots in a continuous cycle. **Seed Geometry** (`root_layout`) places them.

| Layout | Starting positions and directions |
|---|---|
| **Bipolar Poles** | Alternate between the north and south poles. |
| **Single Origin** | Radiate from the north pole in different directions. |
| **Equatorial Ring** | Start around the equator, tilting alternately north and south. |
| **Fibonacci Hubs** | Spread roots approximately evenly over the sphere, with seeded headings. |
| **Random Scatter** | Randomize both position and heading. |
| **Polygon Loop** | Join consecutive vertices of a ring. Seeds sets the vertex count, with a minimum of three. Tropism sets the latitude. |
| **Polyhedral Cage** | Trace the twelve edges of an octahedron, independent of Seeds. |

Loop and Cage fix both ends of each initial span. They skip endpoint
splits and use the distance between vertices for the span length. They
can still grow midpoint forks when subdivided. Relay extensions use Span Arc.

| Control | Field | Range | Effect |
|---|---|---|---|
| **Depth** | `max_depth` | 1–9 | Number of generations, counting the trunk. A depth of 3 allows two rounds of endpoint splits. |
| **Branches** | `branches` | 1–6 | Child slots at a split. A subdivided span also has up to `max(1, Branches − 1)` side shoots at an eligible joint. |
| **Span Arc** | `span_arc` | 0.05–2.4 rad | Nominal length before the first split. At 1.57 the endpoints are roughly a quarter-circle apart on a straight path. Fractal bends add travel distance. |
| **Fork Scale** | `fork_scale` | 0.35–1.05 | Scales each child's length relative to its parent. Side shoots use the remaining extent from the fork. |
| **Vel Scale** | `speed_scale` | 0.4–1.15 | Multiplies the parent's speed for each child or side shoot. Below 1, growth slows with each generation. |
| **Angle°** | `branch_angle_rad` | 5–160° | Spread measured from the parent heading. A balanced pair at 30° can diverge by 60°. Export converts degrees to radians. |
| **Skew** | `asymmetry` | −1–1 | Favors one side in angle and, for balanced splits, length. Reverse the sign to switch sides. |
| **Leader** | `leader_bias` | 0–1 | Chance of one longer, nearly straight continuation with shorter lateral siblings at a split. Higher values also narrow the angle of midpoint forks. |
| **Spiral** | `spiral` | −1.5–1.5 | Adds persistent turning. Reverse the sign to curl the other way. |
| **Ang Jit** | `angle_jitter` | 0–1 | Random variation in the spread of children and midpoint forks. In Single Origin it also varies the root headings. |
| **Span Jit** | `interval_jitter` | 0–1 | Random variation in span lengths and in the placement of binary subdivision points. |
| **Prune** | `termination_chance` | 0–0.6 | Chance of skipping extra children from the second round of splits onward, and nested midpoint forks. Preserves the first child of an endpoint split. |
| **Tropism** | `tropism` | −1–1 | Positive values pull growth north, negative values south. In Polygon Loop it moves the root ring north or south. |

**Length and speed compound separately.** If **Fork Scale** is 0.6 and
**Vel Scale** is 0.8, a typical child takes about 0.6 / 0.8 = 75% of its
parent's travel time. The child moves more slowly but finishes sooner.

## Fractal detail and side forks

**Mid Lvls** (`subdivisions`, 0–8) sets how often to replace each span
with smaller pieces. At zero, free tips steer as they grow and can sprout
lateral shoots. Fixed edges trace great-circle arcs. Above zero, the
**midpoint rule** (`midpoint_mode`) sets the shape of each replacement.
Choosing a rule while **Mid Lvls** is 0 also sets it to 4.

| Rule | Pieces per level | Shape |
|---|---:|---|
| **Lightning Bisect** | 2 | Displace the midpoint by a random amount plus field deflection. |
| **Dragon Fold** | 2 | Bend the two halves in alternating directions on the next fold. |
| **Lévy Canopy** | 2 | Repeat the same fold direction on both halves. |
| **Koch / Cesàro Ridge** | 4 | Raise a pointed ridge between two shoulders. Up to four levels. |
| **Flowsnake Meander** | 3 | Bend in opposite directions at 35% and 65% of the span to form an S. Up to five levels. |

At four levels, one Lightning span can contain 16 pieces, Flowsnake 81 and
Koch 256, before adding any forks. The two-piece rules stop at six levels.
The engine limits detail on short arcs and can omit growth when storage
fills. If a tree looks crowded or stops adding fine branches, reduce
**Mid Lvls**, **Branches** or **Fork Depth**.

A span cannot open a new run more than about 16 seconds after it begins,
so long, slow spans can stop early. A subdivided span drops side forks
that would start after that limit and can still split where it stops.
At **Mid Lvls** 0, a steered tip stops at the limit without splitting.

| Control | Field | Range | Effect |
|---|---|---|---|
| **Fork Depth** | `fork_depth` | 0–5 | Maximum number of nested side branches. Zero disables them. Higher orders can also make nested midpoint forks longer and brighter. |
| **Mid Fork** | `midpoint_fork` | 0–1 | Base chance of sprouting at an eligible joint. The engine scales it by fork order and, on subdivided spans, by field coupling. At Mid Lvls 0, controls lateral shoots along smooth free paths. |
| **Mid Disp** | `jaggedness` | 0–0.65 | Sideways displacement relative to the local span length. Larger values make taller ridges and sharper bends. |
| **Roughness** | `roughness` | 0.35–1.15 | Scales relative displacement at each finer level. Below 1, fine bends soften. At 1, they keep their proportions. Above 1, fine detail stands out. |
| **Mid Bias** | `midpoint_bias` | −0.35–0.35 | Shifts a binary midpoint toward the start (negative) or end (positive). In Koch, positive values widen the ridge. Flowsnake uses fixed positions. |

## Noise field

**Noise Basis** (`noise_type`) selects the spatial pattern sampled by the
branches. **Field Coupling** (`steering_mode`) determines what that sample
does to the geometry.

| Basis | Pattern |
|---|---|
| **No Noise** | Removes the field contribution. Seeded jitter, lightning displacement and spiral can still bend the path. |
| **Gradient FBM** | Layers coherent noise at several scales for broad bends with smaller variations. |
| **Curl Flow** | Turns the field gradient sideways on the sphere to produce circulating flow. |
| **Ridged Multifractal** | Emphasizes sharp ridges and valleys. |
| **Domain Warped** | Distorts the sample coordinates before evaluating the field, twisting its features. |

| Coupling | Effect |
|---|---|
| **Curvature / Midpoint Deflect** | Uses the field to turn a smooth tip or move a subdivision point sideways. |
| **Flow-Vector Alignment** | Steers smooth tips toward the local flow direction. On subdivided spans the sideways component drives displacement. |
| **Noise-Gated Forking** | Turns free tips as Deflect does. Field magnitude varies the length and spread of endpoint children, and on subdivided spans also midpoint displacement and the chance and spread of side forks. |

| Control | Field | Range | Effect |
|---|---|---|---|
| **Animate Noise Field** | `animate_noise` | On/off | Moves the field for new growth. Existing paths keep their shape as they fade. |
| **Evolution** | `noise_speed` | 0–3 | Base rate of travel through the noise loop. Zero freezes the field. |
| **Evolution Boost** | `noise_drift` | 0–2 | Multiplies Evolution by `1 + Evolution Boost`. A boost of 1 doubles the rate. |
| **Freq** | `noise_scale` | 0.3–10 | Spatial frequency. Low values make broad regions, high values vary the field over shorter distances. |
| **Warp** | `noise_strength` | 0–4 | Strength of field-driven steering and displacement. Use No Noise to remove field variation from gated forking as well. |
| **Octaves** | `octaves` | 1–5 | Number of noise layers sampled together. |
| **Lacunar** | `lacunarity` | 1.5–3 | Frequency multiplier between layers. Also increases the sampling frequency at finer subdivision levels. |
| **Gain** | `gain` | 0.2–0.85 | Amplitude multiplier between layers. Higher values give more weight to fine detail. |
| **Inertia** | `smoothing` | 0–0.95 | Smooths changes of direction on free tips and damps random displacement on subdivided spans. |

For example, with **Freq** 2, **Octaves** 3, **Lacunar** 2 and **Gain** 0.5,
Gradient FBM combines frequencies 2, 4 and 8 with relative weights 1, 0.5
and 0.25. Increase Gain to make the finest layer more visible, or increase
Freq to shrink the features of all three layers together.

## Preview and export

The workbench runs [ForkFest](../effects/ForkFest.h) in WebAssembly.
The shared simulator view displays the engine's pixels.
Use **Compare With** to try a second noise basis with the same seed and
growth settings. Select **Single View** to close the comparison.

- **Pause** and **Step** let you inspect growth one frame at a time.
  While paused, changing **Palette**, **Color Mapping**, **Width**,
  **Taper** or **Glow** advances one frame to show the result. Changing
  **Seed**, **Growth Mode**, **Seed Geometry**, the **midpoint rule** or
  **Engine Stroke** restarts growth and redraws at once. In comparison
  mode, changing **Noise Basis** also restarts both panes. Press **Step**
  to see other parameter edits, including **Depth**, **Branches** and **Speed**.
- **Regrow** clears the trails and starts again with the current seed.
  **Reseed** chooses a new seed. **Reset** restores the defaults.
- **Copy Snippet** exports the primary pane's C++ parameter record.
  Comparison and view settings stay in the workbench.

Drag to orbit, scroll to zoom and use **Reset View** to recenter the
camera. The **View** controls match the shader workbench.

| Control | What changes |
|---|---|
| **Resolution** | Restarts growth in both panes on the selected display grid. Phantasm (288 × 144) is the default. Holosphere (96 × 20) is available when the engine build supports it. |
| **Show Axes** | Labels the sphere's coordinate axes. |
| **Cull Back Sphere** | Hides the far hemisphere so rear branches cannot obscure the front. |
| **Show PiP** | Adds a small view of the opposite hemisphere when space permits. |
| **POV fidelity (16 Hz)** | Samples columns at their emission times during a sweep and simulates visual persistence. Switch it off to see the whole frame at a single instant. |
| **Response timescale** | Sets how long the simulated visual response persists in POV mode, from 0.5× to 2×. |
| **Show arm positions** | Marks the next opposing columns in the POV sweep. |
| **No black columns** | Fills the horizontal gaps between displayed LED dots. This can change the apparent thickness of a Plot line. |
| **Pole LOD (next frame)** | Adjusts how aggressively the engine reduces shading samples near the poles, from 0 to 2. An edit made while paused waits for **Step** or resume. |
| **Top cap (%, next frame)**, **Bottom cap (%, next frame)** | Leave a gap at each pole, each from 0 to 25% of the pole-to-pole arc. Changing display geometry restarts growth. An edit made while paused waits for **Step** or resume. |
