# Effects Reference

Section 6.6 of the [Holosphere README](https://github.com/woundedlion/pov/blob/master/README.md#66-effects-reference).

All screenshots below were captured from the [live WebAssembly simulator](https://woundedlion.github.io/daydream/) — the largest supported preset for each effect, either Phantasm 288×144 or Holosphere 96×20.

## Contents

- [Core Effects (Modern Engine)](#core-effects-modern-engine)
  - [BZReactionDiffusion](#bzreactiondiffusion)
  - [GSReactionDiffusion](#gsreactiondiffusion)
  - [HopfFibration](#hopffibration)
  - [IslamicStars](#islamicstars)
  - [HankinSolids](#hankinsolids)
  - [SphericalHarmonics](#sphericalharmonics)
  - [MobiusRings](#mobiusrings)
  - [PetalFlow](#petalflow)
  - [DreamBalls](#dreamballs)
  - [Comets](#comets)
  - [AlienBrain](#alienbrain)
  - [AlienOcean](#alienocean)
  - [AlienCore](#aliencore)
  - [KaleidoscopeMandala](#kaleidoscopemandala)
  - [GridSpace](#gridspace)
  - [Involution](#involution)
  - [GridWorms](#gridworms)
  - [GridWarp](#gridwarp)
  - [LiquidWindows](#liquidwindows)
  - [Iridescence](#iridescence)
  - [River Stones](#river-stones)
  - [Filigree](#filigree)
  - [Knotwork](#knotwork)
  - [Millefiori](#millefiori)
  - [HyperLattice](#hyperlattice)
  - [KaleidoscopeMelt](#kaleidoscopemelt)
  - [MermaidSkin](#mermaidskin)
  - [JewelMelt](#jewelmelt)
  - [ChromaticLichen](#chromaticlichen)
  - [CurlFlow](#curlflow)
  - [AshCloud](#ashcloud)
  - [KaleidoscopeHexOil](#kaleidoscopehexoil)
  - [KaleidoscopeStainedGlass](#kaleidoscopestainedglass)
  - [KaleidoscopeSmooth](#kaleidoscopesmooth)
  - [KaleidoscopeHexBright](#kaleidoscopehexbright)
  - [KaleidoscopeFlowers](#kaleidoscopeflowers)
  - [CosmicEyeball](#cosmiceyeball)
  - [MobiusGrid](#mobiusgrid)
  - [RingSpin](#ringspin)
  - [RingShower](#ringshower)
  - [Fishbowl](#fishbowl)
  - [MeshFeedback](#meshfeedback)
  - [MindSplatter](#mindsplatter)
  - [NeuralStorm](#neuralstorm)
  - [Galaxies](#galaxies)
  - [Dynamo](#dynamo)
  - [Thrusters](#thrusters)
  - [FourStrokeStars](#fourstrokestars)
  - [PlacedRingField](#placedringfield)
  - [ForkFest](#forkfest)
  - [GnomonicStars](#gnomonicstars)
  - [Raymarch](#raymarch)
  - [DisplacementField](#displacementfield)
  - [ShapeShifter](#shapeshifter)
- [Shader Authoring Workbench](#shader-authoring-workbench)
  - [Composed-effect roster](#composed-effect-roster)
  - [Authoring vocabulary](#authoring-vocabulary)
- [Legacy Effects (`effects_legacy.h`)](#legacy-effects-effects_legacyh)

---

## Core Effects (Modern Engine)

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=BZReactionDiffusion" target="_blank"><img src="screenshots/BZReactionDiffusion.png" alt="BZReactionDiffusion" width="280"></a></td>
<td valign="top">

### BZReactionDiffusion

Simulates the Belousov-Zhabotinsky reaction — a 3-species cyclic competition (A beats B, B beats C, C beats A) producing rotating spiral waves. The simulation runs on a spherical k-nearest-neighbor graph (`ReactionGraph`: 7680 nodes, 6 neighbors each, precomputed Fibonacci lattice) with configurable diffusion rate and time step. Spiral nuclei are seeded once at init; a stochastic nudge to a handful of nodes on every physics substep keeps the dynamics off the closed manifold so the waves sustain.

**Parameters**: Compete (cyclic-competition/predation coefficient), Diff (diffusion rate), Speed (time step)

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=GSReactionDiffusion" target="_blank"><img src="screenshots/GSReactionDiffusion.png" alt="GSReactionDiffusion" width="280"></a></td>
<td valign="top">

### GSReactionDiffusion

Gray-Scott reaction-diffusion system (U + 2V → 3V, V → P) on a spherical mesh. Produces spots, stripes, and labyrinthine patterns depending on feed/kill rates. A reaction runs until its field has all but stopped moving, then dissolves off the sphere and reseeds at fresh cluster sites with per-seed generated palettes blended by B diffusion and pigment weight, plus shared noise-driven hue shift and shimmer; editing the constants dissolves the current field too. The grow, dissolve, and reseed lifecycle runs continuously alongside physics and color motion; this effect has no Pause Presets control.

**Parameters**: Feed, Kill, dA, dB, Speed, Noise Speed, Noise Scale, Hue Shift, Shimmer

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=HopfFibration" target="_blank"><img src="screenshots/HopfFibration.png" alt="HopfFibration" width="280"></a></td>
<td valign="top">

### HopfFibration

Visualizes the Hopf fibration — a map from S³ to S². Points on S² (the base space) are lifted to fibers on S³ via the quaternion parameterization `q = [cos(η)cos(φ+β), cos(η)sin(φ+β), sin(η)cos(β), sin(η)sin(β)]`, then stereographically projected to R³ and plotted on the sphere. A 4D tumble (R_xw × R_yz rotation) continuously rotates the fibration.

**Parameters**: Flow Spd, Tumble Spd, Folding, Twist, Alpha

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=IslamicStars" target="_blank"><img src="screenshots/IslamicStars.png" alt="IslamicStars" width="280"></a></td>
<td valign="top">

### IslamicStars

Procedurally generates Islamic geometric patterns using Hankin's polygons-in-contact method over Platonic and Archimedean seed solids. Each face of a rotating solid is decorated with its characteristic star polygon, colored by face topology (triangles, pentagons, hexagons, etc.), with topology classes folded modulo the six-slot `MeshPaletteBank` so a mesh carrying more than six classes aliases two distinct classes onto one color. Shapes carrying a recipe are built on screen op by op: the seed solid segues in, then the lowered Conway chain (hankin, ambo, truncate, snub, chamfer, relax, kis, dual) sweeps it into the finished pattern. Most lowered steps are one animated leg, but the smooth bridges are not: a dual is a three-leg bridge (truncate to ambo, medial slerp, truncate down to the dual), a trailing dual + kis pair — a needle — spans both steps as a five-leg macro (truncate, dual bridge, reconcile onto the authored mesh), and a standalone kis runs eight legs (dual bridge, truncate, dual bridge, reconcile). Build legs that add no faces retain their incoming face colors, including relax, reconcile, and the closing stages of dual bridges. Each shape then holds still, ripple waves distort the geometry, and it segues out into the next. Each solid is a preset: selecting one cuts the current shape and builds the selected one, and pause holds the current shape before it segues out.

**Parameters**: Face Fade Lo, Face Fade Hi, Burst, Ripp Amp, Ripp Decay, Ripp Dur, Trans Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=HankinSolids" target="_blank"><img src="screenshots/HankinSolids.png" alt="HankinSolids" width="280"></a></td>
<td valign="top">

### HankinSolids

Hankin interlace patterns over the Platonic and Archimedean solids. The interlace angle sweeps over the held solid, then the effect advances to the next solid in registry order along a deterministic shortest path of the Conway edge graph: each leg sweeps the arriving solid's own operator parameter, so faces visibly truncate, expand, and twist through the solids in between. Exactly one mesh is on screen at all times; faces are colored by topology class from shuffled mesh palettes that crossfade per leg.

**Parameters**: Intensity, Angle

</td></tr></table>



<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=SphericalHarmonics" target="_blank"><img src="screenshots/SphericalHarmonics.png" alt="SphericalHarmonics" width="280"></a></td>
<td valign="top">

### SphericalHarmonics

Visualizes the real spherical harmonics Yˡₘ(θ, φ) as a colored scalar field over the sphere: the harmonic value drives a positive/negative palette split — negative lobes recolor the positive palette by swapping its red and blue channels and dimming its green — with ambient-occlusion shading. The default starts at (l = 2, m = 0). The effect continuously morphs through the 24 nonconstant modes in increasing degree and order, wrapping from (4, 4) to (1, −1).

**Parameters**: Amplitude

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=MobiusRings&resolution=Holosphere%20(96x20)" target="_blank"><img src="screenshots/MobiusRings.png" alt="MobiusRings" width="280"></a></td>
<td valign="top">

### MobiusRings

A latitude-longitude grid warped by a circling Möbius translation, placed through a `Render::MobiusPlacement` that holds each frame's warp interval. Each column draws the grid with the warp, counter-rotation, pole holes and colour at that column's time.

**Parameters**: Rings, Lines, Alpha

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=PetalFlow" target="_blank"><img src="screenshots/PetalFlow.png" alt="PetalFlow" width="280"></a></td>
<td valign="top">

### PetalFlow

Polyline rings drift pole-to-pole through an inverse stereographic projection, each wobbled into petal lobes and twisted by an angle that grows with its position; rasterized via Plot.

**Parameters**: Twist, Speed, Alpha, Density

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=DreamBalls" target="_blank"><img src="screenshots/DreamBalls.png" alt="DreamBalls" width="280"></a></td>
<td valign="top">

### DreamBalls

Draws twisting wireframe knotted structures over a selectable Platonic, Archimedean, or Catalan base mesh. The `Base Mesh` dropdown exposes all 31 of them (`Solids::BaseMesh`), and its selection is stored with the other preset parameters. Edges render as an over/under weave whose crossing graph `Weave Topology` selects: `Automatic` (the default every preset carries) parallel-transports each crossing's outgoing frame to the hidden end of the incoming edge when the solid is four-regular and falls back to the medial graph when it is not, `Medial` forces that medial graph, and `Original with defects` keeps the source mesh's shared-vertex framing. `Weave Gap` is the fraction of each strand that fades out where it tucks under its crossing partner. Mesh vertices are displaced along per-vertex tangent frames to create orbiting knot patterns. Multiple copies orbit simultaneously while the whole structure tumbles under a slow Languid random-walk view orientation punctuated by periodic full-sphere spins. Ten presets cycle every 320 frames, each carrying a solid and displacement settings — rhombicuboctahedron, rhombicosidodecahedron, truncated cuboctahedron, icosidodecahedron, snub cube, truncated dodecahedron, triakis icosahedron and disdyakis triacontahedron, the triakis icosahedron taking three of the ten slots at different displacements. Eight fixed procedural palettes cover the ten: the first two presets share a blood-stream palette composed with an alpha falloff that ramps alpha linearly from full at the palette's near end to zero at its far end; the remaining eight use rich sunset, lavender lake, mauve fade, coral blue, bruised moss, lavender lake, plum sunrise, and bruised mango, in order. The outgoing sprite fades out before the incoming one fades in, so exactly one mesh renders per frame. Pause holds the current sprite before it fades out; a preset selected mid-fade finishes the fade and then holds.

**Parameters**: Base Mesh (source solid), Weave Topology (crossing graph), Weave Gap (under-strand fade), Copies (number of knot copies), Radius (displacement), Speed (orbit speed), Alpha

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Comets" target="_blank"><img src="screenshots/Comets.png" alt="Comets" width="280"></a></td>
<td valign="top">

### Comets

A single head traces spherical Lissajous curves, cycling through a dozen configurations, trailed by a long 115-frame orientation tail and periodically wiping the palette to a fresh triadic scheme.

Pausing preset advancement holds the selected path while periodic palette wipes continue.

**Parameters**: Alpha, Thickness, Cycle Dur, Debug BB

Thickness 0 hides the comet.

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=AlienBrain" target="_blank"><img src="screenshots/AlienBrain.png" alt="AlienBrain" width="280"></a></td>
<td valign="top">

### AlienBrain

Glitch-folded stereographic grids pulled through an animated wave shear. Four presets morph the grid frequency, complexity, shear strength, and speed inside one composed pipeline.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Planar Warp 1 Speed, Warp Strength, Warp Frequency, Warp Field Angle, Planar Warp Speed, Repeat Windings A, Repeat Windings B, Repeat Cells, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=AlienOcean" target="_blank"><img src="screenshots/AlienOcean.png" alt="AlienOcean" width="280"></a></td>
<td valign="top">

### AlienOcean

A broad folded gnomonic grid drifting inside a fixed mirror frame and a spherical kaleidoscope. Edge-fade coverage and a generated triadic palette give the field its soft, liquid boundary.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Camera Wander, Planar Warp 1 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Planar Warp Speed, Repeat Windings A, Repeat Windings B, Repeat Cells, Edge Width, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=AlienCore" target="_blank"><img src="screenshots/AlienCore.png" alt="AlienCore" width="280"></a></td>
<td valign="top">

### AlienCore

A mirrored grid folded by the glitch lens and a folded gnomonic projection. Its high-contrast edge-fade material keeps the discontinuous facets legible while the grid drifts inside a fixed mirror frame.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Camera Wander, Planar Warp 1 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Planar Warp Speed, Repeat Windings A, Repeat Windings B, Repeat Cells, Edge Width, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=KaleidoscopeMandala" target="_blank"><img src="screenshots/KaleidoscopeMandala.png" alt="KaleidoscopeMandala" width="280"></a></td>
<td valign="top">

### KaleidoscopeMandala

A wave-sheared grid moving across a folded gnomonic dodecahedral kaleidoscope, then repeated through an inner mirror tile.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Camera Wander, Planar Warp 1 Speed, Warp Strength, Warp Frequency, Warp Field Angle, Planar Warp 2 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Planar Warp Speed, Affine Rotation Rate, Repeat Windings A, Repeat Windings B, Repeat Cells, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=GridSpace" target="_blank"><img src="screenshots/GridSpace.png" alt="GridSpace" width="280"></a></td>
<td valign="top">

### GridSpace

An affine primitive lattice rendered as soft iso contours through a folded gnomonic projection. The affine frame scrolls the lattice by whole cell windings, so its drift repeats without a visible seam.

**Parameters**: Cell Scale, Cell Shape, Cell Softness, Cell Radius, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Planar Warp 1 Speed, Repeat Windings A, Repeat Windings B, Repeat Cells, Iso Level, Iso Width, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Involution" target="_blank"><img src="screenshots/Involution.png" alt="Involution" width="280"></a></td>
<td valign="top">

### Involution

A moving affine frame translates and rotates a primitive lattice over an
area-corrected cubic atlas. A generated palette retains the authored hue,
spread, lightness and Cup lightness curve. Displacement hue modulation precedes
a direct-noise lightness layer; their independent controls remain in the
authored preset.

**Parameters**: camera.Wander, camera.Spin Speed, Cell Scale, Cell Shape, Cell Softness, Cell Radius, Edge Width, weight-mode, coverage-mode, Projection Spin Speed, Projection Wander, Central Meridian, Coordinate Scale, Area Correction, frame, Planar Warp 1 Speed, Affine Rotation Rate, Repeat Windings A, Repeat Windings B, Repeat Cells, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Motion, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Palette Mode, Palette Type, Palette Harmony, Palette Lightness Curve, Palette Name, Palette Name B, Brightness Envelope, Palette Hue, Palette Spread, Palette Lightness, Palette Lightness Range, Palette Mutation, Gradient Start R, Gradient Start G, Gradient Start B, Gradient Middle R, Gradient Middle G, Gradient Middle B, Gradient End R, Gradient End G, Gradient End B, Palette Diversity, Palette Contrast. The `modulation.*` and `modulate.*` stages each expose amount, pattern, sine, interference, grid and source controls.

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=GridWorms" target="_blank"><img src="screenshots/GridWorms.png" alt="GridWorms" width="280"></a></td>
<td valign="top">

### GridWorms

An animated axial twist pulls a primitive lattice into flowing worms before the camera rotates it. A folded gnomonic projection wraps the lattice around the sphere; a maximum-chroma analogous palette uses cup mapping, and a direct directional-sine field shifts hue in the projection frame. Its single `grid-worms` preset preserves the saved shader's lens-before-camera order. GridWorms is available in the Phantasm playlist, the simulator and the effect library.

**Parameters**: Cell Scale, Cell Shape, Cell Softness, Cell Radius, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, lens1.Twist Angle (rad), lens1.Twist Distribution, lens1.Axis Phi (rad), lens1.Axis Lambda (rad), lens1.Speed, lens1.Drift, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Frequency, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=GridWarp" target="_blank"><img src="screenshots/GridWarp.png" alt="GridWarp" width="280"></a></td>
<td valign="top">

### GridWarp

A wandering camera turns the sphere beneath a toroidal degree-8, order-4 harmonic potential flow that warps an equirectangular grid. A cycling analogous palette uses cup mapping; displacement-driven hue precedes a baked-cube noise hue layer. Its single `grid-warp` preset plays in the Phantasm playlist.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Camera Wander, Central Meridian, displace.Strength, displace.Orientation Azimuth, displace.Orientation Polar, displace.Drift, displace.integrator, `displace.term-1..4-{type,kind,l,m,amplitude,phase}`, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, modulate.Modulation Amount, modulate1.Modulation Amount, modulate1.Pattern Scale, modulate1.Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=LiquidWindows" target="_blank"><img src="screenshots/LiquidWindows.png" alt="LiquidWindows" width="280"></a></td>
<td valign="top">

### LiquidWindows

A dodecahedral poloidal potential flow folds an equirectangular grid into rounded liquid windows. A cycling analogous palette uses cup mapping, and displacement-driven hue tracks the flow's path length. Its single `liquid-windows` preset plays in the Phantasm playlist.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Central Meridian, displace.Strength, displace.Orientation Azimuth, displace.Orientation Polar, displace.Drift, displace.integrator, `displace.term-1..4-{type,kind,l,m,amplitude,phase}`, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, modulate.Modulation Amount

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Iridescence" target="_blank"><img src="screenshots/Iridescence.png" alt="Iridescence" width="280"></a></td>
<td valign="top">

### Iridescence

A dodecahedral poloidal potential flow folds an equirectangular grid beneath the procedural embers palette. A baked-cube noise lightness lift precedes a baked-cube noise hue layer. Its single `iridescence` preset plays in the Phantasm playlist.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Central Meridian, displace.Strength, displace.Orientation Azimuth, displace.Orientation Polar, displace.Drift, displace.integrator, `displace.term-1..4-{type,kind,l,m,amplitude,phase}`, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Motion, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Palette Mode, Palette Type, Palette Harmony, Palette Lightness Curve, Palette Name, Palette Name B, Brightness Envelope, Palette Hue, Palette Spread, Palette Lightness, Palette Lightness Range, Palette Mutation, Gradient Start R, Gradient Start G, Gradient Start B, Gradient Middle R, Gradient Middle G, Gradient Middle B, Gradient End R, Gradient End G, Gradient End B, Palette Diversity, Palette Contrast, modulate.Modulation Amount, modulate.Pattern Scale, modulate.Pattern Speed, modulate2.Modulation Amount, modulate2.Pattern Scale, modulate2.Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=RiverStones" target="_blank"><img src="screenshots/RiverStones.png" alt="River Stones" width="280"></a></td>
<td valign="top">

### River Stones

Spherical ripple bursts distort a scrolling hexagonal lattice. The first preset holds 600 frames before a 480-frame segue, fits 16 hex cells around the longitude wrap, and uses noise to drive its hue. River Stones 2 fits 30 hex cells around the longitude wrap, softens their edges, and rotates hue with the ripple displacement. Noise drives lightness and opacity in both presets.

**Parameters**: Cell Scale, Cell Shape, Cell Softness, Cell Radius, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Central Meridian, displace1.Ripple Duration, displace1.Ripple Strength, displace1.Ripple Decay, displace1.Ripple Thickness, displace1.Ripple Center Azimuth, displace1.Ripple Center Polar, displace1.Burst Rate, Planar Warp 1 Speed, Repeat Windings A, Repeat Windings B, Repeat Cells, path-length, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Motion, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Palette Mode, Palette Type, Palette Harmony, Palette Lightness Curve, Palette Name, Palette Name B, Brightness Envelope, Palette Hue, Palette Spread, Palette Lightness, Palette Lightness Range, Palette Mutation, Gradient Start R, Gradient Start G, Gradient Start B, Gradient Middle R, Gradient Middle G, Gradient Middle B, Gradient End R, Gradient End G, Gradient End B, Palette Diversity, Palette Contrast, modulate.Modulation Amount, modulate.Pattern Scale, modulate.Pattern Speed, modulate1.Modulation Amount, modulate1.Pattern Scale, modulate1.Pattern Speed, modulate2.Modulation Amount, modulate2.Pattern Scale, modulate2.Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Filigree" target="_blank"><img src="screenshots/Filigree.png" alt="Filigree" width="280"></a></td>
<td valign="top">

### Filigree

Filigree cycles between Jade Weave and Ember Lattice. Both use a Direct Lens and Tiling Edges. Ember Lattice adds camera wander, directional lightness and hue driven by lens displacement. The presets hold for 600 frames and fade through black over 48 frames, swapping the tiled solid at zero opacity.

**Parameters**: rotate.Wander, rotate.Spin Speed, Edge Thickness (deg), Softness, solid, output, displace.Surface Noise Scale, displace.Surface Noise Strength, displace.Surface Noise Speed, displace.Surface Noise Direction, displace.basis, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Motion, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Palette Mode, Palette Type, Palette Harmony, Palette Lightness Curve, Palette Name, Palette Name B, Brightness Envelope, Palette Hue, Palette Spread, Palette Lightness, Palette Lightness Range, Palette Mutation, Gradient Start R, Gradient Start G, Gradient Start B, Gradient Middle R, Gradient Middle G, Gradient Middle B, Gradient End R, Gradient End G, Gradient End B, Palette Diversity, Palette Contrast, and for each of modulate and modulate1: modulation-amount, modulation-enabled, modulation-source, modulation-evaluation, modulation-mechanic, and the pattern-, sine-, interference- and grid- source fields. A modulator's source fields are read-only unless its selected source and evaluation use them.

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Knotwork" target="_blank"><img src="screenshots/Knotwork.png" alt="Knotwork" width="280"></a></td>
<td valign="top">

### Knotwork

Interwoven spherical ribbons trace all 31 Platonic, Archimedean and Catalan solids. On Catalan solids the weave stretches to fit each face, so ribbon widths and spacing vary with the face geometry. The first six presets depart with a 24-frame collapse to the screen equator and a 24-frame expansion into the next preset. The icosahedral Gothic weave and the oscillating icosidodecahedral Gothic weave color each loop by strand identity. Truncated Tetrahedron Roundover moves a Journey palette backward along each segment. Truncated Octahedron Girih moves a Journey palette continuously along each loop. Dodecahedron Gothic shades each segment by its arc-length progress. Dodecahedron Baroque moves the Lavender Lake palette continuously along closed meanders. The final five WovenDance presets use continuous palette motion and hold for 600 frames before fading over 480 frames.

**Parameters**: rotate.Wander, rotate.Spin Speed, solid, ports, symmetry, curve, motif, profile, output, identity, small-motif, small-curve, middle-motif, middle-curve, center, vertex, Weave Crossings, Seed, Line Thickness, Line Softness, Ribbon Border, Fragment Coordinate controls (Read, Spacing, Repeats), Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Motion, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Palette Mode, Palette Type, Palette Harmony, Palette Lightness Curve, Palette Name, Palette Name B, Brightness Envelope, Palette Hue, Palette Spread, Palette Lightness, Palette Lightness Range, Palette Mutation, Gradient Start R, Gradient Start G, Gradient Start B, Gradient Middle R, Gradient Middle G, Gradient Middle B, Gradient End R, Gradient End G, Gradient End B, Palette Diversity, Palette Contrast

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Millefiori" target="_blank"><img src="screenshots/Millefiori.png" alt="Millefiori" width="280"></a></td>
<td valign="top">

### Millefiori

Spherical ripple bursts feed dodecahedral and tetrahedral kaleidoscopes, a folded gnomonic projection and a planar vortex over a soft primitive lattice. An analogous palette uses a bell brightness envelope, smooth-grid lightness modulation and displacement-based hue rotation. Its single `millefiori` preset carries the effect's authored configuration. Millefiori opens by default in the simulator.

**Parameters**: Cell Scale, Cell Shape, Cell Softness, Cell Radius, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, displace.Ripple Duration, displace.Ripple Strength, displace.Ripple Decay, displace.Ripple Thickness, displace.Ripple Center Azimuth, displace.Ripple Center Polar, displace.Burst Rate, Planar Warp 1 Speed, Vortex Center X, Vortex Center Y, Vortex Radius, Vortex Turns, Vortex Center Orbit, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, field.Modulation Amount, field.Pattern Frequency, field.Pattern Speed, modulate.Modulation Amount

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=HyperLattice" target="_blank"><img src="screenshots/HyperLattice.png" alt="HyperLattice" width="280"></a></td>
<td valign="top">

### HyperLattice

A flight through periodic wire lattices and curved shells in 3D perspective or a rotating 4D slice. Cubic, Octet Truss, and Shells each support both views. Pattern IDs (persisted): 0 Cubic, 1 Octet Truss, 6 Shells.

| Index | Preset ID |
| --- | --- |
| 0 | `cubic-flight` |
| 1 | `cubic-wide-flight` |
| 2 | `hypercube-flight` |
| 3 | `octet-flight` |
| 4 | `octet-wide-flight` |
| 5 | `octet-4d-flight` |
| 6 | `shell-flight` |
| 7 | `shell-close-flight` |
| 8 | `shell-4d-flight` |

**Parameters**: Pattern, View (3D perspective, 4D slice), Sphere Radius, Cell Size, Wire Radius, Softness, Near Fade, Far Distance, AA Strength, Speed, 3D Spin, 4D Spin, Lattice Planes, Shell Radius, Iridescence, Iridescent Frequency, Iridescent Speed, Unfinished Rays (read-only). 4D Spin is read-only in 3D view. Lattice Planes and Softness are read-only outside Cubic; Shell Radius is read-only outside Shells; Wire Radius is read-only in Shells.

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=KaleidoscopeMelt" target="_blank"><img src="screenshots/KaleidoscopeMelt.png" alt="KaleidoscopeMelt" width="280"></a></td>
<td valign="top">

### KaleidoscopeMelt

A dodecahedral kaleidoscope lens folds a primitive lattice around the sphere. Curl noise displaces the folded surface before an equirectangular projection, and a generated analogous palette supplies slowly drifting colors. Its single preset comes from the saved shader-workbench document.

**Parameters**: Cell Scale, Cell Shape, Cell Softness, Cell Radius, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Central Meridian, Surface Noise Scale, Surface Noise Strength, Surface Noise Speed, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=MermaidSkin" target="_blank"><img src="screenshots/MermaidSkin.png" alt="MermaidSkin" width="280"></a></td>
<td valign="top">

### MermaidSkin

A max-chroma analogous grid folded around the sphere and rippled by curl noise. Its cup palette mapping and slowly drifting noisy hue shift preserve the iridescent skin captured in the saved workbench preset.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Projection Spin Speed, Projection Wander, Camera Wander, Central Meridian, Surface Noise Scale, Surface Noise Strength, Surface Noise Speed, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=JewelMelt" target="_blank"><img src="screenshots/JewelMelt.png" alt="JewelMelt" width="280"></a></td>
<td valign="top">

### JewelMelt

An octahedral kaleidoscope lens folds a lattice into jewel-like facets. Curl noise displaces the folded sphere before an equirectangular projection, and a generated analogous palette supplies the drifting colors. Its single preset comes from a saved shader-workbench document.

**Parameters**: Cell Scale, Cell Shape, Cell Softness, Cell Radius, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Central Meridian, Surface Noise Scale, Surface Noise Strength, Surface Noise Speed, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=ChromaticLichen" target="_blank"><img src="screenshots/ChromaticLichen.png" alt="ChromaticLichen" width="280"></a></td>
<td valign="top">

### ChromaticLichen

A glitch-folded gnomonic grid displaced by sphere-space curl noise. An analogous generated palette paints the slow lichen-like branching with shifting chromatic bands. One noise layer rotates the hue and a second lifts the lightness.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Surface Noise Scale, Surface Noise Strength, Surface Noise Speed, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, modulation.Modulation Amount, modulation.Pattern Scale, modulation.Pattern Speed, modulate.Modulation Amount, modulate.Pattern Scale, modulate.Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=CurlFlow" target="_blank"><img src="screenshots/CurlFlow.png" alt="CurlFlow" width="280"></a></td>
<td valign="top">

### CurlFlow

Curl noise bends a fine grid across a folded gnomonic projection. Two independent noise fields shift the hue and brighten the bands as the camera wanders.

**Parameters** include Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Surface Noise Scale, Surface Noise Strength, Surface Noise Speed, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, and Modulation Amount, Pattern Scale and Pattern Speed for each of the two noise layers.

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=AshCloud" target="_blank"><img src="screenshots/AshCloud.png" alt="AshCloud" width="280"></a></td>
<td valign="top">

### AshCloud

A primitive lattice displaced by sphere-space curl noise, folded through a dodecahedral kaleidoscope and projected stereographically. A value cutout carves the lattice, so coverage follows the field rather than the projection alone.

**Parameters**: Cell Scale, Cell Shape, Cell Softness, Cell Radius, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Surface Noise Scale, Surface Noise Strength, Surface Noise Speed, displace.Ripple Duration, displace.Ripple Strength, displace.Ripple Decay, displace.Ripple Thickness, displace.Ripple Center Azimuth, displace.Ripple Center Polar, displace.Burst Rate, Cutout Threshold, Cutout Softness, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, modulation.Modulation Amount, modulation.Pattern Scale, modulation.Pattern Speed, modulate.Modulation Amount

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=KaleidoscopeHexOil" target="_blank"><img src="screenshots/KaleidoscopeHexOil.png" alt="KaleidoscopeHexOil" width="280"></a></td>
<td valign="top">

### KaleidoscopeHexOil

A rotating spiral folded through a hexagonal-prism kaleidoscope, projected stereographically, and displaced by direct surface noise whose path length drives the hue rotation.

**Parameters**: Pattern Freq, Spiral Arms, coordinate-system (plane or equirectangular), Center Azimuth and Center Polar Angle (equirectangular only), Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Surface Noise Scale, Surface Noise Strength, Surface Noise Speed, Surface Noise Direction, Planar Warp Speed, Affine Rotation Rate, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=KaleidoscopeStainedGlass" target="_blank"><img src="screenshots/KaleidoscopeStainedGlass.png" alt="KaleidoscopeStainedGlass" width="280"></a></td>
<td valign="top">

### KaleidoscopeStainedGlass

A vector-noise grid refracted across folded gnomonic dodecahedral facets and repeated through an inner mirror tile. A cup-shaped palette envelope emphasizes the warped cell interiors.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Camera Wander, Planar Warp 1 Speed, Warp Strength, Warp Scale, Warp Vector Angle, Planar Warp 2 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Planar Warp Speed, Affine Rotation Rate, Repeat Windings A, Repeat Windings B, Repeat Cells, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=KaleidoscopeSmooth" target="_blank"><img src="screenshots/KaleidoscopeSmooth.png" alt="KaleidoscopeSmooth" width="280"></a></td>
<td valign="top">

### KaleidoscopeSmooth

A generated analogous-palette grid folded through a dodecahedral kaleidoscope, then projected stereographically and repeated by an inner mirror tile. Its four presets share one composed pipeline and vary only continuous parameters.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Planar Warp 2 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Planar Warp Speed, Affine Rotation Rate, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=KaleidoscopeHexBright" target="_blank"><img src="screenshots/KaleidoscopeHexBright.png" alt="KaleidoscopeHexBright" width="280"></a></td>
<td valign="top">

### KaleidoscopeHexBright

A mirrored twin-wave field folded through a hexagonal-prism kaleidoscope and projected stereographically, with an analogous generated palette.

**Parameters**: Pattern Freq, Speed, Drift, Source Angle Speed, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Planar Warp 2 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=KaleidoscopeFlowers" target="_blank"><img src="screenshots/KaleidoscopeFlowers.png" alt="KaleidoscopeFlowers" width="280"></a></td>
<td valign="top">

### KaleidoscopeFlowers

Dodecahedrally folded grids mapped continuously around an equirectangular equator and repeated through an inner mirror tile. Three presets morph density and color mapping without changing structure. Pattern Mix stays at 1, so Complexity does not affect these presets.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Central Meridian, Planar Warp 2 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Planar Warp Speed, Affine Rotation Rate, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount, Pattern Scale, Pattern Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=CosmicEyeball" target="_blank"><img src="screenshots/CosmicEyeball.png" alt="CosmicEyeball" width="280"></a></td>
<td valign="top">

### CosmicEyeball

A high-contrast mirrored stereographic grid folded by the glitch lens. Hue follows total mirror displacement, producing the concentric color structure around the moving field.

**Parameters**: Pattern Freq, Speed, Complexity, Pattern Mix, Singularity Fade, Camera Wander, Planar Warp 1 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Planar Warp Speed, Repeat Windings A, Repeat Windings B, Repeat Cells, Edge Width, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Opacity at Value 0, Opacity at Value 1, Modulation Amount

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=MobiusGrid" target="_blank"><img src="screenshots/MobiusGrid.png" alt="MobiusGrid" width="280"></a></td>
<td valign="top">

### MobiusGrid

A stereographic twin-wave field folded through an inner mirror tile and a live Möbius lens. The lens follows a continuous 160-frame circular warp cycle while a complementary palette tracks displacement through the fold. Its two presets share the same fixed graph.

**Parameters**: Pattern Freq, Speed, Drift, Source Angle Speed, Singularity Fade, Projection Spin Speed, Projection Wander, Camera Wander, Planar Warp 2 Speed, Mirror Rotation, Mirror Cell X, Mirror Cell Y, Mirror Offset X, Mirror Offset Y, Spin X, Spin Y, Spin Z, Push X, Push Y, Push Z, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Modulation Amount

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=RingSpin" target="_blank"><img src="screenshots/RingSpin.png" alt="RingSpin" width="280"></a></td>
<td valign="top">

### RingSpin

Four great-circle rings tumble continuously under energetic random-walk rotation, each leaving a fading motion-blur trail of its recent orientations (drawn with `Scan::RingGroup`, which fuses a frame's near-coincident sub-rings into one scan pass; head and tail of the trail thickened). Each ring is colored by a baked vignette palette.

**Parameters**: Alpha, Thickness, Debug BB

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=RingShower&resolution=Holosphere%20(96x20)" target="_blank"><img src="screenshots/RingShower.png" alt="RingShower" width="280"></a></td>
<td valign="top">

### RingShower

Rings bloom at random orientations and grow their radius from zero, fading in over the first few frames and then holding (no fade-out), colored by a generative mirrored analogous palette — a continuous shower of expanding rings drawn with `Plot::Ring`. Each ring's radius, fade, and lifetime are pure functions of its age driven directly from a recyclable slot rather than a per-ring `Sprite`. Each column draws a ring at its age interpolated to that column's time; a slot reused for a new ring starts from the current endpoint, and an expiring ring holds its last frame.

**Parameters**: Alpha

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Fishbowl" target="_blank"><img src="screenshots/Fishbowl.png" alt="Fishbowl" width="280"></a></td>
<td valign="top">

### Fishbowl

A head traces a fixed 12:5 spherical Lissajous figure whose long trail is continuously warped by a noise transformer, over a slowly cycling gradient palette.

**Parameters**: Alpha, Cycle Dur, Speed, Jitter Amp, Noise Scale, Scale Factor, Cycle Speed, Duty Cycle

Duty Cycle 0 hides the trail; positive values control its visible fraction.

The [Fishbowl shader study](../patterns/fishbowl.shader.json) draws the full
curve with moving palette gaps. Its controls are independent of this effect.

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=MeshFeedback" target="_blank"><img src="screenshots/MeshFeedback.png" alt="MeshFeedback" width="280"></a></td>
<td valign="top">

### MeshFeedback

A selectable Platonic, Archimedean, or Catalan wireframe rendered with `Plot::Mesh`, given a noise-distorted, feedback-loop appearance via `Filter::Pixel::Feedback`. An orientation random-walk tumbles the solid while a `Segue::Preset::Snap` preset choreography hard-cuts both the base mesh and feedback/distortion style parameters.

**Parameters**: Base Mesh, Fade, Distort Amp, Distort Freq, Distort Speed, Noise Scale, Hue Shift, Feedback, Pole Half-Res

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=MindSplatter" target="_blank"><img src="screenshots/MindSplatter.png" alt="MindSplatter" width="280"></a></td>
<td valign="top">

### MindSplatter

Particles spray from emitters at the vertices of a selectable Platonic solid — each sweeping its own tangent-plane emission angle — and fall toward attractor wells at the vertices of its dual. The tetrahedron is self-dual; cube/octahedron and dodecahedron/icosahedron form the other pairs. Event-horizon kernels punch the particles out around each attractor. A random walk tumbles the view, periodic Möbius warp bursts distort the whole field, and a preset timer transitions the base mesh, friction, well strength, speeds, and warp scale between eight presets.

**Parameters**: Base Mesh, Friction, Well Str, Init Spd, Ang Spd, Warp, Particles

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=NeuralStorm" target="_blank"><img src="screenshots/NeuralStorm.png" alt="NeuralStorm" width="280"></a></td>
<td valign="top">

### NeuralStorm

Particles steer toward the strongest of three pheromone samples ahead of them. Each pass reinforces a filament, while diffusion and evaporation gradually erase unused paths. Sparks travel along filaments above the conductivity threshold, brightening and accelerating the particles they encounter. After a pulse passes, the refractory interval keeps that stretch of filament from firing again immediately.

**Parameters**: Population, Sensor Distance, Sensor Angle, Turn, Exploration, Diffusion, Evaporation, Threshold, Spark Rate, Refractory, Speed, Surge, Hue, Brightness

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Galaxies" target="_blank"><img src="screenshots/Galaxies.png" alt="Galaxies" width="280"></a></td>
<td valign="top">

### Galaxies

Six spiral galaxies, one on each vertex of an octahedron, built on `Animation::ParticleSystem`. Stars form along the full length of rotating logarithmic arms, from outside the core bulge to the rim. Arm Pitch controls how open the spiral is; Arm Spin controls its rotation independently of the stars' orbital speed. Arm Sharpness narrows each arm's brightness lobe for tighter, higher-contrast arms (default 0.8; 0.5 spreads the glow across the gap between arms, and 0 lights the whole disk evenly). Successive galaxies alternate orbital and arm-spin directions, and each defaults to two arms. Orbit Spd defaults to 0.0134. Launch speed follows the net inward pull of all six cores at the spawn position, scaled by Orbit Spd. Near-unity Friction lets stars orbit while drifting inward; softened attraction limits the force near the core. A rotating brightness pattern approximates the appearance of a density wave: stars brighten within the arms as they orbit through them. Bright stars trace a narrow spine, with dimmer stars forming broader edges. Older stars fade to a faint stellar disk. Stars keep a fixed color throughout their lives: approximately 80% white, 8% bluish, 8% reddish and 4% pale yellow, scattered independently across the galaxies. Age affects brightness rather than hue. The glowing core is neutral white. Stars fade near the core and at the end of their lifetime. Black Hole replaces the central glow with a dark core. Emission Rate controls spawning from 0.15 to 4 particles per galaxy per frame (default 2.5). Higher rates fill the 12,000-particle pool sooner. Each frame the galaxies share the available slots and skip excess births. The read-only Particles display shows the current live count. Particles use 24-byte storage with two-float octahedral unit-sphere positions, floating-point velocities, and no trail history. They draw as points. The whole sphere drifts on a Languid random walk.

**Parameters**: Friction, Core Mass, Black Hole, Orbit Spd, Arm Spin, Arm Pitch, Arm Sharpness, Arms, Emission Rate, Alpha, Particles

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Dynamo&resolution=Holosphere%20(96x20)" target="_blank"><img src="screenshots/Dynamo.png" alt="Dynamo" width="280"></a></td>
<td valign="top">

### Dynamo

A vertical strand of points — spaced across the complete sphere, including hidden cap nodes — drifts horizontally around the sphere, each row dragging the next under a gap constraint so the chain wavers like a wind-blown curtain. The strand leaves motion trails, is replicated three times around the sphere, periodically reverses direction, and tumbles under random-axis rotations, while periodic color wipes sweep freshly generated analogous palettes across it. Trails record one copy of the strand; each of the three copies and its replayed trail is drawn at its own rotation and each column's time.

**Parameters**: Speed, Gap, Trail Len, Trail Cap, Wipe Dur

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Thrusters&resolution=Holosphere%20(96x20)" target="_blank"><img src="screenshots/Thrusters.png" alt="Thrusters" width="280"></a></td>
<td valign="top">

### Thrusters

A central distorted ring (`Plot::DistortedRing`) warps and spins; periodic random "fires" kick it onto a new axis and bloom a pair of opposed thrust rings (`Plot::Ring`) that expand from a sub-pixel seed and fade out. The central ring draws each column at the pose and warp interpolated from the frame it last drew; a fire resets the warp, so that frame draws its current endpoint. Thrust rings keep the pose captured at their spawn and read growth and fade from their age at each column's time; a new spawn draws at the current endpoint.

**Parameters**: Radius, Alpha

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=FourStrokeStars" target="_blank"><img src="screenshots/FourStrokeStars.png" alt="FourStrokeStars" width="280"></a></td>
<td valign="top">

### FourStrokeStars

Eighteen five-pointed stars stay fixed on a Fibonacci spiral against neutral gray, or against black with Black Background. A spherical random walk supplies one direction to all eighteen stars. Their colors step through eight beats every half second over two hue pairs: each hue in turn fills the stars between dark and light edges, and between those beats the pair colors the leading and trailing edges around a neutral fill. Reverse Direction flips the cue on every star. Reference Polarity, on by default, paints full-contrast strips one edge width deep on the sides of each star that face toward and away from the direction. With it off, edge contrast scales with the edge's alignment to the local direction.

**Parameters**: Strength, Edge Width, Reference Polarity, Reverse Direction, Black Background

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=PlacedRingField" target="_blank"><img src="screenshots/PlacedRingField.png" alt="PlacedRingField" width="280"></a></td>
<td valign="top">

### PlacedRingField

A forward-plotted weave follows the edge midpoints of a selectable Platonic, Archimedean, or Catalan solid. The cube is the default. Underpassing strands fade out and back in at each crossing. Weave Fade sets the angular fade length on either side of the crossing, up to the length of the shorter incoming arc. Rotation and a stretching Möbius placement move the weave through stationary Fire Glow hex cells. The equirectangular pattern rounds Cell Scale to a whole number of horizontal lattice repeats so it wraps at the longitude seam.

**Parameters**: Base Mesh, Weave Fade (deg), Cell Scale, Cell Shape, Cell Softness, Cell Radius, Central Meridian, Singularity Fade, Palette Chroma, Palette Cycle Speed, Palette Mapping, Mapping Frequency, Mapping Phase, Mapping Gap, Mapping Gap Mode, Mapping Gap Profile, Phase Motion, Phase Oscillation Depth, Phase Oscillation Speed, Brightness Bottom, Brightness Top, Opacity at Value 0, Opacity at Value 1, Palette Mode, Palette Type, Palette Harmony, Palette Lightness Curve, Palette Name, Palette Name B, Brightness Envelope, Palette Hue, Palette Spread, Palette Lightness, Palette Lightness Range, Palette Mutation, Gradient Start R, Gradient Start G, Gradient Start B, Gradient Middle R, Gradient Middle G, Gradient Middle B, Gradient End R, Gradient End G, Gradient End B, Palette Diversity, Palette Contrast

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=ForkFest" target="_blank"><img src="screenshots/ForkFest.png" alt="ForkFest" width="280"></a></td>
<td valign="top">

### ForkFest

A spherical forest grows from seeded roots. Branches fork into new generations, bend through a noise field, and fade as they age. Plot draws individual anti-aliased paths. Scan rasterizes signed-distance strokes and joins neighboring branch segments. ForkFest is available in the simulator and firmware builds.

See the [branching parameter guide](branching.md) for examples of endpoint splits, side forks, fractal detail and stroke width.

**Presets**: Storm

**Parameters**: Growth Mode, Root Layout, Seeds, Depth, Branches, Angle, Skew, Spiral, Span Arc, Fork Scale, Vel Scale, Ang Jitter, Span Jitter, Prune, Mid Mode, Mid Lvls, Fork Depth, Mid Disp, Roughness, Mid Fork, Mid Bias, Leader, Tropism, Speed, Spawn Rate, Max Tips, Fade Curve, Fade Dur, Fork TTL, Noise Type, Steer Mode, Anim Noise, Evolution Boost, Noise Freq, Warp, Evolution, Octaves, Lacunar, Gain, Inertia, Color Mode, Palette, Stroke, Width, Taper, Glow

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=GnomonicStars" target="_blank"><img src="screenshots/GnomonicStars.png" alt="GnomonicStars" width="280"></a></td>
<td valign="top">

### GnomonicStars

A Fibonacci-spiral field of star-polygon SDFs, continuously deformed by an evolving Möbius warp (built on a gnomonic-projection transformer) and slowly tumbled by a Languid random walk.

**Parameters**: Points, Radius, Sides, Warp Speed, Debug BB

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=Raymarch" target="_blank"><img src="screenshots/Raymarch.png" alt="Raymarch" width="280"></a></td>
<td valign="top">

### Raymarch

Volumetric raymarcher that renders twisted tori at the vertices of a selectable placement solid. Its `uv-surface-noise` preset uses the 26-vertex disdyakis dodecahedron; the selector contains the 21 base solids that fit the 32-copy capacity. Each torus is ray-marched with `Scan::Volume::draw`, lit with metallic Blinn-Phong shading (half-Lambert diffuse, specular highlights, Fresnel rim), and independently tumbled by an energetic random walk. A separate random walk drives the camera orientation. A seamless two-axis UV noise field selects and hue-shifts the generated OKLCH palette across each torus surface through shared scalar sphere storage and hue-rotation color tables.

**Parameters**: Base Solid, Pulse Speed, Fill, Max Steps, Diffuse, Specular, Fresnel, Twist, AA Width, Hue Shift, Hue Noise Scale, Hue Noise Speed

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=DisplacementField" target="_blank"><img src="screenshots/DisplacementField.png" alt="DisplacementField" width="280"></a></td>
<td valign="top">

### DisplacementField

A stack of evenly spaced soft-stroked rings (`Scan::DistortedRingStack`) sharing one axis, each vertex displaced along the stack axis by a stack of displacement fields that alternate between the Noise and Balls presets (stable IDs `noise` and `balls`). In the Balls preset, cap-shaped bumps spawn at the world +Y pole on random meridians and fall to the world -Y pole at varying speeds, bowing the rings away from each falling ball; once the last ball lands, a two-octave world-space OpenSimplex noise field (octave 1 envelopes octave 2, so perturbations turn sparse wherever the envelope runs near zero) fades in from zero, dwells at full strength, then fades back out into the next Balls preset. Manual preset selection restores the authored parameters and holds advancement; Balls opens with visible bumps distributed along their fall, and Noise opens at full strength. Editing parameters restarts the current preset dwell and cancels its departure fade. Automatic advancement retains the fade, spawn-window, and drain timing. Ring colors sweep a circular analogous palette across the stack, with each fragment's hue rotated by the local displacement magnitude, and the palette slowly wipes to a freshly generated one every ~11 seconds.

**Parameters**: Alpha, Rings, Thickness, Ball Amp, Noise Amp, Scale 1, Scale 2, Hue Rotate, Flow Speed, Ball Min, Ball Max, Ball Rate, Speed Min, Speed Max

</td></tr></table>

<table border="0"><tr>
<td width="300"><a href="https://woundedlion.github.io/daydream/?effect=ShapeShifter" target="_blank"><img src="screenshots/ShapeShifter.png" alt="ShapeShifter" width="280"></a></td>
<td valign="top">

### ShapeShifter

P1 renders a continuous twisted star surface: each pixel takes the color of the smallest star in the radial family that contains it. The family uses 24 linear complex-scale intervals per hemisphere at its authored amplitude, with analytic first-arrival queries and area coverage at visible jumps. Both twist and orientation use the exact column time. P2 through P9 draw concentric polygon, star, or flower outlines through the `Plot` rasterizer and capture their sine-driven twist and orientation at column time. Moving planar contours use coherent screen chords and a quadratic display-pole chart walk; spherical contours use the shared column edge walk. Custom Triangle, Sawtooth, and Square waveforms retain frame-end twist while orientation follows column time. Stationary dense planar stars use direct sampled edges, with pole-crossing edges routed through the shared rasterizer and the same pre-shaded fragment shader. The rings span the full sphere radius under a selectable spacing law — **Spacing** is either uniform steps in radius or screen-balanced, which redistributes the rings away from the poles (subject to a density floor) so their on-screen spacing stays even — and **Alpha Falloff** picks each ring's alpha profile: a flat half, or full at the poles fading toward the equator. A selectable animated waveform offsets each ring's phase to twist the stack back and forth while a global random walk reorients the stack. Each preset dwells, then departs through a `Segue::Preset::Fade`: the whole stack fades out to black, the parameter set snaps to a fresh arrangement of spherical polygons, flowers, or stars inside that dark frame, and the stack fades back in — so two parameter sets never render on the same frame.

**Parameters**: Alpha, Shape, Count, Sides, Function, Amplitude, Speed, Opposite, Alpha Falloff, Spacing

</td></tr></table>





## Shader Authoring Workbench

The standalone [Shader workbench](https://woundedlion.github.io/daydream/tools/shader.html) provides the complete structural vocabulary and its pipeline-strip editor in a dedicated browser tab. The workbench opens current chain documents and offers the composed effects as editable sources. The firmware rosters contain only the promoted effects.

`ShaderChain` is the simulator authoring registry entry under
`HS_ENABLE_CHAIN_INTERPRETER`, which is rejected for Arduino builds. It
interprets an arbitrary compiled operator chain and registers parameters as
`{instance}.{field-id}`. `ShaderChainBindings` owns program admission, parameter
batches and complete versioned snapshots. Its operator clocks and generated
palette advance while the shared authored-preset pause is set. Current snapshots restore atomically; retired effect identities and snapshot formats are rejected.

Shipping composed effects are ordinary concrete `Effect` types. Each names one compile-time `Pullback::Pipeline`, a compact parameter and prepared-frame type, immutable stable preset IDs, and only the resources its graph uses. Its raster loop calls `Derived::shade(view, frame)` directly; there is no per-pixel function-pointer dispatch, family object, or universal Shader parameter block. The shared `Pullback::ComposedEffect` base contains only lifecycle work that is genuinely common: clocks, preset interpolation, parameter registration, palette/LUT ownership, narrow frame preparation, and the typed scan loop; its preset choreography and snapshot machinery come from the engine-level `ChoreographedEffect`. Generated palette evaluation remains in the shared `GenerativePalette` color stage rather than being copied into each effect.


Specs with `AUTHORED_TOPOLOGY = true` use authored parameter families for
catalog selectors. The preset generator retains selector indices, affine
fallback lattice periods, and source weighting and coverage in those families.
Each typed stage evaluates its own selector while its position and carrier
contract remain fixed by the pipeline. Static specializations keep their
policy selectors in the pipeline types and require them to agree across
presets. Both forms use versioned parameter snapshots.

Each editable source document lives under `patterns/*.shader.json`. The browser validates and canonicalizes a document before changing the live engine, matches its exact descriptor digest to a composed effect, and selects presets by immutable ID. Open/save preserves exhaustive chain, parameter, transition, and choreography data. Unknown or invalid semantics leave the current preview untouched. The current catalog maps each composed effect to its authoring document.

The shader is a *pullback*: it starts at a visible sphere point and walks backward through a chain of stages over four ranked carrier families — Sphere, Plane, Field, Color. A chain is any stage sequence that is non-decreasing in family rank with agreeing adjacent carriers, entering at `SphereSample` and exiting at `ColorSample`; each family boundary is crossed at most once. Both Shader preview and concrete effects call the same public kernels in `core/render/pullback.h`. Palette mapping is continuous preset state: a transition carries both mapping endpoints and interpolates their coordinates before the single palette sample, so changing Cup/Bell/Linear/Reverse does not require another pipeline or effect.

```
admission — when a document is applied

  Current document → validated chain → inactive program arena
                   → parameter/runtime validation → active ShaderChain program

shading — planar-source path through the shared Scan::Shader loop

  Rotate · Displace · Lens        (SPHERE endomorphisms)
       │ SphereSample
  Project                         (SPHERE → PLANE crossing)
       │ PlaneSample
  Warp × N                        (PLANE endomorphisms)
       │ PlaneSample
  Sample                          (PLANE → FIELD crossing)
       │ FieldSample
  Transfer · Coverage             (FIELD endomorphisms)
       │ FieldSample
  Colorize                        (FIELD → COLOR crossing)
       │ ColorSample
  Modulate × N                    (COLOR endomorphisms)
       │ ColorSample
  finish_color_sample
       │ straight-alpha Color4
  Canvas
```

The core catalog owns the reusable surface, lens, projection, planar-warp, source, material, and generated-color policies. The `Project` crossing rotates into the projection frame, projects, and embeds the projection's provenance and the sample point into the plane carrier. Each `Warp` stage advances the working coordinate and path accumulator, leaving provenance and sample point immutable. The `Sample` crossing consumes the provenance: it weights the raw signed field, ramps it into [0, 1], and folds projected coverage and domain coverage into the field carrier; `Transfer` and `Coverage` stages then reshape value and coverage. Colorize samples the palette. Its `ColorSample` carries the field and deferred color adjustments through ordered Modulate stages. `finish_color_sample` resolves those adjustments into straight-alpha `Color4`, which the scan sink premultiplies.

The stage contracts declare reference oracles and error metrics for fast square Peirce projection, the hue-rotation LUT, the optional palette Lab cache, and the optional baked hex-cell endpoint field. The palette and endpoint declarations live in `core/render/pullback/color.h` and `core/render/pullback/source.h`. Native tests compare KaleidoscopeMelt and KaleidoscopeSmooth presets with their document-built `ShaderChain` through `tests/composed_chain_fixture.h`. Operator parity lives in `tests/test_shader_chain.h`; `tests/test_effects.h` checks AshCloud's value-cutout endpoints (threshold 0 lights pixels; threshold 1 blanks the frame), and versioned chain snapshots have capture fixtures. Approximation capture tests compare the chain renderer with exact projection and color kernels. Teensy preprocessing excludes the interpreter.

### Composed-effect roster

| Effect ID | Concrete effect | Presets |
|---|---|---:|
| `alien-brain` | `AlienBrain` | 4 |
| `alien-ocean` | `AlienOcean` | 1 |
| `alien-core` | `AlienCore` | 1 |
| `kaleidoscope-mandala` | `KaleidoscopeMandala` | 2 |
| `grid-space` | `GridSpace` | 1 |
| `grid-worms` | `GridWorms` | 1 |
| `millefiori` | `Millefiori` | 1 |
| `kaleidoscope-melt` | `KaleidoscopeMelt` | 1 |
| `chromatic-lichen` | `ChromaticLichen` | 1 |
| `curl-flow` | `CurlFlow` | 1 |
| `mermaid-skin` | `MermaidSkin` | 1 |
| `jewel-melt` | `JewelMelt` | 1 |
| `ash-cloud` | `AshCloud` | 1 |
| `kaleidoscope-hex-oil` | `KaleidoscopeHexOil` | 2 |
| `kaleidoscope-stained-glass` | `KaleidoscopeStainedGlass` | 1 |
| `kaleidoscope-smooth` | `KaleidoscopeSmooth` | 4 |
| `kaleidoscope-hex-bright` | `KaleidoscopeHexBright` | 2 |
| `kaleidoscope-flowers` | `KaleidoscopeFlowers` | 3 |
| `cosmic-eyeball` | `CosmicEyeball` | 1 |
| `mobius-grid` | `MobiusGrid` | 2 |
| `involution` | `Involution` | 1 |
| `grid-warp` | `GridWarp` | 1 |
| `liquid-windows` | `LiquidWindows` | 1 |
| `iridescence` | `Iridescence` | 1 |
| `river-stones` | `RiverStones` | 2 |
| `filigree` | `Filigree` | 2 |
| `knotwork` | `Knotwork` | 11 |

These 27 effects form the product-only `shader-collection` group. Phantasm
assigns some entries fixed show windows and derives other entries from their
authored preset cycle. Frame budgets convert
to show seconds at the nominal 16 fps. A slower render cadence can leave a
cycle unfinished when its window ends. The playlist omits
KaleidoscopeStainedGlass.

The [device profile archive](profiles/README.md) and its indexes contain shipping captures, global-O3 references and supplemental variant reports. The shipping sweep reports steady render telemetry (`frame` minus buffer wait) from frame 2 through the last complete counter window under the shipping segment clip; setup frame 1 is separate, and subsequent transitions remain included. The reports identify source, frame scope, trailing exclusions and validator diagnostics. Measurements apply to the revisions and configurations recorded in those reports. The composed effects let the compiler inline the exact typed pipeline and discard every unused stage. The shared runtime and `GenerativePalette` color stage keep common lifecycle and palette machinery from being duplicated without introducing type erasure in the per-pixel call. No paired capture isolates specialization from the other structural differences, so the archive does not claim a dispatch-only speedup.

### Authoring vocabulary

The chain workbench selects ordered, labeled operator instances from the engine
catalog. Each instance registers its own `<label>.<field>` parameters. Rotation,
displacement and lenses are optional; planar warps may repeat within the chain
budgets and run in displayed order. Displacement before or after a lens is
expressed by that ordering. Camera motion is available on a selected rotation
operator; projection-frame spin and wander belong to the selected projection.
There is no universal camera parameter or pair of warp slots.

A planar source consumes Plane, so it follows a projection and any selected
planar warps.

The workbench preset rail edits the show order, dwell and timed edges.
Choosing a different planar source for a preset upgrades the stage to
`sample.planar.v1`. Its source kind varies per preset, and a timed edge blends
the two signed fields before weighting, coverage and colorization. Each
endpoint samples the working plane at its own preset controls. Same-kind
edges also blend samples when their source controls differ. When a translating affine
feeds River Stones, each hex pattern scrolls in its own cell spacing so both
patterns repeat continuously as the shared clock wraps.
Composed effects with fixed tessellation can enable this through
`Spec::SOURCE_MORPH` with their existing parameter layout.
When the endpoint lattices differ, every affine that translates or tracks
path length runs once per endpoint on that endpoint's lattice, along with the
warps between it and the source. A fallback period supplies a basis for a
source without a lattice. Nonperiodic sources can still shift at an affine
phase wrap.

A spherical source consumes Sphere directly. Selecting Spherical Noise,
Spherical Lissajous, Spherical Cells, Spherical Truchet, Spherical Knotwork or Tiling in the
workbench replaces projection, planar warps and the planar source. The skipped planar section is
hidden. Sphere transforms remain before
the source, and field transfers, cutouts, palettes and modulation remain after
it. Undo restores the previous chain, including its planar controls. Selecting a
planar source again inserts a projection and planar source with catalog defaults.

Spherical Lissajous winds around the Y axis while sweeping between poles.
Azimuth Turns and Polar Turns round to whole numbers. Ratios with a common
factor trace the primitive loop once. Azimuth Phase rotates the figure.
Line Thickness is the half-width in radians and Line Softness sets the
fraction that fades. The default value is normalized arc length. Fragment
Coordinate can repeat the entire loop or each pole-to-pole sweep. At crossings
both sweeps have independent palette coordinates. **Weave** alternates
which sweep passes over the other and controls the shadow on the lower
strand. A palette gap in the upper strand lets the lower strand show
through. At zero, the stroke with greater coverage goes on top.

Spherical Noise shares the engine's animated spherical noise kernel and octave
bases. Spherical Cells uses nearest-seed regions on the unit sphere. Its layout
selector offers the five Platonic solids' vertex sets, Fibonacci spacing and
deterministic scattered points. Count controls the generated layouts; the solid
layouts use their canonical vertex counts. Output lights the borders or the
cells, whose value is depth from the border to the seed. Border thickness and
softness use mean cell spacing as their unit. Border distance checks all rival
bisector planes. Seed changes scattered positions without consuming the
engine's global random stream. Fibonacci is a near-uniform layout, not a
geodesic subdivision.

Spherical Truchet lays arcs and over/under crossings on a polyhedral grid.
Solid selects the base polyhedron. The cube uses an equiangular grid, and the
tetrahedron and four Catalan solids use quadrilateral or kite charts. Grid
Density snaps to 1–16 cells per chart edge. Symmetry selects mirrored face
layouts or independent tiles. Weave Crossings sets the fraction of crossing
tiles, and Seed changes their placement and orientation. Line Thickness
is in cell units. Output selects Ribbons or Regions. Regions
softens the two-colour boundaries using Line Softness. In both spherical
Truchet and Knotwork, Line Softness sets the fraction of the ribbon half-width
used for the quintic fade. At 0 the edge is hard. At 1 the fade spans from
the centerline to the edge. The Ribbons output shares Knotwork's Profile and
Ribbon Border controls. At crossings,
the palette colors each visible strand before compositing the upper strand
over the shadowed lower strand.

| Operator family | Options | Input → output and controls |
|---|---|---|
| **Rotation** | Rotate | Sphere → Sphere; the instance's wander and spin speed |
| **Displacement** | Direct Lens, Curl Lens, Ripple Lens, Potential Lens, Rossby-Haurwitz Lens, Symmetric Lens | Sphere → Sphere; noise scale/strength/speed/basis, direct direction or curl integrator; ripple controls; potential terms (type, kind, l, m, amplitude, phase), drift and integrator; Rossby-Haurwitz omega, wave, drift, integrator and order; Symmetric speed, integrator, symmetry and kind |
| **Lens** | Glitch, Twist, Mobius, Kaleidoscope | Sphere → Sphere; lens-specific controls; kaleidoscope selects azimuthal, polyhedral or prism symmetry |
| **Projection** | Folded Sinusoidal, Stereographic, Gnomonic, Bonne Scaled, Peirce Layout, Peirce Scaled Fast Square, Airocean Scaled, Equirectangular, Tetrahedral Atlas, Cubic Atlas, Octahedral Atlas, Dodecahedral Atlas, Icosahedral Atlas, Cubed Sphere | Sphere → Plane; coordinates, projection provenance, weight and available edge distance; instance-specific frame/layout controls |
| **Planar warp** | Affine Warp, Wave Shear, Vortex, Vector Noise, Curl Flow, Mirror Tile, Polar Chart | Plane → Plane; independent parameters and clocks for each ordered instance |
| **Planar source** | Bands, Twin Wave, Spiral, Grid, Projected Noise, Tessellation | Plane → Field; source parameters, signal weighting and coverage choices |
| **Spherical source** | Spherical Noise, Spherical Lissajous, Spherical Cells, Spherical Truchet, Spherical Knotwork, Tiling | Sphere → Field; noise scale, speed, contrast and basis; Lissajous windings, phase and line controls; cell layout, count, seed, output and border controls; Truchet solid, symmetry, density, weave, seed, output and line controls; knotwork solid, symmetry, weave, seed, output and ribbon controls; tiling solid, edge or face output, line thickness and softness |
| **Value transfer** | Ridge, Iso Contour, Smooth Bands, Fragment Coordinate | Field → Field. Fragment Coordinate must immediately follow a source that supplies fragment registers. See [fragments in Pullback](subsystems.md#fragments-in-pullback). |
| **Coverage** | Value Cutout, Probability Coverage | Field → Field; deterministic cutout or per-frame stochastic coverage; projection-based coverage belongs to planar sources |
| **Colorize** | Cycling-generated, generated, procedural, gradient, mutating | Field → Color; palette-source selection, family-gated palette controls, mapping, brightness envelope and opacity. Phase Motion selects sine or triangle oscillation scaled by depth, or continuous motion that adds the phase clock even at zero depth. |
| **Modulation** | Pattern color modulation | Color → Color; ordered displacement, noise, sine, interference or grid layers affecting hue, lightness or opacity |

Probability Coverage performs a binary lighting trial per direction per frame,
multiplying existing coverage while retaining the field value for colorization.
Field Min and Field Max map the field to a clamped drive in [0, 1]. Uniform uses
that drive directly; Poisson uses the probability of at least one event,
`1 - exp(-rate * drive)`; Normal uses the CDF of a normal threshold distribution
truncated to [0, 1], with Mean and Deviation controls. Probability Min and
Probability Max set the probability floor and ceiling. Both range pairs are
sorted; equal field bounds form a step. Higher fields never reduce the chance
of lighting. Seed changes the random stream; repeated evaluations within a frame
agree, and runtime snapshots retain the frame clock. Each rendered frame rerolls
the mask, including while automatic preset cycling is paused. Insert it with
**+** in the shader tool's Field band before Colorize.

The **Twist Lens** rotates around its animated axis with a fixed total winding:
`a = Twist Distribution * 0.999` and
`angle(height) = 0.5 * Twist Angle * atanh(a * height) / atanh(a)`.
**Twist Angle (rad)** is the signed pole-to-pole rotation, from -96 to 96 radians;
its default is 2π, one complete wind. **Twist Distribution** defaults to 0.85 and
ranges from 0 to 1. Zero gives a linear height profile; increasing it redistributes
spacing toward the poles while preserving the total winding and the endpoint
rotations at ±half the Twist Angle. **Axis Phi (rad)** (0 to π) and **Axis
Lambda (rad)** (-π to π) set the axis's polar and azimuth angles; **Speed** and
**Drift** advance its polar and azimuth angles, respectively, in radians per
frame. Zero holds the corresponding angle; both at zero hold the authored axis.
A small flash lookup table and polynomial evaluate the profile without per-pixel
logarithms or inverse hyperbolic functions.

Ripple emits bursts of one to four waves, staggered by 16 frames. Burst Rate
sets how often a burst starts; zero stops new bursts after the initial burst.
Ripple Duration sets each wave's expansion time. Random Center selects a new
shared center for each burst and hides Center Azimuth and Center Polar; turning
it off uses those manual coordinates.

Projection **Frame** selects Identity, Spin/Wander or Spin/Wander Tilted.
Identity and Spin/Wander start aligned with the sphere axes, with +Y at the
north pole. Identity stays fixed; Spin/Wander advances from that alignment at
Projection Spin Speed and Projection Wander. With both rates zero from startup,
Spin/Wander matches Identity. Setting both rates back to zero holds the
accumulated orientation. Spin/Wander Tilted (`spin-wander-tilted`) advances the
same way from a quarter-turn about X that takes -Z onto -Y, which puts the
chart pole on the sphere's -Z axis. A composed Spec without an authored frame
parameter selects it with `ProjectionMotion::ANIMATED_TILTED`.

Gnomonic **Hemisphere** selects Folded, Front, Back or Mirrored. Folded
overlays antipodal points using `(x / y, z / y)`. Mirrored reflects the lower
hemisphere across the projection equator using `(x / |y|, z / |y|)`, so affine
translations move both halves in the same direction. Both modes retain the
equatorial singularity and its fade. Front and Back display only that half.

Planar-warp **Speed** advances its wrapped phase in cycles per frame.

**Tessellation** (`sample.tessellation.v3`) is a static cell field. **Kind**
selects square, hexagonal or triangular cells on a lattice of period
`p = 1 / Cell Scale` plane units. Square cells sit on the axis-aligned square
lattice; hexagonal cells and the vertices of triangular cells sit on the
hexagonal lattice with basis `(p, 0)`, `(p/2, p√3/2)`. **Fill** selects what
each cell draws. **Cells** is +1 inside a primitive centred on each cell and -1
outside: Cell Shape blends it from a circle at 0 to the cell's own polygon at 1
(a square, a hexagon with an edge facing each neighbour, or a triangle in the
cell's orientation), Cell Radius is its inradius and Cell Softness the
half-width of the symmetric ramp across its boundary. **Edges** is +1 within
Line Thickness of a cell edge and -1 inside the cells, ramped over Line
Softness. Lengths are in cell units, one cell inscribed diameter: `p` for
squares and hexagons and `p/√3` for triangles, so a radius below 0.5 stays
inside its cell for every kind. The pattern does not move; rotation and
translation come from an Affine Warp before it.

**Affine Warp** (`warp.affine.v4`) translates along the translation lattice of
the planar source it feeds, through any warps between them. Tessellation
reports the square or hexagonal lattice of its kind. Grid and Bands report
a square lattice of period `2π / Pattern Freq`. Bands rotates its lattice by
Angle.
Each phase turn moves Repeat Windings A and B
whole basis vectors, times a whole number of Repeat Cells, so the phase wrap is
seamless over that source. Its displacement contribution is the shortest offset
modulo that repeat lattice, so displacement-driven hue also reconnects across
the wrap; more Repeat Cells let hue travel further before it repeats. When the
source reports no lattice, the warp winds a square lattice of **Fallback
Lattice Period** (1/64–100 plane units) and its displacement is unwrapped.
Windings and Repeat Cells round to whole numbers and snap between presets.
Windings range over `[-8, 8]`. Rotation Rate is in radians per phase cycle
over `[-8π, 8π]`; its continuous rate is `Speed × Rotation Rate`. Shear
oscillates, and Scale X/Y move logarithmically between reciprocal extrema. A
later nonperiodic warp can still expose the translation reset. **Path Length**
(`path-length`, on by default) selects whether the step contributes to the
displacement a colorizer or modulation reads; off reports none. Composed effects
fix it per affine stage.

Planar sources carry only motion that changes their shape; an Affine Warp
placed immediately before a source supplies its translation and rotation.
**Grid** (`sample.grid.v4`) samples
`sin(x + c·sin(y + φ)) · cos(y + c·cos(x − φ))` at Pattern Freq-scaled
coordinates, blended by Pattern Mix toward the direct product `sin(x)·cos(y)`;
Speed advances the coupling phase φ in radians per frame and Complexity sets
`c`. Zero Complexity or a Pattern Mix of 1 draws the direct product. Its
translation lattice holds while the scaled coordinates stay inside the source's
±4096 clamp. **Twin Wave** (`sample.twin-wave.v3`) samples
`½(sin(x + φ) + sin(x·cos θ + y·sin θ + ψ))`; Speed advances φ, Drift advances
ψ at Drift × Speed, and Source Angle Speed turns the angle θ between the waves.
With θ turning, the waves move relative to each other, so these clocks stay in
the source. It reports no lattice.
**Bands** (`sample.bands.v1`) draws parallel sine bands in the projection plane:
`sin(Pattern Freq * (y * cos(Angle) - x * sin(Angle)))`. Angle is in radians,
measured counterclockwise from horizontal. At zero Angle the bands vary only
along plane Y, so Equirectangular with the default frame, zero motion rates
and no plane warps produces latitude rings. Other projections bend the same straight bands
according to their charts. Use an Affine Warp to translate or rotate them over
time; the source itself has no clock.

**Spiral** (`sample.spiral.v3`) is the stationary Archimedean spiral
`sin(r − Arms·azimuth)`; Arms rounds to whole and snaps between presets, and
zero Arms draws concentric rings around the plane origin. Spiral uses plane
radius and azimuth under the **Plane** coordinate system. **Equirectangular**
reads warped plane X as longitude and Y as latitude, reconstructs the spherical
direction, and evaluates `sin(Pattern Freq * angular_distance - Arms * azimuth)`
around the selected winding center. **Center Azimuth** and **Center Polar Angle**
position that center in the projection frame; zero polar angle is north. Plane
warps still act on the input longitude and latitude before sampling. The
workbench's scratch chain defaults to Equirectangular projection and this
north-centered Spiral. Existing shaders retain Plane coordinates by default.
Longitude wraps by a full turn before spherical sampling, so the winding
joins across the chart seam at any center position. Plane warps must preserve
the longitude wrap to retain that continuity.

Mirror Tile scrolls one local X cell while its Y offset remains manual.
Polar Chart advances Angular Phase by one turn while Radial Phase remains
manual. Wave Shear advances its wave, Vortex orbits its center, and the projected
noise warps advance their noise field.

Polar Chart may precede other compatible Plane operators, including Vortex,
and can feed any planar source. The pattern's periodicity determines whether
its angular seam is continuous. The validator does not enforce a whole-period
product or a special two-slot order.
Projected Noise may follow compatible projections, including Bonne, Peirce and
Airocean. Admission checks carrier agreement, field domains, budgets and
declared dependencies; there is no blanket cut-topology exclusion for noise.

Controls use their parameter declarations and catalog `gated_by` conditions.
For example, projection spin/wander require a spin-wander frame, edge width
requires edge-fade or edge-fade-squared coverage, or an edge-fade warp envelope, and brightness
endpoints require a brightness envelope. Deactivation dims the controls without removing their stored values.
The exact fields and ranges come from the selected operator instances.

The color card selects the palette source and its family-gated controls, plus palette mapping, brightness and value opacity. Add
**Modulation** stages after it to stack color effects. Each layer selects a
source, an affected color property and an amount; layers run in chain order.
They can be added, removed, disabled and reordered independently.

**Displacement** uses accumulated path length supplied by displacement and warp
operators. Opposing warps contribute both traveled distances rather than canceling
as a net offset. With **Hue rotation**, amount is turns per unit of traveled
distance. This replaces the separate Hue Shift Mode control.

Noise, sine, interference and smooth-grid sources sample the sphere direction
carried through the chain. Each layer chooses hue rotation, opacity or positive
lightness lift; noise additionally selects direct or baked-cube evaluation.
Layer clocks continue advancing when disabled or at zero amount. Imports reject
documents that use retired modulation operators.

Projection seams use provenance supplied by the projection kernel. **Edge
Fade** gives both sides of a paired cut the authored fade; glued and periodic
edges do not fade. Edge-fade coverage and warp envelopes require a projection
that supplies edge distance. **Singularity Fade** affects projection weight;
projection-weight coverage carries that attenuation into alpha independently
of signal weighting.

The document store validates candidate edits before committing them; parameter
edits also pass their engine-admission callback. A refused edit reports
diagnostics and retains the previous committed document and preview. It does not
keep an incompatible chain
pending. Ordinary effect parameter APIs separately report requested and accepted
values and warnings. Composed-effect preset choreography interpolates parameters
within each effect's fixed pipeline. For these composed effects, **Pause
Presets** stops automatic preset selection and freezes an in-flight parameter
transition, which resumes where it stopped after unpausing. The chain host's
operator and palette clocks keep advancing while its authored-preset pause is
set.

The simulator interprets admitted chains even when they have no promoted
firmware match. Firmware can build the 27 promoted fixed descriptors. A
catalog choice alone does not promise a Teensy specialization.

The `ComposedEffect` derivation layer in `composed_policies.h` selects source, warp, surface and lens policies from their parameter families with `SourcePolicyFor`, `WarpPolicyFor`, `SurfacePolicyFor` and `LensPolicyFor`. `tests/composed_effect/derivation_reach.h` checks at compile time that every source, warp, displacement and lens operator family derives a composed policy. Opaque coverage is supported by the composed layer although no shipped composed effect selects it. Projected Noise has a composed policy, but no shipped Spec selects it. Value Cutout is reachable and selected by Ash Cloud.

## Legacy Effects (`effects_legacy.h`)

TheMatrix, ChainWiggle, RingRotate, RingTwist, Curves, Kaleidoscope, StarsFade, DotTrails, Burnout, Fire, Spinner, Spiral, WaveTrails, RingTrails — built before the current engine and using an older rendering API. Functional but not representative of current architecture.
