# Holosphere

[▶ Play with the live WebAssembly simulator](https://woundedlion.github.io/daydream/)

[📖 API documentation (Doxygen)](https://woundedlion.github.io/pov/)

---

<p align="center">
  <a href="https://woundedlion.github.io/daydream/?effect=IslamicStars" target="_blank"><img src="docs/screenshots/IslamicStars.png" alt="Holosphere — IslamicStars effect" width="640"></a>
</p>

Holosphere is a persistence-of-vision (POV) LED sphere and its real-time simulator. The device spins a strip of LEDs at 480 RPM while Teensy microcontrollers fire pixels at microsecond intervals, painting full-color imagery onto the surface of a virtual sphere. The simulator compiles the same C++ effects to WebAssembly and renders them in a browser.

The project spans **two repositories** that ship as one product:

| Repo | Role | What lives here |
|---|---|---|
| [**Holosphere**](https://github.com/woundedlion/pov) | C++ engine + firmware | All rendering code, effects, hardware drivers (`pov_single.h`, `pov_segmented.h`), the Emscripten/WASM target, unit tests, and this README. |
| [**daydream**](https://github.com/woundedlion/daydream) | Web simulator | Three.js renderer, GUI and sidebar, recorder, segmented-POV Web Workers, standalone design tools, and the installed `generated/holosphere_wasm.{js,wasm}` engine build. |

Holosphere's WASM install step writes the engine module and everything the simulator mirrors from this repository into a sibling `daydream/` checkout ([§8.2](#82-wasm-build)). The live demo is daydream served from GitHub Pages.

---

## Quickstart

To explore effects, open the [live simulator](https://woundedlion.github.io/daydream/).

For local development:

1. Clone Holosphere and daydream as sibling directories.
2. Install Python with pip, Node.js with npm, Ninja and Emscripten. The tested tool versions are pinned in `tools/build_pins.py`, and each repository's `package.json` declares its Node requirement. Install the pinned host development tools with pip (including CMake and `just`):

   ```bash
   python -m pip install --require-hashes -r requirements/dev.txt
   ```

3. Install Emscripten in the sibling `../emsdk` checkout (or set `EMSDK` to its location), then build and install the engine from Holosphere:

   ```bash
   just install
   ```

4. In daydream, run `npm ci`, then `python -m http.server 8000 --bind 127.0.0.1`, and open <http://127.0.0.1:8000>.

**Troubleshooting.** The WASM recipes load the Emscripten environment automatically; check `EMSDK` if your SDK lives outside `../emsdk`. If daydream's provenance test reports a bundle mismatch, rerun `just install` to refresh the engine and its provenance together. Documentation checks read the daydream revision pinned in `tools/build_pins.py` from the sibling repository's history. If the revision is unavailable, run `git fetch` in daydream. The checked-out revision does not matter.

[§8 Building and Testing](#8-building-and-testing) covers native tests, firmware uploads and CI.

## Table of Contents

1. [Hardware](#1-hardware)
2. [Architecture](#2-architecture)
3. [Design Decisions](#3-design-decisions)
4. [Frame Lifecycle](#4-frame-lifecycle)
5. [Rendering](#5-rendering)
   - [5.1 Rendering Paths at a Glance](#51-rendering-paths-at-a-glance)
   - [5.2 Shared Building Blocks](#52-shared-building-blocks)
   - [5.3 Forward Rendering: Scan](#53-forward-rendering-scan)
   - [5.4 Forward Rendering: Plot](#54-forward-rendering-plot)
   - [5.5 Full-Screen Shading](#55-full-screen-shading)
   - [5.6 Pullback Shading](#56-pullback-shading)
   - [5.7 Raycasting and Raymarching](#57-raycasting-and-raymarching)
   - [5.8 The Filter Pipeline](#58-the-filter-pipeline)
6. [Effects](#6-effects)
7. [The Web Simulator (Daydream)](#7-the-web-simulator-daydream)
8. [Building and Testing](#8-building-and-testing)
9. [Repository Map](#9-repository-map)

- [License](#license)

---

## 1. Hardware

Two physical targets share the same rendering engine.

### 1.1 Holosphere (2015)

| Component | Detail |
|---|---|
| Controller | Teensy 4.0 (600 MHz ARM Cortex-M7) |
| LEDs | 40-pixel addressable strip (20 per half-arm, two-arm rotation) |
| Protocol | SPI via FastLED (WS2801 at 6 MHz) or DMA (HD107S at 12 MHz) |
| Rotation | 480 RPM (8 revolutions/second) |
| Virtual resolution | 96 × 20 |
| Driver | `POVDisplay<40, 480>` in `pov_single.h` |
| Pin assignments | DATA: pin 11, CLOCK: pin 13, RANDOM seed pin 15: legacy effects only |

### 1.2 Phantasm

| Component | Detail |
|---|---|
| Controllers | 4× Teensy 4.0 by default; optional 8× firmware profile (600 MHz ARM Cortex-M7) |
| LEDs | 288 total: 72 per segment at N=4, 36 per segment at N=8 |
| Protocol | DMA (HD107S at 24 MHz) |
| Rotation | 480 RPM (8 revolutions/second), 16 FPS from 2 sides of the ring |
| Virtual resolution | 288 × 144 |
| Driver | `POVSegmented<288, N, 480>` in `pov_segmented.h`, `N ∈ {4, 8}` (even power of two; `N=2` exceeds the per-column DMA budget at 288 px/480 RPM) |
| Synchronization | 1-wire: count-coded sync symbols from segment 0 discipline a per-board flywheel timebase (`hardware/pov_sync.h`) |
| Pin assignments | ID: pins 21–22 at N=4, plus pin 23 at N=8; Sync: rev 1.1 pin 3 (shared — master drives, downstream receive); rev 1.2 TX pin 4 via U1 (held LOW on downstream boards), RX pin 3, master-enable: pin 5, SPI: pins 11 + 13 |

### 1.3 How the Image Forms

> **Photosensitivity warning.** At 480 RPM the sphere flickers 16 times per
> second (16 Hz). This may affect people with photosensitive epilepsy.

Each revolution takes about 125 ms. The LED strip is mounted on both sides of a rotating arm: the top half of the strip paints one hemisphere and the bottom half paints the opposite one, and the two arms sit half a turn apart in azimuth. Half a revolution therefore paints a complete sphere, and each revolution delivers two frames — one per side.

A new column is painted every `1,000,000 / (RPM/60) / W` microseconds — about 1302 µs for Holosphere's 96 columns and 434 µs for Phantasm's 288. On Holosphere an IntervalTimer ISR advances one column per fire; on Phantasm each board's flywheel ISR derives the column from the CPU cycle counter ([Hardware Drivers](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#hardware-drivers-dma_ledh-pov_singleh-pov_segmentedh)).

---

## 2. Architecture

### 2.1 Layers

Firmware, WebAssembly and native test targets share one engine:

```text
C++ codebase
  effects/ (54 visual algorithms) + workbench/
              |
  core/                       Rendering engine
    scan / plot -> filter pipeline -> Canvas pixel buffer
    pullback / raycast -> Scan::Shader -> Canvas pixel buffer
              |
  targets/                    Build entry points
    Holosphere/ + Phantasm/ -> hardware/ POV and DMA drivers -> Teensy LEDs
    wasm/                  -> Emscripten -> daydream Three.js simulator
  tests/                   -> native host tests
```

- **`effects/`** holds the visual effects. Each one renders a frame into a `Canvas` using engine primitives ([§6](#6-effects)).
- **`core/`** is the engine: math, geometry, memory, color, animation, the rasterizers and shaders ([§5](#5-rendering)), and the effect control surface (parameters, presets, choreography).
- **`hardware/`** drives the LEDs: the single-board and segmented POV drivers, DMA LED controller and multi-board frame sync.
- **`targets/`** has one entry point per build: the Holosphere, Phantasm, Bench and Profile firmware sketches, the WASM bridge, and the effect rosters they register.

The engine's subsystems — shaders, rasterizers, animation, transformers, memory, color, meshes, generators, presets, math kernels, spatial queries and hardware drivers — are documented in depth in [`docs/subsystems.md`](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md). Every effect is catalogued in [`docs/effects.md`](https://github.com/woundedlion/pov/blob/master/docs/effects.md).

### 2.2 Compile-Time Resolution

Resolution-dependent effects and pipeline stages are templated on `<int W, int H>`:

```cpp
template <int W, int H> class HopfFibration : public Effect { ... };
template <int W, int H, typename... Filters> struct Pipeline { ... };
```

The compiler specializes these templates for each supported resolution: `<96, 20>` for Holosphere and `<288, 144>` for Phantasm. The simulator and test suite build both. Shared interfaces such as `Canvas` and `Effect` take runtime dimensions, and resolution-independent geometry types need no template parameters.

### 2.3 Platform Abstraction

`core/platform/platform.h` hides the target-specific differences:

| Symbol | Arduino/Teensy | WASM/Desktop |
|---|---|---|
| `DMAMEM` | Teensy DMA-accessible RAM segment | No-op macro |
| `hs::log()` | `Serial.println()` | `vprintf`/`printf` |
| `hs::millis()` | `::millis()` | `std::chrono` |
| `hs::rand_f()` | `Pcg32(1337)` | `Pcg32(1337)` |
| `hs::disable_interrupts()` | `noInterrupts()` | No-op |
| `CRGB`, `CHSV` | FastLED types | Struct mocks |

The host-side mocks — the `CRGB`/`CHSV` structs plus the rest of the emulated Arduino/FastLED surface (`random8`, `beatsin8`, `SerialMock`, …) — live in `platform/arduino_mocks.h`, included from `core/platform/platform.h`'s non-Arduino branch.

### 2.4 Coordinate Conventions

- **Y-up Cartesian**: `Vector(x, y, z)` — `y` is the vertical axis
- **Spherical**: `theta` = azimuth (longitude), `phi` = polar angle from +Y (co-latitude)
- **Pixel mapping**: columns map to longitude; rows sample the calibrated LED-center span with `phi = north + y*(south-north)/(H-1)`.
- **Display geometry**: the LED rows do not reach the poles. Firmware uses provisional LED-center endpoints from `math/display_geometry.h`; daydream defaults to full coverage and offers Top cap (%, next frame) and Bottom cap (%, next frame) in the global controls. Both endpoint rows are latitude rings, and antialias contributions that fall in the missing rows are discarded. The ideal profile explicitly includes both poles.
- **SDF distances**: shape-specific signed distance reports. Rings and spherical primitives use angular units; PlanarPolygon, Star and Flower use chart distances. `SDF::Face` uses gnomonic tangent-plane distance for small faces and `atan` of that distance for larger faces; the latter is angular but is not a metric geodesic distance. Each shape's `size` uses its corresponding distance units.
- All geometry LUTs (`PhiLUT<H>`, `TrigLUT<W,H>`) are pre-computed eagerly via `init_geometry_luts()` at engine setup

```
   Side view (looking down −Z):          Bottom view (looking toward +Y):

         +Y (φ=0, north pole)                   +Z (θ=π/2)
          │                                      │
          │  ╱ point P                           │
          │ ╱φ                                   │  ╱ point P
          │╱                                    │ ╱θ
  ────────●────────  equator (φ=π/2)    ────────●────────  +X (θ=0)
          │                                      │
          │                                      │
         −Y (φ=π, south pole)                   −Z (θ=3π/2)

   Pixel canvas → sphere:
      x ∈ [0, W)  →  θ ∈ [0, 2π)    column wraps around the equator (x=0 at +X)
      y ∈ [0, H)  →  φ ∈ [north, south]     row 0 is the northernmost LED row
                    ideal profile [0, π]; firmware: calibrated LED span
```

---

## 3. Design Decisions

These decisions shape much of the engine, and the rest of this document assumes them.

### 3.1 Why 16-bit Linear Color?

Most LED art codebases use gamma-corrected 8-bit values throughout and blend in sRGB space. That produces muddy mixes: red + blue gives dark purple instead of magenta. Holosphere blends in linear light at 16-bit precision and packs linear 8-bit PWM with adaptive per-pixel 5-bit brightness at the HD107S hardware output. The improvement is most visible in soft gradients and multi-layer alpha compositing. Palette interpolation goes a step further, into the OKLCH perceptual color space, with shortest-arc hue interpolation that avoids the red→green→blue detour.

### 3.2 Why Compile-Time Resolution?

Templating on `<W, H>` lets the compiler fold resolution-dependent constants in coordinate transforms, bounding-box computations and LUT indexing. Values that depend on scene data are still computed at runtime. Each hardware image runs only its own specialization, so generality costs nothing at runtime; the price is binary size, because each supported resolution is a separate instantiation.

### 3.3 Why Arena Allocation?

The Teensy heap fragments under heavy mesh subdivision, so the engine avoids it: it carves a single fixed block (`GLOBAL_ARENA_SIZE`) into a persistent arena and two scratch arenas, which gives deterministic memory behavior: persistent data is allocated once and kept, and scratch data is RAII-scoped to the function that needs it.

- `configure_arenas()` repartitions the block during effect initialization and discards existing arena allocations. `resplit_arenas()` repartitions mid-run with empty scratch arenas and preserves persistent allocations.
- Geometry functions take explicit arenas — Conway operators take `(Arena& target, Arena& temp)`, generators take `(Arena& a, Arena& b)` — so the memory layout of heavy geometric operations is visible at every call site.
- Scratch lifetimes are LIFO: a callback allocates only under its own `ScratchScope` and never calls `reset()`, which would invalidate its caller's live buffers.

[Memory Architecture](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#memory-architecture-memoryh-memorycpp) describes global scratch use and the compaction machinery.

### 3.4 Why the ISR Double Buffer?

Pixel data must be ready before each column interval fires ([§1.3](#13-how-the-image-forms)). Rendering inside the ISR would block the main loop, so the main loop renders freely into a back buffer while the ISR reads a separate front buffer. `queue_frame()` publishes the finished buffer with a release store to `next`, paired with the ISR's acquire load in `advance_display()` when adopting it. [§4](#4-frame-lifecycle) walks through the mechanics.

### 3.5 Why Fail-Fast (`HS_CHECK`)?

On an unattended board, a corrupted arena can ship garbage to the LEDs with no debugger or serial monitor to expose the cause. So invariant violations *trap at the violation site* instead of being masked by bounded fallbacks.

**How it works.** `HS_CHECK(cond, fmt, ...)` (`core/platform/platform.h`) takes a mandatory condition and an optional printf-style message saying *what* went wrong — on a headless board that message is the whole post-mortem, so a bare `HS_CHECK(cond)` is the degenerate case. On failure, `hs::check_fail()` formats the message into a fixed stack buffer (no heap, so it is safe from a corrupted-arena or OOM context), logs `HS_CHECK failed: <basename>:<line> <message>` on the device, adds `(<cond>)` on host builds, **flushes** the log so a release build emits it, and calls `__builtin_trap()`. The device path uses newlib's integer-only `vsniprintf` to keep the float formatter out of ITCM. When the condition holds, the check is a single predicted-not-taken branch. Unlike `assert()` it is **not** stripped by `NDEBUG`; the device build defines `NDEBUG` only to keep newlib's `__assert_func`→`fprintf` (and all of stdio) out of the image.

**Where it goes.** `HS_CHECK` guards seams where a violation is a logic or sizing bug with no valid recovery: container growth, arena OOM, capacity and bounds guards at allocation, registration and configuration sites, and checked accessors that run per control point (such as `StaticCircularBuffer::operator[]`). It stays out of per-pixel loops, which index raw storage directly; hot paths that need a check use `HS_AUDIT_CHECK`, backed by an `HS_CHECK` at the corresponding bind or setup site. The audit traps on failure when `HS_ENABLE_STRUCTURAL_AUDITS=1`, as in targets using `hs_test_support`. Otherwise it compiles out, including on device. Guarded math helpers with no bind seam keep an `HS_CHECK` on the hot path to catch degenerate inputs before they produce NaNs. These include `Vector::normalized()`, `Quaternion::normalized()`, `parallel_transport()`, `angle_between()` and the polyhedral kaleidoscope lenses' unconverged-fold fallthrough. Raw `assert` is rejected in engine sources (`tests/check_death_pins.py`).

Genuinely *transient* conditions (a DMA overrun, a dropped frame) are not invariant violations and get bounded, soft handling instead. The native test suite includes a death harness that confirms reachable traps actually fire (`STATUS_ILLEGAL_INSTRUCTION` on Windows, `SIGTRAP` on other AArch64 hosts and `SIGILL` elsewhere).

---

## 4. Frame Lifecycle

Every effect renders a frame inside `draw_frame()`. The `Canvas` object brackets that work, and the target decides how the finished buffer reaches the LEDs or the browser.

### 4.1 The Canvas

`Canvas` is a RAII scope guard for one frame. Constructing it acquires the next write buffer; destroying it queues the finished frame for display.

```cpp
void draw_frame() override {
    Canvas canvas(*this);   // advance_buffer() — grab write buffer
                            // clear buffer if !persist_pixels && !replaces_frame
    // ... render here using canvas(x, y) = pixel ...
}                           // ~Canvas() — queue_frame()
```

`canvas(x, y)` is a direct array subscript into the write buffer (`bufs[cur][y * width + x]`): bounds are audited (`HS_AUDIT_CHECK`) in the native test builds and unchecked in WASM and firmware builds, and there is no virtual dispatch.

The clear covers only the current display clip unless a filter declares `reads_outside_band`. Rendering a full frame and sampling old framebuffer contents outside the band are separate properties: `World::Trails` needs the former, while `Pixel::Feedback` needs both. The margin-expanded render band is otherwise write-only scratch; its width is the pipeline's `total_segment_margin` — the sum of each filter's `segment_margin` (how far the stage's output lands from the plotted position), floored at 1. Filtered effects derive all three properties from their pipelines ([§6.3](#63-the-effectconfig-flags)).

### 4.2 Hardware Path

On a single board, `POVDisplay` runs the following frame cycle.

```
Main Loop (draw_frame)                    ISR (show_col, fires every N µs)
─────────────────────────────────         ─────────────────────────────────
                                          Timer fires at column interval
POVDisplay<S,RPM>::show<Effect>()
  IntervalTimer::begin(show_col, interval)

  effect->draw_frame():
    Canvas canvas(*effect)               ISR reads from bufs[prev]
      ↓ advance_buffer()                 for y in 0..S/2:
      ↓ (copies prev if persist_pixels)    leds[S/2 - y - 1] = get_pixel(x, y)
      ↓                                    leds[S/2 + y]     = get_pixel(x±W/2, y)
    [effect renders to bufs[cur]]
      ↓                                  FastLED.show()
    ~Canvas():                           if strobe_columns(): FastLED.showColor(black)
      queue_frame()                      x = (x+1) % width
      ↓ next = cur (interrupt-safe)      if x==0 || x==width/2:
                                           advance_display()  (prev = next)
                                           [new frame begins displaying]
```

Three `std::atomic<int>` indices manage the double buffer:

| Index | Role |
|---|---|
| `cur` | Which buffer the main loop is currently writing |
| `next` | The last completed frame (queued by `queue_frame()`) |
| `prev` | The frame the ISR is currently reading |

The ISR never touches `cur`. The main loop publishes `next` with a release store in `queue_frame()`. The ISR's acquire load in `advance_display()` adopts it at every half-revolution, flipping `prev` to `next`.

Phantasm's [`POVSegmented` driver](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#multi-teensy-segmented-pov-driver-pov_segmentedh) primes both column halves of each board's row band. Subsequent draws cover the half assigned to the target frame. Effects with `needs_full_frame()` or `persists_pixels()` draw the full canvas from the start. The flywheel ISR derives the column from the cycle counter. Before reading the display buffer, `pack_column()` publishes any completed frame whose window is due or overdue, even mid-window.

The two framebuffers live in Teensy DMAMEM (OCRAM): at 288×144 each 16-bit RGB buffer is 243 KiB, too large for DTCM alongside the stack and hot data. They are software render targets that the ISR reads and packs into the LED controller's protocol frame; they are never DMA'd themselves. The eDMA TX buffer is `HD107SFrame::buffer`, inside the controller.

```cpp
static DMAMEM Pixel buffer_a[MAX_W * MAX_H];
static DMAMEM Pixel buffer_b[MAX_W * MAX_H];
```

### 4.3 WASM Path

In the simulator there is no ISR. `HolosphereEngine::drawFrame()` calls `draw_frame()` then `advance_display()` directly. The pixel buffer is a flat 16-bit array that is read back by JavaScript as a zero-copy `typed_memory_view`:

```
C++: wasmEngine.drawFrame()
       → currentEffect->draw_frame()
       → currentEffect->advance_display()
       → copy Pixel(r,g,b) into pixelBuffer as uint16_t triples

JS:  wasmEngine.getPixels()
       → Uint16Array view into WASM linear memory (no copy)
       → bound as the instanced dot-mesh's `instanceColor` attribute, declared
         `normalized` so the GPU scales 0–65535 → 0–1 (no JS-side divide)
       → WebGL renderer
```

[§7.2](#72-the-wasm-bridge) documents the bridge API and the rules for keeping that view valid.

---

## 5. Rendering

An effect turns a description of a scene into colored pixels. The engine offers several ways to do that, and an effect can mix them in one frame.

### 5.1 Rendering Paths at a Glance

The paths fall into two families:

- **Forward rendering** starts from geometry — shapes, curves, meshes, particles — and finds the pixels it covers. Each covered pixel becomes a *plot* that flows through the [filter pipeline](#58-the-filter-pipeline) before it is blended into the canvas.
- **Inverse rendering** starts from each pixel's unit view direction and computes that pixel's color directly. It suits fields, patterns and volumes that cover the whole sphere.

| Path | Family | Input | Entry points | Output | Example effects |
|---|---|---|---|---|---|
| [Scan](#53-forward-rendering-scan) | Forward | Analytic shapes and mesh faces with a signed distance | `Scan::Ring`, `Scan::Star`, `Scan::Mesh`, … (`scan.h`, `sdf.h`) | Filter pipeline | IslamicStars, HankinSolids, RingSpin |
| [Plot](#54-forward-rendering-plot) | Forward | Lines, curves, wireframes and particle trails | `Plot::Line`, `Plot::Multiline`, `Plot::Mesh`, `Plot::ParticleSystem`, `Plot::BranchForest`, … (`plot.h`) | Filter pipeline | HopfFibration, Fishbowl, ForkFest, MeshFeedback |
| [Full-screen shading](#55-full-screen-shading) | Inverse | A shader evaluated at every pixel's direction | `Scan::Shader::draw*` (`scan.h`) | Replaces canvas pixels | SphericalHarmonics, BZReactionDiffusion |
| [Pullback](#56-pullback-shading) | Inverse | A typed chain of stages that maps a view direction to a color | `Pullback::Pipeline` (`core/render/pullback.h`), `Pullback::ComposedEffect` (`pullback/composed_effect.h`) | Full-screen shading | AlienOcean, the Kaleidoscope family, MobiusGrid |
| [Raycasting](#57-raycasting-and-raymarching) | Inverse | Rays cast from the display into a 3D scene or 4D slice | `Scan::Volume`, `Raycast::` (`render/ray.h`), `Pullback::RayStage` | Filter pipeline (`Scan::Volume`) or full-screen shading (`Raycast`) | Raymarch, HyperLattice |

```text
 Forward                                          Inverse
 ───────                                          ───────
 Generate ─▸ Transform ─▸ ┬─ Scan (SDF coverage)   view direction per pixel
 (meshes,    (rotate,     ├─ Plot (curve samples)        │
  curves,     ripple,     └─ Scan::Volume (march)        ├─ pullback chain ─────┐
  particles)  noise)              │                      ├─ Raycast renderer ───┤
                                  ▼                      └─ custom shader ──────┤
                     filter pipeline                                            ▼
                  (World ─▸ Screen ─▸ Pixel)                       Scan::Shader (per pixel)
                                  │                                             │
                                  └─────────────▸  Canvas  ◂────────────────────┘
```

### 5.2 Shared Building Blocks

**Fragments and shaders.** All rasterizers share one shading model. A rasterizer fills a `Fragment` (`render/shading.h`) — the position on the sphere, four general-purpose registers (`v0`–`v3`), a size metric, an age, and an output color — and calls the effect's shader, which reads the registers and writes the color:

```cpp
auto shader = [&](const math::Vector &p, Fragment &f) {
    float t = f.v0;           // read: normalized progress from the rasterizer
    f.color = palette.get(t); // write: color from a palette lookup
};
Scan::Ring::draw<W, H>(pipeline, canvas, Render::Ring(basis, radius), thickness,
                       shader);
```

A `FragmentShaderRef` runs per pixel or per sample; an optional `VertexShaderRef` runs once per control point or pixel center to set up expensive shared state. Both are zero-allocation `FunctionRef` callables, safe on Teensy. Each rasterizer family fills the registers with its own documented convention ([Shader Interface](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#the-shader-interface)).

**Generate and transform.** Forward paths usually start with geometry built in the arenas: meshes from the solids registry (`Solids::get_by_name()`), Hankin patterns (`MeshOps::hankin`), Fibonacci lattices, or particle positions from physics. The `generate()` wrapper manages arena lifetime. Transformers then deform the geometry in world space — ripples, noise displacement, Möbius warps, quaternion rotation — and chain through `MeshOps::transform(input, output, arena, ripple, orient)` ([Geometry Transformers](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#geometry-transformers-transformerh)).

### 5.3 Forward Rendering: Scan

A `ScanRef` accepts pipelines that satisfy `Scan::leaves_world_unmoved` for direct scanning.
Typed pipelines satisfying `Scan::pulls_back_world` can include leading world transforms
such as `Filter::World::Orient`. Scan [pulls them back at each column's sweep time](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#shader-signatures).
Use `Scan::ColumnBasisScope` or `Scan::VolumeColumns` for column-time placement.

The Scan path rasterizes analytic shapes described by signed distance functions. `sdf.h` defines the shapes, and each one answers three questions:

1. **`get_vertical_bounds()`** — which rows can it touch? Only these rows are scanned.
2. **`get_horizontal_intervals(y, out)`** — which column spans of a row can it touch? Empty columns are skipped without evaluating the distance function.
3. **`distance(p, result)`** — what is the signed distance at a sphere point, and what texture coordinates go with it?

`Scan::rasterize()` walks those spans, evaluates the distance per pixel, and anti-aliases the edge with a quintic smoothstep: solid shapes get a fixed angular band around the boundary, and strokes fade across their thickness. Each covered pixel is plotted through the filter pipeline.

The convenience wrappers in `scan.h` pair a shape with the rasterizer in one `draw()` call: rings, discs, points, lines, stars, flowers, distorted rings, planar and spherical polygons, and `Scan::Mesh`, which rasterizes every face of a mesh. Shapes combine with CSG (`SDF::Union`, `SDF::SmoothUnion`, `SDF::Subtract`, `SDF::Intersection`, `SDF::AngularRepeat`). Fused rasterizers (`Scan::RingGroup`, `Scan::DistortedRingStack`) paint a group of rings in a single pass. Near the poles, where columns converge, an optional azimuthal LOD shades runs of columns from a single probe.

Reference: [SDF Shapes and the Scan Rasterizer](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#sdf-shapes-sdfh-and-the-scan-rasterizer-scanh).

### 5.4 Forward Rendering: Plot

The Plot path rasterizes lines, curves and paths by sampling them. Each step is sized from the curve's full 2-D screen-space speed, so samples land about one pixel apart everywhere on the curve regardless of latitude, and pole oversampling stays bounded.

```cpp
Plot::Line::draw<W, H>(pipeline, canvas, start, end, fragment_shader);
Plot::Multiline::draw<W, H>(pipeline, canvas, vertices, fragment_shader);
```

Consecutive points are joined either along the great-circle arc (*geodesic*, the default) or along a straight line in a basis's tangent plane (*planar*). Shaders receive path progress, cumulative arc length and the vertex index in the fragment registers. The primitives cover lines and polylines, rings, polygons, stars, flowers, distorted rings, mesh wireframes (`Plot::Mesh`) and particle trails (`Plot::ParticleSystem`). Every sample is plotted at its exact sub-pixel position through the filter pipeline, which is why Plot effects typically include `Screen::AntiAlias` (or its `Screen::DirectAntiAliasSink` terminal) to spread each sample over its neighbouring pixels.

Reference: [The Curve Rasterizer](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#the-curve-rasterizer-ploth).

### 5.5 Full-Screen Shading

`Scan::Shader` is the substrate of every inverse path: it evaluates a shader at every pixel in the current clip, with optional supersampling (SSAA). The shader receives the pixel's unit view direction and returns a color. Ordinary draws *replace* the canvas pixel with premultiplied color, so alpha below one darkens the output. `draw_column_times_over` instead composites source-over by source alpha, and Crumble departures blend displaced pixels by coverage. None use the filter pipeline.

The entry points trade generality for speed:

- `draw(canvas, shader)` — one fragment shader per sample.
- `draw(canvas, fragment_shader, vertex_shader)` — a vertex shader runs once at the pixel center and the fragment shader once per subsample, so per-pixel work is not repeated.
- `draw_cached(canvas, shader)` — the same typed draw with its traversal placed in cached flash. Composed effects use it.
- `draw_grid` and `walk_grid` — hand the shader the row's subsample grid, for effects that own their sampling (the reaction-diffusion effects).
- `draw_columns` — prepare a shader once per column: composed effects' factored static frames and HyperLattice's column-time frames, whose trace states are prepared up front. `draw_column_times` also prepares state once per sweep time for column-time sampling (composed effects, ShaderChain, SphericalHarmonics and the radial-surface renderer), and `draw_column_times_over` does the same, compositing over the canvas.

`walk_grid`, `walk_object_grid`, `draw_grid` and the vertex/fragment `draw` overload write only the columns an open `TimeWindowScope` admits: one run of half-turn columns, on both arms or on one, inside the clip. The other entry points draw across the clip. `Spacetime::simulate_in_slabs` uses the window to shade a simulation one sweep slab at a time between substeps, as BZReactionDiffusion does. `walk_object_grid` shades a turning object in its own space, each column through its `Scan::ObjectBasisTable` frame at its sweep time.

`Scan::Mesh` honours the window too. A mesh whose vertices move non-rigidly over the frame (a Hankin interlace sweep, a Conway morph leg, a ripple) is deformed by `Scan::deform_mesh`: each moving vertex is placed at the sweep time of the column it lands on, on its own arm or across the arm boundary nearer it, and every face is scanned once. A face that straddles an arm boundary is scanned once per arm, each copy clipped to that arm's columns. A face every column pair's meridian can reach (around a pole, spanning half a turn, or reaching a pole by its vertices' motion) draws in one scan per half of the arms, each of its vertices at its time nearest the half's middle, unless that single placement would show a visible step: its fastest vertex's motion over the half frame its columns span, times its reach from the polar axis, in column pixels squared, past `SWEEP_STEP_AREA`. Such a face is swept one column pair at a time by `Scan::SweptFace`, each pair's face standing at the pair's sweep time. HankinSolids and IslamicStars use it.

### 5.6 Pullback Shading

A pullback shader computes a pixel's color by pulling its view direction back through a chain of mappings — rotate the sphere, bend it through a lens, project it onto a plane, warp the plane, sample a pattern, map the value through a palette. Because every step maps the *input* coordinate, stages compose freely, and the whole chain runs once per pixel sample.

Each stage consumes and produces one of four typed **carriers**, ranked in a fixed order:

| Rank | Carrier | Holds |
|---|---|---|
| 0 | `SphereSample` | A unit view direction plus the accumulated path length |
| 1 | `PlaneSample` | A planar coordinate, plus the projection's provenance (region, edge, fade weight) and the sphere point it came from |
| 2 | `FieldSample` | A scalar field value in [0, 1] plus accumulated coverage |
| 3 | `ColorSample` | Straight-alpha color plus deferred hue, lift and gain, finished to `Color4` |

A stage either transforms a carrier in place (an *endomorphism*: sphere lenses and displacements, plane warps, field transfers) or crosses to the next rank (projection: sphere → plane; sampling: plane → field; coloring: field → color). Ranks never decrease along a chain, and `Pullback::Pipeline` checks that at compile time. The finished `Color4` goes to `Scan::Shader`, which premultiplies it into the canvas.

Spherical sources cross directly from Sphere to Field, skipping projection and
planar warps. Field describes the sampled scalar and coverage independently of
the source's coordinate domain. Spherical Noise samples the shared sphere-noise
kernel. Spherical Cells evaluates Voronoi borders or center falloff using
canonical solid vertices, Fibonacci spacing or deterministic scattered seeds.
In Cells mode, fragment materials can read the cell index.
Spherical Lissajous, Spherical Truchet, Spherical Knotwork and Tiling also
sample the sphere directly. All spherical sources feed the same field
transfers and palettes.

Pullback chains reach the screen two ways:

- **Composed effects.** A shader document under `patterns/` (`*.shader.json`) describes a chain: its ordered operators, parameters and presets; [source ownership](https://github.com/woundedlion/pov/blob/master/patterns/README.md#generated-and-hand-authored-sources) distinguishes authored studies from generated promotions. A `Pullback::ComposedEffect` wrapper in `effects/` compiles that chain into a typed pipeline, with generated identity and preset sections ([§6.5](#65-adding-an-effect)). These are ordinary firmware effects.
- **`ShaderChain`.** The workbench's runtime interpreter loads an arbitrary chain from the operator catalog. It is simulator-only and powers the `shader.html` authoring tool ([§7.11](#711-standalone-design-tools-daydreamtools)).

A composed effect's `Spec::Pipeline<B>` is the topology declaration. `Pullback::MetadataFor<Spec>` derives its projection, sampling coverage, value transfer and cutout, lens policy, surface order, path tracking, displacement and modulation stages, and brightness envelope from the typed stages. Slider gates and optional runtime storage use those derived values. `Pullback::Spec` in `core/render/pullback/composed_policies.h` defines the authored runtime and cache controls; topology fields belong in the pipeline's policy types.

The shader-document format and authoring CLI are described in [`patterns/README.md`](https://github.com/woundedlion/pov/blob/master/patterns/README.md).

### 5.7 Raycasting and Raymarching

Two facilities cast rays from the display into a scene:

- **`Scan::Volume`** is an orthographic sphere-tracing raymarcher. Rays travel radially through a 3D signed-distance volume (`sdf/volume.h`, such as `SDF::Torus` or a twisted `SDF::WarpedVolume`), placed in the world by a `Scan::TransformedVolume`. The shader runs once per hit. `Scan::VolumeColumns` supplies per-column placement for both direct scans and typed world pullbacks. Raymarch uses this route with an empty filter pipeline.
- **`Raycast`** (`render/ray.h`) is the general spherical ray renderer. `Raycast::PreparedCamera` embeds each display direction in 3D space or in a 4D slice, with near and far limits. Queries adapt volumes and ambient fields; `surface_search` finds the first verified surface crossing; `trace_events` merges bounded streams of analytic events, such as lattice cell crossings; and the shading helpers composite the resulting layers. HyperLattice uses `Raycast` traces directly through `Scan::Shader::draw_cached` and `draw_columns`. `Pullback::RayStage` adapts a frame-prepared ray renderer as the final stage inside a pullback chain.

Reference: [Spherical ray rendering](https://github.com/woundedlion/pov/blob/master/docs/subsystems.md#spherical-ray-rendering).

### 5.8 The Filter Pipeline

Forward paths — Scan, Plot and `Scan::Volume` — deliver every covered pixel to a **filter pipeline** rather than to the canvas. `Pipeline<W, H, Filters...>` is a variadic template that chains filter stages; each stage receives a `plot()` call and can transform, replicate, store or splat it before forwarding downstream:

```cpp
Pipeline<W, H,
    Filter::World::Trails<MAX_ITEMS>,   // 3D world-space trail decay
    Filter::World::Orient,              // orientation rotation (column-time on timed draws)
    Filter::Screen::AntiAlias<W, H>     // quintic-eased 2×2 splat AA
> filters;
```

```
filters.plot(canvas, world_position, color, age, alpha)
    → World::Trails: store for later decay, pass through
    → World::Orient: rotate by the current pose, age unchanged
    → first screen stage: vector_to_pixel
    → Screen::AntiAlias: distribute to 4 nearest pixels
    → Pipeline<W,H> (base): canvas(x,y) = blend(color, alpha)
```

#### Domains

Each filter belongs to one of three domains, and stages must appear in nondecreasing domain order — a misordered pipeline fails a static assertion:

```
          World Space                Screen Space             Pixel Space
     (3D unit-sphere vectors)     (fractional x, y)      (fractional x, y)
    ┌──────────────────────┐    ┌─────────────────┐    ┌─────────────────┐
    │ World::Orient        │    │ Screen::AntiAlias│    │ Pixel::Feedback │
    │ World::Trails        │──▸ │ Screen::Blur     │──▸ │ Pixel::Chromatic│
    │ World::Replicate     │    │ Screen::Trails   │    │   Shift         │
    │ World::Mobius        │    │                  │    │                 │
    │ World::Hole          │    │                  │    │                 │
    └──────────────────────┘    └─────────────────┘    └─────────────────┘
    Coordinate: Vector(x,y,z)   Coordinate: float x,y   Coordinate: float x,y

         vector_to_pixel() ──▸       (no conversion) ──▸
    ◂── pixel_to_vector()
```

- **World filters** operate on the 3D vector before projection, so they can rotate, replicate or warp geometry on the sphere without loss.
- **Screen filters** operate after projection but before integer snapping; they distribute sub-pixel energy for anti-aliasing and blur.
- **Pixel filters** follow the screen stages and receive the same fractional coordinates.

The pipeline converts coordinates automatically at compile time. A 2D plot entering a world filter is lifted with `pixel_to_vector`; a 3D plot entering the first screen filter is projected with `vector_to_pixel`, which uses the calibrated inverse latitude mapping and the approximate `fast_atan2`/`fast_acos` (so it is sub-pixel inexact). Between the screen and pixel domains no conversion happens; `AntiAlias` is the stage that lands a coordinate on pixel centers, as a `quintic_kernel`-eased 2×2 splat. The base `Pipeline<W,H>` terminal rounds to the nearest pixel, wraps the column into `[0, W)` and composites in linear light with straight alpha (`src * α + dst * (1-α)`).

The tables below list the library surface, which is deliberately wider than the stages the shipping effects instantiate.

#### World-Space Filters

| Filter | Effect |
|---|---|
| `World::Orient` | Rotates incoming 3D points from an `Orientation`; its `Spacetime::PoseTable` provides shared surface-time poses to the column walk. Timed draws evaluate each sample at its column's time; ordinary plots and the flat selection use the current pose. Ordinary edge culls test the end pose padded by `sweep_arc()`; the column walk uses `Plot::SweptEdgeCull` before building geodesic bases. |
| `World::Trails<Capacity>` | Stores world-space points in an arena-allocated flat buffer with a TTL countdown. On `flush()`, re-draws aged points through a `WorldTrailRef` color function. Trail items are quantized (int16 xyz + uint8 TTL); at capacity, the last occupied slot is replaced. Decay compacts slots without preserving age order. Ahead of a stage that requires unit input (`World::Mobius`, `World::OrientSlice`), the pipeline renormalizes the re-drawn points. |
| `World::Replicate<W>` | Clones geometry N times around the Y-axis by re-plotting each point rotated by `2π/N`. |
| `World::VertexReplicate<N>` | Replicates geometry onto the N vertices of a solid by precomputing rotation quaternions from vertex[0] to each other vertex. |
| `World::Mobius` | Applies a Möbius transformation via stereographic projection: sphere → complex plane → Möbius(z) → back to sphere. It borrows a `Render::MobiusPlacement` that the effect advances once per frame; timed draws evaluate, at each column time, the interval from the previously committed parameters to the current ones, and ordinary plots apply the committed endpoint. |
| `World::Hole` | Masks out a spherical cap by attenuating points within a radius via quintic falloff. Its origin and radius can be retuned at runtime. |
| `World::OrientSlice` | Selects from a list of orientations based on each point's projection along an axis — enables per-hemisphere rotation effects. Timed draws rotate by the selected orientation's sub-frame path at the column time. |

#### Screen-Space Filters

| Filter | Effect |
|---|---|
| `Screen::AntiAlias<W,H>` | Distributes a sub-pixel coordinate to its 4 nearest integer pixels as a `quintic_kernel`-eased 2×2 splat, applied uniformly on both axes in framebuffer space — no `sin(φ)` density compensation, because anti-aliasing is a property of the pixel grid, not of where the columns map on the sphere. |
| `Screen::Blur<W, H>` | Applies a parameterized 3×3 Gaussian convolution kernel at plot time. |
| `Screen::Trails<MAX_PIXELS>` | Screen-space variant of trail decay; stores 2D coordinates with TTL and redraws via a trail color function. Uses arena-allocated storage of `MAX_PIXELS` capacity; at capacity, the last occupied slot is replaced. Decay compacts slots without preserving age order. |
| `Screen::DirectAntiAliasSink<W, H>` | Terminal stand-in for `Pipeline<W, H, AntiAlias<W, H>>` when no downstream filter is needed: the same four-tap splat and q16 source-over blend, written straight into the framebuffer with row, column and clip resolution hoisted out of the per-sample path. Call `prepare(canvas)` once per frame before the first plot — it caches the framebuffer base and the clip's visible row/column masks. |

#### Pixel-Space Filters

| Filter | Effect |
|---|---|
| `Pixel::Feedback<W, H>` | Style-driven full-screen feedback loop. It samples the previous frame with bilinear interpolation, applies the bound `Feedback::Style`'s spatial and color transforms with fade, and blends the result into the back buffer. It is a *replacing* terminal: a pipeline containing it exposes neither `plot()` nor `flush()`. Instead the effect calls `filters.begin_frame(canvas, alpha)` once at the top of the frame — the feedback pass writes every pixel at `alpha >= 1`, so anything plotted earlier would be erased — and plots the rest of the frame through the `PreparedTerminalFrame&` it returns, without calling `begin_frame()` again. Opaque, unclipped column-time frames also sample the frame two back when the canvas retains it. For sources past an arm’s forward cut, call `filters.begin_split_frame(canvas, alpha)` in place of `begin_frame()` and `filters.finish_frame(canvas)` after the last plot to read those sources from the frame as plotted. History stages ahead of it flush through that frame (`frame.flush(canvas, trailFn, alpha)`), so their re-emissions land on the feedback pass. The filter keeps no frame storage of its own, but it does cache the warp field: call `init_storage(Arena&)` from `init()` to reserve `STORAGE_BYTES` of persistent arena; without the cache an unsplit frame rebuilds the field and needs `uncached_scratch_bytes(style.downsample)` of scratch, plus `FeedbackFadeTable::BYTES` (5,160 B) for the fade table when column time is on (always on device). Split frames need additional scratch as described by `Feedback::init_storage`. The spatial transform is evaluated on a spherical control lattice — latitude rings `style.downsample` rows apart with `sin(φ)`-scaled sample counts, plus one ring per row in the pole bands — then expanded by longitude interpolation and bilinearly upsampled while compositing. |
| `Pixel::ChromaticShift<W, Spread>` | Emits four taps to simulate chromatic aberration: the unmodified source pixel at its sub-pixel `x`, plus single-channel R, G and B copies offset by `Spread`, `2*Spread` and `3*Spread` columns (`Spread` defaults to 1). Fringe taps use one quarter of the source alpha, preserving three quarters of a lit destination at full source alpha. Over black, non-overlapping taps emit 1.25 times the source energy. The three fringe taps are snapped to the rounded integer column while the source tap keeps its sub-pixel `x`. The fringe subtends `3*Spread/W` of a turn, so raising `Spread` with `W` holds its angular width across resolutions. Requires `W > 3*Spread`. |

#### Feedback Styles (`feedback_style.h`)

`Feedback::Style` bundles spatial transform, color transform, and scalar parameters into a single POD-copyable struct with named presets. `Filter::Pixel::Feedback<W,H>` (see Pixel-Space Filters above) takes a `Style&` directly — no template parameters for transform types, no adapter boilerplate.

```cpp
// Declare a style member and use it in the pipeline:
Feedback::Style style = Feedback::Style::Smoke();
style.noise = &noise_params;  // effect-owned NoiseParams; noise_warp is a no-op while unbound
Pipeline<W, H, Filter::World::Orient, Filter::Screen::AntiAlias<W, H>,
         Filter::Pixel::Feedback<W, H>> filters(
    ..., Filter::Pixel::Feedback<W, H>(style));
```

The filter reads the Style each frame. After changing its noise scalars, call `Style::sync_noise()` before rendering. When the Style lerps between presets, the function pointers snap at the midpoint while scalars interpolate smoothly.

| Preset | Description |
|---|---|
| `Style::ArcingLightning()` | Branching, fast-moving distortion with pronounced hue rotation. |
| `Style::SlowFire()` | Fine-grained, slowly evolving turbulence with gentle color drift. |
| `Style::EnergeticFire()` | Fine-grained, quickly evolving turbulence with gentle color drift. |
| `Style::Smoke()` | Gentle drifting haze with slow noise. |
| `Style::SlowDust()` | Broad, slowly drifting turbulence with gentle color rotation. |
| `Style::WavyTrails()` | Broad distortion with pronounced color trails. |
| `Style::MeltingHi()` | Higher-amplitude downward melt with slow drift and pronounced hue rotation. |
| `Style::MeltingLo()` | Lower-amplitude downward melt with slow drift and pronounced hue rotation. |
| `Style::Miasma()` | Drifting toxic haze — medium turbulence with slow drift and strong per-frame hue cycling. |
| `Style::LooseWormhole()` | Static high-amplitude twist — a loose swirling tunnel, no drift. |
| `Style::TightWormhole()` | Static high-amplitude twist — a tight swirling tunnel, no drift. |
| `Style::WigglingWormhole()` | Static twist — a wide wormhole with wandering arms, no drift. |

Available transform functions:

| Space Transform | Description |
|---|---|
| `Feedback::noise_warp` (default) | 3D simplex noise distortion via `noise_transform()` |
| `Feedback::melt_warp` | Downward melt — slerps samples toward the north pole (image drips south) plus noise wobble |

| Color Transform | Description |
|---|---|
| `Feedback::hue_fade` (default) | Multiplies by fade, then rotates hue by `style.hue_shift * -log(style.fade)` per frame. `hue_shift` is the rotation per e-fold decrease in feedback brightness, so equal brightness levels have equal hues at any fade. |

Custom presets can use any function matching the `Feedback::SpaceFn` / `Feedback::ColorFn` signatures. A custom spatial function, a nondefault downsample, or an x clip disables the warp cache. For an unsplit frame reserve `uncached_scratch_bytes(style.downsample)` in scratch A, plus `FeedbackFadeTable::BYTES` for column time if the fade table has no persistent storage. Split frames need the additional scratch described by `Feedback::init_storage`.

#### Combining Filters

Filters compose freely. The order matters — world-space filters must precede screen-space filters if both are present. Some common combinations:

```cpp
// Rotating geometry with anti-aliasing
Pipeline<W, H, Filter::World::Orient, Filter::Screen::AntiAlias<W, H>>

// Particle trails in world space with orientation
Pipeline<W, H,
    Filter::World::Trails<8192>,
    Filter::World::Orient,
    Filter::Screen::AntiAlias<W, H>>

// Orientation + anti-aliasing + feedback with Smoke style
Pipeline<W, H,
    Filter::World::Orient,
    Filter::Screen::AntiAlias<W, H>,
    Filter::Pixel::Feedback<W, H>>
```

---

## 6. Effects

Every visual effect derives from `Effect`. Pick the base class by how the effect is authored:

| Base | Use when |
|---|---|
| `ChoreographedEffect` | The effect has authored parameters and presets. It supplies snapshot validation, preset transitions and choreography. |
| `Pullback::ComposedEffect` | The effect is a pullback chain generated from a shader document ([§5.6](#56-pullback-shading)). |
| `Effect` | The effect owns its own lifecycle. |

Phantasm caps each effect object's size at `HS_PHANTASM_EFFECT_HEAP_BYTES` (`targets/Phantasm/phantasm_target.h`), checked by a compile-time `sizeof` assertion; arena allocations have separate budgets.

### 6.1 Writing an Effect

This scaffold is a `ChoreographedEffect` with one preset built from the default parameters.
Add `X(MyEffect, "my-effect", "my-effect")` to
`HS_EFFECT_IDENTITY_LIST` before using the central identity:

```cpp
#include "core/platform/effect_identity.h"
#include "core/engine/engine.h"

struct MyParams {
  float speed = 1.0f;
};

template <int W, int H>
class MyEffect : public ChoreographedEffect<MyEffect<W, H>, MyParams> {
  using Base = ChoreographedEffect<MyEffect<W, H>, MyParams>;
  using Base::params;
  using Base::timeline;

public:
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::MyEffect::VALUE;
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;

  MyEffect()
      : Base(W, H, pipeline_config<decltype(filters)>({.strobe = true})) {}

  static constexpr auto parameter_fields() {
    return std::tuple{Control::Field<MyParams, float>{
        .id = "speed", .member = &MyParams::speed, .name = "Speed",
        .spec = {.min = 0.0f, .max = 10.0f}}};
  }

  static consteval auto choreography_hooks() {
    return Control::HookSet<MyEffect,
        Control::HookBinding<Control::ChoreographyHook::PARAMETER_FIELDS,
                             &MyEffect::parameter_fields>>{};
  }

  void init() override {
    this->register_described_params();
    filters.init_storage(persistent_arena);
    this->begin_choreography();
  }

  void draw_frame() override {
    Canvas canvas(*this);
    this->step_choreography();
    timeline.step(canvas);
    // Render through filters using params.speed.
  }

private:
  math::Orientation<> orientation;
  Pipeline<W, H, Filter::World::Orient, Filter::Screen::AntiAlias<W, H>>
      filters{Filter::World::Orient{orientation}, Filter::Screen::AntiAlias<W, H>{}};
};
```

`pipeline_config` carries the filter pipeline's segment requirements into the base configuration ([§6.3](#63-the-effectconfig-flags)), and `math::Orientation<>` supplies the orientation history that `Filter::World::Orient` reads. `filters.init_storage(persistent_arena)` binds the storage used by its pose table.

### 6.2 Parameters

Effects describe their live-adjustable parameters as tuples of `Control::Field` (`control/fields.h`), one per member: a stable `id`, the member pointer, the GUI name, and a `ParamSpec<T>` carrying bounds, option labels and the named policy fields `.animated`, `.readonly` and `.preset`. `register_described_params<&Fx::parameter_fields>(owner)` registers a tuple, in order, against the aggregate holding its members. Registered parameters are reflected into the WASM bridge and auto-generate GUI controls in the simulator.

Registration lowers to the protected `ParamHost` primitive `register_param(name, T*, ParamSpec<T>)` (`control/param_host.h`). It and its float, integer, typed-enum and runtime `enum8` helpers stay available to engine code such as `Pullback::ComposedEffect`'s generated controls; no registration overload takes positional policy booleans. `Control::Field` and `Control::FieldGroup` describe members through `parameter_fields()` or `Params::FIELDS`. Bind custom methods explicitly in `choreography_hooks()` with `Control::HookBinding`; the returned `Control::HookSet` names the declaring effect as its owner. An empty owned list uses defaults, and a `Pullback::ComposedEffect` can explicitly inherit its default list with `Control::HookOwnership::INHERITED`. A `ChoreographedEffect` with these descriptions uses `register_described_params()` for registration and derives validation and the Lerp blend from the same fields.

```cpp
// float slider (min, max)
Control::Field<Params, float>{.id = "twist", .member = &Params::twist,
    .name = "Twist", .spec = {.min = -5.0f, .max = 5.0f}},
// boolean toggle
Control::Field<Params, bool>{.id = "enabled", .member = &Params::enabled,
    .name = "Enabled", .spec = {.min = 0, .max = 1}},
// dropdown over the enum's indices [0, count-1]
Control::Field<Params, Shape>{.id = "shape", .member = &Params::shape,
    .name = "Shape", .spec = ParamSpec<Shape>::enumerated(SHAPE_NAMES, 4)},
// animation-driven slider
Control::Field<Params, float>{.id = "speed", .member = &Params::speed,
    .name = "Speed", .spec = {.min = 0.0f, .max = 2.0f, .animated = true}},
// engine-written telemetry
Control::Field<Params, float>{.id = "particles", .member = &Params::active_count,
    .name = "Particles",
    .spec = {.min = 0.0f, .max = 1024.0f, .readonly = true, .preset = false}},
// global control, skipped by preset exports
Control::Field<Params, float>{.id = "alpha", .member = &Params::alpha,
    .name = "Alpha", .spec = {.min = 0.0f, .max = 1.0f, .preset = false}},
```

Option labels must outlive the effect (string literals). `.animated` marks the param as written by the animation system, so the GUI renders it as an auto-pausing slider that engages "Pause Presets" when touched. The GUI shows the live value of a `.readonly` parameter but disables editing for engine-written telemetry and controls inactive in the current configuration. `mark_readonly(name, readonly)` sets or clears that flag on a registered parameter. Changing the flag increments the parameter generation. Preset exports skip telemetry and global controls marked with `.preset = false`. `mark_global(name)` clears the `preset` flag.

The parameter list (`ParamList`) is accessible via `getParameters()`, and `updateParameter(name, float)` sets values at runtime. Its default storage is a fixed array of `HS_INLINE_PARAM_CAPACITY` entries; an effect that needs more calls `use_parameter_storage()` to swap in an arena-allocated array, as `ShaderChain` (`MAX_CHAIN_PARAMS`) and every `Pullback::ComposedEffect` (sized from its spec) do. Either way the capacity is fixed, which preserves the no-realloc memory-view invariant the WASM bridge depends on. Each `ParamDef` holds a plain `void *` target tagged by a `TargetType`: `FLOAT`, `BOOL`, or one of the signed and unsigned 8-, 16- and 32-bit integer widths. Every write arrives as a float and is converted on store, with bools thresholded at 0.5. The animation system can also write these parameters, so effects can animate their own exposed controls.

### 6.3 The `EffectConfig` Flags

An effect passes construction-time settings to its base as `Effect(W, H, {.strobe = ..., .persist = ...})`. `EffectConfig` (`core/render/canvas.h`) defaults `strobe` to true and the bool flags `persist`, `replaces_frame`, `full_frame`, `reads_outside_band` and `can_skip_frames` to false. Its integer `margin` defaults to the `ClipRegion` default of 1, not 0, and `required_margin` defaults to 0. `set_margin()` may not go below `required_margin`.

Clip and margin setters cache an exact key for the resulting render bounds. `Plot::PointRoute` retains that key at preparation and checks it before plotting; changing the clip requires preparing the route again.

With `{.persist = true}`, `Canvas` copies the previous frame's buffer into the new write buffer before rendering, enabling trail/decay effects without explicit trail storage — each frame partially overwrites the last. When false (the default), the display band is zeroed each frame unless `.replaces_frame` declares that rendering replaces it completely; the render margin is write-only scratch. `.strobe` drives the POV column strobe (`strobe_columns()`) and `.full_frame` forces full-canvas rendering under segmented drivers (`needs_full_frame()`). `.reads_outside_band` declares that the effect samples framebuffer pixels outside the display band, so `Canvas` clears the whole buffer instead of just the display clip. `.margin` is the render-bound expansion past the display edges in pixels (`ClipRegion::margin`), raised to the `ClipRegion` default when a lower value is passed.

`.can_skip_frames` lets the segmented driver schedule from the open display window. Effects that can advance missed steps without rasterizing them can use it to skip late frames.

`pipeline_config<PipelineT>(base)` folds a filter pipeline's compile-time segment traits into `full_frame`, `reads_outside_band`, `margin`, and `required_margin`, and folds `PipelineT::terminal_replaces` into `replaces_frame`, so an effect stacking a filter that crosses segment boundaries, samples outside the band, or lands taps away from the plotted position need not restate those requirements at its base initializer. These fold as "at least this much": the pipeline widens them and never clears what the effect asked for.

### 6.4 Registration

`HS_EFFECT_LIST` in `targets/effects.h` generates the constexpr registration array used by the WASM factory (`control/registry.h`). Each entry carries resolution-specific fill functions and a typed `hs::EffectIdentity` from `core/platform/effect_identity.h`. Canonical machine IDs are kebab-case `std::string_view` values; class/browser names remain accepted aliases. Compile-time checks reject collisions across that shared lookup namespace. Immutable RNG keys preserve the original stream independently of the canonical ID. Effect headers need no registration initializer. The Phantasm firmware plays its own subset, listed in `targets/Phantasm/phantasm_playlist.def`.

### 6.5 Adding an Effect

1. Choose the base: `Effect` for a custom lifecycle, `ChoreographedEffect` for parameters/presets, or `Pullback::ComposedEffect` for a generated chain. A composed promotion starts with a document under `patterns/` and an effect wrapper defining its `Spec`. Bootstrap both `// Generated identity:` and `// Generated params:` marker pairs (including their `clang-format` guards and `// End generated` markers); the placeholder identity section must reference its central `EFFECT_IDENTITY` record and include a `DESCRIPTOR_DIGEST` declaration. The document's `effect_id` must equal the canonical machine ID. Then run `node scripts/generate_composed_presets.mjs` to refresh the wrapper's generated identity and preset sections, composed header includes, and the simulator's shader-document IDs. Use `node scripts/generate_composed_presets.mjs --check` to verify these artifacts. Keep hand-authored documents as the source; generated promotions follow the [source ownership rules](https://github.com/woundedlion/pov/blob/master/patterns/README.md#generated-and-hand-authored-sources).
2. Add the header under `effects/` and a row in `HS_EFFECT_IDENTITY_LIST` in `core/platform/effect_identity.h`. Declare `EFFECT_IDENTITY` from that row and `EFFECT_ID` as its `machine_id`, as in the example. Register its class in `HS_EFFECT_LIST` in `targets/effects.h`; retain canonical IDs and RNG keys across class renames. Add its stable identity to `IDENTITY_GOLDENS` in `tests/test_effect_factory.h`. The native roster and include tests check registration; `just docs-sync` updates the repository map and counts.
3. Add a `show(Name, seconds)` row (or `show(Name)` to play one cycle, as the effect's `cycle_frames()` defines it), or an `exclude(Name)` row, to `targets/Phantasm/phantasm_playlist.def`. Compile-time roster assertions check the partition. For each `show` row, add `run Name` to one group in `tools/profile_sweep.sh`. Check the rosters with `bash tools/profile_sweep.sh check`. For a shipping effect, update the on-device profile archive after measuring it.
4. Optionally add it to the curated favorites in `daydream/src/effects/effect_roster.js`; an effect no list names is still offered at every resolution. Capture its gallery PNG with `node scripts/capture_screenshots.mjs <Name>` and add its section to `docs/effects.md`. Add a capture offset to `scripts/screenshot_capture_config.mjs` if needed. The screenshot and documentation gates check gallery membership, image validity, and documentation structure.
5. Build Phantasm to check the effect object size budget, then run native tests, the composed generator checks when applicable, and `just teensy-size` for firmware budgets. Add behavior tests appropriate to the effect.

### 6.6 Effects Reference

The effect gallery, parameter guides, shader authoring workbench and legacy roster are documented in [`docs/effects.md`](https://github.com/woundedlion/pov/blob/master/docs/effects.md).

The compile-time roster and tests carry 54 firmware-capable effects. Native and WASM builds add the simulator-only `ShaderChain` interpreter, which opens through its standalone tool rather than the effect sidebar ([§7.5](#75-the-effect-sidebar-sidebarjs)). The Phantasm firmware playlist (`targets/Phantasm/phantasm_playlist.def`) contains 46 effects and opens with Neural Storm for one 72-second cycle. Each effect in the 46-entry roster plays for a fixed duration or one authored cycle. Dynamo, MobiusRings and Thrusters target the 96×20 display. The playlist also excludes Elemental, FourStrokeStars, KaleidoscopeStainedGlass and RingShower. PlacedRingField remains available for standalone profiling. See the [effect profile archive](https://github.com/woundedlion/pov/blob/master/docs/profiles/README.md) for current and earlier hardware measurements.

### 6.7 Fenced Effect Transitions (`control/transition.h`)

**Reserved surface — no shipping consumer.** `EffectTransitionController` sequences one effect out and the next one in behind a display fence, so no frame ever shows a half-built effect: fade the output to dark, publish and wait out a clear frame, destroy the outgoing effect, construct the incoming one and render its first frame while the envelope is still 0, wait out that hidden frame, commit the identity, then fade back in. Any failure while constructing or preparing the incoming effect destroys it and rolls back through the outgoing effect's restore token; a rollback that itself fails, or one whose token declares no restorable state, lands in `CLEAR_FAILSAFE` — dark output, nothing installed — which only a fresh `request()` leaves. The controller holds no effect and renders nothing: `request()` arms a destination and each `tick()` advances at most one state edge; the host must keep ticking through intermediate states as well as external waits.

Every host-side operation the graph needs is a pure virtual on `EffectTransitionAdapter` — envelope, presentation fence, construct/destroy, handoff import, frame prepare/publish, identity commit, restore and fail-safe. The recording fixture in `tests/canvas/effect_transition.h` is the sole adapter. `POVSegmented` fades through clear on the sync timeline (`hardware/pov_sync_content.h`, frame-sync spec §6.1.1). Other hosts swap without a fence.

---

## 7. The Web Simulator (Daydream)

The [`daydream`](https://github.com/woundedlion/daydream) repo is a static web app that wraps this repo's WASM build in a Three.js scene. The C++ engine is unchanged — the same effect classes, the same arenas, the same per-frame `Pixel[]` buffer. Daydream's job is to:

1. Drive the WASM engine one frame at a time at a fixed cadence.
2. Map each `(x, y, color)` pixel to a position on a 3D sphere and render it as an instanced dot mesh.
3. Provide a UI for switching effects, tuning parameters, switching resolutions, recording video, and exercising the segmented-POV multi-board mode.
4. Host standalone design tools for interactive authoring, some of which drive engine facilities through WASM.

### 7.1 Process and Threading Model

```
Main thread                                Web Workers (segment mode only)
─────────────                              ──────────────────────────────
index.html → embedded import map          segment_worker.js × N
              ↓ (resolves three/lil-gui    each owns its own WASM instance
              ↓  to local or CDN)
            main.js (entry)                engine.setClip(x0,x1,y0,y1)
              └─ bootstrap.js              engine.drawFrame()  → pixel slice
                   ├─ failure overlay +    postMessage(Transfer pixels)
                   │  refreshModuleCache()
                   └─ import('./daydream.js')
                        ├─ createHolosphereModule()
                        ├─ Daydream (driver.js)
                        │    ├─ Three.WebGLRenderer
                        │    ├─ instanced dot mesh
                        │    ├─ OrbitControls
                        │    └─ PiP camera
                        ├─ AppState + URLSync
                        ├─ EffectSidebar
                        ├─ lil-gui (params + global)
                        └─ VideoRecorder (MediaRecorder)
```

The simulator boots through `src/app/main.js`, which loads the WASM build badge and calls `bootstrap()` from `src/app/bootstrap.js`. The badge on the simulator and tool pages shows the installed WASM binary hash and its link time from the generated loader. Keeping the side effect in the entry module rather than in `src/app/bootstrap.js` itself is what lets `src/app/daydream.js` import the failure overlay without standing up a second simulator. `bootstrap()` dynamically imports `src/app/daydream.js` inside a `try`/`catch` that handles the rest of the module graph; `src/shared/module_load_guard.js` covers load failures of `main.js` or `bootstrap.js`. On failure it renders the error into the page's `loading-overlay` (as `role="alert"`, with a focused **Reload** button) and falls back to the shared fatal-error banner when no overlay exists. The Reload handler first runs `refreshModuleCache()`, which attempts to re-fetch every same-origin `.js`, `.mjs`, `.wasm`, `.css`, and `.json` resource the page has already loaded with `cache: 'reload'`. Failed refreshes are ignored before reloading. Successful refreshes reduce the deploy-skew hazard: a plain browser reload only revalidates the top-level document, so modules cached from an earlier deploy stay stale and keep failing to link against freshly fetched importers — and the WASM binary is bound to its glue by content hash, so a stale binary against fresh glue is the canonical form of the skew.

A normal page load creates one WASM instance on the main thread. The dot mesh has one instance per LED pixel; the per-frame work is `instanceColor.needsUpdate = true` after the WASM buffer view is refreshed. When the user enables Segmented POV (§7.7), `src/segments/segment_controller.js` spawns N Web Workers, each holding its own WASM instance — its own linear memory, arenas and effect state — so the four-Teensy Phantasm layout can be exercised in software. When shared compilation is available, the pool spawn hands each worker a `WebAssembly.Module` compiled on the main thread (§7.7), and a `WebAssembly.Module` carries no state, so instances stay isolated. Only a worker that is handed no module fetches and compiles the binary itself.

### 7.2 The WASM Bridge

`wasm.cpp` compiles to `holosphere_wasm.js` + `.wasm` and exposes the `HolosphereEngine` render class alongside `ShaderChainBindings`, `MeshOps`, `PaletteOps` and `BranchGrowthSession`. At most one engine instance may be live per module — its effect and arenas are shared module-global storage — so `delete()` the current engine before constructing another; the constructor traps otherwise. Decoder re-entry and deletion during payload decoding also trap. The payloads
for `setShaderChain`, `setShaderChainParameters`,
`setShaderChainDepartureParameters`, `restoreSnapshot`, `setBranchingParams`,
`BranchGrowthSession.regrow`, `BranchGrowthSession.setParams`, and PaletteOps
recipe compilation and inspection are cloned before decoding. Cloning can invoke
getters. `structuredClone` rejects proxies. Pass plain data to these methods.
`HolosphereEngine.isLive()` reports only the singleton, so a bootstrap that can run twice tests it first rather than constructing into the trap.

A trap is terminal for the whole module, not just for the call that tripped it. `HS_CHECK` ends in `__builtin_trap()`, which compiles to wasm `unreachable`; that unwinds nothing, so the shadow stack pointer keeps whatever the aborted frame left it at. Later calls can exhaust the remaining stack without reporting it in the assertions-disabled release build, or observe partially modified state. A successful later call does not establish that the module is safe. Before trapping, the check sets `Module.HS_MODULE_DEAD`. A caller that wraps module calls in `try`/`catch` must read it and discard the instance — no call is a recovery path, `MeshOps.clearToolingMemory()` included.

Authoring operations live on `ShaderChainBindings`, acquired through
`getShaderChainBindings()`. A handle addresses one effect incarnation and becomes
invalid after replacement, resize, geometry rebuild or engine deletion. Release
it with `delete()` after use. It owns program admission, parameter batches,
program readback and complete snapshots. Its static `getShaderChainCatalog()`
exports the catalog. Chain snapshots define state restoration and archive
conversion. `setShaderChainDepartureParameters` keeps animation running and
applies admitted writes atomically. A refusal returns a `ParamSetResult` and
commits no writes.

| Method | Description |
|---|---|
| `setResolution(w, h)` → `ResolutionSetResult` | Switch active resolution (96×20 or 288×144). Returns `Module.ResolutionSetResult.RESIZED` when the switch took — tearing down the current effect, so `setEffect` and any clip must be re-applied — `ALREADY_ACTIVE` for a request matching the active resolution (a pure no-op; nothing is torn down), or `UNSUPPORTED` for a size the build cannot render (ignored, prior state kept). Compare against the enum values — never by truthiness |
| `setEffect(name)` → `EffectSetResult` | Instantiate a new effect by canonical machine ID or C++ class/browser name. A successful installation resets the engine arenas before initializing the new effect. Returns `Module.EffectSetResult.INSTALLED` on success, else `UNKNOWN_EFFECT`; a rejection keeps the prior effect alive. Compare against the enum values — never by truthiness |
| `drawFrame()` | Advance one frame and copy pixels to the output buffer |
| `setPresentationInterval(t0, t1)` → `bool` | Set the effect-relative presentation interval in integer microseconds for subsequent draws. Returns whether a live effect accepted the interval. |
| `setTemporalSampling(enabled)` | Select column-time temporal sampling when enabled, or a flat frame surface when disabled. Sets module-wide sampling state; the engine defaults to enabled |
| `setBranchingParams(params, regrow)` → `ParamSetResult` | Apply the branching workbench record, including the 32-bit seed, to `ForkFest` and pause preset animation. Pass `true` for `regrow` to restart growth. |
| `getBranchingStats()` | Read current branch growth statistics. Returns `null` outside `ForkFest`. |
| `ShaderChainBindings.setShaderChain(entries)` → `{status, code, entryIndex}` | Program the loaded `ShaderChain` effect with an ordered `[{instance, operator}]` array — the chain's shape and nothing else, no values and no family tags. The result is a plain JS object whose primary `status` is a `Module.ChainStatus` enum member (`OK` on commit). `code` is its compatibility string (`"APPLIED"` on commit, otherwise the refusal name), with `entryIndex` naming the offending entry and `-1` a whole-chain refusal. `APPLIED` has already rebuilt the parameter definitions (named `instance.field-id`) and bumped `getParamGeneration()` by the time it returns, so the caller applies preset values by name straight after. A refusal commits no program, definition, generation, or instance-state changes; side effects of caller accessors during payload cloning are not rolled back |
| `ShaderChainBindings.setShaderChainParameters(entries)` → `ParamSetResult` | Atomically apply `[{name, value}]` after final-state validation. Returns `APPLIED`, or `MALFORMED_PAYLOAD`, `TOO_LONG`, `NO_EFFECT`, `UNKNOWN_PARAM`, `READONLY`, `NON_FINITE`, or `INADMISSIBLE`; a refusal commits no values |
| `ShaderChainBindings.setShaderChainDepartureParameters(entries, edge, morph, modulations, palette)` → `ParamSetResult` | Apply one [timed departure](https://github.com/woundedlion/pov/blob/master/docs/specs/polar_preset_departures.md) with its edge IDs, outgoing motion, evaluation and optional morphs. Evaluation zero primes a frozen, polar or Circle source. For CIRCLE, send incoming values from evaluation one. The radius grows from +Z to the opposite pole with the selected easing. |
| `ShaderChainBindings.getShaderChainCatalog()` → `string` | *(static)* The chain interpreter's operator catalog as one JSON string — budgets, carriers and every operator-table entry. `scripts/wasm_smoke.mjs` checks that the string matches the checked-in wasm32 catalog in `scripts/engine_catalog.json`. The native `shader_chain` tests check that the host catalog matches it outside the operator block layouts. |
| `ShaderChainBindings.getShaderChainParameterRanges()` | Read admitted scalar intervals and potential-field topology option indices as `[{name, min, max}]` with inclusive bounds. A stale handle returns an empty list. |
| `getShaderChainBindings()` | Acquire the loaded chain's authoring capability, or null for a fixed effect. Release it with `delete()` after use. |
| `ShaderChainBindings.isValid()` → `bool` | Whether the handle still addresses the live chain incarnation. |
| `ShaderChainBindings.getProgram()` | Read back the ordered chain entries as `[{instance, operator}]`. Returns `null` for a stale handle. |
| `ShaderChainBindings.getSnapshot()` | Capture a schema-6 snapshot with program, named parameters, required per-modulation-stage recipes, typed clocks/noise/walk state, generated palette bank and pause flag. Returns `null` for a stale handle. `restoreSnapshot` accepts only schema version 6 and returns `UNSUPPORTED_VERSION` for any other version. Modulation fields travel in `modulation`, not named parameters; sending them as parameters returns `INVALID_VALUE`. |
| `ShaderChainBindings.restoreSnapshot(snapshot)` | Restore atomically; a refusal commits no restoration writes. Side effects of caller accessors during payload cloning are not rolled back. Returns `Module.ChainSnapshotRestoreResult`. |
| `getPixels()` | Return a zero-copy `Uint16Array` view into WASM linear memory, spanning the active resolution's prefix of the fixed backing buffer |
| `getBufferLength()` → `int` | Length of the pixel buffer (`W × H × 3`) for sizing the view, and the staleness test for a cached one: a `setResolution` moves this length without detaching the outstanding view |
| `getEffectPresetCounts()` → `object` | Map from every effect name available at the active resolution to its preset count |
| `setParameter(name, value)` → `ParamSetResult` | Update a live effect parameter; returns `Module.ParamSetResult.APPLIED` on success, else the rejection reason (`NO_EFFECT`, `UNKNOWN_PARAM`, `READONLY`, `NON_FINITE`, or `INADMISSIBLE`). Compare against the enum values — never by truthiness. An `APPLIED` float may still have been clamped to the param's `[min, max]`; read the effective value back via `getParamValues()`. An `APPLIED` write to an *animated* param also engages the preset pause (the animation would otherwise overwrite the value on the next frame), and that pause survives `setEffect` — check `getAnimationsPaused()` afterwards |
| `getDocumentParameterDefinitions()` | Read exact compiled modulation fields, including fixed fields, as `[{resource, id, value, readonly, reason}]`. Reasons are `active-source`, `inactive-source`, `inactive-variant` and `fixed-topology`; only active numeric source fields accept writes. |
| `setDocumentParameter(resource, id, value)` → `ParamSetResult` | Write one active numeric compiled-document modulation field. Fixed or inactive fields return `READONLY`; non-finite values return `NON_FINITE`; out-of-range or inadmissible values return `INADMISSIBLE` without clamping or committing a value. Unknown fields return `UNKNOWN_PARAM`; no live effect returns `NO_EFFECT`. |
| `getParameterAdvisories()` | Read conservative field-fold thresholds as `[{name, foldStrength}]` without changing rendered parameters. |
| `setAnimationsPaused(paused)` | Pause/resume preset advancement (the GUI "Pause Presets" toggle); DisplacementField exposes Noise and Balls as presets and holds their advancement and noise departure fades; entry fades continue to reveal the effect. `ShaderChain` has no authored preset animation, so its operator clocks and generated palette continue advancing while this state is set |
| `getAnimationsPaused()` → `bool` | Whether preset advancement is currently paused. The engine is the owner of this state — an `APPLIED` `setParameter` on an animated param engages the pause by itself — so read it back rather than mirroring the rule in JS |
| `getPresetCount()` → `uint32` | Number of presets the current effect exposes for manual navigation; `0` when no effect is set or the effect authored none, which is how a GUI decides whether to offer preset controls at all |
| `getPresetIndex()` → `int32` | Index of the displayed preset, or `-1` when no effect is set. During a transition that swaps presets at its midpoint, the outgoing preset remains displayed until the swap. An effect whose choreography advances its own presets moves this with no JS call, so poll it rather than tracking the index last written |
| `getPresetIds()` → `string[]` | Stable preset IDs in numeric navigation order. Composed-effect identities come from the WASM-only factory metadata, so this API adds no virtual method or firmware vtable cost |
| `getPresetBankDigest()` / `getPresetBankDigestForEffect(id)` → `string` | Read the compiled preset-bank digest for the loaded effect or a registered canonical effect ID, respectively. Returns an empty string when the digest is unavailable. |
| `startPresetTransition(from, to)` → `bool` | Arm a timed edge for frame-by-frame preview. `to` must immediately follow `from` (wrapping at the end), and `from` must have a timed departure. Success selects `from`, resumes preset advancement and returns `true`. An invalid edge changes nothing. If arming fails, `from` may remain selected and paused. Read the pause state with `getAnimationsPaused()`. |
| `selectPresetById(id)` → `bool` | Select a preset through its persisted identity and engage the preset pause like `selectPreset(index)`; `false` for an empty or unknown ID or an effect without stable preset metadata |
| `selectPreset(index)` → `bool` | Select a preset for manual navigation: applies it **and engages the preset pause**, exactly as `setAnimationsPaused(true)` would, so the preset's values are not overwritten by the animation on the next frame. `false` when no effect is set, the index is malformed (non-integral, NaN, negative) or out of range, or the effect refused the preset. The pause survives `setEffect`, so read it back via `getAnimationsPaused()`; parameter values move with the preset, so re-read `getParamValues()` |
| `synchronizePreset(index)` → `bool` | Select a preset **without touching the pause state** — the call for following engine-driven advancement, which `selectPreset` would freeze. The call succeeds without changing anything only when the requested index is both committed and displayed. Otherwise, a successful call snaps to the preset and cancels the transition. Returns `false` when no effect is set, the index is malformed (non-integral, NaN, negative) or out of range, or the effect refused the preset |
| `settlePresetBlend()` | Snap an active, unpaused Lerp to the target preset before copying parameters. Paused blends, manual edits and other departures are unchanged. |
| `nextPreset()` / `previousPreset()` → `bool` | Step one preset forward/back with wraparound, pausing animations like `selectPreset`; `false` when no effect is set, the effect has no presets, or it refused the preset |
| `setPoleLod(aggressiveness)` | Set near-pole azimuthal shading decimation (the GUI "Pole LOD (next frame)" slider, `[0, 2]`); NaN and negative inputs clamp to 0; positive infinity clamps to 8, and the value saturates at 8. The setting is a module-global of the WASM instance it is called on, and each worker loads its own instance — a segmented pool needs it re-sent to every worker (§7.7) |
| `getPoleLod()` → `float` | Current decimation aggressiveness |
| `getParameterDefinitions()` | Return the parameter list; each entry is `{name, value, requestedValue, acceptedValue, animated, readonly, preset}`, and every non-bool param carries `{min, max}` (bool params omit `min`/`max` and return values as JS booleans). `value` is the displayed/rendered state and `requestedValue` is the writable target copied to another renderer. `acceptedValue` is the value the effect admitted for rendering and equals `requestedValue` unless the effect overrides `accepted_parameter_value()`; no current effect overrides it. An entry whose requested value cannot safely render also carries an actionable `warning` string; other valid edits continue to apply while that value stays requested. Whole-number targets — enum and integer params — additionally carry `step: 1`, absent on a float one, so the GUI knows which controls admit only whole values. `preset` is a bool, `false` only for a param the effect excluded from preset exports (telemetry and global controls), so an export tool skips those. Composed parameters also carry `group: {name, title, order}` from their C++ resource role; the panel uses that metadata for folders. Enum params (registered with option labels) also carry `options`, an array of label strings; optional `optionValues` gives their numeric IDs in the same order, while absent `optionValues` means dense zero-based indices, which the GUI renders as a dropdown; an enum registered with export literals carries `exportOptions` as well — the C++ enum literals aligned with the labels, which the export formatter emits in place of a numeric literal. `exportOptions` is absent on an enum registered without them, and on every non-enum param |
| `getParamValues()` | Return current parameter values (including animation-driven updates), as raw floats in definition order, as a zero-copy view over WASM linear memory on the same lifetime contract as `getPixels()`: consume it before the next call into the module, since heap growth detaches it. A bool param streams as `0.0`/`1.0` here even though `getParameterDefinitions()` reports its `value` as a JS boolean, so a consumer reads the type off the definition and thresholds this stream at 0.5 rather than testing `typeof` on it |
| `getParamGeneration()` → `uint32` | Generation identifying which loaded-effect or no-effect state the definition and value streams describe. Pin it beside a `getParameterDefinitions()` snapshot and re-read it with each `getParamValues()` call; a changed value means the snapshot is stale (parameter counts repeat across the roster, so a length check alone cannot detect the switch or teardown) |
| `getArenaMetrics()` | Memory usage stats for the three engine arenas, plus the stack high-water mark (see below). Read once per frame by the HUD, so it omits the tooling arenas an engine instance never moves; `MeshOps.getArenaMetrics()` reports every arena on demand. Each arena entry carries two peaks: `high_water_mark` covers the window since that arena's latest peak reset or storage rebinding (an effect that re-splits mid-run, like IslamicStars on every shape spawn, restarts it), while `lifetime_high_water_mark` folds every discarded window in and is the figure to size a budget against. Only the windowed mark is bounded by `capacity` — a re-split moves the boundary — so an overrun check reads that one |
| `getEffectIdentities()` | Return generated `{id, display_name}` rows: canonical machine IDs and class/browser names |
| `getEffectSizes()` | Return `sizeof` for every registered effect at the current resolution, keyed by retained class/browser names |
| `getSupportedResolutions()` → `[[w, h], …]` | *(static)* List the resolutions the build supports, as `[width, height]` pairs |
| `isLive()` → `bool` | *(static)* Whether an engine instance is currently constructed — true from the end of a successful construction until that instance's `delete()`. The singleton precondition traps and kills the module rather than returning a rejection (as do the two payload-decode guards described in §7.2), so this is the guard a retrying bootstrap reads before `new HolosphereEngine()` |
| `setDisplayCaps(topPercent, bottomPercent)` → `bool` | Set each missing polar arc as a percentage in [0, 25]. Reject non-finite or out-of-range values. A geometry change calls `settlePresetBlend()`, rebuilds the active effect and increments the parameter generation, preserving the resulting parameters, preset, pause and clip. Ordinary effects restart animation and trail history. `ShaderChain` restores its full executable snapshot, including operator clocks, noise seeds and palettes, while rebuilding geometry-dependent caches. Identical geometry is a no-op. |
| `getDisplayNorthPhi()`, `getDisplaySouthPhi()` | Current first and last LED-row polar angles in radians. |
| `Module.SHOW_FRAMES_PER_SECOND` | Show cadence in frames per second. |
| `setClip(x0, x1, y0, y1)` → `ClipSetResult` | Restrict rendering to a sub-rectangle (used by segment workers). Returns `Module.ClipSetResult.APPLIED` when the band is installed, `FULL_FRAME_KEPT` when the bounds are accepted but ignored because the effect reports `needs_full_frame() \|\| persists_pixels()` (§7.7) and keeps the full-canvas clip, else the rejection reason (`NO_EFFECT` or `INVALID_BOUNDS`). Compare against the enum values — never by truthiness. Both `APPLIED` and `FULL_FRAME_KEPT` are successes; only `APPLIED` means the band is in force. The two rejections want opposite responses: `INVALID_BOUNDS` is a caller bug worth faulting on, while `NO_EFFECT` is the ordinary state between a `setResolution()` and the `setEffect()` that follows. A clip is dropped by any `INSTALLED` `setEffect()` or `RESIZED` `setResolution()` (an `ALREADY_ACTIVE` same-resolution call keeps the clip) and must be re-applied |
| `strobeColumns()` → `bool` | Whether the current effect renders as discrete strobed columns (dark inter-column gaps) rather than a continuous smeared band; `false` when no effect is set. Daydream reads it to decide whether to fill the inter-column gap |

The bridge also exposes a `MeshOps` class for the `solids.html` geometry tool. It runs interactive solid manipulation in its own tooling arenas, separate from the engine arena.

- **Rejections.** `fromSolidName`, `getVertices`, `getFaces`, `classifyFaces` and the operator methods answer a rejected call with `null`, and `MeshOps.getLastResult()` then names the reason as a `Module.MeshOpResult` (`OK`, `UNKNOWN_NAME`, `CONNECTIVITY_OVERFLOW`, `FACE_DEGREE_OVERFLOW`, `ARENA_EXHAUSTED`, `NON_FINITE_ARG`, `ANGLE_OUT_OF_DOMAIN`, `STALE_WRAPPER` or `ARENA_UNAVAILABLE`). Compare against the enum values — never by truthiness — and read it before the next such call, which overwrites it.
- **Responses differ by reason.** An overflow means shrinking the op chain. `ARENA_EXHAUSTED` means calling `clearToolingMemory()`. `STALE_WRAPPER` — a wrapper used after `clearToolingMemory()` reclaimed its storage — means rebuilding the mesh from its base solid. `ARENA_UNAVAILABLE` — the tooling block itself could not be allocated — means mesh operations cannot run, so the tool must stand down rather than retry. All of these are rejections rather than traps, so a failure in a long-lived tab costs the page a null, not the module.
- **Saturated arguments.** A call that *succeeds* can still have moved what it was given: the fraction operators, `snub` and `relax` saturate a finite out-of-domain argument into the operator's domain and render from the saturated value, leaving `getLastResult()` at `OK`. `MeshOps.getLastAdjusted()` reports that when the call returned a mesh, until the next checked mesh operation. A tool that exports the argument it passed must check it, or the exported value carries an out-of-domain bound into a firmware assert.
- **Table reads.** `MeshOps.getRegistry()` lists every registered solid as `{name, category}`, and `MeshOps.getRecipe(name)` returns one entry's authored op chain as `{seed, ops: [{op, param, twist, bakeIterations}]}` in engine-native units, or `null` for an unknown name or a recipe-less entry. Neither touches the arenas. `getRegistry()` sits outside the `getLastResult()` contract; `getRecipe()` clears the channel on entry and records `UNKNOWN_NAME` for an unknown name, so read the preceding operator's result before calling it.
- **Morph coverage.** The module exports the inclusive parameter bands admitted by `Solids::is_morphable_step` for truncate (`Module.MORPH_TRUNCATE_MIN` to `MORPH_TRUNCATE_MAX`), chamfer (`MORPH_CHAMFER_MIN` to `MORPH_CHAMFER_MAX`) and snub (`MORPH_SNUB_MIN` to `MORPH_SNUB_MAX`). Truncate also excludes the interval above `MORPH_TRUNCATE_PINCH_LOWER` through `MORPH_TRUNCATE_PINCH_UPPER`. `MeshOps.getUnsweptOps()` names the authored primitive ops it never admits. The daydream install exports both as `MORPH_SWEEP` in its engine contract.

The bridge also exposes a `PaletteOps` class with versioned `compileAndBakeV4(recipe)` and `inspectV4(recipe)` methods. Both compile a V4 perceptual recipe and return `{status, canonicalRecipe, lut}`, with `lut` a zero-copy view over a 256-entry sRGB LUT, or `{status}` alone on rejection. Inspection also returns `diagnostics` and `fallback`, including the engine's `L`, `C`, `q`, gamut-boundary and hue-path diagnostics. These views share the same read-before-next-call lifetime contract as `getPixels`. Recipe compilation is deterministic and does not touch global RNG. `effectPresetsV4()` completes the class: it returns the authored recipes behind the engine's own palette-driven effects and two tuner-only starting recipes as `[{name, randomHue, recipe}]`, which the palette tuner offers as starting points; `randomHue` marks the presets whose effect varies the base hue at runtime, randomly or by sequence, so the recipe's own hue is only one sample of the preset's hues.

It likewise exports the engine's color, procedural-palette, and geometry math as free functions so JavaScript tools can cross-check the real implementation: `srgb_to_linear_float`, `linear_to_srgb_float`, `srgb_to_linear_interp`, `linear_rgb_to_oklab`, `oklab_to_linear_rgb`, `hsv_to_rgb`, `procedural_palette_linear`, `named_procedural_palettes`, `lissajous`, `mobius_transform`, and `gamut_max_chroma` (returns NaN for non-finite arguments).

The WASM bridge includes stack high-water-mark instrumentation: `stack_paint_canary()` fills the stack with a known pattern at init time, and `stack_high_water_mark()` scans for the deepest overwrite. Every effect switch repaints the canary, so the live mark covers rendering and bridge calls since the latest repaint; the construction + `init()` depth measured just before that repaint is latched separately and reported as `getArenaMetrics().stack.init_high_water_mark`. `wasm_smoke.mjs` gates the live mark after every effect and the latched init peak once after the sweep, both against the creep budget, so a stack-hungry template instantiation reds CI instead of only printing a number.

#### Binding the pixel view

Pixel data is 16-bit linear light (`uint16_t` per channel). The zero-copy `Uint16Array` view is bound directly as the instanced dot-mesh's `instanceColor` attribute, declared `normalized` so Three.js scales 0–65535 → 0–1 linear **on the GPU** — there is no per-pixel divide or float copy in JavaScript (Three.js expects linear color when `THREE.ColorManagement.enabled = true`):

```js
let wasmPixels = wasmEngine.getPixels();     // Uint16Array view, zero-copy
// The `true` flag marks the attribute normalized, so the GPU divides by 65535 on
// read. No JS-side divide or Float32 copy.
dotMesh.instanceColor =
    new THREE.InstancedBufferAttribute(wasmPixels, 3, /*normalized=*/ true);
// → instanced dot-mesh per-instance colors → WebGL renderer
```

The view aliases WASM linear memory and is **not** bound once. Two independent
events invalidate it, and a cached view must be tested for both:

- **Heap growth** — with `ALLOW_MEMORY_GROWTH` (e.g. the lazy MeshOps tooling
  allocation or the first factory-table lookup at a resolution) any later growth detaches the `ArrayBuffer` and leaves the cached
  view zero-length (`wasmPixels.buffer.byteLength === 0`).
- **A resolution change** — the backing buffer is pre-sized to `MAX_W × MAX_H`
  and never reallocated (§7.10), so `setResolution` detaches nothing. It moves
  the *active prefix* instead: the cached view stays live at the previous
  resolution's length. Three.js throws during upload if an existing
  attribute's array byte length differs from its allocated GPU buffer. A stale
  view initially bound to a new mesh can instead allocate the wrong-sized buffer;
  check the view length against the active resolution before binding it.

```js
if (wasmPixels.buffer.byteLength === 0 ||
    wasmPixels.length !== wasmEngine.getBufferLength()) {
  wasmPixels = wasmEngine.getPixels();
  dotMesh.instanceColor =
      new THREE.InstancedBufferAttribute(wasmPixels, 3, /*normalized=*/ true);
}
```

Run that check defensively each frame. A detachment-only guard ships a latent
wrong-resolution-view bug the moment a preset is switched.

### 7.3 The Three.js Renderer (`driver.js`)

The `Daydream` class owns the entire render side. Features:

| Feature | Details |
|---|---|
| **Instanced dot mesh** | One `InstancedMesh` of `W × H` small **hemi**spheres — `THREE.SphereGeometry` with `phiLength = π`, covering only the outward-facing half. `setupDots()` builds that geometry, the material, and the mesh; `precomputeMatrices()` fills each instance matrix from `pixelToSpherical(x, y)` (a `THREE.Spherical`, applied via `setFromSpherical`) and turns the dot radially outward with a `lookAt`. With Cull Back Sphere on, `THREE.FrontSide` suffices. Turning it off selects `THREE.DoubleSide` so the open backs of far-side dots are visible. `precomputeMatrices()` also allocates a zeroed `instanceColor` placeholder when resetting colors. The engine host replaces its array with the WASM pixel view. All `W × H` dots cost one draw call per render pass — two passes per frame while the PiP view below is up. |
| **Linear color pipeline** | `THREE.ColorManagement.enabled = true` and `setPixelRatio(min(devicePixelRatio, 1))`. Colors arriving from WASM are already linear, so no extra conversion. |
| **OrbitControls camera** | A normal `PerspectiveCamera` plus `OrbitControls` for mouse/touch navigation. |
| **Keyboard orbit** | A keyboard-focused canvas uses the arrow keys to orbit and `+`/`-` to dolly. During simulator playback, Left/Right select presets unless the canvas has keyboard focus, in which case they orbit. During shader workbench playback, use Left/Right to select presets and Shift+Left/Right to orbit. While paused, plain ArrowRight steps a frame and Shift+ArrowRight orbits right. Pointer focus does not claim those keys, preserving the preset and paused-frame shortcuts on the global handler. |
| **On-demand repaint** | The animation loop repaints only after a simulation step, camera movement, POV sweep progress, or `invalidate()`. Any caller that changes visible scene state without one of the first three must call `invalidate()`, especially for changes that must appear while paused. |
| **Context-loss recovery** | `webglcontextlost` stops GL work, aborts recording, and presents an accessible reload prompt; `webglcontextrestored` clears the lost state and schedules a repaint. |
| **Picture-in-picture** | A clone of the main camera, placed at the antipode of its orbit position each frame with the hemisphere cull re-aimed to match, renders the opposite hemisphere into a small square bottom-left viewport, or bottom-right in the shader and branching workbenches (`pipOnRight`). Suppressed when Show PiP is off, when `compactViewport` (canvas-container width, or window width when `pipOnRight`, ≤ `MOBILE_BREAKPOINT_PX`), under `navigator.webdriver`, and while recording. |
| **Axes overlay** | Three `THREE.Line`s for X/Y/Z visible on toggle, plus a `CSS2DRenderer`-backed `LabelPool` for the six axis-direction labels ("X / Y / Z" and "-X / -Y / -Z") with zero allocation per frame. |
| **Resize observer** | `ResizeObserver` on the canvas container recomputes camera aspect, refits the orbit distance while it remains at the previous fit, preserves user zoom, and updates viewport and `compactViewport` (page layout uses `matchMedia`). |
| **Fixed-rate stepping** | Each repaint advances at most one `1/FPS` simulation step. Excess backlog is dropped, so sustained repaint rates below `FPS` slow the simulation. The engine's presentation interval follows elapsed time during live playback and advances one step per frame while recording or single-stepping. |

### 7.4 Application State (`state.js`)

Daydream uses a tiny pub/sub state container plus a URL-syncing wrapper. An exact canonical shader-document ID without `view=simulator` redirects to the [shader workbench](https://woundedlion.github.io/daydream/tools/shader.html); PascalCase aliases and `view=simulator` stay in the simulator. ShaderChain, in any spelling and regardless of `view`, always opens the workbench. The simulator sets `view=simulator` for shader-document effects so shared links reopen in the simulator, and clears it for other effects.

```js
const routeView = (effect) =>
  SHADER_DOCUMENT_EFFECTS.includes(canonicalEffectId(effect)) ? 'simulator' : null;
const effect = canonicalEffectId(DEFAULT_EFFECT);
const appState = new AppState({
  effect,
  view: routeView(effect),
  resolution: 'Phantasm (288x144)',
});
const syncRoute = () => appState.set('view', routeView(appState.get('effect')));
appState.subscribe((key) => { if (key === 'effect') syncRoute(); });
const urlSync = new URLSync(appState, ['effect', 'resolution', 'view'], {
  effect: (v) => knownEffects.has(canonicalEffectId(v)),
  resolution: (v) => Object.hasOwn(resolutionPresets, v),
  view: (v) => v === 'simulator',
});
syncRoute();

appState.subscribe((key, value, old) => {
  if (key === 'effect') applyEffect();
  else if (key === 'resolution') applyResolution();
});
```

- **`AppState`** — flat key→value store with a `subscribe(callback)` API. Setting a key fires the callback only if the value actually changed. The sidebar and lil-gui both write through `appState.set(...)`, so they stay in sync without explicit coupling. `update(patch)` batches: every key in the patch is written first and only then are subscribers notified, one event per changed key, so a callback that reads a sibling batched key sees its post-batch value instead of a half-applied state.
- **`URLSync`** — reads tracked keys from `window.location.search` on construction (URL beats default), coercing each raw string to the seeded default's type. The third constructor argument is a per-key validator map applied to that raw string; a key whose predicate rejects keeps the validated default, so a hand-edited link cannot poison state and no consumer has to re-validate afterwards. A predicate that gates on a lookup table tests own keys (`Object.hasOwn`) and the table carries a `null` prototype, or `?resolution=constructor` passes on the prototype chain. Writes back to the query string are debounced through `history.replaceState`. Shareable links like `?effect=Raymarch&resolution=Phantasm%20(288x144)` work out of the box.
- **URL write ownership** — `URLSync` is the app-wide single owner of URL writes, reachable as `getActiveURLSync()`; constructing a new one disposes the previous. `src/ui/url_params.js` routes each parameter change through `setParam(key, value)`, which buffers an ad-hoc entry. Numbers use the shortest decimal that preserves the engine's float32 value, and `null` marks a deletion. The debounced flush is a read-modify-write at fire time: it re-reads the live query string, overlays the tracked state keys, then overlays the ad-hoc buffer — so concurrent state and GUI updates merge into one `replaceState` instead of clobbering each other. `reset(excludedKeys)` drops every param outside the exclusion set through that same debounced flush, which re-asserts tracked state and surviving ad-hoc entries so a change still inside the window is not lost — an effect switch resets on every change, so a burst costs one write rather than one per switch. Both `URLSync` paths and the standalone-page writer in `src/ui/url_params.js` emit through the exported `writeUrl(params)`, which assembles `pathname + ?query + location.hash` and calls `replaceState`, so no path can drop the fragment. Switch rollback discards pending URLSync writes and restores the snapshotted `pathname + search + hash` directly through `replaceUrl(url)`. Both `writeUrl` and the exported `replaceUrl(url)` under it swallow a refused write (browsers rate-limit `replaceState` and throw past the limit): the URL is cosmetic, and a throw escaping into a switch rollback would be reported as unrecoverable state.
- **Refused writes retry, bounded** — browsers rate-limit `replaceState`, so a refused flush keeps the ad-hoc buffer and any pending reset and re-arms after `URL_FLUSH_RETRY_MS`, deliberately longer than the debounce. Tracked keys need no such hold, because every flush re-reads them from state, and a shorter debounce never displaces an armed retry. After `URL_FLUSH_MAX_RETRIES` — which outlasts WebKit's rate-limit window — the refusal is treated as persistent and the buffer is dropped with a warning.
- **`suspend()` / `resume()`** — bracket a multi-step state transaction so no URL is written from inside it; `src/app/app_route_state.js` takes the hold during shader-document initialization and while preserving a refused link. `app_boot.js` releases it when startup settles without a refused link, and `app_shader_documents.js` releases it when the original refused link is abandoned. `suspend()` disarms an already-armed flush (the constructor's canonicalization arms one before any caller can suspend) and carries its delay, so a suspension crossing a retry cannot let `resume()` pull the ladder's wait forward. Nesting is counted; the outermost `resume()` schedules the accumulated write.

### 7.5 The Effect Sidebar (`sidebar.js`)

The left-edge effect list is a small custom widget:

- **Preset count in the label.** Each button reads `Name (N)`, where N is the effect's authored preset count from the engine's `getEffectPresetCounts()` — the registry's `preset_count`, which is `PRESET_IDS.size()` when the effect names its presets and `authored_preset_count()` (the `PRESETS` table's length) otherwise. The displayed value is floored at 1, so an effect with no preset table still shows `(1)`. If the call fails, every label omits the count.
- **Persistent button references**: re-sorting by name or size (live `sizeof` from `getEffectSizes()`) re-appends the existing button nodes in the new order without recreating them; `setEffects()` itself rebuilds the list from scratch.
- **Keyboard navigation** — Up/Down move the focused button one entry, wrapping at the ends. Left/Right move one column — the row count of the mobile column-flow grid, so they wrap within the row, or 1 in the desktop single-column list, where every arrow steps one entry (`navTargetIndex`, `src/ui/sidebar_logic.js`). Home and End jump to the first and last entries. Typing an effect name prefix moves focus to the next match. The query resets after 500 ms of inactivity. Enter selects the focused effect. Space extends an active query or selects the effect when no query is active.
- **Mobile horizontal scroll**: when laid out as a horizontal strip, scroll arrows fade in/out based on scroll position via a `ResizeObserver` + scroll listener.
- **Per-resolution filtering.** Each resolution offers its curated list plus the registered effects absent from both curated lists, excluding the shader workbench's `ShaderChain`. If the active list omits a requested effect, including one from a `?effect=…` link, its first effect loads instead.

### 7.6 GUI Auto-Generation

The parameter controls in the effect panel are entirely driven by what C++ registers via `register_param()`; a fixed set of panel actions sits above them. When an effect is loaded, the simulator calls `getParameterDefinitions()` and builds `lil-gui` controls:

```js
params.forEach(p => {
    const controller = gui.add(state, p.name, p.min, p.max);
    controller.onChange(v => wasmEngine.setParameter(p.name, v));
});
```

`getParamValues()` is polled after simulation steps and on invalidated frames to sync the GUI with parameter values that the animation system has changed autonomously. While paused, the panel continues reconciling on each animation frame. The sync skips any control the user is currently interacting with to avoid fighting the slider. A per-effect **Reset** rebuilds the GUI from defaults, and **Export** copies the current preset-exportable values as a positional C++ brace-init list (`{ 0.85f, 4, true }`) suitable for `PRESETS` tables. If a segmented-render parameter snapshot is temporarily unavailable after an edit, Export uses the values displayed by the current parameter schema. A chain exports the complete `ShaderChainBindings.getSnapshot()` as JSON. An effect with presets gets a **Preset** dropdown that selects the live preset by its zero-based index. Effects with more than one preset also get **Previous Preset** and **Next Preset** buttons. Each sync mirrors the live preset into the engine that owns the definitions before reconciling the resulting schema. A failed mirror skips subsequent value synchronization.

Three behaviours the definitions loop above does not show. **Stage folders**: pullback-shaded effects are grouped rather than listed flat — the panel groups parameters by the `group` each one registers and builds one folder per group, ordered by `group.order`. An effect with a `Colorize` group has its color, knotwork and potential controls subdivided by purpose instead, and rows the current selections do not use are hidden. A parameter with no group is still built, at the panel's top level, and logged. **Warnings** appear beside the control. A definition's `warning` explains why the engine refused the last write to that parameter. The parameter keeps its previous value. The panel re-reads the warnings after each edit and rebuilds when they change. **Persistence**: ordinary effects store accepted named values. Chains store complete typed snapshots and restore them atomically. Imports accept schema 6 snapshots only, and preserve refused links.

### 7.7 Segmented POV Workers (`segment_worker.js`)

Phantasm hardware uses N Teensys, each rendering one segment rectangle: an arm's half-width crossed with a Y-band computed by the engine's `segment_map()`/`segment_x_col()` (`pov_segment_map.h`). N=4 is the qualified default; N=8 is the compile-tested firmware profile. Daydream reproduces the *partitioning* in software — its `computeSegmentRange()` (`src/segments/segment_layout.js`) calls the engine's `pov::segment_range()` compiled to JavaScript by `targets/wasm/segment_geometry.cpp`, using the same arm/Y-band split (a general even-N tiler that also drives the 2–8-way preview), though it does not model southern segments' reversed strip direction (`y_step = -1`) or the hardware's power-of-two segment-count constraint — so the band partition, not the full strip wiring, is exercised before fabrication. A `SegmentController` (`src/segments/segment_controller.js`) owns the worker pool — dispatching renders (`renderParallel()`), fencing stale frames by generation, and compositing results (`composite()`) — while each `src/segments/segment_worker.js` hosts one WASM instance:

```
Main thread                         Workers (one WASM each)
drawFrame() {                       init / setEffect / setDisplayCaps:
  if (segments.ownsDisplay)           engine.setClip(xN0, xN1, yN0, yN1)
    segments.tick();
  else                              render message:
    engine.drawFrame();               engine.drawFrame()
}                                     postMessage({type:'frame', pixels:Transferable})

segments.tick() composites the completed generation (or holds the last
published frame), then dispatches a render if none is in flight.
```

Key properties:
- **Isolated WASM instances per worker** — each segment has its own arena, its own RNG stream, and its own effect state. The stream is *per effect load*: every `setEffect()` reseeds the shared `Pcg32` from `hs::stable_effect_seed(identity.rng_seed_key)`, mirroring the device's per-effect reseed. The seed is a pure function of the effect's immutable RNG key, so every instance loading the same effect derives the same stream locally — a pool rebuilt mid-session matches a main-thread engine that has already switched effects N times.
- **Effect-switch recovery is bounded** — a worker that rejects an effect switch latches the pool fault. Each later effect switch rebuilds the latched pool, up to two consecutive rebuilds that fail to reach ready. After that, change the resolution or segment count, or toggle segmented mode to restart the pool.
- **Shared compilation when available, warmed before the spawn** — `pageWarmer.warm()` (`src/segments/module_warmer.js`) attempts to re-fetch the worker's whole module graph — `src/segments/segment_worker.js`, the WASM glue, `src/segments/segment_layout.js`, `generated/segment_geometry.js`, `src/segments/worker_protocol.js`, `src/effects/param_sync.js`, `src/engine/workbench_bindings.js`, `src/renderer/presentation_clock.js`, [src/shared/engine_halt.js](https://github.com/woundedlion/daydream/blob/master/src/shared/engine_halt.js) and the binary — with `cache: 'no-cache'`, to reduce deploy skew. Failed or skipped warm attempts can still leave cached modules from an earlier deploy. It also compiles the drained binary into the page-wide `ModuleWarmer`, and the spawn passes that `WebAssembly.Module` in each worker's `init`: when available, the shared module lets an N-worker pool use one compilation instead of N. Warms are deduped per module graph over `WARM_INTERVAL_MS`, because lil-gui fires `onChange` per drag step and the segment-count slider would otherwise revalidate the graph several times a second. A binary the engine refuses drops the held module — reported by the worker as `engineRejected` with `sharedModule` — and triggers a bounded automatic boot retry that compiles per worker. A warm past the dedupe window re-fetches the shared module.
- **`setClip(x0, x1, y0, y1)`** sets the worker's display rectangle for clipped effects. The render bounds include margins, so shaders such as SphericalHarmonics can shade extra rows. `drawFrame()` reads back only the display rectangle. The worker transfers that rectangle with `extractSegment()` and the main thread places it with `compositeSegment()`, both from `src/segments/segment_layout.js`.
- **Per-instance render settings must be re-sent** — `setPoleLod` writes `pole_lod_aggressiveness`, `setTemporalSampling` selects the `Spacetime` sampling surface, and `setDisplayCaps` sets the display latitude endpoints. All three settings are global to a single WASM instance. Changes on the main thread do not reach the pool, so the controller must forward all three settings to every worker during initialization and whenever they change.
- **Cross-segment history requires full-frame rendering.** MeshFeedback samples previous framebuffer pixels beyond the band. Dynamo's `World::Trails` keeps point history whose projected positions can move between bands under rotation. Both report `Effect::needs_full_frame()` through the pipeline's `any_crosses_segments` trait. The device and simulator keep the full canvas for effects with `needs_full_frame()` or `persists_pixels()`. In this case `setClip` reports `FULL_FRAME_KEPT` and the worker transfers only its segment from the full readback.
- **One-frame pipeline** — frame N's render is dispatched fire-and-forget; frame N-1's results are composited synchronously at the start of the next tick (immediately on arrival while paused). The stats overlay's `max` row — the slowest worker's own `drawFrame()` — is the comparable number, and is the closest stand-in for what the multi-Teensy hardware sees. It is not a bound on it: `computeSegmentRange()` pins each arm to a fixed column half, while the firmware's `segment_clip()` trades the two halves between the arms every half-revolution, so a segment's `Compute` — and the `max` over them — covers one of the two halves that board actually sweeps rather than the costlier one. The `round-trip` row below it spans dispatch to last worker response, so it also carries structured-clone, `ArrayBuffer` transfer and main-thread event-loop latency that the hardware has no analogue for.
- **Boundary overlay** — a "Show Boundaries" toggle paints cyan markers on the segment edges in the composite buffer to make the partition visible.
- **Protocol version handshake** — `src/segments/worker_protocol.js` exports a `PROTOCOL_VERSION` that both ends stamp and check. Each worker posts a `booted` ping carrying it *before* instantiating WASM, and the controller's `init` message carries it back; either side faults on a mismatch — a stale controller or worker protocol version against a newer peer — instead of drifting on reshaped message fields.
- **Watchdogs, bounded boot retry, and a latched fault** — a worker that hangs or fails to load without throwing fires no `onerror`, so three deadlines bound the pipeline: the `booted` ping (module fetch + evaluate), pool readiness (WASM instantiate), and render liveness. The render deadline is re-armed on every distinct segment frame, so a slow effect keeps extending it while a true stall still faults. A message-less `error` event or a rejected shared module before the pool is ready rebuilds the pool up to `MAX_BOOT_RETRIES` times, a fixed `BOOT_RETRY_DELAY_MS` apart; other failures and exhausted retries latch. Latching terminates every worker and halts the pool with no auto-restart, replacing the per-segment stats table with a fault banner naming the segment and the reason — it stays down until an effect switch (bounded by `MAX_FAULTED_REBUILDS`), a resolution change, a segment-count change, or a segmented-mode toggle rebuilds the pool.

### 7.8 Vendor Importmap (CDN by Default / Local Opt-In)

Each page that imports bare specifiers embeds a static `<script type="importmap">`
whose exact SHA-256 is pinned in its CSP `script-src`. Both `palettes.html` and
`profiler.html` use page-relative modules without import maps. The committed
maps resolve libraries from jsdelivr at the versions pinned in `package.json`.

`npm run importmap` regenerates the page maps and their CSP hashes. For offline
development with populated `three.js/` and `node_modules/` directories,
`npm run importmap:local` rewrites the page maps to local paths. Do not commit
those HTML changes; `npm run importmap` restores the all-CDN defaults.

The generated integrity map covers the top-level libraries, the addons the app
imports, and their relative static dependencies, including three.core.js.
Integrity checks use each module's resolved URL. Import-map `integrity`
is supported by current Chromium, Firefox and Safari. Browsers without support
ignore the key, so SRI provides no coverage there. A `Content-Security-Policy` meta tag, carried by
`index.html` and each tool page, bounds this on every browser
by origin: script loads are restricted to `'self'` plus the CDN origins that
page actually uses. The embedded import maps are authorized by their exact
hashes. `script-src` contains no `'unsafe-inline'`. The palettes and Profiler
pages use relative imports. The external
`src/shared/module_load_guard.js` script reports entry-module failures.
The CSP enforces an origin boundary. Pages that load the WASM engine need `'wasm-unsafe-eval'`
for the module instantiation itself, but not the far broader `'unsafe-eval'`:
the module is linked `-sDYNAMIC_EXECUTION=0 -sEMBIND_AOT=1`, so embind's
per-binding invokers are emitted into the glue at link time instead of being
built with `new Function` at module-creation time, and the shipped glue
generates no code at runtime (asserted by `wasm_smoke.mjs`). `font-src` allows
`data:` for the woff2 lil-gui inlines in its stylesheet.

### 7.9 Video Recording (`recorder.js`)

A `VideoRecorder` wraps `MediaRecorder` over an offscreen capture canvas's `captureStream(0)`. In single-engine mode, a capture is due on a tick that advanced the simulation. In segmented mode, a capture is due on the repaint where `captureReady()` reports a newly landed composite, including the repaint after a paused step. A pool overrun can omit a captured image. The driver issues at most one `recorder.captureFrame()` — which blits the source canvas into the offscreen canvas and requests a frame from the stream — per repaint, because several `requestFrame()` calls in one task carry a single timestamp and the stream cannot emit them as separate video frames. When a detached instance-color alias sends the repaint round again, the due capture joins a `heldCaptures` backlog that drains one frame per subsequent repaint. Manual requests select when images are offered to the track. Encoded timing follows real elapsed time. While the page is hidden, the encoder and elapsed readout pause, so the recording omits that interval. Browsers without track `requestFrame()` use a wall-clock capture timer. A deterministic simulated image sequence does not guarantee a fixed-rate encoded timeline or byte-identical recordings; browser scheduling, codec behavior, and encoding metadata can differ.

Codec priority is MP4/H.264 → WebM/VP9 → WebM/VP8. Capture always goes through the offscreen canvas: it is either scaled to a target height for size-controlled exports, or pinned to the source's start-time size at native resolution. Either way the recorded track's frame size is fixed for the whole session, so a mid-recording resolution change cannot alter the encoded dimensions. The per-frame blit is a centered letterbox/pillarbox fit rather than a plain rescale: the source is scaled until it fills whichever offscreen dimension it reaches first, centered, and the leftover margin is cleared — so a source whose aspect no longer matches the pinned track is bordered, never stretched. A transient 0×0 source mid-resize is skipped and the offscreen keeps its last good frame.

Both save paths bound how much video may sit in RAM, and crossing either bound stops the recording rather than letting the tab climb to an OOM that would lose it outright. Chunks accepted before the bound are retained for saving; the chunk that crosses it and later chunks are discarded. A browser without the File System Access API (Firefox, Safari) has no streaming save and buffers the whole recording in memory, so that sink ends the session at `MEMORY_BUFFER_LIMIT_BYTES`. On the streaming path the file handle comes from a Save dialog, and the encoder starts only after the dialog closes; every chunk not yet written to disk is held in memory while the file opens and while writes are pending. That backlog is capped at `WRITE_BACKLOG_SECONDS` of video at the latched bitrate, after which the session stops. The queued chunks reach the file as a clean prefix if its writes finish successfully. Cancelling the Save dialog also ends the session, so the recorder never keeps capturing frames nothing will write.

### 7.10 Resolution Presets

| Name | Width × Height | Notes |
|---|---|---|
| `Holosphere (96x20)` | 96 × 20 | Matches the original Holosphere hardware |
| `Phantasm (288x144)` | 288 × 144 | Matches Phantasm; default in the web simulator |

Switching presets does a full WASM reset: `setResolution(w, h)` updates the active width/height and drops the current effect — the pixel buffer is pre-sized to `MAX_W × MAX_H` and deliberately never resized (a realloc could move its backing store under `ALLOW_MEMORY_GROWTH` and detach every outstanding `getPixels()` view), so `getPixels()` returns a view over just the active prefix. `setEffect(name)` then rebuilds the effect at the new template instantiation. The sidebar swaps to the matching favorites list (§7.5).

### 7.11 Standalone Design Tools (`daydream/tools/`)

Each tool is a standalone HTML page. The shader and branching workbenches share the simulator's Three.js view and display pixels rendered by the WASM engine through `ShaderChain` and `ForkFest`, respectively. The solids tool uses `MeshOps` with Three.js and the palette tool uses `PaletteOps` with 2D canvases. All four require the WASM module and display a fatal banner if it fails to load. `lissajous.html` and `mobius.html` implement their geometry math in JavaScript and render with Three.js.

| Tool | What it does |
|---|---|
| `branching.html` | Tunes seeded growth, compares noise fields and exports C++ presets. Preview fine Plot lines or tapered Scan strokes with the shared display controls. See the [branching parameter guide](https://github.com/woundedlion/pov/blob/master/docs/branching.md). |
| `lissajous.html` | Designs spherical Lissajous curves with live frequency / phase sliders; outputs a C++ `LissajousParams` initializer for the engine's Lissajous effects (`Fishbowl`, `Comets`). |
| `mobius.html` | Visualizes Möbius transformations on the sphere through a stereographic projection that follows the engine's convention; lets you sweep the four complex coefficients, see the warp on a latitude-longitude grid, and copy a C++ `MobiusParams` initializer. |
| `palettes.html` | Tunes `ProceduralPalette` cosine coefficients and versioned `GenerativePalette` recipes, exports complete canonical C++ recipes, renders engine-returned LUTs on 2D canvas contexts, and reports compile status and normalization adjustments inline. |
| `profiler.html` | Inspects Phantasm qualification sweeps, including per-effect draw-time traces, preset intervals and instrumented call trees. Opens the bundled `profiler.json` or a local `report.json`. |
| `shader.html` | Authors pullback shaders against the complete stage vocabulary with the live sphere preview. The chain is a pipeline strip of stage chips banded by carrier family, each stage tuned by parameters inline on its own chip; a band's `+` inserts the operator directly when its gap admits only one, otherwise opens a popup listing the operators the gap accepts. It opens current shader documents and is absent from the normal effect-card roster. |
| `solids.html` | Conway operator playground — chain `truncate`, `kis`, `ambo`, `dual`, etc. on Platonic / Archimedean / Catalan / Islamic-pattern seeds and visualize the result. Backed by the WASM `MeshOps` bridge with dedicated tooling arenas, separate from the engine arena. |

The Three.js pages embed static import maps, resolving from the CDN by default or from the local `three.js/` after `npm run importmap:local`. `palettes.html` and `profiler.html` use page-relative modules without import maps. The palettes page sets `script-src 'self' 'wasm-unsafe-eval'` for the engine. The Profiler page sets `script-src 'self'`.

---

## 8. Building and Testing

For Windows remote builds from committed worktrees, see [Remote builds on BABUINO](https://github.com/woundedlion/pov/blob/master/docs/remote_builds.md).

Check the two repos out as siblings, so the WASM install step can write directly into the simulator tree:

```
work/
├── pov/                 (Holosphere engine — C++ firmware + WASM build)
└── daydream/            (web simulator — receives WASM artifacts)
```

The tested tool versions are pinned in `tools/build_pins.py`; the `just` recipes check them and refuse mismatched versions where output depends on them.

### 8.1 Running the Simulator

The simulator is a static web app. Serve the daydream directory from any HTTP server:

```bash
python -m http.server 8000 --bind 127.0.0.1
# open http://127.0.0.1:8000
```

URL parameters control the initial state (mirrored back by `URLSync`, §7.4):
```
?effect=IslamicStars&resolution=Phantasm%20(288x144)
```

**Optional local vendor checkout.** The simulator runs against jsdelivr CDN by default. To work offline, populate the local vendor dirs, cloning the Three.js release tag (`rNNN`) that matches the `three` version (`0.NNN.x`) pinned in `package.json`:

```bash
cd daydream
npm ci                   # populates node_modules/lil-gui/
git clone --depth 1 --branch rNNN https://github.com/mrdoob/three.js.git
```

After populating them, run `npm run importmap:local` to point the pages' embedded import maps at the local copies. Do not commit the modified HTML pages; `npm run importmap` restores all-CDN maps and CSP hashes (§7.8).

**Live demo.** The `master` branch of daydream is published to <https://woundedlion.github.io/daydream/> via GitHub Pages. It serves the committed all-CDN import map.

In the daydream checkout, regenerate the tool utility stylesheet with `npm run generate:tailwind`; the pinned Tailwind dependency scans the tool HTML and browser JavaScript. Commit `daydream/tools/tailwind.css` with changes that introduce utility classes.

### 8.2 WASM Build

The build is driven by **CMake presets** ([`CMakePresets.json`](https://github.com/woundedlion/pov/blob/master/CMakePresets.json)) so the same commands work on any platform with pinned CMake and [Emscripten](https://emscripten.org/). Install Ninja and the pinned Emscripten SDK. The `just` WASM recipes load `emsdk_env` automatically from `EMSDK` or the sibling `../emsdk` checkout. For direct CMake commands, activate `emsdk_env` in your shell first:

```bash
cmake --preset wasm-release                     # configure (Emscripten toolchain)
cmake --build  --preset wasm-release            # build holosphere_wasm.{js,wasm}
cmake --build  --preset wasm-release-install    # build + install into ../daydream/
```

Use `wasm-debug` for an unoptimized build with assertions (`-sASSERTIONS=1`). Build outputs go to `build/<preset>/`. The `justfile` provides cross-platform shortcuts that forward to these presets: `just build` (release), `just build-debug`, and `just install` (smoke + install into `../daydream`). `just smoke` rebuilds and then drives the shipped module through [`scripts/wasm_smoke.mjs`](https://github.com/woundedlion/pov/blob/master/scripts/wasm_smoke.mjs) under Node — the release runtime gate in CI's `wasm` job; `just smoke-debug` runs its debug/dev-bindings gate with the shared stack ceiling. The `just` recipe graph is `install → smoke → build`, so `just install` writes the module and provenance markers for the build the runtime gate exercised.

The WASM target (`CMakeLists.txt`, `EMSCRIPTEN` branch) configures:
- Source paths: `targets/wasm/wasm.cpp` plus the translation units listed in `cmake/engine_sources.ini`
- Include paths: repository root only (root-qualified includes)
- `-sALLOW_MEMORY_GROWTH=1` — WASM heap can grow for large meshes
- `-sMODULARIZE=1 -sEXPORT_ES6=1` — ES6 module output
- `-sSTACK_SIZE` — set exactly once per build type, never in the shared block, so link-line order cannot change it. Release builds keep it small because effects use arenas rather than deep recursion; debug gets more because `-O0` disables inlining and stack-slot coalescing
- `-O3 -ffast-math -fno-finite-math-only -flto -msimd128` for release, `-O0 -g -sASSERTIONS=1` for debug (`-fno-finite-math-only` must follow `-ffast-math`, which otherwise folds `std::isfinite()` to true and lets the compiler assume no NaN/Inf — parameter admission and debug sink assertions rely on finite semantics in LLVM; link-line `-ffast-math` also enables Binaryen `--fast-math`, which has no `-fno-finite-math-only` counterpart, so release WASM finite-value behavior requires smoke validation)

The install step also writes `generated/pov_segment_map.json` — the segment→canvas golden the simulator's cross-check reads as the firmware reference — the shader validator helpers, shader documents and their catalog, the wasm32 operator catalog, `README.md`, and `docs/screenshots/`. Beside the `.js`/`.wasm` pair it records the engine SHA, binary hash, and toolchain marker consumed by Daydream's provenance gate.

### 8.3 Native Tests

The unit suite is a native (non-WASM) Clang build with asserts enabled, also driven by a preset:

```bash
cmake --preset tests          # configure (cmake/toolchain-native-clang.cmake)
cmake --build --preset tests  # build all native test runners and helper tools
cmake --build --preset tests --target excluded_targets  # compile-only coverage of EXCLUDE_FROM_ALL targets
ctest --preset tests          # run the suite at the short default window
just test                     # the same suite at CI's deeper window
```

For an effect iteration, build its dependency-local runner and select the module:

```bash
cmake --build --preset tests --target test_shapeshifter -j4
build/tests/tests/test_shapeshifter shapeshifter_oracle
# Or configure, build and run with one cross-platform recipe:
just test-target shapeshifter shapeshifter_oracle
just test-target dreamballs effects
just test-target hopf effects
just test-target mindsplatter mindsplatter
just test-target dynamo effects
just test-target mobiusrings effects
```

The native suite defaults to latitude profile 0. Run
`bash tools/ci/p1_plot_scan.sh` to build `test_engine` in its own
`build/tests-p1` tree and run the `scan`, `plot_scan`, `sdf` and `filter`
modules under physical latitude profile 1, as in CI's `thread-sanitizer` job.
Other modules are qualified under profile 0.


On Windows, the executables have an `.exe` suffix. With no module arguments, a local runner executes all its own tests; `--list` shows its modules. The per-effect white-box runners expose their portion of the existing `effects` module, including its `HS_EFFECTS_FULL` tier.

| Target | Tests |
| --- | --- |
| `test_engine` | Foundation, geometry, render core and hardware, including BranchGrowth fixtures using Storm and test configurations |
| `test_all_effects` | Roster sweeps, effect factory and parameter marshaling, composed effects, render properties and death cases |
| `test_shapeshifter` | ShapeShifter oracle, tiles and effect cases |
| `test_mindsplatter` | MindSplatter cases and oracles |
| `test_render_hashes` | Render hashes of every roster effect at every preset, printed for `tools/render_diff.sh`; outside `run_tests` and the default build |
| `test_dreamballs`, `test_hopf`, `test_dynamo`, `test_mobiusrings` | Each effect's white-box cases and temporal oracles |
| Other `test_<family>` targets | Effect cases split by dependency; Hankin/Islamic mesh cases share `test_mesh_effect`; Conway morph and op-chain modules build as `test_conway_effect` |
| `run_tests` | Complete compatibility umbrella used by existing CTest and CI entry points |

The umbrella and local runners link the same compiled case objects. `tests/test_main.cpp` supplies the module CLI and CI depth checks, and `tests/process_setup.cpp` suppresses Windows error dialogs in every native executable. `tests/engine_libraries.cmake` shares engine objects across compatible compile contexts; separate objects retain helper tools' different ABI, scan metrics, display/offset, math and sanitizer settings. The build's engine_compile_contexts.txt report records those variants. `cmake/engine_sources.cmake` supplies the translation units listed in `cmake/engine_sources.ini` to native and WASM targets, and the WASM arena budget; capture producers use the same list, and `platformio.ini` builds it into every firmware image. Coverage instruments the shared case and engine objects as well as the umbrella.

The per-effect smoke and determinism window is `HS_SMOKE_FRAMES`. Its local default is short enough that no preset transition arms, so the pause, slot-reuse and FIFO-expiry paths never execute; `just test` and every CI leg raise it, and `run_tests` refuses a shallower window when `CI` is set. Case lists invoke `HS_RUN(test_case)` or `HS_RUN(test_case, arguments...)` so failure context retains the case name inside lambdas and shared helpers.

The suite must use Clang — the engine relies on GCC/Clang `__attribute__` extensions MSVC rejects. The native toolchain file ([`cmake/toolchain-native-clang.cmake`](https://github.com/woundedlion/pov/blob/master/cmake/toolchain-native-clang.cmake)) locates Clang via `EMSDK` (or a sibling `../emsdk`) and, on Windows, transparently handles the resource compiler and `lld-link` so no Visual Studio Developer Prompt is required. Reusable CMake interface targets select test capabilities and widen the host-only budgets: the inline type-erased animation slot (the 64-bit host inflates every embedded pointer past the 32-bit device footprint) and, most significantly, `GLOBAL_ARENA_SIZE`, which host effect harnesses raise far above the device budget so the effect smoke harness can render every effect without OOMing mid-run. The firmware/WASM footprint is unchanged: the real budget stays available as `DEVICE_GLOBAL_ARENA_SIZE`, which the device-budget `static_assert`s check even in the host suite. A high-water mark measured in the native suite is therefore *not* a device figure — it is a 64-bit measurement against an inflated ceiling.

Unit coverage spans the math, geometry and memory core, color, easing and waves, reaction-diffusion graph integrity, filters, the plot samplers and the Scan/mesh rasterizer, solids-registry invariants, the Conway/Hankin mesh operators, and animation. Beyond those, the suite runs:

- **An effect smoke harness** that constructs and renders every effect with asserts on, plus a cross-run determinism pass that re-renders each effect under a fixed clock and diffs the frames. Both run at 96×20 by default, and additionally at the production 288×144 alongside a white-box correctness block when `HS_EFFECTS_FULL=1` is set. Pull requests and master pushes run both the full IEEE correctness leg and the shipping fast-math smoke leg.
- **A death harness** that spawns subprocesses to confirm `HS_CHECK` invariants trap. CTest splits its case table across the `unit_death_<k>` shards, each running the cases whose index modulo the shard count is `k`; `unit_death_census` merges their records, fails unless every enabled case ran exactly once, and prints guard coverage. `run_tests death` runs the whole module in one process. It pins a sample of the guard sites the generated census counts. `tests/check_death_pins.py --new-guards`, run by CI, `tools/commit_checks.sh <base>..<tip>` and the pre-push hook, fails when a range adds an always-on guard that no case pins and no `// no death case: <reason>` comment waives. The census includes `HS_AUDIT_CHECK` and `HS_ASSERT_BLOCK_ALIVE`, but the new-guard check exempts both. The same module compares cold and warm effect frame folds in fresh subprocesses, where a `capture` mismatch identifies a determinism failure.
- **Hardware-layer tests** for the Phantasm multi-board sync core (`hardware/pov_sync.h`, [frame-sync test plan](https://github.com/woundedlion/pov/blob/master/docs/specs/phantasm_frame_sync_spec.md#12-test-plan-host-testable-where-possible)), the HD107S SPI wire format and color correction, and the POV driver tiling proofs (each LED write covers the canvas exactly once).
- **WASM marshaling tests** that keep the JS definition and value streams index-aligned and validate ParamHost schema hooks, integer endpoints, described and typed fields, and authored snapshot ranges.

`tests/run_tests.cpp` owns the complete module roster; `tests/test_targets.cmake` selects the dependency-local runners. Adding a `tests/test_<module>.h` takes three edits, each pinned by its own CTest case:

1. `#include` the header in the appropriate grouped runner under `tests/` and add its forwarding entry point in `hs_test::module_runners`. The `unit_module_includes` test balances the compiled groups' module includes against the dispatcher roster and requires every header outside the non-module list to be included by name.
2. Add an `X(name, entry_point, effects_tier)` row to `HS_TEST_MODULE_LIST`, the X-macro that expands into `MODULES[]`. Set `effects_tier` true for a module that reads `effects_full_suite()`, false otherwise. `end_module()` rejects a module that runs no assertions.

3. Make every new case reachable and asserting. The `unit_case_calls` CTest checks the following rules.

   - The scan covers column-0 void, bool, int and size_t definitions named `test_*`, `check_*`, `case_*`, `verify_*` and `expect_*` in `tests/*.h` and `tests/*.hpp`. It also covers `run_*_cases` and the named sweep drivers `smoke_one`, `determinism_one` and `clip_clear_parity_one`. Among indented members, the scan covers only `static void test_*` definitions.
   - Every scanned case must be reachable from its module's `run_*_tests()` through a call chain or a file-scope reference. Off-roster headers, the named sweep drivers and indented `static void test_*` members resolve against the shared test and tools corpus.
   - Every case must reach an `HS_EXPECT*` or `static_assert` directly or through helpers. Death `case_*` definitions are expanded into `test_death.h` and must be reachable, but need no assertion; `tests/check_death_pins.py` checks their registration against `tests/death/registry.h`.

   There are no measured assertion floors or exact case-count pins to update when a test changes.

CMake derives its per-module CTest registrations from `HS_TEST_MODULE_LIST`; `unit_module_roster` checks the parsed names against the compiled roster.


### 8.4 Firmware (Teensy 4.x)

Each hardware target has its own `.ino` entry point in `targets/`. Install
PlatformIO from `requirements/platformio.txt`, then build Holosphere with
`pio run -e holosphere` from the repository root. The environment selects
GNU C++20, the 96-by-20 canvas, Teensy 4.0 and its 600 MHz CPU clock.
Use the shared-device upload workflow in [CONTRIBUTING.md](https://github.com/woundedlion/pov/blob/master/CONTRIBUTING.md#on-device-uploads)
for upload and capture.

Build Phantasm with `pio run -e phantasm` from the repository root. This uses
`tools/phantasm.ld`, `-Os`, and newlib-nano (`--specs=nano.specs`) through
`tools/teensy_nano.py`, matching the gated shipping image. The Phantasm image links only through PlatformIO:
`tools/phantasm.ld` includes a layout fragment generated by
`tools/teensy_hot_layout.py`. The default environment defines
`HS_PHANTASM_BOARD_REV` from `[phantasm_common] board_revision = 11`; build rev 1.2
with `pio run -e phantasm_rev12`. Rev 1.3 requires separate
firmware support.

> **Headless size/layout gate — an active CI job, optional locally.** A
> PlatformIO build (`just teensy-size`) builds
> the two budgeted shipping images plus the `holosphere_dma`, `phantasm8`, `phantasm_rev12`,
> `bench`, `bench_standalone`, `bench_master`, `profile`, and `profile_o3` compile/link profiles
> on a stock machine. It checks shipping-image size and memory-region layout
> against committed budgets while closing the device-only `#ifdef ARDUINO`
> compile/size blind spot VMicro alone leaves uncovered. CI runs the same build
> and the same budgets on every master push and pull-request update as the
> `teensy-size` job, alongside `teensy-warnings` (a cold rebuild enforcing the
> zero first-party warning policy) and `python-tests` (all tracked host-Python tooling
> suites, including budget/layout fixtures and routed PCB metadata checks). KiCad-backed
> generator tests skip in `python-tests` and run in the separate `pcb-tests` job.
> Firmware is compiled and gated in CI; running it on real hardware is manual.
> Locally it coexists with VMicro (it owns `.pio/`, never `__vm/`) and asserts
> the images *fit*, not byte-identity
> with the bench build. Install PlatformIO from `requirements/platformio.txt`:
> the recipe opens with `build_pins.py --check-tool platformio` and refuses any
> version but the pinned one.

Every environment linked by `tools/phantasm.ld` links twice
(`tools/teensy_hot_layout.py`). A probe link feeds `tools/hot_layout.py`,
which derives each effect's hot flash code from the probe's call graph and
writes the linker-script fragments `phantasm.ld` INCLUDEs. The hot fragment
orders that code so each effect's first 20 KiB of it maps at most two lines to
any set of the 2-way, 32 KiB instruction cache, filling gaps with cold code and
padding so filler sizes never move it. A separate `Knotwork.columns` check
applies the same limit to the per-pixel callees listed in `COLUMN_CALLEES`,
including those beyond the 20 KiB budget. The warm fragment follows with the
column-rate code outside every hot set, planned into the cache sets each
effect's hot code leaves free. Both addresses depend on the hot and warm code
sizes and on the linker prefix, which includes startup, `.flashmem` (including
`HS_COLD`), static initializers, and selected solid, mesh-clone and timeline
functions. Changes confined to code linked after the warm fragment, including
`init()` and `HS_FLASH_MEMBER` sections, leave both addresses intact. The
final link uses the fragments, and the hot-layout gate fails the build when an
effect exceeds two lines in a set, naming the effect and functions. The
fragments live in the build directory and are never committed; a new effect
needs no linker edits.

The Phantasm final gate also writes `.pio/build/phantasm/hot_layout/manifest.json`.
Save it with the firmware. To reconstruct one from a directory containing
`firmware.elf` and `firmware.map`, run
`python tools/layout_audit.py capture IMAGE --output baseline.json`
with the corresponding checkout and compiler (`--compiler` selects its path).
Compare two manifests with
`python tools/layout_audit.py compare baseline.json candidate.json --output drift.json`.
Add `--strict` to return failure on drift. The report covers addresses, sizes,
content hashes, gate membership, flash veneers and affected owners on both
sides of the change. Treat inferred ownership as a guide for direct controls.
Only a measured full image can establish timing.

The Schema 2 recipe in `tools/phantasm_layout.json` specifies the complete
order and padding of hot, warm and cold sections for the Phantasm link.
Each input records the SHA-256 of its normalized object, archive member and
section name joined by `|`, plus size, alignment and ranked owners. If an
input, owner, alignment, partition or cache phase changes, or a gate no
longer fits, the linker uses the reference layout for the entire image and
records the reason in `hot_layout/final/recipe.txt`. A top-level key that the
recipe's schema does not define fails the build, as does an unknown key in a
phase lock, or in `departure` or `steady` in Schema 1.

The linker orders the stubs that carry calls from flash to ITCM by a hash that
unrelated source changes alter. The recipe's `stub_order` lists the stubs of
each group, and `tools/stub_order.py` moves them into that order after the final
link; stubs it does not list fill the slots left over. Run
`python tools/stub_order.py firmware.elf` to print an image's order.
Only `env:phantasm` applies `stub_group_bytes`, `stub_order` and
`placement_sha256`; another environment that links the Phantasm sketch takes the
section order alone, and says so in its `recipe.txt`.
Malformed policies and failed memory or cache gates stop the build. Keep
new effects in reference order until an exact full image has been measured.
Check proposed exchanges against a separate clean build and compare final
manifests before updating the recipe.

For a cached build, pass the directory from `bash tools/fw_cache.sh get phantasm`
to `layout_audit.py capture`. The command verifies the clean Git tree and
the cached ELF, map and HEX hashes. Rebuild older entries missing a map hash.

**Full-image qualification**

Build a clean revision with `bash tools/fw_cache.sh build phantasm`. Use the
directory printed by `bash tools/fw_cache.sh get phantasm` for CACHE. The
following command checks paired captures without uploading firmware.

```
python tools/qualify_phantasm.py verify --image CACHE --evidence CAPTURES --output CAPTURES/qualification.json
```

CAPTURES contains two `full-sweep-PORT.log` files with corresponding
`.run.log` upload transcripts and `_image` folders. Reuse requires an
identical HEX. The JSON reports the checkout, cache build and original
measurement revisions separately. It requires two distinct boards, segment
0 at 480 RPM, complete disjoint playlist coverage, matching provenance and
captured artifacts, contiguous live frames and positive setup margins.
Every peak must be strictly below 60 ms with zero spills and no reported
DMA overruns. The report sums each board’s highest cumulative overrun count.

For changed firmware, validate the two sweep halves and their private
cache copies before requesting device time.
Live paired sweeps and layout finalist captures require the headless uploader
(`python tools/setup_teensy_uploader.py`) for device and firmware receipts.

```
python tools/qualify_phantasm.py run --image CACHE --evidence NEW_DIR --output NEW_DIR/qualification.json --ports COM3 COM4 --dry-run
```

Dry run stops before device locking or upload. With both devices available,
remove `--dry-run` to flash and capture the full shipping image in parallel
under the normal device locks. A live `run` also writes `NEW_DIR/report.json`
for Daydream’s Profiler. Choose a new evidence directory for each attempt.
The runner checks the staged HEX, ELF and map digests before upload.
It leaves the candidate on the boards. Restore the approved firmware through
the normal uploader after experimental runs. A timing failure returns 1 with
per-effect measurements. Invalid or incomplete evidence returns 2.

**Offline flash layout replay, search and regression checks**

`just optimize-layout` runs or resumes the seven-stage checkpointed workflow
(`tools/layout_pipeline.py`) keyed to the current Git tree under
`build/layout_opt/`, loading the measured Teensy 4.0 I-cache model
(`tools/phantasm_icache_model.json`) without modifying `tools/phantasm_layout.json`.

Stage results are also cached in `build/layout_opt/cache/` under a digest of
each stage's inputs and the tool sources it runs, so a new commit reuses
everything its inputs leave unchanged. Unicorn traces are keyed by the shipping
ELF, HEX, manifest, effect, slot, frames, tracer and tracer code. Render hashes depend
on the HEX and the probe code. A live run compares a validated trace again when
the probe code has changed or when only `--device-observations` validated it. A supplied
file with counts or render hashes for a traced frame is always compared, and one with
timings alone keeps the validation. A complete `--profile` sweep of the same HEX on the
configured ports supplies the baseline. Otherwise a sweep cached within
`--capture-max-age-days` is reused. `--rebuild baseline` captures a new sweep instead of either.
Search depends on the reference state, traces,
model and search options. Relinks depend on the base image and recipe. A relink
whose PlatformIO build fails is reported and runs again on the next resume.
A Stage 6 selection capture is reused when the finalist HEX, workload,
baseline controls and board match and the capture is younger
than `--capture-max-age-days` (7 by default; 0 disables reuse). Stage 7
acceptance always captures fresh. A resumed checkpoint reruns any stage whose
inputs changed, and a checkpoint from another tree is archived beside the new
one. `--rebuild <kind>` (`traces`, `render_hashes`, `trg`, `search`, `relink`,
`baseline`, `captures`) recomputes and replaces one kind of cached result;
`--no-cache` recomputes all of them. Recomputing traces or render hashes also
restarts adaptive coverage.

```
just optimize-layout --status
just optimize-layout --dry-run
just optimize-layout --profile docs/profiles/phantasm-full-image-2026-12-18.csv
just optimize-layout --ports COM3 COM4
just optimize-layout --rebuild search
just optimize-layout --solver local
```

Stage 4 defaults to `--solver cpsat`. To enable CP-SAT, run
`python -m pip install --require-hashes -r requirements/ortools.txt` in the
optimizer's Python environment. Without OR-Tools the optimizer logs a warning
and polishes the aligned seed with the standard library.
Both paths pack Schema 2 layouts on a 16 KiB cache ring and replay the
ordered windows against the measured incumbent. If the default search cannot
produce a global candidate for replay, it spends the remaining search budget
on Schema 1 interval exchanges. Use `--solver local` to start with those
exchanges. Both search commands accept
`--max-added-padding-bytes`, `--cpsat-time-limit-s` and
`--max-episodes-per-window`. See `--help` for their defaults. The solver limit
covers CP-SAT and its neighborhood searches. With an overall search limit,
the solver gets at most half the remaining time to leave room for packing and
exact replay. `--solver local` uses none of the three options. The `seed`,
`lahc`, `population` and `population-exact` variants run without CP-SAT and
ignore the solver limit.

The default `--search-variant legacy` keeps the existing Schema 2 sequence.
Use `--search-variant population` for independent starts with replay feedback
or `population-global` to include the global CP-SAT pass. Supply compatible
prior layouts with repeated `--elite-recipe` options. Keep these out of blind
comparisons. Each run writes proposals and exact replay outcomes to
`candidates.jsonl` or the chosen `--candidate-log`. The trial record includes
per-workload excess refills and estimated peak opportunity for the finalists.
Its margin sweep compares the same pool at 25, 50, 100 and 150 µs.
`--minimum-margin-us` filters layouts across required cache assumptions.
`flash_layout.py search` falls back to `minimum_margin_us` in its input.
Validated calibration can increase this margin.
`incumbent_status` in `search_report.json` says whether the incumbent recipe
was applied or why it no longer fits the build.

**Learning from focused hardware runs**

For a Schema 1 departure recipe, use `flash_layout.py search --isolate-effect`
to try equal-size permutations within a single effect's private hot code.
The input needs the probe, incumbent recipe, measured manifest, model and
ordered traces for the entire playlist. Use the same control sweep and input
for each round. Start without `--feedback-private` when no trials exist.
The search uses one seed and `max_candidates`. It rejects the solver options,
the objective, the time and step budgets, `policy_version` and
`coverage_revision` of the global search.

```sh
python tools/flash_layout.py search --input problem.json --output-dir round2 \
  --isolate-effect ForkFest --max-candidates 64 --hill-steps 2 --workers 3 \
  --baseline-sweep control --baseline-hex "$CONTROL_HEX" \
  --feedback-private trials/first trials/second
```

Give each trial its own directory with the exact `recipe.json`, `profile.log`,
`profile.run.log` and `profile_image/` from a focused board run. Include
regressions and all repeats in subsequent rounds. The search validates the
receipts and linked addresses, groups identical executed placements and
learns the difference between measured and replayed gains at the original
peak frames. Repeats contribute their worst gain. A changed section retains
credit only at a measured address. Unseen addresses start at zero correction.

The first batch samples independent orders. Additional rounds try moves around
the best safe target gain within the same new-candidate budget. The default is
two additional rounds with feedback and zero without. Replay of supplied
measurements is separate from this budget. The shortlist ranks corrected gain
plus `--exploration` times an uncertainty estimate (default 0.25). Use zero for
greedy ranking. The option needs `--feedback-private`, because without
measurements the uncertainty is zero. Treat uncertainty as an address novelty score.
The bonus cannot promote a hill center or bypass replay and margin checks.

Inspect `search_report.json` for the per-round gains and recipe filenames.
With two or more distinct measurements, `feedback.validation` reports timing
error with each placement held out. It also hides both alternatives in each
pair and compares the expected gain from one measurement chosen by replay,
the corrected mean or uniform random choice. Rejected trials earn zero and
ties split the reward. With only two trials the pair comparison has no
remaining training examples. These comparisons cover the supplied pool.

Measure shortlisted layouts before supplying them as new
feedback. Use `--measured-private` with the control and all focused trials to
combine measured winners. This mode runs no search, so it also rejects
`--workers`, `--seeds` and `--max-candidates`, and `seeds`, `shortlist_size` and
`budgets` in the input. Qualify the combined HEX with a full sweep.

See the [layout campaign guide](https://github.com/woundedlion/pov/blob/master/docs/layout_campaign.md)
for how to use `just layout-campaign` to learn from full and focused hardware runs.

**Coverage and benchmarking**

Use `--adaptive-coverage` in the pipeline to request untraced peak contenders,
neighbors and protected predecessor frames. By default it allows four rounds
of eight additional frames per workload. `--coverage-rounds`,
`--coverage-frames` and `--coverage-error-us` require adaptive coverage. Inspect `coverage.json` for rejected
or pending frames. A capped run requires direct measurement. Empty warmups
cannot certify a protected transition.

Run paired experiments on a frozen search input with
`python tools/layout_benchmark.py --input problem.json --output-dir experiment`.
Use a new output directory and install `psutil` to measure aggregate memory.
The campaign sets the seeds, shortlist size and time limit itself. An input
with another `seeds`, `shortlist_size` or `budgets.time_limit_s` is refused, and so
is an `HS_LAYOUT_NATIVE` library that does not load.
`--variants` accepts every search variant, and the exact population variants
run only when named.
For an independent ranking audit, run `tools/layout_rank_audit.py plan`
with a manifest and fresh journal paths before search. Run `lock` and `score`
afterward. The manifest must specify the same objective and nonempty
`coverage_revision` as the search input. It may list the allowed `seeds` and
takes no other key.

The optional `--indexed-replay` caches ordered accesses during compact
search. To try native replay on Windows, build the offline library with
`python tools/layout_native.py --build build/layout_native.dll` in a C++
developer shell and set `HS_LAYOUT_NATIVE` to its absolute path.
Use `tools/layout_index_bench.py` to compare certified moves with Python.
Use `tools/layout_calibration.py prepare` to freeze the device schedule,
then `fit` to validate held-out paired captures. Only a passing model can
enable calibrated costs. Device selection and fresh acceptance still apply.

Search ranks by summed log headroom by default. Use `--objective max_min`
to prioritize the smallest headroom. The fixed control persists in
`baseline_ledger.json` beside the default per-tree directories, or inside
an explicit state directory. Reuse that directory across promotions.
If a playlist change triggers a fixed baseline context error, remove the
listed workload IDs from the ledger's `fixed_baseline` object. The next live
run records new baselines for those workloads and keeps the others.
Regenerate traces and measurements when the shipping HEX changes, including
after changing the linker stub group size.

When `--traces` is omitted and `unicorn` is installed
(`python -m pip install --require-hashes -r requirements/unicorn.txt`), Stage 3 traces every
effect in the Phantasm playlist (checkpointing after each effect) using
`UnicornPhantasmTracer` on the shipping `firmware.elf`, targeting each effect's
measured peak frames from `--profile` or, on a live run, the baseline sweep.
`--trace-frames` applies only to effects without measured peaks. With
`--device-observations`, a live run takes timings and predecessors from the
baseline sweep, but not the frames to trace.
`--effects` traces and optimizes only the named effects. The default policy also
protects the effects without a trace, which it compares with the full control
sweeps before a recommendation.
`--traces` replaces this tracing and rejects `--effects`, `--trace-frames` and a
CSV `--profile`. Without adaptive coverage it also rejects `--device-observations`,
`--rebuild traces` and `--rebuild render_hashes`. `--device-observations` rejects
`--rebuild render_hashes`.

For individual offline stages, `tools/flash_layout.py` drives candidate
exploration and qualification comparisons directly without modifying
`tools/phantasm_layout.json`. Every command rejects unknown input keys and keys
of another mode. Experiment cost, trace index and capture context keys are
accepted and ignored. `stub_group_bytes` may differ from the incumbent recipe
only in a private search.

```
python tools/flash_layout.py search --input problem.json --output-dir trial_out
python tools/flash_layout.py compare --input compare.json --output regression.json --strict
python tools/flash_layout.py recommend --input challenge.json --output decision.json --strict
```

`trace` records ordered per-frame byte runs from shipping ELF instruction bytes
through `tools/armv7m_emulator.py`, Unicorn in `tools/armv7m_trace.py`, or
on-board DebugMonitor single-stepping. It checks control-flow counts and render
digests against device observations. An
observation's `source` is `teensy40_hardware` (the default) or a simulator name, which
never validates a trace; any other name, or an unknown observation key,
is an error. A
trace that lost samples or was truncated never validates. `trace` prints the
reasons a trace did not validate to stderr and still writes it, unless
`strict_validation` is set. The default built-in emulator covers an integer Thumb-2 subset and stops on any
other instruction; tracing whole effects needs `"mode": "unicorn"`. Unicorn
collects FLASH block counts and render digests. Branch and instruction count checks in that mode require separate
`recorded_branch_counts` and `recorded_frame_step_counts` inputs, respectively.
In `validate` and `debug_monitor` modes, supply the recorded input for each
hardware check at workload or frame level. Branch and instruction counts use
the same keys as Unicorn. Block counts require `recorded_block_counts` and
render digests require `recorded_render_hashes`.
`replay` and `search` run incremental 512-set,
two-way cache replay and unrestricted Belady floors (`tools/layout_records.py`,
`tools/layout_model.py`, `tools/layout_search.py`), scoring each
workload by its peak predicted live time. `schedule`,
`select`, `compare` and `recommend` (`tools/layout_qualify.py`)
plan alternating AB/BA board runs, screen finalist shortlists on affected
workloads, enforce three-control interval allowances (`reference`,
`last_qualified`, `fixed_baseline`) and verify fresh acceptance captures
distinct from tuning logs. `falsify` compares ranking strategies on held-out
cases (`tools/layout_falsify.py`). Without an explicit ranking, each strategy
ranks layouts by `strategy_scores`, lowest first. Each case must set
`held_out`. The verdict is
`inconclusive` when no case is held out, when a strategy did not rank every case
or when the strategies picked different unmeasured layouts.

Trace validation and the `replay` and `search` workloads accept an inline
trace object or a path to a `.json` or `.json.gz` file in the `trace` field.
For modeled workloads, supply `anchor_us` on each frame or `anchor_peak_us`
on the workload as a fallback.

For `recommend`, `evidence_dir` supplies the segment 0 sweep. List both sweep
logs in `regression.candidate_logs`, with `reference` and `last_qualified`
captures of the `challenge.baseline_hex_sha256` image from the same boards.
`fixed_baseline` captures may come from an older image. A control that reuses a
candidate capture blocks the recommendation. For each nonzero
segment in `challenge.required_segments`, supply fresh capture logs covering
the whole roster in the top-level `segment_logs` map, e.g.
`"segment_logs": {"1": ["segment1.log"]}`. Logs of any other segment are an
error. `select` and `recommend` also accept
`minimum_margin_us`, `eligible_boards` (board serials) and `calibration_digests`
(SHA-256 digests of captures already spent on calibration). Every candidate
capture must pass them, including `regression.candidate_logs` outside the sweep.
`select` accepts the measured `repeatability_us`. It also judges a finalist on
each supplied workload that the finalist does not list, and records every
supplied capture in `ledger_out`, including those it did not reach.

The `bench` environment runs the stationary colour diagnostic. `just bench` builds
and uploads it under the per-board device lock; set `HS_TEENSY_PORT=COMn` to
select a board when several are attached. It is a diagnostic image without a
shipping resource budget.

For a board tested without a master, use `bash tools/upload_one.sh bench_standalone`.
This runs the same colour cycle from local timing, retains the hardware segment
ID and LED mapping, and disables the sync transmitter. Flash `bench` again to
restore synchronized operation.

Use `bash tools/upload_one.sh bench_master` to force ID 0 and transmit sync as
the master, regardless of the ID straps. Only one board on the sync bus should
run as master. To select an arbitrary ID in solo mode, set
`PLATFORMIO_BUILD_FLAGS='-D HS_BENCH_SEGMENT_ID=2'` when running
`bash tools/upload_one.sh bench_standalone`; IDs 0–3 are valid for the four-board
rig, and `-1` uses the hardware straps.

`tools/fw_cache.sh` keeps each image built from a committed checkout, keyed by
the tree hash, the PlatformIO environment, the build-flag, source-filter
and extra-script variables, and the installed PlatformIO toolchain.
All worktrees share `<git-common-dir>/fw-cache`. Set `HS_FW_CACHE_DIR` to
move the cache or `HS_FW_CACHE=0` to disable reuse. A checkout with
uncommitted or untracked changes is rebuilt every time and never cached.
`bash tools/fw_cache.sh build phantasm` replaces `pio run -e phantasm`: it
builds and stores the image, or reuses the one any worktree built from the same
tree and prints the tail of its stored build log. On reuse, the printed cache
entry holds the image and `.pio/build` retains its previous contents.
`tools/upload_one.sh` and
`tools/profile_one.sh` flash from the same cache. `profile_one.sh --build-only`
builds and archives the full `phantasm` image without a board. `--dry-run`
prints the selected playlist index, segment and slot count. The capture sends
the selection over USB at boot. Captures of the same firmware revision use
the same image for different show slots and durations. `HS_PIO_JOBS` sets
`pio run -j`.

Run `python tools/setup_teensy_uploader.py` to install the pinned headless uploader;
`HS_UPLOAD_BACKEND=auto|headless|vendor` selects the backend and `HS_TYCMD` selects
its headless executable. Auto uses the installed headless uploader or falls back
to the vendor loader.

The historical standalone harness records frame wall time from `micros()` and root cycles
from paired DWT samples taken in the same order at both frame boundaries.
The non-inlined clock sampler resides in ITCM and restores its incoming
interrupt mask after both reads.
Counter registration and nesting setup occur before the samples; aggregation
occurs afterward. The wall clock remains independent of the cycle total, and
`tools/parse_profile.py` retains its 5 ppm cycle/wall validation threshold.

When `ccache` is on `PATH`, `tools/pio_ccache.py` runs every firmware compile
through it, so a new worktree or flag-set directory reuses the objects any
checkout compiled from the same sources and flags. Cross-checkout hits need
ccache's `base_dir` set to a directory that contains the worktrees.
`CCACHE_DISABLE=1` bypasses the cache for one build.

Target-specific constants live with their target rather than in a global header: `targets/Holosphere/Holosphere.ino` defines its own `NUM_PIXELS` and `RPM`, and the Phantasm-class targets share `targets/Phantasm/phantasm_target.h` (`TOTAL_PIXELS`, `RPM`). LED pin assignments are in `core/platform/led.h`.

### 8.5 Documentation

```bash
just docs-check   # validate tracked Markdown, image references and build pins
just docs         # docs-check, then build the Doxygen reference into build/docs/html/
```

The design specs are indexed in
[`docs/specs/README.md`](https://github.com/woundedlion/pov/blob/master/docs/specs/README.md);
they are outside the API reference.

`just docs-check` runs [`tools/docs_check.py`](https://github.com/woundedlion/pov/blob/master/tools/docs_check.py); `just python-test` runs its unit tests. CI and `tools/commit_checks.sh <base>..<tip>` also validate fences, links, repository paths, maps and source-derived counts without rewriting documentation. Run `just docs-sync` explicitly to refresh generated maps and counts; prose still needs review. `just docs` needs `doxygen` on `PATH` at the version `tools/build_pins.py` pins — it runs `build_pins.py --check-tool doxygen` before running doxygen and refuses any other, because warning text and generated markup move between releases; it fetches the pinned doxygen-awesome theme into `.doxygen-awesome/` and synthesizes `Doxyfile.local` from `Doxyfile` plus [`docs/doxygen-theme.cfg`](https://github.com/woundedlion/pov/blob/master/docs/doxygen-theme.cfg) — the same combination `.github/workflows/docs.yml` publishes to <https://woundedlion.github.io/pov/>.

### 8.6 Continuous Integration

Local checks validate source changes; CI validates the exact engine and simulator pair before deployment:

- **Local pre-commit hooks** — both repositories reject staged whitespace errors. Holosphere checks only the staged content of staged files: clang-format over first-party C++, ruff/eslint/shellcheck over sources, and the license-header, include-path and UTF-8 encoding checks; the whole-tree documentation and build-pin checks run over a commit range with `tools/commit_checks.sh <base>..<tip>`. Daydream runs ESLint over staged JavaScript and validates the Pages manifest graph. A required tool missing for an applicable change fails the commit. Holosphere's pre-push local CI (`tools/local_ci.sh`) uses a clean worktree of the pushed commit. It checks the wasm32 operator catalog first with Emscripten, then runs lint, provenance, documentation coverage, Node and browser-helper tests. Matching input changes trigger the Python and PCB (KiCad) suites, focused native tests (`windows-smoke`), the physical-display test and the Phantasm size check. Run named manual jobs, including the full Windows suite (`windows-tests`), optimized tests, WASM and firmware warnings, with `bash tools/local_ci.sh --commit <sha> -- <job>...`. Daydream's pre-push gate checks source; its runtime unit and browser suites run against the selected engine bundle in CI.

- **Presubmit CI** (`.github/workflows/ci.yml`, Holosphere repo) — on master pushes and pull-request updates (a push to a branch with no open PR triggers nothing), runs the native suite on Linux (clang-22, with its exact apt package pinned in `tools/build_pins.py`) and builds the WASM module. The full Windows suite uses emsdk Clang and exercises the `lld-link` / rc.exe toolchain branch from a plain shell. Run it as the manual `windows-tests` job in [`tools/local_ci.sh`](https://github.com/woundedlion/pov/blob/master/tools/local_ci.sh). Pre-push runs the focused `windows-smoke` subset when native inputs change. The `wasm` job **smoke-tests the WASM at runtime** ([`scripts/wasm_smoke.mjs`](https://github.com/woundedlion/pov/blob/master/scripts/wasm_smoke.mjs)) and **verifies the install provenance set** consumed by Daydream, publishing a commit-addressed engine bundle. The `ci-green` gate permits the advisory render-hash report to fail. Daydream requires this entire engine workflow to succeed before testing the bundle with its own source revision and deploying the pair. Native coverage is retained as HTML/LCOV with a loose overall line floor and per-directory floors, set in the CI coverage job, so catastrophic loss fails without pinning normal refactors to an exact implementation; the token floors on `core/containers`, `core/memory`, `core/pattern`, `core/spatial`, `core/platform`, `hardware`, `targets`, `effects` and `workbench` are presence checks rather than regression floors. ASan + UBSan and the optimized `ieee` job run every registered CTest except the generated-table pins, which run in the coverage job. The `ieee` job exercises the full 288×144 tier. The `fastmath` job also skips the suites listed in `tools/ci/optimized.sh`. The `ndebug-death` job runs only the death shards and census. TSan runs the `canvas` and `pov_segmented` modules directly. Both pull requests and master pushes also run the shipping `fastmath-smoke` job. The lint checks cover whitespace, UTF-8 mojibake, line endings, include paths, Python, JavaScript, shell, the GitHub workflows, the `justfile`, and the profiling roster with defect-oriented rules.
- **Automatic paired deploy** (`.github/workflows/deploy.yml`, **daydream repo**) — pushes to either repository can produce a new Pages deployment without a runtime-file commit. Daydream's master-push, manual, and scheduled reconciliation select exact Daydream and Holosphere master commits, wait for the engine's complete CI to pass, and verify its `holosphere-engine-<sha>` bundle. The bundle is installed into the CI workspace; its source pin and checksums describe the deployed engine independently of the runtime files in the Daydream source commit. The JavaScript unit suite and every browser probe must pass against that same pair before Pages publishes. A final branch-head check rejects superseded pairs. The source-file manifest and verified engine manifest determine the served files. `POV_TOKEN` remains optional for engine-repository reads while the repository is public.
- **Engine-ready notification** (`.github/workflows/notify-daydream.yml`, Holosphere repo) — a successful master engine CI run sends Daydream a `holosphere-engine-ready` repository event. The Holosphere secret `DAYDREAM_DISPATCH_TOKEN` is expected to contain a token allowed to dispatch events to `woundedlion/daydream`. A missing token or failed dispatch fails the notify run and needs fixing; Daydream's scheduled reconciliation remains the fallback for successful engine revisions that have not already been attempted. To retry an attempted pair without `DAYDREAM_DISPATCH_TOKEN`, run Daydream's **Deploy to GitHub Pages** manually (`workflow_dispatch`) or use **Re-run failed jobs** on its failed deploy run. Notifications only request reconciliation; Daydream independently resolves and verifies the current source pair. The Daydream revision in `tools/build_pins.py` supplies documentation snapshots and does not select the deployed consumer.

Verified engine bundles are retained for 90 days. If the bundle for the selected Holosphere commit expires while that commit is still master’s head, dispatch a fresh CI run with `gh workflow run ci.yml --repo woundedlion/pov --ref master` to recreate it. If master has advanced, select the current verified engine SHA and dispatch a fresh run there. GitHub permits workflow reruns only within 30 days of the original run. After recreating the bundle for an already attempted pair, run Daydream's **Deploy to GitHub Pages** manually (`workflow_dispatch`) or use **Re-run failed jobs** on its failed deploy run. A full rerun of a scheduled deploy resolves as `schedule` again and skips an already attempted pair. The retry requires the full pair gate before deployment.

The simulator's JavaScript lives in the daydream repo and carries its own suite there: `tests/**/*.test.{js,mjs}` (and `*.spec.*`), run by `npm test` through [scripts/run-tests.mjs](https://github.com/woundedlion/daydream/blob/master/scripts/run-tests.mjs), covering the driver and clock, the sidebar and GUI, the segment workers and layout, param marshaling, color/palette math, and the geometry tools' math modules. Its anti-vacuity checks reject an empty glob, unreachable test files, shadow dependency installs, and unexplained first-party modules without pinning file, case, or assertion totals. On every pull request, [Daydream CI](https://github.com/woundedlion/daydream/blob/master/.github/workflows/ci.yml) runs the reusable static/unit suite and every real-browser probe, then reports one required `CI green` status. The deploy workflow calls the same suites before publishing.

---

## 9. Repository Map

Run `just docs-sync` to refresh repository maps and source-derived counts; existing descriptions and other prose are preserved, while new paths need an author-written description. Review generated changes with `git diff`. `just docs-check` validates fences, links, anchors, paths, and maps without editing; `just docs` also validates before publishing the API reference. Sibling checks use the pinned Daydream revision and fail when it is unavailable. These documentation commands are separate from CMake and PlatformIO builds.

The simulator's `daydream/src/shared/` directory holds browser utilities shared by the simulator and design tools, including banners, clipboard, parameter labels and pointer handling. These modules have no dependency on a design-tool page.

### 9.1 Holosphere (engine + firmware)

The generated engine map omits `.gitattributes` and `.gitignore`; these tracked
files define line-ending policy and working-artifact exclusions. It lists only
selected `tests/` files, which the exhaustive check exempts.

<!-- docs-check: tree exhaustive -->
```
├── core/                       Rendering engine
│   ├── platform/               Target abstraction and build-time configuration
│   │   ├── platform.h              HS_CHECK trap + Arduino vs. WASM vs. Desktop abstraction layer
│   │   ├── attributes.h            Placement and optimization attribute macros
│   │   ├── diagnostics.h           hs::log / hs::flush_log sink + HS_OS_CYCLES cycle read
│   │   ├── profiling.h             Cycle counters + HS_PROFILE / scan-metric macros
│   │   ├── cycle_counting.h        Cycle counters and scopes (DWT CYCCNT on Teensy; 0 elsewhere)
│   │   ├── test_watchdog.h         Decimal integer and buffer watchdog parsing for native tests
│   │   ├── inplace_function.h      Fixed-capacity in-place callable storage behind Fn
│   │   ├── hash_constants.h        FNV-1a constants and string hashes
│   │   ├── effect_identity.h       Effect machine IDs, display names and RNG keys
│   │   ├── rng.h                   Deterministic random number generation
│   │   ├── arduino_mocks.h         Host-side FastLED / Arduino mock surface
│   │   ├── build_features.h        Canvas size, build-time feature and instrumentation switches
│   │   ├── constants.h             MAX_W, MAX_H canvas bounds
│   │   └── led.h                   LED pin constants + color-correction RAII guards (driver in hardware/pov_single.h)
│   ├── control/                An effect's control surface (registry, params +
│   │                            apply_if_changed, ParamHost/PresetHost, presets,
│   │                            choreography, transition)
│   ├── pattern/                Typed scalar sources, pure preparation and sphere fields
│   ├── containers/             Reusable fixed-capacity containers
│   │   ├── static_circular_buffer.h Fixed-capacity non-allocating circular buffer
│   │   └── triangular_bitset.h     Upper-triangular unordered-pair bitset
│   ├── engine/                 Machinery: callables, rosters, effect support
│   │   ├── engine.h                Engine API umbrella for handwritten effects; composed wrappers include composed_effect.h
│   │   ├── effects_legacy.h        Pre-engine effects (TheMatrix, Spiral, etc.)
│   │   ├── concepts.h              FunctionRef/StoredFunctionRef borrows, Fn-based aliases, Tweenable, DissolveMask
│   │   └── static_storage.cpp      Framebuffer/timeline statics and fail-fast handlers
│   ├── memory.h / memory.cpp       Arena and container umbrella, storage and reset definitions
│   ├── memory/                    Arena, vector, span, scratch, persistence, and generation sections
│   ├── math/                   Vector/quaternion math and scalar curves
│   │   ├── 3dmath.h                   Umbrella for 3D math primitives and kernels
│   │   ├── math_constants.h           Scalar mathematical constants and geometric tolerances
│   │   ├── scalar_kernels.h           Scalar curves and interpolation kernels
│   │   ├── scalar_noise.h             Scalar hash and value noise
│   │   ├── vector.h                   Cartesian and spherical vectors with Snorm3 direction packing
│   │   ├── fast_math.h                Scalar exp, trig and root approximations, and Cartesian-to-spherical conversion
│   │   ├── quaternion_complex.h       Quaternion and complex number types
│   │   ├── rotation_math.h            Vector and quaternion arithmetic and rotation construction
│   │   ├── rotation_interpolation.h   Spherical interpolation of directions and rotations
│   │   ├── 4dmath.h                Vec4 / Mat4 four-dimensional primitives + coordinate-plane rotation
│   │   ├── rotate.h                Angle wrapping helpers and canvas-pixel → sphere Projection
│   │   ├── geometry.h              Umbrella for periodic math, pixel mapping, and spherical helpers
│   │   ├── periodic.h              Scalar wrapping and circular distances
│   │   ├── display_geometry.h      Display latitude profiles and pole-row mappings
│   │   ├── pixel_mapping.h         PhiLUT/TrigLUT, pixel ↔ vector mapping, pole_wrap
│   │   ├── spherical.h             Sphere generators, axes, Basis, parallel transport, arcs, and sectors
│   │   ├── cube_projection.h       Raw and equiangular cube-face coordinates, cell grids, and D4 folding
│   │   ├── spherical_field.h       Latitude-ring field layout + bilinear sphere sampling
│   │   ├── ripple.h                Shared spherical wavelet, ordered group, and radial-transfer kernels
│   │   ├── spherical_harmonics.h   Real spherical harmonics in Cartesian form on the unit sphere
│   │   ├── tangent_field.h       Polynomial tangent fields and conformal generators on the unit sphere
│   │   ├── tangent_field_constants.h  Generated peak-speed scales and covariant derivative bounds
│   │   ├── noise_basis.h           Octave noise formula selection
│   │   ├── noise_field.h           Shared scalar/vector noise-field sampling kernels
│   │   ├── projections.h           Bonne / Peirce quincuncial / Airocean / folded sinusoidal / equirectangular sphere → plane kernels (Airocean and Peirce coefficients PROJ-derived, MIT)
│   │   ├── polyhedral_atlas.h      Central projection onto a convex solid's faces, laid out as separate tiles
│   │   ├── stereographic.h         Stereographic / gnomonic forward and inverse projection kernels
│   │   ├── mobius.h                Fractional-linear complex transforms and sphere mappings
│   │   ├── projection_patterns.h   Pole attenuation and bounded pattern coordinates
│   │   ├── dodecahedral_group_tables.h  Generated dodecahedral matrices and mirror transitions
│   │   ├── lenses.h                Glitch fold, twist, kaleidoscope, reflection-group folds and table-driven dodecahedral fold
│   │   ├── reflection_group.h       Finite reflection-group closure and canonical chamber mirror normals
│   │   ├── easing.h                Easing functions (cubic, sine, elastic, expo, etc.)
│   │   ├── interpolate.h           Per-domain interpolators: scalar, positive scale, periodic angle, unit vector
│   │   └── waves.h                 sin_wave / tri_wave / square_wave generators
│   ├── mesh/                   Polyhedral meshes and their operators
│   │   ├── mesh.h                  PolyMesh, HalfEdgeMesh, MeshOps (compile, clone, etc.)
│   │   ├── mesh_state.h            Arena-backed MeshState, the flat mesh format the renderer reads
│   │   ├── conway.h                Conway operators (dual, kis, ambo, truncate, etc.)
│   │   ├── conway_graph.h          Constexpr solid-to-solid operator edge graph + walk helpers
│   │   ├── recipe_types.h          Op / OpStep / Recipe: the authored op-chain model
│   │   ├── recipe.h                Recipe lowering to primitive Conway steps + replay
│   │   ├── hankin.h                Hankin pattern compilation and update system
│   │   ├── base_mesh.h             Base mesh identities, bounds, and authoring labels
│   │   ├── solid_generators.h      Solid tables/builder/generators umbrella, shared constants, and finalize_solid
│   │   ├── solid_tables.h          Static mesh tables and their consistency checks
│   │   ├── solid_support.h         Truncation/snub constants, finalize_solid and static-table materialization
│   │   ├── solid_builder.h         Fluent Conway and Hankin mesh builder
│   │   ├── procedural_solids.h     Named procedural solid generators
│   │   ├── solids.h                Solid registries, authored Recipes, and the name/index lookups
│   │   ├── relax_bake.h             Relax payload and source identity checks
│   │   ├── relax_bakes_generated.h Baked relaxed-mesh vertices (from tools/relax_bakes.py)
│   │   └── relax_bake_specs.h      Authored relax-bake names and iteration budgets
│   ├── spatial/                Spatial indexing and spherical graph structures
│   │   ├── kd_tree.h               KDTree k-nearest-neighbor search, also over moved points
│   │   ├── excitable_field.h    Diffusion and excitable wave propagation on the spherical lattice
│   │   └── reaction_graph.h / reaction_graph.cpp  Precomputed Fibonacci-lattice K-NN graph: ordered neighbor runs, node_positions, test oracle and the 48 KiB CubemapLUT
│   ├── color/                  Color math and palettes
│   │   ├── color.h                 Color and palette umbrella
│   │   ├── pixel.h                 Linear pixels, alpha, and integer sRGB conversion
│   │   ├── color_space.h           Perceptual color spaces and gamut mapping
│   │   ├── palette.h               Palette interface and source traits
│   │   ├── palette_recipe.h        Palette authoring recipes and diagnostics
│   │   ├── palette_sources.h       Gradient and procedural palette implementations
│   │   ├── baked_palette.h         Arena-backed LUTs and palette crossfades
│   │   ├── authored_palette.h      Shared authored palette source baking and cache
│   │   ├── palette_selection.h     Serialized authored palette source controls
│   │   ├── palette_wipe.h          Snapshot transitions and rebake windows
│   │   ├── composition.h           Palette modifiers + StaticPalette composition
│   │   ├── layer_composite.h       LayerComposite: front-to-back "over" accumulator for layered coverage
│   │   ├── color_luts.h            Precomputed sRGB ↔ linear LUTs
│   │   ├── srgb_decode.h           Split-region linear16 → sRGB8 encode from DTCM tables
│   │   ├── srgb_decode_lut.h       Generated split-decode tables behind srgb_decode.h
│   │   ├── gamut_lut.h             Generated sRGB gamut-boundary chroma table for OKLab clipping
│   │   ├── generative_palette.h    GenerativePalette + PaletteRecipe compilation
│   │   ├── hue_rotation_lut.h      Palette-coordinate by hue-rotation acceleration
│   │   ├── hue_rotation_row.h      Eager and lazy hue-rotation rows over a bound color
│   │   ├── palette_lab_lut.h       RGB-first palette bases cached in OKLab and baked RGB hue tables
│   │   ├── modulation_types.h      Passive source recipes and mechanic controls
│   │   ├── modulation.h            Generic scalar-field palette composition and color mechanics
│   │   ├── palette_cycler.h        PaletteCycler: dwell-and-fade display LUT over a palette sequence
│   │   └── palettes.h              Named ProceduralPalette instances + shared MeshPaletteBank
│   ├── render/                 Canvas, rasterizers, and the filter pipeline
│   │   ├── canvas.h                Effect base class (framebuffer half) + Canvas RAII write-buffer guard
│   │   ├── clip.h                  ClipRegion segment clip rectangle + cylindrical render band
│   │   ├── pullback.h              Typed inverse-render pipeline: umbrella over pullback/'s eleven stage headers
│   │   ├── pullback/               Per-stage pullback headers (contract, fields, surface,
│   │   │                            lens, projection, warp, source, material, color,
│   │   │                            stage, ray), the chain interpreter
│   │   │                            (interpreter) with its catalog export
│   │   │                            (catalog_export), the shared runtime seeds
│   │   │                            (runtime_seeds), named per-instance resources (composed_resources),
│   │   │                            plus the composed-effect base
│   │   │                            (composed_effect)
│   │   │   ├── authored_lens.h         Keyed glitch and kaleidoscope controls
│   │   │   ├── tangent_surface.h       Polynomial tangent-field and configurable noise displacements
│   │   │   ├── sphere_tiling.h          Arena-built projected solid faces, edges and their cubemap indices
│   │   │   ├── sphere_tiling_edges.h    Shared spherical edge query and coverage
│   │   │   ├── sphere_tiling_derived.h  Tiling edges whose arc records are derived per sample
│   │   │   ├── spherical_tiling_source.h  ShaderChain tiling parameter schema and edge-sample blending
│   │   │   ├── composed_providers.h    Composed-effect provider bindings
│   │   │   ├── composed_parameters.h   Composed-effect parameter interpolation and validation, runtime storage mixins and Spec kind enums
│   │   │   ├── composed_planar.h       Composed planar source selection and morphing
│   │   │   ├── composed_policies.h     Composed-effect stage policies
│   │   │   ├── composed_tiling.h       Compiled Tiling edge source and its runtime edge store
│   │   │   ├── composed_compact_tiling.h Compiled compact Tiling source admitting every registry solid
│   │   │   ├── composed_spec_policies.h Composed-effect Spec runtime policies: temporal sampling, palette caches, projection motion
│   │   │   ├── composed_descriptors.h  Composed-effect static descriptors
│   │   │   ├── composed_runtime.h      Composed-effect runtime
│   │   │   ├── composed_traits.h       Composed-effect policy constants, derived types and spec rules
│   │   │   ├── composed_registration.h Composed-effect slider, folder and modulation-control registration
│   │   │   ├── composed_admission.h    Composed-effect GUI write and modulation-document admission
│   │   │   ├── composed_palette.h      Composed-effect palette cycle, mapping weights and per-frame palette resolution
│   │   │   ├── composed_clocks.h       Composed-effect resource clocks, ripples, noise and chamber noise caches
│   │   │   ├── composed_interval.h     Retained endpoints and column-time sampling
│   │   │   ├── modulation.h            Pattern state ownership and prepared sphere binding
│   │   │   ├── modulation_temporal.h   Endpoint retention, identity and completed straight-alpha blending
│   │   │   ├── modulation_stack.h      Column binding and shared sampling of ordered color layers
│   │   │   ├── phase_stack.h           Shared phase sampling for ordered color layers
│   │   │   ├── chamber_noise_cache.h   Retained direct-noise samples over a gnomonic chart of a lens chamber
│   │   │   ├── runtime_snapshot.h      Chain runtime snapshot contracts
│   │   │   ├── authored_sample.h       Runtime signal weighting and projection coverage
│   │   │   ├── authored_source.h       Source policies with authored topology
│   │   │   ├── planar_source.h         Planar source kind ids and parameter families
│   │   │   ├── hex_morph_table.h       Hex-cell fields sampled during Teensy preset transitions
│   │   │   ├── authored_warp.h         Warp policies with authored topology
│   │   │   ├── translation_lattice.h   Translation symmetry a planar source reports to the warp before it
│   │   │   ├── spatial_walk.h          Sphere spin and random-walk state
│   │   │   ├── sphere_animation.h      Ripple burst scheduling
│   │   │   ├── stationary_cubic_noise.h  Stationary simplex noise sampling
│   │   │   ├── operators.h             Chain-operator umbrella and camera/color exit adapters
│   │   │   ├── operators/              Operator model, table, shared state, family adapters, and snapshot codecs
│   │   │   ├── color_controls.h  Palette control types, mapping curves and blend weights
│   │   │   ├── color_state.h  Prepared palette and modulation endpoint state, layer compositing and color finishing
│   │   │   └── palette_cache.h  Generated-palette endpoint sampling, fused modulation and gamut-gate fallback for cached bases
│   │   ├── four_stroke.h           Four-stroke contour classes, presentation clock and linear-light resolve
│   │   ├── four_stroke_contour.h   Marching-squares contours and subpixel membership
│   │   ├── scan.h                  Scanline rasterizer: umbrella over scan/
│   │   ├── scan/                   Per-family scan headers (raster, shapes, mesh,
│   │   │                            shader, volume, column_basis)
│   │   │   ├── four_stroke.h      Boundary-aware shading of fixed-time scan footprints
│   │   │   ├── four_stroke_star.h Projected exposed edges of stationary spherical stars
│   │   │   ├── face_raster.h      Face-specialized scan loops and swept face bounds
│   │   │   ├── ring_stack.h       Fused ring-stack scan, pool and sweep
│   │   │   ├── mesh_capture.h      Face visibility and deforming-vertex column-time capture
│   │   │   ├── mesh_capture.cpp    Per-face column-time capture of deforming meshes
│   │   │   ├── mesh_motion.h       Motion planning for meshes on model paths under ripples
│   │   │   ├── swept_face.h      Column-time polygon sweep state and meridian crossings
│   │   │   ├── radial_star_surface.h  Twisted radial star continuum drawn as one surface
│   │   │   ├── radial_surface.h  Bounded first-arrival star-family queries
│   │   │   ├── radial_surface_boundary.h  Canonical first-arrival boundary candidates
│   │   │   ├── radial_surface_candidate_mask.h  Candidate interval groups per chart cell
│   │   │   ├── radial_surface_edge_aa.h  Local edge area coverage
│   │   │   ├── radial_surface_math.h  Chart arithmetic and bounded angle evaluation
│   │   │   ├── radial_surface_renderer.h  Column-time hemisphere surface shader
│   │   │   ├── radial_surface_types.h  Surface colors and optional work counters
│   │   │   ├── polar_rows.h      Crumble landings and inverse Melt latitudes
│   │   │   ├── pullback_chain.h  Scans pulled back through moving world stages
│   │   │   ├── mapped_band.h     Stroke coverage bounds for per-pixel pullback scans
│   │   │   ├── branch_forest.h   Scan::BranchForest polyline rasterizer for BranchGrowth Scan blocks
│   │   │   └── raster_support.h  Scan admission, shape certificates and shader validation
│   │   ├── plot.h                  Curve rasterizer: umbrella over plot/
│   │   ├── plot/                   Per-family plot headers (cull, raster, shapes,
│   │   │                            mesh, particles, chords)
│   │   │   ├── raster_config.h         rasterize() configuration, options, scratch budgets and per-step helpers
│   │   │   ├── raster_walk.h           Raster sample setup, shading, plotting and planar arc registers
│   │   │   ├── polar_walk.h            Column-time strokes in display-pole equidistant charts
│   │   │   ├── column_walk.h           Umbrella for geometry callbacks and the column-time edge walk
│   │   │   ├── column_geometry.h       Geometry callbacks, edge batches and meridian crossings
│   │   │   ├── column_bounds.h         Swept edge culling and column walk frame bounds
│   │   │   ├── edge_worldsheet.h       Moving edge paths, world bases and column plans
│   │   │   ├── column_taps.h           Column walk state and timed sample taps
│   │   │   ├── column_pipeline.h       Column-walk pipeline views and composed world poses
│   │   │   ├── column_forward.h        Column-time edges through world stages mapped point by point
│   │   │   ├── column_edge_walk.h      Column-time edge lattice walking
│   │   │   ├── column_edge_batch.h     Column-time mesh edge batch rasterization
│   │   │   ├── point_route.h           Single points splatted where their arm passes them, with a clip gate
│   │   │   ├── polyline.h              Shared frame-time and column-time polyline strokes
│   │   │   ├── branch_forest.h         BranchGrowth frame-time and column-time forest drawer
│   │   │   ├── column_chain.h          Chained edges drawn at column times through a point route and column-walk chunks
│   │   │   ├── contour_layout.h        Concentric contour radii, waveform and draw-order tables
│   │   │   ├── band_split.h            Conservative clip bands and chart-straight polyline splitting
│   │   │   ├── flat_contour_stack.h    Concentric contours rasterized at the frame-end orientation
│   │   │   ├── timed_contour_stack.h   Concentric twisting contours drawn at column times
│   │   │   └── cull/                   Cull region, edge samplers, span tests and visibility gates behind cull.h
│   │   ├── filter.h                Composable render pipeline + all Filter::World/Screen/Pixel:
│   │   │                            umbrella over filter/
│   │   ├── filter/                 Pipeline composition (pipeline) and the shared splat
│   │   │                            helper (splat), feedback presets (feedback_style), the
│   │   │                            feedback pole cap plane (feedback_cap_plane), warp
│   │   │                            cache (feedback_warp_cache) and column-time elapsed
│   │   │                            model and fade table (feedback_column_time), and stages
│   │   │                            (world_orient, world_orient_slice, world_hole,
│   │   │                            world_replicate, world_vertex_replicate, world_mobius,
│   │   │                            world_trails, screen_anti_alias,
│   │   │                            screen_direct_aa_sink, screen_trails, screen_blur,
│   │   │                            pixel_chromatic_shift, pixel_feedback)
│   │   │   ├── trail_store.h             Shared trail storage and frame decay
│   │   │   ├── feedback_column_time.h      Elapsed column time, fade tables and held-lane records
│   │   │   ├── pixel_feedback.h            Feedback interface and storage bounds; umbrella over pixel_feedback/
│   │   │   └── pixel_feedback/             Feedback implementation by rendering phase
│   │   │       ├── frame.h                 Frame preparation and spherical warp fields
│   │   │       ├── rows.h                  Row compositing and lane resolution
│   │   │       ├── sweeps.h                Temporal sweeps and composite dispatch
│   │   │       ├── reconstruction.h        Reach bounds and row reconstruction
│   │   │       └── sampling.h              Frame sampling and held-pixel taps
│   │   ├── sdf.h                   Umbrella over six SDF headers: common, shapes, rings, csg, face and volume
│   │   ├── sdf/                    Per-family SDF headers (common, shapes, rings,
│   │   │                            csg, face, volume, lattice, framework, lattice_field,
│   │   │                            periodic_surface, periodic_shells)
│   │   │   ├── ring_knots.h       Ring knot walk and periodic strided interpolation
│   │   │   ├── face_lut.h              Canonical face distance LUTs
│   │   │   ├── face_geometry.h         Face construction and distance operations
│   │   │   ├── octet_trace.h       Front-to-back ray traces of the 3D and 4D octet trusses
│   │   │   ├── lattice_trace.h     Prepared ray traces for lattice geometry families
│   │   │   ├── face_classes.h       Congruence-class ids and rasterizer records
│   │   │   └── face_class_bake.h    Congruence clustering and canonical distance-LUT bake
│   │   ├── ray.h                   Spherical ray rendering umbrella
│   │   ├── ray/                    Ray contracts, camera embeddings, query adapters, shared marching, ordered event tracing and depth/layer shading
│   │   ├── render_policy.h         Shape ratios and pole shading policy
│   │   ├── ring.h                  Render::Ring, the ring definition Plot, Scan and SDF share
│   │   ├── shapes.h                Render::Polygon, Star, Flower and DistortedRing, the shape definitions Plot, Scan and SDF share
│   │   ├── placement.h             Rigid and Mobius placement components, prepared maps and their composition
│   │   ├── placement_binding.h     Single-valued placements bound from a pipeline's leading world stages
│   │   ├── pipeline_ref.h          Borrowed PipelineRef, Plottable, and plot-provider dispatch
│   │   ├── spacetime.h             Space-time umbrella (surface, worldlines, poses, fields); TemporalRotation, the Timed tag and timed plot-route work counters
│   │   ├── spacetime/              Space-time geometry and surface-time shading
│   │   │   ├── surface.h               SamplingSurface, flat-surface selection and time-slab geometry
│   │   │   ├── simulation.h            Canvas adapters for time-windowed simulation
│   │   │   ├── motion.h                PathBound, Interpolant and Worldline
│   │   │   ├── worldlines.h            Per-vertex captures and interpolant selection
│   │   │   ├── pose_table.h            Orientation poses at shared surface times
│   │   │   ├── field.h                 Time-aware shader dispatch, FrameHistory and clock intervals
│   │   │   ├── crossing.h              Closed-form worldline crossings and screen crossings
│   │   │   └── swept_bound.h           Swept height and clip bounds
│   │   └── shading.h               Fragment interpolation + mesh-topology shading helpers
│   ├── animation/              Timeline scheduler + the animation type families
│   │   ├── animation.h             IAnimation/AnimationBase + nine animation fragments and orientation. Include branch_growth, chemotaxis, preset_departure, ripple_motion, recipe_build and transformer directly
│   │   ├── timers.h                RandomTimer / PeriodicTimer callback timers
│   │   ├── params.h                Parameter-writing animations (Transition, Mutation, Progress, Driver, Lerp, ColorWipe, LensPhase, Mobius*, Ripple, Noise, BallDrop, NoiseProduct)
│   │   ├── ripple_motion.h          Ripple motion bands and temporal capture kernels
│   │   ├── orientation.h           Quaternion history for animation and motion blur
│   │   ├── motion.h                Path/ProceduralPath + the Orientation drivers (Motion, Rotation, RandomWalk)
│   │   ├── trails.h                OrientationTrail/VectorTrail/QuantizedVectorTrail history + tween/deep_tween traversal
│   │   ├── chemotaxis.h          Three-sensor steering on spherical scalar fields
│   │   ├── sprites.h               Sprite draw envelope, Particle/ParticleSystem
│   │   ├── branch_growth.h         Fixed-capacity spherical branching growth simulation
│   │   ├── branch_growth/          Branch growth implementation parts
│   │   │   ├── event_queue.h       Arena-backed priority queue for structural events
│   │   │   ├── layout.h            Parameters, packed pool records and planning helpers
│   │   │   └── scan_pack.h         Scan group, join and node packing
│   │   ├── timeline.h              TimelineEvent inline storage + the Timeline scheduler
│   │   ├── opleg.h                 OpLeg umbrella: morph leg interface and state
│   │   ├── opleg/                  Morph leg implementation parts
│   │   │   ├── specs.h             Morph specifications, handoffs and phase types
│   │   │   ├── build.h             Leg construction and prepared dual bridges
│   │   │   ├── frame.h             Frame drawing, previous-frame vertices and trailing blend
│   │   │   ├── sweep.h             Conway preparation, sweep sampling and endpoint provenance
│   │   │   ├── swaps.h             Gated swaps and arrival classification
│   │   │   └── ramps.h             Palette mapping, frame shading and arena lifetime
│   │   ├── recipe_build.h          Recipe-leg scheduling and palette handoffs
│   │   ├── preset_departure.h      Automatic preset departure policies
│   │   ├── segue.h                 Mesh-to-mesh transition policies: the Segue library
│   │   ├── carousel.h              Double-buffered mesh slot pair: MeshCarousel
│   │   └── transformer.h           Ripple, Noise, Möbius warp and displacement-field transformer pools
│   └── vendor/                 Third-party code
│       ├── FastNoiseLite.h         Single-header noise library
│       └── FastNoiseLite_config.h  FastNoiseLite build configuration
│
├── effects/                    54 headers covering 54 effects, all firmware — BZReactionDiffusion.h,
│                                HopfFibration.h, IslamicStars.h, Raymarch.h, … — plus
│                                common/ for code two or more effects share (the
│                                reaction-diffusion base reaction_diffusion.h and the
│                                authored palette recipes palette_recipes.h) and
│                                generated/ for generated effect data (the MindSplatter
│                                palette bank, from tools/mindsplatter_palette_gen.cpp); the
│                                composed-effect base is
│                                core/render/pullback/composed_effect.h — see §6
│
├── workbench/                  Simulator-only shader authoring surfaces, outside the firmware
│                                roster; their HS_ENABLE_* gates #error under ARDUINO — see §6
│   └── shader/                 ShaderChain effect host and executable typed snapshots
│       ├── chain_host.h        Effect host for a compiled operator chain: registered as ShaderChain
│       └── chain_snapshot.h    Owned program, parameter, runtime and palette snapshot
│
├── hardware/                   Hardware drivers
│   ├── dma_led.h               Non-blocking DMA LED controller for HD107S (Teensy 4.x)
│   ├── dma_led_controller.h    Double-buffered controller templated on its transport (host-testable)
│   ├── dma_led_core.h          Pure double-buffer / transfer-length / stale-transfer math (host-testable)
│   ├── hd107s_frame.h          HD107S protocol buffer + inline color correction (host-testable)
│   ├── pov_segment_map.h       Pure segment index math (host-testable)
│   ├── pov_render_hash_probe.h Diagnostic-only framebuffer SHA-256 probe for layout trace validation (`HS_RENDER_HASH_PROBE`)
│   ├── pov_segment_frame.h     Segment-frame lifecycle: initial full-width prime, next-frame scheduling and clipping, opposite-half retention, publication when due or late
│   ├── pov_segment_map.json    Segment→canvas golden emitted from that header; read by daydream's cross-check
│   ├── device_effect.h         Foreground device effect construction
│   ├── pov_single.h            Single-Teensy POV driver (Holosphere)
│   ├── pov_single_map.h        Single-board strip mapping and column pack/submit/advance sequence (host-testable)
│   ├── pov_sync.h              Phantasm per-board sync engine over the layers below (host-testable)
│   ├── pov_sync_protocol.h     Protocol Config, column and cycle timing, symbol alphabet, flip gate, edge mailbox, telemetry
│   ├── pov_sync_flywheel.h     Layer 1: position-from-time flywheel and its snap discipline
│   ├── pov_sync_content.h      Layer 3: index-beacon codec and the per-board content tracker
│   ├── pov_sync_emitter.h      Master-side symbol generation with late-burst self-censoring
│   ├── pov_handoff.h           Pure effect-handoff state machine for POVSegmented (host-testable)
│   ├── pov_submit_gate.h       Pure LED-submit accept/drop and sync-pulse width decisions for the POVSegmented ISR (host-testable)
│   ├── pov_segmented.h         Multi-Teensy segmented POV driver (Phantasm)
│   └── phantasm/               KiCad 10 project for the per-segment carrier board
│       ├── README.md               Project entry point and Quilter upload guide
│       ├── 1.1/                    Routed rev 1.1 board, schematic, project libraries, and validation matrix
│       ├── 1.2/                    Rev 1.2 Quilter input and unvalidated routed candidate
│       ├── 1.3/                    Experimental differential-sync schematic and unrouted PCB with locked placement
│       └── gen/                    Python design/fabrication tools (`just pcb` runs `fab.py` only)
│           ├── analyze_candidates.py       Quilter candidate signal-integrity ranking behind DRC and rule gates
│           ├── board.py                    Revisioned schematic generation
│           ├── board_metadata.py           Committed PCB metadata validation
│           ├── builder.py                  Schematic construction primitives
│           ├── check.py                    Electrical specification checks
│           ├── connectivity.py             Copper geometry and connectivity gates
│           ├── constraints.py              Fabrication floors and assembly policy
│           ├── fab.py                      Fabrication and assembly export
│           ├── fab_gates.py                Fabrication geometry validation
│           ├── footprints/                 Hand-maintained terminal footprints and Teensy 3D model
│           ├── heal_clearance.py           In-place project rule-floor repair before Quilter upload
│           ├── heal_zones.py               Separate-copy zone-feature repair
│           ├── kicad_common.py             KiCad discovery and shared geometry helpers
│           ├── kicad_environment.py        Production generation prerequisites for CLI setup and tests
│           ├── parts_rev13.py              Differential-sync component properties
│           ├── pcb.py                      PCB generation orchestration
│           ├── pcb_emit.py                 Deterministic board serialization
│           ├── pcb_model.py                Board generation data and shared stackup constants
│           ├── pcb_pack.py                 Pure placement packing and board reservation geometry
│           ├── pcb_layouts.py              Revision placements, labels and locked local routes
│           ├── pcb_footprints.py           Footprint loading, land overrides and embedding
│           ├── release.py                  Revisioned fabrication release lifecycle
│           ├── revision_policy.py          Typed revision paths, schematic choices and placement policy
│           ├── sexp.py                     KiCad s-expression parsing and serialization
│           ├── shorts.py                   Schematic geometry short-circuit checks
│           └── tests/                      Generator and fabrication tests
│
├── targets/                    Per-target entry points
│   ├── effects.h               Effect roster — includes every effect header + HS_EFFECT_LIST
│   ├── composed_effect_includes.h Generated composed-effect header includes
│   ├── Bench/
│   │   ├── Bench.ino           Stationary bench test image — single-entry playlist over the Phantasm rig
│   │   └── bench_pattern.h     BenchPattern — whole-canvas colour cycle holding on the primaries and white
│   ├── Holosphere/
│   │   └── Holosphere.ino      Holosphere entry — NUM_PIXELS=40, RPM=480
│   ├── Phantasm/
│   │   ├── Phantasm.ino        Phantasm entry — 4×Teensy playlist, per-effect seeds, sync config
│   │   ├── phantasm_playlist.def Device playlist — one show or exclude row per line, in show order
│   │   ├── phantasm_playlist.h Playlist names and seeds from phantasm_playlist.def, roster drift guards
│   │   ├── phantasm_playlist_rows.h Expands phantasm_playlist.def rows through the includer's row macros
│   │   └── phantasm_target.h   Shared Phantasm-class boilerplate — TOTAL_PIXELS=288, RPM=480, LED transport, geometry, boot, effect construction
│   ├── Profile/
│   │   └── Profile.ino         Single-effect HS_PROFILE harness on one segment of the segmented rig (segment 0 by default)
│   └── wasm/
│       ├── wasm.cpp            Emscripten binding TU — includes the binding headers below
│       ├── engine_bindings.h   Render bridge — HolosphereEngine JS class, readback buffers, embind registration
│       ├── workbench_bindings.h Typed chain program and complete snapshot authoring handle
│       ├── chain_snapshot_codec.h Strict typed runtime/palette snapshot wire codec
│       ├── mesh_ops_bindings.h Mesh editor bridge — MeshOps JS class, tooling arenas, Conway/Goldberg operators
│       ├── mesh_op_bounds.h    Pure mesh-operator roster + growth factors behind the MeshOps guards (host-testable)
│       ├── palette_bindings.h  Palette bridge — PaletteOps JS class, generative palette LUT bake
│       ├── branch_growth_bindings.h Standalone branching simulation bridge — BranchGrowthSession JS class
│       ├── branch_growth_sim.h      Standalone branching session storage limits
│       ├── math_exports.h      Free color/palette/geometry exports the JS tool ports cross-check against
│       ├── arena_metrics.h     Arena metrics report shared by the render and mesh editor bridges
│       ├── effect_factory.h    Pure per-resolution effect factory + HS_RESOLUTIONS dispatch (host-testable)
│       ├── param_marshal.h     Pure parameter definition/value marshaling, single ordering source (host-testable)
│       ├── document_parameters.h Typed compiled modulation fields and source-aware write admission (host-testable)
│       ├── engine_types.d.ts   Authored JavaScript payload schemas and loader extensions
│       ├── ts_types.h          Embind JavaScript payload type registrations
│       ├── segment_geometry.cpp  Pure segment coordinates compiled to standalone JavaScript
│       ├── payload_clone.h     Exception-contained snapshots of caller-owned JS payloads
│       ├── payload_decode_guard.h Shared decode latch and per-session lifetime guard
│       ├── module_halt.js      Emscripten abort observer marking the module unrecoverable
│       └── wasm_predicates.h   Pure embind boundary validation/clamping predicates (host-testable)
│
├── CMakeLists.txt              Two-mode build: Emscripten WASM (+ daydream install) or native Clang tests + CTest
├── CMakePresets.json           Canonical presets: wasm-release, wasm-debug, wasm-strict-fp, tests
├── cmake/
│   ├── prune_mirrored.cmake     Removes stale engine-owned shader documents and gallery PNGs during install
│   ├── chain_capture_fixtures.cmake Typed fixture header generation for capture producers
│   ├── engine_sources.cmake     Reads the engine translation units for CMake; WASM arena budget
│   ├── engine_sources.ini       Engine translation-unit list shared by CMake and platformio.ini
│   ├── test_capabilities.cmake Shared feature capabilities for test and capture targets
│   ├── wasm_cache_key.cmake     Keys the binary URL by its content hash after linking
│   └── toolchain-native-clang.cmake  Native Clang toolchain behind the tests preset
├── platformio.ini              Teensy envs: shipping images, bench test images, and compile-check and profiling profiles
├── tests/                      Unit tests (CMake subdirectory)
│   ├── branch_configs.h Shared branching test configurations
│   ├── branch_growth/ Branching simulation fixtures and Scan stroke tests
│   ├── module_registry.h Native module registry and death-harness hook contract
│   ├── process_setup.cpp Shared native error-dialog suppression
│   ├── test_main.cpp Shared native module CLI, CI levers and exit policy
│   ├── test_targets.cmake Dependency-local module objects and executable registries
│   ├── run_color_tests.cpp Color tests with palette recipe dependencies
│   ├── run_conway_effect_tests.cpp Conway morph, continuity, soak and op-chain modules
│   ├── run_hyper_lattice_tests.cpp HyperLattice effect tests
│   ├── run_mindsplatter_tests.cpp MindSplatter effect cases and oracles
│   ├── run_plot_parity_tests.cpp Plot and scan effect render property tests
│   ├── run_registry_tests.cpp Roster, composed effects and marshaling tests
│   ├── run_render_hashes_tests.cpp Render hashes of every roster effect at every preset
│   ├── run_shader_chain_tests.cpp ShaderChain and AlienCore cases
│   ├── run_shapeshifter_tests.cpp ShapeShifter oracle and tile modules
│   ├── engine_libraries.cmake Shared native engine objects by compatible compile context
│   ├── 3dmath/  Lens and 4D linear algebra cases for test_3dmath.h
│   ├── animation/  Self-contained fixtures and cases for test_animation.h
│   ├── canvas/  Self-contained fixtures and cases for test_canvas.h
│   ├── color/  Self-contained fixtures and cases for test_color.h
│   ├── data/              Pullback manifests and schema, frozen chain-capture corpus, and workbench fixtures
│   ├── composed_effect/  Self-contained fixtures and cases for test_composed_effect.h
│   │   └── modulation_phase.h  Modulation-stack and column-phase equivalence cases
│   ├── conway_morph/  Self-contained fixtures and cases for test_conway_morph.h
│   ├── death/  Self-contained fixtures and cases for test_death.h
│   ├── effects/  Self-contained fixtures and cases for test_effects.h
│   │   ├── ash_cloud.h Ash cloud cases
│   │   ├── case_runners.h External effect case entry points
│   │   ├── comets_cases.h Comets cases
│   │   ├── dynamo_cases.h Dynamo cases
│   │   ├── fishbowl_cases.h Fishbowl cases
│   │   ├── fixture.h Shared engine-only effect rendering fixtures
│   │   ├── mesh_seam_oracle.h Mesh seam geometry and colour comparisons
│   │   ├── column_time_fidelity.h Column-time scan engagement checks
│   │   ├── reaction_diffusion_gs_whitebox.h Gray-Scott accessors and reference shaders
│   │   ├── gnomonic_stars.h Gnomonic stars cases
│   │   ├── hopf.h Hopf cases
│   │   ├── mesh_capture_cases.h Mesh effect capture and profile cases
│   │   ├── mobius_rings.h Mobius rings cases
│   │   ├── petal_flow.h Petal flow cases
│   │   ├── raymarch_cases.h Raymarch cases
│   │   ├── ring_spin.h Ring spin cases
│   │   ├── ring_whitebox.h RingShower and Thrusters white-box accessors
│   │   ├── roster_cases.h Cross-effect preset navigation and full-frame contracts
│   │   ├── dynamo_temporal.h Live and replayed column-time strand oracles
│   │   └── rings_temporal.h Frozen-column oracles for growing and warped rings
│   ├── filter/  Self-contained fixtures and cases for test_filter.h
│   │   └── temporal_copies.h Selected-copy timed transform parity
│   ├── test_plot_parity.h Filter-pipeline checks for lit output, segment differences and temporal drift
│   ├── test_render_hashes.h Per-preset roster render hashes for `tools/render_diff.sh`
│   ├── run_effect_cases_ash_cloud.cpp Ash cloud case wrappers and focused runner
│   ├── run_effect_cases_comets.cpp Comets case wrappers and focused runner
│   ├── run_effect_cases_displacement_field.cpp Displacement field case wrappers and focused runner
│   ├── run_effect_cases_dreamballs.cpp Dreamballs case wrappers and focused runner
│   ├── run_effect_cases_dynamo.cpp Dynamo case wrappers and focused runner
│   ├── run_effect_cases_fishbowl.cpp Fishbowl case wrappers and focused runner
│   ├── run_effect_cases_fork_fest.cpp ForkFest case wrappers and focused runner
│   ├── run_effect_cases_galaxies.cpp Galaxies case wrappers and focused runner
│   ├── run_effect_cases_gnomonic_stars.cpp Gnomonic stars case wrappers and focused runner
│   ├── run_effect_cases_hopf.cpp Hopf case wrappers and focused runner
│   ├── run_effect_cases_mesh_effect.cpp Mesh effect case wrappers and focused runner
│   ├── run_effect_cases_mesh_feedback.cpp Mesh feedback case wrappers and focused runner
│   ├── run_effect_cases_mobiusrings.cpp Mobiusrings case wrappers and focused runner
│   ├── run_effect_cases_petal_flow.cpp Petal flow case wrappers and focused runner
│   ├── run_effect_cases_placed_ring_field.cpp PlacedRingField case wrappers and focused runner
│   ├── run_effect_cases_raymarch.cpp Raymarch case wrappers and focused runner
│   ├── run_effect_cases_reaction_diffusion_bz.cpp Reaction diffusion bz case wrappers and focused runner
│   ├── run_effect_cases_reaction_diffusion_gs.cpp Reaction diffusion gs case wrappers and focused runner
│   ├── run_effect_cases_ring_spin.cpp Ring spin case wrappers and focused runner
│   ├── run_effect_cases_rings.cpp Rings case wrappers and focused runner
│   ├── run_effect_cases_roster.cpp Roster case wrappers and focused runner
│   ├── run_effect_cases_shapeshifter.cpp ShapeShifter case wrappers and focused runner
│   ├── run_effect_cases_spherical_harmonics.cpp Spherical harmonics case wrappers and focused runner
│   ├── hd107s_test_util.h Shared HD107S calibration reset helper
│   ├── probe_test_util.h  Captured-failure probes that restore harness state
│   ├── pole_run_test_util.h  Scoped control of planar pole-run splitting
│   ├── prepared_face_test_access.h White-box SDF::PreparedFace accessor for its tests
│   ├── temporal_oracle.h  Shared per-column frozen-reference comparisons
│   ├── pattern/           Source and cube cases owned by test_pullback.h and test_color.h
│   ├── plot_scan/  Self-contained fixtures and cases for test_plot_scan.h
│   │   ├── projected_entry.h Projected-entry world bypass and tap timing
│   │   └── timed_mesh.h      Timed source-mesh geometry and shader checks
│   ├── pullback/  Self-contained fixtures and cases for test_pullback.h
│   ├── pov_sync/  Self-contained fixtures and cases for test_pov_sync.h
│   ├── ray_events/  Self-contained fixtures and cases for test_ray_events.h
│   ├── scan/  Self-contained fixtures and cases for test_scan.h
│   │   └── ring_stack.h  Ring pool and two-window scan properties
│   ├── test_shapeshifter_surface.h  Continuous-surface seams and image parity
│   ├── test_radial_surface.h  Independent swept-edge and coverage oracles
│   ├── test_radial_surface_mask.h  Static and temporal candidate-mask coverage
│   ├── sdf/  Self-contained fixtures and cases for test_sdf.h
│   ├── shader_chain_fixture.h Shared shader-chain program and effect fixtures
│   ├── shader_chain/  Self-contained fixtures and cases for test_shader_chain.h
│   ├── mindsplatter_whitebox.h  White-box MindSplatter accessor for its tests
│   ├── composed_chain_fixture.h   Document-built chain and compiled composed frame parity
│   ├── transformers/  Self-contained transformer fixtures and cases
│   ├── shapeshifter_oracle/  Shared ShapeShifter oracle fixtures and baseline cases
│   ├── contract_checks.cmake  Native engine checks and positive and negative compile contracts
│   └── header_contracts.cmake  Independent compilation of each test header
├── patterns/                   Shader workbench source documents
├── scripts/                    Build + CI tooling
│   ├── generate_luts.py        sRGB ↔ linear LUT generator of record (emits core/color/color_luts.h)
│   ├── generate_reaction_graph.py K-NN lattice generator of record (emits core/spatial/reaction_graph.cpp)
│   ├── generate_srgb_decode.cpp Split-decode generator of record (emits core/color/srgb_decode_lut.h)
│   ├── effect_roster.mjs       Shared HS_EFFECT_LIST parser for the roster tools
│   ├── effect_roster.test.mjs  Node unit test for both roster parsers
│   ├── shader_workbench.mjs    Chain-document validation and canonical identity
│   ├── shader_workbench_cli.mjs Command-line validator for shader workbench documents
│   ├── shader_workbench.test.mjs Node contract tests for the shader workbench
│   ├── pattern_documents.mjs   Shared patterns/*.shader.json discovery and compilation
│   ├── generate_promoted_shader_documents.mjs Generates canonical promoted-effect documents
│   ├── generate_composed_presets.mjs / generate_composed_presets.test.mjs Generates and verifies composed preset values and identities from patterns
│   ├── generate_catalog_assignment_fixture.mjs / generate_catalog_assignment_fixture.test.mjs Generates and checks native compilation fixtures for catalog parameter assignments
│   ├── composed_effect_roster.mjs Generated composed-effect IDs for shader documents
│   ├── promoted_digests.test.mjs Checks header/document/product-group roster; generate_composed_presets.test.mjs pins digests
│   ├── engine_catalog.json     wasm32 operator ABI catalog the browser workbench budgets against
│   ├── export_engine_catalog.mjs / export_engine_catalog.test.mjs  Exports and validates the WASM operator catalog; CLI failure fixtures
│   ├── export_engine_contract.mjs / engine_contract_export.test.mjs  Emits browser runtime contracts and binding aliases; generation and emitted-signature tests
│   ├── exit.mjs                  Shared command exit after pending stderr writes drain
│   ├── sha256.mjs              Shared SHA-256 implementation for shader documents
│   ├── engine_bindings_contract.test.mjs Node contract tests for WASM engine binding invariants
│   ├── engine_payload_types.mjs / engine_payload_types.test.mjs  Checks every engine payload against engine_types.d.ts and the emitted aliases (CI); checker tests
│   ├── wasm_smoke.mjs          Runtime WASM smoke: drives every effect at both resolutions (CI)
│   ├── wasm_transition_parity.mjs  Runtime preset playback and framebuffer diagnostics
│   ├── wasm_smoke_predicates.mjs Module-free WASM smoke predicates
│   ├── wasm_smoke_predicates.test.mjs Node unit tests for the WASM smoke predicates
│   ├── wasm_module_halt.test.mjs Node tests for the Emscripten abort observer
│   ├── wasm_cache_key.test.mjs Node regression tests for generated WASM URL versioning
│   ├── capture_screenshots.mjs Headless gallery capture for docs/screenshots/
│   ├── screenshot_capture_config.mjs Per-effect capture offsets shared by capture and the CI gate
│   ├── screenshot_capture_config.test.mjs Node unit test for the capture-offset table
│   ├── screenshot_resolution.mjs Resolution descent and Playwright capture helpers
│   ├── screenshot_resolution.test.mjs Node unit test for that descent (fallback, empty list, prefix names)
│   ├── png_probe.mjs           Dependency-free PNG chunk/CRC/inflate validator behind the gallery gate
│   ├── png_probe.test.mjs      Node unit test for the PNG validator (corrupt/empty fixtures)
│   ├── check_screenshots.mjs   Asserts docs/screenshots/ matches the effect roster and decodes (CI)
│   ├── check_screenshots.test.mjs Node unit test for the roster/gallery partition and offset table
│   ├── check_profiles.mjs      Validates indexed timing reports against their rosters and document contract (CI)
│   ├── check_profiles.test.mjs Node regression tests for timing report structure and set discovery
│   ├── shipping_profiles.mjs   Builds both shipping tables and effect reports and checks the Daydream Profiler data
│   ├── run_tests.mjs           `npm test`: runs the .test.mjs suite and rejects empty cases/files
│   ├── module_roster.mjs       Checks first-party module loads and reasoned exemptions
│   ├── run_tests.test.mjs      Node regression test for the empty-case rejection
│   ├── count_assertions.mjs    NODE_OPTIONS shim counting node:assert calls and zero-delta cases
│   ├── report_cases.mjs        node:test reporter tallying per-file case counts
│   └── stage_remote_engine.test.mjs Node CLI tests for remote engine staging and rollback
├── tools/                      Firmware gates, device profiling, and asset bakes
│   ├── build_pins.py           Shared external-tool version pins for CI and `just`
│   ├── check_coverage.py       Catastrophic llvm-cov line-floor gate, repo-wide and per-directory
│   ├── require_test_files.sh   Non-empty guard for glob-discovered test suites (CI)
│   ├── git_files.py            Shared safe-directory git argv and NUL-separated listings for repository tools
│   ├── generated_paths.py      Generated source paths shared by formatting and documentation checks
│   ├── git_test_env.py         Isolated Git environments for fixture repositories
│   ├── scons_hook_test_env.py  Shared fake SCons environment for PlatformIO hook tests
│   ├── find_python.sh          Shared POSIX probe for a runnable Python interpreter
│   ├── run_python_tests.py    Discovers and runs every tracked Python suite; rejects empty suites
│   ├── ruff_selection_guard.sh / eslint_selection_guard.sh  Shared CI and `just lint` anti-vacuity probes
│   ├── shellcheck_gate.sh      Tracked shell-file selection + shellcheck run behind `just lint`
│   ├── clang_format_gate.sh    Tracked first-party C++ selection + clang-format run behind `just clang-format`
│   ├── eol_gate.sh             Working-copy line endings against the `eol` attribute `.gitattributes` declares, and LF index blobs (CI, `just lint`)
│   ├── whitespace_gate.sh      Tracked whitespace check shared by CI and `just lint`
│   ├── encoding_check.py       Rejects invalid UTF-8, NUL bytes and reversible cp1252 mojibake in tracked text (`just lint`)
│   ├── encoding_tests/         Encoding gate regression tests
│   ├── commit_checks.sh        The pre-commit hook's staged-file checks, or a commit range's net change plus the whole-tree checks
│   ├── ci/                     Command scripts for ci.yml and local CI, shared where both run the same job
│   ├── local_ci.sh             Input-scoped local CI jobs by default, full suites by name. Pre-push runs the defaults in a clean worktree at each pushed ref's tip
│   ├── remote_build.ps1         Windows client for committed builds on BABUINO
│   ├── stage_remote_engine.mjs  Install and smoke-test a verified remote engine with rollback
│   ├── render_diff.sh          Compares render hashes between a base commit and the working tree and names the changed renders; the no-op check for refactors and the per-effect report CI publishes
│   ├── owned_worktree.sh      Reuses detached tooling checkouts after verifying ownership
│   ├── teensy_gate.py          Size + memory-layout gate parser/classifier (toolchain-free)
│   ├── teensy_budget_schema.py Read and validate firmware memory-budget declarations
│   ├── teensy_memory.py        Shared Teensy 4 address regions, FlexRAM geometry and core clock
│   ├── teensy_gate_extra.py    PlatformIO post-build glue that runs the gate when a budgeted env relinks
│   ├── teensy_budgets.json     Per-env FLASH/RAM1/RAM2 budgets the gate enforces
│   ├── teensy_size_table.py    `just teensy-size` wrapper: builds every env + prints the region table
│   ├── showlength.cpp         Nominal Phantasm show playlist and runtime for `just showlength`
│   ├── teensy_size_trail.py    Per-commit firmware size trail: section totals, recorder, regression report
│   ├── teensy_cold_build.sh    Cold `pio run -v` over every environment, teed for the warning gate
│   ├── profile_variants.sh     Shared profile variant names and build flags for size and cold-build gates
│   ├── teensy_warnings.py      Cold-build first-party warning gate
│   ├── include_paths.py        Canonical first-party include-path gate
│   ├── teensy_pre.py / teensy_isystem.py / teensy_map.py / teensy_nano.py  PlatformIO build hooks
│   ├── pio_ccache.py           PlatformIO hook that compiles firmware through ccache when it is on PATH
│   ├── phantasm.ld             Phantasm linker script (memory-region layout)
│   ├── cpp_roster.py           Shared comment-free X-macro body extraction for roster consumers
│   ├── elf32.py                Shared little-endian ELF32 section and symbol table reader
│   ├── hot_layout.py           Instruction-cache layout planner and per-effect set-occupancy gate for hot flash code
│   ├── layout_alias.py         Private flash exchanges for recurrent address conflicts
│   ├── layout_audit.py         Final Phantasm layout manifest, image drift and affected effects
│   ├── armv7m_emulator.py      Integer Thumb and Thumb-2 interpreter for ordered execution traces
│   ├── armv7m_trace.py         Unicorn Cortex-M7 trace harness, DebugMonitor importer and device validator
│   ├── layout_records.py       Immutable flash layout records and byte-run trace transfer
│   ├── layout_model.py         Incremental 512x2 instruction-cache replay, Belady floors and headroom ranker
│   ├── layout_falsify.py       Held-out comparison of ranking strategies
│   ├── layout_reference.py     Reference layout state and recipe resolution against it
│   ├── layout_search.py        Global flash coloring and local interval search
│   ├── layout_workload.py      Workload timing, limits and predecessor traces for flash layout search
│   ├── layout_intervals.py     Schema 1 interval recipes and their swap, exchange and hole-fill moves
│   ├── layout_compact.py       Store trace metadata and load binary runs by frame
│   ├── layout_relink.py        Relinked finalist verification and qualification
│   ├── layout_measured.py      Selection and joint verification of measured section orders
│   ├── layout_feedback.py      Residual timing estimates for measured private placements
│   ├── layout_campaign.py      Join compatible frame timings, queue gaps and run search
│   ├── layout_peaks.py         Estimate peak variation and plan matched hardware repeats
│   ├── layout_evolution.py     Evolve bounded combinations of section moves
│   ├── layout_active.py        Select replay-screened challengers for hardware measurement
│   ├── layout_experiments.py   Verified hardware capture and linked placement database
│   ├── layout_features.py      Physical placement, cache and branch replay feature cache
│   ├── layout_spacing.py       Compare placement geometry and execution context
│   ├── layout_prefetch.py      Estimate forward-read waits between demand refills
│   ├── layout_fetch.py         Replay relocated transfers and exposed flash latency
│   ├── layout_coactivity.py    Measure cache-set pressure across recurring groups
│   ├── layout_alignment.py     Measure code alignment within and between transfer communities
│   ├── layout_learning.py      Residual model, grouped validation and acquisition benchmarks
│   ├── layout_moves.py         Fixed-extent hot and warm section exchanges
│   ├── layout_portfolio.py     Budgeted move selection and joint replay
│   ├── layout_screen.py        Calibrate early profile termination on a pinned image
│   ├── layout_trace_expand.py  Generate and publish certified additional frame traces
│   ├── layout_neighborhood.py  Ordered replay of section recolorings and one effect's permutations
│   ├── layout_trg.py           Virtual cache lines, temporal reuse graphs and aligned seed colors
│   ├── layout_cpsat.py         Optional joint CP-SAT coloring and neighborhood search
│   ├── layout_polish.py        Incremental late-acceptance search over cache colors
│   ├── layout_pack.py          Phase-locked flash packing with cross-zone fillers
│   ├── layout_replay.py        Two-way cache replay and branch reconstruction for compact byte runs
│   ├── layout_index.py         Reversible cache-set updates on compact traces
│   ├── layout_index_bench.py   Indexed replay parity and throughput measurements
│   ├── layout_native.cpp       Optional native cache, Belady, branch predictor and flash fetch models
│   ├── layout_native.py        Offline library build, dispatch and identity
│   ├── layout_population.py    Diverse starting layouts and adaptive neighborhoods
│   ├── layout_telemetry.py     Resumable proposal and exact replay journal
│   ├── layout_benchmark.py     Paired solver comparisons and pilot rediscovery checks
│   ├── layout_rank.py          Learn placement preferences from matched timings
│   ├── layout_rank_audit.py    Frozen counter reproduction and blind ranking audits
│   ├── layout_coverage.py      Adaptive peak trace selection and convergence checks
│   ├── layout_coverage_stage.py   Resume and expand adaptive trace coverage between searches
│   ├── layout_pipeline_shared.py  Shared pipeline configuration, artifacts and evidence helpers
│   ├── layout_frontier.py      Per-effect Belady gaps and worst-margin trade-offs
│   ├── layout_calibration.py   Paired timing experiments and held-out model checks
│   ├── layout_capture.py       Hardware capture parsing, sweep verification and live frame intervals
│   ├── layout_qualify.py       Three-control interval regression checks, shortlist device selection and fresh acceptance
│   ├── layout_pipeline.py      Checkpointed, restartable seven-stage orchestrator behind `just optimize-layout`
│   ├── layout_cache.py         Atomic files, digests, artifact names and the content-addressed stage cache for layout tools
│   ├── layout_payloads.py      Build the trace and search payloads stored in the stage cache
│   ├── teensy_render_hash.py   Teensy 4.0 framebuffer SHA-256 probe driver for ordered layout-trace validation
│   ├── flash_layout.py         Offline CLI for flash trace capture, replay, search, selection and acceptance checks
│   ├── phantasm_icache_model.json  Measured Teensy 4.0 Cortex-M7 I-cache replacement policy and refill costs
│   ├── phantasm_layout.json    Complete hot, warm and cold section order for the Phantasm link
│   ├── hot_layout_tests/       Hot-code planner and gate, offline layout optimizer, trace, render-hash and C++ placement-annotation tests
│   ├── teensy_hot_layout.py    PlatformIO hook: probe link, layout plan, final link, stub order, hot-layout gate
│   ├── stub_order.py           Places the linker's flash call stubs in the recipe's order
│   ├── profile_one.sh / profile_sweep.sh  Full-image Phantasm capture and playlist sweep
│   ├── profile_standalone_legacy.sh      Historical single-effect build diagnostics
│   ├── qualify_phantasm.py     Verify or collect a paired full-image Phantasm qualification
│   ├── profile_capture.py      Serial capture of a profile image or of selected full-image Phantasm slots
│   ├── profile_envdump.py      Omit host process variables from build captures
│   ├── profile_clock.h           Interrupt-matched wall and cycle clock samples
│   ├── profile_isr_window.h      Atomic ISR statistics and elapsed-window snapshots
│   ├── pc_sampler.h            Render-gated PC sampler for HS_PROFILE_PC images: frame decode, PC histogram, GPT2 tick
│   ├── pc_profile.py           Symbolizes an HS_PROFILE_PC capture per function and memory region (ITCM/flash)
│   ├── parse_profile.py        Capture-log parser behind the per-window/per-preset reports
│   ├── parse_phantasm_profile.py  Completed full-image slot timings and peak comparisons
│   ├── phantasm_report.py      Exports full-image qualifications and serial logs for Daydream's Profiler
│   ├── generate_pullback_manifest_header.py  Pullback manifest validator and native-test header generator
│   ├── pullback_operations.def                Shared capture operation codes and preset count
│   ├── pullback_capture.py / pullback_capture_native.cpp  Operation generator + binary-metric audit + native/WASM backend
│   ├── gen_chain_capture_fixtures.py Typed C++ snapshot generator for frozen capture cases
│   ├── device_lock.sh          Host-global per-board lock every device path takes
│   ├── device_lock_guard.py    OS file-lock guard for claim creation and removal
│   ├── pattern_qualification.cpp   Seeded scalar cube error and seam qualification
│   ├── noise_golden_export.cpp    Native noise golden grid capture tool
│   ├── pov_segment_map_export.cpp  Generator for the committed segment-map golden
│   ├── relax_bakes.py / relax_bake_harness.cpp  Relaxed-mesh bake generator of record
│   ├── gen_dodecahedral_group.cpp  Emits and checks the dodecahedral reflection tables
│   ├── gen_gamut_lut.py        sRGB gamut-boundary generator of record (emits core/color/gamut_lut.h)
│   ├── gen_polar_noise.cpp    Emits and checks the preset departure noise cube
│   ├── gen_tangent_field_constants.py  Tangent-field peak-speed and derivative constant generator
│   ├── generated_check.py     Committed-header comparison for the Python generators
│   ├── generated_header_main.h  Command line shared by the C++ generators of committed headers
│   ├── mindsplatter_palette_gen.cpp  MindSplatter palette-LUT bank generator of record
│   ├── docs_check.py           Markdown, repository-map, roster-count, Doxyfile and C/C++ comment-name validator
│   ├── docs_images.py          Resolves every documented `<img>`; `--stage` copies them into the Doxygen output (CI)
│   ├── doc_coverage.py         Fails on any Doxygen input symbol without a documentation comment (pre-push and CI)
│   ├── license_check.py        Checks every tracked C/C++ source against the terms LICENSE grants it (CI)
│   ├── *_tests/                Host unit tests for size and coverage gates, build + git hooks, profile and pullback tools, bakes, build pins, docs, license and include-path checks, gamut LUTs, device locks, and flash/serial tools
│   ├── docs_sync.py          Refreshes repository maps and source-derived documentation counts
│   ├── engine_catalog_wasm.cpp  Exports the wasm32 operator catalog for pre-push CI
│   ├── engine_source_state.py Reports tracked edits and untracked non-ignored files outside hardware/phantasm/ and docs/ (except docs/screenshots/)
│   ├── fw_cache.sh           Built-image cache shared by worktrees, keyed by tree, environment, flags and toolchain
│   ├── teensy_flash.sh       Selects headless or vendor upload under the held board claim
│   ├── teensy_upload.py      Verifies the pinned headless tool and selects the claimed serial/USB identity
│   ├── setup_teensy_uploader.py  Installs the hash-pinned Windows uploader and release provenance
│   ├── upload_one.sh         Builds and flashes one image under the per-board lock
│   ├── docs_check_types.py  Shared documentation parser records
│   └── docs_check_markdown.py  Markdown fences, visible text, anchors and links
├── docs/                       Engine references, design contracts, profiles and screenshots
│   ├── branching.md                   ForkFest parameters, strokes and workbench controls
│   ├── doxygen-custom.css             API reference theme overrides
│   ├── doxygen-theme.cfg              API reference theme configuration
│   ├── dreamballs_orbit_bound.md      DreamBalls orbit-bound derivation
│   ├── effects.md                     Per-effect reference
│   ├── hue_lut_qualification.json     Hue lookup qualification measurements
│   ├── hue_lut_qualification.md       Hue lookup qualification record
│   ├── layout_campaign.md            Phantasm layout learning campaign guide
│   ├── phantasm_circuit.svg           Phantasm circuit diagram
│   ├── profiles/                      On-device timing reports and indices
│   ├── remote_builds.md              BABUINO setup, worktree pairing and recovery
│   ├── screenshots/                   Effect gallery
│   ├── specs/                         Design contracts and qualification records
│   │   ├── README.md                                 Design specification index
│   │   ├── palette_pattern_modulation.md             Palette and pattern modulation contract
│   │   ├── phantasm_flash_layout.md                  Flash layout optimizer and qualification plan
│   │   ├── phantasm_frame_sync_spec.md               Multi-board frame synchronization
│   │   ├── phantasm_pcb_spec.md                      Phantasm carrier board contract
│   │   └── polar_preset_departures.md                Crumble and Melt preset departures
│   └── subsystems.md                  Engine subsystem reference
├── Doxyfile                    Doxygen config for the published API reference
├── package.json                npm entry points for the scripts/*.mjs tools (ESM; Node 22.18+ in 22.x or Node ≥ 24, CI pinned via tools/build_pins.py)
├── package-lock.json           Pinned dependency set behind those entry points
├── requirements/               Per-tool `*.in` sources and hashed `*.txt` locks. CI installs the locks each job needs and takes actionlint from its pinned release archive. `dev.txt` combines all but the optional `ortools.txt` and `unicorn.txt` locks for `just setup`
├── .clangd                     Checkout-local native compilation database for editor diagnostics
├── .clang-format               LLVM-derived C++ style; CI enforces it with clang-format 22
├── ruff.toml                   Python lint rules (defect classes only, no formatter) — the ci.yml lint job
├── eslint.config.mjs           JavaScript lint rules for every tracked JS file (recommended set plus counted-assertion checks) — the same job
├── .githooks/                  Staged pre-commit checks, pre-push local CI, post-commit size capture, and a reference-transaction guard keeping master fast-forward-only
├── .github/dependabot.yml      Grouped dependency updates for GitHub Actions, npm, and pip
├── .github/workflows/          ci.yml (native, WASM, format, Teensy, provenance), docs.yml (Doxygen → Pages), notify-daydream.yml (engine-ready event)
├── .github/actions/            Composite steps ci.yml and docs.yml run: pinned-doxygen (Doxygen install + theme)
├── LICENSE                     PolyForm Noncommercial 1.0.0 (engine and workbench); effects/ and core/engine/effects_legacy.h reserved
├── CONTRIBUTING.md             Landing model, gates, and the tool pins a contributor has to match
└── justfile                    Task runner: `just build` / `test` / `smoke` / `docs` / `install` (`just --list` for the rest)
```

### 9.2 daydream (web simulator)

The tree below follows the daydream revision pinned in `tools/build_pins.py`.
The documentation check verifies every tracked module under `src/` against that
revision. The [frontend development guide](https://github.com/woundedlion/daydream/blob/master/docs/development.md)
covers module ownership and local validation.

The Profiler in `tools/` reads the bundled sweep data from `profiler.json`.
The public simulator and design-tool pages retain their existing URLs.
Holosphere installs runtime assets and their provenance under `generated/`;
these outputs and the emitted binding declarations are ignored. Authored object
schemas and loader extensions live in `targets/wasm/engine_types.d.ts`; methods
and enums come from Embind. CI's `wasm` job calls every payload-returning
binding through `scripts/engine_payload_types.mjs` and fails when a payload and
its declaration disagree or a declaration matches no payload. The install exports FPS and numeric enums from the
bound module and compiles shared segment geometry to standalone JavaScript. The current shader document catalog lives under
`generated/shader/patterns/`.
Build and install the runtime assets with the Quickstart commands;
CI installs the verified engine bundle before testing and deploying the simulator.
This README and the screenshots remain mirrored from Holosphere.

<!-- docs-check: tree daydream exhaustive -->
```
├── index.html                  Main simulator page
├── favicon.svg                 Sphere-mark favicon
├── src/                        Handwritten browser modules
│   ├── app/                    Startup, lifecycle, and application state
│   │   ├── app_boot.js         Module startup, initial render, and boot-failure handling
│   │   ├── app_context.js      Shared types for application assembly
│   │   ├── app_controls.js     Global shortcuts, automated effect cycling, and app controls
│   │   ├── app_effects.js      Effect selector, switch pipeline, panel, and parameter export
│   │   ├── app_engine_controls.js Engine parameter writes, animation pause, and segment mirroring
│   │   ├── app_frame_loop.js   Guarded frame-loop startup, per-frame rendering, and recording readout
│   │   ├── app_instances.js    Driver, engine host, and live display bindings
│   │   ├── app_route_state.js  Route defaults, URL synchronization, and startup write holds
│   │   ├── app_segments.js     Segment controller, alias guard, and statistics view
│   │   ├── app_shader_documents.js Shader document controller and simulator integration
│   │   ├── app_shell.js        View panel, sidebar, and resolution selector
│   │   ├── app_teardown.js     Page-exit cleanup for listeners, panels, workers, and rendering
│   │   ├── bootstrap.js        Boot sequence, stale-module and offline-CDN remedies, and the boot-failure banner
│   │   ├── daydream.js         Simulator composition root and startup entry point
│   │   ├── frame_loop_guard.js Render-error reporting, rearming, and engine-trap teardown
│   │   ├── main.js             Simulator and Shader Workbench entry module calling bootstrap()
│   │   ├── module_load.js      WASM initialization deadline and module-load handlers
│   │   ├── render_adapter.js   Single-engine and segmented frame rendering through the driver
│   │   ├── state.js            AppState store, URL-param parsing and rounding, and the debounced URL writer
│   │   └── view_display_controls.js Fidelity, column-layout, pole LOD, and display-cap controls with startup replay
│   ├── engine/                 WASM engine ownership and display-buffer aliases
│   │   ├── display_aliases.js  Re-points the Three.js instance colours and driver.pixels at the live WASM view
│   │   ├── engine_host.js      EngineHost — main-thread engine, its pixel view, and late-bound adapter and recorder
│   │   └── workbench_bindings.js Guarded calls into the engine's shader-chain bindings and operator catalog
│   ├── renderer/               Three.js rendering, geometry, and pixel views
│   │   ├── display_caps.js     Pole-cap percentages held until the engine loads, then published as display geometry
│   │   ├── dot_detail.js       Dot mesh tessellation from display pixel count
│   │   ├── driver.js           Daydream driver, animation clock, and render orchestration
│   │   ├── driver_capture.js   Frame capture
│   │   ├── driver_context.js   WebGL context-loss and restoration handlers
│   │   ├── driver_dots.js      Instanced LED mesh assembly and lazy material creation
│   │   ├── driver_input.js     Keyboard orbit, view reset, playback and preset shortcuts
│   │   ├── driver_labels.js    Axis label placement and refresh
│   │   ├── driver_pov.js       POV sweep phase, updates and reset
│   │   ├── driver_views.js     Main and picture-in-picture display rendering
│   │   ├── frame_constants.js  Simulation FPS, slow-frame threshold, and the Phantasm lattice and dot size
│   │   ├── geometry.js         Pixel-to-spherical mapping matching the engine's pixel_to_vector, sphere radius, and LED instance transforms
│   │   ├── label_pool.js       Pooled DOM axis labels (CSS2DObject)
│   │   ├── led_dots.js         Instanced LED dot geometry and material with cull and column-fill shader
│   │   ├── pixel_view.js       Liveness test and re-fetch for the zero-copy WASM pixel view
│   │   ├── pole_lod.js         Pole LOD control binding, replayed once the engine loads
│   │   ├── pov_sweep.js        Swept two-arm POV emission and visual response model
│   │   └── presentation_clock.js Simulation and presented-frame timing
│   ├── effects/                Effect roster, sequencing, persistence, and parameters
│   │   ├── effect_apply_helpers.js Effect selection and sidebar metric readback
│   │   ├── effect_identity.js  Effect lookup by machine ID or display name
│   │   ├── effect_persistence.js URL storage and replay of engine-accepted parameters and chain snapshots
│   │   ├── effect_roster.js    Effects and display metadata per resolution, workbench effects, default effect
│   │   ├── effect_sequencing.js Effect and resolution apply pipeline with its switch/rollback transaction
│   │   ├── param_sync.js       DOM-free parameter logic: engine-to-control sync, enum choices, export blockers
│   │   ├── shader_controls.js  Shader panel control order, grouping, visibility and selector choices
│   │   └── shader_stages.js    Engine parameter grouping and stage control labels
│   ├── segments/               Worker pool, protocol, layout, and compositing
│   │   ├── module_warmer.js    Deduplicated warm-up of the WASM module graph before a pool spawn
│   │   ├── segment_compositor.js Composites per-segment worker results into the display buffer
│   │   ├── segment_controller.js SegmentController — segmented-POV worker pool, watchdogs, retries, one-frame-deep pipeline
│   │   ├── segment_layout.js   Pure segment-range math, extraction, compositing, and boundary stamps
│   │   ├── segment_policy.js   Pool spawn guard, segmented fallback, and the device-bounded segment cap
│   │   ├── segment_worker.js   Worker that renders one segment rectangle in its own WASM engine
│   │   └── worker_protocol.js  Controller/worker message typedefs, PROTOCOL_VERSION, and fault kinds
│   ├── recording/              Recording pipeline, settings, and controls
│   │   ├── recorder.js         VideoRecorder — MediaRecorder capture locked to simulation ticks, to file or memory
│   │   ├── recording_controls.js Recording panel: folder, settings, record toggle, and duration overlay
│   │   └── recording_settings.js Recording settings bound before the recorder exists and replayed into it
│   ├── ui/                     Simulator panels, sidebar, notices, and statistics
│   │   ├── apply_notice.js     Shared page notice with per-owner raise and clear
│   │   ├── deep_link_keys.js   URL parameter keys with stable folder and control segments
│   │   ├── effect_action_feedback.js Transient action feedback labels and notices
│   │   ├── effect_actions.js   Effect panel action row: Reset, Export to clipboard, and preset selection
│   │   ├── effect_gui.js       Effect panel coordinator — build, mount, per-frame sync, schema rebuild, teardown
│   │   ├── effect_panel_edits.js EffectPanelEdits — defers edit persistence until a slider gesture ends
│   │   ├── effect_panel_view.js Panel mounting, focus, and folder state kept across rebuilds
│   │   ├── effect_param_controls.js lil-gui control per parameter definition, warnings, telemetry, and stage labels
│   │   ├── effect_param_advisories.js Conservative field-fold warning bands without parameter writes
│   │   ├── effect_param_controllers.js Parameter controller roster and folder construction
│   │   ├── effect_param_values.js Per-frame sync of parameter controllers with engine values and selector states
│   │   ├── global_stats_view.js GlobalStatsView — single-engine frame time and arena usage bar
│   │   ├── gui.js              DeepLinkGUI — lil-gui wrapper deep-linking add() controls to URL params
│   │   ├── lil_gui_adapter.js  Focus, folder state, and numeric display adapters
│   │   ├── segment_stats_view.js SegmentStatsView — per-segment timing and arena table, spawn and fault states
│   │   ├── segmented_pov_controls.js Segmented POV panel: Enabled toggle, Segments slider, and bounded pool spawner
│   │   ├── sidebar.js          EffectSidebar — effect list, sort controls, and keyboard navigation
│   │   ├── sidebar_logic.js    DOM-free sidebar sorting, column balancing, navigation, and scroll-arrow state
│   │   ├── url_hydration.js    Numeric and enum validation for deep-linked controls
│   │   └── url_params.js       Deep-link parameter reads and writes with standalone fallbacks
│   ├── shared/                 Browser utilities shared by simulator and tools
│   │   ├── aria_description.js Adds or removes one ARIA description reference
│   │   ├── banner.js           Fatal-error banners, failure reporting, and the tool-page bootstrap
│   │   ├── clipboard.js        Copy with transient label feedback and copy-block wiring
│   │   ├── color.js            sRGB/linear transfer functions mirroring core/color/color_space.h
│   │   ├── copy_text.js        Clipboard API copy with a textarea fallback
│   │   ├── cpp_format.js       C++ identifier check, column fill, and float literals for code generators
│   │   ├── deadline.js         Races a promise against a timer-sourced deadline
│   │   ├── dom.js              Typed element lookup by ID, Tab-to-neighbour commits, and keyboard steps for continuous sliders
│   │   ├── download_file.js    Anchor-click blob download
│   │   ├── engine_halt.js      Halted-engine predicate from HS_MODULE_DEAD and trap errors
│   │   ├── export_params.js    Formats live parameters as a C++ PRESETS brace-init list
│   │   ├── flyout.js           Button-controlled flyout with outside-click and Escape dismissal
│   │   ├── kb_format.js        Byte count to KiB string
│   │   ├── labels.js           Kebab-case to title case
│   │   ├── layout.js           Mobile layout breakpoint shared with styles/index.css
│   │   ├── module_load_guard.js Reports entry-module load and syntax failures through the loading overlay
│   │   ├── page_lifecycle.js   Per-frame scheduler, media-query watch, and page teardown hooks
│   │   ├── pointer_drag.js     Pointer-capture drag on one element and its padding-box rect
│   │   ├── shader_parameter_rules.js Shader parameter groups, visibility, limits and numeric conversions shared by the panel and workbench
│   │   ├── slider.js           Labelled range slider with live readout, and a keyboard ARIA proxy for painted sliders
│   │   ├── url.js              Browser history URL replacement with refused-write reporting
│   │   └── wasm_build_badge.js Installed WASM build ID and timestamp for the simulator and workbench
│   ├── types/                  Browser API declarations
│   │   └── file_system_access.d.ts showSaveFilePicker declaration missing from lib.dom
│   └── workbench/              Shader, palettes, solids, Möbius, Lissajous, and branching tools
│       ├── shared.js           Three.js scene setup for tool pages and re-exported page helpers
│       ├── branching/          Spherical branch-growth tool
│       │   ├── branching_controller.js Controls, presets, and persisted settings
│       │   ├── branching_noise.js Noise mode labels and activation check
│       │   ├── branching_page.js Page module for tools/branching.html
│       │   ├── branching_params.js Parameter ranges, defaults, and authored presets
│       │   ├── branching_scene.js Preview setup and view controls
│       │   └── branching_sim.js WASM adapter for branching controls
│       ├── lissajous/          Lissajous curve tool
│       │   ├── lissajous_math.js Lissajous curves, rational-ratio matching, closing domain, and C++ export
│       │   └── lissajous_page.js Page module for tools/lissajous.html
│       ├── mobius/             Möbius transform tool
│       │   ├── mobius_page.js  Page module for tools/mobius.html
│       │   └── mobius_transforms.js Complex helpers, stereographic projection, preset generators, GLSL/C++ export
│       ├── palettes/           Palette tool
│       │   ├── hue_key_handles.js Keyboard-accessible hue key slider handles
│       │   ├── hue_key_wheel_controller.js Generative tab hue-key wheel: selection, drag, slider handles, CUSTOM handoff
│       │   ├── palette_canvas.js Gradient strip with drag-selection overlay and the RGB wave graph
│       │   ├── palette_controls.js Public palette control helpers and re-exports
│       │   ├── palette_controls/ Palette control math, V4 model, recipe state, and tab view
│       │   │   ├── math.js     Hue arithmetic, wrapping, and normalized control values
│       │   │   ├── model.js    V4 recipe typedefs and PaletteV4 enumerants
│       │   │   ├── recipe.js   Recipe-derived hue key state and custom sweep controls
│       │   │   └── view.js     Palette tabs, viewport, and URL state
│       │   ├── palette_math.js ProceduralPalette and GenerativePalette previews, recipe compile, and C++ export
│       │   ├── palette_recipe_model.js PaletteRecipeModel — generative tab's template, control readings, and custom hue keys
│       │   ├── palette_wheel.js OKLCH hue-key wheel raster, markers, labels, and key-move arithmetic
│       │   ├── palettes_page.js Page module for tools/palettes.html
│       │   ├── strip_controller.js Strip drag selection, zoom, keyboard actions, and copy feedback
│       │   ├── procedural_sliders.js Procedural tab's coefficient sliders with locked R/G/B group drags
│       │   └── strip_copy_feedback.js Selected-colour clipboard export and feedback
│       ├── shader/             Shader workbench
│       │   ├── chain_apply.js  Applies a compiled chain document and its preset to the chain engine
│       │   ├── chain_chip_drag.js Pointer drag and drop for operator chips
│       │   ├── chain_chip_element.js Operator chip and carrier-band DOM
│       │   ├── chain_document_edits.js Atomic edits to operator chains and parameters
│       │   ├── chain_document_history.js Chain undo, redo, and bypass history
│       │   ├── chain_document_legality.js Candidate operator placement and compilation checks
│       │   ├── chain_document_store.js Validated chain store, edit dispatch, and history
│       │   ├── chain_palette.js Operator palette gestures, placement, and anchor state
│       │   ├── chain_param_rows.js Inline stage controls, parameter ranges, and pending slider edits
│       │   ├── chain_planar_controls.js Planar source variants and per-preset controls
│       │   ├── chain_planar_source.js Planar source family and preset variant selection
│       │   ├── chain_pointer.js Defers blur actions while a control is pressed
│       │   ├── chain_presentation.js Carrier bands, replacement offers, and field formatting for the chain strip
│       │   ├── chain_preset_bank.js Preset order, edges, dwell, and atomic edits
│       │   ├── chain_preset_drag.js Drag gestures for reordering presets
│       │   ├── chain_preset_rail.js Preset selection, editing, and transport controls
│       │   ├── chain_preset_transport.js Preset playback, transitions, and timeline position
│       │   ├── chain_row_controls.js Inline parameter row widgets and pending edits
│       │   ├── chain_selection.js Focused and pinned operator chip selection
│       │   ├── chain_strip.js  Chain strip assembly, rendering, and event wiring
│       │   ├── chain_strip_commands.js Chain-strip editing and operator gestures
│       │   ├── chain_strip_context.js Chain-strip view state and bypass labels
│       │   ├── chain_strip_history.js Undo and redo toolbar state
│       │   ├── chain_viewport.js Shader strip scroll buttons, wheel and arrow-key scrolling
│       │   ├── shader_deeplink.js Encodes and decodes the #shader= URL hash state
│       │   ├── shader_document_edits.js Live parameter and preset edits mapped to document fields
│       │   ├── shader_document_loader.js Document loading, compilation, preview setup, and deep-link writer setup
│       │   ├── shader_document_persistence.js Clipboard and file export of the shader document
│       │   ├── shader_document_state.js Shared state for the document controller
│       │   ├── shader_documents.js Shader document controller and workbench coordination
│       │   └── shader_preset_editor.js Preset editing and playback in the shader workbench
│       └── solids/             Solids tool
│           ├── solid_build.js  WASM MeshOps orchestration: base and op-chain builds, face classes, readback
│           ├── solid_codegen.js Solid naming and C++ function generation
│           ├── solid_geometry.js Face normals, convexity, fan and geodesic tessellation, and unique edges
│           ├── solid_op_order.js Op-chain drag slots, preview positions, and committed order
│           ├── solid_op_params.js Op definitions, parameter grids, seeding, recipe parsing, and topology keys
│           ├── solid_op_rows.js DOM construction for one op-chain row
│           ├── solid_registry_codegen.js Generates the solids.h registry entry, OpStep table, and authored Recipe
│           ├── solid_render.js Builds face, vertex, edge, normal, and index-label scene objects from a mesh
│           ├── solid_saved_cards.js Saved-card DOM, safe text/thumbnail metadata, and injected restore/delete/copy/warning actions
│           ├── solid_saved_store.js Saved-solid storage, rejected backups, import merging, and thumbnail capacity
│           ├── solid_validation.js Op validation and dispatch, sacrificial-module chain validation, add-op gate, and commit queue
│           ├── solids_base_picker.js Base solid and star pattern selection and thumbnails
│           ├── solids_engine.js Solids WASM initialization and mesh build orchestration
│           ├── solids_op_gate_view.js Operation admission controls and validation feedback
│           ├── solids_ops_controller.js Operation controls, validation, and chain edits
│           ├── solids_page.js  Composition root for the solids workbench
│           ├── solids_row_drag.js Pointer drag and reordering of operation rows
│           ├── solids_saved_controller.js Save, import, restore, and delete controls
│           ├── solids_scene.js Solid scene, camera, overlays, and rendering
│           └── solids_state.js Page, scene, operation, and validation state
├── generated/                  Installed engine outputs
├── tools/                      Stable public HTML entry points, tool stylesheets, Profiler module and bundled sweep
├── styles/                     Simulator CSS, Tailwind source and self-hosted fonts
├── scripts/                    Development, validation, browser probes, and deployment
├── tests/                      Node test suites, reusable helpers, and fixtures
├── docs/                       Deployment and development guides, and mirrored screenshots
├── requirements/               Hash-locked ShellCheck and actionlint pins
├── site_manifest.txt           Repository-relative publication allowlist
├── README.md                   Mirrored from Holosphere (this file)
├── LICENSE                     Engine and effect licensing
├── LICENSE.txt                 Published copy of LICENSE served by Pages
├── package.json                npm commands and dependency versions
├── package-lock.json           Locked dependency graph
├── tsconfig.json               JavaScript typechecking and declaration roster
├── tsconfig.scripts.json       Node typecheck roster for deployment scripts
├── eslint.config.mjs           JavaScript lint configuration
├── .github/                    CI, deployment workflows, and dependency updates
├── .githooks/                  Staged checks, pre-push gates, and fast-forward guard
├── .nvmrc                      Simulator CI Node version
├── .gitattributes              Automatic text detection with LF normalization
├── .gitignore                  Local dependency and installed-output exclusions
├── node_modules/               Ignored npm dependencies
├── three.js/                   Optional ignored Three.js checkout
└── vendor/                     Optional ignored vendor assets
```

The pages' embedded import maps resolve libraries from jsdelivr, the committed default served by Pages and a fresh checkout. `npm run importmap:local` switches the page maps to vendored copies for offline development; do not commit the result. See [§7.8](#78-vendor-importmap-cdn-by-default--local-opt-in).

---

## License

This project is split-licensed: the rendering engine and the visual effects carry different terms.

**Engine and workbench — non-commercial.** The core infrastructure — the rendering engine, math, scan/raster, hardware drivers, test harness, and shader workbench, which in the Holosphere repository is everything outside `effects/` and `core/engine/effects_legacy.h` — is licensed under the [PolyForm Noncommercial License 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0/) (see [`LICENSE`](https://github.com/woundedlion/pov/blob/master/LICENSE)). You may use, modify, and distribute it for any non-commercial purpose; commercial use is not granted.

**Effects — proprietary.** The visual effects — the Holosphere repository's `effects/` and `core/engine/effects_legacy.h` sources, and their compiled form in any distributed build artifact, including the `holosphere_wasm.wasm` module daydream ships — are Copyright 2025 Gabriel Levy. All rights reserved. They are not covered by the PolyForm license — no rights to use, copy, modify, or distribute them are granted.

**Per-file notices.** Each C/C++ source carries the header `LICENSE` grants its
path: the `Required Notice` banner, or the upstream MIT notice for the listed
exceptions. `tools/license_check.py` gates these headers. Other files may carry
a notice but are ungated.
Scope is decided by the terms above and the file's location, banner or not.

**Third-party.** The engine vendors [FastNoiseLite](https://github.com/Auburn/FastNoiseLite) as `core/vendor/FastNoiseLite.h` under the MIT License (Auburn / Jordan Peck), patched in tree as recorded in `core/vendor/FastNoiseLite_config.h` (first-party). `core/math/projections.h` carries map projections derived from [PROJ](https://proj.org) under the MIT License (Frank Warmerdam, Gerald I. Evenden, Kristian Evers, Toby C Wilkinson and the PROJ contributors); it sits outside `core/vendor/` because the engine's own projections are developed alongside them in the same header, and `LICENSE` names it as an exception. The simulator generates `daydream/tools/tailwind.css` locally with its pinned Tailwind dependency, a [Tailwind CSS](https://tailwindcss.com) utility sheet (MIT, Tailwind Labs) served same-origin to the tool pages, carrying its upstream MIT banner; its preflight reset derives from [modern-normalize](https://github.com/sindresorhus/modern-normalize) (MIT, Sindre Sorhus), itself derived from normalize.css (MIT, Nicolas Gallagher and Jonathan Neal). The simulator loads the JavaScript libraries at runtime: [three.js](https://github.com/mrdoob/three.js) (MIT, three.js authors) and [lil-gui](https://github.com/georgealways/lil-gui) (MIT, George Michael Brower) come from the jsdelivr CDN at the versions pinned in `daydream/package.json`. The simulator serves Inter and JetBrains Mono (both SIL OFL 1.1) from `daydream/styles/fonts/`. See `daydream/styles/fonts.css` and `daydream/LICENSE.txt` for licensing.
