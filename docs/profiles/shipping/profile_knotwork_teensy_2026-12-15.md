# Knotwork on-device profile — Teensy 4.0, segmented mode (2026-12-15, selective -O3)

**Preset 3, Dodeca Gothic, peaked at 45.401 ms.** Both captures of the final build had zero live spills. The slowest frame left 17.099 ms in the 62.5 ms display window. The recovery freed 5,792 bytes of ITCM and 2,848 bytes of flash code relative to the first optimized build.

## Setup

| Item | Configuration |
|---|---|
| Board | Teensy 4.0, COM3, serial 6362410, 600 MHz |
| Display | `POVSegmented<288,4,480>`, 288×144, segment 0 master, synchronized DMA and flywheel interrupts |
| Firmware | `749e44435c4ebaae26a6eb6901e1b7478d8f3dae`, GCC 15.2.1, shipping selective `-O3` on `-Os` |
| Show | 1,080 revolutions at 480 RPM, 135 seconds, authored 320-frame holds and 48-frame departures |
| Capture | 139 seconds requested, 16 frames per counter window, PC sampling off |

Captured 2026-12-15 07:54, America/Los_Angeles. The earlier run at 07:35 used the same firmware image. Both passed `parse_profile.py` validation. The indexes use the later capture.

## Frame cadence

Frame 1 took 78.271 ms to render (78.273 ms wall). The earlier capture took 78.100 ms for setup. Live render averaged 36.301 ms in the repeat. Render time excludes `canvas_buffer_wait`. A live spill exceeds 62.5 ms.

The shipping ELF assigns Knotwork 1,080 revolutions. The first 134 complete counter windows span 134.408 seconds. The comparison uses frames 2–2144 and includes transitions. The window spanning frames 2145–2160 straddles the cutoff. Its peak was 34.324 ms, so including any of those frames leaves the peak and spill count unchanged. Later capture padding is excluded.

README cells: peak 🟢 45.401 (6), spilled 🟢 0/2143 (0.00%).

README setup frame 1: 78.271 ms.

### Per-preset live peaks

All times are milliseconds. Each preset marker applies to the next draw. The last column gives the peak frame in the repeat. The December 13 report used a different 210-second show.

| Preset | Live frames | Curved `8ab7e9351` | ITCM `3735bae19` | Final 07:35 | Final 07:54 | Frame |
|---|---:|---:|---:|---:|---:|---:|
| 1 · Icosa Gothic | 2–343 | 53.448 | 40.804 | 42.941 | 43.018 | 12 |
| 2 · TruncOct Islamic | 344–710 | 50.768 | 40.905 | 41.241 | 41.192 | 543 |
| 3 · Dodeca Gothic | 711–1077 | 60.497 | 44.954 | 45.384 | 45.401 | 846 |
| 4 · TruncOct Girih | 1078–1444 | 35.804 | 31.175 | 33.495 | 33.482 | 1132 |
| 5 · Icosidodec Gothic | 1445–1811 | 47.614 | 43.029 | 41.310 | 41.281 | 1531 |
| 6 · Dodeca Baroque | 1812–2144 | 46.328 | 36.468 | 36.038 | 35.871 | 1847 |

Preset 3 improved by 15.096 ms from the curved baseline. Relative to `3735bae19`, the final repeat took 0.447 ms longer at peak. Presets 1 and 4 rose by 2.214 and 2.307 ms. Presets 5 and 6 improved by 1.748 and 0.597 ms.

## Phase-by-phase readout

### Entry and setup, frames 1–16

```text
Scope                     ms/frame   Mcycles/frame   Frame %   Calls/frame
frame                      43.9081         26.3448    100.00          1.00
  pov_preserve_half         0.1302          0.0781      0.30          0.94
  fx_shader_draw           43.4659         26.0795     98.99          1.00
    fx_prepare_column       1.3882          0.8329      3.16        144.00
  fx_prepare_frame          0.0175          0.0105      0.04          1.00
  fx_advance                0.0755          0.0453      0.17          1.00
  fx_timeline_step          0.0171          0.0103      0.04          1.00
  canvas_clear              0.0966          0.0580      0.22          1.00
  canvas_buffer_wait        0.0020          0.0012      0.00          1.00
```

Wall time ranged from 40.262 to 78.273 ms and averaged 43.908 ms.
The first window combines construction-related work on frame 1 with 15 live frames. Its average includes setup.

### Held Dodeca Gothic, frames 833–848

```text
Scope                     ms/frame   Mcycles/frame   Frame %   Calls/frame
frame                      44.2737         26.5642    100.00          1.00
  pov_preserve_half         0.1392          0.0835      0.31          1.00
  fx_shader_draw           41.8178         25.0907     94.45          1.00
    fx_prepare_column       1.6927          1.0156      3.82        144.00
  fx_prepare_frame          0.0089          0.0053      0.02          1.00
  fx_advance                2.0849          1.2510      4.71          1.00
    palette_cycle_step      1.9842          1.1905      4.48          1.00
  fx_timeline_step          0.0182          0.0109      0.04          1.00
  canvas_clear              0.0933          0.0560      0.21          1.00
  canvas_buffer_wait        0.0031          0.0018      0.01          1.00
```

Wall time ranged from 43.070 to 45.404 ms and averaged 44.273 ms.
Frame 846 set the live peak in both runs. The shader averaged 41.818 ms per frame, or 4.033 µs per segment pixel over 10,368 pixels. Palette cycling accounted for most of `fx_advance`.

### Preset 1 to 2 fade, frames 337–352

```text
Scope                     ms/frame   Mcycles/frame   Frame %   Calls/frame
frame                      11.4997          6.8998    100.00          1.00
  pov_preserve_half         0.1464          0.0879      1.27          1.00
  fx_shader_draw            9.4401          5.6641     82.09          0.94
    fx_prepare_column       1.1845          0.7107     10.30        135.00
  fx_prepare_frame          0.0199          0.0119      0.17          1.00
  fx_advance                0.0751          0.0450      0.65          1.00
  fx_timeline_step          0.0371          0.0223      0.32          1.00
  canvas_clear              0.0880          0.0528      0.77          1.00
  canvas_buffer_wait        0.0019          0.0012      0.02          1.00
```

Wall time ranged from 4.628 to 25.424 ms and averaged 11.499 ms.
Preset 2 begins at frame 344 during the collapse. The mixed-parent `fx_source_store` counter averaged 1.567 ms per frame in this window. It overlaps the foreground scopes.

### Representative holds

Each row averages a complete 16-frame hold window in the repeat. The display runs at 16 fps for every preset.

| Preset | Frames | Shader ms | Render ms |
|---|---:|---:|---:|
| 1 · Icosa Gothic | 145–160 | 41.346 | 41.775 |
| 2 · TruncOct Islamic | 513–528 | 39.393 | 39.835 |
| 3 · Dodeca Gothic | 833–848 | 41.818 | 44.271 |
| 4 · TruncOct Girih | 1249–1264 | 28.664 | 29.097 |
| 5 · Icosidodec Gothic | 1617–1632 | 37.040 | 38.483 |
| 6 · Dodeca Baroque | 1985–2000 | 33.826 | 34.288 |

## Column-ISR / DMA marshaling cost

During frames 833–848 the ISR window covered 1,000,926 µs. The inclusive wake counter contains both packing and DMA submission.

| Scope | Calls/frame | Min / mean / max µs per call | CPU share |
|---|---:|---:|---:|
| `isr_wake` | 1153.2 | 0.499 / 1.693 / 19.418 | 3.12% |
| `isr_pack` | 144.1 | 5.766 / 6.966 / 9.785 | 1.60% |
| `isr_dma_submit` | 144.1 | 0.700 / 0.936 / 7.310 | 0.21% |

## Code generation and memory

The final build keeps the 456-byte face search in ITCM and moves the sampler and strand shader to flash. The search evaluates two independent dot products at a time and resolves the opposite face once. It preserves first-face wins on ties. Lone solid strands skip height evaluation when no other strand can cross them. Layered palette lookups share one copy of the mapping logic.

Both Phantasm images passed the memory and hot-layout checks. The recovered space increases ITCM padding within the same six banks. The space for local variables remains 13,920 bytes. All sizes below are in bytes.

| Phantasm region | `3735bae19` | `749e44435` | Change |
|---|---:|---:|---:|
| RAM1 code | 180,360 | 174,568 | −5,792 |
| RAM1 variables | 313,760 | 313,760 | 0 |
| ITCM padding | 16,248 | 22,040 | +5,792 |
| RAM2 variables | 520,064 | 520,064 | 0 |
| Flash code | 1,333,184 | 1,330,336 | −2,848 |
| Flash data | 447,604 | 447,604 | 0 |
| Free flash | 241,672 | 244,744 | +3,072 |

The final profile image uses 175,032 bytes of flash code, 194,264 bytes of flash data, 19,048 bytes of RAM1 code and 314,144 bytes of RAM1 variables.

## Summary ranking

The three largest foreground costs in the peak window were `fx_shader_draw` (41.818 ms/frame), `fx_advance` (2.085 ms/frame) and `pov_preserve_half` (0.139 ms/frame). The column preparation and palette cycle counters are nested in the first two scopes.

## Caveats

The single-effect harness measures the authored show without playlist handoff. Foreground scopes include interrupt time and measurement overhead. The profile and full shipping images have different flash layouts. Timing is sensitive to placement. Moving only the strand shader back to ITCM in the final design caused 55 live spills in preset 2.

## Harness

From the clean captured revision, set `HS_PROFILE_TREE` to the checkout root and run the locked harness.

```sh
HS_TEENSY_PORT=COM3 HS_PROFILE_PC=0 bash tools/profile_one.sh Knotwork profile 139 16
```

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=Knotwork` and `HS_PROFILE_WINDOW=16`. The two captures used identical profile and Phantasm ELFs.

| Artifact | SHA-256 |
|---|---|
| Earlier log | `1b175587b1183a1c95b085a5f7011c74c481af603a3033ac164f905fb5f6d2ed` |
| Ranked log | `db3beaa897009f5ed15b7c5c2fc8a9cb8496e4869dca115506a6657a14ef20b2` |
| Profile ELF | `59843d26e9d69b88c6dac2d412264fe7aff8f93d8100667a8126fbecf548692d` |
| Phantasm ELF | `e9601555e527cb709187fe602659d111be923117d23022f7c6ab61476cca4d58` |
