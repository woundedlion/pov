# NeuralStorm on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of Neural Storm's first standalone bench run. The raw
capture is `build/prof/neuralstorm_ship.log`. Raw log mtime 2026-12-16 11:41,
America/Los_Angeles. The capture preceded promotion to the first Phantasm slot.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, `-Os` with selective `-O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master |
| Effect | NeuralStorm at 288×144, single-entry playlist, clean source `f734e7305316220476875c96a8605caa6b12a17d` |
| Method | One 76 s acquisition, 16 draws per counter dump, default epoch, authored order and speed |
| Reproduce | From that checkout in Bash, run `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh NeuralStorm profile 76 16` |

Profile image size `FLASH: code:65680, data:250128, headers:8800`,
`RAM1: variables:313184, code:19112, padding:13656, free:178336`,
`RAM2: variables:520064, free:4224`. The counter scopes add 144 bytes of RAM1
code, 320 bytes of RAM1 variables, 1,968 bytes of flash code and 124 bytes of
flash data to the standalone profile image. The scopes compile out in
Phantasm. At the captured revision, all four Phantasm deltas were zero.

Adding the first playlist slot subsequently raised Phantasm RAM1 code
by 5,216 bytes, flash code by 15,160 bytes and flash data by 1,828 bytes.
RAM1 variables stayed at 313,760 bytes. The additional RAM1 code fit in
the same instruction banks, leaving 13,920 bytes of stack headroom.
The 47-entry image passed the size and layout gates.

Raw SHA-256 `c6328a1fd9da1734483a720ac6e70e81fd86ff6d493fa6e41ba79d4f9cb527ca`.
Profile ELF SHA-256 `f7b89fd3e45471247593543a7e050bae2ba5fa5f97df8358238ddc7af910cbd9`.
Phantasm ELF SHA-256 `47d6c7f82aabdfea65c394d1c4520a17cf8f23b0761728e888beb991f8f9753f`.

The capture passed `tools/parse_profile.py` validation with `--scope ns_trails`.
In frames 625–640, the busiest trail window, 120,116,495 root cycles at
600 MHz give 200,194.16 µs against a summed wall time of 200,195 µs.
The difference is 4.2 ppm. All 74 complete windows carry the expected effect,
resolution and frame rows. The counter epoch stayed intact.

## Frame cadence

**Peak live render was 14.011 ms on frame 714 during Mycelium.**
That leaves 48.489 ms before the 62.5 ms deadline. All four presets and
three complete transitions sustained 16 fps. Setup drew in 8.952 ms.
Across 1,135 confirmed live draws, mean render was 9.822 ms. The busiest
complete window averaged 12.619 ms per draw on frames 609–624.

README cells: peak 🟢 14.011 (4), spilled 🟢 0/1135 (0.00%).
README setup frame 1: 8.952 ms.

The opening `show(NeuralStorm)` entry uses `hs_cycle_seconds`. The
bench capture used the same duration and unmodified choreography. Four 240-frame
dwells and three 64-frame departures give 1,152 nominal frames, or 72 s
at 16 fps. This run measured a single instance without a playlist handoff.

The acquisition retained 1,193 frames over 76 s. Summing consecutive ISR
intervals places frame 1,136 at or before 71.384144 s. The next snapshot
was at 72.384407 s. The log cannot place individual draws 1,137–1,152
relative to 72 s. The largest render among those 16 draws was 10.474 ms,
so including any of them leaves the peak and spill count unchanged.
The ranked result uses frames 2–1,136. It excludes setup, the boundary
window and 41 later draws. Counter summaries use the 70 complete live
windows on frames 17–1,136 to avoid mixing in setup.

At 480 RPM each half-revolution provides 62.5 ms for one 10,368-pixel
quadrant. The field and swarm still advance across the entire sphere.
The observed display cadence was 1,120 draws over 69.998778 s in those
70 windows. The driver waits between draws. The small amount of sync
idle inside a draw is recorded in `canvas_buffer_wait` and subtracted
from per-frame render time.

## Phase-by-phase readout

The advance markers occur at frames 240, 543 and 846. Each arms a blend,
which completes on the 64th subsequent timeline tick. The completion frame
is the first draw at the new endpoint. Departure peaks include the arming
frame through the last pre-completion frame. The return marker at 1,149
lies in the excluded boundary window.

### Held preset, Mycelium, frames 609–624

```
frame                    12.619 ms   7.571 Mcyc 100.00%
  pov_preserve_half      146.71 us   88.02 kcyc  1.16% x1 146.71 us/call
  ns_render               6.941 ms   4.164 Mcyc 55.00%
    ns_trails             6.907 ms   4.144 Mcyc 54.74% x1 6907.28 us/call
  ns_advance              5.419 ms   3.251 Mcyc 42.94%
    ns_deposit           333.99 us  200.39 kcyc  2.65% x1 333.99 us/call
    ns_integrate          1.964 ms   1.179 Mcyc 15.57% x1 1964.43 us/call
    ns_steer              2.144 ms   1.287 Mcyc 16.99% x1 2144.34 us/call
    ns_population         27.46 us   16.48 kcyc  0.22% x1 27.46 us/call
    ns_field             935.09 us  561.05 kcyc  7.41% x1 935.09 us/call
  ns_timeline_step         5.96 us    3.57 kcyc  0.05% x1 5.96 us/call
  canvas_clear            86.22 us   51.73 kcyc  0.68% x1 86.22 us/call
  canvas_buffer_wait       0.15 us       91 cyc  0.00% x1 0.15 us/call
```

Wall min/avg/max was 11.742/12.618/13.459 ms. Mycelium has the largest
population at 1,920 walkers. In this window its trail batch alone took
6.907 ms, more than all five simulation stages combined. The highest
individual render came later, within the 705–720 counter window.

### Transition from Mycelium to Bioluminescence, frames 849–864

```
frame                    11.600 ms   6.960 Mcyc 100.00%
  pov_preserve_half      143.39 us   86.03 kcyc  1.24% x1 143.39 us/call
  ns_render               6.229 ms   3.737 Mcyc 53.70%
    ns_trails             6.193 ms   3.716 Mcyc 53.39% x1 6192.93 us/call
  ns_advance              5.069 ms   3.041 Mcyc 43.70%
    ns_deposit           319.13 us  191.48 kcyc  2.75% x1 319.13 us/call
    ns_integrate          1.873 ms   1.124 Mcyc 16.15% x1 1873.17 us/call
    ns_steer              2.061 ms   1.237 Mcyc 17.77% x1 2061.04 us/call
    ns_population          4.90 us    2.94 kcyc  0.04% x1 4.90 us/call
    ns_field             791.01 us  474.61 kcyc  6.82% x1 791.01 us/call
  ns_timeline_step        48.45 us   29.07 kcyc  0.42% x1 48.45 us/call
  canvas_clear            85.58 us   51.35 kcyc  0.74% x1 85.58 us/call
  canvas_buffer_wait       0.15 us       91 cyc  0.00% x1 0.15 us/call
```

Wall min/avg/max was 9.765/11.600/13.460 ms. This was the busiest
complete transition window. As the population fell, the trail batch cost
0.714 ms less than in the Mycelium window above. Timeline and preset
interpolation together took about 48 µs per draw.

### Per-preset table

Rows are ranked by mean trail cost in the 55 complete, single-preset
hold windows. The render means use the same windows. Peaks include all
confirmed frames in their respective phase, including partial windows.
The spill column combines each hold with its following departure.

| # | Preset | Walkers | Clean frames (windows) | Blended px/f | Trails ms | Render ms | Hold peak ms | Departure peak ms | Spilled | fps |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | Mycelium | 1,920 | 609–832 (14) | n/a | 6.747 | 12.324 | 14.011 | 13.668 | 0/303 | 16 |
| 1 | Neural Storm | 1,536 | 17–224 (13) | n/a | 6.141 | 10.924 | 12.377 | 12.350 | 0/302 | 16 |
| 4 | Bioluminescence | 1,376 | 913–1,136 (14) | n/a | 4.615 | 8.850 | 11.009 | outside scope | 0/227 | 16 |
| 2 | Synapse | 920 | 305–528 (14) | n/a | 3.842 | 7.074 | 8.840 | 13.271 | 0/303 | 16 |

The largest transition cost was 13.668 ms at frame 846. Synapse had
the lightest hold but its departure toward Mycelium reached 13.271 ms
at frame 606. Excluding transitions would hide that increase.

### Per-pixel figures

The direct four-tap anti-aliasing sink blends into the framebuffer without
calling `filter_blend`. The standard image provides no count of blended
pixels, so coverage, cycles per blend and scan cycles per blended pixel
are unavailable. Trail history can contribute up to six segments per
walker before culling. A segment count cannot establish pixel coverage.

## Column-ISR / DMA marshaling cost

The following rates and shares use the 70 complete live ISR intervals.
Times are minimum, mean and maximum microseconds per call.

```
isr_wake         1152.05/frame   0.462 / 1.422 / 25.270 us   2.62%
  isr_pack        144.00/frame   4.535 / 5.480 /  8.803 us   1.26%
  isr_dma_submit  144.00/frame   0.587 / 0.931 /  5.595 us   0.21%
```

- Packing one column took 5.480 µs on average. DMA submission took 0.931 µs.
- At 24 MHz the driver budgets 230 µs for asynchronous transmission of
  the 600-byte LED and black-frame pair, including framing. The column
  period is approximately 434 µs.
- The inclusive wake share leaves about 60.86 ms of foreground CPU time
  per display window. Packing and submission run inside wake. Render times
  include interrupt interference. Both holds and transitions met cadence
  without requiring a speedup. DMA completion and other interrupts have
  no separate measurements here.

## Summary ranking

Across the 70 complete live windows, the four largest individual stages
accounted for 94% of the 9.811 ms mean draw time.

1. `ns_trails` used 54.5% or 5.347 ms for history traversal, shading, projection and anti-aliased plotting.
2. `ns_steer` used 16.5% or 1.620 ms for sensing and heading updates.
3. `ns_integrate` used 15.0% or 1.469 ms for particle motion and history.
4. `ns_field` used 8.0% or 0.787 ms for diffusion, excitation and recovery.

The trail batch offers the largest opportunity if higher populations
become desirable. No comparable native or WASM timing entry was available.

## Caveats

- The cycle counter runs during interrupts. Each scope includes the interrupts that occur while it is active.
- The generic `filter_blend` counter attaches to its first caller and can mix parents. This direct path bypasses it. No per-pixel timing scopes or extra plot counts were enabled.
- Selective optimization applies to the effect's hot flash methods, field step, point route and direct anti-aliasing sink. No global optimization override, dwell compression or forced preset was used.
- The profiled checkout was clean. Only the COM3 master was measured. Other segments and handoffs between effects remain unmeasured.

## Harness

`targets/Profile/Profile.ino` wraps the effect with frame and ISR telemetry.
`just profile NeuralStorm 76` uses 32-frame dumps. To match this report's
16-frame resolution, use the locked wrapper command in Setup. Validate
the saved log with `python tools/parse_profile.py build/prof/neuralstorm_ship.log validate --scope ns_trails`
and apply the elapsed-time cutoff above before aggregating.
