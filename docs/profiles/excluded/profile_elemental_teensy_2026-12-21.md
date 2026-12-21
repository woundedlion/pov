# Elemental on-device profile — Phantasm trial (2026-12-21, COM4)

Elemental peaked at 56.513 ms per live draw. All 2398 live draws met the 58 ms target with both sides of each Circle reveal moving. This standalone trial leaves Elemental outside the standard 46-effect playlist.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0, 600 MHz, COM4, serial 6362390 |
| Driver | Phantasm standalone segment 0 at 480 RPM, 288×144, flywheel and DMA interrupts active |
| Release | GCC 15.2.1, `phantasm`, row 46 for 150 s after the standard playlist |
| Source | `aa51ef31dfc8a61c0e9920e49b8a5514ae8fec60`, captured local 2026-12-21 12:15 |
| Presets | Four 160-frame dwells, Circle lengths 42, 128, 128 and 128 frames, 8-pixel antialias width |
| HEX SHA-256 | `3936ac92b5e114cc345d06d60ea9d26881af345eef844b4d21d4638d75a93ace` |
| ELF SHA-256 | `cdd8f9e70fa8c6ed5e78c2e33447e69a854e60b997857c266b2c6fe0ee4cea29` |
| Log SHA-256 | `97609f60f6d579225f27e8ef71ed467ce6b5b91c08d12f140c753d03107bed2d` |

The trial passed the layout and size checks. FLASH code grew by 12,312 bytes to 1,396,016 and FLASH data decreased by four bytes to 456,528 from the [previous trial](profile_elemental_baseline_teensy_2026-12-21.md). RAM1 code used 194,552 bytes, consuming 9,216 bytes of padding. RAM1 variables stayed at 313,760 bytes, with 13,920 bytes free for the stack. RAM2 variables stayed at 520,064 bytes.

## Frame cadence

| Metric | Previous trial | Elemental |
|---|---:|---:|
| Setup including first draw | 122.487 ms | 79.711 ms |
| Mean for draws 2–1063 | 92.954 ms | 45.892 ms |
| Full-slot live mean | 92.349 ms | 45.346 ms |
| Full-slot live P99 | 120.577 ms | 55.389 ms |
| Full-slot live peak | 126.326 ms | 56.513 ms at draw 649 |
| Draws over 62.5 ms | 1295/1614 (80.24%) | 0/2398 (0.00%) |
| Reported DMA overruns | 0 | 0 |

The driver times setup separately. The full-slot tests cover different numbers of cycles. The first cycle uses the same schedule for both images.

| Preset | Hold draws | Hold peak, previous → current | Reveal draws | Circle peak, previous → current |
|---|---:|---:|---:|---:|
| 1 → 2 | 2–160 | 59.912 → 36.406 ms | 161–202 | 109.624 → 55.008 ms |
| 2 → 3 | 203–361 | 107.953 → 55.642 ms | 362–489 | 123.937 → 54.466 ms |
| 3 → 4 | 490–648 | 102.910 → 54.476 ms | 649–776 | 118.792 → 56.513 ms |
| 4 → 1 | 777–935 | 97.565 → 49.675 ms | 936–1063 | 109.064 → 48.085 ms |

README cells: peak 🟢 56.513, spilled 🟢 0/2398 (0.00%).

## Summary ranking

The 3 → 4 reveal had the highest first-cycle peak at 56.513 ms. The most expensive hold was preset 2 at 55.642 ms.

The engine fuses the authored noise and color stages, reuses column state and evaluates the moving modulation cubes only at visible taps. During preset 2 and the four reveals, the renderer interpolates along longitude near the poles. No animation frames are skipped.

A native comparison against `4655bb5cc` with identical clocks and temporal sampling covered 72 frames and 2,985,984 pixels. All samples during holds 1, 3 and 4 matched exactly. Across all phases 87.30% of pixels matched exactly. Mean absolute channel error was 0.087 on a 0–255 scale, P99 was 1.844 and the largest isolated difference was 99.54. Narrow highlights can soften near the poles.

### Daydream verification

Daydream `0c0df429` with engine `a26ab48c7` selected Elemental with four presets. The workbench reported the compiled build for preset 1 and during transition scrubbing. Against the scratch document rendered by ShaderChain at 288×144 with temporal sampling, the maximum channel difference over the 160-frame first hold was 6 out of 65,535.

On the Gram a separate Node WASM run of the first cycle averaged 10.516 ms and peaked at 18.855 ms over 1,062 live draws. With concurrent browser probes the peak reached 466.457 ms. Host scheduling and browser rendering make those timings unsuitable for predicting device cadence.

## Harness

Set `HS_PROFILE_TREE` to the clean trial checkout and `HS_TEENSY_PORT=COM4`. Run `bash tools/profile_one.sh --segment 0 Elemental 260`. The upload receipt and HEX digest matched. The log contained every draw through the next playlist entry.

The capture, receipt and image directory share the prefix `C:/work/temp/elemental-58-title`. The native comparison sampled every sixteenth frame starting at draw 1 plus draws 150, 179, 362, 430 and 490.
