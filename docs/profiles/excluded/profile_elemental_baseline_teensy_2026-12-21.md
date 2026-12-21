# Elemental on-device profile — Phantasm trial (2026-12-21, COM4)

The optimized engine preserved all four authored Circle reveals. It reduced the peak draw by 17.4% and the mean across the same first-cycle draws by 13.2%. At the time of this trial, most draws missed the display window. See the [subsequent Elemental profile](profile_elemental_teensy_2026-12-21.md) for the current results.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Driver | Phantasm standalone segment 0, 288×144 canvas, 480 RPM, flywheel and DMA interrupts active |
| Image | Release `phantasm` build, GCC 15.2.1, selective hot-code optimization |
| Trial slot | ElementalCircle at row 46, 150 s, four unchanged preset dwells and moving Circle reveals with an 8-pixel antialias width |
| Baseline source | `7af43fb534848a48b8245592f6ef4f64e56dfb3e`, captured local 2026-12-21 10:45 |
| Optimized source | `146fe6c1a121bafc213261966584720c6fb1acb9`, captured local 2026-12-21 10:54 |
| Optimization | Use the two closed-form Rossby-Haurwitz harmonics and cache the gamut lookup table in RAM. Keep the temporal Lab palette cache to fit both reveal endpoints. |

| Artifact SHA-256 | Baseline | Optimized |
|---|---|---|
| HEX | `656dba7babc9b1c5470be265ef3f07f080122c54d6b4b97581469afada93faaf` | `b83c5704d0e5eba15ba7244050f9ef6c990a5d934659ea5d1a3917976cda277d` |
| ELF | `c6d0a1e7ab0075d91b8a736686d308de3fefc9e816d428b8b05645b07dc7b203` | `db89a1ec64fc727c243e719065bed7be5b5e219795b86cd0bfbb07b5f48a8224` |
| Raw log | `ec423f3acd3f47ec97e1aa943385c63405397cbeec489b5319a9be9e31699251` | `dfb0d8e44fc860d1e7509de1260c5682392a160c8ac34d992b68daa991408843` |

The size and layout gate passed for both Phantasm images. FLASH code grew from 1,380,680 to 1,383,704 bytes. FLASH data stayed at 456,532 bytes, RAM1 at 313,760 bytes of variables and 185,336 bytes of code, and RAM2 at 520,064 bytes of variables.

## Frame cadence

| Measurement | Baseline | Optimized |
|---|---:|---:|
| Setup, build plus first draw | 132.310 ms | 122.487 ms |
| Mean, first complete preset cycle, draws 2–1063 | 107.090 ms | 92.954 ms |
| Mean, full slot | 103.760 ms | 92.349 ms |
| P99, full slot | 144.273 ms | 120.577 ms |
| Peak, full slot | 152.853 ms at draw 430 | 126.326 ms at draw 1490 |
| Draws over the 62.5 ms window | 1442/1442 (100.00%) | 1295/1614 (80.24%) |
| Reported DMA overruns | 0 | 0 |

Setup is measured separately. Faster rendering fits more draws into the same 150 s slot, so the full-slot statistics include different portions of the next cycle. Both captures contain every numbered draw through the following playlist entry. The first-cycle ranges below follow the authored preset schedule.

| Preset and outgoing Circle | Hold draws | Hold peak, baseline → optimized | Reveal draws | Reveal peak, baseline → optimized |
|---|---:|---:|---:|---:|
| 1 → 2 | 2–160 | 66.277 → 59.912 ms | 161–202 | 134.330 → 109.624 ms |
| 2 → 3 | 203–361 | 120.564 → 107.953 ms | 362–489 | 152.853 → 123.937 ms |
| 3 → 4 | 490–648 | 112.867 → 102.910 ms | 649–776 | 146.506 → 118.792 ms |
| 4 → 1 | 777–935 | 107.797 → 97.565 ms | 936–1063 | 130.394 → 109.064 ms |

README cells: peak 🔴 126.326, spilled 🔴 1295/1614 (80.24%).

## Summary ranking

The first-cycle 2 → 3 reveal remained the slowest phase. The first preset's hold met the display window on every draw after tuning. The release telemetry records whole draws, so it cannot isolate the contributions of the Rossby-Haurwitz and gamut changes.

## Harness

Pin `HS_PROFILE_TREE` to the respective clean trial checkout and set `HS_TEENSY_PORT=COM4`. Run `bash tools/profile_one.sh --segment 0 ElementalCircle 260`. The capture ends when the next playlist row builds. `parse_phantasm_profile.py` and the upload receipt checks in `qualify_phantasm.py` verified both runs.

Raw captures and upload receipts are under `C:/work/temp` with prefixes `elemental-circle-full-cycle-com4-20261221` and `elemental-circle-optimized-com4-20261221`. The corresponding `_image` folders contain the ELF, HEX and map.
