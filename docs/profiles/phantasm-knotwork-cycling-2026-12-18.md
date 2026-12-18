# Knotwork cycling segues on Phantasm, December 18, 2026

The four receipt-verified captures peaked at 64.445 ms and recorded 25
spills in 12,664 live draws. The candidate exceeded the 60 ms target. The
cycling implementation is on the `codex/knotwork-cycling-segues` branch.
The [qualified full-image sweep](phantasm-full-image-2026-12-18.md) records the
shipping baseline.

## Configuration

The candidate restored the authored sequence of 12-frame eased Collapse,
80-frame Crumble and 80-frame Melt across Knotwork's 11 presets. Each preset
holds for 240 frames. The show budget through the last hold is 198 seconds.
This build retains the segmented frozen-pixel Crumble path.

Both Teensy 4.0 boards ran the same full 46-effect Phantasm image at 480 RPM.
Every run selected Knotwork at boot in standalone segment mode and closed at
the CurlFlow build marker. Setup includes construction and the first draw.
A spill is a live draw over the 62.5 ms display window. Live draw elapsed time
includes interrupt time. p99 uses nearest rank.

## Run results

| Segment | Board | Live peak ms | Peak frame | p99 ms | Setup ms | Spills/draws | Frame gaps | DMA overruns |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | COM3 | 64.445 | 2108 | 59.663 | 89.811 | 8/3166 | 0 | 0 |
| 2 | COM3 | 63.965 | 2105 | 59.573 | 90.082 | 7/3166 | 0 | 0 |
| 1 | COM4 | 63.661 | 2109 | 59.439 | 90.000 | 5/3166 | 0 | 0 |
| 3 | COM4 | 63.637 | 2106 | 59.563 | 89.667 | 5/3166 | 0 | 0 |

Segment 0 on COM3 previously peaked at 57.913 ms with a 55.137 ms p99 and
0/2,974 spills. The cycling candidate measured 64.445 ms
(+6.532 ms) with a 59.663 ms p99
(+4.526 ms). The segments recorded 0
missing scheduled draw records and 0 reported DMA overruns.

The first segment 0 and 1 runs measured 64.562 ms at frame 2108 and 63.369 ms at
frame 2107. The authored timeline puts those frames inside the
`woven-trunccubo-lobed` hold. The table uses repeat captures with complete
upload receipts for segments 0 and 1.

## Linked image

The firmware passed the memory and static cache gates. The measured placement
recipe detected a changed neighborhood around `write_block` and linked the
reference order. Compared with the qualified image, the final ELF audit found
4,118 changed flash-input records, 410 changed veneer records, two changed
gate groups and seven changed regions. Inferred owners cover all 46 effects.
This scoped capture measures Knotwork on that image.

The PlatformIO memory report shows 3,432 B more flash code and 3,080 B more
total flash bytes. RAM1 code is 183,608 B, RAM1 variables are 313,760 B, and
RAM2 variables are 520,064 B on both images.

## Capture evidence

The raw serial and upload transcripts are under
`build/prof/knotwork-cycling-352860387/`. Each upload's matching ELF, HEX and
linker map are beside its log. The captured source is `3528603878b48576ff328a239f6608450c0e112f`.

| Firmware artifact | SHA-256 |
|---|---|
| HEX | `1fdeed3811e35adaef0550ffd1df8e1e0a09386527fe825cfd904b0dc6fdf6b6` |
| ELF | `21f4e337dfd91e02383377ec94c069944b053168b513dec83b37bf25391952f6` |
| Linker map | `47bd74c693d25261fc268419f02fb87a7040f52811ca53cdebe974bd2448eba8` |

| Segment | Raw capture | Capture SHA-256 | Upload receipt SHA-256 |
|---:|---|---|---|
| 0 | `repeat-knotwork-seg0-com3.log` | `6f78ec43e8994f604752ec73e9277e6ff3858ace92c1f5cc383766a15a323ace` | `61040a0499bd3938cd6c6f100cecf021df05a565a502aa11cefee81c8bf9d8aa` |
| 1 | `repeat-knotwork-seg1-com4.log` | `709550e26c90161cdb2e906686fd796d618d1051a2abb33ceac6c291e549ecc7` | `7560e6354a3300ebb1e917edd939295f10369ba00b5f4ba140b07b17fdb2d0b7` |
| 2 | `cycling-knotwork-seg2-com3.log` | `761636ca0f7297ba1020bc05a6ad9d41e264c7dbc57bf2461fc2cb7da3e5d530` | `98de892446709d7477016c699a1902121c536505f55540085fc4b841f9e90f9d` |
| 3 | `cycling-knotwork-seg3-com4.log` | `c23ac87c542e73042e525afc53d0de3985a3eb60a6648bbeacff57af85ce4d64` | `e14c11700f628c0019926c9fce7953f452c4a435e4a0d4f5a4f7284df832be23` |
