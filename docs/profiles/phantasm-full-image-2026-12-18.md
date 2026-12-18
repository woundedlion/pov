# Phantasm full-image profile, December 18, 2026

All 46 shipping effects peaked below 60 ms. The sweep recorded 75,812 live
draws, zero spills and zero DMA overruns. HyperLattice had the highest live
peak at 59.770 ms. The layout adds zero flash and ITCM bytes compared with
its immediate parent. [CSV results](phantasm-full-image-2026-12-18.csv)

Both Teensy 4.0 boards ran the full Phantasm image at 480 RPM with standalone
segment 0 timing. COM3 covered the 21 slots from Knotwork through AlienBrain.
COM4 covered the 25 slots from IslamicStars through ForkFest. The next slot's
build marker closed each capture. Source `a08fad6805e3407cb84c29384a3aa85d94a0dbf4` and
HEX SHA-256 `a5b7b2f74849a4234e7d69924cdb31f096b421d87f3d7be8d5a5255f82a2b1ff`.
Knotwork's 186-second slot used the shipping mixture of Collapse and optimized
Crumble departures.

Deltas are against the previous full-image sweep, which used the same boards
and slot split. Its source was `683c0bf343095fcb6a3ea26b3723fff80c8a9295` and its HEX SHA-256 was
`ed71382fdee795a2991d70066e306033e5d319f4bd2c08e05b911c233a28ec79`. Live `ft` measurements include interrupt time during the draw.
Build measures construction and the first draw separately. A spill is a live
draw over the 62.5 ms display window. Percentiles use the nearest rank.

## Live peaks and deltas

| Effect | Board | Peak ms | Peak frame | Previous peak ms | Peak delta ms | p99 ms | p99 delta ms | Build ms | Spills | Draws |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HyperLattice | COM4 | 59.770 | 3209 | 59.748 | +0.022 | 52.847 | -0.011 | 48.468 | 0 | 4806 |
| HopfFibration | COM4 | 58.929 | 824 | 58.847 | +0.082 | 58.121 | +0.020 | 2.633 | 0 | 966 |
| AshCloud | COM4 | 58.636 | 409 | 61.317 | -2.681 | 56.962 | -2.136 | 97.871 | 0 | 966 |
| Involution | COM3 | 58.018 | 10 | 57.845 | +0.173 | 57.077 | +0.112 | 105.725 | 0 | 966 |
| Knotwork | COM3 | 57.913 | 2024 | 57.898 | +0.015 | 55.137 | -0.017 | 91.443 | 0 | 2974 |
| Filigree | COM3 | 57.615 | 989 | 57.520 | +0.095 | 56.996 | -0.034 | 139.098 | 0 | 1254 |
| RiverStones | COM3 | 57.033 | 1026 | 56.971 | +0.062 | 56.360 | -0.089 | 102.621 | 0 | 1686 |
| MeshFeedback | COM3 | 56.909 | 2651 | 56.922 | -0.013 | 54.373 | -0.009 | 37.877 | 0 | 2902 |
| CurlFlow | COM3 | 56.861 | 243 | 56.732 | +0.129 | 55.770 | -0.077 | 104.843 | 0 | 966 |
| ShapeShifter | COM3 | 56.696 | 3580 | 56.694 | +0.002 | 53.552 | -0.054 | 82.472 | 0 | 4310 |
| Millefiori | COM3 | 56.565 | 59 | 56.459 | +0.106 | 55.955 | +0.033 | 95.862 | 0 | 966 |
| KaleidoscopeHexOil | COM4 | 56.536 | 858 | 56.608 | -0.072 | 55.946 | +0.070 | 87.527 | 0 | 1686 |
| JewelMelt | COM3 | 55.337 | 317 | 55.322 | +0.015 | 54.837 | +0.012 | 95.163 | 0 | 966 |
| IslamicStars | COM4 | 55.137 | 2481 | 55.226 | -0.089 | 46.697 | -0.095 | 21.502 | 0 | 4894 |
| MindSplatter | COM3 | 54.963 | 1003 | 54.899 | +0.064 | 49.738 | -0.009 | 2.986 | 0 | 1286 |
| ForkFest | COM4 | 54.596 | 498 | 61.540 | -6.944 | 46.293 | -4.757 | 7.691 | 0 | 966 |
| Raymarch | COM3 | 54.550 | 10 | 54.574 | -0.024 | 53.832 | -0.022 | 105.549 | 0 | 486 |
| KaleidoscopeMelt | COM3 | 52.627 | 193 | 52.635 | -0.008 | 51.557 | +0.018 | 88.745 | 0 | 966 |
| GridWarp | COM3 | 52.440 | 249 | 52.400 | +0.040 | 51.967 | -0.153 | 89.400 | 0 | 966 |
| ChromaticLichen | COM4 | 52.362 | 141 | 52.359 | +0.003 | 51.887 | +0.044 | 95.867 | 0 | 966 |
| KaleidoscopeSmooth | COM4 | 51.557 | 1962 | 51.145 | +0.412 | 49.089 | -0.304 | 85.615 | 0 | 3846 |
| RingSpin | COM4 | 50.731 | 259 | 50.743 | -0.012 | 48.955 | -0.001 | 5.729 | 0 | 966 |
| DreamBalls | COM3 | 50.638 | 2743 | 50.657 | -0.019 | 47.581 | +0.090 | 63.960 | 0 | 3206 |
| Iridescence | COM3 | 49.381 | 899 | 49.421 | -0.040 | 49.213 | -0.010 | 99.336 | 0 | 966 |
| BZReactionDiffusion | COM4 | 49.288 | 616 | 49.261 | +0.027 | 49.246 | +0.014 | 116.593 | 0 | 966 |
| MermaidSkin | COM4 | 48.582 | 251 | 48.514 | +0.068 | 47.671 | +0.120 | 81.820 | 0 | 966 |
| GSReactionDiffusion | COM4 | 47.660 | 816 | 47.640 | +0.020 | 47.399 | +0.055 | 112.883 | 0 | 966 |
| KaleidoscopeFlowers | COM3 | 47.493 | 1960 | 47.685 | -0.192 | 44.285 | -0.035 | 76.950 | 0 | 2774 |
| KaleidoscopeHexBright | COM4 | 45.821 | 926 | 45.942 | -0.121 | 45.446 | -0.016 | 77.727 | 0 | 1686 |
| LiquidWindows | COM3 | 44.508 | 259 | 44.530 | -0.022 | 43.742 | +0.016 | 77.333 | 0 | 966 |
| Galaxies | COM3 | 44.437 | 941 | 44.471 | -0.034 | 44.181 | +0.027 | 4.664 | 0 | 966 |
| DisplacementField | COM4 | 44.110 | 745 | 44.255 | -0.145 | 43.350 | +0.066 | 20.516 | 0 | 1942 |
| AlienBrain | COM3 | 43.235 | 2042 | 43.465 | -0.230 | 41.571 | -0.053 | 73.947 | 0 | 3846 |
| GridWorms | COM3 | 42.287 | 303 | 42.303 | -0.016 | 40.348 | -0.048 | 65.099 | 0 | 966 |
| MobiusGrid | COM4 | 39.036 | 700 | 38.979 | +0.057 | 38.539 | +0.039 | 68.762 | 0 | 1686 |
| AlienOcean | COM4 | 37.206 | 303 | 36.904 | +0.302 | 37.057 | +0.257 | 74.570 | 0 | 486 |
| AlienCore | COM4 | 36.076 | 381 | 36.244 | -0.168 | 35.826 | -0.132 | 66.888 | 0 | 966 |
| GridSpace | COM3 | 35.633 | 413 | 35.642 | -0.009 | 34.341 | -0.017 | 61.812 | 0 | 966 |
| NeuralStorm | COM4 | 34.525 | 435 | 34.463 | +0.062 | 33.276 | -0.052 | 83.601 | 0 | 1158 |
| GnomonicStars | COM4 | 32.277 | 787 | 32.292 | -0.015 | 25.627 | -0.031 | 17.284 | 0 | 966 |
| Comets | COM4 | 32.011 | 647 | 32.044 | -0.033 | 27.101 | -0.002 | 5.656 | 0 | 1926 |
| HankinSolids | COM4 | 31.635 | 1907 | 31.621 | +0.014 | 28.889 | -0.027 | 22.852 | 0 | 2726 |
| CosmicEyeball | COM4 | 29.058 | 429 | 29.150 | -0.092 | 28.819 | -0.029 | 57.609 | 0 | 966 |
| Fishbowl | COM4 | 28.899 | 215 | 28.835 | +0.064 | 26.635 | +0.009 | 3.561 | 0 | 966 |
| PetalFlow | COM4 | 25.769 | 309 | 25.788 | -0.019 | 25.447 | +0.005 | 21.294 | 0 | 486 |
| SphericalHarmonics | COM4 | 12.608 | 1114 | 12.610 | -0.002 | 12.559 | -0.001 | 22.435 | 0 | 1542 |

## Matched direct-slot checks

Direct-start runs used the same full firmware and segment as the sweep. They
start at the selected effect, which can change the observed peak compared with
entering the slot from its playlist predecessor. The matched parent image was
`df1cbb4eef11ce144b6cbb53dd8deb81b3015088`.

| Effect | Board | Parent peak ms | Qualified peak ms | Spills / draws |
|---|---|---:|---:|---:|
| ForkFest | COM4 | 62.104 | 54.702 | 0/958 |
| AshCloud | COM4 | 58.400 | 58.340 | 0/958 |
| Knotwork | COM3 | 57.863 | 57.809 | 0/2974 |

ForkFest moved the block writer away from cache sets shared with midpoint work
and `powf`. The changes preserve the sizes of all allocated sections. The image
reports 183,608 bytes of RAM1 code and 216,080 bytes of free flash.

## Capture evidence

The run artifacts are in `build/prof/full-image-a08fad680/`. The wrapper selects
slots from the complete [Phantasm playlist](../../targets/Phantasm/phantasm_playlist.def).
Run [`tools/profile_sweep.sh`](../../tools/profile_sweep.sh) with `full-1` and
`full-2` from separate clean worktrees at the same revision. Pin `HS_PROFILE_TREE`
and `HS_TEENSY_PORT` for each capture.

| Artifact | SHA-256 |
|---|---|
| `full-sweep-com3.log` | `cb5a1ecb09ccb86eed1850ec4c9acc56e5a35a1191d34cd42b050f1d5d39cb35` |
| `full-sweep-com4.log` | `21dfa7dff2295640bfad83696693ee2dc9e97db65cb79568a72d0d335e3eff2e` |
| `image/firmware.elf` | `f5c3e3cf1c275ecdbed3292e8bdb645eee10578445cdf9bc27563cabbff543f6` |
| `image/firmware.map` | `80a48ee49347801aad1f2ae3ea2ee474f75440baa51c4b4a8c42738af3aad044` |
