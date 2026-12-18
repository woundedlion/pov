# Phantasm full-image profile with cycling Knotwork, 2026-12-18

Every effect peaked below 60 ms. HyperLattice had the highest peak at 59.909 ms. COM3 and COM4 ran the full
46-effect shipping build in standalone segment 0 timing at 480 RPM.
The sweep recorded 76,004 live draws, 0 spills and
0 reported DMA overruns. [CSV results](phantasm-full-image-2026-12-18-eebc717f0.csv)

The comparison is against the [previous full-image sweep with the MindSplatter and ForkFest placement](phantasm-full-image-2026-12-18-97d68bcfd.md)
from `97d68bcfd7555ea2ae7f766b1613a89ba323fdb9`, captured on the same ports with the
same playlist split. Its HEX SHA-256 was `1e6d8188556dda14b617722890f8041b3b59826403cfd2b4bf9ad338b4373b41`.
Live elapsed time includes interrupts during the draw. Setup includes
construction and the first draw. Spills are live draws over 62.5 ms. p99 uses
nearest rank.

## Knotwork segment check

Each row is a complete direct-start Knotwork slot on the exact firmware used
for the full sweep. All Collapse, Crumble and Melt departures ran at their
authored durations. The live peak covers the whole slot. The hold bound covers
scheduled frames 2010–2290, bracketing the authored `woven-trunccubo-lobed`
hold. This includes adjacent frames and guards against transition-boundary
differences. Segment-qualified runs used the CurlFlow handoff marker to close
the slot. Segment deltas are against the same segments in the
[previous cycling-layout sweep](phantasm-full-image-2026-12-18-97d68bcfd.md).
The raw captures, upload receipts and segment-results JSON are in
`build/prof/knotwork-flash-eebc717f0/`.

| Segment | Board | Whole-slot peak ms | Peak frame | Hold bound ms | Peak delta ms | p99 ms | Setup ms | Spills/draws |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | COM4 | 58.734 | 2106 | 58.734 | +0.096 | 54.810 | 87.467 | 0/3166 |
| 0 | COM3 | 58.322 | 2108 | 58.322 | -0.029 | 54.698 | 87.053 | 0/3166 |
| 1 | COM4 | 58.318 | 2109 | 58.318 | -0.307 | 54.825 | 87.356 | 0/3166 |
| 2 | COM3 | 57.997 | 2105 | 57.997 | -0.246 | 54.772 | 87.299 | 0/3166 |

## Full-image peaks and deltas

| Effect | Board | Peak ms | Peak frame | Previous peak ms | Peak delta ms | p99 ms | p99 delta ms | Build ms | Spills | Draws |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HyperLattice | COM4 | 59.909 | 3209 | 59.849 | +0.060 | 53.027 | +0.007 | 48.739 | 0 | 4806 |
| ForkFest | COM4 | 59.741 | 498 | 59.646 | +0.095 | 50.907 | -0.221 | 7.574 | 0 | 966 |
| AshCloud | COM4 | 58.407 | 409 | 60.038 | -1.631 | 57.174 | -1.592 | 97.555 | 0 | 966 |
| Knotwork | COM3 | 58.263 | 2106 | 58.473 | -0.210 | 54.848 | +0.081 | 87.293 | 0 | 3166 |
| RiverStones | COM3 | 57.335 | 1026 | 57.249 | +0.086 | 56.592 | -0.054 | 102.889 | 0 | 1686 |
| MeshFeedback | COM3 | 56.865 | 2651 | 56.923 | -0.058 | 54.375 | +0.003 | 37.934 | 0 | 2902 |
| ShapeShifter | COM3 | 56.819 | 3580 | 56.799 | +0.020 | 53.649 | +0.018 | 82.473 | 0 | 4310 |
| Filigree | COM3 | 56.546 | 602 | 56.674 | -0.128 | 56.283 | +0.019 | 139.121 | 0 | 1254 |
| Millefiori | COM3 | 56.365 | 59 | 56.294 | +0.071 | 55.697 | -0.013 | 95.530 | 0 | 966 |
| MindSplatter | COM3 | 56.185 | 1003 | 56.307 | -0.122 | 49.852 | -0.224 | 2.988 | 0 | 1286 |
| JewelMelt | COM3 | 55.497 | 319 | 55.442 | +0.055 | 54.961 | -0.021 | 95.069 | 0 | 966 |
| CurlFlow | COM3 | 55.380 | 291 | 55.202 | +0.178 | 54.793 | -0.106 | 100.947 | 0 | 966 |
| IslamicStars | COM4 | 55.203 | 2481 | 55.144 | +0.059 | 46.816 | -0.028 | 21.487 | 0 | 4894 |
| KaleidoscopeHexOil | COM4 | 54.928 | 878 | 55.103 | -0.175 | 54.374 | -0.018 | 86.250 | 0 | 1686 |
| Raymarch | COM3 | 54.527 | 10 | 54.546 | -0.019 | 53.843 | -0.023 | 105.554 | 0 | 486 |
| HopfFibration | COM4 | 53.959 | 822 | 53.953 | +0.006 | 52.501 | +0.058 | 2.724 | 0 | 966 |
| KaleidoscopeMelt | COM3 | 52.529 | 191 | 52.533 | -0.004 | 51.601 | -0.010 | 88.939 | 0 | 966 |
| GridWarp | COM3 | 52.089 | 247 | 52.148 | -0.059 | 51.825 | +0.038 | 89.434 | 0 | 966 |
| KaleidoscopeSmooth | COM4 | 51.951 | 1960 | 51.844 | +0.107 | 49.741 | +0.029 | 86.111 | 0 | 3846 |
| ChromaticLichen | COM4 | 51.937 | 143 | 51.949 | -0.012 | 51.518 | -0.067 | 95.905 | 0 | 966 |
| Involution | COM3 | 51.651 | 10 | 51.666 | -0.015 | 51.348 | +0.087 | 100.969 | 0 | 966 |
| DreamBalls | COM3 | 50.790 | 2743 | 50.819 | -0.029 | 47.792 | +0.010 | 64.447 | 0 | 3206 |
| RingSpin | COM4 | 50.749 | 259 | 50.747 | +0.002 | 48.913 | +0.019 | 5.658 | 0 | 966 |
| BZReactionDiffusion | COM4 | 49.294 | 608 | 49.305 | -0.011 | 49.244 | -0.014 | 116.496 | 0 | 966 |
| Iridescence | COM3 | 48.961 | 899 | 49.073 | -0.112 | 48.873 | +0.008 | 99.235 | 0 | 966 |
| MermaidSkin | COM4 | 48.556 | 251 | 48.529 | +0.027 | 47.858 | +0.039 | 82.262 | 0 | 966 |
| KaleidoscopeFlowers | COM3 | 48.078 | 1960 | 48.149 | -0.071 | 44.804 | +0.053 | 77.403 | 0 | 2774 |
| GSReactionDiffusion | COM4 | 47.888 | 816 | 47.641 | +0.247 | 47.429 | +0.017 | 112.840 | 0 | 966 |
| KaleidoscopeHexBright | COM4 | 46.137 | 908 | 46.207 | -0.070 | 45.930 | +0.042 | 78.080 | 0 | 1686 |
| Galaxies | COM3 | 44.464 | 941 | 44.455 | +0.009 | 44.181 | -0.017 | 4.683 | 0 | 966 |
| AlienBrain | COM3 | 44.404 | 2042 | 44.117 | +0.287 | 42.537 | +0.021 | 73.926 | 0 | 3846 |
| DisplacementField | COM4 | 44.315 | 747 | 44.256 | +0.059 | 43.525 | +0.045 | 20.593 | 0 | 1942 |
| LiquidWindows | COM3 | 44.210 | 257 | 44.247 | -0.037 | 43.603 | -0.001 | 77.093 | 0 | 966 |
| GridWorms | COM3 | 43.575 | 303 | 43.437 | +0.138 | 41.345 | -0.147 | 65.314 | 0 | 966 |
| AlienCore | COM4 | 39.855 | 443 | 39.839 | +0.016 | 39.589 | +0.017 | 74.166 | 0 | 966 |
| MobiusGrid | COM4 | 39.669 | 700 | 39.680 | -0.011 | 39.171 | -0.015 | 69.277 | 0 | 1686 |
| GridSpace | COM3 | 35.711 | 413 | 35.794 | -0.083 | 34.418 | +0.046 | 61.465 | 0 | 966 |
| NeuralStorm | COM4 | 34.511 | 435 | 34.586 | -0.075 | 33.293 | -0.010 | 83.795 | 0 | 1158 |
| GnomonicStars | COM4 | 32.206 | 787 | 32.252 | -0.046 | 25.643 | +0.032 | 17.345 | 0 | 966 |
| Comets | COM4 | 32.059 | 647 | 32.050 | +0.009 | 27.119 | +0.016 | 5.941 | 0 | 1926 |
| HankinSolids | COM4 | 31.667 | 1907 | 31.631 | +0.036 | 28.939 | +0.014 | 22.982 | 0 | 2726 |
| AlienOcean | COM4 | 31.664 | 433 | 31.778 | -0.114 | 31.586 | +0.008 | 64.863 | 0 | 486 |
| CosmicEyeball | COM4 | 29.141 | 429 | 29.199 | -0.058 | 29.001 | -0.008 | 57.729 | 0 | 966 |
| Fishbowl | COM4 | 28.887 | 215 | 28.936 | -0.049 | 26.688 | +0.004 | 3.661 | 0 | 966 |
| PetalFlow | COM4 | 25.783 | 309 | 25.804 | -0.021 | 25.534 | +0.058 | 21.238 | 0 | 486 |
| SphericalHarmonics | COM4 | 12.624 | 1110 | 12.631 | -0.007 | 12.571 | -0.020 | 22.440 | 0 | 1542 |

## Firmware and evidence

Source `eebc717f06aeec75d9e31facee02bf17e75be7a1`.
HEX SHA-256 `20ead49fd4ba25f4c719803619df0c539855c806be154f709e6355f3b98098a9`.
ELF SHA-256 `52df442d39c7cc90c5d11c5a8e39e89c383d9307b45821e7eaa92d0651de043a`.
Linker-map SHA-256 `4bffdf40f22f122b6fe56ca1cf9296cf6be162c90a85969af202b917da4f4fc2`.

The ELF used 183,600 B of `.text.itcm` and 1,354,464 B of flash code. Both had a 0 B delta. The Teensy size report recorded 183,608 B of RAM1 code, 313,760 B of RAM1 variables, and 520,064 B of RAM2 variables.

The guarded flash layouts for MindSplatter and ForkFest were kept. A further cold setup interval placed the timed shader and sampler for AshCloud at the earlier measured cache sets and within-line offsets. The ELF audit found zero ITCM byte changes from the preceding candidate and identical Knotwork, MindSplatter and ForkFest code and resolved call graphs. The direct AshCloud check on COM3 peaked at 58.293 ms on frame 409 with zero spills. Its full-show COM4 slot then peaked at 58.407 ms on the same frame. Release code revision `9c82b3a6b` independently reproduced the captured HEX, and `qualification-release-9c82b3a6b.json` verifies both captures for that build. The release planner also reproduced the layout fragments when given the same recipe through `--recipe`.

The archive is `build/prof/full-image-eebc717f0/`. It contains the full
two-board transcripts, qualification JSON and paired ELF/map/HEX artifacts.

| Port | Raw log SHA-256 | Upload and serial transcript SHA-256 |
|---|---|---|
| COM3 | `ef3adc5844e4be4bc45a81ba296010bc9d6b68e6a2fffac39c9cb856cd6cf2fe` | `8d0b22de21814d256f6374bbc6504e8acfdbc0eb4332bc8c66ce45749d59294f` |
| COM4 | `b0147da4995e46cad6f49ee97120ed2c92b65e98b89c01eb3ca6d77fb01ae6bc` | `39752272a2495e2b8dec08953520cdadb803112dc0a0a7b878aaff1b082ac284` |
