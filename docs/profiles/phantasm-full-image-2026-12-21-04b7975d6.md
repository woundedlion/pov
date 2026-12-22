# Phantasm full-image profile for `04b7975d6`, 2026-12-21

**All 46 effects peaked below 60 ms.** AshCloud had the highest peak at 57.863 ms,
leaving 2.137 ms of headroom. The two boards recorded 76,004 live draws,
zero spills and zero reported DMA overruns.

Compared with the [previous qualified image](phantasm-full-image-2026-12-20-cbe3214fd.md),
20 peaks fell and 26 rose. The worst peak rose by 0.276 ms.
CurlFlow had the largest decrease (-3.840 ms).
ForkFest had the largest increase (+3.193 ms).

The [flash layout](../../tools/phantasm_layout.json) uses the previous image's
function addresses as targets and resolves conflicts for the current code.
The linker matched all 3,631 planned flash addresses. Of the 504 sections
checked for cache conflicts, 475 start at their prior addresses.
The layout change kept RAM1 code at 185,016 bytes and flash code at 1,354,992 bytes.
The comparison with `cbe3214fd` includes intervening firmware changes.

## Live timings

Rows are sorted by the highest live draw time. Times are in milliseconds.
Peak change is the new maximum minus the previous maximum for that effect.
Setup includes construction and the first draw. A spill exceeds 62.5 ms.
The [CSV](phantasm-full-image-2026-12-21-04b7975d6.csv) also compares p99 and the previous peak frame.

| Effect | Peak | Prior | Change | Peak frame | p99 | Setup | Spills/draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| AshCloud | 57.863 | 57.587 | +0.276 | 908 | 55.965 | 99.147 | 0/966 | COM4 |
| RiverStones | 57.055 | 56.931 | +0.124 | 971 | 56.365 | 104.151 | 0/1686 | COM3 |
| MeshFeedback | 56.928 | 56.914 | +0.014 | 2651 | 54.458 | 37.793 | 0/2902 | COM3 |
| ShapeShifter | 56.903 | 56.763 | +0.140 | 3580 | 54.229 | 85.397 | 0/4310 | COM3 |
| HyperLattice | 56.797 | 56.604 | +0.193 | 3209 | 48.340 | 48.460 | 0/4806 | COM4 |
| HopfFibration | 56.425 | 53.654 | +2.771 | 822 | 54.967 | 2.674 | 0/966 | COM4 |
| Filigree | 55.453 | 55.605 | -0.152 | 33 | 55.054 | 137.303 | 0/1254 | COM3 |
| JewelMelt | 55.277 | 55.411 | -0.134 | 319 | 54.794 | 92.135 | 0/966 | COM3 |
| Millefiori | 55.062 | 55.646 | -0.584 | 393 | 54.629 | 91.496 | 0/966 | COM3 |
| IslamicStars | 55.001 | 55.085 | -0.084 | 2481 | 46.905 | 21.572 | 0/4894 | COM4 |
| Raymarch | 54.609 | 54.552 | +0.057 | 10 | 53.924 | 105.344 | 0/486 | COM3 |
| Knotwork | 54.541 | 56.329 | -1.788 | 2106 | 50.386 | 85.249 | 0/3166 | COM3 |
| MindSplatter | 53.733 | 52.216 | +1.517 | 1003 | 48.787 | 2.900 | 0/1286 | COM3 |
| KaleidoscopeMelt | 52.910 | 52.539 | +0.371 | 191 | 51.845 | 87.266 | 0/966 | COM3 |
| GridWarp | 52.449 | 52.054 | +0.395 | 247 | 52.068 | 86.652 | 0/966 | COM3 |
| ChromaticLichen | 52.157 | 51.925 | +0.232 | 141 | 51.522 | 92.522 | 0/966 | COM4 |
| KaleidoscopeHexOil | 52.148 | 54.649 | -2.501 | 882 | 51.769 | 82.572 | 0/1686 | COM4 |
| CurlFlow | 51.291 | 55.131 | -3.840 | 7 | 51.101 | 90.967 | 0/966 | COM3 |
| KaleidoscopeSmooth | 51.254 | 51.999 | -0.745 | 3548 | 47.372 | 76.777 | 0/3846 | COM4 |
| DreamBalls | 50.895 | 50.841 | +0.054 | 2743 | 47.580 | 63.832 | 0/3206 | COM3 |
| RingSpin | 50.811 | 50.792 | +0.019 | 259 | 48.945 | 5.653 | 0/966 | COM4 |
| BZReactionDiffusion | 49.258 | 49.332 | -0.074 | 608 | 49.213 | 120.287 | 0/966 | COM4 |
| Iridescence | 49.095 | 49.049 | +0.046 | 309 | 48.955 | 99.285 | 0/966 | COM3 |
| MermaidSkin | 48.487 | 48.546 | -0.059 | 245 | 47.742 | 79.327 | 0/966 | COM4 |
| Involution | 47.909 | 47.847 | +0.062 | 10 | 47.519 | 96.280 | 0/966 | COM3 |
| GSReactionDiffusion | 47.684 | 47.748 | -0.064 | 816 | 47.389 | 113.941 | 0/966 | COM4 |
| KaleidoscopeFlowers | 47.585 | 48.092 | -0.507 | 1962 | 44.236 | 74.138 | 0/2774 | COM3 |
| ForkFest | 46.634 | 43.441 | +3.193 | 498 | 39.839 | 7.488 | 0/966 | COM4 |
| LiquidWindows | 46.615 | 44.193 | +2.422 | 257 | 46.096 | 79.912 | 0/966 | COM3 |
| KaleidoscopeHexBright | 45.763 | 46.169 | -0.406 | 395 | 45.266 | 74.349 | 0/1686 | COM4 |
| DisplacementField | 44.624 | 44.296 | +0.328 | 743 | 43.692 | 20.516 | 0/1942 | COM4 |
| Galaxies | 43.504 | 44.446 | -0.942 | 947 | 43.163 | 4.663 | 0/966 | COM3 |
| GridWorms | 41.480 | 43.527 | -2.047 | 303 | 39.437 | 61.905 | 0/966 | COM3 |
| AlienBrain | 40.870 | 44.208 | -3.338 | 2042 | 39.560 | 67.824 | 0/3846 | COM3 |
| AlienCore | 40.085 | 39.866 | +0.219 | 381 | 39.788 | 70.660 | 0/966 | COM4 |
| MobiusGrid | 39.676 | 39.666 | +0.010 | 700 | 39.248 | 66.450 | 0/1686 | COM4 |
| GridSpace | 35.993 | 35.650 | +0.343 | 395 | 34.565 | 57.850 | 0/966 | COM3 |
| NeuralStorm | 35.828 | 34.526 | +1.302 | 435 | 34.567 | 86.381 | 0/1158 | COM4 |
| GnomonicStars | 32.263 | 32.229 | +0.034 | 787 | 25.654 | 17.097 | 0/966 | COM4 |
| Comets | 32.017 | 32.030 | -0.013 | 647 | 27.179 | 5.452 | 0/1926 | COM4 |
| AlienOcean | 31.852 | 31.719 | +0.133 | 483 | 31.505 | 61.826 | 0/486 | COM4 |
| HankinSolids | 31.659 | 31.657 | +0.002 | 1907 | 28.958 | 22.856 | 0/2726 | COM4 |
| CosmicEyeball | 29.030 | 29.145 | -0.115 | 429 | 28.845 | 54.994 | 0/966 | COM4 |
| Fishbowl | 28.887 | 28.987 | -0.100 | 215 | 26.738 | 3.653 | 0/966 | COM4 |
| PetalFlow | 25.875 | 25.773 | +0.102 | 309 | 25.583 | 21.443 | 0/486 | COM4 |
| SphericalHarmonics | 12.612 | 12.631 | -0.019 | 1131 | 12.570 | 22.365 | 0/1542 | COM4 |

## Capture details

Both Teensy 4.0 boards ran the same Phantasm image built from `04b7975d689d1107ea4f4ac8289c47b1d4958364`.
The paired qualification selected consecutive slots at 480 RPM in standalone
segment 0. The closing build on each board confirms the last slot ended.
The local capture archive is `build/layout_opt/qualified-6658790d39ce/`.

- HEX SHA-256 `6658790d39cef339d456c554e9dfaa35ac683fa791775ec8a7a6b567f91e4979`
- ELF SHA-256 `fec529f2babffd6209daa8092caa3b45189daac36e5702743def04254a27fc84`
- MAP SHA-256 `1b797f970453e56e4f3a1fbaf18ad42d1910205f700207fa3326e8bf9f971ff1`

| Port | Slots | Draws | Log SHA-256 | Upload receipt SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `875c895e4ccab2c6e19aabe566a80f6ac98d8384c1eafa7841cbc59039fed39e` | `29583f3472b5bb4e1258abcd3316c2304957c32cfa6af96e1c37a0059d6fdc99` |
| COM4 | 25 | 40,462 | `ce21010a651e469f2c5937b722a55c63e3d2a5f9d1e2f0c66648d2ff16e39b72` | `94c41a21390d3e66f831fa2a0d12b7a3e1826b04e4e6aa1278fb4452bb130d69` |
