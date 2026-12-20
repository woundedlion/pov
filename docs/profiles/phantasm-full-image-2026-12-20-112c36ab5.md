# Phantasm full-image profile after flash layout optimization, 2026-12-20

**All 46 effects passed the 60 ms limit.** The highest live peak fell from
59.965 ms (HyperLattice) to 58.300 ms (ForkFest), leaving 1.700 ms of
headroom. The boards recorded 76,004 live draws, zero spills and zero
reported DMA overruns. [Download all results](phantasm-full-image-2026-12-20-112c36ab5.csv).

Compared with the [previous published sweep](phantasm-full-image-2026-12-18-f57a45125.md),
30 effects had lower peaks, 15 had higher peaks and one was unchanged.
The largest reductions were HyperLattice (−3.373 ms), MindSplatter (−3.145 ms)
and Knotwork (−1.772 ms). ShapeShifter had the largest increase (+0.136 ms).
Each image has one sweep, so small differences may vary between runs.

## Live peaks by effect

Rows run from the largest increase to the largest reduction.
Deltas are new minus old in milliseconds. Each peak is the maximum over
that image's entire live run, even when the peak frame changes. Frame numbers
refer to the new image. The CSV retains the earlier `Build ms` heading for setup.

| Effect | Old peak ms | New peak ms | Peak Δ ms | Peak frame | p99 ms | p99 Δ ms | Setup ms | Spills | Draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| ShapeShifter | 56.748 | 56.884 | +0.136 | 3582 | 53.638 | +0.009 | 82.591 | 0 | 4310 | COM3 |
| Involution | 51.569 | 51.689 | +0.120 | 14 | 51.410 | +0.187 | 101.215 | 0 | 966 | COM3 |
| GridSpace | 35.627 | 35.724 | +0.097 | 413 | 34.416 | +0.062 | 61.454 | 0 | 966 | COM3 |
| CurlFlow | 55.194 | 55.251 | +0.057 | 289 | 55.046 | +0.165 | 100.852 | 0 | 966 | COM3 |
| GridWarp | 52.103 | 52.155 | +0.052 | 247 | 51.805 | +0.041 | 89.679 | 0 | 966 | COM3 |
| LiquidWindows | 44.205 | 44.255 | +0.050 | 255 | 43.623 | +0.012 | 77.087 | 0 | 966 | COM3 |
| Fishbowl | 28.886 | 28.924 | +0.038 | 215 | 26.639 | -0.057 | 3.632 | 0 | 966 | COM4 |
| JewelMelt | 55.407 | 55.429 | +0.022 | 319 | 54.966 | +0.035 | 95.085 | 0 | 966 | COM3 |
| NeuralStorm | 34.537 | 34.554 | +0.017 | 435 | 33.315 | +0.005 | 83.700 | 0 | 1158 | COM4 |
| Comets | 32.040 | 32.053 | +0.013 | 647 | 27.119 | +0.001 | 5.950 | 0 | 1926 | COM4 |
| BZReactionDiffusion | 49.290 | 49.299 | +0.009 | 608 | 49.250 | -0.001 | 116.549 | 0 | 966 | COM4 |
| Raymarch | 54.567 | 54.571 | +0.004 | 10 | 53.883 | +0.055 | 105.477 | 0 | 486 | COM3 |
| GnomonicStars | 32.222 | 32.225 | +0.003 | 787 | 25.648 | +0.030 | 17.387 | 0 | 966 | COM4 |
| KaleidoscopeMelt | 52.516 | 52.519 | +0.003 | 191 | 51.584 | +0.009 | 89.179 | 0 | 966 | COM3 |
| ChromaticLichen | 51.932 | 51.934 | +0.002 | 141 | 51.559 | +0.043 | 95.891 | 0 | 966 | COM4 |
| DisplacementField | 44.321 | 44.321 | +0.000 | 747 | 43.459 | -0.055 | 20.670 | 0 | 1942 | COM4 |
| MermaidSkin | 48.557 | 48.554 | -0.003 | 247 | 47.820 | +0.043 | 82.197 | 0 | 966 | COM4 |
| PetalFlow | 25.745 | 25.742 | -0.003 | 309 | 25.538 | +0.108 | 21.336 | 0 | 486 | COM4 |
| Filigree | 56.582 | 56.576 | -0.006 | 602 | 56.283 | +0.052 | 139.226 | 0 | 1254 | COM3 |
| RingSpin | 50.741 | 50.734 | -0.007 | 259 | 48.947 | +0.035 | 5.703 | 0 | 966 | COM4 |
| SphericalHarmonics | 12.637 | 12.622 | -0.015 | 1114 | 12.595 | +0.007 | 22.410 | 0 | 1542 | COM4 |
| KaleidoscopeFlowers | 48.095 | 48.071 | -0.024 | 1960 | 44.633 | -0.096 | 77.346 | 0 | 2774 | COM3 |
| Galaxies | 44.460 | 44.430 | -0.030 | 947 | 44.173 | -0.005 | 4.705 | 0 | 966 | COM3 |
| KaleidoscopeHexBright | 46.258 | 46.228 | -0.030 | 908 | 45.876 | -0.031 | 78.060 | 0 | 1686 | COM4 |
| Millefiori | 56.400 | 56.368 | -0.032 | 393 | 55.737 | +0.000 | 95.553 | 0 | 966 | COM3 |
| AlienBrain | 44.233 | 44.200 | -0.033 | 2042 | 42.534 | -0.014 | 73.679 | 0 | 3846 | COM3 |
| AlienCore | 39.838 | 39.796 | -0.042 | 832 | 39.592 | +0.023 | 74.246 | 0 | 966 | COM4 |
| MeshFeedback | 56.888 | 56.845 | -0.043 | 2651 | 54.376 | -0.014 | 37.875 | 0 | 2902 | COM3 |
| CosmicEyeball | 29.217 | 29.173 | -0.044 | 389 | 29.004 | +0.007 | 57.657 | 0 | 966 | COM4 |
| Iridescence | 49.045 | 48.999 | -0.046 | 899 | 48.860 | -0.017 | 99.146 | 0 | 966 | COM3 |
| DreamBalls | 50.803 | 50.738 | -0.065 | 2743 | 47.780 | +0.013 | 64.634 | 0 | 3206 | COM3 |
| AlienOcean | 31.713 | 31.646 | -0.067 | 457 | 31.589 | -0.022 | 65.032 | 0 | 486 | COM4 |
| GridWorms | 43.529 | 43.462 | -0.067 | 303 | 41.501 | +0.173 | 65.348 | 0 | 966 | COM3 |
| MobiusGrid | 39.692 | 39.624 | -0.068 | 700 | 39.159 | -0.020 | 69.018 | 0 | 1686 | COM4 |
| KaleidoscopeHexOil | 55.160 | 55.061 | -0.099 | 878 | 54.376 | -0.037 | 86.345 | 0 | 1686 | COM4 |
| IslamicStars | 55.252 | 55.138 | -0.114 | 2481 | 46.855 | +0.111 | 21.519 | 0 | 4894 | COM4 |
| HankinSolids | 31.698 | 31.564 | -0.134 | 1907 | 29.016 | +0.039 | 22.918 | 0 | 2726 | COM4 |
| RiverStones | 57.358 | 57.218 | -0.140 | 1026 | 56.609 | +0.007 | 102.829 | 0 | 1686 | COM3 |
| KaleidoscopeSmooth | 52.018 | 51.860 | -0.158 | 1960 | 49.715 | +0.048 | 86.086 | 0 | 3846 | COM4 |
| GSReactionDiffusion | 47.876 | 47.697 | -0.179 | 818 | 47.434 | +0.028 | 113.538 | 0 | 966 | COM4 |
| HopfFibration | 53.936 | 53.663 | -0.273 | 824 | 52.100 | -0.335 | 2.685 | 0 | 966 | COM4 |
| AshCloud | 58.631 | 57.701 | -0.930 | 908 | 56.148 | -1.160 | 97.603 | 0 | 966 | COM4 |
| ForkFest | 59.389 | 58.300 | -1.089 | 498 | 49.864 | -1.453 | 7.494 | 0 | 966 | COM4 |
| Knotwork | 59.206 | 57.434 | -1.772 | 2106 | 53.832 | -1.791 | 90.540 | 0 | 3166 | COM3 |
| MindSplatter | 55.950 | 52.805 | -3.145 | 1003 | 47.176 | -2.856 | 2.977 | 0 | 1286 | COM3 |
| HyperLattice | 59.965 | 56.592 | -3.373 | 3209 | 48.074 | -4.909 | 48.746 | 0 | 4806 | COM4 |

## Measurement and comparison

Both Teensy 4.0 boards ran standalone segment 0 at 480 RPM. Every effect used
the same board, slot and draw count as in `f57a45125`. Live draws include
interrupt time. The p99 uses nearest rank. A spill exceeds the 62.5 ms display
window. Frame 1 covers setup and the first draw separately. Filigree had the
longest setup at 139.226 ms with 110.763 ms of reported margin.

The optimizer used a separate control sweep whose highest peak was 59.958 ms.
Against that control the worst peak fell by 1.658 ms. Against the published
`f57a45125` sweep used above it fell by 1.665 ms.

## Image and evidence

The boards measured an experimental relink of `7ebd7de2726a582839d4d3d43d782cb7eab45bb8`.
A clean build of the [shipping recipe](../../tools/phantasm_layout.json)
at `112c36ab5eda393d5d361fe208cea9796279c9d7` reproduced the full placement manifest and the
uploaded HEX byte for byte. Qualification reused the original two-board
logs and upload receipts. The ELF and map hashes below identify the clean build.

- HEX SHA-256 `a65a5180de3b51121b4ce58463f9a340c55e671f13bb0c734b637ddc239e4c74`
- ELF SHA-256 `1c664b735e15271d41e0f6295944b95a925aa582a40a9f8bfda88ffb811d403c`
- Map SHA-256 `58ff79173e19da6a54a86d59f620837698d0f5aea7509ac4465830720397d040`

Flash code (1,354,464 B), flash data (455,532 B), RAM1 code (183,608 B),
RAM1 variables (313,760 B) and RAM2 variables (520,064 B) were unchanged
from the optimizer control.

The local archive `build/prof/full-image-112c36ab5/` contains the board logs,
upload receipts, measured images, `qualification.json`, release manifest and
build log. Its offline `report.html` compares the live traces and retains
the earlier standalone instrumentation for hotspot diagnostics.

| Port | Slots | Draws | Raw log SHA-256 | Upload and serial transcript SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `19d5f811fb80968569239db00143cc5f600d0fc8c064cd430f7d8df0d2f478ac` | `53b7954b73fbc946d00f7ad6bb839bd5503c0e2d008fdaf9129025817d2ab6bd` |
| COM4 | 25 | 40,462 | `c70330ea2c67f3e62556fdee34e752cc3af13bd6c5c08493690ab4a2488e382f` | `4800c080db562ea96162e02fb73627438c8b6ebaf4fdaf4d4a7bfdca017adbdf` |
