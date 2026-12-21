# Phantasm full-image profile for `a1d77074c`, 2026-12-20

**All 46 effects passed the 60 ms limit.** The highest live peak fell from
58.300 ms (ForkFest) to 57.589 ms (Knotwork), leaving 2.411 ms of headroom.
Both boards together recorded 76,004 live draws, zero spills and zero reported DMA overruns.
[Download the CSV sorted by new peak](phantasm-full-image-2026-12-20-a1d77074c.csv).

Compared with the [previous layout `112c36ab5`](phantasm-full-image-2026-12-20-112c36ab5.md),
24 peaks fell, 22 rose and 0 stayed the same.
ForkFest had the largest reduction (-3.503 ms).
DreamBalls had the largest increase (+0.188 ms).
Knotwork increased by 0.155 ms. This layout was accepted with a one-time 0.005 ms exception to its regression allowance.
The sum of natural logs of headroom in microseconds rose from 422.3993 to 424.2859.

## Live peaks by effect

Times are in milliseconds. Rows run from the largest increase to the largest reduction.
Peak Δ compares the full live maxima, new minus old. Target Δ measures the change
on the original peak frame, taking the highest new time if multiple frames tied.
The frame column identifies the new peak. The CSV also gives the old frame and p99 change.

| Effect | Old peak | New peak | Peak Δ | Target Δ | Frame | p99 | Setup | Spills | Draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| DreamBalls | 50.738 | 50.926 | +0.188 | +0.188 | 2743 | 47.763 | 64.708 | 0 | 3206 | COM3 |
| Knotwork | 57.434 | 57.589 | +0.155 | +0.155 | 2106 | 53.846 | 90.496 | 0 | 3166 | COM3 |
| KaleidoscopeSmooth | 51.860 | 52.010 | +0.150 | +0.150 | 1960 | 49.737 | 86.176 | 0 | 3846 | COM4 |
| AlienOcean | 31.646 | 31.755 | +0.109 | +0.109 | 457 | 31.589 | 64.960 | 0 | 486 | COM4 |
| AlienBrain | 44.200 | 44.285 | +0.085 | +0.085 | 2042 | 42.653 | 73.939 | 0 | 3846 | COM3 |
| MeshFeedback | 56.845 | 56.930 | +0.085 | +0.085 | 2651 | 54.363 | 37.881 | 0 | 2902 | COM3 |
| HopfFibration | 53.663 | 53.732 | +0.069 | +0.069 | 824 | 51.967 | 2.672 | 0 | 966 | COM4 |
| PetalFlow | 25.742 | 25.807 | +0.065 | +0.065 | 309 | 25.492 | 21.275 | 0 | 486 | COM4 |
| HankinSolids | 31.564 | 31.614 | +0.050 | +0.050 | 1907 | 28.926 | 22.890 | 0 | 2726 | COM4 |
| KaleidoscopeFlowers | 48.071 | 48.120 | +0.049 | +0.031 | 1964 | 44.984 | 77.301 | 0 | 2774 | COM3 |
| GridWorms | 43.462 | 43.503 | +0.041 | +0.016 | 307 | 41.407 | 65.325 | 0 | 966 | COM3 |
| SphericalHarmonics | 12.622 | 12.660 | +0.038 | +0.027 | 1131 | 12.589 | 22.404 | 0 | 1542 | COM4 |
| LiquidWindows | 44.255 | 44.291 | +0.036 | -0.070 | 257 | 43.627 | 77.081 | 0 | 966 | COM3 |
| MobiusGrid | 39.624 | 39.660 | +0.036 | +0.036 | 700 | 39.161 | 69.124 | 0 | 1686 | COM4 |
| AlienCore | 39.796 | 39.827 | +0.031 | -0.221 | 443 | 39.575 | 74.442 | 0 | 966 | COM4 |
| KaleidoscopeMelt | 52.519 | 52.546 | +0.027 | +0.027 | 191 | 51.623 | 89.056 | 0 | 966 | COM3 |
| HyperLattice | 56.592 | 56.616 | +0.024 | +0.024 | 3209 | 48.073 | 48.774 | 0 | 4806 | COM4 |
| RingSpin | 50.734 | 50.758 | +0.024 | +0.024 | 259 | 48.896 | 5.679 | 0 | 966 | COM4 |
| Iridescence | 48.999 | 49.007 | +0.008 | -0.073 | 311 | 48.856 | 99.153 | 0 | 966 | COM3 |
| BZReactionDiffusion | 49.299 | 49.305 | +0.006 | +0.006 | 608 | 49.253 | 116.615 | 0 | 966 | COM4 |
| JewelMelt | 55.429 | 55.434 | +0.005 | -0.055 | 317 | 54.979 | 95.127 | 0 | 966 | COM3 |
| Galaxies | 44.430 | 44.433 | +0.003 | -0.004 | 941 | 44.167 | 4.742 | 0 | 966 | COM3 |
| GSReactionDiffusion | 47.697 | 47.696 | -0.001 | -0.199 | 816 | 47.395 | 113.029 | 0 | 966 | COM4 |
| CosmicEyeball | 29.173 | 29.171 | -0.002 | -0.002 | 389 | 29.034 | 57.667 | 0 | 966 | COM4 |
| IslamicStars | 55.138 | 55.136 | -0.002 | -0.002 | 2481 | 46.902 | 21.548 | 0 | 4894 | COM4 |
| GnomonicStars | 32.225 | 32.222 | -0.003 | -0.003 | 787 | 25.641 | 17.386 | 0 | 966 | COM4 |
| GridWarp | 52.155 | 52.147 | -0.008 | -0.008 | 247 | 51.803 | 89.564 | 0 | 966 | COM3 |
| Fishbowl | 28.924 | 28.910 | -0.014 | -0.014 | 215 | 26.659 | 3.691 | 0 | 966 | COM4 |
| Comets | 32.053 | 32.025 | -0.028 | -0.028 | 647 | 27.118 | 5.986 | 0 | 1926 | COM4 |
| Raymarch | 54.571 | 54.540 | -0.031 | -0.031 | 10 | 53.828 | 105.598 | 0 | 486 | COM3 |
| NeuralStorm | 34.554 | 34.514 | -0.040 | -0.040 | 435 | 33.279 | 83.854 | 0 | 1158 | COM4 |
| MermaidSkin | 48.554 | 48.512 | -0.042 | -0.087 | 249 | 47.718 | 82.141 | 0 | 966 | COM4 |
| ChromaticLichen | 51.934 | 51.887 | -0.047 | -0.047 | 141 | 51.544 | 95.925 | 0 | 966 | COM4 |
| KaleidoscopeHexBright | 46.228 | 46.176 | -0.052 | -0.052 | 908 | 45.887 | 77.992 | 0 | 1686 | COM4 |
| CurlFlow | 55.251 | 55.181 | -0.070 | -0.070 | 289 | 54.720 | 101.707 | 0 | 966 | COM3 |
| GridSpace | 35.724 | 35.627 | -0.097 | -0.097 | 413 | 34.353 | 61.429 | 0 | 966 | COM3 |
| ShapeShifter | 56.884 | 56.779 | -0.105 | -0.196 | 3580 | 53.642 | 82.478 | 0 | 4310 | COM3 |
| DisplacementField | 44.321 | 44.183 | -0.138 | -0.144 | 741 | 43.473 | 20.667 | 0 | 1942 | COM4 |
| AshCloud | 57.701 | 57.500 | -0.201 | -0.201 | 908 | 56.001 | 96.841 | 0 | 966 | COM4 |
| RiverStones | 57.218 | 56.895 | -0.323 | -0.359 | 1012 | 56.225 | 101.946 | 0 | 1686 | COM3 |
| MindSplatter | 52.805 | 52.407 | -0.398 | -0.398 | 1003 | 46.954 | 2.968 | 0 | 1286 | COM3 |
| KaleidoscopeHexOil | 55.061 | 54.567 | -0.494 | -0.609 | 880 | 53.999 | 86.267 | 0 | 1686 | COM4 |
| Millefiori | 56.368 | 55.862 | -0.506 | -0.511 | 59 | 55.295 | 95.064 | 0 | 966 | COM3 |
| Filigree | 56.576 | 55.559 | -1.017 | -1.057 | 604 | 55.063 | 137.999 | 0 | 1254 | COM3 |
| Involution | 51.689 | 50.517 | -1.172 | -1.293 | 10 | 50.147 | 100.135 | 0 | 966 | COM3 |
| ForkFest | 58.300 | 54.797 | -3.503 | -3.503 | 498 | 46.208 | 7.463 | 0 | 966 | COM4 |

## Measurement

Both Teensy 4.0 boards ran standalone segment 0 at 480 RPM. Each effect retained
its board, slot and draw count. Live timing includes interrupts. The p99 uses
nearest rank. A spill exceeds the 62.5 ms display window. Setup covers construction
and the first draw, recorded separately as frame 1 and labeled `Build ms` in the CSV.
Filigree had the longest setup at 137.999 ms.
Each image has one full sweep, so small differences may vary between runs.

## Image and evidence

The boards ran a relink of `ffb427683d50a6343f95392b5239740ad950d348`.
The measured placement came from the [layout recipe](../../tools/phantasm_layout.json)
that landed in `a1d77074cbdbe67ff1132fb184f5b99e201e7974`.
The hashes identify the captured artifacts. The local archive at
`build/layout_opt/campaign-6f6fa84bd7cd/fusionPrior1/` contains the certificate, image and raw board logs.

- HEX SHA-256 `67100d12678af6e1cc70301eacd676cb4bd41504e70aedab59b51949f33650ca`
- ELF SHA-256 `a342e36ca66568dc20ec342f0ab081fa196cef40533a5e4f40282ba9732b0109`
- Map SHA-256 `3078430fa55e39087e7a4397cbe0317e40d71d32bdf512c3985cb0ed0018631f`

| Port | Slots | Draws | Raw log SHA-256 | Upload and serial transcript SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `d6e2ff2d067aa1cd765e3974fb9b743e246172423e0d9344d92055c4fbb4ce95` | `874f30dd72515371db9137256362cc92c7710c09da0c41ca50bc6d73cf43ab1d` |
| COM4 | 25 | 40,462 | `9cc6d4317419e62101fe2cd96956cffb7f31b0609cf035af1689b34b763ccb40` | `adc45dd684c50e931e5c6394465cd0211630f2c9a1dcc60773ac7f9cce3eba60` |
