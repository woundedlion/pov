# Phantasm full-image profile for `26073d914`, 2026-12-20

**All 46 effects passed the 60 ms limit.** The highest live peak fell from
57.589 ms (Knotwork) to 57.319 ms (AshCloud), leaving 2.681 ms of headroom.
Both boards together recorded 76,004 live draws, zero spills and zero reported DMA overruns.
[Download the CSV sorted by new peak](phantasm-full-image-2026-12-20-26073d914.csv).

Compared with the [previous layout `a1d77074c`](phantasm-full-image-2026-12-20-a1d77074c.md),
28 peaks fell, 18 rose and 0 stayed the same.
ForkFest had the largest reduction (-8.766 ms).
KaleidoscopeHexOil had the largest increase (+0.225 ms).
All 46 effects met their regression allowances without exceptions.
The sum of natural logs of headroom in microseconds rose from 424.2859 to 425.9583.

## Live peaks by effect

Times are in milliseconds. Rows run from the largest increase to the largest reduction.
Peak Δ compares the full live maxima, new minus old. Target Δ measures the change
on the original peak frame, taking the highest new time if multiple frames tied.
The frame column identifies the new peak. The CSV also gives the old frame and p99 change.

| Effect | Old peak | New peak | Peak Δ | Target Δ | Frame | p99 | Setup | Spills | Draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| KaleidoscopeHexOil | 54.567 | 54.792 | +0.225 | -0.103 | 854 | 54.050 | 86.368 | 0 | 1686 | COM4 |
| MobiusGrid | 39.660 | 39.834 | +0.174 | +0.174 | 700 | 39.136 | 69.244 | 0 | 1686 | COM4 |
| AlienCore | 39.827 | 39.987 | +0.160 | -0.220 | 461 | 39.546 | 74.362 | 0 | 966 | COM4 |
| DisplacementField | 44.183 | 44.303 | +0.120 | -0.117 | 743 | 43.526 | 20.663 | 0 | 1942 | COM4 |
| IslamicStars | 55.136 | 55.224 | +0.088 | +0.088 | 2481 | 46.829 | 21.540 | 0 | 4894 | COM4 |
| GridWorms | 43.503 | 43.585 | +0.082 | -0.075 | 303 | 41.358 | 65.758 | 0 | 966 | COM3 |
| HankinSolids | 31.614 | 31.683 | +0.069 | +0.069 | 1907 | 28.992 | 22.948 | 0 | 2726 | COM4 |
| RiverStones | 56.895 | 56.960 | +0.065 | -0.125 | 1026 | 56.238 | 101.988 | 0 | 1686 | COM3 |
| RingSpin | 50.758 | 50.814 | +0.056 | +0.056 | 259 | 48.922 | 5.707 | 0 | 966 | COM4 |
| CosmicEyeball | 29.171 | 29.220 | +0.049 | -0.092 | 371 | 29.006 | 57.671 | 0 | 966 | COM4 |
| Fishbowl | 28.910 | 28.949 | +0.039 | +0.039 | 215 | 26.649 | 3.680 | 0 | 966 | COM4 |
| Galaxies | 44.433 | 44.470 | +0.037 | +0.037 | 941 | 44.191 | 4.685 | 0 | 966 | COM3 |
| KaleidoscopeMelt | 52.546 | 52.579 | +0.033 | -0.018 | 193 | 51.575 | 89.057 | 0 | 966 | COM3 |
| GridWarp | 52.147 | 52.179 | +0.032 | +0.032 | 247 | 51.795 | 89.717 | 0 | 966 | COM3 |
| ChromaticLichen | 51.887 | 51.913 | +0.026 | +0.000 | 143 | 51.585 | 95.970 | 0 | 966 | COM4 |
| Comets | 32.025 | 32.049 | +0.024 | +0.024 | 647 | 27.112 | 5.963 | 0 | 1926 | COM4 |
| Raymarch | 54.540 | 54.554 | +0.014 | +0.014 | 10 | 53.853 | 105.496 | 0 | 486 | COM3 |
| GridSpace | 35.627 | 35.637 | +0.010 | +0.010 | 413 | 34.373 | 61.398 | 0 | 966 | COM3 |
| HyperLattice | 56.616 | 56.614 | -0.002 | -0.002 | 3209 | 48.075 | 48.756 | 0 | 4806 | COM4 |
| MermaidSkin | 48.512 | 48.505 | -0.007 | -0.007 | 249 | 47.839 | 82.288 | 0 | 966 | COM4 |
| SphericalHarmonics | 12.660 | 12.653 | -0.007 | -0.057 | 1129 | 12.574 | 22.421 | 0 | 1542 | COM4 |
| BZReactionDiffusion | 49.305 | 49.297 | -0.008 | -0.008 | 608 | 49.255 | 116.464 | 0 | 966 | COM4 |
| PetalFlow | 25.807 | 25.797 | -0.010 | -0.093 | 307 | 25.486 | 21.332 | 0 | 486 | COM4 |
| GnomonicStars | 32.222 | 32.209 | -0.013 | -0.013 | 787 | 25.648 | 17.374 | 0 | 966 | COM4 |
| KaleidoscopeHexBright | 46.176 | 46.163 | -0.013 | -0.109 | 397 | 45.951 | 78.320 | 0 | 1686 | COM4 |
| NeuralStorm | 34.514 | 34.500 | -0.014 | -0.014 | 435 | 33.309 | 83.733 | 0 | 1158 | COM4 |
| Iridescence | 49.007 | 48.992 | -0.015 | -0.073 | 899 | 48.874 | 99.156 | 0 | 966 | COM3 |
| JewelMelt | 55.434 | 55.418 | -0.016 | -0.016 | 317 | 54.976 | 95.149 | 0 | 966 | COM3 |
| AlienBrain | 44.285 | 44.268 | -0.017 | -0.017 | 2042 | 42.540 | 73.791 | 0 | 3846 | COM3 |
| GSReactionDiffusion | 47.696 | 47.679 | -0.017 | -0.025 | 808 | 47.459 | 113.285 | 0 | 966 | COM4 |
| KaleidoscopeFlowers | 48.120 | 48.093 | -0.027 | -0.027 | 1964 | 44.804 | 77.300 | 0 | 2774 | COM3 |
| ShapeShifter | 56.779 | 56.750 | -0.029 | -0.036 | 3582 | 53.587 | 82.457 | 0 | 4310 | COM3 |
| KaleidoscopeSmooth | 52.010 | 51.972 | -0.038 | -0.202 | 1964 | 49.709 | 86.146 | 0 | 3846 | COM4 |
| MeshFeedback | 56.930 | 56.887 | -0.043 | -0.043 | 2651 | 54.364 | 37.886 | 0 | 2902 | COM3 |
| DreamBalls | 50.926 | 50.847 | -0.079 | -0.079 | 2743 | 47.773 | 64.691 | 0 | 3206 | COM3 |
| LiquidWindows | 44.291 | 44.197 | -0.094 | -0.100 | 259 | 43.580 | 77.120 | 0 | 966 | COM3 |
| AlienOcean | 31.755 | 31.637 | -0.118 | -0.118 | 457 | 31.581 | 65.114 | 0 | 486 | COM4 |
| HopfFibration | 53.732 | 53.609 | -0.123 | -0.178 | 822 | 51.955 | 2.677 | 0 | 966 | COM4 |
| MindSplatter | 52.407 | 52.268 | -0.139 | -0.139 | 1003 | 47.000 | 2.962 | 0 | 1286 | COM3 |
| Filigree | 55.559 | 55.386 | -0.173 | -0.239 | 603 | 55.161 | 137.972 | 0 | 1254 | COM3 |
| AshCloud | 57.500 | 57.319 | -0.181 | -0.181 | 908 | 56.003 | 96.755 | 0 | 966 | COM4 |
| Millefiori | 55.862 | 55.668 | -0.194 | -0.490 | 393 | 55.004 | 95.166 | 0 | 966 | COM3 |
| CurlFlow | 55.181 | 54.951 | -0.230 | -0.269 | 285 | 54.581 | 101.320 | 0 | 966 | COM3 |
| Involution | 50.517 | 49.314 | -1.203 | -1.203 | 10 | 48.842 | 98.704 | 0 | 966 | COM3 |
| Knotwork | 57.589 | 56.378 | -1.211 | -1.211 | 2106 | 52.754 | 89.288 | 0 | 3166 | COM3 |
| ForkFest | 54.797 | 46.031 | -8.766 | -8.766 | 498 | 39.343 | 7.437 | 0 | 966 | COM4 |

## Measurement

Both Teensy 4.0 boards ran standalone segment 0 at 480 RPM. Each effect retained
its board, slot and draw count. Live timing includes interrupts. The p99 uses
nearest rank. A spill exceeds the 62.5 ms display window. Setup covers construction
and the first draw, recorded separately as frame 1 and labeled `Build ms` in the CSV.
Filigree had the longest setup at 137.972 ms.
Each image has one full sweep, so small differences may vary between runs.

## Image and evidence

The boards ran a relink of `6e31f16ed0f61de128d7d861ba44fd0c29f11f5c`.
The measured placement came from the [layout recipe](../../tools/phantasm_layout.json)
that landed in `26073d914c56e9d69bde9d7a1eaa98f6a9fce1ba`.
The hashes identify the captured artifacts. The local archive at
`build/layout_opt/search-67100d12678a/trials/five/` contains the certificate, image and raw board logs.

- HEX SHA-256 `c0645b363bf79823b31bde167bc94725059cb9356f48e78a4f95ff89b0bc7fb7`
- ELF SHA-256 `e76151910442cd3b564ba8559a0280a554df0cdaa438d2e3f4c8d397d6f00d72`
- Map SHA-256 `587ac308310eb4947610b2825af2086ace3a0b8090a9553d474db6fd36ea2352`

| Port | Slots | Draws | Raw log SHA-256 | Upload and serial transcript SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `80ee2b9239c885269a49196fa802f094abc89d6cbcd103b8a4919ce36eb56f64` | `2cb931044a27d03029265407c849734a5ed16c787cfafe7673fcd4c0036f1f3e` |
| COM4 | 25 | 40,462 | `ad68f6051415be06db8363411e15b54f07ded9756e6ebb2b4f70d746060b56c7` | `99b3448fd3039ad3f19b2684fc7c8833e397ed8e8af1e502c45dbb5785de294f` |
