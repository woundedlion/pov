# Phantasm full-image profile for `cbe3214fd`, 2026-12-20

**All 46 effects passed the 60 ms limit.** The highest live peak rose from
57.319 ms (AshCloud) to 57.587 ms (AshCloud), leaving 2.413 ms of headroom.
Both boards together recorded 76,004 live draws, zero spills and zero reported DMA overruns.
[Download the CSV sorted by new peak](phantasm-full-image-2026-12-20-cbe3214fd.csv).

Compared with the [previous layout `26073d914`](phantasm-full-image-2026-12-20-26073d914.md),
28 peaks fell, 18 rose and 0 stayed the same.
ForkFest had the largest reduction (-2.590 ms).
AshCloud had the largest increase (+0.268 ms).
AshCloud, Filigree and CurlFlow exceeded their 0.150 ms full-sweep allowances.
The sum of natural logs of headroom in microseconds rose from 425.9583 to 426.1664.

## Live peaks by effect

Times are in milliseconds. Rows run from the largest increase to the largest reduction.
Peak Δ compares the full live maxima, new minus old. Target Δ measures the change
on the original peak frame, taking the highest new time if multiple frames tied.
The frame column identifies the new peak. The CSV also gives the old frame and p99 change.

| Effect | Old peak | New peak | Peak Δ | Target Δ | Frame | p99 | Setup | Spills | Draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| AshCloud | 57.319 | 57.587 | +0.268 | +0.194 | 906 | 56.031 | 96.751 | 0 | 966 | COM4 |
| Filigree | 55.386 | 55.605 | +0.219 | -0.246 | 601 | 55.099 | 138.095 | 0 | 1254 | COM3 |
| CurlFlow | 54.951 | 55.131 | +0.180 | -0.107 | 289 | 54.717 | 100.387 | 0 | 966 | COM3 |
| AlienOcean | 31.637 | 31.719 | +0.082 | +0.082 | 457 | 31.551 | 65.075 | 0 | 486 | COM4 |
| GSReactionDiffusion | 47.679 | 47.748 | +0.069 | -0.057 | 814 | 47.433 | 113.303 | 0 | 966 | COM4 |
| Iridescence | 48.992 | 49.049 | +0.057 | +0.057 | 899 | 48.852 | 99.466 | 0 | 966 | COM3 |
| HopfFibration | 53.609 | 53.654 | +0.045 | +0.026 | 824 | 52.084 | 2.683 | 0 | 966 | COM4 |
| MermaidSkin | 48.505 | 48.546 | +0.041 | +0.041 | 249 | 47.886 | 82.148 | 0 | 966 | COM4 |
| Fishbowl | 28.949 | 28.987 | +0.038 | +0.038 | 215 | 26.705 | 3.667 | 0 | 966 | COM4 |
| BZReactionDiffusion | 49.297 | 49.332 | +0.035 | +0.035 | 604 | 49.239 | 116.473 | 0 | 966 | COM4 |
| KaleidoscopeSmooth | 51.972 | 51.999 | +0.027 | -0.106 | 1960 | 49.758 | 85.810 | 0 | 3846 | COM4 |
| MeshFeedback | 56.887 | 56.914 | +0.027 | +0.027 | 2651 | 54.395 | 37.893 | 0 | 2902 | COM3 |
| NeuralStorm | 34.500 | 34.526 | +0.026 | +0.026 | 435 | 33.289 | 83.908 | 0 | 1158 | COM4 |
| GnomonicStars | 32.209 | 32.229 | +0.020 | +0.020 | 787 | 25.619 | 17.369 | 0 | 966 | COM4 |
| GridSpace | 35.637 | 35.650 | +0.013 | +0.013 | 413 | 34.358 | 61.610 | 0 | 966 | COM3 |
| ShapeShifter | 56.750 | 56.763 | +0.013 | +0.013 | 3582 | 53.660 | 82.546 | 0 | 4310 | COM3 |
| ChromaticLichen | 51.913 | 51.925 | +0.012 | -0.003 | 141 | 51.560 | 95.908 | 0 | 966 | COM4 |
| KaleidoscopeHexBright | 46.163 | 46.169 | +0.006 | -0.153 | 926 | 45.891 | 78.328 | 0 | 1686 | COM4 |
| KaleidoscopeFlowers | 48.093 | 48.092 | -0.001 | -0.107 | 1960 | 44.738 | 77.342 | 0 | 2774 | COM3 |
| Raymarch | 54.554 | 54.552 | -0.002 | -0.002 | 10 | 53.840 | 105.551 | 0 | 486 | COM3 |
| LiquidWindows | 44.197 | 44.193 | -0.004 | -0.004 | 259 | 43.623 | 77.115 | 0 | 966 | COM3 |
| DreamBalls | 50.847 | 50.841 | -0.006 | -0.006 | 2743 | 47.864 | 64.671 | 0 | 3206 | COM3 |
| DisplacementField | 44.303 | 44.296 | -0.007 | -0.173 | 747 | 43.514 | 20.660 | 0 | 1942 | COM4 |
| JewelMelt | 55.418 | 55.411 | -0.007 | -0.030 | 319 | 54.983 | 95.132 | 0 | 966 | COM3 |
| HyperLattice | 56.614 | 56.604 | -0.010 | -0.010 | 3209 | 48.095 | 48.753 | 0 | 4806 | COM4 |
| Comets | 32.049 | 32.030 | -0.019 | -0.019 | 647 | 27.107 | 5.904 | 0 | 1926 | COM4 |
| Millefiori | 55.668 | 55.646 | -0.022 | -0.022 | 393 | 54.990 | 95.077 | 0 | 966 | COM3 |
| RingSpin | 50.814 | 50.792 | -0.022 | -0.022 | 259 | 48.904 | 5.671 | 0 | 966 | COM4 |
| SphericalHarmonics | 12.653 | 12.631 | -0.022 | -0.043 | 1114 | 12.588 | 22.482 | 0 | 1542 | COM4 |
| Galaxies | 44.470 | 44.446 | -0.024 | -0.024 | 941 | 44.203 | 4.685 | 0 | 966 | COM3 |
| PetalFlow | 25.797 | 25.773 | -0.024 | -0.036 | 309 | 25.492 | 21.314 | 0 | 486 | COM4 |
| HankinSolids | 31.683 | 31.657 | -0.026 | -0.026 | 1907 | 28.950 | 22.942 | 0 | 2726 | COM4 |
| RiverStones | 56.960 | 56.931 | -0.029 | -0.062 | 1012 | 56.260 | 101.981 | 0 | 1686 | COM3 |
| KaleidoscopeMelt | 52.579 | 52.539 | -0.040 | -0.040 | 193 | 51.613 | 88.866 | 0 | 966 | COM3 |
| Knotwork | 56.378 | 56.329 | -0.049 | -0.049 | 2106 | 52.792 | 89.254 | 0 | 3166 | COM3 |
| MindSplatter | 52.268 | 52.216 | -0.052 | -0.052 | 1003 | 47.029 | 2.953 | 0 | 1286 | COM3 |
| GridWorms | 43.585 | 43.527 | -0.058 | -0.144 | 307 | 41.426 | 65.281 | 0 | 966 | COM3 |
| AlienBrain | 44.268 | 44.208 | -0.060 | -0.060 | 2042 | 42.478 | 73.783 | 0 | 3846 | COM3 |
| CosmicEyeball | 29.220 | 29.145 | -0.075 | -0.107 | 429 | 28.999 | 57.547 | 0 | 966 | COM4 |
| AlienCore | 39.987 | 39.866 | -0.121 | -0.326 | 381 | 39.611 | 74.396 | 0 | 966 | COM4 |
| GridWarp | 52.179 | 52.054 | -0.125 | -0.144 | 249 | 51.816 | 89.679 | 0 | 966 | COM3 |
| IslamicStars | 55.224 | 55.085 | -0.139 | -0.139 | 2481 | 46.880 | 21.527 | 0 | 4894 | COM4 |
| KaleidoscopeHexOil | 54.792 | 54.649 | -0.143 | -0.249 | 850 | 54.005 | 86.384 | 0 | 1686 | COM4 |
| MobiusGrid | 39.834 | 39.666 | -0.168 | -0.238 | 698 | 39.175 | 69.280 | 0 | 1686 | COM4 |
| Involution | 49.314 | 47.847 | -1.467 | -1.467 | 10 | 47.669 | 97.376 | 0 | 966 | COM3 |
| ForkFest | 46.031 | 43.441 | -2.590 | -2.590 | 498 | 37.531 | 7.475 | 0 | 966 | COM4 |

## Acceptance and repeat measurements

This layout shipped with a one-time exception to the regression allowances.
The original sweep remains the source of the table above. All 14 subsequent
matched comparisons of the three flagged effects stayed within 0.150 ms.
The optimizer's default limits remain unchanged.

| Effect | Full-sweep Δ ms | Matched pairs | Lowest Δ ms | Highest Δ ms |
|---|---:|---:|---:|---:|
| AshCloud | +0.268 | 6 | -0.215 | +0.112 |
| Filigree | +0.219 | 4 | -0.204 | +0.067 |
| CurlFlow | +0.180 | 4 | -0.071 | +0.050 |

Each pair used the same board and starting sequence for both images.
The boards ran opposite image orders. Direct starts omit eight tail draws.
The longer checks ran HyperLattice before AshCloud or the opening sequence
of Knotwork, CurlFlow, RiverStones and Filigree. The longer checks include
all the target draws. The same image can produce different peak frames
on successive runs.

Knotwork increased by 0.250 ms on COM4 during the opening sequence.
It fell by 0.020 ms in the corresponding COM3 check and by 0.049 ms
in the original full sweep on COM3. This additional increase is included
in the acceptance decision. All repeat slots stayed below 60 ms with
zero spills and zero reported DMA overruns.

The [paired measurements](phantasm-full-image-2026-12-20-cbe3214fd-repeats.csv) include lead-in slots,
the original log hashes and run order. A denotes the previous layout and
B denotes this layout. The values in that file are in microseconds.
A repeat pair number is local to the effect's capture series.

## Measurement

Both Teensy 4.0 boards ran standalone segment 0 at 480 RPM. Each effect retained
its board, slot and draw count. Live timing includes interrupts. The p99 uses
nearest rank. A spill exceeds the 62.5 ms display window. Setup covers construction
and the first draw, recorded separately as frame 1 and labeled `Build ms` in the CSV.
Filigree had the longest setup at 138.095 ms.
Each image has one full sweep, so small differences may vary between runs.

## Image and evidence

The boards ran a relink of `26073d914c56e9d69bde9d7a1eaa98f6a9fce1ba`.
The measured placement came from the [layout recipe](../../tools/phantasm_layout.json)
that landed in `cbe3214fd969143f26f0f4b21524876e18736d86`.
The hashes identify the captured artifacts. The local archive at
`build/layout_opt/search-c0645b363bf7/trials/isolated-0/` contains the certificate, image and raw board logs.

- HEX SHA-256 `48c1b857da9e0c9d0e5da25226998ec6a3b57dd4aaafdce2c5e2d0acbc78a407`
- ELF SHA-256 `caed53bd87931f06a19dd1de79306f69fd2336ab7546021748ac8a0edc9e06e0`
- Map SHA-256 `29b63fc16475936f88613b6dd69310c095dd7f6a5084a15e39e554dffc85416c`

| Port | Slots | Draws | Raw log SHA-256 | Upload and serial transcript SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `c7415b5bb69d5bce75235c07c5689c73cc72eb88cb979a41c61d6aa75ac944b7` | `c602a5b0ae1ba342c4dcba80e5c9dc91d39521b64c76dc53c6b9b825e2563c10` |
| COM4 | 25 | 40,462 | `5555643ee4c77711bfec4eaba11f4921b052a914e4aedc9f6c4be9f04ae8a6cd` | `d6708a90c3245e2c9223de72965dc8a2aa83427bbc9db46491881786aa6eb9c2` |
