# Phantasm full-image profile after the Knotwork gap fix, 2026-12-18

All 46 effects peaked below 60 ms. HyperLattice had the highest peak at 59.965 ms.
The two boards recorded 76,004 live draws, 0 spills and 0 reported DMA overruns. [CSV results](phantasm-full-image-2026-12-18-f57a45125.csv)

Both Teensy 4.0 boards ran the same shipping image at 480 RPM in standalone
segment 0 mode. Each effect used the same board and slot order as the
[previous full sweep](phantasm-full-image-2026-12-18-eebc717f0.md). Peaks and p99 include interrupt time.
Setup covers construction and the first draw, separately from the live frames.
A spill is a draw over 62.5 ms. The p99 calculation uses nearest rank.
One run per image cannot establish whether small deltas are repeatable.

## Knotwork

Knotwork peaked at 59.206 ms on frame 2106.
Its previous peak was 58.263 ms.
The gap fix skips fully transparent palette hits when the three-layer buffer
would otherwise overflow. The ITCM section and all 422 audited flash veneers
match the previous build byte for byte. The flash placement changes are
confined to Knotwork. The only other code-section change is the address of
the same `basis` label in Filigree registration.

These scheduled frame windows bracket the presets and include nearby frames.

| Window | Frames | Peak ms | Prior ms | Change ms |
|---|---:|---:|---:|---:|
| Truncated tetrahedron, Roundover | 253–490 | 43.493 | 43.316 | +0.177 |
| Woven truncated cuboctahedron, lobed | 2010–2290 | 59.206 | 58.263 | +0.943 |

## Full-image peaks and deltas

| Effect | Board | Peak ms | Peak frame | Previous peak ms | Peak delta ms | p99 ms | p99 delta ms | Build ms | Spills | Draws | Prior spills |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HyperLattice | COM4 | 59.965 | 3209 | 59.909 | +0.056 | 52.983 | -0.044 | 48.768 | 0 | 4806 | 0 |
| ForkFest | COM4 | 59.389 | 498 | 59.741 | -0.352 | 51.317 | +0.410 | 7.479 | 0 | 966 | 0 |
| Knotwork | COM3 | 59.206 | 2106 | 58.263 | +0.943 | 55.623 | +0.775 | 88.446 | 0 | 3166 | 0 |
| AshCloud | COM4 | 58.631 | 409 | 58.407 | +0.224 | 57.308 | +0.134 | 97.560 | 0 | 966 | 0 |
| RiverStones | COM3 | 57.358 | 1026 | 57.335 | +0.023 | 56.602 | +0.010 | 102.850 | 0 | 1686 | 0 |
| MeshFeedback | COM3 | 56.888 | 2651 | 56.865 | +0.023 | 54.390 | +0.015 | 37.870 | 0 | 2902 | 0 |
| ShapeShifter | COM3 | 56.748 | 3582 | 56.819 | -0.071 | 53.629 | -0.020 | 82.489 | 0 | 4310 | 0 |
| Filigree | COM3 | 56.582 | 602 | 56.546 | +0.036 | 56.231 | -0.052 | 138.941 | 0 | 1254 | 0 |
| Millefiori | COM3 | 56.400 | 391 | 56.365 | +0.035 | 55.737 | +0.040 | 95.573 | 0 | 966 | 0 |
| MindSplatter | COM3 | 55.950 | 1003 | 56.185 | -0.235 | 50.032 | +0.180 | 3.018 | 0 | 1286 | 0 |
| JewelMelt | COM3 | 55.407 | 319 | 55.497 | -0.090 | 54.931 | -0.030 | 95.088 | 0 | 966 | 0 |
| IslamicStars | COM4 | 55.252 | 2481 | 55.203 | +0.049 | 46.744 | -0.072 | 21.476 | 0 | 4894 | 0 |
| CurlFlow | COM3 | 55.194 | 265 | 55.380 | -0.186 | 54.881 | +0.088 | 101.739 | 0 | 966 | 0 |
| KaleidoscopeHexOil | COM4 | 55.160 | 854 | 54.928 | +0.232 | 54.413 | +0.039 | 86.251 | 0 | 1686 | 0 |
| Raymarch | COM3 | 54.567 | 10 | 54.527 | +0.040 | 53.828 | -0.015 | 105.563 | 0 | 486 | 0 |
| HopfFibration | COM4 | 53.936 | 822 | 53.959 | -0.023 | 52.435 | -0.066 | 2.689 | 0 | 966 | 0 |
| KaleidoscopeMelt | COM3 | 52.516 | 191 | 52.529 | -0.013 | 51.575 | -0.026 | 89.007 | 0 | 966 | 0 |
| GridWarp | COM3 | 52.103 | 259 | 52.089 | +0.014 | 51.764 | -0.061 | 89.576 | 0 | 966 | 0 |
| KaleidoscopeSmooth | COM4 | 52.018 | 1960 | 51.951 | +0.067 | 49.667 | -0.074 | 86.001 | 0 | 3846 | 0 |
| ChromaticLichen | COM4 | 51.932 | 143 | 51.937 | -0.005 | 51.516 | -0.002 | 95.914 | 0 | 966 | 0 |
| Involution | COM3 | 51.569 | 16 | 51.651 | -0.082 | 51.223 | -0.125 | 101.279 | 0 | 966 | 0 |
| DreamBalls | COM3 | 50.803 | 2743 | 50.790 | +0.013 | 47.767 | -0.025 | 64.554 | 0 | 3206 | 0 |
| RingSpin | COM4 | 50.741 | 259 | 50.749 | -0.008 | 48.912 | -0.001 | 5.725 | 0 | 966 | 0 |
| BZReactionDiffusion | COM4 | 49.290 | 604 | 49.294 | -0.004 | 49.251 | +0.007 | 116.559 | 0 | 966 | 0 |
| Iridescence | COM3 | 49.045 | 311 | 48.961 | +0.084 | 48.877 | +0.004 | 99.125 | 0 | 966 | 0 |
| MermaidSkin | COM4 | 48.557 | 247 | 48.556 | +0.001 | 47.777 | -0.081 | 82.195 | 0 | 966 | 0 |
| KaleidoscopeFlowers | COM3 | 48.095 | 1964 | 48.078 | +0.017 | 44.729 | -0.075 | 77.298 | 0 | 2774 | 0 |
| GSReactionDiffusion | COM4 | 47.876 | 816 | 47.888 | -0.012 | 47.406 | -0.023 | 112.813 | 0 | 966 | 0 |
| KaleidoscopeHexBright | COM4 | 46.258 | 395 | 46.137 | +0.121 | 45.907 | -0.023 | 78.157 | 0 | 1686 | 0 |
| Galaxies | COM3 | 44.460 | 947 | 44.464 | -0.004 | 44.178 | -0.003 | 4.684 | 0 | 966 | 0 |
| DisplacementField | COM4 | 44.321 | 745 | 44.315 | +0.006 | 43.514 | -0.011 | 20.656 | 0 | 1942 | 0 |
| AlienBrain | COM3 | 44.233 | 2042 | 44.404 | -0.171 | 42.548 | +0.011 | 73.812 | 0 | 3846 | 0 |
| LiquidWindows | COM3 | 44.205 | 259 | 44.210 | -0.005 | 43.611 | +0.008 | 77.048 | 0 | 966 | 0 |
| GridWorms | COM3 | 43.529 | 303 | 43.575 | -0.046 | 41.328 | -0.017 | 65.210 | 0 | 966 | 0 |
| AlienCore | COM4 | 39.838 | 461 | 39.855 | -0.017 | 39.569 | -0.020 | 74.273 | 0 | 966 | 0 |
| MobiusGrid | COM4 | 39.692 | 700 | 39.669 | +0.023 | 39.179 | +0.008 | 69.089 | 0 | 1686 | 0 |
| GridSpace | COM3 | 35.627 | 413 | 35.711 | -0.084 | 34.354 | -0.064 | 61.474 | 0 | 966 | 0 |
| NeuralStorm | COM4 | 34.537 | 435 | 34.511 | +0.026 | 33.310 | +0.017 | 83.818 | 0 | 1158 | 0 |
| GnomonicStars | COM4 | 32.222 | 787 | 32.206 | +0.016 | 25.618 | -0.025 | 17.364 | 0 | 966 | 0 |
| Comets | COM4 | 32.040 | 647 | 32.059 | -0.019 | 27.118 | -0.001 | 5.973 | 0 | 1926 | 0 |
| AlienOcean | COM4 | 31.713 | 457 | 31.664 | +0.049 | 31.611 | +0.025 | 64.940 | 0 | 486 | 0 |
| HankinSolids | COM4 | 31.698 | 1907 | 31.667 | +0.031 | 28.977 | +0.038 | 22.873 | 0 | 2726 | 0 |
| CosmicEyeball | COM4 | 29.217 | 429 | 29.141 | +0.076 | 28.997 | -0.004 | 57.622 | 0 | 966 | 0 |
| Fishbowl | COM4 | 28.886 | 215 | 28.887 | -0.001 | 26.696 | +0.008 | 3.660 | 0 | 966 | 0 |
| PetalFlow | COM4 | 25.745 | 309 | 25.783 | -0.038 | 25.430 | -0.104 | 21.315 | 0 | 486 | 0 |
| SphericalHarmonics | COM4 | 12.637 | 1114 | 12.624 | +0.013 | 12.588 | +0.017 | 22.431 | 0 | 1542 | 0 |

## Firmware and evidence

Source `f57a4512586af8f0a7e9484aac70eab360fd43af`.
Previous source `eebc717f06aeec75d9e31facee02bf17e75be7a1`.
Previous HEX SHA-256 `20ead49fd4ba25f4c719803619df0c539855c806be154f709e6355f3b98098a9`.

HEX SHA-256 `0b8ee6de1ec65cfc167873957b02d635f46c11ae84f266b35cae4ac07abfe677`.
ELF SHA-256 `7f36a79ddb8f7b1a5756899f1ce5b3a9c074056a2ad2b271d708270bd768f072`.
MAP SHA-256 `a994badb4bc30a8b2133104fb1b60b1c48a2cd8a99750e5897bf611b5c24044e`.

Local evidence in `build/prof/full-image-f57a45125/` includes the serial logs, upload receipts, paired firmware artifacts and `qualification.json`.

| Port | Serial | Slots | Raw log SHA-256 | Upload and serial transcript SHA-256 |
| --- | --- | ---: | --- | --- |
| COM3 | 6362410 | 21 | `8c595ec54ca79cbe4290609e38df9cf9cb2dfde4765fc292cfcf30294f6e4a61` | `636a0317f67875e4094a43b21439554b96576ec4e6f9756ae890fc6dd18c8883` |
| COM4 | 6362390 | 25 | `853a0dc02a4ad587660c1ab3dfa4e5f82d420809ab064e48241effb3eb219772` | `161bb74090c906c0213cd5130076afbf06c317f5e603fbb7fc01bf9429250e4e` |
