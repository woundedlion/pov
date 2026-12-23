# Phantasm full-image profile for `5dfc6014d`, 2026-12-22

On-device timing for the **46 effects in the Phantasm image** included 76,004 live
draws on COM3 and COM4 at 480 RPM. AshCloud had the highest live peak at 59.252 ms.
The boards recorded 0 spills and 0 reported DMA overruns. All 46 effects passed the 60
ms timing gate.

Compared with the [previous sweep](phantasm-full-image-2026-12-22-ce8b6862a.md), 31
peaks fell and 15 rose. AlienOcean had the largest decrease (-42.575 ms) and
CosmicEyeball had the largest increase (+0.624 ms). Only the flash placement changed
in the firmware.

AlienOcean fell from 75.331 to 32.756 ms and completed all 486 draws without a spill.
The new placement separates recurring flash addresses in AlienOcean, AlienBrain,
Knotwork and AshCloud. The [layout
model](../specs/phantasm_flash_layout.md#recurrent-flash-address-aliases) describes
the prediction experiment and search. This layout includes follow-up exchanges
selected with on-board measurements.

## Live timings

Setup covers construction and the first draw. Each live peak excludes setup.
Spills count draws over 62.5 ms. The [CSV](phantasm-full-image-2026-12-22-5dfc6014d.csv) includes changes in p99 and timing at the previous peak frame for each effect. A missing frame is marked n/a.

| Effect | Peak ms | Prior ms | Change ms | Peak frame | p99 ms | Setup ms | Spills/draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| AshCloud | 59.252 | 62.332 | -3.080 | 922 | 57.796 | 93.904 | 0/966 | COM4 |
| HyperLattice | 58.091 | 58.100 | -0.009 | 3209 | 49.693 | 49.799 | 0/4806 | COM4 |
| JewelMelt | 57.500 | 57.570 | -0.070 | 319 | 57.017 | 93.114 | 0/966 | COM3 |
| Filigree | 57.432 | 57.529 | -0.097 | 601 | 56.841 | 140.614 | 0/1254 | COM3 |
| Millefiori | 57.409 | 57.469 | -0.060 | 393 | 56.828 | 92.858 | 0/966 | COM3 |
| ShapeShifter | 57.338 | 57.203 | +0.135 | 436 | 54.441 | 85.842 | 0/4310 | COM3 |
| MeshFeedback | 57.175 | 57.089 | +0.086 | 2651 | 54.422 | 37.977 | 0/2902 | COM3 |
| RiverStones | 56.714 | 56.582 | +0.132 | 971 | 55.918 | 102.668 | 0/1686 | COM3 |
| Knotwork | 55.457 | 63.199 | -7.742 | 1835 | 54.602 | 85.481 | 0/3166 | COM3 |
| GridWarp | 55.296 | 55.319 | -0.023 | 261 | 55.059 | 88.074 | 0/966 | COM3 |
| IslamicStars | 54.884 | 54.927 | -0.043 | 2481 | 46.836 | 21.547 | 0/4894 | COM4 |
| CurlFlow | 54.411 | 54.504 | -0.093 | 922 | 54.137 | 95.849 | 0/966 | COM3 |
| KaleidoscopeMelt | 54.107 | 54.106 | +0.001 | 191 | 53.459 | 87.791 | 0/966 | COM3 |
| Raymarch | 54.104 | 54.111 | -0.007 | 10 | 53.431 | 105.770 | 0/486 | COM3 |
| KaleidoscopeHexOil | 54.050 | 54.128 | -0.078 | 850 | 53.505 | 84.561 | 0/1686 | COM4 |
| HopfFibration | 53.645 | 53.564 | +0.081 | 822 | 52.247 | 2.713 | 0/966 | COM4 |
| ChromaticLichen | 53.110 | 53.133 | -0.023 | 325 | 52.989 | 93.473 | 0/966 | COM4 |
| CosmicEyeball | 52.883 | 52.259 | +0.624 | 742 | 50.793 | 89.084 | 0/966 | COM4 |
| MindSplatter | 52.018 | 52.107 | -0.089 | 1003 | 46.513 | 2.958 | 0/1286 | COM3 |
| RingSpin | 51.285 | 51.290 | -0.005 | 259 | 49.427 | 5.633 | 0/966 | COM4 |
| KaleidoscopeFlowers | 50.816 | 50.858 | -0.042 | 1964 | 47.923 | 78.271 | 0/2774 | COM3 |
| DreamBalls | 50.767 | 50.798 | -0.031 | 2743 | 47.819 | 63.426 | 0/3206 | COM3 |
| ForkFest | 50.386 | 50.611 | -0.225 | 498 | 42.443 | 7.588 | 0/966 | COM4 |
| MermaidSkin | 49.831 | 49.759 | +0.072 | 261 | 49.194 | 79.730 | 0/966 | COM4 |
| Iridescence | 49.673 | 49.758 | -0.085 | 311 | 49.516 | 100.176 | 0/966 | COM3 |
| BZReactionDiffusion | 49.300 | 49.329 | -0.029 | 604 | 49.266 | 136.478 | 0/966 | COM4 |
| Involution | 48.707 | 48.658 | +0.049 | 12 | 48.417 | 99.014 | 0/966 | COM3 |
| KaleidoscopeHexBright | 48.283 | 48.316 | -0.033 | 395 | 47.372 | 74.838 | 0/1686 | COM4 |
| GSReactionDiffusion | 48.046 | 48.058 | -0.012 | 816 | 47.660 | 133.387 | 0/966 | COM4 |
| LiquidWindows | 47.853 | 47.886 | -0.033 | 257 | 47.326 | 76.794 | 0/966 | COM3 |
| KaleidoscopeSmooth | 46.124 | 46.273 | -0.149 | 307 | 45.007 | 75.761 | 0/3846 | COM4 |
| DisplacementField | 45.333 | 45.315 | +0.018 | 747 | 44.552 | 20.662 | 0/1942 | COM4 |
| GridWorms | 44.915 | 45.021 | -0.106 | 303 | 42.980 | 65.408 | 0/966 | COM3 |
| Galaxies | 43.475 | 43.511 | -0.036 | 947 | 43.191 | 4.717 | 0/966 | COM3 |
| AlienBrain | 43.101 | 59.750 | -16.649 | 2186 | 42.124 | 68.695 | 0/3846 | COM3 |
| MobiusGrid | 39.181 | 39.038 | +0.143 | 700 | 38.579 | 68.417 | 0/1686 | COM4 |
| GridSpace | 37.839 | 37.725 | +0.114 | 413 | 36.613 | 59.949 | 0/966 | COM3 |
| AlienCore | 37.442 | 37.394 | +0.048 | 778 | 37.187 | 64.237 | 0/966 | COM4 |
| NeuralStorm | 34.891 | 34.895 | -0.004 | 435 | 33.685 | 101.510 | 0/1158 | COM4 |
| Comets | 33.361 | 33.307 | +0.054 | 647 | 28.047 | 8.013 | 0/1926 | COM4 |
| GnomonicStars | 32.810 | 32.818 | -0.008 | 787 | 26.231 | 17.600 | 0/966 | COM4 |
| AlienOcean | 32.756 | 75.331 | -42.575 | 457 | 32.644 | 63.739 | 0/486 | COM4 |
| HankinSolids | 31.368 | 31.505 | -0.137 | 1907 | 28.845 | 22.852 | 0/2726 | COM4 |
| Fishbowl | 29.043 | 28.860 | +0.183 | 215 | 26.707 | 3.660 | 0/966 | COM4 |
| PetalFlow | 25.656 | 25.678 | -0.022 | 309 | 25.352 | 21.416 | 0/486 | COM4 |
| SphericalHarmonics | 12.711 | 12.709 | +0.002 | 1118 | 12.688 | 22.546 | 0/1542 | COM4 |

## Capture details

Both Teensy 4.0 boards used the same shipping image from `5dfc6014d6ffab47d0a264b50b0ab6dad89d7c23`.
The captures cover consecutive slots on standalone segment 0. Each slot includes
every scheduled live frame and ends at the next handoff.

- HEX SHA-256 `53e96819cb80c17ec44c60592715d00f7a335cf0a8f5bbf5a55b3bff77f3477e`
- ELF SHA-256 `0e12b971b168eaa4829a1f64465562b05dbd68bba3355a8c2583303bdd263c2c`
- MAP SHA-256 `f262c3c3563a966f542c24f2034bb48df54e261ae0936167c30eab378c732fb8`

| Port | Slots | Draws | Log SHA-256 | Upload receipt SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `06054e9de0258dd76074f803f0796795cb24e43fa673055743e08306d138b122` | `b00d641871929cef18487e93f075fa3559c697e9414b73fc56f82eefa5ab4ccc` |
| COM4 | 25 | 40,462 | `f982df70756c0773cc707d8201bae549a93ac1c060faa6ac3c126cb4dbe3f47e` | `a31f1cc6e7eae77e53a4b807e858fda5e884536b262acae2f2e9fb2c6ebced46` |

## Intermediate placement

The [first trial](phantasm-full-image-2026-12-22-2ee885b51.md) had zero spills but
missed the limit in AshCloud at 60.272 ms. Reordering its private hot sections and
moving one helper reduced its peak to 59.252 ms. The comparison columns above use the
previous shipping image, before either trial.
