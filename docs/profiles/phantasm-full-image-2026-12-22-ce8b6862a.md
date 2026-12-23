# Phantasm full-image profile for `ce8b6862a`, 2026-12-22

On-device timing for the **46 effects in the Phantasm image** included 75,941 live
draws on COM3 and COM4 at 480 RPM. AlienOcean had the highest live peak at 75.331 ms.
The boards recorded 424 spills and 0 reported DMA overruns. The image missed the
timing gate. AlienOcean, Knotwork and AshCloud reached or exceeded 60 ms. AlienOcean
accounted for 423 spills and Knotwork for one.

Compared with the [previous sweep](phantasm-full-image-2026-12-21-04b7975d6.md), 13
peaks fell and 33 rose. KaleidoscopeSmooth had the largest decrease (-4.981 ms) and
AlienOcean had the largest increase (+43.479 ms). The comparison includes the
intervening rendering and flash layout changes.

## Live timings

Setup covers construction and the first draw. Each live peak excludes setup.
Spills count draws over 62.5 ms. The [CSV](phantasm-full-image-2026-12-22-ce8b6862a.csv) includes changes in p99 and timing at each effect’s previous peak frame. A missing frame is marked n/a.

| Effect | Peak ms | Prior ms | Change ms | Peak frame | p99 ms | Setup ms | Spills/draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| AlienOcean | 75.331 | 31.852 | +43.479 | 111 | 74.877 | 140.185 | 423/423 | COM4 |
| Knotwork | 63.199 | 54.541 | +8.658 | 2029 | 54.708 | 87.878 | 1/3166 | COM3 |
| AshCloud | 62.332 | 57.863 | +4.469 | 908 | 59.721 | 95.805 | 0/966 | COM4 |
| AlienBrain | 59.750 | 40.870 | +18.880 | 2773 | 58.567 | 108.151 | 0/3846 | COM3 |
| HyperLattice | 58.100 | 56.797 | +1.303 | 3209 | 49.735 | 49.857 | 0/4806 | COM4 |
| JewelMelt | 57.570 | 55.277 | +2.293 | 319 | 56.959 | 93.052 | 0/966 | COM3 |
| Filigree | 57.529 | 55.453 | +2.076 | 602 | 56.881 | 140.560 | 0/1254 | COM3 |
| Millefiori | 57.469 | 55.062 | +2.407 | 393 | 56.814 | 92.813 | 0/966 | COM3 |
| ShapeShifter | 57.203 | 56.903 | +0.300 | 436 | 54.481 | 85.802 | 0/4310 | COM3 |
| MeshFeedback | 57.089 | 56.928 | +0.161 | 2651 | 54.434 | 37.927 | 0/2902 | COM3 |
| RiverStones | 56.582 | 57.055 | -0.473 | 971 | 55.892 | 102.713 | 0/1686 | COM3 |
| GridWarp | 55.319 | 52.449 | +2.870 | 249 | 55.078 | 87.983 | 0/966 | COM3 |
| IslamicStars | 54.927 | 55.001 | -0.074 | 2481 | 46.852 | 21.514 | 0/4894 | COM4 |
| CurlFlow | 54.504 | 51.291 | +3.213 | 920 | 54.065 | 95.884 | 0/966 | COM3 |
| KaleidoscopeHexOil | 54.128 | 52.148 | +1.980 | 854 | 53.471 | 84.602 | 0/1686 | COM4 |
| Raymarch | 54.111 | 54.609 | -0.498 | 10 | 53.436 | 105.865 | 0/486 | COM3 |
| KaleidoscopeMelt | 54.106 | 52.910 | +1.196 | 191 | 53.419 | 87.890 | 0/966 | COM3 |
| HopfFibration | 53.564 | 56.425 | -2.861 | 824 | 52.091 | 2.718 | 0/966 | COM4 |
| ChromaticLichen | 53.133 | 52.157 | +0.976 | 325 | 52.927 | 93.508 | 0/966 | COM4 |
| CosmicEyeball | 52.259 | 29.030 | +23.229 | 740 | 50.503 | 88.593 | 0/966 | COM4 |
| MindSplatter | 52.107 | 53.733 | -1.626 | 1003 | 46.305 | 2.969 | 0/1286 | COM3 |
| RingSpin | 51.290 | 50.811 | +0.479 | 259 | 49.440 | 5.626 | 0/966 | COM4 |
| KaleidoscopeFlowers | 50.858 | 47.585 | +3.273 | 1960 | 47.970 | 78.052 | 0/2774 | COM3 |
| DreamBalls | 50.798 | 50.895 | -0.097 | 2743 | 47.819 | 63.239 | 0/3206 | COM3 |
| ForkFest | 50.611 | 46.634 | +3.977 | 498 | 42.700 | 7.576 | 0/966 | COM4 |
| MermaidSkin | 49.759 | 48.487 | +1.272 | 249 | 49.224 | 79.797 | 0/966 | COM4 |
| Iridescence | 49.758 | 49.095 | +0.663 | 311 | 49.526 | 100.208 | 0/966 | COM3 |
| BZReactionDiffusion | 49.329 | 49.258 | +0.071 | 604 | 49.258 | 136.939 | 0/966 | COM4 |
| Involution | 48.658 | 47.909 | +0.749 | 12 | 48.424 | 99.154 | 0/966 | COM3 |
| KaleidoscopeHexBright | 48.316 | 45.763 | +2.553 | 397 | 47.389 | 75.151 | 0/1686 | COM4 |
| GSReactionDiffusion | 48.058 | 47.684 | +0.374 | 816 | 47.685 | 132.875 | 0/966 | COM4 |
| LiquidWindows | 47.886 | 46.615 | +1.271 | 259 | 47.365 | 76.776 | 0/966 | COM3 |
| KaleidoscopeSmooth | 46.273 | 51.254 | -4.981 | 303 | 45.041 | 75.699 | 0/3846 | COM4 |
| DisplacementField | 45.315 | 44.624 | +0.691 | 743 | 44.539 | 20.662 | 0/1942 | COM4 |
| GridWorms | 45.021 | 41.480 | +3.541 | 303 | 42.890 | 65.743 | 0/966 | COM3 |
| Galaxies | 43.511 | 43.504 | +0.007 | 947 | 43.171 | 4.631 | 0/966 | COM3 |
| MobiusGrid | 39.038 | 39.676 | -0.638 | 700 | 38.567 | 68.415 | 0/1686 | COM4 |
| GridSpace | 37.725 | 35.993 | +1.732 | 413 | 36.594 | 60.071 | 0/966 | COM3 |
| AlienCore | 37.394 | 40.085 | -2.691 | 381 | 37.226 | 63.879 | 0/966 | COM4 |
| NeuralStorm | 34.895 | 35.828 | -0.933 | 435 | 33.676 | 102.250 | 0/1158 | COM4 |
| Comets | 33.307 | 32.017 | +1.290 | 647 | 28.019 | 8.090 | 0/1926 | COM4 |
| GnomonicStars | 32.818 | 32.263 | +0.555 | 787 | 26.239 | 17.637 | 0/966 | COM4 |
| HankinSolids | 31.505 | 31.659 | -0.154 | 1907 | 28.861 | 22.823 | 0/2726 | COM4 |
| Fishbowl | 28.860 | 28.887 | -0.027 | 215 | 26.707 | 3.658 | 0/966 | COM4 |
| PetalFlow | 25.678 | 25.875 | -0.197 | 307 | 25.356 | 21.352 | 0/486 | COM4 |
| SphericalHarmonics | 12.709 | 12.612 | +0.097 | 1133 | 12.690 | 22.535 | 0/1542 | COM4 |

## Capture details

Both Teensy 4.0 boards used the same shipping image from `ce8b6862a81c4e4ee743f3a535c39446592ab36b`.
The captures cover consecutive slots on standalone segment 0. Each slot includes
every scheduled live frame and ends at the next handoff.

- HEX SHA-256 `72693161d1266cf6dbd2fa0b9920efdac9695f2cb762a6c71b5d0fbff193f926`
- ELF SHA-256 `d813ea52e77dc98ee4b3a4281ab5451654f61f6c1b52b9827c419fa8a3893063`
- MAP SHA-256 `42ba03480b1f98f556c02861bb9785a947c10f4f316483043ce283cfdbe684f0`

| Port | Slots | Draws | Log SHA-256 | Upload receipt SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `ac0c239309c382c42831016c63c983004632f681759d79757d8fba3ec9444e7f` | `50ec53f20b5df38399b5f2195e3753380edb2112ed18e90f15f6f9cb8f3abc00` |
| COM4 | 25 | 40,399 | `a4f5e556873f5ab865eccaca847d0804149664daaeb57486514fec41c0695a34` | `ec5af3744e31b481ee6d00a2f99cae953f17ace1965cd585674a0384c0293a14` |
