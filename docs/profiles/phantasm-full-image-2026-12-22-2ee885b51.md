# Phantasm full-image profile for `2ee885b51`, 2026-12-22 (placement trial)

On-device timing for the **46 effects in the Phantasm image** included 76,004 live
draws on COM3 and COM4 at 480 RPM. AshCloud had the highest live peak at 60.272 ms.
The boards recorded 0 spills and 0 reported DMA overruns. This trial missed the 60 ms
gate by 0.272 ms in AshCloud. It was not selected for shipping.

Compared with the [previous sweep](phantasm-full-image-2026-12-22-ce8b6862a.md), 28
peaks fell and 17 rose. AlienOcean had the largest decrease (-42.541 ms) and
ShapeShifter had the largest increase (+0.191 ms). Only the flash placement changed in
the firmware.

AlienOcean fell from 75.331 to 32.790 ms and completed all 486 draws without a spill.
The new placement separates recurring flash addresses in AlienOcean, AlienBrain,
Knotwork and AshCloud. The [layout
model](../specs/phantasm_flash_layout.md#recurrent-flash-address-aliases) describes
the prediction experiment and search. This layout includes follow-up exchanges
selected with on-board measurements.

## Live timings

Setup covers construction and the first draw. Each live peak excludes setup.
Spills count draws over 62.5 ms. The [CSV](phantasm-full-image-2026-12-22-2ee885b51.csv) includes changes in p99 and timing at the previous peak frame for each effect. A missing frame is marked n/a.

| Effect | Peak ms | Prior ms | Change ms | Peak frame | p99 ms | Setup ms | Spills/draws | Board |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| AshCloud | 60.272 | 62.332 | -2.060 | 908 | 58.466 | 95.173 | 0/966 | COM4 |
| HyperLattice | 58.090 | 58.100 | -0.010 | 3209 | 49.724 | 49.854 | 0/4806 | COM4 |
| JewelMelt | 57.542 | 57.570 | -0.028 | 319 | 56.982 | 93.194 | 0/966 | COM3 |
| Millefiori | 57.437 | 57.469 | -0.032 | 393 | 56.787 | 92.843 | 0/966 | COM3 |
| ShapeShifter | 57.394 | 57.203 | +0.191 | 436 | 54.426 | 85.692 | 0/4310 | COM3 |
| Filigree | 57.214 | 57.529 | -0.315 | 602 | 56.889 | 140.131 | 0/1254 | COM3 |
| MeshFeedback | 57.132 | 57.089 | +0.043 | 2651 | 54.438 | 37.937 | 0/2902 | COM3 |
| RiverStones | 56.570 | 56.582 | -0.012 | 971 | 55.934 | 102.733 | 0/1686 | COM3 |
| Knotwork | 55.461 | 63.199 | -7.738 | 1969 | 54.519 | 85.479 | 0/3166 | COM3 |
| GridWarp | 55.280 | 55.319 | -0.039 | 251 | 55.040 | 87.839 | 0/966 | COM3 |
| IslamicStars | 54.909 | 54.927 | -0.018 | 2481 | 46.837 | 21.649 | 0/4894 | COM4 |
| CurlFlow | 54.542 | 54.504 | +0.038 | 920 | 54.095 | 95.739 | 0/966 | COM3 |
| Raymarch | 54.110 | 54.111 | -0.001 | 10 | 53.433 | 105.865 | 0/486 | COM3 |
| KaleidoscopeMelt | 54.106 | 54.106 | +0.000 | 191 | 53.448 | 87.973 | 0/966 | COM3 |
| KaleidoscopeHexOil | 54.029 | 54.128 | -0.099 | 850 | 53.552 | 84.519 | 0/1686 | COM4 |
| HopfFibration | 53.721 | 53.564 | +0.157 | 822 | 52.180 | 2.699 | 0/966 | COM4 |
| ChromaticLichen | 53.146 | 53.133 | +0.013 | 325 | 52.956 | 93.683 | 0/966 | COM4 |
| CosmicEyeball | 52.301 | 52.259 | +0.042 | 744 | 51.109 | 88.810 | 0/966 | COM4 |
| MindSplatter | 51.997 | 52.107 | -0.110 | 1003 | 46.524 | 2.981 | 0/1286 | COM3 |
| RingSpin | 51.359 | 51.290 | +0.069 | 259 | 49.396 | 5.675 | 0/966 | COM4 |
| KaleidoscopeFlowers | 50.887 | 50.858 | +0.029 | 1960 | 47.964 | 78.082 | 0/2774 | COM3 |
| DreamBalls | 50.805 | 50.798 | +0.007 | 2743 | 47.813 | 63.342 | 0/3206 | COM3 |
| ForkFest | 50.687 | 50.611 | +0.076 | 498 | 42.506 | 7.580 | 0/966 | COM4 |
| MermaidSkin | 49.756 | 49.759 | -0.003 | 253 | 49.175 | 79.830 | 0/966 | COM4 |
| Iridescence | 49.684 | 49.758 | -0.074 | 311 | 49.515 | 99.997 | 0/966 | COM3 |
| BZReactionDiffusion | 49.314 | 49.329 | -0.015 | 608 | 49.252 | 136.472 | 0/966 | COM4 |
| Involution | 48.647 | 48.658 | -0.011 | 10 | 48.409 | 99.080 | 0/966 | COM3 |
| GSReactionDiffusion | 48.078 | 48.058 | +0.020 | 816 | 47.629 | 133.552 | 0/966 | COM4 |
| KaleidoscopeHexBright | 47.988 | 48.316 | -0.328 | 395 | 47.398 | 74.931 | 0/1686 | COM4 |
| LiquidWindows | 47.845 | 47.886 | -0.041 | 255 | 47.417 | 76.843 | 0/966 | COM3 |
| KaleidoscopeSmooth | 46.094 | 46.273 | -0.179 | 984 | 44.988 | 75.729 | 0/3846 | COM4 |
| DisplacementField | 45.313 | 45.315 | -0.002 | 745 | 44.553 | 20.719 | 0/1942 | COM4 |
| GridWorms | 45.017 | 45.021 | -0.004 | 303 | 42.861 | 65.242 | 0/966 | COM3 |
| Galaxies | 43.494 | 43.511 | -0.017 | 947 | 43.195 | 4.689 | 0/966 | COM3 |
| AlienBrain | 43.138 | 59.750 | -16.612 | 2182 | 42.163 | 68.644 | 0/3846 | COM3 |
| MobiusGrid | 39.151 | 39.038 | +0.113 | 698 | 38.548 | 68.272 | 0/1686 | COM4 |
| GridSpace | 37.705 | 37.725 | -0.020 | 413 | 36.519 | 60.031 | 0/966 | COM3 |
| AlienCore | 37.343 | 37.394 | -0.051 | 896 | 37.221 | 64.308 | 0/966 | COM4 |
| NeuralStorm | 34.907 | 34.895 | +0.012 | 435 | 33.661 | 102.148 | 0/1158 | COM4 |
| Comets | 33.428 | 33.307 | +0.121 | 647 | 28.040 | 8.067 | 0/1926 | COM4 |
| GnomonicStars | 32.892 | 32.818 | +0.074 | 787 | 26.212 | 17.664 | 0/966 | COM4 |
| AlienOcean | 32.790 | 75.331 | -42.541 | 477 | 32.689 | 63.592 | 0/486 | COM4 |
| HankinSolids | 31.431 | 31.505 | -0.074 | 1907 | 28.854 | 22.861 | 0/2726 | COM4 |
| Fishbowl | 28.936 | 28.860 | +0.076 | 215 | 26.726 | 3.636 | 0/966 | COM4 |
| PetalFlow | 25.666 | 25.678 | -0.012 | 307 | 25.411 | 21.332 | 0/486 | COM4 |
| SphericalHarmonics | 12.719 | 12.709 | +0.010 | 1116 | 12.687 | 22.569 | 0/1542 | COM4 |

## Capture details

Both Teensy 4.0 boards used the same shipping image from `2ee885b5195f914c76f27000230a1f139329c173`.
The captures cover consecutive slots on standalone segment 0. Each slot includes
every scheduled live frame and ends at the next handoff.

- HEX SHA-256 `c74755c7cc17eb9381fffff1631f80358b48dc767d538dfb77f77e7a85c62908`
- ELF SHA-256 `3623568c49d93fec3145c25741c570ca52cca5966ba1d2cfbbc2ade66b43c6b4`
- MAP SHA-256 `bcaf6adfa085e0a1d98f73b7cea19b0021a2d69af10d3ccc7e8a189881ede95f`

| Port | Slots | Draws | Log SHA-256 | Upload receipt SHA-256 |
|---|---:|---:|---|---|
| COM3 | 21 | 35,542 | `93ffd98472a9b3344711271f71c008e00a6f62558c4681c17506ca2d76aad857` | `21c64e42e4df716f068145af35b4b066d5566f191ab099f52a6bcc3736fd2964` |
| COM4 | 25 | 40,462 | `c2799e73de150426d5ceb7eec0e6c00caef35f645aa84de6279aa2a21409e6a7` | `f12a33ce9c8d623eb7a5176125565a7e881fad81acf1f27de3b75011e05be180` |
