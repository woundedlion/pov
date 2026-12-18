# Phantasm full-image profile with cycling Knotwork, 2026-12-18

The full-image sweep did not qualify. AshCloud had the highest peak at 60.038 ms. COM3 and COM4 ran the full
46-effect shipping build in standalone segment 0 timing at 480 RPM.
The sweep recorded 76,004 live draws, 0 spills and
0 reported DMA overruns. [CSV results](phantasm-full-image-2026-12-18-97d68bcfd.csv)

The comparison is against the [previous full-image sweep with cycling Knotwork](phantasm-full-image-2026-12-18-bea384e3a.md)
from `bea384e3a6fb6bd829b5a8714398dfb00f359aa8`, captured on the same ports with the
same playlist split. Its HEX SHA-256 was `aec9535ded332646dc148155ba080bdee4e2719521d676e815ee5ef0459ece84`.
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
[previous cycling-layout sweep](phantasm-full-image-2026-12-18-bea384e3a.md).
The raw captures, upload receipts and segment-results JSON are in
`build/prof/knotwork-flash-97d68bcfd/`.

| Segment | Board | Whole-slot peak ms | Peak frame | Hold bound ms | Peak delta ms | p99 ms | Setup ms | Spills/draws |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | COM4 | 58.638 | 2106 | 58.638 | +0.081 | 54.823 | 87.511 | 0/3166 |
| 1 | COM4 | 58.625 | 2107 | 58.625 | -0.065 | 54.794 | 87.439 | 0/3166 |
| 0 | COM3 | 58.351 | 2106 | 58.351 | -0.248 | 54.774 | 87.368 | 0/3166 |
| 2 | COM3 | 58.243 | 2109 | 58.243 | +0.072 | 54.734 | 87.191 | 0/3166 |

## Full-image peaks and deltas

| Effect | Board | Peak ms | Peak frame | Previous peak ms | Peak delta ms | p99 ms | p99 delta ms | Build ms | Spills | Draws |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| AshCloud | COM4 | 60.038 | 409 | 59.978 | +0.060 | 58.766 | -0.212 | 100.275 | 0 | 966 |
| HyperLattice | COM4 | 59.849 | 3209 | 59.804 | +0.045 | 53.020 | +0.088 | 48.743 | 0 | 4806 |
| ForkFest | COM4 | 59.646 | 498 | 60.292 | -0.646 | 51.128 | -0.715 | 7.526 | 0 | 966 |
| Knotwork | COM3 | 58.473 | 2106 | 58.320 | +0.153 | 54.767 | +0.047 | 87.212 | 0 | 3166 |
| RiverStones | COM3 | 57.249 | 1026 | 57.232 | +0.017 | 56.646 | +0.037 | 102.840 | 0 | 1686 |
| MeshFeedback | COM3 | 56.923 | 2651 | 56.925 | -0.002 | 54.372 | -0.005 | 37.894 | 0 | 2902 |
| ShapeShifter | COM3 | 56.799 | 3582 | 56.834 | -0.035 | 53.631 | +0.010 | 82.566 | 0 | 4310 |
| Filigree | COM3 | 56.674 | 602 | 56.560 | +0.114 | 56.264 | -0.024 | 139.146 | 0 | 1254 |
| MindSplatter | COM3 | 56.307 | 1003 | 66.589 | -10.282 | 50.076 | -11.214 | 3.005 | 0 | 1286 |
| Millefiori | COM3 | 56.294 | 393 | 56.350 | -0.056 | 55.710 | -0.007 | 95.528 | 0 | 966 |
| JewelMelt | COM3 | 55.442 | 319 | 55.456 | -0.014 | 54.982 | +0.005 | 95.125 | 0 | 966 |
| CurlFlow | COM3 | 55.202 | 291 | 55.241 | -0.039 | 54.899 | -0.146 | 101.841 | 0 | 966 |
| IslamicStars | COM4 | 55.144 | 2481 | 55.152 | -0.008 | 46.844 | -0.034 | 21.519 | 0 | 4894 |
| KaleidoscopeHexOil | COM4 | 55.103 | 854 | 55.045 | +0.058 | 54.392 | -0.013 | 86.175 | 0 | 1686 |
| Raymarch | COM3 | 54.546 | 10 | 54.566 | -0.020 | 53.866 | +0.015 | 105.590 | 0 | 486 |
| HopfFibration | COM4 | 53.953 | 824 | 53.895 | +0.058 | 52.443 | +0.033 | 2.681 | 0 | 966 |
| KaleidoscopeMelt | COM3 | 52.533 | 193 | 52.520 | +0.013 | 51.611 | +0.002 | 89.074 | 0 | 966 |
| GridWarp | COM3 | 52.148 | 247 | 52.105 | +0.043 | 51.787 | -0.025 | 89.391 | 0 | 966 |
| ChromaticLichen | COM4 | 51.949 | 141 | 51.908 | +0.041 | 51.585 | +0.068 | 95.795 | 0 | 966 |
| KaleidoscopeSmooth | COM4 | 51.844 | 1960 | 52.079 | -0.235 | 49.712 | -0.028 | 85.981 | 0 | 3846 |
| Involution | COM3 | 51.666 | 10 | 51.737 | -0.071 | 51.261 | -0.046 | 100.819 | 0 | 966 |
| DreamBalls | COM3 | 50.819 | 2743 | 50.801 | +0.018 | 47.782 | +0.045 | 64.785 | 0 | 3206 |
| RingSpin | COM4 | 50.747 | 259 | 50.734 | +0.013 | 48.894 | -0.027 | 5.695 | 0 | 966 |
| BZReactionDiffusion | COM4 | 49.305 | 626 | 49.266 | +0.039 | 49.258 | +0.017 | 116.565 | 0 | 966 |
| Iridescence | COM3 | 49.073 | 899 | 49.028 | +0.045 | 48.865 | -0.012 | 99.341 | 0 | 966 |
| MermaidSkin | COM4 | 48.529 | 247 | 48.570 | -0.041 | 47.819 | +0.021 | 82.183 | 0 | 966 |
| KaleidoscopeFlowers | COM3 | 48.149 | 1964 | 48.102 | +0.047 | 44.751 | +0.104 | 77.519 | 0 | 2774 |
| GSReactionDiffusion | COM4 | 47.641 | 810 | 47.764 | -0.123 | 47.412 | +0.017 | 112.858 | 0 | 966 |
| KaleidoscopeHexBright | COM4 | 46.207 | 926 | 46.168 | +0.039 | 45.888 | -0.024 | 78.221 | 0 | 1686 |
| Galaxies | COM3 | 44.455 | 947 | 44.476 | -0.021 | 44.198 | +0.004 | 4.669 | 0 | 966 |
| DisplacementField | COM4 | 44.256 | 747 | 44.362 | -0.106 | 43.480 | +0.025 | 20.666 | 0 | 1942 |
| LiquidWindows | COM3 | 44.247 | 257 | 44.282 | -0.035 | 43.604 | -0.004 | 77.048 | 0 | 966 |
| AlienBrain | COM3 | 44.117 | 2042 | 44.287 | -0.170 | 42.516 | -0.126 | 73.746 | 0 | 3846 |
| GridWorms | COM3 | 43.437 | 303 | 43.333 | +0.104 | 41.492 | +0.064 | 65.346 | 0 | 966 |
| AlienCore | COM4 | 39.839 | 413 | 39.795 | +0.044 | 39.572 | -0.023 | 73.994 | 0 | 966 |
| MobiusGrid | COM4 | 39.680 | 700 | 39.693 | -0.013 | 39.186 | +0.036 | 69.154 | 0 | 1686 |
| GridSpace | COM3 | 35.794 | 413 | 35.676 | +0.118 | 34.372 | +0.035 | 61.437 | 0 | 966 |
| NeuralStorm | COM4 | 34.586 | 435 | 34.498 | +0.088 | 33.303 | +0.004 | 83.483 | 0 | 1158 |
| GnomonicStars | COM4 | 32.252 | 787 | 32.236 | +0.016 | 25.611 | -0.048 | 17.357 | 0 | 966 |
| Comets | COM4 | 32.050 | 647 | 32.002 | +0.048 | 27.103 | -0.005 | 5.972 | 0 | 1926 |
| AlienOcean | COM4 | 31.778 | 433 | 31.747 | +0.031 | 31.578 | -0.003 | 65.125 | 0 | 486 |
| HankinSolids | COM4 | 31.631 | 1907 | 31.611 | +0.020 | 28.925 | +0.045 | 22.963 | 0 | 2726 |
| CosmicEyeball | COM4 | 29.199 | 429 | 29.172 | +0.027 | 29.009 | -0.013 | 57.678 | 0 | 966 |
| Fishbowl | COM4 | 28.936 | 215 | 28.789 | +0.147 | 26.684 | +0.033 | 3.676 | 0 | 966 |
| PetalFlow | COM4 | 25.804 | 309 | 25.816 | -0.012 | 25.476 | -0.031 | 21.331 | 0 | 486 |
| SphericalHarmonics | COM4 | 12.631 | 1116 | 12.641 | -0.010 | 12.591 | +0.006 | 22.416 | 0 | 1542 |

## Firmware and evidence

Source `97d68bcfd7555ea2ae7f766b1613a89ba323fdb9`.
HEX SHA-256 `1e6d8188556dda14b617722890f8041b3b59826403cfd2b4bf9ad338b4373b41`.
ELF SHA-256 `f1ae5302e40acd0a82e210e0d24da4c4ead49d9d3e68cf8dcad6f44d56d5f558`.
Linker-map SHA-256 `dc2e7451ed4e5162f0c592ee1ba6b1bfe861841fbffe1f5cb4124c7ab05751f4`.

The ELF used 183,600 B of `.text.itcm` and 1,354,464 B of flash code. Both had a 0 B delta. The Teensy size report recorded 183,608 B of RAM1 code, 313,760 B of RAM1 variables, and 520,064 B of RAM2 variables.

The guarded Phantasm recipes moved 14 private MindSplatter and ForkFest flash inputs. The final ELF audit recorded 18 changed input hashes, zero changed gates, and zero changed flash veneers. It preserved all 369 Knotwork flash inputs and the resolved 597-function Knotwork closure. The existing ITCM changed at four MindSplatter veneer destination words without growing. An independent build at `26247d070` reproduced the HEX and normalized layout. Direct-start controls on this image measured 56.202 ms for MindSplatter and 59.356 ms for ForkFest, both with zero spills. See `build/prof/mind-fork-97d68bcfd-controls/` for the controls and ELF comparisons.

The archive is `build/prof/full-image-97d68bcfd/`. It contains the full
two-board transcripts, qualification JSON and paired ELF/map/HEX artifacts.

| Port | Raw log SHA-256 | Upload and serial transcript SHA-256 |
|---|---|---|
| COM3 | `5dbdf81ab77c1611863fdf88bc2b1446ed35971f5c4af9b8ff15ef9e37a5fe29` | `ceed685db4cf36f2985a49452594e7da69d3bd2e54e147e303ea4d1271769f96` |
| COM4 | `aeac968982155720f1a7379f96dac31f76e51d7c63b76b3003416f3dc23140b1` | `be775d12aad68dbf406d04302c1415cd81fb7530c49724e8b7db26d544a9213f` |
