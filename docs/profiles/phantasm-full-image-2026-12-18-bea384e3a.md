# Phantasm full-image profile with cycling Knotwork, 2026-12-18

The full-image sweep did not qualify. MindSplatter had the highest peak at 66.589 ms. COM3 and COM4 ran the full
46-effect shipping build in standalone segment 0 timing at 480 RPM.
The sweep recorded 76,004 live draws, 10 spills and
0 reported DMA overruns. [CSV results](phantasm-full-image-2026-12-18-bea384e3a.csv)

The comparison is against the [previous qualified full-image sweep](phantasm-full-image-2026-12-18.md)
from `a08fad6805e3407cb84c29384a3aa85d94a0dbf4`, captured on the same ports with the
same playlist split. Its HEX SHA-256 was `a5b7b2f74849a4234e7d69924cdb31f096b421d87f3d7be8d5a5255f82a2b1ff`.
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
[cycling reference-layout trial](phantasm-knotwork-cycling-2026-12-18.md).
The raw captures, upload receipts and segment-results JSON are in
`build/prof/knotwork-flash-bea384e3a/`.

| Segment | Board | Whole-slot peak ms | Peak frame | Hold bound ms | Peak delta ms | p99 ms | Setup ms | Spills/draws |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | COM4 | 58.690 | 2107 | 58.690 | -4.971 | 54.777 | 87.355 | 0/3166 |
| 0 | COM3 | 58.599 | 2106 | 58.599 | -5.846 | 54.807 | 87.461 | 0/3166 |
| 3 | COM4 | 58.557 | 2106 | 58.557 | -5.080 | 54.827 | 87.416 | 0/3166 |
| 2 | COM3 | 58.171 | 2107 | 58.171 | -5.794 | 54.775 | 87.300 | 0/3166 |

## Full-image peaks and deltas

| Effect | Board | Peak ms | Peak frame | Previous peak ms | Peak delta ms | p99 ms | p99 delta ms | Build ms | Spills | Draws |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MindSplatter | COM3 | 66.589 | 1003 | 54.963 | +11.626 | 61.290 | +11.552 | 2.956 | 10 | 1286 |
| ForkFest | COM4 | 60.292 | 498 | 54.596 | +5.696 | 51.843 | +5.550 | 7.515 | 0 | 966 |
| AshCloud | COM4 | 59.978 | 409 | 58.636 | +1.342 | 58.978 | +2.016 | 100.389 | 0 | 966 |
| HyperLattice | COM4 | 59.804 | 3209 | 59.770 | +0.034 | 52.932 | +0.085 | 48.783 | 0 | 4806 |
| Knotwork | COM3 | 58.320 | 2106 | 57.913 | +0.407 | 54.720 | -0.417 | 87.313 | 0 | 3166 |
| RiverStones | COM3 | 57.232 | 1014 | 57.033 | +0.199 | 56.609 | +0.249 | 102.795 | 0 | 1686 |
| MeshFeedback | COM3 | 56.925 | 2651 | 56.909 | +0.016 | 54.377 | +0.004 | 37.866 | 0 | 2902 |
| ShapeShifter | COM3 | 56.834 | 3582 | 56.696 | +0.138 | 53.621 | +0.069 | 82.559 | 0 | 4310 |
| Filigree | COM3 | 56.560 | 602 | 57.615 | -1.055 | 56.288 | -0.708 | 139.130 | 0 | 1254 |
| Millefiori | COM3 | 56.350 | 393 | 56.565 | -0.215 | 55.717 | -0.238 | 95.507 | 0 | 966 |
| JewelMelt | COM3 | 55.456 | 317 | 55.337 | +0.119 | 54.977 | +0.140 | 95.033 | 0 | 966 |
| CurlFlow | COM3 | 55.241 | 287 | 56.861 | -1.620 | 55.045 | -0.725 | 100.635 | 0 | 966 |
| IslamicStars | COM4 | 55.152 | 2481 | 55.137 | +0.015 | 46.878 | +0.181 | 21.565 | 0 | 4894 |
| KaleidoscopeHexOil | COM4 | 55.045 | 880 | 56.536 | -1.491 | 54.405 | -1.541 | 86.370 | 0 | 1686 |
| Raymarch | COM3 | 54.566 | 10 | 54.550 | +0.016 | 53.851 | +0.019 | 105.527 | 0 | 486 |
| HopfFibration | COM4 | 53.895 | 824 | 58.929 | -5.034 | 52.410 | -5.711 | 2.682 | 0 | 966 |
| KaleidoscopeMelt | COM3 | 52.520 | 193 | 52.627 | -0.107 | 51.609 | +0.052 | 89.160 | 0 | 966 |
| GridWarp | COM3 | 52.105 | 247 | 52.440 | -0.335 | 51.812 | -0.155 | 89.754 | 0 | 966 |
| KaleidoscopeSmooth | COM4 | 52.079 | 1960 | 51.557 | +0.522 | 49.740 | +0.651 | 85.910 | 0 | 3846 |
| ChromaticLichen | COM4 | 51.908 | 141 | 52.362 | -0.454 | 51.517 | -0.370 | 95.956 | 0 | 966 |
| Involution | COM3 | 51.737 | 10 | 58.018 | -6.281 | 51.307 | -5.770 | 101.278 | 0 | 966 |
| DreamBalls | COM3 | 50.801 | 2743 | 50.638 | +0.163 | 47.737 | +0.156 | 64.596 | 0 | 3206 |
| RingSpin | COM4 | 50.734 | 259 | 50.731 | +0.003 | 48.921 | -0.034 | 5.724 | 0 | 966 |
| BZReactionDiffusion | COM4 | 49.266 | 608 | 49.288 | -0.022 | 49.241 | -0.005 | 116.476 | 0 | 966 |
| Iridescence | COM3 | 49.028 | 311 | 49.381 | -0.353 | 48.877 | -0.336 | 99.402 | 0 | 966 |
| MermaidSkin | COM4 | 48.570 | 249 | 48.582 | -0.012 | 47.798 | +0.127 | 82.190 | 0 | 966 |
| KaleidoscopeFlowers | COM3 | 48.102 | 1960 | 47.493 | +0.609 | 44.647 | +0.362 | 77.290 | 0 | 2774 |
| GSReactionDiffusion | COM4 | 47.764 | 816 | 47.660 | +0.104 | 47.395 | -0.004 | 112.852 | 0 | 966 |
| KaleidoscopeHexBright | COM4 | 46.168 | 395 | 45.821 | +0.347 | 45.912 | +0.466 | 78.219 | 0 | 1686 |
| Galaxies | COM3 | 44.476 | 947 | 44.437 | +0.039 | 44.194 | +0.013 | 4.689 | 0 | 966 |
| DisplacementField | COM4 | 44.362 | 743 | 44.110 | +0.252 | 43.455 | +0.105 | 20.623 | 0 | 1942 |
| AlienBrain | COM3 | 44.287 | 2042 | 43.235 | +1.052 | 42.642 | +1.071 | 73.727 | 0 | 3846 |
| LiquidWindows | COM3 | 44.282 | 257 | 44.508 | -0.226 | 43.608 | -0.134 | 77.155 | 0 | 966 |
| GridWorms | COM3 | 43.333 | 303 | 42.287 | +1.046 | 41.428 | +1.080 | 65.229 | 0 | 966 |
| AlienCore | COM4 | 39.795 | 443 | 36.076 | +3.719 | 39.595 | +3.769 | 73.999 | 0 | 966 |
| MobiusGrid | COM4 | 39.693 | 700 | 39.036 | +0.657 | 39.150 | +0.611 | 69.094 | 0 | 1686 |
| GridSpace | COM3 | 35.676 | 413 | 35.633 | +0.043 | 34.337 | -0.004 | 61.413 | 0 | 966 |
| NeuralStorm | COM4 | 34.498 | 435 | 34.525 | -0.027 | 33.299 | +0.023 | 83.455 | 0 | 1158 |
| GnomonicStars | COM4 | 32.236 | 787 | 32.277 | -0.041 | 25.659 | +0.032 | 17.331 | 0 | 966 |
| Comets | COM4 | 32.002 | 647 | 32.011 | -0.009 | 27.108 | +0.007 | 5.960 | 0 | 1926 |
| AlienOcean | COM4 | 31.747 | 457 | 37.206 | -5.459 | 31.581 | -5.476 | 64.974 | 0 | 486 |
| HankinSolids | COM4 | 31.611 | 1907 | 31.635 | -0.024 | 28.880 | -0.009 | 22.882 | 0 | 2726 |
| CosmicEyeball | COM4 | 29.172 | 429 | 29.058 | +0.114 | 29.022 | +0.203 | 57.526 | 0 | 966 |
| Fishbowl | COM4 | 28.789 | 215 | 28.899 | -0.110 | 26.651 | +0.016 | 3.700 | 0 | 966 |
| PetalFlow | COM4 | 25.816 | 307 | 25.769 | +0.047 | 25.507 | +0.060 | 21.309 | 0 | 486 |
| SphericalHarmonics | COM4 | 12.641 | 1114 | 12.608 | +0.033 | 12.585 | +0.026 | 22.389 | 0 | 1542 |

## Firmware and evidence

Source `bea384e3a6fb6bd829b5a8714398dfb00f359aa8`.
HEX SHA-256 `aec9535ded332646dc148155ba080bdee4e2719521d676e815ee5ef0459ece84`.
ELF SHA-256 `4e0e9dd795e336931c044aa3269b2adc8355101b0cb0a10cb1322576c58bb435`.
Linker-map SHA-256 `fa746d8951c2856ec2801839f2223daba6ab57f789e3fbf964cd1883b0b5fc6d`.

ITCM usage was 183,600 bytes, a zero-byte delta from the previous qualified image. RAM1 and RAM2 variables remained at 313,760 and 520,064 bytes. Total occupied flash grew by 3,064 bytes.

The recipe plans steady work separately from Knotwork departure sections and splits the flash veneer bank. The unchanged 501 prior gated body starts and both cache and memory gates were verified. An independent clean build reproduced the tested HEX and manifest. The palette-gap change 8c5c1e077 landed during this sweep and represents a separate firmware revision.

The archive is `build/prof/full-image-bea384e3a/`. It contains the full
two-board transcripts, qualification JSON and paired ELF/map/HEX artifacts.

| Port | Raw log SHA-256 | Upload and serial transcript SHA-256 |
|---|---|---|
| COM3 | `d05638e53ccf3df2cf5e06b6bac7ac2d18c3f7613a5a30c1bf4a9eef6935ce8d` | `a091e01ef28b6b2de4b7f9bdf74ffcff814a71185b12e45b2fc279b940e64b1e` |
| COM4 | `fba4a68ad0dc7ebe17524d6ff44fbcad0abc73ece41900ab434f847d49186330` | `0620b8a9e34472b2e6dff6917353eea33c283bc1e09166254f6e93022807a45b` |
