# Design specs

Every spec carries its own status banner; the lines below repeat it.

## Rendering

| Document | Status and scope |
|---|---|
| [palette_pattern_modulation.md](palette_pattern_modulation.md) | IMPLEMENTED. Shared pattern sources feed independently owned, ordered color-modulation stages. |
| [Fragment inputs for Pullback materials](pullback_fragment_inputs.md) | PROPOSED. Knotwork supplies strand attributes to a Pullback material. A forward edge fixture based on PlacedRingField tests reuse. |
| [Medial weave for spherical solids](filigree_medial_weave.md) | PROPOSED. Reusable strand topology, crossing coverage, and shader composition for Filigree. |
| [Four-stroke apparent motion shader](four_stroke_edge_induced_apparent_motion_specification.md) | PROPOSED. Continuous motion headings, a shared four-beat color sequence, and geometry adapters for pullback and forward rendering. |
| [Branching growth](branching_growth.md) | PROPOSED. Fixed-capacity growth simulation, frame-time and column-time Plot strokes, a Scan polyline shape, and workbench parameter parity. |
| [pullback_source_morph.md](pullback_source_morph.md) | IMPLEMENTED. Shader-workbench preset authoring (rail, edges, transition preview, live sliders) and a per-preset `MIXED_ENUM` planar source kind that morphs across preset transitions; expected ITCM cost 0 B. |

## Phantasm hardware

| Document | Status and scope |
|---|---|
| [phantasm_pcb_spec.md](phantasm_pcb_spec.md) | SPECIFIED; the body describes committed rev 1.1 artifacts; the committed rev 1.2 project requires placement and routing. The routed board is committed, with two recorded deviations — the §11.1 hand-solder lands and R-PWR-7's J1 keying are unmet by the shipped copper, each carrying a deviation block. Source of truth for the KiCad schematic and layout of the per-segment carrier board (`hardware/phantasm/`). One identical PCB ×4 is qualified; the N=8 profile is compile-tested only. |
| [phantasm_frame_sync_spec.md](phantasm_frame_sync_spec.md) | IMPLEMENTED, with section 11.3 hardware measurement of the worst-case interrupt-mask window still open. One-wire flywheel sync; protocol core `hardware/pov_sync.h`, device shell `hardware/pov_segmented.h`. |

Related index: [on-device effect profiles](../profiles/README.md).
