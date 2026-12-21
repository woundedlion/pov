# Design specs

Every spec carries its own status banner; the lines below repeat it.

## Rendering

| Document | Status and scope |
|---|---|
| [palette_pattern_modulation.md](palette_pattern_modulation.md) | IMPLEMENTED. Shared pattern sources feed independently owned, ordered color-modulation stages. |
| [polar_preset_departures.md](polar_preset_departures.md) | IMPLEMENTED FOR COLUMN SHADERS. Crumble and Melt drain a frozen or moving preset toward the physical south pole. |

## Phantasm hardware

| Document | Status and scope |
|---|---|
| [phantasm_pcb_spec.md](phantasm_pcb_spec.md) | SPECIFIED; the body describes committed rev 1.1 artifacts; the committed rev 1.2 project requires placement and routing. The routed board is committed, with two recorded deviations — the §11.1 hand-solder lands and R-PWR-7's J1 keying are unmet by the shipped copper, each carrying a deviation block. Source of truth for the KiCad schematic and layout of the per-segment carrier board (`hardware/phantasm/`). One identical PCB ×4 is qualified; the N=8 profile is compile-tested only. |
| [phantasm_frame_sync_spec.md](phantasm_frame_sync_spec.md) | IMPLEMENTED, with section 11.3 hardware measurement of the worst-case interrupt-mask window still open. One-wire flywheel sync; protocol core `hardware/pov_sync.h`, device shell `hardware/pov_segmented.h`. |
| [phantasm_flash_layout.md](phantasm_flash_layout.md) | Schema 2 offline search is implemented. [Five proposed phases](phantasm_flash_layout.md#delivery-sequence) cover measurement, replay and trace coverage, search, robustness and device qualification. |

Related index: [on-device effect profiles](../profiles/README.md).
