# PHANTASM rev 1.2 board project

Rev 1.2 is the generator default. The [board index](../README.md) covers shared generation and [release validation](../README.md#validation-and-release).

## Quilter upload

Upload these three files together from this directory:

- [phantasm.kicad_pcb](phantasm.kicad_pcb): unplaced rev 1.2 board.
- [phantasm.kicad_sch](phantasm.kicad_sch): matching rev 1.2 schematic.
- [phantasm.kicad_pro](phantasm.kicad_pro): design rules and the Default net class.

Keep the accompanying symbol and footprint libraries with the project when
opening it in KiCad 10. Every upload must use the board and schematic from the
same revision directory. Rev 1.2 requires placement, routing, and validation
before fabrication.

The rev 1.2 upload board fixes **J1 power at the left edge** and **J2 LED,
J3A SYNC IN, J3B SYNC OUT along the y=0 edge**, in that left-to-right order.
All four wire entries face outward. Each pin has a component keepout for a
10 mm approach with a 2.4 mm insulated-wire envelope. The body keepouts
reserve a further 0.5 mm of assembly clearance around each terminal.
The outline remains **58.28 × 32 mm** with the rev 1.1 mounting-hole centers.
The Teensy, R1/R2/C_SYNC receive filter and C_DEC1 VIN bypass are locked clear
of the top-edge terminals. U1/C_DEC2, R_D1/R_D2, C_IN and the four ID/SHLD solder
jumpers are also locked. The remaining parts, including the R_S/R_PD
hand-solder lands, are staged below the board outline. Read the terminal pin
and ID-jumper legends on the back.

C_DEC1's VIN trace and the D3 receive-filter traces (R1, R2, C_SYNC) are
pre-routed as locked F.Cu tracks with three ground vias.

Rev 1.2 omits the J4 debug header and SERIAL1_TX connection; Teensy pin 1 is
unconnected. R_MEN and MASTER_EN remain part of the sync control circuit.
Probe power directly at the Teensy; diagnostics use its USB connector.

**Cut the Teensy VIN/VUSB link before installing the Teensy.** With the link
intact, the rotor's 5 V rail can back-feed the USB host. Verify J1 polarity
before connecting a harnessed board. A reversed J1 ground can short through
the sync, strip or USB ground independently of Q_REV.

Start a fresh Quilter job with this complete revision pair. Confirm all four
connectors appear as pre-placed parts and the job preserves their wire
approaches, the pre-routed tracks and the ground vias.
[Quilter preserves the positions and rotations of pre-placed components](https://docs.quilter.ai/design-parameters/pre-placed-components).
The [archived routed candidate](routed/README.md) predates this layout.

The rev 1.2 schematic wires C_DEC1 directly to U_MCU VIN and C_DEC2 directly to U1 pin 14
to make their bypass assignments explicit. Both are 100 nF and preplaced on the
PCB. [Quilter prioritizes direct schematic wires when assigning bypass capacitors](https://docs.quilter.ai/placement-constraints/bypass-capacitors).
Start a fresh job to redetect the constraints; replacing files can retain an
existing incorrect assignment. Verify these two rows before submitting.

The rev 1.2 bypass table must contain only those two decouplers; remove C_IN
(bulk storage), C_LF (filter damping), and C_SYNC (signal filtering) from that
table. In Power Nets, keep 500 mA sizing for all five detected supply nets and
turn off **Attempt Power Pour** for each. These are Quilter job settings;
there is no documented KiCad property to import these exclusions or pour flags.
After correcting the job, duplicate it to reuse its design parameters and
physics constraints for subsequent runs.

In Quilter, preserve the uploaded four-layer stackup and select **Preserve copper
on internal layers**. Also add **GND plane In1.Cu** and **GND plane In2.Cu**
by name to the job's **Preserved Pours** table. Quilter deletes and regenerates
pours absent from that table; preserving an internal pour also requires preserving
the stackup. See [Quilter's preserved-pour setup](https://docs.quilter.ai/design-parameters/preserved-pours).
The board's schematic links identify related components.

The stackup is **Signal / GND / GND / Signal**. Both inner layers have GND
pours and the user names `GND` and `Ground`, matching
[Quilter's ground-layer naming rules](https://docs.quilter.ai/using-quilter/prepare-your-input-board-file).
Confirm both inner layers are classified as Ground in Quilter's stackup editor.
Its no-power-layer info is expected: this design uses two ground reference
planes, with the supply rails routed on the outer layers.

## Hardware and firmware

Rev 1.2 selects **ENIG** copper finish; the shipped rev 1.1 board uses
**Lead-Free HASL**. This is a revision-specific fabrication change.

### Terminal-block clearance

The generator uses **GCT TBC05-02-1-G-G** for J1 (board power) and
**TBC05-03-1-G-G** for J2 (LED signals), J3A and J3B (sync). J4 is absent from rev 1.2.
The [GCT mechanical drawing](https://www.farnell.com/cad/4513152.pdf) specifies
2.54 mm pitch, 1.3 mm PCB holes, and bodies **5.48 × 6.5 mm** (two positions)
or **8.02 × 6.5 mm** (three positions), 8.5 mm high.

Each terminal footprint reserves its body plus 0.5 mm on every side with a
front courtyard and a footprint-local component keepout. Traces, vias and
copper pours remain allowed beneath the plastic body. The placed draft packs
against the larger reservation; the unplaced output locks these connectors
at `TERMINAL_EDGE_PLACEMENTS_1_2` and checks the wire approaches against the
front courtyards and mounting reservations. On the routed board, trial-fit
the actual ferrules, screw tool and harness, including the cable bend radius,
Teensy USB plug and rotor clearance.

The committed rev 1.1 boards still carry pin-header footprints. Matching pin
pitch alone does not establish body or drill clearance for these terminals.
J1 remains pin 1 = +5 V, pin 2 = GND; the terminal block is not polarized.

### Sync circuit

Every master and follower uses the same PCB, populated parts, and pin map.
The ID straps select the role; `MASTER_EN` still gates both U1 channels C/D.

The back silkscreen uses these legends for the LED and sync pins.

| Connector | Pin | Legend | Signal |
|---|---|---|---|
| J2 LED OUT | 1 | `D` | DATA |
| J2 LED OUT | 2 | `G` | GND |
| J2 LED OUT | 3 | `C` | CLK |
| J3A SYNC IN and J3B SYNC OUT | 1 | `S` | SYNC_BUS |
| J3A SYNC IN and J3B SYNC OUT | 2 | `G` | GND |
| J3A SYNC IN and J3B SYNC OUT | 3 | `H` | SHIELD |

| Signal | Connections | Master | Follower |
|---|---|---|---|
| `FRAME_SYNC` | Teensy D3, R1/R2 divider, C_SYNC 220 pF | Receive-only, echo ignored | Receive with pad hysteresis |
| `SYNC_TX` | Teensy D4, U1 pin 9, R_TX 10 kΩ to GND | Sync pulse output | Output held LOW |
| `MASTER_EN` | Teensy D5, U1 pins 10/13, R_MEN pull-up | LOW after TX initialization | HIGH |

`R_TX` holds U1's SYNC_TX input low and `R_DATA_PD` and `R_CLK_PD` hold
its LED inputs low while the Teensy pins are high impedance. `R_TX`,
`R_DATA_PD`, `R_CLK_PD` and `R_MEN` use the same 0603 10 kΩ part (C25804).

U1 is the [TI SN74LV125ATPWR](https://www.ti.com/lit/ds/symlink/sn74lv125at.pdf),
a 5 V TTL-input buffer with the rev 1.1 SN74AHCT125's pinout on a TSSOP-14 land.
The datasheet specifies 5 µA maximum power-off leakage with VCC = 0 and
0–5.5 V applied to the output. This limits current through a powered-off
follower's U1 output when the master drives SYNC_BUS high. The receive
divider still loads the bus and can inject current into an unpowered Teensy
through R1. A partially powered board has different conditions from VCC = 0.

TI specifies a **7 V absolute maximum** at U1 pin 8 in the high-impedance
or power-off state (datasheet §5.1). D_BUS
([Bourns CDSOD323-T08L](https://www.bourns.com/data/global/pdfs/CDSOD323-TxxLC.pdf))
has an 8 V standoff and a maximum clamp voltage of 13.4 V at 1 A. A SYNC_BUS
transient can therefore drive pin 8 above its rating through R_S.

Confirm [C2675655](https://www.lcsc.com/product-detail/C2675655.html) availability
and U1 pin 1 in the assembly preview. On the routed hardware, scope SYNC_BUS
and FRAME_SYNC on a powered follower while another follower's supply falls,
remains off and returns. Confirm the powered receiver keeps its pulse margin
and the inactive board's logic rail stays down with J1 and USB disconnected.
Measure U1 pin 8 during bus transients with the follower's output disabled
and again with the follower unpowered.
Check LED data and clock at the load during reset and normal operation.

R_MEN pulls `/OE` to the Teensy's 3V3 rail, which can rise after U1's 5 V
supply. The separate SYNC_TX input and R_TX keep the driver input low while
the Teensy starts, breaking the rev 1.1 receive-to-transmit feedback path.
Use the matching rev 1.2 firmware.

**Firmware compatibility:** `HS_PHANTASM_BOARD_REV` comes from
`[phantasm_common] board_revision` in `platformio.ini`, which defaults to `11`.
Build rev 1.2 with `pio run -e phantasm_rev12`, or set `board_revision = 12`
for all Phantasm environments. The rev 1.2 pin map transmits on D4, configures
D3 as input with HYS, and initializes D4 LOW as an output on every board before
enabling the master. Followers keep D4 LOW; only the master emits pulses.
Regenerating the board replaces `phantasm.kicad_pcb`, including any placement
and routing saved in it. It leaves the firmware build flags, `routed/` and
the rev 1.1 board unchanged.
