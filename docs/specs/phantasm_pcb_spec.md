# PHANTASM Segment Board — PCB Design Specification

**Revision scope:** the body below describes the committed rev 1.1 artifacts,
with revision-tagged connector and BOM rows for rev 1.2.
The generators default to **rev 1.2**; `--revision 1.3` selects the independent
[experimental differential-sync project](../../hardware/phantasm/1.3/README.md).
The following rev 1.2 changes supersede the
pin map, connector list, channel-C input, BOM and net table below:

- U1 is the [SN74LV125ATPWR](https://www.ti.com/lit/ds/symlink/sn74lv125at.pdf),
  a TSSOP-14 TTL-input buffer with a 5 µA maximum output leakage at VCC = 0
  and an applied output voltage up to 5.5 V. This limits the power-off current
  through the driver's connection to SYNC_BUS. Qualify bus levels and timings
  across follower power loss and restoration, with the normal receive
  dividers connected.
- Teensy **D3 / FRAME_SYNC** is receive-only on every board, connected to R1,
  R2 and C_SYNC; it is disconnected from U1 pin 9.
- Teensy **D4 / SYNC_TX** drives U1 pin 9. Populate **R_TX = 10 kΩ, 0603,
  C25804** from SYNC_TX to GND on every board, defining the input during reset.
- All master/follower boards remain identical. ID straps select the role;
  MASTER_EN and its pull-up retain their sync-control connections. Firmware must
  initialize D4 LOW as an output before enabling the master, hold it LOW on
  followers, and emit master pulses on D4. D3 remains an input with HYS.
- `R_DATA_PD` and `R_CLK_PD` each pull an LED buffer input to GND through
  10 kΩ (0603, C25804), holding both inputs low during Teensy reset. The GND
  net also contains R_TX. The receive divider and 220 pF filter, switched bus
  pulldown, and bus connectors retain their values.
- J4 is omitted, along with its SERIAL1_TX connection. Teensy pin 1 is explicitly
  unconnected. The +3V3, GND and MASTER_EN nets lose only their J4 connections;
  R_MEN remains required. Power probing uses the Teensy pins and diagnostics
  use USB, with no replacement debug header or test pads.

The rev 1.2 placement input fixes J1 at the left edge and J2, J3A and J3B in
that order along the y=0 edge. All four wire entries face outward. The
58.28 × 32 mm outline and the four rev 1.1 mounting-hole centers carry over.
Each terminal reserves its plastic body plus 0.5 mm assembly clearance and a
10 mm by 2.4 mm wire approach for each pin. The Teensy and its local circuits
sit clear of those approaches.
The rev 1.2 Quilter input locks R1, R2 and C_SYNC together beside Teensy D3.
It pre-routes their FRAME_SYNC connections on F.Cu and provides local ground
vias for C_SYNC and R2. Preserve these traces and vias when routing the board;
the high-impedance receive node must not be redistributed across the card.
C_DEC1 also has a direct pre-routed connection to VIN and a local ground via;
proximity of the capacitor body alone does not constrain the supply-loop length.
Trial-fit wire ferrules, screw access and cable bends on the routed board in
the actual rotor. Verify J1 polarity before connecting any powered harness.

The rev 1.2 project in `hardware/phantasm/1.2/` requires placement and routing.
Firmware requires `HS_PHANTASM_BOARD_REV=11` for rev 1.1 or
`HS_PHANTASM_BOARD_REV=12` for rev 1.2; missing or unsupported values fail compilation.
The `phantasm`, `phantasm8`, `profile`, `profile_o3` and `bench` PlatformIO environments
explicitly select rev 1.1. Before building for rev 1.2, change the selected environment's
`HS_PHANTASM_BOARD_REV` build flag in `platformio.ini` to `12`. Arduino and VMicro
builds must declare the same flag. Rev 1.2 keeps D3 as an input with hysteresis on every
board, parks D4 LOW before enabling the master, and transmits master pulses on D4.
The committed routed fabrication artifacts remain rev 1.1; see
[the hardware revision notes](../../hardware/phantasm/1.2/README.md).

**Status: SPECIFIED; the routed board is committed, with two recorded deviations.** The
schematic and layout this document specifies ship in `hardware/phantasm/` and pass the gates
that project's README lists, but the committed copper does not meet every requirement here:
the §11.1 hand-solder lands and R-PWR-7's J1 keying are both unmet, each recorded in a
deviation block beside the requirement it qualifies. §11.2 collects the order/layout items
owed before fab. `hardware/phantasm/1.1/README.md` is the as-built record.

Source of truth for the KiCad schematic + layout of the per-segment carrier board.
The qualified configuration builds one identical PCB **×4**; a 2-bit solder
strap selects segment 0 (master/conductor) or segments 1–3 (flywheel slaves).
The compile-tested N=8 firmware profile builds the same PCB ×8 and reads ID2;
that rotor configuration is not mechanically qualified.

Companion documents:
- [phantasm_circuit.svg](../phantasm_circuit.svg) — the wiring schematic this spec formalizes.
- Firmware contracts: [pov_segmented.h](../../hardware/pov_segmented.h), [pov_sync.h](../../hardware/pov_sync.h), [dma_led.h](../../hardware/dma_led.h).

---

## 1. Scope & system context

- **Qualified rotor:** The N=4 build has 4 boards co-rotating at **480 RPM**.
  N=8 requires a separate mounting, balance, cable, and swept-envelope design.
- **Per board:** the PCB is a **logic controller card** — 1× Teensy 4.0 (3.3 V logic) + 1× 74AHCT125
  level shifter @ 5 V + sync conditioning. It drives one HD107S segment's **data (DI/CI)** (72 px at
  N=4 or 36 px at N=8) and
  carries only **logic current (~0.15 A)** — the strip's 4.3 A power does **not** flow through the card.
- **LED power is injected off-board (§2.3).** Heavy +5 V/GND runs from the rotor busbar **directly to
  each strip's injection point** (bulk cap there), bypassing the card. The card provides DI/CI plus a
  **dedicated low-current signal-GND** that ties to the strip's ground at the **strip (load) end** —
  keeping the 4.3 A return's IR drop out of the data reference (R-SI-2).
- **Crosses the slip ring:** **+5 V** and **GND** only, on **two separate runs** — a heavy LED-power
  feed to the strips and a light logic feed to the cards. SYNC and SPI stay entirely on-rotor.
- **Shared between boards:** one **SYNC** wire (multidrop bus) + the power rails.
  **Nothing high-speed is shared** — each board's 24 MHz SPI data is local to its own strip.
- **Inter-board sync cable:** **Belden 8451** (shielded twisted pair, 2× 22 AWG + foil +
  drain), daisy-chained board→board. One conductor = **SYNC**, the other = its **GND return**
  (tight pair, small loop); the overall **shield is grounded at a single point — the master**
  (§4.4, §7). 5 V/GND power is distributed on the separate heavy rotor rail/busbar, **not** on
  this pair.
- **Assembly:** **partial PCBA** — low-mass SMD parts reflow-placed by the house; heavy/mechanical
  through-hole parts hand-soldered. See §11.

### 1.1 Teensy 4.0 pin map (rev 1.1 firmware)

| Teensy pin | Net | Direction | Notes |
|---|---|---|---|
| 1 (TX1) | **SERIAL1_TX** → J4 pin 4 | reserved | Routed for a future UART debug output; current firmware does not initialize or drive `Serial1`. Firmware diagnostics use USB `Serial`. |
| 11 (MOSI) | LED **DATA** → DI | out | → '125 ch A → 33 Ω → strip DI |
| 13 (SCK)  | LED **CLK** → CI  | out | → '125 ch B → 33 Ω → strip CI |
| 3 (rev 1.1; rev 1.2 receive only) | **FRAME_SYNC** | in/out | OUTPUT on master, INPUT on slaves (mutually exclusive); drive via '125 ch C, receive via divider |
| 5  | **MASTER_EN** | out | LOW on master; gates '125 ch C and D `/OE`; **R_MEN 10 kΩ pull-up → 3V3** (disabled after 3V3 rises; see R-LS-5) ([pov_segmented.h — PIN_MASTER_EN, run_show()](../../hardware/pov_segmented.h)) |
| 21 | **ID0** | in (PULLUP) | strap bit 0; ground = bit set |
| 22 | **ID1** | in (PULLUP) | strap bit 1; ground = bit set |
| 23 | **ID2** | in (PULLUP) | strap bit 2 — read at N=8; unread at N≤4 |
| VIN | **+5 V** | power in | logic rail only (`+5V_LOGIC`, post-bead, R-PWR-5); the strip rail is injected off-board (§2.3) |
| GND | **GND** | power | common return |
| 3V3 | **+3.3 V** | power out | on-board regulator; sources **R_MEN** (mandatory) + J4 |

SPI clock = **24 MHz** ([pov_segmented.h SPI_CLOCK_HZ](../../hardware/pov_segmented.h)). Lay out the fast nets to be
clean to **≥30 MHz** so headroom exists.

---

## 2. Power

### 2.1 Budget

**Controller card (on-board):**

| Load | Peak | Notes |
|---|---|---|
| Teensy 4.0 | ~0.1 A | |
| 74AHCT125 + dividers | < 5 mA | |
| **Card total (peak)** | **≈ 0.15 A** | low-current board: 1 oz copper, small connectors |

**LED power (off-board, §2.3):** Each N=4 HD107S 72-pixel segment draws ≈ **4.3 A** peak; each N=8
36-pixel segment draws ≈ **2.2 A** (60 mA/pixel, full white). Power uses the separate harness —
**never the card**. Both profiles retain 288 LEDs and an aggregate ≈ **17 A** at the slip ring.

### 2.2 Requirements — controller card

- **R-PWR-1** Logic power enters on a **small** TH connector (J1), `+5 V`/`GND`, carrying **~0.5 A** through a connector rated for **~1 A**
  (card draws ~0.15 A). This is the **light logic feed**, separate from the LED-power harness (§2.3).
  **J1 must remain at or above 4.75 V at the board terminals under the hot operating
  load**, including harness and connector drop. Verify this at the rotor, not only
  at the supply. The documented 0.15 A series-drop budget leaves about 90 mV above
  U1's 4.5 V minimum; a higher load or post-trip fuse resistance requires a new
  measured rail budget before operation.
- **R-PWR-2** Card copper carries only ~0.15 A → **1 oz is sufficient**, no heavy pours. Strip 5 V/GND
  sizing lives off-board with the power harness (§2.3, R-PWR-10).
- **R-PWR-3 — Bulk moves off-board.** The **1000 µF strip bulk is at the off-board injection point**
  (§2.3, R-PWR-11), **not** on the card. The card keeps only a small **C_IN (≥100 µF)** on its logic feed.
- **R-PWR-4** **0.1 µF (C_DEC)** decoupling at the Teensy VIN pin and the U1 Vcc pin, within 3 mm,
  short via to the ground plane; plus **C_LF** on the logic rail (R-PWR-5).
- **R-PWR-5 — Logic rail filter.** The reverse-protected **+5V_PROT** node (Q_REV source) feeds the
  ferrite bead (≈600 Ω @ 100 MHz) → **+5V_LOGIC** (Teensy VIN + U1 Vcc + C_DEC + R_LF; C_LF is on LF_DAMP after R_LF). The
  bead carries only the **~0.15 A logic branch**, isolating it from conducted noise on the shared rotor
  rail. **Damp the bead-LC** — a bead into a low-ESR ceramic is a high-Q tank that *peaks* noise at f₀:
  a **small series R (default 1–2 Ω, R_LF) ahead of C_LF**, or a few µF of **tantalum/ESR cap** in
  parallel, or a **lossy bead**. Size R_LF for C_LF ripple current and damping power; it is not in the
  0.15 A logic-load path. **C_LF DC-bias:** a 1206 10 µF X5R
  derates to ~6 µF at 5 V → use a **22 µF** part (or the tantalum option, which also damps).
- **R-PWR-6** With the 1000 µF off-board (§2.3), the card's only electrolytic is **C_IN (≥100 µF)** —
  retain it with RTV and place it (and the connectors/Teensy) toward the hub for balance (R-MECH-2).
- **R-PWR-7 — Reverse protection collapses to logic-only.** The card carries ~0.15 A, so a **small
  series Schottky or P-FET (Q_REV) on the logic feed** is enough — the 4.4 A ideal-diode problem (and
  its body-diode-orientation / SOA subtleties) is **gone with the LED current**. Still **key/polarize
  J1**. Q_REV blocks a reversed feed from the logic rail, but reversal drives the card's GND plane to
  +5 V. USB ground, J2 pin 2 (SIG_GND), or J3A/J3B pin 2 can connect that plane to supply
  return, shorting the supply through the USB cable, strip ground lead, or 22 AWG sync conductor.
  F1 is in the J1 +5 V leg and does not fuse any of these return paths. The **LED-power harness
  gets its own protection/keying off-board** (§2.3).
  > **This requirement is not met by the committed routed board.**
  > **J1 ships unkeyed.** Both committed artifacts carry
  > `Connector_PinHeader_2.54mm:PinHeader_1x02_P2.54mm_Vertical`, a plain 0.1″ header with no
  > key, no shroud and no locking ramp, so nothing mechanically stops the +5 V/GND feed going on
  > backwards and leaves the unfused GND-plane fault above reachable in practice; cutting
  > VIN/VUSB per R-ASM-7 does not disconnect USB, J2, or J3 grounds. The
  > harness carries the polarity marking — **verify J1 polarity before connecting it on any
  > harnessed card.** `gen/board.py` selects GCT TBC05-02-1-G-G for J1.
  > This screw terminal is also unkeyed, so polarity verification remains required.
  > The generator reserves its full body and uses 1.3 mm drills; this does not
  > repair the shipped board. The assembly gate excludes headers and terminal
  > blocks as hand-soldered. Full as-built detail is in
  > `hardware/phantasm/1.1/README.md`.
- **R-PWR-8 — Per-card overcurrent.** The card's ~0.15 A logic feed wants only a **small fuse/PTC (F1,
  ~0.5–1 A)** at J1, or documentation that it's covered upstream. (Strip overcurrent lives with the
  power harness — §2.3, R-PWR-12.)
- **R-PWR-9 — Aggregate + inrush (upstream).** The slip ring + upstream feed still carry **≈17 A peak**
  (4 × 4.3 A at N=4 or 8 × 2.2 A at N=8) on the **heavy LED-power run**; **soft-start / inrush limiting lives upstream** at the
  PSU / slip-ring distribution. The big ~1 mF bulk is now at the strip injection points (§2.3,
  R-PWR-11), off the cards, so per-card inrush is just the small C_IN.

### 2.3 Power injection (off-board)

Each segment's peak current (4.3 A at N=4, 2.2 A at N=8) is delivered by a **separate heavy harness
from the rotor busbar straight to its strip**, bypassing the controller cards. This makes the card low-current and electrically
quiet (R-SI-2).

- **R-PWR-10 — Heavy feed sizing & cable.** Size the busbar/harness 5 V/GND for the configured
  segment current (**4.3 A at N=4, 2.2 A at N=8**) at
  < 250 mV drop and acceptable rise. Use **16–18 AWG
  or a busbar** — **not** the 22 AWG Belden 8451 sync pair (≈0.28 V drop over ~2 ft at 4.3 A, and it's a
  signal cable). The heavy feed **may run alongside the shielded sync 8451** (the sync's shield + twist +
  RC + deglitch tolerate it), but it stays a **separate conductor** — never share the sync pair's
  conductors or shield for power, and cross power/sync at ~90° where they meet. Its own
  reverse-protection/keying lives here.
- **R-PWR-11 — Bulk at the injection point.** Put the **1000 µF (2200 µF for margin)** bulk
  electrolytic **at each strip's 5 V/GND injection point**, `+` to 5 V — right where the 4.3 A transient
  is sourced. This point is also the **ground star**: the card's signal-GND meets the strip ground here
  (R-SI-2, §6).
- **R-PWR-12 — Per-strip fusing.** State whether each strip's 4.3 A feed is fused at injection or
  protected upstream — don't leave it implicit.

---

## 3. Level shifter — 74AHCT125 (U1, SOIC-14, Vcc = 5 V)

Teensy 4.0 is **3.3 V and NOT 5 V tolerant**. AHCT reads 3.3 V as a valid TTL HIGH and
drives a clean 5 V output — the correct in-spec 3.3 → 5 V up-shifter.

| Ch | Input (3.3 V) | Output (5 V) | `/OE` | Series R | To |
|---|---|---|---|---|---|
| A | Teensy 11 DATA | DI | tied LOW (always on) | **33 Ω** | strip DI (J2) |
| B | Teensy 13 CLK | CI | tied LOW (always on) | **33 Ω** | strip CI (J2) |
| C | Teensy 3 SYNC-OUT (rev 1.1; D4 in rev 1.2) | SYNC bus | **Teensy 5 (MASTER_EN)** | **100 Ω** | SYNC bus (J3) |
| D | **tie input → GND** | `SYNC_PULLDOWN` | **Teensy 5 (MASTER_EN)** | **10 kΩ (R_PD)** | master-only bus idle pull-down |

- **R-LS-1** Series terminations sit **at the '125 output pin** (source termination): 33 Ω on
  DATA/CLK, 100 Ω on SYNC-OUT.
- **R-LS-2** Channel C `/OE` is driven by Teensy **pin 5**. Only the master (pin 5 = LOW) enables
  SYNC-OUT; DATA/CLK channels have `/OE` tied LOW so they are always active on every board.
- **R-LS-3** Channel D automatically switches the single bus idle pull-down. Tie its input to
  **GND**, connect its `/OE` to **MASTER_EN**, and connect its output to the ground-side of
  **R_PD = 10 kΩ**. The master drives MASTER_EN LOW, enabling a LOW output through R_PD; every
  slave drives MASTER_EN HIGH, making channel D high-impedance. This guarantees one populated
  pull-down without board variants or hand-soldering SMD components.
- **R-LS-4** **U1 is SMD (SOIC-14), reflow-placed by the PCBA house** (§11). SOIC is strictly better
  than DIP here — lower profile, low mass, no socket/shunt to sling off at 480 RPM, so no RTV needed.
  Part = **SN74AHCT125** (e.g. SN74AHCT125DR). The 5 V-tolerance caveat below is about signal
  *direction*, not package.
- **R-LS-5 — Hold sync transmission inactive through power-up.** Ch C `/OE` is MASTER_EN (Teensy pin 5),
  which **floats from power-on until the first statement of `setup()` parks it disabled**
  ([pov_segmented.h — PIN_MASTER_EN, park_sync_out()](../../hardware/pov_segmented.h));
  a floating `/OE` that settles LOW briefly enables a slave's bus driver — the transient phantom-master
  hazard. Fit a **pull-up R_MEN (10 kΩ) on pin 5 → 3V3** (not 5 V — keeps pin 5 safe; 3.3 V is a solid
  AHCT TTL HIGH = `/OE` disabled once 3V3 is established). R_MEN cannot disable U1
  during the interval when its 5 V rail is live but the Teensy's 3V3 rail has not
  reached a valid HIGH. Rev 1.1 can therefore re-drive SYNC_BUS during power-up;
  firmware parking after reset cannot close this earlier interval.
  **Rev 1.2 is the boot-safety remedy:** the separate SYNC_TX input and its R_TX
  pull-down hold the driver input LOW even while `/OE` is not yet disabled.
  It requires the rev-1.2 firmware pin map and validated routed board.
  *Companion
  (optional):* weak pulls on the ch A/B inputs (Teensy 11/13) to define DATA/CLK during the same
  boot window, since those '125 inputs float too — **intentionally not in the base BOM** (APA102-class
  strips latch no garbage from a brief boot transient; add only if a startup flash is objectionable).

> **Why a divider for sync receive (not a 5 V-tolerant buffer)?** Pin 3 isn't 5 V-tolerant and the
> bus swings to 5 V, so the receive path must down-shift. Now that SMD is in play a 74LVC125A @3.3 V
> *could* do it, but that spends another buffer + channel; the passive R1/R2 divider in §4 is simpler
> and already required (its R2 is pin 3's pull-down). **Keep the divider.**

---

## 4. SYNC bus (the only shared signal)

This section describes the rev 1.1/1.2 single-ended interface. The
[rev 1.3 contract](#revision-13-experimental-differential-sync) below supersedes
its drive, receive, protection, cable, and connector requirements for that
revision only.

Sync is a **low-rate symbol stream**, not a clock: 2 boundary marks/revolution + rare epoch/beacon
([pov_sync.h architecture notes](../../hardware/pov_sync.h)). Boundary pulse pitch ≈ 868 µs; beacon pitch ≈ 434 µs; edges are ≥100 µs apart and pass a
~100 µs firmware glitch filter ([pov_sync_protocol.h glitch_filter_cycles](../../hardware/pov_sync_protocol.h)).

**Topology: single source-terminated multidrop bus.** The master's one '125 channel drives the
shared wire; every board taps it through a high-impedance divider (~25 kΩ). With one 10 kΩ idle
pull-down the total DC load is **≈1.3 mA at N=4** or **≈2.1 mA at N=8**. **No star, no second
buffer** — see §4.3.

### 4.1 Drive path (master only)
- Teensy 3 → '125 ch C → **100 Ω** series → SYNC bus (J3). Gated by `/OE` = pin 5.
- **Source termination is valid because the master sits at a bus _end_** (daisy master→1→…→N−1): the
  100 Ω damps the outgoing edge and absorbs the reflection back at the driver. If the daisy order ever
  changes so the master is mid-bus, single-source-termination no longer applies — re-evaluate.

### 4.2 Receive path (every board)
- SYNC bus → **R1 = 10 kΩ** → node → **R2 = 15 kΩ** → GND. Node ≈ **3.0 V** → Teensy pin 3.
  **R2 = 15 kΩ is the default** (not 18 kΩ): pin 3 is **not** 5 V-tolerant, so this divider is the
  hard clamp. 10k/15k gives 3.0 V nom and **3.15 V at a hot 5.25 V rail** — under the 3.3 V max
  *independent of V_OH*, still ≫ the ~2.3 V Teensy V_IH. (A legacy 18 kΩ alternative would yield
  5.25 × 18/28 ≈ **3.38 V**, over the 3.3 V max and rescued only by V_OH droop — don't ship it on a
  not-5V-tolerant pin.)
- **R-SYNC-1** R2 doubles as pin 3's defined-state pull-down. **Do not add any other pull-down.**
- **R-SYNC-2** One **10 kΩ idle pull-down** on the bus itself. Populate R_PD on every board but
  switch its ground-side with U1 channel D as specified by R-LS-3, so only the firmware-selected
  master connects it. During reset R_MEN disables channels C and D; the receive-divider branches
  still pull an otherwise-undriven bus LOW.
- **R-SYNC-3 — Node RC filter (populate by default).** Fit **C_SYNC ≈ 220 pF** at the pin-3 divider
  node. With R_th = R1‖R2 ≈ 6.0 kΩ this gives **RC ≈ 1.3 µs** — negligible against the 434 µs column
  and pulse pitches of 868 µs (boundary) or 434 µs (beacon), but it attenuates sub-µs BLDC/LED spikes *before* they cross the GPIO
  threshold. The firmware glitch filter ([pov_sync_protocol.h glitch_filter_cycles](../../hardware/pov_sync_protocol.h)) gates edge *spacing*
  (≥100 µs), not *amplitude* — a single fast spike that crosses threshold still registers as a real
  edge and can corrupt a burst count. In this known-noisy environment, **default-populate**; keep the
  value (100 pF–1 nF) tunable. Pair with receiver hysteresis (R-SYNC-7).
- **R-SYNC-4** Master ignores its own echo in firmware; no hardware action needed.
- **R-SYNC-7 — Receiver hysteresis (implemented in firmware).** A slowed edge (R-SYNC-3) into a
  non-hysteresis i.MX RT pad can double-trigger near threshold, so pad **HYS** is enabled on pin 3
  after `pinMode` in [pov_segmented.h](../../hardware/pov_segmented.h) (`portControlRegister(PIN_SYNC_RX) |=
  IOMUXC_PAD_HYS`). No PCB action — listed so layout/firmware stay paired with C_SYNC.

### 4.3 Decision: bus vs. star (resolved — bus)
The 74AHCT125 sources **±8 mA** (datasheet, AHCT class). Eight ~25 kΩ receive dividers plus the
10 kΩ idle pull-down draw **≈2.1 mA**, leaving ≈3.8× DC margin. The longer N=8 daisy still requires
scope validation for edge quality in the assembled rotor.
A star would (a) require a **second
'125 on the master** — its quad already spends all 4
channels on DATA/CLK/SYNC-OUT/SYNC_PULLDOWN — and (b) break the identical-board design, all to clean up edges on
a signal that is 100 µs-paced and software-deglitched. Inter-board skew on a ~1–2 m bus is a few ns
versus a 434 µs column — negligible. **Keep the single bus.** Revisit only if sync rate is ever
raised by orders of magnitude or false triggers are observed on a scope.

### 4.4 Inter-board cable & shield (Belden 8451)
The bus runs board→board on **Belden 8451** (STP, 2× 22 AWG + foil shield + drain). The two
conductors carry the signal pair; the drain handles the screen:
- **R-SYNC-5 — Pair assignment.** Land one conductor on `SYNC` and the other on `GND` at each
  tap (J3A/J3B, §6) so signal and return travel as the twisted pair — small loop area, low
  pickup/emission next to the BLDC and the 4 A LED return (§7). Land each cable's `GND` conductor
  on the plane *adjacent to its own* `SYNC` pin.
  **Accepted DC ground loop:** this cable-GND conductor *and* the heavy rotor busbar both common all
  board GNDs (master→cable→slave→busbar→back), so the twisted pair is **not** an isolated return —
  for a 100 µs-paced, divided, RC-filtered, software-deglitched signal that is acceptable and is the
  chosen tradeoff. If it ever proves noisy, break it with a **small series R or ferrite in the
  cable-GND tap**. (A stated choice, like R-PWR-8/9 — not an oversight.)
- **R-SYNC-6 — Single-point shield.** The cable shield/drain is grounded at **exactly one node —
  the master board** — through jumper **JP_SHLD** (§6). The drain passes through every board's
  connector (bridged in↔out) for continuity, but **JP_SHLD is DNP on slaves**, so the continuous
  shield has one ground reference and forms **no shorted turn** around the rotor. Heatshrink any
  unused drain tail; never ground the shield at two boards.
- **R-SYNC-8 — Bus transient clamp.** Pin 3 is well protected (R1 = 10 kΩ limits its clamp
  current), but the '125 output sits directly on a 1–2 m cable in a BLDC field with no clamp. A small
  **Bourns CDSOD323-T08L TVS (D_BUS) at the bus tap** protects that exposed low-impedance node
  against inductive/ESD transients. Populate it on every board; its 1 pF capacitance does not
  materially load the bus.
  The bus idles LOW; its HIGH pulses can exceed 5 V. The selected T08L has
  8 V working standoff and at most 2 µA leakage at that voltage (25 °C).
  Its maximum clamp voltage at 1 A is 13.4 V;
  verify transient waveforms at the bus and buffer on the assembled rotor.
  See the [Bourns electrical table](https://www.bourns.com/data/global/pdfs/CDSOD323-TxxLC.pdf)
  and [supplier part C1973344](https://item.szlcsc.com/2064882.html).

---

### Revision 1.3: experimental differential sync

**Status: experimental placement input; not qualified for fabrication or
operation.** Revision selection is explicit and writes to its own directory.
Default generation remains rev 1.2. Existing rev 1.1/1.2 artifacts and their
electrical contracts remain independently usable.

- **R-SYNC-13-1 — Differential interface.** Use a THVD2410DR at 3.3 V for
  sync, with U_MCU D4 connected to its D input and D3 to its R output.
  Connect receiver-enable `/RE` to GND. D5 controls active-HIGH driver-enable
  SYNC_DE (DE), with a 10 kΩ pull-down. Give D a 10 kΩ pull-up to 3.3 V. Park the
  unused AHCT125 sync channels with defined inputs and disabled outputs.
  Remove the single-ended divider, C_SYNC, bus pull-down, source resistor,
  and D_BUS protection from this revision.
  Fit 100 nF and 1 µF X7R local bypass capacitors on the transceiver's supply.
  R_DATA_PD and R_CLK_PD are 10 kΩ pull-downs on the AHCT125 LED inputs to
  define DATA/CLK during Teensy reset. DATA uses U1 channel B (pins 5/6)
  and CLK channel A (pins 2/3), with R_D1/R_D2 aligned to J2's pin order.
  Manufacturer part selections are in the
  [revision BOM](../../hardware/phantasm/1.3/README.md#selected-components)
  and the generated schematic fields.
- **R-SYNC-13-2 — Timing and initialization.** Drive idle HIGH and active
  LOW pulses, timestamping the falling receive edge. Master DE stays HIGH
  between pulses; followers hold DE LOW. Initialize DE LOW and TX HIGH
  before enabling the master. Preserve the existing symbol count and pitch.
  Matching firmware support is required; legacy enable polarity is opposite.
  Allow at least 20 µs of stable idle before clearing pending state and arming
  receive interrupts. Initial pulse-width qualification target is at least
  5 µs LOW. No external bus-bias network is fitted; master drives idle actively.
  Loss-of-drive failsafe has up to 18 µs delay and does not establish immunity
  to arbitrary interference on a floating cable.
- **R-SYNC-13-3 — Trunk.** J3A/J3B are four-position connectors with pin 1
  A, pin 2 B, pin 3 GND reference, and pin 4 SHIELD. Join corresponding
  connector nets directly; keep local transceiver branches short. Use a
  specified 120 Ω twisted pair plus a reference connection. Do not use the
  existing nominally 45 Ω Belden 8451 as the specified bus cable.
  The trunk has two ends even when arranged around the rotor; no ring closure.
  The four-board design envelope is at most 1 m per adjacent-board cable and
  3 m total, entirely on the rotor. Preferred cable is Belden 3106A with black
  jacket (color 010), including its separate reference conductor. Belden 3105A
  is an alternative with a separate reference wire or the existing power-ground
  reference, subject to the [grounding checks](../../hardware/phantasm/1.3/README.md#cable-trunk).
  A master-only shield bond is not an inter-board reference-ground connection.
- **R-SYNC-13-4 — Termination.** Fit a jumper-selectable 120 Ω, 1%, 0.5 W resistor
  across A/B on each board. Enable only the two physical endpoint
  terminations. Intermediate boards leave their termination jumpers open.
- **R-SYNC-13-5 — Ground, shield, and protection.** Keep the reference
  conductor and shield separate; LED load returns use their heavy wiring.
  Preserve shield continuity and the optional master-only ground bond.
  Validate local-ground common-mode excursions, unpowered loading, and
  coordinated bus protection. A TVS standoff value alone does not prove
  clamp coordination. Validate the 3.3 V supply budget and place transceiver
  decoupling at its supply pins. Reserve 60 mA of normal external 3.3 V capacity
  for the loaded transceiver and budget 0.25 A for the logic card until measured.
  Revalidate the inherited fuse/filter voltage drop and input overshoot protection;
  the 0.15 A power calculation above does not qualify the rev 1.3 master.
- **R-SYNC-13-PLACEMENT — Front-only access.** Preserve the 58.28 x 32 mm
  outline, four mounting centers and selected parts. Place all components
  on the front, with the USB connector facing left. J1/J2/J3A/J3B form a
  top-edge bank whose north-facing entries are tangential to the hub axis.
  Reserve every terminal's full 2.4 mm-wide, 10 mm-long approach, including
  reference GND and SHIELD, clear of the module, headers, other bodies and
  mounting reserves. R-CON-4 still requires the cables to fan toward the hub;
  R-CON-6 requires jacket strain relief within about 20 mm of the connectors.
  Qualify the actual ferrules, 3106A jacket bend radius, external fan-out,
  clamps and rotor swept envelope by trial fit. No numeric allowable height
  or north-edge harness envelope is specified; measure the actual rotor arm
  before release. The [placement contract](../../hardware/phantasm/1.3/README.md#board-layout)
  records the locked origins and remaining routing gates.
- **R-SYNC-13-6 — Qualification.** Require placement and mechanical review,
  routed net parity, ERC/DRC, and assembled-rotor measurements under motor,
  LED-load, reset, and power-loss disturbances before fabrication release.
  Scope both differential and local-ground-referenced bus voltages and
  receiver outputs; establish voltage margin, pulse fidelity, timing skew,
  and idle noise margin. Qualify supplier parts for a revision-specific BOM.

- **R-SYNC-13-7 — Local protection branch.** Fit a CDSOT23-SM712 cable-side
  array and a 10 Ω, 1% CRCW060310R0FKEAHP pulse-proof resistor in each local
  A/B branch. The trunk and termination remain cable-side of the resistors.
  THVD2410 provides voltage headroom above the TVS's specified +26 V/-14 V
  clamp at 17 A; THVD1410's ±18 V absolute limits do not. Qualify layout
  overshoot and pulse energy before claiming system immunity. The populated
  interface is constrained by TVS standoff (-7 V/+12 V), not the IC's wider
  common-mode/fault range, and is not rated for sustained ±70 V faults.
  Target each bus pin within -5 V to +10 V relative to every local ground and
  settled differential magnitude of at least 1.0 V under operating disturbances.
  Keep each local branch at most 30 mm of copper per conductor, with A and B
  length-matched, and connector untwist at most 10 mm;
  establish trace geometry from the actual fabricator stackup.

See the [prototype workflow](../../hardware/phantasm/1.3/README.md) for generation,
assembly wiring, firmware requirements, and the validation checklist. The
[THVD2410 datasheet](https://www.ti.com/lit/ds/symlink/thvd2410.pdf) defines the
device limits; the [RS-485 design guide](https://www.ti.com/lit/pdf/slla272)
defines the cable and termination model.

## 5. Hardware ID strap (pins 21 / 22 / 23)

Straps are `INPUT_PULLUP`; firmware reads **log2(N) of them**, inverts, and masks:
`segment_id = (~raw) & (N−1)` ([pov_segment_map.h decode_segment_id](../../hardware/pov_segment_map.h)). **Grounding a strap
sets its bit; all straps open = ID 0 = master.** N=4 reads ID0/ID1; the compile-tested N=8 profile
also reads ID2. N must be a power of two ≤ 8.

### 5.1 Truth table (built config, N = 4)

| Segment | Role | pin 21 (ID0) | pin 22 (ID1) |
|---|---|---|---|
| **0** | arm A north / master | open | open |
| **1** | arm A south | **→ GND** | open |
| **2** | arm B north | open | **→ GND** |
| **3** | arm B south | **→ GND** | **→ GND** |

At N=4, **ID2 is unread**. Its physical jumper state does not affect the decoded ID, but leaving it
open keeps the assembly compatible with the default profile.

### 5.2 N=8 firmware profile

N=8 uses eight independent 36-pixel strip inputs. Each arm has two northern bands in increasing-y
order and two reversed southern bands running from the S pole toward the junction.

| Segment | Row band / role | ID0 | ID1 | ID2 |
|---|---|---|---|---|
| **0** | arm A, rows 0–35 / master | open | open | open |
| **1** | arm A, rows 36–71 | **→ GND** | open | open |
| **2** | arm A, rows 143–108 (reversed) | open | **→ GND** | open |
| **3** | arm A, rows 107–72 (reversed) | **→ GND** | **→ GND** | open |
| **4** | arm B, rows 0–35 | open | open | **→ GND** |
| **5** | arm B, rows 36–71 | **→ GND** | open | **→ GND** |
| **6** | arm B, rows 143–108 (reversed) | open | **→ GND** | **→ GND** |
| **7** | arm B, rows 107–72 (reversed) | **→ GND** | **→ GND** | **→ GND** |

The firmware and sync simulator cover this profile. The PCB exposes the required strap, but the
eight-board rotor is not approved for operation until its mounting, dynamic balance, wiring strain
relief, and swept envelope are mechanically qualified.

### 5.3 Implementation
- **R-ID-1** Break out **pins 21, 22 and 23 (ID0/ID1/ID2)** to pads, each with a **GND pad/via within
  ~5 mm** — ID2 is read only by the 8-segment profile. The role is set by a **short soldered wire-link** (or
  a stuffed 0 Ω / closed solder-jumper) from the pin pad to its GND pad, per the table. "Open" straps
  get nothing — the on-die pull-up holds HIGH.
- **R-ID-2** **The grounded link is the load-bearing connection.** Its failure mode is an *open*,
  which reads HIGH and clears that ID bit, assigning the board another segment's role.
  If all grounded ID links open, the board becomes **a phantom second master** and causes
  sync-bus contention ([pov_segmented.h read_id](../../hardware/pov_segmented.h)). Use a fully soldered link
  (not a removable header/shunt — it can sling off at speed). Keep the link short and tack with RTV.
- **R-ID-3** **No external pull-downs** on the straps (would invert the decode). **Pull-ups are
  safe**: optionally provide a **DNP 10 kΩ pull-up footprint on ID0 → 3.3 V** to harden the
  open/master state against a cold strap ([pov_segmented.h read_id](../../hardware/pov_segmented.h)).
- **R-ID-4** **Silkscreen the truth table** beside the straps and a large **board-ID digit field**,
  so each board's role is readable during balancing/assembly. Mark "MASTER = ALL ID OPEN."

---

## 6. Connectors and jumpers

| Ref | Function | Pins | Type / rating | Pinout | Revision |
|---|---|---|---|---| --- |
| **J1** | Logic power in (light feed) | 2 | GCT TBC05-02-1-G-G TH terminal, unkeyed (R-PWR-7) | `+5 V`, `GND` | 1.2 |
| **J2** | Strip **signal** out | 3 | GCT TBC05-03-1-G-G TH terminal | `DI` (DATA, post-33 Ω), `SIG_GND`, `CI` (CLK, post-33 Ω) | 1.2 |
| **J3A** | SYNC daisy — **in** | 3 | GCT TBC05-03-1-G-G TH terminal | `SYNC`, `GND`, `SHLD` (one Belden 8451) | 1.2 |
| **J3B** | SYNC daisy — **out** | 3 | GCT TBC05-03-1-G-G TH terminal | `SYNC`, `GND`, `SHLD` (one Belden 8451) | 1.2 |
| **JP_SHLD** | shield ground point | — | solder jumper / 0 Ω | drain net → GND; **stuff master only** | 1.1 / 1.2 |
| **J4** (opt) | Debug/serial breakout | 4 | 0.1″ TH header | `3V3`, `GND`, `MASTER_EN` (pin 5), `SERIAL1_TX` (pin 1) | 1.1 only |
| **J1** | Logic power in | 2 | 0.1″ TH pin header, unkeyed | `+5 V`, `GND` | 1.1 |
| **J2** | Strip signal out | 3 | 0.1″ TH pin header | `DI`, `SIG_GND`, `CI` | 1.1 |
| **J3A**, **J3B** | SYNC daisy in / out | 3 | 0.1″ TH pin header | `SYNC`, `GND`, `SHLD` | 1.1 |

The terminal choices above apply to the rev 1.2 generator; committed rev 1.1
artifacts retain pin headers. Per the [GCT drawing](https://www.farnell.com/cad/4513152.pdf),
terminal pitch is 2.54 mm, drill diameter 1.3 mm, body depth 6.5 mm and height
8.5 mm. Body width is 5.48 mm for J1 and 8.02 mm for J2/J3A/J3B. Reserve the
body plus 0.5 mm per side with a front courtyard and component keepout that
moves with the footprint. Copper routing remains permitted underneath.
Mechanical retention and cable strain relief remain required by §8; body
clearance alone does not qualify these terminals for the spinning rotor.

- **R-CON-1 — J2 is signal-only; tie SIG_GND at the strip (load) end.** J2 carries **DI/CI + a
  dedicated SIG_GND** at logic current (no power pins). **SIG_GND is the
  card's logic GND, run alongside DI/CI and landed on the strip's GND pin at the strip input** — *not*
  at the slip ring. The strip's GND pin is the **ground star** where this low-current reference meets
  the heavy LED return from the power harness (R-PWR-11); the 4.3 A return's IR drop then sits upstream
  of the junction and never appears across the data pair (R-SI-2/3). The **1000 µF bulk lives at that
  injection point off-board** (R-PWR-11), not at J2.
- **R-CON-2** The 33 Ω series resistors sit **between the '125 outputs and J2** DI/CI pins (so the
  termination is at the source, ahead of the cable to the strip).
- **R-CON-3** **J3A/J3B each terminate one Belden 8451** (SYNC + its GND return + drain). On-board:
  the two `SYNC` pins are **bridged** (the bus tap that feeds the divider / master source), each
  `GND` lands on the plane next to its own `SYNC` pin so each pair's loop stays small (§7), and the
  two `SHLD` pins are **bridged to a shared drain net**. **End boards (master, segment N−1) populate only
  one connector;** mid-boards populate both for through-daisy.
- **R-CON-4** All connectors TH with adequate annular ring/strain relief; orient so the mating
  cables route toward the hub, not radially outward into the spin.
- **R-CON-5** **Shield single-point ground:** the bridged drain net reaches GND only through
  **JP_SHLD**, stuffed **on the master board only**; slaves leave it open (§4.4, §7 R-SI-8).
- **R-CON-6** The 8451 daisy is co-rotating at 480 RPM: **strain-relieve it within ~2 cm of
  J3A/J3B** and secure the screw-terminal bodies per §8. On header-based boards,
  either **solder the tails or use a latching connector** — a bare friction 0.1″
  shunt can walk off at speed (cf. R-ID-2).

---

## 7. Signal integrity & grounding (noisy environment: motor + 24–30 MHz LED SPI)

This is the section that matters most for a board spinning next to a BLDC. With LED power now off the
card (§2.3), the on-board ground is quiet by construction (R-SI-2); the remaining work is the fast SPI
nets, the sync line, and the load-end signal-ground tie.

- **R-SI-1 — Reference plane.** Minimum **2-layer with a continuous bottom GND pour** under all
  signals; **4-layer (SIG / GND / GND / SIG) preferred** for this logic-only card. Never route a
  fast net over a plane split.
- **R-SI-2 — LED return is off-board (the #1 item, now solved by construction).** Because the 4.3 A
  strip 5 V/GND never touch the card (§2.3), the pulsed LED di/dt is **inherently off** the
  Teensy/'125/sync ground reference — the on-board ground is quiet by design, no on-board star-pour
  needed. The **one remaining rule:** the card's **SIG_GND** ties to the strip ground at the **strip
  (load) end** (R-CON-1), so the heavy return's IR drop stays upstream of the data reference. Do **not**
  also bond logic GND to the heavy power-GND at the card / slip-ring end — that reintroduces the drop
  across the data pair.
- **R-SI-3 — Fast nets short & referenced.** DATA (pin 11) and CLK (pin 13) Teensy→'125→J2 runs:
  keep **short, direct, over unbroken ground**, no stubs, roughly length-matched to each other.
  33 Ω source termination at the '125 (R-LS-1). At 30 MHz keep these under ~6 cm where practical.
  **Off-board J2→strip harness:** carries **DI/CI + SIG_GND only** (no power). Keep it **short
  (≤ ~15 cm)** with **DI/CI paired against SIG_GND**, which is the data return and lands on the strip's
  GND pin (R-CON-1). Source termination tames the near end; a long lead into the strip's load still
  degrades the 24 MHz edges regardless of the series R.
- **R-SI-4 — Decoupling discipline.** 0.1 µF caps (R-PWR-4) on the **same side** as their IC, < 3 mm
  from the pin, with a dedicated via to the plane (minimize the Vcc→cap→GND loop).
- **R-SI-5 — Sync conditioning.** 100 Ω source series (R-LS-1) + 10 k idle pull-down (R-SYNC-2) +
  populated node RC (R-SYNC-3). Route **SYNC adjacent to a ground return** (small loop), keep it **away from
  and orthogonal to** the CLK net and any motor/ESC leads.
- **R-SI-6 — Logic-rail filtering.** The ferrite-bead filter (R-PWR-5) isolates the card's logic supply
  from conducted noise on the shared rotor rail; the heavy LED feed is a separate run (§2.3).
- **R-SI-7 — EMI hygiene.** Minimize all current-loop areas; if 4-layer, stitch the perimeter and add
  ground vias around the fast nets. Keep motor wiring entirely off this board.
- **R-SI-8 — Shield single-point ground.** The Belden 8451 overall shield is bonded to GND at **one
  node only — the master (JP_SHLD, §6).** Grounding it at both ends closes a shorted turn around the
  rotor (circulating current, noise antenna); leaving it fully floating loses the screen. The drain is
  bridged through every daisy connector and referenced exactly once.

---

## 8. Mechanical / rotor (480 RPM)

The requirements below qualify the four-board rotor only. An eight-board rotor
must define a new symmetric board/strip placement, fastener pattern, cable
strain relief, swept envelope, and dynamic-balance acceptance test.

- **R-MECH-1 — Mass-based package split (§11).** Heavy parts (electrolytics, connectors, Teensy) are
  **through-hole** for joint strength + RTV bonding under centrifugal load; low-mass parts (U1 SOIC,
  all passives) are **SMD** — their pad-only joints carry negligible load at 480 RPM.
- **R-MECH-2** Use **four 2.7 mm NPTH M2.5 clearance holes**, centered 3.5 mm from each
  corner of the 58.28 × 32 mm board: `(3.5, 3.5)`, `(3.5, 28.5)`, `(54.78, 3.5)`,
  and `(54.78, 28.5)` mm. Keep copper, tracks, vias, and pours at least 2.7 mm from
  each center. Place heavy parts (electrolytics, connectors, Teensy) **symmetrically
  and as near the hub as routing allows** for balance.
- **R-MECH-3** Provide pad area / clearance to **bond C_IN and any tall part** with RTV (the 1000 µF
  bulk is off-board, §2.3).
- **R-MECH-4** Keep board outline and component height within the arm's swept envelope; chamfer/relieve
  the leading edge if it sees airflow.
- **R-MECH-5** **1 oz copper suffices** — the card carries only ~0.15 A (the 4.3 A LED current is
  off-board, §2.3).
- **R-MECH-6 — Board width ≤ 35 mm.** The card co-mounts along the rotor arm; the outline is a narrow
  strip with **width hard-capped at 35 mm**, and length is the free dimension to be minimised. The floor part is
  the **Teensy 4.0 (17.8 mm wide)**; at 35 mm there is ~17 mm of width left alongside it for the SMD
  parts. The D16 mm bulk is off-board (§2.3). 2-D-pack the parts to the
  shortest length within the width cap (current Quilter board = **58.28 × 32 mm**); keep heavy parts (C_IN,
  connectors, Teensy) toward the **hub end** for balance (R-MECH-2).

---

## 9. Bill of materials (per board)

Assembly column: **SMD** = reflow-placed by the PCBA house (top side, §11); **TH** = through-hole,
hand-soldered by you.

| Ref | Part | Value / PN | Pkg | Asm | Revision |
|---|---|---|---|---| --- |
| U_MCU | Teensy 4.0 | — | 2× 0.1″ header rows | TH | 1.1 / 1.2 |
| U1 | Level shifter | SN74AHCT125DR | SOIC-14 | **SMD** | 1.1 |
| U1 | Level shifter with powered-off output isolation | SN74LV125ATPWR, C2675655 | TSSOP-14 | **SMD** | 1.2 |
| C_IN | Electrolytic | ≥100 µF | radial TH | TH (RTV) | 1.1 / 1.2 |
| C_LF | Ceramic | 22 µF (≥10 µF *effective* after DC-bias derate) | 1206 | **SMD** | 1.1 / 1.2 |
| R_LF (opt) | Bead-LC damping | 1–2 Ω (≤2 Ω; or lossy bead / ESR cap instead) | 0805 | **SMD** | 1.1 / 1.2 |
| C_DEC1,2 | Ceramic | 0.1 µF | 0603/0805 | **SMD** | 1.1 / 1.2 |
| C_SYNC | Ceramic | 220 pF (default-populated; 100 pF–1 nF tunable) | 0603 | **SMD** | 1.1 / 1.2 |
| R_D1, R_D2 | Series term | 33 Ω | 0603/0805 | **SMD** | 1.1 / 1.2 |
| R_S | Sync source | 100 Ω | 0805, hand-solder land (§11.1) | **SMD** | 1.1 / 1.2 |
| R1 | Divider top | 10 kΩ | 0603, hand-solder land (§11.1) | **SMD** | 1.1 / 1.2 |
| R2 | Divider btm | **15 kΩ** (see §4.2) | 0603, hand-solder land (§11.1) | **SMD** | 1.1 / 1.2 |
| R_PD | Master-only bus idle pull-down, switched by U1 ch D | 10 kΩ | 0603, hand-solder land (§11.1) | **SMD** | 1.1 / 1.2 |
| R_MEN | MASTER_EN boot pull-up | 10 kΩ → 3V3 | 0603 | **SMD** | 1.1 / 1.2 |
| FB | Ferrite bead | ≈600 Ω @ 100 MHz, logic branch (~0.15 A) | 1206 | **SMD** | 1.1 / 1.2 |
| Q_REV | Reverse protect (logic) | AO3401A P-FET | SOT-23 | **SMD** | 1.1 / 1.2 |
| D_BUS | Bus transient clamp | Bourns CDSOD323-T08L, JLCPCB C1973344 | SOD-323, Bourns 0.80 × 0.50 mm land pattern | **SMD** | 1.1 / 1.2 |
| F1 | Fuse / PTC (logic) | ~0.5–1 A | 1206 / TH | **SMD** | 1.1 / 1.2 |
| J1 | Logic power in | GCT TBC05-02-1-G-G, unkeyed | TH | TH | 1.2 |
| J2 | Strip signal out | GCT TBC05-03-1-G-G (DI/SIG_GND/CI) | TH | TH | 1.2 |
| J3A, J3B | SYNC daisy in / out | 2× GCT TBC05-03-1-G-G | TH (one Belden 8451 each) | TH | 1.2 |
| JP_SHLD | Shield ground jumper | 0 Ω / solder jumper | 0603 or SJ pad | hand, **master only** | 1.1 / 1.2 |
| J4 (opt) | Debug | 4-pin 0.1″ | TH | TH | 1.1 only |
| H1–H4 | Rotor mounting | 2.7 mm NPTH for M2.5 hardware | four corner holes | — | 1.1 / 1.2 |
| — | ID strap links | wire / 0 Ω | — | hand, per §5 | 1.1 / 1.2 |
| — | Inter-board cable | Belden 8451 (STP 2×22 AWG + drain) | per arm/hub run | hand | 1.1 / 1.2 |
| — | **LED power harness** (off-board) | heavy 5 V/GND, **4.3 A/strip** (§2.3) | busbar / wire | hand | 1.1 / 1.2 |
| C_BULK | **Injection bulk** (off-board) | 1000 µF / ≥10 V (2200 µF margin) | radial TH | at strip, hand | 1.1 / 1.2 |
| J1 | Logic power in | 2-pin 0.1″ header, unkeyed | TH | TH | 1.1 |
| J2, J3A, J3B | Signal / SYNC | 3-pin 0.1″ headers | TH | TH | 1.1 |
| R_TX | SYNC_TX reset pull-down | 10 kΩ, C25804 | 0603 | **SMD** | 1.2 |
| R_DATA_PD, R_CLK_PD | LED buffer input reset pull-downs | 10 kΩ, C25804 | 0603 | **SMD** | 1.2 |

---

## 10. Net summary

The net names are the ones the schematic, the routed board and the
[`gen/check.py`](../../hardware/phantasm/gen/check.py) gate carry, keyed on `(ref, pin)`.

| Net | Members |
|---|---|
| **+5V_IN** | J1 pin 1 → F1 |
| **+5V_RAW** | F1 → Q_REV pin 3 (drain — logic reverse-protect input) |
| **+5V_PROT** | Q_REV pin 2 (source) → FB |
| **+5V_LOGIC** (post-bead) | FB, R_LF, C_IN pin 1 (+), C_DEC1/2, U1 pin 14 (Vcc), Teensy VIN |
| **LF_DAMP** | R_LF → C_LF (the damping node of R-PWR-5; C_LF never sits on +5V_LOGIC directly) |
| **+3V3** | Teensy 3V3 pin, R_MEN, J4 pin 1 |
| **GND** | single quiet logic plane: J1 pin 2, Teensy GND, U1 pins 1/4 (chA/chB `/OE`), 7 (Vss) and 12 (chD input), C_IN pin 2 (−), C_LF, C_DEC1/2, C_SYNC, D_BUS pin 2 (anode), Q_REV pin 1 (gate), R2, J2 pin 2 (the SIG_GND pin), J3A/J3B pin 2, J4 pin 2, JP_ID0/1/2, JP_SHLD |
| **DATA_IN** | Teensy 11 → U1 pin 2 (chA in) |
| **DATA_SRC** | U1 pin 3 (chA out) → R_D1 (33 Ω) |
| **DATA** | R_D1 → J2 pin 1 (DI) |
| **CLK_IN** | Teensy 13 → U1 pin 5 (chB in) |
| **CLK_SRC** | U1 pin 6 (chB out) → R_D2 (33 Ω) |
| **CLK** | R_D2 → J2 pin 3 (CI) |
| **FRAME_SYNC** (rev 1.1; rev 1.2 moves U1 pin 9 to D4 / SYNC_TX) | Teensy 3, U1 pin 9 (chC in), and the divider node R1/R2 + C_SYNC (≈3.0 V when receiving) |
| **SYNC_SRC** | U1 pin 8 (chC out) → R_S (100 Ω) |
| **SYNC_BUS** | R_S, R1, R_PD, D_BUS pin 1 (cathode), J3A/J3B pin 1 (bridged) |
| **SYNC_PULLDOWN** | U1 pin 11 (chD out) → R_PD; LOW only on the master, high-impedance on slaves |
| **MASTER_EN** | Teensy 5 → U1 pins 10/13 (chC and chD `/OE`); R_MEN (10 kΩ) pull-up → +3V3; J4 pin 3 |
| **SHIELD** | J3A pin 3, J3B pin 3 (bridged drain) → JP_SHLD → GND (**master only**) |
| **SERIAL1_TX** | Teensy 1 → J4 pin 4 |
| **ID0** | Teensy 21 → JP_ID0 (→GND per role); firmware enables the internal pull-up |
| **ID1** | Teensy 22 → JP_ID1 (→GND per role) |
| **ID2** | Teensy 23 → JP_ID2 (→GND per role) |

> **Pin 3 is one physical node.** Drive and receive are two roles of the *same* `FRAME_SYNC` net:
> the master drives it (pin 3 = OUTPUT → ch C → `SYNC_SRC` → R_S → `SYNC_BUS`), slaves sense the bus
> through the R1/R2 divider onto the same node (pin 3 = INPUT). The roles are **mutually exclusive
> per board** ([pov_segmented.h — run_show()](../../hardware/pov_segmented.h)); on the master the
> divider is bypassed because pin 3 is a driven output.

> **SIG_GND is a J2 pin function, not a net.** J2 pin 2 sits on the single `GND` net; the load-end
> star (R-CON-1) is where that pin meets the strip ground off-board.

> **Strip +5 V / GND are _not_ on the card.** They come from the off-board power harness
> (R-PWR-10/11). The card's only tie to the strip ground is **SIG_GND at the strip's GND pin (load
> end)** — that single junction is the ground star (R-SI-2). Never also common logic GND to the heavy
> power-GND at the card end.

---

## 11. Assembly strategy — partial PCBA (SMD pre-assembly + TH hand-build)

The board is built as a **partial PCBA**: the assembly house reflow-places the low-mass SMD parts;
you hand-solder the heavy / mechanical through-hole parts. This keeps the rotor-balance intent of
§6/§8 (heavy parts TH + RTV-bonded) while removing the tedium and cold-joint risk of hand-soldering
a dozen tiny passives across the default four boards.

### 11.1 Package split

| Pre-assembled by house (SMD, top side) | Hand-soldered by you (TH) |
|---|---|
| U1 74AHCT125 (SOIC-14) | Teensy 4.0 (header rows) |
| R_D1/R_D2, R_S, R1, R2, R_PD, R_LF (0603/0805) | J1, J2, J3A/J3B, J4 connectors |
| C_DEC1,2 (0.1 µF), C_LF (22 µF) | C_IN (≥100 µF) electrolytic — RTV-bonded |
| FB ferrite (1206), Q_REV (Schottky/P-FET), F1 (fuse) | ID strap links, JP_SHLD — manual |
| C_SYNC (220 pF, **populated** — noise filter, R-SYNC-3) | C_BULK + LED power harness — **off-board** (§2.3) |
| D_BUS (CDSOD323-T08L sync-bus TVS) | — |

Rationale: SMD pad joints carry negligible centrifugal load at these masses; electrolytics rely on
pads alone would be a bad trade at 480 RPM, so they stay TH + RTV (R-PWR-6 / R-MECH-3).

**Land patterns.** The four sync resistors whose values get tuned on the bench — R1/R2 (divider
ratio, §4.2), R_PD (bus idle pull-down) and R_S (source termination) — use the toe-extended
hand-solder land, so an iron reaches the joint for a value swap: KiCad
`R_0603_1608Metric_Pad0.98x0.95mm_HandSolder` / `R_0805_2012Metric_Pad1.20x1.40mm_HandSolder`.
The extra length goes outboard only — the heel is unchanged from the stock land, so the inter-pad
gap stays at the IPC-7351 nominal **0.85 mm** (0603) / **0.80 mm** (0805) and no pad copper is
added under the ceramic body, where it would invite solder wicking and tombstoning.
Every other chip passive uses the stock IPC-nominal land; D_BUS uses the Bourns land pattern (§9).

> **This requirement is not met by the committed routed board.**
> `hardware/phantasm/1.1/phantasm.kicad_pcb` carries the *stock* footprint id on all four with the pads
> widened in place instead — 1.20 mm (0603) / 1.40 mm (0805) on unchanged ±0.825 / ±0.9125 mm
> centres — so the inter-pad gap is **0.450 mm** / **0.425 mm** and copper does reach under the bare
> ceramic body of a reflow-placed part. `gen/board.py` names the lands this section requires, so a
> regenerated board would satisfy it; the shipped copper needs a re-place and a re-route to get
> there. Full as-built geometry is in the lands note in `hardware/phantasm/1.1/README.md`.

### 11.2 Order/layout action items (do before fab)

- **R-ASM-1 — Supplier part numbers.** **Supplier data is not schematic-borne:**
  `hardware/phantasm/gen/fab.py` is the location of record — `LCSC_BY_REF` assigns each assembled
  reference its LCSC number and `PART_BY_LCSC` carries the manufacturer / MPN / description — and
  the assembly BOM the PCBA house places from is emitted from those two tables. The schematic's
  LCSC field is never consulted, so writing part numbers there changes nothing. Both tables are
  filled in and gate-enforced (`fab.py` rejects the assembly outputs unless the assembled
  references match `LCSC_BY_REF` exactly and every catalog entry is complete), so no order waits
  on this half. Passives are all JLC **basic parts**.
- **R-ASM-2 — All SMD on one side.** Place every reflow part on the **top** side; double-sided
  assembly carries a surcharge. Teensy, electrolytics, and connectors go on whichever side suits hand
  assembly (typically bottom or the same top edge), but **no SMD on the second side**.
- **R-ASM-3 — Check U1 part class.** SN74AHCT125 may be an **extended part** on JLCPCB (one-time
  feeder/setup fee); confirm at quote time. The passives are basic (no fee).
- **R-ASM-4 — Population discipline.** **C_SYNC IS populated** (220 pF — the BLDC/LED noise filter,
  R-SYNC-3); do *not* omit it. **D_BUS is populated on every board.**
  JP_SHLD is hand-stuffed on the master only.
- **R-ASM-5 — Tight SMD placement.** With SMD, honor R-PWR-4 / R-SI-4 easily: C_DEC within 3 mm of
  U1 Vcc and Teensy VIN; C_LF at the bead output. Keep U1 and its decoupling clustered.
- **R-ASM-6 — Hand-solder thermals.** TH pads on the GND pour (connectors, electrolytics) need
  **thermal-relief spokes** so a hand iron can wet the joint against the copper ground plane.
- **R-ASM-7 — Sever Teensy VUSB↔VIN (both revisions).** Each board powers Teensy VIN
  from the rotor rail. **Cut the VIN/VUSB pad on every Teensy 4.0** so the live rail
  cannot back-feed a USB host's VBUS (or vice versa) during bring-up/debug/balancing.
  USB diagnostics use the Teensy's own connector; the optional rev 1.1 J4 exposes
  UART signals and is absent in rev 1.2.
