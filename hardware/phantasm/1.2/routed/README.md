# Rev 1.2 routed candidate

This is **unvalidated Quilter output, not ordered**. The original Quilter job ID
and export date are unavailable. [candidate.json](candidate.json) records the
known provenance and hashes of the complete project, including libraries.
Changes to these inputs require updating the hashes and provenance; passing
that check does not establish fabrication readiness.

The committed candidate has `copper_finish "None"` and inner-zone minimum
width/thermal settings below the fabrication floors, and its project file downgrades the
`hole_to_hole` DRC severity to a warning. Compare its placement and
connector keepouts against the current generated input before fabrication.
The candidate predates the locked receive-filter row beside Teensy D3. Its
C_SYNC is locked elsewhere and R1/R2 are unlocked. Place all three at the
generated origins and reroute FRAME_SYNC before validation.
The candidate also lacks the `CUT TEENSY VIN-VUSB` silkscreen legend, the
Teensy `USB` orientation legend, the back-side J1 +/- legend and the per-pin
J2, J3A and J3B marks present on the generated rev 1.2 board. The candidate's
ID role-table header also lacks the generated board's `(N4)` qualifier.
Do not upload this directory to a board house. Use the
[validation and release workflow](../../README.md#validation-and-release).
