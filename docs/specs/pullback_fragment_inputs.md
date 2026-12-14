# Fragment inputs for Pullback materials

**Status.** PROPOSED, revision 4. Revision 1 shipped the closed-strand fragment, the Knotwork loop table, woven ornaments and the clocked Strand Phase transfer. Revision 3 set the general rule for source outputs. It replaced Strand Phase with a stateless Fragment Coordinate field, ordered the register conventions so one field reads curves and regions, retired the Knotwork outputs that choose a scalar, and left motion to the palette. This revision applies the rule to every spherical source: each output that lights geometry supplies the curve or region it lights, and each output that only chooses a scalar is retired.

## Decision

Forward plotters and Pullback shaders meet at the fragment. A producer says what is here. A field stage says what number it carries.

| Role | Owns | Never owns |
|---|---|---|
| Source or rasterizer | Which geometry is lit, its coverage and layers, a default value, and a fragment whose register meanings it declares | A choice of which attribute becomes the scalar, a clock, a band count |
| Fragment field | Reading the declared registers into a unit value | Visibility, coverage, motion |
| Value field | Reshaping a scalar: Iso Value, Smooth Bands, Ridge, Value Cutout | Fragment access |
| Palette | Color, and the only phase clock | Geometry |

A source's `output` control may only change which geometry is lit, because only that changes coverage. Every choice of which attribute of the lit geometry becomes the value is a fragment field. Leaving the fragment field out keeps the source's default value, so no bypass mode exists.

A fragment field sits immediately after its producer. An intervening stage ends fragment access and the interpreter reports `FRAGMENT_MISMATCH` at the consumer.

## Register conventions

Every convention writes a normalized identity to `v3`. The others refine it. The curve conventions refine the [Plot curve convention](../subsystems.md) and never change a register's meaning from it.

| Convention | Refines | `v0` | `v1` | `v2` | `v3` | Producers |
|---|---|---|---|---|---|---|
| `IDENTITY` | — | — | — | — | Identity in `[0, 1]` | Every producer |
| `CURVE` | `IDENTITY` | Progress along the curve | Arc length in radians | Piece index plus the oriented arc-length fraction along that piece | Curve identity | Every Plot curve already writes `v0` to `v2`. Tiling edges, Sphere Cells borders, Truchet ribbons. |
| `CLOSED_CURVE` | `CURVE` | Whole-loop progress in `[0, 1)` | Distance from the loop origin in radians | As `CURVE` | Loop identity | Knotwork. `Plot::Ring` and `Plot::Polygon` natively. Edge walks once loops are resolved. |
| `REGION` | `IDENTITY` | Depth: 0 at the boundary, 1 at the deepest interior point | Distance from the boundary in radians | Region index | Region identity | Tiling faces, Sphere Cells cells, Truchet regions. Knotwork cell glow and `Scan::Mesh` faces later. |

A producer supplies one convention. A consumer binds after any producer whose convention refines what it reads.

**Segment progress is `fract(v2)`.** Plot already interpolates `v2` toward the next index, so a forward curve supplies segment progress without new code. A producer writes the fraction along the curve's orientation and by arc length, so segment progress runs the same way as whole progress. Indices stay below 2048, which leaves the fraction at least 12 bits.

**Identity is normalized.** `v3` is a value in `[0, 1]` that is constant on one curve, loop or region and ready for a palette. The producer chooses the numbering, because which pieces count as the same is a geometric fact. A field needs no counts.

**Span.** The quotient `v1 / v0` is the loop length on a curve and the boundary-to-center depth on a region. It is undefined where `v0` is zero. Use it only to choose a whole number that then multiplies `v0`.

## Fragment Coordinate

`field.transfer.fragment-coordinate.v1` replaces `field.transfer.strand-phase.v1`. It reads `IDENTITY`, keeps no state, and each read narrows the convention it needs.

A compiled effect has one pipeline whose stages are fixed while presets vary parameters. One stage with a selector therefore covers every register reading a preset bank may need.

| Control | Values | Meaning |
|---|---|---|
| Read | `identity`, `progress`, `segment`, `depth` | Which register the value comes from. `identity` needs `IDENTITY`, `progress` and `segment` need `CURVE`, `depth` needs `REGION`. |
| Spacing | `equal-count`, `equal-length` | Live for `progress` and `depth`. Equal count gives every curve or region the same band count. Equal length snaps each to a whole number of nominal wavelengths. |
| Repeats | Whole number, 1 to 32 | Live for every read but `identity`. Bands per curve, piece or region, or under equal length the nominal count per 2π radians. |

```text
identity                     u = v3
progress, depth, equal-count  u = wrap(n * v0)
progress, depth, equal-length N = max(1, round(n * v1 / (2 * pi * v0)))   u = wrap(N * v0)
segment                      u = wrap(n * fract(v2))
```

At `v0 = 0` skip the division. Repeats are whole so every loop seam closes. The palette's mapping frequency is continuous and cannot take their place.

The default read is `identity`, which every producer supplies. A parameter edit that leaves the bound producer unable to supply the read is refused against the edited control: the read on the field, or the output on the source. A chain compiles from its operators' defaults before a document's values apply, so compilation checks only that the operators pair. A source whose current output supplies no fragment draws its default value and skips the field.

### Motion belongs to the palette

The palette wraps `value * frequency + offset` before its mapping curve, and its `continuous` phase motion adds a steady clock to the offset. That drift moves every band along its curve, or inward through every region.

- Under equal count one palette cycle per second moves each crest `1 / n` of a lap per second on every loop.
- Under equal length a crest moves one wavelength per palette cycle, within one part in `2N` of nominal on every loop.
- A static shift is the palette's mapping phase.

The field owns no clock, so it needs no initialize, advance, migrate, snapshot or seek hooks, and no special case in clock, interval, admission or registration code. Temporal sampling at column time is the palette's existing behavior.

## Knotwork

Knotwork supplies `CLOSED_CURVE`.

### Outputs

| Control | Values | Notes |
|---|---|---|
| Output | `ribbons`, `cell-glow` | Which geometry is lit. Cell glow fills cell interiors and refuses a following fragment field until Knotwork supplies its regions. |
| Identity | `strand`, `topology` | New. The numbering written to `v3`. Strand numbers each loop. Topology gives congruent loops one number. |

`phase`, `strand-id` and `topology-id` leave the source. Their documents migrate to Fragment Coordinate with `segment` or `identity`.

### Registers

- `v0` and `v1` are unchanged.
- `v2` becomes the table entry plus the fraction already computed for `v0` along that piece. An ornament curve is one piece, so its fraction is its loop progress.
- `v3` becomes the loop's normalized identity. It reproduces the values the removed ID outputs produced, including ornaments: a second concentric ring after the ribbon loops, vertex curves last, and under topology the vertex height for a vertex curve.

### Tables

The loop table owns the identity table.

- Build identities with the loop table, only when a fragment consumer is bound. A chain without one builds neither.
- Number ribbon loops by the existing hash order with its neighbor fold. The loop walk and the ID walk start at the same entries and follow the same successor, so their loop indices agree.
- Store one Q0.16 identity per loop. Hold the full ID table only in scratch while building.
- Add the identity numbering to the table's match key. A change of identity mode rebuilds the table. A color edit does not.
- Remove `StrandIdCache` from the stores and from the interpreted operator. Report the RAM saved.

### Presets

| Preset | Before | After |
|---|---|---|
| 0, 1, 3, 4 | `strand-id`, chase bypassed | `ribbons`, identity `strand`, read `identity` |
| 2 | `phase`, chase bypassed | `ribbons`, read `segment`, repeats 1 |
| 5 | `ribbons`, chase at equal laps, speed 0 | `ribbons`, read `progress`, equal count, repeats 1 |

Presets 0, 1, 3, 4 and 5 keep their pixels, with identities quantized to Q0.16. Preset 2 changes from the face-local parameter to arc length along the oriented piece.

## Spherical sources

| Source | Output | Lights | Supplies | Default value |
|---|---|---|---|---|
| Knotwork | `ribbons` | Strands | `CLOSED_CURVE` | Ribbon profile |
| Knotwork | `cell-glow` | Cell interiors | Nothing yet | Distance from strands |
| Tiling | `edges` | Edge bands | `CURVE` | Edge fraction |
| Tiling | `faces` | Faces | `REGION` | Face depth |
| Sphere Cells | `borders` | Cell borders | `CURVE` | Border band |
| Sphere Cells | `cells` | Cell interiors | `REGION` | Cell depth |
| Truchet | `ribbons` | Arcs and woven strands | `CURVE` | Ribbon profile |
| Truchet | `regions` | Two-colored regions | `REGION` | Region fade |
| Spherical Noise | — | Everywhere | Nothing | Noise value |

**Retired outputs.** Sphere Cells `centers` and `cell-value`, and Truchet `phase`, choose a scalar of geometry another output already lights. `centers` becomes `cells`, which lights the same pixels and reads `depth`. `cell-value` becomes `cells` with read `identity`. Truchet `phase` becomes `ribbons` with read `segment`. No shipped effect uses them. A document naming them is refused as unknown.

**Noise supplies nothing.** It has no pieces, boundaries or cells, and its value already is its coordinate. Its curves and regions are level sets, which Iso Contour and Smooth Bands already draw.

### Tiling

The interpreted Tiling source supplies `REGION` for `faces` and `CURVE` for `edges`. The compiled Tiling source is edge-only and supplies no fragment.

- Faces: `v0` is the face depth the `faces` value already carries, `v1` the distance inside the edge band in radians, `v2` the face index, `v3` the face index over the face count less one.
- Edges: each edge is one curve oriented from its lower vertex. `v0` is the arc fraction the `edges` value already carries, `v1` the fraction times the edge's angular length, `v2` the edge index plus the fraction, and `v3` the edge index over the edge count less one.

### Sphere Cells

Each cell is the region nearest one seed, and each border is the great-circle arc between two neighboring seeds.

- Cells: `v1` is the angle to the nearest border, `v0` that angle over the sum of it and the angle to the seed, so 0 on the border and 1 at the seed. `v2` is the seed index, `v3` the seed index over the seed count less one.
- Borders: the arc between the nearest seed and the seed whose border is nearest runs between the two seeds that also tie it. `v0` is the fraction along that arc, `v1` the angle from its start, `v2` the pair index plus the fraction, and `v3` the pair index over the pair count less one.

### Truchet

- Ribbons: each tile's arc or woven strand is one curve, numbered by face, row, column and which of the tile's two strands it is. `v0` is the parameter the `phase` output carried, `v1` it times the strand's nominal angular length, `v2` the strand number plus `v0`, and `v3` the strand number over the strand count less one. A woven tile shades its upper and lower strands with their own registers, as Knotwork does. Strands are not joined into loops across tiles.
- Regions: the two-coloring is the region identity, so `v2` and `v3` are its class, 0 or 1. `v1` is the angle to the nearest arc, and `v0` that distance over half a cell, clamped to 1.

## Later steps

| Producer | Change |
|---|---|
| Knotwork cell glow | Supply `REGION` once the gaps between strands are numbered as regions. |
| Truchet loops | Join tile strands into loops and supply `CLOSED_CURVE`. |
| Forward edge walk | Resolve loops, write `CLOSED_CURVE` with normalized identity, and pass the fragment to the same Fragment Coordinate. |
| `Scan::Mesh` faces | Supply `REGION` to the same field. |

## Delivery and verification

1. **Spec and engine.** Fragment Coordinate, the convention order, the Knotwork register and table changes, the output trim, the identity control, Tiling regions and the removal of `StrandPhaseParams` and its clock plumbing land as one change. Regenerate the catalog, the Knotwork preset bank and its digests, and bump the parameter schema.
2. **daydream.** Update the chain strip, legality and fake-engine cases with the paired engine.
3. **Qualify the cost.** Presets 0 to 4 now compute curve registers on every lit hit. Profile Knotwork on device and report live frame peaks and spills per preset against the previous shipping build, with RAM1 and FLASH deltas.

| Case | Required observation |
|---|---|
| Identity | For each shipped solid, port count, motif and center, `identity` under each numbering equals the value the removed output produced at the same probes. Tiling face identity is constant within a face and distinct between faces. |
| Segment progress | `fract(v2)` increases along the loop on every piece, reaches the next piece's start at every join, and matches the arc-length fraction within the Q0.16 table tolerance. |
| Progress | Both spacings close at every seam on every loop. Equal-length band counts round to whole numbers, never below one. |
| Depth | `depth` at one repeat equals the Tiling `faces` value, and equal length snaps each face to a whole band count. Sphere Cells depth is 0 on borders and 1 at seeds. |
| Curves | Tiling edge and Sphere Cells border progress runs 0 to 1 along each arc, and identity is constant along it and distinct between arcs. Truchet ribbon progress equals the retired `phase` value. |
| Motion | Palette continuous drift moves crests along every loop in both spacings and in reverse. |
| Refusal | An edit to cell glow, or to a read the producer cannot supply, is refused against the edited control, and an intervening stage is refused at compile. A chain whose defaults do not pair still compiles and skips the field. A document naming a retired operator or output is refused as unknown. |
| Cache | A chain with no fragment field builds no loop or identity table. Color edits reuse them. Identity edits rebuild them. |
| Compatibility | Compiled, interpreted and optimized paths agree at the same column times. Shipped presets 0, 1, 3, 4 and 5 match the previous build. |
| Reuse | The PlacedRingField fixture feeds normalized identity and oriented distances through Fragment Coordinate and gets the same coordinate as a procedural producer. |
