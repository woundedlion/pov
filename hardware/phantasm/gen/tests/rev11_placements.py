"""Routed rev 1.1 footprint fixtures."""

QUILTER_FIXED_FOOTPRINTS = {
    **{ref: "Connector_PinHeader_2.54mm:PinHeader_1x03_P2.54mm_Vertical"
       for ref in ("J2", "J3A", "J3B")},
    "J1": "Connector_PinHeader_2.54mm:PinHeader_1x02_P2.54mm_Vertical",
}
