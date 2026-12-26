"""Teensy 4 address regions, FlexRAM geometry and core clock."""

# ---------------------------------------------------------------------------
# Teensy 4 (i.MX RT1062) memory map, half-open [lo, hi). Classify a symbol by
# its VMA, not by section name or nm letter.
#   ITCM  fast code              (part of RAM1)
#   DTCM  fast data + stack      (part of RAM1)
#   OCRAM DMAMEM + heap          (RAM2)
#   FLASH code + const/PROGMEM
# RAM1 in the budget == ITCM ∪ DTCM.
# ---------------------------------------------------------------------------
MEMORY_MAP: tuple[tuple[str, int, int], ...] = (
    ("ITCM", 0x00000000, 0x00080000),   # 512 KiB window; ITCM is carved from RAM1
    ("DTCM", 0x20000000, 0x20080000),   # 512 KiB window
    ("OCRAM", 0x20200000, 0x20280000),  # 512 KiB RAM2
    ("FLASH", 0x60000000, 0x60200000),  # 2 MiB T4.0 flash
)

#: Half-open bounds of each `MEMORY_MAP` region.
REGION_BOUNDS = {name: (lo, hi) for name, lo, hi in MEMORY_MAP}

#: Output section that holds the code in the ITCM region.
ITCM_REGION = ".text.itcm"


def region_for_address(addr: int) -> str:
    """Bucket a runtime address (VMA) into a Teensy 4 memory region, or 'OTHER'."""
    for name, lo, hi in MEMORY_MAP:
        if lo <= addr < hi:
            return name
    return "OTHER"


def is_flash_code_span(address: int, size: int) -> bool:
    """Whether a span starts at an even address and has both end bytes in FLASH."""
    return (address % 2 == 0 and region_for_address(address) == "FLASH"
            and region_for_address(address + size - 1) == "FLASH")


#: Program-image capacity of FLASH: the linker scripts' `LENGTH = 1984K`.
FLASH_PROGRAM_BYTES = 0x1F0000

#: FlexRAM allocation granule. The 512 KiB of RAM1 is split ITCM/DTCM in whole
#: banks of this size, so ITCM code always occupies a bank-rounded footprint.
FLEXRAM_BANK_BYTES = 0x8000

#: Core clock of the firmware build.
CPU_HZ = 600_000_000
CPU_CYCLES_PER_US = CPU_HZ // 1_000_000
