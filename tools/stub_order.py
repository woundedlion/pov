"""Place the linker's flash call stubs in the order a layout recipe records.

The linker orders the stubs of a group by a hash of section and symbol numbers,
so unrelated source changes reshuffle them. Hot code runs through some of these
stubs, and their cache lines are part of the tuned layout.

    python tools/stub_order.py ELF        print the image's `stub_order`
"""

from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
import struct
import sys

from elf32 import ElfFormatError, read_sections

FLASH_SECTION = ".text.code"
STUB_BYTES = 8
STUB_SUFFIX = "_veneer"
_SYMBOL = struct.Struct("<IIIBBH")
_REFERENCE = re.compile(r"^\s*([0-9a-f]+):\t(\S+)\t(?:\w+, )?([0-9a-f]+) <")


class StubOrderError(Exception):
    """The image's stubs cannot be read or moved."""


def label(name: str) -> str:
    """Recipe label of a stub symbol."""
    return hashlib.sha256(name.encode()).hexdigest()[:10]


def decode_branch(address: int, first: int, second: int) -> int:
    """Target of a Thumb-2 `bl` or `b.w`."""
    sign = first >> 10 & 1
    i1 = ~(second >> 13 ^ sign) & 1
    i2 = ~(second >> 11 ^ sign) & 1
    offset = i1 << 23 | i2 << 22 | (first & 0x3FF) << 12 | (second & 0x7FF) << 1
    return address + 4 + offset - (sign << 24)


def encode_branch(address: int, target: int, second: int) -> tuple[int, int]:
    """Halfwords of a `bl` or `b.w` to `target`, keeping the kind of `second`."""
    offset = target - address - 4
    if offset & 1 or not -(1 << 24) <= offset < 1 << 24:
        raise StubOrderError(f"branch at {address:#x} cannot reach {target:#x}")
    sign = int(offset < 0)
    j1 = ~(offset >> 23 ^ sign) & 1
    j2 = ~(offset >> 22 ^ sign) & 1
    return (0xF000 | sign << 10 | offset >> 12 & 0x3FF,
            second & 0xD000 | j1 << 13 | j2 << 11 | offset >> 1 & 0x7FF)


def _flash_section(data):
    for section in read_sections(data):
        if section.name == FLASH_SECTION:
            return section
    raise StubOrderError(f"no {FLASH_SECTION} section")


def read_stubs(data: bytes) -> list[tuple[int, str, int]]:
    """(address, name, symbol table offset) of each flash stub, by address."""
    sections = read_sections(data)
    flash = _flash_section(data)
    table = next((s for s in sections if s.name == ".symtab"), None)
    if table is None:
        raise StubOrderError("no symbol table")
    strings = sections[table.link]
    stubs = []
    for offset in range(table.offset, table.offset + table.size, _SYMBOL.size):
        name, value, size, _, _, _ = _SYMBOL.unpack_from(data, offset)
        address = value & ~1
        if size != STUB_BYTES or not flash.address <= address < flash.address + flash.size:
            continue
        start = strings.offset + name
        text = data[start:data.index(b"\0", start)].decode("utf-8", "replace")
        if text.endswith(STUB_SUFFIX):
            stubs.append((address, text, offset))
    return sorted(stubs)


def stub_groups(stubs):
    """Runs of adjacent stubs."""
    groups = []
    for stub in stubs:
        if groups and stub[0] == groups[-1][-1][0] + STUB_BYTES:
            groups[-1].append(stub)
        else:
            groups.append([stub])
    return groups


def recorded_order(data: bytes) -> list[list[str]]:
    """The `stub_order` recipe value describing an image."""
    return [[label(name) for _, name, _ in group] for group in stub_groups(read_stubs(data))]


def validate(order) -> None:
    """Raise unless `order` is a `stub_order` recipe value."""
    if not isinstance(order, list) or not all(
            isinstance(group, list) and all(isinstance(name, str) for name in group)
            for group in order):
        raise StubOrderError("stub_order must be a list of label lists")


def assign(group, recorded, fixed=frozenset()) -> dict[int, int]:
    """Map each stub address of a group to its slot.

    A recorded stub takes its recorded slot; the others fill the free slots in
    link order. Stubs at `fixed` addresses stay in place.
    """
    slots = [address for address, _, _ in group]
    waiting = defaultdict(list)
    for address, name, _ in group:
        if address not in fixed:
            waiting[label(name)].append(address)
    placed = {address: address for address in slots if address in fixed}
    taken = set(placed)
    for slot, name in zip(slots, recorded):
        if slot not in taken and waiting[name]:
            placed[waiting[name].pop(0)] = slot
            taken.add(slot)
    free = iter(slot for slot in slots if slot not in taken)
    for address in slots:
        if address not in placed:
            placed[address] = next(free)
    return placed


def reorder(data: bytes, disassembly: str, order) -> tuple[bytes, int]:
    """The image with its stubs in `order`, and the number of stubs moved.

    `disassembly` is `objdump -d --no-show-raw-insn` output of the image.
    """
    validate(order)
    groups = stub_groups(read_stubs(data))
    addresses = {address for group in groups for address, _, _ in group}
    calls, fixed = [], set()
    for line in disassembly.splitlines():
        match = _REFERENCE.match(line)
        if match and int(match[3], 16) in addresses:
            site, target = int(match[1], 16), int(match[3], 16)
            if match[2] in ("bl", "b.w"):
                calls.append((site, target))
            else:
                fixed.add(target)
    slots = {}
    for index, group in enumerate(groups):
        slots.update(assign(group, order[index] if index < len(order) else [], fixed))
    flash = _flash_section(data)
    base = flash.offset - flash.address
    image = bytearray(data)
    for group in groups:
        for address, _, symbol in group:
            slot = slots[address]
            image[base + slot:base + slot + STUB_BYTES] = data[base + address:base + address + STUB_BYTES]
            value, = struct.unpack_from("<I", data, symbol + 4)
            struct.pack_into("<I", image, symbol + 4, slot | value & 1)
    for site, target in calls:
        if not flash.address <= site < flash.address + flash.size:
            raise StubOrderError(f"call to a flash stub from {site:#x}")
        first, second = struct.unpack_from("<HH", data, base + site)
        if decode_branch(site, first, second) != target:
            raise StubOrderError(f"unexpected branch encoding at {site:#x}")
        struct.pack_into("<HH", image, base + site, *encode_branch(site, slots[target], second))
    return bytes(image), sum(address != slot for address, slot in slots.items())


def apply(tools, elf: str | Path, order) -> int:
    """Reorder the stubs of the ELF file in place; the number moved."""
    path = Path(elf)
    text = tools.run([tools.objdump, "-d", "--no-show-raw-insn", "-j", FLASH_SECTION, str(path)])
    try:
        image, moved = reorder(path.read_bytes(), text, order)
    except ElfFormatError as exc:
        raise StubOrderError(f"{path}: {exc}") from exc
    if moved:
        path.write_bytes(image)
    return moved


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    print(json.dumps(recorded_order(Path(argv[0]).read_bytes())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
