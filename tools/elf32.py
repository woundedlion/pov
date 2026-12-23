"""Read the named section table of a little-endian ELF32 image."""

import struct
from typing import NamedTuple


SHT_PROGBITS = 1
SHT_NOBITS = 8

_ELF_MAGIC = b"\x7fELF"
_ELFCLASS32 = 1
_ELFDATA2LSB = 1
#: e_ident[16] then the ELF32 header fields the section table needs.
_EHDR32 = "<HHIIIIIHHHHHH"
_EHDR32_OFF = 16
_SHDR32 = "<IIIIIIIIII"


class ElfFormatError(ValueError):
    """The blob is not an ELF32 little-endian image this parser can read."""


class Section(NamedTuple):
    name: str
    kind: int
    address: int
    offset: int
    size: int
    flags: int
    link: int
    entsize: int


def read_sections(data: bytes) -> list[Section]:
    """Read named section descriptors from a little-endian ELF32 image."""
    if len(data) < _EHDR32_OFF + struct.calcsize(_EHDR32):
        raise ElfFormatError("file shorter than an ELF32 header")
    if data[:4] != _ELF_MAGIC:
        raise ElfFormatError("bad ELF magic")
    if data[4] != _ELFCLASS32:
        raise ElfFormatError(f"not ELFCLASS32 (EI_CLASS={data[4]})")
    if data[5] != _ELFDATA2LSB:
        raise ElfFormatError(f"not little-endian (EI_DATA={data[5]})")

    (_type, _machine, _version, _entry, _phoff, shoff, _flags, _ehsize,
     _phentsize, _phnum, shentsize, shnum, shstrndx) = struct.unpack_from(
        _EHDR32, data, _EHDR32_OFF)

    if shnum == 0 or shoff == 0:
        raise ElfFormatError("no section header table")
    if shentsize < struct.calcsize(_SHDR32):
        raise ElfFormatError(f"section header entry size {shentsize} too small")
    if shoff + shnum * shentsize > len(data):
        raise ElfFormatError("section header table runs past end of file")
    if shstrndx >= shnum:
        raise ElfFormatError(f"section-name string table index {shstrndx} "
                             f"out of range ({shnum} sections)")

    headers = [struct.unpack_from(_SHDR32, data, shoff + i * shentsize)
               for i in range(shnum)]
    str_off, str_size = headers[shstrndx][4], headers[shstrndx][5]
    if str_off + str_size > len(data):
        raise ElfFormatError("section-name string table runs past end of file")
    strtab = data[str_off:str_off + str_size]

    sections = []
    for name_off, kind, flags, addr, offset, size, link, _info, _align, entsize in headers:
        if name_off >= len(strtab):
            raise ElfFormatError(f"section name offset {name_off} outside the "
                                 f"string table")
        end = strtab.find(b"\0", name_off)
        if end < 0:
            raise ElfFormatError("unterminated section name")
        name = strtab[name_off:end].decode("utf-8", "replace")
        sections.append(Section(name, kind, addr, offset, size, flags, link, entsize))
    return sections
