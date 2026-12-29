# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Compares each `Armv7mEmulator` instruction with Unicorn over seeded operands."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
import random
import struct
import sys
import unittest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import armv7m_emulator as ae  # noqa: E402
import armv7m_trace as at  # noqa: E402

CODE = 0x62000000
LITERAL_REACH = 0x1000
BRANCH_REACH = 0x1100000
SLOT_BYTES = 22  # Alternates word and halfword alignment of the PC.
RAM = 0x20001000
RAM_BYTES = 0x200
SP = RAM + 0x100
TRIALS = 48

ALU16 = ("and", "eor", "lsl", "lsr", "asr", "adc", "sbc", "ror",
         "tst", "rsb", "cmp", "cmn", "orr", "mul", "bic", "mvn")
SHIFTS = ("lsl", "lsr", "asr", "ror")
DP32 = {"and": 0, "bic": 1, "orr": 2, "orn": 3, "eor": 4, "add": 8, "adc": 10, "sbc": 11, "sub": 13, "rsb": 14}
COMPARE32 = {"tst": 0, "teq": 4, "cmn": 8, "cmp": 13}
MOVE32 = {"mov": 2, "mvn": 3}
CONDITIONAL = {"b<cc>", "b<cc>.w", "cbz", "cbnz"}


@dataclass
class Case:
    """One instruction sequence with the registers and stack words it needs."""

    code: tuple[int, ...]
    regs: dict[int, int] = field(default_factory=dict)
    words: dict[int, int] = field(default_factory=dict)
    steps: int = 1


Build = Callable[[random.Random], Case]


def low(rng: random.Random) -> int:
    return rng.randrange(8)


def wide(rng: random.Random) -> int:
    return rng.choice((*range(13), 14))


def value(rng: random.Random) -> int:
    return rng.choice((0, 1, 0x7FFFFFFF, 0x80000000, at.MASK32,
                       rng.randrange(40), rng.randrange(300), rng.getrandbits(32), rng.getrandbits(32)))


def pointer(rng: random.Random, align: int = 1) -> int:
    return SP + rng.randrange(-256, 253) // align * align


def reg_list(rng: random.Random, pool: range, least: int = 1) -> list[int]:
    return rng.sample(pool, rng.randint(least, len(pool)))


def bits(regs: list[int]) -> int:
    return sum(1 << reg for reg in regs)


def narrow_encodings() -> Iterator[tuple[str, Build]]:
    """Yield 16-bit instructions other than branches."""
    for op, name in enumerate(SHIFTS[:3]):
        yield f"{name} imm5", lambda r, op=op: Case((op << 11 | r.getrandbits(11),))
    for op, name in enumerate(("add reg", "sub reg", "add imm3", "sub imm3")):
        yield name, lambda r, op=op: Case((0x1800 | op << 9 | r.getrandbits(9),))
    for op, name in enumerate(("mov", "cmp", "add", "sub")):
        yield f"{name} imm8", lambda r, op=op: Case((0x2000 | op << 11 | r.getrandbits(11),))
    for op, name in enumerate(ALU16):
        yield f"{name} low", lambda r, op=op: Case((0x4000 | op << 6 | r.getrandbits(6),))

    def high(r: random.Random, op: int) -> Case:
        rd, rm = wide(r), r.randrange(16)
        if op == 1:
            rd, rm = r.randrange(8, 13), r.randrange(15)
        return Case((0x4400 | op << 8 | (rd >> 3) << 7 | rm << 3 | rd & 7,))

    for op, name in enumerate(("add", "cmp", "mov")):
        yield f"{name} high", lambda r, op=op: high(r, op)

    def indexed(r: random.Random, op: int) -> Case:
        rn, rm = r.sample(range(8), 2)
        index = value(r)
        return Case((0x5000 | op << 9 | rm << 6 | rn << 3 | low(r),),
                    {rm: index, rn: pointer(r) - index})

    for op, name in enumerate(("str", "strh", "strb", "ldrsb", "ldr", "ldrh", "ldrb", "ldrsh")):
        yield f"{name} reg", lambda r, op=op: indexed(r, op)

    def offset(r: random.Random, base: int, scale: int) -> Case:
        imm, rn = r.randrange(32), low(r)
        return Case((base | imm << 6 | rn << 3 | low(r),), {rn: pointer(r) - imm * scale})

    for name, base, scale in (("str", 0x6000, 4), ("ldr", 0x6800, 4), ("strb", 0x7000, 1),
                              ("ldrb", 0x7800, 1), ("strh", 0x8000, 2), ("ldrh", 0x8800, 2)):
        yield f"{name} imm5", lambda r, base=base, scale=scale: offset(r, base, scale)

    yield "ldr literal", lambda r: Case((0x4800 | r.getrandbits(11),))
    yield "str sp", lambda r: Case((0x9000 | low(r) << 8 | r.randrange(64),))
    yield "ldr sp", lambda r: Case((0x9800 | low(r) << 8 | r.randrange(64),))
    yield "adr", lambda r: Case((0xA000 | r.getrandbits(11),))
    yield "add rd, sp", lambda r: Case((0xA800 | r.getrandbits(11),))
    yield "add sp", lambda r: Case((0xB000 | r.getrandbits(7),))
    yield "sub sp", lambda r: Case((0xB080 | r.getrandbits(7),))
    for op, name in enumerate(("sxth", "sxtb", "uxth", "uxtb")):
        yield name, lambda r, op=op: Case((0xB200 | op << 6 | r.getrandbits(6),))
    yield "push", lambda r: Case((0xB400 | r.randrange(1, 512),))
    yield "pop", lambda r: Case((0xBC00 | r.randrange(1, 256),))

    def multiple(r: random.Random, base: int) -> Case:
        regs = reg_list(r, range(8))
        rn = low(r)
        if base == 0xC000 and rn in regs:
            rn = min(regs)  # Any other stored base value is UNKNOWN.
        return Case((base | rn << 8 | bits(regs),), {rn: pointer(r, 4)})

    yield "stmia", lambda r: multiple(r, 0xC000)
    yield "ldmia", lambda r: multiple(r, 0xC800)
    yield "nop", lambda r: Case((0xBF00,))

    def predicated(r: random.Random) -> Case:
        mask = r.randrange(1, 16)
        count = 4 - (mask & -mask).bit_length() + 1
        body = [r.choice((r.getrandbits(13), 0x2000 | r.getrandbits(13), 0x4000 | r.getrandbits(10)))
                for _ in range(count)]
        return Case((0xBF00 | r.randrange(14) << 4 | mask, *body), steps=1 + count)

    yield "it", predicated


def wide_encodings() -> Iterator[tuple[str, Build]]:
    """Yield 32-bit instructions other than branches."""
    def split(imm12: int, rd: int) -> tuple[int, int]:
        return (imm12 >> 11) << 10, (imm12 >> 8 & 7) << 12 | rd << 8 | imm12 & 0xFF

    def plain(r: random.Random, op: int, rn: int) -> Case:
        hi, lo = split(r.getrandbits(12), wide(r))
        return Case((op | hi | rn, lo))

    yield "movw", lambda r: plain(r, 0xF240, r.randrange(16))
    yield "movt", lambda r: plain(r, 0xF2C0, r.randrange(16))
    yield "addw", lambda r: plain(r, 0xF200, r.randrange(15))
    yield "subw", lambda r: plain(r, 0xF2A0, r.randrange(15))
    yield "adr.w after", lambda r: plain(r, 0xF200, 15)
    yield "adr.w before", lambda r: plain(r, 0xF2A0, 15)

    def immediate(r: random.Random, op: int, s: int, rn: int, rd: int) -> Case:
        imm12 = r.getrandbits(12)
        if imm12 < 0x400:
            imm12 |= 1  # A replicated zero byte is UNPREDICTABLE.
        hi, lo = split(imm12, rd)
        return Case((0xF000 | hi | op << 5 | s << 4 | rn, lo))

    def shifted(r: random.Random, op: int, s: int, rn: int, rd: int) -> Case:
        amount = r.choice((0, r.randrange(32)))
        return Case((0xEA00 | op << 5 | s << 4 | rn,
                     (amount >> 2) << 12 | rd << 8 | (amount & 3) << 6 | r.randrange(4) << 4 | wide(r)))

    for form, build in (("imm", immediate), ("shifted", shifted)):
        for name, op in DP32.items():
            yield f"{name}.w {form}", lambda r, b=build, op=op: b(r, op, r.randrange(2), wide(r), wide(r))
        for name, op in MOVE32.items():
            yield f"{name}.w {form}", lambda r, b=build, op=op: b(r, op, r.randrange(2), 15, wide(r))
        for name, op in COMPARE32.items():
            yield f"{name}.w {form}", lambda r, b=build, op=op: b(r, op, 1, wide(r), 15)

    for op, name in enumerate(SHIFTS):
        yield f"{name}.w reg", lambda r, op=op: Case(
            (0xFA00 | op << 5 | r.randrange(2) << 4 | wide(r), 0xF000 | wide(r) << 8 | wide(r)))
    yield "mul.w", lambda r: Case((0xFB00 | wide(r), 0xF000 | wide(r) << 8 | wide(r)))
    yield "mla", lambda r: Case((0xFB00 | wide(r), wide(r) << 12 | wide(r) << 8 | wide(r)))
    yield "mls", lambda r: Case((0xFB00 | wide(r), wide(r) << 12 | wide(r) << 8 | 0x10 | wide(r)))
    yield "nop.w", lambda r: Case((0xF3AF, 0x8000))

    def multiple(r: random.Random, op: int, write_back: int) -> Case:
        rn, *regs = reg_list(r, range(13), 3)
        return Case((op | write_back << 5 | rn, bits(regs)), {rn: pointer(r, 4)})

    for name, op in (("stmia", 0xE880), ("ldmia", 0xE890), ("stmdb", 0xE900), ("ldmdb", 0xE910)):
        for write_back in (0, 1):
            yield f"{name}.w w={write_back}", lambda r, op=op, w=write_back: multiple(r, op, w)

    def imm12(r: random.Random, op: int) -> Case:
        rn, rt = r.sample(range(13), 2)
        imm = r.getrandbits(12)
        return Case((op | 0x80 | rn, rt << 12 | imm), {rn: pointer(r) - imm})

    def imm8(r: random.Random, op: int, puw: int) -> Case:
        rn, rt = r.sample(range(13), 2)
        imm = r.getrandbits(8)
        base = pointer(r)
        if puw & 4:
            base -= imm if puw & 2 else -imm
        return Case((op | rn, rt << 12 | 0x800 | puw << 8 | imm), {rn: base})

    def indexed(r: random.Random, op: int) -> Case:
        rn, rm, rt = r.sample(range(13), 3)
        shift, index = r.randrange(4), value(r)
        return Case((op | rn, rt << 12 | shift << 4 | rm), {rm: index, rn: pointer(r) - (index << shift)})

    for name, op in (("strb", 0xF800), ("ldrb", 0xF810), ("strh", 0xF820), ("ldrh", 0xF830), ("str", 0xF840),
                     ("ldr", 0xF850), ("ldrsb", 0xF910), ("ldrsh", 0xF930)):
        yield f"{name}.w imm12", lambda r, op=op: imm12(r, op)
        yield f"{name}.w reg", lambda r, op=op: indexed(r, op)
        for puw, mode in ((1, "post-dec"), (3, "post-inc"), (4, "negative"), (5, "pre-dec"), (7, "pre-inc")):
            yield f"{name}.w {mode}", lambda r, op=op, puw=puw: imm8(r, op, puw)
        if op & 0x10:
            yield f"{name}.w literal", lambda r, op=op: Case(
                (op | r.randrange(2) << 7 | 15, wide(r) << 12 | r.getrandbits(12)))


def branch_encodings() -> Iterator[tuple[str, Build]]:
    """Yield instructions that write the PC."""
    def target(r: random.Random) -> int:
        return CODE + 2 * r.randrange(0x4000) | 1

    yield "b<cc>", lambda r: Case((0xD000 | r.randrange(14) << 8 | r.getrandbits(8),))
    yield "b", lambda r: Case((0xE000 | r.getrandbits(11),))
    yield "b<cc>.w", lambda r: Case(
        (0xF000 | r.getrandbits(1) << 10 | r.randrange(14) << 6 | r.getrandbits(6),
         0x8000 | r.getrandbits(1) << 13 | r.getrandbits(12)))
    for name, op in (("b.w", 0x9000), ("bl", 0xD000)):
        yield name, lambda r, op=op: Case(
            (0xF000 | r.getrandbits(11), op | r.getrandbits(1) << 13 | r.getrandbits(12)))
    for name, op in (("cbz", 0xB100), ("cbnz", 0xB900)):
        yield name, lambda r, op=op: Case((op | r.getrandbits(1) << 9 | r.getrandbits(8),))

    def through(r: random.Random, op: int) -> Case:
        rm = r.randrange(13)
        return Case((op | rm << 3,), {rm: target(r)})

    for name, op in (("bx", 0x4700), ("blx", 0x4780), ("mov pc", 0x4687)):
        yield name, lambda r, op=op: through(r, op)

    def popped(r: random.Random, regs: list[int], code: tuple[int, ...]) -> Case:
        return Case(code, words={SP + 4 * len(regs): target(r)})

    def pop(r: random.Random) -> Case:
        regs = reg_list(r, range(8))
        return popped(r, regs, (0xBD00 | bits(regs),))

    def pop_wide(r: random.Random) -> Case:
        regs = reg_list(r, range(13))
        return popped(r, regs, (0xE8BD, 0x8000 | bits(regs)))

    yield "pop pc", pop
    yield "pop.w pc", pop_wide
    yield "ldr.w pc", lambda r: popped(r, [], (0xF8DD, 0xF000))


@unittest.skipUnless(at.unicorn_available(), "Unicorn is optional")
class Armv7mOracleTests(unittest.TestCase):
    def load(self, image: bytes) -> None:
        """Map `image` at `CODE` in a fresh emulator and a fresh Unicorn."""
        unicorn, self.arm = at._import_unicorn()
        self.memory = at.MemoryHarness({CODE: image})
        self.emulator = ae.Armv7mEmulator(
            self.memory, at.SelectorAddressMap((at.MappedRange(CODE, CODE + len(image), "code"),)))
        self.uc = unicorn.Uc(unicorn.UC_ARCH_ARM, unicorn.UC_MODE_THUMB)
        self.uc.ctl_set_cpu_model(self.arm.UC_CPU_ARM_CORTEX_M7)
        self.uc.mem_map(CODE - BRANCH_REACH, 2 * BRANCH_REACH)
        self.uc.mem_write(CODE, image)
        self.uc.mem_map(at._DTCM_BASE, at._DTCM_SIZE)
        self.reg_ids = [getattr(self.arm, f"UC_ARM_REG_R{i}") for i in range(13)]
        self.reg_ids += [self.arm.UC_ARM_REG_SP, self.arm.UC_ARM_REG_LR, self.arm.UC_ARM_REG_PC]

    def step(self, pc: int, case: Case, rng: random.Random) -> int:
        """Run `case` at `pc` on both backends, compare their states and return the next PC."""
        regs = [case.regs.get(i, value(rng)) & at.MASK32 for i in range(13)]
        flags = rng.randrange(16)
        ram = bytearray(rng.randbytes(RAM_BYTES))
        for address, word in case.words.items():
            struct.pack_into("<I", ram, address - RAM, word)
        self.memory.write_bytes(RAM, bytes(ram))
        self.uc.mem_write(RAM, bytes(ram))

        emulator = self.emulator
        emulator.regs[4:13] = regs[4:]
        emulator._set_nzcv(flags >> 3, flags >> 2, flags >> 1, flags)
        with self.assertRaisesRegex(at.TraceCaptureError, "step limit"):
            emulator.run_function(pc, args=regs[:4], sp=SP, max_steps=case.steps)

        for reg_id, initial in zip(self.reg_ids, (*regs, SP, ae.SENTINEL_LR | 1), strict=False):
            self.uc.reg_write(reg_id, initial)
        self.uc.reg_write(self.arm.UC_ARM_REG_APSR_NZCV, flags << 28)
        # Unicorn leaves predicated-out instructions out of its count.
        self.uc.emu_start(pc | 1, pc + 2 * len(case.code), count=1 if case.steps == 1 else 0)

        nzcv = emulator.flag_n << 3 | emulator.flag_z << 2 | emulator.flag_c << 1 | emulator.flag_v
        actual = [f"{reg:08x}" for reg in emulator.regs] + [f"{nzcv:04b}"]
        expected = [f"{self.uc.reg_read(reg_id):08x}" for reg_id in self.reg_ids]
        expected.append(f"{self.uc.reg_read(self.arm.UC_ARM_REG_APSR_NZCV) >> 28:04b}")
        code = " ".join(f"{halfword:04x}" for halfword in case.code)
        detail = f"code {code}, regs {[f'{reg:x}' for reg in regs]}, nzcv {flags:04b}"
        self.assertEqual(actual, expected, detail)
        self.assertEqual(self.memory.read_bytes(RAM, RAM_BYTES), bytes(self.uc.mem_read(RAM, RAM_BYTES)), detail)
        return emulator.regs[15]

    def compare(self, encodings: Iterator[tuple[str, Build]]) -> dict[str, set[bool]]:
        """Compare seeded cases of each encoding and return whether they branched, by name."""
        rng = random.Random(0x7E)
        cases = {name: [build(rng) for _ in range(TRIALS)] for name, build in encodings}
        size = 2 * LITERAL_REACH + SLOT_BYTES * TRIALS * len(cases)
        image = bytearray(rng.randbytes(size))
        slots = range(LITERAL_REACH, size, SLOT_BYTES)
        for slot, case in zip(slots, (case for group in cases.values() for case in group), strict=False):
            struct.pack_into(f"<{len(case.code)}H", image, slot, *case.code)
        self.load(bytes(image))

        outcomes: dict[str, set[bool]] = {}
        pcs = iter(slots)
        for name, group in cases.items():
            placed = [(CODE + next(pcs), case) for case in group]
            with self.subTest(name):
                outcomes[name] = {self.step(pc, case, rng) != pc + 2 * len(case.code) for pc, case in placed}
        return outcomes

    def test_narrow_instructions_match_unicorn(self) -> None:
        self.compare(narrow_encodings())

    def test_wide_instructions_match_unicorn(self) -> None:
        self.compare(wide_encodings())

    def test_branches_match_unicorn(self) -> None:
        outcomes = self.compare(branch_encodings())
        for name in CONDITIONAL:
            self.assertEqual(outcomes.get(name), {False, True}, name)


if __name__ == "__main__":
    unittest.main()
