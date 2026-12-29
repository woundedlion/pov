# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Integer Thumb and Thumb-2 interpreter for ordered execution traces."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence

from armv7m_trace import (
    MASK32, EmulatedWorkloadCapture, FrameExecutionResult, MemoryHarness,
    SelectorAddressMap, TraceCaptureError, _instruction_spans,
)
import layout_records as lr

# Instructions one emulated call may execute.
DEFAULT_MAX_STEPS = 250_000
SENTINEL_LR = 0xFFFFFFFE


def _sign_extend(value: int, bits: int) -> int:
    sign_bit = 1 << (bits - 1)
    return (value ^ sign_bit) - sign_bit


def _add_with_carry(a: int, b: int, carry_in: int) -> tuple[int, int, int, int, int]:
    ua = a & MASK32
    ub = b & MASK32
    cin = 1 if carry_in else 0
    unsigned_sum = ua + ub + cin
    result = unsigned_sum & MASK32
    carry_out = 1 if unsigned_sum > MASK32 else 0
    sa = ua - 0x100000000 if (ua & 0x80000000) else ua
    sb = ub - 0x100000000 if (ub & 0x80000000) else ub
    sr = result - 0x100000000 if (result & 0x80000000) else result
    overflow = 1 if (sa + sb + cin) != sr else 0
    neg = (result >> 31) & 1
    zero = 1 if result == 0 else 0
    return result, neg, zero, carry_out, overflow


def _shift_c(value: int, shift_type: int, amount: int, carry_in: int) -> tuple[int, int]:
    val = value & MASK32
    if amount == 0:
        return val, carry_in
    if shift_type == 0:  # LSL
        if amount < 32:
            return (val << amount) & MASK32, (val >> (32 - amount)) & 1
        if amount == 32:
            return 0, val & 1
        return 0, 0
    if shift_type == 1:  # LSR
        if amount < 32:
            return val >> amount, (val >> (amount - 1)) & 1
        if amount == 32:
            return 0, (val >> 31) & 1
        return 0, 0
    if shift_type == 2:  # ASR
        sign = (val >> 31) & 1
        sval = val - 0x100000000 if sign else val
        if amount < 32:
            return (sval >> amount) & MASK32, (val >> (amount - 1)) & 1
        return (MASK32 if sign else 0), sign
    # ROR
    rot = amount & 31
    if rot == 0:
        return val, (val >> 31) & 1
    res = ((val >> rot) | (val << (32 - rot))) & MASK32
    return res, (res >> 31) & 1


def _thumb_expand_imm_c(i_bit: int, imm3: int, imm8: int, carry_in: int) -> tuple[int, int]:
    imm12 = ((i_bit & 1) << 11) | ((imm3 & 7) << 8) | (imm8 & 0xFF)
    if (imm12 >> 10) == 0:
        ctrl = (imm12 >> 8) & 3
        b = imm8 & 0xFF
        if ctrl == 0:
            val = b
        elif ctrl == 1:
            val = (b << 16) | b
        elif ctrl == 2:
            val = (b << 24) | (b << 8)
        else:
            val = (b << 24) | (b << 16) | (b << 8) | b
        return val & MASK32, carry_in
    unrotated = 0x80 | (imm8 & 0x7F)
    return _shift_c(unrotated, 3, (imm12 >> 7) & 0x1F, carry_in)


def _decode_it_conditions(firstcond: int, mask: int) -> list[int]:
    base = firstcond & 0xE
    if mask & 1:
        return [
            firstcond,
            base | ((mask >> 3) & 1),
            base | ((mask >> 2) & 1),
            base | ((mask >> 1) & 1),
        ]
    if mask & 2:
        return [
            firstcond,
            base | ((mask >> 3) & 1),
            base | ((mask >> 2) & 1),
        ]
    if mask & 4:
        return [firstcond, base | ((mask >> 3) & 1)]
    return [firstcond]


def _unsupported_thumb32(pc: int, hw1: int, hw2: int) -> TraceCaptureError:
    return TraceCaptureError(
        f"unsupported 32-bit Thumb-2 instruction 0x{hw1:04x} 0x{hw2:04x} at 0x{pc:08x}"
    )


class Armv7mEmulator:
    """Deterministic instruction-byte executor for an integer Thumb/Thumb-2 subset.

    Any other instruction, floating point included, raises TraceCaptureError.
    `UnicornPhantasmTracer` runs whole effects.
    """

    def __init__(
        self,
        memory: MemoryHarness,
        selector_map: SelectorAddressMap,
        *,
        verify_digests: bool = True,
    ) -> None:
        if verify_digests:
            selector_map.verify_memory_digests(memory.read_bytes)
        self.memory = memory
        self.selector_map = selector_map
        self.regs = [0] * 16
        self.flag_n = 0
        self.flag_z = 0
        self.flag_c = 0
        self.flag_v = 0
        self._it_queue: list[int] = []

    def _cond_passed(self, cond: int) -> bool:
        c = cond & 0xF
        if c == 0x0:
            return self.flag_z == 1
        if c == 0x1:
            return self.flag_z == 0
        if c == 0x2:
            return self.flag_c == 1
        if c == 0x3:
            return self.flag_c == 0
        if c == 0x4:
            return self.flag_n == 1
        if c == 0x5:
            return self.flag_n == 0
        if c == 0x6:
            return self.flag_v == 1
        if c == 0x7:
            return self.flag_v == 0
        if c == 0x8:
            return self.flag_c == 1 and self.flag_z == 0
        if c == 0x9:
            return self.flag_c == 0 or self.flag_z == 1
        if c == 0xA:
            return self.flag_n == self.flag_v
        if c == 0xB:
            return self.flag_n != self.flag_v
        if c == 0xC:
            return self.flag_z == 0 and self.flag_n == self.flag_v
        if c == 0xD:
            return self.flag_z == 1 or self.flag_n != self.flag_v
        return True

    def _set_nz(self, result: int) -> None:
        val = result & MASK32
        self.flag_n = (val >> 31) & 1
        self.flag_z = 1 if val == 0 else 0

    def _set_nzcv(self, n: int, z: int, c: int, v: int) -> None:
        self.flag_n = n & 1
        self.flag_z = z & 1
        self.flag_c = c & 1
        self.flag_v = v & 1

    def _read_reg(self, reg: int, pc: int) -> int:
        if reg == 15:
            return (pc + 4) & MASK32
        return self.regs[reg] & MASK32

    def run_function(
        self,
        entry_pc: int,
        *,
        args: Sequence[int] = (),
        sp: int = 0x2007F000,
        max_steps: int = DEFAULT_MAX_STEPS,
        frame: int = 2,
        anchor_us: float | None = None,
        render_buffer: tuple[int, int] | None = None,
    ) -> FrameExecutionResult:
        """Execute shipping Thumb bytes from `entry_pc` until return to `SENTINEL_LR`."""
        if len(args) > 4:
            raise ValueError("at most four register arguments (r0..r3) supported")
        if max_steps <= 0:
            raise ValueError("max_steps must be positive")
        self._it_queue.clear()
        for idx in range(4):
            self.regs[idx] = int(args[idx]) & MASK32 if idx < len(args) else 0
        self.regs[13] = sp & ~3
        self.regs[14] = SENTINEL_LR | 1
        pc = entry_pc & ~1
        self.regs[15] = pc

        events: list[tuple[str, int, int, int]] = []
        branch_counts: Counter[str] = Counter()
        block_counts: Counter[str] = Counter()
        at_block_entry = True
        sentinel_pc = SENTINEL_LR & ~1
        steps = 0

        while pc != sentinel_pc:
            if steps >= max_steps:
                raise TraceCaptureError(f"step limit ({max_steps}) exceeded at PC 0x{pc:08x}")
            hw1 = self.memory.read_u16(pc)
            insn_size = lr.thumb_instruction_size(hw1)
            hw2 = self.memory.read_u16(pc + 2) if insn_size == 4 else 0
            selector, rel_off = self.selector_map.resolve(pc, insn_size)

            events.append((selector, rel_off, insn_size, pc))
            if at_block_entry:
                block_counts[f"{selector}+{rel_off}"] += 1
                at_block_entry = False

            steps += 1
            self.memory.cycle_counter = (self.memory.cycle_counter + 1) & MASK32

            in_it = bool(self._it_queue)
            if in_it:
                it_cond = self._it_queue.pop(0)
                if not self._cond_passed(it_cond):
                    pc = (pc + insn_size) & MASK32
                    self.regs[15] = pc
                    continue

            next_pc, branched = (
                self._step_thumb16(pc, hw1, in_it=in_it)
                if insn_size == 2
                else self._step_thumb32(pc, hw1, hw2)
            )
            if branched:
                branch_counts[f"{selector}+{rel_off}"] += 1
                at_block_entry = True
            pc = next_pc & ~1
            self.regs[15] = pc

        runs = lr.compress_executed_pc_runs(events)
        window = lr.FrameTraceWindow(frame=frame, runs=runs, anchor_us=anchor_us)
        r_hash = (
            self.memory.render_hash(render_buffer[0], render_buffer[1])
            if render_buffer is not None
            else None
        )
        return FrameExecutionResult(
            frame=frame,
            window=window,
            step_count=steps,
            return_value=self.regs[0] & MASK32,
            branch_counts=dict(sorted(branch_counts.items())),
            block_counts=dict(sorted(block_counts.items())),
            render_hash=r_hash,
        )

    def capture_workload_trace(
        self,
        *,
        diagnostic_image_sha256: str,
        workload_id: str,
        entry_pc: int,
        frame_numbers: Sequence[int],
        frame_args: Mapping[int, Sequence[int]],
        anchor_us_by_frame: Mapping[int, float],
        symbols: Sequence[str] = (),
        max_steps_per_frame: int = DEFAULT_MAX_STEPS,
        render_buffer: tuple[int, int] | None,
    ) -> EmulatedWorkloadCapture:
        """Step multiple deterministic frames and package a shipping `TraceRecord`."""
        if not frame_numbers:
            raise ValueError("frame_numbers must not be empty")
        frame_results: list[FrameExecutionResult] = []
        agg_branches: Counter[str] = Counter()
        agg_blocks: Counter[str] = Counter()
        step_counts: dict[int, int] = {}
        render_hashes: dict[int, str] = {}

        for frame_num in frame_numbers:
            res = self.run_function(
                entry_pc,
                args=frame_args.get(frame_num, ()),
                max_steps=max_steps_per_frame,
                frame=frame_num,
                anchor_us=anchor_us_by_frame.get(frame_num),
                render_buffer=render_buffer,
            )
            frame_results.append(res)
            agg_branches.update(res.branch_counts)
            agg_blocks.update(res.block_counts)
            assert res.step_count is not None
            step_counts[frame_num] = res.step_count
            if res.render_hash is not None:
                render_hashes[frame_num] = res.render_hash

        windows = tuple(item.window for item in frame_results)
        trace = lr.TraceRecord(
            diagnostic_image_sha256=diagnostic_image_sha256,
            workload_id=workload_id,
            evidence_level="ordered",
            sampling_method=lr.EMULATOR_TRACE_SOURCE,
            rate_hz=None,
            lost_events=lr.LostEvents(),
            symbols=symbols,
            spans=_instruction_spans(windows),
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=False,
            control_flow_matched=True,
            render_output_matched=True,
            unknowns=(lr.HYPOTHETICAL_STREAM_UNKNOWN,),
            windows=windows,
            trace_source=lr.EMULATOR_TRACE_SOURCE,
        )
        return EmulatedWorkloadCapture(
            trace=trace,
            frames=tuple(frame_results),
            branch_counts=dict(sorted(agg_branches.items())),
            block_counts=dict(sorted(agg_blocks.items())),
            frame_step_counts=step_counts,
            render_hashes=render_hashes,
        )

    def _step_thumb16(
        self,
        pc: int,
        hw: int,
        *,
        in_it: bool,
    ) -> tuple[int, bool]:
        set_flags = not in_it
        next_pc = (pc + 2) & MASK32
        top5 = (hw >> 11) & 0x1F

        if top5 in (0b00000, 0b00001, 0b00010):
            imm5 = (hw >> 6) & 0x1F
            rm = (hw >> 3) & 7
            rd = hw & 7
            stype = top5 & 3
            amount = 32 if (imm5 == 0 and stype in (1, 2)) else imm5
            res, carry = _shift_c(self.regs[rm], stype, amount, self.flag_c)
            self.regs[rd] = res
            if set_flags:
                self._set_nz(res)
                self.flag_c = carry
            return next_pc, False

        if top5 == 0b00011:
            sub_op = (hw >> 9) & 3
            rn = (hw >> 3) & 7
            rd = hw & 7
            field3 = (hw >> 6) & 7
            operand = field3 if (sub_op & 2) else self.regs[field3]
            if sub_op & 1:
                res, n, z, c, v = _add_with_carry(self.regs[rn], (~operand) & MASK32, 1)
            else:
                res, n, z, c, v = _add_with_carry(self.regs[rn], operand, 0)
            self.regs[rd] = res
            if set_flags:
                self._set_nzcv(n, z, c, v)
            return next_pc, False

        if top5 == 0b00100:  # MOVS Rd, #imm8
            rd = (hw >> 8) & 7
            val = hw & 0xFF
            self.regs[rd] = val
            if set_flags:
                self._set_nz(val)
            return next_pc, False

        if top5 == 0b00101:  # CMP Rn, #imm8
            rn = (hw >> 8) & 7
            _, n, z, c, v = _add_with_carry(self.regs[rn], (~(hw & 0xFF)) & MASK32, 1)
            self._set_nzcv(n, z, c, v)
            return next_pc, False

        if top5 == 0b00110:  # ADDS Rdn, #imm8
            rdn = (hw >> 8) & 7
            res, n, z, c, v = _add_with_carry(self.regs[rdn], hw & 0xFF, 0)
            self.regs[rdn] = res
            if set_flags:
                self._set_nzcv(n, z, c, v)
            return next_pc, False

        if top5 == 0b00111:  # SUBS Rdn, #imm8
            rdn = (hw >> 8) & 7
            res, n, z, c, v = _add_with_carry(self.regs[rdn], (~(hw & 0xFF)) & MASK32, 1)
            self.regs[rdn] = res
            if set_flags:
                self._set_nzcv(n, z, c, v)
            return next_pc, False

        if (hw >> 10) == 0b010000:
            op = (hw >> 6) & 0xF
            rm = (hw >> 3) & 7
            rdn = hw & 7
            a = self.regs[rdn] & MASK32
            b = self.regs[rm] & MASK32
            if op == 0x0:  # ANDS
                res = a & b
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0x1:  # EORS
                res = a ^ b
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op in (0x2, 0x3, 0x4, 0x7):
                stype = {0x2: 0, 0x3: 1, 0x4: 2, 0x7: 3}[op]
                res, carry = _shift_c(a, stype, b & 0xFF, self.flag_c)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
                    self.flag_c = carry
            elif op == 0x5:  # ADCS
                res, n, z, c, v = _add_with_carry(a, b, self.flag_c)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nzcv(n, z, c, v)
            elif op == 0x6:  # SBCS
                res, n, z, c, v = _add_with_carry(a, (~b) & MASK32, self.flag_c)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nzcv(n, z, c, v)
            elif op == 0x8:  # TST
                self._set_nz(a & b)
            elif op == 0x9:  # RSBS Rd, Rm, #0
                res, n, z, c, v = _add_with_carry(0, (~b) & MASK32, 1)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nzcv(n, z, c, v)
            elif op == 0xA:  # CMP
                _, n, z, c, v = _add_with_carry(a, (~b) & MASK32, 1)
                self._set_nzcv(n, z, c, v)
            elif op == 0xB:  # CMN
                _, n, z, c, v = _add_with_carry(a, b, 0)
                self._set_nzcv(n, z, c, v)
            elif op == 0xC:  # ORRS
                res = a | b
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0xD:  # MULS
                res = (a * b) & MASK32
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0xE:  # BICS
                res = a & (~b & MASK32)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0xF:  # MVNS
                res = (~b) & MASK32
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            return next_pc, False

        if (hw >> 10) == 0b010001:
            op = (hw >> 8) & 3
            rm = (hw >> 3) & 0xF
            rd = (((hw >> 7) & 1) << 3) | (hw & 7)
            if op == 0b00:  # ADD high
                val = (self._read_reg(rd, pc) + self._read_reg(rm, pc)) & MASK32
                if rd == 15:
                    return val & ~1, True
                self.regs[rd] = val
                return next_pc, False
            if op == 0b01:  # CMP high
                _, n, z, c, v = _add_with_carry(
                    self._read_reg(rd, pc), (~self._read_reg(rm, pc)) & MASK32, 1
                )
                self._set_nzcv(n, z, c, v)
                return next_pc, False
            if op == 0b10:  # MOV high
                val = self._read_reg(rm, pc)
                if rd == 15:
                    return val & ~1, True
                self.regs[rd] = val
                return next_pc, False
            # BX / BLX
            target = self._read_reg(rm, pc)
            if (hw >> 7) & 1:
                self.regs[14] = (pc + 2) | 1
            return target & ~1, True

        if top5 == 0b01001:  # LDR Rt, [PC, #imm8*4]
            rt = (hw >> 8) & 7
            addr = ((pc + 4) & ~3) + ((hw & 0xFF) << 2)
            self.regs[rt] = self.memory.read_u32(addr)
            return next_pc, False

        if (hw >> 12) == 0b0101:
            opb = (hw >> 9) & 7
            rm = (hw >> 6) & 7
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + self.regs[rm]) & MASK32
            if opb == 0:
                self.memory.write_u32(addr, self.regs[rt])
            elif opb == 1:
                self.memory.write_u16(addr, self.regs[rt])
            elif opb == 2:
                self.memory.write_u8(addr, self.regs[rt])
            elif opb == 3:
                self.regs[rt] = _sign_extend(self.memory.read_u8(addr), 8) & MASK32
            elif opb == 4:
                self.regs[rt] = self.memory.read_u32(addr)
            elif opb == 5:
                self.regs[rt] = self.memory.read_u16(addr)
            elif opb == 6:
                self.regs[rt] = self.memory.read_u8(addr)
            else:
                self.regs[rt] = _sign_extend(self.memory.read_u16(addr), 16) & MASK32
            return next_pc, False

        if top5 in (0b01100, 0b01101):
            imm = ((hw >> 6) & 0x1F) << 2
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + imm) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u32(addr)
            else:
                self.memory.write_u32(addr, self.regs[rt])
            return next_pc, False

        if top5 in (0b01110, 0b01111):
            imm = (hw >> 6) & 0x1F
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + imm) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u8(addr)
            else:
                self.memory.write_u8(addr, self.regs[rt])
            return next_pc, False

        if top5 in (0b10000, 0b10001):
            imm = ((hw >> 6) & 0x1F) << 1
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + imm) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u16(addr)
            else:
                self.memory.write_u16(addr, self.regs[rt])
            return next_pc, False

        if top5 in (0b10010, 0b10011):
            rt = (hw >> 8) & 7
            addr = (self.regs[13] + ((hw & 0xFF) << 2)) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u32(addr)
            else:
                self.memory.write_u32(addr, self.regs[rt])
            return next_pc, False

        if top5 == 0b10100:  # ADR Rd, label
            rd = (hw >> 8) & 7
            self.regs[rd] = (((pc + 4) & ~3) + ((hw & 0xFF) << 2)) & MASK32
            return next_pc, False

        if top5 == 0b10101:  # ADD Rd, SP, #imm8*4
            rd = (hw >> 8) & 7
            self.regs[rd] = (self.regs[13] + ((hw & 0xFF) << 2)) & MASK32
            return next_pc, False

        if (hw >> 12) == 0b1011:
            if (hw >> 8) == 0b10110000:
                imm = (hw & 0x7F) << 2
                if (hw >> 7) & 1:
                    self.regs[13] = (self.regs[13] - imm) & MASK32
                else:
                    self.regs[13] = (self.regs[13] + imm) & MASK32
                return next_pc, False

            if (hw & 0xF500) == 0xB100:  # CBZ / CBNZ
                is_nz = (hw >> 11) & 1
                imm = (((hw >> 9) & 1) << 6) | (((hw >> 3) & 0x1F) << 1)
                rn = hw & 7
                val = self.regs[rn] & MASK32
                taken = (val != 0) if is_nz else (val == 0)
                if taken:
                    return (pc + 4 + imm) & MASK32, True
                return next_pc, False

            if (hw >> 8) == 0b10110010:  # SXTH / SXTB / UXTH / UXTB
                op = (hw >> 6) & 3
                rm = (hw >> 3) & 7
                rd = hw & 7
                val = self.regs[rm]
                if op == 0:
                    self.regs[rd] = _sign_extend(val & 0xFFFF, 16) & MASK32
                elif op == 1:
                    self.regs[rd] = _sign_extend(val & 0xFF, 8) & MASK32
                elif op == 2:
                    self.regs[rd] = val & 0xFFFF
                else:
                    self.regs[rd] = val & 0xFF
                return next_pc, False

            if (hw & 0xFE00) == 0xB400:  # PUSH
                reg_list = [r for r in range(8) if (hw >> r) & 1]
                if (hw >> 8) & 1:
                    reg_list.append(14)
                addr = (self.regs[13] - 4 * len(reg_list)) & MASK32
                self.regs[13] = addr
                for idx, reg in enumerate(reg_list):
                    self.memory.write_u32(addr + 4 * idx, self.regs[reg])
                return next_pc, False

            if (hw & 0xFE00) == 0xBC00:  # POP
                reg_list = [r for r in range(8) if (hw >> r) & 1]
                pop_pc = bool((hw >> 8) & 1)
                addr = self.regs[13] & MASK32
                for idx, reg in enumerate(reg_list):
                    self.regs[reg] = self.memory.read_u32(addr + 4 * idx)
                offset = 4 * len(reg_list)
                if pop_pc:
                    loaded_pc = self.memory.read_u32(addr + offset)
                    self.regs[13] = (addr + offset + 4) & MASK32
                    return loaded_pc & ~1, True
                self.regs[13] = (addr + offset) & MASK32
                return next_pc, False

            if (hw >> 8) == 0b10111111:  # IT or NOP/hints
                mask = hw & 0xF
                if mask != 0:
                    firstcond = (hw >> 4) & 0xF
                    self._it_queue = _decode_it_conditions(firstcond, mask)
                return next_pc, False

        if top5 in (0b11000, 0b11001):  # STMIA / LDMIA
            rn = (hw >> 8) & 7
            reg_list = [r for r in range(8) if (hw >> r) & 1]
            addr = self.regs[rn] & MASK32
            if top5 & 1:
                for idx, reg in enumerate(reg_list):
                    self.regs[reg] = self.memory.read_u32(addr + 4 * idx)
                if rn not in reg_list:
                    self.regs[rn] = (addr + 4 * len(reg_list)) & MASK32
            else:
                for idx, reg in enumerate(reg_list):
                    self.memory.write_u32(addr + 4 * idx, self.regs[reg])
                self.regs[rn] = (addr + 4 * len(reg_list)) & MASK32
            return next_pc, False

        if (hw >> 12) == 0b1101:
            cond = (hw >> 8) & 0xF
            if cond < 0xE:
                if self._cond_passed(cond):
                    offset = _sign_extend(hw & 0xFF, 8) << 1
                    return (pc + 4 + offset) & MASK32, True
                return next_pc, False

        if top5 == 0b11100:  # B imm11
            offset = _sign_extend(hw & 0x7FF, 11) << 1
            return (pc + 4 + offset) & MASK32, True

        raise TraceCaptureError(f"unsupported 16-bit Thumb instruction 0x{hw:04x} at 0x{pc:08x}")

    def _step_thumb32(
        self,
        pc: int,
        hw1: int,
        hw2: int,
    ) -> tuple[int, bool]:
        next_pc = (pc + 4) & MASK32

        # Branches and miscellaneous control: hw1 = 11110..., hw2 = 1...
        if (hw1 & 0xF800) == 0xF000 and (hw2 & 0x8000) == 0x8000:
            if hw1 == 0xF3AF and (hw2 & 0xFF00) == 0x8000:
                return next_pc, False  # NOP.W / hints

            op_hi = hw2 & 0xD000
            if op_hi in (0xD000, 0x9000):  # BL or B.W
                s = (hw1 >> 10) & 1
                imm10 = hw1 & 0x3FF
                j1 = (hw2 >> 13) & 1
                j2 = (hw2 >> 11) & 1
                imm11 = hw2 & 0x7FF
                i1 = (~(j1 ^ s)) & 1
                i2 = (~(j2 ^ s)) & 1
                raw = (s << 24) | (i1 << 23) | (i2 << 22) | (imm10 << 12) | (imm11 << 1)
                if s:
                    raw -= 1 << 25
                if op_hi == 0xD000:
                    self.regs[14] = (pc + 4) | 1
                return (pc + 4 + raw) & MASK32, True

            if op_hi == 0x8000:  # B<cc>.W
                cond = (hw1 >> 6) & 0xF
                if cond < 0xE:
                    if self._cond_passed(cond):
                        s = (hw1 >> 10) & 1
                        imm6 = hw1 & 0x3F
                        j1 = (hw2 >> 13) & 1
                        j2 = (hw2 >> 11) & 1
                        imm11 = hw2 & 0x7FF
                        raw = (s << 20) | (j2 << 19) | (j1 << 18) | (imm6 << 12) | (imm11 << 1)
                        if s:
                            raw -= 1 << 21
                        return (pc + 4 + raw) & MASK32, True
                    return next_pc, False

        # Plain binary 12/16-bit immediate: MOVW, MOVT, ADDW, SUBW
        if (hw1 & 0xFB00) == 0xF200 and (hw2 & 0x8000) == 0:
            i_bit = (hw1 >> 10) & 1
            imm4 = hw1 & 0xF
            imm3 = (hw2 >> 12) & 7
            rd = (hw2 >> 8) & 0xF
            imm8 = hw2 & 0xFF
            op = hw1 & 0xFBF0
            imm12 = (i_bit << 11) | (imm3 << 8) | imm8
            imm16 = (imm4 << 12) | imm12
            if op == 0xF240:  # MOVW
                self.regs[rd] = imm16
                return next_pc, False
            if op == 0xF2C0:  # MOVT
                self.regs[rd] = (self.regs[rd] & 0xFFFF) | (imm16 << 16)
                return next_pc, False
            base_val = ((pc + 4) & ~3) if imm4 == 15 else (self.regs[imm4] & MASK32)
            if op == 0xF200:  # ADDW / ADR.W
                self.regs[rd] = (base_val + imm12) & MASK32
                return next_pc, False
            if op == 0xF2A0:  # SUBW / ADR.W
                self.regs[rd] = (base_val - imm12) & MASK32
                return next_pc, False

        # Modified 12-bit immediate data processing
        if (hw1 & 0xFA00) == 0xF000 and (hw2 & 0x8000) == 0:
            i_bit = (hw1 >> 10) & 1
            op = (hw1 >> 5) & 0xF
            s_bit = (hw1 >> 4) & 1
            rn = hw1 & 0xF
            imm3 = (hw2 >> 12) & 7
            rd = (hw2 >> 8) & 0xF
            imm8 = hw2 & 0xFF
            imm32, carry = _thumb_expand_imm_c(i_bit, imm3, imm8, self.flag_c)
            return self._exec_dp32(
                op=op,
                s_bit=s_bit,
                rn=rn,
                rd=rd,
                operand2=imm32,
                shift_carry=carry,
                pc=pc,
                next_pc=next_pc,
            )

        # Shifted-register data processing
        if (hw1 & 0xFE00) == 0xEA00:
            op = (hw1 >> 5) & 0xF
            s_bit = (hw1 >> 4) & 1
            rn = hw1 & 0xF
            imm3 = (hw2 >> 12) & 7
            rd = (hw2 >> 8) & 0xF
            imm2 = (hw2 >> 6) & 3
            stype = (hw2 >> 4) & 3
            rm = hw2 & 0xF
            amount = (imm3 << 2) | imm2
            if stype == 3 and amount == 0:  # RRX
                shifted = (self.flag_c << 31) | (self.regs[rm] >> 1)
                carry = self.regs[rm] & 1
            else:
                if stype in (1, 2) and amount == 0:
                    amount = 32
                shifted, carry = _shift_c(self.regs[rm], stype, amount, self.flag_c)
            return self._exec_dp32(
                op=op,
                s_bit=s_bit,
                rn=rn,
                rd=rd,
                operand2=shifted,
                shift_carry=carry,
                pc=pc,
                next_pc=next_pc,
            )

        # Register shifts: LSL.W, LSR.W, ASR.W, ROR.W
        if (hw1 & 0xFF80) == 0xFA00 and (hw2 & 0xF0F0) == 0xF000:
            stype = (hw1 >> 5) & 3
            s_bit = (hw1 >> 4) & 1
            rn = hw1 & 0xF
            rd = (hw2 >> 8) & 0xF
            rm = hw2 & 0xF
            res, carry = _shift_c(self.regs[rn], stype, self.regs[rm] & 0xFF, self.flag_c)
            self.regs[rd] = res
            if s_bit:
                self._set_nz(res)
                self.flag_c = carry
            return next_pc, False

        # Multiply / accumulate: MUL, MLA, MLS
        if (hw1 & 0xFFF0) == 0xFB00 and (hw2 & 0x00E0) == 0x0000:
            rn = hw1 & 0xF
            ra = (hw2 >> 12) & 0xF
            rd = (hw2 >> 8) & 0xF
            rm = hw2 & 0xF
            prod = (self.regs[rn] * self.regs[rm]) & MASK32
            if (hw2 >> 4) & 1:  # MLS
                self.regs[rd] = (self.regs[ra] - prod) & MASK32
            elif ra == 15:  # MUL
                self.regs[rd] = prod
            else:  # MLA
                self.regs[rd] = (self.regs[ra] + prod) & MASK32
            return next_pc, False

        # Load/store multiple: LDMIA.W, STMIA.W, LDMDB.W, STMDB.W (PUSH.W / POP.W)
        if (hw1 & 0xFFC0) in (0xE880, 0xE900):
            increment_after = not (hw1 & 0x0100)
            wback = bool((hw1 >> 5) & 1)
            is_load = bool((hw1 >> 4) & 1)
            rn = hw1 & 0xF
            regs = [r for r in range(16) if (hw2 >> r) & 1]
            base = self.regs[rn] & MASK32
            start_addr = base if increment_after else (base - 4 * len(regs)) & MASK32
            end_addr = (base + 4 * len(regs)) & MASK32 if increment_after else start_addr
            branched = False
            target_pc = next_pc
            for idx, r in enumerate(regs):
                slot = (start_addr + 4 * idx) & MASK32
                if is_load:
                    val = self.memory.read_u32(slot)
                    if r == 15:
                        target_pc = val & ~1
                        branched = True
                    else:
                        self.regs[r] = val
                else:
                    self.memory.write_u32(slot, self.regs[r])
            if wback and not (is_load and rn in regs):
                self.regs[rn] = end_addr
            return target_pc, branched

        # Single load/store 32-bit encodings (0xF800..0xF9FF)
        size_code = (hw1 >> 5) & 3  # 0=byte, 1=half, 2=word
        if (hw1 & 0xFE00) == 0xF800 and size_code != 3:
            sign_ext = bool((hw1 >> 8) & 1)
            has_imm12 = bool((hw1 >> 7) & 1)
            is_load = bool((hw1 >> 4) & 1)
            rn = hw1 & 0xF
            rt = (hw2 >> 12) & 0xF

            if is_load and rt == 15 and size_code != 2:
                return next_pc, False  # PLD, PLI and reserved hints
            if (sign_ext and (not is_load or size_code == 2)) or (rn == 15 and not is_load):
                raise _unsupported_thumb32(pc, hw1, hw2)

            if rn == 15 and is_load:  # PC-relative literal load [PC, #+/-imm12]
                add_off = has_imm12
                imm12 = hw2 & 0xFFF
                base = (pc + 4) & ~3
                addr = (base + imm12 if add_off else base - imm12) & MASK32
                return self._do_load_store32(
                    is_load=True,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                )

            if has_imm12:
                addr = (self.regs[rn] + (hw2 & 0xFFF)) & MASK32
                return self._do_load_store32(
                    is_load=is_load,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                )

            if (hw2 & 0x0800) == 0x0800:  # imm8 pre/post/negative
                p_bit = bool((hw2 >> 10) & 1)
                u_bit = bool((hw2 >> 9) & 1)
                w_bit = bool((hw2 >> 8) & 1)
                if not (p_bit or w_bit):
                    raise _unsupported_thumb32(pc, hw1, hw2)
                imm8 = hw2 & 0xFF
                delta = imm8 if u_bit else -imm8
                offset_addr = (self.regs[rn] + delta) & MASK32
                addr = offset_addr if p_bit else (self.regs[rn] & MASK32)
                res_pc, branched = self._do_load_store32(
                    is_load=is_load,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                )
                if w_bit:
                    self.regs[rn] = offset_addr
                return res_pc, branched

            if (hw2 & 0x0FC0) == 0x0000:  # register + LSL imm2
                imm2 = (hw2 >> 4) & 3
                rm = hw2 & 0xF
                addr = (self.regs[rn] + ((self.regs[rm] << imm2) & MASK32)) & MASK32
                return self._do_load_store32(
                    is_load=is_load,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                )

        raise _unsupported_thumb32(pc, hw1, hw2)

    def _exec_dp32(
        self,
        *,
        op: int,
        s_bit: int,
        rn: int,
        rd: int,
        operand2: int,
        shift_carry: int,
        pc: int,
        next_pc: int,
    ) -> tuple[int, bool]:
        a = self.regs[rn] & MASK32 if rn != 15 else 0
        b = operand2 & MASK32
        write_rd = True
        arith_flags: tuple[int, int, int, int] | None = None

        if op == 0b0000:  # AND / TST
            res = a & b
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b0001:  # BIC
            res = a & (~b & MASK32)
        elif op == 0b0010:  # ORR / MOV
            res = b if rn == 15 else (a | b)
        elif op == 0b0011:  # ORN / MVN
            res = (~b & MASK32) if rn == 15 else (a | (~b & MASK32))
        elif op == 0b0100:  # EOR / TEQ
            res = a ^ b
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b1000:  # ADD / CMN
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, b, 0)
            arith_flags = (n, z, c, v)
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b1010:  # ADC
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, b, self.flag_c)
            arith_flags = (n, z, c, v)
        elif op == 0b1011:  # SBC
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, (~b) & MASK32, self.flag_c)
            arith_flags = (n, z, c, v)
        elif op == 0b1101:  # SUB / CMP
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, (~b) & MASK32, 1)
            arith_flags = (n, z, c, v)
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b1110:  # RSB
            res, n, z, c, v = _add_with_carry((~self.regs[rn]) & MASK32, b, 1)
            arith_flags = (n, z, c, v)
        else:
            raise TraceCaptureError(f"unsupported 32-bit data-processing opcode {op:#x} at 0x{pc:08x}")

        if s_bit:
            if arith_flags is not None:
                self._set_nzcv(*arith_flags)
            else:
                self._set_nz(res)
                self.flag_c = shift_carry & 1

        if write_rd:
            if rd == 15:
                return res & ~1, True
            self.regs[rd] = res & MASK32
        return next_pc, False

    def _do_load_store32(
        self,
        *,
        is_load: bool,
        size_code: int,
        sign_ext: bool,
        rt: int,
        addr: int,
        next_pc: int,
    ) -> tuple[int, bool]:
        if is_load:
            if size_code == 0:
                val = self.memory.read_u8(addr)
                if sign_ext:
                    val = _sign_extend(val, 8) & MASK32
            elif size_code == 1:
                val = self.memory.read_u16(addr)
                if sign_ext:
                    val = _sign_extend(val, 16) & MASK32
            else:
                val = self.memory.read_u32(addr)
            if rt == 15:
                return val & ~1, True
            self.regs[rt] = val & MASK32
        else:
            val = self.regs[rt] & MASK32
            if size_code == 0:
                self.memory.write_u8(addr, val)
            elif size_code == 1:
                self.memory.write_u16(addr, val)
            else:
                self.memory.write_u32(addr, val)
        return next_pc, False
