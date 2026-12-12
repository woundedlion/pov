#!/usr/bin/env python3
"""Regenerate the host relax-bake asset (core/mesh/relax_bakes_generated.h).

The `relax_bake_gen` harness (tools/relax_bake_harness.cpp, built with
HS_RELAX_BAKE_EXTRACT) runs every bake-bearing SolidBuilder recipe and logs a
RELAX_BAKE block per payload. This script parses that stream and writes the
generated header.

`check` covers the file's form — banner, chunking, declaration layout — by
re-emitting the header from a fresh dump and diffing the full text.

Usage:
    <build>/relax_bake_gen | python tools/relax_bakes.py emit --stdin
    python tools/relax_bakes.py emit --dump captured_dump.txt
    <build>/relax_bake_gen | python tools/relax_bakes.py check --stdin
"""

from __future__ import annotations

import argparse
import difflib
from pathlib import Path
import struct
import sys


ROOT = Path(__file__).resolve().parents[1]
ASSET = ROOT / "core/mesh/relax_bakes_generated.h"


def float_from_bits(bits: int) -> float:
    return struct.unpack("!f", struct.pack("!I", bits))[0]


def c_float_literal(value: float) -> str:
    """C spelling of a float constant, exponent unpadded."""
    digits, _, exponent = f"{value:g}".partition("e")
    return f"{digits}e{int(exponent)}f" if exponent else f"{digits}f"


def float_bits(value: float) -> int:
    return struct.unpack("!I", struct.pack("!f", value))[0]


def unterminated_block(meta: dict, words: list[int]) -> ValueError:
    """Error for a bake the harness died inside; dropping it emits a short asset."""
    return ValueError(
        f"{meta['name']}: unterminated block ({len(words)} of "
        f"{3 * meta['vertices']} words, no RELAX_BAKE_END)"
    )


def parse_dump(text: str) -> list[dict]:
    """Parse RELAX_BAKE blocks into per-name payloads (first-seen order)."""
    bakes: dict[str, dict] = {}
    order: list[str] = []
    meta: dict | None = None
    words: list[int] = []
    grid: tuple[int, int, int] | None = None
    complete = False
    for lineno, line in enumerate(text.splitlines(), 1):
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "RELAX_BAKE_COMPLETE":
            if meta is not None:
                raise unterminated_block(meta, words)
            complete = True
        elif parts[0] == "RELAX_BAKE_BEGIN":
            complete = False
            if meta is not None:
                raise unterminated_block(meta, words)
            if len(parts) != 13:
                raise ValueError(
                    f"line {lineno}: RELAX_BAKE_BEGIN carries {len(parts) - 1} "
                    f"of 12 fields"
                )
            (name, iterations, v, f, i, topo, source, out, scale, bias,
             required_margin, actual_margin) = parts[1:13]
            current_grid = (int(scale), int(bias, 16), int(required_margin, 16))
            if grid is not None and current_grid != grid:
                raise ValueError(f"{name}: source identity grid mismatch")
            grid = current_grid
            margin = float_from_bits(int(actual_margin, 16))
            if not margin >= float_from_bits(int(required_margin, 16)):
                raise ValueError(
                    f"{name}: source quantization margin {margin:.9g} is below "
                    f"{float_from_bits(int(required_margin, 16)):.9g}"
                )
            meta = {
                "name": name,
                "source_grid": grid,
                "iterations": int(iterations),
                "vertices": int(v),
                "faces": int(f),
                "indices": int(i),
                "topology_hash": int(topo, 16),
                "source_hash": int(source, 16),
                "output_hash": int(out, 16),
                "source_margin": margin,
            }
            words = []
        elif parts[0] in ("RELAX_BAKE_DATA", "RELAX_BAKE_END") and meta is None:
            raise ValueError(f"{parts[0]} outside a block: dump starts mid-bake")
        elif parts[0] == "RELAX_BAKE_DATA":
            row = [int(word, 16) for word in parts[1:]]
            if len(row) != 3 or any(not 0 <= word <= 0xffffffff for word in row):
                raise ValueError(f"line {lineno}: RELAX_BAKE_DATA requires three uint32 words")
            words.extend(row)
        elif parts[0] == "RELAX_BAKE_END":
            if len(words) != 3 * meta["vertices"]:
                raise ValueError(
                    f"{meta['name']}: {len(words)} words for "
                    f"{meta['vertices']} vertices"
                )
            if vertex_hash(words) != meta["output_hash"]:
                raise ValueError(f"{meta['name']}: output hash mismatch")
            meta["bits"] = words
            existing = bakes.get(meta["name"])
            if existing is None:
                order.append(meta["name"])
                bakes[meta["name"]] = meta
            elif existing != meta:
                raise ValueError(f"{meta['name']}: nondeterministic duplicate")
            meta = None
    if meta is not None:
        raise unterminated_block(meta, words)
    if not order:
        raise ValueError("no RELAX_BAKE blocks found in dump")
    if not complete:
        raise ValueError("dump missing RELAX_BAKE_COMPLETE: harness did not finish")
    parsed = [bakes[name] for name in order]
    peer_hashes: dict[tuple[int, ...], dict[int, str]] = {}
    for bake in parsed:
        peer_key = (bake["vertices"], bake["faces"], bake["indices"],
                    bake["topology_hash"])
        peers = peer_hashes.setdefault(peer_key, {})
        collision = peers.get(bake["source_hash"])
        if collision is not None:
            raise ValueError(
                f"{bake['name']}: source identity collides with peer {collision}"
            )
        peers[bake["source_hash"]] = bake["name"]
    return parsed


def vertex_hash(words: list[int]) -> int:
    value = 2166136261
    for word in words:
        value = ((value ^ word) * 16777619) & 0xFFFFFFFF
    return value


def emit_header(bakes: list[dict]) -> str:
    source_scale, source_bias_bits, source_min_margin_bits = bakes[0]["source_grid"]
    lines = [
        "/*",
        " * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.",
        " * Licensed under the PolyForm Noncommercial License 1.0.0",
        " * Generated payloads; authored inputs: core/mesh/relax_bake_specs.h.",
        " * See tools/relax_bake_harness.cpp for authoring. Regenerate payloads with:",
        " *   <build>/relax_bake_gen | python tools/relax_bakes.py emit --stdin",
        f" * Source identity grid: scale {source_scale}, "
        f"bias bits 0x{source_bias_bits:08x},",
        f" * minimum boundary margin 0x{source_min_margin_bits:08x} "
        f"({c_float_literal(float_from_bits(source_min_margin_bits))}).",
        " */",
        "#pragma once",
        "",
        "#include <cstdint>",
        "#include <bit>",
        "#include <iterator>",
        '#include "core/mesh/relax_bake.h"',
        '#include "core/mesh/relax_bake_specs.h"',
        "",
        "#if defined(HS_RELAX_BAKE_EXTRACT)",
        "namespace Solids { namespace RelaxBakes = RelaxBakeSpecs; }",
        "#else",
        "// clang-format off",
        "namespace Solids {",
        "namespace RelaxBakes {",
        "",
        f'static_assert(MeshOps::RELAX_SOURCE_SCALE == {source_scale}.0f, "Regenerate relax bakes after changing RELAX_SOURCE_SCALE");',
        f'static_assert(std::bit_cast<uint32_t>(MeshOps::RELAX_SOURCE_BIAS) == 0x{source_bias_bits:08x}u, "Regenerate relax bakes after changing RELAX_SOURCE_BIAS");',
        f'static_assert(std::bit_cast<uint32_t>(MeshOps::RELAX_SOURCE_MIN_MARGIN) == 0x{source_min_margin_bits:08x}u, "Regenerate relax bakes after changing RELAX_SOURCE_MIN_MARGIN");',
        "",
    ]
    for bake in bakes:
        name = bake["name"]
        words = bake["bits"]
        lines.append(f"inline const uint32_t {name}_bits[] HS_PROGMEM_UNIQUE({name}_bits) = {{")
        for start in range(0, len(words), 8):
            chunk = ", ".join(f"0x{w:08x}u" for w in words[start:start + 8])
            lines.append(f"    {chunk},")
        lines.extend([
            "};",
            f"inline constexpr MeshOps::RelaxBake {name} = {{",
            f'    .name = RelaxBakeSpecs::{name}.name, .vertex_bits = {name}_bits,',
            f'    .vertex_count = {bake["vertices"]}, '
            f'.face_count = {bake["faces"]}, '
            f'.index_count = {bake["indices"]}, '
            f'.iterations = RelaxBakeSpecs::{name}.iterations,',
            f'    .source_hash = 0x{bake["source_hash"]:08x}u,',
            f'    .topology_hash = 0x{bake["topology_hash"]:08x}u,',
            f'    .output_hash = 0x{bake["output_hash"]:08x}u}};',
            f"static_assert(std::size({name}_bits) == 3u * {name}.vertex_count);",
            "",
        ])
    lines.extend([
        "} // namespace RelaxBakes",
        "} // namespace Solids",
        "// clang-format on",
        "#endif",
        "",
    ])
    return "\n".join(lines)


def read_dump(args: argparse.Namespace) -> str:
    """Read the harness dump from stdin or the named file."""
    if args.stdin:
        return sys.stdin.read()
    return Path(args.dump).read_text(encoding="utf-8", errors="replace")


def emit(args: argparse.Namespace) -> None:
    bakes = parse_dump(read_dump(args))
    ASSET.write_text(emit_header(bakes), encoding="utf-8", newline="\n")
    raw = sum(len(b["bits"]) * 4 for b in bakes)
    print(f"wrote {ASSET.relative_to(ROOT)}: {len(bakes)} bakes, {raw} bytes")


def check(args: argparse.Namespace) -> None:
    """Re-emit the header from a dump and diff the full text against the asset."""
    bakes = parse_dump(read_dump(args))
    generated = emit_header(bakes)
    # read_text decodes universal newlines, so a CRLF checkout compares equal.
    committed = ASSET.read_text(encoding="utf-8")
    name = ASSET.relative_to(ROOT).as_posix()
    if generated != committed:
        diff = difflib.unified_diff(committed.splitlines(),
                                    generated.splitlines(),
                                    fromfile=name, tofile="regenerated",
                                    lineterm="")
        for line in list(diff)[:40]:
            print(line, file=sys.stderr)
        sys.exit(
            f"{name} is out of sync with tools/relax_bakes.py; regenerate with: "
            "relax_bake_gen | python tools/relax_bakes.py emit --stdin")
    print(f"{name} matches the regenerated header in full: "
          f"{len(bakes)} bake payload(s).")


def add_dump_source(parser: argparse.ArgumentParser) -> None:
    """Add the mutually exclusive --stdin / --dump input selection."""
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--stdin", action="store_true",
                       help="read the harness dump from stdin")
    group.add_argument("--dump", help="read the harness dump from a file")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    emit_parser = sub.add_parser("emit", help="write the header from a dump")
    add_dump_source(emit_parser)
    emit_parser.set_defaults(func=emit)
    check_parser = sub.add_parser(
        "check", help="diff the header re-emitted from a dump against the asset")
    add_dump_source(check_parser)
    check_parser.set_defaults(func=check)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
