# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Summarize completed Phantasm playlist slots and compare their peaks."""

import argparse
import csv
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation
from pathlib import Path
import re

from cpp_roster import playlist_shows
from layout_records import FIRST_LIVE_FRAME, SHIPPING_RPM, is_commit, is_sha256
from parse_profile import DISPLAY_WINDOW_US

SELECTION = re.compile(r"^profile selected index=(\d+) segment=(\d+) role=(\w+) rows=(\d+) rpm=(\d+)$")
BUILD = re.compile(r"^build idx=(\d+) build=(\d+) ")
FRAME = re.compile(r"^ft (\d+) (\d+)$")
PROVENANCE_MARKER = "profile provenance:"
PROVENANCE = re.compile(rf"^{PROVENANCE_MARKER} (\w+)=(.*)$", re.M)
SCREEN_MARKER = "profile screening "
RECEIPT_SUFFIX = ".run.log"
# Peak columns of each accepted previous-CSV layout, with their spill columns.
PREVIOUS_COLUMNS = {
    'New peak ms': ('New spills/live',),
    'Peak ms': ('Spills', 'Draws'),
}


def preset_changes(timings, entered=True):
    """Yield departure and arrival frames for each (dwell, duration) pair."""
    frame = 1
    for dwell, duration in timings:
        # Setup and timed arrivals consume the first dwell step.
        change = frame + dwell - int(entered)
        frame = change + duration
        yield change, frame
        entered = bool(duration)


def raw_payload(body: str) -> str:
    """Return normalized serial output prior to provenance lines."""
    return body.replace("\r", "").partition(PROVENANCE_MARKER)[0]


def receipt_path(log: Path) -> Path:
    """Return the path of the upload receipt written beside a serial log."""
    return log.with_suffix(RECEIPT_SUFFIX)


def sweep_logs(directory: Path) -> list[Path]:
    """Return the serial logs of a full sweep in name order, without their upload receipts."""
    return sorted(p for p in directory.glob("full-sweep-*.log") if not p.name.endswith(RECEIPT_SUFFIX))


def require_continuous_capture(body, log):
    """Reject prefix captures even if a later handoff was appended."""
    if SCREEN_MARKER in body:
        raise ValueError(f'{log}: screening data cannot qualify a layout')


@dataclass
class Slot:
    """Draws in one completed show slot."""
    effect: str
    build_us: int
    segment: int
    role: str
    frames: list[tuple[int, int]] = field(default_factory=list)
    source_dirty: bool = False

    def add(self, render, frame):
        if self.frames and frame <= self.frames[-1][1]:
            raise ValueError(f'{self.effect}: scheduled frame repeated or went backwards')
        self.frames.append((render, frame))

    @property
    def missing_frames(self):
        return max(0, self.frames[-1][1] - FIRST_LIVE_FRAME + 1 - len(self.frames))

    @property
    def peak_row(self):
        """Return the peak render time and its first frame."""
        return max(self.frames, key=lambda pair: pair[0])

    @property
    def peak(self):
        return self.peak_row[0]

    @property
    def spills(self):
        return sum(render > DISPLAY_WINDOW_US for render, _ in self.frames)


def capture(log, roster):
    """Read completed slots from one full-image hardware run."""
    body = log.read_text(encoding='utf-8')
    require_continuous_capture(body, log)
    provenance = dict(PROVENANCE.findall(body))
    revision = provenance.get('source_sha', '')
    image = provenance.get('phantasm_hex_sha256', '')
    source_dirty = provenance.get('source_dirty') == '1'
    if not is_commit(revision) or not is_sha256(image):
        raise ValueError(f'{log}: missing exact firmware provenance')
    current = None
    index = None
    completed = []
    for line in body.splitlines():
        if found := SELECTION.fullmatch(line):
            if index is not None or int(found[4]) != len(roster) or int(found[5]) != SHIPPING_RPM:
                raise ValueError(f'{log}: unexpected playlist selection')
            index = int(found[1])
            segment, role = int(found[2]), found[3]
            if index >= len(roster):
                raise ValueError(f'{log}: selected an out-of-range index')
        elif found := BUILD.match(line):
            observed, build_us = map(int, found.groups())
            if index is None or observed != index:
                raise ValueError(f'{log}: unexpected playlist build at row {observed}')
            if current is not None:
                if not current.frames:
                    raise ValueError(f'{log}: {current.effect} has no live draw records')
                completed.append(current)
            current = Slot(roster[index], build_us, segment, role, source_dirty=source_dirty)
            index = (index + 1) % len(roster)
        elif line.startswith('ft '):
            if not (found := FRAME.fullmatch(line)):
                raise ValueError(f'{log}: malformed draw')
            if current is None:
                raise ValueError(f'{log}: frame before effect construction')
            current.add(*map(int, found.groups()))
    if not completed:
        raise ValueError(f'{log}: no completed show slots')
    return (revision, image), completed


def compare(roster, logs):
    """Require exact full-image coverage, then sort by the new peak."""
    captures = [capture(log, roster) for log in logs]
    if len({metadata for metadata, _ in captures}) != 1:
        raise ValueError('Capture revisions or full firmware hashes differ')
    if len({(slot.segment, slot.role) for _, captured in captures for slot in captured}) != 1:
        raise ValueError('Capture segments or timing roles differ')
    slots = {}
    for _, captured in captures:
        for slot in captured:
            if slot.effect in slots:
                raise ValueError(f'Duplicate slot for {slot.effect}')
            slots[slot.effect] = slot
    expected = set(roster)
    missing = expected - slots.keys()
    extra = slots.keys() - expected
    if missing or extra:
        raise ValueError(f'Incomplete comparison. Missing {sorted(missing)}. Extra {sorted(extra)}.')
    return captures[0][0], sorted(slots.values(), key=lambda slot: (-slot.peak, slot.effect))


def read_previous(path):
    """Return each effect's (peak ms, spills/live) from a sweep or report CSV."""
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames or ()
        peak = next((name for name in PREVIOUS_COLUMNS if name in columns), None)
        if peak is None:
            raise ValueError(f'{path}: missing a peak column; expected one of {", ".join(PREVIOUS_COLUMNS)}')
        spills = PREVIOUS_COLUMNS[peak]
        for name in ('Effect', *spills):
            if name not in columns:
                raise ValueError(f'{path}: missing column {name}')
        rows = {}
        for row in reader:
            try:
                rows[row['Effect']] = (Decimal(row[peak]), '/'.join(row[name] for name in spills))
            except (InvalidOperation, TypeError) as exc:
                raise ValueError(f'{path}:{reader.line_num}: malformed row') from exc
        return rows


def write_report(args):
    """Compare the captures in `args` with the previous CSV and write both reports."""
    roster = playlist_shows(args.playlist.read_text(encoding='utf-8'))
    previous = read_previous(args.previous)
    (source, image), slots = compare(roster, args.logs)
    fields = ('Effect', 'New peak ms', 'Peak frame', 'Delta ms', 'Previous peak ms',
              'New spills/live', 'Previous spills/live', 'Build ms')
    source_state = ' (with uncommitted changes)' if any(slot.source_dirty for slot in slots) else ''
    lines = [
        '# Full Phantasm sweep', '',
        f'Source `{source}`{source_state} and full firmware SHA-256 `{image}`, '
        f'segment {slots[0].segment} ({slots[0].role}).', '',
        'Rows are ordered by new peak render time.', '',
    ]
    for slot in slots:
        if slot.missing_frames:
            lines.append(f'Warning: {slot.effect} is missing {slot.missing_frames} scheduled frame(s).')
    if lines[-1]:
        lines.append('')
    lines.extend([
        '| ' + ' | '.join(fields) + ' |',
        '|---' + '|---:' * (len(fields) - 1) + '|',
    ])
    rows = []
    for slot in slots:
        render, frame = slot.peak_row
        peak = Decimal(render) / 1000
        prior, prior_spills = previous.get(slot.effect, (None, 'n/a'))
        delta = f'{peak - prior:+.3f}' if prior is not None else 'n/a'
        prior_peak = f'{prior:.3f}' if prior is not None else 'n/a'
        values = (slot.effect, f'{peak:.3f}', str(frame), delta, prior_peak,
                  f'{slot.spills}/{len(slot.frames)}', prior_spills, f'{slot.build_us / 1000:.3f}')
        rows.append(values)
        lines.append('| ' + ' | '.join(values) + ' |')
    with args.csv.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(rows)
    args.markdown.write_text('\n'.join(lines) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--playlist', type=Path, required=True)
    parser.add_argument('--previous', type=Path, required=True)
    parser.add_argument('--csv', type=Path, required=True)
    parser.add_argument('--markdown', type=Path, required=True)
    parser.add_argument('logs', nargs='+', type=Path)
    args = parser.parse_args()
    try:
        write_report(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
