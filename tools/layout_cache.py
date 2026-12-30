# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Atomic files, digests, shared artifact names and the content-addressed stage cache for layout tools."""

from __future__ import annotations

from collections.abc import Collection, Mapping, Sequence
from contextlib import suppress
import dataclasses
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import time
from typing import Any
import zlib

TOOLS_DIR = Path(__file__).resolve().parent

CACHE_SCHEMA = 1

#: Files that one layout tool writes and another reads.
SEARCH_REPORT = "search_report.json"
TRIAL_RECORD = "trial_record.json"
SEARCH_CHECKPOINT = "search_checkpoint.json"
CANDIDATE_LOG = "candidates.jsonl"
TRACES_INDEX = "traces_index.json"
COVERAGE_FILE = "coverage.json"
MODEL_FILE = "model.json"
MANIFEST_FILE = "manifest.json"

CACHED_STAGES: tuple[str, ...] = ("traces", "render_hashes", "trg", "search", "relink", "baseline", "captures")


def error_message(exc: Exception) -> str:
    """Describe a layout command failure, naming missing keys explicitly."""
    return f"missing key {exc}" if isinstance(exc, KeyError) else str(exc)


def write_bytes_atomic(path: Path, data: bytes) -> None:
    """Flush `data` to a temporary file before replacing its destination."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = tempfile.NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with tmp:
            tmp.write(data)
            tmp.flush()
            os.fsync(tmp.fileno())
        os.replace(tmp.name, path)
    except BaseException:
        with suppress(OSError):
            os.unlink(tmp.name)
        raise


def write_json_atomic(path: Path, payload: Mapping[str, Any], *, allow_nan: bool = True) -> None:
    """Atomically write `payload` as indented JSON with sorted keys."""
    encoded = json.dumps(payload, indent=2, sort_keys=True, allow_nan=allow_nan) + "\n"
    write_bytes_atomic(path, encoded.encode("utf-8"))


def read_json(path: Path) -> Any:
    """Parse a JSON file, with or without a byte order mark."""
    return json.loads(path.read_bytes())


def read_json_object(path: Path) -> dict[str, Any]:
    """Parse a plain `.json` or gzip-compressed `.json.gz` file that must hold an object."""
    if path.suffix.lower() == ".gz":
        try:
            with gzip.open(path, "rb") as handle:
                data = json.loads(handle.read())
        except (EOFError, zlib.error, gzip.BadGzipFile) as exc:
            raise ValueError(f"{path}: damaged gzip file") from exc
    else:
        data = read_json(path)
    if not isinstance(data, dict):
        raise ValueError(f"{path}: expected top-level JSON object")
    return data


def canonical(value: Any) -> Any:
    """Convert `value` to a JSON-encodable form whose encoding is independent of insertion order."""
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, Path):
        return value.as_posix()
    if hasattr(value, "to_dict"):
        return canonical(value.to_dict())
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return {f.name: canonical(getattr(value, f.name)) for f in dataclasses.fields(value)}
    if isinstance(value, Mapping):
        items = [(canonical(k), canonical(v)) for k, v in value.items()]
        if all(isinstance(k, str) for k, _ in items):
            return dict(sorted(items, key=lambda kv: kv[0]))
        return sorted(([k, v] for k, v in items), key=lambda kv: json.dumps(kv[0], sort_keys=True))
    if isinstance(value, (set, frozenset)):
        return sorted((canonical(v) for v in value), key=lambda v: json.dumps(v, sort_keys=True))
    if isinstance(value, (list, tuple)):
        return [canonical(v) for v in value]
    return repr(value)


def digest(value: Any) -> str:
    """SHA-256 of the canonical JSON encoding of `value`."""
    encoded = json.dumps(canonical(value), sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def file_digest(path: Path) -> str:
    """SHA-256 of a file's bytes."""
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def file_version(path: Path) -> list[int]:
    """Include NTFS change time so restored modification times cannot hide edits."""
    with path.open("rb") as stream:
        st = os.fstat(stream.fileno())
        changed = st.st_ctime_ns
        if os.name == "nt":
            import ctypes
            import msvcrt

            handle = ctypes.c_void_p(msvcrt.get_osfhandle(stream.fileno()))
            basic = (ctypes.c_longlong * 5)()
            get_info = ctypes.windll.kernel32.GetFileInformationByHandleEx
            if not get_info(handle, 0, ctypes.byref(basic), ctypes.sizeof(basic)):
                raise ctypes.WinError()
            changed = (basic[3] - 116444736000000000) * 100
        return [st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, changed]


def code_digest(names: Sequence[str]) -> str:
    """Digest of the named files under `tools/`; a missing file contributes its name only."""
    parts: dict[str, str | None] = {}
    for name in names:
        path = TOOLS_DIR / name
        parts[name] = file_digest(path) if path.is_file() else None
    return digest(parts)


class StageCache:
    """Directory of immutable entries keyed by stage and input digest.

    An entry is a directory holding `entry.json` plus any copied files; it is
    published with one directory rename, so a reader sees it whole or not at all.
    """

    def __init__(
        self,
        root: Path,
        *,
        bypass: Collection[str] = (),
    ) -> None:
        self.root = root
        self.bypass = frozenset(bypass)
        self.hits: dict[str, int] = {}
        self.misses: dict[str, int] = {}

    @property
    def compact_traces(self) -> Path:
        """Directory of the compact copies of a run's traces."""
        return self.root / "compact_traces"

    def key(self, stage: str, material: Mapping[str, Any]) -> str:
        """Entry key for `stage` given every input that determines its result."""
        return digest({"schema": CACHE_SCHEMA, "stage": stage, "material": material})

    def entry_dir(self, stage: str, key: str) -> Path:
        """Directory an entry for `stage`/`key` is published at."""
        return self.root / stage / key

    def get(self, stage: str, key: str, *, max_age_s: float | None = None) -> dict[str, Any] | None:
        """Return the entry payload, or None when absent, bypassed or older than `max_age_s`."""
        if stage in self.bypass:
            self.misses[stage] = self.misses.get(stage, 0) + 1
            return None
        entry_json = self.entry_dir(stage, key) / "entry.json"
        if not entry_json.is_file():
            self.misses[stage] = self.misses.get(stage, 0) + 1
            return None
        payload = json.loads(entry_json.read_text(encoding="utf-8"))
        if max_age_s is not None and time.time() - float(payload.get("created", 0.0)) > max_age_s:
            self.misses[stage] = self.misses.get(stage, 0) + 1
            return None
        self.hits[stage] = self.hits.get(stage, 0) + 1
        return dict(payload["payload"])

    def put(
        self,
        stage: str,
        key: str,
        payload: Mapping[str, Any],
        files: Mapping[str, Path] | None = None,
        *,
        replace: bool = False,
    ) -> None:
        """Publish `payload` and copies of `files` (entry-relative name -> source) as `stage`/`key`.

        A complete entry is kept unless `replace` is set or the stage is bypassed.
        """
        final = self.entry_dir(stage, key)
        final.parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(dir=final.parent, prefix=".stage-"))
        tmp = staging / "new"
        old = staging / "old"
        try:
            tmp.mkdir()
            for rel, src in (files or {}).items():
                dst = tmp / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                if src.is_dir():
                    shutil.copytree(src, dst)
                else:
                    shutil.copy2(src, dst)
            body = {"created": time.time(), "payload": dict(payload)}
            (tmp / "entry.json").write_text(
                json.dumps(body, indent=2, sort_keys=True) + "\n", encoding="utf-8"
            )
            keep_existing = not replace and stage not in self.bypass
            if final.exists():
                if keep_existing and (final / "entry.json").is_file():
                    return
                os.replace(final, old)
            try:
                os.replace(tmp, final)
            except OSError:
                if keep_existing and (final / "entry.json").is_file():
                    return
                if old.exists() and not final.exists():
                    os.replace(old, final)
                raise
        finally:
            shutil.rmtree(staging, ignore_errors=True)

    def summary(self) -> str:
        """One line of per-stage hit/miss counts for this run."""
        stages = sorted(set(self.hits) | set(self.misses))
        if not stages:
            return "cache: no lookups"
        return "cache: " + " ".join(
            f"{s}={self.hits.get(s, 0)}hit/{self.misses.get(s, 0)}miss" for s in stages
        )
