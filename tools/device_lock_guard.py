#!/usr/bin/env python3
"""Serialize board claims and token-checked removal, or hold a directory guard.

hold waits for the guard. try-hold fails immediately if busy. Both release the
guard when stdin closes or supplies a byte.
"""

import contextlib
import errno
import os
from pathlib import Path
import shutil
import sys
import time

if os.name == "nt":
    import msvcrt
else:
    import fcntl


@contextlib.contextmanager
def guard(directory, *, wait=True):
    # The guard inode must persist across all claim generations.
    with Path(f"{directory}.guard").open("a+b") as stream:
        stream.seek(0)
        if os.name == "nt":
            while True:
                try:
                    msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
                    break
                except OSError as error:
                    if error.errno not in (errno.EACCES, errno.EAGAIN):
                        raise
                    if not wait:
                        raise BlockingIOError("lock is in use") from error
                    time.sleep(0.05)
        else:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | (0 if wait else fcntl.LOCK_NB))
        try:
            yield
        finally:
            stream.seek(0)
            if os.name == "nt":
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def read_token(directory):
    try:
        for line in (directory / "info").read_text(encoding="utf-8").splitlines():
            if line.startswith("token="):
                return line[6:]
    except (OSError, ValueError):
        pass
    return ""


def update_claim(directory, operation, value):
    directory = Path(directory)
    if not directory.parent.is_dir():
        raise OSError(errno.ENOENT, f"lock root {directory.parent} does not exist")
    try:
        with guard(directory):
            if operation == "claim":
                directory.mkdir()
                try:
                    (directory / "info").write_text(value, encoding="utf-8")
                except (OSError, ValueError):
                    shutil.rmtree(directory)
                    raise
            elif operation == "break":
                if not value or not directory.is_dir() or read_token(directory) != value:
                    return False
                shutil.rmtree(directory)
            elif operation == "break-empty":
                if (not directory.is_dir() or read_token(directory)
                        or directory.stat().st_mtime >= float(value)):
                    return False
                shutil.rmtree(directory)
            else:
                raise ValueError(operation)
    except OSError as error:
        if error.errno == errno.EEXIST and operation == "claim":
            return False
        if error.errno == errno.ENOENT and operation != "claim":
            return False
        raise
    return True


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] in ("hold", "try-hold"):
        try:
            with guard(sys.argv[2], wait=sys.argv[1] == "hold"):
                sys.stdout.buffer.write(b"locked\n")
                sys.stdout.buffer.flush()
                sys.stdin.buffer.read(1)
        except BlockingIOError:
            sys.exit(1)
        sys.exit(0)
    if (len(sys.argv) < 3 or sys.argv[1] not in ("claim", "break", "break-empty")
            or len(sys.argv) != (3 if sys.argv[1] == "claim" else 4)):
        print("usage: device_lock_guard.py claim <directory> | break <directory> <token> | "
              "break-empty <directory> <cutoff> | hold <directory> | try-hold <directory>",
              file=sys.stderr)
        sys.exit(2)
    operation, directory = sys.argv[1:3]
    try:
        value = (sys.stdin.buffer.read().decode("utf-8", errors="replace")
                 if operation == "claim" else sys.argv[3])
        result = update_claim(directory, operation, value)
    except Exception as error:
        print(f"device: lock guard failed: {error}", file=sys.stderr)
        sys.exit(2)
    sys.exit(0 if result else 1)
