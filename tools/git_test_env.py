"""Isolated environments for Git fixture repositories."""

import os
import shutil
import subprocess
import sys
from functools import cache
from pathlib import Path


@cache
def _local_git_vars() -> frozenset[str]:
    """Return Git's repository-local environment variable names."""
    return frozenset(subprocess.run(["git", "rev-parse", "--local-env-vars"],
                                   check=True, capture_output=True, text=True).stdout.splitlines())


def isolated_env() -> dict[str, str]:
    """Return the process environment with no inherited repository or user git configuration."""
    env = {key: value for key, value in os.environ.items() if key not in _local_git_vars()}
    env.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_SYSTEM=os.devnull,
               GIT_AUTHOR_NAME="fixture", GIT_AUTHOR_EMAIL="fixture@example.invalid",
               GIT_COMMITTER_NAME="fixture", GIT_COMMITTER_EMAIL="fixture@example.invalid",
               HS_PYTHON=sys.executable)
    return env


def git_run(root: Path, *args: str, env: dict[str, str] | None = None,
            check: bool = True, text: bool = True) -> subprocess.CompletedProcess:
    """Run `git -C root args` with captured output, in `env` or an isolated environment."""
    return subprocess.run(["git", "-C", str(root), *args],
                          env=isolated_env() if env is None else env,
                          capture_output=True, text=text, check=check)


def write_gate_stubs(repo: Path) -> None:
    """Write stubs for the whole-tree gates commit_checks.sh runs over a range.

    The docs gate fails on BROKEN in README.md. Each other gate prints its name
    and staged paths, and exits with FAIL_<NAME>.
    """
    tools, tests = repo / "tools", repo / "tests"
    tools.mkdir(exist_ok=True)
    tests.mkdir(exist_ok=True)
    (tools / "docs_check.py").write_text(
        "import pathlib, sys\n"
        "root = pathlib.Path(sys.argv[sys.argv.index('--root') + 1])\n"
        "raise SystemExit('BROKEN' in (root / 'README.md').read_text())\n",
        encoding="utf-8")
    gates = [tools / name for name in ("docs_images.py", "build_pins.py", "license_check.py",
                                       "include_paths.py", "encoding_check.py")]
    for path in gates + [tests / "check_death_pins.py"]:
        path.write_text(
            "import os, sys\n"
            "staged = sys.stdin.read().split() if '--staged' in sys.argv else None\n"
            f"print('GATE {path.name}', staged)\n"
            f"raise SystemExit(int(os.environ.get('FAIL_{path.stem.upper()}', '0')))\n",
            encoding="utf-8")


def write_formatter_stub(path: Path) -> Path:
    """Write a clang-format stub that rejects input holding UNFORMATTED."""
    path.write_text("#!/bin/sh\nif grep -q UNFORMATTED; then\n"
                    "  echo 'format violation' >&2\n  exit 1\nfi\n",
                    encoding="utf-8", newline="\n")
    path.chmod(0o755)
    return path


def require_tool(test_case, name: str) -> str:
    """Locate a tool, failing in CI and skipping locally when unavailable."""
    path = shutil.which(name)
    if path is None:
        if os.environ.get("CI"):
            test_case.fail(f"{name} is required in CI")
        test_case.skipTest(f"{name} is not installed")
    return path
