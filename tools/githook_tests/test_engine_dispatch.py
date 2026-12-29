"""Exercise the optional engine-completion notification without network access."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import textwrap
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import require_tool

ROOT = Path(__file__).resolve().parents[2]


class EngineDispatchTests(unittest.TestCase):
    def setUp(self):
        self.bash = require_tool(self, "bash")

    def run_notification(self, token="", status=0):
        source = (ROOT / ".github/workflows/notify-daydream.yml").read_text(encoding="utf-8")
        body = textwrap.dedent(source.split("        run: |\n", 1)[1])
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "bin").mkdir()
            (root / "notify.sh").write_text(body, encoding="utf-8", newline="\n")
            (root / "bin/gh").write_text(
                '#!/usr/bin/env bash\nprintf "%s\\n" "$@" > args.txt\n'
                f"exit {status}\n", encoding="utf-8", newline="\n")
            (root / "bin/gh").chmod(0o755)
            env = dict(os.environ, GH_TOKEN=token)
            result = subprocess.run(
                [self.bash, "-c", 'export PATH="$PWD/bin:$PATH"; bash -e notify.sh'],
                cwd=root, env=env, capture_output=True, text=True, timeout=15)
            args = (root / "args.txt").read_text().splitlines() if (root / "args.txt").exists() else []
            return result, args

    def test_success_requests_reconciliation(self):
        result, args = self.run_notification(token="fixture-token")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(args, ["api", "--method", "POST", "repos/woundedlion/daydream/dispatches",
                                "-f", "event_type=holosphere-engine-ready"])

    def test_missing_token_and_failed_dispatch_are_errors(self):
        for token, status, diagnostic in (
            ("", 0, "DAYDREAM_DISPATCH_TOKEN is missing"),
            ("fixture-token", 1, "Daydream dispatch failed"),
        ):
            with self.subTest(token=token, status=status):
                result, args = self.run_notification(token=token, status=status)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(bool(args), bool(token))
                self.assertIn(diagnostic, result.stdout)


if __name__ == "__main__":
    unittest.main()
