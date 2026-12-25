"""Exercise the optional engine-completion notification without network access."""

import json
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

    def run_notification(self, token="", sha="a" * 40, run_id="1234", status=0):
        source = (ROOT / ".github/workflows/notify-daydream.yml").read_text(encoding="utf-8")
        body = textwrap.dedent(source.split("        run: |\n", 1)[1])
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "bin").mkdir()
            (root / "notify.sh").write_text(body, encoding="utf-8", newline="\n")
            (root / "bin/gh").write_text(
                '#!/usr/bin/env bash\nprintf "%s\\n" "$@" > args.txt\n'
                'if [ "$#" -eq 6 ] && [ "$5" = --input ]; then\n'
                '  cat "$6" > supplied-payload.json\nfi\n'
                f"exit {status}\n", encoding="utf-8", newline="\n")
            (root / "bin/gh").chmod(0o755)
            env = dict(os.environ, GH_TOKEN=token, ENGINE_SHA=sha,
                       ENGINE_RUN_ID=run_id, RUNNER_TEMP=str(root))
            result = subprocess.run(
                [self.bash, "-c", 'export PATH="$PWD/bin:$PATH"; bash -e notify.sh'],
                cwd=root, env=env, capture_output=True, text=True, timeout=15)
            args = (root / "args.txt").read_text().splitlines() if (root / "args.txt").exists() else []
            payload = root / "supplied-payload.json"
            expected_input = f"{root}/daydream-dispatch.json"
            return result, args, json.loads(payload.read_text()) if payload.exists() else None, expected_input

    def test_success_dispatches_the_exact_completed_run(self):
        result, args, payload, expected_input = self.run_notification(token="fixture-token")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(args, ["api", "--method", "POST", "repos/woundedlion/daydream/dispatches",
                                "--input", expected_input])
        self.assertEqual(payload, {"event_type": "holosphere-engine-ready", "client_payload": {
            "engine_sha": "a" * 40, "engine_run_id": 1234}})

    def test_missing_token_and_failed_dispatch_are_errors(self):
        for token, status, diagnostic in (
            ("", 0, "DAYDREAM_DISPATCH_TOKEN is missing"),
            ("fixture-token", 1, "Daydream dispatch failed"),
        ):
            with self.subTest(token=token, status=status):
                result, args, _, _ = self.run_notification(token=token, status=status)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(bool(args), bool(token))
                self.assertIn(diagnostic, result.stdout)

    def test_invalid_run_identity_never_reaches_the_api(self):
        for sha, run_id in [("a" * 40 + "-dirty", "1234"), ("a" * 40, "not-a-run")]:
            with self.subTest(sha=sha, run_id=run_id):
                result, args, payload, _ = self.run_notification(token="fixture-token", sha=sha, run_id=run_id)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(args, [])
                self.assertIsNone(payload)


if __name__ == "__main__":
    unittest.main()
