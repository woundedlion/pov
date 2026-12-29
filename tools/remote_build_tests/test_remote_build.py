"""Validate the remote controller and its engine archive path checks."""

import hashlib
import json
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
import uuid
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import require_tool

CONTROLLER = Path(__file__).resolve().parents[1] / "remote_build.ps1"

HARNESS = """
param([string] $Controller, [string] $Bundle, [switch] $Status, [switch] $Build, [switch] $Install,
      [string] $HsRoot, [string] $DdRoot, [switch] $Primary,
      [string] $RunId, [string] $WorkerRunId, [switch] $Abandon, [int] $StatusCode = 0,
      [long] $WorkerCode = 0)
$ErrorActionPreference = 'Stop'
$parseErrors = $null
$ast = [System.Management.Automation.Language.Parser]::ParseFile(
    $Controller, [ref] $null, [ref] $parseErrors)
if ($parseErrors) { throw ($parseErrors -join [Environment]::NewLine) }
if (!$Bundle) { exit 0 }

$definitions = foreach ($statement in $ast.EndBlock.Statements) {
    if ($statement -is [System.Management.Automation.Language.FunctionDefinitionAst]) {
        $statement.Extent.Text
    }
}
$functions = Join-Path $Bundle 'functions.ps1'
Set-Content -LiteralPath $functions -Value $definitions -Encoding UTF8
. $functions
if ($HsRoot) {
    $state = $Bundle
    $registry = Join-Path $state 'pairs.json'
    $hs = [pscustomobject]@{root = $HsRoot; gitDir = Join-Path $HsRoot '.git'}
    $common = Join-Path $state 'daydream.git'
    $gitDir = if ($Primary) { $common } else { Join-Path $DdRoot '.git' }
    $dd = [pscustomobject]@{root = $DdRoot; gitDir = $gitDir; common = $common}
    (Get-Pair $hs $dd).slot
    exit 0
}
if ($Install -and !$RunId) {
    $runDirectory = $Bundle
    $pointer = Join-Path $runDirectory 'latest'
    Write-Text $pointer 'fixture'
    function Stage-Engine { return $true }
    function Confirm-Inputs {}
    function Invoke-Logged($Program, $Arguments) {
        if (!(Test-Path -LiteralPath (Join-Path $Arguments[2] 'engine/module.wasm'))) {
            throw 'Missing module'
        }
        return $StatusCode
    }
    Install-Result @{id = 'fixture'; exitCodes = [pscustomobject]@{}} $pointer $null
    exit 0
}
if ($Status -or $Build -or $Install) {
    $Action = if ($Build) { 'build' } elseif ($Install) { 'install' } else { 'status' }
    $HolosphereRoot = $Bundle
    $failureCode = 1
    $state = $Bundle
    function Get-Tree { return @{} }
    function Get-Pair { return @{slot = 'gram-0123456789abcdef0123'; daydream = @{root = $state}} }
    function Invoke-Logged($Program, $Arguments) {
        if (($Status -or $Install) -and $Arguments[1] -eq "$worker status $slot") { return $StatusCode }
        throw 'Unexpected external command'
    }
    if ($Build) {
        function Read-CleanCommit { return 'b' * 40 }
        function Send-Commit {}
        function Confirm-Inputs {}
        function Start-Job { return @{State = 'Completed'} }
        function Remove-Job {}
        function Read-JobOutput($Job, $Record) { Record-Code $Record 'ssh' $StatusCode }
        function Read-Result {
            if ($WorkerCode) { return @{stage = 'failed'; exit_code = $WorkerCode} }
            return @{stage = 'passed'; exit_code = 0; artifact = 'engine.zip'; sha256 = 'a' * 64}
        }
    }
    function Get-SftpFile($Record, $Path, [switch] $Quiet) {
        $source = Join-Path $state $Path
        if (!(Test-Path -LiteralPath $source)) { return $false }
        if ($Path -eq 'engine.zip') {
            Copy-Item (Join-Path $runDirectory 'request.json') (Join-Path $state 'staging.json') -Force
        }
        Copy-Item $source (Join-Path $runDirectory "$Path.part") -Force
        return $true
    }
    $main = $ast.EndBlock.Statements | Where-Object {
        $_ -is [System.Management.Automation.Language.IfStatementAst] -or
        $_ -is [System.Management.Automation.Language.TryStatementAst]
    }
    . ([scriptblock]::Create($main.Extent.Text -join [Environment]::NewLine))
    exit 0
}
Expand-Engine $Bundle
"""


class RemoteBuildTests(unittest.TestCase):
    def setUp(self):
        self.powershell = require_tool(self, "powershell" if shutil.which("powershell") else "pwsh")
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.harness = self.root / "check.ps1"
        self.harness.write_text(HARNESS, encoding="utf-8")

    def run_harness(self, *args):
        return subprocess.run(
            [self.powershell, "-NoLogo", "-NoProfile", "-ExecutionPolicy", "Bypass",
             "-File", str(self.harness), str(CONTROLLER), *map(str, args)],
            capture_output=True, text=True, encoding="utf-8", timeout=30)

    def make_bundle(self, name, *entries):
        path = self.root / name
        path.mkdir()
        with zipfile.ZipFile(path / "engine.zip", mode="w") as archive:
            for entry in entries:
                archive.writestr(entry, b"engine content")
        return path

    def test_controller_parses(self):
        result = self.run_harness()
        self.assertEqual(result.returncode, 0, result.stderr)

    def pair(self, hs, dd, *args, error=None):
        for directory in (hs, dd):
            (self.root / directory).mkdir(exist_ok=True)
        result = self.run_harness(self.root, "-HsRoot", self.root / hs, "-DdRoot", self.root / dd, *args)
        if error:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
        else:
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertRegex(result.stdout.strip(), r"^gram-[a-f0-9]{20}$")
        return result.stdout.strip()

    def test_pair_requires_a_dedicated_destination_and_preserves_the_slot(self):
        self.pair("hs", "dd", "-Primary", error="primary checkout")
        slot = self.pair("hs", "dd")
        self.assertEqual(self.pair("hs", "dd"), slot)
        self.pair("other", "dd", error="already paired")
        self.pair("hs", "other-dd", error="different Daydream destination")

    def test_pair_releases_missing_worktrees(self):
        slot = self.pair("hs", "dd")
        (self.root / "dd").rmdir()
        self.assertEqual(self.pair("hs", "new-dd"), slot)
        (self.root / "hs").rmdir()
        self.assertNotEqual(self.pair("new-hs", "new-dd"), slot)

    def latest_request(self):
        slot = self.root / "slots" / "gram-0123456789abcdef0123"
        run_id = (slot / "latest").read_text(encoding="utf-8")
        return json.loads((slot / run_id / "request.json").read_text(encoding="utf-8"))

    def test_build_fails_when_worker_zip_is_unavailable(self):
        result = self.run_harness(self.root, "-Build")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("Worker ZIP is unavailable", result.stderr)
        record = self.latest_request()
        self.assertEqual(record["state"], "failed")
        self.assertIn(f"Worker ZIP is unavailable for {record['id']}", record["error"])

    def test_build_keeps_worker_crash_code_when_ssh_reports_signed_or_truncated_exit(self):
        for ssh_code in (-1073741819, 5):
            with self.subTest(ssh_code=ssh_code):
                result = self.run_harness(self.root, "-Build", "-WorkerCode", 3221225477, "-StatusCode", ssh_code)
                self.assertNotEqual(result.returncode, 0, result.stderr)
                self.assertIn("BABUINO failed (exit 3221225477)", result.stderr)
                record = self.latest_request()
                self.assertEqual(record["state"], "remote-failed")
                self.assertEqual(record["exitCodes"], {"ssh": ssh_code, "remote": 3221225477})

    def test_build_leaves_mismatched_regular_exit_unknown(self):
        result = self.run_harness(self.root, "-Build", "-WorkerCode", 2, "-StatusCode", 1)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("inconsistent final worker result", result.stderr)
        self.assertEqual(self.latest_request()["state"], "remote-unknown")

    def make_interrupted_build(self, stage, exit_code, *, request_job="build", state="remote-unknown", **fields):
        slot = "gram-0123456789abcdef0123"
        run_id = uuid.uuid4().hex
        directory = self.root / "slots" / slot / run_id
        directory.mkdir(parents=True)
        (directory.parent / "latest").write_text(run_id, encoding="utf-8")
        request = directory / "request.json"
        request.write_text(json.dumps({
            "slot": slot, "id": run_id, "workerRunId": run_id, "job": request_job,
            "state": state, "remoteStartedAt": "2026-12-01T00:00:00Z",
            "exitCodes": {}, "finishedAt": None, "packageStagedAt": None,
            "hs": "b" * 40, "dd": "c" * 40,
        }), encoding="utf-8")
        (self.root / "result.json").write_text(json.dumps({
            "slot": slot, "run": run_id, "job": request_job, "stage": stage, "exit_code": exit_code,
            "engine": "b" * 40, "frontend": "c" * 40, **fields,
        }), encoding="utf-8")
        return request

    def test_install_rejects_worker_id_without_changing_the_request(self):
        request = self.make_interrupted_build("passed", 0, request_job="install", state="remote-completed")
        original = request.read_bytes()
        result = self.run_harness(self.root, "-Install", "-RunId", request.parent.name,
                                  "-WorkerRunId", uuid.uuid4().hex)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(request.read_bytes(), original)
        self.assertIn("-WorkerRunId requires status -RunId", result.stderr)

    def test_status_requires_matching_worker_result(self):
        for overrides in (
            {}, {"run": "d" * 32}, {"slot": "gram-fedcba9876543210fedc"}, {"job": "test"},
            {"engine": "d" * 40}, {"frontend": "e" * 40},
        ):
            with self.subTest(overrides=overrides):
                request = self.make_interrupted_build("passed", 0, **overrides)
                result = self.run_harness(self.root, "-Status")
                self.assertEqual(result.returncode, 1 if overrides else 0, result.stderr)
                record = json.loads(request.read_text(encoding="utf-8"))
                self.assertEqual(record["state"], "remote-unknown" if overrides else "passed")

    def test_status_reconciles_unsigned_worker_crash(self):
        request = self.make_interrupted_build("failed", 3221225477)
        result = self.run_harness(self.root, "-Status", "-RunId", request.parent.name)
        self.assertNotEqual(result.returncode, 0, result.stderr)
        record = json.loads(request.read_text(encoding="utf-8"))
        self.assertEqual(record["state"], "remote-failed")
        self.assertEqual(record["exitCodes"]["remote"], 3221225477)

    def test_abandon_intermediate_result_requires_explicit_request_and_worker_status(self):
        request = self.make_interrupted_build("running", None)
        status = (self.root, "-Status", "-RunId", request.parent.name)
        for args in ((), ("-Abandon", "-StatusCode", "1")):
            result = self.run_harness(*status, *args)
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn("pending or unknown", result.stderr)
            self.assertEqual(json.loads(request.read_text(encoding="utf-8"))["state"], "remote-unknown")

        result = self.run_harness(*status, "-Abandon")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(request.read_text(encoding="utf-8"))["state"], "abandoned")

    def test_install_keeps_abandoned_state_while_worker_is_running(self):
        request = self.make_interrupted_build("running", None, request_job="install", state="abandoned")
        result = self.run_harness(self.root, "-Install", "-RunId", request.parent.name)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("pending or unknown", result.stderr)
        self.assertEqual(self.latest_request()["state"], "abandoned")

    def test_status_retries_failed_zip_verification_before_passing_build(self):
        archive = self.root / "engine.zip"
        good = b"verified bundle"
        request = self.make_interrupted_build(
            "passed", 0, artifact=archive.name, sha256=hashlib.sha256(good).hexdigest())
        directory = request.parent

        archive.write_bytes(b"incomplete")
        for _ in range(2):
            result = self.run_harness(self.root, "-Status")
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn("Worker ZIP SHA-256 mismatch", result.stderr)
            record = json.loads(request.read_text(encoding="utf-8"))
            self.assertEqual(record["state"], "failed")
            self.assertIn("Worker ZIP SHA-256 mismatch", record["error"])
            self.assertFalse((directory / archive.name).exists())

        archive.unlink()
        result = self.run_harness(self.root, "-Status")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("Worker ZIP is unavailable", result.stderr)
        self.assertEqual(json.loads(request.read_text(encoding="utf-8"))["state"], "failed")

        archive.write_bytes(good)
        result = self.run_harness(self.root, "-Status")
        self.assertEqual(result.returncode, 0, result.stderr)
        staging = json.loads((self.root / "staging.json").read_text(encoding="utf-8"))
        self.assertEqual(staging["state"], "remote-completed")
        record = json.loads(request.read_text(encoding="utf-8"))
        self.assertEqual(record["state"], "passed")
        self.assertNotIn("error", record)
        self.assertEqual((directory / archive.name).read_bytes(), good)

    def test_status_retries_zip_without_overwriting_local_outcome(self):
        archive = self.root / "engine.zip"
        good = b"verified bundle"
        for job, state, error in (("install", "remote-unknown", None), ("check", "failed", "local checks failed")):
            with self.subTest(job=job):
                request = self.make_interrupted_build(
                    "passed", 0, request_job=job, state=state,
                    artifact=archive.name, sha256=hashlib.sha256(good).hexdigest())
                if error:
                    record = self.latest_request()
                    record["error"] = error
                    request.write_text(json.dumps(record), encoding="utf-8")

                for payload in (b"incomplete", good):
                    archive.write_bytes(payload)
                    result = self.run_harness(self.root, "-Status")
                    self.assertEqual(result.returncode, 1, result.stderr)
                    record = self.latest_request()
                    self.assertEqual(record["state"], "failed" if error else "remote-completed")
                    if error:
                        self.assertEqual(record["error"], error)
                    else:
                        self.assertNotIn("error", record)
                    staged = request.parent / archive.name
                    if payload == good:
                        self.assertEqual(staged.read_bytes(), good)
                    else:
                        self.assertIn("Worker ZIP SHA-256 mismatch", result.stderr)
                        self.assertFalse(staged.exists())

    def test_extracts_valid_engine_bundle(self):
        path = self.make_bundle("valid", "engine/", "engine/module.wasm")
        result = self.run_harness(path)
        self.assertEqual(result.returncode, 0, result.stderr)
        bundle = Path(result.stdout.strip())
        self.assertEqual(bundle.parent, path)
        self.assertEqual((bundle / "engine/module.wasm").read_bytes(), b"engine content")

    def test_install_discards_extraction_and_keeps_archive(self):
        path = self.make_bundle("install", "engine/module.wasm")
        for code in (0, 1):
            with self.subTest(code=code):
                result = self.run_harness(path, "-Install", "-StatusCode", code)
                self.assertEqual(result.returncode, code, result.stderr)
                if code:
                    self.assertIn("Engine install or installed-module smoke failed", result.stderr)
                self.assertEqual(list(path.glob("bundle-*")), [])
                self.assertTrue((path / "engine.zip").is_file())

    def test_refuses_unsafe_or_duplicate_paths(self):
        backslash = zipfile.ZipInfo("module.wasm")
        backslash.filename = "engine\\module.wasm"
        symlink = zipfile.ZipInfo("link")
        symlink.create_system = 3
        symlink.external_attr = (stat.S_IFLNK | 0o777) << 16
        for name, entries in (
            ("parent-segment", ("../x",)),
            ("backslash", (backslash,)),
            ("case-duplicate", ("engine/module.wasm", "engine/Module.wasm")),
            ("symlink", (symlink,)),
        ):
            with self.subTest(name=name):
                path = self.make_bundle(name, *entries)
                result = self.run_harness(path)
                self.assertNotEqual(result.returncode, 0)
                self.assertRegex(result.stderr, r"Unsafe (?:or duplicate )?ZIP path")
                self.assertEqual(list(path.glob("bundle-*")), [])


if __name__ == "__main__":
    unittest.main()
