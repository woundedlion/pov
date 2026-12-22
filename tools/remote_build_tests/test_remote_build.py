"""Validate the remote controller and its engine archive path checks."""

from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import require_tool

CONTROLLER = Path(__file__).resolve().parents[1] / "remote_build.ps1"

HARNESS = """
param([string] $Controller, [string] $Bundle)
$ErrorActionPreference = 'Stop'
$parseErrors = $null
$ast = [System.Management.Automation.Language.Parser]::ParseFile(
    $Controller, [ref] $null, [ref] $parseErrors)
if ($parseErrors) { throw ($parseErrors -join [Environment]::NewLine) }
if (!$Bundle) { exit 0 }

foreach ($name in @('New-Directory', 'Expand-Engine')) {
    $definition = $ast.Find({
        param($node)
        $node -is [System.Management.Automation.Language.FunctionDefinitionAst] -and $node.Name -eq $name
    }, $false)
    if (!$definition) { throw "Function $name is missing" }
    . ([scriptblock]::Create($definition.Extent.Text))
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

    def test_extracts_valid_engine_bundle(self):
        path = self.make_bundle("valid", "engine/", "engine/module.wasm")
        result = self.run_harness(path)
        self.assertEqual(result.returncode, 0, result.stderr)
        bundle = Path(result.stdout.strip())
        self.assertEqual(bundle.parent, path)
        self.assertEqual((bundle / "engine/module.wasm").read_bytes(), b"engine content")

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
                result = self.run_harness(self.make_bundle(name, *entries))
                self.assertNotEqual(result.returncode, 0)
                self.assertRegex(result.stderr, r"Unsafe (?:or duplicate )?ZIP path")
