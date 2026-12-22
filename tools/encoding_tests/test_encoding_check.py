"""Regression tests for the tracked-text encoding gate."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


TOOL = Path(__file__).resolve().parents[1] / "encoding_check.py"
sys.path.insert(0, str(TOOL.parent))
from git_test_env import git_run, isolated_env  # noqa: E402

import encoding_check  # noqa: E402


def run_gate(root):
    return subprocess.run([sys.executable, str(TOOL), "--root", str(root)],
                          capture_output=True, env=isolated_env())


class EncodingCheckTests(unittest.TestCase):
    def test_reversible_runs_are_rejected(self):
        for text in ("\u2014", "\u2192", "\u00b1", "\u00b0", "\u00d7"):
            with self.subTest(text=text):
                corrupt = text.encode("utf-8").decode("cp1252")
                self.assertEqual(encoding_check.mojibake_lines("clean\n" + corrupt), [2])

    def test_undefined_cp1252_bytes_and_mixed_unicode_are_rejected(self):
        for raw in (b"\xe2\x86\x90", b"\xe2\x80\x9d", b"\xcf\x81"):
            corrupt = "".join(chr(value) if value in {0x81, 0x8D, 0x8F, 0x90, 0x9D}
                              else bytes([value]).decode("cp1252") for value in raw)
            self.assertEqual(encoding_check.mojibake_lines(corrupt), [1])
            self.assertEqual(encoding_check.mojibake_lines(corrupt + "\u2192"), [1])
        for text, suffix in (("\u00b0", "\u2014"), ("\u2014", "\u201d"),
                             ("\u00e9", "\u00b0"), ("\u2014", "\u00b0")):
            with self.subTest(text=text, suffix=suffix):
                corrupt = text.encode("utf-8").decode("cp1252") + suffix
                self.assertEqual(encoding_check.mojibake_lines(corrupt), [1])

    def test_correct_unicode_is_accepted(self):
        self.assertEqual(encoding_check.mojibake_lines("ASCII \u2014 \u2192 \u00b1 \u00b0 \u00d7 caf\u00e9"), [])

    def test_gate_refuses_an_empty_index(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, "init", "-q")
            result = run_gate(root)
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertIn(b"tooling error: no tracked files", result.stderr)

    def test_gate_skips_unstaged_deletions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, "init", "-q")
            path = root / "deleted.txt"
            path.write_text("clean\n", encoding="utf-8")
            git_run(root, "add", "--", "deleted.txt")
            path.unlink()
            result = run_gate(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stderr, b"")

    def test_gate_rejects_invalid_utf8_text_and_skips_binary_data(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, "init", "-q")
            (root / "tracked.json").write_bytes(b'{"name": "caf\xe9"}\n')
            (root / "binary.bin").write_bytes(b"\0\xff")
            git_run(root, "add", "--", "tracked.json", "binary.bin")
            result = run_gate(root)
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertEqual(result.stderr.splitlines(), [b"tracked.json:1: not valid UTF-8"])
            (root / "tracked.json").write_text('{"name": "caf\u00e9"}\n', encoding="utf-8")
            result = run_gate(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stderr, b"")

    def test_wide_text_and_embedded_nuls_are_rejected_in_both_modes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, "init", "-q")
            names = ["binary.bin"]
            (root / names[0]).write_bytes(b"\xff\xfe\0\0")
            for encoding in ("utf-16-le", "utf-16-be", "utf-32-le", "utf-32-be"):
                names.append(encoding + ".json")
                (root / names[-1]).write_bytes('\ufeff{"key": 1}'.encode(encoding))
            (root / ".githooks").mkdir()
            for name in ("playlist.def", "justfile", ".githooks/pre-commit", "board.kicad_pcb"):
                names.append(name)
                (root / name).write_bytes("text".encode("utf-16"))
            expected = [f"{name}:1: not valid UTF-8".encode() for name in names[1:]]
            for name, data in (("bomless.json", '{"key": 1}'.encode("utf-16-le")),
                               ("embedded.md", b"before\0after")):
                names.append(name)
                (root / name).write_bytes(data)
                expected.append(f"{name}:1: NUL byte in text file".encode())
            git_run(root, "add", "--", *names)
            staged = subprocess.run([sys.executable, str(TOOL), "--root", str(root), "--staged"],
                                    input="\n".join(names).encode(), capture_output=True,
                                    env=isolated_env())
            for result in (run_gate(root), staged):
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertCountEqual(result.stderr.splitlines(), expected)

    def test_gate_reads_only_tracked_text(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, "init", "-q")
            corrupt = "\u2014".encode("utf-8").decode("cp1252")
            (root / "tracked.txt").write_text("\u2014\n", encoding="utf-8")
            (root / "untracked.txt").write_text(corrupt, encoding="utf-8")
            (root / "binary.bin").write_bytes(b"\0" + corrupt.encode("utf-8"))
            git_run(root, "add", "--", "tracked.txt", "binary.bin")
            result = subprocess.run([sys.executable, str(TOOL), "--root", str(root)], capture_output=True,
                                    env=isolated_env())
            self.assertEqual(result.returncode, 0, result.stderr)
            (root / "tracked.txt").write_text("clean\n" + corrupt, encoding="utf-8")
            result = subprocess.run([sys.executable, str(TOOL), "--root", str(root)], capture_output=True,
                                    env=isolated_env())
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn(b"tracked.txt:2:", result.stderr)
            self.assertNotIn(b"untracked.txt", result.stderr)

    def test_staged_mode_reads_the_index_content_of_listed_paths(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, "init", "-q")
            corrupt = "—".encode("utf-8").decode("cp1252")
            listed, unlisted = root / "caf\u00e9.txt", root / "unlisted.txt"
            listed.write_text(corrupt, encoding="utf-8")
            unlisted.write_text(corrupt, encoding="utf-8")
            git_run(root, "add", "--", listed.name, unlisted.name)
            listed.write_text("clean\n", encoding="utf-8")

            def staged(paths):
                return subprocess.run([sys.executable, str(TOOL), "--root", str(root), "--staged"],
                                      input=paths, capture_output=True,
                                      env=dict(isolated_env(), PYTHONIOENCODING="cp1252"))

            changed = git_run(root, "-c", "core.quotePath=false", "diff", "--cached",
                              "--name-only", "--", listed.name, text=False).stdout
            result = staged(changed)
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn(f"{listed.name}:1:", result.stderr.decode("cp1252"))
            self.assertNotIn(b"unlisted.txt", result.stderr)
            git_run(root, "add", "--", listed.name)
            listed.write_text(corrupt, encoding="utf-8")
            self.assertEqual(staged(changed).returncode, 0)
            self.assertEqual(staged(b"").returncode, 0)


if __name__ == "__main__":
    unittest.main()
