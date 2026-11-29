import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import library

CLI = [sys.executable, "-B", str(library.HERE / "tool.py")]


def call(*args, source=None):
    return subprocess.run(CLI + list(args), input=source, text=True, capture_output=True)


class CertificateTests(unittest.TestCase):
    def test_kernel_accepts_all_budget_modes_and_clipped_endpoint(self):
        for args, expected in [
            (["--blocks", "10", "--per-block", "1/2240", "--k", "3"], "2/343"),
            (["--delta", "1/10", "--cut-error", "1/100", "--k", "4"], "81/117128"),
            (["--delta", "2/5", "--k", "1"], "1"),
            (["--delta", "0", "--k", "1"], "0"),
        ]:
            with self.subTest(args=args):
                number = call("bound", *args)
                self.assertEqual(number.returncode, 0, number.stderr)
                self.assertEqual(json.loads(number.stdout)["long_deficit_bound"], expected)
                emitted = call("bound", *args, "--emit-lean")
                self.assertEqual(emitted.returncode, 0, emitted.stderr)
                checked = call("explore", "-", source=emitted.stdout)
                self.assertEqual(checked.returncode, 0, checked.stdout + checked.stderr)

    def test_threshold_and_incompatible_measure(self):
        result = call("bound", "--delta", "1/2", "--k", "2")
        self.assertFalse(json.loads(result.stdout)["contraction"])
        result = call("bound", "--blocks", "1", "--per-block", "1/100",
                      "--cut-error", "1/100", "--k", "2")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("原正路径律", result.stderr)


class InventoryTests(unittest.TestCase):
    def test_new_draft_gets_cross_references_without_changing_curated_revision(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            here = root / "math_tools"
            here.mkdir()
            (root / "README.md").write_text("| 一百零五 | [甲](a.md) | 有限谱 |")
            note = root / "a.md"
            note.write_text("# 甲\n")
            (here / "catalog.json").write_text(json.dumps({
                "sources": {}, "cards": {"a": {"notes": ["a.md"], "code": []}}}))
            old = library.digest(note.read_bytes())
            (here / "revisions.json").write_text(json.dumps({"a.md": old}))
            with patch.multiple(library, ROOT=root, HERE=here, CATALOG=here / "catalog.json"):
                cards, notes, stages = library.inventory()
                self.assertEqual(cards["cards"]["a"]["changed"], [])
                self.assertEqual(stages[-1]["id"], "一百零五")
                (root / "new.md").write_text("# 乙\n\n来自[甲](a.md#新节)。")
                note.write_text("# 甲\n\n## 新节\n")
                cards, notes, _ = library.inventory()
                self.assertEqual(cards["cards"]["a"]["changed"], ["a.md"])
                self.assertEqual(notes["new.md"]["related"], ["a"])
                self.assertIn("new.md", notes["a.md"]["cited_by"])
                self.assertEqual(json.loads((here / "revisions.json").read_text())["a.md"], old)


if __name__ == "__main__":
    unittest.main()
