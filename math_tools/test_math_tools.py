import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import library
import release

CLI = [sys.executable, "-B", str(library.HERE / "tool.py")]


def call(*args, source=None):
    return subprocess.run(CLI + list(args), input=source, text=True, capture_output=True)


class CertificateTests(unittest.TestCase):
    def test_importing_a_workspace_module_checks_its_current_source(self):
        with TemporaryDirectory() as temp:
            module = Path(temp) / "LocalWitness.lean"
            module.write_text("import YMTools\nnamespace LocalWitness\ndef cap : Rat := 3/5\nend LocalWitness\n")
            proof = "import YMTools\nimport LocalWitness\nexample : LocalWitness.cap = 3/5 := by decide +kernel\n"
            good = call("explore", "--with-module", str(module), "-", source=proof)
            self.assertEqual(good.returncode, 0, good.stdout + good.stderr)
            module.write_text(module.read_text().replace("3/5", "2/5"))
            bad = call("explore", "--with-module", str(module), "-", source=proof)
            self.assertNotEqual(bad.returncode, 0)
            self.assertFalse(module.with_suffix(".olean").exists())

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
    def test_sparse_stage_numbers_keep_cited_tools_separate_from_reviewed_cards(self):
        rows = [{"id": "七", "scope": "模型", "paths": ["a.md"]},
                {"id": "一百五十六", "scope": "总体", "paths": ["b.md"]}]
        notes = {"a.md": {"cards": ["sample"], "related": [], "code": []},
                 "b.md": {"cards": [], "related": ["sample"], "code": []}}
        catalog = {"cards": {"sample": {"code": [], "open": "真实热核"}},
                   "routes": {"test": {"check": "sample", "need": "物理厚度"}}}
        latest = library.stage_tools(catalog, notes, rows)
        self.assertEqual(latest, library.stage_tools(catalog, notes, rows, "156"))
        self.assertEqual(latest["cards"], {})
        self.assertEqual(latest["cited_cards"], ["sample"])
        self.assertEqual(latest["awaiting_card"], ["b.md"])
        self.assertEqual(latest["routes"]["test"]["basis"], "由稿件引用找到的候选")
        self.assertEqual(library.stage_tools(catalog, notes, rows, "七")["routes"]["test"]["basis"],
                         "本阶段工具卡")
        with self.assertRaisesRegex(ValueError, "没有登记"):
            library.stage_tools(catalog, notes, rows, "2")
        catalog["routes"]["test"]["stage_groups"] = [[120, 140, "换圆代价"]]
        sparse = library.stage_tools(catalog, notes, rows, "一百三十")
        self.assertFalse(sparse["in_stage_table"])
        self.assertEqual(sparse["cards"], {})
        self.assertEqual(sparse["routes"]["test"]["basis"], "按主索引摘要编排")
        self.assertEqual(library.stage_tools(catalog, notes, rows, "156")["routes"], {})
        notes["a.md"]["stages"] = ["一百三十"]
        notes["b.md"]["local"] = {"a.md": "上一步"}
        late = library.stage_tools(catalog, notes, rows, "156")
        self.assertEqual(late["routes"]["test"]["basis"], "由稿件引用找到的候选")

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


class ReleaseTests(unittest.TestCase):
    def test_new_card_and_dependent_route_stay_local(self):
        catalog = {
            "cards": {"known": {"refs": ["paper"]}, "candidate": {"refs": ["preprint"]}},
            "routes": {"usable": {"cards": ["known"]}, "next": {"cards": ["known", "candidate"]}},
            "sources": {"paper": [], "preprint": []},
        }
        pending = release.select_public_methods(catalog, {"methods/known.md"})
        self.assertEqual(pending, ["methods/candidate.md"])
        self.assertEqual(list(catalog["cards"]), ["known"])
        self.assertEqual(list(catalog["routes"]), ["usable"])
        self.assertEqual(list(catalog["sources"]), ["paper"])

    def test_update_checks_files_removed_from_intermediate_history(self):
        with TemporaryDirectory() as temp:
            repo = Path(temp)
            command = release.command

            def here(args, **kw):
                return command(args, cwd=repo, **kw)

            def commit():
                here(["git", "add", "-A"])
                here(["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                      "commit", "-qm", "fixture"])
                return here(["git", "rev-parse", "HEAD"]).stdout.strip()

            with patch.object(release, "command", side_effect=here):
                here(["git", "init", "-q"])
                (repo / "method.md").write_text("initial")
                base = commit()
                allowed = release.tree_paths(base)
                (repo / "method.md").write_text("verified update")
                good = commit()
                release.check_update_history(base, base, good, allowed)
                candidate = repo / "new-method.md"
                candidate.write_text("local candidate")
                commit()
                candidate.unlink()
                head = commit()
                self.assertEqual(release.tree_paths(head), allowed)
                with self.assertRaisesRegex(RuntimeError, "new-method.md"):
                    release.check_update_history(base, good, head, allowed)
                with self.assertRaisesRegex(RuntimeError, "分叉"):
                    release.check_update_history(base, good, base, allowed)

    def test_unconfigured_monitor_and_local_only_mode_keep_remote_idle(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            target, receipt, catalog = (root / n for n in ("target", "receipt", "catalog"))
            target.write_text('{"name":"example","owner":"test"}')
            catalog.write_text('{"cards":{},"routes":{},"sources":{}}')
            with patch.multiple(release, STATE=root, TARGET=target, RECEIPT=receipt, CATALOG=catalog), \
                    patch.object(release, "payload", return_value=({}, "hash")), \
                    patch.object(release, "local_commit", return_value="head"), \
                    patch.object(release, "publish") as publish:
                self.assertNotIn("error", release.sync(force=True, automatic=True))
                target.write_text('{"name":"example","owner":"test","updates_from":"base"}')
                with patch.object(release, "tree_paths", return_value={"README.md"}):
                    self.assertNotIn("error", release.sync(force=True, local_only=True))
                publish.assert_not_called()


if __name__ == "__main__":
    unittest.main()
