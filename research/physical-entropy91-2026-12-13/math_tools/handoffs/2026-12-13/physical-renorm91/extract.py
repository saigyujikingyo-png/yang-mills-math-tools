#!/usr/bin/env python3
"""Print a narrow, uncompiled Lean patch for the one-step theorem if requested.

The original snapshot and the current directory are both read-only to this
script. Restrict any later experiments with the patch to a separate checkout
and the Roost/Foundry target. No patch is needed for numerical checks.
"""
from __future__ import annotations
from argparse import ArgumentParser
from contextlib import redirect_stdout
from difflib import unified_diff
from hashlib import sha256
from pathlib import Path
import re
import sys

from audit import TREE, R, ROOTS, check_snapshot, check_dependency_closure, need


def rewritten_files(root, selected):
    source = root / "YM"
    decl = source / "Org/Input.lean"
    original = decl.read_text(encoding="utf-8")
    # Duplicate the telescope of Alloy without its standalone price premise.
    # The original Alloy and all statements in Org/Input stay intact.
    structure = "\n".join(original.splitlines()[46:54]) + "\n"
    need(structure.startswith("structure Alloy "), "structure location")
    need(structure.endswith("  B : Directed G asks M.O M.K post\n"), "directed field")
    extra = structure.replace("structure Alloy ", "structure OneStepAlloy ")
    extra = extra.replace("  prices : Priced delay\n", "")
    need("prices" not in extra and "Priced" not in extra, "price deletion")
    need(structure in original and "OneStepAlloy" not in original, "original telescope")
    yield decl, original, original.replace(structure, structure + "\n" + extra), 0
    # Keep all theorem names, binders, notation and proofs, changing only
    # type annotations on Alloy binders in the local production subtree.
    pattern = re.compile(r"(\b\w+\s*:\s*)Alloy\b")
    for name in selected:
        file = source / (name + ".lean")
        body = file.read_text(encoding="utf-8")
        need("OneStepAlloy" not in body, name)
        replaced, count = pattern.subn(r"\g<1>OneStepAlloy", body)
        need(count and replaced.replace("OneStepAlloy", "Alloy") == body, name)
        need(not any(re.search(r"\bAlloy\b", row)
                     for row in replaced.splitlines()
                     if not row.startswith("# ")), f"remaining reference in {name}")
        yield file, body, replaced, count


def module_graph(root, selected):
    files = {}
    todo = [ROOTS[0]]
    pattern = re.compile(r"^\s*(?:public\s+)?import\s+YM\.([\w.]+)", re.M)
    while todo:
        name = todo.pop()
        if name not in files:
            text = (root / "YM" / (name + ".lean")).read_text(encoding="utf-8")
            requires = {x.replace(".", "/") for x in pattern.findall(text)}
            files[name] = requires
            todo += list(requires)
    touched = set(selected)
    while True:
        added = {n for n in files if files[n] & touched} - touched
        if not added:
            break
        touched |= added
    need(all(n.startswith(R + "/") for n in touched), "downstream import outside Repeat")
    need(len(touched) == 140 and ROOTS[0] in touched, "dependent module set")
    return touched


def run():
    args = ArgumentParser(description=__doc__)
    args.add_argument("root", nargs="?", type=Path,
                      default=Path("/tmp/ym-column-october-audit") / TREE)
    args.add_argument("--diff", action="store_true", help="write the proposed diff to stdout")
    args = args.parse_args()
    root = args.root.resolve()
    with redirect_stdout(sys.stderr if args.diff else sys.stdout):
        check_snapshot(root)
        selected = check_dependency_closure(root)
        touched = module_graph(root, selected)
        diff = []
        annotations = 0
        for file, body, after, count in rewritten_files(root, selected):
            annotations += count
            path = str(file.relative_to(root))
            diff += list(unified_diff(body.splitlines(keepends=True),
                                      after.splitlines(keepends=True),
                                      fromfile="a/" + path, tofile="b/" + path, n=2))
        patch = "".join(diff)
        print(f"one new structure, {annotations} binder edits in {len(selected)} Repeat modules")
        print(f"within Foundry, {len(touched)} modules at or downstream of these binders")
        print("candidate diff sha256", sha256(patch.encode("utf-8")).hexdigest())
        print("PASS  Source transformation only. Patch neither applied nor typechecked.")
    if args.diff:
        sys.stdout.buffer.write(patch.encode("utf-8"))


if __name__ == "__main__":
    run()
