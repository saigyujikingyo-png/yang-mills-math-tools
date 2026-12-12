"""Offline reproduction of the finite controls, tables and local manifest."""
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Please run without -O")


def read(name):
    return (ROOT / name).read_text(encoding="utf-8")


def rows(name):
    return list(csv.DictReader(read(name).splitlines(), delimiter="\t"))


def same(a, b):
    if isinstance(a, float):
        assert math.isclose(a, b, rel_tol=2e-14, abs_tol=1e-16), (a, b)
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            same(x, y)
    elif isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            same(a[k], b[k])
    else:
        assert a == b


def replay(*cmd):
    return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True,
                          check=True).stdout


def main():
    files = set()
    for line in read("SHA256SUMS").splitlines():
        digest, name = line.split("  ", 1)
        assert name == Path(name).name and name not in files
        files.add(name)
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    for name in sorted(files):
        if name.endswith(".md"):
            for link in re.findall(r"\]\(([^)]*)\)", read(name)):
                if not link.startswith(("https://", "#")):
                    assert link.split("#")[0] in files | {"SHA256SUMS"}, (name, link)
    print(len(files), "matching hashes and local references")
    snap = rows("snapshot.tsv")
    fields = {x["key"]: set(x["fields"].split(",")) for x in snap}
    assert len(snap) == len(fields) == 335
    assert sum(len(f) == 7 for f in fields.values()) == 258
    assert sum({"skeptic", "falsifiers"} <= f for f in fields.values()) == 317
    needed = {key for key, f in fields.items() if f == {"gives", "assumes", "open"}}
    extra = json.loads(read("legacy-extra.json"))
    assert len(needed) == 18 and set(extra) == needed
    for key, x in extra.items():
        assert all(x[v] for v in ("next_step", "skeptic", "falsifiers", "reproduce"))
        assert x["reproduce"][0].split()[-1] == key
    old = json.loads(replay(sys.executable, "-B", "legacy.py"))
    assert set(old) == needed and old == json.loads(read("legacy-results.json"))
    refs, copies, octs = rows("links.tsv"), rows("copies.tsv"), rows("october.tsv")
    assert len({x["new_text"] for x in refs}) == 37
    assert len({x["new_text"] for x in refs if x["prior_target"]}) == 28
    assert len({x["prior_target"] for x in refs if x["prior_target"]}) == 50
    assert sum(int(x["count"]) for x in refs) == 181
    assert len(copies) == 326 and all(re.fullmatch("[0-9a-f]{40}", x["git_blob"])
                                      for x in copies)
    assert len(octs) == 32 and all(x["matches_physical_rg83"] == "true" for x in octs)
    print("335 cards, 18 old checks, 181 links and 32 recorded source comparisons")
    print(replay(sys.executable, "-B", "prefix.py").strip())
    calc = json.loads(replay("node", "check.mjs"))
    same(json.loads(read("report.json")), calc)
    assert calc["integerTables"] == 504 and len(calc["arcs"]) == 8
    assert calc["polynomials"]["degree"] == 96
    for k in (749, 750):
        assert json.loads(replay("node", "check.mjs", "12", "1024", str(k)))["passed"] == (k == 750)
    print("504 posterior tests, exact polynomials, both 8-layout controls and iid threshold OK")
    print("No simulation of 4D Wilson fields, no claim to have checked the full analytic proof.")


if __name__ == "__main__":
    main()
