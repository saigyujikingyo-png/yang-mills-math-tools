"""Offline checks. These finite identities do not verify a mass gap."""
import argparse
from hashlib import sha256
from pathlib import Path
import re

import cycles_check
import rotations_check


ROOT = Path(__file__).resolve().parent
SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}


def check_text(standalone):
    nums = []
    links = set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        nums += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}",text)]
        for lhs,rhs in ((r"\(",r"\)"),(r"\[",r"\]"),("{","}")):
            assert text.count(lhs) == text.count(rhs), (name,lhs,rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)",text):
            if ref.startswith(("https://","http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            dest = ROOT / ref.split("#")[0]
            assert dest.is_file(), (name,dest)
            links.add(dest)
    assert sorted(nums)==list(range(839,929)), sorted(nums)
    print("equations",len(nums),"link targets",len(links))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root",type=Path)
    parser.add_argument("--standalone",action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name, expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual == expected,(name, actual)
        print("checked OpenAI-YM source files",len(SOURCE))
    cycles_check.run()
    rotations_check.run()
    print("bulk-eight68 checks passed")


if __name__ == "__main__":
    main()
