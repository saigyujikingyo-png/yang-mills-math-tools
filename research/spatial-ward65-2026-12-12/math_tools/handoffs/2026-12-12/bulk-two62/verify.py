"""Run the finite bulk-two62 checks. No download or Git operation is performed."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha1
from pathlib import Path
import os
import re
import subprocess
import sys

COMMIT = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
BLOBS = {
    "YM/AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/OptionCost.lean": "3f1b288364fc088aa95195eba807447ced6b6f27",
    "YM/Extra/SOURCE_HISTORIES/Issue.lean": "593b72d269352b961f6df29199b76af180ae453b",
    "YM/Extra/SOURCE_HISTORIES/Motion.lean": "3bac6838874d8f9b06995d621fa55adb331bce6e",
    "YM/Extra/SOURCE_HISTORIES/Reserve.lean": "09599ccaecef91082b87ea1b32a5bb02d8ee8039",
    "YM/FullVolume/Cross.lean": "a47dd0344cd9314c051f0732c41776b16ab144ea",
    "YM/Lattice/Scale.lean": "4efad799c5afc57f59cda001d6708a6f88de80df",
    "YM/Lattice/Support.lean": "ece22c8bb6a0bcec62a91fdc99309a6c1613b696",
    "YM/Next/FOUNDATIONS/Primary.lean": "214d2a8a6c5d85b4910798e59787d0cc871ef220",
    "YM/Org/Input.lean": "6c35f18e71ea79f3af3484ea5fef5f6b36fc21d0",
    "YM/PCalc/Band.lean": "b03868e5b66fc47c146411ddad6d7b2f17f8be93",
    "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Blush/Confetti.lean": "f5d6e5ec70c39b84d535dbaab880e5512a84e8ad",
    "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Blush/Sails.lean": "2b376ff8c4630ad710741b4853836231eafd3021",
    "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Daisy/Corral.lean": "2f7e6096f6e336cdabb95e5cff57cda711224565",
    "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Graces/Aspire.lean": "aeae82f1ec811c87ee477966c5d0d17623049e66",
    "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Lotus/Postcards.lean": "ba719ae175b9de1cbdfb2f2f202c67bf80a192c8",
    "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Rent.lean": "e41b45fe375145f6d923179b3278896cd8d4b745",
    "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Stage/Iris.lean": "6426cbf4375ed6171e0010f3b9661e5adaca2b38",
    "YM/Pressure/Seeds.lean": "bc8fb0f106d0db6c7222e2e492f7a4faeb77de4d",
    "YM/Price/Intent.lean": "e0d38a594b3fb0bacd5fa8cf95732cbfa83b3e25",
    "YM/Push/LOCAL_SPLITTING/Atoms.lean": "c41dc4b24ec561e26bff195496b98f7492bdd82b",
    "YM/Push/LOCAL_SPLITTING/Funding.lean": "32aeef7e894d019a34090dbf2da654836de0e77e",
    "YM/Push/PRICE_COMPILER/Basic.lean": "e33b7ac41f878fec333155cb20ac39ad9695a691",
    "YM/RG/Block.lean": "b5b53828c5fb3fe94e1a69a4b0a24625371290ad",
    "YM/RG/History.lean": "33365810cb4e12dac569e2e3b8d5436268614c0f",
    "YM/RG/Masks.lean": "67be3989459e1cba1f9840ab4187c817b6738a4a",
    "YM/RG/Patch.lean": "1ba0ee683120d9355e9501b8139a31e8b8b752b8"
}


def validate(here, src):
    links, refs, tags = [], [], Counter()
    for doc in here.glob("*.md"):
        text = doc.read_text(encoding="utf-8")
        for a, b in [(r"\[", r"\]"), (r"\(", r"\)")]:
            assert text.count(a) == text.count(b), (doc, a)
        tags.update(int(n) for n in re.findall(r"\\tag\{(\d+)\}", text))
        for target in re.findall(r"\]\(([^)\s]+)\)", text):
            if "://" not in target:
                assert (here/target.split("#")[0]).is_file(), (doc.name, target)
                links.append(target)
        refs += re.findall(r"/blob/([a-f0-9]+)/([^#\s]+)#L(\d+)-L(\d+)", text)
        if doc.name == "CALENDAR.md":
            used = set(re.findall(r"\]\[([-\w]+)\]", text))
            declared = set(re.findall(r"^\[([-\w]+)\]: ", text, re.M))
            assert used == declared
    assert tags == Counter(range(309, 391)), (tags, len(tags))
    assert len(refs) == 32 and {x[1] for x in refs} == set(BLOBS), refs
    for rev, path, first, last in refs:
        assert rev == COMMIT and path in BLOBS and 0 < int(first) <= int(last)
        if src is not None:
            assert int(last) <= len((src/path).read_bytes().splitlines())
    if src is not None:
        for path, expected in BLOBS.items():
            data = (src/path).read_bytes()
            assert sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest() == expected
    print("tags, local links, fixed commit ranges, verified local Git blobs",
          len(tags), len(links), len(refs), len(BLOBS) if src else 0, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    here = Path(__file__).resolve().parent
    validate(here, parser.parse_args().source_root)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for name in ("check.py", "spectral_check.py", "channel_check.py"):
        subprocess.run([sys.executable, "-B", str(here/name)], env=env, check=True)
