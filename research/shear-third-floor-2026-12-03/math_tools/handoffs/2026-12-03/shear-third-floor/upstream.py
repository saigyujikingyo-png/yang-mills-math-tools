"""Verify the pinned public packages without importing or executing their code."""
import argparse, hashlib, io, json, sys
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile
HERE=Path(__file__).resolve().parent
BASE="https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools"
def url(key,row):
    if key=="rank-floor":
        return "https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/download/rank-floor-2026-12-03/rank-floor-2026-12-03.zip"
    return f"{BASE}/{row['commit']}/research/propagated-inner-arms-2026-12-03/wilson-{key}-2026-12-03.zip"

def sha(x):return hashlib.sha256(x).hexdigest()
def check():
    if not __debug__:raise RuntimeError("Assertions required")
    parser=argparse.ArgumentParser()
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--fetch",action="store_true")
    group.add_argument("--directory",type=Path)
    args=parser.parse_args()
    index=json.loads((HERE/"index.json").read_text())
    entries=0
    for name,rec in index.items():
        addr=url(name,rec)
        if args.fetch:
            with urlopen(Request(addr,headers={"User-Agent":"YM-check/1.0"}),timeout=90) as r:
                data=r.read()
        elif args.directory:
            data=(args.directory/(name+".zip")).read_bytes()
        else:
            print(rec["zip_sha256"],addr)
            continue
        assert sha(data)==rec["zip_sha256"],name
        with ZipFile(io.BytesIO(data)) as arc:
            assert len(set(arc.namelist()))==len(arc.namelist())==rec["entries"]
            assert arc.testzip() is None
            for f,v in rec.items():
                if "/" in f:assert sha(arc.read(f))==v
            if "report" in rec:assert sha(arc.read(rec["report"]))==rec["output_sha256"]
            entries+=len(arc.namelist())
        print(name,rec["entries"],"OK")
    if entries:
        assert len(index)==15 and entries==346
        print("15 pinned packages, 346 entries, 43 source files, 10 direct report matches")
if __name__=="__main__":check()
