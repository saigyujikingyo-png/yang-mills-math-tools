"""Check the 23 directly used October Lean source files, without executing them."""
from pathlib import Path
from hashlib import sha256
import argparse

DIGEST="7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329"
INPUTS={
    "FullVolume": "Cross Scalar",
    "Gauge": "Casimir Colors Curvature Lie MatrixGroup",
    "Independent": "ConstructionRun",
    "Lattice": "Path Scale Site Support",
    "OPE/Therm": "Request",
    "R2I/Campaign": "Accepted",
    "RG": "Activities Block History Masks Patch PathActions Push",
    "Source": "Construction",
    "Wilson": "Law",
}


def main(root):
    data=(root/"SOURCES.sha256").read_bytes()
    if sha256(data).hexdigest()!=DIGEST:
        raise ValueError("Different sources manifest")
    want={p:h for h,p in (s.split(maxsplit=1) for s in data.decode().splitlines())}
    count=0
    for base,names in INPUTS.items():
        for name in names.split():
            key=f"YM/{base}/{name}.lean"
            if sha256((root/key).read_bytes()).hexdigest()!=want[key]:
                raise ValueError(key)
            count+=1
    print("October 3456e5e snapshot, pinned manifest and",count,"matching Lean files")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path,help="directory containing SOURCES.sha256")
    main(parser.parse_args().root)
