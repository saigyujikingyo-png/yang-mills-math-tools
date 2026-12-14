"""Read-only replay by default. The --write option is for preparing reference data."""
import json
import os
from pathlib import Path
import sys
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
import finite
import joint
import replay
import shell_integrals


def run():
    return dict(algebra=finite.run(),profiles=shell_integrals.run(),sewing=joint.run(),
                archive=replay.diagnostics())


def compare(actual,expected,path="results"):
    if isinstance(actual,dict):
        if actual.keys()!=expected.keys():
            raise ValueError(path+" key mismatch")
        for k in actual:
            compare(actual[k],expected[k],path+"."+k)
    elif isinstance(actual,list):
        if len(expected)!=len(actual):
            raise ValueError(path+" length mismatch")
        for i,(a,b) in enumerate(zip(actual,expected)):
            compare(a,b,path+"["+str(i)+"]")
    elif isinstance(actual,float):
        if not abs(actual-expected)<=2.e-8:
            raise ValueError(f"{path} {actual} vs {expected}")
    elif actual!=expected:
        raise ValueError(path+" exact mismatch")


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions must be enabled")
    if sys.argv[1:] not in ([],["--write"]):
        raise SystemExit("python3 -B check.py [--write]")
    path=Path(__file__).with_name("results.json")
    data=run()
    if sys.argv[1:]:
        path.write_text(json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+"\n")
    compare(data,json.loads(path.read_text()))
    print("holonomy 99",data["algebra"]["holonomy"],data["profiles"]["m2"],
          len(data["archive"]["rows"]),"archived frames")
