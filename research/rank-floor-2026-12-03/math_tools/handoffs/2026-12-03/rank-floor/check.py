"""Offline, read-only checks. Full mode also recomputes the paired neutral ladder event."""
from hashlib import sha256
from pathlib import Path
import argparse, json, os, subprocess, sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
HASHES={"slow-bridge-transfer/neutral.json":"84bde9dc6731cd2b25747b97df6b881db0c89b9d46577b6392cfca13cf0693c2",
        "omitted-floor/shear_omitted_floor.json":"3257878928e7d89522ae5893fa1dcf73516eed2ba267f9770b4be0ef447506cc"}


def verify(full=False,lean=False):
    os.environ["OPENBLAS_NUM_THREADS"]="1"
    base=[sys.executable,"-B"]
    for name,h in HASHES.items():
        assert sha256((HERE.parent/name).read_bytes()).hexdigest()==h
    done=[]
    for label,opt in (("slow-bridge-transfer",["full" if full else "verify"]),("slow-bridge-purity",[])):
        output=subprocess.check_output([*base,str(HERE.parent/label/"check.py"),*opt,*(["--lean"] if lean else [])],cwd=ROOT)
        if label=="slow-bridge-transfer" and full:
            assert b"98304" in output
        if label=="slow-bridge-purity":
            assert b"18144" in output
        done.append(label)
    check=subprocess.check_output([*base,"-m","scalar.shear_omitted_floor"],cwd=ROOT)
    assert check==(HERE.parent/"omitted-floor/shear_omitted_floor.json").read_bytes()
    assert json.loads(check)["lists_checked"]==121164
    done.append("omitted-floor")
    for label in ("capacity","wilson","audit"):
        opt=["--raw",str(ROOT)] if label=="audit" and full else []
        raw=subprocess.check_output([*base,str(HERE/(label+".py")),*opt],cwd=ROOT)
        assert raw==(HERE/(label+".json")).read_bytes()
        done.append(label)
    if lean:
        src=(HERE/"Rank.lean").read_text()
        names=[line.split()[1] for line in src.splitlines() if line.startswith("theorem ")]
        assert len(names)==27
        src+="\n"+"\n".join("#print axioms RankFloor."+n for n in names)
        output=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],input=src,text=True,cwd=ROOT)
        assert "sorryAx" not in output
    return dict(checked=done,verified_inputs=len(HASHES),ladders=32 if full else 0,
                raw_rows=98304 if full else 0,lean=27 if lean else 0,prior_lean=19 if lean else 0)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--lean",action="store_true")
    ap.add_argument("--full",action="store_true")
    args=ap.parse_args()
    print(json.dumps(verify(args.full,args.lean)))
