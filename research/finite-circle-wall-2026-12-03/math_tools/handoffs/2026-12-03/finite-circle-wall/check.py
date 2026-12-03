"""Read-only checks. Add --source to replay the fixed original script with NumPy."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import circle
import window

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--lean",action="store_true")
    ap.add_argument("--source",action="store_true")
    args=ap.parse_args()
    for row in (HERE/"inputs.sha256").read_text().splitlines():
        digest,name=row.split("  ",1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    for mod in (circle,window):
        r=mod.report()
        assert r==json.loads((HERE/(mod.__name__+".json")).read_text())
    count=0
    for d in [1,2,3,5,11,25]:
        for s in list(range(1,d+1))+[2*d,2*d+1,4*d]:
            for j in range(33):
                x=F(j,32)
                y=x**(2*d)
                for length in [s,2*s]:
                    a=F(length,2*d)
                    rem=1-y*y-2*y*(1-x**length)/a
                    assert rem>=(1-y)**3/3
                    if a<=1:assert rem>=a*(1-y)**2+(1-a*a)*(1-y)**3/3
                    count+=1
    print("Verified 208 nested circles, 900 window recurrences,",count,"kinetic comparisons and the old purity inputs.")
    if args.source:
        out=subprocess.check_output([sys.executable,"-B",str(ROOT/"scalar/shear_wall_screening.py")],text=True)
        assert json.loads(out)==json.loads((HERE/"upstream.json").read_text())
        print("Replayed upstream aee356b9 screening checks.")
    if args.lean:
        src=(HERE/"CircleWall.lean").read_text()
        names=[line.split()[1] for line in src.splitlines() if line.startswith("theorem ")]
        assert len(names)==13
        src+="\n"+"\n".join("#print axioms CircleWall."+name for name in names)
        out=subprocess.check_output(["lean","--stdin"],input=src,text=True)
        assert "sorryAx" not in out
        print("Checked 13 Lean rational lemmas without sorryAx.")


if __name__=="__main__":
    main()
