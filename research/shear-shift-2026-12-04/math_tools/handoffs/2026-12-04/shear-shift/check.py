"""Replay the finite checks, including the chain summaries and the sharp prefix angle."""
import doctest
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DAY = HERE.parent
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1")

def planar_checks():
    def circle(t):
        return ((1-t*t)/(1+t*t), 2*t/(1+t*t))
    samples = [circle(Q(i, 20)) for i in range(21)]
    checks = 0
    for b, b_perp in samples:
        for y_perp, y in samples:
            # g=(b,b_perp), m=(y_perp,y); the old field sees the first coordinate.
            if y_perp*b_perp < y*b:
                continue
            a = b*y_perp + b_perp*y
            a_perp = b_perp*y_perp-b*y
            assert a*a+a_perp*a_perp == 1
            assert (a*b_perp-b*a_perp)**2 == y*y
            if 0<b<1 and 0<y<1 and b*b+y*y<1:
                tau = b*y/(b_perp*y_perp)
                assert 0<tau<1
                assert (1-b*b+b*b/tau)*(y*y+(1-y*y)*tau) == a*a
            checks += 1
    return checks

def main():
    print("sharp prefix angles", planar_checks(), flush=True)
    for name in ("lag33-contact", "lag33-physics"):
        outcome=doctest.testfile(str(DAY/name/"README.md"), module_relative=False)
        assert outcome.failed==0 and outcome.attempted>0
        print(name, outcome.attempted, flush=True)
    for script in ("tablecheck.py", "measure.py"):
        subprocess.run([sys.executable,"-B",str(HERE/script)],env=ENV,check=True)
    pilot=DAY/"lag33-measure"
    run=subprocess.run([sys.executable,"-B",str(pilot/"check.py")],env=ENV,capture_output=True,check=True)
    assert json.loads(run.stdout) == json.loads((pilot/"summary.json").read_bytes())
    print("two 288-layer pilots and the frozen 136-chain source table verified")
if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    main()

