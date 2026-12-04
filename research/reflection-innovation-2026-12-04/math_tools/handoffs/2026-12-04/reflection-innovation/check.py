"""Check the translation identities, controlled examples, and all four Wilson reports."""
from fractions import Fraction as F
from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent

def inner(u, v):
    return sum(x*y for x, y in zip(u, v)) / len(u)

def shift(u, k):
    return [u[(i+k) % len(u)] for i in range(len(u))]

def reflect(u):
    return [u[-i] for i in range(len(u))]

def diff(u, v):
    return [a-b for a,b in zip(u,v)]

def translation_checks():
    for length in (6, 10, 24, 33):
        wave = [F((13*i*i+7*i+2) % 19, 11) for i in range(length)]
        even = [(a+b)/2 for a,b in zip(wave,reflect(wave))]
        odd = diff(wave,even)
        for radius in (2, 4, 8, 12):
            loss = 2*(inner(wave,wave)-inner(wave,shift(wave,radius)))
            first = diff(shift(even,radius//2),shift(even,-radius//2))
            total = inner(first,first)
            for j in range(8):
                jump = radius*2**j
                tail = diff(odd,shift(odd,jump))
                assert loss == total + inner(tail,tail)/4**j
                assert 0 <= loss-total <= F(4,4**j)*inner(odd,odd)
                trial = [x-(a+b)/2 for x,a,b in zip(odd,shift(odd,jump),shift(odd,-jump))]
                assert reflect(trial) == [-a for a in trial]
                total += inner(trial,trial)/4**j
    # For the one-sided free scalar box the actual first moment is larger
    # than exp(-3/2), using y_z>=1/2 on a box of volume two.
    assert F(11,4)**3*F(22,7)*F(9,5) < 128
    box = F(1,16)
    determinant = F(25,16)*box**2*F(3,4)/9
    assert 2*(F(7,4)*box)**2*26 < 1
    assert F(19,4)*F(22,7)*F(9,5) < 27
    assert 2*determinant**2/(27*box) > F(1,4000000)
    assert F(4,81)/(4*4) == F(1,324)
    assert F(4,81)/(4*16) == F(1,1296)

def main():
    translation_checks()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    for test in ("analyze.py","direct.py","../innovation36-proof/check.py",
                 "../innovation36-audit/check.py","../innovation36-measure/check.py"):
        subprocess.run([sys.executable,"-B",str(HERE/test)],env=env,check=True)
    print("Checked reflection parity, parent normalization, and Wilson reports.")

if __name__ == "__main__":
    main()
