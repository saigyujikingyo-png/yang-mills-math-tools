"""Verify the upward thermal Gram comparisons and replay the Wilson studies."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DAY = HERE.parent


def gram(rows, weights):
    return tuple(sum(w * row[i] * row[j] for row, w in zip(rows, weights))
                 for i, j in ((0, 0), (0, 1), (1, 1)))


def compare(upper, lower):
    a, b, c = [x - y for x, y in zip(upper, lower)]
    assert min(a, c, a*c - b*b) >= 0


def verify_pairs():
    rng = Random(3404)
    tested = 0
    for length in (6, 8, 12):
        for ell in range(1, length // 2):
            for cutoff in (F(1, 4), F(3, 5), F(9, 10)):
                values = [F(1), F(4, 5), F(4, 5), F(2, 3), F(1, 4), F(0)]
                z = sum(x**length for x in values)
                ratios, weights, rows = [], [], []
                correlations = [tuple(F(0) for _ in range(3)) for _ in range(length)]
                for i, x in enumerate(values):
                    for j, y in enumerate(values[i:], i):
                        row = [rng.randrange(-5, 6), rng.randrange(-5, 6)]
                        for t in range(length):
                            weight = x**(length-t)*y**t
                            if i != j:
                                weight += y**(length-t)*x**t
                            term = gram([row], [weight/z])
                            correlations[t] = tuple(u+v for u,v in zip(correlations[t], term))
                        if x > y:
                            weights.append(x**length/z)
                            ratios.append(y/x)
                            rows.append(row)
                loss = gram(rows, [w*(1-s*s) for w,s in zip(weights,ratios)])
                compare(loss, tuple(x-y for x,y in zip(correlations[0], correlations[2])))
                delayed = gram(rows, [w*s**(2*ell) for w,s in zip(weights,ratios)])
                compare(correlations[2*ell], delayed)
                slow = gram(rows, [w*(1-s*s)*(s >= cutoff) for w,s in zip(weights,ratios)])
                price = (1-cutoff**2)/cutoff**(2*ell)
                compare(tuple(price*x for x in delayed), slow)
                tested += 1
    return tested


def verify_constants():
    for beta in [F(2), F(574797, 250000), F(2510363, 1000000), F(32)]:
        assert F(8,6)/((4+6*beta)*(3+12*beta)) >= 1/(81*beta*beta)
    assert [2*d-2+F(1,8) for d in (1,3)] == [F(1,8),F(33,8)]
    # pi < 22/7 and e < 11/4 suffice for the constant in the Haar-cap estimate.
    assert 4*320 > 9*F(7,4)*F(22,7)**2*F(11,4)**2
    for k in range(1,6):
        nk = sum((2*i+1)*(2*j+1)*(2*l+1) for i,j,l in
                 product(range(2*k+1),repeat=3) if i+j+l<=2*k)
        assert nk>1 and 2**(2*k)*2**(4*k)*3**(2*k)==576**k
    for t in [F(j,10) for j in range(11)]:
        for d in range(1,8):
            assert d*t**(2*d)*(1-t*t)<=1-t**(2*d)


if __name__=="__main__":
    tested = verify_pairs()
    verify_constants()
    print(f"{tested} exact two-column thermal comparisons and scalar constants verified.",flush=True)
    for folder, entry, *args in [
            ("prefix34-wilson","check.py"), ("prefix34-physical","verify.py"),
            ("prefix34-measure","check.py"), ("prefix34-measure","plane.py","check")]:
        subprocess.run([sys.executable,"-B",str(DAY/folder/entry),*args],check=True)

