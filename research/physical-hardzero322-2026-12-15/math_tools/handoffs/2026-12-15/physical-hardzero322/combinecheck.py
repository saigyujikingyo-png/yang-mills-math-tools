"""Exact arithmetic for the sign of the power shift, a circular reproducer,
and the separation of row and column errors before summation."""
from fractions import Fraction as F
from pathlib import Path
from math import comb
import re


def polynomial(n, b):
    return [sum(comb(n, j) * comb(n-j, i-j) * (-1)**(i-j)
                for j in range(b, i+1)) for i in range(n+1)]


def run():
    tests = 0
    for n in range(1, 17):
        for b in range(1, n+1):
            c = polynomial(n, b)
            for r in (F(1, 16), F(1, 2), F(1), F(5, 4)):
                for x in (F(1, 3), F(1), F(2), F(6, 5)):
                    for ell in (0, 1, 3):
                        v = r/x
                        q = sum(comb(n,j)*v**j*(1-v)**(n-j) for j in range(b,n+1))
                        assert x**ell*q == sum(c[j]*r**j*x**(ell-j) for j in range(n+1))
                        assert sum(abs(c[j])*r**j for j in range(n+1)) <= sum(
                            comb(n, j)*r**j*(1+r)**(n-j) for j in range(b,n+1))
                        tests += 2
    # A periodic rational table with uniform residues at selected periods.
    # Count absolute errors within each transverse row before summing.
    from random import Random
    rng = Random(322)
    for q in range(2, 23):
        for s in range(5):
            size = q*(s+2)
            g = [F(int(i<q),q) for i in range(size)]
            p = [list(map(F, (rng.randrange(17) for _ in range(size)))) for _ in range(4)]
            h = [[sum(row[(i-j)%size] for j in range(q))/q for i in range(size)] for row in p]
            for t in (0,1,q//2,q,2*q,-3):
                dg = sum(abs(a-g[(i+t)%size]) for i,a in enumerate(g))
                for a,v in zip(p,h):
                    assert sum(v)==sum(a)
                    assert all(sum(v[i::q])*q==sum(a) for i in range(q))
                    assert max(v)*q<=sum(a)
                    assert sum(abs(x-v[(i+t)%size]) for i,x in enumerate(v))<=dg*sum(a)
                    tests += 4
    here = Path(__file__).parent
    for name in ('Combine.md','README.md'):
        for url in re.findall(r'\]\(([^)]+)\)', (here/name).read_text()):
            if url.startswith(('https://', 'http://','#')):
                continue
            assert (here/url.split('#')[0]).exists(), url
    print("integer/rational tilt and mixed-row smoothing checks", tests)


if __name__ == "__main__":
    run()
