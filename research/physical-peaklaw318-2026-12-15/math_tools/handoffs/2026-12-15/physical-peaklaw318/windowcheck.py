"""Finite rational checks of transfer, annuli, and the harmonic majorant."""
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
import re


def transfer():
    count = 0
    for S, L, r in product((Fr(k, 4) for k in range(16, 64)),
                           (Fr(k, 3) for k in range(1, 9)),
                           (Fr(k, 5) for k in range(1, 12))):
        rho = (S - 1) / (S - 2)
        for mu, factor in product((-r, min(r, L*S)), (rho, 1/rho)):
            endpoint = L*(S-1) - factor*(L*S-mu)
            assert abs(endpoint-mu) <= L + (L*S+r)/(S-2) <= 3*L+r/2
            assert abs(endpoint) < 2*r+3*L+1
            count += 1
    return count


def annuli():
    count = 0
    for height in (1, 10**15, 10**150):
        for inner, outer, marked, extra in product(range(9), repeat=4):
            small = height + inner - 4
            large = height + outer - 4
            if not 0 <= marked <= small <= large or extra > large-small:
                continue
            assert marked+extra <= marked + abs(large-height) + abs(small-height)
            count += 1
    return count


def barrier():
    count = 0
    for j in range(-64, 65):
        v = 1+Fr(j, 512)
        assert Fr(1, 4) <= Fr(32, 81) <= 1/(2*v*v) <= Fr(32, 49) <= 1
        for width in (2, Fr(5, 2), 10):
            y = Fr(j+64, 128)
            z = width*Fr(j, 64)
            def b(w, t):
                return (w*w-t*t-t)/4
            assert b(z, 0) >= 0 and b(z, 1) >= Fr(-1, 2)
            assert b(width, y) >= Fr(1, 2) and b(-width, y) >= Fr(1, 2)
            assert b(0, y) <= -y/4
            a = Fr(1, 10)
            assert (b(z+a, y)+b(z-a, y)+b(z, y+a)+b(z, y-a)) == 4*b(z, y)
            count += 1
    return count


def links():
    count = 0
    for path in Path(__file__).parent.glob("*.md"):
        s = path.read_text()
        for rel in re.findall(r"\]\(([^()]+\.md)\)", s):
            assert (path.parent/rel).is_file(), rel
            count += 1
        assert s.count(r"\[") == s.count(r"\]")
        assert s.count(r"\(") == s.count(r"\)")
    return count


if __name__ == "__main__":
    for check in (transfer, annuli, barrier, links):
        print(check.__name__, check(), "passed")
