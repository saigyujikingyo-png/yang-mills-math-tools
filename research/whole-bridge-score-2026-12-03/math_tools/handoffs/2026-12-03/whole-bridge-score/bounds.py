"""Exact finite bridge and score comparisons on the pure-electric SU(2) lattice."""
from fractions import Fraction as F
from math import isqrt


def bridge(ell):
    """Uniform in d and volume. The first expression has no rounding."""
    assert ell in (4, 6)
    return F(ell, ell + 4) * F(15, 16) ** (2 * ell)


def cap(d, ell, b=None):
    assert d >= 1 and ell in (4, 6)
    beta = 24 * d
    if b is None:
        b = (beta - 1).bit_length()
    assert b >= 1
    h = ell // 2
    r = 6 * b + h + 2
    p0 = 1 - F(3, 2 * beta)
    p1 = p0 + F(9, 8 * beta ** 2)
    q1 = 1 - 4 * p0 / beta
    q0 = 1 - 4 * p1 / beta
    assert 0 < p0 < p1 < 1 and 0 < q0 < q1 < 1
    lo, hi = p0 ** ell, p1 ** ell
    lam0 = p0 ** (h + r)
    L1 = hi * (1 + 3 * q1 ** r) / 4
    Q = (2 + 2 * L1) * (1 + 1 / lam0 ** 2) - 8
    Qbar = 4 * Q / (1 - hi) ** 2
    R2 = F(3, 2 ** b) * ((1 - lo * q0 ** r) / (1 - hi)) ** 2
    assert Qbar >= 1 + R2
    loss = 1 - lo
    t = (Qbar - 1 - R2) / loss
    i = max(1, isqrt(t.numerator // t.denominator))
    def target(n):
        return (n - 1) * loss + (Qbar - 1) / n + F(n - 1, n) * R2
    n = min((i, i + 1), key=target)
    return dict(b=b, span=2*b+2, length=r, N=n, Qbar=Qbar,
                R2=R2, cap=min(F(1), target(n)))


def paths(ell, b):
    """Choose the x-z plane, growing the distinct spectators along y."""
    assert ell in (4, 6) and b >= 1
    H = ell // 2 - 1
    for k in range(1 << b):
        path = [(0, 0, 0), (0, 1, 0)]
        for j in range(b):
            y, s = 2*j + 1, 1 - 2*((k >> j) & 1)
            path.extend([(s, y, 0), (s, y+1, 0), (0, y+1, 0), (0, y+2, 0)])
        y = 2*b + 1
        path.extend((1, y, z) for z in range(H+1))
        path.extend((1, t, H) for t in reversed(range(y)))
        yield path


def geometry():
    count = 0
    for ell in (4, 6):
        for b in range(1, 10):
            edges = set()
            L = (4, 2*b+2, 4)
            for path in paths(ell, b):
                assert len(path)-1 == 6*b + ell//2 + 2
                assert path[0] == (0,0,0) and path[-1] == (1,0,ell//2-1)
                assert all(v[1] != 0 for v in path[1:-1])
                assert all(sum(abs(i-j) for i,j in zip(x,y))==1 for x,y in zip(path,path[1:]))
                path = [tuple(i%n for i,n in zip(x,L)) for x in path]
                assert len(path) == len(set(path))
                key = frozenset(frozenset((x,y)) for x,y in zip(path,path[1:]))
                assert key not in edges
                edges.add(key)
            assert len(edges)==2**b
            count += len(edges)
    return count


def run():
    print("distinct simple spectator paths checked", geometry())
    print("uniform lower V_m/W", [float(bridge(n)) for n in (4,6)])
    assert min(bridge(n) for n in (4,6)) > F(1,4)
    for d in (1,16,256,4096,65536,1048576,16777216,268435456):
        z = [cap(d,ell) for ell in (4,6)]
        print("d, Lperp, N4, N6, score upper", d, z[0]["span"],
              *[r["N"] for r in z], *[float(r["cap"]) for r in z])
        if d >= 1048576:
            assert all(r["cap"] < F(1,4) for r in z)


if __name__ == "__main__":
    run()
