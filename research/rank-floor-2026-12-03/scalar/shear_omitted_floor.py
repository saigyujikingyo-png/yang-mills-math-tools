"""Exact trace cap with mandatory eigenvalue floors. Standard library only."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json


def cap(s, c, u, g=2, floors=()):
    """Input s lower, c upper, target u multiplicity g, decreasing lower list."""
    s, c, u = map(F, (s, c, u))
    if s < 1 or c < 1 or not 0 < u <= 1 or not isinstance(g, int) or g < 1:
        raise ValueError("invalid trace or multiplicity input")
    floors = tuple(map(F, floors))
    if not all(0 <= x <= 1 for x in floors) or tuple(sorted(floors, reverse=True)) != floors:
        raise ValueError("invalid ordered spectral floors")
    def ratio(t, e):
        return (c + e) / (s+t)**2
    def stationary(d, e, minimum):
        j = max(minimum, (d-2*e).__floor__())
        return j, j+1
    old = max(ratio(g*z+k, g*z*z+k) for z in (u, F(1))
              for k in stationary(s+g*z, c+g*z*z, 0))
    n = max(g, len(floors))
    lower = tuple(max(a, u if i < g else F(0))
                  for i, a in enumerate(floors+(F(0),)*(n-len(floors))))
    t, e = sum(lower), sum(x*x for x in lower)
    candidates = []
    for i, a in enumerate(lower):
        candidates.append((ratio(t, e), i))
        t, e = t+1-a, e+1-a*a
    candidates += [(ratio(k, k), k) for k in stationary(s, c, n)]
    best, pos = max(candidates)
    # Remove the g equal values. The remaining i-th value is >= floors[i+g].
    tail = floors[g:]
    repeated = []
    for z in (u, F(1)):
        t, e = g*z + sum(tail), g*z*z + sum(a*a for a in tail)
        for i, a in enumerate(tail):
            repeated.append((ratio(t, e), z, i))
            t, e = t+1-a, e+1-a*a
        repeated += [(ratio(g*z+k, g*z*z+k), z, k)
                     for k in stationary(s+g*z, c+g*z*z, len(tail))]
    tied, endpoint, count = max(repeated)
    return {"old": old, "floor": best, "joint": min(old, best, tied),
            "leading_ones": pos, "repeated": tied, "endpoint": endpoint,
            "other_ones": count}


def example():
    # Six labels (two copies of a triple) times a binary label.
    r, b, alpha = F(1, 5), F(1, 100), F(1, 5)
    u, v = F(11, 20), F(9, 16)
    A = alpha*r+(1-alpha)*r*b
    B = (1-alpha)*r+alpha*r*b
    H2 = alpha*r*r+(1-alpha)*(r*b)**2
    K = H2-A*A
    s, c = 1+4*A, 1+4*A*A+8*K
    p = (1+5*r*r)*(1+b*b)/((1+5*r)*(1+b))**2
    omitted = [B]*4+[r,b,r*b]
    assert s+sum(omitted) == (1+5*r)*(1+b)
    assert c+sum(x*x for x in omitted) == (1+5*r*r)*(1+b*b)
    # Form the original transition matrix as a separate trace check.
    states = list(product(range(6), range(2)))
    S = [[(r*(i == k)+(1-r)/6)*(b*(j == l)+(1-b)/2)
          for k, l in states] for i, j in states]
    assert all(sum(row) == 1 and min(row) > 0 for row in S)
    assert sum(x*x for row in S for x in row) == p*sum(S[i][i] for i in range(12))**2
    L = K/A
    assert 0 < L < B < u < v and A+K/(v-u) < v
    out = cap(s, c, u, 2, [L]*4)
    assert out["joint"] < p < (c+2)/(s+2)**2 <= out["old"]
    assert (c+2*u*u+2*L*L)/(s+2*u+2*L)**2 == out["joint"]
    assert out["leading_ones"] == 1 and out["joint"] < out["floor"]
    return dict(A=A, K=K, B_doublet=B, s=s, c=c, p=p, mandatory=L,
                old_at_one=(c+2)/(s+2)**2, u=u, v=v, schur=A+K/(v-u), **out)


def replay():
    checked = 0
    for s, c in [(F(1), F(1)), (F(8), F(17, 10)), (F(17, 10), F(7, 5))]:
        for g in (1, 2):
            for u in (F(1, 4), F(1, 2), F(3, 4)):
                for floors in [(), (F(1, 4),)*3, (F(3, 4), F(1, 2), F(1, 4))]:
                    out = cap(s, c, u, g, floors)
                    for seq in combinations_with_replacement([F(i, 8) for i in range(9)], 6):
                        y = seq[::-1]
                        if any(a < z for a, z in zip(y, floors)):
                            continue
                        if not any(x >= u and y.count(x) >= g for x in set(y)):
                            continue
                        assert (c+sum(x*x for x in y))/(s+sum(y))**2 <= out["joint"]
                        checked += 1
    assert cap(1, 1, F(4, 5))["joint"] == F(57, 169)
    assert cap(1, 1, F(4, 5), 1)["joint"] == F(41, 81)
    assert F(4, 5)**4 < F(3, 4)**3
    assert cap(8, F(17, 10), F(1, 3))["old"] == F(67, 1690)
    return checked


if __name__ == "__main__":
    print(json.dumps({"lists_checked": replay(), "doublet": "57/169",
                      "singlet": "41/81", "model": example()},
                     default=str, indent=2, sort_keys=True))
