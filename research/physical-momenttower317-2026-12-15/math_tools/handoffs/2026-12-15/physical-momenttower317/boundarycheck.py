"""Small exact tests of the closed-walk packet in Boundary.md."""
from collections import Counter
from fractions import Fraction as Q
from math import factorial, log, lgamma

checks = Counter()


def walk_check():
    # Trace coefficients by walks and, independently, the companion determinant.
    for m in range(2, 12):
        ds = [Q(j+1, m**3) for j in range(m)]
        trace = [Counter() for _ in range(3*m+3)]
        for start in range(m):
            paths = Counter({(start, 0): 1})
            for k in range(len(trace)):
                nxt = Counter()
                for (site, deg), val in paths.items():
                    if site == start:
                        trace[k][deg] += val
                    nxt[site, deg] += val*ds[site]
                    nxt[(site+1) % m, deg+int(site == m-1)] += val
                paths = nxt
        assert trace[m][1] == m and trace[2*m][2] == m
        # det(I-z P(v))=prod(1-z d_j)-v z**m. Newton's identity
        # [-z d/dz det] = det * sum_{k>=1} tr(P**k) z**k.
        coeff = [Q(1)]
        for d in ds:
            coeff = [a-d*b for a, b in zip(coeff+[0], [0]+coeff)]
        for k in range(1, len(trace)):
            assert trace[k][0] == sum(d**k for d in ds)
            assert min(trace[k].values()) >= 0
            for deg in range(5):
                if deg*m > k:
                    assert trace[k][deg] == 0
                rhs = sum(coeff[j]*trace[k-j][deg]
                          for j in range(min(k, m+1)))
                if k > m:
                    rhs -= trace[k-m][deg-1]
                lhs = ((-k*coeff[k] if deg == 0 and k <= m else 0)
                       + (m if deg == 1 and k == m else 0))
                assert lhs == rhs
                checks['walk_Newton'] += 1


def deep_check():
    # The bounds are checked in logs. No huge matrix is needed.
    for n in (4, 5, 8, 12, 28, 50, 100, 500):
        m = n**3
        lo = log(m) - m - n + m*log(m) - lgamma(m+1)
        hi = (log(2*m) - m - n + 2*m*log(m*(1+n**-4))
              - lgamma(2*m+1) - log(1-m*(1+n**-4)/(2*m+1)))
        assert hi < lo-.2*m
        assert 4*n+lo > 2*n
        assert n*log(1+n**-4) < 1
        checks['deep_bounds'] += 1


if __name__ == '__main__':
    walk_check()
    deep_check()
    print(dict(checks))
    print('total', sum(checks.values()))
