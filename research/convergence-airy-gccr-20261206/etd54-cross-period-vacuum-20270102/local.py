"""Finite regressions for the paired kinetic reset. No Wilson simulation."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, exp, isclose


def dist(x, y, n):
    a = (x-y) % n
    return min(a, n-a)


def projection():
    ntests = 0
    for p, q, L in product([160, 196, 292, 448], [1, 2], [3, 5, 9]):
        m = p*q
        for x in range(-(L//2), L//2+1):
            for dx in range(1, L*m//2+1):
                coarse = (x+dx+L//2)//L
                dc = dist(0, coarse, m)
                assert dc*L >= dx-(L-1)
                if 40*(dx+2) >= L*p:
                    assert 40*(dc+2) > p
                ntests += 1
    # The naive T(p)=p/40 can lose a long descendant on rounding.
    p, L = 180, 3
    assert 40*14 >= L*p and 40*((-1+14+1)//L) < p
    return ntests


def lift():
    cnt = 0
    # Arbitrary roots; compare by relative displacements, retaining aliases.
    for p in (160, 320, 512):
        for root in [0, p-2, p//2, p+1]:
            def short(N):
                out = {}
                for i, j in product(range(-N//2,N//2), repeat=2):
                    if 40*(max(abs(i), abs(j), dist(i,j,N))+2) >= p:
                        continue
                    phys = [(root+k)%N for k in [0, i, j, i]]
                    labels = tuple(phys.index(x) for x in phys)
                    key = (i, j, labels)
                    # A tag reused on every occurrence, independent at different sites.
                    out[key] = Q(1, 2**len(set(phys)))
                return out
            a, b = short(p), short(2*p)
            assert a == b and len(a)>0
            cnt += len(a)
    return cnt


def costs():
    cnt = 0
    for p,q,r,B in product([160,480,740,2048,4192],[2,3],[1,2,3,11,33],[5,10]):
        n = q*p
        A = 240*(q*B+2)
        R = ceil(Q(n,8))
        d = 1+8*ceil(Q(R,r))
        assert 10*R > n and d <= 17 + Q(q*p,r)
        assert B*d-A*Q(p,240*r) <= 17*B-2*Q(p,r)
        cnt += 1
    return cnt


def flags():
    count = lost = 0
    # Each covered flag carries a signed weight. Every active correction
    # must meet a covered flag. Check the full expansion, not just a good field.
    supports = [({0}, {0,1,2}), ({1}, {1,2,3}), ({3}, {0,3})]
    h = [.5,.2,.8]
    for delta, bits in product([-.7,.4], product([0,1], repeat=4)):
        bad = {i for i,v in enumerate(bits) if v}
        old = [int(not x&bad) for x,y in supports]
        new = [int(not y&bad) for x,y in supports]
        gas = (-.3)**len(bad)
        H = lambda g: sum(a*b for a,b in zip(g,h))
        lhs = exp(-delta*H(old))*gas
        direct = exp(-delta*H(new))*gas
        correction = 0.
        for subset in product([0,1], repeat=len(supports)):
            z = 1.
            for i,yes in enumerate(subset):
                if yes:
                    f = exp(-delta*(old[i]-new[i])*h[i])-1
                    if f: assert supports[i][1]&bad
                    z *= f
            correction += z
        assert isclose(lhs, direct*correction, rel_tol=2.e-14)
        lost += int(not isclose(lhs,direct))
        count += 1
    assert lost>0
    return count, lost


def inverse_test():
    # Exact cyclic tridiagonal inverse via the geometric images of
    # (5/2 - shift - shift*)^{-1}. Use a principal patch for comparison.
    def full(n):
        z = Q(1,2)**n
        return Q(2,3)*(1+z)/(1-z)
    def window(n):
        sites = [x%n for x in range(-3,4)]
        mat = [[Q(5,2) if x==y else -int(dist(x,y,n)==1) for y in sites]+[int(x==0)]
               for x in sites]
        for i in range(len(mat)):
            mat[i] = [x/mat[i][i] for x in mat[i]]
            for j in range(len(mat)):
                if j!=i:
                    mat[j] = [x-mat[j][i]*y for x,y in zip(mat[j],mat[i])]
        return mat[3][-1]
    assert window(160)==window(320)<full(320)<full(160)


if __name__ == '__main__':
    print('projection pairs',projection(), 'short lifted labels',lift())
    print('coverage budgets', costs(), 'flag cases and missing-correction failures', flags())
    inverse_test()
    print('principal window agreement and full inverse mismatch verified')

