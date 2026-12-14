"""Replay finite certificates used in the long-axis audit. Offline, Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets, product
from math import comb, prod
from pathlib import Path
from re import findall
from runpy import run_path

HERE = Path(__file__).resolve().parent
EPS = F(1, 2**192)


def determinant(a, b):
    return a[0]*b[1] - a[1]*b[0]


def axes():
    cases = [
        ((2, 64, 8, 16), (32, 4, 8, 16), (16, 4, 8, 32)),
        ((32, 32, 4, 8), (16, 64, 4, 8), (4, 8, 16, 64)),
    ]
    assert determinant((1, 0), (2, -1)) == -1
    assert sorted(cases[0][0][1:]) == [8, 16, 64]
    assert sorted(cases[1][0][1:]) == [4, 8, 32]
    for left, shifted, right in cases:
        t, x, y, z = left
        a, b = (t, x//2), (0, x)
        c = tuple(2*a[i]-b[i] for i in range(2))
        assert x % 2 == 0 and c == (2*t, 0)
        assert determinant(a, b) == -determinant(a, c) == t*x
        assert (a[1], c[0], y, z) == shifted
        assert shifted[0] == x//2 and shifted[1]//2 == a[0]
        assert sorted(shifted) == sorted(right)
        assert prod(left) == prod(right)
    print("Unimodular half shifts, four-volumes", *(prod(a) for a, _, _ in cases))


def circles():
    # Positive semidefinite real kernel on Z/4, invariant under shifts.
    # Fourier spectrum 1, 1/4, 1/8, 1/4, and the half turn acts by +/- 1.
    row = [F(x, 32) for x in (13, 7, 5, 7)]
    a = [[row[(i-j) % 4] for j in range(4)] for i in range(4)]
    powers = [[[F(i == j) for j in range(4)] for i in range(4)]]
    for _ in range(64):
        p = powers[-1]
        powers.append([[sum(p[i][k]*a[k][j] for k in range(4))
                        for j in range(4)] for i in range(4)])
    def trace(p, offset=0):
        return sum(p[(i+offset) % 4][i] for i in range(4))
    def k(t):
        return 1 + 2*F(1,4)**(2*t) + F(1,8)**(2*t)
    for t in (1, 2, 16, 32):
        assert trace(powers[2*t]) == k(t)
        assert trace(powers[2*t], 2) == k(t) - 4*F(1,4)**(2*t)
    for t in (1, 32):
        p = powers[t]
        aff = sum(p[i][j]*p[(i+2) % 4][j] for i,j in product(range(4), repeat=2))
        assert aff == trace(powers[2*t], 2)
    x = trace(powers[2])**2 / trace(powers[4])
    y = trace(powers[32])**2 / trace(powers[64])
    assert x == k(1)**2/k(2) and y == k(16)**2/k(32)
    assert x >= y >= 1
    print("Two-circle kernel on Z/4, X", x, "H", x*4*F(1,4)**2/k(1))


def g(h):
    return h*(h/4)**31


def odd_pairs():
    # All odd multiplicities are placed in conjugate pairs.
    total = 0
    for multiplicity in (1, 2, 10**4):
        for odd in multisets((F(0), F(1,64), F(1,9), F(1,5), F(1,2)), 3):
            def w(t):
                return 2*sum(x**t for x in odd)
            def k(t):
                return multiplicity+w(t)+F(1,7)**t
            x = k(1)**2/k(2)
            h = x*2*w(1)/k(1)
            assert w(32) <= w(1)**32/2**31
            assert k(1)/k(32) <= (k(1)/k(2))**31
            assert x*2*w(32)/k(32) <= g(h)
            total += 1
    for h, target in ((F(229,500), F(917,1000)), (EPS/4, EPS)):
        assert g(h) < 1
        assert 2*h + g(h)/(1-g(h)) < target
    print("Conjugate spectra", total, "both short-circle thresholds verified")


def source_and_grid():
    a = run_path(str(HERE.parent / "physical-affine102" / "check.py"))
    rates, q, source = a["primary"]()
    a["complete"](rates, q)
    assert min(abs(v) for v in rates.values()) == F(1,8000)
    assert sum(abs(v) for v in q.values()) < 16
    assert max(source) == F(8,3)
    neg = sum(-F(x) for x in a["BRIDGE"][1::2] if F(x) < 0)
    assert neg == F(4072,315) < 13 and 13*8000 < 2**17
    shift = a["shift"]
    known = {a["rate"](code) for code in rates}
    by_class = {t:[a["parse"](k)[1] for k in rates if a["rate"](k)==t]
                for t in known}
    # Base curvatures and the coefficients moved to the RHS in (10).
    for t in multisets(range(3), 3):
        if t in known:
            assert all(-5 <= -j <= 3 for j in by_class[t])
    for code, weight in zip(a["BRIDGE"][::2], a["BRIDGE"][1::2]):
        if F(weight) < 0:
            j = a["parse"](code)[1]
            assert all(-5 <= j-jp-1 <= 3 for jp in by_class[a["rate"](code)])
    good = {k for k in multisets(range(11),4) if k[-1]-k[0] <= 2}
    for key in good:
        assert any(0 <= key[0]-b <= key[-1]-b <= 2 for b in range(9))
    needed = {shift(key,2) for code in rates for key in a["row"]("C"+code)}
    needed |= {shift(key,2) for key in q}
    assert {(2,4,5,7), (3,4,5,7)} <= needed
    missing = [len(needed-good)]
    for _ in range(3):
        new = set()
        for t in known:
            for j in range(9):
                s = shift(t,j)
                if s[0]<0 or s[-1]>10:
                    continue
                assert all(-6 <= j-jp-2 <= 6 for jp in by_class[t])
                triple = {tuple(sorted(s+(j+i,))) for i in range(3)}
                if len(triple-good)==1:
                    new |= triple
        good |= new
        missing.append(len(needed-good))
    assert len(needed)==66 and missing==[25,9,3,0]
    print("Closure on", len(needed), "vertices, missing by round", missing)
    return source


def heat_cost(source):
    # Coefficients at times 1,2,4,8,16,32 for the purity-ratio identity.
    coeff = [sum(v for j in range(4) for h,v in enumerate((2,-3,1))
                 if j+h==i) for i in range(6)]
    assert coeff == [2, -1, 0, 0, -2, 1]
    ratios = []
    for b in [F(1), F(2), F(4), F(8), F(16), F(33,2), F(32)]:
        z = [max(2**j-b,0) for j in range(6)]
        cs = [2*z[j]-3*z[j+1]+z[j+2] for j in range(4)]
        assert min(cs)>=0
        total = sum(cs)
        jensen = F(z[0]+z[-1],2)-max(F(33,2)-b,0)
        assert 2*jensen <= total <= 4*jensen
        assert sum(c*x for c,x in zip(cs,source)) <= F(8,3)*total
        if jensen:
            ratios.append(total/jensen)
    assert ratios == [4, F(8,3), F(16,7), F(32,15), 2]
    print("D/J at knots", *(str(x) for x in ratios))


def stability():
    assert 9*2**17 <= 2**21
    assert 4*max(F(5**3,2), 2*5**2) == 250
    assert 4*3**3 == 108
    assert 4000 + sum(5**i for i in range(4)) < 2**13
    assert 2**13*2**21 + 6*108*2**17 <= 2**35
    q = 2**35
    for _ in range(3):
        q = 5*q+8000
    assert q <= 2**43 and 2**43*(16+3) < 2**48
    assert 1-sum(F(1,x*x) for x in (4,8,32)) == F(943,1024)
    assert (32**4)//(4*8*32)==1024
    # Upper / lower near-extremum windows and their discounted future weights.
    for n in (-73,7):
        b = n-7
        assert (b,b+80) in ((-80,0),(0,80))
        assert (b+80)-n-9 == 64
    assert 2*F(1,2**64)==F(1,2**63)
    assert 6+73*32+2**48*(160*32+64*F(1,2**63)) <= 2**61
    assert F(2**61,1)/(1-F(2,2**15)) <= 2**62
    assert 2*2**62+64 <= 2**64
    assert 18*2**64 <= 2**69
    assert 2**48*2**69+2**62 <= 2**118
    print("Dyadic grid and extrema, log error factor at most 2^118")


def contraction():
    assert 2**119*EPS == F(1,2**73)
    v = lambda x: 2*x-x*x
    l = F(19,25)
    a = v(l**16)
    c = v(l)-a
    assert F(917,1000)<c<1-a
    assert c/a>F(9,10) and c/(1-a)>F(9,10)
    assert 3/(1-3*EPS) < 6 and 5/(1-2*EPS)<10
    assert 10*F(8,3)<32
    # Exact identities by polynomial interpolation (degrees at most four).
    for j in range(33):
        p = F(j,16)
        assert p*(p-1)**2*(p+2)==2*p-3*p**2+p**4
        assert ((p-1)-F(3,4)*(p**2-1)+F(1,8)*(p**4-1)
                == F(1,8)*(p-1)**3*(p+3))
        if p<=F(1,2):
            assert 0<=p-F(3,4)*p**2+F(1,8)*p**4<=p
    assert F(6,1)/F(5,4)<5 and 32*F(1,2**16)<1
    assert F(5,2**16) < F(1,100)**2
    assert 28*(1+F(1,100))**6 < 32
    assert max(8*13,8+160+12)<256
    assert 256**3*F(1,2**64) < F(1,2**16)
    assert 2**24+9<2**25 and (2**25)**2*12 <= (2**27)**2
    assert F(5,8)**2*5**3<8**2 and 2**27+8<2**28
    assert F(7,8)+F(2**28,2**32)<1
    assert 65536*3**3 < 2**25
    # Enumerate the minimum-coordinate rule and every possible factor-eight case.
    for key in product((1,2,4),repeat=4):
        t = min(key)
        rest = list(key)
        rest.remove(t)
        for u in (t,2*t,4*t):
            assert {F(x,t) for x in rest+[u]} <= {1,2,4}
        assert {2*F(x,t) for x in rest} <= {2,4,8}
    for key in product((1,2,4,8),repeat=4):
        if 1 in key and 8 in key:
            assert key.count(8)<=3
            for u in (1,2,4):
                rest = list(key)
                rest.remove(8)
                rest.append(u)
                assert min(rest)==1 and rest.count(8)==key.count(8)-1
    print("Integer barrier > 917/1000, limsup trace error <= 2^-73, contraction passes")


def short_circle():
    # Sorted index quadruples for G_n(16), G_n(32), f_n(16) and the seam upper bound.
    assert sorted((16,2,4,8)) == [2,4,8,16]
    assert sorted((32,2,4,8)) == sorted((2,4,8,32))
    assert sorted((16,4,8,32)) == [4,8,16,32]
    assert sorted((2,16,4,8)) == [2,4,8,16]
    lam = F(14,15)
    for j in range(6):
        p,p1,p2,s,t,b = [F(i==j) for i in range(6)]
        q, q1 = (16*p-p1)/15, (16*p1-p2)/15
        beta = t-(31*p1-16*p)/15
        gamma = (14*s+p2)/15-t
        assert q1-q == lam*(s-p1)-beta-gamma
        assert 2*s-t == q+2*(s-p1)-beta
        assert q+lam*b-q1 == lam*(b-s+p1)+beta+gamma
    for j in range(5):
        z = [F(i==j) for i in range(5)]
        c = [2*z[k]-3*z[k+1]+z[k+2] for k in range(3)]
        assert (14*z[0]+z[4])/15-z[1] == (7*c[0]+3*c[1]+c[2])/15
    for b in [F(1), F(3,2), F(2), F(4)]:
        z = [max(F(t)-b,0) for t in (1,F(3,2),2,4)]
        assert 4*((z[0]+z[2])/2-z[1]) <= 2*z[0]-3*z[2]+z[3]
    print("One-circle functional, exact drift", lam, "critical product exponent", 1/lam)


def polynomial_check():
    # P(z) = 15 (4 (1+z^16) A(z) - C(z)), cf. ONE (27).
    a = {16:1,2:-15,1:14}
    c15 = {32:15,16:-31,1:16}
    p = [60*(a.get(i,0)+a.get(i-16,0))-c15.get(i,0) for i in range(33)]
    assert p[0]==0
    q = []
    for x in p[1:]:
        q.append(x+(2*q[-1] if q else 0)-(q[-2] if len(q)>1 else 0))
    assert q[-2:]==[0,0]
    q = q[:-2]
    assert len(q)==30
    assert all(p[i] == sum(q[j]*factor for j in range(30)
                            for h,factor in ((1,1),(2,-2),(3,1)) if j+h==i)
               for i in range(33))
    # Transform [0,1] by z=y/(1+y), and [1,infty) by z=1+y.
    left = [sum(q[j]*comb(29-j,i-j) for j in range(i+1)) for i in range(30)]
    right = [sum(q[j]*comb(j,i) for j in range(i,30)) for i in range(30)]
    assert (min(left),min(right))==(824,45)
    print("Polynomial quotient, degree 29, positive transformed minima", min(left), min(right))


def localized():
    # Boundary indices for (30)-(31), with a=0. Test a selection of window lengths.
    for K in (24,40,80,128):
        b = 4*K+128
        for j in range(5+K+21, b-K-20):
            for c in (j-K,j):
                n = c+7
                assert 12<=n<=b-12 and n-7>=5 and n+6<b-4
                assert b-4-1+3<=b-1
                assert c<=j<=c+K and n<=j+7
                for s in (0,1,17,b-c-K-1):
                    i=c+K+s
                    assert n-i==7-K-s and abs(i+1-j)<=K+s+1
    # The two loss indices in (28) range independently. Each retained step
    # belongs to one unit interval in the accumulated defect T.
    cumulative = [F(0)]
    defect = [F(0)]
    for i in range(1,201):
        cumulative.append(cumulative[-1]+F(1,i)+(7 if i%19==0 else 0))
        defect.append(defect[-1]+F(1,i+1)+(3 if i%23==0 else 0))
    bins = {}
    for i in range(len(cumulative)):
        k,j=int(cumulative[i]),int(defect[i])
        assert 10+F(14,15)*cumulative[i]-defect[i]>0
        bins.setdefault((k,j),[]).append(i)
    sums = {}
    for (k,j),ii in bins.items():
        assert len(ii)==ii[-1]-ii[0]+1
        sums[j] = sums.get(j,0)+defect[ii[-1]]-defect[ii[0]]
    assert all(0<=v<=1 for v in sums.values())
    print("Finite pressure windows and both monotone indices,", len(bins), "nonempty bins")


def negative_control():
    # Strictly positive stochastic two-point semigroup, eigenvalues 1 and 2^-t.
    # Take the trivial translation action. Sector positivity alone cannot imply (5).
    def value(t):
        p = F(1,2)**t
        assert (1-p)/2>0
        return (1+p)**2/(1+p**2)
    assert value(1)==F(9,5)>value(16)
    # A strict upper bound on the middle value suffices, since 16 < 33/2.
    assert (1+F(1,2))*(1+F(1,2)**32)>(1+F(1,2)**16)**2
    print("Trivial-marker control, X = 9/5 > Y =", value(16), "so (5) fails")


def documents():
    tags = []
    for file in ("README.md","SERIES.md","GRID.md","SMALL.md","ONE.md","LOCAL.md"):
        body = (HERE/file).read_text(encoding="utf-8")
        for a,b in ((r"\(",r"\)"), (r"\[",r"\]"), ("{","}")):
            assert body.count(a)==body.count(b), file
        for link in findall(r"\]\(([^)]+\.md)\)",body):
            assert (HERE/link).is_file(), link
        tags.extend(map(int,findall(r"\\tag\{(\d+)\}",body)))
    assert tags == list(range(1,32))
    print("Six documents, 31 consecutive equation labels and local links")


if __name__ == "__main__":
    axes()
    circles()
    odd_pairs()
    heat_cost(source_and_grid())
    stability()
    contraction()
    short_circle()
    polynomial_check()
    localized()
    negative_control()
    documents()
