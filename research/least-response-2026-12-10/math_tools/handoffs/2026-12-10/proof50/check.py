"""Exact rational audit of the two-face reflection bound. No files are written."""
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "2026-12-04" / "zero-mode-strip" / "report.json"
CURRENT = ROOT / "2026-12-10" / "sample50" / "report.json"
SCALE = 10**36


def up(x):
    assert x >= 0
    return Q(1 + isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)


def down(x):
    return up(x) - Q(1, SCALE)


def angle(x, h, c):
    """Lower bound for sin^2(asin sqrt(x/c) - asin sqrt(h/c)), clipped."""
    if h >= x:
        return Q(0)
    assert 0 <= h < x <= c
    return ((x-h) / (up(x*(c-h)) + up(h*(c-x))))**2


def audit(L, d, fresh=False):
    # Read the reported binary64 endpoints just as in zero-mode-strip/exact.py.
    F = lambda x: Q.from_float(float(x))
    if fresh:
        def flatten(field):
            return [(m[0][0],m[0][1],m[1][1]) for m in d[field]]
        mu, wid = map(flatten, ("gram_means_A_C_K", "gram_widths_A_C_K"))
        radius, label = Q("4.827606"), "radius_6d"
    else:
        mu, wid = d["gram_means_A_global_cut"], d["gram_widths_A_global_cut"]
        radius, label = Q("4.105850"), "hotelling_radius"
    assert abs(F(d[label]) - radius) < Q("1e-14")
    n, r, z = ((8, Q(".420"), Q(".898")) if L == 4
               else (6, Q(".256"), Q(".797")))
    def tail(k):
        return r**(k//n) * z**(k%n)
    # Vacuum PM response uses the UNsubtracted central reader.
    pad = (1+fresh)*Q("1e-9") + 4 * L**3 * (tail(282) + tail(288))
    assert pad < Q("1.022e-9") + fresh*Q("1e-9")
    def interval(j, sign, ray=(1, 0)):
        a, b = ray
        v = (a*a, 2*a*b, b*b)
        return sum(w*F(u) + sign*abs(w)*(F(e)+Q("1e-16"))
                   for w, u, e in zip(v, mu[j], wid[j]))
    def response(ray, source):
        v = [a*b for a in ray for b in source]
        m = [F(x) for row in d["response_work"] for x in row]
        cov = d["covariance_of_mean"]
        variance = sum(u*v[j]*F(cov[i][j]) for i, u in enumerate(v)
                       for j in range(4))
        error = pad * sum(abs(w)*c for w, c in zip(v, [1, Q(75,64)]*2))
        return max(0, sum(a*b for a,b in zip(v,m)) - radius*up(variance)
                   - error - Q("1e-15"))
    R, A = response((1,0), (1,0)), interval(0,1)
    C, K = interval(1,1), interval(2,-1)
    X = R**2/(L*A)
    E = 8 * (2*L)**2 * tail(192)
    H = (C - K)/(L-1) + E
    B = (C + (L-2)*E)/2
    assert 0 < H < X < C/L
    # For V <= target the envelope increases up to the permitted old cost.
    target, eg, zg = map(Q, {
        (False,4): (".13933", ".83606", ".30101"),
        (False,6): (".11532", ".78658", ".38130"),
        (True,4): (".13922", ".83625", ".30069"),
        (True,6): (".11798", ".78170", ".38895"),
    }[fresh,L])
    b = Q(L,2)
    assert B > b*H
    assert (1-target)*(B-b*H) > target*b*b*H
    assert target < 1 - H/(B-(b-1)*H)
    assert up(H*(1-target)) + up((B-b*H)*target) < down(X)
    gain = angle(X,H,C/L)
    e = up(1-gain)
    assert e < eg and gain > zg
    print(f"L={L} PM  R-={float(R):.12g}  A+={float(A):.12g}  "
          f"C+={float(C):.12g}  K-={float(K):.12g}  E+={float(E):.12g}")
    print(f"  X-={float(X):.12g}  H+={float(H):.12g}  V/A>{float(target)}  "
          f"zero-mode gain >= {float(gain):.10g}  e/alpha <= {float(e):.10g}")
    if L == 6 and not fresh:
        ray = tuple(Q(str(t)) for t in d["ends"]["96"]["directions"]["fstar"]["cost_direction"])
        rstar = response(ray, (Q(1,256), 1))
        astar = interval(0,1,(0,1))
        xstar = rstar**2/(L*astar)
        hstar = ((interval(1,1,ray)-interval(2,-1,ray))/(L-1)
                 + E*sum(abs(a) for a in ray)**2)
        assert 0 < xstar < Q("2e-11") < Q(".00029") < hstar
        print(f"  fstar  X-={float(xstar):.10g}  H+={float(hstar):.10g}  "
              "reflection test inconclusive")


def solve(a,b):
    """Exact elimination on a positive definite matrix, with a single RHS."""
    v = [list(row)+[u] for row,u in zip(a,b)]
    for i,row in enumerate(v):
        assert row[i] > 0
        row[:] = [u/row[i] for u in row]
        for j,other in enumerate(v):
            if i != j:
                other[:] = [u-other[i]*w for u,w in zip(other,row)]
    return [row[-1] for row in v]


def add(a,b,t=1):
    return [[x+t*y for x,y in zip(r,s)] for r,s in zip(a,b)]


def pd(a):
    assert a == list(map(list,zip(*a)))
    solve(a, [Q(0)]*len(a))


def spatial_witness(L, d):
    """The measured new rank-one witnesses admit a positive spatial model."""
    mat = lambda m: [[Q(x) for x in row] for row in m]
    A,C,K = map(mat,d["gram_means_A_C_K"])
    W,WC,_ = map(mat,d["gram_widths_A_C_K"])
    if L == 6:
        A[1][1] += W[1][1]/2
    sh = Q(1,10000)
    def det3(m):
        (a,b,c),(_,d,e),(_,_,f) = m
        return a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b
    D0 = add(C,K,-1)
    assert det3(D0)<0
    for i in range(3):
        assert sh < WC[i][i]
        C[i][i] += sh
    D = add(C,K,-1)
    pd(D)
    pd(add(K,C,-Q(1,L)))
    # An explicit cyclic Ising realization with independent contact noise.
    t = Q(1,2)
    spin = lambda j: (t**(j%L)+t**(L-j%L))/(1+t**L)
    h = [(spin(j-1)+2*spin(j)+spin(j+1))/4 for j in range(L)]
    H = sum(h[1:])
    assert H>0 and h[0]/H == (1-t)*(1+t**(L-1))/((1+t)*(1-t**(L-1)))
    pd(add(K,D,-h[0]/H))
    cov = mat(d["covariance_of_mean"])
    mu = [Q(t) for row in d["response_work"] for t in row]
    pd(cov)
    def apply(t, v):
        return [t*v[2*i]+v[2*i+1] for i in range(3)]
    def sandwich(t):
        return [apply(t,[t*x+y for x,y in zip(cov[2*i],cov[2*i+1])])
                for i in range(3)]
    frozen = Q(d["singular"]["frozen"]["work_slope"])
    for name in ("frozen","nearest"):
        t = Q(d["singular"][name]["work_slope"])
        z = solve(sandwich(t),apply(t,mu))
        loss = [sum(a*b for a,b in zip(apply(t,r),z)) for r in cov]
        g = [a-b for a,b in zip(mu,loss)]
        assert apply(t,g)==[0,0,0] and g[0]
        for x,a,cap in [(loss,cov,"4.827606"),
                        (apply(frozen,loss),sandwich(frozen),"3.712893")]:
            assert sum(u*v for u,v in zip(x,solve(a,x))) < Q(cap)**2
        R = [[g[i],g[i+1]+g[i]/256] for i in range(0,6,2)]
        joint = [r+s for r,s in zip(C,R)] + [list(r)+s for r,s in zip(zip(*R),A)]
        pd(joint)
    print(f"  L={L} det(C-K)={float(det3(D0)):.12g} before correction; "
          "C+I/10000, both rank-one witnesses and spatial model verified")


def geometry():
    # Every nonincreasing distance profile is a positive combination of prefixes.
    for m in range(2, 81):
        L = 2*m
        for k in {max(2, m-1), m}:
            counts = [0]*(m+1)
            for j in range(k):
                for i in range(k):
                    d = 1+i+j
                    counts[min(d,L-d)] += 1
            assert counts[0] == 0 and sum(counts) == k*k
            for j in range(1,m+1):
                assert (L-1)*sum(counts[1:j+1]) <= min(2*j,L-1)*k*k
        if L in (4,6):
            for j in range(1,m+1):
                c = lambda d: int(min(d,L-d) <= j)
                D = sum(c(d) for d in range(1,L))
                H = Q(c(1)+2*c(2)+c(3),4)
                assert c(1)+(L-2)*H == D
                assert H*(L-1) <= D
    # A fixed two-gap reader does not inherit the half-box rule at every L.
    L, t = 8, Q(1,2)
    profile = lambda d: t**(d-1)+t**(L-d-1)
    H = (profile(1)+2*profile(2)+profile(3))/4
    D = sum(profile(d) for d in range(1,L))
    assert (L-1)*H > D
    print(f"L=8 positive-transfer countercheck H/D={H/D} > 1/7")


if __name__ == "__main__":
    geometry()
    for fresh,path in enumerate((REPORT,CURRENT)):
        report = json.loads(path.read_text())
        print(path.parent.name)
        for side in (4,6):
            audit(side, report[str(side)], bool(fresh))
            if fresh:
                spatial_witness(side, report[str(side)])
