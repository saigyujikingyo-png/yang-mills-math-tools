"""Reproduce the two-circle, one-circle and spatial-cut tests in seed8-proof.md.

Standard library only. No files are read or written.
"""
from fractions import Fraction as Q
from math import exp, log, log2, pi, sqrt
from random import Random


def bad(p, M, Q0):
    return sum((p[i-1] for i in range(1, len(p)//M+1)
                if Q0*p[M*i-1] >= p[i-1]), Q(0))


def deficit_bound(ell, M, Q0):
    delta = 1-sum(ell)
    costs = []
    for i, x in enumerate(ell):
        chunk = ell[M*i:M*i+M]
        cost = sum(max(Q(0), x/Q0-y) for y in chunk) + (M-len(chunk))*x/Q0
        costs.append(cost)
    slopes = [Q(0)] + [x/y for x, y in zip(ell, costs) if y]
    return min(delta+z*delta+sum(max(Q(0), x-z*c) for x, c in zip(ell, costs))
               for z in slopes)


def spectra():
    rng = Random(4407)
    count = active = 0
    for n in range(3, 20):
        raw = sorted((rng.randrange(1, 20) for _ in range(n)), reverse=True)
        w = [Q(v, sum(raw)) for v in raw]
        for s in (2, 3, 5):
            den = sum(v**s for v in raw)
            p = [Q(v**s, den) for v in raw]
            purity = sum(t*t for t in p)
            X = sum(a*a/b for a, b in zip(p, w))
            for r in (1, (n+1)//2, n):
                W = sum(w[:r])
                assert (X*W)**s <= (r*purity)**(s-1)*sum(p[:r])
            for M in (2, 3, 5, 8):
                for R in (1, 2, 3):
                    count += 1
                    Q0 = Q(R**s)
                    q = Q(R, M)
                    eps = bad(p, M, Q0)
                    assert eps*eps <= q*X
                    r = (n+1)//2
                    W = sum(w[:r])
                    # Removing a spectral row in this diagonal check.
                    if q <= W:
                        active += 1
                        k = r*q/W
                        for cut in (0, 1, 2):
                            eta = sum(p[:cut])
                            ug = sum(t*t for t in p[cut:])
                            assert max(Q(0), eps-eta)**2 <= k*ug
                    ell = [Q(int(1000*v), 1000) for v in p[:r]]
                    assert eps <= deficit_bound(ell, M, Q0)
                    assert eps == deficit_bound(p, M, Q0)
    print("exact spectrum and deficit tests", count, "including active trimmed bounds", active)


def spike(P):
    # T^N = I + (D^(3/4)-1) aa*, a uniform. m/N=1/P, E=log(2).
    D = 2**P
    v = 2**(3*P//4)
    M = P**2
    r = D+1
    miss = D*(sqrt(v)-1)**2 / ((D+1)*(D+v))
    false = 1/(D+1)
    q = 2/M
    bound = (sqrt(miss)+(q*r*false)**0.25)**2
    eps = ((v if D >= M-1 and D >= v else 0) + max(0, r//M-1))/(D+v)
    X = (D+2**0.75)*(D+v*v/2**0.75)/(D+v)**2
    assert eps <= bound and q <= 1
    print(f"P={P}  log2 X={log2(X):.5f}  miss={miss:.6g}  eps={eps:.6g}  upper={bound:.6g}")


def z_bounds(x):
    """Haar integral 2 I_1(x)/x with a geometric bound on the positive tail."""
    term = total = Q(1)
    for j in range(1, 33):
        term *= x*x/(4*j*(j+1))
        total += term
    ratio = x*x/(4*33*34)
    assert ratio < 1
    return total, total+term*ratio/(1-ratio)


def xi_upper(x, ell_max):
    # R_j=I_{j+1}/I_j. An exact interval at level 64, then backward recurrence.
    lo, hi = Q(0), Q(1)
    bounds = {}
    for j in range(64, 0, -1):
        offset = 2*(j+1)/x
        lo, hi = 1/(offset+hi), 1/(offset+lo)
        bounds[j] = hi
    ans, acc = [], Q(1)
    scale = 10**16
    for j in range(1, ell_max+1):
        acc *= bounds[j]
        ans.append(Q(int(acc*scale)+1, scale))
    return ans


def geometry(L, w):
    """Spanning tree, disjoint conditional links, and local witness plates."""
    assert L % 2 == 0 and 2 <= w < L
    rows = L//(w+1)
    sites = [(i,j,k) for i in range(L) for j in range(L) for k in range(L)]
    parent = {site: site for site in sites}
    def root(x):
        while parent[x] != x:
            x = parent[x]
        return x
    tree = set()
    def add(i,j,k,axis):
        x = (i,j,k)
        y = list(x)
        y[axis] += 1
        y = tuple(y)
        u, v = root(x), root(y)
        assert u != v
        parent[u] = v
        tree.add((i,j,k,axis))
    for k in range(0, L, 2):
        for j in range(L):
            for i in range(L-1):
                add(i,j,k,0)
        for j in range(L-1):
            add(0,j,k,1)
    for k in range(1, L-1, 2):
        add(0,0,k,2)
    active = set()
    pairs = []
    for k in range(1, L, 2):
        for j in range(0, L, 2):
            for b in range(rows):
                x = b*(w+1)
                end = x+w if b+1 < rows else L-1
                add(x,j,k-1,2)
                add(x,j,k,1)
                for i in range(x, end):
                    for y in (j,j+1):
                        add(i,y,k,0)
                    if i < x+w:
                        active.add((i,j+(i % 2),k))
                pairs.append(((x+w,j,k,1), (x+w-1,j,k,1)))
    assert len(tree) == L**3-1 and len({root(s) for s in sites}) == 1
    assert not any(a in tree or b in tree for a,b in pairs)
    assert len(pairs) == rows*L*L//4 and len(active) == w*len(pairs)
    for i,j,k in active:
        assert (i,(j+1)%L,k) not in active and (i,j,(k+1)%L) not in active
    return len(pairs)


def finite_cut(L, beta, w):
    n = geometry(L,w)
    theta = beta/2
    cutoff = 22
    d = 2*w-1
    a, b = xi_upper(theta, cutoff), xi_upper(6*beta, cutoff)
    core = 1+sum((i+2)**2*u*v**d for i, (u,v) in enumerate(zip(a,b)))
    t = Q(d)/(6*beta)
    q = 1/(1+t+t*t/2)
    ratio = q*Q((cutoff+3)**2, (cutoff+2)**2)
    assert ratio < 1
    tail = (cutoff+2)**2*q**(cutoff+1)/(1-ratio)
    h = z_bounds(theta)[1]**2*(core+tail)/z_bounds(beta)[0]
    cap = Q(int(h*10**6)+1, 10**6)
    assert cap < 1 and n%2 == 0
    purity_bound = cap**(n//2)
    rank_for_half = int(1/(4*purity_bound))+1
    assert 4*(rank_for_half-1)*purity_bound < 1
    print(f"L={L} beta={float(beta):.6f} w={w} cells={n} "
          f"base<{float(cap):.6f} purity<{float(purity_bound):.8g} half-rank>={rank_for_half}")


def uniform_constants():
    s = 32768
    B = 512
    x = Q(s, 6*B)
    # exp(-s/(6B)) < 1/40000.
    term = total = Q(1)
    for j in range(1, 33):
        term *= x/j
        total += term
    assert total > 40000
    q = Q(1, 40000)
    assert (1+q)/(1-q)**3 < Q(100011,100000)
    u = Q(99,50)
    assert u/(4+u*u/6) > Q(2,5)
    theta = Q(1,50)
    assert 2*Q(11,100000)+10*theta**2-theta*Q(2,5) < -Q(3,1000)
    # pi < 22/7, sqrt(pi) < 1.773, sqrt(512) > 22.62.
    big = ((2*Q(1773,1000)/Q(2262,100)
            +2*Q(22,7)*Q(271,10000)
            +4*Q(1773,1000)/Q(2262,100)/8192)*Q(2829,1000)/(1-Q(3,4*B)))
    assert Q(271,10000)**2 > Q(24,s)
    assert big < Q(93,100)
    print(f"class angles s={s} cutoff={B}  large-beta bound<{float(big):.7f}  "
          f"uniform exponential rate >= .003 per cell")


if __name__ == "__main__":
    spectra()
    for P in (16, 64, 128):
        spike(P)
    finite_cut(12, Q("2.299188"), 11)
    finite_cut(24, Q("2.510363"), 11)
    for L, w in ((6, 2), (8, 2), (12, 4), (16, 5)):
        geometry(L,w)
    uniform_constants()
