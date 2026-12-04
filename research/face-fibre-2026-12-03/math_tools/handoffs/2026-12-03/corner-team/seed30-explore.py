"""Exact finite checks for seed30-explore.md. Standard library, no writes."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial as fac, isqrt, prod


def add(p, q, scale=1):
    z = [Q(0)] * max(len(p), len(q))
    for j, a in enumerate(p):
        z[j] += a
    for j, a in enumerate(q):
        z[j] += scale*a
    return z


def mul(p, q):
    z = [Q(0)] * (len(p)+len(q)-1)
    for j, a in enumerate(p):
        for k, b in enumerate(q):
            z[j+k] += a*b
    return z


def chi(n):
    p, q = [Q(1)], [Q(0), Q(2)]
    for _ in range(n):
        p, q = q, add([0]+[2*x for x in q], p, -1)
    return p


def mean(p, haar):
    return sum(p[2*i]*Q(comb(2*i, i), 4**i*(i+1 if haar else 1))
               for i in range((len(p)+1)//2))


def both_means():
    count = 0
    for q in (2, 6, 12, 14, 20, 32, 224, 284):
        h = chi(q)
        assert mean(h, False) == 1 and mean(h, True) == 0
        for g0 in ([1, 3, 1], chi(5), chi(8), [7, -3, 0, 5, 2]):
            g1 = add(g0, [mean(g0, True)], -1)
            g = add(g1, h, -mean(g1, False))
            assert mean(g, False) == 0 == mean(g, True)
            assert any(g)
            count += 1
    for q in (2, 4, 11):
        row = {q: Q(1)}
        for i in range(15):
            assert sum(row.values()) <= 1
            assert min(row) >= max(0, q-i) and max(row) <= q+i
            poly, nxt = [], {}
            for j, weight in row.items():
                assert weight >= 0
                poly = add(poly, chi(j), weight)
                for v in (j-1, j+1):
                    if v >= 0:
                        nxt[v] = nxt.get(v, Q(0)) + weight/2
            assert poly == [0]*i + chi(q)
            row = nxt
    return count


def ceil_root(x, d):
    assert d in (2, 4) and x > 0
    i = isqrt(int(x))
    if d == 4:
        i = isqrt(i)
    ans = i + int(i**d < x)
    assert (ans-1)**d < x <= ans**d
    return ans


@lru_cache(None)
def contact_order(m, b, D, U0, delta0):
    a = Q(5*b, 2)
    lo = (5*b+1)//2

    @lru_cache(None)
    def deleted(u):
        return (u+1)*(a**u/fac(u+1))**4

    @lru_cache(None)
    def exp_term(k):
        return Q(b**k, fac(k))

    goal = delta0/(4*U0)
    q = 2
    while True:
        for k in range(6*b, q-m-lo+1):
            u = q-k-m
            late = 2*3**b*(2+D)*(q+k+1)**(m+1)*exp_term(k)
            if late > goal:
                continue
            early = 3**(2*b)*(2+D*(1+Q(q+k, 2))**m)*deleted(u)
            if early+late <= goal:
                assert deleted(u+1) < deleted(u)
                assert Q(b, k+1)*(1+Q(1, q+k+1))**(m+1) <= Q(1, 2)
                assert 2*U0*(early+late) <= delta0/2
                return q, k
        q += 2


def budgets(m, b, T):
    """Use rational upper costs for both source choices, including (6)."""
    assert m in (1, 12) and b >= 2
    D = Q(1) if m == 1 else 1+Q(3**12, 44)
    cm, off, a = 2**m*fac(m), Q(1, 2 if m == 1 else 88), Q(5*b, 2)
    delta0 = Q(1, 16*3**b)
    M = 0
    while 16*(5*a**4)**(M+1) > fac(M+1)**3 or 10*a**4 > (M+2)**3:
        M += 1
    A = (1+M+m)**m*sum(5**i*fac(i)*3**(i+m) for i in range(M+1))/off
    U0 = 3**b*A
    coeff = (2+3**(3*b)*D*cm)*2*cm
    J = 4*b-2
    while coeff*A*(2*b)**(J+1) > delta0*fac(J+1):
        J += 1
    if b == 3:
        assert M == 66 and J == (174 if m == 1 else 211)

    q, k = contact_order(m, b, D, U0, delta0)
    r, u = max(M+m+J, q), 2*U0*(1+3**q)
    if b == 3:
        assert (q, k, r) == ((224, 147, 241) if m == 1 else (284, 182, 289))

    def cost(degree, size):
        return 3**(4*b)*size*prod(1+2*(2*i+5*b)**2+3*(2*i+5*b)
                                   for i in range((degree+1)//2))

    mf, my, delta = cost(m, D), cost(r, u)*cost(1, 1), delta0/2
    if m == 1:
        gamma, N, a0 = Q(1, 36), Q(319, 4), Q(5, 2)
    else:
        gamma, a0 = Q(1, 15246), Q(235, 22)
        N = 12*Q(47, 11)**2 + (2*222**12)**2*sum(
            Q(16**k*(fac(48)//fac(48-k))**2, fac(k)*2**(k-2))
            for k in range(2, 49))
    rho = gamma/(N-gamma)
    lam = gamma**4*(1-rho**4)*rho**(4*T)/(2*a0**6)
    R = ceil_root(64*N**2/(gamma*lam), 2)
    lam_big_sq = 1/gamma+2/lam
    n = ceil_root((80*mf*my*N/delta)**2*lam_big_sq/lam, 4)
    # Squared errors after division by X^2 in (4) and (5).
    assert (2*N/R)**2/(2*lam*gamma) <= Q(1, 32)
    assert (10*mf*my/n**2)**2*N**2*lam_big_sq/(2*lam) <= delta**2/128
    assert (delta**2/128)/(N**2/(2*lam)) == delta**2*lam/(64*N**2)
    return dict(m=m, B=b, T=T, q=q, k=k, degree=r, R_bits=R.bit_length(),
                n_bits=n.bit_length())


def filters():
    p, t = [Q(1)], [Q(1), Q(-2)]
    a, b = 1, 3
    for n in range(1, 48):
        q = [-v/(2*n*n) for v in t[1:]]
        assert q[0] == 1
        assert sum(map(abs, q)) == Q(b-1, 2*n*n) <= 6**n
        a, b = b, 6*b-a
        p, t = t, add(mul([2, -4], t), p, -1)


def solve(mat, rhs):
    a = [u[:] + [v] for u, v in zip(mat, rhs)]
    for j, row in enumerate(a):
        assert row[j] > 0
        a[j] = [v/row[j] for v in row]
        for i in range(len(a)):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def two_columns():
    # A finite covariance example with exchange symmetry. The positive and
    # negative positions are paired, so each dot product needs a factor two.
    nodes = (Q(1, 5), Q(1, 3), Q(1, 2), Q(3, 5))
    def C(t, x):
        return sum(z**(abs(t)+abs(x)) for z in nodes)/len(nodes)
    def det(a):
        return a[0][0]*a[1][1]-a[0][1]*a[1][0]
    h, times, R = 2, (1, 3), 5
    xlist = range(1, 17)
    D = [[C(0, x-y)-C(0, x+y) for y in xlist] for x in xlist]
    ell = [[Q(x == h+j, 2) for x in xlist] for j in times]
    full = [[dot(row, e) for row in D] for e in ell]
    b = [[v if x <= h+max(times)+R else Q(0)
          for x, v in zip(xlist, col)] for col in full]
    for i, j in enumerate(times):
        for x, val in zip(xlist, full[i]):
            # The raw constant cancels in (1). Work here in units beta^2=1.
            assert 2*val == (17+C(0, x-h-j))-(17+C(0, x+h+j))
    rhs = [[C(j, x-h)-C(j, x+h) for x in xlist] for j in times]
    c = [solve(D, u) for u in rhs]
    A = [[2*(C(i+j, 0)-C(i+j, 2*h)) for j in times] for i in times]
    assert det(A) > 0
    for i in range(2):
        for j in range(2):
            assert 2*dot(full[i], c[j]) == 2*dot(ell[i], rhs[j]) == A[i][j]/2
    H = [[dot(b[i], c[j])+dot(b[j], c[i]) for j in range(2)] for i in range(2)]
    # Keep the entire 2x2 matrix. This checks all real and complex directions.
    rem = [[H[i][j]-A[i][j]/4 for j in range(2)] for i in range(2)]
    assert rem[0][0] > 0 and det(rem) > 0
    old = [[2*dot(c[i], rhs[j]) for j in range(2)] for i in range(2)]
    res = [[A[i][j]-old[i][j] for j in range(2)] for i in range(2)]
    assert res[0][0] > 0 and det(res) > 0
    for p in ((1, 0), (0, 1), (1, -5), (-2, 9)):
        lin = lambda a: [p[0]*x+p[1]*y for x, y in zip(*a)]
        tail = [x-y for x, y in zip(lin(full), lin(b))]
        assert dot(tail, tail) <= (Q(2*4, R))**2*dot(lin(ell), lin(ell))


def geometry_and_counterexample():
    for parity in (0, 1):
        xs = [x for x in range(-5, 6) if x%2 == parity]
        # t=0, all selected links point along z. A common plaquette would
        # require equal z and nearest neighbours in x or y.
        links = {(x, 0, z) for x in xs for z in (0, 2)}
        for x, y, z in links:
            assert (x+1, y, z) not in links and (x, y+1, z) not in links
        for x in range(-5, 6):
            for j in range(13):
                edges = {(x, y, z) for y in (j, j+1) for z in (0, 2)}
                assert len(edges & links) == 2*int(j == 0 and x in xs)
    w, g = (1, 1, 0), (0, 1, 1)
    assert dot(w[1:], g[1:]) == dot(g[2:], g[2:]) == 1
    assert dot(w[2:], g[2:]) == 0


if __name__ == "__main__":
    print("two zero means", both_means())
    filters()
    two_columns()
    geometry_and_counterexample()
    print("filters, odd covariance, dense two-column forms, geometry and counterexample OK")
    for m in (1, 12):
        for T in (2, 5):
            print(budgets(m, 3, T))
