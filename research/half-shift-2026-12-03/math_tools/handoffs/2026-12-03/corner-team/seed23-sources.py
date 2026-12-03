"""Exact finite transfer and prefix tests. Standard library, no file writes."""
from fractions import Fraction as F
from itertools import permutations, product
from math import log, sqrt

S = list(product((-1, 1), repeat=2))
R = range(4)
a, b, c = F(1, 3), F(1, 6), F(1, 16)
T = [[(1 + a*(x+y)*(u+v)/2 + b*(x-y)*(u-v)/2 + c*x*y*u*v)/4
      for u, v in S] for x, y in S]
assert min(map(min, T)) > 0 and all(sum(row) == 1 for row in T)
K = [[[F(i == j) for j in R] for i in R]]
for _ in range(12):
    K.append([[sum(K[-1][i][k]*T[k][j] for k in R) for j in R] for i in R])
states = [S[i]+S[j] for i, j in product(R, repeat=2)]
V = [x + F(y, 2) + F(x*y, 3) + F(1, 7) for x, y in S]
EPS = F(1, 8)


def dot(w, u, v):
    return sum(p*x*y for p, x, y in zip(w, u, v))


def project(w, z, which):
    tags = [tuple(y[i] for i in which) for y in states]
    weight, acc = {}, {}
    for t, p, x in zip(tags, w, z):
        weight[t] = weight.get(t, 0) + p
        acc[t] = acc.get(t, 0) + p*x
    return [acc[t]/weight[t] for t in tags]


def diff(x, y):
    return [i-j for i, j in zip(x, y)]


def costs(rows):
    h = sum(abs(x) for x, g, z in rows)
    d = sum(x*x/(g+EPS*z) for x, g, z in rows)
    return h, d


def one_circle(m):
    n = 2*m
    norm = sum(K[n][i][i] for i in R)
    w = [K[m][i][j]**2/norm for i, j in product(R, repeat=2)]
    assert sum(w) == 1
    C = [sum(K[k][i][j]*K[n-k][j][i]*V[i]*V[j]
             for i, j in product(R, repeat=2))/norm for k in range(n+1)]
    M = [[sum(K[k][i][h]*V[h]*K[m-k][h][j] for h in R)/K[m][i][j]
          for i, j in product(R, repeat=2)] for k in range(m+1)]
    tables = [{p: project(w, z, p) for l in range(5)
               for p in permutations(R, l) if tuple(sorted(p)) == p} for z in M]
    mu = tables[0][()][0]
    cnt = label = losses = 0
    for t in range(1, m-1):
        for r in range(1, m-t):
            for s in (1, 2):
                mix = C[t+s] - C[t+s+r]
                U = C[2*t]-2*C[2*t+r]+C[2*t+2*r]
                G = C[2*s]-mu*mu
                for order in permutations(R):
                    old = ()
                    rows = []
                    vs = []
                    for j in order:
                        new = tuple(sorted(old+(j,)))
                        da = diff(diff(tables[t][new], tables[t+r][new]),
                                  diff(tables[t][old], tables[t+r][old]))
                        db = diff(tables[s][new], tables[s][old])
                        g, u, x = dot(w, db, db), dot(w, da, da), dot(w, da, db)
                        assert x*x <= g*u
                        rows.append((x, g, F(j+1, 10)))
                        vs.append(u)
                        if order == (0, 1, 2, 3) and s == 1:
                            # Binary label with bounded signal t0*(V_t - V_(t+r)).
                            t0 = F(1, 16)
                            def entropy(p, hell):
                                z = [float(t0*y) for y in diff(tables[t][p], tables[t+r][p])]
                                assert max(map(abs, z)) < .25
                                def f(y):
                                    if hell:
                                        return 1 - sqrt(1-y*y)
                                    return ((1+y)*log(1+y) + (1-y)*log(1-y))/2
                                return sum(float(pr)*f(y) for pr, y in zip(w, z))
                            for hell in (False, True):
                                e = entropy(new, hell)-entropy(old, hell)
                                lo = float(t0*t0*u/2)
                                hi = lo/(1-1/16)**(1.5 if hell else 1.)
                                assert lo-2e-15 <= e <= hi+2e-15
                                label += 1
                        old = new
                    assert sum(x for x, g, z in rows) == mix
                    assert sum(g for x, g, z in rows) == G and sum(vs) == U
                    h, d = costs(rows)
                    assert mix*mix <= h*h <= U*G
                    assert mix*mix <= (G+EPS)*d and d <= U
                    merged = [tuple(map(sum, zip(*rows[i:i+2]))) for i in (0, 2)]
                    h0, d0 = costs(merged)
                    assert h0 <= h and d0 <= d
                    first = sum(x for x, g, z in rows[:2])
                    tail = sum(g for x, g, z in rows[2:])
                    assert (mix-first)**2 <= tail*sum(vs[2:])
                    theta = 1-tail/G
                    assert (first-theta*mix)**2 <= (U*G-mix**2)*theta*(1-theta)
                    if order[:2] == (0, 1) and first != mix:
                        losses += 1
                    cnt += 1
    return cnt, label, losses


def check_link():
    # A positive binary conditional density R. The outer atom is the environment.
    w = [F(1, 6), F(1, 3), F(1, 2)]
    z = [F(1), F(-3), F(2)]
    q = [F(1, 5), F(1, 2), F(4, 5)]
    pairs = list(product(range(3), repeat=2))
    g = whole = upper = F(0)
    for kernel in (q, [1-v for v in q]):
        p = sum(a*x for a, x in zip(w, kernel))
        m = sum(a*x for a, x in zip(w, z))
        s = dot(w, kernel, z)
        exact = s-m*p
        cross = [w[i]*w[j]*(z[i]-z[j])*(kernel[i]-kernel[j])/2 for i, j in pairs]
        assert sum(cross) == exact
        # Two independent pairs in the numerator. A fifth copy in the inverse.
        val = sum(x*y for x, y in product(cross, repeat=2))
        g += val/p
        whole += p*(s/p-m)**2
        upper += val*sum(a/x for a, x in zip(w, kernel))
    assert g == whole < upper
    return g, upper


def angles():
    # Mixture with support approaching 1 plus an isolated point below 1.
    # Here the differences use r=1 and the continuous component has uniform law.
    m = lambda j: F(2, (j+1)*(j+2)*(j+3)) + F(1, 2**(j+2))
    prod_rho = F(1)
    for n in range(1, 81):
        q = m(2*n-1)**2/(m(2*n-2)*m(2*n))
        assert 0 < q <= 1
        prod_rho *= q
        assert prod_rho >= (m(1)/m(0))*(m(2*n-1)/m(2*n))
    return 80


def nested_projections():
    # mu=(1-x)^2 dx. R_j f=2^-j/(j+1)^2 int_0^b (x-c) f(x) dx.
    # The density of this functional w.r.t. mu is bounded by 2^-j.
    # Thus the direct sum over j=1,2,... is contractive.
    ntest = 0
    for n in range(1, 49):
        u = v = k = F(0)
        for j in range(1, 13):
            top = F(j, j+1)
            delay = 3*j
            z = top*F(delay+1, delay+2)
            scale = F(1, 2**j*(j+1)**2)

            def moment(l):
                y = scale*(top**(l+2)/(l+2)-z*top**(l+1)/(l+1))
                assert y == scale*top**(l+2)*(l-delay)/((l+1)*(l+2)*(delay+2))
                assert (y == 0) == (l == delay)
                return y

            a0, a1 = moment(n-1), moment(n)
            u += a1*a1
            v += a0*a0
            k += abs(a1*a0)
            assert k*k <= u*v
            assert u <= top**(2*n)/3 and v <= top**(2*n-2)/3
            assert k <= top**(2*n-1)/3
            ntest += 1
    return ntest


def falsifiers():
    # The first raw spin misses the other coordinate of a propagated test.
    Bx, By = (a+b)/2, (a-b)/2
    Ax, Ay = (a*(1-a)+b*(1-b))/2, (a*(1-a)-b*(1-b))/2
    assert (Ax*Bx, Ay*By) == (F(13, 288), F(1, 288))
    lam = F(1, 2)
    C = lambda j: (lam**j+lam**(6-j))/(1+lam**6)
    assert C(2) == C(4) and lam**2-lam**4 == F(3, 16)
    purity = (1+lam**12)/(1+lam**6)**2
    assert purity**2 < F(94636, 100000) < purity
    return purity


if __name__ == "__main__":
    checks = [one_circle(m) for m in (4, 5, 6)]
    print("tables, binary curvature checks, missed second walls =", tuple(map(sum, zip(*checks))))
    print("one-link energy, five-copy upper =", tuple(map(str, check_link())))
    print("spectral angle products =", angles())
    print("nested projection rows =", nested_projections())
    p = falsifiers()
    print("one-factor and two-factor purities =", str(p), str(p*p))
