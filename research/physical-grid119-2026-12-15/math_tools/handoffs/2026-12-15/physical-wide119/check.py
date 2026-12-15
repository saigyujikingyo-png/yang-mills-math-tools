"""Finite consistency checks for the two-endpoint band estimates. No external packages."""

from itertools import combinations, product
from math import asin, atan2, cos, exp, fsum, log, pi, sin, sqrt
from random import Random
from fractions import Fraction

RNG = Random(1192026)
EPS = 4e-8


def near(x, y, e=EPS):
    assert abs(x-y) <= e*(1+abs(x)+abs(y)), (x, y)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def transpose(a):
    return list(map(list, zip(*a)))


def mm(a, b):
    c = transpose(b)
    return [[dot(x, y) for y in c] for x in a]


def had(a, b):
    return [[x*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def scale(a, k):
    return [[x*k for x in row] for row in a]


def add(*mats):
    return [[sum(z) for z in zip(*rows)] for rows in zip(*mats)]


def diff(a, b):
    return add(a, scale(b, -1))


def hs(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def norm2(a):
    return hs(a, a)


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def ident(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]


def zero(n):
    return [[0.0]*n for _ in range(n)]


def sym(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def spectral(a):
    """Diagonalization by plane rotations, returning eigenvectors as separate rows."""
    n = len(a)
    d = [row[:] for row in a]
    v = ident(n)
    for _ in range(100):
        done = True
        for i, j in combinations(range(n), 2):
            p, q, r = d[i][i], d[j][j], d[i][j]
            if abs(r) <= 5e-15*(1+abs(p)+abs(q)):
                continue
            done = False
            t = atan2(2*r, q-p)/2
            c, s = cos(t), sin(t)
            d[i][i], d[j][j] = p*c*c+q*s*s-2*r*s*c, p*s*s+q*c*c+2*r*s*c
            d[i][j] = d[j][i] = 0
            for k in range(n):
                if k not in (i, j):
                    p0, q0 = d[i][k], d[j][k]
                    d[k][i] = d[i][k] = c*p0-s*q0
                    d[k][j] = d[j][k] = s*p0+c*q0
                p0, q0 = v[i][k], v[j][k]
                v[i][k], v[j][k] = c*p0-s*q0, s*p0+c*q0
        if done:
            return [(d[i][i], v[i]) for i in range(n)]
    raise AssertionError("rotation limit")


def kernel(spec, g):
    n = len(spec)
    rows = [[g(w)*x for x in v] for w, v in spec]
    return mm(transpose([v for _, v in spec]), rows)


def projector(a):
    return kernel(spectral(a), lambda w: int(w > .5))


def psi(t):
    t = min(1, max(-1, t))
    return 2/pi*(sqrt(1-t*t)+t*asin(t)-1)


def cov_data(r):
    n = len(r)
    l = [max(0, r[i][i]) for i in range(n)]
    t = sym(n, lambda i, j: min(1, max(-1, r[i][j]/sqrt(l[i]*l[j])))
            if l[i]*l[j] > 0 else 0)
    cov = sym(n, lambda i, j: sqrt(l[i]*l[j])*psi(t[i][j]))
    d = [sum(p*w*w*(1-w) for p, w in zip(l, row)) for row in t]
    T = dot(l, d)
    near(tr(cov), psi(1)*tr(r))
    assert tr(cov)-hs(r, cov)+EPS >= psi(1)*T/2
    abs_r = [[abs(x) for x in row] for row in r]
    for _ in range(5):
        z = [RNG.random() for _ in range(n)]
        lhs = sum(x*dot(row, z) for x, row in zip(z, cov))
        rhs = psi(1)*sum(dot(row, z)**2 for row in abs_r)
        assert lhs <= rhs+EPS
    return l, t, d, T, cov


def make_generator(n, step):
    """Symmetric continuous-time transfer with several scales and uneven local weights."""
    mat = zero(n)
    for i, j in combinations(range(n), 2):
        edge = (RNG.uniform(.8, 7) if i//2 == j//2 and step%4 in (1, 2) else
                RNG.uniform(.005, .16)/n)
        mat[i][j] = mat[j][i] = edge
        mat[i][i] -= edge
        mat[j][j] -= edge
    for i in range(n):
        mat[i][i] += RNG.uniform(-.65, .8)
    return mat


def bridge(n, D):
    edges = list(combinations(range(n), 2))
    a = zero(n+len(edges))
    for i in range(n):
        a[i][i] = -1
    for j, e in enumerate(edges, n):
        a[j][j] = -D
        for i in e:
            a[i][j] = a[j][i] = sqrt(D/(n-1))
    return a


class Circle:
    def __init__(self, generator, s):
        self.n = len(generator)
        self.s = s
        spec = spectral(generator)
        near(norm2(diff(generator, kernel(spec, lambda x: x))), 0)
        c = log(sum(exp(x) for x, _ in spec)/sum(exp(2*x) for x, _ in spec))
        self.spec = [(w+c, v) for w, v in spec]
        self.I = ident(self.n)
        self.P = kernel(self.spec, lambda w: int(w >= -1))
        self.U, self.B, self.J, self.V = [self.W(t) for t in [s, 1-3*s, 1-2*s, 1-s]]
        self.D = diff(self.V, self.U)
        self.X = tr(self.W(1))
        self.m = round(tr(self.P))
        self.K = 1+sum(norm2(diff(W, self.P)) for W in [self.U, self.B, self.J, self.V])
        near(hs(self.U, self.V), self.X)
        near(tr(self.W(2)), self.X)
        near(norm2(diff(mm(self.J, self.U), self.V)), 0)
        assert min(map(min, self.U)) > 0

    def W(self, t):
        return kernel(self.spec, lambda w: exp(w*t))

    def mass(self, f):
        return hs(had(self.U, self.V), f)

    def costs(self, funcs):
        G = [had(self.U, f) for f in funcs]
        F = add(*(mm(h, h) for h in G))
        val = add(*(had(f, f) for f in funcs))
        E = self.mass(val)-hs(self.J, F)
        A = diff(self.I, self.P)
        R = sum(norm2(mm(h, A)) for h in G)
        assert min(E, R) > -EPS
        err = hs(self.D, diff(had(self.U, val), F))
        rhs = hs(mm(diff(self.I, self.U), diff(self.I, self.J)), F)
        assert rhs > -EPS
        near(E, err+rhs)
        return E, R

    def random_obs(self, count):
        f = [zero(self.n) for _ in range(count)]
        for i in range(self.n):
            for j in range(i+1):
                x = [RNG.uniform(-1, 1) for _ in range(count)]
                h = max(1, sqrt(dot(x, x)))
                for k, val in enumerate(x):
                    f[k][i][j] = f[k][j][i] = val/h
        return f

    def vector_checks(self):
        n, U, B = self.n, self.U, self.B
        fs, gs = self.random_obs(3), self.random_obs(4)
        E, R = self.costs(fs)
        Eg, _ = self.costs(gs)
        mass = 0
        direct_E = 0
        cond = zero(n)
        for x, y, z, w in product(range(n), repeat=4):
            pr = U[x][y]*U[y][z]*B[z][w]*U[w][x]
            mass += pr
            direct_E += .5*pr*sum((f[x][y]-f[y][z])**2 for f in fs)
            cond[x][y] += pr*fs[0][x][w]*gs[1][y][z]/U[x][y]
        near(mass, self.X)
        near(E, direct_E)
        near(norm2(diff(cond, mm(mm(had(U, fs[0]), B), had(U, gs[1])))), 0)
        mult = sum(norm2(diff(mm(had(U, f), had(U, g)), had(U, had(f, g))))
                   for f in fs for g in gs)
        assert mult <= 100*(self.K+E+Eg)
        # Spectral identity for arbitrary separated translations (W6).
        v, w = .31*(1-2*self.s), .69*(1-2*self.s)
        A, C = self.W(v), self.W(w)
        G = [had(U, f) for f in fs]
        geom = sum(hs(self.J, mm(h, h))-hs(mm(A, h), mm(h, C)) for h in G)
        eig = 0
        for h in G:
            for p, u in self.spec:
                for q, z in self.spec:
                    e = sum(x*dot(row, z) for x, row in zip(u, h))
                    eig += .5*e*e*(exp(v*p)-exp(v*q))*(exp(w*p)-exp(w*q))
        near(geom, eig)
        assert geom >= -EPS
        return (self.K+E)/(self.K+R)


def fractional_classes(R):
    l, t, d, T, cov = cov_data(R)
    count = round(tr(R))
    n = len(l)
    groups = []
    for i in range(n):
        if l[i] < 1e-13 or d[i] > 1/2048:
            continue
        for g in groups:
            if t[i][g[0]] >= 7/8:
                g.append(i)
                break
        else:
            groups.append([i])
    keep = [g for g in groups if sum(l[i] for i in g) >= .5][:count]
    z = [[0.0]*n for _ in range(count)]
    left, free = l[:], [1.0]*count
    for j, group in enumerate(keep):
        for i in group:
            delta = min(left[i], free[j])
            z[j][i] += delta
            left[i] -= delta
            free[j] -= delta
    for i in range(n):
        for j in range(count):
            delta = min(left[i], free[j])
            z[j][i] += delta
            left[i] -= delta
            free[j] -= delta
    mask = [[row[i]/l[i] if l[i] > 1e-13 else 1/count for i in range(n)] for row in z]
    for i in range(n):
        near(sum(row[i] for row in mask), 1)
    for row in mask:
        near(dot(row, l), 1)
    return mask, T, cov


def sandwich(H, weights):
    return mm([[x*w for x, w in zip(row, weights)] for row in H], H)


def hard_checks(c, labels):
    P = c.P
    H = [had(c.U, h) for h in labels]
    E, R = c.costs(labels)
    C = [projector(h) for h in H]
    rank_err = sum(tr(h) for h in C)-tr(P)
    leakage = sum(tr(q)-hs(q, P) for q in C)
    cross = sum(hs(a, b) for i, a in enumerate(C)
                for j, b in enumerate(C) if i != j)
    near(norm2(diff(P, add(*C))), -rank_err+2*leakage+cross)
    assert leakage <= 4*R+EPS
    err = sum(norm2(diff(a, b)) for a, b in zip(H, C))
    idem = sum(norm2(diff(mm(h, h), h)) for h in H)
    assert err <= 4*idem+EPS
    assert cross <= 16*sum(norm2(mm(a, b)) for i, a in enumerate(H)
                          for j, b in enumerate(H) if i != j)+EPS
    assert sum((sqrt(c.mass(a))-sqrt(max(0, tr(q))))**2 for a, q in zip(labels, C)) <= (
        2*err + 2*norm2(c.D) + EPS)
    return E, H[0]


def refine(c, old):
    n = c.n
    E, H = hard_checks(c, old)
    R = projector(mm(mm(c.P, H), c.P))
    r = round(tr(R))
    if not r:
        return old, r
    M, T, cov = fractional_classes(R)
    Q = diff(c.P, R)
    paid = diff(c.U, H)
    abs_R = [[abs(x) for x in row] for row in R]
    assert hs(Q, cov) <= 2*psi(1)*(norm2(diff(Q, paid))+norm2(mm(abs_R, paid)))+EPS
    J = [sandwich(R, w) for w in M]
    K = [sandwich(H, w) for w in M]
    Ksum = mm(H, H)
    near(norm2(diff(add(*K), Ksum)), 0)
    near(norm2(diff(add(*J), R)), 0)
    for j in J:
        near(tr(j), 1)
    purity = r-sum(norm2(a) for a in J)
    assert -EPS <= purity <= 1e5*T+EPS
    y = [sym(n, lambda i, j: old[0][i][j]*(
             k[i][j]/Ksum[i][j] if Ksum[i][j] > 1e-24 else float(idx == 0)))
         for idx, k in enumerate(K)]
    near(norm2(diff(add(*y), old[0])), 0)
    G = [had(c.U, a) for a in y]
    assert sum(norm2(diff(a, b)) for a, b in zip(G, K)) <= norm2(diff(H, Ksum))+EPS
    assert sum(norm2(diff(a, b)) for a, b in zip(K, J)) <= (
        (1+sqrt(max(exp(v*c.s)**2 for v, _ in c.spec)))**2*norm2(diff(H, R))+EPS)
    new = []
    for yi, Ji in zip(y, J):
        sp = [x for x, _ in spectral(Ji)]
        q = max([.8, .9], key=lambda v: min(abs(v-e) for e in sp))
        assert min(abs(q-e) for e in sp) >= .05-EPS
        phi = [[min(1, max(0, 2-100*abs(a-q))) for a in row] for row in yi]
        hat = had(c.U, phi)
        alpha = sqrt(norm2(mm(hat, diff(Ji, scale(c.I, q)))))
        assert .05*sqrt(norm2(hat)) <= alpha+EPS
        assert alpha <= .02*sqrt(norm2(hat))+sqrt(
            norm2(diff(mm(hat, Ji), had(hat, yi))))+EPS
        a = [[int(val > q) for val in row] for row in yi]
        if any(map(any, a)):
            new.append(a)
    rem = diff(old[0], add(*new)) if new else old[0]
    assert min(map(min, rem)) >= 0
    E2, H2 = hard_checks(c, [rem]+old[1:]+new)
    assert norm2(H2) <= 10*(norm2(H)-sum(norm2(g) for g in G))+EPS
    assert E2 <= 1e6*(c.K+E)
    return [rem]+old[1:]+new, r


def kl(p, q):
    return fsum(a*log(a/b) for a, b in zip(p, q) if a)


def entropy(p):
    return -fsum(a*log(a) for a in p if a)


def band_test(c, k):
    """Uniformly spaced bands with one empty interval after each band."""
    n, U, V = c.n, c.U, c.V
    masses = [x*y/c.X for row, col in zip(U, V) for x, y in zip(row, col)]
    near(sum(masses), 1)
    lv = fsum(a*log(x) for a, x in zip(masses, [x for row in U for x in row]))
    lw = fsum(a*log(x) for a, x in zip(masses, [x for row in V for x in row]))
    states = list(product(range(n*n), repeat=k))
    rows = [[p//n for p in t] for t in states]
    cols = [[p%n for p in t] for t in states]
    law, base = [], []
    for t, x, y in zip(states, rows, cols):
        a, b = 1/c.X, 1
        for j in range(k):
            a *= U[x[j]][y[j]]*U[y[j]][x[(j+1)%k]]
            b *= masses[t[j]]
        law.append(a)
        base.append(b)
    near(sum(law), 1)
    hidden_bands(c, k, law)
    info = kl(law, base)
    near(info, (k-1)*log(c.X) + k*(lv-lw))
    # Any deterministic labels suffice for the chain identities of W24 and W25.
    label = [min(t//n, t%n) for t in range(n*n)]
    p = [sum(a for a, b in zip(masses, label) if b == j) for j in range(n)]
    jt = [[[0.0]*(n*n) for _ in range(k)] for j in range(n)]
    for t, a in zip(states, law):
        j = label[t[0]]
        for i in range(k):
            jt[j][i][t[i]] += a
    mi = []
    for i in range(1, k):
        mi.append(sum(kl(jt[j][i], [p[j]*a for a in masses]) for j in range(n)))
    cond = 0
    smoothed = []
    expanded = 0
    log_loss = 0
    for t, a in zip(states, law):
        j = label[t[0]]
        w0 = p[j]
        for i in range(k):
            w0 *= jt[j][i][t[i]]/p[j]
        cond += a*log(a/w0)
        q = 0
        for u in range(n):
            part = 1/n
            for t_i in t:
                prob = (1-1/n)*int(label[t_i] == u)+p[u]/n
                part *= masses[t_i]*prob/p[u]
                if u == j:
                    log_loss -= a*log(prob)
            if u == j:
                expanded += a*log(a/part)
            q += part
        smoothed.append(q)
    near(cond, info-sum(mi))
    near(sum(smoothed), 1)
    near(expanded, info-k*entropy(p)+log(n)+log_loss)
    assert -EPS <= kl(law, smoothed) <= expanded+EPS
    # Independent verification of the common-measure estimate for different gaps.
    w = .5
    A = c.W(w)
    q = [x*x/c.X for row in A for x in row]
    near(sum(q), 1)
    delta = .5*sum(abs(x-y) for x, y in zip(q, masses))
    common = sum(min(u, z)*log(x/y) for u, z, x, y in zip(
        masses, q, [x for row in U for x in row], [x for row in A for x in row]))
    assert common <= delta+tr(c.W(1+c.s-w))/c.X-1+EPS
    near(sum(z*(x/y-1) for z, x, y in zip(q, [x for row in U for x in row],
                                            [x for row in A for x in row])),
         tr(c.W(1+c.s-w))/c.X-1)


def bath_test(r):
    """Eight binary time slices. Exact reversible single-site resampling probabilities."""
    states = list(product(range(2), repeat=8))
    N = len(states)
    field = lambda a: sum(a[i] == a[i-1] for i in range(8))
    w = [r**field(a) for a in states]
    mu = [x/sum(w) for x in w]
    endpoint = lambda a, j: 2*a[(j-1)%8]+a[(j+1)%8]
    label = [int(i == 3) for i in range(4)]
    marks = [endpoint(a, 0) for a in states]
    cells = [label[b] for b in marks]
    p = [sum(x for x, b in zip(mu, marks) if b == i) for i in range(4)]
    prob = [sum(x for x, b in zip(mu, cells) if b == i) for i in range(2)]
    # Uniformization of the rate-one heat bath. Evolve the endpoint observables only.
    transitions = []
    for i in range(N):
        row = []
        for j in range(8):
            h = i^(1<<j)
            flip = w[h]/(w[h]+w[i])
            row.append((h, flip))
            near(mu[i]*flip, mu[h]*(1-flip))
        transitions.append(row)
    last_drop = 0.
    for time in [.05, .3, 1.]:
        mat = [[int(z == b) for b in range(4)] for z in marks]
        term = exp(-8*time)
        acc = scale(mat, term)
        for step in range(1, 100):
            mat = [[sum((1-f)*mat[i][j]+f*mat[h][j] for h, f in transitions[i])/8
                    for j in range(4)] for i in range(N)]
            term *= 8*time/step
            acc = add(acc, scale(mat, term))
            if step > 20 and term < 1e-16:
                break
        J = zero(4)
        for row, i, weight in zip(acc, marks, mu):
            for j, x in enumerate(row):
                J[i][j] += weight*x
        near(norm2(diff(J, transpose(J))), 0)
        near(sum(map(sum, J)), 1)
        independent = [[a*b for b in p] for a in p]
        flip = sum(J[i][j] for i, j in product(range(4), repeat=2)
                   if label[i] != label[j])
        bayes = .5*sum(min(x, y) for u, v in zip(J, independent) for x, y in zip(u, v))
        source = sum(x*y/(x+y) for u, v in zip(J, independent) for x, y in zip(u, v))
        assert bayes-EPS <= source <= 2*bayes+EPS
        assert 2*bayes <= flip+dot(prob, prob)+EPS
        drop = redraw_checks(states, mu, J, label, marks, p, flip)
        assert drop >= last_drop-EPS
        last_drop = drop
        near(flip, 1-sum(J[i][j] for i, j in product(range(4), repeat=2)
                         if label[i] == label[j]))
    # Resampling everything except two frozen slices is a single conditional draw.
    for j in range(8):
        frozen = [endpoint(a, j) for a in states]
        c = zero(4)
        for x, y, z in zip(frozen, marks, mu):
            c[x][y] += z
        e = sum(z for x, y, z in zip(frozen, marks, mu) if label[x] != label[y])
        flip = sum(row[i]*row[k]/sum(row) for row in c for i in range(4)
                   for k in range(4) if label[i] != label[k])
        assert flip <= 2*e+EPS
    return exit_checks(states, mu, transitions)

def fejer_checks():
    """Linear observables on an Ising circle give a closed system for R_E R_O R_E."""
    count = 0
    for m in range(1, 18):
        k = (m-1)//2
        for j in range(1, 1001):
            x = j/1001
            a = atan2(sqrt(1-x), sqrt(x))
            p = (sin((k+1)*a)/((k+1)*sin(a)))**2
            assert -EPS <= p <= 1+EPS
            assert (1-p)**2+m*m*(1-x)*p*p <= 5*min(1, m*m*(1-x))+EPS
        for t in [.3, .9, .999]:
            # One E or O step is a conditional mean of two adjacent spins.
            a = t/(1+t*t)
            n = 4*m

            def apply_B(u):
                return [a*a*(u[i-1]+2*u[i]+u[(i+1)%n]) for i in range(n)]

            def cov(u, v):
                length = len(u)
                q = t**(8*m//length)
                z = 1+q**length
                return sum(x*y*(q**abs(i-j)+q**(length-abs(i-j)))/z
                           for i, x in enumerate(u) if x
                           for j, y in enumerate(v) if y)

            f = [.5*int(i in (0, m)) for i in range(n)]
            g = f[2*m:]+f[:2*m]
            v = f[:]
            for _ in range(m):
                v = apply_B(v)
                near(cov(g, v), cov(g, f))
            # P_k(B) is a linear combination of T_j(2B-I).
            terms = [f]
            if k:
                terms.append([2*z-x for z, x in zip(apply_B(f), f)])
            for j in range(2, k+1):
                terms.append([4*z-2*x-y for z, x, y in zip(
                    apply_B(terms[-1]), terms[-1], terms[-2])])
            v = [(f[i]*(k+1)+2*sum((k+1-j)*terms[j][i] for j in range(1, k+1)))
                 /(k+1)**2 for i in range(n)]
            for i, x in enumerate(v):
                if min(i, n-i, abs(i-m)) > k:
                    near(x, 0)
            # A0 = (b I+R_O)/(1+b) on linear E-field functions.
            b = 20
            h = [0.0]*(2*n)
            for i, x in enumerate(v):
                h[2*i] += b*x/(1+b)
                h[2*i-1] += a*x/(1+b)
                h[2*i+1] += a*x/(1+b)
            for i, x in enumerate(h):
                if 3*m < i < 7*m:
                    near(x, 0)
            Hh = [x-a*(h[i-1]+h[(i+1)%(2*n)]) for i, x in enumerate(h)]
            diff_h = [x-(f[i//2] if i%2 == 0 else 0) for i, x in enumerate(h)]
            lhs = cov(diff_h, diff_h)+m*m/b*cov(Hh, h)
            assert -EPS <= lhs <= 1e3*(cov(f, f)-cov(f, g))+EPS
            count += 1
    print(f"W33: {count} polynomial propagation tests and 17000 scalar inequalities")


def exit_checks(states, mu, trans):
    """Actual one-site heat chain with M=1, resolvent on odd sites and killed law."""
    N, b, eta = len(states), 20, .25
    h, one = [], []
    for u in range(8):
        row_h, row_f = [], []
        for i, state in enumerate(states):
            l, r = (u-1)%8, (u+1)%8
            x, y = state[l], state[r]
            a, c = trans[i][7-l][1], trans[i][7-r][1]
            p = 1-a if x else a
            q = 1-c if y else c
            row_h.append(p*q+b/(b+1)*(p*(y-q)+q*(x-p))+b/(b+2)*(x-p)*(y-q))
            row_f.append(x*y)
        for i, row in enumerate(trans):
            corr = sum(f*(row_h[i]-row_h[j])
                       for v, (j, f) in enumerate(row) if (7-v-u)%2)
            near(row_h[i]+corr/b, row_f[i])
            assert -EPS <= row_h[i] <= 1+EPS
        h.append(row_h)
        one.append(row_f)
    avg = lambda q: [[.5*(v+w) for v, w in zip(q[i], q[(i+1)%8])] for i in range(8)]
    windows = avg(h)
    raw = avg(one)
    z = [sum(p)/8 for p in zip(*h)]
    for i in range(N):
        near(z[i], sum(win[i] for win in windows)/8)
        assert max((win[i]-one[0][i])**2 for win in raw) <= (
            sum((a[i]-one[0][i])**2 for a in one)/2+EPS)
    energy = lambda f: .5*sum(mu[i]*a*(f[i]-f[j])**2
                              for i, row in enumerate(trans) for j, a in row)
    assert energy(z) <= sum(energy(row) for row in h)/8+EPS
    used = 0
    for label in range(2):
        coord = lambda x: x if label else 1-x
        smallest = [min(coord(row[i]) for row in windows) for i in range(N)]
        E = [x >= 1-eta/16 for x in smallest]
        D = [x <= .75 for x in smallest]
        test = [min(1, max(0, (coord(x)-1+eta/8)*16/eta)) for x in z]
        for i in range(N):
            if E[i]:
                near(test[i], 1)
            if D[i]:
                near(test[i], 0)
        cost = energy(test)
        assert cost <= (16/eta)**2*energy(z)+EPS
        if not any(E):
            continue
        # Uniformize the chain after killing on D. Never infer hitting from endpoint data.
        for t in [.1, .5, 2.]:
            alive = [float(not x) for x in D]
            term = exp(-8*t)
            acc = [term*x for x in alive]
            for step in range(1, 120):
                alive = [0 if D[i] else sum((1-a)*alive[i]+a*alive[j]
                                            for j, a in row)/8
                         for i, row in enumerate(trans)]
                term *= 8*t/step
                acc = [x+term*y for x, y in zip(acc, alive)]
                if step > 25 and term < 1e-16:
                    break
            hitting = sum(w*(1-y) for w, y, keep in zip(mu, acc, E) if keep)
            assert -EPS <= hitting <= 14*t*cost+EPS
            used += 1
    return used



def reset_tests():
    # At each quarter, exp(kappa/4) = r. Identity denotes no reset.
    for n in [2, 3, 5, 7, 11]:
        for r in [2, 3, 5]:
            a = [[int(i == j)+Fraction(r-1, n) for j in range(n)] for i in range(n)]
            rest = [[Fraction(r-1, n) for _ in range(n)] for _ in range(n)]
            cube = mm(mm(a, a), a)
            four = mm(cube, a)
            assert tr(four) == n+r**4-1
            assert tr(mm(rest, rest)) == (r-1)**2
            off = sum(a[i][j]*cube[j][i]
                      for i in range(n) for j in range(n) if i != j)
            assert off == Fraction(n-1, n)*(r-1)*(r**3-1)
            assert off >= Fraction(n-1, n)*tr(mm(rest, rest))



def l1(a, b):
    return sum(abs(x-y) for x, y in zip(a, b))


def product_rows(rows):
    z = [1.]
    for row in rows:
        z = [x*y for x in z for y in row]
    return z


def tensor_checks():
    ratios = []
    for k in range(1, 10):
        for level in range(10):
            q, p = [], []
            for _ in range(k):
                a = RNG.random() if level < 8 else 0.
                b = a+(RNG.random()-a)*(.2**(level%7))
                q.append([a, 1-a])
                p.append([b, 1-b])
            S = sum((sqrt(x)-sqrt(y))**2 for u, v in zip(p, q) for x, y in zip(u, v))
            remainder = [x-y for x, y in zip(product_rows(p), product_rows(q))]
            for i in range(k):
                u = q[:]
                u[i] = [x-y for x, y in zip(p[i], q[i])]
                remainder = [x-y for x, y in zip(remainder, product_rows(u))]
            cost = sum(map(abs, remainder))
            assert cost <= 10*S+EPS
            ratios.append(cost/S)
    print(f"W38: {len(ratios)} product expansions, largest residual ratio {max(ratios):.6f}")


def hidden_bands(c, k, law):
    """Insert one latent point in each gap. Verify the exact disintegration and cancellation."""
    n = c.n
    W, A = c.W(c.s/2), c.W(2*c.s)
    joint = []
    cond = [[[0.]*(n*n) for _ in range(k)] for _ in range(n)]
    p = [0.]*n
    for z in product(range(n), repeat=k):
        prob = 1/c.X
        rows = []
        for j in range(k):
            a, b = z[j-1], z[j]
            prob *= A[a][b]
            row = [W[a][x]*c.U[x][y]*W[y][b]/A[a][b] for x, y in product(range(n), repeat=2)]
            near(sum(row), 1)
            rows.append(row)
            assert min(row) >= 0
        joint.append((z[0], prob, rows))
        p[z[0]] += prob
        for dest, row in zip(cond[z[0]], rows):
            for i, x in enumerate(row):
                dest[i] += prob*x
    near(sum(p), 1)
    cond = [scale(table, 1/root) for table, root in zip(cond, p)]
    rec = [0.]*len(law)
    approx = [0.]*len(law)
    cost = 0
    for j, prob, rows in joint:
        cost += prob*sum(kl(row, q) for row, q in zip(rows, cond[j]))
        for i, x in enumerate(product_rows(rows)):
            rec[i] += prob*x
    for j, prob in enumerate(p):
        for i, x in enumerate(product_rows(cond[j])):
            approx[i] += prob*x
    near(l1(law, rec), 0)
    assert l1(law, approx) <= 10*cost+EPS


def redraw_checks(states, mu, J, label, marks, p, flip):
    opposite = [2*a[3]+a[5] for a in states]
    K = zero(4)
    for u, v, w in zip(marks, opposite, mu):
        K[u][v] += w/p[u]
    for row in K:
        near(sum(row), 1)
    grouped = [[sum(w*row[z] for w, g, row in zip(p, label, K) if g == j)
                for z in range(4)] for j in [0, 1]]
    q = [[x/sum(row) for x in row] for row in grouped]
    latent = [[sum(sum(grouped[j])*q[j][x]*q[j][y] for j in range(2))
               for y in range(4)] for x in range(4)]
    Kp = [[p[i]*x for x in row] for i, row in enumerate(K)]
    JJ, J0 = mm(mm(transpose(K), J), K), mm(transpose(K), Kp)
    info = sum(w*kl(row, q[g]) for row, w, g in zip(K, p, label))
    assert sum(l1(u, v) for u, v in zip(JJ, latent)) <= 30*(info+flip)+EPS
    assert sum(l1(u, v) for u, v in zip(J0, latent)) <= 30*info+EPS
    same_bin = tr(J0)-tr(JJ)
    direct = .5*sum(J[i][j]*sum((x-y)**2 for x, y in zip(K[i], K[j]))
                    for i, j in product(range(4), repeat=2))
    near(same_bin, direct)
    assert same_bin >= -EPS
    # W42 before the asymptotic estimates. Use the raw four-state endpoints.
    g = [[w*int(tag == label[i])/sum(grouped[label[i]])
          for tag, w in zip(label, p)] for i in range(4)]
    static = tr(Kp)
    moment = sum(w*dot(row, row) for w, row in zip(p, g))
    jump = .5*sum(J[i][j]*sum((x-y)**2 for x, y in zip(g[i], g[j]))
                  for i, j in product(range(4), repeat=2))
    assert jump <= 2*flip+EPS
    assert sqrt(1-tr(J)) <= sqrt(1-moment)+sqrt(jump)+EPS
    excess = max(0, sqrt(1-tr(J))-sqrt(1-static))
    assert excess**2 <= 2*abs(moment-static)+2*jump+EPS
    return same_bin


def main():
    ratios = []
    histories = []
    for step in range(36):
        n = 3 + step%6
        c = Circle(make_generator(n, step), 1/(4+step%4))
        ratios.append(c.vector_checks())
        old = [[[1]*n for _ in range(n)]]
        seq = []
        for _ in range(3):
            old, r = refine(c, old)
            seq.append(r)
            if not r:
                break
        histories.append(seq)
    print(f"W3–W8: 36 four-point laws, min/max comparison {min(ratios):.7f}, {max(ratios):.7f}")
    for n in [4, 5, 7]:
        for D in [2*log(n), 2*log(n)**(4/3)]:
            c = Circle(bridge(n, D), .25)
            old = [[[1]*c.n for _ in range(c.n)]]
            seq = []
            for _ in range(3):
                old, r = refine(c, old)
                seq.append(r)
                if not r:
                    break
            histories.append(seq)
    print(f"W9–W21: {len(histories)} models, {sum(map(len, histories))} residual checks, "
          f"{sum(len(h) >= 3 and h[1] > 0 for h in histories)} with a second nonzero rank")
    for k in [2, 3]:
        for n in [2, 3, 4]:
            band_test(Circle(make_generator(n, n+k), 1/(2*k)), k)
    print("W22–W25: 6 complete band laws, KL chain and common-label mixture")
    count = sum(bath_test(r) for r in [2, 3, 5])
    print("W26–W29: 9 heat semigroup laws and 24 conditional resamplings")
    reset_tests()
    print("W31: 15 exact reset examples")
    fejer_checks()
    print(f"W32–W37: {count} nonempty initial sectors and time tests of the killed chain")
    tensor_checks()
    print('W39–W42: 6 latent bridge laws, 9 heat-bath redraw laws and raw endpoint tests')


if __name__ == "__main__":
    main()

