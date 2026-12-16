"""Finite checks for PS1--23 and HI. No data or network required."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = "1"
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, factorial, exp, log, sqrt, sinh
import numpy as np
rng = np.random.default_rng(13142190)
count = Counter()
worst = 0.


def test(name, ok):
    if not ok:
        raise AssertionError(name)
    count[name] += 1


def near(name, a, b, tol=3e-10):
    global worst
    err = float(np.max(np.abs(np.asarray(a)-b))/max(1., np.max(np.abs(b))))
    worst = max(err, worst)
    test(name, err < tol)


def sphere():
    # Stereographic points, signed a,b and a nonzero external field. No trig.
    def unit(t):
        n2 = sum(x*x for x in t)
        return [(1-n2)/(1+n2)] + [2*x/(1+n2) for x in t]

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def rnd():
        return [Q(int(x), 7) for x in rng.integers(-20, 21, size=4)]
    for j in range(768):
        x = unit(rnd()[1:])
        a, b = unit([Q(j % 43 - 21, 11)])
        F, Z = rnd(), rnd()
        F = [f-xi*dot(x, F) for f, xi in zip(F, x)]
        d = [b*xi-a*zi for xi, zi in zip(x, Z)]
        v = [a*(a*xi+b*zi) for xi, zi in zip(x, Z)]
        test("PS1 exact", dot(x, x) == a*a+b*b == 1 and dot(F, x) == 0)
        q0, q1, q2, q3 = x
        basis = [(-q1, q0, -q3, q2), (-q2, q3, q0, -q1), (-q3, -q2, q1, q0)]
        for k in range(4):
            R = F[k]-3*x[k]+dot(x, d)*d[k]+dot(d, d)*v[k]/2
            jac = sum(t[k]*dot(t, v) for t in basis)
            rhs = x[k]-(3-dot(v, v))*v[k]/2 + b*b*(F[k]-3*x[k])+jac
            test("PS4 all precisions", b*b*R == rhs)
            if b:
                L = 3*x[k]-F[k]-jac/(b*b)
                test("PS23 pre-centering", R+L == (x[k]-(3-dot(v, v))*v[k]/2)/(b*b))
    for i in range(16):
        for k in range(16):
            z = sum(Q((-1)**j*comb(k, j), i+j+1) for j in range(k+1))
            test("PS5 mixed moments", z == Q(factorial(i)*factorial(k), factorial(i+k+1)))


def channel():
    # Conditional variational derivative for noisy signs, independently integrate
    # Gaussian mixtures on R to recover the information at lambda=infinity.
    from numpy.polynomial.legendre import leggauss
    t, w = leggauss(25)
    y = (np.arange(-21.75,22.,.5)[:, None] + .25*t).ravel()
    w = np.tile(.25*w/np.sqrt(2*np.pi), 88)
    nodes, weights = leggauss(160)
    for _ in range(9):
        p = rng.uniform(.025, 1, size=(2, 5))
        p /= p.sum()
        info = np.sum(p*np.log(p/(p.sum(0)[None, :]*p.sum(1)[:, None])))
        val = 0.
        for lam, omega in zip(36*(nodes+1), weights*36):
            mix = np.exp(-.5*(y[:, None]-np.sqrt(lam)*np.array([-1., 1.]))**2)
            b = mix@p
            a = (mix*[-1., 1.])@p
            val += omega*np.dot(w, np.sum(b*(a/b-(a.sum(1)/b.sum(1))[:, None])**2, axis=1))
        near("PS2 Gaussian integral", val, 2*info, 1e-8)


def projector(w, labels):
    terms = np.unique(labels, return_inverse=True)[1].ravel()
    F = np.sqrt(w)[:, None]*(terms[:, None] == np.arange(terms.max()+1))
    return F/np.linalg.norm(F, axis=0)


def finite():
    # Positive nearest-neighbour finite tables. The external fields vary by site.
    for n in (4, 5, 6, 7):
        spins = np.array(list(product([-1., 1.], repeat=n)))
        ids = np.arange(len(spins))
        for _ in range(8):
            w = np.exp(spins@rng.uniform(-.5, .5, n)
                     + (spins[:, :-1]*spins[:, 1:])@rng.uniform(-.7, .7, n-1))
            w /= w.sum()
            gs = np.sqrt(w)
            Id = np.eye(len(w))
            L = []
            for i in range(n):
                P = projector(w, ids & ~(1 << (n-1-i)))
                L.append(Id-P@P.T)
            L = np.stack(L)
            A = L.sum(0)
            lam, V = np.linalg.eigh(A)
            near("PS18 zero", V[:, 0]@A@V[:, 0], 0)
            test("PS18 gap", lam[1] > 1.e-5)
            test("PS18 independent", all(np.max(np.abs(L[i]@L[j]-L[j]@L[i])) < 1e-12
                                          for i, j in combinations(range(n), 2) if j-i>1))
            f = spins[:, 0] * gs
            f -= gs*(f@gs)
            F = projector(w, spins[:, -1])
            target = np.linalg.norm(F.T@f)**2
            inv = V[:, 1:]@((V[:, 1:].T@f)/lam[1:])
            s = rng.dirichlet(np.ones(n-1))
            z = np.r_[0., np.cumsum(s)]
            om = np.sinh(np.arange(n)*.25)
            for G in (inv, rng.normal(size=len(w)), (inv + .15*f)):
                r = f-A@G
                blocks = L@G
                Qs = blocks@blocks.T
                for i, j in combinations(range(n), 2):
                    if j-i > 1:
                        near("PS19 commuting", Qs[i, j], np.linalg.norm(L[i]@blocks[j])**2)
                    else:
                        # Fully condition on every other site in PS21.
                        parts = ids & ~(3 << (n-1-j))
                        cap = 0.
                        for k in np.unique(parts):
                            m = (parts == k)
                            table = w[m].reshape(2, 2)
                            corr = abs(np.linalg.det(table))/np.sqrt(np.prod(table.sum(0))*np.prod(table.sum(1)))
                            cap += corr*np.linalg.norm(blocks[i, m])*np.linalg.norm(blocks[j, m])
                        test("PS21 conditional", Qs[i, j] >= -cap-1e-11)
                for a in (z, np.r_[0., rng.normal(size=n-2), 1.]):
                    g = r+a@blocks
                    energy = float(g@g)
                    cross = ((a[:, None]-a[None, :])**2*Qs).sum()/2
                    near("PS6 residual", energy, r@r+(2*a-a*a)@blocks@r-cross)
                    test("PS5 detector", target <= energy+2.e-11)
                    if G is inv:
                        cost = np.array([np.linalg.norm(blocks[i+1:].sum(0))**2 for i in range(n-1)])
                        near("PS7 signed", energy, -cross)
                        test("PS10 harmonic", target <= 1/np.sum(1/np.maximum(cost, 1.e-30))+1.e-12)
                        if np.all(np.diff(a) >= 0):
                            test("PS10 layer", energy <= cost@(np.diff(a)**2)+1.e-12)
                rhs = -2*np.linalg.norm(om@blocks)**2-(((om[:, None]-om[None, :])**2)*Qs).sum()
                near("PS13 derivative", -2*(om*om)@blocks@(A@G), rhs)
            t = .31
            z = V@(np.exp(-lam*t)*(V.T@f))
            coef = 1.5*(1+exp(.5))/16
            B = (om*om)@np.sum((L@z)**2, axis=1)
            test("PS14 propagated", B <= .5*coef*exp(t*coef)*(f@f)+1.e-12)
            for t in np.linspace(.01, .99, 10):
                J = int(np.count_nonzero(lam <= t))
                # Monotonicity of the low-frequency norm, no gap asserted.
                test("PS15 resolution", np.linalg.norm(V[:, :J].T@f)**2 <= f@f+1.e-11)
    for ell in range(1, 160):
        for j in range(1, ell+1):
            a = j/ell
            t = ell**2/(26*j)
            u = 1.5*(1+exp(2*a))*a*a*t
            test("PS16 scalar", exp(-j)+u*exp(u)*(1+1.5*t/(ell*ell))/(2*sinh(j)**2) <= 3*exp(-j))


def geometry():
    # At each time all four faces through a spatial edge with other spatial
    # directions have zero time difference. One unit orthogonal electric
    # face on each side contributes 1+1/4+1/4.
    for periods in ((4, 4, 4, 4), (8, 5, 4, 6), (10, 4, 5, 5)):
        dims = tuple(range(4))
        def move(a, i):
            return tuple((t+(i == j)) % periods[j] for j,t in enumerate(a))
        def distance(a, i):
            t = 2*a[0] + (i == 0)
            return min(t, 2*periods[0]-t)
        pair = Counter()
        for a in product(*(range(n) for n in periods)):
            for i, j in combinations(dims, 2):
                face = ((a, i), (a, j), (move(a,i), j), (move(a,j), i))
                for b, c in combinations(face, 2):
                    dsq = (distance(*b)-distance(*c))**2
                    test("PS11 allowed", dsq in (0, 1, 4))
                    pair[b] += dsq
                    pair[c] += dsq
        for k, s in pair.items():
            test("PS11 row", s == 12)


def hidden():
    for n in (3, 7, 17, 38):
        for k in range(41):
            w = rng.random((n,n))
            w[np.diag_indices(n)] += np.exp((k/2.-8))*rng.random(n)
            w /= w.sum()
            left, right = w.sum(1), w.sum(0)
            T = w/np.sqrt(left[:,None]*right[None,:])
            U, sing, V = np.linalg.svd(T, full_matrices=False)
            near("HI11 constant", sing[0], 1.)
            for a in (.1, .4, .8, .94, .99):
                q = (sing >= a)
                caps = (U[:,q]**2).sum(1)+(V[q,:]**2).sum(0)
                test("HI11 angular", np.all(np.diag(T) <= a+(1-a)*caps/2+1e-12))
                for scale in (.3, .8, 1., 1.3, 2.):
                    z = scale/n
                    r = (np.maximum(left, right) <= z)
                    s = np.sqrt(left*right)[r].sum()
                    mass = np.diag(w)[r].sum()
                    test("HI11 rank", mass <= a*s+(1.-a)*min(1., q.sum()*z)+1.e-12)
                    test("HI13 no square", -1e-12 <= s-mass <= 1.-np.trace(w)+1e-12)
            mask = rng.random(n) > .5
            prior, obs = left*mask, w/left[:,None]
            for scale in (2., 5., 11.):
                # Different tests for each symbol, on the same observation.
                table = w/w.sum(0)
                mark = (table > prior[:,None]*scale) & mask[:,None]
                bad = mark@(prior@obs) > 1/sqrt(scale)
                test("HI8 removal", prior[bad].sum() <= 1/sqrt(scale)+1.e-12)
                test("HI3 reverse", w[(table < prior[:,None]/scale) & mask[:,None]].sum() <= 1/scale+1e-12)
                for t in (1., scale, 3*scale):
                    g = rng.dirichlet(np.ones(n))
                    good = (obs <= t*g[None,:])
                    test("HI9 sublevel", np.all(np.diag(obs*good) <= t*g+1e-12))
            # Controlled counterexample to equating conditional MI and rank.
            if n >= 7 and k == 0:
                a = np.r_[1.-1/n, np.full(n-1, 1/(n*(n-1)))]
                q = .999*np.diag(a)+.001*np.outer(a,a)
                g = q/np.sqrt(np.outer(a,a))
                test("HI11 rare classes", np.linalg.svd(g,compute_uv=False)[-1]>.995)
                test("HI11 entropy", np.sum(q*np.log(q/np.outer(a,a))) < (2*log(n)+1)/n)
    for d in range(3, 35):
        ranks = np.arange(d)
        weight = (ranks+1.)/sum(ranks+1.)
        # Exact restart semigroup, conditional location class reappears 
        # along the selected time slots without any fresh draw.
        def step(t):
            return exp(-t)*np.eye(d)+(1.-exp(-t))*np.tile(weight,(d,1))
        for t in (.001, .02, .6, 3.):
            near("HI6 restart", step(t)@step(.22), step(t+.22))
            test("HI2 retained", np.diag(step(t)).min() >= exp(-t))
            for s in (1, 3, 5, 7):
                excess = ((np.diag(step(t/s))**s-exp(-t))*weight).sum()
                test("HI2 finite excess", -1.e-12 <= excess <= s*weight.max()+1e-12)


def high():
    # Single-spin sector of the zero-field Ising ring with both distant
    # endpoint spins read. Full heat bath closes on this invariant sector.
    for d in (9, 19, 33, 48, 91, 127, 286, 504):
        n = 4*d
        q = np.arange(n)
        for h in (.001, .07, .21, .67, .92, 1.3, 1.9, 4.5):
            x = exp(-h/d)
            row = (x**q+x**(n-q))/(1+x**n)
            proj = 2*row[d]**2/(1+row[2*d])
            y = x**d/(1+x**(2*d))
            near("HI12 bridge", 2*y*row[d], proj)
            w = np.fft.fft(row).real/n
            test("HI12 weights", min(w)>0 and abs(sum(w)-1)<1.e-11)
            lam = 1-2*x/(1+x*x)*np.cos(2*np.pi*q/n)
            for theta in (.1, .45, .7, .9, .99):
                J = int(np.ceil(log(6/theta**2)))
                ell = (d-1)//2
                if J > ell:
                    continue
                cap = 13*J**2/ell**2
                spectral = w[lam<=cap].sum()
                test("PS15 Ising", proj <= spectral+3*exp(-J)+2.e-11)
                if proj >= theta**2:
                    test("HI12 nonempty", spectral >= .5*theta**2)
                for r in (2, 5, 12):
                    # Product channel and product heat bath on independent rings.
                    actual = sum(comb(r, i) for i in range(r+1) if proj**i>=theta**2)
                    sub = sum(comb(r, i) for i in range(r+1) if lam[0]*i<=cap)
                    test("HI12 product", actual <= sub)

    # Positivity cannot be used after changing the support or choosing a
    # rare event without accounting for its weight. Verify prefix version.
    for k in (3, 4, 6):
        for _ in range(32):
            w = rng.random((1 << k, 7))**5
            w /= w.sum()
            ent = np.sum(w*np.log(w/(w.sum(1)[:,None]*w.sum(0)[None,:])))
            acc, chi = 0., 0.
            for j in range(k):
                block = w.reshape(1 << j, 2, -1, 7).sum(2)
                for v in block:
                    z = v.sum()
                    joint = v/z
                    a, b = joint.sum(1), joint.sum(0)
                    prod = a[:,None]*b
                    info = np.sum(joint*np.log(joint/prod))
                    sq = np.sum((joint[1]/b-a[1])**2*b)/(a[0]*a[1])
                    test("PS22 binary", info <= sq+1.e-12)
                    near("PS22 chi", sq, np.sum((joint-prod)**2/prod))
                    acc += z*info
                    chi += z*sq
            near("PS22 chain", acc, ent)
            test("PS22 total", ent <= chi+1.e-12)


def main():
    sphere()
    channel()
    finite()
    geometry()
    hidden()
    high()
    for name in sorted(count):
        print(name, count[name])
    print("screen131",sum(count.values()),"checks, max normalized residual", worst)


if __name__ == "__main__":
    main()
