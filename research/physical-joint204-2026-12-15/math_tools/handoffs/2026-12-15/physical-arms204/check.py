"""Deterministic finite checks for EA. No Wilson ensembles are generated."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    src = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(src)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Arms204\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Arms204\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', src.read_text(), flags=re.MULTILINE))
    assert len(results) == 35
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('EA Lean declarations', len(results))


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def exact():
    count = 0
    for a, b, c, j in product(range(1, 8), range(1, 7), range(1, 9), range(1, 9)):
        p, q, u = Q(a, a+b), Q(c, c+j), Q(a+c, a+c+b+j)
        x, y = p*q, p*(1-q)
        assert x + y == p
        assert (p/u)*(q/u)/(p*q/u) == 1/u
        assert (p+q)*u <= p*u + q
        assert p**2-q**2 == (p-q)*(p+q)
        # Relative density split at K*r with a bound r^2 for the reference event.
        K = Q(a+b, a)
        assert K*u+K*K*u*u/(K*u) == 2*K*u
        assert (x-y)**2 <= 2*x*x+2*y*y
        count += 1
    print('EA rational identities', count)


def wall_spectra():
    # Three disjoint sectors. The last one lies outside both leading bands.
    count = 0
    for width in (4, 9, 17):
        blocks, eig, weights = [], [], []
        for mass, speed in ((0., .8), (0., .3), (.95, .5)):
            w = np.arange(1, width+1, dtype=float)
            w /= np.linalg.norm(w)
            blocks.append(np.eye(width)*(mass+speed)-speed*np.outer(w, w))
            eig.extend([mass]+[mass+speed]*(width-1))
            weights.append(w)
        A = np.zeros((3*width, 3*width))
        for j, b in enumerate(blocks):
            A[j*width:(j+1)*width, j*width:(j+1)*width] = b
        v, U = np.linalg.eigh(A)
        close(v, sorted(eig))

        def B(t):
            return (U*np.exp(-t*v)) @ U.T

        rho = np.diag(B(1))/np.trace(B(1))
        for T, halfgap in product((4., 15., 40.), (.9, .01, 1e-7, 1e-13)):
            b, g = B(T-halfgap), B(halfgap)
            z = float(np.exp(-T*v).sum())
            close(np.trace(b@g), z)
            retained = 0.
            for i in range(2):
                xi = np.zeros(3*width)
                xi[i*width:(i+1)*width] = weights[i]
                H = np.diag((xi**2 >= 1e-6*rho).astype(float))
                kept = np.trace(H@b@H@g)
                close(kept, np.trace(H@B(T)))
                close(np.trace(H@b@(np.eye(len(H))-H)@g), 0.)
                coeff = U.T@H@U
                close(kept, (np.exp(-(T-halfgap)*v)[:, None] *
                             coeff**2*np.exp(-halfgap*v)).sum())
                assert kept >= (xi@H@xi)**2-1e-10
                retained += kept
                count += 1
            close(z-retained, math.exp(-.95*T)*(1+(width-1)*math.exp(-.5*T)))
            assert 1-retained/z <= np.exp(-T*v[2:]).sum()/z+1e-10
            # Clipping that is not a whole band still obeys the one-sided bound.
            H = np.diag((xi**2 >= .7*rho).astype(float))
            assert np.trace(H@b@H@g) >= (xi@H@xi)**2-1e-10
    print('EA marked wall trace checks', count)


def cells(bits):
    # Read both zeroth bits, then one site selected by the opposite bit in each row.
    # Decide adaptively which remaining site in each row is to be skipped.
    n, l = bits.shape
    groups = {}
    for i, j in product(range(n), repeat=2):
        u, v = bits[i], bits[j]
        a, b = 1+v[0], 1+u[0]
        g = [x for x in range(1, l) if x != a][v[b]]
        h = [x for x in range(1, l) if x != b][u[a]]
        key = (g, h, tuple(np.delete(u, g)), tuple(np.delete(v, h)))
        groups.setdefault(key, []).append((i, j))
    out = []
    for pairs in groups.values():
        i, j = (np.unique(x) for x in zip(*pairs))
        assert set(product(i, j)) == set(pairs) and len(pairs) == 4
        out.append(np.ix_(i, j))
    return out


def norm(x):
    return x / x.sum()


def cross(P, groups):
    y = np.zeros_like(P)
    for key in groups:
        p = P[key]
        if p.sum() > 0:
            y[key] = np.outer(p.sum(1), p.sum(0))/p.sum()
    return y


def positive_arms():
    bits = np.array(list(product((0, 1), repeat=4)))
    spins = 2*bits-1
    groups = cells(bits)
    count = 0
    wrong = 0
    for jx, jt in ((.11, .43), (.35, .24), (.28, .65)):
        h = (spins*np.roll(spins, 1, axis=1)).sum(1)*jx
        S = np.exp(jt*spins@spins.T+(h[None, :]+h[:, None])/2)
        roots = np.linalg.eigvalsh(S)
        S /= roots[-1]
        assert roots[0] > 0
        for n in range(1, 8):
            L = np.linalg.matrix_power(S, n)
            R = np.linalg.matrix_power(S, 8-n)
            K = np.trace(L@R)
            P = L*R/K
            pi = P.sum(1)
            Q0 = np.outer(pi, pi)
            Y = L/np.sqrt(Q0)
            close((P/Y).sum(), np.sqrt(pi)@R@np.sqrt(pi)/K)
            close((Q0*Y).sum(), np.sqrt(pi)@L@np.sqrt(pi))
            close(P.sum(), 1.)
            if n == 4:
                k = np.sqrt(P/Q0)
                close((k*k*Q0).sum(), 1.)
                assert (k*Q0).sum() <= 1/math.sqrt(K)+1e-12
            # Use an independent artificial label to build a comparison M <= 2 Q.
            factors = np.where(bits[:, 0] == 0, .96, .04)
            M = np.outer(pi*factors, pi*factors)*2
            M += np.outer(pi*(1-factors), pi*(1-factors))*2
            assert (M <= 2*Q0+1e-12).all()
            Px, Mx = cross(P, groups), cross(M, groups)
            close(Px.sum(), 1.)
            du = dv = da = 0.
            for key in groups:
                p, m, q = P[key], M[key], Q0[key]
                du += np.abs((p-m).sum(1)).sum()
                dv += np.abs((p-m).sum(0)).sum()
                da += abs(p.sum()-m.sum())
                f, g = m.sum(1)/q.sum(1), m.sum(0)/q.sum(0)
                close(Mx[key]/q, np.outer(f, g)/(m.sum()/q.sum()))
                true_cross = np.zeros_like(p)
                for a, b, c, d in product(range(2), repeat=4):
                    true_cross[a, d] += p[a, b]*p[c, d]/p.sum()
                close(Px[key], true_cross)
                ratio = lambda z: math.log(z[0, 0]*z[1, 1]/(z[0, 1]*z[1, 0]))
                close(ratio(L[key]), ratio(Y[key]))
                wrong += int(np.max(np.abs(m.sum()/q.sum()-1)) > .2)
                count += 1
            assert np.abs(Px-Mx).sum() <= 3*da+du+dv+1e-12
            for threshold in np.linspace(.1, 2., 25):
                E = Mx > threshold*Q0
                assert Mx[E].sum() <= 4*math.sqrt(Q0[E].sum())+1e-10
    print('EA adaptive positive-arm branches', count, 'nonunit residual denominators', wrong)
    assert wrong > 0


def masked_spectrum():
    # Class + parity on three signs, unequal heat exponents in the two classes.
    bits = np.array(list(product((0, 1), repeat=4)))
    cls = bits[:, 0]
    par = bits[:, 1:].sum(1) % 2
    groups = cells(bits)
    count = 0
    for gap, slope in ((.7, .15), (.25, .9), (.4, 25.)):
        E = np.array([0., gap, slope, slope+.64])
        basis = np.zeros((len(bits), 4))
        for c in (0, 1):
            basis[:, 2*c] = (cls == c)/math.sqrt(8)
            basis[:, 2*c+1] = (cls == c)*(1-2*par)/math.sqrt(8)
        close(basis.T@basis, np.eye(4))
        pi = (basis**2)@norm(np.exp(-4*E))
        for s, shift in product((3.85, 4., 4.23), (0, 1)):
            p = norm(np.exp(-s*E))
            D = (basis*(np.sqrt(p)*np.array([1, (-1)**shift]*2)))@basis.T
            close((D**2).sum(), 1.)
            P = D**2
            recovered = []
            for c in (0, 1):
                w = p[2*c:2*c+2].sum()
                rec = None
                for key in groups:
                    i, j = key
                    if cls[i[0, 0]] != c or cls[j[0, 0]] != c:
                        continue
                    x = D[key]/np.linalg.norm(D[key])
                    a = np.linalg.svd(x, compute_uv=False)**2
                    close(a, p[2*c:2*c+2]/w)
                    # Change to the fixed pi reference rather than the heated one.
                    kernel = D/np.sqrt(np.outer(pi, pi))
                    lifted = kernel[key]*np.sqrt(np.outer(norm(pi[i.ravel()]),
                                                         norm(pi[j.ravel()])))
                    close(lifted/np.linalg.norm(lifted), x)
                    if rec is None:
                        rec = w*a
                    count += 1
                recovered.extend(rec)
            close(sorted(recovered), sorted(p))
            # With a density containing a hidden parity, partial reports have
            # product rows and columns inside each class, including after routing.
            M = np.zeros_like(P)
            for c in (0, 1):
                mask = (cls == c).astype(float)
                M += p[2*c:2*c+2].sum()*np.outer(norm(mask), norm(mask))
            close(cross(P, groups), M)
            assert (p[:2].sum()**2+p[2:].sum()**2 <= 1+1e-14)
            if slope < 1:
                assert p[:2].sum()**2+p[2:].sum()**2 < .99
    print('EA masked two-class adaptive spectra', count)



def simultaneous_missing():
    count = 0
    for m in range(2, 8):
        bits = np.array(list(product((0, 1), repeat=m)))
        n = len(bits)
        parity = bits.sum(1) % 2
        eta = 1/(4*n)
        # Shared residual event independent of the number of queried masks.
        good = (1-eta)*2/n**2*(parity[:, None] == parity)
        pi = np.full(n, (1-eta)/n)
        pi[0] += eta
        # On the common exceptional event, replace the zero input by a uniform row.
        coupled = good.copy()
        coupled[0] += eta/n
        coupled *= 1-eta
        coupled[:, 0] += eta*pi  # One shared coin resets the neighbor to zero.
        for skip in range(m):
            index = np.delete(bits, skip, axis=1) @ (2**np.arange(m-1))
            for cell in range(n//2):
                row = index == cell
                close(coupled[row].sum(0), pi[row].sum()*pi)
            count += 1
        # Fixed-mask TV errors can all be small while an adaptive mask is perfect.
        joint = np.zeros((m, n, 2))
        for j in range(m):
            joint[j, np.arange(n), parity ^ bits[:, j]] = 1/(m*n)
        routed = 0.
        for skip in range(m):
            index = np.delete(bits, skip, axis=1) @ (2**np.arange(m-1))
            gap = 0.
            for cell in range(n//2):
                y = joint[:, index == cell, :].sum(1)
                gap += np.abs(y-y.sum(1)[:, None]/2).sum()/2
                routed += y[skip].max()
            close(gap, 1/(2*m))
        close(routed, 1.)
        # Conditional information tensorization for a genuinely independent input.
        py = np.zeros((n, 2))
        py[:, 1] = (.12+.61*parity+.19*bits[:, -1])/n
        py[:, 0] = 1/n - py[:, 1]
        def mi(p):
            return (p*np.log(p/np.outer(p.sum(1), p.sum(0)))).sum()
        individual = sum(mi(np.stack([py[b == k].sum(0) for k in (0, 1)]))
                         for b in bits.T)
        assert individual <= mi(py)+1e-13
    print('EA simultaneous couplings and adaptive-mask controls', count)


def group(name):
    if name == 'cyclic':
        mul = (np.arange(3)[:, None]+np.arange(3)) % 3
    else:
        from itertools import permutations
        g = list(permutations(range(3)))
        mul = np.array([[g.index(tuple(x[i] for i in y)) for y in g] for x in g])
    return mul, np.argmin(mul, axis=1)


def face_transfer():
    count = 0
    for name in ('cyclic', 'permutation'):
        G, inv = group(name)
        n = len(G)
        ids = np.arange(n)
        unit = ids.copy()
        conjugate = inv.copy() if n == 3 else G[G[1, :], inv[1]]
        zero = np.zeros(n, dtype=int)
        u, z, v, w = np.ix_(ids, ids, ids, ids)
        # All densities are relative to uniform probability Haar.
        def face(alpha, speed):
            y = G[G[G[u, alpha[w]], inv[z]], inv[v]]
            return 1-speed+n*speed*(y == 0)

        def tx(W):
            # m = 2. Both internal horizontal labels are integrated.
            return (np.einsum('abcd,baef->cedf', W, W, optimize=True)
                    .reshape(n*n, n*n)/n**4)

        def rt(W):
            # l = 3. Each of three shared vertical labels is counted once.
            return (np.einsum('abcd,efdg,higc->aehbfi', W, W, W, optimize=True)
                    .reshape(n**3, n**3)/n**6)

        for alpha, alpha2, s, expected in (
                (unit, unit, 1., True), (conjugate, conjugate, 1., n == 6),
                (unit, conjugate, .37, False), (unit, zero, .78, False),
                (zero, zero, 1., False)):
            W = s*face(alpha, .52)+(1-s)*face(alpha2, .32)
            X, R = tx(W), rt(W)
            close(R, R.T)
            assert np.linalg.eigvalsh(R)[0] >= -1e-11
            assert (np.allclose(X, X.T) and np.linalg.eigvalsh(X)[0] >= -1e-11) == expected
            close(np.trace(R@R), np.trace(X@X@X))
            if expected:
                p = np.arange(n**3).reshape((n,)*3).transpose(1, 2, 0).ravel()
                close(R[:, p], R)
                # Three irreducibles in either group.
                c = s*.52+(1-s)*.32
                close(np.linalg.eigvalsh(R)[-3:], [c**3, c**3, 1])
                close(np.trace(R@R), 1+2*c**6)
            if n == 3 and alpha is conjugate:
                assert np.linalg.eigvalsh(X)[0] < -.01
            count += 1
        if n == 6:
            # Mix distinct inner automorphisms, retaining only sign and trivial.
            sign = np.array([1, -1, -1, 1, 1, -1])
            close(sign[G], np.outer(sign, sign))
            F = 0.
            for alpha in (unit, conjugate):
                y = G[G[G[u, alpha[w]], inv[z]], inv[v]]
                F = F + .5*(1+.44*sign[y])
            X, R = tx(F), rt(F)
            close(X, X.T)
            assert np.linalg.eigvalsh(X)[0] >= -1e-11
            close(np.trace(R@R), 1+.44**6)
            close(R[:, p], R)
            count += 1
    print('EA independent face contractions, cyclic and nonabelian', count)


def force_checks():
    # Deterministic finite inner states in S^3. Each endpoint occurs in one
    # electric half-trace at either side. The dotted product is Re(u v^{-1}).
    j = np.arange(1, 16.)
    Z = np.stack((np.cos(.64*j), np.sin(.93*j), np.cos(1.4*j), np.sin(.4*j)), 1)
    Z /= np.linalg.norm(Z, axis=1, keepdims=True)
    nodes, weights = np.polynomial.legendre.leggauss(17)
    nodes, weights = (nodes+1)/2, weights/2
    count = 0
    for beta, scale in product((.6, 1.2, 2.7), (.48, .7, 1.1, 1.7)):
        def edge(a, b, lam):
            u = np.array([np.cos(a), np.sin(a), 0., 0.])
            du = np.array([-np.sin(a), np.cos(a), 0., 0.])
            v = np.array([np.cos(b), 0., np.sin(b), 0.])
            dv = np.array([-np.sin(b), 0., np.cos(b), 0.])
            w = np.exp(beta*(Z@(u+v)) + lam*np.cos(j))
            p = norm(w)
            da, db = Z@du, Z@dv
            return (np.log(w.sum()), p@da, p@db,
                    beta**2*(p@(da*db)-(p@da)*(p@db)))

        def pair(a, b, r):
            L = edge(a, b, r)
            R = edge(a, b, 2*r)
            return L[0]+R[0]+.47*np.sin(a), beta*(L[1]+R[1])+.47*np.cos(a)
        a, b = .49, .77
        odds = (edge(a, b, scale)[0]+edge(0., 0., scale)[0]
                -edge(a, 0., scale)[0]-edge(0., b, scale)[0])
        cov = sum(w*x*edge(a*t, b*s, scale)[3] for w, t in zip(weights, nodes)
                  for x, s in zip(weights, nodes))
        close(odds, a*b*cov)
        h = 1e-5
        models = (-scale, .35, 1.05)
        def mixed(t):
            return norm(np.exp([pair(t, b, lam)[0] for lam in models]))
        p = mixed(a)
        d = np.array([pair(a, b, lam)[1] for lam in models])
        score = np.log(mixed(a+h)/mixed(a-h))/(2*h)
        close(score, d-p@d, 2e-9)
        J = np.array([edge(a, b, r)[1]+edge(a, b, 2*r)[1] for r in models])
        close(np.sum(p*score**2)/(4*beta), beta*np.sum(p*(J-p@J)**2)/4, 2e-9)
        count += 1
    print('EA two-boundary covariances and posterior Fisher checks', count)


def clocks():
    k, q, n = 2, 8, 3
    def F(t):
        return np.stack([np.ones_like(t), np.cos(2*np.pi*t), np.sin(2*np.pi*t)],
                        axis=-1)/math.sqrt(2)
    def annulus(h):
        return .99/(4*q)*(1/3)**h
    count = 0
    for origin in np.arange(7)/7:
        centers = F(origin+np.arange(q)/q)
        for labels in product(range(q*n), repeat=k):
            for signs in product((-1., 1.), repeat=k):
                for slot, (symbol, sign) in enumerate(zip(labels, signs)):
                    shift, clock = divmod(symbol, n)
                    h = n*slot+clock
                    r = .71*annulus(h)
                    loc = origin + shift/q + sign*math.asin(r/math.sqrt(2))/math.pi
                    d = np.linalg.norm(centers-F(loc), axis=1)
                    assert np.argmin(d) == shift
                    assert annulus(h+1) < d.min() <= annulus(h)
                count += 1
    # If exactly the first unobserved slot is selected adaptively,
    # an independent uniform symbol there still costs a factor 1/(qn).
    miss, correct = 0, 0
    for i, j, l in product(range(q*n), repeat=3):
        if i % 7 == 0:
            continue
        miss += 1
        correct += (j == (i+l) % (q*n)) if i % 2 else (l == (i+j) % (q*n))
    assert correct*q*n == miss
    print('EA annular shifts and two-slot timing combinations', count)


def limits():
    for a in (2**-13, 2**-17):
        for ratio in (1, 2, 8, 32, 256):
            close(2/a*math.asinh(math.sin(math.pi*a/ratio)), 2*math.pi/ratio, 1e-6)
        beta = 9*math.log(1/a)
        assert 4*math.sin(math.pi*a)**2*beta < .01 < 1/(a*a*beta)
        assert (1/beta)**.5 > 100*a
    for j in range(8):
        close(math.sin(j*math.pi/2)**2+math.cos(j*math.pi/2)**2, 1.)
    close(8*math.sin(math.pi/4)**2, 4.)
    print('EA geometric and bare-scale controls', 23)


def main():
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    exact()
    wall_spectra()
    positive_arms()
    masked_spectrum()
    simultaneous_missing()
    face_transfer()
    force_checks()
    clocks()
    limits()
    if '--lean' in sys.argv:
        lean()
    print('EA checks passed')


if __name__ == '__main__':
    main()
