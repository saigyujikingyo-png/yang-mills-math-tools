"""Finite DL checks. Local, deterministic, no chain or output files."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction
from itertools import combinations_with_replacement, product
from functools import lru_cache
import math
from pathlib import Path
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    packages = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert packages, "Need the existing VerifiedCore Mathlib cache"
    path = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, packages)))
    run = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(path)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, env=env)
    print(run.stdout, end="")
    run.check_returncode()
    code = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom)\b", code)
    thms = re.findall(r"^theorem (\w+)", code, re.MULTILINE)
    out = re.findall(r"'Shift213\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    out += [(name, "") for name in re.findall(
        r"'Shift213\.(\w+)' does not depend on any axioms", run.stdout)]
    assert len(thms) == len(set(thms)) == 96
    assert sorted(thms) == sorted(name for name, _ in out)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}
               for _, ax in out)
    print("Lean", release, len(out), "declarations, standard axioms only")


def close(x, y, tol=2e-9):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def le(x, y, eps=3e-9):
    assert np.all(np.asarray(x) <= np.asarray(y) + eps*(1+np.abs(y))), (x, y)


def fourier():
    # Integrate the class angle and compare to an independent Laurent series.
    def coeff(j, k):
        power = (k/2)**j/math.factorial(j)
        result = power
        for r in range(1, 220):
            power *= (k/2)**2/(r*(j+r))
            result += power
        return result

    angle = (np.arange(8192)+.5)*math.pi/8192
    s = np.sin(angle)
    cs = np.cos(angle)
    ds = np.arange(1, 52)
    char = np.sin(ds[:, None]*angle[None, :])/s
    count = 0
    for k in (.03, .5, 1., 3., 6., 12., 20., 30., 60., 100.):
        raw = np.exp(k*(cs-1))*s**2
        c = (char@raw)/(raw.sum()*ds)
        b = np.array([coeff(d, k)/coeff(1, k) for d in ds.tolist()])
        close(c, b)
        gamma = 2*k/(2*k+3)
        le(b, gamma**(ds-1))
        for j in range(1, len(ds)):
            # The weight here already includes the Jacobian du/sqrt(1-u^2).
            weight = raw*s**(2*j-2)
            mean = weight@cs/weight.sum()
            close(mean, b[j]/b[j-1])
            close((2*j+1)*mean, k*(weight@(s**2))/weight.sum())
            le(mean, 2*k/(2*k+2*j+1))
            count += 1
        for n in (2, 5, 20, 100, 500):
            t = gamma**n
            bound = (1+t)/(1-t)**3 - 1
            le(np.abs((ds*b**n)@char-1).max(), bound)
            le(abs(np.sum(ds**2*b**n)-1), bound)
    # Two neighboring lines of Ising spins are correlated in each layer.
    # Compare joint holonomy bounds to explicit convolution, without multiplying
    # the unconditional one-line distributions.
    entries = np.array(list(product((-1, 1), repeat=2)))
    tables = 0
    rng = np.random.default_rng(2130213)
    for n in (1, 2, 3, 5, 7, 12):
        for _ in range(30):
            v = np.array([0., 0., 0., 1.])
            err = np.ones(2)
            for _ in range(n):
                a, b, c = rng.uniform(-.6, .6, 3)
                p = np.exp(entries@[a, b]+c*np.prod(entries, axis=1))
                p /= p.sum()
                u = np.zeros_like(v)
                for i in range(4):
                    for j in range(4):
                        u[3 ^ i ^ j] += v[i]*p[j]
                v = u
                err *= np.tanh(np.abs([a, b])+abs(c))
            le(np.prod(1-err), 4*v)
            le(4*v, np.prod(1+err))
            tables += 1
    print("SU(2) multipliers", count, "joint two-line convolutions", tables)


def kroncross(M):
    r, s = M.shape
    return np.einsum("il,kj->ijkl", M, M).reshape(r*s, r*s)


def ratio(M):
    return kroncross(M)/np.outer(M.ravel(), M.ravel())


def fourth(F):
    K = F@F.conj().T
    return np.sum(abs(K)**2)


def angular_and_rank():
    rng = np.random.default_rng(16521)
    ph, ss, negnoise = 0, 0, 0
    for _ in range(256):
        r, s = rng.integers(2, 10, 2)
        M, N = np.exp(rng.normal(size=(2, r, s))*1.3)
        p = M*N
        p /= p.sum()
        q = p.ravel()
        Q, Qp = np.outer(q, q), kroncross(p)
        x, y = -np.log(ratio(M))/2, -np.log(ratio(N))/2
        rho = np.sqrt(Q*Qp)
        close(rho*np.exp(x+y), Q)
        B = rho.sum()
        close(fourth(np.sqrt(p)), B)
        L = ratio(M)
        C = (1+(Q*L).sum())/2
        R = (Q*np.minimum(1, L)).sum()
        close((rho*np.cosh(x)*np.cosh(y)).sum(), C)
        close((rho*np.exp(-abs(x))*np.cosh(y)).sum(), R)
        le(B/(2*math.log(2*C/B)), R)
        for a in (0., .125, .5, .7, 1.):
            ma = (Q*L**a).sum()
            close((rho*np.cosh((1-2*a)*x+y)).sum(), ma)
            le(B, ma)
        for t in (0., .1, 1., 2., 5., 13., 29.):
            phi = (rho*np.exp(1j*t*x)).sum()
            close(phi, fourth(np.sqrt(p)*M**(1j*t/2)))
            # The unweighted and tilted transforms need not agree.
            if (Q*np.sqrt(L)*np.cos(t*x)).sum() < -1e-6:
                negnoise += 1
            le((rho*np.exp(-abs(x-t))).sum(), (rho*np.exp(-abs(x))).sum())
            if t:
                v = abs(x)
                val = np.where(v <= t, 2-2*math.exp(-t)*np.cosh(v),
                               np.exp(t-v)-np.exp(-t-v))
                le(2*(B-C*math.exp(-t)), (rho*val).sum())
                le((rho*val).sum(), 2*t*R)
            ph += 1
        for alpha in (.25, .5, 1.):
            u = np.exp(rng.normal(size=r))
            v = np.exp(rng.normal(size=s))
            F = u[:, None]*M**alpha*v[None, :]
            U, S, V = np.linalg.svd(F, full_matrices=False)
            K = L**alpha
            rows = K@q
            close(ratio(F), K)
            sq = np.sqrt(q/rows)
            le(abs(np.linalg.eigvalsh(K*np.outer(sq, sq))).max(), 1)
            w = np.einsum('ai,kc,i,k->acik', U, V, np.sqrt(S), np.sqrt(S))
            w /= F[:, :, None, None]
            w = w.reshape(r*s, len(S), len(S))
            close(K, np.einsum('xij,yji->xy', w, w))
            for j in sorted({1, 2, len(S)}):
                Dj = j*(j+1)//2
                tail = w.copy()
                tail[:, :j, :j] = 0
                T = np.sum(tail**2, axis=(1, 2))
                good = np.maximum(1-T, 0)
                le(q@(good/rows), Dj)
                le((q@np.sqrt(good))**2/Dj, q@rows)
                for eta in (.01, .35, .7, 1.):
                    le((q@(T <= 1-eta))**2*(eta/Dj)**(1/alpha), R)
                ss += 1
    for n in range(1, 101):
        avg = np.convolve(np.ones(n+1)/(n+1), np.ones(n+1)/(n+1))
        diff = np.subtract.outer(np.arange(len(avg)), np.arange(len(avg)))
        c = avg@(2.**(-np.abs(diff)))@avg
        le(1/(2*n+1), c)
        le(c, 3/(n+1))
        w = 8.**(-n)
        u = (n+1)/((2-2.**(-n))*2.**(n/2))
        B = w+(1-w)*u**4
        R = w+(1-w)*u**4*c
        le(B/(2*math.log(2/B))/R, 1)
    print("Fourier/Hellinger identities", ph, "scaled spectral cuts", ss,
          "broad-scale positive tables", 100, "negative tilted values", negnoise)


def balanced():
    # Work in weighted Euclidean coordinates. This iteration provides
    # stationary tables, without assuming a uniform convergence rate.
    rng = np.random.default_rng(7791)
    count, terms, residual = 0, 0, 0.
    for alpha in (.25,.5,.75,1.):
        for idx in range(24):
            r,s = rng.integers(2,8,2)
            M,N = np.exp(rng.normal(size=(2,r,s))*.8)
            if idx==0:
                M = np.outer(M[:,0], M[0])
            p = M*N
            p /= p.sum()
            mu,nu = p.sum(axis=1),p.sum(axis=0)
            x, y = np.zeros(r), np.zeros(s)
            for _ in range(1500):
                F = np.exp(x[:,None]+y[None,:])*M**alpha
                U,S,V = np.linalg.svd(F*np.sqrt(np.outer(mu,nu)), full_matrices=False)
                z = S.sum()
                a = (U**2@S)/(z*mu)
                b = (S@V**2)/(z*nu)
                err = max(abs(a-1).max(), abs(b-1).max())
                if err<5e-12:
                    break
                x -= .3*(np.log(a)-mu@np.log(a))
                y -= .3*(np.log(b)-nu@np.log(b))
            assert err<1e-10
            residual = max(residual,err)
            close(x@mu, 0.)
            close(y@nu, 0.)
            psi = F/z
            gap = np.log(z)-alpha*np.sum(p*np.log(M))
            close(-np.sum(p*np.log(psi)), gap)
            le(psi, 1.)
            R = p.ravel()@np.minimum(1,ratio(M))@p.ravel()
            power = p.ravel()@(ratio(M)**alpha)@p.ravel()
            for j in range(1,len(S)+1):
                aa = (U[:,:j]**2@S[:j])/(z*mu)
                bb = (S[:j]@V[:j]**2)/(z*nu)
                delta = np.maximum(0, np.outer(a,b)-np.outer(aa,bb))
                tail = S[j:].sum()/z
                close(np.sum(p*delta), 1-np.sum(p*np.outer(aa,bb)))
                le(np.sum(p*delta), 2*tail)
                Tk = delta/psi**2
                lo = max(0.,np.exp(-gap)-np.sqrt(2*tail))
                D = j*(j+1)//2
                le(lo, np.sum(p*np.sqrt(np.maximum(1-Tk,0))))
                le(lo**2/D,power)
                for eta in (.2,.5,.95):
                    prob = max(0.,np.exp(-2*gap)-2*tail/(1-eta))
                    le(prob, np.sum(p*(Tk<=1-eta)))
                    le(prob**2*(eta/D)**(1/alpha), R)
                terms += 1
            count += 1
    print("balanced positive tables", count, "head cuts", terms,
          "max stationarity residual", residual)


def clipped():
    # Find all possible stationary points in relative interiors of subfaces.
    rng = np.random.default_rng(2268)
    ncases, subsets, realbad = 0, 0, 0
    for complex_ in (False, True):
        for rank in (1, 2, 3):
            D = rank**2 if complex_ else rank*(rank+1)//2
            for _ in range(16):
                x = rng.normal(size=(3, rank))
                y = rng.normal(size=(rank, 3))
                if complex_:
                    x = x+1j*rng.normal(size=x.shape)
                    y = y+1j*rng.normal(size=y.shape)
                F = x@y
                K = ratio(F)
                assert np.sum(np.linalg.eigvalsh(K.real)>1e-7) <= D
                U = np.minimum(abs(K), 1)
                np.fill_diagonal(U, 1.)
                if np.linalg.matrix_rank(U, tol=1e-7)>D:
                    realbad += 1
                for mask in range(1, 1 << 9):
                    ix = [i for i in range(9) if mask >> i & 1]
                    T = U[np.ix_(ix, ix)]
                    if len(ix)>1 and np.any(T[np.triu_indices(len(ix), 1)]>=1-1e-12):
                        continue
                    vec = np.linalg.lstsq(T, np.ones(len(ix)), rcond=None)[0]
                    if np.min(vec)<=0:
                        continue
                    vec /= vec.sum()
                    le(1/D, vec@T@vec)
                    subsets += 1
                ncases += 1
    assert realbad > 0
    print("signed/complex clipped ranks", ncases, "stationary supports", subsets,
          "full clipped ranks above inertia bound", realbad)


def product_chain(mats):
    out = np.eye(len(mats[0]))
    for mat in mats:
        out = out@mat
    return out


def low_crossing(parts, propagate):
    # The marker sees a first-arm value only, breaking arm symmetry.
    (ar, cr) = np.indices((4, 4))
    shifts = np.array([(-.7, 1.), (-1., 2.), (-2., 4.), (0., .03),
                       (-.5, .4), (.4, .2), (-1., .05), (-.1, .25)])
    d, q = shifts[:, :, None, None].transpose(1, 0, 2, 3)
    total = np.zeros((2, len(q), 6))
    order = np.zeros((2, 11))
    diff = 0
    for w, joint in parts.items():
        p = joint.reshape(2,2,2,2)/joint.sum()
        direct, cross = p.sum(axis=(1,3)), p.sum(axis=(1,2))
        close(p.sum(axis=(0,2)), direct)
        close(p.sum(axis=(0,3)), cross)
        base = np.outer(direct.sum(axis=1), direct.sum(axis=0))
        close(cross.sum(axis=0), direct.sum(axis=0))
        close(cross.sum(axis=1), direct.sum(axis=1))
        u, ux = np.log(direct/base), np.log(cross/base)
        diff = max(diff, np.max(np.abs(u-ux)))
        m = propagate(w)
        k = np.kron(m, m)
        L = k[:,[0,2,1,3]]/k
        marker = (ar//2==1)
        for i, indicator in enumerate((np.ones_like(ar), marker)):
            p0, p1 = joint*indicator, joint[:,[0,2,1,3]]*indicator
            c0 = p0*L
            # Avoid assigning a value to a zero-density ratio.
            mask = (p1>0)
            order[i] += [p0.sum(), c0.sum(), np.sum(c0[mask]**2/p1[mask]),
                         np.sqrt(p0*p1).sum(), np.minimum(p0,p1).sum()/2,
                         np.minimum(p0,c0).sum(), (p0*L**.25).sum(),
                         (p0*np.sqrt(L)).sum(), (p0*L**(2/3)).sum(),
                         (p0*L**.8).sum(), (p0*L**.98).sum()]
        for row, (a, c, cx) in enumerate(((ar//2, cr//2, cr%2), (ar%2, cr%2, cr//2))):
            U, Ux, guess = u[a,c], ux[a,cx], u[a,cx]
            close(np.sum(joint*np.exp(guess-Ux)), joint.sum())
            vals = [marker & (U <= d+q),
                    marker * (guess <= d+q) * L,
                    (guess > Ux+q),
                    marker * (Ux <= d) * np.minimum(1,L),
                    marker * (Ux <= d) * np.sqrt(L),
                    marker * (Ux <= d) * L**.25]
            total[row] += np.stack([(joint*v).sum(axis=(-1,-2)) for v in vals], axis=1)
    assert diff > .001
    pi, tilted, bad, accept, half, quarter = np.moveaxis(total, -1, 0)
    le(tilted, np.sqrt(pi))
    le(bad, np.exp(-q.ravel()))
    le(accept, np.sqrt(pi)+np.exp(-q.ravel()))
    le(half, pi**.25+np.exp(-q.ravel()*.5))
    le(quarter, pi**.125+np.exp(-q.ravel()*.75))
    for rec in order:
        mass, theta, second, F, e, R = rec[:6]
        le(second, mass)
        le(theta, mass)
        le(F, theta)
        le(e+.5*(theta-np.sqrt(max(theta**2-F**2,0))), R)
        le(R, e+np.sqrt(mass*e))
        for val, a in zip(rec[6:], (.25, .5, 2/3, .8, .98)):
            le(F, val)
            le(val, mass**(1-a)*F**min(a,2*(1-a))*theta**max(3*a-2,0))
    print("crossed scores", len(parts), "max log gap", round(diff, 6),
          "local F,e", order[0,3:5])
    return order[0]


def caps():
    # Test pointwise conditional chain rules, with no Markov assumptions.
    rng = np.random.default_rng(90604)
    for _ in range(40):
        p = np.exp(rng.normal(size=(2,)*10))
        p /= p.sum()
        def logp(X):
            return np.log(p.sum(axis=tuple(i for i in range(p.ndim) if i not in X),
                                keepdims=True))

        def info(X,Y,Z=()):
            return logp(X+Y+Z)+logp(Z)-logp(X+Z)-logp(Y+Z)

        U, A, C, V, B, D = (0,), (1,2), (3,4), (5,), (6,7), (8,9)
        lam1, lam2 = info(A,C,U), info(B,D,V)
        exact = info(A+B,C+D,U+V)
        sides = (lam1+lam2+info(U+A+C,V+B+D)+info(U,V)
                 -info(U+A,V+B)-info(U+C,V+D))
        close(exact, sides)
        for w, a, c in ((U,A,C),(V,B,D)):
            sa,ba,sc,bc = [(i,) for i in a+c]
            close(info(a,c,w), info(ba,c,w)+info(sa,bc,w+ba)+info(sa,sc,w+ba+bc))
            close((p*np.exp(-info(a,c,w))).sum(), 1.)
    print("cap splits", 40, "binary ten-coordinate joint laws")


def gap_order(S, T, l, parts, propagate):
    # All bottom symbols inside the interval now form the missing block.
    # This toy has no x-keys. The unrestricted gap density comparison is exact.
    levels, vecs = np.linalg.eigh(S)
    root, xi = levels[-1], abs(vecs[:,-1])
    base = np.outer(xi,xi)
    rho_pair = base**2
    heat = np.linalg.matrix_power(S/root, l)
    back = np.linalg.matrix_power(S/root, T-l)
    Z = np.sum(heat*back)
    swap = np.arange(len(S)).reshape(-1,2,2).swapaxes(1,2).ravel()
    close(xi, xi[swap])
    D, A, O = [np.zeros_like(S) for _ in range(3)]
    H = actual = 0.
    direct_g, cross_g = {}, {}
    mid = l//2
    for w, mass in parts.items():
        ix = np.ix_(4*w[0]+np.arange(4), 4*w[-1]+np.arange(4))
        m = propagate(w)
        k = np.kron(m,m)/root**l
        across = k[:,[0,2,1,3]]
        full = heat[ix]
        reverse = full[:,[0,2,1,3]]
        close(mass, k*back[ix]/Z)
        r = reverse/full
        P, Q = k/full, across/reverse
        close(Q*r, P*(across/k))
        D[ix] += P
        A[ix] += np.sqrt(P*Q)
        O[ix] += np.minimum(P,Q)
        H += np.sum(base[ix]*np.sqrt(k*across))
        actual += np.sum(base[ix]*np.minimum(k,across))
        key = w[:mid]+w[mid+1:]
        direct_g[key] = direct_g.get(key,0)+P
        cross_g[key] = cross_g.get(key,0)+Q
    close(D, 1.)
    for w in direct_g:
        ix = np.ix_(4*w[0]+np.arange(4), 4*w[-1]+np.arange(4))
        x = np.kron(propagate(w[:mid]), propagate(w[:mid]))
        y = np.kron(propagate(w[mid:]), propagate(w[mid:]))
        ig = np.ix_(4*w[mid-1]+np.arange(4), 4*w[mid]+np.arange(4))
        gap = (S@S)[ig]
        mc = x@gap@y
        rc = (x@gap[:,[0,2,1,3]]@y)/mc
        close(rc, mc[:,[0,2,1,3]]/mc)
        rs = heat[ix][:,[0,2,1,3]]/heat[ix]
        close(rc/rs, cross_g[w]/direct_g[w])
        joint = mc*back[ix]
        close(joint[:,[0,2,1,3]]/joint, rc*back[ix][:,[0,2,1,3]]/back[ix])
    le(O,A)
    le(A*A/2,O)
    hs = np.sqrt(heat*heat[:,swap])
    close(H, np.sum(base*A*hs))
    le(np.sum(base*O*np.minimum(heat,heat[:,swap])),actual)
    le(actual,np.sum(base*O*np.maximum(heat,heat[:,swap])))
    a, b = np.sum(rho_pair*A), np.sum(rho_pair*O)
    z2 = np.sum(heat**2)
    le(H, np.sqrt(z2*a))
    le(actual, np.sqrt(2*z2*b))
    kmin = np.minimum(heat,heat[:,swap])/base
    for eta in (.01,.05,.25,.5,.75):
        Delta = np.sum(rho_pair*(kmin<eta))
        le(eta*(a-Delta),H)
        le(eta*(b-Delta),actual)
    print("gap posterior, independent A,omega", round(a,7), round(b,7),
          "open m1/2,R", round(H,7), round(actual,7))


def finite_circle(qsize, l, bx, bt):
    """Two reflected private arms. Sum over all gap and wall states."""
    T = 2*l+2
    mid = l//2
    states = np.array(list(product((-1., 1.), repeat=2)))
    if qsize == 2:
        states = states[[0, 3]]
    assert len(states)==qsize
    edge = np.array([-1., 1.])
    M = np.empty((qsize, qsize, 2, 2))
    S = np.empty((4*qsize,)*2)
    # Vertical time order u, a, v, a'. Both copies share u,v.
    for i, j in product(range(qsize), repeat=2):
        left = edge[:, None]*sum(states[i])
        right = edge[None, :]*sum(states[j])
        M[i, j] = np.exp(bx*(np.outer(edge, edge)+states[i]@states[j]/2)
                         +bt*(left+right)/2)
        S[4*i:4*i+4, 4*j:4*j+4] = np.kron(M[i, j], M[i, j])
    bits = np.array([[u, a, v, a2] for u, v in states
                     for a, a2 in product(edge, repeat=2)])
    diag = np.sum(bits*np.roll(bits, 1, axis=1), axis=1)
    close(S, np.exp(bx*bits@bits.T+bt*(diag[:, None]+diag[None, :])/2))
    assert np.linalg.eigvalsh(S).min()>0
    Z = np.trace(np.linalg.matrix_power(S, T))
    flip = np.arange(4*qsize).reshape(qsize, 2, 2).swapaxes(1, 2).ravel()
    theta = np.trace(np.linalg.matrix_power(S, T)[:, flip])/Z
    if qsize==4:
        # Independent t-axis thermal trace for the unrestricted Ising ring.
        xs = np.array(list(product(edge, repeat=T)))
        diag_t = np.sum(xs*np.roll(xs, 1, axis=1), axis=1)
        St = np.exp(bt*xs@xs.T+bx*(diag_t[:, None]+diag_t[None, :])/2)
        close(np.trace(np.linalg.matrix_power(St, 4))/Z, 1.)
    diag2 = np.sqrt(np.diag(S@S)).reshape(qsize, 4)
    J = np.trace(S@S)**2/Z
    # Unnormalized transfer here. The root cancels from the following expression.
    J *= np.linalg.eigvalsh(S).max()**(T-4)
    def propagate(w):
        if len(w)==1:
            return np.eye(2)
        return product_chain([M[i, j] for i, j in zip(w, w[1:])])

    @lru_cache(maxsize=None)
    def interval(w):
        pre, post = propagate(w[:mid]), propagate(w[mid+1:])
        upper_x = np.kron(pre, pre)@diag2[w[mid-1]]
        upper_y = diag2[w[mid+1]]@np.kron(post, post)
        ms = [propagate(w[:mid]+(b,)+w[mid+1:]) for b in range(qsize)]
        ks = np.stack([np.kron(m, m) for m in ms], axis=-1)
        k = ks.sum(axis=-1)
        le(k, np.outer(upper_x, upper_y))
        cond = ks/k[:, :, None]
        # Exact local posterior for the two orderings.
        across = ks[:,[0,2,1,3],:]
        cx = cond[:,[0,2,1,3],:]
        r = k[:,[0,2,1,3]]/k
        L = across/ks
        A = np.sum(np.sqrt(cond*cx), axis=-1)
        O = np.sum(np.minimum(cond,cx), axis=-1)
        R = np.sum(cond*np.minimum(1,L), axis=-1)
        close(cond*L, r[:,:,None]*cx)
        close(np.sum(cond*np.sqrt(L),axis=-1), np.sqrt(r)*A)
        le(np.minimum(1,r)*O, R)
        le(A**2/2,O)
        le((1+r-np.sqrt(np.maximum(0,(1+r)**2-4*r*A*A)))/2,R)
        # Three trials. Only the third depends on both a and Y.
        fixed = np.full_like(cond, qsize**-.5)
        marginal = np.sqrt(np.mean(cond.reshape(2, 2, 4, qsize), axis=0))
        marginal = np.tile(marginal, (2, 1, 1))
        index = np.indices(cond.shape)
        sign = np.exp(1j*np.pi/3*(index[0]*index[1]+2*index[2]))
        both = np.sqrt(cond)*sign
        tests = np.stack([fixed, marginal, both])
        close((abs(tests)**2).sum(axis=-1), 1.)
        overlap = (np.sqrt(cond)*abs(tests)).sum(axis=-1)
        return np.array(ms), k, cond, upper_x, upper_y, tests, overlap

    reflected = [i % T for i in range(0, -l-1, -1)]
    sums = np.zeros(9)
    hh, hh_pair = np.zeros(3), np.zeros(3)
    Ccost = np.zeros(3)
    order_cost = np.zeros((2,6))
    rank = np.array([1., 1., 2.])
    tail = np.zeros(4)
    trialK, u = 1.14, .94
    parts = {}
    count = 0
    for raw in product(range(qsize), repeat=T-2):
        w = [-1]*T
        values = iter(raw)
        for i in range(T):
            if i not in [mid, T-mid]:
                w[i] = next(values)
        mp, kp, cp, xp, yp, Ap, Hp = interval(tuple(w[:l+1]))
        mm, km, cm, xm, ym, Am, Hm = interval(tuple(w[i] for i in reflected))
        # The complement connecting Y+ and Y- uses the original transfer.
        back = propagate(w[l:T-l+1])
        midK = np.kron(back, back)
        mass0 = np.einsum("ij,ik,jk->ijk", kp, km, midK)/Z
        mass = mass0[:, :, :, None, None]*cp[:, :, None, :, None]*cm[:, None, :, None, :]
        close(mass.sum(axis=(-1,-2)), mass0)
        for bp in range(qsize):
            key = tuple(w[:mid])+(bp,)+tuple(w[mid+1:l+1])
            parts[key] = parts.get(key, 0)+mass[:,:,:,bp,:].sum(axis=(2,3))
        sums[0] += mass.sum()
        upperg = np.outer(yp, ym)*midK
        upperf = xp*xm
        sums[1] += upperf.sum()*upperg.sum()/Z
        le(mass0, upperf[:, None, None]*upperg[None, :, :]/Z)
        # Check (DL12) against direct products given all twelve (or twenty)
        # bottom spins. Contract both remaining walls to compute DK15.
        for bp, bm in product(range(qsize), repeat=2):
            m, n = mp[bp], mm[bm]@back.T
            z = (m*n).sum()
            wt = z**2/Z
            p = m*n/z
            close(mass[:, :, :, bp, bm].sum(), wt)
            direct = np.kron(m, m)
            across = np.kron(mm[bm], mm[bm])
            pair = mass[:, :, :, bp, bm].sum(axis=2)
            close(pair, direct*(across@midK.T)/Z)
            close(pair, wt*np.kron(p,p))
            L = ratio(m)
            Q = np.outer(p.ravel(), p.ravel())
            vals = [1., (L*Q).sum(), (Q*np.minimum(1,L)).sum(),
                    (Q*np.sqrt(L)).sum(), fourth(np.sqrt(p))]
            sums[2:7] += wt*np.array(vals)
            # A rank-one test for (DL29). It does not see the return.
            A = np.outer(m.sum(axis=1),m.sum(axis=0))/m.sum()
            phi = (A/m).ravel()
            G, Gc = np.outer(phi, phi), kroncross(phi.reshape(2, 2))
            tail += wt*np.array([p.ravel()@(phi>=u),
                                (Q*G**2*(G>trialK)).sum(),
                                (Q*L*Gc*(Gc>trialK)).sum(),
                                (Q*np.minimum(1, ratio(A))).sum()])
            count += 1

        r = kp[:,[0,2,1,3]]/kp
        cx = cp[:,[0,2,1,3],:]
        local = [
            np.sum(np.minimum(cp,r[:,:,None]*cx),axis=2),
            np.sum(np.minimum(cp,cx),axis=2),
            np.sqrt(r)*np.sum(np.sqrt(cp*cx),axis=2),
            np.sum(np.sqrt(cp*cx),axis=2),
            1-r,
            abs(1-r)
        ]
        mark = (np.arange(4)>1)[:,None]
        for i, z in enumerate((1.,mark)):
            order_cost[i] += np.sum(mass0.sum(axis=2)*z*np.array(local),axis=(1,2))
        hh += np.einsum('qij,ijk->q', Hp, mass0)
        hh_pair += np.einsum('qij,qik,ijk->q', Hp, Hm, mass0)
        # z=(public data, a'). Direct singular-value computation.
        for aprime in (0,1):
            ix = np.array([aprime, aprime+2])
            f = upperf[ix]/upperf[ix].sum()
            g = upperg/upperg.sum()
            trial_weight = upperf[ix].sum()*upperg.sum()/Z
            U = (Ap[:, ix, :, None, :, None]*Am[:, ix, None, :, None, :]
                 *np.sqrt(f[:, None, None]*g)[None, :, :, :, None, None])
            U = np.transpose(U, (0,4,5,1,2,3)).reshape(3,-1,2,16)
            m = mass[ix].transpose(3,4,0,1,2).reshape(-1,2,16)
            pz = m.sum(axis=(1,2))
            F = np.sqrt(m/pz[:,None,None])
            close((abs(U)**2).sum(axis=(1,2,3)), 1.)
            su = np.linalg.svd(U, compute_uv=False)
            sf = np.linalg.svd(F, compute_uv=False)
            normu2 = (su**(4/3)).sum(axis=-1)**1.5
            normf4 = (sf**4).sum(axis=-1)
            prod = np.sum(F[None,:,:,:]*abs(U), axis=(-1,-2))
            le(prod, normf4[None,:]**.25*np.sqrt(normu2))
            le(normu2.sum(axis=-1), rank)
            actual = np.einsum('qij,qik,ijk->q', Hp[:,ix], Hm[:,ix], mass0[ix])
            upper = math.sqrt(trial_weight)*prod@np.sqrt(pz)
            le(actual, upper)
            Ccost += trial_weight*normu2.sum(axis=-1)
            sums[7] += normf4@pz
            # After summing over Y except c, the one-arm density is independent of a'.
            projected = (F**2).reshape(-1,2,2,2,4).sum(axis=(3,4))
            tmp = np.stack([mp[i]*(mm[j]@back.T) for i,j in product(range(qsize), repeat=2)])
            tmp /= tmp.sum(axis=(1,2))[:,None,None]
            close(projected, tmp)
            proj4 = (np.linalg.svd(np.sqrt(projected), compute_uv=False)**4).sum(axis=-1)
            le(normf4, proj4)
            sums[8] += proj4@pz

    close(sums[0], 1.)
    close(sum(x.sum() for x in parts.values()), 1.)
    ord0 = low_crossing(parts, propagate)
    gap_order(S, T, l, parts, propagate)
    close(ord0[[0,1,5,7]], sums[[2,3,4,5]])
    le(sums[6], ord0[3])
    le(sums[1], J)
    close(sums[2], 1.)
    close(sums[3], theta)
    close(order_cost[0,[0,2,4]], (sums[4],sums[5],1-theta))
    gap = S@S
    reverse = gap[:,flip]
    outside = np.linalg.matrix_power(S,T-2)
    odd = (np.trace(gap@gap)-np.trace((gap@gap)[:,flip]))/2
    Dg = np.sqrt(max(odd,0)*np.sum(outside**2))/Z
    close(np.sum((gap-reverse)**2)/4, odd)
    le(order_cost[:,5], np.sum(outside*abs(gap-reverse))/Z)
    le(np.sum(outside*abs(gap-reverse))/Z, 2*Dg)
    for u0,v0,u1,v1,bias,err in order_cost:
        le(abs(u0-v0+bias/2), err/2)
        le(abs(u1-v1+bias/2), err/2)
    le(sums[4], sums[5])
    le(sums[6], sums[5])
    le(sums[7], sums[6])
    close(sums[8], sums[6])
    le(hh**2, hh_pair)
    le(hh_pair**4, Ccost**2*sums[7])
    le(Ccost, J*rank)
    base = hh**8/(rank*J)**2
    le(base, sums[6])
    le(base/(2*np.log(2/base)), sums[4])
    le(tail[2], math.sqrt(tail[1]))
    le(tail[0]**2, sums[4]*(1+trialK/u**2)+math.sqrt(tail[1])/u**2)
    close(tail[3], 1.)
    print("circle q,T,l", qsize, T, l, "full W", count,
          "theta,R,m1/2,B", sums[3:7], "J", J, "trial h", hh)


def pairings(ids):
    if not ids:
        yield ()
        return
    for k in range(1, len(ids)):
        for seq in pairings(ids[1:k]+ids[k+1:]):
            yield ((ids[0],ids[k]),) + seq


def spin_network():
    # Exact odd external-field terms in Z_beta(1)-Z_beta(-1) on a 4x4 torus.
    n = 4
    edges = []
    for x, y in product(range(n), repeat=2):
        v = n*x+y
        edges.extend([(v,n*((x+1)%n)+y), (v,n*x+(y+1)%n)])
    external = [(0,16), (1,17)]
    degree = 6
    delta = [Fraction(0)]*(degree+1)
    count = 0
    for p, q in product(range(1, degree+1, 2), repeat=2):
        for d in range(degree+1-p-q):
            for sub in combinations_with_replacement(range(len(edges)), d):
                # Parity at vertices 0,1 is odd from the two fields.
                odd = 3
                for j in sub:
                    u,v = edges[j]
                    odd ^= (1 << u) | (1 << v)
                if odd:
                    continue
                active = [edges[j] for j in sub]+[external[0]]*p+[external[1]]*q
                denom = math.factorial(p)*math.factorial(q)
                for j in set(sub):
                    denom *= math.factorial(sub.count(j))
                inc = [[] for _ in range(18)]
                for i,(u,v) in enumerate(active):
                    inc[u].append(i)
                    inc[v].append(i)
                ps = []
                for ids in inc[:16]:
                    if ids:
                        assert len(ids)%2==0
                        denom *= math.prod(range(4, 4+len(ids), 2))
                        ps.append(list(pairings(tuple(ids))))
                for way in product(*ps):
                    comp = list(range(len(active)))
                    for pairs in way:
                        for i,j in pairs:
                            a,b = comp[i],comp[j]
                            comp = [a if k==b else k for k in comp]
                    power = 0
                    factor = 1
                    for block in set(comp):
                        a = sum(comp[j]==block for j in inc[16])
                        b = sum(comp[j]==block for j in inc[17])
                        if a+b==0:
                            factor *= 4
                        elif a==b==1:
                            power += 1
                        else:
                            assert (a,b) in [(0,2), (2,0)]
                            factor *= 2
                    assert power%2==1
                    delta[p+q+d] += Fraction(2*factor, denom)
                    count += 1
    assert delta[:5]==[0,0,0,Fraction(1,8),0]
    assert delta[5]>0 and delta[6]==0
    assert 2*delta[3]==Fraction(1,4)
    print("4x4 Wilson transverse graph", count, "nonzero paired terms through order 6",
          "Z(1)-Z(-1)", *map(str, delta))


def tilted_counterexample():
    # Positivity requires the geometric density rho in (DL9).
    M = np.eye(4)+1
    N = np.eye(4)*99+1
    p = M*N
    p /= p.sum()
    Q = np.outer(p.ravel(), p.ravel())
    L = ratio(M)
    phase = np.cos(-np.log(L)/2*math.pi/math.log(2.))
    tilted = np.sum(Q*np.sqrt(L)*phase)
    correct = np.sum(np.sqrt(Q*kroncross(p))*phase)
    assert np.sum(Q*L)<1 and tilted<0 and correct>0
    print("conditional Fourier check", tilted, correct)


if __name__ == "__main__":
    if "--lean" in sys.argv:
        lean()
    fourier()
    angular_and_rank()
    balanced()
    clipped()
    tilted_counterexample()
    caps()
    for args in ((4, 2, .52, .41), (4, 2, .83, .06),
                 (2, 4, .75, .32), (2, 4, .9, .11)):
        finite_circle(*args)
    spin_network()

