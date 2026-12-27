"""EXC finite tests. Use --lean to read the existing Lean and Mathlib cache."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import asinh, exp, factorial, log, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def check_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    f = here / "Audit.lean"
    text = f.read_text()
    assert not re.search(r"\b(axiom|unsafe|sorry|admit|native_decide|set_option|opaque)\b", text)
    names = re.findall(r"^(?:theorem|def) (\w+)", text, re.M)
    assert len(names) == len(set(names)) == 90
    assert len(re.findall(r"^theorem ", text, re.M)) == 77
    assert re.findall(r"^#print axioms Slab220\.(\w+)$", text, re.M) == names
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    proc = subprocess.run(["elan", "run", version, "lean", "-j2",
                           "-DwarningAsError=true", str(f)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    axioms = re.findall(r"'Slab220\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axioms += [(name, "") for name in re.findall(
        r"'Slab220\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(k for k, _ in axioms) == sorted(names)
    assert all(not t or set(t.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for k, t in axioms)
    print("Lean names and permitted axiom sets", len(names))


def near(a, b, tol=3.e-10):
    e = float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert e <= tol, e
    return e


def mul(a, b):
    s = a[..., 0:1]*b[..., 0:1] - (a[..., 1:]*b[..., 1:]).sum(axis=-1, keepdims=True)
    v = a[..., 0:1]*b[..., 1:] + a[..., 1:]*b[..., 0:1] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate([s, v], axis=-1)


def inv(a):
    return a*np.array([1., -1., -1., -1.])


def normal_steps():
    # Deterministic quaternion arrays on the full four-dimensional geometry.
    nface = nstep = 0
    worst = 0.
    one = np.array([1., 0., 0., 0.])
    for k in (1, 2):
        n = 2*k
        side = (4*k, 4*k, 8*k, 32*k)
        t = np.arange(np.prod(side)*16).reshape(side+(4, 4))
        U0 = np.sin(t*.1971) + .6*np.cos(t*.137) + one
        U0 /= np.linalg.norm(U0, axis=-1, keepdims=True)
        for axis, pins in ((1, (0,)), (1, (n,)), (1, (0, n)), (0, (0, n))):
            # First direction becomes the normal, second the splitting coordinate.
            I = [axis, 1-axis, 2, 3]
            U = np.transpose(U0, I+[4, 5])[..., I, :]
            for direction in (-1, 1):
                visits = (direction*np.arange(n+1)) % (2*n)
                A = U[visits, ..., 1:, :]
                G = U[visits[:-1], ..., 0, :] if direction == 1 else inv(U[visits[1:], ..., 0, :])
                R = np.empty_like(A[..., 0, :])
                R[:] = one
                for j in range(n):
                    R[j+1, pins] = mul(R[j, pins], G[j, pins])
                assert np.max(abs(R[-1, pins]-one)) > .1
                T = mul(mul(R[:-1], G), inv(R[1:]))
                worst = max(worst, near(T[:, pins], one))
                B = np.empty_like(A)
                for d in range(3):
                    B[..., d, :] = mul(mul(R, A[..., d, :]), inv(np.roll(R, -1, axis=d+1)))
                B0 = B.copy()
                B0[:, pins, ..., 1:, :] = one
                for d in range(3):
                    def electric(W, V):
                        left = mul(V, W[1:, ..., d, :])
                        right = mul(W[:-1, ..., d, :], np.roll(V, -1, axis=d+1))
                        return 1.-(left*right).sum(axis=-1)
                    e = electric(B, T)
                    worst = max(worst, near(e, electric(A, G)))
                    nface += e.size
                    unit_diff = np.zeros_like(e)
                    if d > 0:
                        v = B[..., d, :][:, pins]
                        unit_diff[:, pins] = 1.-(v[1:]*v[:-1]).sum(axis=-1)
                    worst = max(worst, near(e-electric(B0, T), unit_diff))
                for d, j in combinations(range(3), 2):
                    def mag(W):
                        u, v = W[..., d, :], W[..., j, :]
                        left = mul(u, np.roll(v, -1, axis=d+1))
                        right = mul(v, np.roll(u, -1, axis=j+1))
                        return 1.-(left*right).sum(axis=-1)
                    magnetic = mag(B)
                    worst = max(worst, near(magnetic, mag(A)))
                    nface += magnetic.size
                    if len(pins) == 2:
                        # Changing the other half leaves every first-half face unchanged.
                        test = B.copy()
                        test[:, n:, ..., 0, :] = one
                        test[:, n+1:, ..., 1:, :] = one
                        worst = max(worst, near(mag(test)[:, :n], magnetic[:, :n]))
                nstep += n
    print("normal folds", nstep, "plaquette comparisons", nface, "max error %.3g" % worst)


def spectral():
    rng = np.random.default_rng(77800)
    eig = lambda a: np.linalg.eigvalsh(a)[::-1]
    sv = lambda a: np.linalg.svd(a, compute_uv=False)
    def kernel(dim):
        x = rng.normal(0., 1., (dim, 4))
        a = np.exp(-.18*((x[:, None]-x[None, :])**2).sum(axis=2))+.15*np.eye(dim)
        return a/eig(a)[0]
    # Half slit, full slit and ordinary wall. Tensor ordering is never permuted.
    count = heads = tails = 0
    worst = 0.
    for _ in range(12):
        half, slit, full = kernel(2), kernel(4), kernel(8)
        for n in (4, 6, 10):
            for kind, factors in (("D", [half, half]), ("W", [slit, full]),
                                  ("U", [half, half, full])):
                maps = {"D": [[i, i] for i in range(2)],
                        "W": [[i % 4, i] for i in range(8)],
                        "U": [[i, j, 2*i+j] for i in range(2) for j in range(2)]}
                idx = np.array(maps[kind])
                m = 8 if kind == "W" else 2
                J = np.eye(m)[np.arange(len(idx))//2] if kind == "U" else np.eye(m)
                J = J.T
                tensor = np.array([[1.]])
                for T in factors:
                    tensor = np.kron(tensor, T)
                w = np.arange(len(idx))
                ia = np.ravel_multi_index(idx.T, [len(T) for T in factors])
                for amp in (0., .16, .4):
                    d = [np.exp(amp*rng.uniform(-1, 1, (n-1, len(T)))) for T in factors]
                    ds = np.array([np.ones(1) for i in range(n-1)])
                    for t in d:
                        ds = (ds[:, :, None]*t[:, None, :]).reshape(n-1, -1)
                    middle = np.diag(ds[0])
                    for z in ds[1:]:
                        middle = middle @ tensor * z
                    x = J @ tensor[ia, :]
                    # The second endpoint may have a different frame.
                    y = tensor[:, ia[w if amp == 0. else np.roll(w, 1)]] @ J.T
                    joint = x @ middle @ y
                    separate = np.ones((len(w), len(w)))
                    for j, T in enumerate(factors):
                        h = T
                        for z in d[j]:
                            h = (h*z) @ T
                        separate *= h[np.ix_(idx[:, j], idx[w if amp == 0. else np.roll(w, 1), j])]
                    worst = max(worst, near(J @ separate @ J.T, joint))
                    ratio = np.sqrt(np.outer(joint.sum(1), joint.sum(0)))
                    sigma = sv(joint/ratio)
                    near(sigma[0], 1.)
                    b = eig(tensor)
                    norm_cost = ds.max(1).prod()
                    vals = sv(middle)
                    u, a, vh = np.linalg.svd(middle)
                    envelope = np.linalg.norm(x, axis=1).max()*np.linalg.norm(y, axis=0).max()
                    for t in (1., 2.75, 5., 12.):
                        q = t/(n-2)
                        cost = norm_cost * sv(x)[0]*sv(y)[0]/ratio.min()
                        assert (np.maximum(0., sigma-4.e-14)**q).sum() <= cost**q*(b**t).sum()+1.e-9
                        assert (np.maximum(0., vals-4.e-14*norm_cost)**q).sum() <= norm_cost**q*(b**t).sum()+1.e-9
                        for r in (1, len(b)//2, len(b)-1):
                            red = x @ (u[:, :r]*a[:r]) @ vh[:r] @ y
                            err = np.max(abs((red-joint)/joint))
                            upper = envelope*norm_cost*((b**t).sum()/(r+1))**(1/q)/joint.min()
                            assert err <= upper+1.e-11
                            tails += 1
                        count += 1
                    if amp == 0.:
                        active = full if kind == "W" else half
                        ground = np.ones((len(w), len(w)))
                        for j, T in enumerate(factors):
                            if (kind == "W" and j == 1) or (kind != "W" and j == 0):
                                continue
                            p = np.linalg.eigh(T)[1][:, -1][idx[:, j]]
                            ground *= np.outer(p, p)
                        g = np.sqrt(np.diag(J @ ground @ J.T))
                        positive = joint-np.outer(g, g)*np.linalg.matrix_power(active, n)
                        assert eig(positive)[-1] >= -1.e-11
                        assert np.min(sigma-(g**2/joint.sum(1)).min()*eig(active)**n) >= -1.e-11
                        heads += len(sigma)
    print("folded trace", count, "relative tails", tails, "ground lower roots", heads,
          "max product error %.3g" % worst)


def exchange():
    # Integer probability tables, some with signed rank-two majorants.
    ntest = events = traces = 0
    for seed in range(20):
        n, m = (3, 4) if seed % 2 else (4, 3)
        X = list(range(n))
        Y = list(range(m))
        a = [[(3+i)*(4+j)+(-1)**(i+j+seed)*(i+1)*(j+1) for j in Y] for i in X]
        p = [[a[i][j]*(2+((3*i+j+seed)**2+seed*j)%5) for j in Y] for i in X]
        mass = sum(map(sum, p))
        mu = [Q(sum(row), mass) for row in p]
        nu = [Q(sum(row), mass) for row in zip(*p)]
        M = sum(max(Q(p[i][j], mass)/mu[i] for i in X) for j in Y)
        q = [max(Q(p[i][j], mass)/mu[i] for i in X)/M for j in Y]
        k, r = 3, 2
        assert M <= k*r and sum(q) == 1
        L = [[Q(p[i][j], mass)/mu[i]/q[j] for j in Y] for i in X]
        K = [[Q(a[i][j]*6, mass)/mu[i]/q[j] for j in Y] for i in X]
        axy = {}
        for i, j in product(X, Y):
            assert L[i][j] <= M and L[i][j] <= K[i][j] <= k*L[i][j]
            num = sum(min(p[i][j]*p[u][v], p[i][v]*p[u][j]) for u,v in product(X, Y))
            axy[i,j] = Q(num, p[i][j]*mass)
            joint = sum(mu[u]*q[v]*min(L[i][j]*L[u][v], L[i][v]*L[u][j])
                        for u,v in product(X, Y))
            assert joint == axy[i,j]*L[i][j]
            assert 0 < axy[i,j] <= 1 and axy[i,j]*Q(p[i][j],mass) <= mu[i]*nu[j]
        U = [[L[i][j]*q[j]/nu[j] for j in Y] for i in X]
        W = [[K[i][j]*q[j]/nu[j] for j in Y] for i in X]
        ell = [max(U[i]) for i in X]
        H = sum(mu[i]*ell[i] for i in X)
        assert 1 <= H <= k*r
        gram = [[sum(mu[u]*W[u][j]*W[u][z]/ell[u] for u in X)
                 for z in Y] for j in Y]
        for i in X:
            f = [nu[j]*U[i][j] for j in Y]
            deg = [sum(gram[j][z]*f[z] for z in Y) for j in Y]
            capture = sum(f[j]*gram[j][j]/deg[j] for j in Y)
            assert capture <= r
            for j in Y:
                assert gram[j][j]*H >= 1
                assert 0 < deg[j] <= k*k*ell[i]*axy[i, j]
            assert sum(f[j]/axy[i, j] for j in Y) <= k*k*ell[i]*H*capture
            traces += 1
        assert sum(Q(p[i][j], mass)/axy[i, j] for i, j in axy) <= k*k*r*H**2
        for t in sorted(set(axy.values())):
            E = {(i,j) for i,j in axy if axy[i,j] <= t}
            def weight(A):
                return sum((Q(p[i][j], mass) for i,j in A), Q(0))
            def cost(A):
                return sum(Q(p[i][j], mass)*axy[i,j] for i,j in A)
            alpha = weight(E)
            assert alpha**5 <= 32*k**6*r**4*t**3
            for b in [2*k*k*r*M*t/alpha] + [L[i][j] for i,j in sorted(E)]:
                A = {(i, j) for i, j in E if L[i][j] <= b}
                B = E-A
                low = [[L[i][j] if (i,j) in A else Q(0) for j in Y] for i in X]
                gram = sum(mu[i]*mu[u]*sum(q[j]*low[i][j]*low[u][j] for j in Y)**2
                           for i,u in product(X, X))
                assert weight(A)**4 <= gram <= b*b*cost(A)
                g = [[sum(q[j]*K[u][j] for j in Y if (i,j) in B) for u in X] for i in X]
                trace = sum(mu[i]*g[i][i] for i in X)
                norm = sum(mu[i]*mu[u]*g[i][u]**2 for i,u in product(X, X))
                assert weight(B)**2 <= trace**2 <= r*norm
                assert b*norm <= k*k*M*cost(B)
                ntest += 1
            events += 1
    for e in (2, 4, 8, 16, 32, 64):
        t = Q(1,2**e)
        p = [[1-t-2*t**3, t**3], [t**3, t]]
        a = sum(min(p[1][1]*p[u][z], p[1][z]*p[u][1])
                for u,z in product(range(2), repeat=2))/t
        assert t <= a <= 2*t
    print("exact inverse traces", traces, "swap tails", events,
          "low and high rational checks", ntest)


def balance(a):
    # Strictly positive finite array scaled using alternate row and column sums.
    b = a.copy().astype(float)
    for _ in range(30000):
        b /= b.sum(1)[:, None]
        b /= b.sum(0)[None, :]
        if abs(b.sum(1)-1.).max() < 1.e-12:
            return b
    raise AssertionError("failed balancing")


def clipped():
    # One-way pair comparison on arbitrary submeasures, exact rational sums.
    subsets = relaxed = 0
    worst = Q(0)
    for seed in range(6):
        x = list(range(3))
        y = list(range(3))
        K = [[(i+2)*(j+3)+(-1)**(i+j+seed)*(i+1)*(j+1)
              for j in y] for i in x]
        L = [[K[i][j]*Q(2+(i+2*j+seed*i*j)%3, 4) for j in y] for i in x]
        roots = list(product(x, y))
        def ratios(a):
            return [[Q(a[i][v]*a[u][j],a[i][j]*a[u][v])
                     for u,v in roots] for i,j in roots]
        k = ratios(K)
        l = ratios(L)
        for mask in range(1,1<<len(roots)):
            cells = [i for i in range(len(roots)) if (mask>>i)&1]
            rho = {i: Q(1+(seed*i+mask)%17) for i in cells}
            gamma = max(k[i][j]/l[i][j] for i,j in product(cells,repeat=2))
            assert 1 <= gamma <= 4
            a = {i: sum(rho[j]*min(1,l[i][j]) for j in cells) for i in cells}
            integral = sum(rho[i]/a[i] for i in cells)
            assert integral <= gamma*3
            tilted = {i: rho[i]/a[i] for i in cells}
            energy = sum(tilted[i]*tilted[j]*min(1,k[i][j])
                         for i,j in product(cells,repeat=2))
            assert integral**2 <= 3*energy <= 3*gamma*integral
            # Relax gamma to one. Measure the positive error only on pairs of roots.
            err = sum(rho[i]*rho[j]*max(0,min(1,k[i][j])-min(1,l[i][j]))
                      for i,j in product(cells,repeat=2))
            for t in set(a.values()):
                z = sum(rho[i] for i in cells if a[i] <= t)
                assert z*z <= 3*(err+z*t)
                assert max(0,z-3*t)**2 <= 3*err
                relaxed += 1
            worst = max(worst, integral/gamma)
            subsets += 1
    # Four cyclic rows with rank three. The localized cost exceeds the rank.
    e = Q(1,256)
    c = [[e+int((j-i)%4 in [0,1]) for j in range(4)] for i in range(4)]
    assert all(sum((-1)**j*c[i][j] for j in range(4)) == 0 for i in range(4))
    assert np.linalg.matrix_rank(np.array(c,dtype=float)) == 3
    val = sum(1/sum(c[i][j]*c[j][i]/(c[i][i]*c[j][j])
                    for j in range(4)) for i in range(4))
    assert 3 < val < 4
    print("clipped subsets",subsets,"relaxed costs",relaxed,
          "rank-two cost %.5f"%float(worst),
          "cyclic rank-three cost %.5f"%float(val))


def divergence(p, q):
    return (p*np.log(p/q)).sum()


def arrangement(n):
    s = np.array(list(permutations(range(n))))
    return s, np.eye(n)[s].reshape(len(s), n*n)


def permweights(A, s):
    return A[np.arange(A.shape[0]), s].prod(axis=1)


def batch():
    # Full two-letter experiments. Identical values still have distinct tickets.
    cases = pos = projectors = 0
    err = clipped = maxkl = 0.
    for n in (2, 3, 4, 5):
        s, obs = arrangement(n)
        i = np.arange(n)
        for raw in (np.array([[10., 2.], [1., 9.]]), np.array([[60., 1.], [1., 3.]]),
                    np.array([[1., 27.], [34., 3.]])):
            p = raw/raw.sum()
            mu, nu = p.sum(1), p.sum(0)
            L = p/np.outer(mu, nu)
            total = cl = cat = lik = diag = 0.
            perturb = .25*((3*i[:, None]+5*i[None, :]) % 4)
            range_cost = np.ptp((obs @ perturb.ravel()))/n
            for pattern in product((0,1), repeat=2*n):
                x, y = np.array(pattern).reshape(2, n)
                A = L[np.ix_(x,y)]
                R = A/A.sum(1)[:, None]
                perm = permweights(A, s)
                prior = mu[x].prod()*nu[y].prod()
                P = prior*perm.sum()/factorial(n)
                post = perm/perm.sum()
                total += P
                B = (post @ obs).reshape(n,n)
                independent = permweights(R, s)
                joint = divergence(post, independent)
                cat += P*joint
                # The independent model's observation density is the product of row sums.
                lik += P*log(P/(prior*(A.mean(1)).prod()))
                assert divergence(B, R) <= joint+2.e-10
                D = balance(A*np.exp(perturb))
                D2 = balance(A*np.exp(perturb+np.sin(i)[:, None]-np.cos(i)[None, :]))
                err = max(err, near(D, D2))
                val, vec = np.linalg.eigh(D @ D.T)
                norm = (D**2).sum(1)
                peak = D.max(1)
                assert val[-1] <= 1+2.e-11 and val[0] >= -2.e-11
                for threshold in (.1,.5,.9):
                    mask = val >= threshold**2
                    proj = (vec[:,mask]**2).sum(1)
                    err = max(err,near(proj.sum(),mask.sum()))
                    assert (threshold**2*proj <= norm+2.e-11).all()
                    assert (norm <= peak+2.e-11).all()
                    assert ((1-threshold**2)*(1-proj) <= 1-norm+2.e-11).all()
                    assert (1-norm <= 2*(1-peak)+2.e-11).all()
                    projectors += 1
                term = ((B-D)*perturb).sum()
                err = max(err, near(divergence(B, R)-divergence(B, D)-divergence(D, R), term))
                assert abs(term) <= n*range_cost + 1.e-10
                diag += P*(divergence(B,D)+divergence(D,R))
                out = np.log(n*D)
                cl += P*(B*abs(out-np.minimum(log(n), np.log(A)))).sum()/n
                cases += 1
                pos += len(perm)
            near(total, 1.)
            err = max(err, near(cat+lik, n*log(n)-log(factorial(n))))
            assert cat <= n*log(n)-log(factorial(n))+1.e-10
            assert cl < 5+range_cost
            assert diag <= cat+n*range_cost+1.e-10
            clipped = max(clipped, cl)
            maxkl = max(maxkl, cat/n)
    print("observed tables",cases,"ticket permutations",pos,"projectors",projectors,
          "max defect %.3g"%err,
          "worst mean log error %.6g"%clipped, "prior cost per row %.6g"%maxkl)


def list_bounds():
    rng = np.random.default_rng(432122)
    checks = 0
    maxm = 0.
    for n in range(3,9):
        s, obs = arrangement(n)
        rows = np.arange(n)
        for rank in (1, 2, 3):
            for _ in range(5):
                # The rank bound applies to a signed expansion. The full array is positive.
                f = rng.uniform(-.4,.4,(n,rank-1))
                g = rng.uniform(-.4,.4,(n,rank-1))
                K = 1.+f@g.T
                h = .24*rng.random((n,n))
                L = K*np.exp(-h)
                D = balance(L)
                r = min(n,rank*exp(.24))
                mi = D.max(axis=1)
                maxm = max(maxm, mi.sum()/r)
                assert mi.sum() <= r+2.e-10
                prior = permweights(D, s)
                assert prior.sum()+1.e-13 >= factorial(n)/n**n
                post = prior/prior.sum()
                B = (post @ obs).reshape(n,n)
                for k in (1, 2, 3):
                    A = np.zeros((n,n))
                    A[rows[:, None], B.argsort(1)[:, -k:]] = 1.
                    counts = A[rows,s].sum(1)
                    for t in (.3, 1., 7.):
                        Z = D*(1+t*A)
                        perms = permweights(Z, s)
                        near(log(perms.sum()/prior.sum()),log(post @ (1+t)**counts))
                        # Random-order entropy estimate before replacing the maxima.
                        totals = Z.sum(1)
                        peak = Z.max(1)/totals
                        b = (np.log(totals)-1+peak*np.log(1/peak)/(1-peak)).sum()
                        assert log(perms.sum()) <= b+3.e-10
                        assert b+n <= t*k*r + r+(1+t)*r*log(n/r)+3.e-10
                        checks += 1
                assert post.max() <= r**n/factorial(n)+1.e-10
    print("batch list moments", checks, "largest scaled peak to rank ratio %.5f"%maxm)


def limits():
    # Algebraic saddle and two orders of physical limits. No extrapolation from these numbers.
    c = pi*pi/15.
    n = 0
    for m in (.5,1.,2.):
        x = (3*m*c)**.25
        near(x+m*c/x**3, 4*x/3)
        for y in np.geomspace(.001,1000,201):
            assert y+m*c/y**3 >= 4*x/3-1.e-10
            n += 1
        for k in (128,1024,4096,32768):
            beta = log(k)
            h = sqrt(beta)
            V = 1024*k**3
            v = 2*k*V/h**4
            near((m*c*V/(x*h)**3+x*h*v/(2*k))/(V/h**3),4*x/3)
    def theta(z):
        return 1.+2*sum(exp(-j*j*z) for j in range(1, 2+int(11/sqrt(z))))
    err = 0.
    for z in (.013,.12,.75,4.,16.,100.,1000.):
        err = max(err, near(theta(z), sqrt(pi/z)*theta(pi*pi/z)))
    for length in (8,32,128,512,4096):
        for k in (16,64,256,1024,4096,65536):
            energy = 2*k*asinh(sin(pi/(k*length)))
            assert energy*length <= 2*pi+1.e-12
            assert 4*sin(pi/k)**2*log(k) < 2.
        cube = length*energy
        tube = 8*energy
        assert abs(cube-2*pi) < 1.e-9
        near((1-exp(-cube))**(-6),((1-exp(-cube))**(-2))**3)
        assert 3*exp(-.5)*(1-exp(-.5))**2 > 0.
    assert abs(cube-2*pi) < 1.e-9 and tube < .013
    print("saddle", n, "theta error %.3g"%err, "Maxwell cube %.9f tube %.9f"%(cube,tube))


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    p = ArgumentParser()
    p.add_argument("--lean", action="store_true")
    args = p.parse_args()
    normal_steps()
    spectral()
    exchange()
    clipped()
    batch()
    list_bounds()
    limits()
    if args.lean:
        check_lean()


if __name__ == "__main__":
    main()
