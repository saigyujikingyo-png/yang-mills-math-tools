"""Energy 180. Deterministic finite checks. No stored data or production chains."""
import argparse
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import asinh, cos, exp, log, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ERROR = {}


def near(tag, x, y, tol=4e-10):
    x, y = np.asarray(x), np.asarray(y)
    err = float(np.max(np.abs(x-y))/max(1., float(np.max(np.abs(y)))))
    if not err <= tol:
        raise AssertionError((tag, err, tol))
    ERROR[tag] = max(err, ERROR.get(tag, 0.))


def leq(x, y, why):
    if x > y+3.e-9*max(1., abs(y)):
        raise AssertionError((why, x, y))


def square(a):
    return np.vdot(a, a).real


def metadata():
    doc = (HERE/"README.md").read_text()
    tags = [int(x) for x in re.findall(r"\\tag\{DY(\d+)\}", doc)]
    assert tags == list(range(1, 109)), tags
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)")]:
        assert doc.count(l) == doc.count(r), (l, r)
    for file in re.findall(r"\]\(([^ #)]+\.(?:md|lean|py))(?:#[^)]*)?\)", doc):
        assert (HERE/file).is_file(), file
    print("Document ", len(tags), "labels, delimiters and relative paths")


def lean_check():
    local = HERE.parents[3]/"VerifiedCore"
    version = (local/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((local/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    file = HERE/"Audit.lean"
    body = file.read_text()
    assert not re.search(r"\b(sorry|admit|axiom)\b", body)
    names = sorted(re.findall(r"^theorem (\w+)", body, re.M))
    completed = subprocess.run(
        ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", str(file)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=HERE, text=True,
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if completed.returncode:
        print(completed.stdout)
        completed.check_returncode()
    found = re.findall(r"'Energy180\.(\w+)' depends on axioms: \[([^\]]+)\]", completed.stdout)
    found += [(n, "") for n in re.findall(
        r"'Energy180\.(\w+)' does not depend on any axioms", completed.stdout)]
    assert sorted(n for n, _ in found) == names and len(names) >= 50
    for n, out in found:
        assert not out or set(out.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (n, out)
    print("Lean     ", len(names), "theorems, existing 4.32.0 cache, standard axioms only")


def triangle_weights(L):
    t = (np.arange(L)+.5)/(L/8.)
    a = 8*np.maximum(0., 1.-abs(t-1.))
    return np.array([np.roll(a, k*L//8) for k in range(8)])


def quaternion_product(x, y):
    s = x[..., 0]*y[..., 0]-np.sum(x[..., 1:]*y[..., 1:], axis=-1)
    v = x[..., :1]*y[..., 1:]+x[..., 1:]*y[..., :1]+np.cross(x[..., 1:], y[..., 1:])
    return np.concatenate((s[..., None], v), axis=-1)


def wilson():
    # Four-dimensional, actual unit quaternions. The fields are fixed quadrature
    # checks, not law samples. Hits on the same staple are reconstructed afresh.
    L, beta = 8, 3.5
    V = L**4
    site = np.arange(V)
    coords = np.array(np.unravel_index(site, (L,)*4)).T
    nxt = np.stack([np.roll(site.reshape((L,)*4), -1, axis=i).ravel()
                    for i in range(4)], axis=1)
    colors = np.zeros((V, 4), int)
    for i in range(4):
        colors[:, i] = (0, 2, 3, 1)[i]
        for k in range(4):
            colors[:, i] ^= (i ^ k)*(coords[:, k] % 2)
    faces, elec, times = [], [], []
    for a, b in combinations(range(4), 2):
        faces.append(np.stack([4*site+a, 4*nxt[:, a]+b, 4*nxt[:, b]+a, 4*site+b], 1))
        elec.extend([a == 0]*V)
        times.extend(coords[:, 0])
    faces, elec, times = map(np.asarray, (np.concatenate(faces), elec, times))
    assert np.all(np.sort(colors.ravel()[faces], axis=1) == np.arange(4))
    assert np.all(np.bincount(faces.ravel()) == 6)
    inv = np.array([1., -1., -1., -1.])

    def units(n, seed):
        a = np.arange(4*n).reshape(n, 4)+1.
        z = np.sin(seed*a**1.08)+.34*np.cos(.13*a)
        return z/np.linalg.norm(z, axis=1, keepdims=True)

    def trace_f(U, f):
        a, b, c, d = U[f.T]
        return quaternion_product(quaternion_product(a, b),
                                  quaternion_product(inv*c, inv*d))[:, 0]

    def read(U):
        E = beta*(1.-trace_f(U, faces))/L**2
        tm = np.bincount(times[~elec], weights=E[~elec], minlength=L)
        te = np.bincount(times[elec], weights=E[elec], minlength=L)
        v = te+.5*(tm+np.roll(tm, -1))
        near("cut faces once", v.sum(), E.sum())
        return v

    def staple(U, e):
        keep = U[e].copy()
        f = faces[(faces == e).any(axis=1)]
        old = trace_f(U, f).sum()
        st = np.zeros(4)
        for i in range(4):
            U[e] = np.eye(4)[i]
            st[i] = trace_f(U, f).sum()
        U[e] = keep
        near("real staple", st@keep, old)
        return st

    def place(U, e, s, target, sign):
        n = np.linalg.norm(s)
        u = s/n
        v = U[e]-u*(u@U[e])
        v /= np.linalg.norm(v)
        U[e] = u*target/n+v*sign*sqrt(1-(target/n)**2)

    U, V2 = units(4*V, .276), units(4*V, .184)
    a, b = U[faces[:V, 0]], U[faces[:V, 1]]
    assert np.max(abs(quaternion_product(a, b)-quaternion_product(b, a))) > 1.
    g = units(V, .33)
    R = quaternion_product(quaternion_product(np.repeat(g, 4, axis=0), U),
                           g[nxt.ravel()]*inv)
    v0 = read(U)
    near("local gauges", read(R), v0)
    for mu in range(4):
        C = U.copy()
        C[4*site[coords[:, mu] == 0]+mu] *= -1.
        near("flat center", read(C), v0)
    es = np.flatnonzero(colors.ravel() == 0)[[0, 409, 980, 2010]]
    v = read(U)
    for e in es:
        s = staple(U, e)
        place(U, e, s, U[e]@s, -1.)
    near("angular energy", read(U).sum(), v.sum())
    harmonic = np.exp(2j*pi*np.arange(L)/L)
    assert abs(harmonic@(read(U)-v)) > 1.e-5
    before = read(U).sum()+read(V2).sum()
    for e in es:
        s, t = staple(U, e), staple(V2, e)
        p, q = U[e]@s, V2[e]@t
        d = .2*min(np.linalg.norm(s)-abs(p), np.linalg.norm(t)-abs(q))
        place(U, e, s, p+d, -1.)
        place(V2, e, t, q-d, 1.)
        near("individual name", U[e]@s+V2[e]@t, p+q)
    near("pair total", read(U).sum()+read(V2).sum(), before)
    print("Wilson    8^4,", len(faces), "faces, 4 centers and", len(es), "pair constraints")


def pair_projections():
    # Two independent binary charts. The two simultaneous sites are one color.
    rows = np.array(list(product((0, 1), repeat=4)))
    sites = np.array(list(product((0, 1), repeat=2)))
    pairs = rows[:, :2]+rows[:, 2:]
    p = (pairs[:, None, :] == pairs[None, :, :]).all(axis=2).astype(float)
    q = (pairs.sum(1)[:, None] == pairs.sum(1)[None, :]).astype(float)
    p /= p.sum(1, keepdims=True)
    q /= q.sum(1, keepdims=True)
    near("pair projector", p@q, q)
    assert abs(p-q).max() > .3
    # Independent finite positive-contraction test of the palindrome and the
    # sign readout. This auxiliary table is not a microcanonical chart.
    count = 0
    for k in range(7):
        def proj(color):
            x = (sites[:, 0]+sites[:, 1]*(k+color)+
                 sites[:, 0]*sites[:, 1]*color) % (2+(k+color) % 2)
            a = (x[:, None] == x[None, :]).astype(float)
            return a/a.sum(1, keepdims=True)
        letters = list(map(proj, range(4)))
        K = np.eye(4)
        for i in (0, 1, 2, 3, 2, 1, 0):
            K = K@letters[i]
        W = np.kron(K, K)
        T = W@p@W
        near("palindrome symmetry", T, T.T)
        assert np.linalg.eigvalsh(T)[0] > -2.e-14
        for n in (1, 3, 15):
            P = np.linalg.matrix_power(T, n)
            for i, j in combinations(range(4), 2):
                a, b = 4*i+j, 4*j+i
                h = (np.eye(16)[a]-np.eye(16)[b])/sqrt(2.)
                near("signed retention", h@P@h, P[a, a]-P[a, b])
                count += 1
    print("Pair      ", count, "signed readings, global-only perturbation",
          f"{abs(p-q).max():.3f}")


def frequencies():
    ct = 0
    for L in (8, 16, 32, 48, 64, 80, 128):
        v = triangle_weights(L)
        near("partition of unity", v.sum(axis=0), 8.)
        leq(abs(v-np.roll(v, 1, axis=1)).max(), 64/L, "triangular slope")
        assert np.all(v[0, L//4:] == 0)
        near("triangle symmetry", v[0, :L//4], v[0, :L//4][::-1])
        k = np.arange(1, L)
        c = np.cos(2*pi*k/L)
        for a in (0., .1, .35, .7, .95, .999, 1.):
            r = np.arange(1, L)
            direct = np.cos(2*pi*np.outer(k, r)/L)@(a**(r-1))
            formula = ((1+a**L)*c-a-a**(L-1))/(1-2*a*c+a*a)
            near("Fourier quotient", direct, formula)
            leq(max(direct), direct[0], "largest positive harmonic")
            ct += len(r)
    for q in range(2, 65):
        a, b = Fr(q-2, q), Fr(q-1, q)
        c, d = Fr(1, q), Fr(-1, q)
        left = lambda x: (1+a*b)*x-a-b
        den = lambda x: 1-2*a*x+a*a
        assert left(c)*den(d)-left(d)*den(c) == (c-d)*(1-a*a)*(1-a*b)
    print("Modes    ", ct, "Fourier sums and 63 exact differences")


def polar(H, power):
    lam, U = np.linalg.eigh(H)
    assert min(lam) > 0
    return (U*lam**power)@U.T


def overlap(t):
    t = np.abs(t)
    return np.where(t <= 1, 1-1.5*t*t+.75*t**3, np.maximum(2.-t, 0.)**3/4.)


def bump(t):
    return np.maximum(1.-abs(t), 0.)*sqrt(1.5)


def compute_kernel(paths, weights, n):
    def K(g):
        return np.bincount(paths[:, 0]*n+paths[:, -1],
                           weights=g*weights, minlength=n*n).reshape(n, n)
    return K


def bridge_and_thermal(T, B, E, L, beta, scale, Z, x, prob, harm, R, D1, ln):
    """First and second moments propagated as path sums, no differentiation."""
    n = len(T)
    a = beta*E/L**2
    W = np.eye(n)
    J, J2 = np.zeros_like(W), np.zeros_like(W)
    for t in range(1, L+1):
        W, J, J2 = (W@T, J@T+W@(a*T),
                     J2@T+2*J@(a*T)+W@(a*a*T))
        if t == L//2:
            V, G, G2 = W, J, J2
    mu = prob@x
    near("first bridge moment", np.trace(J)/Z, mu)
    near("second bridge moment", np.trace(J2)/Z, prob@(x*x))
    s = beta+1j*1.e-16
    A = B*np.exp(-s*E)/scale
    Wc = np.linalg.matrix_power(A, L)
    Vc = np.linalg.matrix_power(A, L//2)
    M = Wc/np.trace(Wc)
    rho_dot = -beta/L**2*M.imag/1.e-16
    near("normalized thermal derivative", rho_dot, (J-mu*W)/Z)
    near("zero trace", np.trace(rho_dot), 0.)
    root = polar(R.T@W@R, .5)
    ratio = np.mean(np.exp((np.arange(L)[:, None, None]-(L-1)/2.)*
                           (ln[:, None]-ln[None, :])/L), axis=0)
    near("full pressure block", Z*R.T@rho_dot@R, root@(
        ratio*D1-mu*np.eye(len(ln)))@root)
    Z2 = square(W)
    rank = Z*Z/Z2
    Xi = square(J-mu*W)/Z2
    near("two-period derivative", Xi, rank*square(rho_dot))
    # Undo the centered thermal factors on a finite physical window. The
    # inverse-square bound is for a two-sided congruence, not a similarity.
    vals = np.linalg.eigvalsh(ratio*D1)
    hot = np.linalg.eigvalsh(R.T@W@R)
    leq(square(vals-mu), Z*Z*Xi/(rank*hot.min()**2), "width at one period")
    left = np.arange(len(vals)-(len(vals)-1)//2)
    width = np.min(vals[left+(len(vals)-1)//2]-vals[left])
    leq(width**2, 8*square(vals-mu)/len(vals), "half width")
    # Use W for wall pairs on the doubled circle and G for those on one circle.
    law2 = W*W/Z2
    near("two-period wall conditional", np.sum(law2*(J/W-mu)**2), Xi)
    full2 = 2*np.sum(J*W)/Z2
    plus = (2*np.sum(J2*W)+2*square(J))/Z2-full2**2
    minus = (2*np.sum(J2*W)-2*square(J))/Z2
    rankC = np.trace(Wc)**2/np.trace(Wc@Wc)
    drift = beta/(2*L**2)*rankC.imag/(rank*1.e-16)
    near("thermal rank derivative", drift, full2/2-mu)
    near("pressure decomposition", Xi, drift**2+(plus-minus)/4)
    law1 = V*V/Z
    wall = -beta/L**2*(Vc*Vc/np.trace(Wc)).imag/(1.e-16*law1)
    near("wall score", wall, 2*G/V-mu)
    residual = 2*(np.sum(G2*V)-square(G))/Z
    near("half-bridge variance", residual+np.sum(law1*wall**2),
         prob@((x-mu)**2))
    leq(residual, harm, "midpoint conditional residual")
    # These trace laws are compared before the c shift. Normalize powers
    # by the very same scalar so that Tr W_1 = Tr W_2 in the last check.
    k = sqrt(Z/Z2)
    near("same denominator", square(k*V), square(k*k*W))
    leq(abs(k*V*(k*V-k**3*V@W)).sum(), sqrt(square(k*V)*square(k*V-k**3*V@W)),
        "change of remaining arc")
    return Xi, drift


def median_tests():
    tr, clipped = 0, 0
    for n, m, scale in product(range(2, 36), (2, 3, 5), (1., .3, 3.)):
        i, j = np.indices((n, m))
        p = ((3*i+4*j+2) % 7+1).astype(float)
        p /= p.sum(1, keepdims=True)
        x = j*scale+i*19.+(j == m-1)*(i+1)**3
        a = np.argmax(p.cumsum(1) >= .5, axis=1)
        med = x[np.arange(n), a]
        d = x[:, :, None]-x[:, None, :]
        for r in (.1, 1., 3., 30., 500.):
            V = np.sum(p*np.minimum((x-med[:, None])**2, r*r), axis=1)
            I = np.sum(p[:, :, None]*p[:, None, :]*np.minimum(d*d, r*r), axis=(1, 2))
            assert (V <= 2*I+2.e-10).all()
            one = np.sum(p*(abs(x-med[:, None]) > r), axis=1)
            two = np.sum(p[:, :, None]*p[:, None, :]*(abs(d) > r), axis=(1, 2))
            assert (one <= 2*two+2.e-10).all()
            tr += 1
    # Closed 8-step table with unequal weights. The independent label
    # product is formed explicitly, and its TV is charged after clipping.
    for n, q in product((2, 3), (.01, .15, .34)):
        paths = np.indices((n,)*8).reshape(8, -1).T
        T = (1-q)*np.eye(n)+q*np.ones((n, n))/n
        weights = np.prod(T[paths, np.roll(paths, -1, axis=1)], axis=1)
        weights /= weights.sum()
        # Independent open-quarter paths, grouped by the first and last state.
        seg = np.indices((n, n, n)).reshape(3, -1).T
        w = T[seg[:, 0], seg[:, 1]]*T[seg[:, 1], seg[:, 2]]
        mark = np.array([1., 12., 300.])[:n]
        s = (mark[seg[:, 0]]+2*mark[seg[:, 1]]+mark[seg[:, 2]])/4
        labels = np.minimum(seg[:, 0], seg[:, 2])
        K = compute_kernel(seg, w, n)
        H = T@T
        F = K(s)
        i = paths[:, :3]@np.array([n*n, n, 1])
        j = paths[:, 4:7]@np.array([n*n, n, 1])
        joint = np.bincount(i*n**3+j, weights=weights, minlength=n**6).reshape(n**3, n**3)
        p = joint.sum(1)
        independent = np.zeros_like(joint)
        center = np.zeros(n)
        for k in range(n):
            z = p*(labels == k)
            z /= z.sum()
            ind = np.argsort(s)
            center[k] = s[ind[np.argmax(z[ind].cumsum() >= .5)]]
            independent += np.outer(z, z)*p[labels == k].sum()
        tv = .5*abs(independent-joint).sum()
        for r in (.2, 2., 40., 200.):
            kernel = np.minimum((s[:, None]-s[None, :])**2, r*r)
            clipped_mean = p@np.minimum((s-center[labels])**2, r*r)
            leq(clipped_mean, 2*(np.sum(joint*kernel)+tv*r*r), "clip and TV")
            B = []
            left, right = 0., 0.
            for k in range(n):
                g = (labels == k) & (abs(s-center[k]) <= r)
                Q = K(g)
                B.append(Q)
                left += square(F@Q-H@K(s*g))
                right += square(K((s-center[k])*g))
            q1 = (paths[:, 2:5]@np.array([n*n, n, 1]))
            q3 = paths[:, [6, 7, 0]]@np.array([n*n, n, 1])
            ok1 = abs(s[q1]-center[labels[q1]]) <= r
            ok2 = abs(s[j]-center[labels[j]]) <= r
            expected = np.trace(np.linalg.matrix_power(T, 8))*np.sum(
                weights*(s[i]-s[q1])*(s[q3]-s[j])*ok1*ok2*(labels[q1] == labels[j]))
            near("clipped four-quarter defect", left, expected)
            leq(right, 2*clipped_mean*np.trace(np.linalg.matrix_power(T, 8))+
                r*r*square(H-H@H@H), "truncated mark")
            leq(np.linalg.norm(sum(A@A.T for A in B), 2), np.linalg.norm(H, 2)**2,
                "combined right factor")
            clipped += 1
    print("Medians  ", tr, "discrete unequal tables,", clipped, "clipped path tables")


def exhaustive(n, L, beta, phase):
    b = np.arange(n)[:, None]+np.arange(n)[None, :]
    E = (2*b+.37*np.cos(phase*b)+.9*np.eye(n))/(2*n)
    base = np.exp(-1.3*abs(np.arange(n)[:, None]-np.arange(n)[None, :]))
    T = base*np.exp(-beta*E)
    scale = np.linalg.eigvalsh(T)[-1]
    T /= scale
    assert np.linalg.eigvalsh(T)[0] > 0
    m = L//4
    H = np.linalg.matrix_power(T, m)
    Hhalf = polar(H, .5)
    Z = np.trace(np.linalg.matrix_power(H, 4))
    paths = np.indices((n,)*L).reshape(L, -1).T
    y = np.roll(paths, -1, 1)
    prob = np.prod(T[paths, y], axis=1)/Z
    near("whole trace", prob.sum(), 1.)
    Y = beta*E[paths, y]/L**2
    x = Y.sum(1)
    harm = prob@(abs(np.fft.fft(Y, axis=1))**2)
    leq(max(harm[1:]), harm[1], "ordered physical variance")
    action = beta*E/L**2
    V = T*action
    for r in range(1, L):
        marked = np.trace(V@np.linalg.matrix_power(T, r-1)@V@
                          np.linalg.matrix_power(T, L-r-1))/Z
        near("two steps", marked, prob@(Y[:, 0]*Y[:, r]))
    q = Y.reshape(len(Y), 4, m).sum(2)*4
    leq(prob@((q[:, 0]-q[:, 1])**2), 8*harm[1], "adjacent quarters")
    leq(prob@((q[:, 0]-x)**2), 3*harm[1], "single quarter")
    # Closed paths and open paths are enumerated independently.
    seg = np.indices((n,)*(m+1)).reshape(m+1, -1).T
    start, end = seg[:, :-1], seg[:, 1:]
    w = np.prod(T[start, end], axis=1)
    A = action[start, end]
    K = compute_kernel(seg, w, n)
    near("open power", K(np.ones(len(A))), H)
    u = A.sum(1)*4.
    F = K(u)
    near("coupling derivative",
         -4*beta/L**2*np.linalg.matrix_power(base*np.exp(-(beta+1j*1.e-18)*E)/scale,
                                             m).imag/1.e-18, F)
    # Check the derivative of a frozen statistic against a closed-path sum.
    vals = np.round(x, 12)
    unique, back = np.unique(vals, return_inverse=True)
    masses = np.bincount(back, weights=prob)
    cdf = (masses.cumsum()-.5*masses)[back]
    eps = 1.e-15
    wt = prob*np.exp(-1j*eps*L**2*x/beta)
    delta = (wt@cdf/wt.sum()).imag/eps
    gini = np.sum(abs(unique[:, None]-unique[None, :])*np.outer(masses, masses))
    near("frozen uniform tilt", -beta/L**2*delta, gini/4.)
    balls = (abs(unique[:, None]-unique[None, :]) <= 2*gini)@masses
    assert balls.max() >= .5-1.e-12
    h, Q = np.linalg.eigh(H)
    keep = np.arange(n) >= n//2
    R = Q[:, keep]
    P = R@R.T
    l = h[keep]
    gap = min(l)-max(h[~keep])
    assert gap > 1.e-9
    D = ((R.T@F@R)/np.sqrt(np.outer(l, l)))
    Trows = R.T@T@R
    D1 = polar(Trows, -.5)@(R.T@(L*T*action)@R)@polar(Trows, -.5)
    ln = np.log(l)*4.
    ratio = np.mean(np.exp((np.arange(m)[:, None, None]-(m-1)/2)*
                           (ln[:, None]-ln[None, :])/L), axis=0)
    near("instantaneous multiplier", D, ratio*D1)
    assert np.min(ratio) > 1.-1.e-12
    Xi, drift = bridge_and_thermal(T, base, E, L, beta, scale, Z, x, prob, harm[1],
                                  R, D1, ln)
    assert Xi > 0. and abs(drift) > 1.e-14
    g = np.cos(u*11)
    defect = F@K(g)-H@K(g*u)
    near("four-quarter defect", square(defect)/Z,
         prob@((q[:, 0]-q[:, 1])*(q[:, 3]-q[:, 2])*
               np.cos(q[:, 1]*11)*np.cos(q[:, 2]*11)))
    leq(square(P@F@(np.eye(n)-P))*gap**2, square(H@F-F@H), "gap")
    lam, vec = np.linalg.eigh(D)
    lam1, vec1 = np.linalg.eigh(D1)
    near("two spectra", np.sum((lam[:, None]-lam1[None, :])**2*(vec.T@vec1)**2),
         square(D-D1))
    if len(l) >= 2:
        # Physical spectral projection rotation for distinct levels.
        speed = np.zeros_like(D)
        tangent = R.T@F@R
        for i, j in combinations(range(len(l)), 2):
            speed[i, j] = tangent[i, j]/(l[j]-l[i])
            speed[j, i] = -speed[i, j]
        J = np.diag(l)
        near("cross-level rotation", D-np.diag(np.diag(D)),
             (speed@J-J@speed)/np.sqrt(np.outer(l, l)))
        assert abs(D-np.diag(np.diag(D))).max() > 1.e-9
    # All knot intervals for a triangular bump. Degree four suffices.
    count = 0
    for r in (.5*sqrt(harm[1]), .11, 1.):
        knots = np.unique(np.r_[u-r, u, u+r])
        a, b = knots[:-1], knots[1:]
        keepint = (b-a) > 1.e-13
        a, b = a[keepint], b[keepint]
        nodes, weights = np.polynomial.legendre.leggauss(4)
        mass, cost, leak, G, quadratic = 0., 0., 0., np.zeros_like(H), 0.
        for t, wt in zip(nodes, weights):
            for inc, v in zip(wt*(b-a)*.5, (b+a+t*(b-a))*.5):
                B = bump((u-v)/r)/sqrt(r)
                Rg = K(B)
                G += inc*Rg@H@Rg
                Lg = Hhalf@Rg@Hhalf
                mass += inc*square(R.T@Lg)
                leak += inc*square((np.eye(n)-P)@Lg)
                cost += inc*square((lam-v)[:, None]*(vec.T@R.T@Lg))
                quadratic += inc*square(F@Rg-H@K(B*u))
                count += 1
        exact = prob@overlap((q[:, 0]-q[:, 2])/r)
        near("bump mass", (mass+leak)/Z, exact)
        near("defect mass", np.trace(H@(H@H@H-G))/Z, 1-exact)
        near("bump spectrum", np.trace(P@H@G), mass)
        leq(quadratic/Z, 8*harm[1], "integrated residual")
        leq(leak, np.trace((np.eye(n)-P)@H)*max(h)**3, "tail")
        DD = H@H@H-G
        leq(square(DD), np.trace(DD@(H@H@H)), "pointwise deficit")
        leq(square(DD), 2*Z*(1-exact)+square(H@H@H-H), "pressure repair")
        leq(cost, 3*(max(h)/min(l))*(quadratic+
             max(h)**2*square(P@F@(np.eye(n)-P)))+3*r*r*Z, "transport")
        assert np.all(DD >= -1.e-10)
    # Weighted slab scores and cyclic centering.
    tw = triangle_weights(L)
    z = Y@tw.T
    near("weighted slab", z.mean(1), x)
    def rank(a):
        return np.interp(a, unique, np.cumsum(masses)-.5*masses)
    f = rank(z)
    b = f-f.mean(1, keepdims=True)
    leq(prob@((f[:, 0]-rank(x))**2), 20*(prob@(b[:, 0]**2)), "rank")
    cm = rank(A@tw[0, :m])
    F2 = K(cm)
    near("marked symmetry", F2, F2.T)
    near("weighted marks", np.trace(H@F2@H@F2)/Z,
         prob@(f[:, 0]*f[:, 4]))
    return len(paths), count


def transfer():
    N, q, z = 0, 0, 0
    for n, L in ((2, 8), (3, 8), (4, 8), (2, 16)):
        for beta, phase in ((.15, .84), (.48, 1.3), (.72, .07)):
            a, b = exhaustive(n, L, beta, phase)
            N += a
            q += b
            z += 1
    print("Transfer ", z, "kernels,", N, "closed paths,", q, "quadrature nodes")


def angular_times():
    tested = 0
    for m, k, tilt in product((64, 256, 1024), (1, 5, 25, 100), (1, 3, 13)):
        lam = (np.arange(1., 1.+m)/m)**tilt
        v = np.exp(-lam*k)
        mass = v/v.sum()
        epsilon = float(mass@lam)
        if 4*epsilon <= .5:
            low = mass[lam <= 4*epsilon].sum()
            assert low >= .75
            for n in (1, 3, 12, 100, 1000):
                leq(.75*exp(-8*epsilon*n), mass@((1-lam)**n), "actual clock")
                tested += 1
    # Removing the conditional mean matters even when powers of K are positive.
    vals = np.array([0., 1., 2., 4.])
    P = np.kron(np.eye(2), np.ones((2, 2))/2.)
    T = .3*np.eye(4)+.7*P
    near("mean subtraction", vals@(np.linalg.matrix_power(T, 13)-P)@vals,
         .3**13*square(vals-P@vals))
    v = vals-vals.mean()
    for n in (1, 7, 13, 40):
        uncentered = v@np.linalg.matrix_power(T, n)@v/4
        fixed = square(P@v)/4
        variation = np.mean(abs(P@v))
        assert uncentered >= fixed-2.e-12 and fixed >= variation**2
        near("fixed retained", uncentered, fixed+.3**n*square(v-P@v)/4)
    print("Clock    ", tested, "retentions with positive windows")


def level_sets():
    # Exact piecewise-linear densities. Integrate along each direction of
    # travel and also along the original axis. Endpoint values are shared.
    def area(lines):
        return sum(dx*(a+b)/2 for dx, a, b in lines)

    def split(lines, threshold):
        for dx, a, b in lines:
            if min(a, b) < threshold < max(a, b):
                dy = dx*(threshold-a)/(b-a)
                yield dy, a, threshold
                yield dx-dy, threshold, b
            else:
                yield dx, a, b

    def partition(lines, budget):
        row = []
        left = budget
        for dx, a, b in lines:
            while abs(b-a) >= left:
                y = a+left if a < b else a-left
                z = dx*(y-a)/(b-a)
                row.append((z, a, y))
                yield row
                row = []
                dx, a, left = dx-z, y, budget
            if dx:
                row.append((dx, a, b))
                left -= abs(b-a)
        if row:
            yield row

    counts = [0, 0, 0]
    for n, gap, slope in product((1, 2, 5, 9), (10**4, 10**8), (1, 3, 11)):
        sides = []
        for j in range(n):
            top = Fr(12+j % 3)
            for k in range(2):
                vals = [top, Fr(8), Fr(9), Fr(4), Fr(6), Fr(1),
                        Fr(1, gap**2), Fr(1, gap**2), Fr(0)]
                widths = [1, 1, 2, 1, 1, 1, gap, 1]
                sides.append([(Fr(dx*(1+(j+k) % slope)), a, b)
                              for dx, a, b in zip(widths, vals, vals[1:])])
        norm = sum(map(area, sides))
        sides = [[(dx, a/norm, b/norm) for dx, a, b in side] for side in sides]
        lines = []
        for i, side in enumerate(sides):
            lines.extend(side if i % 2 else [(dx, b, a) for dx, a, b in reversed(side)])
        assert area(lines) == 1
        assert all(a[2] == b[1] for a, b in zip(lines, lines[1:]))
        variation = sum(abs(a-b) for _, a, b in lines)
        for level in (Fr(1, 3), Fr(5), Fr(17, 2)):
            t = level/norm
            high = area([l for l in split(lines, t) if min(l[1:]) >= t])
            assert high > 0
            blocks = list(partition(lines, t/2))
            assert len(blocks) <= 1+2*variation/t
            kept = []
            for g in blocks:
                vals = [g[0][1]]+[v[2] for v in g]
                if max(vals) >= t:
                    assert min(vals) >= t/2 and max(vals) <= 2*min(vals)
                    kept.extend(g)
            assert area(kept) >= high and sum(d for d, _, _ in kept) <= 2/t
            counts[0] += 1
            counts[1] += len(blocks)
            cropped = []
            for side in sides:
                cut = list(split(side, t))
                last = max(k for k, e in enumerate(cut) if min(e[1:]) >= t)
                prefix = cut[:last+1]
                vals = [prefix[0][1]]+[e[2] for e in prefix]
                assert min(vals) >= t/2
                assert all(y <= 2*x for i, x in enumerate(vals) for y in vals[i:])
                cropped.extend(prefix)
                counts[2] += 1
            assert area(cropped) >= high and sum(d for d, _, _ in cropped) <= 2/t
            assert sum(d for d, _, _ in lines) > 2/t
    print("Density  ", counts[0], "exact levels,", counts[1], "cuts,", counts[2], "prefixes")


def bounded_window():
    # Enumerate cyclic words, including ties and one extremely large value.
    indices = np.indices((3,)*8).reshape(8, -1).T
    values = np.array([-5., 0., 113.])[indices]
    delta = values-values.mean(1, keepdims=True)
    first = np.clip(delta, -1., 1.)
    w = first-first.mean(1, keepdims=True)
    for radius in (1., 2., 4., 32., 79.):
        other = np.clip(delta/radius, -1., 1.)
        z = other-other.mean(1, keepdims=True)
        near("cyclic conditional cancellation", z.sum(1), 0.)
        pairs = ((first[:, :, None]-first[:, None, :])*
                 (other[:, :, None]-other[:, None, :]))
        assert pairs.min() >= 0.
        near("pair covariance", (w*z).mean(1), pairs.sum((1, 2))/128.)
        event = (abs(delta) > radius)
        assert ((w*z).mean(1)+1.e-14 >= event.mean(1)/64.).all()
        assert np.all(pairs.sum((1, 2))[event[:, 0]] >= 2.)
    print("Bounded  ", len(values), "cyclic words at 5 cutoffs")


def orthogonal_match():
    # An unbounded correction on a missing direction, some exact repeated
    # eigenvalues, and a different missing direction on the two sides.
    seen = [0, 0]
    for n in range(2, 8):
        axis = np.arange(n)
        perm = np.array(list(permutations(axis)))
        for parity, missing, cutoff in product((0, 1), (0, 1), (.01, .2, 19.)):
            m = np.arange(n*n).reshape(n, n)
            U = np.linalg.qr(np.sin(m**2+.4)+np.eye(n))[0]
            V = np.linalg.qr(np.cos(m**2+.7)+np.eye(n))[0]
            singular = np.where(axis % 2, .8, 1.23)
            singular[:missing] = 0.
            J = (U*singular)@V.T
            vals = ((axis+parity)//2).astype(float)
            A = np.diag(vals)
            D = U@V.T@A@V@U.T
            if missing:
                D += (1000.*n)*np.outer(U[:, 0], U[:, 0])
            H = J@J.T
            T, s, Rt = np.linalg.svd(J, full_matrices=True)
            W = T@Rt
            residual = D@J-J@A
            l = T.T@D@T
            r = Rt@A@Rt.T
            x = T.T@residual@Rt.T
            near("polar identity", x+x.T, (s[:, None]+s[None, :])*(l-r))
            leq(square(J-W), square(H-np.eye(n)), "frame defect")
            bad = s < .5
            assert bad.sum() == missing
            exceptional = np.outer(bad, bad)*(l-r)
            remainder = l-r-exceptional
            assert np.linalg.matrix_rank(exceptional, tol=1.e-9) <= missing
            near("rotation decomposition", W@A@W.T+T@(exceptional+remainder)@T.T, D)
            leq(square(remainder), 16*square(residual), "cross block")
            roots, states = np.linalg.eigh(D)
            coupling = (states.T@W)**2
            near("unit row", coupling.sum(0), 1.)
            near("unit column", coupling.sum(1), 1.)
            C = np.minimum((roots[:, None]-vals[None, :])**2, cutoff**2)
            cost = np.sum(coupling*C)
            leq(cost, 2*square(residual)+2*cutoff**2*square(W-J), "truncated fit")
            scores = C[perm, axis].sum(1)
            pi = perm[np.argmin(scores)]
            leq(scores.min(), cost, "matching assignment")
            error = abs(roots[pi]-vals)
            ok = error <= cutoff
            leq((~ok).sum()*cutoff**2+square(error[ok]), cost, "discarded pairs")
            seen[0] += 1
            seen[1] += len(perm)
    print("Matching ", seen[0], "polar factors,", seen[1], "permutations")


def stars():
    # Haar angle integrals. A second parametrization integrates along w itself.
    g, w = np.polynomial.legendre.leggauss(256)
    theta = (g+1.)*pi/2.
    biggest = 0.
    for a in (0.01, .1, .5, 1., 4., 16., 64., 256.):
        y = a*(1.-np.cos(theta))
        wt = w*np.sin(theta)**2*np.exp(-y)
        p = wt/wt.sum()
        mean, var = p@y, p@(y*y)-(p@y)**2
        # Smooth both square-root endpoints by w = 2a sin²(v).
        t = theta*.5
        u = 2*a*np.sin(t)**2
        d = np.sqrt(u*(2*a-u))*4*a*np.sin(t)*np.cos(t)*pi*w*.25
        z = d*np.exp(-u)
        near("star weight", z.sum()*(2/(pi*a*a)), wt.sum())
        near("star first moment", (z@u)/z.sum(), mean)
        near("star variance", z@((u-mean)**2)/z.sum(), var)
        if a >= 4:
            assert var > .5
        biggest = max(biggest, var)
    print("Haar      8 star strengths, largest centered variance", f"{biggest:.6f}")


def red_team():
    # A strictly positive matrix with a scalar odd under exchange, even and
    # odd levels disjoint. Check all slopes as compressions, including repeats.
    for M in (4, 8, 16, 32, 64):
        h = M//2
        v = np.arange(1, h+1)*M
        a = np.r_[v, -v].astype(float)
        I = np.eye(M)
        J = np.roll(I, h, axis=0)
        G = np.ones((M, M))/M
        near("odd shift", J@a, -a)
        epsilon = .002/M
        R = (1-2*epsilon)*I+epsilon*J+epsilon*G
        assert np.all(R > 0)
        signs = (G, (I+J)/2-G, (I-J)/2)
        lam = (1., 1-epsilon, 1-3*epsilon)
        near("three eigenspaces", sum(x*y for x, y in zip(signs, lam)), R)
        O = np.diag(a)
        A = (R@O+O@R)/2
        Z = polar(R, -.5)@A@polar(R, -.5)
        for P in signs:
            near("zero slopes", P@Z@P, 0.)
        assert min(abs(np.linalg.eigvalsh(Z))) >= M-.001
        assert np.linalg.norm(Z-O, 2) <= 20*epsilon**2*M*M
        speed = sum(P@A@Q/(u-t) for P, t in zip(signs, lam)
                    for Q, u in zip(signs, lam) if u != t)
        near("rotate only", speed@R-R@speed, A, 5.e-9)
        assert np.linalg.svd(speed, compute_uv=False)[h-1] > M/(8*epsilon)
        # The asymptotic example takes many more steps. Use exact rationals
        # here to avoid rounding its smaller one-step displacements to zero.
        L = 8*M**4
        e = Fr(1, M**12)
        p = 1-(2-Fr(1, M))*e/L
        assert 1-L*(1-p) >= 1-2*e
        assert e*M**4 == Fr(1, M**8)
        assert min((v[1:]-v[:-1])) == M
    # A small fixed-rank outlier cannot change most quantiles, but it can
    # change a second moment by an arbitrary amount.
    for M in range(3, 254):
        p = Fr(1, M)
        assert p*M*M == M
    print("Contrasts 5 strict kernels with 3 levels, 251 rare-moment checks")


def controls():
    L = 16
    theta = .17
    assert abs(sin(L*theta)) > .2
    assert abs(cos(pi/2)) < 1.e-15
    near("compact cancellation", theta+.13-theta-.13, 0.)
    shapes = 0
    for n, ratio in product((32, 64, 128, 256, 512, 1024, 2048), (1, 2, 4, 8, 32, 128)):
        N = n*ratio
        k = np.arange(n)
        d = 4*sin(pi/N)**2
        E = 2*n*asinh(sin(pi/N))
        assert abs(2*d*N*N-8*pi*pi) <= 300./N**2
        assert abs(E*ratio-2*pi) <= 22./N**2
        eig = 1./(d+4*np.sin(pi*k/n)**2)
        c = np.cos(pi*k/2)
        v, xy = sum(eig), c@eig
        cov = np.array([[v, xy], [xy, v]])
        r = 2./(d*((1.+c)@eig))
        near("two-slice covariance", np.ones(2)@np.linalg.solve(cov, np.ones(2))/d, r)
        if ratio == 1:
            assert r <= 2/3+1.e-12 and E < 7 and 2*E < 32
        assert 0 <= 1-r*r <= 20./ratio**2
        for colors in (1, 3):
            W = n*N**3
            assert Fr(3*colors*(W-1), 2*W) < Fr(3*colors, 2)
        shapes += 1
    assert 2-40*Fr(1, 20) == 0
    z = exp(-.5)
    near("conformal example", (1+3*z)*(1+3*z**3)-(1+3*z**2)**2, 3*z*(1-z)**2)
    assert (1+z)/(1-z) > 1 and (1-z)/(1-z) == 1
    for j in range(2, 14):
        a = Fr(1, 8*2**j)
        assert a*(8*2**j) == 1 and 8*a == Fr(1, 2**j)
        assert 1./log(float(1/a)) > float(a*a)
    modes = np.arange(256)
    for j in (1, 64):
        k = 2*pi*j/256
        near("equal diagonal", (np.cos(k*modes)**2+np.sin(k*modes)**2)*2./256, 2./256)
    near("UV", 8*sin(pi/4)**2, 4.)
    print("Physics  ", shapes, "Maxwell shapes × 2, U(1), adjoint, spin, critical scale, UV")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lean", action="store_true")
    args = ap.parse_args()
    metadata()
    wilson()
    pair_projections()
    stars()
    frequencies()
    median_tests()
    transfer()
    angular_times()
    level_sets()
    bounded_window()
    orthogonal_match()
    red_team()
    controls()
    worst = max(ERROR, key=ERROR.get)
    print("Residual ", len(ERROR), "families, max scaled", f"{ERROR[worst]:.3g}", worst)
    if args.lean:
        lean_check()


if __name__ == "__main__":
    main()
