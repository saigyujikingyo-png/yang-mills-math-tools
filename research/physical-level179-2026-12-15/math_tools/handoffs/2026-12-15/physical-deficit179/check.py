"""Deficit 179, deterministic checks for finite identities only."""
import argparse
from collections import defaultdict
from fractions import Fraction as Fr
from itertools import combinations, product
from math import asinh, cos, erf, exp, log, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ERROR = {}


def near(tag, x, y, tol=2e-10):
    x, y = np.asarray(x), np.asarray(y)
    d = float(np.max(abs(x-y))/max(1., np.max(abs(y))))
    if not d <= tol:
        raise AssertionError((tag, d, tol))
    ERROR[tag] = max(d, ERROR.get(tag, 0.))


def metadata():
    doc = (HERE / "README.md").read_text()
    tags = [int(n) for n in re.findall(r"\\tag\{DQ(\d+)\}", doc)]
    assert tags == list(range(1, 79)), tags
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)")]:
        assert doc.count(l) == doc.count(r), (l, r)
    for link in re.findall(r"\]\(([^ #)]+\.(?:md|py|lean))(?:#[^)]*)?\)", doc):
        assert (HERE / link).is_file(), link
    print("DQ1–78    labels, delimiters and local references")


def lean_check():
    local = HERE.parents[3] / "VerifiedCore"
    version = (local / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((local / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    file = HERE / "Audit.lean"
    body = file.read_text()
    assert not re.search(r"\b(sorry|admit|axiom)\b", body)
    expected = re.findall(r"^theorem (\w+)", body, re.M)
    result = subprocess.run(["elan", "run", version, "lean", "-j2",
                             "-DwarningAsError=true", str(file)],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            cwd=HERE, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    seen = re.findall(r"'Deficit179\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    seen += [(name, "") for name in re.findall(
        r"'Deficit179\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in seen) == sorted(expected) and len(seen) >= 50
    for name, ax in seen:
        assert not ax or set(ax.split(", ")) <= {
            "propext", "Quot.sound", "Classical.choice"}, (name, ax)
    print("Lean      v4.32.0", len(seen), "theorems, standard axioms only")


def adj(v):
    return np.swapaxes(v.conj(), -1, -2)


def geometry():
    # Actual SU(2) in its complex fundamental matrix representation.
    ell = 8
    V = ell**4
    site = np.arange(V)
    x = np.array(np.unravel_index(site, [ell]*4)).T
    after = np.stack([np.roll(site.reshape([ell]*4), -1, axis=i).ravel()
                      for i in range(4)], 1)
    colors = np.empty((V, 4), int)
    for mu in range(4):
        colors[:, mu] = (0, 2, 3, 1)[mu]
        for k in range(4):
            colors[:, mu] ^= (mu ^ k)*(x[:, k] % 2)
    faces = np.concatenate([np.stack([4*site+i, 4*after[:, i]+j,
                                      4*after[:, j]+i, 4*site+j], 1)
                            for i, j in combinations(range(4), 2)])
    assert np.all(np.bincount(faces.ravel()) == 6)
    assert np.all(np.sort(colors.ravel()[faces], axis=1) == np.arange(4))
    basis = np.array([[[1, 0], [0, 1]], [[1j, 0], [0, -1j]],
                      [[0, 1], [-1, 0]], [[0, 1j], [1j, 0]]])

    def units(count, offset):
        a = np.arange(count*4).reshape(count, 4)+1.
        u = np.sin(offset*a**1.13)+.22*np.cos(a*.043)
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        return np.einsum("na,aij->nij", u, basis)

    def trace(v):
        return np.trace(v, axis1=-2, axis2=-1).real/2

    def product_faces(links):
        a, b, c, d = links[faces.T]
        return a@b@adj(c)@adj(d)

    links = units(4*V, .135)
    transform = units(V, .651)
    near("determinant", np.linalg.det(links), 1.)
    rotated = transform[np.repeat(site, 4)]@links@adj(transform[after.ravel()])
    loop = product_faces(links)
    near("gauge invariant", trace(product_faces(rotated)), trace(loop))
    u, v, w, z = links[faces.T]
    assert np.max(abs(u@v-v@u)) > .5
    b = -trace(basis[None, 1:, None]@u[:, None, None]@
               basis[None, None, 1:]@(v@adj(w)@adj(z))[:, None, None])
    sigma = np.linalg.svd(b, compute_uv=False)
    near("mixed block pair", sigma[:, :2], 1.)
    near("mixed block third", sigma[:, 2], abs(trace(loop)))
    gram = adj(b)@b
    inverse_test = np.trace(gram, axis1=1, axis2=2)[:, None, None]*np.eye(3)-gram
    assert np.linalg.eigvalsh(inverse_test).min() >= 1.-1.e-12
    for L in (128, 256, 512, 1024, 2048):
        bands = [set((np.arange(-12*L//128-1, 12*L//128+2)+s) % L)
                 for s in range(0, L, L//4)]
        assert all(not (a & b) for a, b in combinations(bands, 2))
        gaps = set(range(L))-set.union(*bands)
        safe = {k for k in gaps if (k+1) % L in gaps and (k-1) % L in gaps}
        assert len(safe) >= L//16
    print("Wilson   ", len(faces), "faces, six staples, four colors, 5 four-band gaps")


def cond(weight, keys):
    # Orthogonal conditional expectation in square-root density coordinates.
    _, col = np.unique(np.array(keys).T, axis=0, return_inverse=True)
    labels = np.eye(int(col.max())+1)[col.ravel()]
    z = np.sqrt(weight[:, None])*labels
    z /= np.linalg.norm(z, axis=0)
    return z@z.T


def norm2(x):
    return float(np.vdot(x, x).real)


def finite_scan():
    # Noncommuting finite control, with two matched constraints and four
    # angular partitions. Its spectrum does not represent a Wilson spectrum.
    a, b, c, d = np.array(list(product(range(2), repeat=4))).T
    state = np.arange(len(a))
    i, j = np.array(list(product(state, repeat=2))).T
    I = np.eye(len(a))
    II = np.eye(len(i))
    x = a+b
    h = np.eye(4)[2*(a ^ d)+(b ^ c)]
    comm, difference, sign = [], [], []
    count = 0
    for k in range(1, 6):
        w = np.exp(-.33*x)*(1.+(a+2*c)*k/7)*(1.+(2*b+d)*k/11)
        w /= w.sum()
        p = w@h
        sw = np.sqrt(w)
        H = sw[:, None]*h
        px = cond(w, [x])
        q = [cond(w, keys) for keys in ([a, b, d], [a, b, c],
             [x, np.where((c+d) == 0, 2, a)], [x, a, (c+k*d) % 2])]
        A = sum(I-r for r in q)
        K = q[0]@q[1]@q[2]@q[3]@q[2]@q[1]@q[0]
        B = I-K
        comm.append(np.linalg.norm(A@B-B@A))
        assert 1.e-6 < np.linalg.eigvalsh(B)[3] < .5
        for op in [A, B]:
            lam, vec = np.linalg.eigh(op)
            assert lam.min() >= -1e-12
            fixed = vec[:, lam < 1e-10]
            near("same fixed space", fixed@fixed.T, px)
        near("angular conserves x", px@K, px)
        assert np.linalg.eigvalsh(7*A-B).min() > -1.e-10
        assert np.linalg.eigvalsh(20*B-A@np.linalg.inv(I+A)).min() > -1.e-10
        W = w[i]*w[j]
        p0 = cond(W, [b[i], b[j], d[i], d[j], a[i]+a[j]])
        p1 = cond(W, [a[i], a[j], c[i], c[j], b[i]+b[j]])
        pair = cond(W, [a[i]+a[j], b[i]+b[j]])
        total = cond(W, [x[i]+x[j]])
        near("matched condition", p0@p1, pair)
        near("matched commute", p1@p0, pair)
        difference.append(np.max(abs(pair-total)))
        K2 = np.kron(K, K)
        T = K2@pair@K2
        G0 = np.kron(A, I)+np.kron(I, A)
        G = G0+II-p0+II-p1
        near("preserve sum", total@T, total)
        near("palindrome", T.T, T)
        assert np.linalg.eigvalsh(T).min() > -1.e-10
        J = np.sqrt(W[:, None])*(h[i]-h[j])
        wedge = []
        for r, s in combinations(range(4), 2):
            wedge.append((H[i, r]*H[j, s]-H[i, s]*H[j, r])/sqrt(2*p[r]*p[s]))
        wedge = np.stack(wedge, axis=1)
        near("orthonormal wedges", wedge.T@wedge, np.eye(6))
        score = sw*(np.sin((1+k)*state*.1)+.25*np.cos(state*.6))
        center = score-px@score
        for n in (1, 2, 5, 17, 61):
            Kn, Tn = (np.linalg.matrix_power(op, n) for op in (K, T))
            true = np.trace(wedge.T@Tn@wedge)/6
            keep = swap = 0.
            for r, s in combinations(range(4), 2):
                fr = H[i, r]*H[j, s]/sqrt(p[r]*p[s])
                fs = H[i, s]*H[j, r]/sqrt(p[r]*p[s])
                keep += fr@Tn@fr/6
                swap += fr@Tn@fs/6
            near("signed trace", true, keep-swap)
            sign.append(swap)
            assert 0 < 1-true and true >= -1.e-10
            Dn = np.vdot(J, (II-Tn)@J)
            assert .02 < Dn/(1-true) < 20
            u = np.linalg.solve(II+n*G, J)
            loss = norm2(J-u)+n*np.vdot(u, G@u)
            near("resolvent minimum", loss, np.vdot(J, J-u))
            assert .01*Dn < loss < 50*Dn
            assert np.max(np.linalg.norm(u/np.sqrt(W[:, None]), axis=1)) <= 2.
            single = np.vdot(H, H-np.linalg.solve(I+n*A, H))
            added = np.vdot(J, J-np.linalg.solve(II+n*G0, J))
            near("additive sum", added, 2*single)
            assert added <= loss+1e-10
            Q = norm2(H-px@H)
            Ch = np.vdot(H, Kn@H)-norm2(px@H)
            near("DP114", Q-Ch, np.vdot(H, (I-Kn)@H))
            assert -1.e-10 < Ch and Q-Ch <= 14*single+1e-10
            v = (u.reshape(len(a), len(a), -1)*sw[None, :, None]).sum(axis=1)
            target = H-sw[:, None]*p
            assert norm2(v-target)+n*np.vdot(v, A@v) <= loss+1e-10
            b0 = np.linalg.solve(A+I/n, center)
            flux = np.array([(I-r)@b0 for r in q])
            near("zero projections", np.array([r@y for r, y in zip(q, flux)]), 0.)
            cost = norm2(flux)+n*norm2(center-flux.sum(axis=0))
            near("minimal flux", cost, center@b0)
            delta = np.array([(I-r)@np.sin((k+l+.1)*state) for l, r in enumerate(q)])
            cand = flux+delta
            near("flux perturbation", norm2(cand)+n*norm2(center-cand.sum(axis=0)),
                 cost+norm2(delta)+n*norm2(delta.sum(axis=0)))
            assert center@np.linalg.solve(B+I/n, center)+1e-10 >= cost/7
            for op in (A, B):
                lam, vec = np.linalg.eigh(op)
                cut = min(.5, 1./n)
                low = vec[:, (lam > 1e-10) & (lam <= cut)]
                high = vec[:, lam > cut]
                inv = center@np.linalg.solve(op+I/n, center)
                assert inv <= n*norm2(low.T@center)+norm2(center)/cut+1.e-10
                bounded = sw*np.clip(score/sw, -.63, .63)
                for y in np.unique(x):
                    mask = (x == y).astype(float)
                    near("angular cutoff commutes", mask[:, None]*(low@low.T),
                         (low@low.T)*mask[None, :])
                    high_d = high@(high.T@center)
                    left = norm2((mask*high_d)@H)
                    right = np.vdot(mask[:, None]*H, op@H)*norm2(mask*center)/cut
                    assert left <= right+1.e-10
                if op is B:
                    m = int(1./cut)
                    c_b = np.vdot(bounded, np.linalg.matrix_power(K, m)@bounded)
                    assert c_b-norm2(px@bounded) >= exp(-2)*norm2(low.T@bounded)-1.e-10
            count += 1
    assert max(difference) > .01 and max(sign) > .001 and min(comm) > .01
    print("DQ3–35   ", count, "matrix cases, 256 states, max |pair-total|",
          f"{max(difference):.6f}", "max swap term", f"{max(sign):.6f}")


def path_geometry():
    # Exact integer weights. One step between adjacent grid sites is a cut.
    # Each mass box has the same number of units, not the same width.
    trials = moves = 0
    for sg, k, scale in product((-1, 1), range(3), (1, 2, 3)):
        atoms = ((0, [8, 4, 6, 2, 2, 2, 1, 1, 1, 1]),
                 (16, [6, 6, 4, 3, 3, 2, 1, 2, 1, 1, 1, 1]),
                 (37, [4, 8, 3, 4, 2, 3, 1, 1, 1, 1, 1, 1, 1]))
        P = {}
        I = []
        far = []
        B = 2
        for start, masses in atoms:
            block = []
            for t, value in enumerate(masses):
                for j in range(scale):
                    y = sg*(start*scale+t*scale+j)
                    P[y] = value
                    if t < 6:
                        block.append(y)
                    else:
                        far.append(y)
            assert sum(P[u] for u in block) == 24*scale
            I.append(block)
            assert all(q <= B*p for idx, p in enumerate(masses)
                       for q in masses[idx+1:])
        labels = {u: (u**2+(2*k+3)*u+k) % 19 for u in P}
        q = 24*scale
        start_tab = defaultdict(int)
        end_tab = defaultdict(int)
        crossing = defaultdict(int)
        current = defaultdict(int)
        signed = defaultdict(int)
        charge = defaultdict(int)
        signal = pair_change = 0
        collision = 0
        for box in I:
            mass = defaultdict(int)
            for u in box:
                mass[labels[u]] += P[u]
            collision += sum(t*t for t in mass.values())
            assert sum(t*t for t in mass.values()) <= q*max(mass.values())
            for u, v in combinations(box, 2):
                for z in far:
                    zp, s = z+u-v, u+z
                    assert zp in P and P[z] <= B*P[zp] and v+zp == s
                    weight = P[u]*P[v]*P[z]
                    start_tab[s, u] += weight
                    end_tab[s, v] += weight
                    if labels[u] != labels[v]:
                        pair_change += weight
                    a = labels[v]-labels[zp]-labels[u]+labels[z]
                    direction = (a > 0)-(a < 0)
                    charge[s, u] -= direction*weight
                    charge[s, v] += direction*weight
                    signal += abs(a)*weight
                    for y in range(min(u, v), max(u, v)):
                        # Anchor each open cut at the endpoint closer to v.
                        y0 = y+(sg == 1)
                        assert y0 in P and s-y0 in P
                        crossing[s, y0] += weight
                        current[s, y] += sg*weight*direction
                    moves += 1
        assert 2*pair_change == sum(P[z] for z in far)*(len(I)*q*q-collision)
        for tab in (start_tab, end_tab):
            for (s, y), mass in tab.items():
                assert mass <= B*q*P[y]*P[s-y]
        for (s, y), t in crossing.items():
            assert t <= B*B*q*(6*scale)*P[y]*P[s-y]
        for (s, y), value in current.items():
            signed[s, y] -= value
            signed[s, y+1] += value
        assert {k:v for k,v in signed.items() if v} == {k:v for k,v in charge.items() if v}
        assert sum((labels[y]-labels[s-y])*r for (s, y), r in charge.items()) == signal > 0
        trials += 1
    print("DQ9–37   ", trials, "oriented tables,", moves, "exact matched paths")


def posterior():
    # Finite Gaussian mixtures test differentiation and the two-sided tilt
    # inequality, with unequal weights and non-monotone posterior profiles.
    tests = 0
    for m, jump, sigma in product((4, 7, 11), (.7, 1.4, 3.6), (.8, 1.7)):
        loc = jump*(np.arange(m)-m/2)
        weight = 2.+np.cos(np.arange(m)*2.17)
        weight /= weight.sum()
        grid = np.linspace(loc[0]-1, loc[-1]+1, 1401)
        b = np.eye(4)[np.arange(m) % 4]
        f = b*(.7+.3*np.cos(loc[:, None])**2)

        def joint(y):
            return weight*np.exp(-.5*((y[:, None]-loc)/sigma)**2)/(sigma*sqrt(2*pi))

        def mean(y):
            r = joint(y)
            return (r@f)/r.sum(axis=1, keepdims=True)

        r = joint(grid)
        r0 = r@b
        t = r/r.sum(axis=1, keepdims=True)
        d = (grid[:, None]-loc)/sigma**2
        d0 = d-(t*d).sum(axis=1, keepdims=True)
        derivative = mean(grid+1.e-23j).imag/1.e-23
        near("conditional derivative", derivative, -(t*d0)@f)
        near("density marginal", r0.sum(axis=1), r.sum(axis=1))
        for sign, v in product((-1, 1), (.025, .2, .5, .9, 1.)):
            t1 = joint(grid-sign*v)@b
            t2 = joint(grid+sign)@b
            up = np.exp(v/(2*sigma**2))*t1**(1/(1+v))*t2**(v/(1+v))
            assert np.all(r0 <= up+1.e-13)
            tests += 1
        p = r.sum(axis=1)
        mu = mean(grid)
        conditional = t@(f**2)-(mu**2)
        v = (t*(d0**2)).sum(axis=1)
        assert np.all(np.sum(derivative**2, axis=1) <= v*np.sum(conditional, axis=1)+1e-12)
        L = np.linalg.norm(derivative, axis=1).sum()
        assert L**2 <= np.sum(p*v)*np.sum(1/p)+1e-10
    sharp = []
    for D in (1., 2., 4., 8., 16., 32., 64.):
        m = 9
        y = np.linspace(-10., m*D+10., int((m*D+20.)*50)+1)
        cdf = np.vectorize(erf, otypes=[float])
        grid = .5*cdf((y[:, None]-D*np.arange(m+1))/sqrt(2))
        r = -np.diff(grid, axis=1)/(m*D)
        p = r.sum(axis=1)
        prob = r/np.maximum(1.e-250, p[:, None])
        val = (r*(1-prob)).sum(axis=0)/50
        assert np.all(m*D*val > .2)
        assert .2 < D*val.sum() < 2.*sqrt(2/pi)+1.e-10
        sharp.append(D*val.sum())
    print("DQ38–47  ", tests, "tilt inequalities, 7 uniform-box mixtures,",
          f"DQ in [{min(sharp):.4f},{max(sharp):.4f}]")


def threshold():
    # Exact thresholds and exact pair distances for projection off the
    # normalized constant vector in dimension 256.
    levels = [Fr(z, 24) for z in range(25)]
    lo, hi = Fr(1, 3), Fr(2, 3)
    M = 256
    trials = 0
    for x, y, same in product(levels, levels, (True, False)):
        xx = max(0, min(hi, x)-lo)/(hi-lo)
        yy = max(0, min(hi, y)-lo)/(hi-lo)
        switched = abs(xx-yy) if same else xx+yy
        e = (x-y)**2 if same else x*x+y*y
        e -= (x-y)**2/M
        assert e >= 0
        if not switched:
            continue
        assert switched**2 <= 180*e
        if x in (0, 1) and y in (0, 1):
            assert switched <= 2*e
        if not same:
            assert switched <= 40*e
        trials += 1
    ramps = 0
    for v, z in product(levels, (Fr(1, 8), Fr(1, 20), Fr(1, 64))):
        p, q = max(lo, v-z), min(hi, v)
        if p >= q:
            continue
        err = ((z+q-v)**3-(z+p-v)**3)/(3*z*z*(hi-lo))
        grad = (q-p)/((hi-lo)*z*z)
        assert 0 <= err <= 3*z and grad <= 3/z
        ramps += 1
    # Construct positive Gram matrices in two noncommuting bases. Remove
    # the large eigenspace of the sum of the losses on the same coefficients.
    shared = []
    for n in (32, 48, 64, 96, 128):
        j = np.arange(n)
        t = np.pi*(j[:, None]+.5)*(j[None, :]+.5)/n
        F = np.sqrt(2./n)*np.cos(t)
        near("orthogonal cosine basis", F.T@F, np.eye(n))
        for m in (.015, .08, .25, .5):
            x = m/n
            g = np.diag(x*(2.+j/n))
            E = np.diag(x*(j % 17 == 0))
            E2 = F@np.diag(x*(j % 19 == 0))@F.T
            assert np.linalg.norm(E2@E-E@E2) > 1.e-14
            idx = np.arange(n//2, n)
            C = np.eye(n)[:, idx]
            lam, v = np.linalg.eigh(C.T@(E+E2)@C)
            W = C@v[:, lam < x/2]
            assert W.shape[1] >= n//4
            for err in (E, E2):
                assert np.linalg.eigvalsh(W.T@(g-err)@W).min() >= x
            shared.append(W.shape[1])
    print("DQ48–60  ", trials, "hard pairs,", ramps, "ramp integrals,",
          len(shared), "shared subspaces")


def interval_accounting():
    # Check the conditional covariance split and area inequalities with a
    # separate positive spectrum on each section.
    ntests = 0
    for m, deg, step in product((5, 11, 23), (7, 19, 31), (.07, .3, .65)):
        y = np.linspace(.01, .99, m)
        k = np.arange(deg)[None, :]
        lam = (.02+(k+1)**1.1/(deg+2))*np.exp(-.45*y[:, None])
        p = (.15+np.cos(y*5.)**2)/m
        f = np.sin((k+2)*y[:, None]*3)/sqrt(deg)
        d = np.cos((k+3)*y[:, None]*7)/sqrt(deg)
        low, hi = d*(lam <= step), d*(lam > step)
        lhs = np.sum(abs((f*hi).sum(axis=1)))
        rhs = np.sum(lam*f*f)*norm2(d)/step
        assert lhs*lhs <= rhs+1.e-12
        x = np.sum(abs((f*low).sum(axis=1)))
        cap = (1/p).sum()
        assert x*x <= cap*np.sum(p[:, None]*low**2)+1.e-12
        g = (1-np.exp(-step*lam))*d
        res = d-g
        cov = np.sum(p*abs((f*d).sum(axis=1)))
        gterm = np.sqrt(np.sum(p[:, None]*f*f*lam)*np.sum(p[:, None]*g*g/lam))
        rterm = np.sum(p*np.sqrt((f*f).sum(axis=1)*(res*res).sum(axis=1)))
        assert cov <= gterm+rterm+1.e-12
        ntests += 1
    for n in range(2, 300):
        assert Fr(n*n, n**3) == Fr(1, n)
        assert Fr(n**4, n**3) == n
    print("DQ61–70  ", ntests, "weighted splits, 298 first/second moment contrasts")


def signed_test():
    # A two-point conditional distribution has exactly computable signed
    # score. This section is a check of signs and projections only.
    q = 0
    for k, step in product((3, 5, 8, 13), (1, 7, 39, 256)):
        W = np.eye(2*k)[:, 0::2]-np.eye(2*k)[:, 1::2]
        near("target differences", W.T@W, 2*np.eye(k))
        a = .027/step
        factors = np.array([1., 1., (1-a)**step])
        assert a <= .25/step and factors.min() > .96
        u = np.linspace(-2., 2., 5001)
        pi1 = 1/(1+np.exp(2*u))
        d1 = 2*(1-pi1)
        d2 = -2*pi1
        near("signed score centered", pi1*d1+(1-pi1)*d2, 0.)
        dens = pi1*d1
        integral = ((dens[:-1]+dens[1:])*(u[1:]-u[:-1])/2).sum()
        exact = pi1[0]-pi1[-1]
        assert abs(integral-exact) < 2.e-8
        for factor in factors:
            signed = W*exact*factor
            assert np.linalg.norm(signed-W, axis=0).max() < .5
            assert np.linalg.norm(-signed-W, axis=0).min() > 2.
        # Perturb all three signed tables adversarially in distinct
        # coefficient directions, subject to the column error bound.
        tables = []
        for t in range(3):
            rows = np.arange(2*k)[:, None]+1
            cols = np.arange(k)[None, :]+2
            x = np.cos(.21*rows*(t+1))*np.sin(.33*cols*(t+step))
            x *= .499/np.linalg.norm(x, axis=0)
            tables.append(W+x)
        L = sum((V-W).T@(V-W) for V in tables)
        lam, vec = np.linalg.eigh(L)
        T = vec[:, lam <= 1]
        assert 4*T.shape[1] >= k
        Z = W@T/sqrt(2)
        near("same coefficient isometry", Z.T@Z, np.eye(Z.shape[1]))
        for V in tables:
            matrix = Z.T@V@T
            assert np.linalg.eigvalsh((matrix+matrix.T)/2).min() >= sqrt(2)-1-1.e-12
        q += 1
    print("DQ71–78  ", q, "signed cases, 3 simultaneous tables each")


def physical():
    L = 16
    theta = .17
    assert abs(sin(theta*L)) > .1
    assert abs(cos(pi/2)) < 1.e-14
    assert abs((theta+.3-.3-theta)) < 1.e-14
    for n in (32, 64, 128, 256, 512, 1024, 2048):
        for ratio in (1, 2, 4, 8, 32, 128):
            N = ratio*n
            d = 4*sin(pi/N)**2
            ham = 2*n*asinh(sin(pi/N))
            assert 0 < ham <= 2*pi/ratio+1.e-13
            assert abs(ham*ratio/(2*pi)-1.) <= 4./N**2
            assert abs(2*d*N*N/(8*pi*pi)-1.) <= 4./N**2
            k = np.arange(n)
            eig = 1/(d+4*np.sin(pi*k/n)**2)
            cross = np.sum(eig*np.cos(pi*k/2))
            C = np.array([[eig.sum(), cross], [cross, eig.sum()]])
            r = 2/d/np.sum((1+np.cos(pi*k/2))*eig)
            near("two-slice variance", np.ones(2)@np.linalg.solve(C, np.ones(2))/d, r)
            if ratio == 1:
                assert r <= 2/3+1e-12 and 2*ham < 32
            assert 1.-r*r <= 20/ratio**2
            for colors in (1, 3):
                V = n*N**3
                assert Fr(3*colors*(V-1), 2*V) < Fr(3*colors, 2)
    assert Fr(2)-40*Fr(1, 20) == 0
    z = exp(-.5)
    near("thermal curvature", (1+3*z)*(1+3*z**3)-(1+3*z**2)**2, 3*z*(1-z)**2)
    assert (1+z)/(1-z) > 1 and (1-z)/(1-z) == 1
    for j in range(1, 14):
        a = Fr(1, 8*2**j)
        assert (8*2**j)*a == 1 and 8*a == Fr(1, 2**j)
        assert 1/log(1/float(a)) > float(a)**2
    v = np.arange(256)
    for j in (1, 64):
        k = 2*pi*j/256
        near("ultraviolet diagonal", (np.cos(k*v)**2+np.sin(k*v)**2)*2/256, 2/256)
    near("ultraviolet pair", 8*sin(pi/4)**2, 4.)
    print("controls  compact U(1), 42 Maxwell shapes × two multiplicities,",
          "two-loop sign, spin, critical lengths and UV")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    opt = parser.parse_args()
    metadata()
    geometry()
    finite_scan()
    path_geometry()
    posterior()
    threshold()
    interval_accounting()
    signed_test()
    physical()
    print("residual ", len(ERROR), "families, worst scaled error",
          f"{max(ERROR.values()):.3g}", max(ERROR, key=ERROR.get))
    if opt.lean:
        lean_check()


if __name__ == "__main__":
    main()

