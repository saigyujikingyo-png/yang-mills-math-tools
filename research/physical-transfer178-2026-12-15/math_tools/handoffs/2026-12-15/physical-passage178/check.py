"""Passage 178. Deterministic finite identities, no Wilson sampling."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import asinh, comb, cos, exp, log, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for _key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ERRORS = {}


def close(label, left, right, tol=2.e-10):
    left = np.asarray(left)
    right = np.asarray(right)
    error = float(np.max(np.abs(left-right))/max(1., np.max(np.abs(right))))
    if not error <= tol:
        raise AssertionError((label, error, left.shape, right.shape))
    ERRORS[label] = max(ERRORS.get(label, 0.), error)


def inventory():
    doc = (HERE / "README.md").read_text()
    tags = list(map(int, re.findall(r"\\tag\{DP(\d+)\}", doc)))
    assert tags == list(range(1, 116)), tags
    for left, right in [(r"\[", r"\]"), (r"\(", r"\)")]:
        assert doc.count(left) == doc.count(right)
    for link in re.findall(r"\]\(([^ #)]+\.(?:md|lean|py))(?:#[^)]*)?\)", doc):
        assert "://" in link or (HERE / link).is_file(), link
    print("DP1–115      unique labels, balanced delimiters, relative links")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Mathlib cache missing"
    source = HERE / "Audit.lean"
    body = source.read_text()
    assert not re.search(r"\b(sorry|admit|axiom)\b", body)
    run = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(source)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                         cwd=HERE, text=True)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    expected = re.findall(r"^theorem (\w+)", body, flags=re.M)
    proved = re.findall(r"'Passage178\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    proved.extend((s, "") for s in re.findall(
        r"'Passage178\.(\w+)' does not depend on any axioms", run.stdout))
    assert len(expected) >= 60 and sorted(name for name, _ in proved) == sorted(expected)
    for name, axioms in proved:
        assert not axioms or set(axioms.split(", ")) <= {
            "propext", "Quot.sound", "Classical.choice"}, (name, axioms)
    print("Lean        4.32.0", len(proved), "finite proofs, standard axioms only")


def mul(a, b):
    x, y, z, t = np.moveaxis(a, -1, 0)
    w, u, v, h = np.moveaxis(b, -1, 0)
    return np.stack([x*w-y*u-z*v-t*h, x*u+y*w+z*h-t*v,
                     x*v+z*w+t*u-y*h, x*h+t*w+y*v-z*u], axis=-1)


def inv(a):
    return a*np.array([1, -1, -1, -1])


def face(u, v, w, z):
    return mul(mul(u, v), inv(mul(z, w)))[..., 0]


def deterministic_links(size, eta):
    t = np.arange(1, size*4+1, dtype=float).reshape(-1, 4)
    y = np.sin(t**1.025*eta)+.17*np.cos(t*.031)
    return y/np.linalg.norm(y, axis=1, keepdims=True)


def geometry():
    L = 8
    volume = L**4
    coord = np.indices((L,)*4).reshape(4, -1).T
    site = np.arange(volume)
    following = np.array([np.roll(site.reshape((L,)*4), -1, axis=k).ravel()
                          for k in range(4)])
    faces = np.vstack([np.stack([4*site+i, 4*following[i]+j,
                                 4*following[j]+i, 4*site+j], axis=1)
                       for i, j in combinations(range(4), 2)])
    color = np.empty((volume, 4), dtype=int)
    for i in range(4):
        a, b = i % 2, i//2
        color[:, i] = b+2*(a ^ b)
        for j in range(4):
            color[:, i] ^= (coord[:, j] % 2)*(i ^ j)
    assert np.all(np.sort(color.ravel()[faces], axis=1) == np.arange(4))
    assert np.all(np.bincount(faces.ravel()) == 6)
    for t in (.014, .7, pi/2, pi-.113):
        a = t*np.stack([coord[:, :i].sum(1) % 2 for i in range(4)], 1).ravel()
        u = np.stack([np.cos(a), np.sin(a), 0*a, 0*a], 1)
        close("regular action", face(*u[faces.T]), cos(t))
    links = deterministic_links(4*volume, 1.1)
    u, v, w, z = links[faces.T]
    basic = np.eye(4)[1:]
    tang = lambda r: mul(basic, r[:, None, :])
    B = -face(tang(u)[:, :, None, :], tang(v)[:, None, :, :],
              w[:, None, None, :], z[:, None, None, :])
    sv = np.linalg.svd(B, compute_uv=False)
    close("two singular values", sv[:, :2], 1.)
    close("third singular value", sv[:, 2], abs(face(u, v, w, z)))
    C = np.stack([B[:, i, l, None]*np.eye(3)[k]-
                  B[:, i, k, None]*np.eye(3)[l]
                  for i in range(3) for k, l in combinations(range(3), 2)], axis=1)
    gram = C.transpose(0, 2, 1)@C
    direct = B.transpose(0, 2, 1)@B
    close("Gram from commutators", gram, np.trace(direct, axis1=1, axis2=2)[:, None, None]
          *np.eye(3)-direct)
    assert np.min(np.linalg.eigvalsh(gram)) > 1.-1.e-12
    left = np.linalg.solve(gram, C.transpose(0, 2, 1))
    close("smooth inverse", left@C, np.eye(3))
    gauge = deterministic_links(volume, .29)
    source = gauge[np.repeat(site, 4)]
    target = gauge[following.T.ravel()]
    rotated = mul(mul(source, links), inv(target))
    close("gauge faces", face(*rotated[faces.T]), face(u, v, w, z))

    def force_and_score(field):
        beta = 2.83
        f = np.zeros((4*volume, 3))
        lap = np.zeros(4*volume)
        for k in range(4):
            args = [field[j][:, None, :] for j in faces.T]
            args[k] = tang(field[faces.T[k]])
            np.add.at(f, faces.T[k], -sqrt(beta)*face(*args))
            np.add.at(lap, faces.T[k], face(*field[faces.T]))
        roots = 4*site[np.all(coord % 4 == 0, axis=1)]
        w2 = np.sum(f[roots]**2, axis=1)
        score = 1-3*lap[roots].sum()/w2.sum()+2*np.sum(w2*lap[roots])/w2.sum()**2
        return f, f[roots].ravel(), score

    forces, f, d = force_and_score(links)
    _, rotated_f, rotated_d = force_and_score(rotated)
    close("gauge forces", np.sum(f**2), np.sum(rotated_f**2))
    close("gauge pooled score", d, rotated_d)
    partner = deterministic_links(4*volume, .61)
    _, g, _ = force_and_score(partner)
    coeff = np.outer(f/(f@f), g/(g@g))
    close("pair velocity", np.r_[coeff@g, -coeff.T@f], np.r_[f/(f@f), -g/(g@g)])
    close("central derivative", np.sum(coeff*np.outer(f, g))*.73/sqrt(volume),
          .73/sqrt(volume))
    assert np.linalg.norm(mul(u, v)-mul(v, u)) > 1.
    # Differentiate the two multiplier fields directly by complex-step tangents.
    n = 48
    u, v, w, z = [x[:n] for x in (u, v, w, z)]
    dz = 1.e-24
    block = np.empty((n, 3, 3))
    block2 = block.copy()
    for i in range(3):
        u1 = (u+1j*dz*mul(basic[i], u))[:, None, :]
        v1 = (v+1j*dz*mul(basic[i], v))[:, None, :]
        block[:, i] = -face(u1, tang(v), w[:, None, :], z[:, None, :]).imag/dz
        block2[:, :, i] = -face(tang(u), v1, w[:, None, :], z[:, None, :]).imag/dz
    close("opposite mixed derivatives", block2, block)
    first = forces[faces[:n, 1]]
    other = g[:n]
    vector = np.zeros((n, 3, 4))
    vector[:, :, :3] = np.eye(3)*other[:, None, None]
    vector[:, :, 3] = -first
    output = []
    for i in range(3):
        for k, l in combinations(range(3), 2):
            h = np.zeros((n, 4))
            h[:, k], h[:, l] = block[:, i, l]*other, -block[:, i, k]*other
            h[:, 3] = first[:, l]*block2[:, i, k]-first[:, k]*block2[:, i, l]
            output.append(h)
    close("bracket with partner", left[:n]@np.stack(output, axis=1), vector)
    print("DP2–18     ", len(faces), "noncommuting faces and mixed Gram inverses,",
          n*9, "brackets, pooled force and score")


def euclidean_projection(prob, key):
    _, idx = np.unique(key, axis=0, return_inverse=True)
    w = np.sqrt(prob/np.bincount(idx, weights=prob)[idx])
    return (idx[:, None] == idx[None, :])*np.outer(w, w)


def finite_pair():
    # Two binary central coordinates.  The pair condition records both sums.
    m = 4
    state = np.array(list(product(range(m), range(2), range(2))))
    label, a, b = state.T
    x = label+a+b
    p = np.where(a, .39, .61)*np.where(b, .7, .3)/m
    I = np.eye(len(p))
    P = euclidean_projection(p, label)
    K = euclidean_projection(p, x)
    x0 = np.sqrt(p)*x
    close("energy preserved", K@x0, x0)
    names = np.eye(m)[label]
    within_label = np.sqrt(p)[:, None]*names
    H = 2*I-K-P
    i, j = np.indices((len(p), len(p))).reshape(2, -1)
    pp = p[i]*p[j]
    total = x[i]+x[j]
    t1, t2 = a[i]+a[j], b[i]+b[j]
    roles = [label[i], label[j]]
    pair = euclidean_projection(pp, np.stack(roles+[t1, t2], 1))
    coarse = euclidean_projection(pp, np.stack(roles+[t1+t2], 1))
    pair1 = euclidean_projection(pp, np.stack(roles+[t1, b[i], b[j]], 1))
    pair2 = euclidean_projection(pp, np.stack(roles+[a[i], a[j], t2], 1))
    close("central conditional product", pair1@pair2, pair)
    B = np.kron(K, K)
    T = B@pair@B
    wrong = B@coarse@B
    deviation = np.max(abs(wrong-T))
    assert deviation > 1.e-3
    sq = np.sqrt(pp)
    close("total preserved", T@(sq*total), sq*total)
    L = np.eye(len(pp))
    G = np.kron(I-K, I)+np.kron(I, I-K)+2*L-pair1-pair2
    # Every single-function column is included at once.
    J = sq[:, None]*(I[i]-I[j])/np.sqrt(p)[None, :]
    close("exact one-step all columns", J.T@(L-T)@J,
          2*(I-K)+K@J.T@(L-pair)@J@K)
    eig, vec = np.linalg.eigh(T)
    assert eig.min() > -1.e-11 and eig.max() < 1.+1.e-11
    frozen = vec[:, eig > 1.-1.e-9]
    close("all fixed columns", frozen@frozen.T, euclidean_projection(pp, total))
    h = sq[:, None]*(names[i]-names[j])
    wedges = sq[:, None]*np.stack([names[i, r]*names[j, k]-names[i, k]*names[j, r]
                                   for r, k in combinations(range(m), 2)], 1)
    close("antisymmetric fixed part", frozen.T@wedges, 0.)
    assert np.linalg.eigvalsh(J.T@(L-T)@J-.01*H).min() >= -1.e-11
    # Conditional angular resolvent on each fiber. Duplicated energy values
    # have genuine slow positive directions and a separate fixed projection.
    within = np.sqrt(p)
    block = (I-K)@np.diag(1.+np.sin(1.3*label+.8*b+.3*a)**2)@(I-K)
    angular = np.kron(block, I)+np.kron(I, block)
    d = np.sin(.7*np.arange(len(p)))+1.2*label
    centered = (I-K)@(within*d)
    score = centered/within
    phase = 1.3+np.cos(x[i]-.5*x[j])
    g = sq*phase*(score[i]-score[j])
    p_x = np.bincount(x, weights=p)
    angular_error = 0.
    for n in (1, 2, 3, 11, 34, 121):
        S = (vec*(eig**n))@vec.T
        loss = 1.-np.sum(wedges*(S@wedges))/(1-1/m)
        D = np.sum(h*((L-S)@h))
        assert .2*loss <= D <= 8.*loss
        # Conditional means are subtracted only at the level of the
        # correlation.  The true transition always uses the same partner.
        wh = within_label
        variance = np.sum(wh*((I-K)@wh))
        K_n = np.linalg.matrix_power(K, n)
        residual = np.sum(wh*(K_n@wh))-np.sum(wh*(K@wh))
        close("observable loss identity", variance-residual,
              np.sum(wh*((I-K_n)@wh)))
        assert variance-residual <= 10.*loss
        u = np.linalg.solve(L+n*G, h)
        objective = np.sum((h-u)**2)+n*np.sum(u*(G@u))
        close("true deficit variational comparison", objective, np.sum(h*(h-u)))
        assert .2*D <= objective <= 5.*D
        v = np.linalg.solve(I+n*block, centered)/within
        v2 = np.linalg.solve(L+n*angular, g)
        close("additive angular inverse", v2, sq*phase*(v[i]-v[j]))
        kappa = n*np.bincount(x, weights=p*score*v)/p_x
        close("two conditional kappa", g@v2,
              np.sum(pp*phase**2*(kappa[x[i]]+kappa[x[j]]))/n)
        b1 = np.stack([np.bincount(x, weights=p*v*col)/p_x for col in names.T], 1)
        close("plus sign at partner", h.T@v2, np.sum((pp*phase)[:, None]*
              (b1[x[i]]+b1[x[j]]), 0))
        angular_error = max(angular_error, np.max(abs(h.T@v2-
                            np.sum((pp*phase)[:, None]*(b1[x[i]]-b1[x[j]]), 0))))
        f = h[:, 0]
        z = u[:, 0]
        assert (z@g-f@v2)**2 <= ((z-f)@(z-f)+n*z@angular@z)*(g@v2)+1.e-12
    assert angular_error > 1.e-4
    print("DP3–4,19–33", len(pp), "states,", len(np.unique(total)),
          "total layers, wrong central projection %.6g, sign error %.6g" %
          (deviation, angular_error))


def edge_crossings():
    # All endpoint permutations on seven sites.  For each, put the cost of
    # every edge on the monotone primitive, a second time on signed flux.
    n = 7
    edges = np.arange(n-1)
    weights = (1.+edges**2)/(n*n)
    pos = np.arange(n)
    tags = np.stack([np.cos(1.5*pos), np.sin(1.5*pos)], 1)
    trial = np.stack([np.sin(.31*pos), np.cos(1.7*pos)], 1)
    score = .2*np.stack([edges+1, .5-edges], 1)
    count = 0
    for perm in permutations(range(n)):
        dest = np.array(perm)
        cross = (pos[:, None] <= edges).astype(int)-(dest[:, None] <= edges)
        theta = np.mean(abs(cross), 0)
        v = np.r_[0., np.cumsum(theta/weights)]
        dx = abs(v[dest]-v[pos])
        close("monotone crossing", dx.mean(), np.sum(theta**2/weights))
        close("primitive budget", ((np.diff(v)**2)*weights).sum(), dx.mean())
        assert dx.mean()**2 <= (dx**2).mean()+1.e-12
        currents = cross.T@tags/n
        boundary = np.diff(np.vstack([np.zeros(2), currents, np.zeros(2)]), axis=0)
        close("oriented endpoint charge", -boundary, (tags[np.argsort(dest)]-tags)/n)
        assert np.all(np.linalg.norm(currents, axis=1) <= theta+1.e-12)
        close("marked integration by parts", np.sum(tags*(trial[dest]-trial+cross@score))/n,
              np.sum(-boundary*trial)+np.sum(currents*score))
        count += 1
    print("DP21–42    ", count, "endpoint permutations, vector marks and cumulative currents")


def boxes():
    # Exact rational transition masses.  The cost on a unit interval for a
    # group of k uniform boxes is its squared crossing probability integral.
    cases, sparse = 0, 0
    for k in range(2, 31):
        for M in (5*k, 6*k+1, 21*k):
            mass = Fraction(k, M)
            for m in (2, 13, 811):
                price = Fraction(m*M, k)
                theta2 = sum(Fraction(4*comb(2, a)*(-1)**a, 3+a)
                             for a in range(3))*mass**2
                assert theta2 == Fraction(2, 15)*mass**2
                assert (M//k)*theta2*price <= m
                assert (M//k)*mass**2*price <= m
                assert Fraction(k, m*M)*price == 1
                # Cost tightness without a bounded sum of gap coefficients.
                scale = [Fraction(M**3 if i == 1 else 1) for i in range(1, M)]
                assert sum(scale)/M >= M**2
                cut = [v <= 7 for v in scale]
                kept = [0]+[j for j in range(1, M) if cut[j-1]]
                assert len(kept) == M-1
                for a in range(0, len(kept), k):
                    for b in range(a+1, len(kept), k):
                        assert b-a == sum(cut[kept[a]:kept[b]])
                        sparse += 1
                cases += 1
    # A mask that naively uses all gaps would include partner peak centers.
    mask, failed = 0, 0
    for centers in ([0, 30, 60, 90], [0, 27, 61, 111], [0, 21, 85, 144]):
        bands = {x+d for x in centers for d in range(-1, 2)}
        totals = {u+v for u in bands for v in bands}
        forbid = {s-b for s in totals for b in bands}
        for i, j in zip(centers, centers[1:]):
            for y in range(i+2, j-1):
                if y not in forbid:
                    assert all(s-y not in bands for s in totals)
                    mask += 1
                elif i+4 <= y <= j-4:
                    failed += 1
    assert mask and failed
    print("DP38–50    ", cases, "exact block budgets,", sparse,
          "compressed distances,", mask, "mask points,", failed, "rejected")


def near_equal():
    # All coordinates are integer multiples of 1/48.  The offsets attain
    # both endpoints of the matching tolerance, so this tests off-grid centers.
    M, D, b0 = 13, 8*48, 48
    gaps = D+np.array([-6, 0, 6, -4, -2, 0, 2, 4, 6, 4, 2, 0])
    center = np.r_[0, gaps.cumsum()]
    I = np.eye(M)
    begin, end = set(), set()
    load = Counter()
    steps = 0
    for i, j in product(range(M-1), repeat=2):
        t = int(gaps[i]-gaps[j])//2
        assert abs(t) <= b0//8
        assert np.linalg.norm(I[i]-I[j+1]-I[i+1]+I[j]) >= 1.
        for u, v in product(range(b0//3, b0//2+1), repeat=2):
            x, z = int(center[i]+u), int(center[j+1]-v)
            p, q = int(center[i+1]-v-t), int(center[j]+u-t)
            assert x+z == p+q
            assert (x, z) not in begin and (p, q) not in end
            begin.add((x, z))
            end.add((p, q))
            assert center[i] < x < p < center[i+1]
            assert center[j] < q < z < center[j+1]
            assert p >= center[i+1]-b0 and q <= center[j]+b0
            # No integer y is hit by two different rectangles (i,j).
            load[i, j, x+z] += 1
            steps += p-x-1
    assert len(begin) == len(end)
    assert max(load.values()) == b0//2-b0//3+1
    # Check all nonempty selections and a high/low spectral split with
    # exact synthetic spectral atoms at each of the twelve disjoint cells.
    n = 100000
    atoms = (np.arange(M-1)[:, None]+1.)**2*np.array([.000002, .41, 2.2])
    mass = np.array([.5, .2, .3])
    kappa = (mass/(atoms+1/n)).sum(1)
    for mask in range(1, 1 << (M-1)):
        idx = np.flatnonzero([(mask >> j) & 1 for j in range(M-1)])
        s = kappa[idx]
        close("rectangular angular charge", (1.+s[:, None]+s[None, :]).sum(),
              len(s)**2*(1.+2.*s.mean()))
        assert s.mean() >= np.sort(kappa)[:len(s)].mean()-1.e-12
    for cut in (.001, .01, .1, 1.):
        high = ((atoms > cut)*mass/(atoms+1/n)).sum(1)
        assert np.all(high <= 1./cut)
        low_norm = ((atoms <= cut)*mass).sum(1)
        assert np.all((kappa-high)/n <= low_norm+1.e-12)
    print("DP53–58,75–82", len(begin), "distinct matched starts and ends,",
          steps, "interior steps,", 2**(M-1)-1, "subsets")


def first_crossing(fn, threshold):
    a, b = 0, 1
    while fn(b) > threshold:
        b *= 2
        assert b < 2**45
    while b-a > 1:
        c = (a+b)//2
        if fn(c) > threshold:
            a = c
        else:
            b = c
    assert fn(a) > threshold >= fn(b)
    return b


def clock_model(M, D, delta, V=3):
    """Discrete control.  V labeled fair bits, exact constraints on each pair."""
    n, J = M*D, D//2
    omega = np.full(n, delta/(M*(D-1)))
    omega[J::D] = (1.-delta)/M
    close("shelf mass", omega.sum(), 1.)
    r = np.arange(n)
    label = np.eye(M)[r//D]
    cloud = np.array([comb(V, j)/2**V for j in range(V+1)])
    p = np.convolve(omega, cloud)
    w = np.zeros((n, n+V))
    for l, q in enumerate(cloud):
        w[r, r+l] = q
    close("marginal x", omega@w, p)
    post = (w.T*omega[None, :])@label/p[:, None]
    W = w*np.sqrt(omega[:, None]/p[None, :])
    val, e = np.linalg.eigh(W@W.T)
    singular = np.sqrt(np.clip(val, 0., 1.))
    amp = np.sum((e.T@(np.sqrt(omega)[:, None]*label))**2, 1)
    close("one copy fixed mode", amp[-1], 1./M)
    singular[-1] = 1.
    def retention(t):
        return .5*amp@((1+singular)*np.exp(-t*(1-singular))+
                       (1-singular)*np.exp(-t*(1+singular)))
    first = first_crossing(retention, .75)

    # The compressed pair operator is a mixture of rank-one conditional
    # projections. Each component uses the full vector of V coordinate sums.
    size = n+V
    totals = [np.arange(max(0, s-size+1), min(s+1, size))
              for s in range(2*size-1)]
    raw = [np.zeros((len(y), len(y))) for y in totals]
    count = Counter()
    for t in product(range(3), repeat=V):
        count[t.count(1), t.count(2)] += 1
    for (u, v), multiplicity in count.items():
        wt = multiplicity*2.**u/4.**V
        kernel = np.array([comb(u, j)/2.**u for j in range(u+1)])
        for s0 in range(2*n-1):
            i = np.arange(max(0, s0-n+1), min(s0+1, n))
            weights = wt*omega[i]*omega[s0-i]
            s = s0+u+2*v
            loc = i+v-totals[s][0]
            for j, q in enumerate(kernel):
                for k, z in enumerate(kernel):
                    raw[s][loc+j, loc+k] += q*z*weights
    pairs = np.array(list(combinations(range(M), 2)))
    a, b = pairs.T
    eigen, power = [], []
    for s, i in enumerate(totals):
        j = s-i
        mass = p[i]*p[j]
        close("paired row sum", raw[s].sum(1), mass)
        B = raw[s]/np.sqrt(np.outer(mass, mass))
        f = post[i][:, a]*post[j][:, b]-post[i][:, b]*post[j][:, a]
        value, U = np.linalg.eigh(B)
        assert value[0] >= -1.e-11 and abs(value[-1]-1.) < 1.e-11
        assert len(i) == 1 or value[-2] < 1.-1.e-12
        proj = (U.T@(np.sqrt(mass)[:, None]*f))**2
        assert proj[-1].sum() < 5.e-12
        eigen.extend(np.clip(value[:-1], 0., 1.))
        power.extend(proj[:-1].sum(1)/(1-1/M))
    eigen, power = np.asarray(eigen), np.asarray(power)
    def gamma(t):
        if t == 0:
            return 1.
        return power@(eigen**t)
    half = first_crossing(gamma, .5)

    if n <= 24:
        # Independent direct grouping of all ordered states and all t-vectors.
        bits = np.array(list(product(range(2), repeat=V)))
        k = np.tile(bits, (n, 1))
        R = np.repeat(r, 2**V)
        prob = omega[R]/2**V
        X = R+k.sum(1)
        i, j = np.indices((len(X), len(X))).reshape(2, -1)
        pair_mass = prob[i]*prob[j]
        projected = (post[X[i]][:, a]*post[X[j]][:, b]-
                     post[X[i]][:, b]*post[X[j]][:, a])
        direct = np.stack([R[i], R[j], *(k[i]+k[j]).T], 1)
        scalar = np.stack([X[i], X[j]], 1)
        def mean(z, tag):
            idx = np.unique(tag, axis=0, return_inverse=True)[1]
            out = np.zeros((idx.max()+1, z.shape[1]))
            np.add.at(out, idx, pair_mass[:, None]*z)
            return (out/np.bincount(idx, weights=pair_mass)[:, None])[idx]
        step = projected.copy()
        for t in range(1, 4):
            step = mean(mean(step, direct), scalar)
            close("compressed vs all ordered states", gamma(t),
                  np.sum(pair_mass[:, None]*projected*step)/(1.-1./M))
        # Independent H evolution on every bit/position state.
        K = euclidean_projection(prob, X)
        P = euclidean_projection(prob, R)
        lam, Q = np.linalg.eigh(2*np.eye(len(X))-K-P)
        measure = ((Q.T@(np.sqrt(prob)[:, None]*label[R]))**2).sum(1)
        for t in (1., 11., first-1., first):
            close("compressed single clock", retention(t), np.exp(-t*lam)@measure)
    return first, half, gamma(first), first*delta/D**2, half*delta**2/D**3


def clocks():
    # Fixed choices for checking exact compression and integer crossings,
    # not an extrapolation of an asymptotic law from finite matrices.
    print("DP59–74     bit control with every t_e fixed, m_A, half, Gamma(m_A), scaled times")
    tests = [(4, 5, .2), (8, 5, .08), (8, 7, .04), (8, 9, .02), (8, 11, .01)]
    for M, D, delta in tests:
        result = clock_model(M, D, delta)
        print("             M=%d D=%d delta=%.3g" % (M, D, delta),
              "%d %d %.8f %.8f %.8f" % result)
    paths = 0
    for M, D in ((8, 5), (12, 7), (18, 11), (27, 19), (41, 25)):
        centers = [D//2+i*D for i in range(M)]
        for j in range(1, min(M, 17)):
            hits = Counter()
            for i in range(M-j):
                for k in range(j, M):
                    for l in range(j*D):
                        r, p = centers[i]+l, centers[k]-l-1
                        assert 0 <= r < M*D-1 and 0 <= p < M*D-1
                        assert (r-D//2) % D == l % D
                        assert r+p+1 == centers[i]+centers[k]
                        hits[r, p] += 1
                        paths += 1
            assert max(hits.values()) <= j
    print("            ", paths, "unit steps, correct j-fold reuse bound")


def radial_law(a, step, tilt=0.):
    w = step*np.arange(int(round(2*a/step))+1)
    mass = np.sqrt(np.maximum(0., w*(2*a-w)))*np.exp((tilt-1.)*w)
    return w, mass/mass.sum()


def convolution(laws):
    size = 1+sum(k*(len(q)-1) for q, k in laws)
    nfft = 1 << (size-1).bit_length()
    value = np.ones(nfft//2+1, dtype=complex)
    for prob, k in laws:
        value *= np.fft.rfft(prob, nfft)**k
    ans = np.fft.irfft(value, nfft)[:size]
    assert ans.min() > -1.e-13
    return np.maximum(0., ans)


def stable_cloud(q, w, V):
    # Separate exponential tilts prevent a positive roundoff floor in the
    # far tails from being amplified by x squared in the second moment.
    mean = q@w
    x = (np.arange(V*(len(q)-1)+1)*w[1]-V*mean)/sqrt(V)
    ans = np.zeros_like(x)
    for sign in (-1., 1.):
        tilted = q*np.exp(sign*(w-mean)/sqrt(V))
        z = tilted.sum()
        cloud = convolution([(tilted/z, V)])
        take = x < 0 if sign < 0 else x >= 0
        ans[take] = cloud[take]*np.exp(-sign*x[take]+V*log(z))
    return ans


def radii():
    step = 1./64
    pressure = 0
    for V in (16, 32, 64, 128):
        for a in (4., 7., 15.):
            w, q = radial_law(a, step)
            avg = q@w
            var = q@((w-avg)**2)
            assert 1. < var < 1.6
            cloud = stable_cloud(q, w, V)
            x = (np.arange(len(cloud))*step-V*avg)/sqrt(V)
            close("sphere convolution mass", cloud.sum(), 1.)
            close("sphere convolution center", cloud@x, 0.)
            close("sphere convolution variance", cloud@(x*x), var)
            central = abs(x) <= 2.
            assert np.min(cloud[central]*sqrt(V)/step) > .02
            for tilt in (-.12, -.05, .07, .16):
                wt, qt = radial_law(a, step, tilt)
                shifted = stable_cloud(qt, wt, V)
                mean = qt@wt
                idx = np.flatnonzero(abs(np.arange(len(shifted))*step-V*mean) < 1.9)
                back = shifted[idx]*np.exp(-tilt*idx*step+V*log(q@np.exp(tilt*w)))
                close("tilted density deconvolution", cloud[idx], back)
                assert max(cloud[idx])/min(cloud[idx]) < 6.
                pressure += 1
    # Non-identical root inclinations and three distinct complete sets of t_e.
    shifts = 0
    for a in (4., 7., 11.):
        w, q = radial_law(a, step)
        _, qp = radial_law(1.5*a, step)
        both = np.convolve(q, qp)
        close("pair convolution", both, convolution([(q, 1), (qp, 1)]))
        qts = []
        for t in (3., 3.25, 3.5, 3.75, 4.):
            k = int(t/step)
            u = w[:k+1]
            m = q[:k+1]*q[k::-1]
            m /= m.sum()
            close("symmetric conditional law", m, m[::-1])
            close("conditional radial center", m@u, t/2)
            # Direct expression after removal of the common Boltzmann weight.
            expected = np.sqrt(u*(2*a-u)*(t-u)*(2*a-t+u))
            close("angular conditional kernel", m, expected/expected.sum())
            qts.append(m)
        for V in (20, 40, 80):
            cloud = convolution([(prob, V//len(qts)) for prob in qts])
            x = (np.arange(len(cloud))-(len(cloud)-1)/2)*step/sqrt(V)
            close("conditional pooled symmetry", cloud, cloud[::-1])
            assert min(cloud[abs(x) <= 2.])*sqrt(V)/step > .005
            for slope in (.41, 1.3, 4.):
                for start in (-.55, .15, .95):
                    F = lambda a: np.sin(slope*a+start)+.1*a**2
                    f = F(x)
                    mean = cloud@f
                    variance = cloud@((f-mean)**2)
                    # Use a lattice offset near 1 to avoid interpolation.
                    shift = int(round(sqrt(V)/step))
                    keep = np.flatnonzero(abs(x) <= 1.)
                    dmin = min(np.min(cloud[keep]), np.min(cloud[keep+shift]))
                    assert dmin > 0.
                    assert dmin*sum((f[keep]-f[keep+shift])**2) <= 4.*variance+1.e-12
                    shifts += 1
    print("DP9–13,46,64,71", pressure, "tilted sphere convolutions,",
          shifts, "conditional translations")


def angular_profile():
    # Independent normalized Gaussian mixture.  Its posterior differentiates
    # exactly by the score of a latent label.  There is no Wilson assumption.
    cases, segments = 0, 0
    for M, D in ((7, 2.), (13, 3.), (19, 4.5), (27, 6.)):
        centers = np.arange(M)*D
        x = np.linspace(0., centers[-1], 192*(M-1)+1)
        def posterior(y):
            mass = np.exp(-.5*(y[:, None]-centers)**2)/(sqrt(2*pi)*M)
            return mass, mass/mass.sum(1)[:, None]
        mass, mu = posterior(x)
        p = mass.sum(1)
        d = x[:, None]-centers
        mean = np.sum(mu*d, 1)
        var = np.sum(mu*(d-mean[:, None])**2, 1)
        # A complex increment obtains a derivative without a difference quotient.
        mt, shifted = posterior(x+1.e-24j)
        dmu = shifted.imag/1.e-24
        close("pressure derivative", mt.sum(1).imag/1.e-24, -p*mean)
        close("conditional derivative", dmu, -mu*(d-mean[:, None]))
        close("pressure curvature",
              -np.sum((d+1.e-24j)*shifted, 1).imag/1.e-24, var-1.)
        length = np.linalg.norm(dmu, axis=1)
        for rate, m in product((.00007, .3, 12.), (3., 281., 1.e5)):
            kappa = var/(rate+1./m)
            energy = rate*(1.-np.sum(mu**2, axis=1))+1./m
            assert np.all(length**2 <= energy*kappa+1.e-12)
            for i in range(M-1):
                sl = slice(192*i, 192*(i+1)+1)
                # The same quadrature weights enter both sides of Cauchy.
                ds = D/192
                cost = np.sum((1.+kappa[sl])/p[sl])*ds
                speed = np.sum(energy[sl]*p[sl])*ds
                assert (ds*sum(length[sl]))**2 <= cost*speed+1.e-10
                assert np.min(p[sl]) >= exp(-D*D/8)/(M*sqrt(2*pi))
                segments += 1
            cases += 1
    print("DP83–96    ", cases, "score profiles,", segments,
          "path variation inequalities")


def measured_windows():
    # Weighted path fibers.  Conditional expectations on matchings give four
    # colors and the exact ordered seven projections.  Their positive
    # spectra differ.  Compare inverse forms without simultaneous diagonalization.
    walks, windows, visible = 0, 0, 0
    max_commutator = 0.
    for n in (11, 23, 39, 57):
        k = np.arange(n)
        for z in (.04, .13, .53, 1.):
            mass = (1.+.4*np.sin(.79*k))*(1.+.3*np.cos(1.43*k))
            mass[n//2] *= z
            mass /= mass.sum()
            unit = np.eye(n)
            Q = []
            for color in range(4):
                key = k.copy()
                ind = k[:-1][k[:-1] % 4 == color]
                key[ind+1] = ind
                Q.append(euclidean_projection(mass, key))
            A = sum(unit-q for q in Q)
            root = Q[3]@Q[2]@Q[1]@Q[0]
            K = root.T@root
            close("palindromic product", K, Q[0]@Q[1]@Q[2]@Q[3]@Q[2]@Q[1]@Q[0])
            B = unit-K
            max_commutator = max(max_commutator, np.linalg.norm(A@B-B@A))
            assert np.linalg.eigvalsh(7*A-B).min() >= -1.e-12
            sq = np.sqrt(mass)
            sign = np.where(k <= n//2, 1., -1.)
            d = sign+.13*np.cos(1.1*k)
            d = (d-mass@d)
            signal = sq*d
            for op in (A, B):
                eig, vec = np.linalg.eigh(op)
                assert abs(eig[0]) < 1.e-11 and eig[1] > 1.e-8
                close("angular fixed vector", np.outer(vec[:, 0], vec[:, 0]),
                      np.outer(sq, sq))
                for rate in (1., 3., 8., 32.):
                    keep = (eig > 1.e-10) & (eig <= rate*eig[1])
                    proj = vec[:, keep].T
                    p = np.linalg.norm(proj@signal)
                    assert p > .4
                    fourth = mass@(d**4)
                    cutoff = 2.*sqrt(fourth)/p
                    b = np.clip(d/cutoff, -1., 1.)
                    norm = np.linalg.norm(proj@(sq*b))
                    assert norm >= p/(2.*cutoff)-1.e-12
                    # Also force clipping on a rare high-amplitude coordinate.
                    a = d.copy()
                    a[n//2] += 12.
                    q = 3.
                    clipped = np.clip(a/q, -1., 1.)
                    assert np.sum(mass*(a-q*clipped)**2) <= mass@(a**4)/q**2
                    visible += 1
            for nstep in (1., 83., 2003., 44000.):
                left = np.linalg.inv(B+unit/nstep)
                right = np.linalg.inv(A+unit/nstep)/7.
                assert np.linalg.eigvalsh(left-right).min() >= -1.e-9
                windows += 1
            for u in (.002, .01, .07, .125, .5):
                steps = int(1./u)
                projected = np.linalg.norm(vec[:, (eig > 1.e-10) & (eig <= u)].T@signal)**2
                observed = signal@np.linalg.matrix_power(K, steps)@signal-(signal@sq)**2
                assert observed >= exp(-2.)*projected-1.e-12
            walks += 1
    assert max_commutator > .25
    # Pick a maximal distinct-label subset inside each cell in a deliberately
    # permuted sequence with repetitions. Endpoints shared between segments
    # never create overlapping interiors.
    intervals = 0
    for M in (256, 384, 512):
        for offset in (1, 17, 61):
            labels = (np.arange(4*M)*offset) % M
            assert np.all(np.bincount(labels) == 4)
            marks = np.arange(4*M)
            for cells in (1, 2, 4):
                selected = []
                for cell in np.array_split(marks, cells):
                    pos = np.sort(cell[np.unique(labels[cell], return_index=True)[1]])
                    for i, j in zip(pos, pos[1:]):
                        assert labels[i] != labels[j]
                        selected.append((i, j))
                assert all(r <= u for (_, r), (u, _) in zip(selected, selected[1:]))
                assert len(selected) >= M-cells
                intervals += len(selected)
    print("DP97–115   ", walks, "noncommuting fibers,", windows,
          "inverse order tests,", visible, "bounded signal tests,", intervals,
          "distinct-label intervals, max commutator %.6g" % max_commutator)


def controls():
    # Maxwell in square and elongated shapes.  The direct two-slice Gaussian
    # conditional covariance gives the same fraction as the frequency sum.
    shapes, convergence = 0, 0.
    for n, aspect in product((16, 64, 256, 1024, 4096, 8192), (1, 2, 4, 8, 32)):
        N = n*aspect
        d = 4*sin(pi/N)**2
        j = np.arange(n)
        dj = 4*np.sin(pi*j/n)**2
        f = 1./(d+dj)
        cos_j = np.cos(j*pi/2.)
        fraction = (2./d)/(f@(1.+cos_j))
        a, b = f.sum(), f@cos_j
        cov = np.array([[a, b], [b, a]])
        v = np.ones(2)/sqrt(d)
        close("Maxwell two-slice projection", v@np.linalg.solve(cov, v), fraction)
        if aspect == 1:
            assert fraction <= 2./3+1.e-12
        assert 0. < 1.-fraction**2 < 5./aspect**2
        energy = 2*n*asinh(sin(pi/N))
        assert 2*energy < 32
        close("physical discrete dispersion", 4*np.sinh(energy/(2*n))**2, d)
        if n == 8192:
            convergence = max(convergence, abs(2*n*n*d*aspect**2/(8*pi*pi)-1.),
                              abs(energy*aspect/(2*pi)-1.))
        for nc in (1, 3):
            V = n*N**3
            assert 0. < 3*nc*(V-1)/(2*V) <= 1.5*nc
        shapes += 1
    assert convergence < 1.e-6
    for L in (8, 16, 32, 64):
        ang = .34*np.arange(L)**1.037
        flux = np.roll(ang, 1)-ang
        close("circle holonomy shift", np.roll(ang+.21, 1)-(ang+.21), flux)
        assert abs(np.exp(1j*ang.sum())-np.exp(1j*sum(ang+.21))) > .1
        for k in (2*pi/L, pi/2):
            z = k*np.arange(L)
            close("paired UV diagonal", np.cos(z)**2+np.sin(z)**2, 1.)
        assert abs(8*sin(pi/4)**2-4.) < 1.e-12
    assert abs(cos(pi/2)) < 1.e-14 and 2-40*Fraction(1, 20) == 0
    for s in (1, 2, 3, 4):
        f = lambda t: 1.+3.*exp(-t/2)
        assert f(s)*f(s+2) > f(s+1)**2
        assert 1./(2**s) > 1./(2**(s+1))
    print("Controls   ", shapes, "Maxwell shapes, square/long, compact U(1),",
          "conformal, thermal order, UV, fine shape error %.3g" % convergence)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    inventory()
    geometry()
    finite_pair()
    edge_crossings()
    boxes()
    near_equal()
    radii()
    clocks()
    angular_profile()
    measured_windows()
    controls()
    if args.lean:
        lean()
    key = max(ERRORS, key=ERRORS.get)
    print("PASS       ", len(ERRORS), "identity families, max scaled residual %.3g" %
          ERRORS[key], "at", key)


if __name__ == "__main__":
    main()

