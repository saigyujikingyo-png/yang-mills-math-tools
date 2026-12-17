"""Deterministic finite audits of XS. This file never writes or samples Wilson data."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import itertools as it
import math
import os
from pathlib import Path
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def docs():
    source = (HERE / "README.md").read_text()
    tags = [int(x) for x in re.findall(r"\\tag\{XS(\d+)\}", source)]
    assert tags == list(range(1, 93)), tags
    assert source.count(r"\[") == source.count(r"\]")
    assert source.count(r"\(") == source.count(r"\)")
    assert source.count("{") == source.count("}")
    assert source.count(r"\begin{") == source.count(r"\end{")
    for block in re.findall(r"\\\[(.*?)\\\]", source, re.S):
        assert block.count("{") == block.count("}"), block
    references = set(re.findall(r"\]\(([^)]+)\)", source))
    for link in references:
        assert (HERE / link).is_file(), link
    print(f"README      XS1–92 in order, {len(references)} local links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("The local Mathlib cache is needed for --lean")
    source = HERE / "Audit.lean"
    code = source.read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe|native_decide)\b", code)
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    claimed = set(re.findall(r"^theorem (\w+)", code, re.M))
    used = dict(re.findall(r"'Sections179\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout))
    for name in re.findall(r"'Sections179\.(\w+)' does not depend on any axioms", result.stdout):
        used[name] = ""
    assert set(used) == claimed and len(claimed) == 76, (claimed - set(used), len(claimed))
    standard = {"propext", "Classical.choice", "Quot.sound"}
    assert all(not names or set(names.split(", ")) <= standard for names in used.values())
    print(f"Lean 4.32   {len(used)} theorems, warnings fatal, standard axioms only OK")


def near(x, y, tol=4e-11):
    assert np.allclose(x, y, atol=tol, rtol=tol), (x, y)


def cond(joint):
    return joint / joint.sum(1)[:, None]


def tv(p, q):
    return np.abs(p-q).sum() / 2


def poly(A, r):
    ident = np.eye(len(A))
    return ident-np.linalg.matrix_power(ident-A, r)


def positive(A):
    return np.maximum(A, 0).sum()


def calibrated(joint, net, size, r):
    """Uses only the two visible tables in XS15, even for inconsistent margins."""
    nu = joint.sum(1)
    S, backwards = cond(joint), cond(joint.T)
    K = cond(net) @ cond(net.T)
    L = S @ poly(K, r) @ backwards
    correction = (size*np.outer(nu, nu)-joint)/2
    return positive(nu[:, None]*L-correction), L, K


def channels(m):
    yield np.eye(m)
    yield np.ones((m, 1))
    for width in (2, 3, m+1):
        a, b = np.indices((m, width))
        for d in (1, 2, 4):
            weights = 1 + (a*a + 2*b + (d*a+b)*b + d) % (3+d)
            yield cond(weights)
    # A channel with a silent symbol, plus exact guesses.
    for t in (0.1, 0.76):
        yield np.column_stack((t*np.eye(m), np.full(m, 1-t)))


def psd_root(Q):
    eig, base = np.linalg.eigh(Q)
    assert eig.min() > -1e-12 and eig.max() < 1+1e-12
    return (base*np.sqrt(np.maximum(0, eig))) @ base.T


def spectral():
    tests, direct, continuity = 0, 0, 0
    max_comm = 0
    negative_signed = 0
    for m in (2, 3, 4, 7):
        for U, V in it.product(channels(m), repeat=2):
            # U,V are row laws conditional on the hidden uniform label.
            # The scoring procedure does not see these two latent matrices.
            nu = U.mean(0)
            J, H = U.T@U/m, U.T@V/m
            P, Q = V @ cond(V.T), U @ cond(U.T)
            max_comm = max(max_comm, float(np.linalg.norm(P@Q-Q@P)))
            D = psd_root(Q)
            for r in (1, 2, 3, 7):
                value, L, K = calibrated(J, H, m, r)
                R = D @ poly(D@P@D, r) @ D
                eig = np.linalg.eigvalsh(R)
                assert eig.min() > -1e-11 and eig.max() < 1+1e-11
                assert np.linalg.eigvalsh(Q-R).min() > -1e-11
                near(nu[:, None]*L, U.T@R@U/m)
                signed = sum((-1)**(i+1)*math.comb(r, i)*np.linalg.matrix_power(K, i)
                             for i in range(1, r+1))
                near(L, cond(J)@signed@cond(J.T))
                negative_signed += int(np.min(signed) < -1e-10)
                target = np.trace(poly(P, r))/m
                assert value <= np.trace(R)/m+1e-10 <= target+2e-10
                if U.shape == (m, m) and np.array_equal(U, np.eye(m)):
                    near(value, target)
                    penalty = m*np.outer(nu, nu)-J
                    for lam in (0.125, 0.34, 0.5, 0.91):
                        obs = positive(nu[:, None]*K - lam*penalty)
                        off = P.copy()
                        np.fill_diagonal(off, 0.)
                        near(obs, (np.trace(P)+positive(off-lam))/m)
                        direct += 1
                if tests % 5 == 0:
                    # Inconsistent but normalized, strictly positive perturbed tables.
                    def change(x, shift):
                        d = np.arange(1, x.size+1, dtype=float).reshape(x.shape)
                        d = np.roll(d, shift)
                        return (1-2e-6)*x+2e-6*d/d.sum()

                    JJ, HH = change(J, 2), change(H, 3)
                    delta = max(tv(J, JJ), tv(H, HH))
                    v2, _, _ = calibrated(JJ, HH, m, r)
                    assert abs(v2-value) <= ((2*r+5)*2**r+m+1)*delta+1e-12
                    continuity += 1
                tests += 1
    assert max_comm > 1e-4
    # Without calibration the contrast of the latent expression can exceed 1.
    Q = np.array([[5, 3], [3, 5]])/8
    near(np.linalg.eigvalsh(2*np.eye(2)-Q), [1., 1.75])
    print(f"Spectral    {tests} two-table scores, {direct} penalty curves, "
          f"{continuity} perturbations, commutator {max_comm:.5g}, "
          f"{negative_signed} signed kernels with negative entries OK")


def exact_cases():
    a = F(1, 10)
    assert 1-(1-a)**13 < F(3, 4) < 1-(1-a)**14
    for m in (12, 41):
        p = float(a)*np.eye(m)+float(1-a)*np.ones((m, m))/m
        for r in (1, 2, 13, 14):
            v = F(1, m) + (1-F(1, m))*(1-(1-a)**r)
            near(np.trace(poly(p, r))/m, float(v))
    counts = 0
    # Randomized mixtures are unnecessary. Enumerate all nonempty 3x2
    # integer tables and check the posterior bound with rational arithmetic.
    for row in it.product(range(4), repeat=6):
        n = sum(row)
        z = [sum(row[i::2]) for i in range(2)]
        if 0 in z:
            continue
        p = [F(sum(row[2*i:2*i+2]), n) for i in range(3)]
        for i, j in it.combinations(range(3), 2):
            w = sum(F(row[2*i+b]*row[2*j+b], z[b]*n) for b in range(2))
            assert w*w <= (p[i]-w)*(p[j]-w)
            assert w*(p[i]+p[j]) <= p[i]*p[j]
            counts += 1
    for m in (3, 19, 400):
        p = F(1, m*m)
        assert m*2*p*(1-p)*(1-p)**(2*m) <= F(2, m)
    print(f"Rational    {counts} posterior pairs, erasure and doubleton thresholds, rare columns OK")


def center():
    """Uniform simultaneous shifts, not independent re-randomization of signs."""
    def closure(gens):
        out = {0}
        for g in gens:
            out.update([x ^ g for x in out])
        return tuple(sorted(out))

    groups = sorted({closure(x) for n in range(4)
                     for x in it.combinations(range(1, 8), n)})
    assert len(groups) == 16
    cases = 0
    reconstructed = 0
    for H in groups:
        def label(x):
            return min(x ^ h for h in H)

        labels = sorted({label(x) for x in range(8)})
        # The sign can be highly predictive conditional on an individual
        # label. Equivariance alone gives the common uniform anchor.
        actual = defaultdict(int)
        observed = defaultdict(int)
        wrong = 0
        for b, s, t in it.product(labels, range(8), range(8)):
            y0, y1 = label(b ^ s), label(b ^ t)
            w = (2+y0)*(2+y1)
            D = s ^ t
            e = (y0 % 2, label(s ^ b ^ 3))
            actual[e, y0, y1, D, s, t] += w
            observed[e, y0, y1, D] += w
            assert label(y0 ^ s) == label(y1 ^ t) == b
            assert label(y1 ^ D) == y0
            wrong += int(y0 != y1)
            cases += 1
        built = {}
        for (e, x, y, d), weight in observed.items():
            for anchor in range(8):
                built[e, x, y, d, anchor, anchor ^ d] = F(weight, 8)
        assert actual == built
        assert bool(wrong) == (len(labels) > 1)
        # Score the joint tables built only with the synthetic anchor.
        # On each quotient the full label is exactly readable. The known
        # hidden posterior trace is computed independently from the raw table.
        ends = sorted(it.product(labels, range(8)))
        report = sorted({(e, s) for e, x, y, d, s, t in actual})
        ic = {x:i for i, x in enumerate(ends)}
        inn = {x:i for i, x in enumerate(report)}
        ib = {x:i for i, x in enumerate(labels)}
        J = np.zeros((len(ends), len(ends)))
        A = np.zeros((len(ends), len(report)))
        mass = sum(actual.values())
        for (e, x, y, d, s, t), weight in built.items():
            J[ic[x, s], ic[y, t]] += float(weight/mass)
            A[ic[y, t], inn[e, s]] += float(weight/mass)
        exact = np.zeros((len(labels), len(report)))
        for (e, x, y, d, s, t), weight in actual.items():
            exact[ib[label(x ^ s)], inn[e, s]] += weight/mass
        near(exact.sum(1), np.full(len(labels), 1/len(labels)))
        P = cond(exact) @ cond(exact.T)
        for degree in (1, 2, 4):
            score, _, _ = calibrated(J, A, len(labels), degree)
            near(score, np.trace(poly(P, degree))/len(labels))
            reconstructed += 1
    print(f"Center      {len(groups)} subgroups, {cases} sign triples, "
          f"{reconstructed} end-to-end anchor scores OK")


def profiles():
    cases = 0
    for m, eps in it.product((2, 3, 7, 13), (0., 1e-5, 0.02, 0.18)):
        noise = np.roll(np.eye(m), 1, axis=1)
        U = (1-eps)*np.eye(m)+eps*noise
        # Conditional outcome law given one end, with a common support.
        J = U.T@U/m
        r = cond(J)
        root = np.sqrt(r)
        k = (root @ root.T)**2
        tensor = np.stack([np.outer(x, x).ravel() for x in root])
        near(k, tensor @ tensor.T)
        # Couple by every deterministic locked pair of labels, including
        # adversarially correlated observation errors at the two ends.
        for i, j, u, v in it.product(range(m), repeat=4):
            left = tv(r[u], U[i])
            right = tv(r[v], U[j])
            gap = abs(float(i == j)-k[u, v])
            bound = 2*(left+right) if i == j else 2*(2-r[u, i]-r[v, j])
            assert gap <= bound+1.e-12
            cases += 1
        near((J*k).sum(), (J*(tensor@tensor.T)).sum())
    print(f"Profiles    {cases} affinity comparisons under arbitrary endpoint pairings OK")



def column_world(seed):
    """A finite exact graphical factorization with dependent neighboring sides.

    Marginalize the other columns by ordinary summation. No randomness is used.
    """
    m = 3
    a = np.array(list(it.product((0, 1), repeat=1+3*m)), dtype=int)
    e, wall = a[:, 0], a[:, 1:4]
    x, y = a[:, 4:7].T, a[:, 7:].T
    w = e*8 + wall@np.array([1, 2, 4])
    # Side i knows a pair of neighboring wall bits and no third bit.
    r = (2*wall + np.roll(wall, -1, axis=1)).T
    p = 1. + ((w**2 + (seed+1)*w + 3*e) % 11)
    corr2 = np.empty((m, 4))
    basevar = np.empty((m, 4))
    for i in range(m):
        for code in range(4):
            z = (2+((3*code+seed+i) % 8))/12
            # Given this side, Y may be an asymmetric noisy version of X.
            u = ((i+seed+code) % 5 + 1)/180
            v = ((2*i+seed+code) % 7 + 1)/150
            joint = np.array([[(1-z)*(1-u), (1-z)*u], [z*v, z*(1-v)]])
            mask = (r[i] == code)
            p[mask] *= joint[x[i, mask], y[i, mask]]
            transfer = cond(joint) @ cond(joint.T)
            eig = np.linalg.eigvals(transfer)
            corr2[i, code] = eig.min()
            basevar[i, code] = 2*z*(1-z)
            # Compute c_i(n) by full powers on actual probability states.
            for n in (1, 3, 8):
                pi = joint.sum(1)
                pair = pi[:, None]*np.linalg.matrix_power(transfer, n)
                near(np.trace(pair)-pi@pi, basevar[i, code]*corr2[i, code]**n)
    p /= p.sum()
    return p, w, e, r, x, y, corr2, basevar


def merge(*keys):
    ans = np.zeros_like(keys[0])
    for z in keys:
        ans = ans*(z.max()+1)+z
    return ans


def cond_mean(p, code, f):
    mass = np.bincount(code, weights=p)
    if f.ndim == 1:
        return np.bincount(code, weights=p*f)[code]/mass[code]
    return np.stack([np.bincount(code, weights=p*v)[code] for v in f.T], axis=1)/mass[code, None]


def norm2(v):
    return np.einsum("ij,ij->i", v, v)


def inner(u, v):
    return np.einsum("ij,ij->i", u, v)


def binary_caps(p, past, x, side):
    """Bilinear best agreement, quadratic best prediction and MI, given past."""
    n = int(side.max())+1
    table = np.bincount((past*2+x)*n+side, weights=p,
                        minlength=(past.max()+1)*2*n).reshape(-1, 2, n)
    out = np.zeros((3, len(table)))
    for j in np.unique(past):
        q = table[j]/table[j].sum()
        marginal = q.sum(1)
        assert marginal.min() > 0
        independent = np.outer(marginal, q.sum(0))
        mask = q > 0
        b = tv(q, independent)
        # The signed conditional difference, split by its sign, is optimal
        # for a binary X. It also maximizes the squared norm of the gain.
        laws = cond(q)
        gap = tv(laws[0], laws[1])
        v = 2*marginal.prod()*gap**2
        near(b, 2*marginal.prod()*gap)
        mi = (q[mask]*np.log(q[mask]/independent[mask])).sum()
        assert v <= mi+1e-12
        out[:, j] = b, v, mi
    return out[:, past]


def column_checks():
    cases = signs = 0
    for seed in (2, 4, 7):
        p, w, e, r, x, y, corr2, basevar = column_world(seed)

        def proj(code, f):
            return cond_mean(p, code, f)

        def variance(code, f):
            return float(p @ norm2(f-proj(code, f)))

        for mode in range(4):
            def feature(z):
                if mode == 0:
                    return np.eye(2)[(z.sum(0)+e) % 2]
                if mode == 1:
                    return np.eye(4)[(z[0] + 2*z[1] + z[2]*e) % 4]
                if mode == 2:
                    return np.eye(3)[(z[0] + z[1]*z[2] + e) % 3]
                return np.eye(2)[z[0] ^ (z[2] & e)]

            f, g = feature(x), feature(y)
            mw = proj(w, f)
            total_err = p@norm2(f-g)
            ve, vw = variance(e, f), variance(w, f)
            for order in it.permutations(range(3)):
                F0, G0 = e, w
                signed = signed_abs = pillars = defect = direct = cap = cross = 0.
                max_n = 0
                for k, i in enumerate(order):
                    X, R, Y = x[i], r[i], y[i]
                    F1 = merge(F0, X)
                    G1 = merge(G0, X, Y)
                    FR = merge(F0, R)
                    L = merge(R, Y)
                    FL = merge(F0, L)
                    # XS45–47 and XS65. Verify the local regression and
                    # split each signed contribution into two actual layers.
                    df = proj(F1, f)-proj(F0, f)
                    dm = proj(F1, mw)-proj(F0, mw)
                    gi = proj(FR, mw)
                    near(proj(F1, gi), proj(F1, mw))
                    target = proj(F0, inner(df, dm))
                    near(target, proj(F0, inner(df, gi-proj(F0, gi))))
                    mid = merge(F0, R//2)
                    layer = inner(proj(mid, df), proj(mid, gi)-proj(F0, gi))
                    layer += inner(proj(FR, df)-proj(mid, df), gi-proj(mid, gi))
                    near(proj(F0, layer), target)
                    b, _, _ = binary_caps(p, F0, X, R)
                    b1, _, _ = binary_caps(p, F0, X, R//2)
                    b2, _, _ = binary_caps(p, mid, X, R % 2)
                    assert np.max(target-b) < 1e-10
                    assert np.max(b-b1-proj(F0, b2)) < 1e-10
                    signed += p@target
                    signed_abs += p@np.abs(target)
                    signs += int(np.min(target) < -1e-7)
                    # XS53–60. Conditional powers vary with wall and position.
                    u = proj(G1, f)-proj(G0, f)
                    v = proj(G1, g)-proj(G0, g)
                    near(proj(merge(G0, X), u), u)
                    near(proj(merge(G0, Y), v), v)
                    n = 1+(R+2*k+seed) % 6
                    max_n = max(max_n, int(n.max()))
                    nu = proj(G0, norm2(u))
                    ratio = corr2[i, R]
                    A = nu*ratio**n
                    assert np.max(A-basevar[i, R]*ratio**n) < 1e-11
                    lost = nu-A
                    assert np.max(lost - n*proj(G0, norm2(u-v))) < 1e-11
                    defect += p@lost
                    pillars += p@A
                    cross += p@norm2(u-v)
                    # XS67–70. The remote report can be predicted through
                    # the local pair and the observed past, with no other sides.
                    local = proj(FL, g)
                    near(proj(F1, local), proj(F1, g))
                    D = proj(F0, norm2(proj(F1, local)-proj(F0, local)))
                    _, d, mi = binary_caps(p, F0, X, L)
                    assert np.max(D-d) < 1e-10 and np.max(d-mi) < 1e-10
                    direct += p@D
                    cap += p@d
                    F0, G0 = F1, G1
                near(signed, ve-vw)
                assert signed_abs <= 1+1e-11
                near(defect+pillars, vw)
                assert cross <= total_err+1e-11
                assert defect <= max_n*total_err+1e-11
                near(ve, signed+pillars+defect)
                near(direct, variance(e, g)-variance(F0, g))
                assert direct <= cap+1e-11
                assert abs(direct-ve) <= 3*total_err+1e-11
                cases += 1
    assert signs > 0
    print(f"Columns     {cases} ordered three-column laws, {signs} steps with negative covariance, "
          "side layers, opposite-end regressions and longest-step budget OK")


def binary_rank(rows):
    pivots = {}
    for z in rows:
        while z:
            i = z.bit_length()-1
            if i in pivots:
                z ^= pivots[i]
            else:
                pivots[i] = z
                break
    return len(pivots)


def geometry():
    # Periodic original complex. The selected two time slices are at 1 and 7.
    side, cuts, times = 8, (0, 4), (1, 7)

    def step(x, i):
        y = list(x)
        y[i] = (y[i]+1) % side
        return tuple(y)

    def on_wall(x, axes):
        return any(i not in axes and x[i] in cuts for i in range(1, 4))

    def on_slice(x, axes):
        return x[0] in times and 0 not in axes

    def short_arc(x, axes):
        return x[0] in ((7, 0) if 0 in axes else (7, 0, 1))

    def on_curtain(x, axes):
        return short_arc(x, axes) and sum(
            i in axes or x[i] != 0 for i in range(1, 4)) <= 1

    def in_box(x, axes):
        return all(x[i] + int(i in axes) <= 4 for i in range(1, 4))

    def closed_cube(x, axes):
        return x[0] == 1 and 0 not in axes and in_box(x, axes)

    def local_wall(x, axes):
        return in_box(x, axes) and on_wall(x, axes)

    def section(x, axes):
        return (on_wall(x, axes) and on_slice(x, axes)) or on_curtain(x, axes)

    def edge_column(x, mu):
        if on_wall(x, (mu,)):
            return None
        return tuple(x[i]//4 for i in range(1, 4))

    vertices = list(it.product(range(side), repeat=4))
    all_faces = []
    mixed = 0
    for x in vertices:
        for i, j in it.combinations(range(4), 2):
            sides = ((x, i), (step(x, i), j), (step(x, j), i), (x, j))
            all_faces.append((x, (i, j), sides))
            active = {edge_column(*e) for e in sides}
            mixed += int(None in active and len(active) > 1)
            active.discard(None)
            assert len(active) <= 1, (x, i, j, active)

    def betti(contains, components):
        edges = {(x, i): 0 for x in vertices for i in range(4) if contains(x, (i,))}
        edges = {e: j for j, e in enumerate(edges)}
        nodes = {s for x, i in edges for s in (x, step(x, i))}
        rows = [sum(1 << edges[e] for e in sides)
                for x, axes, sides in all_faces if contains(x, axes)]
        return len(edges)-len(nodes)+components-binary_rank(rows)

    observed = (
        betti(closed_cube, 1), betti(local_wall, 1), betti(on_wall, 1),
        betti(lambda x, a: on_slice(x, a) and on_wall(x, a), 2),
        betti(lambda x, a: on_slice(x, a) or on_curtain(x, a), 1),
        betti(section, 1),
    )
    assert observed == (0, 1, 4, 6, 3, 3), observed
    assert mixed > 0
    print(f"Geometry    {len(all_faces)} Wilson face supports, {mixed} with fixed and free edges, "
          f"mod-2 first Betti numbers {observed} OK")


def physical_controls():
    v = {i: 1/math.tanh(math.pi*i/32) for i in (1, 3)}
    affinity = (4*v[1]*v[3]/(v[1]+v[3])**2)
    assert 0.759 < affinity < 0.760 and 0.437 < affinity**3 < 0.439
    assert F(4, 3)**3 == F(64, 27)
    longitudinal = []
    for Nx in (32, 256, 4096, 65536):
        longitudinal.append(2*Nx*math.asinh(math.sin(math.pi/Nx)))
    assert all(x < y < 2*math.pi for x, y in zip(longitudinal, longitudinal[1:]))
    near(longitudinal[-1], 2*math.pi, 1.e-8)
    assert longitudinal[-1]/65536 < 0.0001
    assert (2-40*F(1, 20)) == 0
    for p, q, s, t in it.product((1, 3, 7), repeat=4):
        delta = (p*s+q*t)*(p*s**3+q*t**3)-(p*s*s+q*t*t)**2
        assert delta == p*q*s*t*(s-t)**2
    assert 2**(-20) < 1.e-6 and 8*2**(-24) < 1.e-6
    assert 4*math.sin(math.pi/65536)**2*math.log(65536) < 1.e-6
    near(8*math.sin(math.pi/4)**2, 4.)
    for x, y, a, b in it.product(range(1, 7), repeat=4):
        assert (-2*(a*x*x+b*y*y)*(a+b)+2*(a*x+b*y)**2) == -2*a*b*(x-y)**2
    print(f"Controls    compact U(1), Maxwell ({affinity:.6f}, {affinity**3:.6f}), "
          "conformal and thermal scales, critical length and UV modes OK")


def pooled_masks():
    """XS74–85. Alternate known masks. Compare against a single visible joint table."""
    tests = 0
    for m in (3, 4, 7):
        toys = list(channels(m))
        p = np.arange(1, m+1, dtype=float)
        p /= p.sum()
        root = np.sqrt(p)
        for a, b in it.product(toys, repeat=2):
            # An arbitrary reversible PSD hidden channel with nonuniform rows.
            J = (p[:, None]*a)
            w = J @ cond(J.T)
            G = w / np.outer(root, root)
            density = b / (p @ b)
            P = root[:, None]*(b@density.T)*root[None, :]
            dist = ((density[:, None, :]-density[None, :, :])**2) @ (p @ b)
            near(np.trace((np.eye(m)-G)@P), (w*dist).sum()/2)
            near(P@root, root)
            basis, _ = np.linalg.qr((b/np.sqrt(p@b))[:2].T)
            overlap = root[:, None]*(b/np.sqrt(p@b))@basis
            assert np.square(overlap).sum() <= basis.shape[1]+1e-12
            # Uniform rows permit exact saturation of the XS77 readout.
            A, B = a@cond(a.T), b@cond(b.T)
            for t in (0.18, 0.5, 0.84):
                V = np.column_stack((t*a, (1-t)*b))
                avg = t*A+(1-t)*B
                near(V@cond(V.T), avg)
                eig = np.linalg.eigvalsh(avg)[::-1]
                for n in (1, 3, 5):
                    obs, _, _ = calibrated(np.eye(m)/m, V/m, m, n)
                    visible = poly(avg, n)
                    near(obs, np.trace(visible)/m)
                    assert np.trace(visible) <= np.trace(G)+n*np.trace((np.eye(m)-G)@avg)+1e-10
                    d = m//2
                    tail = eig[d:].sum()/m
                    assert obs <= d/m+n*tail+1e-10
                    eta = 0.12
                    assert tail <= eta+max(0, obs/(1-(1-eta)**n)-d/m)+1e-10
                    tests += 1
    # A noncommuting optimum of the minimax identity. Lower witness,
    # equal mixture. Upper witness, the common contrast (1,-1,0).
    a = np.array([[1, 0], [0, 1], [0, 1]], dtype=float)
    b = a[[1, 0, 2]]
    P, Q = a@cond(a.T), b@cond(b.T)
    assert np.linalg.norm(P@Q-Q@P) > 0.1
    z = np.array([1., -1., 0.])
    shared = np.ones((3, 3))/3 + np.outer(z, z)/2
    near(shared @ shared, shared)
    near(np.linalg.eigvalsh((P+Q)/2), [0.25, 0.75, 1.])
    for A in (P, Q):
        near(np.trace((np.eye(3)-shared)@A)/3, 1/12)
    # Two complementary reveals, each suppressing half the names.
    for m in (6, 14, 40):
        a = np.zeros((m, 1+m//2))
        a[:m//2, :m//2] = np.eye(m//2)
        a[m//2:, -1] = 1
        b = np.roll(a, m//2, axis=0)
        for L in (a, b):
            val, _, _ = calibrated(np.eye(m)/m, L/m, m, 3)
            near(val, 0.5+1/m)
        mix = np.column_stack((a, b))/2
        val, _, _ = calibrated(np.eye(m)/m, mix/m, m, 3)
        near(val, 2/m+(1-2/m)*7/8)
    print(f"Pooled      {tests} mixed scores, weighted traces, joint minimax optimum 1/12 OK")


def calibrated_scale():
    def half_hit(J):
        # Exact rational likelihood-ratio sort, with one possible fractional bin.
        m = len(J)
        a = [sum(row) for row in J]
        assert sum(a) == 1
        pairs = sorted(((a[i]*a[j]/J[i][j], J[i][j])
                        for i in range(m) for j in range(m) if J[i][j]))
        cost, need = F(0), F(1, 2)
        for rate, prob in pairs:
            cost += rate*min(prob, need)
            need -= min(prob, need)
        assert need == 0
        return 1/(2*cost)

    def equal_joint(n):
        return [[F(int(i == j), n) for i in range(n)] for j in range(n)]

    cases = 0
    for m in (4, 6, 12, 20):
        full = equal_joint(m)
        coarse = equal_joint(m//2)
        assert half_hit(full) == m and half_hit(coarse) == m//2
        C = np.asarray(coarse, dtype=float)
        near(calibrated(C, C, m, 1)[0], .5)
        near(calibrated(C, C, m/2, 1)[0], 1.)
        for mask in channels(m):
            for r in (1, 3, 5):
                for factor in (0.97, 1.01, 1.13):
                    J = np.eye(m)/m
                    baseline, _, _ = calibrated(J, mask/m, m, r)
                    changed, _, _ = calibrated(J, mask/m, m*factor, r)
                    assert abs(baseline-changed) <= (
                        (2**r-.5)*abs(1-factor)/min(1, factor)+1e-12)
                    assert (baseline-changed)*(factor-1) >= -1e-12
                    cases += 1
    print(f"Scale       {cases} relative perturbations, exact half-hit and false calibration OK")


def raw_envelopes():
    """A continuous cell is represented here by two unequal-mass internal atoms.
    Optimize over all their deterministic partitions, then optimize only on bins.
    """
    def tables(A):
        return np.asarray(list(it.product(range(A), repeat=A)))

    def best(data, n):
        def gains(P):
            m = len(P)
            f = tables(m)
            delta = P - np.outer(P.sum(1), P.sum(0))
            split = np.eye(m)[f]
            choices = split.transpose(0, 2, 1) @ delta
            bilinear = choices.max(1).sum(1).max()
            same = f[:, :, None] == f[:, None, :]
            result = []
            for steps, joint in ((n, P), (1, P.T)):
                Q = np.linalg.matrix_power(cond(joint) @ cond(joint.T), steps)
                mu = joint.sum(1)
                signed = mu[:, None]*Q - np.outer(mu, mu)
                result.append(np.einsum("bij,ij->b", same, signed).max())
            return np.array([bilinear, *result])
        return sum(p.sum()*gains(p/p.sum()) for p in data)

    def aggregate(data):
        return data.reshape(2, 2, 2, 2, 2).sum(axis=(2, 4))

    cases = 0
    for seed in range(9):
        s, a, b = np.indices((2, 4, 4))
        masses = np.array([2., 5., 1., 3.])
        bins = (3 + ((1+s+seed)*(2+a//2)+b//2*(1+2*(a//2))) % 5)
        raw = masses[a]*masses[b]*bins
        raw /= raw.sum()
        coarse = aggregate(raw)
        for eta in (1e-4, .002):
            delta = math.expm1(2*eta)
            tilted = raw*np.exp(eta*np.sin((1+seed)*(s+a*7+b*2)))
            tilted /= tilted.sum()
            for p, q in zip(raw, tilted):
                assert tv(p/p.sum(), q/q.sum()) <= delta
                for axis in (0, 1):
                    p1 = cond(p if axis else p.T)
                    q1 = cond(q if axis else q.T)
                    assert max(tv(x, y) for x, y in zip(p1, q1)) <= delta
            for n in (1, 2, 5):
                truth, bins_only = best(tilted, n), best(coarse, n)
                near(best(raw, n), bins_only)
                assert np.all(np.abs(truth-bins_only) <= delta*np.array([4, 2*n+4, 6]))
                cases += 1

    def quat(z):
        a, b, c = z
        return np.array([math.cos(a), math.sin(a)*math.cos(b),
                         math.sin(a)*math.sin(b)*math.cos(c),
                         math.sin(a)*math.sin(b)*math.sin(c)])

    def mul(p, q):
        return np.r_[p[0]*q[0]-p[1:]@q[1:],
                     p[0]*q[1:]+q[0]*p[1:]+np.cross(p[1:], q[1:])]

    def plaquette(z):
        a, b, c, d = map(quat, z)
        inv = np.array([1., -1., -1., -1.])
        return mul(mul(a, b), mul(c*inv, d*inv))[0]

    for i in range(128):
        h = 0.08/(1+i)
        z = ((np.arange(12).reshape(4, 3)*7+i) % 23+.5)*math.pi/23
        zz = z+h/3*np.cos(z*12)
        assert max(np.linalg.norm(quat(a)-quat(b)) for a, b in zip(z, zz)) <= h
        assert abs(plaquette(z)-plaquette(zz)) <= 4*h
    print(f"Raw bins    {cases} exhaustive two-bin comparisons and 128 quaternion faces OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    docs()
    spectral()
    exact_cases()
    center()
    profiles()
    column_checks()
    geometry()
    physical_controls()
    pooled_masks()
    calibrated_scale()
    raw_envelopes()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

