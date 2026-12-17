"""Deterministic finite checks for XT1–110. No sampling or cache writes."""

import argparse
import itertools as it
import math
import os
from fractions import Fraction as F
from pathlib import Path
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("--lean needs the local Mathlib cache")
    source = HERE / "Audit.lean"
    code = source.read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe|native_decide)\b", code)
    run = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    claimed = set(re.findall(r"^theorem (\w+)", code, re.M))
    used = dict(re.findall(r"'Towers178\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout))
    for key in re.findall(r"'Towers178\.(\w+)' does not depend on any axioms", run.stdout):
        used[key] = ""
    assert set(used) == claimed and len(claimed) == 126
    assert all(not names or set(names.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for names in used.values())
    print(f"Lean 4.32.0   {len(claimed)} scalar proofs, warnings fatal, standard axioms only OK")



def docs():
    source = (HERE / "README.md").read_text()
    tags = [int(x) for x in re.findall(r"\\tag\{XT([0-9]+)\}", source)]
    assert tags == list(range(1, 111))
    assert source.count(r"\[") == source.count(r"\]")
    assert source.count(r"\(") == source.count(r"\)")
    references = set(re.findall(r"\]\(([^)]+)\)", source))
    for path in references:
        assert (HERE / path).is_file(), path
    print(f"Text          XT1–110 in order, {len(references)} local links OK")


def near(a, b, tol=2e-12):
    assert np.allclose(a, b, atol=tol, rtol=tol), (a, b)


def roots(a):
    values, vectors = np.linalg.eigh(a)
    z = vectors[:, -1]
    if z.sum() < 0:
        z = -z
    assert np.min(z) > 0
    return values, z


def product(matrices):
    out = np.eye(len(matrices[0]))
    for m in matrices:
        out = out @ m
    return out


def spectral():
    """Explicit positive semigroups. The tilted record matrices need not commute."""
    cases = 0
    max_commutator = 0.
    for half, rate in it.product((2, 3, 4), (0.57, 0.71)):
        d = 2*half
        raw = np.r_[np.arange(half, 0, -1), np.arange(half, 0, -1)].astype(float)
        v = raw / np.linalg.norm(raw)
        P = np.outer(v, v)
        I = np.eye(d)
        swap = np.arange(d) ^ half if half in (2, 4) else (np.arange(d)+half) % d
        S = np.diag([1/8 if (i+1) % half == 0 else 1 for i in range(d)])
        R = np.diag(np.diag(S) == 1).astype(float)
        signs = np.r_[np.linspace(0.25, 1., half), -np.linspace(0.25, 1., half)]

        def W(b):
            return math.exp(0.003*b)*(P + rate**b*(I-P))

        def records(b, i):
            base = W(b)
            center = np.add.outer(signs, np.roll(signs, i)) / 3
            # Simultaneous half-turn changes the sign of the recorded coordinate.
            near(center[np.ix_(swap, swap)], -center)
            rare = 0.003 + 0.21*abs(np.outer(signs, np.roll(signs, i)))
            parts = [base*(1-rare), base*rare*(1-center)/2, base*rare*(1+center)/2]
            assert min(m.min() for m in parts) > 0
            near(sum(parts), base)
            top, z = roots(S @ base @ S)
            assert top[-2] <= top[-1]/2
            near(z[swap], z)
            T = [S @ m @ S / top[-1] for m in parts]
            probs = np.array([z @ t @ z for t in T])
            near(probs.sum(), 1.)
            near(probs[1], probs[2])
            return parts, T, probs, z, top[-1]

        for steps in ((3, 4, 5), (3, 6, 4, 7), (4, 4, 4, 4, 4)):
            sequence = [records(b, i) for i, b in enumerate(steps)]
            near(product([W(b) for b in steps]), W(sum(steps)))
            A, B = (sum(seq[1]) for seq in sequence[:2])
            max_commutator = max(max_commutator, np.linalg.norm(A@B - B@A))
            denom = v @ W(sum(steps)) @ v
            probs_clean = {}
            # Enumerate the exact no-leak law and check the soft mask majorization.
            for y in it.product(range(3), repeat=len(steps)):
                inserts = [rec[0][a] for rec, a in zip(sequence, y)]
                clean = v @ product([R@m@R for m in inserts]) @ v / denom
                soft = v @ product([S@m@S for m in inserts]) @ v / denom
                assert -1e-16 <= clean <= soft + 2e-15
                probs_clean[y] = clean
            assert 0. < sum(probs_clean.values()) < 1.
            for direction, power in it.product((-1, 1), range(-3, 4)):
                shift = []
                proof_sum = 0.
                for i, (_, T, p, _, _) in enumerate(sequence):
                    a = min(1., 2.**power*(i+1)/len(steps))
                    h = np.array([0., -a, a])*direction
                    g = (h-h*h)/2
                    mu = p@g
                    var = p@((g-mu)**2)
                    near(2*mu, -p@(h*h))
                    assert var <= p@(h*h) + 2e-15
                    theta = 1/64
                    factor = np.exp(theta*(g-mu)-17*theta**2*var)
                    norm = np.linalg.svd(sum(c*t for c, t in zip(factor, T)),
                                         compute_uv=False)[0]
                    assert norm <= 1.+2e-13
                    assert np.all(np.exp((h-h*h)/128) <= factor+1e-13)
                    shift.append((h-h*h)/128)
                    cases += 1
                for y, mass in probs_clean.items():
                    proof_sum += mass*math.exp(sum(x[k] for x, k in zip(shift, y)))
                bound = math.prod(rec[-1] for rec in sequence)/denom
                assert proof_sum <= bound + 3e-13 and bound <= 1.+3e-13

        # Exact covariance for a non-symmetric insertion. Do not assume a
        # symmetric tilted kernel or independence of unequal positions.
        _, T, p, z, _ = records(3, 1)
        H = T[2]-T[1]
        base = sum(T)
        var = p[1]+p[2]
        near(z @ H @ z, 0.)
        for lag in range(1, 20):
            cov = z @ H @ np.linalg.matrix_power(base, lag-1) @ H @ z
            assert abs(cov) <= 2**(1-lag)*var + 1e-14
    assert max_commutator > 1.e-6
    for q in (1, 2, 3, 5, 32, 127, 512):
        assert q+2*sum((q-j)*F(2)**(1-j) for j in range(1, q)) <= 5*q
    print(f"Short steps   {cases} tilted norms, unequal lengths, no-leak sums and odd covariance OK")


def clipping():
    def clipped(x):
        return min(F(1), max(F(-1), x))

    vals = tuple(map(F, ("-2", "-1/3", "-1/4096", "0", "1/7", "3/4", "2")))
    n = 0
    for x in vals:
        for scale in range(-4, 15):
            y = x*F(2)**scale
            assert abs(y-clipped(y)) <= y*y
            assert clipped(-y) == -clipped(y)
    for u in it.product(vals, repeat=4):
        if not any(u):
            continue
        T = sum(x*x for x in u)
        s = abs(sum(u))
        for H in (F(1, 16), F(1, 2), F(3, 2), F(64)):
            j = math.floor(math.log2(math.sqrt(H/T)))
            lam = F(2)**j
            assert H/4 <= lam**2*T <= H
            hs = [clipped(x*lam) for x in u]
            if abs(sum(hs)) <= H+sum(x*x for x in hs):
                assert lam*s <= H+2*lam**2*T
                assert s**2 <= 36*H*T
                n += 1
    assert F(1, 128)-F(17, 4096) == F(15, 4096)
    print(f"Clipping      {n} nonzero rational dyadic cases, both signs OK")


def signal_chain(q, b, eta):
    """Stationary sign process with persistence eta and mean b."""
    for seq in it.product((-1, 1), repeat=q):
        p = (1+seq[0]*b)/2
        for x, y in it.pairwise(seq):
            p *= eta*int(x == y)+(1-eta)*(1+y*b)/2
        yield F(sum(seq), q), p, seq


def half_turn():
    n = 0
    for q, bias, eta in it.product(range(2, 9), (F(0), F(1, 3), F(15, 16)),
                                  (F(0), F(1, 4), F(1, 2))):
        law = list(signal_chain(q, bias, eta))
        assert sum(p for _, p, _ in law) == 1
        assert sum(p*m for m, p, _ in law) == bias
        v = sum(p*(m-bias)**2 for m, p, _ in law)
        exact = (1-bias**2)*(q+2*sum((q-j)*eta**j for j in range(1, q)))/q**2
        assert v == exact and v <= 5*(1-bias**2)/q
        if q <= 5:
            # Independent opposite d-bands given the common row. Positions
            # inside either band remain correlated along the transverse axis.
            diff = sum(p*r*(m-t)**2 for m, p, _ in law for t, r, _ in law)
            assert diff == 2*v
        n += len(law)
    for q, axes in it.product((2, 3), range(1, 4)):
        law = list(signal_chain(q, F(0), F(1, 3)))
        one = sum(p*m*m for m, p, _ in law)
        second = [F(0)]*4
        for streams in it.product(law, repeat=axes):
            weight = math.prod(row[1] for row in streams)
            grid = [math.prod(bits) for bits in it.product(*(row[2] for row in streams))]
            assert len(grid) == q**axes
            m = F(sum(grid), len(grid))
            assert m == math.prod(row[0] for row in streams)
            plus = F(grid.count(1), len(grid))
            for b in range(1, 5):
                # Conditional on this one field there are binomial counts.
                expected = sum(math.comb(b, k)*plus**k*(1-plus)**(b-k)*F(2*k-b, b)**2
                               for k in range(b+1))
                assert expected == m*m+(1-m*m)/b
                second[b-1] += weight*expected
        for b, val in enumerate(second, 1):
            assert val == one**axes + (1-one**axes)/b
            assert val <= one**axes + F(1, b)
    print(f"Same field    {n} sign trajectories, up to three axes, conditional seed variance OK")


def h2(p, q):
    p, q = np.asarray(p, float), np.asarray(q, float)
    return float(np.sum((np.sqrt(p)-np.sqrt(q))**2))


def report_laws():
    count = 0
    cases = [np.array([i, j, 12-i-j])/12 for i in range(13) for j in range(13-i)]
    cases += [np.array([1-2.**(-j), 2.**(-j), 0]) for j in (8, 16, 24, 32, 40)]
    for p, q in it.combinations(cases, 2):
        score = np.divide(p-q, p+q, out=np.zeros(3), where=p+q != 0)
        d = h2(p, q)
        delta = (p-q) @ score
        near(delta, (p+q)@(score*score))
        assert d-1e-14 <= delta <= 2*d+1e-14
        v = sum(r@((score-r@score)**2) for r in (p, q))
        assert delta**2 <= d*(2*v+delta**2)+3e-14
        count += 1
    # Compute a seeded law by enumerating all positions including duplicates.
    for q, eta, b in it.product((3, 4), (F(0), F(1, 2)), (1, 2, 3)):
        laws = []
        for bias in (F(-1, 5), F(2, 7)):
            probs = np.zeros((q**b, 2**b))
            for _, weight, seq in signal_chain(q, bias, eta):
                for i, pos in enumerate(it.product(range(q), repeat=b)):
                    val = sum(int(seq[k] > 0) << j for j, k in enumerate(pos))
                    probs[i, val] += float(weight)/q**b
            near(probs.sum(), 1.)
            laws.append(probs)
        d = h2(*laws)
        single = h2([2/5, 3/5], [9/14, 5/14])
        assert d >= min(1, b*single)/12
        if b > 1:
            assert d < 2*(1-(1-single/2)**b) - 1e-5
    print(f"Reports       {count} contrasts with zeros and rare atoms, exact seed law OK")



def temporal():
    # Variable one-step readouts and a single decision with different contrasts.
    n = 0
    for r in range(1, 8):
        for shift in range(1, 8):
            p = np.array([[(i+shift) % 9+1, 9-(i+shift) % 9] for i in range(r)])/10
            q = np.array([[(2*i+1) % 9+1, 9-(2*i+1) % 9] for i in range(r)])/10
            g = (q-p)/(q+p)
            mid = np.sum((p+q)*g/2)
            d = h2(p, q)
            win = 0.
            for y in it.product((0, 1), repeat=r):
                ids = (range(r), y)
                win += float(np.prod(p[ids]))*(g[ids].sum() >= mid)
            assert win <= math.exp(-15*d/4096)+2e-14
            n += 1
    # Priority race. A far upset must have come from an actual comparison.
    for scores in it.product((2, 3, 5), repeat=3):
        for trial in it.product((0, 1, 2, 3, 4, 5, 6), repeat=3):
            worst = [0]*3
            exceptional = [False]*3
            for (j, k), dist in zip(it.combinations(range(3), 2), trial):
                close = dist <= max(scores[j], scores[k])
                winner = min((j, k), key=lambda t: (scores[t], t)) if close else (j+k+dist) % 2
                loser = (k if winner == j else j) if close else (k if winner else j)
                worst[loser] = max(worst[loser], dist)
                exceptional[loser] |= not close
            k = min(range(3), key=worst.__getitem__)
            for j in range(3):
                if not exceptional[j]:
                    assert worst[j] <= scores[j] and worst[k] <= scores[j]
                    if k != j:
                        idx = list(it.combinations(range(3), 2)).index(tuple(sorted([j, k])))
                        assert trial[idx] <= scores[j]
    # Gram kernel from normalized square-root features. Verify partial series
    # directly with tensor products before the scalar exponential check.
    pts = np.array([[0.1, 0.2], [-0.5, 0.12], [0.2, -0.4], [0.0, -0.1]])
    lifted = []
    for x in pts:
        v, pieces = np.ones(1), [np.ones(1)]
        for i in range(1, 11):
            v = np.kron(v, x)/math.sqrt(i)
            pieces.append(v)
        lifted.append(np.concatenate(pieces)*math.exp(-(x@x)/2))
    sq = ((pts[:, None, :]-pts[None, :, :])**2).sum(axis=2)
    near(np.array(lifted)@np.array(lifted).T, np.exp(-sq/2))
    for size in (3, 5, 9, 17):
        arr = np.array([[math.cos(i), math.sin(i), math.cos(2*i)] for i in range(size)])
        z = ((arr[:, None, :]-arr[None, :, :])**2).sum(axis=2)
        for lam in (0.25, 1., 10., 1e4):
            G = np.exp(-z/(2*lam))
            assert np.linalg.eigvalsh(G).min() > -2e-13
            ref = np.minimum(1, z/lam)
            assert np.all(0.77*ref < 2*(1-G)+2e-13)
            assert np.all(2*(1-G) <= 2*ref+2e-13)
    print(f"Time slots    {n} nonidentical tests, priority race and tensor Gram OK")


def pair_masks():
    n = 0
    for ts in it.product((F(0), F(1, 3), F(4, 5), F(1)), repeat=4):
        p2 = sum(ts[i]*ts[j]*math.prod(1-ts[k] for k in range(4) if k not in (i, j))
                 for i, j in it.combinations(range(4), 2))
        exact = F(0)
        for choice in it.product((0, 1), repeat=4):
            if sum(choice) == 2:
                exact += math.prod(t if take else 1-t for t, take in zip(ts, choice))
        assert 0 <= p2 == exact <= 1
        n += 1
    # A field consists of an orbit number and a point of that cyclic orbit.
    # Gate weights differ by orbit and edge but are constant on each orbit.
    for size in (5, 7, 17):
        masks = [np.array([(i % 4 < 2)*((i % 3)+1.) for i in range(size)]),
                 np.array([0.125*(-1)**i*(i % 7) for i in range(size)])]
        s = (3, 2)
        fields = np.array([[math.sin((a+2)*i+0.03*a)+0.17*math.cos(3*i+a)
                            for i in range(size)] for a in range(4)])
        L = np.array([[np.roll(row, r) for r in range(size)] for row in fields])
        probs = np.array([[(i*j+3*j+i) % 19+1 for j in range(8)] for i in range(4)], float)
        probs /= (probs.sum(axis=1, keepdims=True)+1.)
        lhs = 0.
        for j in range(8):
            a = sum((-1)**(j+t+i)*np.roll(m, (j+1)*(t+2)+i)
                    for i, m in enumerate(masks) for t in range(s[i]-(j+i) % 2))
            lhs += np.mean((L@a)**2 * probs[:, j, None])
            for m in masks:
                near(np.mean((L@np.roll(m, j))**2 * probs[:, j, None]),
                     np.mean((L@m)**2 * probs[:, j, None]))
        rhs = sum(k*math.sqrt(np.mean((L@m)**2)) for k, m in zip(s, masks))
        assert math.sqrt(lhs) <= rhs+1e-12
        # Point-dependent offsets can align a delta with itself every time.
        a = np.eye(size)[0]
        assert sum((a@np.roll(a, k))**2 for k in range(size))/size == 1/size
        assert sum((np.roll(a, k)@np.roll(a, k))**2 for k in range(size))/size == 1
    print(f"Pair masks    {n} exact gate tables, invariant translations and a failed moving rule OK")


def distance(length, center):
    off = (np.arange(length)-center) % length
    return np.minimum(off, length-off)


def hats(length, width):
    m = length//width
    pts = [i*length//m for i in range(m)]
    vals = np.zeros((m, length))
    for i, start in enumerate(pts):
        end = pts[i+1] if i+1 < m else length
        assert width <= end-start <= 2*width
        for x in range(start, end):
            vals[i, x] = (end-x)/(end-start)
            vals[(i+1) % m, x] = (x-start)/(end-start)
    near(vals.sum(axis=0), 1.)
    assert len({tuple(np.roll(h, -x)) for h, x in zip(vals, pts)}) <= 4
    return vals


def geometry():
    rows = 0
    for length, W in ((32, 4), (43, 6), (56, 7), (61, 5), (72, 8)):
        h = hats(length, W)
        m = len(h)
        w = W-4
        dirs = list(it.combinations(range(3), 2))
        for c in range(length):
            assert 1 <= (h[:, distance(length, c) <= w].max(axis=1) > 0).sum() <= 5
        for k in (1, 2, 3, 4, 7):
            # Include crossings, repeated and nearby centers and wraparound.
            centers = [[(3*i*i + d*W + (i % 3)*length//5 - 1) % length
                        for d in range(3)] for i in range(k)]
            projected = [np.zeros((m, m), bool) for _ in range(3)]
            boxes = np.zeros((m, m, m), bool)
            supports = []
            for i, c in enumerate(centers):
                windows = [np.flatnonzero(distance(length, x) <= w) for x in c]
                ind = [np.flatnonzero(h[:, p].max(axis=1)) for p in windows]
                a, b = dirs[i % 3]
                projected[i % 3][np.ix_(ind[a], ind[b])] = True
                boxes[np.ix_(*ind)] = True
                supports.append((windows, (a, b)))
            A, B, C = (projected[0][:, :, None].astype(int), projected[1][:, None, :].astype(int),
                       projected[2][None, :, :].astype(int))
            union = A+B+C-A*B-A*C-B*C+A*B*C
            assert np.array_equal(union, (A+B+C > 0))
            assert sum(z.sum() for z in projected) <= 75*k
            assert (A*B+A*C+B*C+A*B*C).sum() <= 4*(25*k)**2
            assert boxes.sum() <= 125*k
            for ids, kind in ((union, "tube"), (boxes, "box")):
                vals = np.einsum("abc,ai,bj,ck->ijk", ids, h, h, h, optimize=True)
                assert vals.min() > -1e-13 and vals.max() < 1.+1e-13
                for windows, pair in supports:
                    axes = [p if kind == "box" or j in pair else np.arange(length)
                            for j, p in enumerate(windows)]
                    near(vals[np.ix_(*axes)], 1.)
            rows += 1
        # Energy of a product is computed by exact separation of finite sums.
        time = np.clip(2-distance(length, 3)/W, 0, 1)
        for dim in (2, 3):
            for cols in it.product(range(min(4, m)), repeat=dim):
                factors = [time]+[h[j] for j in cols]+[np.ones(length)]*(3-dim)
                norm = [x@x for x in factors]
                slopes = [np.sum((x-np.roll(x, 1))**2) for x in factors]
                mass = math.prod(norm)/length**4
                cost = sum(x*math.prod(norm[:j]+norm[j+1:]) for j, x in enumerate(slopes))/length**2
                assert mass <= 12*(W/length)**(dim+1)
                assert cost <= 80*(W/length)**(dim-1)
    print(f"Tube meshes   {rows} overlapping networks, exact unit coverage, counts and energies OK")


def annuli():
    scales = 0
    for k in range(1, 11):
        W = 7
        jump = 2**(9+math.ceil(math.log2(k)))
        J = 2*k+1
        length = 64*W*jump**(2*J)
        b = [W*jump**i for i in range(J+1)]
        options = [list(range(k)), [(-3+i*i*W*jump**i) % length for i in range(k)],
                   [(i*length//k) % length for i in range(k)]]
        for positions in options:
            for direction_count in (1, 2, 3):
                groups = [sorted(set(positions[d::direction_count])) for d in range(direction_count)]
                gaps = [[u-t for t, u in it.pairwise(g+[g[0]+length])] if g else []
                        for g in groups]
                bad = [i for i in range(J) if any(b[i] <= p < b[i+1] for p in it.chain(*gaps))]
                assert len(bad) <= k
                good = set(range(J))-set(bad)
                assert len(good) >= k+1 and F(J, len(good)) < 2
                for i in good:
                    Rin, Rout = 2*k*b[i], b[i+1]//4
                    assert Rout**2 >= Rin**2*jump
                    assert Rout*jump**J <= length
                    for g, gp in zip(groups, gaps):
                        if not g:
                            continue
                        start = next(j for j, x in enumerate(gp) if x >= b[i+1])
                        unwrapped = g[start+1:]+[t+length for t in g[:start+1]]
                        reps = []
                        previous = None
                        for x in unwrapped:
                            if previous is None or x-previous >= b[i]:
                                reps.append(x)
                            assert x-reps[-1] <= k*b[i]
                            assert x-reps[-1]+W <= Rin
                            previous = x
                        assert all(t-s >= 4*Rout for s, t in it.pairwise(reps+[reps[0]+length]))
                    scales += 1
    # Exact lattice annular energy. A square shell step changes 8m+4 edges.
    for inner, outer in ((1, 8), (7, 128), (16, 4096), (73, 2**17)):
        T = math.log(outer/inner)
        a = np.arange(inner, outer, dtype=float)
        diffs = np.log1p(1./a)/T
        D = float((8*a+4) @ diffs**2)
        assert D < 20/T
        if outer <= 128:
            t = np.arange(-outer, outer+1)
            radius = np.maximum.outer(abs(t), abs(t))
            wt = np.log(outer/np.maximum(inner, radius))/T
            near(sum(np.sum((wt-np.roll(wt, 1, axis=j))**2) for j in (0, 1)), D)
    print(f"Wall meshes   {scales} usable dyadic annuli and exact square-shell energies OK")



def packing():
    for n in (2, 3, 4, 7, 12, 31):
        for m in range(13):
            z = F(m, 12)
            x = z**n
            assert (z-x)**n <= x-x*x
        # The Jensen step applied to a real spectral probability mixture.
        atoms = [(F(i, 8), F(i+1, 45)) for i in range(9)]
        left = sum((z-z**n)*p for z, p in atoms)
        right = sum((z**n-z**(2*n))*p for z, p in atoms)
        assert left**n <= right
    count = 0
    for size in range(2, 6):
        edges = list(it.combinations(range(size), 2))
        rates = [2*i+1 for i in range(size)]
        for mask in range(1 << len(edges)):
            nbr = [1 << i for i in range(size)]
            for t, (i, j) in enumerate(edges):
                if (mask >> t) & 1:
                    nbr[i] |= 1 << j
                    nbr[j] |= 1 << i
            independent = max(S.bit_count() for S in range(1 << size)
                              if all(not ((S >> i) & 1) or (S & nbr[i]).bit_count() == 1
                                     for i in range(size)))
            chosen = sum(F(rates[i], sum(rates[t] for t in range(size) if (nbr[i] >> t) & 1))
                         for i in range(size))
            assert chosen <= independent and independent >= size-mask.bit_count()
            assert sum(t.bit_count() for t in nbr) >= size+2*(size-independent)
            if size <= 4:
                # Independent continuous clocks have a size-biased order.
                mean = F(0)
                for perm in it.permutations(range(size)):
                    total, p, used, selected = sum(rates), F(1), 0, 0
                    for i in perm:
                        p *= F(rates[i], total)
                        if not nbr[i] & used:
                            selected += 1
                        used |= 1 << i
                        total -= rates[i]
                    mean += p*selected
                assert mean == chosen
            count += 1

    # PSD doubly stochastic w. Verify the sweep's integrated outgoing flow,
    # and then the principal-block trace bound for every threshold interval.
    for size, step in it.product((9, 14, 25), (3, 5, 8)):
        x = np.arange(size)
        D = np.abs(x[:, None]-x[None, :])
        base = np.exp(-np.minimum(D, size-D)/2)
        base /= base.sum(1, keepdims=True)
        w = base@base.T/size
        near(w.sum(axis=1), np.full(size, 1/size))
        centers = x[::step]
        vectors = np.maximum(0, 1-3*D[:, centers]/step)
        sq = np.sum((vectors[:, None, :]-vectors[None, :, :])**2, axis=2)
        assert np.all(sq <= 18*np.minimum(1., (D/step)**2)+1e-13)
        intervals = sorted({1/3, 2/3} | {a for a in vectors.flat if 1/3 < a < 2/3})
        avg = 0.
        for lo, hi in it.pairwise(intervals):
            sets = vectors.T > (lo+hi)/2
            assert np.max(sets.sum(axis=0)) <= 1
            leak = 0.
            rhs = 0.
            for block in sets:
                assert block.any()
                cost = w[block][:, ~block].sum()
                leak += cost
                rhs += (block.sum()/size-cost)/block.sum()
            assert np.trace(w) >= rhs-1.e-13
            avg += 3*(hi-lo)*leak
        assert avg <= 3*math.sqrt(2*np.sum(w*sq))+1.e-13
    for a, b, c, d in it.product(range(5), repeat=4):
        size = a+2*b+4*c+8*d
        deficit = b+3*c+7*d
        assert size-deficit == a+b+c+d
        assert a+4*b+16*c+64*d >= size+2*deficit
    print(f"Packing       {count} graphs, exact weighted races, Gram sweeps and orbit counts OK")


def adaptive():
    # At each of two levels choose report A, report B, or stop. Decisions
    # at level two depend on the first answer. Verify also the complete
    # pre-drawn table, including coordinates discarded by the policy.
    laws = ((F(1, 5), F(3, 7)), (F(2, 3), F(1, 2)))
    count = 0
    for policy in it.product((-1, 0, 1), repeat=7):
        max_count = [0, 0]
        induced = []
        for law in laws:
            record = {}
            for bits in it.product((0, 1), repeat=6):
                prob = math.prod(law[i//3] if a else 1-law[i//3] for i, a in enumerate(bits))
                path = ()
                j = 0
                used = [0, 0]
                while j < 7 and policy[j] != -1:
                    kind = policy[j]
                    bit = bits[3*kind+used[kind]]
                    path += ((kind, bit),)
                    used[kind] += 1
                    j = 2*j+bit+1
                for k in range(2):
                    max_count[k] = max(max_count[k], used[k])
                record[path] = record.get(path, F(0))+prob
            assert sum(record.values()) == 1
            induced.append(record)
        assert induced[0].keys() == induced[1].keys()
        seqs = [[v[key] for key in induced[0]] for v in induced]
        dist = h2(*seqs)
        singles = [h2([x, 1-x], [y, 1-y]) for x, y in zip(*laws)]
        affin = math.prod((1-z/2)**b for z, b in zip(singles, max_count))
        assert dist <= 2-2*affin+2e-13
        assert 2-2*affin <= sum(b*z for z, b in zip(singles, max_count))+2e-13
        count += 1
    print(f"Adaptive      {count} policies with data-dependent choices and early stopping OK")


def powers():
    eps = F(1, 100)
    # Columns are number of transverse axes, exponent of r,b, required
    # geometric decay, and the positive exponent in t = ell^{-u}.
    for a, r, b, geo, u in (
        (1, F(4, 3), F(1, 3), F(8, 3), F(5, 6)-eps),
        (2, F(4, 3), F(2, 3), F(3), F(1)-eps),
        (3, F(4, 3), F(1, 3)-eps, F(8, 3), F(5, 6)-eps),
        (3, F(4, 3), F(1), F(10, 3), F(7, 6)-eps)):
        assert b <= F(a, 3)
        assert r+b+1 <= geo
        assert r+min(0, b-2*u) > 0
    for a in (1, 2, 3):
        r, b = F(4, 3), F(a, 3)
        assert r+b-2*(F(a+1, 6)-eps) > 1
        b = F(4*a, 3)
        assert r+b-2*(F(2*(a+1), 3)-eps) > 0
        if a > 1:
            assert (r+b+1)/(a-1) == (F(5) if a == 2 else F(19, 6))
    assert F(4, 3)+2*F(1, 6)+1 == F(8, 3)
    assert F(3, 4)+1-2 == F(-1, 4)
    assert F(4, 3)+F(2, 3)+1-4 == -1
    print("Powers        tube, wall, box, mixed and Hilbert exponents OK")


def controls():
    # Deterministic normalization tests only. No interacting Wilson data here.
    overlap = [1/math.tanh(math.pi*i/32) for i in (1, 3)]
    aff = 4*math.prod(overlap)/sum(overlap)**2
    assert 0.75 < aff < 0.8 and aff**3 < aff
    assert F(2**6, 3**3) == F(64, 27)
    sizes = (16, 64, 256, 1024, 4096, 16384)
    gaps = [2*math.asinh(math.sin(math.pi/L)) for L in sizes]
    assert gaps[-1]*sizes[-1] < 2*math.pi
    near(gaps[-1]*sizes[-1], 2*math.pi, 1.e-7)
    assert gaps[-1]*16 < 0.01
    for i in range(1, 22):
        x, y = F(i, 32), F(i+1, 32)
        p, q = F(3), F(5)
        v = [p*x**t+q*y**t for t in (1, 2, 3)]
        assert v[0]*v[2]-v[1]**2 == p*q*x*y*(x-y)**2 > 0
    assert 2-40*F(1, 20) == 0
    for L in sizes:
        for k in (2*math.pi/L, math.pi/2):
            t = np.arange(L)
            near(np.sin(k*t)**2+np.cos(k*t)**2, 1.)
        assert 4*math.sin(math.pi/L)**2 < 1/math.log(L)
    near(8*math.sin(math.pi/4)**2, 4.)
    for slow, fast in ((1.e-8, 4.), (0.125, 1.), (0.04, 0.04)):
        for v in (0., 0.3, 2.):
            def mean(t):
                p, q = math.exp(-2*t*slow), 3*math.exp(-2*t*fast)
                return (slow*p+fast*q)/(p+q)
            h = 1.e-5
            derivative = (mean(v+h)-mean(v-h))/(2*h)
            var = (mean(v)-slow)*(fast-mean(v))
            near(derivative, -2*var, 5.e-9)
    print(f"Controls      magnetic factors {aff:.9f}, {aff**3:.9f}, flux, heat slopes and UV OK")




def posterior():
    for M in (3, 5, 7, 11):
        raw = np.fromfunction(lambda i, j: ((i+2)*(j+1)+i*j) % 13 + 1, (M, M))
        w = raw@raw.T
        w /= w.sum()
        p = w.sum(1)
        report = np.fromfunction(lambda i, j: ((2*i+1)*(j+2)+i) % 17 + 1, (M, M+2))
        report /= report.sum(1, keepdims=True)
        mass = p[:, None]*report
        post = mass/mass.sum(0, keepdims=True)
        G = w/np.sqrt(np.outer(p, p))
        P = (post@mass.T)/np.sqrt(np.outer(p, p))
        for A in (G, P):
            near(A, A.T)
            spectrum = np.linalg.eigvalsh(A)
            assert spectrum[0] > -1.e-12 and spectrum[-1] <= 1.+1.e-12
        diff = abs(np.trace(P)-np.trace(G@P))
        bound = sum(w[i, j]/p[i]*abs((report[i]-report[j])@post[i])
                    for i, j in it.product(range(M), repeat=2))
        bound2 = sum(w[i, j]/p[i]*math.sqrt(h2(report[i], report[j]))
                     for i, j in it.product(range(M), repeat=2))
        assert diff <= bound+1e-13 and bound <= bound2+1e-13
        assert np.trace(G@P) <= np.trace(G)+1e-13
        delta = 1-(mass*post).sum()
        near(delta, 1-p@np.diag(P))

    # Most sensitive case for the three-sign convention: the whole label is
    # a free center orbit. Each sign flips together with the same physical bit.
    for v, r, z in it.product(range(8), repeat=3):
        assert ((v ^ z) ^ (r ^ z)) == (v ^ r)
    probs = np.zeros((8, 8), float)
    for label, sign in it.product(range(8), repeat=2):
        probs[sign, label ^ sign] += 1/64
    near(probs.sum(0), np.full(8, 1/8))
    centered = np.eye(8)-np.ones((8, 8))/8
    gram = centered.T@centered
    near(np.linalg.eigvalsh(gram), [0]+[1]*7)
    near(np.trace(gram), 8*(1-1/8))
    print("Posterior     trace comparison, all 512 center changes and conditional Gram OK")


def rank2(rows):
    pivots = {}
    for r in rows:
        while r:
            j = r.bit_length()-1
            if j not in pivots:
                pivots[j] = r
                break
            r ^= pivots[j]
    return len(pivots)


def skeleton():
    """Cohomology and actual elementary-face separation, including thick panels."""
    for L, thick in ((6, 0), (6, 1), (8, 0)):
        spacing = L//2
        vertices = list(it.product(range(L), repeat=4))
        axes = range(4)

        def step(x, mu):
            y = list(x)
            y[mu] = (y[mu]+1) % L
            return tuple(y)

        def in_wall(x, dims):
            return any((x[d] % spacing)+int(d in dims) <= thick for d in (1, 2, 3))

        def column(x, mu):
            # An unreported edge is in exactly one component, indexed by
            # the location of its spatial midpoint.
            return tuple((2*x[j]+int(j == mu))//(2*spacing) for j in (1, 2, 3))

        walls = {(x, mu) for x in vertices for mu in axes if in_wall(x, (mu,))}
        faces = []
        for x in vertices:
            for a, b in it.combinations(axes, 2):
                sides = ((x, a), (step(x, a), b), (step(x, b), a), (x, b))
                missing = {column(q, j) for q, j in sides if (q, j) not in walls}
                assert len(missing) <= 1
                faces.append((x, a, b, sides))
        for times in ((), (1, spacing+1)):
            edges = {edge: j for j, edge in enumerate(sorted(walls |
                     {(x, mu) for x in vertices for mu in (1, 2, 3) if x[0] in times}))}
            nodes = {node for x, mu in edges for node in (x, step(x, mu))}
            parent = {x: x for x in nodes}

            def root(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            for x, mu in edges:
                parent[root(x)] = root(step(x, mu))
            assert len({root(x) for x in nodes}) == 1
            rows = (sum(1 << edges[e] for e in sides) for x, a, b, sides in faces
                    if in_wall(x, (a, b)) or (x[0] in times and a != 0 and b != 0))
            assert len(edges)-len(nodes)+1-rank2(rows) == 4
    print("Skeleton      four flat signs before/after adding slices, face separation in 3 grids OK")


def records(law, first, second):
    vals1, vals2 = list(dict.fromkeys(first)), list(dict.fromkeys(second))
    a = {k: i for i, k in enumerate(vals1)}
    b = {k: i for i, k in enumerate(vals2)}
    out = np.zeros((len(a), len(b)))
    for p, x, y in zip(law, first, second):
        out[a[x], b[y]] += p
    return out


def rho_max(tab):
    a, b = tab.sum(1), tab.sum(0)
    vals = np.linalg.svd(tab/np.sqrt(np.outer(a, b)), compute_uv=False)
    near(vals[0], 1.)
    return vals[1] if len(vals) > 1 else 0.


def conditional_kernel(p, keys):
    equal = np.array([[x == y for y in keys] for x in keys])
    K = equal.astype(float)*p[None, :]
    K /= K.sum(1, keepdims=True)
    near(K@K, K)
    near(p@K, p)
    near(K*p[:, None], (K*p[:, None]).T)
    return K


def cylinder():
    """Enumerate a nontrivial two-column law, retaining both legs separately."""
    count = 0
    for noise, cross in it.product((0.002, 0.05, 0.16), (0.003, 0.11, 0.37)):
        omega = list(it.product(range(2), repeat=6))

        def bit(v, b):
            return b if v else 1-b

        def mass(z):
            e, w, x, y, u, v = z
            return (bit(e, 0.36)*bit(w, 0.45+0.09*e)*bit(x ^ w, cross) *
                    bit(y ^ w, 0.39-0.1*e) * bit(x ^ u, noise*(1+w/4)) *
                    bit(y ^ v, 0.09+0.11*e))

        p = np.array([mass(z) for z in omega])
        near(p.sum(), 1.)
        E, W, S0, S1, Z0, Z1 = [], [], [], [], [], []
        for e, w, x, y, u, v in omega:
            E.append(e)
            W.append((e, w))
            S0.append((e, x, y))
            S1.append((e, u, v))
            Z0.append(x ^ e)
            Z1.append(u ^ e)
        V, V1 = np.eye(2)[Z0], np.eye(2)[Z1]
        K, KW, A, B, AW, BW = [conditional_kernel(p, keys) for keys in
                                (E, W, S0, S1, list(zip(W, S0)), list(zip(W, S1)))]

        def agree(J):
            return np.sum(p[:, None]*V*(J@V))

        def joint_tv(J, H):
            return 0.5*np.sum(abs(J-H)*p[:, None])

        delta = 1-agree(K)
        err = np.sum(p[:, None]*(V-V1)**2)
        assert 1-agree(BW) <= err+1.e-13 and 1-agree(B) <= err+1.e-13
        r_wall, r_col = [], []
        for name, keys, one, other in ((r_wall, E, S0, W), (r_col, W, S0, S1)):
            for val in set(keys):
                ids = [i for i, x in enumerate(keys) if x == val]
                local = p[ids]/p[ids].sum()
                tab = records(local, [one[j] for j in ids], [other[j] for j in ids])
                r = rho_max(tab)
                if name is r_col:
                    axes = [rho_max(records(local, [one[j][k] for j in ids],
                                                  [other[j][k] for j in ids])) for k in (1, 2)]
                    near(r, max(axes))
                name.append((p[ids].sum(), r))
        for m, n in it.product((1, 2, 5), (1, 3, 7)):
            J0 = np.linalg.matrix_power(A@B@A, n)
            J1 = np.linalg.matrix_power(A@KW@A, m)
            J2 = np.linalg.matrix_power(AW@BW@AW, n)
            assert joint_tv(J0, K) >= delta-n*err-1.e-12
            horizontal = sum(a*r**(2*m) for a, r in r_wall)
            vertical = sum(a*r**(2*n) for a, r in r_col)
            assert agree(J1)-agree(K) <= horizontal+1.e-12
            assert agree(J2)-agree(KW) <= vertical+1.e-12
            assert delta <= min(horizontal, joint_tv(J1, K)) + \
                m*min(vertical, joint_tv(J2, KW)) + m*n*err + 1.e-12
            count += 1
    print(f"Columns       {count} exact finite alternating kernels, tensorization and TV bounds OK")




def entropy(records_in):
    law = {}
    for key, prob in records_in:
        law[key] = law.get(key, 0.)+prob
    near(sum(law.values()), 1.)
    return -sum(p*math.log(p) for p in law.values() if p > 0.)


def information():
    # Exact group and coset enumeration, one example of every possible
    # orbit size. Finite entropies are evaluated with floating logarithms.
    groups = []
    for mask in range(1, 256, 2):
        H = tuple(i for i in range(8) if (mask >> i) & 1)
        if all((i ^ j) in H for i in H for j in H):
            groups.append(H)
    assert len(groups) == 16
    orbits, bases = [], []
    for H in groups:
        cosets = [min(x ^ h for h in H) for x in range(8)]
        orbits.append(cosets)
        dual = [v for v in range(8) if all((h & v).bit_count() % 2 == 0 for h in H)]
        k = len(set(cosets)).bit_length()-1
        for base in it.combinations(dual, k):
            answers = [tuple((x & v).bit_count() % 2 for v in base) for x in range(8)]
            if len(set(answers)) == 1 << k:
                assert all((answers[x] == answers[y]) == (cosets[x] == cosets[y])
                           for x in range(8) for y in range(8))
                bases.append((base, answers))
                break
        assert len(bases) == len(orbits)
    M = sum(len(set(row)) for row in orbits)
    rows = []
    bill = 0.
    for o, H in enumerate(groups):
        cosets = orbits[o]
        basis, queries = bases[o]
        for label, s0, s1 in it.product(sorted(set(cosets)), range(8), range(8)):
            z0, z1 = cosets[label ^ s0], cosets[label ^ s1]
            delta = s0 ^ s1
            rep = queries.index(queries[delta])
            assert cosets[z1 ^ rep] == z0
            assert len(queries[delta]) == len(basis)
            bill += len(basis)/(64*M)
            # Separate reports E0 and E1 contain signs and a public bit.
            rows.append(((o, label), o, (o, z0), (o, z1), s0, s1, delta,
                         (s0, int(o < 8)), (s1, int(o % 3 == 0)), queries[delta]))
    assert len(rows) == M*64

    def H(*cols):
        return entropy((tuple(r[i] for i in cols), 1./len(rows)) for r in rows)

    def mutual(a, b, c=()):
        return H(*a, *c)+H(*b, *c)-H(*c)-H(*a, *b, *c)

    bits = math.log(2)
    near(bill*bits, H(0)-H(1))
    near(mutual((2,), (3,)), H(1))
    near(mutual((2,), (3,), (6,)), H(0))
    near(mutual((2, 4), (3, 5)), H(0))
    near(H(9, 3)-H(3), bill*bits)
    for E in ((4, 5), (7, 5), (7, 8)):
        common = mutual((0,), E)
        neutral = mutual((1,), E)
        near(mutual((2,), (3,), E), math.log(M)-common)
        near(H(0, *E)-H(1, *E), bill*bits-common+neutral)
    # Each partial sign disclosure reveals a coset, leaving a subgroup
    # acting invisibly. The conditional information is its orbit entropy.
    original = rows
    for subgroup in groups:
        rows = []
        for r in original:
            o, label = r[0]
            first = min(r[4] ^ z for z in subgroup)
            second = min(r[5] ^ z for z in subgroup)
            orbit = min(orbits[o][label ^ z] for z in subgroup)
            rows.append(r+((first, second), (o, orbit)))
        near(mutual((2,), (3,), (10,)), H(11))
    rows = original
    # Interactive reveal. The first public bit chooses whether the second
    # party is queried. The new information is paid just once.
    records_adapt = [r+((r[7], r[8] if r[7][1] else r[5]),) for r in rows]
    rows = records_adapt
    E = (7, 5)
    captured = mutual((0,), (10,), E)
    near(mutual((2,), (3,), E)-mutual((2,), (3,), (10,)), captured)
    for k in range(2, 7):
        for counts in it.product(range(4), repeat=k):
            size = sum(counts)
            if size == 0:
                continue
            p = [x/size for x in counts if x]
            h = -sum(x*math.log(x) for x in p)
            assert h+1.e-13 >= 2*bits*(1-sum(x*x for x in p))
    print(f"Information   {len(groups)} stabilizers, {M*64} sign tables, adaptive bits and half-bit bound OK")


def strip_topology():
    # Two full spatial slices connected only by three elementary curtains.
    # The open time interval leaves just the three spatial winding parities.
    for L, steps in ((4, 2), (5, 3), (6, 4)):
        vertices = list(it.product(range(steps+1), range(L), range(L), range(L)))

        def step(x, mu):
            y = list(x)
            y[mu] += 1
            if mu != 0:
                y[mu] %= L
            return tuple(y)

        def inside(x, axes):
            if 0 in axes and x[0] == steps:
                return False
            if 0 not in axes and x[0] in (0, steps):
                return True
            return sum(x[i] != 0 or i in axes for i in (1, 2, 3)) <= 1

        edges = {(x, i): 0 for x in vertices for i in range(4) if inside(x, (i,))}
        edges = {e: j for j, e in enumerate(edges)}
        nodes = {s for x, i in edges for s in (x, step(x, i))}
        faces = []
        for x in vertices:
            for i, j in it.combinations(range(4), 2):
                if inside(x, (i, j)):
                    sides = ((x, i), (step(x, i), j), (step(x, j), i), (x, j))
                    faces.append(sum(1 << edges[e] for e in sides))
        assert len(edges)-len(nodes)+1-rank2(faces) == 3
    print("Curtains      three spatial signs on each open two-slice complex OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use ordinary Python without -O")
    docs()
    spectral()
    clipping()
    half_turn()
    report_laws()
    temporal()
    pair_masks()
    geometry()
    annuli()
    packing()
    adaptive()
    powers()
    controls()
    posterior()
    skeleton()
    cylinder()
    information()
    strip_topology()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
