"""Deterministic finite tests of XD1–187. No Wilson chain is sampled."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
PAGES = ("CUTS", "REPORTS", "ADAPTIVE", "CROSS", "MULTI", "PATH",
         "CHARGE", "DLR", "CONTROLS", "MENU", "ROWS", "REFLECT", "LINES", "ONLINE")
EYE = np.eye(4, dtype=np.int64)
NORMALS = list(EYE) + [EYE[i] + sign*EYE[j]
                       for i, j in combinations(range(4), 2)
                       for sign in (1, -1)]


def documents():
    tags = []
    links = 0
    for name in (*PAGES, "README"):
        source = (HERE / (name + ".md")).read_text()
        tags.extend(map(int, re.findall(r"\\tag\{XD(\d+)\}", source)))
        assert source.count(r"\[") == source.count(r"\]")
        assert source.count(r"\(") == source.count(r"\)")
        assert source.count("{") == source.count("}")
        assert source.count(r"\begin{") == source.count(r"\end{")
        for target in re.findall(r"\]\(([^()\s]+\.(?:md|lean|py))\)", source):
            assert (HERE / target).is_file(), (name, target)
            links += 1
    assert tags == list(range(1, 188)), tags
    print(f"XD1–187   {len(tags)} consecutive tags, {links} local links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Cached Mathlib is required for --lean")
    source = HERE / "Audit.lean"
    proof = source.read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe)\b", proof)
    out = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(out.stdout, end="")
    out.check_returncode()
    axioms = dict(re.findall(
        r"'Diagonal176\.(\w+)' depends on axioms: \[([^\]]+)\]", out.stdout))
    for name in re.findall(r"'Diagonal176\.(\w+)' does not depend on any axioms",
                           out.stdout):
        axioms[name] = ""
    statements = re.findall(r"^theorem (\w+)", proof, re.M)
    assert len(axioms) == len(statements) == 125 and set(axioms) == set(statements)
    assert all(not s or set(s.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for s in axioms.values())
    print(f"Lean   {len(statements)} scalar proofs, warningAsError, axioms checked OK")


def close(x, y, tol=1.e-11):
    assert np.allclose(x, y, atol=tol, rtol=tol), (x, y)


def dist(t, l):
    return np.minimum(t % l, (-t) % l)


def geometry():
    assert len({tuple(row) for row in NORMALS}) == 16
    for l in (8, 12):
        x = np.indices((l,)*4).reshape(4, -1).T
        cuts = [x @ d % l for d in NORMALS]
        for i, d in enumerate(NORMALS):
            # A center sheet is flat, carries the indicated holonomy and
            # can be moved away from the observed band.
            h = (x @ d-l//2)//l
            power = np.stack([(((x+e) @ d-l//2)//l-h) % 2 for e in EYE])
            power = power.reshape((4,)+(l,)*4)
            for mu, nu in combinations(range(4), 2):
                loop = (power[mu]+np.roll(power[nu], -1, mu)
                        -np.roll(power[mu], -1, nu)-power[nu])
                assert not (loop % 2).any()
            for mu in range(4):
                assert ((power[mu].sum(axis=mu) % 2) == d[mu] % 2).all()
                inside = (dist(cuts[i], l) <= 1) & (dist(cuts[i]+d[mu], l) <= 1)
                assert not power[mu].reshape(-1)[inside].any()
        det2 = 0
        for i, j in combinations(range(16), 2):
            d, e = NORMALS[i], NORMALS[j]
            minors = {abs(int(d[m]*e[n]-d[n]*e[m]))
                      for m, n in combinations(range(4), 2)}-{0}
            assert minors and minors <= {1, 2}
            count = np.bincount(l*cuts[i]+cuts[j], minlength=l*l)
            assert count.max() <= 2*l*l
            if 1 not in minors:
                det2 += 1
                assert set(count) == {0, 2*l*l}
            else:
                assert set(count) == {l*l}
        assert det2 == 6
        # Original positive-edge starting points per face, 6 faces/site,
        # 6 incident faces per edge, 18 off-diagonal occurrences.
        edge_faces = Counter()
        for p in product(range(l), repeat=4):
            for mu, nu in combinations(range(4), 2):
                edges = [(p, mu), (tuple((p+EYE[mu]) % l), nu),
                         (tuple((p+EYE[nu]) % l), mu), (p, nu)]
                assert len(set(edges)) == 4
                edge_faces.update(edges)
        assert len(edge_faces) == 4*l**4 and set(edge_faces.values()) == {6}
        assert 3*max(edge_faces.values()) == 18
        # Diagonal lift, periods (L,L),(0,2L), parity on layers.
        for sign in (1, -1):
            lifted = set()
            for i, j in product(range(l), repeat=2):
                u, v = i+sign*j, sign*j-i
                v = (v-l*(u//l)) % (2*l)
                lifted.add((u % l, v))
            assert lifted == {(u, v) for u in range(l) for v in range(2*l)
                              if (u-v) % 2 == 0}
            assert all(((u+l) % l, (v+l) % (2*l)) in lifted for u, v in lifted)
        # XD97 gives a Wilson path of every nonzero horizontal parity.
        for charge in range(1, 8):
            axes = [k+1 for k in range(3) if charge >> k & 1]
            if len(axes) == 3:
                e = EYE[1]-EYE[2]
                path = [1, 2]*l+[3]*l
            else:
                e = EYE[next(k for k in (1, 2, 3) if k not in axes)]
                path = [k for k in axes for _ in range(l)]
            steps = np.cumsum(EYE[path], axis=0)
            assert (dist(steps @ e, l) <= 1).all()
            assert (steps[:, 0] == 0).all() and (steps[-1] % l == 0).all()
            assert sum((steps[-1, k]//l % 2) << (k-1) for k in (1, 2, 3)) == charge
    for steps in range(1, 129):
        l = 131072 + 8*steps
        nb = 8*(l//(32*steps))
        assert l <= 8*steps*nb <= 2*l
        for d in NORMALS:
            t = np.array([(2*i-1)*nb for i in range(1, steps+1)])
            shifts = t[:, None]*d // (2*int(d @ d))
            assert not (shifts % 2).any()
            assert (2*(shifts @ d) == t).all()
            assert l//(64*steps) <= nb//8
    print("XD2–9,15,39,50,97   16 normals, 120 pairs, 6 faces/site, 7 windings OK")


def capacities():
    for l in (6, 8, 10):
        grid = np.indices((l,)*4)
        for t in range(1, 6):
            score = np.sin((grid*np.array([3, 5, 7, 11])[:, None, None, None, None]
                            ).sum(axis=0)*t)**2
            blocks = score.reshape((l//2, 2)*4).max(axis=(1, 3, 5, 7))
            flat = blocks
            for axis in range(4):
                flat = flat.repeat(2, axis)
            assert (flat >= score).all()
            assert np.mean(flat**2) <= 16*np.mean(score**2)+1.e-12
            for phase in product((0, 1), repeat=4):
                residue = tuple(slice(x, None, 2) for x in phase)
                close(np.mean(flat[residue]**2), np.mean(flat**2))
            for axis in range(4):
                a = np.mean((np.roll(blocks, 1, axis)-blocks)**2)
                b = np.mean((np.roll(score, 1, axis)-score)**2)
                assert a <= 64*b+1.e-12
    for r in (16, 37, 72):
        for w in (1, 2, 5):
            if math.log(r/w) < 1:
                continue
            d = math.log(r/w)
            phi = np.log(r/np.maximum(np.arange(r+1), w))/d
            line = np.abs(np.arange(-r, r+1))
            table = phi[np.maximum.outer(line, line)]
            energy = lambda v: sum(np.sum((np.roll(v, 1, a)-v)**2) for a in (0, 1))
            shell = np.sum((8*np.arange(r)+4)*np.diff(phi)**2)
            close(energy(table), shell)
            assert energy(table)*d <= 24
            other = np.roll(table, 3, axis=1)
            assert energy(np.maximum(table, other)) <= energy(table)+energy(other)+1.e-10
    print("XD30–32,39–41   16 residue classes, cell max and annular energy OK")

def tensor_steps():
    # Expand the original one-circle integral for non-symmetric report
    # insertions, including a cyclic tensor closure and an optional seam.
    checks = 0
    w = np.array([[.82, .18], [.18, .82]])
    rot = np.array([[0., 1.], [1., 0.]])
    for main in (0, 1):
        rj = np.eye(2)[main]
        sj = rj+(1-rj)/8
        k = sj[:, None]*w*sj
        vals, vecs = np.linalg.eigh(k)
        root, u = vals[-1], abs(vecs[:, -1])
        assert root >= .5 and vals[0] <= root/2
        close(k @ u, root*u)
        for q in (1, 2, 3):
            states = np.array(list(product((0, 1), repeat=q)))
            flat = np.arange(2**q)
            # Rows/columns ordered as product((0,1), repeat=q).
            unmarked, axis, margin, uu, end = np.ones((1, 1)), 1, 1, 1, 1
            for _ in range(q):
                unmarked = np.kron(unmarked, k/root)
                axis = np.kron(axis, w)
                margin = np.kron(margin, sj)
                uu = np.kron(uu, u)
                end = np.kron(end, rj)
            close(unmarked @ uu, uu)
            assert np.linalg.eigvalsh(unmarked)[-2] <= .5
            a, b = np.meshgrid(flat, flat, indexing="ij")
            score = np.sin(1.3*a+4.7*b+.4*a*b)
            assert np.linalg.norm(score-score.T) > .1
            joint = uu[:, None]*unmarked*uu
            close(joint.sum(axis=0), uu**2)
            close(joint.sum(axis=1), uu**2)
            avg = np.sum(joint*score)
            centered = score-avg
            var = np.sum(joint*centered**2)
            for theta in (-1/64, -1/128, 1/128, 1/64):
                tilt = np.exp(theta*centered)
                op = unmarked*tilt
                perturb = op-unmarked
                assert np.linalg.norm(perturb, 2) <= 4*abs(theta)
                assert abs(uu @ perturb @ uu) <= theta**2*var+1.e-12
                for side in (perturb, perturb.T):
                    assert np.linalg.norm(side @ uu) <= 2*abs(theta)*math.sqrt(var)
                assert np.linalg.norm(op, 2) <= math.exp(17*theta**2*var)+1.e-12
                for twist in (False, True):
                    gaps = [np.linalg.matrix_power(w, l+2) for l in range(q)]
                    if twist:
                        gaps[-1] = gaps[-1] @ rot
                    bridge = np.ones_like(axis)
                    for l in range(q):
                        bridge *= gaps[l][states[:, None, l],
                                          states[None, :, (l+1) % q]]
                    trace_norm = np.linalg.svd(bridge, compute_uv=False).sum()
                    close(trace_norm, math.prod(np.trace(np.linalg.matrix_power(w, l+2))
                                               for l in range(q)))
                    for repeats in (2, 3):
                        # Sum over all q*(repeats+1) actual cut labels.
                        result = plain = 0.
                        for seq in product(flat, repeat=repeats+1):
                            mass = bridge[seq[-1], seq[0]]
                            for i in range(repeats):
                                mass *= axis[seq[i], seq[i+1]]
                            plain += mass
                            if end[seq[0]] and end[seq[-1]]:
                                penalty = math.prod(margin[p]**2 for p in seq[1:-1])
                                result += mass*penalty*math.prod(
                                    tilt[seq[i], seq[i+1]] for i in range(repeats))
                        length = q*repeats+sum(range(2, q+2))
                        close(plain, np.trace(np.linalg.matrix_power(w, length)
                                              @ (rot if twist else np.eye(2))))
                        block = np.linalg.matrix_power(op, repeats)*root**(q*repeats)
                        close(result, np.trace((end[:, None]*block*end) @ bridge))
                        assert result <= (root**(q*repeats)*trace_norm
                                          * math.exp(17*repeats*theta**2*var))+1.e-10
                        checks += 1
    assert F(1, 128)-F(17, 128**2)-F(1, 512) >= F(1, 256)
    print(f"XD16–22,61–65,89   {checks} cyclic tensor integrals and tilted norms OK")


def h2(a, b):
    return float(np.sum((np.sqrt(a)-np.sqrt(b))**2))


def tv(a, b):
    return float(np.abs(a-b).sum()/2)


def posterior():
    for p, q in product(range(16), repeat=2):
        a = np.array([p, 15-p])/15
        b = np.array([q, 15-q])/15
        score = np.divide(a-b, a+b, out=np.zeros_like(a), where=(a+b) != 0)
        triangular = (a-b) @ score
        close(triangular, (a+b) @ score**2)
        assert tv(a, b)**2 <= h2(a, b)+1.e-12
        assert h2(a, b) <= triangular+1.e-12 <= 2*h2(a, b)+2.e-12
    for n in range(3, 10):
        a = np.arange(n)[:, None]
        b = np.arange(2*n+1)[None, :]
        joint = ((3*a+7*b+5*a*b+2) % 19+1).astype(float)
        joint /= joint.sum()
        p = joint.sum(axis=1)
        rows = joint/p[:, None]
        post = joint/joint.sum(axis=0)
        jj = joint @ post.T
        close(jj.sum(axis=0), p)
        close(jj, jj.T)
        unit = np.sqrt(rows)
        cond = post.T @ unit
        err = np.sum(joint[:, :, None]*(unit[:, None, :]-cond)**2)
        pair = tri = mean_score = anti = 0.
        for j, k in product(range(n), repeat=2):
            kj = rows[k]-rows[j]
            f = kj/(rows[k]+rows[j])
            pair += jj[j, k]*h2(rows[j], rows[k])
            tri += jj[j, k]*(kj @ f)
            mean_score -= jj[j, k]*(rows[j] @ f)
            anti += (joint[j]*post[k]) @ f
        close(2*err, pair)
        close(2*mean_score, tri)
        close(anti, 0.)
    # Deterministic information-greedy selection on a full binary alphabet.
    total_changes = 0
    for n in range(5, 13):
        y = np.array(list(product((0, 1), repeat=6)))
        raw = np.array([3+((i+2)*np.arange(len(y))+i*i+11) % 31 for i in range(n)])
        raw = raw.astype(float)
        raw /= raw.sum(axis=1, keepdims=True)
        p = np.arange(n)+n
        p = p/p.sum()

        def measure(features):
            _, idx = np.unique(np.asarray(features).T, axis=0, return_inverse=True)
            law = np.stack([np.bincount(idx, weights=row) for row in raw])
            mix = p @ law
            info = float(p @ np.sum(law*np.log(law/mix), axis=1))
            d = np.linalg.norm(np.sqrt(law[:, None, :])-np.sqrt(law[None, :, :]), axis=2)
            return info, d

        features = list(y.T)+[(y[:, i]+y[:, j]) % 2 for i, j in combinations(range(6), 2)]
        tests = [measure([f])[1] for f in features]
        target = np.maximum.reduce(tests)
        eta = .02
        selected = [np.zeros(len(y), dtype=int)]
        info, now = measure(selected)
        while np.max(target-now) > eta+1.e-12:
            j, k = np.unravel_index(np.argmax(target-now), now.shape)
            index = np.argmax([gap[j, k] for gap in tests])
            selected.append(features[index])
            ni, nn = measure(selected)
            assert ni-info >= min(p)*eta**2/2-1.e-12
            assert ni <= math.log(n)+1.e-12
            assert len(selected) <= len(tests)+1
            total_changes += 1
            info, now = ni, nn
        assert np.all(target <= now+eta+1.e-12)
    print(f"XD14,24–29,35–38   256 binary pairs, 7 posteriors, {total_changes} strict gains OK")


def center():
    # Three binary shifts in the exact 20-letter example.
    labels = [(0, p, z) for p, z in product(range(2), repeat=2)]
    labels += [(1, u, j) for u in (1, 2, 4, 7) for j in range(8) if j < (j ^ u)]

    def shift(i, v):
        a, u, j = labels[i]
        if not a:
            y = j ^ (v.bit_count() % 2)
        else:
            y = min(j ^ v, j ^ v ^ u)
        return labels.index((a, u, y))

    assert len(labels) == 20
    shifts = [np.array([shift(i, v) for i in range(20)]) for v in range(8)]
    for i, j in product(range(8), repeat=2):
        close(shifts[i][shifts[j]], shifts[i ^ j])
    fixes = [int((s == np.arange(20)).sum()) for s in shifts]
    assert fixes == [20]+[4]*7
    counts = [sum(((-1)**((u & k).bit_count()))*fixes[u] for u in range(8))//8
              for k in range(8)]
    assert counts == [6]+[2]*7
    for axes in ((1, 2, 4), (3, 5, 6)):
        parity = [j for j in range(20)
                  if shifts[axes[0]][j] == shifts[axes[1]][j]
                  == shifts[axes[2]][j] != j]
        assert parity == (list(range(4)) if axes[0] == 1 else [])
    w = np.eye(20)/20
    for j in (0, 2):
        w[j:j+2, j:j+2] = 1/40
    assert np.linalg.eigvalsh(w).min() >= -1.e-13
    close(w.sum(axis=0), np.full(20, 1/20))
    close(w.sum()-np.trace(w), .1)
    # Enumerate all subgroups and all masks of failed directions.
    groups = [set(x for x in range(8) if (mask >> x) & 1)
              for mask in range(1, 256, 2)]
    groups = [s for s in groups if all((i ^ j) in s for i, j in product(s, repeat=2))]
    assert len(groups) == 16
    for sub, axes, mask in product(groups, ((1, 2, 4), (3, 5, 6)), range(8)):
        allowed = [j for j in range(8) if j not in sub and
                   all((mask >> i) & 1 or (j ^ u) in sub for i, u in enumerate(axes))]
        if mask < 7:
            assert len(allowed) <= len(sub)
        if not mask and allowed:
            assert axes == (1, 2, 4) and sub == {0, 3, 5, 6}
    print("XD51–60,112–114   group, 7 characters, sharp 1/10, 16 subgroups OK")

def graph_matchings():
    n = 5
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        adjacency = [set() for _ in range(n)]
        for i, (a, b) in enumerate(pairs):
            if mask >> i & 1:
                adjacency[a].add(b)
                adjacency[b].add(a)
        unused = set(range(n))
        while unused:
            start = min(unused)
            todo, parent = [start], {start: None}
            for vertex in todo:
                for other in sorted(adjacency[vertex]):
                    if other not in parent:
                        parent[other] = vertex
                        todo.append(other)
            unused.difference_update(todo)
            left = set(todo)
            matching = []
            for node in reversed(todo):
                children = [v for v in left if parent[v] == node]
                if len(children) % 2:
                    children.append(node)
                matching.extend(zip(children[::2], children[1::2]))
                left.difference_update(children)
            assert len(left) <= 1 and 2*len(matching) >= len(todo)-1
            for i, j in matching:
                assert j in adjacency[i] or adjacency[i] & adjacency[j]
    for x in np.r_[np.linspace(0, 2, 401), 3., 10., 100., 1000.]:
        t = math.exp(-x)
        assert (1-t)**2+x*t*t <= 1-t+1.e-14
        assert (1+x)*t*t <= 1+1.e-14
    print("XD72,79–81   all 1,024 labeled graphs on five vertices and smooth loss OK")


def partition(labels, p):
    _, idx = np.unique(labels, return_inverse=True)
    f = np.eye(idx.max()+1)[idx]
    prior = p @ f
    kernel = f @ ((f.T*p)/prior[:, None])
    close(p @ kernel, p)
    close(kernel @ kernel, kernel)
    return f, prior, kernel


def rank_dlr():
    # All finite steps use nonuniform exact weights on the field, then a
    # symmetric similarity for semigroup and Hilbert-space tests.
    checks = 0
    for n in (6, 9, 13, 19):
        grid = np.arange(n)
        p = 1+((grid*grid+3*grid+7) % 13)
        p = p/p.sum()
        sq = np.sqrt(p)
        ones = np.ones((n, n))*p
        a = grid[:, None]
        b = grid[None, :]
        # Symmetric jump conductances, detailed balance with p.
        conductance = (1+((a+b+5*a*b) % 13)).astype(float)/n**2
        h = np.diag(conductance.sum(axis=1))-conductance
        h = h/sq[:, None]/sq
        val, vec = np.linalg.eigh(h)
        assert val[0] > -1.e-10 and val[1] > 0
        val[0] = 0.
        z = np.stack((np.cos(grid), np.sin(grid), (-1.)**grid), axis=1)/math.sqrt(2)
        sigma = z.T @ (p[:, None]*z)
        bz = np.sum(sigma**2)
        close(bz, np.sum(np.outer(p, p)*(z @ z.T)**2))
        for t in (.002, .1, .7, 1.6, 9.):
            half = (vec*np.exp(-.5*t*val)) @ vec.T
            ph = half*sq/sq[:, None]
            ps = ph @ ph
            close(p @ ps, p)
            close(p[:, None]*ps, (p[:, None]*ps).T)
            assert ps.min() > -1.e-12
            for nclass in (2, 3, n-1):
                labels = grid % nclass
                f, prior, kf = partition(labels, p)
                w = f.T @ (p[:, None]*ps) @ f
                w2 = (ph @ f).T @ (p[:, None]*(ph @ f))
                close(w, w2)
                close(w.sum(axis=0), prior)
                close(np.sum((ps @ f)*f*p[:, None]), np.trace(w))
                for j, k in combinations(range(nclass), 2):
                    assert 2*w[j, k] <= (prior[j]+prior[k])/2+1.e-12
                # XD83-84, with a square-root row embedding.
                data = np.abs(np.sin(grid[:, None]*np.arange(1, 6)+.7))+.1
                data /= data.sum(axis=1, keepdims=True)
                rows = (f.T @ (p[:, None]*data))/prior[:, None]
                v = np.sqrt(rows)
                vraw = f @ v
                gram = (v.T*prior) @ v
                roots = np.linalg.eigvalsh(gram)[::-1]
                close(roots.sum(), 1.)
                loss = np.sum(vraw*(vraw-ps @ vraw)*p[:, None])
                close(2*loss, np.sum(w*(2-2*v @ v.T)))
                for eta in (.001, .25, 1., 3.):
                    rank = (val <= eta/t).sum()
                    rhs = max(0., 1-loss/(-math.expm1(-eta)))
                    assert sum(roots[:rank]) >= rhs-1.e-11
                    assert rank*np.sum(gram**2) >= rhs**2-1.e-11
                # XD115–120. The compression uses normalized indicator columns.
                indicator = sq[:, None]*f/np.sqrt(prior)
                compressed = indicator.T @ (half @ half) @ indicator
                close(np.trace(compressed), np.sum(np.diag(w)/prior))
                means = kf @ z
                op = (sq[:, None]*means) @ (sq[:, None]*means).T
                proj = indicator.T @ op @ indicator
                observed = np.trace(compressed @ proj)
                close(observed, np.sum((half @ (sq[:, None]*means))**2))
                assert np.sum(proj**2) <= bz+1.e-11
                assert observed**2 <= bz*np.trace(compressed)+1.e-11
                for m in (2, 3, 4, n):
                    # E has no geometric assumptions in XD106–109.
                    obs, marginal, ke = partition((grid*grid+grid//2) % m, p)
                    posterior = ke @ f
                    collision = np.sum(p[:, None]*posterior**2)
                    lost = np.sum(p[:, None]*(f-posterior)**2)
                    close(1-collision, lost)
                    for insert in (ke, ps):
                        target = 1-np.sum((insert @ f)*f*p[:, None])
                        distance = tv(p[:, None]*kf, p[:, None]*(kf @ insert @ kf))
                        close(target, distance)
                        for err in (.001, .05):
                            approx = (1-err)*kf+err*ones
                            moved = tv(p[:, None]*approx,
                                       p[:, None]*(approx @ insert @ approx))
                            assert abs(moved-distance) <= 3*tv(
                                p[:, None]*approx, p[:, None]*kf)+1.e-11
                    root = (vec*np.sqrt(-np.expm1(-t*val))) @ vec.T
                    eproj = sq[:, None]*ke/sq
                    op_bound = np.linalg.norm(root @ eproj, 2)
                    assert math.sqrt(max(0., 1-np.trace(w))) <= (
                        math.sqrt(max(0., lost))+op_bound+1.e-11)
                    # XD141–147 with the exact projection norm (G trivial).
                    mu = (f.T @ (p[:, None]*obs))/prior[:, None]
                    nu = (f.T @ (p[:, None]*(ps @ obs)))/prior[:, None]
                    gaps = np.sum(abs(mu-nu), axis=1)/2
                    outflow = np.maximum(0., prior-np.diag(w))
                    assert np.all(prior*gaps <= op_bound*np.sqrt(outflow)/2+1.e-11)
                    contrast = np.divide(mu-nu, mu+nu, out=np.zeros_like(mu),
                                         where=mu+nu != 0)
                    variance = contrast**2 @ marginal-(contrast @ marginal)**2
                    tri = np.sum((mu-nu)*contrast, axis=1)
                    assert np.all((prior*tri)**2 <= (
                        op_bound**2*variance*outflow)+1.e-11)
                    joint = np.einsum("u,ui,uj,uk->ijk", p, f, ps @ f, obs)
                    close(joint.sum(axis=0), prior[:, None]*nu)
                    xi = joint/w[:, :, None]
                    endgap = ((np.sqrt(xi)-np.sqrt(mu[None, :, :]))**2).sum(axis=2)
                    singleton = ((np.sqrt(nu)-np.sqrt(mu))**2).sum(axis=1)
                    assert np.all(prior*singleton <= (w*endgap).sum(axis=0)+1.e-11)
                    # Cauchy path of XD120 with G trivial.
                    y = ke @ z
                    y2 = np.sum(p[:, None]*y**2)
                    cross = np.sum(p[:, None]*y*means)
                    assert max(0., abs(cross)-op_bound)**4 <= (
                        y2**2*bz*np.trace(compressed)+1.e-11)
                    checks += 1
    print(f"XD56,81–85,93–96,104–120,141–147   {checks} DLR, rank and row tests OK")


def flux_projection():
    # Use every wrapped line in a full finite 4-torus and exact integer mod L.
    l = 16
    xyz = np.indices((l,)*3).reshape(3, -1).T
    times = np.arange(l)[:, None]
    cuts = [(times*d[0]+(xyz @ d[1:])[None, :]) % l for d in NORMALS]
    checked = 0
    for i, j in combinations(range(16), 2):
        d, e = NORMALS[i], NORMALS[j]
        for width in (0, 1):
            u, v = (3*i+1) % l, (5*j+3) % l
            unsupported = (dist(cuts[i]-u, l) <= width) & (dist(cuts[j]-v, l) <= width)
            bases = unsupported.any(axis=0)
            assert not bases.all()
            if d[0] == e[0] == 0:
                row, h, w = d[1:], u, width
            else:
                row = e[0]*d[1:]-d[0]*e[1:]
                h, w = e[0]*u-d[0]*v, 2*width
            assert 0 < max(abs(row)) <= 2
            assert np.all(dist(xyz[bases] @ row-h, l) <= w)
            assert bases.sum() <= 2*(2*w+1)*l*l
            # Add a closed current of unit flux along an unused line.
            r = np.nonzero(~bases)[0][0]
            change = np.zeros_like(unsupported, dtype=np.int8)
            change[:, r] = 1
            assert not change[unsupported].any()
            assert not (change-np.roll(change, 1, axis=0)).any()
            assert (change.sum(axis=1) == 1).all()
            checked += 1
    print(f"XD125–127   {checked} full-circle support tests, hidden flux verified OK")


def controls():
    for n in (4, 8, 18, 30):
        lam = math.log(n)
        fast = lam**(4/3)
        p = np.ones((n, n))/n
        s = np.diag([1.]*(n//2)+[-1.]*(n//2))
        eye = np.eye(n)
        kernel = lambda t: p+math.exp(-t*fast)*(eye-p)
        for b in (.07, .2, .35, .6):
            a, c = math.exp(-b*fast), math.exp(-(1-b)*fast)
            close(kernel(b) @ kernel(1-b), kernel(1))
            actual = np.trace(s @ kernel(b) @ s @ kernel(1-b))/np.trace(kernel(1))
            close(actual, (a+c+(n-2)*a*c)/(1+(n-1)*a*c))
    for lam, t in product((2., 10., 27., 64., 256., 1.e4), (.1, .3, 1., 2.)):
        assert 2*lam-t*lam**(4/3) <= 27/(16*t**3)+1.e-12
    for v in (F(1, 2), F(1, 3), F(7, 8)):
        k = [1+3*v**j for j in (1, 2, 3)]
        assert k[0]*k[2]-k[1]**2 == 3*v*(1-v)**2 > 0
    assert (F(4, 3))**3 == F(64, 27)
    for x in (1, 4, 128):
        spacing = 1.e-5
        energy = 2*math.asinh(math.sin(math.pi*spacing/x))/spacing
        close(x*energy, 2*math.pi, 1.e-8)
        close(energy, 2*math.pi/x, 1.e-8)
    uv = [4*math.sin(math.pi/l)**2*math.log(l) for l in (64, 128, 256, 512)]
    assert all(y < x for x, y in zip(uv, uv[1:]))
    print("XD121–132   short-time trace, parity correlation, Maxwell and UV units OK")



def menus():
    # XD133–140 on genuinely nonuniform label laws. A second uniform
    # table is obtained by the explicit maximal coupling of each endpoint.
    tested = 0
    for m in range(3, 14):
        base = np.arange(m)
        p = (m+(base**2+2*base+1) % 7).astype(float)
        p /= p.sum()
        u = np.ones(m)/m
        lost = (p-u).clip(min=0.)
        gained = (u-p).clip(min=0.)
        common = np.diag(np.minimum(u, p))
        if lost.sum() > 1.e-14:
            common += np.outer(lost, gained)/lost.sum()
        cond = common/p[:, None]
        close(common.sum(axis=0), u)
        close(cond.sum(axis=1), np.ones(m))
        true = .4*np.diag(p)+.6*np.outer(p, p)
        uniform = cond.T @ true @ cond
        close(uniform.sum(axis=0), u)
        assert tv(true, uniform) <= 2*tv(p, u)+1.e-12
        f = np.stack([np.sin(.7*base), np.cos(.13*base), (base % 3)/3], axis=1)
        positions = np.repeat(f, 3, axis=0)
        mass = np.repeat(p/3, 3)
        positions[1::3, 1] += .03
        positions[2::3, 1] -= .03
        posdist = np.abs(positions[:, None, :]-positions).max(axis=2)
        d = np.abs(f[:, None, :]-f).max(axis=2)
        difference = np.abs(positions-np.repeat(f, 3, axis=0)).max(axis=1)
        avar = mass @ difference**2
        for t in (.05, .15, .25, .5, 1., 1.7):
            collision = np.outer(mass, mass)[posdist <= t].sum()
            pgood = (mass*(difference <= t/4)).reshape(m, 3).sum(axis=1)
            r = np.minimum(pgood, u)
            eps = 1-r.sum()
            near = (d <= t/2) & ~np.eye(m, dtype=bool)
            assert np.outer(r, r)[near].sum() <= collision-(1-eps)**2/m+1.e-11
            trim = uniform*np.outer(m*r, m*r)
            assert uniform.sum()-trim.sum() <= 2*eps+1.e-11
            assert (trim <= m*np.outer(r, r)+1.e-11).all()
            assert uniform[near].sum() <= m*collision-1+4*eps+1.e-11
            assert true[near].sum() <= m*collision-1+64*avar/t**2+6*tv(p, u)+1.e-10
            tested += 1
    print(f"XD133–140   {tested} independent collisions, endpoint coupling and trimming OK")



def reflection():
    checked = 0
    for length in (8, 12, 20):
        for n in (3, 5, 7):
            # A finite positive transfer, two internal states at each momentum.
            shift = np.roll(np.eye(n), 1, axis=1)
            transition = .61*np.eye(n)+.15*(shift+shift.T)+.09*np.ones((n, n))/n
            w = np.kron(transition, np.array([[.88, .12], [.12, .88]]))
            z = np.trace(np.linalg.matrix_power(w, length))
            half = np.linalg.matrix_power(w, length//2)
            p0 = np.kron(np.ones((n, n))/n, np.eye(2))
            tail = np.trace((np.eye(2*n)-p0) @ half)
            upper = np.linalg.norm(half, 2)
            for k in range(1, 6):
                y = np.cos(np.arange(2*n)*k*1.31)+np.arange(2*n) % 2
                y -= np.diag(np.linalg.matrix_power(w, length)) @ y/z
                raw = np.diag(y)
                sp = np.diag(p0 @ y)

                def correlation(a, b, j):
                    return np.trace(a @ np.linalg.matrix_power(w, j)
                                    @ b @ np.linalg.matrix_power(w, length-j))/z

                r = correlation(raw, raw, length//2)
                table = [correlation(sp, sp, j) for j in range(length)]
                rp = table[length//2]
                assert rp >= -1.e-12 and rp <= min(table)+1.e-12
                assert rp <= r+1.e-12
                assert r-rp <= 2*tail*upper*max(abs(y))**2/z+1.e-12
                close(rp, np.mean([correlation(raw, np.diag(np.roll(y, 2*j)), length//2)
                                   for j in range(n)]))
                assert rp <= np.mean(table)+1.e-12 <= correlation(raw, raw, 0)+1.e-10
                checked += 1
    print(f"XD148–158   {checked} positive circles, reflected minima and momentum tails OK")


def lines():
    packed = 0
    for l in (8, 16, 64, 128):
        for charge in range(1, 8):
            axes = [k+1 for k in range(3) if charge >> k & 1]
            paths = ([[1, 2]*l, [3]*l] if len(axes) == 3
                     else [[k]*l for k in axes])
            used = set()
            for path in paths:
                point = np.zeros(4, dtype=int)
                chosen = 0
                faces = set()
                for axis in path:
                    assert (tuple(point), axis) not in used
                    used.add((tuple(point), axis))
                    incident = {(tuple((point-off*EYE[h]) % l), tuple(sorted((h, axis))))
                                for h in range(4) if h != axis for off in (0, 1)}
                    assert len(incident) == 6
                    if not faces & incident:
                        chosen += 1
                        faces.update(incident)
                    point = (point+EYE[axis]) % l
                assert not point.any() and chosen*19 >= len(path)
                packed += 1
            assert len(used) <= 3*l
    # Unit quaternion subgroup as an exact orientation and gauge test.
    axes = np.vstack([EYE, -EYE])

    def qtimes(a, b):
        v, u = a[1:], b[1:]
        return np.r_[a[0]*b[0]-v @ u, a[0]*u+b[0]*v+np.cross(v, u)]

    lookup = {tuple(v): i for i, v in enumerate(axes)}
    table = np.array([[lookup[tuple(qtimes(a, b))] for b in axes] for a in axes])
    inv = [lookup[tuple(a*np.array([1, -1, -1, -1]))] for a in axes]
    for i, j, k in product(range(8), repeat=3):
        assert table[table[i, j], k] == table[i, table[j, k]]
        assert table[i, inv[i]] == 0
        h = table[i, j]
        assert table[table[i, inv[k]], table[k, j]] == h
    for staples in product(range(8), repeat=3):
        # Test the orientation change when the raw edge is inverted.
        for j in range(8):
            u, v, w = staples
            left = axes[table[j, table[u, table[v, w]]], 0]
            right = axes[table[inv[j], table[inv[w], table[inv[v], inv[u]]]], 0]
            assert left == right
    # Analytic radial density on S^3. Deterministic quadrature only.
    theta = (np.arange(65536)+.5)*math.pi/65536
    mass = 2*np.sin(theta)**2/len(theta)
    close(mass.sum(), 1.)
    degrees = np.arange(1, 17)
    char = np.sin((degrees[:, None]+1)*theta)/((degrees[:, None]+1)*np.sin(theta))
    for t in (0., .01, .2, 1., 3., 9., 18., 60., 240., 1024.):
        p = np.exp(t*(np.cos(theta)-1))
        norm = mass @ p
        assert .1 < norm*(1+t)**1.5 < 2
        p /= norm
        coeff = char @ (mass*p)
        assert np.max(abs(coeff)) <= 1-.1/(1+t)
        # convolution loss on the chosen character sectors
        close(1-coeff**2, (1-coeff)*(1+coeff))
    # Test the last contraction, conditional bounds and data processing
    # on a finite noncommutative convolution, both varying and inverted steps.
    kernels = []
    labels = np.arange(8)
    for i in range(10):
        weights = np.exp(1.9*(axes @ axes[(3*i+1) % 8]))
        weights /= weights.sum()
        if i % 2:
            weights = weights[inv]
        mat = np.zeros((8, 8))
        mat[labels[:, None], table] = weights
        kernels.append(mat)
    w = np.eye(8)
    uniform = np.ones((8, 8))/8
    for mat in kernels:
        w = w @ mat
    bound = math.prod(np.linalg.norm(a-uniform, 2) for a in kernels)
    assert np.linalg.norm(w-uniform, 2) <= bound+1.e-12
    profiles = 8*w
    zeta = np.max(abs(profiles-1))
    assert zeta < .5
    for j in range(1, 8):
        y = np.sin(1.3*j*labels)
        var = np.var(y)
        conditional = w @ y
        assert np.var(conditional) <= zeta**2/(1-zeta)*var+1.e-12
        for i in range(8):
            assert tv(w[i], w[j]) <= zeta+1.e-12
    print(f"XD159–177   {packed} paths, quaternion orientations, 160 radial modes OK")



def online():
    # An exact rational binary decision tree. The next error and stopping
    # time depend only on the observations revealed so far.
    seen = 0
    for depth in range(3, 10):
        laws = []
        for hidden in (-1, 1):
            leaves = []

            def visit(history, prob, reference, cost):
                n = len(history)
                if n == depth or (n > 2 and history[-3:] == (1, 0, 1)):
                    leaves.append((history, prob, reference, cost))
                    return
                d = F(1+(sum(history)+n) % 4, 12)
                for bit in (0, 1):
                    l = 1+hidden*(2*bit-1)*d
                    visit(history+(bit,), prob*l/2, reference/2, cost+d*d)

            visit((), F(1), F(1), F(0))
            assert sum(p for _, p, _, _ in leaves) == 1
            assert sum(q for _, _, q, _ in leaves) == 1
            cap = max(cost for _, _, _, cost in leaves)
            forward = sum((p-q)**2/q for _, p, q, _ in leaves)
            backward = sum((p-q)**2/p for _, p, q, _ in leaves)
            assert float(forward) <= math.expm1(float(cap))+1.e-12
            assert float(backward) <= math.expm1(2*float(cap))+1.e-12
            kl = sum(float(p)*math.log(float(p/q)) for _, p, q, _ in leaves)
            assert kl <= float(sum(cost*p for _, p, _, cost in leaves))+1.e-12
            seen += len(leaves)
            laws.append(np.array([float(p) for _, p, _, _ in leaves]))
        assert h2(*laws) <= 4*math.expm1(float(cap))+1.e-12
    for beta, k in product((.5, 2., 8., 100.), (5, 120, 10000)):
        alpha = math.log(64)
        m = math.ceil(2+(1+6*beta)*(math.log(1024*(1+6*beta)**4)+math.log(k)+alpha))
        d2 = 1024*(1+6*beta)**4*(6*beta/(1+6*beta))**(m-2)
        assert k*d2 <= math.exp(-alpha)+1.e-12
    print(f"XD178–187   {seen} decision-tree leaves, two likelihood costs and KL OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true", help="also check Audit.lean")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to preserve all assertions")
    documents()
    geometry()
    capacities()
    tensor_steps()
    posterior()
    center()
    graph_matchings()
    rank_dlr()
    flux_projection()
    controls()
    menus()
    reflection()
    lines()
    online()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
