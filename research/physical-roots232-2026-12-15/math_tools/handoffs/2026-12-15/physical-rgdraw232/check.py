"""Finite checks of R1–17. No downloads, no production-grid simulation."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, fsum, log, prod
import os
from pathlib import Path
from random import Random
import re
import subprocess
import sys


HERE = Path(__file__).resolve().parent
SEED = 23220261227


def check_lean():
    release = "leanprover/lean4:v4.32.0"
    dirs = [Path(p).resolve() for p in os.environ.get("LEAN_PATH", "").split(os.pathsep) if p]
    roots = [Path(os.environ.get("VERIFIED_CORE", ".")).resolve()]
    roots += [p / "VerifiedCore" for here in (HERE, Path.cwd()) for p in (here, *here.parents)]
    for root in roots:
        toolchain = root / "lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == release:
            built = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in built):
                dirs = built + dirs
                break
    if not any((p / "Mathlib").is_dir() for p in dirs):
        raise RuntimeError("Set VERIFIED_CORE or LEAN_PATH to compiled Lean 4.32.0 Mathlib.")
    src = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|partial|unsafe|opaque|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(set(names)) == len(names) > 0
    assert names == re.findall(r"^#print axioms RGDraw232\.(\w+)", src, re.M)
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, dirs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    checked = re.findall(r"'RGDraw232\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    checked.extend((x, "") for x in re.findall(
        r"'RGDraw232\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(x for x, _ in checked) == sorted(names), proc.stdout
    assert all(not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, used in checked)
    print(release, "kernel checked", len(names), "theorems")


def bits(n):
    return list(product(range(2), repeat=n))


def project(x, indices):
    return tuple(x[i] for i in indices)


def marginal(p, indices):
    ret = Counter()
    for x, v in p.items():
        ret[project(x, indices)] += v
    return dict(ret)


def condition(p, outputs, parents):
    joint = marginal(p, parents + outputs)
    fixed = marginal(p, parents)
    return {x: v / fixed[x[:len(parents)]] for x, v in joint.items()}


def normalized(p):
    mass = sum(p.values())
    return {x: v / mass for x, v in p.items()}


def kl(p, q):
    return fsum(float(v) * log(v / q[x]) for x, v in p.items() if v)


def entropy(p):
    return -fsum(float(v) * log(v) for v in p.values() if v)


def close(x, y, tol=3e-11):
    if abs(x - y) > tol:
        raise AssertionError((x, y))


def positive(rng, n):
    return normalized({x: F(rng.randrange(1, 50)) for x in bits(n)})


def cmi(p, a, b, c):
    return (entropy(marginal(p, a+c)) + entropy(marginal(p, b+c))
            - entropy(marginal(p, c)) - entropy(marginal(p, a+b+c)))


def row_kl(p, outputs, parents, q):
    joint = marginal(p, parents+outputs)
    target = condition(p, outputs, parents)
    return fsum(float(v) * log(target[x] / q[x]) for x, v in joint.items())


def training(p, parents, c, steps):
    """R1–3. Small exact target, numerical best-response powers and logs."""
    arcs = [r + (j,) for j, r in enumerate(parents)]
    size = sum(2 ** len(r) for r in arcs)
    counts = [{x: 1.0 for x in bits(len(r))} for r in arcs]
    accum = [Counter() for _ in arcs]
    cum = {x: 0.0 for x in p}

    def assemble(tab):
        return {x: prod(tab[j][project(x, r)] for j, r in enumerate(arcs)) for x in p}

    def worst(tab):
        q = assemble(tab)
        w = {x: float(p[x])**(1+1/c) * q[x]**(-1/c) for x in p}
        return normalized(w), c * log(sum(w.values()))

    def fit(t):
        return [condition(t, (j,), r) for j, r in enumerate(parents)]

    first = worst(fit(p))[1]
    loss = 0.0
    upper = 0.0
    for _ in range(steps):
        tab = [condition(t, (len(r),), tuple(range(len(r)))) for t, r in zip(counts, parents)]
        q = assemble(tab)
        w, obj = worst(tab)
        close(obj, kl(w, q) - (1+c) * kl(w, p))
        upper += obj
        loss -= sum(w[x]*log(q[x]) for x in p)
        for j, r in enumerate(arcs):
            for x, d in marginal(w, r).items():
                counts[j][x] += d
                accum[j][x] += tab[j][x]
        for x, value in w.items():
            cum[x] += value
    avg = [{x: t/steps for x, t in a.items()} for a in accum]
    last = worst(avg)[1]
    assert last <= upper/steps + 4e-11
    mix = normalized(cum)
    after = assemble(fit(mix))
    hindsight = -sum(mix[x]*log(after[x]) for x in p)
    regret = loss/steps - hindsight
    assert regret <= 3*size*(1+log(size+steps))/steps + 1e-10
    assert upper/steps <= regret + kl(mix, after) - (1+c)*kl(mix, p) + 3e-10
    return first, last


def training_tests(rng):
    for weights in ([980, 1, 1, 18], [9978, 1, 1, 20]):
        p = normalized(dict(zip(bits(2), map(F, weights))))
        a, b = training(p, [(), ()], 1, 1600)
        assert b < a
        print("R3 rare 2x2 table, naive and learned worst tilt", round(a, 9), round(b, 9))
    for _ in range(18):
        p = positive(rng, 4)
        training(p, [(), (), (1,), (0, 2)], rng.randint(1, 6), 100)
    print("R1–3 additional conditional grids", 18)


def clock_tests():
    cnt = 0
    for v in range(1, 15):
        # Unusual odd dilations, including a plateau at the minimum.
        factors = [3+(2*i) % 10 for i in range(v+12)]
        scale = [prod(factors[:i]) for i in range(len(factors)+1)]
        s = F(16, scale[v])
        for old in [4, 8, 12, 20]:
            p = 8 * old/s
            assert p.denominator == 1 and p % 2 == 0
            for i in range(1, 5):
                transverse = old**(i-1) * s**(4-i)
                assert transverse/s**3 == (old/s)**(i-1)
                assert old*transverse/(p/2) == s*transverse/4
                for j in range(v+1, len(scale)):
                    assert 3**(j-v-1)*scale[v] <= scale[j-1]
                    cnt += 1
    print("R4–7 clock and reverse-axis identities", cnt)


def color_tests(rng):
    # R8. Pair interactions on an even ring, two colors.
    ratio = 0.0
    for _ in range(24):
        n = 8
        g = {(i, u, v): rng.randrange(1, 10) for i in range(n) for u, v in bits(2)}
        p = normalized({x: F(prod(g[i, x[i], x[(i+1) % n]] for i in range(n)))
                        for x in bits(n)})
        f = {(i, u, v): rng.random() for i in range(n) for u, v in bits(2)}
        val = sum(float(w)*exp(.5*fsum(f[i, x[i], x[(i+1) % n]] for i in range(n)))
                  for x, w in p.items())
        bd = 1
        for i in range(n):
            a = (i, (i+1) % n)
            b = tuple(j for j in range(n) if j not in a)
            c = condition(p, a, b)
            bound = max(sum(float(c[t+u])*exp(f[(i,)+u]) for u in bits(2)) for t in bits(n-2))
            bd *= bound**.5
        assert val <= bd + 1e-10
        ratio = max(ratio, val/bd)
    print("R8 colored moment bounds", 24, "maximum ratio", round(ratio, 6))


def dag_tests(rng):
    # R9–11. All subsets of three of five conditional terms.
    for _ in range(72):
        nu = positive(rng, 5)
        q0 = positive(rng, 5)
        parents = [(), (0,), (), (0, 2), (1,)]
        qi = [condition(q0, (j,), r) for j, r in enumerate(parents)]
        q = {x: prod(qi[j][project(x, r+(j,))] for j, r in enumerate(parents)) for x in nu}
        assert sum(q.values()) == 1
        cm = sd = 0.0
        for j, r in enumerate(parents):
            rest = tuple(i for i in range(j) if i not in r)
            cm += cmi(nu, (j,), rest, r)
            sd += row_kl(nu, (j,), r, qi[j])
        close(kl(nu, q), sd+cm)
        for subset in combinations(range(5), 3):
            val = sum(row_kl(nu, (j,), parents[j], qi[j]) for j in subset)
            assert val <= kl(nu, q) + 4e-11
    print("R9–11 DAG chain decompositions", 72, "subset bounds", 720)


def cut_tests(rng):
    # One hidden ancestor shared by two boundary bits. Each interior
    # retains its own forward latent coordinate.
    nc = 0
    for _ in range(24):
        b = (0, 1)
        ph = positive(rng, 2)
        boxes = []
        expanded = []
        for _j in range(2):
            c = condition(positive(rng, 3), (2,), (0, 1))
            y = condition(positive(rng, 4), (3,), (0, 1, 2))
            latent = positive(rng, 1)
            a1 = condition(positive(rng, 2), (1,), (0,))
            a2 = condition(positive(rng, 2), (1,), (0,))
            yy = condition(positive(rng, 4), (3,), (0, 1, 2))
            ii = condition(positive(rng, 5), (4,), (0, 1, 2, 3))
            qfull = {}
            for z, s, t, v, w in bits(5):
                qfull[s, t, v, w, z] = (latent[z,] * a1[z, s] * a2[z, t]
                                         * yy[z, s, t, w] * ii[z, s, t, w, v])
            assert sum(qfull.values()) == 1
            qcut = marginal(qfull, (0, 1, 2, 3))
            qcond = condition(qcut, (2, 3), b)
            qbad = condition(qfull, (2, 3, 4), b)
            pz = condition(qfull, (4,), b)
            mbz = marginal(qfull, (0, 1, 4))
            for st, vw in product(bits(2), repeat=2):
                val = sum(pz[st+(z,)] * qfull[st+vw+(z,)] / mbz[st+(z,)] for z in range(2))
                assert val == qcond[st+vw]
            boxes.append((c, y, qcond, qcut))
            expanded.append(qbad)
        uf, vf = positive(rng, 1), positive(rng, 1)
        truth, proposal = {}, {}
        for x in bits(6):
            u = x[:2]
            arms = [u+x[2+2*j:4+2*j] for j in range(2)]
            truth[x] = ph[u]*prod(box[0][t[:3]]*box[1][t] for t, box in zip(arms, boxes))
            proposal[x] = uf[x[0],]*vf[x[1],]*prod(box[2][t] for t, box in zip(arms, boxes))
        assert sum(truth.values()) == sum(proposal.values()) == 1
        assert sum(proposal[x]*(truth[x]/proposal[x]) for x in proposal) == 1
        wrong = F(0)
        for x, z in product(bits(6), range(2)):
            qpath = proposal[x] * expanded[0][x[:4]+(z,)] / boxes[0][2][x[:4]]
            wrong += qpath * truth[x] / qpath
        assert wrong == 2
        eta = positive(rng, 6)
        cost = (cmi(eta, (0,), (1,), ()) + kl(marginal(eta, (0,)), uf)
                + kl(marginal(eta, (1,)), vf))
        mi = cmi(eta, (2, 3), (4, 5), b)
        assert mi <= kl(eta, truth) + 1e-10
        cost += mi
        for j in range(2):
            i = (2+2*j, 3+2*j)
            d = row_kl(eta, i, b, boxes[j][2])
            assert d <= kl(marginal(eta, b+i), boxes[j][3]) + 1e-10
            cost += d
        close(kl(eta, proposal), cost)
        # R16 for no constraints, either face and both.
        for mask in ((), (0,), (1,), (0, 1)):
            qc, pc = marginal(proposal, mask), marginal(truth, mask)
            for key in qc:
                support = [x for x in proposal if project(x, mask) == key]
                qcond = {x: proposal[x] / qc[key] for x in support}
                assert sum(qcond.values()) == 1
                assert sum(qcond[x]*truth[x]*qc[key]/proposal[x] for x in support) == pc[key]
                nc += 1
        # Acceptance gates, with bounded deterministic perturbations.
        delta, power = .002, 6
        choices = []
        for qp in (proposal, truth):
            for i in range(-32, power+3):
                th = 2.**i
                u = {x: min(float(truth[x]), th*float(qp[x])) for x in truth}
                a = sum(u.values())/th
                estimate = (a*(1+rng.uniform(-1, 1)*delta/10)
                            + rng.uniform(-1, 1)*delta*2**(-power))
                if estimate >= 2**(-power)/4:
                    assert th <= 5*2**power
                    choices.append((th*estimate, u))
                out = normalized(u)
                tv = sum(abs(float(truth[x])-out[x]) for x in truth)/2
                assert tv <= 1-sum(u.values()) + 1e-11
        assert sum(max(choices, key=lambda x: x[0])[1].values()) >= 1-13*delta
    print("R12–17 exact path checks", 24, "incorrect weight 2, correct 1, pinned integrals", nc)


def histogram(lengths):
    out = [1]
    for size in lengths:
        ans = []
        total = 0
        for i in range(len(out)+size-1):
            if i < len(out):
                total += out[i]
            if i >= size:
                total -= out[i-size]
            ans.append(total)
        out = ans
    return out


def geometry_tests(rng):
    # Exact sum-coordinate profiles of slabs adjoining the eight faces.
    worst = 0
    for _ in range(100):
        v = [rng.randint(32, 240) for _ in range(4)]
        w = rng.randint(1, 7)
        h = histogram(v)
        for i, t in enumerate(histogram([a-2*w for a in v])):
            h[i+4*w] -= t
        assert sum(h) == prod(v)-prod(a-2*w for a in v)
        m = max(sum(h[i:i+w]) for i in range(len(h)))
        assert m <= 8*w*w*max(v)**2
        worst = max(worst, m / (w*w*max(v)**2))
    print("R13 diagonal sweeps", 100, "max normalized width", round(worst, 6), "bound 8")

    # Uneven original lattice, all six oriented positive plaquette types.
    faces = interior = report = 0
    for k, ny, nz in ((1, 5, 7), (2, 7, 8), (3, 8, 9)):
        shape = (4*k, 4*k, ny, nz)
        cuts = tuple({0, n//2} for n in shape)

        def step(x, i):
            return tuple((z+(i == a)) % shape[a] for a, z in enumerate(x))

        def on_cut(x, i):
            return any(a != i and x[a] in cuts[a] for a in range(4))

        def box(x):
            return tuple(int(x[a] >= shape[a]//2) for a in range(4))

        for x in product(*map(range, shape)):
            t, r, _, _ = x
            for i in range(4):
                wall = r in (0, 2*k) and i != 1
                row = (t in (0, 2*k) and ((i == 1 and r < 2*k) or (i >= 2 and r <= 2*k)))
                if wall or row:
                    assert on_cut(x, i)
                    report += 1
            for i, j in combinations(range(4), 2):
                face = ((x, i), (x, j), (step(x, i), j), (step(x, j), i))
                labels = {box(y) for y, a in face if not on_cut(y, a)}
                assert len(labels) <= 1
                faces += 1
                interior += bool(labels)
    print("R12–17 plaquettes", faces, "with free edges", interior, "covered report edges", report)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Usage: python3 -IB check.py [--lean]")
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled.")
    random = Random(SEED)
    training_tests(random)
    clock_tests()
    color_tests(random)
    dag_tests(random)
    cut_tests(random)
    geometry_tests(random)
    if "--lean" in sys.argv:
        check_lean()
