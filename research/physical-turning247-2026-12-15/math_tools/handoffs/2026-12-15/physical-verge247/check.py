"""Finite VRG checks. No Wilson sampling, input files, or output files."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.environ.get("VERIFIED_CORE", here.parents[3] / "VerifiedCore"))
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    process = subprocess.run(["elan", "run", release, "lean", "-j2",
                              "-DwarningAsError=true", str(path)],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, env=env)
    print(process.stdout, end="")
    process.check_returncode()
    checks = re.findall(r"'Verge247\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        process.stdout)
    checks.extend((name, "") for name in re.findall(
        r"'Verge247\.(\w+)' does not depend on any axioms", process.stdout))
    expected = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(checks) == len(expected) == 41
    assert sorted(n for n, _ in checks) == sorted(expected)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in checks)


TOL = 3e-11


def close(a, b):
    assert abs(a-b) <= TOL, (a, b)


def le(a, b):
    assert a <= b + TOL, (a, b)


def replica(rng):
    # The arc kernel includes a nonsymmetric insertion, with a positive
    # symmetric tilt on the source ring. Always leave a nonempty remainder.
    mp = np.linalg.matrix_power
    count = 0
    for dim, arc, q, p in product((2, 4), (2, 3, 5), (8, 10, 14, 18), (20, 30, 42)):
        t = q*arc + int(rng.integers(1, arc))
        assert q == 2*(t//(2*arc)) and t % arc
        seed = rng.uniform(.3, 2, (dim, dim))
        S = seed @ seed.T + 1.7*np.eye(dim)
        S /= np.linalg.eigvalsh(S)[-1]
        g = rng.uniform(-.13, .13, S.shape)
        g = (g+g.T)/2
        W = S*np.exp(g)
        f = rng.uniform(-.19, .18, S.shape)
        z = np.trace(mp(W, t))
        pair = W*mp(W, t-1).T/z
        close(pair.sum(), 1)
        expect = arc*np.sum(pair*f)
        st = np.log(np.trace(mp(S, t)))
        kl = t*np.sum(pair*g) + st - np.log(z)
        le(0, kl)
        s = 2*(q//4)
        theta = F(p*(q-s), q*(p-s))
        assert F(1, 2) <= theta <= 1
        assert (1-theta)/s + theta/p == F(1, q)
        assert s*arc >= F(t, 4)
        h = float(theta)
        a = mp(S*np.exp(h*f), arc)
        c = mp(S*np.exp(f), arc)
        base = mp(a @ a.T, q//2)
        inserted = np.log(np.trace(base @ mp(S, t-q*arc)))
        bound1 = np.log(np.trace(base))
        bound2 = ((1-h)*q/s*np.log(np.trace(mp(S, s*arc))) +
                  h*q/p*np.log(np.trace(mp(c @ c.T, p//2))))
        le(h*q*expect, kl+inserted-st)
        le(inserted, bound1)
        le(bound1, bound2)
        count += 1
    print(f"VRG5–6     {count} tilted periodic matrices with incomplete final arcs")


def shells():
    # Integer model of nested collars, with no assumption that different
    # steps have the same mesh sizes. Costs are rational throughout.
    count = 0
    for depth, degree, K in product((3, 5, 8, 15), (1, 3, 5), (1, 7, 51)):
        radii = [F(1)]
        for n in range(1, depth+1):
            radii.append(radii[-1]/(10**5+n))
        tails = [sum(radii[i:])*8 for i in range(len(radii))]
        past = F(0)
        for n in reversed(range(depth)):
            x = (n+1)**degree * radii[n]
            e = x + K*past
            assert e <= 2*x
            past += e
            assert 2*radii[n+1] + radii[n+1]/100 < radii[n]/100
            for l in range(n+1, depth+1):
                assert tails[n] - tails[l] >= 8*radii[n]
                assert tails[n] - tails[l] - radii[l]/100 > 7*radii[n]
                count += 1
    print(f"VRG7–13    {count:,} exact same-layer and finer-shell margins")


class Table:
    def __init__(self, names):
        assert len(set(names)) == len(names)
        self.names = names
        self.law = np.ones((2,) * len(names))
        self.saved = {}

    def bit(self, letter):
        return np.arange(2).reshape(tuple(2 if c == letter else 1 for c in self.names))

    def mult(self, keys, weight):
        assert set(keys) <= set(self.names)
        self.law *= weight.reshape(tuple(2 if c in keys else 1 for c in self.names))

    def cond(self, bit, parents, rng):
        assert bit not in parents
        shape = tuple(2 if c in parents else 1 for c in self.names)
        p = rng.integers(1, 17, size=shape)/17
        self.law *= np.where(self.bit(bit), p, 1-p)

    def normalize(self):
        self.law /= self.law.sum()

    def h(self, keys):
        keys = frozenset(keys)
        assert keys <= set(self.names)
        if keys not in self.saved:
            p = self.law.sum(axis=tuple(i for i, c in enumerate(self.names)
                                        if c not in keys))
            p = p[p > 0]
            self.saved[keys] = -np.dot(p, np.log(p))
        return self.saved[keys]

    def info(self, x, y, z=""):
        out = self.h(x+z)+self.h(y+z)-self.h(x+y+z)-self.h(z)
        le(0, out)
        return out


def layer_checks(rng):
    # a..g is a nearest-neighbour line. v is a private exterior report,
    # r and s are independent inputs kept to test conditioning in VRG16.
    max_gap = 0.
    count = 0
    for _ in range(24):
        table = Table("abcdefghijklmnrsv")
        for pair in ("ab", "bc", "cd", "de", "ef", "fg"):
            table.mult(pair, rng.integers(1, 20, 4))
        for y, x in (("v", "a"), ("h", "bc"), ("i", "cd"),
                     ("k", "de"), ("l", "hi"), ("n", "kj")):
            table.cond(y, x, rng)
        table.mult("r", np.array([4, 1]))
        table.mult("s", np.array([2, 1]))
        for word in ("jefr", "miks"):
            table.law *= (sum(table.bit(y) for y in word) % 2 == 0)
        table.normalize()
        I = table.info
        # A mid-level guard alone need not separate the two sides.
        close(I("h", "g", "lmkd"), 0.)
        max_gap = max(max_gap, I("h", "g", "lmk"))
        le(I("h", "g", "lm"), I("h", "k", "lm")+I("h", "d", "lmk"))
        # Replace interior d by the true separating endpoints c,e.
        close(I("a", "d", "cegv"), 0.)
        a0 = I("a", "dg", "v")
        a1 = I("a", "ceg", "v")
        a2 = I("a", "egjhik", "v")
        a3 = I("a", "egjlmn", "v")
        err1 = I("a", "c", "egjhikv")
        err2 = I("a", "hik", "egjlmnv")
        le(a0, a1)
        le(a1, a2+err1)
        le(a2, a3+err2)
        # j and e are retained, j uses the old independent input r.
        le(a3, I("a", "efg", "v")+I("a", "lmn", "efgvr"))
        close(I("a", "rs", "efgv"), 0.)
        le(I("a", "m", "efgvr"), I("a", "m", "efgvrs"))
        le(a0, I("a", "efg", "v") + I("a", "m", "efgvrs")
           + I("a", "ln", "efgvrm")+err1+err2)
        count += 1
    assert max_gap > 1e-6
    print(f"VRG4,11–16 {count} two-level laws ({2**17:,} atoms each), "
          f"one-guard residual up to {max_gap:.6g}")


def cover(rng):
    # 1-D periodic instance of the ordering lemma. Thicken by a complete
    # one-step neighbourhood, including new sites outside the input table.
    a, delta, colors = 256, 1, 23
    period = 2*colors*(a//2)
    centers = np.arange(0, period, a//2)
    sites = np.arange(period)
    cyclic = np.minimum(abs(sites[None, :]-centers[:, None]),
                        period-abs(sites[None, :]-centers[:, None]))
    assert (cyclic.min(axis=0) <= a//4).all()
    assert colors*delta < a/8
    added = 0
    count = 0
    for trial in range(40):
        initial = rng.random(period) < .19
        erase = initial.copy()
        if trial % 4:
            erase &= np.roll(sites < period//3, int(rng.integers(period)))
        chosen = (cyclic[:, erase] <= a//4).any(axis=1)
        current = initial.copy()
        for color in rng.permutation(colors):
            ids = np.flatnonzero(chosen & (np.arange(len(centers)) % colors == color))
            assert ((cyclic[ids] <= 4*a).sum(axis=0) <= 1).all()
            for i in ids:
                kept = current & (cyclic[i] > a)
                widened = (np.roll(kept, 1) | np.roll(kept, -1)) & (cyclic[i] <= 4*a)
                added += int((widened & ~current).sum())
                current = kept | widened
        allowed = initial & ~erase
        for _ in range(colors*delta):
            allowed |= np.roll(allowed, 1) | np.roll(allowed, -1)
        assert not (current & ~allowed).any()
        count += 1
    assert added > 0
    print(f"VRG17      {count} periodic covers, {added:,} newly read sites")


def binomial_law(n, p):
    return np.array([math.comb(n, k)*p**k*(1-p)**(n-k) for k in range(n+1)])


def profile(rows, p, q, x0, x1):
    # One latent bit. Each row of the report and a noisy read X depend on
    # that bit. Binomial sufficient statistics give the exact row profile.
    a, b = binomial_law(rows, p), binomial_law(rows, q)
    mixture = .5*(a+b)
    latent = .5*(np.dot(a, np.log(a/mixture)) + np.dot(b, np.log(b/mixture)))
    joint = np.array([.5*(x0*a+x1*b), .5*((1-x0)*a+(1-x1)*b)])
    prod = mixture * joint.sum(axis=1, keepdims=True)
    mi = np.sum(joint * np.log(joint/prod))
    return latent, mi


def packing():
    max_slack = 0.
    count = 0
    for q, r, pars in product((2, 3, 4, 5), (1, 2, 4),
                              ((.39, .61, .1, .96), (.43, .54, .3, .79),
                               (.25, .55, .6, .13))):
        interval = range(19, 44)
        all_t = {}
        all_d = {}
        for width in range(19-2*r, 44):
            n = width-2*r
            u, v = profile(n, *pars)
            a, b = profile(q*n, *pars)
            t = q*u-a
            tx = q*(u-v)-(a-b)
            close(q*v, b+t-tx)
            all_t[width], all_d[width] = t, (v, b, tx)
        increments = []
        for width in interval:
            a, x, v = all_d[width]
            b, y, w = all_d[width-2*r]
            diff = all_t[width]-all_t[width-2*r]
            close(q*(a-b), x-y+diff-v+w)
            le(w, v)
            le(q*(a-b), x+diff)
            max_slack = max(max_slack, x+diff-q*(a-b))
            increments.append(diff)
            count += 1
        endpoint = sum(all_t[l] for l in range(44-2*r, 44))
        prefix = sum(all_t[l] for l in range(19-2*r, 19))
        close(sum(increments), endpoint-prefix)
        le(sum(increments), 2*r*max(all_t.values()))
    # Integer geometry with many widths, and the actual gap growth.
    grids = 0
    for B, exponent in product((50, 101, 200), range(11, 18)):
        k = B*2**exponent
        widths = (2*k, 3*k)
        r = B
        cost = F(0)
        while 512*r < k:
            q = k//(128*r)
            assert q >= 4
            starts = sorted((h+2*i*r) % (4*k) for h in (-k//4, 0, k//4)
                            for i in range(q))
            distances = [b-a for a, b in zip(starts, starts[1:]+[4*k+starts[0]])]
            assert min(distances) - 2*(B//10)-2 >= r
            assert widths[0]-4*B-4*r > 1
            charge = (F(1, q)+F(2*r, widths[1]-widths[0]+1))*F(k, r)**3
            assert charge <= 260*F(k, r)**2
            cost += charge
            r *= 2
            grids += 1
        assert cost <= F(4, 3)*260*F(k, B)**2
    assert max_slack > .01
    print(f"VRG20–22   {count} projected spread differences, "
          f"{grids} exact dyadic placements")


def words(rng):
    total = 0
    for _ in range(25):
        # Two words on each side. Last bits are read with both prefixes.
        table = Table("abcdefghz")
        table.mult(table.names, rng.integers(1, 37, 2**len(table.names)))
        table.normalize()
        I = table.info
        cost = 0.
        for i, x in enumerate(("ab", "cd")):
            for l, y in enumerate(("ef", "gh")):
                z = "z"+"cd"*(1-i)+"gh"*(1-l)
                charge = I(x, y, z)
                terms = [I(x[p], y[q], z+x[:p]+y[:q])
                         for p, q in product(range(2), repeat=2)]
                close(charge, sum(terms))
                le(charge, 4*max(terms))
                cost += charge
                total += 1
        close(I("abcd", "efgh", "z"), cost)
    xor = Table("abc")
    parity = sum(xor.bit(n) for n in xor.names) % 2
    xor.law *= np.where(parity, 1, 31)
    xor.normalize()
    close(xor.info("a", "c"), 0)
    close(xor.info("b", "c"), 0)
    assert xor.info("a", "b", "c") > .5
    print(f"VRG25–27   {total} local word pairs and a noisy parity failure")


def capped(rng):
    # Fix a value of the public variable. Q(x,y,z)=P(x)P(y,z), so
    # integrating an exponential test against P(z|y) is exact.
    count = 0
    for _ in range(64):
        atoms = list(product(range(2), range(3), range(3)))
        raw = {a: int(rng.integers(1, 65)) for a in atoms}
        p = {a: F(raw[a], sum(raw.values())) for a in atoms}
        px = [sum(p[a] for a in atoms if a[0] == x) for x in range(2)]
        py = [sum(p[a] for a in atoms if a[1] == y) for y in range(3)]
        pyz = {(y, z): sum(p[x, y, z] for x in range(2))
               for y, z in product(range(3), repeat=2)}
        q = {(x, y, z): px[x]*pyz[y, z] for x, y, z in atoms}
        ratio = {a: int(rng.integers(1, 10)) for a in atoms}
        norm = sum(q[a]*ratio[a] for a in atoms)
        ratio = {a: ratio[a]/norm for a in atoms}
        assert all(F(1, 9) <= ratio[a] <= 9 for a in atoms)
        assert sum(q[a]*ratio[a] for a in atoms) == 1
        total = F(0)
        for x, y in product(range(2), range(3)):
            g = sum(pyz[y, z]*ratio[x, y, z] for z in range(3))/py[y]
            assert F(1, 9) <= g <= 9
            remainder = [ratio[x, y, z]/g for z in range(3)]
            assert all(F(1, 81) <= b <= 81 for b in remainder)
            assert sum(remainder[z]*pyz[y, z] for z in range(3)) == py[y]
            total += g*px[x]*py[y]
            count += 1
        assert total == 1
        score = np.array([math.log(p[a]/q[a]) for a in atoms])
        weights = np.array([float(p[a]) for a in atoms])
        for v in (.05, .4, 1., math.log(9), 5.):
            cutoff = np.clip(score, -v, v)
            cv = cutoff - np.exp(-score)*np.expm1(cutoff)
            le(0., cv.min())
            le(v*weights[score > v].sum()-math.log(2), np.dot(weights, cv))
            le(np.dot(weights, cv), np.dot(weights, score))
            for w in (.01, .5, 2.):
                le(np.dot(weights, cv), v*weights[score > w].sum()+w+1)
            if v == math.log(9):
                test = sum(float(p[a])*math.log(ratio[a]) for a in atoms)
                le(test, np.dot(weights, cv))
    # With probability 1/n a noisy common letter has 2^(n*n) values.
    # The ordinary mean grows, while the capped mean at each fixed v goes
    # to zero. Use both possible likelihoods, not a large sampled table.
    for n in range(4, 25):
        inv = 2.**(-n*n)
        mass = np.array([.5*(1+inv), .5*(1-inv)])/n
        score = np.array([math.log((1+inv)/(2*inv)), -math.log(2)])
        le(.25*n, mass @ score)
        for v in (.3, 2., 5.):
            cutoff = np.clip(score, -v, v)
            cv = cutoff - np.exp(-score)*np.expm1(cutoff)
            le(mass @ cv, (v+1)/n)
    print(f"VRG27a–e   {count} rational test disintegrations and 21 rare-signal tables")


def bit_posteriors(rng):
    # Rows give the inner segment, columns the noisily reported word.
    # A separate positive table for every realized public condition suffices.
    count = 0
    for _ in range(32):
        law = rng.integers(1, 301, (4, 16)).astype(float)
        law /= law.sum()
        pm = law.sum(axis=1, keepdims=True)
        py = law.sum(axis=0, keepdims=True)
        raw_i = np.log(law/(pm*py))
        mean = (law*raw_i).sum()
        total = 0.
        variance = 0.
        caps = (.07, .35, 1.2, 3.)
        losses = np.zeros(len(caps))
        for pos in range(4):
            # Group word suffixes with the same prefix and current bit.
            block = law.reshape(4, 2**pos, 2, -1).sum(axis=3)
            marginal = block.sum(axis=0, keepdims=True)
            z = block/block.sum(axis=2, keepdims=True)
            q = marginal/marginal.sum(axis=2, keepdims=True)
            ratio = np.log(z/q)
            total += (block*ratio).sum()
            chi = (z[:, :, 1]-q[:, :, 1])**2/(q[:, :, 1]*q[:, :, 0])
            variance += (block.sum(axis=2)*chi).sum()
            le((z*ratio).sum(axis=2).max(), chi.max())
            assert ((z*ratio).sum(axis=2) <= chi+TOL).all()
            for j, v in enumerate(caps):
                cut = np.clip(ratio, -4*v, 4*v)
                losses[j] += (block*(cut-np.exp(-ratio)*np.expm1(cut))).sum()
            count += 4*2**pos
        close(total, mean)
        le(mean, variance)
        for v, loss in zip(caps, losses):
            le(v*law[raw_i > v].sum()-math.log(2), loss)
            le(loss, mean)
    print(f"VRG27f–h   {count:,} conditional binary predictions")


def transfers():
    # Exact kernels on a 5 by 4 torus. For each site compare every pair
    # of consecutive walls, summing over the private bits in between.
    height, width = 4, 5
    n_checks = 0
    horizontal = np.array(list(product((0, 1), repeat=width)), dtype=np.int64)
    vertical = np.array(list(product((0, 1), repeat=height)), dtype=np.int64)
    coeff = np.ones((height, width), dtype=np.int64)
    coeff[height-1] = 0
    coeff[0] = [0, 1, 1, 0, 0]
    beta = np.ones(width, dtype=np.int64)
    beta[-1] = 0
    for x in range(width):
        state = vertical
        vals = np.roll(state, -1, axis=1) ^ (state*coeff[:, x])
        residues = vals[None, None, :, :] ^ state[:, None, None, :] ^ (
            beta[x]*state[None, :, None, :])
        # Noise law 7/8,1/8 with density over fair bits. The density
        # factors of 2 cancel with the normalized private sum.
        kernel = np.prod(7-6*residues, axis=-1).sum(axis=-1)
        assert np.all(kernel == 8**height)
        n_checks += kernel.size
    for t in range(height):
        state = horizontal
        vals = state ^ (np.roll(state, -1, axis=1)*beta)
        residues = vals[None, None, :, :] ^ state[None, :, None, :] ^ (
            state[:, None, None, :]*coeff[t])
        kernel = np.prod(7-6*residues, axis=-1).sum(axis=-1)
        assert np.all(kernel == 8**width)
        n_checks += kernel.size
    print(f"VRG28      {n_checks:,} exact constant-kernel entries")


def scaled_costs():
    # Exact powers after factoring out constants, fixed log powers and
    # sub-polynomial clock losses. No bare-pressure assertion is simulated.
    count = 0
    for h in range(2, 82):
        u = h**3
        for af, ag, df, dg in ((1, 1, 1, u**2), (h**2, 1, 1, 1),
                               (h**2, h**2, 1, 1)):
            nf, ng = (u//af)**3, (u//ag)**3
            bf, bg = (af*df)**3, (ag*dg)**3
            assert nf*af**3 == ng*ag**3 == u**3
            assert nf*ng*bf*bg == u**6*(df*dg)**3
            assert nf*bf == u**3
            assert nf*F(af**3, u**4*df) == F(1, u)
            assert nf*ng*F(ag**3, u**4*dg) == 1
            count += 1
    print(f"VRG27i–l   {count} exact volume and bit-budget identities")


def decoder(rng):
    checks = 0
    for n in range(2, 9):
        p = F(1, n**6)
        w = 4*n
        hit = (1+(1-2*p)**(n*w))/2
        assert hit**(n*n) >= 1-F(4, n*n)
        assert hit > F(1, 2)
        # Include dense arbitrary errors. This checks the linear
        # reconstruction identity, independently of the small error rate.
        dims = (n*n, n, w)
        for _ in range(8):
            v = rng.integers(2, size=(n*n, n+1, w+1))
            noise = rng.integers(2, size=dims)
            initial = v[:, 0, :-1] ^ v[:, 0, 1:] ^ rng.integers(2, size=(n*n, w))
            h = initial.copy()
            h[:, :n] = 0
            h[:, 3*n:] = 0
            for t in range(n):
                h ^= v[:, t+1, :-1] ^ v[:, t+1, 1:] ^ noise[:, t]
            observed = h.sum(axis=1) + v[:, 1:, 0].sum(axis=1) + v[:, 1:, -1].sum(axis=1)
            true = initial[:, n:3*n].sum(axis=1) + noise.sum(axis=(1, 2))
            assert np.all((observed-true) % 2 == 0)
            checks += n*n
    print(f"VRG29      {checks:,} local decoders, 7 rational all-hit estimates")


def main():
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    assert __debug__, "run without -O"
    rng = np.random.default_rng(24720261228)
    replica(rng)
    shells()
    layer_checks(rng)
    cover(rng)
    packing()
    words(rng)
    capped(rng)
    bit_posteriors(rng)
    scaled_costs()
    transfers()
    decoder(rng)
    if "--lean" in sys.argv:
        lean()
    print("VRG finite checks passed")


if __name__ == "__main__":
    main()
