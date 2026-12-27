"""Offline checks for LCT. No writes, network access or production sampling."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    audit = here / "Audit.lean"
    run = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(audit)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, env=env)
    print(run.stdout, end="")
    run.check_returncode()
    results = re.findall(r"'Contiguity242\.(\w+)' depends on axioms: \[([^\]]+)\]",
                         run.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Contiguity242\.(\w+)' does not depend on any axioms", run.stdout))
    assert len(results) == 42
    names = re.findall(r"^theorem (\w+)", audit.read_text(), flags=re.MULTILINE)
    assert sorted(name for name, _ in results) == sorted(names)
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    assert all(not ax or set(ax.split(", ")) <= allowed for _, ax in results)
    print("LCT Lean declarations", len(results), "axioms verified")


rng = np.random.default_rng(242241)
errors = []


def close(x, y):
    diff = np.max(np.abs(np.asarray(x) - np.asarray(y)))
    assert diff < 1.e-9, diff
    errors.append(diff)


def le(x, y):
    x, y = np.asarray(x), np.asarray(y)
    assert np.all(x <= y + 2.e-10 * (1 + np.abs(x) + np.abs(y))), (x, y)


# Four reducing blocks, including two distinct visible components.
# The transfer at half a physical unit has roots r and r*q.
blocks = ((F(1), F(1, 2), (F(3, 5), F(4, 5))),
          (F(1), F(1, 3), (F(5, 13), F(12, 13))),
          (F(2, 3), F(3, 5), (F(8, 17), F(15, 17))),
          (F(1, 2), F(1, 4), (F(7, 25), F(24, 25))))


@lru_cache(None)
def exact_kernel(a, n, i, j):
    r, q, v = blocks[a]
    return r**n * (v[i]*v[j] + q**n*(int(i == j)-v[i]*v[j]))


def exact_mass(a, length):
    r, q, _ = blocks[a]
    return r**(2*length)*(1+q**(2*length))


def exact_trace(length):
    return sum(exact_mass(a, length) for a in range(len(blocks)))


@lru_cache(None)
def exact_open(a, path):
    return math.prod(exact_kernel(a, 1, x, y) for x, y in zip(path, path[1:]))


def paths():
    # Full paths are enumerated before all M placements are projected.
    labels = arcs = atoms = cycles = hidden = 0
    tau = F(2, 5)
    masses = []
    for T in (4, 5, 6):
        n = 2*T
        placements = [tuple((2*j+2+h) % n for h in range(n-1)) for j in range(T)]
        for pos in range(n):
            for width in range(2*(T-3)+1):
                arc = tuple((pos+h) % n for h in range(width+1))
                assert any(arc == path[start:start+len(arc)]
                           for path in placements for start in range(n-1))
                arcs += 1
        for a, (r, _, v) in enumerate(blocks):
            gate = [v[i]**2 >= tau*exact_kernel(a, 1, i, i) for i in range(2)]
            projection = [defaultdict(F) for _ in placements]
            total = kept = F(0)
            for path in product((0, 1), repeat=n):
                wt = exact_open(a, path+(path[0],))
                total += wt
                cycles += 1
                if not all(gate[x] for x in path[::2]):
                    continue
                kept += wt
                for table, segment in zip(projection, placements):
                    table[tuple(path[h] for h in segment)] += wt
            assert total == exact_mass(a, T)
            assert 0 < kept <= total
            masses.append(kept/total)
            for table in projection:
                assert table == projection[0] and sum(table.values()) == kept
            # Each checked atom has one copy at every translated placement.
            for L in (T+3, T+6, T+10):
                back = 2*(L-T+1)
                for path, wt in projection[0].items():
                    i, j = path[0], path[-1]
                    short = exact_kernel(a, 2, i, j)
                    long = exact_kernel(a, back, i, j)
                    assert short*tau <= v[i]*v[j]
                    assert r**back*v[i]*v[j] <= 2*long
                    assert wt <= exact_open(a, path)*short
                    assert r**back*wt <= 2/tau * exact_open(a, path)*long
                    # A three-outcome randomized report may depend on the whole open path.
                    p = F(sum(path), len(path))
                    for coin in (p, (1-p)/3, 2*(1-p)/3):
                        assert coin*r**back*wt <= 2/tau * exact_open(a, path)*long*coin
                        labels += 1
                    atoms += 1
        for count in (2, 3):
            # One-wall events attain the two positive excess levels in LCT41.
            rstar = blocks[count][0]
            for L in (T, T+4, T+12, T+32):
                tail = sum(exact_mass(a, L) for a in range(count, len(blocks)))
                test = sum(exact_kernel(a, 2*L, i, i)
                           for a in range(count, len(blocks)) for i in range(2))
                assert test == tail
                assert test <= exact_trace(1)*rstar**(2*(L-1))
                hidden += 1
    assert min(masses) < F(1, 2) and max(masses) == 1
    print("LCT exact cycles", cycles, "arc covers", arcs, "projected atoms", atoms,
          "private outcomes", labels, "exact excess levels", hidden)


def exact_limits():
    checks = 0
    for k in (2, 4, 8, 16, 32, 64, 128):
        for R in (1, 2, 4, 8, 16):
            for b in (F(1, 2), F(k, k+1)):
                q = b**R
                v2 = F(1, 1+k*k)
                p = (v2 + q*(1-v2))/(1+q)
                assert p == (1+k*k*q)/((1+k*k)*(1+q))
                assert p-q/(1+q) == (1-q)/((1+k*k)*(1+q))
                if b == F(k, k+1):
                    assert 0 <= F(1, 2)-p <= F(R, 2*k)
                else:
                    assert 0 <= p-F(1, 1+2**R) <= F(1, k*k)
                checks += 1
        diagonal = F(k, k+1)**(k*k)
        assert diagonal <= F(1, 2**k)
        assert (1+k*k*diagonal)/((1+k*k)*(1+diagonal)) <= F(1, k*k)+diagonal
    # Identical spectra for all Bernoulli probabilities, arbitrarily weak wall visibility.
    for j in range(1, 20):
        for t in (2, 5, 11):
            scale = 2**t
            p = F(1, 2**(j*scale))
            for length in (1, 4, 8, scale):
                q = F(1, 2)**(j*length)
                bit = (p+(1-p)*q)/(1+q)
                assert q/2 <= bit <= p+q
                if length == scale:
                    assert bit <= 2*p
                checks += 1
    print("LCT rational limit and bit checks", checks, "simultaneous-limit contrasts", 7)


def exact_budget(benefit, cost, budget):
    """Fractional endpoint tests, including a randomized last atom."""
    order = sorted(cost, key=lambda state: benefit[state]/cost[state], reverse=True)
    spent = value = threshold = F(0)
    partial = False
    for state in order:
        fraction = min(1, (budget-spent)/cost[state])
        partial |= 0 < fraction < 1
        spent += fraction*cost[state]
        value += fraction*benefit[state]
        if spent == budget:
            threshold = benefit[state]/cost[state]
            break
    dual = threshold*budget + sum(max(benefit[z]-threshold*cost[z], 0) for z in cost)
    assert spent <= budget and value == dual
    return value, partial


def critical_profiles():
    profiles = fractional = comparisons = finite = 0
    for T, d in ((4, 1), (5, 3), (7, 6)):
        zT = exact_trace(T)
        for group in ((0,), (0, 1), (0, 2), (2, 3), (0, 1, 2, 3)):
            atoms = list(product(group, range(2), range(2)))
            p = {(a, i, j): exact_kernel(a, 2*d, i, j)
                 * exact_kernel(a, 2*(T-d), j, i)/zT for a, i, j in atoms}
            for base in (F(1), F(2, 3), F(1, 2)):
                excess = sum(exact_mass(a, T)/zT for a in group if blocks[a][0] < base)
                # Limit of exp(a*L) times the long-circle cost on the critical blocks.
                boundary = {(a, i, j): exact_kernel(a, 2*d, i, j)
                            * blocks[a][2][i]*blocks[a][2][j]/(2*base**(2*d))
                            for a, i, j in atoms if blocks[a][0] == base}
                for L in (T+1, T+9, 128):
                    zL = exact_trace(L)
                    cost = {(a, i, j): exact_kernel(a, 2*d, i, j)
                            * exact_kernel(a, 2*(L-d), j, i)/(zL*base**(2*L))
                            for a, i, j in atoms}
                    for m in (F(1, 10), F(1), F(7)):
                        endpoints = sum(max(p[z]-m*cost[z], 0) for z in atoms)
                        interior = F(0)
                        for a, i, j in atoms:
                            diff = (exact_kernel(a, 2*(T-d), j, i)/zT
                                    - m*exact_kernel(a, 2*(L-d), j, i)/(zL*base**(2*L)))
                            for u in range(2):
                                interior += max(F(0), exact_kernel(a, d, i, u)
                                                * exact_kernel(a, d, u, j)*diff)
                        assert interior == endpoints
                        if L == 128:
                            limit = excess+sum(max(p[z]-m*boundary[z], 0) for z in boundary)
                            assert abs(limit-endpoints) < F(1, 10**18)
                        comparisons += 1
                    for budget in (F(1, 100), F(1, 8), F(1, 2), F(1)):
                        value, partial = exact_budget(p, cost, budget)
                        fractional += partial
                        finite += 1
                        if L == 128:
                            best, _ = exact_budget(p, boundary, budget)
                            assert abs(best+excess-value) < F(1, 10**18)
                            profiles += 1
    print("LCT endpoint comparisons", comparisons, "budget optima", finite,
          "fractional last atoms", fractional, "critical limits", profiles)


def perturbed():
    # At every finite k the four blocks communicate. The leading doublet splits.
    nchecks = certified = doublets = 0
    energy = np.array([0., 0., .1, .4])
    gaps = np.array([.085, .085, .26, 1.28])
    counts = np.zeros(4, dtype=int)
    for run in range(8):
        local = 2+run % 4
        n = len(energy)*local
        ground = np.zeros((n, 4))
        for i in range(4):
            v = .13+rng.random(local)
            v /= np.linalg.norm(v)
            ground[i*local:(i+1)*local, i] = v
        mix = .1+rng.random(n)
        mix /= np.linalg.norm(mix)
        for k in (16, 32, 64, 128, 256, 512):
            S = np.outer(mix, mix)/k**3
            for a, lam in enumerate(energy):
                ix = slice(a*local, (a+1)*local)
                xi = ground[ix, a]
                p = np.outer(xi, xi)
                gap = 1.83+.12*a
                S[ix, ix] += math.exp(-lam/k)*(p+math.exp(-gap/k)*(np.eye(local)-p))
            root, phi = np.linalg.eigh(S)
            S /= root[-1]
            w = -k*np.log(root[::-1]/root[-1])
            phi = phi[:, ::-1]
            assert S.min() > 0. and np.all(w >= 0.) and w[1] > 0.
            doublets += 1
            for T in (4, 6):
                b, c = T-1, .5
                heat = np.linalg.matrix_power
                short = heat(S, k)
                cap = np.diag(heat(S, k//2))
                visible = heat(S, k*b)
                Tkernel = heat(S, T*k)
                zT = np.trace(Tkernel)
                close(np.sum(short*visible), zT)
                close(zT, np.exp(-T*w).sum())
                for tau in (.003, .07, .39, .74):
                    chosen = []
                    mass = 0.
                    for a, lam in enumerate(energy):
                        xi = ground[:, a]
                        low = np.arange(np.sum(energy <= lam))
                        high = np.arange(len(low), n)
                        group = np.flatnonzero(energy == lam)
                        assert w[len(low)] >= lam+gaps[a]
                        z = np.zeros(len(low))
                        z[group] = phi[:, group].T @ xi
                        z /= np.linalg.norm(z)
                        H = (xi > 0.) & (xi**2 >= tau*cap)
                        le(xi[~H] @ xi[~H], tau*cap.sum())
                        residual = phi[:, low]-np.outer(xi, z)
                        square = np.sum(residual**2, axis=1)
                        error = np.sum(square[H])
                        delta = (error+k**(-4))**.25
                        gate = H & (square <= (xi*delta)**2)
                        lost = np.diag(Tkernel)[H & ~gate].sum()/zT
                        le(lost, error/(tau*delta**2))
                        # Same gate on every integer wall of the T-circle.
                        mask = short*gate[:, None]
                        kept = np.trace(heat(mask, T))/zT
                        mass += kept
                        le(kept, np.diag(Tkernel)[gate].sum()/zT)
                        if not gate.any():
                            continue
                        chosen.append((a, gate, low, high, delta))
                    le(mass, 1.)
                    for extra in (0, 5, 18, 60):
                        L, ell = T+extra, 1+extra
                        long = heat(S, ell*k)
                        zL = np.trace(heat(S, L*k))
                        close(long, (phi*np.exp(-ell*w)) @ phi.T)
                        le(zL, zT)
                        # LCT28 for all tests on the full segment by positivity of the bridge.
                        le(np.sum(visible*np.abs(short-long)),
                           np.trace(short)-np.trace(long))
                        le(np.sum(visible*np.abs(short/zT-long/zL)),
                           (np.trace(short)-np.trace(long)+zT-zL)/zT)
                        tested = np.zeros_like(S)
                        for a, gate, low, high, delta in chosen:
                            lam, gap = energy[a], gaps[a]
                            box = np.ix_(gate, gate)
                            vv = np.outer(ground[gate, a], ground[gate, a])
                            denom = np.sqrt(np.outer(cap[gate], cap[gate]))
                            lead = phi[np.ix_(gate, low)]
                            tail = phi[np.ix_(gate, high)]
                            core = (lead*np.exp(-ell*w[low])) @ lead.T
                            rest = (tail*np.exp(-ell*w[high])) @ tail.T
                            le(np.abs(rest), np.exp(-(ell-c)*(lam+gap))*denom)
                            close(core+rest, long[box])
                            split = np.flatnonzero(energy == lam)
                            eps = max(abs(np.exp(-ell*(w[split]-lam))-1.))
                            bound = (math.exp(lam*ell)*(2*delta+delta**2)+eps
                                     + math.exp(lam*c-gap*(ell-c))/tau)
                            le(abs(math.exp(lam*ell)*(core+rest)/vv-1.), bound)
                            le(short[box], vv/tau)
                            if bound <= .5:
                                assert np.min(long[box]/vv*math.exp(lam*ell)) >= .5-1.e-6
                                tested[box] += math.exp(-lam*ell)*short[box]/zT
                                certified += 1
                                counts[a] += 1
                            nchecks += 1
                        le(tested, (2/tau)*long/zL)
    assert np.all(counts > 0)
    print("LCT split leading pairs", doublets, "return comparisons", nchecks,
          "certified lower bounds", certified, "by block", counts.tolist())


class Component:
    """A positive heat kernel relative to its stationary product measure."""

    def __init__(self, n):
        self.gaps = rng.uniform(.35, 2.6, n)
        self.probs = [np.array([x, 1-x]) for x in rng.uniform(.025, .49, n)]
        self.pi = np.array([1.])
        for p in self.probs:
            self.pi = np.kron(self.pi, p)
        self.area = np.outer(self.pi, self.pi)

    def trace(self, s):
        return np.prod(1+np.exp(-s*self.gaps))

    def k(self, s):
        z = np.ones((1, 1))
        for p, gap in zip(self.probs, self.gaps):
            r = math.exp(-gap*s)
            z = np.kron(z, (1-r)+np.diag(r/p))
        close(z @ self.pi, 1.)
        close(np.diag(z) @ self.pi, self.trace(s))
        return z

    def low_tail(self, kc, kd, ks, c, d, delta):
        # LCT37-38. Both the small-d and large-d estimates are checked, separately.
        area = self.area
        prob = kd*area
        bad = ks < delta
        loss = prob[bad].sum()
        two = area[kc < 2*delta].sum()
        # LCT38a using a partial spectral sum in the correct stationary wall base.
        roots, basis = np.linalg.eigh(kc*np.sqrt(area))
        mid = len(roots)//2
        partial = (basis[:, mid:]*roots[mid:]) @ basis[:, mid:].T / np.sqrt(area)
        remainder = (roots[:mid]**2).sum()
        close(np.sum((kc-partial)**2*area), remainder)
        le(two, area[partial < 3*delta].sum()+remainder/delta**2)
        le(delta*area[bad].sum(), np.sum(area*np.maximum(2*delta-ks, 0.)))
        le(np.sum(area*np.maximum(2*delta-ks, 0.)),
           np.sum(area*np.maximum(2*delta-kc, 0.)))
        le(area[bad].sum(), 2*two)
        times = (1.e-5, .005, .1, .6, 3.)
        best = 1.
        for b in times:
            small = (self.trace(c)-self.trace(c+b))/(1-delta)
            large = math.sqrt(2*self.trace(2*b)*two)
            if d <= b:
                le(loss, small)
            else:
                le(loss, large)
            best = min(best, max(small, large))
        le(loss, best)
        return best

    def report(self, T, L, d, c, mode, caps, levels):
        kd, kc, kt, kl = (self.k(s) for s in (d, c, T-d, L-d))
        area, pi = self.area, self.pi
        close(np.sum(kt*kd*area), self.trace(T))
        close(np.sum(kl*kd*area), self.trace(L))
        if mode == 0:
            # Read a genuine interior wall and use private randomization on both endpoints.
            half = self.k(d/2)
            X = rng.random(len(pi))
            v = (half*(pi*X)) @ half * rng.random(kd.shape)
        elif mode == 1:
            v = kd*(kt > 1.35*kl)
        elif mode == 2:
            v = kd*(np.diag(kc)[:, None] > 5.)
        else:
            v = kd
        le(0., v)
        le(v, kd)
        q, aT, aL = ((v*g*area).sum() for g in (1., kt, kl))
        lossL = self.trace(L-d)-1
        le(abs(aL-q), lossL)
        le(abs(aT-aL), self.trace(T-d)-self.trace(L-d))
        difference = np.diag(kl)[:, None]+np.diag(kl)[None, :]-2*kl
        le(0., difference)
        close(.5*np.sum(difference*kd*area),
              self.trace(L-d)-self.trace(L))
        le(.5*np.sum(difference*kd*area), self.trace(c)-self.trace(c+d))
        upper = np.array([pi @ np.maximum(np.diag(kc)-m, 0.) for m in caps])
        lower = np.array([self.low_tail(kc, kd, kl, c, d, u) for u in levels])
        le(aT, caps*q+upper)
        le(q, aL/levels+lower)
        le(aT, np.outer(caps, aL/levels+lower)+upper[:, None])
        return q, aT, aL, upper, lower


def moduli():
    lambdas = np.array([0., 0., .28, 1.4])
    caps = np.array([1., 2., 9., 64.])
    levels = np.array([.002, .035, .21, .68])
    reports = groups = tests = 0
    for rep in range(5):
        table = [Component(2+(i+rep)%2) for i in range(4)]

        def broad(s):
            return np.array([u.trace(s) for u in table])

        def Z(s):
            return np.exp(-lambdas*s) @ broad(s)

        for c, T, J in product((.125, .5, 1.), (4, 9), (0, 5, 31)):
            L = T + J
            theta = (T-1)/(L-1)
            w1, wt, wl = (np.exp(-lambdas*r) for r in (1, T, L))
            A = np.array([0, 1])
            for d, mode in product((1.e-5, .25, T/2, T-c), range(4)):
                rows = [u.report(T, L, d, c, mode, caps, levels) for u in table]
                q, aT, aL, upper, lower = (np.array(z) for z in zip(*rows))
                reports += len(rows)
                left, right = wt @ aT, wl @ aL
                le(abs(left-right), Z(T-d)-Z(L-d))
                sT, sL = broad(T-d)-1, broad(L-d)-1
                le(abs(np.sum(aT[A]-aL[A])), np.sum(sT[A]-sL[A]))
                le(np.sum(aT[A])/broad(T)[A].sum(),
                   (right+np.sum(sT[A]-sL[A]))/broad(T)[A].sum())
                for count in (2, 3, 4):
                    cut = slice(0, count)
                    a = lambdas[count-1]
                    x = math.exp(a*J)*right + wt[cut] @ sL[cut]
                    le(wt[cut] @ q[cut], x)
                    le(wt[cut] @ aT[cut], caps*x+wt[cut] @ upper[cut])
                    groups += 1
                # Hölder must use the same aL in both auxiliary tables.
                close(wt, w1**(1-theta)*wl**theta)
                interp = (w1 @ aL)**(1-theta) * right**theta
                le(wt @ aL, interp)
                le(interp, Z(1)**(1-theta)*right**theta)
                dm, dp = w1 @ lower, w1 @ upper
                le(dm, Z(1))
                le(dp, Z(c))
                le(left, np.outer(caps, Z(1)**(1-theta)*right**theta/levels + dm)
                   + dp[:, None])
                tests += len(caps)*len(levels)
    print("LCT component reports", reports, "groups", groups, "full moduli", tests)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Run python3 -IB check.py [--lean] with assertions enabled")
    paths()
    exact_limits()
    critical_profiles()
    perturbed()
    moduli()
    print("LCT maximum floating equality residual %.6g" % max(errors))
    if sys.argv[1:] == ["--lean"]:
        lean()
