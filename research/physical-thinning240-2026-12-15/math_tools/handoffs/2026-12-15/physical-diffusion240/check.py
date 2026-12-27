"""RHO finite tests in exact rational arithmetic. No sampling or network."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from pathlib import Path
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Diffusion240\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Diffusion240\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 34
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def spectral():
    # On (Z/2)^d, all matrix entries, heat weights and inner products are rational.
    # Use both strictly positive spectra and exact null roots.
    pairs = lags = 0
    for m in (2, 4, 8):
        group = range(m)
        sign = [[(-1)**((x & j).bit_count()) for j in group] for x in group]
        for gap in (0, 1, 4, 13):
            raw = [m * (m-1)//2 + gap, *range(1, m)]
            mu = [F(r, sum(raw)) for r in raw]
            if gap == 0:
                mu = [F(1, m)]*m
            z = [sum(mu[x]*sign[x][j] for x in group) for j in group]
            assert all(0 <= a <= 1 for a in z) and z[0] == 1
            for k in (1, 2, 4, 9):
                n = 4*k
                kernel = [[sum(sign[x][j]*z[j]**s for j in group)/m
                           for x in group] for s in range(1, n+1)]
                assert kernel[0] == mu
                heat = kernel[-1]
                w = [a**n/(m*heat[0]) for a in z]
                overlap = [h/heat[0] for h in heat]
                A = sum(a*(1-b) for a, b in zip(w, z))
                L = sum(t*(1-u)**2 for t, u in zip(mu, overlap))
                q = [sum(w[i ^ j]*(1-z[j]) for j in group) for i in group]
                assert sum(w[i]*q[i] for i in group) == 2*A-L
                chi = sum(a*(1/b-1)**2 for a, b in zip(w, z) if b)
                d1 = sum(w[i]*(q[i]-(1-z[i]))/z[i] for i in group if z[i])
                assert max(F(0), d1-A+L)**2 <= chi*(2*A-L)
                for j in range(1, n):
                    true = [a*b/heat[0] for a, b in zip(kernel[j-1], kernel[n-j-1])]
                    assert sum(true) == 1
                    loss = sum(a*(1-u) for a, u in zip(true, overlap))
                    paired = F(0)
                    for u, v in product(group, repeat=2):
                        a, b = z[u], z[v]
                        if a <= b:
                            continue
                        term = (a**j-b**j)*(a**(n-j)-b**(n-j))
                        assert 0 <= term <= j*(a-b)*(a**(n-1)-b**(n-1))
                        paired += w[u ^ v]*term/(m*heat[0])
                        pairs += 1
                    assert paired == loss <= min(j, n-j)*d1
                    lags += 1
    print("RHO spectral pairs", pairs, "closed lags", lags)


def convolution_powers(mu, count):
    m = len(mu)
    rows = [[F(i == 0) for i in range(m)]]
    for _ in range(count):
        rows.append([sum(mu[j]*rows[-1][(i-j) % m] for j in range(m))
                     for i in range(m)])
    return rows


def split_bridge(m, n, q):
    # A positive symmetric single-share increment on Z/m. Probabilities, not densities.
    mu = [F(1, 3*m)]*m
    mu[0] += F(2, 3)
    powers = convolution_powers(mu, n*q)
    den = powers[n*q][0]
    t = n-1
    path = list(product(range(m), repeat=t))
    columns = list(product(path, repeat=q))
    size = len(columns)
    bridge = {}
    for w in range(m):
        bridge[w] = {y: prod(mu[i] for i in y)*mu[(w-sum(y)) % m]/powers[n][w]
                     for y in path}
        assert sum(bridge[w].values()) == 1
    target, totals = [], []
    for point in columns:
        sums = tuple(sum(y) % m for y in zip(*point))
        totals.append(sums)
        mass = prod(powers[q][i] for i in sums)*powers[q][-sum(sums) % m]/den
        target.append(mass/len(path)**(q-1))
    assert sum(target) == 1
    for j in range(q):
        marginal = {}
        for x, prob in zip(columns, target):
            key = x[:j] + x[j+1:]
            marginal[key] = marginal.get(key, F(0)) + prob
        assert set(marginal.values()) == {F(1, len(path)**(q-1))}
    means, squares = [F(0)]*size, [F(0)]*size
    mass = expected_peak = endpoint_bound = F(0)
    restricted = [F(0)]*size
    kept_mass = kept_peak = kept_bound = F(0)
    kept_count = 0
    terms = []
    for endpoint in product(range(m), repeat=q-1):
        end = endpoint + (-sum(endpoint) % m,)
        weight = prod(powers[n][i] for i in end)/den
        mass += weight
        bound = weight*prod((m*mu[0])**n/(m*powers[n][i]) for i in end)
        endpoint_bound += bound
        retain = all(i != m-1 for i in endpoint)
        if retain:
            kept_mass += weight
            kept_bound += bound
            kept_count += 1
        for shift in product(path, repeat=q-1):
            offsets = shift + (tuple(-sum(v) % m for v in zip(*shift)),)
            law = []
            for point in columns:
                paths = [tuple((a-b) % m for a, b in zip(x, y))
                         for x, y in zip(point, offsets)]
                law.append(prod(bridge[i][v] for i, v in zip(end, paths)))
            assert sum(law) == 1
            prob = weight/len(path)**(q-1)
            terms.append((prob, law))
            expected_peak += prob*size*max(law)
            if retain:
                kept_peak += prob*size*max(law)
            for i, x in enumerate(law):
                means[i] += prob*x
                squares[i] += prob*x*x
                if retain:
                    restricted[i] += prob*x
    assert mass == 1 and means == target
    assert endpoint_bound == (m*mu[0])**(n*q)/(m*den)
    assert kept_peak <= kept_bound == endpoint_bound*F(kept_count, m**(q-1))
    assert 0 < kept_mass < 1 and sum(restricted) == kept_mass
    assert sum(abs(x/kept_mass-y) for x, y in zip(restricted, target)) <= 2*(1-kept_mass)
    assert size*sum(squares) <= expected_peak <= endpoint_bound
    assert sum(w for w, _ in terms) == 1
    # Verify the exact two-draw variance and restricted total variation.
    keep = [i for i, v in enumerate(totals) if sum(v) <= 1]
    missing = 1-sum(target[i] for i in keep)
    expected_tv = error2 = F(0)
    for a, (p, law) in enumerate(terms):
        for b in range(a+1):
            r, other = terms[b]
            weight = p*r*(1 if a == b else 2)
            error = [(x+y)/2-z for x, y, z in zip(law, other, target)]
            expected_tv += weight*sum(map(abs, error))/2
            error2 += weight*sum(x*x for x in error)
    assert error2 == sum(x-y*y for x, y in zip(squares, means))/2
    assert 4*max(F(0), expected_tv-missing)**2 <= len(keep)*error2
    return len(terms), len(terms)*(len(terms)+1)//2, size


def bridges():
    totals = [0, 0, 0]
    for m, n, q in ((2, 4, 2), (3, 3, 2), (2, 3, 3), (3, 2, 3), (2, 2, 4)):
        result = split_bridge(m, n, q)
        totals = [x+y for x, y in zip(totals, result)]
    print("RHO latent product laws", totals[0], "two-draw pairs", totals[1],
          "target entries", totals[2])


def discrete():
    count = 0
    for n, m in product((2, 3, 4, 9, 31), (2, 4, 16, 128)):
        for z in (F(1, 4), F(3, 4), F(99, 100)):
            # One-step reset eigenvalue z. A nonsame step can only follow a reset.
            stay = (1+(m-1)*z)/m
            k = 1+(m-1)*z**n
            assert z**n*m/k <= stay**n*m/k <= 1
            assert 1-z**n*m/k == (1-z**n)/k
            residual = (1-z**n)/k
            assert (1-F(1, m))*(1-residual)**2 == (1-1/k)*(1-residual)
            assert (m-1)*(1-z)*(1-z**(n-1))/(m*k) <= (1-z)/k
            count += 1
    volumes = 0
    for n in range(2, 12):
        for t in range(1, 10):
            d = (n-1)*t
            s = 0
            for b in range(d+1):
                s += comb(d, b)
                assert s <= (1+F(1, n))**d * n**b
                volumes += 1
    print("RHO discrete reset", count, "Hamming volumes", volumes)


def dyadic():
    # Integer exponents and exact bounds at the Poisson splitting scale.
    count = 0
    for ell in range(1, 201):
        assert sum(F(2**((i+1)//2), i*i) for i in range(1, ell+1))**2 <= F(64*2**ell, ell)
        assert F(1, 2*ell) <= sum(F(1, i*i) for i in range(ell, 2*ell))
        for u in (F(1), F(3, 2), F(7, 4)):
            x = u*2**(ell-1)
            assert ell*sum(min(F(2**i), x)/(i*i) for i in range(1, ell+1)) <= 8*x
            count += 1
    print("RHO dyadic clock", count)


def marks():
    # b_j are the transformed group maxima of RHO28. Exhaust the entire
    # dyadic grid, including unresolved ties and an optional empty group zero.
    tables = entries = unresolved = 0
    for q, depth in ((2, 4), (3, 3), (4, 3), (5, 2)):
        size = 2**depth
        for empty in (False, True):
            values = [range(size)]*(q+1)
            if empty:
                values[0] = range(1)
            cells = {}
            for row in product(*values):
                for level in range(1, depth+1):
                    bins = [x >> (depth-level) for x in row]
                    high = max(bins)
                    if bins.count(high) != 1:
                        continue
                    assert high % 2 == 1 and high-1 in bins
                    code = level, high, bins.index(high), bins.index(high-1)
                    cells.setdefault(code, set()).add(row)
                    entries += 1
                    break
                else:
                    assert row.count(max(row)) >= 2
                    unresolved += 1
            for (level, high, winner, witness), members in cells.items():
                allowed = []
                for j in range(q+1):
                    if j == winner:
                        valid = (high,)
                    elif j == witness:
                        valid = (high-1,)
                    else:
                        valid = range(high-1 if j < witness else high)
                    allowed.append([x for x in values[j] if x >> (depth-level) in valid])
                assert members == set(product(*allowed))
                tables += 1
    print("RHO marker rectangles", tables, "resolved grid entries", entries,
          "tied maxima", unresolved)


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    spectral()
    bridges()
    discrete()
    dyadic()
    marks()
    if '--lean' in sys.argv[1:]:
        lean()
