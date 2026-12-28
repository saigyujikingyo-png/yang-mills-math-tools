"""Finite checks for SLW. No production data or writes to the Lean project."""

from itertools import combinations, permutations, product
from math import comb, factorial
import os
from pathlib import Path
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def near(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-10, atol=2e-10)


def reconnect():
    rng = np.random.default_rng(404256)
    total = rank = strict = 0
    for n in (2, 3, 4):
        # Each full end has four states. Its two private halves have two each.
        rows = np.indices((4,) * (2*n), dtype=np.int64).reshape(2*n, -1)
        U, V = rows[:n], rows[n:]
        for _ in range(4):
            K = rng.integers(1, 4, size=(2, 2))
            whole = np.kron(K, K)
            f = rng.integers(1, 4, 4)
            cap = np.outer(f, f)
            T = np.minimum(rng.integers(1, 10, (4, 4)), cap)
            t = int((whole * cap).sum())
            weight = cap[U[0], V[0]] * T[U[1:], V[1:]].prod(axis=0)
            upper = cap[U, V].prod(axis=0)
            for perm in permutations(range(n)):
                if perm[0] == 0:
                    continue
                pi = np.array(perm)
                recon = whole[U, V[pi]].prod(axis=0)
                assert int((upper * recon).sum()) == t**n
                paid = int((weight * recon).sum())
                assert 0 < paid <= t**n
                strict += int(paid < t**n)
                total += len(recon)
                # The common denominator of the replacement only uses copies 2..n.
                # Verify the two remaining factors by checking all 2 by 2 minors.
                labels = np.indices((2,) * (2*n)).reshape(2*n, -1)
                a, b = labels[:n], labels[n:]
                D = K[a, b[pi]].prod(axis=0)
                table = D.reshape((2,) * (2*n)).swapaxes(1, n).reshape(2, 2, -1)
                assert np.all(table[0, 0] * table[1, 1] == table[0, 1] * table[1, 0])
                rank += table.shape[-1]
    assert strict > 12
    print("SLW6–8  reconnected terms, rank tests, strict bounds", total, rank, strict)


def mirror_and_forcing():
    rng = np.random.default_rng(816256)
    mirrors = ties = tested = 0
    for _ in range(500):
        wall = rng.integers(1, 15, 8)
        high = rng.integers(0, 2, 8)
        hit = rng.integers(0, 12, 8)
        p = int((wall * high) @ hit)
        joint = int((wall * high) @ (hit*hit))
        assert p*p <= joint * int(wall.sum())
        mirrors += 1
    for n in range(2, 7):
        perms = np.array(list(permutations(range(n))))
        slots = np.arange(n)
        all_masks = []
        for k in range(1, n+1):
            for subset in combinations(range(n), k):
                mask = np.isin(slots, subset)
                rows = perms[np.all(perms[:, ~mask] == slots[~mask], axis=1)]
                assert len(rows) == factorial(k)
                all_masks.append((mask, rows))
        for rep in range(24):
            # Ties and nonidentity optima are both intentional.
            K = rng.integers(1, 2 + rep % 4, (n, n))
            scores = K[slots, perms].prod(axis=1)
            best = perms[scores == scores.max()]
            ties += int(len(best) > 1)
            for mask, rows in all_masks:
                forced = np.all(best == best[0], axis=0)
                count = (np.all(rows[:, mask] == best[0, mask], axis=1).sum()
                         if np.all(forced[mask]) else 0)
                assert count <= 1
                tested += len(rows)
    assert ties > 10
    print("SLW9,12  mirrors, tied optima, relabelings", mirrors, ties, tested)


def factorial_check():
    # Exhaust the conditional joint law on binary pairs, with integer weights.
    rng = np.random.default_rng(777256)
    tested = strict = 0
    for n in range(2, 6):
        pairs = np.indices((4,) * n).reshape(n, -1)
        a, b = pairs // 2, pairs % 2
        for trial in range(12):
            p = rng.integers(1, 12, size=(2, 2))
            K = rng.integers(1, 8, size=(2, 2))
            score = np.vstack([K[a, b[list(perm)]].prod(axis=0)
                               for perm in permutations(range(n))])
            best = score == score.max(axis=0)
            moved = np.array([perm[0] != 0 for perm in permutations(range(n))])
            forced = ~best[moved].any(axis=0)
            den = int(p.sum())
            weight = p[a, b].prod(axis=0)
            assert int(weight.sum()) == den**n
            for u, v in ((1, 2), (1, 1), (3, 2)):
                low = (p[a[0], b[0]] * den * v <=
                       p.sum(axis=1)[a[0]] * p.sum(axis=0)[b[0]] * u)
                numerator = int(weight[low & forced].sum())
                for k in range(1, n+1):
                    left = n * numerator * v**k * factorial(k)
                    right = den**n * (k*v**k*factorial(k) + n*comb(n, k)*u**k)
                    assert left <= right
                    strict += int(numerator > 0 and right < n*den**n*v**k*factorial(k))
                    tested += 1
    assert strict > 0
    print("SLW12  factorial bounds, nonzero events with bound below one", tested, strict)


def heat():
    rng = np.random.default_rng(888256)
    tested = 0
    for n in range(2, 12):
        for _ in range(15):
            edges = rng.random((n, n))
            edges = edges + edges.T
            eig, vectors = np.linalg.eigh(np.diag(edges.sum(axis=1)) - edges)
            eig[0] = 0.0

            def kernel(t):
                return (vectors * np.exp(-eig*t)) @ vectors.T

            def trace(t):
                return np.exp(-eig*t).sum()

            d, c0 = rng.uniform(.2, 3., 2)
            V = kernel(d) * rng.random((n, n))**4
            assert np.all(V >= 0)
            L0 = (V*kernel(c0)).sum()
            for ratio, J in product((.34, .5, .75, .98), (1, 5, 100)):
                a = ratio*c0
                f = kernel(a)
                z = np.minimum(f, J*V)
                left = (z*(kernel(c0-a) @ z)).sum()
                assert left <= J*L0 + 1e-11
                assert (z*z).sum()**2 <= trace(3*a-c0)*J*L0 + 1e-11
                rhs = trace(2*d)**.5 * (trace(3*a-c0)*J*L0)**.25 + trace(2*a)/J
                assert (V*f).sum() <= rhs + 1e-11
                tested += 1
    print("SLW13  positive-time comparisons", tested)


def inverse_cross():
    rng = np.random.default_rng(666256)
    checked = identities = unequal = 0
    for _ in range(16):
        # Gram in the two reflected half histories and PSD in the time slices.
        K = rng.integers(1, 10, (2, 2)).astype(float)
        factors = rng.random((3, 2, 3))
        R = sum(np.kron(g @ g.T, g @ g.T) for g in factors)
        half = factors @ factors.transpose(0, 2, 1)
        A = (half * K).sum(axis=(1, 2))
        B = rng.random(3)**2
        unequal_p = K * (half * B[:, None, None]).sum(axis=0) / (A @ B)
        near(unequal_p.sum(), 1.)
        full = np.kron(K, K)
        mass = (R*full).sum()
        near(A @ A, mass)
        f = np.sqrt(R.diagonal())
        cap = (f @ full @ f) / mass
        split_cap = np.sqrt((f @ full @ f) * (B @ B)) / (A @ B)
        p = (R*full/mass).reshape(2, 2, 2, 2).sum(axis=(1, 3))
        for n in range(2, 6):
            labels = np.indices((4,) * n).reshape(n, -1)
            a, b = labels//2, labels % 2
            wt = p[a, b].prod(axis=0)
            unequal_wt = unequal_p[a, b].prod(axis=0)
            denom = K[a, b].prod(axis=0)
            for perm in permutations(range(n)):
                ratio = K[a, b[list(perm)]].prod(axis=0)/denom
                # Full reattachment with all n copies true is a product of
                # traces of (R.T @ full/mass) to the respective cycle lengths.
                todo = set(range(n))
                reattached = 1.
                while todo:
                    i = min(todo)
                    length = 0
                    while i in todo:
                        todo.remove(i)
                        i = perm[i]
                        length += 1
                    reattached *= np.trace(np.linalg.matrix_power(R.T @ full/mass, length))
                assert (wt @ ratio)**2 <= reattached + 1.e-10
                assert reattached <= cap**n + 1.e-10
                assert wt @ (ratio**(2/n)) <= cap + 1.e-10
                assert unequal_wt @ (ratio**(1/n)) <= split_cap + 1.e-10
                unequal += 1
                checked += 1
                if perm == (1, 0):
                    independent = np.outer(p.sum(axis=1), p.sum(axis=0))
                    near(-.5 * wt @ np.log(ratio), ((p-independent)*np.log(K)).sum())
                    identities += 1
    print("SLW14a–c  equal and unequal widths, log-score identities",
          checked, unequal, identities)


def information():
    rng = np.random.default_rng(239256)
    spectral = chain = labels = 0
    for m, n in product(range(2, 9), range(2, 7)):
        for _ in range(6):
            base = rng.exponential(size=(m, n, 3))**3
            base /= base.sum()
            p = base.sum(axis=2)
            alpha, beta = p.sum(axis=1), p.sum(axis=0)
            ll = np.log(p / np.outer(alpha, beta))
            sing = np.linalg.svd(np.sqrt(p), compute_uv=False)
            for threshold in (0., .5, 1., 2.):
                high = ll > threshold
                for b in range(1, min(m, n)+1):
                    D = rng.normal(size=(m, b)) @ rng.normal(size=(b, n))
                    D /= np.abs(D).sum()
                    overlap = np.minimum(p, np.abs(D))[high].sum()
                    bound = np.exp(-threshold/2) * b**.5
                    assert overlap <= bound + 1e-10
                    assert np.linalg.norm(sing[:b]) <= p[~high].sum()**.5 + bound + 1e-10
                    spectral += 1
            # Wall gap G is the last coordinate. The before/after wall data are fixed.
            ag = base.sum(axis=1, keepdims=True)
            bg = base.sum(axis=0, keepdims=True)
            g = ag.sum(axis=0, keepdims=True)
            ab = p[:, :, None]
            iab_g = np.log(base*g/(ag*bg))
            iag_b = np.log(base*beta[None, :, None]/(ab*bg))
            ibg_a = np.log(base*alpha[:, None, None]/(ab*ag))
            near(iab_g - ll[:, :, None], iag_b - np.log(ag/(g*alpha[:, None, None])))
            near(iab_g - ll[:, :, None], ibg_a - np.log(bg/(g*beta[None, :, None])))
            chain += 2*base.size
            (x, y) = np.indices(p.shape)
            x, y = x//2, y//2
            coarse = np.zeros(((m+1)//2, (n+1)//2))
            np.add.at(coarse, (x, y), p)
            ac, bc = coarse.sum(axis=1)[x], coarse.sum(axis=0)[y]
            info = np.log(coarse[x, y]/(ac*bc))
            loss = -np.log(alpha[:, None]/ac) - np.log(beta[None, :]/bc)
            assert np.all(ll-info <= loss+1e-10)
            labels += p.size
    print("SLW16–19  low-rank bounds, chain identities, finite labels", spectral, chain, labels)


def forbidden():
    # In the product law the two endpoints are independent even for large d.
    # Exhaust all support sizes of the disjoint projections at each coordinate.
    count = pairs = 0
    for d in range(2, 21):
        n = d*d
        D = n**d
        bad = D * (D-(n-1)**d)
        assert bad*d <= D*D
        for a in range(n+1):
            for b in range(n+1-a):
                assert 4*a*b <= n*n
                count += 1
    d = 2
    words = list(product(range(d*d), repeat=d))
    same = np.array([[int(any(x == y for x, y in zip(a, b)))
                      for a in words] for b in words])
    # K is exponential in this mask. Equal crossed and original products
    # correspond exactly to equal sums of exponents.
    for a, b, x, y in product(range(len(words)), repeat=4):
        if same[a, b] + same[x, y] == same[a, y] + same[x, b]:
            pairs += 1
    assert 0 < pairs < len(words)**4
    print("SLW19a  coordinate supports, cross-ratio ties", count, pairs)


def wires():
    counts = powers = 0
    for n in (2, 3, 4, 5):
        I = np.eye(n)
        eq = I.reshape(-1)
        Q = (np.outer(eq, eq)/n + np.outer(1-eq, 1-eq)/(n*(n-1)))
        J = np.full_like(I, 1/n)
        uniform = np.kron(J, J)
        perms = [I[list(p)] for p in permutations(range(n))]
        eps = 1./7
        lam = (1-eps)**2/2
        T = np.zeros_like(Q)
        for p, q in product(perms, repeat=2):
            W = (1-eps)*(p+q)/2 + eps*J
            T += np.kron(W, W)
            counts += 1
        T /= len(perms)**2
        near(T, (1-lam)*uniform+lam*Q)
        for d, c in product(range(1, 9), repeat=2):
            A = np.linalg.matrix_power(T, d)
            B = np.linalg.matrix_power(T, c)
            near(B, (1-lam**c)*uniform + lam**c*Q)
            near(np.trace(A @ B), 1+lam**(d+c))
            near(np.trace(A @ Q), 1+lam**d)
            tv = (lam**c * np.trace(A @ Q))/np.trace(A @ B)
            assert tv <= 2*lam**c + 1e-11
            powers += 1
    print("SLW20–22  permutation pairs, periodic closures", counts, powers)


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'SideLaw256\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'SideLaw256\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 31
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]) or not __debug__:
        sys.exit("Use python3 -IB check.py [--lean] with assertions enabled")
    reconnect()
    mirror_and_forcing()
    factorial_check()
    heat()
    inverse_cross()
    information()
    forbidden()
    wires()
    if "--lean" in sys.argv:
        lean()
    print("SLW256 checks passed")
