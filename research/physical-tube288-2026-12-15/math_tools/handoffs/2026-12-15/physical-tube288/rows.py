"""Finite checks for Rows and Transport. No sampling of the Wilson field."""
from collections import Counter
from itertools import product
from fractions import Fraction
from pathlib import Path
import re
import numpy as np


def close(a, b, tol=2e-11):
    if np.max(np.abs(a - b)) > tol:
        raise AssertionError(np.max(np.abs(a - b)))


def exp_self(a):
    close(a, a.conj().T)
    values, vectors = np.linalg.eigh(a)
    return (vectors * np.exp(values)) @ vectors.conj().T


def exp_skew(a):
    close(a, -a.conj().T)
    values, vectors = np.linalg.eigh(1j * a)
    return (vectors * np.exp(-1j * values)) @ vectors.conj().T


def generators(j):
    steps = np.arange(1, j + 1)
    plus = np.diag(np.sqrt(steps * (j + 1 - steps)), 1)
    return [1j * (plus + plus.T), plus - plus.T, 1j * np.diag(j - 2 * np.arange(j + 1))]


def rep_checks(gxx, gyy, gxy, beta=24):
    rng = np.random.default_rng(288)
    # Common increments, including a shared noncommuting rotation.
    angles = rng.normal(0, .26, (14, 2, 3))
    for j in range(1, 6):
        d = j + 1
        a = generators(j)
        lam = j * (j + 2)
        close(sum(t @ t for t in a), -lam * np.eye(d))
        left = [np.kron(t, np.eye(d)) for t in a]
        right = [-np.kron(np.eye(d), t.T) for t in a]
        diagonal = sum((l + r) @ (l + r) for l, r in zip(left, right))
        joint = sum(gxx * l @ l + gyy * r @ r + gxy * (l @ r + r @ l)
                    for l, r in zip(left, right))
        gamma = gxx + gyy - 2 * gxy
        close(joint, -lam * gamma * np.eye(d * d) + gxy * diagonal)
        k = exp_self(diagonal * gxy / (2 * beta))
        close(exp_self(joint / (2 * beta)), np.exp(-lam * gamma / (2 * beta)) * k)
        v = np.eye(d).ravel() / np.sqrt(d)
        close(k @ v, v)
        close(np.linalg.eigvalsh(diagonal),
              np.sort(np.repeat([-4 * r * (r + 1) for r in range(d)], 2 * np.arange(d) + 1)))
        z, w = v.copy(), v.copy()
        uprod, tprod = np.eye(d), np.eye(d)
        cost = np.linalg.norm(np.eye(d * d) - k, 2)
        reverse_bound = 0.0
        for h, (x, y) in enumerate(angles[::-1], 1):
            u = exp_skew(sum(c * gen for c, gen in zip(x, a)))
            t = exp_skew(sum(c * gen for c, gen in zip(y, a)))
            joint_u = np.kron(u, t.conjugate())
            uprod, tprod = u @ uprod, t @ tprod
            z, w = joint_u @ z, k @ joint_u @ w
            close(z, (uprod @ tprod.conj().T).ravel() / np.sqrt(d))
            err = np.linalg.norm(z - w)
            assert err**2 <= h * cost * (1 - np.linalg.norm(w)**2) + 1e-10
            reverse_bound += cost * np.linalg.norm(z - v)
            assert err <= reverse_bound + 1e-10
        print(f"j={j} dim={d} gamma={gamma:.9f} steps={h} joint_product_error={err:.9f}")


def green_pair():
    sites = list(product(range(-2, 3), repeat=3))
    lap = np.array([[6 * (x == y) - (sum(abs(a-b) for a, b in zip(x, y)) == 1)
                     for y in sites] for x in sites], dtype=float)
    inv = np.linalg.inv(lap)
    i, k = sites.index((0, 0, 0)), sites.index((1, 0, 0))
    close(6 * (inv[i, i] - inv[i, k]), 1.)
    assert inv[i, i] != inv[k, k] and inv[i, k] > 0
    return inv[i, i], inv[k, k], inv[i, k]


def stage(n, d, r):
    """Check uniform marginal and occupancy for one extension stage."""
    counts, start, end = Counter(), Counter(), Counter()
    ntot = d * r * r
    b0 = (n - 1) // 2
    for y, z, cut in product(range(r), range(r), range(1, d + 1)):
        p = [0, d*y//r-b0, d*z//r-b0]
        start[tuple(p[1:])] += 1
        seen = set()
        for axis, stop in ((0, cut), (1, 2*d*y//r-b0), (2, 2*d*z//r-b0), (0, d)):
            assert p[axis] <= stop
            while p[axis] < stop:
                link = (tuple(p), axis)
                assert link not in seen
                seen.add(link)
                counts[link] += 1
                p[axis] += 1
        end[tuple(p[1:])] += 1
    assert len(start) == d*d and set(start.values()) == {ntot // (d*d)}
    assert len(end) == (2*d)**2 and set(end.values()) == {ntot // ((2*d)**2)}
    maxp = Fraction(max(counts.values()), ntot)
    energy = Fraction(sum(x*x for x in counts.values()), ntot**2)
    assert maxp <= Fraction(1, d*d) and energy <= Fraction(3, d)
    print(f"n={n} d={d} r={r} cases={ntot} max_probability={maxp} occupancy={energy}")


def local_links():
    here = Path(__file__).resolve().parent
    for path in here.glob("*.md"):
        for target in re.findall(r"\]\(([^)]+\.md)\)", path.read_text()):
            if target.startswith(("https://", "http://")):
                continue
            assert (here / target).is_file(), (path, target)


if __name__ == "__main__":
    assert __debug__
    rep_checks(*green_pair())
    for n in (3, 5, 7):
        for d in (n, 2*n):
            stage(n, d, 4*n)
    local_links()
