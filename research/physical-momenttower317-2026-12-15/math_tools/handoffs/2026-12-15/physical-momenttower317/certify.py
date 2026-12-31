"""Finite periodic counterexamples to the proposed stronger trace bound.

Run with OPENBLAS_NUM_THREADS=1 python3 -IB certify.py.  No project imports.
Floating point supplies candidates for Gershgorin only.  Arithmetic in all
certificate inequalities is integral.  A denotes one lattice row.
"""
from itertools import product
from fractions import Fraction
import numpy as np


def tilted(x, parity, r, q, den):
    """Reduced one-row transfer at B=2, scaled by den**(2*x)."""
    strings = list(product([0, 1], repeat=x-1))

    def entry(b, a, c):
        ph = (c ^ parity) + sum(i ^ j ^ c ^ parity for i, j in zip(a, b))
        pv = (b[0] ^ c ^ parity) + sum(i ^ j for i, j in zip(b, b[1:])) + (a[-1] ^ c)
        return r**ph * q**pv * den**(2*x-ph-pv)

    return np.array([[entry(b, a, 0) + entry(b, a, 1) for a in strings]
                     for b in strings], dtype=object)


def closed(x, r, q, den):
    """Use the opposite transfer direction with the unshifted and shifted trace."""
    strings = list(product([0, 1], repeat=6))

    def entry(u, d, l):
        v, ph = l, 0
        for i, j in zip(u, d):
            ph += v
            v ^= i ^ j
        pv = sum(u)
        return int(v == l) * q**ph * r**pv * den**(12-ph-pv)

    w = np.array([[entry(u, d, 0) + entry(u, d, 1) for d in strings]
                  for u in strings], dtype=object)
    z = np.linalg.matrix_power(w, x)
    plain = np.trace(z)
    angled = sum(z[i, strings.index(s[2:] + s[:2])] for i, s in enumerate(strings))
    return plain, angled


def integer_approx(z, factor):
    def part(x):
        return np.rint(x * factor).astype(np.int64).astype(object)
    return part(z.real), part(z.imag)


def inf_bound(re, im):
    return max(np.sum(abs(re)+abs(im), axis=1))


def certificate(a, scale):
    """Bound ||S^-1 (a/scale) S - diag(L)|| in the complex infinity norm."""
    den = 10**11
    radius_inv = 10**5
    values, vec = np.linalg.eig(a.astype(float) / scale)
    idx = np.argmax((values**3).imag)
    l, m = integer_approx(values, den)
    s, t = integer_approx(vec, den)
    p, q = integer_approx(np.linalg.inv(vec), den)
    # All arrays here contain arbitrary-size Python integers.
    j = np.eye(len(a), dtype=int).astype(object)
    defect = inf_bound(p@s - q@t - den**2*j, p@t + q@s)
    ar, ai = a@s, a@t
    error = inf_bound(p@ar - q@ai - scale*den*(j*l),
                      p@ai + q@ar - scale*den*(j*m))
    ln = max(abs(l)+abs(m))
    assert defect < den**2
    assert radius_inv * (den*error + scale*defect*ln) < den*scale*(den**2-defect)
    for k in range(len(a)):
        if k != idx:
            sep2 = (l[idx]-l[k])**2 + (m[idx]-m[k])**2
            assert radius_inv**2 * sep2 > 4*den**2
    # A single separated disk contains a root.  Its conjugate is distinct.
    delta = den // radius_inv
    assert delta*radius_inv == den
    assert l[idx] > delta and m[idx] > delta
    lo = 3*(l[idx]-delta)**2*(m[idx]-delta) - (m[idx]+delta)**3
    assert lo > 0
    return (l[idx], m[idx], den), Fraction(4*lo**2, den**6)


def run(x, r, q, den):
    scale = den**(2*x)
    plain, angled = closed(x, r, q, den)
    a0, a1 = [tilted(x, eps, r, q, den) for eps in (0, 1)]
    assert sum(np.trace(np.linalg.matrix_power(a, 6)) for a in (a0, a1)) == angled
    center, gain = certificate(a1, scale)
    lower = (angled + gain*scale**6) / plain
    assert lower > {4: Fraction(100237,100000), 8: Fraction(100460,100000)}[x]
    print(f"X={x}  center={center}  radius=1/100000")
    print(f"Tr D_6={plain} / {scale**6}")
    print(f"Tr M^2={angled} / {scale**6}")
    print(f"certified lower ratio = {lower} (~{float(lower):.9f})")
    vals = np.concatenate([np.linalg.eigvals(a.astype(float)/scale) for a in (a0, a1)])
    print(f"numerical full ratio = {sum(abs(vals)**6)*scale**6/plain:.9f}")


if __name__ == "__main__":
    run(4, 1, 4, 8)
    run(8, 1, 1, 3)
