"""Exact finite tests for OR. Counting measure, two commuting involutions."""
from fractions import Fraction as F
from itertools import product
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    path = here / "Audit.lean"
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )
    print(proc.stdout, end="")
    proc.check_returncode()
    checks = re.findall(r"'Orbits201\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checks.extend((name, "") for name in re.findall(
        r"'Orbits201\.(\w+)' does not depend on any axioms", proc.stdout))
    declared = re.findall(r"^theorem (\w+)", path.read_text(), re.MULTILINE)
    assert declared and sorted(declared) == sorted(name for name, _ in checks)
    assert all(not ax or set(ax.split(", ")) <= {"Classical.choice", "Quot.sound", "propext"}
               for _, ax in checks)


# The state is (block, centre, translation), in that bit order.
S = range(8)
PAIRS = tuple(product(S, repeat=2))
C, T, BOTH = (0, 2), (0, 1), (0, 1, 2, 3)


def matrix(entry):
    return tuple(tuple(F(entry(i, j)) for j in S) for i in S)


def compose(a, b):
    return matrix(lambda i, j: sum(a[i][k] * b[k][j] for k in S))


def pointwise(a, b):
    return matrix(lambda i, j: a[i][j] * b[i][j])


def ratio(a, b):
    return matrix(lambda i, j: a[i][j] / b[i][j])


def inner(a, b):
    return sum(a[i][j] * b[i][j] for i, j in PAIRS)


def average(a, group):
    return matrix(lambda i, j: sum(a[i ^ g][j ^ h] for g, h in product(group, repeat=2))
                  / len(group)**2)


def projected_test(one, hard):
    # The small example has v0=1/4 and three symmetric placements.
    two = compose(one, one)
    four = compose(two, two)
    marked = pointwise(one, hard)
    pair = compose(marked, marked)
    left = compose(two, pair)
    right = compose(pair, two)
    middle = compose(compose(one, pair), one)
    d = matrix(lambda i, j: (left[i][j] + right[i][j] + 2*middle[i][j]) / 4)
    h = ratio(average(d, T), average(four, T))
    assert average(pointwise(four, h), T) == average(d, T)
    assert average(ratio(d, four), T) != h
    return four, d, h


def bridge(u, cube, x, y):
    return matrix(lambda i, j: u[x][i] * u[i][j] * u[j][y] / cube[x][y])


def original_bridge():
    # Strictly positive and positive definite by its sum of equivalence kernels
    # and a positive diagonal. Both simultaneous actions preserve every step.
    one = matrix(lambda i, j: 1 + (64 + 36*(i >> 2))*(i == j)
                 + 2*((i & 2) == (j & 2)) + 3*((i & 1) == (j & 1))
                 + 6*(i >> 2 == j >> 2) + 5*(i >> 1 == j >> 1))
    J = matrix(lambda i, j: (i & 2) == (j & 2) == 0 and (i & 1) == (j & 1))
    B = matrix(lambda i, j: (i < 4 and j < 4) or
               ((i >> 2 != j >> 2) and (i & 1) == (j & 1)))
    assert average(B, C) == B and average(B, T) != B
    u, d, H = projected_test(one, J)
    uc, _, bp = projected_test(average(one, C), B)
    assert uc == average(u, C) and bp == average(bp, BOTH)
    u0, u0c = average(u, T), average(uc, T)
    tau = F(9, 10)
    gate = matrix(lambda i, j: u0[i][j] >= tau*u0c[i][j])
    assert any(not gate[i][j] and H[i][j] > 0 for i, j in PAIRS)
    W = matrix(lambda i, j: max(H[i ^ g][j ^ h] * gate[i ^ g][j ^ h]
                                 for g, h in product(C, repeat=2)))
    f = tuple(F(7 if not i & 2 else 1, 10) if i < 4 else F(0) for i in S)
    fc = tuple(F(1, 2) if i < 4 else F(0) for i in S)
    G = tuple(F(1, 4) if i < 4 else F(1) for i in S)
    A = tuple(G[i] <= fc[i] + sum(f[i ^ g] for g in C) for i in S)
    assert sum(z*z for z in f) == sum(z*z for z in fc) == 1
    assert any(A) and not all(A)
    Hstar = matrix(lambda i, j: max(bp[i][j], W[i][j]) if A[i] or A[j] else 0)
    assert average(Hstar, BOTH) == Hstar
    assert any(Hstar[i][j] > bp[i][j] for i, j in PAIRS)
    assert any(Hstar[i][j] > W[i][j] for i, j in PAIRS)
    assert any(not Hstar[i][j] and W[i][j] > 0 for i, j in PAIRS)
    # The price is paid on the translated density, not on the raw centre label.
    for i, j in PAIRS:
        price = sum(u0[i ^ g][j ^ h]**2 * H[i ^ g][j ^ h] for g, h in product(C, repeat=2))
        assert tau**2 * u0c[i][j]**2 * W[i][j] <= price
    assert sum(u0[i][j]**2*H[i][j]*(1-bp[i][j]) for i, j in PAIRS) <= sum(
        u[i][j]**2 * H[i][j]*(1-bp[i][j]) for i, j in PAIRS)
    # Exact pair readouts using two independent ways to integrate the original bridge.
    square = compose(u, u)
    cube, ccube = compose(square, u), compose(compose(uc, uc), uc)
    X = inner(u, cube)
    pi = matrix(lambda x, y: u[x][y]*cube[x][y]/X)
    raw = {(x, y): bridge(u, cube, x, y) for x, y in PAIRS}
    zeta = matrix(lambda x, y: inner(raw[x, y], Hstar))
    old = matrix(lambda x, y: inner(raw[x, y], H))
    assert ratio(compose(compose(u, pointwise(u, Hstar)), u), cube) == zeta
    assert inner(pi, zeta) == inner(pi, Hstar)
    assert any(old[x][y] > 2*zeta[x][y] for x, y in PAIRS)
    assert any(old[x][y] < zeta[x][y] for x, y in PAIRS)
    # The two error sources are paid under the ORIGINAL U cubed denominator.
    loss = sum(f[x]*G[y]*cube[x][y]*max(0, old[x][y]-zeta[x][y]) for x, y in PAIRS)
    uf = tuple(sum(u[i][j]*f[j] for j in S) for i in S)
    ug = tuple(sum(u[i][j]*G[j] for j in S) for i in S)
    drop = sum(uf[i]*ug[j]*u[i][j]*H[i][j]*(1-gate[i][j]) for i, j in PAIRS)
    cut = sum(uf[i]*ug[j]*d[i][j] for i, j in PAIRS if not A[i] and not A[j])
    assert drop == sum(uf[i]*ug[j]*u0[i][j]*H[i][j]*(1-gate[i][j]) for i, j in PAIRS)
    assert cut == sum(uf[i]*ug[j]*u[i][j]*H[i][j]
                      for i, j in PAIRS if not A[i] and not A[j])
    assert drop <= tau * sum(uf[i]*ug[j]*u0c[i][j] for i, j in PAIRS)
    assert 0 < loss <= drop + cut
    for x, y in PAIRS:
        assert cube[x][y]*zeta[x][y] <= sum(
            u[x][i]*square[i][y] + square[x][i]*u[i][y] for i in S if A[i])
        assert all(zeta[x][y] == zeta[x ^ g][y ^ g] for g in BOTH)
        new = average(raw[x, y], BOTH)
        assert inner(new, Hstar) == zeta[x][y]
        # Reweighting the relative centre by the return arc gives a different bridge.
        quotient = inner(bridge(uc, ccube, x, y), Hstar)
        weighted = sum(cube[x][y ^ g]*zeta[x][y ^ g] for g in C) / (2*ccube[x][y])
        assert weighted == quotient
    x, y = max(PAIRS, key=lambda xy: abs(zeta[xy[0]][xy[1]] - zeta[xy[0]][xy[1] ^ 2]))
    fixed, shifted = zeta[x][y], zeta[x][y ^ 2]
    quotient = inner(bridge(uc, ccube, x, y), Hstar)
    assert min(fixed, shifted) < quotient < max(fixed, shifted)
    # A derivative of the normalized bridge induced by moving the first row
    # on the line joining u[x] to u[x xor 2].  No finite differencing.
    k = raw[x, y]
    dk = matrix(lambda i, j: cube[x ^ 2][y]/cube[x][y] * (raw[x ^ 2, y][i][j]-k[i][j]))
    ko, dko = average(k, BOTH), average(dk, BOTH)
    assert sum(dko[i][j] for i, j in PAIRS) == 0
    fisher, coarse = inner(dk, ratio(dk, k)), inner(dko, ratio(dko, ko))
    dzeta = inner(dko, Hstar)
    assert dzeta == inner(dk, Hstar)
    assert 0 < dzeta**2 <= fixed*(1-fixed)*coarse and coarse < fisher
    assert fisher-coarse == sum(k[i][j]*(dk[i][j]/k[i][j]-dko[i][j]/ko[i][j])**2
                                for i, j in PAIRS)
    print(f"OR  fixed z=({x},{y}): {fixed}, relative flip {shifted}, reweighted {quotient}")
    print("OR  all 64 original bridges, support and gate bounds, strict Fisher loss passed")


def margins():
    # A low-weight representative contaminates the maximum without the gate.
    tiny, tau = F(1, 100), F(1, 2)
    v = (1+tiny)/2
    assert tiny < tau*v and tau**2*v**2 > tiny**2
    assert v**2/tiny**2 == F(10201, 4)
    a0, angle, s = F(21, 64), F(49, 768), F(4, 7)
    assert angle*(2+F(8, 5)*(2-s)) == a0-2*angle*(1-s) == F(35, 128)
    assert F(35, 128)-2*angle == F(7, 48)
    assert 1-s/8 == F(13, 14) and F(15, 16)-F(13, 14) == F(1, 112)
    print("OR  ungated price ratio 10201/4, exact exponent balance passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("expected an optional --lean")
    original_bridge()
    margins()
    if "--lean" in sys.argv:
        lean()
    print("OR finite checks passed. No asymptotic Wilson estimate was sampled.")
