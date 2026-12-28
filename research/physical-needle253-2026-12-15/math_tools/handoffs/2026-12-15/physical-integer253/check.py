"""INT. Deterministic arithmetic and finite path checks, no data or output files."""
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, prod
from pathlib import Path
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib cache needed by --lean")
    target = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", version, "lean", "-j2",
                           "-DwarningAsError=true", str(target)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Integer253\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((n, "") for n in re.findall(
        r"'Integer253\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", target.read_text(), flags=re.MULTILINE)
    assert len(names) == 45 and sorted(n for n, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)
    print("INT Lean", len(names), "named theorems, allowed axioms only")


def windows():
    count = repeats = pads = 0
    for n, j, k in product(range(100, 151, 3), range(2, 8), (7, 31, 83)):
        T, H = F(n, 5), F(j, 4)
        Q = ceil(T/(2*H))
        s0 = T/Q
        assert 0 <= 2*H-s0 < 4*H**2/T
        Tk = F(round(k*T), k)
        Hk = F(2*ceil(k*H/2), k)
        s = F(4*(k*s0//4), k)
        assert s <= s0 and abs(Tk-Q*s) <= F(1+4*Q, k)
        eta = (2*Hk-s)/4
        assert eta >= 0 and (eta*k).denominator == 1 and s/2+2*eta == Hk
        # Exact shape positions; include short neighbouring gaps with equal slopes.
        xs = [F(0), F(1, 2), F(2), F(3), T/2, T/2+1, T-1, T]
        ns = [x//s0 for x in xs]
        ds = [x-b*s0 for x, b in zip(xs, ns)]
        assert ns[0] == 0 and ns[-1] == Q and ds[-1] == 0
        assert all(0 <= d < s0 for d in ds)
        for r in (s0, 4, 9, 81):
            moved = [b*r+d for b, d in zip(ns, ds)]
            assert moved[-1] == Q*r and moved[0] == 0
            for i in range(len(xs)-1):
                b = ns[i+1]-ns[i]
                repeats += int(b == 0)
                gap = xs[i+1]-xs[i]-F(1, 4)
                assert gap >= F(1, 4) and 0 <= b <= 1+(gap+F(1, 4))/s0
                assert moved[i+1]-moved[i]-F(1, 4) == gap+b*(r-s0)
                assert (moved[i]-ns[i]*r) == ds[i]
                count += 1
        for a, b in product(range(4), repeat=2):
            # Energies are log(2)*k times a,b. Padding is a true integer step.
            K = lambda L, u: F(1, 2**(int(k*L)*u))
            raw = F(a-b+1, 7)
            val = K(eta, a)*raw*K(eta, b)
            assert val**2 == K(eta*2, a+b)*raw**2 <= raw**2
            pads += 1
    assert repeats > 0
    print("INT3-12 gaps", count, "zero slopes", repeats, "heat paddings", pads)


def add(z, w):
    return z[0]+w[0], z[1]+w[1]


def mul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def phase(n):
    return ((1, 0), (0, 1), (-1, 0), (0, -1))[n % 4]


def plus(terms):
    z = 0, 0
    for w in terms:
        z = add(z, w)
    return z


def matmul(A, B):
    return [[plus(mul(a, b) for a, b in zip(row, col))
             for col in zip(*B)] for row in A]


def paths():
    # Four roots, p measured in units of 2*pi/T, Boltzmann factors 2^(-E).
    labels = (0, 1, -1, 2)
    energies = (0, 1, 3, 4)
    states = range(len(labels))
    hits = folded = matrices = tails = variation = 0
    for m in (2, 3, 4):
        def coeff(j, a, b):
            return F((3*(j+2)*a+(j+1)*b+5*a*b+4) % 11-5, 24)

        def freq(a, b):
            return (labels[a]-labels[b]+2) % 4-2

        def edge(j, a, b):
            return coeff(j, a, b)*F(1, 2**((1+j % 2)*energies[b]))

        table = []
        mass_table = []
        max_norm = [F(0)]*(2*m+1)
        for path in product(states, repeat=m):
            pairs = list(zip(path, path[1:]+path[:1]))
            p = tuple(freq(a, b) for a, b in pairs)
            E = sum(energies[a] for a in path)
            C = prod(edge(j, a, b) for j, (a, b) in enumerate(pairs))
            assert sum(p) % 4 == 0 and (sum(map(abs, p)) >= 4 or sum(p) == 0)
            table.append((p, E, C))
            # Signed two-record factors with an arbitrary joint threshold test.
            measures = [(coeff(j, a, b), -coeff(j, b, a)) for j, (a, b) in enumerate(pairs)]
            norms = [sum(map(abs, v)) for v in measures]
            assert all(v <= 1 for v in norms)
            masses = {omega: prod(measures[j][z] for j, z in enumerate(omega))
                      for omega in product((0, 1), repeat=m)}
            assert sum(map(abs, masses.values())) == prod(norms)
            assert abs(sum(v for omega, v in masses.items() if sum(omega) >= 1)) <= prod(norms)
            mass_table.append((sum(map(abs, p)), E, prod(norms)*F(1, 4**E)))
            for R in range(2*m+1):
                for u, v in zip(p, norms):
                    if m*abs(u) >= R:
                        max_norm[R] = max(max_norm[R], v)
            hits += 1
            folded += int(sum(p) != 0)

        for w in product(range(4), repeat=m):
            if m == 4 and w[-1]:
                continue
            mats = [[[(mul((edge(j, a, b), 0), phase((labels[a]-labels[b])*w[j])))
                      for b in states] for a in states] for j in range(m)]
            M = mats[0]
            for A in mats[1:]:
                M = matmul(M, A)
            direct = plus(M[a][a] for a in states)
            spectral = plus(mul((C, 0), phase(sum(q*r for q, r in zip(p, w))))
                            for p, _, C in table)
            assert direct == spectral
            matrices += 1

        for cut in product(range(3), repeat=m):
            rhs2 = prod(sum(coeff(j, a, b)**2 for a, b in product(states, repeat=2)
                            if abs(freq(a, b)) >= cut[j]) for j in range(m))
            for L in (0, 2, 5, 8):
                lhs = sum(abs(C) for p, E, C in table
                          if E >= L and all(abs(x) >= y for x, y in zip(p, cut)))
                assert lhs**2*4**L <= rhs2
                tails += 1
        for R, L in product(range(2*m+1), range(8)):
            lhs = sum(w for P, E, w in mass_table if P >= R and E >= L)
            budget = sum(F(1, 2**u) for u in energies)**m
            assert lhs*2**L <= max_norm[R]*budget
            variation += 1
    assert 0 < folded < hits
    print("INT13-17 paths", hits, "nonzero folded sums", folded,
          "matrix traces", matrices, "absolute tails", tails)
    print("INT28 signed tensor variation tails", variation)



def opposite():
    placements = moves = parity = 0
    for m, q in product(range(2, 9), (2, 4, 7, 13)):
        S = 2048*m+4
        s = F(S)
        for sign in (-1, 1):
            centres = [(j*s/m+sign*copy*(q*s+(s-4)/(4*m))) % s
                       for j, copy in product(range(m), range(2))]
            centres.sort()
            gaps = [b-a for a, b in zip(centres, centres[1:]+[s+centres[0]])]
            assert len(set(centres)) == 2*m
            assert min(gaps) >= (s-4)/(4*m)
            assert min(gaps)-2*8 > s/(16*m)
            placements += len(gaps)
        for a, b in product(range(-7, 8), repeat=2):
            t, x = a+b, a-b
            assert t+x == 2*a and t-x == 2*b
            if t == 0:
                assert x % 2 == 0
            moves += 1
        for a in range(-64, 65):
            r, rem = divmod(a, 2)
            assert r+(-r) == 0 and r-(-r)+rem == a and rem in (0, 1)
            parity += 1
    print("INT21-23 projected gaps", placements, "two-slant moves", moves,
          "signed parity cases", parity)


def bezout():
    points = pairs = bad = reversed_seams = 0
    for T in range(4, 46):
        c = gcd(T, 4)
        h, n = 4//c, T//c
        A = next(a for a in range(n) if (a*h-1) % n == 0)
        B = (1-A*h)//n
        assert A*h+B*n == 1
        for k in (2, 4):
            s = 4*k
            R = T*k
            U = s//h
            V = 2*h*R
            seam = (-A*h+B*n)*U
            assert U*n == R and U*V == 2*s*R and U % 2 == seam % 2 == 0
            assert V == 256*h*n*F(U, 128)
            assert (h*seam+s) % V == 0 and (n*seam-R) % V == 0
            if 2*seam % V:
                assert (h*seam-s) % V or (n*seam+R) % V
                reversed_seams += 1
            nodes = {(u, v) for u in range(U) for v in range(u % 2, V, 2)}
            for t, x in product(range(s), range(R)):
                d, u = divmod(t+x, U)
                v = (x-t-d*seam) % V
                nodes.remove((u, v))
                assert (u-v)//2 % s == t and (u+v)//2 % R == x
                points += 1
            assert not nodes
            pairs += 1
        for s in (64, 84, 96, 128, 2048):
            U = F(s, h)
            gap = 2+F(s-4, 16)
            assert U/16 <= gap <= U/2
            assert (F(s, 2) % U == 0) == (h % 2 == 0)
            bad += int(h % 2 == 0)
    assert 0 < bad and 0 < reversed_seams
    print("INT24-27 Bezout", pairs, "tori", points, "vertices",
          reversed_seams, "detected seam reversals", bad, "midpoint collisions")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: check.py [--lean]")
    if not __debug__:
        raise SystemExit("checks require Python assertions")
    windows()
    paths()
    opposite()
    bezout()
    if sys.argv[1:]:
        lean()

