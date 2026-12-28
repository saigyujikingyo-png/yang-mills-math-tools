"""Offline rational examples for BR. No field samples, downloads or file output."""
from fractions import Fraction as F
from itertools import product
from math import comb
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
    results = re.findall(r"'Branch249\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Branch249\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 28
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


def round_checks():
    count = 0
    for k, r, t in product(range(1, 12), range(1, 8), range(18)):
        u = F(t, 17)
        a = u**2*r
        for m in range(r+1):
            v = F(max(1, (k*t+16)//17), k)
            assert u <= v <= u+F(1, k)
            d = min(a/F(j, k) + F(j*m, 2*k) for j in range(1, 2*k+1))
            assert d <= a/v + v*m/2 <= F(3, 2)*u*r + F(r, 2*k)
            count += 1
    return count


def make(size, f):
    return tuple(tuple(f(i, j) for j in range(size)) for i in range(size))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def add(a, b):
    return make(len(a), lambda i, j: a[i][j]+b[i][j])


def scale(c, a):
    return tuple(tuple(c*x for x in row) for row in a)


def trace_pair(a, b):
    return sum(x*y for row, col in zip(a, zip(*b)) for x, y in zip(row, col))


def heat(m, degree=0):
    """Two independent binary heat kernels at m log 2, rates 1 and 2."""
    def entry(i, j):
        x, y = (1-2*((i ^ j) & 1)), (1-2*((i ^ j) >> 1))
        return (int(degree == 0)+F(x*(-1)**degree, 2**m)
                + F(y*(-2)**degree, 2**(2*m))
                + F(x*y*(-3)**degree, 2**(3*m)))/4
    return make(4, entry)


def kernel_checks():
    # For |u| <= 1/2, exp(-u) <= 2, so this bounds |K''| entrywise.
    cost = {}
    for m in (2, 3):
        a = heat(m)
        b = sum(F(j*j, 2**((m-1)*j)) for j in (1, 2, 3))/4
        cost[m] = make(4, lambda i, j: 4*a[i][j]+b)
        d = heat(m, 1)
        assert all(4*d[i][j]**2 <= 9*a[i][j]*cost[m][i][j]
                   for i, j in product(range(4), repeat=2))
    masks = [make(4, lambda i, j: F(((11*i+3*j+seed) % 7)-3, 3))
             for seed in range(7)]
    masks += [make(4, lambda i, j: int((i, j) == (u, v)))
              for u, v in product(range(4), repeat=2)]
    slab = heat(1)
    count = cases = 0
    for q in range(1, 7):
        for cuts in product((2, 3), repeat=q):
            diff = bound = heat(0)
            for h in cuts:
                diff = multiply(diff, heat(h, 1))
                bound = multiply(bound, cost[h])
            assert diff == heat(sum(cuts), q)
            cases += 1
            for w in masks:
                d = make(4, lambda i, j: slab[i][j]*w[i][j])
                da = make(4, lambda i, j: abs(d[i][j]))
                mass = trace_pair(da, heat(sum(cuts)))
                assert trace_pair(d, diff)**2 <= (
                    F(9, 4)**q * mass * trace_pair(slab, bound))
                count += 1
    return cases, count


def empirical():
    """Three noisy labels, real changes of label between successive reports."""
    dim = 3
    ident = make(dim, lambda i, j: int(i == j))
    zero = scale(0, ident)
    p = (F(1, 8), F(1, 2), F(7, 8))
    b = make(dim, lambda i, j: (2*p[i]-1)*int(i == j))
    checks = terms = 0
    for n, switch in product(range(2, 13), (False, True)):
        lam = 1-F(int(switch), n**8)

        def transfer(j):
            return make(dim, lambda u, v: (1-lam**j)/dim + lam**j*int(u == v))
        t1, t2 = transfer(1), transfer(2)
        op = [multiply(multiply(t1, make(dim, lambda i, j:
                int(i == j)*(p[i] if value else 1-p[i]))), t1)
              for value in (0, 1)]
        assert add(*op) == t2
        dp = [ident]
        for _ in range(n):
            dp = [add(multiply(m0, op[0]), multiply(m1, op[1]))
                  for m0, m1 in zip(dp+[zero], [zero]+dp)]
        groups = [zero]*dim
        for h, table in enumerate(dp):
            d = [abs(F(h, n)-x) for x in p]
            for i in range(dim):
                if d[i] == min(d):
                    groups[i] = add(groups[i], scale(F(1, d.count(d[i])), table))
            if not switch:
                for i, x in enumerate(p):
                    assert table[i][i] == comb(n, h)*x**h*(1-x)**(n-h)
        assert add(add(groups[0], groups[1]), groups[2]) == transfer(2*n)
        wrapped = [multiply(multiply(transfer(-n), a), transfer(-n)) for a in groups]
        assert add(add(wrapped[0], wrapped[1]), wrapped[2]) == ident
        for i, a in enumerate(wrapped):
            assert all(a[j][h] == a[h][j] == wrapped[2-i][2-j][2-h]
                       for j, h in product(range(dim), repeat=2))
            rest = add(ident, scale(-1, a))
            assert add(a, scale(-1, multiply(a, a))) == multiply(a, rest)
            comm = add(multiply(a, b), scale(-1, multiply(b, a)))
            cross = add(multiply(multiply(a, b), rest),
                        scale(-1, multiply(multiply(rest, b), a)))
            assert comm == cross
            checks += 1
        # BR11 on the nonconstant eigenspace. Each coefficient is positive.
        x = lam**(2*n)
        coeff, series = F(1), F(0)
        for j in range(1, 8):
            series += coeff*(1-x)**(j-1)
            coeff *= F(2*j+1, 2*j)
            error = lam**(-n)-x*series
            assert 0 <= error <= 2*coeff*(1-x)**j
            terms += 1
    return checks, terms


def budgets():
    """Each part of a composition is one distinct germ with its multiplicity."""
    checked = strict = sharp = 0
    for r in range(1, 10):
        for cuts in range(1 << (r-1)):
            end = [0]+[i for i in range(1, r) if cuts >> (i-1) & 1]+[r]
            d = [j-i for i, j in zip(end, end[1:])]
            # -1 designates a leader on at least one open interval.
            for status in product(*(range(-1, 1+j//2) for j in d)):
                seen = 2*sum(max(0, a) for a in status)
                paid = sum(j for j, a in zip(d, status) if a == -1)
                cap = 2*sum(j//2 for j, a in zip(d, status) if a != -1)
                assert seen <= cap <= r-paid
                assert paid+1 < r or seen == 0
                assert not all(j == 1 for j in d) or seen == 0
                checked += 1
                strict += cap < r-paid
                sharp += 0 < seen == r-paid
    return checked, strict, sharp


def contrasts():
    count = 0
    for v in (F(1, 8), F(1, 4), F(3, 8), F(1, 2), F(5, 8)):
        a, b = 1+4*v*v, 4*v
        cross = ((a-b)/2)**2
        assert cross == 4*(v-F(1, 2))**4
        assert (a == b) == (v == F(1, 2))
        for j in range(1, 13):
            z = a**j+2*b**j
            assert -2*b**j/z < 0
            assert a**j == sum(comb(j, t)*4**t*v**(2*t) for t in range(j+1))
            count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    print("BR4 grid cases", round_checks())
    print("BR2–6 separated derivatives / signed tests", kernel_checks())
    print("BR8–13 noisy report matrices / Taylor truncations", empirical())
    print("BR1 budgets / parity improvements / positive equalities", budgets())
    print("BR19–20 contrasts", contrasts())
    if "--lean" in sys.argv[1:]:
        lean()
