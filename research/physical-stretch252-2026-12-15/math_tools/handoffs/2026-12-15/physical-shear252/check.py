"""SHR. Local exact checks with integers and fractions. No external input or file writes."""
from fractions import Fraction as F
from itertools import product
from math import comb, lcm
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libraries = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("read-only Mathlib cache needed by --lean")
    source = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                           "-DwarningAsError=true", str(source)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    checked = re.findall(r"'Shear252\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checked.extend((name, "") for name in re.findall(
        r"'Shear252\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", source.read_text(), flags=re.MULTILINE)
    assert len(names) == 53 and sorted(n for n, _ in checked) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in checked)
    print("SHR Lean", len(names), "named theorems, allowed axioms only")


def canon(u, v, s, R):
    count, u = divmod(u, s)
    return u, (v + count*s) % (2*R)


def slant(t, x, s, R):
    return canon(t+x, x-t, s, R)


def geometry():
    hits = copies = 0
    for s, Q in product(range(4, 25, 4), range(1, 7)):
        R = Q*s
        nodes = {(u, v) for u in range(s) for v in range(u % 2, 2*R, 2)}
        for t, x in product(range(s), range(R)):
            u, v = slant(t, x, s, R)
            nodes.remove((u, v))
            assert (u-v)//2 % s == t and (u+v)//2 % R == x
            for dt, dx in ((1, 0), (0, 1), (-1, 0), (0, -1)):
                assert canon(u+dt+dx, v+dx-dt, s, R) == slant((t+dt) % s, (x+dx) % R, s, R)
            hits += 1
        assert not nodes
        for q, y, z in product(range(1, Q), range(-4, 5), range(-4, 5)):
            u, v = slant(-s//4, 0, s, R)
            assert slant(-s//4+y+z, q*s+z, s, R) == canon(u+y+2*z, v-y+2*q*s, s, R)
            copies += 1
    print("SHR6-8 geometry", hits, "vertices", copies, "two-window shifts")


def mat(states, entry):
    return [[entry(a, b) for b in states] for a in states]


def multiply(*args):
    m = args[0]
    for b in args[1:]:
        cols = list(zip(*b))
        m = [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in m]
    return m


def traces():
    # A 4x4 nearest-neighbor spin torus with integer weights. Test both cuts,
    # closure with the diagonal seam, and the two-arm HS square independently.
    L = 4
    states = list(product((-1, 1), repeat=L))

    def same(a, b, shift):
        return sum(a[i] == b[(i+shift) % L] for i in range(L))

    def rot(a, shift):
        return a[shift:] + a[:shift]

    def ordinary_entry(a, b):
        return 2**(same(a, b, 0)+(same(a, a, 1)+same(b, b, 1))//2)

    def diagonal_entry(u, a, b):
        return 2**(same(a, b, 0)+same(a, b, 2*(u % 2)-1))

    def trace(cut, marks, shift=0, s=L):
        def row(u, a, b):
            value = diagonal_entry(u, a, b) if cut else ordinary_entry(a, b)
            for t, x in marks:
                if cut:
                    h, v = slant(t, x, s, L)
                    x, t = v//2, h
                if u == t:
                    value *= a[x]
            return value
        m = multiply(*(mat(states, lambda a, b: row(u, a, b)) for u in range(s)))
        return sum(m[i][states.index(rot(a, shift))] for i, a in enumerate(states))

    def arm(x):
        W = mat(states, ordinary_entry)
        F = mat(states, lambda a, b: a[x] * int(a == b))
        return multiply(W, F, W)

    Z = trace(False, ())
    assert trace(True, (), L//2) == Z and trace(True, ()) != Z
    vals = []
    for x in range(L):
        marks = ((1, 0), (3, x))
        hs = sum(t*u for rows in zip(arm(0), arm(x)) for t, u in zip(*rows))
        assert hs == trace(False, marks) == trace(True, marks, L//2)
        vals.append(hs)
    a, b, c, d = vals
    assert b == d and all(x >= 0 for x in (a+b+c+d, a-c, a-b+c-d))
    assert a <= Z
    marks2 = ((0, 0), (1, 0))
    Z2 = trace(False, marks2, s=2)
    assert trace(True, (), 1, 2) == trace(True, (), -1, 2)
    assert Z2 == trace(True, marks2, 1, 2) and Z2 != trace(True, marks2, -1, 2)
    print("SHR2/6 exact spin test", Z, vals, "omitting seam gives", trace(True, ()))
    print("SHR6 marked seam", Z2, "reversing seam gives", trace(True, marks2, -1, 2))



def coefficients(N):
    # Laurent coefficients of 4^(16N) * P_N((2-z-z^-1)/4), via the small complement.
    M = 16*N
    a = [0]*(2*M+1)
    a[M] = 4**M
    for m in range(N):
        A = [-comb(M, m)*comb(2*m, i)*(-1)**(m+i) for i in range(2*m+1)]
        B = [comb(2*(M-m), i) for i in range(2*(M-m)+1)]
        for i, u in enumerate(A):
            for j, v in enumerate(B):
                a[i+j] += u*v
    return a


def bernstein(N, v):
    M = 16*N
    x, d = v.numerator, v.denominator
    terms = [comb(M, m)*x**m*(d-x)**(M-m) for m in range(M+1)]
    assert sum(terms) == d**M and sum(m*w for m, w in enumerate(terms))*d == M*x*d**M
    return F(sum(terms[N:]), d**M)


def cos_grid(c, n):
    a, b = F(1), c
    vals = [a]
    for _ in range(n):
        a, b = b, 2*c*b-a
        vals.append(a)
    return vals


def filters():
    zeroes = evals = averages = 0
    for N in range(1, 17):
        M = 16*N
        a = coefficients(N)
        assert a == a[::-1] and max(map(abs, a)) <= 4**M
        assert sum(map(abs, a)) <= (32*N+1)*4**M
        for p in range(2*N+1):
            moment = sum((i-M)**p*c for i, c in enumerate(a))
            if p < 2*N:
                assert moment == 0
                zeroes += 1
            else:
                assert (-1)**N*moment > 0
        for c in map(F, (-1, F(-1, 2), 0, F(1, 2), F(3, 5), F(12, 13), 1)):
            cos = cos_grid(c, M)
            v = (1-c)/2
            value = bernstein(N, v)
            assert value == (a[M]+2*sum(a[M+j]*cos[j] for j in range(1, M+1)))/4**M
            assert 0 <= value <= 1 and value >= v-F(1, 16)
            evals += 1
            if N > 6:
                continue
            vals = [bernstein(N, (1-u)/2) for u in cos[1:17]]
            for J in range(1, 17):
                if 2*sum(cos[1:J+1]) <= J:
                    assert 16*sum(vals[:J]) >= 3*J
                    averages += 1
            if c == F(-1, 2):
                assert vals[2] == 0 and sum(vals[:3]) >= F(9, 16)
    print("SHR9-13 filter", zeroes, "moments", evals, "exact values", averages, "averages")


def gamma_poly(residue, J):
    gamma = F(residue, 4)
    d = [F(0)]
    poly = [F(1)]+[F(0)]*J
    for i in range(1, J+1):
        d.append(gamma if i == 1 else d[-1]*(i-1-gamma)/i)
        for j in range(i+1):
            poly[j] -= d[i]*(-1)**j*comb(i, j)
    assert all(c >= 0 for c in d) and sum(d) <= 1
    assert sum(map(abs, poly)) <= 1+2**J
    return d, poly


def gap_check():
    hits = 0
    for residue, J in product(range(4), (1, 2, 5, 12, 24)):
        d, poly = gamma_poly(residue, J)
        for i in range(15):
            u = F(i, 14)
            v = u**4
            p = sum(c*v**j for j, c in enumerate(poly))
            assert p == 1-sum(c*(1-v)**j for j, c in enumerate(d))
            assert u**residue <= p <= 1
            for m in (2, 4, 9, 17):
                err = v**m*(p-u**residue)
                rem = v**(m-1)*(1-v)**(J+1)
                assert 0 <= err <= v*rem
                assert rem <= F(m-1, m+J)**(m-1)
                hits += 1
    print("SHR14-17 interpolation", hits, "quarter-power checks")


def grouped_variance():
    hits = 0
    for r in range(1, 6):
        for x in product(range(-2, 3), repeat=r):
            mean = F(sum(x), r)
            ss = sum((v-mean)**2 for v in x)
            assert ss == sum(v*v for v in x)-r*mean**2
            assert (ss == 0) == (len(set(x)) == 1)
            hits += 1
    print("SHR18-19 projection", hits, "vectors")



def reciprocal():
    hits = 0
    for d, e in product(range(1, 11), repeat=2):
        s = d+e
        T = 2*d*e
        r, l = T//(2*d), T//(2*e)
        U, V = T//d, s*T//e
        assert U*V == 2*T*(r+l) and T-d*U == 0 and T+d*2*l == V
        assert F(-2*l, V) == F(-1, s)
        nodes = {(u, v) for u in range(U) for v in range(u % 2, V, 2)}
        for a, b in product(range(r+l), range(T)):
            k, u = divmod(a+b, U)
            v = (b-a+2*l*k) % V
            nodes.remove((u, v))
            hits += 1
        assert not nodes
        assert (V//s, s*U) == (T//e, s*T//d)
    print("SHR20 reciprocal shear", hits, "vertices in 100 tori")


def generating():
    # Coefficients [z^l y^a] of (1+z(y+1/y)+z^2)^N before dividing by 4^N.
    hits = 0
    table = {(0, 0): 1}
    for N in range(1, 36):
        nxt = {}
        for (l, a), v in table.items():
            for dl, da in ((0, 0), (1, 1), (1, -1), (2, 0)):
                key = (l+dl, a+da)
                nxt[key] = nxt.get(key, 0)+v
        table = nxt
        assert table == {(i+j, i-j): comb(N, i)*comb(N, j)
                         for i, j in product(range(N+1), repeat=2)}
        hits += len(table)
        assert sum(table.values()) == 4**N
        # y = i (fourth root). Odd powers of z vanish exactly.
        for l in range(2*N+1):
            summands = [v*(-1)**((a//2) % 2) for (j, a), v in table.items() if l == j]
            assert sum(summands) == (comb(N, l//2) if l % 2 == 0 else 0)
    print("SHR22-24 grouped Laurent identity", hits, "coefficients")


def simultaneous():
    # Use small independently chosen cutoffs and compute a concrete box collision.
    hits = nonexact = 0
    for T, P in product(range(6, 23), (3, 4, 5)):
        M = lcm(*range(1, T//2+1))
        rest = [d for d in range(1, T+1) if M % d]
        multiplier = T**4*M
        boxes = {}
        for n in range(P**len(rest)+1):
            cell = tuple(P*(n*multiplier % d)//d for d in rest)
            if cell in boxes:
                k = n-boxes[cell]
                break
            boxes[cell] = n
        else:
            raise AssertionError("pigeonhole principle")
        m = 2*k*multiplier
        assert k > 0 and k <= P**len(rest) and m >= T**4
        remain = False
        for d in range(1, T+1):
            r = m % (2*d)
            assert min(r, 2*d-r)*P < 2*d
            remain |= bool(r)
            hits += 1
            if d+2 <= T:
                assert F(m, 2*d)-F(m, 2*(d+2)) == F(m, d*(d+2))
        nonexact += int(remain)
    assert nonexact > 0
    print("SHR27 simultaneous returns", hits, "denominators", nonexact, "nonexact vectors")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: check.py [--lean]")
    if not __debug__:
        raise SystemExit("checks require Python assertions")
    geometry()
    traces()
    filters()
    gap_check()
    grouped_variance()
    reciprocal()
    generating()
    simultaneous()
    if sys.argv[1:]:
        lean()

