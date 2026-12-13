#!/usr/bin/env python3
"""Offline checks for the thick-band proof.  Only the Python standard library.

All model inequalities below are certified by integer or Fraction arithmetic.
Printed decimals are summaries and never decide a test. No files are written.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations, combinations_with_replacement
from math import isqrt, lcm, log, prod
from typing import Iterable


def need(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def check_geometry() -> None:
    J = 8**3
    d = 2**60
    A = d // (2**20 * J)
    T = A // 2**20
    W = T // 32
    need(T == d // 2**49 and 32 * W == T, "analytic scales")
    need((2 * W + 2 * T + 2 * J * A) * 512 < d, "diagonal cluster width")
    need(2 * J * 128 * A * 4096 <= d, "diagonal displacement")
    need((32 * T) * 256 < A // 64, "ordinary-time displacement")
    need(W * 512 < A // 64, "ordinary-time cluster width")
    need((J - 1) * 3 * A // 64 < d // 2, "no time wrap")
    need((4 * W)**2 + (T // 2)**2 < T**2, "barrier rectangle")
    semi = lambda rho: (F(rho) + F(1, rho)) / 2
    need(2 * semi(64) < 128, "first ellipse")
    need((2 + semi(64)) / 64 < 1, "auxiliary ellipse")
    need(2 * semi(16) < 32, "time ellipse")
    need({x + 8*y + 64*z for x, y, z in product(range(8), repeat=3)}
         == set(range(J)), "injective code")
    need(64 == 4**3 and 8**2 == 64 and 4**2 == 16, "summability")
    prev, now = 1, -2
    for n in range(1, 65):
        need(abs(now) <= 4**n, "Chebyshev external point")
        prev, now = now, -4 * now - prev
    # Gram K(x,y)=1+xy. The antiholomorphic slot must be conjugated.
    need(1 + 2j * 2j == -3 and 1 + (-2j) * 2j == 5, "reflection conjugation")
    # Every intermediate copy has at most 6 labels per axis, independent of n.
    cases = 0
    for n in (2, 4, 8, 16):
        side = [1, 1, 1]
        for axis in range(3):
            while side[axis] < n:
                c = side[axis]
                active = set(product(*(range(k) for k in side)))
                codes = {}
                reflected = set()
                for site in product(range(n), repeat=3):
                    twin = list(site)
                    twin[axis] = (2*c - 1 - site[axis]) % n
                    twin = tuple(twin)
                    if site in active:
                        reflected.add(twin)
                    need((sum(site) - sum(twin)) % 2 == 1, "reflection parity")
                    labels = []
                    for i, x in enumerate(site):
                        tag = 0 if x < side[i] else 1
                        if i == axis and c <= x < 2*c:
                            tag = 2
                        labels.append(2*tag + x % 2)
                    need(max(labels) < 6, "label budget")
                    code = sum(8**j * labels[j] for j in range(3))
                    typ = (site in active, twin in active, sum(site) % 2)
                    need(codes.setdefault(code, typ) == typ, "coding sufficiency")
                side[axis] *= 2
                target = set(product(*(range(k) for k in side)))
                need(not active & reflected and active | reflected == target,
                     "rectangle doubling")
                cases += 1
        need(prod(side) == n**3, "full board")
        # Recursion |F_j|^2 <= |F_2j| P^m.
        j, exponent, weight = 1, F(0), F(1)
        while j < n**3:
            weight /= 2
            exponent += n**3 * weight
            j *= 2
        need(exponent == n**3 - 1 and weight == F(1, n**3), "root powers")
    print(f"[A/B] code={J} T0/d=2^-49 Chebyshev n<=64 rectangle steps={cases}")


def check_pair_mesh() -> None:
    # (P2), including lengths which cycle under doubling modulo n.
    cuts = 0
    for n in range(2, 42, 2):
        universe = set(range(n))
        for l in range(1, n):
            I = set(range(l))
            side = {(l-j-1) % n for j in range(n//2)}
            for half, length in ((side, min(2*l, n)), (universe-side, max(0, 2*l-n))):
                R = {((2*l-1-j) % n) for j in I & half}
                need(((I & half) | R) == set(range(length)), "nonbinary doubling")
                need(all((2*l-1-j) % n % 2 != j % 2 for j in range(n)), "even reflection")
            need(min(2*l, n) + max(0, 2*l-n) == 2*l, "affine interpolation")
            cuts += 1
    # Exact checks of ratios selected for (P5), (P6). These exponents are
    # synthetic geometry tests, with b proportional to log R and A0 fixed.
    A0 = 2**75
    offsets = 0
    for power in (1024, 1280, 2048):
        R = 1 << power
        b = (power + 7) * A0
        q = (3*b//A0).bit_length()-1
        base = F(3*b, 1 << q)
        cap = 1 << (7*power//8)
        m = int(cap/base).bit_length()-1
        nu = 2*int(F(R, 1 << (m+1))/base + F(1, 2))
        ell = F(R, nu << m)
        x = b/ell
        need(A0 <= 2*ell <= 6*A0 and m > q, "fixed density")
        need(abs(x-F(1 << q, 3)) <= b*(1 << m)/F(R) < F(1, 64), "detuning")
        need((1 << q)*ell <= 4*b and (1 << m)*ell >= cap//3, "terminal scales")
        need(ell/4 >= (1 << 49)*(1 << 15)*4, "analytic clearance")
        for j in range(q+1):
            s = 1 << j
            def delta(a):
                return min(a % (2*s), (-a) % (2*s))
            need(delta(x) >= F(s, 4), "opposite arm separation")
            dist = Counter()
            for k in range(s):
                off = 2*k+1
                d = min(delta(off), delta(x), delta(x+off), delta(x-off))
                need(d >= F(1, 4), "one-axis margin")
                dist[d] += 1
                offsets += 1
            cumulative = 0
            for d, count in sorted(dist.items()):
                cumulative += count
                prob = 1 - F(s-cumulative, s)**3
                need(prob*s <= 50*d, "three-axis shift tail")
    # At period 64, cell size 4 and half-integral anchors, an 8-step shift
    # exactly permutes the anchors. Detuning the shift separates both sets.
    anchors = {(u+v) % 128 for u in range(0, 128, 16) for v in (1, -1)}
    shifted = lambda b2: {(x+b2) % 128 for x in anchors}
    need(shifted(16) == anchors and anchors.isdisjoint(shifted(F(49, 3))),
         "commensurate collision and detuned separation")
    print(f"[P] even-grid reflection cuts={cuts}, exact arm offsets={offsets}")


def check_general_scales() -> None:
    # (P10), (W10). The cap may be smaller than the detuning scale.
    A0 = 2**75
    regimes = set()
    cases = 0
    for delta, k in ((F(7, 8), 4), (F(1, 2), 8), (F(1, 4), 14), (F(1, 16), 50)):
        sigma = (F(3, k) + delta) / 2
        need(sigma < delta and k*sigma > 3, "detuning and square-row costs")
        step = lcm(sigma.denominator, delta.denominator)
        power = step*max(16, (2048+step-1)//step)
        cap_power = int(power*sigma)
        max_power = int(power*(1-delta))
        R = 1 << power
        cap = 1 << cap_power
        for b in (32*A0, 1 << max_power):
            q = (3*b//A0).bit_length()-1
            ell_star = F(3*b, 1 << q)
            m = int(cap/ell_star).bit_length()-1
            nu = 2*int(F(R, 1 << (m+1))/ell_star + F(1, 2))
            ell = F(R, nu << m)
            need(abs(b/ell - F(1 << q, 3)) <= F(b << m, R) < F(1, 64),
                 "large-range mesh arithmetic")
            need(cap / F(3) <= (1 << m)*ell <= 2*cap, "large-range cap")
            need((1 << q)*ell <= 4*b and (1 << q)*ell >= 2*b,
                 "virtual detuning length")
            need(3*power < k*cap_power, "decaying tail of squared row")
            regimes.add(q > m)
            cases += 1
        # Scaling and the two probability bounds in W10, using e^(-gamma*r)=1/32.
        K = F(103)
        signal = F(1, 32)
        D = (1 << (2*k+1))*K
        A = 256*D/signal
        lam4 = min(1, F(512, 1)/((1 << (2*k))*K))
        need((1 << (2*k))*K*lam4 <= 512, "rescaled W6")
        need(16*D/A < signal/8 and 4*D < A, "W10 signal regime")
    need(regimes == {True, False}, "both detuning regimes")
    print(f"[P/W] high-order range cases={cases} both cap regimes, k=4,8,14,50")


def circular(i: int, j: int, n: int) -> int:
    return min((i-j) % n, (j-i) % n)


def check_grids() -> None:
    n = 16
    # Coordinates are unit-grid indices. The distance to a face is in half-steps.
    pts = [(0, 0, 0), (0, 1, 0), (0, 4, 0), (0, 6, 0),
           (0, 0, 6), (0, 5, 6), (0, 7, 6), (0, 2, 2), (8, 4, 4)]
    nearest = [min(max(circular(a, b, n) for a, b in zip(x, y))
                   for y in pts if y != x) for x in pts]
    scales = [1 << (r.bit_length() - 1) for r in nearest]
    need(all(r//2 < s <= r for s, r in zip(scales, nearest)), "dyadic scales")
    need(set(scales) == {1, 2, 4, 8}, "all grid scales present")
    hist = [Counter() for _ in pts]
    for shifts in product(range(n), repeat=3):
        claimed = set()
        for j, (x, s) in enumerate(zip(pts, scales)):
            rel = [(a-b) % n for a, b in zip(x, shifts)]
            start = [u // s * s for u in rel]
            cell = set(product(*(range(z, z+s) for z in start)))
            need(not claimed.intersection(cell), "dyadic targets disjoint")
            claimed |= cell
            b2 = min(min(2*(u % s)+1, 2*s-2*(u % s)-1) for u in rel)
            need(1 <= b2 <= s, "margin")
            hist[j][b2] += 1
    for s, counts in zip(scales, hist):
        for b2 in range(1, s + 1):
            num = sum(freq for j, freq in counts.items() if j <= b2)
            need(2*s*num <= 12*b2*n**3, "small-margin probability")
    # A one-row Xi^-2 kernel in dimension three can be l2-small but not l1-small.
    row1 = row2 = F(0)
    for z in product(range(16), repeat=3):
        d = max(circular(a, 0, 16) for a in z)
        if d:
            row1 += F(1, 64*d*d)
            row2 += F(1, 64*d*d)**2
    need(row1 > F(1, 8) and row2 <= F(1, 32), "square row test")
    print(f"[B] shifts={n**3} dyadic sizes={sorted(set(scales))}"
          f" row1={float(row1):.6f} row2sq={float(row2):.6f}")


def all_subsets(n: int, lower: int = 0) -> Iterable[tuple[int, ...]]:
    for k in range(lower, n+1):
        yield from combinations(range(n), k)


def check_forest() -> None:
    n = 8
    b = [[F(0) if i == j else F(1, 24*circular(i, j, n)**2)
          for j in range(n)] for i in range(n)]
    need(max(sum(x*x for x in row) for row in b) <= F(1, 32), "row budget")
    v = [F(i, 28) for i in (1, 8, 2, 3, 9, 4, 10, 1)]
    bound = prod(1+x*x/2 for x in v)
    bound *= prod(1+4*v[i]*v[j]*b[i][j]**2 for i in range(n) for j in range(i))
    total = F(1)
    roots, pairs = 0, 0
    for S in all_subsets(n, 2):
        out, price, paid = {}, F(1), F(1)
        for i in S:
            j = max((j for j in S if j != i),
                    key=lambda j: (b[i][j], min(i, j), max(i, j)))
            price *= v[i]*b[i][j]
            if v[i] >= 4*b[i][j]:
                paid *= v[i]**2 / 4
                roots += 1
            else:
                out[i] = j
        for i, j in out.items():
            if out.get(j) == i:
                pairs += int(i < j)
                paid *= v[i]*b[i][j]
            else:
                paid *= 4*b[i][j]**2
            k = i
            for _ in range(n):
                if k not in out or out.get(out[k]) == k:
                    break
                k = out[k]
            else:
                raise AssertionError("long cycle under fixed edge tie rule")
        need(price <= paid, "vertex and paired prices")
        total += price
    need(total <= bound and roots and pairs, "forest product")
    print(f"[B] subsets={2**n-n-1} terminal roots={roots} double roots={pairs}"
          f" total={float(total):.9f} envelope={float(bound):.9f}")


def fwht(values: list[int]) -> list[int]:
    a = values.copy()
    n = len(a)
    step = 1
    while step < n:
        for i in range(0, n, 2*step):
            for j in range(i, i+step):
                u, v = a[j], a[j+step]
                a[j], a[j+step] = u+v, u-v
        step *= 2
    return a


def xor_span(columns: list[int]) -> list[int]:
    result = [0]
    for col in columns:
        result += [v ^ col for v in result]
    return result


def xor_all(values: Iterable[int]) -> int:
    out = 0
    for v in values:
        out ^= v
    return out


def check_psd(matrix: list[list[int]]) -> int:
    """Symmetric fraction-free congruence; a zero diagonal forces a zero row."""
    a = [row.copy() for row in matrix]
    n = len(a)
    prev = 1
    rank = 0
    for i in range(n):
        pivot = a[i][i]
        if not pivot:
            need(not any(a[i][i:]), "nonzero row at zero pivot")
            continue
        need(pivot > 0, "negative pivot")
        rank += 1
        for j in range(i+1, n):
            for k in range(j, n):
                entry, residue = divmod(a[j][k]*pivot-a[j][i]*a[i][k], prev)
                need(not residue, "fraction-free elimination")
                a[j][k] = a[k][j] = entry
        prev = pivot
    return rank


def check_small_wilson() -> None:
    """Independent direct and time-sliced sums on a full 2^3 gauge torus."""
    # The direct check gauges a spanning tree in all three directions at once.
    def edge(v, j):
        return 3*v+j
    tree = {edge(v ^ (v & -v), (v & -v).bit_length()-1) for v in range(1, 8)}
    loops = []
    for v in range(8):
        for a, b in combinations(range(3), 2):
            loops.append(xor_all(1 << e for e in
                         (edge(v, a), edge(v ^ (1 << a), b),
                          edge(v ^ (1 << b), a), edge(v, b))))
    for v in range(8):
        for j in (0, 1):
            loops.append((1 << edge(v, j)) ^ (1 << edge(v ^ (1 << j), j)))
    columns = [sum(1 << k for k, p in enumerate(loops) if (1 << e) & p)
               for e in range(24) if e not in tree]
    direct = Counter()
    for val in xor_span(columns):
        wt = 1 << (24 - (val & (2**24-1)).bit_count())
        p = val >> 24
        met = tuple((((p >> (2*i+1)) ^ (p >> (2*i+8))) & 1) -
                    (((p >> (2*i)) ^ (p >> (2*i+9))) & 1) for i in range(4))
        direct[met] += wt
    # The transfer check fixes an independent tree on each spatial slice.
    def e(v, a):
        return 1 << (2*v+a)
    spatial = [e(v, 0) ^ e(v ^ 1, 1) ^ e(v ^ 2, 0) ^ e(v, 1) for v in range(4)]
    tree = {e(0, 0), e(0, 1), e(1, 1)}
    reps = xor_span([1 << k for k in range(8) if 1 << k not in tree])
    gauge = xor_span([e(v, 0)^e(v ^ 1, 0)^e(v, 1)^e(v ^ 2, 1) for v in range(1, 4)])
    mag = {x: 1 << sum(((x & f).bit_count() & 1) == 0 for f in spatial) for x in reps}
    hop = {x: sum(1 << (8-(x ^ g).bit_count()) for g in gauge)**2 for x in reps}
    def P(x, v, a):
        return 1 - 2*((x & (e(v, a)^e(v ^ (1 << a), a))).bit_count() & 1)
    sliced = Counter()
    for x in reps:
        for y in reps:
            obs = tuple((P(x, v, 0)*P(y, v, 1) - P(x, v, 1)*P(y, v, 0))//2
                        for v in range(4))
            sliced[obs] += mag[x]*mag[y]*hop[x ^ y]
    # One gauge-invariant temporal degree of freedom contributes a factor two.
    need(len(direct) == 33 and all(direct[v] == 2*w for v, w in sliced.items())
         and len(sliced) == len(direct), "independent 2^3 transfer reconstruction")
    print(f"[Z2] torus=2^3 gauge-tree states={1 << len(columns)}"
          f" compared with {len(reps)**2} slice pairs, all {len(direct)} weights agree")

    # Keep the actual spatial slices, increase the temporal period to 128.
    # Every 2x2 magnetic slice has an even number of negative plaquettes.
    def weight(x, y):
        val = mag[x]*hop[x ^ y]*mag[y]
        q = isqrt(val)
        need(q*q == val, "symmetric transfer is integral on a 2x2 slice")
        return q
    transfer = [[weight(x, y) for y in reps] for x in reps]
    p = [[P(x, v, 0) for x in reps] for v in range(4)]
    q = [[P(x, v, 1) for x in reps] for v in range(4)]
    need(sum(x*x for row in transfer for x in row) == sum(sliced.values()),
         "time-two normalization")
    check_long_wilson(transfer, p, q)


def check_long_wilson(T: list[list[int]], p: list[list[int]], q: list[list[int]]) -> None:
    """Long 2x2x128 Wilson torus with genuine thick sources and disjoint arms.

    Each site reads p_i(t) q_i(t+1) at t=1,...,5; coefficients (1,-4,6,-4,1).
    All moment kernels are computed by product differentiation before tracing.
    """
    N = 128
    b = 16
    width = 7
    r = range(len(T))
    sites = range(4)
    need(check_psd(T) == len(T), "positive transfer")

    def mul(A, B):
        cols = list(zip(*B))
        return [[sum(map(int.__mul__, x, y)) for y in cols] for x in A]

    def combine(*terms):
        return [[sum(c*M[i][j] for c, M in terms) for j in r] for i in r]

    def tr(A, B):
        return sum(A[i][j]*B[j][i] for i in r for j in r)

    def transpose(A):
        return list(map(list, zip(*A)))

    I = [[int(i == j) for j in r] for i in r]
    zero = [[0]*len(T) for _ in r]

    @lru_cache(maxsize=None)
    def power(k):
        if k == 0:
            return I
        if k == 1:
            return T
        return mul(power(k//2), power((k+1)//2))

    Z = sum(power(N)[i][i] for i in r)
    need(Z > 0 and tr(power(b), power(N-b)) == Z, "long trace")
    obs = [[[p[a][i]*q[a][j] for j in r] for i in r] for a in sites]
    one = [[[T[i][j]*obs[a][i][j] for j in r] for i in r] for a in sites]
    pairs = list(combinations_with_replacement(sites, 2))
    two = {(a, c): [[one[a][i][j]*obs[c][i][j] for j in r] for i in r]
           for a, c in pairs}
    L = [zero]*4
    S = {idx: zero for idx in pairs}
    coeff = (1, -4, 6, -4, 1)
    for k, w in enumerate(coeff):
        # Kernels from time one through k+1 observations. L tracks the numerator
        # of V, S tracks a product of two such numerators.
        mixed = [[mul(A, B) for B in one] for A in L]
        S = {(a, c): combine((1, mul(S[a, c], T)),
                             (w, mixed[a][c]), (w, mixed[c][a]),
                             (w*w, mul(power(k), two[a, c])))
             for a, c in pairs}
        L = [combine((1, mul(L[a], T)), (w, mul(power(k), one[a])))
             for a in sites]

    def pad(A, gate=True):
        if gate:
            A = [[A[i][j] if p[0][i] == p[0][j] else 0 for j in r] for i in r]
        return mul(mul(T, A), T)

    def reflected(A, s):
        return tr(mul(power(N-2*width-s), transpose(A)), mul(power(s), A))

    U = pad(mul(one[0], power(4)), False)
    V = pad(L[0], False)
    Q = [reflected(U, j) for j in range(b+9)]
    Qv = [reflected(V, j) for j in (0, b)]
    for s, raw in zip((0, b), Qv):
        value = sum(coeff[i]*coeff[j]*Q[s+i+j] for i, j in product(range(5), repeat=2))
        need(raw == value > 0, "actual fourth-difference reflection")
    need(all(x*y >= z*z for x, z, y in zip(Q, Q[1:], Q[2:])), "actual log convexity")
    # Test a strict energy window away from zero, with no omitted negative gap.
    alpha = F(1, 1024)
    beta = F(3, 4)
    test = -alpha*beta*Q[0] + (alpha+beta)*Q[1] - Q[2]
    need(0 < test <= (beta-alpha)**2*Z/4, "actual finite-window certificate")
    first = sum(reflected(pad(A), b) for A in L)
    need(first >= 0, "long-circle gated first moment")
    moments = {idx: reflected(pad(A), b) for idx, A in S.items()}
    need(min(moments.values()) >= 0, "long-circle gated termwise square")
    diag = [tr(power(N-width), pad(S[i, i])) for i in sites]
    for i in sites:
        need(moments[i, i]*Z >= diag[i]**2, "long-circle gated diagonal")
    second = F(sum((1 if i == j else 2)*m for (i, j), m in moments.items()),
               4*Z*16**4)
    vg = F(sum(diag), 4*Z*16**2)
    need(0 < vg**2 <= second <= 4, "actual gated W8")
    # On this four-site model, |X|<=2. This certifies P(X>vg^2/8)>=vg^2/16.
    need(vg**2/16 > F(11, 10000), "positive dot certificate")
    print(f"[Z2] torus=2x2x{N} time gap={b} disjoint width={width}"
          f" Q1/Q0~{Q[1]/Q[0]:.10g} Qv(b)~{Qv[1]/(256*Z):.10g}")
    print(f"[Z2] screen~{float(test/Z):.10g} gated E[X^2]~{float(second):.10g}"
          f" diagonal floor~{float(vg**2):.10g} P(X>floor/8) lower~{float(vg**2/16):.10g}")


def check_z2_wilson() -> None:
    """Noncollapsed 2x2x2x2 Wilson torus. Each positive-direction edge is distinct.

    Two spatial slices, vertex gauges removed independently. Temporal links in
    the two intervals are summed exactly. A Walsh transform computes the full
    distribution of twelve independent mixed characters on the slice pair.
    """
    def edge(vertex: int, direction: int) -> int:
        return 3*vertex + direction

    tree = set()
    for v in range(1, 8):
        bit = v & -v
        tree.add(edge(v ^ bit, bit.bit_length()-1))
    free = [i for i in range(24) if i not in tree]
    Fdim = len(free)
    D = 1 << Fdim
    need(Fdim == 17, "tree quotient")
    packed = [0]*24
    for j, i in enumerate(free):
        packed[i] = 1 << j
    faces = []
    for v in range(8):
        for a, b in combinations(range(3), 2):
            faces.append(xor_all(packed[i] for i in
                                 (edge(v, a), edge(v ^ (1 << a), b),
                                  edge(v ^ (1 << b), a), edge(v, b))))
    indicators = [sum(1 << i for i, p in enumerate(faces) if p & (1 << j))
                  for j in range(Fdim)]
    f = [1 << (24 - x.bit_count()) for x in xor_span(indicators)]
    generators = [
        xor_all((1 << edge(v, j)) ^ (1 << edge(v ^ (1 << j), j))
                for j in range(3)) for v in range(1, 8)
    ]
    masks = xor_span(generators)
    need(len(set(masks)) == 128, "spatial gauge action")
    embed = xor_span([1 << j for j in free])
    pw = [1 << (24-k) for k in range(25)]
    h = [sum(pw[(u ^ m).bit_count()] for m in masks)**2 for u in embed]
    fh = fwht(f)
    hh = fwht(h)
    need(min(fh) == 0 and min(hh) >= 0, "positive characters")
    support = [i for i, val in enumerate(fh) if val]
    need(len(support) == 1 << 14, "closed flux sector")
    norm_walsh = sum(hh[i]*fh[i]**2 for i in support)
    # Independent normalization check via autocorrelation in spatial coordinates.
    auto = fwht([v*v for v in fh])
    need(norm_walsh == sum(x*y for x, y in zip(auto, h)), "normalization")
    # Spatial Polyakov loops p along y, q along z. A=p(X)q(Y), B=p(Y)q(X).
    def loop(v: int, j: int) -> int:
        return packed[edge(v, j)] ^ packed[edge(v ^ (1 << j), j)]

    chars = []
    site_bits = []
    for x in range(2):
        subset = []
        basis = []
        for y, z in ((0, 0), (1, 0), (0, 1), (1, 1)):
            vertex = x + 2*y + 4*z
            p, q = loop(vertex, 1), loop(vertex, 2)
            idx = (p | (q << Fdim), q | (p << Fdim))
            if len(basis) < 3:
                bit = len(chars)
                chars.extend(idx)
                basis.append((1 << bit, 1 << (bit+1)))
                subset.append(basis[-1])
            else:
                subset.append(tuple(xor_all(u[k] for u in basis) for k in range(2)))
            for k in range(2):
                need(xor_all(c for i, c in enumerate(chars)
                             if subset[-1][k] & (1 << i)) == idx[k],
                     "polyakov rectangle identity")
        site_bits.extend(subset)
    dual = xor_span(chars)
    need(len(set(dual)) == 4096, "twelve independent observables")
    cache = {}
    dual_weights = []
    for term in dual:
        l, r = term & (D-1), term >> Fdim
        if not fh[l ^ r]:
            dual_weights.append(0)
            continue
        pair = tuple(sorted((l, r)))
        if pair not in cache:
            delta = l ^ r
            cache[pair] = sum(hh[i ^ l]*fh[i]*fh[i ^ delta] for i in support)
        dual_weights.append(cache[pair])
    weights = fwht(dual_weights)
    total = sum(weights)
    need(min(weights) > 0 and total == 4096*norm_walsh, "positive output law")
    need(all(w % (4096*D) == 0 for w in weights), "Walsh integrality")
    states = Counter()
    for val, w in enumerate(weights):
        # V=(A-B)/2 for any positive normalized difference order on this circle.
        row = tuple(((val & r).bit_count() & 1) - ((val & l).bit_count() & 1)
                    for l, r in site_bits)
        states[row] += w
    need(len(states) == 33**2, "output support")
    need(all(states[tuple(-v for v in vec)] == w for vec, w in states.items()),
         "time reversal")
    half = sorted({vec[:4] for vec in states})
    gram = [[states[a+b] for b in half] for a in half]
    need(gram == list(map(list, zip(*gram))), "real reflection symmetry")
    rank = check_psd(gram)
    # Same-side thresholding in the x reflection. Keep all y,z coordinates
    # within each half; the true law, including its dependence, is unchanged.
    marg = {v: sum(states[v+w] for w in half) for v in half}
    scores = {v: F(sum(states[v+w]*sum(a*b for a, b in zip(v, w)) for w in half),
                   2*marg[v]) for v in half}
    gates = []
    for t in sorted(set(abs(x) for x in scores.values())):
        gates.append({v for v in half if abs(scores[v]) <= t})
    for mask in range(1, 16):
        gates.append({v for v in half if sum(v[i] for i in range(4)
                                            if mask & (1 << i)) >= 0})
    for gate in gates:
        moments2 = []
        diag = []
        for i, j in product(range(4), repeat=2):
            val = F(sum(states[v+w]*v[i]*v[j]*w[i]*w[j] for v in gate for w in gate), total)
            need(val >= 0, "termwise RP on the gated square")
            moments2.append(val)
            if i == j:
                one_side = F(sum(marg[v]*v[i]**2 for v in gate), total)
                need(val >= one_side**2, "reflection Cauchy with the constant")
                diag.append(one_side)
        need(sum(moments2)/4 >= (sum(diag)/4)**2, "W8")
        first = sum(states[v+w]*sum(a*b for a, b in zip(v, w))
                    for v in gate for w in gate)
        need(first >= 0, "RP on the gated first moment")
    # Every subset moment. Odd ones vanish. Distinct rows need not be independent.
    moments = {}
    for S in all_subsets(8):
        moments[S] = F(sum(w*prod(vec[i] for i in S) for vec, w in states.items()), total)
        if len(S) % 2:
            need(moments[S] == 0, "odd moment")
    var = F(sum(w*vec[0]**2 for vec, w in states.items()), total)
    cross = moments[0, 4]
    order4 = moments[0, 1, 2, 3]
    need(0 < cross < var < 1 and order4 != 0, "nontrivial Wilson sample")
    # Projection onto 1/sqrt(8) times the all-one vector. e^x <= 1/(1-x).
    quadratic_bound = sum(F(128*w, 128-sum(row)**2) for row, w in states.items()) / total
    need(quadratic_bound**2 <= 2, "rank-one exponential moment")
    # Exact mgf at u=(log(5/4))*m for all m in {-1,0,1}^8.
    # Tensor factors for 20*(5/4)^(v*m) are 25,20,16.
    cube = [0] * 3**8
    for vec, w in states.items():
        cube[sum((v+1)*3**j for j, v in enumerate(vec))] = w
    for axis in range(8):
        step = 3**axis
        for offset in range(0, len(cube), 3*step):
            for i in range(offset, offset+step):
                x, y, z = cube[i], cube[i+step], cube[i+2*step]
                cube[i] = 25*x + 20*y + 16*z
                cube[i+step] = 20*(x+y+z)
                cube[i+2*step] = 16*x + 20*y + 25*z
    denom = total*20**8
    worst = 0
    for i, num in enumerate(cube):
        m = sum((i // 3**j % 3) != 1 for j in range(8))
        # log(5/4)>1/5. This exact test implies log M <= 2 sum u_i^2.
        need(num**5 * 4**(2*m) <= denom**5 * 5**(2*m), "Wilson finite tilt")
        if m:
            worst = max(worst, log(num / denom)/(m * log(1.25)**2))
        else:
            need(num == denom, "zero tilt")
    print(f"[Z2] torus=2^4 weights=(2,1) reduced integer Z'={norm_walsh//D}")
    print(f"[Z2] mixed characters=4096 outcomes={len(states)}"
          f" reflection PSD rank={rank}/{len(half)} moments={len(moments)} gates={len(gates)}")
    print(f"[Z2] E[V_0^2]={var} E[V_0 V_4]={cross} E[V_0 V_1 V_2 V_3]={order4}")
    print(f"[Z2] tilts={len(cube)} max(log mgf/sum u^2)~{worst:.9f}"
          f" quadratic rational majorant~{float(quadratic_bound):.9f}")


def check_spectrum() -> None:
    # True two-state periodic kernels with e^-energy = 1/2. U=(A1+A2)/2.
    # Its normalized fourth forward difference has the coefficients below.
    q = F(1, 2)
    R = 96
    coeff = (1, -3, 2, 2, -3, 1)
    def p(x: F) -> F:
        return sum(c*x**j for j, c in enumerate(coeff, 1))/32
    positive = p(q)**2 / (1 + q**R)
    negative = q**R*p(1/q)**2 / (1 + q**R)
    def Q(s: int) -> F:
        times = list(range(-6, 0)) + [s+i for i in range(1, 7)]
        gaps = [v-u for u, v in zip(times, times[1:] + [R-6])]
        z = num = 0
        for a in product((-1, 1), repeat=12):
            wt = prod((1 << gap) + a[i]*a[(i+1) % 12] for i, gap in enumerate(gaps))
            z += wt
            num += wt * sum(x*y for x, y in zip(a[5::-1], coeff)) * sum(
                x*y for x, y in zip(a[6:], coeff))
        need(z == 2**12*(2**R+1), "trace normalization")
        val = F(num, 1024*z)
        need(val == positive*q**s + negative*q**(-s), "two-signed Laplace law")
        return val
    values = [Q(s) for s in range(25)]
    need(all(a*c >= b*b for a, b, c in zip(values, values[1:], values[2:])),
         "log convexity")
    screen = -F(3, 16)*values[0] + values[1] - values[2]
    need(0 < screen < positive/16, "positive window polynomial")
    need(values[20] >= 2*F(1, 4)**20, "finite-distance signal")
    print(f"[W] 25 periodic moments, screen={screen} Q20={values[20]}")


def check_small_shifts() -> None:
    # WINDOW section 7. Work with unnormalized polynomial coefficients.
    def diff(values, lag):
        return [x-y for x, y in zip(values + [0]*lag, [0]*lag + values)]

    def filtered(j, n, k):
        poly = [1]*j
        for _ in range(k):
            poly = diff(poly, n)
        return poly

    cases = 0
    for n in (1, 3, 9, 27, 81):
        for k in (4, 8):
            left = filtered(n, n, k-1)
            need(sum(map(abs, left)) == n*2**(k-1), "unit smoothing")
            for m in range(1, n+1):
                right = filtered(m, n, k)
                need(diff(left, m) == right, "small displacement identity")
                need(sum(map(abs, right)) == m*2**k, "uniform normalized amplitude")
                q = F(3, 4)
                smooth = (1-q**m)/(m*(1-q))
                need(q**n <= smooth <= 1, "strict window multiplier")
                cases += 1
    print(f"[W] displacement identities={cases} including one-step shifts")


def check_gating() -> None:
    for v in [F(1), F(1, 2), F(1, 256), F(1, 10**6)]:
        T2 = 256**2/v
        B = 8*(16*T2*T2 + 4*2048**2)
        need(v/4 + (3*64**2 + 1024)/T2 <= v/2, "gated marginal")
        t2 = v**6/(1024*B)
        need(t2 < 1 and 4*t2 == (v*v/4)**3/(4*B), "positive part cutoff")
        need(0 < t2*t2/B < (v/4)**2, "nonzero lower probability")
    # A conditional iid pair with perfect Rademacher marginals. For a random
    # common sign vector, independent Walsh rows and independent overall signs
    # in the two arms give normalized dot 0 or +/-sqrt(M).
    M = 64
    H = [[(-1)**((i & k).bit_count()) for k in range(M)] for i in range(M)]
    dots = Counter()
    for i, j in product(range(M), repeat=2):
        inner = sum(a*b for a, b in zip(H[i], H[j]))
        need(inner == M*int(i == j), "Walsh row orthogonality")
        dots[inner // 8] += 1
        dots[-inner // 8] += 1
    def moment(k):
        return F(sum(w*x**k for x, w in dots.items()), 2*M*M)
    need(moment(2) == 1 and moment(4) == M, "failure of fourth-moment control")
    positive = F(sum(w for x, w in dots.items() if x > 0), 2*M*M)
    need(positive == F(1, 2*M), "rare positive dot")
    print(f"[W] gate constants=4, conditional iid contrast E[X^4]={moment(4)},"
          f" P(X>0)={positive}")


def check_obstructions() -> None:
    # Four independent two-state circles. A second temporal difference times X_i Y_j Z_l.
    # Every axial process is reflection positive, the diagonal analyticity input fails.
    q = F(1, 2)
    n = 32
    R = n
    z = 1 + q**R
    full = 2*((1+q)/2)**n/z
    agreed = 1/z/2**n
    need(0 < agreed < full < 1, "constant-sign trajectory")
    temporal = ((1-q)/2)**2 * (1+q**(R-2))/2 / z
    need(temporal >= F(1, 64), "time difference event")
    spatial = (((1+q)/2)**n/z)**3
    event = temporal * spatial
    need(event >= F(1, 2**(3*n+9)), "rare coherent sample")
    # exp(M/n) on this event, log event >= -(3n+9) because log(2)<1.
    lower = n**2-3*n-9
    norm_sq = n
    need(lower > 20*norm_sq, "coherent tilt violates a fixed budget")
    slope = (1-q**R)/z
    need(slope > 0, "cusp at a coincident time")
    # Mixture of independent signs and a rare perfectly shared copy.
    # PSD and both marginals are product laws. A positive mean alone does not force (W4).
    t = 128
    M = t**4
    p = F(1, t)
    upper = p + F(4, M*p**2)
    need(upper < F(1, 100), "rare-event obstruction")
    print(f"[controls] coherent log mgf>={lower}, sum u^2={norm_sq},"
          f" rare-copy probability<={upper}")


def main() -> None:
    check_geometry()
    check_pair_mesh()
    check_general_scales()
    check_grids()
    check_forest()
    check_spectrum()
    check_small_shifts()
    check_gating()
    check_obstructions()
    check_small_wilson()
    check_z2_wilson()
    print("PASS — exact finite tests only. No continuum or mass-gap certification.")


if __name__ == "__main__":
    main()
