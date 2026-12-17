"""NI1–79. Finite ordinary bridge, center quotient and spliced-circle checks."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
import json
from math import acos, asinh, cos, fsum, log, pi, prod, sin, tanh
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
LOG2 = log(2)
ZERO, ONE = Q(0), Q(1)


def normalize(row):
    if any(type(a) not in (str, int, Q) for a in row):
        raise ValueError("Use integers or rational strings")
    p = tuple(Q(a) for a in row)
    if not p or min(p) < 0 or sum(p) <= 0:
        raise ValueError("Need a nonempty nonnegative row with positive sum")
    z = sum(p)
    return tuple(a/z for a in p)


def entropy(p):
    return -fsum(float(x)*log(float(x)) for x in p if x)


def binary(p):
    return entropy((p, 1-p))


def packing(p):
    if not 0 < p <= 1:
        raise ValueError("A maximum probability must be in (0,1]")
    s = int(1/p)
    v = 1-s*p
    return -s*float(p)*log(float(p)) - (float(v)*log(float(v)) if v else 0.)


def probability_table(w):
    if not w or not w[0] or any(len(x) != len(w[0]) for x in w):
        raise ValueError("Need a rectangular table")
    row = normalize([a for x in w for a in x])
    k = len(w[0])
    return tuple(row[i:i+k] for i in range(0, len(row), k))


def transpose(m):
    return tuple(tuple(x) for x in zip(*m, strict=True))


def multiply(a, b):
    if len(a[0]) != len(b):
        raise ValueError("Matrix product has incompatible shapes")
    t = transpose(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col, strict=True))
                       for col in t) for row in a)


def power(m, n):
    if type(n) is not int or n < 0 or len(m) != len(m[0]):
        raise ValueError("Need a square matrix and integer n >= 0")
    p = tuple(tuple(Q(i == j) for j in range(len(m))) for i in range(len(m)))
    while n:
        if n & 1:
            p = multiply(p, m)
        n >>= 1
        if n:
            m = multiply(m, m)
    return p


def mutual(m):
    return entropy(map(sum, m))+entropy(map(sum, transpose(m)))-entropy(
        a for r in m for a in r)


def channel_info(w, n=0):
    w = probability_table(w)
    r, s = len(w), len(w[0])
    if r % 2 or s % 2 or any(w[i][j] != w[i ^ 1][j ^ 1]
                             for i in range(r) for j in range(s)):
        raise ValueError("Rows and columns must be paired with simultaneous flip symmetry")
    # Ignoring zero-mass pairs preserves both quotients.
    w = tuple(row for row in w if sum(row))
    w = transpose(tuple(row for row in transpose(w) if sum(row)))
    r, s = len(w), len(w[0])
    p = tuple(map(sum, w))
    k = tuple(normalize(row) for row in w)
    rev = tuple(normalize(row) for row in transpose(w))
    step = multiply(k, rev)
    kn = multiply(power(step, n), k)
    law = tuple(tuple(p[i]*a for a in row) for i, row in enumerate(kn))
    assert tuple(map(sum, law)) == p
    assert list(map(sum, transpose(law))) == list(map(sum, transpose(w)))
    orbit = tuple(tuple(2*(law[i][j]+law[i][j+1]) for j in range(0, s, 2))
                  for i in range(0, r, 2))
    assert sum(map(sum, orbit)) == 1
    cost = odd_loss = 0.
    corr = ZERO
    for i in range(0, r, 2):
        for j in range(0, s, 2):
            u, v = law[i][j:j+2]
            assert law[i+1][j:j+2] == (v, u)
            if u+v:
                gamma = abs(u-v)/(u+v)
                weight = 2*(u+v)
                cost += float(weight)*(1-binary((1-gamma)/2)/LOG2)
                odd_loss += float(weight)*binary((1-gamma)/2)
                corr += weight*gamma
    even = mutual(orbit)
    total = mutual(law)
    assert abs(total-even-cost*LOG2) < 2e-12
    assert abs(odd_loss+cost*LOG2-LOG2) < 2e-12
    assert -2e-12 <= cost <= 1+2e-12
    return dict(n=n, I_plus_nats=even, c_minus_bits=cost, I_total_nats=total,
                E_abs_gamma=str(corr))


def parity_delta(p, cells):
    # For fixed first two rows, the four incidence vectors sum to zero
    # precisely when the unordered unequal pairs in the two columns agree.
    d = ZERO
    for i, j in combinations(range(len(p)), 2):
        labels = defaultdict(Q)
        for k, a in enumerate(p):
            x, y = cells[i][k], cells[j][k]
            labels[() if x == y else (min(x, y), max(x, y))] += a
        d += 2*p[i]*p[j]*(1-sum(x*x for x in labels.values()))
    return d


def half_info(data):
    p = normalize(data["weights"])
    cells = data["labels"]
    n = len(p)
    if len(cells) != n or any(len(x) != n for x in cells):
        raise ValueError("Need the same ordered half-bridge set on both axes")
    if any(type(y) is not int or y < 0 for x in cells for y in x):
        raise ValueError("Use nonnegative integer symbols")
    tau = data.get("reflection")
    if tau is not None:
        if (any(type(i) is not int for i in tau)
                or sorted(tau) != list(range(len(tau)))
                or any(tau[j] != i for i, j in enumerate(tau))
                or any(y >= len(tau) for x in cells for y in x)):
            raise ValueError("reflection must be an involution containing all labels")
    marginal = defaultdict(Q)
    moved = ZERO
    for i, j in product(range(n), repeat=2):
        y = cells[i][j]
        mass = p[i]*p[j]
        if mass and (y if tau is None else tau[y]) != cells[j][i]:
            raise ValueError("Transposing this table does not realize the stated reflection")
        marginal[y] += mass
        if cells[j][i] != y:
            moved += mass
    freq = sorted(marginal.values(), reverse=True)
    tail = sum(freq[2:], ZERO)
    d = parity_delta(p, cells)
    assert tail**2 <= 36*d
    assert max(0, moved-4*d)**2 <= 144*d
    return dict(Delta=str(d), max_mass=str(freq[0]), tail2=str(tail),
                moved=str(moved), H_parity_nats=binary(d),
                collision_loss=str(1-sum(x*x for x in freq)))


def check_channels():
    cnt = 0
    for a, b, c, d in product(range(1, 5), repeat=4):
        table = [[a,b,c,d],[b,a,d,c],[a+d,b+c,c,d+a+b],
                 [b+c,a+d,d+a+b,c]]
        values = [channel_info(table, k) for k in (0, 1, 4)]
        for v, w in zip(values, values[1:]):
            for key in ("I_total_nats", "I_plus_nats", "c_minus_bits"):
                assert v[key]+2e-12 >= w[key]
        cnt += len(values)
    m = [[1,0,0,0],[0,1,0,0],[0,0,0,0],[0,0,0,0]]
    exact = channel_info(m, 15)
    assert exact["c_minus_bits"] == 1 and exact["I_plus_nats"] == 0
    for p, r in product([Q(i, 16) for i in range(17)], range(24)):
        assert (r+1)*p*(1-p)**r <= 1
    for a, b, c in product(range(1, 11), repeat=3):
        w = normalize([a,b,c])
        assert entropy(w)+1e-12 >= packing(max(w))
    print(f"NI6–15    {cnt} exact powered channels, 408 collision and 1000 entropy bounds")


def filler_cost(q, f, axis, anchor, bits):
    # One auxiliary complement, all binary segment outcomes equally likely.
    # labels[x] is the signature of segment x established with that complement.
    labels = (f[anchor & ~(1 << axis)], f[anchor | (1 << axis)])
    best = min(labels)
    block = tuple(i for i, label in enumerate(labels) if label == best)
    res = sum(labels[0] == labels[1] and f[a] != f[a ^ (1 << axis)]
              for a in bits)
    return block, Q(res, 2*len(bits))


def check_cells():
    n = 0
    for q in (2, 3):
        bits = range(1 << q)
        for f in product(range(2), repeat=len(bits)):
            m = Q(max(Counter(f).values()), len(bits))
            for shift in bits:
                # Distinct auxiliary proposals may all be fixed arbitrarily in NI16.
                data = [filler_cost(q, f, i, (shift+i) % len(bits), bits)
                        for i in range(q)]
                a = prod(Q(len(block), 2) for block, _ in data)
                cells = [x for x in bits if all(((x >> i) & 1) in block
                         for i, (block, _) in enumerate(data))]
                assert a == Q(len(cells), len(bits))
                actual = Q(sum(f[x] != f[y] for x in cells for y in cells),
                           len(bits)**2)
                assert a*a-a*m <= actual <= sum(d for _, d in data)
                n += 1
    # Symmetric bad-edge sets in the conditional iid comparison.
    nc = 0
    pairs = list(combinations_with_replacement(range(4), 2))
    for mask in range(1 << len(pairs)):
        w = [[0]*4 for _ in range(4)]
        for h, (i, j) in enumerate(pairs):
            w[i][j] = w[j][i] = (mask >> h) & 1
        two = multiply(w, w)
        z = two
        for q in (2, 4, 6, 8):
            assert sum(z[i][i] for i in range(4))*4**q >= sum(map(sum, w))**q
            z = multiply(z, two)
            nc += 1
    print(f"NI16–21   {n} hybrid replacements, {nc} symmetric even cycles")


def check_layers():
    n = 0
    for size in (2, 3, 5):
        for nums in combinations_with_replacement(range(8), size):
            p = tuple(Q(v, 7) for v in nums)
            for power_n in (1, 2, 5):
                a = ONE-sum(x**(size*power_n) for x in p)/size
                b = 1-prod(p)**power_n
                assert 0 <= a <= b <= power_n*(1-prod(p))
                n += 1
    # Fractional activation can be invisible on an uncharged majority of signs.
    # Averaging over the external data gives a Hilbert vector for each symbol.
    tested = 0
    for mask in range(1, 16):
        for u, v in product(range(16), repeat=2):
            active = sum((mask >> i) & 1 for i in range(4))
            diff = sum(((mask & (u ^ v)) >> i) & 1 for i in range(4))
            mu = active/4
            t = diff/active
            norm_delta = diff**.5
            loss = mu*acos(max(-1, min(1, 1-2*t)))/pi
            assert loss <= (mu/2)**.5*norm_delta+1e-13
            tested += 1
    print(f"NI23–30   {n} layer products, {tested} odd-vector angle checks")


def brute_delta(p, a):
    mass = ZERO
    for i, j, k, l in product(range(len(p)), repeat=4):
        mult = Counter((a[i][k], a[i][l], a[j][k], a[j][l]))
        if any(v % 2 for v in mult.values()):
            mass += p[i]*p[j]*p[k]*p[l]
    return mass


def sign_cost(p, s):
    return ONE-sum(p[i]*p[j]*sum(a*x*y for a, x, y in
                       zip(p, s[i], s[j], strict=True))**2
                   for i, j in product(range(len(p)), repeat=2))


def check_rectangles():
    n = 0
    for tau in ((0,1,2), (0,2,1)):
        for diag in product([x for x in range(3) if x == tau[x]], repeat=3):
            for upper in product(range(3), repeat=3):
                a = [[diag[i] if i == j else 0 for i in range(3)] for j in range(3)]
                for (i, j), t in zip(combinations(range(3), 2), upper, strict=True):
                    a[i][j], a[j][i] = t, tau[t]
                p = normalize((1, 2, 5))
                info = half_info(dict(weights=p, labels=a, reflection=tau))
                d = Q(info["Delta"])
                assert d == brute_delta(p, a)
                costs = []
                for signs in product((-1,1), repeat=3):
                    h = [[signs[x] for x in row] for row in a]
                    r = sign_cost(p, h)
                    assert 0 <= r <= 2*d
                    costs.append(r)
                assert sum(costs)/len(costs) == d
                n += 1
    for weights in product(range(5),repeat=5):
        mass = sum(weights)
        running = 0
        for w in weights:
            if 2*running >= mass:
                break
            running += w
        assert mass <= 2*running <= mass+2*max(weights)
        assert binary(mass/40)+1e-14 >= mass*LOG2/20
    print(f"NI31–42   {n} reflected three-letter arrays, {8*n} signed purities")


def sign_mask_rows(group):
    masks = []
    for u in group:
        for v in group:
            if u < v:
                masks.append((u, v))
    return masks


def cut_purity_costs():
    # Four independent fair bits A,B,C,D. Use integer row-pair Hamming distances
    # for the three flattenings. Costs are returned with denominator 16^2.
    groups = []
    for subset in (1, 3, 9):
        idx = [i for i in range(16) if i & ~subset == 0]
        rest = [i for i in range(16) if i & subset == 0]
        terms = []
        for u, v in sign_mask_rows(idx):
            terms.append((v-u, sum(1 << (c+u) for c in rest)))
        groups.append((len(rest), terms))

    def score(x, n, terms):
        total = 0
        for shift, locations in terms:
            dist = ((x ^ (x >> shift)) & locations).bit_count()
            total += 8*dist*(n-dist)
        return total

    for word in range(1 << 16):
        a, b, d = (score(word, n, terms) for n, terms in groups)
        assert a <= b+d
    # Correlation across a gap invalidates the conditional-variance split.
    p = normalize([1,1])
    h = [[1,1],[1,-1]]
    assert sign_cost(p, h) == Q(1, 2)
    print("NI43–49   all 65536 four-bit signs under the two overlapping cuts")


def bit3(x):
    return (x & 1, (x >> 1) & 1, (x >> 2) & 1)


def relative(x, kind):
    a, b, e = x & 3, (x >> 2) & 3, (x >> 4) & 1
    if kind == "quadratic":
        a ^= b*e
    u, v = a & 1, a >> 1
    if kind == "gated" and not e:
        return (0,0,0)
    return (1-u, 1-v, 1-(u ^ v))


def all_directions(v, t):
    # Ordinary i-th row followed by both signs of every diagonal kl.
    ret = [tuple(v[j] ^ t[i] for j in range(4) if j != i) for i in range(4)]
    for k, l in combinations(range(4), 2):
        i, j = [r for r in range(4) if r not in (k,l)]
        ret.extend([(v[k]^v[l], v[i]^t[j], v[j]^t[i])]*2)
    return tuple(ret)


def check_incidence():
    # j=3. A shifted second half flips v_j, never any of the relative t's.
    laws = []
    for kind in ("linear", "quadratic", "gated"):
        freq = Counter(relative(x, kind) for x in range(32))
        assert set(freq.values()) == ({4,16} if kind == "gated" else {8})
        law = Counter()
        for t, n in freq.items():
            for v in product((0,1), repeat=4):
                directions = all_directions(v,t+(0,))
                assert len(directions) == 16
                assert directions[3] == v[:3]
                law[directions] += n
        laws.append(law)
        for i in range(3):
            w = [1]*32
            table = [[relative(x ^ y, kind)[i] for y in range(32)] for x in range(32)]
            d = Q(half_info(dict(weights=w, labels=table))["Delta"])
            assert d == (ZERO if kind == "linear" else Q(3,8))
            assert sign_cost(normalize(w), [[1-2*x for x in row] for row in table]) == 2*d
        # Simultaneous S3 invariance of relative coordinates.
        for x in freq:
            assert freq[x] == freq[x[1],x[0],x[2]] == freq[x[1],x[2],x[0]]
    assert laws[0] == laws[1] and laws[0] != laws[2]
    # All short-circle compensating labels plus their relative references.
    for n in (1, 3, 7):
        joint, conditional = Counter(), defaultdict(Counter)
        for i, w, s, t in product(range(n), range(8), range(8), range(8)):
            y = (i, w ^ s), (i, w ^ t)
            joint[y] += 1
            conditional[s ^ t][y] += 1

        def mutual_counts(y):
            a, b = Counter(), Counter()
            for (u,v), weight in y.items():
                a[u] += weight
                b[v] += weight
            return (entropy(normalize(tuple(a.values())))+
                    entropy(normalize(tuple(b.values())))-
                    entropy(normalize(tuple(y.values()))))

        assert abs(mutual_counts(joint)-log(n)) < 1e-12
        assert all(abs(mutual_counts(y)-log(8*n)) < 1e-12 for y in conditional.values())
    print("NI50–52,64–65  same full 16-direction law, Delta=0 vs 3/8; violating gated law")


def convolve(a, b):
    return tuple(sum(a[i]*b[i ^ j] for i in range(8)) for j in range(8))


def moments(a):
    return tuple(sum((-1)**((i & j).bit_count())*p for i, p in enumerate(a))
                 for j in range(8))


def polynomial_obstructions(m):
    t = [x*x for x in m]
    planes = sorted({tuple(sorted((0,i,j,i ^ j))) for i,j in combinations(range(1,8),2)})
    assert len(planes) == 7
    residuals = {(i,j,k): m[i]*m[j]*m[k] for _,i,j,k in planes}
    for T in planes+[tuple(range(8))]:
        negatives = {tuple(k for k in T if (x & k).bit_count() % 2) for x in range(1,8)}
        for minus in sorted(negatives):
            if minus:
                pos = prod(t[k] for k in T if k not in minus)
                neg = prod(t[k] for k in minus)
                residuals[(T,minus)] = pos-neg
    assert len(residuals) == 35
    return [str(-v) for v in residuals.values() if v < 0]


def joint_info(weights):
    # Indices are binary vectors with the first axis as low bit. All subgroup
    # membership, signs and rate comparisons use exact rational arithmetic.
    a = normalize(weights)
    if len(a) != 8:
        raise ValueError("Expected eight weights for a three-bit posterior")
    m = moments(a)
    S = [k for k, x in enumerate(m) if x]
    char = lambda x, k: (-1)**((x & k).bit_count())
    shifts = [x for x in range(8) if all(m[k]*char(x,k) > 0 for k in S)]
    support = all(m[j ^ k] for j,k in product(S,repeat=2))
    K = [x for x in range(8) if all(char(x,k) == 1 for k in S)]
    rates = {}
    if support:
        for x in range(1,8):
            if x != min(x ^ h for h in K) or x in K:
                continue
            ratios = prod(abs(m[k])**char(x,k) for k in S)
            rates[x] = str(ratios)
    failures = polynomial_obstructions(m)
    ok = bool(shifts) and support and all(Q(t) >= 1 for t in rates.values())
    assert ok == (not failures)
    return dict(moments=[str(x) for x in m], subgroup=support,
                shifts=shifts, uniform_subgroup=K, rate_ratios=rates,
                failed_margins=failures, admissible=ok)


def check_joint():
    count = 0
    for mask in range(1,256,2):
        K = [x for x in range(8) if (mask >> x) & 1]
        if any((i ^ j) not in K for i,j in product(K,repeat=2)):
            continue
        for seed in range(5):
            law = normalize([int(x in K) for x in range(8)])
            exps = [((i+2*seed)*seed) % 5 for i in range(8)]
            for y in range(1,8):
                p = (1-Q(1,2**exps[y]))/2
                law = tuple((1-p)*law[x]+p*law[x ^ y] for x in range(8))
            for shift in range(8):
                info = joint_info([law[x ^ shift] for x in range(8)])
                assert info['admissible'] and shift in info['shifts']
                assert info['uniform_subgroup'] == K
                assert len(info['rate_ratios']) == 8//len(K)-1
                for x, t in info['rate_ratios'].items():
                    assert Q(t) == 2**((4//len(K))*sum(exps[x ^ y] for y in K))
                count += 1
    for kind, w in enumerate(([2,1,1,0], [1,1,1,0], [11,4,4,1])):
        info = joint_info(w*2)
        assert not info['admissible']
        if kind == 0:
            assert not info['subgroup']
        elif kind == 1:
            assert info['subgroup'] and not info['shifts']
        else:
            assert info['subgroup'] and info['shifts']
            assert Q(info['rate_ratios'][3]) == Q(4,5)
    assert "9/400" in info['failed_margins']
    for mask in range(1,256):
        w = [int((mask >> x) & 1) for x in range(8)]
        joint_info(w)
    # NI49e. Compare actual three-copy products without naming the two labels.
    count_triples = 0
    for weights in ([11,4,4,1,11,4,4,1],[2,1,0,1,2,0,1,4],[1,2,3,5,8,13,21,34]):
        m = moments(weights)
        pair = [[sum((-1)**((i & (x ^ y)).bit_count()) * w for x,w in enumerate(weights))
                 for y in range(8)] for i in range(8)]
        for i,j in product(range(8),repeat=2):
            assert sum(a*w for a,w in zip(pair[i], weights,strict=True)) == m[i]**2
            assert sum(pair[i][y]*pair[j][y]*w for y,w in enumerate(weights)) == m[i]*m[j]*m[i ^ j]
            count_triples += 1
    print(f"NI49a–f   {count} jump laws, 35 inequalities, 255 supports, {count_triples} triples")


def check_information():
    roots = 0
    for u, v in product([Q(i, 8) for i in range(9)], repeat=2):
        if v < u*u:
            continue
        law = tuple((1+6*u+v)/8 if not i else
                    (1-v)/8 if i.bit_count() % 2 else (1-2*u+v)/8
                    for i in range(8))
        assert min(law) >= 0 and sum(law) == 1
        assert moments(law) == (ONE,)+(u,)*6+(v,)
        ln = law
        for q in range(2, 9):
            ln = convolve(ln, law)
            assert moments(ln) == (ONE,)+(u**q,)*6+(v**q,)
            if q % 2 == 0:
                z = u**q
                a, b = (1-v**q)/2, sum(ln[i] for i in (3,5,6))
                p = (1-z)/2
                assert p == a/2+2*b/3
                assert a <= 2*p*(1-p)
                assert b >= 3*p**2/2
                if u < 1:
                    if q == 2:
                        assert 2*(1+z) > (1+u)**2
                    h0 = packing(float((1+z)/2)**(1/q))
                    h1 = binary((1-u)/2)
                    assert h0 < h1
                roots += 1
    for j in range(1, 30):
        t = Q(j, 60)
        tab = [[0,1],[1,1]]
        or_d = Q(half_info(dict(weights=[1-t,t], labels=tab))["Delta"])
        assert or_d == (2*t*(1-t))**2
        tab[1][1] = 0
        assert Q(half_info(dict(weights=[1-t,t], labels=tab))["Delta"]) == 0
        for q in (2,4,6,8):
            p = Q(j, 60)
            a = 1-float(1-p)**(1/q)
            b = (1-float(1-2*p)**(1/q))/2
            assert 0 < a < b < .5
            assert abs(1-(1-a)**q-float(p)) < 1e-13
            assert abs((1-(1-2*b)**q)/2-float(p)) < 1e-13
            assert abs(binary(a)-packing(1-a)) < 1e-12
    print(f"NI53–63   {roots} convolution laws, 116 attained binary information bounds")



def check_center_reports():
    # Verify subgroup classifications and the per-change blind cosets of NI76.
    subgroups = [tuple(i for i in range(8) if (mask >> i) & 1)
                 for mask in range(1, 256, 2)
                 if all((mask >> (i ^ j)) & 1 for i, j in product(range(8), repeat=2)
                        if ((mask >> i) & 1) and ((mask >> j) & 1))]
    assert len(subgroups) == 16
    coset_count = 0
    for H in subgroups:
        s = 8//len(H)
        for G in subgroups:
            fixed = set(H).intersection(G)
            assert Q(len(G)-len(fixed), len(G)) == 1-Q(1, len(G)//len(fixed))
        for b in set(range(8)).difference(H):
            blind = {a for a in range(1, 8) if (b ^ a) in H}
            assert blind == {b ^ x for x in H} and len(blind) <= 4
            if s == 8:
                assert len(blind) == 1
            if {1,2,4}.issubset(blind):
                assert s == 2 and set(H) == {0,3,5,6}
            coset_count += 1
    # H-invariant readouts with arbitrary orbit weights.
    n = 0
    for sizes in product((1,2,4,8), repeat=3):
        for x in product((1,2,5,8), repeat=3):
            p = normalize(x)
            rows = [q/s for q,s in zip(p,sizes,strict=True) for _ in range(s)]
            chi = sum(q*(1-Q(1,s)) for q,s in zip(p,sizes,strict=True))
            cost = sum(q*(1-q)/s for q,s in zip(p,sizes,strict=True))
            alpha = sum(q*q for q in rows)
            assert alpha == 1-chi-cost and alpha <= max(rows)
            assert entropy(p)+1e-12 >= 2*LOG2*float(cost)
            assert entropy(p)+1e-12 >= 2*LOG2*float(1-sum(q*q for q in p))
            n += 1
    for N, s in product(range(1,8),range(1,8)):
        g = Q(8*N,8*N+s)
        assert 1-Q(N+s,8*N+s) == 7*g/8
    # Genuine positive compression. A uniform prior, four classes, two repeated
    # measurements made independently given a label. Q may merge original labels.
    cases = 0
    for assign in product(range(2), repeat=4):
        for a,b in product((Q(1,6),Q(1,2),Q(2,3)), repeat=2):
            rows = [(p*p,p*(1-p),p*(1-p),(1-p)**2)
                    for p in ((a,b)[k] for k in assign)]
            for label in product(range(2),repeat=4):
                posterior = [[sum(rows[i][j] for i in range(4) if label[i]==l)
                              /sum(rows[i][j] for i in range(4))
                              for l in range(2)] for j in range(4)]
                projection = multiply(rows, posterior)
                for i,k in product(range(4),repeat=2):
                    if assign[i] == assign[k]:
                        assert projection[i] == projection[k]
                diagonal = sum(sum(Q(label[i] == label[j],
                                  assign.count(assign[i])) for j in range(4)
                                  if assign[i] == assign[j]) for i in range(4))/4
                alpha = sum(sum(rows[i][j] for i in range(4))/4
                            *sum(t*t for t in posterior[j]) for j in range(4))
                assert alpha == sum(projection[i][label[i]] for i in range(4))/4
                assert diagonal >= alpha >= sum(sum(x*x for x in row)
                                                for row in projection)/4
                cases += 1
    assert (Q(1,4)-Q(1,10))*2/3 == Q(1,10)
    assert Q(1,4)*4/3 == Q(1,3)
    assert Q(1,4)*6/7 == Q(3,14)
    assert Q(1,4)*12/7 == Q(3,7)
    print(f"NI66–77   {coset_count} blind cosets, {n} orbit posteriors, {cases} positive compressions")

def controls():
    a, b = (1/tanh(pi*r/32) for r in (1,3))
    assert all(0 < (4*a*b/(a+b)**2)**k < 1 for k in (1,3))
    assert Q(4,3)**3 == Q(64,27)
    for ratio in (1,2,4,16,64):
        for n in (128, 1024, 8192):
            N = n*ratio
            d = 4*sin(pi/N)**2
            energy = 2*n*asinh(sin(pi/N))
            assert abs(energy-2*pi/ratio) < 0.002/ratio
            r = (2/d)/fsum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
            if ratio == 1:
                assert r <= 2/3+1e-12 and 2*energy < 32
            assert 0 <= 1-r*r <= 8/ratio**2
    assert 2-40*Q(1,20) == 0
    for j in range(1, 32):
        r = Q(j, 32)
        k = lambda t: 1+3*r**t
        assert k(1)*k(3)-k(2)**2 == 3*r*(1-r)**2 > 0
    for v in (Q(1,3),Q(1,2),Q(5,6)):
        for thick in range(1, 9):
            total = corr = 0
            for spins in product((-1,1), repeat=thick+1):
                weight = prod(1+v*s*t for s,t in zip(spins,spins[1:]))
                total += weight
                corr += weight*spins[0]*spins[-1]
            assert corr/total == v**thick and v**thick > v**(thick+1)
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    for L in (256, 4096, 65536):
        assert 4*sin(pi/L)**2 < 1/log(L)
    for a, b, u, v in product(range(1, 5), repeat=4):
        if u != v:
            assert (a+b)*(a*u*u+b*v*v)-(a*u+b*v)**2 == a*b*(u-v)**2 > 0
    print("NI78–79   compact U(1), Maxwell orders, conformal heat, 24 Ising chains, UV")


def audit():
    doc = (ROOT/"README.md").read_text()
    tags = [int(i) for i in re.findall(r"\\tag\{NI(\d+)\}", doc)]
    assert tags == list(range(1, 80)), tags
    extra = re.findall(r"\\tag\{NI(\d+[a-z]+)\}", doc)
    assert extra == ["35a","49a","49b","49c","49d","49e","49f"]
    assert doc.count(r"\(") == doc.count(r"\)")
    assert doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for url in links:
        assert (ROOT/url.split("#")[0]).is_file(), url
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    calls = re.findall(r"^#print axioms Incidence179\.(\w+)", src, re.MULTILINE)
    assert names == calls and len(names) == len(set(names)) > 0
    print(f"Audit     {len(tags)+len(extra)} displays, {len(links)} links, {len(names)} proofs")
    return names


def lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("No read-only Mathlib cache")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    p = subprocess.run(["elan", "run", release, "lean", "-j2",
                        "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Incidence179\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps.extend((name, "") for name in re.findall(
        r"'Incidence179\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0  {len(deps)} declarations, no warnings, dependencies checked")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true", help="Check the proofs from the local library")
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--half", metavar="FILE", help="NI32 table with weights and labels; - reads stdin")
    inputs.add_argument("--joint", metavar="FILE", help="NI49b three-bit posterior; - reads stdin")
    inputs.add_argument("--channel", metavar="FILE", help="NI6 channel with weights and n; - reads stdin")
    args = parser.parse_args()
    supplied = args.half or args.joint or args.channel
    if supplied:
        raw = sys.stdin.read() if supplied == "-" else Path(supplied).read_text()
        data = json.loads(raw)
        if args.half:
            out = half_info(data)
        elif args.joint:
            out = joint_info(data["weights"])
        else:
            out = channel_info(data["weights"], data.get("n", 0))
        print(json.dumps(out, indent=2))
        if not args.lean:
            return
    for test in (check_channels, check_cells, check_layers, check_rectangles,
                 cut_purity_costs, check_joint, check_incidence, check_information, check_center_reports, controls):
        test()
    names = audit()
    if args.lean:
        lean(names)


if __name__ == "__main__":
    main()

