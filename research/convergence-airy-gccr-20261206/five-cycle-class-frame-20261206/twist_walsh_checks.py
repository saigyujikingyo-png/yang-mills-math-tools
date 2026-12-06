#!/usr/bin/env python3
"""Exact finite controls for TW; no SU(2) sampling or physical gap claim."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
import json
import random


def chi(s, x):
    return -1 if (s & x).bit_count() % 2 else 1


def kernel_basis(columns):
    pivots = {}
    basis = []
    for i, col in enumerate(columns):
        relation = 1 << i
        while col:
            bit = col.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = col, relation
                break
            old_col, old_relation = pivots[bit]
            col ^= old_col
            relation ^= old_relation
        if not col:
            basis.append(relation)
    return basis, len(pivots)


def span(basis):
    values = [0]
    for v in basis:
        values += [x ^ v for x in values]
    return values


def current_coefficients(D, T, ts, k=6):
    basis, rank = kernel_basis(D)
    A = [F(0)] * (1 << k)
    for mask in span(basis):
        h, weight, boundary = 0, F(1), 0
        for i in range(len(D)):
            if mask >> i & 1:
                h ^= T[i]
                boundary ^= D[i]
                weight *= ts[i]
        assert boundary == 0
        A[h] += weight
    assert A[0] >= 1
    coeff = [x / A[0] for x in A]
    assert coeff[0] == 1 and all(0 <= x <= 1 for x in coeff)
    return coeff, rank, len(basis)


def inverse_walsh(a):
    size = len(a)
    p = [sum(a[s] * chi(s, t) for s in range(size)) / size
         for t in range(size)]
    assert sum(p) == 1 and all(x > 0 for x in p)
    return p


def direct_kernel(D, T, ts, nspin=4, k=6):
    Z = [sum(prod(1 + ts[i] * chi(D[i], spin) * chi(T[i], twist)
                  for i in range(len(D)))
             for spin in range(1 << nspin)) / (1 << nspin)
         for twist in range(1 << k)]
    return [z / sum(Z) for z in Z]


def six_coordinate_tori():
    sites = list(product(range(2), repeat=4))
    edges = {(x, mu): i for i, (x, mu) in
             enumerate(product(sites, range(4)))}
    pairs = list(combinations(range(4), 2))
    D, T, group = [], [], []
    for i, (mu, nu) in enumerate(pairs):
        for x in sites:
            if any(x[j] for j in range(4) if j not in (mu, nu)):
                continue
            xm, xn = list(x), list(x)
            xm[mu] ^= 1
            xn[nu] ^= 1
            ee = [edges[x, mu], edges[tuple(xm), nu],
                  edges[tuple(xn), mu], edges[x, nu]]
            assert len(set(ee)) == 4
            D.append(sum(1 << e for e in ee))
            T.append((1 << i) if x[mu] == x[nu] == 0 else 0)
            group.append(i)
    assert len(D) == 24
    basis, rank = kernel_basis(D)
    planes = [sum(1 << j for j, g in enumerate(group) if g == i)
              for i in range(6)]
    assert rank == 18 and len(basis) == 6
    assert set(span(basis)) == set(span(planes))
    ts = [F(1, 2 + j % 5) for j in range(24)]
    a, _, _ = current_coefficients(D, T, ts)
    rs = [prod(ts[j] for j, g in enumerate(group) if g == i)
          for i in range(6)]
    assert all(a[s] == prod(rs[i] for i in range(6) if s >> i & 1)
               for s in range(64))
    K = inverse_walsh(a)
    direct = []
    for twist in range(64):
        factors = []
        for i in range(6):
            local_t = [ts[j] for j, g in enumerate(group) if g == i]
            # The center coboundary image is exactly the six even-parity
            # constraints: rank 18 plus six independent cycle relations.
            total = F(0)
            for first in product((-1, 1), repeat=3):
                last = chi(1 << i, twist) * prod(first)
                total += prod(1 + t * sign for t, sign in
                              zip(local_t, first + (last,)))
            factors.append(total / 8)
        direct.append(prod(factors))
    assert K == [z / sum(direct) for z in direct]
    return {'cells': '(2,2,2,2)', 'selected_faces': 24,
            'boundary_rank': rank, 'closed_current_dimension': 6,
            'closed_currents_checked': 64, 'twists_checked': 64}


def product_channel(rs, tau):
    return prod((1 + r * chi(1 << i, tau)) / 2
                for i, r in enumerate(rs))


def conditioning_and_correlation():
    H = [t for t in range(64) if not t & 24]
    L, nu = (0, 8, 16, 24), 32
    p = [F(0)] * 64
    moments = [F(0)] * 64
    for zeta in range(64):
        rs = [F(1, 81)] * 6
        rs[5] = F(1, 16) if not zeta & nu else F(1, 81)
        for tau in range(64):
            p[tau] += product_channel(rs, tau ^ zeta) / 64
        for s in range(64):
            a = prod((rs[i] for i in range(6) if s >> i & 1), start=F(1))
            moments[s] += a * chi(s, zeta) / 64
    assert all(isinstance(x, F) for x in p + moments)
    assert all(sum(chi(s, z) for z in range(64)) == 0 for s in range(1, 64))
    assert all(sum(p[t] * chi(s, t) for t in range(64)) == moments[s]
               for s in range(64))
    D, N = sum(moments[s] for s in L), sum(moments[s ^ nu] for s in L)
    mass = sum(p[t] for t in H)
    bias = sum(p[t] * chi(nu, t) for t in H) / mass
    assert mass == F(1, 4) and D == 4 * mass
    assert bias == N / D == F(65, 2592)
    rng = random.Random(406)
    checks = 0
    for j in range(24):
        delta = F(j + 1, 30)
        raw = [rng.randrange(1, 11) for _ in range(64)]
        bad = [F(x, sum(raw)) for x in raw]
        mixed = [(1 - delta) * p[t] + delta * bad[t] for t in range(64)]
        b = sum(mixed[t] * chi(nu, t) for t in H) / sum(mixed[t] for t in H)
        Dg, Ng = (1 - delta) * D, (1 - delta) * N
        assert abs(b) <= (abs(Ng) + 4 * delta) / (Dg + 4 * delta)
        checks += 1
    delta = F(1, 10)
    uniform_good_mass = F(9, 40)
    sharp = delta / (uniform_good_mass + delta)
    assert sharp == 4 * delta / (F(9, 10) + 4 * delta) == F(4, 13)
    return {'uniform_label_amplitude_correlation_bias': str(bias),
            'H_mass': str(mass), 'weighted_character_checks': 64,
            'bad_set_bound_checks': checks, 'sharp_bad_set_example': str(sharp)}


def run():
    rng = random.Random(624)
    direct_checks = 0
    for case in range(16):
        D = [rng.randrange(16) for _ in range(6)]
        T = [rng.randrange(64) for _ in D]
        ts = [F(rng.randrange(1, 5), 6) for _ in D]
        a, _, _ = current_coefficients(D, T, ts)
        assert inverse_walsh(a) == direct_kernel(D, T, ts)
        direct_checks += 64
    result = {'status': 'PASS', 'arithmetic': 'Exact Python Fraction and GF(2)',
              'finite_arbitrary_systems': 16,
              'direct_spin_vs_current_twist_comparisons': direct_checks,
              'coordinate_tori': six_coordinate_tori(),
              'conditioning': conditioning_and_correlation(),
              'scope': 'Finite binary center kernels and deliberately chosen amplitude/class controls; not SU(2) Haar sampling or physical-scale bounds.'}
    text = json.dumps(result, ensure_ascii=False, indent=2) + '\n'
    Path(__file__).with_name('TWIST-WALSH-CHECKS.json').write_text(text)
    print(text, end='')


if __name__ == '__main__':
    run()
