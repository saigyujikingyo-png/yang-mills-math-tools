#!/usr/bin/env python3
"""Exact controls for G1-G3. Standard library only; no sampling or floating-point acceptance."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json

if not __debug__:
    raise RuntimeError('Do not run with -O: exact acceptance assertions are required.')


def zero(n, m=None):
    return [[F(0) for _ in range(n if m is None else m)] for _ in range(n)]


def eye(n):
    a = zero(n)
    for i in range(n):
        a[i][i] = F(1)
    return a


def transpose(a):
    return [list(r) for r in zip(*a)]


def add(a, b):
    return [[x+y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(c, a):
    return [[c*x for x in r] for r in a]


def mul(a, b):
    bt = transpose(b)
    return [[sum((x*y for x, y in zip(r, s)), F(0)) for s in bt] for r in a]


def mv(a, v):
    return [sum((x*y for x, y in zip(r, v)), F(0)) for r in a]


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def norm2(a):
    return sum(x*x for r in a for x in r)


def dot(a, b):
    return sum(x*y for r, s in zip(a, b) for x, y in zip(r, s))


def determinant(a):
    a = [r[:] for r in a]
    d = F(1)
    for j in range(len(a)):
        p = next((i for i in range(j, len(a)) if a[i][j]), None)
        if p is None:
            return F(0)
        if p != j:
            a[p], a[j] = a[j], a[p]
            d = -d
        v = a[j][j]
        d *= v
        a[j] = [x/v for x in a[j]]
        for i in range(j+1, len(a)):
            v = a[i][j]
            a[i] = [x-v*y for x, y in zip(a[i], a[j])]
    return d


def rank(a):
    a = [r[:] for r in a]
    i = 0
    for j in range(len(a[0])):
        p = next((p for p in range(i, len(a)) if a[p][j]), None)
        if p is None:
            continue
        a[i], a[p] = a[p], a[i]
        v = a[i][j]
        a[i] = [x/v for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                v = a[k][j]
                a[k] = [x-v*y for x, y in zip(a[k], a[i])]
        i += 1
        if i == len(a):
            break
    return i


def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return [a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e]


def qconj(q):
    return [q[0]] + [-x for x in q[1:]]


def left(q):
    return transpose([qmul(q, col) for col in eye(4)])


def right(q):
    return transpose([qmul(col, q) for col in eye(4)])


I4 = eye(4)
qi, qj, qk = ([F(int(i == j)) for i in range(4)] for j in (1, 2, 3))
Li, Lj, Lk = map(left, (qi, qj, qk))

# G1: rational exact residual controls, SO(4) orientation and shared holonomy.
samples_a = [[F(1), F(0), F(0), F(0)], [F(1, 2)]*4,
             [F(3, 5), F(0), F(4, 5), F(0)]]
samples_b = [[F(3, 5), F(4, 5), F(0), F(0)],
             [F(-3, 5), F(4, 5), F(0), F(0)], qi,
             [F(1), F(0), F(0), F(0)]]
count = 0
for a, b in product(samples_a, samples_b):
    assert sum(x*x for x in a) == sum(x*x for x in b) == 1
    H = mul(left(b), right(qconj(a)))
    Q = Lj
    residual = add(mul(mul(transpose(Q), H), Q), H)
    assert residual == scale(2*b[0], right(qconj(a)))
    assert mul(transpose(residual), residual) == scale(4*b[0]*b[0], I4)
    assert tr(H) == 4*a[0]*b[0]
    assert determinant(H) == determinant(Q) == 1
    count += 1
assert mul(Li, Lj) == Lk
columns = []
for a, b in product(range(4), repeat=2):
    X = zero(4)
    X[a][b] = F(1)
    columns.append([v for H in (Li, Lj, Lk)
                    for row in add(mul(X, H), mul(H, X)) for v in row])
shared_rank = rank(transpose(columns))
assert shared_rank == 16
for H, Q in ((Li, Lj), (Lj, Lk), (Lk, Li)):
    assert mul(mul(transpose(Q), H), Q) == scale(-1, H)
    assert determinant(Q) == 1

# G2: all actual isotropic edges of the 2^3 slab, with exact SU(2) lifts.
W01 = [[F(int(i == j))*(1 if i < 2 else -1) for j in range(4)] for i in range(4)]
W3 = [[F(0), F(-1), F(0), F(0)], [F(1), F(0), F(0), F(0)],
      [F(0), F(0), F(1), F(0)], [F(0), F(0), F(0), F(1)]]
assert mul(left(qi), right(qconj(qi))) == W01
# B=(1+i)/sqrt(2), A^-1=(1+i)/sqrt(2): cancel sqrt(2) exactly.
u = [F(1), F(1), F(0), F(0)]
assert scale(F(1, 2), mul(left(u), right(u))) == W3
for W in (W01, W3):
    assert mul(transpose(W), W) == I4
    assert determinant(W) == 1
X = zero(4)
X[0][0], X[1][1] = F(1), F(-1)
assert mul(X, W01) == mul(W01, X)
assert mul(X, W3) == scale(-1, mul(W3, X))
assert tr(W3) == 2
vertices = list(product(range(2), repeat=3))
index = {x: i for i, x in enumerate(vertices)}
n = len(vertices)
Eind = [4*i+j for i in range(n) for j in (0, 1)]
Find = [4*i+j for i in range(n) for j in (2, 3)]


def restriction(L, inds):
    return [[L[i][j] for j in inds] for i in inds]


# Signed field test is exchange-sign, not the sector sign.
# Check it directly, then assemble without confusing these two labels.
assert mul(X, W3) == scale(-1, mul(W3, X))

def build(sector):
    pieces = [zero(4*n) for _ in range(3)]
    edges = 0
    for x in vertices:
        for d in range(3):
            y = list(x)
            y[d] = 1-y[d]
            y = tuple(y)
            wrap = x[d] == 1
            base = (W3 if d == 2 else W01) if wrap else I4
            exchange_sign = -1 if d == 2 and wrap else 1
            assert mul(X, base) == scale(exchange_sign, mul(base, X))
            tau = -1 if sector and d == 2 and wrap else 1
            R = scale(tau, base)
            L = pieces[d]
            ix, iy = index[x], index[y]
            for i in range(4):
                L[4*ix+i][4*ix+i] += 1
                L[4*iy+i][4*iy+i] += 1
                for j in range(4):
                    L[4*ix+i][4*iy+j] -= R[i][j]
                    L[4*iy+j][4*ix+i] -= R[i][j]
            edges += 1
    assert edges == 24
    return pieces

for sector in (0, 1):
    pieces = build(sector)
    Epieces = [restriction(L, Eind) for L in pieces]
    Fpieces = [restriction(L, Find) for L in pieces]
    IE = eye(2*n)
    for a, b in product(Epieces, repeat=2):
        assert mul(a, b) == mul(b, a)
    L3shift = add(Epieces[2], scale(-2, IE))
    assert mul(L3shift, L3shift) == scale(2, IE)
    assert Fpieces[0] == Fpieces[1] == scale(2, IE)
    if sector:
        assert Fpieces[2] == scale(2, IE)
    # Build exact eigenvector v=a+sqrt(2)b with length sqrt(2) at EACH vertex.
    va, vb = [F(0)]*(4*n), [F(0)]*(4*n)
    for x, i in index.items():
        if x[2] == 0:
            vb[4*i] = 1
        else:
            va[4*i] = 1
            va[4*i+1] = -1 if sector else 1
        aa, bb = va[4*i:4*i+4], vb[4*i:4*i+4]
        assert sum(y*y for y in aa)+2*sum(y*y for y in bb) == 2
        assert sum(y*z for y, z in zip(aa, bb)) == 0
    L = add(add(pieces[0], pieces[1]), pieces[2])
    assert mv(L, va) == [2*a-2*b for a, b in zip(va, vb)]
    assert mv(L, vb) == [2*b-a for a, b in zip(va, vb)]
    assert mv(pieces[0], va) == mv(pieces[1], va) == [F(0)]*(4*n)
    assert mv(pieces[0], vb) == mv(pieces[1], vb) == [F(0)]*(4*n)
    # F even bottom 4: ordinary direction-3 constant vector is a zero mode.
    if sector == 0:
        const = [F(1)]*(2*n)
        assert mv(Fpieces[2], const) == [F(0)]*(2*n)

# G3: exact smooth quotient geometry at I, then scaling.
H = [[F(1), F(0), F(0)], [F(0), F(-1), F(0)], [F(0), F(0), F(0)]]
I3 = eye(3)
Jinv = scale(F(1, 2), I3)
Jprime = scale(-2, H)
Jsecond = add(scale(2*norm2(H), I3), scale(-2, mul(H, H)))
hess_log_v = F(1, 2)*(tr(mul(Jinv, Jsecond))-tr(mul(mul(Jinv, Jprime), mul(Jinv, Jprime))))
assert hess_log_v == 1
sym_basis = []
skew_basis = []
for i in range(3):
    K = zero(3)
    K[i][i] = 1
    sym_basis.append(K)
for i in range(3):
    for j in range(i+1, 3):
        K = zero(3)
        K[i][j] = K[j][i] = 1
        sym_basis.append(K)
        V = zero(3)
        V[i][j], V[j][i] = 1, -1
        skew_basis.append(V)
A2 = sum((norm2(add(mul(H, K), scale(-1, mul(K, H))))/(4*norm2(K)) for K in sym_basis), F(0))
T2 = sum((dot(H, scale(F(1, 4), add(mul(V, W), mul(W, V))))**2
          for V, W in product(skew_basis, repeat=2)), F(0))
assert A2 == F(3, 2)
assert T2 == F(1, 2)
assert 3*A2-hess_log_v == 2*A2+T2 == F(7, 2)
quotient_rows = []
for r in (F(1), F(1, 2), F(2), F(1, 10)):
    hv, ric, weighted = -hess_log_v/r**2, 3*A2/r**2, (2*A2+T2)/r**2
    assert hv < 0 and weighted > 0 and ric+hv == weighted
    quotient_rows.append({'r': str(r), 'Hess_minus_log_v': str(hv),
                          'Ric_quotient': str(ric), 'weighted_Ricci': str(weighted)})
# Gaussian source control: V=m2*x^2/2 and residual h*x gives equality in GQ5.
for m2, h in product((F(1), F(2), F(5, 2)), (F(0), F(3, 2), F(-4))):
    mean_shift = h/m2
    actual_kl = m2*mean_shift**2/2
    curvature_integral = h*h/(2*m2)
    assert actual_kl == curvature_integral
# Center-constant control weights 1,9: exp(KL(fair || actual))=5/3.
p0, p1 = F(1, 10), F(9, 10)
assert 1/(4*p0*p1) == F(25, 9)

out = {
    'status': 'EXACT-FINITE-CONTROLS-PASS',
    'date': '2026-12-06',
    'baseline': 'c189657eb3f7e2cd2400d4bf42d21093aaf1bb56',
    'method': 'Python standard library Fraction; no sampling, finite differences, spectral floating point or external formal kernel',
    'G1': {'rational_residual_cases': count, 'SO4_determinants': 'exactly 1',
           'joint_anticommutator_constraint_rank': shared_rank, 'unknown_matrix_entries': 16},
    'G2': {'vertices': n, 'retained_positive_direction_edges_per_sector': 24,
           'sectors': 2, 'full_dimension': 4*n, 'E_bottom': '2-sqrt(2)',
           'F_bottom_even': 4, 'F_bottom_odd': 6,
           'unit_helix': 'exact Q(sqrt(2)) eigenvector, equal per-vertex norm; normalized by sqrt(2)',
           'SU2_lifts': 'exact rational matrix identities after scalar sqrt(2) cancellation',
           'scope': 'frozen-boundary isotropic conditional slab; no actual-law typicality or vanishing beta-weighted PF1 cost'},
    'G3': {'quotient_control': quotient_rows, 'center_constant_KL': 'log(5/3)>0, zero within-sector residual gradient',
           'physical_assumptions_paid': False},
    'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
output = Path(__file__).with_name('GEOMETRY-CHECKS.json')
output.write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
