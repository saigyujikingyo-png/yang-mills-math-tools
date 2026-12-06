"""Independent exact checks for the new two-torus Wilson witness.

No Monte Carlo, no numerical SU(2) truncation. Parallel positive links are
stored by (origin, direction); period-two opposite-looking links stay distinct.
"""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from pathlib import Path
import json


def shift(x, mu, periods):
    y = list(x)
    y[mu] = (y[mu] + 1) % periods[mu]
    return tuple(y)


def boundary(face, periods, edge_ids):
    x, mu, nu = face
    edges = [(x, mu), (shift(x, mu, periods), nu),
             (shift(x, nu, periods), mu), (x, nu)]
    b = 0
    for edge in edges:
        if edge not in edge_ids:
            edge_ids[edge] = len(edge_ids)
        b ^= 1 << edge_ids[edge]
    return b


def rank(columns):
    pivots = {}
    for v in columns:
        while v:
            k = v.bit_length() - 1
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    return len(pivots)


def xor_all(xs):
    out = 0
    for x in xs:
        out ^= x
    return out


def witness(periods):
    n0, n1, n2, n3 = periods
    S = [((0, 0, x2, x3), 2, 3) for x2 in range(n2) for x3 in range(n3)]
    R = [((x0, 0, x2, 0), 0, 2) for x0 in range(n0) for x2 in range(n2)]
    edges = {}
    sb = [boundary(p, periods, edges) for p in S]
    rb = [boundary(p, periods, edges) for p in R]
    assert xor_all(sb) == xor_all(rb) == 0
    kernel_dimension = len(S) + len(R) - rank(sb + rb)
    assert kernel_dimension == 2

    cover = (2*n0, n1, n2, n3)
    cover_edges = {}
    cols0, cols1 = [], []
    for p in S + R:
        x, mu, nu = p
        y = (x[0]+n0,) + x[1:]
        cols0.append(boundary(p, cover, cover_edges))
        cols1.append(boundary((y, mu, nu), cover, cover_edges))
    # Each squarefree base variable chooses precisely one preimage.
    # Closure is the affine GF(2) system sum sigma_p*(b0_p+b1_p)=sum b0_p.
    columns = [a ^ b for a, b in zip(cols0, cols1)]
    target = xor_all(cols0)
    r = rank(columns)
    ra = rank(columns + [target])
    assert ra == r + 1
    return dict(periods=periods, A=len(S), B=len(R), base_edges=len(edges),
                base_closed_subsets=2**kernel_dimension,
                cover_lift_system_rank=r, cover_augmented_rank=ra,
                closed_squarefree_cover_lifts=0,
                su2_curvature_coefficient=str(F(1, 4**(len(S)+len(R)-1))))


def quat_mul(a, b):
    # U(q)=q0 I+i(q1 sigma1+q2 sigma2+q3 sigma3).
    s = a[0]*b[0] - sum(a[i]*b[i] for i in range(1, 4))
    u, v = a[1:], b[1:]
    cross = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2],
             u[0]*v[1]-u[1]*v[0])
    return (s,) + tuple(a[0]*v[i]+b[0]*u[i]-cross[i] for i in range(3))


def inv(a):
    return (a[0], -a[1], -a[2], -a[3])


def chi(a):
    return 2*a[0]


Q24 = []
for j in range(4):
    for sign in [-1, 1]:
        q = [F(0)] * 4
        q[j] = F(sign)
        Q24.append(tuple(q))
Q24 += [tuple(F(sign, 2) for sign in signs) for signs in product([-1, 1], repeat=4)]
assert len(set(Q24)) == 24


def average(f):
    return sum((f(q) for q in Q24), F(0))/24


# The 24-cell gives the exact uniform S^3 polynomial moments through degree 4.
for degree in range(1, 5):
    for inds in combinations_with_replacement(range(4), degree):
        counts = [inds.count(i) for i in range(4)]
        val = average(lambda q: __import__('functools').reduce(lambda a, i: a*q[i], inds, F(1)))
        if any(c % 2 for c in counts):
            expected = F(0)
        elif degree == 2:
            expected = F(1, 4)
        elif max(counts) == 4:
            expected = F(1, 8)
        else:
            expected = F(1, 24)
        assert val == expected

for a in Q24:
    for b in Q24:
        convolution = average(lambda u: chi(quat_mul(a, u))*chi(quat_mul(inv(u), b)))
        assert convolution == chi(quat_mul(a, b))/2
    commutator = average(lambda k: chi(quat_mul(quat_mul(quat_mul(a, k), inv(a)), inv(k)))/2)
    assert commutator == chi(a)**2/4
assert average(lambda q: chi(q)**2) == 1
assert average(lambda q: chi(q)**4) == 2

rows = [witness(n) for n in [(2,2,2,2), (3,2,2,3), (2,2,3,2), (4,2,2,4), (2,2,1,2)]]
report = {
    'method': 'Exact rational 24-cell moments and independent affine GF(2) rank tests',
    'haar_fundamental_character_second_moment': '1',
    'haar_fundamental_character_fourth_moment': '2',
    'character_convolution_checks': 24*24,
    'conditional_one_face_commutator_checks': 24,
    'witnesses': rows,
    'scope': 'The general cylinder reduction is analytical, not proved by these finite checks.'
}
path = Path(__file__).with_name('AUDIT-NEW-LEMMAS-CHECKS.json')
path.write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
