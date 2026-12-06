"""Exact finite controls for CONJUGATION-RANK-RIGIDITY.md; standard library only."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json


def tr(A):
    return [list(t) for t in zip(*A)]


def mm(A, B):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*B)] for row in A]


def add(A, B, s=1):
    return [[a + s * b for a, b in zip(ar, br)] for ar, br in zip(A, B)]


def scale(a, A):
    return [[a * x for x in row] for row in A]


def norm2(A):
    return sum(x * x for row in A for x in row)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def qmul(a, b):
    w, x, y, z = a
    W, X, Y, Z = b
    return [w * W - x * X - y * Y - z * Z,
            w * X + x * W + y * Z - z * Y,
            w * Y - x * Z + y * W + z * X,
            w * Z + x * Y - y * X + z * W]


QB = eye(4)
I = eye(4)
LEFT = [tr([qmul(a, b) for b in QB]) for a in QB[1:]]
RIGHT = [tr([qmul(b, a) for b in QB]) for a in QB[1:]]
SB = [I] + [mm(a, b) for a in LEFT for b in RIGHT]
Q = mm(LEFT[0], RIGHT[0])


def sign_under(T, S):
    image = mm(mm(T, S), tr(T))
    if image == S:
        return 1
    assert image == scale(-1, S)
    return -1


def ldl_positive(A):
    """Exact no-pivot LDL certificate for symmetric positive definite A."""
    n = len(A)
    assert A == tr(A)
    L = [[F(0) for _ in range(n)] for _ in range(n)]
    D = []
    for j in range(n):
        L[j][j] = F(1)
        pivot = F(A[j][j]) - sum(L[j][k] ** 2 * D[k] for k in range(j))
        assert pivot > 0, (j, pivot)
        D.append(pivot)
        for i in range(j + 1, n):
            L[i][j] = (F(A[i][j]) - sum(L[i][k] * D[k] * L[j][k]
                                      for k in range(j))) / pivot
    reconstructed = mm(mm(L, [[D[i] if i == j else F(0)
                               for j in range(n)] for i in range(n)]), tr(L))
    assert reconstructed == A
    return D


def sqrt_upper(q, bits=48):
    assert q >= 0
    q = F(q)
    unit = 1 << bits
    scaled_num = q.numerator * unit * unit
    ceil_scaled = (scaled_num + q.denominator - 1) // q.denominator
    k = isqrt(ceil_scaled)
    if k * k < ceil_scaled:
        k += 1
    out = F(k, unit)
    assert out * out >= q
    return out


VERTS = list(product(range(2), repeat=3))
INDEX = {x: i for i, x in enumerate(VERTS)}
EDGES = []
for x in VERTS:
    for direction in range(3):
        y = list(x)
        y[direction] = (y[direction] + 1) % 2
        y = tuple(y)
        T, tau, label = I, 1, "I"
        if direction == 2 and x[2] == 1:
            T, tau, label = LEFT[1], -1, "L_j"
            if x == (1, 0, 1):
                T, label = RIGHT[1], "R_j"
        if direction == 0 and x == (1, 0, 0):
            T, label = LEFT[0], "L_i"
        if direction == 1 and x == (0, 1, 0):
            T, label = RIGHT[0], "R_i"
        EDGES.append((INDEX[x], INDEX[y], T, tau, direction, label))


def signed_energy(X):
    return sum(norm2(add(mm(X[x], T), mm(T, X[y]), -tau))
               for x, y, T, tau, _, _ in EDGES)


def ordinary_energy(S):
    return sum(norm2(add(mm(S[x], T), mm(T, S[y]), -1))
               for x, y, T, _, _, _ in EDGES)


def component_laplacian(S):
    A = [[0 for _ in VERTS] for _ in VERTS]
    for x, y, T, _, _, _ in EDGES:
        s = sign_under(T, S)
        A[x][x] += 1
        A[y][y] += 1
        A[x][y] -= s
        A[y][x] -= s
    return A


def main():
    assert len(EDGES) == 24 and len(VERTS) == 8
    for T in LEFT + RIGHT:
        assert mm(tr(T), T) == I
    for j, A in enumerate(SB):
        assert A == tr(A)
        if j:
            assert sum(A[i][i] for i in range(4)) == 0
        for k, B in enumerate(SB):
            assert sum(a * b for ar, br in zip(A, B) for a, b in zip(ar, br)) == (4 if j == k else 0)
    loop_values = [sum(4 * int(sign_under(T, S) == -1)
                       for T in [LEFT[0], LEFT[1], RIGHT[0], RIGHT[1]]) for S in SB]
    assert loop_values == [0, 8, 8, 12, 8, 8, 12, 12, 12, 16]
    gamma = F(3, 5)
    scalar = component_laplacian(I)
    scalar_eigenvalues = []
    for chi in VERTS:
        v = [(-1) ** sum(a * b for a, b in zip(chi, x)) for x in VERTS]
        lam = 4 * sum(chi)
        assert [sum(a * b for a, b in zip(row, v)) for row in scalar] == [lam * a for a in v]
        scalar_eigenvalues.append(lam)
    pivots = []
    for S in SB[1:]:
        A = component_laplacian(S)
        shifted = [[F(A[i][j]) - (gamma if i == j else 0) for j in range(8)] for i in range(8)]
        pivots.append([str(x) for x in ldl_positive(shifted)])
    assert mm(tr(Q), Q) == I
    assert signed_energy([Q for _ in VERTS]) == 0
    # Direct reconstruction of genuine SF1 transports B v A^{-1}.
    for _, _, T, _, _, label in EDGES:
        if label == "I":
            B, Ainv = QB[0], QB[0]
        elif label.startswith("L_"):
            B, Ainv = QB[1 if label.endswith("i") else 2], QB[0]
        else:
            B, Ainv = QB[0], QB[1 if label.endswith("i") else 2]
        exact_T = tr([qmul(qmul(B, b), Ainv) for b in QB])
        assert exact_T == T
    perturbations = []
    FIELDS = [[[F(((11 * x + 3 * i + 5 * j) % 7) - 3, 3)
                for j in range(4)] for i in range(4)] for x in range(8)]
    for eps in [F(0), F(1, 10000), F(1, 1000), F(1, 500), F(1, 200), F(1, 100)]:
        X = [add(Q, scale(eps, A)) for A in FIELDS]
        S = [mm(tr(A), A) for A in X]
        c = sum(norm2(A) for A in X) / F(32)
        E = F(signed_energy(X))
        deviation = sum(norm2(add(A, scale(c, I), -1)) for A in S)
        Mbar = F(1) + eps * max(sum(abs(a) for row in A for a in row) for A in FIELDS)
        assert ordinary_energy(S) <= 4 * Mbar * Mbar * E
        assert gamma * deviation <= ordinary_energy(S)
        criterion = 8 * E < gamma * c
        entry = {'epsilon': str(eps), 'energy': str(E), 'c': str(c), 'criterion_pass': criterion}
        if criterion:
            ru = sqrt_upper(E / gamma)
            mu_lower = c - 2 * ru * (ru + sqrt_upper(c + ru * ru))
            assert mu_lower > 0
            for A in S:
                # Strict lower rational enclosure can equal the exact minimum at eps=0.
                if eps == 0:
                    assert A == I and mu_lower == 1
                else:
                    ldl_positive(add(A, scale(mu_lower, I), -1))
            entry['certified_sigma_min_squared_lower'] = str(mu_lower)
        perturbations.append(entry)
    H = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
    Xbad = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]]
    assert add(mm(Xbad, H), mm(H, Xbad)) == [[0] * 4 for _ in range(4)]
    Sbad = add(mm(tr(Xbad), Xbad), scale(F(1, 2), I), -1)
    assert norm2(Sbad) > 0 and mm(Sbad, H) == mm(H, Sbad)
    Sab = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]
    for a in [(F(1), F(0), F(0), F(0)), (F(3, 5), F(4, 5), F(0), F(0)),
              (F(5, 13), F(12, 13), F(0), F(0))]:
        for b in [(F(1), F(0), F(0), F(0)), (F(4, 5), F(3, 5), F(0), F(0))]:
            T = tr([qmul(qmul(a, e), b) for e in QB])
            assert mm(Sab, T) == mm(T, Sab)
    volume = []
    for n in [2, 4, 16, 128]:
        E, c = F(4 * (n - 1), n), F(n - 1, n)
        lam = E / (4 * n * c)
        assert lam == F(1, n) and E / c == 4
        volume.append({'vertices': n, 'gamma': '1', 'energy': str(E), 'c': str(c),
                       'signed_rayleigh': str(lam), 'singular_vertices': 1,
                       'correct_criterion_pass': 8 * E < c})
    result = {
        'status': 'EXACT-FINITE-CERTIFICATE',
        'arithmetic': 'Python integers and fractions.Fraction; no floating acceptance',
        'quaternion_basis_orthogonality': 'PASS: ten symmetric matrices, Gram=4I',
        'one_vertex_loop_spectrum': loop_values,
        'actual_slab': {'periods': [2, 2, 2], 'vertices': 8, 'positive_edges': 24,
                        'magnetic_wrap_edges': sum(tau == -1 for _, _, _, tau, _, _ in EDGES),
                        'scalar_eigenvalues': sorted(scalar_eigenvalues),
                        'ordinary_symmetric_gap_lower': str(gamma),
                        'traceless_shifted_LDL_pivots': pivots,
                        'signed_full_rank_null_matrix': Q, 'signed_energy': '0',
                        'SF1_transport_reconstruction': 'PASS'},
        'rational_perturbations': perturbations,
        'rank_two_countercontrol': 'PASS: signed zero energy but non-scalar ordinary symmetric kernel',
        'embedded_U1_countercontrol': 'PASS: two-plane symmetric invariant',
        'volume_countercontrol': volume,
        'scope': 'Deterministic finite geometry/rank checks. No actual boundary probabilities, Wilson sampling, continuum claim, or Lean replay.'}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
