"""Exact algebra and cell geometry for seed21-sources.md. No files are written."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt


def coeff(n, j):
    # [beta^(n+2j)] of k_n=2 I_{n+1}(beta)/beta.
    return Q(1, 2 ** (n + 2 * j) * factorial(j) * factorial(n + 1 + j))


def harmonic_checks():
    # Coefficients in ascending order.  U_{-1}=0.
    um, u = [], [1]
    count = 0
    for n in range(33):
        up = [0] + [2 * c for c in u]
        for j, c in enumerate(um):
            up[j] -= c
        tangent = [0] * (n + 2)
        for j, c in enumerate(u[1:], 1):
            tangent[j - 1] += j * c
            tangent[j + 1] -= j * c
        # 2(1-t²)U'_n = -n U_{n+1} + (n+2)U_{n-1}.
        assert [2 * z for z in tangent] == [
            -n * hi + (n + 2) * lo for hi, lo in zip(up, um + [0, 0])
        ]
        for j in range(23):
            # beta k'_m = ell_m k_m, for the interior DtN eigenvalue ell_m.
            power = n + 1 + 2 * j
            assert coeff(n, j) == (power + 3 + n) * coeff(n + 1, j)
            count += 1
            if n:
                assert coeff(n, j) == (power + 1 - n) * coeff(n - 1, j + 1)
                assert ((n - 1) + 1 - n) * coeff(n - 1, 0) == 0
                count += 1
        um, u = u, up
    # Omitting the divergence term produces a wrong constant-to-linear map.
    bad = coeff(1, 0) / coeff(0, 0)
    assert bad == Q(1, 4) != 1
    a = -Q(3, 2)
    assert 2 * a + 3 == 0 and a * (a - 1) + 3 * a == -Q(3, 4)
    print(f'harmonics 0..32, {count} coefficient identities, wrong multiplier {bad}')


def shift(x, j, amount=1):
    y = list(x)
    y[j] += amount
    return tuple(y)


def face(x, i, j):
    return (x, min(i, j), max(i, j))


def edges(square):
    x, i, j = square
    return {(x, i), (x, j), (shift(x, j), i), (shift(x, i), j)}


def spatial_faces(edge):
    x, i = edge
    return {face(shift(x, j, a), i, j)
            for j in range(3) if i != j for a in (-1, 0)}


def electric(edge, dt=0):
    x, i = edge
    return face(shift(x, 3, dt), i, 3)


def other_five(square, dt):
    x, i, j = square
    assert dt in (-1, 1)
    return {face(shift(x, 3, dt), i, j)} | {
        electric(e, min(dt, 0)) for e in edges(square)
    }


def geometry_checks():
    o = (0,) * 4
    first, second = face(o, 0, 2), face(o, 1, 2)
    support = edges(first) | edges(second)
    assert len(support) == 7
    deleted = {electric(e) for e in support}
    bypasses = []
    for e in sorted(support):
        choices = [q for q in spatial_faces(e) if edges(q) & support == {e}]
        assert choices
        bypasses.append(len(choices))
        for q in choices:
            rest = ({q} | other_five(q, 1)) - {electric(e)}
            assert len(rest) == 5 and not rest & deleted
    e = (shift(o, 0), 2)
    outside = spatial_faces(e) - {first}
    assert len(outside) == 3
    assert all(edges(q) & support == {e} for q in outside)
    assert len(set.union(*(edges(q) - {e} for q in outside))) == 9
    front = {first} | {electric(f) for f in edges(first) - {e}}
    for q in outside:
        back = other_five(q, -1)
        assert [len(side) for side in (outside, back, front)] == [3, 5, 4]
        assert len(outside | back | front | {electric(e)}) == 13
    print('bypasses by edge', bypasses, 'lower-bound face groups 3 + 5 + 4, removed 1')


def tree_checks():
    count = 0
    for length in range(1, 6):
        vertices = set(product(range(length + 1), repeat=4))
        links = {(x, j) for x in vertices for j in range(4) if x[j] < length}
        tree = set()
        for x in vertices - {(0,) * 4}:
            j = max(i for i in range(4) if x[i])
            tree.add((shift(x, j, -1), j))
        assert len(tree) == len(vertices) - 1 and tree <= links
        selected = set()
        for x, j in links - tree:
            k = max(i for i in range(j + 1, 4) if x[i])
            low = shift(x, k, -1)
            q = face(low, j, k)
            assert (low, k) in tree and (shift(low, j), k) in tree
            assert q not in selected and edges(q) <= links
            assert sum(low) < sum(x)
            selected.add(q)
        assert len(selected) == len(links) - len(vertices) + 1
        count += len(selected)
    print(f'free boxes of side 1..5, {count} distinct triangular elimination steps')


def sqrt_bounds(n):
    scale = 10 ** 16
    k = isqrt(n * scale * scale)
    low, high = Q(k, scale), Q(k + 1, scale)
    assert low * low < n < high * high
    return low, high


def constants():
    # cos(pi/5)=(1+sqrt(5))/4, cos(pi/4)=sqrt(2)/2.
    def rate(a, b):
        return 5 * (1 - (1 + a) / 4) + 4 * (1 - b / 2)
    a, A = sqrt_bounds(5)
    b, B = sqrt_bounds(2)
    lo, hi = rate(A, B), rate(a, b)
    assert Q(2126, 1000) < lo < hi < Q(2127, 1000)
    critical = (1 + 4 / (4 + hi), 1 + 4 / (4 + lo))
    assert Q(1652, 1000) < critical[0] < critical[1] < Q(1654, 1000)
    assert 3 * (Q(3, 4) - Q(1, 12)) == 2
    p = Q(6, 5)
    slope = 5 * (p - 1) / p
    sqrt_r0, sigma = Q(9, 10), Q(19, 20)
    assert 0 < slope < sqrt_r0 < 1 and slope / sqrt_r0 < sigma < 1
    assert sigma - slope / sqrt_r0 == Q(13, 540)
    print('squared L2 exponent bounds', lo, hi)
    print('Lp obstruction threshold bounds', *critical)
    print('p=6/5, Poisson decay margin', sigma - slope / sqrt_r0)


if __name__ == '__main__':
    harmonic_checks()
    geometry_checks()
    tree_checks()
    constants()
