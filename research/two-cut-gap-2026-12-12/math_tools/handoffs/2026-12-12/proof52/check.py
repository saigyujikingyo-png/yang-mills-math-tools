"""Exact scalar and cubic-geometry checks for the two-sided Wilson window."""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def positive(x, bessel=0):
    """Enclose exp(x) or 2^nu nu! I_nu(x) / x^nu by positive terms."""
    x = Q(x)
    n = 110
    assert x > 0
    total = term = Q(1)
    for j in range(1, n + 2):
        ratio = x * x / (4 * j * (j + bessel)) if bessel else x / j
        if j > n:
            break
        term *= ratio
        total += term
    assert 0 < ratio < 1
    return total, total + term * ratio / (1 - ratio)


def check_tree(L):
    """Verify each chosen plaquette introduces just one new edge."""
    box = range(L)
    edges = set(product(range(3), box, box, box))
    tree = {(0, x, y, z) for x, y, z in product(range(L - 1), box, box)}
    tree.update((1, 0, y, z) for y, z in product(range(L - 1), box))
    tree.update((2, 0, 0, z) for z in range(L - 1))
    assert len(tree) == L**3 - 1
    torons = {(0, L - 1, 0, 0), (1, 0, L - 1, 0), (2, 0, 0, L - 1)}
    known = tree | torons
    faces = set()

    def corners(i, j, x, y, z):
        p = (x, y, z)
        def step(d):
            return tuple((v + (d == a)) % L for a, v in enumerate(p))
        return {(i, *p), (j, *step(i)), (i, *step(j)), (j, *p)}

    def add(i, j, x, y, z):
        key = (i, j, x, y, z)
        face = corners(*key)
        assert len(face - known) == 1 and key not in faces
        known.update(face)
        faces.add(key)

    for y, z in product(range(L - 1), box):
        add(1, 2, 0, y, z)
    for z in range(L - 1):
        add(1, 2, 0, L - 1, z)
    for x, y, z in product(range(L - 1), box, box):
        add(0, 1, x, y, z)
        add(0, 2, x, y, z)
    for y in range(L - 1):
        add(0, 1, L - 1, y, 0)
    for y, z in product(box, range(L - 1)):
        add(0, 2, L - 1, y, z)
    assert known == edges and len(faces) == 2 * L**3 - 2
    assert Q(len(faces), len(edges)) >= Q(21, 32)
    # Each selected square has four marked edges. Any other touching face
    # contributes one staple on exactly one of the four edges.
    incidence = {e: [] for e in edges}
    for x, y, z in product(box, repeat=3):
        for i, j in ((0, 1), (0, 2), (1, 2)):
            face = frozenset(corners(i, j, x, y, z))
            for edge in face:
                incidence[edge].append(face)
    used = set()
    for origin in product(range(1, 4 * (L // 4), 4), repeat=3):
        ring = frozenset(corners(0, 1, *origin))
        neighborhood = {p for e in ring for p in incidence[e]}
        assert len(neighborhood) == 13 and ring in neighborhood
        assert all(len(p & ring) == 1 for p in neighborhood - {ring})
        assert all(len(incidence[e]) == 4 for e in ring)
        block = set().union(*neighborhood)
        assert not (block & used)
        used.update(block)
    if L % 2 == 0:
        marked = set()
        for x, y, z in product(box, repeat=3):
            if (x + y) % 2 == 0:
                face = corners(0, 1, x, y, z)
                assert not (marked & face)
                marked.update(face)
        assert len(marked) == 2 * L**3


def lower_window():
    s, rho = Q(9, 8), Q(1, 10000)
    rows = [
        (Q(2), Q(5, 2), Q(3, 7), Q(1, 20), Q(7, 2), 10),
        (Q(5, 2), Q(4), Q(1, 2), Q(1, 10), Q(5), 10),
        (Q(4), Q(8), Q(5, 8), Q(1, 5), Q(10), 10),
        (Q(8), Q(64), Q(4, 5), Q(1, 4), Q(73), 8),
    ]
    for left, right, d, u, cap, t in rows:
        assert left * positive(left, 2)[0] > 4 * d * positive(left, 1)[1]
        assert (s * right)**2 + 4 < cap**2
        gain = (2 * u * d - u**2 / (1 - u) - u**2 / (4 * d**4)) / 6
        if left == 2:
            assert gain > Q(36, 10000)
        loss = 2 * t * rho * cap / 3 + 4 / (positive(t)[0] - 1)
        assert gain - loss > Q(1, 1200)
        print("beta", left, "to", right, "rate >", (10**7 * (gain - loss)) // 1, "/ 10^7")

    # Large beta. Roots disappear by squaring the trial and count inequalities.
    assert (1 - Q(1, 512))**4 * 25**2 > 27 * positive(3)[1]
    assert 2 * rho * (s + Q(1, 64)) + rho**2 / 64 < Q(2, 125)**2
    assert 2 * Q(3, 26)**3 < Q(1, 280)
    assert positive(2)[0] > 7
    assert Q(8, 7) * Q(7, 6)**3 / 8**3 < Q(1, 280)
    assert (25 * positive(26 * Q(2, 125) + Q(1, 20))[1])**32 < 280**21


def second_direction():
    # One-dimensional phase separation, cap mass and conditional variance.
    assert 1 - (1 - Q(1, 8) + Q(1, 16 * factorial(4))) - Q(2, 40) > Q(7, 100)
    assert 3 * 4 * Q(41, 40)**2 < 13
    assert 6**3 > 14**2 and Q(2, 3) * Q(7, 22) * Q(3, 4)**2 > Q(1, 10)
    mass = 14 / (positive(13)[1] * 10 * 40**3)
    assert mass * Q(7, 100)**2 / 2 > Q(1, 10**13)

    # c_m/c_(m+2h-1), the kinetic tilt, and the final Cauchy bound.
    assert positive(Q(4, 3))[1] < 4 < positive(Q(3, 2))[0]
    assert Q(4, 3)**2 - Q(3, 4)**2 > 1
    for h in range(1, 1000):
        beta_min = max(2, h * h)
        assert Q(2 * h - 1, beta_min) <= Q(3, 4)
        assert Q((2 * h - 1) * (h + 1), beta_min) <= Q(9, 4)
    assert Q(9, 4) + 16 / (Q(4, 3) + 1) + Q(3, 2) / 16 < 10
    assert positive(50)[0] > 10**13 * 3**8 * 4**6


def comparisons():
    r = Q(191, 192)
    assert 3 * 34**3 >= 1200 * 92
    assert positive(2)[0] > 1 + 1 / r**3
    assert 3 * 20**3 == 1200 * 20
    assert r**3 * (positive(20)[0] - 1) * 3 > 8 * 10**6
    b = 3 * 12**3
    tail = 1 / positive(Q(b, 1200))[0]
    assert 3 * r**3 * (1 - tail) * positive(Q(36, 10000) * b)[0] > 8 * 10**6
    # Open-arm magnetic mean obstruction, beta in [2,3], and the budgets
    # conditional on a sufficiently small block affinity.
    n = 16
    assert Q(9, 2)**(4*n) * positive(3)[1] < factorial(n + 1)**3
    top = Q(1, 8) + Q(1, 192)
    bottom = 1 - Q(1, 256) - Q(1, 192)
    assert (top / bottom)**2 < Q(1, 50)
    assert Q(1, 64) + Q(1, 256) + Q(1, 50) < Q(3, 8)
    # Strong-coupling, true transfer and rational form.
    assert (12 + 5 + Q(1, 5))**2 < 300
    assert (1 - Q(8, 9)**7) * r**2 > Q(1, 2)
    assert Q(1, 5) < r * Q(5, 16)
    # The old uniform upper tail, propagation and gap arithmetic.
    assert 36 * 33 + 1 < 1200
    assert (1 + Q(193, 32)**2) * (1 + Q(1, 32)**2) < 49
    assert Q(48, 11) * 32 > 136 and positive(5)[0] > 136
    assert Q(6, 136) - (Q(1, 2) - Q(3, 272)) / 9 < -Q(1, 100)
    assert Q(9, 8)**7 > 2 and 192 * (Q(1, 100) - Q(1, 1200)) > 1
    assert Q(3, 8) - Q(1, 64) - Q(1, 64) == Q(11, 32)
    assert 1 + Q(11, 32) > Q(4, 3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for size in range(4, 13):
        check_tree(size)
    lower_window()
    second_direction()
    comparisons()
    print("PASS: cubic incidence, rational scalar bounds, trial and functional tests")
