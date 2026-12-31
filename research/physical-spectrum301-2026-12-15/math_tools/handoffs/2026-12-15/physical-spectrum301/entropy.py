"""SC5-21 finite checks. Run with python3 -IB Sandbox/AuditDecode301/check.py."""

from collections import defaultdict
from decimal import Decimal, localcontext
from itertools import product
from math import exp, fsum, log, sqrt
from random import Random


TOL = 2e-11
RNG = Random(301)
GRID = tuple(product(range(3), repeat=2))


def normalize(weights):
    total = fsum(weights)
    return [p / total for p in weights]


def entropy(weights):
    return -fsum(p * log(p) for p in weights if p)


def marginals(p):
    return [[fsum(w for w, ij in zip(p, GRID) if ij[axis] == k)
             for k in range(3)] for axis in range(2)]


def product_marginals(p):
    a, b = marginals(p)
    return [a[i] * b[j] for i, j in GRID]


def distance(a, b):
    return fsum(abs(x - y) for x, y in zip(a, b))


def chi_mass(p, reference):
    return fsum(x * x / y for x, y in zip(p, reference) if x)


def information(p):
    a, b = marginals(p)
    return entropy(a) + entropy(b) - entropy(p)


def check_signed(p, q, rank, proposal, exhaustive=False):
    """The modulus of q can have higher rank. No rank assumption on it is used."""
    m = list(map(abs, q))
    e = distance(p, q)
    loss = fsum(max(x - y, 0) for x, y in zip(p, m))
    excess = fsum(max(y - x, 0) for x, y in zip(p, m))
    pr, mr = marginals(p), marginals(m)
    ref = product_marginals(p)
    assert chi_mass(m, product_marginals(m)) <= rank + TOL
    c = [[min(x / y, 1) if y else 0 for x, y in zip(a, b)]
         for a, b in zip(pr, mr)]
    q0 = [z * sqrt(c[0][i] * c[1][j]) for z, (i, j) in zip(m, GRID)]
    good = list(map(min, p, q0))
    assert chi_mass(q0, ref) <= rank + TOL
    assert 1 - fsum(good) <= loss + excess + TOL <= e + 2 * TOL
    # Check the two-level entropy bound with an independently chosen proposal.
    u = fsum(map(min, good, proposal))
    v, bad = max(0, fsum(good) - u), max(0, 1 - fsum(good))
    assert 2 * v <= distance(p, proposal) + TOL
    bound = information(proposal) + entropy([u, v, bad]) + entropy([u, 1-u])
    bound += 2 * v * log(sqrt(rank) / v) if v else 0
    bound += bad * log(9 / bad) if bad else 0
    assert information(p) <= bound + TOL
    tests = list(product([0, 1], repeat=9)) if exhaustive else []
    tests.append([RNG.random() for _ in GRID])
    for b in (0.1, 1.0, 5.0):
        tail = [int(x > 0 and x >= rank * exp(b) * y) for x, y in zip(p, ref)]
        tests.append(tail)
        assert fsum(x * f for x, f in zip(p, tail)) <= exp(-b) + 2 * e + TOL
    for test in tests:
        z = fsum(x * f for x, f in zip(p, test))
        d = fsum(y * f for y, f in zip(ref, test))
        w = max(z - loss, 0)
        assert z <= sqrt(rank * d) + e + TOL
        if w:
            assert w * w / (w + excess) <= sqrt(rank * d) + TOL
    return len(tests)


def signed_examples():
    diagonal = [int(i == j) / 3 for i, j in GRID]
    signed = [1, -1, 0, 0, 1, -1, 1, 0, -1]  # row 3 = row 1 + row 2, det |Q| = 2
    count = check_signed(diagonal, diagonal, 3, diagonal, True)
    count += check_signed(diagonal, [z / 6 for z in signed], 2, diagonal, True)
    count += check_signed(diagonal, [0] * 9, 1, diagonal, True)
    count += check_signed(diagonal, [1] + [0] * 8, 1, diagonal, True)
    for n in range(300):
        rank = 1 + n % 2
        # True complex rank <= rank by construction, or a near-positive real table.
        def entry():
            x = RNG.randrange(5)
            return x if n % 3 else complex(x - 2, RNG.randrange(-2, 3))

        a = [[entry() for _ in range(rank)] for _ in range(3)]
        b = [[entry() for _ in range(rank)] for _ in range(3)]
        raw = [sum(x*y for x, y in zip(a[i], b[j])) for i, j in GRID]
        mass = max(1, fsum(map(abs, raw)))
        scale = (0.85 + 0.3 * RNG.random()) / mass
        q = [z * scale for z in raw]
        noise = [RNG.randrange(4) for _ in GRID]
        noise[0] += 1
        proposal = normalize(noise)
        p = normalize([abs(x) + 0.2 * y for x, y in zip(q, proposal)])
        count += check_signed(p, q, rank, proposal, n < 20)
    # Proxy events have both misses and false positives. Both arms are reweighted.
    p = [int(i == j and i != 2) / 2 for i, j in GRID]
    other = [int(i != j) / 6 for i, j in GRID]
    theta = 0.48
    weighted = [theta * 0.96 * a + (1 - theta) * 0.02 * b for a, b in zip(p, other)]
    proxy = normalize(weighted)
    xi = theta * 0.04 + (1 - theta) * 0.02
    assert distance(proxy, p) <= 2 * xi / theta
    count += check_signed(proxy, p, 2, p, True)
    print(f"Signed, complex, singular and proxy cases passed for {count} tests")


def matrix_information(table):
    total = sum(table.values())
    rows, cols = defaultdict(int), defaultdict(int)
    for (i, j), w in table.items():
        rows[i] += w
        cols[j] += w
    return fsum(w / total * log(w * total / (rows[i] * cols[j]))
                for (i, j), w in table.items() if w)


def head_paths():
    # J = [[255,1],[1,255]] / 256. All 13-step weights below are integers
    # in common units of 256**(-13). Arms have lengths 3,2 and gaps 2,6.
    def jump(num_steps, x, y):
        sign = 1 if x == y else -1
        return (256**num_steps + sign * 254**num_steps) // 2

    table, endpoints = defaultdict(int), defaultdict(int)
    for bits in product(range(2), repeat=13):
        weight = 255**sum(a == b for a, b in zip(bits, bits[1:] + bits[:1]))
        left, right = bits[:4], bits[5:8]
        table[left, right] += weight
        endpoints[(left[0], left[-1]), (right[0], right[-1])] += weight
    assert sum(table.values()) == 256**13 + 254**13
    for (left, right), w in table.items():
        internal = sum(x == y for arm in (left, right) for x, y in zip(arm, arm[1:]))
        assert w == (255**internal * jump(2, left[-1], right[0])
                     * jump(6, right[-1], left[0]))
    for ((i, j), (k, l)), w in endpoints.items():
        assert w == jump(3, i, j) * jump(2, j, k) * jump(2, k, l) * jump(6, l, i)
    assert abs(matrix_information(table) - matrix_information(endpoints)) < TOL
    return table


def rare_empty():
    """Toy W = 2J plus N identical scalar blocks b. Exactly one block is unlabelled."""
    table = head_paths()
    with localcontext() as ctx:
        ctx.prec = 135
        n, rho = Decimal(2)**128, Decimal(127) / 128
        deficit = 2 + 2 * rho * (2 * rho - 1)
        b = (1 + (1 - 4 * deficit / n).sqrt()) / 2
        x = 2 + 2 * rho + n * b
        assert abs(x - (4 + 4 * rho**2 + n * b**2)) < Decimal("1e-90")
        # All but one body block survive I(ell), also when ell > T = 128.
        for ell in [7, 13, 32, 64, 128, 192]:
            assert 4 * ell * (2 - b - b*b) < 1
            head = 1 + rho**ell
            missed = (b / 2)**ell
            total = head + n * missed
            empty = total - (n - 1) * missed
            assert abs(empty - head - missed) < Decimal("1e-90")
            assert abs((n - 1) * b**ell - x) <= 8 * (1 + ell)**2
            assert abs(empty - head) <= Decimal(2)**(-Decimal(ell) / 2)
            if ell == 13:
                delta = float(missed / empty)
                assert empty / total < Decimal("1e-33")
                augmented = dict(table)
                augmented[(2,), (2,)] = float(missed) * 256**13
                mi = matrix_information(augmented)
                expected = entropy([delta, 1-delta]) + (1-delta) * matrix_information(table)
                assert abs(mi - expected) <= TOL
                print(f"8192 head paths, {len(table)} arm pairs, empty probability "
                      f"{empty/total:.4E}, conditional L1 error {2*delta:.6g}, MI {mi:.8f}")
    print("Six circle lengths and all finite checks passed")


if __name__ == "__main__":
    signed_examples()
    rare_empty()
