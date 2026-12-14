"""Finite exact checks for the original-lattice odd-step audit (stdlib only)."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product


def check_walls():
    """A wall pair, an electric face and two magnetic faces, with private levels."""
    bits = (0, 1)
    wall_values = range(4)

    def magnetic(x, a):
        return 1 + int(x == a % 2)

    def electric(a, b):
        return 1 + int(a % 2 == b % 2)

    def local(j, x):
        return 1 + int(j == x)

    def cell(a, level):
        return (a,) if level else (a & ~1, a | 1)

    def face(x, y, a, b):
        return magnetic(x, a) * magnetic(y, b) * electric(a, b)

    target = Counter()
    output = Counter()
    tables = defaultdict(Counter)
    for a, b, x, y, j in product(wall_values, wall_values, bits, bits, bits):
        core = local(j, x) * local(j, y)
        target[x, a, y, b] += 4 * core * face(x, y, a, b)
        # All three individual face infima at level zero equal one.
        for lx, ly, le in product(bits, repeat=3):
            weight = (core * (magnetic(x, a) - 1 if lx else 1)
                      * (magnetic(y, b) - 1 if ly else 1)
                      * (electric(a, b) - 1 if le else 1))
            if not weight:
                continue
            left = cell(a, max(lx, le))
            right = cell(b, max(ly, le))
            # W already fixes the old wall, hence the levels determine the codes.
            label = a, b, j, lx, ly, le
            for aa, bb in product(left, right):
                mass = weight * (4 // (len(left) * len(right)))
                output[x, aa, y, bb] += mass
                tables[label][(x, aa), (y, bb)] += mass
    assert target == output and len(output) == 64
    minors = 0
    for table in tables.values():
        rows, cols = Counter(), Counter()
        total = sum(table.values())
        for (x, y), mass in table.items():
            rows[x] += mass
            cols[y] += mass
        for x, y in product(rows, cols):
            assert table[x, y] * total == rows[x] * cols[y]
            minors += 1

    # Holding W=(0,0), J=0, charge the single combined level-zero infimum.
    joint = {(x, y): min(face(x, y, a, b) for a, b in product(bits, repeat=2))
             for x, y in product(bits, repeat=2)}
    assert joint == {(0, 0): 2, (0, 1): 1, (1, 0): 1, (1, 1): 2}
    bad = {(x, y): local(0, x) * local(0, y) * joint[x, y]
           for x, y in product(bits, repeat=2)}
    det = bad[0, 0] * bad[1, 1] - bad[0, 1] * bad[1, 0]
    assert det == 12
    return len(tables), minors, det


def check_geometry():
    """A 4^3 spatial torus with wall planes at even coordinates."""
    n = 4
    count = Counter()
    for b in (1, 3, 5, None):
        circular = b is None
        q = 2
        tmax = 2 if circular else 2 * q + b
        length = (n, n, n, tmax)

        def shift(z, axis):
            w = list(z)
            w[axis] += 1
            if axis < 3 or circular:
                w[axis] %= length[axis]
            return tuple(w)

        def wall(edge):
            z, axis = edge
            return ((axis < 3 and z[3] in (0, tmax)) or
                    any(z[i] % 2 == 0 for i in range(3) if i != axis))

        def overlaps(edge):
            z, axis = edge
            return axis < 3 and z[3] in (q, q + b) and wall(edge)

        vertices = product(range(n), range(n), range(n),
                           range(tmax if circular else tmax + 1))
        for z in vertices:
            for i, j in combinations(range(4), 2):
                if j == 3 and z[3] == tmax:
                    continue
                f = ((z, i), (shift(z, i), j), (shift(z, j), i), (z, j))
                assert len(set(f)) == 4
                if circular:
                    if j == 3:
                        assert {v[3] for v, k in f if k < 3} == {0, 1}
                        assert {v[3] for v, k in f if k == 3} == {z[3]}
                    count["period2"] += 1
                    continue
                count["open"] += 1
                free = [edge for edge in f if not wall(edge)]
                owners = {tuple(u // 2 for u in v[:3]) for v, _ in free}
                assert len(owners) <= 1
                if any(map(overlaps, f)):
                    if j == 3:
                        assert not free
                        if len([e for e in f if overlaps(e)]) == 2:
                            assert b == 1
                            count["both"] += 1
                    else:
                        assert all(v[3] == z[3] in (q, q + b) for v, _ in free)
                    count["touch"] += 1
    assert count["both"] > 0 and count["period2"] == 2 * n**3 * 6
    return dict(count)


def check_modes():
    """Exponentiated c and trace identities, twist, and 2x2 Gaussian precision."""
    def exp2c(r):
        return (1 + r) / (1 - r)

    count = Counter()
    for a in (Q(3, 2), Q(2), Q(3)):
        for cos in (Q(-1), Q(-3, 5), Q(0), Q(3, 5), Q(1)):
            assert (a + 1/a)**2 - 2 - 2*cos == a**2 * (1 - 2*cos/a**2 + a**-4)
            count["twist"] += 1
        for b in range(1, 9):
            r = a**-b
            diag, off = (1 + r*r)/(1 - r*r), -2*r/(1 - r*r)
            assert diag**2 - off**2 == 1 and 2 * (diag + r*off) == 2
            count["gaussian"] += 1
            for q in (1, 2, 3, 9):
                corr = (a**q - a**-q)/(a**(q+b) - a**(-q-b))
                assert exp2c(corr) * exp2c(a**(-2*q-b)) == exp2c(r)
                count["caps"] += 1
            if b >= 2:
                u, v = b // 2, b - b // 2
                gap = (1-r)**2 - (1-a**(-2*u)) * (1-a**(-2*v))
                assert gap == (a**-u - a**-v)**2 and (gap > 0) == (b % 2 == 1)
                count["midpoint"] += 1
            for depth in (1, 2, 5):
                z = r*r
                rhs = 1/(1 - z**(2**depth))
                for j in range(depth):
                    rhs *= exp2c(z**(2**j))**(2**(depth-1-j))
                assert rhs == (1 - z)**(-2**depth)
                count["dyadic"] += 1
    return dict(count)


def check_kernel():
    """Strictly positive two-state transfer and conditional cap envelope."""
    signs = (-1, 1)
    count = 0
    for rho in (Q(1, 2), Q(2, 3)):
        def kernel(t, x, y):
            return (1 + rho**t * x * y)/2

        for b, q, extra in product((1, 3, 5), (2, 3), (0, 4)):
            length = 3*q + b + extra
            kq, kl = 1 + rho**q, 1 + rho**length
            eb = 0
            r, z = rho**b, rho**(length-b)
            m, n = (r+z)/(1+r*z), 2*r/(1+r*r)
            for x, y in product(signs, repeat=2):
                p = kernel(b, x, y) * kernel(length-b, y, x) / kl
                short = kernel(b, x, y)**2 / (1 + r*r)
                assert p == (1 + m*x*y)/4 and short == (1+n*x*y)/4
                bound = kq**3 / (2*kernel(length-b, y, x))
                eb += p * bound
                total = 0
                for u, v in product(signs, repeat=2):
                    conditional = (kernel(q, u, x) * kernel(q, y, v)
                                   * kernel(length-2*q-b, v, u) / kernel(length-b, y, x))
                    assert 4 * conditional <= bound
                    total += conditional
                    count += 1
                assert total == 1
            assert eb == kq**3 / kl
    rho = Q(1, 2)
    assert (rho + rho**7)/(1+rho**8) == Q(130, 257)
    assert 2*rho/(1+rho**2) == Q(4, 5) and 9**387 > 5**514
    left = (rho + rho**3)/(1 + rho**4)
    right = (rho**2 + rho**3)/(1 + rho**5)
    assert left > right
    return count, left, right


def check_reweighted():
    """Raise both KL bounds to integer powers for a nonuniform positive kernel."""
    states = (0, 1)
    pairs = tuple(product(states, repeat=2))
    v = (Q(3, 5), Q(4, 5))
    rho = Q(1, 2)

    def kernel(t, x, y):
        projection = v[x] * v[y]
        return projection + rho**t * (int(x == y) - projection)

    def trace(t):
        return 1 + rho**t

    count = 0
    for b, length in ((1, 8), (3, 9), (5, 14)):
        p = {(x, y): kernel(b, x, y) * kernel(length-b, y, x) / trace(length)
             for x, y in pairs}
        short = {(x, y): kernel(b, x, y)**2 / trace(2*b) for x, y in pairs}
        assert sum(p.values()) == sum(short.values()) == 1
        for entries in product(range(4), repeat=4):
            total = sum(entries)
            if not total:
                continue
            weights = dict(zip(pairs, entries))
            rows, cols = Counter(), Counter()
            for (x, y), w in weights.items():
                rows[x] += w
                cols[y] += w
            # cost = exp(total * (I' + D(P'||Q))), tilt = exp(total * 2d).
            cost = tilt = Q(1)
            for (x, y), w in weights.items():
                if w:
                    cost *= (Q(w*w, rows[x]*cols[y]) / short[x, y])**w
                    tilt *= (Q(w, total) / p[x, y])**(2*w)
            lower = trace(2*b)**total
            upper = lower * tilt * (trace(length-b) / trace(length))**(2*total)
            assert lower <= cost <= upper
            count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable exact checks.")
    print("wall labels, rank-one cells, combined-infimum determinant:", *check_walls())
    print("plaquettes:", check_geometry())
    print("mode identities:", check_modes())
    print("cap bounds, two midpoint means:", *check_kernel())
    print("reweighted KL bounds:", check_reweighted())
