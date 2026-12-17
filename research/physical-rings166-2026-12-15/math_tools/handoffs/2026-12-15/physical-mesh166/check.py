"""Exact, finite checks for physical-mesh166. No production lattice is sampled."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt
from pathlib import Path
import re
import sys


def local_references():
    path = Path(__file__).resolve().with_name("README.md")
    source = path.read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{ME(\d+)\}", source)
    assert tags == [str(i) for i in range(1, 42)], tags
    links = re.findall(r"\]\(([^\)]+)\)", source)
    assert links and all((path.parent / x.split("#")[0]).is_file() for x in links)
    print(f"Local sources {len(links)}, consecutive equation tags {len(tags)}")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def neg(x):
    return tuple(-v for v in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum(
        (-1)**j * x * determinant([r[:j] + r[j+1:] for r in rows[1:]])
        for j, x in enumerate(rows[0])
    )


def chambers():
    grid = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]
    v = (1, 0, 1, 0)
    assert abs(determinant(grid)) == 4
    assert all(dot(a, b) == 2 * (a == b) for a in grid for b in grid)
    assert all(dot(a, v) == 1 for a in grid)
    trans = [add(g, neg(grid[0])) for g in grid[1:]]
    assert all(dot(g, v) == 0 for g in trans)
    assert abs(determinant(trans + [grid[0]])) == 4
    assert abs(determinant(trans + [v])) == 8
    h = 2**16
    signs = list(product((-1, 1), repeat=4))
    min_sep = h
    for shift in product((-1, 0, 1), repeat=4):
        c = tuple((h // 64) * 2**j + t * (h // 4096) for j, t in enumerate(shift))
        slots = []
        for eps in signs:
            r = tuple(e*t for e, t in zip(eps, c))
            x = tuple(sum(r[j]*grid[j][i] for j in range(4)) // 2 for i in range(4))
            assert tuple(dot(x, g) for g in grid) == r
            slots.append(dot(x, v) % h)
        slots.sort()
        sep = min(b-a for a, b in zip(slots, slots[1:] + [slots[0]+h]))
        assert sep >= h // 128
        if shift == (0, 0, 0, 0):
            assert sep == h // 64
        min_sep = min(min_sep, sep)
    assert 512 * 6 < 2**14 and 4 * 2**14 < 2**20
    print(f"Mirror geometry 81 x 16, minimum projected gap {F(min_sep, h)}")


def moving_cuts():
    # Edge cases on both seams, on either side of the margin and far inside.
    h, small = 2**96, 2**40
    guard = 2**23*small
    steps = (0, 2, guard-2, h-2, h+2, h+guard, 2*h-guard+2, h//3-1, h//2)
    grid = h//2**16
    signs = list(product((-1, 1), repeat=4))
    projections = set()
    slots = 0
    for anchor in product(steps, repeat=4):
        shifts = [(4*guard if min(x % h, h-x % h) < guard else 0) for x in anchor]
        center = [h//64 * 2**j - t for j, t in enumerate(shifts)]
        assert max(shifts) <= h//4096
        inside = [min((x-s) % (2*h), (s-x) % (2*h)) for x, s in zip(anchor, shifts)]
        assert all(guard <= x <= h-guard for x in inside)
        new = sorted((dot(e, inside)//2) % h for e in signs)
        old = sorted((dot(e, center)//2) % h for e in signs)
        projections.add(len(set(new)))
        for lo, hi in zip(old, old[1:]+[old[0]+h]):
            assert hi-lo >= h//128
            # No cut through a tagged slot, even when several new slots coincide.
            points = [lo]+sorted(x for x in new+[y+h for y in new] if lo<x<hi)+[hi]
            m, a, b = max((b-a, a, b) for a, b in zip(points, points[1:]))
            assert m*17 >= h//128
            start = (a//grid+3)*grid
            stop = start+2*grid
            assert start-a >= 2*grid and b-stop >= 2*grid
            slots += 1
    assert 2 in projections and 16 in projections
    print(f"Moving cuts {slots}, distinct new slots {min(projections)} to {max(projections)}")


def letters():
    # Every directed edge is classified by the two roots, then read unoriented.
    def root(x):
        return tuple((a+1)//3 for a in x)

    def image(x, perm, signs):
        return tuple(signs[j]*x[perm[j]] for j in range(4))

    zero = (0, 0, 0, 0)
    axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    groups = [[] for _ in range(5)]
    for x in product((-1, 0, 1), repeat=4):
        assert root(x) == zero
        for j, e in enumerate(axes):
            y = add(x, e)
            groups[j+1 if root(y) != zero else 0].append((x, y))
    assert [len(g) for g in groups] == [216, 27, 27, 27, 27]
    count = 0
    for perm in permutations(range(4)):
        for signs in product((-1, 1), repeat=4):
            for index, group in enumerate(groups):
                pairs = {
                    tuple(sorted((root(image(x, perm, signs)), root(image(y, perm, signs)))))
                    for x, y in group
                }
                assert len(pairs) == 1
                a, b = pairs.pop()
                assert (a == b) == (index == 0)
            count += 1
    assert count == 384
    print(f"Centered letters {count} signed permutations, {count * 324} bonds")


# Rational 2 x 2 transfer matrices in row-major order.
def mul(a, b):
    x, y, z, w = a
    p, q, r, s = b
    return x*p+y*r, x*q+y*s, z*p+w*r, z*q+w*s


def power(a, n):
    ret = (1, 0, 0, 1)
    while n:
        if n & 1:
            ret = mul(ret, a)
        a = mul(a, a)
        n //= 2
    return ret


def tr(a):
    return a[0]+a[3]


def norm2(a):
    return sum(x*x for x in a)


def transfers():
    cases = 0
    nonadditive = 0
    for d, e in product(range(3, 9), range(1, 3)):
        t = (d, e, e, d)
        assert d > e
        for a in ((1, e, 0, d-1), (d-1, 0, e, 1), (1, 0, 0, 1)):
            c = add(t, neg(a))
            assert min(c) >= 0
            for width in range(3, 9):
                for f in (a, c):
                    fvals = [norm2(mul(mul(power(t, u), f), power(t, width-u)))
                             for u in range(width+1)]
                    assert all(x*z >= y*y for x, y, z in zip(fvals, fvals[1:], fvals[2:]))
                    gap = power(t, width)
                    assert gap[0] == gap[3] and gap[0] >= gap[1]
                    # A cycle of 16 tagged insertions with one shifted closure.
                    for twist in ((1, 0, 0, 1), (0, 1, 1, 0)):
                        weight = tr(mul(power(mul(f, gap), 16), twist))
                        assert weight <= (sum(f)*gap[0])**16
                # Test the root of the two-copy integral without taking square roots.
                p = power(t, width)
                s, b, root = (norm2(mul(mul(p, m), p)) for m in (a, c, t))
                assert root >= s + b
                assert (root-s-b)**2 <= 4*s*b
                nonadditive += int((root-s-b)**2 < 4*s*b)
                # Integral bound from the two diagonal endpoint factors.
                upper = power(t, 2*width)[0]*sum(t)
                assert upper**2 >= s+b and (upper**2-s-b)**2 >= 4*s*b
                cases += 1
    assert nonadditive > 0
    print(f"Transfer tests {cases}, nonadditive norms {nonadditive}")


def particles(length, case):
    # Two particles, two letters. All proposal and conditional paths are summed.
    np = 2
    leaves = list(product(range(2), repeat=length))
    lam = {}
    for t in range(1, length+1):
        for prefix in product(range(2), repeat=t):
            label = sum((1 << i)*b for i, b in enumerate(prefix)) + (1 << t)
            lam[prefix] = F(1 + (17*label + 5*case) % 13, 1 + (7*label + case) % 11)
    j = {p: sum(v for q, v in lam.items() if q[:len(p)] == p)
         for p in [()] + list(lam)}
    target = {x: F(1 + sum((i+1)*(case+2)*a for i, a in enumerate(x)), 1 + case)
              for x in leaves}
    assert any(lam[p] != lam[p+(0,)]+lam[p+(1,)]
               for p in lam if len(p) < length)
    expected = F()
    wrong = F()
    cond = {}
    pop = {}
    actual_sum = F()
    count = 0
    def walk(states, history, prob, norm):
        nonlocal expected, wrong, actual_sum, count
        t = len(history)
        if t == length:
            for dest in range(np):
                prefix, stored = states[dest]
                lineage = [dest]
                ext = F(1, np**(length+1))
                for parents, probabilities in reversed(history):
                    ext *= probabilities[1 - lineage[-1]]
                    lineage.append(parents[lineage[-1]])
                lineage.reverse()
                key = prefix, tuple(lineage)
                cond[key] = cond.get(key, F()) + ext
                pop[key] = pop.get(key, F()) + ext*norm
                actual = prob / np
                assert actual * norm/stored == ext
                expected += actual * norm/stored * target[prefix]
                wrong += actual * norm/lam[prefix] * target[prefix]
                actual_sum += actual
                count += 1
            return
        choices = []
        for i, (prefix, old_w) in enumerate(states):
            for bit in (0, 1):
                child = prefix + (bit,)
                w = lam[child] * (F(1, 4), F(1, 2), F(5, 4), F(2))[(case+i+t+bit) % 4]
                choices.append((i, (child, w), w/old_w))
        total = sum(x[2] for x in choices)
        for first, second in product(choices, repeat=np):
            ps = first[2]/total, second[2]/total
            walk((first[1], second[1]),
                 history + [((first[0], second[0]), ps)],
                 prob * ps[0]*ps[1], norm*total/np)
    walk((((), F(1)), ((), F(1))), [], F(1), F(1))
    assert expected == sum(target.values()) and actual_sum == 1
    assert len(cond) == 2**(2*length+1)
    for (path, lineage), mass in cond.items():
        assert mass == F(1, np**(length+1))
        bound = 2*j[()]
        for t in range(1, length+1):
            s = path[:t]
            bound *= 1+8*j[s]/(np*lam[s])
        assert pop[path, lineage] <= mass*bound
    return count, wrong != expected


def criterion_ratio(x, q, A):
    """Ratio of the two rational sides of ME32, with supplied valid bounds."""
    if not (x > 1 and 0 < q <= 1 and A >= 0):
        raise ValueError("ME32 needs x>1, 0<q<=1 and A>=0")
    return 324*343*2**66*A/(4*109*125*(x-F(1, x))*q**3)


def log_bound(g, bits, up):
    """A directed rational bound on -log(g) using 2 atanh and binary scaling."""
    if not 0 < g <= 1:
        raise ValueError("g must belong to (0, 1]")
    shifts = max(0, g.denominator.bit_length()-g.numerator.bit_length())
    y = g*(1 << shifts)
    if y > 1:
        y /= 2
        shifts -= 1
    assert F(1, 2) <= y <= 1 and shifts >= 0
    scale = 1 << bits

    def series(u):
        if not u:
            return F(0)
        assert 0 < u <= F(1, 3)
        u = F(-(-u*scale//1) if up else u*scale//1, scale)
        summand = u
        total = F()
        for n in range((bits+1)//2):
            total += summand/(2*n+1)
            summand *= u*u
        remainder = summand/((2*n+3)*(1-u*u)) if up else F()
        return 2*(total + remainder)
    if y == F(1, 2):
        shifts += 1
        y = F(1)
    return shifts*series(F(1, 3)) + series((1-y)/(1+y))


def heat_certificate(x, g2, gx, bits=128):
    if not (bits >= 16 and x > 1 and 0 < g2 <= 1 and 0 < gx <= 1):
        raise ValueError("Need bits>=16, x>1 and 0<g2,gx<=1")
    # Keep relative resolution also for an exceptionally small lower bound.
    shift = bits+max(0, g2.denominator.bit_length()-g2.numerator.bit_length())//2
    scale = 1 << shift
    q = F(isqrt((scale*scale*g2.numerator)//g2.denominator), scale)
    assert 0 < q and q*q <= g2 < (q+F(1, scale))**2
    A = min(log_bound(gx, bits, True), (1-gx)/gx)
    A = F(-(-A*(1 << bits)//1), 1 << bits)
    return q, A, criterion_ratio(x, q, A)


def log_certificate(x, z21, z23, zx1, zx3, error, bits=128):
    """ME41. Inputs are ordered by spatial size first, then by time."""
    if not (x > 1 and error >= 0 and bits >= 16):
        raise ValueError("Need x>1, error>=0, bits>=16")

    def bounds(z1, z3):
        middle = 3*z1-z3
        if middle+4*error < 0:
            raise ValueError("Supplied log intervals force a negative thermal cost")
        return max(F(), middle-4*error), middle+4*error

    l2, h2 = bounds(z21, z23)
    lx, hx = bounds(zx1, zx3)
    if x == 2:
        if abs(z21-zx1) > 2*error or abs(z23-zx3) > 2*error:
            raise ValueError("The two log values for the same box are incompatible")
        l2 = lx = max(l2, lx)
        h2 = hx = min(h2, hx)
    upper = criterion_ratio(x, F(1), hx)
    lower = lx*2**67/(x-F(1, x))
    if not upper or (upper <= 1 and log_bound(upper, bits, False) > 3*h2/2):
        status = "Conditional test passed"
    elif lower > 1 or (lower > 0 and log_bound(lower, bits, True) < 3*l2/2):
        status = "ME32 and FL35 excluded by the supplied intervals"
    else:
        status = "These bounds are insufficient"
    return (l2, h2), (lx, hx), status


def wilson():
    def ratio(beta):
        def g(x):
            volume = 4*x*8*8
            tau = 6*beta*volume
            assert 0 < tau < 1
            return (1+(tau/(1-tau))**4)**-3
        q = g(2)
        x = 3
        assert 0 < q*q <= g(2) <= 1
        A = (1-g(x))/g(x)
        return criterion_ratio(x, q, A)
    assert 2*(F(1, 6)+F(1, 3*6**3)) == F(109, 324)
    result = ratio(F(1, 2**29))
    assert F(9186, 10000) < result < F(9187, 10000)
    assert ratio(F(1, 2**28)) > 1
    for j in range(1, 9):
        lo, hi = (log_bound(F(5, 7)**j, 64, up) for up in (False, True))
        assert F(109, 324)*j < lo < hi < F(337, 1000)*j
    z = F(-10**30)
    for i in (1, 2, 3):
        f = F(1, 10**22)
        _, _, status = log_certificate(F(3), z, 3*z, z, 3*z-(i-1)*10**3*f,
                                       (f, 1000*f, f)[i-1])
        assert status.startswith(("Conditional", "These", "ME32")[i-1])
    assert log_certificate(F(3), z, 3*z-1000, z, 3*z-F(1, 10**35), F())[2].startswith("ME32")
    assert heat_certificate(F(3), F(1), 1-F(1, 2**70))[2] < 1
    assert heat_certificate(F(3), F(1), 1-F(1, 2**60))[2] > 1
    assert heat_certificate(F(3), F(1, 2**513), F(1))[2] == 0
    print("Wilson 4/12 x (8 or 12) x 8 x 8, ratio in (9186, 9187)/10000")


def spatial_graph(lengths):
    """Count 4-cycles, check the common center sign and independent face cover."""
    def move(x, axis, step):
        y = list(x)
        y[axis] = (y[axis]+step) % lengths[axis]
        return tuple(y)

    def parity(x, axis):
        return sum(x[:axis]) % 2

    vertices = list(product(*(range(size) for size in lengths)))
    neighbors = {x: {move(x, i, d) for i in range(3) for d in (-1, 1)}
                 for x in vertices}
    common = 0
    for x in vertices:
        for y in neighbors[x]:
            assert (sum(x)-sum(y)) % 2 == 1
            for z in neighbors[y]-{x}:
                common += len((neighbors[z] & neighbors[x])-{y})
    assert common == 8*3*len(vertices)
    faces = []
    incident = {}
    for x in vertices:
        for i in range(3):
            for j in range(i):
                assert (parity(x, i)+parity(move(x, i, 1), j)
                        + parity(move(x, j, 1), i)+parity(x, j)) % 2 == 1
                face = frozenset(((x, i), (move(x, i, 1), j), (move(x, j, 1), i), (x, j)))
                assert len(face) == 4
                for edge in face:
                    incident.setdefault(edge, set()).add(face)
                faces.append(face)
    assert len(faces) == len(set(faces)) == len(incident) == common//8
    for face in faces:
        neighbors = set.union(*(incident[edge] for edge in face)) - {face}
        assert len(neighbors) == 12 and all(len(f & face) == 1 for f in neighbors)
        assert all(len(incident[edge]) == 4 for edge in face)
    # For fixed i,j and two transverse coordinates, only a cyclic chain remains.
    # Sum over all choices using their exact probabilities.
    cover = {}
    for i, size in enumerate(lengths):
        counts = [F() for _ in range(size)]
        options = (7,) if size == 8 else (10, 11)
        for lo, n in product(range(size), options):
            layer = [(lo+t) % size for t in range(n)]
            unseen = set(layer)
            for a in reversed(layer):
                assert (a+1) % size not in unseen
                unseen.remove(a)
                counts[a] += F(1, 3*size*len(options))
        cover[i] = counts
    assert all(cover[i][x[i]]+cover[j][x[j]] == F(7, 12)
               for x in vertices for i in range(3) for j in range(i))
    return common//8


def wilson_bounds(beta):
    if not 0 < beta <= F(1, 3):
        raise ValueError("ME34 needs 0<beta<=1/3")
    b = beta/(1-beta)
    r = beta/4+beta**3/(6*(1-beta))
    assert beta**2/(2*(1-beta)) <= beta/4
    a = b*r**3
    def g(x):
        edges = 3*4*x*8**2
        u = F(24, 7*512)*edges*beta**2
        if u >= 1 or edges*a >= 7:
            raise ValueError("This beta exceeds the range of ME35 or ME36")
        m4 = (1-u)**-512
        y = (edges*a**4+(edges*a)**6/(720*(1-edges*a/7)))*m4
        return (1+y/(1+edges*beta**2/8)**4)**-3
    q, t = g(2), g(3)
    assert 0 < q*q <= q < 1 and 0 < t < 1
    return q, t


def magnetic_bound():
    def test(denom):
        q, t = wilson_bounds(F(1, denom))
        return criterion_ratio(F(3), q, (1-t)/t)
    ratio = test(24)
    assert F(6056, 10000) < ratio < F(6057, 10000)
    assert test(23) > 1
    squares = [spatial_graph((x, 8, 8)) for x in (8, 12)]
    # Noncommuting positive test matrices for the two trace inequalities.
    checks = 0
    for m, n, b, c in product(range(2, 7), range(2, 7), range(1, 5), range(1, 5)):
        M = (m, 0, 0, n)
        R = (b+1, b, b, b+c)
        assert tr(power(mul(M, R), 4)) <= tr(power(mul(power(M, 2), power(R, 2)), 2))
        assert tr(power(mul(power(M, 2), power(R, 2)), 2)) <= tr(mul(power(M, 4), power(R, 4)))
        checks += 1
    print(f"Wilson beta 1/24, ratio in (6056, 6057)/10000, "
          f"spatial squares {squares}, matrix checks {checks}")


def spectral_exclusion(beta):
    """Return lower bounds on lambda_2/lambda_1 and L3, and the ME40 ratio."""
    if not beta > 0:
        raise ValueError("Wilson beta must be positive")
    t = 3*beta/2+8*beta**2
    if t >= 512:
        return F(), F(), F()
    u = (beta/4)**4 * (1-t/512)**512
    u = F((u*2**40)//1, 2**40)
    floor = 2*u**4/(1+u**4)
    return u, floor, floor*2**67/F(8, 3)


def spectral_test():
    assert F(4*109*125, 324*343*2**66) < F(1, 2**67)
    # The log of the analytic bound is concave. Only the endpoints are needed.
    for beta, numerator in [(F(3, 10), 10782981), (F(5, 8), 11094858)]:
        u, floor, ratio = spectral_exclusion(beta)
        assert u == F(numerator, 2**40)
        assert ratio > 1 and criterion_ratio(F(3), F(1), floor) > 1
    u, floor, ratio = spectral_exclusion(F(1, 2))
    assert u > F(1, 2**16) and floor > F(2, 2**64+1)
    assert ratio > 6
    assert spectral_exclusion(F(1, 24))[2] < 1
    print("Wilson beta [3/10, 5/8], ME32 and FL35 excluded at x=3 on these boxes")


def self_test():
    local_references()
    chambers()
    moving_cuts()
    letters()
    transfers()
    tests = [particles(n, i) for n in (2, 3) for i in range(5)]
    wrong = sum(int(b) for _, b in tests)
    assert wrong > 0
    print(f"Particle histories {sum(n for n, _ in tests)}, wrong denominator in {wrong} cases")
    wilson()
    magnetic_bound()
    spectral_test()


if __name__ == "__main__":
    parser = ArgumentParser(description="Exact finite checks and conditional test ME32")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--heat", type=F, nargs=3, metavar=("X", "G2", "GX"),
                      help="Evaluate ME32 from supplied rational lower bounds G2 and GX")
    mode.add_argument("--logs", type=F, nargs=6, metavar=("X", "Z21", "Z23", "ZX1", "ZX3", "ERR"),
                      help="ME41 from four log traces and a common absolute error")
    mode.add_argument("--wilson", type=F, metavar="BETA",
                      help="Evaluate the four finite Wilson boxes in ME34-40")
    parser.add_argument("--bits", type=int, default=128, help="Dyadic resolution for the heat bounds")
    # argparse mistakes -1/2 and -1e-8 for option names. Fraction accepts whitespace.
    args = parser.parse_args([" "+s if re.match(r"^-[.0-9]", s) else s
                              for s in sys.argv[1:]])
    if args.heat is None and args.wilson is None and args.logs is None:
        self_test()
    else:
        try:
            if args.logs is not None:
                (l2, h2), (lx, hx), status = log_certificate(*args.logs, args.bits)
                print(f"L2 in [{l2}, {h2}]\nLx in [{lx}, {hx}]\n{status}")
                print("Assumes the supplied log enclosures. No phase or limit verification.")
                raise SystemExit(0)
            if args.wilson is not None:
                u, floor, excess = spectral_exclusion(args.wilson)
                print("Finite Wilson boxes only. No continuum conclusion.")
                if excess > 1:
                    print(f"lambda2/lambda1 >= {u}\nL3 >= {floor}\nME40 ratio = {excess}")
                    print("ME32 and FL35 excluded on the finite boxes at x=3")
                    raise SystemExit(0)
                try:
                    inputs = (F(3), *wilson_bounds(args.wilson))
                except ValueError as error:
                    print(f"These bounds are insufficient. {error}")
                    raise SystemExit(0) from None
            else:
                inputs = args.heat
            q, A, ratio = heat_certificate(*inputs, args.bits)
        except ValueError as error:
            parser.error(str(error))
        print(f"q = {q}\nA = {A}\nME32 left/right = {ratio}")
        print("Conditional test passed" if ratio <= 1 else "These bounds are insufficient")
        print("This computation does not certify the supplied limits or the phase assumptions.")
