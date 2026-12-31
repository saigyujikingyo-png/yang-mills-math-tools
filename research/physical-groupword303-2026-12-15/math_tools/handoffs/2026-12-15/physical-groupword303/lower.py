"""Exact finite checks. Run from the project root with python3 -IB."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod


def check_geometry():
    count = 0
    for n in range(4, 14):
        for x, y in combinations(range(1, n), 2):
            if min(y - x, n - y + x) < 2:
                continue
            for zero in [True, False]:
                assigned = {(0, 0, 0): 1}
                for b in (x, y):
                    values = []
                    for i in range(3):
                        for d in (-1, 1):
                            a = [b, 0, 0]
                            a[i] = (a[i] + d) % n
                            value = -1 if zero and (i == 2 or i == 1 and d < 0) else 1
                            assert assigned.setdefault(tuple(a), value) == value
                            values.append(value)
                    assert sum(values) == (0 if zero else 6)
                assert (x, 0, 0) not in assigned and (y, 0, 0) not in assigned
                count += 1
    print("N2  simultaneous pin assignments", count)


def check_coefficients():
    # Haar moments on S^3 and angle between two independent S^2 directions.
    r2, r4 = 1-F(1, 4), 1-2*F(1, 4)+F(3, 4*6)
    L, L2 = r2**2*(1-F(1, 3)), r4**2*(1-2*F(1, 3)+F(1, 5))
    assert 1-2*L == F(1, 4)
    assert 1-F(16, 3)*(L-L2) == F(1, 9)
    lo = F(1, 9)
    cases = 0
    for t in range(1, 65):
        x = F(t, 64*48)
        q = 1-12*x
        for j in range(9):
            h = 1-32*x*F(j, 8)
            assert F(1, 3) <= h <= 1
            for m in [1, 2, 3, 11, 200]:
                c = h**m/(h**m-lo**m)
                d = -lo**m/(h**m-lo**m)
                assert c+d == 1 and c*lo**m + d*h**m == 0
                assert abs(c)+abs(d) <= 2
                cases += 1
            c, d = (1-lo)/(h-lo), -(1-h)/(h-lo)
            assert c+d == c*h+d*lo == 1 and abs(c)+abs(d) <= 1+288*x
            g = -F(1, 4)
            assert h/(h-g) > 0 and -g/(h-g) > 0
            assert h/(h-g)*g-g/(h-g)*h == 0
        assert 1/q <= 1+48*x
    for t in range(1, 65):
        x = F(t, 64*240)
        h1 = 1-12*x
        for j in range(17):
            h3 = h1-48*x*F(j, 16)
            den = 4*h3-h1
            assert den >= 2
            c, d = 3/den, 16*(h3-h1)/den
            assert c*h1 + d/4 == c*h3 + d/16 == 1
            assert abs(c)+abs(d) <= 1+498*x
            cases += 1
    print("N2 and E1  exact endpoint / interpolation checks", cases)


def sections(word, threshold):
    """0,1,2 are balanced types, 3 denotes a single, 4 a common column."""
    counts = [0, 0, 0, 0]
    results = []
    start = 0
    for j, a in enumerate(word):
        if a != 4:
            counts[a] += 1
        if sum(counts) - max(counts[:3]) == threshold:
            results.append((start, j+1, counts.index(max(counts[:3]))))
            start = j+1
            counts = [0, 0, 0, 0]
    results.append((start, len(word), counts.index(max(counts[:3]))))
    return results


def check_sections():
    tested = 0
    for word in product(range(5), repeat=6):
        active = [i for i in word if i != 4]
        s = active.count(3)
        dp = [0]*(len(active)+1)
        for i, letter in enumerate(active):
            dp[i+1] = dp[i]
            if i and letter != active[i-1] and max(letter, active[i-1]) < 3:
                dp[i+1] = max(dp[i+1], dp[i-1]+1)
        w = dp[-1]
        balanced = [a for a in active if a < 3]
        runs = sum(i == 0 or a != balanced[i-1] for i, a in enumerate(balanced))
        for threshold in (1, 2, 3):
            blocks = sections(word, threshold)
            R = len(blocks)-1
            u = sum(a != d and a < 3 for l, r, d in blocks for a in word[l:r])
            assert s+u <= threshold*(R+1) and R <= s+w <= s+u+R
            assert runs <= 2*u+R+1
            tested += 1
    print("N3  greedy segments vs disjoint adjacent pairs", tested)


# Coordinate basis u0,u1 with <u0,u1>=1/2 and u2=u1-u0.
U = ((1, 0), (0, 1), (-1, 1))


def inner2(u, v):
    return u[0]*(2*v[0]+v[1])+u[1]*(v[0]+2*v[1])


def apply(j, x, v):
    u = U[j]
    return tuple(x*y + (1-x)*F(inner2(u, v), 2)*z for y, z in zip(v, u))


def check_constructive():
    assert inner2(U[0], apply(2, F(1, 3), U[1])) == 0
    assert inner2(U[0], apply(2, F(1, 9), U[1])) == -F(1, 3)
    # Algebraic sample satisfying the N2 bounds, not an asserted physical pin.
    x, lo, h = F(1, 64), F(1, 9), F(3, 5)
    q = 1-12*x
    tests = [(word, 2) for word in product(range(4), repeat=4)]
    tests += [((0,)*180 + (1, 4, 0, 2, 3)*21 + (2,)*120, 64),
              ((3,)*64 + (4,)*90 + (0,)*100 + (1,)*90, 64)]
    for word, threshold in tests:
        blocks = sections(word, threshold)
        major, minor = [], []
        for l, r, d in blocks:
            locs = [i for i in range(l, r) if word[i] == d]
            if locs:
                major.append((d, locs))
            minor.extend(i for i in range(l, r) if word[i] < 3 and word[i] != d)
        source = U[major[-1][0]] if major else U[0]
        target = U[major[0][0]] if major else U[0]
        settings = [F(1)]*len(word)
        for _, locs in major:
            settings[locs[0]] = F(0)

        def evaluate():
            v = source
            for a, t in zip(reversed(word), reversed(settings)):
                if a < 3:
                    v = apply(a, t, v)
            return abs(F(inner2(target, v), 2))*q**word.count(3)

        lower = q**word.count(3)/2**max(0, len(major)-1)
        assert evaluate() >= lower
        for _, locs in major:
            for i in locs:
                settings[i] = h
            value = evaluate()
            for i in locs:
                settings[i] = lo
            if evaluate() < value:
                for i in locs:
                    settings[i] = h
            lower /= 2
            assert evaluate() >= lower
        for i in minor:
            settings[i] = h
            value = evaluate()
            settings[i] = lo
            if evaluate() < value:
                settings[i] = h
            lower /= 1+288*x
            assert evaluate() >= lower
        assert all(settings[i] in (lo, h) for i, letter in enumerate(word) if letter < 3)
    print("N1  realized choices in short and fragmented words", len(tests))


def check_mod4():
    tested = 0
    for source in U:
        for word in product(range(9), repeat=4):
            v = source
            power = 0
            for letter in word:
                j, m = divmod(letter, 3)
                a = 9**(1+m)
                power += 1+m
                coef = ((a-1)//2)*inner2(U[j], v)
                v = tuple(y+coef*z for y, z in zip(v, U[j]))
            for target in U:
                scalar = inner2(target, v)
                assert (scalar-inner2(target, source)) % 4 == 0 and scalar != 0
                assert F(abs(scalar), 2*9**power) >= F(1, 9**(3**len(word)))
                tested += 1
    print("N4  exact contractions", tested)


def matchings(slots):
    if not slots:
        yield ()
        return
    for i, j in enumerate(slots[1:], 1):
        for tail in matchings(slots[1:i]+slots[i+1:]):
            yield ((slots[0], j),) + tail


def pair_value(dim, a, b):
    return b-a if dim == 2 else int(a == b)


def check_recoupling():
    cases = 0
    for dim in (2, 3):
        for pairs in matchings(tuple(range(6))):
            for i, j in combinations(range(6), 2):
                pair = (i, j)
                if pair in pairs:
                    continue
                free = [p for p in pairs if i not in p and j not in p]
                other = [a for a in range(6) if a not in pair and a not in free[0]]
                sign = None
                # Settle the untouched pair at a nonzero coordinate.
                for a, b in product(range(dim), repeat=2):
                    v = [0]*6
                    v[free[0][1]] = int(dim == 2)
                    v[other[0]], v[other[1]] = a, b
                    total = 0
                    for c, d in product(range(dim), repeat=2):
                        v[i], v[j] = c, d
                        total += pair_value(dim, c, d)*prod(
                            pair_value(dim, v[l], v[r]) for l, r in pairs)
                    expected = pair_value(dim, a, b)
                    if sign is None and expected:
                        sign = total*expected
                    if expected:
                        assert abs(sign) == 1 and total == sign*expected
                    else:
                        assert total == 0
                assert dim == 2 or sign == 1
                cases += 1
    print("E1–3  two- and three-dimensional matchings", cases)


def check_casimir():
    # Evaluate C=-sum_b L_b^2 on the full Cartesian basis, including all j.
    def rotate(v, b):
        out = {}
        for word, coefficient in v.items():
            for i, a in enumerate(word):
                if a == b:
                    continue
                target = word[:i]+(3-a-b,)+word[i+1:]
                sign = 1 if (a-b) % 3 == 1 else -1
                out[target] = out.get(target, 0) + sign*coefficient
        return out

    def casimir(v):
        out = {}
        for b in range(3):
            for word, coefficient in rotate(rotate(v, b), b).items():
                out[word] = out.get(word, 0)-coefficient
        return out

    def add(v, w, weight):
        out = v.copy()
        for key, value in w.items():
            out[key] = out.get(key, 0) + weight*value
        return {key: x for key, x in out.items() if x}

    cols = 0
    for r in range(1, 5):
        eigenvalues = [j*(j+1) for j in range(r+1)]
        for basis in product(range(3), repeat=r):
            d = {}
            for c in eigenvalues:
                weight = F(1, 1+4*c)
                v = {basis: 1}
                for other in eigenvalues:
                    if c != other:
                        v = add(casimir(v), v, -other)
                        weight /= c-other
                d = add(d, v, weight)
            assert add(d, casimir(d), 4) == {basis: 1}
            for value in add(d, {basis: 1}, -1).values():
                assert value.denominator % 2 == 1 and value.numerator % 4 == 0
            cols += 1
    print("E3  Cartesian inverse and odd-denominator reduction, columns", cols)


def check_cycles():
    cases = 0
    for r in range(4, 15, 2):
        edges = [(i, (i+1) % r) for i in range(r)]
        for mask in range(1, (1 << r)-1):
            assert any((mask >> i ^ mask >> j) & 1 for i, j in edges)
            cases += 1
        # Single letter per pair, with odd-index pairs in the second segment.
        words = []
        for i in range(r):
            ids = [1+j for j, edge in enumerate(edges) if i in edge]
            words.append(sorted(ids, key=lambda x: (x-1) % 2))
        stack = []
        for step, i in enumerate([0]+list(range(r-1, 0, -1))):
            word = words[i] if step % 2 == 0 else [-a for a in reversed(words[i])]
            for term in word:
                if stack and stack[-1] == -term:
                    stack.pop()
                else:
                    stack.append(term)
        assert stack == []
    print("E4  even-cycle proper subsets", cases)


def check_five():
    # Signed permutation rotations, encoded by images of the three basis vectors.
    def eps(a, b, c):
        if len({a, b, c}) < 3:
            return 0
        return 1 if (b-a) % 3 == 1 else -1

    def sign(i):
        return 1 if i > 0 else -1

    rotations = [tuple(x*y for x, y in zip(perm, signs))
                 for perm in permutations((1, 2, 3)) for signs in product((-1, 1), repeat=3)
                 if eps(*perm)*prod(signs) > 0]
    assert len(rotations) == 24

    def b2(r):
        return tuple(sum(eps(abs(x), j+1, k)*sign(x) for j, x in enumerate(r))
                     for k in (1, 2, 3))

    def compose(r, t):
        return tuple(sign(i)*r[abs(i)-1] for i in t)

    source = {(i, j, k, k, l): eps(i, j, l)
              for i, j, l in permutations(range(3)) for k in range(3)}
    target = {(k, k, i, j, l): eps(i, j, l)
              for i, j, l in permutations(range(3)) for k in range(3)}
    tested = 0
    for u, g, v in product(rotations, repeat=3):
        matrices = (compose(u, g), g, compose(g, v), g, g)
        total = 0
        for idx, val in source.items():
            out = tuple(r[i] for r, i in zip(matrices, idx))
            dest = tuple(abs(a)-1 for a in out)
            total += val*target.get(dest, 0)*prod(sign(a) for a in out)
        l, r = b2(u), b2(v)
        assert total == -sum(l[abs(a)-1]*sign(a)*r[i] for i, a in enumerate(g))
        tested += 1
    assert b2((2, -1, 3)) == (0, 0, -2)
    print("H3  signed rotations in all five Cartesian slots", tested)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_geometry()
    check_coefficients()
    check_sections()
    check_constructive()
    check_mod4()
    check_recoupling()
    check_casimir()
    check_cycles()
    check_five()
