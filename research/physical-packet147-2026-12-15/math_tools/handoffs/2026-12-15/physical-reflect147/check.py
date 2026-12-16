"""Exact finite checks for MR.  python3 -I -B check.py"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod


class Table:
    """Finite joint law stored as unnormalised positive weights."""

    def __init__(self, rows):
        self.weights = Counter()
        for key, weight in rows:
            assert weight > 0
            self.weights[tuple(key)] += weight
        self.mass = sum(self.weights.values())

    @lru_cache(maxsize=None)
    def marginal(self, indices):
        ans = Counter()
        for row, weight in self.weights.items():
            ans[tuple(row[j] for j in indices)] += weight
        return ans

    def value(self, row, indices):
        return self.marginal(indices)[tuple(row[j] for j in indices)]

    def conditional(self, row, a, h=()):
        return Q(self.value(row, a + h), self.value(row, h))

    def ratio(self, row, a, b, h=()):
        """Exponential of i(a:b|h), evaluated at row."""
        return self.conditional(row, a, b + h) / self.conditional(row, a, h)


def check_mirror():
    # A real nearest-neighbour circle, with mirrors at 0 and 6.
    kernel = ((5, 2), (2, 3))

    def weight(x):
        return prod(kernel[x[j - 1]][x[j]] for j in range(len(x)))

    law = Table((x, weight(x)) for x in product(range(2), repeat=12))
    mirror, wall, end = (0, 6), (1,), (4,)
    m, reverse, remote, tiny = (2, 3), (10, 9), (10,), (5,)
    y = wall + m + end + tiny
    checks = 0
    nonzero = Counter()
    for row in law.weights:
        def ratio(a, b, h=()):
            return law.ratio(row, a, b, h)

        def crossed(rest):
            values = tuple(row[j] for j in m + rest)
            return Q(law.marginal(m + rest)[values],
                     law.marginal(reverse + rest)[values])

        def bridge(u, v):
            return kernel[row[1]][u] * kernel[u][v] * kernel[v][row[4]]

        local = Q(bridge(row[2], row[3]),
                  sum(bridge(u, v) for u, v in product(range(2), repeat=2)))
        assert local == law.conditional(row, m, wall + end + mirror + remote)
        raw = ratio(m, end, wall)
        at_f = ratio(m, end, wall + mirror)
        at_b = ratio(m, end, wall + remote)
        at_t = ratio(m, end, wall + tiny)
        assert at_f == crossed(end + wall + mirror) / crossed(wall + mirror)
        assert raw == at_b * ratio(m, remote, wall)
        assert at_b == at_f * ratio(m, mirror, wall + remote)
        assert at_t == at_f * ratio(m, mirror, wall + tiny) / ratio(m, tiny, wall + mirror)
        assert ratio(y, mirror, remote) == (
            ratio(tiny, mirror, remote) * ratio(y, mirror, tiny)
            / ratio(y, remote, tiny)
        )
        assert ratio(y, remote, mirror) == 1
        assert ratio(m, mirror) == (
            ratio((2,), remote) * ratio((2,), mirror, remote)
            * ratio(m, mirror, (2,))
        )
        for j, number in enumerate((at_f, at_b / at_f, raw / at_b, at_t / at_f)):
            nonzero[j] += number != 1
        checks += 1
    assert min(nonzero.values()) > 0 and len(nonzero) == 4
    print(f"MR4–6, MR22  positive ring, all {checks} configurations")


def check_matched_wall():
    # Three wall alphabets on a second circle allow a genuine partial match.
    mat = ((5, 2, 1), (2, 4, 2), (1, 2, 3))
    w, m, e, f = (1,), (2,), (3,), (0, 4)
    complete = m + e + w + f
    reflected = (6,) + e + w + f
    configurations = list(product(range(3), repeat=8))
    for bins in ((0, 0, 0), (0, 0, 1), (0, 1, 2)):
        weights = [(x + (bins[x[1]], bins[x[7]]),
                    prod(mat[x[j - 1]][x[j]] for j in range(8)))
                   for x in configurations]
        law = Table(weights)
        matched = Counter()
        second = 0
        for x, count in weights:
            rho = Q(int(x[8] == x[9]), law.conditional(x, (8,), f))
            matched[tuple(x[j] for j in reflected)] += count * rho
            second += count * rho**2
        assert sum(matched.values()) == law.mass
        assert second == len(set(bins)) * law.mass
        strict = False
        for x, count in weights:
            key = tuple(x[j] for j in complete)
            direct = Q(law.value(x, complete), matched[key])
            conditioned = law.ratio(x, m, e, w + f)
            loss = law.ratio(x, m, w, (8,) + f)
            assert direct == conditioned * loss
            # MR6c uses the wall chain in the opposite order to Bayes.
            w1 = law.conditional(x, w, m + (8,) + f)
            w0 = law.conditional(x, w, (8,) + f)
            assert w1 / w0 == loss
            for other in range(3):
                if bins[other] != bins[x[1]]:
                    continue
                alt = x[:1] + (other,) + x[2:]
                max_ratio = max(
                    Q(mat[l][x[1]] * mat[x[1]][r], mat[l][other] * mat[other][r])
                    for l, r in product(range(3), repeat=2)
                )
                assert w1 <= max_ratio * law.conditional(alt, w, m + (8,) + f)
                assert w0 <= max_ratio * law.conditional(alt, w, (8,) + f)
            strict |= loss != 1
        assert strict == (len(set(bins)) < 3)
    print(f"MR6a,c  {len(configurations)} ternary ring states, "
          "one, two and three matched wall bins")


def check_switched_pair():
    # W, M, one unreported spin, E between the two mirror endpoints.
    kernel = ((7, 3), (3, 4))

    def wt(x):
        return prod(kernel[x[j - 1]][x[j]] for j in range(10))

    ring = Table((x, wt(x)) for x in product(range(2), repeat=10))
    pair_wt, direct_wt = Counter(), Counter()
    ordered = (0, 5, 1, 2, 3, 4, 8, 7, 6)
    for x, weight in ring.weights.items():
        z = tuple(x[j] for j in ordered)
        w = x[1]
        old = x[9]
        pf = ring.conditional(x, (1,), (0, 5))
        post = Q(kernel[x[0]][w] * kernel[w][x[8]],
                 sum(kernel[x[0]][t] * kernel[t][x[8]] for t in range(2)))
        omega = post / pf
        # The wall density against probability Haar is 2 times its mass.
        omega_direct = (Q(kernel[x[0]][w] * kernel[w][x[8]],
                          kernel[x[0]][old] * kernel[old][x[8]]) / (2 * pf))
        pair_wt[z] += weight * omega
        direct_wt[z] += weight * omega_direct
    assert pair_wt == direct_wt
    law = Table(pair_wt.items())
    assert law.mass == ring.mass
    f_w = (0, 1, 2)
    m, mid, e, rm, rmid, re = (3,), (4,), (5,), (6,), (7,), (8,)
    both = f_w + m + e + rm + re
    for row in law.weights:
        assert law.ratio(row, m + mid + e, rm + rmid + re, f_w) == 1
        assert law.value(row, f_w + m + mid + e) == (
            ring.marginal(ordered[:6])[row[:6]]
        )
        assert law.value(row, f_w + m + e) / law.marginal(f_w + rm + e)[
            tuple(row[j] for j in f_w + m + e)
        ] == law.ratio(row, m, e, f_w)

    for count in (1, 2):
        reversed_projection = Counter()
        first_side = Counter()
        # Check the likelihood on each raw path before projection.
        differences = 0
        for row, weight in law.weights.items():
            switched = list(row)
            for j in range(count):
                switched[3 + j], switched[6 + j] = row[6 + j], row[3 + j]
            switched = tuple(switched)
            v, w = 2 + count, 3 + count
            cut_ratio = Q(kernel[row[v]][row[w]] * kernel[row[v + 3]][row[w + 3]],
                          kernel[row[v]][row[w + 3]] * kernel[row[v + 3]][row[w]])
            assert weight == cut_ratio * law.weights[switched]
            key = tuple(row[j] for j in both)
            other_key = tuple(switched[j] for j in both)
            projected = law.marginal(both)[key] / law.marginal(both)[other_key]
            differences += projected != cut_ratio
            # Projected log ratio is the sum of two same-side scores
            # minus two opposite scores evaluated at the exchanged tuple.
            rm_score = law.ratio(row, rm, re, f_w)
            m_score = law.ratio(row, m, e, f_w)
            assert projected == (m_score * rm_score
                                 / law.ratio(switched, m, e, f_w)
                                 / law.ratio(switched, rm, re, f_w))
            reversed_projection[key] += weight / cut_ratio
            first_side[key[:5]] += weight / cut_ratio
        for key, value in first_side.items():
            f0, f1, wall, left, right = key
            # MR6h exactly, with only M,E,W,F retained on the first side.
            assert value == (law.marginal(f_w + m)[f0, f1, wall, left]
                             * law.marginal(f_w + e)[f0, f1, wall, right]
                             / law.marginal(f_w)[f0, f1, wall])
        assert differences > 0
        for key, value in reversed_projection.items():
            a, b, wall, left, y, right, yp = key
            assert value == law.marginal(both)[a, b, wall, right, y, left, yp]
    print(f"MR6d–e,h  {len(ring.weights)} raw ring states, "
          f"{len(law.weights)} aligned states and two interior swaps")


def check_raw_swap():
    # The two wall spins are allowed to lie on opposite sides of the cut.
    # Spin 3 is an unobserved interior bit toggled in the normalised sum.
    kernel = ((5, 2), (2, 3))
    f, w, m, e = (0, 6), (1, 4), (2,), (5,)
    coarse = f + w
    retained = (coarse, coarse + m, coarse + e, coarse + m + e)

    def key(row, indices):
        return tuple(row[j] for j in indices)

    def swap(row, selected):
        y = list(row)
        for k in selected:
            y[k], y[-k] = row[-k], row[k]
        return tuple(y)

    def wt(row):
        return prod(kernel[row[i - 1]][row[i]] for i in range(12))

    ring = Table((row, wt(row)) for row in product(range(2), repeat=12))
    laws = ring.weights
    inequalities = 0
    for flags in product(range(2), repeat=2):
        left = tuple(j for j, b in zip(w, flags) if b)
        right = tuple(j for j, b in zip(w, flags) if not b)
        region = m + left
        full = region + (3,)
        mixed = {}
        raw = {}
        marginal = [Counter() for _ in retained]
        summed = [Counter() for _ in retained]
        for row, count in laws.items():
            flipped = laws[swap(row, region)]
            raw[row] = Q(flipped, count)
            mixed[row] = Q(flipped + laws[swap(row, full)], count + laws[swap(row, (3,))])
            for idx, indices in enumerate(retained):
                marginal[idx][key(row, indices)] += flipped
                summed[idx][key(row, indices)] += count * mixed[row]
        assert marginal == summed
        assert any(raw[x] != mixed[x] for x in laws)
        for which in (raw, mixed):
            first, second, all_terms = Counter(), Counter(), Counter()
            for x, weight in laws.items():
                assert mixed[x] == mixed[swap(x, (3,))]
                vals = []
                for index, indices in enumerate(retained):
                    den = ring.value(x, indices)
                    val = Q(marginal[index][key(x, indices)], den)
                    vals.append(val)
                    lhs = left + (m if index & 1 else ())
                    rhs = right + (e if index & 2 else ())
                    assert val * ring.ratio(x, lhs, rhs, f) == 1
                f00, f10, f01, f11 = vals
                r = ring.ratio(x, m, e, coarse)
                assert r == f10 * f01 / (f00 * f11)
                assert 1 / f11 == (
                    r * ring.ratio(x, left, right, f) * ring.ratio(x, m, right, f + left)
                    * ring.ratio(x, left, e, f + right)
                )
                mass = weight * r * which[x]
                first[key(x, coarse)] += mass / f10
                second[key(x, coarse)] += mass / f01
                all_terms[key(x, retained[-1])] += mass * f00 / (f10 * f01)
                inequalities += 1
            assert first == second == ring.marginal(coarse)
            assert all_terms == ring.marginal(retained[-1])
    print(f"MR6j–r  {inequalities} split-wall and interior-sum checks")


def check_quaternion_cut():
    # Eight unit quaternions represented as basis index plus a sign bit.
    def mul(a, b):
        i, j = a % 4, b % 4
        sign = (a ^ b) & 4
        if not i or not j:
            return sign | (i + j)
        if i == j:
            return sign ^ 4
        if (i, j) not in ((1, 2), (2, 3), (3, 1)):
            sign ^= 4
        return sign | (6 - i - j)

    def inverse(a):
        return a ^ 4 if a % 4 else a

    def defect(a):
        return 0 if a == 0 else 2 if a == 4 else 1

    def distance2(a, b):
        return 2 * defect(mul(a, inverse(b)))

    coords = set()
    for a, b, c, d in product(range(8), repeat=4):
        # Fix vertices 0,3. The tree 0->1->2 is set to the identity.
        g1, g2 = a, mul(a, b)
        h = mul(g2, c)
        assert mul(a, inverse(g1)) == mul(g1, mul(b, inverse(g2))) == 0
        assert mul(h, d) == mul(mul(a, b), mul(c, d))
        coords.add((g1, g2, h, d))
    assert len(coords) == 8**4
    positive = negative = equal = 0
    for a, b, c, d in product(range(8), repeat=4):
        f1, f2 = defect(mul(a, b)), defect(mul(c, d))
        g1, g2 = defect(mul(c, b)), defect(mul(a, d))
        jump = g1 + g2 - f1 - f2
        positive += jump > 0
        negative += jump < 0
        equal += jump == 0
        assert jump <= 4
        radius2 = min(distance2(a, c), distance2(b, d))
        # Check jump <= r^2 + sqrt(x) + sqrt(y), squaring only when needed.
        z = jump - radius2
        x, y = 2 * radius2 * f1, 2 * radius2 * f2
        if z > 0 and z * z > x + y:
            assert (z * z - x - y) ** 2 <= 4 * x * y
    assert positive == negative > 0 and equal > 0
    print(f"MR6f  {len(coords)} quaternion tree coordinates and "
          f"{positive + negative + equal} cut plaquette pairs")


    # Even terms from ordered products of two oriented quaternion records.
    def real(a):
        return 1 - defect(a)

    def element(a):
        return tuple((1 if a < 4 else -1) if j == (a % 4) else 0 for j in range(4))

    def quaternion_product(a, b):
        r, i, j, k = a
        s, u, v, w = b
        return (r*s-i*u-j*v-k*w, r*u+i*s+j*w-k*v,
                r*v+j*s+k*u-i*w, r*w+k*s+i*v-j*u)

    def oriented_real(edges):
        return real(mul(mul(edges[0], edges[1]), mul(edges[2], edges[3])))

    signs = tuple(product((0, 1), repeat=4))
    observed = set()
    polys = 0
    for left in ((0, 1, 2, 3), (2, 4, 3, 7), (5, 6, 2, 1), (3, 0, 0, 5)):
        for right in product((0, 1, 4), repeat=4):
            values = {}
            for bits in signs:
                primal = tuple(right[i] if flag else left[i] for i, flag in enumerate(bits))
                dual = tuple(left[i] if flag else right[i] for i, flag in enumerate(bits))
                values[bits] = oriented_real(primal) + oriented_real(dual)
            for mask in signs:
                walsh = sum(u * (-1)**sum(a * b for a, b in zip(mask, bits))
                            for bits, u in values.items())
                if sum(mask) % 2:
                    assert walsh == 0
                else:
                    q = (1, 0, 0, 0)
                    for h, flag in enumerate(mask):
                        coeff = tuple(a + (-1)**flag * b
                                      for a, b in zip(element(left[h]), element(right[h])))
                        q = quaternion_product(q, coeff)
                    assert walsh == 2 * q[0]
                    if sum(mask):
                        observed.add((walsh > 0) - (walsh < 0))
                polys += 1
    assert observed == {-1, 0, 1}
    print(f"MR6r  {polys} ordered quaternion Walsh coefficients, both signs")


def check_lifted_product():
    # A finite lifted mixture with a deliberately imperfect group decoder.
    # The left record contains T and a second variable. Right record is V.
    group = (Q(1, 3), Q(2, 3))
    left = ((9, 5, 6, 4, 1, 1), (1, 1, 1, 1, 8, 12))
    right = ((8, 4, 1), (2, 3, 7))
    left = [[Q(x, sum(row)) for x in row] for row in left]
    right = [[Q(x, sum(row)) for x in row] for row in right]
    guess = (0, 0, 1)
    mixture = Counter()
    err = 0
    for g, t, x, v in product(range(2), range(3), range(2), range(3)):
        mass = group[g] * left[g][2 * t + x] * right[g][v]
        mixture[t, x, v] += mass
        err += mass * int(guess[t] != g)
    actual = mixture.copy()
    actual[0, 0, 1] += Q(1, 400)
    actual[0, 1, 0] -= Q(1, 400)
    delta = tv(mixture, actual)
    assert delta == Q(1, 400)
    law = Table(((t, x, v, guess[t]), p) for (t, x, v), p in actual.items())
    trial = Counter()
    for row in law.weights:
        t, x, v, predicted = row
        trial[t, x, v] = law.value(row, (0, 1)) * right[predicted][v]
    assert tv(actual, trial) <= 2 * delta + err
    for z in ((0,), (3,)):
        reference = Counter()
        for row in law.weights:
            t, x, v, _ = row
            reference[t, x, v] = law.value(row, (0, 1)) * law.conditional(row, (2,), z)
            assert law.ratio(row, (0, 1), (2,), z) == (
                law.ratio(row, (0, 1), (2,)) / law.ratio(row, z, (2,))
            )
        assert 0 < tv(actual, reference) <= 2 * tv(actual, trial)
    print("MR22a  decoded and full conditional products, perturbed joint law")


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def power(a, n):
    result = tuple(tuple(int(i == j) for j in range(len(a))) for i in range(len(a)))
    while n:
        if n % 2:
            result = multiply(result, a)
        a = multiply(a, a)
        n //= 2
    return result


def trace(a):
    return sum(row[j] for j, row in enumerate(a))


def torus_matrix(size):
    # Split the within-column interactions equally across the two neighbours.
    b = ((3, 1), (1, 2))
    cols = tuple(product(range(2), repeat=size))

    def within(u):
        return prod(b[u[j - 1]][u[j]] for j in range(size))

    return tuple(tuple(within(u) * within(v)
                       * prod(b[x][y] ** 2 for x, y in zip(u, v)) for v in cols)
                 for u in cols)


def check_transfer():
    shapes = ((2, 3), (2, 4), (3, 4), (3, 5))
    for x, y in shapes:
        assert trace(power(torus_matrix(x), y)) == trace(power(torus_matrix(y), x))
    # Symmetric positive definite matrix, no floating point diagonalisation.
    mat = ((6, 2, 1), (2, 5, 2), (1, 2, 4))
    a, g, b, h, d = 2, 3, 2, 5, 2
    length = a + g + b + h
    w = [power(mat, s) for s in range(length + 1)]
    z = trace(w[length])
    row_sum = max(map(sum, mat))
    envelope = [row_sum ** length * w[d][j][j] for j in range(3)]
    total = 0
    for v, u, vp, up in product(range(3), repeat=4):
        wt = w[a][v][u] * w[g][u][vp] * w[b][vp][up] * w[h][up][v]
        total += wt
        pa = Q(w[a][v][u] * w[length - a][u][v], z)
        pb = Q(w[b][vp][up] * w[length - b][up][vp], z)
        direct = Q(wt, z) / (pa * pb)
        assert direct == Q(z * w[g][u][vp] * w[h][up][v],
                           w[length - a][u][v] * w[length - b][up][vp])
        assert w[g][u][vp] ** 2 <= envelope[u] * envelope[vp]
        assert w[h][up][v] ** 2 <= envelope[up] * envelope[v]
    assert total == z
    # Check MR11 with a rational (integer-square) envelope.
    roots = [row_sum ** (length // 2) * w[d][j][j] for j in range(3)]
    lhs = sum(Q(w[a][v][u] * w[length - a][u][v], z)
              * Q(roots[v] * roots[u], w[length - a][u][v])
              for v, u in product(range(3), repeat=2))
    rhs = sum(Q(roots[v] * w[a][v][u] * roots[u], z)
              for v, u in product(range(3), repeat=2))
    assert lhs == rhs <= Q(row_sum ** a * sum(x * x for x in roots), z)
    print(f"MR9–11  {len(shapes)} exact axis swaps, 81 endpoint quadruples")


def tv(first, second):
    return sum(abs(first[k] - second[k]) for k in first.keys() | second.keys()) / 2


def check_mixtures():
    p = (Q(1, 8), Q(3, 8), Q(1, 4), Q(1, 4))
    wt = ((5, 2, 1, 2), (4, 1, 2, 3), (1, 3, 5, 1), (2, 4, 3, 1))
    nu = [[Q(x, sum(row)) for x in row] for row in wt]
    na = [[row[0] + row[1], row[2] + row[3]] for row in nu]
    nb = [[row[0] + row[2], row[1] + row[3]] for row in nu]
    group = (0, 0, 1, 1)
    rows = range(4)
    labels = range(2)
    pi = [sum(p[u] for u in rows if group[u] == c) for c in labels]
    bar = [[sum(p[u] * nu[u][j] for u in rows if group[u] == c) / pi[c]
            for j in rows] for c in labels]
    ratios = [[nu[u][j] / (na[u][j // 2] * nb[u][j % 2]) for j in rows] for u in rows]
    threshold = Q(6, 5)
    tail = [sum(nu[u][j] for j in rows if ratios[u][j] > threshold) for u in rows]
    checked = 0
    for m in range(1, 5):
        def likelihood(cond, word):
            return [prod(row[j] for j in word) for row in cond]

        def mixed(values):
            return sum(a * b for a, b in zip(p, values))

        tagged = Counter()
        target = Counter()
        all_large = 0
        for word in product(rows, repeat=m):
            lik = likelihood(nu, word)
            a = likelihood(na, tuple(j // 2 for j in word))
            b = likelihood(nb, tuple(j % 2 for j in word))
            q, qa, qb = map(mixed, (lik, a, b))
            for c in labels:
                tagged[c, word] = sum(p[u] * lik[u] for u in rows if group[u] == c)
                target[c, word] = pi[c] * prod(bar[c][j] for j in word)
            for u in rows:
                c = group[u]
                assert q / (qa * qb) >= (
                    prod(ratios[u][j] for j in word) * p[u]
                    / ((qa / a[u]) * (qb / b[u]))
                )
                assert tagged[c, word] / target[c, word] >= (
                    p[u] / pi[c] * prod(nu[u][j] / bar[c][j] for j in word)
                )
                if all(ratios[u][j] > threshold for j in word):
                    all_large += p[u] * lik[u]
                # MR22c is an exact relative-entropy chain rule even
                # for nonuniform latent priors. Check before taking logs.
                residual = pi[c] * lik[u] / tagged[c, word]
                shared = tagged[c, word] / target[c, word]
                assert shared * residual == prod(nu[u][j] / bar[c][j] for j in word)
                assert shared <= max(1 / p[v] for v in rows) ** m
                checked += 1
        assert mixed(tail) ** m <= mixed([t**m for t in tail]) == all_large
        assert sum(tagged.values()) == sum(target.values()) == 1
        assert (tv(tagged, target) == 0) == (m == 1)
        # Total variation controls the bad log-ratio event, not KL directly.
        assert sum(tagged[k] for k in tagged if tagged[k] > 2 * target[k]) <= 2 * tv(tagged, target)
    print(f"MR12–13, MR21  {checked} weighted words, conditional Jensen and tags")


def check_geometry():
    # One length unit is 16 grid steps.  Group coordinate pairs by all
    # threshold tests used in the edge classification, keeping multiplicity.
    size = 256
    radii = (1, 6, 12, 18, 24)
    centres = (0, 64, 128, 192)

    def dist(x, centre=0):
        u = (x - centre) % size
        return min(u, size - u)

    def sign(z):
        return (z > 0) - (z < 0)

    classes = 0
    covered = 0
    total_terms = 0
    for i in range(1, 5):
        r0, r = radii[i - 1], radii[i]
        old = centres[:i - 1]
        new = centres[i - 1]

        def signatures(time, moves):
            seen = {}
            count = Counter()
            tests = ([(0, r0), (0, r)] if time else
                     [(c, t) for c in old for t in (r0, r)] + [(new, r)])
            for left in range(size):
                pair = (left, (left + moves) % size)
                label = tuple(sign(dist(x, c) - t) for x in pair for c, t in tests)
                seen[label] = pair
                count[label] += 1
            return [(seen[label], count[label]) for label in seen]

        def close(point, centre, radius):
            return any(dist(x, centre) <= radius for x in point[1:])

        def in_old(point):
            return dist(point[0]) <= r0 and all(close(point, c, r0) for c in old)

        def in_new(point):
            return (dist(point[0]) <= r and close(point, new, r)
                    and all(close(point, c, r) for c in old))

        def in_box(point):
            return dist(point[0]) <= r and all(dist(x, new) >= r for x in point[1:])

        def midpoint_dist(pair, centre):
            # Circular midpoint distance, in doubled grid units.
            value = (2 * (pair[0] - centre) + int(pair[0] != pair[1])) % (2 * size)
            return min(value, 2 * size - value)

        n_m = n_wall = n_end = 0
        groups, ends, rectangles = set(), set(), set()
        for moving in range(4):
            sets = [signatures(axis == 0, axis == moving) for axis in range(4)]
            for eq in product(*sets):
                classes += 1
                edges = tuple(x[0] for x in eq)
                mult = prod(x[1] for x in eq)
                covered += mult
                lo, hi = tuple(zip(*edges))
                before = in_old(lo) and in_old(hi)
                after = in_new(lo) and in_new(hi)
                box = in_box(lo) and in_box(hi)
                temporal = moving != 0 and dist(lo[0]) == r
                side = any(axis != moving and dist(lo[axis], new) == r
                           for axis in range(1, 4))
                on_boundary = box and (temporal or side)
                wall = after and box
                if i == 4:
                    assert not after
                if wall:
                    n_wall += mult
                    assert on_boundary and side
                if before and not after:
                    assert box and not on_boundary
                    n_m += mult
                if before and box:
                    # The common assignment works for both endpoints.
                    choices = []
                    for j, c in enumerate(old):
                        axes = [axis for axis in range(1, 4)
                                if all(dist(x, c) <= r0 for x in edges[axis])]
                        assert axes
                        choices.append(axes)
                        if not after:
                            groups.add((j, min(axes)))
                            assert midpoint_dist(edges[min(axes)], c) <= 2 * r0
                    for assignment in product(*choices):
                        assert len(set(assignment)) == len(assignment)
                        rectangles.add(assignment)
                if on_boundary and not wall:
                    n_end += mult
                    if temporal:
                        ends.add(-1)
                        assert midpoint_dist(edges[0], 0) == 2 * r
                    else:
                        failures = [j for j, c in enumerate(old)
                                    if not close(lo, c, r) or not close(hi, c, r)]
                        assert failures
                        j = min(failures)
                        ends.add(j)
                        assert min(midpoint_dist(edges[axis], old[j])
                                   for axis in range(1, 4)) >= 2 * r - 1
        assert len(rectangles) == (1, 3, 6, 6)[i - 1]
        assert len(ends) == i and len(groups) == 3 * (i - 1)
        assert n_m and n_end and bool(n_wall) == (i != 4)
        total_terms += 1 + len(groups)
        # Verify every corner of the cubes used as actual side records.
        p = (0,) + old + ((new + 128) % size,) * (4 - i)
        t = (0,) + centres[:i] + (0,) * (3 - i)
        for offset in product((-1, 1), repeat=4):
            pt = tuple((x + y) % size for x, y in zip(p, offset))
            assert in_old(pt) and not in_new(pt) and in_box(pt)
            if i < 4:
                tt = tuple((x + y) % size for x, y in zip(t, offset))
                assert in_new(tt) and not in_box(tt)
        # A finer common grid for radial windows.  Test every possible
        # fixed-coordinate position of a skin, given wall or end face.
        factor = 64
        d = 16
        lower = (3 * r0 + r) * factor // 4
        upper = (r0 + 3 * r) * factor // 4
        windows = range(lower, upper - d + 1, 2 * d)
        assert len(windows) >= 4
        for axis, origin in [(0, 0)] + [(a, c) for a in range(1, 4) for c in old]:
            fixed = ([r0, r] if not axis else
                     [dist(c + sign_ * r0, origin) for c in old for sign_ in (-1, 1)]
                     + [dist(new + sign_ * r, origin) for sign_ in (-1, 1)])
            remote = dist((128, 0, 64, 128)[axis], origin)
            for start in windows:
                assert all(not start <= x * factor <= start + d for x in fixed)
                assert ((remote + 1) * factor < start or
                        (remote - 1) * factor > start + d)
    assert total_terms == 22
    assert covered == 4 * 4 * size ** 4
    print(f"MR1–2, MR24  {classes} edge classes representing {covered} "
          f"room-edge pairs, {total_terms} terms")


def check_signed_terms():
    # A noisy additive constraint. Every single missing share destroys the
    # joint signal. Counts across different omissions cannot be added.
    q = 5
    variables = tuple(range(2, 2 + q))
    law = Table((x, 8 if (x[0] + x[1] + sum(x[2:])) % 3 == 0 else 1)
                for x in product(range(3), repeat=2 + q))
    signs = set()
    for x in law.weights:
        full = law.ratio(x, (0,), (1,), variables)
        for h in variables:
            rest = tuple(t for t in variables if t != h)
            reduced = law.ratio(x, (0,), (1,), rest)
            psi = (law.conditional(x, (h,), rest + (0, 1))
                   * law.conditional(x, (h,), rest)
                   / law.conditional(x, (h,), rest + (0,))
                   / law.conditional(x, (h,), rest + (1,)))
            assert reduced == 1 and psi == full / reduced
            signs.add(psi)
    assert signs == {Q(12, 5), Q(3, 10)}
    print(f"MR25  {len(law.weights)} noisy ternary states, "
          f"{q} single-strip deletions, both signs")


def check_adaptive():
    # A,B,public J,C_left,Z1,Z2,C_right then five chronological letters.
    a, b, j = (0,), (1,), (2,)
    c = (3, 4, 5, 6)
    transcript = (7, 8, 9, 10, 11)

    def support(public, earlier):
        k = len(earlier)
        if k == 0:
            return (3,) if public == 0 else (6,)
        if k == 1:
            return (6,) if earlier[0] else (4, 5)
        if k == 2:
            return (4,) if earlier[1] else (5, 6)
        if k == 3:
            return (3, 5) if earlier[0] != earlier[1] else ()
        return (4, 6) if earlier[2] else (3,)

    def make_record(x):
        letters = []
        for _ in transcript:
            used = support(x[2], letters)
            letters.append(sum(x[t] for t in used) % 2)
        return x + tuple(letters)

    def weight(x):
        return (1 + 4 * (x[0] == x[3]) + (x[3] == x[1])) * (
            2 + x[2] + 6 * ((x[0] + x[1] + x[4] + x[5]) % 2 == x[6])
        )

    law = Table((make_record(x), weight(x)) for x in product(range(2), repeat=7))
    categories = set()
    footprints = set()
    for hole in (4, 5):
        left = tuple(t for t in c if t < hole)
        right = tuple(t for t in c if t > hole)
        x_indices = a + left
        y_indices = b + right
        mx, my = Counter(), Counter()
        for row, wt in law.weights.items():
            vx = vy = Q(1)
            telescope = Q(1)
            cost = 1
            for k, column in enumerate(transcript):
                previous = transcript[:k]
                h = j + previous
                used = support(row[2], [row[t] for t in previous])
                alphabet = 2 if used else 1

                def next_prob(extra):
                    return law.conditional(row, (column,), h + extra)

                p0 = next_prob(())
                px = next_prob(x_indices)
                py = next_prob(y_indices)
                pxy = next_prob(x_indices + y_indices)
                telescope *= pxy * p0 / px / py
                if set(used).issubset(left):
                    assert pxy == px
                    vy *= p0 / py
                    categories.add("left")
                elif set(used).issubset(right):
                    assert pxy == py
                    vx *= p0 / px
                    categories.add("right")
                else:
                    cost *= alphabet
                    vx /= alphabet * px
                    vy *= p0 / py
                    categories.add("cross")
            hx = tuple(row[t] for t in j + x_indices)
            hy = tuple(row[t] for t in j + y_indices)
            mx[hx] += wt * vx
            my[hy] += wt * vy
            before = law.ratio(row, x_indices, y_indices, j)
            after = law.ratio(row, x_indices, y_indices, j + transcript)
            assert after == before * telescope
            assert telescope <= cost * vx * vy
            footprints.add(cost)
            # Compare the full score with a fixed fair prediction kernel.
            pred = Q(1, 2)
            loss = law.conditional(row, a, b + c + j) / pred
            mismatch = pred / law.conditional(row, a, b + transcript + j)
            score = law.ratio(row, a, b, c + j)
            code = law.ratio(row, a, b, transcript + j)
            leak = law.ratio(row, a, c, transcript + j)
            assert score == loss * mismatch * code / leak
        # The product bounds hold conditionally on each initial side.
        assert all(x <= law.marginal(j + x_indices)[key] for key, x in mx.items())
        assert all(y <= law.marginal(j + y_indices)[key] for key, y in my.items())
    assert categories == {"left", "right", "cross"} and len(footprints) > 1
    print(f"MR29–32  {len(law.weights)} adaptive paths per hole, "
          f"alphabet products {sorted(footprints)}")


def check_interpolation():
    # The 16-node coefficient recursion in MR17, with rational coordinates.
    subset = tuple(product(range(2), repeat=4))
    coeff = {key: Q(1 + sum(3**i * bit for i, bit in enumerate(key)), 17)
             for key in subset}
    nodes = ((Q(7, 5), Q(12, 5)), (Q(3, 2), Q(9, 5)),
             (Q(1), Q(2)), (Q(9, 8), Q(29, 8)))

    def value(x):
        return sum(c * prod(x[j] for j in range(4) if key[j])
                   for key, c in coeff.items())

    def recover(xvals):
        table = dict(xvals)
        for j, (u, v) in enumerate(nodes):
            new = {}
            for key in subset:
                left = key[:j] + (0,) + key[j + 1:]
                right = key[:j] + (1,) + key[j + 1:]
                slope = (table[right] - table[left]) / (v - u)
                new[key] = slope if key[j] else table[left] - u * slope
            table = new
        return table

    for level in range(5):
        values = {key: value(tuple(2**level * pair[flag]
                                   for pair, flag in zip(nodes, key)))
                  for key in subset}
        assert recover(values) == {key: 2**(level * sum(key)) * v
                                   for key, v in coeff.items()}
    print("MR17  exact 16-node interpolation on five dyadic levels")


def main():
    check_mirror()
    check_matched_wall()
    check_switched_pair()
    check_quaternion_cut()
    check_raw_swap()
    check_transfer()
    check_mixtures()
    check_interpolation()
    check_lifted_product()
    check_geometry()
    check_signed_terms()
    check_adaptive()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
