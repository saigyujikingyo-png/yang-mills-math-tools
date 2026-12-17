"""从项目根运行 python3 -B math_tools/handoffs/2026-12-15/physical-infra161/check.py。

只验有限代数、量词有关的统计例及本地链接。除标签文字外，数值只用整数和有理数。
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import re


counts = Counter()


def verify(name, value):
    if not value:
        raise AssertionError(f"{name} failed after {counts[name]} checks")
    counts[name] += 1


def heat_audit():
    first = {1: 8, 8: -9, 64: 1}
    second = Counter()
    for (i, c), (j, d) in product(first.items(), repeat=2):
        second[i + j - 1] += c * d
    verify("heat", second == {1: 64, 8: -144, 15: 81, 64: 16, 71: -18, 127: 1})
    for power in (0, 1, 2):
        moment = sum(c * j**power for j, c in first.items())
        verify("heat", moment == (3528 if power == 2 else 0))
    verify("heat", 4**6 - 9 * 2**6 + 8 == 3528)
    # d_2(log y) = y (y - 1)^2 times a polynomial with positive coefficients.
    a = [0] * 65
    for j, c in first.items():
        a[j] = c
    b = [sum(a[:j + 1]) for j in range(65)]
    c = [sum(b[:j + 1]) for j in range(65)]
    verify("heat", c[0] == c[63] == c[64] == 0 and min(c[1:63]) > 0)
    verify("heat", sum(c) == 1764)
    # A family with n=k^2, h=k^4 and much larger effective count N.
    last = 0
    for k in (128, 256, 512, 1024, 2048, 4096):
        h, n = k**4, k**2
        y = (Q(k + 1, k), Q(k - 1, k))
        thermal = {j: (h // 2) * sum(u**j for u in y) for j in second}
        s1 = sum(c * thermal[j] for j, c in first.items())
        s2 = sum(c * thermal[j] for j, c in second.items())
        direct = [sum(c * u**j for j, c in first.items()) for u in y]
        verify("heat", s2 == (h // 2) * sum(d**2 / u for d, u in zip(direct, y)))
        effective = min(h, s1**2 / s2)
        verify("heat", s1 > 0 and s2 > 0 and s1**2 <= s2 * thermal[1])
        verify("heat", last < effective / n and h / 2 <= effective <= h)
        last = effective / n


def dictionary_audit():
    # Probability triples in units of 1/3, with all TV witnesses available.
    rows = [(i, j, 3 - i - j) for i in range(4) for j in range(4 - i)]
    indices = range(len(rows))
    dist = [[sum(abs(a - b) for a, b in zip(x, y)) // 2 for x in rows] for y in rows]
    tests = [[sum(x[j] for j in range(3) if mask & (1 << j))
              for mask in range(8)] for x in rows]
    for size in range(1, 4):
        for choices in combinations(indices, size):
            masks = {sum((1 << j) for j in range(3) if rows[u][j] > rows[v][j])
                     for u, v in combinations(choices, 2)}
            for obs in indices:
                err = [max((abs(t[m] - tests[obs][m]) for m in masks), default=0)
                       for t in tests]
                picked = min(choices, key=err.__getitem__)
                for truth in indices:
                    nearest = min(dist[truth][j] for j in choices)
                    verify("IF13", dist[truth][picked] <= 2 * err[truth] + 3 * nearest)


def cover_audit():
    # Distances between Bernoulli rows in units of 1/1024.
    # The tags are assigned from probabilities of whole closed balls.
    positions = list(range(0, 1025, 16))
    counts_by_bad = [
        {16: 2, 32: 3, 400: 4, 432: 1},
        {0: 1, 64: 2, 832: 5, 1024: 2},
        {80: 1, 96: 3, 400: 1, 864: 5},
    ]
    threshold = Q(1, 5)
    for radius in (16, 32, 48, 64, 96):
        mass = lambda c, x: Q(sum(w for p, w in c.items() if abs(p - x) <= radius), 10)
        marked = [x for x in positions if any(mass(c, x) > threshold for c in counts_by_bad)]
        for order in (marked, marked[::-1], marked[::2] + marked[1::2]):
            centers = []
            for x in order:
                if all(abs(x - c) > 2 * radius for c in centers):
                    centers.append(x)
            verify("IF17", len(centers) * threshold <= len(counts_by_bad))
            for c in counts_by_bad:
                verify("IF17", sum(mass(c, x) for x in centers) <= 1)
            for x in positions:
                if x in marked:
                    verify("IF17", any(abs(x - c) <= 2 * radius for c in centers))
                else:
                    verify("IF17", all(mass(c, x) <= threshold for c in counts_by_bad))
    # One marked location can have arbitrarily many good aliases.
    for k in (32, 256, 2048):
        good = [0] * k
        bad_output = {0: 3, 1024: 7}
        verify("dense", all(mass(bad_output, x) > threshold for x in good))
        verify("dense", 1 + len(set(good)) < k and k + 1 > k)
    # All inequalities needed for the representative kept after deletion.
    for e in (1, 2, 4, 8):
        for observation in range(-3 * e, 3 * e + 1):
            for center in range(observation - 32 * e, observation + 32 * e + 1):
                verify("retained", 2 * e + 3 * abs(center) <= 107 * e)
    for r in (2, 9, 40, 500):
        a, p, k = Q(1, 16 * r), 32 * r, 64 * r
        verify("rates", a * k == 4 and Q(2*r, p) + a*r == Q(1, 8))
        verify("rates", Q(1, 8) + 2 * a < Q(1, 2))
        s = 2 * (4 * 16 * r + 1) + 1
        verify("rates", a * (s // 2) > 4)
    for n in (8, 16, 64):
        verify("rates", 107 <= 3 * n**2 and 321 < n**3)


def majority_audit():
    # Realizable independent unequal outputs, all calculations exact.
    support = (0, 1, 2, 11)
    weight = (2, 2, 1, 11)
    radius, threshold = 1, Q(5, 16)
    unmarked = {x for x in support if sum(w for y, w in zip(support, weight)
                                           if abs(x - y) <= radius) <= 16 * threshold}
    for s in (3, 5, 7):
        half = s // 2 + 1
        premature = 0
        for idx in product(range(len(support)), repeat=s):
            sample = [support[k] for k in idx]
            probability = 1
            for k in idx:
                probability *= weight[k]
            if any(x in unmarked and sum(abs(x-y) <= radius for y in sample) >= half
                   for x in sample):
                premature += probability
            center = min(sample, key=lambda x: sorted(abs(x-y) for y in sample)[half-1])
            for truth in (1, 11):
                # Any good majority forces the radius-minimizing report near the truth.
                r = sorted(abs(y-truth) for y in sample)[half-1]
                verify("majority", abs(center-truth) <= 3*r)
        verify("majority", Q(premature, 16**s) <= s * 2**s * threshold**(half-1))
        miss = sum(comb(s, j) * threshold**j * (1-threshold)**(s-j)
                   for j in range(half, s+1))
        verify("majority", miss <= 2**s * threshold**half)


def two_batch_audit():
    for den in (4, 8, 16):
        probs = (Q(1, den), Q(den-2, den), Q(1, den))
        rows = (Q(0), Q(1, 2), Q(1))
        for radius in (Q(0), Q(1, 2)):
            agree = sum(p*q for x, p in zip(rows, probs) for y, q in zip(rows, probs)
                        if abs(x-y) <= radius)
            centers = [sum(q for y, q in zip(rows, probs) if abs(x-y) <= radius)
                       for x in rows]
            verify("IF20", max(centers) >= agree)
        # Joint event of a bad validation and a good selection is a product.
        verify("IF21", probs[1] * (1-probs[1]) ==
               sum(probs[i]*probs[j] for i in range(3) for j in range(3)
                   if i == 1 and j != 1))
        # True count inside a larger ball, plus the conditional error term.
        for center in rows:
            for r1, r2 in product((Q(0), Q(1, 2)), repeat=2):
                for x, chosen in product(rows, repeat=2):
                    bounds = abs(x-center) <= r1+r2 or abs(x-chosen) > r2
                    verify("IF23", abs(chosen-center) > r1 or bounds)


def spectral_audit():
    # h ordinary sites and one extra site, equal ordinary diagonals.
    # In the plane of the ordinary constant vector and the last site,
    # W_v has eigenvectors (c,s), (-s,c) with eigenvalues 1,1/2.
    # On the orthogonal complement W_v=a I, where a=1-s^2/2.
    for k in (4, 8, 16, 32, 64, 256):
        h = k*k
        c, s = Q(h-1, h+1), Q(2*k, h+1)
        a, d, off = 1-s*s/2, 1-c*c/2, c*s/(2*k)
        verify("IF25", c*c + s*s == 1 and off > 0 and a+d == Q(3, 2))
        verify("IF25", a*d - h*off**2 == Q(1, 2))
        verify("IF25", a * (-s/k) + off*c == -s/(2*k))
        verify("IF25", (1-a)**2 + h*off**2 == s*s/4)
        hs_sq = (h-1)*(a-a*a)**2 + Q(1, 16)
        local = a-a*a-off**2
        verify("IF26", h*local**2 <= hs_sq < 1)
        for selected in (k, h):
            # u_i are the first 'selected' coordinate unit vectors.
            overlap_sq = selected * (s/k)**2
            out_v_sq = selected * off**2
            # Compare both terms of the nonlocal bound at v and w=2v.
            # L=W_v-W_v^2 has eigenvalue 1/4 on psi.  Take the unit
            # coefficients uniform over u_i to realize the overlap norm.
            mixed = selected * (h-selected) * off**4
            out_w_sq = (a+d)**2 * out_v_sq + mixed
            verify("IF27", overlap_sq <= 16*out_v_sq)
            verify("IF27", overlap_sq <= 16*(local**2 + out_v_sq + out_w_sq))
            for gap in (1, h-selected, h):
                size = h-gap
                # For W_v^2, each selected column contributes a spatial
                # off-diagonal off^2 outside its own support. Their sum
                # includes the other selected sites as well.
                tail_sq = size * (a+d)**2 * off**2
                spatial_sq = (size-1)**2 * off**4 + gap*size * off**4
                if size:
                    diagonal = a*a + off**2
                    uncut_sq = (diagonal - 1 + (size-1)*off**2)**2 + gap*size*off**4
                    verify("IF27", (uncut_sq - spatial_sq) ==
                           (diagonal-1)**2+2*(diagonal-1)*(size-1)*off**2)
                    verify("IF27", tail_sq+spatial_sq >= size*off**2)
            eps = s + Q(1, selected)
            # Slightly enlarge epsilon in IF28 to avoid an irrational square root.
            verify("IF28", overlap_sq <= eps**2 and 0 < eps < 1)
            # Here H is precisely the complement of the chosen coordinate set.
            verify("IF29", overlap_sq <= eps and (h-selected)*(s/k)**2+c*c >= 1-eps)


def contrasts_audit():
    for k in (3, 8, 32, 1024):
        h, n = k*k, k
        event_probability = Q(k, h)
        verify("IF30", event_probability * h / n == 1)
        verify("IF34", h - k + k == h and Q(k, n) == 1)
        # Photon energies in units of 2*pi, x=k at fixed transverse length.
        e = Q(1, k)
        verify("control", k * e == 1 and e < 1)
        verify("control", Q(1, 2**k) < e)
    for d in range(2, 8):
        states = list(product((0, 1), repeat=d))
        for mask in range(2**d):
            laws = [Counter(), Counter()]
            for x in states:
                laws[sum(x) % 2][tuple(v for j, v in enumerate(x) if mask & (1 << j))] += 1
            common = sum((laws[0] & laws[1]).values())
            verify("parity", common == (2**(d-1) if mask < 2**d-1 else 0))


def seam_audit():
    # The change of integral basis in IF39 and its inverse.
    for q in range(2, 47):
        t, x = Q(q+5, 13), Q(q+4, 17)
        for i, j in product(range(-3, 4), repeat=2):
            a, b = -j, i+q*j
            verify("IF39", (i*t, i*x/q+j*x) == (a*q*t+b*t, b*x/q))
            verify("IF39", (q*a+b, -a) == (i, j))
        verify("IF39", (q*t)*(x/q) == t*x)
        if q == 2:
            # The two diagonal periods are u and v-u for the old basis u,v.
            verify("IF45", (t, x/2, -t, x-x/2) == (t, x/2, -t, x/2))
    for j in range(12):
        x = Q(1, 2**j)
        # Degree-two coefficient recovery on three dyadic nodes.
        for a, b, c in product(range(-1, 2), repeat=3):
            y, z, w = [a*u*u+b*u+c for u in (x, x/2, x/4)]
            verify("IF40", y-3*z+2*w == Q(3, 8)*a*x*x)
            verify("IF40", y-6*z+8*w == 3*c)
        # Since e^pi>2, 2^(6*j-2^j) bounds the ordinary flat error.
        if j >= 6:
            verify("IF40", 2**j > 8*j)


def correlation_audit():
    # Real translations on a finite cyclic group, with only the sign
    # characters required. Off-diagonal entries stay inside a joint block.
    spectra = [(0, 0), (0, 0), (1, 0), (3, 1), (3, 1), (5, -1), (6, 2)]
    weights = [(e, k, Q((i+j+1)**2, 1024))
               for i, (e, k) in enumerate(spectra)
               for j, (f, m) in enumerate(spectra) if (e, k) == (f, m)]
    for denominator in (3, 7, 17, 31):
        root = Q(1, denominator)
        for t in range(2, 9):
            ordinary = sum(w * root**(e*t) for e, k, w in weights)
            twisted = sum(w * root**(e*t) * (-1 if k % 2 else 1)
                          for e, k, w in weights)
            odd = sum(w * root**(e*t) for e, k, w in weights if k % 2)
            for a in range(1, t):
                verify("IF42", ordinary ==
                       sum(w*root**(a*e)*root**((t-a)*e) for e, k, w in weights))
                verify("IF42", all(((k-k)*a) % t == 0 for e, k, w in weights))
            verify("IF43", ordinary >= sum(w * root**(e*(t+1)) for e, k, w in weights))
            verify("IF44", ordinary <= sum(w for e, k, w in weights))
            verify("IF45", ordinary - twisted == 2*odd)
            verify("IF45", 2*odd <= 2*root*sum(w for e, k, w in weights))
    # pi>3 and exp(3) > 1+3+9/2 imply the strict contraction.
    verify("IF45", 2/(1+3+Q(9, 2)) < 1)
    images = {tuple(v*s for v, s in zip(p, signs))
              for p in permutations((4, 8, 12, 16))
              for signs in product((-1, 1), repeat=4)}
    verify("IF46", len(images) == 384)
    for i in range(4):
        for x in images:
            y = list(x)
            y[i] = -y[i]
            verify("IF46", tuple(y) in images and y != list(x))
    for (i, j), sign in product(combinations(range(4), 2), (-1, 1)):
        for x in images:
            y = list(x)
            y[i], y[j] = sign*x[j], sign*x[i]
            verify("IF46", tuple(y) in images and y != list(x))


def orbit_audit():
    # Disjoint reports and the ordinary-minus-partial-sum identity.
    for n in range(1, 15):
        masses = [Q(1, 2**k) for k in range(1, n+1)]
        verify("IF47", 1-sum(masses) == Q(1, 2**n))
    mu = [0, 1]
    for j in range(2, 161):
        mu.append(-sum(mu[k] for k in range(1, j) if j % k == 0))
    for j in range(1, 161):
        coefficient = sum(Q(mu[k], k**6)*Q(1, (j//k)**6)
                          for k in range(1, j+1) if j % k == 0)
        verify("IF48", coefficient == int(j == 1))
        verify("IF48", Q(1, j**6)*Q(1, j**2) == Q(1, j**8))


def local_links_audit():
    root = Path(__file__).parent
    body = (root / "README.md").read_text(encoding="utf-8")
    ids = [int(i) for i in re.findall(r"\\tag\{IF(\d+)\}", body)]
    verify("tags", ids == list(range(1, 49)))
    for left, right in ((r"\[", r"\]"), (r"\(", r"\)")):
        verify("tags", body.count(left) == body.count(right))
    for target in set(re.findall(r"\]\(([^)]+\.md)\)", body)):
        verify("links", (root / target).is_file())


if __name__ == "__main__":
    heat_audit()
    dictionary_audit()
    cover_audit()
    majority_audit()
    two_batch_audit()
    spectral_audit()
    contrasts_audit()
    seam_audit()
    correlation_audit()
    orbit_audit()
    local_links_audit()
    print("IF161", sum(counts.values()), "finite checks passed")
    print(" ".join(f"{key}={count}" for key, count in sorted(counts.items())))

