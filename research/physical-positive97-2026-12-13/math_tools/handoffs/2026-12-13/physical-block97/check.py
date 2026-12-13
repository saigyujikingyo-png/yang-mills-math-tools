"""Offline checks for the one-circle bridge, entropy, interpolation and examples.

Standard library only. Reads no input and writes nothing except a JSON line to stdout.
Run with python3 -B check.py. All algebraic checks remain enabled under -O.
"""

from fractions import Fraction as F
from itertools import product
from math import (
    acosh, comb, cos, cosh, exp, fsum, isclose, log, log1p, pi, prod, sinh, sqrt,
)
import json


def require(ok, *detail):
    if not ok:
        raise AssertionError(detail)


def close(x, y, tol=3e-11):
    require(isclose(x, y, rel_tol=tol, abs_tol=tol), x, y)


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def powers(t, n):
    d = len(t)
    k = [[[F(i == j) for j in range(d)] for i in range(d)]]
    for _ in range(n):
        k.append(mm(k[-1], t))
    return k


def bridge(t, r, b, h):
    """Use the unnormalised powers so the exponentials of all L stay rational."""
    k = powers(t, r)
    d = len(t)
    states = range(d)
    z = sum(k[r][i][i] for i in states)
    rho = [k[r][i][i] / z for i in states]

    def ring(times, values):
        return prod(k[v - u][x][y] for u, v, x, y in zip(
            times, times[1:] + (times[0] + r,), values, values[1:] + values[:1])) / z

    def ratio(s, w, x, y, v):
        return k[s][x][y] * k[r][v][v] / (k[s + w][x][v] * k[r - w][y][v])

    def large_t(s, x, y):
        return log(k[s][x][y]) - s / r * log(z) - (log(rho[x]) + log(rho[y])) / 2

    for s in range(1, r):
        rows = [[ring((0, s), (x, y)) for y in states] for x in states]
        require(list(map(sum, rows)) == rho)
        for u in (s, r - s):
            m = fsum(rows[x][y] * exp(-large_t(u, x, y)) for x, y in product(states, repeat=2))
            require(m <= 1 + 1e-12, m)

    def raw_v(s, x, y):
        # A common exponential change of time normalisation is immaterial here.
        return log(k[s][x][y] / z) - (log(rho[x]) + log(rho[y])) / 2

    vs = {s: fsum(ring((0, s), (x, y)) * raw_v(s, x, y)
                  for x, y in product(states, repeat=2)) for s in range(1, r)}
    costs = {}
    counts = {"segments": 0, "reverse": 0, "extension": 0, "paths": 0, "pre": 0}
    for s in range(1, r - h):
        e = F()
        cij = 0.0
        for x, y, v in product(states, repeat=3):
            p = ring((0, s, s + h), (x, y, v))
            e += p / ratio(s, h, x, y, v)
            cij += float(p) * log(ratio(s, h, x, y, v))
            counts["segments"] += 1
        require(e == 1, e)
        close(cij, vs[s] - vs[s + h] - vs[r - h])
        require(cij >= -1e-11 and (s == 1 or cij <= costs[s - 1] + 1e-11))
        costs[s] = cij
        for t2 in range(s + 1, r - h):
            e = F()
            for w, x, y, v in product(states, repeat=4):
                p = ring((-h, 0, s, t2), (w, x, y, v))
                a = ratio(t2, h, v, x, w)
                c = ratio(s, h, y, x, w)
                e += p * a / c
                counts["reverse"] += 1
            require(e == 1, e)

    total = F()
    ext = 0.0
    for l, x, y, w in product(states, repeat=4):
        p = ring((-h, 0, b, b + h), (l, x, y, w))
        q = (ring((0, b), (x, y)) * ring((-h, 0), (l, x)) / rho[x] *
             ring((b, b + h), (y, w)) / rho[y])
        a = ratio(r - b - 2 * h, h, l, w, y)
        c = ratio(r - b - h, h, y, l, x)
        direct = (k[r][x][x] * k[r][y][y] * k[r - b - 2 * h][w][l] /
                  (k[r - b][x][y] * k[r - h][l][x] * k[r - h][y][w]))
        require(p / q == a * c == direct, p, q, a, c)
        total += q
        ext += float(p) * log(direct)
        counts["extension"] += 1
    require(total == 1)
    t0 = r - b - 2 * h
    ell = max(1, r // 4)
    steps = 1 + (t0 - ell) // h
    budget = vs[ell] - vs[ell + steps * h] - steps * vs[r - h]
    close(budget, sum(costs[ell + j * h] for j in range(steps)))
    close(ext, costs[t0] + costs[t0 + h])
    require(-1e-11 < ext <= 2 * budget / steps + 1e-11)

    for t2 in (r - b - 2 * h, r - b - h):
        steps = list(reversed(range(t2, b - 1, -h))) + [t2 + h]
        if steps[0] > b:
            steps.insert(0, b)
            counts["pre"] += 1
        n = len(steps) - 1
        times = (0, *steps)
        ev = 0.0
        mass = F()
        for vals in product(states, repeat=len(times)):
            x, y, *rest = vals
            p = ring(times, vals)
            mass += p
            db = log(ring((0, b), (x, y)) / (rho[x] * rho[y]))
            log_t = large_t(b, x, y)
            log_end = large_t(t2 + h, x, rest[-1])
            ls, ts = [], []
            for u, v, left, right in zip(steps, steps[1:], vals[1:], rest):
                ls.append(log(ratio(u, v - u, x, left, right)))
                ts.append(large_t(r - v + u, left, right))
            close(sum(ls), log_t - log_end - sum(ts))
            v = max(0, log_t - db) + max(0, -log_end) + sum(max(0, -m) for m in ts + ls)
            require(sum(max(0, m) for m in ls) <= max(db, 0) + v + 1e-10)
            ev += float(p) * v
            counts["paths"] += 1
        require(mass == 1 and ev <= 2 + 2 * n)
    return counts


def normal(values):
    s = sum(values)
    return [F(x, s) for x in values]


def thinning():
    """Both targets need not equal the trial marginals."""
    count = 0
    for seed in range(1, 10):
        d = 11
        w = normal([seed, 2, 5])
        a = [normal([1 + ((i + j * seed) ** 2 % 13) for i in range(d)]) for j in range(3)]
        b = [normal([1 + ((3 * i + seed + j) ** 2 % 17) for i in range(d)]) for j in range(3)]
        q = [[sum(w[z] * a[z][x] * b[z][y] for z in range(3))
              for y in range(d)] for x in range(d)]
        p = [[(1 - F(1, seed + 1)) * q[x][y] + F(x == y, (seed + 1) * d)
              for y in range(d)] for x in range(d)]
        eps = sum(abs(x - y) for u, v in zip(p, q) for x, y in zip(u, v)) / 2
        px, py = list(map(sum, p)), list(map(sum, zip(*p)))
        qx, qy = list(map(sum, q)), list(map(sum, zip(*q)))
        ax = [min(F(1), x / y) for x, y in zip(px, qx)]
        by = [min(F(1), x / y) for x, y in zip(py, qy)]
        require(all(w[z] * a[z][x] * ax[x] <= px[x] for z in range(3) for x in range(d)))
        qt = [[q[x][y] * ax[x] * by[y] for y in range(d)] for x in range(d)]
        require(sum(max(p[x][y] - qt[x][y], 0) for x, y in product(range(d), repeat=2))
                <= 3 * eps)
        for e in (1, 2, 3, 4, 6, 10, 20):
            event = [(x, y) for x, y in product(range(d), repeat=2)
                     if p[x][y] > e * px[x] * py[y]]
            require(sum(qt[x][y] for x, y in event) <= F(3, e))
            require(sum(p[x][y] for x, y in event) <= 3 * eps + F(3, e))
            count += 1
    return count


def knots():
    n = 0
    bound = 0.0
    for k in (*range(1, 20), 23, 30, 48, 72):
        nodes = [(4 * j + 1) ** 2 for j in range(k)]
        coeff = [prod((F(y, y - x) for y in nodes if y != x), start=F(1)) for x in nodes]
        require(sum(map(abs, coeff)) <= 4)
        for j, c in enumerate(coeff):
            q = F(comb(2 * j, j), (4 ** j) * (4 * j + 1))
            q *= prod(F(2 * (k - i), 2 * (k + i) - 1) for i in range(1, j + 1))
            require(abs(c) == q * coeff[0], k, j)
            require(q * q * ((4 * j + 1) ** 2) * (j + 1) <= 1)
            require(sum(u * x ** j for x, u in zip(nodes, coeff)) == int(j == 0))
            n += 1
        bound = max(bound, float(sum(map(abs, coeff))))
        for w in (log(8), 3, 6):
            require((1 - sum(float(c) * exp(-w * x) for x, c in zip(nodes, coeff))) / 5 >= 0.1)
    return {"moments": n, "largest_abs_sum": round(bound, 9)}


def entropy():
    """Non-product, non-exchangeable binary tables with a latent posterior."""
    count = 0
    for m in range(1, 6):
        strings = list(product((-1, 1), repeat=m))
        labels = range(3)
        for seed in range(1, 5):
            raw = [(a, b, j, (1 + (i * 3 + k * 7 + j * seed + i * k) % 19)
                    * (1 + (seed + j) * int(a[0] == b[-1])))
                   for i, a in enumerate(strings) for k, b in enumerate(strings)
                   for j in labels]
            norm = sum(row[3] for row in raw)
            rows = [(a, b, j, x / norm) for a, b, j, x in raw]

            def ent(key):
                probs = {}
                for a, b, j, p in rows:
                    z = key(a, b, j)
                    probs[z] = probs.get(z, 0.0) + p
                return -fsum(p * log(p) for p in probs.values())

            hj = ent(lambda a, b, j: j)
            ha = ent(lambda a, b, j: a)
            hb = ent(lambda a, b, j: b)
            haj = ent(lambda a, b, j: (a, j))
            hbj = ent(lambda a, b, j: (b, j))
            c = haj + hbj - hj - ent(lambda a, b, j: (a, b, j))
            d = m * log(2) - min(ha, hb)
            cross = haj + hbj - 2 * hj
            same, dot_means, energy = 0.0, 0.0, 0.0
            for i in range(m):
                hc = ent(lambda a, b, j: (a[:i], b[:i], j))
                xa = ent(lambda a, b, j: (a[:i + 1], b[:i], j)) - hc
                xb = ent(lambda a, b, j: (a[:i], b[:i + 1], j)) - hc
                both = ent(lambda a, b, j: (a[:i + 1], b[:i + 1], j)) - hc
                cross -= xa + xb
                same += xa + xb - both
                sums = {}
                for a, b, j, p in rows:
                    z = (a[:i], b[:i], j)
                    s = sums.setdefault(z, [0.0, 0.0, 0.0])
                    s[0] += p
                    s[1] += p * a[i]
                    s[2] += p * b[i]
                dot_means += fsum(u * v / p for p, u, v in sums.values())
                energy += fsum((u * u + v * v) / p for p, u, v in sums.values()) / 2
            close(c, cross + same)
            require(min(cross, same) > -1e-10)
            dot = fsum(p * sum(x * y for x, y in zip(a, b)) for a, b, j, p in rows)
            require(abs(dot - dot_means) <= sqrt(2 * m * max(same, 0)) + 1e-9)
            require(dot_means <= energy + 1e-10)
            require(energy <= 2 * (hj + d) + cross + 1e-9)
            require(dot <= 2 * (log(3) + d) + c + sqrt(2 * m * c) + 1e-9)
            count += 1
    return count


def reset():
    """Stable evaluation using the remaining length instead of n by n matrices."""
    vals = []
    for r in (40, 80, 160, 320, 640, 960):
        b = round(2 * log(r))
        inv = 2.0 ** -r
        z = 2 - inv

        def q(s):
            v = 2.0 ** -s
            return (inv + (1 - inv) * v) * (1 + (1 - inv) / v) / z

        def ell(s):
            return q(s) * log1p((1 - inv) * 2.0 ** s) + (1 - q(s)) * log1p(-inv * 2.0 ** s)

        pair = (q(b) * (r * log(2) + log(q(b))) +
                (1 - q(b)) * log((1 - q(b)) / (1 - inv))) / r
        cost = ell(b + 2) - ell(b) - 2 * ell(1) + 2 * log(z)
        require(0 < cost < 2)
        vals.append((pair, cost))
    require(abs(vals[-1][0] - log(2) / 2) < 0.001)
    require(abs(vals[-1][1] - 1.5 * log(4 / 3)) < 0.001)
    return [round(x, 8) for x in vals[-1]]


def walsh():
    """Character sums, the negative trace and the effect of a positive floor."""
    count = 0
    for k in (2, 3, 4):
        m = 2 ** k
        points = list(product(range(m), repeat=2))

        def sign(x, y):
            return (-1) ** ((x & y).bit_count())

        for a, b in points:
            require(sum(sign(u, v) * sign(a, u) * sign(b, v) for u, v in points)
                    == m * sign(a, b))
            count += 1

    def transition(n, s):
        a = exp(-s) * cosh(s / (sqrt(n) - 1))
        b = -exp(-s) * sinh(s / (sqrt(n) - 1))
        plus = b / sqrt(n) + (1 - a - b) / n
        minus = -b / sqrt(n) + (1 - a - b) / n
        diag = a + plus
        close(diag + ((n + sqrt(n)) / 2 - 1) * plus + (n - sqrt(n)) / 2 * minus, 1)
        return diag, plus, minus

    vals = []
    for k in (4, 8, 12, 16, 20, 24):
        n = 4 ** k
        diag, plus, minus = transition(n, 1 - 1 / k ** 3)
        eta = log(plus / minus) / 2
        xi = log(diag / plus)
        neg = -min(0.0, eta / sqrt(n) + xi / n) * ((n + sqrt(n)) / 2 - 1)
        floor_term = transition(n, 1)[0] / 100000
        eta2 = log((plus + floor_term) / (minus + floor_term)) / 2
        xi2 = log((diag + floor_term) / (plus + floor_term))
        if k >= 16:
            require(xi2 / n > abs(eta2) / sqrt(n))
        vals.append(neg / sqrt(n))
    close(vals[-1], -log(1 - 2 / exp(1)) / 4, tol=0.0001)
    return {"characters": count, "negative_scaled": round(vals[-1], 8)}


def congruence():
    """Optimised signed Gram costs in a rational family of noncommuting cases."""
    count = 0
    for j in range(1, 12):
        for k in range(j + 1, j + 8):
            s = F(2 * j * k, j * j + k * k)
            t = F(k * k - j * j, j * j + k * k)
            require(s * s + t * t == 1)
            g = [[F(1), s], [s, F(1)]]
            f = [[F(1), F(0)], [F(0), F(-1)]]
            grams = [[1 / t, -s / t], [-s / t, 1 / t]]
            for sig in (-1, 1):
                part = [[(grams[i][l] + sig * f[i][l]) / 2 for l in range(2)]
                        for i in range(2)]
                require(min(part[0][0], part[1][1]) >= 0)
                require(part[0][0] * part[1][1] == part[0][1] ** 2)
            total = mm(g, grams)
            require(total[0][0] + total[1][1] == 2 * t)
            gf = mm(g, f)
            require(mm(gf, gf) == [[t * t, 0], [0, t * t]])
            require(2 * t < 2)
            count += 1
    return count


def metric():
    """Matrix negative directions are paid through the squared change, not mass."""
    count = 0
    for n in range(2, 11):
        left = normal([1 + ((i * 3 + n) % 7) for i in range(n)])
        right = normal([1 + ((i * i + n) % 5) for i in range(n)])
        psi = [(i * 2, (-1) ** i * (n - i)) for i in range(n)]

        def dist(x, y):
            return sum((a - b) ** 2 for a, b in zip(psi[x], psi[y]))

        for r in range(0, 2 * n + 1):
            fail = [sum(right[y] for y in range(n) if dist(x, y) > r * r)
                    for x in range(n)]
            e = sum(w * f for w, f in zip(left, fail))
            center = min(range(n), key=fail.__getitem__)
            require(fail[center] <= e)
            loss = F()
            for x, y in product(range(n), repeat=2):
                if dist(x, center) > 4 * r * r or dist(y, center) > r * r:
                    loss += left[x] * right[y]
                else:
                    cost = ((psi[x][0] - psi[y][0]) ** 2 +
                            (psi[x][1] + psi[y][1] - 2 * psi[center][1]) ** 2)
                    require(cost <= 9 * r * r)
                u = (psi[x][0] - psi[y][0]) ** 2
                v = (psi[x][1] - psi[y][1]) ** 2
                require(dist(x, y) == u - v + 2 * v)
            require(loss <= 3 * e)
            count += 1
    return count


def rectangles():
    """A protocol partition and a separately overlapping positive minorant."""
    xvals = range(6)
    yvals = range(5)
    p = normal([5, 1, 3, 8, 2, 7])
    q = normal([1, 2, 4, 1, 5])
    # First the left end reports parity. An odd left end asks the right for a bit.
    parts = [((0, 2, 4), tuple(yvals)), ((1, 3, 5), (0, 1)), ((1, 3, 5), (2, 3, 4))]
    k1 = [[F(1 + ((x + 1) * (y + 3) % 7), 8) for y in yvals] for x in xvals]
    k2 = [[F(2 + ((x + 1) ** 2 + y * 5) % 7, 8) for y in yvals] for x in xvals]
    d = [[F(1, 20) + sum(k1[x][z] * k2[y][z] for z in yvals)
          for y in yvals] for x in xvals]
    covered = set()
    total = F()
    for us, vs in parts:
        upper = max(d[x][y] for x, y in product(us, vs))
        for x, y in product(us, vs):
            require((x, y) not in covered)
            covered.add((x, y))
            total += p[x] * q[y] * (d[x][y] - F(1, 20)) / upper
            require(1 <= upper / d[x][y] <= 100)
    require(len(covered) == 30 and 0 < total <= 1)
    # Uniform minorant plus a residual for each individual row.
    base = F(1, 2) / max(max(row) for row in d)
    for x, y in product(xvals, yvals):
        terms = [base] + [int(j == x) * (1 / d[j][y] - base) for j in xvals]
        require(min(terms) >= 0 and sum(terms) * d[x][y] == 1)
        require(sum(v > 0 for v in terms) == 2)
    return {"parts": len(parts), "cells": len(covered)}


def midpoint():
    """Exact midpoint law and finite Gaussian cancellation, including negative modes."""
    counts = {"middle": 0, "odd_middle": 0, "posterior": 0, "gram": 0}
    for mat, r, b, h in (([[8, 1], [1, 4]], 12, 2, 1),
                         ([[7, 2], [2, 5]], 13, 2, 2),
                         ([[6, 1, 1], [1, 4, 2], [1, 2, 5]], 14, 3, 2)):
        states = range(len(mat))
        k = powers(mat, r)
        z0 = sum(k[r][i][i] for i in states)
        rho = [k[r][i][i] / z0 for i in states]
        t = r - b
        s, e = divmod(t, 2)
        for x, y, l, w in product(states, repeat=4):
            posterior = F()
            for z, zp in product(states, repeat=2):
                # The middle bridge density given X,Y times the two side bridges.
                mid = k[s][x][z] * k[e][z][zp] * k[s][zp][y] / k[t][x][y]
                left = k[h][x][l] * k[s - h][l][z] / k[s][x][z]
                right = k[h][y][w] * k[s - h][w][zp] / k[s][y][zp]
                given_bands = (k[s - h][l][z] * k[e][z][zp] *
                               k[s - h][zp][w] / k[t - 2 * h][l][w])
                posterior += given_bands
                cond = k[h][x][l] * k[t - 2 * h][l][w] * k[h][w][y] / k[t][x][y]
                require(mid * left * right == cond * given_bands)
                counts["middle"] += 1
                counts["odd_middle"] += e
            require(posterior == 1)
            counts["posterior"] += 1
        # A common rescaling of the unnormalised transfer cancels from the bridge.
        for x, y in product(states, repeat=2):
            val = 0.0
            for z, zp in product(states, repeat=2):
                prior = float(k[e][z][zp]) * sqrt(rho[z] * rho[zp])
                cx = float(k[s][x][z] / z0) / sqrt(rho[x] * rho[z])
                cy = float(k[s][y][zp] / z0) / sqrt(rho[y] * rho[zp])
                val += prior * cx * cy
            close(val, float(k[t][x][y] / (z0 * z0)) / sqrt(rho[x] * rho[y]))
    for q in (0.03, 0.4, 0.8, 0.975):
        # Log of the four-cycle transition. Uniform probability base.
        a = log((1 + q) / (1 - q)) / 2
        neg = -log(1 - q * q) / 4
        u = [(sqrt(a) * cos(pi * x / 2), sqrt(a) * cos(pi * (x - 1) / 2)) for x in range(4)]
        v = [(-1) ** x * sqrt(neg) for x in range(4)]
        g = (0.27, -0.42, 0.87)
        logs = {}
        for x, y in product(range(4), repeat=2):
            raw = log((1 + q * cos(pi * (x - y) / 2)) / 4)
            ar = sum(i * j for i, j in zip(u[x], u[y]))
            close(raw, -log(4) - neg + ar - v[x] * v[y])
            m = (u[x][0] - u[y][0], u[x][1] - u[y][1], v[x] + v[y])
            cost = sum(i * i for i in m) / 2
            close(cost, log((1 + q) / 4) - raw + v[x] ** 2 + v[y] ** 2)
            logs[x, y] = sum(i * j for i, j in zip(m, g)) - cost - raw
            counts["gram"] += 1
        for x, y in product(range(4), repeat=2):
            close(logs[x, y] + logs[0, 0], logs[x, 0] + logs[0, y])
    return counts


def paired_bits():
    """Shifted interpolation, repeated samples and signed history on paired bits."""
    moments = collisions = signed = 0
    for p in range(1, 13):
        n = p * p
        for a in (0, n // 2, n - 1):
            times = [n * (4 * j + 1) ** 2 + a for j in range(p)]
            coeff = [prod((F(t, t - u) for t in times if t != u), start=F(1))
                     for u in times]
            require(sum(map(abs, coeff)) <= 16)
            for j in range(p):
                require(sum(x * t ** j for x, t in zip(coeff, times)) == int(j == 0))
                moments += 1
    for p in range(1, 5):
        for sample in product(range(3), repeat=2 * p):
            repeats = len(sample) - len(set(sample))
            unique = sum(sample.count(x) == 1 for x in set(sample))
            require(unique >= 2 * p - 2 * repeats)
            if 2 * repeats < p:
                require(unique >= p)
            collisions += 1
    for m in range(2, 8):
        for denom in (5, 11, 29):
            rows = []
            for bits in product((-1, 1), repeat=m):
                t = [F((1 + i % 3) * (-1 if i and bits[i - 1] > 0 else 1), denom)
                     for i in range(m)]
                mass = prod((1 + x * y) / 2 for x, y in zip(bits, t))
                score = sum((1 if y >= 0 else -1) * x for x, y in zip(bits, t))
                pred = sum(map(abs, t))
                ell = log(mass * 2 ** m)
                require(ell <= sum(x * y for x, y in zip(bits, t)) + 1e-12)
                rows.append((mass, score, pred, ell))
            require(sum(row[0] for row in rows) == 1)
            require(sum(v * (s - e) for v, s, e, _ in rows) == 0)
            require(sum(v * (s - e) ** 2 for v, s, e, _ in rows) <= m)
            require(sum(float(v) * ell for v, _, _, ell in rows) <=
                    float(F(3, denom) * sum(v * s for v, s, _, _ in rows)) + 1e-12)
            signed += len(rows)
    return dict(moments=moments, collisions=collisions, signed=signed)


def projection():
    """An equality bond is invisible to every singleton even on a finite ring."""
    count = 0
    for n in (2, 3, 5, 7):
        mat = [[F(1, 2 * n) + F(i == j, 2) for i in range(n)] for j in range(n)]
        for r in (5, 8, 11):
            k = powers(mat, r)
            z = sum(k[r][i][i] for i in range(n))
            c = mat[0][0]
            q = c * sum(k[r - 1][i][i] for i in range(n)) / z
            d = F(n - 1, 2 ** r)
            for t in range(1, r):
                for x in range(n):
                    left = sum(k[t][x][i] * c * k[r - t - 1][i][x] for i in range(n))
                    require(left / k[r][x][x] == q)
                    count += 1
                both = sum(c * k[t - 1][i][j] * c * k[r - 1 - t][j][i]
                           for i, j in product(range(n), repeat=2)) / z
                require(both - q * q == c * c * d / (1 + d) ** 2)
    return count


def gaussian():
    """Fourier check for the massive active branch of the four-axis example."""
    count = 0
    for n in (4, 6, 10, 16, 28):
        for mass in (0.075, 0.4, 1.1, 2.4):
            e = acosh(1 + mass * mass / 2)
            ev = [mass * mass + 2 - 2 * cos(2 * pi * j / n) for j in range(n)]
            close(fsum(log(v) for v in ev), n * e + 2 * log1p(-exp(-n * e)))
            for t in range(n):
                cov = fsum(cos(2 * pi * t * j / n) / v for j, v in enumerate(ev)) / n
                closed = (exp(-t * e) + exp(-(n - t) * e)) / (2 * sinh(e) * (1 - exp(-n * e)))
                close(cov, closed)
                count += 1
    return count


def main():
    totals = {}
    for mat, r, b, h in (
        ([[7, 2], [2, 4]], 12, 2, 2),
        ([[5, 3], [3, 8]], 13, 2, 2),
        ([[8, 1, 3], [1, 5, 1], [3, 1, 9]], 13, 2, 3),
        ([[9, 1, 1], [1, 4, 2], [1, 2, 6]], 15, 3, 3),
    ):
        for key, count in bridge(mat, r, b, h).items():
            totals[key] = totals.get(key, 0) + count
    require(totals["pre"] > 0)
    result = dict(bridge=totals, thinning=thinning(), knots=knots(), entropy=entropy(),
                  reset=reset(), gaussian=gaussian(), projection=projection(), paired=paired_bits(),
                  midpoint=midpoint(), walsh=walsh(), rectangles=rectangles(),
                  metric=metric(), congruence=congruence())
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
