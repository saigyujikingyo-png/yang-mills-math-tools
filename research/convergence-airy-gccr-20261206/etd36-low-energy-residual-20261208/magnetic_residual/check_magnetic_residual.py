#!/usr/bin/env python3
"""Finite exact and continuous controls for MR1--MR5, not a 4D certificate."""
import hashlib
import itertools
import json
import math
import platform
from collections import defaultdict, deque
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy
from scipy import special
import sympy as sy

COUNTS = defaultdict(int)
REPORT = {}
RNG = np.random.default_rng(20261209)


def check(ok, kind, label):
    COUNTS[kind] += 1
    if not bool(ok):
        raise AssertionError(f"{kind}: {label}")


def psd_exact(mat, label):
    check(mat == mat.T, "exact", label + ": symmetry")
    for size in range(1, mat.rows + 1):
        for ix in itertools.combinations(range(mat.rows), size):
            check(mat.extract(ix, ix).det() >= 0, "exact", label + ": principal minor")


def gx(u, tau, x):
    ident = sy.eye(u.rows)
    return x * u * ((x - tau) * ident + u).inv()


def mr1_exact():
    cases = 0
    for tau in [sy.Rational(3, 7), sy.Rational(1), sy.Rational(5, 2)]:
        rotation = sy.Matrix([[sy.Rational(3, 5), -sy.Rational(4, 5)],
                              [sy.Rational(4, 5), sy.Rational(3, 5)]])
        u = rotation * sy.diag(tau * sy.Rational(9, 25),
                               tau * sy.Rational(16, 25)) * rotation.T
        c = tau * sy.Rational(12, 25) * sy.eye(2)
        d = tau * sy.eye(2) - u
        e = u.row_join(c).col_join(c.row_join(d))
        check(e * e == tau * e, "exact", "MR1 sharp dilation")
        f0 = sy.Matrix([[2, sy.Rational(1, 3)], [sy.Rational(1, 3), sy.Rational(3, 2)]])
        check(f0 * u != u * f0, "exact", "MR1 noncommuting retained blocks")
        for x in [tau + sy.Rational(1, 7), 2 * tau + sy.Rational(3, 4)]:
            actual = c.T * (x * sy.eye(2) - d).inv() * c
            envelope = gx(u, tau, x) - u
            check(actual == envelope, "exact", "MR1 sharp resolvent equality")
            cases += 1
    for _ in range(28):
        ints = RNG.integers(-3, 4, size=(4, 4))
        b = sy.Matrix(ints.tolist())
        tau = sy.Rational(int(RNG.integers(1, 6)), 3)
        e = tau * b * b.T / (1 + sum(int(z) ** 2 for z in ints.flat))
        u, c, d = e[:2, :2], e[2:, :2], e[2:, 2:]
        x = tau + sy.Rational(2, 7)
        actual = c.T * (x * sy.eye(2) - d).inv() * c
        psd_exact(gx(u, tau, x) - u - actual, "MR1 general positive residual")
        v = sy.Matrix([sy.Rational(2, 3), sy.Rational(-1, 4)])
        upper = u + v * v.T
        psd_exact(gx(upper, tau, x) - gx(u, tau, x), "MR1 monotone upper certificate")
        cases += 1
    REPORT["MR1_exact_operator_cases"] = cases


def char_mul(p, q):
    out = defaultdict(F)
    for a, av in p.items():
        for b, bv in q.items():
            for c in range(abs(a - b), a + b + 1, 2):
                out[c] += av * bv
    return dict(out)


def char_series(beta, degree):
    total, term = defaultdict(F), {0: F(1)}
    out = []
    base = {0: beta, 1: beta / 2}
    for j in range(degree + 1):
        if j:
            term = {n: z / j for n, z in char_mul(term, base).items()}
        for n, z in term.items():
            total[n] += z
        out.append(dict(total))
    return out


def dsub(p, q):
    keys = set(p) | set(q)
    return {k: p.get(k, F(0)) - q.get(k, F(0)) for k in keys
            if p.get(k, F(0)) != q.get(k, F(0))}


def tensor(factors):
    out = {(): F(1)}
    for factor in factors:
        out = {key + (n,): z * t for key, z in out.items() for n, t in factor.items()}
    return out


def dsum(terms):
    out = defaultdict(F)
    for term in terms:
        for k, z in term.items():
            out[k] += z
    return {k: z for k, z in out.items() if z}


def tail(j, z):
    if z == 0:
        return mp.mpf(0)
    return z ** (j + 1) / mp.factorial(j + 1) * mp.hyp1f1(1, j + 2, z)


def mr2():
    exact_cases = 0
    for beta in [F(1, 3), F(2)]:
        ps = char_series(beta, 6)
        for j, r, s in [(0, 1, 2), (1, 2, 4), (2, 3, 5)]:
            full, pj = ps[6], ps[j]
            residual = dsub(tensor([full] * 3), tensor([pj] * 3))
            first = dsum(tensor([pj] * i + [dsub(full, pj)] + [full] * (2 - i))
                         for i in range(3))
            approx = dsum(tensor([pj] * i + [dsub(ps[j + r], pj)] + [ps[s]] * (2 - i))
                          for i in range(3))
            check(residual == first, "exact", "MR2 first omitted edge identity")
            check(all(z >= 0 for z in approx.values()), "exact", "MR2 positive approximate characters")
            check(all(z >= 0 for z in dsub(residual, approx).values()), "exact", "MR2 positive residual characters")
            exact_cases += 1
    mp.mp.dps = 90
    continuous_cases = 0
    worst_lower_slack = mp.inf
    for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf(4), mp.mpf(16)]:
        zmax = 2 * beta
        for j in [0, 3, 10]:
            for r in [1, 2, 6]:
                eta = tail(j + r, zmax) / tail(j, zmax)
                previous = mp.mpf(-1)
                for fraction in [mp.mpf(0), mp.mpf('.01'), mp.mpf('.2'), mp.mpf('.7'), mp.mpf(1)]:
                    z = zmax * fraction
                    ratio = tail(j + r, z) / tail(j, z) if z else mp.mpf(0)
                    check(ratio >= previous - mp.mpf('1e-80'), "high_precision", "MR2 monotone conditional tail")
                    check(ratio <= eta + mp.mpf('1e-80'), "high_precision", "MR2 endpoint envelope")
                    previous = ratio
                    continuous_cases += 1
                s = int(mp.ceil(zmax)) + 8
                delta = mp.exp(-zmax) * tail(s, zmax)
                kappa = (1 - eta) * (1 - delta) ** 2
                for fractions in [(0, .2, 1), (.1, .7, .9), (1, 1, 1), (0, 0, 0)]:
                    zs = [zmax * mp.mpf(str(t)) for t in fractions]
                    pj = [mp.exp(z) - tail(j, z) for z in zs]
                    rem = sum(mp.fprod(pj[:i]) * tail(j, zs[i]) * mp.exp(sum(zs[i + 1:]))
                              for i in range(3))
                    approx = sum(mp.fprod(pj[:i]) * (tail(j, zs[i]) - tail(j + r, zs[i]))
                                 * mp.fprod(mp.exp(z) - tail(s, z) for z in zs[i + 1:])
                                 for i in range(3))
                    check(approx <= rem + mp.mpf('1e-65'), "high_precision", "MR2 upper product envelope")
                    check(approx >= kappa * rem - mp.mpf('1e-65'), "high_precision", "MR2 lower product envelope")
                    if rem:
                        worst_lower_slack = min(worst_lower_slack, approx / rem - kappa)
    REPORT["MR2"] = {"exact_character_cases": exact_cases,
                     "conditional_tail_points": continuous_cases,
                     "minimum_relative_lower_slack": str(worst_lower_slack)}


def mr1_continuous():
    records = []
    for beta in [1, 2, 4, 8]:
        for magnetic in [.5, 2.0]:
            ell, j, nmax = 4, 2 * beta + 8, 110
            ps = char_series(F(beta), j)[j]
            fzero = 2 * special.iv(1, beta) / beta
            cut = np.array([float(ps.get(n, 0)) * math.exp(-beta) / fzero / (n + 1)
                            for n in range(j + 1)]) ** ell
            coeff = np.array([special.ive(n + 1, beta) / special.ive(1, beta)
                              for n in range(nmax + 1)]) ** ell
            delta = special.gammainc(j + 1, 2 * beta)
            kappa = (1 - delta) ** ell
            spectra = []
            for nodes in [72, 96]:
                angles = np.arange(1, nodes + 1) * np.pi / (nodes + 1)
                xs = np.cos(angles)
                weights = 2 * np.sin(angles) ** 2 / (nodes + 1)
                chars = np.zeros((nodes, nmax + 1))
                chars[:, 0], chars[:, 1] = 1, 2 * xs
                for n in range(2, nmax + 1):
                    chars[:, n] = 2 * xs * chars[:, n - 1] - chars[:, n - 2]
                multiplier = np.sqrt(weights) * np.exp(magnetic * xs / 2)
                features = multiplier[:, None] * chars
                actual = (features * coeff) @ features.T
                v = features[:, :j + 1] * np.sqrt(cut)
                finite = v @ v.T
                residual = actual - finite
                small_gram = v.T @ v
                ftop = np.linalg.eigvalsh(small_gram)[-1]
                tau = (1 - kappa) / kappa * ftop
                threshold = .75 * ftop
                q, _ = np.linalg.qr(v, mode='complete')
                p, complement = q[:, :j + 1], q[:, j + 1:]
                u = p.T @ residual @ p
                c = complement.T @ residual @ p
                d = complement.T @ residual @ complement
                retained = p.T @ finite @ p
                rhs = u @ (tau * np.eye(j + 1) - u) @ np.linalg.inv((threshold - tau) * np.eye(j + 1) + u)
                schur = c.T @ np.linalg.solve(threshold * np.eye(d.shape[0]) - d, c)
                check(threshold > tau, "quadrature", "MR1 actual magnetic threshold domain")
                check(np.linalg.eigvalsh(residual).min() >= -2e-12, "quadrature", "MR1 continuous positive remainder")
                check(np.linalg.eigvalsh(residual).max() <= tau + 2e-12, "quadrature", "MR1 relative tau")
                check(np.linalg.eigvalsh((rhs - schur + (rhs - schur).T) / 2).min() >= -3e-12,
                      "quadrature", "MR1 continuous Schur domination")
                majorant = retained + u + rhs - threshold * np.eye(j + 1)
                index = int(np.count_nonzero(np.linalg.eigvalsh(majorant) > 1e-10))
                eigenvalues = np.linalg.eigvalsh(actual)[::-1]
                check(index <= 1, "quadrature", "MR1 finite inertia acceptance")
                check(eigenvalues[1] <= threshold + 2e-12, "quadrature", "MR1 complete discrete-kernel second mode")
                spectra.append(eigenvalues[:4])
            convergence = float(np.max(np.abs(spectra[0] - spectra[1])))
            check(convergence < 2e-11, "quadrature", "MR1 Haar quadrature resolution")
            next_n = nmax + 1
            cnext = mp.besseli(next_n + 1, beta) / mp.besseli(1, beta)
            ratio = (mp.mpf(next_n + 2) / (next_n + 1)) ** 2 * (mp.mpf(beta) / (2 * (next_n + 2))) ** ell
            tail_bound = (next_n + 1) ** 2 * cnext ** ell / (1 - ratio)
            check(tail_bound > 0 and tail_bound < mp.mpf('1e-300'), "high_precision",
                  "MR1 nonzero omitted-character tail enclosure formula")
            records.append({"beta": beta, "magnetic": magnetic, "cut_degree": j,
                            "tau_over_ftop": float(tau / ftop),
                            "threshold_over_ftop": .75,
                            "second_over_top": float(spectra[-1][1] / spectra[-1][0]),
                            "quadrature_change": convergence,
                            "omitted_character_diagonal_high_precision_bound": mp.nstr(tail_bound, 18)})
    REPORT["MR1_continuous_single_plaquette_controls"] = records


def cycle_space(vertices, edges):
    out = []
    for mask in range(1 << len(edges)):
        boundary = [0] * vertices
        for i, (a, b) in enumerate(edges):
            if mask >> i & 1:
                boundary[a] ^= 1
                boundary[b] ^= 1
        if not any(boundary):
            out.append(mask)
    return out


def cycle_rank(vertices, edges, subset):
    parent = list(range(vertices))
    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v
    b = 0
    for e in subset:
        a, z = map(root, edges[e])
        if a == z:
            b += 1
        else:
            parent[z] = a
    return b


def sign(mask, config):
    return -1 if (mask & config).bit_count() & 1 else 1


def mr3_exact():
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
    flows = cycle_space(4, edges)
    amplitude = [F(3, 5) ** q.bit_count() for q in flows]
    h = F(34, 25)
    def gram(w, magnetic=False):
        configs = [z for z in range(32) if not (z & w)]
        data = []
        for p, ap in zip(flows, amplitude):
            row = []
            for q, aq in zip(flows, amplitude):
                val = F(0)
                for z in configs:
                    m = 1 + F(1, 4) * sign(flows[1], z) + F(1, 5) * sign(flows[2], z)
                    val += sign(p ^ q, z) * (m * m if magnetic else 1)
                row.append(ap * aq * val / len(configs))
            data.append(row)
        return sy.Matrix(data)
    original_magnetic = gram(0, True)
    forests = 0
    for w in range(32):
        subset = [e for e in range(5) if w >> e & 1]
        b = cycle_rank(4, edges, subset)
        psd_exact(sy.Rational(h ** b) * sy.eye(len(flows)) - gram(w), "MR3 physical cycle-rank pin bound")
        if b == 0:
            check(gram(w, True) == original_magnetic, "exact", "MR3 actual weighted forest Gram identity")
            forests += 1
    REPORT["MR3_exact_Z2_graph_control"] = {"pin_subsets": 32, "forest_subsets": forests,
                                           "physical_cycle_modes": len(flows)}


def bit_rank(vectors):
    basis = {}
    for z in vectors:
        while z:
            pivot = z.bit_length() - 1
            if pivot in basis:
                z ^= basis[pivot]
            else:
                basis[pivot] = z
                break
    return len(basis)


def mr4_geometry():
    size = 4
    vertices = list(itertools.product(range(size), repeat=3))
    ix = {v: i for i, v in enumerate(vertices)}
    edges, edge_index, wraps = [], {}, []
    for v in vertices:
        for axis in range(3):
            other = list(v)
            other[axis] = (other[axis] + 1) % size
            edge_index[v, axis] = len(edges)
            edges.append((ix[v], ix[tuple(other)]))
            wraps.append((1 << axis) if v[axis] == size - 1 else 0)
    faces = []
    for v in vertices:
        for a, b in itertools.combinations(range(3), 2):
            va, vb = list(v), list(v)
            va[a], vb[b] = (va[a] + 1) % size, (vb[b] + 1) % size
            faces.append([edge_index[v, a], edge_index[tuple(va), b],
                          edge_index[tuple(vb), a], edge_index[v, b]])
    loops = []
    for axis in range(3):
        path = []
        for t in range(size):
            v = [0, 0, 0]
            v[axis] = t
            path.append(edge_index[tuple(v), axis])
        loops.append(path)
    subsets = [[], faces[0], loops[0], loops[0] + loops[1], sum(loops, []), list(range(len(edges)))]
    for count in [1, 3, 7, 15, 30, 60, 120]:
        for _ in range(3):
            subsets.append(sorted(RNG.choice(len(edges), count, replace=False).tolist()))
    ranks = []
    for subset in subsets:
        subset = sorted(set(subset))
        parent = list(range(len(vertices)))
        def root(v):
            while parent[v] != v:
                v = parent[v]
            return v
        forest, chords = [], []
        for e in subset:
            a, b = map(root, edges[e])
            if a == b:
                chords.append(e)
            else:
                parent[b] = a
                forest.append(e)
        adjacency = [[] for _ in vertices]
        for e in forest:
            a, b = edges[e]
            adjacency[a].append((b, e))
            adjacency[b].append((a, e))
        etas, image = [], []
        for h in range(8):
            omega = [(h & z).bit_count() % 2 for z in wraps]
            vertex_sign = [None] * len(vertices)
            for start in range(len(vertices)):
                if vertex_sign[start] is not None:
                    continue
                vertex_sign[start] = 0
                queue = deque([start])
                while queue:
                    a = queue.popleft()
                    for b, e in adjacency[a]:
                        if vertex_sign[b] is None:
                            vertex_sign[b] = vertex_sign[a] ^ omega[e]
                            queue.append(b)
            eta = [omega[e] ^ vertex_sign[a] ^ vertex_sign[b] for e, (a, b) in enumerate(edges)]
            check(all(eta[e] == 0 for e in forest), "geometry_exact", "MR4 forest compensation")
            check(all(sum(eta[e] for e in face) % 2 == 0 for face in faces),
                  "geometry_exact", "MR4 compensated center flatness")
            image.append(sum(eta[e] << i for i, e in enumerate(chords)))
            etas.append(eta)
        rank = bit_rank(image)
        check(len(set(image)) == 2 ** rank, "geometry_exact", "MR4 minimal central fiber orbit")
        check(image.count(0) == 2 ** (3 - rank), "geometry_exact", "MR4 center stabilizer size")
        check(rank <= min(3, len(chords)), "geometry_exact", "MR4 winding versus cycle rank")
        for h, g in itertools.product(range(8), repeat=2):
            check(all(x ^ y == z for x, y, z in zip(etas[h], etas[g], etas[h ^ g])),
                  "geometry_exact", "MR4 exact compensated group action")
        ranks.append({"pinned_edges": len(subset), "cycle_rank": len(chords), "center_image_rank": rank})
    # All eight normalized orbit sectors in a positive exact finite control.
    q = [F(1, 3), F(2, 5), F(3, 7)]
    kernel = sy.Matrix([[math.prod(1 + q[i] * (-1 if ((x ^ y) >> i & 1) else 1)
                                        for i in range(3)) / 8 for y in range(8)] for x in range(8)])
    for chi in range(8):
        v = sy.Matrix([sign(chi, x) for x in range(8)])
        eigenvalue = math.prod(q[i] for i in range(3) if chi >> i & 1)
        check(kernel * v == eigenvalue * v, "exact", "MR4 full orbit character eigenvalue")
    REPORT["MR4_torus_geometry"] = {"periods": [4, 4, 4], "pin_graphs": ranks,
                                  "orbit_control_sectors": 8}


def f0_mp(z):
    return 2 * mp.besseli(1, z) / z if z else mp.mpf(1)


def mr5_continuous():
    mp.mp.dps = 130
    records = []
    for beta in [1, 8, 32, 128]:
        b = mp.mpf(beta)
        # Positive radial Haar integrals for the actual four-fold convolution.
        diag = (2 / mp.pi) * mp.quad(lambda t: mp.sin(t) ** 2 * f0_mp(2 * b * mp.cos(t / 2)) ** 2,
                                    [0, mp.pi / 2, mp.pi])
        cross = (2 / mp.pi) * mp.quad(lambda t: mp.sin(t) ** 2
                                     * f0_mp(2 * b * mp.cos(t / 2))
                                     * f0_mp(2 * b * mp.sin(t / 2)),
                                     [0, mp.pi / 2, mp.pi])
        pin_gap = 2 * cross / (diag + cross)
        c1 = mp.besseli(2, b) / mp.besseli(1, b)
        original_gap = 1 - c1 ** 4
        limit_bound = 2 * mp.exp(mp.mpf('.5')) * (3 * mp.pi ** 3 * 4 ** 3 * b ** mp.mpf('1.5') / 8) ** 3 * mp.exp(-b / 2)
        check(pin_gap <= min(1, limit_bound) + mp.mpf('1e-100'), "high_precision", "MR5 nonasymptotic cycle bound")
        terms = []
        n = 0
        while True:
            cn = mp.besseli(n + 1, b) / mp.besseli(1, b)
            term = (n + 1) ** 2 * cn ** 4
            terms.append(term)
            if n > 2 * beta and term < mp.mpf('1e-115'):
                break
            n += 1
        series_diag = mp.fsum(terms)
        series_cross = mp.fsum((-1) ** n * z for n, z in enumerate(terms))
        normalized_diag = diag / f0_mp(b) ** 4
        normalized_cross = cross / f0_mp(b) ** 4
        diag_error = abs(series_diag / normalized_diag - 1)
        cross_error = abs(series_cross / normalized_cross - 1)
        check(diag_error < mp.mpf('1e-100'), "high_precision", "MR5 positive Haar versus character diagonal")
        check(cross_error < mp.mpf('1e-40'), "high_precision", "MR5 positive Haar versus alternating center kernel")
        # Separate two-edge exact formula and actual Haar integral.
        two_diag = (2 / mp.pi) * mp.quad(lambda t: mp.sin(t) ** 2 * mp.exp(2 * b * mp.cos(t)),
                                        [0, mp.pi / 2, mp.pi])
        check(abs(two_diag / f0_mp(2 * b) - 1) < mp.mpf('1e-100'), "high_precision", "MR5 two-edge Haar identity")
        records.append({"beta": beta, "ell": 4,
                        "original_gap": mp.nstr(original_gap, 22),
                        "center_complete_pin_gap": mp.nstr(pin_gap, 22),
                        "pin_over_original_gap": mp.nstr(pin_gap / original_gap, 22),
                        "proved_upper_bound": mp.nstr(min(1, limit_bound), 22),
                        "character_terms": len(terms),
                        "relative_diagonal_error": mp.nstr(diag_error, 8),
                        "relative_center_kernel_error": mp.nstr(cross_error, 8)})
    b = mp.mpf(10000)
    c1 = mp.besseli(2, b) / mp.besseli(1, b)
    check(abs(b * (1 - c1) - mp.mpf('1.5')) < mp.mpf('.001'), "high_precision", "MR5 endpoint asymptotic control")
    REPORT["MR5_continuous_Wilson_cycle"] = records


def main():
    mr1_exact()
    mr2()
    mr1_continuous()
    mr3_exact()
    mr4_geometry()
    mr5_continuous()
    REPORT["status"] = "PASS"
    REPORT["scope"] = {
        "exact": "Rational matrix/character and F2 geometry controls only",
        "continuous": "SU2 single-plaquette and cycle Haar quadratures; not interval enclosures",
        "not_claimed": ["4D interacting Wilson sampler", "continuum gap", "Lean proof", "external model review"]}
    REPORT["assertion_counts"] = dict(COUNTS)
    REPORT["versions"] = {"python": platform.python_version(), "numpy": np.__version__,
                          "scipy": scipy.__version__, "sympy": sy.__version__, "mpmath": mp.__version__}
    REPORT["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    text = json.dumps(REPORT, indent=2, sort_keys=True)
    Path(__file__).with_name('CHECK-RESULTS.json').write_text(text + '\n')
    print(text)


if __name__ == '__main__':
    main()
