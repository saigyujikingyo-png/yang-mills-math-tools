"""Offline finite checks for EC1–71. No Wilson samples or external calls."""
import argparse
from fractions import Fraction
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Cached Mathlib is required for --lean")
    source = HERE / "Audit.lean"
    out = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(out.stdout, end="")
    out.check_returncode()
    axioms = dict(re.findall(
        r"'Echo174\.(\w+)' depends on axioms: \[([^\]]+)\]", out.stdout))
    for name in re.findall(r"'Echo174\.(\w+)' does not depend on any axioms", out.stdout):
        axioms[name] = ""
    statements = re.findall(r"^theorem (\w+)", source.read_text(), re.M)
    assert len(axioms) == len(statements) == 19 and set(axioms) == set(statements)
    assert all(not s or set(s.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for s in axioms.values())


def geometry():
    runs = 0
    for eta in (Fraction(1, 4), Fraction(2, 5), Fraction(4, 5)):
        for depth in (1, 3, 9):
            r = math.ceil(4 * (depth + 2) / eta)
            q = math.ceil((depth + 2) / eta) + 1
            n = math.ceil((2 * depth + 4) / eta) + 1
            m = 8 * (q + r + 1)
            assert eta * (n - 1) >= 2 * depth + 4
            assert eta * (q - 1) >= depth
            assert 5 * eta * (m // 2 - 1) >= 48 * (depth + 2)
            assert 3 * eta * (m - 1) >= 16 * (depth + 2)
            for residue in (0, 8, 104, 64 * m * n - 8):
                size = 64 * m * n * 11 + residue
                b = size // (64 * m * n)
                total = 16 * m * n
                half_arc = size // 2 - 2 * total * b
                assert 0 <= 2 * half_arc < 64 * m * n
                inner = (size + 6 * m - 1) // (6 * m)
                outer = size // (4 * m)
                assert 4 * n * b < inner < outer
                for h in (0, 1, m // 2 - 1, m - 1, m // 4):
                    center = h * size // m
                    assert (h + m // 2) * size // m - center == size // 2
                    for offset in range(1, m // 2 + 1):
                        sep = (h + offset) * size // m - center
                        assert sep > 2 * outer
                        if offset <= q + r:
                            assert sep + outer < size // 4
                        added = 16 * n * (m // 2 - offset)
                        assert abs(sep + added * 4 * b - size // 2) <= 32 * m * n + 1
                        runs += 1
    print("EC5–9, EC16, EC29, EC43  integer gaps and both half arcs", runs)
    small = 0
    for size in range(4096, 4096+256*11, 8):
        b = size // 256
        i = (size+30)//31
        o = size//29
        assert 8*b < i < o and 0 <= size//2 - 128*b < 128
        for h in range(14):
            center = h*size//14
            assert (h+7)*size//14 - center == size//2
            assert (h+1)*size//14 - center > 2*o
            for side in (-1, 1):
                far = abs((h+3*side)*size//14 - center)
                assert far + o < size//4
                small += 1
    print("EC66  64 cells, both directions and integer remainders", small)


def powm(a, n):
    return np.linalg.matrix_power(a, n)


def exact_paths():
    """Independent integer enumeration of the read slices on a closed circle."""
    n, cells, source = 3, 4, 1
    p = np.ones((n, n), dtype=object) + 7 * np.eye(n, dtype=object)
    two = p @ p
    marks = np.minimum.outer(np.arange(n), np.arange(n))
    h = [p @ (two * (marks == j)) @ p for j in range(n)]
    assert np.array_equal(sum(h), powm(p, 4))
    count = 0
    for rem in (0, 1, 4):
        seam = powm(p, 2 + 2 * rem)
        total = 0
        table = [[0, 0, 0, 0] for _ in range(n)]
        for state in product(range(n), repeat=2 * cells):
            # The additional gap is at the antipode, between cells 1 and 2.
            w = 1
            for i, label in enumerate(state):
                kernel = seam if i == cells - 1 else two
                w *= kernel[label, state[(i + 1) % len(state)]]
            total += w
            count += 1
            a, b, c, d = [min(state[i:i+2]) for i in range(0, 8, 2)]
            if a == d:
                table[a][0] += w
                table[a][1] += w * (b == a)
                table[a][2] += w * (c == a)
                table[a][3] += w * (b == c == a)
        assert total == np.trace(powm(p, 4 * cells + 2 * rem))
        for j, (t, u, left, v) in enumerate(table):
            short = powm(h[j], source) @ powm(p, 2 * cells + rem - 4 * source)
            long = powm(h[j], cells // 2) @ powm(p, rem)
            assert t == np.sum(short * short)
            assert u == left == np.sum(short * long)
            assert v == np.sum(long * long)
            assert t * v >= u * u
            cov = Fraction(v, t) - Fraction(u, t) ** 2
            assert cov == Fraction(t - 2 * u + v, t) - (1 - Fraction(u, t)) ** 2
            assert Fraction(t) - Fraction(u * u, v) == t * cov / Fraction(v, t)
    print("EC43–45  exact integer path weights, including seams", count)


def binary_kl(q, c):
    if q == 0 or q == 1:
        assert abs(c) < 1e-13
        return 0.
    ref = (q*q, q*(1-q), q*(1-q), (1-q)**2)
    deltas = (c, -c, -c, c)
    return math.fsum((a + b) * math.log1p(b / a)
                     for a, b in zip(ref, deltas) if a + b > 0)


def entropy():
    count = 0
    for q in [i / 97 for i in range(1, 97)] + [10.**(-i) for i in range(1, 13)]:
        for f in [0., 1e-5, .01, .2, .4, .6, .9, .999, 1.]:
            c = f * q * (1 - q)
            value = binary_kl(q, c)
            bound = .5 * c * math.log1p(c / (q * q))
            assert value + 1e-14 >= bound
            count += 1
    # EC48–49, EC71 on a mixture of distinct binary rows.  The centering
    # probabilities and covariance need not agree from one row to the next.
    for size in (19, 113, 4001, 100003):
        rows = [(j / size, (j / size) * (1 - j / size) / (j+1))
                for j in range(1, 8)]
        info = math.fsum(binary_kl(q, c) for q, c in rows) / 7
        avg = math.fsum(c for _, c in rows) / 7
        base = math.fsum(q*q for q, _ in rows) / 7
        assert info >= (avg+base) * math.log1p(avg/base)-avg - 1e-14
        u = size * avg
        for factor in (.125, .75, 1.):
            z = factor * u
            assert info >= .5*z/size * math.log1p(size*z/49) - 1e-14
    print("EC47–50, EC71  conditional entropy bounds and mixed rows", count)


def finite_transfers():
    # EC66, with zero remainder. EC16 is checked separately by geometry().
    k, ncell = 64, 2
    d = 1. / k
    gap = .5 - 2 * ncell * d
    t = .5 - ncell * d
    for family in ("refresh", "pair", "weak"):
        for n in (8, 16, 32, 64, 96):
            ident = np.eye(n)
            pi = np.ones((n, n)) / n
            swap = ident[np.arange(n) ^ 1]
            rate = 1 / math.sqrt(math.log(n)) if family == "weak" else 1.

            def w(time):
                if family == "pair":
                    a = time / math.sqrt(n)
                    return (math.cosh(a) * ident + math.sinh(a) * swap
                            + math.exp(a) * math.expm1(time / n**4) * pi)
                return ident + math.expm1(rate * time) * pi

            mark = np.minimum.outer(np.arange(n), np.arange(n))
            outer = w(d / 4)
            middle = w(d / 2)
            hs = [outer @ ((mark == j) * middle) @ outer for j in range(n)]
            assert np.allclose(sum(hs), w(d), rtol=1e-12, atol=1e-13)
            blocks = [powm(h, 2 * ncell) for h in hs]
            total = sum(blocks)
            assert (w(2 * ncell * d) - total).min() > -1e-11
            z = np.trace(w(1))
            x = z**2 / np.trace(w(2))
            assert abs(x - n) < 4
            assert 0 <= x * (z * np.trace(w(3)) / np.trace(w(2))**2 - 1) < 15
            info = 0.
            variance = 0.
            coherent = 0.
            centered = np.zeros_like(ident)
            for j, h in enumerate(hs):
                ev, vec = np.linalg.eigh(h)
                f = np.abs(vec[:, -1])
                assert ev[-1] > .5 and np.linalg.norm(h @ f - ev[-1] * f) < 1e-10
                centered += np.outer(f, f)
                short = powm(h, ncell) @ w(t)
                long = powm(h, k // 2)
                t0, u0, v0 = (np.sum(short * short), np.sum(short * long),
                              np.sum(long * long))
                assert abs(t0 - np.trace(blocks[j] @ w(2*t))) < 2e-11
                q = 1 - u0 / t0
                c = v0 / t0 - (u0 / t0)**2
                assert c > 0 and q > 0 and c <= q*(1-q) + 1e-12
                info += (t0 / z) * binary_kl(q, c)
                temp = w(.5) @ f
                var = np.linalg.norm(temp - (f @ temp) * f)**2
                variance += var
                assert .2 < c / var < 2
                row = np.trace(blocks[j] @ w(gap) @ (total - blocks[j]) @ w(gap))
                assert .1 < row / var < 2
                coherent += row
                # EC34 has a positive expansion into constant words.
                y = w(gap) @ f
                one = np.linalg.norm(powm(w(d)-h, ncell) @ y)**2
                same = y @ (total-blocks[j]) @ y
                assert one + 4e-12 >= same
                # EC67–68. Use the exact mixed event to bound the scalar
                # projection, independently of the sign of the insertion.
                absent = w(2*ncell*d)-blocks[j]
                leftover = np.sum(ev[:-1]**4)
                assert leftover <= 16 * np.sum((ev**2-ev)**2)**2 + 2e-12
                event = np.trace(blocks[j] @ w(gap) @ absent @ w(gap))
                main = ev[-1]**4 * (y @ absent @ y)
                assert event >= -1e-12
                assert abs(event-main) <= leftover * np.linalg.norm(
                    w(gap) @ absent @ w(gap)) + 1e-11
                assert np.linalg.norm(absent @ f) <= 10*(1/n+math.sqrt(var))
            thermal = (np.trace(w(1+d/2))
                       - np.trace(w(.5+d/2))**2 / np.trace(w(d/2)))
            assert 0 < variance <= 6 * thermal
            assert np.linalg.eigvalsh(8*w(d/2)-centered).min() > 0
            factor = rate**2 if family == "weak" else 1.
            scaled = info * x / (math.log(x) * factor)
            assert .02 < scaled < 3
            assert .01 < coherent / factor < 3
            if n == 96:
                print("EC17–23, EC26, EC34, EC46–51", family,
                      "n", n, "X*I/log(X)", round(info*x/math.log(x), 6),
                      "sum variance", round(variance, 6),
                      "opposite", round(coherent, 6))



def rank_and_graph():
    # Synthetic PSD blocks with large exceptional rows. Singular truncation is
    # checked against the actual tail, independently of its power-law bound.
    for n in (19, 47, 77):
        for width in (1, 2, 4):
            for r in (1, 2, 4):
                a = np.arange(n * width)[:, None] + 1.
                b = np.arange(12)[None, :] + 1.
                x = (1.1 + np.cos(0.13*a*b)) / (a**.7 * b**2)
                g = x @ x.T
                blocks = g.reshape(n, width, n, width)
                d = np.array([np.trace(blocks[j, :, j, :]) for j in range(n)])
                u = np.sort(d)[-4*r]
                off = sum(np.linalg.norm(blocks[j, :, k, :])**2
                          for j in range(n) for k in range(n) if j != k)
                factors = np.repeat(np.sqrt(np.minimum(1., u / d)), width)
                clipped = factors[:, None] * g * factors
                tr = np.trace(clipped)
                tail = np.linalg.eigvalsh(clipped)[:-r].sum()
                assert np.sort(d)[:-4*r].sum() <= tr + 1e-10
                assert 4*r*u <= tr + 1e-10
                assert np.sum(clipped**2) <= off + tr**2/(4*r) + 1e-10
                assert tr <= 2*math.sqrt(r*off) + 2*tail + 1e-10
    # Noncommuting factors, with no assumption of PSD or simultaneous SVD.
    for n in (19, 37, 76):
        rows, cols = np.indices((n, n)) + 1
        for q in (2, 3, 5):
            pieces = [1.1 + np.sin(rows * cols * (j + 1)/11 + rows/7)
                      for j in range(q)]
            pieces = [a / np.linalg.norm(a) for a in pieces]
            t = np.linalg.multi_dot(pieces)
            sv = np.linalg.svd(t, compute_uv=False)
            for a in range(1, n // q + 1):
                assert sv[q * (a-1)] <= a**(-q/2) + 1e-11
            for rank in (1, 2, 3):
                factors = []
                for v in (t, t.T + t):
                    left, values, right = np.linalg.svd(v)
                    factors.append((left[:, :rank]*values[:rank]) @ right[:rank])
                # Insertion kernels for pointwise exclusive endpoint marks.
                marks = np.minimum(rows-1, cols-1)
                h = np.array([pieces[0] * (marks == j) for j in range(n)])
                forward = (h @ factors[0]).reshape(n, n*n)
                backward = (h @ factors[1]).transpose(0, 2, 1).reshape(n, n*n)
                matrix = forward @ backward.T
                assert np.linalg.matrix_rank(matrix, tol=1e-12) <= rank**2
    print("EC31–32, EC40  PSD trimming, noncommuting singular tails and bilinear ranks")


def graph_identity():
    # At each slot, soft votes plus one abstention. Check the precise prefix
    # differentiation rule and the quadratic loss of the signed transition law.
    m, n = 7, 5
    i, j = np.indices((m, n))
    v = (1 + np.cos(i + j*j)) / (3*n)
    z = np.array([-2., 1., 6., 0., -1.])

    def decision(votes):
        value = 0.
        for row in votes[::-1]:
            value = row @ z + (1 - row.sum()) * value
        return value

    for slot, col in product(range(m), range(n)):
        perturbed = v.copy()
        perturbed[slot, col] += .01
        direct = (decision(perturbed) - decision(v)) / .01
        formula = np.prod(1 - v[:slot].sum(axis=1)) * (z[col] - decision(v[slot+1:]))
        assert abs(direct - formula) < 1e-11
    g = v.T @ v
    g /= g.sum()
    lhs = .5 * np.sum(g * (z[:, None] - z[None, :])**2)
    rhs = (z*z) @ g.sum(axis=1) - z @ g @ z
    assert abs(lhs-rhs) < 1e-12
    print("EC35–40  signed graph form, linear soft votes and every slot derivative")


def controls():
    # Energy scales in EC57–65. Test the distinction of the two examples.
    for n in (32, 128, 512, 2048):
        for family in ("refresh", "pair"):
            roots = np.zeros(n)
            if family == "refresh":
                roots[0] = 1.
            else:
                roots[::2] = 1 / math.sqrt(n)
                roots[1::2] = -1 / math.sqrt(n)
                roots[0] += n**(-4)
            roots += math.log(np.exp(roots).sum() / np.exp(2*roots).sum())
            assert abs(roots.sum()) < 8 and np.sum(roots**2) < 4
            small = np.sum(roots[np.abs(roots) < .25]**2)
            if family == "refresh":
                assert small <= 30 / n
            else:
                assert .8 < small < 1.4
    assert Fraction(4, 3)**3 == Fraction(64, 27)
    for length in (32, 256, 4096):
        energy = 2*math.pi/length
        assert abs(energy*length - 2*math.pi) < 1e-12
        assert 4*math.log(length)*math.sin(math.pi/length)**2 < .2
        phase = 2 * np.pi * np.arange(length) / length
        assert np.max(abs(np.sin(phase)**2 + np.cos(phase)**2 - 1)) < 1e-14
    for t in (.01, .2, .8, 1.1):
        rates = np.array([.02, 3.4])
        weights = np.array([1., 2.5]) * np.exp(-2*rates*t)
        weights /= weights.sum()
        slope = -2 * (weights @ (rates**2) - (weights @ rates)**2)
        assert slope < 0 and abs(slope+2*weights.prod()*np.diff(rates)[0]**2) < 1e-12
    print("EC57–65  shifted heat roots, Maxwell aspect ratios and real UV pair")


def links():
    pages = sorted(HERE.glob("*.md"))
    numbers = []
    links = 0
    for page in pages:
        body = page.read_text()
        for path in re.findall(r"\]\(([^)]+)\)", body):
            assert not path.startswith(("/", "http")), path
            assert (HERE / path.split("#", 1)[0]).is_file(), path
            links += 1
        assert body.count(r"\[") == body.count(r"\]"), page
        assert body.count(r"\(") == body.count(r"\)"), page
        numbers.extend(int(n) for n in re.findall(r"\\tag\{EC(\d+)\}", body))
    assert sorted(numbers) == list(range(1, 72)), sorted(numbers)
    print("Relative links", links, "pages", len(pages), "numbered statements", len(numbers))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true", help="use local Lean and Mathlib cache")
    args = parser.parse_args()
    geometry()
    exact_paths()
    entropy()
    finite_transfers()
    rank_and_graph()
    graph_identity()
    controls()
    links()
    if args.lean:
        lean()
    print("All finite checks passed. These are not Wilson measurements.")


if __name__ == "__main__":
    main()
