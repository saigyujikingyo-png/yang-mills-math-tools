"""Finite identities for SLEEVE.md and FINITE.md, not a continuum simulation."""
import itertools as it
import math
from fractions import Fraction
import numpy as np


def all_good(condition):
    if not condition:
        raise ArithmeticError("inconsistent finite identity")


def vectors():
    return np.vstack((np.eye(4), -np.eye(4)))


def kernel(beta, f, d=None):
    if d is None:
        return np.exp(beta * (f - 1))
    x = beta * (1 + f)
    term = np.ones_like(f)
    total = term.copy()
    for i in range(1, d + 1):
        term *= x / i
        total += term
    return total * np.exp(-2 * beta)


def check_chain():
    x = vectors()
    count = 0
    for beta in (.12, .5, 1.2, 2.7):
        for sign in (-1, 1):
            k = kernel(beta, sign * x @ x.T)
            u = k.copy()
            for t in range(1, 9):
                distance = np.ptp(np.log(u)[:, None, :] -
                                  np.log(u)[None, :, :], axis=-1).max()
                bound = 4 * beta * math.tanh(beta) ** (t - 1)
                all_good(distance <= bound + 1e-11)
                w = np.exp(beta * np.sin(np.arange(len(x)) + t))
                u = (u * w) @ k
                count += 1
    return count


def check_sleeves():
    # A two-species strip. Every time slice carries a visible binary
    # variable and a hidden unit vector from a finite set.
    x = vectors()[:3]
    a = np.repeat([1., -1.], len(x))
    y = np.tile(x, (2, 1))
    count = 0
    for beta in (.09, .4, 1.2):
        k = kernel(beta, y @ y.T) * kernel(beta, np.outer(a, a))
        w = np.exp(.5 * beta * a * (y @ np.array([1., -.4, .3, 0.])))
        transfer = w[:, None] * k * w
        eigs = np.linalg.eigvalsh(transfer)
        transfer /= eigs[-1]
        eigs /= eigs[-1]

        def F(m):
            return np.log(np.sum(eigs**m))

        for t in (1, 2, 3):
            for g in (1, 4):
                j = 4 * t + 2 * g
                gap = np.linalg.matrix_power(transfer, g)
                blocks = []
                for outcomes in it.product((1., -1.), repeat=2 * t + 1):
                    m = np.diag((a == outcomes[0]).astype(float))
                    for v in outcomes[1:]:
                        m = (m @ transfer) * (a == v)
                    blocks.append(m @ gap)
                z = np.einsum("aij,bji->ab", blocks, blocks)
                all_good(abs(z.sum() - np.exp(F(j))) < 1e-11)
                p = z / z.sum()
                L = -np.log(np.sqrt(p * np.outer(p.sum(1), p.sum(0))).sum())
                delta = 8 * beta * math.tanh(beta)**(t - 1)
                all_good(F(j) <= 2 * (L + delta) + 1e-11)
                all_good(L <= 1.5 * F(j) + 3 * F(2 * g) + 1e-11)
                count += 1
    return count


def sphere_moment(powers):
    if any(i % 2 for i in powers):
        return Fraction()
    x = Fraction(1, math.factorial(1 + sum(powers) // 2))
    for k in powers:
        for l in range(k // 2):
            x *= Fraction(2 * l + 1, 2)
    return x


def reduce(powers):
    if powers[0] < 2:
        return {powers: 1}
    base = (powers[0] - 2,) + powers[1:]
    result = reduce(base)
    for i in range(1, 4):
        high = list(base)
        high[i] += 2
        for key, coeff in reduce(tuple(high)).items():
            result[key] = result.get(key, 0) - coeff
    return result


def check_sphere(d):
    # True S^3 Haar, no magnetic weight. Expand the polynomial
    # sum_{r<=d} (1 + x.y)^r / r! in the reduced monomial basis.
    powers = [p for p in it.product(range(d + 1), repeat=4) if sum(p) <= d]
    index = {p: i for i, p in enumerate(p for p in powers if p[0] < 2)}
    h = len(index)
    all_good(h == sum(i**2 for i in range(1, d + 2)))
    c = np.zeros((h, h))
    for p in powers:
        v = np.zeros(h)
        for q, coeff in reduce(p).items():
            v[index[q]] = coeff
        a = sum(Fraction(1, math.factorial(r)) for r in range(d - sum(p) + 1))
        for n in p:
            a /= math.factorial(n)
        c += float(a) * np.outer(v, v)
    gram = np.array([[float(sphere_moment(tuple(i + j for i, j in zip(p, q))))
                      for p in index] for q in index])
    l = np.linalg.cholesky(gram)
    spectrum = np.linalg.eigvalsh(l.T @ c @ l)[::-1]
    start = 0
    for n in range(1, d + 2):
        block = spectrum[start:start + n**2]
        all_good(block.min() > 0 and np.ptp(block) < 1e-11)
        all_good(start == 0 or spectrum[start - 1] > block.max() + 1e-9)
        start += n**2
    all_good(abs(spectrum.sum() - sum(2**r / math.factorial(r)
                                      for r in range(d + 1))) < 1e-10)
    return h


def check_spectra():
    x = vectors()
    count = 0
    for beta, d in ((.4, 6), (1.3, 10), (2.1, 16)):
        def eig(d):
            w = np.sqrt(kernel(beta, x[:, 1], d))
            k = kernel(beta, x @ x.T, d)
            return np.linalg.eigvalsh(w[:, None] * k * w)[::-1]

        p, q = eig(None), eig(d)
        all_good(np.all(p >= q - 1e-12))
        p /= p[0]
        q /= q[0]
        eps = 1 - float(kernel(beta, np.array(1.), d))
        alpha = -2 * np.log1p(-eps)  # two factors per step in this example
        all_good(max(abs(p - q)) <= 2 * (1 - np.exp(-alpha)) + 1e-12)
        for m in (1, 2, 4, 8, 16):
            f, h = np.log(sum(p**m)), np.log(sum(q**m))
            all_good(abs(f - h) <= alpha * m + 1e-12)
            all_good(sum(abs(p**m - q**m)) <=
                     2 * np.sinh(m * alpha) * np.exp(f) + 1e-12)
            count += 1
    return count


if __name__ == "__main__":
    print("endpoint contractions", check_chain())
    print("two-sleeve finite strips", check_sleeves())
    print("Haar dimensions through degree 5", [check_sphere(d) for d in range(6)])
    print("spectral comparisons", check_spectra())
