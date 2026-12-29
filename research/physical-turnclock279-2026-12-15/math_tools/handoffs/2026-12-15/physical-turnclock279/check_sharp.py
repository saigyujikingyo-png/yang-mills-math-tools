"""Finite exact checks for Sharp.md sections 2 and 4, Python standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def powerset(k):
    return [subset for width in range(k + 1) for subset in combinations(range(1, k + 1), width)]


def backward_silence(lam, decay, points):
    survival = [F(1)] + [decay**t for t in points] + [F(0)]
    return sum((survival[n] - survival[n + 1]) * (1 - lam)**n for n in range(len(points) + 1))


def forward_success(lam, decay, points, count):
    return sum(comb(j - 1, count - 1) * lam**count * (1 - lam)**(j - count)
               * decay**points[j - 1] for j in range(count, len(points) + 1))


def expansion(lam, decay, left, right, count):
    total = F()
    for b in powerset(len(right)):
        if len(b) < count:
            continue
        for a in powerset(len(left)):
            span = (left[max(a) - 1] if a else 0) + right[max(b) - 1]
            coefficient = (-1)**(len(a) + len(b) - count) * comb(len(b) - 1, count - 1)
            total += coefficient * decay**span * lam**(len(a) + len(b))
    return total


def check_expansion():
    width = 4
    n = 13
    k = 3
    cases = 0
    for offsets, decay, lam, count in product(
        ([0] * n, [0, 3, 2, 1, 2, 3, 0, 2, 0, 3, 2, 2, 2]),
        (F(1, 2), F(3, 4), F(9, 10)),
        (F(0), F(1, 4), F(2, 3), F(1)), range(1, k + 1)
    ):
        def time(i):
            return width * i + offsets[i % n]
        summed = F()
        forward_bound = decay**(-width) * (lam / (lam + decay**(-width) - 1))**count
        for i in range(n):
            left = [time(i) - time(i - j) for j in range(1, k + 1)]
            right = [time(i + j) - time(i) for j in range(1, k + 1)]
            p = backward_silence(lam, decay, left)
            q = forward_success(lam, decay, right, count)
            assert p * q == expansion(lam, decay, left, right, count)
            assert q <= forward_bound
            summed += p
            cases += 1
        if lam:
            # Bound 1-decay^gap by gap*(1-decay), stronger than gap*(-log decay).
            assert summed <= (1 - decay) * n * width / lam + n * decay**(width * (k - 1))
            if (count - 1) * (decay**(-width) - 1) >= 1:
                assert forward_bound / lam <= decay**(width * (count - 1))
    print("exact inclusion-exclusion and irregular-grid bounds", cases)


def check_weighted_variance():
    # Nonnegative unit columns. Each row is a fixed scale times a rational unit vector.
    a, b = F(3, 5), F(4, 5)
    priors = [F(1, 6), F(1, 3), F(1, 2)]
    cases = 0
    for scales in product([F(0), F(1, 100), F(1, 30)], repeat=3):
        directions = [(a, b, F()), (F(), b, a), (b, F(), a)]
        masses = list(scales)
        for i in range(3):
            remaining = priors[i] - sum(t * v[i]**2 for t, v in zip(scales, directions))
            assert remaining > 0
            masses.append(remaining)
            directions.append(tuple(F(int(j == i)) for j in range(3)))
        gram = [[sum(t * v[i] * v[j] for t, v in zip(masses, directions))
                 for j in range(3)] for i in range(3)]
        diagonal = F()
        off_diagonal = F()
        for i in range(3):
            means = [sum(t * v[i]**2 * v[j] for t, v in zip(masses, directions)) / priors[i]
                     for j in range(3)]
            diagonal += priors[i] * (1 - sum(r*r for r in means))
            for j in range(3):
                if j != i:
                    assert priors[i] * means[j]**2 <= gram[i][j]**2 / priors[i]
                    off_diagonal += gram[i][j]**2 / priors[i]
        bayes = 1 - sum(t * max(r*r for r in v) for t, v in zip(masses, directions))
        angular = F()
        for t, v in zip(masses, directions):
            for u, w in zip(masses, directions):
                theta = sum(x*y for x, y in zip(v, w))
                angular += t*u*theta*(1-theta)*sum(x*y/p for x, y, p in zip(v,w,priors))
        assert 0 <= bayes <= diagonal + off_diagonal
        assert diagonal <= angular
        cases += 1
    print("exact weighted angular and Bayes bounds", cases)


if __name__ == '__main__':
    check_expansion()
    check_weighted_variance()
