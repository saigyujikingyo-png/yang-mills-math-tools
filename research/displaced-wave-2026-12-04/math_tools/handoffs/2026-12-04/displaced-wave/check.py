"""Audit the finite quadratic forms and replay the independent Wilson tables."""
import os
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys

from sympy import Matrix, Rational as Q

HERE = Path(__file__).resolve().parent


def positive(matrix):
    assert matrix == matrix.T
    for end in range(1, matrix.rows + 1):
        assert matrix[:end, :end].det() > 0


def trace_forms():
    tail = Matrix([[Q(1, 10), Q(1, 30)], [Q(1, 30), Q(1, 80)]])
    total = Matrix([[Q(3, 8), Q(2, 9)], [Q(2, 9), Q(5, 32)]])
    positive(tail - total / 40)
    for differenced, bounds in [(False, ("0.839", "0.289", "0.0525")),
                                 (True, ("0.903", "0.352", "0.0520"))]:
        def kernel(time, space):
            def w(j):
                return Q(1, ((time + j) ** 2 + space ** 2) ** 4)
            return w(0) - 2 * w(1) + w(2) if differenced else w(0)

        source = [(1, 0), (2, 0)]
        for radius, trials, bound in [(4, [(1, 2), (2, 2)], bounds[0]),
                                      (2, [(1, 1), (2, 1)], bounds[1]),
                                      (2, [(1, 1), (1, 2)], bounds[2])]:
            def gram(rows, columns):
                return Matrix([[kernel(t + u, x - y) for u, y in columns] for t, x in rows])
            right = [(t, radius // 2) for t, _ in source]
            left = [(t, -radius // 2) for t, _ in source]
            response = gram(trials, right) - gram(trials, left)
            cost = gram(trials, trials)
            positive(cost)
            positive(response.T * cost.inv() * response - Q(bound) * gram(source, source))
        for offset, floor in ((Q(1, 2), "0.504" if differenced else "0.514"),
                              (Q(1), "0.079" if differenced else "0.088")):
            def step_loss(space):
                return Matrix([[kernel(i + j, space) - kernel(i + j + 1, space)
                                for j in (1, 2)] for i in (1, 2)])
            cost = step_loss(0)
            positive(cost)
            response = step_loss(offset)
            coeff = cost.inv() * response
            frozen = coeff.T * response + response.T * coeff - coeff.T * cost * coeff
            positive(frozen - Q(floor) * gram(source, source))
    print("shell comparison and ten physical short-distance table bounds passed", flush=True)


def laguerre_floor(degree):
    def below_first_root(x):
        pivot = F(3, 2) - x
        for j in range(1, degree):
            if pivot <= 0:
                return False
            pivot = 2 * j + F(3, 2) - x - j * (j + F(1, 2)) / pivot
        return pivot > 0

    low, high = F(0), F(2)
    assert below_first_root(low) and not below_first_root(high)
    for _ in range(22):
        mid = (low + high) / 2
        if below_first_root(mid):
            low = mid
        else:
            high = mid
    return (2 * low / 3, 2 * high / 3)


def translations():
    for period in (5, 8, 11):
        raw = [F((17*i*i + 3*i + 1) % 13, 11) for i in range(period)]
        def shifted(v, k):
            return [v[(i-k) % period] for i in range(period)]
        def dot(v, w):
            return sum(a*b for a, b in zip(v, w))
        def cov(k):
            return dot(raw, shifted(raw, k))
        for r in range(period):
            for width in (1, 2, 3):
                diff = [a-b for a,b in zip(shifted(raw, width), raw)]
                energy = dot(diff, diff)
                trial = shifted(diff, r)
                score = 4*cov(r)-2*cov(r-width)-2*cov(r+width)-2*cov(0)+2*cov(width)
                assert score == 2*dot(diff, trial)-energy
                assert energy-score == sum((a-b)**2 for a,b in zip(diff,trial))
    sizes = (1, 2, 4, 8, 16, 32, 64)
    limits = [laguerre_floor(n) for n in sizes]
    assert limits[0][0] <= 1 <= limits[0][1] and all(b[1]<a[0] for a,b in zip(limits,limits[1:]))
    print("free-field ceilings in units of mass", [(n, round(float(x[1]), 7)) for n, x in zip(sizes,limits)], flush=True)


if __name__ == "__main__":
    trace_forms()
    translations()
    commands = [HERE / "analyze.py"]
    if "--algebra" not in sys.argv[1:]:
        commands += [HERE.parent / folder / "check.py" for folder in
                     ("physical37-proof", "physical37-audit", "physical37-measure")]
    for script in commands:
        subprocess.run([sys.executable, "-B", str(script)], cwd=HERE.parents[3],
                       env=dict(os.environ, OPENBLAS_NUM_THREADS="1"), check=True)

