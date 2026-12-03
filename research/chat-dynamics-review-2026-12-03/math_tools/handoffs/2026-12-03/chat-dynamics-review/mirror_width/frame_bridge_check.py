"""Exact small controls for the inverse-moment/frame bridge; no Wilson sampling.

These checks illustrate the algebra. They do not establish the Wilson hypotheses.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
import json


def tr(A):
    return [list(x) for x in zip(*A)]


def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def add(A, B, sign=1):
    return [[x+sign*y for x, y in zip(a, b)] for a, b in zip(A, B)]


def scale(c, A):
    return [[c*x for x in a] for a in A]


def diag(xs):
    return [[x if i == j else Q(0) for j in range(len(xs))] for i, x in enumerate(xs)]


def determinant(A):
    n = len(A)
    z = Q(0)
    for p in permutations(range(n)):
        v = Q((-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1, n)))
        for i in range(n):
            v *= A[i][p[i]]
        z += v
    return z


def psd(A):
    assert A == tr(A)
    for k in range(1, len(A)+1):
        for ids in combinations(range(len(A)), k):
            if determinant([[A[i][j] for j in ids] for i in ids]) < 0:
                return False
    return True


def inverse2(A):
    a, b = A[0]
    c, d = A[1]
    det = a*d-b*c
    return scale(1/det, [[d, -b], [-c, a]])


def main():
    lambdas = [Q(1, 2), Q(3, 4), Q(7, 8)]
    D = diag([1-x for x in lambdas])
    A = [[Q(1, 2), Q(1, 8)], [Q(1, 8), Q(1, 4)], [Q(0), Q(1, 8)]]
    G = mul(tr(A), A)
    J = mul(mul(tr(A), diag([1/(1-x) for x in lambdas])), A)
    assert psd(add(diag([Q(1), Q(1)]), J, -1))
    assert psd(add(D, mul(A, tr(A)), -1))
    # Exact Schur complement, preserving signed cross terms.
    assert psd(add(D, mul(mul(A, inverse2(J)), tr(A)), -1))
    compression_checks = 0
    for m in range(1, 17):
        Jm = mul(mul(tr(A), diag([1/(1-x**m) for x in lambdas])), A)
        budget = add(scale(1-Q(1,m), G), scale(Q(1,m), J))
        assert psd(add(budget, Jm, -1))
        compression_checks += 1
        for numerator in range(64):
            x = Q(numerator,64)
            assert 1/(1-x**m) <= 1-Q(1,m)+Q(1,m)/(1-x)
            compression_checks += 1
    # A strictly gapped continuous spectrum: all finite-rank probes can still fail.
    # Here lambda is uniform on [1/4,1/2], v=1 and the probe is v itself.
    def moment(n):
        return (Q(1,2)**(n+1)-Q(1,4)**(n+1))/(Q(1,4)*(n+1))
    rows = []
    for n in (8, 32, 128, 512):
        response = moment(n)**2/moment(2*n)
        assert response > 0 and response < Q(4,n)
        rows.append({"n":n,"response_float":float(response),"n_times_response_float":float(n*response)})
    return {
        "inverse_moment_matrix": [[str(x) for x in row] for row in J],
        "full_cross_schur_checks": 3,
        "physical_step_compression_checks": compression_checks,
        "gapped_continuous_spectrum_lambda_interval": ["1/4","1/2"],
        "rank_one_response": rows,
        "scope":"exact finite algebra controls; no Wilson response, continuum, or field-theory proof"
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
