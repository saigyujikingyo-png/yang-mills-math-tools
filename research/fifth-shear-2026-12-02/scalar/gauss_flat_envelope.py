"""Rational checks for the flat Gauss envelope and the isolated-square loss."""

from fractions import Fraction as F
from itertools import product

from columns.certificate import bessel, lower, upper
from .midpoint_purity_haar import BETA, quat_mul


def conj(q):
    return (q[0], *(-x for x in q[1:]))


def square_test():
    basis = tuple(tuple(F(i==j) for j in range(4)) for i in range(4))
    links = (basis[0], basis[1], (F(3,5),F(4,5),F(0),F(0)), (F(1,2),)*4)
    for loop in product(links, repeat=4):
        holonomy = basis[0]
        matrices = []
        for edge in loop:
            holonomy = quat_mul(holonomy,edge)
            matrices.append([[quat_mul(quat_mul(edge,e),conj(edge))[i]
                              for e in basis] for i in range(4)])
        # Successively sum the four vertex second moments delta_ij / 4.
        mat = matrices[0]
        for nxt in matrices[1:]:
            mat = [[sum(a*b for a,b in zip(row,col)) for col in zip(*nxt)] for row in mat]
        assert sum(mat[i][i] for i in range(4))/4**4 == holonomy[0]**2/64
    return len(links)**4


def mean_loss():
    def c_upper(x):
        return upper(2*bessel(1,x)[1]/x)
    x = 4*BETA
    spread = lower(3*bessel(2,x)[0]/(x*bessel(1,x)[1]))
    incident = c_upper(6*BETA)**2*c_upper(4*BETA)**2
    loss = lower(12*BETA**4*spread/(64*incident))
    assert loss > F("8.9528e-14")
    return loss


if __name__ == "__main__":
    print("square checks", square_test(), "relative trace loss above", mean_loss())
