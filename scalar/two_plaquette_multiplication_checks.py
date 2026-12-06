"""Exact checks of the derived theta-graph magnetic multiplication rule.

This is a formula audit, not a spectral certificate. All labels stored below
are twice the spin. This diagnostic writes only its result to standard output.
"""

import json
from functools import lru_cache
from sympy import Matrix, Rational, S, simplify, sqrt
from sympy.physics.wigner import wigner_6j, wigner_9j


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def admissible(a, b, c):
    return min(a, b, c) >= 0 and abs(a - b) <= c <= a + b and (a + b + c) % 2 == 0


@lru_cache(None)
def h1(target, source):
    a, b, c = source
    A, B, C = target
    if B != b or abs(A - a) != 1 or abs(C - c) != 1:
        return S.Zero
    six = wigner_6j(S(a)/2, S(c)/2, S(b)/2, S(C)/2, S(A)/2, S.Half)
    return sqrt((a+1)*(c+1)*(A+1)*(C+1))*six**2/2


def h2(target, source):
    a, b, c = source
    A, B, C = target
    return h1((B, A, C), (b, a, c))


def main():
    checked = 0
    for a in range(5):
        for b in range(5):
            for c in range(abs(a-b), a+b+1, 2):
                for A in (a-1, a+1):
                    for C in (c-1, c+1):
                        if not admissible(A, b, C):
                            continue
                        nine = wigner_9j(S(a)/2, S(b)/2, S(c)/2,
                                         S.Half, 0, S.Half,
                                         S(A)/2, S(b)/2, S(C)/2)
                        six = wigner_6j(S(a)/2, S(c)/2, S(b)/2,
                                        S(C)/2, S(A)/2, S.Half)
                        require(simplify(nine**2 - six**2/(2*(b+1))) == 0, "9j reduction")
                        checked += 1

    labels = [(a,b,c) for a in range(4) for b in range(4)
              for c in range(4) if admissible(a,b,c)]
    H = Matrix([[h1(i,j)+h2(i,j) for j in labels] for i in labels])
    require(H == H.T, "magnetic symmetry")
    e0 = labels.index((1,1,0))
    e1 = labels.index((1,1,2))
    require(H[e0,e1] == 0, "linear offdiagonal")
    H2 = H*H
    require(simplify(H2[e0,e0] - Rational(1,2)) == 0, "H2 e0 diagonal")
    require(simplify(H2[e1,e1] - Rational(5,6)) == 0, "H2 e1 diagonal")
    require(simplify(H2[e0,e1] - 1/(2*sqrt(3))) == 0, "H2 offdiagonal")
    print(json.dumps({'squared_9j_to_6j_cases': checked,
           'retained_labels_for_low_block_check': len(labels),
           'H_squared_e0_e0': str(H2[e0,e0]),
           'H_squared_e1_e1': str(H2[e1,e1]),
           'H_squared_e0_e1': str(simplify(H2[e0,e1])),
           'passed': True},indent=2))


if __name__ == '__main__':
    main()
