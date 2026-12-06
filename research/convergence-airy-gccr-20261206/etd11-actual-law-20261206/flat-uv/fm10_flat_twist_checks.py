#!/usr/bin/env python3
"""Finite exact checks for FM10; no continuum or interacting certification."""
import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

I = (1, 0, 0, 0)
E2 = (0, 0, 1, 0)
E3 = (0, 0, 0, 1)


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


def shift(x, mu, dims):
    y = list(x)
    y[mu] = (y[mu]+1) % dims[mu]
    return tuple(y)


def link(x, mu, dims):
    if mu == 2 and x[mu] == dims[mu]-1:
        return E2
    if mu == 3 and x[mu] == dims[mu]-1:
        return E3
    return I


def twist_eater(dims):
    count = 0
    for x in itertools.product(*(range(n) for n in dims)):
        for mu in range(4):
            for nu in range(mu+1, 4):
                p = mul(mul(link(x, mu, dims), link(shift(x, mu, dims), nu, dims)),
                        mul(inv(link(shift(x, nu, dims), mu, dims)), inv(link(x, nu, dims))))
                eta = -1 if (mu, nu) == (2, 3) and x[2] == dims[2]-1 and x[3] == dims[3]-1 else 1
                assert tuple(eta*z for z in p) == I
                count += 1
    return count


def adjacency(n, bit):
    a = [[0]*n for _ in range(n)]
    for i in range(n):
        j = (i+1) % n
        v = -1 if bit and i == n-1 else 1
        a[i][j] += v
        a[j][i] += v
    return a


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def trace_moments(n, bit, degree):
    a = adjacency(n, bit)
    p = [[int(i == j) for j in range(n)] for i in range(n)]
    out = []
    for k in range(degree+1):
        tr = sum(p[i][i] for i in range(n))
        wind = 0
        for r in range(k+1):
            displ = 2*r-k
            if displ % n == 0:
                w = displ//n
                sign = -1 if bit and w % 2 else 1
                wind += n*math.comb(k, r)*sign
        assert tr == wind, (n, bit, k, tr, wind)
        out.append(tr)
        p = mm(p, a)
    return out


def tensor_coeff(dims, bits, degree):
    coeff = [Fraction(1)] + [Fraction(0)]*degree
    for n, bit in zip(dims, bits):
        term = [Fraction(x, math.factorial(k)) for k, x in enumerate(trace_moments(n, bit, degree))]
        coeff = [sum(coeff[j]*term[k-j] for j in range(k+1)) for k in range(degree+1)]
    return coeff


def direct_product_walk_trace(dims, bits, degree):
    vertices = list(itertools.product(*(range(n) for n in dims)))
    index = {v: i for i, v in enumerate(vertices)}
    neighbors = []
    for x in vertices:
        row = []
        for mu in range(4):
            for direction in (-1, 1):
                y = list(x)
                y[mu] = (y[mu]+direction) % dims[mu]
                wrap = (direction == 1 and x[mu] == dims[mu]-1) or (direction == -1 and x[mu] == 0)
                row.append((index[tuple(y)], -1 if wrap and bits[mu] else 1))
        neighbors.append(row)
    out = [0]*(degree+1)
    for start in range(len(vertices)):
        weights = {start: 1}
        for k in range(degree+1):
            out[k] += weights.get(start, 0)
            nxt = {}
            for x, value in weights.items():
                for y, sign in neighbors[x]:
                    nxt[y] = nxt.get(y, 0)+sign*value
            weights = nxt
    return out


def main():
    checks = {}
    checks['exact_zero_action_faces'] = {str(d): twist_eater(d) for d in [(3,3,3,3), (4,4,4,4), (3,4,3,4)]}
    assert mul(mul(E2,E3),mul(inv(E2),inv(E3))) == (-1,0,0,0)
    for e in [(0,1,0,0), E2, E3]:
        lhs = mul(mul(E2,mul(mul(E3,e),inv(E3))),inv(E2))
        rhs = mul(mul(E3,mul(mul(E2,e),inv(E2))),inv(E3))
        assert lhs == rhs
    checks['adjoint_holonomies_commute'] = True
    parity = {}
    for a, b in itertools.product((0,1), repeat=2):
        xi = (-1)**(a+b)+(-1)**a+(-1)**b-3
        assert xi == (0 if a == b == 0 else -4)
        parity[f'{a}{b}'] = xi
    checks['exact_color_winding_coefficients'] = parity
    cycles = 0
    for n in range(3,10):
        for bit in (0,1):
            trace_moments(n, bit, 16)
            cycles += 17
    checks['signed_cycle_integer_trace_equalities'] = cycles
    dims = (3,3,3,3)
    bits_list = [(0,0,0,0), (0,0,1,1), (0,0,0,1), (0,0,1,0)]
    for bits in bits_list:
        coeff = tensor_coeff(dims,bits,8)
        direct = direct_product_walk_trace(dims,bits,8)
        assert direct == [int(x*math.factorial(k)) for k,x in enumerate(coeff)]
    checks['four_dimensional_direct_walk_equalities'] = 4*9
    moments = {}
    for dims in [(3,3,3,3), (3,4,5,6), (5,5,5,5)]:
        degree = 12
        cs = [tensor_coeff(dims,b,degree) for b in bits_list]
        delta = [sum(cs[j][k] for j in (1,2,3))-3*cs[0][k] for k in range(degree+1)]
        first = next(k for k,v in enumerate(delta) if v)
        assert first == min(dims[2:])
        assert delta[first] < 0
        moments[str(dims)] = {'first_nonzero_degree': first, 'coefficient': str(delta[first])}
    checks['local_moment_cancellation'] = moments
    q = Fraction(1,2)
    assert 8*(1+q*q)/(1-q)**4 == 160
    # Exact polynomial identity: derivative P - P = -x^3.
    p = [6,6,3,1]
    derivative = [6,6,3,0]
    assert [a-b for a,b in zip(derivative,p)] == [0,0,0,-1]
    checks['rational_winding_and_integral_constants'] = True
    checks['scope'] = 'Finite integer/rational controls only; analytic theorem in FM10-FLAT-TWIST-UV.md; no Wilson-law or continuum certificate.'
    checks['script_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print(json.dumps(checks, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
