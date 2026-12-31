"""Finite exact checks for Audit, Scale and Transfer. Standard library only."""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations
from math import comb, factorial, lcm, prod
from random import Random


def run_checks():
    checks = Counter()
    random = Random(490)
    # Products of LCM increments divide the LCM of every chosen subset.
    for R in (120, 720):
        for Q in (12*R, 16*R+1, 19*R+5, 22*R):
            moduli = [q for q in range(1, Q+1, R) if 2*q >= Q]
            acc = 1
            increments = []
            for q in moduli:
                new = lcm(acc, q)
                increments.append(new // acc)
                acc = new
            assert acc*factorial(len(moduli)-1) >= prod(moduli)
            assert acc >= 2**len(moduli) and 3*len(moduli)*R >= Q
            checks['menu'] += 1
            for n in range(len(moduli)+1):
                for subset in combinations(range(len(moduli)), n):
                    d = lcm(*(moduli[i] for i in subset))
                    b = prod(increments[i] for i in subset)
                    assert d % b == 0
                    checks['lcm'] += 1
            for q0 in moduli:
                for n in (q0, q0*7, q0*15, q0*HUGE, q0*(acc+1), acc):
                    for J in (0, 1, 4, 12):
                        bad = [i for i, q in enumerate(moduli)
                               if min(n%q, (-n)%q)*Q <= J*q]
                        weight = prod(increments[i] for i in bad)
                        assert prod(range(n-J, n+J+1)) % weight == 0
                        if J == 0 and n*n <= acc:
                            assert weight*weight <= acc
                        checks['distance'] += 1

    # Difference (D4) for exact jth powers. Use e < 3 for the lower bound.
    R = 120
    for j in range(1, 7):
        for g in (1, 2, 3, 5):
            ell = g**j
            for mult in (64, 73, 96):
                Q = mult*j*R*g
                h = ((mult+31)//32)*R
                menu = [q for q in range(1, Q+1, R) if 2*q >= Q]
                starts = [q for q in menu if 4*q <= 3*Q]
                assert 4*len(starts) >= len(menu)
                for q in (starts[0], starts[-1]):
                    for q0 in (menu[0], menu[-1]):
                        assert q+j*h <= Q
                        value = sum((-1)**i*comb(j, i)*F(ell*q0, q+i*h)
                                    for i in range(j+1))
                        assert value == F(ell*q0*factorial(j)*h**j,
                                         prod(q+i*h for i in range(j+1)))
                        assert F(1, 2*96**j) <= value <= F(2, 8**j)
                        checks['difference'] += 1

    # Scale (5). F_h is a monotone integer test sequence (a log of counts).
    # Verify the telescoping cost for arbitrary jumps and its geometric sum.
    for H in (4, 8, 16, 32, 63, 128):
        d = H.bit_length()-1
        for trial in range(20):
            Fh = {h: 0 for h in range(-d, H+2)}
            for k in range(H, -d-1, -1):
                jump = (5*H if k == trial % H else 0) if trial < 10 else random.randrange(7)
                Fh[k] = Fh[k+1]+jump
            variation = Fh[-d]-Fh[H+1]
            total = F(0)
            for i in range(H+d):
                term = sum(Fh[j-i-1]-Fh[j+1] for j in range(H+1) if j+d > i)
                assert 0 <= term <= (i+2)*variation
                total += F(term, 2**i)
                checks['variation'] += 1
            assert total <= 6*variation
            assert sum(F(H, 2**(j+d)) for j in range(H+1)) <= 4
            checks['weighted'] += 1

    # Degree bound for the positive kernel product, with sqrt(C*) = 2^20.
    # h_i >= 2^i r/(4 sqrt(C*) H), pi < 22/7, ell_i <= 3 L_i.
    for H in (16, 64, 256):
        for j in range(0, 100, 3):
            r = F(1, 2**j)
            m = H.bit_length()-1+j
            costs = [random.randrange(1, H+1) for _ in range(m+1)]
            J = sum(F(c, 2**i) for i, c in enumerate(costs))
            Croot = 2**20
            n = int(Croot**2*J*H/r)
            for boost in (0, 64):
                degree = sum(3*(c+boost*J)*F(32*22*Croot*H, 7*2**i)/r
                             for i, c in enumerate(costs))
                assert degree <= n//2
                checks['degree'] += 1

    # Transfer (T2)-(T4). Construct a positive table with rational nodes.
    # Exact signal, comparison table with collisions, remainder on [0,1].
    for n in (20, 32, 48, 64):
        N = n//4
        R = shifted_chebyshev(N)
        assert sum(map(abs, R)) <= 9**N
        for K in (1, 2):
            if 2*N+4*K > n:
                continue
            nodes = [F(1), F(1, 2), F(7, 8), F(2, 3)]
            for repeat in (False, True):
                heads = [F(9, 8)]*K if repeat else [F(10+i, 9) for i in range(K)]
                visible = [(x, i+1) for i, x in enumerate(nodes)]
                table = heads + [x for x, m in visible for _ in range(m)]
                for P in ([F(1)], vanishing_poly(heads), [F(3, 4), F(-1, 8), F(2, 5)]):
                    A = multiply(R, P)
                    coeff = multiply(A, A)
                    assert len(coeff)-1 <= n
                    moments = [sum(x**(n+j) for x in table) for j in range(len(coeff))]
                    weighted = sum(a*y for a, y in zip(coeff, moments))
                    triangle = sum(x**n*evaluate(A, x)**2 for x in table)
                    assert weighted == triangle
                    main = sum(x**n*evaluate(A, x)**2 for x in heads)
                    assert 0 <= weighted-main <= sum(m*x**n for x, m in visible)*sum(map(abs, P))**2
                    checks['moments'] += 1
                points = sorted(set(heads + [F(1), F(3, 4), F(0), F(8, 7)]))
                values = [1/(x**(n//2)*evaluate(R, x)) if x > 1 else F(0) for x in points]
                interpolant = interpolate(points, values)
                for x, g in zip(points, values):
                    assert evaluate(interpolant, x) == g
                    assert x**n*(evaluate(R, x)*g)**2 == int(x > 1)
                    checks['interpolation'] += 1
                for x in (F(101, 100), F(7, 6), F(3, 2)):
                    derivative = sum(i*c*x**(i-1) for i, c in enumerate(R) if i)
                    assert 0 < derivative/evaluate(R, x) <= N/(x-1)
                    checks['derivative'] += 1
    # Visible (V3)-(V5). Scalar positive-real examples on the half-plane
    # with g(y)=1, made from z and 1/z in the coordinate z=(u-1)/(y-1).
    B = 32
    for y in (128, 512, 4096, 32768):
        small = (F(y, B)-1)/(y-1)
        r = (1-small)/(1+small)
        assert F(B-1, B+1) <= r <= 1-F(1, 2*B)
        bound = F(7, 9)/r
        for part in range(101):
            alpha = F(part, 100)
            g_small = alpha*small+(1-alpha)/small
            if g_small < F(1, 8):
                continue
            v_left = (1-g_small)/((1+g_small)*r)
            assert -1 <= v_left <= bound < 1
            for Y in (y+1, y+7, y+y//4, 2*y):
                large = F(Y-1, y-1)
                t = (large-1)/(large+1)
                omega = (r+t)/(1+r*t)
                g_large = alpha*large+(1-alpha)/large
                v_right = (g_large-1)/((g_large+1)*t)
                assert 0 < t <= F(1, 2)
                assert v_right <= (bound+omega)/(1+bound*omega)
                assert g_large <= large-2*(1-v_right)*t
                checks['schwarz'] += 1

    # Visible (V7) uses the shifted Chebyshev square readout at a fixed q.
    for n in (9, 12, 20, 33):
        C = shifted_chebyshev(n//2)
        f = multiply(C, C)
        assert sum(map(abs, f)) <= 9**n
        for z in (F(1), F(7, 6), F(13, 11), F(19, 16)):
            nodes = [F(1), F(1, 2), F(1, 6), F(4, 7)]
            positive = [F(1, 8), F(1, 2), F(1), F(2)]
            moments = [sum(w*x**(n+j) for x, w in zip(nodes, positive))
                       for j in range(len(f))]
            readout = sum(coeff*z**(n+j)*moments[j] for j, coeff in enumerate(f))
            direct = sum(w*(z*x)**n*evaluate(C, z*x)**2 for x, w in zip(nodes, positive))
            assert readout == direct and direct >= 0
            checks['readout'] += 1

    # Visible, final section. Check zeros and positivity on a rational grid.
    for m in (3, 6, 10, 18):
        R = shifted_chebyshev(m)
        heads = [F(1), 1+F(1, 16*m*m), 1+F(2, m*m), F(3, 2)]
        kill = [b for b in heads if b > 1 and evaluate(R, b) > 2]
        for x in [F(i, 32) for i in range(33)] + heads:
            Z = prod((1-evaluate(R, x)/evaluate(R, b))**2 for b in kill)
            assert Z >= 0
            if x <= 1:
                assert F(1, 4)**len(kill) <= Z <= F(9, 4)**len(kill)
            elif x in kill:
                assert Z == 0
            else:
                assert Z <= 4**len(kill)
            checks['cutoff'] += 1
    return checks


def multiply(a, b):
    result = [F(0)]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            result[i+j] += u*v
    return result


def shifted_chebyshev(n):
    prev, cur = [F(1)], [F(-1), F(2)]
    for _ in range(1, n):
        new = multiply(cur, [-2, 4])
        for i, c in enumerate(prev):
            new[i] -= c
        prev, cur = cur, new
    return cur


def evaluate(a, x):
    y = F(0)
    for c in reversed(a):
        y = y*x+c
    return y


def vanishing_poly(roots):
    a = [F(1)]
    for x in roots:
        a = multiply(a, [-x, F(1)])
    return a


def interpolate(points, values):
    result = [F(0)]*len(points)
    for i, (x, y) in enumerate(zip(points, values)):
        basis = vanishing_poly(points[:i]+points[i+1:])
        weight = y/evaluate(basis, x)
        for j, c in enumerate(basis):
            result[j] += weight*c
    return result


HUGE = 10**50+151
if __name__ == '__main__':
    results = run_checks()
    for name, count in results.items():
        print(name, count)
    print('total', sum(results.values()))
