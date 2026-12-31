"""Offline rational checks for Audit.md and Reading.md. No project imports."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod

counts = Counter()


def kernel(w, c):
    return (1-w*w)/(1-2*c*w+w*w)


def check_concavity():
    for W, U, V in combinations([Q(1, 9), Q(1, 2), Q(4, 5), Q(1), Q(2), Q(19, 3)], 3):
        lam = (V**2-U**2)/(V**2-W**2)
        for k in range(-12, 13):
            c = Q(k, 12)
            values = []
            for x in (W, U, V):
                w = (x-U)/(x+U)
                p = kernel(w, c)
                assert x*p == 2*U*x*x/((1-c)*x*x+(1+c)*U*U)
                assert min(x/U, U/x) <= p <= max(x/U, U/x)
                for m in (2, 7, 29):
                    radius = 1-(1-abs(w))/m
                    error = abs(kernel(w/radius, c)-p)
                    assert error <= 2*abs(w)*(1-radius)/(radius-abs(w))**2
                    counts["disk"] += 1
                values.append(x*p)
            lo, mid, hi = values
            assert lo <= mid <= hi
            gap = mid - (lam*lo+(1-lam)*hi)
            assert gap >= 0 and (gap == 0) == (abs(c) == 1)
            counts["concavity"] += 1

    # Divide by H. Both ends are tested at the worst allowed values.
    for A, c, Y in product([2, 5, 17], [Q(1, 4), Q(1, 25)], [2**24, 10**13]):
        B = 2*A/c
        assert Y-1 >= 8*A*B/c
        for eps in [Q(0), Q(1, 2), Q(1, 13), Q(1, Y**2)]:
            y = Y*(1-eps)
            W, U, V = y/B-1, y-1, Q(Y-1)
            lam = (V*V-U*U)/(V*V-W*W)
            assert W/U >= 1/(2*B) and W/V <= 1/B and lam >= eps
            lhs = (lam*W*c+(1-lam)*V*A)/U
            assert lhs-U/V*A == lam*W/U*(c-W/V*A)
            assert lhs >= y/Y*A+c*eps/(8*B)
            if eps:
                assert U/V*A < y/Y*A  # A linear support alone fails.
            counts["strict"] += 1


def powers(data, k):
    return [sum(x**j for x in data) for j in range(1, k+1)]


def elementary(data):
    p = powers(data, len(data))
    coefficients = [Q(1)]
    for k in range(1, len(data)+1):
        t = sum((-1)**(i-1)*p[i-1]*coefficients[k-i] for i in range(1, k+1))
        coefficients.append(t/k)
        assert coefficients[-1] == sum(prod(z) for z in combinations(data, k))
    return coefficients


def check_roots():
    for u, v, l in product([Q(1, 3), Q(2), Q(100)], [Q(5, 6), Q(19), Q(5000)], range(1, 10)):
        e, period = (u, v), (Q(0), l*v)
        new = tuple(l*t-x for t, x in zip(e, period))
        assert e[::-1] == (v, u) and new[::-1] == (0, l*u)
        assert e[0]*period[1] == e[1]*new[0] == l*u*v
        counts["basis"] += 1

    for K in range(1, 8):
        for delta in [Q(0), Q(1, 2**12), Q(1, 2**50)]:
            for repeat in [False, True]:
                a = sorted([Q(1, 2) if repeat else Q(i, K) for i in range(K)])
                b = [x+(-1)**i*delta if x else Q(0) for i, x in enumerate(a)]
                diff = max(abs(x-y) for x, y in zip(powers(a, K), powers(b, K)))
                errors = [abs(x-y) for x, y in zip(elementary(a), elementary(b))]
                assert sum(errors) <= 2**K*(1+K)**K*diff
                for x in a:
                    at = prod(abs(x-z) for z in b)
                    assert min(abs(x-z) for z in b)**K <= at <= sum(errors)
                    counts["newton"] += 1

    # (P5)-(P6), with small second value, repeated roots and absent roots.
    for K, m, drop in product(range(2, 8), (3, 20, 100), (0, 1, 2)):
        small = Q(1, 2**m)
        a = [Q(2, 3)] + [small]*(K-1-drop) + [Q(0)]*min(drop, K-1)
        b = sorted([x + (i+1)*small/(K+1) for i, x in enumerate(a)], reverse=True)
        x, z = powers(a, 2), powers(b, 2)
        err = max(abs(i-j) for i, j in zip(x, z))
        second = sum(i*j for i, j in combinations(b, 2))
        assert b[1]**2 <= b[0]*b[1] <= second == (z[0]**2-z[1])/2
        assert second <= comb(K, 2)*small + (K+1)*err
        counts["second"] += 1


# Exact arithmetic in Q[z]/(z^2-z+1) for z = exp(pi i / 3).
UNITY = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def rotate(pair, exponent):
    x, y = pair
    u, v = UNITY[exponent % 6]
    return (u*x-v*y, v*x+(u+v)*y)


def add_pairs(pairs):
    u = v = Q(0)
    for a, b in pairs:
        u += a
        v += b
    return (u, v)


def check_fourier():
    # Three rows of (T2) with q=6, two transverse coordinates, repeated
    # heads, an exact nonintegral plateau, and a cold tail outside J.
    M = 10**140
    zero = (0, 0)
    labels = [zero, (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1)]
    heads = [Q(9, 8), Q(9, 8), Q(7, 6)]
    cold = Q(1, 16)
    table = [(zero, 0, x, False, 1) for x in heads]
    table.append((zero, 0, cold, True, M))
    for L, x in zip(labels, [Q(1), Q(1, 2), Q(1, 2), Q(7, 8), Q(7, 8), Q(1, 3)]):
        for k in range(-2, 4):
            table.extend([(L, k, x, False, 1), (L, k, cold, True, 1)])
    cosine = [Q(1), Q(1, 2), Q(-1, 2), Q(-1), Q(-1, 2), Q(1, 2)]
    for exponent in (10, 11, 12, 16, 20, 24):
        plate = (M+Q(1, 7))*cold**exponent
        head = sum(x**exponent for x in heads)
        deficit = {}
        for u, v in product(range(3), repeat=2):
            def row(sign):
                a, b = add_pairs(rotate((mult*x**exponent, 0), sign*k+2*(u*L[0]+v*L[1]))
                                 for L, k, x, tail, mult in table)
                return (a-plate, b)
            plus, minus, direct = row(1), row(-1), row(0)
            assert plus == minus == (head-cold**exponent/7, 0)
            deficit[u, v] = tuple(d-(p+m)/2 for d, p, m in zip(direct, plus, minus))
            counts["frequency"] += 1
        for target in [None]+labels:
            if target is None:
                row_sum = deficit[0, 0]
            else:
                a, b = add_pairs(rotate(pair, -2*(target[0]*u+target[1]*v))
                                 for (u, v), pair in deficit.items())
                row_sum = (a/9, b/9)
            sub = [entry for entry in table if target is None or entry[0] == target]
            rhs = sum((1-cosine[k % 6])*m*x**exponent for L, k, x, tail, m in sub)
            assert row_sum == (rhs, 0)
            truncate = target in (None, zero)
            lhs = sum(m*x**exponent for L, k, x, tail, m in sub if not (tail and truncate))
            error = lhs-rhs-(head if truncate else 0)
            assert error == -6*len(labels)*cold**exponent if target is None else (
                error == -6*cold**exponent if target == zero else error == 0)
            counts["projection"] += 1


def multiply(a, b):
    c = [Q(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def value(poly, x):
    result = Q(0)
    for c in reversed(poly):
        result = result*x+c
    return result


def shifted(n):
    a, b = [1], [-1, 2]
    for j in range(1, n):
        c = multiply([-2, 4], b)
        for i, v in enumerate(a):
            c[i] -= v
        a, b = b, c
    assert sum(map(abs, b)) <= 9**n
    return b


def divided_interpolant(points, values):
    divided, basis = values[:], [Q(1)]
    coefficients = [Q(0)]*len(points)
    front = []
    for order, x in enumerate(points):
        front.append(divided[0])
        for j, a in enumerate(basis):
            coefficients[j] += a*divided[0]
        divided = [(b-a)/(points[i+order+1]-points[i])
                   for i, (a, b) in enumerate(zip(divided, divided[1:]))]
        basis = multiply(basis, [-x, 1])
    assert [value(coefficients, x) for x in points] == values
    return coefficients, front


def cutoff(K):
    # Polynomial B_K used inside its transition region.
    c = [Q(0)]*(2*K+1)
    c += [Q((-1)**j*comb(2*K, j), 2*K+j+1) for j in range(2*K+1)]
    return [x/sum(c) for x in c]


def taylor(a, x, j):
    return sum(c*comb(i, j)*x**(i-j) for i, c in enumerate(a) if i >= j)


def check_interpolation():
    for K, n, h in product((1, 2, 3), (48, 96), [Q(1, 16), Q(1, 4)]):
        N, phi = n//4, cutoff(K)
        R = shifted(N)
        origin = 1+h/2
        assert value(phi, 0) == 0 and value(phi, 1) == 1
        assert all(taylor(phi, x, j) == 0 for x in (0, 1) for j in range(1, 2*K+1))
        # Coefficients of the reciprocal series at the threshold.
        low = value(R, origin)
        reciprocal = [1/low]
        bound = [Q(1)]
        for j in range(1, 2*K+1):
            coefficient = -sum(taylor(R, origin, i)*reciprocal[j-i] for i in range(1, j+1))/low
            reciprocal.append(coefficient)
            bound.append(comb(N+j-1, j)*(2/h)**j)
            assert abs(coefficient)*low <= bound[j]
            counts["reciprocal"] += 1
        caps = [sum(abs(a)*comb(i, j) for i, a in enumerate(phi) if i >= j)*(2/h)**j
                for j in range(2*K+1)]
        powers_cap = [comb(n//2+j-1, j) for j in range(2*K+1)]
        caps = multiply(multiply(caps, powers_cap), bound)
        for clustered in (True, False):
            delta = Q(1, 2**20)
            heads = [1+h+i*delta for i in range(K+1)] if clustered else [1+h]*(K+1)
            probes = [origin+h/8, Q(0), 1+h][:K]
            if clustered:
                probes = [origin+h/8+i*delta for i in range(K)]
            nodes = sorted(set(heads+probes))
            assert len(nodes) <= 2*K+1

            def transition(x):
                return value(phi, min(1, max(0, 2*(x-1)/h-1)))

            vals = [transition(x)/(x**(n//2)*value(R, x)) if x > origin else Q(0)
                    for x in nodes]
            interpolant, front = divided_interpolant(nodes, vals)
            assert all(abs(a)*low <= caps[j] for j, a in enumerate(front))
            assert sum(map(abs, interpolant))*low <= sum(
                caps[j]*(1+max(nodes))**j for j in range(len(nodes)))
            score = {x: x**n*(value(R, x)*value(interpolant, x))**2 for x in nodes}
            assert all(score[x] == transition(x)**2 for x in nodes)
            assert sum(score[x] for x in heads) == K+1
            assert sum(score[x] for x in probes) <= K
            counts["interpolate"] += 1

        # (C8), including signed moment errors and a nonnegative measure.
        heads = [1+h for _ in range(K)]
        small = [(Q(1, 3), Q(1, 2)), (Q(7, 8), Q(3, 2)), (Q(1), Q(1))]
        moments = [sum(w*x**(n+j) for x, w in small) for j in range(n+1)]
        eps = Q(1, 10**(n+10))
        for P in [[Q(1)], [Q(1), Q(-1, 2)], [Q(1)] + [Q(0)]*(2*K-1)+[Q(-1)]]:
            weight = multiply(R, P)
            f = multiply(weight, weight)
            assert len(f) <= n+1
            rhs = sum(c*m for c, m in zip(f, moments))
            assert rhs == sum(w*x**n*value(weight, x)**2 for x, w in small)
            assert 0 <= rhs <= sum(map(abs, P))**2*moments[0]
            lhs = sum(c*(sum(y**(n+j) for y in heads)+moments[j]+(-1)**j*eps)
                      for j, c in enumerate(f))
            main = sum(y**n*value(weight, y)**2 for y in heads)
            assert abs(lhs-main-rhs) <= eps*9**(2*N)*sum(map(abs, P))**2
            counts["remainder"] += 1

    # (C10)-(C11) check arbitrary small nodes not in the interpolation list.
    K, h, n = 2, Q(1, 8), 256
    beta, rho = 1+Q(5, 2)*h, h/(20*K+20)
    bminus, R = beta-rho, shifted(n//4)
    for multiplicity in (1, 2):
        major = [1+4*h]*multiplicity
        tables = [major+[1+h, Q(1), Q(3, 4)], major+[1+h+rho]*(K-multiplicity)]
        nodes = sorted(set([x for x in tables[0] if x >= 1+h]+tables[1]))
        for l in range(K+1):
            # Use square nodes for odd l if necessary, via a second choice of h.
            if l % 2:
                h2 = Q(9, 64)  # 1+4*h2 = (5/4)^2
                big = 1+4*h2
                points = sorted(set([1+h2, big, 1+h2+rho]))
                small = [Q(1), Q(3, 4)]
                values = [Q(5, 4)**(l-n)/value(R, big) if x == big else Q(0) for x in points]
                base = 1+Q(5, 2)*h2-rho
                edge = 1+h2
            else:
                big, points, small, base, edge = major[0], nodes, [Q(1), Q(3, 4)], bminus, 1+h
                values = [x**((l-n)//2)/value(R, x) if x > beta else Q(0) for x in points]
            P, _ = divided_interpolant(points, values)
            assert big**n*(value(P, big)*value(R, big))**2 == big**l
            assert all(value(P, x) == 0 for x in points if x != big)
            fee = sum(x**n*(value(R, x)*value(P, x))**2 for x in small)
            assert fee <= sum(x**n for x in small)*value(R, edge)**2*sum(map(abs, P))**2
            assert value(R, base) > 100*value(R, edge)
            counts["pairing"] += 1


def check_readings():
    # Chebyshev growth in (P4). The point 2*x-1=(r+1/r)/2
    # gives an independent closed form, exact even for large n.
    for n, r in product((24, 25, 48, 49, 128), [Q(5, 4), Q(4, 3), Q(7, 6)]):
        N, x = n//2, (2+r+1/r)/4
        c = shifted(N)
        assert value(c, x) == (r**N+r**(-N))/2
        squared = multiply(c, c)
        assert sum(map(abs, squared)) <= 9**n
        assert x**n*value(squared, x) >= r**(2*N)/4
        for y in [Q(1), Q(2, 3), Q(1, 4)]:
            assert 0 <= y**n*value(squared, y) <= 1
        counts["reading"] += 1

    # (P2), absorption inequalities, and actual-volume cancellation.
    for A, D, rho in product((2, 5, 11), (5, 7, 13), [Q(1, 4), Q(1), Q(7)]):
        lam = min(Q(1, 13*D*D), rho/(9*D*D*(2*A+3)))
        c2 = Q(1, 16)
        kap = min(c2*lam/(4*D*rho), Q(1, 100*D**3))
        assert 2*D*rho*kap <= c2*lam
        assert A*lam < rho/16 and rho/(3*lam) > 2*A+3  # log(9) < 3
        for h in [2, 17, 70]:
            Y = 2**h
            t = kap*Y
            assert Q(Y, D)*(D*t) == Y*t
            counts["budget"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    check_concavity()
    check_roots()
    check_fourier()
    check_interpolation()
    check_readings()
    for key, count in counts.items():
        print(key, count)
    print("total", sum(counts.values()))
