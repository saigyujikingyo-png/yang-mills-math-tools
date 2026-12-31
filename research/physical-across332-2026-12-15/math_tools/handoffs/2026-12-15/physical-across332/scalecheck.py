"""Exact finite algebra tests for Scale, section 7. No external packages."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, prod


def multiply(a, b):
    c = [Q(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def evaluate(p, x):
    y = Q(0)
    for a in reversed(p):
        y = y*x+a
    return y


def chebyshev(n, shift=False):
    a = [Q(1)]
    p = [Q(-1), Q(2)] if shift else [Q(0), Q(1)]
    if not n:
        return a
    b = p
    for _ in range(1, n):
        c = multiply([2*x for x in p], b)
        for i, x in enumerate(a):
            c[i] -= x
        a, b = b, c
    return b


def square(p):
    return multiply(p, p)


def kernel(K, m, heads, mode):
    n = 8*K*m
    R = chebyshev(m, shift=True)
    if mode == 'binomial':
        P = [Q(comb(n//8, i), 2**(n//8)) for i in range(1+n//8)]
    else:
        P = square(chebyshev(n//16))
    Z = [Q(1)]
    for b in heads:
        z = evaluate(R, b)
        if b > 1 and z > 2:
            factor = [-c/z for c in R]
            factor[0] += 1
            Z = multiply(Z, square(factor))
    return R, P, Z, multiply(square(P), Z)


def run():
    # Exact values of 1-cos(2*pi*k/q) for small q. The algebra used in
    # (11) and (12) does not require the asymptotic lower bound q>D.
    cos_defects = {
        3: [Q(0), Q(3, 2), Q(3, 2)],
        4: [Q(0), Q(1), Q(2), Q(1)],
        6: [Q(0), Q(1, 2), Q(3, 2), Q(2), Q(3, 2), Q(1, 2)]
    }
    counts = Counter()
    for K in (2, 3, 4):
        upper = 2*K*4**K*evaluate(chebyshev(2*K), Q(2))**2
        copies = 16*(upper+1)*4**K
        for m in (2, 3, 5):
            n = 8*K*m
            near = 1+Q(1, 16*K*m*m)
            far = 1+Q(2, m*m)
            for heads in ([near, far, Q(1), Q(1, 2)][:K],
                          [far, far, near, Q(1)][:K]):
                for mode in ('binomial', 'chebyshev'):
                    R, P, Z, W = kernel(K, m, heads, mode)
                    assert len(W)-1 <= n//2
                    assert sum(map(abs, W)) <= 4**K*9**n
                    assert 1 < evaluate(R, near) <= 2 < evaluate(R, far)
                    counts['degree'] += 1
                    for i in range(33):
                        x = Q(i, 32)
                        z = evaluate(Z, x)
                        p = evaluate(P, x)
                        w = evaluate(W, x)
                        assert Q(1, 4**K) <= z <= Q(9, 4)**K
                        assert 0 <= p <= 1 and 0 <= w == p*p*z
                        counts['interval'] += 1
                    weight = lambda x: x**n*evaluate(W, x)
                    comparison = sum(weight(b) for b in heads)
                    assert 0 <= comparison <= upper
                    for b in heads:
                        if b == far:
                            assert weight(b) == 0
                        else:
                            assert b**n <= 2 and evaluate(Z, b) <= 4**K
                            assert abs(evaluate(P, b)) <= evaluate(chebyshev(2*K), Q(2))
                        counts['head'] += 1
                    # Nonzero integer labels cover every class uniformly.
                    # Comparison points above one are k=0. Those at or below
                    # one are assigned k=2q and so evade the cosine deficit.
                    values = [Q(1), 1-Q(1, 8*n), Q(1, 2), Q(1, 16)]
                    by_class = sum(copies*weight(x) for x in values)
                    tail = sum(copies*weight(x) for x in values if x < Q(3, 4))
                    hidden = sum(weight(b) for b in heads if b <= 1)
                    hidden_tail = sum(weight(b) for b in heads if b < Q(3, 4))
                    body_moments = [sum(copies*x**(n+j) for x in values) for j in range(len(W))]
                    head_moments = [sum(b**(n+j) for b in heads) for j in range(len(W))]
                    for q, c in cos_defects.items():
                        assert sum(c) == q and c[0] == 0 and max(c) <= 2
                        for j, (body, head) in enumerate(zip(body_moments, head_moments)):
                            lhs = q*body + head
                            rhs = head + sum(h*body for h in c)
                            assert lhs == rhs
                            counts['moments'] += 1
                        test = sum(w*(q*y+z) for w, y, z in zip(W, body_moments, head_moments))
                        assert test == comparison + q*by_class
                        assert test == comparison + sum(d*by_class for d in c)
                        T = q*by_class+hidden
                        visible = (q-1)*by_class
                        assert 8*(upper+1) < T <= upper+2*visible
                        assert q*tail+hidden_tail <= T/16
                        assert visible-(q-1)*tail >= T/4
                        assert by_class <= 3*T/q
                        counts['retained'] += 1
    # Exact dyadic tail: the infinite sum is twice the first term.
    for H in (4, 8, 16, 32, 64, 256):
        for fixed in (3, 5, 17, 100):
            j = 0
            Y = 2**(2*H)
            while Q(Y, 2**j) >= fixed*H:
                j += 1
            assert 2*Q(Y, 2**j) < 2*fixed*H
            counts['tail'] += 1
    return counts


if __name__ == '__main__':
    result = run()
    for name, number in result.items():
        print(name, number)
    print('total', sum(result.values()))
